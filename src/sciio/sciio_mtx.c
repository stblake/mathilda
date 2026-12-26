/* sciio_mtx.c -- Matrix Market (.mtx, .mm) Import and Export.
 *
 * The format (NIST Matrix Market exchange format): a banner
 *     %%MatrixMarket matrix coordinate|array real|integer|complex|pattern
 *                                    general|symmetric|skew-symmetric|hermitian
 * comment lines beginning with %, a size line ("M N NNZ" for coordinate, "M N"
 * for array), then one entry per line: "i j [value]" (1-based) for coordinate,
 * a bare value in column-major order for array. Symmetric storage holds the
 * lower triangle (with the diagonal), skew-symmetric the strict lower triangle.
 *
 * IMPORT builds a SparseArray (coordinate) or a packed matrix (array) straight
 * from the text, with no boxed Expr per entry:
 *
 *   1. the file is read in one block;
 *   2. the body is cut at line boundaries into chunks; in parallel each chunk
 *      counts its entry lines, a prefix sum gives each chunk its first entry
 *      index, and in parallel again each chunk parses its lines into
 *      preallocated (row, col, value) arrays (sio_parse_double: Clinger +
 *      Eisel-Lemire, correctly rounded). Worker callbacks touch no Expr and
 *      emit no message: the first error of each chunk is recorded and
 *      reported afterwards with its line number;
 *   3. CSR: a file already in strict row-major order (what this writer
 *      produces) needs no reordering at all -- the parsed column and value
 *      arrays become the SparseArray's buffers. Anything else is counting-
 *      sorted by row (stable, so the first of duplicate entries stays first;
 *      symmetric storage is mirrored in the same scatter), then each row is
 *      checked, sorted only if its columns are not increasing, deduplicated
 *      (first wins, or "DuplicateEntries" -> "Sum") and cleared of explicit
 *      zeros, in parallel over rows. Column-major input (the common order of
 *      published collections) comes out of the stable row sort already sorted.
 *
 * EXPORT walks the CSR buffers (or a dense buffer) directly, formats blocks of
 * entries in parallel into per-chunk buffers (Grisu2 shortest round-trip
 * reals, so the file reads back to the same doubles), and writes them in
 * order. Symmetric / skew-symmetric / Hermitian structure is detected exactly
 * and then only the lower triangle is written.
 *
 * Choices (docs/design/scientific_io.md, section 3.5): the expansion of
 * symmetric storage is the default ("MatrixStructure" -> "Stored" keeps the
 * stored triangle); pattern entries are the integer 1; duplicates: the first
 * wins, as for SparseArray rules; explicit zeros are dropped (the canonical
 * form never stores the background); the background is 0 for integer and
 * pattern files and 0. for real and complex ones, so Normal gives a packed
 * matrix; non-finite values (nan, inf) are stored as Indeterminate and
 * DirectedInfinity[+-1] (ComplexInfinity for a complex infinity), as for
 * every other array import.
 */
/* mmap / open / fstat for the file read (POSIX; MinGW reads with fread). */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE 1
#endif
#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "sym_names.h"
#include "message.h"
#include "checked_int.h"
#include "checked_alloc.h"
#include "ndarray.h"
#include "ndarray_internal.h"     /* nd_parallel_for_grain */
#include "numeric.h"              /* numeric_machine_value */
#include "eval.h"
#include "sparse/sparse.h"
#include "sciio/sciio_internal.h"
#include "sciio/sciio_numfmt.h"
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#ifndef _WIN32
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

const char* const sio_mtx_elements[] = {
    "Comments", "Data", "DataFormat", "Dimensions", "Header", "MatrixStructure",
    "NonzeroCount", "Summary", NULL
};

/* ================================================================== header */

typedef enum { MF_COORD = 0, MF_ARRAY } MtxLayout;
typedef enum { MV_REAL = 0, MV_INTEGER, MV_COMPLEX, MV_PATTERN } MtxField;
typedef enum { MS_GENERAL = 0, MS_SYMMETRIC, MS_SKEW, MS_HERMITIAN } MtxSym;

typedef struct {
    MtxLayout layout;
    MtxField field;
    MtxSym sym;
    char w_obj[24], w_fmt[24], w_field[24], w_sym[24];   /* as written, lowercased */
    int64_t m, n, nnz;          /* nnz: stored entries (array: derived) */
    int64_t body_off;           /* byte offset of the first line after the size line */
    int64_t body_line;          /* its 1-based line number */
    int64_t ncomments;
    int64_t* com_off;           /* comment text offsets / lengths (after the %) */
    int64_t* com_len;
} MtxHeader;

static void header_free(MtxHeader* h)
{
    free(h->com_off);
    free(h->com_len);
    h->com_off = h->com_len = NULL;
}

/* Import::mtxbad naming the line. */
static void mtx_bad(int64_t line, const char* fmt, ...)
{
    char why[256];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(why, sizeof why, fmt, ap);
    va_end(ap);
    if (line > 0)
        mth_message("Import", "mtxbad", "Malformed Matrix Market input at line %lld: %s.",
                    (long long)line, why);
    else
        mth_message("Import", "mtxbad", "Malformed Matrix Market input: %s.", why);
}

static inline bool is_blank(char c) { return c == ' ' || c == '\t' || c == '\r'; }
static inline int lc(int c) { return (c >= 'A' && c <= 'Z') ? c + 32 : c; }

/* Next whitespace-delimited token in [*p, e) lowercased into out (cap bytes). */
static bool next_token(const char** p, const char* e, char* out, size_t cap)
{
    const char* q = *p;
    size_t n = 0;
    while (q < e && is_blank(*q)) q++;
    if (q >= e || *q == '\n') return false;
    while (q < e && !is_blank(*q) && *q != '\n') {
        if (n + 1 < cap) out[n++] = (char)lc((unsigned char)*q);
        q++;
    }
    out[n] = '\0';
    *p = q;
    return true;
}

/* Parse the header in buf[0, len). 1: complete, 0: the buffer ends inside the
 * header (read more), -1: malformed (message emitted). */
static int parse_header(const char* buf, int64_t len, MtxHeader* h, bool at_eof)
{
    const char* p = buf;
    const char* e = buf + len;
    const char* eol;
    int64_t line = 1, cap = 0;
    char tok[32];

    memset(h, 0, sizeof *h);
    eol = memchr(p, '\n', (size_t)(e - p));
    if (!eol && !at_eof) return 0;
    if (!eol) eol = e;
    {
        static const char banner[] = "%%matrixmarket";
        size_t bl = sizeof banner - 1, i;
        if ((size_t)(eol - p) < bl) { mtx_bad(1, "the file does not begin with a %%%%MatrixMarket banner"); return -1; }
        for (i = 0; i < bl; i++)
            if (lc((unsigned char)p[i]) != banner[i]) {
                mtx_bad(1, "the file does not begin with a %%%%MatrixMarket banner");
                return -1;
            }
        p += bl;
    }
    if (!next_token(&p, eol, h->w_obj, sizeof h->w_obj) ||
        !next_token(&p, eol, h->w_fmt, sizeof h->w_fmt) ||
        !next_token(&p, eol, h->w_field, sizeof h->w_field) ||
        !next_token(&p, eol, h->w_sym, sizeof h->w_sym)) {
        mtx_bad(1, "the banner needs four words: object, format, field and symmetry");
        return -1;
    }
    if (next_token(&p, eol, tok, sizeof tok)) { mtx_bad(1, "unexpected word \"%s\" in the banner", tok); return -1; }
    if (strcmp(h->w_obj, "matrix") != 0) { mtx_bad(1, "object \"%s\" is not supported (only \"matrix\")", h->w_obj); return -1; }
    if (strcmp(h->w_fmt, "coordinate") == 0) h->layout = MF_COORD;
    else if (strcmp(h->w_fmt, "array") == 0) h->layout = MF_ARRAY;
    else { mtx_bad(1, "format \"%s\" is neither coordinate nor array", h->w_fmt); return -1; }
    if (strcmp(h->w_field, "real") == 0 || strcmp(h->w_field, "double") == 0) h->field = MV_REAL;
    else if (strcmp(h->w_field, "integer") == 0) h->field = MV_INTEGER;
    else if (strcmp(h->w_field, "complex") == 0) h->field = MV_COMPLEX;
    else if (strcmp(h->w_field, "pattern") == 0) h->field = MV_PATTERN;
    else { mtx_bad(1, "field \"%s\" is not real, integer, complex or pattern", h->w_field); return -1; }
    if (strcmp(h->w_sym, "general") == 0) h->sym = MS_GENERAL;
    else if (strcmp(h->w_sym, "symmetric") == 0) h->sym = MS_SYMMETRIC;
    else if (strcmp(h->w_sym, "skew-symmetric") == 0) h->sym = MS_SKEW;
    else if (strcmp(h->w_sym, "hermitian") == 0) h->sym = MS_HERMITIAN;
    else { mtx_bad(1, "symmetry \"%s\" is not general, symmetric, skew-symmetric or hermitian", h->w_sym); return -1; }
    if (h->field == MV_PATTERN && h->layout == MF_ARRAY) { mtx_bad(1, "an array file cannot have the pattern field"); return -1; }
    if (h->field == MV_PATTERN && h->sym == MS_SKEW) { mtx_bad(1, "a pattern matrix cannot be skew-symmetric"); return -1; }
    /* Hermitian real or integer data is symmetric (conjugation is the identity). */
    if (h->sym == MS_HERMITIAN && h->field != MV_COMPLEX) h->sym = MS_SYMMETRIC;

    /* comments and blank lines, then the size line */
    p = eol < e ? eol + 1 : e;
    for (;;) {
        const char* q;
        line++;
        if (p >= e) {
            header_free(h);
            if (!at_eof) return 0;
            mtx_bad(line - 1, "the file ends before the size line");
            return -1;
        }
        eol = memchr(p, '\n', (size_t)(e - p));
        if (!eol && !at_eof) { header_free(h); return 0; }
        if (!eol) eol = e;
        q = p;
        while (q < eol && is_blank(*q)) q++;
        if (q < eol && *q == '%') {
            int64_t clen = (int64_t)(eol - (q + 1));
            if (clen > 0 && q[clen] == '\r') clen--;     /* q + 1 + clen - 1 */
            if (h->ncomments == cap) {
                int64_t nc = cap ? 2 * cap : 8;
                int64_t* a = realloc(h->com_off, sizeof(int64_t) * (size_t)nc);
                int64_t* b;
                if (!a) { header_free(h); return -1; }
                h->com_off = a;
                b = realloc(h->com_len, sizeof(int64_t) * (size_t)nc);
                if (!b) { header_free(h); return -1; }
                h->com_len = b;
                cap = nc;
            }
            h->com_off[h->ncomments] = (int64_t)(q + 1 - buf);
            h->com_len[h->ncomments] = clen;
            h->ncomments++;
            p = eol < e ? eol + 1 : e;
            continue;
        }
        if (q == eol) { p = eol < e ? eol + 1 : e; continue; }   /* blank */
        break;
    }
    {
        int64_t v[3];
        int need = h->layout == MF_COORD ? 3 : 2, k;
        const char* q = p;
        for (k = 0; k < need; k++) {
            while (q < eol && is_blank(*q)) q++;
            q = sio_parse_int64(q, eol, &v[k]);
            if (!q || v[k] < 0) {
                mtx_bad(line, "the size line should hold %s non-negative integers",
                        need == 3 ? "three (rows, columns, entries)" : "two (rows, columns)");
                header_free(h);
                return -1;
            }
            if (q < eol && !is_blank(*q)) {
                mtx_bad(line, "the size line should hold %s non-negative integers",
                        need == 3 ? "three (rows, columns, entries)" : "two (rows, columns)");
                header_free(h);
                return -1;
            }
        }
        while (q < eol && is_blank(*q)) q++;
        if (q < eol) { mtx_bad(line, "unexpected text after the size line"); header_free(h); return -1; }
        h->m = v[0];
        h->n = v[1];
        if (h->layout == MF_COORD) h->nnz = v[2];
        else {
            int64_t cnt;
            bool ovf;
            if (h->sym == MS_GENERAL) ovf = ci_mul_i64(h->m, h->n, &cnt);
            else if (h->sym == MS_SKEW) ovf = ci_mul_i64(h->n, h->n > 0 ? h->n - 1 : 0, &cnt), cnt /= 2;
            else ovf = ci_mul_i64(h->n, h->n + 1, &cnt), cnt /= 2;
            if (ovf) { mtx_bad(line, "the matrix size overflows"); header_free(h); return -1; }
            h->nnz = cnt;
        }
        if (h->sym != MS_GENERAL && h->m != h->n) {
            mtx_bad(line, "a %s matrix must be square, not %lld x %lld", h->w_sym,
                    (long long)h->m, (long long)h->n);
            header_free(h);
            return -1;
        }
    }
    h->body_off = (int64_t)((eol < e ? eol + 1 : e) - buf);
    h->body_line = line + 1;
    return 1;
}

static const char* structure_name(MtxSym s)
{
    switch (s) {
    case MS_SYMMETRIC: return "Symmetric";
    case MS_SKEW: return "SkewSymmetric";
    case MS_HERMITIAN: return "Hermitian";
    default: return "General";
    }
}

static const char* field_name(MtxField f)
{
    switch (f) {
    case MV_INTEGER: return "Integer";
    case MV_COMPLEX: return "Complex";
    case MV_PATTERN: return "Pattern";
    default: return "Real";
    }
}

/* ================================================================ parsing */

/* Per-chunk error codes. */
enum { PE_NONE = 0, PE_INDEX, PE_ROW, PE_COL, PE_VALUE, PE_TRAIL, PE_INTOVF, PE_SKEWDIAG, PE_HERMDIAG, PE_MEM };

typedef struct {
    /* input */
    const char* base;           /* body start */
    const char* end;            /* body end */
    const char** cb;            /* chunk boundaries, nchunks + 1 */
    int64_t nchunks;
    MtxHeader* h;
    bool stored;                /* keep symmetric storage as stored */
    /* pass 1 */
    int64_t* cnt;
    int64_t* off;
    /* pass 2 outputs (coordinate) */
    void* rows; bool r32;
    void* cols; bool c32;
    void* vals;                 /* int64 / double / 2 x double; NULL for pattern */
    /* pass 2 outputs (array): dense row-major buffer */
    void* dense;
    /* per-chunk statistics */
    bool* sorted;
    int64_t* first_r; int64_t* first_c; int64_t* last_r; int64_t* last_c;
    int64_t* zeros;
    int64_t* offdiag;
    int* err;
    const char** errpos;
} ParseCtx;

/* Count entry lines (neither blank nor comments) in each chunk. */
static bool count_chunk(void* vctx, size_t lo, size_t hi)
{
    ParseCtx* c = (ParseCtx*)vctx;
    size_t ci;
    for (ci = lo; ci < hi; ci++) {
        const char* p = c->cb[ci];
        const char* e = c->cb[ci + 1];
        int64_t n = 0;
        while (p < e) {
            const char* q = p;
            const char* nl;
            while (q < e && is_blank(*q)) q++;
            if (q < e && *q != '\n' && *q != '%') n++;
            nl = memchr(q, '\n', (size_t)(e - q));
            p = nl ? nl + 1 : e;
        }
        c->cnt[ci] = n;
    }
    return true;
}

static inline void idx_set(void* a, bool w32, int64_t k, int64_t v)
{
    if (w32) ((int32_t*)a)[k] = (int32_t)v;
    else ((int64_t*)a)[k] = v;
}

static inline int64_t idx_get(const void* a, bool w32, int64_t k)
{
    return w32 ? (int64_t)((const int32_t*)a)[k] : ((const int64_t*)a)[k];
}

/* An unsigned decimal index at p (no sign); NULL on no digits or > 2^62. */
static inline const char* parse_index(const char* p, const char* e, int64_t* out)
{
    uint64_t v = 0;
    const char* d0 = p;
    while (p < e && (unsigned)(*p - '0') < 10) {
        if (v > (UINT64_C(1) << 58)) return NULL;
        v = v * 10 + (uint64_t)(*p - '0');
        p++;
    }
    if (p == d0) return NULL;
    *out = (int64_t)v;
    return p;
}

#define PFAIL(code) do { c->err[ci] = (code); c->errpos[ci] = ls; goto chunk_done; } while (0)

/* Parse the coordinate entries of each chunk. */
static bool parse_coord_chunk(void* vctx, size_t lo, size_t hi)
{
    ParseCtx* c = (ParseCtx*)vctx;
    const MtxHeader* h = c->h;
    const int64_t m = h->m, n = h->n;
    const MtxField field = h->field;
    const bool skew = h->sym == MS_SKEW && !c->stored;
    const bool herm = h->sym == MS_HERMITIAN && !c->stored;
    size_t ci;
    for (ci = lo; ci < hi; ci++) {
        const char* p = c->cb[ci];
        const char* e = c->cb[ci + 1];
        int64_t k = c->off[ci], k0 = k;
        int64_t pr = -1, pc = -1, zeros = 0, offd = 0;
        bool sorted = true;
        const char* ls = p;
        c->err[ci] = PE_NONE;
        while (p < e) {
            int64_t i, j;
            ls = p;
            while (p < e && is_blank(*p)) p++;
            if (p >= e) break;
            if (*p == '\n' || *p == '%') {
                const char* nl = memchr(p, '\n', (size_t)(e - p));
                p = nl ? nl + 1 : e;
                continue;
            }
            p = parse_index(p, e, &i);
            if (!p || p >= e || !is_blank(*p)) PFAIL(PE_INDEX);
            while (p < e && is_blank(*p)) p++;
            p = parse_index(p, e, &j);
            if (!p) PFAIL(PE_INDEX);
            if (i < 1 || i > m) PFAIL(PE_ROW);
            if (j < 1 || j > n) PFAIL(PE_COL);
            i--; j--;
            if (field != MV_PATTERN) {
                if (p >= e || !is_blank(*p)) PFAIL(PE_VALUE);
                while (p < e && is_blank(*p)) p++;
                if (field == MV_REAL) {
                    double v;
                    p = sio_parse_double(p, e, &v);
                    if (!p) PFAIL(PE_VALUE);
                    ((double*)c->vals)[k] = v;
                    if (v == 0.0) zeros++;
                    else if (skew && i == j) PFAIL(PE_SKEWDIAG);
                } else if (field == MV_INTEGER) {
                    int64_t v;
                    const char* q = sio_parse_int64(p, e, &v);
                    if (!q) {
                        /* digits that overflow, or not an integer at all */
                        const char* d = p;
                        if (d < e && (*d == '-' || *d == '+')) d++;
                        PFAIL((d < e && (unsigned)(*d - '0') < 10) ? PE_INTOVF : PE_VALUE);
                    }
                    p = q;
                    if (skew && v == INT64_MIN) PFAIL(PE_INTOVF);
                    ((int64_t*)c->vals)[k] = v;
                    if (v == 0) zeros++;
                    else if (skew && i == j) PFAIL(PE_SKEWDIAG);
                } else {
                    double re, im;
                    p = sio_parse_double(p, e, &re);
                    if (!p || p >= e || !is_blank(*p)) PFAIL(PE_VALUE);
                    while (p < e && is_blank(*p)) p++;
                    p = sio_parse_double(p, e, &im);
                    if (!p) PFAIL(PE_VALUE);
                    ((double*)c->vals)[2 * k] = re;
                    ((double*)c->vals)[2 * k + 1] = im;
                    /* A Hermitian matrix has a real diagonal: mirroring and
                     * conjugating cannot make a complex one Hermitian, so it
                     * is malformed storage, as a skew diagonal entry is. */
                    if (herm && i == j && im != 0.0) PFAIL(PE_HERMDIAG);
                    if (re == 0.0 && im == 0.0) zeros++;
                    else if (skew && i == j) PFAIL(PE_SKEWDIAG);
                }
            }
            while (p < e && is_blank(*p)) p++;
            if (p < e && *p != '\n') PFAIL(PE_TRAIL);
            if (p < e) p++;
            idx_set(c->rows, c->r32, k, i);
            idx_set(c->cols, c->c32, k, j);
            if (i < pr || (i == pr && j <= pc)) sorted = false;
            if (k == k0) { c->first_r[ci] = i; c->first_c[ci] = j; }
            pr = i; pc = j;
            if (i != j) offd++;
            k++;
        }
    chunk_done:
        c->sorted[ci] = sorted;
        c->last_r[ci] = pr;
        c->last_c[ci] = pc;
        c->zeros[ci] = zeros;
        c->offdiag[ci] = offd;
    }
    return true;
}

/* Position (i, j) of the k-th stored value of an array file in column-major
 * order (general: all of each column; symmetric/hermitian: rows j..n-1 of
 * column j; skew: rows j+1..n-1). */
static void array_pos(const MtxHeader* h, bool full, int64_t k, int64_t* i, int64_t* j)
{
    if (full) { *j = k / h->m; *i = k % h->m; return; }
    {
        int64_t col = 0, start = h->sym == MS_SKEW ? 1 : 0;
        for (;;) {
            int64_t len = h->n - col - start;
            if (len < 0) len = 0;
            if (k < len) { *j = col; *i = col + start + k; return; }
            k -= len;
            col++;
        }
    }
}

/* Parse the values of an array file into the dense row-major buffer,
 * mirroring symmetric storage. */
static bool parse_array_chunk(void* vctx, size_t lo, size_t hi)
{
    ParseCtx* c = (ParseCtx*)vctx;
    const MtxHeader* h = c->h;
    const MtxField field = h->field;
    const int64_t n = h->n, m = h->m;
    const bool full = h->sym == MS_GENERAL;
    const int start = h->sym == MS_SKEW ? 1 : 0;
    size_t ci;
    for (ci = lo; ci < hi; ci++) {
        const char* p = c->cb[ci];
        const char* e = c->cb[ci + 1];
        const char* ls = p;
        int64_t i = 0, j = 0;
        c->err[ci] = PE_NONE;
        if (c->cnt[ci] > 0) array_pos(h, full, c->off[ci], &i, &j);
        while (p < e) {
            ls = p;
            while (p < e && is_blank(*p)) p++;
            if (p >= e) break;
            if (*p == '\n' || *p == '%') {
                const char* nl = memchr(p, '\n', (size_t)(e - p));
                p = nl ? nl + 1 : e;
                continue;
            }
            if (field == MV_REAL) {
                double v;
                p = sio_parse_double(p, e, &v);
                if (!p) PFAIL(PE_VALUE);
                ((double*)c->dense)[i * n + j] = v;
                if (i != j && !full)
                    ((double*)c->dense)[j * n + i] = h->sym == MS_SKEW ? -v : v;
            } else if (field == MV_INTEGER) {
                int64_t v;
                const char* q = sio_parse_int64(p, e, &v);
                if (!q) {
                    const char* d = p;
                    if (d < e && (*d == '-' || *d == '+')) d++;
                    PFAIL((d < e && (unsigned)(*d - '0') < 10) ? PE_INTOVF : PE_VALUE);
                }
                if (h->sym == MS_SKEW && v == INT64_MIN) PFAIL(PE_INTOVF);
                p = q;
                ((int64_t*)c->dense)[i * n + j] = v;
                if (i != j && !full)
                    ((int64_t*)c->dense)[j * n + i] = h->sym == MS_SKEW ? -v : v;
            } else {
                double re, im;
                double* d = (double*)c->dense;
                p = sio_parse_double(p, e, &re);
                if (!p || p >= e || !is_blank(*p)) PFAIL(PE_VALUE);
                while (p < e && is_blank(*p)) p++;
                p = sio_parse_double(p, e, &im);
                if (!p) PFAIL(PE_VALUE);
                if (h->sym == MS_HERMITIAN && i == j && im != 0.0) PFAIL(PE_HERMDIAG);
                d[2 * (i * n + j)] = re;
                d[2 * (i * n + j) + 1] = im;
                if (i != j && !full) {
                    d[2 * (j * n + i)] = h->sym == MS_SKEW ? -re : re;
                    d[2 * (j * n + i) + 1] = h->sym == MS_HERMITIAN ? -im
                                           : h->sym == MS_SKEW ? -im : im;
                }
            }
            while (p < e && is_blank(*p)) p++;
            if (p < e && *p != '\n') PFAIL(PE_TRAIL);
            if (p < e) p++;
            /* advance (i, j) in column-major order */
            if (full) { if (++i == m) { i = 0; j++; } }
            else if (++i == n) { j++; i = j + start; }
        }
    chunk_done:;
    }
    return true;
}

#undef PFAIL

/* 1-based line number of the byte at pos in the body. */
static int64_t line_of(const ParseCtx* c, const char* pos)
{
    int64_t line = c->h->body_line;
    const char* p = c->base;
    while (p < pos) {
        const char* nl = memchr(p, '\n', (size_t)(pos - p));
        if (!nl) break;
        line++;
        p = nl + 1;
    }
    return line;
}

/* Line of the entry with global index k (0-based). */
static int64_t line_of_entry(const ParseCtx* c, int64_t k)
{
    int64_t ci;
    for (ci = 0; ci < c->nchunks; ci++) {
        if (k < c->off[ci] + c->cnt[ci]) {
            const char* p = c->cb[ci];
            const char* e = c->cb[ci + 1];
            int64_t idx = c->off[ci];
            while (p < e) {
                const char* q = p;
                const char* nl;
                while (q < e && is_blank(*q)) q++;
                if (q < e && *q != '\n' && *q != '%') {
                    if (idx == k) return line_of(c, p);
                    idx++;
                }
                nl = memchr(q, '\n', (size_t)(e - q));
                p = nl ? nl + 1 : e;
            }
        }
    }
    return line_of(c, c->end);
}

static void report_parse_error(const ParseCtx* c, int64_t ci)
{
    int64_t line = line_of(c, c->errpos[ci]);
    switch (c->err[ci]) {
    case PE_INDEX: mtx_bad(line, "expected a row and a column index"); break;
    case PE_ROW: mtx_bad(line, "row index out of range 1..%lld", (long long)c->h->m); break;
    case PE_COL: mtx_bad(line, "column index out of range 1..%lld", (long long)c->h->n); break;
    case PE_VALUE: mtx_bad(line, "expected %s value", c->h->field == MV_INTEGER ? "an integer"
                           : c->h->field == MV_COMPLEX ? "a complex (two real numbers)" : "a real"); break;
    case PE_TRAIL: mtx_bad(line, "unexpected text after the entry"); break;
    case PE_INTOVF: mtx_bad(line, "integer value outside the 64-bit range"); break;
    case PE_SKEWDIAG: mtx_bad(line, "nonzero diagonal entry in a skew-symmetric matrix"); break;
    case PE_HERMDIAG: mtx_bad(line, "complex diagonal entry in a Hermitian matrix (its diagonal is real)"); break;
    default: mtx_bad(line, "invalid entry"); break;
    }
}

/* Split [base, end) into chunks at line boundaries. */
static bool make_chunks(ParseCtx* c)
{
    int64_t len = (int64_t)(c->end - c->base);
    int64_t nch = len < (int64_t)1 << 20 ? 1 : len / ((int64_t)1 << 19);
    int64_t k;
    if (nch > 256) nch = 256;
    if (nch < 1) nch = 1;
    c->nchunks = nch;
    c->cb = malloc(sizeof(const char*) * (size_t)(nch + 1));
    if (!c->cb) return false;
    c->cb[0] = c->base;
    for (k = 1; k < nch; k++) {
        const char* p = c->base + (len * k) / nch;
        const char* nl;
        if (p < c->cb[k - 1]) p = c->cb[k - 1];
        nl = memchr(p, '\n', (size_t)(c->end - p));
        c->cb[k] = nl ? nl + 1 : c->end;
    }
    c->cb[nch] = c->end;
    return true;
}

#define PCTX_ARRAYS(X) X(cnt) X(off) X(first_r) X(first_c) X(last_r) X(last_c) X(zeros) X(offdiag)

static bool ctx_alloc(ParseCtx* c)
{
    size_t n = (size_t)c->nchunks;
#define ALLOC_ONE(f) c->f = calloc(n, sizeof(int64_t)); if (!c->f) return false;
    PCTX_ARRAYS(ALLOC_ONE)
#undef ALLOC_ONE
    c->sorted = calloc(n, sizeof(bool));
    c->err = calloc(n, sizeof(int));
    c->errpos = calloc(n, sizeof(const char*));
    return c->sorted && c->err && c->errpos;
}

static void ctx_free(ParseCtx* c)
{
#define FREE_ONE(f) free(c->f);
    PCTX_ARRAYS(FREE_ONE)
#undef FREE_ONE
    free(c->sorted); free(c->err); free(c->errpos); free(c->cb);
    free(c->rows); free(c->cols); free(c->vals); free(c->dense);
}

/* ============================================================ CSR build */

typedef struct {
    MtxField field;
    size_t esz;                 /* bytes per value (0: pattern) */
    bool sum;                   /* "DuplicateEntries" -> "Sum" */
    bool drop_zeros;
    int64_t* rowptr;            /* m + 1 */
    void* colidx; bool idx32;
    void* vals;
    int64_t* newcnt;            /* per row after dedupe */
    bool ovf;                   /* integer sum overflowed (any thread) */
    bool nomem;
    bool changed;               /* some row shrank */
} RowFix;

static inline bool val_is_zero(MtxField f, const void* vals, int64_t k)
{
    switch (f) {
    case MV_REAL: return ((const double*)vals)[k] == 0.0;
    case MV_INTEGER: return ((const int64_t*)vals)[k] == 0;
    case MV_COMPLEX: return ((const double*)vals)[2 * k] == 0.0 && ((const double*)vals)[2 * k + 1] == 0.0;
    default: return false;
    }
}

/* Stable merge sort of perm[0..len) by col value. */
static void msort_perm(int64_t* perm, int64_t* tmp, int64_t len, const void* cols, bool w32, int64_t base)
{
    int64_t width, i;
    int64_t* a = perm;
    int64_t* b = tmp;
    for (width = 1; width < len; width *= 2) {
        for (i = 0; i < len; i += 2 * width) {
            int64_t lo = i, mid = i + width < len ? i + width : len;
            int64_t hi = i + 2 * width < len ? i + 2 * width : len;
            int64_t x = lo, y = mid, o = lo;
            while (x < mid && y < hi) {
                if (idx_get(cols, w32, base + a[y]) < idx_get(cols, w32, base + a[x])) b[o++] = a[y++];
                else b[o++] = a[x++];
            }
            while (x < mid) b[o++] = a[x++];
            while (y < hi) b[o++] = a[y++];
        }
        { int64_t* t = a; a = b; b = t; }
    }
    if (a != perm) memcpy(perm, a, sizeof(int64_t) * (size_t)len);
}

static bool rowfix_chunk(void* vctx, size_t lo, size_t hi)
{
    RowFix* f = (RowFix*)vctx;
    int64_t* perm = NULL;
    int64_t* tmp = NULL;
    unsigned char* vtmp = NULL;
    int64_t* ctmp = NULL;
    int64_t cap = 0;
    size_t r;
    for (r = lo; r < hi; r++) {
        int64_t b = f->rowptr[r], e = f->rowptr[r + 1], len = e - b, k, w;
        bool sorted = true;
        for (k = b + 1; k < e; k++)
            if (idx_get(f->colidx, f->idx32, k) <= idx_get(f->colidx, f->idx32, k - 1)) { sorted = false; break; }
        if (!sorted) {
            if (len > cap) {
                int64_t nc = len > 2 * cap ? len : 2 * cap;
                int64_t* p1 = realloc(perm, sizeof(int64_t) * (size_t)nc);
                int64_t* p2;
                unsigned char* p3;
                int64_t* p4;
                if (!p1) { f->nomem = true; break; }
                perm = p1;
                p2 = realloc(tmp, sizeof(int64_t) * (size_t)nc);
                if (!p2) { f->nomem = true; break; }
                tmp = p2;
                p3 = realloc(vtmp, (f->esz ? f->esz : 1) * (size_t)nc);
                if (!p3) { f->nomem = true; break; }
                vtmp = p3;
                p4 = realloc(ctmp, sizeof(int64_t) * (size_t)nc);
                if (!p4) { f->nomem = true; break; }
                ctmp = p4;
                cap = nc;
            }
            for (k = 0; k < len; k++) perm[k] = k;
            msort_perm(perm, tmp, len, f->colidx, f->idx32, b);
            for (k = 0; k < len; k++) ctmp[k] = idx_get(f->colidx, f->idx32, b + perm[k]);
            for (k = 0; k < len; k++) idx_set(f->colidx, f->idx32, b + k, ctmp[k]);
            if (f->esz) {
                unsigned char* v = (unsigned char*)f->vals;
                for (k = 0; k < len; k++) memcpy(vtmp + (size_t)k * f->esz, v + (size_t)(b + perm[k]) * f->esz, f->esz);
                memcpy(v + (size_t)b * f->esz, vtmp, (size_t)len * f->esz);
            }
        }
        /* dedupe (columns now nondecreasing) and drop zeros */
        w = b;
        for (k = b; k < e; k++) {
            int64_t col = idx_get(f->colidx, f->idx32, k);
            if (w > b && idx_get(f->colidx, f->idx32, w - 1) == col) {
                if (f->sum) {
                    if (f->field == MV_INTEGER) {
                        int64_t* v = (int64_t*)f->vals;
                        if (ci_add_i64(v[w - 1], v[k], &v[w - 1])) f->ovf = true;
                    } else if (f->field == MV_REAL) {
                        ((double*)f->vals)[w - 1] += ((double*)f->vals)[k];
                    } else if (f->field == MV_COMPLEX) {
                        ((double*)f->vals)[2 * (w - 1)] += ((double*)f->vals)[2 * k];
                        ((double*)f->vals)[2 * (w - 1) + 1] += ((double*)f->vals)[2 * k + 1];
                    }
                }
                continue;                            /* first wins otherwise */
            }
            if (w != k) {
                idx_set(f->colidx, f->idx32, w, col);
                if (f->esz)
                    memcpy((unsigned char*)f->vals + (size_t)w * f->esz,
                           (unsigned char*)f->vals + (size_t)k * f->esz, f->esz);
            }
            w++;
        }
        if (f->drop_zeros && f->esz) {
            int64_t w2 = b;
            for (k = b; k < w; k++) {
                if (val_is_zero(f->field, f->vals, k)) continue;
                if (w2 != k) {
                    idx_set(f->colidx, f->idx32, w2, idx_get(f->colidx, f->idx32, k));
                    memcpy((unsigned char*)f->vals + (size_t)w2 * f->esz,
                           (unsigned char*)f->vals + (size_t)k * f->esz, f->esz);
                }
                w2++;
            }
            w = w2;
        }
        f->newcnt[r] = w - b;
        if (w - b != len) f->changed = true;
    }
    free(perm); free(tmp); free(vtmp); free(ctmp);
    return true;
}

/* Box a value buffer when it holds non-finite numbers (or, complex, a zero
 * imaginary part: Complex[x, 0.] is the Real x), as the canonical form needs. */
static void finalize_values(MtxField field, SpValKind* kind, void** vals, int64_t nnz)
{
    int64_t k;
    if (field == MV_REAL) {
        const double* d = (const double*)*vals;
        Expr** ev;
        for (k = 0; k < nnz; k++) if (!isfinite(d[k])) break;
        if (k == nnz) return;
        ev = malloc(sizeof(Expr*) * (size_t)nnz);
        if (!ev) return;
        for (k = 0; k < nnz; k++) {
            double x = d[k];
            if (isnan(x)) ev[k] = expr_new_symbol(SYM_Indeterminate);
            else if (isinf(x)) {
                Expr* a = expr_new_integer(x > 0 ? 1 : -1);
                ev[k] = expr_new_function(expr_new_symbol(SYM_DirectedInfinity), &a, 1);
            } else ev[k] = expr_new_real(x);
        }
        free(*vals);
        *vals = ev;
        *kind = SPV_EXPR;
    } else if (field == MV_COMPLEX) {
        const double* d = (const double*)*vals;
        Expr** ev;
        for (k = 0; k < nnz; k++)
            if (!isfinite(d[2 * k]) || !isfinite(d[2 * k + 1]) || d[2 * k + 1] == 0.0) break;
        if (k == nnz) return;
        ev = malloc(sizeof(Expr*) * (size_t)nnz);
        if (!ev) return;
        for (k = 0; k < nnz; k++) {
            double re = d[2 * k], im = d[2 * k + 1];
            if (isnan(re) || isnan(im)) ev[k] = expr_new_symbol(SYM_Indeterminate);
            else if (im == 0.0 && isinf(re)) {
                Expr* a = expr_new_integer(re > 0 ? 1 : -1);
                ev[k] = expr_new_function(expr_new_symbol(SYM_DirectedInfinity), &a, 1);
            } else if (isinf(re) || isinf(im)) ev[k] = expr_new_symbol(SYM_ComplexInfinity);
            else if (im == 0.0) ev[k] = expr_new_real(re);
            else {
                Expr* args[2] = { expr_new_real(re), expr_new_real(im) };
                ev[k] = expr_new_function(expr_new_symbol(SYM_Complex), args, 2);
            }
        }
        free(*vals);
        *vals = ev;
        *kind = SPV_EXPR;
    }
}

/* Assemble the SparseArray, adopting rowptr / colidx / vals (all freed on
 * failure). */
static Expr* assemble_sparse(const MtxHeader* h, int64_t* rowptr, void* colidx, bool idx32,
                             void* vals, int64_t nnz)
{
    SparsePattern* pat = malloc(sizeof *pat);
    SpValKind kind;
    int64_t dims[2];
    Expr* bg;
    SparseArray* sa;
    if (!pat) { free(rowptr); free(colidx); free(vals); return mth_nomem_abort(); }
    /* The pattern is built in place (its fields are public, sparse.h) so the
     * parsed buffers are adopted instead of copied into sp_pattern_new's. */
    pat->refcount = 1;
    pat->nrows = h->m;
    pat->nnz = nnz;
    pat->width = 1;
    pat->idx32 = idx32;
    pat->rowptr = rowptr;
    if (nnz == 0) { free(colidx); colidx = NULL; }
    pat->colidx = colidx;
    if (h->field == MV_PATTERN) {
        int64_t k;
        int64_t* ones = malloc(sizeof(int64_t) * (size_t)(nnz ? nnz : 1));
        if (!ones) { sp_pattern_release(pat); free(vals); return mth_nomem_abort(); }
        for (k = 0; k < nnz; k++) ones[k] = 1;
        free(vals);
        vals = ones;
    }
    kind = h->field == MV_REAL ? SPV_F64 : h->field == MV_COMPLEX ? SPV_C128 : SPV_INT64;
    finalize_values(h->field, &kind, &vals, nnz);
    dims[0] = h->m;
    dims[1] = h->n;
    bg = (h->field == MV_REAL || h->field == MV_COMPLEX) ? expr_new_real(0.0) : expr_new_integer(0);
    sa = sp_new(2, dims, bg, pat, kind, vals);
    if (!sa) return mth_nomem_abort();
    return sp_to_expr(sa);
}

/* Two-pass radix scatter (stable) of the parsed entries into CSR order.
 *
 * A direct counting-sort scatter writes each entry to a random row cursor; for
 * input not already in row order (column-major files, shuffled files) that is
 * one cache miss per array per entry, which dominated the import. Instead:
 *
 *   pass 1  each input slice (in parallel) appends its entries to BUCKETS of
 *           2^shift consecutive rows -- a few hundred sequential write streams;
 *           per-(slice, bucket) offsets keep the input order inside a bucket;
 *           mirrored symmetric entries are emitted here with their
 *           transformed values;
 *   pass 2  each bucket (in parallel) counts its rows, fills its stretch of
 *           rowptr, and scatters its entries to their rows -- a working set
 *           of one bucket, which stays in cache.
 *
 * Stable throughout, so duplicates keep their input order (first wins). */
typedef struct {
    const ParseCtx* c;
    bool expand;
    int64_t nnz, m, total;
    size_t esz;
    MtxField field;
    MtxSym sym;
    int shift;                  /* bucket = row >> shift */
    int64_t nb;                 /* buckets */
    int64_t ns;                 /* input slices */
    int64_t* sb;                /* ns * nb: counts, then write offsets */
    int64_t* bstart;            /* nb + 1 */
    /* bucketed records */
    uint32_t* trow;             /* row within bucket */
    void* tcol;                 /* final column width */
    void* tval;
    /* output */
    int64_t* rowptr;
    void* colidx; bool idx32;
    void* vals;
    bool nomem;
} RadixCtx;

static inline int64_t slice_lo(const RadixCtx* x, int64_t s) { return (x->nnz * s) / x->ns; }

static bool radix_count(void* vctx, size_t lo, size_t hi)
{
    RadixCtx* x = (RadixCtx*)vctx;
    const ParseCtx* c = x->c;
    size_t s;
    for (s = lo; s < hi; s++) {
        int64_t* cnt = x->sb + (int64_t)s * x->nb;
        int64_t k, k1 = slice_lo(x, (int64_t)s + 1);
        for (k = slice_lo(x, (int64_t)s); k < k1; k++) {
            int64_t r = idx_get(c->rows, c->r32, k);
            cnt[r >> x->shift]++;
            if (x->expand) {
                int64_t cc = idx_get(c->cols, c->c32, k);
                if (cc != r) cnt[cc >> x->shift]++;
            }
        }
    }
    return true;
}

/* Value of entry k, transformed for the mirrored triangle, into dst. */
static inline void radix_val(const RadixCtx* x, int64_t k, void* dst, int64_t d, bool mirror)
{
    const void* src = x->c->vals;
    if (x->esz == 8) {
        if (!mirror || x->sym != MS_SKEW) ((int64_t*)dst)[d] = ((const int64_t*)src)[k];
        else if (x->field == MV_REAL) ((double*)dst)[d] = -((const double*)src)[k];
        else ((int64_t*)dst)[d] = -((const int64_t*)src)[k];   /* INT64_MIN refused by the parse */
    } else if (x->esz == 16) {
        double re = ((const double*)src)[2 * k], im = ((const double*)src)[2 * k + 1];
        if (mirror) {
            if (x->sym == MS_SKEW) { re = -re; im = -im; }
            else if (x->sym == MS_HERMITIAN) im = -im;
        }
        ((double*)dst)[2 * d] = re;
        ((double*)dst)[2 * d + 1] = im;
    }
}

static bool radix_pass1(void* vctx, size_t lo, size_t hi)
{
    RadixCtx* x = (RadixCtx*)vctx;
    const ParseCtx* c = x->c;
    size_t s;
    for (s = lo; s < hi; s++) {
        int64_t* off = x->sb + (int64_t)s * x->nb;
        int64_t k, k1 = slice_lo(x, (int64_t)s + 1);
        const int sh = x->shift;
        if (c->r32 && c->c32 && x->idx32 && !x->expand && x->esz == 8) {
            const int32_t* R = (const int32_t*)c->rows;
            const int32_t* C = (const int32_t*)c->cols;
            const int64_t* V = (const int64_t*)c->vals;
            int32_t* TC = (int32_t*)x->tcol;
            int64_t* TV = (int64_t*)x->tval;
            const uint32_t mask = (uint32_t)((UINT64_C(1) << sh) - 1);
            for (k = slice_lo(x, (int64_t)s); k < k1; k++) {
                int32_t r = R[k];
                int64_t d = off[r >> sh]++;
                x->trow[d] = (uint32_t)r & mask;
                TC[d] = C[k];
                TV[d] = V[k];
            }
            continue;
        }
        for (k = slice_lo(x, (int64_t)s); k < k1; k++) {
            int64_t r = idx_get(c->rows, c->r32, k);
            int64_t cc = idx_get(c->cols, c->c32, k);
            int64_t d = off[r >> sh]++;
            x->trow[d] = (uint32_t)(r - ((r >> sh) << sh));
            idx_set(x->tcol, x->idx32, d, cc);
            radix_val(x, k, x->tval, d, false);
            if (x->expand && cc != r) {
                int64_t d2 = off[cc >> sh]++;
                x->trow[d2] = (uint32_t)(cc - ((cc >> sh) << sh));
                idx_set(x->tcol, x->idx32, d2, r);
                radix_val(x, k, x->tval, d2, true);
            }
        }
    }
    return true;
}

static bool radix_pass2(void* vctx, size_t lo, size_t hi)
{
    RadixCtx* x = (RadixCtx*)vctx;
    int64_t* cur = NULL;
    int64_t cap = 0;
    size_t b;
    for (b = lo; b < hi; b++) {
        int64_t r0 = (int64_t)b << x->shift;
        int64_t r1 = r0 + ((int64_t)1 << x->shift);
        int64_t e0 = x->bstart[b], e1 = x->bstart[b + 1], nr, k, acc;
        if (r1 > x->m) r1 = x->m;
        nr = r1 - r0;
        if (nr <= 0) continue;
        if (nr > cap) {
            int64_t* t = realloc(cur, sizeof(int64_t) * (size_t)nr);
            if (!t) { x->nomem = true; break; }
            cur = t;
            cap = nr;
        }
        memset(cur, 0, sizeof(int64_t) * (size_t)nr);
        for (k = e0; k < e1; k++) cur[x->trow[k]]++;
        acc = e0;
        for (k = 0; k < nr; k++) {
            int64_t t = cur[k];
            x->rowptr[r0 + k] = acc;
            cur[k] = acc;
            acc += t;
        }
        if (x->idx32 && x->esz == 8) {
            const int32_t* TC = (const int32_t*)x->tcol;
            const int64_t* TV = (const int64_t*)x->tval;
            int32_t* CI = (int32_t*)x->colidx;
            int64_t* VO = (int64_t*)x->vals;
            for (k = e0; k < e1; k++) {
                int64_t d = cur[x->trow[k]]++;
                CI[d] = TC[k];
                VO[d] = TV[k];
            }
        } else {
            for (k = e0; k < e1; k++) {
                int64_t d = cur[x->trow[k]]++;
                idx_set(x->colidx, x->idx32, d, idx_get(x->tcol, x->idx32, k));
                if (x->esz) memcpy((unsigned char*)x->vals + (size_t)d * x->esz,
                                   (const unsigned char*)x->tval + (size_t)k * x->esz, x->esz);
            }
        }
    }
    free(cur);
    return true;
}

/* CSR row starts of entries already in strict row-major order: rowptr[r] is
 * the first entry whose row is >= r. Each chunk of entries writes the starts
 * of the rows its transitions cross, so the writes are disjoint. */
typedef struct {
    const ParseCtx* c;
    int64_t nnz, m, nchunks;
    int64_t* rowptr;
} RowStart;

static bool rowstart_chunk(void* vctx, size_t lo, size_t hi)
{
    RowStart* rs = (RowStart*)vctx;
    size_t ci;
    for (ci = lo; ci < hi; ci++) {
        int64_t k0 = (rs->nnz * (int64_t)ci) / rs->nchunks;
        int64_t k1 = (rs->nnz * (int64_t)(ci + 1)) / rs->nchunks;
        int64_t prev = k0 == 0 ? -1 : idx_get(rs->c->rows, rs->c->r32, k0 - 1), k, r;
        for (k = k0; k < k1; k++) {
            int64_t row = idx_get(rs->c->rows, rs->c->r32, k);
            for (r = prev + 1; r <= row; r++) rs->rowptr[r] = k;
            prev = row;
        }
        if (ci + 1 == (size_t)rs->nchunks)
            for (r = prev + 1; r <= rs->m; r++) rs->rowptr[r] = rs->nnz;
    }
    return true;
}

/* The coordinate import proper, after the parse. */
static Expr* build_coord(ParseCtx* c, bool sum)
{
    const MtxHeader* h = c->h;
    const int64_t m = h->m, n = h->n, nnz = h->nnz;
    const bool expand = h->sym != MS_GENERAL && !c->stored;
    const size_t esz = h->field == MV_PATTERN ? 0 : h->field == MV_COMPLEX ? 16 : 8;
    const bool idx32 = n <= INT32_MAX;
    int64_t zeros = 0, offd = 0, ci, k;
    bool all_sorted = true;
    int64_t* rowptr;
    bool nomem;
    void* colidx;
    void* vals;
    int64_t total;
    int64_t lr = -1, lcol = -1;

    for (ci = 0; ci < c->nchunks; ci++) {
        zeros += c->zeros[ci];
        offd += c->offdiag[ci];
        if (c->cnt[ci] == 0) continue;
        if (!c->sorted[ci]) all_sorted = false;
        if (lr >= 0 && (c->first_r[ci] < lr || (c->first_r[ci] == lr && c->first_c[ci] <= lcol)))
            all_sorted = false;
        lr = c->last_r[ci];
        lcol = c->last_c[ci];
    }

    rowptr = (int64_t*)sio_buf_alloc(m + 1, sizeof(int64_t), &nomem);
    if (!rowptr) return mth_nomem_exception();

    if (!expand && all_sorted) {
        /* Strict row-major order: the parsed arrays ARE the CSR buffers. */
        {   /* rowptr[r] = first entry with row >= r, row transitions found in parallel */
            RowStart rs;
            rs.c = c; rs.nnz = nnz; rs.m = m; rs.rowptr = rowptr;
            rs.nchunks = nnz < ((int64_t)1 << 18) ? 1 : 64;
            nd_parallel_for_grain((size_t)rs.nchunks, 1, rowstart_chunk, &rs);
        }
        colidx = c->cols; c->cols = NULL;
        vals = c->vals; c->vals = NULL;
        total = nnz;
        if (zeros > 0 && esz) {
            /* compact out the explicit zeros */
            int64_t r, w = 0;
            int64_t start = 0;
            for (r = 0; r < m; r++) {
                int64_t e = rowptr[r + 1];
                for (k = start; k < e; k++) {
                    if (val_is_zero(h->field, vals, k)) continue;
                    if (w != k) {
                        idx_set(colidx, idx32, w, idx_get(colidx, idx32, k));
                        memcpy((unsigned char*)vals + (size_t)w * esz, (unsigned char*)vals + (size_t)k * esz, esz);
                    }
                    w++;
                }
                start = e;
                rowptr[r + 1] = w;
            }
            total = w;
        }
        free(c->rows); c->rows = NULL;
        return assemble_sparse(h, rowptr, colidx, idx32, vals, total);
    }

    /* Stable radix scatter by row, mirroring symmetric storage (RadixCtx). */
    if (ci_add_i64(nnz, expand ? offd : 0, &total)) { free(rowptr); return mth_nomem_abort(); }
    {
        RadixCtx x;
        int64_t s2, b2, acc;
        size_t isz = idx32 ? sizeof(int32_t) : sizeof(int64_t);
        memset(&x, 0, sizeof x);
        x.c = c; x.expand = expand; x.nnz = nnz; x.m = m; x.total = total;
        x.esz = esz; x.field = h->field; x.sym = h->sym; x.idx32 = idx32;
        x.shift = 0;
        while ((m >> x.shift) > 1024) x.shift++;
        x.nb = ((m - 1) >> x.shift) + 1;
        x.ns = nnz < ((int64_t)1 << 18) ? 1 : 32;
        x.sb = calloc((size_t)(x.ns * x.nb), sizeof(int64_t));
        x.bstart = malloc(sizeof(int64_t) * (size_t)(x.nb + 1));
        x.trow = (uint32_t*)sio_buf_alloc(total, sizeof(uint32_t), &nomem);
        x.tcol = x.trow ? sio_buf_alloc(total, isz, &nomem) : NULL;
        x.tval = (x.tcol && esz) ? sio_buf_alloc(total, esz, &nomem) : NULL;
        if (!x.sb || !x.bstart || !x.trow || !x.tcol || (esz && !x.tval)) {
            free(x.sb); free(x.bstart); free(x.trow); free(x.tcol); free(x.tval); free(rowptr);
            return nomem ? mth_nomem_exception() : mth_nomem_abort();
        }
        nd_parallel_for_grain((size_t)x.ns, 1, radix_count, &x);
        /* offsets: bucket-major, slice-minor (input order inside a bucket) */
        acc = 0;
        for (b2 = 0; b2 < x.nb; b2++) {
            x.bstart[b2] = acc;
            for (s2 = 0; s2 < x.ns; s2++) {
                int64_t t = x.sb[s2 * x.nb + b2];
                x.sb[s2 * x.nb + b2] = acc;
                acc += t;
            }
        }
        x.bstart[x.nb] = acc;
        nd_parallel_for_grain((size_t)x.ns, 1, radix_pass1, &x);
        free(c->rows); c->rows = NULL;
        /* Polls between the phases: each is a pass over every entry, and an
         * interrupt or TimeConstrained must not wait for all of them. */
        if (sio_should_stop()) {
            free(x.sb); free(x.bstart); free(x.trow); free(x.tcol); free(x.tval); free(rowptr);
            return sio_failed();
        }
        free(c->cols); c->cols = NULL;
        free(c->vals); c->vals = NULL;
        colidx = sio_buf_alloc(total, isz, &nomem);
        vals = (colidx && esz) ? sio_buf_alloc(total, esz, &nomem) : NULL;
        if (!colidx || (esz && !vals)) {
            free(x.sb); free(x.bstart); free(x.trow); free(x.tcol); free(x.tval); free(rowptr);
            free(colidx); free(vals);
            return mth_nomem_exception();
        }
        x.rowptr = rowptr; x.colidx = colidx; x.vals = vals;
        nd_parallel_for_grain((size_t)x.nb, 1, radix_pass2, &x);
        rowptr[m] = total;
        free(x.sb); free(x.bstart); free(x.trow); free(x.tcol); free(x.tval);
        if (x.nomem) { free(rowptr); free(colidx); free(vals); return mth_nomem_abort(); }
        if (sio_should_stop()) { free(rowptr); free(colidx); free(vals); return sio_failed(); }
    }
    free(c->rows); c->rows = NULL;
    free(c->cols); c->cols = NULL;
    free(c->vals); c->vals = NULL;

    {
        RowFix f;
        memset(&f, 0, sizeof f);
        f.field = h->field;
        f.esz = esz;
        f.sum = sum && h->field != MV_PATTERN;
        f.drop_zeros = zeros > 0 || f.sum;
        f.rowptr = rowptr;
        f.colidx = colidx;
        f.idx32 = idx32;
        f.vals = vals;
        f.newcnt = (int64_t*)sio_buf_alloc(m > 0 ? m : 1, sizeof(int64_t), &nomem);
        if (!f.newcnt) { free(rowptr); free(colidx); free(vals); return mth_nomem_exception(); }
        nd_parallel_for_grain((size_t)m, 4096, rowfix_chunk, &f);
        if (f.nomem) { free(f.newcnt); free(rowptr); free(colidx); free(vals); return mth_nomem_abort(); }
        if (sio_should_stop()) { free(f.newcnt); free(rowptr); free(colidx); free(vals); return sio_failed(); }
        if (f.ovf) {
            free(f.newcnt); free(rowptr); free(colidx); free(vals);
            mtx_bad(0, "the sum of duplicate integer entries overflows 64 bits");
            return sio_failed();
        }
        if (f.changed) {
            int64_t r, w = 0;
            for (r = 0; r < m; r++) {
                int64_t b = rowptr[r], len = f.newcnt[r];
                if (w != b && len > 0) {
                    if (idx32) memmove((int32_t*)colidx + w, (int32_t*)colidx + b, sizeof(int32_t) * (size_t)len);
                    else memmove((int64_t*)colidx + w, (int64_t*)colidx + b, sizeof(int64_t) * (size_t)len);
                    if (esz) memmove((unsigned char*)vals + (size_t)w * esz, (unsigned char*)vals + (size_t)b * esz, (size_t)len * esz);
                }
                rowptr[r] = w;
                w += len;
            }
            rowptr[m] = w;
            total = w;
        }
        free(f.newcnt);
    }
    (void)n;
    return assemble_sparse(h, rowptr, colidx, idx32, vals, total);
}

/* The file's bytes: memory-mapped where the platform allows (no copy; the
 * page cache is read in place, and the faults are taken by the parsing
 * workers in parallel), else read in one block. */
typedef struct { char* p; int64_t len; bool mapped; } MtxFile;

static bool mtx_open_file(const char* path, MtxFile* f, bool* nomem)
{
    *nomem = false;
    f->mapped = false;
#ifndef _WIN32
    {
        int fd = open(path, O_RDONLY);
        struct stat st;
        if (fd >= 0 && fstat(fd, &st) == 0 && st.st_size > 0) {
            void* m = mmap(NULL, (size_t)st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
            close(fd);
            if (m != MAP_FAILED) {
                f->p = (char*)m;
                f->len = (int64_t)st.st_size;
                f->mapped = true;
                return true;
            }
        } else if (fd >= 0) {
            close(fd);
        }
    }
#endif
    f->p = sio_read_file(path, &f->len, nomem);
    return f->p != NULL;
}

static void mtx_close_file(MtxFile* f)
{
#ifndef _WIN32
    if (f->mapped) { munmap(f->p, (size_t)f->len); f->p = NULL; return; }
#endif
    free(f->p);
    f->p = NULL;
}

/* Read and parse a whole file. */
static Expr* mtx_read_data(const SioRequest* rq)
{
    int64_t len = 0, ci;
    bool nomem = false;
    char* buf;
    MtxHeader h;
    ParseCtx c;
    int st;
    bool stored = false, sum = false;
    Expr* out = NULL;
    int64_t total = 0;
    MtxFile file;

    {
        const char* s;
        if (sio_opt_string(rq, "MatrixStructure", &s)) {
            if (strcmp(s, "Stored") == 0) stored = true;
            else if (strcmp(s, "Automatic") != 0 && strcmp(s, "Expanded") != 0) {
                mth_message("Import", "optx", "Value %s of option \"MatrixStructure\" should be \"Expanded\" or \"Stored\".", s);
                return sio_failed();
            }
        }
        if (sio_opt_string(rq, "DuplicateEntries", &s)) {
            if (strcmp(s, "Sum") == 0) sum = true;
            else if (strcmp(s, "First") != 0) {
                mth_message("Import", "optx", "Value %s of option \"DuplicateEntries\" should be \"First\" or \"Sum\".", s);
                return sio_failed();
            }
        }
    }

    sio_numfmt_init();
    if (!mtx_open_file(rq->path, &file, &nomem)) return nomem ? mth_nomem_exception() : sio_failed();
    buf = file.p;
    len = file.len;
    st = parse_header(buf, len, &h, true);
    if (st <= 0) { mtx_close_file(&file); return sio_failed(); }

    memset(&c, 0, sizeof c);
    c.base = buf + h.body_off;
    c.end = buf + len;
    c.h = &h;
    c.stored = stored;

    /* Each entry needs at least "i j\n" (4 bytes, pattern), "i j v\n" (6) or
     * a value and a newline (2; complex 4) in an array file: an entry count the
     * body cannot hold is refused before anything is allocated. */
    {
        int64_t minb = h.layout == MF_ARRAY ? (h.field == MV_COMPLEX ? 4 : 2)
                     : (h.field == MV_PATTERN ? 4 : h.field == MV_COMPLEX ? 8 : 6);
        int64_t need;
        if (ci_mul_i64(h.nnz, minb, &need) || need > (int64_t)(c.end - c.base) + 1) {
            mtx_bad(h.body_line - 1, "the size line declares %lld entries, more than the rest of the file can hold",
                    (long long)h.nnz);
            header_free(&h); mtx_close_file(&file);
            return sio_failed();
        }
    }

    if (h.m == 0 || h.n == 0) {
        /* No elements: an empty matrix is the nested empty List, as
         * SparseArray[{}, {m, 0}] is. Entries in the body are an error. */
        int64_t dims[2];
        if (h.nnz > 0 && h.layout == MF_COORD) {
            mtx_bad(h.body_line - 1, "a %lld x %lld matrix cannot have %lld entries",
                    (long long)h.m, (long long)h.n, (long long)h.nnz);
            header_free(&h); mtx_close_file(&file);
            return sio_failed();
        }
        dims[0] = h.m; dims[1] = h.n;
        header_free(&h); mtx_close_file(&file);
        return sio_wrap(NULL, NDT_FLOAT64, 2, dims, rq->array_type);
    }

    if (!make_chunks(&c) || !ctx_alloc(&c)) { ctx_free(&c); header_free(&h); mtx_close_file(&file); return mth_nomem_abort(); }
    nd_parallel_for_grain((size_t)c.nchunks, 1, count_chunk, &c);
    for (ci = 0; ci < c.nchunks; ci++) { c.off[ci] = total; total += c.cnt[ci]; }
    if (total != h.nnz) {
        if (total < h.nnz)
            mtx_bad(line_of(&c, c.end), "the size line declares %lld entries but the file holds %lld",
                    (long long)h.nnz, (long long)total);
        else
            mtx_bad(line_of_entry(&c, h.nnz), "more entries than the %lld the size line declares",
                    (long long)h.nnz);
        goto fail;
    }
    if (sio_should_stop()) goto fail;

    if (h.layout == MF_COORD) {
        c.r32 = h.m <= INT32_MAX;
        c.c32 = h.n <= INT32_MAX;
        c.rows = sio_buf_alloc(h.nnz, c.r32 ? 4 : 8, &nomem);
        c.cols = c.rows ? sio_buf_alloc(h.nnz, c.c32 ? 4 : 8, &nomem) : NULL;
        if (c.cols && h.field != MV_PATTERN)
            c.vals = sio_buf_alloc(h.nnz, h.field == MV_COMPLEX ? 16 : 8, &nomem);
        if (!c.rows || !c.cols || (h.field != MV_PATTERN && !c.vals)) {
            ctx_free(&c); header_free(&h); mtx_close_file(&file);
            return mth_nomem_exception();
        }
        nd_parallel_for_grain((size_t)c.nchunks, 1, parse_coord_chunk, &c);
    } else {
        int64_t cnt;
        size_t esz = h.field == MV_COMPLEX ? 16 : 8;
        if (ci_mul_i64(h.m, h.n, &cnt)) { mtx_bad(0, "the matrix size overflows"); goto fail; }
        c.dense = sio_buf_alloc(cnt, esz, &nomem);
        if (!c.dense) { ctx_free(&c); header_free(&h); mtx_close_file(&file); return mth_nomem_exception(); }
        if (h.sym == MS_SKEW) memset(c.dense, 0, (size_t)cnt * esz);   /* the diagonal */
        nd_parallel_for_grain((size_t)c.nchunks, 1, parse_array_chunk, &c);
    }
    for (ci = 0; ci < c.nchunks; ci++)
        if (c.err[ci] != PE_NONE) { report_parse_error(&c, ci); goto fail; }
    if (sio_should_stop()) goto fail;

    if (h.layout == MF_COORD) {
        out = build_coord(&c, sum);
    } else {
        int64_t dims[2];
        NDType dt = h.field == MV_INTEGER ? NDT_INT64 : h.field == MV_COMPLEX ? NDT_COMPLEX64 : NDT_FLOAT64;
        dims[0] = h.m; dims[1] = h.n;
        out = sio_wrap(c.dense, dt, 2, dims, rq->array_type);
        c.dense = NULL;
    }
    ctx_free(&c);
    header_free(&h);
    mtx_close_file(&file);
    return out;

fail:
    ctx_free(&c);
    header_free(&h);
    mtx_close_file(&file);
    return sio_failed();
}

/* Header-only elements read a prefix of the file (growing it if the comments
 * run long). */
static char* read_prefix(const char* path, int64_t want, int64_t* got, bool* eof)
{
    FILE* f = fopen(path, "rb");
    char* buf;
    size_t n;
    if (!f) { mth_message("Import", "nffil", "File %s not found during Import.", path); return NULL; }
    buf = malloc((size_t)want + 1);
    if (!buf) { fclose(f); return NULL; }
    n = fread(buf, 1, (size_t)want, f);
    *eof = n < (size_t)want;
    fclose(f);
    buf[n] = '\0';
    *got = (int64_t)n;
    return buf;
}

static Expr* comments_expr(const char* buf, const MtxHeader* h)
{
    Expr** items = malloc(sizeof(Expr*) * (size_t)(h->ncomments ? h->ncomments : 1));
    int64_t i;
    Expr* out;
    if (!items) return mth_nomem_abort();
    for (i = 0; i < h->ncomments; i++) {
        size_t L = (size_t)h->com_len[i];
        char* s = malloc(L + 1);
        if (!s) { items[i] = expr_new_string(""); continue; }
        memcpy(s, buf + h->com_off[i], L);
        s[L] = '\0';
        items[i] = expr_new_string(s);
        free(s);
    }
    out = sio_list(items, (size_t)h->ncomments);
    free(items);
    return out;
}

Expr* sio_mtx_import(const SioRequest* rq)
{
    const char* el = rq->elem;
    if (el == NULL || strcmp(el, "Data") == 0) {
        if (rq->nelem_args > 0) return sio_noelem(el ? el : "Data", rq->fmt);
        return mtx_read_data(rq);
    }
    {
        static const char* const meta[] = { "Comments", "DataFormat", "Dimensions", "Header",
                                            "MatrixStructure", "NonzeroCount", "Summary", NULL };
        int i;
        int64_t want = 1 << 16, got = 0;
        bool eof = false;
        char* buf;
        MtxHeader h;
        int st;
        Expr* out;
        for (i = 0; meta[i]; i++) if (strcmp(el, meta[i]) == 0) break;
        if (!meta[i] || rq->nelem_args > 0) return sio_noelem(el, rq->fmt);
        sio_numfmt_init();
        for (;;) {
            buf = read_prefix(rq->path, want, &got, &eof);
            if (!buf) return sio_failed();
            st = parse_header(buf, got, &h, eof);
            if (st != 0) break;
            free(buf);
            if (want > ((int64_t)1 << 40)) return sio_failed();
            want *= 8;
        }
        if (st < 0) { free(buf); return sio_failed(); }
        if (strcmp(el, "Comments") == 0) out = comments_expr(buf, &h);
        else if (strcmp(el, "DataFormat") == 0) out = sio_str(field_name(h.field));
        else if (strcmp(el, "Dimensions") == 0) {
            int64_t d[2]; d[0] = h.m; d[1] = h.n;
            out = sio_dims_expr(2, d);
        }
        else if (strcmp(el, "NonzeroCount") == 0) out = sio_int(h.nnz);
        else if (strcmp(el, "MatrixStructure") == 0) out = sio_str(structure_name(h.sym));
        else if (strcmp(el, "Header") == 0) {
            Expr* k[4]; Expr* v[4];
            k[0] = sio_str("Object"); v[0] = sio_str(h.w_obj);
            k[1] = sio_str("Format"); v[1] = sio_str(h.w_fmt);
            k[2] = sio_str("Field"); v[2] = sio_str(h.w_field);
            k[3] = sio_str("Symmetry"); v[3] = sio_str(h.w_sym);
            out = sio_assoc(k, v, 4);
        } else {
            Expr* k[7]; Expr* v[7];
            int64_t d[2]; d[0] = h.m; d[1] = h.n;
            k[0] = sio_str("Format"); v[0] = sio_str("MTX");
            k[1] = sio_str("Layout"); v[1] = sio_str(h.layout == MF_COORD ? "Coordinate" : "Array");
            k[2] = sio_str("Dimensions"); v[2] = sio_dims_expr(2, d);
            k[3] = sio_str("NonzeroCount"); v[3] = sio_int(h.nnz);
            k[4] = sio_str("DataFormat"); v[4] = sio_str(field_name(h.field));
            k[5] = sio_str("MatrixStructure"); v[5] = sio_str(structure_name(h.sym));
            k[6] = sio_str("FileSize"); v[6] = sio_int(sio_file_size(rq->path));
            out = sio_assoc(k, v, 7);
        }
        header_free(&h);
        free(buf);
        return out;
    }
}

/* ================================================================= export */

/* What is written: a typed value buffer (one of three kinds) over either a
 * CSR pattern or a dense row-major matrix. */
typedef struct {
    MtxField field;             /* MV_INTEGER (int64 vals), MV_REAL (double), MV_COMPLEX (2 double), MV_PATTERN */
    MtxSym sym;
    bool sparse;
    int64_t m, n;
    /* sparse */
    const int64_t* rowptr;
    const void* colidx; bool idx32;
    bool vector;                /* rank-1 SparseArray: one pseudo-row, written as m x 1 */
    /* values (sparse: nnz; dense: m * n) */
    const void* vals;
    NDType vdt;                 /* storage of vals: NDT_INT64 / FLOAT64 / FLOAT32 / COMPLEX64 / COMPLEX32 */
    int64_t nvals;
    bool coord_dense;           /* dense data written as coordinate */
    bool swap;                  /* the CSR is of the TRANSPOSE: write (col, row), giving column-major order */
} MtxOut;

/* Value k as (re, im) doubles / an int64. */
static inline void out_val(const MtxOut* o, int64_t k, double* re, double* im)
{
    switch (o->vdt) {
    case NDT_FLOAT64: *re = ((const double*)o->vals)[k]; *im = 0; break;
    case NDT_FLOAT32: *re = (double)((const float*)o->vals)[k]; *im = 0; break;
    case NDT_COMPLEX64: *re = ((const double*)o->vals)[2 * k]; *im = ((const double*)o->vals)[2 * k + 1]; break;
    case NDT_COMPLEX32: *re = (double)((const float*)o->vals)[2 * k]; *im = (double)((const float*)o->vals)[2 * k + 1]; break;
    default: *re = (double)((const int64_t*)o->vals)[k]; *im = 0; break;
    }
}

static inline bool out_zero(const MtxOut* o, int64_t k)
{
    if (o->vdt == NDT_INT64) return ((const int64_t*)o->vals)[k] == 0;
    {
        double re, im;
        out_val(o, k, &re, &im);
        return re == 0.0 && im == 0.0;
    }
}

/* Relation of value a to value b: bit 0 equal, bit 1 negated, bit 2 conjugate. */
static inline int val_relation(const MtxOut* o, int64_t a, int64_t b)
{
    int rel = 0;
    if (o->vdt == NDT_INT64) {
        int64_t x = ((const int64_t*)o->vals)[a], y = ((const int64_t*)o->vals)[b];
        if (x == y) rel |= 1 | 4;
        if (y != INT64_MIN && x == -y) rel |= 2;
        return rel;
    }
    {
        double xr, xi, yr, yi;
        out_val(o, a, &xr, &xi);
        out_val(o, b, &yr, &yi);
        if (xr == yr && xi == yi) rel |= 1;
        if (xr == -yr && xi == -yi) rel |= 2;
        if (xr == yr && xi == -yi) rel |= 4;
    }
    return rel;
}

typedef struct {
    const MtxOut* o;
    int* ok;                    /* per chunk: bit 0 symmetric, 1 skew, 2 hermitian */
    int64_t nchunks;
} SymCtx;

static bool sym_chunk(void* vctx, size_t lo, size_t hi)
{
    SymCtx* s = (SymCtx*)vctx;
    const MtxOut* o = s->o;
    size_t ci;
    for (ci = lo; ci < hi; ci++) {
        int64_t r0 = (int64_t)((o->m * (int64_t)ci) / s->nchunks);
        int64_t r1 = (int64_t)((o->m * (int64_t)(ci + 1)) / s->nchunks);
        int ok = 1 | 2 | 4;
        int64_t r;
        for (r = 0; ok && r0 + r < r1; r++) {
            int64_t i = r0 + r;
            if (o->sparse) {
                int64_t k;
                for (k = o->rowptr[i]; ok && k < o->rowptr[i + 1]; k++) {
                    int64_t j = idx_get(o->colidx, o->idx32, k);
                    if (j == i) {
                        double re, im;
                        ok &= ~2;                         /* skew: no diagonal */
                        if (o->field == MV_PATTERN) continue;
                        out_val(o, k, &re, &im);
                        if (im != 0.0) ok &= ~4;          /* hermitian: real diagonal */
                        continue;
                    }
                    {   /* binary search (j, i) in row j */
                        int64_t lo2 = o->rowptr[j], hi2 = o->rowptr[j + 1] - 1, t = -1;
                        while (lo2 <= hi2) {
                            int64_t mid = lo2 + (hi2 - lo2) / 2;
                            int64_t cm = idx_get(o->colidx, o->idx32, mid);
                            if (cm == i) { t = mid; break; }
                            if (cm < i) lo2 = mid + 1; else hi2 = mid - 1;
                        }
                        if (t < 0) { ok = 0; break; }
                        if (o->field != MV_PATTERN) ok &= val_relation(o, k, t);
                    }
                }
            } else {
                int64_t j;
                for (j = 0; ok && j <= i; j++) {
                    int64_t a = i * o->n + j, b = j * o->n + i;
                    if (i == j) {
                        double re, im;
                        if (!out_zero(o, a)) ok &= ~2;
                        out_val(o, a, &re, &im);
                        if (im != 0.0) ok &= ~4;
                    } else {
                        ok &= val_relation(o, a, b);
                    }
                }
            }
        }
        s->ok[ci] = ok;
    }
    return true;
}

/* Which symmetric structures hold (bit 0 symmetric, 1 skew, 2 hermitian). */
static int detect_structure(const MtxOut* o)
{
    SymCtx s;
    int all = 1 | 2 | 4;
    int64_t ci;
    if (o->m != o->n || o->vector) return 0;
    s.o = o;
    s.nchunks = o->m < 64 ? 1 : 64;
    s.ok = calloc((size_t)s.nchunks, sizeof(int));
    if (!s.ok) return 0;
    nd_parallel_for_grain((size_t)s.nchunks, 1, sym_chunk, &s);
    for (ci = 0; ci < s.nchunks; ci++) all &= s.ok[ci];
    free(s.ok);
    return all;
}

/* ---- formatting ---------------------------------------------------------- */

typedef struct {
    const MtxOut* o;
    /* items: sparse -> entry indices [k0, k1); dense array -> stored element
     * ordinals; dense coordinate -> element indices row-major */
    int64_t base;               /* first item of this block */
    int64_t nitems;             /* items in this block */
    int64_t nchunks;
    char** bufs;                /* per chunk */
    size_t* lens;
    size_t maxline;
} FmtCtx;

static inline char* put_val(const MtxOut* o, int64_t k, char* p, bool negate_im_unused)
{
    (void)negate_im_unused;
    if (o->field == MV_PATTERN) return p;
    *p++ = ' ';
    if (o->field == MV_INTEGER) {
        p += sio_format_int64(((const int64_t*)o->vals)[k], p);
    } else {
        double re, im;
        out_val(o, k, &re, &im);
        p += sio_format_double(re, p);
        if (o->field == MV_COMPLEX) {
            *p++ = ' ';
            p += sio_format_double(im, p);
        }
    }
    return p;
}

/* Row of sparse entry k (binary search in rowptr). */
static int64_t row_of_entry(const MtxOut* o, int64_t k)
{
    int64_t lo = 0, hi = o->m - 1;
    while (lo < hi) {
        int64_t mid = lo + (hi - lo + 1) / 2;
        if (o->rowptr[mid] <= k) lo = mid; else hi = mid - 1;
    }
    return lo;
}

static bool fmt_sparse_chunk(void* vctx, size_t lo, size_t hi)
{
    FmtCtx* f = (FmtCtx*)vctx;
    const MtxOut* o = f->o;
    size_t ci;
    for (ci = lo; ci < hi; ci++) {
        int64_t k0 = f->base + (f->nitems * (int64_t)ci) / f->nchunks;
        int64_t k1 = f->base + (f->nitems * (int64_t)(ci + 1)) / f->nchunks;
        char* p = f->bufs[ci];
        int64_t nrows = o->vector ? 1 : o->m;
        int64_t r = k0 < k1 ? (o->vector ? 0 : row_of_entry(o, k0)) : 0, k;
        for (k = k0; k < k1; k++) {
            int64_t j;
            while (r + 1 < nrows && o->rowptr[r + 1] <= k) r++;
            j = idx_get(o->colidx, o->idx32, k);
            if (o->vector) {
                p += sio_format_int64(j + 1, p);
                *p++ = ' '; *p++ = '1';
            } else if (o->swap) {
                /* entry (r, j) of the transpose is (j, r) of the matrix */
                if (o->sym != MS_GENERAL && (o->sym == MS_SKEW ? j <= r : j < r)) continue;
                p += sio_format_int64(j + 1, p);
                *p++ = ' ';
                p += sio_format_int64(r + 1, p);
            } else {
                if (o->sym != MS_GENERAL && (o->sym == MS_SKEW ? j >= r : j > r)) continue;
                p += sio_format_int64(r + 1, p);
                *p++ = ' ';
                p += sio_format_int64(j + 1, p);
            }
            p = put_val(o, k, p, false);
            *p++ = '\n';
        }
        f->lens[ci] = (size_t)(p - f->bufs[ci]);
    }
    return true;
}

/* Dense array: item t is the t-th stored value in column-major order. */
static bool fmt_dense_array_chunk(void* vctx, size_t lo, size_t hi)
{
    FmtCtx* f = (FmtCtx*)vctx;
    const MtxOut* o = f->o;
    MtxHeader hh;
    size_t ci;
    memset(&hh, 0, sizeof hh);
    hh.m = o->m; hh.n = o->n; hh.sym = o->sym;
    for (ci = lo; ci < hi; ci++) {
        int64_t t0 = f->base + (f->nitems * (int64_t)ci) / f->nchunks;
        int64_t t1 = f->base + (f->nitems * (int64_t)(ci + 1)) / f->nchunks;
        char* p = f->bufs[ci];
        int64_t i = 0, j = 0, t;
        const bool full = o->sym == MS_GENERAL;
        const int start = o->sym == MS_SKEW ? 1 : 0;
        if (t0 < t1) array_pos(&hh, full, t0, &i, &j);
        for (t = t0; t < t1; t++) {
            char* q = put_val(o, o->vector ? i : i * o->n + j, p, false);
            /* put_val wrote a leading space: drop it for array lines */
            memmove(p, p + 1, (size_t)(q - p - 1));
            p = q - 1;
            *p++ = '\n';
            if (full) { if (++i == o->m) { i = 0; j++; } }
            else if (++i == o->n) { j++; i = j + start; }
        }
        f->lens[ci] = (size_t)(p - f->bufs[ci]);
    }
    return true;
}

/* Dense coordinate: item t is element t in row-major order (zeros skipped). */
static bool fmt_dense_coord_chunk(void* vctx, size_t lo, size_t hi)
{
    FmtCtx* f = (FmtCtx*)vctx;
    const MtxOut* o = f->o;
    size_t ci;
    for (ci = lo; ci < hi; ci++) {
        int64_t t0 = f->base + (f->nitems * (int64_t)ci) / f->nchunks;
        int64_t t1 = f->base + (f->nitems * (int64_t)(ci + 1)) / f->nchunks;
        char* p = f->bufs[ci];
        int64_t t;
        for (t = t0; t < t1; t++) {
            int64_t i = t / o->n, j = t % o->n;
            if (o->sym != MS_GENERAL && (o->sym == MS_SKEW ? j >= i : j > i)) continue;
            if (out_zero(o, t)) continue;
            p += sio_format_int64(i + 1, p);
            *p++ = ' ';
            p += sio_format_int64(j + 1, p);
            p = put_val(o, t, p, false);
            *p++ = '\n';
        }
        f->lens[ci] = (size_t)(p - f->bufs[ci]);
    }
    return true;
}

static int digits_of(int64_t v) { char b[24]; return sio_format_int64(v, b); }

/* Count the entries that will be written. */
static int64_t count_written(const MtxOut* o)
{
    int64_t cnt = 0, i, k;
    if (o->sparse) {
        if (o->vector || o->sym == MS_GENERAL) return o->nvals;
        for (i = 0; i < o->m; i++)
            for (k = o->rowptr[i]; k < o->rowptr[i + 1]; k++) {
                int64_t j = idx_get(o->colidx, o->idx32, k);
                if (o->swap ? (o->sym == MS_SKEW ? j > i : j >= i)
                            : (o->sym == MS_SKEW ? j < i : j <= i)) cnt++;
            }
        return cnt;
    }
    if (!o->coord_dense) {
        if (o->sym == MS_GENERAL) return o->m * o->n;
        if (o->sym == MS_SKEW) return o->n * (o->n - 1) / 2;
        return o->n * (o->n + 1) / 2;
    }
    for (i = 0; i < o->m * o->n; i++) {
        int64_t r = i / o->n, j = i % o->n;
        if (o->sym != MS_GENERAL && (o->sym == MS_SKEW ? j >= r : j > r)) continue;
        if (!out_zero(o, i)) cnt++;
    }
    return cnt;
}

#ifndef _WIN32
/* Parallel positional writes of one formatted block: the chunks' file offsets
 * are known once they are formatted, so the workers copy them into the page
 * cache concurrently instead of one fwrite after another. */
typedef struct {
    const FmtCtx* f;
    int fd;
    const int64_t* offs;
    bool* ok;
} PwCtx;

static bool pwrite_chunk(void* vctx, size_t lo, size_t hi)
{
    PwCtx* w = (PwCtx*)vctx;
    size_t ci;
    for (ci = lo; ci < hi; ci++) {
        const char* p = w->f->bufs[ci];
        size_t left = w->f->lens[ci];
        int64_t off = w->offs[ci];
        while (left > 0) {
            int64_t n = (int64_t)pwrite(w->fd, p, left, (off_t)off);
            if (n <= 0) { w->ok[ci] = false; break; }
            p += n; left -= (size_t)n; off += n;
        }
    }
    return true;
}
#endif

static bool write_body(const MtxOut* o, FILE* fp)
{
    FmtCtx f;
    int64_t total, block, done = 0, ci;
    nd_chunk_fn fn;
    bool ok = true;
#ifndef _WIN32
    int fd = -1;
    int64_t fpos = 0;
#endif
    if (o->sparse) { total = o->nvals; fn = fmt_sparse_chunk; }
    else if (o->coord_dense) { total = o->m * o->n; fn = fmt_dense_coord_chunk; }
    else { total = count_written(o); fn = fmt_dense_array_chunk; }
    memset(&f, 0, sizeof f);
    f.o = o;
    f.maxline = (size_t)(digits_of(o->m) + digits_of(o->n) + 4 + 2 * 26);
    block = (int64_t)1 << 21;
    if (total < block) block = total;
    f.nchunks = block < 65536 ? 1 : 32;
    f.bufs = calloc((size_t)f.nchunks, sizeof(char*));
    f.lens = calloc((size_t)f.nchunks, sizeof(size_t));
    if (!f.bufs || !f.lens) { free(f.bufs); free(f.lens); return false; }
    for (ci = 0; ci < f.nchunks; ci++) {
        f.bufs[ci] = malloc((size_t)(block / f.nchunks + 2) * f.maxline);
        if (!f.bufs[ci]) ok = false;
    }
#ifndef _WIN32
    /* positional writes after what the FILE has buffered (the header) */
    if (fflush(fp) != 0) ok = false;
    fd = fileno(fp);
    fpos = (int64_t)ftello(fp);
    if (fpos < 0) fd = -1;
#endif
    while (ok && done < total) {
        f.base = done;
        f.nitems = total - done < block ? total - done : block;
        nd_parallel_for_grain((size_t)f.nchunks, 1, fn, &f);
#ifndef _WIN32
        if (fd >= 0) {
            int64_t offs[32];
            bool cok[32];
            PwCtx w;
            for (ci = 0; ci < f.nchunks; ci++) { offs[ci] = fpos; fpos += (int64_t)f.lens[ci]; cok[ci] = true; }
            w.f = &f; w.fd = fd; w.offs = offs; w.ok = cok;
            nd_parallel_for_grain((size_t)f.nchunks, 1, pwrite_chunk, &w);
            for (ci = 0; ci < f.nchunks; ci++) if (!cok[ci]) ok = false;
        } else
#endif
        for (ci = 0; ci < f.nchunks; ci++)
            if (f.lens[ci] && fwrite(f.bufs[ci], 1, f.lens[ci], fp) != f.lens[ci]) { ok = false; break; }
        done += f.nitems;
        if (ok && done < total && sio_should_stop()) ok = false;
    }
    for (ci = 0; ci < f.nchunks; ci++) free(f.bufs[ci]);
    free(f.bufs);
    free(f.lens);
    return ok;
}

/* ---- value preparation for SparseArray export ---------------------------- */

static bool is_numeric_zero(const Expr* e)
{
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_REAL) return e->data.real == 0.0;
    return false;
}

/* Boxed values -> a typed buffer. *field receives MV_REAL or MV_COMPLEX (or
 * MV_INTEGER when every value is a machine Integer). NULL after
 * Export::nonnum. */
static void* convert_boxed(const SparseArray* sa, MtxField* field)
{
    int64_t nnz = sp_nnz(sa), k;
    Expr* const* ev = (Expr* const*)sa->vals;
    double* out;
    bool cplx = false, allint = true;
    /* An Integer past 64 bits has no Matrix Market form: a real would round
     * it, so it is refused, as in a dense matrix. */
    for (k = 0; k < nnz; k++)
        if (ev[k]->type == EXPR_BIGINT) {
            mth_message("Export", "range", "Matrix Market integers are signed 64-bit; the SparseArray holds an integer outside that range.");
            return NULL;
        }
    for (k = 0; k < nnz; k++) if (ev[k]->type != EXPR_INTEGER) { allint = false; break; }
    if (allint) {
        int64_t* iv = malloc(sizeof(int64_t) * (size_t)(nnz ? nnz : 1));
        if (!iv) return NULL;
        for (k = 0; k < nnz; k++) iv[k] = ev[k]->data.integer;
        *field = MV_INTEGER;
        return iv;
    }
    out = malloc(2 * sizeof(double) * (size_t)(nnz ? nnz : 1));
    if (!out) return NULL;
    for (k = 0; k < nnz; k++) {
        const Expr* v = ev[k];
        double re = 0, im = 0;
        if (numeric_machine_value(v, &re)) {
            im = 0;
#ifdef USE_MPFR
        } else if (v->type == EXPR_MPFR) {
            /* a real outside the machine range (a subnormal, or past
             * DBL_MAX) is an MPFR number; the file holds its nearest double */
            re = mpfr_get_d(v->data.mpfr, MPFR_RNDN);
#endif
        } else if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Indeterminate) {
            re = NAN;
        } else if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL &&
                   v->data.function.head->data.symbol.name == SYM_DirectedInfinity &&
                   v->data.function.arg_count == 1 && v->data.function.args[0]->type == EXPR_INTEGER) {
            re = v->data.function.args[0]->data.integer > 0 ? HUGE_VAL : -HUGE_VAL;
        } else if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL &&
                   v->data.function.head->data.symbol.name == SYM_Complex && v->data.function.arg_count == 2 &&
                   numeric_machine_value(v->data.function.args[0], &re) &&
                   numeric_machine_value(v->data.function.args[1], &im)) {
            cplx = true;
        } else {
            /* anything else numeric (MPFR, ...): ask N */
            Expr* a = expr_copy((Expr*)v);
            Expr* ncall = expr_new_function(expr_new_symbol(SYM_N), &a, 1);
            Expr* nv = evaluate(ncall);
            expr_free(ncall);
            bool good = false;
            if (nv) {
                if (numeric_machine_value(nv, &re)) good = true;
                else if (nv->type == EXPR_FUNCTION && nv->data.function.head->type == EXPR_SYMBOL &&
                         nv->data.function.head->data.symbol.name == SYM_Complex &&
                         nv->data.function.arg_count == 2 &&
                         numeric_machine_value(nv->data.function.args[0], &re) &&
                         numeric_machine_value(nv->data.function.args[1], &im)) { good = true; cplx = true; }
                expr_free(nv);
            }
            if (!good) {
                mth_message("Export", "nonnum",
                            "The SparseArray holds the non-numeric value %s, which Matrix Market cannot represent.",
                            "at an explicit position");
                free(out);
                return NULL;
            }
        }
        out[2 * k] = re;
        out[2 * k + 1] = im;
    }
    if (!cplx) {   /* compact to reals in place */
        for (k = 0; k < nnz; k++) out[k] = out[2 * k];
    }
    *field = cplx ? MV_COMPLEX : MV_REAL;
    return out;
}

static char* comments_text(const Expr* c, bool* bad)
{
    /* "%line\n" for each string; NULL with *bad clear when there are none */
    size_t total = 0, i, n;
    char* s;
    char* p;
    *bad = false;
    if (!c) return NULL;
    if (c->type == EXPR_STRING) n = 1;
    else if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
             c->data.function.head->data.symbol.name == SYM_List) n = c->data.function.arg_count;
    else { *bad = true; return NULL; }
    for (i = 0; i < n; i++) {
        const Expr* e = c->type == EXPR_STRING ? c : c->data.function.args[i];
        if (e->type != EXPR_STRING) { *bad = true; return NULL; }
        total += strlen(e->data.string) + 2;
    }
    s = malloc(total + 1);
    if (!s) return NULL;
    p = s;
    for (i = 0; i < n; i++) {
        const Expr* e = c->type == EXPR_STRING ? c : c->data.function.args[i];
        const char* t = e->data.string;
        *p++ = '%';
        for (; *t; t++) *p++ = (*t == '\n' || *t == '\r') ? ' ' : *t;   /* one line each */
        *p++ = '\n';
    }
    *p = '\0';
    return s;
}

Expr* sio_mtx_export(const SioRequest* rq)
{
    const Expr* data = rq->data;
    MtxOut o;
    void* owned_vals = NULL;
    SioView view;
    bool have_view = false;
    const char* s;
    int want_sym = -1;           /* -1 automatic, else MtxSym */
    MtxField want_field = MV_REAL;
    bool force_field = false;
    char* comments = NULL;
    bool bad;
    bool colmajor = false;
    Expr* transposed = NULL;
    FILE* fp;
    bool ok;
    int64_t nwritten;

    memset(&o, 0, sizeof o);
    sio_numfmt_init();

    if (sio_opt_string(rq, "MatrixStructure", &s)) {
        if (strcmp(s, "Automatic") == 0) want_sym = -1;
        else if (strcmp(s, "General") == 0) want_sym = MS_GENERAL;
        else if (strcmp(s, "Symmetric") == 0) want_sym = MS_SYMMETRIC;
        else if (strcmp(s, "SkewSymmetric") == 0) want_sym = MS_SKEW;
        else if (strcmp(s, "Hermitian") == 0) want_sym = MS_HERMITIAN;
        else {
            mth_message("Export", "optx", "Value %s of option \"MatrixStructure\" should be Automatic, \"General\", \"Symmetric\", \"SkewSymmetric\" or \"Hermitian\".", s);
            return sio_failed();
        }
    }
    if (sio_opt_string(rq, "DataFormat", &s) && strcmp(s, "Automatic") != 0) {
        force_field = true;
        if (strcmp(s, "Real") == 0) want_field = MV_REAL;
        else if (strcmp(s, "Integer") == 0) want_field = MV_INTEGER;
        else if (strcmp(s, "Complex") == 0) want_field = MV_COMPLEX;
        else if (strcmp(s, "Pattern") == 0) want_field = MV_PATTERN;
        else {
            mth_message("Export", "optx", "Value %s of option \"DataFormat\" should be Automatic, \"Real\", \"Integer\", \"Complex\" or \"Pattern\".", s);
            return sio_failed();
        }
    }
    comments = comments_text(sio_opt(rq, "Comments"), &bad);
    if (bad) {
        mth_message("Export", "optx", "The option \"Comments\" should be a string or a list of strings.");
        return sio_failed();
    }

    if (sio_opt_string(rq, "EntryOrder", &s)) {
        if (strcmp(s, "ColumnMajor") == 0) colmajor = true;
        else if (strcmp(s, "RowMajor") != 0 && strcmp(s, "Automatic") != 0) {
            mth_message("Export", "optx", "Value %s of option \"EntryOrder\" should be \"RowMajor\" or \"ColumnMajor\".", s);
            free(comments);
            return sio_failed();
        }
    }
    if (colmajor && is_sparse(data) && sp_of(data)->rank == 2) {
        /* Column-major order (the order of the large public collections): write
         * the transpose's rows, each entry with its two indices exchanged. */
        Expr* a = expr_copy((Expr*)data);
        Expr* call = expr_new_function(expr_new_symbol(SYM_Transpose), &a, 1);
        transposed = evaluate(call);           /* evaluate borrows its argument */
        expr_free(call);
        if (!transposed || !is_sparse(transposed)) {
            if (transposed) expr_free(transposed);
            free(comments);
            return sio_failed();
        }
        data = transposed;
        o.swap = true;
    }

    if (is_sparse(data)) {
        const SparseArray* sa = sp_of(data);
        const Expr* bg = sa->bg;
        if (sa->rank != 1 && sa->rank != 2) {
            mth_message("Export", "mtxdim", "Matrix Market holds a matrix or a vector, not an array of rank %d.", sa->rank);
            free(comments);
            return sio_failed();
        }
        if (!(is_numeric_zero(bg) || (bg->type == EXPR_FUNCTION && bg->data.function.head->type == EXPR_SYMBOL &&
              bg->data.function.head->data.symbol.name == SYM_Complex && bg->data.function.arg_count == 2 &&
              is_numeric_zero(bg->data.function.args[0]) && is_numeric_zero(bg->data.function.args[1])))) {
            mth_message("Export", "mtxbg", "Matrix Market has no background value: the SparseArray's background must be 0, not %s.",
                        bg->type == EXPR_SYMBOL ? bg->data.symbol.name : "a nonzero value");
            free(comments);
            return sio_failed();
        }
        o.sparse = true;
        o.vector = sa->rank == 1;
        o.m = sa->dims[0];
        o.n = sa->rank == 2 ? sa->dims[1] : 1;
        o.rowptr = sa->pat->rowptr;
        o.colidx = sa->pat->colidx;
        o.idx32 = sa->pat->idx32;
        o.nvals = sp_nnz(sa);
        switch (sa->kind) {
        case SPV_INT64: o.field = MV_INTEGER; o.vals = sa->vals; o.vdt = NDT_INT64; break;
        case SPV_F64: o.field = MV_REAL; o.vals = sa->vals; o.vdt = NDT_FLOAT64; break;
        case SPV_C128: o.field = MV_COMPLEX; o.vals = sa->vals; o.vdt = NDT_COMPLEX64; break;
        default:
            owned_vals = convert_boxed(sa, &o.field);
            if (!owned_vals) { free(comments); return sio_failed(); }
            o.vals = owned_vals;
            o.vdt = o.field == MV_INTEGER ? NDT_INT64 : o.field == MV_COMPLEX ? NDT_COMPLEX64 : NDT_FLOAT64;
            break;
        }
        if (o.nvals == 0 && o.field != MV_PATTERN) {
            /* an empty SparseArray's kind says nothing: write real unless told */
            o.field = (sa->bg->type == EXPR_INTEGER) ? MV_INTEGER : MV_REAL;
        }
    } else {
        if (!sio_view_of(data, "matrix", false, &view)) { free(comments); return sio_failed(); }
        have_view = true;
        if (view.rank != 1 && view.rank != 2) {
            mth_message("Export", "mtxdim", "Matrix Market holds a matrix or a vector, not an array of rank %d.", view.rank);
            goto fail;
        }
        if (view.type == SIO_STRING || view.type == SIO_BOOL) {
            mth_message("Export", "nonnum", "Matrix Market holds numbers; the data is not numeric.");
            goto fail;
        }
        if (view.type == SIO_U64) {
            mth_message("Export", "range", "Matrix Market integers are signed 64-bit; the matrix holds integers of 2^63 or more.");
            goto fail;
        }
        o.m = view.dims[0];
        o.n = view.rank == 2 ? view.dims[1] : 1;
        o.vector = false;
        o.vals = view.data;
        o.vdt = view.dtype;
        o.nvals = view.count;
        o.field = view.dtype == NDT_INT64 ? MV_INTEGER
                : (view.dtype == NDT_COMPLEX64 || view.dtype == NDT_COMPLEX32) ? MV_COMPLEX : MV_REAL;
        if (sio_opt_string(rq, "MatrixFormat", &s)) {
            if (strcmp(s, "Coordinate") == 0) o.coord_dense = true;
            else if (strcmp(s, "Array") != 0 && strcmp(s, "Automatic") != 0) {
                mth_message("Export", "optx", "Value %s of option \"MatrixFormat\" should be \"Array\" or \"Coordinate\".", s);
                goto fail;
            }
        }
        if (view.count == 0) { o.m = view.rank == 2 ? view.dims[0] : 0; }
    }

    if (force_field) {
        if (want_field == MV_PATTERN) {
            if (!o.sparse && !o.coord_dense) {
                mth_message("Export", "dtype", "A dense matrix is written in array format, which has no pattern field; use \"MatrixFormat\" -> \"Coordinate\".");
                goto fail;
            }
            o.field = MV_PATTERN;
        } else if (want_field == MV_INTEGER && o.field != MV_INTEGER) {
            mth_message("Export", "dtype", "The matrix holds %s values, which cannot be written as integers.",
                        o.field == MV_COMPLEX ? "complex" : "real");
            goto fail;
        } else if (want_field == MV_REAL && o.field == MV_COMPLEX) {
            mth_message("Export", "dtype", "The matrix holds complex values, which cannot be written as reals.");
            goto fail;
        } else {
            o.field = want_field;   /* widening: integer -> real -> complex (out_val converts) */
        }
    }

    /* structure */
    o.sym = MS_GENERAL;
    if (want_sym != MS_GENERAL && o.m == o.n && !o.vector && o.m > 0) {
        int st = detect_structure(&o);
        if (o.field == MV_PATTERN) st &= 1;              /* pattern: symmetric pattern only */
        if (want_sym < 0) {
            if (st & 1) o.sym = MS_SYMMETRIC;
            else if ((st & 4) && o.field == MV_COMPLEX) o.sym = MS_HERMITIAN;
            else if (st & 2) o.sym = MS_SKEW;
        } else {
            int need = want_sym == MS_SYMMETRIC ? 1 : want_sym == MS_SKEW ? 2 : 4;
            if (!(st & need)) {
                mth_message("Export", "mtxsym", "The matrix is not %s.",
                            want_sym == MS_SYMMETRIC ? "symmetric" : want_sym == MS_SKEW ? "skew-symmetric" : "Hermitian");
                goto fail;
            }
            o.sym = (MtxSym)want_sym;
        }
    } else if (want_sym > MS_GENERAL) {
        mth_message("Export", "mtxsym", "The matrix is not %s.",
                    want_sym == MS_SYMMETRIC ? "symmetric" : want_sym == MS_SKEW ? "skew-symmetric" : "Hermitian");
        goto fail;
    }
    if (o.sym == MS_HERMITIAN && o.field != MV_COMPLEX) o.sym = MS_SYMMETRIC;

    fp = fopen(rq->write_path, "wb");
    if (!fp) {
        mth_message("Export", "noopen", "Cannot open %s.", rq->path);
        goto fail;
    }
    {
        static char iobuf[1 << 16];
        const char* fmt_s = (o.sparse || o.coord_dense) ? "coordinate" : "array";
        const char* field_s = o.field == MV_INTEGER ? "integer" : o.field == MV_COMPLEX ? "complex"
                            : o.field == MV_PATTERN ? "pattern" : "real";
        const char* sym_s = o.sym == MS_SYMMETRIC ? "symmetric" : o.sym == MS_SKEW ? "skew-symmetric"
                          : o.sym == MS_HERMITIAN ? "hermitian" : "general";
        setvbuf(fp, iobuf, _IOFBF, sizeof iobuf);
        nwritten = (o.sparse || o.coord_dense) ? count_written(&o) : 0;
        ok = fprintf(fp, "%%%%MatrixMarket matrix %s %s %s\n", fmt_s, field_s, sym_s) > 0;
        if (ok && comments) ok = fputs(comments, fp) >= 0;
        if (ok) {
            if (o.sparse || o.coord_dense)
                ok = fprintf(fp, "%lld %lld %lld\n", (long long)(o.swap ? o.n : o.m),
                             (long long)(o.swap ? o.m : o.n), (long long)nwritten) > 0;
            else
                ok = fprintf(fp, "%lld %lld\n", (long long)o.m, (long long)o.n) > 0;
        }
        if (ok && o.m > 0 && o.n > 0) ok = write_body(&o, fp);
        if (fclose(fp) != 0) ok = false;
    }
    if (!ok) {
        /* A partial file is not left looking like a matrix (an interrupt or
         * TimeConstrained stops write_body between blocks). */
        remove(rq->write_path);
        if (!sio_should_stop())
            mth_message("Export", "noopen", "Cannot write %s.", rq->path);
        goto fail;
    }
    free(owned_vals);
    free(comments);
    if (have_view) sio_view_free(&view);
    if (transposed) expr_free(transposed);
    return expr_new_string(rq->path);

fail:
    free(owned_vals);
    free(comments);
    if (have_view) sio_view_free(&view);
    if (transposed) expr_free(transposed);
    return sio_failed();
}
