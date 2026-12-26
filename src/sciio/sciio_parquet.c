/* sciio_parquet.c -- Parquet Import and Export, native C99.
 *
 * WHY NATIVE. docs/design/scientific_io.md section 2: the C++ reference
 * implementation cannot be linked into a strict-C99 kernel, arrow-glib would
 * pull GLib, GObject and the Arrow runtime in for one format, and the common
 * case -- flat columns of numbers, booleans and strings -- needs only the
 * footer, three encodings and three codecs. What is not implemented is
 * DECLINED with Import::pqunsup naming the feature; nothing is ever read
 * wrongly.
 *
 * READING. The footer (FileMetaData, Thrift compact protocol) is read once.
 * Each requested (row group, column) chunk is then an independent task: it
 * opens its own FILE*, walks the chunk's pages and decodes them straight into
 * the column's final buffer at the row group's offset. The tasks run on the
 * ndarray thread pool (nd_parallel_for_grain); they touch no Expr and emit no
 * message -- an error is recorded in the task and reported afterwards.
 *
 * The fast path is the common one: an uncompressed PLAIN page of a REQUIRED
 * column whose stored width equals the in-memory width (int64, float32,
 * float64) is read by fread directly into the destination, so a column moves
 * from the file to the packed array in one copy. Everything else decodes from
 * a page buffer: decompression (snappy / zstd / gzip), dictionary gathers,
 * widening INT32-backed types to int64, RLE booleans, BYTE_STREAM_SPLIT,
 * DELTA_BINARY_PACKED, the two DELTA byte-array encodings, and definition
 * levels for nulls, which are expanded in place (values are decoded compact,
 * then spread backwards to their rows).
 *
 * WRITING. Columns are borrowed from packed lists / NDArrays (sio_view_of, no
 * materialisation), split into row groups of "RowGroupSize" rows and pages of
 * about 1 MiB, and encoded in parallel: PLAIN for numbers and booleans,
 * dictionary + RLE indices for strings (falling back to PLAIN when the
 * dictionary would not pay), definition levels only for a column holding
 * Missing[]. An uncompressed numeric page is not copied at all: the writer
 * hands fwrite the column buffer itself.
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L     /* fseeko / ftello */
#endif

#include "sciio/sciio_internal.h"
#include "sciio/sciio_parquet_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "ndarray.h"
#include "ndarray_internal.h"      /* nd_parallel_for_grain */
#include "message.h"
#include "sym_names.h"
#include "assoc.h"
#include "pack.h"
#include "checked_alloc.h"      /* mth_alloc_ok */
#include "checked_int.h"        /* ci_add_i64 */
#include "meminfo.h"            /* meminfo_physical */

const char* const sio_parquet_elements[] = {
    "ColumnLabels", "Columns", "ColumnTypes", "Data", "Dimensions", "Metadata",
    "RowGroupCount", "Schema", "Summary", NULL
};

/* ============================================================ file access */

static int pq_seek(FILE* f, int64_t off)
{
#ifdef _WIN32
    return _fseeki64(f, off, SEEK_SET);
#else
    return fseeko(f, (off_t)off, SEEK_SET);
#endif
}

static uint32_t rd_le32(const uint8_t* p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

/* =============================================================== open */

typedef struct {
    PqMeta   m;
    int64_t  file_size;
    int      ncols;
    int*     leaf;        /* schema index of column c */
    SioType* ctype;       /* SIO_NONE: not readable (unsup[c] says why) */
    char**   unsup;
    int64_t* rg_start;    /* nrg + 1 row offsets */
    uint64_t mem_cap;     /* physical memory: no one buffer a task grows may pass it */
} PqFile;

static void pqf_free(PqFile* f)
{
    if (f->unsup) for (int c = 0; c < f->ncols; c++) free(f->unsup[c]);
    free(f->unsup);
    free(f->leaf);
    free(f->ctype);
    free(f->rg_start);
    pq_meta_free(&f->m);
    memset(f, 0, sizeof *f);
}

static char* xstrdup(const char* s)
{
    size_t n = strlen(s);
    char* r = (char*)malloc(n + 1);
    if (r) memcpy(r, s, n + 1);
    return r;
}

static const char* phys_name(int t)
{
    static const char* n[] = { "BOOLEAN", "INT32", "INT64", "INT96", "FLOAT", "DOUBLE",
                               "BYTE_ARRAY", "FIXED_LEN_BYTE_ARRAY" };
    return (t >= 0 && t <= 7) ? n[t] : "UNKNOWN";
}

/* The SioType of a leaf, or SIO_NONE with *why set (a static string). */
static SioType leaf_type(const PqSchemaEl* el, const char** why)
{
    int ct = el->converted, lt = el->logical;
    *why = NULL;
    if (lt == PQ_LT_DECIMAL || ct == PQ_CT_DECIMAL) { *why = "the DECIMAL logical type"; return SIO_NONE; }
    switch (el->phys) {
    case PQ_BOOLEAN: return SIO_BOOL;
    case PQ_INT32:
        if (lt == PQ_LT_INTEGER) {
            if (el->int_bits == 8)  return el->int_signed ? SIO_I8 : SIO_U8;
            if (el->int_bits == 16) return el->int_signed ? SIO_I16 : SIO_U16;
            if (el->int_bits == 32) return el->int_signed ? SIO_I32 : SIO_U32;
            *why = "an INTEGER logical type of an unexpected width"; return SIO_NONE;
        }
        switch (ct) {
        case PQ_CT_INT_8: return SIO_I8;
        case PQ_CT_INT_16: return SIO_I16;
        case PQ_CT_UINT_8: return SIO_U8;
        case PQ_CT_UINT_16: return SIO_U16;
        case PQ_CT_UINT_32: return SIO_U32;
        default: return SIO_I32;          /* INT_32, DATE, TIME_MILLIS: the stored integer */
        }
    case PQ_INT64:
        if (lt == PQ_LT_INTEGER) {
            if (el->int_bits == 64) return el->int_signed ? SIO_I64 : SIO_U64;
            *why = "an INTEGER logical type of an unexpected width"; return SIO_NONE;
        }
        if (ct == PQ_CT_UINT_64) return SIO_U64;
        return SIO_I64;                   /* INT_64, TIMESTAMP, TIME: the stored integer */
    case PQ_INT96: *why = "the INT96 timestamp type"; return SIO_NONE;
    case PQ_FLOAT: return SIO_F32;
    case PQ_DOUBLE: return SIO_F64;
    case PQ_BYTE_ARRAY: return SIO_STRING;
    case PQ_FIXED_LEN_BYTE_ARRAY:
        *why = "the FIXED_LEN_BYTE_ARRAY type"; return SIO_NONE;
    default: *why = "an unknown physical type"; return SIO_NONE;
    }
}

/* Open and validate. 0 on success; otherwise the message has been emitted. */
static int pqf_open(const char* path, PqFile* f)
{
    char err[200];
    memset(f, 0, sizeof *f);
    FILE* fp = fopen(path, "rb");
    if (!fp) {
        mth_message("Import", "nffil", "File %s not found during Import.", path);
        return -1;
    }
    int64_t size = sio_file_size(path);
    uint8_t tail[8], head[4];
    if (size < 12 || fread(head, 1, 4, fp) != 4 || pq_seek(fp, size - 8) != 0 ||
        fread(tail, 1, 8, fp) != 8) {
        fclose(fp);
        mth_message("Import", "fmterr", "Cannot import data as Parquet format: the file is too short.");
        return -1;
    }
    if (memcmp(tail + 4, "PARE", 4) == 0) {
        fclose(fp);
        mth_message("Import", "pqunsup", "The Parquet file %s is encrypted; encrypted files are not supported.", path);
        return -1;
    }
    if (memcmp(head, "PAR1", 4) != 0 || memcmp(tail + 4, "PAR1", 4) != 0) {
        fclose(fp);
        mth_message("Import", "fmterr", "Cannot import data as Parquet format: the file does not begin and end with the Parquet magic number.");
        return -1;
    }
    uint32_t flen = rd_le32(tail);
    if ((int64_t)flen > size - 12 || flen == 0) {
        fclose(fp);
        mth_message("Import", "fmterr", "Cannot import data as Parquet format: the footer length is out of range (the file is truncated or corrupt).");
        return -1;
    }
    uint8_t* foot = (uint8_t*)malloc(flen);
    if (!foot || pq_seek(fp, size - 8 - (int64_t)flen) != 0 || fread(foot, 1, flen, fp) != flen) {
        free(foot);
        fclose(fp);
        mth_message("Import", "fmterr", "Cannot import data as Parquet format: the footer could not be read.");
        return -1;
    }
    fclose(fp);
    int rc = pq_meta_parse(foot, flen, &f->m, err, sizeof err);
    free(foot);
    if (rc != 0) {
        mth_message("Import", "fmterr", "Cannot import data as Parquet format: %s.", err);
        return -1;
    }
    f->file_size = size;
    {
        uint64_t phys = 0;
        f->mem_cap = meminfo_physical(&phys) && phys > 0 ? phys : (uint64_t)SIZE_MAX / 2;
    }

    /* Schema: a root group whose children are all leaves, none repeated. */
    const PqSchemaEl* root = &f->m.schema[0];
    if (root->num_children != f->m.nschema - 1) {
        mth_message("Import", "pqunsup", "The Parquet file %s has a nested schema; only flat tables of columns are supported.", path);
        pqf_free(f);
        return -1;
    }
    f->ncols = f->m.nschema - 1;
    f->leaf = (int*)calloc((size_t)f->ncols + 1, sizeof(int));
    f->ctype = (SioType*)calloc((size_t)f->ncols + 1, sizeof(SioType));
    f->unsup = (char**)calloc((size_t)f->ncols + 1, sizeof(char*));
    f->rg_start = (int64_t*)calloc((size_t)f->m.nrg + 1, sizeof(int64_t));
    if (!f->leaf || !f->ctype || !f->unsup || !f->rg_start) {
        pqf_free(f);
        mth_message("General", "nomem", "Out of memory.");
        return -1;
    }
    for (int c = 0; c < f->ncols; c++) {
        const PqSchemaEl* el = &f->m.schema[c + 1];
        f->leaf[c] = c + 1;
        if (el->num_children > 0 || el->phys < 0) {
            mth_message("Import", "pqunsup", "The Parquet file %s has a nested schema (column \"%s\" is a group); only flat tables of columns are supported.", path, el->name);
            pqf_free(f);
            return -1;
        }
        if (el->repetition == PQ_REPEATED) {
            mth_message("Import", "pqunsup", "The Parquet file %s has a repeated column \"%s\"; repeated (list) columns are not supported.", path, el->name);
            pqf_free(f);
            return -1;
        }
        const char* why;
        f->ctype[c] = leaf_type(el, &why);
        if (f->ctype[c] == SIO_NONE) f->unsup[c] = xstrdup(why ? why : "an unsupported type");
    }
    /* Row groups: one chunk per column, in schema order, data in this file,
     * offsets inside it, row counts adding up. */
    int64_t total = 0;
    for (int r = 0; r < f->m.nrg; r++) {
        const PqRowGroup* rg = &f->m.rgs[r];
        if (rg->ncols != f->ncols || rg->num_rows < 0) goto corrupt;
        for (int c = 0; c < f->ncols; c++) {
            const PqColMeta* cm = &rg->cols[c];
            if (cm->external) {
                mth_message("Import", "pqunsup", "The Parquet file %s keeps column data in other files; multi-file datasets are not supported.", path);
                pqf_free(f);
                return -1;
            }
            /* An empty row group's chunks may carry no data page at all
             * (offset 0); nothing is read from them. */
            if (!cm->has_meta || cm->num_values < 0 || cm->total_compressed < 0) goto corrupt;
            if (rg->num_rows > 0 && (cm->data_page_offset < 4 || cm->data_page_offset >= size))
                goto corrupt;
            if (cm->phys != f->m.schema[c + 1].phys) goto corrupt;
        }
        f->rg_start[r] = total;
        if (total > INT64_MAX - rg->num_rows) goto corrupt;
        total += rg->num_rows;
    }
    f->rg_start[f->m.nrg] = total;
    if (total != f->m.num_rows) goto corrupt;
    return 0;
corrupt:
    mth_message("Import", "fmterr", "Cannot import data as Parquet format: the row-group metadata is inconsistent (the file is corrupt).");
    pqf_free(f);
    return -1;
}

/* ===================================================== chunk decoding */

/* Slack on the bounds of a page's uncompressed size (decode_chunk). */
#define PQ_PAGE_SLACK ((uint64_t)16 << 20)

/* A buffered reader over one column chunk [pos, end) of the file. */
typedef struct {
    FILE*    fp;
    int64_t  pos, end;       /* file offsets: next unread byte, chunk end */
    uint8_t* buf;            /* buffered bytes [bpos, blen) */
    size_t   bpos, blen, bcap;
} Rd;

/* Ensure at least `need` buffered bytes (or all that remain). */
static bool rd_fill(Rd* r, size_t need)
{
    size_t have = r->blen - r->bpos;
    if (have >= need) return true;
    if (r->bpos > 0) {
        memmove(r->buf, r->buf + r->bpos, have);
        r->blen = have;
        r->bpos = 0;
    }
    if (need > r->bcap) {
        size_t nc = r->bcap ? r->bcap : 65536;
        while (nc < need) nc *= 2;
        uint8_t* nb = (uint8_t*)realloc(r->buf, nc);
        if (!nb) return false;
        r->buf = nb;
        r->bcap = nc;
    }
    int64_t remain = r->end - r->pos;
    size_t want = r->bcap - r->blen;
    if ((int64_t)want > remain) want = (size_t)remain;
    if (want > 0) {
        size_t got = fread(r->buf + r->blen, 1, want, r->fp);
        r->blen += got;
        r->pos += (int64_t)got;
    }
    return r->blen - r->bpos >= need;
}

/* Take exactly n bytes into dst: buffered bytes first, the rest by fread. */
static bool rd_take(Rd* r, void* dst, size_t n)
{
    size_t have = r->blen - r->bpos;
    size_t k = have < n ? have : n;
    memcpy(dst, r->buf + r->bpos, k);
    r->bpos += k;
    if (k == n) return true;
    size_t rest = n - k;
    if ((int64_t)rest > r->end - r->pos) return false;
    size_t got = fread((uint8_t*)dst + k, 1, rest, r->fp);
    r->pos += (int64_t)got;
    return got == rest;
}

typedef struct {
    /* inputs */
    const PqFile* f;
    const char*   path;
    int           rg, col;
    void*         dest;       /* column buffer (element type: in-memory) */
    uint8_t*      mask;       /* per-row null flags (OPTIONAL columns), else NULL */
    int64_t       row0;       /* row of the column buffer where this chunk starts */
    /* outputs */
    char*         arena;      /* strings: owned bytes the char* entries point into */
    size_t        alen, acap;
    int64_t       nnull;
    int           err;        /* 0 ok, 1 corrupt, 2 unsupported, 3 out of memory,
                                 4 codec not compiled in, 5 codec not supported */
    char          msg[240];
} PqTask;

static void task_fail(PqTask* t, int kind, const char* msg)
{
    if (t->err) return;
    t->err = kind;
    snprintf(t->msg, sizeof t->msg, "%s", msg);
}

/* In-memory element size of a column type. */
static size_t mem_size(SioType t)
{
    if (t == SIO_STRING) return sizeof(char*);
    return ndt_elem_size(sio_mem_dtype(t));
}

/* Stored (PLAIN) element size of a physical type, 0 for variable/bit. */
static size_t phys_size(int phys)
{
    switch (phys) {
    case PQ_INT32: case PQ_FLOAT: return 4;
    case PQ_INT64: case PQ_DOUBLE: return 8;
    default: return 0;
    }
}

/* Arena append: returns the offset of a NUL-terminated copy, or -1. */
static int64_t arena_put(PqTask* t, const uint8_t* s, size_t n)
{
    if (memchr(s, 0, n)) {
        task_fail(t, 2, "binary data (a value holds a NUL byte, which a String cannot)");
        return -1;
    }
    if (t->alen + n + 1 > t->acap) {
        size_t need = t->alen + n + 1, nc = t->acap ? t->acap : 4096;
        /* DELTA_BYTE_ARRAY shares prefixes, so a few bytes of page can stand
         * for any number of long strings: the arena is the one buffer whose
         * size the page does not bound. It may not outgrow memory. */
        if ((uint64_t)need > t->f->mem_cap) { task_fail(t, 3, "out of memory"); return -1; }
        while (nc < need) nc *= 2;
        if ((uint64_t)nc > t->f->mem_cap) nc = need;
        char* na = (char*)realloc(t->arena, nc);
        if (!na) { task_fail(t, 3, "out of memory"); return -1; }
        t->arena = na;
        t->acap = nc;
    }
    int64_t off = (int64_t)t->alen;
    memcpy(t->arena + t->alen, s, n);
    t->arena[t->alen + n] = '\0';
    t->alen += n + 1;
    return off;
}

/* Strings are decoded as arena offsets + 1 stored in the char* slots (0 =
 * null), and turned into pointers once the arena stops moving. */
static void put_off(char** d, int64_t k, int64_t off) { d[k] = (char*)(uintptr_t)(off + 1); }

/* Convert `n` stored INT32 values (little-endian bytes at p) into int64. */
static void int32_to_i64(const uint8_t* p, int64_t n, bool uns, int64_t* out)
{
    if (pq_host_le()) {
        const int32_t* s = (const int32_t*)(const void*)p;
        if (((uintptr_t)p & 3) == 0) {
            if (uns) for (int64_t k = 0; k < n; k++) out[k] = (int64_t)(uint32_t)s[k];
            else for (int64_t k = 0; k < n; k++) out[k] = s[k];
            return;
        }
    }
    for (int64_t k = 0; k < n; k++) {
        uint32_t u = rd_le32(p + 4 * k);
        out[k] = uns ? (int64_t)u : (int64_t)(int32_t)u;
    }
}

/* Copy n fixed-width little-endian values to native memory. */
static void le_copy(void* dst, const uint8_t* src, int64_t n, size_t esz)
{
    memcpy(dst, src, (size_t)n * esz);
    if (!pq_host_le()) pq_bswap(dst, n, esz);
}

typedef struct {
    int      phys;
    SioType  ct;
    int64_t  n;            /* entries */
    void*    vals;         /* numeric: n in-memory elements; strings: int64 offsets */
} PqDict;

/* Decode `cnt` PLAIN values from p[0..len) into out (in-memory elements, or
 * string offsets into out_str slots). Returns bytes consumed or -1. */
static int64_t decode_plain(PqTask* t, int phys, SioType ct, const uint8_t* p, size_t len,
                            int64_t cnt, void* out, int64_t* str_offs)
{
    size_t esz = phys_size(phys);
    if (esz) {
        if ((uint64_t)cnt * esz > len) return -1;
        if (phys == PQ_INT32) int32_to_i64(p, cnt, ct == SIO_U8 || ct == SIO_U16 || ct == SIO_U32, (int64_t*)out);
        else le_copy(out, p, cnt, esz);
        return (int64_t)((size_t)cnt * esz);
    }
    if (phys == PQ_BOOLEAN) {
        if ((uint64_t)(cnt + 7) / 8 > len) return -1;
        uint8_t* o = (uint8_t*)out;
        for (int64_t k = 0; k < cnt; k++) o[k] = (p[k >> 3] >> (k & 7)) & 1;
        return (cnt + 7) / 8;
    }
    if (phys == PQ_BYTE_ARRAY) {
        size_t pos = 0;
        for (int64_t k = 0; k < cnt; k++) {
            if (len - pos < 4) return -1;
            uint32_t l = rd_le32(p + pos);
            pos += 4;
            if (l > len - pos) return -1;
            int64_t off = arena_put(t, p + pos, l);
            if (off < 0) return -1;
            str_offs[k] = off;
            pos += l;
        }
        return (int64_t)pos;
    }
    return -1;
}

static bool decode_dict_page(PqTask* t, int phys, SioType ct, int enc, const uint8_t* p, size_t len,
                             int64_t n, PqDict* d)
{
    if (enc != PQ_ENC_PLAIN && enc != PQ_ENC_PLAIN_DICTIONARY) {
        task_fail(t, 2, "a dictionary page in an encoding other than PLAIN");
        return false;
    }
    /* Every entry takes stored bytes (a bit for a boolean, the 4-byte length
     * of a string): a count the page cannot hold sizes nothing. */
    {
        uint64_t need = n < 0 ? 0 : phys == PQ_BOOLEAN ? ((uint64_t)n + 7) / 8
                      : phys == PQ_BYTE_ARRAY ? 4 * (uint64_t)n : (uint64_t)n * phys_size(phys);
        if (n < 0 || need > (uint64_t)len) { task_fail(t, 1, "the dictionary page size is inconsistent"); return false; }
    }
    size_t es = ct == SIO_STRING ? sizeof(int64_t) : mem_size(ct);
    free(d->vals);
    d->vals = malloc((n > 0 ? (size_t)n : 1) * es);
    if (!d->vals) { task_fail(t, 3, "out of memory"); return false; }
    d->n = n;
    d->phys = phys;
    d->ct = ct;
    int64_t r = decode_plain(t, phys, ct, p, len, n, d->vals, (int64_t*)d->vals);
    if (r < 0) { task_fail(t, 1, "the dictionary page is truncated"); return false; }
    if ((uint64_t)r != (uint64_t)len) { task_fail(t, 1, "the dictionary page's length does not match its entry count"); return false; }
    return true;
}

#define PQ_LEN_MISMATCH "a data page's length does not match its value count"

/* Decode `cnt` values of encoding `enc` from p[0..len) into the compact
 * destination (in-memory elements at out, or string slots). */
static bool decode_values(PqTask* t, int phys, SioType ct, int enc, const uint8_t* p, size_t len,
                          int64_t cnt, void* out, const PqDict* dict)
{
    char** so = (char**)out;
    if (cnt == 0) return true;
    switch (enc) {
    case PQ_ENC_PLAIN: {
        if (phys == PQ_BYTE_ARRAY) {
            int64_t* offs = (int64_t*)malloc((size_t)cnt * sizeof(int64_t));
            if (!offs) { task_fail(t, 3, "out of memory"); return false; }
            int64_t r = decode_plain(t, phys, ct, p, len, cnt, NULL, offs);
            if (r >= 0) for (int64_t k = 0; k < cnt; k++) put_off(so, k, offs[k]);
            free(offs);
            if (r < 0) { task_fail(t, 1, "a data page is truncated"); return false; }
            if ((uint64_t)r != (uint64_t)len) { task_fail(t, 1, PQ_LEN_MISMATCH); return false; }
            return true;
        }
        /* A PLAIN page holds exactly its values: bytes left over mean the
         * page is not what the metadata says (an INT64 page under an INT32
         * schema reads as twice as many small numbers). */
        {
            int64_t r = decode_plain(t, phys, ct, p, len, cnt, out, NULL);
            if (r < 0) { task_fail(t, 1, "a data page is truncated"); return false; }
            if ((uint64_t)r != (uint64_t)len) { task_fail(t, 1, PQ_LEN_MISMATCH); return false; }
        }
        return true;
    }
    case PQ_ENC_PLAIN_DICTIONARY: case PQ_ENC_RLE_DICTIONARY: {
        if (!dict || !dict->vals) { task_fail(t, 1, "a dictionary-encoded page has no dictionary"); return false; }
        if (len < 1) { task_fail(t, 1, "a data page is truncated"); return false; }
        int bw = p[0];
        if (bw > 32) { task_fail(t, 1, "a dictionary index width is out of range"); return false; }
        uint32_t* idx = (uint32_t*)malloc((size_t)cnt * sizeof(uint32_t));
        if (!idx) { task_fail(t, 3, "out of memory"); return false; }
        if (pq_rle_decode(p + 1, len - 1, bw, cnt, idx, false) < 0) {
            free(idx);
            task_fail(t, 1, "the dictionary indices of a data page are malformed");
            return false;
        }
        uint64_t nd = (uint64_t)dict->n;
        for (int64_t k = 0; k < cnt; k++)
            if (idx[k] >= nd) { free(idx); task_fail(t, 1, "a dictionary index is out of range"); return false; }
        if (ct == SIO_STRING) {
            const int64_t* dv = (const int64_t*)dict->vals;
            for (int64_t k = 0; k < cnt; k++) put_off(so, k, dv[idx[k]]);
        } else {
            size_t es = mem_size(ct);
            if (es == 8) {
                const uint64_t* dv = (const uint64_t*)dict->vals;
                uint64_t* o = (uint64_t*)out;
                for (int64_t k = 0; k < cnt; k++) o[k] = dv[idx[k]];
            } else if (es == 4) {
                const uint32_t* dv = (const uint32_t*)dict->vals;
                uint32_t* o = (uint32_t*)out;
                for (int64_t k = 0; k < cnt; k++) o[k] = dv[idx[k]];
            } else {
                const uint8_t* dv = (const uint8_t*)dict->vals;
                uint8_t* o = (uint8_t*)out;
                for (int64_t k = 0; k < cnt; k++) o[k] = dv[idx[k]];
            }
        }
        free(idx);
        return true;
    }
    case PQ_ENC_RLE: {
        if (phys != PQ_BOOLEAN) { task_fail(t, 2, "the RLE encoding on a non-boolean column"); return false; }
        if (len < 4) { task_fail(t, 1, "a data page is truncated"); return false; }
        uint32_t l = rd_le32(p);
        if (l > len - 4) { task_fail(t, 1, "a data page is truncated"); return false; }
        if (pq_rle_decode(p + 4, l, 1, cnt, out, true) < 0) { task_fail(t, 1, "the RLE booleans of a data page are malformed"); return false; }
        return true;
    }
    case PQ_ENC_BYTE_STREAM_SPLIT: {
        size_t esz = phys_size(phys);
        if (!esz) { task_fail(t, 2, "BYTE_STREAM_SPLIT on this column type"); return false; }
        if ((uint64_t)cnt * esz > len) { task_fail(t, 1, "a data page is truncated"); return false; }
        uint8_t* tmp = (uint8_t*)malloc((size_t)cnt * esz);
        if (!tmp) { task_fail(t, 3, "out of memory"); return false; }
        for (size_t s = 0; s < esz; s++) {
            const uint8_t* stream = p + s * (size_t)cnt;
            for (int64_t k = 0; k < cnt; k++) tmp[(size_t)k * esz + s] = stream[k];
        }
        if (phys == PQ_INT32) int32_to_i64(tmp, cnt, ct == SIO_U8 || ct == SIO_U16 || ct == SIO_U32, (int64_t*)out);
        else le_copy(out, tmp, cnt, esz);
        free(tmp);
        return true;
    }
    case PQ_ENC_DELTA_BINARY_PACKED: {
        if (phys != PQ_INT32 && phys != PQ_INT64) { task_fail(t, 2, "DELTA_BINARY_PACKED on this column type"); return false; }
        int64_t got = 0;
        if (phys == PQ_INT64) {
            if (pq_delta_decode(p, len, false, cnt, out, &got) < 0 || got != cnt) {
                task_fail(t, 1, "the DELTA_BINARY_PACKED values of a data page are malformed");
                return false;
            }
            return true;
        }
        int32_t* tmp = (int32_t*)malloc((size_t)cnt * sizeof(int32_t));
        if (!tmp) { task_fail(t, 3, "out of memory"); return false; }
        if (pq_delta_decode(p, len, true, cnt, tmp, &got) < 0 || got != cnt) {
            free(tmp);
            task_fail(t, 1, "the DELTA_BINARY_PACKED values of a data page are malformed");
            return false;
        }
        bool uns = ct == SIO_U8 || ct == SIO_U16 || ct == SIO_U32;
        for (int64_t k = 0; k < cnt; k++) ((int64_t*)out)[k] = uns ? (int64_t)(uint32_t)tmp[k] : tmp[k];
        free(tmp);
        return true;
    }
    case PQ_ENC_DELTA_LENGTH_BYTE_ARRAY: case PQ_ENC_DELTA_BYTE_ARRAY: {
        if (phys != PQ_BYTE_ARRAY) { task_fail(t, 2, "a DELTA byte-array encoding on a non-string column"); return false; }
        int32_t* pre = NULL;
        int32_t* lens = (int32_t*)malloc((size_t)cnt * sizeof(int32_t));
        if (!lens) { task_fail(t, 3, "out of memory"); return false; }
        int64_t got = 0, used = 0;
        size_t pos = 0;
        if (enc == PQ_ENC_DELTA_BYTE_ARRAY) {
            pre = (int32_t*)malloc((size_t)cnt * sizeof(int32_t));
            if (!pre) { free(lens); task_fail(t, 3, "out of memory"); return false; }
            used = pq_delta_decode(p, len, true, cnt, pre, &got);
            if (used < 0 || got != cnt) goto dbad;
            pos = (size_t)used;
        }
        used = pq_delta_decode(p + pos, len - pos, true, cnt, lens, &got);
        if (used < 0 || got != cnt) goto dbad;
        pos += (size_t)used;
        {
            int64_t prev_off = -1;
            size_t prev_len = 0;
            for (int64_t k = 0; k < cnt; k++) {
                if (lens[k] < 0 || (size_t)lens[k] > len - pos) goto dbad;
                int64_t off;
                if (pre) {
                    int32_t pl = pre[k];
                    if (pl < 0 || (size_t)pl > prev_len || (pl > 0 && prev_off < 0)) goto dbad;
                    size_t tot = (size_t)pl + (size_t)lens[k];
                    uint8_t* tmp = (uint8_t*)malloc(tot ? tot : 1);
                    if (!tmp) { free(lens); free(pre); task_fail(t, 3, "out of memory"); return false; }
                    if (pl) memcpy(tmp, t->arena + prev_off, (size_t)pl);
                    memcpy(tmp + pl, p + pos, (size_t)lens[k]);
                    off = arena_put(t, tmp, tot);
                    free(tmp);
                    prev_len = tot;
                } else {
                    off = arena_put(t, p + pos, (size_t)lens[k]);
                    prev_len = (size_t)lens[k];
                }
                if (off < 0) { free(lens); free(pre); return false; }
                prev_off = off;
                put_off(so, k, off);
                pos += (size_t)lens[k];
            }
        }
        free(lens);
        free(pre);
        return true;
    dbad:
        free(lens);
        free(pre);
        task_fail(t, 1, "the DELTA byte-array values of a data page are malformed");
        return false;
    }
    default:
        task_fail(t, 2, enc == PQ_ENC_BIT_PACKED ? "the deprecated BIT_PACKED encoding" : "an unknown value encoding");
        return false;
    }
}

/* Spread `nvalid` compact values over `nlev` rows according to def levels
 * (1 = present), backwards in place, marking nulls in mask. */
static void expand_nulls(void* base, size_t es, int64_t nlev, int64_t nvalid, const uint8_t* lev,
                         uint8_t* mask, int64_t* nnull)
{
    uint8_t* b = (uint8_t*)base;
    int64_t src = nvalid - 1;
    for (int64_t k = nlev - 1; k >= 0; k--) {
        if (lev[k]) {
            if (src != k) memmove(b + (size_t)k * es, b + (size_t)src * es, es);
            src--;
            mask[k] = 0;
        } else {
            memset(b + (size_t)k * es, 0, es);
            mask[k] = 1;
            (*nnull)++;
        }
    }
}

static void decode_chunk(PqTask* t)
{
    const PqFile* f = t->f;
    const PqColMeta* cm = &f->m.rgs[t->rg].cols[t->col];
    const PqSchemaEl* el = &f->m.schema[f->leaf[t->col]];
    SioType ct = f->ctype[t->col];
    int phys = el->phys;
    bool optional = el->repetition == PQ_OPTIONAL;
    int64_t nrows = f->m.rgs[t->rg].num_rows;
    size_t es = mem_size(ct);
    uint8_t* base = (uint8_t*)t->dest + (size_t)t->row0 * es;
    PqDict dict;
    Rd r;
    uint8_t* cbuf = NULL; size_t ccap = 0;      /* compressed page */
    uint8_t* ubuf = NULL; size_t ucap = 0;      /* decompressed page */
    uint8_t* lev = NULL; size_t levcap = 0;
    int64_t done = 0;
    uint64_t ubytes = 0;                        /* uncompressed page bytes so far, headers included */

    memset(&dict, 0, sizeof dict);
    memset(&r, 0, sizeof r);
    if (!pq_codec_available(cm->codec)) {
        bool optional_codec = cm->codec == PQ_CODEC_SNAPPY || cm->codec == PQ_CODEC_ZSTD ||
                              cm->codec == PQ_CODEC_GZIP;
        snprintf(t->msg, sizeof t->msg, "%s", pq_codec_name(cm->codec));
        t->err = optional_codec ? 4 : 5;
        return;
    }
    int64_t start = cm->data_page_offset;
    if (cm->dict_page_offset >= 4 && cm->dict_page_offset < start) start = cm->dict_page_offset;
    int64_t end = start + cm->total_compressed;
    if (cm->total_compressed <= 0 || end > f->file_size || end < start) end = f->file_size;
    if (nrows == 0) return;
    r.fp = fopen(t->path, "rb");
    if (!r.fp) { task_fail(t, 1, "the file could not be reopened"); return; }
    if (pq_seek(r.fp, start) != 0) { task_fail(t, 1, "a column chunk offset is out of range"); goto out; }
    r.pos = start;
    r.end = end;
    bool fast_ok = pq_host_le() && !optional && phys_size(phys) == es &&
                   phys != PQ_BOOLEAN && phys != PQ_BYTE_ARRAY;

    while (done < nrows && !t->err) {
        PqPageHeader h;
        int64_t hl = 0;
        size_t want = 256;
        for (;;) {
            bool full = rd_fill(&r, want);
            size_t have = r.blen - r.bpos;
            hl = pq_page_header_parse(r.buf + r.bpos, have, &h);
            if (hl != 0) break;
            if (!full || want >= ((size_t)1 << 26)) { hl = -1; break; }
            want *= 4;
        }
        if (hl < 0) { task_fail(t, 1, "a page header is malformed or the column chunk is truncated"); break; }
        r.bpos += (size_t)hl;
        size_t csz = (size_t)h.compressed_size, usz = (size_t)h.uncompressed_size;
        if ((int64_t)csz > (int64_t)(r.blen - r.bpos) + (r.end - r.pos)) { task_fail(t, 1, "a page runs past the end of its column chunk"); break; }

        if (h.type == PQ_PAGE_INDEX || (h.type != PQ_PAGE_DATA && h.type != PQ_PAGE_DATA_V2 && h.type != PQ_PAGE_DICTIONARY)) {
            /* skip */
            while (csz > 0) {
                if (!rd_fill(&r, 1)) { task_fail(t, 1, "truncated page"); break; }
                size_t have = r.blen - r.bpos, k = have < csz ? have : csz;
                r.bpos += k; csz -= k;
            }
            continue;
        }
        if (!h.have_sub) { task_fail(t, 1, "a page header lacks its type-specific part"); break; }

        int64_t nlev = h.num_values;
        if (h.type != PQ_PAGE_DICTIONARY && (nlev < 0 || nlev > nrows - done)) {
            task_fail(t, 1, "a data page holds more values than its row group");
            break;
        }
        /* The uncompressed size sizes a buffer before anything in the page is
         * checked, and a few kilobytes of zstd or gzip expand to gigabytes. So
         * it is bounded by what the page can hold: a fixed-width value costs at
         * most 8 bytes (DELTA: 64 bits plus the block headers), a level or a
         * dictionary index at most a 1-value RLE run (2 or 5 bytes), so 16
         * bytes a value, plus slack for DELTA's padded final miniblock. Strings
         * have no such bound; their pages may not outgrow what the chunk
         * declares (checked up front against memory, read_columns), and no
         * buffer may outgrow memory. */
        if (phys != PQ_BYTE_ARRAY && (uint64_t)usz > 16 * (uint64_t)(nlev < 0 ? 0 : nlev) + PQ_PAGE_SLACK) {
            task_fail(t, 1, "a page's uncompressed size is far larger than its values can need");
            break;
        }
        ubytes += (uint64_t)hl + (uint64_t)usz;
        if (phys == PQ_BYTE_ARRAY && cm->total_uncompressed > 0 &&
            ubytes > (uint64_t)cm->total_uncompressed + (uint64_t)cm->total_uncompressed / 8 + PQ_PAGE_SLACK) {
            task_fail(t, 1, "the pages hold more bytes than the column chunk declares");
            break;
        }
        if ((uint64_t)usz > f->mem_cap) { task_fail(t, 3, "out of memory"); break; }

        /* Fast path: an uncompressed PLAIN V1 page of a required fixed-width
         * column whose width is the in-memory width -- straight into dest. */
        if (fast_ok && h.type == PQ_PAGE_DATA && h.encoding == PQ_ENC_PLAIN &&
            cm->codec == PQ_CODEC_UNCOMPRESSED && csz == usz && csz == (size_t)nlev * es) {
            if (!rd_take(&r, base + (size_t)done * es, csz)) { task_fail(t, 1, "a data page is truncated"); break; }
            done += nlev;
            continue;
        }

        /* Read the page body. */
        if (csz > ccap) {
            free(cbuf);
            ccap = csz;
            cbuf = (uint8_t*)malloc(ccap ? ccap : 1);
            if (!cbuf) { ccap = 0; task_fail(t, 3, "out of memory"); break; }
        }
        if (!rd_take(&r, cbuf, csz)) { task_fail(t, 1, "a page is truncated"); break; }

        const uint8_t* pg;           /* page bytes after decompression */
        size_t pglen;
        int64_t v2_levlen = 0;
        /* A compressed PLAIN page of the same shape decompresses straight
         * into dest: no page buffer, no second copy. */
        if (fast_ok && cm->codec != PQ_CODEC_UNCOMPRESSED && h.encoding == PQ_ENC_PLAIN &&
            usz == (size_t)nlev * es &&
            (h.type == PQ_PAGE_DATA ||
             (h.type == PQ_PAGE_DATA_V2 && h.def_len == 0 && h.rep_len == 0 && h.v2_compressed))) {
            if (pq_decompress(cm->codec, cbuf, csz, base + (size_t)done * es, usz) != 0) {
                task_fail(t, 1, "a page does not decompress (the file is corrupt)");
                break;
            }
            done += nlev;
            continue;
        }
        if (h.type == PQ_PAGE_DATA_V2) {
            if (h.def_len < 0 || h.rep_len < 0 || (size_t)h.def_len + (size_t)h.rep_len > csz ||
                (size_t)h.def_len + (size_t)h.rep_len > usz) {
                task_fail(t, 1, "a data page's level lengths are out of range");
                break;
            }
            v2_levlen = (int64_t)h.def_len + h.rep_len;
        }
        if (cm->codec == PQ_CODEC_UNCOMPRESSED || (h.type == PQ_PAGE_DATA_V2 && !h.v2_compressed)) {
            if (csz != usz) { task_fail(t, 1, "a page's sizes disagree"); break; }
            pg = cbuf;
            pglen = csz;
        } else {
            if (usz > ((size_t)1 << 31)) { task_fail(t, 1, "a page's uncompressed size is out of range"); break; }
            if (usz > ucap) {
                free(ubuf);
                ucap = usz;
                ubuf = (uint8_t*)malloc(ucap ? ucap : 1);
                if (!ubuf) { ucap = 0; task_fail(t, 3, "out of memory"); break; }
            }
            if (v2_levlen) memcpy(ubuf, cbuf, (size_t)v2_levlen);
            if (pq_decompress(cm->codec, cbuf + v2_levlen, csz - (size_t)v2_levlen,
                              ubuf + v2_levlen, usz - (size_t)v2_levlen) != 0) {
                task_fail(t, 1, "a page does not decompress (the file is corrupt)");
                break;
            }
            pg = ubuf;
            pglen = usz;
        }

        if (h.type == PQ_PAGE_DICTIONARY) {
            if (done > 0 || dict.vals) { task_fail(t, 1, "a dictionary page appears after data"); break; }
            if (!decode_dict_page(t, phys, ct, h.encoding, pg, pglen, h.num_values, &dict)) break;
            continue;
        }

        /* Levels. */
        size_t pos = 0;
        int64_t nvalid = nlev;
        if (h.type == PQ_PAGE_DATA) {
            if (optional) {
                if (h.def_encoding != PQ_ENC_RLE) { task_fail(t, 2, "definition levels not in the RLE encoding"); break; }
                if (pglen < 4) { task_fail(t, 1, "a data page is truncated"); break; }
                uint32_t l = rd_le32(pg);
                if (l > pglen - 4) { task_fail(t, 1, "a data page is truncated"); break; }
                if ((size_t)nlev > levcap) {
                    free(lev);
                    levcap = (size_t)nlev;
                    lev = (uint8_t*)malloc(levcap ? levcap : 1);
                    if (!lev) { levcap = 0; task_fail(t, 3, "out of memory"); break; }
                }
                if (pq_rle_decode(pg + 4, l, 1, nlev, lev, true) < 0) { task_fail(t, 1, "the definition levels of a data page are malformed"); break; }
                pos = 4 + (size_t)l;
            }
        } else {
            if (h.rep_len != 0) { task_fail(t, 2, "repetition levels in a flat column"); break; }
            if (optional) {
                if ((size_t)nlev > levcap) {
                    free(lev);
                    levcap = (size_t)nlev;
                    lev = (uint8_t*)malloc(levcap ? levcap : 1);
                    if (!lev) { levcap = 0; task_fail(t, 3, "out of memory"); break; }
                }
                if (pq_rle_decode(pg, (size_t)h.def_len, 1, nlev, lev, true) < 0) { task_fail(t, 1, "the definition levels of a data page are malformed"); break; }
            } else if (h.def_len != 0) {
                task_fail(t, 1, "definition levels in a required column");
                break;
            }
            pos = (size_t)v2_levlen;
        }
        if (optional) {
            nvalid = 0;
            for (int64_t k = 0; k < nlev; k++) nvalid += lev[k];
        }
        void* out = base + (size_t)done * es;
        if (!decode_values(t, phys, ct, h.encoding, pg + pos, pglen - pos, nvalid, out, &dict)) break;
        if (optional) expand_nulls(out, es, nlev, nvalid, lev, t->mask + t->row0 + done, &t->nnull);
        done += nlev;
    }
    if (!t->err && done != nrows) task_fail(t, 1, "a column chunk holds fewer values than its row group");
out:
    if (r.fp) fclose(r.fp);
    free(r.buf);
    free(cbuf);
    free(ubuf);
    free(lev);
    free(dict.vals);
}

static bool task_run(void* ctx, size_t lo, size_t hi)
{
    PqTask* tasks = (PqTask*)ctx;
    for (size_t k = lo; k < hi; k++) decode_chunk(&tasks[k]);
    return true;
}

/* ===================================================== column reading */

typedef struct {
    int      col;
    SioType  ct;
    void*    buf;          /* rows [row_lo, row_hi) of the column */
    uint8_t* mask;         /* NULL when no nulls possible */
    int64_t  nnull;
    char**   arenas;       /* strings: arenas to free */
    int      narenas;
} PqColData;

static void coldata_free(PqColData* c)
{
    free(c->buf);
    free(c->mask);
    for (int i = 0; i < c->narenas; i++) free(c->arenas[i]);
    free(c->arenas);
    memset(c, 0, sizeof *c);
}

/* Report a task failure through the funnel. */
static void report_task(const PqFile* f, const char* path, const PqTask* t)
{
    const char* cname = f->m.schema[f->leaf[t->col]].name;
    switch (t->err) {
    case 2:
        mth_message("Import", "pqunsup", "Column \"%s\" of %s uses %s, which is not supported.", cname, path, t->msg);
        break;
    case 3:
        mth_message("General", "nomem", "Out of memory reading column \"%s\" of %s.", cname, path);
        break;
    case 4:
        mth_message("Import", "pqcodec", "Column \"%s\" of %s is compressed with %s, which this kernel was built without.",
                    cname, path, t->msg);
        break;
    case 5:
        mth_message("Import", "pqcodec", "Column \"%s\" of %s is compressed with %s, which is not supported (use None, Snappy, ZSTD or GZIP).",
                    cname, path, t->msg);
        break;
    default:
        mth_message("Import", "fmterr", "Cannot import data as Parquet format: column \"%s\", row group %d: %s.",
                    cname, t->rg + 1, t->msg);
        break;
    }
}

/* Read rows [lo, hi) of columns cols[0..nc) into out[0..nc). Returns false
 * after a message. Only the row groups overlapping [lo, hi) are read. */
static bool read_columns(const PqFile* f, const char* path, const int* cols, int nc,
                         int64_t lo, int64_t hi, PqColData* out)
{
    int rg0 = 0, rg1 = 0;     /* row groups [rg0, rg1) */
    size_t nrg_sel;
    bool nomem = false, ok = true;
    memset(out, 0, sizeof(PqColData) * (size_t)nc);
    for (int i = 0; i < nc; i++) {
        int c = cols[i];
        if (f->ctype[c] == SIO_NONE) {
            mth_message("Import", "pqunsup", "Column \"%s\" of %s uses %s, which is not supported.",
                        f->m.schema[f->leaf[c]].name, path, f->unsup[c]);
            return false;
        }
    }
    while (rg0 < f->m.nrg && f->rg_start[rg0 + 1] <= lo) rg0++;
    rg1 = rg0;
    while (rg1 < f->m.nrg && f->rg_start[rg1] < hi) rg1++;
    int64_t rs = rg0 < f->m.nrg ? f->rg_start[rg0] : lo;
    int64_t re = rg1 > rg0 ? f->rg_start[rg1] : rs;
    int64_t span = re - rs;
    nrg_sel = (size_t)(rg1 - rg0);
    int ntask = (int)nrg_sel * nc;
    /* String pages are bounded only by what their chunks declare: what all
     * of them declare is checked against memory (and MemoryConstrained)
     * before anything is decoded. */
    {
        int64_t sbytes = 0;
        for (int i = 0; i < nc; i++) {
            if (f->ctype[cols[i]] != SIO_STRING) continue;
            for (int r = rg0; r < rg1; r++) {
                int64_t u = f->m.rgs[r].cols[cols[i]].total_uncompressed;
                if (u > 0 && ci_add_i64(sbytes, u, &sbytes)) sbytes = INT64_MAX;
            }
        }
        if (sbytes > 0 && !mth_alloc_ok(sbytes, 1, NULL)) {
            mth_message("General", "nomem",
                        "The current computation was aborted because there was insufficient memory available to complete the computation.");
            return false;
        }
    }
    PqTask* tasks = (PqTask*)calloc((ntask > 0 ? (size_t)ntask : 1), sizeof(PqTask));
    if (!tasks) { mth_message("General", "nomem", "Out of memory."); return false; }

    for (int i = 0; i < nc; i++) {
        int c = cols[i];
        out[i].col = c;
        out[i].ct = f->ctype[c];
        /* Not pre-faulted: the row count is the footer's, which the pages can
         * still contradict, and a lying count must not cost memory. */
        out[i].buf = sio_buf_alloc_lazy(span > 0 ? span : 1, mem_size(f->ctype[c]), &nomem);
        if (!out[i].buf) { ok = false; break; }
        if (f->m.schema[f->leaf[c]].repetition == PQ_OPTIONAL) {
            out[i].mask = (uint8_t*)calloc((size_t)(span > 0 ? span : 1), 1);
            if (!out[i].mask) { mth_message("General", "nomem", "Out of memory."); ok = false; break; }
        }
    }
    if (ok) {
        int k = 0;
        for (int r = rg0; r < rg1; r++)
            for (int i = 0; i < nc; i++, k++) {
                PqTask* t = &tasks[k];
                t->f = f; t->path = path; t->rg = r; t->col = cols[i];
                t->dest = out[i].buf;
                t->mask = out[i].mask;
                t->row0 = f->rg_start[r] - rs;
            }
        /* In batches, so an interrupt, TimeConstrained or MemoryConstrained
         * is noticed between them on a long read (the trip is recorded and
         * the evaluator raises the abort at its next poll). */
        for (int k0 = 0; k0 < ntask && ok; k0 += 64) {
            int k1 = k0 + 64 < ntask ? k0 + 64 : ntask;
            sio_lib_enter();
            nd_parallel_for_grain((size_t)(k1 - k0), 1, task_run, tasks + k0);
            sio_lib_leave();
            for (k = k0; k < k1; k++)
                if (tasks[k].err) { report_task(f, path, &tasks[k]); ok = false; break; }
            if (ok && k1 < ntask && sio_should_stop()) ok = false;
        }
    }
    if (ok) {
        /* Turn string offsets into pointers and hand the arenas to the column. */
        for (int i = 0; i < nc; i++) {
            int nr = (int)nrg_sel;
            for (int r = 0; r < nr; r++) out[i].nnull += tasks[r * nc + i].nnull;
            if (out[i].ct != SIO_STRING) continue;
            out[i].arenas = (char**)calloc(nrg_sel + 1, sizeof(char*));
            if (!out[i].arenas) { mth_message("General", "nomem", "Out of memory."); ok = false; break; }
            for (int r = 0; r < nr; r++) {
                PqTask* t = &tasks[r * nc + i];
                char** slot = (char**)out[i].buf + t->row0;
                int64_t n = f->m.rgs[t->rg].num_rows;
                for (int64_t q = 0; q < n; q++) {
                    uintptr_t o = (uintptr_t)slot[q];
                    slot[q] = o ? t->arena + (o - 1) : NULL;
                }
                out[i].arenas[out[i].narenas++] = t->arena;
                t->arena = NULL;
            }
        }
    }
    for (int k = 0; k < ntask; k++) free(tasks[k].arena);
    free(tasks);
    if (!ok) {
        for (int i = 0; i < nc; i++) coldata_free(&out[i]);
        return false;
    }
    /* Shift so that buf[0] is row lo. */
    int64_t off = lo - rs;
    if (off > 0) {
        size_t es = mem_size(f->ctype[cols[0]]);
        for (int i = 0; i < nc; i++) {
            es = mem_size(out[i].ct);
            memmove(out[i].buf, (uint8_t*)out[i].buf + (size_t)off * es, (size_t)(hi - lo) * es);
            if (out[i].mask) {
                memmove(out[i].mask, out[i].mask + off, (size_t)(hi - lo));
                int64_t nn = 0;
                for (int64_t q = 0; q < hi - lo; q++) nn += out[i].mask[q];
                out[i].nnull = nn;
            }
        }
    } else if (hi - lo < span) {
        for (int i = 0; i < nc; i++)
            if (out[i].mask) {
                int64_t nn = 0;
                for (int64_t q = 0; q < hi - lo; q++) nn += out[i].mask[q];
                out[i].nnull = nn;
            }
    }
    return true;
}

/* ===================================================== row selection */

typedef struct {
    bool     all;          /* every row (no copy needed) */
    bool     scalar;       /* one row: the row axis is dropped */
    int64_t  n;            /* rows selected */
    int64_t* rows;         /* selected rows (0-based), NULL when all */
    int64_t  lo, hi;       /* bounding range [lo, hi) */
} RowSel;

static bool rowsel_parse(Expr* const* args, size_t nargs, int64_t nrows, RowSel* s)
{
    memset(s, 0, sizeof *s);
    if (nargs == 0) { s->all = true; s->n = nrows; s->lo = 0; s->hi = nrows; return true; }
    SioSlab slab;
    memset(&slab, 0, sizeof slab);
    if (!sio_slab_parse(args, nargs, &slab)) {
        mth_message("Import", "hslab", "The row specification is not a valid part specification.");
        return false;
    }
    int64_t od[SIO_MAX_RANK];
    int orank = 0;
    if (!sio_slab_resolve(&slab, 1, &nrows, od, &orank)) { sio_slab_free(&slab); return false; }
    SioSel* q = &slab.sel[0];
    if (q->kind == SIO_SEL_ALL) {
        s->all = true; s->n = nrows; s->lo = 0; s->hi = nrows;
        sio_slab_free(&slab);
        return true;
    }
    s->scalar = q->kind == SIO_SEL_INDEX;
    s->n = q->kind == SIO_SEL_LIST ? q->n : q->count;
    s->rows = (int64_t*)malloc((s->n > 0 ? (size_t)s->n : 1) * sizeof(int64_t));
    if (!s->rows) { sio_slab_free(&slab); mth_message("General", "nomem", "Out of memory."); return false; }
    int64_t mn = INT64_MAX, mx = -1;
    for (int64_t i = 0; i < s->n; i++) {
        int64_t r = q->kind == SIO_SEL_LIST ? q->list[i] : q->start + i * q->stride;
        s->rows[i] = r;
        if (r < mn) mn = r;
        if (r > mx) mx = r;
    }
    if (s->n == 0) { mn = 0; mx = -1; }
    s->lo = mn;
    s->hi = mx + 1;
    if (!s->scalar && s->n == nrows && s->lo == 0 && s->hi == nrows) {
        bool ident = true;
        for (int64_t i = 0; i < s->n && ident; i++) ident = s->rows[i] == i;
        if (ident) { free(s->rows); s->rows = NULL; s->all = true; }
    }
    sio_slab_free(&slab);
    return true;
}

/* Apply the selection to a column read over [sel->lo, sel->hi). */
static bool coldata_select(PqColData* c, const RowSel* s)
{
    if (s->all) return true;
    bool contiguous = true;
    for (int64_t i = 0; i < s->n && contiguous; i++) contiguous = s->rows[i] == s->lo + i;
    if (contiguous) return true;     /* already rows [lo, lo + n) */
    size_t es = mem_size(c->ct);
    uint8_t* nb = (uint8_t*)malloc((s->n > 0 ? (size_t)s->n : 1) * es);
    uint8_t* nm = c->mask ? (uint8_t*)malloc((s->n > 0 ? (size_t)s->n : 1)) : NULL;
    if (!nb || (c->mask && !nm)) { free(nb); free(nm); mth_message("General", "nomem", "Out of memory."); return false; }
    int64_t nn = 0;
    for (int64_t i = 0; i < s->n; i++) {
        int64_t r = s->rows[i] - s->lo;
        memcpy(nb + (size_t)i * es, (uint8_t*)c->buf + (size_t)r * es, es);
        if (nm) { nm[i] = c->mask[r]; nn += nm[i]; }
    }
    free(c->buf);
    free(c->mask);
    c->buf = nb;
    c->mask = nm;
    c->nnull = nn;
    return true;
}

/* ===================================================== Expr results */

/* The request with "MissingValues" -> None read as Automatic: a Parquet null
 * has no stored value to fall back to. */
static SioRequest mv_request(const SioRequest* rq)
{
    SioRequest q = *rq;
    if (q.mv_mode == SIO_MV_NONE) q.mv_mode = SIO_MV_AUTO;
    return q;
}

/* One column (n selected rows, or the single row when scalar) as an Expr.
 * Consumes c->buf (and the string pointers' meaning; arenas stay with c). */
static Expr* column_expr(PqColData* c, int64_t n, bool scalar, const SioRequest* rq)
{
    int rank = scalar ? 0 : 1;
    int64_t dims[1] = { n };
    Expr* e;
    if (c->ct == SIO_STRING) {
        e = sio_strings((char* const*)c->buf, rank, dims);
    } else if (c->ct == SIO_U64) {
        e = sio_wrap_u64((uint64_t*)c->buf, rank, dims, rq->array_type);
        c->buf = NULL;
    } else {
        e = sio_wrap(c->buf, sio_mem_dtype(c->ct), rank, dims, rq->array_type);
        c->buf = NULL;
    }
    if (c->mask && c->nnull > 0 && e) {
        SioRequest q = mv_request(rq);
        e = sio_apply_missing(e, c->mask, c->nnull, &q);
    }
    return e ? e : sio_failed();
}

/* Element k of a column Expr (packed array or List), as a fresh Expr. */
static Expr* col_elem(const Expr* col, int64_t k)
{
    if (col->type == EXPR_NDARRAY) return ndarray_element_to_expr(col, (size_t)k);
    if (col->type == EXPR_FUNCTION && (size_t)k < col->data.function.arg_count)
        return expr_copy(col->data.function.args[k]);
    return expr_copy((Expr*)col);
}

/* The table as rows. All numeric columns of one dtype with no nulls: one
 * packed rows x cols buffer; otherwise a List of row Lists. */
static Expr* rows_expr(PqColData* cd, int nc, int64_t n, bool scalar, const SioRequest* rq)
{
    bool uniform = nc > 0;
    NDType dt = NDT_FLOAT64;
    for (int i = 0; i < nc && uniform; i++) {
        if (cd[i].ct == SIO_STRING || cd[i].ct == SIO_U64 || (cd[i].mask && cd[i].nnull > 0)) uniform = false;
        else if (i == 0) dt = sio_mem_dtype(cd[i].ct);
        else if (sio_mem_dtype(cd[i].ct) != dt) uniform = false;
    }
    if (uniform) {
        size_t es = ndt_elem_size(dt);
        bool nomem = false;
        uint8_t* b = (uint8_t*)sio_buf_alloc(n * nc > 0 ? n * nc : 1, es, &nomem);
        if (!b) return sio_failed();
        for (int i = 0; i < nc; i++) {
            const uint8_t* s = (const uint8_t*)cd[i].buf;
            for (int64_t r = 0; r < n; r++) memcpy(b + ((size_t)r * (size_t)nc + (size_t)i) * es, s + (size_t)r * es, es);
        }
        int64_t dims[2] = { n, nc };
        if (scalar) return sio_wrap(b, dt, 1, dims + 1, rq->array_type);
        return sio_wrap(b, dt, 2, dims, rq->array_type);
    }
    Expr** cols = (Expr**)calloc((nc > 0 ? (size_t)nc : 1), sizeof(Expr*));
    if (!cols) return sio_failed();
    for (int i = 0; i < nc; i++) cols[i] = column_expr(&cd[i], n, false, rq);
    Expr* out;
    if (scalar) {
        Expr** row = (Expr**)malloc((nc > 0 ? (size_t)nc : 1) * sizeof(Expr*));
        for (int i = 0; i < nc; i++) row[i] = col_elem(cols[i], 0);
        out = sio_list(row, (size_t)nc);
        free(row);
    } else {
        Expr** rows = (Expr**)malloc((n > 0 ? (size_t)n : 1) * sizeof(Expr*));
        Expr** row = (Expr**)malloc((nc > 0 ? (size_t)nc : 1) * sizeof(Expr*));
        for (int64_t r = 0; r < n; r++) {
            for (int i = 0; i < nc; i++) row[i] = col_elem(cols[i], r);
            rows[r] = sio_list(row, (size_t)nc);
        }
        out = sio_list(rows, (size_t)n);
        free(rows);
        free(row);
    }
    for (int i = 0; i < nc; i++) expr_free(cols[i]);
    free(cols);
    return out;
}

/* Column spec: a name, a 1-based index, or a list of either. Fills idx[]
 * (malloc'd); *single when the spec named one column. False after a message. */
static bool parse_colspec(const PqFile* f, const char* path, const Expr* spec, int** idx, int* n, bool* single)
{
    const Expr* const* items = &spec;
    size_t ni = 1;
    *single = true;
    if (spec->type == EXPR_SYMBOL && spec->data.symbol.name == SYM_All) {
        *single = false;
        *idx = (int*)malloc(sizeof(int) * (f->ncols > 0 ? (size_t)f->ncols : 1));
        if (!*idx) return false;
        for (int c = 0; c < f->ncols; c++) (*idx)[c] = c;
        *n = f->ncols;
        return true;
    }
    if (spec->type == EXPR_FUNCTION && spec->data.function.head->type == EXPR_SYMBOL &&
        spec->data.function.head->data.symbol.name == SYM_List) {
        items = (const Expr* const*)spec->data.function.args;
        ni = spec->data.function.arg_count;
        *single = false;
    }
    *idx = (int*)malloc(sizeof(int) * (ni ? ni : 1));
    if (!*idx) return false;
    for (size_t i = 0; i < ni; i++) {
        const Expr* it = items[i];
        int c = -1;
        if (it->type == EXPR_STRING) {
            for (int q = 0; q < f->ncols; q++)
                if (strcmp(f->m.schema[f->leaf[q]].name, it->data.string) == 0) { c = q; break; }
            if (c < 0) {
                free(*idx);
                mth_message("Import", "noelem", "The column \"%s\" is not present in %s.", it->data.string, path);
                return false;
            }
        } else if (it->type == EXPR_INTEGER) {
            int64_t k = it->data.integer;
            if (k < 0) k += f->ncols + 1;
            if (k < 1 || k > f->ncols) {
                free(*idx);
                mth_message("Import", "noelem", "Column %lld is not present in %s, which has %d columns.",
                            (long long)it->data.integer, path, f->ncols);
                return false;
            }
            c = (int)k - 1;
        } else {
            free(*idx);
            mth_message("Import", "noelem", "A column must be named by a string or an index.");
            return false;
        }
        (*idx)[i] = c;
    }
    *n = (int)ni;
    return true;
}

static const char* sio_name_of(const PqFile* f, int c)
{
    if (f->ctype[c] != SIO_NONE) return sio_type_name(f->ctype[c]);
    return phys_name(f->m.schema[f->leaf[c]].phys);
}

static const char* logical_name(const PqSchemaEl* el, char* buf, size_t n)
{
    static const char* units[] = { "ms", "us", "ns" };
    switch (el->logical) {
    case PQ_LT_STRING: return "String";
    case PQ_LT_ENUM: return "Enum";
    case PQ_LT_DECIMAL: snprintf(buf, n, "Decimal(%d, %d)", el->precision, el->scale); return buf;
    case PQ_LT_DATE: return "Date";
    case PQ_LT_TIME: snprintf(buf, n, "Time(%s%s)", units[el->time_unit % 3], el->utc ? ", UTC" : ""); return buf;
    case PQ_LT_TIMESTAMP: snprintf(buf, n, "Timestamp(%s%s)", units[el->time_unit % 3], el->utc ? ", UTC" : ""); return buf;
    case PQ_LT_INTEGER: snprintf(buf, n, "Integer(%d, %s)", el->int_bits, el->int_signed ? "signed" : "unsigned"); return buf;
    case PQ_LT_JSON: return "JSON";
    case PQ_LT_BSON: return "BSON";
    case PQ_LT_UUID: return "UUID";
    case PQ_LT_FLOAT16: return "Float16";
    default: break;
    }
    switch (el->converted) {
    case PQ_CT_UTF8: return "String";
    case PQ_CT_DATE: return "Date";
    case PQ_CT_TIMESTAMP_MILLIS: return "Timestamp(ms)";
    case PQ_CT_TIMESTAMP_MICROS: return "Timestamp(us)";
    case PQ_CT_TIME_MILLIS: return "Time(ms)";
    case PQ_CT_TIME_MICROS: return "Time(us)";
    case PQ_CT_INT_8: return "Integer(8, signed)";
    case PQ_CT_INT_16: return "Integer(16, signed)";
    case PQ_CT_INT_32: return "Integer(32, signed)";
    case PQ_CT_INT_64: return "Integer(64, signed)";
    case PQ_CT_UINT_8: return "Integer(8, unsigned)";
    case PQ_CT_UINT_16: return "Integer(16, unsigned)";
    case PQ_CT_UINT_32: return "Integer(32, unsigned)";
    case PQ_CT_UINT_64: return "Integer(64, unsigned)";
    default: return "None";
    }
}

static const char* enc_name(int e)
{
    switch (e) {
    case PQ_ENC_PLAIN: return "PLAIN";
    case PQ_ENC_PLAIN_DICTIONARY: return "PLAIN_DICTIONARY";
    case PQ_ENC_RLE: return "RLE";
    case PQ_ENC_BIT_PACKED: return "BIT_PACKED";
    case PQ_ENC_DELTA_BINARY_PACKED: return "DELTA_BINARY_PACKED";
    case PQ_ENC_DELTA_LENGTH_BYTE_ARRAY: return "DELTA_LENGTH_BYTE_ARRAY";
    case PQ_ENC_DELTA_BYTE_ARRAY: return "DELTA_BYTE_ARRAY";
    case PQ_ENC_RLE_DICTIONARY: return "RLE_DICTIONARY";
    case PQ_ENC_BYTE_STREAM_SPLIT: return "BYTE_STREAM_SPLIT";
    default: return "UNKNOWN";
    }
}

static Expr* schema_expr(const PqFile* f)
{
    Expr** keys = (Expr**)malloc(sizeof(Expr*) * (f->ncols > 0 ? (size_t)f->ncols : 1));
    Expr** vals = (Expr**)malloc(sizeof(Expr*) * (f->ncols > 0 ? (size_t)f->ncols : 1));
    for (int c = 0; c < f->ncols; c++) {
        const PqSchemaEl* el = &f->m.schema[f->leaf[c]];
        char lb[64];
        uint32_t enc = 0;
        int codec = -1;
        bool mixed = false;
        for (int r = 0; r < f->m.nrg; r++) {
            enc |= f->m.rgs[r].cols[c].enc_mask;
            if (codec < 0) codec = f->m.rgs[r].cols[c].codec;
            else if (codec != f->m.rgs[r].cols[c].codec) mixed = true;
        }
        Expr* encs[32];
        int ne = 0;
        for (int e = 0; e < 32; e++) if (enc & ((uint32_t)1 << e)) encs[ne++] = sio_str(enc_name(e));
        Expr* k5[6] = { sio_str("PhysicalType"), sio_str("LogicalType"), sio_str("Repetition"),
                        sio_str("Encodings"), sio_str("Compression"), sio_str("DataFormat") };
        Expr* v5[6] = {
            sio_str(phys_name(el->phys)),
            sio_str(logical_name(el, lb, sizeof lb)),
            sio_str(el->repetition == PQ_OPTIONAL ? "Optional" : "Required"),
            sio_list(encs, (size_t)ne),
            sio_str(codec < 0 ? "None" : mixed ? "Mixed" : pq_codec_name(codec)),
            sio_str(sio_name_of(f, c))
        };
        keys[c] = sio_str(el->name);
        vals[c] = sio_assoc(k5, v5, 6);
    }
    Expr* out = sio_assoc(keys, vals, (size_t)f->ncols);
    free(keys);
    free(vals);
    return out;
}

static Expr* metadata_expr(const PqFile* f)
{
    Expr** keys = (Expr**)malloc(sizeof(Expr*) * (f->m.nkv > 0 ? (size_t)f->m.nkv : 1));
    Expr** vals = (Expr**)malloc(sizeof(Expr*) * (f->m.nkv > 0 ? (size_t)f->m.nkv : 1));
    for (int i = 0; i < f->m.nkv; i++) {
        keys[i] = sio_str(f->m.kv_key[i]);
        vals[i] = f->m.kv_val[i] ? sio_str(f->m.kv_val[i]) : sio_missing();
    }
    Expr* out = sio_assoc(keys, vals, (size_t)f->m.nkv);
    free(keys);
    free(vals);
    return out;
}

/* Read columns idx[0..nc) over the row selection and build the element. */
typedef enum { OUT_ASSOC, OUT_ROWS, OUT_COLUMNS, OUT_ONE } OutShape;

static Expr* read_shape(const PqFile* f, const SioRequest* rq, const int* idx, int nc, const RowSel* s, OutShape shape)
{
    PqColData* cd = (PqColData*)calloc((nc > 0 ? (size_t)nc : 1), sizeof(PqColData));
    if (!cd) return sio_failed();
    if (nc > 0 && !read_columns(f, rq->path, idx, nc, s->lo, s->hi, cd)) { free(cd); return sio_failed(); }
    for (int i = 0; i < nc; i++)
        if (!coldata_select(&cd[i], s)) {
            for (int j = 0; j < nc; j++) coldata_free(&cd[j]);
            free(cd);
            return sio_failed();
        }
    Expr* out;
    if (shape == OUT_ROWS) {
        out = rows_expr(cd, nc, s->n, s->scalar, rq);
    } else {
        Expr** vals = (Expr**)malloc(sizeof(Expr*) * (nc > 0 ? (size_t)nc : 1));
        for (int i = 0; i < nc; i++) vals[i] = column_expr(&cd[i], s->n, s->scalar, rq);
        if (shape == OUT_ONE) {
            out = vals[0];
        } else if (shape == OUT_COLUMNS) {
            out = sio_list(vals, (size_t)nc);
        } else {
            Expr** keys = (Expr**)malloc(sizeof(Expr*) * (nc > 0 ? (size_t)nc : 1));
            for (int i = 0; i < nc; i++) keys[i] = sio_str(f->m.schema[f->leaf[idx[i]]].name);
            out = sio_assoc(keys, vals, (size_t)nc);
            free(keys);
        }
        free(vals);
    }
    for (int i = 0; i < nc; i++) coldata_free(&cd[i]);
    free(cd);
    return out;
}

Expr* sio_parquet_import(const SioRequest* rq)
{
    PqFile f;
    Expr* out = NULL;
    const char* el = rq->elem;
    if (pqf_open(rq->path, &f) != 0) return sio_failed();

    if (!el || strcmp(el, "Data") == 0 || strcmp(el, "Columns") == 0) {
        bool is_cols = el && strcmp(el, "Columns") == 0;
        int* idx = NULL;
        int nc = 0;
        bool single = false;
        Expr* const* rowargs = rq->elem_args;
        size_t nrow = rq->nelem_args;
        if (is_cols && rq->nelem_args >= 1) {
            if (!parse_colspec(&f, rq->path, rq->elem_args[0], &idx, &nc, &single)) { pqf_free(&f); return sio_failed(); }
            rowargs++;
            nrow--;
        } else {
            idx = (int*)malloc(sizeof(int) * (f.ncols > 0 ? (size_t)f.ncols : 1));
            if (!idx) { pqf_free(&f); return sio_failed(); }
            for (int c = 0; c < f.ncols; c++) idx[c] = c;
            nc = f.ncols;
        }
        if (!el && nrow > 0) {
            free(idx);
            pqf_free(&f);
            return sio_noelem("", SIO_FMT_PARQUET);
        }
        RowSel s;
        if (!rowsel_parse(rowargs, nrow, f.m.num_rows, &s)) { free(idx); pqf_free(&f); return sio_failed(); }
        OutShape shape = !el ? OUT_ASSOC : !is_cols ? OUT_ROWS : single ? OUT_ONE : OUT_COLUMNS;
        out = read_shape(&f, rq, idx, nc, &s, shape);
        free(s.rows);
        free(idx);
    } else if (rq->nelem_args > 0) {
        out = sio_noelem(el, SIO_FMT_PARQUET);
    } else if (strcmp(el, "ColumnLabels") == 0) {
        Expr** it = (Expr**)malloc(sizeof(Expr*) * (f.ncols > 0 ? (size_t)f.ncols : 1));
        for (int c = 0; c < f.ncols; c++) it[c] = sio_str(f.m.schema[f.leaf[c]].name);
        out = sio_list(it, (size_t)f.ncols);
        free(it);
    } else if (strcmp(el, "ColumnTypes") == 0) {
        Expr** it = (Expr**)malloc(sizeof(Expr*) * (f.ncols > 0 ? (size_t)f.ncols : 1));
        for (int c = 0; c < f.ncols; c++) it[c] = sio_str(sio_name_of(&f, c));
        out = sio_list(it, (size_t)f.ncols);
        free(it);
    } else if (strcmp(el, "Dimensions") == 0) {
        int64_t d[2] = { f.m.num_rows, f.ncols };
        out = sio_dims_expr(2, d);
    } else if (strcmp(el, "RowGroupCount") == 0) {
        out = sio_int(f.m.nrg);
    } else if (strcmp(el, "Metadata") == 0) {
        out = metadata_expr(&f);
    } else if (strcmp(el, "Schema") == 0) {
        out = schema_expr(&f);
    } else if (strcmp(el, "Summary") == 0) {
        Expr* k[6] = { sio_str("Format"), sio_str("RowCount"), sio_str("ColumnCount"),
                       sio_str("RowGroupCount"), sio_str("CreatedBy"), sio_str("FileSize") };
        Expr* v[6] = { sio_str("Parquet"), sio_int(f.m.num_rows), sio_int(f.ncols), sio_int(f.m.nrg),
                       f.m.created_by ? sio_str(f.m.created_by) : sio_missing(), sio_int(f.file_size) };
        out = sio_assoc(k, v, 6);
    } else {
        out = sio_noelem(el, SIO_FMT_PARQUET);
    }
    pqf_free(&f);
    return out ? out : sio_failed();
}

/* ================================================================ export */

typedef struct {
    const char* name;      /* borrowed (from the data Expr or the names table) */
    SioView     v;
    bool        have_view;
    SioType     ft;        /* file type */
    int         phys;
    const void* data;      /* values in file layout (stored width), little-endian on LE hosts */
    void*       owned;     /* converted buffer, if any */
    bool        optional;
    bool        dict;      /* strings: dictionary-encode */
} WCol;

typedef struct { const void* p; size_t n; void* own; } Seg;

typedef struct {
    /* inputs */
    WCol*   col;
    int64_t r0, nr;        /* rows of this chunk */
    int     codec, level;
    /* outputs */
    Seg*    segs;
    int     nseg, cseg;
    int64_t dict_rel;      /* offset of the dictionary page within the chunk, -1 */
    int64_t data_rel;      /* offset of the first data page */
    int64_t usize, csize;  /* totals */
    uint32_t enc_mask;
    bool    err;
} WTask;

static bool seg_add(WTask* t, const void* p, size_t n, void* own)
{
    if (t->nseg == t->cseg) {
        int nc = t->cseg ? t->cseg * 2 : 16;
        Seg* ns = (Seg*)realloc(t->segs, sizeof(Seg) * (size_t)nc);
        if (!ns) { free(own); t->err = true; return false; }
        t->segs = ns;
        t->cseg = nc;
    }
    t->segs[t->nseg].p = p;
    t->segs[t->nseg].n = n;
    t->segs[t->nseg].own = own;
    t->nseg++;
    return true;
}

static size_t stored_size(int phys) { return phys_size(phys); }

/* Header for a page. */
static void page_header(PqBuf* w, int type, size_t usz, size_t csz, int32_t nvals, int enc)
{
    tw_i32(w, 1, type);
    tw_i32(w, 2, (int32_t)usz);
    tw_i32(w, 3, (int32_t)csz);
    if (type == PQ_PAGE_DICTIONARY) {
        tw_struct(w, 7);
        tw_i32(w, 1, nvals);
        tw_i32(w, 2, PQ_ENC_PLAIN);
        tw_end(w);
    } else {
        tw_struct(w, 5);
        tw_i32(w, 1, nvals);
        tw_i32(w, 2, enc);
        tw_i32(w, 3, PQ_ENC_RLE);
        tw_i32(w, 4, PQ_ENC_RLE);
        tw_end(w);
    }
    tw_end(w);
}

/* Emit a page (header + body). Takes ownership of body_own (may be NULL when
 * body points into caller memory that outlives the write). */
static void emit_page(WTask* t, int type, int32_t nvals, int enc, const uint8_t* body, size_t blen,
                      void* body_own, int64_t* rel_pos)
{
    const uint8_t* out = body;
    size_t olen = blen;
    void* oown = body_own;
    if (t->codec != PQ_CODEC_UNCOMPRESSED) {
        uint8_t* cb = NULL;
        size_t cl = 0;
        if (pq_compress(t->codec, t->level, body, blen, &cb, &cl) != 0) { free(body_own); t->err = true; return; }
        free(body_own);
        out = cb; olen = cl; oown = cb;
    }
    if (blen > 0x7fffffffu || olen > 0x7fffffffu) { free(oown); t->err = true; return; }
    PqBuf h;
    pq_buf_init(&h);
    page_header(&h, type, blen, olen, nvals, enc);
    if (h.err) { pq_buf_free(&h); free(oown); t->err = true; return; }
    if (rel_pos) *rel_pos = t->csize;
    t->csize += (int64_t)h.n + (int64_t)olen;
    t->usize += (int64_t)h.n + (int64_t)blen;
    if (!seg_add(t, h.b, h.n, h.b)) { free(oown); return; }
    seg_add(t, out, olen, oown);
}

/* Def levels of rows [a, b) into w (4-byte length + RLE). */
static void put_levels(PqBuf* w, const uint8_t* missing, int64_t a, int64_t b)
{
    uint8_t* lv = (uint8_t*)malloc((size_t)(b - a ? b - a : 1));
    if (!lv) { w->err = true; return; }
    for (int64_t k = a; k < b; k++) lv[k - a] = missing[k] ? 0 : 1;
    PqBuf r;
    pq_buf_init(&r);
    pq_rle_encode(&r, lv, true, b - a, 1);
    free(lv);
    if (r.err) { w->err = true; pq_buf_free(&r); return; }
    pq_buf_le32(w, (uint32_t)r.n);
    pq_buf_put(w, r.b, r.n);
    pq_buf_free(&r);
}

/* FNV-1a over a string. */
static uint64_t str_hash(const char* s, size_t n)
{
    uint64_t h = 1469598103934665603ull;
    for (size_t i = 0; i < n; i++) { h ^= (uint8_t)s[i]; h *= 1099511628211ull; }
    return h;
}

/* Build the dictionary of rows [r0, r0+nr): ids[k] per row (missing rows
 * skipped), entries in first-seen order. False when it does not pay (then
 * the chunk is written PLAIN). */
static bool build_dict(const WCol* c, int64_t r0, int64_t nr, uint32_t** ids_out, int64_t** ent_out, int64_t* nent_out)
{
    size_t cap = 16;
    while (cap < (size_t)nr * 2) cap *= 2;
    int64_t* slot = (int64_t*)malloc(cap * sizeof(int64_t));
    uint32_t* ids = (uint32_t*)malloc((nr > 0 ? (size_t)nr : 1) * sizeof(uint32_t));
    int64_t* ent = (int64_t*)malloc((nr > 0 ? (size_t)nr : 1) * sizeof(int64_t));
    if (!slot || !ids || !ent) { free(slot); free(ids); free(ent); return false; }
    for (size_t i = 0; i < cap; i++) slot[i] = -1;
    int64_t nent = 0;
    size_t dbytes = 0;
    for (int64_t k = 0; k < nr; k++) {
        int64_t row = r0 + k;
        if (c->v.missing && c->v.missing[row]) { ids[k] = 0; continue; }
        const char* s = c->v.strs[row];
        size_t n = strlen(s);
        size_t h = (size_t)(str_hash(s, n) & (cap - 1));
        for (;;) {
            int64_t e = slot[h];
            if (e < 0) {
                slot[h] = nent;
                ent[nent] = row;
                ids[k] = (uint32_t)nent;
                nent++;
                dbytes += n + 4;
                break;
            }
            if (strcmp(c->v.strs[ent[e]], s) == 0) { ids[k] = (uint32_t)e; break; }
            h = (h + 1) & (cap - 1);
        }
        /* Not worth it: most values distinct, or a dictionary page past 64 MiB. */
        if (dbytes > ((size_t)64 << 20)) { free(slot); free(ids); free(ent); return false; }
    }
    free(slot);
    if (nent > 0 && nent > nr / 2 + 16) { free(ids); free(ent); return false; }
    *ids_out = ids;
    *ent_out = ent;
    *nent_out = nent;
    return true;
}

#define PQ_PAGE_BYTES ((size_t)1 << 20)

static void encode_chunk(WTask* t)
{
    WCol* c = t->col;
    int64_t r0 = t->r0, nr = t->nr;
    const uint8_t* miss = c->v.missing;
    t->dict_rel = -1;
    t->data_rel = 0;
    t->enc_mask = ((uint32_t)1 << PQ_ENC_PLAIN) | ((uint32_t)1 << PQ_ENC_RLE);

    if (c->phys == PQ_BYTE_ARRAY) {
        uint32_t* ids = NULL;
        int64_t* ent = NULL;
        int64_t nent = 0;
        bool use_dict = c->dict && nr > 0 && build_dict(c, r0, nr, &ids, &ent, &nent);
        if (use_dict) {
            PqBuf d;
            pq_buf_init(&d);
            for (int64_t e = 0; e < nent; e++) {
                const char* s = c->v.strs[ent[e]];
                size_t n = strlen(s);
                pq_buf_le32(&d, (uint32_t)n);
                pq_buf_put(&d, s, n);
            }
            free(ent);
            if (d.err) { pq_buf_free(&d); free(ids); t->err = true; return; }
            emit_page(t, PQ_PAGE_DICTIONARY, (int32_t)nent, PQ_ENC_PLAIN, d.b, d.n, d.b, &t->dict_rel);
            t->enc_mask |= (uint32_t)1 << PQ_ENC_RLE_DICTIONARY;
            int bw = pq_bit_width(nent > 1 ? (uint32_t)(nent - 1) : 1);
            int64_t per = 262144;
            bool first = true;
            for (int64_t a = 0; a < nr && !t->err; a += per) {
                int64_t b = a + per < nr ? a + per : nr;
                PqBuf p;
                pq_buf_init(&p);
                if (c->optional) put_levels(&p, miss, r0 + a, r0 + b);
                /* indices of the present rows */
                uint32_t* pi = (uint32_t*)malloc((size_t)(b - a) * sizeof(uint32_t));
                int64_t np = 0;
                if (!pi) { pq_buf_free(&p); t->err = true; break; }
                for (int64_t k = a; k < b; k++)
                    if (!(miss && miss[r0 + k])) pi[np++] = ids[k];
                pq_buf_byte(&p, (uint8_t)bw);
                pq_rle_encode(&p, pi, false, np, bw);
                free(pi);
                if (p.err) { pq_buf_free(&p); t->err = true; break; }
                int64_t rel;
                emit_page(t, PQ_PAGE_DATA, (int32_t)(b - a), PQ_ENC_RLE_DICTIONARY, p.b, p.n, p.b, &rel);
                if (first) { t->data_rel = rel; first = false; }
            }
            free(ids);
            return;
        }
        bool first = true;
        int64_t a = 0;
        while (a < nr && !t->err) {
            PqBuf p, vals;
            pq_buf_init(&p);
            pq_buf_init(&vals);
            int64_t b = a;
            while (b < nr && vals.n < PQ_PAGE_BYTES) {
                int64_t row = r0 + b;
                if (!(miss && miss[row])) {
                    const char* s = c->v.strs[row];
                    size_t n = strlen(s);
                    pq_buf_le32(&vals, (uint32_t)n);
                    pq_buf_put(&vals, s, n);
                }
                b++;
            }
            if (c->optional) put_levels(&p, miss, r0 + a, r0 + b);
            pq_buf_put(&p, vals.b, vals.n);
            pq_buf_free(&vals);
            if (p.err) { pq_buf_free(&p); t->err = true; break; }
            int64_t rel;
            emit_page(t, PQ_PAGE_DATA, (int32_t)(b - a), PQ_ENC_PLAIN, p.b, p.n, p.b, &rel);
            if (first) { t->data_rel = rel; first = false; }
            a = b;
        }
        if (nr == 0) {
            int64_t rel;
            emit_page(t, PQ_PAGE_DATA, 0, PQ_ENC_PLAIN, NULL, 0, NULL, &rel);
            t->data_rel = rel;
        }
        return;
    }

    /* Fixed-width and boolean columns. */
    size_t es = stored_size(c->phys);
    int64_t per = c->phys == PQ_BOOLEAN ? (int64_t)PQ_PAGE_BYTES * 8 : (int64_t)(PQ_PAGE_BYTES / es);
    bool first = true;
    int64_t a = 0;
    do {
        int64_t b = a + per < nr ? a + per : nr;
        int64_t rel;
        if (c->phys != PQ_BOOLEAN && !c->optional && pq_host_le()) {
            /* The column buffer itself is the page body. */
            const uint8_t* body = (const uint8_t*)c->data + (size_t)(r0 + a) * es;
            emit_page(t, PQ_PAGE_DATA, (int32_t)(b - a), PQ_ENC_PLAIN, body, (size_t)(b - a) * es, NULL, &rel);
        } else {
            PqBuf p;
            pq_buf_init(&p);
            if (c->optional) put_levels(&p, miss, r0 + a, r0 + b);
            if (c->phys == PQ_BOOLEAN) {
                const uint8_t* s = (const uint8_t*)c->data;
                uint8_t acc = 0;
                int nb = 0;
                for (int64_t k = r0 + a; k < r0 + b; k++) {
                    if (miss && miss[k]) continue;
                    if (s[k]) acc |= (uint8_t)(1u << nb);
                    if (++nb == 8) { pq_buf_byte(&p, acc); acc = 0; nb = 0; }
                }
                if (nb) pq_buf_byte(&p, acc);
            } else {
                const uint8_t* s = (const uint8_t*)c->data;
                size_t start = p.n;
                for (int64_t k = r0 + a; k < r0 + b; k++) {
                    if (miss && miss[k]) continue;
                    pq_buf_put(&p, s + (size_t)k * es, es);
                }
                if (!pq_host_le() && !p.err) pq_bswap(p.b + start, (int64_t)((p.n - start) / es), es);
            }
            if (p.err) { pq_buf_free(&p); t->err = true; break; }
            emit_page(t, PQ_PAGE_DATA, (int32_t)(b - a), PQ_ENC_PLAIN, p.b, p.n, p.b, &rel);
        }
        if (first) { t->data_rel = rel; first = false; }
        a = b;
    } while (a < nr && !t->err);
}

static bool wtask_run(void* ctx, size_t lo, size_t hi)
{
    WTask* ts = (WTask*)ctx;
    for (size_t k = lo; k < hi; k++) encode_chunk(&ts[k]);
    return true;
}

static void wtask_free(WTask* t)
{
    for (int i = 0; i < t->nseg; i++) free(t->segs[i].own);
    free(t->segs);
    t->segs = NULL;
    t->nseg = t->cseg = 0;
}

static bool is_list(const Expr* e)
{
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

static bool pq_is_rule(const Expr* e)
{
    return e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
           e->data.function.head->type == EXPR_SYMBOL &&
           (e->data.function.head->data.symbol.name == SYM_Rule ||
            e->data.function.head->data.symbol.name == SYM_RuleDelayed);
}

static const char* key_name(const Expr* k)
{
    if (k->type == EXPR_STRING) return k->data.string;
    if (k->type == EXPR_SYMBOL) return k->data.symbol.name;
    return NULL;
}

/* Does a rank-1 column contain Missing[...]? */
static bool has_missing(const Expr* e)
{
    if (!is_list(e)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* a = e->data.function.args[i];
        if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
            a->data.function.head->data.symbol.name == SYM_Missing)
            return true;
    }
    return false;
}

/* Data -> named column Exprs (borrowed from `data`, or created into `own`). */
typedef struct {
    int          n;
    const char** names;
    const Expr** cols;
    Expr**       own;      /* created column Exprs to free */
    int          nown;
    char**       own_names;
} ColSet;

static void colset_free(ColSet* s)
{
    for (int i = 0; i < s->nown; i++) expr_free(s->own[i]);
    for (int i = 0; i < s->n; i++) if (s->own_names) free(s->own_names[i]);
    free(s->own_names);
    free(s->own);
    free((void*)s->names);
    free((void*)s->cols);
    memset(s, 0, sizeof *s);
}

static bool colset_alloc(ColSet* s, int n)
{
    s->names = (const char**)calloc((n > 0 ? (size_t)n : 1), sizeof(char*));
    s->cols = (const Expr**)calloc((n > 0 ? (size_t)n : 1), sizeof(Expr*));
    s->own = (Expr**)calloc((n > 0 ? (size_t)n : 1), sizeof(Expr*));
    s->own_names = (char**)calloc((n > 0 ? (size_t)n : 1), sizeof(char*));
    s->n = n;
    return s->names && s->cols && s->own && s->own_names;
}

static void colset_gen_names(ColSet* s)
{
    for (int i = 0; i < s->n; i++) {
        char b[32];
        snprintf(b, sizeof b, "C%d", i + 1);
        s->own_names[i] = xstrdup(b);
        s->names[i] = s->own_names[i];
    }
}

static bool split_data(const Expr* data, ColSet* s)
{
    memset(s, 0, sizeof *s);
    /* Association or list of rules: named columns. */
    if ((is_association(data) || (is_list(data) && data->data.function.arg_count > 0)) && data->type == EXPR_FUNCTION) {
        size_t n = data->data.function.arg_count;
        bool rules = n > 0 || is_association(data);
        for (size_t i = 0; i < n && rules; i++) rules = pq_is_rule(data->data.function.args[i]);
        if (rules) {
            if (!colset_alloc(s, (int)n)) { colset_free(s); return false; }
            for (size_t i = 0; i < n; i++) {
                const Expr* r = data->data.function.args[i];
                const char* nm = key_name(r->data.function.args[0]);
                if (!nm) {
                    mth_message("Export", "pqname", "Column names must be strings.");
                    colset_free(s);
                    return false;
                }
                s->names[i] = nm;
                s->cols[i] = r->data.function.args[1];
            }
            return true;
        }
    }
    /* A packed matrix / NDArray: split its columns. */
    if (data->type == EXPR_NDARRAY && data->data.ndarray.rank == 2) {
        int64_t nr = data->data.ndarray.dims[0], nc = data->data.ndarray.dims[1];
        NDType dt = (NDType)data->data.ndarray.dtype;
        size_t es = ndt_elem_size(dt);
        if (nc > 100000) { mth_message("Export", "pqcols", "Too many columns (%lld).", (long long)nc); return false; }
        if (!colset_alloc(s, (int)nc)) { colset_free(s); return false; }
        colset_gen_names(s);
        for (int64_t j = 0; j < nc; j++) {
            bool nomem = false;
            uint8_t* b = (uint8_t*)sio_buf_alloc(nr, es, &nomem);
            if (!b) { colset_free(s); return false; }
            const uint8_t* src = (const uint8_t*)data->data.ndarray.data;
            for (int64_t r = 0; r < nr; r++) memcpy(b + (size_t)r * es, src + ((size_t)r * (size_t)nc + (size_t)j) * es, es);
            Expr* col = expr_new_ndarray_raw(1, &nr, b, dt);
            col->data.ndarray.present_as = NDA_HEAD_LIST;
            s->own[s->nown++] = col;
            s->cols[j] = col;
        }
        return true;
    }
    if (data->type == EXPR_NDARRAY) {
        if (data->data.ndarray.rank != 1) {
            mth_message("Export", "pqrank", "Only vectors and matrices can be written as Parquet columns.");
            return false;
        }
        if (!colset_alloc(s, 1)) { colset_free(s); return false; }
        colset_gen_names(s);
        s->cols[0] = data;
        return true;
    }
    if (!is_list(data)) {
        mth_message("Export", "pqdata", "The data to write as Parquet must be a list, a matrix, or columns given as an Association or a list of rules.");
        return false;
    }
    size_t n = data->data.function.arg_count;
    bool matrix = n > 0;
    size_t w = 0;
    for (size_t i = 0; i < n && matrix; i++) {
        const Expr* r = data->data.function.args[i];
        if (r->type == EXPR_NDARRAY && r->data.ndarray.rank == 1) {
            size_t len = (size_t)r->data.ndarray.dims[0];
            if (i == 0) w = len; else if (len != w) matrix = false;
            continue;
        }
        if (!is_list(r)) { matrix = false; break; }
        if (i == 0) w = r->data.function.arg_count;
        else if (r->data.function.arg_count != w) matrix = false;
    }
    if (!matrix || w == 0) {
        /* one column */
        if (!colset_alloc(s, 1)) { colset_free(s); return false; }
        colset_gen_names(s);
        s->cols[0] = data;
        return true;
    }
    /* Rows: transpose into column Lists. Packed rows are materialised element
     * by element (a list of rows is boxed already). */
    if (w > 100000) { mth_message("Export", "pqcols", "Too many columns (%lld).", (long long)w); return false; }
    if (!colset_alloc(s, (int)w)) { colset_free(s); return false; }
    colset_gen_names(s);
    for (size_t j = 0; j < w; j++) {
        Expr* col = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
        for (size_t i = 0; i < n; i++) {
            const Expr* r = data->data.function.args[i];
            col->data.function.args[i] = r->type == EXPR_NDARRAY ? ndarray_element_to_expr(r, j)
                                                                 : expr_copy(r->data.function.args[j]);
        }
        Expr* packed = pack_offer(col);   /* a numeric column goes back to a buffer */
        s->own[s->nown++] = packed;
        s->cols[j] = packed;
    }
    return true;
}

/* The file type a column is written as. */
static SioType target_type(const SioRequest* rq, const char* name, SioType have, bool* bad)
{
    const Expr* df = sio_opt(rq, "DataFormat");
    *bad = false;
    if (!df) return have;
    const char* s = NULL;
    if (df->type == EXPR_STRING) s = df->data.string;
    else if (df->type == EXPR_FUNCTION) {
        for (size_t i = 0; i < df->data.function.arg_count; i++) {
            const Expr* r = df->data.function.args[i];
            if (!pq_is_rule(r)) continue;
            const char* k = key_name(r->data.function.args[0]);
            if (k && strcmp(k, name) == 0 && r->data.function.args[1]->type == EXPR_STRING)
                s = r->data.function.args[1]->data.string;
        }
    }
    if (!s) return have;
    SioType t = sio_type_from_name(s);
    if (t == SIO_NONE || t == SIO_F16) {
        mth_message("Export", "dtype", "Unknown data format \"%s\" for column \"%s\".", s, name);
        *bad = true;
        return SIO_NONE;
    }
    return t;
}

static int parse_codec(const SioRequest* rq, bool* bad)
{
    const char* s = NULL;
    *bad = false;
    if (!sio_opt_string(rq, "CompressionMethod", &s)) return PQ_CODEC_UNCOMPRESSED;
    int c;
    char low[16];
    size_t i;
    for (i = 0; s[i] && i < sizeof low - 1; i++) low[i] = (char)((s[i] >= 'A' && s[i] <= 'Z') ? s[i] + 32 : s[i]);
    low[i] = '\0';
    if (strcmp(low, "none") == 0 || strcmp(low, "uncompressed") == 0 || strcmp(low, "automatic") == 0) c = PQ_CODEC_UNCOMPRESSED;
    else if (strcmp(low, "snappy") == 0) c = PQ_CODEC_SNAPPY;
    else if (strcmp(low, "zstd") == 0 || strcmp(low, "zstandard") == 0) c = PQ_CODEC_ZSTD;
    else if (strcmp(low, "gzip") == 0) c = PQ_CODEC_GZIP;
    else {
        mth_message("Export", "pqcodec", "Unknown compression method \"%s\"; use \"None\", \"Snappy\", \"ZSTD\" or \"GZIP\".", s);
        *bad = true;
        return -1;
    }
    if (!pq_codec_available(c)) {
        mth_message("Export", "pqcodec", "%s compression was not compiled into this kernel.", pq_codec_name(c));
        *bad = true;
        return -1;
    }
    return c;
}

/* Integer narrowing for writing: one parallel pass that range-checks the
 * exact int64 values and stores them at the physical width (INT32 for every
 * type up to 32 bits, the int64 bits themselves for UnsignedInteger64). */
typedef struct {
    const int64_t* src;
    int32_t*       dst;
    int64_t        lo, hi;      /* admissible range (UINT32_MAX fits an int64) */
    bool           u64;
} NarrowCtx;

/* One chunk; false when a value is out of range (the caller then finds the
 * first offender serially, on the failure path only). */
static bool narrow_chunk(void* vctx, size_t a, size_t b)
{
    const NarrowCtx* x = (const NarrowCtx*)vctx;
    const int64_t* s = x->src;
    bool ok = true;
    if (x->u64) {
        for (size_t k = a; k < b; k++) ok &= s[k] >= 0;
    } else {
        int64_t lo = x->lo, hi = x->hi;
        int32_t* d = x->dst;
        for (size_t k = a; k < b; k++) {
            int64_t v = s[k];
            ok &= (v >= lo) & (v <= hi);
            d[k] = (int32_t)(uint32_t)(uint64_t)v;
        }
    }
    return ok;
}

static bool narrow_ints(WCol* c)
{
    int64_t n = c->v.count;
    NarrowCtx x;
    memset(&x, 0, sizeof x);
    x.src = (const int64_t*)c->v.data;
    switch (c->ft) {
    case SIO_I8: x.lo = INT8_MIN; x.hi = INT8_MAX; break;
    case SIO_I16: x.lo = INT16_MIN; x.hi = INT16_MAX; break;
    case SIO_I32: x.lo = INT32_MIN; x.hi = INT32_MAX; break;
    case SIO_U8: x.lo = 0; x.hi = UINT8_MAX; break;
    case SIO_U16: x.lo = 0; x.hi = UINT16_MAX; break;
    case SIO_U32: x.lo = 0; x.hi = (int64_t)UINT32_MAX; break;
    default: x.u64 = true; break;      /* SIO_U64 */
    }
    if (!x.u64) {
        bool nomem = false;
        x.dst = (int32_t*)sio_buf_alloc(n, 4, &nomem);
        if (!x.dst) return false;
    }
    bool ok = nd_parallel_for((size_t)n, narrow_chunk, &x);
    if (!ok) {
        /* Find the first offending value serially (the failure path only). */
        int64_t k = 0;
        for (; k < n; k++) {
            int64_t v = x.src[k];
            if (x.u64 ? v < 0 : (v < x.lo || v > x.hi)) break;
        }
        free(x.dst);
        mth_message("Export", "range", "Cannot write %s as %s: the value %lld is out of range.",
                    c->name, sio_type_name(c->ft), (long long)(k < n ? x.src[k] : 0));
        return false;
    }
    if (x.u64) {
        c->phys = PQ_INT64;
        c->data = c->v.data;
        return true;
    }
    c->phys = PQ_INT32;
    c->data = x.dst;
    c->owned = x.dst;
    return true;
}

/* Prepare column c for writing: view, file type, stored layout. */
static bool prepare_col(const SioRequest* rq, WCol* c, const Expr* col)
{
    bool miss = has_missing(col);
    if (!sio_view_of(col, c->name, miss, &c->v)) return false;
    c->have_view = true;
    if (c->v.rank == 0) {
        mth_message("Export", "pqrank", "Column \"%s\" is not a list of values.", c->name);
        return false;
    }
    if (c->v.rank != 1) {
        mth_message("Export", "pqrank", "Column \"%s\" is not a vector (it has rank %d).", c->name, c->v.rank);
        return false;
    }
    c->optional = c->v.missing && c->v.nmissing > 0;
    if (sio_type_is_complex(c->v.type)) {
        mth_message("Export", "dtype", "Column \"%s\" is complex; Parquet has no complex type.", c->name);
        return false;
    }
    bool bad;
    SioType have = c->v.count == 0 && !c->v.strs ? SIO_F64 : c->v.type;
    c->ft = target_type(rq, c->name, have, &bad);
    if (bad) return false;
    if (c->v.type == SIO_STRING || c->ft == SIO_STRING) {
        if (c->v.type != SIO_STRING || c->ft != SIO_STRING) {
            if (c->v.count == 0) { c->ft = SIO_STRING; }
            else {
                mth_message("Export", "dtype", "Cannot write column \"%s\" as %s.", c->name, sio_type_name(c->ft));
                return false;
            }
        }
        c->phys = PQ_BYTE_ARRAY;
        bool d = true;
        if (sio_opt_bool(rq, "Dictionary", &d)) c->dict = d; else c->dict = true;
        return true;
    }
    if (c->v.count == 0) {
        /* An empty column: no data to convert. */
        switch (c->ft) {
        case SIO_BOOL: c->phys = PQ_BOOLEAN; break;
        case SIO_F32: c->phys = PQ_FLOAT; break;
        case SIO_F64: c->phys = PQ_DOUBLE; break;
        case SIO_I64: case SIO_U64: c->phys = PQ_INT64; break;
        default:
            if (sio_type_is_int(c->ft)) c->phys = PQ_INT32;
            else { mth_message("Export", "dtype", "Cannot write column \"%s\" as %s.", c->name, sio_type_name(c->ft)); return false; }
        }
        c->data = NULL;
        return true;
    }
    bool same = false;
    void* conv = NULL;
    if (c->v.type == SIO_I64 && sio_type_is_int(c->ft) && c->ft != SIO_I64)
        return narrow_ints(c);
    if (c->ft != c->v.type) {
        conv = sio_convert_for_write(&c->v, c->ft, c->name, &same);
        if (!conv && !same) return false;
    } else same = true;
    const void* src = same ? c->v.data : conv;
    switch (c->ft) {
    case SIO_BOOL: c->phys = PQ_BOOLEAN; c->data = src; c->owned = conv; return true;
    case SIO_F32: c->phys = PQ_FLOAT; c->data = src; c->owned = conv; return true;
    case SIO_F64: c->phys = PQ_DOUBLE; c->data = src; c->owned = conv; return true;
    case SIO_I64: case SIO_U64: c->phys = PQ_INT64; c->data = src; c->owned = conv; return true;
    case SIO_I32: case SIO_U32: c->phys = PQ_INT32; c->data = src; c->owned = conv; return true;
    case SIO_I8: case SIO_I16: case SIO_U8: case SIO_U16: {
        int64_t n = c->v.count;
        bool nomem = false;
        int32_t* w = (int32_t*)sio_buf_alloc(n, 4, &nomem);
        if (!w) { free(conv); return false; }
        for (int64_t k = 0; k < n; k++) {
            switch (c->ft) {
            case SIO_I8: w[k] = ((const int8_t*)src)[k]; break;
            case SIO_I16: w[k] = ((const int16_t*)src)[k]; break;
            case SIO_U8: w[k] = ((const uint8_t*)src)[k]; break;
            default: w[k] = ((const uint16_t*)src)[k]; break;
            }
        }
        free(conv);
        c->phys = PQ_INT32;
        c->data = w;
        c->owned = w;
        return true;
    }
    default:
        free(conv);
        mth_message("Export", "dtype", "Cannot write column \"%s\" as %s.", c->name, sio_type_name(c->ft));
        return false;
    }
}

/* Schema element for a written column. */
static void write_schema_col(PqBuf* w, const WCol* c)
{
    tw_struct_elem(w);
    tw_i32(w, 1, c->phys);
    tw_i32(w, 3, c->optional ? PQ_OPTIONAL : PQ_REQUIRED);
    tw_str(w, 4, c->name);
    int conv = -1, bits = 0;
    bool sgn = true;
    switch (c->ft) {
    case SIO_STRING: conv = PQ_CT_UTF8; break;
    case SIO_I8: conv = PQ_CT_INT_8; bits = 8; break;
    case SIO_I16: conv = PQ_CT_INT_16; bits = 16; break;
    case SIO_U8: conv = PQ_CT_UINT_8; bits = 8; sgn = false; break;
    case SIO_U16: conv = PQ_CT_UINT_16; bits = 16; sgn = false; break;
    case SIO_U32: conv = PQ_CT_UINT_32; bits = 32; sgn = false; break;
    case SIO_U64: conv = PQ_CT_UINT_64; bits = 64; sgn = false; break;
    default: break;
    }
    if (conv >= 0) tw_i32(w, 6, conv);
    if (c->ft == SIO_STRING) {
        tw_struct(w, 10);
        tw_struct(w, PQ_LT_STRING);
        tw_end(w);
        tw_end(w);
    } else if (bits) {
        tw_struct(w, 10);
        tw_struct(w, PQ_LT_INTEGER);
        tw_byte(w, 1, (int8_t)bits);
        tw_bool(w, 2, sgn);
        tw_end(w);
        tw_end(w);
    }
    tw_end(w);
}

Expr* sio_parquet_export(const SioRequest* rq)
{
    ColSet cs;
    WCol* cols = NULL;
    int nc = 0;
    int64_t nrows = 0, nrg64 = 0;
    bool bad = false;
    FILE* fp = NULL;
    Expr* result = NULL;
    WTask* tasks = NULL;
    int64_t* rg_rows = NULL;
    int64_t** chunk_meta = NULL;    /* per task: dict_off, data_off, usize, csize, encodings, start */
    int64_t* cm_store = NULL;

    if (rq->elem && strcmp(rq->elem, "Data") != 0 && strcmp(rq->elem, "Columns") != 0) {
        mth_message("Export", "noelem", "The Export element \"%s\" is not supported for Parquet.", rq->elem);
        return sio_failed();
    }
    int codec = parse_codec(rq, &bad);
    if (bad) return sio_failed();
    int64_t level = -1;
    if (sio_opt(rq, "CompressionLevel") && !sio_opt_int(rq, "CompressionLevel", &level)) {
        mth_message("Export", "optx", "\"CompressionLevel\" must be an integer.");
        return sio_failed();
    }
    if (level > 22) level = 22;                 /* ZSTD's maximum; GZIP clamps to 9 itself */
    int64_t rgsize = 1048576;
    if (sio_opt(rq, "RowGroupSize") && (!sio_opt_int(rq, "RowGroupSize", &rgsize) || rgsize < 1)) {
        mth_message("Export", "optx", "\"RowGroupSize\" must be a positive integer.");
        return sio_failed();
    }

    if (!split_data(rq->data, &cs)) return sio_failed();
    nc = cs.n;
    if (nc == 0) {
        mth_message("Export", "pqdata", "There are no columns to write.");
        colset_free(&cs);
        return sio_failed();
    }
    cols = (WCol*)calloc((size_t)(nc > 0 ? nc : 1), sizeof(WCol));
    if (!cols) { colset_free(&cs); return sio_failed(); }
    for (int i = 0; i < nc; i++) {
        for (int j = 0; j < i; j++)
            if (strcmp(cs.names[i], cs.names[j]) == 0) {
                mth_message("Export", "pqname", "The column name \"%s\" appears twice.", cs.names[i]);
                goto fail;
            }
        cols[i].name = cs.names[i];
        if (!prepare_col(rq, &cols[i], cs.cols[i])) goto fail;
        if (i == 0) nrows = cols[i].v.count;
        else if (cols[i].v.count != nrows) {
            mth_message("Export", "pqlen", "The columns have different lengths (\"%s\" has %lld rows, \"%s\" has %lld).",
                        cols[0].name, (long long)nrows, cols[i].name, (long long)cols[i].v.count);
            goto fail;
        }
    }

    /* Options naming what is not there are refused, not ignored: a
     * "DataFormat" rule for a column that does not exist (a misspelt name
     * would silently write the default type), a "Metadata" value that is
     * not a string (the footer holds strings). */
    {
        const Expr* df = sio_opt(rq, "DataFormat");
        const Expr* md = sio_opt(rq, "Metadata");
        if (df && df->type == EXPR_FUNCTION)
            for (size_t i = 0; i < df->data.function.arg_count; i++) {
                const Expr* r = df->data.function.args[i];
                const char* k = pq_is_rule(r) ? key_name(r->data.function.args[0]) : NULL;
                int c;
                if (!k) {
                    mth_message("Export", "optx", "\"DataFormat\" should be a type name or a list of column -> type rules.");
                    goto fail;
                }
                for (c = 0; c < nc && strcmp(cols[c].name, k) != 0; c++) {}
                if (c == nc) {
                    mth_message("Export", "optx", "\"DataFormat\" names the column \"%s\", which is not among the columns written.", k);
                    goto fail;
                }
            }
        if (md) {
            bool okm = md->type == EXPR_FUNCTION;
            for (size_t i = 0; okm && i < md->data.function.arg_count; i++) {
                const Expr* r = md->data.function.args[i];
                okm = pq_is_rule(r) && key_name(r->data.function.args[0]) &&
                      r->data.function.args[1]->type == EXPR_STRING;
            }
            if (!okm) {
                mth_message("Export", "optx", "\"Metadata\" should be an Association or a list of rules of strings to strings.");
                goto fail;
            }
        }
    }

    /* Row groups: ceil(nrows / rgsize) without forming nrows + rgsize,
     * which overflows for a large "RowGroupSize" (2^63 - 1 wrapped to a
     * negative count and wrote a corrupt footer). */
    nrg64 = nrows / rgsize + (nrows % rgsize != 0);
    if (nrg64 > INT32_MAX || nrg64 * (int64_t)nc > INT32_MAX) {
        mth_message("Export", "optx", "\"RowGroupSize\" -> %lld makes %lld row groups of %d columns; use larger row groups.",
                    (long long)rgsize, (long long)nrg64, nc);
        goto fail;
    }

    fp = fopen(rq->write_path, "wb");
    if (!fp) {
        mth_message("Export", "noopen", "Cannot open %s.", rq->path);
        goto fail;
    }
    {
        int nrg = (int)nrg64;
        int64_t ntask = (int64_t)nrg * nc;
        PqBuf foot;
        int64_t fpos = 4;
        rg_rows = (int64_t*)calloc((nrg > 0 ? (size_t)nrg : 1), sizeof(int64_t));
        chunk_meta = (int64_t**)calloc((ntask > 0 ? (size_t)ntask : 1), sizeof(int64_t*));
        cm_store = (int64_t*)calloc((ntask > 0 ? (size_t)ntask : 1) * 6, sizeof(int64_t));
        if (!rg_rows || !chunk_meta || !cm_store) { mth_message("General", "nomem", "Out of memory."); goto fail_close; }
        for (int64_t k = 0; k < ntask; k++) chunk_meta[k] = cm_store + 6 * k;
        if (fwrite("PAR1", 1, 4, fp) != 4) goto ioerr;
        /* Encode in batches of tasks to bound the buffered output. */
        int64_t batch = 64;
        tasks = (WTask*)calloc((size_t)batch, sizeof(WTask));
        if (!tasks) { mth_message("General", "nomem", "Out of memory."); goto fail_close; }
        for (int64_t k0 = 0; k0 < ntask; k0 += batch) {
            int64_t k1 = k0 + batch < ntask ? k0 + batch : ntask;
            for (int64_t k = k0; k < k1; k++) {
                WTask* t = &tasks[k - k0];
                memset(t, 0, sizeof *t);
                int rg = (int)(k / nc), ci = (int)(k % nc);
                t->col = &cols[ci];
                t->r0 = (int64_t)rg * rgsize;
                t->nr = t->r0 + rgsize < nrows ? rgsize : nrows - t->r0;
                rg_rows[rg] = t->nr;
                t->codec = codec;
                t->level = (int)level;
            }
            sio_lib_enter();
            nd_parallel_for_grain((size_t)(k1 - k0), 1, wtask_run, tasks);
            sio_lib_leave();
            for (int64_t k = k0; k < k1; k++) {
                WTask* t = &tasks[k - k0];
                if (t->err) {
                    for (int64_t q = k0; q < k1; q++) wtask_free(&tasks[q - k0]);
                    mth_message("Export", "pqenc", "Encoding column \"%s\" failed (out of memory or a compression error).", t->col->name);
                    goto fail_close;
                }
                int64_t* m = chunk_meta[k];
                m[0] = t->dict_rel >= 0 ? fpos + t->dict_rel : -1;
                m[1] = fpos + t->data_rel;
                m[2] = t->usize;
                m[3] = t->csize;
                m[4] = (int64_t)t->enc_mask;
                m[5] = fpos;
                for (int i = 0; i < t->nseg; i++)
                    if (t->segs[i].n && fwrite(t->segs[i].p, 1, t->segs[i].n, fp) != t->segs[i].n) {
                        for (int64_t q = k0; q < k1; q++) wtask_free(&tasks[q - k0]);
                        goto ioerr;
                    }
                fpos += t->csize;
                wtask_free(t);
            }
            if (sio_should_stop()) goto fail_close;
        }

        /* Footer. */
        pq_buf_init(&foot);
        tw_i32(&foot, 1, 1);
        tw_list(&foot, 2, TC_STRUCT, nc + 1);
        tw_struct_elem(&foot);
        tw_str(&foot, 4, "schema");
        tw_i32(&foot, 5, nc);
        tw_end(&foot);
        for (int i = 0; i < nc; i++) write_schema_col(&foot, &cols[i]);
        tw_i64(&foot, 3, nrows);
        tw_list(&foot, 4, TC_STRUCT, nrg);
        for (int rg = 0; rg < nrg; rg++) {
            int64_t tot_u = 0, tot_c = 0;
            tw_struct_elem(&foot);
            tw_list(&foot, 1, TC_STRUCT, nc);
            for (int ci = 0; ci < nc; ci++) {
                const int64_t* m = chunk_meta[(int64_t)rg * nc + ci];
                const WCol* c = &cols[ci];
                tw_struct_elem(&foot);
                tw_i64(&foot, 2, m[5]);
                tw_struct(&foot, 3);
                tw_i32(&foot, 1, c->phys);
                int ne = 0;
                for (int e = 0; e < 32; e++) if ((uint32_t)m[4] & ((uint32_t)1 << e)) ne++;
                tw_list(&foot, 2, TC_I32, ne);
                for (int e = 0; e < 32; e++) if ((uint32_t)m[4] & ((uint32_t)1 << e)) tw_elem_i32(&foot, e);
                tw_list(&foot, 3, TC_BINARY, 1);
                tw_elem_str(&foot, c->name);
                tw_i32(&foot, 4, codec);
                tw_i64(&foot, 5, rg_rows[rg]);
                tw_i64(&foot, 6, m[2]);
                tw_i64(&foot, 7, m[3]);
                tw_i64(&foot, 9, m[1]);
                if (m[0] >= 0) tw_i64(&foot, 11, m[0]);
                tw_end(&foot);
                tw_end(&foot);
                tot_u += m[2];
                tot_c += m[3];
            }
            tw_i64(&foot, 2, tot_u);
            tw_i64(&foot, 3, rg_rows[rg]);
            tw_i64(&foot, 5, chunk_meta[(int64_t)rg * nc][5]);
            tw_i64(&foot, 6, tot_c);
            tw_end(&foot);
        }
        {
            const Expr* md = sio_opt(rq, "Metadata");
            int nkv = 0;
            if (md && md->type == EXPR_FUNCTION)
                for (size_t i = 0; i < md->data.function.arg_count; i++) {
                    const Expr* r = md->data.function.args[i];
                    if (pq_is_rule(r) && key_name(r->data.function.args[0]) &&
                        r->data.function.args[1]->type == EXPR_STRING) nkv++;
                }
            if (nkv > 0) {
                tw_list(&foot, 5, TC_STRUCT, nkv);
                for (size_t i = 0; i < md->data.function.arg_count; i++) {
                    const Expr* r = md->data.function.args[i];
                    if (!(pq_is_rule(r) && key_name(r->data.function.args[0]) &&
                          r->data.function.args[1]->type == EXPR_STRING)) continue;
                    tw_struct_elem(&foot);
                    tw_str(&foot, 1, key_name(r->data.function.args[0]));
                    tw_str(&foot, 2, r->data.function.args[1]->data.string);
                    tw_end(&foot);
                }
            }
        }
        tw_str(&foot, 6, "Mathilda");
        tw_end(&foot);
        if (foot.err || foot.n > 0xffffffffu) { pq_buf_free(&foot); mth_message("General", "nomem", "Out of memory."); goto fail_close; }
        uint8_t tail[8];
        uint32_t fl = (uint32_t)foot.n;
        tail[0] = (uint8_t)fl; tail[1] = (uint8_t)(fl >> 8); tail[2] = (uint8_t)(fl >> 16); tail[3] = (uint8_t)(fl >> 24);
        memcpy(tail + 4, "PAR1", 4);
        bool wok = fwrite(foot.b, 1, foot.n, fp) == foot.n && fwrite(tail, 1, 8, fp) == 8;
        pq_buf_free(&foot);
        if (!wok) goto ioerr;
    }
    if (fclose(fp) != 0) { fp = NULL; goto ioerr; }
    fp = NULL;
    result = expr_new_string(rq->path);
    goto done;

ioerr:
    mth_message("Export", "noopen", "Cannot write %s.", rq->path);
fail_close:
    if (fp) { fclose(fp); fp = NULL; }
    remove(rq->write_path);
fail:
    result = sio_failed();
done:
    free(chunk_meta);
    free(cm_store);
    free(rg_rows);
    free(tasks);
    if (cols) {
        for (int i = 0; i < nc; i++) {
            if (cols[i].have_view) sio_view_free(&cols[i].v);
            free(cols[i].owned);
        }
        free(cols);
    }
    colset_free(&cs);
    return result;
}
