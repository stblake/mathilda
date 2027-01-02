/* sciio_csv.c -- Import of comma- and tab-separated text.
 *
 * Two passes over one buffer. The scan splits the text into fields (RFC 4180
 * quoting, unquoted in place) and classifies each once; then every COLUMN gets
 * one type -- Integer64, Real64, Boolean, a date or time, else String -- and the
 * cells are built to it. So a column with a stray word in it is a column of
 * strings, never a mixture. The rules (what is a header, which words mean
 * "missing", ragged rows) are in docs/spec/builtins/file-io.md.
 *
 * A table of one numeric type without a header or a hole goes straight into an
 * array buffer and comes back packed.
 */
#include "sciio_internal.h"
#include "sciio_numfmt.h"
#include "sciio_table.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "checked_alloc.h"
#include "message.h"
#include "sym_names.h"

const char* const sio_csv_elements[] = {
    "ColumnCount", "ColumnLabels", "ColumnTypes", "Data", "Dimensions", "RawData", "RowCount", NULL
};

/* What a cell's text reads as, and what a column holds. */
typedef enum {
    CK_EMPTY = 0,   /* nothing between the separators                          */
    CK_BLANK,       /* only blanks: text in a String column, else missing      */
    CK_MISSING,     /* a word for "no value": NA, NULL, NaN, ...               */
    CK_INT, CK_REAL, CK_BOOL, CK_DATE, CK_DATETIME, CK_TIME,
    CK_STRING
} CellKind;

typedef struct { int64_t off; uint32_t len; uint8_t kind; uint8_t quoted; } Field;

typedef struct {
    char* buf;
    int64_t len;
    Field* f;           /* all fields, row after row */
    int64_t nf, capf;
    int64_t* row;       /* row i is f[row[i]] .. f[row[i + 1]] */
    int64_t nrows, caprow;
    int64_t ncols;      /* the longest row */
    uint8_t* type;      /* CellKind of each column */
    int64_t nheader;    /* leading rows that are not data (0 or 1, or as asked) */
    char** labels;      /* ncols names, made unique; NULL without a header row */
    bool raw;           /* "Numeric" -> False: every column is a String column */
} Csv;

static void csv_free(Csv* t)
{
    int64_t j;
    if (t->labels) for (j = 0; j < t->ncols; j++) free(t->labels[j]);
    free(t->labels);
    free(t->type);
    free(t->row);
    free(t->f);
    free(t->buf);
}

/* ========================================================== classification */

static void trim(const char** p, const char** end)
{
    while (*p < *end && (**p == ' ' || **p == '\t')) ++*p;
    while (*end > *p && ((*end)[-1] == ' ' || (*end)[-1] == '\t')) --*end;
}

static bool word_is(const char* p, size_t n, const char* w) { return strlen(w) == n && memcmp(p, w, n) == 0; }

static bool is_missing_word(const char* p, size_t n)
{
    static const char* const words[] = {
        "-", "?", "NA", "na", "N/A", "n/a", "#N/A", "#NA", "NULL", "Null", "null",
        "NaN", "nan", "NAN", "-NaN", "-nan", "inf", "Inf", "INF", "-inf", "-Inf", "-INF",
        "Infinity", "-Infinity", "Indeterminate", "Missing", "missing",
        "1.#IND", "-1.#IND", "1.#QNAN", "-1.#QNAN", NULL
    };
    int i;
    if (n > 13) return false;
    for (i = 0; words[i]; i++) if (word_is(p, n, words[i])) return true;
    return false;
}

static int hex_digit(char c)
{
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

/* A number: [+-]digits, 0x hex, or a decimal with a point and/or an e
 * exponent. An integer with a + sign or past the 64-bit range is a real. */
static CellKind number_kind(const char* p, const char* end, int64_t* iv)
{
    const char* q = p;
    bool sign = q < end && (*q == '+' || *q == '-');
    int nd = 0;
    if (sign) q++;
    if (!sign && end - q > 2 && q[0] == '0' && (q[1] == 'x' || q[1] == 'X')) {
        uint64_t v = 0;
        for (q += 2; q < end; q++) {
            int h = hex_digit(*q);
            if (h < 0 || v >> 59) return CK_STRING;
            v = v * 16 + (uint64_t)h;
        }
        *iv = (int64_t)v;
        return CK_INT;
    }
    while (q < end && *q >= '0' && *q <= '9') { q++; nd++; }
    if (q == end && nd) return *p != '+' && sio_parse_int64(p, end, iv) == end ? CK_INT : CK_REAL;
    if (q < end && *q == '.') {
        q++;
        while (q < end && *q >= '0' && *q <= '9') { q++; nd++; }
    }
    if (!nd) return CK_STRING;
    if (q < end && (*q == 'e' || *q == 'E')) {
        q++;
        if (q < end && (*q == '+' || *q == '-')) q++;
        if (q == end) return CK_STRING;
        while (q < end && *q >= '0' && *q <= '9') q++;
    }
    return q == end ? CK_REAL : CK_STRING;
}

static bool bool_value(const char* p, size_t n, bool* v)
{
    if (word_is(p, n, "True") || word_is(p, n, "true") || word_is(p, n, "TRUE")) { *v = true; return true; }
    if (word_is(p, n, "False") || word_is(p, n, "false") || word_is(p, n, "FALSE")) { *v = false; return true; }
    return false;
}

static CellKind classify(const char* p, size_t len)
{
    const char* end = p + len;
    int64_t iv;
    bool b;
    SioMoment m;
    if (len == 0) return CK_EMPTY;
    trim(&p, &end);
    if (p == end) return CK_BLANK;
    if ((*p >= '0' && *p <= '9') || *p == '-' || *p == '+' || *p == '.') {
        CellKind k = number_kind(p, end, &iv);
        if (k != CK_STRING) return k;
        switch (sio_moment_parse(p, (size_t)(end - p), &m)) {
        case SIO_MOMENT_DATE: return CK_DATE;
        case SIO_MOMENT_DATETIME: return CK_DATETIME;
        case SIO_MOMENT_TIME: return CK_TIME;
        default: break;
        }
    }
    if (is_missing_word(p, (size_t)(end - p))) return CK_MISSING;
    if (bool_value(p, (size_t)(end - p), &b)) return CK_BOOL;
    return CK_STRING;
}

/* The type of a column holding cells of both kinds. */
static CellKind join_kinds(CellKind a, CellKind b)
{
    if (b < CK_INT) return a;
    if (a < CK_INT || a == b) return b;
    if ((a == CK_INT && b == CK_REAL) || (a == CK_REAL && b == CK_INT)) return CK_REAL;
    if ((a == CK_DATE && b == CK_DATETIME) || (a == CK_DATETIME && b == CK_DATE)) return CK_DATETIME;
    return CK_STRING;
}

static const char* type_name(CellKind k)
{
    switch (k) {
    case CK_INT: return "Integer64";
    case CK_REAL: return "Real64";
    case CK_BOOL: return "Boolean";
    case CK_DATE: return "Date";
    case CK_DATETIME: return "DateTime";
    case CK_TIME: return "Time";
    default: return "String";
    }
}

/* ==================================================================== scan */

static bool grow(void** p, int64_t* cap, int64_t need, size_t esz, bool* nomem)
{
    int64_t c = *cap ? *cap : 256;
    void* q;
    if (need <= *cap) return true;
    while (c < need) c *= 2;
    q = realloc(*p, (size_t)c * esz);
    if (!q) {
        *nomem = true;
        mth_message("General", "nomem", "The current computation was aborted because there was "
                    "insufficient memory available to complete the computation.");
        return false;
    }
    *p = q;
    *cap = c;
    return true;
}

/* Split t->buf from `pos` on. A quoted field ends at a quote that a separator,
 * a line end or the end of the text follows; "" inside it is one quote, and any
 * other quote is a character of the field. A line with nothing on it is skipped.
 * False when out of memory or stopped (*stopped). */
static bool scan(Csv* t, int64_t pos, const bool* issep, int quote, bool* nomem, bool* stopped)
{
    char* b = t->buf;
    char* p = b + pos;
    char* end = b + t->len;
    int64_t since = 0;
    bool stop[256];
    int i;
    for (i = 0; i < 256; i++) stop[i] = issep[i];
    stop['\n'] = stop['\r'] = true;

    while (p < end) {
        int64_t first = t->nf;
        if (++since >= 65536) {
            since = 0;
            if (sio_should_stop()) { *stopped = true; return false; }
        }
        for (;;) {
            Field fd;
            int64_t n;
            fd.quoted = 0;
            if (quote >= 0 && p < end && (unsigned char)*p == quote) {
                char* w = ++p;
                char* start = w;
                fd.quoted = 1;
                for (;;) {
                    char* q = (char*)memchr(p, quote, (size_t)(end - p));
                    size_t run = (size_t)((q ? q : end) - p);
                    if (w != p) memmove(w, p, run);
                    w += run;
                    if (!q) { p = end; break; }
                    p = q + 1;
                    if (p == end || stop[(unsigned char)*p]) break;
                    if ((unsigned char)*p == quote) p++;
                    *w++ = (char)quote;
                }
                fd.off = start - b;
                n = w - start;
            } else {
                char* start = p;
                while (p < end && !stop[(unsigned char)*p]) p++;
                fd.off = start - b;
                n = p - start;
            }
            if (n > UINT32_MAX) {                  /* no cell is 4 GB long */
                mth_message("Import", "fmterr", "Cannot import data as %s format.", "CSV");
                *stopped = true;
                return false;
            }
            fd.len = (uint32_t)n;
            fd.kind = (uint8_t)classify(b + fd.off, (size_t)n);
            if (!grow((void**)&t->f, &t->capf, t->nf + 1, sizeof(Field), nomem)) return false;
            t->f[t->nf++] = fd;
            if (p == end || *p == '\n' || *p == '\r') break;
            p++;                                   /* the separator */
        }
        if (p < end) p += p[0] == '\r' && p + 1 < end && p[1] == '\n' ? 2 : 1;
        if (t->nf == first + 1 && t->f[first].kind <= CK_BLANK && !t->f[first].quoted) {
            t->nf = first;
            continue;
        }
        if (!grow((void**)&t->row, &t->caprow, t->nrows + 2, sizeof(int64_t), nomem)) return false;
        t->row[t->nrows++] = first;
        t->row[t->nrows] = t->nf;
        if (t->nf - first > t->ncols) t->ncols = t->nf - first;
    }
    return true;
}

/* ================================================================== header */

static void column_types(Csv* t, int64_t from)
{
    int64_t i, j;
    memset(t->type, CK_EMPTY, (size_t)t->ncols);
    for (i = from; i < t->nrows; i++) {
        const Field* f = t->f + t->row[i];
        int64_t n = t->row[i + 1] - t->row[i];
        for (j = 0; j < n; j++) t->type[j] = (uint8_t)join_kinds((CellKind)t->type[j], (CellKind)f[j].kind);
    }
}

/* Row 0 names the columns when it says something the column below cannot: some
 * column is typed (numbers, Booleans, dates) and starts with text of another
 * kind. A number on top is a value and never counts as a name by itself. */
static bool has_header(const Csv* t)
{
    const Field* f = t->f;
    int64_t n = t->row[1] - t->row[0], j;
    for (j = 0; j < n; j++) {
        CellKind top = (CellKind)f[j].kind, col = (CellKind)t->type[j];
        if (col >= CK_INT && col < CK_STRING && top >= CK_BOOL && join_kinds(col, top) == CK_STRING)
            return true;
    }
    return false;
}

/* Names already handed out: open addressing, with the last suffix tried. */
typedef struct { const char* s; int64_t next; } NameSlot;

static NameSlot* name_slot(NameSlot* h, uint64_t mask, const char* s)
{
    uint64_t x = UINT64_C(14695981039346656037);
    const char* p;
    for (p = s; *p; p++) x = (x ^ (unsigned char)*p) * UINT64_C(1099511628211);
    for (x &= mask; h[x].s && strcmp(h[x].s, s) != 0; x = (x + 1) & mask) {}
    return &h[x];
}

/* The column names from row 0: blanks trimmed, an absent one is "Column<k>",
 * a repeated one gets -1, -2, ... */
static bool make_labels(Csv* t)
{
    int64_t have = t->row[1] - t->row[0], j;
    uint64_t cap = 16;
    NameSlot* h;
    while (cap < (uint64_t)t->ncols * 2) cap *= 2;
    h = (NameSlot*)calloc((size_t)cap, sizeof *h);
    t->labels = (char**)calloc((size_t)t->ncols, sizeof(char*));
    if (!h || !t->labels) { free(h); return false; }
    for (j = 0; j < t->ncols; j++) {
        const char* p = "";
        const char* e = p;
        size_t n;
        char* s;
        NameSlot* sl;
        if (j < have) { p = t->buf + t->f[j].off; e = p + t->f[j].len; trim(&p, &e); }
        n = (size_t)(e - p);
        s = (char*)malloc(n + 48);
        if (!s) { free(h); return false; }
        if (n) { memcpy(s, p, n); s[n] = '\0'; }
        else n = (size_t)snprintf(s, 48, "Column%lld", (long long)(j + 1));
        t->labels[j] = s;
        sl = name_slot(h, cap - 1, s);
        if (sl->s) {
            NameSlot* s2;
            do {
                snprintf(s + n, 24, "-%lld", (long long)++sl->next);
                s2 = name_slot(h, cap - 1, s);
            } while (s2->s);
            sl = s2;
        }
        sl->s = s;
    }
    free(h);
    return true;
}

/* =================================================================== cells */

typedef struct { const SioRequest* rq; const Expr* empty; Expr* missing; } CellCtx;

static Expr* text_cell(const Csv* t, const Field* f) { return expr_new_string_n(t->buf + f->off, f->len); }

/* The value of a REAL or INT cell as a double. */
static double cell_double(const Csv* t, const Field* f)
{
    const char* p = t->buf + f->off;
    const char* e = p + f->len;
    double d = 0;
    int64_t iv;
    trim(&p, &e);
    if (f->kind == CK_INT && number_kind(p, e, &iv) == CK_INT) return (double)iv;
    sio_parse_double(p, e, &d);
    return d;
}

static int64_t cell_int(const Csv* t, const Field* f)
{
    const char* p = t->buf + f->off;
    const char* e = p + f->len;
    int64_t iv = 0;
    trim(&p, &e);
    number_kind(p, e, &iv);
    return iv;
}

static Expr* cell_expr(const Csv* t, const Field* f, CellKind type, const CellCtx* c)
{
    CellKind k = (CellKind)f->kind;
    const char* p = t->buf + f->off;
    const char* e = p + f->len;
    if (k == CK_EMPTY) return expr_copy(c->empty ? (Expr*)c->empty : c->missing);
    if (k == CK_MISSING || (k == CK_BLANK && type >= CK_INT && type < CK_STRING))
        return c->rq->mv_mode == SIO_MV_NONE ? text_cell(t, f) : expr_copy(c->missing);
    if (type == CK_STRING || k == CK_BLANK) return text_cell(t, f);
    trim(&p, &e);
    switch (type) {
    case CK_INT: return expr_new_integer(cell_int(t, f));
    case CK_REAL: {
        double d = cell_double(t, f);
        return isfinite(d) ? expr_new_real(d) : expr_copy(c->missing);
    }
    case CK_BOOL: {
        bool v = false;
        bool_value(p, (size_t)(e - p), &v);
        return expr_new_symbol(v ? SYM_True : SYM_False);
    }
    default: {
        SioMoment m;
        SioMomentKind mk = sio_moment_parse(p, (size_t)(e - p), &m);
        if (type == CK_DATETIME) mk = SIO_MOMENT_DATETIME;    /* a date among times: midnight */
        return sio_moment_expr(mk, &m);
    }
    }
}

/* The whole table as one numeric buffer, or NULL when it is not one. */
static Expr* numeric_table(const Csv* t, const SioRequest* rq, bool* nomem)
{
    int64_t n = t->nrows - t->nheader, cnt = n * t->ncols, i, dims[2];
    CellKind ty;
    void* buf;
    const Field* f;
    if (t->labels || n < 1 || t->ncols < 1) return NULL;
    ty = (CellKind)t->type[0];
    if (ty != CK_INT && ty != CK_REAL) return NULL;
    for (i = 1; i < t->ncols; i++) if (t->type[i] != ty) return NULL;
    f = t->f + t->row[t->nheader];
    if (t->nf - t->row[t->nheader] != cnt) return NULL;           /* ragged */
    for (i = 0; i < cnt; i++) if (f[i].kind != CK_INT && f[i].kind != CK_REAL) return NULL;
    buf = sio_buf_alloc(cnt, 8, nomem);
    if (!buf) return NULL;
    if (ty == CK_INT) for (i = 0; i < cnt; i++) ((int64_t*)buf)[i] = cell_int(t, f + i);
    else for (i = 0; i < cnt; i++) {
        double d = cell_double(t, f + i);
        if (!isfinite(d)) { free(buf); return NULL; }
        ((double*)buf)[i] = d;
    }
    dims[0] = n;
    dims[1] = t->ncols;
    return sio_wrap(buf, ty == CK_INT ? NDT_INT64 : NDT_FLOAT64, 2, dims, rq->array_type);
}

static Expr* header_expr(const Csv* t, int64_t n)
{
    Expr** items = (Expr**)malloc((size_t)(n ? n : 1) * sizeof(Expr*));
    Expr* out;
    int64_t j;
    if (!items) return sio_failed();
    for (j = 0; j < n; j++) items[j] = expr_new_string(t->labels[j]);
    out = sio_list(items, (size_t)n);
    free(items);
    return out;
}

/* "Data" (raw: "RawData") under the element's row and column specs. */
static Expr* csv_data(const Csv* t, const SioRequest* rq, bool raw)
{
    CellCtx c;
    int64_t n = t->nrows - t->nheader, i, j, done = 0;
    int64_t skipcols = 0, hr;
    bool set, pair, fill = false, show, stopped = false, nomem = false;
    Expr** rows;
    Expr** cells;
    Expr* header = NULL;
    Expr* out;

    sio_header_lines(rq, &set, &pair, &hr, &skipcols);
    if (skipcols > t->ncols) skipcols = t->ncols;
    sio_opt_bool(rq, "FillRows", &fill);
    if (!raw && rq->nelem_args == 0 && skipcols == 0) {
        out = numeric_table(t, rq, &nomem);
        if (out) return out;
        if (nomem) return sio_failed();
    }

    c.rq = rq;
    c.empty = sio_opt(rq, "EmptyField");
    c.missing = sio_missing_cell(rq);
    rows = (Expr**)malloc((size_t)(n + 1) * sizeof(Expr*));
    cells = (Expr**)malloc((size_t)(t->ncols + 1) * sizeof(Expr*));
    if (!rows || !cells) { free(rows); free(cells); expr_free(c.missing); return sio_failed(); }
    for (i = 0; i < n; i++) {
        const Field* f = t->f + t->row[t->nheader + i];
        int64_t have = t->row[t->nheader + i + 1] - t->row[t->nheader + i], m = 0;
        if ((i & 4095) == 4095 && sio_should_stop()) { stopped = true; break; }
        for (j = skipcols; j < have; j++)
            cells[m++] = raw ? text_cell(t, f + j) : cell_expr(t, f + j, (CellKind)t->type[j], &c);
        if (fill) for (j = have > skipcols ? have : skipcols; j < t->ncols; j++) cells[m++] = expr_copy(c.missing);
        rows[done++] = sio_list(cells, (size_t)m);
    }
    free(cells);
    /* The names are shown above the data unless the caller asked for lines or
     * columns of heading to be taken off. */
    show = t->labels && !pair && t->nheader == 1;
    if (show) header = header_expr(t, fill ? t->ncols : t->row[1] - t->row[0]);
    if (stopped) out = sio_failed();
    else out = sio_table_select(rows, n, t->ncols - skipcols, header, t->labels ? t->labels + skipcols : NULL,
                                t->labels ? t->ncols - skipcols : 0, rq->elem_args, rq->nelem_args, rq);
    for (i = 0; i < done; i++) expr_free(rows[i]);
    free(rows);
    expr_free(header);
    expr_free(c.missing);
    return out;
}

/* ================================================================== import */

/* A set of one-byte characters given as a String or a List of Strings. */
static bool char_set(const Expr* v, bool* set)
{
    size_t i, n;
    if (v->type == EXPR_STRING) {
        if (strlen(v->data.string) != 1) return false;
        set[(unsigned char)v->data.string[0]] = true;
        return true;
    }
    if (v->type != EXPR_FUNCTION || v->data.function.head->type != EXPR_SYMBOL ||
        v->data.function.head->data.symbol.name != SYM_List || v->data.function.arg_count == 0)
        return false;
    n = v->data.function.arg_count;
    for (i = 0; i < n; i++)
        if (v->data.function.args[i]->type != EXPR_STRING || !char_set(v->data.function.args[i], set)) return false;
    return true;
}

static bool is_sym(const Expr* v, const char* sym) { return v->type == EXPR_SYMBOL && v->data.symbol.name == sym; }

static Expr* bad_option(const char* name, const char* should)
{
    mth_message("Import", "optx", "Value of option \"%s\" should be %s.", name, should);
    return sio_failed();
}

Expr* sio_csv_import(const SioRequest* rq)
{
    static const char* const plain[] = { "ColumnCount", "ColumnLabels", "ColumnTypes", "Dimensions", "RowCount" };
    const char* el = rq->elem ? rq->elem : "Data";
    bool issep[256];
    bool nomem = false, badenc = false, stopped = false, set, pair, numeric = true, known;
    int quote = '"';
    int64_t skip = 0, hrows, hcols, pos = 0, i;
    const char* enc = NULL;
    const Expr* v;
    Expr* out;
    Csv t;

    known = strcmp(el, "Data") == 0 || strcmp(el, "RawData") == 0;
    for (i = 0; !known && i < (int64_t)(sizeof plain / sizeof plain[0]); i++)
        if (strcmp(el, plain[i]) == 0) {
            if (rq->nelem_args) return sio_noelem(el, rq->fmt);
            known = true;
        }
    if (!known) return sio_noelem(el, rq->fmt);

    memset(issep, 0, sizeof issep);
    v = sio_opt(rq, "FieldSeparators");
    if (v && !is_sym(v, SYM_Automatic)) {
        if (!char_set(v, issep)) return bad_option("FieldSeparators", "a character or a list of characters");
    } else issep[rq->fmt == SIO_FMT_TSV ? '\t' : ','] = true;
    v = sio_opt(rq, "TextDelimiters");
    if (v && !is_sym(v, SYM_Automatic)) {
        if (is_sym(v, SYM_None) || (v->type == EXPR_STRING && !v->data.string[0])) quote = -1;
        else if (v->type == EXPR_STRING && strlen(v->data.string) == 1) quote = (unsigned char)v->data.string[0];
        else return bad_option("TextDelimiters", "a character or None");
    }
    if (sio_opt(rq, "SkipLines") && (!sio_opt_int(rq, "SkipLines", &skip) || skip < 0))
        return bad_option("SkipLines", "a non-negative integer");
    v = sio_opt(rq, "Numeric");
    if (v && !is_sym(v, SYM_Automatic) && !sio_opt_bool(rq, "Numeric", &numeric))
        return bad_option("Numeric", "True or False");
    if (!sio_header_lines(rq, &set, &pair, &hrows, &hcols)) return sio_failed();
    if (sio_opt(rq, "CharacterEncoding") && !sio_opt_string(rq, "CharacterEncoding", &enc))
        return bad_option("CharacterEncoding", "the name of a character encoding");

    memset(&t, 0, sizeof t);
    t.raw = !numeric;
    t.buf = sio_read_file(rq->path, &t.len, &nomem);
    if (!t.buf) return nomem ? mth_nomem_exception() : sio_failed();
    t.buf = sio_decode_text(t.buf, &t.len, enc, &nomem, &badenc);
    if (!t.buf) return nomem ? mth_nomem_exception()
                             : bad_option("CharacterEncoding", "the name of a character encoding");
    if (memchr(t.buf, 0, (size_t)t.len)) {          /* binary data, not text */
        mth_message("Import", "fmterr", "Cannot import data as %s format.", sio_format_name(rq->fmt));
        csv_free(&t);
        return sio_failed();
    }
    for (; skip > 0 && pos < t.len; skip--) {
        while (pos < t.len && t.buf[pos] != '\n' && t.buf[pos] != '\r') pos++;
        if (pos < t.len) pos += t.buf[pos] == '\r' && pos + 1 < t.len && t.buf[pos + 1] == '\n' ? 2 : 1;
    }
    sio_numfmt_init();
    if (!scan(&t, pos, issep, quote, &nomem, &stopped)) {
        csv_free(&t);
        return nomem ? mth_nomem_exception() : sio_failed();
    }
    t.type = (uint8_t*)calloc((size_t)t.ncols + 1, 1);
    if (!t.type) { csv_free(&t); return mth_nomem_exception(); }
    if (set) {
        t.nheader = hrows < t.nrows ? hrows : t.nrows;
        column_types(&t, t.nheader);
    } else if (t.nrows > 1) {
        column_types(&t, 1);
        if (has_header(&t)) t.nheader = 1;
        else column_types(&t, 0);
    } else column_types(&t, 0);
    if (t.raw) memset(t.type, CK_STRING, (size_t)t.ncols);
    if (t.nheader > 0 && !make_labels(&t)) { csv_free(&t); return mth_nomem_exception(); }

    if (strcmp(el, "Data") == 0 && t.len == 0 && rq->nelem_args == 0) {
        Expr* row = sio_list(NULL, 0);              /* an empty file: one row, no cells */
        out = sio_list(&row, 1);
    } else if (strcmp(el, "Data") == 0) out = csv_data(&t, rq, false);
    else if (strcmp(el, "RawData") == 0) out = csv_data(&t, rq, true);
    else if (strcmp(el, "ColumnCount") == 0) out = sio_int(t.ncols);
    else if (strcmp(el, "RowCount") == 0) out = sio_int(t.nrows - t.nheader);
    else if (strcmp(el, "Dimensions") == 0) {
        int64_t d[2];
        d[0] = t.nrows - t.nheader;
        d[1] = t.ncols;
        out = sio_dims_expr(2, d);
    } else if (strcmp(el, "ColumnLabels") == 0) {
        out = t.labels ? header_expr(&t, t.ncols) : expr_new_symbol(SYM_None);
    } else {                                                        /* "ColumnTypes" */
        Expr** ty = (Expr**)malloc((size_t)(t.ncols + 1) * sizeof(Expr*));
        Expr** ks = t.labels ? (Expr**)malloc((size_t)(t.ncols + 1) * sizeof(Expr*)) : NULL;
        if (!ty || (t.labels && !ks)) { free(ty); free(ks); csv_free(&t); return mth_nomem_exception(); }
        for (i = 0; i < t.ncols; i++) {
            ty[i] = expr_new_string(type_name((CellKind)t.type[i]));
            if (ks) ks[i] = expr_new_string(t.labels[i]);
        }
        out = ks ? sio_assoc(ks, ty, (size_t)t.ncols) : sio_list(ty, (size_t)t.ncols);
        free(ty);
        free(ks);
    }
    csv_free(&t);
    return out;
}
