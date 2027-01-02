/* sciio_table.c -- shared by the CSV / TSV and XLSX readers; see
 * sciio_table.h. */
#include "sciio_table.h"

#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "message.h"
#include "ndarray.h"
#include "pack.h"
#include "sym_names.h"

/* =================================================================== text */

int sio_put_utf8(uint32_t cp, char* p)
{
    if (cp < 0x80) { p[0] = (char)cp; return 1; }
    if (cp < 0x800) {
        p[0] = (char)(0xC0 | (cp >> 6));
        p[1] = (char)(0x80 | (cp & 0x3F));
        return 2;
    }
    if (cp < 0x10000) {
        p[0] = (char)(0xE0 | (cp >> 12));
        p[1] = (char)(0x80 | ((cp >> 6) & 0x3F));
        p[2] = (char)(0x80 | (cp & 0x3F));
        return 3;
    }
    p[0] = (char)(0xF0 | (cp >> 18));
    p[1] = (char)(0x80 | ((cp >> 12) & 0x3F));
    p[2] = (char)(0x80 | ((cp >> 6) & 0x3F));
    p[3] = (char)(0x80 | (cp & 0x3F));
    return 4;
}

static bool valid_utf8(const unsigned char* s, int64_t n)
{
    int64_t i = 0;
    while (i < n) {
        unsigned c = s[i];
        int k, more;
        uint32_t cp;
        if (c < 0x80) { i++; continue; }
        if (c >= 0xC2 && c <= 0xDF) { more = 1; cp = c & 0x1F; }
        else if (c >= 0xE0 && c <= 0xEF) { more = 2; cp = c & 0x0F; }
        else if (c >= 0xF0 && c <= 0xF4) { more = 3; cp = c & 0x07; }
        else return false;
        if (more >= n - i) return false;
        for (k = 1; k <= more; k++) {
            if ((s[i + k] & 0xC0) != 0x80) return false;
            cp = (cp << 6) | (s[i + k] & 0x3Fu);
        }
        if ((more == 2 && (cp < 0x800 || (cp >= 0xD800 && cp <= 0xDFFF))) ||
            (more == 3 && (cp < 0x10000 || cp > 0x10FFFF)))
            return false;
        i += more + 1;
    }
    return true;
}

/* Windows-1252 0x80 .. 0x9F; the five unassigned bytes stay C1 controls. */
static const uint16_t k_cp1252[32] = {
    0x20AC, 0x0081, 0x201A, 0x0192, 0x201E, 0x2026, 0x2020, 0x2021,
    0x02C6, 0x2030, 0x0160, 0x2039, 0x0152, 0x008D, 0x017D, 0x008F,
    0x0090, 0x2018, 0x2019, 0x201C, 0x201D, 0x2022, 0x2013, 0x2014,
    0x02DC, 0x2122, 0x0161, 0x203A, 0x0153, 0x009D, 0x017E, 0x0178
};

typedef enum { ENC_AUTO, ENC_UTF8, ENC_LATIN1, ENC_CP1252, ENC_UTF16, ENC_UTF16LE, ENC_UTF16BE, ENC_BAD } Enc;

/* Encoding names are compared without regard to case, blanks, - and _. */
static Enc enc_from_name(const char* s)
{
    static const struct { const char* name; Enc e; } names[] = {
        {"automatic", ENC_AUTO}, {"utf8", ENC_UTF8}, {"ascii", ENC_UTF8}, {"printableascii", ENC_UTF8},
        {"iso88591", ENC_LATIN1}, {"isolatin1", ENC_LATIN1}, {"latin1", ENC_LATIN1},
        {"windowsansi", ENC_CP1252}, {"windows1252", ENC_CP1252}, {"cp1252", ENC_CP1252},
        {"utf16", ENC_UTF16}, {"unicode", ENC_UTF16}, {"utf16le", ENC_UTF16LE}, {"utf16be", ENC_UTF16BE}
    };
    char key[32];
    size_t i, n = 0;
    if (!s) return ENC_AUTO;
    for (; *s; s++) {
        char c = *s;
        if (c == '-' || c == '_' || c == ' ') continue;
        if (n + 1 >= sizeof key) return ENC_BAD;
        key[n++] = c >= 'A' && c <= 'Z' ? (char)(c - 'A' + 'a') : c;
    }
    key[n] = '\0';
    for (i = 0; i < sizeof names / sizeof names[0]; i++)
        if (strcmp(key, names[i].name) == 0) return names[i].e;
    return ENC_BAD;
}

char* sio_decode_text(char* buf, int64_t* len, const char* encname, bool* nomem, bool* badenc)
{
    Enc enc = enc_from_name(encname);
    const unsigned char* s = (const unsigned char*)buf;
    int64_t n = *len, i, w = 0, skip = 0;
    char* out;
    *nomem = false;
    *badenc = false;
    if (enc == ENC_BAD) { *badenc = true; free(buf); return NULL; }

    /* A byte-order mark names the encoding, unless a single-byte one was
     * asked for. */
    if (enc != ENC_LATIN1 && enc != ENC_CP1252) {
        if (n >= 3 && s[0] == 0xEF && s[1] == 0xBB && s[2] == 0xBF) { enc = ENC_UTF8; skip = 3; }
        else if (n >= 2 && s[0] == 0xFF && s[1] == 0xFE) { enc = ENC_UTF16LE; skip = 2; }
        else if (n >= 2 && s[0] == 0xFE && s[1] == 0xFF) { enc = ENC_UTF16BE; skip = 2; }
        else if (enc == ENC_UTF16) enc = ENC_UTF16LE;
    }
    if (enc == ENC_AUTO || enc == ENC_UTF8) {
        if (valid_utf8(s + skip, n - skip)) {
            if (skip) memmove(buf, buf + skip, (size_t)(n - skip));
            *len = n - skip;
            buf[*len] = '\0';
            return buf;
        }
        enc = ENC_LATIN1;
    }

    /* Two bytes of UTF-16 are at most 3 of UTF-8, one byte of a single-byte
     * encoding at most 3 (the euro sign): 3 n bounds both. */
    if (n > INT64_MAX / 4) { *nomem = true; free(buf); return NULL; }
    out = (char*)sio_buf_alloc_lazy(3 * n + 4, 1, nomem);
    if (!out) { free(buf); return NULL; }
    if (enc == ENC_UTF16LE || enc == ENC_UTF16BE) {
        int hi = enc == ENC_UTF16BE ? 0 : 1, lo = 1 - hi;
        for (i = skip; i + 1 < n; i += 2) {
            uint32_t u = ((uint32_t)s[i + hi] << 8) | s[i + lo];
            if (u >= 0xD800 && u <= 0xDBFF && i + 3 < n) {
                uint32_t v = ((uint32_t)s[i + 2 + hi] << 8) | s[i + 2 + lo];
                if (v >= 0xDC00 && v <= 0xDFFF) {
                    u = 0x10000 + ((u - 0xD800) << 10) + (v - 0xDC00);
                    i += 2;
                }
            }
            if (u >= 0xD800 && u <= 0xDFFF) u = 0xFFFD;      /* an unpaired surrogate */
            w += sio_put_utf8(u, out + w);
        }
    } else {
        for (i = 0; i < n; i++) {
            uint32_t c = s[i];
            if (enc == ENC_CP1252 && c >= 0x80 && c <= 0x9F) c = k_cp1252[c - 0x80];
            w += sio_put_utf8(c, out + w);
        }
    }
    free(buf);
    out[w] = '\0';
    *len = w;
    return out;
}

/* ======================================================== dates and times */

/* Days <-> civil date in the proleptic Gregorian calendar, by 400-year eras
 * that start on 1 March (so the leap day is the last day of a year). */
int64_t sio_days_from_civil(int y, int m, int d)
{
    int64_t yy = (int64_t)y - (m <= 2), era = (yy >= 0 ? yy : yy - 399) / 400;
    int64_t yoe = yy - era * 400;
    int64_t doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
    return era * 146097 + yoe * 365 + yoe / 4 - yoe / 100 + doy - 719468;
}

void sio_civil_from_days(int64_t z, int* y, int* m, int* d)
{
    int64_t era, doe, yoe, doy, mp;
    z += 719468;
    era = (z >= 0 ? z : z - 146096) / 146097;
    doe = z - era * 146097;
    yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    mp = (5 * doy + 2) / 153;
    *d = (int)(doy - (153 * mp + 2) / 5 + 1);
    *m = (int)(mp < 10 ? mp + 3 : mp - 9);
    *y = (int)(yoe + era * 400 + (*m <= 2));
}

/* k decimal digits at p, or -1. */
static int digits(const char* p, const char* end, int k)
{
    int v = 0;
    if (end - p < k) return -1;
    for (; k > 0; k--, p++) {
        if (*p < '0' || *p > '9') return -1;
        v = v * 10 + (*p - '0');
    }
    return v;
}

/* HH[:MM[:SS[.fff]]] at p; NULL when it is not a time of day. */
static const char* parse_clock(const char* p, const char* end, SioMoment* m, bool hour_alone)
{
    int s;
    m->hour = digits(p, end, 2);
    if (m->hour < 0 || m->hour > 23) return NULL;
    p += 2;
    m->minute = 0;
    m->second = 0;
    if (p == end || *p != ':') return hour_alone ? p : NULL;
    m->minute = digits(p + 1, end, 2);
    if (m->minute < 0 || m->minute > 59) return NULL;
    p += 3;
    if (p == end || *p != ':') return p;
    s = digits(p + 1, end, 2);
    if (s < 0 || s > 59) return NULL;
    p += 3;
    m->second = s;
    if (p < end && *p == '.') {
        double num = 0, den = 1;
        const char* q = ++p;
        for (; p < end && *p >= '0' && *p <= '9'; p++)
            if (p - q < 15) { num = num * 10 + (*p - '0'); den *= 10; }
        if (p == q) return NULL;
        m->second += num / den;
        m->fractional = true;
    }
    return p;
}

SioMomentKind sio_moment_parse(const char* p, size_t n, SioMoment* m)
{
    static const int mdays[] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    const char* end = p + n;
    int dim;
    memset(m, 0, sizeof *m);
    if (n < 5) return SIO_MOMENT_NONE;
    if (p[2] == ':') return parse_clock(p, end, m, false) == end && !m->fractional ? SIO_MOMENT_TIME : SIO_MOMENT_NONE;
    if (n < 10 || p[4] != '-' || p[7] != '-') return SIO_MOMENT_NONE;
    m->year = digits(p, end, 4);
    m->month = digits(p + 5, end, 2);
    m->day = digits(p + 8, end, 2);
    if (m->year < 0 || m->month < 1 || m->month > 12 || m->day < 1) return SIO_MOMENT_NONE;
    dim = mdays[m->month - 1];
    if (m->month == 2 && (m->year % 4 == 0 && (m->year % 100 != 0 || m->year % 400 == 0))) dim = 29;
    if (m->day > dim) return SIO_MOMENT_NONE;
    p += 10;
    if (p == end) return SIO_MOMENT_DATE;
    if (*p != ' ' && *p != 'T') return SIO_MOMENT_NONE;
    p = parse_clock(p + 1, end, m, true);
    if (!p) return SIO_MOMENT_NONE;
    if (p == end) return SIO_MOMENT_DATETIME;
    m->utc = true;
    if (*p == 'Z' && p + 1 == end) return SIO_MOMENT_DATETIME;
    if (*p == '+' || *p == '-') {
        int sign = *p == '-' ? -1 : 1, h = digits(p + 1, end, 2), mi = 0;
        int64_t t;
        if (h < 0 || h > 23) return SIO_MOMENT_NONE;
        p += 3;
        if (p < end) {
            if (*p == ':') p++;
            mi = digits(p, end, 2);
            if (mi < 0 || mi > 59) return SIO_MOMENT_NONE;
            p += 2;
        }
        if (p != end) return SIO_MOMENT_NONE;
        t = sio_days_from_civil(m->year, m->month, m->day) * 1440 + m->hour * 60 + m->minute
            - sign * (h * 60 + mi);
        dim = (int)(((t % 1440) + 1440) % 1440);
        sio_civil_from_days((t - dim) / 1440, &m->year, &m->month, &m->day);
        m->hour = dim / 60;
        m->minute = dim % 60;
        return SIO_MOMENT_DATETIME;
    }
    return SIO_MOMENT_NONE;
}

Expr* sio_moment_expr(SioMomentKind k, const SioMoment* m)
{
    Expr* f[6];
    Expr* a[4];
    size_t n = 0;
    Expr* sec = m->fractional ? expr_new_real(m->second) : expr_new_integer((int64_t)m->second);
    if (k == SIO_MOMENT_TIME) {
        f[0] = expr_new_integer(m->hour);
        f[1] = expr_new_integer(m->minute);
        f[2] = sec;
        a[0] = sio_list(f, 3);
        a[1] = expr_new_string(m->fractional ? "Instant" : "Second");
        a[2] = expr_new_symbol(SYM_None);
        return expr_new_function(expr_new_symbol(SYM_TimeObject), a, 3);
    }
    f[n++] = expr_new_integer(m->year);
    f[n++] = expr_new_integer(m->month);
    f[n++] = expr_new_integer(m->day);
    if (k == SIO_MOMENT_DATE) {
        expr_free(sec);
        a[0] = sio_list(f, n);
        a[1] = expr_new_string("Day");
        return expr_new_function(expr_new_symbol(SYM_DateObject), a, 2);
    }
    f[n++] = expr_new_integer(m->hour);
    f[n++] = expr_new_integer(m->minute);
    f[n++] = sec;
    a[0] = sio_list(f, n);
    a[1] = expr_new_string(m->fractional ? "Instant" : "Second");
    a[2] = expr_new_string("Gregorian");
    a[3] = m->utc ? expr_new_real(0.0) : expr_new_symbol(SYM_None);
    return expr_new_function(expr_new_symbol(SYM_DateObject), a, 4);
}

/* ================================================== missing and selection */

Expr* sio_missing_cell(const SioRequest* rq)
{
    Expr* a;
    if (rq->mv_mode == SIO_MV_VALUE) return expr_copy((Expr*)rq->mv_value);
    a = expr_new_string("NotAvailable");
    return expr_new_function(expr_new_symbol(SYM_Missing), &a, 1);
}

static bool is_list(const Expr* e)
{
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

Expr* sio_spec_by_name(const Expr* spec, char* const* labels, int64_t n)
{
    int64_t i;
    if (spec->type == EXPR_STRING) {
        for (i = 0; i < n; i++)
            if (strcmp(labels[i], spec->data.string) == 0) return expr_new_integer(i + 1);
        mth_message("Import", "noelem", "The Import element \"%s\" is not present in the file.",
                    spec->data.string);
        return NULL;
    }
    if (is_list(spec)) {
        size_t k, m = spec->data.function.arg_count;
        Expr** items = (Expr**)malloc((m ? m : 1) * sizeof(Expr*));
        Expr* out;
        if (!items) return NULL;
        for (k = 0; k < m; k++) {
            const Expr* a = spec->data.function.args[k];
            items[k] = a->type == EXPR_STRING ? sio_spec_by_name(a, labels, n) : expr_copy((Expr*)a);
            if (!items[k]) {
                while (k > 0) expr_free(items[--k]);
                free(items);
                return NULL;
            }
        }
        out = sio_list(items, m);
        free(items);
        return out;
    }
    return expr_copy((Expr*)spec);
}

static int64_t sel_at(const SioSel* s, int64_t i)
{
    return s->kind == SIO_SEL_LIST ? s->list[i] : s->start + i * s->stride;
}

static int64_t sel_count(const SioSel* s) { return s->kind == SIO_SEL_LIST ? s->n : s->count; }

/* The selected columns of one row: an element for a single column (missing
 * when the row is too short), else the List of those the row has. */
static Expr* pick_cols(const Expr* row, const SioSel* s, const SioRequest* rq)
{
    int64_t have = (int64_t)row->data.function.arg_count, i, n = sel_count(s), m = 0;
    Expr** items;
    Expr* out;
    if (s->kind == SIO_SEL_INDEX)
        return s->start < have ? expr_copy(row->data.function.args[s->start]) : sio_missing_cell(rq);
    if (s->kind == SIO_SEL_ALL) return expr_copy((Expr*)row);
    items = (Expr**)malloc((size_t)(n ? n : 1) * sizeof(Expr*));
    if (!items) return sio_failed();
    for (i = 0; i < n; i++) {
        int64_t j = sel_at(s, i);
        if (j < have) items[m++] = expr_copy(row->data.function.args[j]);
    }
    out = sio_list(items, (size_t)m);
    free(items);
    return out;
}

Expr* sio_table_select(Expr* const* rows, int64_t nrows, int64_t ncols, const Expr* header,
                       char* const* labels, int64_t nlabels,
                       Expr* const* args, size_t nargs, const SioRequest* rq)
{
    Expr* spec[2] = { NULL, NULL };
    SioSlab slab;
    int64_t dims[2], od[SIO_MAX_RANK], i, n, m = 0;
    int orank;
    Expr** items;
    Expr* out = NULL;
    size_t k;

    if (nargs > 2) {
        mth_message("Import", "hslab", "The part specification has %d axes, but the dataset has rank %d.",
                    (int)nargs, 2);
        return sio_failed();
    }
    for (k = 0; k < nargs; k++) {
        spec[k] = k == 1 ? sio_spec_by_name(args[k], labels, nlabels) : expr_copy(args[k]);
        if (!spec[k]) { expr_free(spec[0]); return sio_failed(); }
    }
    if (!sio_slab_parse(spec, nargs, &slab)) {
        mth_message("Import", "partspec", "A row or column specification should be an integer, a span, "
                    "All, a column name, or a list of these.");
        out = sio_failed();
    }
    for (k = 0; k < nargs; k++) expr_free(spec[k]);
    if (out) return out;
    dims[0] = nrows;
    dims[1] = ncols;
    if (!sio_slab_resolve(&slab, 2, dims, od, &orank)) { sio_slab_free(&slab); return sio_failed(); }

    if (slab.sel[0].kind == SIO_SEL_INDEX) {
        out = pick_cols(rows[slab.sel[0].start], &slab.sel[1], rq);
    } else {
        n = sel_count(&slab.sel[0]);
        items = (Expr**)malloc((size_t)(n + 1) * sizeof(Expr*));
        if (!items) { sio_slab_free(&slab); return sio_failed(); }
        if (header && slab.sel[1].kind != SIO_SEL_INDEX) items[m++] = pick_cols(header, &slab.sel[1], rq);
        for (i = 0; i < n; i++) items[m++] = pick_cols(rows[sel_at(&slab.sel[0], i)], &slab.sel[1], rq);
        out = sio_list(items, (size_t)m);
        free(items);
    }
    sio_slab_free(&slab);
    return rq->array_type == SIO_AT_LIST ? out : pack_offer(out);
}

bool sio_header_lines(const SioRequest* rq, bool* set, bool* is_pair, int64_t* rows, int64_t* cols)
{
    const Expr* v = sio_opt(rq, "HeaderLines");
    *set = *is_pair = false;
    *rows = *cols = 0;
    if (!v || (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic)) return true;
    *set = true;
    if (v->type == EXPR_INTEGER && v->data.integer >= 0) { *rows = v->data.integer; return true; }
    /* {r, c}: a literal list arrives packed or not */
    if (is_packed_list(v) && v->data.ndarray.rank == 1 && v->data.ndarray.dims[0] == 2 &&
        v->data.ndarray.dtype == NDT_INT64) {
        *rows = ((const int64_t*)v->data.ndarray.data)[0];
        *cols = ((const int64_t*)v->data.ndarray.data)[1];
        *is_pair = true;
    } else if (is_list(v) && v->data.function.arg_count == 2 &&
               v->data.function.args[0]->type == EXPR_INTEGER &&
               v->data.function.args[1]->type == EXPR_INTEGER) {
        *rows = v->data.function.args[0]->data.integer;
        *cols = v->data.function.args[1]->data.integer;
        *is_pair = true;
    }
    if (*is_pair && *rows >= 0 && *cols >= 0) return true;
    mth_message("Import", "optx", "Value of option \"HeaderLines\" should be Automatic, a non-negative "
                "integer, or a pair of them.");
    return false;
}
