/* sciio_xlsx.c -- Import of Office Open XML workbooks (.xlsx, .xlsm).
 *
 * A workbook is a ZIP archive of XML parts. The archive is opened by the
 * vendored miniz (sciio_zip.c); the parts needed are read here:
 *
 *   _rels/.rels                 which part is the workbook
 *   xl/workbook.xml             the sheets in order, and the date origin
 *   xl/_rels/workbook.xml.rels  the part of each sheet, strings, styles
 *   xl/sharedStrings.xml        the string table
 *   xl/styles.xml               which cell formats are dates
 *   xl/worksheets/sheetN.xml    the cells
 *
 * Values are the ones stored in the file: a formula cell gives the result the
 * spreadsheet last computed, and "Formulas" gives its text. Numbers are Reals
 * (the format has no integers); a number under a date format is a DateObject.
 * An empty cell is "", an error value Missing["NotAvailable"].
 */
#include "sciio_internal.h"
#include "sciio_numfmt.h"
#include "sciio_table.h"
#include "sciio_zip.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "checked_alloc.h"
#include "expr.h"
#include "message.h"
#include "sym_names.h"

const char* const sio_xlsx_elements[] = {
    "Data", "Dimensions", "Formulas", "SheetCount", "Sheets", NULL
};

#define XL_MAX_ROWS 1048576
#define XL_MAX_COLS 16384

/* ============================================================= XML scanner */

/* A pull scanner over one in-memory part: elements, attributes and character
 * data, which is all these parts use. Names are compared by local part, since
 * writers choose their own namespace prefixes. A document type declaration is
 * refused (the packaging rules forbid it), so there are no entities to expand
 * beyond the five predefined ones and character references. */
typedef enum { X_EOF, X_ERROR, X_START, X_END, X_TEXT } XEvent;

typedef struct {
    const char* p;
    const char* end;
    const char* name;           /* START / END: the local name */
    size_t nlen;
    const char* attrs;          /* START: between the name and the '>' */
    const char* attrs_end;
    const char* text;           /* TEXT: undecoded */
    size_t tlen;
    bool cdata;                 /* TEXT: nothing in it is markup */
    bool close_next;            /* <x/>: an END follows */
    int64_t depth;
} Xml;

static void xml_init(Xml* x, const char* s, int64_t n)
{
    memset(x, 0, sizeof *x);
    x->p = s;
    x->end = s + n;
}

static bool is_ws(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; }

/* The first occurrence of `pat` in [p, end), or NULL. */
static const char* find(const char* p, const char* end, const char* pat)
{
    size_t n = strlen(pat);
    while ((size_t)(end - p) >= n) {
        const char* q = (const char*)memchr(p, pat[0], (size_t)(end - p) - n + 1);
        if (!q) return NULL;
        if (memcmp(q, pat, n) == 0) return q;
        p = q + 1;
    }
    return NULL;
}

static void local_name(Xml* x, const char* a, const char* b)
{
    const char* c = (const char*)memchr(a, ':', (size_t)(b - a));
    x->name = c ? c + 1 : a;
    x->nlen = (size_t)(b - x->name);
}

static XEvent xml_next(Xml* x)
{
    if (x->close_next) { x->close_next = false; x->depth--; return X_END; }
    for (;;) {
        const char* p = x->p;
        const char* end = x->end;
        const char* q;
        if (p == end) return x->depth == 0 ? X_EOF : X_ERROR;
        if (*p != '<') {
            q = (const char*)memchr(p, '<', (size_t)(end - p));
            x->text = p;
            x->tlen = (size_t)((q ? q : end) - p);
            x->cdata = false;
            x->p = q ? q : end;
            return X_TEXT;
        }
        if (end - p < 3) return X_ERROR;
        if (p[1] == '?') {
            if (!(q = find(p + 2, end, "?>"))) return X_ERROR;
            x->p = q + 2;
            continue;
        }
        if (p[1] == '!') {
            if (end - p >= 4 && memcmp(p, "<!--", 4) == 0) {
                if (!(q = find(p + 4, end, "-->"))) return X_ERROR;
                x->p = q + 3;
                continue;
            }
            if (end - p >= 9 && memcmp(p, "<![CDATA[", 9) == 0) {
                if (!(q = find(p + 9, end, "]]>"))) return X_ERROR;
                x->text = p + 9;
                x->tlen = (size_t)(q - x->text);
                x->cdata = true;
                x->p = q + 3;
                return X_TEXT;
            }
            return X_ERROR;
        }
        if (p[1] == '/') {
            const char* e;
            if (!(q = (const char*)memchr(p, '>', (size_t)(end - p)))) return X_ERROR;
            for (e = q; e > p + 2 && is_ws(e[-1]); e--) {}
            local_name(x, p + 2, e);
            x->p = q + 1;
            return --x->depth < 0 ? X_ERROR : X_END;
        }
        /* a start tag: '>' inside a quoted attribute value does not end it */
        for (q = p + 1; q < end && !is_ws(*q) && *q != '>' && *q != '/'; q++) {}
        if (q == p + 1) return X_ERROR;
        local_name(x, p + 1, q);
        x->attrs = q;
        while (q < end && *q != '>') {
            if (*q == '"' || *q == '\'') {
                q = (const char*)memchr(q + 1, *q, (size_t)(end - q - 1));
                if (!q) return X_ERROR;
            }
            q++;
        }
        if (q >= end) return X_ERROR;
        x->p = q + 1;
        x->close_next = q[-1] == '/';
        x->attrs_end = x->close_next ? q - 1 : q;
        x->depth++;
        return X_START;
    }
}

static bool xml_is(const Xml* x, const char* name)
{
    return strlen(name) == x->nlen && memcmp(x->name, name, x->nlen) == 0;
}

/* The attribute whose local name is `name`, undecoded. Namespace declarations
 * (xmlns:r="...") are not attributes in this sense. */
static bool xml_attr(const Xml* x, const char* name, const char** val, size_t* vlen)
{
    const char* p = x->attrs;
    size_t n = strlen(name);
    while (p < x->attrs_end) {
        const char *a, *b, *c, *v;
        while (p < x->attrs_end && is_ws(*p)) p++;
        a = p;
        while (p < x->attrs_end && *p != '=' && !is_ws(*p)) p++;
        b = p;
        while (p < x->attrs_end && is_ws(*p)) p++;
        if (p >= x->attrs_end || *p != '=') return false;
        p++;
        while (p < x->attrs_end && is_ws(*p)) p++;
        if (p >= x->attrs_end || (*p != '"' && *p != '\'')) return false;
        v = p + 1;
        p = (const char*)memchr(v, *p, (size_t)(x->attrs_end - v));
        if (!p) return false;
        if (!(b - a >= 5 && memcmp(a, "xmlns", 5) == 0)) {
            c = (const char*)memchr(a, ':', (size_t)(b - a));
            if (c) a = c + 1;
            if ((size_t)(b - a) == n && memcmp(a, name, n) == 0) {
                *val = v;
                *vlen = (size_t)(p - v);
                return true;
            }
        }
        p++;
    }
    return false;
}

static bool xml_attr_is(const Xml* x, const char* name, const char* want)
{
    const char* v;
    size_t n;
    return xml_attr(x, name, &v, &n) && n == strlen(want) && memcmp(v, want, n) == 0;
}

/* A non-negative decimal attribute, or -1. */
static int64_t xml_attr_int(const Xml* x, const char* name)
{
    const char* v;
    size_t n;
    int64_t r;
    if (!xml_attr(x, name, &v, &n) || sio_parse_int64(v, v + n, &r) != v + n || r < 0) return -1;
    return r;
}

/* ============================================================ string buffer */

typedef struct { char* p; size_t n, cap; bool failed; } Sb;

static void sb_add(Sb* b, const char* s, size_t n)
{
    if (b->failed) return;
    if (b->n + n + 1 > b->cap) {
        size_t c = b->cap ? b->cap : 128;
        char* q;
        while (c < b->n + n + 1) c *= 2;
        q = (char*)realloc(b->p, c);
        if (!q) { b->failed = true; return; }
        b->p = q;
        b->cap = c;
    }
    if (n) memcpy(b->p + b->n, s, n);
    b->n += n;
    b->p[b->n] = '\0';
}

static void sb_cp(Sb* b, uint32_t cp)
{
    char u[4];
    if (cp == 0 || cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) cp = 0xFFFD;
    sb_add(b, u, (size_t)sio_put_utf8(cp, u));
}

/* Append character data: entities and character references resolved, line
 * ends normalised to one newline. */
static void sb_xml(Sb* b, const char* s, size_t n, bool cdata)
{
    static const struct { const char* name; size_t n; char c; } ents[] = {
        {"amp;", 4, '&'}, {"lt;", 3, '<'}, {"gt;", 3, '>'}, {"quot;", 5, '"'}, {"apos;", 5, '\''}
    };
    const char* end = s + n;
    while (s < end) {
        const char* q = s;
        while (q < end && *q != '\r' && (cdata || *q != '&')) q++;
        sb_add(b, s, (size_t)(q - s));
        if (q == end) return;
        s = q + 1;
        if (*q == '\r') {
            sb_add(b, "\n", 1);
            if (s < end && *s == '\n') s++;
            continue;
        }
        if (s < end && *s == '#') {
            const char* d = s + 1;
            uint32_t cp = 0;
            int base = 10, nd = 0;
            if (d < end && (*d == 'x' || *d == 'X')) { base = 16; d++; }
            for (; d < end && *d != ';'; d++, nd++) {
                int v = *d >= '0' && *d <= '9' ? *d - '0' : *d >= 'a' && *d <= 'f' ? *d - 'a' + 10
                        : *d >= 'A' && *d <= 'F' ? *d - 'A' + 10 : 99;
                if (v >= base) break;
                if (cp <= 0x10FFFF) cp = cp * (uint32_t)base + (uint32_t)v;
            }
            if (nd && d < end && *d == ';') { sb_cp(b, cp); s = d + 1; continue; }
        } else {
            size_t i;
            for (i = 0; i < sizeof ents / sizeof ents[0]; i++)
                if ((size_t)(end - s) >= ents[i].n && memcmp(s, ents[i].name, ents[i].n) == 0) break;
            if (i < sizeof ents / sizeof ents[0]) { sb_add(b, &ents[i].c, 1); s += ents[i].n; continue; }
        }
        sb_add(b, "&", 1);                          /* not a reference: as written */
    }
}

/* Cell text writes a character XML cannot hold as _xHHHH_ (a carriage return
 * is _x000D_, a literal "_x" is _x005F_x). Decoded in place. */
static void sb_unescape(Sb* b)
{
    char *r, *w, *end;
    if (!b->n || !strstr(b->p, "_x")) return;
    end = b->p + b->n;
    for (r = w = b->p; r < end;) {
        if (end - r >= 7 && r[0] == '_' && r[1] == 'x' && r[6] == '_') {
            uint32_t cp = 0;
            int i;
            for (i = 2; i < 6; i++) {
                char c = r[i];
                int v = c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'f' ? c - 'a' + 10
                        : c >= 'A' && c <= 'F' ? c - 'A' + 10 : -1;
                if (v < 0) break;
                cp = cp * 16 + (uint32_t)v;
            }
            if (i == 6 && cp != 0 && !(cp >= 0xD800 && cp <= 0xDFFF)) {
                w += sio_put_utf8(cp, w);           /* at most 3 bytes for 7 */
                r += 7;
                continue;
            }
        }
        *w++ = *r++;
    }
    *w = '\0';
    b->n = (size_t)(w - b->p);
}

static Expr* sb_string(const Sb* b) { return expr_new_string_n(b->n ? b->p : "", b->n); }

/* ================================================================ workbook */

typedef struct { char* name; char* part; } Sheet;

typedef struct {
    const SioRequest* rq;
    char* file;
    SioZip* zip;
    Sheet* sheets;
    int64_t nsheets;
    Expr** strings;              /* the shared string table */
    int64_t nstrings;
    bool* style_date;            /* cell format k shows a date or time */
    int64_t nstyles;
    bool date1904;
    bool nomem;                  /* give the memory exception, not $Failed */
} Book;

static void book_free(Book* b)
{
    int64_t i;
    for (i = 0; i < b->nsheets; i++) { free(b->sheets[i].name); free(b->sheets[i].part); }
    for (i = 0; i < b->nstrings; i++) expr_free(b->strings[i]);
    free(b->sheets);
    free(b->strings);
    free(b->style_date);
    sio_zip_close(b->zip);
    free(b->file);
}

static bool bad_book(void)
{
    mth_message("Import", "fmterr", "Cannot import data as %s format.", "XLSX");
    return false;
}

/* Make room for element n of an array of esz-byte elements, by doubling. */
static bool room(Book* b, void** arr, int64_t n, int64_t* cap, size_t esz)
{
    int64_t c = *cap ? *cap * 2 : 64;
    void* q;
    if (n < *cap) return true;
    q = realloc(*arr, (size_t)c * esz);
    if (!q) { b->nomem = true; return false; }
    *arr = q;
    *cap = c;
    return true;
}

/* Read a part as UTF-8. *absent is set, with no message, when the archive has
 * no such part. */
static char* read_part(Book* b, const char* name, int64_t* len, bool* absent)
{
    char* s;
    bool badenc;
    SioZipStatus st = sio_zip_read(b->zip, name, &s, len);
    *absent = st == SIO_ZIP_ABSENT;
    if (st == SIO_ZIP_NOMEM) b->nomem = true;
    if (st == SIO_ZIP_BAD) bad_book();
    if (st != SIO_ZIP_OK) return NULL;
    s = sio_decode_text(s, len, NULL, &b->nomem, &badenc);
    if (s && memchr(s, 0, (size_t)*len)) { free(s); bad_book(); return NULL; }
    return s;
}

/* The archive name of relationship target t[0..n), written in a part of
 * directory `dir` ("xl/" or ""): "/a/b" is absolute, "../a" goes up. */
static char* resolve_target(const char* dir, const char* t, size_t n)
{
    size_t dl = strlen(dir);
    char* r = (char*)malloc(dl + n + 2);
    if (!r) return NULL;
    if (n && t[0] == '/') { t++; n--; dl = 0; }
    memcpy(r, dir, dl);
    while (n) {
        const char* sl = (const char*)memchr(t, '/', n);
        size_t k = sl ? (size_t)(sl - t) + 1 : n;
        if (k == 3 && memcmp(t, "../", 3) == 0) {
            if (dl) dl--;
            while (dl && r[dl - 1] != '/') dl--;
        } else if (!(k == 2 && memcmp(t, "./", 2) == 0)) {
            memcpy(r + dl, t, k);
            dl += k;
        }
        t += k;
        n -= k;
    }
    r[dl] = '\0';
    return r;
}

typedef struct { char* id; char* type; char* target; } Rel;

static void rels_free(Rel* r, int64_t n)
{
    int64_t i;
    for (i = 0; i < n; i++) { free(r[i].id); free(r[i].type); free(r[i].target); }
    free(r);
}

static char* attr_text(const Xml* x, const char* name)
{
    const char* v;
    size_t n;
    Sb b;
    memset(&b, 0, sizeof b);
    if (!xml_attr(x, name, &v, &n)) return NULL;
    sb_add(&b, "", 0);
    sb_xml(&b, v, n, false);
    return b.p;
}

static bool read_rels(Book* b, const char* part, const char* dir, Rel** out, int64_t* nout)
{
    int64_t len, n = 0, cap = 0;
    bool absent;
    char* s = read_part(b, part, &len, &absent);
    Rel* r = NULL;
    Xml x;
    XEvent e;
    *out = NULL;
    *nout = 0;
    if (!s) return absent ? bad_book() : false;
    xml_init(&x, s, len);
    while ((e = xml_next(&x)) > X_ERROR) {
        char* t;
        if (e != X_START || !xml_is(&x, "Relationship") || xml_attr_is(&x, "TargetMode", "External")) continue;
        if (!room(b, (void**)&r, n, &cap, sizeof *r)) { rels_free(r, n); free(s); return false; }
        t = attr_text(&x, "Target");
        r[n].id = attr_text(&x, "Id");
        r[n].type = attr_text(&x, "Type");
        r[n].target = t ? resolve_target(dir, t, strlen(t)) : NULL;
        free(t);
        n++;
        if (!r[n - 1].id || !r[n - 1].type || !r[n - 1].target) { e = X_ERROR; break; }
    }
    free(s);
    if (e == X_ERROR) { rels_free(r, n); return bad_book(); }
    *out = r;
    *nout = n;
    return true;
}

/* The target of the first relationship whose type ends in `kind`. (The
 * transitional and the strict form of the format differ in the prefix.) */
static const char* rel_of_type(const Rel* r, int64_t n, const char* kind)
{
    int64_t i;
    size_t k = strlen(kind);
    for (i = 0; i < n; i++) {
        size_t m = strlen(r[i].type);
        if (m >= k && strcmp(r[i].type + m - k, kind) == 0) return r[i].target;
    }
    return NULL;
}

/* ----------------------------------------------------------- shared strings */

static bool read_strings(Book* b, const char* part)
{
    int64_t len, cap = 0;
    bool absent, in_t = false;
    int phonetic = 0;
    char* s = read_part(b, part, &len, &absent);
    Xml x;
    XEvent e;
    Sb t;
    if (!s) return absent ? bad_book() : false;
    memset(&t, 0, sizeof t);
    xml_init(&x, s, len);
    while ((e = xml_next(&x)) > X_ERROR) {
        if (e == X_TEXT) {
            if (in_t) sb_xml(&t, x.text, x.tlen, x.cdata);
        } else if (xml_is(&x, "si")) {
            if (e == X_START) { t.n = 0; continue; }
            if ((b->nstrings & 65535) == 65535 && sio_should_stop()) t.failed = true;
            if (t.failed || !room(b, (void**)&b->strings, b->nstrings, &cap, sizeof(Expr*))) {
                free(t.p);
                free(s);
                return false;
            }
            if (t.n) sb_unescape(&t);
            b->strings[b->nstrings++] = sb_string(&t);
        } else if (xml_is(&x, "rPh")) {             /* a reading aid, not the text */
            phonetic += e == X_START ? 1 : -1;
        } else if (xml_is(&x, "t")) {
            in_t = e == X_START && !phonetic;
        }
    }
    free(t.p);
    free(s);
    return e == X_ERROR ? bad_book() : true;
}

/* ------------------------------------------------------------------- styles */

/* Does a number format show a date or a time? Its first section has a d, m, y,
 * h or s outside quotes, escapes and brackets; [h], [mm], [ss] count as well. */
static bool format_is_date(const char* f)
{
    for (; *f && *f != ';'; f++) {
        if (*f == '"') {
            for (f++; *f && *f != '"'; f++) {}
            if (!*f) return false;
        } else if (*f == '\\' || *f == '_' || *f == '*') {
            if (!*++f) return false;
        } else if (*f == '[') {
            char c = f[1];
            const char* q = f + 1;
            while (*q == c) q++;
            if (*q == ']' && strchr("hHmMsS", c)) return true;
            for (; *f && *f != ']'; f++) {}
            if (!*f) return false;
        } else if (strchr("dDmMyYhHsS", *f)) {
            return true;
        } else if ((f[0] == 'G' || f[0] == 'g') && (strncmp(f + 1, "eneral", 6) == 0 || strncmp(f + 1, "ENERAL", 6) == 0)) {
            f += 6;
        }
    }
    return false;
}

/* The built-in formats that are dates (27-36 and 50-58 in East Asian locales). */
static bool builtin_is_date(int64_t id)
{
    return (id >= 14 && id <= 22) || (id >= 27 && id <= 36) || (id >= 45 && id <= 47) || (id >= 50 && id <= 58);
}

static bool read_styles(Book* b, const char* part)
{
    typedef struct { int64_t id; bool date; } Fmt;
    int64_t len, nf = 0, cf = 0, cs = 0, i;
    bool absent, in_xfs = false;
    char* s = read_part(b, part, &len, &absent);
    Fmt* f = NULL;
    Xml x;
    XEvent e;
    if (!s) return absent;                          /* no styles: no dates */
    xml_init(&x, s, len);
    while ((e = xml_next(&x)) > X_ERROR) {
        if (e == X_TEXT) continue;
        if (xml_is(&x, "cellXfs")) in_xfs = e == X_START;
        else if (e == X_START && xml_is(&x, "numFmt")) {
            char* code = attr_text(&x, "formatCode");
            if (!room(b, (void**)&f, nf, &cf, sizeof *f)) { free(code); break; }
            f[nf].id = xml_attr_int(&x, "numFmtId");
            f[nf++].date = code && format_is_date(code);
            free(code);
        } else if (e == X_START && in_xfs && xml_is(&x, "xf")) {
            int64_t id = xml_attr_int(&x, "numFmtId");
            bool d = builtin_is_date(id);
            for (i = 0; i < nf; i++) if (f[i].id == id) { d = f[i].date; break; }
            if (!room(b, (void**)&b->style_date, b->nstyles, &cs, sizeof(bool))) break;
            b->style_date[b->nstyles++] = d;
        }
    }
    free(f);
    free(s);
    if (b->nomem) return false;
    return e == X_ERROR ? bad_book() : true;
}

/* ----------------------------------------------------------------- workbook */

static bool read_workbook(Book* b)
{
    Rel* r = NULL;
    int64_t nr = 0, len, i, cap = 0;
    const char* t;
    char *wb = NULL, *dir = NULL, *relpart = NULL, *s = NULL;
    char* slash;
    bool absent, ok = false;
    Xml x;
    XEvent e;

    if (!read_rels(b, "_rels/.rels", "", &r, &nr)) return false;
    t = rel_of_type(r, nr, "/officeDocument");
    t = t ? t : "xl/workbook.xml";
    wb = (char*)malloc(strlen(t) + 1);
    dir = (char*)malloc(strlen(t) + 1);
    relpart = (char*)malloc(strlen(t) + 16);
    if (!wb || !dir || !relpart) { b->nomem = true; goto done; }
    strcpy(wb, t);
    strcpy(dir, t);
    slash = strrchr(dir, '/');
    if (slash) slash[1] = '\0'; else dir[0] = '\0';
    strcpy(relpart, dir);
    strcat(relpart, "_rels/");
    strcat(relpart, wb + strlen(dir));
    strcat(relpart, ".rels");
    rels_free(r, nr);
    r = NULL;
    nr = 0;
    if (!read_rels(b, relpart, dir, &r, &nr)) goto done;

    s = read_part(b, wb, &len, &absent);
    if (!s) { if (absent) bad_book(); goto done; }
    xml_init(&x, s, len);
    while ((e = xml_next(&x)) > X_ERROR) {
        if (e != X_START) continue;
        if (xml_is(&x, "workbookPr"))
            b->date1904 = xml_attr_is(&x, "date1904", "1") || xml_attr_is(&x, "date1904", "true");
        else if (xml_is(&x, "sheet")) {
            char *id, *name;
            if (!room(b, (void**)&b->sheets, b->nsheets, &cap, sizeof(Sheet))) goto done;
            id = attr_text(&x, "id");
            name = attr_text(&x, "name");
            for (i = 0; id && i < nr; i++) if (strcmp(r[i].id, id) == 0) break;
            free(id);
            if (!id || !name || i == nr) { free(name); bad_book(); goto done; }
            b->sheets[b->nsheets].name = name;
            b->sheets[b->nsheets].part = r[i].target;    /* moved; ids are unique */
            r[i].target = (char*)calloc(1, 1);
            b->nsheets++;
        }
    }
    if (e == X_ERROR) { bad_book(); goto done; }
    t = rel_of_type(r, nr, "/sharedStrings");
    if (t && !read_strings(b, t)) goto done;
    t = rel_of_type(r, nr, "/styles");
    if (t && !read_styles(b, t)) goto done;
    ok = true;
done:
    rels_free(r, nr);
    free(s);
    free(wb);
    free(dir);
    free(relpart);
    return ok;
}

/* =================================================================== sheets */

typedef struct { int32_t r, c; double d; Expr* e; } Cell;     /* e NULL: the number d */

typedef struct {
    Cell* cell;
    int64_t n, cap;
    int64_t rows, cols;
    int64_t numbers;             /* cells that are plain numbers */
} Grid;

static void grid_free(Grid* g)
{
    int64_t i;
    for (i = 0; i < g->n; i++) expr_free(g->cell[i].e);
    free(g->cell);
}

/* "BC23" -> row 22, column 54. */
static bool parse_ref(const char* p, size_t n, int64_t* r, int64_t* c)
{
    const char* end = p + n;
    int64_t row = 0, col = 0;
    for (; p < end && *p >= 'A' && *p <= 'Z' && col <= XL_MAX_COLS; p++) col = col * 26 + (*p - 'A' + 1);
    if (!col || col > XL_MAX_COLS || p == end) return false;
    for (; p < end && *p >= '0' && *p <= '9' && row <= XL_MAX_ROWS; p++) row = row * 10 + (*p - '0');
    if (p != end || row < 1 || row > XL_MAX_ROWS) return false;
    *r = row - 1;
    *c = col - 1;
    return true;
}

/* The date and time of a serial number: days from the origin, to the
 * millisecond. In the 1900 system day 60 is a 29 February that never was, so
 * the days before it sit one further from the origin (and it reads as 1 March). A value below one day is
 * a time of day. NULL for a serial outside the calendar the format defines. */
static Expr* serial_expr(double v, bool d1904)
{
    SioMoment m;
    double day = floor(v), ms = floor((v - day) * 86400000.0 + 0.5);
    int64_t z, t;
    if (!(v >= 0) || v >= 2958466.0) return NULL;
    if (ms >= 86400000.0) { ms = 0; day += 1; }
    memset(&m, 0, sizeof m);
    t = (int64_t)ms;
    m.hour = (int)(t / 3600000);
    m.minute = (int)(t / 60000 % 60);
    m.second = (double)(t % 60000) / 1000.0;
    m.fractional = true;                            /* "Instant", seconds a Real */
    if (day < 1 && !d1904) return sio_moment_expr(SIO_MOMENT_TIME, &m);
    z = (int64_t)day + (d1904 ? sio_days_from_civil(1904, 1, 1)
                              : sio_days_from_civil(1899, 12, 30) + (day <= 60));
    sio_civil_from_days(z, &m.year, &m.month, &m.day);
    return sio_moment_expr(SIO_MOMENT_DATETIME, &m);
}

/* ---------------------------------------------------------- shared formulas */

/* A formula filled over a range is stored once, with the cells that share it
 * naming its index. Each cell's own text is the stored one with the relative
 * references moved by the distance between the cells. */
typedef struct { char* text; int64_t r, c; } Shared;

static bool is_word(char c)
{
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '.' ||
           (unsigned char)c >= 0x80;
}

static void add_col(Sb* o, int64_t c)
{
    char t[8];
    int k = 8;
    for (c++; c > 0; c = (c - 1) / 26) t[--k] = (char)('A' + (c - 1) % 26);
    sb_add(o, t + k, (size_t)(8 - k));
}

static void shift_formula(Sb* o, const char* f, int64_t dr, int64_t dc)
{
    const char* p = f;
    char num[24];
    while (*p) {
        const char* q = p;
        if (*p == '"' || *p == '\'') {              /* text, or a quoted sheet name */
            for (q++; *q && *q != *p; q++) {}
            if (*q) q++;
        } else if (is_word(*p) || *p == '$') {
            const char *a = p, *d;
            bool ac = false, ar = false;
            int64_t col = 0, row = 0;
            int nl = 0, nd = 0;
            if (*a == '$') { ac = true; a++; }
            for (d = a; *d >= 'A' && *d <= 'Z' && nl < 4; d++, nl++) col = col * 26 + (*d - 'A' + 1);
            if (*d == '$') { ar = true; d++; }
            for (; *d >= '0' && *d <= '9' && nd < 8; d++, nd++) row = row * 10 + (*d - '0');
            if (nl >= 1 && nl <= 3 && nd >= 1 && row >= 1 && row <= XL_MAX_ROWS && col <= XL_MAX_COLS &&
                !is_word(*d) && *d != '(' && *d != '!' && *d != '$') {
                /* a reference moved past an edge wraps, as the format defines */
                if (!ac) col = (col - 1 + dc + XL_MAX_COLS) % XL_MAX_COLS + 1;
                if (!ar) row = (row - 1 + dr + XL_MAX_ROWS) % XL_MAX_ROWS + 1;
                if (ac) sb_add(o, "$", 1);
                add_col(o, col - 1);
                if (ar) sb_add(o, "$", 1);
                sb_add(o, num, (size_t)sio_format_int64(row, num));
                p = d;
                continue;
            }
            while (is_word(*q) || *q == '$') q++;
        } else q++;
        sb_add(o, p, (size_t)(q - p));
        p = q;
    }
}

/* -------------------------------------------------------------- cell values */

/* The value of a cell of type t[0..tn) whose <v> (or inline text) is `v`.
 * *num is set instead for a plain number. False: a broken file. */
static bool cell_value(Book* b, const char* t, size_t tn, int64_t style, Sb* v, Expr** e, double* num)
{
    const char* end;
    double d;
    *e = NULL;
#define T(w) (tn == sizeof(w) - 1 && memcmp(t, w, tn) == 0)
    if (T("inlineStr") || T("str")) { if (v->n) sb_unescape(v); *e = sb_string(v); return true; }
    if (v->n == 0) { *e = expr_new_string(""); return true; }
    if (T("s")) {
        int64_t k;
        if (sio_parse_int64(v->p, v->p + v->n, &k) != v->p + v->n || k < 0 || k >= b->nstrings) return false;
        *e = expr_copy(b->strings[k]);
        return true;
    }
    if (T("b")) { *e = expr_new_symbol(v->p[0] == '1' || v->p[0] == 't' ? SYM_True : SYM_False); return true; }
    if (T("e")) { *e = sio_missing_cell(b->rq); return true; }
    if (T("d")) {
        SioMoment m;
        SioMomentKind k = sio_moment_parse(v->p, v->n, &m);
        *e = k == SIO_MOMENT_NONE ? sb_string(v) : sio_moment_expr(k, &m);
        return true;
    }
#undef T
    end = sio_parse_double(v->p, v->p + v->n, &d);
    if (end != v->p + v->n || !isfinite(d)) return false;
    if (style >= 0 && style < b->nstyles && b->style_date[style]) {
        *e = serial_expr(d, b->date1904);
        if (*e) return true;
    }
    *num = d;
    return true;
}

/* Read the cells of one sheet part, or with `formulas` the formula texts. */
static bool read_sheet(Book* b, const char* part, bool formulas, Grid* g)
{
    int64_t len, row = -1, col = -1, style = -1, si = -1, nshared = 0, cshared = 0, i;
    const char* type = "";
    size_t tn = 0;
    bool absent, in_data = false, in_cell = false, in_v = false, in_f = false, in_is = false, in_t = false;
    int phonetic = 0;
    char* s = read_part(b, part, &len, &absent);
    Shared* shared = NULL;
    Sb v, f;
    Xml x;
    XEvent e;
    bool ok = false;

    memset(g, 0, sizeof *g);
    if (!s) return absent ? bad_book() : false;
    memset(&v, 0, sizeof v);
    memset(&f, 0, sizeof f);
    xml_init(&x, s, len);
    while ((e = xml_next(&x)) > X_ERROR) {
        if (e == X_TEXT) {
            if (in_v || (in_t && !phonetic)) sb_xml(&v, x.text, x.tlen, x.cdata);
            else if (in_f && formulas) sb_xml(&f, x.text, x.tlen, x.cdata);
            continue;
        }
        if (!in_data) {
            in_data = e == X_START && xml_is(&x, "sheetData");
            continue;
        }
        if (in_cell) {
            if (e == X_END && xml_is(&x, "c")) {
                Cell c;
                in_cell = in_v = in_f = in_is = in_t = false;
                c.r = (int32_t)row;
                c.c = (int32_t)col;
                c.d = 0;
                c.e = NULL;
                if (formulas) {
                    if (si >= 0) {
                        if (f.n) {
                            while (nshared <= si) {
                                if (!room(b, (void**)&shared, nshared, &cshared, sizeof *shared)) goto done;
                                shared[nshared++].text = NULL;
                            }
                            free(shared[si].text);
                            shared[si].text = (char*)malloc(f.n + 1);
                            if (!shared[si].text) { b->nomem = true; goto done; }
                            memcpy(shared[si].text, f.p, f.n + 1);
                            shared[si].r = row;
                            shared[si].c = col;
                        } else if (si < nshared && shared[si].text) {
                            shift_formula(&f, shared[si].text, row - shared[si].r, col - shared[si].c);
                        }
                    }
                    c.e = sb_string(&f);
                } else if (!cell_value(b, type, tn, style, &v, &c.e, &c.d)) {
                    bad_book();
                    goto done;
                }
                if (v.failed || f.failed) { expr_free(c.e); b->nomem = true; goto done; }
                if (!room(b, (void**)&g->cell, g->n, &g->cap, sizeof(Cell))) { expr_free(c.e); goto done; }
                g->cell[g->n++] = c;
                if (!c.e) g->numbers++;
                if (row >= g->rows) g->rows = row + 1;
                if (col >= g->cols) g->cols = col + 1;
                if ((g->n & 65535) == 0 && sio_should_stop()) goto done;
            } else if (xml_is(&x, "v")) in_v = e == X_START;
            else if (xml_is(&x, "f")) {
                in_f = e == X_START;
                if (in_f && xml_attr_is(&x, "t", "shared")) {
                    si = xml_attr_int(&x, "si");
                    if (si >= XL_MAX_ROWS) si = -1;    /* indices are small and dense */
                }
            } else if (xml_is(&x, "is")) in_is = e == X_START;
            else if (xml_is(&x, "rPh")) phonetic += e == X_START ? 1 : -1;
            else if (xml_is(&x, "t")) in_t = in_is && e == X_START;
            continue;
        }
        if (e == X_END) {
            if (xml_is(&x, "sheetData")) break;
            continue;
        }
        if (xml_is(&x, "row")) {
            int64_t r = xml_attr_int(&x, "r");
            row = r > 0 ? r - 1 : row + 1;
            col = -1;
            if (row >= XL_MAX_ROWS) { bad_book(); goto done; }
        } else if (xml_is(&x, "c")) {
            const char* a;
            size_t n;
            /* a cell without a reference follows the one before it */
            if (xml_attr(&x, "r", &a, &n) ? !parse_ref(a, n, &row, &col) : (row < 0 || ++col >= XL_MAX_COLS)) {
                bad_book();
                goto done;
            }
            style = xml_attr_int(&x, "s");
            if (!xml_attr(&x, "t", &type, &tn)) { type = ""; tn = 0; }
            si = -1;
            v.n = f.n = 0;
            phonetic = 0;
            in_cell = true;
        }
    }
    if (e == X_ERROR) { bad_book(); goto done; }
    ok = true;
done:
    for (i = 0; i < nshared; i++) free(shared[i].text);
    free(shared);
    free(v.p);
    free(f.p);
    free(s);
    if (!ok) { grid_free(g); memset(g, 0, sizeof *g); }
    return ok;
}

/* The sheet as a rectangle of cells from A1 to the last one stored, under row
 * and column specs. All numbers, no gaps and no specs: straight to a buffer. */
static Expr* grid_expr(Book* b, Grid* g, Expr* const* args, size_t nargs, bool formulas)
{
    const SioRequest* rq = b->rq;
    const Expr* empty = formulas ? NULL : sio_opt(rq, "EmptyField");
    int64_t i, k, dims[2], hr = 0, hc = 0, nr, nc, cells;
    bool set, pair;
    Expr **row, **flat, *blank, *out;

    sio_header_lines(rq, &set, &pair, &hr, &hc);
    if (hr > g->rows) hr = g->rows;
    if (hc > g->cols) hc = g->cols;
    nr = g->rows - hr;
    nc = g->cols - hc;
    dims[0] = g->rows;
    dims[1] = g->cols;
    cells = sio_count(2, dims);
    if (cells == 0 && nargs == 0) {                 /* an empty sheet: one row, no cells */
        out = sio_list(NULL, 0);
        return sio_list(&out, 1);
    }
    if (g->numbers == cells && g->n == cells && nargs == 0 && !hr && !hc) {
        double* buf = (double*)sio_buf_alloc(cells, sizeof(double), &b->nomem);
        bool each = true;
        if (!buf) return NULL;
        for (i = 0; i < cells && each; i++) {       /* in order means each cell once */
            each = g->cell[i].r * dims[1] + g->cell[i].c == i;
            buf[i] = g->cell[i].d;
        }
        if (each) return sio_wrap(buf, NDT_FLOAT64, 2, dims, rq->array_type);
        free(buf);
    }
    flat = (Expr**)sio_buf_alloc_lazy(cells, sizeof(Expr*), &b->nomem);
    if (!flat) return NULL;
    row = (Expr**)malloc((size_t)(nr ? nr : 1) * sizeof(Expr*));
    if (!row) { free(flat); b->nomem = true; return NULL; }
    /* Every gap is the same shared node, so a sparse sheet costs a pointer a
     * cell. A cell stored twice keeps its last value. */
    blank = empty ? expr_copy((Expr*)empty) : expr_new_string("");
    for (i = 0; i < cells; i++) flat[i] = NULL;
    for (i = 0; i < g->n; i++) {
        Cell* c = &g->cell[i];
        k = c->r * dims[1] + c->c;
        expr_free(flat[k]);
        flat[k] = c->e ? c->e : expr_new_real(c->d);
        c->e = NULL;
        if (empty && flat[k]->type == EXPR_STRING && !flat[k]->data.string[0]) { expr_free(flat[k]); flat[k] = NULL; }
    }
    for (i = 0; i < cells; i++) if (!flat[i]) flat[i] = expr_copy(blank);
    for (i = 0; i < hr * dims[1]; i++) expr_free(flat[i]);
    for (i = 0; i < nr; i++) {
        Expr** r = flat + (hr + i) * dims[1];
        for (k = 0; k < hc; k++) expr_free(r[k]);
        row[i] = sio_list(r + hc, (size_t)nc);
    }
    expr_free(blank);
    free(flat);
    out = sio_table_select(row, nr, nc, NULL, NULL, 0, args, nargs, rq);
    for (i = 0; i < nr; i++) expr_free(row[i]);
    free(row);
    return out;
}

static Expr* one_sheet(Book* b, int64_t k, Expr* const* args, size_t nargs, bool formulas)
{
    Grid g;
    Expr* out;
    if (!read_sheet(b, b->sheets[k].part, formulas, &g)) return NULL;
    out = grid_expr(b, &g, args, nargs, formulas);
    grid_free(&g);
    return out;
}

/* "Data", "Formulas", {"Data", sheet, rows, columns}: NULL after a message. */
static Expr* sheets_data(Book* b, bool formulas)
{
    const SioRequest* rq = b->rq;
    size_t na = rq->nelem_args;
    SioSlab slab;
    int64_t dims[1], od[SIO_MAX_RANK], n, i;
    int orank;
    char** names;
    Expr *spec = NULL, *out = NULL;
    Expr** items;

    if (na) {
        names = (char**)malloc((size_t)(b->nsheets + 1) * sizeof(char*));
        if (!names) { b->nomem = true; return NULL; }
        for (i = 0; i < b->nsheets; i++) names[i] = b->sheets[i].name;
        spec = sio_spec_by_name(rq->elem_args[0], names, b->nsheets);
        free(names);
        if (!spec) return NULL;
    }
    if (!sio_slab_parse(&spec, na ? 1 : 0, &slab)) {
        expr_free(spec);
        mth_message("Import", "partspec", "A sheet specification should be a name, an integer, a span, "
                    "All, or a list of these.");
        return NULL;
    }
    expr_free(spec);
    dims[0] = b->nsheets;
    if (!sio_slab_resolve(&slab, 1, dims, od, &orank)) { sio_slab_free(&slab); return NULL; }
    if (slab.sel[0].kind == SIO_SEL_INDEX) {
        out = one_sheet(b, slab.sel[0].start, rq->elem_args + 1, na - 1, formulas);
    } else {
        n = od[0];
        items = (Expr**)malloc((size_t)(n ? n : 1) * sizeof(Expr*));
        if (!items) { sio_slab_free(&slab); b->nomem = true; return NULL; }
        for (i = 0; i < n; i++) {
            int64_t k = slab.sel[0].kind == SIO_SEL_LIST ? slab.sel[0].list[i]
                                                         : slab.sel[0].start + i * slab.sel[0].stride;
            items[i] = one_sheet(b, k, na ? rq->elem_args + 1 : NULL, na ? na - 1 : 0, formulas);
            if (!items[i]) break;
        }
        if (i == n) out = sio_list(items, (size_t)n);
        else while (i > 0) expr_free(items[--i]);
        free(items);
    }
    sio_slab_free(&slab);
    return out;
}

Expr* sio_xlsx_import(const SioRequest* rq)
{
    const char* el = rq->elem ? rq->elem : "Data";
    bool data = strcmp(el, "Data") == 0 || (strcmp(el, "Sheets") == 0 && rq->nelem_args);
    bool formulas = strcmp(el, "Formulas") == 0, set, pair;
    int64_t len, i, hr, hc;
    Expr* out = NULL;
    Book b;

    if (!data && !formulas && (rq->nelem_args || (strcmp(el, "Sheets") != 0 && strcmp(el, "SheetCount") != 0 &&
                                                  strcmp(el, "Dimensions") != 0)))
        return sio_noelem(el, rq->fmt);
    if (!sio_header_lines(rq, &set, &pair, &hr, &hc)) return sio_failed();

    memset(&b, 0, sizeof b);
    b.rq = rq;
    b.file = sio_read_file(rq->path, &len, &b.nomem);
    if (!b.file) return b.nomem ? mth_nomem_exception() : sio_failed();
    sio_numfmt_init();
    b.zip = sio_zip_open(b.file, (size_t)len);
    if (!b.zip) {
        static const unsigned char ole[8] = { 0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1 };
        if (len >= 8 && memcmp(b.file, ole, 8) == 0)
            mth_message("Import", "xlsxenc", "The file %s is a password-protected workbook or one in the "
                        "older binary .xls format; neither is supported.", rq->path);
        else bad_book();
    } else if (read_workbook(&b)) {
        if (data || formulas) out = sheets_data(&b, formulas);
        else if (strcmp(el, "SheetCount") == 0) out = sio_int(b.nsheets);
        else {
            bool names = strcmp(el, "Sheets") == 0;
            Expr** k = (Expr**)malloc((size_t)(b.nsheets + 1) * sizeof(Expr*));
            Expr** v = (Expr**)malloc((size_t)(b.nsheets + 1) * sizeof(Expr*));
            if (!k || !v) b.nomem = true;
            for (i = 0; k && v && i < b.nsheets; i++) {
                if (!names) {
                    Grid g;
                    int64_t d[2];
                    if (!read_sheet(&b, b.sheets[i].part, false, &g)) break;
                    d[0] = g.rows;
                    d[1] = g.cols;
                    grid_free(&g);
                    v[i] = sio_dims_expr(2, d);
                }
                k[i] = expr_new_string(b.sheets[i].name);
            }
            if (k && v && i == b.nsheets) out = names ? sio_list(k, (size_t)i) : sio_assoc(k, v, (size_t)i);
            else while (k && v && i > 0) { expr_free(k[--i]); if (!names) expr_free(v[i]); }
            free(k);
            free(v);
        }
    }
    book_free(&b);
    if (!out) return b.nomem ? mth_nomem_exception() : sio_failed();
    return out;
}
