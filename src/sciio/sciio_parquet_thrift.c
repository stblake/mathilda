/* sciio_parquet_thrift.c -- the Thrift compact protocol as Parquet uses it.
 *
 * READING. A Parquet footer is a FileMetaData struct and each page starts with
 * a PageHeader struct, both in the compact protocol: a field header byte
 * (delta-coded field id in the high nibble, type in the low), zigzag varints
 * for integers, length-prefixed binary, list headers with an inline or varint
 * size. The reader keeps only the fields Mathilda needs and skips everything
 * else -- including fields added by later revisions of the format -- with a
 * bounded, depth-limited skip, so an unknown field is never an error and a
 * hostile file cannot drive the recursion or a length past the buffer.
 *
 * Every read is checked against the end of the buffer; the first overrun sets
 * an error flag that makes every later read return zero, and the parse fails
 * as a whole. A count read from the file is bounded by the bytes remaining
 * (each element of a list costs at least one byte) before anything is sized
 * by it.
 *
 * WRITING. A growable byte buffer with the same field-id delta coding.
 */
#include "sciio/sciio_parquet_internal.h"

#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------- reading */

typedef struct {
    const uint8_t* p;
    const uint8_t* end;
    int  err;
    int  depth;
} TR;

#define TR_MAX_DEPTH 48

static uint64_t tr_varint(TR* t)
{
    uint64_t v = 0;
    int shift = 0;
    while (!t->err) {
        if (t->p >= t->end || shift > 63) { t->err = 1; return 0; }
        uint8_t c = *t->p++;
        v |= (uint64_t)(c & 0x7f) << shift;
        if (!(c & 0x80)) return v;
        shift += 7;
    }
    return 0;
}

static int64_t tr_zz(TR* t)
{
    uint64_t u = tr_varint(t);
    return (int64_t)(u >> 1) ^ -(int64_t)(u & 1);
}

static uint8_t tr_byte(TR* t)
{
    if (t->err || t->p >= t->end) { t->err = 1; return 0; }
    return *t->p++;
}

/* Binary: a borrowed pointer and length. */
static const uint8_t* tr_bin(TR* t, size_t* len)
{
    uint64_t n = tr_varint(t);
    if (t->err) return NULL;
    if (n > (uint64_t)(t->end - t->p)) { t->err = 1; return NULL; }
    const uint8_t* s = t->p;
    t->p += n;
    *len = (size_t)n;
    return s;
}

static char* tr_strdup(TR* t)
{
    size_t n = 0;
    const uint8_t* s = tr_bin(t, &n);
    if (!s) return NULL;
    char* r = (char*)malloc(n + 1);
    if (!r) { t->err = 1; return NULL; }
    memcpy(r, s, n);
    r[n] = '\0';
    return r;
}

/* A list header: the element count, bounded by the bytes remaining. */
static int64_t tr_list(TR* t, int* etype)
{
    uint8_t h = tr_byte(t);
    int64_t n = h >> 4;
    *etype = h & 0x0f;
    if (n == 15) n = (int64_t)tr_varint(t);
    if (t->err) return 0;
    if (n < 0 || n > (int64_t)(t->end - t->p)) { t->err = 1; return 0; }
    return n;
}

/* Next field header of the struct being read. Returns false at STOP (or on
 * error). *last is the previous field id of this struct. */
static bool tr_field(TR* t, int16_t* last, int* type, int16_t* id)
{
    uint8_t h = tr_byte(t);
    if (t->err || h == TC_STOP) return false;
    *type = h & 0x0f;
    int delta = h >> 4;
    if (delta) *id = (int16_t)(*last + delta);
    else {
        int64_t v = tr_zz(t);
        if (v < INT16_MIN || v > INT16_MAX) { t->err = 1; return false; }
        *id = (int16_t)v;
    }
    *last = *id;
    return !t->err;
}

static void tr_skip(TR* t, int type);

static void tr_skip_struct(TR* t)
{
    if (++t->depth > TR_MAX_DEPTH) { t->err = 1; return; }
    int16_t last = 0, id;
    int ty;
    while (tr_field(t, &last, &ty, &id)) tr_skip(t, ty);
    t->depth--;
}

static void tr_skip(TR* t, int type)
{
    if (t->err) return;
    switch (type) {
    case TC_TRUE: case TC_FALSE: return;           /* value is in the type nibble */
    case TC_BYTE: (void)tr_byte(t); return;
    case TC_I16: case TC_I32: case TC_I64: (void)tr_varint(t); return;
    case TC_DOUBLE:
        if (t->end - t->p < 8) t->err = 1; else t->p += 8;
        return;
    case TC_UUID:
        if (t->end - t->p < 16) t->err = 1; else t->p += 16;
        return;
    case TC_BINARY: { size_t n; (void)tr_bin(t, &n); return; }
    case TC_LIST: case TC_SET: {
        int et;
        int64_t n = tr_list(t, &et);
        if (++t->depth > TR_MAX_DEPTH) { t->err = 1; return; }
        for (int64_t i = 0; i < n && !t->err; i++) {
            if (et == TC_TRUE || et == TC_FALSE) (void)tr_byte(t);   /* bools in a list are bytes */
            else tr_skip(t, et);
        }
        t->depth--;
        return;
    }
    case TC_MAP: {
        int64_t n = (int64_t)tr_varint(t);
        if (t->err) return;
        if (n < 0 || n > (int64_t)(t->end - t->p)) { t->err = 1; return; }
        if (n == 0) return;
        uint8_t kv = tr_byte(t);
        if (++t->depth > TR_MAX_DEPTH) { t->err = 1; return; }
        for (int64_t i = 0; i < n && !t->err; i++) {
            int kt = kv >> 4, vt = kv & 0x0f;
            if (kt == TC_TRUE || kt == TC_FALSE) (void)tr_byte(t); else tr_skip(t, kt);
            if (vt == TC_TRUE || vt == TC_FALSE) (void)tr_byte(t); else tr_skip(t, vt);
        }
        t->depth--;
        return;
    }
    case TC_STRUCT: tr_skip_struct(t); return;
    default: t->err = 1; return;
    }
}

/* Read an integer field of any integer type into an int64. */
static int64_t tr_int(TR* t, int type)
{
    switch (type) {
    case TC_BYTE: return (int8_t)tr_byte(t);
    case TC_I16: case TC_I32: case TC_I64: return tr_zz(t);
    default: tr_skip(t, type); t->err = 1; return 0;
    }
}

static int32_t tr_int32(TR* t, int type)
{
    int64_t v = tr_int(t, type);
    if (v < INT32_MIN || v > INT32_MAX) { t->err = 1; return 0; }
    return (int32_t)v;
}

/* ---------------------------------------------------- FileMetaData parse */

/* TimeUnit union: 1 MILLIS, 2 MICROS, 3 NANOS (each an empty struct). */
static int parse_time_unit(TR* t)
{
    int16_t last = 0, id; int ty; int unit = 0;
    if (++t->depth > TR_MAX_DEPTH) { t->err = 1; return 0; }
    while (tr_field(t, &last, &ty, &id)) {
        if (ty == TC_STRUCT && id >= 1 && id <= 3) unit = id - 1;
        tr_skip(t, ty);
    }
    t->depth--;
    return unit;
}

static void parse_logical(TR* t, PqSchemaEl* el)
{
    int16_t last = 0, id; int ty;
    if (++t->depth > TR_MAX_DEPTH) { t->err = 1; return; }
    while (tr_field(t, &last, &ty, &id)) {
        if (ty != TC_STRUCT) { tr_skip(t, ty); continue; }
        el->logical = id;
        if (id == PQ_LT_INTEGER) {
            int16_t l2 = 0, i2; int t2;
            while (tr_field(t, &l2, &t2, &i2)) {
                if (i2 == 1) el->int_bits = (int)tr_int(t, t2);
                else if (i2 == 2 && (t2 == TC_TRUE || t2 == TC_FALSE)) el->int_signed = (t2 == TC_TRUE);
                else tr_skip(t, t2);
            }
        } else if (id == PQ_LT_TIME || id == PQ_LT_TIMESTAMP) {
            int16_t l2 = 0, i2; int t2;
            while (tr_field(t, &l2, &t2, &i2)) {
                if (i2 == 1 && (t2 == TC_TRUE || t2 == TC_FALSE)) el->utc = (t2 == TC_TRUE);
                else if (i2 == 2 && t2 == TC_STRUCT) el->time_unit = parse_time_unit(t);
                else tr_skip(t, t2);
            }
        } else if (id == PQ_LT_DECIMAL) {
            int16_t l2 = 0, i2; int t2;
            while (tr_field(t, &l2, &t2, &i2)) {
                if (i2 == 1) el->scale = tr_int32(t, t2);
                else if (i2 == 2) el->precision = tr_int32(t, t2);
                else tr_skip(t, t2);
            }
        } else {
            tr_skip(t, ty);
        }
    }
    t->depth--;
}

static void parse_schema_el(TR* t, PqSchemaEl* el)
{
    memset(el, 0, sizeof *el);
    el->phys = -1; el->repetition = -1; el->converted = -1;
    int16_t last = 0, id; int ty;
    while (tr_field(t, &last, &ty, &id)) {
        switch (id) {
        case 1: el->phys = tr_int32(t, ty); break;
        case 2: el->type_length = tr_int32(t, ty); break;
        case 3: el->repetition = tr_int32(t, ty); break;
        case 4: if (ty == TC_BINARY) { free(el->name); el->name = tr_strdup(t); } else tr_skip(t, ty); break;
        case 5: el->num_children = tr_int32(t, ty); break;
        case 6: el->converted = tr_int32(t, ty); break;
        case 7: el->scale = tr_int32(t, ty); break;
        case 8: el->precision = tr_int32(t, ty); break;
        case 10: if (ty == TC_STRUCT) parse_logical(t, el); else tr_skip(t, ty); break;
        default: tr_skip(t, ty); break;
        }
    }
    if (!el->name && !t->err) {
        el->name = (char*)malloc(1);
        if (el->name) el->name[0] = '\0'; else t->err = 1;
    }
}

static void parse_col_meta(TR* t, PqColMeta* c)
{
    int16_t last = 0, id; int ty;
    c->has_meta = true;
    while (tr_field(t, &last, &ty, &id)) {
        switch (id) {
        case 1: c->phys = tr_int32(t, ty); break;
        case 2:
            if (ty == TC_LIST) {
                int et; int64_t n = tr_list(t, &et);
                for (int64_t i = 0; i < n && !t->err; i++) {
                    int64_t e = tr_int(t, et);
                    if (e >= 0 && e < 32) c->enc_mask |= (uint32_t)1 << e;
                }
            } else tr_skip(t, ty);
            break;
        case 3:
            if (ty == TC_LIST) {
                int et; int64_t n = tr_list(t, &et);
                c->npath = (int)(n > 1000000 ? 1000000 : n);
                for (int64_t i = 0; i < n && !t->err; i++) {
                    if (i == 0 && et == TC_BINARY) { free(c->path0); c->path0 = tr_strdup(t); }
                    else tr_skip(t, et);
                }
            } else tr_skip(t, ty);
            break;
        case 4: c->codec = tr_int32(t, ty); break;
        case 5: c->num_values = tr_int(t, ty); break;
        case 6: c->total_uncompressed = tr_int(t, ty); break;
        case 7: c->total_compressed = tr_int(t, ty); break;
        case 9: c->data_page_offset = tr_int(t, ty); break;
        case 11: c->dict_page_offset = tr_int(t, ty); break;
        default: tr_skip(t, ty); break;
        }
    }
}

static void parse_col_chunk(TR* t, PqColMeta* c)
{
    memset(c, 0, sizeof *c);
    c->dict_page_offset = -1;
    int16_t last = 0, id; int ty;
    while (tr_field(t, &last, &ty, &id)) {
        if (id == 1 && ty == TC_BINARY) { size_t n; (void)tr_bin(t, &n); c->external = true; }
        else if (id == 3 && ty == TC_STRUCT) {
            if (++t->depth > TR_MAX_DEPTH) { t->err = 1; return; }
            parse_col_meta(t, c);
            t->depth--;
        } else tr_skip(t, ty);
    }
}

static void parse_row_group(TR* t, PqRowGroup* rg)
{
    memset(rg, 0, sizeof *rg);
    int16_t last = 0, id; int ty;
    while (tr_field(t, &last, &ty, &id)) {
        if (id == 1 && ty == TC_LIST && !rg->cols) {
            int et; int64_t n = tr_list(t, &et);
            if (et != TC_STRUCT && n > 0) { t->err = 1; return; }
            rg->cols = (PqColMeta*)calloc(n ? (size_t)n : 1, sizeof(PqColMeta));
            if (!rg->cols) { t->err = 1; return; }
            rg->ncols = (int)n;
            if (++t->depth > TR_MAX_DEPTH) { t->err = 1; return; }
            for (int64_t i = 0; i < n && !t->err; i++) parse_col_chunk(t, &rg->cols[i]);
            t->depth--;
        } else if (id == 3) rg->num_rows = tr_int(t, ty);
        else tr_skip(t, ty);
    }
}

void pq_meta_free(PqMeta* m)
{
    if (!m) return;
    for (int i = 0; i < m->nschema; i++) free(m->schema[i].name);
    free(m->schema);
    for (int r = 0; r < m->nrg; r++) {
        for (int c = 0; c < m->rgs[r].ncols; c++) free(m->rgs[r].cols[c].path0);
        free(m->rgs[r].cols);
    }
    free(m->rgs);
    for (int i = 0; i < m->nkv; i++) { free(m->kv_key[i]); free(m->kv_val[i]); }
    free(m->kv_key);
    free(m->kv_val);
    free(m->created_by);
    memset(m, 0, sizeof *m);
}

static void set_err(char* err, size_t errlen, const char* msg)
{
    if (err && errlen) {
        strncpy(err, msg, errlen - 1);
        err[errlen - 1] = '\0';
    }
}

int pq_meta_parse(const uint8_t* p, size_t n, PqMeta* m, char* err, size_t errlen)
{
    TR t = { p, p + n, 0, 0 };
    memset(m, 0, sizeof *m);
    int16_t last = 0, id; int ty;
    while (tr_field(&t, &last, &ty, &id)) {
        switch (id) {
        case 1: m->version = tr_int32(&t, ty); break;
        case 2:
            if (ty == TC_LIST && !m->schema) {
                int et; int64_t k = tr_list(&t, &et);
                if (et != TC_STRUCT && k > 0) { t.err = 1; break; }
                m->schema = (PqSchemaEl*)calloc(k ? (size_t)k : 1, sizeof(PqSchemaEl));
                if (!m->schema) { t.err = 1; break; }
                t.depth++;
                for (int64_t i = 0; i < k && !t.err; i++) { parse_schema_el(&t, &m->schema[i]); m->nschema = (int)i + 1; }
                t.depth--;
            } else tr_skip(&t, ty);
            break;
        case 3: m->num_rows = tr_int(&t, ty); break;
        case 4:
            if (ty == TC_LIST && !m->rgs) {
                int et; int64_t k = tr_list(&t, &et);
                if (et != TC_STRUCT && k > 0) { t.err = 1; break; }
                m->rgs = (PqRowGroup*)calloc(k ? (size_t)k : 1, sizeof(PqRowGroup));
                if (!m->rgs) { t.err = 1; break; }
                t.depth++;
                for (int64_t i = 0; i < k && !t.err; i++) { parse_row_group(&t, &m->rgs[i]); m->nrg = (int)i + 1; }
                t.depth--;
            } else tr_skip(&t, ty);
            break;
        case 5:
            if (ty == TC_LIST && !m->kv_key) {
                int et; int64_t k = tr_list(&t, &et);
                if (et != TC_STRUCT && k > 0) { t.err = 1; break; }
                m->kv_key = (char**)calloc(k ? (size_t)k : 1, sizeof(char*));
                m->kv_val = (char**)calloc(k ? (size_t)k : 1, sizeof(char*));
                if (!m->kv_key || !m->kv_val) { t.err = 1; break; }
                t.depth++;
                for (int64_t i = 0; i < k && !t.err; i++) {
                    int16_t l2 = 0, i2; int t2;
                    m->nkv = (int)i + 1;
                    while (tr_field(&t, &l2, &t2, &i2)) {
                        if (i2 == 1 && t2 == TC_BINARY && !m->kv_key[i]) m->kv_key[i] = tr_strdup(&t);
                        else if (i2 == 2 && t2 == TC_BINARY && !m->kv_val[i]) m->kv_val[i] = tr_strdup(&t);
                        else tr_skip(&t, t2);
                    }
                    if (!m->kv_key[i] && !t.err) {
                        m->kv_key[i] = (char*)calloc(1, 1);
                        if (!m->kv_key[i]) t.err = 1;
                    }
                }
                t.depth--;
            } else tr_skip(&t, ty);
            break;
        case 6:
            if (ty == TC_BINARY && !m->created_by) m->created_by = tr_strdup(&t);
            else tr_skip(&t, ty);
            break;
        default: tr_skip(&t, ty); break;
        }
    }
    if (t.err) {
        set_err(err, errlen, "the file metadata is malformed or truncated");
        pq_meta_free(m);
        return -1;
    }
    if (m->nschema < 1) {
        set_err(err, errlen, "the file metadata has no schema");
        pq_meta_free(m);
        return -1;
    }
    return 0;
}

/* ----------------------------------------------------- PageHeader parse */

int64_t pq_page_header_parse(const uint8_t* p, size_t n, PqPageHeader* h)
{
    TR t = { p, p + n, 0, 0 };
    memset(h, 0, sizeof *h);
    h->type = -1;
    h->v2_compressed = true;
    int16_t last = 0, id; int ty;
    bool stop = false;
    for (;;) {
        uint8_t b;
        if (t.p >= t.end) { return 0; }          /* need more bytes */
        b = *t.p;
        if (b == TC_STOP) { t.p++; stop = true; break; }
        if (!tr_field(&t, &last, &ty, &id)) break;
        switch (id) {
        case 1: h->type = tr_int32(&t, ty); break;
        case 2: h->uncompressed_size = tr_int32(&t, ty); break;
        case 3: h->compressed_size = tr_int32(&t, ty); break;
        case 5: case 7: case 8:
            if (ty != TC_STRUCT) { tr_skip(&t, ty); break; }
            h->have_sub = true;
            {
                int16_t l2 = 0, i2; int t2;
                t.depth++;
                while (tr_field(&t, &l2, &t2, &i2)) {
                    if (id == 5) {            /* DataPageHeader */
                        if (i2 == 1) h->num_values = tr_int32(&t, t2);
                        else if (i2 == 2) h->encoding = tr_int32(&t, t2);
                        else if (i2 == 3) h->def_encoding = tr_int32(&t, t2);
                        else if (i2 == 4) h->rep_encoding = tr_int32(&t, t2);
                        else tr_skip(&t, t2);
                    } else if (id == 7) {     /* DictionaryPageHeader */
                        if (i2 == 1) h->num_values = tr_int32(&t, t2);
                        else if (i2 == 2) h->encoding = tr_int32(&t, t2);
                        else tr_skip(&t, t2);
                    } else {                  /* DataPageHeaderV2 */
                        if (i2 == 1) h->num_values = tr_int32(&t, t2);
                        else if (i2 == 2) h->num_nulls = tr_int32(&t, t2);
                        else if (i2 == 3) h->num_rows = tr_int32(&t, t2);
                        else if (i2 == 4) h->encoding = tr_int32(&t, t2);
                        else if (i2 == 5) h->def_len = tr_int32(&t, t2);
                        else if (i2 == 6) h->rep_len = tr_int32(&t, t2);
                        else if (i2 == 7 && (t2 == TC_TRUE || t2 == TC_FALSE)) h->v2_compressed = (t2 == TC_TRUE);
                        else tr_skip(&t, t2);
                    }
                }
                t.depth--;
            }
            break;
        default: tr_skip(&t, ty); break;
        }
        if (t.err) break;
    }
    if (!stop) {
        /* Ran off the end of the bytes we were given: more are needed, unless
         * the header is impossibly large already. */
        return (t.p >= t.end || t.err) ? (n >= (1u << 26) ? -1 : 0) : -1;
    }
    if (t.err) return -1;
    if (h->type < 0 || h->compressed_size < 0 || h->uncompressed_size < 0) return -1;
    return (int64_t)(t.p - p);
}

/* -------------------------------------------------------------- writing */

void pq_buf_init(PqBuf* w) { memset(w, 0, sizeof *w); }
void pq_buf_free(PqBuf* w) { free(w->b); memset(w, 0, sizeof *w); }

static bool pq_buf_grow(PqBuf* w, size_t extra)
{
    if (w->err) return false;
    if (w->n + extra <= w->cap) return true;
    size_t nc = w->cap ? w->cap : 256;
    while (nc < w->n + extra) {
        if (nc > ((size_t)-1) / 2) { w->err = true; return false; }
        nc *= 2;
    }
    uint8_t* nb = (uint8_t*)realloc(w->b, nc);
    if (!nb) { w->err = true; return false; }
    w->b = nb;
    w->cap = nc;
    return true;
}

void pq_buf_put(PqBuf* w, const void* p, size_t n)
{
    if (!n || !pq_buf_grow(w, n)) return;
    memcpy(w->b + w->n, p, n);
    w->n += n;
}

void pq_buf_byte(PqBuf* w, uint8_t c)
{
    if (!pq_buf_grow(w, 1)) return;
    w->b[w->n++] = c;
}

void pq_buf_le32(PqBuf* w, uint32_t v)
{
    uint8_t b[4] = { (uint8_t)v, (uint8_t)(v >> 8), (uint8_t)(v >> 16), (uint8_t)(v >> 24) };
    pq_buf_put(w, b, 4);
}

static void tw_varint(PqBuf* w, uint64_t v)
{
    uint8_t b[10];
    int k = 0;
    while (v >= 0x80) { b[k++] = (uint8_t)(v | 0x80); v >>= 7; }
    b[k++] = (uint8_t)v;
    pq_buf_put(w, b, (size_t)k);
}

static void tw_zz(PqBuf* w, int64_t v)
{
    tw_varint(w, ((uint64_t)v << 1) ^ (uint64_t)(v >> 63));
}

static void tw_field(PqBuf* w, int type, int16_t id)
{
    int16_t* last = &w->last[w->depth];
    int delta = id - *last;
    if (delta > 0 && delta <= 15) pq_buf_byte(w, (uint8_t)((delta << 4) | type));
    else { pq_buf_byte(w, (uint8_t)type); tw_zz(w, id); }
    *last = id;
}

void tw_i32(PqBuf* w, int16_t id, int32_t v) { tw_field(w, TC_I32, id); tw_zz(w, v); }
void tw_i64(PqBuf* w, int16_t id, int64_t v) { tw_field(w, TC_I64, id); tw_zz(w, v); }
void tw_byte(PqBuf* w, int16_t id, int8_t v) { tw_field(w, TC_BYTE, id); pq_buf_byte(w, (uint8_t)v); }
void tw_bool(PqBuf* w, int16_t id, bool v) { tw_field(w, v ? TC_TRUE : TC_FALSE, id); }

void tw_bin(PqBuf* w, int16_t id, const void* s, size_t n)
{
    tw_field(w, TC_BINARY, id);
    tw_varint(w, n);
    pq_buf_put(w, s, n);
}

void tw_str(PqBuf* w, int16_t id, const char* s) { tw_bin(w, id, s, strlen(s)); }

static void tw_push(PqBuf* w)
{
    if (w->depth + 1 >= (int)(sizeof w->last / sizeof w->last[0])) { w->err = true; return; }
    w->last[++w->depth] = 0;
}

void tw_struct(PqBuf* w, int16_t id) { tw_field(w, TC_STRUCT, id); tw_push(w); }
void tw_struct_elem(PqBuf* w) { tw_push(w); }

void tw_end(PqBuf* w)
{
    pq_buf_byte(w, TC_STOP);
    if (w->depth > 0) w->depth--;
}

void tw_list(PqBuf* w, int16_t id, int elem_type, int64_t size)
{
    tw_field(w, TC_LIST, id);
    if (size < 15) pq_buf_byte(w, (uint8_t)((size << 4) | elem_type));
    else { pq_buf_byte(w, (uint8_t)(0xf0 | elem_type)); tw_varint(w, (uint64_t)size); }
}

void tw_elem_i32(PqBuf* w, int32_t v) { tw_zz(w, v); }

void tw_elem_str(PqBuf* w, const char* s)
{
    size_t n = strlen(s);
    tw_varint(w, n);
    pq_buf_put(w, s, n);
}
