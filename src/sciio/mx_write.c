/* mx_write.c -- expression -> MX bytes (mx_format.h, docs/design/mx_format.md).
 *
 * One pass over the expression with an explicit stack builds the symbol table
 * and the node stream in memory. Numeric buffers of MX_BLOB_MIN bytes and more
 * are only noted, and go from where they live straight to the output once the
 * node stream is written: saving a large array copies nothing.
 *
 * Nothing here evaluates, so the expression (a LinkedList included) cannot
 * change while it is walked, and borrowed pointers stay valid to the end.
 */

#include "mx_format.h"
#include "sciio_internal.h"
#include "sciio_parquet_internal.h"

#include <gmp.h>
#include <stdlib.h>
#include <string.h>

#include "compile/compiled_function.h"
#include "linkedlist.h"
#include "ndarray.h"
#include "pvec.h"
#include "sparse/sparse.h"
#include "sym_intern.h"
#include "sym_names.h"

/* ---- pointer -> number map ----------------------------------------------- */

typedef struct { const void* k; uint64_t v; } PEnt;
typedef struct { PEnt* e; size_t cap, n; } PMap;      /* cap: 0 or a power of two */

static size_t pm_slot(const PMap* m, const void* k)
{
    uint64_t h = (uint64_t)(uintptr_t)k * UINT64_C(0x9E3779B97F4A7C15);
    size_t i = (size_t)(h >> 20) & (m->cap - 1);
    while (m->e[i].k && m->e[i].k != k) i = (i + 1) & (m->cap - 1);
    return i;
}

static bool pm_get(const PMap* m, const void* k, uint64_t* v)
{
    size_t i;
    if (!m->cap) return false;
    i = pm_slot(m, k);
    if (!m->e[i].k) return false;
    *v = m->e[i].v;
    return true;
}

/* Insert a key known to be absent. */
static bool pm_put(PMap* m, const void* k, uint64_t v)
{
    size_t i;
    if (2 * (m->n + 1) > m->cap) {
        PMap g;
        g.cap = m->cap ? 2 * m->cap : 64;
        g.n = m->n;
        g.e = (PEnt*)calloc(g.cap, sizeof(PEnt));
        if (!g.e) return false;
        for (i = 0; i < m->cap; i++) if (m->e[i].k) g.e[pm_slot(&g, m->e[i].k)] = m->e[i];
        free(m->e);
        *m = g;
    }
    i = pm_slot(m, k);
    m->e[i].k = k;
    m->e[i].v = v;
    m->n++;
    return true;
}

/* ---- writer state -------------------------------------------------------- */

typedef struct { const void* p; size_t n; int comp; bool owned; } Blob;
/* A compound being written: children [i, n) are still to come. */
typedef struct { const Expr* e; const void* key; size_t i, n; } Frame;

typedef struct {
    MxBuf    syms, nodes;
    PMap     symmap, defs;
    uint64_t nsyms, ndefs, blob_bytes;
    Blob*    blobs;  size_t nblobs, cblobs;
    Frame*   stack;  size_t sp, cstack;
    Expr**   temps;  size_t ntemps, ctemps;   /* compiled_function_parts, freed at the end */
    size_t   visits;
    MxError* err;
} Writer;

static bool fail(Writer* w, MxStatus st, const char* what)
{
    if (w->err->st == MX_OK) { w->err->st = st; w->err->what = what; }
    return false;
}

/* Make room for one more element of a growing array. */
static bool grow(void** p, size_t n, size_t* cap, size_t esz)
{
    size_t c;
    void* q;
    if (n < *cap) return true;
    c = *cap ? 2 * *cap : 32;
    q = realloc(*p, c * esz);
    if (!q) return false;
    *p = q;
    *cap = c;
    return true;
}

/* `n` bytes of `comp`-byte little-endian components: in the node stream when
 * short, else noted as a blob. Takes ownership of `p` when `owned`. */
static bool put_bytes(Writer* w, const void* p, size_t n, int comp, bool owned)
{
    if (n < MX_BLOB_MIN) {
        size_t at = w->nodes.n;
        mx_buf_put(&w->nodes, p, n);
        if (!w->nodes.oom && comp > 1 && !pq_host_le())
            pq_bswap(w->nodes.p + at, (int64_t)(n / (size_t)comp), (size_t)comp);
        if (owned) free((void*)p);
        return true;
    }
    if (!grow((void**)&w->blobs, w->nblobs, &w->cblobs, sizeof(Blob))) {
        if (owned) free((void*)p);
        return fail(w, MX_E_NOMEM, NULL);
    }
    w->blobs[w->nblobs].p = p;
    w->blobs[w->nblobs].n = n;
    w->blobs[w->nblobs].comp = comp;
    w->blobs[w->nblobs].owned = owned;
    w->nblobs++;
    w->blob_bytes += n;
    return true;
}

/* The index of an interned name; its first use adds it to the symbol table. */
static bool sym_index(Writer* w, const char* name, uint64_t* ix)
{
    size_t len;
    if (pm_get(&w->symmap, name, ix)) return true;
    len = strlen(name);
    mx_buf_varint(&w->syms, len);
    mx_buf_byte(&w->syms, intern_is_explicit_system(name) ? 1u : 0u);
    mx_buf_put(&w->syms, name, len);
    *ix = w->nsyms++;
    return pm_put(&w->symmap, name, *ix) || fail(w, MX_E_NOMEM, NULL);
}

/* ---- atoms --------------------------------------------------------------- */

static bool put_mpz_words(Writer* w, const mpz_t z)
{
    size_t words = (mpz_sizeinbase(z, 2) + 63) / 64, got = 0;
    uint8_t* b;
    if (mpz_sgn(z) == 0) words = 0;
    mx_buf_varint(&w->nodes, words);
    if (!words) return true;
    b = (uint8_t*)calloc(words, 8);
    if (!b) return fail(w, MX_E_NOMEM, NULL);
    /* Exported with explicit little-endian words: bytes, never to be swapped. */
    mpz_export(b, &got, -1, 8, -1, 0, z);
    return put_bytes(w, b, 8 * words, 1, true);
}

#ifdef USE_MPFR
static bool put_mpfr(Writer* w, mpfr_srcptr x)
{
    unsigned sign = mpfr_signbit(x) ? 0x80u : 0u;
    bool ok = true;
    mx_buf_varint(&w->nodes, (uint64_t)mpfr_get_prec(x));
    if (mpfr_nan_p(x)) mx_buf_byte(&w->nodes, MX_FP_NAN | sign);
    else if (mpfr_inf_p(x)) mx_buf_byte(&w->nodes, MX_FP_INF | sign);
    else if (mpfr_zero_p(x)) mx_buf_byte(&w->nodes, MX_FP_ZERO | sign);
    else {
        mpz_t m;
        mpz_init(m);
        int64_t ex = (int64_t)mpfr_get_z_2exp(m, x);
        /* Drop trailing zero bits, so equal values have equal bytes. */
        mp_bitcnt_t tz = mpz_scan1(m, 0);
        mpz_tdiv_q_2exp(m, m, tz);
        mx_buf_byte(&w->nodes, MX_FP_REGULAR | sign);
        mx_buf_varint(&w->nodes, mx_zigzag(ex + (int64_t)tz));
        ok = put_mpz_words(w, m);
        mpz_clear(m);
    }
    return ok;
}
#endif

static unsigned nd_code(NDType t)
{
    switch (t) {
    case NDT_FLOAT64: return 0;
    case NDT_FLOAT32: return 1;
    case NDT_COMPLEX64: return 2;
    case NDT_COMPLEX32: return 3;
    case NDT_INT64: return 4;
    case NDT_BOOL: return 5;
    }
    return 0;
}

static int nd_comp(NDType t)
{
    return t == NDT_BOOL ? 1 : (t == NDT_FLOAT32 || t == NDT_COMPLEX32) ? 4 : 8;
}

static bool put_ndarray(Writer* w, const NDArrayData* a)
{
    size_t n = ndt_elem_size((NDType)a->dtype);
    int i;
    mx_buf_byte(&w->nodes, nd_code((NDType)a->dtype));
    mx_buf_byte(&w->nodes, a->present_as == NDA_HEAD_LIST ? 1u : 0u);
    mx_buf_varint(&w->nodes, (uint64_t)a->rank);
    for (i = 0; i < a->rank; i++) {
        mx_buf_varint(&w->nodes, (uint64_t)a->dims[i]);
        n *= (size_t)a->dims[i];
    }
    return put_bytes(w, a->data, n, nd_comp((NDType)a->dtype), false);
}

/* ---- typed containers ---------------------------------------------------- */

static unsigned ll_code(const LinkedList* ll)
{
    switch (ll_kind(ll)) {
    case LL_EMPTY: return MX_EL_EMPTY;
    case LL_I64:   return MX_EL_I64;
    case LL_REAL:  return MX_EL_F64;
    case LL_CPLX:  return MX_EL_C128;
    case LL_BOXED: return MX_EL_BOXED;
    }
    return MX_EL_EMPTY;
}

static unsigned pv_code(const PVec* v)
{
    switch (pv_kind(v)) {
    case PV_EMPTY: return MX_EL_EMPTY;
    case PV_I64:   return MX_EL_I64;
    case PV_REAL:  return MX_EL_F64;
    case PV_BOXED: return MX_EL_BOXED;
    }
    return MX_EL_EMPTY;
}

static bool put_llist(Writer* w, const LinkedList* ll)
{
    int64_t n = ll_length(ll);
    size_t esz = ll_kind(ll) == LL_CPLX ? 16 : 8;
    void* b;
    mx_buf_byte(&w->nodes, ll_code(ll));
    mx_buf_varint(&w->nodes, (uint64_t)n);
    if (n == 0 || ll_kind(ll) == LL_BOXED) return true;
    b = malloc((size_t)n * esz);
    if (!b) return fail(w, MX_E_NOMEM, NULL);
    ll_gather(ll, 0, n, b);
    return put_bytes(w, b, (size_t)n * esz, 8, true);
}

static bool put_pvec(Writer* w, const PVec* v)
{
    int64_t n = pv_length(v), i, k;
    uint8_t* b;
    mx_buf_byte(&w->nodes, pv_code(v));
    mx_buf_varint(&w->nodes, (uint64_t)n);
    if (n == 0 || pv_kind(v) == PV_BOXED) return true;
    b = (uint8_t*)malloc((size_t)n * 8);
    if (!b) return fail(w, MX_E_NOMEM, NULL);
    for (i = 0; i < n; i += k) {
        const void* p;
        k = pv_span_at(v, i, &p);
        if (k > n - i) k = n - i;
        memcpy(b + 8 * i, p, 8 * (size_t)k);
    }
    return put_bytes(w, b, (size_t)n * 8, 8, true);
}

static bool put_sparse(Writer* w, const SparseArray* s)
{
    const SparsePattern* p = s->pat;
    size_t nix = (size_t)p->nnz * (size_t)p->width;
    unsigned kind = s->kind == SPV_INT64 ? MX_EL_I64 : s->kind == SPV_F64 ? MX_EL_F64
                  : s->kind == SPV_C128 ? MX_EL_C128 : MX_EL_BOXED;
    int i;
    mx_buf_varint(&w->nodes, (uint64_t)s->rank);
    for (i = 0; i < s->rank; i++) mx_buf_varint(&w->nodes, (uint64_t)s->dims[i]);
    mx_buf_varint(&w->nodes, (uint64_t)p->nnz);
    mx_buf_byte(&w->nodes, p->idx32 ? 4u : 8u);
    mx_buf_byte(&w->nodes, kind);
    if (!put_bytes(w, p->rowptr, 8 * ((size_t)p->nrows + 1), 8, false)) return false;
    if (!put_bytes(w, p->colidx, nix * (p->idx32 ? 4 : 8), p->idx32 ? 4 : 8, false)) return false;
    if (kind == MX_EL_BOXED) return true;
    return put_bytes(w, s->vals, (size_t)p->nnz * sp_kind_size(s->kind), 8, false);
}

/* ---- the walk ------------------------------------------------------------ */

/* What identifies a node that may occur more than once, or NULL for one that
 * cannot or that is as short as a reference. An object with a shared payload
 * is known by the payload: two nodes holding one LinkedList are one list. */
static const void* share_key(const Expr* e)
{
    switch ((ExprType)e->type) {
    case EXPR_INTEGER: case EXPR_REAL: case EXPR_SYMBOL: return NULL;
    case EXPR_STRING: case EXPR_FUNCTION: case EXPR_BIGINT: case EXPR_NDARRAY:
        return e->refcount > 1 ? e : NULL;
#ifdef USE_MPFR
    case EXPR_MPFR: return e->refcount > 1 ? e : NULL;
#endif
    case EXPR_COMPILED:   return e->data.compiled;
    case EXPR_SPARSE:     return e->data.sparse;
    case EXPR_LINKEDLIST: return e->data.llist;
    case EXPR_PVEC:       return e->data.pvec;
    }
    return NULL;
}

static bool sym_head(const Expr* e)
{
    return e->data.function.head && e->data.function.head->type == EXPR_SYMBOL;
}

/* The expressions written before the node itself. */
static size_t child_count(const Expr* e)
{
    switch ((ExprType)e->type) {
    case EXPR_FUNCTION:   return e->data.function.arg_count + (sym_head(e) ? 0 : 1);
    case EXPR_COMPILED:   return 1;
    case EXPR_SPARSE:     return 1 + (e->data.sparse->kind == SPV_EXPR ? (size_t)e->data.sparse->pat->nnz : 0);
    case EXPR_LINKEDLIST: return ll_kind(e->data.llist) == LL_BOXED ? (size_t)ll_length(e->data.llist) : 0;
    case EXPR_PVEC:       return pv_kind(e->data.pvec) == PV_BOXED ? (size_t)pv_length(e->data.pvec) : 0;
    case EXPR_INTEGER: case EXPR_REAL: case EXPR_SYMBOL: case EXPR_STRING:
    case EXPR_BIGINT: case EXPR_NDARRAY: return 0;
#ifdef USE_MPFR
    case EXPR_MPFR: return 0;
#endif
    }
    return 0;
}

static const Expr* child_at(Writer* w, const Expr* e, size_t i)
{
    switch ((ExprType)e->type) {
    case EXPR_FUNCTION:
        if (sym_head(e)) return e->data.function.args[i];
        return i ? e->data.function.args[i - 1] : e->data.function.head;
    case EXPR_COMPILED: {
        Expr* parts = compiled_function_parts(e->data.compiled);
        if (!parts) return NULL;
        if (!grow((void**)&w->temps, w->ntemps, &w->ctemps, sizeof(Expr*))) { expr_free(parts); return NULL; }
        return w->temps[w->ntemps++] = parts;
    }
    case EXPR_SPARSE:
        return i ? ((Expr* const*)e->data.sparse->vals)[i - 1] : e->data.sparse->bg;
    case EXPR_LINKEDLIST:
        return ll_peek_boxed(e->data.llist, (int64_t)i);
    case EXPR_PVEC: {
        Expr* x = pv_get(e->data.pvec, (int64_t)i);   /* the vector keeps its own reference */
        expr_free(x);
        return x;
    }
    case EXPR_INTEGER: case EXPR_REAL: case EXPR_SYMBOL: case EXPR_STRING:
    case EXPR_BIGINT: case EXPR_NDARRAY: break;
#ifdef USE_MPFR
    case EXPR_MPFR: break;
#endif
    }
    return NULL;
}

/* Write the node proper: its children, if any, are already in the stream. */
static bool emit(Writer* w, const Expr* e, const void* key)
{
    const unsigned d = key ? MX_DEF : 0u;
    MxBuf* b = &w->nodes;
    uint64_t ix;
    bool ok = true;
    switch ((ExprType)e->type) {
    case EXPR_INTEGER:
        mx_buf_byte(b, MX_OP_INT);
        mx_buf_varint(b, mx_zigzag(e->data.integer));
        break;
    case EXPR_REAL: {
        uint8_t r[8];
        uint64_t u;
        memcpy(&u, &e->data.real, 8);
        mx_store_le(r, u, 8);
        mx_buf_byte(b, MX_OP_REAL);
        mx_buf_put(b, r, 8);
        break;
    }
    case EXPR_SYMBOL:
        if (!sym_index(w, e->data.symbol.name, &ix)) return false;
        mx_buf_byte(b, MX_OP_SYM);
        mx_buf_varint(b, ix);
        break;
    case EXPR_STRING: {
        size_t n = strlen(e->data.string);
        mx_buf_byte(b, MX_OP_STR | d);
        mx_buf_varint(b, n);
        ok = put_bytes(w, e->data.string, n, 1, false);
        break;
    }
    case EXPR_BIGINT:
        mx_buf_byte(b, MX_OP_BIG | d);
        mx_buf_byte(b, mpz_sgn(e->data.bigint) < 0 ? 1u : 0u);
        ok = put_mpz_words(w, e->data.bigint);
        break;
#ifdef USE_MPFR
    case EXPR_MPFR:
        mx_buf_byte(b, MX_OP_MPFR | d);
        ok = put_mpfr(w, e->data.mpfr);
        break;
#endif
    case EXPR_FUNCTION:
        if (sym_head(e)) {
            if (!sym_index(w, e->data.function.head->data.symbol.name, &ix)) return false;
            mx_buf_byte(b, MX_OP_FUNS | d);
            mx_buf_varint(b, ix);
        } else {
            mx_buf_byte(b, MX_OP_FUN | d);
        }
        mx_buf_varint(b, e->data.function.arg_count);
        break;
    case EXPR_NDARRAY:
        mx_buf_byte(b, MX_OP_ND | d);
        ok = put_ndarray(w, &e->data.ndarray);
        break;
    case EXPR_SPARSE:
        mx_buf_byte(b, MX_OP_SPARSE | d);
        ok = put_sparse(w, e->data.sparse);
        break;
    case EXPR_LINKEDLIST:
        mx_buf_byte(b, MX_OP_LLIST | d);
        ok = put_llist(w, e->data.llist);
        break;
    case EXPR_PVEC:
        mx_buf_byte(b, MX_OP_PVEC | d);
        ok = put_pvec(w, e->data.pvec);
        break;
    case EXPR_COMPILED:
        mx_buf_byte(b, MX_OP_COMPILED | d);
        break;
    }
    if (!ok) return false;
    if (key && !pm_put(&w->defs, key, w->ndefs++)) return fail(w, MX_E_NOMEM, NULL);
    return true;
}

/* Write `e` if it needs nothing first, else open a frame for it. */
static bool visit(Writer* w, const Expr* e)
{
    const void* key;
    uint64_t id;
    size_t n;
    Frame* f;
    if (!e) return fail(w, MX_E_TYPE, "an incomplete expression");
    if ((++w->visits & 0xFFFF) == 0) {
        if (w->nodes.oom || w->syms.oom) return fail(w, MX_E_NOMEM, NULL);
        if (sio_should_stop()) return fail(w, MX_E_STOP, NULL);
    }
    key = share_key(e);
    if (key && pm_get(&w->defs, key, &id)) {
        mx_buf_byte(&w->nodes, MX_OP_REF);
        mx_buf_varint(&w->nodes, id);
        return true;
    }
    n = child_count(e);
    if (!n) return emit(w, e, key);
    if (!grow((void**)&w->stack, w->sp, &w->cstack, sizeof(Frame))) return fail(w, MX_E_NOMEM, NULL);
    f = &w->stack[w->sp++];
    f->e = e; f->key = key; f->i = 0; f->n = n;
    return true;
}

static bool walk(Writer* w, const Expr* e)
{
    if (!visit(w, e)) return false;
    while (w->sp) {
        Frame* f = &w->stack[w->sp - 1];
        if (f->i < f->n) {
            const Expr* c = child_at(w, f->e, f->i++);
            if (!visit(w, c)) return false;           /* may move the stack */
        } else {
            Frame done = *f;
            w->sp--;
            if (!emit(w, done.e, done.key)) return false;
        }
    }
    if (w->nodes.oom || w->syms.oom) return fail(w, MX_E_NOMEM, NULL);
    return true;
}

/* ---- output -------------------------------------------------------------- */

static bool sink_put(Writer* w, MxSink* out, const void* p, size_t n)
{
    if (out->f) return fwrite(p, 1, n, out->f) == n || fail(w, MX_E_IO, NULL);
    mx_buf_put(out->mem, p, n);
    return !out->mem->oom || fail(w, MX_E_NOMEM, NULL);
}

/* One section as checksummed blocks of at most MX_BLOCK payload bytes. A block
 * that compression does not shorten is stored as it is. */
static bool put_section(Writer* w, MxSink* out, const void* data, size_t n, int comp,
                        int codec, int level)
{
    const uint8_t* p = (const uint8_t*)data;
    const bool swap = comp > 1 && !pq_host_le();
    while (n) {
        size_t raw = n < MX_BLOCK ? n : MX_BLOCK, stored = raw;
        const uint8_t* src = p;
        uint8_t* copy = NULL;
        uint8_t* packed = NULL;
        uint8_t hd[MX_BLOCK_HEADER];
        bool ok;
        if (sio_should_stop()) return fail(w, MX_E_STOP, NULL);
        if (swap) {
            copy = (uint8_t*)malloc(raw);
            if (!copy) return fail(w, MX_E_NOMEM, NULL);
            memcpy(copy, p, raw);
            pq_bswap(copy, (int64_t)(raw / (size_t)comp), (size_t)comp);
            src = copy;
        }
        if (codec != MX_CODEC_NONE) {
            size_t pn = 0;
            if (pq_compress(mx_codec_id(codec), level, src, raw, &packed, &pn) != 0) {
                free(copy);
                return fail(w, MX_E_IO, NULL);
            }
            if (pn < raw) { src = packed; stored = pn; }
        }
        mx_store_le(hd, raw, 4);
        mx_store_le(hd + 4, stored, 4);
        mx_store_le(hd + 8, mx_hash64(src, stored), 8);
        ok = sink_put(w, out, hd, sizeof hd) && sink_put(w, out, src, stored);
        free(packed);
        free(copy);
        if (!ok) return false;
        p += raw;
        n -= raw;
    }
    return true;
}

static bool put_all(Writer* w, MxSink* out, int kind, int codec, int level)
{
    uint8_t h[MX_HEADER_LEN];
    size_t i;
    memset(h, 0, sizeof h);
    memcpy(h, MX_MAGIC, MX_MAGIC_LEN);
    mx_store_le(h + 8, MX_MAJOR, 2);
    mx_store_le(h + 10, MX_MINOR, 2);
    h[12] = (uint8_t)kind;
    h[13] = (uint8_t)codec;
    mx_store_le(h + 16, w->nsyms, 8);
    mx_store_le(h + 24, w->syms.n, 8);
    mx_store_le(h + 32, w->nodes.n, 8);
    mx_store_le(h + 40, w->blob_bytes, 8);
    mx_store_le(h + 48, w->ndefs, 8);
    mx_store_le(h + 56, mx_hash64(h, 56), 8);
    if (!sink_put(w, out, h, sizeof h)) return false;
    if (!put_section(w, out, w->syms.p, w->syms.n, 1, codec, level)) return false;
    if (!put_section(w, out, w->nodes.p, w->nodes.n, 1, codec, level)) return false;
    for (i = 0; i < w->nblobs; i++)
        if (!put_section(w, out, w->blobs[i].p, w->blobs[i].n, w->blobs[i].comp, codec, level))
            return false;
    return true;
}

bool mx_encode(const Expr* e, int kind, int codec, int level, MxSink* out, MxError* err)
{
    Writer w;
    size_t i;
    bool ok;
    memset(&w, 0, sizeof w);
    err->st = MX_OK;
    err->what = NULL;
    w.err = err;
    if (codec != MX_CODEC_NONE && !pq_codec_available(mx_codec_id(codec)))
        return fail(&w, MX_E_CODEC, mx_codec_name(codec));
    ok = walk(&w, e) && put_all(&w, out, kind, codec, level);
    for (i = 0; i < w.nblobs; i++) if (w.blobs[i].owned) free((void*)w.blobs[i].p);
    for (i = 0; i < w.ntemps; i++) expr_free(w.temps[i]);
    free(w.blobs);
    free(w.temps);
    free(w.stack);
    free(w.symmap.e);
    free(w.defs.e);
    mx_buf_free(&w.syms);
    mx_buf_free(&w.nodes);
    return ok;
}
