/* mx_read.c -- MX bytes -> expression (mx_format.h, docs/design/mx_format.md).
 *
 * The input is untrusted. Every length is checked against the bytes that are
 * left before anything is allocated for it, every index against its table, and
 * every payload that C code later indexes by (sparse row pointers and columns,
 * array shapes, boolean bytes) is validated before a node is made of it. The
 * checksums find accidents; they are no defence, since anyone can compute one.
 *
 * The node stream is postfix, so reading is a loop over a value stack. Large
 * buffers are read from the file straight into the array that will own them.
 */

#include "mx_format.h"
#include "sciio_internal.h"
#include "sciio_parquet_internal.h"

#include <gmp.h>
#include <stdlib.h>
#include <string.h>

#include "checked_alloc.h"
#include "compile/compiled_function.h"
#include "linkedlist.h"
#include "modular.h"
#include "ndarray.h"
#include "pack.h"
#include "pvec.h"
#include "sparse/sparse.h"
#include "sym_intern.h"

typedef struct {
    MxSource* in;
    MxError*  err;
    int       codec;
    uint8_t*  syms;  size_t symlen;
    uint8_t*  nodes; size_t nodelen;
    const uint8_t* p;            /* next node byte */
    const uint8_t* end;
    uint64_t  blob_left;         /* payload bytes of blobs not read yet */
    Expr**    sym;   size_t nsym;     /* one reference each */
    /* One reference each. Borrowing would not do: a container may convert the
     * boxed values it is given to typed storage and free them. */
    Expr**    def;   size_t ndef, maxdef;
    Expr**    st;    size_t sp, cst;        /* owned */
} Reader;

static bool fail(Reader* r, MxStatus st, const char* what)
{
    if (r->err->st == MX_OK) { r->err->st = st; r->err->what = what; }
    return false;
}
static bool bad(Reader* r, const char* what) { return fail(r, MX_E_CORRUPT, what); }

/* ---- raw input ----------------------------------------------------------- */

static bool src_get(Reader* r, void* dst, size_t n)
{
    MxSource* in = r->in;
    if (n > in->size - in->pos) return bad(r, "it is truncated");
    if (in->f) {
        if (fread(dst, 1, n, in->f) != n) return fail(r, MX_E_IO, NULL);
    } else {
        memcpy(dst, in->p + in->pos, n);
    }
    in->pos += n;
    return true;
}

/* The `n` payload bytes of one section into `dst`. */
static bool get_section(Reader* r, void* dst, size_t n, int comp)
{
    uint8_t* p = (uint8_t*)dst;
    uint8_t* tmp = NULL;
    size_t left = n;
    bool ok = true;
    while (ok && left) {
        size_t raw = left < MX_BLOCK ? left : MX_BLOCK, stored;
        uint8_t hd[MX_BLOCK_HEADER];
        uint8_t* to = p;
        if (sio_should_stop()) { ok = fail(r, MX_E_STOP, NULL); break; }
        if (!src_get(r, hd, sizeof hd)) { ok = false; break; }
        stored = (size_t)mx_load_le(hd + 4, 4);
        if (mx_load_le(hd, 4) != raw || stored > raw || stored == 0 ||
            (stored < raw && r->codec == MX_CODEC_NONE)) { ok = bad(r, "a block length is wrong"); break; }
        if (stored < raw) {
            if (!tmp && !(tmp = (uint8_t*)malloc(MX_BLOCK))) { ok = fail(r, MX_E_NOMEM, NULL); break; }
            to = tmp;
        }
        if (!src_get(r, to, stored)) { ok = false; break; }
        if (mx_hash64(to, stored) != mx_load_le(hd + 8, 8)) { ok = bad(r, "a checksum does not match"); break; }
        if (stored < raw && pq_decompress(mx_codec_id(r->codec), tmp, stored, p, raw) != 0) {
            ok = bad(r, "a compressed block cannot be expanded");
            break;
        }
        p += raw;
        left -= raw;
    }
    free(tmp);
    if (ok && comp > 1 && !pq_host_le()) pq_bswap(dst, (int64_t)(n / (size_t)comp), (size_t)comp);
    return ok;
}

/* ---- node stream --------------------------------------------------------- */

static bool get_byte(Reader* r, unsigned* c)
{
    if (r->p == r->end) return bad(r, "the node stream ends early");
    *c = *r->p++;
    return true;
}

static bool varint_at(const uint8_t** pp, const uint8_t* end, uint64_t* v)
{
    const uint8_t* p = *pp;
    uint64_t x = 0;
    int sh;
    for (sh = 0; sh < 64; sh += 7) {
        uint8_t c;
        if (p == end) return false;
        c = *p++;
        if (sh == 63 && c > 1) return false;
        x |= (uint64_t)(c & 0x7F) << sh;
        if (!(c & 0x80)) { *pp = p; *v = x; return true; }
    }
    return false;
}

static bool get_varint(Reader* r, uint64_t* v)
{
    return varint_at(&r->p, r->end, v) || bad(r, "a number in the node stream is malformed");
}

/* A malloc'd buffer with the next `count` elements of `esz` bytes (components
 * of `comp` bytes). The size is checked against what the input can still hold
 * before it is allocated. */
static void* get_bytes(Reader* r, uint64_t count, size_t esz, int comp)
{
    size_t n;
    void* b;
    if (count > (uint64_t)(SIZE_MAX / 2) / esz) { bad(r, "a length is out of range"); return NULL; }
    n = (size_t)count * esz;
    if (n < MX_BLOB_MIN) {
        if (n > (size_t)(r->end - r->p)) { bad(r, "the node stream ends early"); return NULL; }
        b = malloc(n ? n : 1);
        if (!b) { fail(r, MX_E_NOMEM, NULL); return NULL; }
        if (n) memcpy(b, r->p, n);
        r->p += n;
        if (comp > 1 && !pq_host_le()) pq_bswap(b, (int64_t)(n / (size_t)comp), (size_t)comp);
        return b;
    }
    if (n > r->blob_left) { bad(r, "a length is out of range"); return NULL; }
    if (!mth_alloc_ok((int64_t)n, 1, NULL) || !(b = malloc(n))) { fail(r, MX_E_NOMEM, NULL); return NULL; }
    r->blob_left -= n;
    if (!get_section(r, b, n, comp)) { free(b); return NULL; }
    return b;
}

static bool push(Reader* r, Expr* e)
{
    if (!e) return fail(r, MX_E_NOMEM, NULL);
    if (r->sp == r->cst) {
        size_t c = r->cst ? 2 * r->cst : 256;
        Expr** q = (Expr**)realloc(r->st, c * sizeof(Expr*));
        if (!q) { expr_free(e); return fail(r, MX_E_NOMEM, NULL); }
        r->st = q;
        r->cst = c;
    }
    r->st[r->sp++] = e;
    return true;
}

/* ---- payload validation and node construction ---------------------------- */

static Expr* read_big(Reader* r, bool neg)
{
    uint64_t words;
    void* b;
    mpz_t z;
    if (!get_varint(r, &words)) return NULL;
    b = get_bytes(r, words, 8, 1);
    if (!b) return NULL;
    mpz_init(z);
    mpz_import(z, (size_t)words, -1, 8, -1, 0, b);
    free(b);
    if (neg) mpz_neg(z, z);
    return expr_bigint_normalize(expr_new_bigint_take(z));
}

static Expr* read_mpfr(Reader* r)
{
#ifdef USE_MPFR
    uint64_t prec, zz, words;
    unsigned k;
    bool neg, ok = true;
    mpfr_t x;
    mpz_t m;
    void* b = NULL;
    int64_t ex = 0;
    if (!get_varint(r, &prec) || !get_byte(r, &k)) return NULL;
    neg = (k & 0x80) != 0;
    k &= 0x7F;
    if (k > MX_FP_NAN || prec < (uint64_t)MPFR_PREC_MIN || prec > (uint64_t)INT32_MAX) {
        bad(r, "a precision is out of range");
        return NULL;
    }
    mpz_init(m);
    if (k == MX_FP_REGULAR) {
        ok = get_varint(r, &zz) && get_varint(r, &words) && (b = get_bytes(r, words, 8, 1)) != NULL;
        if (ok) {
            mpz_import(m, (size_t)words, -1, 8, -1, 0, b);
            ex = mx_unzigzag(zz);
            if (mpz_sgn(m) == 0 || mpz_sizeinbase(m, 2) > prec ||
                ex < -(INT64_C(1) << 62) || ex > (INT64_C(1) << 62))
                ok = bad(r, "an arbitrary-precision number is malformed");
        }
        free(b);
    }
    if (ok && !mth_alloc_ok((int64_t)(prec / 8 + 8), 1, NULL)) ok = fail(r, MX_E_NOMEM, NULL);
    if (!ok) { mpz_clear(m); return NULL; }
    mpfr_init2(x, (mpfr_prec_t)prec);
    switch (k) {
    case MX_FP_ZERO: mpfr_set_zero(x, neg ? -1 : 1); break;
    case MX_FP_INF:  mpfr_set_inf(x, neg ? -1 : 1); break;
    case MX_FP_NAN:  mpfr_set_nan(x); break;
    default:
        if (ex < (int64_t)mpfr_get_emin_min() || ex > (int64_t)mpfr_get_emax_max()) ok = false;
        else {
            mpfr_set_z_2exp(x, m, (mpfr_exp_t)ex, MPFR_RNDN);
            ok = mpfr_regular_p(x) != 0;
        }
        if (neg) mpfr_neg(x, x, MPFR_RNDN);
        break;
    }
    mpz_clear(m);
    if (!ok) {
        mpfr_clear(x);
        bad(r, "an exponent is out of range");
        return NULL;
    }
    return expr_new_mpfr_move(x);
#else
    fail(r, MX_E_TYPE, "arbitrary-precision numbers");
    return NULL;
#endif
}

/* prod(dims) of `rank` positive dimensions read from the stream. */
static bool read_dims(Reader* r, uint64_t rank, uint64_t max_rank, bool zero_ok,
                      int64_t* dims, int64_t* total)
{
    uint64_t i, d;
    *total = 1;
    if (rank < 1 || rank > max_rank) return bad(r, "an array rank is out of range");
    for (i = 0; i < rank; i++) {
        if (!get_varint(r, &d)) return false;
        if (d > (uint64_t)INT64_MAX || (d == 0 && !zero_ok)) return bad(r, "an array dimension is out of range");
        dims[i] = (int64_t)d;
        if (!mth_count_mul(*total, dims[i], total)) return bad(r, "an array is too large");
    }
    return true;
}

/* Tests the exponent bits with no branch in the inner loop, so that it is
 * vectorised: this runs over every element of every packed list read. */
static bool all_finite(const void* b, size_t n, NDType t)
{
    size_t i = 0, k;
    if (t == NDT_FLOAT64 || t == NDT_COMPLEX64) {
        const uint64_t ex = UINT64_C(0x7FF0000000000000);
        const double* d = (const double*)b;
        for (n /= 8; i < n; i = k) {
            uint64_t bad_bits = 0;
            for (k = i; k < n && k < i + 2048; k++) {
                uint64_t u;
                memcpy(&u, d + k, 8);
                bad_bits |= (uint64_t)((u & ex) == ex);
            }
            if (bad_bits) return false;
        }
    } else if (t == NDT_FLOAT32 || t == NDT_COMPLEX32) {
        const uint32_t ex = UINT32_C(0x7F800000);
        const float* f = (const float*)b;
        for (n /= 4; i < n; i = k) {
            uint32_t bad_bits = 0;
            for (k = i; k < n && k < i + 2048; k++) {
                uint32_t u;
                memcpy(&u, f + k, 4);
                bad_bits |= (uint32_t)((u & ex) == ex);
            }
            if (bad_bits) return false;
        }
    }
    return true;
}

static Expr* read_ndarray(Reader* r)
{
    static const NDType types[] = { NDT_FLOAT64, NDT_FLOAT32, NDT_COMPLEX64, NDT_COMPLEX32,
                                    NDT_INT64, NDT_BOOL };
    unsigned tc, pres;
    uint64_t rank;
    int64_t dims[NDARRAY_MAX_RANK], total, i;
    size_t esz;
    NDType t;
    void* b;
    Expr* e;
    if (!get_byte(r, &tc) || !get_byte(r, &pres) || !get_varint(r, &rank)) return NULL;
    if (tc >= sizeof types / sizeof types[0] || pres > 1) { bad(r, "an array type is unknown"); return NULL; }
    if (!read_dims(r, rank, NDARRAY_MAX_RANK, false, dims, &total)) return NULL;
    t = types[tc];
    esz = ndt_elem_size(t);
    b = get_bytes(r, (uint64_t)total, esz,
                  t == NDT_BOOL ? 1 : (t == NDT_FLOAT32 || t == NDT_COMPLEX32) ? 4 : 8);
    if (!b) return NULL;
    if (t == NDT_BOOL)
        for (i = 0; i < total; i++)
            if (((const uint8_t*)b)[i] > 1) { free(b); bad(r, "a truth value is malformed"); return NULL; }
    if (pres && !all_finite(b, (size_t)total * esz, t)) {
        free(b);
        bad(r, "a packed list holds a number that is not finite");
        return NULL;
    }
    e = expr_new_ndarray_raw((int)rank, dims, b, t);
    if (!e) { free(b); return NULL; }
    if (pres) {
        e->data.ndarray.present_as = NDA_HEAD_LIST;
        if (!pack_enabled()) {
            Expr* l = pack_unpack(e);
            expr_free(e);
            e = l;
        }
    }
    return e;
}

/* Pop the top `n` values into a fresh array (ownership moves). */
static Expr** pop_n(Reader* r, size_t n)
{
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    if (!a) { fail(r, MX_E_NOMEM, NULL); return NULL; }
    r->sp -= n;
    if (n) memcpy(a, r->st + r->sp, n * sizeof(Expr*));
    return a;
}

/* Row pointers increase from 0 to nnz; the coordinate tuples of a row are in
 * range and strictly increasing. */
static bool sparse_ok(const SparsePattern* p, int rank, const int64_t* dims)
{
    int64_t i, k;
    int j;
    if (p->rowptr[0] != 0 || p->rowptr[p->nrows] != p->nnz) return false;
    for (i = 0; i < p->nrows; i++)
        if (p->rowptr[i + 1] < p->rowptr[i] || p->rowptr[i + 1] > p->nnz) return false;
    for (i = 0; i < p->nrows; i++)
        for (k = p->rowptr[i]; k < p->rowptr[i + 1]; k++) {
            bool after = k == p->rowptr[i];
            for (j = 0; j < p->width; j++) {
                int64_t c = sp_col(p, k, j);
                if (c < 0 || c >= dims[rank == 1 ? 0 : j + 1]) return false;
                if (!after) {
                    int64_t q = sp_col(p, k - 1, j);
                    if (c < q) return false;
                    after = c > q;
                }
            }
            if (!after) return false;
        }
    return true;
}

static Expr* read_sparse(Reader* r)
{
    uint64_t rank, nnz;
    int64_t dims[SP_MAX_RANK], total, nrows;
    unsigned iw, kind;
    int width;
    size_t boxed;
    void *rows = NULL, *cols = NULL, *vals = NULL;
    SparsePattern* pat;
    SparseArray* sa;
    SpValKind vk;
    Expr* bg;
    if (!get_varint(r, &rank) || !read_dims(r, rank, SP_MAX_RANK, true, dims, &total) ||
        !get_varint(r, &nnz) || !get_byte(r, &iw) || !get_byte(r, &kind)) return NULL;
    width = rank == 1 ? 1 : (int)rank - 1;
    nrows = rank == 1 ? 1 : dims[0];
    if (nnz > (uint64_t)total || nrows == INT64_MAX || kind < MX_EL_I64 || kind > MX_EL_BOXED ||
        iw != (sp_dims_idx32((int)rank, dims) ? 4u : 8u) || nnz > (uint64_t)INT64_MAX / 32) {
        bad(r, "a sparse array is malformed");
        return NULL;
    }
    boxed = kind == MX_EL_BOXED ? (size_t)nnz : 0;
    if (r->sp < boxed + 1) { bad(r, "a node has too few parts"); return NULL; }
    if (!(rows = get_bytes(r, (uint64_t)nrows + 1, 8, 8)) ||
        !(cols = get_bytes(r, nnz * (uint64_t)width, iw, (int)iw)) ||
        (!boxed && !(vals = get_bytes(r, nnz, kind == MX_EL_C128 ? 16 : 8, 8)))) {
        free(rows); free(cols);
        return NULL;
    }
    pat = sp_pattern_new(nrows, (int64_t)nnz, width, iw == 4);
    if (!pat) { free(rows); free(cols); free(vals); fail(r, MX_E_NOMEM, NULL); return NULL; }
    memcpy(pat->rowptr, rows, 8 * ((size_t)nrows + 1));
    if (nnz) memcpy(pat->colidx, cols, (size_t)nnz * (size_t)width * iw);
    free(rows);
    free(cols);
    if (!sparse_ok(pat, (int)rank, dims)) {
        sp_pattern_release(pat);
        free(vals);
        bad(r, "a sparse array is malformed");
        return NULL;
    }
    if (kind == MX_EL_BOXED && !(vals = pop_n(r, boxed))) { sp_pattern_release(pat); return NULL; }
    bg = r->st[--r->sp];
    vk = kind == MX_EL_I64 ? SPV_INT64 : kind == MX_EL_F64 ? SPV_F64 : kind == MX_EL_C128 ? SPV_C128 : SPV_EXPR;
    sa = sp_new((int)rank, dims, bg, pat, vk, vals);
    return sa ? sp_to_expr(sa) : NULL;
}

static Expr* read_llist(Reader* r)
{
    unsigned kind;
    uint64_t n, i;
    LinkedList* ll;
    if (!get_byte(r, &kind) || !get_varint(r, &n)) return NULL;
    if (kind > MX_EL_BOXED || (kind == MX_EL_EMPTY && n) || n > (uint64_t)INT64_MAX) {
        bad(r, "a linked list is malformed");
        return NULL;
    }
    if (kind == MX_EL_BOXED) {
        if (n > r->sp) { bad(r, "a node has too few parts"); return NULL; }
        ll = ll_new();
        r->sp -= (size_t)n;
        for (i = 0; i < n; i++) ll_push_back(ll, r->st[r->sp + (size_t)i]);
    } else if (n == 0) {
        ll = ll_new();
    } else {
        void* b = get_bytes(r, n, kind == MX_EL_C128 ? 16 : 8, 8);
        if (!b) return NULL;
        ll = ll_from_buffer(kind == MX_EL_I64 ? LL_I64 : kind == MX_EL_F64 ? LL_REAL : LL_CPLX,
                            b, (int64_t)n);
        free(b);
    }
    return expr_new_linkedlist(ll);
}

static Expr* read_pvec(Reader* r)
{
    unsigned kind;
    uint64_t n, i;
    PVec* v;
    if (!get_byte(r, &kind) || !get_varint(r, &n)) return NULL;
    if (kind > MX_EL_BOXED || kind == MX_EL_C128 || (kind == MX_EL_EMPTY && n) || n > (uint64_t)INT64_MAX) {
        bad(r, "a persistent vector is malformed");
        return NULL;
    }
    v = NULL;
    if (kind == MX_EL_BOXED) {
        if (n > r->sp) { bad(r, "a node has too few parts"); return NULL; }
        r->sp -= (size_t)n;
        v = pv_new();
        for (i = 0; i < n; i++) v = pv_push(v, r->st[r->sp + (size_t)i]);
    } else if (n == 0) {
        v = pv_new();
    } else {
        void* b = get_bytes(r, n, 8, 8);
        if (!b) return NULL;
        v = pv_new();
        if (kind == MX_EL_I64) for (i = 0; i < n; i++) v = pv_push_i64(v, ((const int64_t*)b)[i]);
        else for (i = 0; i < n; i++) v = pv_push_real(v, ((const double*)b)[i]);
        free(b);
    }
    return expr_new_pvec(v);
}

/* ---- the loop ------------------------------------------------------------ */

static bool sym_node(Reader* r, Expr** e)
{
    uint64_t ix;
    if (!get_varint(r, &ix)) return false;
    if (ix >= r->nsym) return bad(r, "a symbol index is out of range");
    *e = expr_ref(r->sym[ix]);
    return true;
}

static bool read_node(Reader* r)
{
    unsigned op;
    uint64_t n;
    Expr* e = NULL;
    bool def;
    if (!get_byte(r, &op)) return false;
    def = (op & MX_DEF) != 0;
    op &= ~MX_DEF;
    switch (op) {
    case MX_OP_INT:
        if (!get_varint(r, &n)) return false;
        e = expr_new_integer(mx_unzigzag(n));
        break;
    case MX_OP_REAL: {
        uint64_t u;
        double d;
        if (r->end - r->p < 8) return bad(r, "the node stream ends early");
        u = mx_load_le(r->p, 8);
        r->p += 8;
        memcpy(&d, &u, 8);
        e = expr_new_real(d);
        break;
    }
    case MX_OP_SYM:
        if (!sym_node(r, &e)) return false;
        break;
    case MX_OP_STR: {
        char* b;
        if (!get_varint(r, &n)) return false;
        b = (char*)get_bytes(r, n, 1, 1);
        if (!b) return false;
        if (n && memchr(b, 0, (size_t)n)) { free(b); return bad(r, "a string is malformed"); }
        e = expr_new_string_n(b, (size_t)n);
        free(b);
        break;
    }
    case MX_OP_BIG: {
        unsigned neg;
        if (!get_byte(r, &neg)) return false;
        if (neg > 1) return bad(r, "an integer is malformed");
        e = read_big(r, neg != 0);
        break;
    }
    case MX_OP_MPFR:   e = read_mpfr(r); break;
    case MX_OP_ND:     e = read_ndarray(r); break;
    case MX_OP_SPARSE: e = read_sparse(r); break;
    case MX_OP_LLIST:  e = read_llist(r); break;
    case MX_OP_PVEC:   e = read_pvec(r); break;
    case MX_OP_FUN:
    case MX_OP_FUNS: {
        Expr* head = NULL;
        size_t need;
        if (op == MX_OP_FUNS && !sym_node(r, &head)) return false;
        if (!get_varint(r, &n)) { expr_free(head); return false; }
        if (n >= (uint64_t)r->sp + (head ? 1 : 0)) { expr_free(head); return bad(r, "a node has too few parts"); }
        need = (size_t)n;
        if (!head) head = r->st[r->sp - need - 1];
        e = expr_new_function(head, need ? r->st + r->sp - need : NULL, need);
        if (!e) { if (op == MX_OP_FUNS) expr_free(head); return fail(r, MX_E_NOMEM, NULL); }
        r->sp -= need + (op == MX_OP_FUN ? 1 : 0);
        break;
    }
    case MX_OP_COMPILED: {
        CompiledFunction* cf;
        if (r->sp < 1) return bad(r, "a node has too few parts");
        cf = compiled_function_from_parts(r->st[r->sp - 1]);
        if (!cf) return bad(r, "a compiled function is malformed");
        e = expr_new_compiled(cf);
        if (!e) { compiled_function_free(cf); return fail(r, MX_E_NOMEM, NULL); }
        expr_free(r->st[--r->sp]);
        break;
    }
    case MX_OP_REF:
        if (def) return bad(r, "an opcode is unknown");
        if (!get_varint(r, &n)) return false;
        if (n >= r->ndef) return bad(r, "a reference is out of range");
        e = expr_ref(r->def[n]);
        break;
    default:
        return bad(r, "an opcode is unknown");
    }
    if (!e) return fail(r, MX_E_NOMEM, NULL);   /* keeps the first error */
    if (def) {
        if (r->ndef == r->maxdef) { expr_free(e); return bad(r, "there are more shared nodes than declared"); }
        r->def[r->ndef++] = expr_ref(e);
    }
    return push(r, e);
}

/* ---- header, symbols, top level ------------------------------------------ */

/* A name ending in `$<digits>` looks like a Module local: later Modules must
 * not mint it again, or they would bind the symbol of the loaded expression. */
static void note_module_name(const char* s, size_t n, int64_t* top)
{
    size_t i = n;
    int64_t v = 0;
    while (i > 0 && s[i - 1] >= '0' && s[i - 1] <= '9') i--;
    if (i == n || n - i > 15 || i < 2 || s[i - 1] != '$') return;
    for (; i < n; i++) v = 10 * v + (s[i] - '0');
    if (v > *top) *top = v;
}

static bool read_symbols(Reader* r, uint64_t nsyms, int64_t* top)
{
    const uint8_t* p = r->syms;
    const uint8_t* end = p + r->symlen;
    uint64_t i;
    if (nsyms > r->symlen / 3) return bad(r, "the symbol table is malformed");
    r->sym = (Expr**)malloc(((size_t)nsyms + 1) * sizeof(Expr*));
    if (!r->sym) return fail(r, MX_E_NOMEM, NULL);
    for (i = 0; i < nsyms; i++) {
        uint64_t n;
        unsigned flags;
        char small[128];
        char* s = small;
        if (!varint_at(&p, end, &n) || n == 0 || p == end || n > (uint64_t)(end - p) - 1 ||
            (flags = *p++) > 1 || memchr(p, 0, (size_t)n))
            return bad(r, "the symbol table is malformed");
        if (n >= sizeof small && !(s = (char*)malloc((size_t)n + 1))) return fail(r, MX_E_NOMEM, NULL);
        memcpy(s, p, (size_t)n);
        s[n] = '\0';
        p += n;
        if (flags) intern_mark_system(s);
        r->sym[r->nsym] = expr_new_symbol(s);
        note_module_name(s, (size_t)n, top);
        if (s != small) free(s);
        if (!r->sym[r->nsym]) return fail(r, MX_E_NOMEM, NULL);
        r->nsym++;
    }
    return p == end || bad(r, "the symbol table is malformed");
}

/* A whole section in a fresh buffer. */
static uint8_t* load_section(Reader* r, uint64_t n)
{
    uint8_t* b;
    if (n > (uint64_t)INT64_MAX / 2 || !mth_alloc_ok((int64_t)n + 1, 1, NULL) ||
        !(b = (uint8_t*)malloc((size_t)n + 1))) {
        fail(r, MX_E_NOMEM, NULL);
        return NULL;
    }
    if (!get_section(r, b, (size_t)n, 1)) { free(b); return NULL; }
    return b;
}

static bool read_all(Reader* r, int* kind)
{
    uint8_t h[MX_HEADER_LEN];
    uint64_t nsyms, symlen, nodelen, ndefs, left;
    int64_t top = -1;
    size_t k = 0;
    if (r->in->size - r->in->pos < MX_MAGIC_LEN) return fail(r, MX_E_FORMAT, NULL);
    if (!src_get(r, h, MX_MAGIC_LEN)) return false;
    if (memcmp(h, MX_MAGIC, MX_MAGIC_LEN) != 0) return fail(r, MX_E_FORMAT, NULL);
    if (!src_get(r, h + MX_MAGIC_LEN, MX_HEADER_LEN - MX_MAGIC_LEN)) return false;
    if (mx_load_le(h + 8, 2) > MX_MAJOR) return fail(r, MX_E_VERSION, NULL);
    if (mx_hash64(h, 56) != mx_load_le(h + 56, 8)) return bad(r, "its header is damaged");
    *kind = h[12];
    r->codec = h[13];
    if (mx_load_le(h + 8, 2) == 0 || *kind > MX_KIND_DEFS || mx_codec_id(r->codec) < 0)
        return bad(r, "its header is malformed");
    if (r->codec != MX_CODEC_NONE && !pq_codec_available(mx_codec_id(r->codec)))
        return fail(r, MX_E_CODEC, mx_codec_name(r->codec));
    nsyms = mx_load_le(h + 16, 8);
    symlen = mx_load_le(h + 24, 8);
    nodelen = mx_load_le(h + 32, 8);
    r->blob_left = mx_load_le(h + 40, 8);
    ndefs = mx_load_le(h + 48, 8);
    left = r->in->size - r->in->pos;
    /* Uncompressed, the sections cannot be longer than the file. */
    if (r->codec == MX_CODEC_NONE &&
        (symlen > left || nodelen > left - symlen || r->blob_left > left - symlen - nodelen))
        return bad(r, "it is truncated");
    if (ndefs > nodelen) return bad(r, "its header is malformed");

    if (!(r->syms = load_section(r, symlen))) return false;
    r->symlen = (size_t)symlen;
    if (!(r->nodes = load_section(r, nodelen))) return false;
    r->nodelen = (size_t)nodelen;
    if (!read_symbols(r, nsyms, &top)) return false;
    r->maxdef = (size_t)ndefs;
    r->def = (Expr**)malloc((r->maxdef + 1) * sizeof(Expr*));
    if (!r->def) return fail(r, MX_E_NOMEM, NULL);

    r->p = r->nodes;
    r->end = r->nodes + r->nodelen;
    while (r->p != r->end) {
        if ((++k & 0xFFFF) == 0 && sio_should_stop()) return fail(r, MX_E_STOP, NULL);
        if (!read_node(r)) return false;
    }
    if (r->sp != 1 || r->blob_left != 0 || r->ndef != r->maxdef || r->in->pos != r->in->size)
        return bad(r, "its parts do not add up");
    if (top >= 0) module_number_reserve(top);
    return true;
}

Expr* mx_decode(MxSource* in, int* kind, MxError* err)
{
    Reader r;
    Expr* out = NULL;
    size_t i;
    memset(&r, 0, sizeof r);
    err->st = MX_OK;
    err->what = NULL;
    r.in = in;
    r.err = err;
    *kind = MX_KIND_EXPR;
    if (read_all(&r, kind)) out = r.st[--r.sp];
    for (i = r.sp; i-- > 0;) expr_free(r.st[i]);
    for (i = 0; i < r.ndef; i++) expr_free(r.def[i]);
    for (i = 0; i < r.nsym; i++) expr_free(r.sym[i]);
    free(r.st);
    free(r.sym);
    free(r.def);
    free(r.syms);
    free(r.nodes);
    return out;
}
