/* sig_buf.c — machine-buffer ingest and result emission for the signal heads.
 * See sig_buf.h for the contract and the precision policy. */
#include "sig_buf.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "arithmetic.h"   /* is_complex, make_complex */
#include "ndarray.h"      /* is_ndarray, ndt_get, ndarray_size */
#include "numeric.h"      /* numeric_machine_value, numericalize_machine_unplanned */
#include "pack.h"         /* pack_enabled, pack_min_elements */
#include "sym_names.h"
#include "eval.h"
#include "linkedlist.h"   /* LLReader, ll_gather: a LinkedList signal */

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* One leaf as a machine (re, im). Exact and arbitrary-precision numbers are
 * rounded to the nearest double; a closed-form numeric constant (Pi, Sqrt[2])
 * is numericalised. Non-finite values decline: a signal kernel would otherwise
 * propagate a NaN the interpreter never asked for. */
static bool leaf_value(const Expr* e, double* re, double* im, int depth) {
    switch (e->type) {
        case EXPR_INTEGER: *re = (double)e->data.integer; *im = 0.0; return true;
        case EXPR_REAL:    *re = e->data.real; *im = 0.0; return isfinite(*re);
        case EXPR_BIGINT:
            if (!numeric_machine_value(e, re)) return false;
            *im = 0.0; return isfinite(*re);
#ifdef USE_MPFR
        case EXPR_MPFR:
            *re = mpfr_get_d(e->data.mpfr, MPFR_RNDN); *im = 0.0;
            return isfinite(*re);
#endif
        default: break;
    }
    if (depth > 2) return false;
    Expr *r, *i;
    if (is_complex((Expr*)e, &r, &i)) {
        double a, b, t;
        if (!leaf_value(r, &a, &t, depth + 1) || !leaf_value(i, &b, &t, depth + 1)) return false;
        *re = a; *im = b; return true;
    }
    if (numeric_machine_value(e, re)) { *im = 0.0; return isfinite(*re); }   /* Rational */
    if (!expr_is_numeric_quantity(e)) return false;
    Expr* n = numericalize_machine_unplanned(e);
    if (!n) return false;
    bool ok = (n != e) && leaf_value(n, re, im, depth + 1);
    expr_free(n);
    return ok;
}

bool sig_scalar_real(const Expr* e, double* out) {
    double re, im;
    if (!e || !leaf_value(e, &re, &im, 0) || im != 0.0) return false;
    *out = re;
    return true;
}

bool sig_scalar_int(const Expr* e, int64_t* out) {
    if (!e || e->type != EXPR_INTEGER) return false;
    *out = e->data.integer;
    return true;
}

/* Shape of a rectangular nest of Lists, LinkedLists and packed rows: rank and
 * dims, false when deeper than `room` levels. The depth is read down the first
 * element; list_walk then checks every element against it. */
static bool seq_dims(const Expr* e, int room, int* rank, int64_t* dims) {
    *rank = 0;
    if (is_packed_list(e)) {
        if (e->data.ndarray.rank > room) return false;
        for (; *rank < e->data.ndarray.rank; (*rank)++) dims[*rank] = e->data.ndarray.dims[*rank];
        return true;
    }
    bool linked = e->type == EXPR_LINKEDLIST;
    if (!linked && !is_list(e)) return true;
    if (room == 0) return false;
    dims[0] = linked ? ll_length(e->data.llist) : (int64_t)e->data.function.arg_count;
    int sub = 0;
    bool ok = true;
    if (dims[0] > 0) {
        Expr* first = linked ? ll_get(e->data.llist, 0) : e->data.function.args[0];
        ok = seq_dims(first, room - 1, &sub, dims + 1);
        if (linked) expr_free(first);
    }
    *rank = sub + 1;
    return ok;
}
static bool list_dims(const Expr* e, int* rank, int64_t* dims) {
    return seq_dims(e, SIG_MAX_RANK, rank, dims);
}

/* Walk the leaves of a rectangular list in row-major order, checking shape. */
static bool list_walk(const Expr* e, int lvl, int rank, const int64_t* dims,
                      double* re, double** im, size_t total, size_t* k, unsigned flags) {
    if (lvl == rank) {
        if (is_list(e) || e->type == EXPR_LINKEDLIST) return false;
        double a, b;
        if (!leaf_value(e, &a, &b, 0)) return false;
        re[*k] = a;
        if (b != 0.0 || *im) {
            if (!(flags & SIG_COMPLEX)) return false;
            if (!*im) {
                *im = calloc(total ? total : 1, sizeof(double));
                if (!*im) return false;
            }
            (*im)[*k] = b;
        }
        (*k)++;
        return true;
    }
    if (is_packed_list(e)) {                /* a packed row of a LinkedList */
        if (e->data.ndarray.rank != rank - lvl) return false;
        for (int i = lvl; i < rank; i++) if (e->data.ndarray.dims[i - lvl] != dims[i]) return false;
        Expr* l = ndarray_to_nested_list(e);
        bool ok = l && list_walk(l, lvl, rank, dims, re, im, total, k, flags);
        expr_free(l);
        return ok;
    }
    if (e->type == EXPR_LINKEDLIST) {       /* slot by slot, never a List */
        LLReader rd;
        ll_rd_open(e, &rd);
        bool ok = (int64_t)rd.n == dims[lvl];
        for (size_t i = 0; ok && i < rd.n; i++)
            ok = list_walk(ll_rd_at(&rd, i), lvl + 1, rank, dims, re, im, total, k, flags);
        ll_rd_close(&rd);
        return ok;
    }
    if (!is_list(e) || (int64_t)e->data.function.arg_count != dims[lvl]) return false;
    for (int64_t i = 0; i < dims[lvl]; i++)
        if (!list_walk(e->data.function.args[i], lvl + 1, rank, dims, re, im, total, k, flags))
            return false;
    return true;
}

/* True when no element is an inf or a NaN. An integer reduction over the bit
 * patterns, so it vectorises with plain SSE2 (a scalar isfinite() loop with an
 * early exit does not, and cost ~1.5 ms per 10^6 samples, as much as the
 * order-1 recurrence it guarded): (bits & EXP) + 2^52 carries into the sign
 * bit exactly when the exponent field is all ones. Blocks keep the early exit
 * cheap. */
static bool all_finite(const double* d, size_t n) {
    const uint64_t EXP = UINT64_C(0x7ff0000000000000), ONE = UINT64_C(0x0010000000000000);
    for (size_t b = 0; b < n; b += 4096) {
        size_t e = (n - b < 4096) ? n : b + 4096;
        uint64_t bad = 0;
        for (size_t k = b; k < e; k++) {
            uint64_t u;
            memcpy(&u, d + k, sizeof u);
            bad |= (u & EXP) + ONE;
        }
        if (bad >> 63) return false;
    }
    return true;
}

static bool rank_ok(int rank, unsigned flags) {
    if (rank < 1 || rank > SIG_MAX_RANK) return false;
    if (flags & SIG_ANYRANK) return true;
    return (rank == 1 && (flags & SIG_RANK1)) || (rank == 2 && (flags & SIG_RANK2));
}

bool sig_buf_ingest(const Expr* e, unsigned flags, SigBuf* out) {
    memset(out, 0, sizeof *out);
    if (!e) return false;
    bool want_c = (flags & SIG_FORCE_CPLX) != 0;

    if (is_ndarray(e)) {
        int rank = e->data.ndarray.rank;
        if (!rank_ok(rank, flags)) return false;
        NDType dt = e->data.ndarray.dtype;
        bool src_c = ndt_is_complex(dt);
        if (src_c && !(flags & SIG_COMPLEX)) return false;
        size_t tot = 1;
        for (int i = 0; i < rank; i++) { out->dims[i] = e->data.ndarray.dims[i]; tot *= (size_t)out->dims[i]; }
        if ((flags & SIG_NONEMPTY) && tot == 0) return false;
        bool cplx = src_c || want_c;
        out->n = out->dims[0]; out->nch = out->n ? (int64_t)(tot / (size_t)out->n) : 0;
        out->rank = rank; out->total = (int64_t)tot; out->cplx = cplx; out->like = e;
        if ((dt == NDT_FLOAT64 && !cplx) || (dt == NDT_COMPLEX64 && cplx)) {
            out->data = (double*)e->data.ndarray.data;   /* borrowed, zero copy */
            out->owned = false;
        } else {
            double* d = malloc((tot ? tot : 1) * (cplx ? 2 : 1) * sizeof(double));
            if (!d) return false;
            const void* src = e->data.ndarray.data;
            for (size_t k = 0; k < tot; k++) {
                double re, im;
                ndt_get(src, k, dt, &re, &im);
                if (cplx) { d[2*k] = re; d[2*k+1] = im; } else d[k] = re;
            }
            out->data = d; out->owned = true;
        }
        /* A buffer may still hold an inf/NaN (a user-built NDArray); decline it
         * like a List leaf would be declined. */
        if (!all_finite(out->data, tot * (cplx ? 2 : 1))) { sig_buf_free(out); return false; }
        return true;
    }

    bool linked = e->type == EXPR_LINKEDLIST;
    if (linked && !want_c && ll_kind(expr_linkedlist(e)) == LL_REAL) {
        /* machine-real slots: copied as they are */
        int64_t n = ll_length(expr_linkedlist(e));
        if (!rank_ok(1, flags)) return false;
        double* d = malloc((size_t)(n ? n : 1) * sizeof(double));
        if (!d) return false;
        ll_gather(expr_linkedlist(e), 0, n, d);
        if (!all_finite(d, (size_t)n)) { free(d); return false; }
        out->data = d; out->owned = true;
        out->dims[0] = out->n = out->total = n;
        out->nch = n ? 1 : 0; out->rank = 1; out->cplx = false; out->like = e;
        return true;
    }
    if (!is_list(e) && !linked) return false;
    int rank;
    int64_t dims[SIG_MAX_RANK + 1];
    if (!list_dims(e, &rank, dims) || !rank_ok(rank, flags)) return false;
    size_t tot = 1;
    for (int i = 0; i < rank; i++) tot *= (size_t)dims[i];
    if ((flags & SIG_NONEMPTY) && tot == 0) return false;

    double* re = malloc((tot ? tot : 1) * sizeof(double));
    double* im = NULL;
    if (!re) return false;
    size_t k = 0;
    if (!list_walk(e, 0, rank, dims, re, &im, tot, &k, flags) || k != tot) {
        free(re); free(im); return false;
    }
    /* A Complex leaf with a zero imaginary part never reaches the evaluator,
     * so `im` is allocated exactly when the data is complex. */
    bool cplx = (im != NULL) || want_c;
    if (cplx) {
        double* d = malloc((tot ? tot : 1) * 2 * sizeof(double));
        if (!d) { free(re); free(im); return false; }
        for (size_t j = 0; j < tot; j++) { d[2*j] = re[j]; d[2*j+1] = im ? im[j] : 0.0; }
        free(re); free(im);
        re = d;
    }
    out->data = re; out->owned = true;
    for (int i = 0; i < rank; i++) out->dims[i] = dims[i];
    out->n = dims[0]; out->nch = dims[0] ? (int64_t)(tot / (size_t)dims[0]) : 0;
    out->rank = rank; out->total = (int64_t)tot; out->cplx = cplx; out->like = linked ? e : NULL;
    return true;
}

void sig_buf_free(SigBuf* b) {
    if (b && b->owned) free(b->data);
    if (b) memset(b, 0, sizeof *b);
}

bool sig_vector_real(const Expr* e, double** out, int64_t* n) {
    SigBuf b;
    if (!sig_buf_ingest(e, SIG_RANK1, &b)) return false;
    double* d = b.data;
    if (!b.owned) {
        d = malloc((size_t)(b.n ? b.n : 1) * sizeof(double));
        if (!d) return false;
        memcpy(d, b.data, (size_t)b.n * sizeof(double));
    }
    *out = d; *n = b.n;
    return true;
}

bool sig_vector_cplx(const Expr* e, double** out, int64_t* n, bool* is_cplx) {
    SigBuf b;
    if (!sig_buf_ingest(e, SIG_RANK1 | SIG_COMPLEX | SIG_FORCE_CPLX, &b)) return false;
    double* d = b.data;
    if (!b.owned) {
        d = malloc((size_t)(b.n ? b.n : 1) * 2 * sizeof(double));
        if (!d) return false;
        memcpy(d, b.data, (size_t)b.n * 2 * sizeof(double));
    }
    bool any = false;
    for (int64_t k = 0; k < b.n; k++) if (d[2*k+1] != 0.0) { any = true; break; }
    *out = d; *n = b.n; *is_cplx = any;
    return true;
}

const Expr* sig_list_view(const Expr* e, Expr** owned) {
    *owned = NULL;
    if (e && e->type == EXPR_NDARRAY && e->data.ndarray.rank >= 2) {
        Expr* u = ndarray_unpack_top_level(e);
        if (u) { *owned = u; return u; }
    }
    return e;
}

Expr* sig_box(double re, double im, bool cplx) {
    if (!cplx) return expr_new_real(re);
    return make_complex(expr_new_real(re), expr_new_real(im));
}

static Expr* emit_level(const double* buf, bool cplx, int rank, const int64_t* dims,
                        int lvl, size_t* k) {
    Expr* L = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)dims[lvl]);
    for (int64_t i = 0; i < dims[lvl]; i++) {
        if (lvl == rank - 1) {
            size_t j = (*k)++;
            L->data.function.args[i] = sig_box(buf[cplx ? 2*j : j], cplx ? buf[2*j+1] : 0.0, cplx);
        } else {
            L->data.function.args[i] = emit_level(buf, cplx, rank, dims, lvl + 1, k);
        }
    }
    return L;
}

Expr* sig_emit(const Expr* like, int rank, const int64_t* dims, double* buf, bool cplx) {
    if (!buf) return NULL;
    NDType dt = cplx ? NDT_COMPLEX64 : NDT_FLOAT64;
    if (like && like->type == EXPR_NDARRAY)
        return expr_new_ndarray_like(like, rank, dims, buf, dt);

    size_t tot = 1;
    for (int i = 0; i < rank; i++) tot *= (size_t)dims[i];
    bool packs = pack_enabled() && tot > 0 && tot >= pack_min_elements();
    if (like && like->type == EXPR_LINKEDLIST) {
        /* a LinkedList of numbers, or of the rows a List answer would have */
        LinkedList* ll;
        if (rank == 1) {
            ll = ll_from_buffer(cplx ? LL_CPLX : LL_REAL, buf, dims[0]);
        } else {
            size_t row = (dims[0] ? tot / (size_t)dims[0] : 0) * (cplx ? 2 : 1);
            ll = ll_new();
            for (int64_t i = 0; i < dims[0]; i++) {
                double* rb = malloc((row ? row : 1) * sizeof(double));
                memcpy(rb, buf + (size_t)i * row, row * sizeof(double));
                /* a row is packed when the List answer would be packed */
                size_t k = 0;
                Expr* r = packs ? expr_new_ndarray_raw(rank - 1, dims + 1, rb, dt)
                                : emit_level(rb, cplx, rank, dims, 1, &k);
                if (packs) r->data.ndarray.present_as = NDA_HEAD_LIST;
                else free(rb);
                ll_push_back(ll, r);
            }
        }
        free(buf);
        return expr_new_linkedlist(ll);
    }
    if (packs) {
        Expr* e = expr_new_ndarray_raw(rank, dims, buf, dt);
        if (e) e->data.ndarray.present_as = NDA_HEAD_LIST;
        return e;
    }
    /* Below the packing threshold (or with packing off): the ordinary nested
     * List of boxed numbers that the same values would have been anyway. */
    size_t k = 0;
    Expr* L = emit_level(buf, cplx, rank, dims, 0, &k);
    free(buf);
    return L;
}

Expr* sig_emit_int_vec(int64_t n, int64_t* buf) {
    if (!buf) return NULL;
    if (n > 0 && pack_enabled() && (size_t)n >= pack_min_elements()) {
        int64_t dims[1] = { n };
        Expr* e = expr_new_ndarray_raw(1, dims, buf, NDT_INT64);
        if (e) { e->data.ndarray.present_as = NDA_HEAD_LIST; return e; }
    }
    Expr* L = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    for (int64_t i = 0; i < n; i++) L->data.function.args[i] = expr_new_integer(buf[i]);
    free(buf);
    eval_stamp_list_literal(L);
    return L;
}

Expr* sig_emit_vec(const Expr* like, int64_t n, double* buf, bool cplx) {
    int64_t dims[1] = { n };
    return sig_emit(like, 1, dims, buf, cplx);
}
