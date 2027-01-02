/* resample.c — rate changes.
 *
 *   Downsample[x, n(, k)]        every n-th element from the k-th (default 1)
 *   Upsample[x, n(, k)]          n - 1 zeros after each element; the element
 *                                sits at position k (default 1) of its block
 *       (n and k may be lists, one per level; a scalar applies to
 *        every level of a rectangular array; any element type, exact data
 *        stays exact -- these are structural, not numeric)
 *   PolyphaseFilter[h, x, {p, q}]    upsample by p, FIR filter with h, downsample
 *                                    by q, in one polyphase pass
 *                                    (scipy.signal.upfirdn, MATLAB upfirdn)
 *   RationalResample[x, {p, q}]  resample by p/q with a Kaiser-windowed
 *                                anti-aliasing FIR (scipy.signal.resample_poly)
 *   FourierResample[x, n]        resample to n samples by zero-padding or
 *                                truncating the spectrum
 *                                (scipy.signal.resample, MATLAB interpft)
 *
 * The numeric heads treat a matrix as time x channels.
 */
#include "linkedlist.h"
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_design.h"
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "arithmetic.h"
#include "message.h"
#include "ndarray.h"
#include "options.h"
#include "pack.h"
#include "sym_names.h"

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* ------------------------------------------------------------------------ *
 *  Downsample / Upsample
 * ------------------------------------------------------------------------ */

#define RS_MAX_RANK 16

/* A level held by a List or a LinkedList, its length, and element i (owned). */
static bool is_seq(const Expr* e) { return is_list(e) || e->type == EXPR_LINKEDLIST; }
static int64_t seq_len(const Expr* e) {
    return e->type == EXPR_LINKEDLIST ? ll_length(e->data.llist) : (int64_t)e->data.function.arg_count;
}
static Expr* seq_get(const Expr* e, int64_t i) {
    return e->type == EXPR_LINKEDLIST ? ll_get(e->data.llist, i) : expr_copy(e->data.function.args[i]);
}

/* A level of the answer under construction, in the container of `like`. */
typedef struct { LinkedList* ll; Expr* list; size_t n; } SeqOut;
static SeqOut seq_out(const Expr* like, int64_t n) {
    SeqOut o = { NULL, NULL, 0 };
    if (like->type == EXPR_LINKEDLIST) o.ll = ll_new();
    else o.list = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    return o;
}
static void seq_put(SeqOut* o, Expr* v) {
    if (o->ll) ll_push_back(o->ll, v); else o->list->data.function.args[o->n++] = v;
}
static Expr* seq_done(SeqOut* o) { return o->ll ? expr_new_linkedlist(o->ll) : o->list; }

/* Depth of a rectangular List (as ArrayDepth), and its dims. */
static int list_depth(const Expr* e, int64_t* dims) {
    int r = 0;
    Expr* p = expr_copy((Expr*)e);
    while (is_seq(p) && r < RS_MAX_RANK) {
        dims[r] = seq_len(p);
        if (dims[r++] == 0) break;
        Expr* c = seq_get(p, 0);
        expr_free(p);
        p = c;
    }
    expr_free(p);
    /* verify rectangularity level by level (cheap: compare child counts) */
    return r;
}

static bool rect_check(const Expr* e, int lvl, int rank, const int64_t* dims) {
    if (lvl == rank) return true;
    if (!is_seq(e) || seq_len(e) != dims[lvl]) return false;
    if (lvl + 1 == rank) return true;
    for (int64_t i = 0; i < dims[lvl]; i++) {
        Expr* c = seq_get(e, i);
        bool ok = rect_check(c, lvl + 1, rank, dims);
        expr_free(c);
        if (!ok) return false;
    }
    return true;
}

/* Parse n (and offset) per level: a positive integer, or a list of them of
 * length <= rank (the rest default to 1). */
static bool parse_steps(const Expr* e, int rank, int64_t* out, bool offsets) {
    for (int i = 0; i < rank; i++) out[i] = 1;
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer < 1) return false;
        for (int i = 0; i < rank; i++) out[i] = e->data.integer;
        return true;
    }
    if (!is_list(e) || (int)e->data.function.arg_count > rank) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* v = e->data.function.args[i];
        if (v->type != EXPR_INTEGER || v->data.integer < 1) return false;
        out[i] = v->data.integer;
    }
    (void)offsets;
    return true;
}

static Expr* down_rec(const Expr* e, int lvl, int rank, const int64_t* n, const int64_t* k) {
    if (lvl == rank) return expr_copy((Expr*)e);
    int64_t d = seq_len(e);
    int64_t cnt = (d >= k[lvl]) ? (d - k[lvl]) / n[lvl] + 1 : 0;
    SeqOut o = seq_out(e, cnt);
    for (int64_t j = 0; j < cnt; j++) {
        Expr* c = seq_get(e, k[lvl] - 1 + j * n[lvl]);
        seq_put(&o, down_rec(c, lvl + 1, rank, n, k));
        expr_free(c);
    }
    return seq_done(&o);
}

/* A zero block of the given (upsampled) dims below level lvl. */
static Expr* zero_rec(int lvl, int rank, const int64_t* odims, bool inexact) {
    if (lvl == rank) return inexact ? expr_new_real(0.0) : expr_new_integer(0);
    Expr* L = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)odims[lvl]);
    for (int64_t j = 0; j < odims[lvl]; j++)
        L->data.function.args[j] = zero_rec(lvl + 1, rank, odims, inexact);
    return L;
}

static Expr* up_rec(const Expr* e, int lvl, int rank, const int64_t* n, const int64_t* k,
                    const int64_t* odims, bool inexact) {
    if (lvl == rank) return expr_copy((Expr*)e);
    int64_t d = seq_len(e);
    SeqOut o = seq_out(e, d * n[lvl]);
    for (int64_t i = 0; i < d; i++)
        for (int64_t j = 0; j < n[lvl]; j++) {
            if (j != k[lvl] - 1) { seq_put(&o, zero_rec(lvl + 1, rank, odims, inexact)); continue; }
            Expr* c = seq_get(e, i);
            seq_put(&o, up_rec(c, lvl + 1, rank, n, k, odims, inexact));
            expr_free(c);
        }
    return seq_done(&o);
}

/* Every leaf an approximate number: then Upsample's zero is 0. */
static bool all_inexact(const Expr* e, int lvl, int rank) {
    if (lvl == rank) {
        if (e->type == EXPR_REAL || SIG_IS_MPFR(e)) return true;
        Expr *re, *im;
        return is_complex((Expr*)e, &re, &im) && (re->type == EXPR_REAL || im->type == EXPR_REAL);
    }
    for (int64_t i = 0; i < seq_len(e); i++) {
        Expr* c = seq_get(e, i);
        bool ok = all_inexact(c, lvl + 1, rank);
        expr_free(c);
        if (!ok) return false;
    }
    return true;
}

/* The buffer version of both: an NDArray (or packed List) of any dtype. */
static Expr* nd_updown(const Expr* a, bool up, const int64_t* n, const int64_t* k) {
    int rank = a->data.ndarray.rank;
    const int64_t* dims = a->data.ndarray.dims;
    NDType dt = a->data.ndarray.dtype;
    size_t es = ndt_elem_size(dt);
    int64_t odims[RS_MAX_RANK];
    size_t tot = 1;
    for (int i = 0; i < rank; i++) {
        odims[i] = up ? dims[i] * n[i] : ((dims[i] >= k[i]) ? (dims[i] - k[i]) / n[i] + 1 : 0);
        tot *= (size_t)odims[i];
    }
    unsigned char* out = up ? calloc(tot ? tot : 1, es) : malloc((tot ? tot : 1) * es);
    if (!out) return NULL;
    const unsigned char* src = (const unsigned char*)a->data.ndarray.data;
    if (rank == 1 && (es == 8 || es == 16)) {
        /* a vector: one strided copy of whole elements (the multi-index walk
         * with a per-element memcpy below cost 4x numpy's slice) */
        int64_t n0 = n[0], k0 = k[0] - 1;
        if (es == 8) {
            const uint64_t* s8 = (const uint64_t*)src;
            uint64_t* o8 = (uint64_t*)out;
            if (up) for (int64_t i = 0; i < dims[0]; i++) o8[i * n0 + k0] = s8[i];
            else    for (size_t i = 0; i < tot; i++) o8[i] = s8[k0 + (int64_t)i * n0];
        } else {
            const uint64_t* s8 = (const uint64_t*)src;
            uint64_t* o8 = (uint64_t*)out;
            if (up) for (int64_t i = 0; i < dims[0]; i++) {
                o8[2 * (i * n0 + k0)] = s8[2 * i]; o8[2 * (i * n0 + k0) + 1] = s8[2 * i + 1];
            } else for (size_t i = 0; i < tot; i++) {
                o8[2 * i] = s8[2 * (k0 + (int64_t)i * n0)]; o8[2 * i + 1] = s8[2 * (k0 + (int64_t)i * n0) + 1];
            }
        }
        return expr_new_ndarray_like(a, rank, odims, out, dt);
    }
    /* walk the output (down) or the input (up) with a multi-index */
    int64_t idx[RS_MAX_RANK] = { 0 };
    int64_t istr[RS_MAX_RANK], ostr[RS_MAX_RANK];
    istr[rank-1] = 1; ostr[rank-1] = 1;
    for (int i = rank - 2; i >= 0; i--) { istr[i] = istr[i+1] * dims[i+1]; ostr[i] = ostr[i+1] * odims[i+1]; }
    size_t count = up ? ndarray_size(a) : tot;
    for (size_t c = 0; c < count; c++) {
        int64_t io = 0, oo = 0;
        for (int i = 0; i < rank; i++) {
            if (up) { io += idx[i] * istr[i]; oo += (idx[i] * n[i] + k[i] - 1) * ostr[i]; }
            else    { oo += idx[i] * ostr[i]; io += (k[i] - 1 + idx[i] * n[i]) * istr[i]; }
        }
        memcpy(out + (size_t)oo * es, src + (size_t)io * es, es);
        for (int i = rank - 1; i >= 0; i--) {
            int64_t lim = up ? dims[i] : odims[i];
            if (++idx[i] < lim) break;
            idx[i] = 0;
        }
    }
    return expr_new_ndarray_like(a, rank, odims, out, dt);
}

static Expr* updown(Expr* res, bool up) {
    const char* head = up ? "Upsample" : "Downsample";
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    const Expr* x = A[0];
    int rank;
    int64_t dims[RS_MAX_RANK];
    bool nd = x->type == EXPR_NDARRAY;
    if (nd) {
        rank = x->data.ndarray.rank;
        if (rank > RS_MAX_RANK) return NULL;
        for (int i = 0; i < rank; i++) dims[i] = x->data.ndarray.dims[i];
    } else {
        if (!is_seq(x)) return NULL;
        rank = list_depth(x, dims);
        if (rank == 0) return NULL;
        /* the deepest rectangular depth */
        while (rank > 1 && !rect_check(x, 0, rank, dims)) rank--;
        if (!rect_check(x, 0, rank, dims)) return NULL;
    }
    int64_t n[RS_MAX_RANK], k[RS_MAX_RANK];
    if (!parse_steps(A[1], rank, n, false)) {
        if (!sig_is_concrete(A[1])) return NULL;
        char* s = sig_str(A[1]);
        mth_message(head, "step", "%s is not a positive integer or a list of positive integers.", s);
        free(s);
        return NULL;
    }
    if (argc == 3) {
        if (!parse_steps(A[2], rank, k, true)) {
            if (!sig_is_concrete(A[2])) return NULL;
            char* s = sig_str(A[2]);
            mth_message(head, "offset", "%s is not a positive integer or a list of positive integers.", s);
            free(s);
            return NULL;
        }
        for (int i = 0; i < rank; i++) {
            /* a scalar offset with a list of steps applies per level */
            if (k[i] > n[i]) {
                mth_message(head, "offset", "The offset %lld must be between 1 and the step %lld.",
                            (long long)k[i], (long long)n[i]);
                return NULL;
            }
        }
    } else {
        for (int i = 0; i < rank; i++) k[i] = 1;
    }
    if (nd) {
        Expr* r = nd_updown(x, up, n, k);
        return r ? r : ndarray_delist_and_reeval(res);
    }
    if (!up) return down_rec(x, 0, rank, n, k);
    int64_t odims[RS_MAX_RANK];
    for (int i = 0; i < rank; i++) odims[i] = dims[i] * n[i];
    return up_rec(x, 0, rank, n, k, odims, all_inexact(x, 0, rank));
}

Expr* builtin_downsample(Expr* res) { return updown(res, false); }
Expr* builtin_upsample(Expr* res)   { return updown(res, true); }

/* ------------------------------------------------------------------------ *
 *  PolyphaseFilter (upfirdn)
 * ------------------------------------------------------------------------ */

/* y[j] = sum_k h[k] u[j q - k], u the p-fold upsampled x: only the taps of
 * one polyphase branch touch nonzero samples, so each output costs nh / p
 * multiply-adds. Real h; x real (stride sx doubles). */
static void upfirdn_real(const double* h, int64_t nh, const double* x, int64_t nx, ptrdiff_t sx,
                         int64_t p, int64_t q, double* y, int64_t j0, int64_t ny, int64_t nyfull, ptrdiff_t sy) {
    /* the p polyphase branches g_r[m] = h[r + m p], contiguous, so each output
     * is one branch-free dot product over the clamped tap range (the summation
     * order is the old strided loop's: bit-identical, ~2x faster) */
    double* g = malloc((size_t)(nh > 0 ? nh : 1) * sizeof(double));
    int64_t* off = malloc((size_t)(p + 1) * sizeof(int64_t));
    int64_t* len = malloc((size_t)(p > 0 ? p : 1) * sizeof(int64_t));
    if (!g || !off || !len) {
        free(g); free(off); free(len);
        for (int64_t jj = 0; jj < ny; jj++) {
            int64_t j = j0 + jj;
            if (j < 0 || j >= nyfull) { y[jj * sy] = 0.0; continue; }
            int64_t n0 = j * q, k0 = n0 % p, i = (n0 - k0) / p;
            double acc = 0.0;
            for (int64_t k = k0; k < nh; k += p, i--) {
                if (i < 0) break;
                if (i < nx) acc += h[k] * x[i * sx];
            }
            y[jj * sy] = acc;
        }
        return;
    }
    int64_t pos = 0;
    for (int64_t r = 0; r < p; r++) {
        off[r] = pos;
        int64_t cnt = 0;
        for (int64_t k = r; k < nh; k += p) g[pos + cnt++] = h[k];
        len[r] = cnt;
        pos += cnt;
    }
    /* the phase r = (j q) mod p and i0 = (j q) div p advance by q per output:
     * updated incrementally, two integer divisions per output cost more than
     * a short filter's taps */
    int64_t dq = q / p, rq = q % p;
    int64_t jstart = j0 > 0 ? j0 : 0;
    int64_t r = (jstart * q) % p, i0 = (jstart * q) / p;
    for (int64_t jj = 0; jj < ny; jj++) {
        int64_t j = j0 + jj;
        if (j < 0 || j >= nyfull) { y[jj * sy] = 0.0; continue; }
        if (jj > 0 && j > jstart) {
            r += rq; i0 += dq;
            if (r >= p) { r -= p; i0++; }
        }
        const double* gr = g + off[r];
        int64_t mlo = i0 - (nx - 1) > 0 ? i0 - (nx - 1) : 0;
        int64_t mhi = len[r] - 1 < i0 ? len[r] - 1 : i0;
        double acc = 0.0;
        if (sx == 1) {
            const double* xp = x + i0;
            for (int64_t m = mlo; m <= mhi; m++) acc += gr[m] * xp[-m];
        } else {
            for (int64_t m = mlo; m <= mhi; m++) acc += gr[m] * x[(i0 - m) * sx];
        }
        y[jj * sy] = acc;
    }
    free(g); free(off); free(len);
}

static void upfirdn_cplx(const double* h, int64_t nh, const double* x, int64_t nx,
                         int64_t p, int64_t q, double* y, int64_t ny) {
    for (int64_t j = 0; j < ny; j++) {
        int64_t n0 = j * q, k0 = n0 % p, i = (n0 - k0) / p;
        double ar = 0.0, ai = 0.0;
        for (int64_t k = k0; k < nh; k += p, i--) {
            if (i < 0) break;
            if (i < nx) {
                ar += h[2*k] * x[2*i] - h[2*k+1] * x[2*i+1];
                ai += h[2*k] * x[2*i+1] + h[2*k+1] * x[2*i];
            }
        }
        y[2*j] = ar; y[2*j+1] = ai;
    }
}

static int64_t upfirdn_len(int64_t nh, int64_t nx, int64_t p, int64_t q) {
    return ((nx - 1) * p + nh - 1) / q + 1;
}

/* Run upfirdn over every channel of xb (time x channels); h real or complex
 * (interleaved, hc). Returns the emitted result, or NULL. */
static Expr* upfirdn_run(const double* h, int64_t nh, bool hc, const SigBuf* xb,
                         int64_t p, int64_t q, int64_t keep_from, int64_t keep_n) {
    int64_t nx = xb->n, nch = xb->nch;
    int64_t ny = upfirdn_len(nh, nx, p, q);
    if (keep_n < 0) { keep_from = 0; keep_n = ny; }
    bool cp = hc || xb->cplx;
    size_t w = cp ? 2 : 1;
    double* out = malloc((size_t)((keep_n * nch) != 0 ? keep_n * nch : 1) * w * sizeof(double));
    if (!out) return NULL;
    double *line = NULL, *xl = NULL, *hh = NULL;
    if (!cp) {
        /* only the kept outputs, written in place (stride nch) */
        for (int64_t c = 0; c < nch; c++)
            upfirdn_real(h, nh, xb->data + c, nx, nch, p, q, out + c, keep_from, keep_n, ny, nch);
    } else {
        line = malloc((size_t)(ny > 0 ? ny : 1) * w * sizeof(double));
        xl = malloc((size_t)(nx > 0 ? nx : 1) * 2 * sizeof(double));
        if (!line || !xl) { free(out); free(line); free(xl); return NULL; }
        if (!hc) {
            hh = malloc((size_t)nh * 2 * sizeof(double));
            for (int64_t k = 0; k < nh; k++) { hh[2*k] = h[k]; hh[2*k+1] = 0.0; }
        }
        for (int64_t c = 0; c < nch; c++) {
            for (int64_t i = 0; i < nx; i++) {
                size_t s = (size_t)(i * nch + c);
                xl[2*i] = xb->cplx ? xb->data[2*s] : xb->data[s];
                xl[2*i+1] = xb->cplx ? xb->data[2*s+1] : 0.0;
            }
            upfirdn_cplx(hc ? h : hh, nh, xl, nx, p, q, line, ny);
            for (int64_t j = 0; j < keep_n; j++) {
                int64_t src = keep_from + j;
                size_t d = (size_t)(j * nch + c);
                for (size_t t = 0; t < w; t++)
                    out[w*d + t] = (src >= 0 && src < ny) ? line[w*(size_t)src + t] : 0.0;
            }
        }
    }
    free(line); free(xl); free(hh);
    int64_t dims[2] = { keep_n, nch };
    return sig_emit(xb->like, xb->rank, dims, out, cp);
}

/* {p, q}: two positive integers. */
static bool parse_pq(const Expr* e, int64_t* p, int64_t* q) {
    Expr* own = NULL;
    const Expr* v = sig_list_view(e, &own);
    bool ok = false;
    if (v && v->type == EXPR_NDARRAY && v->data.ndarray.rank == 1 && v->data.ndarray.dims[0] == 2
        && v->data.ndarray.dtype == NDT_INT64) {
        const int64_t* d = (const int64_t*)v->data.ndarray.data;
        *p = d[0]; *q = d[1]; ok = true;
    } else if (is_list(v) && v->data.function.arg_count == 2
               && v->data.function.args[0]->type == EXPR_INTEGER
               && v->data.function.args[1]->type == EXPR_INTEGER) {
        *p = v->data.function.args[0]->data.integer;
        *q = v->data.function.args[1]->data.integer;
        ok = true;
    }
    expr_free(own);
    return ok && *p >= 1 && *q >= 1;
}

static void msg_pq(const char* head, const Expr* e) {
    if (!sig_is_concrete(e)) return;
    char* s = sig_str(e);
    mth_message(head, "rate", "%s is not a pair {p, q} of positive integers.", s);
    free(s);
}

Expr* builtin_polyphase_filter(Expr* res) {
    if (res->data.function.arg_count != 3) return NULL;
    Expr* const* A = res->data.function.args;
    int64_t p, q;
    if (!parse_pq(A[2], &p, &q)) { msg_pq("PolyphaseFilter", A[2]); return NULL; }
    double* h; int64_t nh; bool hc;
    if (!sig_vector_cplx(A[0], &h, &nh, &hc)) return NULL;
    if (nh == 0) {
        free(h);
        mth_message("PolyphaseFilter", "kern", "The filter kernel must be a non-empty vector.");
        return NULL;
    }
    if (!hc) for (int64_t k = 0; k < nh; k++) h[k] = h[2*k];
    SigBuf xb;
    if (!sig_buf_ingest(A[1], SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) {
        free(h); return NULL;
    }
    Expr* r = upfirdn_run(h, nh, hc, &xb, p, q, 0, -1);
    free(h);
    sig_buf_free(&xb);
    return r;
}

/* ------------------------------------------------------------------------ *
 *  RationalResample (resample_poly)
 * ------------------------------------------------------------------------ */

static int64_t gcd64(int64_t a, int64_t b) { while (b) { int64_t t = a % b; a = b; b = t; } return a; }

Expr* builtin_rational_resample(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* const* A = res->data.function.args;
    int64_t up, down;
    if (!parse_pq(A[1], &up, &down)) { msg_pq("RationalResample", A[1]); return NULL; }
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    int64_t g = gcd64(up, down);
    up /= g; down /= g;
    if (up == 1 && down == 1) {
        size_t w = xb.cplx ? 2 : 1;
        size_t tot = (size_t)xb.total * w;
        double* out = malloc((tot ? tot : 1) * sizeof(double));
        memcpy(out, xb.data, tot * sizeof(double));
        Expr* r = sig_emit(xb.like, xb.rank, xb.dims, out, xb.cplx);
        sig_buf_free(&xb);
        return r;
    }
    /* scipy.signal.resample_poly(window=('kaiser', 5.0), padtype='constant') */
    int64_t max_rate = up > down ? up : down;
    double f_c = 1.0 / (double)max_rate;
    int64_t half_len = 10 * max_rate;
    int64_t nh = 2 * half_len + 1;
    double* win = malloc((size_t)nh * sizeof(double));
    double* h0 = malloc((size_t)nh * sizeof(double));
    sig_kaiser(nh, 5.0, true, win);
    double band[2] = { 0.0, f_c };
    sig_firwin_core(nh, band, 1, win, true, h0);
    Expr* r = sig_resample_poly_h(&xb, up, down, h0, nh);
    free(win); free(h0);
    sig_buf_free(&xb);
    return r;
}

/* scipy.signal.resample_poly with a designed filter h0 (nh taps, odd or
 * even): h0 times up, zero-padded so the output is aligned with the input
 * (half_len = (nh - 1)/2 samples of delay removed), padtype 'constant'. */
Expr* sig_resample_poly_h(const SigBuf* xb, int64_t up, int64_t down, const double* h0, int64_t nh) {
    int64_t n_in = xb->n;
    int64_t n_out = n_in * up;
    n_out = n_out / down + ((n_out % down) ? 1 : 0);
    int64_t half_len = (nh - 1) / 2;
    int64_t n_pre_pad = down - half_len % down;
    int64_t n_post_pad = 0;
    int64_t n_pre_remove = (half_len + n_pre_pad) / down;
    while (upfirdn_len(nh + n_pre_pad + n_post_pad, n_in, up, down) < n_out + n_pre_remove)
        n_post_pad++;
    int64_t nH = nh + n_pre_pad + n_post_pad;
    double* H = calloc((size_t)nH, sizeof(double));
    for (int64_t k = 0; k < nh; k++) H[n_pre_pad + k] = h0[k] * (double)up;
    Expr* r = upfirdn_run(H, nH, false, xb, up, down, n_pre_remove, n_out);
    free(H);
    return r;
}

/* ------------------------------------------------------------------------ *
 *  FourierResample (scipy.signal.resample)
 * ------------------------------------------------------------------------ */

Expr* builtin_fourier_resample(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* const* A = res->data.function.args;
    if (A[1]->type != EXPR_INTEGER || A[1]->data.integer < 1) {
        if (!sig_is_concrete(A[1])) return NULL;
        char* s = sig_str(A[1]);
        mth_message("FourierResample", "len", "%s is not a positive integer.", s);
        free(s);
        return NULL;
    }
    int64_t num = A[1]->data.integer;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    int64_t Nx = xb.n, nch = xb.nch;
    bool cp = xb.cplx;
    size_t w = cp ? 2 : 1;
    double* out = malloc((size_t)(num * nch) * w * sizeof(double));
    int64_t N = num < Nx ? num : Nx;
    int64_t nyq = N / 2 + 1;
    double scale = (double)num / (double)Nx;
    if (!cp) {
        int64_t nbx = Nx / 2 + 1, nby = num / 2 + 1;
        double* xl = sig_fft_alloc((size_t)Nx);
        double* X = sig_fft_alloc((size_t)nbx * 2);
        double* Y = sig_fft_alloc((size_t)nby * 2);
        double* yl = sig_fft_alloc((size_t)num);
        for (int64_t c = 0; c < nch; c++) {
            for (int64_t i = 0; i < Nx; i++) xl[i] = xb.data[i * nch + c];
            sig_fft_r2c(xl, X, Nx);
            memset(Y, 0, (size_t)nby * 2 * sizeof(double));
            for (int64_t k = 0; k < nyq && k < nby && k < nbx; k++) { Y[2*k] = X[2*k]; Y[2*k+1] = X[2*k+1]; }
            if (N % 2 == 0) {
                int64_t k = N / 2;
                if (num < Nx) { Y[2*k] *= 2.0; Y[2*k+1] *= 2.0; }
                else if (Nx < num) { Y[2*k] *= 0.5; Y[2*k+1] *= 0.5; }
            }
            sig_fft_c2r(Y, yl, num);
            double s = scale / (double)num;
            for (int64_t i = 0; i < num; i++) out[i * nch + c] = yl[i] * s;
        }
        sig_fft_free(xl); sig_fft_free(X); sig_fft_free(Y); sig_fft_free(yl);
    } else {
        double* X = sig_fft_alloc((size_t)Nx * 2);
        double* Y = sig_fft_alloc((size_t)num * 2);
        for (int64_t c = 0; c < nch; c++) {
            for (int64_t i = 0; i < Nx; i++) {
                X[2*i] = xb.data[2*(i*nch + c)]; X[2*i+1] = xb.data[2*(i*nch + c) + 1];
            }
            sig_fft_c2c(X, Nx, -1);
            memset(Y, 0, (size_t)num * 2 * sizeof(double));
            for (int64_t k = 0; k < nyq; k++) { Y[2*k] = X[2*k]; Y[2*k+1] = X[2*k+1]; }
            if (N > 2)
                for (int64_t k = nyq - N; k < 0; k++) {   /* negative frequencies */
                    Y[2*(num + k)] = X[2*(Nx + k)]; Y[2*(num + k)+1] = X[2*(Nx + k)+1];
                }
            if (N % 2 == 0) {
                if (num < Nx) {
                    /* Fold X's -N/2 bin onto +N/2: with num == N the two are
                     * the same slot of Y (scipy's slice(-N//2, -N//2 + 1)). */
                    int64_t k = N / 2;
                    Y[2*k] += X[2*(Nx - k)]; Y[2*k+1] += X[2*(Nx - k)+1];
                } else if (Nx < num) {
                    int64_t k = N / 2;
                    Y[2*k] *= 0.5; Y[2*k+1] *= 0.5;
                    Y[2*(num - k)] = Y[2*k]; Y[2*(num - k)+1] = Y[2*k+1];
                }
            }
            sig_fft_c2c(Y, num, +1);
            double s = scale / (double)num;
            for (int64_t i = 0; i < num; i++) {
                out[2*(i*nch + c)] = Y[2*i] * s; out[2*(i*nch + c) + 1] = Y[2*i+1] * s;
            }
        }
        sig_fft_free(X); sig_fft_free(Y);
    }
    int64_t dims[2] = { num, nch };
    Expr* r = sig_emit(xb.like, xb.rank, dims, out, cp);
    sig_buf_free(&xb);
    return r;
}
