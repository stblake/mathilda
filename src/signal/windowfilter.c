/* windowfilter.c — MedianFilter and MeanFilter on DATA arrays (Lists and
 * NDArrays; images keep their own operators in imagefilter.c), and
 * WienerFilter.
 *
 * WL semantics, checked against the Wolfram Language: at each position the
 * window is the box of radius r intersected with the array -- it SHRINKS at
 * the edges rather than padding -- so MedianFilter[{1, 5, 2, 8, 3, 9, 4}, 1]
 * is {3, 2, 5, 3, 8, 4, 6.5}: the first window is {1, 5}. The radius is a
 * nonnegative integer or a list, one per level. Any rank.
 *
 * Exact data gives exact answers (a median of an even window is the exact
 * midpoint; a mean is a Rational); machine data runs on buffers: a sorted
 * sliding window for the 1-D median (O(log r + r) per sample, the r a
 * memmove), quickselect for higher ranks, and separable box sums for the mean.
 *
 * WienerFilter[data, r] (WL; the adaptive Wiener filter of scipy.signal.wiener
 * and MATLAB wiener2, but with WL's border): local mean mu and variance s2 over
 * the window of radius r with the border REPLICATED ("Fixed" padding), noise
 * power nu = the mean of the local variances (or the third argument), and
 *     y = mu + max(s2 - nu, 0) / s2 (x - mu)        (y = mu where s2 <= nu).
 */
#include "signal_internal.h"
#include "sig_buf.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "message.h"
#include "ndarray.h"
#include "numeric.h"
#include "sym_names.h"

#define WF_MAX_RANK SIG_MAX_RANK

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Radius spec: an integer r >= 0 (every level) or a list of them, one per
 * level (missing trailing levels get 0). */
static bool parse_radius(const Expr* e, int rank, int64_t* r) {
    for (int i = 0; i < rank; i++) r[i] = 0;
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer < 0) return false;
        for (int i = 0; i < rank; i++) r[i] = e->data.integer;
        return true;
    }
    if (!is_list(e) || (int)e->data.function.arg_count != rank) return false;
    for (int i = 0; i < rank; i++) {
        const Expr* v = e->data.function.args[i];
        if (v->type != EXPR_INTEGER || v->data.integer < 0) return false;
        r[i] = v->data.integer;
    }
    return true;
}

/* ---- the machine kernels ------------------------------------------------ */

/* k-th smallest of v[0..n) (0-based), reordering v (Hoare quickselect). */
static double select_k(double* v, int64_t n, int64_t k) {
    int64_t lo = 0, hi = n - 1;
    while (lo < hi) {
        double piv = v[lo + (hi - lo) / 2];
        int64_t i = lo, j = hi;
        while (i <= j) {
            while (v[i] < piv) i++;
            while (v[j] > piv) j--;
            if (i <= j) { double t = v[i]; v[i] = v[j]; v[j] = t; i++; j--; }
        }
        if (k <= j) hi = j;
        else if (k >= i) lo = i;
        else return v[k];
    }
    return v[k];
}

static double median_of(double* v, int64_t m) {
    if (m % 2) return select_k(v, m, m / 2);
    double a = select_k(v, m, m / 2 - 1);
    /* the upper middle is the minimum of the part above position m/2 - 1 */
    double b = v[m / 2];
    for (int64_t i = m / 2 + 1; i < m; i++) if (v[i] < b) b = v[i];
    return 0.5 * (a + b);
}

/* 1-D sliding median with a shrinking window, one strided line. The window is
 * kept sorted; for a short window a linear scan with in-place shifts beats
 * the binary search and memmove (4x at 11 samples: no call, no mispredicted
 * halving), and the two agree to the bit. */
static void median_line(const double* x, int64_t n, ptrdiff_t sx, int64_t r,
                        double* y, ptrdiff_t sy, double* win) {
    if (2 * r + 1 <= 64) {
        int64_t m = 0, hi = -1;
        for (int64_t i = 0; i < n; i++) {
            if (m == 2 * r + 1 && i + r <= n - 1 && i - r - 1 >= 0) {
                /* a full window sliding by one: x[i-r-1] leaves, x[i+r]
                 * enters. One pass moves only the elements between the two
                 * values' ranks (the remove and the insert below each shift
                 * about half the window); the sorted window is the same. */
                double vout = x[(i - r - 1) * sx], vin = x[(i + r) * sx];
                hi = i + r;
                if (vin != vout) {
                    int64_t p = 0;
                    while (win[p] != vout) p++;
                    if (vin > vout) {
                        while (p + 1 < m && win[p + 1] < vin) { win[p] = win[p + 1]; p++; }
                    } else {
                        while (p > 0 && win[p - 1] > vin) { win[p] = win[p - 1]; p--; }
                    }
                    win[p] = vin;
                }
                y[i * sy] = win[r];
                continue;
            }
            int64_t want_hi = i + r < n - 1 ? i + r : n - 1;
            while (hi < want_hi) {
                hi++;
                double v = x[hi * sx];
                int64_t p = m;
                while (p > 0 && win[p - 1] > v) { win[p] = win[p - 1]; p--; }
                win[p] = v;
                m++;
            }
            int64_t drop = i - r - 1;
            if (drop >= 0) {
                double v = x[drop * sx];
                int64_t p = 0;
                while (win[p] != v) p++;
                for (; p < m - 1; p++) win[p] = win[p + 1];
                m--;
            }
            y[i * sy] = (m % 2) ? win[m / 2] : 0.5 * (win[m / 2 - 1] + win[m / 2]);
        }
        return;
    }
    int64_t m = 0;
    int64_t hi = -1;                           /* last index inserted */
    for (int64_t i = 0; i < n; i++) {
        int64_t want_hi = i + r < n - 1 ? i + r : n - 1;
        while (hi < want_hi) {                 /* insert x[hi+1] */
            hi++;
            double v = x[hi * sx];
            int64_t lo = 0, up = m;
            while (lo < up) { int64_t mid = (lo + up) / 2; if (win[mid] < v) lo = mid + 1; else up = mid; }
            memmove(win + lo + 1, win + lo, (size_t)(m - lo) * sizeof(double));
            win[lo] = v; m++;
        }
        int64_t drop = i - r - 1;              /* remove x[i-r-1] */
        if (drop >= 0) {
            double v = x[drop * sx];
            int64_t lo = 0, up = m;
            while (lo < up) { int64_t mid = (lo + up) / 2; if (win[mid] < v) lo = mid + 1; else up = mid; }
            memmove(win + lo, win + lo + 1, (size_t)(m - lo - 1) * sizeof(double));
            m--;
        }
        y[i * sy] = (m % 2) ? win[m / 2] : 0.5 * (win[m / 2 - 1] + win[m / 2]);
    }
}

/* Row-major strides of dims. */
static void strides_of(int rank, const int64_t* dims, int64_t* st) {
    st[rank - 1] = 1;
    for (int i = rank - 2; i >= 0; i--) st[i] = st[i + 1] * dims[i + 1];
}

/* n-D median: gather each truncated box and quickselect. */
static void median_nd(const double* x, int rank, const int64_t* dims, const int64_t* r,
                      double* y) {
    int64_t st[WF_MAX_RANK], tot = 1, wmax = 1;
    strides_of(rank, dims, st);
    for (int i = 0; i < rank; i++) { tot *= dims[i]; wmax *= (2 * r[i] + 1); }
    double* buf = malloc((size_t)(wmax > 0 ? wmax : 1) * sizeof(double));
    int64_t idx[WF_MAX_RANK] = { 0 }, lo[WF_MAX_RANK], hi[WF_MAX_RANK], cur[WF_MAX_RANK];
    for (int64_t o = 0; o < tot; o++) {
        for (int i = 0; i < rank; i++) {
            lo[i] = idx[i] - r[i] < 0 ? 0 : idx[i] - r[i];
            hi[i] = idx[i] + r[i] > dims[i] - 1 ? dims[i] - 1 : idx[i] + r[i];
            cur[i] = lo[i];
        }
        int64_t m = 0;
        for (;;) {
            int64_t off = 0;
            for (int i = 0; i < rank; i++) off += cur[i] * st[i];
            buf[m++] = x[off];
            int i = rank - 1;
            for (; i >= 0; i--) { if (++cur[i] <= hi[i]) break; cur[i] = lo[i]; }
            if (i < 0) break;
        }
        y[o] = median_of(buf, m);
        for (int i = rank - 1; i >= 0; i--) { if (++idx[i] < dims[i]) break; idx[i] = 0; }
    }
    free(buf);
}

/* Box sums with a shrinking (or, when `fixed`, replicated-border) window
 * along every axis, in place; `cnt` (when non-NULL, for the shrinking form)
 * receives the per-element window size. Real data in `x` (w = 1) or
 * interleaved complex (w = 2). Direct sums, so the rounding is that of a
 * plain left-to-right sum over each window. */
static void box_sum_nd(double* x, int w, int rank, const int64_t* dims, const int64_t* r,
                       bool fixed, double* cnt) {
    int64_t st[WF_MAX_RANK], tot = 1, maxd = 1;
    strides_of(rank, dims, st);
    for (int i = 0; i < rank; i++) { tot *= dims[i]; if (dims[i] > maxd) maxd = dims[i]; }
    double* line = malloc((size_t)maxd * (size_t)w * sizeof(double));
    if (cnt) for (int64_t o = 0; o < tot; o++) cnt[o] = 1.0;
    for (int ax = 0; ax < rank; ax++) {
        int64_t L = dims[ax], s = st[ax], R = r[ax];
        if (R == 0) continue;
        int64_t outer = tot / (L * s);
        for (int64_t a = 0; a < outer; a++)
            for (int64_t b = 0; b < s; b++) {
                int64_t base = a * L * s + b;
                for (int64_t k = 0; k < L; k++)
                    for (int t = 0; t < w; t++) line[w*k + t] = x[w*(base + k*s) + t];
                for (int64_t k = 0; k < L; k++) {
                    for (int t = 0; t < w; t++) {
                        double acc = 0.0;
                        for (int64_t j = k - R; j <= k + R; j++) {
                            int64_t jj = j;
                            if (fixed) jj = j < 0 ? 0 : (j >= L ? L - 1 : j);
                            else if (j < 0 || j >= L) continue;
                            acc += line[w*jj + t];
                        }
                        x[w*(base + k*s) + t] = acc;
                    }
                    if (cnt && !fixed) {
                        int64_t c = (k + R < L - 1 ? k + R : L - 1) - (k - R > 0 ? k - R : 0) + 1;
                        cnt[base + k*s] *= (double)c;
                    }
                }
            }
    }
    free(line);
}

/* The mean over the shrinking window of radius R, real vector: box_sum_nd's
 * sums (each window added in ascending order from 0.0, so the same bits) and
 * its division by the count. The full windows run tap-major over a block, a
 * loop over contiguous samples that vectorises; the box_sum_nd loop did a
 * bounds test per tap and a copy of the line first (3x scipy's
 * uniform_filter1d). */
static void mean_line(const double* x, int64_t n, int64_t R, double* y) {
    int64_t lo = R, hi = n - 1 - R;                  /* full windows: [lo, hi] */
    for (int64_t k = 0; k < n; k++) {
        if (k >= lo && k <= hi) { k = hi; continue; }
        int64_t a = k - R > 0 ? k - R : 0, b = k + R < n - 1 ? k + R : n - 1;
        double acc = 0.0;
        for (int64_t j = a; j <= b; j++) acc += x[j];
        y[k] = acc / (double)(b - a + 1);
    }
    if (lo > hi) return;
    const double c = (double)(2 * R + 1);
    const int64_t B = 2048;
    for (int64_t k0 = lo; k0 <= hi; k0 += B) {
        int64_t k1 = k0 + B - 1 < hi ? k0 + B - 1 : hi;
        double* yb = y + k0;
        const double* xb = x + k0 - R;
        int64_t len = k1 - k0 + 1;
        for (int64_t t = 0; t < len; t++) yb[t] = 0.0 + xb[t];
        for (int64_t j = 1; j <= 2 * R; j++) {
            const double* xs = xb + j;
            for (int64_t t = 0; t < len; t++) yb[t] += xs[t];
        }
        for (int64_t t = 0; t < len; t++) yb[t] /= c;
    }
}

/* ---- the exact path ----------------------------------------------------- */

static Expr* nest_level(Expr** out, int lvl, int rank, const int64_t* dims, size_t* k);

typedef struct { const Expr* e; double v; } XVal;

static int cmp_xval(const void* a, const void* b) {
    double x = ((const XVal*)a)->v, y = ((const XVal*)b)->v;
    return (x > y) - (x < y);
}

static Expr* exact_window(const Expr* const* leaves, int rank, const int64_t* dims,
                          const int64_t* r, bool median) {
    int64_t st[WF_MAX_RANK], tot = 1, wmax = 1;
    strides_of(rank, dims, st);
    for (int i = 0; i < rank; i++) { tot *= dims[i]; wmax *= (2 * r[i] + 1); }
    double* val = malloc((size_t)(tot ? tot : 1) * sizeof(double));
    for (int64_t o = 0; o < tot; o++)
        if (!numeric_machine_value(leaves[o], &val[o])) { free(val); return NULL; }
    XVal* buf = malloc((size_t)(wmax ? wmax : 1) * sizeof(XVal));
    Expr** out = malloc((size_t)(tot ? tot : 1) * sizeof(Expr*));
    int64_t idx[WF_MAX_RANK] = { 0 }, lo[WF_MAX_RANK], hi[WF_MAX_RANK], cur[WF_MAX_RANK];
    for (int64_t o = 0; o < tot; o++) {
        for (int i = 0; i < rank; i++) {
            lo[i] = idx[i] - r[i] < 0 ? 0 : idx[i] - r[i];
            hi[i] = idx[i] + r[i] > dims[i] - 1 ? dims[i] - 1 : idx[i] + r[i];
            cur[i] = lo[i];
        }
        int64_t m = 0;
        for (;;) {
            int64_t off = 0;
            for (int i = 0; i < rank; i++) off += cur[i] * st[i];
            buf[m].e = leaves[off]; buf[m].v = val[off]; m++;
            int i = rank - 1;
            for (; i >= 0; i--) { if (++cur[i] <= hi[i]) break; cur[i] = lo[i]; }
            if (i < 0) break;
        }
        Expr* res;
        if (median) {
            qsort(buf, (size_t)m, sizeof(XVal), cmp_xval);
            if (m % 2) res = expr_copy((Expr*)buf[m / 2].e);
            else {
                Expr* s = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy((Expr*)buf[m/2 - 1].e), expr_copy((Expr*)buf[m/2].e) }, 2);
                res = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Rational),
                                   (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2), s }, 2));
            }
        } else {
            Expr** terms = malloc((size_t)m * sizeof(Expr*));
            for (int64_t k = 0; k < m; k++) terms[k] = expr_copy((Expr*)buf[k].e);
            Expr* s = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)m);
            free(terms);
            res = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Rational),
                               (Expr*[]){ expr_new_integer(1), expr_new_integer(m) }, 2), s }, 2));
        }
        out[o] = res;
        for (int i = rank - 1; i >= 0; i--) { if (++idx[i] < dims[i]) break; idx[i] = 0; }
    }
    free(buf); free(val);
    /* nest */
    size_t k = 0;
    Expr* r0 = nest_level(out, 0, rank, dims, &k);
    free(out);
    return r0;
}

static Expr* nest_level(Expr** out, int lvl, int rank, const int64_t* dims, size_t* k) {
    Expr* L = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)dims[lvl]);
    for (int64_t i = 0; i < dims[lvl]; i++)
        L->data.function.args[i] = (lvl == rank - 1) ? out[(*k)++]
                                                     : nest_level(out, lvl + 1, rank, dims, k);
    return L;
}

/* Collect the leaves of a rectangular exact List; false if any leaf is not
 * an exact real number (Integer, BigInt, Rational). */
static bool exact_leaves(const Expr* e, int lvl, int rank, const int64_t* dims,
                         const Expr** out, size_t* k) {
    if (lvl == rank) {
        if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) { out[(*k)++] = e; return true; }
        if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
            && e->data.function.head->data.symbol.name == SYM_Rational) { out[(*k)++] = e; return true; }
        return false;
    }
    if (!is_list(e) || (int64_t)e->data.function.arg_count != dims[lvl]) return false;
    for (int64_t i = 0; i < dims[lvl]; i++)
        if (!exact_leaves(e->data.function.args[i], lvl + 1, rank, dims, out, k)) return false;
    return true;
}

/* ---- MedianFilter / MeanFilter on data ---------------------------------- */

Expr* sig_data_window_filter(Expr* res, bool median) {
    const char* head = median ? "MedianFilter" : "MeanFilter";
    if (res->data.function.arg_count != 2) return NULL;
    const Expr* data = res->data.function.args[0];
    const Expr* rs = res->data.function.args[1];
    /* exact data first: a List whose every leaf is an exact real */
    if (is_list(data)) {
        int64_t dims[WF_MAX_RANK];
        int rank = 0;
        const Expr* p = data;
        while (is_list(p) && rank < WF_MAX_RANK) {
            dims[rank++] = (int64_t)p->data.function.arg_count;
            if (p->data.function.arg_count == 0) break;
            p = p->data.function.args[0];
        }
        int64_t tot = 1;
        for (int i = 0; i < rank; i++) tot *= dims[i];
        if (rank > 0 && tot > 0) {
            const Expr** leaves = malloc((size_t)tot * sizeof(Expr*));
            size_t k = 0;
            bool ex = exact_leaves(data, 0, rank, dims, leaves, &k) && (int64_t)k == tot;
            if (ex) {
                int64_t r[WF_MAX_RANK];
                Expr* out = NULL;
                if (parse_radius(rs, rank, r))
                    out = exact_window((const Expr* const*)leaves, rank, dims, r, median);
                else if (sig_is_concrete(rs)) {
                    char* s = sig_str(rs);
                    mth_message(head, "bdrad", "%s is not a valid neighborhood range specification.", s);
                    free(s);
                }
                free(leaves);
                return out;
            }
            free(leaves);
        }
    }
    SigBuf xb;
    if (!sig_buf_ingest(data, SIG_ANYRANK | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    int64_t r[WF_MAX_RANK];
    if (!parse_radius(rs, xb.rank, r)) {
        if (sig_is_concrete(rs)) {
            char* s = sig_str(rs);
            mth_message(head, "bdrad", "%s is not a valid neighborhood range specification.", s);
            free(s);
        }
        sig_buf_free(&xb);
        return NULL;
    }
    if (median && xb.cplx) { sig_buf_free(&xb); return NULL; }   /* no order on C */
    size_t tot = (size_t)xb.total, w = xb.cplx ? 2 : 1;
    double* out = malloc(tot * w * sizeof(double));
    if (median) {
        if (xb.rank == 1) {
            double* win = malloc((size_t)(2 * r[0] + 2) * sizeof(double));
            median_line(xb.data, xb.n, 1, r[0], out, 1, win);
            free(win);
        } else {
            median_nd(xb.data, xb.rank, xb.dims, r, out);
        }
    } else if (xb.rank == 1 && w == 1 && r[0] > 0) {
        mean_line(xb.data, xb.n, r[0], out);
    } else {
        double* cnt = malloc(tot * sizeof(double));
        memcpy(out, xb.data, tot * w * sizeof(double));
        box_sum_nd(out, (int)w, xb.rank, xb.dims, r, false, cnt);
        for (size_t o = 0; o < tot; o++)
            for (size_t t = 0; t < w; t++) out[w*o + t] /= cnt[o];
        free(cnt);
    }
    Expr* result = sig_emit(xb.like, xb.rank, xb.dims, out, xb.cplx);
    sig_buf_free(&xb);
    return result;
}

/* Compile delegates for the data forms (the registered builtins also take
 * images, so the A_NDFNV rows call these). */
Expr* sig_median_filter_delegate(Expr* res) { return sig_data_window_filter(res, true); }
Expr* sig_mean_filter_delegate(Expr* res)   { return sig_data_window_filter(res, false); }

/* ---- WienerFilter ------------------------------------------------------- */

Expr* builtin_wiener_filter(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    /* images are not handled here */
    if (!is_list(A[0]) && A[0]->type != EXPR_NDARRAY) return NULL;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_ANYRANK | SIG_NONEMPTY, &xb)) return NULL;
    int64_t r[WF_MAX_RANK];
    if (!parse_radius(A[1], xb.rank, r)) {
        if (sig_is_concrete(A[1])) {
            char* s = sig_str(A[1]);
            mth_message("WienerFilter", "bdrad", "%s is not a valid neighborhood range specification.", s);
            free(s);
        }
        sig_buf_free(&xb);
        return NULL;
    }
    double nu = -1.0;
    if (argc == 3 && (!sig_scalar_real(A[2], &nu) || nu < 0.0)) {
        if (sig_is_concrete(A[2])) {
            char* s = sig_str(A[2]);
            mth_message("WienerFilter", "noise", "The noise power %s is not a nonnegative number.", s);
            free(s);
        }
        sig_buf_free(&xb);
        return NULL;
    }
    size_t tot = (size_t)xb.total;
    double cntw = 1.0;
    for (int i = 0; i < xb.rank; i++) cntw *= (double)(2 * r[i] + 1);
    double* mu = malloc(tot * sizeof(double));
    double* sq = malloc(tot * sizeof(double));
    for (size_t o = 0; o < tot; o++) { mu[o] = xb.data[o]; sq[o] = xb.data[o] * xb.data[o]; }
    box_sum_nd(mu, 1, xb.rank, xb.dims, r, true, NULL);
    box_sum_nd(sq, 1, xb.rank, xb.dims, r, true, NULL);
    double mean_var = 0.0;
    for (size_t o = 0; o < tot; o++) {
        mu[o] /= cntw;
        double v = sq[o] / cntw - mu[o] * mu[o];
        sq[o] = v > 0.0 ? v : 0.0;                 /* the local variance */
        mean_var += sq[o];
    }
    mean_var /= (double)tot;
    if (nu < 0.0) nu = mean_var;
    double* out = malloc(tot * sizeof(double));
    for (size_t o = 0; o < tot; o++) {
        double s2 = sq[o];
        out[o] = (s2 > nu) ? mu[o] + (s2 - nu) / s2 * (xb.data[o] - mu[o]) : mu[o];
    }
    free(mu); free(sq);
    Expr* result = sig_emit(xb.like, xb.rank, xb.dims, out, false);
    sig_buf_free(&xb);
    return result;
}
