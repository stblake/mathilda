/* peaks.c — peak finding.
 *
 * The Wolfram Language heads:
 *   FindPeaks[list(, sigma(, s(, t)))]   {{position, value}, ...}: the local
 *       maxima of list after a Gaussian blur of scale sigma (default 1), whose
 *       sharpness -- minus the second difference, of the blurred data -- is at
 *       least s (default 0) and whose value is at least t (default -Infinity).
 *       Positions are those of the ORIGINAL data's maximum under each blurred
 *       peak; a plateau reports its midpoint (possibly a half-integer, as
 *       WL's 5/2). The ends count, reflected (Padding -> "Reflected").
 *   PeakDetect[list(, sigma(, s(, t)))]  1 at each sample of a peak FindPeaks
 *       reports (every sample of a plateau), 0 elsewhere.
 * (Verified against WL: sigma = 0 is exact, including the sharpness cut; WL's
 * blur for sigma > 0 is its own, so a sharpness cut near the boundary may
 * differ.)
 *
 * The scipy.signal heads (new):
 *   SignalPeaks[x, opts]   scipy find_peaks: interior local maxima (a plateau
 *       reports floor((left + right)/2)), filtered by "Height", "Threshold",
 *       "Distance", "Prominence", "Width" (each a minimum or {min, max}),
 *       "PlateauSize", "WindowLength" and "RelativeHeight" (the width level,
 *       0.5), in scipy's order. {{position, value}, ...}, 1-based.
 *   PeakProminences[x, peaks(, wlen)]   {prominences, left bases, right
 *       bases} (scipy peak_prominences; positions 1-based)
 *   PeakWidths[x, peaks(, rel)]         {widths, heights, left, right}
 *       (scipy peak_widths: the interpolated crossings of the level
 *       x[peak] - rel prominence, 1-based)
 *
 * Machine precision for the computations; FindPeaks/PeakDetect keep exact
 * data values exact in what they report.
 */
#include "signal_internal.h"
#include "sig_buf.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "message.h"
#include "options.h"
#include "sym_names.h"

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* ---- the WL heads ------------------------------------------------------------ *
 *
 * WL's FindPeaks finds "peaks that survive Gaussian blurring up to scale
 * sigma": a scale-space construction, reverse-engineered from WL's own
 * answers (each check below is a WL value):
 *   - the blur is Lindeberg's DISCRETE Gaussian, T(n; t) = e^-t I_n(t) with
 *     t = sigma^2 (the sampled Gaussian kills peaks 5-26% early; this kernel
 *     reproduces WL's survival thresholds to the bisection's resolution);
 *   - every local maximum of the data (a plateau at its midpoint) is
 *     followed up the scales by hill-climbing on the blurred data; when two
 *     climb to the same maximum the one nearer it survives;
 *   - sharpness is minus the second difference of the blurred data at the
 *     peak's tracked position at scale sigma_s (default sigma);
 *   - the value threshold compares the blurred value at scale sigma_t
 *     (default 0: the data's own value), inclusively;
 *   - the default sigma is 2/3 (WL's default lies in (0.6622, 0.6691]);
 *   - positions and values are the ORIGINAL peak's; the ends are reflected.
 * WL follows positions continuously, so a sharpness cut can differ from WL's
 * by about 1% at sigma > 0; at sigma = 0 everything is exact. */

/* The discrete Gaussian kernel T(n; t), n = 0..R, normalised (T(0) + 2 sum
 * T(n) = 1), by Miller's backward recurrence for I_n(t). */
static int64_t dgauss(double t, double** kout) {
    if (t <= 1e-14) {
        double* k = malloc(sizeof(double)); k[0] = 1.0; *kout = k; return 0;
    }
    int64_t N = (int64_t)(t + 12.0 * sqrt(t) + 40.0);
    double* I = calloc((size_t)(N + 2), sizeof(double));
    I[N + 1] = 0.0; I[N] = 1e-300;
    for (int64_t n = N; n >= 1; n--) {
        I[n - 1] = I[n + 1] + (2.0 * (double)n / t) * I[n];
        if (I[n - 1] > 1e250) for (int64_t j = n - 1; j <= N; j++) I[j] *= 1e-250;
    }
    double S = I[0];
    for (int64_t n = 1; n <= N; n++) S += 2.0 * I[n];
    int64_t R = 0;
    for (int64_t n = 0; n <= N; n++) { I[n] /= S; if (I[n] > 1e-17) R = n; }
    double* k = malloc((size_t)(R + 1) * sizeof(double));
    memcpy(k, I, (size_t)(R + 1) * sizeof(double));
    free(I);
    *kout = k;
    return R;
}

/* Reflected access (x[-1] = x[1], x[n] = x[n-2]). */
static double at_reflect(const double* x, int64_t n, int64_t i) {
    if (n == 1) return x[0];
    int64_t per = 2 * (n - 1);
    i %= per;
    if (i < 0) i += per;
    return (i < n) ? x[i] : x[per - i];
}

/* b := b convolved with the symmetric kernel k (radius R), reflected ends. */
static void conv_reflect(double* b, int64_t n, const double* k, int64_t R, double* tmp) {
    for (int64_t i = 0; i < n; i++) {
        double acc = k[0] * b[i];
        for (int64_t j = 1; j <= R; j++) acc += k[j] * (at_reflect(b, n, i - j) + at_reflect(b, n, i + j));
        tmp[i] = acc;
    }
    memcpy(b, tmp, (size_t)n * sizeof(double));
}

typedef struct { double lo, hi; double pos2; } Peak;   /* plateau [lo, hi] (0-based) */

/* Local maxima (plateaus as runs) with reflected ends; constant data has none. */
static int64_t local_maxima(const double* b, int64_t n, Peak* out) {
    int64_t np = 0, i = 0;
    while (i < n) {
        int64_t j = i;
        while (j + 1 < n && b[j + 1] == b[i]) j++;
        if (!(i == 0 && j == n - 1)) {
            double right = (j + 1 < n) ? b[j + 1] : (i > 0 ? b[i - 1] : -INFINITY);
            double left = (i > 0) ? b[i - 1] : right;
            if (j == n - 1) right = left;
            if (left < b[i] && right < b[i]) {
                out[np].lo = (double)i; out[np].hi = (double)j; out[np].pos2 = (double)(i + j);
                np++;
            }
        }
        i = j + 1;
    }
    return np;
}

static int64_t climb(const double* b, int64_t n, int64_t i) {
    for (;;) {
        int64_t best = i;
        if (i > 0 && b[i - 1] > b[best]) best = i - 1;
        if (i + 1 < n && b[i + 1] > b[best]) best = i + 1;
        if (best == i) return i;
        i = best;
    }
}

typedef struct {
    double sigma, s, sig_s, t, sig_t;
    bool have_t;
} FPArgs;

/* s or {s, sigma_s}; t or {t, sigma_t}. */
static bool num_or_pair(const Expr* e, double* v, double* sc, bool* have_sc) {
    *have_sc = false;
    if (sig_scalar_real(e, v)) return true;
    Expr* own = NULL;
    const Expr* l = sig_list_view(e, &own);
    bool ok = is_list(l) && l->data.function.arg_count == 2
           && sig_scalar_real(l->data.function.args[0], v) && sig_scalar_real(l->data.function.args[1], sc)
           && *sc >= 0.0;
    if (ok) *have_sc = true;
    expr_free(own);
    return ok;
}

static bool parse_fp_args(Expr* const* A, size_t argc, FPArgs* a) {
    a->sigma = 2.0 / 3.0; a->s = -INFINITY; a->t = -INFINITY; a->have_t = false;
    if (argc >= 2 && (!sig_scalar_real(A[1], &a->sigma) || a->sigma < 0.0)) return false;
    a->sig_s = a->sigma; a->sig_t = 0.0;
    bool h;
    if (argc >= 3) { if (!num_or_pair(A[2], &a->s, &a->sig_s, &h)) return false; }
    if (argc >= 4) {
        if (!num_or_pair(A[3], &a->t, &a->sig_t, &h)) return false;
        a->have_t = true;
    }
    return true;
}

/* The scale-space peaks. Returns the count; out[] holds the original plateaus. */
static int64_t find_peaks_wl(const double* x, int64_t n, const FPArgs* fa, Peak* out) {
    Peak* p0 = malloc((size_t)(n + 1) * sizeof(Peak));
    int64_t np = local_maxima(x, n, p0);
    int64_t* cur = malloc((size_t)(np ? np : 1) * sizeof(int64_t));
    char* alive = malloc((size_t)(np ? np : 1));
    int64_t* pos_s = malloc((size_t)(np ? np : 1) * sizeof(int64_t));
    int64_t* pos_t = malloc((size_t)(np ? np : 1) * sizeof(int64_t));
    double* sharp = malloc((size_t)(np ? np : 1) * sizeof(double));
    double* tval = malloc((size_t)(np ? np : 1) * sizeof(double));
    for (int64_t k = 0; k < np; k++) {
        cur[k] = (int64_t)nearbyint(p0[k].pos2 / 2.0);
        alive[k] = 1; pos_s[k] = cur[k]; pos_t[k] = cur[k];
    }
    double* b = malloc((size_t)(n ? n : 1) * sizeof(double));
    double* tmp = malloc((size_t)(n ? n : 1) * sizeof(double));
    memcpy(b, x, (size_t)n * sizeof(double));
    int64_t* owner = malloc((size_t)(n ? n : 1) * sizeof(int64_t));
    double smax = fa->sigma;
    if (fa->sig_s > smax) smax = fa->sig_s;
    if (fa->have_t && fa->sig_t > smax) smax = fa->sig_t;
    /* the values at scale 0 */
    #define RECORD(SC) do {                                                         \
        for (int64_t k_ = 0; k_ < np; k_++) {                                        \
            if (!alive[k_] && (SC) <= fa->sigma) continue;                           \
            if ((SC) == fa->sig_s) {                                                 \
                int64_t m_ = cur[k_];                                                \
                sharp[k_] = 2.0 * b[m_] - at_reflect(b, n, m_ - 1) - at_reflect(b, n, m_ + 1); \
                if (p0[k_].hi > p0[k_].lo && (SC) == 0.0) {                         \
                    int64_t lo_ = (int64_t)p0[k_].lo, hi_ = (int64_t)p0[k_].hi;     \
                    sharp[k_] = 2.0 * b[lo_] - at_reflect(b, n, lo_ - 1) - at_reflect(b, n, hi_ + 1); \
                }                                                                    \
            }                                                                        \
            if ((SC) == fa->sig_t) tval[k_] = b[cur[k_]];                            \
        }                                                                            \
    } while (0)
    RECORD(0.0);
    if (smax > 0.0) {
        int64_t K = (int64_t)ceil(48.0 * smax) + 16;
        /* the scales: uniform in sigma, plus the exact sig_s / sig_t */
        double prev_t = 0.0;
        double marks[2] = { fa->sig_s, fa->have_t ? fa->sig_t : -1.0 };
        int mi_done[2] = { fa->sig_s <= 0.0, !fa->have_t || fa->sig_t <= 0.0 };
        for (int64_t step = 1; step <= K; step++) {
            double sc = smax * (double)step / (double)K;
            /* never step past a mark: land on it exactly */
            for (int q = 0; q < 2; q++)
                if (!mi_done[q] && marks[q] < sc && marks[q] > smax * (double)(step - 1) / (double)K) sc = marks[q];
            double tt = sc * sc;
            double* k; int64_t R = dgauss(tt - prev_t, &k);
            conv_reflect(b, n, k, R, tmp);
            free(k);
            prev_t = tt;
            /* track the survivors while sc <= sigma */
            if (sc <= fa->sigma + 1e-15) {
                for (int64_t i = 0; i < n; i++) owner[i] = -1;
                for (int64_t q = 0; q < np; q++) {
                    if (!alive[q]) continue;
                    int64_t m = climb(b, n, cur[q]);
                    int64_t o = owner[m];
                    if (o < 0) { owner[m] = q; cur[q] = m; continue; }
                    /* the one nearer the maximum survives */
                    double dq = fabs(p0[q].pos2 / 2.0 - (double)m), dok = fabs(p0[o].pos2 / 2.0 - (double)m);
                    if (dq < dok) { alive[o] = 0; owner[m] = q; cur[q] = m; }
                    else alive[q] = 0;
                }
            } else {
                for (int64_t q = 0; q < np; q++) if (alive[q]) cur[q] = climb(b, n, cur[q]);
            }
            for (int q = 0; q < 2; q++) if (!mi_done[q] && fabs(sc - marks[q]) < 1e-15) mi_done[q] = 1;
            RECORD(sc);
            if (sc != smax * (double)step / (double)K) step--;   /* a mark step: redo this grid point */
        }
    }
    #undef RECORD
    int64_t m = 0;
    for (int64_t q = 0; q < np; q++) {
        if (!alive[q]) continue;
        if (sharp[q] < fa->s) continue;
        if (fa->have_t && tval[q] < fa->t) continue;
        out[m++] = p0[q];
    }
    free(p0); free(cur); free(alive); free(pos_s); free(pos_t); free(sharp); free(tval);
    free(b); free(tmp); free(owner);
    return m;
}

static Expr* fp_common(Expr* res, bool detect) {
    const char* head = detect ? "PeakDetect" : "FindPeaks";
    const Expr* padopt = NULL; const Expr* iopt = NULL;
    const OptEntry ents[2] = { { "Padding", &padopt, NULL }, { "InterpolationOrder", &iopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, head, ents, detect ? 1 : 2, &argc)) return NULL;
    if (argc < 1 || argc > 4) return NULL;
    Expr* const* A = res->data.function.args;
    FPArgs fa;
    if (!parse_fp_args(A, argc, &fa)) return NULL;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t n = xb.n;
    Peak* pk = malloc((size_t)(n + 1) * sizeof(Peak));
    int64_t np = find_peaks_wl(xb.data, n, &fa, pk);
    Expr* r;
    if (detect) {
        int64_t* o = calloc((size_t)n, sizeof(int64_t));
        for (int64_t k = 0; k < np; k++)
            for (int64_t i = (int64_t)pk[k].lo; i <= (int64_t)pk[k].hi; i++) o[i] = 1;
        if (xb.like) r = expr_new_ndarray_like(xb.like, 1, &n, o, NDT_INT64);
        else {
            r = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
            for (int64_t i = 0; i < n; i++) r->data.function.args[i] = expr_new_integer(o[i]);
            free(o);
        }
    } else {
        /* the value: the data's own element (exact data stays exact) */
        r = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)np);
        for (int64_t k = 0; k < np; k++) {
            int64_t p2 = (int64_t)pk[k].pos2 + 2;      /* 2 x the 1-based position */
            Expr* pos = (p2 % 2 == 0) ? expr_new_integer(p2 / 2)
                : eval_and_free(expr_new_function(expr_new_symbol(SYM_Rational),
                                (Expr*[]){ expr_new_integer(p2), expr_new_integer(2) }, 2));
            Expr* val;
            int64_t li = (int64_t)pk[k].lo;
            if (!xb.like && is_list(A[0])) val = expr_copy(A[0]->data.function.args[li]);
            else val = expr_new_real(xb.data[li]);
            r->data.function.args[k] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ pos, val }, 2);
        }
        eval_stamp_list_literal(r);      /* literal pairs: no re-walk */
    }
    free(pk);
    sig_buf_free(&xb);
    return r;
}

Expr* builtin_find_peaks(Expr* res)   { return fp_common(res, false); }
Expr* builtin_peak_detect(Expr* res)  { return fp_common(res, true); }

/* ---- scipy find_peaks and friends ------------------------------------------- */

/* Interior local maxima, scipy _local_maxima_1d: (mid, left, right), 0-based. */
static int64_t scipy_maxima(const double* x, int64_t n, int64_t* mid, int64_t* le, int64_t* re) {
    int64_t m = 0, i = 1, imax = n - 1;
    while (i < imax) {
        if (x[i - 1] < x[i]) {
            int64_t ia = i + 1;
            while (ia < imax && x[ia] == x[i]) ia++;
            if (x[ia] < x[i]) {
                le[m] = i; re[m] = ia - 1; mid[m] = (i + ia - 1) / 2; m++;
                i = ia;
            }
        }
        i++;
    }
    return m;
}

/* scipy _peak_prominences for one peak (0-based), window wlen (<= 1: none). */
static void prominence1(const double* x, int64_t n, int64_t peak, int64_t wlen,
                        double* prom, int64_t* lb, int64_t* rb) {
    int64_t imin = 0, imax = n - 1;
    if (wlen >= 2) {
        imin = peak - wlen / 2; if (imin < 0) imin = 0;
        imax = peak + wlen / 2; if (imax > n - 1) imax = n - 1;
    }
    int64_t i = peak, l = peak;
    double lmin = x[peak];
    while (imin <= i && x[i] <= x[peak]) {
        if (x[i] < lmin) { lmin = x[i]; l = i; }
        i--;
    }
    i = peak;
    int64_t r = peak;
    double rmin = x[peak];
    while (i <= imax && x[i] <= x[peak]) {
        if (x[i] < rmin) { rmin = x[i]; r = i; }
        i++;
    }
    *lb = l; *rb = r;
    *prom = x[peak] - (lmin > rmin ? lmin : rmin);
}

/* scipy _peak_widths for one peak. */
static void width1(const double* x, int64_t peak, double prom, int64_t lb, int64_t rb, double rel,
                   double* w, double* h, double* lip, double* rip) {
    double height = x[peak] - prom * rel;
    int64_t i = peak;
    while (lb < i && height < x[i]) i--;
    double l = (double)i;
    if (x[i] < height) l += (height - x[i]) / (x[i + 1] - x[i]);
    i = peak;
    while (i < rb && height < x[i]) i++;
    double r = (double)i;
    if (x[i] < height) r -= (height - x[i]) / (x[i - 1] - x[i]);
    *w = r - l; *h = height; *lip = l; *rip = r;
}

/* A minimum or {min, max} (None/Automatic: unbounded). */
static bool range_opt(const Expr* v, double* lo, double* hi, bool* given) {
    *lo = -INFINITY; *hi = INFINITY; *given = false;
    if (!v || (v->type == EXPR_SYMBOL && (v->data.symbol.name == SYM_None || v->data.symbol.name == SYM_Automatic)))
        return true;
    *given = true;
    if (sig_scalar_real(v, lo)) return true;
    Expr* own = NULL;
    const Expr* l = sig_list_view(v, &own);
    bool ok = false;
    if (is_list(l) && l->data.function.arg_count == 2) {
        const Expr* a = l->data.function.args[0];
        const Expr* b = l->data.function.args[1];
        bool an = a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_None;
        bool bn = b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_None;
        ok = (an || sig_scalar_real(a, lo)) && (bn || sig_scalar_real(b, hi));
    }
    expr_free(own);
    return ok;
}

/* Sort ord[0..m) ascending by x[pk[ord[k]]], stably (equal heights keep
 * their order of position). */
static void height_sort_stable(int64_t* ord, int64_t m, const double* x, const int64_t* pk) {
    int64_t* tmp = malloc((size_t)(m ? m : 1) * sizeof(int64_t));
    if (!tmp) {                                  /* no memory: the quadratic sort */
        for (int64_t a = 1; a < m; a++) {
            int64_t v = ord[a], b = a - 1;
            while (b >= 0 && x[pk[ord[b]]] > x[pk[v]]) { ord[b + 1] = ord[b]; b--; }
            ord[b + 1] = v;
        }
        return;
    }
    int64_t* src = ord;
    int64_t* dst = tmp;
    for (int64_t w = 1; w < m; w *= 2) {
        for (int64_t lo = 0; lo < m; lo += 2 * w) {
            int64_t mid = lo + w < m ? lo + w : m, hi = lo + 2 * w < m ? lo + 2 * w : m;
            int64_t i = lo, j = mid, k = lo;
            while (i < mid && j < hi)                 /* <= keeps it stable */
                dst[k++] = (x[pk[src[i]]] <= x[pk[src[j]]]) ? src[i++] : src[j++];
            while (i < mid) dst[k++] = src[i++];
            while (j < hi) dst[k++] = src[j++];
        }
        int64_t* t = src; src = dst; dst = t;
    }
    if (src != ord) memcpy(ord, src, (size_t)m * sizeof(int64_t));
    free(tmp);
}

Expr* builtin_signal_peaks(Expr* res) {
    const Expr *o_h = NULL, *o_t = NULL, *o_d = NULL, *o_p = NULL, *o_w = NULL, *o_ps = NULL,
               *o_wl = NULL, *o_rh = NULL;
    const OptEntry ents[8] = {
        { "Height", &o_h, NULL }, { "Threshold", &o_t, NULL }, { "Distance", &o_d, NULL },
        { "Prominence", &o_p, NULL }, { "Width", &o_w, NULL }, { "PlateauSize", &o_ps, NULL },
        { "WindowLength", &o_wl, NULL }, { "RelativeHeight", &o_rh, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "SignalPeaks", ents, 8, &argc)) return NULL;
    if (argc != 1) return NULL;
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1, &xb)) return NULL;
    const double* x = xb.data;
    int64_t n = xb.n;
    double hlo, hhi, tlo, thi, plo, phi, wlo, whi, slo, shi, dist = 0.0, rel = 0.5, wl = -1.0;
    bool gh, gt, gp, gw, gs;
    bool ok = range_opt(o_h, &hlo, &hhi, &gh) && range_opt(o_t, &tlo, &thi, &gt)
           && range_opt(o_p, &plo, &phi, &gp) && range_opt(o_w, &wlo, &whi, &gw)
           && range_opt(o_ps, &slo, &shi, &gs);
    if (ok && o_d && !(o_d->type == EXPR_SYMBOL && (o_d->data.symbol.name == SYM_None || o_d->data.symbol.name == SYM_Automatic)))
        ok = sig_scalar_real(o_d, &dist) && dist >= 1.0;
    if (ok && o_rh && !(o_rh->type == EXPR_SYMBOL && o_rh->data.symbol.name == SYM_Automatic))
        ok = sig_scalar_real(o_rh, &rel) && rel >= 0.0;
    if (ok && o_wl && !(o_wl->type == EXPR_SYMBOL && (o_wl->data.symbol.name == SYM_None || o_wl->data.symbol.name == SYM_Automatic)))
        ok = sig_scalar_real(o_wl, &wl);
    if (!ok) {
        mth_message("SignalPeaks", "optx", "Invalid setting for an option of SignalPeaks.");
        sig_buf_free(&xb);
        return NULL;
    }
    int64_t* pk = malloc((size_t)(n + 1) * sizeof(int64_t));
    int64_t* le = malloc((size_t)(n + 1) * sizeof(int64_t));
    int64_t* re = malloc((size_t)(n + 1) * sizeof(int64_t));
    int64_t m = scipy_maxima(x, n, pk, le, re);
    char* keep = malloc((size_t)(m + 1));
    for (int64_t k = 0; k < m; k++) keep[k] = 1;
    #define IN(v, lo, hi) ((v) >= (lo) && (v) <= (hi))
    if (gs) for (int64_t k = 0; k < m; k++) if (!IN((double)(re[k] - le[k] + 1), slo, shi)) keep[k] = 0;
    if (gh) for (int64_t k = 0; k < m; k++) if (keep[k] && !IN(x[pk[k]], hlo, hhi)) keep[k] = 0;
    if (gt) for (int64_t k = 0; k < m; k++)
        if (keep[k] && !(IN(x[pk[k]] - x[pk[k] - 1], tlo, thi) && IN(x[pk[k]] - x[pk[k] + 1], tlo, thi))) keep[k] = 0;
    /* compact */
    #define COMPACT() do { int64_t j_ = 0; for (int64_t k_ = 0; k_ < m; k_++) if (keep[k_]) { \
        pk[j_] = pk[k_]; le[j_] = le[k_]; re[j_] = re[k_]; keep[j_] = 1; j_++; } m = j_; } while (0)
    COMPACT();
    if (dist > 0.0 && m > 1) {
        int64_t dd = (int64_t)ceil(dist);
        int64_t* ord = malloc((size_t)m * sizeof(int64_t));
        for (int64_t k = 0; k < m; k++) ord[k] = k;
        /* ascending by height, stable: a bottom-up merge sort (the insertion
         * sort it replaces gave the same order in O(m^2): 70 s on 10^6
         * samples, whose 2.4 10^5 peaks are nearly all of similar height) */
        height_sort_stable(ord, m, x, pk);
        for (int64_t q = m - 1; q >= 0; q--) {
            int64_t j = ord[q];
            if (!keep[j]) continue;
            for (int64_t k = j - 1; k >= 0 && pk[j] - pk[k] < dd; k--) keep[k] = 0;
            for (int64_t k = j + 1; k < m && pk[k] - pk[j] < dd; k++) keep[k] = 0;
        }
        free(ord);
        COMPACT();
    }
    if (gp || gw) {
        double* prom = malloc((size_t)(m + 1) * sizeof(double));
        int64_t* lb = malloc((size_t)(m + 1) * sizeof(int64_t));
        int64_t* rb = malloc((size_t)(m + 1) * sizeof(int64_t));
        for (int64_t k = 0; k < m; k++) prominence1(x, n, pk[k], (int64_t)wl, &prom[k], &lb[k], &rb[k]);
        if (gp) for (int64_t k = 0; k < m; k++) if (!IN(prom[k], plo, phi)) keep[k] = 0;
        if (gw) for (int64_t k = 0; k < m; k++) if (keep[k]) {
            double w, h, l, r;
            width1(x, pk[k], prom[k], lb[k], rb[k], rel, &w, &h, &l, &r);
            if (!IN(w, wlo, whi)) keep[k] = 0;
        }
        free(prom); free(lb); free(rb);
        COMPACT();
    }
    #undef IN
    #undef COMPACT
    /* {{position, value}, ...}: integer beside real, so the pairs are boxed
     * (they cannot pack). One List head node, shared by reference, instead of
     * an interned-name lookup per pair. */
    Expr* lh = expr_new_symbol(SYM_List);
    Expr* r = expr_new_function(expr_copy(lh), NULL, (size_t)m);
    for (int64_t k = 0; k < m; k++)
        r->data.function.args[k] = expr_new_function(expr_copy(lh),
            (Expr*[]){ expr_new_integer(pk[k] + 1), expr_new_real(x[pk[k]]) }, 2);
    expr_free(lh);
    free(pk); free(le); free(re); free(keep);
    sig_buf_free(&xb);
    /* a fresh tree of Lists over literals: stamp it, so the evaluator does not
     * re-walk 10^5 pairs (that walk was 90% of SignalPeaks on 10^6 samples) */
    eval_stamp_list_literal(r);
    return r;
}

/* Peaks as 1-based positions -> 0-based; false when any is not an interior
 * sample (scipy requires that). */
static bool peak_positions(const Expr* e, int64_t n, int64_t** out, int64_t* m) {
    double* v; int64_t nv;
    if (!sig_vector_real(e, &v, &nv)) return false;
    int64_t* p = malloc((size_t)(nv ? nv : 1) * sizeof(int64_t));
    for (int64_t k = 0; k < nv; k++) {
        if (v[k] != floor(v[k]) || v[k] < 1.0 || v[k] > (double)n) { free(v); free(p); return false; }
        p[k] = (int64_t)v[k] - 1;
    }
    free(v);
    *out = p; *m = nv;
    return true;
}

Expr* builtin_peak_prominences(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t* pk; int64_t m;
    if (!peak_positions(A[1], xb.n, &pk, &m)) {
        if (sig_is_concrete(A[1]))
            mth_message("PeakProminences", "pos", "The peaks must be positions in the signal.");
        sig_buf_free(&xb);
        return NULL;
    }
    double wl = -1.0;
    if (argc == 3 && !sig_scalar_real(A[2], &wl)) { free(pk); sig_buf_free(&xb); return NULL; }
    double* prom = malloc((size_t)(m ? m : 1) * sizeof(double));
    int64_t* lbs = malloc((size_t)(m ? m : 1) * sizeof(int64_t));
    int64_t* rbs = malloc((size_t)(m ? m : 1) * sizeof(int64_t));
    for (int64_t k = 0; k < m; k++) {
        int64_t lb, rb;
        prominence1(xb.data, xb.n, pk[k], (int64_t)wl, &prom[k], &lb, &rb);
        lbs[k] = lb + 1;
        rbs[k] = rb + 1;
    }
    /* the bases as packed integer vectors: {P, L, R} keeps all three buffers
     * (a List may hold packed arrays, docs/design/packed_arrays.md D3) */
    Expr* P = sig_emit_vec(NULL, m, prom, false);
    Expr* L = sig_emit_int_vec(m, lbs);
    Expr* R = sig_emit_int_vec(m, rbs);
    free(pk);
    sig_buf_free(&xb);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ P, L, R }, 3);
}

Expr* builtin_peak_widths(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t* pk; int64_t m;
    if (!peak_positions(A[1], xb.n, &pk, &m)) {
        if (sig_is_concrete(A[1]))
            mth_message("PeakWidths", "pos", "The peaks must be positions in the signal.");
        sig_buf_free(&xb);
        return NULL;
    }
    double rel = 0.5;
    if (argc == 3 && (!sig_scalar_real(A[2], &rel) || rel < 0.0)) { free(pk); sig_buf_free(&xb); return NULL; }
    double* out = malloc((size_t)(4 * (m ? m : 1)) * sizeof(double));
    for (int64_t k = 0; k < m; k++) {
        double prom; int64_t lb, rb;
        prominence1(xb.data, xb.n, pk[k], -1, &prom, &lb, &rb);
        double w, h, l, r;
        width1(xb.data, pk[k], prom, lb, rb, rel, &w, &h, &l, &r);
        out[k] = w; out[m + k] = h; out[2 * m + k] = l + 1.0; out[3 * m + k] = r + 1.0;
    }
    free(pk);
    int64_t dims[2] = { 4, m };
    Expr* r = (m > 0) ? sig_emit(NULL, 2, dims, out, false)
                      : (free(out), expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                            expr_new_function(expr_new_symbol(SYM_List), NULL, 0),
                            expr_new_function(expr_new_symbol(SYM_List), NULL, 0),
                            expr_new_function(expr_new_symbol(SYM_List), NULL, 0),
                            expr_new_function(expr_new_symbol(SYM_List), NULL, 0) }, 4));
    sig_buf_free(&xb);
    return r;
}
