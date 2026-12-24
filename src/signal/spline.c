/* spline.c — B-spline signal filters (scipy.signal's spline filters).
 *
 *   SplineFilterCoefficients[x, "Cubic" | "Quadratic" | {"Cubic", lambda}]
 *       (new; scipy cspline1d / qspline1d, and cspline2d / qspline2d for a
 *       matrix) the B-spline coefficients of the data under mirror-symmetric
 *       boundary conditions; lambda > 0 smooths (cubic only).
 *   SplineFilterEvaluate[c, xs, "Cubic" | "Quadratic" | {kind, dx, x0}]
 *       (new; cspline1d_eval / qspline1d_eval) the spline with coefficients c
 *       (knots x0 + k dx) at xs, mirrored outside the knots.
 *   SplineSmoothingFilter[m(, lambda)]   (new; scipy spline_filter) the
 *       smoothing-spline filter of a matrix, lambda default 5: cspline2d, then
 *       [1, 4, 1]/6 along both levels with half-sample symmetric edges (scipy
 *       rounds the [1, 4, 1]/6 to single precision; these are exact).
 *   SymmetricRecurrenceFilter[x, {"FirstOrder", c0, z1} | {"SecondOrder", r, w}]
 *       (new; symiirorder1 / symiirorder2) the zero-phase cascade of a causal
 *       and an anticausal first- or second-order section, mirror-symmetric
 *       boundaries summed to Tolerance (default 1e-11, scipy's C default for
 *       doubles; cspline2d / qspline2d use 1e-6).
 *   GaussianSpline[x, n]   (new; gauss_spline) the Gaussian approximation
 *       Sqrt[6/((n + 1) Pi)] E^(-6 x^2/(n + 1)) to the order-n B-spline;
 *       Listable, exact for exact input, a machine kernel otherwise.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_iirdesign.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "attr.h"
#include "eval.h"
#include "message.h"
#include "ndarray.h"
#include "options.h"
#include "parse.h"
#include "symtab.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- 1-D coefficients (scipy _cubic_coeff / _quadratic_coeff) -------------- */

static void first_order_coeff(const double* x, int64_t K, double zi, double gain, double* out) {
    if (K < 1) return;
    double S = 0.0, pw = 1.0;
    for (int64_t k = 0; k < K; k++) { S += pw * x[k]; pw *= zi; }
    if (K == 1) {
        double yplus = x[0] + zi * S;
        out[0] = zi / (zi - 1.0) * yplus * gain;
        return;
    }
    double* yp = calloc((size_t)K, sizeof(double));
    /* lfilter([1], [1, -zi], x, zi = lfiltic(...) = zi S) */
    double z = zi * S;
    for (int64_t n = 0; n < K; n++) { double y = x[n] + z; z = zi * y; yp[n] = y; }
    double last = zi / (zi - 1.0) * yp[K - 1];
    /* lfilter([-zi], [1, -zi], yp[K-2::-1], zi = zi last) */
    z = zi * last;
    for (int64_t n = 0; n < K - 1; n++) {
        double y = -zi * yp[K - 2 - n] + z;
        z = zi * y;
        out[K - 2 - n] = y;
    }
    out[K - 1] = last;
    for (int64_t n = 0; n < K; n++) out[n] *= gain;
    free(yp);
}

/* ---- smoothing cubic (scipy _cubic_smooth_coeff) ------------------------------ */

static void coeff_smooth(double lam, double* rho, double* omeg) {
    double xi = 1.0 - 96.0 * lam + 24.0 * lam * sqrt(3.0 + 144.0 * lam);
    *omeg = atan2(sqrt(144.0 * lam - 1.0), sqrt(xi));
    double r = (24.0 * lam - 1.0 - sqrt(xi)) / (24.0 * lam);
    *rho = r * sqrt((48.0 * lam + 24.0 * lam * sqrt(3.0 + 144.0 * lam)) / xi);
}

static double hc(double k, double cs, double rho, double om) {
    return k > -1 ? cs / sin(om) * pow(rho, k) * sin(om * (k + 1.0)) : 0.0;
}
static double hs(double k, double cs, double rho, double om) {
    double c0 = cs * cs * (1.0 + rho * rho) / (1.0 - rho * rho) / (1.0 - 2.0 * rho * rho * cos(2.0 * om) + pow(rho, 4.0));
    double gamma = (1.0 - rho * rho) / (1.0 + rho * rho) / tan(om);
    double ak = fabs(k);
    return c0 * pow(rho, ak) * (cos(om * ak) + gamma * sin(om * ak));
}

static bool cubic_smooth(const double* x, int64_t K, double lam, double* out) {
    if (K < 3) return false;
    double rho, om;
    coeff_smooth(lam, &rho, &om);
    double cs = 1.0 - 2.0 * rho * cos(om) + rho * rho;
    double a1 = -2.0 * rho * cos(om), a2 = rho * rho;
    double zi2 = hc(0, cs, rho, om) * x[0], zi1 = hc(0, cs, rho, om) * x[0] + hc(1, cs, rho, om) * x[1];
    double s2 = 0.0, s1 = 0.0;
    for (int64_t k = 0; k < K; k++) {
        s2 += hc((double)k + 1.0, cs, rho, om) * x[k];
        s1 += hc((double)k + 2.0, cs, rho, om) * x[k];
    }
    zi2 += s2; zi1 += s1;
    double sos[6] = { cs, 0.0, 0.0, 1.0, a1, a2 };
    double z[2] = { -(a1 * zi1 + a2 * zi2), -(a2 * zi1) };
    double* yp = malloc((size_t)K * sizeof(double));
    yp[0] = zi2; yp[1] = zi1;
    for (int64_t n = 2; n < K; n++) yp[n] = x[n];
    sig_sosfilt(sos, 1, yp + 2, K - 2, 1, z);
    /* backward */
    double b2 = 0.0, b1 = 0.0;
    for (int64_t k = 0; k < K; k++) {
        double xr = x[K - 1 - k];
        b2 += (hs((double)k, cs, rho, om) + hs((double)k + 1.0, cs, rho, om)) * xr;
        b1 += (hs((double)k - 1.0, cs, rho, om) + hs((double)k + 2.0, cs, rho, om)) * xr;
    }
    z[0] = -(a1 * b1 + a2 * b2);
    z[1] = -(a2 * b1);
    double* yb = malloc((size_t)(K - 2) * sizeof(double));
    for (int64_t n = 0; n < K - 2; n++) yb[n] = yp[K - 3 - n];
    sig_sosfilt(sos, 1, yb, K - 2, 1, z);
    for (int64_t n = 0; n < K - 2; n++) out[n] = yb[K - 3 - n];
    out[K - 2] = b1;
    out[K - 1] = b2;
    free(yp); free(yb);
    return true;
}

/* ---- symiirorder1 / symiirorder2 (scipy, with the C initial conditions) ------- */

/* mirror-symmetric initial value x0 + sum z1^(k+1) x[k], summed until
 * |z1^k|^2 <= precision^2; false when the sum does not converge in N terms */
static bool sym1_ic(const double* x, ptrdiff_t st, int64_t N, double z1, double prec, double* y0) {
    double acc = x[0], pw = 1.0;
    int64_t k = 0;
    double p2 = prec * prec, err;
    do {
        pw *= z1;
        acc += pw * x[k * st];
        err = pw * pw;
        k++;
    } while (err > p2 && k < N);
    if (k >= N) return false;
    *y0 = acc;
    return true;
}

static bool symiir1_line(double* x, ptrdiff_t st, int64_t N, double c0, double z1, double prec) {
    double y0;
    if (!sym1_ic(x, st, N, z1, prec, &y0)) return false;
    double* y1 = malloc((size_t)N * sizeof(double));
    y1[0] = y0;
    double z = y0 * z1;
    for (int64_t n = 1; n < N; n++) { double y = x[n * st] + z; z = z1 * y; y1[n] = y; }
    double last = -c0 / (z1 - 1.0) * y1[N - 1];
    z = last * z1;
    x[(N - 1) * st] = last;
    for (int64_t n = N - 2; n >= 0; n--) { double y = c0 * y1[n] + z; z = z1 * y; x[n * st] = y; }
    free(y1);
    return true;
}

/* the C _hc / _hs of scipy's _splinemodule (integer k; _hs takes r^2) */
static double c_hc(int64_t k, double cs, double r, double om) {
    if (k < 0) return 0.0;
    if (om == 0.0) return cs * pow(r, (double)k) * (double)(k + 1);
    if (om == M_PI) return cs * pow(r, (double)k) * (double)(k + 1) * (double)(1 - 2 * (k % 2));
    return cs * pow(r, (double)k) * sin(om * (double)(k + 1)) / sin(om);
}
static double c_hs(int64_t k, double cs, double rsq, double om) {
    double cssq = cs * cs;
    k = k < 0 ? -k : k;
    double rsupk = pow(rsq, (double)k / 2.0);
    if (om == 0.0) {
        double c0 = (1 + rsq) / ((1 - rsq) * (1 - rsq) * (1 - rsq)) * cssq;
        double gamma = (1 - rsq) / (1 + rsq);
        return c0 * rsupk * (1 + gamma * (double)k);
    }
    if (om == M_PI) {
        double c0 = (1 + rsq) / ((1 - rsq) * (1 - rsq) * (1 - rsq)) * cssq;
        double gamma = (1 - rsq) / (1 + rsq) * (double)(1 - 2 * (k % 2));
        return c0 * rsupk * (1 + gamma * (double)k);
    }
    double c0 = cssq * (1.0 + rsq) / (1.0 - rsq) / (1 - 2 * rsq * cos(2 * om) + rsq * rsq);
    double gamma = (1.0 - rsq) / (1.0 + rsq) / tan(om);
    return c0 * rsupk * (cos(om * (double)k) + gamma * sin(om * (double)k));
}

static bool symiir2_line(double* x, ptrdiff_t st, int64_t N, double r, double om, double prec) {
    if (N < 3) return false;
    double rsq = r * r, cs = 1 - 2 * r * cos(om) + rsq;
    double p2 = prec * prec, diff;
    int64_t k;
    /* forward initial conditions */
    double f0 = c_hc(0, cs, r, om) * x[0];
    k = 0;
    do { diff = c_hc(k + 1, cs, r, om); f0 += diff * x[k * st]; k++; } while (diff * diff > p2 && k < N);
    if (k >= N) return false;
    double f1 = c_hc(0, cs, r, om) * x[st] + c_hc(1, cs, r, om) * x[0];
    k = 0;
    do { diff = c_hc(k + 2, cs, r, om); f1 += diff * x[k * st]; k++; } while (diff * diff > p2 && k < N);
    if (k >= N) return false;
    /* backward initial conditions: scipy compares diff^2 with the precision
     * itself here (the forward sums use its square), so these stop earlier */
    double g0 = 0.0, g1 = 0.0;
    k = 0;
    do { diff = c_hs(k, cs, rsq, om) + c_hs(k + 1, cs, rsq, om); g0 += diff * x[(N - 1 - k) * st]; k++; }
    while (diff * diff > prec && k < N);
    if (k >= N) return false;
    k = 0;
    do { diff = c_hs(k - 1, cs, rsq, om) + c_hs(k + 2, cs, rsq, om); g1 += diff * x[(N - 1 - k) * st]; k++; }
    while (diff * diff > prec && k < N);
    if (k >= N) return false;
    double a2 = 2 * r * cos(om), a3 = -rsq;
    double sos[6] = { cs, 0.0, 0.0, 1.0, -a2, -a3 };
    double* yf = malloc((size_t)N * sizeof(double));
    yf[0] = f0; yf[1] = f1;
    for (int64_t n = 2; n < N; n++) yf[n] = x[n * st];
    double z[2] = { a3 * f0 + a2 * f1, a3 * f1 };
    sig_sosfilt(sos, 1, yf + 2, N - 2, 1, z);
    /* backward over yf[N-3 .. 0] */
    double* yb = malloc((size_t)(N - 2) * sizeof(double));
    for (int64_t n = 0; n < N - 2; n++) yb[n] = yf[N - 3 - n];
    z[0] = a3 * g0 + a2 * g1;
    z[1] = a3 * g1;
    sig_sosfilt(sos, 1, yb, N - 2, 1, z);
    for (int64_t n = 0; n < N - 2; n++) x[n * st] = yb[N - 3 - n];
    x[(N - 2) * st] = g1;
    x[(N - 1) * st] = g0;
    free(yf); free(yb);
    return true;
}

/* ---- heads ------------------------------------------------------------------------ */

static bool kind_of(const Expr* s, int* cubic, double* lam, double* dx, double* x0, bool eval) {
    *lam = 0.0; *dx = 1.0; *x0 = 0.0;
    const Expr* name = s;
    size_t na = 0;
    Expr* const* a = NULL;
    if (s->type == EXPR_FUNCTION && s->data.function.head->type == EXPR_SYMBOL
        && s->data.function.head->data.symbol.name == SYM_List && s->data.function.arg_count >= 1) {
        name = s->data.function.args[0];
        na = s->data.function.arg_count - 1;
        a = s->data.function.args + 1;
    }
    if (name->type != EXPR_STRING) return false;
    if (strcmp(name->data.string, "Cubic") == 0) *cubic = 1;
    else if (strcmp(name->data.string, "Quadratic") == 0) *cubic = 0;
    else return false;
    if (!eval) {
        if (na > 1) return false;
        if (na == 1 && (!sig_scalar_real(a[0], lam) || *lam < 0.0)) return false;
        if (!*cubic && *lam != 0.0) return false;
        return true;
    }
    if (na >= 1 && (!sig_scalar_real(a[0], dx) || !(*dx > 0.0))) return false;
    if (na >= 2 && !sig_scalar_real(a[1], x0)) return false;
    return na <= 2;
}

static void msg_kind(const char* head, const Expr* s) {
    if (!sig_is_concrete(s)) return;
    char* t = sig_str(s);
    mth_message(head, "kind", "%s is not a valid spline specification.", t);
    free(t);
}

Expr* builtin_spline_filter_coefficients(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    int cubic;
    double lam, dx, x0;
    if (!kind_of(res->data.function.args[1], &cubic, &lam, &dx, &x0, false)) {
        msg_kind("SplineFilterCoefficients", res->data.function.args[1]);
        return NULL;
    }
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_RANK2 | SIG_NONEMPTY, &xb)) return NULL;
    double* out = malloc((size_t)xb.total * sizeof(double));
    bool ok = true;
    if (xb.rank == 1) {
        /* a smoothing lambda at or below 1/144 has no damped-oscillation
         * factorisation (its square roots go negative): it gives the
         * interpolating coefficients, as the matrix path (cspline2d) does */
        if (cubic && lam > 1.0 / 144.0) ok = cubic_smooth(xb.data, xb.n, lam, out);
        else first_order_coeff(xb.data, xb.n, cubic ? -2.0 + sqrt(3.0) : -3.0 + 2.0 * sqrt(2.0),
                               cubic ? 6.0 : 8.0, out);
    } else {
        /* cspline2d / qspline2d: along the rows, then the columns */
        memcpy(out, xb.data, (size_t)xb.total * sizeof(double));
        int64_t R = xb.dims[0], C = xb.dims[1];
        if (cubic && lam > 1.0 / 144.0) {
            double tmp = sqrt(3.0 + 144.0 * lam);
            double xi = 1.0 - 96.0 * lam + 24.0 * lam * tmp;
            double om = atan(sqrt((144.0 * lam - 1.0) / xi));
            double tmp2 = sqrt(xi);
            double r = (24.0 * lam - 1.0 - tmp2) / (24.0 * lam) * sqrt(48.0 * lam + 24.0 * lam * tmp) / tmp2;
            for (int64_t i = 0; ok && i < R; i++) ok = symiir2_line(out + i * C, 1, C, r, om, 1e-6);
            for (int64_t j = 0; ok && j < C; j++) ok = symiir2_line(out + j, C, R, r, om, 1e-6);
        } else {
            double r = cubic ? -2.0 + sqrt(3.0) : -3.0 + 2.0 * sqrt(2.0);
            double c0 = -r * (cubic ? 6.0 : 8.0);
            for (int64_t i = 0; ok && i < R; i++) ok = symiir1_line(out + i * C, 1, C, c0, r, 1e-6);
            for (int64_t j = 0; ok && j < C; j++) ok = symiir1_line(out + j, C, R, c0, r, 1e-6);
        }
    }
    if (!ok) {
        mth_message("SplineFilterCoefficients", "conv",
                    "The data are too short for the mirror-symmetric boundary sums to converge.");
        free(out);
        sig_buf_free(&xb);
        return NULL;
    }
    Expr* r = sig_emit(xb.like, xb.rank, xb.dims, out, false);
    sig_buf_free(&xb);
    return r;
}

static double bspline3(double t) {
    t = fabs(t);
    if (t < 1.0) return 2.0 / 3.0 - t * t + t * t * t / 2.0;
    if (t < 2.0) { double u = 2.0 - t; return u * u * u / 6.0; }
    return 0.0;
}
static double bspline2(double t) {
    t = fabs(t);
    if (t < 0.5) return 0.75 - t * t;
    if (t < 1.5) { double u = t - 1.5; return u * u / 2.0; }
    return 0.0;
}

static double spline_eval1(const double* c, int64_t N, double x, int cubic) {
    if (x < 0) x = -x;
    if (x > (double)(N - 1)) x = 2.0 * (double)(N - 1) - x;
    if (x < 0 || x > (double)(N - 1)) {
        /* still outside (a very short spline): keep mirroring */
        double per = 2.0 * (double)(N - 1);
        if (per <= 0) return c[0] * (cubic ? bspline3(x) : bspline2(x));
        x = fmod(fabs(x), per);
        if (x > (double)(N - 1)) x = per - x;
    }
    double acc = 0.0;
    if (cubic) {
        int64_t jl = (int64_t)floor(x - 2.0) + 1;
        for (int i = 0; i < 4; i++) {
            int64_t j = jl + i, ij = j < 0 ? 0 : (j > N - 1 ? N - 1 : j);
            acc += c[ij] * bspline3(x - (double)j);
        }
    } else {
        int64_t jl = (int64_t)floor(x - 1.5) + 1;
        for (int i = 0; i < 3; i++) {
            int64_t j = jl + i, ij = j < 0 ? 0 : (j > N - 1 ? N - 1 : j);
            acc += c[ij] * bspline2(x - (double)j);
        }
    }
    return acc;
}

Expr* builtin_spline_filter_evaluate(Expr* res) {
    if (res->data.function.arg_count != 3) return NULL;
    int cubic;
    double lam, dx, x0;
    if (!kind_of(res->data.function.args[2], &cubic, &lam, &dx, &x0, true)) {
        msg_kind("SplineFilterEvaluate", res->data.function.args[2]);
        return NULL;
    }
    SigBuf cb, xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_NONEMPTY, &cb)) return NULL;
    if (!sig_buf_ingest(res->data.function.args[1], SIG_RANK1, &xb)) { sig_buf_free(&cb); return NULL; }
    double* out = malloc((size_t)(xb.n > 0 ? xb.n : 1) * sizeof(double));
    for (int64_t i = 0; i < xb.n; i++) out[i] = spline_eval1(cb.data, cb.n, (xb.data[i] - x0) / dx, cubic);
    Expr* r = sig_emit_vec(xb.like, xb.n, out, false);
    sig_buf_free(&cb); sig_buf_free(&xb);
    return r;
}

Expr* builtin_spline_smoothing_filter(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    double lam = 5.0;
    if (argc == 2 && (!sig_scalar_real(res->data.function.args[1], &lam) || lam < 0.0)) return NULL;
    /* cspline2d, then the separable [1, 4, 1]/6 with mirror boundaries */
    Expr* spec = expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_new_string("Cubic"), expr_new_real(lam) }, 2);
    Expr* call = expr_new_function(expr_new_symbol("SplineFilterCoefficients"),
        (Expr*[]){ expr_copy(res->data.function.args[0]), spec }, 2);
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK2 | SIG_NONEMPTY, &xb)) { expr_free(call); return NULL; }
    /* the coefficients' failure is reported under this head, not theirs */
    mth_msg_suppress_push();
    Expr* ck = eval_and_free(call);
    mth_msg_suppress_pop();
    SigBuf cb;
    if (!sig_buf_ingest(ck, SIG_RANK2 | SIG_NONEMPTY, &cb)) {
        if (ck && ck->type == EXPR_FUNCTION && ck->data.function.head->type == EXPR_SYMBOL &&
            strcmp(ck->data.function.head->data.symbol.name, "SplineFilterCoefficients") == 0)
            mth_message("SplineSmoothingFilter", "conv",
                        "The data are too short for the mirror-symmetric boundary sums to converge.");
        expr_free(ck); sig_buf_free(&xb); return NULL;
    }
    int64_t R = cb.dims[0], C = cb.dims[1];
    double* t = malloc((size_t)(R * C) * sizeof(double));
    double* out = malloc((size_t)(R * C) * sizeof(double));
    /* sepfir2d's boundary: half-sample symmetric, x[-1] = x[0] */
    #define MI(i, n) ((i) < 0 ? -(i) - 1 : ((i) >= (n) ? 2 * (n) - 1 - (i) : (i)))
    for (int64_t i = 0; i < R; i++)
        for (int64_t j = 0; j < C; j++) {
            int64_t jm = MI(j - 1, C), jp = MI(j + 1, C);
            t[i * C + j] = (cb.data[i * C + jm] + 4.0 * cb.data[i * C + j] + cb.data[i * C + jp]) / 6.0;
        }
    for (int64_t i = 0; i < R; i++)
        for (int64_t j = 0; j < C; j++) {
            int64_t im = MI(i - 1, R), ip = MI(i + 1, R);
            out[i * C + j] = (t[im * C + j] + 4.0 * t[i * C + j] + t[ip * C + j]) / 6.0;
        }
    #undef MI
    free(t);
    Expr* r = sig_emit(xb.like, 2, cb.dims, out, false);
    sig_buf_free(&cb);
    expr_free(ck);
    sig_buf_free(&xb);
    return r;
}

Expr* builtin_symmetric_recurrence_filter(Expr* res) {
    const Expr* tol = NULL;
    const OptEntry ents[1] = { { "Tolerance", &tol, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "SymmetricRecurrenceFilter", ents, 1, &argc)) return NULL;
    if (argc != 2) return NULL;
    double prec = 1e-11;                 /* scipy's C default for doubles */
    if (tol && !(tol->type == EXPR_SYMBOL && tol->data.symbol.name == SYM_Automatic)
        && (!sig_scalar_real(tol, &prec) || !(prec > 0.0 && prec < 1.0))) return NULL;
    const Expr* s = res->data.function.args[1];
    if (!(s->type == EXPR_FUNCTION && s->data.function.arg_count == 3
          && s->data.function.args[0]->type == EXPR_STRING)) {
        msg_kind("SymmetricRecurrenceFilter", s);
        return NULL;
    }
    bool second = strcmp(s->data.function.args[0]->data.string, "SecondOrder") == 0;
    bool first = strcmp(s->data.function.args[0]->data.string, "FirstOrder") == 0;
    double p1, p2;
    if ((!first && !second) || !sig_scalar_real(s->data.function.args[1], &p1)
        || !sig_scalar_real(s->data.function.args[2], &p2)) {
        msg_kind("SymmetricRecurrenceFilter", s);
        return NULL;
    }
    if ((first && !(fabs(p2) < 1.0)) || (second && !(p1 < 1.0))) {
        mth_message("SymmetricRecurrenceFilter", "stab", "The recursion must be stable (|z1| < 1, r < 1).");
        return NULL;
    }
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_RANK2 | SIG_NONEMPTY, &xb)) return NULL;
    double* out = malloc((size_t)xb.total * sizeof(double));
    memcpy(out, xb.data, (size_t)xb.total * sizeof(double));
    /* scipy filters the last axis of a matrix (rows) */
    int64_t rows = xb.rank == 2 ? xb.dims[0] : 1, cols = xb.rank == 2 ? xb.dims[1] : xb.n;
    bool ok = true;
    for (int64_t i = 0; ok && i < rows; i++)
        ok = first ? symiir1_line(out + i * cols, 1, cols, p1, p2, prec)
                   : symiir2_line(out + i * cols, 1, cols, p1, p2, prec);
    if (!ok) {
        mth_message("SymmetricRecurrenceFilter", "conv",
                    "The data are too short for the mirror-symmetric boundary sums to converge.");
        free(out);
        sig_buf_free(&xb);
        return NULL;
    }
    Expr* r = sig_emit(xb.like, xb.rank, xb.dims, out, false);
    sig_buf_free(&xb);
    return r;
}

/* ---- GaussianSpline ---------------------------------------------------------------- */

static double gauss_spline(double x, double n) {
    double s2 = (n + 1.0) / 12.0;
    return 1.0 / sqrt(2.0 * M_PI * s2) * exp(-x * x / 2.0 / s2);
}

static bool gs_kernel(double xr, double xi, double nr, double ni, double* o, double* oi) {
    if (xi != 0.0 || ni != 0.0 || !(nr > -1.0)) return false;
    *o = gauss_spline(xr, nr);
    *oi = 0.0;
    return isfinite(*o);
}
static const NDBinaryKernel GS_KERNEL = { .cplx = gs_kernel, .real_closed = true };

Expr* builtin_gaussian_spline(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    const Expr* x = res->data.function.args[0];
    const Expr* n = res->data.function.args[1];
    if ((x->type == EXPR_REAL || n->type == EXPR_REAL)) {
        double xv, nv;
        if (!sig_scalar_real(x, &xv) || !sig_scalar_real(n, &nv) || !(nv > -1.0)) return NULL;
        double v = gauss_spline(xv, nv);
        return isfinite(v) ? expr_new_real(v) : NULL;
    }
    double xv, nv;
    if (!sig_scalar_real(x, &xv) || !sig_scalar_real(n, &nv) || !(nv > -1.0)) return NULL;
    /* exact: Sqrt[6/((n + 1) Pi)] E^(-6 x^2/(n + 1)) */
    Expr* f = parse_expression("Function[{x, n}, Sqrt[6/((n + 1) Pi)] Exp[-6 x^2/(n + 1)]]");
    Expr* call = expr_new_function(f, (Expr*[]){ expr_copy((Expr*)x), expr_copy((Expr*)n) }, 2);
    return eval_and_free(call);
}

void sig_spline_init(void) {
    symtab_set_ndarray_binary_kernel("GaussianSpline", &GS_KERNEL);
}
