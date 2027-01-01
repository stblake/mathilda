/* Machine-precision (double) kernels for the Anger-Weber and Kelvin functions.
 *
 *   sf_machine_anger_weber(0, nu, z)      AngerJ  J_nu(z) = (1/pi) Int_0^pi cos(nu t - z sin t) dt
 *   sf_machine_anger_weber(1, nu, z)      WeberE  E_nu(z) = (1/pi) Int_0^pi sin(nu t - z sin t) dt
 *   sf_machine_anger_weber_c(...)         the same at a complex z (real nu)
 *   sf_machine_anger_weber3(w, nu, mu, z) the associated functions J_nu^mu, E_nu^mu,
 *                                         (2^mu/pi) Int_0^pi sin^mu t {cos,sin}(nu t - z sin t) dt
 *   sf_machine_anger_weber3_c(...)        the same at a complex z
 *   sf_machine_kelvin(0..3, nu, x)        ber, bei, ker, kei
 *
 * Each entry point is shared bit for bit by the scalar builtin (angerweber.c,
 * kelvin.c), the NDArray / packed element-wise kernels (ndkernels.c) and the
 * Compile[] VM, which calls the same NDBinaryKernel / NDNaryKernel. Contract as
 * sf_machine.h: a kernel returns FALSE when it cannot deliver a machine answer
 * (the value is complex, infinite, overflows, or no algorithm meets its error
 * budget); the caller then answers through the arb bridge.
 *
 * Error budgets are judged against the function's local ENVELOPE, not its
 * value, wherever the function oscillates through zeros: no algorithm can give
 * relative accuracy at a zero, and judging by relative error declined every
 * element near one -- which sent a whole packed array down the per-element
 * List path (KelvinKei[xs] was 0.8 us per element, slower than scipy, for that
 * reason alone). The envelopes are natural ones:
 *   Anger-Weber  |J_nu + i E_nu| = |(1/pi) Int_0^pi e^{i(nu t - z sin t)} dt|, which
 *                for the power series is hypot(S1, S2) exactly (DLMF 11.10.10-11);
 *   Kelvin       |ber + i bei| = |J_nu(x e^{3 pi i/4})| (the modulus M_nu of
 *                DLMF 10.68) and |ker + i kei| = |K_nu(x e^{pi i/4})| (N_nu).
 * An envelope is trusted only where the function really oscillates; below that
 * (Kelvin at x < ~|nu|/2, where one of the pair can be many orders smaller than
 * the other -- ker_2(x) -> 1/2 while kei_2(x) ~ -1/x^2) the budget is relative
 * to the value itself.
 *
 * Real arithmetic only (no <complex.h>); the Kelvin functions reuse the raw
 * (re, im) complex Bessel kernels of sf_machine_bessel.c in their middle range.
 */
#include "sf_machine.h"
#include "sf_machine_bessel.h"
#include "sf_machine_angerkelvin.h"

#include <math.h>
#include <float.h>
#include <stdbool.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT1_2
#define M_SQRT1_2 0.70710678118654752440
#endif

#define AK_EPS DBL_EPSILON
#define AK_EULER 0.57721566490153286061

/* sin(pi r), cos(pi r) with EXACT values at the multiples of 1/2, so an
 * integer order gets sin(n pi) = 0 rather than 1.2e-16 (AngerJ[n, z] must be
 * BesselJ[n, z] bit for bit, and the Kelvin phase e^(-i n pi/2) exactly real or
 * imaginary). The reduction r mod 2 is exact (fmod is). */
static void aw_sincospi(double r, double* s, double* c) {
    /* a negative r by symmetry: m + 2 would round away a small m's relative
     * accuracy (r = -2.025 left m = 0.025 with a 5e-15 relative error, 52 ulp
     * in KelvinBei[-2.7, 0.5], whose phase is 3 nu/4 = -2.025) */
    if (r < 0.0) { aw_sincospi(-r, s, c); *s = -*s; return; }
    double m = fmod(r, 2.0);                 /* exact */
    double h = 2.0 * m;
    if (h == floor(h)) {
        static const double S[4] = { 0.0, 1.0, 0.0, -1.0 };
        static const double C[4] = { 1.0, 0.0, -1.0, 0.0 };
        int q = (int)h & 3;
        *s = S[q]; *c = C[q];
        return;
    }
    /* reduce to |x| <= 1/2 before scaling by pi (keeps both small values accurate) */
    if (m > 1.0) { aw_sincospi(m - 1.0, s, c); *s = -*s; *c = -*c; return; }
    if (m > 0.5) { double s2, c2; aw_sincospi(1.0 - m, &s2, &c2); *s = s2; *c = -c2; return; }
    *s = sin(M_PI * m); *c = cos(M_PI * m);
}

/* sin(pi r), cos(pi r) for r = hi + lo (|lo| << |hi|): hi is reduced
 * EXACTLY (fmod, and the reflections m - 1 and 1 - m, which are exact in
 * their ranges), and lo is added to the small reduced value only at the end. */
static void aw_sincospi_dd(double hi, double lo, double* s, double* c) {
    if (lo == 0.0) { aw_sincospi(hi, s, c); return; }
    if (hi < 0.0) { aw_sincospi_dd(-hi, -lo, s, c); *s = -*s; return; }
    double m = fmod(hi, 2.0), ss = 1.0, cc = 1.0;
    if (m > 1.0) { m -= 1.0; ss = -ss; cc = -cc; }        /* x + pi      */
    if (m > 0.5) { m = 1.0 - m; lo = -lo; cc = -cc; }     /* pi - x      */
    double x = m + lo;
    *s = ss * sin(M_PI * x);
    *c = cc * cos(M_PI * x);
}

/* sin, cos of (3 nu / 4) pi. 0.75 * nu rounds, and at a phase near a multiple
 * of pi/2 that rounding is the whole error (KelvinBei[-2.7, 1.*^-10], phase
 * -2.025 pi, was 52 ulp: bei_{-2.7} is ber_{-2.7} tan(0.025 pi) there). 3 nu =
 * nu + 2 nu is split exactly by Knuth's TwoSum; the division by 4 is exact. */
static void aw_sincospi_3q(double nu, double* s, double* c) {
    double a = nu, b = 2.0 * nu;
    double hi = a + b, bb = hi - a, lo = (a - (hi - bb)) + (b - bb);
    aw_sincospi_dd(0.25 * hi, 0.25 * lo, s, c);
}

static bool ak_is_int(double v) { return v == floor(v) && fabs(v) < 1.0e15; }

/* ------------------------------------------------------------------ */
/*  Anger / Weber: the S1, S2 power series                             */
/* ------------------------------------------------------------------ */
/* DLMF 11.10.8-11 and their associated-function analogue. Expanding
 * (2^mu/pi) Int_0^pi sin^mu t e^{i(nu t - z sin t)} dt termwise with
 * Int_0^pi sin^a t e^{i nu t} dt = pi e^{i nu pi/2} Gamma(a+1) / (2^a Gamma(1+(a+nu)/2) Gamma(1+(a-nu)/2))
 * gives, with p = 1 + (mu - nu)/2, q = 1 + (mu + nu)/2, w = (z/2)^2,
 *   S1 = Sum_k (-w)^k Gamma(1+mu+2k) / ((2k)!   Gamma(p+k)     Gamma(q+k)),
 *   S2 = (z/2) Sum_k (-w)^k Gamma(2+mu+2k) / ((2k+1)! Gamma(p+1/2+k) Gamma(q+1/2+k)),
 *   J_nu^mu = cos(nu pi/2) S1 + sin(nu pi/2) S2,  E_nu^mu = sin(nu pi/2) S1 - cos(nu pi/2) S2,
 * and at mu = 0 the Gamma(1+mu+2k)/(2k)! factor is 1: the ordinary Anger-Weber
 * series. (Checked against the integral at several points; summed in pairs
 * of terms, the same two sums are a pair of 2F3's -- see flint_num_bridge.c.)
 *
 * aw_sum evaluates Sum_k (-w)^k Gamma(A+2k) / (Gamma(B+2k) Gamma(p+k) Gamma(q+k))
 * (A == B: the Gamma ratio is 1). A term whose 1/Gamma(p+k) or 1/Gamma(q+k) has
 * a zero is 0, so the sum starts at the first k where both are finite. Sets the
 * sum and the largest term (the cancellation scale); false on a Gamma(A+2k)
 * pole (the associated function is singular: mu a negative integer), Gamma
 * overflow or non-convergence. */
static int aw_first_k(double p, double q, bool* ok) {
    int k0 = 0;
    *ok = true;
    /* Bound the doubles BEFORE converting: an out-of-range double -> int
     * conversion is undefined behaviour (numeric-tower review G10). */
    if (p <= 0.0 && p == floor(p)) { if (!(1.0 - p <= 400.0)) { *ok = false; return 0; } k0 = (int)(1.0 - p); }
    if (q <= 0.0 && q == floor(q)) {
        if (!(1.0 - q <= 400.0)) { *ok = false; return 0; }
        if ((int)(1.0 - q) > k0) k0 = (int)(1.0 - q);
    }
    return k0;
}

/* The first term t_{k0} (without the (-w)^{k0} power) and the Gamma-ratio
 * step; shared by the real and complex sums. */
static bool aw_first_coef(double p, double q, double A, double B, int k0, double* t0) {
    double g = 1.0;
    if (A != B) {
        double a0 = A + 2.0 * k0;
        if (a0 <= 0.0 && a0 == floor(a0)) return false;      /* Gamma(1+mu+m) pole */
        g = tgamma(a0) / tgamma(B + 2.0 * k0);
        if (!isfinite(g)) return false;
    }
    double gp = tgamma(k0 + p), gq = tgamma(k0 + q);
    if (!isfinite(gp) || !isfinite(gq) || gp == 0.0 || gq == 0.0) return false;
    *t0 = g / gp / gq;
    return isfinite(*t0);
}

/* The ratio t_{k+1}/t_k without the -w. */
static inline double aw_ratio(double p, double q, double A, double B, int k) {
    double r = 1.0 / ((p + k) * (q + k));
    if (A != B) r *= (A + 2.0 * k) * (A + 2.0 * k + 1.0) / ((B + 2.0 * k) * (B + 2.0 * k + 1.0));
    return r;
}

static bool aw_sum(double p, double q, double A, double B, double w,
                   double* sum, double* maxabs) {
    bool ok;
    int k0 = aw_first_k(p, q, &ok);
    if (!ok || k0 > 400) return false;
    double t;
    if (!aw_first_coef(p, q, A, B, k0, &t)) return false;
    for (int j = 0; j < k0; j++) t *= -w;
    if (!isfinite(t)) return false;
    double s = t, mx = fabs(t);
    int k;
    for (k = k0 + 1; k < 4000; k++) {
        double r = aw_ratio(p, q, A, B, k - 1) * w;
        t *= -r;
        s += t;
        double at = fabs(t);
        if (at > mx) mx = at;
        /* past the hump (ratio < 1/2) and negligible against the sum, or
         * against the rounding floor eps * (largest term) when the sum is 0 */
        if (fabs(r) < 0.5 && (at <= 1.0e-18 * fabs(s) || at <= 1.0e-36 * mx)) break;
        if (t == 0.0) break;
    }
    if (k >= 4000 || !isfinite(s)) return false;
    *sum = s; *maxabs = mx;
    return true;
}

/* The same sum at a complex w = wr + i wi. */
static bool aw_sum_c(double p, double q, double A, double B, double wr, double wi,
                     double* sr, double* si, double* maxabs) {
    bool ok;
    int k0 = aw_first_k(p, q, &ok);
    if (!ok || k0 > 400) return false;
    double t0;
    if (!aw_first_coef(p, q, A, B, k0, &t0)) return false;
    double tr = t0, ti = 0.0;
    for (int j = 0; j < k0; j++) {            /* t *= -w */
        double nr = -(tr * wr - ti * wi), ni = -(tr * wi + ti * wr);
        tr = nr; ti = ni;
    }
    if (!isfinite(tr) || !isfinite(ti)) return false;
    double aw = hypot(wr, wi);
    double Sr = tr, Si = ti, mx = hypot(tr, ti);
    int k;
    for (k = k0 + 1; k < 4000; k++) {
        double r = aw_ratio(p, q, A, B, k - 1);
        double nr = -r * (tr * wr - ti * wi), ni = -r * (tr * wi + ti * wr);
        tr = nr; ti = ni;
        Sr += tr; Si += ti;
        double at = fabs(tr) + fabs(ti);
        if (at > mx) mx = at;
        if (fabs(r) * aw < 0.5 && (at <= 1.0e-18 * (fabs(Sr) + fabs(Si)) || at <= 1.0e-36 * mx)) break;
        if (tr == 0.0 && ti == 0.0) break;
    }
    if (k >= 4000 || !isfinite(Sr) || !isfinite(Si)) return false;
    *sr = Sr; *si = Si; *maxabs = mx;
    return true;
}

/* J_nu^mu (which 0) or E_nu^mu (which 1) from the series at a real z.
 * *abserr is the predicted ABSOLUTE error, (scale of the largest term) * eps;
 * *env the envelope hypot(S1, S2) = |J + i E|. */
static bool aw_series(int which, double nu, double mu, double z,
                      double* val, double* abserr, double* env) {
    double w = 0.25 * z * z;
    double p = 1.0 + 0.5 * (mu - nu), q = 1.0 + 0.5 * (mu + nu);
    double s1, m1, s2, m2;
    if (!aw_sum(p, q, 1.0 + mu, 1.0, w, &s1, &m1)) return false;
    if (!aw_sum(p + 0.5, q + 0.5, 2.0 + mu, 2.0, w, &s2, &m2)) return false;
    double hz = 0.5 * z;
    s2 *= hz; m2 *= fabs(hz);
    double sn, cs;
    aw_sincospi(0.5 * nu, &sn, &cs);
    double v = which == 0 ? cs * s1 + sn * s2 : sn * s1 - cs * s2;
    double scale = which == 0 ? fabs(cs) * m1 + fabs(sn) * m2 : fabs(sn) * m1 + fabs(cs) * m2;
    if (!isfinite(v)) return false;
    *val = v;
    *abserr = 2.0 * AK_EPS * scale;
    *env = hypot(s1, s2);
    return true;
}

/* The same at a complex z; *env = max |component| of (S1, S2). */
static bool aw_series_c(int which, double nu, double mu, double zr, double zi,
                        double* vr, double* vi, double* abserr, double* env) {
    double wr = 0.25 * (zr * zr - zi * zi), wi = 0.5 * zr * zi;
    double p = 1.0 + 0.5 * (mu - nu), q = 1.0 + 0.5 * (mu + nu);
    double ar, ai, m1, br, bi, m2;
    if (!aw_sum_c(p, q, 1.0 + mu, 1.0, wr, wi, &ar, &ai, &m1)) return false;
    if (!aw_sum_c(p + 0.5, q + 0.5, 2.0 + mu, 2.0, wr, wi, &br, &bi, &m2)) return false;
    double hr = 0.5 * zr, hi = 0.5 * zi;
    double tr = br * hr - bi * hi, ti = br * hi + bi * hr;
    br = tr; bi = ti;
    m2 *= hypot(hr, hi);
    double sn, cs;
    aw_sincospi(0.5 * nu, &sn, &cs);
    if (which == 0) { *vr = cs * ar + sn * br; *vi = cs * ai + sn * bi; }
    else            { *vr = sn * ar - cs * br; *vi = sn * ai - cs * bi; }
    double scale = which == 0 ? fabs(cs) * m1 + fabs(sn) * m2 : fabs(sn) * m1 + fabs(cs) * m2;
    if (!isfinite(*vr) || !isfinite(*vi)) return false;
    *abserr = 4.0 * AK_EPS * scale;
    *env = sqrt(ar * ar + ai * ai + br * br + bi * bi);
    return true;
}

/* ------------------------------------------------------------------ */
/*  Anger / Weber: the Bessel + Laplace-integral form (Re z > 0)       */
/* ------------------------------------------------------------------ */
/* For Re z > 0 (DLMF 11.10.4-11.10.6, 11.10.13 / 11.10.14 in A_nu form):
 *   J_nu(z) = J_nu(z) + (sin(nu pi)/pi) A(nu)
 *   E_nu(z) = -Y_nu(z) - (A(-nu) + cos(nu pi) A(nu)) / pi,
 *   A(mu)   = Int_0^inf exp(-mu t - z sinh t) dt.
 * The integrand is ENTIRE in t and decays double-exponentially, so Gauss-
 * Legendre on [0, T] (T where it has fallen e^-40 below its peak) converges
 * geometrically. At a complex z the integrand also turns, through
 * Im z * sinh t radians over [0, T]; the panel count grows with that. */
#define AW_GL_N 12   /* half of the 24-point rule (symmetric nodes) */
static const double AW_GL_X[AW_GL_N] = {
    0.064056892862605626085, 0.191118867473616309159, 0.315042679696163374387,
    0.433793507626045138487, 0.545421471388839535658, 0.648093651936975569252,
    0.740124191578554364244, 0.820001985973902921954, 0.886415527004401034213,
    0.938274552002732758524, 0.974728555971309498198, 0.99518721999702136018 };
static const double AW_GL_W[AW_GL_N] = {
    0.127938195346752156974, 0.125837456346828296121, 0.121670472927803391204,
    0.115505668053725601353, 0.107444270115965634783, 0.0976186521041138882699,
    0.0861901615319532759172, 0.073346481411080305734, 0.0592985849154367807464,
    0.0442774388174198061686, 0.0285313886289336631813, 0.0123412297999871995468 };

/* Upper cut-off T for exp(-mu t - z sinh t) (z > 0 here: the real part of the
 * argument sets the decay): past the peak t_p (cosh t_p = -mu/z when mu < -z,
 * else 0), Newton on the concave decreasing g(T) = -mu T - z sinh T -
 * (g_peak - 40), which converges from the right. */
static double aw_cutoff(double mu, double z) {
    double tp = (-mu > z) ? acosh(-mu / z) : 0.0;
    double target = -mu * tp - z * sinh(tp) - 40.0;
    double T = tp + 1.0;
    for (int i = 0; i < 40; i++) {
        double g = -mu * T - z * sinh(T) - target;
        double dg = -mu - z * cosh(T);
        if (!(dg < 0.0)) { T += 1.0; continue; }
        double Tn = T - g / dg;
        if (Tn <= tp) Tn = 0.5 * (T + tp);
        if (fabs(Tn - T) < 1.0e-3 * T) { T = Tn; break; }
        T = Tn;
    }
    return T > tp ? T : tp + 1.0;
}

/* A(nu) and (when want_neg) A(-nu) on [lo, lo + 2h] by the 24-point rule.
 * The symmetric node pair t = c +- h x_i shares its exponentials: e^t =
 * e^c e^(+-h x_i) and e^(-nu t) = e^(-nu c) e^(-+nu h x_i), so a pair costs
 * four exp() calls (two of them e^(-z sinh t)) instead of six. */
static void aw_laplace_panel(double nu, double z, bool want_neg, double lo, double h,
                             double* sp, double* sm) {
    double c = lo + h;
    double ec = exp(c), gc = exp(-nu * c);
    double ap = 0.0, am = 0.0;
    for (int i = 0; i < AW_GL_N; i++) {
        double f = exp(h * AW_GL_X[i]), g = exp(-nu * h * AW_GL_X[i]);
        double etp = ec * f, etm = ec / f;               /* e^t at the pair     */
        double enp = gc * g, enm = gc / g;               /* e^(-nu t)           */
        double ep = exp(-0.5 * z * (etp - 1.0 / etp));   /* e^(-z sinh t)       */
        double em = exp(-0.5 * z * (etm - 1.0 / etm));
        double w = AW_GL_W[i];
        ap += w * (enp * ep + enm * em);
        if (want_neg) am += w * (ep / enp + em / enm);
    }
    *sp = h * ap;
    *sm = h * am;
}

/* A(nu) and (when want_neg) A(-nu), with a MEASURED quadrature error: the
 * one-panel rule on [0, T] against the two-panel rule on its halves.  The
 * 24 nodes alone are not always enough -- a negative order at small z puts
 * structure near t = 0 that one panel misses (AngerJ[-5/6, 5/6] came out
 * -0.24730 for -0.24614, against a claimed error of 2e-16, and the regime
 * choice took it over the correct series).  *ep_err / *em_err bound the
 * error of the two-panel values returned. */
static bool aw_laplace(double nu, double z, bool want_neg, double* ap, double* am,
                       double* ap_err, double* am_err) {
    double T = aw_cutoff(nu, z);
    if (want_neg) { double T2 = aw_cutoff(-nu, z); if (T2 > T) T = T2; }
    if (!isfinite(T) || T > 700.0) return false;
    double p1, m1, pa, ma, pb, mb;
    aw_laplace_panel(nu, z, want_neg, 0.0, 0.5 * T, &p1, &m1);
    aw_laplace_panel(nu, z, want_neg, 0.0, 0.25 * T, &pa, &ma);
    aw_laplace_panel(nu, z, want_neg, 0.5 * T, 0.25 * T, &pb, &mb);
    *ap = pa + pb;
    *am = ma + mb;
    *ap_err = fabs(*ap - p1);
    *am_err = fabs(*am - m1);
    return isfinite(*ap) && isfinite(*am);
}

/* *abserr is the predicted absolute error and *env the size of the components
 * (|J_nu| or |Y_nu| plus the integral terms): the function's local envelope,
 * against which an answer near one of its zeros is judged. */
static bool aw_integral(int which, double nu, double z, double* val, double* abserr,
                        double* env) {
    double sn, cs;
    aw_sincospi(nu, &sn, &cs);
    double ap = 0.0, am = 0.0, pe = 0.0, me = 0.0, b, v, scale, qerr;
    if (which == 0) {
        if (!sf_bessel_j_r(nu, z, &b)) return false;
        if (sn != 0.0 && !aw_laplace(nu, z, false, &ap, &am, &pe, &me)) return false;
        v = b + sn / M_PI * ap;
        scale = fabs(b) + fabs(sn / M_PI * ap);
        qerr = fabs(sn) / M_PI * pe;
    } else {
        if (!sf_bessel_y_r(nu, z, &b)) return false;
        if (!aw_laplace(nu, z, true, &ap, &am, &pe, &me)) return false;
        double c = (am + cs * ap) / M_PI;
        v = -b - c;
        scale = fabs(b) + (fabs(am) + fabs(cs * ap)) / M_PI;
        qerr = (me + fabs(cs) * pe) / M_PI;
    }
    if (!isfinite(v)) return false;
    *val = v;
    /* ~4 eps per component (the Bessel kernel, the quadrature sum), plus the
     * measured quadrature error */
    *abserr = 4.0 * AK_EPS * scale + qerr;
    *env = scale;
    return true;
}

/* The complex twin: n panels of the 24-point rule on [0, T] against 2n, for
 * A(nu) and A(-nu) at z = zr + i zi, zr > 0. Each node costs one exp and one
 * sincos of the turning phase -zi sinh t. */
static void aw_laplace_c_rule(double nu, double zr, double zi, double T, int npan,
                              double* apr, double* api, double* amr, double* ami) {
    double h = 0.5 * T / npan;
    double spr = 0.0, spi = 0.0, smr = 0.0, smi = 0.0;
    for (int j = 0; j < npan; j++) {
        double c = (2 * j + 1) * h;
        for (int i = 0; i < AW_GL_N; i++) {
            for (int sg = -1; sg <= 1; sg += 2) {
                double t = c + sg * h * AW_GL_X[i];
                double sh = sinh(t);
                double m = exp(-zr * sh), ph = -zi * sh;
                double er = m * cos(ph), ei = m * sin(ph);      /* e^{-z sinh t} */
                double en = exp(-nu * t);
                double w = AW_GL_W[i];
                spr += w * en * er; spi += w * en * ei;
                smr += w * er / en; smi += w * ei / en;
            }
        }
    }
    *apr = h * spr; *api = h * spi; *amr = h * smr; *ami = h * smi;
}

static bool aw_integral_c(int which, double nu, double zr, double zi,
                          double* vr, double* vi, double* abserr, double* env) {
    if (!(zr > 0.0)) return false;
    double T = aw_cutoff(nu, zr);
    double T2 = aw_cutoff(-nu, zr);
    if (T2 > T) T = T2;
    if (!isfinite(T) || T > 700.0) return false;
    /* turns of the phase over [0, T]; ~1.5 turns per 24-point panel */
    double turns = fabs(zi) * sinh(T) / (2.0 * M_PI);
    if (!(turns < 96.0)) return false;
    int np = (int)ceil(turns / 1.5);
    if (np < 1) np = 1;
    double p1r, p1i, m1r, m1i, p2r, p2i, m2r, m2i;
    aw_laplace_c_rule(nu, zr, zi, T, np, &p1r, &p1i, &m1r, &m1i);
    aw_laplace_c_rule(nu, zr, zi, T, 2 * np, &p2r, &p2i, &m2r, &m2i);
    double pe = hypot(p2r - p1r, p2i - p1i), me = hypot(m2r - m1r, m2i - m1i);
    double sn, cs;
    aw_sincospi(nu, &sn, &cs);
    double br, bi, scale, qerr;
    if (which == 0) {
        if (!sf_bessel_j_c(nu, zr, zi, &br, &bi)) return false;
        *vr = br + sn / M_PI * p2r;
        *vi = bi + sn / M_PI * p2i;
        scale = hypot(br, bi) + fabs(sn) / M_PI * hypot(p2r, p2i);
        qerr = fabs(sn) / M_PI * pe;
    } else {
        if (!sf_bessel_y_c(nu, zr, zi, &br, &bi)) return false;
        *vr = -br - (m2r + cs * p2r) / M_PI;
        *vi = -bi - (m2i + cs * p2i) / M_PI;
        scale = hypot(br, bi) + (hypot(m2r, m2i) + fabs(cs) * hypot(p2r, p2i)) / M_PI;
        qerr = (me + fabs(cs) * pe) / M_PI;
    }
    if (!isfinite(*vr) || !isfinite(*vi)) return false;
    *abserr = 8.0 * AK_EPS * scale + qerr;
    *env = scale;
    return true;
}

#define AW_ACCEPT   1.0e-13   /* budget, relative to the local envelope              */
#define AW_SERIES_Z 12.0      /* beyond this the series loses > 5 digits anyway       */
#define AW_EARLY    16.0      /* series accepted at once within 16 eps of the value    */

/* Regime choice works on ABSOLUTE errors: both functions oscillate through
 * zeros, where no algorithm can deliver relative accuracy, so an answer is
 * judged against the local envelope -- the standard for an oscillatory special
 * function. The series is accepted at once when its predicted error is within
 * 16 eps of the value (it was 4, which the S1/S2 scale bound -- pessimistic by
 * ~2x -- missed over most of z < 2 at nu = 0.3): the integral form is then no
 * better and costs 20x, and it calls BesselY, whose machine kernel declines,
 * after ~0.3 ms, for a non-integer order at 1.35 <= z <= 1.85. That made
 * WeberE[0.3, 1.5] cost 300 us and WeberE[0.3, Subdivide[0.0001, 3.75,
 * 799999]] 42 s. Near a zero of the value the integral is still consulted,
 * for its better relative accuracy. */
bool sf_machine_anger_weber(int which, double nu, double z, double* out) {
    if (!isfinite(nu) || !isfinite(z)) return false;
    /* An integer order: the Anger function IS the Bessel function. */
    if (which == 0 && nu == floor(nu) && fabs(nu) < 1.0e9)
        return sf_bessel_j_r(nu, z, out);
    double sv = 0.0, se = HUGE_VAL, env = 0.0;
    bool sok = false;
    if (fabs(z) <= AW_SERIES_Z) {
        double senv;
        sok = aw_series(which, nu, 0.0, z, &sv, &se, &senv);
        if (sok) {
            env = fmax(fabs(sv), senv);
            if (se <= AW_EARLY * AK_EPS * fabs(sv)) { *out = sv; return true; }
        }
    }
    if (z != 0.0) {
        /* parity: J_nu(-z) = J_{-nu}(z), E_nu(-z) = -E_{-nu}(z) */
        double iv, ie, ienv;
        bool neg = z < 0.0;
        if (aw_integral(which, neg ? -nu : nu, fabs(z), &iv, &ie, &ienv)) {
            if (neg && which == 1) iv = -iv;
            if (!sok || ie < se) { sv = iv; se = ie; sok = true; }
            if (ienv > env) env = ienv;
        }
    }
    if (!sok || !(se <= AW_ACCEPT * env)) return false;
    *out = sv;
    return true;
}

/* The complex arm (real nu). A real z is the real kernel's answer, so a real
 * element of a complex buffer agrees bit for bit with the real surfaces. Else:
 * the series (no cancellation near the imaginary axis, where the terms keep
 * one sign), then for Re z != 0 the Laplace form after the parity reflection
 * to Re z > 0 -- J_nu(-z) = J_{-nu}(z), E_nu(-z) = -E_{-nu}(z), both entire. */
bool sf_machine_anger_weber_c(int which, double nr, double ni, double zr, double zi,
                              double* rr, double* ri) {
    if (ni != 0.0 || !isfinite(nr) || !isfinite(zr) || !isfinite(zi)) return false;
    if (zi == 0.0) {
        double v;
        if (!sf_machine_anger_weber(which, nr, zr, &v)) return false;
        *rr = v; *ri = 0.0;
        return true;
    }
    if (which == 0 && nr == floor(nr) && fabs(nr) < 1.0e9)
        return sf_bessel_j_c(nr, zr, zi, rr, ri);
    double vr = 0.0, vi = 0.0, se = HUGE_VAL, env = 0.0;
    bool sok = false;
    if (hypot(zr, zi) <= 40.0) {
        double senv;
        sok = aw_series_c(which, nr, 0.0, zr, zi, &vr, &vi, &se, &senv);
        if (sok) {
            env = fmax(hypot(vr, vi), senv);
            if (se <= AW_EARLY * AK_EPS * hypot(vr, vi)) { *rr = vr; *ri = vi; return true; }
        }
    }
    if (zr != 0.0) {
        bool neg = zr < 0.0;
        double ir, ii, ie, ienv;
        if (aw_integral_c(which, neg ? -nr : nr, fabs(zr), neg ? -zi : zi, &ir, &ii, &ie, &ienv)) {
            if (neg && which == 1) { ir = -ir; ii = -ii; }
            if (!sok || ie < se) { vr = ir; vi = ii; se = ie; sok = true; }
            if (ienv > env) env = ienv;
        }
    }
    if (!sok || !(se <= AW_ACCEPT * env)) return false;
    *rr = vr; *ri = vi;
    return true;
}

/* The associated functions AngerJ[nu, mu, z] / WeberE[nu, mu, z]: the series
 * only, within 32 eps of the envelope -- its terms peak near e^{|z|}, so that
 * is |z| up to ~4-6 on the real axis and further towards the imaginary one;
 * beyond it (no large-z form is implemented at machine precision) the arb
 * bridge answers. mu = 0 is the two-argument function exactly. A
 * negative-integer mu is a pole of Gamma(1+mu+m): declined. */
#define AW3_ACCEPT (32.0 * AK_EPS)
bool sf_machine_anger_weber3(int which, double nu, double mu, double z, double* out) {
    if (!isfinite(nu) || !isfinite(mu) || !isfinite(z)) return false;
    if (mu == 0.0) return sf_machine_anger_weber(which, nu, z, out);
    if (fabs(z) > 40.0) return false;
    double v, e, env;
    if (!aw_series(which, nu, mu, z, &v, &e, &env)) return false;
    if (!(e <= AW3_ACCEPT * fmax(fabs(v), env))) return false;
    *out = v;
    return true;
}

bool sf_machine_anger_weber3_c(int which, double nr, double ni, double mr, double mi,
                               double zr, double zi, double* rr, double* ri) {
    if (ni != 0.0 || mi != 0.0) return false;
    if (zi == 0.0) {
        double v;
        if (!sf_machine_anger_weber3(which, nr, mr, zr, &v)) return false;
        *rr = v; *ri = 0.0;
        return true;
    }
    if (mr == 0.0) return sf_machine_anger_weber_c(which, nr, 0.0, zr, zi, rr, ri);
    if (!isfinite(nr) || !isfinite(mr) || !isfinite(zr) || !isfinite(zi)) return false;
    if (hypot(zr, zi) > 40.0) return false;
    double vr, vi, e, env;
    if (!aw_series_c(which, nr, mr, zr, zi, &vr, &vi, &e, &env)) return false;
    if (!(e <= AW3_ACCEPT * fmax(hypot(vr, vi), env))) return false;
    *rr = vr; *ri = vi;
    return true;
}

/* ------------------------------------------------------------------ */
/*  Kelvin functions                                                   */
/* ------------------------------------------------------------------ */
/* ber_nu(x) + i bei_nu(x) = J_nu(x e^(3 pi i/4))              (DLMF 10.61.1)
 * ker_nu(x) + i kei_nu(x) = e^(-nu pi i/2) K_nu(x e^(pi i/4)) (DLMF 10.61.2)
 * for x > 0. Three regimes, each with its own error estimate:
 *
 *   small x   the ascending series, component by component (DLMF 10.61.3-4,
 *             10.61.5 for ker/kei at a non-integer order through I_{+-nu}, and
 *             the logarithmic series of DLMF 10.61.? / 10.65.4 at an integer
 *             order). It carries each part's own scale, so ker_2(0.01) = 0.49999
 *             comes out to the last digit where the rotated K_2 -- ~2e4 in size
 *             -- left it 4.1e3 ulp off (and KelvinKer[2, 1.*^-8] garbage).
 *   middle    the rotated complex Bessel kernels, accepted against the modulus
 *             where the function oscillates (x >= ~|nu|/2) and against the value
 *             itself below, where one of the pair can be orders smaller than
 *             the modulus.
 *   large x   the Hankel expansion (DLMF 10.67.1-4) written in x itself, with
 *             the phase x/sqrt(2) in double-double: the rotated argument
 *             x * 0.7071... rounds, and at x = 1000 that one rounding was
 *             ~1e3 ulp of ber (the phase moves by x * eps).
 *
 * ber/bei of a negative x at an integer order follow from the series,
 * ber_n(-x) = (-1)^n ber_n(x) (likewise bei); every other x < 0 value is
 * complex (or on the ker/kei cut) and declines. x = 0 is answered where finite:
 * ber_0(0) = 1, ber_nu(0) = bei_nu(0) = 0 (nu > 0), bei_0(0) = 0, kei_0(0) = -pi/4,
 * ker_{+-2}(0) = 1/2. */

#define KV_BUDGET  (64.0 * AK_EPS)   /* decline threshold (relative)            */
#define KV_SER_X   4.0               /* the ber/bei series is tried below this  */
#define KV_SER_XK  1.5               /* ker/kei: their series cancels like
                                        e^{1.7 x} against the modulus, so above
                                        this (in the oscillatory range) the
                                        rotated K is always the better answer  */

/* P + i Q = Sum_k (i y)^k c_k, c_k = c0 / Prod_{j<k} ((j+1)(j+1+nu)): the
 * ascending series of 1/(k! Gamma(k+1+nu)) (c0 = 1/Gamma(1+nu)). *aP, *aQ are
 * the sums of the absolute values of the terms entering P and Q. */
static bool kv_pq(double nu, double y, double c0, double* P, double* Q,
                  double* aP, double* aQ) {
    double t = c0, p = 0.0, q = 0.0, ap = 0.0, aq = 0.0;
    int k;
    for (k = 0; k < 500; k++) {
        double at = fabs(t);
        switch (k & 3) {
        case 0: p += t; ap += at; break;
        case 1: q += t; aq += at; break;
        case 2: p -= t; ap += at; break;
        default: q -= t; aq += at; break;
        }
        double r = y / ((k + 1.0) * (k + 1.0 + nu));
        t *= r;
        /* against the SMALLER part: P and Q are used separately, and at a
         * phase where one is multiplied by 0 (ber_30: cos(45 pi/2) = 0) the
         * other is the whole answer (KelvinBer[30., 0.01] lost its 1e-13
         * correction when the test was against P + Q) */
        if (k >= 1 && fabs(r) < 0.5 && fabs(t) <= 1.0e-18 * fmin(ap, aq)) break;
        if (t == 0.0) break;
    }
    if (k >= 500 || !isfinite(p) || !isfinite(q)) return false;
    *P = p; *Q = q; *aP = ap; *aQ = aq;
    return true;
}

/* ber_nu + i bei_nu by the series at x > 0, with absolute error estimates for
 * each part. Any real nu except a negative integer (reflected by the caller). */
static bool kv_ber_series(double nu, double x, double* br, double* bi,
                          double* er, double* ei) {
    double g = tgamma(nu + 1.0);
    if (!isfinite(g) || g == 0.0) return false;
    double P, Q, aP, aQ;
    if (!kv_pq(nu, 0.25 * x * x, 1.0 / g, &P, &Q, &aP, &aQ)) return false;
    double f = pow(0.5 * x, nu);
    if (!isfinite(f) || f == 0.0) return false;
    double s, c;
    aw_sincospi_3q(nu, &s, &c);
    *br = f * (c * P - s * Q);
    *bi = f * (s * P + c * Q);
    *er = 3.0 * AK_EPS * f * (fabs(c) * aP + fabs(s) * aQ);
    *ei = 3.0 * AK_EPS * f * (fabs(s) * aP + fabs(c) * aQ);
    return isfinite(*br) && isfinite(*bi);
}

/* ker_nu + i kei_nu by the series at x > 0 for a NON-integer nu:
 *   ker + i kei = pi / (2 sin(nu pi)) [ (x/2)^-nu e^{-3 nu pi i/4} Sum (iy)^k/(k! Gamma(k+1-nu))
 *                                      - (x/2)^nu  e^{-nu pi i/4}   Sum (iy)^k/(k! Gamma(k+1+nu)) ]
 * (K_nu = pi (I_-nu - I_nu) / (2 sin nu pi) at the rotated argument). Near an
 * integer the two halves cancel; the error estimates carry that. */
static bool kv_ker_series_frac(double nu, double x, double* kr, double* ki,
                               double* er, double* ei) {
    double y = 0.25 * x * x;
    double gm = tgamma(1.0 - nu), gp = tgamma(1.0 + nu);
    if (!isfinite(gm) || !isfinite(gp) || gm == 0.0 || gp == 0.0) return false;
    double P1, Q1, aP1, aQ1, P2, Q2, aP2, aQ2;
    if (!kv_pq(-nu, y, 1.0 / gm, &P1, &Q1, &aP1, &aQ1)) return false;
    if (!kv_pq(nu, y, 1.0 / gp, &P2, &Q2, &aP2, &aQ2)) return false;
    double f1 = pow(0.5 * x, -nu), f2 = pow(0.5 * x, nu);
    if (!isfinite(f1) || !isfinite(f2)) return false;
    double s1, c1, s2, c2, sn, cn;
    aw_sincospi_3q(-nu, &s1, &c1);
    aw_sincospi(-0.25 * nu, &s2, &c2);
    aw_sincospi(nu, &sn, &cn);
    if (sn == 0.0) return false;
    double K = M_PI / (2.0 * sn);
    *kr = K * (f1 * (c1 * P1 - s1 * Q1) - f2 * (c2 * P2 - s2 * Q2));
    *ki = K * (f1 * (s1 * P1 + c1 * Q1) - f2 * (s2 * P2 + c2 * Q2));
    double ak = fabs(K) * 3.0 * AK_EPS;
    *er = ak * (f1 * (fabs(c1) * aP1 + fabs(s1) * aQ1) + f2 * (fabs(c2) * aP2 + fabs(s2) * aQ2));
    *ei = ak * (f1 * (fabs(s1) * aP1 + fabs(c1) * aQ1) + f2 * (fabs(s2) * aP2 + fabs(c2) * aQ2));
    return isfinite(*kr) && isfinite(*ki);
}

/* ker_n + i kei_n, integer n >= 0, by the logarithmic series (DLMF 10.65.? in
 * Kelvin form; checked against mpmath at 50 digits):
 *   ker_n = Re F - L ber_n + (pi/4) bei_n + Re G,  kei_n = -Im F - L bei_n - (pi/4) ber_n + Im G,
 *   F = (1/2)(x/2)^-n e^{3 n pi i/4} Sum_{k<n} ((n-k-1)!/k!) (iy)^k,
 *   G = (1/2)(x/2)^n  e^{3 n pi i/4} Sum_k (psi(k+1) + psi(n+k+1)) / (k!(n+k)!) (iy)^k,
 * L = log(x/2), y = x^2/4. */
static bool kv_ker_series_int(int n, double x, double* kr, double* ki,
                              double* er, double* ei) {
    double y = 0.25 * x * x, L = log(0.5 * x);
    double br, bi, ebr, ebi;
    if (!kv_ber_series((double)n, x, &br, &bi, &ebr, &ebi)) return false;
    double s, c;
    aw_sincospi(0.75 * n, &s, &c);
    /* F: the finite sum, terms (n-k-1)!/k! y^k i^k */
    double Fp = 0.0, Fq = 0.0, aFp = 0.0, aFq = 0.0;
    if (n > 0) {
        double t = tgamma((double)n);          /* (n-1)!/0! */
        if (!isfinite(t)) return false;
        for (int k = 0; k < n; k++) {
            double at = fabs(t);
            switch (k & 3) {
            case 0: Fp += t; aFp += at; break;
            case 1: Fq += t; aFq += at; break;
            case 2: Fp -= t; aFp += at; break;
            default: Fq -= t; aFq += at; break;
            }
            if (k + 1 < n) t *= y / ((k + 1.0) * (n - k - 1.0));
        }
    }
    double f1 = 0.5 * pow(0.5 * x, -(double)n);
    if (!isfinite(f1)) return false;
    /* G: psi(k+1) + psi(n+k+1) = -2 gamma + H_k + H_{n+k} */
    double Hn = 0.0;
    for (int j = 1; j <= n; j++) Hn += 1.0 / j;
    double g0 = tgamma(n + 1.0);
    if (!isfinite(g0)) return false;
    double t = 1.0 / g0, Hk = 0.0, Hnk = Hn;
    double Gp = 0.0, Gq = 0.0, aGp = 0.0, aGq = 0.0;
    int k;
    for (k = 0; k < 500; k++) {
        double term = t * (-2.0 * AK_EULER + Hk + Hnk), at = fabs(term);
        switch (k & 3) {
        case 0: Gp += term; aGp += at; break;
        case 1: Gq += term; aGq += at; break;
        case 2: Gp -= term; aGp += at; break;
        default: Gq -= term; aGq += at; break;
        }
        double r = y / ((k + 1.0) * (n + k + 1.0));
        t *= r;
        Hk += 1.0 / (k + 1.0); Hnk += 1.0 / (n + k + 1.0);
        if (k >= 1 && r < 0.5 && fabs(t) * (Hk + Hnk + 2.0) <= 1.0e-18 * fmin(aGp, aGq)) break;
    }
    if (k >= 500) return false;
    double f2 = 0.5 * pow(0.5 * x, (double)n);
    double ReF = f1 * (c * Fp - s * Fq), ImF = f1 * (s * Fp + c * Fq);
    double ReG = f2 * (c * Gp - s * Gq), ImG = f2 * (s * Gp + c * Gq);
    double q4 = 0.25 * M_PI;
    *kr = ReF - L * br + q4 * bi + ReG;
    *ki = -ImF - L * bi - q4 * br + ImG;
    double aReF = f1 * (fabs(c) * aFp + fabs(s) * aFq), aImF = f1 * (fabs(s) * aFp + fabs(c) * aFq);
    double aReG = f2 * (fabs(c) * aGp + fabs(s) * aGq), aImG = f2 * (fabs(s) * aGp + fabs(c) * aGq);
    double aL = fabs(L);
    *er = 3.0 * AK_EPS * (aReF + aL * fabs(br) + q4 * fabs(bi) + aReG) + (aL + 1.0) * ebr + ebi;
    *ei = 3.0 * AK_EPS * (aImF + aL * fabs(bi) + q4 * fabs(br) + aImG) + (aL + 1.0) * ebi + ebr;
    return isfinite(*kr) && isfinite(*ki);
}

/* x/sqrt(2) as a double-double hi + lo (Dekker's product, no fma: C99 without
 * a hardware fma would make fma() a slow library call). */
static void kv_x_over_sqrt2(double x, double* hi, double* lo) {
    static const double S_HI = 0.70710678118654757,     /* 1/sqrt(2), rounded  */
                        S_LO = -4.8336466567264567e-17; /* the remainder        */
    const double SPLIT = 134217729.0;                   /* 2^27 + 1             */
    double p = x * S_HI;
    double xa = SPLIT * x, xh = xa - (xa - x), xl = x - xh;
    double sa = SPLIT * S_HI, sh = sa - (sa - S_HI), sl = S_HI - sh;
    double err = ((xh * sh - p) + xh * sl + xl * sh) + xl * sl;
    double lo2 = err + x * S_LO;
    double s = p + lo2;
    *hi = s;
    *lo = lo2 - (s - p);
}

/* cos and sin of (hi + lo + pi r): cos/sin(hi) corrected to first order in lo
 * (|lo| < 1e-13 here, so the second-order term is below 1e-26), then rotated
 * by pi r with the exact-at-half-integers sincospi. */
static void kv_phase(double hi, double lo, double r, double* c, double* s) {
    double sh = sin(hi), ch = cos(hi);
    double ca = ch - lo * sh, sa = sh + lo * ch;
    double sr, cr;
    aw_sincospi(r, &sr, &cr);
    *c = ca * cr - sa * sr;
    *s = sa * cr + ca * sr;
}

/* The Hankel sums: Sum a_k(nu) x^-k e^{i k phi} for phi = 3 pi/4 (ber/bei) and
 * -pi/4 (ker/kei), a_k = Prod_{j<=k} (4 nu^2 - (2j-1)^2) / (k! 8^k). Stops at
 * a term below eps^1.1 of the sum; false if the terms turn before that (x too
 * small for the expansion at this order). */
static bool kv_hankel(double nu, double x, double* s1r, double* s1i,
                      double* s2r, double* s2i) {
    double mu4 = 4.0 * nu * nu;
    double a = 1.0;                 /* a_k / x^k */
    double ur = 1.0, ui = 0.0;      /* e^{i 3k pi/4} */
    double vr = 1.0, vi = 0.0;      /* e^{-i k pi/4} */
    double S1r = 1.0, S1i = 0.0, S2r = 1.0, S2i = 0.0;
    double prev = HUGE_VAL;
    const double R = M_SQRT1_2;
    for (int k = 1; k < 200; k++) {
        double d = 2.0 * k - 1.0;
        a *= (mu4 - d * d) / (8.0 * k * x);
        double aa = fabs(a);
        if (aa == 0.0) break;                          /* terminated: exact */
        if (d * d > mu4) {                             /* past the order's hump */
            if (aa > prev) return false;               /* turned: x too small   */
            prev = aa;
        }
        /* u *= e^{3 i pi/4} = (-1 + i)/sqrt 2;  v *= e^{-i pi/4} = (1 - i)/sqrt 2 */
        double t = (-ur - ui) * R; ui = (ur - ui) * R; ur = t;
        t = (vr + vi) * R; vi = (vi - vr) * R; vr = t;
        S1r += a * ur; S1i += a * ui;
        S2r += a * vr; S2i += a * vi;
        if (aa <= 2.0e-18 * (fabs(S1r) + fabs(S1i))) break;
        if (k == 199) return false;
    }
    *s1r = S1r; *s1i = S1i; *s2r = S2r; *s2i = S2i;
    return true;
}

/* All four at a large x > 0 (DLMF 10.67.1-4):
 *   ker + i kei = sqrt(pi/(2x)) e^{-x/sqrt2} e^{-i beta} S2,   beta  = x/sqrt2 + (nu/2 + 1/8) pi,
 *   ber + i bei = e^{x/sqrt2}/sqrt(2 pi x) e^{i alpha} S1 + (i/pi) e^{2 nu pi i} (ker + i kei),
 *                                                               alpha = x/sqrt2 + (nu/2 - 1/8) pi.
 * (The correction term is e^{-sqrt2 x} relative: 1e-11 at x = 18, so kept.) */
static bool kv_asymptotic(int which, double nu, double x, double* out) {
    double s1r, s1i, s2r, s2i;
    if (!kv_hankel(nu, x, &s1r, &s1i, &s2r, &s2i)) return false;
    double hi, lo;
    kv_x_over_sqrt2(x, &hi, &lo);
    double cb, sb;
    kv_phase(hi, lo, 0.5 * nu + 0.125, &cb, &sb);
    double ek = exp(-hi) * (1.0 - lo) * sqrt(M_PI / (2.0 * x));
    /* e^{-i beta} S2 */
    double kr = ek * (cb * s2r + sb * s2i), ki = ek * (cb * s2i - sb * s2r);
    if (which == 2) { *out = kr; return kr != 0.0 && isfinite(kr); }
    if (which == 3) { *out = ki; return ki != 0.0 && isfinite(ki); }
    double ca, sa;
    kv_phase(hi, lo, 0.5 * nu - 0.125, &ca, &sa);
    double eb = exp(hi) * (1.0 + lo) / sqrt(2.0 * M_PI * x);
    if (!isfinite(eb)) return false;
    double br = eb * (ca * s1r - sa * s1i), bi = eb * (ca * s1i + sa * s1r);
    double s2n, c2n;
    aw_sincospi(2.0 * nu, &s2n, &c2n);
    /* (i/pi) e^{2 nu pi i} (kr + i ki) = (1/pi)(i c - s)(kr + i ki) */
    br += (-s2n * kr - c2n * ki) / M_PI;
    bi += (c2n * kr - s2n * ki) / M_PI;
    *out = which == 0 ? br : bi;
    return isfinite(*out);
}

/* Smallest x for the Hankel expansion at order nu: there its smallest term is
 * ~e^{-2x} (needs x >= ~18 for double), and the terms only start to fall once
 * (2k-1)^2 > 4 nu^2, so a large order needs x >= ~nu^2/2 as well. The
 * expansion checks itself (kv_hankel declines when the terms turn first). */
static double kv_asy_x(double nu) { return fmax(18.0, 0.55 * nu * nu); }

/* The middle route: the rotated complex Bessel kernels, at w = s(1+i) (ker,
 * kei) or s(-1+i) (ber, bei), s = x/sqrt 2. *env is the modulus (|J| or |K|
 * at the rotated argument).
 *
 * The double s = hi carries a rounding lo (kv_x_over_sqrt2), and a kernel fed
 * hi answers at the wrong point: the value moves by ~s |F'/F| |lo/hi| -- 0.35 x
 * eps relative, 40 eps at x = 120, where it was the whole error (and the old
 * budget then declined every x >= 120 of a large order). It is corrected to
 * first order, F(hi + lo) = F(hi) (1 + lo (1+i) D), with D the log-derivative
 * along s from the uniform (Debye) form, accurate to O(1/|v|^2) -- far more
 * than a ~1e-14 correction needs:
 *   ker/kei  F = K_nu(v),                 D = -sqrt(1 + nu^2/v^2) - v/(2 (v^2 + nu^2)),
 *   ber/bei  F = J_nu(v e^{i pi/2}) = e^{i nu pi/2} I_nu(v),
 *                                         D = +sqrt(1 + nu^2/v^2) - v/(2 (v^2 + nu^2)),
 * v = s(1+i) in both (J_nu(w) = e^{i nu pi/2} I_nu(w e^{-i pi/2}) along this
 * ray, and d/ds of w = s(-1+i) is (-1+i) = (1+i) e^{i pi/2}). */
static void kv_csqrt(double re, double im, double* sr, double* si) {
    double m = hypot(re, im);
    double a = sqrt(0.5 * (m + fabs(re)));
    if (a == 0.0) { *sr = *si = 0.0; return; }
    double b = 0.5 * im / a;
    if (re >= 0.0) { *sr = a; *si = b; }
    else { *sr = fabs(b); *si = im >= 0.0 ? a : -a; }
}

static bool kv_rotated(int which, double nu, double x, double* out, double* env) {
    double hi, lo, rr, ri;
    kv_x_over_sqrt2(x, &hi, &lo);
    if (which <= 1) {
        if (!sf_bessel_j_c(nu, -hi, hi, &rr, &ri)) return false;
    } else {
        if (!sf_bessel_k_c(nu, hi, hi, &rr, &ri)) return false;
    }
    if (lo != 0.0 && hi >= 1.0) {
        /* v = hi (1+i): v^2 = 2 i hi^2; 1 + nu^2/v^2 = 1 - i nu^2/(2 hi^2) */
        double h2 = hi * hi, n2 = nu * nu;
        double qr, qi;
        kv_csqrt(1.0, -n2 / (2.0 * h2), &qr, &qi);
        /* v/(2(v^2 + nu^2)) = hi (1+i) / (2 (nu^2 + 2 i hi^2)) */
        double dr = n2, di = 2.0 * h2, den = 2.0 * (dr * dr + di * di);
        double tr = hi * ((dr + di)) / den, ti = hi * ((dr - di)) / den;
        double Dr = (which <= 1 ? qr : -qr) - tr, Di = (which <= 1 ? qi : -qi) - ti;
        /* c = lo (1+i) D */
        double cr = lo * (Dr - Di), ci = lo * (Dr + Di);
        double nr = rr + (rr * cr - ri * ci), ni = ri + (rr * ci + ri * cr);
        rr = nr; ri = ni;
    }
    if (which <= 1) {
        *out = which == 0 ? rr : ri;
    } else {
        double sn, cs;                         /* e^(-nu pi i/2) = cs - i sn */
        aw_sincospi(0.5 * nu, &sn, &cs);
        *out = which == 2 ? cs * rr + sn * ri : cs * ri - sn * rr;
    }
    *env = hypot(rr, ri);
    return isfinite(*out);
}

/* x from which the pair oscillates through zeros, so that an answer may be
 * judged against the modulus rather than its own size. */
static double kv_osc_x(double nu) { return fmax(1.0, 0.5 * fabs(nu)); }

static bool kelvin_pos(int which, double nu, double x, double* out) {
    if (x >= kv_asy_x(nu) && kv_asymptotic(which, nu, x, out)) return true;
    bool osc = x >= kv_osc_x(nu);
    double best = 0.0, berr = HUGE_VAL, scale = 0.0;
    bool have = false;
    /* the series: at small x, and below the oscillatory range, where its
     * terms fall from the start (the hump is at k ~ x^2/(4 |nu|)) */
    if (x <= (which <= 1 ? KV_SER_X : KV_SER_XK) || !osc) {
        double vr, vi, er, ei;
        bool ok;
        if (which <= 1) {
            ok = kv_ber_series(nu, x, &vr, &vi, &er, &ei);
        } else if (ak_is_int(nu)) {
            int n = (int)fabs(nu);
            ok = n <= 400 && kv_ker_series_int(n, x, &vr, &vi, &er, &ei);
            if (ok && nu < 0.0 && (n & 1)) { vr = -vr; vi = -vi; }   /* (-1)^n */
        } else {
            ok = kv_ker_series_frac(nu, x, &vr, &vi, &er, &ei);
        }
        if (ok) {
            /* The series' estimate is honest component by component (the
             * sum of that part's own |terms|), so it may be judged against
             * the modulus everywhere -- which is what lets it answer at a
             * zero below the oscillatory range (ker_{0.3} at x = 0.95,
             * kei_{10.5} at x = 3.7: the first zeros can come before x = nu/2,
             * and a decline there sent a whole packed array down the List
             * path). */
            double v = (which & 1) ? vi : vr, e = (which & 1) ? ei : er;
            double sc = fmax(fabs(v), hypot(vr, vi));
            if (e <= 4.0 * AK_EPS * fabs(v)) { *out = v; return true; }
            best = v; berr = e; scale = sc; have = true;
        }
    }
    double mv, menv;
    if (kv_rotated(which, nu, x, &mv, &menv)) {
        /* ~4 eps of the modulus from the kernel (the argument's rounding is
         * corrected in kv_rotated), growing slowly with the argument */
        double me = (4.0 + 0.02 * x) * AK_EPS * menv;
        double sc = osc ? fmax(fabs(mv), menv) : fabs(mv);
        /* the rotated value, only where its estimate passes on its own scale
         * (below the oscillatory range a part many orders under the modulus
         * is rounding noise, and its estimate -- relative to the modulus --
         * would not show it) */
        if (me <= KV_BUDGET * sc && (!have || me < berr || !(berr <= KV_BUDGET * scale))) {
            best = mv; berr = me; scale = sc; have = true;
        }
    }
    if (!have || !(berr <= KV_BUDGET * scale) || best == 0.0) return false;
    *out = best;
    return true;
}

bool sf_machine_kelvin(int which, double nu, double x, double* out) {
    if (!isfinite(nu) || !isfinite(x)) return false;
    if (x == 0.0) {
        switch (which) {
        case 0: if (nu == 0.0) { *out = 1.0; return true; }
                if (nu > 0.0) { *out = 0.0; return true; } return false;
        case 1: if (nu >= 0.0) { *out = 0.0; return true; } return false;
        case 2: if (fabs(nu) == 2.0) { *out = 0.5; return true; } return false;
        default: if (nu == 0.0) { *out = -M_PI / 4.0; return true; } return false;
        }
    }
    if (x < 0.0) {
        if (which >= 2) return false;           /* on the ker/kei cut: complex */
        if (!ak_is_int(nu)) return false;
        double flip = fmod(fabs(nu), 2.0) == 1.0 ? -1.0 : 1.0;
        if (!kelvin_pos(which, nu, -x, out)) return false;
        *out *= flip;
        return true;
    }
    if (which <= 1 && nu < 0.0 && ak_is_int(nu)) {
        /* ber_{-n} = (-1)^n ber_n: the series' 1/Gamma(nu+1) has poles */
        double flip = fmod(-nu, 2.0) == 1.0 ? -1.0 : 1.0;
        if (!kelvin_pos(which, -nu, x, out)) return false;
        *out *= flip;
        return true;
    }
    return kelvin_pos(which, nu, x, out);
}
