/* Machine-precision kernels for the zeta family -- see sf_machine_zeta.h.
 *
 * Algorithms (all in raw double / double re-im; no <complex.h>):
 *
 *  - Riemann and Hurwitz zeta: Euler-Maclaurin summation (DLMF 25.11.5 /
 *    25.2.9).  The direct sum runs to w = a + N with w >= W(s), W chosen so the
 *    Bernoulli correction series converges geometrically (its term ratio is
 *    about |s + 2k|^2 / (2 pi w)^2); the correction is truncated adaptively at
 *    2^-56 of the running total.  Integer real s returns tabulated constants
 *    (zeta(2..64), zeta(0..-60)); s >= 20 sums the Dirichlet series directly.
 *    Real s < 1/2 uses the functional equation (DLMF 25.4.1)
 *        zeta(s) = 2^s pi^(s-1) sin(pi s/2) Gamma(1-s) zeta(1-s),
 *    with sin(pi s/2) reduced exactly in s (so the trivial zeros keep their
 *    relative accuracy), (2 pi)^s formed from an exact two-product, and the
 *    rounding of 1-s corrected to first order in Gamma and zeta. Complex
 *    Re s < 1/2 declines (see sf_zeta_c).
 *
 *  - Dilogarithm Li_2: the Bernoulli series in u = -log(1-z)
 *        Li_2(z) = Sum_{n>=0} B_n u^(n+1)/(n+1)!        (|u| < 2 pi)
 *    ('t Hooft & Veltman, Nucl. Phys. B153 (1979) 365; Crandall, "Note on fast
 *    polylogarithm computation", 2006), after the maps
 *        z -> 1/z   Li_2(z) = -Li_2(1/z) - pi^2/6 - log^2(-z)/2      (|z| > 1)
 *        z -> 1-z   Li_2(z) = pi^2/6 - log z log(1-z) - Li_2(1-z)   (Re z > 1/2)
 *    which land every z in |z| <= 1, Re z <= 1/2, where |u| <= 1.25 and the
 *    series needs at most ~14 terms.
 *
 *  - PolyLog Li_s, real s: the defining power series for |z| <= 1/2; the
 *    Jonquiere expansion in mu = log z (DLMF 25.12.12 for integer s, 25.12.11
 *    otherwise) for |mu| < 3.6; for integer s and larger |z| the inversion
 *    formula (DLMF 25.12.13 / Crandall eq. 1.4)
 *        Li_n(z) = (-1)^(n-1) Li_n(1/z) - (2 pi i)^n/n! B_n(1/2 + log(-z)/(2 pi i)).
 *
 *  - LerchPhi: the defining series Sum z^k (k+a)^-s, |z| < 1; for a large a
 *    (and on the unit circle, after peeling head terms) the Watson-lemma
 *    expansion Phi ~ a^-s Sum d_n (s)_n a^-n of DLMF 25.14.5, which also
 *    continues to 1 < |z| <= 4 off the cut (zm_lerch_large_a).
 *
 * Branch cut convention (matches the MPFR path and Mathematica): PolyLog's cut
 * is [1, Infinity), and a real z on it takes the value from below the cut.
 */
#include "sf_machine_zeta.h"
#include "sf_machine.h"   /* sf_machine_lerchphi, sf_machine_polylog */

#include "flint_num_bridge.h"   /* flint_polylog_d: the last resort */
#include <math.h>
#include <float.h>
#include <stdlib.h>   /* malloc: the Riemann-Siegel sieve above t ~ 4e5 */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* pi^2/6 split into a double and its rounding residual, so pi^2/6 - (...)
 * stays accurate to ~0.5 ulp where the subtraction is the whole answer. */
#define ZM_PI2_6_HI 1.6449340668482264
#define ZM_PI2_6_LO 3.040672350398476e-17
#define ZM_LN2PI_HI 1.8378770664093456      /* log(2 pi) */
#define ZM_LN2PI_LO (-7.756588316134483e-17)
#define ZM_EPS      1.3877787807814457e-17  /* 2^-56: correction cut-off */

/* B_2k / (2k)!, k = 1..25 (Euler-Maclaurin correction coefficients). */
static const double ZM_B2K_FACT[25] = {
    8.33333333333333333333e-2, -1.38888888888888888889e-3, 3.30687830687830687831e-5,
    -8.26719576719576719577e-7, 2.08767569878680989792e-8, -5.28419013868749318485e-10,
    1.33825365306846788328e-11, -3.38968029632258286683e-13, 8.58606205627784456414e-15,
    -2.17486869855806187304e-16, 5.5090028283602295152e-18, -1.39544646858125233407e-19,
    3.53470703962946747169e-21, -8.9535174270375468504e-23, 2.26795245233768306031e-24,
    -5.74479066887220244526e-26, 1.45517247561486490187e-27, -3.68599494066531017818e-29,
    9.33673425709504467203e-31, -2.36502241570062993456e-32, 5.99067176248213430466e-34,
    -1.51745488446829026171e-35, 3.84375812545418823223e-37, -9.73635307264669103527e-39,
    2.46624704420068095711e-40
};

/* B_2k / (2k+1)!, k = 1..16: the dilogarithm's Bernoulli series. */
static const double ZM_DILOG_C[16] = {
    2.77777777777777777778e-2, -2.77777777777777777778e-4, 4.72411186696900982615e-6,
    -9.18577307466196355085e-8, 1.8978869988970999072e-9, -4.06476164514422552681e-11,
    8.92169102045645255522e-13, -1.99392958607210756872e-14, 4.51898002961991819165e-16,
    -1.03565176121812470145e-17, 2.39521862102618674574e-19, -5.58178587432500933628e-21,
    1.30915075541832128581e-22, -3.08741980242674029324e-24, 7.31597565270220342036e-26,
    -1.74084565723400074099e-27
};

/* zeta(n), n = 2..64. */
static const double ZM_ZPOS[63] = {
    1.64493406684822643647, 1.2020569031595942854, 1.08232323371113819152,
    1.03692775514336992633, 1.01734306198444913971, 1.00834927738192282684,
    1.00407735619794433938, 1.00200839282608221442, 1.00099457512781808534,
    1.00049418860411946456, 1.0002460865533080483, 1.00012271334757848915,
    1.00006124813505870483, 1.00003058823630702049, 1.00001528225940865187,
    1.00000763719763789976, 1.00000381729326499984, 1.00000190821271655394,
    1.0000009539620338728, 1.00000047693298678781, 1.00000023845050272773,
    1.00000011921992596531, 1.00000005960818905126, 1.00000002980350351465,
    1.00000001490155482837, 1.00000000745071178984, 1.00000000372533402479,
    1.00000000186265972351, 1.00000000093132743242, 1.0000000004656629065,
    1.00000000023283118337, 1.00000000011641550173, 1.00000000005820772088,
    1.00000000002910385044, 1.00000000001455192189, 1.00000000000727595984,
    1.00000000000363797955, 1.00000000000181898965, 1.00000000000090949478,
    1.00000000000045474738, 1.00000000000022737368, 1.00000000000011368684,
    1.00000000000005684342, 1.00000000000002842171, 1.00000000000001421085,
    1.00000000000000710543, 1.00000000000000355271, 1.00000000000000177636,
    1.00000000000000088818, 1.00000000000000044409, 1.00000000000000022204,
    1.00000000000000011102, 1.00000000000000005551, 1.00000000000000002776,
    1.00000000000000001388, 1.00000000000000000694, 1.00000000000000000347,
    1.00000000000000000173, 1.00000000000000000087, 1.00000000000000000043,
    1.00000000000000000022, 1.00000000000000000011, 1.00000000000000000005
};

/* zeta(-n), n = 0..60 (= -B_{n+1}/(n+1); zero at the negative even integers). */
static const double ZM_ZNEG[61] = {
    -5.0e-1, -8.33333333333333333333e-2, 0.0, 8.33333333333333333333e-3, 0.0,
    -3.96825396825396825397e-3, 0.0, 4.16666666666666666667e-3, 0.0,
    -7.57575757575757575758e-3, 0.0, 2.10927960927960927961e-2, 0.0,
    -8.33333333333333333333e-2, 0.0, 4.43259803921568627451e-1, 0.0,
    -3.0539543302701197438, 0.0, 2.64562121212121212121e+1, 0.0,
    -2.81460144927536231884e+2, 0.0, 3.60751054639804639805e+3, 0.0,
    -5.48275833333333333333e+4, 0.0, 9.74936823850574712644e+5, 0.0,
    -2.00526957966880789461e+7, 0.0, 4.72384867721629901961e+8, 0.0,
    -1.26357247959166666667e+10, 0.0, 3.80879311252453688116e+11, 0.0,
    -1.28508504993050833333e+13, 0.0, 4.82414483548501703716e+14, 0.0,
    -2.00403106565162527381e+16, 0.0, 9.1677436031953307757e+17, 0.0,
    -4.59798883436565034904e+19, 0.0, 2.51804719214510956971e+21, 0.0,
    -1.50017334921539287337e+23, 0.0, 9.68995788746359406565e+24, 0.0,
    -6.76458823792928209909e+26, 0.0, 5.08906594686622896898e+28, 0.0,
    -4.11472887925579786977e+30, 0.0, 3.56665820953755561097e+32, 0.0
};

/* Bernoulli numbers B_0..B_40 (Bernoulli polynomials for PolyLog inversion). */
static const double ZM_BN[41] = {
    1.0, -5.0e-1, 1.66666666666666666667e-1, 0.0, -3.33333333333333333333e-2, 0.0,
    2.38095238095238095238e-2, 0.0, -3.33333333333333333333e-2, 0.0,
    7.57575757575757575758e-2, 0.0, -2.53113553113553113553e-1, 0.0,
    1.16666666666666666667, 0.0, -7.09215686274509803922, 0.0,
    5.49711779448621553885e+1, 0.0, -5.29124242424242424242e+2, 0.0,
    6.19212318840579710145e+3, 0.0, -8.65802531135531135531e+4, 0.0,
    1.42551716666666666667e+6, 0.0, -2.7298231067816091954e+7, 0.0,
    6.01580873900642368384e+8, 0.0, -1.51163157670921568627e+10, 0.0,
    4.29614643061166666667e+11, 0.0, -1.37116552050883327722e+13, 0.0,
    4.88332318973593166667e+14, 0.0, -1.92965793419400681486e+16
};


/* ------------------------------------------------------------------------ */
/* Small complex helpers (re, im pairs)                                      */
/* ------------------------------------------------------------------------ */

static void zm_mul(double ar, double ai, double br, double bi, double* r, double* i) {
    double t = ar * br - ai * bi;
    *i = ar * bi + ai * br;
    *r = t;
}

/* a / b by Smith's algorithm (no spurious overflow, no __divdc3). */
static void zm_div(double ar, double ai, double br, double bi, double* r, double* i) {
    if (fabs(br) >= fabs(bi)) {
        double q = bi / br, d = br + bi * q;
        double rr = (ar + ai * q) / d;
        *i = (ai - ar * q) / d;
        *r = rr;
    } else {
        double q = br / bi, d = bi + br * q;
        double rr = (ar * q + ai) / d;
        *i = (ai * q - ar) / d;
        *r = rr;
    }
}

static void zm_log(double xr, double xi, double* r, double* i) {
    *r = log(hypot(xr, xi));
    *i = atan2(xi, xr);
}

static void zm_exp(double xr, double xi, double* r, double* i) {
    double m = exp(xr);
    *r = m * cos(xi);
    *i = m * sin(xi);
}

/* log(x) for a finite x > 0 as a double-double hi + lo, accurate to ~2^-70
 * absolute: x = 2^e m with m in [1/Sqrt[2], Sqrt[2]), log m = 2 atanh(u),
 * u = (m - 1)/(m + 1), with u and u^3/3 carried in double-double and the
 * rest of the series (|u|^5/5 < 2^-14 |u|) in double. e ln 2 uses the
 * 32-bit ln2_hi, so e * ln2_hi is exact. */
static void zm_log_dd(double x, double* hi, double* lo) {
    static const double LN2_HI = 6.93147180369123816490e-01;
    static const double LN2_LO = 1.90821492927058770002e-10;
    int e;
    double m = frexp(x, &e);                       /* m in [0.5, 1) */
    if (m < 0.70710678118654752440) { m *= 2.0; e--; }
    double num = m - 1.0;                           /* exact (Sterbenz) */
    double den = m + 1.0, bb = den - m;
    double den_lo = (m - (den - bb)) + (1.0 - bb);  /* den + den_lo = m + 1 */
    double q = num / den;
    double ql = (fma(-q, den, num) - q * den_lo) / den;   /* u = q + ql */
    double u2 = q * q, u2e = fma(q, q, -u2);
    double u3 = u2 * q, u3e = fma(u2, q, -u3) + u2e * q;
    double d3 = u3 / 3.0, d3e = (fma(-d3, 3.0, u3) + u3e) / 3.0;
    double t = 1.0 / 23.0;
    for (int k = 21; k >= 5; k -= 2) t = t * u2 + 1.0 / (double)k;
    double tail = u3 * u2 * t;                       /* u^5 (1/5 + u^2/7 + ...) */
    double a = (double)e * LN2_HI, b = 2.0 * q;
    double h = a + b, bv = h - a;
    double err = (a - (h - bv)) + (b - bv);
    *hi = h;
    *lo = err + (double)e * LN2_LO + 2.0 * (ql + d3 + (d3e + tail));
}

/* w^-s for complex w, complex s (principal branch). A positive real w takes
 * the cheaper real-log route, with the phase s_i log w formed in
 * double-double and reduced mod 2 pi before the sin/cos: a rounded
 * log w carries an absolute error ~2^-53 log w that the phase multiplies by
 * |s_i| -- Zeta[2. + 1000. I] lost 2-3 digits that way (Zeta#1 of the
 * 2026-11 audit). */
static void zm_pow_neg(double wr, double wi, double sr, double si, double* r, double* i) {
    if (wi == 0.0 && wr > 0.0) {
        if (si != 0.0) {
            double Lh, Ll;
            zm_log_dd(wr, &Lh, &Ll);
            double p = si * Lh;
            if (fabs(p) < 6.0e6) {
                /* 2 pi = C1 + C2 + C3 (Cody-Waite, 33-bit parts) */
                static const double C1 = 6.28318530693650245667e+00;
                static const double C2 = 2.43084020252158639064e-10;
                static const double C3 = 8.08906499484466582320e-21;
                double pe = fma(si, Lh, -p) + si * Ll;
                double n = nearbyint(p * 0.15915494309189533577);
                double r1 = p - n * C1;                 /* exact */
                double w = n * C2;                      /* exact */
                double r2 = r1 - w;
                double e2 = (r1 - r2) - w;
                double ph = r2 + ((e2 - n * C3) + pe);  /* s_i log w mod 2 pi */
                double m = exp(-(sr * Lh + sr * Ll));
                *r = m * cos(ph);
                *i = -m * sin(ph);
                return;
            }
        }
        double L = log(wr);
        double m = exp(-sr * L), ph = -si * L;
        *r = m * cos(ph);
        *i = m * sin(ph);
        return;
    }
    double Lr, Li;
    zm_log(wr, wi, &Lr, &Li);
    zm_exp(-(sr * Lr - si * Li), -(sr * Li + si * Lr), r, i);
}

/* w^-s as zm_pow_neg, for LerchPhi's kernels, with the modulus taken as
 * pow(|w|, -Re s) e^(Im s Arg w): libm's pow is correctly rounded there, where
 * exp(-Re s log|w|) carries |Re s log|w|| ulps (70 at w = 10^20, s = 3/2:
 * LerchPhi[2. I, 1.5, 1.*^20] was off by 22 ulp). The phase of a positive
 * real w comes from zm_pow_neg's double-double reduction; otherwise it is
 * -(Re s Arg w + Im s log|w|). The zeta kernels keep zm_pow_neg. */
static void zm_pow_neg_lp(double wr, double wi, double sr, double si, double* r, double* i) {
    if (wi == 0.0 && wr > 0.0) {
        double m = pow(wr, -sr);
        if (si == 0.0) { *r = m; *i = 0.0; return; }
        double pr, pi;
        zm_pow_neg(wr, 0.0, 0.0, si, &pr, &pi);       /* e^(-i Im s log w) */
        *r = m * pr; *i = m * pi;
        return;
    }
    /* |w|^2 in double-double: hypot's last-bit rounding, raised to the power
     * -Re s, was |Re s| ulps of the result (12 ulp at s = 20, a = 10^10 +
     * 10^10 I) */
    double th = atan2(wi, wr);
    double p1 = wr * wr, p2 = wi * wi;
    double e1 = fma(wr, wr, -p1), e2 = fma(wi, wi, -p2);
    double q = p1 + p2, bb = q - p1;
    double qe = (p1 - (q - bb)) + (p2 - bb) + e1 + e2;      /* |w|^2 = q + qe */
    double m, Lh, Ll;                                         /* log|w| = Lh + Ll */
    if (isfinite(q) && q >= DBL_MIN) {
        m = pow(q, -0.5 * sr) * (1.0 - 0.5 * sr * qe / q);
        zm_log_dd(q, &Lh, &Ll);
        Ll = 0.5 * (Ll + qe / q);
        Lh *= 0.5;
    } else {
        double mod = hypot(wr, wi);
        m = pow(mod, -sr);
        Lh = log(mod); Ll = 0.0;
    }
    if (si != 0.0) m *= exp(si * th);
    /* the phase -(Re s Arg w + Im s log|w|), with its products' rounding
     * errors kept and the sum reduced mod 2 pi before the sin/cos (as
     * zm_pow_neg does for a real w): a rounded phase of ~10 carried 4 ulp */
    double a1 = sr * th, a1e = fma(sr, th, -a1);
    double a2 = si * Lh, a2e = fma(si, Lh, -a2) + si * Ll;
    double ph = a1 + a2, bv = ph - a1;
    double phe = (a1 - (ph - bv)) + (a2 - bv) + a1e + a2e;
    if (fabs(ph) < 6.0e6) {
        static const double C1 = 6.28318530693650245667e+00;
        static const double C2 = 2.43084020252158639064e-10;
        static const double C3 = 8.08906499484466582320e-21;
        double n = nearbyint(ph * 0.15915494309189533577);
        double r1 = ph - n * C1;                              /* exact */
        double w2 = n * C2;                                   /* exact */
        double r2 = r1 - w2;
        double e2r = (r1 - r2) - w2;
        ph = r2 + ((e2r - n * C3) + phe);
    }
    *r = m * cos(ph);
    *i = -m * sin(ph);
}

/* sin(pi r) and cos(pi r) with exact argument reduction in r (so that the
 * zeros at the integers are relatively accurate). */
static void zm_sincospi(double x, double* s, double* c) {
    double r = x - 2.0 * floor(0.5 * x + 0.5);     /* exact, r in [-1, 1) */
    double sg = 1.0;
    if (r < 0.0) { r = -r; sg = -1.0; }              /* sin odd, cos even */
    double cs = 1.0;
    if (r > 0.5) { r = 1.0 - r; cs = -1.0; }         /* sin(pi-x)=sin x, cos(pi-x)=-cos x */
    double t = M_PI * r;
    if (r == 0.5) { *s = sg; *c = 0.0; return; }
    *s = sg * sin(t);
    *c = cs * cos(t);
}

/* k + a rounded to w, with the exact residual: w + e == k + a (Knuth TwoSum).
 * A term w^-s then picks up the first-order correction (1 - s e / w), which
 * removes the s * (rounding of k + a) error a non-integer a otherwise puts
 * into every Hurwitz / Lerch term. */
static double zm_two_sum(double k, double a, double* e) {
    double w = k + a;
    double bb = w - k;
    *e = (k - (w - bb)) + (a - bb);
    return w;
}

/* (h + l) *= z for a double-double running power h + l (complex, parts
 * (hr, hi) + (lr, li)) and an exact double z: every product's rounding error
 * is recovered with an FMA, so z^k stays accurate to ~2^-100 relative instead
 * of drifting by k/2 ulp. A real z (zi == 0) takes the two-FMA path. */
static void zm_dd_mul(double* hr, double* hi, double* lr, double* li,
                      double zr, double zi) {
    if (zi == 0.0 && *hi == 0.0 && *li == 0.0) {
        double p = *hr * zr;
        double l = fma(*hr, zr, -p) + *lr * zr;
        double q = p + l;
        *lr = l - (q - p);
        *hr = q;
        return;
    }
    double a = *hr, b = *hi;
    double p1 = a * zr, p2 = b * zi, p3 = a * zi, p4 = b * zr;
    double e1 = fma(a, zr, -p1), e2 = fma(b, zi, -p2);
    double e3 = fma(a, zi, -p3), e4 = fma(b, zr, -p4);
    double nr = p1 - p2, ni = p3 + p4;
    double b1 = nr - p1, f1 = (p1 - (nr - b1)) + (-p2 - b1);
    double b2 = ni - p3, f2 = (p3 - (ni - b2)) + (p4 - b2);
    double nlr = (e1 - e2) + f1 + (*lr * zr - *li * zi);
    double nli = (e3 + e4) + f2 + (*lr * zi + *li * zr);
    double qr = nr + nlr, qi = ni + nli;
    *lr = nlr - (qr - nr); *li = nli - (qi - ni);
    *hr = qr; *hi = qi;
}

/* Cancellation guard: a sum whose terms are much larger than its value has
 * lost log2(ratio) bits to rounding before anything else goes wrong; past
 * this ratio the kernel declines and the arbitrary-precision path answers. */
#define ZM_CANCEL_MAX 16.0
/* PolyLog's Jonquiere expansion near an integer order, and its power series
 * for s < 0, cancel with no structure that bounds the error by the ratio
 * alone (the pieces carry the error of zeta and Gamma themselves), so they
 * decline earlier. */
#define ZM_CANCEL_PL 4.0

/* exp(s * log(2 pi)) for real s, with the product formed exactly (two-product)
 * so that a large |s| does not amplify the rounding of s * log(2 pi). */
static double zm_two_pi_pow(double s) {
    double p = s * ZM_LN2PI_HI;
    double e = fma(s, ZM_LN2PI_HI, -p) + s * ZM_LN2PI_LO;
    return exp(p) * (1.0 + e);
}

/* ------------------------------------------------------------------------ */
/* Euler-Maclaurin (Hurwitz) cores                                           */
/* ------------------------------------------------------------------------ */

/* Smallest w = a + N the EM correction series is run at. */
static double zm_em_w(double abs_s) {
    double W = 0.5 * abs_s + 4.0;
    return W < 10.0 ? 10.0 : W;
}

/* Real Hurwitz zeta, real s != 1, real a > 0. */
static bool zm_hurwitz_em_r(double s, double a, double* out) {
    double W = zm_em_w(fabs(s));
    int N = 0;
    if (a < W) {
        double n = ceil(W - a);
        if (n > 1.0e5) return false;
        N = (int)n;
    }
    double sum = 0.0;
    for (int k = N - 1; k >= 0; k--) {                  /* small terms first */
        double e, wk = zm_two_sum((double)k, a, &e);
        double f = pow(wk, -s);
        sum += e != 0.0 ? f * (1.0 - s * e / wk) : f;
    }
    double w = a + (double)N;
    double wps = pow(w, -s);
    double tail = 0.5 * wps;
    double head = w * wps / (s - 1.0);
    double tot = sum + head + tail;
    double t = s * wps / w;                         /* (s)_1 w^(-s-1) */
    double w2 = 1.0 / (w * w);
    double corr = 0.0;
    bool conv = false;
    for (int k = 1; k <= 25; k++) {
        double term = ZM_B2K_FACT[k - 1] * t;
        corr += term;
        if (fabs(term) <= ZM_EPS * fabs(tot)) { conv = true; break; }
        t *= (s + 2.0 * k - 1.0) * (s + 2.0 * k) * w2;
    }
    if (!conv) return false;
    double v = sum + (head + (tail + corr));
    if (!isfinite(v)) return false;
    *out = v;
    return true;
}

/* Complex Hurwitz zeta, complex s != 1, complex a with Re a > 0. */
static bool zm_hurwitz_em_c(double sr, double si, double ar, double ai,
                            double* vr, double* vi) {
    double as = hypot(sr, si);
    if (!(as < 1.0e4)) return false;
    double W = zm_em_w(as);
    int N = 0;
    if (ar < W) {
        double n = ceil(W - ar);
        if (n > 1.0e5) return false;
        N = (int)n;
    }
    double Sr = 0.0, Si = 0.0, A = 0.0;              /* A = Sum |term| */
    for (int k = N - 1; k >= 0; k--) {
        double tr, ti, e;
        double wk = zm_two_sum((double)k, ar, &e);
        zm_pow_neg(wk, ai, sr, si, &tr, &ti);
        if (e != 0.0) {
            /* term *= 1 - s e / w, w = wk + i ai */
            double qr, qi;
            zm_div(e * sr, e * si, wk, ai, &qr, &qi);
            zm_mul(tr, ti, 1.0 - qr, -qi, &tr, &ti);
        }
        Sr += tr; Si += ti;
        A += hypot(tr, ti);
    }
    double wr = ar + (double)N, wi = ai;
    double pr, pi;                                   /* w^-s */
    zm_pow_neg(wr, wi, sr, si, &pr, &pi);
    /* head = w * w^-s / (s - 1) */
    double hr, hi;
    zm_mul(wr, wi, pr, pi, &hr, &hi);
    zm_div(hr, hi, sr - 1.0, si, &hr, &hi);
    double tr = 0.5 * pr, ti = 0.5 * pi;
    double totm = hypot(Sr + hr + tr, Si + hi + ti);
    /* t = s * w^-s / w */
    double ur, ui;
    zm_mul(sr, si, pr, pi, &ur, &ui);
    zm_div(ur, ui, wr, wi, &ur, &ui);
    double w2r, w2i;                                 /* 1 / w^2 */
    zm_mul(wr, wi, wr, wi, &w2r, &w2i);
    zm_div(1.0, 0.0, w2r, w2i, &w2r, &w2i);
    double cr = 0.0, ci = 0.0;
    bool conv = false;
    for (int k = 1; k <= 25; k++) {
        double b = ZM_B2K_FACT[k - 1];
        double er = b * ur, ei = b * ui;
        cr += er; ci += ei;
        if (hypot(er, ei) <= ZM_EPS * totm) { conv = true; break; }
        /* t *= (s + 2k - 1)(s + 2k) / w^2 */
        double fr, fi;
        zm_mul(sr + 2.0 * k - 1.0, si, sr + 2.0 * k, si, &fr, &fi);
        zm_mul(fr, fi, w2r, w2i, &fr, &fi);
        zm_mul(ur, ui, fr, fi, &ur, &ui);
    }
    if (!conv) return false;
    double rr = Sr + (hr + (tr + cr));
    double ri = Si + (hi + (ti + ci));
    if (!isfinite(rr) || !isfinite(ri)) return false;
    /* A complex s / a can make the sum exponentially small against its terms
     * (large Im s with Im a != 0): decline rather than return the noise. */
    A += hypot(hr, hi) + hypot(tr, ti);
    if (A > ZM_CANCEL_MAX * hypot(rr, ri)) return false;
    *vr = rr; *vi = ri;
    return true;
}

/* ------------------------------------------------------------------------ */
/* a <= 0: the symmetric convention, shifted into (0, 1]                     */
/* ------------------------------------------------------------------------ */

/* Largest shift m the head sum below is run for; past it the
 * arbitrary-precision path answers. */
#define ZM_SHIFT_MAX 1.0e7

/* For a real a <= 0 the sums are taken in the symmetric form ((k+a)^2)^(-s/2),
 * i.e. |k+a|^-s, so with m = floor(-a) + 1 (a + m in (0, 1])
 *   Sum_k z^k |k+a|^-s = H + z^m T,   H = Sum_{k<m} z^k |k+a|^-s,
 * and T the principal-branch sum at a + m. This forms H and z^m. The k + a = 0
 * term of an integer a is 0^-s: dropped for Re s > 0, z^k at s = 0, and 0 for
 * Re s < 0 (declined at Re s = 0 != s, which has no value). |k+a| is formed by
 * TwoSum and its power corrected to first order; z^k is a double-double power;
 * the sum is Neumaier-compensated. */
static bool zm_shift_head(double zr, double zi, double sr, double si, double a,
                          double m, bool s0_term,
                          double* Hr, double* Hi, double* Pr, double* Pi) {
    bool real = (zi == 0.0 && si == 0.0);
    double hr = 1.0, hi = 0.0, lr = 0.0, li = 0.0;     /* z^k = h + l */
    double Sr = 0.0, Si = 0.0, cr = 0.0, ci = 0.0;
    for (double k = 0.0; k < m; k += 1.0) {
        double e, wk = zm_two_sum(k, a, &e);
        double tr = 0.0, ti = 0.0;
        if (wk == 0.0 && e == 0.0) {                   /* the 0^-s term */
            if (sr == 0.0 && si != 0.0) return false;
            /* s = 0: 0^0 = 1 for Zeta[0, a]; LerchPhi excludes the
             * k = -a term outright, as its exact path does
             * (LerchPhi[1/2, 0, -2] = 7/4 -- LerchPhi#3). */
            if (sr == 0.0 && s0_term) { tr = hr + lr; ti = hi + li; }
        } else {
            double w = -wk, ew = -e;                   /* |k+a| = w + ew, w > 0 */
            double fr, fi;
            if (si == 0.0) {
                fr = pow(w, -sr); fi = 0.0;
                if (ew != 0.0) fr *= 1.0 - sr * ew / w;
            } else {
                zm_pow_neg(w, 0.0, sr, si, &fr, &fi);
                if (ew != 0.0) zm_mul(fr, fi, 1.0 - sr * ew / w, -si * ew / w, &fr, &fi);
            }
            if (real) { tr = (hr + lr) * fr; ti = 0.0; }
            else zm_mul(hr + lr, hi + li, fr, fi, &tr, &ti);
        }
        double nr = Sr + tr;
        cr += fabs(Sr) >= fabs(tr) ? (Sr - nr) + tr : (tr - nr) + Sr;
        Sr = nr;
        double ni = Si + ti;
        ci += fabs(Si) >= fabs(ti) ? (Si - ni) + ti : (ti - ni) + Si;
        Si = ni;
        if (zr != 1.0 || zi != 0.0) zm_dd_mul(&hr, &hi, &lr, &li, zr, zi);
    }
    *Hr = Sr + cr; *Hi = Si + ci;
    *Pr = hr + lr; *Pi = hi + li;
    return isfinite(*Hr) && isfinite(*Hi);
}

/* m = floor(-a) + 1 for a <= 0, or false past ZM_SHIFT_MAX. */
static bool zm_shift_count(double a, double* m) {
    double mf = floor(-a) + 1.0;
    if (!(mf <= ZM_SHIFT_MAX)) return false;
    *m = mf;
    return true;
}

/* ------------------------------------------------------------------------ */
/* Riemann zeta at large |Im s|: the Riemann-Siegel formula                  */
/* ------------------------------------------------------------------------ */

/* Euler-Maclaurin needs w > |s|/(2 pi), i.e. ~|Im s|/6 head terms, and the
 * head sum cancels ~t^(1/4)-fold: at height 10^5 it declined to the MPFR
 * kernel (0.9 s a call).  Above ZM_RS_TMIN the kernel below answers instead,
 * in ~Sqrt[t/(2 pi)] terms, for any real part in a band around the critical
 * strip.  It is the formula of J. Arias de Reyna ("High precision computation
 * of Riemann's zeta function by the Riemann-Siegel formula, I", Math. Comp. 80
 * (2011) 995-1009), as mpmath's rszeta.py implements it:
 *
 *   zeta(s) = R(s) + chi(s) conj(R(1 - conj s)),     s = sigma + i t, t > 0,
 *   R(s)    = Sum_{n<=N} n^-s + (-1)^(N-1) U a^-sigma Sum_{k<L} C_k(p) a^-k,
 *   a = Sqrt[t/(2 pi)], N = Floor[a], p = 1 - 2 (a - N),
 *   U = Exp[-i (t/2 Log[t/(2 pi)] - t/2 - pi/8)],   chi(s) = Exp[-2 i theta(w)],
 *   w = t - i (sigma - 1/2), theta the Riemann-Siegel theta function;
 *   C_k(p) = Sum_j d^(k)_j(sigma) F^(3k-2j)(p) / (pi^(2k-j) (2i)^j), with F the
 *   entire function (Exp[pi i (z^2/2 + 3/8)] - i Sqrt[2] Cos[pi z/2]) /
 *   (2 Cos[pi z]) (its Taylor coefficients are tabulated) and d the
 *   sigma-dependent recurrence of op. cit. section 3.17.
 *
 * Accuracy.  Every phase is a large number reduced mod 2 pi: t Log[n] reaches
 * 8*10^8 at t = 10^8, so a phase rounded to a double would be wrong in its
 * 8th digit.  The phases are therefore formed in double-double from a
 * logarithm good to ~2^-100 (zm_log_acc) and reduced with a six-part 2 pi;
 * n^-it is formed at the primes only and multiplied up for composite n (a
 * product of unit complex numbers loses an ulp per factor, not t ulps); a, p,
 * theta's leading part and the moduli |chi| = (t/(2 pi))^(1/2 - sigma)(...)
 * and a^-sigma are carried in double-double as well.  Measured against
 * mpmath at 60 digits on the same doubles (tests/test_zeta.c). */
#define ZM_RS_TMIN 500.0
/* 2 theta(t) ~ t Log[t] must stay inside zm_rem_2pi's range (|x| < 1.3e10). */
#define ZM_RS_TMAX 5.0e8
/* The sigma band: |sigma - 1/2| <= this and <= a/2 - 1 (op. cit.). */
#define ZM_RS_DMAX 300.0
/* Correction terms; F^(m) is needed for m <= 3 L - 3. */
#define ZM_RS_LMAX 24
#define ZM_RS_KMAX (3 * ZM_RS_LMAX / 2 + 2)
/* N above this takes the heap for the prime sieve (t > ~4e5). */
#define ZM_RS_NSTACK 256

/* Taylor coefficients c_{2j} of F(z) = Sum_j c_{2j} z^(2j), j = 0..71
 * (mpmath rszeta.coef at 400 bits, rounded to double). */
#define ZM_RS_NC 72
static const double ZM_RS_CRE[ZM_RS_NC] = {
    0.1913417161825449, 0.21862023403876021, 0.06618828774017176,
    -0.006802513023837094, -0.0067838109850517905, -0.0008118626615722327,
    0.00014852676866689845, 3.971650439760735e-05, 2.3278062307252252e-07,
    -7.163625815477553e-07, -5.177423556156473e-08, 6.178963541930869e-09,
    8.940541928977453e-10, -1.695707194963518e-11, -8.163316951282953e-12,
    -1.8925546592706103e-13, 4.6637116296008625e-14, 2.6109215079890685e-15,
    -1.675336536372132e-16, -1.7062132614058632e-17, 2.8756016707161996e-19,
    7.447650681605753e-20, 6.282686358510708e-22, -2.360647625071713e-22,
    -6.63453468151981e-24, 5.526719997560709e-25, 2.7498231887637325e-26,
    -9.115688251159012e-28, -7.84470186886044e-29, 7.919817544119006e-31,
    1.717310362718602e-31, 8.510516750158508e-34, -2.9975596524789083e-34,
    -5.243841377047226e-36, 4.211067589174661e-37, 1.2923519298859778e-38,
    -4.673819687444993e-40, -2.2847096126218506e-41, 3.772798697382695e-43,
    3.2309079427925244e-44, -1.3941164374376023e-46, -3.804472338043379e-47,
    -1.8900728501624485e-49, 3.792813514337617e-50, 5.058014301198256e-52,
    -3.210106836283472e-53, -7.153223556992548e-55, 2.2776852002593256e-56,
    7.72711942995603e-58, -1.296707169590812e-59, -6.947468369322094e-61,
    5.065165097364202e-63, 5.378878022618588e-64, -1.0221163043442099e-67,
    -3.6430350752206546e-67, -2.1456725718765534e-69, 2.1719539494564496e-70,
    2.562053528958307e-72, -1.1381775247097441e-73, -2.088877490791468e-75,
    5.181754316791012e-77, 1.391555004295917e-78, -1.9842907674987158e-80,
    -8.011165200824642e-82, 5.807215287942161e-84, 4.0855109043042995e-85,
    -7.751837119306014e-88, -1.8687154219476384e-88, -4.969482402447917e-91,
    7.71111857096867e-92, 5.355749773003158e-94, -2.8733531026242956e-95
};
static const double ZM_RS_CIM[ZM_RS_NC] = {
    -0.24516701493090415, -0.036933834884962956, 0.06353439385614602,
    0.027223912663570066, 0.001385760877106652, -0.001189449446101378,
    -0.00021269820192893323, 1.1171327401990151e-05, 5.87285839865207e-06,
    2.498212552923518e-07, -7.308700305101552e-08, -7.53679144816402e-09,
    4.1044257973312284e-10, 9.106559550294084e-11, 4.3480990952496187e-13,
    -6.52091326154013e-13, -2.574698839194822e-14, 2.9783351960862874e-15,
    2.241756964196517e-16, -7.993661378773457e-18, -1.1768943516467545e-18,
    3.424141569957982e-21, 4.354432465678006e-21, 8.042677010875067e-23,
    -1.187404814328495e-23, -4.533873522499421e-25, 2.3622132419636895e-26,
    1.524413235942887e-27, -3.0537676963256187e-29, -3.7815907075540576e-30,
    7.636679842553593e-33, 7.372397943589341e-33, 8.353560735145064e-35,
    -1.1548379716377026e-35, -2.7493469328542347e-37, 1.448843596340657e-38,
    5.6106598232391615e-40, -1.3966922082756917e-41, -8.805819031464555e-43,
    8.689265480319489e-45, 1.1327617267509538e-45, 6.121338093808064e-49,
    -1.225917996210053e-48, -1.1246051243202504e-50, 1.1266249089369788e-51,
    1.9868100511680169e-53, -8.755761001690951e-55, -2.4137455694352547e-56,
    5.614741328593284e-58, 2.364272491307093e-59, -2.7445014476696414e-61,
    -1.9671118923381142e-62, 6.978457097863818e-65, 1.4226269983009644e-65,
    4.153189646728057e-68, -9.037304080372613e-69, -7.968349794422301e-71,
    5.054976427273605e-72, 7.547746755110675e-74, -2.474858441941176e-75,
    -5.503716364160147e-77, 1.0398061225581512e-78, 3.393710609516791e-80,
    -3.552200406109772e-82, -1.8349784443240838e-83, 8.133019635897689e-86,
    8.852994336198969e-87, 3.925697261687537e-90, -3.844562650598094e-90,
    -1.8487287072971387e-92, 1.5078075857908924e-93, 1.3757628614879677e-95
};

/* Double-double helpers (h + l, |l| <= ulp(h)/2). */
static double zm_tsum(double a, double b, double* e) {
    double s = a + b, bb = s - a;
    *e = (a - (s - bb)) + (b - bb);
    return s;
}
static void zm_ddmul(double ah, double al, double bh, double bl, double* h, double* l) {
    double p = ah * bh;
    double e = fma(ah, bh, -p) + (ah * bl + al * bh);
    double s = p + e;
    *l = e - (s - p);
    *h = s;
}
static void zm_ddadd(double ah, double al, double bh, double bl, double* h, double* l) {
    double e, s = zm_tsum(ah, bh, &e);
    e += al + bl;
    double r = s + e;
    *l = e - (r - s);
    *h = r;
}

/* log(x), x > 0 finite and normal, as h + l with an absolute error ~2^-100:
 * x = 2^e m, m in [1/Sqrt[2], Sqrt[2]), log m = 2 atanh(u), u = (m-1)/(m+1),
 * the series in u^2 summed in double-double for its first nine terms and in
 * double beyond (where a double's rounding is below 2^-104 of the total);
 * e log 2 from a three-part log 2 whose 30-bit leading parts make e*L1 and
 * e*L2 exact.  zm_log_dd's 2^-70 is not enough once t Log[n] reaches 10^8. */
static void zm_log_acc(double x, double* hi, double* lo) {
    static const double L1 = 0x1.62e42ff000000p-1;
    static const double L2 = -0x1.718432a800000p-35;
    static const double L3 = 0x1.93c7673007e5fp-65;
    int e;
    double m = frexp(x, &e);
    if (m < 0.70710678118654752440) { m *= 2.0; e--; }
    double num = m - 1.0;                               /* exact (Sterbenz) */
    double den = m + 1.0, bb = den - m;
    double den_lo = (m - (den - bb)) + (1.0 - bb);
    double uh = num / den;
    double ul = (fma(-uh, den, num) - uh * den_lo) / den;
    double u2h, u2l;
    zm_ddmul(uh, ul, uh, ul, &u2h, &u2l);
    double t = 1.0 / 45.0;                              /* k = 22 */
    for (int k = 21; k >= 9; k--) t = t * u2h + 1.0 / (double)(2 * k + 1);
    double sh = t, sl = 0.0;
    for (int k = 8; k >= 0; k--) {
        double ph, pl, d = (double)(2 * k + 1);
        double ch = 1.0 / d, cl = fma(-ch, d, 1.0) / d;  /* 1/d in double-double */
        zm_ddmul(sh, sl, u2h, u2l, &ph, &pl);
        zm_ddadd(ph, pl, ch, cl, &sh, &sl);
    }
    double lh, ll;
    zm_ddmul(uh, ul, sh, sl, &lh, &ll);
    lh *= 2.0; ll *= 2.0;
    double E = (double)e, el;
    double eh = zm_tsum(E * L1, E * L2, &el);           /* both products exact */
    el += E * L3;
    zm_ddadd(eh, el, lh, ll, hi, lo);
}

/* (h + l) mod 2 pi, into about [-pi, pi], for |h| < 1.3e10: 2 pi in six
 * parts, the first five of 22 bits so that n P_i is exact for n < 2^31, the
 * partial remainders accumulated in double-double.  Error ~2^-80. */
static double zm_rem_2pi(double h, double l) {
    static const double P1 = 0x1.921fb80000000p+2, P2 = -0x1.5ddea00000000p-21;
    static const double P3 = 0x1.1846980000000p-42, P4 = 0x1.3198a00000000p-67;
    static const double P5 = 0x1.701b800000000p-90, P6 = 0x1.cd129024e088ap-113;
    double n = nearbyint(h * 0.15915494309189533577);
    double r = h - n * P1;                              /* exact */
    double c = l, e;
    r = zm_tsum(r, -n * P2, &e); c += e;
    r = zm_tsum(r, -n * P3, &e); c += e;
    r = zm_tsum(r, -n * P4, &e); c += e;
    c -= n * P5 + n * P6;
    return r + c;
}

/* Number of correction terms for one side (mpmath rszeta.Rzeta_simul, II
 * section 3.2): the least L with 3 c Gamma(L/2) (b a)^-L < eps a^sigma / 6.
 * `slack` (a log) loosens eps for the side that is scaled down in the sum:
 * zeta = R(s) + chi(s) conj(R(1 - conj s)) with |chi| = a^(1 - 2 sigma)
 * (1 + O(1/t)), so far from the critical line one side contributes only
 * a^-|1 - 2 sigma| of the other's size and needs that much less accuracy --
 * without it sigma = 20.5 asked for L > 30 on the small side. */
static int zm_rs_terms(double sig, double a, double slack) {
    double b, lc;
    if (sig > 0.0) { b = 2.0;     lc = sig * 2.1972245773362196 - 1.4912958634096852; }
    else           { b = 2.25158; lc = -sig * 0.6931471805599453 - 1.4912958634096852; }
    double lim = -58.0 * 0.6931471805599453 + sig * log(a) - 0.6931471805599453 - 1.0986122886681098
               + slack;
    double lba = log(b * a);
    for (int L = 1; L <= ZM_RS_LMAX + 1; L++)
        if (1.0986122886681098 + lc + lgamma(0.5 * L) - L * lba < lim) return L < 2 ? 2 : L;
    return ZM_RS_LMAX + 1;
}

/* Sum_{k<L} C_k(p) a^-k for real part `sig` (op. cit. eqs. (3.x); mpmath's
 * xd / xtcoef / xterm / xrssum), given Fp[m] = F^(m)(p), m <= 3L - 3. */
static void zm_rs_corr(double sig, int L, double a, const double* Fr, const double* Fi,
                       double* rr, double* ri) {
    static const double IPI = 0.31830988618379067154;
    double d[ZM_RS_LMAX][ZM_RS_KMAX];
    double fq[ZM_RS_KMAX];                              /* (2j)!/j! */
    double ps = 1.0 - 2.0 * sig;
    fq[0] = 1.0;
    for (int j = 1; j < ZM_RS_KMAX; j++) fq[j] = fq[j - 1] * 2.0 * (2.0 * j - 1.0);
    for (int n = 0; n < L; n++)
        for (int k = 0; k < ZM_RS_KMAX; k++) d[n][k] = 0.0;
    d[0][0] = 1.0;
    for (int n = 1; n < L; n++) {
        int kt = 3 * n / 2, kp = 3 * (n - 1) / 2;
        for (int k = 0; k <= kt; k++) {
            int m = 3 * n - 2 * k;
            if (m != 0) {
                double v = 0.0;
                if (k >= 2 && k - 2 <= kp) v -= (double)(m + 1) * d[n - 1][k - 2];
                if (k <= kp)               v += d[n - 1][k] / (4.0 * m);
                if (k >= 1 && k - 1 <= kp) v += ps * d[n - 1][k - 1] / (2.0 * m);
                d[n][k] = v;
            } else {
                double v = 0.0;
                for (int r = 0; r < k; r++)
                    v += (((k - r) & 1) ? -1.0 : 1.0) * d[n][r] * fq[k - r];
                d[n][k] = -v;
            }
        }
    }
    double ia = 1.0 / a, sr = 0.0, si = 0.0;
    for (int n = L - 1; n >= 0; n--) {                  /* small terms first */
        double tr = 0.0, ti = 0.0;
        double ip = 1.0;                                /* pi^-(2n-k), from k = 2n down */
        for (int j = 0; j < 2 * n - 3 * n / 2; j++) ip *= IPI;
        for (int k = 3 * n / 2; k >= 0; k--) {
            /* d F^(3n-2k) / (pi^(2n-k) (2i)^k) */
            double w = d[n][k] * ip * ldexp(1.0, -k);
            double xr = w * Fr[3 * n - 2 * k], xi = w * Fi[3 * n - 2 * k];
            switch (k & 3) {                            /* times (-i)^k */
                case 0: tr += xr; ti += xi; break;
                case 1: tr += xi; ti -= xr; break;
                case 2: tr -= xr; ti -= xi; break;
                default: tr -= xi; ti += xr; break;
            }
            ip *= IPI;
        }
        double an = pow(ia, (double)n);
        sr += tr * an; si += ti * an;
    }
    *rr = sr; *ri = si;
}

/* zeta(sigma + i t) for t > 0 by the formula above; false outside its
 * domain (the caller then takes the Euler-Maclaurin or MPFR path). */
static bool zm_zeta_rs(double sig, double t, double* vr, double* vi) {
    static const double IPI2H = 0x1.45f306dc9c883p-3, IPI2L = -0x1.6b01ec5417056p-57;
    static const double LPI2H = 0x1.d67f1c864beb5p+0, LPI2L = -0x1.65b5a1b7ff5dfp-54;
    static const double PI_8 = 0x1.921fb54442d18p-2;
    if (!(t >= ZM_RS_TMIN && t <= ZM_RS_TMAX)) return false;
    double del = sig - 0.5;
    if (!(fabs(del) <= ZM_RS_DMAX)) return false;

    /* a = Sqrt[t/(2 pi)] in double-double; N, p. */
    double qh, ql;
    zm_ddmul(t, 0.0, IPI2H, IPI2L, &qh, &ql);
    double ah = sqrt(qh);
    double al = (fma(-ah, ah, qh) + ql) / (2.0 * ah);
    double Nf = floor(ah);
    if (Nf == ah && al < 0.0) Nf -= 1.0;
    double frac = (ah - Nf) + al;
    double p = 1.0 - 2.0 * frac;
    if (fabs(del) > 0.5 * ah - 1.0) return false;

    double la = log(ah), sl = (1.0 - 2.0 * sig) * la;
    int Lx = zm_rs_terms(sig, ah, sl > 0.0 ? sl : 0.0);
    int Ly = zm_rs_terms(1.0 - sig, ah, sl < 0.0 ? -sl : 0.0);
    int L = Lx > Ly ? Lx : Ly;
    /* Op. cit. also asks 3 L < 2 a^2 / 25, a condition of its error bound's
     * proof; the expansion is accurate well past it (measured: every point of
     * t in [200, 3000], sigma in [-3, 10] within 1e-15 absolute of mpmath, at
     * L up to 24), so only L's own cap applies. */
    /* ... and 3 L + 2 + sigma >= 0 on each side, which a far-off sigma meets
     * by taking more terms. */
    while (3.0 * L + 2.0 + sig < 0.0 || 3.0 * L + 3.0 - sig < 0.0) L++;
    if (L > ZM_RS_LMAX) return false;

    /* Fp[m] = F^(m)(p), m <= 3L - 3, from the Taylor table. */
    double Fr[3 * ZM_RS_LMAX], Fi[3 * ZM_RS_LMAX];
    {
        double cr[2 * ZM_RS_NC], ci[2 * ZM_RS_NC];
        int K = 2 * ZM_RS_NC;
        for (int j = 0; j < ZM_RS_NC; j++) {
            cr[2 * j] = ZM_RS_CRE[j]; ci[2 * j] = ZM_RS_CIM[j];
            cr[2 * j + 1] = 0.0;      ci[2 * j + 1] = 0.0;
        }
        int M = 3 * L - 3;
        for (int m = 0; m <= M; m++) {
            double hr = 0.0, hi = 0.0;
            for (int k = K - m - 1; k >= 0; k--) { hr = hr * p + cr[k]; hi = hi * p + ci[k]; }
            Fr[m] = hr; Fi[m] = hi;
            for (int k = 0; k < K - m - 1; k++) {
                cr[k] = (double)(k + 1) * cr[k + 1];
                ci[k] = (double)(k + 1) * ci[k + 1];
            }
        }
    }
    double cxr, cxi, cyr, cyi;
    zm_rs_corr(sig, L, ah, Fr, Fi, &cxr, &cxi);
    zm_rs_corr(1.0 - sig, L, ah, Fr, Fi, &cyr, &cyi);

    /* Log[t/(2 pi)] and theta's leading part phi0 = t/2 Log[t/(2 pi)] - t/2,
     * in double-double. */
    double lth, ltl, Dh, Dl, ph0h, ph0l;
    zm_log_acc(t, &lth, &ltl);
    zm_ddadd(lth, ltl, -LPI2H, -LPI2L, &Dh, &Dl);
    zm_ddmul(0.5 * t, 0.0, Dh, Dl, &ph0h, &ph0l);
    zm_ddadd(ph0h, ph0l, -0.5 * t, 0.0, &ph0h, &ph0l);

    /* U (-1)^(N-1), and a^-sigma, a^-(1-sigma) = Exp[-x Log a], Log a = D/2. */
    double uph = zm_rem_2pi(-ph0h, -ph0l) + PI_8;
    double gr = cos(uph), gi = sin(uph);
    if (fmod(Nf, 2.0) == 0.0) { gr = -gr; gi = -gi; }
    double exh, exl, axs, ays;
    zm_ddmul(-sig, 0.0, 0.5 * Dh, 0.5 * Dl, &exh, &exl);
    axs = exp(exh) * (1.0 + exl);
    zm_ddmul(sig - 1.0, 0.0, 0.5 * Dh, 0.5 * Dl, &exh, &exl);
    ays = exp(exh) * (1.0 + exl);

    /* The main sums Sum_{n<=N} n^-sigma e^(-i t Log n) and n^(sigma-1) e^(...):
     * the phase at each prime from zm_log_acc, reduced; a composite n takes
     * the product of its smallest prime factor's value and n/p's. */
    int N = (int)Nf;
    double sxr = 0.0, sxi = 0.0, syr = 0.0, syi = 0.0;
    double cxr_ = 0.0, cxi_ = 0.0, cyr_ = 0.0, cyi_ = 0.0;   /* Neumaier */
    {
        double sur[ZM_RS_NSTACK + 1], sui[ZM_RS_NSTACK + 1], smx[ZM_RS_NSTACK + 1];
        int sspf[ZM_RS_NSTACK + 1];
        double *ur = sur, *ui = sui, *mx = smx;
        int* spf = sspf;
        void* heap = NULL;
        if (N > ZM_RS_NSTACK) {
            size_t n1 = (size_t)N + 1;
            heap = malloc(n1 * (3 * sizeof(double) + sizeof(int)));
            if (!heap) return false;
            ur = (double*)heap; ui = ur + n1; mx = ui + n1;
            spf = (int*)(mx + n1);
        }
        /* smallest prime factor of each composite n <= N (0 at a prime) */
        for (int n = 0; n <= N; n++) spf[n] = 0;
        for (int i = 2; i * i <= N; i++)
            if (spf[i] == 0)
                for (int j = i * i; j <= N; j += i)
                    if (spf[j] == 0) spf[j] = i;
        ur[1] = 1.0; ui[1] = 0.0; mx[1] = 1.0;
        for (int n = 1; n <= N; n++) {
            if (n > 1) {
                if (spf[n] == 0) {                          /* prime */
                    double Lh, Ll;
                    zm_log_acc((double)n, &Lh, &Ll);
                    double P = t * Lh;
                    double Pe = fma(t, Lh, -P) + t * Ll;
                    double ph = zm_rem_2pi(-P, -Pe);
                    ur[n] = cos(ph); ui[n] = sin(ph);
                    mx[n] = pow((double)n, -sig);
                } else {
                    int q = spf[n], r = n / q;
                    double a1 = ur[q], b1 = ui[q], a2 = ur[r], b2 = ui[r];
                    ur[n] = a1 * a2 - b1 * b2;
                    ui[n] = a1 * b2 + b1 * a2;
                    mx[n] = mx[q] * mx[r];
                }
            }
            double mxv = mx[n], myv = 1.0 / ((double)n * mxv);
            double tr = mxv * ur[n], ti = mxv * ui[n];
            double yr = myv * ur[n], yi = myv * ui[n];
            double s;
            s = sxr + tr; cxr_ += fabs(sxr) >= fabs(tr) ? (sxr - s) + tr : (tr - s) + sxr; sxr = s;
            s = sxi + ti; cxi_ += fabs(sxi) >= fabs(ti) ? (sxi - s) + ti : (ti - s) + sxi; sxi = s;
            s = syr + yr; cyr_ += fabs(syr) >= fabs(yr) ? (syr - s) + yr : (yr - s) + syr; syr = s;
            s = syi + yi; cyi_ += fabs(syi) >= fabs(yi) ? (syi - s) + yi : (yi - s) + syi; syi = s;
        }
        free(heap);
    }
    sxr += cxr_; sxi += cxi_; syr += cyr_; syi += cyi_;

    /* R(sigma + i t) and R(1 - sigma + i t). */
    double S3r = axs * gr, S3i = axs * gi;
    double Rxr = sxr + (cxr * S3r - cxi * S3i);
    double Rxi = sxi + (cxr * S3i + cxi * S3r);
    S3r = ays * gr; S3i = ays * gi;
    double Ryr = syr + (cyr * S3r - cyi * S3i);
    double Ryi = syi + (cyr * S3i + cyi * S3r);

    /* chi(s) = Exp[-2 i theta(w)], w = t - i del:
     *   Re theta = phi0 + t/4 Log[1 + x^2] + del/2 arg w - pi/8 + Re corr,
     *   Im theta = -del/2 Log[|w|/(2 pi)] + (t/2 arg w + del/2) + Im corr,
     * x = del/t, arg w = -ArcTan[x]; corr = 1/(48 w) + 7/(5760 w^3) + ...
     * (the Stirling tail of theta).  t/2 arg w + del/2 = del/2 (1 - ArcTan[x]/x)
     * is summed as a series (|x| <= 0.015), so it does not cancel. */
    double chr, chi_;
    {
        double x = del / t, x2 = x * x;
        double l1p = log1p(x2);
        double argw = -atan(x);
        /* 1 - atan(x)/x = x^2/3 - x^4/5 + x^6/7 - ... */
        double br = 0.5 * del * x2 * (1.0 / 3.0 - x2 * (1.0 / 5.0 - x2 * (1.0 / 7.0 - x2 / 9.0)));
        /* 1/w = (t + i del) / (t^2 + del^2) */
        double iw2 = 1.0 / (t * t + del * del);
        double wr = t * iw2, wi = del * iw2;
        double zr, zi;                                  /* 1/w^2 */
        zm_mul(wr, wi, wr, wi, &zr, &zi);
        double pr = 127.0 / 430080.0, pim = 0.0, tr2, ti2;
        zm_mul(pr, pim, zr, zi, &tr2, &ti2); pr = tr2 + 31.0 / 80640.0; pim = ti2;
        zm_mul(pr, pim, zr, zi, &tr2, &ti2); pr = tr2 + 7.0 / 5760.0;   pim = ti2;
        zm_mul(pr, pim, zr, zi, &tr2, &ti2); pr = tr2 + 1.0 / 48.0;     pim = ti2;
        double cr, ci;
        zm_mul(pr, pim, wr, wi, &cr, &ci);
        /* Im theta, doubled, in double-double: -del Log[|w|/(2 pi)] + ... */
        double Lwh, Lwl, Yh, Yl;
        zm_ddadd(Dh, Dl, 0.5 * l1p, 0.0, &Lwh, &Lwl);
        zm_ddmul(-del, 0.0, Lwh, Lwl, &Yh, &Yl);
        zm_ddadd(Yh, Yl, 2.0 * (br + ci), 0.0, &Yh, &Yl);
        double mag = exp(Yh) * (1.0 + Yl);
        /* phase -2 Re theta */
        double small = -2.0 * (0.25 * t * l1p + 0.5 * del * argw + cr) + 2.0 * PI_8;
        double ph = zm_rem_2pi(-2.0 * ph0h, -2.0 * ph0l) + small;
        chr = mag * cos(ph); chi_ = mag * sin(ph);
    }
    /* zeta = R_x + chi conj(R_y) */
    double zr = Rxr + (chr * Ryr + chi_ * Ryi);
    double zi = Rxi + (chi_ * Ryr - chr * Ryi);
    if (!isfinite(zr) || !isfinite(zi)) return false;
    *vr = zr; *vi = zi;
    return true;
}

/* ------------------------------------------------------------------------ */
/* Riemann zeta                                                              */
/* ------------------------------------------------------------------------ */

bool sf_zeta_r(double s, double* out) {
    if (!isfinite(s)) return false;
    if (s == 1.0) return false;                         /* pole */
    if (s == floor(s)) {                                /* tabulated integers */
        if (s >= 2.0 && s <= 64.0) { *out = ZM_ZPOS[(int)s - 2]; return true; }
        if (s > 64.0) { *out = 1.0; return true; }      /* 1 + 2^-65 rounds to 1 */
        if (s <= 0.0 && s >= -60.0) { *out = ZM_ZNEG[(int)(-s)]; return true; }
        if (s < 0.0 && fmod(s, 2.0) == 0.0) { *out = 0.0; return true; }
    }
    if (s >= 20.0) {
        /* The Dirichlet series converges at once: n^-s < 2^-60 for n >= 9. */
        double sum = 0.0;
        for (int n = 8; n >= 2; n--) sum += pow((double)n, -s);
        *out = 1.0 + sum;
        return true;
    }
    if (s >= 0.5) return zm_hurwitz_em_r(s, 1.0, out);
    /* Functional equation: zeta(s) = (2 pi)^s / pi sin(pi s/2) Gamma(1-s) zeta(1-s).
     * 1 - s is generally not a double: it rounds to t with residual d (an exact
     * TwoSum), and Gamma (condition ~ t psi(t), ~110 at t = 32) and zeta (pole
     * at t = 1) would turn that rounding into tens of ulps. Both factors are
     * therefore corrected to first order in d, with log-derivatives that need
     * only a few correct digits:
     *   Gamma(t + d) = Gamma(t) (1 + d psi(t)),
     *   zeta(t + d)  = zeta(t)  (1 + d zeta'/zeta(t)). */
    double t = 1.0 - s;
    double bb = t - 1.0;
    double d = (1.0 - (t - bb)) + (-s - bb);
    double z1;
    if (!sf_zeta_r(t, &z1)) return false;
    double sn, cs;
    zm_sincospi(0.5 * s, &sn, &cs);
    double g = tgamma(t);
    if (d != 0.0) {
        double tt = t < 1.0 ? t + 1.0 : t;                /* psi(t), asymptotic */
        double psi = log(tt) - 0.5 / tt - 1.0 / (12.0 * tt * tt);
        if (t < 1.0) psi -= 1.0 / t;
        double dlz;                                        /* zeta'/zeta(t) */
        if (t < 2.0) dlz = -1.0 / ((t - 1.0) * (1.0 + 0.5772156649015329 * (t - 1.0)));
        else dlz = -(0.6931471805599453 * (pow(2.0, -t) + 2.0 * pow(4.0, -t))
                     + 1.0986122886681098 * pow(3.0, -t) + 1.6094379124341003 * pow(5.0, -t));
        g *= 1.0 + d * psi;
        z1 *= 1.0 + d * dlz;
    }
    double v = zm_two_pi_pow(s) / M_PI * sn * g * z1;
    if (!isfinite(v)) return false;
    *out = v;
    return true;
}

bool sf_zeta_c(double sr, double si, double* vr, double* vi) {
    if (!isfinite(sr) || !isfinite(si)) return false;
    if (si == 0.0) {
        double v;
        if (!sf_zeta_r(sr, &v)) return false;
        *vr = v; *vi = 0.0;
        return true;
    }
    /* Re s < 1/2 would need the functional equation, whose Gamma(1-s) factor
     * cannot be formed in double to better than ~|1-s| log|1-s| ulps (the
     * exponent of the Stirling form is large, and every ulp of it is a
     * relative ulp of the result): measured 18 ulp median, 70 max on
     * Re s in [-10, 1/2]. The arbitrary-precision path answers instead. */
    /* Large |Im s|: the Riemann-Siegel kernel (any real part in its band).
     * zeta(conj s) = conj zeta(s). */
    if (fabs(si) >= ZM_RS_TMIN && !(sr >= 20.0)) {
        double rr, ri;
        if (zm_zeta_rs(sr, fabs(si), &rr, &ri)) {
            *vr = rr; *vi = si < 0.0 ? -ri : ri;
            return true;
        }
    }
    if (!(sr >= 0.5)) return false;
    if (sr >= 20.0) {
        /* The Dirichlet series, as sf_zeta_r does: n^-s has modulus n^-Re s,
         * below 2^-60 of the leading 1 for n >= 9.  Without this every
         * |s| >= 10^4 declined to the arbitrary-precision path -- 1.7 s for
         * Zeta[1.*^6 + 5. I], and a Newton iterate at Re s ~ 10^189 did not
         * return.  The phase Im s Log[n] is a rounded double, so a term is
         * used only while its phase error (|Im s Log n| ulps) times its modulus
         * stays far below an ulp of the result (~1); a term whose modulus has
         * underflowed is exactly 0 whatever its phase.  Otherwise decline. */
        double Sr = 1.0, Si = 0.0;
        /* Each phase Im s Log[n] in double-double and reduced (the
         * Riemann-Siegel kernel's helpers) while it is in zm_rem_2pi's
         * range; a rounded phase is used only while its error (|Im s Log n|
         * ulps) times the term's modulus stays far below an ulp of the
         * result (~1), as before -- at Im s = 10^8 that declined every
         * Re s < 30 to the arbitrary-precision path (10 s a call). */
        bool acc = fabs(si) * 2.0794415416798359 < 1.2e10;
        for (int n = 8; n >= 2; n--) {
            double mag = pow((double)n, -sr);
            if (mag == 0.0) continue;
            double ph;
            if (acc) {
                double Lh, Ll;
                zm_log_acc((double)n, &Lh, &Ll);
                double P = si * Lh;
                ph = zm_rem_2pi(P, fma(si, Lh, -P) + si * Ll);
            } else {
                ph = si * log((double)n);
                if (!(mag * fabs(ph) * DBL_EPSILON <= 0x1p-58)) return false;
            }
            Sr += mag * cos(ph);
            Si -= mag * sin(ph);
        }
        *vr = Sr; *vi = Si;
        return true;
    }
    return zm_hurwitz_em_c(sr, si, 1.0, 0.0, vr, vi);
}

/* ------------------------------------------------------------------------ */
/* Hurwitz zeta                                                              */
/* ------------------------------------------------------------------------ */

bool sf_hurwitz_r(double s, double a, double* out) {
    if (!isfinite(s) || !isfinite(a)) return false;
    if (s == 1.0 || !(a > 0.0)) return false;
    if (a == 1.0) return sf_zeta_r(s, out);            /* one value, one kernel */
    if (s < 0.5) return false;                         /* continuation: MPFR path */
    return zm_hurwitz_em_r(s, a, out);
}

bool sf_hurwitz_c(double sr, double si, double ar, double ai,
                  double* vr, double* vi) {
    if (!isfinite(sr) || !isfinite(si) || !isfinite(ar) || !isfinite(ai)) return false;
    if (!(ar > 0.0)) return false;
    if (si == 0.0 && ai == 0.0) {
        double v;
        if (!sf_hurwitz_r(sr, ar, &v)) return false;
        *vr = v; *vi = 0.0;
        return true;
    }
    if (ai == 0.0 && ar == 1.0) return sf_zeta_c(sr, si, vr, vi);
    if (sr < 0.5) return false;                        /* continuation: MPFR path */
    if (sr == 1.0 && si == 0.0) return false;
    return zm_hurwitz_em_c(sr, si, ar, ai, vr, vi);
}

/* Zeta[s, a]: the Hurwitz sum in the symmetric convention, which is the
 * principal one for a > 0 and, for a real a <= 0, the shifted form of
 * zm_shift_head. Shared by the Zeta builtin, its NDArray / packed / Compile[]
 * kernel and LerchPhi at z = 1. HurwitzZeta keeps the principal powers and so
 * calls sf_hurwitz_* directly. */
bool sf_zeta2_r(double s, double a, double* out) {
    if (!isfinite(s) || !isfinite(a) || s == 1.0) return false;
    if (a > 0.0) return sf_hurwitz_r(s, a, out);
    double m, H, Hi, P, Pi, T;
    if (!zm_shift_count(a, &m)) return false;
    double r = a + m;                                  /* (0, 1], exact for m >= 2 */
    if (!(r == 1.0 ? sf_zeta_r(s, &T) : sf_hurwitz_r(s, r, &T))) return false;
    if (!zm_shift_head(1.0, 0.0, s, 0.0, a, m, true, &H, &Hi, &P, &Pi)) return false;
    double v = H + T;
    if (!isfinite(v)) return false;
    *out = v;
    return true;
}

bool sf_zeta2_c(double sr, double si, double ar, double ai, double* vr, double* vi) {
    if (!isfinite(sr) || !isfinite(si) || !isfinite(ar) || !isfinite(ai)) return false;
    if (ai != 0.0 || ar > 0.0) return sf_hurwitz_c(sr, si, ar, ai, vr, vi);
    if (si == 0.0) {                                   /* real s, real a <= 0 */
        double v;
        if (!sf_zeta2_r(sr, ar, &v)) return false;
        *vr = v; *vi = 0.0;
        return true;
    }
    double m, Hr, Hi, Pr, Pi, Tr, Ti;                  /* complex s, real a <= 0 */
    if (!zm_shift_count(ar, &m)) return false;
    if (!sf_hurwitz_c(sr, si, ar + m, 0.0, &Tr, &Ti)) return false;
    if (!zm_shift_head(1.0, 0.0, sr, si, ar, m, true, &Hr, &Hi, &Pr, &Pi)) return false;
    *vr = Hr + Tr; *vi = Hi + Ti;
    return isfinite(*vr) && isfinite(*vi);
}

/* ------------------------------------------------------------------------ */
/* LerchPhi, complex arguments                                               */
/* ------------------------------------------------------------------------ */

/* The defining series Sum_k z^k (k+a)^-s, |z| < 1, for real or complex z and
 * (s, a) real (a > 0) or complex (Re a > 0). Accuracy measures:
 *   - z^k is carried in double-double (an exact FMA residual per product), so
 *     the k-fold rounding of a running power does not grow into the terms;
 *   - k + a is formed by TwoSum and each (k+a)^-s corrected to first order;
 *   - the sum is compensated (Neumaier) and guarded against cancellation.
 * Terminates on two consecutive terms below 2^-58 of the sum once the terms
 * are guaranteed to decrease: |z| ((k+1+a)/(k+a))^(-Re s) < 1. */
static bool zm_lerch_series(double zr, double zi, double sr, double si,
                            double ar, double ai, double* vr, double* vi) {
    double zm2 = zr * zr + zi * zi;
    double logz = 0.5 * log(zm2);                      /* log |z| < 0 */
    bool real_z = (zi == 0.0);
    bool real_sa = (si == 0.0 && ai == 0.0);
    double hr = 1.0, hi = 0.0, lr = 0.0, li = 0.0;     /* z^k = h + l */
    double Sr = 0.0, Si = 0.0, cr = 0.0, ci = 0.0;     /* Neumaier sums */
    double A = 0.0;
    int small = 0;
    for (int k = 0; k < 200000; k++) {
        double e, wk = zm_two_sum((double)k, ar, &e);
        double tr, ti;
        if (real_sa) {
            double f = pow(wk, -sr);
            if (e != 0.0) f *= 1.0 - sr * e / wk;
            tr = (hr + lr) * f;
            ti = real_z ? 0.0 : (hi + li) * f;
        } else {
            double fr, fi;
            zm_pow_neg_lp(wk, ai, sr, si, &fr, &fi);
            if (e != 0.0) {
                double qr, qi;
                zm_div(e * sr, e * si, wk, ai, &qr, &qi);
                zm_mul(fr, fi, 1.0 - qr, -qi, &fr, &fi);
            }
            zm_mul(hr + lr, hi + li, fr, fi, &tr, &ti);
        }
        /* Neumaier: S += t with the lost low part kept in c */
        double nr = Sr + tr;
        cr += fabs(Sr) >= fabs(tr) ? (Sr - nr) + tr : (tr - nr) + Sr;
        Sr = nr;
        if (!real_z || !real_sa) {
            double ni = Si + ti;
            ci += fabs(Si) >= fabs(ti) ? (Si - ni) + ti : (ti - ni) + Si;
            Si = ni;
        }
        double at = fabs(tr) + fabs(ti);
        A += at;
        /* Stop once the whole geometric tail, bounded by at q/(1 - q) with
         * q = |z| ((k+1+a)/(k+a))^-Re s the term ratio (non-increasing from
         * here on), is below 2^-58 of the sum. Testing the term alone left a
         * tail of ~1/(1 - |z|) terms behind: 30 ulp at z = 0.999
         * (LerchPhi[0.999, 0.5, 7.]). */
        double lq = sr >= 0.0 ? logz : logz - sr * log1p(1.0 / wk);
        if (lq < 0.0 && at <= 0.25 * ZM_EPS * (fabs(Sr) + fabs(Si)) * -expm1(lq)) {
            if (++small >= 2) break;
        } else {
            small = 0;
        }
        zm_dd_mul(&hr, &hi, &lr, &li, zr, zi);         /* z^(k+1) */
        if (hr == 0.0 && hi == 0.0) { small = 2; break; }
    }
    if (small < 2) return false;
    Sr += cr; Si += ci;
    if (!isfinite(Sr) || !isfinite(Si)) return false;
    if (A > ZM_CANCEL_MAX * (fabs(Sr) + fabs(Si))) return false;
    *vr = Sr; *vi = Si;
    return true;
}

/* ------------------------------------------------------------------------ */
/* LerchPhi, large a: the Watson-lemma expansion                             */
/* ------------------------------------------------------------------------ */

#define ZM_LA_NMAX  64         /* most terms of the large-a expansion */
#define ZM_LA_SHIFT 2.0e5      /* most head terms peeled to reach that regime */

/* The first m terms Sum_{k<m} z^k (k+a)^-s (principal powers, Re a > 0) into
 * H, and z^m into P: (k+a) by TwoSum with the power corrected to first order,
 * z^k a double-double power, the sum Neumaier-compensated -- the same term
 * arithmetic as zm_lerch_series. */
static void zm_lerch_head(double zr, double zi, double sr, double si,
                          double ar, double ai, double m,
                          double* Hr, double* Hi, double* Pr, double* Pi, double* A) {
    bool real = (zi == 0.0 && si == 0.0 && ai == 0.0);
    double hr = 1.0, hi = 0.0, lr = 0.0, li = 0.0;     /* z^k = h + l */
    double Sr = 0.0, Si = 0.0, cr = 0.0, ci = 0.0, At = 0.0;
    for (double k = 0.0; k < m; k += 1.0) {
        double e, wk = zm_two_sum(k, ar, &e);
        double tr, ti;
        if (real) {
            double f = pow(wk, -sr);
            if (e != 0.0) f *= 1.0 - sr * e / wk;
            tr = (hr + lr) * f; ti = 0.0;
        } else {
            double fr, fi;
            zm_pow_neg_lp(wk, ai, sr, si, &fr, &fi);
            if (e != 0.0) {
                double qr, qi;
                zm_div(e * sr, e * si, wk, ai, &qr, &qi);
                zm_mul(fr, fi, 1.0 - qr, -qi, &fr, &fi);
            }
            zm_mul(hr + lr, hi + li, fr, fi, &tr, &ti);
        }
        double nr = Sr + tr;
        cr += fabs(Sr) >= fabs(tr) ? (Sr - nr) + tr : (tr - nr) + Sr;
        Sr = nr;
        double ni = Si + ti;
        ci += fabs(Si) >= fabs(ti) ? (Si - ni) + ti : (ti - ni) + Si;
        Si = ni;
        At += fabs(tr) + fabs(ti);
        zm_dd_mul(&hr, &hi, &lr, &li, zr, zi);
    }
    *Hr = Sr + cr; *Hi = Si + ci;
    *Pr = hr + lr; *Pi = hi + li;
    *A = At;
}

/* min over w in (0, 1] of |1 - z w|: the distance of 1/(1 - z e^-t) from its
 * poles along the integration path t >= 0, which bounds it there. */
static double zm_lerch_path_dist(double zr, double zi) {
    double zm2 = zr * zr + zi * zi;
    double w = zr / zm2;                               /* foot of 1 - z w = 0's line */
    double d = fmin(hypot(1.0 - zr, zi), 1.0);         /* the ends w = 1, w -> 0 */
    if (w > 0.0 && w < 1.0) d = fmin(d, fabs(zi) / sqrt(zm2));
    return d;
}

/* The target r Re a of the large-a expansion: past it the optimally truncated
 * terms Gamma(n + s)/Gamma(s) (r Re a)^-n fall below `ln_eps` (a log) of the
 * sum before they turn -- 45 + 3|s| + (Re s - 1/2) log(...) covers the
 * Gamma(n + s) growth for a large s -- plus log(1/dist), the bound of
 * 1/(1 - z e^-t) along the path. */
static double zm_lerch_target(double sr, double si, double dist, double ln_eps) {
    double base = ln_eps + 3.0 * hypot(sr, si);
    return base + fmax(0.0, sr - 0.5) * log(base) + fmax(0.0, -log(dist));
}

/* LerchPhi for Re a > 0, 0 < |z| <= 4, z off [1, Infinity), by the large-a
 * expansion. From the integral (DLMF 25.14.5, valid for z in C \ [1, Inf))
 *     Phi(z, s, a) = 1/Gamma(s) Int_0^Inf t^(s-1) e^(-a t) / (1 - z e^-t) dt
 * and 1/(1 - z e^-t) = Sum_n d_n t^n (radius r = |Log z|, the nearest pole
 * t = Log z), Watson's lemma gives the asymptotic expansion
 *     Phi(z, s, a) ~ a^-s Sum_n d_n (s)_n a^-n             (|a| -> Infinity),
 * whose optimally truncated error is ~e^(-r Re a). The coefficients follow
 * from (1 - z e^-t) Sum d_n t^n = 1:
 *     d_0 = 1/(1 - z),   d_n = z/(1 - z) Sum_{j=1..n} (-1)^j d_(n-j) / j!,
 * a recurrence whose terms exceed its value by at most ~e^r (stable for the
 * 1/4 < |z| <= 4 it is used at). When r Re a is below the target
 * (zm_lerch_target), or |Im a| > Re a, the first m <= max_shift terms are
 * summed directly first (|z| <= 1 only: for |z| > 1 they would grow and
 * cancel):
 *     Phi(z, s, a) = Sum_{k<m} z^k (k+a)^-s + z^m Phi(z, s, a + m).
 * The stopping test measures each term against Re(a + m), the scale the
 * error bound uses, not |a + m|. This is what keeps a huge a to an ulp (the
 * defining series sums 10^2+ terms there, and the z = -1 digamma / two-Zeta
 * forms cancel to nothing: LerchPhi[-1., 1, 1.*^300] was 0.), and it covers
 * the unit circle z = e^(i t), t != 0, where the defining series converges
 * too slowly to be summed (LerchPhi[-1., 2.5, 3.] stayed unevaluated), and
 * 1 < |z| <= 4 at a large a. False (decline) outside the domain, past
 * max_shift, when the expansion has not converged within ZM_LA_NMAX terms,
 * or on a result outside the normal double range (the arbitrary-precision
 * path answers those). */
static bool zm_lerch_large_a(double zr, double zi, double sr, double si,
                             double ar, double ai, double max_shift,
                             double* vr, double* vi) {
    if (!(ar > 0.0)) return false;
    double zm2 = zr * zr + zi * zi;
    if (!(zm2 <= 16.0) || zm2 == 0.0 || (zi == 0.0 && zr >= 1.0)) return false;
    if (zm2 > 1.0) max_shift = 0.0;
    double r = hypot(0.5 * log(zm2), atan2(zi, zr));   /* |Log z| */
    if (!(r > 0.0)) return false;
    double T = zm_lerch_target(sr, si, zm_lerch_path_dist(zr, zi), 45.0);
    double m = fmax(ceil(T / r - ar), ceil(fabs(ai) - ar));
    if (!(m > 0.0)) m = 0.0;
    if (!(m <= max_shift)) return false;

    bool real = (zi == 0.0 && si == 0.0 && ai == 0.0);
    double Hr = 0.0, Hi = 0.0, Pr = 1.0, Pi = 0.0, A = 0.0;
    if (m > 0.0) zm_lerch_head(zr, zi, sr, si, ar, ai, m, &Hr, &Hi, &Pr, &Pi, &A);

    double eb, br = zm_two_sum(m, ar, &eb), bi = ai;    /* b = a + m */
    double rho = hypot(br, bi) / br;                    /* |b| / Re b, <= Sqrt[2] */

    /* S = Sum_n d_n (s)_n b^-n */
    double dr[ZM_LA_NMAX], di[ZM_LA_NMAX], ifact[ZM_LA_NMAX];
    zm_div(1.0, 0.0, 1.0 - zr, -zi, &dr[0], &di[0]);    /* d_0 = 1/(1 - z) */
    double wr, wi;
    zm_mul(zr, zi, dr[0], di[0], &wr, &wi);             /* w = z/(1 - z) */
    ifact[0] = 1.0;
    double qr = 1.0, qi = 0.0;                          /* (s)_n / b^n */
    double Sr = dr[0], Si = di[0], cr = 0.0, ci = 0.0;
    double prev = hypot(Sr, Si), pair_prev = HUGE_VAL, fac = 1.0;
    bool done = false;
    for (int n = 1; n < ZM_LA_NMAX; n++) {
        ifact[n] = ifact[n - 1] / (double)n;
        double ur = 0.0, ui = 0.0;
        for (int j = 1; j <= n; j++) {
            double f = (j & 1) ? -ifact[j] : ifact[j];
            ur += f * dr[n - j];
            ui += f * di[n - j];
        }
        zm_mul(wr, wi, ur, ui, &dr[n], &di[n]);
        double tr, ti;
        zm_mul(qr, qi, sr + (double)(n - 1), si, &tr, &ti);
        zm_div(tr, ti, br, bi, &qr, &qi);
        zm_mul(dr[n], di[n], qr, qi, &tr, &ti);
        double nr = Sr + tr;
        cr += fabs(Sr) >= fabs(tr) ? (Sr - nr) + tr : (tr - nr) + Sr;
        Sr = nr;
        double ni = Si + ti;
        ci += fabs(Si) >= fabs(ti) ? (Si - ni) + ti : (ti - ni) + Si;
        Si = ni;
        fac *= rho;
        double mag = hypot(tr, ti) * fac, pair = mag + prev;
        if (pair <= 0.25 * ZM_EPS * hypot(Sr, Si)) { done = true; break; }
        if (n >= 4 && pair > pair_prev) return false;   /* diverging first */
        pair_prev = pair; prev = mag;
    }
    if (!done) return false;
    Sr += cr; Si += ci;

    /* b^-s, corrected to first order for the rounding of a + m */
    double fr, fi;
    if (real) {
        fr = pow(br, -sr); fi = 0.0;
        if (eb != 0.0) fr *= 1.0 - sr * eb / br;
    } else {
        zm_pow_neg_lp(br, bi, sr, si, &fr, &fi);
        if (eb != 0.0) {
            double xr, xi;
            zm_div(eb * sr, eb * si, br, bi, &xr, &xi);
            zm_mul(fr, fi, 1.0 - xr, -xi, &fr, &fi);
        }
    }
    double tr, ti;
    zm_mul(fr, fi, Sr, Si, &tr, &ti);
    if (m > 0.0) zm_mul(Pr, Pi, tr, ti, &tr, &ti);
    double Vr = Hr + tr, Vi = real ? 0.0 : Hi + ti;
    if (!isfinite(Vr) || !isfinite(Vi)) return false;
    /* a head of growing terms (Re s < 0) that cancels: decline, as the series
     * does (LerchPhi[-1., -1.5, 2.3] lost 6 ulp) */
    if (A + fabs(tr) + fabs(ti) > ZM_CANCEL_MAX * (fabs(Vr) + fabs(Vi))) return false;
    if (!(fabs(Vr) >= DBL_MIN || fabs(Vi) >= DBL_MIN)) return false;
    *vr = Vr; *vi = Vi;
    return true;
}

bool sf_lerch_r(double z, double s, double a, double* out) {
    if (!isfinite(z) || !isfinite(s) || !isfinite(a)) return false;
    if (z == 1.0) return sf_zeta2_r(s, a, out);
    if (fabs(z) > 1.0) {                /* the continuation: z < -1, large a only */
        double vi;
        return z < 0.0 && a > 0.0 &&
               zm_lerch_large_a(z, 0.0, s, 0.0, a, 0.0, 0.0, out, &vi);
    }
    if (!(a > 0.0)) {                 /* a <= 0: the ((k+a)^2)^(s/2) convention */
        double m, H, Hi, P, Pi, T;
        if (!zm_shift_count(a, &m) || m > 1.0e5) return false;
        if (!zm_shift_head(z, 0.0, s, 0.0, a, m, false, &H, &Hi, &P, &Pi)) return false;
        if (!sf_lerch_r(z, s, a + m, &T)) return false;
        double v = H + P * T;
        if (!isfinite(v)) return false;
        *out = v;
        return true;
    }
    if (z == 0.0) { *out = pow(a, -s); return isfinite(*out); }
    /* A large a takes the expansion outright (a few terms, exact to an ulp
     * where the series would sum hundreds); otherwise the defining series,
     * then the expansion after a shift of a (|z| = 1, or a slow series). */
    double vi;
    bool big_z = fabs(z) > 0.25;
    if (big_z && zm_lerch_large_a(z, 0.0, s, 0.0, a, 0.0, 0.0, out, &vi)) return true;
    if (fabs(z) < 1.0 && zm_lerch_series(z, 0.0, s, 0.0, a, 0.0, out, &vi)) return true;
    return big_z && zm_lerch_large_a(z, 0.0, s, 0.0, a, 0.0, ZM_LA_SHIFT, out, &vi);
}

bool sf_lerch_c(double zr, double zi, double sr, double si, double ar, double ai,
                double* vr, double* vi) {
    if (!isfinite(zr) || !isfinite(zi) || !isfinite(sr) || !isfinite(si) ||
        !isfinite(ar) || !isfinite(ai)) return false;
    if (zi == 0.0 && si == 0.0 && ai == 0.0) {
        double v;
        if (!sf_machine_lerchphi(zr, sr, ar, &v)) return false;
        *vr = v; *vi = 0.0;
        return true;
    }
    /* z = 1 is Zeta[s, a], symmetric convention included. Otherwise Re a > 0:
     * then (k+a)^s is the principal power for every k, which is what both
     * conventions (the symmetric ((k+a)^2)^(s/2) and the principal one) agree
     * on. Anything else is left to the MPFR path. */
    if (zi == 0.0 && zr == 1.0) return sf_zeta2_c(sr, si, ar, ai, vr, vi);
    if (!(ar > 0.0)) return false;
    double zm2 = zr * zr + zi * zi;
    if (zm2 > 1.0)                                     /* the continuation: large a only */
        return zm_lerch_large_a(zr, zi, sr, si, ar, ai, 0.0, vr, vi);
    if (zm2 == 0.0) {                                  /* a^-s */
        zm_pow_neg_lp(ar, ai, sr, si, vr, vi);
        return isfinite(*vr) && isfinite(*vi);
    }
    /* as sf_lerch_r: the large-a expansion, the series, the shifted expansion */
    bool big_z = zm2 > 0.0625;
    if (big_z && zm_lerch_large_a(zr, zi, sr, si, ar, ai, 0.0, vr, vi)) return true;
    if (zm2 < 1.0 && zm_lerch_series(zr, zi, sr, si, ar, ai, vr, vi)) return true;
    return big_z && zm_lerch_large_a(zr, zi, sr, si, ar, ai, ZM_LA_SHIFT, vr, vi);
}

/* ------------------------------------------------------------------------ */
/* Dilogarithm                                                               */
/* ------------------------------------------------------------------------ */

/* Li_2 = u - u^2/4 + Sum_{k>=1} B_2k u^(2k+1)/(2k+1)!, real |u| <= log 2. */
static double zm_dilog_series_r(double u) {
    double v = u * u;
    double p = ZM_DILOG_C[8];
    for (int k = 7; k >= 0; k--) p = p * v + ZM_DILOG_C[k];
    return u - 0.25 * v + u * v * p;
}

bool sf_dilog_r(double x, double* out) {
    if (!isfinite(x) || x > 1.0) return false;
    if (x == 1.0) { *out = ZM_PI2_6_HI; return true; }
    if (x < -1.0) {
        /* Li_2(x) = -Li_2(1/x) - pi^2/6 - log^2(-x)/2 */
        double l = log(-x);
        double y = 1.0 / x;
        double v = -zm_dilog_series_r(-log1p(-y)) - 0.5 * l * l - ZM_PI2_6_HI
                   - ZM_PI2_6_LO;
        *out = v;
        return true;
    }
    if (x <= 0.5) { *out = zm_dilog_series_r(-log1p(-x)); return true; }
    /* Li_2(x) = pi^2/6 - log x log(1-x) - Li_2(1-x); for Li_2(1-x) the series
     * variable is u = -log(1-(1-x)) = -log x. */
    double lx = log(x);
    double v = ZM_PI2_6_HI - lx * log1p(-x) - zm_dilog_series_r(-lx) + ZM_PI2_6_LO;
    *out = v;
    return true;
}

/* Complex Bernoulli series in u (|u| <= ~1.3). */
static void zm_dilog_series_c(double ur, double ui, double* r, double* i) {
    double vr, vi;
    zm_mul(ur, ui, ur, ui, &vr, &vi);
    double pr = ZM_DILOG_C[15], pi = 0.0;
    for (int k = 14; k >= 0; k--) {
        zm_mul(pr, pi, vr, vi, &pr, &pi);
        pr += ZM_DILOG_C[k];
    }
    double qr, qi;
    zm_mul(vr, vi, pr, pi, &qr, &qi);
    zm_mul(ur, ui, qr, qi, &qr, &qi);
    *r = ur - 0.25 * vr + qr;
    *i = ui - 0.25 * vi + qi;
}

/* Li_2(z) for |z| <= 1 (z != 1). */
static void zm_dilog_unit(double zr, double zi, double* r, double* i) {
    if (zr <= 0.5) {
        /* u = -log(1 - z); log|1-z| = log1p(|1-z|^2 - 1)/2 */
        double t = zr * (zr - 2.0) + zi * zi;
        double ur = -0.5 * log1p(t);
        double ui = -atan2(-zi, 1.0 - zr);
        zm_dilog_series_c(ur, ui, r, i);
        return;
    }
    /* Li_2(z) = pi^2/6 - log z log(1-z) - Li_2(1-z); Li_2(1-z) uses u = -log z. */
    double lzr, lzi, l1r, l1i;
    zm_log(zr, zi, &lzr, &lzi);
    double wr = 1.0 - zr, wi = -zi;
    l1r = 0.5 * log(wr * wr + wi * wi);
    l1i = atan2(wi, wr);
    double pr, pi;
    zm_mul(lzr, lzi, l1r, l1i, &pr, &pi);
    double sr, si;
    zm_dilog_series_c(-lzr, -lzi, &sr, &si);
    *r = ZM_PI2_6_HI - pr - sr + ZM_PI2_6_LO;
    *i = -pi - si;
}

bool sf_dilog_c(double zr, double zi, double* vr, double* vi) {
    if (!isfinite(zr) || !isfinite(zi)) return false;
    if (zi == 0.0) {
        if (zr <= 1.0) {
            double v;
            if (!sf_dilog_r(zr, &v)) return false;
            *vr = v; *vi = 0.0;
            return true;
        }
        /* On the cut, from below: Re = pi^2/3 - log^2 x/2 - Li_2(1/x),
         * Im = -pi log x. */
        double l = log(zr), w;
        if (!sf_dilog_r(1.0 / zr, &w)) return false;
        *vr = 2.0 * ZM_PI2_6_HI - 0.5 * l * l - w + 2.0 * ZM_PI2_6_LO;
        *vi = -M_PI * l;
        return true;
    }
    double m2 = zr * zr + zi * zi;
    if (m2 <= 1.0) {
        zm_dilog_unit(zr, zi, vr, vi);
        return isfinite(*vr) && isfinite(*vi);
    }
    /* |z| > 1: Li_2(z) = -Li_2(1/z) - pi^2/6 - log^2(-z)/2 */
    double ir, ii;
    zm_div(1.0, 0.0, zr, zi, &ir, &ii);
    double wr, wi;
    zm_dilog_unit(ir, ii, &wr, &wi);
    double Lr, Li;
    zm_log(-zr, -zi, &Lr, &Li);
    double l2r = 0.5 * (Lr - Li) * (Lr + Li), l2i = Lr * Li;
    *vr = -wr - l2r - ZM_PI2_6_HI - ZM_PI2_6_LO;
    *vi = -wi - l2i;
    return isfinite(*vr) && isfinite(*vi);
}

/* ------------------------------------------------------------------------ */
/* PolyLog, real order, complex argument                                     */
/* ------------------------------------------------------------------------ */

/* Defining series, |z| <= 1/2. */
static bool zm_polylog_series_c(double s, double zr, double zi, double* vr, double* vi) {
    int si_ = (int)s;
    bool s_int = (s == floor(s) && s >= 0.0 && s <= 32.0);
    double Sr = 0.0, Si = 0.0, cr = 0.0, ci = 0.0, A = 0.0;
    double pr = zr, pi = zi, lr = 0.0, li = 0.0;     /* z^k, double-double */
    for (int k = 1; k < 2000; k++) {
        double ks;
        if (s_int) { ks = 1.0; for (int j = 0; j < si_; j++) ks *= (double)k; ks = 1.0 / ks; }
        else       ks = pow((double)k, -s);
        double tr = (pr + lr) * ks, ti = (pi + li) * ks;
        double nr = Sr + tr, ni = Si + ti;             /* Neumaier summation */
        cr += fabs(Sr) >= fabs(tr) ? (Sr - nr) + tr : (tr - nr) + Sr;
        ci += fabs(Si) >= fabs(ti) ? (Si - ni) + ti : (ti - ni) + Si;
        Sr = nr; Si = ni;
        A += fabs(tr) + fabs(ti);
        /* (k+1)^-s / k^-s <= 2^-s bounds the growth of the terms for s < 0, so
         * only stop once they are past their peak (|z| (1+1/k)^-s < 1). */
        if (fabs(tr) + fabs(ti) <= 0.25 * ZM_EPS * (fabs(Sr) + fabs(Si)) &&
            (s >= 0.0 || pow(1.0 + 1.0 / k, -s) * sqrt(zr * zr + zi * zi) < 1.0)) {
            Sr += cr; Si += ci;
            *vr = Sr; *vi = Si;
            if (!isfinite(Sr) || !isfinite(Si)) return false;
            return A <= (s_int ? ZM_CANCEL_MAX : ZM_CANCEL_PL) * (fabs(Sr) + fabs(Si));
        }
        zm_dd_mul(&pr, &pi, &lr, &li, zr, zi);
    }
    return false;
}

/* zeta(n) at an integer n != 1, from the tables (fallback: the kernel). */
static bool zm_zeta_int(int n, double* out) {
    if (n >= 2 && n <= 64) { *out = ZM_ZPOS[n - 2]; return true; }
    if (n <= 0 && n >= -60) { *out = ZM_ZNEG[-n]; return true; }
    return sf_zeta_r((double)n, out);
}

/* Jonquiere expansion in mu = log z (|mu| < 2 pi).  `cancel`: the largest
 * Sum |term| / |value| accepted (0: the defaults ZM_CANCEL_MAX / _PL). */
static bool zm_polylog_jonq_g(double s, double mr, double mi, double cancel,
                              double* vr, double* vi);
static bool zm_polylog_jonq_c(double s, double mr, double mi, double* vr, double* vi) {
    return zm_polylog_jonq_g(s, mr, mi, 0.0, vr, vi);
}
static bool zm_polylog_jonq_g(double s, double mr, double mi, double cancel,
                              double* vr, double* vi) {
    bool s_int = (s == floor(s) && s >= 1.0 && s <= 60.0);
    int n = s_int ? (int)s : 0;
    double Hr = 0.0, Hi = 0.0;                         /* the head term */
    if (s_int) {
        /* mu^(n-1)/(n-1)! (H_{n-1} - log(-mu)) */
        double H = 0.0, f = 1.0;
        for (int j = 1; j <= n - 1; j++) { H += 1.0 / j; f *= (double)j; }
        double lr, li;
        zm_log(-mr, -mi, &lr, &li);
        double pr = 1.0, pi = 0.0;
        for (int j = 0; j < n - 1; j++) zm_mul(pr, pi, mr, mi, &pr, &pi);
        zm_mul(pr / f, pi / f, H - lr, -li, &Hr, &Hi);
    } else {
        /* Gamma(1-s) (-mu)^(s-1) */
        double g = tgamma(1.0 - s);
        double lr, li;
        zm_log(-mr, -mi, &lr, &li);
        zm_exp((s - 1.0) * lr, (s - 1.0) * li, &Hr, &Hi);
        Hr *= g; Hi *= g;
    }
    double Sr = 0.0, Si = 0.0, pr = 1.0, pi = 0.0;     /* mu^k / k! */
    double A = hypot(Hr, Hi);                          /* Sum |term| */
    int small = 0;
    for (int k = 0; k < 300; k++) {
        if (!(s_int && k == n - 1)) {
            double z;
            bool ok = s_int ? zm_zeta_int(n - k, &z) : sf_zeta_r(s - (double)k, &z);
            if (!ok) return false;
            double tr = z * pr, ti = z * pi;
            Sr += tr; Si += ti;
            A += fabs(tr) + fabs(ti);
            /* zeta vanishes at the negative even integers: a zero term is not
             * convergence, so demand two consecutive negligible terms. */
            if (k > 2 && fabs(tr) + fabs(ti) <= 0.25 * ZM_EPS * (fabs(Sr + Hr) + fabs(Si + Hi))) {
                if (++small >= 2) {
                    *vr = Hr + Sr; *vi = Hi + Si;
                    if (!isfinite(*vr) || !isfinite(*vi)) return false;
                    /* Near an integer order Gamma(1-s) and zeta(s-k) have
                     * cancelling poles: decline what the doubles cannot hold. */
                    double cmax = cancel > 0.0 ? cancel : s_int ? ZM_CANCEL_MAX : ZM_CANCEL_PL;
                    return A <= cmax * hypot(*vr, *vi);
                }
            } else {
                small = 0;
            }
        }
        zm_mul(pr, pi, mr, mi, &pr, &pi);
        pr /= (double)(k + 1); pi /= (double)(k + 1);
    }
    return false;
}

/* Inversion for integer n >= 2, |z| > 1. */
static bool zm_polylog_invert_c(int n, double zr, double zi, double* vr, double* vi) {
    if (n > 40) return false;
    double ir, ii;
    zm_div(1.0, 0.0, zr, zi, &ir, &ii);
    double wr, wi;
    if (!sf_polylog_c((double)n, 0.0, ir, ii, &wr, &wi)) return false;
    /* x = 1/2 + log(-z)/(2 pi i) = 1/2 + Li/(2 pi) - i Lr/(2 pi) */
    double Lr, Li;
    zm_log(-zr, -zi, &Lr, &Li);
    double xr = 0.5 + Li / (2.0 * M_PI), xi = -Lr / (2.0 * M_PI);
    /* B_n(x) = Sum_k C(n,k) B_k x^(n-k), Horner in x */
    double br = 0.0, bi = 0.0, c = 1.0;                /* C(n, k) built downward */
    for (int k = 0; k <= n; k++) {
        /* coefficient of x^(n-k) is C(n,k) B_k; Horner from k = 0 */
        zm_mul(br, bi, xr, xi, &br, &bi);
        br += c * ZM_BN[k];
        c = c * (double)(n - k) / (double)(k + 1);
    }
    /* (2 pi i)^n / n! = ((2 pi)^n / n!) i^n */
    double m = 1.0;
    for (int j = 1; j <= n; j++) m *= 2.0 * M_PI / (double)j;
    double cr, ci;
    switch (n & 3) {
        case 0:  cr = m;    ci = 0.0;  break;
        case 1:  cr = 0.0;  ci = m;    break;
        case 2:  cr = -m;   ci = 0.0;  break;
        default: cr = 0.0;  ci = -m;   break;
    }
    double tr, ti;
    zm_mul(cr, ci, br, bi, &tr, &ti);
    double sg = (n & 1) ? 1.0 : -1.0;                  /* (-1)^(n-1) */
    *vr = sg * wr - tr;
    *vi = sg * wi - ti;
    return isfinite(*vr) && isfinite(*vi);
}

/* Li_{-n}(z) for a negative integer order is a rational function of z,
 * and Li_{-n}(1/z) = (-1)^(n+1) Li_{-n}(z) (n >= 1).  Outside the unit disk
 * the inversion maps the call onto |1/z| < 1, where the series is accurate --
 * and keeps a real z > 1 real (the Jonquiere branch otherwise leaves an
 * O(eps) imaginary residue from the cut). */
static bool zm_polylog_negint_outside(double s, double zr, double zi, double* vr, double* vi) {
    double m2 = zr * zr + zi * zi;
    double ir = zr / m2, ii = -zi / m2;
    double wr, wi;
    if (zi == 0.0) {
        double v;
        if (!sf_polylog_r(s, ir, &v)) return false;
        wr = v; wi = 0.0;
    } else if (!sf_polylog_c(s, 0.0, ir, ii, &wr, &wi)) {
        return false;
    }
    long n = (long)(-s);
    double sg = (n & 1L) ? 1.0 : -1.0;                 /* (-1)^(n+1) */
    *vr = sg * wr;
    *vi = sg * wi;
    return isfinite(*vr) && isfinite(*vi);
}

static bool sf_polylog_r_core(double s, double x, double* out);
/* Li_s(x), real s and real x < 1 (or x = 1, s > 1): the double routes above,
 * and where they decline -- the series' or Jonquiere's cancellation guard,
 * x < -e^4.5 -- arb's acb_polylog at 53 bits (~0.1-0.5 ms, correctly rounded),
 * not the MPFR kernel the scalar call used to fall back to (1-40 ms:
 * PolyLog[2.5, -5.] took 30 ms, PolyLog[2.5, 0.55] 1.3 ms). */
bool sf_polylog_r(double s, double x, double* out) {
    if (sf_polylog_r_core(s, x, out)) return true;
    if (!isfinite(s) || !isfinite(x) || !(x < 1.0)) return false;
    double vr, vi;
    if (!flint_polylog_d(s, 0.0, x, 0.0, &vr, &vi) || vi != 0.0) return false;
    *out = vr;
    return true;
}
static bool sf_polylog_r_core(double s, double x, double* out) {
    if (!isfinite(s) || !isfinite(x)) return false;
    if (s == 2.0) return sf_dilog_r(x, out);
    if (fabs(x) > 1.0) {
        if (s <= -1.0 && s == floor(s) && s >= -1.0e6) {   /* real rational function */
            double vi;
            return zm_polylog_negint_outside(s, x, 0.0, out, &vi);
        }
        /* x < -1: Li_s is real there (the cut is [1, Inf)), and Jonquiere's
         * expansion in mu = log x = log|x| + i pi still converges while
         * |mu| < 2 pi; to |log|x|| <= 4.5 (|mu| <= 5.5, ratio <= 0.88) it does
         * so in well under its 300 terms.  This was arbitrary precision before,
         * 30 ms per value (PolyLog[2.5, -5.]).  The imaginary parts cancel; a
         * residue above rounding means the doubles could not hold it. */
        if (x < -1.0) {
            double vr, vi;
            if (log(-x) <= 4.5 && zm_polylog_jonq_c(s, log(-x), M_PI, &vr, &vi) &&
                isfinite(vr) && fabs(vi) <= 1e-12 * fabs(vr)) {
                *out = vr;
                return true;
            }
            return false;                              /* -> arb, in sf_polylog_r */
        }
        return false;                                  /* complex (x > 1) */
    }
    if (s == 1.0) {                                    /* -log(1 - x) */
        if (x == 1.0) return false;
        *out = -log1p(-x);
        return true;
    }
    if (s == 0.0) {                                    /* x / (1 - x) */
        if (x == 1.0) return false;
        *out = x / (1.0 - x);
        return true;
    }
    if (x == 0.0) { *out = 0.0; return true; }
    if (x == 1.0) return s > 1.0 ? sf_zeta_r(s, out) : false;
    if (x == -1.0) {                                   /* -(1 - 2^(1-s)) zeta(s) */
        double z;
        if (!sf_zeta_r(s, &z)) return false;
        *out = expm1((1.0 - s) * 0.6931471805599453) * z;
        return isfinite(*out);
    }
    double vr, vi;
    /* The defining series to |x| <= 3/4 (~130 terms, Neumaier-summed with a
     * double-double running power): Jonquiere's head Gamma(1-s) (-mu)^(s-1)
     * and sum cancel past its guard for |log x| > ~0.4, so 0.5 < x < 0.66
     * declined to arbitrary precision (1.3 ms per value at s = 2.5).  A series
     * that declines there falls through to Jonquiere as before. */
    bool done = false;
    if (fabs(x) <= 0.5) {
        if (!zm_polylog_series_c(s, x, 0.0, &vr, &vi)) return false;
        done = true;
    } else if (fabs(x) <= 0.75) {
        done = zm_polylog_series_c(s, x, 0.0, &vr, &vi);
    }
    if (done) {
        /* the series answered */
    } else {
        if (x < 0.0 && s >= 1.0) {
            /* Duplication: Li_s(-y) = 2^(1-s) Li_s(y^2) - Li_s(y). Benign for
             * s >= 1 (both pieces bounded by zeta(s)); for s < 1 Li_s(y)
             * diverges as y -> 1 and the difference cancels catastrophically. */
            double y = -x, a, b;
            if (!sf_polylog_r(s, y * y, &a) || !sf_polylog_r(s, y, &b)) return false;
            *out = pow(2.0, 1.0 - s) * a - b;
            return isfinite(*out);
        }
        /* Jonquiere in mu = log x, complex (log|x| + i pi) for negative x. */
        if (!zm_polylog_jonq_c(s, log(fabs(x)), x < 0.0 ? M_PI : 0.0, &vr, &vi)) return false;
    }
    *out = vr;
    return isfinite(vr);
}

bool sf_polylog_c(double sr, double si, double zr, double zi,
                  double* vr, double* vi) {
    if (!isfinite(sr) || !isfinite(si) || !isfinite(zr) || !isfinite(zi)) return false;
    /* A complex order: arb's acb_polylog at 53 bits on the precision ladder
     * (abort-protected, polled), certified or declined.  The MPFR zeta
     * expansion this bypassed called the Zeta and Gamma builtins per term
     * (0.26 s for PolyLog[0.5 + 3000. I, 0.9 + 0.1 I]) and lost every digit
     * to cancellation once |Im s| grew: that call returned -1.9*10^18 (true
     * 0.894 + 0.518 I). */
    if (si != 0.0) {
        if (zi == 0.0 && zr > 1.0) zi = -0.0;          /* below the cut */
        return flint_polylog_d(sr, si, zr, zi, vr, vi);
    }
    double s = sr;
    if (s == 2.0) return sf_dilog_c(zr, zi, vr, vi);
    if (zi == 0.0) {
        if (zr >= -1.0 && zr <= 1.0) {
            double v;
            if (!sf_polylog_r(s, zr, &v)) return false;
            *vr = v; *vi = 0.0;
            return true;
        }
        if (s <= -1.0 && s == floor(s) && s >= -1.0e6)  /* no cut: a rational function */
            return zm_polylog_negint_outside(s, zr, 0.0, vr, vi);
        if (zr > 1.0) zi = -0.0;                       /* below the cut */
    }
    if (s <= -1.0 && s == floor(s) && s >= -1.0e6 && zr * zr + zi * zi > 1.0)
        return zm_polylog_negint_outside(s, zr, zi, vr, vi);
    if (s == 1.0) {                                    /* -log(1 - z) */
        double wr = 1.0 - zr, wi = -zi;
        *vr = -log(hypot(wr, wi));
        *vi = -atan2(wi, wr);
        return isfinite(*vr);
    }
    if (s == 0.0) {                                    /* z / (1 - z) */
        zm_div(zr, zi, 1.0 - zr, -zi, vr, vi);
        return isfinite(*vr) && isfinite(*vi);
    }
    double m2 = zr * zr + zi * zi;
    if (m2 <= 0.25) return zm_polylog_series_c(s, zr, zi, vr, vi);
    double mr, mi;
    zm_log(zr, zi, &mr, &mi);
    if (hypot(mr, mi) < 3.6) return zm_polylog_jonq_c(s, mr, mi, vr, vi);
    if (m2 > 1.0 && s == floor(s) && s >= 2.0)
        return zm_polylog_invert_c((int)s, zr, zi, vr, vi);
    return false;
}
