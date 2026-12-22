/* Machine-precision regularized incomplete gamma P(a, x), Q(a, x) and the
 * inverses in x, for real a > 0 and x >= 0.  See sf_machine_incgamma.h for the
 * contract; this file is the one implementation behind the scalar, packed /
 * NDArray and Compile[] surfaces of GammaRegularized and
 * InverseGammaRegularized at real machine arguments.
 *
 * Forward (P and Q, the smaller computed directly, the other as 1 - it):
 *   a > 20 and |eta| <= 1.2   Temme's uniform asymptotic expansion
 *                             (DLMF 8.12.8): erfc(+-eta sqrt(a/2))/2 plus
 *                             exp(-a eta^2/2)/sqrt(2 pi a) sum_k c_k(eta)/a^k, with
 *                             the c_k as Taylor series in eta (generated table,
 *                             tools/gen_incgamma_tables.py).  This is the region
 *                             x ~ a of a large a, where the series and the
 *                             fraction both need O(sqrt a) terms.
 *   otherwise, the selection of Cephes / SciPy (igam.c):
 *     x > 1.1, x >= a         Legendre's continued fraction for Q (DLMF 8.9.2),
 *                             evaluated backward from its converged depth;
 *     x > 1.1, x < a          the positive series for P (DLMF 8.7.1);
 *     x <= 1.1                the series for P, or, where P is near 1 (a small),
 *                             the alternating Taylor series of Q with
 *                             1 - x^a/Gamma(1 + a) formed by expm1 and an
 *                             lgamma(1 + a) Taylor series (no cancellation).
 *   The prefactor x^a e^-x/Gamma(a) is pow * exp / tgamma for a < 10 (each within
 *   an ulp or so), else the Stirling form sqrt(a/(2 pi)) exp(a log1pmx(sigma) -
 *   S(a)), sigma = (x - a)/a, whose exponent carries no cancellation.
 *
 * Inverse: the initial approximation of DiDonato and Morris (ACM TOMS 12 (1986)
 * 377-393, eqs. 21-36: power series near 0, the asymptotic forms in the tails,
 * Wilson-Hilferty with Temme's corrections in the body), then Halley's method
 * on r(x) = ln(F(x)/t), F the smaller of P and Q, safeguarded by a bracket that
 * every evaluation narrows (F is monotone in x).  The logarithmic residual makes
 * the tails, where F is exponentially small, nearly linear.
 */
#include "sf_machine_incgamma.h"
#include "sf_machine_incgamma_tables.h"
#include "sf_machine_error.h"
#include "sf_machine_gamma.h"

#include <math.h>
#include <float.h>
#include <stdbool.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#define IG_EPS   1.1102230246251565e-16          /* 2^-53 */
#define IG_EULER 0.57721566490153286061
#define IG_LN_SQRT_2PI 0.91893853320467274178     /* ln sqrt(2 pi) */

/* ---- small helpers ---------------------------------------------------------- */

/* log(1 + x) - x without cancellation (x > -1). */
static double ig_log1pmx(double x) {
    if (fabs(x) < 0.5) {
        /* with u = x/(2 + x): log(1 + x) = 2 atanh(u) and 2u - x = -x u, so
         * log1p(x) - x = -x u + 2 (u^3/3 + u^5/5 + ...), a series in u^2 <= 0.04:
         * no cancellation and about ten terms */
        double u = x / (2.0 + x), u2 = u * u, t = u * u2, s = 0.0;
        for (int k = 3; k < 80; k += 2) {
            double term = t / k;
            s += term;
            if (fabs(term) <= IG_EPS * 0.25 * fabs(s)) break;
            t *= u2;
        }
        return -x * u + 2.0 * s;
    }
    return log1p(x) - x;
}

/* lgamma(1 + x), accurate relative to its own size for small |x|. */
static double ig_lgam1p(double x) {
    if (fabs(x) <= 0.5) {
        double s = 0.0;
        for (int k = IGL_N - 1; k >= 1; k--) s = s * x + igl_c[k];
        return s * x;
    }
    return lgamma(1.0 + x);
}

/* Stirling's remainder S(a) = lnGamma(a) - ((a - 1/2) ln a - a + ln sqrt(2 pi)), a >= 10. */
static double ig_stirling(double a) {
    double r = 1.0 / a, r2 = r * r;
    return r * (1.0 / 12.0 + r2 * (-1.0 / 360.0 + r2 * (1.0 / 1260.0 + r2 * (-1.0 / 1680.0
               + r2 * (1.0 / 1188.0 - r2 * (691.0 / 360360.0))))));
}

double sf_igamma_fac(double a, double x) {
    if (!(x > 0.0)) return 0.0;
    if (a <= 170.0) {
        double g = tgamma(a);
        /* a ln x - x small: one exp of it is within ~|l| + 1 ulp, and log + exp
         * cost two thirds of pow + exp */
        double l = a * log(x) - x;
        if (fabs(l) <= 2.0 && isfinite(g) && g > 0.0) {
            double r = exp(l) / g;
            if (isfinite(r) && r >= DBL_MIN) return r;
        }
        /* pow, exp and tgamma are each within an ulp or two whatever the size
         * of their results: the most accurate route while all stay normal */
        double px = pow(x, a), ex = exp(-x);
        if (isfinite(g) && g > 0.0 && isfinite(px) && px >= DBL_MIN && ex >= DBL_MIN) {
            double r = (px / g) * ex;
            if (isfinite(r) && r >= DBL_MIN) return r;
        }
        if (a < 10.0) return exp(a * log(x) - x - lgamma(a));
    }
    /* Stirling: sqrt(a/(2 pi)) exp(a (ln(1 + sigma) - sigma) - S(a)), sigma = (x - a)/a.
     * Near x = a the log1pmx form has no cancellation; away from it sigma would
     * lose x to the rounding of x - a (x << a), so ln(x/a) is formed directly. */
    double sigma = (x - a) / a, e;
    if (fabs(sigma) < 0.5) e = a * ig_log1pmx(sigma);
    else e = a * log(x / a) + (a - x);
    e -= ig_stirling(a);
    return sqrt(a / (2.0 * M_PI)) * exp(e);
}

/* P by its positive series: fac/a * sum_{n>=0} x^n/((a+1)...(a+n)). */
static bool ig_p_series(double a, double x, double fac, double* P) {
    double r = a, c = 1.0, s = 1.0;
    for (int n = 0; n < 4000; n++) {
        r += 1.0;
        c *= x / r;
        s += c;
        if (c <= IG_EPS * s) { *P = s * fac / a; return true; }
    }
    return false;
}

/* Q by Legendre's continued fraction (DLMF 8.9.2) for Gamma(a, x)/(x^a e^-x),
 *     1/g,  g = b_0 + a_1/(b_1 + a_2/(b_2 + ...)),  b_i = x + 2i + 1 - a, a_i = -i (i - a),
 * used for x >= a (a <= 20 here; larger a near x = a is Temme's region).
 *
 * Evaluated BACKWARD from a fixed depth N (each level's rounding is damped
 * rather than compounded, as a forward Lentz or Wallis evaluation does: ~90
 * ulps near x = a ~ 1), as a ratio p/q of the tail t_i = a_i/(b_i + t_{i+1}) --
 * no division per level -- two levels per step:
 *     q'' = (b_{i-1} b_i + a_i) q + b_{i-1} p,   p'' = a_{i-1} b_i q + a_{i-1} p,
 * whose coefficients do not depend on (q, p), so the dependent chain is one
 * multiply-add per two levels.
 *
 * The depth: the number of backward levels after which the value no longer
 * changes by more than 5e-16 was measured over 0.001 <= a <= 20.5,
 * max(a, 1.1) <= x <= 500 (a 1.03 x 1.02 geometric grid); it stays below
 *     90/x + 8 + 1.6 sqrt(a) min(1, sqrt(a)/(x - a + 1))
 * by a factor 1.085 at worst, and N is 1.3 times that plus 6.  (An a-priori
 * depth saves the forward pass a convergence test would need, which costs as
 * much as the evaluation.)  A positive integer a terminates the fraction
 * (a_a = 0), harmlessly inside the recurrence. */
static bool ig_q_cf(double a, double x, double fac, double* Q) {
    double ra = sqrt(a);
    double est = 90.0 / x + 8.0 + 1.6 * ra * fmin(1.0, ra / (x - a + 1.0));
    int N = (int)(1.3 * est) + 6;
    if (N > 4000) return false;
    N += N & 1;                                    /* even: whole two-level steps */
    double q = 1.0, p = 0.0;
    for (double i = (double)N; i >= 2.0; i -= 2.0) {
        double ai = -i * (i - a), bi = x + 2.0 * i + 1.0 - a;
        double i1 = i - 1.0, ai1 = -i1 * (i1 - a), bi1 = bi - 2.0;
        double nq = (bi1 * bi + ai) * q + bi1 * p;
        double np = (ai1 * bi) * q + ai1 * p;
        q = nq; p = np;
        if (fabs(q) > 1e200) { q *= 1e-200; p *= 1e-200; }
    }
    double g = (x + 1.0 - a) + p / q;
    if (!isfinite(g) || !(g > 0.0)) return false;
    *Q = fac / g;          /* fac = x^a e^-x/Gamma(a) */
    return true;
}

/* Q for small x by the Taylor series of the lower function:
 * Q = 1 - x^a/Gamma(a+1) + x^a/Gamma(a) sum_{n>=1} (-x)^n/(n! (a+n)),
 * with 1 - x^a/Gamma(a+1) = -expm1(a ln x - lgamma(1+a)). */
static bool ig_q_small(double a, double x, double* Q) {
    double fac = 1.0, s = 0.0;
    for (int n = 1; n < 200; n++) {
        fac *= -x / n;
        double t = fac / (a + n);
        s += t;
        if (fabs(t) <= IG_EPS * fabs(s)) break;
    }
    double lx = log(x);
    double head = -expm1(a * lx - ig_lgam1p(a));
    *Q = head - exp(a * lx - lgamma(a)) * s;
    return isfinite(*Q);
}

/* Temme's uniform expansion: the upper (upper = true) or the lower function.
 * The double sum sum_k a^-k sum_n d[k][n] eta^n is truncated by the bounds
 * igt_b (the table's |d[k][n]| 3^n): rows while igt_b[k] a^-k > 2e-18, and as
 * many eta terms as (|eta|/3)^n needs to fall below 2e-18 relative to the
 * leading row's 1/3.  The rows are evaluated together, one Horner step in eta
 * across all of them at a time, so the chains are independent (no serial
 * per-row dependency) and the loop bounds are fixed in advance. */
static double ig_temme(double a, double x, bool upper) {
    double sigma = (x - a) / a;
    double lm = ig_log1pmx(sigma);                 /* <= 0 */
    double eta = sqrt(-2.0 * lm);
    if (x < a) eta = -eta;
    double sgn = upper ? 1.0 : -1.0;
    double res = 0.5 * erfc(sgn * eta * sqrt(0.5 * a));
    int kK = 1;
    {
        double ia = 1.0 / a, f = ia;
        while (kK < IGT_K && igt_b[kK] * f > 2e-18) { kK++; f *= ia; }
    }
    int nN = IGT_N;
    {
        double r = fabs(eta) / 3.0;
        if (r < 1e-3) nN = 8;
        else {
            double n = ceil(log(6e-18) / log(r)) + 1.0;
            if (n < (double)IGT_N) nN = n < 2.0 ? 2 : (int)n;
        }
    }
    double acc[IGT_K];
    for (int k = 0; k < kK; k++) acc[k] = igt_d[k][nN - 1];
    for (int n = nN - 2; n >= 0; n--)
        for (int k = 0; k < kK; k++) acc[k] = acc[k] * eta + igt_d[k][n];
    double ia = 1.0 / a, sum = acc[kK - 1];
    for (int k = kK - 2; k >= 0; k--) sum = sum * ia + acc[k];
    return res + sgn * exp(a * lm) * sum / sqrt(2.0 * M_PI * a);
}

/* The Temme region: a large and x within the band where the eta series is
 * fully resolved (|eta| <= 1.2: 0.22 a <~ x <~ 2.6 a). */
static bool ig_in_temme(double a, double x) {
    if (!(a > 20.0)) return false;
    double sigma = (x - a) / a;
    if (sigma < -0.75 || sigma > 1.7) return false;
    return -2.0 * ig_log1pmx(sigma) <= 1.44;
}

/* P, Q and (when fac_out) the prefactor x^a e^-x/Gamma(a) (0 when not formed). */
static bool ig_pq(double a, double x, double* P, double* Q, double* fac_out) {
    double p = 0.0, q = 0.0, fac = 0.0;
    if (fac_out) *fac_out = 0.0;
    if (x == 0.0) { *P = 0.0; *Q = 1.0; return true; }
    if (isinf(x)) { *P = 1.0; *Q = 0.0; return true; }
    if (ig_in_temme(a, x)) {
        if (x >= a) { q = ig_temme(a, x, true);  p = 1.0 - q; }
        else        { p = ig_temme(a, x, false); q = 1.0 - p; }
        *P = p; *Q = q;
        return isfinite(p) && isfinite(q) && p >= 0.0 && q >= 0.0;
    }
    bool q_direct;
    if (x > 1.1) q_direct = x >= a;
    else if (x <= 0.5) q_direct = !(-0.4 / log(x) < a);
    else q_direct = !(x * 1.1 < a);
    if (q_direct && x <= 1.1) {
        if (!ig_q_small(a, x, &q)) return false;
        p = 1.0 - q;
    } else {
        fac = sf_igamma_fac(a, x);
        if (q_direct) {
            /* Just above x = a the fraction converges slowly (some 80 levels of
             * dependent multiply-adds at a ~ 2) while the series for P still
             * takes only a few dozen cheap terms: where it finds P <= 2/3, the
             * complement Q >= 1/3 loses at most a bit, so take it. */
            /* below the Wilson-Hilferty 0.6-quantile a (1 - 1/(9a) + z/(3 sqrt a))^3,
             * z = Phi^-1(0.6) = 0.2533, P is (very nearly always) <= 2/3: only
             * there is the series tried, so the fraction's points do not pay
             * for it as well */
            double w = 1.0 - 1.0 / (9.0 * a) + 0.08444 / sqrt(a);
            if (fac != 0.0 && x < a * w * w * w && ig_p_series(a, x, fac, &p) &&
                p <= 2.0 / 3.0) {
                q = 1.0 - p;
                if (fac_out) *fac_out = fac;
                *P = p; *Q = q;
                return isfinite(p) && isfinite(q);
            }
            if (fac == 0.0) { q = 0.0; }
            else if (!ig_q_cf(a, x, fac, &q)) return false;
            p = 1.0 - q;
        } else {
            if (fac == 0.0) { p = 0.0; }
            else if (!ig_p_series(a, x, fac, &p)) return false;
            q = 1.0 - p;
        }
    }
    if (fac_out) *fac_out = fac;
    *P = p; *Q = q;
    return isfinite(p) && isfinite(q);
}

bool sf_igamma_pq(double a, double x, double* P, double* Q) {
    if (!(a > 0.0) || !isfinite(a) || !(x >= 0.0)) return false;   /* NaN-safe */
    double p, q;
    if (!ig_pq(a, x, &p, &q, NULL)) return false;
    if (p < 0.0) p = 0.0;
    if (q < 0.0) q = 0.0;
    /* A requested value below the normal range -- or one that underflowed to
     * 0 though the function is positive for 0 < x < inf -- is not a trusted
     * machine number: the caller's arbitrary-precision path keeps the exponent. */
    bool interior = x > 0.0 && !isinf(x);
    if (P && (p < DBL_MIN) && (p != 0.0 || interior)) return false;
    if (Q && (q < DBL_MIN) && (q != 0.0 || interior)) return false;
    if (P) *P = p;
    if (Q) *Q = q;
    return true;
}

bool sf_igamma_diff(double a, double z0, double z1, double* out) {
    if (!(a > 0.0) || !isfinite(a) || !(z0 >= 0.0) || !(z1 >= 0.0)) return false;
    if (z0 == z1) { *out = 0.0; return true; }
    double sign = 1.0;
    if (z0 > z1) { double t = z0; z0 = z1; z1 = t; sign = -1.0; }
    double P0, Q0, P1, Q1;
    if (!ig_pq(a, z0, &P0, &Q0, NULL) || !ig_pq(a, z1, &P1, &Q1, NULL)) return false;
    /* Q(z0) - Q(z1) = P(z1) - P(z0): difference the pair that is small, so the
     * cancellation is only the one the value itself carries */
    double v = (Q0 < P1) ? Q0 - Q1 : P1 - P0;
    if (!isfinite(v)) return false;
    if (v != 0.0 && fabs(v) < DBL_MIN) return false;
    *out = sign * v;
    return true;
}

/* ---- the inverse ------------------------------------------------------------ */

/* Phi^-1(p), the standard normal quantile, from the complementary error
 * function's inverse (both arguments, so neither tail rounds). */
static double ig_normal_quantile(double p, double q) {
    double r;
    if (p < 0.5) {
        if (!sf_inverse_erfc_r(2.0 * p, &r)) return 0.0;
        return -M_SQRT2 * r;
    }
    if (!sf_inverse_erfc_r(2.0 * q, &r)) return 0.0;
    return M_SQRT2 * r;
}

/* DiDonato-Morris: sum_{n=0}^{N} x^n/((a+1)...(a+n)), stopped below tol. */
static double ig_dm_sn(double a, double x, int N, double tol) {
    double sum = 1.0, part = 1.0;
    for (int i = 1; i <= N; i++) {
        part *= x / (a + i);
        sum += part;
        if (part < tol) break;
    }
    return sum;
}

/* DiDonato-Morris eq. 25: the upper tail, y = -ln(q Gamma(a)) large. */
static double ig_dm_eq25(double a, double y) {
    double c1 = (a - 1.0) * log(y);
    double c1_2 = c1 * c1, c1_3 = c1_2 * c1, c1_4 = c1_2 * c1_2;
    double a2 = a * a, a3 = a2 * a;
    double c2 = (a - 1.0) * (1.0 + c1);
    double c3 = (a - 1.0) * (-(c1_2 / 2.0) + (a - 2.0) * c1 + (3.0 * a - 5.0) / 2.0);
    double c4 = (a - 1.0) * ((c1_3 / 3.0) - (3.0 * a - 5.0) * c1_2 / 2.0 +
                             (a2 - 6.0 * a + 7.0) * c1 + (11.0 * a2 - 46.0 * a + 47.0) / 6.0);
    double c5 = (a - 1.0) * (-(c1_4 / 4.0) + (11.0 * a - 17.0) * c1_3 / 6.0 +
                             (-3.0 * a2 + 13.0 * a - 13.0) * c1_2 +
                             (2.0 * a3 - 25.0 * a2 + 72.0 * a - 61.0) * c1 / 2.0 +
                             (25.0 * a3 - 195.0 * a2 + 477.0 * a - 379.0) / 12.0);
    double y2 = y * y, y3 = y2 * y, y4 = y2 * y2;
    return y + c1 + (c2 / y) + (c3 / y2) + (c4 / y3) + (c5 / y4);
}

/* The initial approximation (DiDonato & Morris 1986, as organised in Boost's
 * igamma_inverse).  Only a starting point: the Halley loop makes it exact. */
static double ig_inv_guess(double a, double p, double q) {
    double r;
    if (a == 1.0) return q < 0.5 ? -log(q) : -log1p(-p);
    if (a < 1.0) {
        double g = tgamma(a);
        double b = q * g;
        if (b > 0.6 || (b >= 0.45 && a >= 0.3)) {
            double u;                                       /* eq. 21 */
            if (b * q > 1e-8 && q > 1e-5) u = pow(p * g * a, 1.0 / a);
            else u = exp((-q / a) - IG_EULER);
            r = u / (1.0 - (u / (a + 1.0)));
        } else if (a < 0.3 && b >= 0.35) {                  /* eq. 22 */
            double t = exp(-IG_EULER - b);
            double u = t * exp(t);
            r = t * exp(u);
        } else if (b > 0.15 || a >= 0.3) {                  /* eq. 23 */
            double y = -log(b);
            double u = y - (1.0 - a) * log(y);
            r = y - (1.0 - a) * log(u) - log(1.0 + (1.0 - a) / (1.0 + u));
        } else if (b > 0.1) {                               /* eq. 24 */
            double y = -log(b);
            double u = y - (1.0 - a) * log(y);
            r = y - (1.0 - a) * log(u) -
                log((u * u + 2.0 * (3.0 - a) * u + (2.0 - a) * (3.0 - a)) /
                    (u * u + (5.0 - a) * u + 2.0));
        } else {                                            /* eq. 25 */
            r = ig_dm_eq25(a, -log(b));
        }
        return r;
    }
    double s = ig_normal_quantile(p, q);                    /* eq. 32 */
    double s2 = s * s, s3 = s2 * s, s4 = s2 * s2, s5 = s4 * s;
    double ra = sqrt(a);
    double w = a + s * ra + (s2 - 1.0) / 3.0;               /* eq. 31 */
    w += (s3 - 7.0 * s) / (36.0 * ra);
    w -= (3.0 * s4 + 7.0 * s2 - 16.0) / (810.0 * a);
    w += (9.0 * s5 + 256.0 * s3 - 433.0 * s) / (38880.0 * a * ra);
    if (a >= 500.0 && fabs(1.0 - w / a) < 1e-6) return w;
    if (p > 0.5) {
        if (w < 3.0 * a) return w;
        double D = fmax(2.0, a * (a - 1.0));
        double lg = lgamma(a);
        double lb = log(q) + lg;
        if (lb < -D * 2.3) return ig_dm_eq25(a, -lb);       /* eq. 25 */
        double u = -lb + (a - 1.0) * log(w) - log(1.0 + (1.0 - a) / (1.0 + w));   /* eq. 33 */
        return -lb + (a - 1.0) * log(u) - log(1.0 + (1.0 - a) / (1.0 + u));
    }
    double z = w, ap1 = a + 1.0, ap2 = a + 2.0;
    if (w < 0.15 * ap1) {                                   /* eq. 35 */
        double v = log(p) + lgamma(ap1);
        z = exp((v + w) / a);
        s = log1p(z / ap1 * (1.0 + z / ap2));
        z = exp((v + z - s) / a);
        s = log1p(z / ap1 * (1.0 + z / ap2));
        z = exp((v + z - s) / a);
        s = log1p(z / ap1 * (1.0 + z / ap2 * (1.0 + z / (a + 3.0))));
        z = exp((v + z - s) / a);
    }
    if (z <= 0.01 * ap1 || z > 0.7 * ap1) return z;
    double ls = log(ig_dm_sn(a, z, 100, 1e-4));             /* eq. 36 */
    double v = log(p) + lgamma(ap1);
    z = exp((v + z - ls) / a);
    return z * (1.0 - (a * log(z) - z - v + ls) / (a - z));
}

bool sf_igamma_inv(double a, double p, double q, double* x) {
    if (!(a > 0.0) || !isfinite(a) || !(p >= 0.0) || !(q >= 0.0)) return false;
    if (p == 0.0) { *x = 0.0; return true; }
    if (q == 0.0) { *x = INFINITY; return true; }
    if (a == 1.0) {                       /* Q = e^-x: the closed form */
        double r = q < 0.5 ? -log(q) : -log1p(-p);
        if (!(r > 0.0) || !isfinite(r) || r < DBL_MIN) return false;
        *x = r;
        return true;
    }
    bool lower = p < q;                   /* solve on the smaller side */
    double t = lower ? p : q;
    double xc = ig_inv_guess(a, p, q);
    if (!(xc > 0.0) || !isfinite(xc)) xc = a;
    double lo = 0.0, hi = INFINITY;
    for (int it = 0; it < 60; it++) {
        double P, Q, fac;
        if (!ig_pq(a, xc, &P, &Q, &fac)) return false;
        double F = lower ? P : Q;
        if (F == t) break;
        /* the bracket: P increases with x, Q decreases */
        if ((F > t) == lower) hi = xc; else lo = xc;
        if (fac == 0.0) fac = sf_igamma_fac(a, xc);
        double D = fac / xc;              /* x^(a-1) e^-x / Gamma(a) */
        double xn;
        bool ok = F > 0.0 && D > 0.0 && isfinite(D);
        if (ok) {
            double rel = (F - t) / t;
            double r = fabs(rel) < 0.5 ? log1p(rel) : log(F / t);   /* ln(F/t) */
            double rp = lower ? D / F : -D / F;                     /* r' */
            double u = r / rp;                                      /* Newton step */
            if (fabs(r) <= 2.0 * IG_EPS) {
                /* the residual is at rounding level: one last Newton correction
                 * (it moves x by at most the conditioning's share of an ulp) */
                xn = xc - u;
                if (isfinite(xn) && xn > 0.0) xc = xn;
                break;
            }
            double h = (a - 1.0) / xc - 1.0 + (lower ? -D / F : D / F);   /* r''/r' */
            double den = 1.0 - 0.5 * u * h;
            bool halley = den > 0.5 && den < 2.0;
            double step = halley ? u / den : u;                     /* Halley, else Newton */
            xn = xc - step;
            ok = isfinite(xn) && xn > lo && xn < hi;
            /* A tiny step that leaves the bracket: F is at its rounding noise
             * (the bracket end just set came from that noise), so x has
             * converged -- bisecting from here would throw it away. */
            if (!ok && isfinite(xn) && fabs(step) <= 1e-9 * fabs(xc)) break;
            /* Converged: the step is at rounding level, or it is a Halley step
             * below 1e-7 relative -- the cubic convergence leaves an error of
             * order 1e-21 behind it, so evaluating once more would not move x. */
            if (ok && (fabs(step) <= 2.0 * IG_EPS * fabs(xn) ||
                       (halley && fabs(step) <= 1e-7 * fabs(xn)))) { xc = xn; break; }
        }
        if (!ok) {                        /* bisect the bracket (geometrically) */
            if (isinf(hi)) xn = fmax(xc, lo) * 2.0;
            else if (lo == 0.0) xn = fmin(xc, hi) * 0.5;
            else xn = sqrt(lo * hi);
        }
        if (xn == xc) break;
        xc = xn;
        if (it == 59) return false;
    }
    if (!(xc > 0.0) || !isfinite(xc) || xc < DBL_MIN) return false;
    *x = xc;
    return true;
}

bool sf_igamma_inv3(double a, double z0, double s, double* z) {
    if (!(a > 0.0) || !isfinite(a) || !(z0 >= 0.0) || !isfinite(s)) return false;
    if (s == 0.0) { *z = z0; return true; }
    double P0, Q0;
    if (!ig_pq(a, z0, &P0, &Q0, NULL)) return false;
    double qt = Q0 - s, pt = P0 + s;      /* Q(z) = Q(z0) - s, P(z) = P(z0) + s */
    if (!(qt >= 0.0) || !(pt >= 0.0)) return false;
    return sf_igamma_inv(a, pt, qt, z);
}

/* ---- complex arguments --------------------------------------------------------- */

/* (re, im) helpers, spelled out (no <complex.h>). */
static void igc_mul(double a, double b, double c, double d, double* r, double* i) {
    *r = a * c - b * d; *i = a * d + b * c;
}
static bool igc_div(double a, double b, double c, double d, double* r, double* i) {
    if (fabs(c) >= fabs(d)) {
        if (c == 0.0) return false;
        double t = d / c, den = c + d * t;
        *r = (a + b * t) / den; *i = (b - a * t) / den;
    } else {
        double t = c / d, den = c * t + d;
        *r = (a * t + b) / den; *i = (b * t - a) / den;
    }
    return isfinite(*r) && isfinite(*i);
}

/* Q(a, z) for complex a, z (the principal branch, cut along z < 0, z = x + 0i
 * on the cut taking the upper side as the reference does):
 *   |z| large against |a|:  Q = e^L / g, L = a log z - z - log Gamma(a), g the
 *                           Legendre fraction (DLMF 8.9.2) evaluated backward from
 *                           the depth a forward Lentz pass found;
 *   otherwise:              P = e^(L - log a) sum_n z^n/((a+1)...(a+n)) and Q = 1 - P,
 *                           declined where the terms rise far above the sum
 *                           (cancellation) or the complement cancels.
 * Gamma(a) is the shared complex machine Gamma (sf_machine_gamma.c).  False --
 * the caller takes arb at 53 bits -- wherever a route is not trusted. */
bool sf_igamma_q_complex(double ar, double ai, double zr, double zi, double* rr, double* ri) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(zr) || !isfinite(zi)) return false;
    double az = hypot(zr, zi), aa = hypot(ar, ai);
    if (az == 0.0 || az > 1e6 || aa > 150.0) return false;
    double gr, gi;
    if (!sfg_gamma_c(ar, ai, &gr, &gi)) return false;
    double gm = hypot(gr, gi);
    if (!(gm > 0.0) || !isfinite(gm)) return false;
    /* L = a log z - z - log Gamma(a) */
    double lzr = log(az), lzi = atan2(zi, zr);
    double lgr = log(gm), lgi = atan2(gi, gr);
    double tr, ti;
    igc_mul(ar, ai, lzr, lzi, &tr, &ti);
    double Lr = tr - zr - lgr, Li = ti - zi - lgi;
    if (az > 1.5 * aa + 4.0) {
        /* Legendre's fraction for Gamma(a, z)/(z^a e^-z) = 1/g: depth by Lentz */
        const double TINY = 1e-300;
        double br = zr + 1.0 - ar, bi = zi - ai;
        double Cr = 1.0 / TINY, Ci = 0.0, Dr, Di;
        if (!igc_div(1.0, 0.0, br, bi, &Dr, &Di)) return false;
        int depth = -1;
        for (int n = 1; n <= 2000; n++) {
            /* a_n = -n (n - a), b_n = z + 2n + 1 - a */
            double anr = -(double)n * ((double)n - ar), ani = (double)n * ai;
            br += 2.0;
            double xr, xi;
            igc_mul(anr, ani, Dr, Di, &xr, &xi);
            xr += br; xi += bi;
            if (hypot(xr, xi) < TINY) xr = TINY;
            if (!igc_div(1.0, 0.0, xr, xi, &Dr, &Di)) return false;
            double yr, yi;
            if (!igc_div(anr, ani, Cr, Ci, &yr, &yi)) return false;
            Cr = br + yr; Ci = bi + yi;
            if (hypot(Cr, Ci) < TINY) Cr = TINY;
            double er, ei;
            igc_mul(Cr, Ci, Dr, Di, &er, &ei);
            if (hypot(er - 1.0, ei) < 1e-16) { depth = n; break; }
        }
        if (depth < 0) return false;
        int N = depth + depth / 4 + 8;
        double tr2 = 0.0, ti2 = 0.0;
        for (int n = N; n >= 1; n--) {
            double anr = -(double)n * ((double)n - ar), ani = (double)n * ai;
            double denr = zr + 2.0 * n + 1.0 - ar + tr2, deni = zi - ai + ti2;
            if (!igc_div(anr, ani, denr, deni, &tr2, &ti2)) return false;
        }
        double g_r = zr + 1.0 - ar + tr2, g_i = zi - ai + ti2;
        double er = exp(Lr);
        if (!isfinite(er)) return false;
        double pr = er * cos(Li), pi_ = er * sin(Li);
        if (!igc_div(pr, pi_, g_r, g_i, rr, ri)) return false;
        return true;
    }
    /* the series of P: sum_n z^n/((a+1)...(a+n)) */
    double sr = 1.0, si = 0.0, cr = 1.0, ci = 0.0, big = 1.0;
    int n;
    for (n = 1; n < 2000; n++) {
        double qr, qi;
        if (!igc_div(zr, zi, ar + n, ai, &qr, &qi)) return false;
        double nr, ni;
        igc_mul(cr, ci, qr, qi, &nr, &ni);
        cr = nr; ci = ni;
        sr += cr; si += ci;
        double m = hypot(cr, ci);
        if (m > big) big = m;
        if (m <= 1e-17 * hypot(sr, si)) break;
    }
    if (n >= 2000) return false;
    double sm = hypot(sr, si);
    if (!(sm > 0.0) || big > 8.0 * sm) return false;    /* the terms cancelled */
    /* P = e^(L - log a) S */
    double lar = log(aa), lai = atan2(ai, ar);
    double er = exp(Lr - lar);
    if (!isfinite(er)) return false;
    double pr = er * cos(Li - lai), pi_ = er * sin(Li - lai);
    double Pr, Pi;
    igc_mul(pr, pi_, sr, si, &Pr, &Pi);
    double qr = 1.0 - Pr, qi = -Pi;
    /* the complement keeps its digits only while it is not much smaller than P */
    if (!(hypot(qr, qi) >= 0.5 * hypot(Pr, Pi))) return false;
    *rr = qr; *ri = qi;
    return isfinite(qr) && isfinite(qi);
}
