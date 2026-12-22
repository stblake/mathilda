/* Machine-precision regularized incomplete beta I_x(a, b), its complement and
 * its inverse, for real a, b > 0 and 0 <= x <= 1.  See sf_machine_incbeta.h
 * for the contract.
 *
 * Forward.  x and y = 1 - x are carried as an exact pair (one a double, the
 * other a double-double), so a point near 1 loses nothing.  On the side of the
 * mean (x <= a/(a+b)) I is computed directly, otherwise J = I_y(b, a), and the
 * other is the complement:
 *     I = x^a y^b / B(a, b) / F,
 *     F = b_0 + a_1/(b_1 + a_2/(b_2 + ...))           (DiDonato & Morris,
 *         ACM TOMS 18 (1992) 360-373, BFRAC; Boost's ibeta_fraction2)
 *     a_m = (a+m-1)(a+b+m-1) m (b-m) x^2/(a+2m-1)^2,
 *     b_m = m + m(b-m)x/(a+2m-1) + (a+m)(lambda + 1 + m(2-x))/(a+2m+1),
 *     lambda = a y - b x  (formed from the exact pair: it is the distance from
 *                          the transition point, and small there),
 * which, unlike the fraction of DLMF 8.17.22, stays well conditioned at the
 * transition point of large and unbalanced parameters (a = 66, b = 73641,
 * x = 9.1e-4: 4 ulps against 11,000).  It is evaluated backward from a depth
 * located by Wallis's forward recurrences (no division per level), as a ratio
 * of the tail, so each level's rounding is damped rather than compounded.
 * The prefactor x^a y^b/B(a, b): pow, pow and the machine Beta for small
 * parameters (each within an ulp or two), and for a, b >= 10 the Stirling form
 *     sqrt(a b/(2 pi n)) exp(a log1pmx(u) + b log1pmx(v) + S(n) - S(a) - S(b)),
 *     n = a + b,  u = (x n - a)/a,  v = (y n - b)/b,
 * whose two log1pmx terms are both <= 0 (no cancellation) and vanish at the
 * mean.
 *
 * Inverse.  The initial approximation of Numerical Recipes' invbetai (a
 * normal-quantile form for a, b >= 1, the two power tails otherwise), then
 * Halley's method on r = ln(F/t), F the smaller of I and J, in whichever of x
 * and 1 - x is the smaller variable, safeguarded by a bracket.
 */
#include "sf_machine_incbeta.h"
#include "sf_machine_gamma.h"
#include "sf_machine_error.h"
#include "sf_dd.h"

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

#define IB_EPS 1.1102230246251565e-16

/* log(1 + x) - x without cancellation (x > -1). */
static double ib_log1pmx(double x) {
    if (fabs(x) < 0.5) {
        /* with u = x/(2 + x): log(1 + x) = 2 atanh(u) and 2u - x = -x u, so
         * log1p(x) - x = -x u + 2 (u^3/3 + u^5/5 + ...), a series in u^2 <= 0.04:
         * no cancellation and about ten terms */
        double u = x / (2.0 + x), u2 = u * u, t = u * u2, s = 0.0;
        for (int k = 3; k < 80; k += 2) {
            double term = t / k;
            s += term;
            if (fabs(term) <= IB_EPS * 0.25 * fabs(s)) break;
            t *= u2;
        }
        return -x * u + 2.0 * s;
    }
    return log1p(x) - x;
}

/* Stirling's remainder S(z) = lnGamma(z) - ((z - 1/2) ln z - z + ln sqrt(2 pi)), z >= 10. */
static double ib_stirling(double z) {
    double r = 1.0 / z, r2 = r * r;
    return r * (1.0 / 12.0 + r2 * (-1.0 / 360.0 + r2 * (1.0 / 1260.0 + r2 * (-1.0 / 1680.0
               + r2 * (1.0 / 1188.0 - r2 * (691.0 / 360360.0))))));
}

/* s^e for s = S.hi + S.lo: pow on the high part, the low part to first order. */
static double ib_pow_dd(sdd s, double e) {
    double p = pow(s.hi, e);
    if (s.lo != 0.0) p *= 1.0 + e * (s.lo / s.hi);
    return p;
}

/* x^a y^b / B(a, b) for 0 < x < 1, y = 1 - x (the exact pair).  0 when it
 * underflows; false only on a non-finite intermediate. */
static bool ib_pref(sdd X, double a, sdd Y, double b, double Bc, double* out) {
    if (a >= 10.0 && b >= 10.0) {
        double n = a + b;
        sdd num = sdd_sub(sdd_mul_d(X, b), sdd_mul_d(Y, a));      /* x n - a */
        double d = num.hi + num.lo;
        /* a log1pmx(u) = a log(x n/a) - d and b log1pmx(v) = b log(y n/b) + d:
         * near the mean the log1pmx form (no cancellation); far from it u or v
         * approaches -1 and would lose x n/a (or y n/b) to the rounding of
         * d = x n - a, so the logarithm of the ratio is formed directly. */
        double u = d / a, v = -d / b;
        double ta = fabs(u) < 0.5 ? a * ib_log1pmx(u)
                                  : a * (log(X.hi * (n / a)) + X.lo / X.hi) - d;
        double tb = fabs(v) < 0.5 ? b * ib_log1pmx(v)
                                  : b * (log(Y.hi * (n / b)) + Y.lo / Y.hi) + d;
        double e = ta + tb + ib_stirling(n) - ib_stirling(a) - ib_stirling(b);
        double r = sqrt(a * b / (2.0 * M_PI * n)) * exp(e);
        if (!isfinite(r)) return false;
        *out = r;
        return true;
    }
    double B;
    bool haveB;
    if (a < 10.0 && b < 10.0) {
        /* three tgammas of positive arguments below 20, each within an ulp or
         * two: no cancellation to guard against (the shared sfg_beta pays for
         * the general, signed case).  Bc: the caller's cached value (an
         * inverse evaluates at one (a, b) several times). */
        B = Bc > 0.0 ? Bc : tgamma(a) / tgamma(a + b) * tgamma(b);
        haveB = B > 0.0 && isfinite(B);
    } else {
        haveB = sfg_beta(a, b, &B) && B > 0.0 && isfinite(B);
    }
    if (!haveB && (a >= 10.0 || b >= 10.0)) {
        /* Gamma(a + b) out of range: B = Gamma(m) Gamma(M)/Gamma(M + m) with
         * lnGamma(M + m) - lnGamma(M) in Stirling's difference form (no large
         * cancelling lgamma terms: those cost 700 ulps at a = 166, b = 3.9) */
        double M = a > b ? a : b, m = a > b ? b : a;
        double dl = (M - 0.5) * log1p(m / M) + m * log(M + m) - m +
                    ib_stirling(M + m) - ib_stirling(M);
        double g = tgamma(m);
        if (isfinite(g) && g > 0.0) { B = g * exp(-dl); haveB = B > 0.0 && isfinite(B); }
    }
    if (haveB) {
        double px = ib_pow_dd(X, a), py = ib_pow_dd(Y, b);
        if (px >= DBL_MIN && py >= DBL_MIN && isfinite(px) && isfinite(py)) {
            double r = (px / B) * py;
            if (isfinite(r) && r >= DBL_MIN) { *out = r; return true; }
        }
    }
    /* an intermediate left the double range: the logarithm, with ln B(a, b)
     * through Stirling's difference when a parameter is large (lgamma(2116) -
     * lgamma(2121.7) cancels 13 digits of two numbers near 14100) */
    double lb;
    if (a >= 10.0 || b >= 10.0) {
        double M = a > b ? a : b, m = a > b ? b : a;
        double dl = (M - 0.5) * log1p(m / M) + m * log(M + m) - m +
                    ib_stirling(M + m) - ib_stirling(M);
        lb = (m >= 10.0 ? (m - 0.5) * log(m) - m + 0.91893853320467274178 + ib_stirling(m)
                        : lgamma(m)) - dl;
    } else {
        lb = lgamma(a) + lgamma(b) - lgamma(a + b);
    }
    /* a ln x + b ln y in double-double: in a deep tail the exponent is several
     * hundred, and its rounding in double would cost that many ulps (the
     * inverse at p = 1e-296 lost 1,200) */
    sdd e = sdd_add(sdd_mul_d(sdd_log(X), a), sdd_mul_d(sdd_log(Y), b));
    e = sdd_add_d(e, -lb);
    double r = exp(e.hi) * (1.0 + e.lo);
    if (!isfinite(r)) return false;
    *out = r;
    return true;
}

/* The fraction F of I_x(a, b) = pref/F (BFRAC), with lambda = a y - b x given.
 *
 * The partial denominators carry the divisions by d_m = a + 2m - 1 and
 * d_m + 2; the equivalence transformation b_m -> c_m b_m, a_m -> c_m c_{m-1} a_m
 * with c_m = d_m (d_m + 2) (c_0 = 1) clears them, so a level costs only
 * multiplies and adds:
 *     B_m = m d_m (d_m + 2) + m (b - m) x (d_m + 2) + (a + m)(lambda + 1 + m (2 - x)) d_m,
 *     A_m = (a+m-1)(a+b+m-1) m (b-m) x^2 (d_m + 2)(d_m - 2)     (m >= 2),
 *     A_1 = a (a+b) (b-1) x^2 (a+3)/(a+1).
 * The depth comes from Wallis's forward recurrence (a division every fourth
 * level), the value from the backward ratio recurrence t_m = A_m/(B_m + t_{m+1}),
 * which damps each level's rounding rather than compounding it.  Both rescale
 * to keep the exponents in range. */
typedef struct { double a, b, x, lam1, twox, abm1, am1, x2; } IbFrac;
static inline void ib_frac_terms(const IbFrac* c, double dm, double* Am, double* Bm) {
    double d = c->am1 + 2.0 * dm, d2 = d + 2.0, bm = c->b - dm;
    *Bm = dm * d2 * (d + bm * c->x) + (c->a + dm) * (c->lam1 + dm * c->twox) * d;
    double num = (c->am1 + dm) * (c->abm1 + dm) * dm * bm * c->x2;
    *Am = (dm == 1.0) ? num * (c->a + 3.0) / (c->a + 1.0) : num * d2 * (d - 2.0);
}
static bool ib_frac(double a, double b, double x, double lam, double* F) {
    IbFrac c = { a, b, x, lam + 1.0, 2.0 - x, a + b - 1.0, a - 1.0, x * x };
    double b0 = a * (lam + 1.0) / (a + 1.0);
    double Am2 = 1.0, Am1 = b0, Bm2 = 0.0, Bm1 = 1.0;
    double gold = b0;
    int depth = -1;
    for (int m = 1; m <= 100000; m++) {
        double am, bm;
        ib_frac_terms(&c, (double)m, &am, &bm);
        double A = bm * Am1 + am * Am2, B = bm * Bm1 + am * Bm2;
        Am2 = Am1; Am1 = A; Bm2 = Bm1; Bm1 = B;
        if (am == 0.0) { depth = m; break; }            /* integer b: terminates */
        if ((m & 3) == 0) {
            double sc = fabs(B);
            if (sc > 1e200) { Am2 *= 1e-200; Am1 *= 1e-200; Bm2 *= 1e-200; Bm1 *= 1e-200; }
            else if (sc < 1e-200 && sc > 0.0) { Am2 *= 1e200; Am1 *= 1e200; Bm2 *= 1e200; Bm1 *= 1e200; }
            double g = Am1 / Bm1;
            if (fabs(g - gold) <= 1e-15 * fabs(g)) { depth = m; break; }
            gold = g;
        }
    }
    if (depth < 0) return false;
    int N = depth + depth / 8 + 4;
    double p = 0.0, q = 1.0;                         /* the tail as p/q */
    for (int m = N; m >= 1; m--) {
        double am, bm;
        ib_frac_terms(&c, (double)m, &am, &bm);
        double np = am * q, nq = bm * q + p;
        p = np; q = nq;
        double sc = fabs(q);
        if (sc > 1e200) { p *= 1e-200; q *= 1e-200; }
        else if (sc < 1e-200 && sc > 0.0) { p *= 1e200; q *= 1e200; }
    }
    double f = b0 + p / q;
    if (!isfinite(f) || !(f > 0.0)) return false;
    *F = f;
    return true;
}

/* lgamma(1 + x), accurate relative to its own size for small |x|: the
 * Taylor series -gamma x + sum_k (-1)^k zeta(k)/k x^k for |x| <= 1/4. */
static double ib_lgam1p(double x) {
    static const double zk[] = {   /* (-1)^k zeta(k)/k, k = 2..41 */
        8.22467033424113218236e-1, -4.00685634386531428467e-1, 2.70580808427784547879e-1,
        -2.07385551028673985266e-1, 1.69557176997408189952e-1, -1.4404989676884611812e-1,
        1.25509669524743042422e-1, -1.11334265869564690491e-1, 1.00099457512781808534e-1,
        -9.09540171458290422326e-2, 8.33538405461090040249e-2, -7.69325164113521914728e-2,
        7.14329462953613360592e-2, -6.66687058824204680329e-2, 6.2500955141213040742e-2,
        -5.8823978658684582339e-2, 5.55557676274036111022e-2, -5.26316793796166607336e-2,
        5.00000476981016936398e-2, -4.76190703301422279908e-2, 4.54545562932046694424e-2,
        -4.34782660530402593614e-2, 4.16666691503412104691e-2, -4.00000011921401405861e-2,
        3.84615390346751857063e-2, -3.70370373129893255495e-2, 3.57142858473333580282e-2,
        -3.44827586849193008108e-2, 3.33333333643775810807e-2, -3.22580645311504163388e-2,
        3.12500000072759744802e-2, -3.03030303065580455069e-2, 2.94117647075943447317e-2,
        -2.85714285722601100127e-2, 2.77777777781819978303e-2, -2.70270270272236745901e-2,
        2.63157894737799468302e-2, -2.56410256410722817859e-2, 2.50000000000227373696e-2,
        -2.43902439024501157897e-2 };
    if (fabs(x) > 0.25) return lgamma(1.0 + x);   /* the 40 terms below reach 1e-26 at |x| = 1/4 */
    double s = 0.0;
    for (int k = (int)(sizeof zk / sizeof zk[0]) - 1; k >= 0; k--) s = s * x + zk[k];
    return x * (-0.57721566490153286061 + x * s);
}

/* lnGamma(b + e) - lnGamma(b) for b > 0 and small |e| (|e| <= 1), relative
 * to its own size: Stirling's difference for b >= 10, which has no large
 * cancelling terms, shifted up by the recurrence below that. */
static double ib_lgamma_diff(double b, double e) {
    double shift = 0.0;
    while (b < 10.0) { shift += log1p(e / b); b += 1.0; }
    double d = (b - 0.5) * log1p(e / b) + e * log(b + e) - e +
               ib_stirling(b + e) - ib_stirling(b);
    return d - shift;
}

/* The power series of I_x(a, b) for a small parameter a <= 1 and b x <= 0.7
 * (DiDonato & Morris's BPSER):
 *     I = e^L (1 + a S),  L = a ln x - ln(a B(a, b)),
 *     S = sum_{j>=1} c_j x^j/(a + j),  c_j = prod_{i<=j} (i - b)/i,
 * with ln(a B(a, b)) = lnGamma(1 + a) - (lnGamma(b + a) - lnGamma(b)), each
 * piece formed to its own relative accuracy, and the complement as
 *     J = -expm1(L) - e^L a S
 * -- I is near 1 for a small a, and 1 - I would lose those digits.  b x <= 0.7
 * keeps the alternating c_j x^j from cancelling. */
static bool ib_small_a(double x, double a, double b, double* I, double* J) {
    double S = 0.0, c = 1.0, xj = 1.0;
    for (int j = 1; j < 200; j++) {
        c *= (j - b) / j;
        xj *= x;
        double t = c * xj / (a + j);
        S += t;
        if (fabs(t) <= 0.25 * IB_EPS * fabs(S) || t == 0.0) {
            double lab = ib_lgam1p(a) - ib_lgamma_diff(b, a);    /* ln(a B(a, b)) */
            double L = a * log(x) - lab;
            if (L > -1.0) {
                double eL = exp(L);
                *I = eL * (1.0 + a * S);
                *J = -expm1(L) - eL * a * S;
            } else {
                /* I is small: x^a from pow, whose rounding does not grow with
                 * the size of a ln x as exp(L) would */
                *I = pow(x, a) * exp(-lab) * (1.0 + a * S);
                *J = 1.0 - *I;
            }
            return isfinite(*I) && isfinite(*J) && *I >= 0.0 && *J >= 0.0;
        }
    }
    return false;
}

/* I and J at the exact pair (X, Y), plus the density x^(a-1) y^(b-1)/B(a, b)
 * (dens may be NULL). */
static bool ib_eval(sdd X, sdd Y, double a, double b, double* I, double* J, double* dens,
                    double Bc) {
    double x = X.hi + X.lo, y = Y.hi + Y.lo;
    if (x == 0.0) { *I = 0.0; *J = 1.0; if (dens) *dens = 0.0; return true; }
    if (y == 0.0) { *I = 1.0; *J = 0.0; if (dens) *dens = 0.0; return true; }
    double pref;
    if (!ib_pref(X, a, Y, b, Bc, &pref)) return false;
    if (dens) *dens = pref / (x * y);
    /* a small parameter: the power series where it converges without
     * cancellation (BFRAC is for a, b > 1) */
    if (a <= 1.0 && b * x <= 0.7 && x <= 0.7 && ib_small_a(x, a, b, I, J)) return true;
    if (b <= 1.0 && a * y <= 0.7 && y <= 0.7 && ib_small_a(y, b, a, J, I)) return true;
    sdd lamd = sdd_sub(sdd_mul_d(Y, a), sdd_mul_d(X, b));         /* a y - b x */
    double lam = lamd.hi + lamd.lo, F;
    if (lam >= 0.0) {                                             /* x <= a/(a+b) */
        if (pref == 0.0) { *I = 0.0; *J = 1.0; return true; }
        if (!ib_frac(a, b, x, lam, &F)) return false;
        *I = pref / F;
        *J = 1.0 - *I;
    } else {
        if (pref == 0.0) { *I = 1.0; *J = 0.0; return true; }
        if (!ib_frac(b, a, y, -lam, &F)) return false;
        *J = pref / F;
        *I = 1.0 - *J;
    }
    return isfinite(*I) && isfinite(*J) && *I >= 0.0 && *J >= 0.0;
}

static bool ib_args_ok(double a, double b) {
    return a > 0.0 && b > 0.0 && isfinite(a) && isfinite(b) && a >= 1e-150 && b >= 1e-150;
}

bool sf_ibeta_pq(double x, double a, double b, double* I, double* J) {
    if (!ib_args_ok(a, b) || !(x >= 0.0) || !(x <= 1.0)) return false;
    double i, j;
    if (!ib_eval(sdd_from(x), sdd_two_sum(1.0, -x), a, b, &i, &j, NULL, 0.0)) return false;
    /* a requested value below the normal range (or underflowed to 0 though
     * positive on 0 < x < 1) is not a trusted machine number */
    bool interior = x > 0.0 && x < 1.0;
    if (I && i < DBL_MIN && (i != 0.0 || interior)) return false;
    if (J && j < DBL_MIN && (j != 0.0 || interior)) return false;
    if (I) *I = i;
    if (J) *J = j;
    return true;
}

bool sf_ibeta_diff(double z0, double z1, double a, double b, double* out) {
    if (!ib_args_ok(a, b) || !(z0 >= 0.0) || !(z0 <= 1.0) || !(z1 >= 0.0) || !(z1 <= 1.0))
        return false;
    if (z0 == z1) { *out = 0.0; return true; }
    double sign = 1.0;
    if (z0 > z1) { double t = z0; z0 = z1; z1 = t; sign = -1.0; }
    double I0, J0, I1, J1;
    if (!ib_eval(sdd_from(z0), sdd_two_sum(1.0, -z0), a, b, &I0, &J0, NULL, 0.0) ||
        !ib_eval(sdd_from(z1), sdd_two_sum(1.0, -z1), a, b, &I1, &J1, NULL, 0.0)) return false;
    /* I(z1) - I(z0) = J(z0) - J(z1): difference the small pair */
    double v = (I1 < J0) ? I1 - I0 : J0 - J1;
    if (!isfinite(v) || (v != 0.0 && fabs(v) < DBL_MIN)) return false;
    *out = sign * v;
    return true;
}

/* ---- the inverse ------------------------------------------------------------ */

/* Initial approximation to the x with I_x(a, b) = p (q = 1 - p), after
 * Numerical Recipes' invbetai: for a, b >= 1 a normal quantile corrected for
 * skewness (Abramowitz & Stegun 26.5.22), else the two power-law tails. */
static double ib_guess(double a, double b, double p, double q) {
    if (a >= 1.0 && b >= 1.0) {
        double r;
        double pp = p < q ? p : q;
        if (!sf_inverse_erfc_r(2.0 * pp, &r)) r = 0.0;
        double z = M_SQRT2 * r;                      /* upper-tail quantile of min(p, q) */
        double s = p < q ? z : -z;                   /* Phi^-1(1 - p), A&S 26.5.22's y */
        double al = (s * s - 3.0) / 6.0;
        double h = 2.0 / (1.0 / (2.0 * a - 1.0) + 1.0 / (2.0 * b - 1.0));
        double w = (s * sqrt(al + h) / h) -
                   (1.0 / (2.0 * b - 1.0) - 1.0 / (2.0 * a - 1.0)) * (al + 5.0 / 6.0 - 2.0 / (3.0 * h));
        double x = a / (a + b * exp(2.0 * w));
        if (!(x > 0.0 && x < 1.0)) x = a / (a + b);
        return x;
    }
    double lab = log(a + b);
    double lna = log(a) - lab, lnb = log(b) - lab;
    double t = exp(a * lna) / a, u = exp(b * lnb) / b, w = t + u;
    if (p < t / w) return pow(a * w * p, 1.0 / a);
    return 1.0 - pow(b * w * q, 1.0 / b);
}

bool sf_ibeta_inv(double a, double b, double p, double q, double* x_out) {
    if (!ib_args_ok(a, b) || !(p >= 0.0) || !(q >= 0.0)) return false;
    if (p == 0.0) { *x_out = 0.0; return true; }
    if (q == 0.0) { *x_out = 1.0; return true; }
    if (a == 1.0 && b == 1.0) { *x_out = p; return true; }
    double x0 = ib_guess(a, b, p, q);
    if (!(x0 > 0.0) || !(x0 < 1.0) || !isfinite(x0)) x0 = a / (a + b);
    {
        /* The power-law tails, I ~ x^a/(a B) and 1 - I ~ (1-x)^b/(b B): in a
         * deep tail they are the better start, and they say in advance when
         * the answer leaves the double range -- an x below DBL_MIN declines
         * (the arbitrary-precision path keeps the exponent), a 1 - x below
         * 2^-54 rounds the answer to exactly 1. */
        double lB = lgamma(a) + lgamma(b) - lgamma(a + b);
        double lm = log(a / (a + b));
        if (p < q) {
            double lx = (log(p) + log(a) + lB) / a;
            if (lx < -700.0) return false;
            if (lx < lm - 2.0) x0 = exp(lx);
        } else {
            double ly = (log(q) + log(b) + lB) / b;
            if (ly < -39.0) { *x_out = 1.0; return true; }
            if (ly < log(b / (a + b)) - 2.0) x0 = -expm1(ly);
        }
    }
    /* Work in the smaller variable: u = x (I_x(a, b) = p) or u = 1 - x
     * (I_u(b, a) = q); flip the problem so the iterate is always x. */
    bool flip = x0 > 0.5;
    double A = a, Bp = b, P = p, Qt = q;
    if (flip) { A = b; Bp = a; P = q; Qt = p; x0 = 1.0 - x0; }
    bool lower = P <= Qt;                 /* solve on the smaller target */
    double Bc = (a < 10.0 && b < 10.0) ? tgamma(a) / tgamma(a + b) * tgamma(b) : 0.0;
    double t = lower ? P : Qt;
    double xc = x0, lo = 0.0, hi = 1.0;
    bool done = false;
    for (int it = 0; it < 120; it++) {
        sdd X = sdd_from(xc), Y = sdd_two_sum(1.0, -xc);
        double I, J, D;
        if (!ib_eval(X, Y, A, Bp, &I, &J, &D, Bc)) return false;
        double F = lower ? I : J;
        if (F == t) { done = true; break; }
        if ((F > t) == lower) hi = xc; else lo = xc;    /* I increases with x */
        double xn;
        bool ok = F > 0.0 && D > 0.0 && isfinite(D);
        bool halley = false;
        double step = 0.0;
        if (ok) {
            double rel = (F - t) / t;
            double r = fabs(rel) < 0.5 ? log1p(rel) : log(F / t);
            double rp = lower ? D / F : -D / F;
            double uN = r / rp;
            if (fabs(r) <= 2.0 * IB_EPS) {
                xn = xc - uN;
                if (xn > 0.0 && xn < 1.0) xc = xn;
                done = true;
                break;
            }
            /* r''/r' = (a-1)/x - (b-1)/(1-x) -+ D/F */
            double y = Y.hi + Y.lo;
            double h = (A - 1.0) / xc - (Bp - 1.0) / y + (lower ? -D / F : D / F);
            double den = 1.0 - 0.5 * uN * h;
            halley = den > 0.5 && den < 2.0;
            step = halley ? uN / den : uN;
            xn = xc - step;
            ok = isfinite(xn) && xn > lo && xn < hi;
            if (!ok && isfinite(xn) && fabs(step) <= 1e-9 * xc) { done = true; break; }
            if (ok && (fabs(step) <= 2.0 * IB_EPS * xn || (halley && fabs(step) <= 1e-7 * xn))) {
                xc = xn; done = true; break;
            }
        }
        if (!ok) {
            /* Newton in ln x first (exact for a power-law tail, where the step
             * in x overshoots below 0), then bisection, geometric from 0 */
            double xl = (F > 0.0 && D > 0.0) ? xc * exp(-(lower ? 1.0 : -1.0) *
                                                         (F / (D * xc)) * log(F / t)) : NAN;
            if (isfinite(xl) && xl > lo && xl < hi && xl != xc) xn = xl;
            else if (lo == 0.0) xn = fmin(xc, hi) * 0.0625;
            else xn = (hi < 4.0 * lo) ? 0.5 * (lo + hi) : sqrt(lo * hi);
        }
        if (xn == xc) { done = true; break; }
        xc = xn;
    }
    if (!done || !(xc > 0.0) || !(xc < 1.0) || xc < DBL_MIN) return false;
    *x_out = flip ? 1.0 - xc : xc;
    return true;
}

bool sf_ibeta_inv4(double z0, double s, double a, double b, double* z) {
    if (!ib_args_ok(a, b) || !(z0 >= 0.0) || !(z0 <= 1.0) || !isfinite(s)) return false;
    if (s == 0.0) { *z = z0; return true; }
    double I0, J0;
    if (!ib_eval(sdd_from(z0), sdd_two_sum(1.0, -z0), a, b, &I0, &J0, NULL, 0.0)) return false;
    double pt = I0 + s, qt = J0 - s;      /* I(z) = I(z0) + s */
    if (!(pt >= 0.0) || !(qt >= 0.0)) return false;
    return sf_ibeta_inv(a, b, pt, qt, z);
}

/* ---- complex arguments ------------------------------------------------------- */

static void ibc_mul(double a, double b, double c, double d, double* r, double* i) {
    *r = a * c - b * d; *i = a * d + b * c;
}
static bool ibc_div(double a, double b, double c, double d, double* r, double* i) {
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

/* I_z(a, b) for complex z, a, b with |z| <= 0.8: the reference's continuation
 * z^a/(a B(a, b)) 2F1(a, 1 - b; a + 1; z) (principal z^a), summed as
 *     z^a/B(a, b) sum_n c_n z^n/(a + n),  c_n = (1 - b)_n/n!,
 * in (re, im) arithmetic with the shared complex machine Beta.  False -- the
 * caller takes arb at 53 bits -- for |z| > 0.8, a non-positive integer a, or
 * terms that rise far above the sum (cancellation). */
bool sf_ibeta_complex(double zr, double zi, double ar, double ai, double br, double bi,
                      double* rr, double* ri) {
    if (!isfinite(zr) || !isfinite(zi) || !isfinite(ar) || !isfinite(ai) ||
        !isfinite(br) || !isfinite(bi)) return false;
    double az = hypot(zr, zi);
    if (!(az > 0.0) || az > 0.8) return false;
    if (ai == 0.0 && ar <= 0.0 && ar == floor(ar)) return false;
    /* only where every rounding stays a few ulps: moderate parameters (the
     * complex Beta and the series terms) and |a Log z| <= 4 (z^a = exp of it);
     * the rest is arb's */
    if (hypot(ar, ai) > 12.0 || hypot(br, bi) > 12.0 ||
        hypot(ar, ai) * hypot(log(az), atan2(zi, zr)) > 4.0) return false;
    double Br, Bi;
    if (!sfg_beta_c(ar, ai, br, bi, &Br, &Bi) || !(hypot(Br, Bi) > 0.0)) return false;
    double cr = 1.0, ci = 0.0;                   /* c_n z^n */
    double sr, si;
    if (!ibc_div(1.0, 0.0, ar, ai, &sr, &si)) return false;   /* n = 0: 1/a */
    double big = hypot(sr, si);
    int small = 0;
    for (int n = 1; n < 400; n++) {
        /* c_n z^n = c_(n-1) z^(n-1) (n - b) z / n */
        double fr = (n - br) / n, fi = -bi / n, tr, ti;
        ibc_mul(cr, ci, fr, fi, &tr, &ti);
        ibc_mul(tr, ti, zr, zi, &cr, &ci);
        double ur, ui;
        if (!ibc_div(cr, ci, ar + n, ai, &ur, &ui)) return false;
        sr += ur; si += ui;
        double m = hypot(ur, ui), sm = hypot(sr, si);
        if (m > big) big = m;
        if (m <= 0.25 * IB_EPS * sm) { if (++small == 2) break; }
        else small = 0;
        if (n == 399) return false;
    }
    double sm = hypot(sr, si);
    if (!(sm > 0.0) || big > 2.0 * sm) return false;
    /* z^a = exp(a Log z) */
    double lr = log(az), li = atan2(zi, zr), er, ei;
    ibc_mul(ar, ai, lr, li, &er, &ei);
    double e = exp(er);
    if (!isfinite(e) || e == 0.0) return false;
    double pr = e * cos(ei), pi_ = e * sin(ei), qr, qi;
    if (!ibc_div(pr, pi_, Br, Bi, &qr, &qi)) return false;
    ibc_mul(qr, qi, sr, si, rr, ri);
    return isfinite(*rr) && isfinite(*ri);
}
