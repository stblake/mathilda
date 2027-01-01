/* Mathilda -- machine-precision Mathieu functions (MathieuC / MathieuCPrime,
 * MathieuS / MathieuSPrime).
 *
 * See sf_machine_mathieu.h for the definition and normalization. This file holds
 * the double-precision algorithm shared by the scalar builtin, the packed /
 * NDArray buffer loop, the Compile[] VM, and (as a starting point) the
 * arbitrary-precision kernel in mathieu_arb.c.
 *
 * ALGORITHM -- one "plan" per (a, q), then a cheap sum per z.
 *
 *  1. Characteristic exponent, first estimate: Hill's determinant,
 *         sin^2(pi nu / 2) = Delta(0) sin^2(pi sqrt(a) / 2),
 *     rewritten without the poles Delta(0) has at a = (2k)^2: with the rows of the
 *     Hill matrix rescaled by (4k^2 - a)/(4k^2), the k = 0 row by a,
 *         sin^2(pi nu/2) = (pi^2/4) det(T) R^2,
 *         det(T) = D_1 (a D_1 + q^2/2 D_2)        (T symmetric about k = 0),
 *         D_k = (1 - a/4k^2) D_{k+1} - q^2/(16 k^2 (k+1)^2) D_{k+2},
 *     and R = [sin(pi x)/(pi x)] / prod_{k<=K} (1 - x^2/k^2), x = sqrt(a)/2,
 *     evaluated with the near-zero factor divided out analytically (sinc of the
 *     offset from the nearest integer), so a = (2k)^2 is a regular point. The
 *     truncated determinant converges only polynomially (the tail is
 *     exp(-sum q^2/(16k^4)) to first order), so the first two orders of the tail
 *     are added in closed form (trigamma asymptotics) and K is chosen from the
 *     size of the next one. When the determinant's own rounding is large (it
 *     is a difference of terms ~e^{2 sqrt q}), cos(pi nu) comes from the
 *     monodromy of the equation instead (mth_monodromy_cos).
 *  2. nu = +-acos(cos(pi nu))/pi + 2m, the representative nearest sqrt(a) (so
 *     q -> 0 gives nu -> sqrt(a) and c_0 -> 1). Every such choice describes the
 *     same function; the choice only fixes which coefficient is c_0.
 *  3. |nu - n| < 2e-6 for an integer n: a is (to machine precision) a
 *     characteristic value -> nu = n exactly, DLMF normalization.
 *  4. Otherwise nu is refined by Newton on the consistency function
 *         g(nu) = (a - (nu+2m)^2) - q (c_{m+1}/c_m + c_{m-1}/c_m),
 *     the two ratios from continued fractions run in from +-infinity. Those
 *     converge super-exponentially (ratio ~ q/(4k^2)), so g carries no truncation
 *     error; every root of g is an equivalent exponent (+-nu + 2j), so Newton
 *     landing on any of them is harmless. m is the dominant coefficient index,
 *     found by two steps of inverse iteration on the truncated tridiagonal
 *     Floquet matrix (stable for any q, unlike a one-sided recurrence).
 *  5. Coefficients: the same two continued fractions, glued at m; normalized by
 *     sum c_k^2 = 1, sign Re(c_0) > 0. A plan whose nu Newton could not pin, or
 *     whose sum c_k^2 cancels by more than 1e-4 (an instability band at a large
 *     q), is COARSE: it guides the ball kernel but the machine path declines.
 *  6. Evaluation at z: with w = e^{2iz}, theta = nu + 2 lo,
 *         ce(z)  = ( e^{i theta z} P(w) + e^{-i theta z} P(1/w) ) / 2,
 *         ce'(z) = (i/2) ( e^{i theta z} Pw(w) - e^{-i theta z} Pw(1/w) ),
 *     P(w) = sum_j c_{lo+j} w^j (Horner), Pw with weights (nu+2k) c_k. For a real
 *     plan (real nu and c) and real z the two halves are conjugate, so one Horner
 *     pass gives ce = Re(e^{i theta z} P(w)) -- the hot path.
 *
 * Plans are cached (two slots, keyed by the bit patterns of a and q), so a buffer
 * of z at fixed (a, q) builds the plan once. The cache is thread-local under
 * MATHILDA_THREADS (same guard as the Compile VM) and its storage is reused,
 * never freed (still-reachable, bounded by two plans).
 */
#include "sf_machine_mathieu.h"
#include "mathieu_char.h"   /* sf_mathieu_char_match */
#include "mathieu_exponent.h"   /* sf_mathieu_monodromy_cos */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#if defined(MATHILDA_THREADS) && (defined(__GNUC__) || defined(__clang__))
#define MATHIEU_TLS __thread
#else
#define MATHIEU_TLS
#endif

/* ------------------------------------------------------------------ */
/* Minimal complex double arithmetic (C99, no <complex.h>)             */
/* ------------------------------------------------------------------ */

typedef struct { double re, im; } mcx;

static inline mcx mc(double re, double im) { mcx z; z.re = re; z.im = im; return z; }
static inline mcx mc_add(mcx a, mcx b) { return mc(a.re + b.re, a.im + b.im); }
static inline mcx mc_sub(mcx a, mcx b) { return mc(a.re - b.re, a.im - b.im); }
static inline mcx mc_mul(mcx a, mcx b) {
    return mc(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
static inline mcx mc_scale(mcx a, double s) { return mc(a.re * s, a.im * s); }
static inline double mc_abs(mcx a) { return hypot(a.re, a.im); }
/* Smith's division: no spurious overflow for well-scaled operands. */
static inline mcx mc_div(mcx a, mcx b) {
    if (fabs(b.re) >= fabs(b.im)) {
        double r = b.im / b.re, d = b.re + b.im * r;
        return mc((a.re + a.im * r) / d, (a.im - a.re * r) / d);
    } else {
        double r = b.re / b.im, d = b.re * r + b.im;
        return mc((a.re * r + a.im) / d, (a.im * r - a.re) / d);
    }
}
/* Principal square root. */
static mcx mc_sqrt(mcx a) {
    if (a.im == 0.0) {
        if (a.re >= 0.0) return mc(sqrt(a.re), 0.0);
        return mc(0.0, sqrt(-a.re));
    }
    double m = mc_abs(a);
    double t = sqrt(0.5 * (m + fabs(a.re)));
    if (a.re >= 0.0) return mc(t, a.im / (2.0 * t));
    return mc(fabs(a.im) / (2.0 * t), a.im >= 0.0 ? t : -t);
}
static mcx mc_exp(mcx a) {
    double e = exp(a.re);
    return a.im == 0.0 ? mc(e, 0.0) : mc(e * cos(a.im), e * sin(a.im));
}
static mcx mc_log(mcx a) { return mc(log(mc_abs(a)), atan2(a.im, a.re)); }
/* sin(pi x)/(pi x), entire; a short series near 0. */
static mcx mc_sinc_pi(mcx x) {
    if (mc_abs(x) < 1e-4) {
        mcx y = mc_scale(mc_mul(x, x), M_PI * M_PI);            /* (pi x)^2 */
        mcx s = mc_add(mc(1.0, 0.0), mc_scale(y, -1.0 / 6.0));
        return mc_add(s, mc_scale(mc_mul(y, y), 1.0 / 120.0));
    }
    mcx px = mc_scale(x, M_PI);
    /* sin(u) = sin(ur) cosh(ui) + i cos(ur) sinh(ui) */
    mcx s = mc(sin(px.re) * cosh(px.im), cos(px.re) * sinh(px.im));
    return mc_div(s, px);
}
/* acos without the cancellation of the textbook formula for Re z > 0:
 * acos(z) = pi - acos(-z), and for Re z <= 0, acos(z) = -i log(z + i sqrt(1-z^2)). */
static mcx mc_acos(mcx z) {
    if (z.im == 0.0 && fabs(z.re) <= 1.0) return mc(acos(z.re), 0.0);
    int flip = z.re > 0.0;
    if (flip) z = mc(-z.re, -z.im);
    mcx s;
    double rz = mc_abs(z);
    if (rz > 1e100) {
        /* z^2 would overflow (cos(pi nu) ~ e^{pi |Im nu|} at a large q):
         * sqrt(1 - z^2) = |z| sqrt(1/|z|^2 - u^2), u = z / |z| */
        mcx u = mc_scale(z, 1.0 / rz);
        s = mc_scale(mc_sqrt(mc_sub(mc(1.0 / (rz * rz), 0.0), mc_mul(u, u))), rz);
    } else {
        s = mc_sqrt(mc_sub(mc(1.0, 0.0), mc_mul(z, z)));
    }
    mcx w = mc_add(z, mc(-s.im, s.re));                          /* z + i s */
    mcx l = mc_log(w);
    mcx r = mc(l.im, -l.re);                                     /* -i log w */
    if (flip) r = mc(M_PI - r.re, -r.im);
    return r;
}
static inline int mc_finite(mcx a) { return isfinite(a.re) && isfinite(a.im); }
/* |re| + |im|: the pivoting / argmax magnitude of the inverse iteration
 * (LAPACK's cabs1). Equal to |a| for real data; no hypot in the O(n) loops. */
static inline double mc_abs1(mcx a) { return fabs(a.re) + fabs(a.im); }

/* ------------------------------------------------------------------ */
/* Double-double arithmetic (Dekker / Knuth; no fma, so -ffp-contract=off  */
/* and every target give the same bits)                                  */
/* ------------------------------------------------------------------ */

typedef struct { double hi, lo; } mdd;

static inline mdd dd_two_sum(double a, double b) {
    mdd r; double s = a + b, bb = s - a;
    r.hi = s; r.lo = (a - (s - bb)) + (b - bb);
    return r;
}
static inline mdd dd_quick(double a, double b) {         /* |a| >= |b| */
    mdd r; double s = a + b;
    r.hi = s; r.lo = b - (s - a);
    return r;
}
/* Exact product a*b = hi + lo (Dekker's split; valid well inside the range). */
static inline mdd dd_two_prod(double a, double b) {
    const double sp = 134217729.0;                        /* 2^27 + 1 */
    double p = a * b;
    double ta = sp * a, ah = ta - (ta - a), al = a - ah;
    double tb = sp * b, bh = tb - (tb - b), bl = b - bh;
    mdd r; r.hi = p; r.lo = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    return r;
}
static inline mdd dd_add(mdd a, mdd b) {
    mdd s = dd_two_sum(a.hi, b.hi);
    return dd_quick(s.hi, s.lo + a.lo + b.lo);
}
static inline mdd dd_sub(mdd a, mdd b) { b.hi = -b.hi; b.lo = -b.lo; return dd_add(a, b); }
static inline mdd dd_mul(mdd a, mdd b) {
    mdd p = dd_two_prod(a.hi, b.hi);
    return dd_quick(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}
static inline mdd dd_div(mdd a, mdd b) {
    double q1 = a.hi / b.hi;
    mdd r = dd_sub(a, dd_mul(b, (mdd){ q1, 0.0 }));
    double q2 = r.hi / b.hi;
    return dd_quick(q1, q2);
}
static inline mdd dd_d(double x) { mdd r; r.hi = x; r.lo = 0.0; return r; }

/* Complex double-double: the exponent correction for a complex nu. */
typedef struct { mdd re, im; } mcdd;
static inline mcdd cdd(mdd re, mdd im) { mcdd r; r.re = re; r.im = im; return r; }
static inline mcdd cdd_d(mcx a) { return cdd(dd_d(a.re), dd_d(a.im)); }
static inline mcdd cdd_add(mcdd a, mcdd b) { return cdd(dd_add(a.re, b.re), dd_add(a.im, b.im)); }
static inline mcdd cdd_sub(mcdd a, mcdd b) { return cdd(dd_sub(a.re, b.re), dd_sub(a.im, b.im)); }
static inline mcdd cdd_mul(mcdd a, mcdd b) {
    return cdd(dd_sub(dd_mul(a.re, b.re), dd_mul(a.im, b.im)),
               dd_add(dd_mul(a.re, b.im), dd_mul(a.im, b.re)));
}
static inline mcdd cdd_div(mcdd a, mcdd b) {
    mdd den = dd_add(dd_mul(b.re, b.re), dd_mul(b.im, b.im));
    mcdd nb = cdd(b.re, dd_sub(dd_d(0.0), b.im));
    mcdd t = cdd_mul(a, nb);
    return cdd(dd_div(t.re, den), dd_div(t.im, den));
}

/* ------------------------------------------------------------------ */
/* Step 1: Hill's determinant -> cos(pi nu)                            */
/* ------------------------------------------------------------------ */

/* Trigamma psi_1(x) for x >= ~30 (asymptotic; the truncation K keeps x large). */
static double mth_psi1_large(double x) {
    double x2 = x * x, ix = 1.0 / x, ix2 = 1.0 / x2;
    (void)x2;
    return ix + 0.5 * ix2 + ix * ix2 * (1.0 / 6.0 - ix2 * (1.0 / 30.0 - ix2 / 42.0));
}

/* *relerr: an a-posteriori estimate of the relative rounding error of the
 * determinant, 2^-52 times the largest |D_k| over |D_1| (the recurrence is a
 * difference of terms that grow like (q^2/16)^k/(k!)^4 before they settle). */
static bool mth_hill_cos(mcx a, mcx q, mcx* C_out, double* relerr) {
    double aa = mc_abs(a), aq = mc_abs(q);
    mcx x = mc_scale(mc_sqrt(a), 0.5);                           /* sqrt(a)/2 */
    if (x.re < 0.0) x = mc(-x.re, -x.im);                        /* the product is even */
    /* K: the first omitted tail order is ~ max(|a|^2 |q|^2, |q|^4) / K^7. */
    double big = fmax(aa * aa * aq * aq, aq * aq * aq * aq);
    double K0 = pow(big * 1e17, 1.0 / 7.0);
    double Kd = 40.0 + 2.0 * mc_abs(x) + 2.0 * sqrt(aq) + (isfinite(K0) ? K0 : 1e9);
    if (Kd > 40000.0) return false;
    int K = (int)Kd;

    mcx q2 = mc_mul(q, q);
    mcx Dn2 = mc(1.0, 0.0), Dn1 = mc(1.0, 0.0);                 /* D_{K+2}, D_{K+1} */
    int sc = 0;                                                  /* D scaled by 1e-150^sc */
    double lmax = 0.0;                    /* log max |D_k| (unscaled) */
    for (int k = K; k >= 1; k--) {
        double kk = (double)k * (double)k;
        mcx t = mc_sub(mc(1.0, 0.0), mc_scale(a, 1.0 / (4.0 * kk)));
        mcx e = mc_scale(q2, 1.0 / (16.0 * kk * ((double)k + 1.0) * ((double)k + 1.0)));
        mcx Dk = mc_sub(mc_mul(t, Dn1), mc_mul(e, Dn2));
        Dn2 = Dn1; Dn1 = Dk;
        {
            double l = log(mc_abs(Dk) + 1e-300) + 150.0 * (double)sc * log(10.0);
            if (l > lmax) lmax = l;
        }
        /* Large |q|: the D_k grow like (q^2/16)^k/(k!)^4 before they settle;
         * rescale both (the recurrence is linear) and remember the exponent. */
        if (mc_abs(Dn1) > 1e150) {
            Dn1 = mc_scale(Dn1, 1e-150); Dn2 = mc_scale(Dn2, 1e-150); sc++;
        }
    }
    mcx D1 = Dn1, D2 = Dn2;
    {
        double l1 = log(mc_abs(D1) + 1e-300) + 150.0 * (double)sc * log(10.0);
        *relerr = exp(fmin(lmax - l1, 700.0)) * 2.2e-16;
    }
    mcx detT = mc_mul(D1, mc_add(mc_mul(a, D1), mc_scale(mc_mul(q2, D2), 0.5)));

    /* R = [sin(pi x)/(pi x)] / prod_{k=1..K} (1 - x^2/k^2), stable at x ~ j. */
    long j = lround(x.re);
    mcx x2 = mc_mul(x, x);
    mcx prod = mc(1.0, 0.0);
    for (int k = 1; k <= K; k++) {
        if ((long)k == j) continue;
        prod = mc_mul(prod, mc_sub(mc(1.0, 0.0), mc_scale(x2, 1.0 / ((double)k * (double)k))));
    }
    mcx R;
    if (j >= 1 && j <= K) {
        /* sin(pi x)/(1 - x^2/j^2) = (-1)^(j+1) pi sinc_pi(d) j^2/(x + j), d = x - j */
        mcx d = mc_sub(x, mc((double)j, 0.0));
        mcx f = mc_scale(mc_div(mc_sinc_pi(d), mc_add(x, mc((double)j, 0.0))),
                         M_PI * (double)j * (double)j * ((j & 1) ? 1.0 : -1.0));
        R = mc_div(f, mc_mul(mc_scale(x, M_PI), prod));
    } else {
        R = mc_div(mc_sinc_pi(x), prod);
    }

    /* Tail of the scaled determinant beyond K, both sides (hence the factor 2):
     *   log = -sum e_k - (a/4) sum e_k (1/k^2 + 1/(k+1)^2) - ...,
     *   sum_{k>K} 1/(k^2 (k+1)^2) = psi1(K+1) + psi1(K+2) - 2/(K+1),
     *   sum_{k>K} (1/(k^4 (k+1)^2) + 1/(k^2 (k+1)^4)) ~ 2/(5 (K+1)^5). */
    double Kp = (double)K + 1.0;
    double S1 = mth_psi1_large(Kp) + mth_psi1_large(Kp + 1.0) - 2.0 / Kp;
    double S2 = 2.0 / (5.0 * pow(Kp + 0.5, 5.0));
    mcx lt = mc_add(mc_scale(q2, -S1 / 16.0), mc_scale(mc_mul(a, q2), -S2 / 64.0));
    mcx tail = mc_exp(mc_scale(lt, 2.0));

    mcx s;
    if (sc == 0) {
        s = mc_scale(mc_mul(mc_mul(detT, mc_mul(R, R)), tail), M_PI * M_PI / 4.0);
    } else {
        /* det(T) carries 10^(300 sc): combine in log form (D_1^2 scaling). */
        mcx l = mc_add(mc_log(detT), mc_scale(mc_log(R), 2.0));
        l = mc_add(l, mc_scale(lt, 2.0));
        l.re += 300.0 * (double)sc * log(10.0) + log(M_PI * M_PI / 4.0);
        s = mc_exp(l);
    }
    mcx C = mc_sub(mc(1.0, 0.0), mc_scale(s, 2.0));
    if (!mc_finite(C)) return false;
    *C_out = C;
    return true;
}

/* cos(pi nu) from the monodromy of the equation itself: with y1, y2 the
 * solutions of y'' = (2 q cos 2z - a) y with (y, y')(0) = (1, 0) and (0, 1),
 * and the potential even and pi-periodic,
 *     cos(pi nu) = y1(pi) = 2 y1(pi/2) y2'(pi/2) - 1 = 1 + 2 y1'(pi/2) y2(pi/2)
 * (the Wronskian is 1). Classical RK4 on [0, pi/2] at h sqrt(|a| + 2|q|) <=
 * 1/200: relative error ~1e-10, which only has to start Newton.
 *
 * Why it exists: Hill's determinant is a difference of terms ~ e^{2 sqrt q}
 * and loses that much accuracy; at a = 1 it put Im nu at 24.68 for q = 2000
 * (true 24.307), 23.19 for q = 6000 (true 41.91), and could not run at all
 * beyond q ~ 8000 (audit MathieuCPrime#2). Across an instability band the
 * monodromy is a product of GROWING solutions, ~e^{pi |Im nu|}, with no
 * cancellation. The solutions are joint-rescaled by 2^-600 and the count
 * kept, so the value overflows only where cos(pi nu) itself does. */
static bool mth_monodromy_cos(mcx a, mcx q, mcx* C_out) {
    double w = sqrt(mc_abs(a) + 2.0 * mc_abs(q)) + 1.0;
    double L = M_PI / 2.0;
    double Nd = ceil(L * w * 200.0);
    if (!(Nd <= 4.0e6)) return false;
    int N = (int)Nd;
    double h = L / (double)N;
    /* y1, y1', y2, y2' */
    mcx y[4] = { { 1.0, 0.0 }, { 0.0, 0.0 }, { 0.0, 0.0 }, { 1.0, 0.0 } };
    int sc = 0;
    const double big = 0x1p600, ibig = 0x1p-600;
    for (int i = 0; i < N; i++) {
        double z = h * (double)i;
        /* f = 2 q cos 2z - a at z, z + h/2, z + h */
        mcx f0 = mc_sub(mc_scale(q, 2.0 * cos(2.0 * z)), a);
        mcx f1 = mc_sub(mc_scale(q, 2.0 * cos(2.0 * z + h)), a);
        mcx f2 = mc_sub(mc_scale(q, 2.0 * cos(2.0 * z + 2.0 * h)), a);
        for (int s = 0; s < 4; s += 2) {
            mcx u = y[s], v = y[s + 1];
            mcx k1u = v, k1v = mc_mul(f0, u);
            mcx u2 = mc_add(u, mc_scale(k1u, h / 2)), v2 = mc_add(v, mc_scale(k1v, h / 2));
            mcx k2u = v2, k2v = mc_mul(f1, u2);
            mcx u3 = mc_add(u, mc_scale(k2u, h / 2)), v3 = mc_add(v, mc_scale(k2v, h / 2));
            mcx k3u = v3, k3v = mc_mul(f1, u3);
            mcx u4 = mc_add(u, mc_scale(k3u, h)), v4 = mc_add(v, mc_scale(k3v, h));
            mcx k4u = v4, k4v = mc_mul(f2, u4);
            y[s] = mc_add(u, mc_scale(mc_add(mc_add(k1u, k4u),
                                             mc_scale(mc_add(k2u, k3u), 2.0)), h / 6));
            y[s + 1] = mc_add(v, mc_scale(mc_add(mc_add(k1v, k4v),
                                                 mc_scale(mc_add(k2v, k3v), 2.0)), h / 6));
        }
        double m = 0.0;
        for (int j = 0; j < 4; j++) m = fmax(m, mc_abs(y[j]));
        if (!(m < big)) {
            if (!isfinite(m)) return false;
            for (int j = 0; j < 4; j++) y[j] = mc_scale(y[j], ibig);
            sc++;
        }
    }
    /* the two forms are equal; the one with the smaller product adds the 1
     * to the smaller quantity */
    mcx p1 = mc_mul(y[0], y[3]), p2 = mc_mul(y[1], y[2]);
    mcx C;
    if (sc == 0) {
        C = mc_abs(p1) <= mc_abs(p2) ? mc_sub(mc_scale(p1, 2.0), mc(1.0, 0.0))
                                     : mc_add(mc_scale(p2, 2.0), mc(1.0, 0.0));
    } else {
        /* |C| ~ 2^(1200 sc): the 1 is below the rounding; scale back in logs */
        mcx l = mc_log(mc_scale(p1, 2.0));
        l.re += 1200.0 * (double)sc * log(2.0);
        C = mc_exp(l);
    }
    if (!mc_finite(C)) return false;
    *C_out = C;
    return true;
}

/* ------------------------------------------------------------------ */
/* The plan                                                            */
/* ------------------------------------------------------------------ */

#define MATHIEU_MAXN 4096        /* coefficient count the machine plan accepts */

typedef struct {
    int valid;                   /* slot holds a plan for (key) */
    int ok;                      /* the plan was built (else: decline) */
    uint64_t key[4];             /* bit patterns of ar, ai, qr, qi */
    int q0;                      /* q == 0: closed form */
    mcx a, q, nu;
    mcx sa;                      /* sqrt(a) for the q == 0 form */
    mcx nu_lo;                   /* the exponent is nu + nu_lo to ~2^-100 (one
                                  * double-double Newton step, refine_nu_lo); it
                                  * enters only the phase nu z, whose rounding
                                  * otherwise grows like z ulp(nu) */
    int integer;                 /* nu snapped to an integer */
    int m;                       /* dominant coefficient index */
    int lo, n;                   /* coefficients c_{lo .. lo+n-1} (to ~1e-300) */
    int core_off, core_n;        /* the core window c_{lo+core_off ..}, n = core_n:
                                  * the same centre, cut where the ratio product
                                  * is 1e-40. The exponent search (inverse
                                  * iteration, Newton, the double-double step)
                                  * runs on it: the continued fractions started
                                  * there are exact to ~1e-80, and it is 3-4x
                                  * shorter than the full window, whose 1e-300
                                  * tail only a complex z needs */
    int rlo, rhi;                /* the |c_k| >= 1e-20 max|c| window (real z) */
    int real;                    /* nu and every c_k real (real hot path) */
    int realpq;                  /* a and q real */
    int imag_kind;               /* realpq, but the normalized ce is imaginary */
    int imag_kind_s;             /* realpq, but the normalized se is imaginary */
    int parity;                  /* integer nu: +1 c_k = c_{-n-k} (a = a_n: ce
                                  * periodic, se = 0), -1 antisymmetric (a = b_n:
                                  * se periodic, ce = 0); 0 for generic nu */
    int force_parity;            /* real (a, q) matched to a_r / b_r by the
                                  * Sturm count: +1 / -1 imposed on glue_integer;
                                  * 0 = glue_integer decides */
    int rindex;                  /* that r (>= 0), or -1 when unknown: it fixes
                                  * the DLMF sign (sf_machine_mathieu_sign_weight) */
    mcx y0, y1;                  /* ce(0) = sum c_k, se'(0) = sum (nu+2k) c_k: the
                                  * Taylor seeds for the small-|z| arm */
    int coarse;                  /* nu is only as good as the double-precision
                                  * consistency function allows (Newton stalled
                                  * on its noise floor far from 1e-16): the
                                  * plan still guides the ball kernel
                                  * (sf_machine_mathieu_plan_info), but the
                                  * machine evaluation declines */
    double loss_bits;            /* bits the normalization sum c_k^2 cancels
                                  * (sf_machine_mathieu_plan_loss) */
    int cap;                     /* allocated length of the arrays */
    mcx* c;                      /* normalized coefficients */
    mcx* w;                      /* (nu + 2k) c_k, for the derivative */
    mcx* scratch;                /* work space (ratios / LU) */
    mcx* scratch2;
    mcx* scratch3;
    mcx* scratch4;
    double* lc;                  /* log|c_k| (-HUGE_VAL for an exact zero); filled
                                  * on the first complex-z evaluation (lc_ready):
                                  * the real hot path never reads it */
    int lc_ready;
    /* eval_hankel's per-plan state: hk_state 0 unset, 1 usable, -1 not;
     * the connection height y1, h = sqrt q, max |c_k|, and a small cache of
     * connections (alpha, beta) keyed by (odd, sign Im z, cell of Re z): a
     * grid column and row at fixed (a, q) pays the one integration per cell */
    int hk_state;
    double hk_y1, hk_cmax;
    mcx hk_h;
    struct { int valid, ok, odd, j; double sg; mcx al, be; } hk_conn[8];
    int hk_next;
} MathieuPlan;

static MATHIEU_TLS MathieuPlan g_plans[2];
static MATHIEU_TLS int g_plan_next;

static int plan_reserve(MathieuPlan* p, int n) {
    if (p->cap >= n) return 1;
    int cap = n < 64 ? 64 : n;
    mcx* arr[6] = { p->c, p->w, p->scratch, p->scratch2, p->scratch3, p->scratch4 };
    for (int i = 0; i < 6; i++) {
        mcx* r = (mcx*)realloc(arr[i], sizeof(mcx) * (size_t)cap);
        if (!r) return 0;
        arr[i] = r;
    }
    p->c = arr[0]; p->w = arr[1]; p->scratch = arr[2];
    p->scratch2 = arr[3]; p->scratch3 = arr[4]; p->scratch4 = arr[5];
    double* l = (double*)realloc(p->lc, sizeof(double) * (size_t)cap);
    if (!l) return 0;
    p->lc = l;
    p->cap = cap;
    return 1;
}

static inline mcx diag_d(mcx a, mcx nu, int k) {      /* a - (nu + 2k)^2 */
    mcx t = mc_add(nu, mc(2.0 * (double)k, 0.0));
    return mc_sub(a, mc_mul(t, t));
}

/* Two steps of inverse iteration on the truncated Floquet matrix
 *   T = tridiag(-q, a - (nu+2k)^2, -q),   k = lo .. lo+n-1,
 * by Gaussian elimination with partial pivoting (banded, fill <= 2). Returns the
 * index of the largest |x_k|, or INT32_MIN on failure. */
static int dominant_index(MathieuPlan* p, mcx nu) {
    int n = p->n, lo = p->lo;
    mcx* x = p->scratch;     /* rhs / solution */
    mcx* d0 = p->scratch2;   /* row i: col i, i+1, i+2 after elimination */
    mcx* d1 = p->scratch3;
    mcx* d2 = p->scratch4;
    mcx mq = mc(-p->q.re, -p->q.im);
    double scale = mc_abs1(p->a) + 2.0 * mc_abs1(p->q) + 1.0;
    for (int i = 0; i < n; i++) x[i] = mc(1.0, 0.0);
    int best = 0;
    for (int it = 0; it < 2; it++) {
        /* (re)build the matrix: rows hold (diag, super, super2) */
        for (int i = 0; i < n; i++) {
            d0[i] = diag_d(p->a, nu, lo + i);
            d1[i] = (i + 1 < n) ? mq : mc(0.0, 0.0);
            d2[i] = mc(0.0, 0.0);
        }
        /* forward elimination; the sub-diagonal of row i+1 is -q (before swaps) */
        mcx sub = mq;
        for (int i = 0; i + 1 < n; i++) {
            /* row i: (d0[i], d1[i], d2[i]) at cols i, i+1, i+2
             * row i+1: (sub, d0[i+1], d1[i+1]) at cols i, i+1, i+2 */
            mcx r1a = sub, r1b = d0[i + 1], r1c = d1[i + 1];
            if (mc_abs1(r1a) > mc_abs1(d0[i])) {
                mcx ta = d0[i], tb = d1[i], tc = d2[i];
                d0[i] = r1a; d1[i] = r1b; d2[i] = r1c;
                r1a = ta; r1b = tb; r1c = tc;
                mcx tx = x[i]; x[i] = x[i + 1]; x[i + 1] = tx;
            }
            if (d0[i].re == 0.0 && d0[i].im == 0.0) d0[i] = mc(1e-300 * scale, 0.0);
            mcx f = mc_div(r1a, d0[i]);
            d0[i + 1] = mc_sub(r1b, mc_mul(f, d1[i]));
            d1[i + 1] = mc_sub(r1c, mc_mul(f, d2[i]));
            x[i + 1] = mc_sub(x[i + 1], mc_mul(f, x[i]));
            sub = mq;
        }
        if (d0[n - 1].re == 0.0 && d0[n - 1].im == 0.0) d0[n - 1] = mc(1e-300 * scale, 0.0);
        /* back substitution */
        for (int i = n - 1; i >= 0; i--) {
            mcx s = x[i];
            if (i + 1 < n) s = mc_sub(s, mc_mul(d1[i], x[i + 1]));
            if (i + 2 < n) s = mc_sub(s, mc_mul(d2[i], x[i + 2]));
            x[i] = mc_div(s, d0[i]);
        }
        double mx = 0.0; best = 0;
        for (int i = 0; i < n; i++) {
            double v = mc_abs1(x[i]);
            if (!(v == v)) return INT32_MIN;
            if (v > mx) { mx = v; best = i; }
        }
        if (!(mx > 0.0) || !isfinite(mx)) return INT32_MIN;
        mcx inv = mc_div(mc(1.0, 0.0), x[best]);
        for (int i = 0; i < n; i++) x[i] = mc_mul(x[i], inv);
    }
    return lo + best;
}

/* g(nu) and g'(nu) at the gluing index m (see the file comment). */
static bool consistency_g(const MathieuPlan* p, mcx nu, int m, mcx* g, mcx* dg) {
    int lo = p->lo, hi = p->lo + p->n - 1;
    mcx q = p->q;
    mcx rp = mc(0.0, 0.0), drp = mc(0.0, 0.0);
    for (int k = hi; k > m; k--) {
        mcx t = mc_add(nu, mc(2.0 * (double)k, 0.0));
        mcx d = diag_d(p->a, nu, k);
        mcx dd = mc_scale(t, -2.0);
        mcx den = mc_sub(d, mc_mul(q, rp));
        mcx dden = mc_sub(dd, mc_mul(q, drp));
        if (den.re == 0.0 && den.im == 0.0) return false;
        rp = mc_div(q, den);
        drp = mc_mul(mc_scale(rp, -1.0), mc_div(dden, den));     /* -q dden/den^2 */
    }
    mcx rm = mc(0.0, 0.0), drm = mc(0.0, 0.0);
    for (int k = lo; k < m; k++) {
        mcx t = mc_add(nu, mc(2.0 * (double)k, 0.0));
        mcx d = diag_d(p->a, nu, k);
        mcx dd = mc_scale(t, -2.0);
        mcx den = mc_sub(d, mc_mul(q, rm));
        mcx dden = mc_sub(dd, mc_mul(q, drm));
        if (den.re == 0.0 && den.im == 0.0) return false;
        rm = mc_div(q, den);
        drm = mc_mul(mc_scale(rm, -1.0), mc_div(dden, den));
    }
    mcx tm = mc_add(nu, mc(2.0 * (double)m, 0.0));
    *g = mc_sub(diag_d(p->a, nu, m), mc_mul(q, mc_add(rp, rm)));
    *dg = mc_sub(mc_scale(tm, -2.0), mc_mul(q, mc_add(drp, drm)));
    return mc_finite(*g) && mc_finite(*dg);
}

/* Coefficients by the two continued fractions glued at m; c_m = 1 (unnormalized). */
static bool glue_coefficients(MathieuPlan* p) {
    int lo = p->lo, n = p->n, hi = lo + n - 1, m = p->m;
    mcx q = p->q, nu = p->nu;
    mcx* c = p->c;
    mcx* r = p->scratch;                     /* r[k-lo]: ratio c_k / c_{k-+1} */
    mcx rr = mc(0.0, 0.0);
    for (int k = hi; k > m; k--) {           /* r_k = c_k / c_{k-1} */
        mcx den = mc_sub(diag_d(p->a, nu, k), mc_mul(q, rr));
        if (den.re == 0.0 && den.im == 0.0) return false;
        rr = mc_div(q, den);
        r[k - lo] = rr;
    }
    rr = mc(0.0, 0.0);
    for (int k = lo; k < m; k++) {           /* r_k = c_k / c_{k+1} */
        mcx den = mc_sub(diag_d(p->a, nu, k), mc_mul(q, rr));
        if (den.re == 0.0 && den.im == 0.0) return false;
        rr = mc_div(q, den);
        r[k - lo] = rr;
    }
    c[m - lo] = mc(1.0, 0.0);
    for (int k = m + 1; k <= hi; k++) c[k - lo] = mc_mul(c[k - 1 - lo], r[k - lo]);
    for (int k = m - 1; k >= lo; k--) c[k - lo] = mc_mul(c[k + 1 - lo], r[k - lo]);
    for (int i = 0; i < n; i++) if (!mc_finite(c[i])) return false;
    return true;
}

/* Integer nu = n (a is a characteristic value). The decaying coefficient
 * vector is then symmetric (c_k = c_{-n-k}: a = a_n, ce periodic) or
 * antisymmetric (a = b_n, se periodic) under the fold k -> -n-k about the centre
 * -n/2, and in the antisymmetric case with n even the centre coefficient is
 * exactly 0 -- a continued fraction of ratios run THROUGH the centre divides by
 * it. So only the upper half is computed: the ratios r_k = c_k / c_{k-1} from
 * +infinity down to the centre, and a forward recurrence from the centre (where
 * the parity fixes the start) up to the glue point g (the dominant index, folded
 * onto the upper half). The parity is the one whose two halves agree at g --
 * the classical a_n / b_n consistency test -- and the lower half is the mirror,
 * exactly +-c, so the wrong-parity sum (se at a_n, ce at b_n) is structurally
 * zero. Sets p->parity; c is unnormalized. */
static bool glue_integer(MathieuPlan* p) {
    int n = (int)p->nu.re, lo = p->lo, hi = p->lo + p->n - 1;
    mcx q = p->q, a = p->a, nu = p->nu;
    mcx* c = p->c;
    mcx* r = p->scratch;                 /* r[k - lo] = c_k / c_{k-1}, k > kc */
    mcx* f = p->scratch2;                /* forward values on [kc, gmax] */
    int even = ((n % 2) + 2) % 2 == 0;
    int kc = even ? -n / 2 : -(n - 1) / 2;   /* nu + 2 kc = 0 (even) or 1 (odd) */
    int g = p->m;
    if (-n - g > g) g = -n - g;
    if (g < kc) g = kc;
    if (kc < lo || g + 2 > hi || -n - lo > hi) return false;
    /* r_{kc+1} = c_{kc+1}/c_kc is infinite in the antisymmetric even case (its
     * denominator vanishes, exactly or nearly); it is only read by the
     * symmetric test with g == kc, which then cannot hold */
    int r_inf = 0;
    mcx rr = mc(0.0, 0.0);
    for (int k = hi; k > kc; k--) {
        mcx den = mc_sub(diag_d(a, nu, k), mc_mul(q, rr));
        if (den.re == 0.0 && den.im == 0.0) {
            if (k == kc + 1 && even) { r_inf = 1; break; }
            return false;
        }
        rr = mc_div(q, den);
        r[k - lo] = rr;
    }
    double best = INFINITY;
    int bt = 0, bg = g;
    for (int t = 1; t >= -1; t -= 2) {
        if (p->force_parity && t != p->force_parity) continue;
        int g0 = (even && t < 0 && g == kc) ? kc + 1 : g;   /* c_kc = 0 there */
        if (r_inf && g0 + 1 == kc + 1) continue;
        int gmax = g0 > kc + 1 ? g0 : kc + 1;
        /* the start: even & symmetric  d_kc c_kc = 2 q c_{kc+1};
         *            even & antisym    c_kc = 0, c_{kc+1} = 1;
         *            odd               c_{kc-1} = t c_kc */
        if (even && t < 0) { f[0] = mc(0.0, 0.0); f[1] = mc(1.0, 0.0); }
        else if (even) {
            f[0] = mc(1.0, 0.0);
            f[1] = mc_div(diag_d(a, nu, kc), mc_scale(q, 2.0));
        } else {
            f[0] = mc(1.0, 0.0);
            f[1] = mc_div(mc_sub(diag_d(a, nu, kc), mc_scale(q, (double)t)), q);
        }
        for (int k = kc + 1; k < gmax; k++) {             /* f_{k+1} */
            mcx v = mc_div(mc_sub(mc_mul(diag_d(a, nu, k), f[k - kc]),
                                  mc_mul(q, f[k - 1 - kc])), q);
            f[k + 1 - kc] = v;
            if (mc_abs(v) > 1e250)
                for (int j = 0; j <= k + 1 - kc; j++) f[j] = mc_scale(f[j], 1e-250);
        }
        /* consistency at g0: d c_g0 - q c_{g0-1} - q c_{g0+1} = 0, with
         * c_{g0+1} = r_{g0+1} c_g0 and c_{kc-1} the mirror t c_{-n-kc+1} */
        mcx fg = f[g0 - kc], fm;
        if (g0 - 1 >= kc) fm = f[g0 - 1 - kc];
        else fm = mc_scale(f[-n - (g0 - 1) - kc], (double)t);
        if (fg.re == 0.0 && fg.im == 0.0) continue;
        mcx res = mc_sub(mc_sub(diag_d(a, nu, g0), mc_mul(q, mc_div(fm, fg))),
                         mc_mul(q, r[g0 + 1 - lo]));
        double scale = mc_abs(diag_d(a, nu, g0)) + 2.0 * mc_abs(q) + 1.0;
        double rel = mc_abs(res) / scale;
        if (rel < best) { best = rel; bt = t; bg = g0; }
    }
    if (bt == 0 || !(best < 1e-6)) return false;
    /* rebuild the chosen forward half (the loop above may have overwritten f) */
    {
        int t = bt, g0 = bg;
        int gmax = g0 > kc + 1 ? g0 : kc + 1;
        if (even && t < 0) { f[0] = mc(0.0, 0.0); f[1] = mc(1.0, 0.0); }
        else if (even) {
            f[0] = mc(1.0, 0.0);
            f[1] = mc_div(diag_d(a, nu, kc), mc_scale(q, 2.0));
        } else {
            f[0] = mc(1.0, 0.0);
            f[1] = mc_div(mc_sub(diag_d(a, nu, kc), mc_scale(q, (double)t)), q);
        }
        for (int k = kc + 1; k < gmax; k++) {
            mcx v = mc_div(mc_sub(mc_mul(diag_d(a, nu, k), f[k - kc]),
                                  mc_mul(q, f[k - 1 - kc])), q);
            f[k + 1 - kc] = v;
            if (mc_abs(v) > 1e250)
                for (int j = 0; j <= k + 1 - kc; j++) f[j] = mc_scale(f[j], 1e-250);
        }
        for (int k = kc; k <= g0; k++) c[k - lo] = f[k - kc];
        for (int k = g0 + 1; k <= hi; k++) c[k - lo] = mc_mul(c[k - 1 - lo], r[k - lo]);
        for (int k = lo; k < kc; k++) {
            int kp = -n - k;                                   /* > k, <= hi */
            c[k - lo] = mc_scale(c[kp - lo], (double)t);
        }
        if (even && t < 0) c[kc - lo] = mc(0.0, 0.0);
        p->parity = t;
    }
    for (int i = 0; i < p->n; i++) if (!mc_finite(c[i])) return false;
    return true;
}

/* Between two representatives equidistant from sqrt(a): the larger Re, then
 * the smaller Im (see pick_nu). */
static int nu_tie_prefers(mcx v, mcx best) {
    return v.re > best.re + 1e-12 || (fabs(v.re - best.re) <= 1e-12 && v.im < best.im);
}

/* Choose the exponent representative nearest sqrt(a). */
static mcx pick_nu(mcx a, mcx C) {
    mcx nu0 = mc_scale(mc_acos(C), 1.0 / M_PI);
    mcx sa = mc_sqrt(a);
    mcx best = nu0; double bd = INFINITY;
    for (int sg = 1; sg >= -1; sg -= 2) {
        mcx v0 = mc_scale(nu0, (double)sg);
        double m0 = floor((sa.re - v0.re) / 2.0 + 0.5);
        for (int dm = -1; dm <= 1; dm++) {
            mcx v = mc_add(v0, mc(2.0 * (m0 + dm), 0.0));
            double d = mc_abs(mc_sub(v, sa));
            /* a tie (sqrt(a) on the imaginary axis: a < 0, nu real) takes
             * Re(nu) >= 0. MathieuC cannot tell nu from -nu, but MathieuS
             * changes sign with it: se -> sin(sqrt(a) z) as q -> 0 needs the
             * branch continuous from a > 0 (the DLMF se_n sign).
             * The conjugate tie (real a > 0 inside an instability band:
             * n + i mu and n - i mu) takes Im(nu) < 0, the principal branch
             * of acos(cos(pi nu)) for a real cos(pi nu) outside [-1, 1]. It
             * was left to the sign of a zero imaginary part inside acos (and
             * to where Newton ended), so MathieuS[1., q, 0.1] changed sign
             * between q = 300 and q = 500. */
            if (d < bd - 1e-12 || (fabs(d - bd) <= 1e-12 && nu_tie_prefers(v, best))) {
                bd = d; best = v;
            }
        }
    }
    return best;
}

/* The double-double correction of a real, converged exponent: g(nu) of the
 * consistency function above evaluated in double-double at nu = nu.re (exact),
 * then nu_lo = -g / g'. Newton in double stops with |nu - nu*| ~ ulp(nu), and
 * the phase nu z carries that times z into the result: MathieuC[56.944..,
 * 10.03.., 19.15..] was 38000 ulp off (23 ulp of the function's envelope) with
 * every coefficient right. Complex nu likewise, in complex double-double.
 * Returns 0 when it cannot help (a zero denominator, or a correction that is
 * not small). */
static mcx refine_nu_lo(const MathieuPlan* p) {
    int lo = p->lo, hi = p->lo + p->n - 1, m = p->m;
    mcx zero = mc(0.0, 0.0);
    mcdd Q = cdd_d(p->q), A = cdd_d(p->a), NU = cdd_d(p->nu);
    mcdd rp = cdd_d(zero);
    for (int k = hi; k > m; k--) {
        mcdd t = cdd(dd_two_sum(p->nu.re, 2.0 * (double)k), dd_d(p->nu.im));
        mcdd den = cdd_sub(cdd_sub(A, cdd_mul(t, t)), cdd_mul(Q, rp));
        if (den.re.hi == 0.0 && den.im.hi == 0.0) return zero;
        rp = cdd_div(Q, den);
    }
    mcdd rm = cdd_d(zero);
    for (int k = lo; k < m; k++) {
        mcdd t = cdd(dd_two_sum(p->nu.re, 2.0 * (double)k), dd_d(p->nu.im));
        mcdd den = cdd_sub(cdd_sub(A, cdd_mul(t, t)), cdd_mul(Q, rm));
        if (den.re.hi == 0.0 && den.im.hi == 0.0) return zero;
        rm = cdd_div(Q, den);
    }
    (void)NU;
    mcdd tm = cdd(dd_two_sum(p->nu.re, 2.0 * (double)m), dd_d(p->nu.im));
    mcdd g = cdd_sub(cdd_sub(A, cdd_mul(tm, tm)), cdd_mul(Q, cdd_add(rp, rm)));
    mcx gd, dg;
    if (!consistency_g(p, p->nu, m, &gd, &dg) || (dg.re == 0.0 && dg.im == 0.0)) return zero;
    mcx d = mc_div(mc(g.re.hi + g.re.lo, g.im.hi + g.im.lo), dg);
    d = mc(-d.re, -d.im);
    if (!mc_finite(d) || !(mc_abs(d) <= 1e-12 * (1.0 + mc_abs(p->nu)))) return zero;
    if (p->nu.im == 0.0) d.im = 0.0;       /* a real exponent stays real */
    return d;
}

/* Switch the plan's window to its core (see core_off) and back. */
static inline void core_begin(MathieuPlan* p, int* slo, int* sn) {
    *slo = p->lo; *sn = p->n;
    p->lo += p->core_off; p->n = p->core_n;
}
static inline void core_end(MathieuPlan* p, int slo, int sn) { p->lo = slo; p->n = sn; }
static int dominant_core(MathieuPlan* p, mcx nu) {
    int slo, sn;
    core_begin(p, &slo, &sn);
    int m = dominant_index(p, nu);
    core_end(p, slo, sn);
    return m;
}

/* snap: which evidence decides "a is a characteristic value" (integer nu).
 *   0 -- the default: for real (a, q) the Sturm count of the characteristic
 *        matrices alone (sf_mathieu_char_match); for complex (a, q) Hill's
 *        estimate within 2e-6 of an integer.
 *   1 -- the alternative, tried only when the default build fails: real (a, q)
 *        also trusts Hill's snap (a char-match that could not run: huge r or q);
 *        complex (a, q) never snaps.
 * Hill's snap tolerance is RELATIVE to n while nu - n ~ (a - a_n)/(2n) for a
 * small q, so at n = 20 it took every a within ~1.6e-3 of a_20 for a
 * characteristic value -- MathieuCPrime[400., 1., 0.1] (a_20(1) = 400.00125)
 * then failed the integer gluing's consistency test and declined (audit
 * MathieuCPrime#1). The Sturm count decides to 1e-12. */
static bool build_plan_snap(MathieuPlan* p, mcx a, mcx q, int snap);

static bool build_plan(MathieuPlan* p, mcx a, mcx q) {
    if (build_plan_snap(p, a, q, 0)) return true;
    if (p->q0) return false;
    return build_plan_snap(p, a, q, 1);
}

static bool build_plan_snap(MathieuPlan* p, mcx a, mcx q, int snap) {
    p->a = a; p->q = q;
    p->coarse = 0;
    p->loss_bits = 0.0;
    p->realpq = (a.im == 0.0 && q.im == 0.0);
    p->imag_kind = 0;
    p->q0 = (q.re == 0.0 && q.im == 0.0);
    p->nu_lo = mc(0.0, 0.0);
    if (p->q0) {
        p->sa = mc_sqrt(a);
        p->real = (a.im == 0.0 && a.re >= 0.0);
        return true;
    }
    mcx C;
    /* cos(pi nu): the half-period Taylor integration of the equation (the
     * MathieuCharacteristicExponent helper), accurate to a few ulp of
     * cos^2 + sin^2 of the half angle at any q and 5 - 20x cheaper than the
     * two estimates below, which remain the fallback: Hill's determinant (when
     * its own rounding is small) and the RK4 monodromy. */
    bool hill_ok = sf_mathieu_monodromy_cos(a.re, a.im, q.re, q.im, &C.re, &C.im);
    if (!hill_ok) {
        double hill_err = 1.0;
        hill_ok = mth_hill_cos(a, q, &C, &hill_err);
        if (!hill_ok || hill_err > 1e-11) {
            mcx Cm;
            if (mth_monodromy_cos(a, q, &Cm)) { C = Cm; hill_ok = true; }
        }
    }
    if (!hill_ok) return false;
    mcx nu = pick_nu(a, C);
    double nr = floor(nu.re + 0.5);
    double eps = mc_abs(mc_sub(nu, mc(nr, 0.0)));
    int hill_snap = eps < 2e-6 * fmax(1.0, fabs(nr));
    p->integer = p->realpq ? (snap ? hill_snap : 0) : (snap ? 0 : hill_snap);
    p->force_parity = 0;
    p->rindex = -1;
    /* Real (a, q): decide "a is a characteristic value" by the Sturm count of
     * MathieuCharacteristicA/B's own matrices, not by Hill's estimate alone.
     * Hill's cos(pi nu) is a difference of terms that grow like
     * (q^2/16)^k/(k!)^4, so near an integer nu (where nu - n ~ sqrt of its
     * error) it misses the 2e-6 snap once q is a few tens -- a_2(35) then took
     * the generic normalization, off by Sqrt[2], and b_2(40) declined (audit
     * MathieuC#1, MathieuS#1). The match also names r, which fixes the DLMF
     * sign below. The exponent keeps the class's parity (nu = r mod 2), the
     * representative nearest Hill's estimate. */
    if (p->realpq) {
        int odd_m; int64_t r_m;
        if (sf_mathieu_char_match(a.re, q.re, &odd_m, &r_m) && r_m <= 1000000) {
            double base = nr;
            if (fmod(fabs(base - (double)(r_m & 1)), 2.0) != 0.0)
                base += (nu.re >= base) ? 1.0 : -1.0;
            nr = base;
            eps = mc_abs(mc_sub(nu, mc(nr, 0.0)));
            p->integer = 1;
            p->force_parity = odd_m ? -1 : 1;
            p->rindex = (int)r_m;
        }
    }
    /* the inverse iteration below runs at the UNSNAPPED estimate: at an exact
     * characteristic value the Floquet matrix at the integer nu is singular */
    mcx nu_h = nu;
    if (p->integer && (eps < 1e-9 || p->force_parity))
        nu_h = mc_add(mc(nr, 0.0), mc(1e-7, 0.0));
    if (p->integer) nu = mc(nr, 0.0);

    /* Coefficient range: the oscillatory zone |nu+2k|^2 <~ |a| + 2|q| plus the
     * decay tail, until the ratio product falls below 1e-300: a complex z
     * weights c_k by e^{2|k||Im z|}, so the real-z cutoff (1e-20) is not enough
     * there; the evaluator trims per point (see eval_plan). */
    double aa = mc_abs(a), aq = mc_abs(q);
    /* bound before converting: out-of-range double -> int is UB (G10) */
    if (!(sqrt(aa + 2.0 * aq) / 2.0 <= 1.0e6)) return false;
    int W = (int)(sqrt(aa + 2.0 * aq) / 2.0) + 2;
    double r = 1.0; int Kx = 0, Kc = -1;
    while (r > 1e-300 && Kx < MATHIEU_MAXN) {
        double k = (double)(W + 1 + Kx);
        double den = 4.0 * k * k - aa - 2.0 * aq;
        r *= den > aq ? aq / den : 1.0;
        Kx++;
        if (Kc < 0 && r <= 1e-40) Kc = Kx;
    }
    Kx += 2;
    Kc = Kc < 0 ? Kx : Kc + 2;
    if (!(fabs(nu.re) <= 1.0e6)) return false;          /* as for W above */
    int kc = (int)floor(-nu.re / 2.0 + 0.5);
    int half = W + Kx;
    if (2 * half + 1 > MATHIEU_MAXN) return false;
    p->lo = kc - half;
    p->n = 2 * half + 1;
    p->core_off = half - (W + Kc);
    p->core_n = 2 * (W + Kc) + 1;
    if (!plan_reserve(p, p->n)) return false;

    int m = dominant_core(p, p->integer ? nu_h : nu);
    if (m == INT32_MIN) return false;
    p->m = m;

    if (!p->integer) {
        /* Newton on g. Converges quadratically from the Hill estimate; near a band
         * edge (eps small) the two equivalent roots nu, 2n - nu are close, which
         * slows it, hence the generous iteration cap. */
        bool conv = false;
        double prev = INFINITY;
        /* the starting estimate and its |g| (the fallback when Newton stalls) */
        mcx nu_start = nu;
        double g_start = INFINITY, gscale = 1.0;
        for (int it = 0; it < 40; it++) {
            mcx g, dg;
            int slo, sn;
            core_begin(p, &slo, &sn);
            bool gok = consistency_g(p, nu, m, &g, &dg);
            core_end(p, slo, sn);
            if (!gok) break;
            if (it == 0) {
                mcx t = mc_add(nu, mc(2.0 * (double)m, 0.0));
                g_start = mc_abs(g);
                gscale = mc_abs(a) + mc_abs(mc_mul(t, t)) + 2.0 * mc_abs(q) + 1.0;
            }
            if (dg.re == 0.0 && dg.im == 0.0) break;
            mcx step = mc_div(g, dg);
            nu = mc_sub(nu, step);
            if (!mc_finite(nu)) break;
            double sa = mc_abs(step), sc = 1.0 + mc_abs(nu);
            if (sa <= 4e-16 * sc) { conv = true; break; }
            /* The noise floor: near a band edge g' is small (the equivalent
             * roots nu and 2n - nu nearly coincide), so the rounding of g
             * moves nu by ~eps/|g'| -- nu itself is that ill-conditioned in a.
             * Once the steps are tiny and no longer shrinking quadratically,
             * the iteration has converged as far as double allows. */
            if (sa < 1e-9 * sc && sa > 0.25 * prev) { conv = true; break; }
            prev = sa;
        }
        if (!conv) {
            /* Stalled on the noise floor: g at rounding level while its
             * derivative is tiny, so the steps wander by noise/|g'| (1e-6 at
             * MathieuC[1., 800., 0.1], audit MathieuCPrime#2). g' is
             * proportional to sum c_k^2 / c_m^2 (the Floquet normalization),
             * which in an instability band at large q is a near-cancellation
             * (2.6e-10 of sum |c_k|^2 there): the machine plan cannot pin nu.
             * The starting estimate, from cos(pi nu), is good (Hill's when its
             * rounding is small, else the monodromy) -- far better than any
             * iterate: the flat g let Newton drift to Im nu = 23.19 at a = 1,
             * q = 6000 (true 41.91). Keep the start for the ball kernel, which
             * refines it at a precision where g' is well above the noise, and
             * decline the machine evaluation. */
            if (!(g_start <= 1e-12 * gscale)) return false;
            nu = nu_start;
            p->coarse = 1;
        }
        /* Real inputs in a stability band: nu is real; drop the rounding residue
         * so the real hot path applies (|C| <= 1 <=> nu real). */
        if (p->realpq && C.im == 0.0 && fabs(C.re) <= 1.0) nu.im = 0.0;
        /* Newton may have moved to an equivalent root (+-nu + 2j); re-centre on
         * the representative nearest sqrt(a), keeping the refined digits. */
        mcx Cn = mc(cos(M_PI * nu.re) * cosh(M_PI * nu.im),
                    -sin(M_PI * nu.re) * sinh(M_PI * nu.im));
        mcx nu2 = pick_nu(a, Cn);
        double J1 = floor((nu2.re - nu.re) / 2.0 + 0.5);
        double J2 = floor((nu2.re + nu.re) / 2.0 + 0.5);
        mcx cand1 = mc_add(nu, mc(2.0 * J1, 0.0));
        mcx cand2 = mc_add(mc_scale(nu, -1.0), mc(2.0 * J2, 0.0));
        double d1 = mc_abs(mc_sub(cand1, nu2)), d2 = mc_abs(mc_sub(cand2, nu2));
        mcx nn = fabs(d1 - d2) <= 1e-12 * (1.0 + d1) ? (nu_tie_prefers(cand2, cand1) ? cand2 : cand1)
                                                       : (d1 <= d2 ? cand1 : cand2);
        /* Real nu: the two candidates n - d and n + d about an integer n are
         * both near sqrt(a), EXACTLY equidistant at a = n^2, and only one of
         * them puts c_0 on the dominant coefficient; "nearest" can pick the
         * other, whose c_0 is a tail coefficient (1e-43 at
         * MathieuC[400., 1., 0.1], O(q^5) at MathieuC[25.2, 7., z]) and whose
         * sign then fixes the normalization -- ce flipped sign between
         * a = 399.9 and a = 400 (audit MathieuCPrime#1). When one of the two
         * puts c_0 on the dominant coefficient, take it (the q -> 0 picture:
         * c_0 -> 1); otherwise (a large q: the dominant index is elsewhere)
         * keep the nearest. The dominant index is recomputed for the refined
         * nu, which may lie in another family than the starting estimate. */
        if (p->realpq && nu.im == 0.0 && fabs(nu.re) <= 1.0e6) {
            int lo_save = p->lo;
            p->lo = (int)floor(-nu.re / 2.0 + 0.5) - half;
            int md = dominant_core(p, nu);
            if (md == INT32_MIN) return false;
            if ((double)md == J1) nn = cand1;
            else if ((double)md == -J2) nn = cand2;
            if (mc_abs(mc_sub(nn, nu)) <= 1e-9) m = p->m = md;   /* stays: keep lo */
            else p->lo = lo_save;
        }
        if (mc_abs(mc_sub(nn, nu)) > 1e-9) {
            nu = nn;
            if (!(fabs(nu.re) <= 1.0e6)) return false;  /* as for W above */
            p->lo = (int)floor(-nu.re / 2.0 + 0.5) - half;
            m = dominant_core(p, nu);
            if (m == INT32_MIN) return false;
            p->m = m;
        }
    }
    p->nu = nu;
    p->nu_lo = mc(0.0, 0.0);
    p->parity = 0;
    if (p->integer) {
        if (!glue_integer(p)) return false;
    } else if (!glue_coefficients(p)) return false;
    if (!p->integer && !p->coarse) {
        int slo, sn;
        core_begin(p, &slo, &sn);
        p->nu_lo = refine_nu_lo(p);
        core_end(p, slo, sn);
    }

    /* normalize: sum c_k^2 = 1, sign Re(c_0) > 0 */
    mcx S = mc(0.0, 0.0);
    double S1 = 0.0;
    for (int i = 0; i < p->n; i++) {
        S = mc_add(S, mc_mul(p->c[i], p->c[i]));
        S1 += p->c[i].re * p->c[i].re + p->c[i].im * p->c[i].im;
    }
    /* A cancelling normalization. For a complex nu, sum c_k^2 can be far below
     * sum |c_k|^2: in an instability band at a large q the growing and the
     * decaying half of the Floquet solution barely overlap (|S| / sum |c_k|^2
     * = 2.6e-10 at a = 1, q = 800). The rounding of each c_k then reaches the
     * normalized function amplified by about that ratio -- MathieuC[1., 900.,
     * 0.37] was off by 6e-6, and at a = -30, q = 500 the sign rule read a c_0
     * of 1.5e-7 and flipped the function. Losing more than four of the
     * sixteen digits (the evaluator's own cancellation budget, see eval_plan)
     * declines the machine evaluation; the plan stays a guide for the ball
     * kernel, which works at a precision that covers the loss. */
    if (!(mc_abs(S) > 0.0) || !mc_finite(S)) return false;
    if (!(mc_abs(S) > 1e-4 * S1)) p->coarse = 1;
    p->loss_bits = log2(S1 / mc_abs(S));
    if (p->coarse) {
        /* The double estimate saturates near 2^-50 (its own rounding), so a
         * deeper cancellation is read off the exponent instead: across an
         * instability band at a large q, sum c_k^2 / sum |c_k|^2 measured
         * 0.45 - 0.49 times pi |Im nu| in natural log for q = 500 .. 3000 (an
         * overlap of the growing and decaying halves, e^{-pi |Im nu| / 2}). */
        double est = M_PI * fabs(nu.im) / (2.0 * log(2.0));
        if (est > p->loss_bits) p->loss_bits = est;
        p->loss_bits += 8.0;
    }
    mcx s = mc_sqrt(S);
    int i0 = -p->lo;
    if (i0 < 0 || i0 >= p->n) i0 = p->m - p->lo;
    mcx c0 = mc_div(p->c[i0], s);
    /* Re(c_0) > 0; when c_0 / s is purely imaginary (exactly so for real
     * (a, q) with Re nu = 0: conj(c_k) = +-c_{-k}, S real) Im(c_0) > 0. The
     * tie is tested FIRST: its real part is rounding noise, whose sign
     * follows the sign of the noise in Im S (through the branch of sqrt S),
     * so testing Re < 0 before the tie decided the sign by rounding. */
    if (fabs(c0.re) <= 1e-12 * fabs(c0.im) ? c0.im < 0.0 : c0.re < 0.0)
        s = mc(-s.re, -s.im);
    mcx inv = mc_div(mc(p->integer ? sqrt(0.5) : 1.0, 0.0), s);
    p->real = (nu.im == 0.0);
    for (int i = 0; i < p->n; i++) {
        mcx v = mc_mul(p->c[i], inv);
        p->c[i] = v;
        if (v.im != 0.0) p->real = 0;
        p->w[i] = mc_mul(mc_add(nu, mc(2.0 * (double)(p->lo + i), 0.0)), v);
    }
    /* The DLMF sign (the conditions at z = pi/2, or z = 0 for q < 0) once r
     * is known: the c_0 rule above is continuous only while c_0 dominates,
     * and for larger q the coefficient c_0 passes through zero (ce_4 flipped
     * sign between q = 14 and 14.5; audit MathieuC#2/#3, MathieuS#3). */
    if (p->integer && p->rindex >= 0 && p->real) {
        double T = 0.0;
        for (int i = 0; i < p->n; i++)
            T += p->c[i].re * sf_machine_mathieu_sign_weight(p->rindex, p->parity,
                     p->q.re < 0.0, (long)nu.re + 2L * (long)(p->lo + i));
        if (T < 0.0)
            for (int i = 0; i < p->n; i++) {
                p->c[i] = mc_scale(p->c[i], -1.0);
                p->w[i] = mc_scale(p->w[i], -1.0);
            }
    }
    /* the real window: |c_k| >= 1e-20 max |c| (squared magnitudes, no hypot) */
    double cmax2 = 0.0;
    for (int i = 0; i < p->n; i++) {
        double av2 = p->c[i].re * p->c[i].re + p->c[i].im * p->c[i].im;
        if (av2 > cmax2) cmax2 = av2;
    }
    p->lc_ready = 0;
    p->hk_state = 0;
    p->hk_next = 0;
    for (int i = 0; i < 8; i++) p->hk_conn[i].valid = 0;
    p->rlo = 0; p->rhi = p->n - 1;
#define MTH_C2(i) (p->c[i].re * p->c[i].re + p->c[i].im * p->c[i].im)
    while (p->rlo < -p->lo - 1 && MTH_C2(p->rlo) < 1e-40 * cmax2) p->rlo++;
    while (p->rhi > -p->lo && MTH_C2(p->rhi) < 1e-40 * cmax2) p->rhi--;
#undef MTH_C2
    p->y0 = mc(0.0, 0.0); p->y1 = mc(0.0, 0.0);
    for (int i = 0; i < p->n; i++) {
        p->y0 = mc_add(p->y0, p->c[i]);
        p->y1 = mc_add(p->y1, p->w[i]);
    }
    if (p->realpq && !p->real) {
        /* Real (a, q): ce = N_C y_e(z), se = N_S y_o(z) with y_e, y_o real and
         * N_C^2, N_S^2 real (conj(c_k) = +-c_{-n-k} for nu = n + i mu), so each
         * value is real or purely imaginary. Read which from N_C = ce(0) and
         * N_S = se'(0). */
        p->imag_kind = fabs(p->y0.im) > fabs(p->y0.re);
        p->imag_kind_s = fabs(p->y1.im) > fabs(p->y1.re);
    } else {
        p->imag_kind_s = 0;
    }
    return true;
}

static void key_of(double ar, double ai, double qr, double qi, uint64_t key[4]) {
    double v[4] = { ar, ai, qr, qi };
    for (int i = 0; i < 4; i++) {
        double d = v[i] == 0.0 ? 0.0 : v[i];                       /* -0.0 == 0.0 */
        memcpy(&key[i], &d, sizeof(double));
    }
}

static MathieuPlan* get_plan(double ar, double ai, double qr, double qi) {
    uint64_t key[4];
    key_of(ar, ai, qr, qi, key);
    for (int i = 0; i < 2; i++) {
        MathieuPlan* p = &g_plans[i];
        if (p->valid && memcmp(p->key, key, sizeof key) == 0) return p->ok ? p : NULL;
    }
    MathieuPlan* p = &g_plans[g_plan_next];
    g_plan_next ^= 1;
    p->valid = 1;
    memcpy(p->key, key, sizeof key);
    p->ok = build_plan(p, mc(ar, ai), mc(qr, qi)) ? 1 : 0;
    return p->ok ? p : NULL;
}

/* ------------------------------------------------------------------ */
/* Evaluation                                                          */
/* ------------------------------------------------------------------ */

/* Small |z|: the Taylor series of the solution itself,
 *     y'' = (2 q cos 2z - a) y,   y(0) = ce(0) (even) or 0, y'(0) = se'(0) (odd),
 * f(z) = 2 q cos 2z - a = sum_j f_j z^j, (k+2)(k+1) y_{k+2} = sum_j f_j y_{k-j}.
 * Used for the two ODD functions (se, ce'), whose Floquet sums lose relative
 * accuracy as z -> 0 (value ~ z, terms ~ 1), and only for |z| <= tau, where the
 * series converges fast. Returns false when it has not converged (the Floquet
 * sum then answers). */
#define MATHIEU_TAYLOR_N 48
static bool taylor_eval(const MathieuPlan* p, int odd, int deriv, mcx z, mcx* out) {
    mcx f[MATHIEU_TAYLOR_N], y[MATHIEU_TAYLOR_N + 2];
    /* f_j: 2q (-4)^(j/2) / (j/2)! ... for even j; f_0 = 2q - a */
    double fac = 1.0;
    for (int j = 0; j < MATHIEU_TAYLOR_N; j++) {
        if (j & 1) { f[j] = mc(0.0, 0.0); continue; }
        int h = j / 2;
        if (h > 0) fac *= -4.0 / ((double)(j - 1) * (double)j);   /* (-4)^h/(2h)! */
        f[j] = mc_scale(p->q, 2.0 * fac);
    }
    f[0] = mc_sub(f[0], p->a);
    y[0] = odd ? mc(0.0, 0.0) : p->y0;
    y[1] = odd ? p->y1 : mc(0.0, 0.0);
    /* sum in powers of z (and the derivative), stop when two consecutive
     * nonzero terms are below 2^-60 of the running sum */
    mcx zp = mc(1.0, 0.0);                       /* z^k */
    mcx zpm = mc(0.0, 0.0);                      /* z^(k-1) */
    mcx sum = mc(0.0, 0.0);
    int small = 0;
    for (int k = 0; k < MATHIEU_TAYLOR_N; k++) {
        if (k >= 2) {
            mcx s = mc(0.0, 0.0);
            for (int j = 0; j <= k - 2; j += 2) s = mc_add(s, mc_mul(f[j], y[k - 2 - j]));
            y[k] = mc_scale(s, 1.0 / ((double)k * (double)(k - 1)));
        }
        mcx term = deriv ? (k >= 1 ? mc_scale(mc_mul(y[k], zpm), (double)k) : mc(0.0, 0.0))
                         : mc_mul(y[k], zp);
        sum = mc_add(sum, term);
        zpm = zp;
        zp = mc_mul(zp, z);
        if ((y[k].re != 0.0 || y[k].im != 0.0) && k >= 3) {
            if (mc_abs(term) <= 1e-18 * mc_abs(sum)) { if (++small >= 2) { *out = sum; return mc_finite(sum); } }
            else small = 0;
        }
    }
    return false;
}

static bool eval_plan(const MathieuPlan* p, int odd, int deriv, mcx z, mcx* out) {
    if (p->q0) {
        if (p->a.re == 0.0 && p->a.im == 0.0) {
            /* ce_0 = 1/sqrt 2; se = sin(0 z) = 0 */
            *out = (deriv || odd) ? mc(0.0, 0.0) : mc(sqrt(0.5), 0.0);
            return true;
        }
        mcx u = mc_mul(p->sa, z);                                 /* sqrt(a) z */
        mcx cu = mc(cos(u.re) * cosh(u.im), -sin(u.re) * sinh(u.im));
        mcx su = mc(sin(u.re) * cosh(u.im), cos(u.re) * sinh(u.im));
        if (odd) *out = deriv ? mc_mul(p->sa, cu) : su;
        else     *out = deriv ? mc_scale(mc_mul(p->sa, su), -1.0) : cu;
        return mc_finite(*out);
    }
    /* A characteristic value of the other parity (se at a = a_n, ce at b_n):
     * the Floquet-normalized function is identically zero (the limit from both
     * sides; no periodic solution of that parity exists). */
    if ((odd && p->parity > 0) || (!odd && p->parity < 0)) {
        *out = mc(0.0, 0.0);
        return true;
    }
    /* The odd functions (se, ce') vanish at 0 like z: near there the Floquet sum
     * keeps only absolute accuracy, so the Taylor series answers. */
    if ((odd ^ deriv) && z.re == 0.0 && z.im == 0.0) {      /* exactly 0 */
        *out = mc(0.0, 0.0);
        return true;
    }
    if (odd ^ deriv) {
        double tau = 0.25 / sqrt(1.0 + mc_abs(p->a) + 2.0 * mc_abs(p->q));
        if (mc_abs(z) <= tau && taylor_eval(p, odd, deriv, z, out)) return true;
    }
    /* Centred sums: c_k for k >= 0 (P) and k < 0 (M), so the phases are
     * e^{+-i nu z} with nu ~ sqrt(a) rather than nu + 2 lo -- a large offset
     * multiplies the rounding of z into the result. With w = e^{2iz}:
     *   ce(z)  = ( e^{i nu z}[P(w) + M(1/w)] + e^{-i nu z}[P(1/w) + M(w)] ) / 2,
     *   ce'(z) = (i/2)( e^{i nu z}[Pw(w) + Mw(1/w)] - e^{-i nu z}[Pw(1/w) + Mw(w)] ),
     * P(w) = sum_{k>=0} c_k w^k, M(u) = sum_{k>=1} c_{-k} u^k. */
    int i0 = -p->lo;                               /* index of k = 0; lo < 0 < hi */
    const mcx* c = deriv ? p->w : p->c;
    if (z.im == 0.0 && p->real) {
        int top = p->rhi, bot = p->rlo, nm = i0 - bot;
        /* Real hot path: the two halves are conjugate, so
         *   ce = Re(e^{i nu z} [P(w) + M(conj w)]),  ce' = -Im(e^{i nu z} [Pw + Mw]). */
        double cz = cos(2.0 * z.re), sz = sin(2.0 * z.re);
        double Pr = c[top].re, Pi = 0.0;
        for (int j = top - 1; j >= i0; j--) {      /* P(w), w = cz + i sz */
            double t = Pr * cz - Pi * sz;
            Pi = Pr * sz + Pi * cz;
            Pr = t + c[j].re;
        }
        double Mr = 0.0, Mi = 0.0;
        if (nm > 0) {                              /* M(conj w) = sum c_{-k} conj(w)^k */
            Mr = c[bot].re;
            for (int j = bot + 1; j < i0; j++) {   /* Horner, then one more conj(w) */
                double t = Mr * cz + Mi * sz;
                Mi = -Mr * sz + Mi * cz;
                Mr = t + c[j].re;
            }
            double t = Mr * cz + Mi * sz;
            Mi = -Mr * sz + Mi * cz;
            Mr = t;
        }
        /* the phase nu z to double-double: the rounding of the product and
         * nu's own last bits (nu_lo) enter as a first-order rotation */
        mdd ph = dd_two_prod(p->nu.re, z.re);
        double dph = ph.lo + p->nu_lo.re * z.re;
        double c0 = cos(ph.hi), s0 = sin(ph.hi);
        double er = c0 - s0 * dph, ei = s0 + c0 * dph;
        double Sr = Pr + Mr, Si = Pi + Mi;
        double vr = er * Sr - ei * Si, vi = er * Si + ei * Sr;
        /* A = e^{i nu z}[P + M] = sum c_k e^{i (nu+2k) z}: Re A = ce, Im A = se;
         * with the weights, Re A_w = se', -Im A_w = ce'. */
        if (odd) *out = deriv ? mc(vr, 0.0) : mc(vi, 0.0);
        else     *out = deriv ? mc(-vi, 0.0) : mc(vr, 0.0);
        return isfinite(out->re);
    }
    /* General complex path. Term k carries |c_k| e^{-2k Im z} (in w = e^{2iz})
     * or e^{+2k Im z} (in 1/w), times |e^{+-i nu z}|: trim each end to the terms
     * within e^-41 (1e-18) of the largest, and keep the largest log-magnitude for
     * the cancellation / overflow guard below. */
    int n = p->n;
    double y = z.im, enu = fabs(mc_mul(p->nu, z).im);
    /* Scan outward from k = 0: log|c_k| falls super-linearly, so once a term is
     * 41.5 below the running maximum AND outside the real window it only falls
     * further -- stop there. */
    if (!p->lc_ready) {
        /* the plan cache is thread-local (MATHIEU_TLS), so filling it here is
         * a private write */
        MathieuPlan* pm = (MathieuPlan*)p;
        for (int i = 0; i < n; i++) {
            double av = mc_abs(p->c[i]);
            pm->lc[i] = av > 0.0 ? log(av) : -HUGE_VAL;
        }
        pm->lc_ready = 1;
    }
    double lmax = p->lc[i0];
    int top = i0, bot = i0;
    for (int i = i0 + 1; i < n; i++) {
        double t = p->lc[i] + 2.0 * fabs((double)(p->lo + i) * y);
        if (t > lmax) lmax = t;
        if (t >= lmax - 41.5) top = i;
        else if (i > p->rhi) break;
    }
    for (int i = i0 - 1; i >= 0; i--) {
        double t = p->lc[i] + 2.0 * fabs((double)(p->lo + i) * y);
        if (t > lmax) lmax = t;
        if (t >= lmax - 41.5) bot = i;
        else if (i < p->rlo) break;
    }
    if (!(lmax + enu < 650.0)) return false;                     /* overflow */
    /* The window was sized for |c_k| down to 1e-300; a large |Im z| weights the
     * tail by e^{2|k| |Im z|}, so a term at the window's END can still be within
     * e^-41.5 of the largest -- the sum would then be truncated, not converged.
     * Decline (the ball kernel widens its window for complex z). */
    if ((top == n - 1 && p->lc[n - 1] + 2.0 * fabs((double)(p->lo + n - 1) * y) >= lmax - 41.5) ||
        (bot == 0 && i0 > 0 && p->lc[0] + 2.0 * fabs((double)p->lo * y) >= lmax - 41.5))
        return false;
    if (bot >= i0) bot = i0;                                      /* no k < 0 terms */
    if (deriv) {
        /* the weights (nu+2k) only grow the terms polynomially */
        double wb = log(mc_abs(p->nu) + 2.0 * (double)(n + 1));
        lmax += wb;
    }
    mcx iz2 = mc(-2.0 * z.im, 2.0 * z.re);                       /* 2 i z */
    mcx w = mc_exp(iz2), wi = mc_exp(mc(-iz2.re, -iz2.im));
    mcx Pw = c[top], Pwi = c[top];
    for (int j = top - 1; j >= i0; j--) {
        Pw = mc_add(mc_mul(Pw, w), c[j]);
        Pwi = mc_add(mc_mul(Pwi, wi), c[j]);
    }
    mcx Mw = mc(0.0, 0.0), Mwi = mc(0.0, 0.0);
    if (bot < i0) {                                              /* k = bot-i0 .. -1 */
        Mw = c[bot]; Mwi = c[bot];
        for (int j = bot + 1; j < i0; j++) {
            Mw = mc_add(mc_mul(Mw, w), c[j]);
            Mwi = mc_add(mc_mul(Mwi, wi), c[j]);
        }
        Mw = mc_mul(Mw, w); Mwi = mc_mul(Mwi, wi);
    }
    /* nu z to double-double, as on the real hot path: P = nu z = Ph + d, and
     * the residue d (the product's rounding and nu_lo z) enters as
     * e^{+-i d} ~ 1 +- i d */
    mcx Ph, d;
    {
        mcdd P = cdd_mul(cdd_d(p->nu), cdd_d(z));
        Ph = mc(P.re.hi, P.im.hi);
        mcx nz = mc_mul(p->nu_lo, z);
        d = mc(P.re.lo + nz.re, P.im.lo + nz.im);
    }
    mcx inz = mc(-Ph.im, Ph.re);                                 /* i nu z */
    mcx e1 = mc_exp(inz), e2 = mc_exp(mc(-inz.re, -inz.im));
    {
        mcx id = mc(-d.im, d.re);
        e1 = mc_mul(e1, mc(1.0 + id.re, id.im));
        e2 = mc_mul(e2, mc(1.0 - id.re, -id.im));
    }
    mcx A = mc_mul(e1, mc_add(Pw, Mwi)), B = mc_mul(e2, mc_add(Pwi, Mw));
    /* A = F(z), B = F(-z), F = sum c_k e^{i (nu+2k) z}:
     *   ce = (A + B)/2, ce' = (i/2)(A_w - B_w), se = -(i/2)(A - B), se' = (A_w + B_w)/2 */
    mcx v;
    if (odd) v = deriv ? mc_scale(mc_add(A, B), 0.5) : mc_mul(mc(0.0, -0.5), mc_sub(A, B));
    else     v = deriv ? mc_mul(mc(0.0, 0.5), mc_sub(A, B)) : mc_scale(mc_add(A, B), 0.5);
    if (!mc_finite(v)) return false;
    /* Cancellation guard: the largest term vs the result. Losing more than four
     * digits of the sixteen is declined -- the arbitrary-precision kernel (ball
     * arithmetic, precision ladder) then answers. MathieuC[-1, 2, 5. I] is the
     * example: terms ~e^40, value ~1e-3. */
    double av = mc_abs(v);
    if (!(av > 0.0) || lmax + enu - log(av) > 9.3) {
        if (!(av > 0.0) && lmax + enu < -700.0) { *out = v; return true; }
        return false;
    }
    *out = v;
    return true;
}

/* ------------------------------------------------------------------ */
/* Far from the real axis: continuation by the equation                */
/* ------------------------------------------------------------------ */
/* The Fourier (Floquet) sum weights c_k by e^{2|k| |Im z|}: its terms peak near
 * |k| ~ sqrt|q| e^{|Im z|}/2 at ~e^{2 sqrt|q| e^{|Im z|}/2 ...}, while the
 * function itself grows only like e^{|Im(2 sqrt q cos z)|} (it behaves like
 * J_nu(2 sqrt q cos z), DLMF 28.23). At 3 + 5 I (q = 1) the terms reach ~1e64
 * for a value ~1e8, so eval_plan's cancellation guard (and its 1e-300 window)
 * declines, and every such point went to the ball kernel: 5 - 17 ms a call,
 * ComplexPlot3D[MathieuC[3, 1, z]] 22 s.
 *
 * Instead the value and slope are taken where the sum is clean, at
 * z0 = Re z + i y0 with sqrt|q| e^{y0} ~ 6 (y0 <= 1.5; the real axis for a large
 * q), and the equation y'' = (2 q cos 2z - a) y is integrated to z along the
 * vertical segment by the high-order Taylor method of
 * MathieuCharacteristicExponent (steps h w <= 1.5, w = sqrt(|a| + 2|q| cosh 2 Im z),
 * as many terms as converge to 1e-18). ce, se are solutions that contain the
 * growing branch (they are combinations of both Hankel-type solutions), so
 * forward integration is stable: the relative error grows like the step count
 * times the rounding, well inside the function's own conditioning there
 * (|z| |d log ce/dz| ~ |z| w ulps). The pair (y, y') is kept as a mantissa and a
 * binary exponent (xcx), so a value past the double range (1e455 at 5 + 7 I)
 * comes back in the same time. Cost ~ (e^{|Im z|} - e^{y0}) sqrt|q|: 20 us at
 * 3 + 5 I, 0.2 ms at 5 + 7 I. */

typedef struct { mcx m; long e; } xcx;               /* m 2^e */

static inline xcx xc(mcx m, long e) { xcx r; r.m = m; r.e = e; return r; }
static inline xcx xc_norm(xcx x) {
    double a = fmax(fabs(x.m.re), fabs(x.m.im));
    if (!(a > 0.0) || !isfinite(a)) return x;
    int ex;
    frexp(a, &ex);
    if (ex > 256 || ex < -256) {
        x.m = mc(ldexp(x.m.re, -ex), ldexp(x.m.im, -ex));
        x.e += ex;
    }
    return x;
}
static inline xcx xc_add(xcx a, xcx b) {
    if (a.m.re == 0.0 && a.m.im == 0.0) return b;
    if (b.m.re == 0.0 && b.m.im == 0.0) return a;
    if (a.e < b.e) { xcx t = a; a = b; b = t; }
    long d = b.e - a.e;                               /* <= 0 */
    if (d < -2200) return a;
    mcx s = mc_add(a.m, mc(ldexp(b.m.re, (int)d), ldexp(b.m.im, (int)d)));
    return xc_norm(xc(s, a.e));
}
static inline xcx xc_scale(xcx a, mcx s) { return xc_norm(xc(mc_mul(a.m, s), a.e)); }
/* e^{i P} for P = Ph + d (d a small residue), as m 2^e. */
static xcx xc_expi(mcx Ph, mcx d) {
    double L = -Ph.im;                                 /* log-magnitude */
    double e2 = floor(L / 0.69314718055994530942);
    double fr = L - e2 * 0.69314718055994530942;
    double mag = exp(fr);
    mcx v = mc(mag * cos(Ph.re), mag * sin(Ph.re));
    v = mc_mul(v, mc(1.0 - d.im, d.re));              /* e^{i d} ~ 1 + i d */
    return xc_norm(xc(v, (long)e2));
}

#define MATHIEU_ODE_MAXSTEPS 2000000
#define MATHIEU_ODE_NT 64

static bool eval_ode(const MathieuPlan* p, int odd, int deriv, mcx z, xcx* out) {
    if (p->q0 || z.im == 0.0) return false;
    double aq = mc_abs(p->q), aa = mc_abs(p->a);
    double y0 = log(6.0 / sqrt(aq));
    if (y0 > 1.5) y0 = 1.5;
    if (y0 < 0.0) y0 = 0.0;
    double sg = z.im > 0.0 ? 1.0 : -1.0;
    if (!(fabs(z.im) > y0) || !(fabs(z.im) < 300.0)) return false;
    mcx z0 = mc(z.re, sg * y0), Y, D;
    if (!eval_plan(p, odd, 0, z0, &Y) || !eval_plan(p, odd, 1, z0, &D)) {
        z0 = mc(z.re, 0.0);
        if (!eval_plan(p, odd, 0, z0, &Y) || !eval_plan(p, odd, 1, z0, &D)) return false;
    }
    long E = 0;
    double ytop = fabs(z.im), yc = fabs(z0.im);
    mcx F[MATHIEU_ODE_NT], U[MATHIEU_ODE_NT + 2];
    const double big = 0x1p300;
    int steps = 0;
    while (yc < ytop) {
        if (++steps > MATHIEU_ODE_MAXSTEPS) return false;
        /* the step: h w <= 1.5 with w at the step's far end */
        double w0 = sqrt(aa + 2.0 * aq * cosh(2.0 * yc)) + 1.0;
        double ye = fmin(ytop, yc + 1.5 / w0);
        double w = sqrt(aa + 2.0 * aq * cosh(2.0 * ye)) + 1.0;
        double hl = fmin(ytop - yc, 1.5 / w);
        /* the step end as a double and the step as the EXACT difference
         * (Sterbenz): the expansion points then sit exactly where the
         * solution was advanced to; a rounded yc += hl drifted the path by an
         * ulp per step, a phase error of (steps) ulp(y) w at the end */
        double yn = (ytop - yc - hl < 1e-12 * ytop) ? ytop : yc + hl;
        hl = yn - yc;
        mcx zc = mc(z.re, sg * yc);
        mcx h = mc(0.0, sg * hl);                                  /* complex step */
        /* f(zc + t) = 2q cos 2(zc + t) - a: f_j = 2q 2^j/j! (cos, -sin, -cos, sin)(2zc) */
        mcx c2 = mc(cos(2.0 * zc.re) * cosh(2.0 * zc.im), -sin(2.0 * zc.re) * sinh(2.0 * zc.im));
        mcx s2 = mc(sin(2.0 * zc.re) * cosh(2.0 * zc.im), cos(2.0 * zc.re) * sinh(2.0 * zc.im));
        mcx h2 = mc_mul(h, h);
        mcx qc = mc_mul(p->q, c2), qs = mc_mul(p->q, s2);
        double fscale = mc_abs(h2) * (aa + 2.0 * mc_abs(qc) + 2.0 * mc_abs(qs) + 1.0);
        mcx hp = h2;                                               /* h^(j+2) */
        double g = 2.0;                                            /* 2 * 2^j / j! */
        int J = 0;
        for (; J < MATHIEU_ODE_NT; J++) {
            mcx base;
            switch (J & 3) {
                case 0: base = qc; break;
                case 1: base = mc(-qs.re, -qs.im); break;
                case 2: base = mc(-qc.re, -qc.im); break;
                default: base = qs; break;
            }
            mcx fj = mc_scale(base, g);
            if (J == 0) fj = mc_sub(fj, p->a);
            F[J] = mc_mul(fj, hp);
            /* two consecutive small terms: at a point on either axis every
             * other f_j is exactly 0 (sin 2zc or cos 2zc real) */
            if (J >= 3 && mc_abs(F[J]) < 1e-20 * fscale && mc_abs(F[J - 1]) < 1e-20 * fscale) {
                J++;
                break;
            }
            hp = mc_mul(hp, h);
            g *= 2.0 / (double)(J + 1);
        }
        U[0] = Y; U[1] = mc_mul(D, h);
        mcx S = mc_add(U[0], U[1]), Dh = U[1];
        double mx = fmax(fabs(U[0].re) + fabs(U[0].im), fabs(U[1].re) + fabs(U[1].im));
        bool conv = false;
        for (int n = 0; n < MATHIEU_ODE_NT - 1; n++) {
            mcx acc = mc(0.0, 0.0);
            int jm = n < J - 1 ? n : J - 1;
            for (int j = 0; j <= jm; j++) acc = mc_add(acc, mc_mul(F[j], U[n - j]));
            U[n + 2] = mc_scale(acc, 1.0 / ((double)(n + 1) * (double)(n + 2)));
            S = mc_add(S, U[n + 2]);
            Dh = mc_add(Dh, mc_scale(U[n + 2], (double)(n + 2)));
            double tt = fabs(U[n + 2].re) + fabs(U[n + 2].im);
            double tp = fabs(U[n + 1].re) + fabs(U[n + 1].im);
            if (tt > mx) mx = tt;
            if (n >= 2 && (tt + tp) * (double)(n + 2) <= 1e-18 * mx) { conv = true; break; }
        }
        if (!conv) return false;
        Y = S;
        D = mc_div(Dh, h);
        double m = fmax(fabs(Y.re) + fabs(Y.im), fabs(D.re) + fabs(D.im));
        if (!(m < big)) {
            if (!isfinite(m)) return false;
            Y = mc_scale(Y, 0x1p-300); D = mc_scale(D, 0x1p-300);
            E += 300;
        } else if (m < 0x1p-300 && m > 0.0) {
            Y = mc_scale(Y, 0x1p300); D = mc_scale(D, 0x1p300);
            E -= 300;
        }
        yc = yn;
    }
    *out = xc(deriv ? D : Y, E);
    return mc_finite(out->m);
}

/* Farther out: the cylinder-function expansion (DLMF 28.23) with Hankel
 * asymptotics. Phi_j(z) = sum_k (-1)^k c_k H^(j)_{nu+2k}(X), X = 2 h cos z,
 * h^2 = q, are two solutions of the equation, and with Hankel's expansion
 *   H^(1,2)_mu(X) ~ sqrt(2/(pi X)) e^{+-i(X - mu pi/2 - pi/4)} sum_m (+-i)^m a_m(mu) X^-m,
 *   a_m = a_{m-1} (4 mu^2 - (2m-1)^2) / (8m),
 * the factors (-1)^k e^{-+i mu pi/2} collapse to e^{-+i nu pi/2}, so
 *   Phi_1,2 = sqrt(2/(pi X)) e^{+-i (X - pi/4 - nu pi/2)} sum_k c_k S_1,2(mu_k).
 * The requested function is alpha Phi_1 + beta Phi_2 on a vertical segment
 * along which X keeps clear of the cut (-inf, 0]; alpha, beta come from its
 * value and slope at z1 = Re z + i y1, the height where |X| is large enough for
 * every term of the expansion to converge to rounding (|X| >= mu_max^2/8 + 20,
 * mu_max over the coefficients above 1e-18), computed there by eval_ode. The
 * cost per point is a few dozen asymptotic terms, whatever |Im z| is:
 * MathieuC[3, 1, 10. + 10. I] (~1e5201) no longer integrates ~15000 steps. Declines (the caller integrates all the
 * way) when the segment crosses the cut, a series does not converge, or the
 * 2x2 connection is ill-conditioned (an expansion that degenerates, as the odd
 * one at a characteristic value). The connections are cached per plan and
 * cell of Re z (eval_hankel). */
static bool hankel_sums(const MathieuPlan* p, mcx X, mcx* S1, mcx* S2, mcx* D1, mcx* D2) {
    mcx iX = mc_div(mc(1.0, 0.0), X);
    mcx s1 = mc(0.0, 0.0), s2 = mc(0.0, 0.0), d1 = mc(0.0, 0.0), d2 = mc(0.0, 0.0);
    double cmax = p->hk_cmax;
    for (int i = p->rlo; i <= p->rhi; i++) {
        mcx ck = p->c[i];
        double cabs = mc_abs(ck);
        if (!(cabs > 1e-20 * cmax)) continue;
        mcx mu = mc_add(p->nu, mc(2.0 * (double)(p->lo + i), 0.0));
        mcx fm = mc_scale(mc_mul(mu, mu), 4.0);
        mcx am = mc(1.0, 0.0);                     /* a_m X^-m */
        mcx t1 = mc(1.0, 0.0), t2 = mc(1.0, 0.0), u1 = mc(0.0, 0.0), u2 = mc(0.0, 0.0);
        mcx ip = mc(1.0, 0.0);                     /* i^m */
        double tol = 1e-18 * cmax / cabs, prev = HUGE_VAL;
        bool conv = false;
        for (int m = 1; m <= 60; m++) {
            double odd2 = (double)(2 * m - 1) * (double)(2 * m - 1);
            am = mc_mul(am, mc_scale(mc_mul(mc_sub(fm, mc(odd2, 0.0)), iX), 1.0 / (8.0 * (double)m)));
            ip = mc(-ip.im, ip.re);                /* i^m */
            mcx tp = mc_mul(ip, am);               /* i^m a_m / X^m */
            mcx tm = (m & 1) ? mc(-tp.re, -tp.im) : tp;   /* (-i)^m a_m / X^m */
            t1 = mc_add(t1, tp); t2 = mc_add(t2, tm);
            u1 = mc_add(u1, mc_scale(tp, (double)m)); u2 = mc_add(u2, mc_scale(tm, (double)m));
            double a = mc_abs(am);
            if (a <= tol) { conv = true; break; }
            if (m > 4 && a > prev) break;              /* past the smallest term */
            prev = a;
        }
        if (!conv) return false;
        s1 = mc_add(s1, mc_mul(ck, t1)); s2 = mc_add(s2, mc_mul(ck, t2));
        d1 = mc_add(d1, mc_mul(ck, u1)); d2 = mc_add(d2, mc_mul(ck, u2));
    }
    *S1 = s1; *S2 = s2; *D1 = d1; *D2 = d2;
    return true;
}

/* Phi_1, Phi_2 and their z-derivatives at z, as (m, e) pairs sharing the
 * exponent part of e^{+-iX}. */
static bool hankel_phi(const MathieuPlan* p, mcx h, mcx z, xcx* P1, xcx* P2,
                       xcx* Q1, xcx* Q2) {
    mcx cz = mc(cos(z.re) * cosh(z.im), -sin(z.re) * sinh(z.im));
    mcx sz = mc(sin(z.re) * cosh(z.im), cos(z.re) * sinh(z.im));
    mcx X = mc_scale(mc_mul(h, cz), 2.0);
    mcx dX = mc_scale(mc_mul(h, sz), -2.0);                      /* dX/dz */
    mcx S1, S2, D1, D2;
    if (!hankel_sums(p, X, &S1, &S2, &D1, &D2)) return false;
    /* sqrt(2/(pi X)) e^{+-i (X - pi/4 - nu pi/2)} */
    mcx pref = mc_sqrt(mc_div(mc(2.0 / M_PI, 0.0), X));
    mcx th = mc_sub(X, mc_add(mc(M_PI / 4.0, 0.0), mc_scale(p->nu, M_PI / 2.0)));
    xcx e1 = xc_expi(th, mc(0.0, 0.0)), e2 = xc_expi(mc(-th.re, -th.im), mc(0.0, 0.0));
    mcx iX = mc_div(mc(1.0, 0.0), X);
    /* d/dX: pref e^{+-i th} ( +-i S - (S/2 + D)/X ) */
    mcx g1 = mc_sub(mc(-S1.im, S1.re), mc_mul(mc_add(mc_scale(S1, 0.5), D1), iX));
    mcx g2 = mc_sub(mc(S2.im, -S2.re), mc_mul(mc_add(mc_scale(S2, 0.5), D2), iX));
    *P1 = xc_norm(xc(mc_mul(e1.m, mc_mul(pref, S1)), e1.e));
    *P2 = xc_norm(xc(mc_mul(e2.m, mc_mul(pref, S2)), e2.e));
    *Q1 = xc_norm(xc(mc_mul(e1.m, mc_mul(pref, mc_mul(g1, dX))), e1.e));
    *Q2 = xc_norm(xc(mc_mul(e2.m, mc_mul(pref, mc_mul(g2, dX))), e2.e));
    return mc_finite(P1->m) && mc_finite(P2->m) && mc_finite(Q1->m) && mc_finite(Q2->m);
}

/* Plan constants of the Hankel path (see hk_state). */
static bool hankel_setup(MathieuPlan* p) {
    if (p->hk_state) return p->hk_state > 0;
    p->hk_state = -1;
    if (p->q0 || p->coarse) return false;
    /* at b_n (an antisymmetric vector) the expansion degenerates: the odd
     * function needs the tan z form (mathieu_arb.c far_orders); integrate */
    if (p->integer && p->parity < 0) return false;
    double cmax = 0.0, mumax = 0.0;
    for (int i = p->rlo; i <= p->rhi; i++) cmax = fmax(cmax, mc_abs(p->c[i]));
    for (int i = p->rlo; i <= p->rhi; i++)
        if (mc_abs(p->c[i]) > 1e-18 * cmax)
            mumax = fmax(mumax, mc_abs(mc_add(p->nu, mc(2.0 * (double)(p->lo + i), 0.0))));
    if (!(cmax > 0.0)) return false;
    p->hk_cmax = cmax;
    p->hk_h = mc_sqrt(p->q);
    double Xmin = mumax * mumax / 8.0 + 20.0;
    p->hk_y1 = asinh(Xmin / (2.0 * mc_abs(p->hk_h))) + 0.05;
    p->hk_state = 1;
    return true;
}

/* Is the asymptotic pair usable at z? Near the cut of X (arg X -> +-pi) the
 * expansion of the dominant Hankel function is off by a multiple of the
 * recessive one (the Stokes smoothing, ~e^{-|X| (pi - |arg X|)^2 / 2}), which
 * then is not negligible: demand that this error, relative to the dominant
 * function, ~e^{-|X| (pi - |arg X|)^2/2 - 2 |Im X|}, be below e^-40. */
static int hankel_usable(mcx h, mcx z) {
    mcx cz = mc(cos(z.re) * cosh(z.im), -sin(z.re) * sinh(z.im));
    mcx X = mc_scale(mc_mul(h, cz), 2.0);
    double d = M_PI - fabs(atan2(X.im, X.re));
    return mc_abs(X) * d * d / 2.0 + 2.0 * fabs(X.im) > 40.0;
}

/* Does X = 2 h cos z cross its cut (-inf, 0] along the segment z0 -> z1?
 * Sampled at 64 points (|Re z| changes by under pi, the heights are where
 * |X| >> 1, so X turns by well under a half-turn between samples). */
static int hankel_crosses(mcx h, mcx z0, mcx z1) {
    mcx Xp = mc(0.0, 0.0);
    for (int i = 0; i <= 64; i++) {
        double t = (double)i / 64.0;
        mcx z = mc(z0.re + t * (z1.re - z0.re), z0.im + t * (z1.im - z0.im));
        mcx cz = mc(cos(z.re) * cosh(z.im), -sin(z.re) * sinh(z.im));
        mcx X = mc_mul(h, cz);
        if (X.re < 0.0 && fabs(X.im) <= 1e-3 * fabs(X.re)) return 1;
        if (i > 0 && (X.re < 0.0 || Xp.re < 0.0) &&
            ((X.im < 0.0) != (Xp.im < 0.0))) return 1;
        Xp = X;
    }
    return 0;
}

/* alpha, beta with y = alpha Phi_1 + beta Phi_2 from the value and slope at
 * z1 (eval_ode there). */
static bool hankel_connect(const MathieuPlan* p, int odd, mcx z1, mcx* al, mcx* be) {
    xcx Y1, D1;
    if (!eval_ode(p, odd, 0, z1, &Y1) || !eval_ode(p, odd, 1, z1, &D1)) return false;
    if (Y1.e != 0 || D1.e != 0) return false;
    xcx P1, P2, Q1, Q2;
    if (!hankel_phi(p, p->hk_h, z1, &P1, &P2, &Q1, &Q2)) return false;
    if (P1.e != 0 || P2.e != 0 || Q1.e != 0 || Q2.e != 0) {
        /* bring to plain doubles (|X1| is moderate: the exponents are small) */
        if (labs(P1.e) > 900 || labs(P2.e) > 900 || labs(Q1.e) > 900 || labs(Q2.e) > 900)
            return false;
        P1.m = mc_scale(P1.m, ldexp(1.0, (int)P1.e)); Q1.m = mc_scale(Q1.m, ldexp(1.0, (int)Q1.e));
        P2.m = mc_scale(P2.m, ldexp(1.0, (int)P2.e)); Q2.m = mc_scale(Q2.m, ldexp(1.0, (int)Q2.e));
    }
    /* alpha P1 + beta P2 = y, alpha Q1 + beta Q2 = y' */
    mcx det = mc_sub(mc_mul(P1.m, Q2.m), mc_mul(P2.m, Q1.m));
    double dn = mc_abs(mc_mul(P1.m, Q2.m)) + mc_abs(mc_mul(P2.m, Q1.m));
    if (!(mc_abs(det) > 1e-6 * dn)) return false;
    *al = mc_div(mc_sub(mc_mul(Y1.m, Q2.m), mc_mul(P2.m, D1.m)), det);
    *be = mc_div(mc_sub(mc_mul(P1.m, D1.m), mc_mul(Y1.m, Q1.m)), det);
    return mc_finite(*al) && mc_finite(*be);
}

/* The connection coefficients are constant on any connected region where
 * Phi_1, Phi_2 are analytic, i.e. where X = 2 h cos z keeps off its cut: for
 * Im z of one sign, the band of Re z between two consecutive cut curves (for a
 * real h, |Re z - 2 pi j| < pi). Each band is connected once, at the point of
 * height y1 where X is real and positive -- there H^(1) and H^(2) are of the
 * same size, so alpha and beta are both well conditioned (at a point where one
 * Hankel function is recessive its coefficient is lost to rounding, and near
 * the cut it matters) -- and the pair is cached in the plan per (odd, sign
 * Im z, band). A point uses it when the segment from that connection point
 * does not cross the cut, and the asymptotics are usable there
 * (hankel_usable); otherwise the caller integrates. The per-point cost is the
 * asymptotic sums alone (~3 - 10 us), where the integration up to y1 cost
 * ~70 us. */
static bool eval_hankel(MathieuPlan* p, int odd, int deriv, mcx z, xcx* out) {
    if (!hankel_setup(p)) return false;
    double y1 = p->hk_y1;
    double sg = z.im > 0.0 ? 1.0 : -1.0;
    if (!(fabs(z.im) > y1) || !(fabs(z.re) < 1e6)) return false;
    mcx h = p->hk_h;
    if (!hankel_usable(h, z)) return false;
    /* the band: X real positive at Re z = x0 + 2 pi j, height y1 */
    double x0 = atan2(sg * h.im * cosh(y1), h.re * sinh(y1));
    double jd = floor((z.re - x0) / (2.0 * M_PI) + 0.5);
    int j = (int)jd;
    mcx zc = mc(x0 + 2.0 * M_PI * jd, sg * y1);
    if (hankel_crosses(h, zc, z)) return false;
    mcx al = mc(0.0, 0.0), be = mc(0.0, 0.0);
    int have = 0;
    for (int i = 0; i < 8; i++) {
        if (p->hk_conn[i].valid && p->hk_conn[i].odd == odd && p->hk_conn[i].j == j &&
            p->hk_conn[i].sg == sg) {
            if (!p->hk_conn[i].ok) return false;
            al = p->hk_conn[i].al; be = p->hk_conn[i].be; have = 1;
            break;
        }
    }
    if (!have) {
        int ok = hankel_connect(p, odd, zc, &al, &be);
        int slot = p->hk_next; p->hk_next = (p->hk_next + 1) & 7;
        p->hk_conn[slot].valid = 1; p->hk_conn[slot].ok = ok;
        p->hk_conn[slot].odd = odd; p->hk_conn[slot].j = j; p->hk_conn[slot].sg = sg;
        p->hk_conn[slot].al = al; p->hk_conn[slot].be = be;
        if (!ok) return false;
    }
    xcx P1, P2, Q1, Q2;
    if (!hankel_phi(p, h, z, &P1, &P2, &Q1, &Q2)) return false;
    xcx v = deriv ? xc_add(xc_scale(Q1, al), xc_scale(Q2, be))
                  : xc_add(xc_scale(P1, al), xc_scale(P2, be));
    if (!mc_finite(v.m)) return false;
    *out = v;
    return true;
}

/* eval_plan, then (a complex z where it declined) eval_ode. */
static bool eval_plan_x(MathieuPlan* p, int odd, int deriv, mcx z, xcx* out) {
    mcx v;
    if (eval_plan(p, odd, deriv, z, &v)) { *out = xc(v, 0); return true; }
    if (z.im == 0.0) return false;
    if (eval_hankel(p, odd, deriv, z, out)) return true;
    return eval_ode(p, odd, deriv, z, out);
}

bool sf_machine_mathieu_fn_x(int odd, int deriv, double ar, double ai, double qr,
                             double qi, double zr, double zi, double* rr, double* ri,
                             long* e2) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(qr) || !isfinite(qi) ||
        !isfinite(zr) || !isfinite(zi)) return false;
    MathieuPlan* p = get_plan(ar, ai, qr, qi);
    if (!p || p->coarse) return false;
    odd = odd ? 1 : 0;
    xcx X;
    if (!eval_plan_x(p, odd, deriv ? 1 : 0, mc(zr, zi), &X)) return false;
    mcx v = X.m;
    if (p->realpq && zi != 0.0 && zr == 0.0 && !p->q0) {
        /* Imaginary axis: the equation is real along it too, so the even
         * functions (ce, se') are N times a real there and the odd ones
         * (ce', se) N times i times a real. */
        int ik = odd ? p->imag_kind_s : p->imag_kind;
        int nreal = p->real || !ik;
        int vreal = (odd ^ (deriv ? 1 : 0)) ? !nreal : nreal;
        if (vreal) v.im = 0.0; else v.re = 0.0;
    }
    if (p->realpq && zi == 0.0) {
        /* real or purely imaginary, exactly */
        int ik = odd ? p->imag_kind_s : p->imag_kind;
        if (p->q0) {
            /* cos(sqrt(a) z), sqrt(a) sin: real; sin(sqrt(a) z), sqrt(a) cos(...)
             * for a < 0: i sinh, i cosh -- purely imaginary */
            if (odd && p->a.re < 0.0) v.re = 0.0; else v.im = 0.0;
        }
        else if (p->real) v.im = 0.0;
        else if (ik) v.re = 0.0;
        else v.im = 0.0;
    }
    /* fold the exponent in when the value is an ordinary double */
    long e = X.e;
    if (e != 0) {
        double a = fmax(fabs(v.re), fabs(v.im));
        int ex;
        frexp(a, &ex);
        if (a == 0.0 || ((long)ex + e < 1000 && (long)ex + e > -1000)) {
            v = mc(ldexp(v.re, (int)e), ldexp(v.im, (int)e));
            e = 0;
        }
    }
    *rr = v.re; *ri = v.im; *e2 = e;
    return true;
}

bool sf_machine_mathieu_fn(int odd, int deriv, double ar, double ai, double qr,
                           double qi, double zr, double zi, double* rr, double* ri) {
    long e;
    if (!sf_machine_mathieu_fn_x(odd, deriv, ar, ai, qr, qi, zr, zi, rr, ri, &e)) return false;
    return e == 0;      /* beyond the double range: the caller's extended path */
}

bool sf_machine_mathieu(int deriv, double ar, double ai, double qr, double qi,
                        double zr, double zi, double* rr, double* ri) {
    return sf_machine_mathieu_fn(0, deriv, ar, ai, qr, qi, zr, zi, rr, ri);
}

/* See sf_machine_mathieu.h. The function at a = a_r / b_r is ce_r / se_r;
 * mf = nu + 2k is the frequency of coefficient c_k (cos(mf z) / sin(mf z)).
 *   q > 0 (DLMF 28.2(vi)):  ce_{2j}(pi/2) (-1)^j > 0,  ce_{2j+1}'(pi/2) (-1)^(j+1) > 0,
 *                           se_{2j+1}(pi/2) (-1)^j > 0, se_{2j+2}'(pi/2) (-1)^(j+1) > 0;
 *   q < 0 (the same, through ce_n(z, -q) = +-ce/se_n(pi/2 - z, q), 28.2.34):
 *                           ce_r(0) > 0, se_r'(0) > 0.
 * Each is a sum over c_k of a weight; the weight returned already carries the
 * required sign, so the condition is always sum_k w(mf_k) c_k > 0. */
double sf_machine_mathieu_sign_weight(int r, int parity, int qneg, long mf) {
    if (qneg) return parity > 0 ? 1.0 : (double)mf;
    double s, t;
    if (parity > 0) {
        if (r % 2 == 0) {                     /* ce(pi/2) = sum c cos(mf pi/2) */
            s = ((mf / 2) % 2 != 0) ? -1.0 : 1.0;
            t = ((r / 2) % 2 != 0) ? -1.0 : 1.0;
            return s * t;
        }
        /* ce'(pi/2) = -sum c mf sin(mf pi/2), target (-1)^((r-1)/2 + 1) */
        s = (((mf - 1) / 2) % 2 != 0) ? -1.0 : 1.0;
        t = (((r - 1) / 2) % 2 != 0) ? 1.0 : -1.0;
        return -(double)mf * s * t;
    }
    if (r % 2 != 0) {                         /* se(pi/2) = sum c sin(mf pi/2) */
        s = (((mf - 1) / 2) % 2 != 0) ? -1.0 : 1.0;
        t = (((r - 1) / 2) % 2 != 0) ? -1.0 : 1.0;
        return s * t;
    }
    /* se'(pi/2) = sum c mf cos(mf pi/2), target (-1)^(r/2) */
    s = ((mf / 2) % 2 != 0) ? -1.0 : 1.0;
    t = ((r / 2) % 2 != 0) ? -1.0 : 1.0;
    return (double)mf * s * t;
}

double sf_machine_mathieu_plan_loss(double ar, double ai, double qr, double qi) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(qr) || !isfinite(qi)) return 0.0;
    MathieuPlan* p = get_plan(ar, ai, qr, qi);
    if (!p || p->q0) return 0.0;
    return p->loss_bits > 0.0 ? p->loss_bits : 0.0;
}

bool sf_machine_mathieu_plan_info(double ar, double ai, double qr, double qi,
                                  double* nur, double* nui, int* integer,
                                  int* parity, int* m, int* lo, int* hi, int* rindex) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(qr) || !isfinite(qi)) return false;
    MathieuPlan* p = get_plan(ar, ai, qr, qi);
    if (!p || p->q0) return false;
    *nur = p->nu.re; *nui = p->nu.im; *integer = p->integer; *parity = p->parity;
    *m = p->m; *lo = p->lo; *hi = p->lo + p->n - 1;
    *rindex = p->integer ? p->rindex : -1;
    return true;
}
