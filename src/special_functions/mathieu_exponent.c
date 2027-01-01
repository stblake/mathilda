/* Mathilda -- MathieuCharacteristicExponent[a, q], the characteristic exponent
 * nu (also written r) of Mathieu's equation
 *
 *     y'' + (a - 2 q cos 2z) y = 0:
 *
 * the Floquet solutions are e^{i nu z} P(z) with P of period pi, and
 * cos(pi nu) = y1(pi) for the even solution y1 (y1(0) = 1, y1'(0) = 0). The
 * multiplier fixes nu only up to nu -> -nu and nu -> nu + 2k; the convention
 * below picks one representative.
 *
 * CONVENTION (checked against the reference at 120+ points; see the tests).
 *
 *   q == 0           Sqrt[a] (principal), exactly: MathieuCharacteristicExponent
 *                    [x^2, 0] is Sqrt[x^2], [-4, 0] is 2 I.
 *   real a, real q   the BAND rule. With N the number of characteristic values
 *                    a_r(q), b_r(q) below a (the band of a in the stability
 *                    chart, mathieu_char.c):
 *                      N = 2r + 1   stability band (a_r, b_{r+1}): nu real in
 *                                   (r, r + 1), and MathieuCharacteristicA[nu,
 *                                   q] == a -- nu is the rotation number,
 *                                   continuous and increasing in a;
 *                      N = 2r       instability band: nu = r + i t, t > 0 for
 *                                   q > 0 and t < 0 for q < 0 (the reference's
 *                                   sign: (1, 1) -> 1 + 0.4535 I, (1, -1) ->
 *                                   1 - 0.4535 I);
 *                    at a band edge (a a characteristic value to rounding) nu is
 *                    the integer r, up to the square-root conditioning there.
 *                    The reference agrees on most points but not all: its
 *                    representative is not monotone inside one stability band
 *                    ((2, 5) -> 0.4295 where nu = 1.5705 = 2 - 0.4295 lies in
 *                    the band (1, 2); (3, 3) -> 2.3623 between 1.4195 at 2.75
 *                    and 1.8995 at 3.25), and at a large q its real part in an
 *                    instability band sometimes trails the band index by 2
 *                    ((1, 100) -> 3 + 5.104 I in band 5). Those values are
 *                    equivalent exponents (+-nu + 2k), and they fail
 *                    MathieuCharacteristicA[nu, q] == a; the band rule passes it.
 *   complex a or q   the representative (+-nu + 2k) nearest Sqrt[a], negated
 *                    when its real part is negative; a tie (Sqrt[a] an integer)
 *                    goes to the larger real part. This is the reference's
 *                    choice wherever its value is correct. (The reference is
 *                    WRONG for some complex arguments with Re q < 0: at
 *                    (-3 + I, -1) it returns 0.2995 - 1.7230 I, whose
 *                    cos(pi nu) is the conjugate of y1(pi); cos(pi nu) is even
 *                    in q, so the answer must be that of (-3 + I, 1),
 *                    0.2995 + 1.7230 I, which is what this returns.)
 *
 * METHOD. Both precisions integrate the equation over a half period with a
 * high-order Taylor method: y'' = f(z) y with f(z) = 2 q cos 2z - a entire, so
 * at each step the Taylor coefficients of y follow from those of f by the
 * convolution (n+1)(n+2) y_{n+2} = sum_j f_j y_{n-j}, with steps of h
 * sqrt(|a| + 2|q|) <= 1.5 and as many terms as the precision needs. With
 * y1, y2 the solutions (y, y')(0) = (1, 0), (0, 1), the potential even and
 * pi-periodic, and the Wronskian 1,
 *
 *     P1 = y1(pi/2) y2'(pi/2) = cos^2(pi nu / 2) = (1 + cos pi nu) / 2,
 *     P2 = -y1'(pi/2) y2(pi/2) = sin^2(pi nu / 2) = (1 - cos pi nu) / 2.
 *
 * Both are PRODUCTS, so nu is read off without the cancellation of
 * acos(y1(pi)) near cos(pi nu) = +-1 (which put t = 4.66e-4 at (4, 0.1) to
 * only ten digits): in a stability band (P1, P2 >= 0) the half-angle is
 * atan2(sqrt P2, sqrt P1); in an instability band sinh^2(pi t / 2) is -P2 (an
 * even band, cos pi nu > 1) or -P1 (an odd one). The relative error of a small
 * P is then that of y1' or y2 near its zero -- the conditioning of the problem
 * itself, not of the formula. The solutions are jointly rescaled by 2^-500 when
 * they grow, so a large q overflows nothing.
 *
 *   machine    sf_mathieu_exponent, complex doubles; the ONE helper behind the
 *              scalar path, the NDArray / packed map and Compile[].
 *   arbitrary  mathieu_exponent_acb: the same steps in arb (midpoint
 *              arithmetic, the radius dropped each step), run at two working
 *              precisions; their difference is the radius the precision ladder
 *              of flint_num_bridge.c reads.
 *
 * Memory contract: the builtin takes ownership of res but never frees it; it
 * returns NULL (unevaluated) or an owned result.
 */
#include "mathieu_exponent.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

#include "arithmetic.h"          /* is_complex, make_complex */
#include "attr.h"
#include "eval.h"
#include "expr.h"
#include "core.h"                /* tc_deadline_passed */
#include "flint_num_bridge.h"    /* flint_num_mathieu_exponent */
#include "mathieu_char.h"        /* sf_mathieu_char_count_below, sf_mathieu_char_r */
#include "numeric.h"             /* numeric_min_inexact_bits, arg_is_inexact */
#include "sf_scalar.h"           /* sf_machine_scalar_args, sf_machine_complex_result */
#include "symtab.h"
#include "../sym_names.h"
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#ifdef USE_FLINT
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/mag.h>
#include "flint_compat.h"   /* mth_arb_mid_d */
#include "mathieu_arb.h"    /* mathieu_nu_acb */
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Largest sqrt(|a| + 2|q|) the integrator accepts (about 3 10^4 steps). */
#define ME_MAX_W 2.0e4
/* Most Taylor terms per machine step (h w <= 1.5 needs ~25). */
#define ME_NMAX 64
/* Joint rescaling of the machine solutions: 2^-ME_SCALE_BITS once they pass
 * 2^ME_SCALE_BITS. */
#define ME_SCALE_BITS 500

/* ---- complex doubles (C99, no <complex.h>) ---------------------------------- */

typedef struct { double re, im; } mex;

static inline mex me_c(double re, double im) { mex z; z.re = re; z.im = im; return z; }
static inline mex me_add(mex a, mex b) { return me_c(a.re + b.re, a.im + b.im); }
static inline mex me_sub(mex a, mex b) { return me_c(a.re - b.re, a.im - b.im); }
static inline mex me_mul(mex a, mex b) {
    return me_c(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
static inline mex me_scale(mex a, double s) { return me_c(a.re * s, a.im * s); }
static inline double me_abs(mex a) { return hypot(a.re, a.im); }
static inline double me_norm1(mex a) { return fabs(a.re) + fabs(a.im); }

static mex me_sqrt(mex z) {                       /* principal branch */
    if (z.im == 0.0) {
        return z.re >= 0.0 ? me_c(sqrt(z.re), 0.0) : me_c(0.0, sqrt(-z.re));
    }
    double m = me_abs(z);
    double re = sqrt(0.5 * (m + fabs(z.re)));
    double im = 0.5 * z.im / re;
    if (z.re >= 0.0) return me_c(re, im);
    return me_c(fabs(im), z.im >= 0.0 ? re : -re);
}

/* ---- the half-period monodromy (machine) ---------------------------------- */

/* Integrate y'' = (2 q cos 2z - a) y on [0, pi/2] for y1, y2 with
 * (y, y')(0) = (1, 0), (0, 1). Writes P1 = y1 y2' and P2 = -y1' y2 at pi/2,
 * each scaled by 2^(-2 ME_SCALE_BITS sc). False when the size is out of range
 * or a step's series does not converge. */
static bool me_monodromy(mex a, mex q, mex* P1, mex* P2, int* sc_out) {
    double aq = me_abs(q);
    double w = sqrt(me_abs(a) + 2.0 * aq) + 1.0;
    if (!(w <= ME_MAX_W)) return false;
    int M = (int)ceil((M_PI / 2.0) * w / 1.5);
    if (M < 4) M = 4;
    double h = (M_PI / 2.0) / (double)M, h2 = h * h;

    /* g[j] = 2 (2h)^j / j! h^2: f_j h^(j+2) = q g[j] cs_j (j >= 1). Cut where
     * it is negligible against the j = 0 term's scale. */
    double g[ME_NMAX];
    int J = 1;
    double fscale = (me_abs(a) + 2.0 * aq + 1.0) * h2;
    g[0] = 2.0 * h2;
    for (; J < ME_NMAX; J++) {
        g[J] = g[J - 1] * 2.0 * h / (double)J;
        if (g[J] * aq < 1e-20 * fscale) { J++; break; }
    }
    if (J > ME_NMAX) J = ME_NMAX;

    mex y1 = me_c(1.0, 0.0), d1 = me_c(0.0, 0.0);
    mex y2 = me_c(0.0, 0.0), d2 = me_c(1.0, 0.0);
    int sc = 0;
    const double big = ldexp(1.0, ME_SCALE_BITS), ibig = ldexp(1.0, -ME_SCALE_BITS);
    mex F[ME_NMAX], U1[ME_NMAX + 2], U2[ME_NMAX + 2];
    for (int i = 0; i < M; i++) {
        double z0 = h * (double)i;
        double c = cos(2.0 * z0), s = sin(2.0 * z0);
        F[0] = me_c((2.0 * q.re * c - a.re) * h2, (2.0 * q.im * c - a.im) * h2);
        for (int j = 1; j < J; j++) {
            double cs;
            switch (j & 3) {
                case 0: cs = c; break;
                case 1: cs = -s; break;
                case 2: cs = -c; break;
                default: cs = s; break;
            }
            F[j] = me_scale(q, g[j] * cs);
        }
        U1[0] = y1; U1[1] = me_scale(d1, h);
        U2[0] = y2; U2[1] = me_scale(d2, h);
        mex S1 = me_add(U1[0], U1[1]), D1 = U1[1];
        mex S2 = me_add(U2[0], U2[1]), D2 = U2[1];
        double mx = fmax(fmax(me_norm1(U1[0]), me_norm1(U1[1])),
                         fmax(me_norm1(U2[0]), me_norm1(U2[1])));
        bool conv = false;
        for (int n = 0; n + 2 < ME_NMAX + 2 && n < ME_NMAX - 1; n++) {
            mex a1 = me_c(0.0, 0.0), a2 = me_c(0.0, 0.0);
            int jmax = n < J - 1 ? n : J - 1;
            for (int j = 0; j <= jmax; j++) {
                a1 = me_add(a1, me_mul(F[j], U1[n - j]));
                a2 = me_add(a2, me_mul(F[j], U2[n - j]));
            }
            double inv = 1.0 / ((double)(n + 1) * (double)(n + 2));
            U1[n + 2] = me_scale(a1, inv);
            U2[n + 2] = me_scale(a2, inv);
            S1 = me_add(S1, U1[n + 2]); D1 = me_add(D1, me_scale(U1[n + 2], (double)(n + 2)));
            S2 = me_add(S2, U2[n + 2]); D2 = me_add(D2, me_scale(U2[n + 2], (double)(n + 2)));
            double t = me_norm1(U1[n + 2]) + me_norm1(U2[n + 2]);
            double tp = me_norm1(U1[n + 1]) + me_norm1(U2[n + 1]);
            if (t > mx) mx = t;
            if (n >= 2 && (t + tp) * (double)(n + 2) <= 1e-18 * mx) { conv = true; break; }
        }
        if (!conv) return false;
        y1 = S1; d1 = me_scale(D1, 1.0 / h);
        y2 = S2; d2 = me_scale(D2, 1.0 / h);
        double m = fmax(fmax(me_norm1(y1), me_norm1(d1)), fmax(me_norm1(y2), me_norm1(d2)));
        if (!(m < big)) {
            if (!isfinite(m)) return false;
            y1 = me_scale(y1, ibig); d1 = me_scale(d1, ibig);
            y2 = me_scale(y2, ibig); d2 = me_scale(d2, ibig);
            sc++;
        }
    }
    *P1 = me_mul(y1, d2);
    mex t = me_mul(d1, y2);
    *P2 = me_c(-t.re, -t.im);
    *sc_out = sc;
    return true;
}

/* See mathieu_exponent.h: cos(pi nu) = P1 - P2 from the same half-period
 * integration, for the Mathieu-function plan (sf_machine_mathieu.c). */
bool sf_mathieu_monodromy_cos(double ar, double ai, double qr, double qi,
                              double* cre, double* cim) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(qr) || !isfinite(qi)) return false;
    mex P1, P2;
    int sc;
    if (!me_monodromy(me_c(ar, ai), me_c(qr, qi), &P1, &P2, &sc)) return false;
    mex C = me_sub(P1, P2);
    if (sc > 0) {
        /* |cos(pi nu)| ~ 2^(2 ME_SCALE_BITS sc): beyond the double range once
         * sc >= 1 carries past 2^1023 */
        int e = 2 * ME_SCALE_BITS * sc;
        if (e > 1000) return false;
        C = me_scale(C, ldexp(1.0, e));
    }
    if (!isfinite(C.re) || !isfinite(C.im)) return false;
    *cre = C.re; *cim = C.im;
    return true;
}

/* ---- the convention -------------------------------------------------------- */

/* In the instability band with real part ru (ru >= 1), is a nearer its upper
 * edge, max(a_ru, b_ru), than its lower one? Decides the side of a band edge
 * when the band count and the signs of P1, P2 disagree (a within rounding of a
 * characteristic value). */
static bool me_near_upper(double a, double q, int64_t ru) {
    double va, vb;
    if (ru > 1000000 || !sf_mathieu_char_r(0, (double)ru, q, &va) ||
        !sf_mathieu_char_r(1, (double)ru, q, &vb)) return true;
    double lo = fmin(va, vb), hi = fmax(va, vb);
    return fabs(a - hi) <= fabs(a - lo);
}

/* The band rule's integer data from the band count N and the signs of P1, P2
 * (stable: both >= 0; else the negative one names the band's parity). Sets
 * *r and *stable; *p (unstable only) 0 for an even band (P2 < 0), 1 for an
 * odd one (P1 < 0). */
static void me_band(int64_t N, int p1neg, int p2neg, double a, double q,
                    int64_t* r, bool* stable, int* p) {
    if (!p1neg && !p2neg) {
        *stable = true;
        if (N % 2 == 1) { *r = (N - 1) / 2; return; }
        int64_t ru = N / 2;          /* the count put a in an instability band */
        *r = (ru == 0) ? 0 : (me_near_upper(a, q, ru) ? ru : ru - 1);
        return;
    }
    *stable = false;
    *p = p2neg ? 0 : 1;
    if (N % 2 == 0 && (N / 2) % 2 == *p) { *r = N / 2; return; }
    if (N % 2 == 1) {
        int64_t rl = (N - 1) / 2;    /* the count put a in the band (rl, rl+1) */
        *r = (rl % 2 == *p) ? rl : rl + 1;
        return;
    }
    *r = N / 2 + 1;                  /* two edges off: not reached in practice */
}

/* The complex-argument rule: among +-nu + 2k the one nearest g = Sqrt[a]
 * (a tie to the larger real part), then negated when its real part is
 * negative (or zero with a negative imaginary part). Returns the sign s and
 * shift k with result = s nu + 2k, or -(s nu + 2k) when *neg. */
static void me_pick(mex nu, mex g, int* s, double* k, bool* neg) {
    double k1 = floor((g.re - nu.re) / 2.0 + 0.5);
    double k2 = floor((g.re + nu.re) / 2.0 + 0.5);
    mex c1 = me_c(nu.re + 2.0 * k1, nu.im);
    mex c2 = me_c(-nu.re + 2.0 * k2, -nu.im);
    double d1 = me_abs(me_sub(c1, g)), d2 = me_abs(me_sub(c2, g));
    bool take1;
    if (fabs(d1 - d2) <= 1e-12 * (1.0 + d1)) take1 = c1.re >= c2.re;
    else take1 = d1 < d2;
    mex c = take1 ? c1 : c2;
    *s = take1 ? 1 : -1;
    *k = take1 ? k1 : k2;
    *neg = c.re < 0.0 || (c.re == 0.0 && c.im < 0.0);
}

/* ---- the machine helper ------------------------------------------------------ */

bool sf_mathieu_exponent(double ar, double ai, double qr, double qi,
                         double* rr, double* ri) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(qr) || !isfinite(qi)) return false;
    mex a = me_c(ar, ai), q = me_c(qr, qi);
    if (qr == 0.0 && qi == 0.0) {
        mex s = me_sqrt(a);
        *rr = s.re; *ri = s.im;
        return true;
    }
    mex P1, P2;
    int sc;
    if (!me_monodromy(a, q, &P1, &P2, &sc)) return false;
    const double two_pi = 2.0 / M_PI;
    const double ln2s = (double)ME_SCALE_BITS * log(2.0);  /* log sqrt(2^(2 S sc)) / sc */

    if (ai == 0.0 && qi == 0.0) {
        int64_t N = sf_mathieu_char_count_below(ar, qr);
        if (N < 0) return false;
        int64_t r; bool stable; int p = 0;
        me_band(N, P1.re < 0.0, P2.re < 0.0, ar, qr, &r, &stable, &p);
        if (stable) {
            double nu0 = two_pi * atan2(sqrt(fmax(P2.re, 0.0)), sqrt(fmax(P1.re, 0.0)));
            *rr = (r % 2 == 0) ? (double)r + nu0 : (double)r + 1.0 - nu0;
            *ri = 0.0;
        } else {
            double Pn = -(p == 0 ? P2.re : P1.re);
            double t = sc == 0 ? two_pi * asinh(sqrt(Pn))
                               : two_pi * (log(2.0 * sqrt(Pn)) + (double)sc * ln2s);
            *rr = (double)r;
            *ri = qr > 0.0 ? t : -t;
        }
        return isfinite(*rr) && isfinite(*ri);
    }

    /* complex: e^{i pi nu / 2} = sqrt(P1) +- i sqrt(P2), the larger of the two
     * (no cancellation; the other sign is the equivalent -nu) */
    mex s1 = me_sqrt(P1), s2 = me_sqrt(P2);
    mex is2 = me_c(-s2.im, s2.re);
    mex E = me_add(s1, is2), E2 = me_sub(s1, is2);
    if (me_abs(E2) > me_abs(E)) E = E2;
    double L_re = log(me_abs(E)) + (double)sc * ln2s, L_im = atan2(E.im, E.re);
    mex nu = me_c(two_pi * L_im, -two_pi * L_re);      /* -i (2/pi) log E */
    int sg; double k; bool neg;
    me_pick(nu, me_sqrt(a), &sg, &k, &neg);
    mex v = me_c(sg * nu.re + 2.0 * k, sg * nu.im);
    if (neg) v = me_c(-v.re, -v.im);
    *rr = v.re; *ri = v.im;
    return isfinite(*rr) && isfinite(*ri);
}

/* ---- arbitrary precision (arb) ------------------------------------------------ */

#ifdef USE_FLINT
/* log2 of the midpoint's magnitude, rounded up to an integer; -inf for 0. The
 * midpoint, not the ball: the radius of the step size (pi is a ball) would
 * put a floor of 2^-wp under every term and the series would never look
 * converged. */
static double me_log2_abs(const acb_t x) {
    const arf_struct* re = arb_midref(acb_realref(x));
    const arf_struct* im = arb_midref(acb_imagref(x));
    double l = -HUGE_VAL;
    if (!arf_is_zero(re)) l = (double)arf_abs_bound_lt_2exp_si(re);
    if (!arf_is_zero(im)) l = fmax(l, (double)arf_abs_bound_lt_2exp_si(im));
    return l;
}

/* The arb twin of me_monodromy at working precision wp (no rescaling: arb's
 * exponents do not overflow). False when a step does not converge. */
static bool me_monodromy_acb(acb_t P1, acb_t P2, const acb_t a, const acb_t q,
                             double w, slong wp) {
    int M = (int)ceil((M_PI / 2.0) * w / 1.5);
    if (M < 4) M = 4;
    /* Room for the terms. The series of a step does not fall like (h w)^n/n!
     * from the start: where 2 q cos 2z - a is small the recurrence advances
     * through the higher f_j only, and the decay is ~3 bits a term (measured at
     * (2, 1): 2^-156 at n = 56). Twice the factorial estimate plus wp/2 covers
     * that; the convergence test below stops each step where it is done. */
    int nmax = 8;
    {
        double lg = 0.0, target = ((double)wp + 16.0) * log(2.0);
        while (lg - (double)nmax * log(1.5) < target && nmax < 100000) {
            nmax++;
            lg += log((double)nmax);
        }
        nmax = 2 * nmax + (int)(wp / 2) + 40;
    }
    acb_ptr F = _acb_vec_init(nmax), U1 = _acb_vec_init(nmax + 2), U2 = _acb_vec_init(nmax + 2);
    arb_ptr g = _arb_vec_init(nmax);
    arb_t h, h2, t, c, s, z0;
    acb_t y1, d1, y2, d2, S1, D1, S2, D2, x1, x2, tmp;
    arb_init(h); arb_init(h2); arb_init(t); arb_init(c); arb_init(s); arb_init(z0);
    acb_init(y1); acb_init(d1); acb_init(y2); acb_init(d2);
    acb_init(S1); acb_init(D1); acb_init(S2); acb_init(D2);
    acb_init(x1); acb_init(x2); acb_init(tmp);
    bool ok = true;

    arb_const_pi(h, wp);
    arb_div_ui(h, h, (ulong)(2 * M), wp);
    arb_sqr(h2, h, wp);
    /* g[j] = 2 (2h)^j / j! h^2 */
    arb_mul_2exp_si(&g[0], h2, 1);
    for (int j = 1; j < nmax; j++) {
        if ((j & 255) == 0 && tc_deadline_passed()) { ok = false; break; }
        arb_mul(&g[j], &g[j - 1], h, wp);
        arb_mul_2exp_si(&g[j], &g[j], 1);
        arb_div_ui(&g[j], &g[j], (ulong)j, wp);
    }
    acb_one(y1); acb_zero(d1); acb_zero(y2); acb_one(d2);
    for (int i = 0; i < M && ok; i++) {
        arb_mul_si(z0, h, 2 * i, wp);                 /* 2 z0 */
        arb_sin_cos(s, c, z0, wp);
        /* F[0] = (2 q c - a) h^2 */
        acb_mul_arb(&F[0], q, c, wp);
        acb_mul_2exp_si(&F[0], &F[0], 1);
        acb_sub(&F[0], &F[0], a, wp);
        acb_mul_arb(&F[0], &F[0], h2, wp);
        for (int j = 1; j < nmax; j++) {
            switch (j & 3) {
                case 0: arb_set(t, c); break;
                case 1: arb_neg(t, s); break;
                case 2: arb_neg(t, c); break;
                default: arb_set(t, s); break;
            }
            arb_mul(t, t, &g[j], wp);
            acb_mul_arb(&F[j], q, t, wp);
        }
        acb_set(&U1[0], y1); acb_mul_arb(&U1[1], d1, h, wp);
        acb_set(&U2[0], y2); acb_mul_arb(&U2[1], d2, h, wp);
        acb_add(S1, &U1[0], &U1[1], wp); acb_set(D1, &U1[1]);
        acb_add(S2, &U2[0], &U2[1], wp); acb_set(D2, &U2[1]);
        double lmax = fmax(fmax(me_log2_abs(&U1[0]), me_log2_abs(&U1[1])),
                           fmax(me_log2_abs(&U2[0]), me_log2_abs(&U2[1])));
        bool conv = false;
        int small = 0;
        for (int n = 0; n + 2 < nmax + 2 && n < nmax - 1; n++) {
            /* a TimeConstrained timeout: decline (the ladder runs
             * abort-protected, flint_num_mathieu_exponent) */
            if (tc_deadline_passed()) break;
            acb_zero(x1); acb_zero(x2);
            for (int j = 0; j <= n; j++) {
                acb_addmul(x1, &F[j], &U1[n - j], wp);
                acb_addmul(x2, &F[j], &U2[n - j], wp);
            }
            acb_div_ui(&U1[n + 2], x1, (ulong)(n + 1) * (ulong)(n + 2), wp);
            acb_div_ui(&U2[n + 2], x2, (ulong)(n + 1) * (ulong)(n + 2), wp);
            acb_add(S1, S1, &U1[n + 2], wp);
            acb_add(S2, S2, &U2[n + 2], wp);
            acb_mul_ui(tmp, &U1[n + 2], (ulong)(n + 2), wp); acb_add(D1, D1, tmp, wp);
            acb_mul_ui(tmp, &U2[n + 2], (ulong)(n + 2), wp); acb_add(D2, D2, tmp, wp);
            double l = fmax(me_log2_abs(&U1[n + 2]), me_log2_abs(&U2[n + 2]));
            if (l > lmax) lmax = l;
            if (n >= 2 && l + log2((double)(n + 2)) < lmax - (double)wp - 12.0) {
                if (++small >= 2) { conv = true; break; }
            } else {
                small = 0;
            }
        }
        if (!conv) { ok = false; break; }
        acb_get_mid(y1, S1);
        acb_get_mid(y2, S2);
        acb_div_arb(d1, D1, h, wp); acb_get_mid(d1, d1);
        acb_div_arb(d2, D2, h, wp); acb_get_mid(d2, d2);
    }
    if (ok) {
        acb_mul(P1, y1, d2, wp);
        acb_mul(P2, d1, y2, wp);
        acb_neg(P2, P2);
        ok = acb_is_finite(P1) && acb_is_finite(P2);
    }
    _acb_vec_clear(F, nmax); _acb_vec_clear(U1, nmax + 2); _acb_vec_clear(U2, nmax + 2);
    _arb_vec_clear(g, nmax);
    arb_clear(h); arb_clear(h2); arb_clear(t); arb_clear(c); arb_clear(s); arb_clear(z0);
    acb_clear(y1); acb_clear(d1); acb_clear(y2); acb_clear(d2);
    acb_clear(S1); acb_clear(D1); acb_clear(S2); acb_clear(D2);
    acb_clear(x1); acb_clear(x2); acb_clear(tmp);
    return ok;
}

/* One evaluation at working precision wp (midpoints a, q). */
static bool me_eval_acb(acb_t res, const acb_t a, const acb_t q, slong wp) {
    double ar = mth_arb_mid_d(acb_realref(a));
    double ai = mth_arb_mid_d(acb_imagref(a));
    double qr = mth_arb_mid_d(acb_realref(q));
    double qi = mth_arb_mid_d(acb_imagref(q));
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(qr) || !isfinite(qi)) return false;
    double w = sqrt(hypot(ar, ai) + 2.0 * hypot(qr, qi)) + 1.0;
    if (!(w <= ME_MAX_W)) return false;
    bool real = arb_is_zero(acb_imagref(a)) && arb_is_zero(acb_imagref(q));
    acb_t P1, P2, x, y;
    arb_t pi;
    acb_init(P1); acb_init(P2); acb_init(x); acb_init(y);
    arb_init(pi);
    bool ok = me_monodromy_acb(P1, P2, a, q, w, wp);
    arb_const_pi(pi, wp);
    if (ok && real) {
        int64_t N = sf_mathieu_char_count_below(ar, qr);
        if (N < 0) ok = false;
        if (ok) {
            int p1neg = arf_sgn(arb_midref(acb_realref(P1))) < 0;
            int p2neg = arf_sgn(arb_midref(acb_realref(P2))) < 0;
            int64_t r; bool stable; int p = 0;
            me_band(N, p1neg, p2neg, ar, qr, &r, &stable, &p);
            arb_ptr X = acb_realref(x), Y = acb_realref(y);
            if (stable) {
                /* nu0 = (2/pi) atan2(sqrt P2, sqrt P1) */
                arb_sqrtpos(Y, acb_realref(P2), wp);
                arb_sqrtpos(X, acb_realref(P1), wp);
                arb_atan2(X, Y, X, wp);
                arb_mul_2exp_si(X, X, 1);
                arb_div(X, X, pi, wp);
                if (r % 2 != 0) { arb_neg(X, X); arb_add_si(X, X, r + 1, wp); }
                else arb_add_si(X, X, r, wp);
                acb_set_arb(res, X);
            } else {
                arb_neg(Y, p == 0 ? acb_realref(P2) : acb_realref(P1));
                arb_sqrtpos(Y, Y, wp);
                arb_asinh(Y, Y, wp);
                arb_mul_2exp_si(Y, Y, 1);
                arb_div(Y, Y, pi, wp);
                if (qr < 0.0) arb_neg(Y, Y);
                arb_set_si(acb_realref(res), r);
                arb_set(acb_imagref(res), Y);
            }
        }
    } else if (ok) {
        /* e^{i pi nu / 2} = sqrt(P1) +- i sqrt(P2); nu = -i (2/pi) log of it */
        acb_t s1, s2, E, E2, g;
        acb_init(s1); acb_init(s2); acb_init(E); acb_init(E2); acb_init(g);
        acb_sqrt(s1, P1, wp);
        acb_sqrt(s2, P2, wp);
        acb_mul_onei(s2, s2);
        acb_add(E, s1, s2, wp);
        acb_sub(E2, s1, s2, wp);
        if (me_log2_abs(E2) > me_log2_abs(E)) acb_swap(E, E2);
        acb_log(x, E, wp);
        acb_div_onei(x, x);
        acb_mul_2exp_si(x, x, 1);
        acb_div_arb(x, x, pi, wp);
        mex nu = me_c(mth_arb_mid_d(acb_realref(x)),
                      mth_arb_mid_d(acb_imagref(x)));
        int sg; double k; bool neg;
        me_pick(nu, me_sqrt(me_c(ar, ai)), &sg, &k, &neg);
        if (sg < 0) acb_neg(x, x);
        acb_add_si(x, x, (slong)(2.0 * k), wp);
        if (neg) acb_neg(x, x);
        acb_set(res, x);
        ok = isfinite(nu.re) && isfinite(nu.im);
        acb_clear(s1); acb_clear(s2); acb_clear(E); acb_clear(E2); acb_clear(g);
    }
    acb_clear(P1); acb_clear(P2); acb_clear(x); acb_clear(y);
    arb_clear(pi);
    return ok && acb_is_finite(res);
}

/* The fast route: mathieu_nu_acb (the Newton refinement of mathieu_arb.c, ~1 ms
 * at 100 digits, where the Taylor integration below took 60 ms), mapped to
 * this function's convention by the machine exponent: the representative
 * s nu + 2k nearest it. Declines (0) at a characteristic value, when the
 * machine exponent is not available, or when two representatives are nearly
 * as close (a band edge) -- the integration then answers. */
static int me_fast_acb(acb_t res, const acb_t a, const acb_t q, slong prec) {
    double ar = mth_arb_mid_d(acb_realref(a)), ai = mth_arb_mid_d(acb_imagref(a));
    double qr = mth_arb_mid_d(acb_realref(q)), qi = mth_arb_mid_d(acb_imagref(q));
    double mr, mi;
    if (!sf_mathieu_exponent(ar, ai, qr, qi, &mr, &mi)) return 0;
    acb_t nu;
    acb_init(nu);
    if (!mathieu_nu_acb(nu, a, q, prec)) { acb_clear(nu); return 0; }
    double nr = mth_arb_mid_d(acb_realref(nu)), ni = mth_arb_mid_d(acb_imagref(nu));
    double best = HUGE_VAL, second = HUGE_VAL;
    int bs = 1; double bk = 0.0;
    for (int s = 1; s >= -1; s -= 2) {
        double k = floor((mr - s * nr) / 2.0 + 0.5);
        for (int dk = -1; dk <= 1; dk++) {
            double cr = s * nr + 2.0 * (k + dk), ci = s * ni;
            double d = hypot(cr - mr, ci - mi);
            if (d < best) { second = best; best = d; bs = s; bk = k + dk; }
            else if (d < second) second = d;
        }
    }
    double sc = 1.0 + hypot(mr, mi);
    if (!(best < 1e-7 * sc) || !(second > 1e-5 * sc)) { acb_clear(nu); return 0; }
    if (bs < 0) acb_neg(nu, nu);
    acb_add_si(nu, nu, (slong)(2.0 * bk), prec + 32);
    bool real = arb_is_zero(acb_imagref(a)) && arb_is_zero(acb_imagref(q));
    if (real && mi == 0.0) arb_zero(acb_imagref(nu));
    if (real && mi != 0.0) arb_set_si(acb_realref(nu), (slong)mr);   /* r + i t */
    acb_set(res, nu);
    acb_clear(nu);
    return acb_is_finite(res);
}

void mathieu_exponent_acb(acb_t res, const acb_t a_in, const acb_t q_in, slong prec) {
    acb_t a, q, v1, v2, d;
    acb_init(a); acb_init(q); acb_init(v1); acb_init(v2); acb_init(d);
    acb_get_mid(a, a_in);
    acb_get_mid(q, q_in);
    if (acb_is_zero(q)) {
        acb_sqrt(res, a, prec);
    } else if (me_fast_acb(res, a, q, prec)) {
        /* the Newton refinement of the Floquet consistency function */
    } else if (tc_deadline_passed()) {
        acb_indeterminate(res);                 /* timed out: no fallback */
    } else {
        slong wp1 = prec + 16, wp2 = prec + 48 + prec / 8;
        if (me_eval_acb(v1, a, q, wp1) && me_eval_acb(v2, a, q, wp2)) {
            mag_t m; mag_init(m);
            acb_sub(d, v2, v1, wp2);
            acb_get_mag(m, d);
            acb_set(res, v2);
            acb_add_error_mag(res, m);
            mag_clear(m);
        } else {
            acb_indeterminate(res);
        }
    }
    acb_clear(a); acb_clear(q); acb_clear(v1); acb_clear(v2); acb_clear(d);
}
#endif /* USE_FLINT */

/* ---- the builtin ------------------------------------------------------------- */

static bool me_is_exact_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}

static bool me_is_inexact_zero(const Expr* e) {
    if (e->type == EXPR_REAL) return e->data.real == 0.0;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_zero_p(e->data.mpfr) != 0;
#endif
    return false;
}

/* Demote a 53-bit arb result to machine numbers. Owns `e`. */
static Expr* me_demote(Expr* e) {
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) {
        double d = mpfr_get_d(e->data.mpfr, MPFR_RNDN);
        expr_free(e);
        return expr_new_real(d);
    }
    Expr *re, *im;
    if (is_complex(e, &re, &im) && (re->type == EXPR_MPFR || re->type == EXPR_INTEGER) &&
        im->type == EXPR_MPFR) {
        double dr = re->type == EXPR_MPFR ? mpfr_get_d(re->data.mpfr, MPFR_RNDN)
                                          : (double)re->data.integer;
        double di = mpfr_get_d(im->data.mpfr, MPFR_RNDN);
        expr_free(e);
        return make_complex(expr_new_real(dr), expr_new_real(di));
    }
#endif
    return e;
}

static long me_min_bits(const Expr* a, const Expr* b) {
    long ba = numeric_min_inexact_bits(a), bb = numeric_min_inexact_bits(b);
    long out = 0;
    if (ba > 0) out = ba;
    if (bb > 0 && (out == 0 || bb < out)) out = bb;
    return out;
}

Expr* builtin_mathieucharacteristicexponent(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* a = res->data.function.args[0];
    Expr* q = res->data.function.args[1];

    /* q == 0: y'' + a y = 0, nu = Sqrt[a] for any a (the reference keeps an
     * inexact zero: [a, 0.] is Sqrt[0. + a]). */
    if (me_is_exact_zero(q) || (me_is_inexact_zero(q) && !expr_is_numeric_quantity(a))) {
        Expr* base;
        if (me_is_exact_zero(q)) {
            base = expr_copy(a);
        } else {
            Expr* pa[2] = { expr_copy(q), expr_copy(a) };
            base = expr_new_function(expr_new_symbol(SYM_Plus), pa, 2);
        }
        Expr* half[2] = { expr_new_integer(1), expr_new_integer(2) };
        Expr* args[2] = { base, expr_new_function(expr_new_symbol(SYM_Rational), half, 2) };
        Expr* p = expr_new_function(expr_new_symbol(SYM_Power), args, 2);
        Expr* out = evaluate(p);
        expr_free(p);
        return out;
    }
    if (!expr_is_numeric_quantity(a) || !expr_is_numeric_quantity(q)) return NULL;
    long bits = me_min_bits(a, q);
    if (bits == 0) return NULL;                 /* exact (q != 0): unevaluated */

    if (bits <= 53) {
        SFMachineArgs ma;
        if (sf_machine_scalar_args(res, &ma) && ma.n == 2) {
            double rr, ri;
            if (sf_mathieu_exponent(ma.re[0], ma.im[0], ma.re[1], ma.im[1], &rr, &ri)) {
                if (!ma.any_complex && ri == 0.0) return expr_new_real(rr);
                return sf_machine_complex_result(rr, ri);
            }
        }
        /* declined (or an argument shape the machine reader does not take):
         * the ball kernel at 53 bits, demoted */
        Expr* v = flint_num_mathieu_exponent(a, q);
        return v ? me_demote(v) : NULL;
    }
    return flint_num_mathieu_exponent(a, q);
}

void mathieu_exponent_init(void) {
    symtab_add_builtin("MathieuCharacteristicExponent", builtin_mathieucharacteristicexponent);
    symtab_get_def("MathieuCharacteristicExponent")->attributes |=
        ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED;
    symtab_set_docstring("MathieuCharacteristicExponent",
        "MathieuCharacteristicExponent[a, q]\n"
        "\tThe characteristic exponent nu of Mathieu's equation\n"
        "\ty'' + (a - 2 q cos 2z) y = 0: the Floquet solutions are e^(i nu z) P(z),\n"
        "\tP of period Pi, and Cos[Pi nu] = y(Pi) for the even solution with\n"
        "\ty(0) = 1. q = 0 gives Sqrt[a]. For real a, q: real nu in (r, r+1) in a\n"
        "\tstability band, with MathieuCharacteristicA[nu, q] == a; r + I t in an\n"
        "\tinstability band, Sign[t] = Sign[q]. Complex a or q: the equivalent\n"
        "\texponent nearest Sqrt[a], with Re >= 0. Machine or arbitrary precision.");
}
