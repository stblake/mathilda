/* Mathilda -- Cyclotomic[n, x], the n-th cyclotomic polynomial Phi_n(x).
 *
 *   Phi_n(x) = Prod_{1 <= k <= n, gcd(k, n) = 1} (x - e^(2 Pi i k/n)),
 *
 * the monic integer polynomial of degree EulerPhi[n] whose roots are the
 * primitive n-th roots of unity. Phi_0 = 1, as in the reference.
 *
 * Every evaluation rests on two identities. With m = rad(n) the squarefree
 * kernel of n (the product of its distinct primes) and e = n/m,
 *
 *   (1)  Phi_n(x) = Phi_m(x^e),
 *   (2)  Phi_m(y) = Prod_{d | m} (y^d - 1)^mu(m/d)     (Moebius inversion of
 *                                                       y^m - 1 = Prod Phi_d).
 *
 * (1) means only Phi_m is ever expanded: Cyclotomic[2^62, x] is 1 + x^(2^61)
 * from the two coefficients of Phi_2. (2) has only 2^k factors for m with k
 * prime factors, so it evaluates Phi_n at a NUMBER without expanding anything.
 *
 * The argument shapes:
 *
 *   symbolic x       the expanded polynomial, as Sum c_i x^(e i). The dense
 *                    coefficients of Phi_m come from (2) as a truncated power
 *                    series: for m > 1, Prod (1 - x^d)^mu(m/d) is the same
 *                    product (the signs cancel since Sum_{d|m} mu(d) = 0), and
 *                    each factor is one O(deg) sweep -- multiplying by 1 - x^d
 *                    or dividing by it. Only half the coefficients are swept
 *                    (Phi_m is palindromic for m > 1). The sweeps run in Gray-
 *                    code order of the divisors, so a multiplication and a
 *                    division alternate and the intermediate coefficients stay
 *                    small; they run in int64 with overflow checks and redo in
 *                    GMP only if one overflows. The polynomial in x is returned
 *                    for the evaluator to canonicalise, so a compound x (x + y,
 *                    Sin[y], an Interval) evaluates exactly as substitution
 *                    into the polynomial does in the reference.
 *   exact rational   (2) homogenised: with x^e = A/B, Phi_n(x) = H / B^phi(m)
 *   or integer x     where H = Prod (A^d - B^d)^mu(m/d) is an exact GMP
 *                    product and quotient. 2^k big multiplications instead of
 *                    a degree-phi(n) Horner pass.
 *   machine x        (2) in scaled doubles (a mantissa and a separate binary
 *   (real/complex)   exponent), so no intermediate overflows; each factor
 *                    y^d - 1 is computed by exact-tracking repeated squaring,
 *                    and through expm1(d log y) where y^d is inexact and close
 *                    to 1 (no cancellation). Small integer-valued inputs are
 *                    therefore exact (Cyclotomic[6, 2.] is 3.). Shared with the
 *                    packed/NDArray kernel and Compile[] (cyclotomic.h), so the
 *                    surfaces agree bit for bit. A real value outside the
 *                    normal double range is the same product in 53-bit MPFR
 *                    (the machine-number policy: Cyclotomic[7, 1.*^100] is an
 *                    MPFR 1.*^600). A complex one, or a complex root of unity
 *                    (a 0/0 factor), declines to the Horner pass below.
 *   MPFR real x      (2) in MPFR at x's precision plus guard bits, every
 *                    factor through expm1/log1p: 2^k operations at any degree.
 *   other numbers    (an exact complex, an MPFR complex): Horner over the
 *                    dense coefficients in the evaluator's arithmetic.
 *
 * Messages: an n that is a numeric quantity but not a non-negative machine
 * integer (-1, 1/2, 2., I, Pi, 10^20) draws Cyclotomic::intnm and stays
 * unevaluated; a symbolic n stays unevaluated silently. The argument count is
 * checked by the arity table (Cyclotomic::argr / ::argrx).
 *
 * Attributes: Listable, Protected (the reference's; no NumericFunction).
 */
#include "cyclotomic.h"
#include "numbertheory.h"
#include "numbertheory_internal.h"   /* df_factor_mpz, rational_like_to_mpz_pair */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <gmp.h>

#include "arithmetic.h"      /* is_complex, make_complex, make_rational_mpz, is_rational_like */
#include "attr.h"
#include "checked_alloc.h"   /* mth_alloc_ok, mth_nomem_abort, mth_exact_result_bits_ok */
#include "checked_int.h"     /* ci_add_i64 / ci_sub_i64 */
#include "common.h"          /* expr_is_number_atom */
#include "core.h"            /* tc_deadline_passed, tc_note_deadline */
#include "eval.h"            /* eval_and_free */
#include "expr.h"
#include "message.h"         /* mth_message: the Quiet/Check funnel */
#include "ndinteger.h"       /* ndint_factor_i64 */
#include "numeric.h"         /* expr_is_numeric_quantity */
#include "print.h"           /* expr_to_string_outputform */
#include "sym_names.h"
#include "symtab.h"

#ifdef MATHILDA_THREADS
#include <pthread.h>
#endif

#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* ------------------------------------------------------------------ */
/* The factorisation of n                                              */
/* ------------------------------------------------------------------ */

/* 2*3*5*...*53 > 2^63, so an int64 n has at most 15 distinct primes. */
#define CYC_MAX_PRIMES 16

/* n = rad * e with rad = p[0] ... p[k-1] squarefree; phi_m = EulerPhi[rad]. */
typedef struct {
    int64_t  n;
    int      k;
    uint64_t p[CYC_MAX_PRIMES];
    uint64_t rad;
    uint64_t e;
    uint64_t phi_m;
} CycFac;

/* Fill the derived fields from n and the distinct primes. */
static void cyc_fac_finish(CycFac* F) {
    F->rad = 1; F->phi_m = 1;
    for (int i = 0; i < F->k; i++) { F->rad *= F->p[i]; F->phi_m *= F->p[i] - 1; }
    F->e = (uint64_t)F->n / F->rad;
}

/* Trial division (ndint_factor_i64: n <= 10^12). */
static bool cyc_factor_trial(int64_t n, CycFac* F) {
    F->n = n; F->k = 0;
    if (n > 1) {
        int64_t p[NDINT_MAX_FACTORS]; int ex[NDINT_MAX_FACTORS]; int np = 0;
        if (!ndint_factor_i64(n, p, ex, &np) || np > CYC_MAX_PRIMES) return false;
        for (int i = 0; i < np; i++) F->p[i] = (uint64_t)p[i];
        F->k = np;
    }
    cyc_fac_finish(F);
    return true;
}

/* The machine factoriser shared by every element of a buffer: a buffer
 * Cyclotomic[n, v] factors the same n once per element, so an n large enough
 * for trial division to cost more than the evaluation itself is remembered.
 * One entry, under a mutex (the kernel maps run on worker threads). */
#define CYC_CACHE_FROM ((int64_t)1 << 24)
#ifdef MATHILDA_THREADS
static pthread_mutex_t g_cyc_lock = PTHREAD_MUTEX_INITIALIZER;
#define CYC_LOCK()   pthread_mutex_lock(&g_cyc_lock)
#define CYC_UNLOCK() pthread_mutex_unlock(&g_cyc_lock)
#else
#define CYC_LOCK()   ((void)0)
#define CYC_UNLOCK() ((void)0)
#endif
static CycFac g_cyc_cache;
static bool   g_cyc_cache_ok = false;

static bool cyc_factor_machine(int64_t n, CycFac* F) {
    if (n < 1) return false;
    if (n < CYC_CACHE_FROM) return cyc_factor_trial(n, F);
    bool hit = false;
    CYC_LOCK();
    if (g_cyc_cache_ok && g_cyc_cache.n == n) { *F = g_cyc_cache; hit = true; }
    CYC_UNLOCK();
    if (hit) return true;
    if (!cyc_factor_trial(n, F)) return false;
    CYC_LOCK();
    g_cyc_cache = *F; g_cyc_cache_ok = true;
    CYC_UNLOCK();
    return true;
}

/* Any int64 n >= 1: the machine factoriser, else FactorInteger's cascade. */
static bool cyc_factor_any(int64_t n, CycFac* F) {
    if (cyc_factor_machine(n, F)) return true;
    mpz_t m; mpz_init(m); mth_mpz_set_i64(m, n);
    mpz_t* primes = NULL; unsigned long* exps = NULL; size_t np = 0;
    bool ok = df_factor_mpz(m, &primes, &exps, &np) && np <= CYC_MAX_PRIMES;
    if (ok) {
        F->n = n; F->k = (int)np;
        for (size_t i = 0; i < np; i++) F->p[i] = mth_mpz_get_u64(primes[i]);
        cyc_fac_finish(F);
    }
    if (primes) { for (size_t i = 0; i < np; i++) mpz_clear(primes[i]); free(primes); }
    free(exps);
    mpz_clear(m);
    return ok;
}

/* The squarefree divisor of rad indexed by the bit mask `g` over p[], and the
 * Moebius sign mu(rad/d) = (-1)^(k - popcount(g)). */
static uint64_t cyc_divisor(const CycFac* F, unsigned g, int* mu) {
    uint64_t d = 1; int bits = 0;
    for (int i = 0; i < F->k; i++)
        if (g & (1u << i)) { d *= F->p[i]; bits++; }
    *mu = ((F->k - bits) & 1) ? -1 : 1;
    return d;
}

/* Phi_n(1): 0 for n = 1, p for a prime power p^j, else 1. */
static int64_t cyc_at_one(const CycFac* F) {
    if (F->n == 1) return 0;
    return F->k == 1 ? (int64_t)F->p[0] : 1;
}

/* Phi_n(-1) = Phi_m((-1)^e). For e even that is Phi_m(1) (m even: 2 for
 * m = 2, else 1). For e odd it is Phi_m(-1) with m squarefree: -2 for m = 1,
 * 0 for m = 2, 1 for odd m > 1, and Phi_{m'}(1) for m = 2 m' (m' odd > 1). */
static int64_t cyc_at_minus_one(const CycFac* F) {
    if (F->n == 1) return -2;
    if ((F->e & 1) == 0) return F->k == 1 ? 2 : 1;
    if (F->rad == 2) return 0;
    if (F->rad & 1) return 1;
    if (F->k == 2) return (int64_t)(F->p[0] == 2 ? F->p[1] : F->p[0]);
    return 1;
}

/* ------------------------------------------------------------------ */
/* Machine evaluation: (2) in scaled doubles                           */
/* ------------------------------------------------------------------ */

/* value = m 2^e, with |m| in [1/2, 1) (or m = 0). */
typedef struct { double m; int64_t e; } Sd;

static Sd sd_of(double v, int64_t e) {
    int ex = 0;
    Sd r;
    r.m = frexp(v, &ex);
    r.e = (v == 0.0) ? 0 : e + ex;
    return r;
}
static Sd sd_mul(Sd a, Sd b) { return sd_of(a.m * b.m, a.e + b.e); }
static Sd sd_div(Sd a, Sd b) { return sd_of(a.m / b.m, a.e - b.e); }

/* Past this binary exponent a power is beyond every double result: the final
 * value has exponent >= phi(n)/n of the largest factor's, and phi(n)/n > 1/16
 * for every int64 n. */
#define CYC_HUGE_EXP ((int64_t)1 << 40)

/* |x|^D (x != 0) by repeated squaring on scaled mantissas. *exact says every
 * product was exact (fma residual 0). *huge = +1 / -1 when the exponent runs
 * past +-CYC_HUGE_EXP (the value is then not computed). */
static Sd sd_pow(double ax, uint64_t D, bool* exact, int* huge) {
    Sd base = sd_of(ax, 0), acc = sd_of(1.0, 0);
    *exact = true; *huge = 0;
    while (D) {
        if (D & 1) {
            double pr = acc.m * base.m;
            if (fma(acc.m, base.m, -pr) != 0.0) *exact = false;
            acc = sd_of(pr, acc.e + base.e);
        }
        D >>= 1;
        if (!D) break;
        /* The top bit of D is still to come, so a base past the bound makes
         * the result past it too. */
        if (base.e > CYC_HUGE_EXP || base.e < -CYC_HUGE_EXP) { *huge = base.e > 0 ? 1 : -1; return acc; }
        double sq = base.m * base.m;
        if (fma(base.m, base.m, -sq) != 0.0) *exact = false;
        base = sd_of(sq, 2 * base.e);
    }
    if (acc.e > CYC_HUGE_EXP || acc.e < -CYC_HUGE_EXP) *huge = acc.e > 0 ? 1 : -1;
    return acc;
}

/* x^D - 1 for a finite real x != 0, +-1. False only past CYC_HUGE_EXP upward
 * (the whole value overflows). */
static bool cyc_factor_r(double x, uint64_t D, Sd* f) {
    double ax = fabs(x);
    bool neg = (x < 0.0) && (D & 1);
    bool exact; int huge;
    Sd p = sd_pow(ax, D, &exact, &huge);
    if (huge > 0) return false;
    if (huge < 0 || p.e < -1100) { *f = sd_of(-1.0, 0); return true; }   /* x^D ~ 0 */
    if (p.e > 1100) { *f = sd_of(neg ? -p.m : p.m, p.e); return true; }  /* -1 ~ 0 */
    double pv = ldexp(p.m, (int)p.e);
    if (neg) pv = -pv;
    double diff = pv - 1.0;
    /* Cancellation: x^D inexact and within 1/2 of 1. Then 1/2 < |x| < 3/2, so
     * |x| - 1 is exact and expm1(D log|x|) has no cancellation. */
    if (!exact && D > 1 && fabs(diff) < 0.5)
        diff = expm1((double)D * log1p(ax - 1.0));
    *f = sd_of(diff, 0);
    return true;
}

/* Phi_n(x) at a machine real x, given the factorisation of n >= 1. */
static bool cyc_eval_r(const CycFac* F, double x, double* out) {
    if (!isfinite(x)) return false;
    if (x == 1.0)  { *out = (double)cyc_at_one(F); return true; }
    if (x == -1.0) { *out = (double)cyc_at_minus_one(F); return true; }
    if (x == 0.0)  { *out = F->n == 1 ? -1.0 : 1.0; return true; }
    Sd num = sd_of(1.0, 0), den = sd_of(1.0, 0);
    for (unsigned i = 0; i < (1u << F->k); i++) {
        int mu; uint64_t d = cyc_divisor(F, i ^ (i >> 1), &mu);
        Sd f;
        if (!cyc_factor_r(x, d * F->e, &f)) return false;
        if (mu > 0) num = sd_mul(num, f); else den = sd_mul(den, f);
    }
    Sd r = sd_div(num, den);
    if (r.m == 0.0 || r.e > DBL_MAX_EXP || r.e < DBL_MIN_EXP) return false;
    double v = ldexp(r.m, (int)r.e);
    if (!isfinite(v) || fabs(v) < DBL_MIN) return false;
    *out = v;
    return true;
}

/* Complex scaled: (re + i im) 2^e with max(|re|, |im|) in [1/2, 1). */
typedef struct { double re, im; int64_t e; } Sc;

static Sc sc_of(double re, double im, int64_t e) {
    Sc r;
    double a = fabs(re) > fabs(im) ? fabs(re) : fabs(im);
    if (a == 0.0) { r.re = r.im = 0.0; r.e = 0; return r; }
    int ex = 0;
    (void)frexp(a, &ex);
    r.re = ldexp(re, -ex); r.im = ldexp(im, -ex); r.e = e + ex;
    return r;
}
static Sc sc_mul(Sc a, Sc b) {
    return sc_of(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re, a.e + b.e);
}
/* (a/b): mantissas are at most 1 and b's largest part >= 1/2, so |b|^2 is in
 * [1/4, 2] and nothing under- or overflows. */
static Sc sc_div(Sc a, Sc b) {
    double q = b.re * b.re + b.im * b.im;
    return sc_of((a.re * b.re + a.im * b.im) / q, (a.im * b.re - a.re * b.im) / q, a.e - b.e);
}

/* z^D - 1 for finite complex z != 0. False past CYC_HUGE_EXP upward, or for an
 * exact zero factor (z a D-th root of unity, as far as doubles can tell). */
static bool cyc_factor_c(double zr, double zi, uint64_t D, Sc* f) {
    Sc base = sc_of(zr, zi, 0), acc = sc_of(1.0, 0.0, 0);
    uint64_t k = D;
    while (k) {
        if (k & 1) acc = sc_mul(acc, base);
        k >>= 1;
        if (!k) break;
        if (base.e > CYC_HUGE_EXP || base.e < -CYC_HUGE_EXP) {
            if (base.e > 0) return false;
            *f = sc_of(-1.0, 0.0, 0); return true;
        }
        base = sc_mul(base, base);
    }
    if (acc.e > 1100) {
        if (acc.e > CYC_HUGE_EXP) return false;
        *f = acc; return true;                     /* -1 ~ 0 */
    }
    if (acc.e < -1100) { *f = sc_of(-1.0, 0.0, 0); return true; }
    double pr = ldexp(acc.re, (int)acc.e), pi = ldexp(acc.im, (int)acc.e);
    if (pr == 1.0 && pi == 0.0) return false;      /* 0/0 in (2) */
    double dr = pr - 1.0, di = pi;
    if (D > 1 && hypot(dr, di) < 0.5) {
        /* z^D within 1/2 of 1: expm1(D Log z), Log z = log|z| + i Arg z with
         * log|z| = log1p(|z|^2 - 1)/2 and |z|^2 - 1 by fused operations. */
        double t = fma(zi, zi, fma(zr, zr, -1.0));
        double a = (double)D * 0.5 * log1p(t);
        double b = (double)D * atan2(zi, zr);
        double em = expm1(a), hb = sin(0.5 * b);
        dr = em * cos(b) - 2.0 * hb * hb;
        di = (em + 1.0) * sin(b);
        if (dr == 0.0 && di == 0.0) return false;
    }
    *f = sc_of(dr, di, 0);
    return true;
}

/* Phi_n(z) at a machine complex z = zr + i zi (zi != 0), given n's factors. */
static bool cyc_eval_c(const CycFac* F, double zr, double zi, double* rr, double* ri) {
    if (!isfinite(zr) || !isfinite(zi)) return false;
    Sc num = sc_of(1.0, 0.0, 0), den = sc_of(1.0, 0.0, 0);
    for (unsigned i = 0; i < (1u << F->k); i++) {
        int mu; uint64_t d = cyc_divisor(F, i ^ (i >> 1), &mu);
        Sc f;
        if (!cyc_factor_c(zr, zi, d * F->e, &f)) return false;
        if (mu > 0) num = sc_mul(num, f); else den = sc_mul(den, f);
    }
    Sc r = sc_div(num, den);
    if (r.e > DBL_MAX_EXP || r.e < DBL_MIN_EXP) return false;
    double vr = ldexp(r.re, (int)r.e), vi = ldexp(r.im, (int)r.e);
    if (!isfinite(vr) || !isfinite(vi)) return false;
    /* the machine-number policy: no subnormal part (an exact 0 is a value) */
    if ((vr != 0.0 && fabs(vr) < DBL_MIN) || (vi != 0.0 && fabs(vi) < DBL_MIN)) return false;
    if (vr == 0.0 && vi == 0.0) return false;
    *rr = vr; *ri = vi;
    return true;
}

#ifdef USE_MPFR
/* Phi_n(x) by the product (2) in MPFR, for a real x != 0, +-1 given as an
 * MPFR value, rounded to `prec` bits. Every factor goes through
 * expm1(D log1p(|x| - 1)), so nothing cancels (a negative x with D odd is
 * -(expm1(..) + 2)); the guard bits cover the exponent D log|x|, whose
 * absolute error is the factor's relative one. 2^k MPFR operations however
 * large the degree. False past MPFR's own exponent range. */
static bool cyc_mpfr_core(const CycFac* F, mpfr_srcptr x, mpfr_prec_t prec, mpfr_ptr out) {
    if (!mpfr_number_p(x) || mpfr_zero_p(x) || mpfr_cmpabs_ui(x, 1) == 0) return false;
    int nbits = 0;
    for (uint64_t t = (uint64_t)F->n; t; t >>= 1) nbits++;
    const mpfr_prec_t P = prec + 64 + nbits;
    bool neg = mpfr_sgn(x) < 0;
    mpfr_t num, den, lx, f, Dm;
    mpfr_inits2(P, num, den, lx, f, Dm, (mpfr_ptr)0);
    mpfr_set_ui(num, 1, MPFR_RNDN); mpfr_set_ui(den, 1, MPFR_RNDN);
    mpfr_abs(lx, x, MPFR_RNDN);
    mpfr_sub_ui(lx, lx, 1, MPFR_RNDN);
    mpfr_log1p(lx, lx, MPFR_RNDN);                         /* log|x| */
    for (unsigned i = 0; i < (1u << F->k); i++) {
        int mu; uint64_t D = cyc_divisor(F, i, &mu) * F->e;
        mth_mpfr_set_u64(Dm, D, MPFR_RNDN);
        mpfr_mul(f, Dm, lx, MPFR_RNDN);
        mpfr_expm1(f, f, MPFR_RNDN);                        /* |x|^D - 1 */
        if (neg && (D & 1)) { mpfr_add_ui(f, f, 2, MPFR_RNDN); mpfr_neg(f, f, MPFR_RNDN); }
        if (mu > 0) mpfr_mul(num, num, f, MPFR_RNDN); else mpfr_mul(den, den, f, MPFR_RNDN);
    }
    mpfr_div(num, num, den, MPFR_RNDN);
    bool ok = mpfr_number_p(num) && !mpfr_zero_p(num);
    if (ok) { mpfr_set_prec(out, prec); mpfr_set(out, num, MPFR_RNDN); }
    mpfr_clears(num, den, lx, f, Dm, (mpfr_ptr)0);
    return ok;
}

/* The machine-number policy: a machine x whose value is not a normal double
 * (an overflow, Cyclotomic[7, 1.*^100]; an underflow) is a 53-bit MPFR. */
static Expr* cyc_mpfr_machine(const CycFac* F, double x) {
    if (!isfinite(x)) return NULL;
    mpfr_t xm, r;
    mpfr_init2(xm, 53); mpfr_init2(r, 53);
    mpfr_set_d(xm, x, MPFR_RNDN);
    Expr* out = NULL;
    if (cyc_mpfr_core(F, xm, 53, r)) {
        double v = mpfr_get_d(r, MPFR_RNDN);
        if (isfinite(v) && fabs(v) >= DBL_MIN) out = expr_new_real(v);
        else { out = expr_new_mpfr_move(r); mpfr_init2(r, 53); }
    }
    mpfr_clear(r); mpfr_clear(xm);
    return out;
}

/* An arbitrary-precision real x: the result at x's precision. */
static Expr* cyc_mpfr_value(const CycFac* F, const Expr* x) {
    mpfr_t r;
    mpfr_init2(r, mpfr_get_prec(x->data.mpfr));
    if (!cyc_mpfr_core(F, x->data.mpfr, mpfr_get_prec(x->data.mpfr), r)) { mpfr_clear(r); return NULL; }
    return expr_new_mpfr_move(r);
}
#endif

bool cyclo_machine_r(int64_t n, double x, double* out) {
    if (n < 0) return false;
    if (n == 0) { *out = 1.0; return true; }
    CycFac F;
    if (!cyc_factor_machine(n, &F)) return false;
    return cyc_eval_r(&F, x, out);
}

bool cyclo_machine_c(int64_t n, double xr, double xi, double* rr, double* ri) {
    if (xi == 0.0) {
        double v;
        if (!cyclo_machine_r(n, xr, &v)) return false;
        *rr = v; *ri = 0.0;
        return true;
    }
    if (n < 0) return false;
    if (n == 0) { *rr = 1.0; *ri = 0.0; return true; }
    CycFac F;
    if (!cyc_factor_machine(n, &F)) return false;
    return cyc_eval_c(&F, xr, xi, rr, ri);
}

/* ------------------------------------------------------------------ */
/* Exact evaluation at a rational: (2) homogenised, in GMP             */
/* ------------------------------------------------------------------ */

/* Sum over the divisors with mu(m/d) = +1 of e d: the degree of the numerator
 * product in (2), which bounds the size of every intermediate. */
static double cyc_numerator_degree(const CycFac* F) {
    double s = 0.0;
    for (unsigned g = 0; g < (1u << F->k); g++) {
        int mu; uint64_t d = cyc_divisor(F, g, &mu);
        if (mu > 0) s += (double)d * (double)F->e;
    }
    return s;
}

/* Phi_n(a/b) for b > 0, gcd(a, b) = 1 and a/b not in {0, 1, -1}: h / b^phi(n)
 * with h = Prod (A^d - B^d)^mu(m/d), A = a^e, B = b^e. `bits_per_unit` is
 * log2(max(|a|, b)) + 1 (>= 2), and the caller has checked that the numerator
 * product fits the exact-result cap, so every exponent fits an unsigned long.
 * Writes h into `h` and b^phi(n) into `bd` (left at 1 when b = 1). */
static void cyc_exact_hom(const CycFac* F, const mpz_t a, const mpz_t b, mpz_t h, mpz_t bd) {
    mpz_t A, B, num, den, t, u;
    mpz_inits(A, B, num, den, t, u, NULL);
    unsigned long e = (unsigned long)F->e;
    mpz_pow_ui(A, a, e);
    mpz_pow_ui(B, b, e);
    bool b_one = mpz_cmp_ui(b, 1) == 0;
    mpz_set_ui(num, 1); mpz_set_ui(den, 1);
    for (unsigned i = 0; i < (1u << F->k); i++) {
        int mu; unsigned long d = (unsigned long)cyc_divisor(F, i, &mu);
        mpz_pow_ui(t, A, d);
        if (b_one) mpz_sub_ui(t, t, 1);
        else { mpz_pow_ui(u, B, d); mpz_sub(t, t, u); }
        if (mu > 0) mpz_mul(num, num, t); else mpz_mul(den, den, t);
    }
    mpz_divexact(h, num, den);
    if (b_one) mpz_set_ui(bd, 1);
    else mpz_pow_ui(bd, B, (unsigned long)F->phi_m);
    mpz_clears(A, B, num, den, t, u, NULL);
}

/* Whether the exact evaluation at a/b is within the exact-result cap; also the
 * cost bound for the int64 kernel arm (`limit_bits` > 0 overrides the cap). */
static bool cyc_exact_size_ok(const CycFac* F, const mpz_t a, const mpz_t b, double limit_bits) {
    size_t la = mpz_sizeinbase(a, 2), lb = mpz_sizeinbase(b, 2);
    double unit = (double)(la > lb ? la : lb) + 1.0;
    double bits = cyc_numerator_degree(F) * unit;
    if (limit_bits > 0.0) return bits <= limit_bits;
    return mth_exact_result_bits_ok(bits);
}

bool cyclo_exact_i64(int64_t n, int64_t x, int64_t* out) {
    if (n < 0) return false;
    if (n == 0) { *out = 1; return true; }
    CycFac F;
    if (!cyc_factor_machine(n, &F)) return false;
    if (x == 1)  { *out = cyc_at_one(&F); return true; }
    if (x == -1) { *out = cyc_at_minus_one(&F); return true; }
    if (x == 0)  { *out = n == 1 ? -1 : 1; return true; }
    /* |Phi_n(x)| >= (|x| - 1)^phi(n) (every root is on the unit circle), so a
     * value that cannot fit is ruled out before any arithmetic. */
    double ax = fabs((double)x), phi = (double)F.phi_m * (double)F.e;
    if (ax >= 3.0 && phi * log2(ax - 1.0) >= 63.0) return false;
    mpz_t a, b, h, bd;
    mpz_init(a); mpz_init_set_ui(b, 1); mpz_init(h); mpz_init(bd);
    mth_mpz_set_i64(a, x);
    bool ok = cyc_exact_size_ok(&F, a, b, 8192.0);
    if (ok) {
        cyc_exact_hom(&F, a, b, h, bd);
        ok = mpz_sizeinbase(h, 2) <= 62;      /* |h| < 2^62: fits an int64 */
        if (ok) {
            /* not mpz_get_si: it returns a long, 32 bits on LLP64 */
            uint64_t mag = mth_mpz_get_u64(h);
            *out = mpz_sgn(h) < 0 ? -(int64_t)mag : (int64_t)mag;
        }
    }
    mpz_clear(a); mpz_clear(b); mpz_clear(h); mpz_clear(bd);
    return ok;
}

/* ------------------------------------------------------------------ */
/* The dense coefficients of Phi_m (m squarefree)                      */
/* ------------------------------------------------------------------ */

/* c[0..h] of Phi_m, h = phi(m)/2 for m > 1 (the rest by symmetry), as int64
 * or, after an overflow, mpz. */
typedef struct {
    int64_t  deg;      /* phi(m) */
    int64_t  h;        /* last stored index */
    int64_t* c64;      /* NULL when cz is used */
    mpz_t*   cz;
} CycPoly;

static void cyc_poly_free(CycPoly* P) {
    free(P->c64);
    if (P->cz) { for (int64_t i = 0; i <= P->h; i++) mpz_clear(P->cz[i]); free(P->cz); }
    P->c64 = NULL; P->cz = NULL;
}

/* Coefficient i (0 <= i <= deg) as a fresh Integer, and whether it is zero. */
static int64_t cyc_poly_index(const CycPoly* P, int64_t i) { return i <= P->h ? i : P->deg - i; }
static bool cyc_poly_is_zero(const CycPoly* P, int64_t i) {
    int64_t j = cyc_poly_index(P, i);
    return P->c64 ? P->c64[j] == 0 : mpz_sgn(P->cz[j]) == 0;
}
static Expr* cyc_poly_coeff(const CycPoly* P, int64_t i) {
    int64_t j = cyc_poly_index(P, i);
    if (P->c64) return expr_new_integer(P->c64[j]);
    return expr_bigint_normalize(expr_new_bigint_from_mpz(P->cz[j]));
}

/* One truncated-series sweep of (1 - x^d)^mu over a[0..h], int64-checked.
 * False on overflow (a[] is then garbage). */
static bool cyc_sweep_i64(int64_t* a, int64_t h, int64_t d, int mu) {
    if (mu > 0) {
        for (int64_t j = h; j >= d; j--)
            if (ci_sub_i64(a[j], a[j - d], &a[j])) return false;
    } else {
        for (int64_t j = d; j <= h; j++)
            if (ci_add_i64(a[j], a[j - d], &a[j])) return false;
    }
    return true;
}
static void cyc_sweep_mpz(mpz_t* a, int64_t h, int64_t d, int mu) {
    if (mu > 0) { for (int64_t j = h; j >= d; j--) mpz_sub(a[j], a[j], a[j - d]); }
    else        { for (int64_t j = d; j <= h; j++) mpz_add(a[j], a[j], a[j - d]); }
}

/* Build Phi_rad's coefficients. Returns 1 on success, 0 on a TimeConstrained
 * deadline (already noted), -1 when the size cannot be allocated. */
static int cyc_poly_build(const CycFac* F, CycPoly* P) {
    memset(P, 0, sizeof *P);
    P->deg = (int64_t)F->phi_m;
    if (F->rad == 1) {                       /* Phi_1 = x - 1: not palindromic */
        P->h = 1;
        P->c64 = (int64_t*)malloc(2 * sizeof(int64_t));
        if (!P->c64) return -1;
        P->c64[0] = -1; P->c64[1] = 1;
        return 1;
    }
    P->h = P->deg / 2;
    int64_t len = P->h + 1;
    if (!mth_alloc_ok(len, sizeof(int64_t), NULL)) return -1;
    P->c64 = (int64_t*)calloc((size_t)len, sizeof(int64_t));
    if (!P->c64) return -1;
    P->c64[0] = 1;
    bool ok = true;
    for (unsigned i = 0; i < (1u << F->k) && ok; i++) {
        int mu; uint64_t d = cyc_divisor(F, i ^ (i >> 1), &mu);
        if (d > (uint64_t)P->h) continue;    /* (1 - x^d)^+-1 = 1 mod x^(h+1) */
        if (tc_deadline_passed()) { tc_note_deadline(); cyc_poly_free(P); return 0; }
        ok = cyc_sweep_i64(P->c64, P->h, (int64_t)d, mu);
    }
    if (ok) return 1;
    /* An intermediate overflowed int64: redo the sweeps in GMP. */
    free(P->c64); P->c64 = NULL;
    if (!mth_alloc_ok(len, sizeof(mpz_t), NULL)) return -1;
    P->cz = (mpz_t*)malloc((size_t)len * sizeof(mpz_t));
    if (!P->cz) return -1;
    for (int64_t j = 0; j < len; j++) mpz_init(P->cz[j]);
    mpz_set_ui(P->cz[0], 1);
    for (unsigned i = 0; i < (1u << F->k); i++) {
        int mu; uint64_t d = cyc_divisor(F, i ^ (i >> 1), &mu);
        if (d > (uint64_t)P->h) continue;
        if (tc_deadline_passed()) { tc_note_deadline(); cyc_poly_free(P); return 0; }
        cyc_sweep_mpz(P->cz, P->h, (int64_t)d, mu);
    }
    return 1;
}

/* Expression nodes a term of the expanded polynomial costs, for the up-front
 * size check (Times[c, Power[x, k]] and its integers). */
#define CYC_TERM_BYTES (6 * sizeof(Expr))

/* Build Phi_rad's coefficients for an output of phi(n) + 1 terms. On failure
 * *fail is what the builtin returns: the system-exception sentinel after
 * General::nomem, or NULL (unevaluated) after a TimeConstrained deadline. */
static bool cyc_poly_for_output(const CycFac* F, CycPoly* P, Expr** fail) {
    *fail = NULL;
    if (!mth_alloc_ok((int64_t)F->phi_m + 1, CYC_TERM_BYTES, NULL)) { *fail = mth_nomem_abort(); return false; }
    int r = cyc_poly_build(F, P);
    if (r < 0) { *fail = mth_nomem_abort(); return false; }
    return r > 0;
}

/* ------------------------------------------------------------------ */
/* The builtin                                                         */
/* ------------------------------------------------------------------ */

static Expr* cyc_intnm(Expr* res) {
    char* s = expr_to_string_outputform(res);
    mth_message(SYM_Cyclotomic, "intnm",
                "Non-negative machine-sized integer expected at position 1 in %s.",
                s ? s : "");
    free(s);
    return NULL;
}

static bool cyc_is_number(const Expr* x) {
    switch (x->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: case EXPR_REAL:
#ifdef USE_MPFR
        case EXPR_MPFR:
#endif
            return true;
        default:
            return expr_is_number_atom(x);
    }
}

/* A machine complex Complex[re, im] with machine-real parts. */
static bool cyc_machine_complex(Expr* x, double* re, double* im) {
    Expr *a, *b;
    if (!is_complex(x, &a, &b)) return false;
    if (a->type == EXPR_REAL && b->type == EXPR_REAL) { *re = a->data.real; *im = b->data.real; return true; }
    if (a->type == EXPR_REAL && b->type == EXPR_INTEGER) { *re = a->data.real; *im = (double)b->data.integer; return true; }
    if (a->type == EXPR_INTEGER && b->type == EXPR_REAL) { *re = (double)a->data.integer; *im = b->data.real; return true; }
    return false;
}

static Expr* cyc_power(Expr* x, int64_t k) {
    if (k == 1) return expr_copy(x);
    Expr* pa[2] = { expr_copy(x), expr_new_integer(k) };
    return expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
}

/* The expanded polynomial Sum c_i x^(e i), unevaluated: the evaluator
 * canonicalises it (and, for a compound x, carries out the substitution). */
static Expr* cyc_symbolic(const CycFac* F, const CycPoly* P, Expr* x) {
    int64_t nt = 0;
    for (int64_t i = 0; i <= P->deg; i++) if (!cyc_poly_is_zero(P, i)) nt++;
    Expr** terms = (Expr**)malloc((size_t)nt * sizeof(Expr*));
    if (!terms) return mth_nomem_abort();
    int64_t t = 0;
    for (int64_t i = 0; i <= P->deg; i++) {
        if (cyc_poly_is_zero(P, i)) continue;
        Expr* c = cyc_poly_coeff(P, i);
        int64_t k = (int64_t)F->e * i;
        if (k == 0) { terms[t++] = c; continue; }
        Expr* pw = cyc_power(x, k);
        if (c->type == EXPR_INTEGER && c->data.integer == 1) { expr_free(c); terms[t++] = pw; continue; }
        Expr* ta[2] = { c, pw };
        terms[t++] = expr_new_function(expr_new_symbol(SYM_Times), ta, 2);
    }
    Expr* r = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)nt);
    free(terms);
    return r;
}

/* Horner over the dense coefficients in the evaluator's arithmetic, for a
 * number x the closed forms do not take (an exact complex, an MPFR value, a
 * machine value whose double evaluation declined). */
static Expr* cyc_horner(const CycFac* F, const CycPoly* P, Expr* x) {
    Expr* y = (F->e == 1) ? expr_copy(x) : eval_and_free(cyc_power(x, (int64_t)F->e));
    Expr* acc = cyc_poly_coeff(P, P->deg);
    for (int64_t i = P->deg - 1; i >= 0; i--) {
        if ((i & 1023) == 0 && tc_deadline_passed()) {
            tc_note_deadline(); expr_free(acc); expr_free(y); return NULL;
        }
        Expr* ma[2] = { acc, expr_copy(y) };
        Expr* t = expr_new_function(expr_new_symbol(SYM_Times), ma, 2);
        if (!cyc_poly_is_zero(P, i)) {
            Expr* pa[2] = { t, cyc_poly_coeff(P, i) };
            t = expr_new_function(expr_new_symbol(SYM_Plus), pa, 2);
        }
        acc = eval_and_free(t);
    }
    expr_free(y);
    return acc;
}

/* Exact Integer / Rational x. NULL (stay unevaluated) past the exact-result
 * size cap, as the other exact heads do. */
static Expr* cyc_exact(const CycFac* F, const Expr* x) {
    mpz_t a, b;
    mpz_init(a); mpz_init(b);
    rational_like_to_mpz_pair(x, a, b);
    Expr* out = NULL;
    if (mpz_cmp_ui(b, 1) == 0 && mpz_cmpabs_ui(a, 1) <= 0) {
        int s = mpz_sgn(a);
        out = expr_new_integer(s == 0 ? (F->n == 1 ? -1 : 1)
                               : s > 0 ? cyc_at_one(F) : cyc_at_minus_one(F));
    } else if (cyc_exact_size_ok(F, a, b, 0.0)) {
        mpz_t h, bd;
        mpz_init(h); mpz_init(bd);
        cyc_exact_hom(F, a, b, h, bd);
        out = make_rational_mpz(h, bd);
        mpz_clear(h); mpz_clear(bd);
    }
    mpz_clear(a); mpz_clear(b);
    return out;
}

Expr* builtin_cyclotomic(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* ne = res->data.function.args[0];
    Expr* x  = res->data.function.args[1];

    if (ne->type != EXPR_INTEGER || ne->data.integer < 0) {
        /* a numeric n that is not a non-negative machine integer (a negative
         * or bignum integer, a rational, a real, I, Pi) is an error; a symbolic
         * n just waits */
        if (ne->type == EXPR_INTEGER || expr_is_numeric_quantity(ne)) return cyc_intnm(res);
        return NULL;
    }
    int64_t n = ne->data.integer;
    if (n == 0) return expr_new_integer(1);

    CycFac F;
    if (!cyc_factor_any(n, &F)) return NULL;

    /* machine numbers: the helpers the kernel and Compile[] share */
    if (x->type == EXPR_REAL) {
        double v;
        if (cyc_eval_r(&F, x->data.real, &v)) return expr_new_real(v);
#ifdef USE_MPFR
        Expr* big = cyc_mpfr_machine(&F, x->data.real);
        if (big) return big;
#endif
    } else {
        double xr, xi;
        if (cyc_machine_complex(x, &xr, &xi)) {
            double rr, ri;
            bool ok = (xi == 0.0) ? (ri = 0.0, cyc_eval_r(&F, xr, &rr))
                                  : cyc_eval_c(&F, xr, xi, &rr, &ri);
            if (ok) return make_complex(expr_new_real(rr), expr_new_real(ri));
        }
    }

    if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT || is_rational_like(x))
        return cyc_exact(&F, x);
#ifdef USE_MPFR
    if (x->type == EXPR_MPFR) {
        Expr* v = cyc_mpfr_value(&F, x);
        if (v) return v;
    }
#endif

    CycPoly P;
    Expr* fail = NULL;
    if (!cyc_poly_for_output(&F, &P, &fail)) return fail;
    Expr* out = cyc_is_number(x) ? cyc_horner(&F, &P, x) : cyc_symbolic(&F, &P, x);
    cyc_poly_free(&P);
    return out;
}

void cyclotomic_init(void) {
    symtab_add_builtin("Cyclotomic", builtin_cyclotomic);
    symtab_get_def("Cyclotomic")->attributes |= (ATTR_LISTABLE | ATTR_PROTECTED);
    symtab_set_docstring("Cyclotomic",
        "Cyclotomic[n, x]\n"
        "\tThe n-th cyclotomic polynomial Phi_n(x): the monic integer polynomial\n"
        "\tof degree EulerPhi[n] whose roots are the primitive n-th roots of\n"
        "\tunity, so x^n - 1 = Product[Cyclotomic[d, x], {d, Divisors[n]}].\n"
        "\tCyclotomic[0, x] = 1. n must be a non-negative machine integer\n"
        "\t(otherwise Cyclotomic::intnm); a symbolic n stays unevaluated.\n"
        "\tA symbolic x gives the expanded polynomial (Phi_n(x) =\n"
        "\tPhi_rad(n)(x^(n/rad(n))), so Cyclotomic[2^62, x] = 1 + x^2^61); an\n"
        "\texact x the exact value; a machine or arbitrary-precision x a number.\n"
        "\tListable; runs on packed arrays and in Compile[].");
}
