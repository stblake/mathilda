/* Mathilda -- the Gamma function family.
 *
 *   Gamma[z]          Euler gamma function   Gamma(z) = Int_0^Inf t^(z-1) e^-t dt
 *   Gamma[a, z]       upper incomplete gamma Gamma(a,z) = Int_z^Inf t^(a-1) e^-t dt
 *   Gamma[a, z0, z1]  generalized incomplete = Gamma(a,z0) - Gamma(a,z1)
 *
 * Evaluation is layered so each kind of argument takes the cheapest exact
 * or fastest numeric route available:
 *
 *   exact integer / half-integer  ->  (z-1)! via the Factorial machinery
 *                                      (exact, BigInt, or rational*Sqrt[Pi])
 *   machine real        ->  libm   tgamma
 *   machine complex     ->  sfg_gamma_c (sf_machine_gamma.c), shared with the
 *                           NDArray kernel and Compile[]
 *   machine Gamma[a, z] ->  gamma_upper_machine, shared with the NDArray /
 *                           packed binary kernel and Compile[]
 *   arbitrary real      ->  MPFR   mpfr_gamma / mpfr_gamma_inc
 *   everything else     ->  stays symbolic (return NULL)
 *
 * Arbitrary-precision *complex* gamma is deliberately left symbolic: a
 * fixed-coefficient Lanczos series only carries ~15 correct digits, so
 * emitting it as an MPFR value would advertise a precision it does not
 * have. Reporting the input unevaluated is the honest behaviour.
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "gamma.h"
#include "sym_names.h"
#include "interval.h"

#include <complex.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <gmp.h>

#include "arithmetic.h"   /* is_rational, make_rational, is_complex, make_complex */
#include "numeric.h"      /* numeric_min_inexact_bits */
#include "attr.h"
#include "eval.h"          /* eval_and_free */
#include "symtab.h"
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "sf_machine_gamma.h" /* sfg_gamma_c: the shared machine-complex kernel */
#include "flint_num_bridge.h" /* flint_num_gamma_upper: arb's Gamma(a, z) */
#include "sf_scalar.h"       /* sf_machine_leaf, sf_machine_complex_result */
#include "sf_dd.h"           /* double-double log/exp for x^a e^-x */
#include <float.h>

#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* M_PI is POSIX, not C99 -- provide a fallback (see CLAUDE.md). */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Small numeric-coercion helpers                                     */
/* ------------------------------------------------------------------ */

/* Coerce an exact-or-real leaf to a double. Succeeds for Integer, Real,
 * BigInt and Rational; fails (returns false) for symbols, complex values,
 * MPFR values and anything else. */
static bool gamma_to_double(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real;            return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    { return false; } /* handled by the MPFR path */
#endif
    if (e->type == EXPR_BIGINT)  { *out = numeric_mpz_to_double(e->data.bigint); return true; }
    int64_t n, d;
    if (is_rational(e, &n, &d)) { *out = (double)n / (double)d; return true; }
    return false;
}

/* True if `e` is an inexact numeric leaf (Real or MPFR): its presence is
 * what turns an otherwise-symbolic call into a numeric one. */
static bool gamma_is_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return false;
}

/* True if `e` is exactly the symbol `name`. */
static bool gamma_is_symbol(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}

/* True if `e` is -Infinity, represented as Times[-1, Infinity]. */
static bool gamma_is_neg_infinity(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    if (!gamma_is_symbol(e->data.function.head, "Times")) return false;
    Expr* a = e->data.function.args[0];
    Expr* b = e->data.function.args[1];
    if (a->type == EXPR_INTEGER && a->data.integer == -1 && gamma_is_symbol(b, "Infinity"))
        return true;
    if (b->type == EXPR_INTEGER && b->data.integer == -1 && gamma_is_symbol(a, "Infinity"))
        return true;
    return false;
}

/* ------------------------------------------------------------------ */
/* Exact path: Gamma[z] = (z-1)! for integer / half-integer z         */
/* ------------------------------------------------------------------ */

/* Reuse the existing Factorial builtin (exact integers, BigInt, and the
 * Sqrt[Pi] half-integer rationals) by evaluating Factorial[z-1]. Only
 * called for is_rational(z) with denominator 1 or 2, the cases Factorial
 * actually closes. Returns NULL (and frees its scratch) if the Factorial
 * unexpectedly fails to reduce, leaving Gamma symbolic. */
static Expr* gamma_exact_via_factorial(int64_t n, int64_t d) {
    /* z = n/d, so z - 1 = (n - d)/d. */
    Expr* zm1 = make_rational(n - d, d);
    if (!zm1) return NULL;
    Expr* call = expr_new_function(expr_new_symbol(SYM_Factorial), &zm1, 1);
    Expr* out = eval_and_free(call);
    /* If it came back still headed by Factorial, it did not reduce. */
    if (out && out->type == EXPR_FUNCTION &&
        gamma_is_symbol(out->data.function.head, "Factorial")) {
        expr_free(out);
        return NULL;
    }
    return out;
}

/* ------------------------------------------------------------------ */
/* Machine complex path: Lanczos approximation                        */
/* ------------------------------------------------------------------ */

/* Lanczos approximation (g = 7, n = 9), accurate to ~15 significant
 * digits across the complex plane. Uses the reflection formula for the
 * left half-plane where the series is ill-conditioned. */
static double complex gamma_lanczos(double complex z) {
    static const double g = 7.0;
    static const double c[9] = {
         0.99999999999980993,    676.5203681218851,    -1259.1392167224028,
       771.32342877765313,      -176.61502916214059,      12.507343278686905,
        -0.13857109526572012,      9.9843695780195716e-6,   1.5056327351493116e-7
    };
    if (creal(z) < 0.5) {
        /* Gamma(z) Gamma(1-z) = pi / sin(pi z). */
        return M_PI / (csin(M_PI * z) * gamma_lanczos(1.0 - z));
    }
    z -= 1.0;
    double complex x = c[0];
    for (int i = 1; i < 9; i++) x += c[i] / (z + (double)i);
    double complex t = z + g + 0.5;
    return csqrt(2.0 * M_PI) * cpow(t, z + 0.5) * cexp(-t) * x;
}

/* The machine-complex Gamma shared by the scalar builtin, the NDArray kernel
 * and the Compile[] VM: the sf_machine_gamma.c kernel (Taylor tiles near the
 * real axis, shifted Stirling elsewhere; a few ulp). The Lanczos series above
 * remains only as the fallback for what that kernel declines (Re z < -30,
 * overflow), so those inputs behave exactly as before. */
bool gamma_machine_complex(double are, double aim, double* ore, double* oim) {
    if (sfg_gamma_c(are, aim, ore, oim)) return true;
    double complex r = gamma_lanczos(are + aim * I);
    *ore = creal(r); *oim = cimag(r);
    return isfinite(*ore) && isfinite(*oim);
}


/* ------------------------------------------------------------------ */
/* MPFR helpers                                                       */
/* ------------------------------------------------------------------ */

#ifdef USE_MPFR
/* Set an already-init2'd mpfr from an exact-or-real leaf. Succeeds for
 * Integer, Real, BigInt, MPFR and Rational; fails for complex / symbolic. */
static bool gamma_set_mpfr(mpfr_t out, const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: mth_mpfr_set_i64(out, e->data.integer, MPFR_RNDN); return true;
        case EXPR_REAL:    mpfr_set_d (out, e->data.real,          MPFR_RNDN); return true;
        case EXPR_BIGINT:  mpfr_set_z (out, e->data.bigint,        MPFR_RNDN); return true;
        case EXPR_MPFR:    mpfr_set   (out, e->data.mpfr,          MPFR_RNDN); return true;
        default: break;
    }
    int64_t n, d;
    if (is_rational(e, &n, &d)) {
        mth_mpfr_set_i64(out, n, MPFR_RNDN);
        mth_mpfr_div_i64(out, out, d, MPFR_RNDN);
        return true;
    }
    return false;
}

/* Working precision for a numeric Gamma under Mathematica contagion: the
 * MINIMUM precision among the inexact leaves of the operands (each may itself
 * be a Complex[..]), floored at machine (53). A machine-precision operand thus
 * forces a machine-precision result even alongside a high-precision MPFR one.
 * See numeric_min_inexact_bits. */
static mpfr_prec_t gamma_work_prec(const Expr* a, const Expr* b) {
    long pa = numeric_min_inexact_bits(a);
    long pb = numeric_min_inexact_bits(b);
    long m  = (pa && pb) ? (pa < pb ? pa : pb) : (pa ? pa : pb);
    return m < 53 ? 53 : (mpfr_prec_t)m;
}

/* ------------------------------------------------------------------ */
/* Complex-MPFR toolkit (pairs of mpfr_t; no MPC library available)   */
/*                                                                    */
/* A `gcx` is one arbitrary-precision complex number. All binary ops  */
/* are alias-safe (out may equal an input): inputs are read into      */
/* temporaries before any output component is written. Every op works */
/* at an explicit working precision `p`.                              */
/* ------------------------------------------------------------------ */

#define GRND MPFR_RNDN

typedef struct { mpfr_t re, im; } gcx;

static void gcx_init(gcx* z, mpfr_prec_t p)  { mpfr_init2(z->re, p); mpfr_init2(z->im, p); }
static void gcx_clear(gcx* z)                { mpfr_clear(z->re);    mpfr_clear(z->im);    }
static void gcx_set(gcx* d, const gcx* s)    { mpfr_set(d->re, s->re, GRND); mpfr_set(d->im, s->im, GRND); }

/* out = a + b, out = a - b. */
static void gcx_add(gcx* out, const gcx* a, const gcx* b) {
    mpfr_add(out->re, a->re, b->re, GRND);
    mpfr_add(out->im, a->im, b->im, GRND);
}
static void gcx_sub(gcx* out, const gcx* a, const gcx* b) {
    mpfr_sub(out->re, a->re, b->re, GRND);
    mpfr_sub(out->im, a->im, b->im, GRND);
}

/* |z| into mag (precision of mag). */
static void gcx_abs(mpfr_t mag, const gcx* z) { mpfr_hypot(mag, z->re, z->im, GRND); }

/* out = a * b. */
static void gcx_mul(gcx* out, const gcx* a, const gcx* b, mpfr_prec_t p) {
    mpfr_t ac, bd, ad, bc;
    mpfr_inits2(p, ac, bd, ad, bc, (mpfr_ptr)0);
    mpfr_mul(ac, a->re, b->re, GRND);
    mpfr_mul(bd, a->im, b->im, GRND);
    mpfr_mul(ad, a->re, b->im, GRND);
    mpfr_mul(bc, a->im, b->re, GRND);
    mpfr_sub(out->re, ac, bd, GRND);
    mpfr_add(out->im, ad, bc, GRND);
    mpfr_clears(ac, bd, ad, bc, (mpfr_ptr)0);
}

/* out = a / b. */
static void gcx_div(gcx* out, const gcx* a, const gcx* b, mpfr_prec_t p) {
    mpfr_t den, t1, t2, nr, ni;
    mpfr_inits2(p, den, t1, t2, nr, ni, (mpfr_ptr)0);
    mpfr_mul(t1, b->re, b->re, GRND);
    mpfr_mul(t2, b->im, b->im, GRND);
    mpfr_add(den, t1, t2, GRND);                 /* |b|^2 */
    mpfr_mul(t1, a->re, b->re, GRND);
    mpfr_mul(t2, a->im, b->im, GRND);
    mpfr_add(nr, t1, t2, GRND);                  /* ac + bd */
    mpfr_mul(t1, a->im, b->re, GRND);
    mpfr_mul(t2, a->re, b->im, GRND);
    mpfr_sub(ni, t1, t2, GRND);                  /* bc - ad */
    mpfr_div(out->re, nr, den, GRND);
    mpfr_div(out->im, ni, den, GRND);
    mpfr_clears(den, t1, t2, nr, ni, (mpfr_ptr)0);
}

/* out = exp(z). */
static void gcx_exp(gcx* out, const gcx* z, mpfr_prec_t p) {
    mpfr_t ea, c, s;
    mpfr_inits2(p, ea, c, s, (mpfr_ptr)0);
    mpfr_exp(ea, z->re, GRND);
    mpfr_sin_cos(s, c, z->im, GRND);
    mpfr_mul(out->re, ea, c, GRND);
    mpfr_mul(out->im, ea, s, GRND);
    mpfr_clears(ea, c, s, (mpfr_ptr)0);
}

/* out = Log(z), principal branch: (1/2)ln|z|^2 + i Arg(z). */
static void gcx_log(gcx* out, const gcx* z, mpfr_prec_t p) {
    mpfr_t mag, ang;
    mpfr_inits2(p, mag, ang, (mpfr_ptr)0);
    mpfr_hypot(mag, z->re, z->im, GRND);         /* |z|  */
    mpfr_atan2(ang, z->im, z->re, GRND);         /* Arg  */
    mpfr_log(out->re, mag, GRND);
    mpfr_set(out->im, ang, GRND);
    mpfr_clears(mag, ang, (mpfr_ptr)0);
}

/* out = sin(z) = sin(a)cosh(b) + i cos(a)sinh(b). */
static void gcx_sin(gcx* out, const gcx* z, mpfr_prec_t p) {
    mpfr_t sa, ca, chb, shb;
    mpfr_inits2(p, sa, ca, chb, shb, (mpfr_ptr)0);
    mpfr_sin_cos(sa, ca, z->re, GRND);
    mpfr_sinh_cosh(shb, chb, z->im, GRND);
    mpfr_mul(out->re, sa, chb, GRND);
    mpfr_mul(out->im, ca, shb, GRND);
    mpfr_clears(sa, ca, chb, shb, (mpfr_ptr)0);
}

/* out = base^expo (principal branch) = exp(expo * Log(base)). */
static void gcx_pow(gcx* out, const gcx* base, const gcx* expo, mpfr_prec_t p) {
    gcx lg, prod;
    gcx_init(&lg, p); gcx_init(&prod, p);
    gcx_log(&lg, base, p);
    gcx_mul(&prod, expo, &lg, p);
    gcx_exp(out, &prod, p);
    gcx_clear(&lg); gcx_clear(&prod);
}

/* ------------------------------------------------------------------ */
/* Arbitrary-precision complex Gamma via Spouge's approximation       */
/*                                                                    */
/* Unlike a fixed-coefficient Lanczos series, Spouge's coefficients   */
/* are computable at runtime for any target accuracy, so this honours */
/* the requested precision. Reflection handles Re(z) < 1/2.           */
/*                                                                    */
/*   Gamma(z) = (z-1+N)^(z-1/2) e^-(z-1+N) [ c_0 + Sum_k c_k/(z-1+k) ] */
/*   c_0 = sqrt(2 pi),                                                 */
/*   c_k = (-1)^(k-1) (N-k)^(k-1/2) e^(N-k) / (k-1)!,  k = 1..N-1.     */
/* ------------------------------------------------------------------ */

/* Number of Spouge terms for working precision wp bits. The truncation
 * error is ~ (2 pi)^-N, so N ln(2 pi) >= wp ln 2; 0.45 wp clears that
 * with margin. */
static size_t gamma_spouge_terms(mpfr_prec_t wp) {
    size_t n = (size_t)(0.45 * (double)wp) + 4;
    return n;
}

/* Gamma(z) for complex z into already-init'd `out` (precision wp). */
static void gcx_gamma(gcx* out, const gcx* z, mpfr_prec_t wp) {
    /* Reflection for the left half-plane, where Spouge is ill-conditioned. */
    if (mpfr_cmp_d(z->re, 0.5) < 0) {
        gcx omz, g1, piz, spz, denom, pic;
        gcx_init(&omz, wp); gcx_init(&g1, wp); gcx_init(&piz, wp);
        gcx_init(&spz, wp); gcx_init(&denom, wp); gcx_init(&pic, wp);
        mpfr_const_pi(pic.re, GRND); mpfr_set_ui(pic.im, 0, GRND);
        mpfr_ui_sub(omz.re, 1, z->re, GRND);     /* 1 - z */
        mpfr_neg(omz.im, z->im, GRND);
        gcx_gamma(&g1, &omz, wp);                /* Gamma(1-z), Re >= 1/2 */
        gcx_mul(&piz, &pic, z, wp);              /* pi z */
        gcx_sin(&spz, &piz, wp);                 /* sin(pi z) */
        gcx_mul(&denom, &spz, &g1, wp);          /* sin(pi z) Gamma(1-z) */
        gcx_div(out, &pic, &denom, wp);          /* pi / denom */
        gcx_clear(&omz); gcx_clear(&g1); gcx_clear(&piz);
        gcx_clear(&spz); gcx_clear(&denom); gcx_clear(&pic);
        return;
    }

    size_t N = gamma_spouge_terms(wp);

    /* Accumulate S = c_0 + Sum_{k=1}^{N-1} c_k / (z-1+k). */
    gcx S, term, denom, num;
    gcx_init(&S, wp); gcx_init(&term, wp); gcx_init(&denom, wp); gcx_init(&num, wp);

    mpfr_t twopi;
    mpfr_init2(twopi, wp);
    mpfr_const_pi(twopi, GRND);
    mpfr_mul_ui(twopi, twopi, 2, GRND);
    mpfr_sqrt(S.re, twopi, GRND);                /* c_0 = sqrt(2 pi) */
    mpfr_set_ui(S.im, 0, GRND);
    mpfr_clear(twopi);

    mpfr_t ck, base, expo, ex, fact;
    mpfr_inits2(wp, ck, base, expo, ex, fact, (mpfr_ptr)0);
    mpfr_set_ui(fact, 1, GRND);                  /* (k-1)! starting at k=1: 0! = 1 */

    for (size_t k = 1; k < N; k++) {
        unsigned long ak = (unsigned long)(N - k); /* N - k > 0 */
        /* c_k = (-1)^(k-1) ak^(k-1/2) e^ak / (k-1)! */
        mpfr_set_ui(base, ak, GRND);
        mpfr_set_d(expo, (double)k - 0.5, GRND);
        mpfr_pow(ck, base, expo, GRND);          /* ak^(k-1/2) */
        mpfr_exp(ex, base, GRND);                /* e^ak */
        mpfr_mul(ck, ck, ex, GRND);
        mpfr_div(ck, ck, fact, GRND);            /* / (k-1)! */
        if ((k - 1) & 1) mpfr_neg(ck, ck, GRND); /* (-1)^(k-1) */

        /* term = (ck, 0) / (z - 1 + k) */
        mpfr_set(denom.re, z->re, GRND);
        mpfr_add_si(denom.re, denom.re, (long)k - 1, GRND);
        mpfr_set(denom.im, z->im, GRND);
        mpfr_set(num.re, ck, GRND);
        mpfr_set_ui(num.im, 0, GRND);
        gcx_div(&term, &num, &denom, wp);
        gcx_add(&S, &S, &term);

        mpfr_mul_ui(fact, fact, (unsigned long)k, GRND); /* (k-1)! -> k! */
    }
    mpfr_clears(ck, base, expo, ex, fact, (mpfr_ptr)0);

    /* pref = (z-1+N)^(z-1/2) * e^-(z-1+N) */
    gcx bb, expo_c, p1, p2;
    gcx_init(&bb, wp); gcx_init(&expo_c, wp); gcx_init(&p1, wp); gcx_init(&p2, wp);
    mpfr_add_si(bb.re, z->re, (long)N - 1, GRND);
    mpfr_set(bb.im, z->im, GRND);
    mpfr_sub_d(expo_c.re, z->re, 0.5, GRND);
    mpfr_set(expo_c.im, z->im, GRND);
    gcx_pow(&p1, &bb, &expo_c, wp);              /* (z-1+N)^(z-1/2) */
    mpfr_neg(bb.re, bb.re, GRND);                /* -(z-1+N) */
    mpfr_neg(bb.im, bb.im, GRND);
    gcx_exp(&p2, &bb, wp);                        /* e^-(z-1+N) */
    gcx_mul(out, &p1, &p2, wp);
    gcx_mul(out, out, &S, wp);

    gcx_clear(&bb); gcx_clear(&expo_c); gcx_clear(&p1); gcx_clear(&p2);
    gcx_clear(&S); gcx_clear(&term); gcx_clear(&denom); gcx_clear(&num);
}

/* Largest MPFR precision among the parts of a complex value (re, im),
 * else 53 (machine). */
static mpfr_prec_t gamma_complex_prec(const Expr* re, const Expr* im) {
    return gamma_work_prec(re, im);
}

/* Build a Complex result from gcx components: machine inputs (out_prec <= 53)
 * yield Real parts, arbitrary precision yields MPFR parts -- mirroring the
 * real Gamma/incomplete paths. make_complex drops a zero imaginary part. */
static Expr* gamma_complex_result(const mpfr_t re, const mpfr_t im, mpfr_prec_t out_prec) {
    Expr *rr, *ii;
    if (out_prec <= 53) {
        rr = expr_new_real(mpfr_get_d(re, GRND));
        ii = expr_new_real(mpfr_get_d(im, GRND));
    } else {
        rr = expr_new_mpfr_bits(out_prec);
        ii = expr_new_mpfr_bits(out_prec);
        mpfr_set(rr->data.mpfr, re, GRND);
        mpfr_set(ii->data.mpfr, im, GRND);
    }
    return make_complex(rr, ii);
}

/* Evaluate Gamma(z) for a numeric complex `arg` (Complex[..] with at least
 * one MPFR part) at arbitrary precision. Returns an EXPR_MPFR Complex, or
 * ComplexInfinity at a pole, or NULL if the parts are not numeric. */
static Expr* gamma_mpfr_complex(Expr* re, Expr* im) {
    mpfr_prec_t out_prec = gamma_complex_prec(re, im);
    mpfr_prec_t wp = out_prec + 64;              /* guard bits */

    gcx z, g;
    gcx_init(&z, wp); gcx_init(&g, wp);
    bool ok = gamma_set_mpfr(z.re, re) && gamma_set_mpfr(z.im, im);
    Expr* out = NULL;
    if (ok) {
        gcx_gamma(&g, &z, wp);
        if (mpfr_inf_p(g.re) || mpfr_inf_p(g.im) ||
            mpfr_nan_p(g.re) || mpfr_nan_p(g.im)) {
            /* A pole only on the real axis at an integer <= 0; elsewhere the
             * magnitude is past MPFR's range: Overflow[], as for a real. */
            if (mpfr_zero_p(z.im) && mpfr_integer_p(z.re) && mpfr_sgn(z.re) <= 0)
                out = expr_new_symbol(SYM_ComplexInfinity);
            else
                out = numeric_sanitize_nonfinite(expr_new_real(HUGE_VAL));
        } else {
            out = gamma_complex_result(g.re, g.im, out_prec);
        }
    }
    gcx_clear(&z); gcx_clear(&g);
    return out;
}

/* ------------------------------------------------------------------ */
/* Arbitrary-precision complex incomplete gamma  Gamma(a, z)          */
/*                                                                    */
/* Two convergent representations, selected by region:                */
/*   - lower-series  gamma(a,z) = z^a e^-z Sum_n z^n/((a)_{n+1}),      */
/*     then Gamma(a,z) = Gamma(a) - gamma(a,z)     [Re(z) < Re(a)+1]   */
/*   - Lentz continued fraction for Gamma(a,z) directly  [otherwise].  */
/* Both finish with the e^-z z^a prefactor (principal branch).        */
/* ------------------------------------------------------------------ */

/* eps = 2^-(wp-4), the relative tolerance for the iterations. */
static void gamma_set_eps(mpfr_t eps, mpfr_prec_t wp) {
    mpfr_set_ui(eps, 1, GRND);
    mpfr_div_2ui(eps, eps, (unsigned long)(wp > 8 ? wp - 4 : 1), GRND);
}

/* out *= e^-z z^a (the common incomplete-gamma prefactor). */
static void gcx_mul_incprefactor(gcx* out, const gcx* a, const gcx* z, mpfr_prec_t wp) {
    gcx za, ez, nz;
    gcx_init(&za, wp); gcx_init(&ez, wp); gcx_init(&nz, wp);
    gcx_pow(&za, z, a, wp);                       /* z^a */
    mpfr_neg(nz.re, z->re, GRND); mpfr_neg(nz.im, z->im, GRND);
    gcx_exp(&ez, &nz, wp);                        /* e^-z */
    gcx_mul(out, out, &za, wp);
    gcx_mul(out, out, &ez, wp);
    gcx_clear(&za); gcx_clear(&ez); gcx_clear(&nz);
}

/* Lower-incomplete-gamma series. Returns false if it does not converge. */
static bool gcx_lower_series(gcx* out, const gcx* a, const gcx* z, mpfr_prec_t wp) {
    gcx S, t, ap, tmp, one;
    gcx_init(&S, wp); gcx_init(&t, wp); gcx_init(&ap, wp);
    gcx_init(&tmp, wp); gcx_init(&one, wp);
    mpfr_set_ui(one.re, 1, GRND); mpfr_set_ui(one.im, 0, GRND);
    gcx_div(&t, &one, a, wp);                     /* t_0 = 1/a */
    gcx_set(&S, &t);
    mpfr_t eps, mag, smag;
    mpfr_inits2(wp, eps, mag, smag, (mpfr_ptr)0);
    gamma_set_eps(eps, wp);
    bool ok = false;
    for (unsigned long n = 1; n < 200000; n++) {
        mpfr_add_ui(ap.re, a->re, n, GRND);       /* a + n */
        mpfr_set(ap.im, a->im, GRND);
        gcx_mul(&tmp, &t, z, wp);
        gcx_div(&t, &tmp, &ap, wp);               /* t_n = t_{n-1} z/(a+n) */
        gcx_add(&S, &S, &t);
        gcx_abs(mag, &t); gcx_abs(smag, &S);
        mpfr_mul(smag, smag, eps, GRND);
        if (mpfr_cmp(mag, smag) < 0) { ok = true; break; }
    }
    if (ok) { gcx_set(out, &S); gcx_mul_incprefactor(out, a, z, wp); }
    gcx_clear(&S); gcx_clear(&t); gcx_clear(&ap);
    gcx_clear(&tmp); gcx_clear(&one);
    mpfr_clears(eps, mag, smag, (mpfr_ptr)0);
    return ok;
}

/* Upper-incomplete-gamma via modified Lentz continued fraction.
 * Valid for Re(z) > 0. Returns false if it does not converge. */
static bool gcx_upper_cf(gcx* out, const gcx* a, const gcx* z, mpfr_prec_t wp) {
    gcx b, c, d, an, del, tmp, ia, tinyc;
    gcx_init(&b, wp); gcx_init(&c, wp); gcx_init(&d, wp); gcx_init(&an, wp);
    gcx_init(&del, wp); gcx_init(&tmp, wp); gcx_init(&ia, wp); gcx_init(&tinyc, wp);
    mpfr_t tiny, eps, mag, t;
    mpfr_inits2(wp, tiny, eps, mag, t, (mpfr_ptr)0);
    mpfr_set_ui(tiny, 1, GRND);
    mpfr_div_2ui(tiny, tiny, (unsigned long)wp + 16, GRND);  /* avoids 0 pivots */
    gamma_set_eps(eps, wp);
    mpfr_set(tinyc.re, tiny, GRND); mpfr_set_ui(tinyc.im, 0, GRND);

    /* b = z + 1 - a;  c = 1/tiny;  d = 1/b;  h(=out) = d */
    mpfr_add_ui(b.re, z->re, 1, GRND); mpfr_sub(b.re, b.re, a->re, GRND);
    mpfr_sub(b.im, z->im, a->im, GRND);
    mpfr_ui_div(c.re, 1, tiny, GRND); mpfr_set_ui(c.im, 0, GRND);
    {
        gcx one; gcx_init(&one, wp);
        mpfr_set_ui(one.re, 1, GRND); mpfr_set_ui(one.im, 0, GRND);
        gcx_div(&d, &one, &b, wp);
        gcx_clear(&one);
    }
    gcx_set(out, &d);

    bool ok = false;
    for (unsigned long i = 1; i < 200000; i++) {
        /* an = -i (i - a) */
        mpfr_ui_sub(ia.re, i, a->re, GRND);       /* i - a */
        mpfr_neg(ia.im, a->im, GRND);
        mpfr_mul_ui(an.re, ia.re, i, GRND);       /* i (i-a) */
        mpfr_mul_ui(an.im, ia.im, i, GRND);
        mpfr_neg(an.re, an.re, GRND);             /* negate */
        mpfr_neg(an.im, an.im, GRND);
        /* b += 2 */
        mpfr_add_ui(b.re, b.re, 2, GRND);
        /* d = an*d + b */
        gcx_mul(&tmp, &an, &d, wp);
        gcx_add(&d, &tmp, &b);
        gcx_abs(mag, &d);
        if (mpfr_cmp(mag, tiny) < 0) gcx_set(&d, &tinyc);
        /* c = b + an/c */
        gcx_div(&tmp, &an, &c, wp);
        gcx_add(&c, &b, &tmp);
        gcx_abs(mag, &c);
        if (mpfr_cmp(mag, tiny) < 0) gcx_set(&c, &tinyc);
        /* d = 1/d;  del = d*c;  h *= del */
        {
            gcx one; gcx_init(&one, wp);
            mpfr_set_ui(one.re, 1, GRND); mpfr_set_ui(one.im, 0, GRND);
            gcx_div(&d, &one, &d, wp);
            gcx_clear(&one);
        }
        gcx_mul(&del, &d, &c, wp);
        gcx_mul(out, out, &del, wp);
        /* |del - 1| < eps ? */
        mpfr_sub_ui(t, del.re, 1, GRND);
        mpfr_hypot(mag, t, del.im, GRND);
        if (mpfr_cmp(mag, eps) < 0) { ok = true; break; }
    }
    if (ok) gcx_mul_incprefactor(out, a, z, wp);
    gcx_clear(&b); gcx_clear(&c); gcx_clear(&d); gcx_clear(&an);
    gcx_clear(&del); gcx_clear(&tmp); gcx_clear(&ia); gcx_clear(&tinyc);
    mpfr_clears(tiny, eps, mag, t, (mpfr_ptr)0);
    return ok;
}

/* Upper incomplete gamma by its asymptotic series (DLMF 8.11.2):
 *   Gamma(a, z) ~ z^(a-1) e^-z  sum_k (a-1)(a-2)...(a-k) / z^k,
 * valid for |ph z| < 3 Pi/2, so on the whole principal sheet including the
 * negative real axis (approached from above, the principal branch).  The terms
 * decrease while k < |z| - |a| and the smallest one is ~ e^-|z|, so for
 * |z| >~ wp/1.44 it reaches the working precision.  Used for LARGE |z|, where
 * the other two routes are hopeless for Re(z) < 0: the lower series then needs
 * ~e|z| terms at ~1.44|z| extra bits each -- Gamma[1/3, -216000.] ran for
 * minutes, and PossibleZeroQ, sampling the residual of Integrate[E^-x^3, x] at
 * complex x of modulus up to 64, stalled on it.  Returns false when the terms
 * stop decreasing before reaching eps (the caller falls back). */
static bool gcx_upper_asym(gcx* out, const gcx* a, const gcx* z, mpfr_prec_t wp) {
    gcx S, t, tmp, am;
    gcx_init(&S, wp); gcx_init(&t, wp); gcx_init(&tmp, wp); gcx_init(&am, wp);
    mpfr_set_ui(S.re, 1, GRND); mpfr_set_ui(S.im, 0, GRND);
    mpfr_set_ui(t.re, 1, GRND); mpfr_set_ui(t.im, 0, GRND);
    mpfr_t eps, mag, prev, smag;
    mpfr_inits2(wp, eps, mag, prev, smag, (mpfr_ptr)0);
    gamma_set_eps(eps, wp);
    mpfr_set_inf(prev, 1);
    bool ok = false;
    for (unsigned long k = 1; k < 100000; k++) {
        mpfr_sub_ui(am.re, a->re, k, GRND);        /* a - k */
        mpfr_set(am.im, a->im, GRND);
        gcx_mul(&tmp, &t, &am, wp);
        gcx_div(&t, &tmp, z, wp);                  /* t_k = t_{k-1} (a-k)/z */
        gcx_abs(mag, &t);
        if (mpfr_zero_p(mag)) { ok = true; break; }  /* a a positive integer: exact */
        if (mpfr_cmp(mag, prev) > 0) break;         /* diverging: precision unreachable */
        mpfr_set(prev, mag, GRND);
        gcx_add(&S, &S, &t);
        gcx_abs(smag, &S);
        mpfr_mul(smag, smag, eps, GRND);
        if (mpfr_cmp(mag, smag) < 0) { ok = true; break; }
    }
    if (ok) {
        gcx_set(out, &S);
        gcx_mul_incprefactor(out, a, z, wp);       /* * e^-z z^a */
        gcx_div(out, out, z, wp);                  /* -> z^(a-1) */
    }
    gcx_clear(&S); gcx_clear(&t); gcx_clear(&tmp); gcx_clear(&am);
    mpfr_clears(eps, mag, prev, smag, (mpfr_ptr)0);
    return ok;
}

/* Gamma(a, z) for numeric complex a/z. Returns false on non-convergence
 * (caller then leaves the expression symbolic). */
static bool gcx_inc_gamma(gcx* out, const gcx* a, const gcx* z, mpfr_prec_t wp) {
    /* Region split.  The continued fraction is valid only for Re(z) > 0, and
     * converges fast only when Re(z) >= Re(a) + 1; everywhere else use the
     * lower series, which converges for every z (the caller adds guard bits
     * for its cancellation when Re(z) < 0).  The split used to be Re(z) <
     * Re(a) + 1 alone -- the rule for real positive a -- so a negative a with
     * a small negative z (Gamma[-1.7, -0.5]) went to the continued fraction,
     * which ran its full 200000 iterations at working precision (~3 s per
     * call) and failed: the value stayed unevaluated, and PossibleZeroQ,
     * which samples such points, stalled on any residual carrying Gamma[a, z]. */
    mpfr_t thresh;
    mpfr_init2(thresh, wp);
    mpfr_add_ui(thresh, a->re, 1, GRND);
    bool cf_ok = mpfr_sgn(z->re) > 0;
    bool use_series = !cf_ok || (mpfr_cmp(z->re, thresh) < 0);
    mpfr_clear(thresh);

    if (use_series) {
        /* Gamma(a,z) = Gamma(a) - gamma(a,z). */
        gcx lower, ga;
        gcx_init(&lower, wp); gcx_init(&ga, wp);
        bool ok = gcx_lower_series(&lower, a, z, wp);
        if (ok) {
            gcx_gamma(&ga, a, wp);
            if (mpfr_inf_p(ga.re) || mpfr_inf_p(ga.im) ||
                mpfr_nan_p(ga.re) || mpfr_nan_p(ga.im)) {
                ok = false;                       /* Gamma(a) pole: series route invalid */
            } else {
                gcx_sub(out, &ga, &lower);
            }
        }
        gcx_clear(&lower); gcx_clear(&ga);
        if (ok) return true;
        /* fall through to CF if the series route did not work -- only where
         * the CF is valid; otherwise decline (the call stays symbolic) */
        if (!cf_ok) return false;
    }
    return gcx_upper_cf(out, a, z, wp);
}

/* Evaluate Gamma(a, z) where a and/or z are numeric complex values (with at
 * least one inexact part). Returns an EXPR_MPFR Complex / Real, or NULL. */
static Expr* gamma_mpfr_inc_complex(Expr* ar, Expr* ai, Expr* zr, Expr* zi,
                                    mpfr_prec_t out_prec) {
    mpfr_prec_t wp = out_prec + 64;
    /* Large |z|, small |a|: the asymptotic series, at the plain working
     * precision (gcx_upper_asym); declines fall through to the routes below. */
    {
        double zre = 0.0, zim = 0.0, are_d = 0.0, aim_d = 0.0;
        mpfr_t tz; mpfr_init2(tz, 64);
        if (gamma_set_mpfr(tz, zr)) zre = mpfr_get_d(tz, MPFR_RNDN);
        if (gamma_set_mpfr(tz, zi)) zim = mpfr_get_d(tz, MPFR_RNDN);
        if (gamma_set_mpfr(tz, ar)) are_d = mpfr_get_d(tz, MPFR_RNDN);
        if (gamma_set_mpfr(tz, ai)) aim_d = mpfr_get_d(tz, MPFR_RNDN);
        mpfr_clear(tz);
        double zmag = hypot(zre, zim), amag = hypot(are_d, aim_d);
        if (zmag > (double)wp && zmag > 4.0 * (amag + 1.0)) {
            gcx a, z, g;
            gcx_init(&a, wp); gcx_init(&z, wp); gcx_init(&g, wp);
            Expr* out = NULL;
            if (gamma_set_mpfr(a.re, ar) && gamma_set_mpfr(a.im, ai) &&
                gamma_set_mpfr(z.re, zr) && gamma_set_mpfr(z.im, zi) &&
                gcx_upper_asym(&g, &a, &z, wp) &&
                !mpfr_nan_p(g.re) && !mpfr_nan_p(g.im) &&
                !mpfr_inf_p(g.re) && !mpfr_inf_p(g.im))
                out = gamma_complex_result(g.re, g.im, out_prec);
            gcx_clear(&a); gcx_clear(&z); gcx_clear(&g);
            if (out) return out;
        }
    }
    /* Re(z) < 0: the lower series' terms reach ~e^|z| while the sum does not,
     * so it cancels ~|z| log2(e) bits -- carry them as guard bits. */
    {
        double zre = 0.0, zim = 0.0;
        mpfr_t tz; mpfr_init2(tz, 64);
        if (gamma_set_mpfr(tz, zr)) zre = mpfr_get_d(tz, MPFR_RNDN);
        if (gamma_set_mpfr(tz, zi)) zim = mpfr_get_d(tz, MPFR_RNDN);
        mpfr_clear(tz);
        if (zre < 0.0) {
            double mag = hypot(zre, zim);
            if (!(mag < 1.0e6)) return NULL;             /* far out on the cut side */
            wp += (mpfr_prec_t)(1.4427 * mag) + 16;
        }
    }
    gcx a, z, g;
    gcx_init(&a, wp); gcx_init(&z, wp); gcx_init(&g, wp);
    bool ok = gamma_set_mpfr(a.re, ar) && gamma_set_mpfr(a.im, ai) &&
              gamma_set_mpfr(z.re, zr) && gamma_set_mpfr(z.im, zi);
    Expr* out = NULL;
    if (ok && gcx_inc_gamma(&g, &a, &z, wp) &&
        !mpfr_nan_p(g.re) && !mpfr_nan_p(g.im) &&
        !mpfr_inf_p(g.re) && !mpfr_inf_p(g.im)) {
        out = gamma_complex_result(g.re, g.im, out_prec);
    }
    gcx_clear(&a); gcx_clear(&z); gcx_clear(&g);
    return out;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ */
/* Gamma[z]  (the Euler gamma function)                               */
/* ------------------------------------------------------------------ */

static Expr* gamma_one_arg(Expr* arg) {
    /* 0. Machine real first: the hot numeric call skips the exact and
     *    symbolic ladders below (none of which can match a Real). */
    if (arg->type == EXPR_REAL) {
        double v = arg->data.real;
        double r = tgamma(v);
        if (isnan(r)) return expr_new_symbol(SYM_ComplexInfinity); /* pole at <=0 integer */
        if (isinf(r)) {
            if (v <= 0.0) return expr_new_symbol(SYM_ComplexInfinity);
#ifdef USE_MPFR
            /* Overflow: the true value is finite but its exponent exceeds the
             * IEEE double range (Gamma[172.] .. ~1e504). A machine *number*
             * (53-bit mantissa, extended exponent) represents it fine, and
             * N[Gamma[n]] already returns one, so recompute in MPFR at machine
             * precision and hand back that promoted real rather than dropping
             * the input on the floor. */
            Expr* promoted = numeric_mpfr_apply_unary(arg, 53, mpfr_gamma);
            if (promoted) return promoted;
#endif
            return NULL; /* no MPFR build: stay symbolic */
        }
        return expr_new_real(r);
    }

    /* 0b. Complex argument (Complex[..] with an inexact part), also ahead of the
     *     ladders below -- none of which can match a Complex[..]. */
    Expr *re, *im;
    if (is_complex(arg, &re, &im)) {
        bool inexact = gamma_is_inexact(re) || gamma_is_inexact(im);
#ifdef USE_MPFR
        /* Arbitrary-precision complex: route through Spouge so the result
         * carries the requested precision. */
        if (inexact && (re->type == EXPR_MPFR || im->type == EXPR_MPFR)) {
            Expr* out = gamma_mpfr_complex(re, im);
            if (out) return out;
        }
#endif
        /* Machine complex: the shared double kernel (gamma_machine_complex). */
        double rr, ii;
        if (inexact && gamma_to_double(re, &rr) && gamma_to_double(im, &ii)) {
            double gr, gi;
            if (gamma_machine_complex(rr, ii, &gr, &gi)) {
                if (gi == 0.0) return expr_new_real(gr);
                return make_complex(expr_new_real(gr), expr_new_real(gi));
            }
        }
    }

    /* 1. Exact integer / half-integer -> (z-1)!. */
    int64_t n, d;
    if (is_rational(arg, &n, &d) && (d == 1 || d == 2)) {
        Expr* exact = gamma_exact_via_factorial(n, d);
        if (exact) return exact;
    }

    /* 2. Symbolic infinities. */
    if (gamma_is_symbol(arg, "Infinity"))        return expr_new_symbol(SYM_Infinity);
    if (gamma_is_symbol(arg, "ComplexInfinity")) return expr_new_symbol(SYM_ComplexInfinity);
    if (gamma_is_symbol(arg, "Indeterminate"))   return expr_new_symbol(SYM_Indeterminate);
    if (gamma_is_neg_infinity(arg))              return expr_new_symbol(SYM_Indeterminate);

#ifdef USE_MPFR
    /* 4. Arbitrary-precision real. */
    if (arg->type == EXPR_MPFR) {
        mpfr_prec_t prec = mpfr_get_prec(arg->data.mpfr);
        Expr* out = expr_new_mpfr_bits(prec);
        const bool unfl_prior = mpfr_underflow_p() != 0;   /* keep a caller's flag */
        mpfr_clear_underflow();
        mpfr_gamma(out->data.mpfr, arg->data.mpfr, MPFR_RNDN);
        const bool unfl = mpfr_underflow_p() != 0;
        if (unfl_prior) mpfr_set_underflow();
        /* A pole is an integer <= 0 and nothing else. Any other non-finite
         * value is past MPFR's exponent range: Overflow[] with General::ovfl
         * (N[Gamma[5000000000/3], 20] was ComplexInfinity), and a zero --
         * Gamma has none -- is Underflow[] (Gamma[-1.5*^9 + 0.5`20]). */
        if (mpfr_integer_p(arg->data.mpfr) && mpfr_sgn(arg->data.mpfr) <= 0) {
            expr_free(out); return expr_new_symbol(SYM_ComplexInfinity);
        }
        if (!mpfr_number_p(out->data.mpfr)) return numeric_sanitize_nonfinite(out);
        if (mpfr_zero_p(out->data.mpfr) || unfl) return numeric_underflow_if_zero(out);
        return out;
    }
#endif

    return NULL; /* leave symbolic */
}

/* ------------------------------------------------------------------ */
/* Exact path: Gamma[n, z] for positive integer n (finite closed form)*/
/* ------------------------------------------------------------------ */

/* Largest positive integer first argument for which we expand the
 * incomplete gamma into its (degree n-1) polynomial form. Beyond this
 * the expansion is more noise than help, so we leave it symbolic. */
#define GAMMA_INT_EXPAND_CAP 1000

/* For positive integer n, Gamma[n, z] = (n-1)! e^{-z} Sum_{k=0}^{n-1} z^k/k!
 *                                      = e^{-z} Sum_{k=0}^{n-1} c_k z^k,
 * with the integer coefficient c_k = (n-1)!/k!. Builds the symbolic
 * expression and evaluates it (so exact z stays exact: Gamma[2,3] -> 4/E^3,
 * symbolic z reduces: Gamma[2,x] -> (1+x)/E^x). Returns NULL if n is out of
 * range. The coefficients are computed with GMP so large n stay exact. */
static Expr* gamma_incomplete_int(int64_t n, Expr* z) {
    if (n < 1 || n > GAMMA_INT_EXPAND_CAP) return NULL;

    /* Integer coefficients c_k = (n-1)!/k!, built from the top down:
     *   c_{n-1} = 1,  c_{k} = c_{k+1} * (k+1). */
    size_t terms = (size_t)n;
    Expr** sum = (Expr**)malloc(terms * sizeof(Expr*));
    if (!sum) return NULL;

    mpz_t c;
    mpz_init_set_ui(c, 1);                       /* c_{n-1} = 1 */
    for (int64_t k = n - 1; k >= 0; k--) {
        Expr* coeff = expr_bigint_normalize(expr_new_bigint_from_mpz(c));
        Expr* term;
        if (k == 0) {
            term = coeff;                        /* z^0 = 1 */
        } else {
            Expr* zk = expr_new_function(expr_new_symbol(SYM_Power),
                          (Expr*[]){ expr_copy(z), expr_new_integer(k) }, 2);
            term = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ coeff, zk }, 2);
        }
        sum[k] = term;
        if (k > 0) mpz_mul_ui(c, c, (unsigned long)k); /* c_{k-1} = c_k * k */
    }
    mpz_clear(c);

    Expr* poly = (terms == 1)
        ? sum[0]
        : expr_new_function(expr_new_symbol(SYM_Plus), sum, terms);
    free(sum);

    /* e^{-z} = Exp[-z]. */
    Expr* nz  = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy(z) }, 2));
    Expr* exp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Exp), &nz, 1));

    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ exp, poly }, 2));
}

/* Gamma[p/2, z] for odd p > 0, p/2 <= GAMMA_INT_EXPAND_CAP: the closed form
 *   Gamma(p/2, z) = A Sqrt[Pi] Erfc[Sqrt[z]] + E^-z Sum_j c_j z^(j/2)
 * from Gamma(1/2, z) = Sqrt[Pi] Erfc[Sqrt[z]] by the recurrence
 *   Gamma(b + 1, z) = b Gamma(b, z) + z^b E^-z
 * run up (b = 1/2, 3/2, ...) to p/2, on the exact rational coefficients A, c_j:
 * Gamma[1/2, x] = Sqrt[Pi] Erfc[Sqrt[x]], Gamma[3/2, x] = Sqrt[x]/E^x +
 * Sqrt[Pi] Erfc[Sqrt[x]]/2, shaped like the integer orders' E^-z (poly).
 * Every piece is on the principal branch of Sqrt[z], so the form holds for
 * complex z. NULL when a is not such a half-integer. */
static Expr* gamma_incomplete_half_int(const Expr* a, Expr* z) {
    int64_t p, d;
    if (!is_rational(a, &p, &d) || d != 2) return NULL;
    /* Positive orders only, as for the integers: a negative half-integer's
     * form is a difference of two terms ~ z^(-1/2) E^-z that cancel to the
     * value ~ z^(a-1) E^-z, so numericalising it (N, or a machine z) would
     * lose ~ (1/2 - a) log10|z| digits, where the kernels lose none. */
    if (p < 1 || p > 2 * GAMMA_INT_EXPAND_CAP) return NULL;
    /* c[(j - 1) / 2] is the coefficient of z^(j/2), j odd, 1 <= j <= p - 2 */
    int64_t lo = 1, hi = p - 2;
    size_t nc = (size_t)((hi >= lo) ? (hi - lo) / 2 + 1 : 0);
    mpq_t A, b, *c = nc ? (mpq_t*)malloc(nc * sizeof(mpq_t)) : NULL;
    mpq_init(A); mpq_init(b);
    mpq_set_ui(A, 1, 1);
    for (size_t k = 0; k < nc; k++) mpq_init(c[k]);
    #define GH_IDX(j) ((size_t)(((j) - lo) / 2))
    for (int64_t q = 1; q < p; q += 2) {          /* up: b = q/2 -> b + 1 */
        mpq_set_si(b, q, 2);
        mpq_mul(A, A, b);
        for (size_t k = 0; k < nc; k++) mpq_mul(c[k], c[k], b);
        mpq_set_ui(b, 1, 1);
        mpq_add(c[GH_IDX(q)], c[GH_IDX(q)], b);   /* + z^(q/2) E^-z */
    }
    #undef GH_IDX
    Expr** terms = (Expr**)malloc((nc ? nc : 1) * sizeof(Expr*));
    size_t nt = 0;
    for (size_t k = 0; k < nc; k++) {
        if (mpq_sgn(c[k]) == 0) continue;
        int64_t j = lo + 2 * (int64_t)k;
        terms[nt++] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
            make_rational_mpz(mpq_numref(c[k]), mpq_denref(c[k])),
            expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                expr_copy(z), make_rational(j, 2) }, 2) }, 2);
    }
    Expr* erfc_part = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
        make_rational_mpz(mpq_numref(A), mpq_denref(A)),
        expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
            expr_new_symbol(SYM_Pi), make_rational(1, 2) }, 2),
        expr_new_function(expr_new_symbol(SYM_Erfc), (Expr*[]){
            expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                expr_copy(z), make_rational(1, 2) }, 2) }, 1) }, 3);
    Expr* out;
    if (nt == 0) {
        free(terms);
        out = erfc_part;
    } else {
        Expr* poly = (nt == 1) ? terms[0]
                               : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
        free(terms);
        Expr* ez = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
            expr_new_symbol(SYM_E),
            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                expr_new_integer(-1), expr_copy(z) }, 2) }, 2);
        out = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ ez, poly }, 2),
            erfc_part }, 2);
    }
    for (size_t k = 0; k < nc; k++) mpq_clear(c[k]);
    free(c);
    mpq_clear(A); mpq_clear(b);
    return eval_and_free(out);
}

#ifdef USE_MPFR
/* Decompose a numeric value into borrowed (re, im) parts. A plain real value
 * yields (value, shared zero); a Complex[..] yields its two parts. */
static void gamma_decompose(Expr* v, Expr* zero, Expr** re, Expr** im) {
    Expr *r, *i;
    if (is_complex(v, &r, &i)) { *re = r; *im = i; }
    else { *re = v; *im = zero; }
}
#endif

/* ------------------------------------------------------------------ */
/* Gamma[a, z]  (upper incomplete gamma)                              */
/* ------------------------------------------------------------------ */

/* True when pred[f[a]] evaluates to True (f = NULL: pred[a]). Certified by the
 * predicate itself (Positive/NonPositive decide the sign exactly), so an
 * undecidable or symbolic argument reads as false. */
static bool gamma_pred_of(const char* pred, const char* f, const Expr* a) {
    Expr* arg = expr_copy((Expr*)a);
    if (f) arg = expr_new_function(expr_new_symbol(f), &arg, 1);
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(pred), &arg, 1));
    bool t = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return t;
}

/* ------------------------------------------------------------------ */
/* Machine Gamma[a, z]: the helper behind the scalar, NDArray / packed  */
/* and Compile[] surfaces                                              */
/* ------------------------------------------------------------------ */

/* x^a e^-x for x > 0, real a.  pow and exp are each within an ulp whatever
 * the size of their result, so their product is the fast route while both
 * factors are normal doubles; when one is not (Gamma[3.5, 800.]: e^-800
 * underflows, the product does not) the exponent a log x - x is carried as a
 * double-double, so it loses no digits to the exponential's argument either.
 * False outside the normal double range. */
static bool gu_pref(double a, double x, double* out) {
    double xa = pow(x, a), ex = exp(-x);
    if (isfinite(xa) && xa >= DBL_MIN && ex >= DBL_MIN) {
        *out = xa * ex;
        return isfinite(*out) && *out >= DBL_MIN;
    }
    sdd y = sdd_sub(sdd_mul_d(sdd_log(sdd_from(x)), a), sdd_from(x));
    if (!(y.hi < 709.0) || !(y.hi > -708.0)) return false;
    sdd e = sdd_exp(y);
    *out = e.hi + e.lo;
    return isfinite(*out) && *out >= DBL_MIN;
}

/* Legendre's continued fraction (DLMF 8.9.2) for Gamma(a, x) / (x^a e^-x),
 *     1/(b_0 + a_1/(b_1 + a_2/(b_2 + ...))),  b_i = x + 2i + 1 - a,
 *                                             a_i = -i (i - a),
 * fast for x >= a + 1.  Forward Lentz locates the depth at which it has
 * converged; the value is then evaluated BACKWARD from a few levels deeper,
 * which damps the roundings instead of multiplying one into the result per
 * level (forward Lentz lost 17 ulps at Gamma[0.56, 1.68]).  A fraction that
 * has not converged in GU_CF_MAX levels declines (to arb).  A positive integer
 * a terminates the fraction (a_a = 0). */
#define GU_CF_MAX 200
static bool gu_cf(double a, double x, double* h_out) {
    const double TINY = 1e-300;
    double b = x + 1.0 - a, c = 1.0 / TINY, d = 1.0 / b;
    if (!isfinite(d)) return false;
    int depth = -1;
    for (int i = 1; i <= GU_CF_MAX; i++) {
        double an = -(double)i * ((double)i - a);
        b += 2.0;
        d = an * d + b; if (fabs(d) < TINY) d = TINY;
        c = b + an / c; if (fabs(c) < TINY) c = TINY;
        d = 1.0 / d;
        if (fabs(d * c - 1.0) < 1e-15) { depth = i; break; }
    }
    if (depth < 0) return false;
    int N = depth + depth / 4 + 8;
    double t = 0.0;
    for (int i = N; i >= 1; i--) {
        double an = -(double)i * ((double)i - a);
        double bi = x + 2.0 * i + 1.0 - a;
        double den = bi + t;
        if (den == 0.0) return false;
        t = an / den;
    }
    double h = 1.0 / (x + 1.0 - a + t);
    if (!isfinite(h) || !(h > 0.0)) return false;
    *h_out = h;
    return true;
}

/* The lower series gamma(a, x) / (x^a e^-x) = sum_n x^n / (a (a+1) ... (a+n))
 * (DLMF 8.7.1), a > 0: every term positive, so it is accurate; false when it
 * has not converged in 2000 terms (x close to a huge a). */
static bool gu_series(double a, double x, double* out) {
    double ap = a, del = 1.0 / a, sum = del;
    for (int n = 1; n <= 2000; n++) {
        ap += 1.0;
        del *= x / ap;
        sum += del;
        if (fabs(del) < fabs(sum) * 1e-17) { *out = sum; return true; }
    }
    return false;
}

/* gamma*(a, x)-form series: Gamma(a, x) = Gamma(a) - x^a sum_n (-x)^n / (n! (a + n))
 * (DLMF 8.7.1 with 8.2.6), any non-integer a, for small x where the alternating
 * terms fall at once.  *mag gets the larger operand of the subtraction. */
static bool gu_series_alt(double a, double x, double* out, double* mag) {
    double g = tgamma(a), t = pow(x, a);
    if (!isfinite(g) || !isfinite(t) || g == 0.0) return false;
    double term = 1.0, sum = 1.0 / a;
    for (int n = 1; n <= 200; n++) {
        term *= -x / n;
        double d = term / (a + n);
        sum += d;
        if (fabs(d) < fabs(sum) * 1e-17) {
            *out = g - t * sum;
            *mag = fmax(fabs(g), fabs(t * sum));
            return true;
        }
    }
    return false;
}

/* Gamma(a, x), real a and x > 0 (the value is then positive).  Each route is
 * taken only where it is accurate to a few ulps: the fraction where it
 * converges in few levels, a series only where its subtraction from Gamma(a)
 * amplifies the rounding at most 4x.  Anything else declines, and the caller
 * asks arb. */
static bool gu_real(double a, double x, double* out) {
    double p, h, v, mag;
    if (!gu_pref(a, x, &p)) return false;
    bool done = false;
    if (x >= a + 1.0) {
        done = gu_cf(a, x, &h);
        if (done) *out = p * h;
    }
    if (!done && a > 0.0 && x < a + 1.0 && gu_series(a, x, &h)) {
        double g = tgamma(a), r = g - p * h;
        if (isfinite(g) && 4.0 * r >= g + p * h) { *out = r; done = true; }
    }
    if (!done && x <= 2.0 && a != floor(a) && gu_series_alt(a, x, &v, &mag) &&
        4.0 * fabs(v) >= mag) {
        *out = v;
        done = true;
    }
    /* the fraction converges for every x > 0, more slowly below a + 1 */
    if (!done && x < a + 1.0 && gu_cf(a, x, &h)) { *out = p * h; done = true; }
    return done && isfinite(*out) && *out >= DBL_MIN;
}

bool gamma_upper_machine(double ar, double ai, double zr, double zi, double* rr, double* ri) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(zr) || !isfinite(zi)) return false;
    bool real = ai == 0.0 && zi == 0.0;
    if (real && zr > 0.0) {
        double v;
        if (gu_real(ar, zr, &v)) { *rr = v; *ri = 0.0; return true; }
    } else if (real && zr == 0.0) {
        /* Gamma(a, 0) = Gamma(a) for a > 0; Re a <= 0 is a pole (declined) */
        if (!(ar > 0.0)) return false;
        double g = tgamma(ar);
        if (!isfinite(g) || g < DBL_MIN) return false;
        *rr = g; *ri = 0.0;
        return true;
    }
    /* complex arguments, z < 0, and whatever the double routes declined:
     * arb, from a certified ball */
    double vr, vi;
    if (!flint_gamma_upper_d(ar, ai, zr, zi, &vr, &vi)) return false;
    /* real (a, x > 0), and a positive integer a with x < 0 ((n-1)! e^-x times
     * a polynomial): the value is real, drop the ball's imaginary residue */
    if (real && (zr > 0.0 || (ar >= 1.0 && ar == floor(ar)))) vi = 0.0;
    double big = fmax(fabs(vr), fabs(vi));
    if (big != 0.0 && big < DBL_MIN) return false;    /* extended exponent: MPFR */
    if (fabs(vr) < DBL_MIN) vr = 0.0;
    if (fabs(vi) < DBL_MIN) vi = 0.0;
    *rr = vr; *ri = vi;
    return true;
}

/* x^a e^-x / Gamma(a) for real a > 0, x > 0 (the regularized prefactor): Gamma(a) as a
 * double up to a = 170, the log-gamma form beyond.  False when the result is not a
 * normal double (the caller declines to the MPFR route, which keeps the exponent). */
static bool gr_pref(double a, double x, double* out) {
    double p;
    if (a <= 170.0 && gu_pref(a, x, &p)) {
        double g = tgamma(a);
        if (isfinite(g) && g > 0.0) {
            *out = p / g;
            return isfinite(*out) && *out >= DBL_MIN;
        }
    }
    sdd y = sdd_sub(sdd_mul_d(sdd_log(sdd_from(x)), a), sdd_from(x));
    double e = y.hi + y.lo - lgamma(a);
    if (!(e > -707.0) || !(e < 709.0)) return false;
    *out = exp(e);
    return isfinite(*out) && *out >= DBL_MIN;
}

/* Regularized P(a, x) and Q(a, x) = 1 - P, real a > 0, 0 <= x <= Infinity, each as
 * accurate (relatively) as its size allows: the positive-term lower series below
 * a + 1 (P directly), Legendre's fraction above (Q directly), the other by
 * complement. False when a route declines. */
static bool gr_pq(double a, double x, double* P, double* Q) {
    if (x == 0.0) { *P = 0.0; *Q = 1.0; return true; }
    if (isinf(x)) { *P = 1.0; *Q = 0.0; return true; }
    double pref, h;
    if (!gr_pref(a, x, &pref)) return false;
    if (x < a + 1.0) {
        if (!gu_series(a, x, &h)) return false;
        *P = pref * h; *Q = 1.0 - *P;
    } else {
        if (!gu_cf(a, x, &h)) return false;
        *Q = pref * h; *P = 1.0 - *Q;
    }
    return true;
}

bool gamma_reg_diff_machine(double a, double z0, double z1, double* out) {
    if (!(a > 0.0) || !isfinite(a) || !(z0 >= 0.0) || !(z1 >= 0.0) || isnan(z0) || isnan(z1))
        return false;
    double sign = 1.0, P0, Q0, P1, Q1;
    if (z0 > z1) { double t = z0; z0 = z1; z1 = t; sign = -1.0; }
    if (z0 == z1) { *out = 0.0; return true; }
    if (!gr_pq(a, z0, &P0, &Q0) || !gr_pq(a, z1, &P1, &Q1)) return false;
    double v = (z0 >= a + 1.0) ? Q0 - Q1 : P1 - P0;     /* Q(z0) - Q(z1) = P(z1) - P(z0) */
    if (!isfinite(v)) return false;
    *out = sign * v;
    return true;
}

/* A machine-number leaf or a Complex of two (re, im in v), with whether any
 * part is inexact and whether it was a Complex.  An MPFR part is not machine. */
static bool gamma_machine_parts(const Expr* e, double v[2], bool* inexact, bool* cplx) {
    *cplx = false;
    v[1] = 0.0;
    if (sf_machine_leaf(e, &v[0], inexact)) return true;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Complex &&
        e->data.function.arg_count == 2) {
        bool a, b;
        if (!sf_machine_leaf(e->data.function.args[0], &v[0], &a) ||
            !sf_machine_leaf(e->data.function.args[1], &v[1], &b)) return false;
        *inexact = a || b;
        *cplx = true;
        return true;
    }
    return false;
}

/* 1 for an exact zero, 2 for an inexact one (0. or an MPFR zero), else 0. */
static int gamma_zero_kind(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_INTEGER) return e->data.integer == 0 ? 1 : 0;
    if (e->type == EXPR_REAL) return e->data.real == 0.0 ? 2 : 0;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_zero_p(e->data.mpfr) ? 2 : 0;
#endif
    return 0;
}

static Expr* gamma_two_arg(Expr* a, Expr* z) {
    /* 1. Gamma[a, 0], z an exact or an inexact zero.  Gamma(a, z) ~ -z^a/a as
     * z -> 0 (|z^a| = |z|^Re a e^(-Im a Arg z)), so (values as the reference
     * gives them):
     *   a = 0             Gamma(0, z) = E1(z) ~ -Log z: Infinity, for exact
     *                     and inexact zeros alike;
     *   Re a < 0          ComplexInfinity;
     *   Re a = 0, a != 0  (numeric a) z^a stays bounded and winds:
     *                     Indeterminate (Gamma[I, 0], Gamma[2 I, 0.]);
     *   Re a > 0          Gamma[a] at an exact zero (an inexact zero goes on
     *                     to the numeric kernels below).
     * A symbolic a whose real part is not provably positive stays unevaluated
     * (Gamma[1 + a^2, 0], Gamma[E^a, 0]); a provably positive one collapses
     * (Gamma[Pi, 0], Refine[Gamma[a, 0], a > 0]).  A real leaf is decided by
     * its sign directly, without the predicate evaluations. */
    int zk = gamma_zero_kind(z);
    if (zk) {
        if (gamma_zero_kind(a)) return expr_new_symbol(SYM_Infinity);
        int64_t an, ad;
        int leaf_sign = 2;                           /* 2: not a real leaf */
        if (is_rational(a, &an, &ad)) leaf_sign = (an > 0) - (an < 0);
        else if (a->type == EXPR_REAL) leaf_sign = (a->data.real > 0) - (a->data.real < 0);
#ifdef USE_MPFR
        else if (a->type == EXPR_MPFR) leaf_sign = mpfr_sgn(a->data.mpfr);
#endif
        if (leaf_sign != 2 && leaf_sign < 0) return expr_new_symbol(SYM_ComplexInfinity);
        bool collapse = (leaf_sign == 1);
        if (leaf_sign == 2) {
            if (gamma_pred_of("Positive", "Re", a)) collapse = true;
            else if (gamma_pred_of("Negative", "Re", a))
                return expr_new_symbol(SYM_ComplexInfinity);
            else if (expr_is_numeric_quantity(a) && gamma_pred_of("PossibleZeroQ", "Re", a))
                return expr_new_symbol(SYM_Indeterminate);
            else
                return NULL;
        }
        if (collapse && zk == 1) {
            Expr* ga = expr_copy(a);
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Gamma), &ga, 1));
        }
        /* an inexact zero with Re a > 0: the numeric kernels below */
    }
    if (gamma_is_symbol(z, "Infinity")) return expr_new_integer(0); /* Gamma[a, Inf] = 0 */

    /* Positive integer a: finite closed form (covers Gamma[1, z] = E^-z).
     * Only for symbolic / exact z -- inexact z falls through to the fast
     * numeric path below rather than building a float polynomial. */
    if (a->type == EXPR_INTEGER && a->data.integer >= 1 && !gamma_is_inexact(z)) {
        Expr* closed = gamma_incomplete_int(a->data.integer, z);
        if (closed) return closed;
    }
    /* (arg_is_inexact, not gamma_is_inexact: a machine complex z must reach
     * the numeric kernels -- a negative half-integer order's closed form
     * cancels to ~ z^(a-1) E^-z, which machine arithmetic cannot carry) */
    if (!arg_is_inexact(z) && !arg_is_inexact(a)) {
        Expr* closed = gamma_incomplete_half_int(a, z);
        if (closed) return closed;
    }

    /* 2a. Machine arguments: the shared helper (gamma_upper_machine), so the
     *     scalar answer is bit-for-bit the packed / NDArray / Compile one.  A
     *     decline (overflow, a value below DBL_MIN, a pole) falls through to
     *     the MPFR routes below, which keep an extended exponent. */
    {
        double av[2] = { 0.0, 0.0 }, zv[2] = { 0.0, 0.0 };
        bool ia = false, iz = false, ca = false, cz = false;
        if (gamma_machine_parts(a, av, &ia, &ca) && gamma_machine_parts(z, zv, &iz, &cz) &&
            (ia || iz)) {
            double rr, ri;
            if (gamma_upper_machine(av[0], av[1], zv[0], zv[1], &rr, &ri))
                return (!ca && !cz && ri == 0.0) ? expr_new_real(rr)
                                                  : sf_machine_complex_result(rr, ri);
        }
    }

#ifdef USE_MPFR
    /* 2. Numeric real path -- needs at least one inexact operand so we do
     *    not silently turn exact Gamma[2, 3] into a float. */
    if (gamma_is_inexact(a) || gamma_is_inexact(z)) {
        mpfr_prec_t prec = gamma_work_prec(a, z);
        mpfr_t av, zv, rv;
        mpfr_init2(av, prec); mpfr_init2(zv, prec); mpfr_init2(rv, prec);
        bool ok = gamma_set_mpfr(av, a) && gamma_set_mpfr(zv, z);
        Expr* out = NULL;
        if (ok) {
            /* Large positive z: the asymptotic series (gcx_upper_asym) in a
             * handful of terms.  mpfr_gamma_inc there is far too slow:
             * Gamma[1/3, 27000.] did not return in 5 s, which stalled
             * PossibleZeroQ on the residual of Integrate[E^-x^3, x]. */
            bool asym_done = false;
            mpfr_prec_t wp = prec + 64;
            if (mpfr_sgn(zv) > 0 && mpfr_get_d(zv, MPFR_RNDN) > (double)wp &&
                mpfr_get_d(zv, MPFR_RNDN) > 4.0 * (fabs(mpfr_get_d(av, MPFR_RNDN)) + 1.0)) {
                gcx ga, gz, gg;
                gcx_init(&ga, wp); gcx_init(&gz, wp); gcx_init(&gg, wp);
                mpfr_set(ga.re, av, GRND); mpfr_set_ui(ga.im, 0, GRND);
                mpfr_set(gz.re, zv, GRND); mpfr_set_ui(gz.im, 0, GRND);
                if (gcx_upper_asym(&gg, &ga, &gz, wp) && !mpfr_nan_p(gg.re) &&
                    !mpfr_inf_p(gg.re)) {
                    mpfr_set(rv, gg.re, MPFR_RNDN);    /* real a, z > 0: real value */
                    asym_done = true;
                }
                gcx_clear(&ga); gcx_clear(&gz); gcx_clear(&gg);
            }
            if (!asym_done) mpfr_gamma_inc(rv, av, zv, MPFR_RNDN);
            if (mpfr_nan_p(rv)) {
                out = NULL;
            } else if (prec > 53) {
                out = expr_new_mpfr_copy(rv);            /* arbitrary precision */
            } else {
                /* Machine precision: collapse to a double only when it fits.
                 * Gamma[900., 1.] ~ 7.5*10^2266 overflows and Gamma[2., 800.] ~
                 * 2.9*10^-345 underflows a double; keep the 53-bit MPFR value
                 * (an extended-exponent machine number) instead of leaking
                 * inf.0 / 0.0. */
                double d = mpfr_get_d(rv, MPFR_RNDN);
                if (isfinite(d) && (d != 0.0 || mpfr_zero_p(rv)))
                    out = expr_new_real(d);              /* machine */
                else
                    out = expr_new_mpfr_copy(rv);        /* extended exponent */
            }
        }
        mpfr_clear(av); mpfr_clear(zv); mpfr_clear(rv);
        if (out) return out;
    }

    /* 3. Numeric complex path: a and/or z is complex-valued and at least one
     *    part is inexact (so exact complex like Gamma[3/2, I] stays symbolic). */
    {
        Expr* zero = expr_new_integer(0);
        Expr *are, *aim, *zre, *zim;
        gamma_decompose(a, zero, &are, &aim);
        gamma_decompose(z, zero, &zre, &zim);
        /* A real negative z gives a complex value (z^a on the principal
         * branch), which mpfr_gamma_inc reports as NaN. Send it to the
         * complex routine with a zero imaginary part rather than leaving
         * Gamma[2/9, -0.3] unevaluated. */
        bool neg_real_z = false;
        if (zim == zero) {
            mpfr_t zt; mpfr_init2(zt, 64);
            neg_real_z = gamma_set_mpfr(zt, zre) && mpfr_sgn(zt) < 0;
            mpfr_clear(zt);
        }
        bool any_complex  = (aim != zero) || (zim != zero) || neg_real_z;
        bool any_inexact  = gamma_is_inexact(are) || gamma_is_inexact(aim) ||
                            gamma_is_inexact(zre) || gamma_is_inexact(zim);
        if (any_complex && any_inexact) {
            /* Min-contagion across all inexact parts of both complex args
             * (gamma_work_prec descends into Complex and floors at 53). */
            mpfr_prec_t p = gamma_work_prec(a, z);
            /* Positive integer a and real z: Gamma(n, z) = (n-1)! e^-z
             * sum z^k/k! is real, so drop the rounding residue the complex
             * series leaves in the imaginary part. */
            bool real_value = false;
            if (neg_real_z && aim == zero) {
                mpfr_t at; mpfr_init2(at, 64);
                real_value = gamma_set_mpfr(at, are) && mpfr_integer_p(at) &&
                             mpfr_sgn(at) > 0;
                mpfr_clear(at);
            }
            /* arb's acb_hypgeom_gamma_upper, through the bridge's precision
             * ladder, at every precision (machine and arbitrary: one helper).
             * It covers the whole principal sheet -- in particular an a that
             * is a nonpositive integer with Re z <= 0 (N[Gamma[-1, I]]), where
             * the series route below needs Gamma(a), a pole, and the
             * continued fraction is invalid, and an a NEAR one, where
             * Gamma(a) - gamma(a, z) cancels to no correct digit -- and the
             * ball certifies the digits it renders.  The MPFR routes below
             * remain for a build without FLINT. */
            Expr* out = flint_num_gamma_upper(a, z);
            if (out && p <= 53) out = numeric_lower_mpfr_to_machine(out);
            if (!out) out = gamma_mpfr_inc_complex(are, aim, zre, zim, p);
            if (out && real_value && out->type == EXPR_FUNCTION &&
                out->data.function.arg_count == 2) {
                Expr* re = expr_copy(out->data.function.args[0]);
                expr_free(out);
                out = re;
            }
            if (out) { expr_free(zero); return out; }
        }
        expr_free(zero);
    }
#else
    (void)gamma_is_inexact;
#endif

    return NULL; /* leave symbolic */
}

/* ------------------------------------------------------------------ */
/* Gamma[a, z0, z1] = Gamma[a, z0] - Gamma[a, z1]                      */
/* ------------------------------------------------------------------ */

static Expr* gamma_three_arg(Expr* a, Expr* z0, Expr* z1) {
    /* Machine real a > 0 and 0 <= z0, z1: Gamma(a) times the regularized difference,
     * with no cancellation of two huge Gamma(a, z)s (Gamma[50, 0, 5.] is 1.3*10^31,
     * not a difference of 6*10^62's). */
    {
        double av[2] = { 0.0, 0.0 }, v0[2] = { 0.0, 0.0 }, v1[2] = { 0.0, 0.0 };
        bool ia = false, i0 = false, i1 = false, ca = false, c0 = false, c1 = false;
        bool inf1 = gamma_is_symbol(z1, "Infinity");
        if (gamma_machine_parts(a, av, &ia, &ca) && !ca &&
            gamma_machine_parts(z0, v0, &i0, &c0) && !c0 &&
            (inf1 || (gamma_machine_parts(z1, v1, &i1, &c1) && !c1)) &&
            (ia || i0 || i1)) {
            double r, g = tgamma(av[0]);
            if (inf1) v1[0] = INFINITY;
            if (av[0] > 0.0 && av[0] <= 170.0 && isfinite(g) &&
                gamma_reg_diff_machine(av[0], v0[0], v1[0], &r)) {
                double val = r * g;
                if (isfinite(val) && (val >= DBL_MIN || val <= -DBL_MIN || val == 0.0))
                    return expr_new_real(val);
            }
        }
    }
    Expr* g0 = expr_new_function(expr_new_symbol(SYM_Gamma),
                                 (Expr*[]){ expr_copy(a), expr_copy(z0) }, 2);
    Expr* g1 = expr_new_function(expr_new_symbol(SYM_Gamma),
                                 (Expr*[]){ expr_copy(a), expr_copy(z1) }, 2);
    Expr* diff = expr_new_function(expr_new_symbol(SYM_Subtract),
                                   (Expr*[]){ g0, g1 }, 2);
    return eval_and_free(diff);
}

/* ------------------------------------------------------------------ */
/* Builtin entry point                                                */
/* ------------------------------------------------------------------ */

/* Print a Mathematica-compatible argt diagnostic for a wrong argument count
 * and return NULL so the evaluator leaves the call unevaluated. */
static Expr* gamma_emit_argt(size_t argc) {
    mth_message("Gamma", "argt", "Gamma called with %zu argument%s; 1 or 3 arguments are expected.", argc, argc == 1 ? "" : "s");
    return NULL;
}

Expr* builtin_gamma(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** args = res->data.function.args;

    if (argc == 1 && is_interval(args[0])) {
        Expr* r = interval_apply_function("Gamma", args[0]); if (r) return r;
    }
    if (argc == 1) return gamma_one_arg(args[0]);
    if (argc == 2) return gamma_two_arg(args[0], args[1]);
    if (argc == 3) return gamma_three_arg(args[0], args[1], args[2]);
    return gamma_emit_argt(argc);
}

/* ------------------------------------------------------------------ */
/* Registration                                                       */
/* ------------------------------------------------------------------ */

void gamma_init(void) {
    symtab_add_builtin("Gamma", builtin_gamma);
    symtab_get_def("Gamma")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    /* Docstring lives in info.c (info_init). */
}
