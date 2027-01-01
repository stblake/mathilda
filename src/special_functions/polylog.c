/* Mathilda -- the polylogarithm PolyLog.
 *
 *   PolyLog[n, z]     Li_n(z) = Sum_{k>=1} z^k / k^n      (|z| < 1; analytic
 *                     continuation elsewhere, branch cut [1, Infinity))
 *   PolyLog[n, p, z]  Nielsen generalized polylogarithm S_{n,p}(z). p = 1 is
 *                     PolyLog[n + 1, z]; an inexact call evaluates where the
 *                     reference does (see polylog_nielsen): series in arb for
 *                     |z| < 1, tanh-sinh quadrature beyond, the closed form
 *                     for n <= 0.
 *
 * Evaluation is layered so each kind of argument takes the cheapest exact or
 * fastest numeric route, mirroring src/gamma.c and src/zeta.c:
 *
 *   exact special values (any z) ->  closed forms
 *       PolyLog[n, 0]  = 0
 *       PolyLog[1, z]  = -Log[1 - z]
 *       PolyLog[0, z]  = z/(1 - z)
 *       PolyLog[-m, z] = Eulerian-number rational function   (m >= 1)
 *       PolyLog[n, 1]  = Zeta[n]                              (integer n >= 2)
 *       PolyLog[n, -1] = (2^(1-n) - 1) Zeta[n]                (integer n >= 2)
 *       PolyLog[2, 1/2] = Pi^2/12 - Log[2]^2/2
 *       PolyLog[3, 1/2] = Log[2]^3/6 - Pi^2 Log[2]/12 + 7 Zeta[3]/8
 *   numeric (>= 1 inexact operand, all numeric):
 *       real s, real -1 < z < 1   -> direct real MPFR power series (fast path)
 *       |z| <= 1/2                -> direct power series (complex MPFR)
 *       1/2 < |z|, |ln z| < 2 Pi  -> Jonquiere / zeta expansion (DLMF 25.12.11/12)
 *       otherwise                 -> stays symbolic
 *   everything else -> stays symbolic (return NULL)
 *
 * The zeta expansion needs zeta(s - k) and Gamma(1 - s).  For real order these
 * are evaluated directly with MPFR (mpfr_zeta / mpfr_gamma); for the rare
 * complex-order case they are obtained by evaluating the Zeta / Gamma builtins
 * (which carry their own arbitrary-precision complex kernels).
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "polylog.h"
#include "sym_names.h"

#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef MATHILDA_THREADS
#include <pthread.h>
#endif

#include <gmp.h>

#include "arithmetic.h"   /* is_rational, make_rational, is_complex, make_complex */
#include "numeric.h"      /* numeric_min_inexact_bits */
#include "attr.h"
#include "eval.h"          /* eval_and_free */
#include "symtab.h"
#include "flint_num_bridge.h" /* flint_num_polylog (arb acb_polylog) */
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "sf_scalar.h"       /* sf_machine_scalar_args: the machine-scalar gate */
#include "sf_machine_nielsen.h" /* sf_nielsen_c: PolyLog[n, p, z] at machine precision */
#include "sf_machine.h"      /* sf_machine_polylog: the real kernel */
#include "sf_machine_zeta.h" /* sf_polylog_c: the complex kernel */
#include "core.h"            /* tc_deadline_passed / tc_note_deadline */
#include "funcprog.h"        /* abort_protect_push / _pop */

#ifdef USE_MPFR
#include <mpfr.h>
#define PRND MPFR_RNDN
#endif

/* M_PI is POSIX, not C99 -- provide a fallback (see CLAUDE.md). */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Largest |m| for which we expand PolyLog[-m, z] into its Eulerian rational. */
#define POLYLOG_NEGINT_CAP 400L

/* ------------------------------------------------------------------ */
/* Small predicates / coercions                                        */
/* ------------------------------------------------------------------ */

/* Consulted only on the MPFR numeric path (which opens immediately below), so
 * fold it into that guard; without MPFR it is unused (-Werror=unused-function). */
#ifdef USE_MPFR
/* True if `e` is an inexact numeric leaf (Real or MPFR). */
static bool pl_is_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
    if (e->type == EXPR_MPFR) return true;
    return false;
}

/* True if `e` is an inexact numeric leaf, or a Complex[..] with an inexact
 * part -- i.e. its presence makes a PolyLog call numeric. */
static bool pl_inexact_anywhere(Expr* e) {
    if (pl_is_inexact(e)) return true;
    Expr *re, *im;
    if (is_complex(e, &re, &im)) return pl_is_inexact(re) || pl_is_inexact(im);
    return false;
}
#endif

/* Extract a strictly-exact machine integer (Integer or BigInt fitting a long). */
static bool pl_exact_int(const Expr* e, long* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) {   /* round trip: `long` is 32 bits on LLP64 */
        if ((int64_t)(long)e->data.integer != e->data.integer) return false;
        *out = (long)e->data.integer; return true;
    }
    if (e->type == EXPR_BIGINT && mpz_fits_slong_p(e->data.bigint)) {
        *out = mpz_get_si(e->data.bigint); return true;
    }
    return false;
}

/* Coerce an exact-or-real leaf to a double (Integer/Real/MPFR/BigInt/Rational).
 * Fails for complex / symbolic. */
static bool pl_to_double(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real;            return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    { *out = mpfr_get_d(e->data.mpfr, PRND); return true; }
#endif
    if (e->type == EXPR_BIGINT)  { *out = numeric_mpz_to_double(e->data.bigint); return true; }
    int64_t n, d;
    if (is_rational(e, &n, &d)) { *out = (double)n / (double)d; return true; }
    return false;
}

/* True if the order argument is (exactly, or inexactly within 1e-9 of) an
 * integer with zero imaginary part, returning that integer in *m. */
static bool pl_integer_order(const Expr* n, long* m) {
    long e;
    if (pl_exact_int(n, &e)) { *m = e; return true; }
    double v;
    if ((n->type == EXPR_REAL
#ifdef USE_MPFR
         || n->type == EXPR_MPFR
#endif
        ) && pl_to_double(n, &v)) {
        double r = floor(v + 0.5);
        if (fabs(v - r) < 1e-9 && fabs(r) < 1e15) { *m = (long)r; return true; }
    }
    return false;
}

/* True if `e` is the exact rational 1/2. */
static bool pl_is_half(const Expr* e) {
    int64_t n, d;
    return is_rational(e, &n, &d) && n == 1 && d == 2;
}

/* ------------------------------------------------------------------ */
/* Exact closed forms (symbolic; reused for inexact via evaluation)    */
/* ------------------------------------------------------------------ */

/* PolyLog[1, z] = -Log[1 - z]. */
static Expr* pl_order1(Expr* z) {
    Expr* omz = expr_new_function(expr_new_symbol(SYM_Subtract),
                    (Expr*[]){ expr_new_integer(1), expr_copy(z) }, 2);
    Expr* lg  = expr_new_function(expr_new_symbol(SYM_Log), &omz, 1);
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), lg }, 2);
    return eval_and_free(neg);
}

/* PolyLog[0, z] = z/(1 - z). */
static Expr* pl_order0(Expr* z) {
    Expr* omz = expr_new_function(expr_new_symbol(SYM_Subtract),
                    (Expr*[]){ expr_new_integer(1), expr_copy(z) }, 2);
    Expr* inv = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ omz, expr_new_integer(-1) }, 2);
    Expr* out = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_copy(z), inv }, 2);
    return eval_and_free(out);
}

/* PolyLog[-m, z] for m >= 1, the Eulerian-number rational:
 *   Li_{-m}(z) = (1/(1-z)^{m+1}) Sum_{k=0}^{m-1} A(m, k) z^{m-k},
 * with A(m, k) the Eulerian numbers, A(m,k) = (k+1)A(m-1,k) + (m-k)A(m-1,k-1).
 * Builds the symbolic expression and evaluates it (exact z -> exact rational,
 * symbolic z -> rational function, inexact z -> numeric). NULL past the cap. */
static Expr* pl_neg_order(long m, Expr* z) {
    if (m < 1 || m > POLYLOG_NEGINT_CAP) return NULL;

    /* Eulerian row A(m, 0..m-1) via the triangle recurrence (GMP, exact). */
    mpz_t* A = (mpz_t*)malloc((size_t)m * sizeof(mpz_t));
    if (!A) return NULL;
    for (long k = 0; k < m; k++) mpz_init(A[k]);
    mpz_set_ui(A[0], 1);                          /* row m = 1: A(1,0) = 1 */
    for (long r = 2; r <= m; r++) {
        /* Update row r from row r-1 in place, going high index to low. */
        for (long k = r - 1; k >= 0; k--) {
            mpz_t left;  mpz_init(left);
            if (k < r - 1) {                       /* (k+1) A(r-1, k) */
                mpz_mul_ui(left, A[k], (unsigned long)(k + 1));
            }
            if (k >= 1) {                          /* + (r-k) A(r-1, k-1) */
                mpz_addmul_ui(left, A[k - 1], (unsigned long)(r - k));
            }
            mpz_set(A[k], left);
            mpz_clear(left);
        }
    }

    /* numerator = Sum_{k=0}^{m-1} A(m,k) z^{m-k}. */
    Expr** terms = (Expr**)malloc((size_t)m * sizeof(Expr*));
    if (!terms) { for (long k = 0; k < m; k++) mpz_clear(A[k]); free(A); return NULL; }
    for (long k = 0; k < m; k++) {
        Expr* coeff = expr_bigint_normalize(expr_new_bigint_from_mpz(A[k]));
        long pw = m - k;                           /* exponent m-k, >= 1 */
        Expr* zk = expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ expr_copy(z), expr_new_integer(pw) }, 2);
        terms[k] = expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ coeff, zk }, 2);
        mpz_clear(A[k]);
    }
    free(A);

    Expr* numer = (m == 1) ? terms[0]
                  : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)m);
    free(terms);

    /* denom^{-1} = (1 - z)^{-(m+1)}. */
    Expr* omz = expr_new_function(expr_new_symbol(SYM_Subtract),
                    (Expr*[]){ expr_new_integer(1), expr_copy(z) }, 2);
    Expr* denom = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ omz, expr_new_integer(-(m + 1)) }, 2);

    Expr* out = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ numer, denom }, 2);
    return eval_and_free(out);
}

/* PolyLog[n, 1] = Zeta[n] (integer n >= 2). */
static Expr* pl_at_one(long n) {
    Expr* z = expr_new_function(expr_new_symbol(SYM_Zeta),
                  (Expr*[]){ expr_new_integer(n) }, 1);
    return eval_and_free(z);
}

/* PolyLog[n, -1] = (2^(1-n) - 1) Zeta[n] = -eta(n) (integer n >= 2). */
static Expr* pl_at_minus_one(long n) {
    /* coefficient 2^(1-n) - 1 = Subtract[Power[2, 1-n], 1]. */
    Expr* pw = expr_new_function(expr_new_symbol(SYM_Power),
                   (Expr*[]){ expr_new_integer(2), expr_new_integer(1 - n) }, 2);
    Expr* coeff = expr_new_function(expr_new_symbol(SYM_Subtract),
                   (Expr*[]){ pw, expr_new_integer(1) }, 2);
    Expr* zeta = expr_new_function(expr_new_symbol(SYM_Zeta),
                   (Expr*[]){ expr_new_integer(n) }, 1);
    Expr* out = expr_new_function(expr_new_symbol(SYM_Times),
                   (Expr*[]){ coeff, zeta }, 2);
    return eval_and_free(out);
}

/* PolyLog[2, 1/2] = Pi^2/12 - Log[2]^2/2. */
static Expr* pl_two_half(void) {
    Expr* pi2 = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_symbol(SYM_Pi), expr_new_integer(2) }, 2);
    Expr* t1 = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ make_rational(1, 12), pi2 }, 2);
    Expr* log2 = expr_new_function(expr_new_symbol(SYM_Log),
                    (Expr*[]){ expr_new_integer(2) }, 1);
    Expr* log2sq = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ log2, expr_new_integer(2) }, 2);
    Expr* t2 = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ make_rational(-1, 2), log2sq }, 2);
    Expr* out = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ t1, t2 }, 2);
    return eval_and_free(out);
}

/* PolyLog[3, 1/2] = Log[2]^3/6 - Pi^2 Log[2]/12 + 7 Zeta[3]/8. */
static Expr* pl_three_half(void) {
    Expr* log2a = expr_new_function(expr_new_symbol(SYM_Log),
                    (Expr*[]){ expr_new_integer(2) }, 1);
    Expr* log2cube = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ log2a, expr_new_integer(3) }, 2);
    Expr* t1 = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ make_rational(1, 6), log2cube }, 2);

    Expr* pi2 = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_symbol(SYM_Pi), expr_new_integer(2) }, 2);
    Expr* log2b = expr_new_function(expr_new_symbol(SYM_Log),
                    (Expr*[]){ expr_new_integer(2) }, 1);
    Expr* t2 = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ make_rational(-1, 12), pi2, log2b }, 3);

    Expr* zeta3 = expr_new_function(expr_new_symbol(SYM_Zeta),
                    (Expr*[]){ expr_new_integer(3) }, 1);
    Expr* t3 = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ make_rational(7, 8), zeta3 }, 2);

    Expr* out = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ t1, t2, t3 }, 3);
    return eval_and_free(out);
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ */
/* Complex-MPFR toolkit (pairs of mpfr_t; no MPC library available).   */
/* Mirrors the `zcx` helpers in src/zeta.c -- alias-safe, explicit      */
/* working precision `p`.                                               */
/* ------------------------------------------------------------------ */

typedef struct { mpfr_t re, im; } pcx;

static void pcx_init(pcx* z, mpfr_prec_t p) { mpfr_init2(z->re, p); mpfr_init2(z->im, p); }
static void pcx_clear(pcx* z)               { mpfr_clear(z->re);    mpfr_clear(z->im);    }
static void pcx_set(pcx* d, const pcx* s)   { mpfr_set(d->re, s->re, PRND); mpfr_set(d->im, s->im, PRND); }

static void pcx_add(pcx* out, const pcx* a, const pcx* b) {
    mpfr_add(out->re, a->re, b->re, PRND);
    mpfr_add(out->im, a->im, b->im, PRND);
}

static void pcx_abs(mpfr_t mag, const pcx* z) { mpfr_hypot(mag, z->re, z->im, PRND); }

static void pcx_mul(pcx* out, const pcx* a, const pcx* b, mpfr_prec_t p) {
    mpfr_t ac, bd, ad, bc;
    mpfr_inits2(p, ac, bd, ad, bc, (mpfr_ptr)0);
    mpfr_mul(ac, a->re, b->re, PRND);
    mpfr_mul(bd, a->im, b->im, PRND);
    mpfr_mul(ad, a->re, b->im, PRND);
    mpfr_mul(bc, a->im, b->re, PRND);
    mpfr_sub(out->re, ac, bd, PRND);
    mpfr_add(out->im, ad, bc, PRND);
    mpfr_clears(ac, bd, ad, bc, (mpfr_ptr)0);
}

/* out = a * r, r a real scalar. */
static void pcx_mul_r(pcx* out, const pcx* a, const mpfr_t r) {
    mpfr_mul(out->re, a->re, r, PRND);
    mpfr_mul(out->im, a->im, r, PRND);
}

/* out = a / r, r a real scalar. */
static void pcx_div_r(pcx* out, const pcx* a, const mpfr_t r) {
    mpfr_div(out->re, a->re, r, PRND);
    mpfr_div(out->im, a->im, r, PRND);
}

static void pcx_exp(pcx* out, const pcx* z, mpfr_prec_t p) {
    mpfr_t ea, c, s;
    mpfr_inits2(p, ea, c, s, (mpfr_ptr)0);
    mpfr_exp(ea, z->re, PRND);
    mpfr_sin_cos(s, c, z->im, PRND);
    mpfr_mul(out->re, ea, c, PRND);
    mpfr_mul(out->im, ea, s, PRND);
    mpfr_clears(ea, c, s, (mpfr_ptr)0);
}

/* out = Log(z), principal branch: ln|z| + i Arg(z). */
static void pcx_log(pcx* out, const pcx* z, mpfr_prec_t p) {
    mpfr_t mag, ang;
    mpfr_inits2(p, mag, ang, (mpfr_ptr)0);
    mpfr_hypot(mag, z->re, z->im, PRND);
    mpfr_atan2(ang, z->im, z->re, PRND);
    mpfr_log(out->re, mag, PRND);
    mpfr_set(out->im, ang, PRND);
    mpfr_clears(mag, ang, (mpfr_ptr)0);
}

/* out = sin(z) = sin(a)cosh(b) + i cos(a)sinh(b). */
static void pcx_sin(pcx* out, const pcx* z, mpfr_prec_t p) {
    mpfr_t sa, ca, chb, shb;
    mpfr_inits2(p, sa, ca, chb, shb, (mpfr_ptr)0);
    mpfr_sin_cos(sa, ca, z->re, PRND);
    mpfr_sinh_cosh(shb, chb, z->im, PRND);
    mpfr_mul(out->re, sa, chb, PRND);
    mpfr_mul(out->im, ca, shb, PRND);
    mpfr_clears(sa, ca, chb, shb, (mpfr_ptr)0);
}

/* out = base^expo (principal branch) = exp(expo * Log(base)). */
static void pcx_pow(pcx* out, const pcx* base, const pcx* expo, mpfr_prec_t p) {
    pcx lg, prod;
    pcx_init(&lg, p); pcx_init(&prod, p);
    pcx_log(&lg, base, p);
    pcx_mul(&prod, expo, &lg, p);
    pcx_exp(out, &prod, p);
    pcx_clear(&lg); pcx_clear(&prod);
}

/* ------------------------------------------------------------------ */
/* MPFR coercion / result builders                                     */
/* ------------------------------------------------------------------ */

/* Set an already-init2'd mpfr from an exact-or-real leaf. */
static bool pl_set_mpfr(mpfr_t out, const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: mth_mpfr_set_i64(out, e->data.integer, PRND); return true;
        case EXPR_REAL:    mpfr_set_d (out, e->data.real,          PRND); return true;
        case EXPR_BIGINT:  mpfr_set_z (out, e->data.bigint,        PRND); return true;
        case EXPR_MPFR:    mpfr_set   (out, e->data.mpfr,          PRND); return true;
        default: break;
    }
    int64_t n, d;
    if (is_rational(e, &n, &d)) {
        mth_mpfr_set_i64(out, n, PRND);
        mth_mpfr_div_i64(out, out, d, PRND);
        return true;
    }
    return false;
}

/* Result precision (bits) under Mathematica contagion: the minimum precision
 * among the inexact leaves of `a` and `b`, floored at machine (53). A machine
 * `Real` argument therefore forces a machine-precision result, even alongside
 * a high-precision MPFR argument: PolyLog[N[1/2], 1.3429`50] is machine, not
 * 50-digit. See numeric_min_inexact_bits. */
static mpfr_prec_t pl_out_prec(const Expr* a, const Expr* b) {
    long pa = numeric_min_inexact_bits(a);
    long pb = numeric_min_inexact_bits(b);
    long m  = (pa && pb) ? (pa < pb ? pa : pb) : (pa ? pa : pb);
    return m < 53 ? 53 : (mpfr_prec_t)m;
}

/* Build the numeric result: Real / Complex[Real,Real] at machine precision,
 * MPFR parts at arbitrary precision; `real_only` forces a real result. */
static Expr* pl_result(const mpfr_t re, const mpfr_t im,
                       mpfr_prec_t out_prec, bool real_only) {
    if (out_prec <= 53) {
        Expr* rr = expr_new_real(mpfr_get_d(re, PRND));
        if (real_only) return rr;
        return make_complex(rr, expr_new_real(mpfr_get_d(im, PRND)));
    }
    Expr* rr = expr_new_mpfr_bits(out_prec);
    mpfr_set(rr->data.mpfr, re, PRND);
    if (real_only) return rr;
    Expr* ii = expr_new_mpfr_bits(out_prec);
    mpfr_set(ii->data.mpfr, im, PRND);
    return make_complex(rr, ii);
}

/* Decompose a numeric value into borrowed (re, im); plain real -> (value, zero). */
static void pl_decompose(Expr* v, Expr* zero, Expr** re, Expr** im) {
    Expr *r, *i;
    if (is_complex(v, &r, &i)) { *re = r; *im = i; }
    else { *re = v; *im = zero; }
}

/* Fill an already-init'd pcx (precision wp) from an evaluated numeric Expr. */
static bool pl_set_pcx_from_expr(pcx* out, Expr* e) {
    if (!e) return false;
    Expr *re, *im;
    if (is_complex(e, &re, &im))
        return pl_set_mpfr(out->re, re) && pl_set_mpfr(out->im, im);
    if (pl_set_mpfr(out->re, e)) { mpfr_set_ui(out->im, 0, PRND); return true; }
    return false;
}

/* Gamma(w) into out. Real w uses mpfr_gamma; complex w routes through the
 * Gamma builtin (its arbitrary-precision Spouge kernel). */
/* TimeConstrained.  The MPFR kernels below (the power series, the Jonquiere
 * / zeta expansion, the Li_2 inversion) can run for seconds at a machine
 * argument the machine kernel declined -- PolyLog[-200.3, 0.999] summed
 * 4*10^6 terms (4 s) -- and TimeConstrained's backstop then unwound them
 * with their mpfr temporaries and the Table or compiled loop calling
 * PolyLog per element (80 MB a timeout).  So they run abort-protected
 * (pl_guard_begin / pl_guard_end) and poll pl_stop() per term; stopped, the
 * value is discarded, the timeout recorded (no jump) and the call left
 * unevaluated for the evaluator to abort -- the pattern of bessel.c.  The
 * Zeta / Gamma builtins the expansion calls per term evaluate numbers only
 * (no user code) and are short.  arb (flint_num_polylog) stays outside the
 * protection: above machine precision one call can be long, and its ladder
 * protects and polls itself at machine precision. */
static bool     g_pl_stopped = false;
static unsigned g_pl_tick = 0;
static int      g_pl_guard = 0;
static bool pl_stop(void) {
    if (g_pl_stopped) return true;
    if ((++g_pl_tick & 7u) == 0 && tc_deadline_passed()) g_pl_stopped = true;
    return g_pl_stopped;
}
static void pl_guard_begin(void) {
    if (g_pl_guard++ == 0) g_pl_stopped = false;
    abort_protect_push();
}
/* True when the guarded work was stopped (the caller discards its value). */
static bool pl_guard_end(void) {
    abort_protect_pop();
    if (--g_pl_guard > 0) return g_pl_stopped;
    if (!g_pl_stopped) return false;
    g_pl_stopped = false;
    tc_note_deadline();
    return true;
}

/* Cancellation guard of the series kernels: they run at wp = out + 64 bits,
 * so a sum whose largest term exceeds the result by more than 2^56 has lost
 * the output's digits.  PolyLog[0.5 + 10^5 I, 1.5] came out as -2.1*10^1381
 * that way (the zeta expansion's terms and Gamma(1 - s) head cancel); it now
 * declines. */
#define PL_CANCEL_BITS 56

static bool pl_gamma_cx(pcx* out, const pcx* w) {
    if (mpfr_zero_p(w->im)) {
        mpfr_gamma(out->re, w->re, PRND);
        mpfr_set_ui(out->im, 0, PRND);
        return mpfr_number_p(out->re);
    }
    Expr* arg = make_complex(expr_new_mpfr_copy(w->re), expr_new_mpfr_copy(w->im));
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Gamma), &arg, 1));
    bool ok = pl_set_pcx_from_expr(out, r);
    expr_free(r);
    return ok && mpfr_number_p(out->re) && mpfr_number_p(out->im);
}

/* Raw complex zeta(w) via the Zeta builtin. The builtin's Euler-Maclaurin
 * kernel is only well-conditioned for Re(w) >= 1/2; callers must reflect first
 * for the left half-plane (see pl_zeta_cx). */
static bool pl_zeta_eval_raw(pcx* out, const pcx* w) {
    Expr* arg = make_complex(expr_new_mpfr_copy(w->re), expr_new_mpfr_copy(w->im));
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Zeta), &arg, 1));
    bool ok = pl_set_pcx_from_expr(out, r);
    expr_free(r);
    return ok && mpfr_number_p(out->re) && mpfr_number_p(out->im);
}

/* zeta(w) into out (precision wp). Real w uses mpfr_zeta (reflection handled
 * internally). Complex w with Re(w) >= 1/2 calls the Zeta builtin directly;
 * for Re(w) < 1/2 the functional equation
 *   zeta(w) = 2^w pi^(w-1) sin(pi w/2) Gamma(1-w) zeta(1-w)
 * is applied -- a product with no cancellation, so it stays accurate where the
 * raw Euler-Maclaurin sum at large negative Re(w) would lose all precision.
 * Returns false on a non-finite / non-numeric result. */
static bool pl_zeta_cx(pcx* out, const pcx* w, mpfr_prec_t wp) {
    if (mpfr_zero_p(w->im)) {
        mpfr_set_ui(out->im, 0, PRND);
        /* For a real argument in the left half-plane, mpfr_zeta runs its own
         * reflection internally, which is ~5x slower than evaluating zeta on
         * the convergent right half-plane.  When w is comfortably away from an
         * integer (so neither the sin(pi w/2) zero nor the zeta(1-w) pole is in
         * play -- the polylog expansion feeds half-integer orders here) we apply
         * the functional equation ourselves, reusing the fast positive-side
         * mpfr_zeta(1-w).  Integers and near-integers fall through to the direct
         * call, which already handles the trivial zeros / pole exactly. */
        mpfr_t frac;
        mpfr_init2(frac, wp);
        mpfr_round(frac, w->re);                       /* nearest integer */
        mpfr_sub(frac, w->re, frac, PRND);             /* distance to it */
        mpfr_abs(frac, frac, PRND);
        bool near_int = mpfr_cmp_d(frac, 1e-4) < 0;
        mpfr_clear(frac);
        if (mpfr_cmp_d(w->re, 0.5) < 0 && !near_int) {
            mpfr_t omw, z1, g, sn, fac, pi, ln2, lnpi, t;
            mpfr_inits2(wp, omw, z1, g, sn, fac, pi, ln2, lnpi, t, (mpfr_ptr)0);
            mpfr_const_pi(pi, PRND);
            mpfr_set_ui(ln2, 2, PRND); mpfr_log(ln2, ln2, PRND);
            mpfr_log(lnpi, pi, PRND);
            mpfr_ui_sub(omw, 1, w->re, PRND);          /* 1 - w (> 1/2) */
            mpfr_zeta(z1, omw, PRND);                   /* fast: right half-plane */
            mpfr_gamma(g, omw, PRND);
            mpfr_mul(sn, w->re, pi, PRND);
            mpfr_div_2ui(sn, sn, 1, PRND);
            mpfr_sin(sn, sn, PRND);                     /* sin(pi w / 2) */
            mpfr_mul(fac, w->re, ln2, PRND);            /* w ln2 */
            mpfr_sub_ui(t, w->re, 1, PRND);
            mpfr_mul(t, t, lnpi, PRND);                 /* (w-1) ln pi */
            mpfr_add(fac, fac, t, PRND);
            mpfr_exp(fac, fac, PRND);                   /* 2^w pi^(w-1) */
            mpfr_mul(out->re, fac, sn, PRND);
            mpfr_mul(out->re, out->re, g, PRND);
            mpfr_mul(out->re, out->re, z1, PRND);
            mpfr_clears(omw, z1, g, sn, fac, pi, ln2, lnpi, t, (mpfr_ptr)0);
            return mpfr_number_p(out->re);
        }
        mpfr_zeta(out->re, w->re, PRND);
        return mpfr_number_p(out->re);
    }
    if (mpfr_cmp_d(w->re, 0.5) >= 0)
        return pl_zeta_eval_raw(out, w);

    /* Reflection for the left half-plane. */
    pcx omw, z1, g, sn, fac, t;
    pcx_init(&omw, wp); pcx_init(&z1, wp); pcx_init(&g, wp);
    pcx_init(&sn, wp); pcx_init(&fac, wp); pcx_init(&t, wp);
    mpfr_t pi, ln2, lnpi, h;
    mpfr_inits2(wp, pi, ln2, lnpi, h, (mpfr_ptr)0);
    mpfr_const_pi(pi, PRND);
    mpfr_set_ui(ln2, 2, PRND); mpfr_log(ln2, ln2, PRND);
    mpfr_log(lnpi, pi, PRND);

    mpfr_ui_sub(omw.re, 1, w->re, PRND);          /* 1 - w */
    mpfr_neg(omw.im, w->im, PRND);

    bool ok = pl_zeta_eval_raw(&z1, &omw) && pl_gamma_cx(&g, &omw);
    if (ok) {
        /* sin(pi w / 2). */
        mpfr_div_ui(h, pi, 2, PRND);
        mpfr_mul(t.re, w->re, h, PRND);
        mpfr_mul(t.im, w->im, h, PRND);
        pcx_sin(&sn, &t, wp);
        /* fac = 2^w pi^(w-1) = exp(w ln2 + (w-1) ln pi). */
        mpfr_mul(t.re, w->re, ln2, PRND);
        mpfr_mul(t.im, w->im, ln2, PRND);
        mpfr_set(fac.re, t.re, PRND); mpfr_set(fac.im, t.im, PRND);
        mpfr_sub_ui(t.re, w->re, 1, PRND);        /* (w-1) re */
        mpfr_mul(t.re, t.re, lnpi, PRND);
        mpfr_mul(t.im, w->im, lnpi, PRND);
        mpfr_add(fac.re, fac.re, t.re, PRND);
        mpfr_add(fac.im, fac.im, t.im, PRND);
        pcx_exp(&fac, &fac, wp);
        /* out = fac * sn * g * z1. */
        pcx_mul(out, &fac, &sn, wp);
        pcx_mul(out, out, &g, wp);
        pcx_mul(out, out, &z1, wp);
        ok = mpfr_number_p(out->re) && mpfr_number_p(out->im);
    }
    mpfr_clears(pi, ln2, lnpi, h, (mpfr_ptr)0);
    pcx_clear(&omw); pcx_clear(&z1); pcx_clear(&g);
    pcx_clear(&sn); pcx_clear(&fac); pcx_clear(&t);
    return ok;
}

/* ------------------------------------------------------------------ */
/* Numeric kernels                                                     */
/* ------------------------------------------------------------------ */

/* Direct real power series Li_s(z) = Sum_{k>=1} z^k k^-s for real s and real
 * -1 < z < 1.  Pure-MPFR fast path (no complex arithmetic). */
static Expr* pl_real_series(const Expr* sre, const Expr* zre,
                            mpfr_prec_t out_prec, mpfr_prec_t wp) {
    mpfr_t s, z, S, zk, term, kln, ks, eps, at, as;
    mpfr_inits2(wp, s, z, S, zk, term, kln, ks, eps, at, as, (mpfr_ptr)0);
    pl_set_mpfr(s, sre);
    pl_set_mpfr(z, zre);
    mpfr_set_ui(S, 0, PRND);
    mpfr_set(zk, z, PRND);                        /* z^1 */
    mpfr_set_ui(eps, 1, PRND);
    mpfr_div_2ui(eps, eps, (unsigned long)(wp > 8 ? wp - 6 : 1), PRND);

    for (unsigned long k = 1; k < 50000000UL; k++) {
        if (pl_stop()) break;
        if (k == 1) {
            mpfr_set(term, zk, PRND);             /* 1^-s = 1 */
        } else {
            mpfr_set_ui(kln, k, PRND);
            mpfr_log(kln, kln, PRND);
            mpfr_mul(ks, s, kln, PRND);
            mpfr_neg(ks, ks, PRND);
            mpfr_exp(ks, ks, PRND);               /* k^-s */
            mpfr_mul(term, zk, ks, PRND);
        }
        mpfr_add(S, S, term, PRND);
        if (k >= 3) {
            mpfr_abs(at, term, PRND);
            mpfr_abs(as, S, PRND);
            mpfr_mul(as, as, eps, PRND);
            if (mpfr_cmp(at, as) < 0) break;
        }
        mpfr_mul(zk, zk, z, PRND);
    }

    Expr* out;
    if (out_prec <= 53) {
        out = expr_new_real(mpfr_get_d(S, PRND));
    } else {
        out = expr_new_mpfr_bits(out_prec);
        mpfr_set(out->data.mpfr, S, PRND);
    }
    mpfr_clears(s, z, S, zk, term, kln, ks, eps, at, as, (mpfr_ptr)0);
    return out;
}

/* zeta(2j) at >= the caller's precision from a process-wide table (the
 * Jonquiere kernel below needs zeta(2), zeta(4), ... at every call; computing
 * them costs ~54 us each at 330 bits, the whole budget of the call).  The table
 * is rebuilt at a higher precision when one is asked for, grown on demand, and
 * guarded by a mutex in threaded builds. */
static mpfr_t* g_pl_z2j = NULL;
static unsigned long g_pl_z2j_n = 0, g_pl_z2j_cap = 0;
static mpfr_prec_t g_pl_z2j_prec = 0;
#ifdef MATHILDA_THREADS
static pthread_mutex_t g_pl_z2j_lock = PTHREAD_MUTEX_INITIALIZER;
#endif

static void pl_zeta_even(mpfr_t out, unsigned long j) {
#ifdef MATHILDA_THREADS
    pthread_mutex_lock(&g_pl_z2j_lock);
#endif
    mpfr_prec_t p = mpfr_get_prec(out);
    if (g_pl_z2j_prec < p) {
        for (unsigned long i = 0; i < g_pl_z2j_n; i++) mpfr_clear(g_pl_z2j[i]);
        g_pl_z2j_n = 0;
        g_pl_z2j_prec = p;
    }
    if (j > g_pl_z2j_cap) {
        unsigned long cap = g_pl_z2j_cap ? 2 * g_pl_z2j_cap : 64;
        while (cap < j) cap *= 2;
        g_pl_z2j = (mpfr_t*)realloc(g_pl_z2j, cap * sizeof(mpfr_t));
        g_pl_z2j_cap = cap;
    }
    while (g_pl_z2j_n < j) {
        mpfr_init2(g_pl_z2j[g_pl_z2j_n], g_pl_z2j_prec);
        mpfr_zeta_ui(g_pl_z2j[g_pl_z2j_n], 2 * (g_pl_z2j_n + 1), PRND);
        g_pl_z2j_n++;
    }
    mpfr_set(out, g_pl_z2j[j - 1], PRND);
#ifdef MATHILDA_THREADS
    pthread_mutex_unlock(&g_pl_z2j_lock);
#endif
}

/* Li_n(x) for an integer order n >= 2 and real 1/2 < x < 1, by the real
 * Jonquiere expansion about x = 1 (DLMF 25.12.12), mu = log x in (-0.7, 0):
 *     Li_n(x) = mu^(n-1)/(n-1)! (H_(n-1) - log(-mu))
 *             + sum_{k=0}^{n-2} zeta(n-k) mu^k/k!  -  mu^n/(2 n!)
 *             + sum_{j>=1} zeta(1-2j) mu^(n-1+2j)/(n-1+2j)!,
 * the odd negative zeta values being zeta(1-2j) = (-1)^j 2 (2j-1)! zeta(2j)/
 * (2 Pi)^(2j) (the even ones vanish).  The j-terms fall like (mu/2 Pi)^(2j),
 * at least 6 bits each, so 330 bits take ~55 terms, each a cheap zeta(2j) ~ 1.
 * The general complex path (arb's polylog) slows down as x -> 1, where the
 * DE sampling of NIntegrate[x^2 PolyLog[3, 1/(x + 1)], {x, 0, 1}] puts most of
 * its nodes: 2-27 ms a call at 80 digits. */
static Expr* pl_real_jonquiere(long n, const Expr* zre, mpfr_prec_t out_prec,
                               mpfr_prec_t wp) {
    mpfr_t x, mu, S, t, pw, fact, q, A, z2j, twopi;
    mpfr_inits2(wp, x, mu, S, t, pw, fact, q, A, z2j, twopi, (mpfr_ptr)0);
    pl_set_mpfr(x, zre);
    mpfr_log(mu, x, PRND);                        /* mu < 0 */
    /* head: mu^(n-1)/(n-1)! (H_(n-1) - log(-mu)) */
    mpfr_set_ui(S, 0, PRND);
    for (long j = 1; j <= n - 1; j++) {
        mpfr_set_ui(t, 1, PRND); mpfr_div_ui(t, t, (unsigned long)j, PRND);
        mpfr_add(S, S, t, PRND);
    }
    mpfr_neg(t, mu, PRND); mpfr_log(t, t, PRND);
    mpfr_sub(S, S, t, PRND);                      /* H - log(-mu) */
    mpfr_pow_ui(pw, mu, (unsigned long)(n - 1), PRND);
    mpfr_fac_ui(fact, (unsigned long)(n - 1), PRND);
    mpfr_div(pw, pw, fact, PRND);                 /* mu^(n-1)/(n-1)! */
    mpfr_mul(S, S, pw, PRND);
    /* sum_{k=0}^{n-2} zeta(n-k) mu^k/k! */
    mpfr_set_ui(A, 1, PRND);                      /* mu^k/k! */
    for (long k = 0; k <= n - 2; k++) {
        mpfr_zeta_ui(t, (unsigned long)(n - k), PRND);
        mpfr_mul(t, t, A, PRND);
        mpfr_add(S, S, t, PRND);
        mpfr_mul(A, A, mu, PRND);
        mpfr_div_ui(A, A, (unsigned long)(k + 1), PRND);
    }
    /* k = n: zeta(0) = -1/2 */
    mpfr_mul(t, pw, mu, PRND);
    mpfr_div_ui(t, t, (unsigned long)n, PRND);    /* mu^n/n! */
    mpfr_div_2ui(t, t, 1, PRND);
    mpfr_sub(S, S, t, PRND);
    /* j-terms: T_j = 2 (-1)^j zeta(2j) c_j mu^(n-1) q^j, q = (mu/2 Pi)^2,
     * c_j = (2j-1)!/(n-1+2j)!, c_{j+1}/c_j = 2j(2j+1)/((n+2j)(n+2j+1)) */
    mpfr_const_pi(twopi, PRND); mpfr_mul_2ui(twopi, twopi, 1, PRND);
    mpfr_div(q, mu, twopi, PRND); mpfr_sqr(q, q, PRND);
    mpfr_fac_ui(fact, (unsigned long)(n + 1), PRND);
    mpfr_ui_div(A, 1, fact, PRND);                /* c_1 */
    mpfr_mul(A, A, q, PRND);                      /* c_1 q */
    mpfr_pow_ui(pw, mu, (unsigned long)(n - 1), PRND);
    mpfr_mul_2ui(pw, pw, 1, PRND);                /* 2 mu^(n-1) */
    for (unsigned long j = 1; j < 100000UL; j++) {
        if (pl_stop()) break;
        pl_zeta_even(z2j, j);
        mpfr_mul(t, A, z2j, PRND);
        mpfr_mul(t, t, pw, PRND);
        if (j & 1) mpfr_sub(S, S, t, PRND); else mpfr_add(S, S, t, PRND);
        if (mpfr_zero_p(t) || mpfr_get_exp(t) < mpfr_get_exp(S) - (mpfr_exp_t)wp - 4)
            break;
        mpfr_mul_ui(A, A, (unsigned long)(2 * j) * (2 * j + 1), PRND);
        mpfr_div_ui(A, A, (unsigned long)(n + 2 * (long)j)
                          * (unsigned long)(n + 2 * (long)j + 1), PRND);
        mpfr_mul(A, A, q, PRND);
    }
    Expr* out;
    if (out_prec <= 53) {
        out = expr_new_real(mpfr_get_d(S, PRND));
    } else {
        out = expr_new_mpfr_bits(out_prec);
        mpfr_set(out->data.mpfr, S, PRND);
    }
    mpfr_clears(x, mu, S, t, pw, fact, q, A, z2j, twopi, (mpfr_ptr)0);
    return out;
}

/* Direct complex power series Li_s(z) = Sum_{k>=1} z^k k^-s, |z| <= 1/2.
 * Returns false if it fails to converge / goes non-finite. */
static bool pl_series_cx(pcx* out, const pcx* s, const pcx* Z, mpfr_prec_t wp) {
    pcx S, zk, ks, term, expo;
    pcx_init(&S, wp); pcx_init(&zk, wp); pcx_init(&ks, wp);
    pcx_init(&term, wp); pcx_init(&expo, wp);
    mpfr_t lnk, eps, at, as, mx;
    mpfr_inits2(wp, lnk, eps, at, as, mx, (mpfr_ptr)0);
    mpfr_set_ui(eps, 1, PRND);
    mpfr_div_2ui(eps, eps, (unsigned long)(wp > 8 ? wp - 6 : 1), PRND);
    mpfr_set_ui(mx, 0, PRND);

    mpfr_set_ui(S.re, 0, PRND); mpfr_set_ui(S.im, 0, PRND);
    pcx_set(&zk, Z);                              /* z^1 */
    bool ok = true, done = false;

    for (unsigned long k = 1; k < 10000000UL; k++) {
        if (pl_stop()) break;
        if (k == 1) {
            pcx_set(&term, &zk);                  /* 1^-s = 1 */
        } else {
            mpfr_set_ui(lnk, k, PRND);
            mpfr_log(lnk, lnk, PRND);
            pcx_mul_r(&expo, s, lnk);              /* s ln k */
            mpfr_neg(expo.re, expo.re, PRND);
            mpfr_neg(expo.im, expo.im, PRND);      /* -s ln k */
            pcx_exp(&ks, &expo, wp);               /* k^-s */
            pcx_mul(&term, &zk, &ks, wp);
        }
        pcx_add(&S, &S, &term);
        pcx_abs(at, &term);
        if (mpfr_cmp(at, mx) > 0) mpfr_set(mx, at, PRND);
        if (k >= 3) {
            pcx_abs(as, &S);
            mpfr_mul(as, as, eps, PRND);
            if (mpfr_cmp(at, as) < 0) { done = true; break; }
        }
        pcx_mul(&zk, &zk, Z, wp);
    }
    if (done && mpfr_number_p(S.re) && mpfr_number_p(S.im)) {
        pcx_abs(as, &S);
        mpfr_mul_2ui(as, as, PL_CANCEL_BITS, PRND);
        if (mpfr_cmp(mx, as) > 0) ok = false;     /* cancelled past the guard */
        else pcx_set(out, &S);
    } else ok = false;

    pcx_clear(&S); pcx_clear(&zk); pcx_clear(&ks); pcx_clear(&term); pcx_clear(&expo);
    mpfr_clears(lnk, eps, at, as, mx, (mpfr_ptr)0);
    return ok;
}

/* Jonquiere / zeta expansion (DLMF 25.12.11 for non-integer order, 25.12.12 for
 * a positive integer order `intord` >= 2). Valid for |ln z| < 2 Pi. `s` is the
 * (complex) order, used only when intord == 0. Returns false on failure. */
static bool pl_zeta_expansion(pcx* out, const pcx* s, const pcx* Z,
                              long intord, mpfr_prec_t wp) {
    pcx mu, acc, muk, term, w, zk, tmp;
    pcx_init(&mu, wp); pcx_init(&acc, wp); pcx_init(&muk, wp);
    pcx_init(&term, wp); pcx_init(&w, wp); pcx_init(&zk, wp); pcx_init(&tmp, wp);
    mpfr_t fact, eps, at, as, mx;
    mpfr_inits2(wp, fact, eps, at, as, mx, (mpfr_ptr)0);
    mpfr_set_ui(eps, 1, PRND);
    mpfr_div_2ui(eps, eps, (unsigned long)(wp > 12 ? wp - 8 : 1), PRND);

    pcx_log(&mu, Z, wp);                          /* mu = ln z */
    bool ok = true;

    /* |zeta(s - k)| grows like (|s - k|/(2 pi))^k, so the terms peak near
     * Exp[|s| |mu|/(2 pi)] before they fall: past 2^PL_CANCEL_BITS of that the
     * sum cannot keep the output's digits however long it runs (at
     * s = 0.5 + 10^5 I, z = 1.5 the peak is ~10^2800 -- it used to stop at
     * kmax, unconverged, and return the partial sum, -2.1*10^1381). */
    {
        mpfr_t sm;
        mpfr_init2(sm, 53);
        if (intord != 0) mpfr_set_si(sm, intord, PRND);
        else mpfr_hypot(sm, s->re, s->im, PRND);
        double lim = mpfr_get_d(sm, PRND);
        mpfr_clear(sm);
        pcx_abs(at, &mu);
        lim *= mpfr_get_d(at, PRND) / (2.0 * M_PI);
        if (!(lim <= PL_CANCEL_BITS * 0.69314718055994531)) ok = false;
    }

    /* At z == 1 (mu == 0) the head term degenerates (0 * log(0)); the limit is
     * 0 and the whole expansion collapses to the k = 0 series term zeta(order).
     * Skip the head and let the series produce it. */
    bool mu_zero = mpfr_zero_p(mu.re) && mpfr_zero_p(mu.im);

    if (mu_zero) {
        mpfr_set_zero(acc.re, 1); mpfr_set_zero(acc.im, 1);
    } else if (intord == 0) {
        /* head = Gamma(1 - s) (-mu)^(s-1). */
        pcx oneminus, g, negmu, sm1, p;
        pcx_init(&oneminus, wp); pcx_init(&g, wp); pcx_init(&negmu, wp);
        pcx_init(&sm1, wp); pcx_init(&p, wp);
        mpfr_ui_sub(oneminus.re, 1, s->re, PRND);
        mpfr_neg(oneminus.im, s->im, PRND);
        if (pl_gamma_cx(&g, &oneminus)) {
            mpfr_neg(negmu.re, mu.re, PRND); mpfr_neg(negmu.im, mu.im, PRND);
            mpfr_sub_ui(sm1.re, s->re, 1, PRND); mpfr_set(sm1.im, s->im, PRND);
            pcx_pow(&p, &negmu, &sm1, wp);
            pcx_mul(&acc, &g, &p, wp);
        } else {
            ok = false;
        }
        pcx_clear(&oneminus); pcx_clear(&g); pcx_clear(&negmu);
        pcx_clear(&sm1); pcx_clear(&p);
    } else {
        /* head = mu^(n-1)/(n-1)! (H_{n-1} - ln(-mu)). */
        long nn = intord;
        pcx negmu, lognegmu, coef, munm1;
        pcx_init(&negmu, wp); pcx_init(&lognegmu, wp);
        pcx_init(&coef, wp); pcx_init(&munm1, wp);
        mpfr_t H, t;
        mpfr_inits2(wp, H, t, (mpfr_ptr)0);
        mpfr_set_ui(H, 0, PRND);
        for (long j = 1; j <= nn - 1; j++) {
            mpfr_set_ui(t, 1, PRND);
            mpfr_div_ui(t, t, (unsigned long)j, PRND);
            mpfr_add(H, H, t, PRND);
        }
        mpfr_neg(negmu.re, mu.re, PRND); mpfr_neg(negmu.im, mu.im, PRND);
        pcx_log(&lognegmu, &negmu, wp);
        mpfr_sub(coef.re, H, lognegmu.re, PRND);
        mpfr_neg(coef.im, lognegmu.im, PRND);     /* H - ln(-mu) */
        mpfr_set_ui(munm1.re, 1, PRND); mpfr_set_ui(munm1.im, 0, PRND);
        for (long i = 0; i < nn - 1; i++) { pcx_mul(&tmp, &munm1, &mu, wp); pcx_set(&munm1, &tmp); }
        mpfr_set_ui(t, 1, PRND);                  /* (n-1)! */
        for (long i = 2; i <= nn - 1; i++) mpfr_mul_ui(t, t, (unsigned long)i, PRND);
        pcx_mul(&acc, &munm1, &coef, wp);
        pcx_div_r(&acc, &acc, t);
        mpfr_clears(H, t, (mpfr_ptr)0);
        pcx_clear(&negmu); pcx_clear(&lognegmu); pcx_clear(&coef); pcx_clear(&munm1);
    }

    pcx_abs(mx, &acc);                            /* the head */
    if (ok) {
        /* + Sum_{k>=0, k != intord-1} zeta(s-k) mu^k/k!. */
        mpfr_set_ui(muk.re, 1, PRND); mpfr_set_ui(muk.im, 0, PRND); /* mu^0 */
        mpfr_set_ui(fact, 1, PRND);                                 /* 0! */
        unsigned long kmax = (unsigned long)(wp * 4 + 200);
        int patience = 0;
        bool conv = false;
        for (unsigned long k = 0; k <= kmax; k++) {
            if (pl_stop()) { ok = false; break; }
            if (!(intord != 0 && (long)k == intord - 1)) {
                /* w = (order) - k. */
                if (intord != 0) {
                    mpfr_set_si(w.re, intord - (long)k, PRND);
                    mpfr_set_ui(w.im, 0, PRND);
                } else {
                    mpfr_sub_ui(w.re, s->re, k, PRND);
                    mpfr_set(w.im, s->im, PRND);
                }
                if (!pl_zeta_cx(&zk, &w, wp)) { ok = false; break; }
                pcx_mul(&term, &zk, &muk, wp);
                pcx_div_r(&term, &term, fact);
                pcx_add(&acc, &acc, &term);
                pcx_abs(at, &term);
                if (mpfr_cmp(at, mx) > 0) mpfr_set(mx, at, PRND);
                pcx_abs(as, &acc);
                mpfr_mul(as, as, eps, PRND);
                if (mpfr_cmp(at, as) < 0) {
                    if (++patience >= 2) { conv = true; break; }   /* tolerate the zeta(-2j)=0 gaps */
                } else {
                    patience = 0;
                }
            }
            pcx_mul(&tmp, &muk, &mu, wp); pcx_set(&muk, &tmp);
            mpfr_mul_ui(fact, fact, k + 1, PRND);
        }
        if (!conv) ok = false;                    /* kmax reached: unconverged */
    }

    if (ok && mpfr_number_p(acc.re) && mpfr_number_p(acc.im)) {
        pcx_abs(as, &acc);
        mpfr_mul_2ui(as, as, PL_CANCEL_BITS, PRND);
        if (mpfr_cmp(mx, as) > 0) ok = false;     /* cancelled past the guard */
        else pcx_set(out, &acc);
    } else ok = false;

    mpfr_clears(fact, eps, at, as, mx, (mpfr_ptr)0);
    pcx_clear(&mu); pcx_clear(&acc); pcx_clear(&muk);
    pcx_clear(&term); pcx_clear(&w); pcx_clear(&zk); pcx_clear(&tmp);
    return ok;
}

/* Numeric PolyLog[n, z]. `intord` is the positive integer order (>= 2) or 0.
 * Returns a Real/Complex/MPFR result, or NULL to stay symbolic. */
/* Li_2 for |z| > 1 by the inversion formula (DLMF 25.12.4)
 *     Li_2(z) = -Pi^2/6 - (1/2) log^2(-z) - Li_2(1/z),
 * so the series / zeta expansion only ever sees |1/z| < 1. Branches: Z carries
 * the approach direction in the sign of its zero imaginary part (-0 below the
 * cut for real z > 1), and 1/Z and -Z inherit it, so for real x > 1 this gives
 * Pi^2/3 - log^2(x)/2 - Li_2(1/x) - I Pi log x: Mathematica's value, and the
 * same identity the machine kernel uses. Without it a huge |z| (|log z| past
 * the zeta expansion's 2 Pi radius) left the MPFR path symbolic while the
 * machine path answered. */
static bool pl_li2_inversion(pcx* out, const pcx* s, const pcx* Z, long intord,
                             mpfr_prec_t wp) {
    pcx W, L, t;
    mpfr_t d, mag, lz;
    pcx_init(&W, wp); pcx_init(&L, wp); pcx_init(&t, wp);
    mpfr_inits2(wp, d, mag, lz, (mpfr_ptr)0);
    /* W = 1/Z = conj(Z)/|Z|^2 (keeps the signed-zero imaginary part). */
    mpfr_sqr(d, Z->re, PRND);
    mpfr_fma(d, Z->im, Z->im, d, PRND);
    mpfr_div(W.re, Z->re, d, PRND);
    mpfr_div(W.im, Z->im, d, PRND);
    mpfr_neg(W.im, W.im, PRND);
    pcx_abs(mag, &W);
    bool got;
    if (mpfr_cmp_d(mag, 0.5) <= 0) {
        got = pl_series_cx(&t, s, &W, wp);
    } else {
        pcx_log(&L, &W, wp);
        pcx_abs(lz, &L);
        got = mpfr_cmp_d(lz, 2.0 * M_PI - 0.05) < 0 &&
              pl_zeta_expansion(&t, s, &W, intord, wp);
    }
    if (got) {
        /* L = log(-Z); out = -Pi^2/6 - L^2/2 - Li_2(W). */
        pcx mZ; pcx_init(&mZ, wp);
        mpfr_neg(mZ.re, Z->re, PRND);
        mpfr_neg(mZ.im, Z->im, PRND);
        pcx_log(&L, &mZ, wp);
        pcx_clear(&mZ);
        pcx_mul(out, &L, &L, wp);
        mpfr_div_2ui(out->re, out->re, 1, PRND);
        mpfr_div_2ui(out->im, out->im, 1, PRND);
        mpfr_add(out->re, out->re, t.re, PRND);
        mpfr_add(out->im, out->im, t.im, PRND);
        mpfr_const_pi(d, PRND);
        mpfr_sqr(d, d, PRND);
        mpfr_div_ui(d, d, 6, PRND);
        mpfr_add(out->re, out->re, d, PRND);
        mpfr_neg(out->re, out->re, PRND);
        mpfr_neg(out->im, out->im, PRND);
    }
    mpfr_clears(d, mag, lz, (mpfr_ptr)0);
    pcx_clear(&W); pcx_clear(&L); pcx_clear(&t);
    return got;
}

/* An arb value at the caller's precision: a machine call answers machine
 * numbers (an arb ball comes back as a 53-bit MPFR; numericalize keeps it an
 * MPFR only past the double range).  Consumes v; NULL stays NULL. */
static Expr* pl_arb_machine(Expr* v, mpfr_prec_t out_prec) {
    if (!v || out_prec > 53) return v;
    Expr* m = numericalize(v, numeric_machine_spec());
    expr_free(v);
    return m;
}

/* The arb fallback of polylog_numeric (see there): acb_polylog at the given
 * s and z, with the side of the cut verified for a real order. nre / zre are
 * the real parts of n and z. NULL when arb declines. */
static Expr* pl_arb_fallback(Expr* n, Expr* z, bool n_real, bool z_on_cut,
                             const Expr* nre, const Expr* zre) {
    Expr* v = pl_arb_machine(flint_num_polylog(n, z), pl_out_prec(n, z));
    if (!v || !z_on_cut || !n_real) return v;
    double sv, xv;
    if (!pl_to_double(nre, &sv) || !pl_to_double(zre, &xv) || !(xv > 1.0)) return v;
    Expr *re, *im;
    double iv;
    if (!is_complex(v, &re, &im) || !pl_to_double(im, &iv) || iv == 0.0) return v;
    /* sign Gamma(s): + for s > 0, (-1)^(floor(-s) + 1) on (-k-1, -k) */
    int gs = sv > 0.0 ? 1 : (((long long)floor(-sv) % 2 == 0) ? -1 : 1);
    if ((iv < 0.0) == (gs > 0)) return v;          /* below the cut, as required */
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Conjugate),
                                           (Expr*[]){ v }, 1));
}

static Expr* polylog_numeric(Expr* n, Expr* z, long intord) {
    Expr* zero = expr_new_integer(0);
    Expr *nre, *nim, *zre, *zim;
    pl_decompose(n, zero, &nre, &nim);
    pl_decompose(z, zero, &zre, &zim);

    /* All parts must be coercible numbers. */
    double td;
    if (!pl_to_double(nre, &td) || !pl_to_double(zre, &td) ||
        (nim != zero && !pl_to_double(nim, &td)) ||
        (zim != zero && !pl_to_double(zim, &td))) {
        expr_free(zero); return NULL;
    }

    mpfr_prec_t out_prec = pl_out_prec(n, z);
    mpfr_prec_t wp = out_prec + 64;

    bool n_real = (nim == zero);
    bool z_real = (zim == zero);
    double zv = 0.0;
    bool have_zv = z_real && pl_to_double(zre, &zv);

    /* A z within half an ulp of 1 rounds to the double 1.0; whether it lies
     * below 1 (the real fast path) or on the cut is decided on the exact
     * value, not on its double (1 - 10^-30 went to the complex kernel: 30 ms
     * and a spurious + 0. I). */
    if (z_real && have_zv && zv == 1.0) {
        mpfr_t zz; mpfr_init2(zz, wp);
        if (pl_set_mpfr(zz, zre) && mpfr_cmp_ui(zz, 1) < 0) zv = nextafter(1.0, 0.0);
        mpfr_clear(zz);
    }
    /* Real fast path: real order, real -1 < z < 1. */
    if (n_real && z_real && have_zv && zv > -1.0 && zv < 1.0) {
        /* Arbitrary precision: arb's acb_polylog is ~2.5x faster than the MPFR
         * Jonquiere/zeta series here (and faster than Mathematica). Restricted to
         * this real -1 < z < 1 region, which has no branch cut, so arb's principal
         * branch matches. Machine precision keeps the series -> double path; a
         * decline falls through to it too. */
        if (out_prec > 53 && intord >= 2 && zv > 0.5) {
            pl_guard_begin();
            Expr* v = pl_real_jonquiere(intord, zre, out_prec, wp);
            if (pl_guard_end()) { if (v) expr_free(v); expr_free(zero); return NULL; }
            if (v) { expr_free(zero); return v; }
        }
        /* arb at every precision: at machine precision this is reached only
         * when the machine kernel declined (a value past the double range,
         * an order far from 0), where the series below is slow --
         * PolyLog[-200.3, 0.999] needed 4*10^6 terms (4 s) -- and arb takes
         * milliseconds.  Machine in, machine out. */
        {
            Expr* v = pl_arb_machine(flint_num_polylog(n, z), out_prec);
            if (v) { expr_free(zero); return v; }
            if (out_prec <= 53 && tc_deadline_passed()) { expr_free(zero); return NULL; }
        }
        pl_guard_begin();
        Expr* out = pl_real_series(nre, zre, out_prec, wp);
        if (pl_guard_end()) { if (out) expr_free(out); out = NULL; }
        expr_free(zero);
        return out;
    }

    /* Branch cut: PolyLog runs from 1 to +Infinity along the real axis. For a
     * real z >= 1 the value is taken continuous from below the cut (Im z -> 0-),
     * matching Mathematica: e.g. Im Li_2(x) = -Pi Log[x] for x > 1. We encode
     * that approach direction as a negative zero imaginary part. */
    bool z_on_cut = z_real && have_zv && zv >= 1.0;

    /* Arbitrary precision ON the cut, real order, real x > 1: the real part is
     * the same from either side, so it is arb's (acb_polylog at the exact x);
     * the imaginary part is the jump in closed form, taken from below,
     *     Im Li_s(x - 0 I) = -Pi (log x)^(s-1) / Gamma(s),
     * so no side has to be guessed from a sign.  The MPFR zeta expansion this
     * replaces costs one mpfr_zeta per term: N[PolyLog[2, 2], 30] took
     * ~0.1 s and 300 digits did not finish, and PossibleZeroQ[PolyLog[2, 2]]
     * spent 15 s in it.  x = 1 exactly (Li_s(1) = Zeta[s]) stays below. */
    if (out_prec > 53 && n_real && z_on_cut) {
        mpfr_t x, s, lx, t;
        mpfr_inits2(wp, x, s, lx, t, (mpfr_ptr)0);
        Expr* v = NULL;
        if (pl_set_mpfr(x, zre) && mpfr_cmp_ui(x, 1) > 0 && pl_set_mpfr(s, nre) &&
            !(mpfr_integer_p(s) && mpfr_sgn(s) <= 0))
            v = flint_num_polylog(n, z);
        Expr *vre = NULL, *vim = NULL;
        if (v && !is_complex(v, &vre, &vim)) vre = v;   /* a real ball: Im is the jump alone */
        if (vre && pl_set_mpfr(t, vre)) {
            pcx res; pcx_init(&res, wp);
            mpfr_set(res.re, t, PRND);
            mpfr_log(lx, x, PRND);                       /* log x > 0 */
            mpfr_sub_ui(t, s, 1, PRND);
            mpfr_pow(res.im, lx, t, PRND);               /* (log x)^(s-1) */
            mpfr_gamma(t, s, PRND);
            mpfr_div(res.im, res.im, t, PRND);
            mpfr_const_pi(t, PRND);
            mpfr_mul(res.im, res.im, t, PRND);
            mpfr_neg(res.im, res.im, PRND);
            Expr* out = pl_result(res.re, res.im, out_prec, false);
            pcx_clear(&res);
            expr_free(v);
            mpfr_clears(x, s, lx, t, (mpfr_ptr)0);
            expr_free(zero);
            return out;
        }
        if (v) expr_free(v);
        mpfr_clears(x, s, lx, t, (mpfr_ptr)0);
    }

    /* Arbitrary precision off the cut: arb's acb_polylog.  The cut is [1, oo)
     * only, so any z off it (non-real, or real <= -1) has one principal value
     * and arb's agrees.  The MPFR zeta expansion below costs one mpfr_zeta per
     * term (0.3-0.6 s for PolyLog[2, (1 + I)/2] at 20-40 digits, against
     * milliseconds here) -- the cost every Newton-Leibniz endpoint check of a
     * dilogarithm at a complex point paid. */
    if (n_real && !z_on_cut && !(z_real && !have_zv)) {
        /* (at machine precision too: the machine kernel declined) */
        Expr* v = pl_arb_machine(flint_num_polylog(n, z), out_prec);
        if (v) { expr_free(zero); return v; }
        if (out_prec <= 53 && tc_deadline_passed()) { expr_free(zero); return NULL; }
    }

    /* Complex MPFR kernel. */
    pcx s, Z, res;
    pcx_init(&s, wp); pcx_init(&Z, wp); pcx_init(&res, wp);
    bool set = pl_set_mpfr(s.re, nre) && pl_set_mpfr(Z.re, zre);
    if (set) {
        if (nim == zero) mpfr_set_zero(s.im, 1); else set = pl_set_mpfr(s.im, nim);
    }
    if (set) {
        if (zim == zero) mpfr_set_zero(Z.im, z_on_cut ? -1 : 1);
        else set = pl_set_mpfr(Z.im, zim);
    }
    Expr* out = NULL;
    if (set) {
        /* real_only: a real order with a real z < 1 has a real Li_s(z). */
        bool real_only = n_real && z_real && have_zv && zv < 1.0;
        mpfr_t mag, lnmag;
        mpfr_inits2(wp, mag, lnmag, (mpfr_ptr)0);
        pcx_abs(mag, &Z);
        bool got = false;
        pl_guard_begin();
        if (mpfr_cmp_d(mag, 0.5) <= 0) {
            got = pl_series_cx(&res, &s, &Z, wp);
        } else {
            /* |ln z| < 2 Pi (with a small margin) for the zeta expansion. */
            mpfr_t lz; mpfr_init2(lz, wp);
            {
                pcx muc; pcx_init(&muc, wp);
                pcx_log(&muc, &Z, wp);
                pcx_abs(lz, &muc);
                pcx_clear(&muc);
            }
            if (mpfr_cmp_d(lz, 2.0 * M_PI - 0.05) < 0)
                got = pl_zeta_expansion(&res, &s, &Z, intord, wp);
            mpfr_clear(lz);
        }
        if (!got && n_real && intord == 2 && mpfr_cmp_ui(mag, 1) > 0)
            got = pl_li2_inversion(&res, &s, &Z, intord, wp);
        if (pl_guard_end()) { got = false; set = false; }   /* stopped: no arb either */
        if (got) out = pl_result(res.re, res.im, out_prec, real_only);
        mpfr_clears(mag, lnmag, (mpfr_ptr)0);
    }
    pcx_clear(&s); pcx_clear(&Z); pcx_clear(&res);
    /* |z| beyond the MPFR kernels' reach (the zeta expansion needs |ln z| <
     * 2 Pi, the inversion formula above is Li_2 only): N[PolyLog[3, 1000], 40]
     * stayed unevaluated. arb's acb_polylog covers every s and z (Jonquiere's
     * relation through the Hurwitz zeta function). On the cut it is evaluated
     * at the exact real z, where it takes log(-z) = log x + i Pi -- the value
     * from below, the convention above -- and for a real order that side is
     * checked against the jump, Im Li_s(x - 0 I) = -Pi (log x)^(s-1) /
     * Gamma(s), whose sign is -sign Gamma(s): a mismatch is the other side
     * and is conjugated. */
    if (!out && set) out = pl_arb_fallback(n, z, n_real, z_on_cut, nre, zre);
    expr_free(zero);
    return out;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ */
/* PolyLog[n, z]                                                       */
/* ------------------------------------------------------------------ */

static Expr* polylog_two_arg(Expr* n, Expr* z) {
    /* PolyLog[n, 0] = 0 (exact zero argument). */
    if (z->type == EXPR_INTEGER && z->data.integer == 0)
        return expr_new_integer(0);

    long m;
    bool isint = pl_integer_order(n, &m);

    /* Order <= 1: rational / logarithmic closed forms (any z, exact or
     * inexact -- the result evaluates numerically when z is inexact). */
    if (isint && m == 1) return pl_order1(z);
    if (isint && m == 0) return pl_order0(z);
    if (isint && m < 0)  {
        Expr* r = pl_neg_order(-m, z);
        if (r) return r;
    }

    /* Order >= 2 with an exact integer order: special argument closed forms. */
    if (isint && m >= 2 && pl_exact_int(n, &m)) {
        long zv;
        if (pl_exact_int(z, &zv) && zv == 1)  return pl_at_one(m);
        if (pl_exact_int(z, &zv) && zv == -1) return pl_at_minus_one(m);
        if (pl_is_half(z)) {
            if (m == 2) return pl_two_half();
            if (m == 3) return pl_three_half();
        }
        /* PolyLog[2, +-I] = -Pi^2/48 +- I Catalan (as Mathematica evaluates it;
         * Re Li_2(i) = Li_2(-1)/4, Im Li_2(i) = DirichletBeta[2]).  Polylog
         * ladders evaluated at x = Pi/2 or at the poles +-I land here. */
        if (m == 2 && z->type == EXPR_FUNCTION && z->data.function.head->type == EXPR_SYMBOL &&
            z->data.function.head->data.symbol.name == SYM_Complex && z->data.function.arg_count == 2) {
            Expr* zr = z->data.function.args[0];
            Expr* zi = z->data.function.args[1];
            if (zr->type == EXPR_INTEGER && zr->data.integer == 0 &&
                zi->type == EXPR_INTEGER && (zi->data.integer == 1 || zi->data.integer == -1)) {
                Expr* pi2 = expr_new_function(expr_new_symbol(SYM_Power),
                                (Expr*[]){ expr_new_symbol(SYM_Pi), expr_new_integer(2) }, 2);
                Expr* t1 = expr_new_function(expr_new_symbol(SYM_Times),
                                (Expr*[]){ make_rational(-1, 48), pi2 }, 2);
                Expr* t2 = expr_new_function(expr_new_symbol(SYM_Times),
                                (Expr*[]){ expr_copy(zi), expr_new_symbol(SYM_I),
                                           expr_new_symbol(SYM_Catalan) }, 3);
                return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                (Expr*[]){ t1, t2 }, 2));
            }
        }
    }

#ifdef USE_MPFR
    /* Numeric: at least one inexact operand. */
    if (pl_inexact_anywhere(n) || pl_inexact_anywhere(z)) {
        long use = (isint && m >= 2) ? m : 0;
        Expr* out = polylog_numeric(n, z, use);
        if (out) return out;
    }
#else
    (void)isint;
#endif

    return NULL; /* leave symbolic */
}

/* ------------------------------------------------------------------ */
/* Builtin entry point                                                */
/* ------------------------------------------------------------------ */

static Expr* polylog_emit_argt(size_t argc) {
    mth_message("PolyLog", "argt", "PolyLog called with %zu argument%s; 2 or 3 arguments are expected.", argc, argc == 1 ? "" : "s");
    return NULL;
}

/* ------------------------------------------------------------------ */
/* Nielsen's generalized polylogarithm PolyLog[n, p, z]                */
/* ------------------------------------------------------------------ */

/* An integer value: exact, or an integer-valued machine / arbitrary-precision
 * real (N leaves the orders as 2.). */
static bool pl_int_value(const Expr* e, long* out) {
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer > 1000000 || e->data.integer < -1000000) return false;
        *out = (long)e->data.integer;
        return true;
    }
    if (e->type == EXPR_REAL && e->data.real == floor(e->data.real) &&
        fabs(e->data.real) < 1e6) {
        *out = (long)e->data.real;
        return true;
    }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR && mpfr_integer_p(e->data.mpfr) &&
        mpfr_cmp_si(e->data.mpfr, 1000000) < 0 &&
        mpfr_cmp_si(e->data.mpfr, -1000000) > 0) {  /* |x| < 1000000; mpfr_cmpabs_ui is MPFR >= 4.1 */
        *out = mpfr_get_si(e->data.mpfr, MPFR_RNDN);
        return true;
    }
#endif
    return false;
}

/* A number's value as a machine complex (the domain decisions only). */
static bool pl_cvalue(const Expr* e, double* re, double* im) {
    Expr* v = numericalize(e, numeric_machine_spec());
    bool ok = false;
    Expr *r, *i;
    if (v && v->type == EXPR_REAL) { *re = v->data.real; *im = 0.0; ok = true; }
    else if (v && is_complex(v, &r, &i) && r->type == EXPR_REAL && i->type == EXPR_REAL) {
        *re = r->data.real; *im = i->data.real; ok = true;
    }
    if (v) expr_free(v);
    return ok;
}

/* S_{n,p}(z) for a non-positive integer n: (z d/dz)^(-n) of
 * (-Log(1 - z))^p / Gamma[p + 1], built with a placeholder variable and
 * evaluated at z (any p, any z: principal logarithm and power). */
static Expr* pl_nielsen_nonpositive(long n, Expr* p, Expr* z) {
    if (n < -60) return NULL;
    Expr* w = expr_new_symbol("Nielsen$w");
    Expr* lg = expr_new_function(expr_new_symbol(SYM_Log), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_new_integer(1),
            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(-1), expr_copy(w) }, 2) }, 2) }, 1);
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(-1), lg }, 2);
    Expr* pw = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ neg, expr_copy(p) }, 2);
    Expr* fact = expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_copy(p), expr_new_integer(1) }, 2) }, 1);
    Expr* inv = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ fact, expr_new_integer(-1) }, 2);
    Expr* f = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ pw, inv }, 2));
    for (long k = 0; k < -n; k++) {
        Expr* d = expr_new_function(expr_new_symbol(SYM_D), (Expr*[]){ f, expr_copy(w) }, 2);
        f = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(w), d }, 2));
    }
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){ w, expr_copy(z) }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll), (Expr*[]){ f, rule }, 2));
}

/* PolyLog[n, p, z]. PolyLog[n, 1, z] = PolyLog[n + 1, z]. Otherwise an inexact
 * call with Re p > 0 evaluates exactly where the reference evaluates it
 * (principal logarithms and powers throughout):
 *
 *   integer n <= 0    any z, in closed form (pl_nielsen_nonpositive)
 *   |z| <= 1, z != 1  any n
 *   z == 1            Re n > 0
 *   |z| > 1           integer n >= 1 and a positive integer p
 *
 * and stays unevaluated elsewhere -- a non-integer n or p off the unit disk,
 * p = 0 or Re p <= 0 -- as the reference leaves it. The values come from
 * flint_num_nielsen_polylog (series or quadrature in arb). The reference's own
 * machine values are less accurate than these (up to 1e-6 relative, at
 * PolyLog[3, 0.5, 0.95]; 30-digit quadrature confirms ours), and it answers
 * PolyLog[1, 2, 1.] with Indeterminate where the value is Zeta[3]. */
static Expr* polylog_nielsen(Expr* res) {
    Expr** args = res->data.function.args;
    long pv = 0, nv = 0;
    bool p_int = pl_int_value(args[1], &pv);
    if (args[1]->type == EXPR_INTEGER && pv == 1) {
        Expr* np1 = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(args[0]), expr_new_integer(1) }, 2);
        return expr_new_function(expr_new_symbol(SYM_PolyLog),
                   (Expr*[]){ np1, expr_copy(args[2]) }, 2);
    }
    if (!flint_num_call_inexact(res)) return NULL;
    /* A machine call: the kernel the NDArray map and Compile[] share, so the
     * surfaces agree bit for bit; it declines where it cannot reach machine
     * accuracy, and the arb path below answers. */
    {
        SFMachineArgs ma;
        if (sf_machine_scalar_args(res, &ma)) {
            double vr, vi;
            if (sf_nielsen_c(ma.re[0], ma.im[0], ma.re[1], ma.im[1], ma.re[2], ma.im[2], &vr, &vi))
                return vi == 0.0 ? expr_new_real(vr) : sf_machine_complex_result(vr, vi);
        }
    }
    double pr, pi, nr, ni, zr, zi;
    if (!pl_cvalue(args[0], &nr, &ni) || !pl_cvalue(args[1], &pr, &pi) ||
        !pl_cvalue(args[2], &zr, &zi)) return NULL;
    if (!(pr > 0.0) || (p_int && pv < 1)) return NULL;
    bool n_int = pl_int_value(args[0], &nv);
    if (n_int && nv <= 0) return pl_nielsen_nonpositive(nv, args[1], args[2]);
    double az = hypot(zr, zi);
    bool z_one = zr == 1.0 && zi == 0.0;
    if ((az <= 1.0 && !z_one) || (z_one && nr > 0.0) || (p_int && n_int && !z_one))
        return flint_num_for_call(flint_num_nielsen_polylog(args[0], args[1], args[2]), res);
    return NULL;
}

Expr* builtin_polylog(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** args = res->data.function.args;

    /* Machine-precision call (z not the exact 0, which stays exact): the
     * raw-double kernels shared with the NDArray / packed / Compile[] surfaces
     * -- sf_machine_polylog for real z in [-1, 1] (and every real z for the
     * dilogarithm), sf_polylog_c otherwise. A real z > 1 lies on the cut and
     * answers with a Complex taken from below it; a real z < -1 has a real
     * value, so only the real part is kept (as the MPFR path does). A decline
     * (complex order, |z| out of reach, overflow) falls through unchanged. */
    if (argc == 2 && !(args[1]->type == EXPR_INTEGER && args[1]->data.integer == 0)) {
        SFMachineArgs ma;
        if (sf_machine_scalar_args(res, &ma)) {
            double vr, vi;
            if (!ma.any_complex) {
                if (sf_machine_polylog(ma.re[0], ma.re[1], &vr)) return expr_new_real(vr);
                if ((ma.re[1] > 1.0 || ma.re[1] < -1.0) &&
                    sf_polylog_c(ma.re[0], 0.0, ma.re[1], 0.0, &vr, &vi))
                    return ma.re[1] < -1.0 ? expr_new_real(vr)
                                           : sf_machine_complex_result(vr, vi);
            } else if (sf_polylog_c(ma.re[0], ma.im[0], ma.re[1], ma.im[1], &vr, &vi)) {
                return sf_machine_complex_result(vr, vi);
            }
        }
    }
    if (argc == 2) return polylog_two_arg(args[0], args[1]);
    if (argc == 3) return polylog_nielsen(res);
    return polylog_emit_argt(argc);
}

/* ------------------------------------------------------------------ */
/* Registration                                                       */
/* ------------------------------------------------------------------ */

void polylog_init(void) {
    symtab_add_builtin("PolyLog", builtin_polylog);
    symtab_get_def("PolyLog")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    /* Docstring lives in info.c (info_init). */
}
