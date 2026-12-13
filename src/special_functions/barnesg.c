/* Mathilda -- BarnesG[z], the Barnes G-function.
 *
 *   G(1) = G(2) = 1,   G(z+1) = Gamma[z] G(z),
 *   integer:  G(n+1) = prod_{k=1}^{n-1} k!   (the superfactorial),
 *             G(m) = 0 for non-positive integer m (double zeros).
 *
 * Exact for integer orders (GMP); non-integer orders are left unevaluated (the
 * LogGamma/zeta'(-1) asymptotic continuation is not implemented).  N at an
 * integer order routes through the exact value and numericalize.  Used by
 * Product to recognise prod_{k=1}^{n-1} Gamma[k] = BarnesG[n].
 *
 * Memory: honours the builtin ownership contract.
 */

#include "flint_num_bridge.h" /* flint_num_barnesg: arb for arbitrary precision */
#include "barnesg.h"
#include "numeric.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "arithmetic.h"   /* is_rational, is_complex, make_rational */
#include "sym_names.h"
#include "expr.h"
#include <gmp.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* Runaway guard on the superfactorial product. */
#define BARNESG_MAX_N 2000
/* Most unit shifts (Gamma factors) the asymptotic continuation may take. */
#define BARNESG_MAX_SHIFT 2000.0

/* ---- numeric (real/complex/arbitrary-precision) continuation ---------------
 *
 * BarnesG has no elementary closed form off the integers, so it is evaluated
 * from the Barnes asymptotic expansion combined with the recurrence
 * G(w+1) = Gamma(w) G(w).  The whole thing is assembled as a Mathilda
 * expression and handed to N[], so it inherits Gamma's / Log's / Exp's complex
 * and MPFR kernels and the Glaisher-Kinkelin constant at full precision:
 *
 *   G(w) = exp( A(Z) ) / prod_{j=0}^{m-1} Gamma(w + j),   Z = w + m - 1,
 *
 * with m chosen so Re(Z) is large enough for the (truncated) asymptotic
 *
 *   log G(Z+1) = (Z^2/2 - 1/12) log Z - 3 Z^2/4 + (Z/2) log(2 pi)
 *              + 1/12 - log A + sum_{k>=1} B_{2k+2} / ((2k)(2k+2)) Z^{-2k}.
 *
 * Twelve series terms are carried, so the shift target scales with the
 * requested precision; accurate to ~40 digits (12 fixed Bernoulli terms). */

/* c_k = B_{2k+2} / ((2k)(2k+2)), k = 1..12, reduced (all fit int64).  Verified
 * numerically against exact Log[BarnesG[n]]; note the denominator is
 * (2k)(2k+2), NOT (2k)(2k+1)(2k+2). */
static const int64_t BARNES_C_NUM[12] = {
    -1, 1, -1, 1, -691, 1, -3617, 43867, -174611, 854513, -236364091, 657931 };
static const int64_t BARNES_C_DEN[12] = {
    240, 1008, 1440, 1056, 327600, 144, 114240, 229824, 118800, 60720,
    1441440, 288 };

static bool barnes_leaf_double(const Expr* e, double* out) {
    int64_t n, d;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;   return true;
        case EXPR_REAL:    *out = e->data.real;              return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        default: break;
    }
    if (is_rational((Expr*)e, &n, &d)) { *out = (double)n / (double)d; return true; }
    return false;
}

/* Numeric real part (for choosing the shift). */
static double barnes_real_part(const Expr* e) {
    double v; Expr *re, *im;
    if (barnes_leaf_double(e, &v)) return v;
    if (is_complex((Expr*)e, &re, &im) && barnes_leaf_double(re, &v)) return v;
    return 0.0;
}

/* Working precision in bits (53 machine; the max over an MPFR complex's parts). */
static long barnes_target_bits(const Expr* e) {
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return (long)mpfr_get_prec(e->data.mpfr);
#endif
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        long a = barnes_target_bits(re), b = barnes_target_bits(im);
        return a > b ? a : b;
    }
    return 53;
}

/* True for a machine/MPFR real, or a Complex[..] with an inexact part. */
static bool barnes_is_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) return barnes_is_inexact(re) || barnes_is_inexact(im);
    return false;
}

static Expr* barnesg_numeric(Expr* w) {
    long bits = barnes_target_bits(w);
    /* Arbitrary precision: arb's Barnes G. The 12-term asymptotic below
     * reaches D digits only after shifting the argument by R ~ 10^((D+4)/24)
     * and dividing out R Gamma factors -- ~50 at 30 digits, ~3200 at 80, where
     * Exp[(Z^2/2) Log[Z]] ~ e^(4*10^7) came back Overflow[] and the cost had
     * grown 50-fold. The machine path keeps the series (shared, bit for bit,
     * with the other numeric surfaces); the series stays the fallback. */
    if (bits > 53) {
        Expr* v = flint_num_barnesg(w);
        if (v) return v;
    }
#ifdef USE_MPFR
    /* Machine precision with a large argument: exponentiating A(Z) ~ (Z^2/2)
     * log Z loses ~log10(Z^2) digits (BarnesG[200.] was good to 11, yet
     * tagged as a full machine number -- BarnesG#3 of the 2026-11 audit).
     * Evaluate through arb with that many guard bits and round once to 53
     * bits: a double when it fits, else the 53-bit extended-exponent real.
     * (BarnesG has no packed/NDArray kernel to stay bit-identical with.) */
    {
        Expr *wre, *wim;
        double rp = barnes_real_part(w);
        double ip = 0.0;
        if (is_complex(w, &wre, &wim)) {
            if (wim->type == EXPR_REAL) ip = wim->data.real;
#ifdef USE_MPFR
            else if (wim->type == EXPR_MPFR) ip = mpfr_get_d(wim->data.mpfr, MPFR_RNDN);
#endif
        }
        double az = sqrt(rp * rp + ip * ip);
        /* every machine argument, not only |w| > 8: the asymptotic path
         * below lost ~2 digits at small arguments too (BarnesG[5.] was
         * 12.000000000000195, BarnesG#5) */
        /* No upper cap on |w|: the shifted series below needs ~|w| Gamma
         * factors, which at |w| >= 1e15 was a malloc of ~10^15 pointers and
         * a segfault (BarnesG[-1.*^50]); arb's own large-argument expansion
         * costs only the guard bits, ~2 log2|w|. */
        if (bits <= 53) {
            long guard = 16 + 2 * (long)ceil(log2(az + 1.0)) +
                         (long)ceil(log2(fabs(log(az + 2.0)) + 1.0));
            NumericSpec hs;
            hs.mode = NUMERIC_MODE_MPFR;
            hs.bits = 53 + guard;
            Expr* wh = numericalize(w, hs);
            Expr* v = wh ? flint_num_barnesg(wh) : NULL;
            if (wh) expr_free(wh);
            if (v) {
                Expr *vr, *vi;
                bool cx = is_complex(v, &vr, &vi);
                Expr* parts[2] = { cx ? vr : v, cx ? vi : NULL };
                for (int i = 0; i < 2; i++)
                    if (parts[i] && parts[i]->type == EXPR_MPFR)
                        mpfr_prec_round(parts[i]->data.mpfr, 53, MPFR_RNDN);
                return numeric_lower_mpfr_to_machine(v);
            }
        }
    }
#endif
    double D = (double)bits * 0.30103;                 /* target decimal digits */
    long R = (long)ceil(pow(10.0, (D + 4.0) / 24.0)) + 1;  /* shift so 12 terms reach D */
    if (R < 12) R = 12;
    double mshift = ceil((double)R - barnes_real_part(w) + 1.0);
    /* The shift is one Gamma factor per unit of -Re w: a far-left argument
     * the arb route above could not represent is not summed this way (it
     * was ~10^12 factors at BarnesG[-1.*^12 + 0.5]). There log|G| grows like
     * (w^2/2) log|w|, and arb declines it only where that is past the MPFR
     * exponent range (|w| ~ 10^4 and beyond; the Gamma product itself took
     * minutes at BarnesG[-1.*^5 + 0.5]) -- so the answer is an overflow,
     * which the evaluator's non-finite net turns into Overflow[] with
     * General::ovfl. */
    if (!(mshift <= BARNESG_MAX_SHIFT)) return expr_new_real(HUGE_VAL);
    long m = (long)mshift;
    if (m < 0) m = 0;

    Expr* Z = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy(w), expr_new_integer(m - 1) }, 2);      /* Z = w + m - 1 */

    /* A(Z): the asymptotic log G(Z+1), as a Plus of 5 + 12 terms. */
    Expr* Zsq = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_copy(Z), expr_new_integer(2) }, 2);
    Expr* polyA = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ make_rational(1, 2), Zsq }, 2),
                   make_rational(-1, 12) }, 2);
    Expr* termA = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ polyA, expr_new_function(expr_new_symbol(SYM_Log),
                       (Expr*[]){ expr_copy(Z) }, 1) }, 2);           /* (Z^2/2-1/12)Log[Z] */

    Expr* termB = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ make_rational(-3, 4),
                   expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ expr_copy(Z), expr_new_integer(2) }, 2) }, 2);  /* -3/4 Z^2 */

    Expr* log2pi = expr_new_function(expr_new_symbol(SYM_Log),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_new_integer(2), expr_new_symbol(SYM_Pi) }, 2) }, 1);
    Expr* termC = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ make_rational(1, 2), expr_copy(Z), log2pi }, 3);  /* (Z/2)Log[2Pi] */

    Expr* termD = make_rational(1, 12);
    Expr* termE = expr_new_function(expr_new_symbol(SYM_Times),      /* -Log[Glaisher] */
        (Expr*[]){ expr_new_integer(-1),
                   expr_new_function(expr_new_symbol(SYM_Log),
                       (Expr*[]){ expr_new_symbol(SYM_Glaisher) }, 1) }, 2);

    size_t nterms = 5 + 12;
    Expr** terms = (Expr**)malloc(sizeof(Expr*) * nterms);
    terms[0] = termA; terms[1] = termB; terms[2] = termC; terms[3] = termD; terms[4] = termE;
    for (int k = 1; k <= 12; k++) {
        Expr* Zpow = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_copy(Z), expr_new_integer(-2 * k) }, 2);
        terms[4 + k] = expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ make_rational(BARNES_C_NUM[k - 1], BARNES_C_DEN[k - 1]), Zpow }, 2);
    }
    Expr* asym = expr_new_function(expr_new_symbol(SYM_Plus), terms, nterms);
    free(terms);
    expr_free(Z);

    Expr* gexp = expr_new_function(expr_new_symbol(SYM_Exp), (Expr*[]){ asym }, 1);  /* G(w+m) */

    Expr* result_expr;
    if (m == 0) {
        result_expr = gexp;
    } else {
        Expr** gam = (Expr**)malloc(sizeof(Expr*) * (size_t)m);
        for (long j = 0; j < m; j++) {
            Expr* wj = expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ expr_copy(w), expr_new_integer(j) }, 2);
            gam[j] = expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){ wj }, 1);
        }
        Expr* prod = (m == 1) ? gam[0]
            : expr_new_function(expr_new_symbol(SYM_Times), gam, (size_t)m);
        free(gam);
        Expr* invprod = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ prod, expr_new_integer(-1) }, 2);
        result_expr = expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ gexp, invprod }, 2);                          /* / prod Gamma */
    }

    /* Force numericalisation of the symbolic constants (Log[2Pi], Log[Glaisher],
     * Pi) at the target precision: machine -> N[expr], MPFR -> N[expr, digits].
     * The asymptotic A(Z) is a sum of terms as large as ~(Z^2/2) log Z, so its
     * exponentiation loses ~log10(Z^2) digits; carry that many guard digits. */
    Expr* ncall;
    if (bits <= 53) {
        ncall = expr_new_function(expr_new_symbol(SYM_N), (Expr*[]){ result_expr }, 1);
    } else {
        long digits = (long)D + (long)ceil((D + 4.0) / 12.0) + 5;   /* + cancellation guard */
        ncall = expr_new_function(expr_new_symbol(SYM_N),
              (Expr*[]){ result_expr, expr_new_integer(digits) }, 2);
    }
    return eval_and_free(ncall);
}

Expr* builtin_barnesg(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];

    /* A non-positive bigint is a zero of G too (BarnesG#4). */
    if (arg->type == EXPR_BIGINT && mpz_sgn(arg->data.bigint) < 0)
        return expr_new_integer(0);
    int64_t z, d;
    if (is_rational(arg, &z, &d) && d == 1) {
        if (z <= 0) return expr_new_integer(0);          /* G(0), G(-1), ... = 0 */
        if (z <= 2) return expr_new_integer(1);          /* G(1) = G(2) = 1 */
        if (z - 1 > BARNESG_MAX_N) return NULL;
        /* G(z) = prod_{k=1}^{z-2} k!  (z >= 3). */
        mpz_t result, fact;
        mpz_init_set_ui(result, 1);
        mpz_init_set_ui(fact, 1);
        for (int64_t k = 1; k <= z - 2; k++) {
            mpz_mul_ui(fact, fact, (unsigned long)k);    /* fact = k! */
            mpz_mul(result, result, fact);
        }
        mpz_clear(fact);
        Expr* r = expr_bigint_normalize(expr_new_bigint_from_mpz(result));
        mpz_clear(result);
        return r;
    }

    /* An inexact real at a non-positive integer is a zero of G as well, at
     * the argument's precision. Every double of magnitude >= 2^52 is an
     * integer, so BarnesG[-1.*^50] is 0. -- it used to reach the shifted
     * series below and segfault. */
    if (arg->type == EXPR_REAL && arg->data.real <= 0.0 &&
        arg->data.real == floor(arg->data.real))
        return expr_new_real(0.0);
#ifdef USE_MPFR
    if (arg->type == EXPR_MPFR && mpfr_sgn(arg->data.mpfr) <= 0 &&
        mpfr_integer_p(arg->data.mpfr)) {
        return expr_new_mpfr_bits(mpfr_get_prec(arg->data.mpfr));   /* a zero */
    }
#endif

    /* Non-integer numeric argument (under N): asymptotic continuation. */
    if (barnes_is_inexact(arg)) {
        Expr* val = barnesg_numeric(arg);
        if (val && expr_is_numeric_like(val)) return val;
        /* BarnesG[100.] is ~3*10^6626: the machine continuation overflows a
         * double. Promote the degenerate result to an extended-exponent MPFR
         * real (or, past MPFR's range, let the evaluator net make it Overflow[]). */
        val = numeric_promote_result_if_degenerate(val, res);
        if (val) return val;
    }

    return NULL;
}

void barnesg_init(void) {
    symtab_add_builtin("BarnesG", builtin_barnesg);
    symtab_get_def("BarnesG")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
}
