/* factorial2.c -- Factorial2[] (double factorial).
 * Split from numbertheory.c; see numbertheory.h and
 * numbertheory_internal.h for the subsystem layout. */

#include "numbertheory.h"
#include "numbertheory_internal.h"
#include "arithmetic.h"
#include "eval.h"
#include "sym_names.h"
#include "internal.h"
#include "print.h"
#include "symtab.h"
#include "attr.h"
#include "checked_alloc.h" /* mth_exact_result_bits_ok */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdbool.h>
#include <gmp.h>
#include <limits.h>
#include <math.h>

/* Factorial2[n] -- the double factorial.
 *
 * For non-negative integer n:
 *   n!! = n * (n-2) * (n-4) * ...    (terminating at 1 if n odd, 2 if n even).
 *   0!! = 1, (-1)!! = 1.
 * For negative odd integers n = -(2k+1), k >= 1, the recurrence
 * n!! = n (n-2)!! run downward from (-1)!! = 1 gives the finite value
 *   (-2k-1)!! = (-1)^k / (2k-1)!!        ((-3)!! = -1, (-5)!! = 1/3),
 * agreeing with the analytic continuation below.  Negative even integers
 * are the poles: ComplexInfinity.  (Factorial2#1 of the 2026-11 audit:
 * every n < -1 used to give ComplexInfinity.)
 *
 * Symbolic / non-integer arguments return NULL (the call stays as-is)
 * so the surrounding evaluator can keep them in expression form.
 *
 * Implemented in two paths: int64 fast-path for small n (<= 30 -- fits in
 * int64 for all valid inputs since 31!! ~= 7.9e9 fits), and a GMP path
 * for larger n. */
/* True for an inexact numeric leaf: a machine/MPFR real, or a Complex[..] with
 * an inexact part.  Gates the analytic-continuation path so that under N a
 * non-integer argument gets a value, while exact rationals stay symbolic. */
static bool f2_is_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) return f2_is_inexact(re) || f2_is_inexact(im);
    return false;
}

/* Analytic continuation of the double factorial, built as an expression and
 * evaluated (reusing Gamma / Power / Cos and their complex + MPFR kernels):
 *
 *     z!! = 2^(z/2) (Pi/2)^((Cos[z Pi] - 1)/4) Gamma[z/2 + 1].
 *
 * Reproduces the integer values (5!! = 15, 4!! = 8) and extends to real and
 * complex z. */
static Expr* f2_numeric(Expr* z) {
    Expr* half_z = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ make_rational(1, 2), expr_copy(z) }, 2);          /* z/2 */

    Expr* term1 = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_new_integer(2), expr_copy(half_z) }, 2);     /* 2^(z/2) */

    Expr* zpi = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_copy(z), expr_new_symbol(SYM_Pi) }, 2);      /* z Pi */
    Expr* cos_zpi = expr_new_function(expr_new_symbol(SYM_Cos), &zpi, 1);
    Expr* cos_minus1 = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ cos_zpi, expr_new_integer(-1) }, 2);
    Expr* expo2 = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ make_rational(1, 4), cos_minus1 }, 2);            /* (Cos[zPi]-1)/4 */

    Expr* pi_half = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_new_symbol(SYM_Pi), make_rational(1, 2) }, 2);
    Expr* term2 = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ pi_half, expo2 }, 2);                            /* (Pi/2)^... */

    Expr* garg = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ half_z, expr_new_integer(1) }, 2);               /* z/2 + 1 */
    Expr* term3 = expr_new_function(expr_new_symbol(SYM_Gamma), &garg, 1);

    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ term1, term2, term3 }, 3);
    return eval_and_free(prod);
}

/* n!! for an integer n >= 1: int64 for n <= 30, GMP's mpz_2fac_ui above;
 * NULL (stay symbolic, N[] takes the analytic continuation) past the
 * exact-result cap.  log2(n!!) is about half of log2(n!), by Stirling.
 * Factorial2[2^63 - 1] used to multiply 2^62 factors one at a time, and
 * Factorial2[10^6] took over 20 s the same way (mpz_2fac_ui: milliseconds). */
static Expr* builtin_factorial2_int(uint64_t n) {
    if (n <= 30) {
        int64_t f = 1;
        for (int64_t i = (int64_t)n; i >= 1; i -= 2) f *= i;
        return expr_new_integer(f);
    }
    double x = (double)n;
    double bits = 0.5 * (x * (log(x) - 1.0) + 0.5 * log(6.283185307179586 * x)) / log(2.0);
    if (!mth_exact_result_bits_ok(bits) || n > (uint64_t)ULONG_MAX) return NULL;
    mpz_t r;
    mpz_init(r);
    mpz_2fac_ui(r, (unsigned long)n);
    Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
    mpz_clear(r);
    return out;
}

Expr* builtin_factorial2(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];

    /* Special-case the small literal -1 / 0 inputs. */
    if (arg->type == EXPR_INTEGER) {
        int64_t n = arg->data.integer;
        if (n == -1 || n == 0) return expr_new_integer(1);
        if (n < 0) {
            /* Even negative integers: ComplexInfinity (pole). */
            if (n % 2 == 0) return expr_new_symbol(SYM_ComplexInfinity);
            /* n = -(2k+1): (-1)^k / (2k-1)!!, built from the positive
             * double factorial (2k-1 = -n - 2 >= 1). */
            int64_t k = (-(n + 1)) / 2;
            Expr* pos = builtin_factorial2_int((uint64_t)0 - (uint64_t)n - 2u);
            if (!pos) return NULL;
            Expr* q = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ pos, expr_new_integer(-1) }, 2));
            if (k % 2 == 0) return q;
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_integer(-1), q }, 2));
        }
        return builtin_factorial2_int((uint64_t)n);
    }

    if (arg->type == EXPR_BIGINT) {
        /* For arguments large enough to be BigInt, use GMP. We only
         * handle non-negative inputs; negative BigInt is ComplexInfinity. */
        if (mpz_sgn(arg->data.bigint) < 0) {
            /* A negative even integer is a pole; a negative odd one has the
             * finite value (-1)^k / (2k-1)!!, whose denominator at this size
             * (2k-1 > 2^62) cannot be formed: leave it symbolic. */
            if (mpz_even_p(arg->data.bigint)) return expr_new_symbol(SYM_ComplexInfinity);
            return NULL;
        }
        if (mpz_sgn(arg->data.bigint) == 0) return expr_new_integer(1);
        /* n >= 2^63: far past the size cap, so it stays symbolic. */
        return NULL;
    }

    /* Non-integer numeric argument (under N): analytic continuation. */
    if (f2_is_inexact(arg)) {
        Expr* val = f2_numeric(arg);
        if (val && expr_is_numeric_like(val)) return val;
        expr_free(val);
    }

    return NULL; /* symbolic -- leave Factorial2[expr] alone */
}
