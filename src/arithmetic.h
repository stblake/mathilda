#ifndef ARITHMETIC_H
#define ARITHMETIC_H

#include "expr.h"
#include "message.h"   /* mth_msg_suppressed(): general quiet-region flag */
#include <gmp.h>
#include <stdio.h>

// GCD helper
int64_t gcd(int64_t a, int64_t b);

// LCM helper
int64_t lcm(int64_t a, int64_t b);

// Create a simplified Rational or Integer
Expr* make_rational(int64_t n, int64_t d);

// Bignum analogue of make_rational: canonical Rational (or Integer/BigInt when
// it reduces) from GMP numerator/denominator. Reduces by gcd, forces d > 0.
// Returns NULL only for a zero denominator.
Expr* make_rational_mpz(const mpz_t n, const mpz_t d);
/* -n/d, exact even for n == INT64_MIN (where -n overflows). */
Expr* make_rational_neg(int64_t n, int64_t d);

// Check if expression is a Rational[...]
bool is_rational(const Expr* e, int64_t* n, int64_t* d);

// True for any integer-like (Integer or BigInt), or for Rational[X, Y]
// where both X and Y are integer-like.  Unlike is_rational(), this also
// recognises rationals whose components do not fit in int64 — important
// once intermediate polynomial GCD coefficients overflow int64.
bool is_rational_like(const Expr* e);

// Check if expression is a Complex[re, im]
bool is_complex(Expr* e, Expr** re, Expr** im);

// Create a Complex expression
Expr* make_complex(Expr* re, Expr* im);
/* A numeric scalar exponent / base as the double pair the machine power
 * kernels take: Integer, Real, BigInt, MPFR, Rational or a Complex of
 * Integers/Reals. False for anything else. (src/power.c) */
bool power_scalar_components(const Expr* e, double* re, double* im);

// Infinity / Indeterminate predicates
bool is_infinity_sym(Expr* e);
bool is_complex_infinity_sym(Expr* e);
bool is_indeterminate_sym(Expr* e);
// True if e == Times[c, Infinity] with c a negative numeric.
bool is_neg_infinity_form(Expr* e);
// Sign of a numeric expression (Integer, Real, BigInt, Rational[n,d]).
// Returns +1, -1, 0 for known signs; 0 for non-numeric or ambiguous.
int  expr_numeric_sign(Expr* e);

/* A numeric zero: Integer 0, Real 0., or an MPFR zero. */
bool expr_is_numeric_zero(const Expr* e);

/* Power[z, p] with z a numeric zero and p non-numeric (0^(1 - a), 0^p).  Its
 * value is 0, ComplexInfinity or Indeterminate as Re p is positive, negative
 * or zero, so none of the power laws that hold for a nonzero base apply:
 * 0^(n + t) is not 0^n 0^t (which collapses to 0 or ComplexInfinity), nor
 * 0^n / 0^(-t).  The rational-function engines take such a power as one
 * opaque atom: whole in the numerator, never split over its exponent. */
bool expr_is_zero_base_power(const Expr* e);

/* expr_is_superficially_negative:
 * True if `e` can be cheaply rewritten with its sign flipped. Handles:
 *   - negative Integer/Real/Rational[-n, d]
 *   - Complex[re, im] where (sign(re) < 0) or (re == 0 and sign(im) < 0)
 *   - Times[c, ...] whose leading factor c is itself superficially negative
 * Used by trig/hyperbolic sign-extraction to pull out the sign via
 * f[-x] = +/- f[x] for even/odd f. `e` is never modified. */
bool expr_is_superficially_negative(Expr* e);

/* True for a sum every term of which is superficially negative (-x - y,
 * -2 - x): the even and odd functions pull its sign out, Cos[-x - y] ->
 * Cos[x + y], as they do for a negative product. */
bool expr_is_negated_sum(Expr* e);

/* True for a negative exact number: an Integer, BigInt or Rational below
 * zero, or an exact Complex that is superficially negative (-1 + I, -2 I).
 * The trigger an odd special function uses to pull out the sign of a
 * number it cannot evaluate in closed form (SinIntegral[-2] ->
 * -SinIntegral[2]). */
bool expr_is_negative_exact_number(Expr* e);

/* e / I, evaluated, when `e` is an exact pure-imaginary multiple b I z: a
 * Complex[0, b] with b exact, or a Times led by one.  NULL otherwise. */
Expr* expr_exact_imaginary_quotient(Expr* e);

/* Re-entrant mute for arithmetic warnings (Power::infy, Infinity::indet, ...).
 * Internal probes that evaluate candidate sub-expressions — e.g. Limit — bump
 * this counter while they poke at divergent forms, then decrement on exit.
 * When the counter is non-zero, arithmetic modules skip their stderr messages.
 * The messages are informational only; the return value (ComplexInfinity,
 * Indeterminate) is unchanged. */
extern int g_arith_warnings_muted;
static inline void arith_warnings_mute_push(void)   { g_arith_warnings_muted++; }
static inline void arith_warnings_mute_pop(void)    { if (g_arith_warnings_muted > 0) g_arith_warnings_muted--; }
/* Muted by the arithmetic-local counter OR the general message-suppression
 * depth (mth_msg_suppress_push/pop), so a quiet internal probe silences the
 * arithmetic diagnostics too. */
static inline int  arith_warnings_muted(void)       { return g_arith_warnings_muted || mth_msg_suppressed(); }

/* Emit an arithmetic diagnostic, matching the mth_message contract exactly (see
 * message.h): the internal-probe mute g_arith_warnings_muted suppresses it
 * ENTIRELY (neither printed nor noted -- it is sampling noise a probe like Limit
 * expects, so an enclosing Check[] must not catch it), while Quiet silences only
 * the print and the firing is still noted so Check[] sees it. */
static inline void arith_warn(const char* msg) {
    /* Through the funnel proper, so Off[Power::infy] and $MessageList see it. */
    mth_message_line(g_arith_warnings_muted, msg);
}

Expr* builtin_divide(Expr* res);
Expr* builtin_subtract(Expr* res);
Expr* builtin_complex(Expr* res);
Expr* builtin_rational(Expr* res);
Expr* builtin_add(Expr* res);

/* Number-theoretic builtins (GCD/LCM/Factorial/Binomial/PowerMod/...) now
 * live in numbertheory.{c,h}. */

#endif
