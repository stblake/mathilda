/*
 * Mathilda — PossibleZeroQ / hybrid symbolic-numeric zero recognition.
 *
 * A heuristic decision procedure for "is this expression equivalent to 0?".
 * The general problem is undecidable (Richardson 1968), so PossibleZeroQ
 * combines several decidable / probabilistic sub-procedures:
 *
 *   Stage 0.5 — Exponential-combining normalisation. When the input carries a
 *              constant-base exponential with a NON-LINEAR exponent (E^f / Exp[f],
 *              f super-linear in a free symbol), an ExpandAll pass collapses
 *              same-base exponentials (E^a·E^(-a) → 1) so the numeric ladder never
 *              faces a tiny·huge cancellation split across summands
 *              (value-preserving; verdict unchanged).
 *   Stage 0  — Structural shortcuts (literal 0, Complex[0,0], …).
 *   Stage 1  — Rational normalization (Together / Cancel / Expand +
 *              is_zero_poly). Decides every identity in Q(x_1,…,x_n).
 *   Stage 2  — Numeric precision ladder on closed-form numeric inputs.
 *              Compares |numericalize(e, p)| against a cancellation-scaled
 *              ambiguity threshold; bumps precision (machine → 200 → 500
 *              → 1000 bits) to distinguish true zero from catastrophic
 *              cancellation.
 *   Stage 3  — Schwartz–Zippel probabilistic identity test: substitute
 *              free symbols with random rationals (drawn from Q[i]) and
 *              recurse into Stage 2. Requires k=4 independent confirmations.
 */
#ifndef MATHILDA_ZERO_TEST_H
#define MATHILDA_ZERO_TEST_H

#include "expr.h"

typedef enum {
    ZERO_TEST_FALSE   = 0,  /* proved (or strongly believed) non-zero       */
    ZERO_TEST_TRUE    = 1,  /* proved zero (rational) or numerically zero   */
    ZERO_TEST_UNKNOWN = 2   /* heuristic exhausted; caller decides policy   */
} ZeroTestResult;

/* Three-valued internal decision procedure. The input `e` is read-only and
 * is NOT consumed. Callers (Equal, Simplify, integration) that need to
 * distinguish "unknown" from "true zero" should use this entry. */
ZeroTestResult zero_test_decide(const Expr* e);

/* The same question over the REAL line: every free symbol of `e` is assumed
 * real (Element[{x, ...}, Reals]).  zero_test_decide samples a symbol at
 * generic COMPLEX points, so an expression zero on R but not as an analytic
 * function over C ((x^4)^(1/4) - Sqrt[x^2], Log[E^x] - x) is FALSE there and
 * TRUE here.  For callers whose contract is real values only. */
ZeroTestResult zero_test_decide_real(const Expr* e);

/* Assumption-aware variant. `ctx` is a normalized fact set (see simp.h); a
 * NULL or empty ctx reproduces zero_test_decide(e) exactly. With facts, the
 * Schwartz–Zippel sampler draws only values that conform to the assumed region
 * (integer / real / complex domain, sign, finite range, Re/Im-part
 * constraints), so identities that hold only there are recognised. Only TRUE
 * from the unconditional exact stages is trusted; constrained sampling is the
 * sole arbiter of a non-zero verdict. Never invokes Simplify. */
struct AssumeCtx;
ZeroTestResult zero_test_decide_assuming(const Expr* e, const struct AssumeCtx* ctx);

/* PossibleZeroQ[expr] builtin. Follows the standard Mathilda contract:
 *   - Consumes ownership of `res` indirectly (evaluator frees it).
 *   - Returns a fresh True/False symbol, or NULL on arity mismatch.
 *
 * Collapses ZERO_TEST_UNKNOWN to True (matching Mathematica's
 * PossibleZeroQ::ztest1 "assume zero when uncertain" behaviour). */
Expr* builtin_possible_zero_q(Expr* res);

/* Registers PossibleZeroQ in the symbol table. Called from core_init(). */
/* Hits and misses of the sampled-verdict memo (zero_test.c, issue #210); for
 * tests and profiling. */
void zero_test_memo_stats(uint64_t* hits, uint64_t* misses);

void zero_test_init(void);

#endif /* MATHILDA_ZERO_TEST_H */
