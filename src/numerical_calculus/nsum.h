/*
 * nsum.h — NSum[f, {i, imin, imax (, di)}, opts] and multidimensional sums
 *
 * Numerical approximation of a (finite or infinite) sum.  Mirrors Mathematica's
 * NSum: HoldAll, Block-localises the summation index, evaluates the summand
 * symbolically once per term, and accelerates the partial-sum / term sequence.
 *
 * Methods (Method -> ...):
 *   WynnEpsilon | SequenceLimit  Wynn's epsilon on the partial sums (general
 *                                fallback; excellent for alternating series).
 *   EulerMaclaurin | Integrate   explicit head terms + exp-sinh tail integral
 *                                + Bernoulli/derivative corrections (best for
 *                                monotone, slowly-converging positive series).
 *   AlternatingSigns             Cohen–Villegas–Zagier acceleration.
 *   Automatic                    chooses by sampling the summand's sign pattern.
 *
 * Options: WorkingPrecision, NSumTerms, NSumExtraTerms, WynnDegree,
 * VerifyConvergence, AccuracyGoal, PrecisionGoal (Compiled / EvaluationMonitor
 * are accepted and ignored).  Attributes: HoldAll, Protected.
 */
#ifndef MATHILDA_NSUM_H
#define MATHILDA_NSUM_H

#include "expr.h"

Expr* builtin_nsum(Expr* res);
void  nsum_init(void);

/* Evaluate (and free) an NSum[...] call made on behalf of NProduct, so the
 * messages it emits carry the NProduct head.  `deriv_body` (borrowed, may be
 * NULL) is an expression equal to the summand as a function of the index whose
 * symbolic derivatives the Euler–Maclaurin corrections use instead of the
 * summand's own.  Returns the evaluated result. */
Expr* nsum_eval_for_nproduct(Expr* nsum_call, Expr* deriv_body);

/* The terms of a series grouped in consecutive pairs, for a term with a sign
 * of period 2 ((-1)^k) inside a nonlinear function of it:
 * combine[t(imin + 2 m di), t(imin + (2 m + 1) di)] ("Plus" for NSum, "Times"
 * for NProduct), evaluated in the symbol m with every period-2 sign fixed at
 * the integers.  `body` is the held term in `var` (interned names); NULL when
 * a sign survives.  Fresh result. */
Expr* nsum_pair_terms(Expr* body, const char* var, Expr* imin, Expr* di, const char* m,
                      const char* combine);

#endif /* MATHILDA_NSUM_H */
