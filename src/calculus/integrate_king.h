/*
 * integrate_king.h -- Definite integration by the general King reflection
 * (reflection-averaging) technique.
 *
 * For a finite interval [a,b] the substitution x -> a+b-x is an exact
 * measure-preserving bijection, so
 *     Integrate[f(x), {x,a,b}] = (1/2) Integrate[f(x) + f(a+b-x), {x,a,b}].
 * When the reflected sum h(x) = f(x) + f(a+b-x) collapses to a CONSTANT c the
 * value is immediate:  c (b-a)/2.  This is the classic trick behind
 *     Integrate[1/(1 + Tan[x]^s), {x,0,Pi/2}] = Pi/4
 * (f(x)+f(Pi/2-x) = 1 for every real s), which has no elementary antiderivative.
 *
 * The constant c is read off as h at the interval midpoint (Simplify[h /. x->(a+b)/2]);
 * because the symbolic zero-test is defeated by irrational exponents / cofunction
 * identities (Simplify cannot prove 1/(1+Tan^s)+1/(1+Cot^s) == 1), constancy is
 * screened NUMERICALLY across several interior points and the final value is
 * cross-checked against NIntegrate.  If h is not in fact constant the candidate
 * c (b-a)/2 fails the NIntegrate check and the stage declines -- so a mis-detected
 * constancy can never produce a wrong answer.
 *
 * When h is not constant but SIMPLER than f -- over the exponential field its
 * kernels span a strictly smaller part of f's, as for Cos[x]/(1 + E^x) on
 * [-Pi/2, Pi/2] (h = Cos[x]) and Cos[x]^4/(1 + E^(3 x)) (h = Cos[x]^4, which
 * Simplify writes with Cos[2 x] and Cos[4 x]) --
 * the identity still pays: the value is half the ordinary definite integral of
 * Simplify[h] (king_average), cross-checked the same way.  The identity needs
 * f integrable: a pole the detector places inside (a, b) requires the
 * shared convergence certificate (integrate_converge.h; Tan[x] on [-2, 2]
 * has h = 0 and a divergent integral).
 *
 * The distinct f = x g(x), g invariant, shape (integrate_kingreflect_try,
 * integrate_beta.c) belongs to the method too: Method -> "King" and
 * Integrate`King run it after this stage.
 *
 * Reachable via Method -> "King" / "Reflection" and the explicit entry point
 *   Integrate`King[f, {x, a, b}].
 */

#ifndef MATHILDA_INTEGRATE_KING_H
#define MATHILDA_INTEGRATE_KING_H

#include "expr.h"
#include <stdbool.h>

/* General King reflection on a finite interval [a,b].  Borrowed args;
 * assumptions may be NULL.  Returns a fresh value or NULL to fall through. */
Expr* integrate_king_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions);

/* True when the reflection x -> a+b-x maps an exponential kernel E^p of f
 * (p a polynomial of degree >= 2 in x, after TrigToExp) to one algebraically
 * independent of f's: p(a+b-x) -+ p(x) is not constant.  Then f(x) and
 * f(a+b-x) share no relation through that kernel -- f is not reflection-
 * invariant and f + f(a+b-x) is never simpler -- so a stage that would test
 * either by Simplify declines at once (issue #275).  Borrowed args. */
bool integrate_king_reflection_independent(Expr* f, Expr* x, Expr* a, Expr* b);

/* Explicit builtin.  Strict: NULL on any non-applicable input. */
Expr* builtin_integrate_king(Expr* res);

/* Register the builtin + attributes + docstring. */
void integrate_king_init(void);

#endif /* MATHILDA_INTEGRATE_KING_H */
