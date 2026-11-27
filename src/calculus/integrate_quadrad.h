/* integrate_quadrad.h
 *
 * Integration of rational functions of x and radicals of a common *quadratic*
 * argument.  Recognises an integrand of the form
 *
 *     R[x, (a x^2 + b x + c)^(n1/2), (a x^2 + b x + c)^(n2/2), ...]
 *
 * where R is rational in its arguments, a, b, c are free of x, every radical is
 * a square root (denominator 2) and they share the same degree-2 radicand.
 * Three tiers are tried in order; the first that closes answers:
 *
 *   1. ArcSin recogniser.  k/Sqrt[c - x^2] with k and c free of x is
 *      k ArcSin[x/Sqrt[c]] (c may be symbolic), the standard real form.
 *
 *   2. Closed forms by partial fractions (qr_direct).  Writing f = E(x) +
 *      H(x)/Sqrt[rad] with E, H rational in x, E is integrated as a rational
 *      function and H is split into a polynomial part and simple poles: a
 *      polynomial term x^n/Sqrt[rad] reduces to I_0 = Int 1/Sqrt[rad] (Log /
 *      ArcSinh / ArcSin), a pole term 1/((x - p) Sqrt[rad]) is ArcTanh / ArcTan.
 *      Each block is an exact identity, also for a symbolic a.  A shape it
 *      cannot decompose (a repeated or irreducible-quadratic pole, a rational
 *      part that does not close) falls through to tier 3.
 *
 *   3. Euler substitution.  One substitution rationalises the integrand into a
 *      rational function of a fresh u, which the cascade integrates (the
 *      rational stage, exactly); the antiderivative is back-substituted.  To keep
 *      the constants real, exactly ONE substitution is chosen by the sign of the
 *      leading coefficient a (and, when a < 0, the discriminant b^2 - 4 a c):
 *
 *        a > 0                         Euler I:   sqrt(a x^2+b x+c) = sqrt(a) x + u
 *        a < 0 and b^2 - 4 a c > 0     Euler III: sqrt(a x^2+b x+c) = (x - alpha) u
 *        a symbolic                    Euler I    (best-effort, a > 0 branch)
 *
 *      An a < 0 radicand with b^2 - 4 a c <= 0 has no real branch and declines.
 *
 * No tier re-verifies its answer by differentiation: each is an exact identity
 * or an exact change of variable, so the result is correct once the reduced
 * integral closes (the same convention as integrate_linrad.c).
 *
 * Examples the other stages miss cleanly:
 *
 *     Integrate[1/Sqrt[x^2 + 1], x]    -> ArcSinh[x]
 *     Integrate[1/Sqrt[1 - x^2], x]    -> ArcSin[x]
 *     Integrate[Sqrt[x^2 + x + 1], x]
 */
#ifndef INTEGRATE_QUADRAD_H
#define INTEGRATE_QUADRAD_H

#include "expr.h"

/* Direct entry point for the Integrate dispatcher's Automatic cascade.  Chooses
 * and applies a real-valued Euler substitution and recurses into the full
 * integrator.  Returns a freshly owned antiderivative of `f` with respect to
 * symbol `x`, or NULL when `f` is not a rational function of square roots of a
 * single quadratic argument (or the reduced rational integral does not close).
 * Does NOT take ownership of `f` or `x`. */
Expr* integrate_quadrad_try(Expr* f, Expr* x);

/* `Integrate`QuadraticRadicals[f, x]` builtin.  Same algorithm as the cascade
 * entry.  Strict: returns NULL (unevaluated) when the substitution does not
 * apply or the reduced rational integral does not close. */
Expr* builtin_integrate_quadrad(Expr* res);

/* Register the package builtin + attributes + docstring.  Called from
 * integrate_init(). */
void integrate_quadrad_init(void);

#endif /* INTEGRATE_QUADRAD_H */
