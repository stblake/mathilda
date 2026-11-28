/* integrate_derivdivides.h
 *
 * Integration by substitution -- the classical "derivative-divides" method
 * (Maxima's `diffdiv`, Moses' SIN program).  Recognises an integrand of the
 * shape
 *
 *     f(x) = c . h(u(x)) . u'(x)
 *
 * for some kernel u(x), reduces the problem to  Integrate[h[u], u]  and
 * back-substitutes  u -> u(x).  Examples that the rational / Risch / table
 * stages miss:
 *
 *     Integrate[Sin[x] Sqrt[1 - Cos[x]], x]   -> 2/3 (1 - Cos[x])^(3/2)
 *     Integrate[x Exp[x^2], x]                -> Exp[x^2]/2
 *     Integrate[1/(x Log[x]), x]              -> Log[Log[x]]
 *
 * Two complementary strategies, each followed by an unconditional
 * verification-by-differentiation gate (Simplify[D[result, x] - f] === 0),
 * which is what selects the correct branch when a substitution introduces
 * multiple inverse-function branches:
 *
 *   (1) Direct quotient:  q = Cancel[Together[f / D[u(x), x]]], then
 *       q /. u(x) -> u; accept when the result is free of x.  Picks the
 *       correct radical branch inherently (no squaring) and handles
 *       transcendental compositions such as Exp[x^2].  Quiet and cheap.
 *
 *   (2) Eliminate / Solve:  build the differential relation via
 *       Eliminate[{Dt[y] == f Dt[x], u == u(x), Dt[u == u(x)]}, {x, Dt[x]}],
 *       Solve for Dt[y], reduce each branch with Factor //@ , PowerExpand and
 *       Cancel[. / Dt[u]], and integrate the branch that differentiates back
 *       to f.  Handles algebraic entanglement the direct method cannot (e.g.
 *       1/Cos[x] canonicalised to Sec[x], or a radical kernel such as
 *       u = Sqrt[Tan[x]]).  Eliminate's ::ifun / ::alg branch-caveat
 *       diagnostics are muted while the stage runs it.
 *
 * Which entry runs which strategy:
 *   - Automatic cascade (try_derivdivides in integrate.c): both strategies
 *     (integrate_derivdivides_full_cascade), except on a pseudo-elliptic or
 *     elliptic-curve integrand, which gets the direct quotient only
 *     (integrate_derivdivides_try_cascade).  Every candidate kernel is bounded
 *     by 0.5 s of CPU time (DD_CASCADE_CANDIDATE_SECONDS, with a load-scaled
 *     wall-clock backstop), the stage as a whole by 3 s of CPU time
 *     (DD_CASCADE_TOTAL_SECONDS), and both by Integrate's TimeConstraint
 *     (integrate_derivdivides_set_budget).
 *   - Explicit Method -> "DerivativeDivides" and Integrate`DerivativeDivides:
 *     both strategies, no per-candidate or stage budget; only an explicit
 *     TimeConstraint bounds them.
 *
 * Kernels are every x-dependent subexpression of the integrand.  A kernel that
 * is not a subexpression is not searched: Sin[x]^3 over u = Cos[x] (the
 * Pythagorean reduction Sin[x]^2 = 1 - u^2) closes only with the pinned
 * Method -> {"DerivativeDivides", "Substitution" -> Cos[x]}.
 */
#ifndef INTEGRATE_DERIVDIVIDES_H
#define INTEGRATE_DERIVDIVIDES_H

#include "expr.h"

/* The direct quotient strategy only (strategy 1 above), unbudgeted: fast,
 * emits no diagnostics, and picks the correct branch inherently.  Returns a
 * freshly owned antiderivative of `f` with respect to symbol `x`, or NULL
 * when no kernel substitution closes the integral.  Does NOT take ownership
 * of `f` or `x`. */
Expr* integrate_derivdivides_try(Expr* f, Expr* x);

/* Explicit `Method -> "DerivativeDivides"` entry.  Runs the direct strategy
 * and then the thorough Eliminate/Solve branch-search (strategy 2), the same
 * combination as the `Integrate`DerivativeDivides` builtin.  May emit
 * Eliminate's ::ifun / ::alg diagnostics.  Does NOT take ownership of `f`/`x`. */
Expr* integrate_derivdivides_full(Expr* f, Expr* x);

/* The Automatic cascade's entry points: integrate_derivdivides_try / _full with
 * every candidate kernel bounded by 0.5 s of CPU time (its substitution and
 * sub-integral, both passes) and the stage by 3 s of CPU time in all. */
Expr* integrate_derivdivides_try_cascade(Expr* f, Expr* x);
Expr* integrate_derivdivides_full_cascade(Expr* f, Expr* x);

/* Explicit `Method -> {"DerivativeDivides", "Substitution" -> sub}` entry.
 * Trials only the user-pinned kernel `sub` (no automatic kernel search),
 * running the direct strategy and then the Eliminate/Solve branch-search.
 * Strict: returns NULL (unevaluated) when `sub` does not close the integral —
 * there is no fallback to other kernels.  Does NOT take ownership of `f`, `x`,
 * or `sub`. */
Expr* integrate_derivdivides_with_sub(Expr* f, Expr* x, Expr* sub);

/* `Integrate`DerivativeDivides[f, x]` builtin.  Runs the direct strategy and
 * then the more thorough Eliminate/Solve branch-search (strategy 2).  Strict:
 * returns NULL (unevaluated) when neither strategy produces a result that
 * differentiates back to f. */
Expr* builtin_integrate_derivdivides(Expr* res);

/* Register the package builtin + attributes + docstring.  Called from
 * integrate_init(). */
void integrate_derivdivides_init(void);


/* Set the wall-clock budget, in seconds, for the kernel search of the current
 * integral's cascade descent; <= 0 or HUGE_VAL means unbounded.  Called by
 * integrate_arm_budget once per user-level integral (it dedupes the
 * evaluator's fixed-point re-entries).
 *
 * The Automatic cascade sets this from `Integrate`'s TimeConstraint option
 * (default 3 s) because this stage is, measured from inside the cascade, very
 * nearly its entire cost on an integrand Integrate cannot close -- through the
 * Eliminate/Solve search and through the per-kernel recursion back into
 * Integrate. The explicit `Method -> "DerivativeDivides"` surface is a direct
 * request for the full search and is unbounded unless the caller passes
 * TimeConstraint. */
void integrate_derivdivides_set_budget(double seconds);

#endif /* INTEGRATE_DERIVDIVIDES_H */
