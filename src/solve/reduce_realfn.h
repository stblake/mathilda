/*
 * reduce_realfn.h
 *
 * Elementary-real-function support for `Reduce` over the Reals (Phase 9): the
 * preprocessing rewrites (Abs sign-splitting, Mod->Floor, integer-part
 * defining-inequality isolation) and the head->domain table that the general
 * univariate sign diagram (reduce_realdiag.c) consults.
 *
 * The polynomial engines (reduce_univar.c, reduce_cad.c) require every atom to
 * be a polynomial.  This module is what lets a univariate real statement built
 * from Abs, real radicals (u^(p/q)), Log, bounded-domain inverse-trig, and the
 * isolated integer-part / Mod forms reach the sign-diagram machinery: Abs is
 * eliminated by case analysis, Mod/Floor by their defining inequalities, and the
 * remaining partial-domain functions are described by the domain table (a real
 * domain constraint + the boundary whose roots are breakpoints).
 */
#ifndef REDUCE_REALFN_H
#define REDUCE_REALFN_H

#include "expr.h"
#include <stdbool.h>

/* One real-domain constraint:  poly >= 0  (strict == false)  or  poly > 0
 * (strict == true).  A partial-domain node contributes one or two of these; the
 * general engine roots each `poly` for breakpoints and tests each at every
 * sample point as the domain gate. */
typedef struct { Expr* poly; bool strict; } RDomCon;

/* True iff `e` contains, with `x` somewhere in the argument, a node the
 * polynomial engines cannot take directly: Abs, Floor/Ceiling/Round/IntegerPart,
 * Mod, Log, bounded-domain inverse-trig, or an even-order rational-power
 * radical.  Drives reduce.c's decision to route to the Reals and preprocess. */
bool reduce_stmt_has_realfn(const Expr* e, const Expr* x);

/* True iff `e` is a single equation lhs == rhs whose every head over `x` is
 * holomorphic away from its branch cuts (Log, radicals, inverse trig, ...; no
 * Abs, Floor/Mod, piecewise selector, Re/Im/Arg/Conjugate).  Over the default
 * Complexes such an equation can have non-real solutions (Log[x] == I Pi at
 * x = -1), so reduce.c must not route it to the real sign diagram: it is
 * inverted on the principal branches instead, as Solve does. */
bool reduce_stmt_is_analytic_equation(const Expr* e, const Expr* x);

/* `e` is a Boolean combination (And / Or / Not) of equations and inequations
 * whose two sides are holomorphic in x away from branch cuts (no Abs, Re, Im,
 * Floor, piecewise head, ...).  Over the default domain such a statement is a
 * statement about complex x: Sqrt[x] != 0 holds at x = -1, where Sqrt[x] = I,
 * so it is not routed to the real sign diagrams (which read it as x > 0). */
bool reduce_stmt_is_analytic_eq_ne(const Expr* e, const Expr* x);

/* Over the default domain an equation or inequation is a statement about
 * complex values even beside an ordering inequality: only what appears
 * algebraically in an inequality is real.  So in a statement in the one
 * variable x, each equation / inequation atom with a radical, Log or inverse
 * trig of x (and no Abs, Re, Floor, ... of x) is replaced by its exact solved
 * form over the Complexes, Reduce[lhs == rhs, x, Complexes], negated for an
 * inequation: Sqrt[a] != 0 && a < 5 becomes !(a == 0) && a < 5, which is
 * a < 0 || 0 < a < 5 (a = -1 satisfies it: Sqrt[-1] = I).  Ordering atoms are
 * left alone.  NULL (nothing to rewrite, or an atom whose solved form is not a
 * polynomial formula in x alone) leaves the statement to the usual route. */
Expr* reduce_rewrite_analytic_atoms(const Expr* e, const Expr* x);

/* True iff `e` contains a selector piecewise head (Abs/Max/Min/Piecewise/Sign/
 * UnitStep/Ramp/Clip/HeavisideTheta/Boole/UnitBox) with one of the `nv` reduce
 * `vars` under it.  Drives the multivariate dispatch to case-split the piecewise
 * heads (reduce_piecewise_preprocess) into polynomial branches before FM/CAD. */
bool reduce_stmt_has_piecewise(const Expr* e, Expr** vars, int nv);

/* True iff `e` contains a square-root radical (Power[u, 1/2]) whose radicand
 * mentions one of the `nv` reduce `vars`.  Drives the multivariate dispatch to
 * rationalize radicals into polynomial constraints (reduce_piecewise_preprocess)
 * before the FM/CAD engines, which accept only polynomial atoms. */
bool reduce_stmt_has_radical(const Expr* e, Expr** vars, int nv);

/* True iff `e` contains a relation with a variable denominator (a Power[u, k] with
 * k a negative numeric exponent and u mentioning one of the `nv` reduce `vars`:
 * 1/x, 1/Sqrt[x], a/b).  Drives the multivariate dispatch to clear denominators
 * (p/q REL 0 -> p q REL 0 [&& q != 0], in reduce_piecewise_preprocess) into
 * polynomial atoms before the FM/CAD engines, which otherwise decline any atom
 * with a non-constant denominator (reduce_atom.c's nonconst_denom). */
bool reduce_stmt_has_fraction(const Expr* e, Expr** vars, int nv);

/* Rewrite the statement so the general real sign diagram can consume it:
 *   1. substitute every Mod[u,m] (m a positive constant) by u - m*Floor[u/m];
 *   2. expand a relational leaf that is linear in a single Floor/Ceiling/Round
 *      into its defining inequalities;
 *   3. eliminate every Abs[u] by sign-splitting into an Or of And-branches.
 * Radicals, Log and inverse-trig are left intact (the domain table handles
 * them).  Returns a freshly-owned rewritten Expr, or NULL when nothing fired
 * (the caller then keeps the original expression).  *changed reports whether a
 * rewrite fired. */
Expr* reduce_realfn_preprocess(const Expr* e, const Expr* x, bool* changed);

/* Multivariate (any variable count) preprocessing for the FM/CAD engines: the
 * domain-agnostic selector splits (Abs, Min/Max, Piecewise/Sign/UnitStep/Ramp/
 * Clip/HeavisideTheta/Boole/UnitBox) AND square-root radical rationalization
 * (Sqrt[u] REL c -> polynomial constraints in the `nv` reduce `vars`), iterated to
 * a fixpoint so an Abs exposed under a radical -- and a radical exposed by a split
 * -- both clear.  Returns a freshly-owned rewritten Expr, or NULL when nothing
 * fired.  *changed reports whether a rewrite fired.  The integer-part machinery is
 * univariate and lives in reduce_realfn_preprocess instead. */
Expr* reduce_piecewise_preprocess(const Expr* e, Expr** vars, int nv, bool* changed);

/* Append the real-domain constraints of every partial-domain node in `e` whose
 * argument contains `x` to the growable array (*cons,*n,*cap).  Each RDomCon
 * owns its `poly`; the caller frees them.  Used per-atom by the general engine
 * to build both its domain gate and its domain-boundary breakpoints. */
void reduce_real_domain_collect(const Expr* e, const Expr* x,
                                RDomCon** cons, int* n, int* cap);

#endif /* REDUCE_REALFN_H */
