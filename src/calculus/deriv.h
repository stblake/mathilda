/*
 * deriv.h -- Symbolic differentiation (D, Dt, Derivative)
 *
 * Provides a native C implementation of Mathematica-style differentiation,
 * replacing the earlier rule-based src/internal/deriv.m bootstrap. All
 * elementary differentiation identities (sums, products, powers, exp/log,
 * trig, hyperbolic, inverse trig/hyperbolic, chain rule on unknown
 * functions) are encoded directly in C so that differentiation does not
 * depend on the pattern matcher for its core cases. See deriv.c for the
 * full implementation and a discussion of the evaluation strategy.
 */
#ifndef MATHILDA_DERIV_H
#define MATHILDA_DERIV_H

#include "expr.h"

/* Register D, Dt and Derivative with the symbol table. Safe to call
 * multiple times; idempotent with respect to attributes. */
void deriv_init(void);

/* Numeric values of derivatives that stay symbolically inert.
 *
 * D[RiemannR[x], x] is the inert Derivative[1][RiemannR][x] (as in the
 * reference), yet Derivative[1][RiemannR][2.] should be a number, so that
 * FindRoot and friends can Newton on it.  A special-function module
 * registers a C evaluator for its function name; the evaluator calls it for
 * every application Derivative[n..][f][args..] whose innermost head is f.
 * The evaluator gets the whole application (borrowed) and returns a new
 * value, or NULL to leave it inert (symbolic or exact arguments, an order it
 * does not provide).  This is a system rule, not a user SubValue: it does
 * not appear in SubValues[Derivative].  fname must be interned.  `nargs` is
 * the number of derivative orders the evaluator handles (Derivative[n][f] of
 * a one-argument f: 1), so Derivative[1, 0][Zeta] of the two-argument Zeta,
 * which the one-argument evaluator leaves inert, is not reported as having a
 * value (FindRoot falls back to a difference quotient on an inert one). */
typedef Expr* (*DerivNumericFn)(const Expr* call);
void deriv_register_numeric(const char* fname, DerivNumericFn fn, size_t nargs);
/* The registered evaluator for dop = Derivative[n..][f] with that many
 * orders, or NULL. */
DerivNumericFn deriv_numeric_for(const Expr* dop);
/* Apply the registered evaluator to call = Derivative[n..][f][args..]:
 * a new value, or NULL. */
Expr* deriv_apply_numeric(const Expr* call);

/* Public built-ins. The semantics follow Mathematica:
 *   D[f, x]              -- partial derivative of f with respect to x.
 *   D[f, {x, n}]         -- n-th partial derivative (n >= 0).
 *   D[f, x, y, ...]      -- mixed derivative (chained).
 *   Dt[f]                -- total derivative of f (symbols are dependent
 *                            unless they are numeric or recognized constants).
 *   Dt[f, x]             -- equivalent to D[f, x] (partial form).
 *   Dt[f, {x, n}]        -- equivalent to D[f, {x, n}].
 *   Dt[f, x, y, ...]     -- mixed total derivative.
 *   Derivative[...][f]   -- the higher-order derivative operator. The
 *                            built-in below only provides attribute hooks
 *                            for the head symbol Derivative; the composite
 *                            forms Derivative[n][f][x] are simplified
 *                            implicitly by D itself when they appear inside
 *                            a larger expression.
 */
Expr* builtin_d(Expr* res);
Expr* builtin_dt(Expr* res);
Expr* builtin_derivative(Expr* res);

/* Reduce Derivative[n1,...,nm][Function[...]] to an equivalent Function[body']
 * whose body has been differentiated in place.
 *
 *   deriv_head  -- the Derivative[n1,...,nm] head (must have arity >= 1,
 *                  all arguments must be nonnegative integers)
 *   pure_fn     -- the Function[...] expression being wrapped
 *
 * Supports all Function signatures handled by apply_pure_function:
 *   Function[body]              (slot form,  differentiate wrt Slot[i])
 *   Function[Null, body, attrs] (slot form with attributes)
 *   Function[x, body]           (single named parameter)
 *   Function[{x1,...}, body]    (named parameter list)
 *
 * Returns a fresh Function[...] expression on success or NULL if the shape
 * is not supported. The input expressions are NOT consumed. */
Expr* derivative_of_pure_function(Expr* deriv_head, Expr* pure_fn);

/* Reduce Derivative[n1,...,nm][f] where ``f`` is a plain symbol with one
 * or more DownValues, by constructing a Function[{t1,...,tm}, f[t1,...,tm]]
 * whose body is the DownValue-expanded result and then differentiating
 * that body via derivative_of_pure_function.
 *
 *   deriv_head -- the Derivative[n1,...,nm] head (must have arity >= 1,
 *                 all arguments must be nonnegative integers)
 *   fsym       -- the wrapped target: a symbol with DownValues, or a compound
 *                 head (g[1], Subscript[f, 1]) whose innermost symbol has
 *                 SubValues (issue #359)
 *
 * A symbol with no DownValues that is a built-in NumericFunction (Exp, Sin,
 * BesselJ, ...) reduces instead to the closed form of D[f[#1..#m], ...] as a
 * pure Function, eta-reduced to a bare symbol when the body is g[#1..#m]
 * (Derivative[1][Exp] -> Exp, Derivative[1][Log] -> 1/#1 &).
 *
 * Returns a fresh Function[...] (or symbol) on success. Returns NULL when
 *   - fsym is neither a symbol nor a compound head,
 *   - fsym has no DownValues and is not a built-in with a closed-form
 *     derivative (so Derivative[1][f] for an undefined f stays inert),
 *   - the constructed call f[t1,...,tm] does not rewrite (e.g. arity or
 *     pattern mismatch), or
 *   - any orders in deriv_head are non-integer or negative.
 * The input expressions are NOT consumed. */
Expr* derivative_of_symbol(Expr* deriv_head, Expr* fsym);

/* Derivative[n1..nm][Derivative[k1..km][f]] -> Derivative[n1+k1, ..., nm+km][f]
 * (unevaluated) when every order is a nonnegative machine integer and the
 * arities agree; NULL otherwise.  `outer_head` is Derivative[n1..nm], `inner`
 * is Derivative[k1..km][f].  Neither is consumed (audit Derivative#3). */
Expr* derivative_merge_nested(Expr* outer_head, Expr* inner);

/* Derivative[n][InverseFunction[f]] for a single order n >= 1: the
 * inverse-function rule (f^-1)' = 1/f'(f^-1), as the pure function
 * 1/Derivative[1][f][InverseFunction[f][#1]] & (n = 1), or Derivative[n-1]
 * of it (n > 1), which the pure-function pipeline then differentiates.
 * NULL when `inv` is not a one-argument InverseFunction[f] or the order is
 * not a single positive integer.  Borrows both arguments. */
Expr* derivative_of_inverse_function(Expr* deriv_head, Expr* inv);

#endif /* MATHILDA_DERIV_H */
