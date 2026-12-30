#ifndef SUM_INTERNAL_H
#define SUM_INTERNAL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "expr.h"

/*
 * Shared helpers for the Sum sub-algorithms (Sum`Polynomial, Sum`Geometric,
 * Sum`Gosper).  Each takes/returns owned Expr* per the usual contract and
 * routes through the evaluator so existing builtins (ReplaceAll, Factor,
 * Together, ...) do the heavy lifting.
 */

/* Build head[args...] from `n` owned args, evaluate, free the call. */
Expr* sum_eval(const char* head, Expr** args, size_t n);

/* Evaluate e /. var -> val  (val and e are copied, not consumed). */
Expr* sum_subst(Expr* e, Expr* var, Expr* val);

/* Factor[e]; falls back to a copy of e if Factor leaves itself unevaluated.
 * e is not consumed. */
Expr* sum_factor(Expr* e);

/* True if e is free of var (FreeQ[e, var]). */
bool sum_free_of(Expr* e, Expr* var);

/* True if e contains an opaque indexed accessor (v[i] for an undefined v) whose
 * argument depends on var.  Used to bail out of Gosper and to skip the
 * closed-form cascade on a short finite range, where such a body has no closed
 * form and only churns Simplify.  Defined in sum_gosper.c. */
bool sum_body_has_opaque_index(Expr* e, Expr* var);

/* Integer poles of the summand f (evaluated, var free): the integer roots of
 * the linear factors (exact numeric coefficients) of Denominator[Together[f]].
 * Writes up to cap roots to out and returns the count.  A root that depends on
 * a parameter is not reported (an irreducible factor of degree >= 2 over Q has
 * no rational root, so every integer pole is a linear factor's). */
size_t sum_integer_poles(Expr* f, Expr* var, int64_t* out, size_t cap);

/* Solve eqn == 0 identically in var for the unknowns u[0..nu-1], in which eqn
 * is linear (coefficient comparison + Solve over Q(params)); see sum_util.c.
 * eqn is borrowed; returns Solve's (Quiet) result. */
Expr* sum_solve_linear_coeffs(Expr* eqn, Expr* var, Expr** u, size_t nu);

/* Present a closed form in the bound symbol (boundvars = {n}) for integer n:
 * merge integer-exponent powers, Gamma -> factorials -> Binomial; kept only
 * when no larger.  Consumes r; see sum_tidy.c. */
Expr* sum_tidy_closed_form(Expr* r, Expr* boundvars);

/* e with each product c Binomial[x, y] rewritten as c' Binomial[x +- 1, y +-
 * 1] when that is smaller -- (k - m)/(m + 1) Binomial[k, m] is Binomial[k, m
 * + 1] -- an identity of rational functions in x and y (sum_tidy.c).  e
 * borrowed; returns owned (a copy of e when nothing shrinks). */
Expr* sum_binomial_contract(Expr* e);

/* Verify a closed form cf of Sum[f, {var, imin, imax}] in the bound symbol
 * nsym against direct enumeration at the first SU_VERIFY_POINTS integers
 * nsym >= 0 with a nonempty range: the largest three must agree exactly (a
 * closed form "for generic n" may miss only small edge cases such as n = 0).
 * Messages are quiet.  False rejects the closed form. */
bool sum_verify_at_integers(Expr* cf, Expr* f, Expr* var, Expr* imin, Expr* imax,
                            Expr* nsym);

/* As sum_verify_at_integers, consuming cf: NULL on rejection, else cf --
 * plus (s(v) - cf(v)) KroneckerDelta[nsym, v] for each small index v below
 * the verified tail where cf is finite but disagrees with the enumeration
 * (a closed form right only for n >= 1: 2^(2 n - 1) for Sum[Binomial[2 n,
 * 2 k], {k, 0, n}] becomes 2^(2 n - 1) + KroneckerDelta[n, 0]/2). */
Expr* sum_verify_and_patch(Expr* cf, Expr* f, Expr* var, Expr* imin, Expr* imax,
                           Expr* nsym);

/* Closed form of the bilateral series Sum[f, {var, -Infinity, Infinity}]
 * (sum_bilateral.c): residues of Pi Cot[Pi k] R(k) (Pi Csc for (-1)^k R(k))
 * at the poles of a rational R, or a Jacobi theta function for A B^(k^2)
 * C^k.  NULL when neither applies; *diverges is set when a pole of R lies on
 * the integers (a term is infinite: the caller reports Sum::div).  var must
 * be unbound (shadowed) by the caller. */
Expr* sum_bilateral_closed_form(Expr* f, Expr* var, bool* diverges);

/* The condition of the bilateral closed form beyond the two halves'
 * convergence: for a rational summand, that no pole lies on the integers (And
 * of !(z in Integers) over the symbolic roots z of its denominator, one per
 * class +-z + Z); for a Gaussian one A B^(k^2) C^k, Abs[B] < 1.  NULL when
 * there is none. */
Expr* sum_bilateral_condition(Expr* f, Expr* var);

/* Is Re[a] > 0 decided True (a numeric, or by Refine under $Assumptions)?
 * Zeta[m, a] and LerchPhi[z, m, a] read Sum ((k + a)^2)^(-m/2), which is the
 * series Sum (k + a)^(-m) for an odd m only there; elsewhere the stages write
 * the digamma form, which is the series wherever no term is a pole. */
bool sum_re_positive(Expr* a);

/* Convenience: integer node. */
Expr* sum_int(int64_t v);

/* a - b  (both copied), evaluated. */
Expr* sum_sub(Expr* a, Expr* b);

/* Parse the (f, i[, imin, imax]) argument shape shared by every stage.
 * Returns true and sets f and var (and, when definite, imin and imax) for
 * head[f,i] (indefinite, argc==2) or head[f,i,imin,imax] (definite, argc==4).
 * The out pointers alias res's args (not copied). */
bool sum_stage_args(Expr* res, Expr** f, Expr** var,
                    Expr** imin, Expr** imax, bool* definite);

/* Register the nesting counters of sum_converge.c / sum_util.c with
 * TimeConstrained's unwind (called from sum_init). */
void sum_converge_init(void);
void sum_util_init(void);

#endif
