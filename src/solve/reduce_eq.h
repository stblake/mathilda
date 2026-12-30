/*
 * reduce_eq.h
 *
 * The complete univariate equation engine for `Reduce` (docs/notes/REDUCE_PLAN.md, Phase 1).
 *
 * `Solve` returns only the GENERIC solution of a polynomial equation; `Reduce`
 * must report the COMPLETE solution set, including every case where a leading
 * coefficient vanishes.  reduce_eq_univariate builds that as a DNF tree:
 *
 *   solve(p in x):
 *     lc = leading coeff of p in x
 *     lc a nonzero constant  ->  (generic solutions of p)
 *     otherwise              ->  (lc != 0 && generic solutions of p)
 *                             || (lc == 0 && solve(p with leading term dropped))
 *
 * The generic solutions come straight from `Solve` (reused); the vanishing-
 * coefficient recursion is the piece Solve does not provide.  This mirrors the
 * coefficient-vanishing recursion of `SolveAlways` (src/solve/solvealways.c).
 */
#ifndef REDUCE_EQ_H
#define REDUCE_EQ_H

#include "expr.h"
#include "reduce_form.h"
#include "reduce_opts.h"

/* Complete solution set of a single univariate polynomial equation `poly == 0`
 * in `var` over the complex numbers, as a DNF RForm.  `vars`/`nv` are the
 * ambient reduce variables (for atom classification).  `opts` forwards the
 * Cubics / Quartics radical flags onto the internal Solve calls.  Returns a
 * freshly-owned RForm; sets *ok = false (leaving the form meaningless, to be
 * freed) when the generic solver declines or hands back an unexpected shape,
 * so the caller can leave the whole Reduce unevaluated. */
RForm* reduce_eq_univariate(const Expr* poly, const Expr* var,
                            Expr** vars, int nv, bool* ok,
                            const ReduceOpts* opts);

/* Complete solution set of a single univariate TRANSCENDENTAL equation
 * `poly == 0` in `var` (Log/Exp/inverse-trig over `var`), rendered directly as
 * a logical-formula Expr* by re-entering `Solve` (which now combines multi-log
 * residuals and inverts Exp kernels). The rule-list `{{var -> v}, ...}` becomes
 * an Or of  `var == v`  disjuncts; a `ConditionalExpression[v, cond]` solution
 * (periodic `Element[C,Integers]` or the log/inverse-trig strip
 * `-Pi < Im[C] <= Pi`) becomes `cond && var == v`.
 *
 * Unlike reduce_eq_univariate this returns a raw Expr* rather than an RForm,
 * because those branch conditions are not polynomial atoms. Returns NULL when
 * Solve declines or hands back an unexpected shape, so the caller falls back to
 * the polynomial / echo path. An empty solution set yields False; a `{{}}`
 * (all-values) row yields True. */
Expr* reduce_eq_transcendental(const Expr* poly, const Expr* var,
                               const Expr* dom, const ReduceOpts* opts);

/* Realness of a solution value `v` over Reals, with every free parameter real:
 * 1 real, 0 never real, 2 real exactly when *cond_out (owned, evaluated; a
 * condition on the parameters such as -1 <= a <= 1 for ArcSin[a]) holds, -1
 * undecidable.  *cond_out is set only for the result 2. */
int reduce_value_reality(const Expr* v, Expr** cond_out);

/* Over Reals, reduce a Solve rule list `{{var -> v}, ...}` (consumed) to its
 * real members: a periodic family a + b C[k] is kept whole when its period and
 * offset are real, collapsed to its one candidate member, C[k] =
 * -Im[a]/Im[b], when the period is not real, and dropped when it has no real member.  A value that is real only for
 * some values of the (real) parameters -- ArcSin[a], Log[a] -- is kept with
 * its exact reality condition conjoined onto the row's ConditionalExpression.
 * Returns NULL (the caller declines) when the reality of a value can be
 * neither decided nor expressed as a condition. */
Expr* reduce_collapse_reals_families(Expr* sols);

/* The same collapse restricted to the periodic families (Solve's Reals
 * funnel): rows that are not a family are kept unchanged, without a reality
 * condition and without declining.  Consumes `sols`; NULL on decline. */
Expr* reduce_collapse_reals_family_values(Expr* sols);

/* The reality condition an equation imposes on its parameters over the Reals:
 * for `f(var) == g` (or the residual f(var) - g) where f is real at every real
 * var (Sinh, Exp, Sin, a real polynomial, ...), a real var forces g = f(var) to
 * be real, so every real solution lies where g is real.  Returns that
 * condition (owned, evaluated, in Reduce's solved form when it has one --
 * Sinh[x] == Sqrt[a] gives a >= 0), or NULL when there is none to assume (g
 * free of parameters, unconditionally real, or f possibly non-real). */
Expr* reduce_reals_rhs_assumption(const Expr* eq, const Expr* var);

/* reduce_collapse_reals_families (families_only false) or
 * reduce_collapse_reals_family_values (true) under the equation assumption
 * `assume` (borrowed, may be NULL): a parametric offset whose non-family part
 * is real wherever `assume` holds is decided as if real.  The I Pi -
 * ArcSinh[Sqrt[a]] branch of Sinh[x] == Sqrt[a] is then never real, and only
 * ArcSinh[Sqrt[a]] (with a >= 0) remains. */
Expr* reduce_collapse_reals_assuming(Expr* sols, bool families_only,
                                     const Expr* assume);

/* Solve's realness decision for a value `v` with free parameters over the
 * Reals (every parameter real): 1 real, 0 never real, 2 real exactly where
 * *cond_out (owned, reduced over the parameters) holds, -1 undecided.  Unlike
 * reduce_value_reality it drops measure-zero exclusions (b != 0), decides a
 * value with an explicit I by its ComplexExpand imaginary part (I a is real
 * only where a == 0), and cross-checks a negative or conditional verdict at
 * sample points, declining (-1) on any disagreement.  -1 for a value without
 * parameters. */
int reduce_value_reality_generic(const Expr* v, Expr** cond_out);

/* Solve's parametric Reals pass over the rule list `sols` (consumed): each
 * row whose values carry parameters is dropped when it is never real, or real
 * only on a measure-zero set of parameter values, and otherwise kept with its
 * reality condition (conjoined with the row's own condition and with
 * `constraint`, the statement's parameter-only conjuncts, borrowed, may be
 * NULL) as a ConditionalExpression on every value of the row.  A condition
 * that the assumptions `assume` (borrowed, may be NULL) imply is dropped, one
 * they contradict drops the row, and one that fails only on a measure-zero set
 * is dropped.  Rows of a periodic family (mentioning `fam_head`) and values of
 * undecided reality are left as they are.  Returns the new list. */
Expr* reduce_reals_param_rows(Expr* sols, const Expr* assume, const Expr* constraint,
                              const char* fam_head);

/* Registers the pass's nesting counter with TimeConstrained's unwind. */
void reduce_eq_init(void);

#endif /* REDUCE_EQ_H */
