/* risch_util.h — shared low-level helpers for the transcendental Risch modules.
 *
 * The small evaluation / predicate / polynomial primitives used across the
 * transcendental Risch subsystem (integrate_risch_transcendental.c, its tower
 * and RDE layers, and the case modules split out of it).  Each is a thin,
 * host-grounded wrapper over Mathilda's Expr/eval/poly machinery — build a
 * call, evaluate it, read back a predicate or coefficient.  Defined in
 * risch_util.c.
 *
 * These carry the historical `rt_` prefix ("Risch transcendental") and are the
 * one implementation shared by every module in the subsystem; risch_tower.h and
 * integrate_risch_rde.h include this header so their consumers see the helpers.
 */

#ifndef MATHILDA_RISCH_UTIL_H
#define MATHILDA_RISCH_UTIL_H

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"
#include "risch_verbose.h"   /* g_rv_level: RT_STAGE traces */

/* Build-and-evaluate. */
Expr* rt_eval_call(const char* head, Expr** args, size_t n);
bool rt_verify_antideriv_cheap(Expr* result, Expr* f, Expr* x);  /* exact rational-cost tests only (see risch_util.c) */  /* adopts args elems */
/* Polynomial-algebra primitives (PolynomialGCD, ...) that came back unevaluated
 * through rt_eval_call; see risch_util.c.  Monotone counter. */
extern unsigned long g_rt_prim_unevaluated;
Expr* rt_eval_own(Expr* e);                                   /* frees e, returns eval */
Expr* rt_eval1(const char* head, Expr* a);
Expr* rt_eval2(const char* head, Expr* a, Expr* b);
/* SolveAlways[eqn, vars] as a quiet probe (no print, invisible to Check); args consumed. */
Expr* rt_solve_always_quiet(Expr* eqn, Expr* vars);
/* Solve the polynomial identity eqn (in vars) of an ansatz for its constant
 * `unknowns` (borrowed List of symbols) over Q(every other symbol): Solve on
 * the coefficient list.  NULL when lhs is not polynomial in vars or a rule
 * binds a non-unknown; {} = inconsistent (generic in the parameters).  eqn and
 * vars are consumed. */
Expr* rt_solve_ansatz(Expr* eqn, Expr* vars, const Expr* unknowns);
/* The symbolic parameters of e (Global` leaf symbols not in vars, not
 * Constant); *nonrat set when one sits outside a rational position. */
void  rt_collect_params(const Expr* e, const Expr* vars, bool rat, bool* nonrat,
                        const char*** out, size_t* n, size_t* cap);
Expr* rt_eval3(const char* head, Expr* a, Expr* b, Expr* c);
Expr* rt_template(const char* tmpl, const char** names, Expr** vals, size_t n);

/* Predicates. */
bool  rt_head_is(const Expr* e, const char* name);   /* e == name[...] ? */
bool  rt_is_true(const Expr* e);
bool  rt_is_rat_const(const Expr* e);                /* nonzero rational-number constant */
bool  rt_free_of_x(Expr* e, Expr* x);                /* FreeQ[e, x] */
bool  rt_free_of_head(Expr* e, const char* head);    /* FreeQ[e, head] */
bool  rt_is_poly(Expr* e, Expr* x);                  /* PolynomialQ[e, x] */
bool  rt_is_zero(Expr* e);                           /* exact structural zero test */
bool  rt_residual_zero(Expr* diff, const Expr* answer, bool expand); /* Together, or PZQ for a RootSum answer; consumes diff */
bool  rt_has_algebraic_of_x(Expr* e, Expr* x);       /* radical / Surd / Root of x anywhere */
bool  rt_has_transcendental_constant(Expr* e, Expr* x); /* Log[2], E^2, Pi, ... free of x */

/* Polynomial accessors. */
long  rt_degree(Expr* e, Expr* x);                   /* deg_x, or -1 if not a polynomial in x */
Expr* rt_coefficient_list(Expr* e, Expr* vars);      /* quiet CoefficientList, or NULL if it does not reduce; adopts both */
Expr* rt_coeff(Expr* e, Expr* x, long k);            /* Coefficient[e, x, k] */

/* Commensurability-class primitive exponent (see risch_util.c). */
Expr* rt_class_primitive(Expr** ws, size_t nw, long* kof);

/* First x-dependent kernel argument/exponent (borrowed), or NULL. */
Expr* rt_find_log_of_x(Expr* e, Expr* x);
Expr* rt_find_exp_of_x(Expr* e, Expr* x);

/* True iff kernel-defining function u is a rational function of x alone
 * (no nested exp/log of x) — i.e. a valid single extension. */
bool  rt_kernel_simple(Expr* u, Expr* x);

/* Diff-back verifier: is Simplify[D[result,x] - f] identically 0? */
bool  rt_verify_antideriv(Expr* result, Expr* f, Expr* x);
bool  rt_exact_zero_trigexp(Expr* d, Expr* x);   /* exact: Together[TrigToExp[d]] == 0, logs + exps normalised; borrows */

/* Cascade-stage profiler: RT_STAGE(fn, f, x) calls fn(f, x), timing it on
 * stderr when MATHILDA_RT_PROFILE is set (stages slower than 50 ms). */
int   rt_profile_on(void);
Expr* rt_stage_timed(const char* name, Expr* (*fn)(Expr*, Expr*), Expr* f, Expr* x);
/* ... and traced under Risch`$VerboseLevel (risch_verbose.h): the stage that
 * answers at level 1, every stage tried at level 2. */
#define RT_STAGE(fn, f, x) ((g_rv_level || rt_profile_on()) ? rt_stage_timed(#fn, fn, f, x) : fn(f, x))

#endif /* MATHILDA_RISCH_UTIL_H */
