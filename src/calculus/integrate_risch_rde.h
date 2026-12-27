/* integrate_risch_rde.h — Bronstein Chapter 6 Risch differential equation.
 *
 * The Risch DE solver  D[y] + f y = g,  factored out of the transcendental
 * integrator (integrate_risch_transcendental.c) into its own module.  Two
 * layers:
 *
 *   - the BASE field C(x), D = d/dx (rde_base and the classical §6.1–6.5 stack:
 *     WeakNormalizer, RdeNormalDenominator, RdeBoundDegreeBase, SPDE,
 *     PolyRischDENoCancel), an audited, complete decision procedure for that
 *     field;
 *   - the recursive TOWER lift (Gap 1): the same Bronstein boxes over an
 *     arbitrary K_m = C(x)(t_0..t_m), parameterised by the RdeCtx derivation
 *     abstraction, for the primitive (RT_LOG) top, non-cancellation branch
 *     (rde_tower and the *_field helpers).
 *
 * The module reuses a handful of small tower/eval helpers that remain DEFINED in
 * integrate_risch_transcendental.c (declared extern below) so the two files
 * share one implementation; and it exposes the RtTower / RdeCtx / RdeSpde types
 * plus the solver entry points that the integrator and the Risch` builtins call.
 */

#ifndef MATHILDA_INTEGRATE_RISCH_RDE_H
#define MATHILDA_INTEGRATE_RISCH_RDE_H

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"
#include "risch_util.h"    /* shared rt_ eval/predicate/poly helpers */
#include "risch_tower.h"   /* RtKind / RtTower (the differential tower) */

/* Derivation context for the recursive Risch DE: the current top monomial
 * tau = t_m (kind T->kind[m]) with the lower tower vars {x, t_0..t_{m-1}} = k as
 * a transcendental coefficient field.  m < 0 selects the base field C(x). */
typedef struct {
    RtTower* T;
    long     m;      /* current top monomial index; m < 0 => base field C(x)   */
    Expr*    x;
    Expr*    tau;    /* polynomial variable: T->t[m] (m>=0) or x (m<0), borrowed */
} RdeCtx;

/* SPDE reduction result: a solution q of a Dq + b q = c with deg(q) <= n has the
 * form q = alpha*H + beta, where deg(H) <= m and D H + b H = c. */
typedef struct { Expr* b; Expr* c; long m; Expr* alpha; Expr* beta; } RdeSpde;
void rde_spde_free(RdeSpde* s);

/* ---- Solver entry points (defined in integrate_risch_rde.c) --------------- */

/* Base field C(x): solve D y + f y = g for a rational y (Bronstein Ch.6).
 * Returns y (owned), 0 when g == 0, or NULL for the authoritative "no solution". */
Expr* rde_base(Expr* f, Expr* g, Expr* x);

/* Solve q' + i u' q = p for q in C(x) (f = i u'); NULL == no solution. */
Expr* rt_solve_rde(Expr* p, long i, Expr* u, Expr* x);

/* Recursive Risch DE over the tower: solve D_tower[y] + f y = g for y in K_m
 * (C->m).  m < 0 delegates to rde_base; m >= 0 with a primitive (RT_LOG) top
 * runs the literal Bronstein reduction (Gap 1a), certified by the exact tower
 * identity.  NULL == no solution / out of the current increment's scope. */
Expr* rde_tower(Expr* f, Expr* g, RdeCtx* C);

/* The base RDE's algebraic-constant mode flag, for the TimeConstrained unwind
 * registry (integrate_risch_transcendental_init). */
int* rde_alg_mode_ptr(void);
int* rde_talg_mode_ptr(void);   /* the tower RDE's algebraic mode (issue #288) */

/* The parametric Risch DE (Bronstein [SI] ch. 7, ParamRischDE; campaign step
 * 3a): g is linear in the unknown constant symbols `unknowns` (a List, borrowed;
 * D = 0, absent from f).  Solves D y + f y = g for y in K_m and the unknowns
 * together.  Returns 1 with *y (owned) and *sol (owned List of the unknowns'
 * values, a free one taken as 0; the identity holds exactly), 0 when no values
 * of the unknowns admit a solution (proved), -1 undecided (marked). */
int rde_tower_param(Expr* f, Expr* g, RdeCtx* C, Expr* unknowns,
                    Expr** y_out, Expr** sol_out);
/* Its mode flag, for the TimeConstrained unwind registry. */
int* rde_par_mode_ptr(void);

/* New logarithms of an antiderivative in K_L(new logs), decided by the
 * structure theorem (risch_field_integrate.c): folds the reducible ones into
 * the tower; *status 1 all folded, 0 leftovers proved independent (not in
 * K_L + C), -1 undecided.  Consumes R; returns the folded expression. */
Expr* rt_reduce_new_logs_ext(Expr* R, RtTower* T, long L, Expr* x, int* status);

/* Bronstein SPDE box (§6.4) over k(x)[tau]: 1 + *out on success, 0 for no
 * solution of degree <= n. */
int rde_spde_field(Expr* a, Expr* b, Expr* c, RdeCtx* C, long n, RdeSpde* out);

/* PolyRischDENoCancel over k(x)[tau] (§6.5, deg_tau(b) >= 1): q (owned) or NULL. */
Expr* rde_polyrischde_nocancel_field(Expr* b, Expr* c, RdeCtx* C, long n);

/* ---- Certification of "no solution" (Risch`RischDECertified) -------------
 *
 * The solvers above return NULL both for a PROVEN "no solution" and for a path
 * that merely gave out (an unimplemented cancellation sub-case, a degree bound
 * that is only exact outside its resonance cases, a tower the builder could not
 * form, a non-weakly-normalized f in the tower).  While a certification scope is
 * open, every non-authoritative NULL path records itself with rde_cert_mark, so
 * the caller can tell the two apart: a NULL with no mark is a theorem (Bronstein
 * Ch.6), a NULL with a mark is "unknown".  Marking is conservative: a mark set
 * on a sub-path that did not decide the outcome only downgrades a certificate
 * to "unknown", never the reverse.  Outside a scope marks are ignored and the
 * extra checks (weak normalization in the tower) are skipped, so the integrator
 * pays nothing. */
typedef struct { int active; int uncertain; const char* why; } RdeCertState;
RdeCertState rde_cert_begin(void);            /* open a scope; returns the outer state */
void rde_cert_end(RdeCertState saved);        /* close it, restoring the outer state   */
bool rde_cert_active(void);
bool rde_cert_uncertain(void);
const char* rde_cert_reason(void);            /* first mark of the scope, or NULL       */
void rde_cert_mark(const char* why);          /* record a non-authoritative path        */

/* rde_solve_tower with extra tower kernels (a List of Log/Exp kernels, or NULL)
 * joined to those of f and g, so the solution field is the caller's tower even
 * when f and g mention only part of it. */
Expr* rde_solve_tower_ext(Expr* f, Expr* g, Expr* x, Expr* extra);
/* rde_tower_param over that tower (needs at least one kernel): 1 with *y (kernel
 * form) and *sol, 0 proved none, -1 undecided. */
int rde_solve_param_ext(Expr* f, Expr* g, Expr* x, Expr* extra, Expr* unknowns,
                        Expr** y, Expr** sol);

/* Is e a rational function of the symbols in the List vars only (numeric
 * constants allowed)?  The certification gate on the solvers' inputs. */
bool rde_rational_in(Expr* e, Expr* vars);
/* Declare the symbolic parameters (a List of symbols, borrowed; NULL: none)
 * that rde_rational_in admits as constants during one certified call. */
void rde_cert_set_params(Expr* params);

/* Small shared eval/predicate/poly helpers (rt_head_is, rt_eval1..3,
 * rt_is_poly, rt_degree, rt_coeff, rt_is_zero, ...) are declared in
 * risch_util.h; rt_tower_deriv in risch_tower.h — both included above. */

/* Field integrator entry (Bronstein mutual recursion): integrate F in K_L over the
 * tower T.  Returns the antiderivative in tower-variable form (owned), or NULL; a
 * non-constant-residue remainder is returned via rem_out when non-NULL.  The RDE's
 * antidifferentiation branch (D h = c) calls this to solve for h in the field. */
Expr* rt_field_integrate(Expr* F, RtTower* T, long L, Expr* x, Expr** rem_out);

#endif /* MATHILDA_INTEGRATE_RISCH_RDE_H */
