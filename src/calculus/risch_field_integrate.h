/* risch_field_integrate.h — the recursive transcendental-tower integrator.
 *
 * The Bronstein field integrator that runs over the differential tower built by
 * risch_tower.c: given F in the tower field K_L, split it into polynomial /
 * special / normal parts and integrate each (Hermite reduction, the
 * Rothstein–Trager / Lazard–Rioboo–Trager log part, the coupled bounded-ansatz
 * for exponential/hypertangent monomials, and the field Risch DE), recursing
 * through the mutually-recursive `rt_field_integrate` entry (declared in
 * integrate_risch_rde.h, since the RDE's antidifferentiation branch calls it).
 *
 * Also hosts the flat multi-kernel "Phase B" tower cases (rt_log_tower_case /
 * rt_exp_tower_case, a SolveAlways ansatz) and the top-level recursive assembly
 * (rt_recursive_tower_case), plus the shared elementary-integrability decision
 * state that the driver in integrate_risch_transcendental.c reads to answer
 * ElementaryIntegralQ.  Defined in risch_field_integrate.c.
 */

#ifndef MATHILDA_RISCH_FIELD_INTEGRATE_H
#define MATHILDA_RISCH_FIELD_INTEGRATE_H

#include <stdbool.h>
#include "expr.h"
#include "risch_tower.h"   /* RtTower (rt_tower_prims_certified) */

/* ---- Elementary-integrability decision state (shared with the driver) ------ */
/* The field integrator is a genuine decision procedure; in decision mode it
 * raises g_rt_decision to RT_DEC_NONELEMENTARY only at authoritative declines
 * (a non-constant residue, a Risch DE with no solution, the hypertangent Dc!=0
 * certificate).  The driver (rt_decide) sets g_rt_decide_mode, runs the same
 * path, and reads the verdict back. */
/* RT_DEC_TAINTED is a state of g_rt_decision only, never a verdict: the run
 * has computed with an element it could not prove to lie in the field (the
 * fold of an undecided new logarithm, rt_limited_field_integrate_std), so a
 * later "no" may rest on wrong data and is refused.  A verified antiderivative
 * still decides ELEMENTARY.  Set only from UNKNOWN: a certificate raised
 * before it stands. */
typedef enum { RT_DEC_UNKNOWN = 0, RT_DEC_ELEMENTARY, RT_DEC_NONELEMENTARY,
               RT_DEC_TAINTED } RtDecision;

extern int        g_rt_decide_mode;   /* int: restored by the TimeConstrained unwind registry */
extern RtDecision g_rt_decision;
/* Close a nested decision scope: restore the outer state, carrying a taint
 * out (the nested result is used by the outer computation). */
void rt_dec_scope_restore(RtDecision saved);

/* ---- Integration entry points --------------------------------------------- */
/* (rt_field_integrate itself is declared in integrate_risch_rde.h, where the
 * RDE ↔ integrator mutual recursion is documented.) */

/* Genuine one-extension-at-a-time recursive Risch over a depth->=2 tower. */
Expr* rt_recursive_tower_case(Expr* f, Expr* x);
/* The recursion on a single-kernel tower (min_n = 1): the driver's last
 * single-kernel case, after the flat ones decline. */
Expr* rt_recursive_tower_case_single(Expr* f, Expr* x);

/* Flat multi-kernel bounded-ansatz fallbacks (Phase B). */
Expr* rt_log_tower_case(Expr* f, Expr* x);
Expr* rt_exp_tower_case(Expr* f, Expr* x);

/* Risch-DE builtin glue: solve D y + f y = g by driving the field integrator. */
Expr* rde_solve_tower(Expr* f, Expr* g, Expr* x);

/* Campaign step 3c: is every Liouvillian primitive level theta_i of T (Erf,
 * Erfi, Erfc, Ei, li; D theta_i = eta_i in K_{i-1}) a monomial whose integral
 * is not elementary over K_{i-1}?  Decided bottom-up by the field integrator
 * in decide mode over the tower itself.  1: every level proved; 0: some eta_i
 * has an elementary integral over K_{i-1} (theta_i is dependent: Erfc beside
 * Erf); -1: undecided (or no RT_PRIM level is undecided-free).  Certificates
 * over a tower with RT_PRIM levels need 1. */
int rt_tower_prims_certified(RtTower* T, Expr* x);

/* Raised inside rt_region_log_integral (tc_register_unwind_counter). */
extern int g_rt_in_region_log;

#endif /* MATHILDA_RISCH_FIELD_INTEGRATE_H */
