/* Mathilda — NDSolve stiff and multistep solvers: the time loop, method
 * selection, method switching and the Automatic stiffness watchdog.
 *
 * Every method of this family (ImplicitRungeKutta in all its families and
 * orders, BDF/NDF, Adams, LSODA, VODE, the linearly implicit extrapolation
 * methods, StiffnessSwitching, BackwardEuler, ImplicitMidpoint,
 * ImplicitTrapezoid, and the scipy-named aliases) is an NdsEngine making one
 * accepted step at a time; this loop owns everything around the steps: the
 * two integration directions, MaxSteps, WhenEvent location (through the
 * engine's own dense output), the StepMonitor, the solution table, and the
 * switch between a non-stiff and a stiff engine.
 *
 * Stiffness detection.  A non-stiff (explicit) method on a stiff problem is
 * held at its stability boundary: h rho ~ 3.3 for DOPRI5, where rho is the
 * spectral radius of df/dy.  rho is estimated by a nonlinear power iteration
 * carried across steps, rho ~ |f(y + dv) - f(y)| / |dv| with v the previous
 * iterate (Hairer's DOPRI5 test, one extra RHS evaluation per check).  When
 * h rho exceeds the boundary on most recent checks the problem is stiff; a
 * dominant mode near the imaginary axis (a dispersive PDE) is held at the
 * much smaller imaginary-axis boundary, h rho ~ 1, and counts as stiff when it
 * is far faster than the solution moves.  The Automatic method is the shared
 * explicit driver with this watchdog attached: on a stiff problem it hands
 * the rest of the interval to a stiff method after a few dozen steps instead
 * of grinding through 10^6 of them -- BDF, or Radau (A-stable) when the
 * dominant spectrum is oscillatory.
 *
 * Problems with their own numerics (the method of lines, finite elements:
 * P->jac_csr_hook, P->mass_*) run here like any other: the Jacobian provider
 * (ndsolve_stiff_la.c) takes their sparse Jacobian and factors the iteration
 * matrix as a band or a sparse LU, in the mass-matrix form when they give one. */
#include "ndsolve_stiff.h"
#include "ndsolve_events.h"
#include "ndsolve_rk.h"   /* the explicit engine's Dormand-Prince method object */
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../eval.h"
#include "../symtab.h"
#include "../attr.h"
#include "../parse.h"
#include "../message.h"
#include "../numeric.h"
#include "../core.h"   /* tc_deadline_passed: cooperative TimeConstrained */
#include "../term/term_interrupt.h"
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

/* defined in ndsolve_irk.c */
void nds_irk_set_fixed_point(NdsEngine* E, bool fixed);

/* ------------------------------------------------------------------ *
 *  Steppers (registry entries; integrated by nd_stiff_integrate)      *
 * ------------------------------------------------------------------ */
#define NDS_FLAGS (ND_IMPLICIT | ND_MULTISTEP)

const NdStepper nd_stepper_irk = {
    "ImplicitRungeKutta", NDS_FLAGS, 10, 5, 0, NULL,
    "NDSolve`ImplicitRungeKutta[eqns, u, {x, xmin, xmax}]\n"
    "\tImplicit Runge-Kutta methods of any order: \"Coefficients\" ->\n"
    "\t\"ImplicitRungeKuttaGaussCoefficients\" (default), ...RadauIACoefficients,\n"
    "\t...RadauIIACoefficients, ...LobattoIIIACoefficients, ...LobattoIIIBCoefficients,\n"
    "\t...LobattoIIICCoefficients; \"DifferenceOrder\" -> p; \"ImplicitSolver\" ->\n"
    "\t\"Newton\" | \"FixedPoint\".  Simplified Newton on the eigen-decoupled stage\n"
    "\tsystem (one real or complex LU per eigenvalue of A^-1, reused across\n"
    "\tsteps), filtered embedded error estimate, predictive step control."
};
const NdStepper nd_stepper_radau = {
    "Radau", NDS_FLAGS, 5, 3, 0, NULL,
    "NDSolve`Radau[eqns, u, {x, xmin, xmax}]\n"
    "\tThe 3-stage RadauIIA method of order 5 (Hairer & Wanner's RADAU5, scipy's\n"
    "\tRadau): ImplicitRungeKutta with the RadauIIA coefficients and\n"
    "\t\"DifferenceOrder\" -> 5.  L-stable, stiffly accurate; the reference stiff\n"
    "\tworkhorse for tight tolerances."
};
const NdStepper nd_stepper_implicit_midpoint = {
    "ImplicitMidpoint", NDS_FLAGS, 2, 1, 0, NULL,
    "NDSolve`ImplicitMidpoint[eqns, u, {x, xmin, xmax}]\n"
    "\tThe implicit midpoint rule (1-stage Gauss method), order 2, A-stable and\n"
    "\tsymplectic; adaptive step via the filtered embedded estimate."
};
const NdStepper nd_stepper_lsoda = {
    "LSODA", NDS_FLAGS, 12, 12, 0, NULL,
    "NDSolve`LSODA[eqns, u, {x, xmin, xmax}]\n"
    "\tPetzold's LSODA: variable-order Nordsieck multistep integrator that\n"
    "\tswitches automatically between non-stiff Adams (orders 1-12, functional\n"
    "\titeration) and stiff BDF (orders 1-5, modified Newton with reused LU)."
};
const NdStepper nd_stepper_odeint = {
    "odeint", NDS_FLAGS, 12, 12, 0, NULL,
    "NDSolve`odeint[eqns, u, {x, xmin, xmax}]\n"
    "\tscipy's odeint: the LSODA integrator (see NDSolve`LSODA)."
};
const NdStepper nd_stepper_vode = {
    "VODE", NDS_FLAGS, 5, 5, 0, NULL,
    "NDSolve`VODE[eqns, u, {x, xmin, xmax}]\n"
    "\tThe VODE integrator (scipy ode \"vode\"): variable-coefficient Nordsieck\n"
    "\tAdams (\"Method\" -> \"Adams\", orders 1-12) or BDF (\"Method\" -> \"BDF\",\n"
    "\tthe default, orders 1-5) with Jacobian and LU reuse."
};
const NdStepper nd_stepper_zvode = {
    "ZVODE", NDS_FLAGS, 5, 5, 0, NULL,
    "NDSolve`ZVODE[eqns, u, {x, xmin, xmax}]\n"
    "\tVODE for complex-valued systems (scipy ode \"zvode\"): a complex system is\n"
    "\tintegrated in its real form, with the same Adams/BDF choice as VODE."
};
const NdStepper nd_stepper_ndf = {
    "NDF", NDS_FLAGS, 5, 5, 0, NULL,
    "NDSolve`NDF[eqns, u, {x, xmin, xmax}]\n"
    "\tNumerical differentiation formulas (Klopfenstein-Shampine), the\n"
    "\tquasi-constant-step variant of BDF used by scipy's BDF and MATLAB's ode15s:\n"
    "\tMethod -> {\"BDF\", \"NDF\" -> True}."
};
const NdStepper nd_stepper_stiffswitch = {
    "StiffnessSwitching", NDS_FLAGS, 5, 5, 0, NULL,
    "NDSolve`StiffnessSwitching[eqns, u, {x, xmin, xmax}]\n"
    "\tStarts with a non-stiff explicit Runge-Kutta method and switches to a\n"
    "\tstiff method when the step size is limited by stability (and back when\n"
    "\tthe problem becomes non-stiff).  Method -> {nonstiff, stiff}; the stiff\n"
    "\tmethod is \"Radau\", \"BDF\", \"ImplicitRungeKutta\" or a linearly implicit one."
};
const NdStepper nd_stepper_lie = {
    "LinearlyImplicitEuler", NDS_FLAGS, 1, 1, 0, NULL,
    "NDSolve`LinearlyImplicitEuler[eqns, u, {x, xmin, xmax}]\n"
    "\tLinearly implicit (Rosenbrock-type) Euler method: one LU of I - h J per\n"
    "\tstep, no Newton iteration.  Alone it is order 1 with step-doubling\n"
    "\terror control; Method -> {\"Extrapolation\", Method ->\n"
    "\t\"LinearlyImplicitEuler\"} extrapolates it (SEULEX)."
};
const NdStepper nd_stepper_lim = {
    "LinearlyImplicitMidpoint", NDS_FLAGS, 2, 2, 0, NULL,
    "NDSolve`LinearlyImplicitMidpoint[eqns, u, {x, xmin, xmax}]\n"
    "\tBader-Deuflhard linearly implicit midpoint rule (order 2, h^2-expansion);\n"
    "\textrapolated under Method -> {\"Extrapolation\", Method -> ...}."
};
const NdStepper nd_stepper_limm = {
    "LinearlyImplicitModifiedMidpoint", NDS_FLAGS, 2, 2, 0, NULL,
    "NDSolve`LinearlyImplicitModifiedMidpoint[eqns, u, {x, xmin, xmax}]\n"
    "\tLinearly implicit midpoint rule with Bader-Deuflhard smoothing (SODEX);\n"
    "\textrapolated under Method -> {\"Extrapolation\", Method -> ...}."
};

/* ------------------------------------------------------------------ *
 *  Method choice                                                      *
 * ------------------------------------------------------------------ */
typedef enum {
    M_IRK, M_BDF, M_NDF, M_ADAMS, M_LSODA, M_VODE, M_LIE, M_LIM, M_LIMM,
    M_SWITCH, M_NONE
} MKind;

static const char* sname(const NdStepper* S) { return S ? S->name : ""; }

/* The Method sub-option of an "Extrapolation" spec, when it names a linearly
 * implicit base method: 0 Euler, 1 midpoint, 2 modified midpoint, else -1. */
static int extrap_linimp_base(const NdOpts* o) {
    NdsCtx tmp; memset(&tmp, 0, sizeof(tmp));
    tmp.subopts = o ? o->method_subopts : NULL;
    const char* m = nds_subopt_str(&tmp, "Method");
    if (!m) return -1;
    if (strcmp(m, "LinearlyImplicitEuler") == 0) return 0;
    if (strcmp(m, "LinearlyImplicitMidpoint") == 0) return 1;
    if (strcmp(m, "LinearlyImplicitModifiedMidpoint") == 0) return 2;
    return -1;
}

static MKind kind_of(const NdStepper* S, const NdOpts* o) {
    const char* n = sname(S);
    if (S == &nd_stepper_irk || S == &nd_stepper_radau || S == &nd_stepper_implicit_midpoint
        || S == &nd_stepper_backward_euler || S == &nd_stepper_implicit_trapezoid) return M_IRK;
    if (S == &nd_stepper_bdf) return M_BDF;
    if (S == &nd_stepper_ndf) return M_NDF;
    if (S == &nd_stepper_adams) return M_ADAMS;
    if (S == &nd_stepper_lsoda || S == &nd_stepper_odeint) return M_LSODA;
    if (S == &nd_stepper_vode || S == &nd_stepper_zvode) return M_VODE;
    if (S == &nd_stepper_lie) return M_LIE;
    if (S == &nd_stepper_lim) return M_LIM;
    if (S == &nd_stepper_limm) return M_LIMM;
    if (S == &nd_stepper_stiffswitch) return M_SWITCH;
    if (strcmp(n, "Extrapolation") == 0 || (o && o->method && strcmp(o->method, "Extrapolation") == 0)) {
        int b = extrap_linimp_base(o);
        if (b == 0) return M_LIE;
        if (b == 1) return M_LIM;
        if (b == 2) return M_LIMM;
    }
    return M_NONE;
}

bool nd_stiff_handles(const NdStepper* S, const NdOpts* o) {
    return kind_of(S, o) != M_NONE;
}

static bool needs_jacobian(MKind k) { return k != M_ADAMS; }


/* Build the engine for a non-switching kind. */
static NdsEngine* make_engine(NdsCtx* C, MKind k, const NdStepper* S, bool extrapolate) {
    switch (k) {
        case M_IRK: {
            int fam, s;
            if (S == &nd_stepper_backward_euler) { fam = NDS_IRK_RADAU_IIA; s = 1; }
            else if (S == &nd_stepper_implicit_midpoint) { fam = NDS_IRK_GAUSS; s = 1; }
            else if (S == &nd_stepper_implicit_trapezoid) { fam = NDS_IRK_LOBATTO_IIIA; s = 2; }
            else {
                bool radau = (S == &nd_stepper_radau);
                const char* cf = nds_subopt_str(C, "Coefficients");
                fam = radau ? NDS_IRK_RADAU_IIA : NDS_IRK_GAUSS;
                if (cf) {
                    int f = nds_irk_family_lookup(cf);
                    if (f < 0) {
                        mth_message("NDSolve", "irkcoef",
                                    "Coefficients -> %s is not one of the implicit Runge-Kutta coefficient families; "
                                    "using %s.", cf, nds_irk_family_name(fam));
                    } else fam = f;
                }
                int dflt_order = radau ? 5 : 10;
                if (!radau && fam == NDS_IRK_RADAU_IIA) dflt_order = 5;
                int order = nds_subopt_int(C, "DifferenceOrder", dflt_order);
                if (order < 1) order = dflt_order;
                s = nds_irk_stages_for_order(fam, order);
                if (s > NDS_IRK_MAXSTAGES) s = NDS_IRK_MAXSTAGES;
            }
            NdsEngine* E = nds_irk_create(C, fam, s);
            if (E) {
                Expr* is = nds_subopt(C, "ImplicitSolver");
                const char* isn = nds_subopt_str(C, "ImplicitSolver");
                if (isn && strcmp(isn, "FixedPoint") == 0) nds_irk_set_fixed_point(E, true);
                (void)is;
            }
            return E;
        }
        case M_BDF:
        case M_NDF: {
            Expr* nv = nds_subopt(C, "NDF");
            bool ndf = (k == M_NDF);
            if (nv && nv->type == EXPR_SYMBOL) ndf = (nv->data.symbol.name == SYM_True);
            int mo = nds_subopt_int(C, "MaxDifferenceOrder", 5);
            if (mo < 1) mo = 1;
            if (mo > 5) mo = 5;
            return nds_bdf_create(C, ndf, mo);
        }
        case M_ADAMS: {
            int mo = nds_subopt_int(C, "MaxDifferenceOrder", 12);
            if (mo < 1) mo = 1;
            if (mo > 12) mo = 12;
            return nds_cvode_create(C, false, mo);
        }
        case M_LSODA: {
            int ma = nds_subopt_int(C, "MaxDifferenceOrder", 12);
            int mb = nds_subopt_int(C, "MaxStiffDifferenceOrder", 5);
            if (ma < 1) ma = 1;
            if (ma > 12) ma = 12;
            if (mb < 1) mb = 1;
            if (mb > 5) mb = 5;
            return nds_nordsieck_create(C, 2, ma, mb);
        }
        case M_VODE: {
            const char* m = nds_subopt_str(C, "Method");
            bool adams = m && (strcmp(m, "Adams") == 0 || strcmp(m, "adams") == 0);
            int mo = nds_subopt_int(C, "MaxDifferenceOrder", adams ? 12 : 5);
            if (mo < 1) mo = 1;
            if (mo > (adams ? 12 : 5)) mo = adams ? 12 : 5;
            return nds_cvode_create(C, !adams, mo);
        }
        case M_LIE: return nds_linimp_create(C, 0, extrapolate);
        case M_LIM: return nds_linimp_create(C, 1, extrapolate);
        case M_LIMM: return nds_linimp_create(C, 2, extrapolate);
        default: return NULL;
    }
}

/* The stiff engine of StiffnessSwitching / Automatic: Method -> {ns, stiff}. */
static NdsEngine* make_stiff_engine(NdsCtx* C, const char* want) {
    if (want && strcmp(want, "Automatic") != 0) {
        const NdStepper* S = nd_lookup_stepper(want);
        MKind k = S ? kind_of(S, NULL) : M_NONE;
        if (strcmp(want, "Extrapolation") == 0) k = M_LIE;
        if (k != M_NONE && k != M_SWITCH && k != M_ADAMS) {
            Expr* save = C->subopts; C->subopts = NULL;
            NdsEngine* E = make_engine(C, k, S, k == M_LIE || k == M_LIM || k == M_LIMM);
            C->subopts = save;
            if (E) return E;
        }
    }
    Expr* save = C->subopts; C->subopts = NULL;
    NdsEngine* E = nds_bdf_create(C, false, 5);
    C->subopts = save;
    return E;
}

/* The problem last integrated (in part) by a stiff method. */
static const NdProblem* nds_stiff_problem = NULL;

bool nd_stiff_wants_cubic(const NdProblem* P) {
    return P && P == nds_stiff_problem;
}

/* ------------------------------------------------------------------ *
 *  The time loop                                                      *
 * ------------------------------------------------------------------ */
typedef struct { NdsEngine* E; NdsCtx* C; } DenseCtx;

static bool dense_adv(void* ctx, double s, double* Ys) {
    DenseCtx* dc = (DenseCtx*)ctx;
    if (s == dc->C->t) { memcpy(Ys, dc->C->y, sizeof(double) * dc->C->d); return true; }
    dc->E->dense(dc->E, dc->C, s, Ys);
    return true;
}

static void run_monitor(NdsCtx* C) {
    if (!C->o->step_monitor) return;
    nd_bind_point(C->P, C->t, C->y);
    Expr* m = eval_and_free(expr_copy(C->o->step_monitor));
    expr_free(m);
}

/* Integrate from the context's current (t, y, f) to C->t_end with engine
 * *Ep (a second engine *E2p, when non-NULL, is the other side of a stiffness
 * switch; engines are swapped in place).  Events must already be armed. */
static NdStatus run_loop(NdsCtx* C, NdsEngine** Ep, NdsEngine** E2p, NdSolution* sol,
                         int64_t* budget, double h0) {
    NdProblem* P = C->P;
    size_t d = C->d;
    NdsEngine* E = *Ep;
    E->restart(E, C, h0);
    double* Ye = P->events ? malloc(sizeof(double) * d) : NULL;
    double* Yr = P->events ? malloc(sizeof(double) * d) : NULL;
    NdStatus st = ND_OK;
    int cooldown = 0;
    while ((C->t_end - C->t) * C->dir > 0.0) {
        if (--(*budget) < 0) { st = ND_ERR_MAXSTEPS; break; }
        /* cooperative TimeConstrained: the compiled RHS never enters the
         * evaluator, so poll here and leave cleanly (the evaluator raises the
         * abort at its next poll) */
        if ((*budget & 63) == 0) {
            if (tc_deadline_passed()) { tc_note_deadline(); break; }
            if (mth_interrupt_pending()) break;          /* Ctrl-C: Abort[] follows */
        }
        C->fnode_valid = false;
        st = E->step(E, C);
        if (st != ND_OK) break;
        nds_stats.steps++;
        int ev = -1;
        if (P->events) {
            DenseCtx dc = { E, C };
            double te;
            ev = nd_events_locate(P, C->t_old, C->y_old, C->t, C->y, dense_adv, &dc, &te, Ye);
            if (ev >= 0) {
                C->t = te;
                memcpy(C->y, Ye, sizeof(double) * d);
                if (!nds_f(C, C->t, C->y, C->f)) { st = ND_ERR_SAMPLE; break; }
                C->fnode_valid = false;
            }
        }
        nd_solution_push(sol, C->t, C->y, C->fnode_valid ? C->fnode : C->f);
        run_monitor(C);
        if (ev >= 0) {
            unsigned fl = nd_events_fire(P, ev, C->t, C->y, Yr);
            if (fl & ND_EVF_STOP) break;
            if (fl & ND_EVF_RESET) {
                memcpy(C->y, Yr, sizeof(double) * d);
                if (!nds_f(C, C->t, C->y, C->f)) { st = ND_ERR_SAMPLE; break; }
                nd_solution_push_jump(sol, C->t, C->y, C->f, C->dir);
            }
            /* the step was truncated: restart the method's history */
            E->restart(E, C, 0.0);
            continue;
        }
        if (E2p && *E2p && E->stiffness && cooldown-- <= 0) {
            int sw = E->stiffness(E, C);
            if (sw != 0) {
                double h = E->hnext(E);
                /* [hooks] an oscillatory stiff spectrum and an automatic stiff
                 * method: Radau (A-stable) in place of BDF */
                if (sw == 2 && C->auto_stiff) {
                    NdsEngine* R = nds_irk_create(C, NDS_IRK_RADAU_IIA, 3);
                    if (R) { (*E2p)->destroy(*E2p); *E2p = R; }
                    C->auto_stiff = false;
                }
                NdsEngine* other = *E2p;
                *E2p = E; *Ep = other; E = other;
                nds_stats.switches++;
                if (sw > 0) nds_stats.stiff_detected = true;
                E->restart(E, C, h);
                cooldown = 20;
            }
        }
    }
    free(Ye); free(Yr);
    return st;
}

static void ctx_init(NdsCtx* C, NdProblem* P, const NdOpts* o, NdsJac* jac) {
    memset(C, 0, sizeof(*C));
    C->P = P; C->o = o; C->d = P->d;
    C->tol.rtol = P->tol.rtol; C->tol.atol = P->tol.atol;
    C->span = fabs(P->tmax - P->tmin);
    double hmax = HUGE_VAL;
    if (o->max_step_size > 0.0) hmax = o->max_step_size;
    if (o->max_step_fraction > 0.0 && o->max_step_fraction * C->span < hmax) hmax = o->max_step_fraction * C->span;
    C->hmax = hmax;
    C->hstart = o->starting_step > 0.0 ? o->starting_step : 0.0;
    C->y = malloc(sizeof(double) * C->d); C->f = malloc(sizeof(double) * C->d);
    C->y_old = malloc(sizeof(double) * C->d); C->f_old = malloc(sizeof(double) * C->d);
    C->fnode = malloc(sizeof(double) * C->d); C->fnode_valid = false;
    C->jac = jac;
    C->subopts = o->method_subopts;
}

static void ctx_free(NdsCtx* C) {
    free(C->y); free(C->f); free(C->y_old); free(C->f_old); free(C->fnode);
}

static const char* switch_stiff_name(NdsCtx* C) {
    /* Method -> {nonstiff, stiff} */
    Expr* v = nds_subopt(C, "Method");
    if (v && v->type == EXPR_FUNCTION && v->data.function.arg_count == 2
        && v->data.function.head->type == EXPR_SYMBOL && v->data.function.head->data.symbol.name == SYM_List) {
        Expr* s = v->data.function.args[1];
        if (s->type == EXPR_STRING) return s->data.string;
        if (s->type == EXPR_SYMBOL) return s->data.symbol.name;
        if (s->type == EXPR_FUNCTION && s->data.function.arg_count >= 1 && s->data.function.args[0]->type == EXPR_STRING)
            return s->data.function.args[0]->data.string;
    }
    return NULL;
}

NdStatus nd_stiff_integrate(NdProblem* P, const NdStepper* S, const NdOpts* o, NdSolution* sol) {
    size_t d = P->d;
    NdTol tol = nd_resolve_tol(o);
    P->tol.rtol = tol.rtol; P->tol.atol = tol.atol;
    nds_stats_reset();
    MKind k = kind_of(S, o);
    nds_stiff_problem = (k == M_ADAMS) ? NULL : P;
    bool extrapolate = (strcmp(sname(S), "Extrapolation") == 0)
                    || (o->method && strcmp(o->method, "Extrapolation") == 0);
    snprintf(nds_stats.method, sizeof(nds_stats.method), "%s%s", extrapolate ? "Extrapolation/" : "",
             (k == M_LIE ? "LinearlyImplicitEuler" : k == M_LIM ? "LinearlyImplicitMidpoint"
              : k == M_LIMM ? "LinearlyImplicitModifiedMidpoint" : sname(S)));
    NdsJac jac;
    memset(&jac, 0, sizeof(jac));
    bool need_jac = needs_jacobian(k);
    if (need_jac) nds_jac_init(&jac, P);
    NdsCtx C;
    ctx_init(&C, P, o, need_jac ? &jac : NULL);
    double* f0 = malloc(sizeof(double) * d);
    NdStatus st = ND_OK;
    if (!nds_f(&C, P->t0, P->Y0, f0)) { st = ND_ERR_SAMPLE; goto out; }
    nd_solution_push(sol, P->t0, P->Y0, f0);
    int64_t budget = (o->max_steps > 0) ? o->max_steps : ND_AUTO_MAX_STEPS;
    for (int dirn = 0; dirn < 2 && st == ND_OK; dirn++) {
        double target = dirn == 0 ? P->tmax : P->tmin;
        if (dirn == 0 && !(P->tmax > P->t0)) continue;
        if (dirn == 1 && !(P->tmin < P->t0)) continue;
        if (fabs(target - P->t0) <= 16.0 * DBL_EPSILON * (C.span + 1.0)) continue;
        C.dir = target > P->t0 ? 1.0 : -1.0;
        C.t_end = target;
        C.t = P->t0;
        memcpy(C.y, P->Y0, sizeof(double) * d);
        memcpy(C.f, f0, sizeof(double) * d);
        C.t_old = C.t;
        memcpy(C.y_old, C.y, sizeof(double) * d);
        memcpy(C.f_old, C.f, sizeof(double) * d);
        if (P->events) nd_events_begin(P, C.t, C.y);
        NdsEngine* E = NULL; NdsEngine* E2 = NULL;
        if (k == M_SWITCH) {
            E = nds_explicit_create(&C);
            if (!need_jac) { nds_jac_init(&jac, P); C.jac = &jac; need_jac = true; }
            const char* sn = switch_stiff_name(&C);
            C.auto_stiff = !sn || strcmp(sn, "Automatic") == 0;
            E2 = make_stiff_engine(&C, sn);
        } else {
            E = make_engine(&C, k, S, extrapolate);
        }
        if (!E || (k == M_SWITCH && !E2)) {
            if (E) E->destroy(E);
            if (E2) E2->destroy(E2);
            mth_message("NDSolve", "mtdnf", "The method %s could not be set up for this problem.", sname(S));
            st = ND_ERR_NONCONV;
            break;
        }
        NdStatus s2 = run_loop(&C, &E, k == M_SWITCH ? &E2 : NULL, sol, &budget, 0.0);
        E->destroy(E);
        if (E2) E2->destroy(E2);
        if (st == ND_OK) st = s2;
    }
out:
    free(f0);
    ctx_free(&C);
    if (need_jac) nds_jac_free(&jac);
    return st;
}

/* ------------------------------------------------------------------ *
 *  Automatic: stiffness watchdog on the shared one-step driver        *
 * ------------------------------------------------------------------ */
/* The dominant eigenvalue of df/dy, tracked across steps by a nonlinear
 * power iteration (one RHS evaluation a check):  w = J v ~ (f(y + del v) -
 * f(y)) / del.  Two consecutive checks give v0, J v0 and J (J v0 / |J v0|),
 * so J^2 v0, and the least-squares fit  J^2 v0 = alpha J v0 + beta v0  is
 * the characteristic polynomial of the dominant mode(s): a complex pair has
 * |lambda| = sqrt(-beta), Re lambda = alpha / 2; a real pair the roots.  Unlike
 * the Rayleigh quotient v.J v this holds for a non-normal J (u'' = -w^2 u in
 * first-order form, whose J = [[0, 1], [-w^2, 0]] has v.J v up to w^2 / 2 for
 * eigenvalues +-i w), and |J v| of a rotating iterate (between 1 and w^2
 * there) is not |lambda| either. */
typedef struct {
    size_t d;
    double *v, *yp, *fp;   /* iterate, scratch, J v                         */
    double *vin, *v0, *w0; /* this check's unit iterate; the last check's and its image */
    bool have0;
} NdsSpec;

static bool spec_init(NdsSpec* S, size_t d) {
    memset(S, 0, sizeof(*S));
    S->d = d;
    S->v = calloc(d ? d : 1, sizeof(double));
    S->yp = malloc(sizeof(double) * (d ? d : 1)); S->fp = malloc(sizeof(double) * (d ? d : 1));
    S->vin = malloc(sizeof(double) * (d ? d : 1));
    S->v0 = malloc(sizeof(double) * (d ? d : 1)); S->w0 = malloc(sizeof(double) * (d ? d : 1));
    return S->v && S->yp && S->fp && S->vin && S->v0 && S->w0;
}
static void spec_free(NdsSpec* S) {
    free(S->v); free(S->yp); free(S->fp); free(S->vin); free(S->v0); free(S->w0);
    memset(S, 0, sizeof(*S));
}
static void spec_reset(NdsSpec* S) {
    if (S->v) memset(S->v, 0, sizeof(double) * S->d);
    S->have0 = false;
}

static struct {
    bool armed, fired;
    NdProblem* P;
    const NdOpts* o;
    size_t d;
    long nstep;
    NdsSpec sp;         /* the dominant-eigenvalue tracker               */
    double rho;
    int hist;           /* bit history of recent checks (1 = stiff)      */
    int osc;            /* bit history: the stiff check was oscillatory   */
    int nchk;
    double t, h;
    double* y;
    double* f;
} W;

/* DOPRI5's stability boundary on the negative real axis is 3.3; a step held
 * there by stability, not accuracy, sits at h rho in [2.5, 4]. */
#define NDS_STAB_BOUNDARY 3.0

void nd_stiff_watch_begin(NdProblem* P, const NdStepper* S, const NdOpts* o) {
    nd_stiff_watch_end();
    nds_stiff_problem = NULL;      /* a one-step (explicit) integration starts */
    if (o->method && strcmp(o->method, "Automatic") != 0) return;
    if (S != nd_default_stepper()) return;
    if (P->d == 0 || P->eval_monitor) return;
    memset(&W, 0, sizeof(W));
    W.armed = true; W.P = P; W.o = o; W.d = P->d;
    nds_stats_reset();
    snprintf(nds_stats.method, sizeof(nds_stats.method), "Automatic");
    bool ok = spec_init(&W.sp, P->d);
    W.y = malloc(sizeof(double) * P->d);
    W.f = malloc(sizeof(double) * P->d);
    if (!ok || !W.y || !W.f) nd_stiff_watch_end();
}

void nd_stiff_watch_end(void) {
    spec_free(&W.sp); free(W.y); free(W.f);
    memset(&W, 0, sizeof(W));
}

/* One power-iteration step of the RHS around (t, y): returns rho, the norm
 * of J v for the unit iterate v, and in *rq the Rayleigh quotient v.J v.  A
 * stiff decaying mode makes v.J v ~ -rho; an oscillatory pair (a
 * non-converging, rotating iterate) makes it ~ Re(lambda), near 0. */
static double power_step(NdProblem* P, size_t d, double t, const double* y, const double* f,
                         double* v, double* yp, double* fp, double* rq) {
    double vn = 0.0, yn = 0.0;
    *rq = 0.0;
    for (size_t i = 0; i < d; i++) { vn += v[i] * v[i]; yn += y[i] * y[i]; }
    vn = sqrt(vn); yn = sqrt(yn);
    if (!(vn > 0.0)) {
        /* seed with f, else a fixed alternating vector */
        double fn = 0.0;
        for (size_t i = 0; i < d; i++) fn += f[i] * f[i];
        fn = sqrt(fn);
        for (size_t i = 0; i < d; i++) v[i] = fn > 0.0 ? f[i] / fn : ((i & 1) ? -1.0 : 1.0) / sqrt((double)d);
        vn = 1.0;
    }
    for (size_t i = 0; i < d; i++) v[i] /= vn;
    double del = sqrt(DBL_EPSILON) * (1.0 + yn);
    for (size_t i = 0; i < d; i++) yp[i] = y[i] + del * v[i];
    if (!nd_rhs_real(P, t, yp, fp)) return 0.0;
    double wn = 0.0, q = 0.0;
    for (size_t i = 0; i < d; i++) { double w = (fp[i] - f[i]) / del; fp[i] = w; wn += w * w; q += w * v[i]; }
    wn = sqrt(wn);
    *rq = q;
    if (wn > 0.0) for (size_t i = 0; i < d; i++) v[i] = fp[i] / wn;
    return wn;
}

/* One check of the tracker at (t, y), f = f(t, y): the modulus of the
 * dominant eigenvalue, and its real part in *re. */
static double spec_step(NdsSpec* S, NdProblem* P, double t, const double* y, const double* f, double* re) {
    size_t d = S->d;
    double vn = 0.0;
    for (size_t i = 0; i < d; i++) vn += S->v[i] * S->v[i];
    vn = sqrt(vn);
    if (!(vn > 0.0)) {
        /* seed with f, else a fixed alternating vector (as power_step) */
        double fn = 0.0;
        for (size_t i = 0; i < d; i++) fn += f[i] * f[i];
        fn = sqrt(fn);
        for (size_t i = 0; i < d; i++) S->v[i] = fn > 0.0 ? f[i] / fn : ((i & 1) ? -1.0 : 1.0) / sqrt((double)d);
        vn = 1.0;
        S->have0 = false;
    }
    for (size_t i = 0; i < d; i++) S->vin[i] = S->v[i] / vn;
    double rq;
    double wn = power_step(P, d, t, y, f, S->v, S->yp, S->fp, &rq);   /* fp = J vin */
    *re = rq;
    double rho = wn;
    if (wn > 0.0 && S->have0) {
        /* vin = w0 / |w0|, so J^2 v0 = |w0| J vin = |w0| fp */
        double n0 = 0.0;
        for (size_t i = 0; i < d; i++) n0 += S->w0[i] * S->w0[i];
        n0 = sqrt(n0);
        double aa = 0.0, ab = 0.0, bb = 0.0, ca = 0.0, cb = 0.0;
        for (size_t i = 0; i < d; i++) {
            double c = n0 * S->fp[i];
            aa += S->w0[i] * S->w0[i]; ab += S->w0[i] * S->v0[i]; bb += S->v0[i] * S->v0[i];
            ca += c * S->w0[i]; cb += c * S->v0[i];
        }
        double det = aa * bb - ab * ab;
        if (det > 1e-6 * aa * bb) {
            double al = (ca * bb - cb * ab) / det, be = (aa * cb - ab * ca) / det;
            double disc = al * al + 4.0 * be, rr, ri;
            if (disc < 0.0) { rr = 0.5 * al; ri = 0.5 * sqrt(-disc); }
            else {
                double r1 = 0.5 * (al + sqrt(disc)), r2 = 0.5 * (al - sqrt(disc));
                rr = fabs(r1) >= fabs(r2) ? r1 : r2; ri = 0.0;
            }
            double m = sqrt(rr * rr + ri * ri);
            if (m > 0.0 && isfinite(m)) { rho = m; *re = rr; }
        }
        /* else v0 and J v0 are parallel: a converged real mode, rho = |J v| */
    }
    if (wn > 0.0) {
        memcpy(S->v0, S->vin, sizeof(double) * d);
        memcpy(S->w0, S->fp, sizeof(double) * d);
        S->have0 = true;
    } else S->have0 = false;
    return rho;
}

/* The step h of an explicit Runge-Kutta method is held by stability: either
 * at the stability boundary (h rho beyond ~3, any eigenvalue direction), or
 * well past the decay time of a dominant real negative mode (h rho > 1.5 with
 * Re lambda < -rho/2) -- a mode that has long died out and still limits the
 * step.  rho and Re lambda are the tracker's (spec_step).
 *
 * [hooks] Or at the boundary on the imaginary axis: a dispersive
 * semi-discretisation (KdV's u_xxx, a wave equation) has its dominant
 * eigenvalues near the imaginary axis (|Re lambda| << rho), where the explicit
 * pairs are stable only to h rho ~ 1 (Dormand-Prince 5(4): |R(i y)| > 1 past
 * y ~ 0.95), so the step sits there, far below the 3 of the real axis.  That
 * an oscillatory mode limits the step is stiffness only when the mode is
 * much faster than the solution itself moves: rho > 50 |f| / |y| (a
 * harmonic oscillator, rho ~ |f| / |y|, is never flagged).  *osc reports
 * that the oscillatory test fired: the stiff method then has to be A-stable
 * (Radau), not BDF, whose high orders are unstable near the imaginary axis. */
#define NDS_STAB_IMAG 0.25
#define NDS_STIFF_RATIO 50.0

static bool stability_limited(double h, double rho, double re, double rate, bool* osc) {
    double hr = fabs(h) * rho;
    *osc = false;
    if (hr > NDS_STAB_BOUNDARY) { *osc = fabs(re) < 0.5 * rho; return true; }
    if (hr > 1.5 && re < -0.5 * rho) return true;
    if (hr > NDS_STAB_IMAG && fabs(re) < 0.5 * rho && rho > NDS_STIFF_RATIO * rate) { *osc = true; return true; }
    return false;
}

/* Is the dominant spectrum at (t, y) oscillatory?  Six further checks of the
 * tracker at the switching point, averaged: |Re lambda| < |lambda| / 2.
 * Decides the stiff method at a switch. */
static bool dominant_oscillatory(NdsSpec* S, NdProblem* P, double t, const double* y, const double* f) {
    double sre = 0.0, srho = 0.0;
    for (int k = 0; k < 6; k++) {
        double re;
        double rho = spec_step(S, P, t, y, f, &re);
        nds_stats.nfev++;
        if (!(rho > 0.0)) return false;
        if (k >= 1) { sre += fabs(re); srho += rho; }
    }
    return sre < 0.5 * srho;
}

/* The solution's own rate of change |f| / |y| (the time scale an accurate
 * explicit step resolves); HUGE_VAL at y = 0. */
static double solution_rate(size_t d, const double* y, const double* f) {
    double yn = 0.0, fn = 0.0;
    for (size_t i = 0; i < d; i++) { yn += y[i] * y[i]; fn += f[i] * f[i]; }
    return yn > 0.0 ? sqrt(fn / yn) : HUGE_VAL;
}

bool nd_stiff_watch_step(NdProblem* P, double t, const double* Y, const double* f, double h) {
    if (!W.armed || W.P != P || W.fired) return false;
    W.nstep++;
    nds_stats.steps++;
    /* check every step at first, then every 4th */
    if (W.nstep > 40 && (W.nstep & 3) != 0) return false;
    double re;
    double rho = spec_step(&W.sp, P, t, Y, f, &re);
    nds_stats.nfev++;
    W.rho = rho;
    W.nchk++;
    bool osc;
    bool stiff = stability_limited(h, rho, re, solution_rate(W.d, Y, f), &osc);
    W.hist = ((W.hist << 1) | (stiff ? 1 : 0)) & 0xFF;
    W.osc = ((W.osc << 1) | (stiff && osc ? 1 : 0)) & 0xFF;
    if (W.nchk < 8) return false;
    /* switch only when the step has been stability-limited on every one of
     * the last 8 checks (32 steps once past the first 40), and the rest of
     * the interval is worth a stiff method: >= 200 explicit steps of this size */
    double rem = h > 0.0 ? P->tmax - t : t - P->tmin;
    if ((W.hist & 0xFF) == 0xFF && rem > 200.0 * fabs(h)) {
        W.fired = true;
        W.t = t; W.h = fabs(h);
        memcpy(W.y, Y, sizeof(double) * W.d);
        memcpy(W.f, f, sizeof(double) * W.d);
        return true;
    }
    return false;
}

NdStatus nd_stiff_watch_resume(NdProblem* P, const NdOpts* o, NdSolution* sol,
                               double target, NdStatus st) {
    if (!W.armed || W.P != P || !W.fired) return st;
    W.fired = false;
    if (st != ND_OK) return st;
    nds_stats.stiff_detected = true;
    nds_stiff_problem = P;
    /* an oscillatory dominant spectrum: Radau, which is A-stable; else BDF */
    bool radau = W.osc != 0 && dominant_oscillatory(&W.sp, P, W.t, W.y, W.f);
    snprintf(nds_stats.method, sizeof(nds_stats.method), radau ? "Automatic/Radau" : "Automatic/BDF");
    NdsJac jac;
    nds_jac_init(&jac, P);
    NdsCtx C;
    ctx_init(&C, P, o, &jac);
    C.subopts = NULL;
    size_t d = P->d;
    C.dir = target > W.t ? 1.0 : -1.0;
    C.t_end = target;
    C.t = W.t; C.t_old = W.t;
    memcpy(C.y, W.y, sizeof(double) * d); memcpy(C.y_old, W.y, sizeof(double) * d);
    memcpy(C.f, W.f, sizeof(double) * d); memcpy(C.f_old, W.f, sizeof(double) * d);
    NdsEngine* E = radau ? nds_irk_create(&C, NDS_IRK_RADAU_IIA, 3) : nds_bdf_create(&C, false, 5);
    NdStatus s2 = ND_ERR_NONCONV;
    if (E) {
        int64_t budget = (o->max_steps > 0) ? o->max_steps : ND_AUTO_MAX_STEPS;
        /* events stay armed from the explicit phase */
        s2 = run_loop(&C, &E, NULL, sol, &budget, W.h);
        E->destroy(E);
    }
    ctx_free(&C);
    nds_jac_free(&jac);
    /* re-arm for the other direction */
    W.nstep = 0; W.nchk = 0; W.hist = 0; W.osc = 0;
    spec_reset(&W.sp);
    return s2;
}

/* ------------------------------------------------------------------ *
 *  Explicit engine (non-stiff side of StiffnessSwitching)             *
 * ------------------------------------------------------------------ */
/* The step is the Dormand-Prince 5(4) method object of the explicit family
 * (ndsolve_rk.c, the default method's own pair and controller), driven here
 * one step at a time so the loop can switch engines between steps. */
typedef struct {
    NdsEngine base;
    NdOsm* M;
    size_t d;
    double h;
    double *yn, *fp;
    NdsSpec sp;
    int hist, osc, nchk;
    long nstep;
    double last_h;
} ExpEngine;

static void exp_restart(NdsEngine* E_, NdsCtx* C, double h) {
    ExpEngine* E = (ExpEngine*)E_;
    E->h = h > 0.0 ? h : nds_initial_step(C, E->M->order);
    E->hist = 0; E->osc = 0; E->nchk = 0; E->nstep = 0;
    spec_reset(&E->sp);
}

static NdStatus exp_step(NdsEngine* E_, NdsCtx* C) {
    ExpEngine* E = (ExpEngine*)E_;
    NdOsm* M = E->M;
    NdProblem* P = C->P;
    size_t d = E->d;
    int q = M->q + 1;
    for (;;) {
        if (E->h < nds_hmin(C, C->t)) return ND_ERR_STEPSIZE;
        bool last;
        double h = nds_clamp_step(C, E->h, &last);
        long fev0 = M->nfev;
        double err = 0.0, hn = 0.0;
        bool ok = M->step(M, P, C->t, C->y, C->f, h, E->yn, M->fsal ? E->fp : NULL, &err, &hn);
        nds_stats.nfev += M->nfev - fev0;
        if (eval_unwind_pending()) return ND_ERR_UNWIND;
        if (ok && !(err == err)) ok = false;          /* NaN: a failed sample */
        if (!ok) { E->h *= 0.5; nds_stats.rejects++; continue; }
        if (err > 1.0) {
            double fac = M->safety * pow(1.0 / err, 1.0 / q);
            if (fac < M->rmin) fac = M->rmin;
            if (fac > 1.0) fac = 1.0;
            E->h = fabs(h) * fac; nds_stats.rejects++;
            continue;
        }
        memcpy(C->y_old, C->y, sizeof(double) * d);
        memcpy(C->f_old, C->f, sizeof(double) * d);
        C->t_old = C->t;
        C->t = last ? C->t_end : C->t + h;
        memcpy(C->y, E->yn, sizeof(double) * d);
        if (M->fsal) memcpy(C->f, E->fp, sizeof(double) * d);
        else if (!nds_f(C, C->t, C->y, C->f)) return ND_ERR_SAMPLE;
        double fac = err > 0.0 ? M->safety * pow(1.0 / err, 1.0 / q) : M->rmax;
        if (fac < M->rmin) fac = M->rmin;
        if (fac > M->rmax) fac = M->rmax;
        E->last_h = fabs(h);
        E->h = fabs(h) * fac;
        return ND_OK;
    }
}

static void exp_dense(NdsEngine* E_, NdsCtx* C, double s, double* ys) {
    (void)E_;
    double h = C->t - C->t_old, u = (s - C->t_old) / h;
    double h00 = (1.0 + 2.0 * u) * (1.0 - u) * (1.0 - u), h10 = u * (1.0 - u) * (1.0 - u);
    double h01 = u * u * (3.0 - 2.0 * u), h11 = u * u * (u - 1.0);
    for (size_t i = 0; i < C->d; i++)
        ys[i] = h00 * C->y_old[i] + h * h10 * C->f_old[i] + h01 * C->y[i] + h * h11 * C->f[i];
}

static double exp_hnext(NdsEngine* E_) { return ((ExpEngine*)E_)->h; }

static int exp_stiffness(NdsEngine* E_, NdsCtx* C) {
    ExpEngine* E = (ExpEngine*)E_;
    E->nstep++;
    if (E->nstep > 40 && (E->nstep & 3) != 0) return 0;
    nds_stats.nfev++;
    double re;
    double rho = spec_step(&E->sp, C->P, C->t, C->y, C->f, &re);
    E->nchk++;
    bool osc;
    bool stiff = stability_limited(E->last_h, rho, re, solution_rate(E->d, C->y, C->f), &osc);
    E->hist = ((E->hist << 1) | (stiff ? 1 : 0)) & 0xFF;
    if (E->nchk < 6) return 0;
    E->osc = ((E->osc << 1) | (stiff && osc ? 1 : 0)) & 0xFF;
    int cnt = 0;
    for (int b = 0; b < 8; b++) cnt += (E->hist >> b) & 1;
    if (cnt < 6) return 0;
    /* 2: an oscillatory dominant spectrum */
    if (E->osc && dominant_oscillatory(&E->sp, C->P, C->t, C->y, C->f)) return 2;
    return 1;
}

static void exp_destroy(NdsEngine* E_) {
    ExpEngine* E = (ExpEngine*)E_;
    if (E->M) nd_osm_free(E->M);
    free(E->yn); free(E->fp);
    spec_free(&E->sp);
    free(E);
}

NdsEngine* nds_explicit_create(NdsCtx* C) {
    ExpEngine* E = calloc(1, sizeof(*E));
    if (!E) return NULL;
    E->base.name = "ExplicitRungeKutta";
    E->base.restart = exp_restart;
    E->base.step = exp_step;
    E->base.dense = exp_dense;
    E->base.hnext = exp_hnext;
    E->base.stiffness = exp_stiffness;
    E->base.destroy = exp_destroy;
    E->d = C->d;
    size_t d = C->d;
    E->M = nd_osm_build(C->P, C->o, NULL, "DOPRI5");
    E->yn = malloc(sizeof(double) * d);
    E->fp = malloc(sizeof(double) * d);
    bool sok = spec_init(&E->sp, d);
    if (!E->M || !E->yn || !E->fp || !sok) { exp_destroy(&E->base); return NULL; }
    return &E->base;
}

/* ------------------------------------------------------------------ *
 *  Builtins                                                           *
 * ------------------------------------------------------------------ */
/* Exact tableaux at the language level: nodes from Solve (radicals while
 * the node polynomial is solvable, Root objects beyond), the simplifying
 * conditions solved exactly, each entry simplified. */
static const char* ND_IRK_EXACT =
    "Function[{fam, s},"
    " Module[{x, poly, c, b, A, V, k, i, j, jj, simp, pw},"
    "  simp = Function[e, Together[RootReduce[Together[e]]]];"
    "  pw = Function[{z, n}, If[n == 0, 1, z^n]];"   /* c^0 = 1 also at the node 0 */
    "  poly = Which[fam == 0, LegendreP[s, 2 x - 1],"
    "    fam == 1, LegendreP[s, 2 x - 1] + LegendreP[s - 1, 2 x - 1],"
    "    fam == 2, LegendreP[s, 2 x - 1] - LegendreP[s - 1, 2 x - 1],"
    "    True, Expand[x (x - 1) D[LegendreP[s - 1, 2 x - 1], x]]];"
    "  c = SortBy[Map[simp, x /. Solve[poly == 0, x]], N];"
    "  V = Table[pw[c[[j]], k - 1], {k, s}, {j, s}];"
    "  b = Map[simp, LinearSolve[V, Table[1/k, {k, s}]]];"
    "  A = Which["
    "    fam == 0 || fam == 2 || fam == 3,"
    "     Table[LinearSolve[V, Table[c[[i]]^k/k, {k, s}]], {i, s}],"
    "    fam == 1 || fam == 4,"
    "     Transpose[Table[LinearSolve[Table[b[[i]] pw[c[[i]], k - 1], {k, s}, {i, s}],"
    "        Table[b[[j]] (1 - c[[j]]^k)/k, {k, s}]], {j, s}]],"
    "    True,"
    "     Table[Join[{b[[1]]}, LinearSolve[Table[pw[c[[jj]], k - 1], {k, s - 1}, {jj, 2, s}],"
    "        Table[c[[i]]^k/k - If[k == 1, b[[1]], 0], {k, s - 1}]]], {i, s}]];"
    "  {Map[simp, A, {2}], b, c}]]";

static Expr* coeff_numeric(int fam, int s, double digits, bool machine) {
    double* A = malloc(sizeof(double) * (size_t)(s * s));
    double* b = malloc(sizeof(double) * (size_t)s);
    double* c = malloc(sizeof(double) * (size_t)s);
    Expr* out = NULL;
#ifdef USE_MPFR
    if (!machine) {
        long bits = numeric_digits_to_bits(digits);   /* the width of a digits-digit number */
        if (bits < 2) bits = 2;
        mpfr_t* Am = malloc(sizeof(mpfr_t) * (size_t)(s * s));
        mpfr_t* bm = malloc(sizeof(mpfr_t) * (size_t)s);
        mpfr_t* cm = malloc(sizeof(mpfr_t) * (size_t)s);
        for (int i = 0; i < s * s; i++) mpfr_init2(Am[i], bits);
        for (int i = 0; i < s; i++) { mpfr_init2(bm[i], bits); mpfr_init2(cm[i], bits); }
        if (nds_irk_tableau_mpfr(fam, s, bits, Am, bm, cm)) {
            Expr** rows = malloc(sizeof(Expr*) * (size_t)s);
            for (int i = 0; i < s; i++) {
                Expr** el = malloc(sizeof(Expr*) * (size_t)s);
                for (int j = 0; j < s; j++) el[j] = expr_new_mpfr_copy(Am[i * s + j]);
                rows[i] = expr_new_function(expr_new_symbol(SYM_List), el, (size_t)s);
                free(el);
            }
            Expr** be = malloc(sizeof(Expr*) * (size_t)s);
            Expr** ce = malloc(sizeof(Expr*) * (size_t)s);
            for (int i = 0; i < s; i++) { be[i] = expr_new_mpfr_copy(bm[i]); ce[i] = expr_new_mpfr_copy(cm[i]); }
            Expr* three[3];
            three[0] = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)s);
            three[1] = expr_new_function(expr_new_symbol(SYM_List), be, (size_t)s);
            three[2] = expr_new_function(expr_new_symbol(SYM_List), ce, (size_t)s);
            out = expr_new_function(expr_new_symbol(SYM_List), three, 3);
            free(rows); free(be); free(ce);
        }
        for (int i = 0; i < s * s; i++) mpfr_clear(Am[i]);
        for (int i = 0; i < s; i++) { mpfr_clear(bm[i]); mpfr_clear(cm[i]); }
        free(Am); free(bm); free(cm);
        free(A); free(b); free(c);
        return out;
    }
#else
    (void)digits; (void)machine;
#endif
    if (nds_irk_tableau(fam, s, A, b, c)) {
        Expr** rows = malloc(sizeof(Expr*) * (size_t)s);
        for (int i = 0; i < s; i++) {
            Expr** el = malloc(sizeof(Expr*) * (size_t)s);
            for (int j = 0; j < s; j++) el[j] = expr_new_real(A[i * s + j]);
            rows[i] = expr_new_function(expr_new_symbol(SYM_List), el, (size_t)s);
            free(el);
        }
        Expr** be = malloc(sizeof(Expr*) * (size_t)s);
        Expr** ce = malloc(sizeof(Expr*) * (size_t)s);
        for (int i = 0; i < s; i++) { be[i] = expr_new_real(b[i]); ce[i] = expr_new_real(c[i]); }
        Expr* three[3];
        three[0] = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)s);
        three[1] = expr_new_function(expr_new_symbol(SYM_List), be, (size_t)s);
        three[2] = expr_new_function(expr_new_symbol(SYM_List), ce, (size_t)s);
        out = expr_new_function(expr_new_symbol(SYM_List), three, 3);
        free(rows); free(be); free(ce);
    }
    free(A); free(b); free(c);
    return out;
}

static Expr* builtin_irk_coefficients(Expr* res) {
    const char* full = res->data.function.head->data.symbol.name;
    int fam = nds_irk_family_lookup(full);
    if (fam < 0 || res->data.function.arg_count < 1 || res->data.function.arg_count > 2) return NULL;
    Expr* oe = res->data.function.args[0];
    if (oe->type != EXPR_INTEGER || oe->data.integer < 1 || oe->data.integer > 2 * NDS_IRK_MAXSTAGES) return NULL;
    int s = nds_irk_stages_for_order(fam, (int)oe->data.integer);
    if (s > NDS_IRK_MAXSTAGES) return NULL;
    Expr* pe = res->data.function.arg_count == 2 ? res->data.function.args[1] : NULL;
    bool exact = !pe || (pe->type == EXPR_SYMBOL && pe->data.symbol.name == SYM_Infinity);
    if (!exact) {
        if (pe->type == EXPR_SYMBOL && pe->data.symbol.name == SYM_MachinePrecision)
            return coeff_numeric(fam, s, 0, true);
        double dg;
        if (!nd_to_double(pe, &dg) || !(dg > 0.0)) return NULL;
        return coeff_numeric(fam, s, dg, false);
    }
    static Expr* fn = NULL;
    if (!fn) fn = parse_expression(ND_IRK_EXACT);
    if (!fn) return NULL;
    Expr* args[2] = { expr_new_integer(fam), expr_new_integer(s) };
    Expr* call = expr_new_function(expr_copy(fn), args, 2);
    return eval_and_free(call);
}

/* Internal`NDSolveStatistics[]: counts of the last machine-precision solve by
 * a method of this family (or the stiff phase of Automatic). */
static Expr* builtin_nd_stats(Expr* res) {
    if (res->data.function.arg_count != 0) return NULL;
    char buf[1024];
    snprintf(buf, sizeof(buf),
             "<|\"Method\" -> \"%s\", \"Steps\" -> %ld, \"RejectedSteps\" -> %ld, "
             "\"FunctionEvaluations\" -> %ld, \"JacobianEvaluations\" -> %ld, "
             "\"LUDecompositions\" -> %ld, \"LinearSolves\" -> %ld, \"NewtonIterations\" -> %ld, "
             "\"MethodSwitches\" -> %ld, \"Jacobian\" -> \"%s\", \"StiffnessDetected\" -> %s|>",
             nds_stats.method, nds_stats.steps, nds_stats.rejects, nds_stats.nfev, nds_stats.njev,
             nds_stats.nlu, nds_stats.nsolve, nds_stats.nnewton, nds_stats.switches,
             nds_stats.jacobian, nds_stats.stiff_detected ? "True" : "False");
    Expr* e = parse_expression(buf);
    return e ? eval_and_free(e) : NULL;
}

void nd_stiff_init(void) {
    char buf[96];
    for (int f = 0; f < NDS_IRK_NFAMILIES; f++) {
        snprintf(buf, sizeof(buf), "NDSolve`%s", nds_irk_family_name(f));
        symtab_add_builtin(buf, builtin_irk_coefficients);
        symtab_get_def(buf)->attributes |= ATTR_PROTECTED;
        char doc[512];
        snprintf(doc, sizeof(doc),
                 "NDSolve`%s[p, prec]\n"
                 "\tgives {A, b, c}, the Butcher tableau of the implicit Runge-Kutta method of\n"
                 "\tthis family of order p (the fewest stages reaching order p), with\n"
                 "\tentries exact (prec = Infinity: rationals, radicals or Root objects),\n"
                 "\tmachine numbers (MachinePrecision) or prec-digit numbers.", nds_irk_family_name(f));
        symtab_set_docstring(buf, doc);
    }
    symtab_add_builtin("Internal`NDSolveStatistics", builtin_nd_stats);
    symtab_get_def("Internal`NDSolveStatistics")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`NDSolveStatistics",
        "Internal`NDSolveStatistics[]\n"
        "\tgives an Association of the work counts of the last machine-precision\n"
        "\tNDSolve run by a stiff or multistep method (or the stiff phase of\n"
        "\tAutomatic): steps, rejected steps, right-hand-side, Jacobian and LU\n"
        "\tcounts, linear solves, Newton iterations, method switches.");
}
