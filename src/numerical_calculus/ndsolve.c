/* Mathilda — NDSolve front-end: compile ODE initial-value problems into an
 * NdProblem (first-order reduced system), dispatch to a stepper, and assemble
 * the InterpolatingFunction result.  Numerical kernels live in the ndsolve_*
 * modules; see ndsolve_common.h. */
#include "ndsolve.h"
#include "ndsolve_common.h"
#include "fem.h"
#include "fem1d.h"
#include "ndsolve_compile.h"
#include "ndsolve_events.h"
#include "ndsolve_discont.h"   /* [discont] */
#include "ndsolve_dae.h"
#include "ndsolve_delay.h"
#include "ndsolve_bvp.h"
#include "ndsolve_stiff.h"   /* [stiff] nd_stiff_init */
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../eval.h"
#include "../parse.h"   /* parse_expression: the vector-unknown rewrite */
#include "../symtab.h"
#include "../loadmodule.h"
#include "../attr.h"
#include "../common.h"
#include "../numeric.h"
#include "../nc_accuracy.h"   /* shared AccuracyGoal/PrecisionGoal handling */
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "../print.h"  /* expr_to_string: NDSolve::ndnl / ::ndinnt */
#include "../core.h"   /* tc_register_unwind_counter, tc_deadline_passed */
#include "../term/term_interrupt.h"   /* mth_interrupt_pending */
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

/* Interned option-name symbols not already in sym_names (set in ndsolve_init). */
static const char* OPT_MaxSteps;
static const char* OPT_MaxStepSize;
static const char* OPT_MaxStepFraction;
static const char* OPT_StartingStepSize;
static const char* OPT_DependentVariables;

/* ------------------------------------------------------------------ *
 *  Small expr helpers (nd_call1/nd_call2/nd_eval_to_double/            *
 *  nd_replace_all are shared, defined in ndsolve_common.c)             *
 * ------------------------------------------------------------------ */

/* Build the literal  u[x]  (order 0) or  Derivative[m][u][x]  (m>=1). */
static Expr* nd_make_funcapp(const char* fname, int order, const char* xvar) {
    if (order == 0) return nd_call1(fname, expr_new_symbol(xvar));
    Expr* mord[1] = { expr_new_integer(order) };
    Expr* d1 = expr_new_function(expr_new_symbol(SYM_Derivative), mord, 1);
    Expr* uu[1] = { expr_new_symbol(fname) };
    Expr* d2 = expr_new_function(d1, uu, 1);
    Expr* xa[1] = { expr_new_symbol(xvar) };
    return expr_new_function(d2, xa, 1);
}

/* Match  u[arg]  (order 0) or  Derivative[m][u][arg].  Fills interned fname,
 * order and the (borrowed) argument. */
static bool nd_match_funcapp(const Expr* e, const char** fname, int* order, const Expr** arg) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1) return false;
    const Expr* head = e->data.function.head;
    const Expr* a = e->data.function.args[0];
    if (head->type == EXPR_SYMBOL) { *fname = head->data.symbol.name; *order = 0; *arg = a; return true; }
    if (head->type == EXPR_FUNCTION && head->data.function.arg_count == 1
        && head->data.function.args[0]->type == EXPR_SYMBOL) {
        const Expr* d1 = head->data.function.head;   /* Derivative[m] */
        if (d1->type == EXPR_FUNCTION && d1->data.function.arg_count == 1
            && d1->data.function.head->type == EXPR_SYMBOL
            && d1->data.function.head->data.symbol.name == SYM_Derivative
            && d1->data.function.args[0]->type == EXPR_INTEGER) {
            *fname = head->data.function.args[0]->data.symbol.name;
            *order = (int)d1->data.function.args[0]->data.integer;
            *arg = a;
            return true;
        }
    }
    return false;
}

/* Recursively scan `e`, updating maxorder[k] for each dependent function and
 * flagging whether any funcapp is at the independent variable (=> an ODE). */
static void nd_scan(const Expr* e, const char** funcs, size_t nfun, const char* xvar,
                    int* maxorder, bool* has_x) {
    if (!e) return;
    const char* fn; int ord; const Expr* arg;
    if (nd_match_funcapp(e, &fn, &ord, &arg)) {
        for (size_t k = 0; k < nfun; k++)
            if (fn == funcs[k]) {
                if (ord > maxorder[k]) maxorder[k] = ord;
                if (arg->type == EXPR_SYMBOL && arg->data.symbol.name == xvar) *has_x = true;
            }
    }
    if (e->type == EXPR_FUNCTION) {
        nd_scan(e->data.function.head, funcs, nfun, xvar, maxorder, has_x);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            nd_scan(e->data.function.args[i], funcs, nfun, xvar, maxorder, has_x);
    }
}

/* ------------------------------------------------------------------ *
 *  Option parsing                                                     *
 * ------------------------------------------------------------------ */
static bool nd_is_option(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    if (h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed) return false;
    return e->data.function.arg_count == 2 && e->data.function.args[0]->type == EXPR_SYMBOL;
}

/* Parse a goal option value.  Delegates to the shared parser (nc_accuracy.h):
 * Automatic -> NC_GOAL_AUTO (-1), Infinity -> NC_GOAL_OFF (+Inf ==
 * HUGE_VAL), MachinePrecision -> ~15.95 digits (the newly-accepted setting),
 * positive number -> itself.  On any unrecognised value *out is left untouched,
 * keeping the caller's default.  The sole consumer, nd_resolve_tol, already
 * treats `>= HUGE_VAL` as Infinity (criterion disabled) and `< 0` as Automatic
 * (-> WorkingPrecision/2), so the +Inf sentinel disables exactly as before. */
static void nd_parse_goal(Expr* v, double* out) {
    nc_parse_goal(v, out);
}

static void nd_apply_option(const Expr* opt, NdOpts* o) {
    const Expr* lhs = opt->data.function.args[0];
    Expr* rhs = opt->data.function.args[1];
    if (lhs->data.symbol.name == SYM_Method) {
        /* "Name" or {"Name", subopts...} or {subopts...} or Symbol.  The
         * sub-options are kept (borrowed from the call) for the methods that
         * read them (EventLocator, Shooting, IDA, IndexReduction, ...). */
        Expr* mv = eval_and_free(expr_copy(rhs));
        if (mv && mv->type == EXPR_STRING) o->method = intern_symbol(mv->data.string);
        else if (mv && mv->type == EXPR_SYMBOL) o->method = mv->data.symbol.name;
        else if (head_is(mv, SYM_List) && mv->data.function.arg_count >= 1
                 && mv->data.function.args[0]->type == EXPR_STRING)
            o->method = intern_symbol(mv->data.function.args[0]->data.string);
        else if (head_is(mv, SYM_List) && mv->data.function.arg_count >= 1
                 && (head_is(mv->data.function.args[0], SYM_Rule)
                     || head_is(mv->data.function.args[0], SYM_RuleDelayed)))
            o->method = NULL;   /* {"IndexReduction" -> Automatic, ...}: Automatic */
        else if (head_is(mv, SYM_List) && mv->data.function.arg_count >= 1
                 && mv->data.function.args[0]->type == EXPR_SYMBOL
                 && mv->data.function.args[0]->data.symbol.name == SYM_Automatic)
            o->method = NULL;   /* [discont] {Automatic, "DiscontinuityProcessing" -> False} */
        else o->method = intern_symbol("$NDSolveBadMethod");
        /* [stiff] keep {"Name", subopts...} for the method (borrowed from the call) */
        /* rk hook: the Method list's sub-options (read by ndsolve_rk.c) */
        if (head_is(rhs, SYM_List)) o->method_subopts = rhs;
        expr_free(mv);
    } else if (lhs->data.symbol.name == SYM_AccuracyGoal) {
        Expr* v = eval_and_free(expr_copy(rhs));
        /* Automatic, the registered default (Options[NDSolve]), is the
         * default goal chosen below -- the same answer as no option; it is
         * also what SetOptions[NDSolve, AccuracyGoal -> Automatic] restores. */
        if (v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) o->acc_goal = NAN;
        else nd_parse_goal(v, &o->acc_goal);
        expr_free(v);
    } else if (lhs->data.symbol.name == SYM_PrecisionGoal) {
        Expr* v = eval_and_free(expr_copy(rhs)); nd_parse_goal(v, &o->prec_goal); expr_free(v);
    } else if (lhs->data.symbol.name == SYM_WorkingPrecision) {
        Expr* v = eval_and_free(expr_copy(rhs));
        if (v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_MachinePrecision) {
            o->spec = numeric_machine_spec(); o->wp_bits = 53;
        } else {
            double dig;
            if (nd_to_double(v, &dig) && dig > NUMERIC_MACHINE_PRECISION_DIGITS) {
#ifdef USE_MPFR
                o->wp_bits = numeric_digits_to_bits(dig);
                o->spec.mode = NUMERIC_MODE_MPFR; o->spec.bits = o->wp_bits;
#else
                o->wp_bits = 53;
#endif
            } else { o->spec = numeric_machine_spec(); o->wp_bits = 53; }
        }
        expr_free(v);
    } else if (lhs->data.symbol.name == OPT_MaxSteps) {
        Expr* v = eval_and_free(expr_copy(rhs)); double d;
        if (v && v->type == EXPR_INTEGER) o->max_steps = v->data.integer;
        else if (nd_to_double(v, &d) && d > 0) o->max_steps = (int64_t)d;
        expr_free(v);
    } else if (lhs->data.symbol.name == OPT_MaxStepSize) {
        Expr* v = eval_and_free(expr_copy(rhs)); double d;
        if (nd_to_double(v, &d) && d > 0) o->max_step_size = d;
        expr_free(v);
    } else if (lhs->data.symbol.name == OPT_MaxStepFraction) {
        Expr* v = eval_and_free(expr_copy(rhs)); double d;
        if (nd_to_double(v, &d) && d > 0) o->max_step_fraction = d;
        expr_free(v);
    } else if (lhs->data.symbol.name == OPT_StartingStepSize) {
        Expr* v = eval_and_free(expr_copy(rhs)); double d;
        if (nd_to_double(v, &d) && d > 0) o->starting_step = d;
        expr_free(v);
    } else if (lhs->data.symbol.name == SYM_InterpolationOrder) {
        Expr* v = eval_and_free(expr_copy(rhs));
        if (v && v->type == EXPR_INTEGER) o->interp_order = (int)v->data.integer;
        /* rk hook: InterpolationOrder -> All = the method's own dense output */
        else if (v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_All)
            o->interp_order = ND_INTERP_ORDER_ALL;
        expr_free(v);
    } else if (lhs->data.symbol.name == SYM_StepMonitor) {
        o->step_monitor = rhs;
    } else if (lhs->data.symbol.name == SYM_EvaluationMonitor) {
        o->eval_monitor = rhs;
    } else if (lhs->data.symbol.name == SYM_NormFunction) {
        o->norm_function = rhs;
    }
    (void)OPT_DependentVariables;
}

/* Option values the reference rejects, with its messages; the call is then
 * left unevaluated (PrecisionGoal -> "x" and MaxSteps -> -3 were silently
 * replaced by the defaults). */
static const char* nd_head(void);
static bool nd_valid_option(const Expr* opt) {
    const char* k = opt->data.function.args[0]->data.symbol.name;
    Expr* v = eval_and_free(expr_copy(opt->data.function.args[1]));
    bool isauto = v && v->type == EXPR_SYMBOL && (v->data.symbol.name == SYM_Automatic);
    bool isinf = v && head_is(v, SYM_DirectedInfinity);
    if (v && v->type == EXPR_SYMBOL && strcmp(v->data.symbol.name, "Infinity") == 0) isinf = true;
    double x = 0.0;
    bool num = v && nd_eval_to_double(v, numeric_machine_spec(), &x);
    bool ok = true;
    const char* tag = NULL; const char* what = NULL;
    if (k == SYM_PrecisionGoal || k == SYM_AccuracyGoal) {
        bool mp = v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_MachinePrecision;
        ok = isauto || isinf || mp || num;
        tag = k == SYM_PrecisionGoal ? "precg" : "accg";
        what = "is not Automatic, Infinity, or a positive machine-sized integer or real";
    } else if (k == OPT_MaxSteps) {
        ok = isauto || isinf || (num && x >= 1.0);
        tag = "ioppf"; what = "should be a positive integer or Infinity";
    } else if (k == OPT_MaxStepSize) {
        ok = isauto || isinf || (num && x > 0.0);
        tag = "ioppf"; what = "should be a positive real number or Infinity";
    } else if (k == OPT_StartingStepSize) {
        ok = isauto || (num && x > 0.0);
        tag = "ioppf"; what = "should be a positive real number or Automatic";
    } else if (k == OPT_MaxStepFraction) {
        ok = isinf || (num && x > 0.0 && x <= 1.0);
        tag = "ioppf"; what = "should be a real number between 0 and 1, or Infinity";
    } else if (k == SYM_WorkingPrecision) {
        bool mp = v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_MachinePrecision;
        ok = mp || (num && x > 0.0);
        tag = "wprec"; what = "should be a positive real number or MachinePrecision";
    }
    if (!ok) {
        char* vs = expr_to_string(opt->data.function.args[1]);
        mth_message(nd_head(), tag, "Value of option %s -> %s %s.", k, vs ? vs : "?", what);
        free(vs);
    }
    expr_free(v);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Problem cleanup                                                    *
 * ------------------------------------------------------------------ */
static void nd_problem_free(NdProblem* P) {
    nd_operator_free(P->op);
    nd_compiled_free(P->compiled);
    nd_ac_prec_free(P);
    if (P->f) { for (size_t i = 0; i < P->d; i++) expr_free(P->f[i]); free(P->f); }
    if (P->ysym) { for (size_t i = 0; i < P->d; i++) expr_free(P->ysym[i]); free(P->ysym); }
    if (P->jac) {
        for (size_t i = 0; i < P->d; i++) {
            for (size_t j = 0; j < P->d; j++) expr_free(P->jac[i][j]);
            free(P->jac[i]);
        }
        free(P->jac);
    }
    free(P->Y0);
    expr_free(P->t0_expr); expr_free(P->tmin_expr); expr_free(P->tmax_expr);
    if (P->Y0_expr) { for (size_t i = 0; i < P->y0_expr_n; i++) expr_free(P->Y0_expr[i]); free(P->Y0_expr); }
    free(P->bind_y);
    free(P->fun_names);
    free(P->fun_state0);
    nd_events_free(P->events);
    nd_delay_free(P->delay);
    for (size_t i = 0; i < P->nextra; i++) { nd_bind_restore(&P->bind_extra[i]); expr_free(P->extra_sym[i]); }
    free(P->extra_sym); free(P->bind_extra); free(P->extra_val);
}

/* ------------------------------------------------------------------ *
 *  Core solver                                                        *
 * ------------------------------------------------------------------ */
/* NDSolveValue#5: the head NDSolve's own diagnostics carry.  NDSolveValue
 * evaluates an NDSolve call; a message about that solve is about the user's
 * NDSolveValue and says so (g_nd_value_depth > 0 for its extent; a
 * TimeConstrained unwind counter). */
static int g_nd_value_depth = 0;
static const char* nd_head(void) { return g_nd_value_depth > 0 ? "NDSolveValue" : "NDSolve"; }

static void nd_warn(const char* tag, const char* msg) {
    mth_message(nd_head(), tag, "%s", msg);
}

/* ------------------------------------------------------------------ *
 *  Boundary-value problems                                            *
 * ------------------------------------------------------------------ */

/* Every dependent-function application in e at a numeric point: appends the
 * point to pts (deduplicated, |p - q| <= 1e-12 (1 + |p|) is one point). */
static void nd_collect_points(const Expr* e, const char** fnames, size_t nfun,
                              NumericSpec spec, double* pts, size_t* npts, size_t cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const char* fn; int ord; const Expr* arg;
    if (nd_match_funcapp(e, &fn, &ord, &arg)) {
        for (size_t k = 0; k < nfun; k++) if (fn == fnames[k]) {
            double p;
            if (nd_eval_to_double((Expr*)arg, spec, &p)) {
                bool seen = false;
                for (size_t i = 0; i < *npts; i++)
                    if (fabs(pts[i] - p) <= 1e-12 * (1.0 + fabs(p))) seen = true;
                if (!seen && *npts < cap) pts[(*npts)++] = p;
            }
            return;
        }
    }
    nd_collect_points(e->data.function.head, fnames, nfun, spec, pts, npts, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nd_collect_points(e->data.function.args[i], fnames, nfun, spec, pts, npts, cap);
}

/* Is the condition the plain initial value  f^(k)[p] == v  (k below f's
 * order, v numeric, possibly complex)? */
static bool nd_plain_ic(const Expr* c, const char** fnames, size_t nfun,
                        const int* maxorder, NumericSpec spec) {
    if (!head_is((Expr*)c, SYM_Equal) || c->data.function.arg_count != 2) return false;
    for (int side = 0; side < 2; side++) {
        const Expr* fa = c->data.function.args[side];
        Expr* val = c->data.function.args[1 - side];
        const char* fn; int ord; const Expr* arg;
        if (!nd_match_funcapp(fa, &fn, &ord, &arg)) continue;
        for (size_t k = 0; k < nfun; k++) if (fn == fnames[k]) {
            double p, re, im;
            if (ord >= maxorder[k] || !nd_eval_to_double((Expr*)arg, spec, &p)) return false;
            return nd_eval_to_double(val, spec, &re) || nd_split_reim(val, spec, &re, &im);
        }
    }
    return false;
}

/* The conditions of an ODE system pose an initial-value problem when every
 * one is a plain initial value, all at ONE point, and no state entry is given
 * twice.  Anything else -- conditions at two or more points (u[0] == 0,
 * u'[1] == 0), a condition that couples entries (u[0] + u'[0] == 1,
 * u[0] == u[1]) -- is a boundary-value problem.  Before this test such a
 * system was read as an IVP whose start point was the LAST condition's point,
 * with every condition's value taken as an initial value there: a silent
 * wrong answer (-u'' == E^(2x), u[0] == 0, u'[1] == 0 gave u(1) = 0, not
 * 2.0973). */
/* Does e mention one of the unknown functions (u[1] in u[0] == u[1])? */
static bool nd_mentions_unknown(const Expr* e, const char** fnames, size_t nfun) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t k = 0; k < nfun; k++) if (e->data.symbol.name == fnames[k]) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (nd_mentions_unknown(e->data.function.head, fnames, nfun)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nd_mentions_unknown(e->data.function.args[i], fnames, nfun)) return true;
    return false;
}

static bool nd_is_bvp(Expr** eqitems, size_t neq, const bool* is_ode,
                      const char** fnames, size_t nfun, const int* maxorder,
                      NumericSpec spec) {
    double pts[8]; size_t npts = 0;
    size_t nplain = 0, ncond = 0;
    for (size_t e = 0; e < neq; e++) {
        if (is_ode[e]) continue;
        ncond++;
        if (nd_plain_ic(eqitems[e], fnames, nfun, maxorder, spec)) nplain++;
        nd_collect_points(eqitems[e], fnames, nfun, spec, pts, &npts, 8);
    }
    if (ncond == 0) return false;
    if (npts > 1 || nplain < ncond) return true;
    /* one point, all plain: a repeated entry (u[0] == 1, u[0] == 2) */
    for (size_t e = 0; e < neq; e++) {
        if (is_ode[e]) continue;
        for (size_t f = e + 1; f < neq; f++) {
            if (is_ode[f]) continue;
            const Expr* ce = eqitems[e]; const Expr* cf = eqitems[f];
            for (int se = 0; se < 2; se++) for (int sf = 0; sf < 2; sf++) {
                const char* n1; const char* n2; int o1, o2; const Expr* a1; const Expr* a2;
                if (nd_match_funcapp(ce->data.function.args[se], &n1, &o1, &a1)
                    && nd_match_funcapp(cf->data.function.args[sf], &n2, &o2, &a2)
                    && n1 == n2 && o1 == o2) {
                    bool known = false;
                    for (size_t k = 0; k < nfun; k++) if (n1 == fnames[k]) known = true;
                    if (known) return true;
                }
            }
        }
    }
    return false;
}

static MthLazyLoad bvp_load;   /* attempt state; see mathilda_lazy_due */
static bool bvp_load_succeeded = false;

/* Solve the boundary-value problem by shooting (src/internal/NDSolveBVP.m).
 * Returns the NDSolve result, or NULL (unevaluated) after a message. */
static Expr* nd_method_subopt(const NdOpts* o, const char* name);
static Expr* nd_solve_bvp(Expr** A, size_t argc, Expr** eqitems, size_t neq,
                          const bool* is_ode, const char** fnames, size_t nfun,
                          const int* maxorder, const NdOpts* o) {
    if (mathilda_lazy_due(&bvp_load)) {
        mth_msg_suppress_push();
        bvp_load_succeeded = mathilda_lazy_load_module(&bvp_load, "NDSolveBVP.m") != 0;
        mth_msg_suppress_pop();
    }
    if (!bvp_load_succeeded) {
        nd_warn("bvnf", "cannot locate src/internal/NDSolveBVP.m for the boundary-value solver");
        return NULL;
    }
    size_t nodes = 0;
    for (size_t e = 0; e < neq; e++) if (is_ode[e]) nodes++;
    Expr** odes = malloc(sizeof(Expr*) * (nodes ? nodes : 1));
    Expr** conds = malloc(sizeof(Expr*) * (neq - nodes ? neq - nodes : 1));
    size_t io = 0, ic = 0;
    for (size_t e = 0; e < neq; e++) {
        if (is_ode[e]) odes[io++] = expr_copy(eqitems[e]);
        else conds[ic++] = expr_copy(eqitems[e]);
    }
    Expr** heads = malloc(sizeof(Expr*) * nfun);
    Expr** ords = malloc(sizeof(Expr*) * nfun);
    for (size_t k = 0; k < nfun; k++) {
        heads[k] = expr_new_symbol(fnames[k]);
        ords[k] = expr_new_integer(maxorder[k]);
    }
    size_t nargs = 6 + (argc - 3);
    Expr** args = malloc(sizeof(Expr*) * nargs);
    args[0] = expr_new_function(expr_new_symbol(SYM_List), odes, io);
    args[1] = expr_new_function(expr_new_symbol(SYM_List), conds, ic);
    args[2] = expr_copy(A[1]);
    args[3] = expr_copy(A[2]);
    args[4] = expr_new_function(expr_new_symbol(SYM_List), heads, nfun);
    args[5] = expr_new_function(expr_new_symbol(SYM_List), ords, nfun);
    /* the shots' Method: the "Method" sub-option of Method -> {"Shooting", ...},
     * else the default (a Method -> "Shooting" must not reach the shots) */
    Expr* shotm = nd_method_subopt(o, "Method");
    for (size_t i = 3; i < argc; i++) {
        bool mopt = nd_is_option(A[i]) && A[i]->data.function.args[0]->data.symbol.name == SYM_Method;
        if (mopt && o->method && strcmp(o->method, "Shooting") == 0)
            args[6 + i - 3] = shotm ? nd_call2(SYM_Rule, expr_new_symbol(SYM_Method), expr_copy(shotm))
                                    : nd_call2(SYM_Rule, expr_new_symbol(SYM_Method), expr_new_symbol(SYM_Automatic));
        else args[6 + i - 3] = expr_copy(A[i]);
    }
    free(odes); free(conds); free(heads); free(ords);
    Expr* call = expr_new_function(expr_new_symbol(intern_symbol("NDSolveBVP`Shoot")),
                                   args, nargs);
    free(args);
    /* "StartingInitialConditions" -> {u'[a] == c, ...}: the first shot */
    Expr* sic = nd_method_subopt(o, "StartingInitialConditions");
    if (sic && o->method && strcmp(o->method, "Shooting") == 0) {
        Expr* set = nd_call2(SYM_Set, expr_new_symbol(intern_symbol("NDSolveBVP`$Start")),
                             head_is(sic, SYM_List) ? expr_copy(sic) : nd_call1(SYM_List, expr_copy(sic)));
        call = nd_call2(SYM_Block, nd_call1(SYM_List, set), call);
    }
    Expr* r = eval_and_free(call);
    Expr* out = NULL;
    const char* tag = NULL;
    if (r && head_is(r, SYM_List) && r->data.function.arg_count >= 1
        && r->data.function.args[0]->type == EXPR_STRING)
        tag = r->data.function.args[0]->data.string;
    if (tag && (strcmp(tag, "ok") == 0 || strcmp(tag, "berr") == 0)
        && r->data.function.arg_count >= 2 && head_is(r->data.function.args[1], SYM_List)) {
        if (strcmp(tag, "berr") == 0)
            nd_warn("berr", "the boundary-value residual did not reach the precision goal; "
                            "the returned solution may be inaccurate");
        out = r->data.function.args[1];
        r->data.function.args[1] = NULL;
    } else if (tag && strcmp(tag, "illc") == 0) {
        nd_warn("bvill", "the shooting problem is ill-conditioned (an unstable direction amplifies "
                         "the initial values beyond the working precision); use Method -> "
                         "\"Collocation\" or \"Chasing\"");
    } else if (tag && strcmp(tag, "bvdim") == 0) {
        nd_warn("bvdim", "the number of boundary conditions does not match the order of the system");
    } else {
        nd_warn("bvfail", "the shooting method for the boundary-value problem failed");
    }
    expr_free(r);
    return out;
}

static void nd_collect_unknowns(const Expr* e, const char*** names, size_t* n, size_t* cap);

/* ------------------------------------------------------------------ *
 *  Method-name table                                                  *
 *                                                                     *
 *  Every Method -> "Name" NDSolve accepts is either a time-stepper in  *
 *  the registry (ndsolve_common.c, nd_lookup_stepper: the explicit,    *
 *  implicit and multistep integrators and their aliases) or one of the *
 *  problem-class / controller methods below.  A name in neither is     *
 *  NDSolve::bdmtd and the call stays unevaluated, as in the reference  *
 *  (it used to warn and run the default method).  To add a method of a *
 *  new class: one line here, and its dispatch in ndsolve_core.         *
 * ------------------------------------------------------------------ */
typedef enum {
    ND_MC_UNKNOWN = 0,
    ND_MC_IVP,      /* a time-stepper of the registry                   */
    ND_MC_BVP,      /* a boundary-value method                          */
    ND_MC_DAE,      /* a differential-algebraic solver                  */
    ND_MC_CTRL,     /* a controller wrapping a sub-method (EventLocator) */
    ND_MC_PDE       /* a PDE discretization                              */
} NdMethodClass;

static const struct { const char* name; NdMethodClass cls; } ND_METHOD_TABLE[] = {
    { "Shooting",           ND_MC_BVP  },   /* NDSolveBVP.m: Newton shooting      */
    { "Chasing",            ND_MC_BVP  },   /* linear BVPs: transfer of conditions */
    { "Collocation",        ND_MC_BVP  },   /* scipy solve_bvp: Lobatto IIIA 4    */
    { "IDA",                ND_MC_DAE  },   /* residual-form variable-order BDF   */
    { "IndexReduction",     ND_MC_DAE  },
    { "EventLocator",       ND_MC_CTRL },
    { "MethodOfLines",      ND_MC_PDE  },
    { "FiniteElement",      ND_MC_PDE  },
    { "Extrapolation",      ND_MC_IVP  },   /* [stiff] linearly implicit sub-methods
                                               (ndsolve_stiff_driver.c); [rk] explicit */
    /* ---- other areas: add one line per method above this marker ---- */
};

static NdMethodClass nd_method_class(const char* name) {
    if (!name) return ND_MC_IVP;   /* Automatic */
    for (size_t i = 0; i < sizeof(ND_METHOD_TABLE) / sizeof(ND_METHOD_TABLE[0]); i++)
        if (strcmp(name, ND_METHOD_TABLE[i].name) == 0) return ND_METHOD_TABLE[i].cls;
    if (nd_lookup_stepper(name)) return ND_MC_IVP;
#ifdef USE_MPFR
    /* [mpfr] a name only the arbitrary-precision driver runs (Taylor, ...):
     * accepted here; at machine precision that driver is not reached */
    if (nd_mpfr_knows_method(name)) return ND_MC_IVP;
#endif
    return ND_MC_UNKNOWN;
}

/* NDSolve::bdmtd for the Method option of the call (the reference's text). */
static void nd_bad_method(Expr** A, size_t argc) {
    for (size_t i = 3; i < argc; i++)
        if (nd_is_option(A[i]) && A[i]->data.function.args[0]->data.symbol.name == SYM_Method) {
            char* ms = expr_to_string(A[i]->data.function.args[1]);
            mth_message(nd_head(), "bdmtd", "The value of the option Method -> %s is not a known "
                        "built-in method, a symbol that could be a user-defined method, or a list "
                        "with a name followed by method options.", ms ? ms : "?");
            free(ms);
            return;
        }
}

/* A sub-option "name" -> v of Method -> {"M", ...} (borrowed), or NULL. */
static Expr* nd_method_subopt(const NdOpts* o, const char* name) {
    const Expr* l = o->method_subopts;
    if (!l || !head_is((Expr*)l, SYM_List)) return NULL;
    for (size_t i = 0; i < l->data.function.arg_count; i++) {
        Expr* r = l->data.function.args[i];
        if ((head_is(r, SYM_Rule) || head_is(r, SYM_RuleDelayed)) && r->data.function.arg_count == 2) {
            const Expr* k = r->data.function.args[0];
            if ((k->type == EXPR_STRING && strcmp(k->data.string, name) == 0)
                || (k->type == EXPR_SYMBOL && strcmp(k->data.symbol.name, name) == 0))
                return r->data.function.args[1];
        }
    }
    return NULL;
}

/* An algebraic unknown of a DAE: g[x] in an equation with g a symbol that has
 * no definitions and is not a builtin (x'[t] == -x[t] + y[t], x[t] + y[t] == 1:
 * y).  Appended to names (deduplicated). */
static bool nd_free_function_symbol(const char* g) {
    SymbolDef* def = symtab_lookup(g);
    if (!def) return true;
    return !def->builtin_func && !def->own_values && !def->down_values
        && !def->sub_values && (def->attributes & ATTR_PROTECTED) == 0;
}
static void nd_collect_alg_unknowns(const Expr* e, const char* xvar,
                                    const char*** names, size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION || nd_is_when_event(e)) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && e->data.function.arg_count == 1
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[0]->data.symbol.name == xvar
        && nd_free_function_symbol(h->data.symbol.name)) {
        const char* g = h->data.symbol.name;
        bool seen = false;
        for (size_t i = 0; i < *n && !seen; i++) seen = (*names)[i] == g;
        if (!seen) {
            if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *names = realloc(*names, sizeof(char*) * *cap); }
            (*names)[(*n)++] = g;
        }
    }
    nd_collect_alg_unknowns(h, xvar, names, n, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nd_collect_alg_unknowns(e->data.function.args[i], xvar, names, n, cap);
}

/* Does e mention one of the symbols syms[0..m)? */
static bool nd_mentions_any(const Expr* e, Expr** syms, size_t m) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < m; i++) if (syms[i] && e->data.symbol.name == syms[i]->data.symbol.name) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (nd_mentions_any(e->data.function.head, syms, m)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nd_mentions_any(e->data.function.args[i], syms, m)) return true;
    return false;
}

/* The differential-algebraic path (ndsolve_dae.c): the unknowns' states
 * u, u', ..., u^(m-1) (one state u for an algebraic unknown, m = 0) and the
 * residuals F = {chain links u^(j)' - u^(j+1), lhs - rhs of every equation} in
 * the state and derivative symbols.  With index reduction, an equation that
 * involves none of the highest derivatives or algebraic unknowns (the pendulum
 * constraint x^2 + y^2 == 1) is replaced by its time derivative until it does,
 * and it and its lower derivatives are kept as invariants the solution is
 * projected onto after every step (the reference's "ConstraintMethod" ->
 * "Projection"). */
static Expr* nd_solve_dae(NdOpts* o, Expr** eqitems, size_t neq, const bool* is_ode,
                          const char** fnames, size_t nfun, size_t nreq, const int* maxorder,
                          const char* xvar, double tmin, double tmax, bool applied,
                          bool index_reduce) {
    size_t n = 0;
    size_t* base = malloc(sizeof(size_t) * nfun);
    for (size_t k = 0; k < nfun; k++) { base[k] = n; n += (size_t)(maxorder[k] < 1 ? 1 : maxorder[k]); }
    NdDaeProblem D; memset(&D, 0, sizeof(D));
    D.n = n; D.tvar = xvar; D.tmin = tmin; D.tmax = tmax; D.t0 = tmin;
    D.ysym = malloc(sizeof(Expr*) * n); D.ypsym = malloc(sizeof(Expr*) * n);
    D.Y0 = calloc(n, sizeof(double)); D.y0_given = calloc(n, sizeof(bool));
    D.Yp0 = calloc(n, sizeof(double));
    for (size_t i = 0; i < n; i++) {
        char buf[64];
        snprintf(buf, sizeof(buf), "NDSolve`y%zu", i);
        D.ysym[i] = expr_new_symbol(intern_symbol(buf));
        snprintf(buf, sizeof(buf), "NDSolve`yp%zu", i);
        D.ypsym[i] = expr_new_symbol(intern_symbol(buf));
    }
    /* literals -> symbols */
    size_t nl = 0;
    Expr** lits = malloc(sizeof(Expr*) * (n + nfun));
    Expr** subs = malloc(sizeof(Expr*) * (n + nfun));
    bool* is_top = calloc(n, sizeof(bool));
    bool* is_alg = calloc(n, sizeof(bool));
    for (size_t k = 0; k < nfun; k++) {
        int m = maxorder[k];
        if (m < 1) {
            lits[nl] = nd_make_funcapp(fnames[k], 0, xvar); subs[nl++] = expr_copy(D.ysym[base[k]]);
            is_alg[base[k]] = true;
            continue;
        }
        for (int j = 0; j < m; j++) {
            lits[nl] = nd_make_funcapp(fnames[k], j, xvar); subs[nl++] = expr_copy(D.ysym[base[k] + (size_t)j]);
        }
        lits[nl] = nd_make_funcapp(fnames[k], m, xvar); subs[nl++] = expr_copy(D.ypsym[base[k] + (size_t)m - 1]);
        is_top[base[k] + (size_t)m - 1] = true;
    }
    /* residuals */
    Expr** F = malloc(sizeof(Expr*) * (n + neq));
    size_t nf = 0;
    for (size_t k = 0; k < nfun; k++)
        for (int j = 0; j + 1 < maxorder[k]; j++)
            F[nf++] = eval_and_free(nd_call2(SYM_Subtract, expr_copy(D.ypsym[base[k] + (size_t)j]),
                                             expr_copy(D.ysym[base[k] + (size_t)j + 1])));

    for (size_t e = 0; e < neq; e++) {
        if (!is_ode[e] || !head_is(eqitems[e], SYM_Equal) || eqitems[e]->data.function.arg_count != 2) continue;
        Expr* R = nd_call2(SYM_Subtract, expr_copy(eqitems[e]->data.function.args[0]),
                           expr_copy(eqitems[e]->data.function.args[1]));
        F[nf++] = nd_replace_all(R, lits, subs, nl);

    }
    Expr* result = NULL;
    if (nf != n) {
        /* NDSolve::underdet / ::overdet with the reference's text */
        Expr** fl = malloc(sizeof(Expr*) * nfun);
        for (size_t k = 0; k < nfun; k++) fl[k] = nd_call1(fnames[k], expr_new_symbol(xvar));
        Expr* lst = expr_new_function(expr_new_symbol(SYM_List), fl, nfun);
        free(fl);
        char* ls = expr_to_string(lst);
        if (nf < n)
            mth_message(nd_head(), "underdet", "There are more dependent variables, %s, than "
                        "equations, so the system is underdetermined.", ls ? ls : "?");
        else
            mth_message(nd_head(), "overdet", "There are fewer dependent variables, %s, than "
                        "equations, so the system is overdetermined.", ls ? ls : "?");
        free(ls); expr_free(lst);
        for (size_t i = 0; i < nf; i++) expr_free(F[i]);
        free(F);
        goto out;
    }
    D.F = F;
    /* index reduction */
    if (index_reduce) {
        Expr** V = malloc(sizeof(Expr*) * 2 * n);   /* derivatives + algebraic unknowns */
        size_t nv = 0;
        for (size_t i = 0; i < n; i++) {
            V[nv++] = D.ypsym[i];               /* any derivative ...          */
            if (is_alg[i]) V[nv++] = D.ysym[i];   /* ... or algebraic unknown    */
        }
        D.G = malloc(sizeof(Expr*) * n * 4);
        for (size_t r = 0; r < n; r++) {
            for (int lvl = 0; lvl < 4 && !nd_mentions_any(D.F[r], V, nv); lvl++) {
                /* keep the constraint as an invariant, then differentiate:
                 * dR/dt = dR/dt|explicit + sum dR/dY_i * Y_i' (Y_i' the next state
                 * of a chain, or the derivative symbol of a top state) */
                D.G[D.ng++] = expr_copy(D.F[r]);
                Expr* dR = eval_and_free(nd_call2(SYM_D, expr_copy(D.F[r]), expr_new_symbol(xvar)));
                for (size_t i = 0; i < n; i++) {
                    if (is_alg[i]) continue;
                    Expr* nxt = is_top[i] ? expr_copy(D.ypsym[i]) : expr_copy(D.ysym[i + 1]);
                    Expr* pd = eval_and_free(nd_call2(SYM_D, expr_copy(D.F[r]), expr_copy(D.ysym[i])));
                    dR = nd_call2(SYM_Plus, dR, nd_call2(SYM_Times, pd, nxt));
                }
                expr_free(D.F[r]);
                D.F[r] = eval_and_free(dR);
            }
        }
        free(V);
    }
    /* initial conditions */
    {
        bool t0set = false;
        for (size_t e = 0; e < neq; e++) {
            if (is_ode[e] || !head_is(eqitems[e], SYM_Equal) || eqitems[e]->data.function.arg_count != 2) continue;
            const char* fn; int ord; const Expr* arg; Expr* val = NULL;
            if (nd_match_funcapp(eqitems[e]->data.function.args[0], &fn, &ord, &arg)) val = eqitems[e]->data.function.args[1];
            else if (nd_match_funcapp(eqitems[e]->data.function.args[1], &fn, &ord, &arg)) val = eqitems[e]->data.function.args[0];
            if (!val) continue;
            for (size_t k = 0; k < nfun; k++) if (fnames[k] == fn) {
                int m = maxorder[k] < 1 ? 1 : maxorder[k];
                double pt, v;
                if (!nd_eval_to_double((Expr*)arg, o->spec, &pt) || !nd_eval_to_double(val, o->spec, &v)) break;
                if (ord < m) { D.Y0[base[k] + (size_t)ord] = v; D.y0_given[base[k] + (size_t)ord] = true; }
                else if (ord == m && maxorder[k] >= 1) D.Yp0[base[k] + (size_t)m - 1] = v;
                if (!t0set) { D.t0 = pt; t0set = true; }
                break;
            }
        }
    }
    /* monitors in the DAE's own symbols */
    Expr* ms = NULL; Expr* me = NULL;
    NdOpts oc = *o;
    if (o->step_monitor) { ms = nd_subst_struct(o->step_monitor, lits, subs, nl); oc.step_monitor = ms; }
    if (o->eval_monitor) { me = nd_subst_struct(o->eval_monitor, lits, subs, nl); oc.eval_monitor = me; }
    D.nfun = nreq; D.fun_names = fnames; D.fun_state0 = base; D.fun_applied = applied;
    result = nd_dae_solve(&D, &oc, nd_head());
    expr_free(ms); expr_free(me);
out:
    for (size_t i = 0; i < nl; i++) { expr_free(lits[i]); expr_free(subs[i]); }
    free(lits); free(subs); free(is_top); free(is_alg);
    nd_dae_problem_free(&D);
    free(base);
    return result;
}

/* Does the top-derivative coefficient still contain P (the equation is not
 * linear in its highest derivative: y'^2 + y^2 == 1)? */
static bool nd_contains_symbol(const Expr* e, const char* name) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (nd_contains_symbol(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nd_contains_symbol(e->data.function.args[i], name)) return true;
    return false;
}

/* An equation nonlinear in its highest derivative u^(m): Solve it for u^(m);
 * every branch real at the initial point is its own explicit problem, and
 * NDSolve returns one solution per branch (y'^2 + y^2 == 1, y[0] == 0 gives
 * y' = -Sqrt[1 - y^2] and y' = Sqrt[1 - y^2]).  Returns the joined result,
 * NULL to fall back to the differential-algebraic solver (no closed form,
 * NDSolve::ntdvdae), or sets *fail when no branch is real at the start. */
static Expr* nd_implicit_branches(Expr* res, Expr** eqitems, size_t neq, size_t e_imp,
                                  const bool* is_ode, Expr* topLit, Expr* Rfull, bool* fail) {
    *fail = false;
    Expr* sol = eval_and_free(nd_call2(SYM_Solve, nd_call2(SYM_Equal, expr_copy(Rfull), expr_new_integer(0)),
                                       expr_copy(topLit)));
    bool ok = head_is(sol, SYM_List) && sol->data.function.arg_count >= 1;
    for (size_t i = 0; ok && i < sol->data.function.arg_count; i++) {
        Expr* b = sol->data.function.args[i];
        if (!head_is(b, SYM_List) || b->data.function.arg_count != 1
            || !head_is(b->data.function.args[0], SYM_Rule)) ok = false;
    }
    if (!ok) { expr_free(sol); return NULL; }
    /* the plain initial values as rules u^(j)[x] -> v, x -> x0 */
    size_t nic = 0;
    Expr** ics = malloc(sizeof(Expr*) * (neq + 1));
    const Expr* xa = topLit->data.function.args[0];
    for (size_t e = 0; e < neq; e++) {
        if (is_ode[e] || !head_is(eqitems[e], SYM_Equal)) continue;
        const char* fn; int ord; const Expr* arg;
        Expr* l = eqitems[e]->data.function.args[0]; Expr* r = eqitems[e]->data.function.args[1];
        if (!nd_match_funcapp(l, &fn, &ord, &arg)) { Expr* t = l; l = r; r = t; }
        if (!nd_match_funcapp(l, &fn, &ord, &arg)) continue;
        if (nic == 0) ics[nic++] = nd_call2(SYM_Rule, expr_copy((Expr*)xa), expr_copy((Expr*)arg));
        ics[nic++] = nd_call2(SYM_Rule, nd_make_funcapp(fn, ord, xa->data.symbol.name), expr_copy(r));
    }
    Expr* icl = expr_new_function(expr_new_symbol(SYM_List), ics, nic);
    free(ics);
    size_t nb = sol->data.function.arg_count, nres = 0;
    Expr** outs = malloc(sizeof(Expr*) * nb);
    Expr* eqs = res->data.function.args[0];
    for (size_t i = 0; i < nb; i++) {
        Expr* bval = sol->data.function.args[i]->data.function.args[0]->data.function.args[1];
        /* real and finite at the initial point?  The rule order matters: the
         * derivative literals first, then x -> x0. */
        Expr* at = eval_and_free(nd_call2(SYM_ReplaceAll, expr_copy(bval), expr_copy(icl)));
        Expr* nv = at ? numericalize(at, numeric_machine_spec()) : NULL;
        double v;
        bool real = nv && nd_to_double(nv, &v) && isfinite(v);
        expr_free(at); expr_free(nv);
        if (!real) continue;
        /* the call with equation e_imp replaced by topLit == branch */
        size_t ne = head_is(eqs, SYM_List) ? eqs->data.function.arg_count : 1;
        Expr** el = malloc(sizeof(Expr*) * ne);
        for (size_t j = 0; j < ne; j++) {
            Expr* it = head_is(eqs, SYM_List) ? eqs->data.function.args[j] : eqs;
            el[j] = (it == eqitems[e_imp]) ? nd_call2(SYM_Equal, expr_copy(topLit), expr_copy(bval))
                                           : expr_copy(it);
        }
        size_t argc = res->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * argc);
        a[0] = expr_new_function(expr_new_symbol(SYM_List), el, ne);
        free(el);
        for (size_t j = 1; j < argc; j++) a[j] = expr_copy(res->data.function.args[j]);
        Expr* r1 = eval_and_free(expr_new_function(expr_new_symbol(intern_symbol("NDSolve")), a, argc));
        free(a);
        if (head_is(r1, SYM_List) && r1->data.function.arg_count >= 1 && head_is(r1->data.function.args[0], SYM_List))
            for (size_t j = 0; j < r1->data.function.arg_count; j++) {
                outs = realloc(outs, sizeof(Expr*) * (nres + 1));
                outs[nres++] = expr_copy(r1->data.function.args[j]);
            }
        expr_free(r1);
    }
    expr_free(icl); expr_free(sol);
    if (nres == 0) { free(outs); *fail = true; return NULL; }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), outs, nres);
    free(outs);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Delay equations: the delayed terms u^(j)[t - tau] of the equations   *
 * ------------------------------------------------------------------ */
typedef struct {
    Expr*  lit;      /* the term as it appears (owned)          */
    size_t k;        /* unknown                                 */
    int    j;        /* derivative order                        */
    double tau;
} NdDelayLit;

/* Collect every application of an unknown at an argument other than x.
 * Returns false (after NDSolve::cdelay) for a delay that is not a positive
 * constant (y[t/2], y[t - y[t]]). */
static bool nd_collect_delays(const Expr* e, const char** fnames, size_t nfun, const char* xvar,
                              NdDelayLit** out, size_t* n) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    const char* fn; int ord; const Expr* arg;
    if (nd_match_funcapp(e, &fn, &ord, &arg)) {
        for (size_t k = 0; k < nfun; k++) if (fn == fnames[k]) {
            if (arg->type == EXPR_SYMBOL && arg->data.symbol.name == xvar) return true;
            if (!nd_contains_symbol(arg, xvar)) return true;   /* u[0] in an equation */
            Expr* tau = eval_and_free(nd_call1(SYM_Expand, nd_call2(SYM_Subtract,
                            expr_new_symbol(xvar), expr_copy((Expr*)arg))));
            double tv;
            bool ok = tau && !nd_contains_symbol(tau, xvar)
                   && nd_eval_to_double(tau, numeric_machine_spec(), &tv) && tv > 0.0;
            expr_free(tau);
            if (!ok) {
                mth_message(nd_head(), "cdelay", "The method currently implemented for delay "
                            "differential equations does not support delays that depend directly "
                            "on the time variable or dependent variables.");
                return false;
            }
            for (size_t i = 0; i < *n; i++) if (expr_eq((*out)[i].lit, e)) return true;
            *out = realloc(*out, sizeof(NdDelayLit) * (*n + 1));
            (*out)[*n].lit = expr_copy((Expr*)e); (*out)[*n].k = k; (*out)[*n].j = ord; (*out)[*n].tau = tv;
            (*n)++;
            return true;
        }
    }
    if (!nd_collect_delays(e->data.function.head, fnames, nfun, xvar, out, n)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!nd_collect_delays(e->data.function.args[i], fnames, nfun, xvar, out, n)) return false;
    return true;
}

/* A history condition u[x /; cond] == phi: the unknown's index and phi. */
static bool nd_history_condition(const Expr* c, const char** fnames, size_t nfun, const char* xvar,
                                 size_t* k, Expr** phi) {
    if (!head_is((Expr*)c, SYM_Equal) || c->data.function.arg_count != 2) return false;
    for (int side = 0; side < 2; side++) {
        const Expr* fa = c->data.function.args[side];
        const char* fn; int ord; const Expr* arg;
        if (!nd_match_funcapp(fa, &fn, &ord, &arg) || ord != 0) continue;
        if (!head_is((Expr*)arg, SYM_Condition) || arg->data.function.arg_count != 2) continue;
        const Expr* v = arg->data.function.args[0];
        if (v->type != EXPR_SYMBOL || v->data.symbol.name != xvar) continue;
        for (size_t q = 0; q < nfun; q++) if (fnames[q] == fn) {
            *k = q; *phi = c->data.function.args[1 - side];
            return true;
        }
    }
    return false;
}

/* The conditions of a two-point BVP as residuals in y(a), y(b) symbols:
 * every f^(j)[p] with p = a (or b) becomes NDSolve`ya<i> (NDSolve`yb<i>), i the
 * reduced state index.  False for a condition at an interior point. */
static Expr* nd_bc_subst(const Expr* e, const char** fnames, size_t nfun, const size_t* base,
                         const int* maxorder, double a, double b, Expr** ya, Expr** yb, bool* ok) {
    const char* fn; int ord; const Expr* arg;
    if (nd_match_funcapp(e, &fn, &ord, &arg)) {
        for (size_t k = 0; k < nfun; k++) if (fnames[k] == fn) {
            double p;
            if (ord >= maxorder[k] || !nd_eval_to_double((Expr*)arg, numeric_machine_spec(), &p)) { *ok = false; return expr_copy((Expr*)e); }
            double sc = 1e-12 * (1.0 + fmax(fabs(a), fabs(b)));
            if (fabs(p - a) <= sc) return expr_copy(ya[base[k] + (size_t)ord]);
            if (fabs(p - b) <= sc) return expr_copy(yb[base[k] + (size_t)ord]);
            *ok = false; return expr_copy((Expr*)e);
        }
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    Expr* h = nd_bc_subst(e->data.function.head, fnames, nfun, base, maxorder, a, b, ya, yb, ok);
    size_t na = e->data.function.arg_count;
    Expr** as = malloc(sizeof(Expr*) * (na ? na : 1));
    for (size_t i = 0; i < na; i++) as[i] = nd_bc_subst(e->data.function.args[i], fnames, nfun, base, maxorder, a, b, ya, yb, ok);
    Expr* r = expr_new_function(h, as, na);
    free(as);
    return r;
}

static Expr* nd_bvp_dispatch(NdProblem* P, NdOpts* o, int mode, Expr** eqitems, size_t neq,
                             const bool* is_ode, const char** fnames, size_t nfun, const size_t* base,
                             const int* maxorder, double a, double b) {
    size_t d = P->d;
    Expr** ya = malloc(sizeof(Expr*) * d); Expr** yb = malloc(sizeof(Expr*) * d);
    for (size_t i = 0; i < d; i++) {
        char buf[64];
        snprintf(buf, sizeof(buf), "NDSolve`ya%zu", i); ya[i] = expr_new_symbol(intern_symbol(buf));
        snprintf(buf, sizeof(buf), "NDSolve`yb%zu", i); yb[i] = expr_new_symbol(intern_symbol(buf));
    }
    Expr** bc = malloc(sizeof(Expr*) * (neq ? neq : 1));
    size_t nbc = 0; bool ok = true;
    for (size_t e = 0; e < neq && ok; e++) {
        if (is_ode[e]) continue;
        if (!head_is(eqitems[e], SYM_Equal) || eqitems[e]->data.function.arg_count != 2) { ok = false; break; }
        Expr* R = eval_and_free(nd_call2(SYM_Subtract, expr_copy(eqitems[e]->data.function.args[0]),
                                         expr_copy(eqitems[e]->data.function.args[1])));
        bc[nbc++] = eval_and_free(nd_bc_subst(R, fnames, nfun, base, maxorder, a, b, ya, yb, &ok));
        expr_free(R);
    }
    Expr* result = NULL;
    if (!ok) {
        if (mode != 4)
            nd_warn("bvpt", "the Chasing and Collocation methods take conditions at the two ends of the "
                            "interval only; use Method -> \"Shooting\"");
    } else {
        NdBvpConds C = { nbc, bc, ya, yb, a, b };
        NdSolution sol; nd_solution_init(&sol, d);
        P->t0 = a; P->tmin = a; P->tmax = b;
        /* Automatic (mode 4): quiet; a failure falls back to shooting */
        if (mode == 4) mth_msg_suppress_push();
        int rc = mode == 1 ? nd_bvp_chasing(P, o, &C, &sol, nd_head())
                           : nd_bvp_collocation(P, o, &C, &sol, nd_head());
        if (mode == 4) {
            mth_msg_suppress_pop();
            if (rc == 1) nd_warn("berr", "the boundary-value residual did not reach the precision goal; "
                                         "the returned solution may be inaccurate");
        }
        if (rc != 2 && !eval_unwind_pending()) result = nd_build_result(P, o, &sol);
        nd_solution_free(&sol);
    }
    for (size_t i = 0; i < nbc; i++) expr_free(bc[i]);
    for (size_t i = 0; i < d; i++) { expr_free(ya[i]); expr_free(yb[i]); }
    free(bc); free(ya); free(yb);
    return result;
}

static Expr* ndsolve_core(Expr* res, const char* forced_method) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    Expr** A = res->data.function.args;
    size_t argc = res->data.function.arg_count;

    /* ---- an elliptic PDE on a region, {x, y} \[Element] reg: finite elements ---- */
    if (fem_is_region_spec(A[2]) || (argc > 3 && fem_is_region_spec(A[3]))) return fem_ndsolve(res);  /* + time first (FEM) */

    /* ---- options (trailing) ---- */
    NdOpts o; nd_opts_default(&o);
    /* Default goals.  PrecisionGoal is Automatic (-> WorkingPrecision/2).  At
     * machine precision the default AccuracyGoal is MachinePrecision (a
     * ~15.95-digit absolute-error floor); at a higher WorkingPrecision it is
     * Automatic too (-> WorkingPrecision/2).  A fixed 1e-16 absolute floor
     * there would cap every small-valued solution at machine accuracy
     * whatever the working precision: a decaying solution (Airy Ai integrated
     * forward to x = 8, ~5e-8) kept only ~8 correct digits at
     * WorkingPrecision 50, and an unstable direction amplified the floor's
     * error.  NaN marks "not given", so an explicit AccuracyGoal -> ... (any
     * value, MachinePrecision included) still overrides either default. */
    o.acc_goal = NAN;
    size_t pos_end = argc;
    while (pos_end > 3 && nd_is_option(A[pos_end - 1])) pos_end--;
    /* allow exactly 3 positional args; options after */
    for (size_t i = 3; i < argc; i++) if (nd_is_option(A[i])) {
        if (!nd_valid_option(A[i])) return NULL;   /* precg / ioppf, unevaluated */
        nd_apply_option(A[i], &o);
    }
    bool acc_given = !isnan(o.acc_goal);
    if (!acc_given)
        o.acc_goal = o.wp_bits > 53 ? -1.0 : NUMERIC_MACHINE_PRECISION_DIGITS;
    /* "MethodOfLines" is a PDE controller, not a time-integration stepper — it
     * must not clobber a Method-> time-integration choice given alongside it. */
    if (forced_method && strcmp(forced_method, "MethodOfLines") != 0)
        o.method = intern_symbol(forced_method);
    if (nd_method_class(o.method) == ND_MC_UNKNOWN) {
        nd_bad_method(A, argc);
        return NULL;
    }

    /* ---- PDE?  Two or more independent-variable ranges {t,..},{x,..}[,{y,..}]
     * means a partial differential equation: hand off to the Method-of-Lines
     * front-end, which discretizes space into the ODE system solved below. ---- */
    {
        size_t nranges = 0;
        for (size_t i = 2; i < pos_end; i++) {
            const Expr* r = A[i];
            if (head_is((Expr*)r, SYM_List) && r->data.function.arg_count == 3
                && r->data.function.args[0]->type == EXPR_SYMBOL) nranges++;
        }
        if (nranges >= 2) return nd_mol_solve(res, &o, forced_method);
    }
    /* Method -> "FiniteElement" on {x, a, b}: the 1-D finite element method (fem1d.c) */
    if (fem1d_requested(A + 3, argc - 3) && head_is(A[2], SYM_List) && A[2]->data.function.arg_count == 3
        && A[2]->data.function.args[0]->type == EXPR_SYMBOL) {
        double xa, xb;
        if (nd_eval_to_double(A[2]->data.function.args[1], o.spec, &xa) && nd_eval_to_double(A[2]->data.function.args[2], o.spec, &xb)) {
            bool declined = true;
            Expr* r = fem1d_solve(A[0], A[1], NULL, A[2]->data.function.args[0]->data.symbol.name,
                                  xa < xb ? xa : xb, xa < xb ? xb : xa, A + 3, argc - 3, &declined);
            if (!declined) return r;
        }
    }

    /* ---- range {x, xmin, xmax} ---- */
    Expr* range = A[2];
    if (!head_is(range, SYM_List) || range->data.function.arg_count != 3) return NULL;
    if (range->data.function.args[0]->type != EXPR_SYMBOL) return NULL;
    const char* xvar = range->data.function.args[0]->data.symbol.name;
    double tmin, tmax;
    /* NDSolve#4: a non-numeric endpoint is NDSolve::ndnl (it was left
     * unevaluated without a word). */
    for (int ei = 1; ei <= 2; ei++) {
        double tv;
        if (nd_eval_to_double(range->data.function.args[ei], o.spec, &tv)) continue;
        char* es = expr_to_string(range->data.function.args[ei]);
        char* rs = expr_to_string(range);
        mth_message(nd_head(), "ndnl", "Endpoint %s in %s is not a real number.",
                    es ? es : "?", rs ? rs : "?");
        free(es); free(rs);
        return NULL;
    }
    if (!nd_eval_to_double(range->data.function.args[1], o.spec, &tmin)) return NULL;
    if (!nd_eval_to_double(range->data.function.args[2], o.spec, &tmax)) return NULL;
    /* {x, a, b} with a > b is the interval [b, a] (integrated backward from a
     * initial condition at its top); it was left unevaluated */
    bool range_rev = tmin > tmax;
    if (range_rev) { double sw = tmin; tmin = tmax; tmax = sw; }

    /* ---- dependent functions ---- */
    Expr* funcs = A[1];
    Expr** funcitems; size_t nfun; bool own_items = false;
    if (head_is(funcs, SYM_List)) {
        nfun = funcs->data.function.arg_count; funcitems = funcs->data.function.args;
    } else { nfun = 1; funcitems = malloc(sizeof(Expr*)); funcitems[0] = funcs; own_items = true; }
    if (nfun == 0) { if (own_items) free(funcitems); return NULL; }
    const char** fnames = malloc(sizeof(char*) * nfun);
    bool applied = false;
    for (size_t k = 0; k < nfun; k++) {
        Expr* it = funcitems[k];
        if (it->type == EXPR_SYMBOL) fnames[k] = it->data.symbol.name;
        else if (it->type == EXPR_FUNCTION && it->data.function.head->type == EXPR_SYMBOL
                 && it->data.function.arg_count == 1) {
            fnames[k] = it->data.function.head->data.symbol.name; applied = true;
        } else { free(fnames); if (own_items) free(funcitems); return NULL; }
    }
    if (own_items) free(funcitems);

    /* ---- normalize equations to a flat list ---- */
    Expr* eqns = A[0];
    Expr** eqall; size_t nall;
    if (head_is(eqns, SYM_List)) { nall = eqns->data.function.arg_count; eqall = eqns->data.function.args; }
    else { nall = 1; eqall = &eqns; }
    /* WhenEvent[...] items are events, not equations: set them aside (borrowed). */
    Expr** eqitems = malloc(sizeof(Expr*) * (nall ? nall : 1));
    Expr** evitems = malloc(sizeof(Expr*) * (nall ? nall : 1));
    size_t neq = 0, nev = 0;
    for (size_t e = 0; e < nall; e++) {
        if (nd_is_when_event(eqall[e])) evitems[nev++] = eqall[e];
        else eqitems[neq++] = eqall[e];
    }

    /* ---- unknowns the equations differentiate but the call does not list
     * (NDSolve[{x' == y, y' == -x, ...}, x, ...]): solved for with the rest
     * and not returned, as the reference does.  They used to be read as
     * unknown symbols in the right-hand side (NDSolve::nrnum) or their
     * conditions as boundary conditions. ---- */
    size_t nreq = nfun;
    {
        const char** extra = NULL; size_t ne = 0, ce = 0;
        for (size_t e = 0; e < neq; e++) nd_collect_unknowns(eqitems[e], &extra, &ne, &ce);
        for (size_t i = 0; i < ne; i++) {
            bool have = false;
            for (size_t k = 0; k < nfun && !have; k++) have = fnames[k] == extra[i];
            if (!have) { fnames = realloc(fnames, sizeof(char*) * (nfun + 1)); fnames[nfun++] = extra[i]; }
        }
        free(extra);
        /* algebraic unknowns of a DAE: g[x] with g undefined (y in
         * x'[t] == -x[t] + y[t], x[t] + y[t] == 1) */
        extra = NULL; ne = 0; ce = 0;
        for (size_t e = 0; e < neq; e++) nd_collect_alg_unknowns(eqitems[e], xvar, &extra, &ne, &ce);
        for (size_t i = 0; i < ne; i++) {
            bool have = false;
            for (size_t k = 0; k < nfun && !have; k++) have = fnames[k] == extra[i];
            if (!have) { fnames = realloc(fnames, sizeof(char*) * (nfun + 1)); fnames[nfun++] = extra[i]; }
        }
        free(extra);
    }

    /* ---- classify + orders ---- */
    int* maxorder = calloc(nfun, sizeof(int));
    bool* is_ode = calloc(neq, sizeof(bool));
    for (size_t e = 0; e < neq; e++) {
        bool hx = false;
        nd_scan(eqitems[e], fnames, nfun, xvar, maxorder, &hx);
        is_ode[e] = hx;
    }
    size_t d = 0;
    size_t* base = malloc(sizeof(size_t) * nfun);
    bool order_ok = true;
    for (size_t k = 0; k < nfun; k++) {
        base[k] = d;
        if (maxorder[k] < 1) order_ok = false;
        d += (size_t)(maxorder[k] < 1 ? 1 : maxorder[k]);
    }
    /* ---- differential-algebraic: an algebraic unknown (order 0), or the
     * IDA / IndexReduction method ---- */
    {
        bool any_ode = false;
        for (size_t k = 0; k < nfun; k++) if (maxorder[k] >= 1) any_ode = true;
        Expr* irv = nd_method_subopt(&o, "IndexReduction");
        bool ir = (o.method && strcmp(o.method, "IndexReduction") == 0)
               || (irv && !(irv->type == EXPR_SYMBOL && (irv->data.symbol.name == SYM_False
                                                         || irv->data.symbol.name == SYM_None)));
        bool dae_m = o.method && nd_method_class(o.method) == ND_MC_DAE;
        if (any_ode && d > 0 && (!order_ok || dae_m || ir)) {
            if (nev > 0) {
                nd_warn("daev", "WhenEvent is not supported for differential-algebraic equations");
                free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
                return NULL;
            }
            NdOpts od = o;
            if (dae_m) od.method = NULL;
            /* the reference's Automatic AccuracyGoal, WorkingPrecision/2: a
             * ~1e-16 absolute goal is below the rounding of the Newton
             * iteration on the algebraic components */
            if (!acc_given) od.acc_goal = -1.0;
            Expr* r = nd_solve_dae(&od, eqitems, neq, is_ode, fnames, nfun, nreq, maxorder, xvar,
                                   tmin, tmax, applied, ir);
            free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
            return r;
        }
    }
    if (!order_ok || d == 0) {
        free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
        nd_warn("nodeqs", "could not identify a well-posed ODE system");
        return NULL;
    }

    /* NDSolve#3: an initial value that is not a number (y[0] == a) is
     * NDSolve::ndinnt -- it was read as a missing condition, the problem
     * taken for a boundary-value one, and the shooting method "failed". */
    for (size_t e = 0; e < neq; e++) {
        if (is_ode[e] || !head_is(eqitems[e], SYM_Equal) || eqitems[e]->data.function.arg_count != 2)
            continue;
        const char* fn; int ord; const Expr* arg;
        Expr* val = NULL;
        if (nd_match_funcapp(eqitems[e]->data.function.args[0], &fn, &ord, &arg))
            val = eqitems[e]->data.function.args[1];
        else if (nd_match_funcapp(eqitems[e]->data.function.args[1], &fn, &ord, &arg))
            val = eqitems[e]->data.function.args[0];
        if (!val) continue;
        bool known = false;
        for (size_t k = 0; k < nfun; k++) if (fn == fnames[k]) known = true;
        double pt;
        if (!known || !nd_eval_to_double((Expr*)arg, o.spec, &pt)) continue;
        Expr* nq = eval_and_free(expr_new_function(expr_new_symbol(SYM_NumericQ),
                       (Expr*[]){ expr_copy(val) }, 1));
        bool numeric = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
        if (nq) expr_free(nq);
        bool listy = head_is(val, SYM_List);
        if (numeric || listy || nd_mentions_unknown(val, fnames, nfun)) continue;
        char* vs = expr_to_string(val);
        mth_message(nd_head(), "ndinnt", "Initial condition %s is not a number or a rectangular "
                    "array of numbers.", vs ? vs : "?");
        free(vs);
        free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
        return NULL;
    }

    /* ---- delay equations: delayed terms and history conditions ---- */
    NdDelayLit* dl = NULL; size_t ndl = 0;
    Expr** hist = NULL;           /* [nfun] history of each unknown (borrowed), or NULL */
    {
        bool okd = true;
        for (size_t e = 0; e < neq && okd; e++)
            if (is_ode[e]) okd = nd_collect_delays(eqitems[e], fnames, nfun, xvar, &dl, &ndl);
        if (!okd) {
            for (size_t i = 0; i < ndl; i++) expr_free(dl[i].lit);
            free(dl);
            free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
            return NULL;
        }
        if (ndl > 0) {
            hist = calloc(nfun, sizeof(Expr*));
            bool plain_only = true;
            for (size_t e = 0; e < neq; e++) {
                size_t k; Expr* phi;
                if (!is_ode[e] && nd_history_condition(eqitems[e], fnames, nfun, xvar, &k, &phi)) {
                    hist[k] = phi; plain_only = false;
                }
            }
            /* a plain u[t0] == c is the constant history c (NDSolve::ihist) */
            for (size_t e = 0; e < neq; e++) {
                if (is_ode[e] || !head_is(eqitems[e], SYM_Equal)) continue;
                const char* fn; int ord; const Expr* arg; Expr* val = NULL;
                if (nd_match_funcapp(eqitems[e]->data.function.args[0], &fn, &ord, &arg)) val = eqitems[e]->data.function.args[1];
                else if (nd_match_funcapp(eqitems[e]->data.function.args[1], &fn, &ord, &arg)) val = eqitems[e]->data.function.args[0];
                if (!val || ord != 0 || head_is((Expr*)arg, SYM_Condition)) continue;
                for (size_t k = 0; k < nfun; k++) if (fnames[k] == fn && !hist[k]) {
                    hist[k] = val;
                    char* as = expr_to_string((Expr*)arg);
                    mth_message(nd_head(), "ihist", "Conditions given at %s = %s will be interpreted "
                                "as initial history functions for %s /; %s <= %s.", xvar, as ? as : "?",
                                xvar, xvar, as ? as : "?");
                    free(as);
                }
            }
            (void)plain_only;
            bool all = true;
            for (size_t q = 0; q < ndl; q++) if (!hist[dl[q].k]) all = false;
            if (!all || range_rev) {
                if (range_rev) nd_warn("ndde", "delay equations are integrated forward only");
                else nd_warn("nohist", "a delayed unknown has no history function u[t /; t <= t0] == phi[t]");
                for (size_t i = 0; i < ndl; i++) expr_free(dl[i].lit);
                free(dl); free(hist);
                free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
                return NULL;
            }
#ifdef USE_MPFR
            if (numeric_spec_is_mpfr(o.spec)) {
                nd_warn("ndde", "delay equations are integrated at machine precision");
                o.spec = numeric_machine_spec(); o.wp_bits = 53;
                if (!acc_given) o.acc_goal = NUMERIC_MACHINE_PRECISION_DIGITS;
            }
#endif
        }
    }

    /* ---- NDSolve::ndnco: the conditions must number the total differential
     * order (y[0] == 1, y[0] == 2 for y' == y was read as a boundary-value
     * problem and failed with a shooting message) ---- */
    {
        size_t ncond = 0;
        for (size_t e = 0; e < neq; e++) if (!is_ode[e]) ncond++;
        if (ncond != d && ndl == 0) {
            mth_message(nd_head(), "ndnco", "The number of constraints (%zu) (initial conditions) "
                        "is not equal to the total differential order of the system plus the "
                        "number of discrete variables (%zu).", ncond, d);
            free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
            return NULL;
        }
    }

    /* ---- boundary-value problem?  Hand off to the shooting solver. ---- */
    /* Method -> "Shooting" (NDSolveBVP.m), "Chasing" or "Collocation"
     * (ndsolve_bvp.c, on the reduced problem built below); Automatic is
     * shooting, and collocation when shooting fails (an unstable direction
     * that no initial-value shot resolves). */
    int bvp_mode = 0;   /* 0 not a BVP, 1 chasing, 2 collocation, 4 Automatic (collocation, then shooting) */
    if (ndl == 0 && nd_is_bvp(eqitems, neq, is_ode, fnames, nfun, maxorder, o.spec)) {
        if (nev > 0) {
            nd_warn("bvev", "WhenEvent is not supported for boundary-value problems");
            free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
            return NULL;
        }
        bool chase = o.method && strcmp(o.method, "Chasing") == 0;
        bool colloc = o.method && strcmp(o.method, "Collocation") == 0;
        bool automatic = !o.method || nd_method_class(o.method) != ND_MC_BVP;
        if (chase) bvp_mode = 1;
        else if (colloc) bvp_mode = 2;
        else if (automatic && !numeric_spec_is_mpfr(o.spec)) {
            /* Automatic at machine precision: collocation (residual-controlled,
             * no unstable direction is ever integrated -- shooting y'' = 400 y
             * over [0, 10] returned 6e27 for a value of 1e-44, silently), and
             * shooting when the conditions are not at the two ends or the
             * collocation fails */
            bvp_mode = 4;
        } else {
            Expr* r = nd_solve_bvp(A, argc, eqitems, neq, is_ode, fnames, nfun, maxorder, &o);
            free(maxorder); free(is_ode); free(base); free(fnames); free(eqitems); free(evitems);
            return r;
        }
    }

    /* ---- reduced-state symbols + substitution pairs ---- */
    Expr** ysym = malloc(sizeof(Expr*) * d);
    const char** ysym_name = malloc(sizeof(char*) * d);
    Expr** lits = malloc(sizeof(Expr*) * d);   /* substitution literals  */
    Expr** subs = malloc(sizeof(Expr*) * d);   /* -> reduced-state syms   */
    for (size_t k = 0; k < nfun; k++) {
        int nk = maxorder[k];
        for (int m = 0; m < nk; m++) {
            size_t gi = base[k] + (size_t)m;
            char buf[64];
            snprintf(buf, sizeof(buf), "NDSolve`y%zu", gi);
            ysym_name[gi] = intern_symbol(buf);
            ysym[gi] = expr_new_symbol(ysym_name[gi]);
            lits[gi] = nd_make_funcapp(fnames[k], m, xvar);
            subs[gi] = expr_new_symbol(ysym_name[gi]);
        }
    }

    /* ---- the delayed terms' symbols z_m ---- */
    Expr** dlit = NULL; Expr** dsym = NULL;
    if (ndl > 0) {
        dlit = malloc(sizeof(Expr*) * ndl); dsym = malloc(sizeof(Expr*) * ndl);
        for (size_t i = 0; i < ndl; i++) {
            char buf[64];
            snprintf(buf, sizeof(buf), "NDSolve`z%zu", i);
            dlit[i] = dl[i].lit; dsym[i] = expr_new_symbol(intern_symbol(buf));
        }
    }

    /* ---- Block-localize x and the reduced-state symbols ---- */
    NdProblem P; memset(&P, 0, sizeof(P));
    P.d = d; P.spec = o.spec; P.tvar = xvar;
    P.eval_monitor = o.eval_monitor;
    P.nfun = nreq; P.fun_applied = applied;   /* only the requested ones are returned */
    P.fun_names = fnames;
    P.nfun_all = nfun;   /* rk hook: every unknown, for nd_rk_to_reduced */
    P.fun_state0 = malloc(sizeof(size_t) * nfun);
    for (size_t k = 0; k < nfun; k++) P.fun_state0[k] = base[k];
    P.ysym = ysym;
    P.bind_y = malloc(sizeof(NdBind) * d);
    nd_bind_snapshot(&P.bind_t, xvar);
    for (size_t i = 0; i < d; i++) nd_bind_snapshot(&P.bind_y[i], ysym_name[i]);

    /* ---- build reduced RHS f[] ---- */
    P.f = calloc(d, sizeof(Expr*));
    /* chain equations: f[base_k+m] = y_{base_k+m+1} for m < n_k-1 */
    for (size_t k = 0; k < nfun; k++)
        for (int m = 0; m + 1 < maxorder[k]; m++)
            P.f[base[k] + (size_t)m] = expr_copy(ysym[base[k] + (size_t)m + 1]);

    /* solve each ODE for its top derivative -> f[base_k + n_k - 1] */
    bool build_ok = true;
    bool implicit_done = false, implicit_dae = false;
    Expr* implicit_result = NULL;
    for (size_t e = 0; e < neq && build_ok; e++) {
        if (!is_ode[e]) continue;
        /* leading function = one whose derivative order is highest in this eqn */
        int* eo = calloc(nfun, sizeof(int)); bool hx = false;
        nd_scan(eqitems[e], fnames, nfun, xvar, eo, &hx);
        int besto = 0; size_t bestk = 0; bool found = false;
        for (size_t k = 0; k < nfun; k++) if (eo[k] > besto) { besto = eo[k]; bestk = k; found = true; }
        free(eo);
        if (!found || besto != maxorder[bestk]) { continue; }   /* not the top eqn */

        if (!head_is(eqitems[e], SYM_Equal) || eqitems[e]->data.function.arg_count != 2) {
            build_ok = false; break;
        }
        /* residual R = lhs - rhs */
        Expr* R = nd_call2(SYM_Subtract, expr_copy(eqitems[e]->data.function.args[0]),
                                         expr_copy(eqitems[e]->data.function.args[1]));
        Expr* R_keep = expr_copy(R);
        Expr* topLit = nd_make_funcapp(fnames[bestk], besto, xvar);
        Expr* Psym = expr_new_symbol("NDSolve`P");
        /* Rp = R with topLit -> P */
        Expr* Rp = nd_replace_all(R, &topLit, &Psym, 1);
        /* a = D[Rp, P] ; b = Rp|P=0 ; g = -b/a */
        Expr* dargs[2] = { expr_copy(Rp), expr_copy(Psym) };
        Expr* aE = eval_and_free(expr_new_function(expr_new_symbol(SYM_D), dargs, 2));
        Expr* zero = expr_new_integer(0);
        Expr* bE = nd_replace_all(expr_copy(Rp), &Psym, &zero, 1);
        expr_free(zero);
        if (nd_contains_symbol(aE, Psym->data.symbol.name)) {
            /* not linear in its highest derivative: explicit branches by
             * Solve, else the differential-algebraic solver */
            bool fail = false;
            Expr* br = nd_implicit_branches(res, eqitems, neq, e, is_ode, topLit, R_keep, &fail);
            expr_free(topLit); expr_free(Psym); expr_free(Rp); expr_free(aE); expr_free(bE); expr_free(R_keep);
            if (br || fail) {
                if (fail) nd_warn("ndnum", "no branch of the implicit equation is real at the initial point");
                implicit_result = br; implicit_done = true;
                build_ok = false; break;
            }
            nd_warn("ntdvdae", "Cannot solve to find an explicit formula for the derivatives. "
                    "NDSolve will try solving the system as differential-algebraic equations.");
            implicit_dae = true; build_ok = false; break;
        }
        expr_free(R_keep);
        Expr* inv[2] = { expr_copy(aE), expr_new_integer(-1) };
        Expr* invE = expr_new_function(expr_new_symbol(SYM_Power), inv, 2);
        Expr* g3[3] = { expr_new_integer(-1), expr_copy(bE), invE };
        Expr* g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), g3, 3));
        /* substitute state forms */
        Expr* gsub = nd_replace_all(g, lits, subs, d);
        if (ndl > 0) gsub = nd_replace_all(gsub, dlit, dsym, ndl);
        expr_free(P.f[base[bestk] + (size_t)maxorder[bestk] - 1]);
        P.f[base[bestk] + (size_t)maxorder[bestk] - 1] = gsub;
        /* R was consumed by nd_replace_all; do not free it again. */
        expr_free(topLit); expr_free(Psym); expr_free(Rp);
        expr_free(aE); expr_free(bE);
    }
    for (size_t i = 0; i < d; i++) if (!P.f[i]) build_ok = false;
    if (implicit_done || implicit_dae) {
        nd_bind_restore(&P.bind_t);
        for (size_t i = 0; i < P.d; i++) nd_bind_restore(&P.bind_y[i]);
        Expr* r = implicit_result;
        if (implicit_dae && !acc_given) o.acc_goal = -1.0;
        if (implicit_dae)
            r = nd_solve_dae(&o, eqitems, neq, is_ode, fnames, nfun, nreq, maxorder, xvar,
                             tmin, tmax, applied, false);
        for (size_t i = 0; i < d; i++) { expr_free(lits[i]); expr_free(subs[i]); }
        free(lits); free(subs); free(ysym_name);
        for (size_t i = 0; i < ndl; i++) { expr_free(dl[i].lit); expr_free(dsym[i]); }
        free(dl); free(dlit); free(dsym); free(hist);
        free(maxorder); free(is_ode); free(base); free(eqitems); free(evitems);
        nd_problem_free(&P);
        return r;
    }

    /* ---- a boundary-value method on the reduced problem ---- */
    if (bvp_mode && build_ok) {
        Expr* r = nd_bvp_dispatch(&P, &o, bvp_mode, eqitems, neq, is_ode, fnames, nfun, base,
                                  maxorder, tmin, tmax);
        nd_bind_restore(&P.bind_t);
        for (size_t i = 0; i < P.d; i++) nd_bind_restore(&P.bind_y[i]);
        if (!r && bvp_mode == 4 && !eval_unwind_pending())
            r = nd_solve_bvp(A, argc, eqitems, neq, is_ode, fnames, nfun, maxorder, &o);
        for (size_t i = 0; i < d; i++) { expr_free(lits[i]); expr_free(subs[i]); }
        free(lits); free(subs); free(ysym_name);
        free(dl); free(dlit); free(dsym); free(hist);
        free(maxorder); free(is_ode); free(base); free(eqitems); free(evitems);
        nd_problem_free(&P);
        return r;
    }

    /* ---- initial conditions -> Y0 (Y0im for complex ICs), t0 ---- */
    P.Y0 = calloc(d, sizeof(double));
    P.Y0_expr = calloc(d, sizeof(Expr*));
    P.y0_expr_n = d;
    P.tmin_expr = expr_copy(range->data.function.args[range_rev ? 2 : 1]);
    P.tmax_expr = expr_copy(range->data.function.args[range_rev ? 1 : 2]);
    double* Y0im = calloc(d, sizeof(double));
    bool* have_ic = calloc(d, sizeof(bool));
    double t0 = tmin; bool t0_set = false;
    for (size_t e = 0; e < neq; e++) {
        if (is_ode[e]) continue;
        if (!head_is(eqitems[e], SYM_Equal) || eqitems[e]->data.function.arg_count != 2) continue;
        Expr* s0 = eqitems[e]->data.function.args[0];
        Expr* s1 = eqitems[e]->data.function.args[1];
        const char* fn; int ord; const Expr* arg;
        Expr* fa = NULL; Expr* val = NULL;
        if (nd_match_funcapp(s0, &fn, &ord, &arg)) { fa = s0; val = s1; }
        else if (nd_match_funcapp(s1, &fn, &ord, &arg)) { fa = s1; val = s0; }
        if (!fa) continue;
        (void)fa;
        size_t k; bool fk = false;
        for (k = 0; k < nfun; k++) if (fn == fnames[k]) { fk = true; break; }
        if (!fk || ord >= maxorder[k]) continue;
        double pt;
        if (nd_eval_to_double((Expr*)arg, o.spec, &pt)) {
            t0 = pt; t0_set = true;
            expr_free(P.t0_expr); P.t0_expr = expr_copy((Expr*)arg);
        }
        double re, im = 0.0;
        if (nd_eval_to_double(val, o.spec, &re)) { /* real IC */ }
        else if (!nd_split_reim(val, o.spec, &re, &im)) continue;   /* complex IC */
        size_t gi = base[k] + (size_t)ord;
        P.Y0[gi] = re; Y0im[gi] = im; have_ic[gi] = true;
        expr_free(P.Y0_expr[gi]); P.Y0_expr[gi] = expr_copy(val);
    }
    (void)t0_set;
    if (ndl > 0) {
        /* the state at t0 not given by a condition is the history's (and its
         * derivatives'), and each delayed term reads the history's j-th
         * derivative before t0 */
        if (!t0_set) t0 = tmin;
        for (size_t k = 0; k < nfun; k++) {
            if (!hist[k]) continue;
            for (int m = 0; m < maxorder[k]; m++) {
                size_t gi = base[k] + (size_t)m;
                if (have_ic[gi]) continue;
                Expr* dh = eval_and_free(nd_call2(SYM_D, expr_copy(hist[k]),
                               nd_call2(SYM_List, expr_new_symbol(xvar), expr_new_integer(m))));
                Expr* at = nd_call2(SYM_ReplaceAll, dh, nd_call2(SYM_Rule, expr_new_symbol(xvar), expr_new_real(t0)));
                double v;
                if (nd_eval_to_double(at, o.spec, &v)) { P.Y0[gi] = v; have_ic[gi] = true; }
                expr_free(at);
            }
        }
        NdDelayTerm* terms = malloc(sizeof(NdDelayTerm) * ndl);
        for (size_t i = 0; i < ndl; i++) {
            size_t k = dl[i].k; int j = dl[i].j;
            terms[i].tau = dl[i].tau;
            terms[i].slope = j >= maxorder[k];
            terms[i].comp = base[k] + (size_t)(j >= maxorder[k] ? maxorder[k] - 1 : j);
            terms[i].hist = eval_and_free(nd_call2(SYM_D, expr_copy(hist[k]),
                                nd_call2(SYM_List, expr_new_symbol(xvar), expr_new_integer(j))));
        }
        P.delay = nd_delay_new(terms, ndl, xvar, t0, tmax);
        P.nextra = ndl;
        P.extra_sym = malloc(sizeof(Expr*) * ndl);
        P.bind_extra = malloc(sizeof(NdBind) * ndl);
        P.extra_val = calloc(ndl, sizeof(double));
        for (size_t i = 0; i < ndl; i++) {
            P.extra_sym[i] = expr_copy(dsym[i]);
            nd_bind_snapshot(&P.bind_extra[i], dsym[i]->data.symbol.name);
        }
        if (t0 > tmin) { nd_warn("ndde", "delay equations are integrated forward from the initial point"); build_ok = false; }
    }
    bool ic_ok = true;
    for (size_t i = 0; i < d; i++) if (!have_ic[i]) ic_ok = false;
    free(have_ic);
    P.t0 = t0; P.tmin = tmin; P.tmax = tmax;

    /* ---- complex-valued ODE: realify (split Re/Im, double the dimension) ----
     * Detected when any reduced RHS carries I or any IC is non-real.  The real
     * machinery (sampler, steppers, Hermite output) is then reused; the output
     * recombines the paired components into a complex value. */
    bool cplx = false;
    for (size_t i = 0; i < d; i++) if (Y0im[i] != 0.0) cplx = true;
    for (size_t i = 0; i < d && !cplx; i++) if (nd_has_imaginary(P.f[i])) cplx = true;
    if (cplx && build_ok && ic_ok) {
#ifdef USE_MPFR
        if (numeric_spec_is_mpfr(o.spec)) {
            nd_warn("cmplx", "complex-valued ODEs are integrated at machine precision");
            o.spec = numeric_machine_spec(); P.spec = o.spec;
        }
#endif
        double* Y0re = malloc(d * sizeof(double));
        memcpy(Y0re, P.Y0, d * sizeof(double));
        if (!nd_realify(&P, d, Y0re, Y0im)) build_ok = false;
        else P.realified = true;   /* [autoorder] the explicit driver reads it */
        free(Y0re);
    }
    free(Y0im);

    /* ---- events: WhenEvent[event, action] in terms of the reduced state ---- */
    bool ev_ok = true;
    if (nev > 0 && build_ok && ic_ok) {
        if (cplx) {
            nd_warn("cev", "WhenEvent is not supported for complex-valued ODEs");
            ev_ok = false;
        } else {
            /* u^(m)[x] -> reduced symbol (m below the order), and the top
             * derivative u^(n)[x] -> its right-hand side */
            size_t nsub = d + nfun;
            Expr** el = malloc(sizeof(Expr*) * nsub);
            Expr** es = malloc(sizeof(Expr*) * nsub);
            for (size_t i = 0; i < d; i++) { el[i] = lits[i]; es[i] = subs[i]; }
            for (size_t k = 0; k < nfun; k++) {
                el[d + k] = nd_make_funcapp(fnames[k], maxorder[k], xvar);
                es[d + k] = P.f[base[k] + (size_t)maxorder[k] - 1];
            }
            ev_ok = nd_events_build(&P, evitems, nev, el, es, nsub, fnames, base, maxorder, nfun);
            for (size_t k = 0; k < nfun; k++) expr_free(el[d + k]);
            free(el); free(es);
        }
    }

    /* ---- StepMonitor / EvaluationMonitor bodies see the state as u[t],
     * u'[t], ...: rewrite them (held, structurally) into the reduced state,
     * which the drivers bind before running them.  They used to see neither:
     * the compiled right-hand side binds nothing, so StepMonitor :> Sow[t]
     * sowed the symbol t and If[t > 0.5, Throw[t]] never fired. ---- */
    Expr* mon_step = NULL; Expr* mon_eval = NULL;
    if (build_ok && ic_ok && !cplx && (o.step_monitor || o.eval_monitor)) {
        size_t nsub = d + nfun;
        Expr** el = malloc(sizeof(Expr*) * nsub);
        Expr** es = malloc(sizeof(Expr*) * nsub);
        for (size_t i = 0; i < d; i++) { el[i] = lits[i]; es[i] = subs[i]; }
        for (size_t k = 0; k < nfun; k++) {
            el[d + k] = nd_make_funcapp(fnames[k], maxorder[k], xvar);
            es[d + k] = P.f[base[k] + (size_t)maxorder[k] - 1];
        }
        if (o.step_monitor) { mon_step = nd_subst_struct(o.step_monitor, el, es, nsub); o.step_monitor = mon_step; }
        if (o.eval_monitor) { mon_eval = nd_subst_struct(o.eval_monitor, el, es, nsub); o.eval_monitor = mon_eval; P.eval_monitor = mon_eval; }
        for (size_t k = 0; k < nfun; k++) expr_free(el[d + k]);
        free(el); free(es);
    }

    /* [discont] switching functions of the right-hand side become discrete
     * branch variables with events on their surfaces (ndsolve_discont.c) */
    if (build_ok && ic_ok && ev_ok && !cplx) nd_discont_setup(&P, &o);

    Expr* result = NULL;
    if (build_ok && ic_ok && ev_ok) {
        const NdStepper* S = nd_lookup_stepper(o.method);
        /* a BVP / controller method on an initial-value problem: the default stepper */
        if (!S) S = nd_default_stepper();
#ifdef USE_MPFR
        if (numeric_spec_is_mpfr(o.spec)) {
            /* Arbitrary-precision path: explicit (DOPRI5/RK4) or, for stiff
             * implicit/multistep methods, the MPFR variable-order BDF. */
            result = nd_solve_mpfr(&P, &o, S);
            nd_bind_restore(&P.bind_t);
            for (size_t i = 0; i < P.d; i++) nd_bind_restore(&P.bind_y[i]);
        } else
#endif
        {
        NdSolution sol; nd_solution_init(&sol, P.d);
        NdStatus st = nd_integrate(&P, S, &o, &sol);
        /* restore bindings before building the result (uses x, u symbolically) */
        nd_bind_restore(&P.bind_t);
        for (size_t i = 0; i < P.d; i++) nd_bind_restore(&P.bind_y[i]);
        if (st == ND_ERR_UNWIND || eval_unwind_pending()) {
            /* a Throw / Abort[] from a monitor, the right-hand side or an
             * event action: the parked sentinel is the call's value */
            nd_solution_free(&sol);
            goto nd_core_cleanup;
        }
        if (tc_deadline_passed() || mth_interrupt_pending()) {
            /* the loop left on a TimeConstrained deadline or Ctrl-C
             * (nd_poll_stop): no result -- building one evaluates, and the
             * evaluator's deadline jump from inside nd_build_result skipped
             * every free of the partial solution's tables */
            tc_note_deadline();
            nd_solution_free(&sol);
            goto nd_core_cleanup;
        }
        if (st == ND_ERR_MAXSTEPS) {
            /* NDSolve#2: ran out of the step budget before the endpoint --
             * NDSolve::mxst, as in the reference, naming the budget and the
             * point reached; the partial solution is returned.  (An accgl
             * "estimated error inf" said nothing about the cause.) */
            int64_t ms = o.max_steps > 0 ? o.max_steps : ND_AUTO_MAX_STEPS;
            double tl = sol.n > 0 ? sol.ts[sol.n - 1] : 0.0;
            mth_message(nd_head(), "mxst", "Maximum number of %lld steps reached at the point %s == %.17g.",
                        (long long)ms, P.tvar ? P.tvar : "x", tl);
        }
        /* NDSolve#6 / WhenEvent#4: a fixed step or an event restart can land
         * an ulp or two short of an endpoint (0.9999999999999999 for 1): the
         * domain then excluded its own end, and u[xmax] extrapolated with
         * InterpolatingFunction::dmval.  Snap such an end onto the endpoint. */
        if (st != ND_ERR_MAXSTEPS && st != ND_ERR_STEPSIZE && sol.n >= 2) {
            double* first = &sol.ts[0];
            double* last = &sol.ts[sol.n - 1];
            double lo = P.tmin, hi = P.tmax;
            if (*first > *last) { double* sw = first; first = last; last = sw; }
            if (*last != hi && fabs(*last - hi) <= 8.0 * DBL_EPSILON * fmax(1.0, fabs(hi))) *last = hi;
            if (*first != lo && fabs(*first - lo) <= 8.0 * DBL_EPSILON * fmax(1.0, fabs(lo))) *first = lo;
        }
        if (st == ND_ERR_MAXSTEPS) { /* reported above */ }
        else if (st == ND_ERR_STEPSIZE)
            mth_message(nd_head(), "ndsz", "At %s == %.17g, step size is effectively zero; "
                        "singularity or stiff system suspected.", P.tvar ? P.tvar : "x",
                        sol.n > 0 ? sol.ts[sol.n - 1] : 0.0);
        else if (st == ND_ERR_NONCONV) nd_warn("ndcf", "corrector failed to converge");
        else if (st == ND_ERR_SAMPLE)
            mth_message(nd_head(), "ndnum", "Encountered non-numerical value for a derivative at %s == %.17g.",
                        P.tvar ? P.tvar : "x", sol.n > 0 ? sol.ts[sol.n - 1] : P.t0);
        result = cplx ? nd_build_result_complex(&P, &o, &sol)
                      : nd_build_result(&P, &o, &sol);
        nd_solution_free(&sol);
        }
    } else {
        nd_bind_restore(&P.bind_t);
        for (size_t i = 0; i < P.d; i++) nd_bind_restore(&P.bind_y[i]);
        if (!ic_ok) nd_warn("underdet", "insufficient initial conditions to determine the solution");
    }

nd_core_cleanup:
    expr_free(mon_step); expr_free(mon_eval);
    for (size_t i = 0; i < ndl; i++) { expr_free(dl[i].lit); expr_free(dsym[i]); }
    free(dl); free(dlit); free(dsym); free(hist);
    for (size_t i = 0; i < d; i++) { expr_free(lits[i]); expr_free(subs[i]); }
    free(lits); free(subs); free(ysym_name);
    free(maxorder); free(is_ode); free(base); free(eqitems); free(evitems);
    nd_problem_free(&P);
    return result;   /* NULL leaves NDSolve[...] unevaluated */
}

/* ------------------------------------------------------------------ *
 *  Builtins                                                           *
 * ------------------------------------------------------------------ */
/* eqn1 && eqn2 && ... as the first argument is the list {eqn1, eqn2, ...}
 * (audit NDSolveValue#1): the same call with the List, or NULL. */
static Expr* nd_and_to_list(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    Expr* e = res->data.function.args[0];
    if (!head_is(e, SYM_And)) return NULL;
    size_t n = e->data.function.arg_count, argc = res->data.function.arg_count;
    Expr** el = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) el[i] = expr_copy(e->data.function.args[i]);
    Expr** a = malloc(argc * sizeof(Expr*));
    a[0] = expr_new_function(expr_new_symbol(SYM_List), el, n);
    free(el);
    for (size_t i = 1; i < argc; i++) a[i] = expr_copy(res->data.function.args[i]);
    Expr* call = expr_new_function(expr_copy(res->data.function.head), a, argc);
    free(a);
    return call;
}

/* A vector-valued unknown: y[x0] == {c1, ..., cn} with y one of the unknowns
 * (y'[x] == m.y[x], y[0] == {1, 0}). The core integrates scalar components, and
 * read the vector initial condition as a boundary condition (audit NDSolve#1:
 * NDSolve::bvfail). The rewrite below introduces components y$ndv1, ..., y$ndvn,
 * substitutes y -> Function[{t}, {y$ndv1[t], ...}] (so y'[x] and m.y[x] become
 * component lists and each vector equation threads into n scalar ones), solves
 * for the components, and answers y -> Function[{t}, {if1[t], ..., ifn[t]}]: y[1]
 * is the vector. $Failed when no unknown is vector-valued.
 * A vector right-hand side that Plus threaded too early -- m.y[t] + {Sin[t],
 * Cos[t]} evaluates to {m.y[t] + Sin[t], m.y[t] + Cos[t]}, a symbolic m.y[t]
 * being a scalar to Plus -- has, after the substitution, a length-n list as
 * its k-th element where a scalar is due: its k-th entry is the intended
 * component (fixr).  The equation used to be left unevaluated (nrnum).
 * A matrix- (or tensor-) valued unknown, Y[0] == IdentityMatrix[2], is the
 * same with Times @@ Dimensions components in row-major order (the layout
 * OrthogonalProjection's "Dimensions" -> {n, p} reads): Y is the reshaped
 * component array and each array equation threads element by element. */
static const char* ND_VECTOR_REWRITE =
    "Function[{eqs, spec, rest},"
    " Module[{vecs, sub, comps, neqs, nspec, sol, tt, i, fixr, thr},"
    "  vecs = DeleteDuplicates[Cases[Flatten[{eqs}], Equal[(f_Symbol)[_?NumericQ], v_List /; ArrayQ[v]] :> {f, Dimensions[v]}]];"
    "  vecs = Select[vecs, MemberQ[Flatten[{spec}], First[#]] &];"
    "  If[vecs === {}, $Failed,"
    "   comps = Table[Table[Symbol[ToString[vecs[[i, 1]]] <> \"$ndv\" <> ToString[k]], {k, Times @@ vecs[[i, 2]]}], {i, Length[vecs]}];"
    "   sub = Table[vecs[[i, 1]] -> (Function @@ {{tt}, ArrayReshape[Through[comps[[i]][tt]], vecs[[i, 2]]]}), {i, Length[vecs]}];"
    "   fixr = Function[{l, r}, If[ListQ[l] && ListQ[r] && Length[l] == Length[r],"
    "      MapIndexed[If[ListQ[#1] && Length[#1] == Length[l] && !ListQ[l[[First[#2]]]], #1[[First[#2]]], #1] &, r], r]];"
    "   thr = Function[{l, r}, If[ArrayDepth[l] > 1 && Dimensions[l] === Dimensions[r],"
    "      Thread[Equal[Flatten[l], Flatten[r]]], Thread[Equal[l, fixr[l, r]]]]];"
    "   neqs = Flatten[Map[If[Head[#] === Equal && ListQ[First[#]], thr[First[#], Last[#]], #] &, Flatten[{eqs /. sub}]]];"
    "   nspec = Flatten[{spec} /. Table[vecs[[i, 1]] -> comps[[i]], {i, Length[vecs]}]];"
    "   sol = Apply[NDSolve, Join[{neqs, nspec}, rest]];"
    "   If[!ListQ[sol], $Failed,"
    "    Map[Function[s, Join[DeleteCases[s, Rule[Alternatives @@ Flatten[comps], _]],"
    "       Table[vecs[[i, 1]] -> (Function @@ {{tt}, ArrayReshape[Through[(comps[[i]] /. s)[tt]], vecs[[i, 2]]]}), {i, Length[vecs]}]]], sol]]]]]";

/* Cheap structural screen: does some equation read f[number] == {...}? */
static bool nd_has_vector_ic(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Equal) && e->data.function.arg_count == 2) {
        const Expr* l = e->data.function.args[0];
        const Expr* r = e->data.function.args[1];
        return head_is((Expr*)r, SYM_List) && l->type == EXPR_FUNCTION &&
               l->data.function.head->type == EXPR_SYMBOL && l->data.function.arg_count == 1 &&
               expr_is_numeric_quantity(l->data.function.args[0]);
    }
    if (head_is((Expr*)e, SYM_List) || head_is((Expr*)e, SYM_And))
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (nd_has_vector_ic(e->data.function.args[i])) return true;
    return false;
}

static Expr* nd_vector_unknowns(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3 ||
        res->data.function.head->type != EXPR_SYMBOL ||
        res->data.function.head->data.symbol.name != intern_symbol("NDSolve") ||
        !nd_has_vector_ic(res->data.function.args[0])) return NULL;
    Expr* fn = parse_expression(ND_VECTOR_REWRITE);
    if (!fn) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** rest = malloc(sizeof(Expr*) * argc);
    for (size_t i = 2; i < argc; i++) rest[i - 2] = expr_copy(res->data.function.args[i]);
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rest, argc - 2);
    free(rest);
    Expr* call = expr_new_function(fn, (Expr*[]){ expr_copy(res->data.function.args[0]),
                                                   expr_copy(res->data.function.args[1]), rl }, 3);
    Expr* r = eval_and_free(call);
    if (r && r->type == EXPR_SYMBOL && r->data.symbol.name == intern_symbol("$Failed")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Method -> {"EventLocator", "Event" -> e, "Direction" -> d, "EventAction" :> a,
 * "Method" -> m}: the reference's event controller.  It is the WhenEvent
 * machinery (ndsolve_events.c) under another spelling, so the call is
 * rewritten into NDSolve[{eqns..., WhenEvent[c, a]}, ..., Method -> m] with
 * c = (e == 0) for Direction 0, (e > 0) for 1 (e rises through zero) and
 * (e < 0) for -1; the default action, and Throw[_, "StopIntegration"], is
 * "StopIntegration".  A list of events adds one WhenEvent each. */
static Expr* nd_event_locator(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 4) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    size_t mi = 0;
    for (size_t i = 3; i < argc; i++)
        if (nd_is_option(A[i]) && A[i]->data.function.args[0]->data.symbol.name == SYM_Method) mi = i;
    if (!mi) return NULL;
    Expr* mv = A[mi]->data.function.args[1];
    if (!head_is(mv, SYM_List) || mv->data.function.arg_count < 1
        || mv->data.function.args[0]->type != EXPR_STRING
        || strcmp(mv->data.function.args[0]->data.string, "EventLocator") != 0) return NULL;
    NdOpts tmp; nd_opts_default(&tmp); tmp.method_subopts = mv;
    Expr* ev = nd_method_subopt(&tmp, "Event");
    Expr* dir = nd_method_subopt(&tmp, "Direction");
    Expr* act = nd_method_subopt(&tmp, "EventAction");
    Expr* sub = nd_method_subopt(&tmp, "Method");
    if (!ev) return NULL;
    int d = 0;
    if (dir && dir->type == EXPR_INTEGER) d = dir->data.integer > 0 ? 1 : (dir->data.integer < 0 ? -1 : 0);
    Expr* action;
    if (!act || (head_is(act, intern_symbol("Throw")) && act->data.function.arg_count == 2
                 && act->data.function.args[1]->type == EXPR_STRING
                 && strcmp(act->data.function.args[1]->data.string, "StopIntegration") == 0))
        action = expr_new_string("StopIntegration");
    else action = expr_copy(act);
    size_t ne = head_is(ev, SYM_List) ? ev->data.function.arg_count : 1;
    Expr* eqs = A[0];
    size_t n0 = head_is(eqs, SYM_List) ? eqs->data.function.arg_count : 1;
    Expr** items = malloc(sizeof(Expr*) * (n0 + ne));
    for (size_t i = 0; i < n0; i++)
        items[i] = expr_copy(head_is(eqs, SYM_List) ? eqs->data.function.args[i] : eqs);
    for (size_t j = 0; j < ne; j++) {
        Expr* e = expr_copy(head_is(ev, SYM_List) ? ev->data.function.args[j] : ev);
        Expr* c = nd_call2(d == 0 ? SYM_Equal : (d > 0 ? SYM_Greater : SYM_Less), e, expr_new_integer(0));
        items[n0 + j] = nd_call2("WhenEvent", c, expr_copy(action));
    }
    expr_free(action);
    Expr** a = malloc(sizeof(Expr*) * argc);
    size_t na = 0;
    a[na++] = expr_new_function(expr_new_symbol(SYM_List), items, n0 + ne);
    free(items);
    for (size_t i = 1; i < argc; i++) {
        if (i == mi) {
            if (sub) a[na++] = nd_call2(SYM_Rule, expr_new_symbol(SYM_Method), expr_copy(sub));
            continue;
        }
        a[na++] = expr_copy(A[i]);
    }
    Expr* call = expr_new_function(expr_copy(res->data.function.head), a, na);
    free(a);
    return call;
}

/* DiscreteVariables -> {a, ...}: a discrete variable is constant between the
 * events that reset it (WhenEvent[c, a[t] -> v]).  It is a state with a' = 0,
 * so the call is rewritten with a'[x] == 0 added and the option dropped; its
 * InterpolatingFunction is piecewise constant with the jumps as repeated
 * abscissae. */
static Expr* nd_discrete_variables(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 4) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    const char* DV = intern_symbol("DiscreteVariables");
    size_t di = 0;
    for (size_t i = 3; i < argc; i++)
        if (nd_is_option(A[i]) && A[i]->data.function.args[0]->data.symbol.name == DV) di = i;
    if (!di || !head_is(A[2], SYM_List) || A[2]->data.function.arg_count != 3
        || A[2]->data.function.args[0]->type != EXPR_SYMBOL) return NULL;
    const char* xv = A[2]->data.function.args[0]->data.symbol.name;
    Expr* dv = A[di]->data.function.args[1];
    size_t nv = head_is(dv, SYM_List) ? dv->data.function.arg_count : 1;
    /* {} (the registered default) is no discrete variable: nothing to rewrite.
     * Dropping it and re-issuing the call looped when SetOptions stored it as
     * DiscreteVariables :> {} -- dispatch appended it again every time. */
    if (nv == 0) return NULL;
    Expr* eqs = A[0];
    size_t n0 = head_is(eqs, SYM_List) ? eqs->data.function.arg_count : 1;
    Expr** items = malloc(sizeof(Expr*) * (n0 + nv));
    for (size_t i = 0; i < n0; i++) items[i] = expr_copy(head_is(eqs, SYM_List) ? eqs->data.function.args[i] : eqs);
    size_t ni = n0;
    for (size_t j = 0; j < nv; j++) {
        Expr* v = head_is(dv, SYM_List) ? dv->data.function.args[j] : dv;
        if (head_is(v, SYM_Element) && v->data.function.arg_count == 2) v = v->data.function.args[0];
        if (v->type == EXPR_FUNCTION && v->data.function.arg_count == 1) v = v->data.function.head;
        if (v->type != EXPR_SYMBOL) { for (size_t i = 0; i < ni; i++) expr_free(items[i]); free(items); return NULL; }
        items[ni++] = nd_call2(SYM_Equal, nd_make_funcapp(v->data.symbol.name, 1, xv), expr_new_integer(0));
    }
    Expr** a = malloc(sizeof(Expr*) * argc);
    size_t na = 0;
    a[na++] = expr_new_function(expr_new_symbol(SYM_List), items, ni);
    free(items);
    for (size_t i = 1; i < argc; i++) if (i != di) a[na++] = expr_copy(A[i]);
    Expr* call = expr_new_function(expr_copy(res->data.function.head), a, na);
    free(a);
    return call;
}

Expr* builtin_ndsolve(Expr* res) {
    /* {a, b} == {c, d} is read as a == c && b == d (issue #161). */
    { Expr* te = equation_lists_call(res, 0, false); if (te) return te; }
    { Expr* l = nd_and_to_list(res); if (l) return l; }
    { Expr* v = nd_vector_unknowns(res); if (v) return v; }
    { Expr* l = nd_event_locator(res); if (l) return l; }
    { Expr* l = nd_discrete_variables(res); if (l) return l; }
    return ndsolve_core(res, NULL);
}

/* Every function the equations differentiate, Derivative[...][g][...] with g a
 * symbol, in order of first appearance (WhenEvent items are not equations). */
static void nd_collect_unknowns(const Expr* e, const char*** names, size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION || nd_is_when_event(e)) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_FUNCTION && h->data.function.arg_count == 1
        && h->data.function.args[0]->type == EXPR_SYMBOL
        && head_is((Expr*)h->data.function.head, SYM_Derivative)) {
        const char* g = h->data.function.args[0]->data.symbol.name;
        bool seen = false;
        for (size_t i = 0; i < *n && !seen; i++) seen = (*names)[i] == g;
        if (!seen) {
            if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *names = realloc(*names, sizeof(char*) * *cap); }
            (*names)[(*n)++] = g;
        }
    }
    nd_collect_unknowns(h, names, n, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nd_collect_unknowns(e->data.function.args[i], names, n, cap);
}

/* NDSolveValue[eqns, expr, {x, a, b}, ...]: solve as NDSolve does, for every
 * function the equations differentiate, and return expr with the solution
 * substituted (y -> InterpolatingFunction, so y gives the function, y[1] a
 * number, {y[1], y'[1]} a list).  Left unevaluated when NDSolve is. */
static Expr* builtin_ndsolvevalue(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    { Expr* l = nd_and_to_list(res); if (l) return l; }
    Expr** A = res->data.function.args;
    size_t argc = res->data.function.arg_count;
    const char** names = NULL; size_t n = 0, cap = 0;
    nd_collect_unknowns(A[0], &names, &n, &cap);
    if (n > 0 && head_is(A[2], SYM_List) && A[2]->data.function.arg_count == 3
        && A[2]->data.function.args[0]->type == EXPR_SYMBOL) {
        const char* xv = A[2]->data.function.args[0]->data.symbol.name;
        const Expr* eq = A[0];
        size_t ne = head_is((Expr*)eq, SYM_List) ? eq->data.function.arg_count : 1;
        for (size_t i = 0; i < ne; i++)
            nd_collect_alg_unknowns(head_is((Expr*)eq, SYM_List) ? eq->data.function.args[i] : eq,
                                    xv, &names, &n, &cap);
    }
    if (n == 0) {
        free(names);
        mth_message("NDSolveValue", "dvnf", "the equations contain no derivative of an unknown function");
        return NULL;
    }
    Expr** fs = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) fs[i] = expr_new_symbol(names[i]);
    free(names);
    Expr** args = malloc(sizeof(Expr*) * argc);
    args[0] = expr_copy(A[0]);
    args[1] = expr_new_function(expr_new_symbol(SYM_List), fs, n);
    free(fs);
    for (size_t i = 2; i < argc; i++) args[i] = expr_copy(A[i]);
    Expr* call = expr_new_function(expr_new_symbol(intern_symbol("NDSolve")), args, argc);
    free(args);
    g_nd_value_depth++;
    Expr* sol = eval_and_free(call);
    if (g_nd_value_depth > 0) g_nd_value_depth--;
    Expr* out = NULL;
    if (head_is(sol, SYM_List) && sol->data.function.arg_count >= 1
        && head_is(sol->data.function.args[0], SYM_List)) {
        if (sol->data.function.arg_count > 1)
            mth_message("NDSolveValue", "ndsvb", "There are multiple solution branches for the "
                        "equations, but NDSolveValue will return only one. Use NDSolve to get all "
                        "of the solution branches.");
        Expr* rules = expr_copy(sol->data.function.args[0]);
        out = eval_and_free(nd_call2(SYM_ReplaceAll, expr_copy(A[1]), rules));
    }
    expr_free(sol);
    return out;
}

/* ------------------------------------------------------------------ *
 *  ParametricNDSolve / ParametricNDSolveValue                         *
 *  (src/internal/NDSolveParametric.m, loaded on first use)            *
 * ------------------------------------------------------------------ */
static MthLazyLoad par_load;
static bool par_load_ok = false;

/* The parameter list: a List of symbols or {p, lo, hi} items. */
static bool nd_par_spec(const Expr* p) {
    if (!head_is((Expr*)p, SYM_List) || p->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < p->data.function.arg_count; i++) {
        const Expr* q = p->data.function.args[i];
        if (q->type == EXPR_SYMBOL) continue;
        if (head_is((Expr*)q, SYM_List) && q->data.function.arg_count >= 1
            && q->data.function.args[0]->type == EXPR_SYMBOL) continue;
        return false;
    }
    return true;
}

/* ParametricNDSolveValue[eqns, expr, ranges..., pars, opts] (value = true) or
 * ParametricNDSolve[eqns, u | {u, ...}, ranges..., pars, opts]. */
static Expr* nd_parametric(Expr* res, bool value) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 4) return NULL;
    Expr** A = res->data.function.args;
    size_t argc = res->data.function.arg_count, pe = argc;
    while (pe > 4 && nd_is_option(A[pe - 1])) pe--;
    if (!nd_par_spec(A[pe - 1])) return NULL;
    if (mathilda_lazy_due(&par_load)) {
        mth_msg_suppress_push();
        par_load_ok = mathilda_lazy_load_module(&par_load, "NDSolveParametric.m") != 0;
        mth_msg_suppress_pop();
    }
    if (!par_load_ok) {
        mth_message(value ? "ParametricNDSolveValue" : "ParametricNDSolve", "bvnf",
                    "cannot locate src/internal/NDSolveParametric.m");
        return NULL;
    }
    Expr** rg = malloc(sizeof(Expr*) * (pe - 3 ? pe - 3 : 1));
    for (size_t i = 2; i + 1 < pe; i++) rg[i - 2] = expr_copy(A[i]);
    Expr* ranges = expr_new_function(expr_new_symbol(SYM_List), rg, pe - 3);
    free(rg);
    Expr** op = malloc(sizeof(Expr*) * (argc - pe ? argc - pe : 1));
    for (size_t i = pe; i < argc; i++) op[i - pe] = expr_copy(A[i]);
    Expr* opts = expr_new_function(expr_new_symbol(SYM_List), op, argc - pe);
    free(op);
    const char* mk = intern_symbol("NDSolveParametric`Make");
    Expr* kind = expr_new_string("NDSolveValue");
    if (value) {
        Expr* call = expr_new_function(expr_new_symbol(mk), (Expr*[]){ kind, expr_copy(A[0]),
            expr_copy(A[1]), ranges, expr_copy(A[pe - 1]), opts }, 6);
        return eval_and_free(call);
    }
    /* ParametricNDSolve: one rule per requested function */
    const Expr* fl = A[1];
    size_t nf = head_is((Expr*)fl, SYM_List) ? fl->data.function.arg_count : 1;
    Expr** rules = malloc(sizeof(Expr*) * (nf ? nf : 1));
    for (size_t i = 0; i < nf; i++) {
        const Expr* f = head_is((Expr*)fl, SYM_List) ? fl->data.function.args[i] : fl;
        Expr* call = expr_new_function(expr_new_symbol(mk), (Expr*[]){ expr_copy(kind),
            expr_copy(A[0]), expr_copy((Expr*)f), expr_copy(ranges), expr_copy(A[pe - 1]),
            expr_copy(opts) }, 6);
        rules[i] = nd_call2(SYM_Rule, expr_copy((Expr*)f), eval_and_free(call));
    }
    expr_free(kind); expr_free(ranges); expr_free(opts);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rules, nf);
    free(rules);
    return out;
}
static Expr* builtin_parametricndsolvevalue(Expr* res) { return nd_parametric(res, true); }
static Expr* builtin_parametricndsolve(Expr* res) { return nd_parametric(res, false); }

/* One shared wrapper for every NDSolve`Method builtin: read the method from the
 * call's own head (the text after the backtick) and force it. */
static Expr* builtin_ndsolve_method(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* full = res->data.function.head->data.symbol.name;
    const char* tick = strrchr(full, '`');
    const char* method = tick ? tick + 1 : full;
    return ndsolve_core(res, method);
}

/* NDSolve`CompileStatistics[] -> {"Compiled" -> n, "Interpreted" -> m}: how
 * many machine-precision right-hand sides ran compiled and how many fell back
 * to the interpreter (the cliff) since the last reset;
 * NDSolve`CompileStatistics["Reset"] zeroes them. */
static Expr* builtin_ndsolve_compile_stats(Expr* res) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1
        && res->data.function.args[0]->type == EXPR_STRING
        && strcmp(res->data.function.args[0]->data.string, "Reset") == 0) {
        g_nd_rhs_compiled = g_nd_rhs_interpreted = 0;
    } else if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    Expr* r1 = nd_call2(SYM_Rule, expr_new_string("Compiled"), expr_new_integer(g_nd_rhs_compiled));
    Expr* r2 = nd_call2(SYM_Rule, expr_new_string("Interpreted"), expr_new_integer(g_nd_rhs_interpreted));
    return nd_call2(SYM_List, r1, r2);
}

void ndsolve_init(void) {
    nd_rk_init();   /* rk hook: coefficient and statistics builtins */
    OPT_MaxSteps         = intern_symbol("MaxSteps");
    OPT_MaxStepSize      = intern_symbol("MaxStepSize");
    OPT_MaxStepFraction  = intern_symbol("MaxStepFraction");
    OPT_StartingStepSize = intern_symbol("StartingStepSize");
    OPT_DependentVariables = intern_symbol("DependentVariables");

    symtab_add_builtin("NDSolve", builtin_ndsolve);
    { void nd_molvec_init(void); nd_molvec_init(); }   /* method of lines (molvec) */
    tc_register_unwind_counter(&g_nd_value_depth);
    symtab_get_def("NDSolve")->attributes |= ATTR_PROTECTED;

    /* Options[NDSolve] — defaults mirror nd_opts_default() (see
     * ndsolve_common.c): every value shown here is the resolved behavior when
     * the option is omitted. `Automatic` corresponds to the sentinel defaults
     * (NULL method, -1 goals/steps/order, 0 step sizes) the solver interprets
     * internally; MaxStepFraction is a concrete 1/10. */
    {
        struct { const char* lhs; Expr* rhs; } defs[] = {
            { SYM_Method,             expr_new_symbol(SYM_Automatic) },
            { SYM_WorkingPrecision,   expr_new_symbol(SYM_MachinePrecision) },
            { SYM_AccuracyGoal,       expr_new_symbol(SYM_Automatic) },
            { SYM_PrecisionGoal,      expr_new_symbol(SYM_Automatic) },
            { OPT_MaxSteps,           expr_new_symbol(SYM_Automatic) },
            { OPT_MaxStepSize,        expr_new_symbol(SYM_Automatic) },
            { OPT_MaxStepFraction,    expr_new_function(expr_new_symbol(SYM_Rational),
                                        (Expr*[]){ expr_new_integer(1), expr_new_integer(10) }, 2) },
            { OPT_StartingStepSize,   expr_new_symbol(SYM_Automatic) },
            { SYM_InterpolationOrder, expr_new_symbol(SYM_Automatic) },
            { SYM_StepMonitor,        expr_new_symbol(SYM_None) },
            { SYM_EvaluationMonitor,  expr_new_symbol(SYM_None) },
            { SYM_NormFunction,       expr_new_symbol(SYM_Automatic) },
            { OPT_DependentVariables, expr_new_symbol(SYM_Automatic) },
            { intern_symbol("DiscreteVariables"), expr_new_function(expr_new_symbol(SYM_List), NULL, 0) },
            { SYM_Compiled,           expr_new_symbol(SYM_Automatic) },   /* the method of lines reads it */
        };
        size_t nopt = sizeof(defs) / sizeof(defs[0]);
        Expr** rules = malloc(nopt * sizeof(Expr*));
        for (size_t i = 0; i < nopt; i++)
            rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_new_symbol(defs[i].lhs), defs[i].rhs }, 2);
        Expr* opts = expr_new_function(expr_new_symbol(SYM_List), rules, nopt);
        free(rules);
        symtab_set_options("NDSolve", opts);  /* takes ownership */
    }

    symtab_set_docstring("NDSolve",
        "NDSolve[eqns, u, {x, xmin, xmax}]\n"
        "\tsolves the ordinary differential equations eqns numerically for the\n"
        "\tfunction u over xmin <= x <= xmax, returning {{u -> "
        "InterpolatingFunction[...]}}.\n"
        "NDSolve[eqns, {u1, u2, ...}, {x, xmin, xmax}] solves a system.\n"
        "NDSolve[eqns, u[x], {x, xmin, xmax}] gives u[x] -> InterpolatingFunction[...][x].\n"
        "\tHigher-order equations (u''[x] == ...) are reduced to first order.\n"
        "\tConditions at two or more points (u[0] == 0, u'[1] == 0), or coupling\n"
        "\tvalues (u[0] + u'[0] == 1, u[0] == u[1]), pose a boundary-value\n"
        "\tproblem, solved by shooting with Newton's method.\n"
        "\tWhenEvent[event, action] items among eqns are events (see WhenEvent).\n"
        "NDSolve[eqns, u, {t, tmin, tmax}, {x, xmin, xmax}] solves a partial\n"
        "\tdifferential equation over a rectangular region by the method of lines,\n"
        "\tgiving a 2-D InterpolatingFunction applied as u[t, x].\n"
        "\tThe arguments are evaluated (equations may be held in a symbol).\n"
        "\tAt WorkingPrecision above machine precision the Automatic method is\n"
        "\ta Taylor-series integrator when the right-hand side is elementary.\n"
        "\tOptions: Method, WorkingPrecision, AccuracyGoal, PrecisionGoal,\n"
        "\tMaxSteps, MaxStepSize, MaxStepFraction, StartingStepSize,\n"
        "\tInterpolationOrder, StepMonitor, EvaluationMonitor.");

    symtab_add_builtin("NDSolveValue", builtin_ndsolvevalue);
    symtab_get_def("NDSolveValue")->attributes |= ATTR_PROTECTED;
    {
        Expr* nopts = symtab_get_options("NDSolve");
        if (nopts) symtab_set_options("NDSolveValue", expr_copy(nopts));
    }
    symtab_set_docstring("NDSolveValue",
        "NDSolveValue[eqns, expr, {x, xmin, xmax}]\n"
        "\tsolves the differential equations eqns numerically, as NDSolve does,\n"
        "\tfor every function they differentiate, and gives expr with the\n"
        "\tsolution substituted: NDSolveValue[eqns, y, ...] is the\n"
        "\tInterpolatingFunction, NDSolveValue[eqns, y[1], ...] a number,\n"
        "\tNDSolveValue[eqns, {y[1], y'[1]}, ...] a list.  PDE ranges\n"
        "\t{t, ...}, {x, ...} and every NDSolve option are accepted.");

    symtab_add_builtin("ParametricNDSolveValue", builtin_parametricndsolvevalue);
    symtab_get_def("ParametricNDSolveValue")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ParametricNDSolveValue",
        "ParametricNDSolveValue[eqns, expr, {t, tmin, tmax}, pars]\n"
        "\tgives a ParametricFunction pf with pf[v1, ...] the value of expr for\n"
        "\tthe solution of eqns with the parameters pars = {p1, ...} (or\n"
        "\t{{p1, lo, hi}, ...}) set to the numbers v1, ....  Derivative[..., 1, ...][pf]\n"
        "\tis the sensitivity d expr / d pj, from the forward variational equations.\n"
        "\tPDE ranges and every NDSolve option are accepted.");
    symtab_add_builtin("ParametricNDSolve", builtin_parametricndsolve);
    symtab_get_def("ParametricNDSolve")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ParametricNDSolve",
        "ParametricNDSolve[eqns, u, {t, tmin, tmax}, pars]\n"
        "\tgives {u -> pf} with pf[v1, ...] the InterpolatingFunction solving eqns\n"
        "\twith the parameters pars set to v1, ...; a list of functions gives one\n"
        "\trule each.  See ParametricNDSolveValue.");
    {
        Expr* nopts = symtab_get_options("NDSolve");
        if (nopts) {
            symtab_set_options("ParametricNDSolveValue", expr_copy(nopts));
            symtab_set_options("ParametricNDSolve", expr_copy(nopts));
        }
    }
    symtab_get_def("ParametricFunction")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ParametricFunction",
        "ParametricFunction[...] is the result of ParametricNDSolveValue: pf[v1, ...]\n"
        "\tsolves the equations at the parameter values v1, ....");

    /* WhenEvent[event, action]: an inert, held event specification read by
     * NDSolve (ndsolve_events.c). */
    symtab_get_def("WhenEvent")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("WhenEvent",
        "WhenEvent[event, action]\n"
        "\tgiven among the equations of NDSolve, runs action whenever event\n"
        "\toccurs during the integration.  event is lhs == rhs (a zero crossing\n"
        "\tin either direction), an inequality (fires when it becomes True), any\n"
        "\tother condition (fires when it becomes True), or a list of events.\n"
        "\tThe event time is located to the integrator's accuracy.  action is\n"
        "\t\"StopIntegration\" (the solution's domain ends at the event),\n"
        "\t\"RemoveEvent\", a state reset u'[t] -> expr or a list of resets\n"
        "\t(integration restarts from the event with the new state), any\n"
        "\texpression (evaluated at the event with t and the state bound, e.g.\n"
        "\tSow[t]), or a list of actions.  WhenEvent holds its arguments.");

    /* Register one builtin per stepper as NDSolve`Name. */
    char buf[64];
    for (size_t i = 0; i < nd_stepper_count(); i++) {
        const NdStepper* S = nd_stepper_at(i);
        snprintf(buf, sizeof(buf), "NDSolve`%s", S->name);
        symtab_add_builtin(buf, builtin_ndsolve_method);
        symtab_get_def(buf)->attributes |= ATTR_PROTECTED;
        symtab_set_docstring(buf, S->doc);
    }
    /* Wolfram-facing method-name aliases (resolved by nd_lookup_stepper). */
    static const char* const aliases[] = {
        "RungeKutta", "Dopri5", "Dop853"
    };
    for (size_t i = 0; i < sizeof(aliases)/sizeof(aliases[0]); i++) {
        snprintf(buf, sizeof(buf), "NDSolve`%s", aliases[i]);
        symtab_add_builtin(buf, builtin_ndsolve_method);
        symtab_get_def(buf)->attributes |= ATTR_PROTECTED;
        symtab_set_docstring(buf,
            "NDSolve`<method>[eqns, u, {x, xmin, xmax}] — solve forcing this "
            "time-integration method (see NDSolve).");
    }

    symtab_add_builtin("NDSolve`CompileStatistics", builtin_ndsolve_compile_stats);
    symtab_get_def("NDSolve`CompileStatistics")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NDSolve`CompileStatistics",
        "NDSolve`CompileStatistics[] gives {\"Compiled\" -> n, \"Interpreted\" -> m}: how many\n"
        "\tmachine-precision NDSolve right-hand sides ran compiled, and how many fell back to\n"
        "\tthe interpreter, since the last NDSolve`CompileStatistics[\"Reset\"].");
    nd_stiff_init();   /* [stiff] IRK coefficient builtins, Internal`NDSolveStatistics */
    nd_discont_init(); /* [discont] NDSolve`DiscontinuityStatistics */

    /* PDE controller: the Method-of-Lines spatial discretization. */
    symtab_add_builtin("NDSolve`MethodOfLines", builtin_ndsolve_method);
    symtab_get_def("NDSolve`MethodOfLines")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NDSolve`MethodOfLines",
        "NDSolve`MethodOfLines[eqns, u, {t, tmin, tmax}, {x, xmin, xmax}]\n"
        "\tsolves a partial differential equation by the method of lines: the\n"
        "\tspatial operator is discretized on a uniform grid (central finite\n"
        "\tdifferences) reducing the PDE to an ODE system integrated in time.\n"
        "\tThe grid resolution is set via Method -> {\"MethodOfLines\",\n"
        "\t\"SpatialDiscretization\" -> {\"TensorProductGrid\", \"MinPoints\" -> n}};\n"
        "\twithout MinPoints a 1-D grid is refined until it resolves the initial\n"
        "\tdata, up to \"MaxPoints\" (1537 at machine precision).");
}
