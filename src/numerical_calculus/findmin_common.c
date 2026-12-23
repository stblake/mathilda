/* findmin_common.c — shared local core: eval/grad/hessian, options, constraints, line search, Brent, Cholesky.
 * Split from the original findmin.c; shared declarations in
 * findmin_internal.h. Do not add cross-file helpers here without a
 * prototype in that header. */
#include "findmin_internal.h"
#include "../modular.h"
#include <stdint.h>
#include "message.h"   /* mth_msg_suppressed(): quiet internal probes */
#include "common.h"    /* comparison_chain_as_inequality */
#include "compile/autocompile.h"  /* MPFR programs for the WorkingPrecision path */
#include "numeric.h"
#include "print.h"     /* expr_to_string: FindMinimum::bdmtd */


/* ------------------------------------------------------------------ *
 *  Diagnostic helper                                                  *
 * ------------------------------------------------------------------ */

/* When true, fm_warn is a no-op. NMinimize sets it around its internal
 * local-solver calls so the penalty/line-search chatter that is expected
 * during global search does not reach the user (NMinimize reports feasibility
 * itself via its {Infinity, ...} result). */
bool g_fm_quiet = false;

/* Augmented-Lagrangian multipliers for the constrained local solver. When
 * g_fm_al_lambda is non-NULL and g_fm_al_gens matches the general-constraint
 * array currently being minimized, fm_eval_augmented / fm_eval_aug_gradient use
 * the PHR (Powell–Hestenes–Rockafellar) augmented-Lagrangian terms
 *   equality  h_k:  λ_k·h_k + μ·h_k²          (always active)
 *   ineq g_k≤0:      λ_k·g_k + μ·g_k²  if s>0, else −λ_k²/(4μ),  s = λ_k+2μ·g_k
 * instead of the pure quadratic penalty μ·(Σmax(0,g)²+Σh²). This lets a moderate
 * μ reach feasibility (multipliers absorb the active-constraint gradient) rather
 * than needing μ→∞, which is ill-conditioned and strands nonlinear equalities
 * (e.g. a bilinear pooling constraint). CRUCIAL invariant: with every λ_k == 0
 * the AL terms are algebraically identical to the quadratic penalty, so a solve
 * that never updates λ (g_fm_al_lambda == NULL, the historical path) is
 * bit-for-bit unchanged. The gens-pointer identity guard keeps a nested solver
 * call on a different constraint set from mis-indexing this array. */
const double* g_fm_al_lambda = NULL;
/* Objective scale of the augmented Lagrangian (with g_fm_al_lambda): the
 * penalty loop minimises s f + sum(lam c + mu c^2), s set from the size of
 * the objective's gradient at the start (fm_run_penalty). */
double g_fm_al_fscale = 1.0;
const FmGenCon* g_fm_al_gens = NULL;

void fm_warn(const char* fn, const char* tag, const char* fmt, ...) {
    /* Delegate to the funnel: it notes the firing (so an enclosing Check[] sees
     * it, which a raw fprintf here did not) then prints unless g_fm_quiet (the
     * NMinimize internal-solver mute) or Quiet[] is active.
     * Once a Throw / Abort from the objective or a monitor has been parked the
     * call is over -- its result becomes that sentinel -- and every solver
     * that then fails to evaluate would report cvmit / nlnum / lstol about a
     * search the user's own code stopped.  Say nothing. */
    if (eval_unwind_pending()) return;
    va_list ap;
    va_start(ap, fmt);
    mth_message_v(g_fm_quiet, fn, tag, fmt, ap);
    va_end(ap);
}

/* The MaxIterations diagnostic every local solver emits when its main loop
 * runs out of iterations before meeting AccuracyGoal / PrecisionGoal. Worded
 * as Mathematica's FindMinimum::cvmit. The best iterate is still returned; the
 * message is what keeps an unconverged answer from passing as a converged one.
 * Callers inside the augmented-Lagrangian wrapper skip it (the outer schedule's
 * feasibility check is authoritative there), and NMinimize's internal polish
 * runs under g_fm_quiet, so it never leaks from a global search. */
void fm_warn_maxit(const FmOpts* opts) {
    fm_warn(g_fm_name, "cvmit",
            "Failed to converge to the requested accuracy or precision within "
            "%lld iterations.", (long long)opts->max_iter);
}

/* ------------------------------------------------------------------ *
 *  Message text: Short-style skeletons                                *
 * ------------------------------------------------------------------ */

static void fm_sb_add(char** buf, size_t* len, size_t* cap, const char* s) {
    size_t k = strlen(s);
    if (*len + k + 1 > *cap) {
        size_t nc = (*cap ? 2 * *cap : 64);
        while (nc < *len + k + 1) nc *= 2;
        char* nb = (char*)realloc(*buf, nc);
        if (!nb) return;
        *buf = nb; *cap = nc;
    }
    memcpy(*buf + *len, s, k + 1);
    *len += k;
}

char* fm_short_string(const Expr* e, size_t budget) {
    char* s = expr_to_string((Expr*)e);
    if (!s || strlen(s) <= budget) return s;
    if (budget < 16) budget = 16;
    const char* sep = NULL;
    const char* open = "";
    const char* close = "";
    bool fn = e && e->type == EXPR_FUNCTION && e->data.function.arg_count >= 2;
    if (fn && head_is(e, SYM_Plus)) sep = " + ";
    else if (fn && head_is(e, SYM_Times)) sep = " ";
    else if (fn && head_is(e, SYM_List)) { sep = ", "; open = "{"; close = "}"; }
    if (sep) {
        size_t na = e->data.function.arg_count;
        char* a = fm_short_string(e->data.function.args[0], budget / 3);
        char* b = fm_short_string(e->data.function.args[na - 1], budget / 3);
        char cnt[32];
        snprintf(cnt, sizeof cnt, "<<%zu>>", na - 2);
        char* out = NULL; size_t len = 0, cap = 0;
        fm_sb_add(&out, &len, &cap, open);
        fm_sb_add(&out, &len, &cap, a ? a : "?");
        if (na > 2) { fm_sb_add(&out, &len, &cap, sep); fm_sb_add(&out, &len, &cap, cnt); }
        fm_sb_add(&out, &len, &cap, sep);
        fm_sb_add(&out, &len, &cap, b ? b : "?");
        fm_sb_add(&out, &len, &cap, close);
        free(a); free(b);
        if (out) { free(s); return out; }
    }
    /* anything else: the head of the text and a skeleton mark */
    size_t keep = budget;
    while (keep > 0 && (s[keep] & 0xC0) == 0x80) keep--;   /* UTF-8 boundary */
    s[keep] = '\0';
    char* out = NULL; size_t len = 0, cap = 0;
    fm_sb_add(&out, &len, &cap, s);
    fm_sb_add(&out, &len, &cap, "<<>>");
    free(s);
    return out;
}

Expr* fm_precw_lift(const char* head, const Expr* held, double digits,
                    const char* digits_text, bool* warned, const Expr* fn_text) {
    if (!held) return NULL;
    /* quietly: a held NIntegrate[.., {t, 0, x}] or the like complains about
     * its symbolic argument; the search evaluates it at numbers later */
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    unsigned long fired = mth_msg_fired_count();
    Expr* ev = eval_and_free(expr_copy((Expr*)held));
    mth_msg_fired_restore(fired);
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    if (!ev) return NULL;
    if (eval_is_inflight_unwind(ev) || !common_has_machine_real(ev)) {
        expr_free(ev);
        return NULL;
    }
    if (!*warned) {
        *warned = true;
        char* fs = fm_short_string(fn_text ? fn_text : ev, 400);
        fm_warn(head, "precw", "The precision of the argument function (%s) is less than "
                "WorkingPrecision (%s).", fs ? fs : "?", digits_text ? digits_text : "?");
        free(fs);
    }
    Expr* lifted = eval_and_free(expr_new_function(expr_new_symbol(SYM_SetPrecision),
                                 (Expr*[]){ ev, expr_new_real(digits) }, 2));
    return lifted;
}

bool fm_step_within_goals(const double* x, const double* d, const double* g, double fx,
                          size_t n, const FmOpts* opts) {
    double ta = pow(10.0, -opts->acc_goal_digits), tp = pow(10.0, -opts->prec_goal_digits);
    double lin = 0.0;
    for (size_t i = 0; i < n; i++) {
        double t = tp * fabs(x[i]);
        if (t < ta) t = ta;
        if (!(fabs(d[i]) <= t)) return false;
        lin += fabs(g[i]) * t;
    }
    /* ... and the gradient moves f by less than its goal across that box: a
     * short step that comes with a large gradient is a poor H on an
     * ill-conditioned problem, not convergence */
    double fg = tp * fabs(fx);
    if (fg < ta) fg = ta;
    return lin <= fg;
}

/* g_fm_name::lstol in the reference's words: the line search shrank the step
 * to the tolerance without a sufficient decrease.  `opts` gives the working
 * precision the text names (NULL: machine precision). */
void fm_warn_lstol(const FmOpts* opts) {
#ifdef USE_MPFR
    if (opts && opts->prec_mode == FM_PREC_MPFR) {
        double d = opts->wp_digits > 0.0 ? opts->wp_digits : numeric_bits_to_digits(opts->wp_bits);
        fm_warn(g_fm_name, "lstol", "The line search decreased the step size to within the "
                "tolerance specified by AccuracyGoal and PrecisionGoal but was unable to find a "
                "sufficient decrease in the function. You may need more than %.15g. digits of "
                "working precision to meet these tolerances.", d);
        return;
    }
#else
    (void)opts;
#endif
    fm_warn(g_fm_name, "lstol", "The line search decreased the step size to within the "
            "tolerance specified by AccuracyGoal and PrecisionGoal but was unable to find a "
            "sufficient decrease in the function. You may need more than MachinePrecision "
            "digits of working precision to meet these tolerances.");
}

/* The driver function name is captured by the outer call (FindMinimum vs
 * FindMaximum) and threaded through so all diagnostics carry the right
 * tag. */
const char* g_fm_name = "FindMinimum";

/* ------------------------------------------------------------------ *
 *  Numeric extraction / construction                                  *
 * ------------------------------------------------------------------ */

bool fm_expr_to_double_real(Expr* e, double* out) {
    if (!e) return false;
    int64_t rn, rd;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;    return true;
        case EXPR_REAL:    *out = e->data.real;               return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint);  return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        case EXPR_FUNCTION: {
            if (is_rational(e, &rn, &rd)) { *out = (double)rn / (double)rd; return true; }
            /* Tolerate Complex[a, eps] residues (numericalize occasionally
             * emits them when subtraction cancellation generates a tiny
             * imaginary part). */
            Expr* re_e;
            Expr* im_e;
            if (is_complex(e, &re_e, &im_e)) {
                double re_d, im_d;
                if (fm_expr_to_double_real(re_e, &re_d)
                    && fm_expr_to_double_real(im_e, &im_d)) {
                    double mag_re = fabs(re_d);
                    /* ... but not a value whose imaginary part dominates:
                     * Sqrt[-1.*^-24] = 1.*^-12 I is no residue, it is the
                     * objective leaving its real domain (audit FindMinimum#2
                     * walked Sqrt[x] to x = -1e-24 on it). */
                    if (fabs(im_d) <= 1e-12 * (1.0 + mag_re) && fabs(im_d) <= mag_re) {
                        *out = re_d;
                        return true;
                    }
                }
            }
            return false;
        }
        default: return false;
    }
}

/* ------------------------------------------------------------------ *
 *  Option parsing                                                     *
 * ------------------------------------------------------------------ */

static bool fm_is_known_option_name(const char* s) {
    return s == SYM_Method
        || s == SYM_WorkingPrecision
        || s == SYM_MaxIterations
        || s == SYM_AccuracyGoal
        || s == SYM_PrecisionGoal
        || s == SYM_Gradient
        || s == SYM_StepMonitor
        || s == SYM_EvaluationMonitor
        || s == SYM_Compiled
        || s == SYM_PerformanceGoal;
}

bool fm_is_option_arg(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* lhs = e->data.function.args[0];
    if (lhs->type != EXPR_SYMBOL) return false;
    return fm_is_known_option_name(lhs->data.symbol.name);
}

bool fm_parse_working_precision(Expr* val,
                                       FmPrecMode* mode, long* bits) {
    if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_MachinePrecision) {
        *mode = FM_PREC_MACHINE; *bits = 0; return true;
    }
    double digits = 0.0;
    int64_t rn, rd;
    if (val->type == EXPR_INTEGER)         digits = (double)val->data.integer;
    else if (val->type == EXPR_REAL)       digits = val->data.real;
    else if (is_rational(val, &rn, &rd))   digits = (double)rn / (double)rd;
    else return false;
    if (digits <= 0.0) return false;
#ifdef USE_MPFR
    if (digits <= NUMERIC_MACHINE_PRECISION_DIGITS) {
        *mode = FM_PREC_MACHINE; *bits = 0;
    } else {
        *mode = FM_PREC_MPFR;
        *bits = numeric_digits_to_bits(digits);
    }
    return true;
#else
    *mode = FM_PREC_MACHINE; *bits = 0; return true;
#endif
}

bool fm_parse_goal(Expr* val, double* digits_out) {
    /* {g1, g2}: the reference's pair of goals (the function value's and the
     * position's); the search stops on the looser of the two */
    if (head_is(val, SYM_List) && val->data.function.arg_count == 2) {
        double a, b;
        if (!fm_parse_goal(val->data.function.args[0], &a)
            || !fm_parse_goal(val->data.function.args[1], &b)) return false;
        if (a < 0.0 || b < 0.0) { *digits_out = a < 0.0 ? b : a; return true; }
        *digits_out = a < b ? a : b;
        return true;
    }
    if (val->type == EXPR_SYMBOL) {
        if (val->data.symbol.name == SYM_Automatic) { *digits_out = -1.0; return true; }
        if (val->data.symbol.name == SYM_Infinity)  { *digits_out = INFINITY; return true; }
        return false;
    }
    return fm_expr_to_double_real(val, digits_out);
}

static bool fm_apply_option_value(const char* name, Expr* rhs, FmOpts* opts);

/* Method -> {"name", "sub" -> v, ...} (rhs held).  The method name and every
 * sub-option value but "Hessian" are evaluated; "Hessian" stays held, an
 * expression in the variables evaluated per point (like Gradient).  Each
 * method takes the sub-options the reference documents for it:
 *   "QuasiNewton"       "StepMemory" -> m (limited-memory BFGS, m pairs),
 *                       "StepControl"
 *   "Newton"            "Hessian" -> h, "StepControl"
 *   "ConjugateGradient" "StepControl" -> "LineSearch" only (else ::scone),
 *                       "Method" -> "PolakRibiere"
 *   "Gradient"          "StepControl"
 * Any other sub-option is FindMinimum::moptx and the call stays unevaluated. */
static bool fm_apply_option_value(const char* name, Expr* rhs, FmOpts* opts);
static bool fm_apply_method_suboptions(Expr* rhs, FmOpts* opts) {
    Expr* mname = eval_and_free(expr_copy(rhs->data.function.args[0]));
    if (!mname) return false;
    bool ok = fm_apply_option_value(SYM_Method, mname, opts);
    const char* ms = mname->type == EXPR_STRING ? mname->data.string : "";
    FmMethod m = opts->method;
    const char* allowed =
        m == FM_METHOD_QUASINEWTON ? "{StepControl, StepMemory}" :
        m == FM_METHOD_NEWTON      ? "{Hessian, StepControl}" :
        m == FM_METHOD_CONJGRAD    ? "{Method, StepControl}" :
        m == FM_METHOD_GRADIENT    ? "{StepControl}" : "{}";
    for (size_t i = 1; ok && i < rhs->data.function.arg_count; i++) {
        Expr* r = rhs->data.function.args[i];
        bool is_rule = r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL
            && (r->data.function.head->data.symbol.name == SYM_Rule
                || r->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && r->data.function.arg_count == 2;
        const Expr* k = is_rule ? r->data.function.args[0] : NULL;
        const char* kn = !k ? NULL : k->type == EXPR_STRING ? k->data.string
                       : k->type == EXPR_SYMBOL ? k->data.symbol.name : NULL;
        Expr* held = is_rule ? r->data.function.args[1] : NULL;
        bool known = false;
        if (kn && strcmp(kn, "Hessian") == 0 && m == FM_METHOD_NEWTON) {
            known = true;
            opts->hessian = (held->type == EXPR_SYMBOL && held->data.symbol.name == SYM_Automatic)
                          ? NULL : held;
        } else if (kn && strcmp(kn, "StepMemory") == 0 && m == FM_METHOD_QUASINEWTON) {
            known = true;
            Expr* v = eval_and_free(expr_copy(held));
            if (v && v->type == EXPR_INTEGER && v->data.integer > 0 && v->data.integer <= 1000)
                opts->step_memory = (int)v->data.integer;
            else if (!(v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic)) {
                fm_warn(g_fm_name, "smem", "Value of the StepMemory method option should be "
                        "a positive integer.");
                ok = false;
            }
            expr_free(v);
        } else if (kn && strcmp(kn, "StepControl") == 0
                   && (m == FM_METHOD_QUASINEWTON || m == FM_METHOD_NEWTON
                       || m == FM_METHOD_CONJGRAD || m == FM_METHOD_GRADIENT)) {
            known = true;
            Expr* v = eval_and_free(expr_copy(held));
            if (v && v->type == EXPR_STRING && strcmp(v->data.string, "LineSearch") == 0)
                opts->step_control = FM_STEP_LINESEARCH;
            else if (v && v->type == EXPR_STRING && strcmp(v->data.string, "TrustRegion") == 0)
                opts->step_control = FM_STEP_TRUSTREGION;
            else if (v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None)
                opts->step_control = FM_STEP_NONE;
            else if (v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic)
                opts->step_control = FM_STEP_LINESEARCH;
            else {
                fm_warn(g_fm_name, "stepc", "Value of the StepControl method option should be "
                        "\"LineSearch\", \"TrustRegion\" or None.");
                ok = false;
            }
            expr_free(v);
            if (ok && opts->step_control != FM_STEP_LINESEARCH
                && (m == FM_METHOD_CONJGRAD || m == FM_METHOD_GRADIENT)) {
                fm_warn(g_fm_name, "scone", "The method you have chosen is only compatible "
                        "with StepControl -> LineSearch.");
                ok = false;
            }
        } else if (kn && strcmp(kn, "Method") == 0 && m == FM_METHOD_CONJGRAD) {
            known = true;
            Expr* v = eval_and_free(expr_copy(held));
            if (!(v && v->type == EXPR_STRING && strcmp(v->data.string, "PolakRibiere") == 0)
                && !(v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic)) {
                /* the only update implemented is Polak-Ribiere+ */
                fm_warn(g_fm_name, "nimpl", "the conjugate-gradient update \"PolakRibiere\" is "
                        "the one implemented; it is used.");
            }
            expr_free(v);
        }
        if (!known && ok) {
            fm_warn(g_fm_name, "moptx", "Method option %s in {%s, ...} is not one of %s.",
                    kn ? kn : "?", ms, allowed);
            ok = false;
        }
    }
    expr_free(mname);
    return ok;
}

bool fm_apply_option(Expr* rule, FmOpts* opts) {
    Expr* lhs = rule->data.function.args[0];
    Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;
    /* FindMinimum is HoldAll, so option values arrive unevaluated. The scalar
     * settings (Method, WorkingPrecision, MaxIterations, AccuracyGoal,
     * PrecisionGoal) are evaluated first, as Mathematica does -- otherwise
     * MaxIterations -> n inside a Table/Do/With arrived as the bare symbol n
     * and was rejected. Gradient and the monitors stay held: they are
     * expressions in the optimization variables, evaluated per point. */
    if (name == SYM_Gradient || name == SYM_StepMonitor || name == SYM_EvaluationMonitor)
        return fm_apply_option_value(name, rhs, opts);
    if (name == SYM_Method && rhs->type == EXPR_FUNCTION
        && rhs->data.function.head->type == EXPR_SYMBOL
        && rhs->data.function.head->data.symbol.name == SYM_List
        && rhs->data.function.arg_count >= 1)
        return fm_apply_method_suboptions(rhs, opts);
    Expr* val = eval_and_free(expr_copy(rhs));
    if (!val) return false;
    bool ok = fm_apply_option_value(name, val, opts);
    expr_free(val);
    return ok;
}

/* Apply one option whose value is already in final form (see fm_apply_option).
 * Every scalar setting is copied into opts; only the held Gradient / monitor
 * expressions are borrowed, from the caller's still-live rule. */
static bool fm_apply_option_value(const char* name, Expr* rhs, FmOpts* opts) {

    if (name == SYM_Compiled) {
        /* Compiled -> False: the objective and its derivatives are evaluated
         * by the interpreter only; True and Automatic compile when they can */
        if (rhs->type == EXPR_SYMBOL && (rhs->data.symbol.name == SYM_True
            || rhs->data.symbol.name == SYM_False || rhs->data.symbol.name == SYM_Automatic)) {
            opts->no_compile = rhs->data.symbol.name == SYM_False;
            return true;
        }
        fm_warn(g_fm_name, "badopt", "Compiled must be True, False or Automatic");
        return false;
    }
    if (name == SYM_PerformanceGoal) {
        /* accepted, as the reference's Options list it; the search is the
         * same for "Speed" and "Quality" */
        /* ...and $PerformanceGoal, the registered default (Options[FindMinimum]
         * has PerformanceGoal :> $PerformanceGoal, which stays unevaluated) */
        if (rhs->type == EXPR_STRING || (rhs->type == EXPR_SYMBOL
            && (rhs->data.symbol.name == SYM_Automatic || rhs->data.symbol.name == SYM_None
                || strcmp(rhs->data.symbol.name, "$PerformanceGoal") == 0)))
            return true;
        fm_warn(g_fm_name, "badopt", "PerformanceGoal must be \"Speed\", \"Quality\" or Automatic");
        return false;
    }
    if (name == SYM_Method) {
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) {
            opts->method = FM_METHOD_AUTOMATIC; return true;
        }
        if (rhs->type == EXPR_STRING) {
            const char* s = rhs->data.string;
            if (strcmp(s, "Automatic") == 0)         { opts->method = FM_METHOD_AUTOMATIC;    return true; }
            if (strcmp(s, "Brent") == 0)             { opts->method = FM_METHOD_BRENT;        return true; }
            if (strcmp(s, "QuasiNewton") == 0)       { opts->method = FM_METHOD_QUASINEWTON;  return true; }
            if (strcmp(s, "ConjugateGradient") == 0) { opts->method = FM_METHOD_CONJGRAD;     return true; }
            if (strcmp(s, "Newton") == 0)            { opts->method = FM_METHOD_NEWTON;       return true; }
            if (strcmp(s, "LBFGSB") == 0
             || strcmp(s, "LBFGS") == 0
             || strcmp(s, "LimitedMemoryBFGS") == 0) { opts->method = FM_METHOD_LBFGSB;       return true; }
            if (strcmp(s, "Powell") == 0
             || strcmp(s, "PrincipalAxis") == 0)      { opts->method = FM_METHOD_POWELL;       return true; }
            if (strcmp(s, "NelderMead") == 0)         { opts->method = FM_METHOD_NELDERMEAD;   return true; }
            if (strcmp(s, "TNC") == 0
             || strcmp(s, "TruncatedNewton") == 0)    { opts->method = FM_METHOD_TNC;          return true; }
            if (strcmp(s, "SLSQP") == 0
             || strcmp(s, "SequentialQuadraticProgramming") == 0) { opts->method = FM_METHOD_SLSQP; return true; }
            if (strcmp(s, "COBYLA") == 0)             { opts->method = FM_METHOD_COBYLA;      return true; }
            if (strcmp(s, "COBYQA") == 0)             { opts->method = FM_METHOD_COBYQA;      return true; }
            if (strcmp(s, "NewtonCG") == 0
             || strcmp(s, "Newton-CG") == 0)          { opts->method = FM_METHOD_NEWTONCG;    return true; }
            if (strcmp(s, "Dogleg") == 0
             || strcmp(s, "dogleg") == 0)             { opts->method = FM_METHOD_DOGLEG;      return true; }
            if (strcmp(s, "TrustNCG") == 0
             || strcmp(s, "trust-ncg") == 0
             || strcmp(s, "TrustRegionNewtonCG") == 0){ opts->method = FM_METHOD_TRUSTNCG;    return true; }
            if (strcmp(s, "TrustExact") == 0
             || strcmp(s, "trust-exact") == 0)        { opts->method = FM_METHOD_TRUSTEXACT;  return true; }
            if (strcmp(s, "Gradient") == 0
             || strcmp(s, "SteepestDescent") == 0)    { opts->method = FM_METHOD_GRADIENT;    return true; }
            if (strcmp(s, "TrustKrylov") == 0
             || strcmp(s, "trust-krylov") == 0)       { opts->method = FM_METHOD_TRUSTKRYLOV; return true; }
            if (strcmp(s, "LevenbergMarquardt") == 0
             || strcmp(s, "GaussNewton") == 0)        { opts->method = FM_METHOD_LM;          return true; }
            /* No interior-point code exists: "InteriorPoint" runs SQP, the
             * constrained method closest to it (it takes box and general
             * constraints directly and converges to the same KKT point). */
            if (strcmp(s, "InteriorPoint") == 0)  { opts->method = FM_METHOD_SLSQP;       return true; }
            if (strcmp(s, "LinearProgramming") == 0
             || strcmp(s, "QuadraticProgramming") == 0) {
                fm_warn(g_fm_name, "nimpl", "Method \"%s\" is not yet implemented", s);
                return false;
            }
        }
        {
            char* ms = expr_to_string(rhs);
            fm_warn(g_fm_name, "bdmtd", "Value of option Method -> %s is not Automatic, "
                    "\"Gradient\", \"ConjugateGradient\", \"InteriorPoint\", \"QuasiNewton\", "
                    "\"Newton\", \"LevenbergMarquardt\", \"PrincipalAxis\", \"Brent\", or one of "
                    "the additional methods \"LBFGSB\", \"TNC\", \"SLSQP\", \"COBYLA\", "
                    "\"COBYQA\", \"NelderMead\", \"NewtonCG\", \"Dogleg\", \"TrustNCG\", "
                    "\"TrustExact\", \"TrustKrylov\".", ms ? ms : "?");
            free(ms);
        }
        return false;
    }
    if (name == SYM_WorkingPrecision) {
        /* Automatic: the precision of the input, which a machine-number
         * objective's is (the reference runs it at machine precision) */
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) {
            opts->prec_mode = FM_PREC_MACHINE; opts->wp_bits = 0;
            return true;
        }
        if (!fm_parse_working_precision(rhs, &opts->prec_mode, &opts->wp_bits)) {
            fm_warn(g_fm_name, "badopt", "invalid WorkingPrecision value");
            return false;
        }
        double d;
        opts->wp_digits = fm_expr_to_double_real(rhs, &d) ? d : 0.0;
        return true;
    }
    if (name == SYM_MaxIterations) {
        if (rhs->type == EXPR_INTEGER && rhs->data.integer > 0) {
            opts->max_iter = rhs->data.integer;
            opts->max_iter_set = true;
            return true;
        }
        /* Infinity: no iteration limit -- the search stops on its goals or
         * when its line search can make no further progress. */
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Infinity) {
            opts->max_iter = INT64_MAX;
            opts->max_iter_set = true;
            return true;
        }
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic)
            return true;
        fm_warn(g_fm_name, "badopt", "MaxIterations must be a positive integer, Infinity or Automatic");
        return false;
    }
    if (name == SYM_AccuracyGoal || name == SYM_PrecisionGoal) {
        double* dst = (name == SYM_AccuracyGoal) ? &opts->acc_goal_digits
                                                 : &opts->prec_goal_digits;
        if (fm_parse_goal(rhs, dst)) return true;
        fm_warn(g_fm_name, "badopt", "%s must be a number, Automatic or Infinity",
                name == SYM_AccuracyGoal ? "AccuracyGoal" : "PrecisionGoal");
        return false;
    }
    if (name == SYM_Gradient) {
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) {
            opts->gradient = NULL; return true;
        }
        opts->gradient = rhs; /* borrowed; verified by caller */
        return true;
    }
    if (name == SYM_StepMonitor)       { opts->step_monitor = rhs; return true; }
    if (name == SYM_EvaluationMonitor) { opts->eval_monitor = rhs; return true; }
    return false;
}

/* ------------------------------------------------------------------ *
 *  Variable binding (Block semantics) — copied from findroot          *
 * ------------------------------------------------------------------ */

void fm_bind_snapshot(FmVarBind* b, const char* name) {
    b->name = name;
    /* Unwind-safe: a TimeConstrained timeout drains the frame. */
    b->token = mth_bind_push_name(name, MTH_BIND_ATTRS);
    b->valid = true;
}

static void fm_bind_set(FmVarBind* b, Expr* value) {
    SymbolDef* def = symtab_get_def(b->name);
    Rule* curr = def->own_values;
    while (curr) {
        Rule* next = curr->next;
        expr_free(curr->pattern);
        expr_free(curr->replacement);
        free(curr);
        curr = next;
    }
    def->own_values = NULL;
    Expr* sym = expr_new_symbol(b->name);
    symtab_add_own_value(b->name, sym, value);
    expr_free(sym);
}

/* Free any temp OwnValue we installed but DO NOT yet restore the saved
 * chain — leaves the symbol unbound (free) so that subsequent expression
 * construction can copy it without triggering OwnValue replacement. */
void fm_bind_clear_temp(FmVarBind* b) {
    if (!b->valid) return;
    SymbolDef* def = symtab_get_def(b->name);
    Rule* curr = def->own_values;
    while (curr) {
        Rule* next = curr->next;
        expr_free(curr->pattern);
        expr_free(curr->replacement);
        free(curr);
        curr = next;
    }
    def->own_values = NULL;
    eval_clock_bump();
}

void fm_bind_restore(FmVarBind* b) {
    if (!b->valid) return;
    mth_bind_pop(b->token);   /* frees the temporary value */
    b->valid = false;
    eval_clock_bump();
}

/* ------------------------------------------------------------------ *
 *  Evaluation helpers                                                 *
 * ------------------------------------------------------------------ */

/* Run a StepMonitor / EvaluationMonitor body.  It is a user callback: a
 * Throw or Abort[] it raises is parked (eval_callback) so it unwinds the
 * FindMinimum / NMinimize call -- dropped here, Catch[FindMinimum[...,
 * EvaluationMonitor :> Throw[t]]] returned the minimum instead of t.  Once one
 * is parked no further monitor runs. */
void fm_fire_monitor(Expr* monitor) {
    if (!monitor || eval_unwind_pending()) return;
    expr_free(eval_callback(monitor));
}

static NumericSpec fm_numeric_spec(const FmOpts* opts) {
    NumericSpec s;
#ifdef USE_MPFR
    if (opts->prec_mode == FM_PREC_MPFR) {
        s.mode = NUMERIC_MODE_MPFR;
        s.bits = opts->wp_bits;
        return s;
    }
#else
    (void)opts;
#endif
    return numeric_machine_spec();
}

/* Evaluate `f` with the variable bindings installed at `values[i]`, fire
 * EvaluationMonitor, and numericalize the result at the requested
 * precision so that Power[E, 1.0]-style residues collapse to numbers.
 * Returns NULL on failure; caller owns the return. */
typedef struct { const Expr* e; AutoCompiled* ac; size_t nargs; } FmMpfrProg;
static FmMpfrProg* g_fm_mp = NULL;
static size_t      g_fm_mp_n = 0, g_fm_mp_cap = 0;

size_t fm_mpfr_progs_mark(void) { return g_fm_mp_n; }

void fm_mpfr_progs_register(const Expr* e, AutoCompiled* ac, size_t nargs) {
    if (!e || !ac) return;
    if (g_fm_mp_n == g_fm_mp_cap) {
        size_t nc = g_fm_mp_cap ? 2 * g_fm_mp_cap : 32;
        FmMpfrProg* ne = (FmMpfrProg*)realloc(g_fm_mp, nc * sizeof(FmMpfrProg));
        if (!ne) return;
        g_fm_mp = ne; g_fm_mp_cap = nc;
    }
    g_fm_mp[g_fm_mp_n].e = e;
    g_fm_mp[g_fm_mp_n].ac = ac;
    g_fm_mp[g_fm_mp_n].nargs = nargs;
    g_fm_mp_n++;
}

void fm_mpfr_progs_release(size_t mark) {
    if (mark >= g_fm_mp_n) return;
    g_fm_mp_n = mark;
    if (g_fm_mp_n == 0) { free(g_fm_mp); g_fm_mp = NULL; g_fm_mp_cap = 0; }
}

/* The registered program for `e` (latest registration wins), or NULL. A linear
 * scan: a solve registers its objective and n gradient components, and each
 * lookup is dwarfed by the MPFR evaluation it replaces. */
#ifdef USE_MPFR   /* its only caller is the MPFR branch below */
static const AutoCompiled* fm_mpfr_prog_lookup(const Expr* e, size_t nargs) {
    for (size_t k = g_fm_mp_n; k > 0; k--)
        if (g_fm_mp[k - 1].e == e && g_fm_mp[k - 1].nargs == nargs) return g_fm_mp[k - 1].ac;
    return NULL;
}
#endif

Expr* fm_eval_with_bindings(Expr* f, FmVarBind* binds,
                                   Expr* const* values, size_t n,
                                   Expr* eval_monitor,
                                   NumericSpec spec) {
#ifdef USE_MPFR
    if (g_fm_mp_n && !eval_monitor && spec.mode == NUMERIC_MODE_MPFR) {
        const AutoCompiled* ac = fm_mpfr_prog_lookup(f, n);
        if (ac) {
            Expr* r = autocompiled_eval_mpfr(ac, (const Expr* const*)values);
            if (r) return r;
        }
    }
#endif
    /* A Throw / Abort already parked (by the objective or a monitor) ends the
     * search: evaluate nothing more, so the solvers fail fast and the parked
     * sentinel becomes the call's value. */
    if (eval_unwind_pending()) return NULL;
    for (size_t i = 0; i < n; i++) fm_bind_set(&binds[i], values[i]);
    eval_clock_bump();
    fm_fire_monitor(eval_monitor);
    if (eval_unwind_pending()) return NULL;
    /* Mute expected numeric-domain diagnostics (Power::infy from a 1/0 in a
     * gradient term on a non-differentiable ridge, Infinity::indet, ...): the
     * search evaluates the user function at many trial points and treats any
     * non-finite result as a bad point, so these messages are pure noise.
     * Matches the reference, which quiets NMinimize's internal evaluation. */
    arith_warnings_mute_push();
    Expr* raw = eval_and_free(expr_copy(f));
    arith_warnings_mute_pop();
    /* A Throw / Abort[] raised by the objective itself unwinds the call (it
     * was read as a non-numeric "bad point" and the search went on).  Parked
     * only now: eval_park_unwind is a no-op while arithmetic warnings are
     * muted. */
    if (raw && eval_is_inflight_unwind(raw)) {
        eval_park_unwind(raw);
        expr_free(raw);
        return NULL;
    }
    arith_warnings_mute_push();
    Expr* num = raw ? numericalize(raw, spec) : NULL;
    arith_warnings_mute_pop();
    expr_free(raw);
    return num;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  MPFR scalar-evaluation core                                        *
 * ------------------------------------------------------------------ *
 * The MPFR optimizer paths reuse `fm_eval_with_bindings` — which already
 * accepts any Expr* as a substitution — by handing it `expr_new_mpfr_copy(x)`
 * instead of `expr_new_real(x)`. The numericalize call inside that helper
 * then keeps the entire arithmetic chain at the requested precision. */

/* Extract a real-valued result from an evaluated MPFR expression into
 * `out`. Tolerates a tiny imaginary residue (within ~4 digits of the
 * working precision) to mirror the double-path's behaviour around
 * subtraction cancellation in Complex[] evaluations. */
static bool fm_mpfr_extract_real(Expr* res, long bits, mpfr_t out) {
    if (!res) return false;
    mpfr_t im;
    mpfr_init2(im, bits);
    bool inexact = false;
    bool ok = get_approx_mpfr(res, out, im, &inexact);
    if (ok && !mpfr_zero_p(im)) {
        mpfr_t abs_im, abs_re, thresh;
        mpfr_init2(abs_im, bits);
        mpfr_init2(abs_re, bits);
        mpfr_init2(thresh, bits);
        mpfr_abs(abs_im, im, MPFR_RNDN);
        mpfr_abs(abs_re, out, MPFR_RNDN);
        mpfr_add_ui(abs_re, abs_re, 1, MPFR_RNDN);
        long sub = (long)numeric_bits_to_digits(bits) - 4;
        if (sub < 1) sub = 1;
        mpfr_set_ui(thresh, 10, MPFR_RNDN);
        mpfr_pow_si(thresh, thresh, -sub, MPFR_RNDN);
        mpfr_mul(thresh, thresh, abs_re, MPFR_RNDN);
        if (mpfr_cmp(abs_im, thresh) > 0) ok = false;
        mpfr_clears(abs_im, abs_re, thresh, (mpfr_ptr)0);
    }
    mpfr_clear(im);
    return ok;
}

/* Evaluate the bound objective at MPFR precision using a caller-built
 * array of MPFR-leaf Expr substitutions. Routing through `Expr*`
 * avoids the `mpfr_t*`/parameter-decay hazards: in C, `mpfr_t` is a
 * 1-element array, so taking `&local` of a parameter typed `mpfr_t a`
 * yields a pointer-to-pointer, not an "array of mpfr_t" — passing such
 * a pointer to a function expecting `mpfr_t const*` segfaults the
 * moment the callee dereferences it. */
static bool fm_eval_scalar_mpfr_exprs(Expr* f, FmVarBind* binds,
                                      Expr* const* xv, size_t n,
                                      const FmOpts* opts, mpfr_t out) {
    long bits = opts->wp_bits;
    Expr* res = fm_eval_with_bindings(f, binds, xv, n,
                                      opts->eval_monitor,
                                      fm_numeric_spec(opts));
    if (!res) return false;
    bool ok = fm_mpfr_extract_real(res, bits, out);
    expr_free(res);
    return ok;
}

/* 1D convenience: build one MPFR leaf from `x`, evaluate, extract. */
static bool fm_eval_scalar_mpfr_1d(Expr* f, FmVarBind* binds,
                                   const mpfr_t x, const FmOpts* opts,
                                   mpfr_t out) {
    Expr* xv = expr_new_mpfr_copy(x);
    Expr* arr[1] = { xv };
    bool ok = fm_eval_scalar_mpfr_exprs(f, binds, arr, 1, opts, out);
    expr_free(xv);
    return ok;
}

/* n-D convenience: build a fresh MPFR-leaf array from the iterate, then
 * evaluate/extract. Accepts the iterate as `mpfr_t* x_vec` (an
 * `__mpfr_struct (*)[1]`) and indexes it with `x_vec[i]`, which decays
 * to `__mpfr_struct *` (= `mpfr_t` argument) cleanly. */
static bool fm_eval_scalar_mpfr(Expr* f, FmVarBind* binds,
                                mpfr_t* x_vec, size_t n,
                                const FmOpts* opts, mpfr_t out) {
    Expr** xv = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) xv[i] = expr_new_mpfr_copy(x_vec[i]);
    bool ok = fm_eval_scalar_mpfr_exprs(f, binds, xv, n, opts, out);
    for (size_t i = 0; i < n; i++) expr_free(xv[i]);
    free(xv);
    return ok;
}

/* Set `out = 10^-digits` at the current MPFR precision. Treats Infinity
 * (digits == +inf) and large finite values uniformly: anything past the
 * representable exponent becomes +0. */
void fm_tol_from_digits(mpfr_t out, double digits) {
    if (isinf(digits) || digits > 1e9) { mpfr_set_zero(out, +1); return; }
    mpfr_set_ui(out, 10, MPFR_RNDN);
    mpfr_pow_si(out, out, -(long)digits, MPFR_RNDN);
}
#endif /* USE_MPFR */

/* Machine-precision fast path for the local solvers. When a solve registers its
 * objective here (nm_minimize_driver), any fm_eval_scalar on that *exact*
 * objective expression — pointer identity, matching arity — is served by the
 * compiled program the global search already uses (NmDriver.f_prog) instead of
 * the interpreter. This is what makes RandomSearch's per-start local polish run
 * compiled rather than re-binding 20 OwnValues + deep-copying + evaluating +
 * numericalizing per point. Constraint and gradient sub-expressions are distinct
 * Expr* (and may have a different arity), so they correctly fall through to the
 * interpreter; a non-finite compiled result also falls through, so the point is
 * scored exactly as before. Registered/deregistered around each solve in
 * nm_minimize_driver (a plain reset — see the note there on why save/restore is
 * unnecessary). */
Expr*            g_fm_obj_expr  = NULL;
CompiledProgram* g_fm_obj_prog  = NULL;
size_t           g_fm_obj_nargs = 0;

/* Companion registry for the exact symbolic gradient (FindMinimum). When a solve
 * registers its gradient-component array here, `fm_eval_gradient` evaluates each
 * component through its compiled program instead of the interpreter — the SAME
 * symbolic ∂f/∂x_i, just lowered, so the gradient stays exact (no finite
 * differences) while running on the register machine. Keyed by the g_exprs array
 * pointer + arity, so constraint gradients (a different array) stay on the
 * interpreter; a NULL or non-finite component falls back per-component. */
Expr**            g_fm_grad_exprs = NULL;
CompiledProgram** g_fm_grad_progs = NULL;   /* len g_fm_grad_n, entries may be NULL */
size_t            g_fm_grad_n     = 0;

/* ---- the program registry (see fm_progs_mark in findmin_internal.h) ---- */

typedef struct { const Expr* e; CompiledProgram* p; size_t nargs; } FmProgEntry;
static FmProgEntry* g_fm_progs = NULL;     /* registration stack            */
static size_t       g_fm_nprogs = 0, g_fm_progs_cap = 0;
static size_t*      g_fm_prog_slots = NULL; /* open-addressing hash: 1 + index, 0 = empty */
static size_t       g_fm_prog_nslots = 0;   /* power of two, >= 2 * g_fm_nprogs */

static size_t fm_prog_hash(const Expr* e) {
    uintptr_t h = (uintptr_t)e;
    h ^= h >> 17; h *= (uintptr_t)0x9E3779B97F4A7C15ull; h ^= h >> 29;
    return (size_t)h;
}

static void fm_progs_rehash(void) {
    free(g_fm_prog_slots);
    g_fm_prog_slots = NULL; g_fm_prog_nslots = 0;
    if (g_fm_nprogs == 0) return;
    size_t ns = 16;
    while (ns < 2 * g_fm_nprogs) ns *= 2;
    g_fm_prog_slots = (size_t*)calloc(ns, sizeof(size_t));
    if (!g_fm_prog_slots) return;           /* lookups then just miss */
    g_fm_prog_nslots = ns;
    for (size_t i = 0; i < g_fm_nprogs; i++) {
        size_t s = fm_prog_hash(g_fm_progs[i].e) & (ns - 1);
        while (g_fm_prog_slots[s]) s = (s + 1) & (ns - 1);
        g_fm_prog_slots[s] = i + 1;          /* a later entry for the same node wins */
    }
}

size_t fm_progs_mark(void) { return g_fm_nprogs; }

void fm_progs_register(const Expr* e, CompiledProgram* p, size_t nargs) {
    if (!e || !p) return;
    if (g_fm_nprogs == g_fm_progs_cap) {
        size_t nc = g_fm_progs_cap ? 2 * g_fm_progs_cap : 64;
        FmProgEntry* ne = (FmProgEntry*)realloc(g_fm_progs, nc * sizeof(FmProgEntry));
        if (!ne) return;
        g_fm_progs = ne; g_fm_progs_cap = nc;
    }
    g_fm_progs[g_fm_nprogs].e = e;
    g_fm_progs[g_fm_nprogs].p = p;
    g_fm_progs[g_fm_nprogs].nargs = nargs;
    g_fm_nprogs++;
    if (2 * g_fm_nprogs > g_fm_prog_nslots) {
        fm_progs_rehash();
    } else {
        size_t s = fm_prog_hash(e) & (g_fm_prog_nslots - 1);
        while (g_fm_prog_slots[s]) s = (s + 1) & (g_fm_prog_nslots - 1);
        g_fm_prog_slots[s] = g_fm_nprogs;
    }
}

void fm_progs_release(size_t mark) {
    if (mark >= g_fm_nprogs) return;
    g_fm_nprogs = mark;
    fm_progs_rehash();
    if (g_fm_nprogs == 0) { free(g_fm_progs); g_fm_progs = NULL; g_fm_progs_cap = 0; }
}

static CompiledProgram* fm_prog_lookup(const Expr* e, size_t nargs) {
    if (!g_fm_prog_nslots) return NULL;
    size_t s = fm_prog_hash(e) & (g_fm_prog_nslots - 1);
    CompiledProgram* found = NULL;
    for (size_t k; (k = g_fm_prog_slots[s]) != 0; s = (s + 1) & (g_fm_prog_nslots - 1)) {
        const FmProgEntry* en = &g_fm_progs[k - 1];
        if (en->e == e && en->nargs == nargs) found = en->p;   /* keep probing: latest wins */
    }
    return found;
}

/* A numeric atom needs no evaluation: a linear constraint's gradient is all
 * such constants. */
static bool fm_atom_value(const Expr* e, double* out) {
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real; return true; }
    return false;
}

/* Evaluate the bound objective and return a double; NULL on failure. */
bool fm_eval_scalar(Expr* f, FmVarBind* binds,
                           const double* x, size_t n,
                           const FmOpts* opts, double* out) {
    if (g_fm_obj_prog && f == g_fm_obj_expr && n == g_fm_obj_nargs
        && compiled_eval_real(g_fm_obj_prog, x, out) && isfinite(*out))
        return true;
    CompiledProgram* prog = fm_prog_lookup(f, n);
    if (prog && compiled_eval_real(prog, x, out) && isfinite(*out))
        return true;
    Expr** xv = (Expr**)calloc(n ? n : 1, sizeof(Expr*));
    for (size_t i = 0; i < n; i++) xv[i] = expr_new_real(x[i]);
    Expr* res = fm_eval_with_bindings(f, binds, xv, n,
                                      opts->eval_monitor,
                                      fm_numeric_spec(opts));
    for (size_t i = 0; i < n; i++) expr_free(xv[i]);
    free(xv);
    if (!res) return false;
    /* A value past the machine range (Exp[1000.] is an arbitrary-precision
     * number) is no machine value: the point is bad, as a non-number is --
     * read as the double inf it became, it leaked into the answer
     * ({inf, {x -> 7.4e8}}) and steered the search the wrong way. */
    bool ok = fm_expr_to_double_real(res, out) && isfinite(*out);
    expr_free(res);
    return ok;
}

/* h is Derivative[1][fn]. */
static bool fm_is_first_derivative_of(const Expr* h, const char* fn) {
    if (!h || h->type != EXPR_FUNCTION || h->data.function.arg_count != 1) return false;
    const Expr* a = h->data.function.args[0];
    const Expr* d = h->data.function.head;
    return a->type == EXPR_SYMBOL && a->data.symbol.name == fn
        && d->type == EXPR_FUNCTION && d->data.function.arg_count == 1
        && d->data.function.head->type == EXPR_SYMBOL
        && d->data.function.head->data.symbol.name == SYM_Derivative
        && d->data.function.args[0]->type == EXPR_INTEGER
        && d->data.function.args[0]->data.integer == 1;
}

/* The optimizer's variables are real, and over the reals d/du Abs[u] is
 * Sign[u] (Sign[0] = 0, a subgradient at the kink) and d/du Sign[u] is 0
 * almost everywhere. D keeps Derivative[1][Abs][u] symbolic -- right over the
 * complexes, so it stays that way globally -- but it is a number at no point:
 * every gradient component holding one failed, so the solver fell back to
 * central differences (2n objective evaluations per gradient) and could not
 * compile the gradient. An objective with |w - w0| terms paid ~40 evaluations
 * per gradient on 20 variables. Returns `e` (unchanged, same reference) or a
 * rewritten tree; takes ownership of `e`. */
static Expr* fm_real_derivatives(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return e;
    Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (n == 1 && fm_is_first_derivative_of(h, SYM_Abs)) {
        Expr* u = fm_real_derivatives(expr_copy(e->data.function.args[0]));
        expr_free(e);
        return expr_new_function(expr_new_symbol(SYM_Sign), &u, 1);
    }
    if (n == 1 && fm_is_first_derivative_of(h, SYM_Sign)) {
        expr_free(e);
        return expr_new_integer(0);
    }
    Expr** args = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* a = e->data.function.args[i];
        Expr* r = fm_real_derivatives(expr_copy(a));
        if (r != a && !args) {
            args = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < i; j++) args[j] = expr_copy(e->data.function.args[j]);
        }
        if (args) args[i] = r;
        else expr_free(r);   /* unchanged: drop the extra reference */
    }
    if (!args) return e;
    Expr* out = expr_new_function(expr_copy(h), args, n);
    free(args);
    expr_free(e);
    return out;
}

/* Build (and evaluate) D[f, x], with the real-variable derivatives of Abs
 * and Sign (see fm_real_derivatives). */
static Expr* fm_compute_partial(Expr* f, Expr* var) {
    Expr* args[2] = { expr_copy(f), expr_copy(var) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_D), args, 2);
    Expr* d = eval_and_free(call);
    Expr* r = fm_real_derivatives(d);
    return r == d ? d : eval_and_free(r);
}

/* Compute the symbolic gradient — list of D[f, x_i]. Returns NULL if any
 * partial fails to evaluate to something usable; caller takes ownership. */
Expr** fm_compute_gradient(Expr* f, Expr** vars, size_t n) {
    Expr** g = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) g[i] = NULL;
    for (size_t i = 0; i < n; i++) {
        g[i] = fm_compute_partial(f, vars[i]);
        if (!g[i]) {
            for (size_t j = 0; j <= i; j++) expr_free(g[j]);
            free(g);
            return NULL;
        }
    }
    return g;
}

/* Compute the symbolic Hessian — n×n array of D[D[f, x_i], x_j]. */
Expr*** fm_compute_hessian(Expr* f, Expr** vars, size_t n) {
    Expr*** H = (Expr***)malloc(sizeof(Expr**) * n);
    for (size_t i = 0; i < n; i++) H[i] = (Expr**)calloc(n, sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        Expr* dfi = fm_compute_partial(f, vars[i]);
        if (!dfi) goto fail;
        for (size_t j = 0; j < n; j++) {
            H[i][j] = fm_compute_partial(dfi, vars[j]);
            if (!H[i][j]) { expr_free(dfi); goto fail; }
        }
        expr_free(dfi);
    }
    return H;
fail:
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) expr_free(H[i][j]);
        free(H[i]);
    }
    free(H);
    return NULL;
}

/* Numeric gradient via central differences when the symbolic one fails
 * or produces non-numeric residues. */
bool fm_grad_finite_diff(Expr* f, FmVarBind* binds,
                                const double* x, size_t n,
                                const FmOpts* opts, double* g_out) {
    /* Central differences: the error is ~h^2 |f'''|/6 (truncation) plus
     * ~eps |f|/h (rounding, and any noise in f), smallest at h ~ eps^(1/3)
     * relative.  The former h = 1e-7 balanced neither term -- it is the
     * FORWARD-difference step -- and amplified the 1e-12-relative noise of a
     * black-box objective (an NIntegrate inside NMaximize) into a 1e-5
     * gradient error: argmax[Int_0^oo x^a e^-x sin x dx] came back with 7
     * digits, 9 at h = cbrt(eps). */
    const double h = 6.0554544523933395e-06;   /* cbrt(DBL_EPSILON) */
    double* xp = (double*)malloc(sizeof(double) * n);
    for (size_t i = 0; i < n; i++) xp[i] = x[i];
    for (size_t i = 0; i < n; i++) {
        double xi = x[i];
        double s = (fabs(xi) > 1.0 ? fabs(xi) : 1.0) * h;
        xp[i] = xi + s; double f1;
        if (!fm_eval_scalar(f, binds, xp, n, opts, &f1)) { free(xp); return false; }
        xp[i] = xi - s; double f0;
        if (!fm_eval_scalar(f, binds, xp, n, opts, &f0)) { free(xp); return false; }
        g_out[i] = (f1 - f0) / (2.0 * s);
        xp[i] = xi;
    }
    free(xp);
    return true;
}

/* Evaluate the symbolic gradient g_expr[i] at the current point. Returns
 * false if any component is non-numeric (caller may retry via FD). */
bool fm_eval_gradient(Expr** g_exprs, FmVarBind* binds,
                             const double* x, size_t n,
                             const FmOpts* opts, double* g_out) {
    /* Compiled fast path (see g_fm_grad_*): each component whose program is
     * registered is evaluated on the register machine. The interpreter value
     * bindings `xv` are built lazily — only if some component has no program or
     * returns a non-finite result — so an all-compiled gradient allocates
     * nothing. */
    bool reg = (g_exprs == g_fm_grad_exprs && n == g_fm_grad_n && g_fm_grad_progs);
    Expr** xv = NULL;
    bool ok = true;
    for (size_t i = 0; i < n; i++) {
        if (reg && g_fm_grad_progs[i]
            && compiled_eval_real(g_fm_grad_progs[i], x, &g_out[i])
            && isfinite(g_out[i]))
            continue;
        if (fm_atom_value(g_exprs[i], &g_out[i])) continue;
        CompiledProgram* prog = fm_prog_lookup(g_exprs[i], n);
        if (prog && compiled_eval_real(prog, x, &g_out[i]) && isfinite(g_out[i]))
            continue;
        if (!xv) {
            xv = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < n; j++) xv[j] = expr_new_real(x[j]);
        }
        Expr* gi = fm_eval_with_bindings(g_exprs[i], binds, xv, n,
                                         opts->eval_monitor,
                                         fm_numeric_spec(opts));
        if (!gi || !fm_expr_to_double_real(gi, &g_out[i]) || !isfinite(g_out[i])) {
            ok = false; expr_free(gi); break;
        }
        expr_free(gi);
    }
    if (xv) { for (size_t i = 0; i < n; i++) expr_free(xv[i]); free(xv); }
    return ok;
}

/* Evaluate symbolic Hessian H_exprs[i][j] at x. */
bool fm_eval_hessian(Expr*** H_exprs, FmVarBind* binds,
                            const double* x, size_t n,
                            const FmOpts* opts, double* H_out /* n*n */) {
    Expr** xv = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) xv[i] = expr_new_real(x[i]);
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        for (size_t j = 0; j < n && ok; j++) {
            Expr* hij = fm_eval_with_bindings(H_exprs[i][j], binds, xv, n,
                                              opts->eval_monitor,
                                              fm_numeric_spec(opts));
            if (!hij || !fm_expr_to_double_real(hij, &H_out[i*n + j])) {
                ok = false; expr_free(hij); break;
            }
            expr_free(hij);
        }
    }
    for (size_t i = 0; i < n; i++) expr_free(xv[i]);
    free(xv);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Final gradient polish of a machine-precision minimiser              *
 * ------------------------------------------------------------------ */

/* The polish gradient: symbolic when it evaluates, else the 5-point
 * (order-4) difference with increment max(|x_i|, 1) eps^(1/5).  Its error is
 * ~eps^(4/5) |f| -- a hundred times below the central difference's eps^(2/3)
 * that the BFGS iteration runs on -- and the error of the polished argmin is
 * that gradient error over the curvature. */
static bool fm_polish_gradient(Expr* f, FmVarBind* binds, Expr** g_exprs,
                               const double* x, size_t n, const FmOpts* opts,
                               double* g_out) {
    if (g_exprs && fm_eval_gradient(g_exprs, binds, x, n, opts, g_out)) {
        bool fin = true;
        for (size_t i = 0; i < n; i++) if (!isfinite(g_out[i])) fin = false;
        if (fin) return true;
    }
    const double h = 7.4009597974140505e-04;   /* DBL_EPSILON^(1/5) */
    double* xp = (double*)malloc(sizeof(double) * (n ? n : 1));
    if (!xp) return false;
    bool ok = true;
    for (size_t i = 0; i < n; i++) xp[i] = x[i];
    for (size_t i = 0; i < n && ok; i++) {
        double xi = x[i];
        double s = (fabs(xi) > 1.0 ? fabs(xi) : 1.0) * h;
        double fv[4];
        const double off[4] = { 1.0, -1.0, 2.0, -2.0 };
        for (int k = 0; k < 4 && ok; k++) {
            xp[i] = xi + off[k] * s;
            ok = fm_eval_scalar(f, binds, xp, n, opts, &fv[k]) && isfinite(fv[k]);
        }
        if (ok) g_out[i] = (8.0 * (fv[0] - fv[1]) - (fv[2] - fv[3])) / (12.0 * s);
        xp[i] = xi;
    }
    free(xp);
    return ok;
}

/* See findmin_internal.h. */
bool fm_polish_min(Expr* f, FmVarBind* binds, Expr** g_exprs, size_t n,
                   const FmOpts* opts, const FmBox* boxes, double* x, double* fx) {
    if (n == 0 || n > FM_POLISH_MAX_DIM || !isfinite(*fx)) return false;
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(x[i])) return false;
        if (boxes && boxes[i].has_lo && x[i] <= boxes[i].lo) return false;
        if (boxes && boxes[i].has_hi && x[i] >= boxes[i].hi) return false;
    }
    double* g  = (double*)malloc(sizeof(double) * n);
    double* gt = (double*)malloc(sizeof(double) * n);
    double* gp = (double*)malloc(sizeof(double) * n);
    double* xt = (double*)malloc(sizeof(double) * n);
    double* d  = (double*)malloc(sizeof(double) * n);
    double* y  = (double*)malloc(sizeof(double) * n);
    double* Hy = (double*)malloc(sizeof(double) * n);
    double* A  = (double*)malloc(sizeof(double) * n * n);
    double* H  = (double*)malloc(sizeof(double) * n * n);
    bool any = false;
    bool saved_quiet = g_fm_quiet;
    g_fm_quiet = true;                  /* probes: no messages of their own */
    if (!g || !gt || !gp || !xt || !d || !y || !Hy || !A || !H) goto done;
    if (!fm_polish_gradient(f, binds, g_exprs, x, n, opts, g)) goto done;

    /* Inverse of a forward-difference Hessian of the polish gradient,
     * symmetrised; Gauss-Jordan without pivoting (a positive-definite matrix
     * has positive pivots; anything else declines -- not a minimum). */
    for (size_t i = 0; i < n; i++) xt[i] = x[i];
    for (size_t j = 0; j < n; j++) {
        double hj = (fabs(x[j]) + 1.0) * 6.0554544523933395e-06;  /* eps^(1/3) */
        xt[j] = x[j] + hj;
        hj = xt[j] - x[j];
        if (!fm_polish_gradient(f, binds, g_exprs, xt, n, opts, gp)) goto done;
        for (size_t i = 0; i < n; i++) A[i * n + j] = (gp[i] - g[i]) / hj;
        xt[j] = x[j];
    }
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++) {
            double t = 0.5 * (A[i * n + j] + A[j * n + i]);
            A[i * n + j] = A[j * n + i] = t;
        }
    for (size_t i = 0; i < n * n; i++) H[i] = 0.0;
    for (size_t i = 0; i < n; i++) H[i * n + i] = 1.0;
    for (size_t c = 0; c < n; c++) {
        double piv = A[c * n + c];
        if (!(piv > 0.0) || !isfinite(piv)) goto done;
        for (size_t j = 0; j < n; j++) { A[c * n + j] /= piv; H[c * n + j] /= piv; }
        for (size_t r = 0; r < n; r++) {
            double m = A[r * n + c];
            if (r == c || m == 0.0) continue;
            for (size_t j = 0; j < n; j++) {
                A[r * n + j] -= m * A[c * n + j];
                H[r * n + j] -= m * H[c * n + j];
            }
        }
    }

    /* Newton/BFGS steps on the gradient: x <- x - H g, each accepted only when
     * the trial stays in the box, |g| falls, and f does not rise above its
     * resolution 2^-42 (|f| + 1).  A rejected step ends the polish with the
     * last accepted point, so the polished answer is never worse than the
     * solver's by either measure. */
    double gn = 0.0;
    for (size_t i = 0; i < n; i++) gn += g[i] * g[i];
    gn = sqrt(gn);
    for (int it = 0; it < 8 && gn > 0.0; it++) {
        bool inside = true;
        for (size_t i = 0; i < n; i++) {
            double s_ = 0.0;
            for (size_t j = 0; j < n; j++) s_ += H[i * n + j] * g[j];
            d[i] = -s_;
            xt[i] = x[i] + d[i];
            if (!isfinite(xt[i])
                || (boxes && boxes[i].has_lo && xt[i] <= boxes[i].lo)
                || (boxes && boxes[i].has_hi && xt[i] >= boxes[i].hi))
                inside = false;
        }
        if (!inside) break;
        if (!fm_polish_gradient(f, binds, g_exprs, xt, n, opts, gt)) break;
        double gtn = 0.0;
        for (size_t i = 0; i < n; i++) gtn += gt[i] * gt[i];
        gtn = sqrt(gtn);
        if (!(gtn < gn)) break;
        double ft;
        if (!fm_eval_scalar(f, binds, xt, n, opts, &ft) || !isfinite(ft)) break;
        if (ft > *fx + ldexp(fabs(*fx) + 1.0, -42)) break;
        /* accept; BFGS update of H with s = d, y = gt - g */
        double sy = 0.0, sn = 0.0, yn = 0.0;
        for (size_t i = 0; i < n; i++) {
            y[i] = gt[i] - g[i];
            sy += d[i] * y[i]; sn += d[i] * d[i]; yn += y[i] * y[i];
        }
        if (sy > ldexp(sqrt(sn * yn), -52)) {
            double rho = 1.0 / sy, yHy = 0.0;
            for (size_t i = 0; i < n; i++) {
                double t = 0.0;
                for (size_t j = 0; j < n; j++) t += H[i * n + j] * y[j];
                Hy[i] = t;
                yHy += y[i] * t;
            }
            double coef = (sy + yHy) * rho * rho;
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j < n; j++)
                    H[i * n + j] += coef * d[i] * d[j] - rho * (Hy[i] * d[j] + d[i] * Hy[j]);
        }
        for (size_t i = 0; i < n; i++) { x[i] = xt[i]; g[i] = gt[i]; }
        *fx = ft;
        any = true;
        bool stalled = 2.0 * gtn > gn;          /* |g| fell by less than 2 */
        gn = gtn;
        if (stalled) break;
    }
done:
    g_fm_quiet = saved_quiet;
    free(g); free(gt); free(gp); free(xt); free(d); free(y); free(Hy); free(A); free(H);
    return any;
}

/* Build the final result list  { fmin, { x->v1, y->v2, ... } } . The vars
 * are borrowed; vals_doubles is consumed. */
Expr* fm_build_result(double fmin, Expr** vars, const double* vals,
                             size_t n) {
    Expr** rules = (Expr**)malloc(sizeof(Expr*) * (n > 0 ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* r_args[2] = { expr_copy(vars[i]), expr_new_real(vals[i]) };
        rules[i] = expr_new_function(expr_new_symbol(SYM_Rule), r_args, 2);
    }
    Expr* rule_list = expr_new_function(expr_new_symbol(SYM_List), rules, n);
    free(rules);
    Expr* top_args[2] = { expr_new_real(fmin), rule_list };
    return expr_new_function(expr_new_symbol(SYM_List), top_args, 2);
}

#ifdef USE_MPFR
/* MPFR analogue: the result components are stored as EXPR_MPFR leaves at
 * the working precision rather than EXPR_REAL. */
Expr* fm_build_result_mpfr(const mpfr_t fmin, Expr** vars,
                                  mpfr_t const* vals, size_t n) {
    Expr** rules = (Expr**)malloc(sizeof(Expr*) * (n > 0 ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* r_args[2] = { expr_copy(vars[i]), expr_new_mpfr_copy(vals[i]) };
        rules[i] = expr_new_function(expr_new_symbol(SYM_Rule), r_args, 2);
    }
    Expr* rule_list = expr_new_function(expr_new_symbol(SYM_List), rules, n);
    free(rules);
    Expr* top_args[2] = { expr_new_mpfr_copy(fmin), rule_list };
    return expr_new_function(expr_new_symbol(SYM_List), top_args, 2);
}

/* Allocate `count` MPFR scalars at precision `bits`. */
mpfr_t* fm_mpfr_array(size_t count, long bits) {
    mpfr_t* arr = (mpfr_t*)malloc(sizeof(mpfr_t) * count);
    for (size_t i = 0; i < count; i++) mpfr_init2(arr[i], bits);
    return arr;
}

void fm_mpfr_array_free(mpfr_t* arr, size_t count) {
    if (!arr) return;
    for (size_t i = 0; i < count; i++) mpfr_clear(arr[i]);
    free(arr);
}

/* MPFR finite-difference gradient of the objective, for an objective with no
 * usable symbolic gradient (a NumericQ-guarded black box such as an NIntegrate
 * or an NDSolve).  With p the working precision in bits, eps = 2^-p, and the
 * value of f good to about eps, a difference formula of order q with increment
 * h has error ~ h^q (truncation) + eps/h (cancellation), least at
 * h ~ eps^(1/(q+1)):
 *   order 2 (central, 2 evaluations):  h = eps^(1/3), gradient to eps^(2/3);
 *   order 4 (5-point,  4 evaluations): h = eps^(1/5), gradient to eps^(4/5);
 *   order 8 (9-point,  8 evaluations): h = eps^(1/9), gradient to eps^(8/9).
 * The increment used to be 10^-(WorkingPrecision/2) with the central formula
 * -- the order-1 optimum -- so the gradient, and with it the minimiser, had
 * only half the working digits: FindMaximum of an NIntegrate at
 * WorkingPrecision -> 60 stopped at 30-odd correct digits of the argmax.  The
 * BFGS iteration runs on order 2; the final polish (fm_run_bfgs_mpfr) uses
 * order 8 (fm_polish_gradient_mpfr). */
static bool fm_grad_finite_diff_mpfr_ord(Expr* f, FmVarBind* binds,
                                         mpfr_t const* x, size_t n,
                                         const FmOpts* opts, int order,
                                         const long* hadj, mpfr_t* g_out) {
    /* Central-difference weights c_k of f(x + k h) - f(x - k h), k = 1..m,
     * over the common denominator den h:  f'(x) ~ sum c_k (f_k - f_-k) / (den h). */
    static const long w2[] = { 1 },               d2 = 2;
    static const long w4[] = { 8, -1 },           d4 = 12;
    static const long w8[] = { 672, -168, 32, -3 }, d8 = 840;
    const long* w = (order >= 8) ? w8 : (order >= 4) ? w4 : w2;
    long den      = (order >= 8) ? d8 : (order >= 4) ? d4 : d2;
    int m         = (order >= 8) ? 4  : (order >= 4) ? 2  : 1;
    long bits = opts->wp_bits;
    long p = numeric_width_precision_bits(bits);
    mpfr_t* xp = fm_mpfr_array(n, bits);
    for (size_t i = 0; i < n; i++) mpfr_set(xp[i], x[i], MPFR_RNDN);
    mpfr_t step, fp, fm, t;
    mpfr_inits2(bits, step, fp, fm, t, (mpfr_ptr)0);
    long hexp = p / (2 * m + 1);
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        mpfr_abs(step, x[i], MPFR_RNDN);
        if (mpfr_cmp_ui(step, 1) < 0) mpfr_set_ui(step, 1, MPFR_RNDN);
        mpfr_mul_2si(step, step, -hexp - (hadj ? hadj[i] : 0), MPFR_RNDN);
        mpfr_set_zero(g_out[i], +1);
        for (int k = 1; k <= m && ok; k++) {
            mpfr_mul_ui(t, step, (unsigned long)k, MPFR_RNDN);
            mpfr_add(xp[i], x[i], t, MPFR_RNDN);
            if (!fm_eval_scalar_mpfr(f, binds, xp, n, opts, fp)) { ok = false; break; }
            mpfr_sub(xp[i], x[i], t, MPFR_RNDN);
            if (!fm_eval_scalar_mpfr(f, binds, xp, n, opts, fm)) { ok = false; break; }
            mpfr_sub(t, fp, fm, MPFR_RNDN);
            mpfr_mul_si(t, t, w[k - 1], MPFR_RNDN);
            mpfr_add(g_out[i], g_out[i], t, MPFR_RNDN);
        }
        if (!ok) break;
        mpfr_mul_si(t, step, den, MPFR_RNDN);
        mpfr_div(g_out[i], g_out[i], t, MPFR_RNDN);
        mpfr_set(xp[i], x[i], MPFR_RNDN);
    }
    fm_mpfr_array_free(xp, n);
    mpfr_clears(step, fp, fm, t, (mpfr_ptr)0);
    return ok;
}

static bool fm_grad_finite_diff_mpfr(Expr* f, FmVarBind* binds,
                                     mpfr_t const* x, size_t n,
                                     const FmOpts* opts, mpfr_t* g_out) {
    return fm_grad_finite_diff_mpfr_ord(f, binds, x, n, opts, 2, NULL, g_out);
}

/* MPFR symbolic gradient evaluator. */
static bool fm_eval_gradient_mpfr(Expr** g_exprs, FmVarBind* binds,
                                  mpfr_t const* x, size_t n,
                                  const FmOpts* opts, mpfr_t* g_out) {
    long bits = opts->wp_bits;
    Expr** xv = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) xv[i] = expr_new_mpfr_copy(x[i]);
    bool ok = true;
    mpfr_t im;
    mpfr_init2(im, bits);
    for (size_t i = 0; i < n; i++) {
        Expr* gi = fm_eval_with_bindings(g_exprs[i], binds, xv, n,
                                         opts->eval_monitor,
                                         fm_numeric_spec(opts));
        if (!gi) { ok = false; break; }
        bool inexact = false;
        bool got = get_approx_mpfr(gi, g_out[i], im, &inexact);
        if (!got || !mpfr_zero_p(im)) {
            /* Tolerate tiny imaginary residue (matches scalar path). */
            if (got) {
                mpfr_t abs_im, abs_re, thresh;
                mpfr_init2(abs_im, bits);
                mpfr_init2(abs_re, bits);
                mpfr_init2(thresh, bits);
                mpfr_abs(abs_im, im, MPFR_RNDN);
                mpfr_abs(abs_re, g_out[i], MPFR_RNDN);
                mpfr_add_ui(abs_re, abs_re, 1, MPFR_RNDN);
                long sub = (long)numeric_bits_to_digits(bits) - 4;
                if (sub < 1) sub = 1;
                mpfr_set_ui(thresh, 10, MPFR_RNDN);
                mpfr_pow_si(thresh, thresh, -sub, MPFR_RNDN);
                mpfr_mul(thresh, thresh, abs_re, MPFR_RNDN);
                if (mpfr_cmp(abs_im, thresh) > 0) got = false;
                mpfr_clears(abs_im, abs_re, thresh, (mpfr_ptr)0);
            }
            if (!got) { ok = false; expr_free(gi); break; }
        }
        expr_free(gi);
    }
    mpfr_clear(im);
    for (size_t i = 0; i < n; i++) expr_free(xv[i]);
    free(xv);
    return ok;
}

/* MPFR project x into box. */
void fm_project_box_mpfr(mpfr_t* x, size_t n, const FmBox* boxes) {
    long bits = mpfr_get_prec(x[0]);
    mpfr_t bnd; mpfr_init2(bnd, bits);
    for (size_t i = 0; i < n; i++) {
        if (boxes[i].has_lo) {
            fm_box_bound_mpfr(&boxes[i], false, bnd);
            if (mpfr_cmp(x[i], bnd) < 0) mpfr_set(x[i], bnd, MPFR_RNDN);
        }
        if (boxes[i].has_hi) {
            fm_box_bound_mpfr(&boxes[i], true, bnd);
            if (mpfr_cmp(x[i], bnd) > 0) mpfr_set(x[i], bnd, MPFR_RNDN);
        }
    }
    mpfr_clear(bnd);
}

/* MPFR Armijo line search on the projected path: accept the first
 * alpha = alpha0 2^-k with f(P(x + alpha d)) <= f0 + c1 g.(P(x + alpha d) - x),
 * P the projection onto the box (the identity without one, where this is the
 * plain Armijo rule f0 + c1 alpha g.d).  The box branch used to demand
 * f <= f0 - 1e-12 |f0| instead -- a RELATIVE decrease of 10^-12 that no step
 * can deliver once x is within ~10^-6 of the minimiser, so every
 * WorkingPrecision -> 60 FindMinimum (all of which pass a box array, bounded
 * or not) stopped there with FindMinimum::lstol and ~12 correct digits. */
bool fm_line_search_mpfr(Expr* f, FmVarBind* binds, size_t n,
                                mpfr_t const* x, mpfr_t const* d,
                                mpfr_t const* g,
                                const mpfr_t f0, const mpfr_t g_dot_d,
                                const FmBox* boxes,
                                const FmOpts* opts,
                                mpfr_t alpha_out, mpfr_t f_out, mpfr_t* x_out) {
    long bits = opts->wp_bits;
    mpfr_t dnorm, alpha, fnew, accept, c1, alpha_d, candidate;
    mpfr_init2(dnorm, bits); mpfr_init2(alpha, bits);
    mpfr_init2(fnew, bits); mpfr_init2(accept, bits);
    mpfr_init2(c1, bits); mpfr_init2(alpha_d, bits);
    mpfr_init2(candidate, bits);
    mpfr_set_d(c1, 1e-4, MPFR_RNDN);
    mpfr_set_zero(dnorm, +1);
    for (size_t i = 0; i < n; i++) {
        mpfr_mul(candidate, d[i], d[i], MPFR_RNDN);
        mpfr_add(dnorm, dnorm, candidate, MPFR_RNDN);
    }
    mpfr_sqrt(dnorm, dnorm, MPFR_RNDN);
    mpfr_t one; mpfr_init2(one, bits); mpfr_set_ui(one, 1, MPFR_RNDN);
    if (mpfr_cmp(dnorm, one) > 0) mpfr_ui_div(alpha, 1, dnorm, MPFR_RNDN);
    else                            mpfr_set(alpha, one, MPFR_RNDN);
    mpfr_clear(one);
    bool found = false;
    for (int k = 0; k < 60; k++) {
        for (size_t i = 0; i < n; i++) {
            mpfr_mul(candidate, alpha, d[i], MPFR_RNDN);
            mpfr_add(x_out[i], x[i], candidate, MPFR_RNDN);
        }
        if (boxes) fm_project_box_mpfr(x_out, n, boxes);
        if (!fm_eval_scalar_mpfr(f, binds, x_out, n, opts, fnew)) {
            mpfr_div_ui(alpha, alpha, 2, MPFR_RNDN);
            continue;
        }
        if (boxes) {
            /* Projected Armijo: f0 + c1 g.(x_out - x), a descent bound since
             * the projected step of a descent direction is a descent step. */
            mpfr_set_zero(alpha_d, +1);
            for (size_t i = 0; i < n; i++) {
                mpfr_sub(candidate, x_out[i], x[i], MPFR_RNDN);
                mpfr_mul(candidate, candidate, g[i], MPFR_RNDN);
                mpfr_add(alpha_d, alpha_d, candidate, MPFR_RNDN);
            }
            if (mpfr_sgn(alpha_d) > 0) mpfr_set_zero(alpha_d, +1);
            mpfr_mul(alpha_d, alpha_d, c1, MPFR_RNDN);
            mpfr_add(accept, f0, alpha_d, MPFR_RNDN);
            if (mpfr_cmp(fnew, accept) <= 0 && mpfr_cmp(fnew, f0) < 0) {
                mpfr_set(alpha_out, alpha, MPFR_RNDN);
                mpfr_set(f_out, fnew, MPFR_RNDN);
                found = true; break;
            }
        } else {
            /* Standard Armijo: f(x + α d) ≤ f0 + c1·α·(g·d). */
            mpfr_mul(alpha_d, c1, alpha, MPFR_RNDN);
            mpfr_mul(alpha_d, alpha_d, g_dot_d, MPFR_RNDN);
            mpfr_add(accept, f0, alpha_d, MPFR_RNDN);
            if (mpfr_cmp(fnew, accept) <= 0) {
                mpfr_set(alpha_out, alpha, MPFR_RNDN);
                mpfr_set(f_out, fnew, MPFR_RNDN);
                found = true; break;
            }
        }
        mpfr_div_ui(alpha, alpha, 2, MPFR_RNDN);
        /* Stop if alpha < 10^-(digits) — anything finer is below the
         * representable resolution at the working precision. */
        mpfr_t floor_alpha; mpfr_init2(floor_alpha, bits);
        long edig = (long)numeric_bits_to_digits(bits);
        mpfr_set_ui(floor_alpha, 10, MPFR_RNDN);
        mpfr_pow_si(floor_alpha, floor_alpha, -edig - 5, MPFR_RNDN);
        bool tiny = (mpfr_cmpabs(alpha, floor_alpha) < 0);
        mpfr_clear(floor_alpha);
        if (tiny) break;
    }
    mpfr_clears(dnorm, alpha, fnew, accept, c1, alpha_d, candidate, (mpfr_ptr)0);
    return found;
}

/* sqrt(sum v_i^2) into out. */
void fm_mpfr_norm2(mpfr_t out, mpfr_t* v, size_t n) {
    long bits = mpfr_get_prec(out);
    mpfr_t t; mpfr_init2(t, bits);
    mpfr_set_zero(out, +1);
    for (size_t i = 0; i < n; i++) {
        mpfr_mul(t, v[i], v[i], MPFR_RNDN);
        mpfr_add(out, out, t, MPFR_RNDN);
    }
    mpfr_sqrt(out, out, MPFR_RNDN);
    mpfr_clear(t);
}

/* The BFGS inverse-Hessian update H <- (I - rho s y^T) H (I - rho y s^T)
 * + rho s s^T, rho = 1/(s.y) (sy given, positive), in its expanded form;
 * Hy is scratch (n). */
static void fm_bfgs_inverse_update_mpfr(mpfr_t* H, mpfr_t* s_v, mpfr_t* y_v,
                                        const mpfr_t sy, mpfr_t* Hy,
                                        size_t n, long bits) {
    mpfr_t rho, yHy, coef, tmp;
    mpfr_inits2(bits, rho, yHy, coef, tmp, (mpfr_ptr)0);
    mpfr_ui_div(rho, 1, sy, MPFR_RNDN);
    for (size_t i = 0; i < n; i++) {                  /* Hy = H y */
        mpfr_set_zero(Hy[i], +1);
        for (size_t j = 0; j < n; j++) {
            mpfr_mul(tmp, H[i * n + j], y_v[j], MPFR_RNDN);
            mpfr_add(Hy[i], Hy[i], tmp, MPFR_RNDN);
        }
    }
    mpfr_set_zero(yHy, +1);
    for (size_t i = 0; i < n; i++) {
        mpfr_mul(tmp, y_v[i], Hy[i], MPFR_RNDN);
        mpfr_add(yHy, yHy, tmp, MPFR_RNDN);
    }
    /* coef = (sy + yHy) rho^2;  H += coef s s^T - rho (Hy s^T + s Hy^T). */
    mpfr_add(coef, sy, yHy, MPFR_RNDN);
    mpfr_mul(coef, coef, rho, MPFR_RNDN);
    mpfr_mul(coef, coef, rho, MPFR_RNDN);
    mpfr_t a_, b_, c_;
    mpfr_inits2(bits, a_, b_, c_, (mpfr_ptr)0);
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            mpfr_mul(a_, coef, s_v[i], MPFR_RNDN);
            mpfr_mul(a_, a_, s_v[j], MPFR_RNDN);
            mpfr_mul(b_, Hy[i], s_v[j], MPFR_RNDN);
            mpfr_mul(c_, s_v[i], Hy[j], MPFR_RNDN);
            mpfr_add(b_, b_, c_, MPFR_RNDN);
            mpfr_mul(b_, b_, rho, MPFR_RNDN);
            mpfr_add(H[i * n + j], H[i * n + j], a_, MPFR_RNDN);
            mpfr_sub(H[i * n + j], H[i * n + j], b_, MPFR_RNDN);
        }
    }
    mpfr_clears(a_, b_, c_, (mpfr_ptr)0);
    mpfr_clears(rho, yHy, coef, tmp, (mpfr_ptr)0);
}

/* True when some coordinate of x sits on a bound of its box (the projected
 * iteration put it there): its gradient component need not vanish, so the
 * gradient polish below does not apply. */
static bool fm_box_touched_mpfr(mpfr_t* x, size_t n, const FmBox* boxes) {
    if (!boxes || n == 0) return false;
    mpfr_t bnd; mpfr_init2(bnd, mpfr_get_prec(x[0]));
    bool touched = false;
    for (size_t i = 0; i < n && !touched; i++) {
        if (boxes[i].has_lo) {
            fm_box_bound_mpfr(&boxes[i], false, bnd);
            if (mpfr_cmp(x[i], bnd) <= 0) touched = true;
        }
        if (!touched && boxes[i].has_hi) {
            fm_box_bound_mpfr(&boxes[i], true, bnd);
            if (mpfr_cmp(x[i], bnd) >= 0) touched = true;
        }
    }
    mpfr_clear(bnd);
    return touched;
}

/* True when x lies in the box (bounds included). */
static bool fm_in_box_mpfr(mpfr_t* x, size_t n, const FmBox* boxes) {
    if (!boxes || n == 0) return true;
    mpfr_t bnd; mpfr_init2(bnd, mpfr_get_prec(x[0]));
    bool in = true;
    for (size_t i = 0; i < n && in; i++) {
        if (boxes[i].has_lo) {
            fm_box_bound_mpfr(&boxes[i], false, bnd);
            if (mpfr_cmp(x[i], bnd) < 0) in = false;
        }
        if (in && boxes[i].has_hi) {
            fm_box_bound_mpfr(&boxes[i], true, bnd);
            if (mpfr_cmp(x[i], bnd) > 0) in = false;
        }
    }
    mpfr_clear(bnd);
    return in;
}

/* The MPFR gradient at the polish's accuracy: symbolic when available, else
 * the order-8 difference (fm_grad_finite_diff_mpfr_ord), accurate to
 * eps^(8/9), with the per-coordinate step shifts hadj of
 * fm_polish_calibrate_mpfr.  The polished argmin carries the gradient's error
 * over the curvature, and order 4's eps^(4/5) is 48 of 60 digits: FindMaximum
 * of an NIntegrate at WorkingPrecision -> 60 stopped at 46-49 correct digits
 * of the argmax with every value of f good to 60. */
static bool fm_polish_gradient_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                                    mpfr_t* x, size_t n, const FmOpts* opts,
                                    const long* hadj, mpfr_t* g_out) {
    if (g_exprs && fm_eval_gradient_mpfr(g_exprs, binds, (mpfr_t const*)x, n, opts, g_out))
        return true;
    return fm_grad_finite_diff_mpfr_ord(f, binds, (mpfr_t const*)x, n, opts, 8, hadj, g_out);
}

/* The polish gradient at x, choosing the difference step on the way.
 *
 * The order-8 step h = max(|x_i|, 1) 2^(-p/9) balances truncation against
 * rounding for a function whose scale is 1.  A function with a singularity at
 * distance rho has truncation error ~ (h/rho)^8, so its best step is ~rho
 * times smaller: the argmax of (2 + sin 3a)/(1/4 + a^2) (poles at +-i/2) came
 * out at 49 digits of 60 with every value good to 64.  Measure it: the order-8
 * differences D(h) and D(h/2) differ by ~ D(h)'s truncation error T; with the
 * rounding error N ~ 2^-p S / h (S the scale of f: |f| + |g_i| max(|x_i|, 1)),
 * the total T (h'/h)^8 + N h/h' is least at h' = h (N / 8T)^(1/9), a shift of
 * ceil(log2(8T/N)/9) bits (none when T is already at the noise).  One extra
 * gradient per polish, plus one more when some coordinate shifts by two or
 * more bits.  A symbolic gradient needs none of it (*fd_out false, hadj 0).
 * On return hadj holds the shifts for the polish's later gradients and floor_g
 * the norm of the rounding error of the chosen differences, below which |g|
 * is noise. */
static bool fm_polish_calibrate_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                                     mpfr_t* x, size_t n, const FmOpts* opts,
                                     mpfr_t fx, long* hadj, mpfr_t* g_out,
                                     bool* fd_out, mpfr_t floor_g) {
    for (size_t i = 0; i < n; i++) hadj[i] = 0;
    *fd_out = false;
    mpfr_set_zero(floor_g, +1);
    if (g_exprs && fm_eval_gradient_mpfr(g_exprs, binds, (mpfr_t const*)x, n, opts, g_out))
        return true;
    *fd_out = true;
    long bits = opts->wp_bits;
    long p = numeric_width_precision_bits(bits);
    long hexp = p / 9;
    mpfr_t* g2 = fm_mpfr_array(n, bits);
    long* half = (long*)malloc(sizeof(long) * (n ? n : 1));
    if (half) for (size_t i = 0; i < (n ? n : 1); i++) half[i] = 1;   /* h/2 */
    mpfr_t T, N, sc, t;
    mpfr_inits2(bits, T, N, sc, t, (mpfr_ptr)0);
    bool ok = half != NULL
           && fm_grad_finite_diff_mpfr_ord(f, binds, (mpfr_t const*)x, n, opts, 8, NULL, g_out)
           && fm_grad_finite_diff_mpfr_ord(f, binds, (mpfr_t const*)x, n, opts, 8, half, g2);
    bool redo = false;
    for (size_t i = 0; i < n && ok; i++) {
        mpfr_abs(sc, x[i], MPFR_RNDN);                 /* max(|x_i|, 1) */
        if (mpfr_cmp_ui(sc, 1) < 0) mpfr_set_ui(sc, 1, MPFR_RNDN);
        mpfr_abs(t, g_out[i], MPFR_RNDN);              /* S = |f| + |g_i| sc */
        mpfr_mul(t, t, sc, MPFR_RNDN);
        mpfr_abs(N, fx, MPFR_RNDN);
        mpfr_add(N, N, t, MPFR_RNDN);
        mpfr_mul_2si(N, N, 1 - p + hexp, MPFR_RNDN);   /* N = 2 S 2^-p / h */
        mpfr_div(N, N, sc, MPFR_RNDN);
        mpfr_sub(T, g_out[i], g2[i], MPFR_RNDN);
        mpfr_abs(T, T, MPFR_RNDN);
        long sh = 0;
        if (!mpfr_zero_p(N) && mpfr_number_p(T) && mpfr_cmp(T, N) > 0) {
            mpfr_mul_ui(t, T, 8, MPFR_RNDN);
            mpfr_div(t, t, N, MPFR_RNDN);
            mpfr_log2(t, t, MPFR_RNDN);
            double l = mpfr_get_d(t, MPFR_RNDN) / 9.0;
            sh = (l > 0.0) ? (long)ceil(l) : 0;
            if (sh > hexp - 1) sh = hexp - 1;
            if (sh < 0) sh = 0;
        }
        hadj[i] = sh;
        if (sh == 1) mpfr_set(g_out[i], g2[i], MPFR_RNDN);
        else if (sh >= 2) redo = true;
        /* floor_g^2 += (N 2^sh)^2 */
        mpfr_mul_2si(N, N, sh, MPFR_RNDN);
        mpfr_sqr(N, N, MPFR_RNDN);
        mpfr_add(floor_g, floor_g, N, MPFR_RNDN);
    }
    if (ok) mpfr_sqrt(floor_g, floor_g, MPFR_RNDN);
    if (ok && redo) {
        ok = fm_grad_finite_diff_mpfr_ord(f, binds, (mpfr_t const*)x, n, opts, 8, hadj, g2);
        for (size_t i = 0; i < n && ok; i++)
            if (hadj[i] >= 2) mpfr_set(g_out[i], g2[i], MPFR_RNDN);
    }
    mpfr_clears(T, N, sc, t, (mpfr_ptr)0);
    fm_mpfr_array_free(g2, n);
    free(half);
    return ok;
}

#define FM_POLISH_MAX 8

/* Final polish of an MPFR minimisation: quasi-Newton steps on the GRADIENT,
 * x <- x - H g with full steps and BFGS updates of H, each accepted only when
 * it reduces |g| (and does not raise f beyond its resolution).
 *
 * Why: BFGS's Armijo line search compares values of f, and near a minimum
 * f(x* + d) - f(x*) ~ |d|^2, so with f known to p bits the search cannot
 * resolve x beyond p/2 bits -- the default goals (WorkingPrecision/2) stop
 * there, and so does the line search when asked for more.  The gradient
 * vanishes linearly in |d|, so steps judged by |g| keep converging,
 * superlinearly, to nearly the full working precision in a few steps: the
 * argmin of a WorkingPrecision -> 60 FindMinimum now has ~55 digits instead of
 * ~30, and the minimum value all of them.  Stops when |g| stops halving, on a
 * rejected step, or after FM_POLISH_MAX steps.  x, g, fx, H are updated in
 * place; the remaining arrays are scratch.  True when a step was accepted.
 * act (NULL: none) marks coordinates held on a bound: their gradient
 * components are dropped and H must have zero rows and columns for them, so
 * the steps move only the free coordinates and |g| is the reduced gradient. */
static bool fm_bfgs_polish_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                                size_t n, const FmOpts* opts, const bool* act,
                                mpfr_t* x, mpfr_t* g, mpfr_t fx, mpfr_t* H,
                                mpfr_t* xt, mpfr_t* gt, mpfr_t* d,
                                mpfr_t* s_v, mpfr_t* y_v, mpfr_t* Hy) {
    long bits = opts->wp_bits;
    long p = numeric_width_precision_bits(bits);
    mpfr_t gn, gtn, ft, slack, sy, thr, tmp, floor_g;
    mpfr_inits2(bits, gn, gtn, ft, slack, sy, thr, tmp, floor_g, (mpfr_ptr)0);
    bool any = false;
    bool fd = false;
    long* hadj = (long*)malloc(sizeof(long) * (n ? n : 1));
    bool saved_quiet = g_fm_quiet;
    g_fm_quiet = true;                  /* probes: no messages of their own */
    /* g must be the POLISH gradient: the iteration's (a central difference
     * when the symbolic gradient of a black box does not evaluate) is a
     * different function, and |g| is compared across steps. */
    if (!hadj || !fm_polish_calibrate_mpfr(f, binds, g_exprs, x, n, opts, fx, hadj, g,
                                           &fd, floor_g))
        goto done;
    if (act) for (size_t i = 0; i < n; i++) if (act[i]) mpfr_set_zero(g[i], +1);
    fm_mpfr_norm2(gn, g, n);
    for (int it = 0; it < FM_POLISH_MAX && !mpfr_zero_p(gn); it++) {
        /* A difference gradient at its rounding level is noise: another step
         * cannot gain, so stop without paying for the trial. */
        if (fd) {
            mpfr_mul_2ui(tmp, floor_g, 1, MPFR_RNDN);
            if (mpfr_cmp(gn, tmp) <= 0) break;
        }
        for (size_t i = 0; i < n; i++) {           /* d = -H g */
            mpfr_set_zero(d[i], +1);
            for (size_t j = 0; j < n; j++) {
                mpfr_mul(tmp, H[i * n + j], g[j], MPFR_RNDN);
                mpfr_sub(d[i], d[i], tmp, MPFR_RNDN);
            }
            mpfr_add(xt[i], x[i], d[i], MPFR_RNDN);
        }
        if (!fm_polish_gradient_mpfr(f, binds, g_exprs, xt, n, opts, hadj, gt)) break;
        if (act) for (size_t i = 0; i < n; i++) if (act[i]) mpfr_set_zero(gt[i], +1);
        fm_mpfr_norm2(gtn, gt, n);
        if (!mpfr_number_p(gtn) || mpfr_cmp(gtn, gn) >= 0) break;
        if (!fm_eval_scalar_mpfr(f, binds, xt, n, opts, ft)) break;
        /* f may not rise above its resolution: 2^-(p-16) (|f| + 1) */
        mpfr_abs(slack, fx, MPFR_RNDN);
        mpfr_add_ui(slack, slack, 1, MPFR_RNDN);
        mpfr_mul_2si(slack, slack, -(p - 16), MPFR_RNDN);
        mpfr_add(slack, slack, fx, MPFR_RNDN);
        if (mpfr_cmp(ft, slack) > 0) break;
        /* accept; BFGS update with s = d, y = gt - g */
        for (size_t i = 0; i < n; i++) {
            mpfr_set(s_v[i], d[i], MPFR_RNDN);
            mpfr_sub(y_v[i], gt[i], g[i], MPFR_RNDN);
        }
        mpfr_set_zero(sy, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_mul(tmp, s_v[i], y_v[i], MPFR_RNDN);
            mpfr_add(sy, sy, tmp, MPFR_RNDN);
        }
        fm_mpfr_norm2(thr, s_v, n);
        fm_mpfr_norm2(tmp, y_v, n);
        mpfr_mul(thr, thr, tmp, MPFR_RNDN);
        mpfr_mul_2si(thr, thr, -p, MPFR_RNDN);
        if (mpfr_sgn(sy) > 0 && mpfr_cmp(sy, thr) > 0)
            fm_bfgs_inverse_update_mpfr(H, s_v, y_v, sy, Hy, n, bits);
        for (size_t i = 0; i < n; i++) {
            mpfr_set(x[i], xt[i], MPFR_RNDN);
            mpfr_set(g[i], gt[i], MPFR_RNDN);
        }
        mpfr_set(fx, ft, MPFR_RNDN);
        any = true;
        mpfr_mul_2ui(tmp, gtn, 1, MPFR_RNDN);
        bool stalled = mpfr_cmp(tmp, gn) > 0;      /* |g| fell by less than 2 */
        mpfr_set(gn, gtn, MPFR_RNDN);
        if (stalled) break;
    }
done:
    g_fm_quiet = saved_quiet;
    mpfr_clears(gn, gtn, ft, slack, sy, thr, tmp, floor_g, (mpfr_ptr)0);
    free(hadj);
    return any;
}

/* A gradient for the difference Hessian: symbolic when available, else the
 * central difference.  The Hessian only steers the Newton steps of the polish,
 * so its relative error 2^(-p/3) (a central-difference gradient to 2^(-2p/3)
 * differenced over 2^(-p/3)) costs nothing in the polished digits -- at a
 * quarter of the evaluations of the order-8 polish gradient. */
static bool fm_curvature_gradient_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                                       mpfr_t* x, size_t n, const FmOpts* opts,
                                       mpfr_t* g_out) {
    if (g_exprs && fm_eval_gradient_mpfr(g_exprs, binds, (mpfr_t const*)x, n, opts, g_out))
        return true;
    return fm_grad_finite_diff_mpfr_ord(f, binds, (mpfr_t const*)x, n, opts, 2, NULL, g_out);
}

/* See findmin_internal.h. */
bool fm_gradient_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                      mpfr_t* x, size_t n, const FmOpts* opts, mpfr_t* g_out) {
    if (g_exprs && fm_eval_gradient_mpfr(g_exprs, binds, (mpfr_t const*)x, n, opts, g_out))
        return true;
    return fm_grad_finite_diff_mpfr(f, binds, (mpfr_t const*)x, n, opts, g_out);
}

/* See findmin_internal.h. */
bool fm_eval_hessian_mpfr(Expr*** H_exprs, FmVarBind* binds, mpfr_t* x, size_t n,
                          const FmOpts* opts, mpfr_t* H_out) {
    if (!H_exprs || n == 0) return false;
    long bits = opts->wp_bits;
    Expr** xv = (Expr**)malloc(sizeof(Expr*) * n);
    if (!xv) return false;
    for (size_t i = 0; i < n; i++) xv[i] = expr_new_mpfr_copy(x[i]);
    bool ok = true;
    /* the Hessian of a smooth f is symmetric: evaluate the upper triangle */
    for (size_t i = 0; i < n && ok; i++)
        for (size_t j = i; j < n && ok; j++) {
            Expr* hij = fm_eval_with_bindings(H_exprs[i][j], binds, xv, n,
                                              opts->eval_monitor, fm_numeric_spec(opts));
            ok = hij && fm_mpfr_extract_real(hij, bits, H_out[i * n + j])
              && mpfr_number_p(H_out[i * n + j]);
            expr_free(hij);
            if (ok && j != i) mpfr_set(H_out[j * n + i], H_out[i * n + j], MPFR_RNDN);
        }
    for (size_t i = 0; i < n; i++) expr_free(xv[i]);
    free(xv);
    return ok;
}

/* See findmin_internal.h. */
bool fm_fd_hessian_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                        mpfr_t* x, size_t n, const FmOpts* opts,
                        const bool* act, mpfr_t* A) {
    long bits = opts->wp_bits;
    long p = numeric_width_precision_bits(bits);
    mpfr_t* gp = fm_mpfr_array(n, bits);
    mpfr_t* xp = fm_mpfr_array(n, bits);
    mpfr_t* gc = fm_mpfr_array(n, bits);
    mpfr_t h, t;
    mpfr_inits2(bits, h, t, (mpfr_ptr)0);
    bool saved_quiet = g_fm_quiet;
    g_fm_quiet = true;
    bool ok = fm_curvature_gradient_mpfr(f, binds, g_exprs, x, n, opts, gc);
    for (size_t i = 0; i < n; i++) mpfr_set(xp[i], x[i], MPFR_RNDN);
    for (size_t j = 0; j < n && ok; j++) {
        if (act && act[j]) {                 /* a held coordinate: no column */
            for (size_t i = 0; i < n; i++) mpfr_set_zero(A[i * n + j], +1);
            continue;
        }
        mpfr_abs(h, x[j], MPFR_RNDN);
        mpfr_add_ui(h, h, 1, MPFR_RNDN);
        mpfr_mul_2si(h, h, -(p / 3), MPFR_RNDN);
        mpfr_add(xp[j], x[j], h, MPFR_RNDN);
        mpfr_sub(h, xp[j], x[j], MPFR_RNDN);
        ok = fm_curvature_gradient_mpfr(f, binds, g_exprs, xp, n, opts, gp);
        for (size_t i = 0; i < n && ok; i++) {
            mpfr_sub(A[i * n + j], gp[i], gc[i], MPFR_RNDN);
            mpfr_div(A[i * n + j], A[i * n + j], h, MPFR_RNDN);
        }
        mpfr_set(xp[j], x[j], MPFR_RNDN);
    }
    g_fm_quiet = saved_quiet;
    if (ok)                                  /* symmetrise */
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++) {
                if (act && (act[i] || act[j])) continue;
                mpfr_add(t, A[i * n + j], A[j * n + i], MPFR_RNDN);
                mpfr_div_2ui(t, t, 1, MPFR_RNDN);
                mpfr_set(A[i * n + j], t, MPFR_RNDN);
                mpfr_set(A[j * n + i], t, MPFR_RNDN);
            }
    mpfr_clears(h, t, (mpfr_ptr)0);
    fm_mpfr_array_free(gp, n); fm_mpfr_array_free(xp, n); fm_mpfr_array_free(gc, n);
    return ok;
}

/* The inverse Hessian at x into H (n*n), for the polish: the exact Hessian
 * when H_exprs is given and evaluates there, else a difference Hessian
 * (fm_fd_hessian_mpfr).  A coordinate held on a bound (act[i]) is decoupled
 * -- its row and column of the inverse are zero, so the polish steps leave it
 * where it is.  Inverted by Gauss-Jordan.  False when a gradient fails or the
 * (reduced) Hessian is not positive definite (a pivot <= 0). */
static bool fm_inverse_hessian_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                                    Expr*** H_exprs, mpfr_t* x, size_t n,
                                    const FmOpts* opts, const bool* act, mpfr_t* H) {
    long bits = opts->wp_bits;
    mpfr_t* A  = fm_mpfr_array(n * n, bits);
    mpfr_t t, piv;
    mpfr_inits2(bits, t, piv, (mpfr_ptr)0);
    bool saved_quiet = g_fm_quiet;
    g_fm_quiet = true;
    bool ok = fm_eval_hessian_mpfr(H_exprs, binds, x, n, opts, A)
           || fm_fd_hessian_mpfr(f, binds, g_exprs, x, n, opts, act, A);
    g_fm_quiet = saved_quiet;
    if (ok) {
        if (act)
            for (size_t i = 0; i < n; i++) if (act[i])
                for (size_t j = 0; j < n; j++) {
                    mpfr_set_ui(A[i * n + j], i == j ? 1 : 0, MPFR_RNDN);
                    mpfr_set_ui(A[j * n + i], i == j ? 1 : 0, MPFR_RNDN);
                }
        for (size_t i = 0; i < n * n; i++) mpfr_set_zero(H[i], +1);
        for (size_t i = 0; i < n; i++) mpfr_set_ui(H[i * n + i], 1, MPFR_RNDN);
        /* Gauss-Jordan without pivoting: a positive-definite A has positive
         * pivots, and a non-positive one declines */
        for (size_t c = 0; c < n && ok; c++) {
            mpfr_set(piv, A[c * n + c], MPFR_RNDN);
            if (!(mpfr_sgn(piv) > 0) || !mpfr_number_p(piv)) { ok = false; break; }
            for (size_t j = 0; j < n; j++) {
                mpfr_div(A[c * n + j], A[c * n + j], piv, MPFR_RNDN);
                mpfr_div(H[c * n + j], H[c * n + j], piv, MPFR_RNDN);
            }
            for (size_t r = 0; r < n; r++) {
                if (r == c || mpfr_zero_p(A[r * n + c])) continue;
                mpfr_set(piv, A[r * n + c], MPFR_RNDN);
                for (size_t j = 0; j < n; j++) {
                    mpfr_mul(t, piv, A[c * n + j], MPFR_RNDN);
                    mpfr_sub(A[r * n + j], A[r * n + j], t, MPFR_RNDN);
                    mpfr_mul(t, piv, H[c * n + j], MPFR_RNDN);
                    mpfr_sub(H[r * n + j], H[r * n + j], t, MPFR_RNDN);
                }
            }
        }
        if (ok && act)
            for (size_t i = 0; i < n; i++) if (act[i])
                for (size_t j = 0; j < n; j++) {
                    mpfr_set_zero(H[i * n + j], +1);
                    mpfr_set_zero(H[j * n + i], +1);
                }
    }
    mpfr_clears(t, piv, (mpfr_ptr)0);
    fm_mpfr_array_free(A, n * n);
    return ok;
}

/* See findmin_internal.h. */
bool fm_polish_min_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs, Expr*** H_exprs,
                        size_t n, const FmOpts* opts, const FmBox* boxes,
                        mpfr_t* x, mpfr_t fx) {
    if (n == 0) return false;
    long bits = opts->wp_bits;
    /* A coordinate ON a bound of its box is held there and the polish runs
     * on the others (one variable: nothing is left, as after a Brent search
     * that ended on its bound). */
    bool* act = NULL;
    size_t nact = 0;
    if (fm_box_touched_mpfr(x, n, boxes)) {
        act = (bool*)calloc(n, sizeof(bool));
        if (!act) return false;
        mpfr_t bnd; mpfr_init2(bnd, bits);
        for (size_t i = 0; i < n; i++) {
            if (boxes[i].has_lo) {
                fm_box_bound_mpfr(&boxes[i], false, bnd);
                if (mpfr_cmp(x[i], bnd) <= 0) act[i] = true;
            }
            if (!act[i] && boxes[i].has_hi) {
                fm_box_bound_mpfr(&boxes[i], true, bnd);
                if (mpfr_cmp(x[i], bnd) >= 0) act[i] = true;
            }
            if (act[i]) nact++;
        }
        mpfr_clear(bnd);
        if (nact == n) { free(act); return false; }
    }
    /* The polish is an unconstrained quasi-Newton step on grad f = 0.  A
     * point just inside a bound whose minimum lies beyond it (Brent ends a
     * tolerance short of the bound) is no stationary point, and the polish
     * walked straight through the bound to the unconstrained minimum
     * (FindMinimum[(x - 3)^2, {x, 0.5, 0, 1}, WorkingPrecision -> 20] gave
     * x -> 3.).  Keep the input when the polished point leaves the box. */
    mpfr_t* x_in = fm_mpfr_array(n, bits);
    mpfr_t fx_in; mpfr_init2(fx_in, bits);
    for (size_t i = 0; i < n; i++) mpfr_set(x_in[i], x[i], MPFR_RNDN);
    mpfr_set(fx_in, fx, MPFR_RNDN);
    mpfr_t* g  = fm_mpfr_array(n, bits);
    mpfr_t* H  = fm_mpfr_array(n * n, bits);
    mpfr_t* s1 = fm_mpfr_array(n, bits);
    mpfr_t* s2 = fm_mpfr_array(n, bits);
    mpfr_t* s3 = fm_mpfr_array(n, bits);
    mpfr_t* s4 = fm_mpfr_array(n, bits);
    mpfr_t* s5 = fm_mpfr_array(n, bits);
    mpfr_t* s6 = fm_mpfr_array(n, bits);
    bool better = false;
    if (fm_inverse_hessian_mpfr(f, binds, g_exprs, H_exprs, x, n, opts, act, H))
        better = fm_bfgs_polish_mpfr(f, binds, g_exprs, n, opts, act, x, g, fx, H,
                                     s1, s2, s3, s4, s5, s6);
    if (!fm_in_box_mpfr(x, n, boxes)) {
        for (size_t i = 0; i < n; i++) mpfr_set(x[i], x_in[i], MPFR_RNDN);
        mpfr_set(fx, fx_in, MPFR_RNDN);
        better = false;
    }
    fm_mpfr_array_free(x_in, n); mpfr_clear(fx_in);
    fm_mpfr_array_free(g, n); fm_mpfr_array_free(H, n * n);
    fm_mpfr_array_free(s1, n); fm_mpfr_array_free(s2, n); fm_mpfr_array_free(s3, n);
    fm_mpfr_array_free(s4, n); fm_mpfr_array_free(s5, n); fm_mpfr_array_free(s6, n);
    free(act);
    return better;
}

/* See findmin_internal.h. */
bool fm_eval_at_mpfr(Expr* f, FmVarBind* binds, mpfr_t* x, size_t n,
                     const FmOpts* opts, mpfr_t out) {
    return fm_eval_scalar_mpfr(f, binds, x, n, opts, out);
}

/* BFGS at MPFR precision. Constraints / penalty paths are NOT supported
 * yet at MPFR (a follow-up will lift the existing penalty machinery
 * to mpfr_t when there's user demand); callers must route through the
 * machine-precision path when general constraints are present. */
bool fm_run_bfgs_mpfr(Expr* f, Expr** vars, size_t n,
                             FmVarBind* binds, Expr** g_exprs,
                             mpfr_t* x, /* in/out */
                             const FmBox* boxes,
                             const FmOpts* opts,
                             mpfr_t fx_out) {
    (void)vars;
    long bits = opts->wp_bits;
    mpfr_t* H = fm_mpfr_array(n * n, bits);
    mpfr_t* g = fm_mpfr_array(n, bits);
    mpfr_t* g_new = fm_mpfr_array(n, bits);
    mpfr_t* d = fm_mpfr_array(n, bits);
    mpfr_t* x_new = fm_mpfr_array(n, bits);
    mpfr_t* s_v = fm_mpfr_array(n, bits);
    mpfr_t* y_v = fm_mpfr_array(n, bits);
    mpfr_t* Hy = fm_mpfr_array(n, bits);
    mpfr_t* pg = fm_mpfr_array(n, bits);          /* projected gradient */
    bool* act = (bool*)calloc(n ? n : 1, sizeof(bool));
    mpfr_t fx, fx_new, alpha, g_dot_d, gnorm, tol_acc, tol_prec;
    mpfr_t tmp, sy, rho, yHy, coef, max_step, max_x;
    mpfr_init2(fx, bits); mpfr_init2(fx_new, bits);
    mpfr_init2(alpha, bits); mpfr_init2(g_dot_d, bits);
    mpfr_init2(gnorm, bits); mpfr_init2(tol_acc, bits); mpfr_init2(tol_prec, bits);
    mpfr_init2(tmp, bits); mpfr_init2(sy, bits); mpfr_init2(rho, bits);
    mpfr_init2(yHy, bits); mpfr_init2(coef, bits);
    mpfr_init2(max_step, bits); mpfr_init2(max_x, bits);

    fm_tol_from_digits(tol_acc, opts->acc_goal_digits);
    fm_tol_from_digits(tol_prec, opts->prec_goal_digits);

    /* H ← I. */
    for (size_t i = 0; i < n * n; i++) mpfr_set_zero(H[i], +1);
    for (size_t i = 0; i < n; i++) mpfr_set_ui(H[i * n + i], 1, MPFR_RNDN);
    if (boxes) fm_project_box_mpfr(x, n, boxes);

    bool ok = false;
    bool converged = false, ls_failed = false;
    bool h_curved = false;            /* H has had a BFGS update */
    if (!fm_eval_scalar_mpfr(f, binds, x, n, opts, fx)) goto cleanup;

    bool got_grad = g_exprs
        && fm_eval_gradient_mpfr(g_exprs, binds, (mpfr_t const*)x, n, opts, g);
    if (!got_grad) got_grad = fm_grad_finite_diff_mpfr(f, binds, (mpfr_t const*)x, n, opts, g);
    if (!got_grad) {
        fm_warn(g_fm_name, "nlnum", "MPFR gradient evaluation failed at start point");
        goto cleanup;
    }
    for (int64_t k = 0; k < opts->max_iter; k++) {
        /* The projected gradient: a coordinate on a bound whose gradient
         * pushes it further out is held there (active), and only the free
         * coordinates' gradient has to vanish.  On the full gradient a
         * minimum on a bound never converged -- every step was projected
         * back, the line search could not decrease f, and the run ended in
         * FindMinimum::lstol (FindMinimum[{(x-3)^2 + (y-1)^2, x <= 1}, {x, y},
         * WorkingPrecision -> 30]). */
        for (size_t i = 0; i < n; i++) {
            act[i] = false;
            if (!boxes) continue;
            if (boxes[i].has_lo && mpfr_sgn(g[i]) > 0) {
                fm_box_bound_mpfr(&boxes[i], false, tmp);
                if (mpfr_cmp(x[i], tmp) <= 0) act[i] = true;
            }
            if (!act[i] && boxes[i].has_hi && mpfr_sgn(g[i]) < 0) {
                fm_box_bound_mpfr(&boxes[i], true, tmp);
                if (mpfr_cmp(x[i], tmp) >= 0) act[i] = true;
            }
        }
        for (size_t i = 0; i < n; i++) {
            if (act[i]) mpfr_set_zero(pg[i], +1);
            else        mpfr_set(pg[i], g[i], MPFR_RNDN);
        }
        /* ‖P g‖₂ < tol_acc. */
        fm_mpfr_norm2(gnorm, pg, n);
        if (mpfr_cmp(gnorm, tol_acc) < 0) { converged = true; break; }

        /* d = -H P g on the free coordinates. */
        for (size_t i = 0; i < n; i++) {
            mpfr_set_zero(d[i], +1);
            if (act[i]) continue;
            for (size_t j = 0; j < n; j++) {
                mpfr_mul(tmp, H[i * n + j], pg[j], MPFR_RNDN);
                mpfr_add(d[i], d[i], tmp, MPFR_RNDN);
            }
            mpfr_neg(d[i], d[i], MPFR_RNDN);
        }
        mpfr_set_zero(g_dot_d, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_mul(tmp, g[i], d[i], MPFR_RNDN);
            mpfr_add(g_dot_d, g_dot_d, tmp, MPFR_RNDN);
        }
        if (mpfr_sgn(g_dot_d) >= 0) {
            /* Reset H to I, fall back to (projected) steepest descent. */
            for (size_t i = 0; i < n * n; i++) mpfr_set_zero(H[i], +1);
            for (size_t i = 0; i < n; i++) mpfr_set_ui(H[i * n + i], 1, MPFR_RNDN);
            for (size_t i = 0; i < n; i++) mpfr_neg(d[i], pg[i], MPFR_RNDN);
            mpfr_set_zero(g_dot_d, +1);
            for (size_t i = 0; i < n; i++) {
                mpfr_mul(tmp, g[i], d[i], MPFR_RNDN);
                mpfr_add(g_dot_d, g_dot_d, tmp, MPFR_RNDN);
            }
        }

        bool ls_ok = fm_line_search_mpfr(f, binds, n,
                                         (mpfr_t const*)x, (mpfr_t const*)d,
                                         (mpfr_t const*)g,
                                         fx, g_dot_d, boxes, opts,
                                         alpha, fx_new, x_new);
        if (!ls_ok) {
            /* Reported after the polish below, and only if it cannot
             * reduce the gradient either: a line search on f fails by
             * construction once f's changes fall under its resolution,
             * which is where x still has half its digits to gain. */
            ls_failed = true;
            break;
        }
        fm_fire_monitor(opts->step_monitor);

        /* max step + max |x|. */
        mpfr_set_zero(max_step, +1);
        mpfr_set_zero(max_x, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_sub(tmp, x_new[i], x[i], MPFR_RNDN); mpfr_abs(tmp, tmp, MPFR_RNDN);
            if (mpfr_cmp(tmp, max_step) > 0) mpfr_set(max_step, tmp, MPFR_RNDN);
            mpfr_abs(tmp, x_new[i], MPFR_RNDN);
            if (mpfr_cmp(tmp, max_x) > 0) mpfr_set(max_x, tmp, MPFR_RNDN);
        }

        bool got_ng = g_exprs
            && fm_eval_gradient_mpfr(g_exprs, binds, (mpfr_t const*)x_new, n, opts, g_new);
        if (!got_ng) got_ng = fm_grad_finite_diff_mpfr(f, binds, (mpfr_t const*)x_new, n, opts, g_new);
        if (!got_ng) {
            fm_warn(g_fm_name, "nlnum", "MPFR gradient failed in iteration");
            for (size_t i = 0; i < n; i++) mpfr_set(x[i], x_new[i], MPFR_RNDN);
            mpfr_set(fx, fx_new, MPFR_RNDN);
            break;
        }

        /* s = x_new - x; y = g_new - g; sy = s·y. */
        for (size_t i = 0; i < n; i++) {
            mpfr_sub(s_v[i], x_new[i], x[i], MPFR_RNDN);
            mpfr_sub(y_v[i], g_new[i], g[i], MPFR_RNDN);
        }
        mpfr_set_zero(sy, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_mul(tmp, s_v[i], y_v[i], MPFR_RNDN);
            mpfr_add(sy, sy, tmp, MPFR_RNDN);
        }
        /* Curvature condition, RELATIVE: s.y > 2^-p |s| |y|.  An absolute
         * 1e-12 skipped every update once |s| fell below 1e-6, so the
         * iteration lost its curvature information exactly where it had to
         * converge fast and crawled to MaxIterations at a dozen digits. */
        mpfr_t sy_thresh; mpfr_init2(sy_thresh, bits);
        fm_mpfr_norm2(sy_thresh, s_v, n);
        fm_mpfr_norm2(tmp, y_v, n);
        mpfr_mul(sy_thresh, sy_thresh, tmp, MPFR_RNDN);
        mpfr_mul_2si(sy_thresh, sy_thresh, -numeric_width_precision_bits(bits), MPFR_RNDN);
        if (mpfr_sgn(sy) > 0 && mpfr_cmp(sy, sy_thresh) > 0) {
            fm_bfgs_inverse_update_mpfr(H, s_v, y_v, sy, Hy, n, bits);
            h_curved = true;
        }
        mpfr_clear(sy_thresh);

        for (size_t i = 0; i < n; i++) {
            mpfr_set(x[i], x_new[i], MPFR_RNDN);
            mpfr_set(g[i], g_new[i], MPFR_RNDN);
        }
        mpfr_set(fx, fx_new, MPFR_RNDN);

        /* PrecisionGoal: |step| < tol_prec * |x|. */
        mpfr_t scale; mpfr_init2(scale, bits);
        mpfr_mul(scale, tol_prec, max_x, MPFR_RNDN);
        bool small = (mpfr_cmp(max_step, scale) < 0);
        mpfr_clear(scale);
        if (small) { converged = true; break; }
    }
    if ((converged || ls_failed) && !fm_box_touched_mpfr(x, n, boxes)) {
        /* pg holds a copy of x across the (unconstrained) polish, which is
         * undone if it leaves the box (see fm_polish_min_mpfr) */
        for (size_t i = 0; i < n; i++) mpfr_set(pg[i], x[i], MPFR_RNDN);
        mpfr_set(fx_new, fx, MPFR_RNDN);
        /* A start already within AccuracyGoal of the minimiser -- the machine
         * minimiser a WorkingPrecision NMinimize refines -- converges before
         * any BFGS update, and the polish's Newton steps with H = I are
         * gradient steps: on (x - 1/3)^2 the step -g overshoots to the mirror
         * point, |g| does not fall, and the double 0.33333333333333331483
         * came back as 30 digits.  Give the polish the difference Hessian it
         * gets after a Brent search (fm_polish_min_mpfr). */
        if (!h_curved && !fm_inverse_hessian_mpfr(f, binds, g_exprs, NULL, x, n, opts, NULL, H)) {
            for (size_t i = 0; i < n * n; i++) mpfr_set_zero(H[i], +1);   /* back to I */
            for (size_t i = 0; i < n; i++) mpfr_set_ui(H[i * n + i], 1, MPFR_RNDN);
        }
        bool better = fm_bfgs_polish_mpfr(f, binds, g_exprs, n, opts, NULL, x, g, fx, H,
                                          x_new, g_new, d, s_v, y_v, Hy);
        if (better && !fm_in_box_mpfr(x, n, boxes)) {
            for (size_t i = 0; i < n; i++) mpfr_set(x[i], pg[i], MPFR_RNDN);
            mpfr_set(fx, fx_new, MPFR_RNDN);
            better = false;
        }
        if (better) ls_failed = false;
    } else if (converged || ls_failed) {
        /* A minimum with coordinates on bounds: polish the free ones with
         * those held (the full polish above would move them off the bound
         * and be undone, leaving the free coordinates at half the working
         * digits). */
        if (fm_polish_min_mpfr(f, binds, g_exprs, NULL, n, opts, boxes, x, fx))
            ls_failed = false;
    }
    if (ls_failed)
        fm_warn_lstol(opts);
    mpfr_set(fx_out, fx, MPFR_RNDN);
    ok = true;
cleanup:
    fm_mpfr_array_free(H, n * n);
    fm_mpfr_array_free(g, n);
    fm_mpfr_array_free(g_new, n);
    fm_mpfr_array_free(d, n);
    fm_mpfr_array_free(x_new, n);
    fm_mpfr_array_free(s_v, n);
    fm_mpfr_array_free(y_v, n);
    fm_mpfr_array_free(Hy, n);
    fm_mpfr_array_free(pg, n);
    free(act);
    mpfr_clears(fx, fx_new, alpha, g_dot_d, gnorm, tol_acc, tol_prec,
                tmp, sy, rho, yHy, coef, max_step, max_x, (mpfr_ptr)0);
    return ok;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ *
 *  Variable spec parsing                                              *
 * ------------------------------------------------------------------ */

size_t fm_box_binding_mask(const double* x, const double* g, size_t n,
                           const FmBox* boxes, bool* act) {
    size_t cnt = 0;
    for (size_t i = 0; i < n; i++) {
        act[i] = false;
        if (!boxes) continue;
        if (boxes[i].has_lo && g[i] > 0.0
            && x[i] <= boxes[i].lo + 1e-12 * (1.0 + fabs(boxes[i].lo))) act[i] = true;
        if (boxes[i].has_hi && g[i] < 0.0
            && x[i] >= boxes[i].hi - 1e-12 * (1.0 + fabs(boxes[i].hi))) act[i] = true;
        if (act[i]) cnt++;
    }
    return cnt;
}

bool fm_symbol_is_free(Expr* s) {
    if (!s || s->type != EXPR_SYMBOL) return false;
    if (expr_is_numeric_quantity(s)) return false;       /* Pi, E, Degree, ... */
    Expr* ev = eval_and_free(expr_copy(s));
    bool is_free = ev && expr_eq(ev, s);
    expr_free(ev);
    return is_free;
}

/* A "variable atom": a bare symbol x, or an indexed accessor v[k] (a function
 * with a symbol head other than List). Indexed accessors are rewritten to fresh
 * scalar symbols before the solver runs (see the driver's normalization), so the
 * whole symbol-keyed machinery applies unchanged. */
bool fm_is_var_atom(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return true;
    /* An indexed accessor v[k] -- but never a numeric quantity: the held
     * spec {p, -1/10, 1/10} carries Times[-1, Power[10, -1]] and
     * Power[10, -1], which are starting values, not two more variables. */
    if (!(e->type == EXPR_FUNCTION
          && e->data.function.head->type == EXPR_SYMBOL
          && e->data.function.head->data.symbol.name != SYM_List
          && !expr_is_numeric_quantity(e)))
        return false;
    /* A call to a kernel builtin (N[1, 30], Sqrt[2], ...) is a starting value
     * waiting to be evaluated, never an indexed variable: the held spec
     * {x, N[1, 30]} must not read as the two variables x and N[1, 30]. */
    SymbolDef* hd = symtab_lookup(e->data.function.head->data.symbol.name);
    return !(hd && hd->builtin_func);
}

FmSpecKind fm_parse_var_spec(Expr* spec, Expr** var_out,
                                    Expr** x0_out, Expr** x1_out,
                                    Expr** xmin_out, Expr** xmax_out) {
    *var_out = NULL;
    *x0_out = *x1_out = *xmin_out = *xmax_out = NULL;
    if (!spec) return FM_SPEC_BAD;
    if (fm_is_var_atom(spec)) {
        /* Bare variable atom, e.g. a FindMinimum[f, {x, y, ...}] entry, or an
         * indexed accessor v[k]. Default x0 = 1.0 to match Mathematica and to
         * avoid the common pitfall of starting at the saddle/critical point of
         * oscillatory functions (Sin[x] Sin[2y], Cos[...]+Sin[...] etc. all have
         * a vanishing gradient at the origin, which trivially "converges" the
         * inner solver). */
        *var_out = spec;
        *x0_out = expr_new_real(1.0);
        return FM_SPEC_VAR_ONLY;
    }
    if (spec->type != EXPR_FUNCTION) return FM_SPEC_BAD;
    if (spec->data.function.head->type != EXPR_SYMBOL) return FM_SPEC_BAD;
    if (spec->data.function.head->data.symbol.name != SYM_List) return FM_SPEC_BAD;

    size_t n = spec->data.function.arg_count;
    if (n < 1 || n > 4) return FM_SPEC_BAD;

    Expr* var = spec->data.function.args[0];
    if (!fm_is_var_atom(var)) return FM_SPEC_BAD;
    *var_out = var;

    if (n == 1) {
        /* {x} with no initial value: same default as bare-symbol form. */
        *x0_out = expr_new_real(1.0);
        return FM_SPEC_VAR_ONLY;
    }
    Expr* x0_raw = spec->data.function.args[1];
    if (x0_raw->type == EXPR_FUNCTION
        && x0_raw->data.function.head->type == EXPR_SYMBOL
        && x0_raw->data.function.head->data.symbol.name == SYM_List) {
        fm_warn(g_fm_name, "vecvar", "vector-valued variables are not yet supported");
        return FM_SPEC_BAD;
    }
    *x0_out = eval_and_free(expr_copy(x0_raw));
    if (n == 2) return FM_SPEC_SINGLE;
    if (n == 3) {
        *x1_out = eval_and_free(expr_copy(spec->data.function.args[2]));
        return FM_SPEC_TWO_START;
    }
    *xmin_out = eval_and_free(expr_copy(spec->data.function.args[2]));
    *xmax_out = eval_and_free(expr_copy(spec->data.function.args[3]));
    return FM_SPEC_BRACKET;
}

/* ------------------------------------------------------------------ *
 *  Constraint parsing                                                 *
 * ------------------------------------------------------------------ */

/* Try to interpret `cmp` as `var op const` or `const op var`, where var is
 * one of the iteration variables. On success update box[vidx]. Returns
 * true if recognised AS a box constraint. */
static bool fm_try_box_from_compare(Expr* cmp, Expr** vars, size_t nvars,
                                    FmBox* boxes) {
    if (cmp->type != EXPR_FUNCTION || cmp->data.function.arg_count != 2) return false;
    Expr* head = cmp->data.function.head;
    if (head->type != EXPR_SYMBOL) return false;
    const char* op = head->data.symbol.name;
    if (op != SYM_Less && op != SYM_LessEqual
     && op != SYM_Greater && op != SYM_GreaterEqual) return false;
    Expr* a = cmp->data.function.args[0];
    Expr* b = cmp->data.function.args[1];

    /* Identify which side is a variable. */
    int64_t var_idx = -1;
    Expr* c_side = NULL;
    bool var_left = false;
    if (a->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < nvars; i++) {
            if (vars[i]->data.symbol.name == a->data.symbol.name) {
                var_idx = (int64_t)i; c_side = b; var_left = true; break;
            }
        }
    }
    if (var_idx < 0 && b->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < nvars; i++) {
            if (vars[i]->data.symbol.name == b->data.symbol.name) {
                var_idx = (int64_t)i; c_side = a; var_left = false; break;
            }
        }
    }
    if (var_idx < 0) return false;
    double c;
    if (!fm_expr_to_double_real(c_side, &c)) return false;

    /* Re-interpret op so that we describe the variable's allowed range.
     * If a bound was already recorded, tighten (intersection) rather than
     * replace. */
    bool is_le_lt = (op == SYM_LessEqual || op == SYM_Less);
    /* var <= c and c >= var bound from above; var >= c and c <= var below */
    bool upper = var_left ? is_le_lt : !is_le_lt;
    FmBox* bx = &boxes[var_idx];
    if (upper) {
        if (!bx->has_hi || c < bx->hi) { bx->hi = c; fm_box_set_exact(bx, true, c_side); }
        bx->has_hi = true;
    } else {
        if (!bx->has_lo || c > bx->lo) { bx->lo = c; fm_box_set_exact(bx, false, c_side); }
        bx->has_lo = true;
    }
    return true;
}

/* Build an Expr g_expr such that the constraint cmp is equivalent to
 *   g_expr <= 0     (inequality)
 *   g_expr == 0     (equality)
 * for use inside the penalty wrapper. Caller takes ownership of *expr_out.
 * Returns false if the constraint shape is not understood. */
bool fm_constraint_to_g(Expr* cmp, Expr** expr_out, bool* equality_out) {
    if (cmp->type != EXPR_FUNCTION || cmp->data.function.arg_count != 2) return false;
    Expr* head = cmp->data.function.head;
    if (head->type != EXPR_SYMBOL) return false;
    const char* op = head->data.symbol.name;
    Expr* lhs = cmp->data.function.args[0];
    Expr* rhs = cmp->data.function.args[1];

    /* lhs - rhs */
    Expr* diff_args[2] = { expr_copy(lhs), expr_copy(rhs) };
    Expr* lhs_minus_rhs = expr_new_function(expr_new_symbol(SYM_Subtract), diff_args, 2);

    if (op == SYM_LessEqual || op == SYM_Less) {
        /* lhs op rhs  →  lhs - rhs <= 0 */
        *expr_out = lhs_minus_rhs;
        *equality_out = false;
        return true;
    }
    if (op == SYM_GreaterEqual || op == SYM_Greater) {
        /* lhs op rhs  →  rhs - lhs <= 0  →  -(lhs - rhs) <= 0 */
        Expr* neg_args[2] = { expr_new_integer(-1), lhs_minus_rhs };
        *expr_out = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
        *equality_out = false;
        return true;
    }
    if (op == SYM_Equal) {
        *expr_out = lhs_minus_rhs;
        *equality_out = true;
        return true;
    }
    expr_free(lhs_minus_rhs);
    return false;
}

/* True if `c` is a boolean-of-comparisons tree the disjunction penalty
 * evaluator (fm_bool_penalty) understands: And / Or of {binary comparison,
 * Inequality chain}. Validated when a disjunction is collected so an
 * unsupported shape is reported as nimpl at parse time rather than silently
 * scoring every trial point infeasible during the search. */
bool fm_bool_supported(Expr* c) {
    if (!c || c->type != EXPR_FUNCTION
        || c->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = c->data.function.head->data.symbol.name;
    size_t ac = c->data.function.arg_count;
    if (h == SYM_And || h == SYM_Or) {
        if (ac == 0) return false;
        for (size_t i = 0; i < ac; i++)
            if (!fm_bool_supported(c->data.function.args[i])) return false;
        return true;
    }
    if (h == SYM_Inequality) {
        if (ac < 3 || (ac & 1u) != 1) return false;
        for (size_t k = 0; 2 * k + 2 < ac; k++)
            if (c->data.function.args[2 * k + 1]->type != EXPR_SYMBOL) return false;
        return true;
    }
    /* single binary comparison: reuse fm_constraint_to_g's acceptance test */
    Expr* g = NULL; bool eq = false;
    if (!fm_constraint_to_g(c, &g, &eq)) return false;
    expr_free(g);
    return true;
}

/* Walk an And[...] tree, an Inequality[...] node, or a single binary
 * comparison and accumulate boxes / general constraints. A top-level (or
 * And-nested) Or[...] is collected into the disjunction sink when one is
 * provided; if `disj_inout` is NULL (FindMinimum), Or is rejected as nimpl.
 * Returns false if any branch is unsupported. */
/* ------------------------------------------------------------------ *
 *  Region constraints: Element[{x, y}, Disk[]] and the like            *
 * ------------------------------------------------------------------ */

static Expr* fm_rc_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

/* The coordinates of a point spec of dimension k (a List of k numbers),
 * borrowed; NULL otherwise. */
static Expr* const* fm_rc_point(const Expr* p, size_t k) {
    if (!head_is((Expr*)p, SYM_List) || p->data.function.arg_count != k) return NULL;
    for (size_t i = 0; i < k; i++)
        if (!expr_is_numeric_quantity(p->data.function.args[i])) return NULL;
    return p->data.function.args;
}

/* sum_i ((v_i - c_i) / r_i)^2 <= 1 (r == NULL: radius rr, <= rr^2). */
static Expr* fm_rc_ellipsoid(Expr* const* v, Expr* const* c, Expr* const* r,
                             const Expr* rr, size_t k) {
    Expr** t = (Expr**)malloc(sizeof(Expr*) * k);
    for (size_t i = 0; i < k; i++) {
        Expr* dlt = fm_rc_fn2(SYM_Plus, expr_copy(v[i]), c
            ? fm_rc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(c[i])) : expr_new_integer(0));
        if (r) dlt = fm_rc_fn2(SYM_Times, dlt,
                               fm_rc_fn2(SYM_Power, expr_copy(r[i]), expr_new_integer(-1)));
        t[i] = fm_rc_fn2(SYM_Power, dlt, expr_new_integer(2));
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), t, k);
    free(t);
    Expr* rhs = r ? expr_new_integer(1)
                  : (rr ? fm_rc_fn2(SYM_Power, expr_copy((Expr*)rr), expr_new_integer(2))
                        : expr_new_integer(1));
    return fm_rc_fn2(SYM_LessEqual, sum, rhs);
}

/* lo_i <= v_i <= hi_i for every i */
static Expr* fm_rc_box(Expr* const* v, Expr* const* lo, Expr* const* hi, size_t k,
                       bool hi_is_offset) {
    Expr** t = (Expr**)malloc(sizeof(Expr*) * 2 * k);
    for (size_t i = 0; i < k; i++) {
        Expr* h = hi_is_offset ? fm_rc_fn2(SYM_Plus, expr_copy(lo[i]), expr_new_integer(1))
                               : expr_copy(hi[i]);
        t[2 * i]     = fm_rc_fn2(SYM_GreaterEqual, expr_copy(v[i]), expr_copy(lo[i]));
        t[2 * i + 1] = fm_rc_fn2(SYM_LessEqual, expr_copy(v[i]), h);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_And), t, 2 * k);
    free(t);
    return out;
}

Expr* fm_region_constraint(const Expr* pt, const Expr* region_in) {
    Expr* region = eval_and_free(expr_copy((Expr*)region_in));
    Expr* out = NULL;
    size_t k = head_is((Expr*)pt, SYM_List) ? pt->data.function.arg_count : 1;
    Expr* const* v = head_is((Expr*)pt, SYM_List) ? pt->data.function.args : (Expr* const*)&pt;
    size_t na = region && region->type == EXPR_FUNCTION ? region->data.function.arg_count : 0;
    Expr* const* ra = na ? region->data.function.args : NULL;
    if (!region || region->type != EXPR_FUNCTION || k == 0) goto done;
    if (head_is(region, SYM_Disk) || head_is(region, SYM_Ball)) {
        /* Disk[] / Ball[]: the unit disk / ball at the origin of dimension k
         * (Disk is planar); Disk[c], Disk[c, r], Disk[c, {rx, ry}] */
        if (head_is(region, SYM_Disk) && k != 2) goto done;
        if (na == 0) { out = fm_rc_ellipsoid(v, NULL, NULL, NULL, k); goto done; }
        Expr* const* c = fm_rc_point(ra[0], k);
        if (!c || na > 2) goto done;
        if (na == 1) { out = fm_rc_ellipsoid(v, c, NULL, NULL, k); goto done; }
        if (expr_is_numeric_quantity(ra[1])) { out = fm_rc_ellipsoid(v, c, NULL, ra[1], k); goto done; }
        Expr* const* r = fm_rc_point(ra[1], k);
        if (r) out = fm_rc_ellipsoid(v, c, r, NULL, k);
        goto done;
    }
    if (head_is(region, SYM_Rectangle) || head_is(region, SYM_Cuboid)) {
        if (head_is(region, SYM_Rectangle) && k != 2) goto done;
        if (na == 0) {
            Expr** z = (Expr**)malloc(sizeof(Expr*) * k);
            for (size_t i = 0; i < k; i++) z[i] = expr_new_integer(0);
            out = fm_rc_box(v, z, NULL, k, true);
            for (size_t i = 0; i < k; i++) expr_free(z[i]);
            free(z);
            goto done;
        }
        Expr* const* lo = fm_rc_point(ra[0], k);
        if (!lo || na > 2) goto done;
        if (na == 1) { out = fm_rc_box(v, lo, NULL, k, true); goto done; }
        Expr* const* hi = fm_rc_point(ra[1], k);
        if (hi) out = fm_rc_box(v, lo, hi, k, false);
        goto done;
    }
    if ((head_is(region, SYM_Triangle) || head_is(region, SYM_Polygon)) && k == 2 && na == 1
        && head_is(ra[0], SYM_List) && ra[0]->data.function.arg_count >= 3) {
        /* a convex polygon: the half-plane of every edge on the side of the
         * interior, cross(p_{j+1} - p_j, v - p_j) * orientation >= 0 */
        size_t m = ra[0]->data.function.arg_count;
        double* px = (double*)malloc(sizeof(double) * m);
        double* py = (double*)malloc(sizeof(double) * m);
        bool okp = true;
        for (size_t j = 0; j < m && okp; j++) {
            Expr* const* q = fm_rc_point(ra[0]->data.function.args[j], 2);
            okp = q && fm_expr_to_double_real(q[0], &px[j]) && fm_expr_to_double_real(q[1], &py[j]);
        }
        int sgn = 0;
        for (size_t j = 0; j < m && okp; j++) {
            size_t j1 = (j + 1) % m, j2 = (j + 2) % m;
            double cr = (px[j1] - px[j]) * (py[j2] - py[j1]) - (py[j1] - py[j]) * (px[j2] - px[j1]);
            int sj = cr > 0.0 ? 1 : cr < 0.0 ? -1 : 0;
            if (sj == 0) continue;
            if (sgn == 0) sgn = sj; else if (sj != sgn) okp = false;   /* not convex */
        }
        if (okp && sgn != 0) {
            Expr** t = (Expr**)malloc(sizeof(Expr*) * m);
            for (size_t j = 0; j < m; j++) {
                size_t j1 = (j + 1) % m;
                Expr* const* a = fm_rc_point(ra[0]->data.function.args[j], 2);
                Expr* const* b = fm_rc_point(ra[0]->data.function.args[j1], 2);
                /* (bx - ax)(y - ay) - (by - ay)(x - ax) */
                Expr* ex = fm_rc_fn2(SYM_Plus, expr_copy(b[0]), fm_rc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(a[0])));
                Expr* ey = fm_rc_fn2(SYM_Plus, expr_copy(b[1]), fm_rc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(a[1])));
                Expr* vx = fm_rc_fn2(SYM_Plus, expr_copy(v[0]), fm_rc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(a[0])));
                Expr* vy = fm_rc_fn2(SYM_Plus, expr_copy(v[1]), fm_rc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(a[1])));
                Expr* cr = fm_rc_fn2(SYM_Plus, fm_rc_fn2(SYM_Times, ex, vy),
                                     fm_rc_fn2(SYM_Times, expr_new_integer(-1), fm_rc_fn2(SYM_Times, ey, vx)));
                t[j] = fm_rc_fn2(sgn > 0 ? SYM_GreaterEqual : SYM_LessEqual,
                                 eval_and_free(cr), expr_new_integer(0));
            }
            out = expr_new_function(expr_new_symbol(SYM_And), t, m);
            free(t);
        }
        free(px); free(py);
        goto done;
    }
    if (head_is(region, SYM_Interval) && k == 1 && na == 1) {
        Expr* const* lh = fm_rc_point(ra[0], 2);
        if (lh) out = fm_rc_fn2(SYM_And, fm_rc_fn2(SYM_GreaterEqual, expr_copy(v[0]), expr_copy(lh[0])),
                                fm_rc_fn2(SYM_LessEqual, expr_copy(v[0]), expr_copy(lh[1])));
        goto done;
    }
    /* any other region RegionMember can state as inequalities over the
     * point (it adds Element[_, Reals], which says nothing here) */
    {
        Expr* pl = head_is((Expr*)pt, SYM_List) ? expr_copy((Expr*)pt)
                 : expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy((Expr*)pt) }, 1);
        Expr* rm = eval_and_free(fm_rc_fn2(SYM_RegionMember, expr_copy(region), pl));
        if (rm && !head_is(rm, SYM_RegionMember) && rm->type == EXPR_FUNCTION) out = rm;
        else expr_free(rm);
    }
done:
    expr_free(region);
    return out;
}

bool fm_collect_constraints(Expr* cons, Expr** vars, size_t nvars,
                                   FmBox* boxes,
                                   FmGenCon** gens_inout, size_t* ngens_inout,
                                   size_t* gens_cap_inout,
                                   FmDisjunction** disj_inout,
                                   size_t* ndisj_inout, size_t* disj_cap_inout) {
    if (!cons) return true;
    /* A same-operator chain, Less[lo, x, hi] (`lo < x < hi`), is handled as
     * the Inequality it abbreviates. */
    {
        Expr* chain = comparison_chain_as_inequality(cons);
        if (chain) {
            bool ok = fm_collect_constraints(chain, vars, nvars, boxes, gens_inout,
                                             ngens_inout, gens_cap_inout, disj_inout,
                                             ndisj_inout, disj_cap_inout);
            expr_free(chain);
            return ok;
        }
    }
    if (cons->type == EXPR_FUNCTION
        && cons->data.function.head->type == EXPR_SYMBOL
        && cons->data.function.head->data.symbol.name == SYM_And) {
        for (size_t i = 0; i < cons->data.function.arg_count; i++) {
            if (!fm_collect_constraints(cons->data.function.args[i], vars, nvars,
                                        boxes, gens_inout, ngens_inout,
                                        gens_cap_inout, disj_inout,
                                        ndisj_inout, disj_cap_inout)) return false;
        }
        return true;
    }
    /* Inequality[v0, op0, v1, op1, ...] — the canonical chained-comparison
     * form produced by the parser. Treat each adjacent (v_i, op_i, v_{i+1})
     * triple as a separate binary comparison and reuse the existing
     * box-or-general classifier on each. */
    if (cons->type == EXPR_FUNCTION
        && cons->data.function.head->type == EXPR_SYMBOL
        && cons->data.function.head->data.symbol.name == SYM_Inequality
        && cons->data.function.arg_count >= 3
        && (cons->data.function.arg_count & 1u) == 1) {
        size_t npairs = (cons->data.function.arg_count - 1) / 2;
        for (size_t k = 0; k < npairs; k++) {
            Expr* a  = cons->data.function.args[2*k];
            Expr* op = cons->data.function.args[2*k + 1];
            Expr* b  = cons->data.function.args[2*k + 2];
            if (op->type != EXPR_SYMBOL) {
                fm_warn(g_fm_name, "nimpl", "unsupported constraint shape");
                return false;
            }
            Expr* pair_args[2] = { expr_copy(a), expr_copy(b) };
            Expr* pair = expr_new_function(expr_new_symbol(op->data.symbol.name),
                                           pair_args, 2);
            bool ok = fm_collect_constraints(pair, vars, nvars, boxes,
                                             gens_inout, ngens_inout,
                                             gens_cap_inout, disj_inout,
                                             ndisj_inout, disj_cap_inout);
            expr_free(pair);
            if (!ok) return false;
        }
        return true;
    }
    if (cons->type == EXPR_FUNCTION
        && cons->data.function.head->type == EXPR_SYMBOL
        && cons->data.function.head->data.symbol.name == SYM_Or) {
        /* FindMinimum's gradient penalty method cannot use a non-smooth min
         * penalty, so it passes no sink and Or stays unsupported there. */
        if (!disj_inout) {
            fm_warn(g_fm_name, "nimpl",
                    "disjunctive (Or) constraints are not yet supported");
            return false;
        }
        /* The penalty walkers read chains as Inequality only. */
        Expr* norm = comparison_chains_as_inequalities(cons);
        if (!fm_bool_supported(norm)) {
            expr_free(norm);
            fm_warn(g_fm_name, "nimpl", "unsupported disjunctive constraint shape");
            return false;
        }
        if (*ndisj_inout == *disj_cap_inout) {
            size_t nc = *disj_cap_inout ? (*disj_cap_inout) * 2 : 2;
            *disj_inout = (FmDisjunction*)realloc(*disj_inout,
                                                  sizeof(FmDisjunction) * nc);
            *disj_cap_inout = nc;
        }
        (*disj_inout)[*ndisj_inout].expr = norm;
        (*ndisj_inout)++;
        return true;
    }
    /* Element[pt, region]: the region's inequalities (fm_region_constraint);
     * Element[x, Reals] says nothing.  Any other domain is unsupported. */
    if (cons->type == EXPR_FUNCTION
        && cons->data.function.head->type == EXPR_SYMBOL
        && cons->data.function.head->data.symbol.name == SYM_Element) {
        if (cons->data.function.arg_count == 2
            && cons->data.function.args[1]->type == EXPR_SYMBOL
            && cons->data.function.args[1]->data.symbol.name == SYM_Reals)
            return true;
        Expr* rc = cons->data.function.arg_count == 2
            ? fm_region_constraint(cons->data.function.args[0], cons->data.function.args[1]) : NULL;
        if (rc) {
            bool ok = fm_collect_constraints(rc, vars, nvars, boxes, gens_inout, ngens_inout,
                                             gens_cap_inout, disj_inout, ndisj_inout,
                                             disj_cap_inout);
            expr_free(rc);
            return ok;
        }
        fm_warn(g_fm_name, "nimpl", "Element / domain constraints are not yet supported");
        return false;
    }
    /* Single comparison. Try as box first. */
    if (fm_try_box_from_compare(cons, vars, nvars, boxes)) return true;
    /* Otherwise it's a general inequality or equality. */
    Expr* g_expr = NULL;
    bool eq = false;
    if (!fm_constraint_to_g(cons, &g_expr, &eq)) {
        fm_warn(g_fm_name, "nimpl", "unsupported constraint shape");
        return false;
    }
    if (*ngens_inout == *gens_cap_inout) {
        size_t nc = *gens_cap_inout ? (*gens_cap_inout) * 2 : 4;
        *gens_inout = (FmGenCon*)realloc(*gens_inout, sizeof(FmGenCon) * nc);
        *gens_cap_inout = nc;
    }
    (*gens_inout)[*ngens_inout].expr = g_expr;
    (*gens_inout)[*ngens_inout].grad_exprs = NULL;
    (*gens_inout)[*ngens_inout].equality = eq;
    (*ngens_inout)++;
    return true;
}

void fm_boxes_release(FmBox* boxes, size_t n) {
    if (!boxes) return;
    for (size_t i = 0; i < n; i++) {
        expr_free(boxes[i].lo_x); boxes[i].lo_x = NULL;
        expr_free(boxes[i].hi_x); boxes[i].hi_x = NULL;
    }
}

void fm_box_set_exact(FmBox* b, bool upper, const Expr* exact) {
    Expr** slot = upper ? &b->hi_x : &b->lo_x;
    expr_free(*slot);
    *slot = (exact && exact->type != EXPR_REAL) ? expr_copy((Expr*)exact) : NULL;
}

#ifdef USE_MPFR
void fm_box_bound_mpfr(const FmBox* b, bool upper, mpfr_t out) {
    const Expr* ex = upper ? b->hi_x : b->lo_x;
    double d = upper ? b->hi : b->lo;
    /* x <= hi: the largest number of this precision not above hi; x >= lo:
     * the smallest not below it */
    mpfr_rnd_t inward = upper ? MPFR_RNDD : MPFR_RNDU;
    if (ex) {
        int64_t rn, rd;
        if (ex->type == EXPR_INTEGER || ex->type == EXPR_BIGINT) {
            mpz_t z; mpz_init(z);
            expr_to_mpz(ex, z);
            mpfr_set_z(out, z, inward);
            mpz_clear(z);
            return;
        }
        if (ex->type == EXPR_MPFR)   { mpfr_set(out, ex->data.mpfr, inward); return; }
        if (is_rational((Expr*)ex, &rn, &rd)) {
            mpz_t zn, zd; mpq_t q;
            mpz_inits(zn, zd, (mpz_ptr)0); mpq_init(q);
            expr_to_mpz(ex->data.function.args[0], zn);
            expr_to_mpz(ex->data.function.args[1], zd);
            mpq_set_num(q, zn); mpq_set_den(q, zd); mpq_canonicalize(q);
            mpfr_set_q(out, q, inward);
            mpq_clear(q); mpz_clears(zn, zd, (mpz_ptr)0);
            return;
        }
        /* any other exact number: at 64 guard bits, then rounded inward */
        mpfr_t re, im;
        mpfr_prec_t gp = mpfr_get_prec(out) + 64;
        mpfr_inits2(gp, re, im, (mpfr_ptr)0);
        bool got = get_approx_mpfr(ex, re, im, NULL) && mpfr_zero_p(im);
        if (got) mpfr_set(out, re, inward);
        mpfr_clears(re, im, (mpfr_ptr)0);
        if (got) return;
    }
    mpfr_set_d(out, d, MPFR_RNDN);
}
#endif

/* Project x in-place to the box. */
void fm_project_box(double* x, size_t n, const FmBox* boxes) {
    for (size_t i = 0; i < n; i++) {
        if (boxes[i].has_lo && x[i] < boxes[i].lo) x[i] = boxes[i].lo;
        if (boxes[i].has_hi && x[i] > boxes[i].hi) x[i] = boxes[i].hi;
    }
}

/* Evaluate Σ max(0, g_i(x))^2 + Σ h_j(x)^2 over the general constraint
 * set. Returns false if any constraint cannot be evaluated. */
bool fm_eval_penalty(const FmGenCon* gens, size_t ngens,
                            FmVarBind* binds, const double* x, size_t n,
                            const FmOpts* opts, double* pen_out) {
    if (ngens == 0) { *pen_out = 0.0; return true; }
    double total = 0.0;
    Expr** xv = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) xv[i] = expr_new_real(x[i]);
    for (size_t k = 0; k < ngens; k++) {
        Expr* v = fm_eval_with_bindings(gens[k].expr, binds, xv, n,
                                        opts->eval_monitor,
                                        fm_numeric_spec(opts));
        double d;
        if (!v || !fm_expr_to_double_real(v, &d)) {
            expr_free(v);
            for (size_t i = 0; i < n; i++) expr_free(xv[i]);
            free(xv);
            return false;
        }
        expr_free(v);
        if (gens[k].equality)        total += d * d;
        else if (d > 0.0)            total += d * d;
    }
    for (size_t i = 0; i < n; i++) expr_free(xv[i]);
    free(xv);
    *pen_out = total;
    return true;
}

/* Augmented objective at x: f(x) + μ * penalty(x). */
bool fm_eval_augmented(Expr* f, FmVarBind* binds,
                              const double* x, size_t n,
                              const FmGenCon* gens, size_t ngens,
                              double mu, const FmOpts* opts, double* out) {
    double fv;
    if (!fm_eval_scalar(f, binds, x, n, opts, &fv)) return false;
    /* Augmented-Lagrangian branch: active only when multipliers are installed
     * for exactly this constraint set (see g_fm_al_lambda). Otherwise fall
     * through to the historical quadratic-penalty value, byte-for-byte. */
    if (g_fm_al_lambda && gens == g_fm_al_gens && ngens > 0 && mu > 0.0) {
        double aug = 0.0;
        for (size_t k = 0; k < ngens; k++) {
            double c;
            if (!fm_eval_scalar(gens[k].expr, binds, x, n, opts, &c)) return false;
            double lam = g_fm_al_lambda[k];
            if (gens[k].equality) {
                aug += lam * c + mu * c * c;
            } else {
                double s = lam + 2.0 * mu * c;
                if (s > 0.0) aug += lam * c + mu * c * c;
                else         aug += -lam * lam / (4.0 * mu);
            }
        }
        *out = g_fm_al_fscale * fv + aug;
        return true;
    }
    double pen;
    if (!fm_eval_penalty(gens, ngens, binds, x, n, opts, &pen)) return false;
    *out = fv + mu * pen;
    return true;
}

/* Gradient of the augmented objective:
 *   ∇[f + μ · (Σ_k max(0,g_k)^2 + Σ_j h_j^2)]
 * = ∇f + 2μ · Σ_k [equality ? g_k : (g_k > 0 ? g_k : 0)] · ∇g_k.
 *
 * Each constraint contributes only when "active": equalities always; pure
 * inequalities only when violated. Symbolic gradients are used when
 * available (set up by the driver); otherwise per-constraint central
 * differences fill in. The base ∇f gradient mirrors the existing solver
 * code: symbolic g_exprs if non-NULL, else FD on f. */
bool fm_eval_aug_gradient(Expr* f, Expr** g_exprs,
                                 const FmGenCon* gens, size_t ngens,
                                 double mu,
                                 FmVarBind* binds, const double* x, size_t n,
                                 const FmOpts* opts, double* g_out) {
    bool got = false;
    if (g_exprs) got = fm_eval_gradient(g_exprs, binds, x, n, opts, g_out);
    if (!got) {
        if (!fm_grad_finite_diff(f, binds, x, n, opts, g_out)) return false;
    }
    if (mu <= 0.0 || !gens || ngens == 0) return true;

    bool use_al = (g_fm_al_lambda && gens == g_fm_al_gens);
    if (use_al && g_fm_al_fscale != 1.0)
        for (size_t i = 0; i < n; i++) g_out[i] *= g_fm_al_fscale;
    double* gk_grad = (double*)malloc(sizeof(double) * n);
    if (!gk_grad) return false;
    for (size_t k = 0; k < ngens; k++) {
        double gk;
        if (!fm_eval_scalar(gens[k].expr, binds, x, n, opts, &gk)) {
            free(gk_grad);
            return false;
        }
        /* Augmented-Lagrangian active value a_k, whose ∇ contribution is a_k·∇c_k.
         * With λ_k == 0 this is exactly the quadratic-penalty coefficient
         * 2μ·gk (equality) / 2μ·gk when gk>0 (inequality), so the non-AL path is
         * unchanged. Inequalities contribute only when s_k = λ_k + 2μ·gk > 0. */
        double lam = use_al ? g_fm_al_lambda[k] : 0.0;
        double a_k;
        if (gens[k].equality) {
            a_k = lam + 2.0 * mu * gk;
        } else {
            double s = lam + 2.0 * mu * gk;
            if (s <= 0.0) continue;
            a_k = s;
        }
        bool grad_ok = false;
        if (gens[k].grad_exprs) {
            grad_ok = fm_eval_gradient(gens[k].grad_exprs, binds, x, n, opts, gk_grad);
        }
        if (!grad_ok) {
            grad_ok = fm_grad_finite_diff(gens[k].expr, binds, x, n, opts, gk_grad);
        }
        if (!grad_ok) {
            free(gk_grad);
            return false;
        }
        for (size_t i = 0; i < n; i++) g_out[i] += a_k * gk_grad[i];
    }
    free(gk_grad);
    return true;
}

/* ------------------------------------------------------------------ *
 *  Line search (backtracking with Armijo)                             *
 * ------------------------------------------------------------------ */

/* Given x, descent direction d, gradient g, and current f0, find an
 * alpha satisfying the Armijo condition. The augmented objective handles
 * f + μ * penalty; pass mu == 0.0 and gens == NULL for plain f.
 * Result: *alpha_out, *f_out (function value at x + alpha*d).
 * Optionally projects after the step (box constraints). */
bool fm_line_search(Expr* f, FmVarBind* binds, size_t n,
                           const double* x, const double* d,
                           double f0, double g_dot_d,
                           const FmGenCon* gens, size_t ngens, double mu,
                           const FmBox* boxes,
                           const FmOpts* opts,
                           double* alpha_out, double* f_out, double* x_out) {
    const double c1 = 1e-4;
    /* Cap initial step so ||alpha*d|| <= 1: protects against huge initial
     * gradients in the penalty path. */
    double dnorm = 0.0;
    for (size_t i = 0; i < n; i++) dnorm += d[i] * d[i];
    dnorm = sqrt(dnorm);
    double alpha = (dnorm > 1.0) ? 1.0 / dnorm : 1.0;
    for (int k = 0; k < 30; k++) {
        for (size_t i = 0; i < n; i++) x_out[i] = x[i] + alpha * d[i];
        /* Did the projection move the trial point?  The driver allocates a
         * box array for every problem (all-unbounded entries for a plain
         * FindMinimum), so a non-NULL `boxes` says nothing by itself. */
        bool clipped = false;
        if (boxes) {
            for (size_t i = 0; i < n; i++) {
                double xi = x_out[i];
                if (boxes[i].has_lo && xi < boxes[i].lo) { xi = boxes[i].lo; clipped = true; }
                if (boxes[i].has_hi && xi > boxes[i].hi) { xi = boxes[i].hi; clipped = true; }
                x_out[i] = xi;
            }
        }
        double fnew;
        bool ok = (mu > 0.0 && gens)
            ? fm_eval_augmented(f, binds, x_out, n, gens, ngens, mu, opts, &fnew)
            : fm_eval_scalar(f, binds, x_out, n, opts, &fnew);
        if (!ok) { alpha *= 0.5; continue; }
        if (clipped) {
            /* A clipped step is no longer along d, so the Armijo bound in
             * g . d does not apply: accept a plain relative decrease.  Only
             * here -- applied to every step it stopped an unbounded BFGS run
             * once f could no longer drop by 1e-12 |f| (12 of 15 digits of a
             * minimum value, whose Armijo test the step met 5000-fold). */
            if (fnew <= f0 - 1e-12 * fabs(f0) - 1e-300) {
                *alpha_out = alpha; *f_out = fnew; return true;
            }
        } else if (fnew <= f0 + c1 * alpha * g_dot_d) {
            *alpha_out = alpha; *f_out = fnew; return true;
        }
        alpha *= 0.5;
        if (alpha < 1e-20) break;
    }
    return false;
}

/* ------------------------------------------------------------------ *
 *  1D bracketing (mnbrak-style)                                        *
 * ------------------------------------------------------------------ */

/* Evaluate f at *c; when that fails (the expansion stepped outside the
 * objective's real domain, e.g. Log of a negative number), pull *c back toward
 * the last good abscissa b by halving until it evaluates. Without this the
 * golden-ratio expansion of a bracket aimed at a minimum near a domain edge
 * (x^2 - 2 Log[x] from x = 3 steps to x < 0) aborted the whole solve. */
static bool fm_eval_backoff(Expr* f, FmVarBind* binds, const FmOpts* opts,
                            double b, double* c, double* fc) {
    for (int k = 0; k < 60; k++) {
        if (fm_eval_scalar(f, binds, c, 1, opts, fc)) return true;
        double nc = b + 0.5 * (*c - b);
        if (nc == *c || nc == b) return false;
        *c = nc;
    }
    return false;
}

/* Shared body of fm_bracket / fm_bracket2: a is the first point, b the second
 * (already clamped into the box). */
static bool fm_bracket_from(Expr* f, FmVarBind* binds, const FmOpts* opts,
                            double a, double b, const FmBox* box1,
                            double* a_out, double* b_out, double* c_out) {
    double fa, fb;
    if (!fm_eval_scalar(f, binds, &a, 1, opts, &fa)) return false;
    if (!fm_eval_backoff(f, binds, opts, a, &b, &fb)) return false;
    if (fb > fa) {
        /* Step the other way. */
        double t = a; a = b; b = t;
        t = fa; fa = fb; fb = t;
    }
    double c = b + 1.618 * (b - a);
    if (box1 && box1->has_hi && c > box1->hi) c = box1->hi;
    if (box1 && box1->has_lo && c < box1->lo) c = box1->lo;
    double fc;
    if (!fm_eval_backoff(f, binds, opts, b, &c, &fc)) return false;
    for (int k = 0; k < 100 && fc <= fb; k++) {
        a = b; fa = fb;
        b = c; fb = fc;
        c = b + 1.618 * (b - a);
        if (box1 && box1->has_hi && c >= box1->hi) {
            c = box1->hi;
            if (!fm_eval_backoff(f, binds, opts, b, &c, &fc)) return false;
            break;
        }
        if (box1 && box1->has_lo && c <= box1->lo) {
            c = box1->lo;
            if (!fm_eval_backoff(f, binds, opts, b, &c, &fc)) return false;
            break;
        }
        if (!fm_eval_backoff(f, binds, opts, b, &c, &fc)) {
            /* The expansion is still descending at the edge of the
             * objective's real domain: Sqrt[x] from x = 1 walks to 0 and
             * every point beyond is complex, so the backoff can find no
             * further point. The minimum over the domain is at that edge;
             * bracket it by the last two good points (Brent's golden section
             * then closes on the edge), instead of abandoning the solve
             * (audit FindMinimum#2: FindMinimum::nlnum, unevaluated). */
            c = b; fc = fb;
            b = a + 0.5 * (c - a);
            if (!fm_eval_scalar(f, binds, &b, 1, opts, &fb)) return false;
            if (a > c) { double t = a; a = c; c = t; }
            *a_out = a; *b_out = b; *c_out = c;
            return true;
        }
    }
    /* FindMinimum#4: still descending after the whole expansion (an objective
     * unbounded below, FindMinimum[x, {x, 0}]): no minimum was bracketed.
     * Say so, as the reference does; the last iterate is still returned. */
    bool hit_box = box1 && ((box1->has_hi && c >= box1->hi) || (box1->has_lo && c <= box1->lo));
    if (fc <= fb && !hit_box)
        fm_warn(g_fm_name, "cvmit", "Failed to converge to the requested accuracy or "
                "precision within 100 iterations.");
    if (a > c) {
        double t = a; a = c; c = t;
    }
    *a_out = a; *b_out = b; *c_out = c;
    return true;
}

/* Given a single start x0, find a, b, c with f(a) > f(b) and f(c) > f(b),
 * bracketing a local minimum. Honors optional box constraints. */
/* x clamped into the box (a start outside a one-sided box: Brent then
 * searched, and answered, outside it -- FindMinimum[{(x-3)^2, x <= 1}, {x, 5},
 * Method -> "Brent"] gave x -> 3.). */
static double fm_clamp_box1(double x, const FmBox* box1) {
    if (box1 && box1->has_hi && x > box1->hi) x = box1->hi;
    if (box1 && box1->has_lo && x < box1->lo) x = box1->lo;
    return x;
}

bool fm_bracket(Expr* f, FmVarBind* binds, const FmOpts* opts,
                       double x0, const FmBox* box1,
                       double* a_out, double* b_out, double* c_out) {
    x0 = fm_clamp_box1(x0, box1);
    double h = (fabs(x0) > 1.0 ? fabs(x0) : 1.0) * 1e-2;
    double b = x0 + h;
    /* the second point inside the box too: halfway to the bound, or, from a
     * start ON the upper bound, a step down */
    if (box1 && box1->has_hi && b > box1->hi)
        b = (x0 < box1->hi) ? (x0 + box1->hi) * 0.5 : x0 - h;
    if (box1 && box1->has_lo && b < box1->lo)
        b = (x0 > box1->lo) ? (x0 + box1->lo) * 0.5 : x0;
    return fm_bracket_from(f, binds, opts, x0, b, box1, a_out, b_out, c_out);
}

bool fm_bracket2(Expr* f, FmVarBind* binds, const FmOpts* opts,
                        double x0, double x1, const FmBox* box1,
                        double* a_out, double* b_out, double* c_out) {
    x0 = fm_clamp_box1(x0, box1);
    x1 = fm_clamp_box1(x1, box1);
    if (x1 == x0) return fm_bracket(f, binds, opts, x0, box1, a_out, b_out, c_out);
    /* If [x0, x1] already brackets a minimum -- an interior golden-section
     * point lies below both ends -- search there (FindMinimum[x Cos[x],
     * {x, 8, 11}] -> 9.529). Otherwise expand downhill from the lower end,
     * which may leave the interval ({x, 5, 8} -> 9.529 as well). */
    double f0v, f1v, fmv;
    if (fm_eval_scalar(f, binds, &x0, 1, opts, &f0v)
        && fm_eval_scalar(f, binds, &x1, 1, opts, &f1v)) {
        double from = (f0v <= f1v) ? x0 : x1, to = (f0v <= f1v) ? x1 : x0;
        double m = from + 0.381966011250105 * (to - from);
        if (fm_eval_scalar(f, binds, &m, 1, opts, &fmv) && fmv < f0v && fmv < f1v) {
            *a_out = (x0 < x1) ? x0 : x1;
            *c_out = (x0 < x1) ? x1 : x0;
            *b_out = m;
            return true;
        }
    }
    return fm_bracket_from(f, binds, opts, x0, x1, box1, a_out, b_out, c_out);
}

#ifdef USE_MPFR
/* MPFR twin of fm_eval_backoff: evaluate f at c, halving c toward b while the
 * evaluation fails (c outside the objective's real domain). */
static bool fm_eval_backoff_mpfr(Expr* f, FmVarBind* bind, const FmOpts* opts,
                                 const mpfr_t b, mpfr_t c, mpfr_t fc) {
    long bits = opts->wp_bits;
    bool ok = false;
    mpfr_t nc;
    mpfr_init2(nc, bits);
    for (int k = 0; k < 60; k++) {
        if (fm_eval_scalar_mpfr_1d(f, bind, c, opts, fc)) { ok = true; break; }
        mpfr_sub(nc, c, b, MPFR_RNDN);
        mpfr_div_ui(nc, nc, 2, MPFR_RNDN);
        mpfr_add(nc, b, nc, MPFR_RNDN);
        if (mpfr_equal_p(nc, c) || mpfr_equal_p(nc, b)) break;
        mpfr_set(c, nc, MPFR_RNDN);
    }
    mpfr_clear(nc);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Brent's minimisation (1D, MPFR)                                    *
 * ------------------------------------------------------------------ *
 * One-for-one transliteration of fm_brent_min — same parabolic-fit
 * acceptance test, same golden-section fallback, same convergence
 * predicates — with every double replaced by mpfr_t and every constant
 * built fresh from base-10 powers at the requested precision. Box
 * constraints clamp candidate iterates via box->lo / box->hi (those are
 * machine-precision doubles, which is fine: the user's input box
 * already lives at that resolution). */
bool fm_bracket_mpfr(Expr* f, FmVarBind* bind, const FmOpts* opts,
                            const mpfr_t x0, bool has_x1, double x1,
                            const FmBox* box1,
                            mpfr_t a, mpfr_t b, mpfr_t c,
                            mpfr_t fa, mpfr_t fb, mpfr_t fc) {
    long bits = opts->wp_bits;
    mpfr_set(a, x0, MPFR_RNDN);
    /* the start clamped into the box, as fm_bracket does */
    if (box1 && (box1->has_lo || box1->has_hi)) {
        mpfr_t bnd; mpfr_init2(bnd, bits);
        if (box1->has_hi) {
            fm_box_bound_mpfr(box1, true, bnd);
            if (mpfr_cmp(a, bnd) > 0) mpfr_set(a, bnd, MPFR_RNDN);
        }
        if (box1->has_lo) {
            fm_box_bound_mpfr(box1, false, bnd);
            if (mpfr_cmp(a, bnd) < 0) mpfr_set(a, bnd, MPFR_RNDN);
        }
        mpfr_clear(bnd);
    }
    if (!fm_eval_scalar_mpfr_1d(f, bind, a, opts, fa)) return false;
    if (has_x1 && mpfr_cmp_d(a, x1) != 0) {
        /* Two-start form: the user's second point is the first step. As in
         * fm_bracket2, an interior golden-section point below both ends means
         * [x0, x1] already brackets a minimum. */
        mpfr_set_d(b, x1, MPFR_RNDN);
        if (fm_eval_scalar_mpfr_1d(f, bind, b, opts, fb)) {
            bool a_low = mpfr_cmp(fa, fb) <= 0;
            mpfr_sub(c, a_low ? b : a, a_low ? a : b, MPFR_RNDN);   /* to - from */
            mpfr_mul_d(c, c, 0.381966011250105, MPFR_RNDN);
            mpfr_add(c, c, a_low ? a : b, MPFR_RNDN);              /* m */
            if (fm_eval_scalar_mpfr_1d(f, bind, c, opts, fc)
                && mpfr_cmp(fc, fa) < 0 && mpfr_cmp(fc, fb) < 0) {
                /* (a, m, b) with a < b after ordering: swap m into b. */
                mpfr_swap(b, c); mpfr_swap(fb, fc);                 /* b = m, c = x1 */
                if (mpfr_cmp(a, c) > 0) { mpfr_swap(a, c); mpfr_swap(fa, fc); }
                return true;
            }
        }
    } else {
        /* h = max(|a|, 1) * 1e-2 */
        mpfr_t h;
        mpfr_init2(h, bits);
        mpfr_abs(h, a, MPFR_RNDN);
        {
            mpfr_t one; mpfr_init2(one, bits); mpfr_set_ui(one, 1, MPFR_RNDN);
            if (mpfr_cmp(h, one) < 0) mpfr_set(h, one, MPFR_RNDN);
            mpfr_clear(one);
        }
        mpfr_mul_d(h, h, 1e-2, MPFR_RNDN);
        mpfr_add(b, a, h, MPFR_RNDN);
        mpfr_clear(h);
    }
    if (box1 && box1->has_hi) {
        mpfr_t bhi; mpfr_init2(bhi, bits); fm_box_bound_mpfr(box1, true, bhi);
        if (mpfr_cmp(b, bhi) > 0) {
            mpfr_add(b, a, bhi, MPFR_RNDN);
            mpfr_div_ui(b, b, 2, MPFR_RNDN);
        }
        mpfr_clear(bhi);
    }
    if (box1 && box1->has_lo) {
        mpfr_t blo; mpfr_init2(blo, bits); fm_box_bound_mpfr(box1, false, blo);
        if (mpfr_cmp(b, blo) < 0) {
            mpfr_add(b, a, blo, MPFR_RNDN);
            mpfr_div_ui(b, b, 2, MPFR_RNDN);
        }
        mpfr_clear(blo);
    }
    if (mpfr_equal_p(a, b) && box1 && box1->has_hi) {
        /* a start ON the upper bound: the second point is a step down */
        mpfr_t h; mpfr_init2(h, bits);
        mpfr_abs(h, a, MPFR_RNDN);
        if (mpfr_cmp_ui(h, 1) < 0) mpfr_set_ui(h, 1, MPFR_RNDN);
        mpfr_mul_d(h, h, 1e-2, MPFR_RNDN);
        mpfr_sub(b, a, h, MPFR_RNDN);
        mpfr_clear(h);
        if (box1->has_lo) {
            mpfr_t blo; mpfr_init2(blo, bits); fm_box_bound_mpfr(box1, false, blo);
            if (mpfr_cmp(b, blo) < 0) {
                mpfr_add(b, a, blo, MPFR_RNDN);
                mpfr_div_ui(b, b, 2, MPFR_RNDN);
            }
            mpfr_clear(blo);
        }
    }
    if (!fm_eval_backoff_mpfr(f, bind, opts, a, b, fb)) return false;
    if (mpfr_cmp(fb, fa) > 0) { mpfr_swap(a, b); mpfr_swap(fa, fb); }
    /* c = b + 1.618 * (b - a) */
    mpfr_t diff; mpfr_init2(diff, bits);
    mpfr_sub(diff, b, a, MPFR_RNDN);
    mpfr_mul_d(diff, diff, 1.618, MPFR_RNDN);
    mpfr_add(c, b, diff, MPFR_RNDN);
    mpfr_clear(diff);
    if (box1 && box1->has_hi) {
        mpfr_t bhi; mpfr_init2(bhi, bits); fm_box_bound_mpfr(box1, true, bhi);
        if (mpfr_cmp(c, bhi) > 0) mpfr_set(c, bhi, MPFR_RNDN);
        mpfr_clear(bhi);
    }
    if (box1 && box1->has_lo) {
        mpfr_t blo; mpfr_init2(blo, bits); fm_box_bound_mpfr(box1, false, blo);
        if (mpfr_cmp(c, blo) < 0) mpfr_set(c, blo, MPFR_RNDN);
        mpfr_clear(blo);
    }
    if (!fm_eval_backoff_mpfr(f, bind, opts, b, c, fc)) return false;
    for (int k = 0; k < 100 && mpfr_cmp(fc, fb) <= 0; k++) {
        mpfr_swap(a, b); mpfr_swap(fa, fb);
        mpfr_swap(b, c); mpfr_swap(fb, fc);
        mpfr_init2(diff, bits);
        mpfr_sub(diff, b, a, MPFR_RNDN);
        mpfr_mul_d(diff, diff, 1.618, MPFR_RNDN);
        mpfr_add(c, b, diff, MPFR_RNDN);
        mpfr_clear(diff);
        bool hit_bound = false;
        if (box1 && box1->has_hi) {
            mpfr_t bhi; mpfr_init2(bhi, bits); fm_box_bound_mpfr(box1, true, bhi);
            if (mpfr_cmp(c, bhi) >= 0) { mpfr_set(c, bhi, MPFR_RNDN); hit_bound = true; }
            mpfr_clear(bhi);
        }
        if (box1 && box1->has_lo) {
            mpfr_t blo; mpfr_init2(blo, bits); fm_box_bound_mpfr(box1, false, blo);
            if (mpfr_cmp(c, blo) <= 0) { mpfr_set(c, blo, MPFR_RNDN); hit_bound = true; }
            mpfr_clear(blo);
        }
        if (!fm_eval_backoff_mpfr(f, bind, opts, b, c, fc)) return false;
        if (hit_bound) break;
    }
    if (mpfr_cmp(a, c) > 0) { mpfr_swap(a, c); mpfr_swap(fa, fc); }
    return true;
}

void fm_brent_snap_bound_mpfr(Expr* f, FmVarBind* bind, const FmOpts* opts,
                              const FmBox* box1, mpfr_t x, mpfr_t fx) {
    if (!box1) return;
    long bits = opts->wp_bits;
    mpfr_t bnd, dist, tol, fb;
    mpfr_inits2(bits, bnd, dist, tol, fb, (mpfr_ptr)0);
    for (int side = 0; side < 2; side++) {
        bool upper = side == 1;
        if (upper ? !box1->has_hi : !box1->has_lo) continue;
        fm_box_bound_mpfr(box1, upper, bnd);
        mpfr_sub(dist, x, bnd, MPFR_RNDN);
        mpfr_abs(dist, dist, MPFR_RNDN);
        /* Brent's final interval is ~ 2 tol (1 + |x|), tol = 10^-PrecisionGoal */
        fm_tol_from_digits(tol, opts->prec_goal_digits);
        mpfr_abs(fb, bnd, MPFR_RNDN);
        mpfr_add_ui(fb, fb, 1, MPFR_RNDN);
        mpfr_mul(tol, tol, fb, MPFR_RNDN);
        mpfr_mul_ui(tol, tol, 4, MPFR_RNDN);
        if (mpfr_sgn(dist) == 0 || mpfr_cmp(dist, tol) > 0) continue;
        if (fm_eval_scalar_mpfr_1d(f, bind, bnd, opts, fb) && mpfr_cmp(fb, fx) <= 0) {
            mpfr_set(x, bnd, MPFR_RNDN);
            mpfr_set(fx, fb, MPFR_RNDN);
            break;
        }
    }
    mpfr_clears(bnd, dist, tol, fb, (mpfr_ptr)0);
}

/* The 1-D objective of fm_brent_min_mpfr: f of one variable. */
typedef struct { Expr* f; FmVarBind* bind; const FmOpts* opts; } FmBrent1Ctx;
static bool fm_brent1_eval(void* ctx, const mpfr_t t, mpfr_t out) {
    FmBrent1Ctx* c = (FmBrent1Ctx*)ctx;
    return fm_eval_scalar_mpfr_1d(c->f, c->bind, t, c->opts, out);
}

bool fm_brent_min_mpfr(Expr* f, FmVarBind* bind, const FmOpts* opts,
                              const mpfr_t a_in, const mpfr_t b_in, const mpfr_t c_in,
                              const FmBox* box1,
                              mpfr_t x_out, mpfr_t fx_out) {
    long bits = opts->wp_bits;
    FmBrent1Ctx ctx = { f, bind, opts };
    mpfr_t lo, hi;
    mpfr_inits2(bits, lo, hi, (mpfr_ptr)0);
    bool has_lo = box1 && box1->has_lo, has_hi = box1 && box1->has_hi;
    if (has_lo) fm_box_bound_mpfr(box1, false, lo);
    if (has_hi) fm_box_bound_mpfr(box1, true, hi);
    bool ok = fm_brent_core_mpfr(fm_brent1_eval, &ctx, opts, a_in, b_in, c_in,
                                 has_lo ? lo : NULL, has_hi ? hi : NULL, false,
                                 x_out, fx_out);
    mpfr_clears(lo, hi, (mpfr_ptr)0);
    return ok;
}

/* See findmin_internal.h. */
bool fm_brent_core_mpfr(FmMpfrLineFn ev, void* ctx, const FmOpts* opts,
                        mpfr_srcptr a_in, mpfr_srcptr b_in, mpfr_srcptr c_in,
                        mpfr_srcptr lo, mpfr_srcptr hi, bool line,
                        mpfr_t x_out, mpfr_t fx_out) {
    long bits = opts->wp_bits;
    mpfr_t a, c; mpfr_init2(a, bits); mpfr_init2(c, bits);
    if (mpfr_cmp(a_in, c_in) <= 0) { mpfr_set(a, a_in, MPFR_RNDN); mpfr_set(c, c_in, MPFR_RNDN); }
    else                            { mpfr_set(a, c_in, MPFR_RNDN); mpfr_set(c, a_in, MPFR_RNDN); }
    mpfr_t tol, tol_acc, zeps;
    mpfr_init2(tol, bits); mpfr_init2(tol_acc, bits); mpfr_init2(zeps, bits);
    fm_tol_from_digits(tol, opts->prec_goal_digits);
    fm_tol_from_digits(tol_acc, opts->acc_goal_digits);
    /* zeps tracks the MPFR working precision rather than a fixed 1e-12,
     * so x's last few representable bits are still allowed to settle. */
    long zdig = (long)numeric_bits_to_digits(bits) - 1;
    if (zdig < 1) zdig = 1;
    mpfr_set_ui(zeps, 10, MPFR_RNDN);
    mpfr_pow_si(zeps, zeps, -zdig, MPFR_RNDN);

    mpfr_t e_step, d, x, w, v, fx, fw, fv;
    mpfr_t xm, tol1, tol2, u, fu, p, q, r, etemp;
    mpfr_init2(e_step, bits); mpfr_init2(d, bits);
    mpfr_init2(x, bits); mpfr_init2(w, bits); mpfr_init2(v, bits);
    mpfr_init2(fx, bits); mpfr_init2(fw, bits); mpfr_init2(fv, bits);
    mpfr_init2(xm, bits); mpfr_init2(tol1, bits); mpfr_init2(tol2, bits);
    mpfr_init2(u, bits); mpfr_init2(fu, bits);
    mpfr_init2(p, bits); mpfr_init2(q, bits); mpfr_init2(r, bits);
    mpfr_init2(etemp, bits);

    mpfr_set_zero(e_step, +1);
    mpfr_set_zero(d, +1);
    mpfr_set(x, b_in, MPFR_RNDN);
    mpfr_set(w, x, MPFR_RNDN);
    mpfr_set(v, x, MPFR_RNDN);
    if (mpfr_cmp(x, a) < 0 || mpfr_cmp(x, c) > 0) {
        mpfr_add(x, a, c, MPFR_RNDN); mpfr_div_ui(x, x, 2, MPFR_RNDN);
        mpfr_set(w, x, MPFR_RNDN); mpfr_set(v, x, MPFR_RNDN);
    }

    bool ok = false;
    bool converged = false;
    if (!ev(ctx, x, fx)) goto cleanup;
    mpfr_set(fw, fx, MPFR_RNDN);
    mpfr_set(fv, fx, MPFR_RNDN);

    mpfr_t diff_xm, half_ca, crit, abs_fx, thresh;
    mpfr_init2(diff_xm, bits); mpfr_init2(half_ca, bits); mpfr_init2(crit, bits);
    mpfr_init2(abs_fx, bits); mpfr_init2(thresh, bits);

    for (int64_t k = 0; k < opts->max_iter; k++) {
        mpfr_add(xm, a, c, MPFR_RNDN); mpfr_div_ui(xm, xm, 2, MPFR_RNDN);
        mpfr_abs(tol1, x, MPFR_RNDN); mpfr_mul(tol1, tol1, tol, MPFR_RNDN);
        mpfr_add(tol1, tol1, zeps, MPFR_RNDN);
        mpfr_mul_ui(tol2, tol1, 2, MPFR_RNDN);
        /* convergence: |x - xm| <= tol2 - (c - a) / 2 */
        mpfr_sub(diff_xm, x, xm, MPFR_RNDN); mpfr_abs(diff_xm, diff_xm, MPFR_RNDN);
        mpfr_sub(half_ca, c, a, MPFR_RNDN);  mpfr_div_ui(half_ca, half_ca, 2, MPFR_RNDN);
        mpfr_sub(crit, tol2, half_ca, MPFR_RNDN);
        bool cvg1 = (mpfr_cmp(diff_xm, crit) <= 0);
        mpfr_abs(abs_fx, fx, MPFR_RNDN);
        mpfr_add_ui(thresh, abs_fx, 1, MPFR_RNDN);
        mpfr_mul(thresh, thresh, tol_acc, MPFR_RNDN);
        /* (the value test is the 1-D method's; a line search of Powell's
         * method has only the bracket-width test, as fm_brent_line) */
        bool cvg2 = !line && (mpfr_cmp(abs_fx, thresh) < 0);
        if (cvg1 || cvg2) { converged = true; break; }

        bool used_parabolic = false;
        if (mpfr_cmpabs(e_step, tol1) > 0) {
            mpfr_t xw, xv_d, fxfv, fxfw, t1, t2;
            mpfr_init2(xw, bits); mpfr_init2(xv_d, bits);
            mpfr_init2(fxfv, bits); mpfr_init2(fxfw, bits);
            mpfr_init2(t1, bits); mpfr_init2(t2, bits);
            mpfr_sub(xw, x, w, MPFR_RNDN);
            mpfr_sub(xv_d, x, v, MPFR_RNDN);
            mpfr_sub(fxfv, fx, fv, MPFR_RNDN);
            mpfr_sub(fxfw, fx, fw, MPFR_RNDN);
            mpfr_mul(r, xw, fxfv, MPFR_RNDN);
            mpfr_mul(q, xv_d, fxfw, MPFR_RNDN);
            mpfr_mul(t1, xv_d, q, MPFR_RNDN);
            mpfr_mul(t2, xw, r, MPFR_RNDN);
            mpfr_sub(p, t1, t2, MPFR_RNDN);
            mpfr_sub(q, q, r, MPFR_RNDN);
            mpfr_mul_ui(q, q, 2, MPFR_RNDN);
            if (mpfr_sgn(q) > 0) mpfr_neg(p, p, MPFR_RNDN);
            mpfr_abs(q, q, MPFR_RNDN);
            mpfr_set(etemp, e_step, MPFR_RNDN);
            mpfr_set(e_step, d, MPFR_RNDN);
            mpfr_t lower, upper, abs_p, halfq_e;
            mpfr_init2(lower, bits); mpfr_init2(upper, bits);
            mpfr_init2(abs_p, bits); mpfr_init2(halfq_e, bits);
            mpfr_sub(lower, a, x, MPFR_RNDN); mpfr_mul(lower, lower, q, MPFR_RNDN);
            mpfr_sub(upper, c, x, MPFR_RNDN); mpfr_mul(upper, upper, q, MPFR_RNDN);
            mpfr_abs(abs_p, p, MPFR_RNDN);
            mpfr_mul(halfq_e, q, etemp, MPFR_RNDN); mpfr_abs(halfq_e, halfq_e, MPFR_RNDN);
            mpfr_div_ui(halfq_e, halfq_e, 2, MPFR_RNDN);
            bool reject = (mpfr_cmp(abs_p, halfq_e) >= 0
                        || mpfr_cmp(p, lower) <= 0
                        || mpfr_cmp(p, upper) >= 0);
            if (!reject) {
                mpfr_div(d, p, q, MPFR_RNDN);
                mpfr_add(u, x, d, MPFR_RNDN);
                mpfr_t ua, cu;
                mpfr_init2(ua, bits); mpfr_init2(cu, bits);
                mpfr_sub(ua, u, a, MPFR_RNDN);
                mpfr_sub(cu, c, u, MPFR_RNDN);
                if (mpfr_cmp(ua, tol2) < 0 || mpfr_cmp(cu, tol2) < 0) {
                    int s = (mpfr_cmp(xm, x) >= 0) ? 1 : -1;
                    if (s > 0) mpfr_set(d, tol1, MPFR_RNDN);
                    else       mpfr_neg(d, tol1, MPFR_RNDN);
                }
                mpfr_clears(ua, cu, (mpfr_ptr)0);
                used_parabolic = true;
            }
            mpfr_clears(xw, xv_d, fxfv, fxfw, t1, t2,
                        lower, upper, abs_p, halfq_e, (mpfr_ptr)0);
        }
        if (!used_parabolic) {
            if (mpfr_cmp(x, xm) >= 0) mpfr_sub(e_step, a, x, MPFR_RNDN);
            else                       mpfr_sub(e_step, c, x, MPFR_RNDN);
            mpfr_mul_d(d, e_step, FM_CGOLD, MPFR_RNDN);
        }
        if (mpfr_cmpabs(d, tol1) >= 0) { mpfr_add(u, x, d, MPFR_RNDN); }
        else if (mpfr_sgn(d) >= 0)     { mpfr_add(u, x, tol1, MPFR_RNDN); }
        else                            { mpfr_sub(u, x, tol1, MPFR_RNDN); }
        if (lo && mpfr_cmp(u, lo) < 0) mpfr_set(u, lo, MPFR_RNDN);
        if (hi && mpfr_cmp(u, hi) > 0) mpfr_set(u, hi, MPFR_RNDN);
        if (!ev(ctx, u, fu)) goto cleanup_inner;
        if (!line) fm_fire_monitor(opts->step_monitor);
        if (mpfr_cmp(fu, fx) <= 0) {
            if (mpfr_cmp(u, x) >= 0) mpfr_set(a, x, MPFR_RNDN);
            else                      mpfr_set(c, x, MPFR_RNDN);
            mpfr_set(v, w, MPFR_RNDN); mpfr_set(w, x, MPFR_RNDN); mpfr_set(x, u, MPFR_RNDN);
            mpfr_set(fv, fw, MPFR_RNDN); mpfr_set(fw, fx, MPFR_RNDN); mpfr_set(fx, fu, MPFR_RNDN);
        } else {
            if (mpfr_cmp(u, x) < 0) mpfr_set(a, u, MPFR_RNDN);
            else                     mpfr_set(c, u, MPFR_RNDN);
            if (mpfr_cmp(fu, fw) <= 0 || mpfr_equal_p(w, x)) {
                mpfr_set(v, w, MPFR_RNDN); mpfr_set(w, u, MPFR_RNDN);
                mpfr_set(fv, fw, MPFR_RNDN); mpfr_set(fw, fu, MPFR_RNDN);
            } else if (mpfr_cmp(fu, fv) <= 0 || mpfr_equal_p(v, x) || mpfr_equal_p(v, w)) {
                mpfr_set(v, u, MPFR_RNDN); mpfr_set(fv, fu, MPFR_RNDN);
            }
        }
    }
    if (!converged && !line) {
        fm_warn(g_fm_name, "cvmit",
                "Brent (MPFR) failed to converge within %lld iterations",
                (long long)opts->max_iter);
    }
    mpfr_set(x_out, x, MPFR_RNDN);
    mpfr_set(fx_out, fx, MPFR_RNDN);
    ok = true;
cleanup_inner:
    mpfr_clears(diff_xm, half_ca, crit, abs_fx, thresh, (mpfr_ptr)0);
cleanup:
    mpfr_clears(a, c, tol, tol_acc, zeps,
                e_step, d, x, w, v, fx, fw, fv,
                xm, tol1, tol2, u, fu,
                p, q, r, etemp, (mpfr_ptr)0);
    return ok;
}
#endif /* USE_MPFR */

bool fm_brent_min(Expr* f, FmVarBind* bind, const FmOpts* opts,
                         double a, double b, double c,
                         const FmBox* box1,
                         double* x_out, double* fx_out) {
    if (a > c) { double t = a; a = c; c = t; }
    double tol = pow(10.0, -opts->prec_goal_digits);
    double tol_acc = pow(10.0, -opts->acc_goal_digits);
    double e = 0.0, d = 0.0;
    double x, w, v;
    x = w = v = b;
    /* Ensure x is inside [a, c]. */
    if (x < a || x > c) x = w = v = 0.5 * (a + c);
    double fx;
    if (!fm_eval_scalar(f, bind, &x, 1, opts, &fx)) return false;
    double fw = fx, fv = fx;
    for (int64_t k = 0; k < opts->max_iter; k++) {
        double xm = 0.5 * (a + c);
        double tol1 = tol * fabs(x) + FM_ZEPS;
        double tol2 = 2.0 * tol1;
        if (fabs(x - xm) <= tol2 - 0.5 * (c - a)
            || fabs(fx) < tol_acc * (1.0 + fabs(fx))) {
            *x_out = x; *fx_out = fx; return true;
        }
        double u;
        if (fabs(e) > tol1) {
            double r = (x - w) * (fx - fv);
            double q = (x - v) * (fx - fw);
            double p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) p = -p;
            q = fabs(q);
            double etemp = e;
            e = d;
            if (fabs(p) >= fabs(0.5 * q * etemp)
                || p <= q * (a - x) || p >= q * (c - x)) {
                e = (x >= xm) ? (a - x) : (c - x);
                d = FM_CGOLD * e;
            } else {
                d = p / q;
                u = x + d;
                if (u - a < tol2 || c - u < tol2)
                    d = (xm - x >= 0.0) ? tol1 : -tol1;
            }
        } else {
            e = (x >= xm) ? (a - x) : (c - x);
            d = FM_CGOLD * e;
        }
        u = (fabs(d) >= tol1) ? (x + d) : (x + ((d >= 0.0) ? tol1 : -tol1));
        if (box1) {
            if (box1->has_lo && u < box1->lo) u = box1->lo;
            if (box1->has_hi && u > box1->hi) u = box1->hi;
        }
        double fu;
        if (!fm_eval_scalar(f, bind, &u, 1, opts, &fu)) return false;
        fm_fire_monitor(opts->step_monitor);
        if (fu <= fx) {
            if (u >= x) a = x; else c = x;
            v = w; w = x; x = u;
            fv = fw; fw = fx; fx = fu;
        } else {
            if (u < x) a = u; else c = u;
            if (fu <= fw || w == x) { v = w; w = u; fv = fw; fw = fu; }
            else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
        }
    }
    fm_warn(g_fm_name, "cvmit", "Brent failed to converge within %lld iterations",
            (long long)opts->max_iter);
    *x_out = x; *fx_out = fx;
    return true;
}

/* ------------------------------------------------------------------ *
 *  In-place modified Cholesky for Newton                              *
 * ------------------------------------------------------------------ */

/* Factor H + τI in-place: result stored in lower-triangle. Returns false
 * if SPD factorisation fails. */
bool fm_chol_factor(double* H, size_t n, double tau) {
    /* Make a working copy because we may need to retry with larger τ. */
    for (size_t i = 0; i < n; i++) H[i*n + i] += tau;
    for (size_t j = 0; j < n; j++) {
        double sum = H[j*n + j];
        for (size_t k = 0; k < j; k++) sum -= H[j*n + k] * H[j*n + k];
        if (sum <= 1e-14) return false;
        H[j*n + j] = sqrt(sum);
        for (size_t i = j + 1; i < n; i++) {
            double s = H[i*n + j];
            for (size_t k = 0; k < j; k++) s -= H[i*n + k] * H[j*n + k];
            H[i*n + j] = s / H[j*n + j];
        }
    }
    return true;
}

void fm_chol_solve(const double* L, size_t n,
                          const double* b, double* x) {
    /* Forward: L y = b. */
    double* y = (double*)malloc(sizeof(double) * n);
    for (size_t i = 0; i < n; i++) {
        double s = b[i];
        for (size_t k = 0; k < i; k++) s -= L[i*n + k] * y[k];
        y[i] = s / L[i*n + i];
    }
    /* Backward: L^T x = y. */
    for (size_t i_p1 = n; i_p1 > 0; i_p1--) {
        size_t i = i_p1 - 1;
        double s = y[i];
        for (size_t k = i + 1; k < n; k++) s -= L[k*n + i] * x[k];
        x[i] = s / L[i*n + i];
    }
    free(y);
}

double fm_dot(const double* a, const double* b, size_t n) {
    double s = 0.0;
    for (size_t i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

/* out = B·v for a dense symmetric B (row-major). */
void fm_matvec(const double* B, size_t n, const double* v, double* out) {
    for (size_t i = 0; i < n; i++) {
        double s = 0.0;
        const double* Bi = B + i * n;
        for (size_t j = 0; j < n; j++) s += Bi[j] * v[j];
        out[i] = s;
    }
}

/* out = B·v, dense if available else a finite-difference Hessian-vector
 * product on the compiled gradient. Returns false only on a non-finite Hv. */
bool fm_quad_matvec(const FmQuad* q, const double* v, double* out) {
    if (q->B) { fm_matvec(q->B, q->n, v, out); return true; }
    return fm_tnc_hessvec(q->c, q->xbase, q->gbase, v, q->active0,
                          q->xpert, q->gpert, out);
}

/* ------------------------------------------------------------------ *
 *  Nelder-Mead downhill simplex (derivative-free)                      *
 * ------------------------------------------------------------------ *
 * The Nelder & Mead (1965) simplex: n+1 vertices reflected, expanded,
 * contracted and shrunk toward the best, using function values only.
 * Robust on non-smooth / noisy objectives where the gradient methods (and
 * even Powell's line search) can struggle, at the cost of slower
 * convergence on smooth ones. This is the LOCAL simplex (a single start,
 * matching scipy's _minimize_neldermead) -- distinct from the restarted,
 * box-sampling nm_neldermead the global NMinimize driver uses. Standard
 * non-adaptive coefficients rho/chi/psi/sigma = 1/2/0.5/0.5 (scipy's
 * default), so the two agree on the minimiser. Machine precision only
 * (rides the compiled objective through fm_eval_scalar); box bounds by
 * projecting every candidate vertex; n==1 delegates to the exact Brent
 * path. Exposed as Method -> "NelderMead". */

/* Insertion-sort the vertex index permutation by ascending fsim. np = n+1
 * is small (Nelder-Mead is only practical for modest n), so an O(np^2)
 * sort of a size_t permutation — not the vertex rows — is the cheap choice. */
void fm_nm_sort_idx(size_t* idx, const double* fsim, size_t np) {
    for (size_t i = 1; i < np; i++) {
        size_t key = idx[i];
        double fk = fsim[key];
        size_t j = i;
        while (j > 0 && fsim[idx[j-1]] > fk) { idx[j] = idx[j-1]; j--; }
        idx[j] = key;
    }
}
