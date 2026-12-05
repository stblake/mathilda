/*
 * nint_options.c -- NIntegrate: options, Method names, iterator-bound classification, tolerances and budgets.
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"


/* ------------------------------------------------------------------ *
 *  Iterator-bound classification                                      *
 * ------------------------------------------------------------------ */

/* If `e` is an infinite quantity, set *dir to its (complex) unit direction and
 * return true: Infinity -> 1, -Infinity (Times[-1,Infinity]) -> -1,
 * I Infinity -> I, DirectedInfinity[d] -> d, ComplexInfinity -> 0. */
bool ni_infinity_dir(Expr* e, double _Complex* dir) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == SYM_Infinity)        { *dir = 1.0; return true; }
        if (e->data.symbol.name == SYM_ComplexInfinity) { *dir = 0.0; return true; }
        return false;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_DirectedInfinity) {
            if (e->data.function.arg_count == 0) { *dir = 0.0; return true; }
            return ni_to_complex(e->data.function.args[0], dir);
        }
        if (h == SYM_Times) {
            double _Complex prod = 1.0; bool found = false;
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                double _Complex d;
                Expr* a = e->data.function.args[i];
                if (ni_infinity_dir(a, &d)) { found = true; prod *= d; }
                else if (ni_to_complex(a, &d)) prod *= d;
                else return false;
            }
            if (found) { *dir = prod; return true; }
        }
    }
    return false;
}

void ni_classify(Expr* e, NiBound* b) {
    b->z = 0.0; b->dir = 0.0;
    double _Complex dir;
    if (ni_infinity_dir(e, &dir)) {
        if (cimag(dir) != 0.0) { b->kind = NI_B_CRAY; b->dir = dir; return; }
        if (creal(dir) > 0.0) { b->kind = NI_B_PINF; return; }
        if (creal(dir) < 0.0) { b->kind = NI_B_NINF; return; }
        b->kind = NI_B_BAD;                          /* ComplexInfinity */
        return;
    }
    double _Complex z;
    if (ni_to_complex(e, &z)) {
        b->z = z;
        b->kind = (cimag(z) == 0.0) ? NI_B_FIN : NI_B_CPLX;
        return;
    }
    b->kind = NI_B_BAD;
}

/* Evaluate and numericalise a bound/contour-node spec (consuming a copy of `e`)
 * so symbolic constants like Pi, E, Sqrt[2] become finite reals, while leaving
 * Infinity / DirectedInfinity intact for ni_classify to recognise. */
Expr* ni_num_endpoint(Expr* e) {
    Expr* ev = eval_and_free(expr_copy(e));
    if (!ev) return NULL;
    Expr* num = numericalize(ev, numeric_machine_spec());
    if (!num) return ev;            /* keep evaluated form if numericalize bails */
    expr_free(ev);
    return num;
}

/* ------------------------------------------------------------------ *
 *  Options                                                            *
 * ------------------------------------------------------------------ */

/* Methods implemented in the current build.  An explicitly requested method
 * outside this set causes NIntegrate to warn and stay unevaluated, so missing
 * implementations are visible rather than silently approximated.  Each phase
 * adds its method here as it lands. */
bool ni_method_implemented(NiMethod m) {
    return m == NI_AUTO || m == NI_GK || m == NI_DE || m == NI_LEVIN
        || m == NI_MC || m == NI_QMC || m == NI_AMC || m == NI_PV
        || m == NI_OSCSING || m == NI_TRAP || m == NI_RIEMANN
        || m == NI_NEWTONCOTES || m == NI_AQMC || m == NI_MULTIPERIODIC
        || m == NI_DUFFY || m == NI_MDRULE || m == NI_CARTESIAN;
}

static bool ni_is_known_option(const char* s) {
    return s == SYM_Method || s == SYM_WorkingPrecision
        || s == SYM_AccuracyGoal || s == SYM_PrecisionGoal
        || s == SYM_MaxRecursion || s == SYM_MinRecursion
        || s == SYM_MaxPoints || s == SYM_Exclusions
        || s == SYM_EvaluationMonitor;
}

bool ni_is_option_arg(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* lhs = e->data.function.args[0];
    return lhs->type == EXPR_SYMBOL && ni_is_known_option(lhs->data.symbol.name);
}

/* Resolve a Method name to its engine.  Strategies/rules that this build
 * actually realises map to a live engine; recognised-but-unrealised rules map
 * to their semantic enum (gated by ni_method_implemented) so flipping them on
 * later is a one-line change; anything unknown is NI_UNIMPL. */
static NiMethod ni_method_from_string(const char* s) {
    /* GlobalAdaptive is exactly the adaptive Gauss-Kronrod strategy we run. */
    if (!strcmp(s, "GlobalAdaptive") || !strcmp(s, "GaussKronrodRule")) return NI_GK;
    if (!strcmp(s, "DoubleExponential")) return NI_DE;
    if (!strcmp(s, "Trapezoidal") || !strcmp(s, "TrapezoidalRule")) return NI_TRAP;
    if (!strcmp(s, "RiemannRule")) return NI_RIEMANN;
    if (!strcmp(s, "NewtonCotesRule") || !strcmp(s, "NewtonCotes")) return NI_NEWTONCOTES;
    if (!strcmp(s, "LevinRule")) return NI_LEVIN;
    /* Exponential endpoint transform + integration-between-the-zeros for an
     * oscillatory endpoint singularity (∫_0^1 Cos[Log[x]/x]/x dx). */
    if (!strcmp(s, "OscillatorySingularity")) return NI_OSCSING;
    if (!strcmp(s, "MonteCarlo")) return NI_MC;
    if (!strcmp(s, "QuasiMonteCarlo")) return NI_QMC;
    if (!strcmp(s, "AdaptiveMonteCarlo")) return NI_AMC;
    if (!strcmp(s, "AdaptiveQuasiMonteCarlo")) return NI_AQMC;
    if (!strcmp(s, "MultiPeriodic")) return NI_MULTIPERIODIC;
    if (!strcmp(s, "DuffyCoordinates")) return NI_DUFFY;
    if (!strcmp(s, "MultidimensionalRule")) return NI_MDRULE;
    if (!strcmp(s, "CartesianRule")) return NI_CARTESIAN;
    if (!strcmp(s, "PrincipalValue")) return NI_PV;
    /* LocalAdaptive, ClenshawCurtisRule, LobattoKronrodRule, MultipanelRule,
     * and any unknown name: not implemented as a
     * distinct rule. */
    return NI_UNIMPL;
}

static bool ni_parse_working_precision(Expr* val, bool* mpfr, long* bits) {
    if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_MachinePrecision) {
        *mpfr = false; *bits = 0; return true;
    }
    double digits;
    if (!ni_to_double_real(val, &digits) || digits <= 0.0) return false;
#ifdef USE_MPFR
    if (digits <= NUMERIC_MACHINE_PRECISION_DIGITS) { *mpfr = false; *bits = 0; }
    else { *mpfr = true; *bits = numeric_digits_to_bits(digits); }
#else
    *mpfr = false; *bits = 0;
#endif
    return true;
}

/* Delegates to the shared parser (nc_accuracy.h): Automatic -> NC_GOAL_AUTO
 * (-1), Infinity -> NC_GOAL_OFF (+Inf), MachinePrecision -> ~15.95 digits,
 * positive number -> itself, else false.  MachinePrecision is the newly-accepted
 * setting the old parser rejected.  The Infinity sentinel changed from -1 to
 * +Inf, but every consumer of acc_goal/prec_goal below still disables the
 * criterion for it: each computes its term as `(goal > 0) ? 10^-goal : 0` (and
 * pow(10, -Inf) == 0) or resolves `goal < 0` (Automatic) to a default, so +Inf
 * drops the term exactly as the old -1 did for Infinity. */
static bool ni_parse_goal(Expr* v, double* out) {
    return nc_parse_goal(v, out);
}

static bool ni_parse_int(Expr* v, int* out, bool allow_auto) {
    if (allow_auto && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) {
        *out = -1; return true;
    }
    if (v->type == EXPR_INTEGER && v->data.integer >= 0) { *out = (int)v->data.integer; return true; }
    return false;
}

/* A fixed-rule sub-option "name" -> value inside Method -> {"rule", subopts...}.
 * Recognises "Type" (Riemann sampling), "RombergQuadrature" (Trapezoidal /
 * Newton–Cotes extrapolation) and "Points" (Newton–Cotes panel order).  Unknown
 * sub-options are accepted and ignored, matching the engine's lenient option
 * handling. */
static void ni_apply_method_subopt(Expr* sub, NiOpts* o) {
    if (!sub || sub->type != EXPR_FUNCTION) return;
    Expr* h = sub->data.function.head;
    if (h->type != EXPR_SYMBOL) return;
    if ((h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed)
        || sub->data.function.arg_count != 2) return;
    Expr* k = sub->data.function.args[0];
    Expr* v = sub->data.function.args[1];
    if (k->type != EXPR_STRING) return;
    const char* key = k->data.string;

    if (!strcmp(key, "Type") && v->type == EXPR_STRING) {
        if      (!strcmp(v->data.string, "Left"))     o->rule_type = 0;
        else if (!strcmp(v->data.string, "Right"))    o->rule_type = 1;
        else if (!strcmp(v->data.string, "Midpoint")) o->rule_type = 2;
    } else if (!strcmp(key, "RombergQuadrature") && v->type == EXPR_SYMBOL) {
        if      (v->data.symbol.name == SYM_True)  o->romberg = true;
        else if (v->data.symbol.name == SYM_False) o->romberg = false;
    } else if (!strcmp(key, "Points") && v->type == EXPR_INTEGER) {
        long pts = v->data.integer;
        if (pts < 2) pts = 2;
        if (pts > 5) pts = 5;
        o->nc_points = (int)pts;
    }
}

static bool ni_apply_option_value(const char* name, Expr* rhs, NiOpts* o);

bool ni_apply_option(Expr* rule, NiOpts* o) {
    Expr* lhs = rule->data.function.args[0];
    Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;
    /* NIntegrate is HoldAll, so option values arrive unevaluated: the numeric
     * settings are evaluated first (PrecisionGoal -> i with i = 1 stayed
     * unevaluated).  Method keeps its literal form (the parsed options borrow
     * its strings), Exclusions is read structurally, and the monitors are
     * expressions in the integration variable. */
    if (name == SYM_WorkingPrecision || name == SYM_AccuracyGoal
        || name == SYM_PrecisionGoal || name == SYM_MaxRecursion
        || name == SYM_MinRecursion || name == SYM_MaxPoints) {
        Expr* v = eval_and_free(expr_copy(rhs));
        bool ok = v && ni_apply_option_value(name, v, o);
        expr_free(v);
        return ok;
    }
    return ni_apply_option_value(name, rhs, o);
}

static bool ni_apply_option_value(const char* name, Expr* rhs, NiOpts* o) {

    if (name == SYM_Method) {
        Expr* m = rhs;
        /* Method -> {"name", subopts...} or Method -> "name" or symbol. */
        bool is_list = m->type == EXPR_FUNCTION
            && m->data.function.head->type == EXPR_SYMBOL
            && m->data.function.head->data.symbol.name == SYM_List
            && m->data.function.arg_count >= 1;
        /* "Trapezoidal" is the plain nested trapezoidal rule, doubled until
         * two levels agree: the method for a periodic integrand over a period,
         * where it converges exponentially and a Romberg table (the
         * "TrapezoidalRule" default) would only mix in the aliased coarse
         * levels.  An explicit "RombergQuadrature" sub-option still wins. */
        Expr* mn = is_list ? m->data.function.args[0] : m;
        if (mn->type == EXPR_STRING && !strcmp(mn->data.string, "Trapezoidal"))
            o->romberg = false;
        if (is_list) {
            for (size_t i = 1; i < m->data.function.arg_count; i++)
                ni_apply_method_subopt(m->data.function.args[i], o);
            m = m->data.function.args[0];
        }
        if (m->type == EXPR_STRING) {
            o->method_name = m->data.string;
            o->method = ni_method_from_string(m->data.string);
            return true;
        }
        if (m->type == EXPR_SYMBOL) {
            if (m->data.symbol.name == SYM_Automatic) { o->method = NI_AUTO; o->method_name = NULL; return true; }
            o->method_name = m->data.symbol.name;
            o->method = ni_method_from_string(m->data.symbol.name);
            return true;
        }
        o->method = NI_AUTO;
        return true;
    }
    if (name == SYM_WorkingPrecision) {
        if (!ni_parse_working_precision(rhs, &o->prec_mpfr, &o->bits)) {
            ni_warn("badopt", "invalid WorkingPrecision value"); return false;
        }
        return true;
    }
    if (name == SYM_AccuracyGoal) {
        o->acc_goal_user = true;
        return ni_parse_goal(rhs, &o->acc_goal);
    }
    if (name == SYM_PrecisionGoal) return ni_parse_goal(rhs, &o->prec_goal);
    if (name == SYM_MaxRecursion)  return ni_parse_int(rhs, &o->max_recursion, true);
    if (name == SYM_MinRecursion)  return ni_parse_int(rhs, &o->min_recursion, true);
    if (name == SYM_MaxPoints) {
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) { o->max_points = -1; return true; }
        double d;
        if (ni_to_double_real(rhs, &d) && d >= 1.0) { o->max_points = (long)d; return true; }
        ni_warn("badopt", "MaxPoints must be a positive integer or Automatic"); return false;
    }
    if (name == SYM_Exclusions)       { o->exclusions = rhs; return true; }
    if (name == SYM_EvaluationMonitor) return true;   /* accepted, ignored */
    return false;
}

/* Iterator spec: a List whose first element is a symbol and with >= 3 parts
 * ({x, xmin, xmax} or a {x, x0, x1, ...} contour / split list). */
bool ni_is_spec(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.head->data.symbol.name != SYM_List) return false;
    size_t n = e->data.function.arg_count;
    return n >= 3 && e->data.function.args[0]->type == EXPR_SYMBOL;
}

/* ------------------------------------------------------------------ *
 *  Convergence-tolerance helper                                       *
 * ------------------------------------------------------------------ */

/* Effective relative / absolute tolerances (machine).  PrecisionGoal default
 * for machine working precision is half the machine precision; AccuracyGoal
 * default is Infinity (no absolute target). */
void ni_machine_tols(const NiOpts* o, double* reltol, double* abstol) {
    double pg = o->prec_goal;
    if (pg < 0.0) pg = 0.5 * NUMERIC_MACHINE_PRECISION_DIGITS;   /* ~8 digits */
    *reltol = pow(10.0, -pg);
    if (*reltol < NI_MACHINE_MIN_RELTOL) *reltol = NI_MACHINE_MIN_RELTOL;
    *abstol = (o->acc_goal > 0.0) ? pow(10.0, -o->acc_goal) : 0.0;
}

/* Working precision of the run in decimal digits (machine, or the requested
 * MPFR target). */
double ni_wp_digits(const NiOpts* o) {
    if (o->prec_mpfr) {
        long bits = o->target_bits > 0 ? o->target_bits : o->bits;
        return numeric_bits_to_digits(bits);
    }
    return NUMERIC_MACHINE_PRECISION_DIGITS;
}

#ifdef USE_MPFR
#endif

/* The goals the rules were actually asked to meet, in digits, for the
 * shortfall test of ni_warn_goal.  An Automatic PrecisionGoal resolves exactly
 * as the rules resolve it -- half the machine digits (ni_machine_tols, capped at
 * 14) at machine precision, WorkingPrecision - 10 under MPFR (ni_mpfr_reltol)
 * -- and an Automatic AccuracyGoal adds no absolute term, as in ni_machine_tols.
 * The shared nc_resolve_goal reads Automatic as WorkingPrecision - 2 (~14
 * digits at machine precision): testing the 8-digit Automatic run against that
 * both warned on results that had met their goal and stated a tolerance
 * (~1e-14 |I|) the run had never been asked for. */
void ni_effective_goals(const NiOpts* o, double* acc_digits,
                               double* prec_digits) {
    double rt;
#ifdef USE_MPFR
    if (o->prec_mpfr) rt = ni_mpfr_reltol(o);
    else
#endif
    {
        double at;
        ni_machine_tols(o, &rt, &at);
    }
    *prec_digits = (o->prec_goal > 0.0) ? o->prec_goal
                 : (rt > 0.0 ? -log10(rt) : INFINITY);
    *acc_digits = (o->acc_goal > 0.0) ? o->acc_goal : INFINITY;
}

/* Map MaxRecursion to a tanh-sinh / sinh-sinh level count. */
int ni_de_levels(const NiOpts* o) {
    int r = o->max_recursion;
    if (r < 0) return NI_DE_LEVELS_AUTO;
    if (r < NI_DE_LEVELS_MIN) return NI_DE_LEVELS_MIN;
    if (r > NI_DE_LEVELS_MAX) return NI_DE_LEVELS_MAX;
    return r;
}

#ifdef USE_MPFR
/* Relative tolerance for the MPFR double-exponential path.  PrecisionGoal
 * defaults to ~10 digits below the working precision. */
double ni_mpfr_reltol(const NiOpts* o) {
    long bits = o->target_bits > 0 ? o->target_bits : o->bits;
    double target_digits = numeric_bits_to_digits(bits);
    double pg = (o->prec_goal > 0.0) ? o->prec_goal : (target_digits - 10.0);
    if (pg < 1.0) pg = 1.0;
    double rt = pow(10.0, -pg);
    if (!(rt > 0.0)) rt = 1e-300;   /* double underflow guard at very high precision */
    return rt;
}

int ni_mpfr_levels(const NiOpts* o) {
    int L = ni_de_levels(o);
    return L < NI_MPFR_MIN_LEVELS ? NI_MPFR_MIN_LEVELS : L;
}
#endif

/* Map MaxRecursion / MaxPoints to gkadapt resource caps. */
void ni_gk_budget(const NiOpts* o, int* max_subdiv, long* max_eval) {
    int r = o->max_recursion;
    if (r < 0) {
        *max_subdiv = NI_GK_AUTO_SUBDIV;   /* Automatic */
    } else if (r == 0) {
        *max_subdiv = 0;                   /* no subdivision */
    } else {
        int cap = r < NI_GK_MAX_RECURSION ? (1 << r) : (1 << NI_GK_MAX_RECURSION);
        if (cap > NI_GK_MAX_SUBDIV) cap = NI_GK_MAX_SUBDIV;
        *max_subdiv = cap;
    }
    if (o->min_recursion > 0 && *max_subdiv < o->min_recursion)
        *max_subdiv = o->min_recursion;
    *max_eval = (o->max_points > 0) ? o->max_points : 0;
}

/* The option defaults of one call, bound to its context `cx`. */
void ni_opts_init(NiOpts* o, NiContext* cx) {
    o->method = NI_AUTO;
    o->method_name = NULL;
    o->prec_mpfr = false; o->bits = 0; o->target_bits = 0;
    /* Default AccuracyGoal -> MachinePrecision (a ~15.95-digit absolute-error
     * floor); PrecisionGoal stays Automatic (-> WorkingPrecision/2).  The floor
     * only relaxes the combined tolerance 10^-a + |x| 10^-p, since a finite a
     * adds a positive term where the old Automatic contributed none. */
    o->acc_goal = NUMERIC_MACHINE_PRECISION_DIGITS; o->prec_goal = -1.0;
    o->acc_goal_user = false;
    o->max_recursion = -1; o->min_recursion = 0; o->max_points = -1;
    o->exclusions = NULL;
    o->rule_type = 0; o->romberg = true; o->nc_points = 3;
    o->spec_nodes = NULL; o->spec_nnodes = 0;
    o->pre_body = NULL; o->exact_body = NULL;
    o->cx = cx;
}

/* The equally-spaced rule a fixed-rule Method names (TrapezoidalRule,
 * NewtonCotesRule, RiemannRule with its "Type"). */
NcrRuleKind ni_ncr_kind(const NiOpts* o) {
    if (o->method == NI_TRAP)        return NCR_TRAPEZOIDAL;
    if (o->method == NI_NEWTONCOTES) return NCR_NEWTONCOTES;
    return (o->rule_type == 1) ? NCR_RIEMANN_RIGHT
         : (o->rule_type == 2) ? NCR_RIEMANN_MIDPOINT
                               : NCR_RIEMANN_LEFT;
}
