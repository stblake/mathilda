/*
 * nint_options.c -- NIntegrate: options, Method names, iterator-bound classification, tolerances and budgets.
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"
#include "nrule.h"
#include "print.h"   /* expr_to_string: the sub-option in a message */
#include <limits.h>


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
        || m == NI_DUFFY || m == NI_MDRULE || m == NI_CARTESIAN
        || m == NI_LOCALADAPT || m == NI_LK || m == NI_CC
        || m == NI_DEOSC || m == NI_EXTRAPOSC;
}

static bool ni_is_known_option(const char* s) {
    return s == SYM_Method || s == SYM_WorkingPrecision
        || s == SYM_AccuracyGoal || s == SYM_PrecisionGoal
        || s == SYM_MaxRecursion || s == SYM_MinRecursion
        || s == SYM_MaxPoints || s == SYM_Exclusions
        || s == SYM_EvaluationMonitor || s == SYM_Compiled;
}

/* An option-shaped trailing argument: lhs -> rhs or lhs :> rhs with a symbol
 * or string lhs.  An iterator is a List, so every such argument is peeled off
 * as an option; one NIntegrate does not know is reported by
 * ni_is_known_option_arg's caller (NIntegrate::optx). */
bool ni_is_option_arg(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* lhs = e->data.function.args[0];
    return lhs->type == EXPR_SYMBOL || lhs->type == EXPR_STRING;
}

/* An option argument whose name NIntegrate knows (a symbol). */
bool ni_is_known_option_arg(Expr* e) {
    if (!ni_is_option_arg(e)) return false;
    Expr* lhs = e->data.function.args[0];
    return lhs->type == EXPR_SYMBOL && ni_is_known_option(lhs->data.symbol.name);
}

/* Resolve a Method name to its engine.  Strategies/rules that this build
 * actually realises map to a live engine; recognised-but-unrealised rules map
 * to their semantic enum (gated by ni_method_implemented) so flipping them on
 * later is a one-line change; anything unknown is NI_UNIMPL.  The named rules
 * and strategies of nint_rules.c also set the rule / strategy they stand for
 * in o->rs (a rule named as the method runs under GlobalAdaptive). */
static NiMethod ni_method_from_string(const char* s, NiOpts* o) {
    if (!strcmp(s, "GlobalAdaptive")) {
        o->rs.strategy = NI_STRAT_GLOBAL; return NI_GK;
    }
    if (!strcmp(s, "LocalAdaptive")) {
        o->rs.strategy = NI_STRAT_LOCAL; return NI_LOCALADAPT;
    }
    if (!strcmp(s, "GaussKronrodRule"))   { o->rs.rule = NI_RULE_GK; return NI_GK; }
    if (!strcmp(s, "LobattoKronrodRule")) { o->rs.rule = NI_RULE_LK; return NI_LK; }
    if (!strcmp(s, "ClenshawCurtisRule")) { o->rs.rule = NI_RULE_CC; return NI_CC; }
    if (!strcmp(s, "DoubleExponentialOscillatory")) return NI_DEOSC;
    if (!strcmp(s, "ExtrapolatingOscillatory"))     return NI_EXTRAPOSC;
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
    /* preprocessors: the Automatic method (or an inner Method sub-option)
     * with steps switched, or on the unit cube (ni_apply_method_subopts) */
    if (!strcmp(s, "SymbolicPreprocessing")) return NI_AUTO;
    if (!strcmp(s, "UnitCubeRescaling")) { o->ucr = true; return NI_AUTO; }
    /* MultipanelRule, and any unknown name: not implemented as a distinct
     * rule. */
    return NI_UNIMPL;
}

/* The value of a numeric sub-option, evaluated (Method arrives held). */
static bool ni_subopt_int(Expr* v, long lo, long hi, bool allow_auto, bool allow_inf,
                          int* out) {
    if (v->type == EXPR_SYMBOL && allow_auto && v->data.symbol.name == SYM_Automatic) {
        *out = -1; return true;
    }
    Expr* e = eval_and_free(expr_copy(v));
    bool ok = false;
    if (e && e->type == EXPR_INTEGER && e->data.integer >= lo && e->data.integer <= hi) {
        *out = (int)e->data.integer; ok = true;
    } else if (e && allow_inf && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity) {
        *out = INT_MAX; ok = true;
    }
    expr_free(e);
    return ok;
}

static NrKind ni_nr_kind(NiRuleKind k) {
    return k == NI_RULE_LK ? NR_LOBATTO_KRONROD
         : k == NI_RULE_CC ? NR_CLENSHAW_CURTIS
         : k == NI_RULE_NC ? NR_NEWTON_COTES : NR_GAUSS_KRONROD;
}

static bool ni_apply_rule_subopts(Expr* const* subs, size_t n, NiOpts* o, const char* mname);

/* The nested rule of a strategy: Method -> rule | {rule, rule sub-options}.
 * Gauss-Kronrod, Lobatto-Kronrod, Clenshaw-Curtis and Newton-Cotes panel
 * rules are accepted; another method name cannot be a strategy's rule. */
static bool ni_apply_nested_rule(Expr* v, NiOpts* o, const char* strategy) {
    Expr* name = v;
    Expr* const* subs = NULL;
    size_t nsub = 0;
    if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL
        && v->data.function.head->data.symbol.name == SYM_List
        && v->data.function.arg_count >= 1) {
        name = v->data.function.args[0];
        subs = v->data.function.args + 1;
        nsub = v->data.function.arg_count - 1;
    }
    const char* s = name->type == EXPR_STRING ? name->data.string
                  : name->type == EXPR_SYMBOL ? name->data.symbol.name : NULL;
    if (s && name->type == EXPR_SYMBOL && name->data.symbol.name == SYM_Automatic) {
        o->rs.rule = NI_RULE_GK;
    } else if (s && !strcmp(s, "GaussKronrodRule"))   o->rs.rule = NI_RULE_GK;
    else if (s && !strcmp(s, "LobattoKronrodRule"))   o->rs.rule = NI_RULE_LK;
    else if (s && !strcmp(s, "ClenshawCurtisRule"))   o->rs.rule = NI_RULE_CC;
    else if (s && !strcmp(s, "NewtonCotesRule"))      o->rs.rule = NI_RULE_NC;
    else {
        ni_warn("method", "the strategy \"%s\" takes the rule \"GaussKronrodRule\", "
                "\"LobattoKronrodRule\", \"ClenshawCurtisRule\" or \"NewtonCotesRule\" "
                "as its Method; returning unevaluated", strategy);
        return false;
    }
    return ni_apply_rule_subopts(subs, nsub, o, s ? s : "GaussKronrodRule");
}

/* "Points" of the panel rule o->rs.rule. */
static bool ni_apply_rule_points(Expr* v, NiOpts* o, const char* mname) {
    NrKind k = ni_nr_kind(o->rs.rule);
    int p;
    if (!ni_subopt_int(v, nr_points_min(k), nr_points_max(k), true, false, &p)) {
        ni_warn("badopt", "the \"Points\" sub-option of the method \"%s\" must be "
                "Automatic or an integer from %d to %d", mname, nr_points_min(k),
                nr_points_max(k));
        return false;
    }
    o->rs.points = p;
    return true;
}

/* Unpack a sub-option rule ("name" -> value); false when it is not one. */
static bool ni_subopt_parts(Expr* sub, Expr** k, Expr** v) {
    if (!sub || sub->type != EXPR_FUNCTION) return false;
    Expr* h = sub->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    if ((h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed)
        || sub->data.function.arg_count != 2) return false;
    *k = sub->data.function.args[0];
    *v = sub->data.function.args[1];
    return true;
}

static void ni_warn_subopt_unknown(Expr* sub, const char* mname) {
    char* s = expr_to_string(sub);
    ni_warn("optx", "Unknown option %s for the method \"%s\"; returning unevaluated.",
            s ? s : "?", mname);
    free(s);
}

/* The sub-options of a panel rule named on its own or nested in a strategy:
 * "Points" (and "SymbolicProcessing", accepted and ignored). */
static bool ni_apply_rule_subopts(Expr* const* subs, size_t n, NiOpts* o, const char* mname) {
    for (size_t i = 0; i < n; i++) {
        Expr *k, *v;
        if (!ni_subopt_parts(subs[i], &k, &v) || k->type != EXPR_STRING) {
            ni_warn_subopt_unknown(subs[i], mname);
            return false;
        }
        const char* key = k->data.string;
        if (!strcmp(key, "Points")) {
            if (!ni_apply_rule_points(v, o, mname)) return false;
        } else if (!strcmp(key, "SymbolicProcessing")) {
            /* accepted: no symbolic preprocessing is done for these rules */
        } else {
            ni_warn_subopt_unknown(subs[i], mname);
            return false;
        }
    }
    return true;
}

/* The sub-options of "GlobalAdaptive" / "LocalAdaptive". */
static bool ni_apply_strategy_subopts(Expr* const* subs, size_t n, NiOpts* o,
                                      const char* mname) {
    bool global = o->rs.strategy == NI_STRAT_GLOBAL;
    for (size_t i = 0; i < n; i++) {
        Expr *k, *v;
        if (!ni_subopt_parts(subs[i], &k, &v)) {
            ni_warn_subopt_unknown(subs[i], mname);
            return false;
        }
        if (k->type == EXPR_SYMBOL && k->data.symbol.name == SYM_Method) {
            if (!ni_apply_nested_rule(v, o, mname)) return false;
            continue;
        }
        if (k->type != EXPR_STRING) { ni_warn_subopt_unknown(subs[i], mname); return false; }
        const char* key = k->data.string;
        int iv;
        if (!strcmp(key, "SingularityHandler")) {
            const char* hs = v->type == EXPR_STRING ? v->data.string
                           : v->type == EXPR_SYMBOL ? v->data.symbol.name : NULL;
            if (v->type == EXPR_SYMBOL && hs == SYM_Automatic) o->rs.handler = NI_SH_AUTO;
            else if (v->type == EXPR_SYMBOL && hs == SYM_None) o->rs.handler = NI_SH_NONE;
            else if (v->type == EXPR_STRING && !strcmp(hs, "IMT")) o->rs.handler = NI_SH_IMT;
            else if (v->type == EXPR_STRING && !strcmp(hs, "DoubleExponential")) o->rs.handler = NI_SH_DE;
            else if (v->type == EXPR_STRING && !strcmp(hs, "SidiSin")) o->rs.handler = NI_SH_SIDISIN;
            else {
                ni_warn("badopt", "the \"SingularityHandler\" of the method \"%s\" must be "
                        "Automatic, None, \"IMT\", \"DoubleExponential\" or \"SidiSin\"", mname);
                return false;
            }
        } else if (!strcmp(key, "SingularityDepth")) {
            if (!ni_subopt_int(v, 0, 1000000, true, true, &iv)) {
                ni_warn("badopt", "the \"SingularityDepth\" of the method \"%s\" must be "
                        "Automatic, Infinity or a non-negative integer", mname);
                return false;
            }
            o->rs.sing_depth = iv;
        } else if (!strcmp(key, "MaxErrorIncreases") && global) {
            if (!ni_subopt_int(v, 0, INT_MAX - 1, true, true, &iv)) {
                ni_warn("badopt", "the \"MaxErrorIncreases\" of the method \"%s\" must be "
                        "Automatic, Infinity or a non-negative integer", mname);
                return false;
            }
            o->rs.max_err_incr = iv;
        } else if (!strcmp(key, "Partitioning")) {
            if (!ni_subopt_int(v, 2, 64, true, false, &iv)) {
                ni_warn("badopt", "the \"Partitioning\" of the method \"%s\" must be "
                        "Automatic or an integer from 2 to 64", mname);
                return false;
            }
            o->rs.partitioning = iv;
        } else if (!strcmp(key, "SymbolicProcessing")) {
            /* accepted and ignored */
        } else {
            ni_warn_subopt_unknown(subs[i], mname);
            return false;
        }
    }
    return true;
}

static bool ni_apply_method_subopt(Expr* sub, NiOpts* o, const Expr* spec);
static void ni_warn_method_value(const Expr* rhs);

static bool ni_apply_option_value(const char* name, Expr* rhs, NiOpts* o);

/* True / False of a sub-option, false (NIntegrate::badopt) otherwise. */
static bool ni_subopt_bool(Expr* v, const char* key, const char* mname, bool* out) {
    if (v->type == EXPR_SYMBOL && (v->data.symbol.name == SYM_True
                                   || v->data.symbol.name == SYM_False)) {
        *out = v->data.symbol.name == SYM_True;
        return true;
    }
    ni_warn("badopt", "the \"%s\" sub-option of the method \"%s\" must be True or False",
            key, mname);
    return false;
}

/* The sub-options of the preprocessors "SymbolicPreprocessing" (which steps
 * of the automatic symbolic preprocessing run) and "UnitCubeRescaling" (the
 * ranges mapped onto the unit cube), and their Method -> inner method, which
 * is parsed as a Method value of its own.  The steps switched off are kept
 * across the inner method's parse. */
static bool ni_apply_preprocessor_subopts(Expr* const* subs, size_t n, NiOpts* o,
                                          const Expr* spec) {
    const char* mname = o->method_name;
    bool sympre = !strcmp(mname, "SymbolicPreprocessing");
    Expr* inner = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr *k, *v;
        if (!ni_subopt_parts(subs[i], &k, &v)) { ni_warn_subopt_unknown(subs[i], mname); return false; }
        if (k->type == EXPR_SYMBOL && k->data.symbol.name == SYM_Method) { inner = v; continue; }
        const char* key = k->type == EXPR_STRING ? k->data.string : NULL;
        bool b;
        if (key && !strcmp(key, "SymbolicProcessing")) continue;   /* accepted */
        if (key && sympre && (!strcmp(key, "EvenOddSubdivision")
                              || !strcmp(key, "SymbolicPiecewiseSubdivision")
                              || !strcmp(key, "OscillatorySelection"))) {
            if (!ni_subopt_bool(v, key, mname, &b)) return false;
            unsigned bit = !strcmp(key, "EvenOddSubdivision") ? NI_PP_NO_EVENODD
                         : !strcmp(key, "OscillatorySelection") ? NI_PP_NO_OSC
                         : NI_PP_NO_PIECEWISE;
            if (b) o->pp_off &= ~bit; else o->pp_off |= bit;
            continue;
        }
        if (key && !sympre && !strcmp(key, "FunctionalRangeChange")) {
            if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) { o->ucr_frc = true; continue; }
            if (!ni_subopt_bool(v, key, mname, &b)) return false;
            o->ucr_frc = b;
            continue;
        }
        ni_warn_optx(k, spec);
        return false;
    }
    if (inner) {
        bool ucr = o->ucr, frc = o->ucr_frc;
        unsigned pp = o->pp_off;
        o->ucr = false;
        if (!ni_apply_option_value(SYM_Method, inner, o)) return false;
        if (o->ucr && ucr) {
            ni_warn("method", "\"UnitCubeRescaling\" cannot be nested in itself");
            return false;
        }
        o->pp_off |= pp;
        if (ucr) { o->ucr = true; o->ucr_frc = frc; o->ucr_method = inner; }
    }
    return true;
}

/* The sub-options of Method -> {"name", subopts...} (`spec` the whole Method
 * value), for the method already resolved into o->method.  One policy for
 * every method, all leaving the call unevaluated: an entry that is not a
 * rule makes the Method value malformed (NIntegrate::method); an unknown
 * sub-option is NIntegrate::optx; a bad value NIntegrate::badopt.  The
 * strategies, the rules and the oscillatory methods of nint_rules.c check
 * their own sub-options; the other methods check theirs against
 * NI_METHOD_SUBOPTS (ni_apply_method_subopt). */
static bool ni_apply_method_subopts(Expr* const* subs, size_t n, NiOpts* o,
                                    const Expr* spec) {
    const char* mname = o->method_name ? o->method_name : "Automatic";
    for (size_t i = 0; i < n; i++) {
        Expr* sh = subs[i]->type == EXPR_FUNCTION ? subs[i]->data.function.head : NULL;
        if (!sh || sh->type != EXPR_SYMBOL
            || (sh->data.symbol.name != SYM_Rule && sh->data.symbol.name != SYM_RuleDelayed)
            || subs[i]->data.function.arg_count != 2) {
            ni_warn_method_value(spec);
            return false;
        }
    }
    if (o->method_name && (!strcmp(o->method_name, "SymbolicPreprocessing")
                           || !strcmp(o->method_name, "UnitCubeRescaling")))
        return ni_apply_preprocessor_subopts(subs, n, o, spec);
    switch (o->method) {
    case NI_GK:
        if (o->method_name && !strcmp(o->method_name, "GaussKronrodRule"))
            return ni_apply_rule_subopts(subs, n, o, mname);
        return ni_apply_strategy_subopts(subs, n, o, mname);
    case NI_LOCALADAPT:
        return ni_apply_strategy_subopts(subs, n, o, mname);
    case NI_LK:
    case NI_CC:
        return ni_apply_rule_subopts(subs, n, o, mname);
    case NI_DEOSC:
    case NI_EXTRAPOSC:
        for (size_t i = 0; i < n; i++) {
            Expr *k, *v;
            if (ni_subopt_parts(subs[i], &k, &v) && k->type == EXPR_STRING
                && !strcmp(k->data.string, "SymbolicProcessing"))
                continue;
            ni_warn_subopt_unknown(subs[i], mname);
            return false;
        }
        return true;
    default:
        for (size_t i = 0; i < n; i++)
            if (!ni_apply_method_subopt(subs[i], o, spec)) return false;
        return true;
    }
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

/* The sub-option names a Method -> {"name", subopts...} specification may
 * carry: those the rules read (below, and the strategy options the engines
 * take) and those the strategies document and the engines accept without
 * acting on them yet.  Any other name is a typo or an option of something
 * else, and is reported (NIntegrate::optx) rather than silently dropped.
 * A rule that starts reading a new sub-option adds its name here. */
static const char* const NI_METHOD_SUBOPTS[] = {
    "Type", "RombergQuadrature", "Points", "Method",
    "MaxErrorIncreases", "SingularityHandler", "SingularityDepth",
    "Partitioning", "SymbolicProcessing", "MinRecursion", "MaxRecursion",
    "MaxPoints", "RandomSeed", "Kernel", "Amplitude", "DifferentialMatrix",
    "ExcludedForms", "TimeConstraint", "EvenOddSubdivision",
    "OscillatorySelection", "SymbolicPiecewiseSubdivision",
    "UnitCubeRescaling", "FunctionalRangeCheck", "VerifyConvergence",
    "MaxPartitions", "Generators", "Symmetric", "SamplingPoints",
    "Coordinates"
};

static bool ni_method_subopt_known(const char* k) {
    for (size_t i = 0; i < sizeof NI_METHOD_SUBOPTS / sizeof NI_METHOD_SUBOPTS[0]; i++)
        if (!strcmp(k, NI_METHOD_SUBOPTS[i])) return true;
    return false;
}

/* NIntegrate::optx for an unknown option `key` of the call or of a Method
 * specification `where` (both printed). */
void ni_warn_optx(const Expr* key, const Expr* where) {
    char* ks = key->type == EXPR_STRING ? NULL : expr_to_string((Expr*)key);
    char* ws = expr_to_string((Expr*)where);
    ni_warn("optx", "Unknown option %s in %s.",
            key->type == EXPR_STRING ? key->data.string : (ks ? ks : "?"),
            ws ? ws : "?");
    free(ks);
    free(ws);
}

/* NIntegrate::badopt for an option value of the wrong kind. */
static void ni_warn_badopt(const char* name, const Expr* rhs, const char* expected) {
    char* vs = expr_to_string((Expr*)rhs);
    ni_warn("badopt", "Value of option %s -> %s is not %s.", name, vs ? vs : "?",
            expected);
    free(vs);
}

/* NIntegrate::method for a Method value that names no method. */
static void ni_warn_method_value(const Expr* rhs) {
    char* vs = expr_to_string((Expr*)rhs);
    ni_warn("method", "Value of option Method -> %s is not Automatic, a "
            "string, or a list beginning with a string followed by rules.",
            vs ? vs : "?");
    free(vs);
}

/* A sub-option "name" -> value inside Method -> {"rule", subopts...}: the
 * fixed rules read "Type" (Riemann sampling), "RombergQuadrature"
 * (Trapezoidal / Newton-Cotes extrapolation) and "Points" (Newton-Cotes panel
 * order).  False, with NIntegrate::optx for a name not in NI_METHOD_SUBOPTS
 * and NIntegrate::method for an entry that is not a rule; `spec` is the
 * whole Method value. */
static bool ni_apply_method_subopt(Expr* sub, NiOpts* o, const Expr* spec) {
    if (!sub || sub->type != EXPR_FUNCTION
        || sub->data.function.head->type != EXPR_SYMBOL
        || (sub->data.function.head->data.symbol.name != SYM_Rule
            && sub->data.function.head->data.symbol.name != SYM_RuleDelayed)
        || sub->data.function.arg_count != 2) {
        ni_warn_method_value(spec);
        return false;
    }
    Expr* k = sub->data.function.args[0];
    Expr* v = sub->data.function.args[1];
    const char* key = k->type == EXPR_STRING ? k->data.string
                    : k->type == EXPR_SYMBOL ? k->data.symbol.name : NULL;
    if (!key || !ni_method_subopt_known(key)) { ni_warn_optx(k, spec); return false; }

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
    return true;
}

static bool ni_apply_option_value(const char* name, Expr* rhs, NiOpts* o);

bool ni_apply_option(Expr* rule, NiOpts* o) {
    Expr* lhs = rule->data.function.args[0];
    Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;
    /* NIntegrate is HoldAll, so option values arrive unevaluated: the numeric
     * settings (and Compiled) are evaluated first (PrecisionGoal -> i with
     * i = 1 stayed unevaluated).  Method keeps its literal form (the parsed
     * options borrow its strings), Exclusions is read structurally, and the
     * monitor is an expression in the integration variables, evaluated at
     * every sample. */
    if (name == SYM_WorkingPrecision || name == SYM_AccuracyGoal
        || name == SYM_PrecisionGoal || name == SYM_MaxRecursion
        || name == SYM_MinRecursion || name == SYM_MaxPoints
        || name == SYM_Compiled) {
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
        /* the name first, then its sub-options, which depend on it */
        Expr* const* subs = is_list ? m->data.function.args + 1 : NULL;
        size_t nsubs = is_list ? m->data.function.arg_count - 1 : 0;
        if (is_list) m = m->data.function.args[0];
        if (m->type == EXPR_STRING) {
            o->method_name = m->data.string;
            o->method = ni_method_from_string(m->data.string, o);
        } else if (m->type == EXPR_SYMBOL) {
            if (m->data.symbol.name == SYM_Automatic) { o->method = NI_AUTO; o->method_name = NULL; }
            else {
                o->method_name = m->data.symbol.name;
                o->method = ni_method_from_string(m->data.symbol.name, o);
            }
        } else {
            /* a number, an expression, an empty list: not a method */
            ni_warn_method_value(rhs);
            return false;
        }
        if (o->method == NI_UNIMPL) return true;   /* reported by the caller */
        return ni_apply_method_subopts(subs, nsubs, o, rhs);
    }
    if (name == SYM_WorkingPrecision) {
        if (!ni_parse_working_precision(rhs, &o->prec_mpfr, &o->bits)) {
            ni_warn_badopt("WorkingPrecision", rhs,
                           "a positive number or MachinePrecision");
            return false;
        }
        return true;
    }
    if (name == SYM_AccuracyGoal || name == SYM_PrecisionGoal) {
        bool acc = name == SYM_AccuracyGoal;
        if (!ni_parse_goal(rhs, acc ? &o->acc_goal : &o->prec_goal)) {
            ni_warn_badopt(acc ? "AccuracyGoal" : "PrecisionGoal", rhs,
                           "a positive number, Infinity, MachinePrecision or Automatic");
            return false;
        }
        if (acc) o->acc_goal_user = true;
        return true;
    }
    if (name == SYM_MaxRecursion || name == SYM_MinRecursion) {
        bool mx = name == SYM_MaxRecursion;
        if (!ni_parse_int(rhs, mx ? &o->max_recursion : &o->min_recursion, true)) {
            ni_warn_badopt(mx ? "MaxRecursion" : "MinRecursion", rhs,
                           "a non-negative integer or Automatic");
            return false;
        }
        if (!mx && o->min_recursion < 0) o->min_recursion = 0;   /* Automatic */
        return true;
    }
    if (name == SYM_MaxPoints) {
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) { o->max_points = -1; return true; }
        double d;
        if (ni_to_double_real(rhs, &d) && d >= 1.0) { o->max_points = (long)d; return true; }
        ni_warn_badopt("MaxPoints", rhs, "a positive integer or Automatic");
        return false;
    }
    /* Exclusions -> None (the default) and -> Automatic both leave the
     * automatic treatment of the integrand's singular and piecewise points
     * on; only explicit points or equations add to it. */
    if (name == SYM_Exclusions) {
        if (rhs->type == EXPR_SYMBOL
            && (rhs->data.symbol.name == SYM_None || rhs->data.symbol.name == SYM_Automatic))
            o->exclusions = NULL;
        else
            o->exclusions = rhs;
        return true;
    }
    /* Compiled -> False samples through the interpreter everywhere; True and
     * Automatic leave the compiled samplers on (each falls back to the
     * interpreter for an integrand it cannot compile). */
    if (name == SYM_Compiled) {
        if (rhs->type == EXPR_SYMBOL
            && (rhs->data.symbol.name == SYM_True || rhs->data.symbol.name == SYM_False
                || rhs->data.symbol.name == SYM_Automatic)) {
            o->compiled_off = rhs->data.symbol.name == SYM_False;
            return true;
        }
        ni_warn_badopt("Compiled", rhs, "True, False or Automatic");
        return false;
    }
    if (name == SYM_EvaluationMonitor) {
        o->monitor = (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_None)
                   ? NULL : rhs;
        return true;
    }
    return false;
}

/* PrecisionGoal beyond what the working precision can deliver: a machine
 * run asks its rules for at most NI_MACHINE_MIN_RELTOL (two digits above the
 * double's rounding unit), a WorkingPrecision run for at most its precision.
 * NIntegrate::precw states the digits the run will aim for instead of
 * clamping in silence; the integration goes ahead.  False when it warned. */
bool ni_check_goals(const NiOpts* o) {
    double pg = o->prec_goal;
    if (!(pg > 0.0) || !isfinite(pg)) return true;
    double cap = o->prec_mpfr ? ni_wp_digits(o) : -log10(NI_MACHINE_MIN_RELTOL);
    if (pg <= cap + 1e-9) return true;
    if (o->prec_mpfr)
        ni_warn("precw", "The PrecisionGoal (%.4g) is larger than the "
                "WorkingPrecision (%.4g digits); the result has at most %.4g "
                "digits. Increase WorkingPrecision to reach the goal.",
                pg, cap, cap);
    else
        ni_warn("precw", "The PrecisionGoal (%.4g) is beyond what machine "
                "precision can deliver; the integration aims for %.4g digits. "
                "Use WorkingPrecision -> n with n above %.4g to reach the goal.",
                pg, cap, pg);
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
/* Relative tolerance for the MPFR rules.  PrecisionGoal defaults to
 * NI_MPFR_GOAL_MARGIN digits below the working precision, so a converged
 * result carries (nearly) every digit it is labelled with. */
double ni_mpfr_reltol(const NiOpts* o) {
    long bits = o->target_bits > 0 ? o->target_bits : o->bits;
    double target_digits = numeric_bits_to_digits(bits);
    double pg = (o->prec_goal > 0.0) ? o->prec_goal
                                     : (target_digits - NI_MPFR_GOAL_MARGIN);
    if (pg < 1.0) pg = 1.0;
    double rt = pow(10.0, -pg);
    if (!(rt > 0.0)) rt = 1e-300;   /* double underflow guard at very high precision */
    /* An explicit AccuracyGoal: the goal is met once the error is below
     * max(10^-AccuracyGoal, |I| 10^-PrecisionGoal), so the rules, which take
     * a relative tolerance only, are asked for 10^-AccuracyGoal / |I| when
     * that is the looser.  |I| is bounded by the L1 estimate mp_abs_mag
     * (>= |I|), which keeps the absolute error below 10^-AccuracyGoal. */
    if (o->acc_goal_user && o->acc_goal > 0.0 && isfinite(o->acc_goal)
        && o->mp_abs_mag > 0.0 && isfinite(o->mp_abs_mag)) {
        double ra = pow(10.0, -o->acc_goal) / o->mp_abs_mag;
        if (ra > rt) rt = ra > 0.1 ? 0.1 : ra;
    }
    /* a piece of a split range: its share of the whole run's goal */
    if (o->mp_abs_floor > 0.0 && o->mp_abs_mag > 0.0 && isfinite(o->mp_abs_mag)) {
        double ra = o->mp_abs_floor / o->mp_abs_mag;
        if (ra > rt) rt = ra > 0.1 ? 0.1 : ra;
    }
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
    o->rs.rule = NI_RULE_GK; o->rs.points = -1;
    o->rs.strategy = NI_STRAT_GLOBAL; o->rs.handler = NI_SH_AUTO;
    o->rs.sing_depth = -1; o->rs.max_err_incr = -1; o->rs.partitioning = -1;
    o->spec_nodes = NULL; o->spec_nnodes = 0;
    o->pre_body = NULL; o->exact_body = NULL;
    o->cx = cx;
    o->compiled_off = false;
    o->monitor = NULL;
    o->pp_off = 0;
    o->ucr = false; o->ucr_frc = true; o->ucr_method = NULL;
    o->mp_abs_mag = 0.0;
    o->mp_abs_floor = 0.0;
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
