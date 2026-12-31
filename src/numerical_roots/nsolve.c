/*
 * nsolve.c — NSolve[expr, vars, dom, prec, opts]
 *
 * Numerical equation solver.  NSolve returns approximate solutions of an
 * equation or system of equations as a list of replacement-rule lists:
 *
 *     {}                          no solutions
 *     {{x -> r1}, {x -> r2}, ...} one rule list per solution
 *     {{}}                        universal solution (every point satisfies)
 *
 * Strategy (two specialists, matching the Wolfram Language's "Symbolic" idea):
 *
 *   1. Univariate polynomial equations  ->  NRoots.
 *      When the input reduces to a single polynomial equation lhs == rhs in a
 *      single variable, NSolve calls NRoots (the state-of-the-art Aberth /
 *      companion-matrix / Jenkins–Traub engine) and repackages its disjunction
 *      var==r1 || var==r2 || ...  as the rule-list form.  This covers integer,
 *      real, and complex coefficients, multiple roots (repeated by
 *      multiplicity), machine and arbitrary working precision, and the Reals
 *      domain (by discarding the complex roots).
 *
 *   2. Everything else  ->  Solve, then numericalise.
 *      Linear systems, radical and inverse-function equations, etc. are solved
 *      symbolically by Solve and the exact result is rounded to the requested
 *      working precision.  This is the "Symbolic" method.  Inputs Solve cannot
 *      handle (e.g. genuine nonlinear polynomial systems) leave NSolve
 *      unevaluated.
 *
 * Options:  MaxRoots, Method, WorkingPrecision, VerifySolutions, RandomSeeding,
 *           PrecisionGoal, MaxIterations.  (Method and the verification/seeding
 *           options are accepted for compatibility; the polynomial engine is
 *           always the NRoots default.)
 *
 * Positional grammar:  NSolve[expr [, vars [, dom [, prec]]], opts...].
 *   dom  in {Reals, Complexes, Integers}; default Complexes.
 *   prec a number giving the working precision in decimal digits.
 *
 * Memory contract (builtin): takes ownership of `res`; returns a fresh Expr* on
 * success (the evaluator frees `res`) or NULL to leave NSolve unevaluated.
 */

#include "../solve/solve_canon.h"   /* solve_canon_keep_poles */
#include "print.h"
#include "nroots.h"          /* builtin_nroots */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "expr.h"
#include "linkedlist.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "numeric.h"         /* numeric_digits_to_bits, NumericSpec */
#include "nc_accuracy.h"     /* shared AccuracyGoal/PrecisionGoal handling */
#include "common.h"          /* common_numericalize_result, rationalize_input */
#include "internal.h"        /* internal_expand */
#include "arithmetic.h"      /* is_number, is_rational */
#include "poly/poly.h"       /* is_polynomial */
#include "nsolve_system.h"   /* nsolve_polynomial_system */
#include "nsolve_constraints.h" /* inequations / inequalities / domains */
#include "findroot.h"        /* builtin_findroot */
#include "nsolve_bnp.h"      /* interval branch-and-prune over the reals */
#include "nsolve_trans.h"    /* certified non-real roots of transcendental systems */
#include "solve.h"           /* solve_ifun_incomplete_count */
#include "message.h"   /* mth_message: Quiet/Check funnel */

#include <math.h>
#include <gmp.h>
#include "checked_alloc.h"   /* mth_alloc_ok, mth_count_mul */
#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* NSolve of a univariate polynomial returns one {x -> v} rule per root, so the
 * degree it can solve is bounded by memory, not by a fixed number: a degree
 * whose result list cannot be allocated (mth_alloc_ok: physical memory and
 * MemoryConstrained) is declined with NSolve::deg.  Each rule is at least
 * these many expression nodes (List, Rule, the variable, the value). */
#define NSOLVE_NODES_PER_ROOT 4

/* ------------------------------------------------------------------ *
 *  Small Expr helpers
 * ------------------------------------------------------------------ */

static bool is_head(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

/* A value counts as real unless it is wrapped in a Complex[_, _] head. */
static bool value_is_real(const Expr* v) {
    return !is_head(v, SYM_Complex);
}

/* True iff `e` is a domain specifier symbol (Reals / Complexes / Integers). */
static bool is_domain_symbol(const Expr* e) {
    return e && e->type == EXPR_SYMBOL
        && (e->data.symbol.name == SYM_Reals
            || e->data.symbol.name == SYM_Complexes
            || e->data.symbol.name == SYM_Integers);
}

/* Read an exact numeric Expr (Integer / Real / BigInt / Rational / MPFR) as a
 * double.  Returns false for non-numeric arguments. */
static bool expr_to_double(const Expr* e, double* out) {
    int64_t n, d;
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer; return true;
        case EXPR_REAL:    *out = e->data.real;            return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        case EXPR_FUNCTION:
            if (is_rational((Expr*)e, &n, &d) && d != 0) {
                *out = (double)n / (double)d; return true;
            }
            return false;
        default: return false;
    }
}

/* True iff `e` is a valid variable specification: a non-numeric symbol, or a
 * non-empty List of such symbols.  Domain symbols are excluded so a trailing
 * Reals/Complexes is never mistaken for the variable list. */
static bool is_var_spec(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return !is_domain_symbol(e);
    if (is_head(e, SYM_List)) {
        size_t n = e->data.function.arg_count;
        if (n == 0) return false;
        for (size_t i = 0; i < n; i++)
            if (e->data.function.args[i]->type != EXPR_SYMBOL) return false;
        return true;
    }
    return false;
}

/* ------------------------------------------------------------------ *
 *  Variable collection (for the NSolve[expr] auto-variable form)
 * ------------------------------------------------------------------ */

static bool is_constant_symbol(const char* s) {
    return s == SYM_Pi || s == SYM_E || s == SYM_I || s == SYM_Degree
        || s == SYM_EulerGamma || s == SYM_GoldenRatio || s == SYM_Catalan
        || s == SYM_Glaisher || s == SYM_Khinchin || s == SYM_Indeterminate
        || s == SYM_Infinity || s == SYM_ComplexInfinity
        || s == SYM_True || s == SYM_False;
}

/* Recursively gather the distinct non-constant symbols appearing anywhere in
 * `e` (descending through every function's arguments but not its head), in
 * order of first appearance.  Used only when the caller omits the variable
 * specification. */
static void collect_symbols(const Expr* e, Expr*** out, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (is_constant_symbol(e->data.symbol.name)) return;
        for (size_t i = 0; i < *n; i++)
            if ((*out)[i]->data.symbol.name == e->data.symbol.name) return;
        if (*n == *cap) { *cap *= 2; *out = realloc(*out, sizeof(Expr*) * (*cap)); }
        (*out)[(*n)++] = expr_new_symbol(e->data.symbol.name);
        return;
    }
    if (e->type == EXPR_FUNCTION) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_symbols(e->data.function.args[i], out, n, cap);
    }
}

/* Build a List of the auto-collected variables; NULL if none were found. */
static Expr* auto_variable_list(const Expr* expr) {
    size_t n = 0, cap = 8;
    Expr** vars = malloc(sizeof(Expr*) * cap);
    collect_symbols(expr, &vars, &n, &cap);
    if (n == 0) { free(vars); return NULL; }
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), vars, n);
    free(vars);
    return list;
}

/* ------------------------------------------------------------------ *
 *  Options
 * ------------------------------------------------------------------ */

/* System-solver method selection. */
typedef enum {
    NSM_AUTOMATIC = 0,   /* homotopy or eigenvalue engine, by structure    */
    NSM_HOMOTOPY,        /* total-degree homotopy where it applies         */
    NSM_SYMBOLIC,        /* skip the numeric system engine; use Solve      */
    NSM_ENDOMORPHISM     /* the eigenvalue (endomorphism) engine only      */
} NSolveMethod;

typedef struct {
    long         max_roots;    /* -1 = all (Automatic / Infinity)              */
    double       prec_digits;  /* -1 = machine (Automatic / MachinePrecision)  */
    NSolveMethod method;       /* polynomial-system method                     */
    int          verify;       /* -1 auto (=on), 0 off, 1 on                   */
    unsigned long seed;        /* RandomSeeding for the generic form           */
    double       acc_goal;     /* AccuracyGoal digits (nc_accuracy.h sentinels);
                                  default MachinePrecision                      */
    bool         acc_goal_set; /* true once the user supplies AccuracyGoal      */
} NSolveOpts;

static bool nsolve_is_known_option(const char* s) {
    return s == SYM_MaxRoots || s == SYM_Method || s == SYM_WorkingPrecision
        || s == SYM_VerifySolutions || s == SYM_RandomSeeding
        || s == SYM_PrecisionGoal || s == SYM_AccuracyGoal || s == SYM_MaxIterations;
}

static bool nsolve_is_option_arg(const Expr* e) {
    if (!is_head(e, SYM_Rule) && !is_head(e, SYM_RuleDelayed)) return false;
    if (e->data.function.arg_count != 2) return false;
    const Expr* lhs = e->data.function.args[0];
    return lhs->type == EXPR_SYMBOL && nsolve_is_known_option(lhs->data.symbol.name);
}

/* Apply one option rule.  Unknown values are tolerated (left at default). */
static void nsolve_apply_option(const Expr* rule, NSolveOpts* o) {
    const Expr* lhs = rule->data.function.args[0];
    const Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;

    if (name == SYM_MaxRoots) {
        if (rhs->type == EXPR_SYMBOL
            && (rhs->data.symbol.name == SYM_Automatic || rhs->data.symbol.name == SYM_Infinity)) {
            o->max_roots = -1;
        } else if (rhs->type == EXPR_INTEGER && rhs->data.integer >= 0) {
            o->max_roots = (long)rhs->data.integer;
        }
        return;
    }
    if (name == SYM_WorkingPrecision || name == SYM_PrecisionGoal) {
        double v;
        if (rhs->type == EXPR_SYMBOL
            && (rhs->data.symbol.name == SYM_Automatic
                || rhs->data.symbol.name == SYM_MachinePrecision)) {
            o->prec_digits = -1.0;
        } else if (expr_to_double(rhs, &v) && v > 0.0) {
            o->prec_digits = v;
        }
        return;
    }
    if (name == SYM_Method) {
        if (rhs->type == EXPR_STRING) {
            const char* s = rhs->data.string;
            if (strcmp(s, "Symbolic") == 0)            o->method = NSM_SYMBOLIC;
            else if (strcmp(s, "Homotopy") == 0)       o->method = NSM_HOMOTOPY;
            else if (strcmp(s, "EndomorphismMatrix") == 0) o->method = NSM_ENDOMORPHISM;
            else /* Monodromy / ... */                 o->method = NSM_AUTOMATIC;
        }
        return;
    }
    if (name == SYM_VerifySolutions) {
        if (rhs->type == EXPR_SYMBOL) {
            if (rhs->data.symbol.name == SYM_True)       o->verify = 1;
            else if (rhs->data.symbol.name == SYM_False) o->verify = 0;
            else                                     o->verify = -1; /* Automatic */
        }
        return;
    }
    if (name == SYM_RandomSeeding) {
        if (rhs->type == EXPR_INTEGER && rhs->data.integer >= 0)
            o->seed = (unsigned long)rhs->data.integer;
        return;
    }
    if (name == SYM_AccuracyGoal) {
        double g;
        if (nc_parse_goal(rhs, &g)) { o->acc_goal = g; o->acc_goal_set = true; }
        return;
    }
    /* MaxIterations: accepted, no effect on the polynomial engine. */
}

/* Build the option value Expr for a shared goal (nc_accuracy sentinels): the
 * Automatic / Infinity symbol for the two sentinels, else the digit count. */
static Expr* nsolve_goal_to_expr(double g) {
    if (isinf(g)) return expr_new_symbol(SYM_Infinity);
    if (g < 0.0)  return expr_new_symbol(SYM_Automatic);
    return expr_new_real(g);
}

/* ------------------------------------------------------------------ *
 *  NRoots output  ->  rule-list form
 * ------------------------------------------------------------------ */

/* Wrap a root value as the inner solution list  {var -> val}. */
static Expr* make_rule_list(Expr* var, Expr* val_owned) {
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                     (Expr*[]){ expr_copy(var), val_owned }, 2);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ rule }, 1);
}

/* Convert NRoots' disjunction (var==r1 || ... , or a bare var==r) into the
 * NSolve list-of-rule-lists, applying the Reals filter and MaxRoots cap.
 * `nr` is borrowed.  Returns a freshly owned List. */
static Expr* rules_from_nroots(Expr* nr, Expr* var,
                               bool reals_only, long max_roots) {
    /* Gather the individual  var == val  equations. */
    Expr** eqs;
    size_t neq;
    Expr* single[1];
    if (is_head(nr, SYM_Or)) {
        eqs = nr->data.function.args;
        neq = nr->data.function.arg_count;
    } else {
        single[0] = nr;
        eqs = single;
        neq = 1;
    }

    Expr** sols = malloc(sizeof(Expr*) * (neq ? neq : 1));
    size_t ns = 0;
    for (size_t i = 0; i < neq; i++) {
        Expr* eq = eqs[i];
        if (!is_head(eq, SYM_Equal) || eq->data.function.arg_count != 2) continue;
        Expr* val = eq->data.function.args[1];
        if (reals_only && !value_is_real(val)) continue;
        if (max_roots >= 0 && (long)ns >= max_roots) break;
        sols[ns++] = make_rule_list(var, expr_copy(val));
    }

    Expr* out = expr_new_function(expr_new_symbol(SYM_List), sols, ns);
    free(sols);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Univariate polynomial path
 * ------------------------------------------------------------------ */

/* Residual lhs - rhs of an equation (or the expression itself for a bare
 * polynomial), expanded.  Returns a freshly owned Expr*. */
static Expr* equation_residual(Expr* eqn) {
    Expr* sub;
    if (is_head(eqn, SYM_Equal) && eqn->data.function.arg_count == 2) {
        Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer(-1),
                                   expr_copy(eqn->data.function.args[1]) }, 2);
        sub = expr_new_function(expr_new_symbol(SYM_Plus),
                  (Expr*[]){ expr_copy(eqn->data.function.args[0]), neg }, 2);
    } else {
        sub = expr_copy(eqn);
    }
    return eval_and_free(sub);
}

/* Build the equation to hand to NRoots: the input equation unchanged, or
 * Equal[expr, 0] for a bare polynomial expression.  Freshly owned. */
static Expr* as_equation(Expr* expr) {
    if (is_head(expr, SYM_Equal) && expr->data.function.arg_count == 2)
        return expr_copy(expr);
    return expr_new_function(expr_new_symbol(SYM_Equal),
               (Expr*[]){ expr_copy(expr), expr_new_integer(0) }, 2);
}

/* True if `e` mentions the variable symbol `var` anywhere. */
static bool expr_mentions(const Expr* e, const Expr* var) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return var->type == EXPR_SYMBOL && e->data.symbol.name == var->data.symbol.name;
    if (e->type == EXPR_FUNCTION) {
        if (expr_mentions(e->data.function.head, var)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (expr_mentions(e->data.function.args[i], var)) return true;
    }
    return false;
}

/* Largest literal integer exponent on a power whose base mentions `var`, by a
 * cheap structural walk (no dense-polynomial materialisation); INT64_MAX for a
 * bignum exponent. */
static int64_t max_literal_degree(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    int64_t m = 0;
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
        expr_mentions(e->data.function.args[0], var)) {
        const Expr* ex = e->data.function.args[1];
        if (ex->type == EXPR_BIGINT) return INT64_MAX;
        if (ex->type == EXPR_INTEGER && ex->data.integer > m) m = ex->data.integer;
    }
    int64_t h = max_literal_degree(e->data.function.head, var);
    if (h > m) m = h;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int64_t a = max_literal_degree(e->data.function.args[i], var);
        if (a > m) m = a;
    }
    return m;
}

/* Can the solution list of a polynomial in `var` be held at all?  It has one
 * rule per root, so a degree whose rules cannot be allocated is declined up
 * front (with NSolve::deg) instead of failing deep inside the engines. */
static bool degree_fits_memory(const Expr* e, const Expr* var) {
    int64_t d = max_literal_degree(e, var);
    if (d <= 0) return true;
    if (d == INT64_MAX) return false;
    int64_t nodes;
    if (!mth_count_mul(d, NSOLVE_NODES_PER_ROOT, &nodes)) return false;
    return mth_alloc_ok(nodes, sizeof(Expr), NULL);
}

/* Try the polynomial path.  Returns the solution list on success, or NULL to
 * fall through to the Solve specialist.  `expr` and `var` are borrowed. */
static Expr* nsolve_polynomial(Expr* expr, Expr* var,
                               bool reals_only, const NSolveOpts* o) {
    /* Confirm the residual is a polynomial in `var`. */
    Expr* residual = equation_residual(expr);
    bool is_poly = is_polynomial(residual, &var, 1);
    /* NSolve#3: a symbolic coefficient (x^2 == a) is not NRoots' to report --
     * the user never called NRoots -- so it goes to the Solve specialist
     * without the internal NRoots::nnum. */
    if (is_poly) {
        Expr* vs = eval_and_free(expr_new_function(expr_new_symbol(SYM_Variables),
                       (Expr*[]){ expr_copy(residual) }, 1));
        bool only_var = vs && vs->type == EXPR_FUNCTION &&
            vs->data.function.arg_count <= 1 &&
            (vs->data.function.arg_count == 0 || expr_eq(vs->data.function.args[0], var));
        if (vs) expr_free(vs);
        if (!only_var) is_poly = false;
    }
    expr_free(residual);
    if (!is_poly) return NULL;

    /* Assemble  NRoots[eqn, var, PrecisionGoal -> digits, AccuracyGoal -> a]  and
     * call the engine directly (NRoots never frees its argument).  The goals are
     * forwarded so the NRoots root-polishing accuracy contract governs NSolve's
     * polynomial roots; NRoots emits any accuracy-shortfall warning. */
    Expr* eqn = as_equation(expr);
    Expr* nargs[4];
    size_t na = 0;
    nargs[na++] = eqn;
    nargs[na++] = expr_copy(var);
    if (o->prec_digits > 0.0) {
        nargs[na++] = expr_new_function(expr_new_symbol(SYM_Rule),
                          (Expr*[]){ expr_new_symbol(SYM_PrecisionGoal),
                                     expr_new_real(o->prec_digits) }, 2);
    }
    if (o->acc_goal_set) {
        nargs[na++] = expr_new_function(expr_new_symbol(SYM_Rule),
                          (Expr*[]){ expr_new_symbol(SYM_AccuracyGoal),
                                     nsolve_goal_to_expr(o->acc_goal) }, 2);
    }
    Expr* nrexpr = expr_new_function(expr_new_symbol(SYM_NRoots), nargs, na);

    Expr* nr = builtin_nroots(nrexpr);
    expr_free(nrexpr);
    if (!nr) return NULL;

    /* Constant equations collapse to True/False inside NRoots. */
    if (nr->type == EXPR_SYMBOL && nr->data.symbol.name == SYM_True) {
        expr_free(nr);
        Expr* empty = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ empty }, 1);
    }
    if (nr->type == EXPR_SYMBOL && nr->data.symbol.name == SYM_False) {
        expr_free(nr);
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    }

    Expr* out = rules_from_nroots(nr, var, reals_only, o->max_roots);
    expr_free(nr);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Solve fallback (linear systems, radical / inverse equations, ...)
 * ------------------------------------------------------------------ */

/* Truncate a result List to at most `max_roots` solutions (no-op if -1 or the
 * result is not a plain List of solutions). `lst` is consumed; returns owned. */
static Expr* cap_solutions(Expr* lst, long max_roots) {
    if (max_roots < 0 || !is_head(lst, SYM_List)) return lst;
    size_t n = lst->data.function.arg_count;
    if ((long)n <= max_roots) return lst;
    Expr** keep = malloc(sizeof(Expr*) * (size_t)(max_roots ? max_roots : 1));
    for (long i = 0; i < max_roots; i++)
        keep[i] = expr_copy(lst->data.function.args[i]);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), keep, (size_t)max_roots);
    free(keep);
    expr_free(lst);
    return out;
}

/* If `e` numericalizes to a concrete number, set *mag = |e| and return true. */
static bool nsolve_number_abs(Expr* e, double* mag) {
    Expr* nexpr = expr_new_function(expr_new_symbol(SYM_N),
                      (Expr*[]){ expr_copy(e) }, 1);
    Expr* n = eval_and_free(nexpr);
    double re, im;
    bool ok = false;
    if (expr_to_double(n, &re)) { *mag = fabs(re); ok = true; }
    else if (is_head(n, SYM_Complex) && n->data.function.arg_count == 2 &&
             expr_to_double(n->data.function.args[0], &re) &&
             expr_to_double(n->data.function.args[1], &im)) {
        *mag = hypot(re, im); ok = true;
    }
    expr_free(n);
    return ok;
}

/* The term magnitude of a residual: the same expression with every operand of
 * Plus and Times in absolute value (Abs of each other subterm).  At a solution
 * it is the scale of the residual's own terms, the size its roundoff is
 * relative to: E^x - 10^100 at x = Log[10^100] has a machine residual of ~1e84
 * against terms of ~1e100.  Owned; `e` borrowed. */
static Expr* residual_term_magnitude(const Expr* e) {
    if (is_head(e, SYM_Plus) || is_head(e, SYM_Times)) {
        size_t n = e->data.function.arg_count;
        Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = residual_term_magnitude(e->data.function.args[i]);
        Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
        free(a);
        return r;
    }
    return expr_new_function(expr_new_symbol(SYM_Abs), (Expr*[]){ expr_copy((Expr*)e) }, 1);
}

/* True if a single solution `sol` ({var -> val, ...}) is provably extraneous for
 * the equation / system `expr`: substituting it into some equation's residual
 * numericalizes to a value clearly away from zero, or (under `reals_only`) a
 * bound value is a manifestly non-real number.  Solutions that do not
 * numericalize (symbolic, or ConditionalExpression families with free
 * parameters) are kept (return false) — only provably wrong roots are dropped.
 * This filters the extraneous roots that radical substitution (t = x^(1/q),
 * x = t^q) introduces, which Solve cannot always discharge symbolically. */
static bool solution_is_extraneous(Expr* expr, Expr* sol, bool reals_only) {
    if (!is_head(sol, SYM_List)) return false;     /* not a rule list -> keep */

    /* Reals filter: drop if any bound value is a manifestly non-real number. */
    if (reals_only) {
        for (size_t i = 0; i < sol->data.function.arg_count; i++) {
            Expr* rule = sol->data.function.args[i];
            if (is_head(rule, SYM_Rule) && rule->data.function.arg_count == 2) {
                Expr* val = rule->data.function.args[1];
                if (is_head(val, SYM_Complex) && val->data.function.arg_count == 2) {
                    double im;
                    if (expr_to_double(val->data.function.args[1], &im) &&
                        fabs(im) > 1e-9)
                        return true;
                }
            }
        }
    }

    /* Residual check: substitute the solution into each equation's residual. */
    Expr** eqs; size_t neq; Expr* single[1];
    if (is_head(expr, SYM_And) || is_head(expr, SYM_List)) {
        eqs = expr->data.function.args;
        neq = expr->data.function.arg_count;
    } else {
        single[0] = expr; eqs = single; neq = 1;
    }
    for (size_t i = 0; i < neq; i++) {
        Expr* resid  = equation_residual(eqs[i]);  /* lhs - rhs (owned) */
        Expr* tmag   = resid ? residual_term_magnitude(resid) : NULL;
        Expr* subbed = expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                           (Expr*[]){ resid, expr_copy(sol) }, 2);
        Expr* ev = eval_and_free(subbed);
        double mag;
        bool isnum = nsolve_number_abs(ev, &mag);
        expr_free(ev);
        /* the tolerance is relative to the scale of the residual's terms once
         * that passes 1 (absolute 1e-6 below it, as before) */
        double scale = 1.0;
        if (isnum && mag > 1e-6 && tmag) {
            Expr* ms = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                           (Expr*[]){ expr_copy(tmag), expr_copy(sol) }, 2));
            double sv;
            if (ms && nsolve_number_abs(ms, &sv) && sv > 1.0) scale = sv;
            if (ms) expr_free(ms);
        }
        if (tmag) expr_free(tmag);
        if (isnum && mag > 1e-6 * scale) return true;      /* provably wrong */
    }
    return false;
}

/* Drop provably-extraneous / non-real solutions from a numericalized result
 * List.  `lst` is consumed; returns a freshly owned List. */
static Expr* filter_solutions(Expr* lst, Expr* expr, bool reals_only) {
    if (!is_head(lst, SYM_List)) return lst;
    size_t n = lst->data.function.arg_count;
    Expr** keep = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nk = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* sol = lst->data.function.args[i];
        if (!solution_is_extraneous(expr, sol, reals_only))
            keep[nk++] = expr_copy(sol);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), keep, nk);
    free(keep);
    expr_free(lst);
    return out;
}

/* Solve `expr` for `varlist` over `dom` symbolically, then round the bindings
 * to the requested working precision.  Returns NULL (leaving NSolve
 * unevaluated) when Solve cannot reduce the input. `expr`, `varlist`, `dom`
 * are borrowed. */
/* The integer parameters C[k] of a periodic solution family are not numbers
 * to approximate: N[C[1]] is C[1.] (audit NSolve#2).  Each C[k] (k an
 * integer) is swapped for a fresh symbol around the numericalisation and put
 * back after.  `pairs` collects Rule[fresh, C[k]] for the way back. */
static Expr* nsolve_hide_params(const Expr* e, Expr*** pairs, size_t* n, size_t* cap) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_C &&
        e->data.function.arg_count == 1 &&
        e->data.function.args[0]->type == EXPR_INTEGER) {
        for (size_t i = 0; i < *n; i++)
            if (expr_eq((*pairs)[i]->data.function.args[1], (Expr*)e))
                return expr_copy((*pairs)[i]->data.function.args[0]);
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 4;
            *pairs = realloc(*pairs, *cap * sizeof(Expr*));
        }
        char nm[48];
        snprintf(nm, sizeof nm, "NSolve`Private`param$%zu", *n + 1);
        Expr* fresh = expr_new_symbol(nm);
        (*pairs)[(*n)++] = expr_new_function(expr_new_symbol(SYM_Rule),
                               (Expr*[]){ fresh, expr_copy((Expr*)e) }, 2);
        return expr_copy(fresh);
    }
    size_t m = e->data.function.arg_count;
    Expr** a = malloc((m ? m : 1) * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) a[i] = nsolve_hide_params(e->data.function.args[i], pairs, n, cap);
    Expr* out = expr_new_function(nsolve_hide_params(e->data.function.head, pairs, n, cap), a, m);
    free(a);
    return out;
}

/* True iff e holds a free symbol in argument position other than a named
 * numeric constant (Pi, E, ...): a symbolic parameter of the system. */
static bool nsolve_has_param(const Expr* e) {
    if (e->type == EXPR_SYMBOL) {
        double v;
        return !numeric_constant_machine_value(e->data.symbol.name, &v);
    }
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nsolve_has_param(e->data.function.args[i])) return true;
    return false;
}

/* True iff a numericalised Solve result is not a set of numbers: it still
 * holds an algebraic number N could not evaluate (a Root or AlgebraicNumber
 * free of parameters), a leftover solver call, or an overflow / indeterminate
 * value.  Symbolic parameters -- a Root in a parameter a, as the reference
 * returns for x^5 + a x + 1 == 0, or another solve variable (y -> -Sin[x]) --
 * and the C[k] of a periodic family are fine. */
static bool nsolve_result_unusable(const Expr* e) {
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        return s == SYM_Indeterminate || s == SYM_ComplexInfinity;
    }
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* s = h->data.symbol.name;
        if ((s == SYM_Root || s == SYM_AlgebraicNumber) && !nsolve_has_param(e))
            return true;
        if (s == SYM_NRoots || s == SYM_Solve || s == SYM_NSolve
            || s == SYM_Overflow || s == SYM_Underflow)
            return true;
        /* the left side of a rule is the variable itself */
        if (s == SYM_Rule && e->data.function.arg_count == 2)
            return nsolve_result_unusable(e->data.function.args[1]);
    } else if (nsolve_result_unusable(h)) {
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nsolve_result_unusable(e->data.function.args[i])) return true;
    return false;
}

static Expr* nsolve_via_solve(Expr* expr, Expr* varlist,
                              Expr* dom, bool want_machine, long bits,
                              long max_roots) {
    Expr* solve_call;
    if (dom) {
        solve_call = expr_new_function(expr_new_symbol(SYM_Solve),
                         (Expr*[]){ expr_copy(expr), expr_copy(varlist),
                                    expr_copy(dom) }, 3);
    } else {
        solve_call = expr_new_function(expr_new_symbol(SYM_Solve),
                         (Expr*[]){ expr_copy(expr), expr_copy(varlist) }, 2);
    }
    Expr* sol = eval_and_free(solve_call);

    /* Solve returned unevaluated -> NSolve cannot handle this input. */
    if (is_head(sol, SYM_Solve)) { expr_free(sol); return NULL; }
    /* Anything but a list of solutions (an unfinished computation, $Aborted
     * under a time limit) is not an answer either. */
    if (!is_head(sol, SYM_List)) { expr_free(sol); return NULL; }

    Expr** pairs = NULL; size_t npairs = 0, pcap = 0;
    Expr* hidden = nsolve_hide_params(sol, &pairs, &npairs, &pcap);
    expr_free(sol);
    Expr* numeric = common_numericalize_result(hidden, want_machine ? 53 : bits);
    expr_free(hidden);
    if (npairs > 0) {
        Expr* back = expr_new_function(expr_new_symbol(SYM_List), pairs, npairs);
        numeric = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                                                  (Expr*[]){ numeric, back }, 2));
    }
    free(pairs);

    /* Drop roots that radical/inverse substitution introduced but that do not
     * satisfy the original equation, and (under Reals) manifestly complex roots.
     * Solve can leave such extraneous roots when it cannot discharge the
     * substitution branch symbolically. */
    /* A Root that N could not evaluate or an overflowed coefficient means
     * Solve's result did not become numeric, and passing it on (or the empty list a filter
     * then makes of it) would be a wrong answer.  The call stays
     * unevaluated, with a message. */
    if (!is_head(numeric, SYM_List) || nsolve_result_unusable(numeric)) {
        expr_free(numeric);
        mth_message("NSolve", "nsmet",
                    "This system cannot be solved with the methods available to NSolve.");
        return NULL;
    }

    bool reals_only = dom && dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Reals;
    numeric = filter_solutions(numeric, expr, reals_only);

    return cap_solutions(numeric, max_roots);
}

/* ------------------------------------------------------------------ *
 *  Multivariate polynomial-system path
 * ------------------------------------------------------------------ */

/* True iff `e` is a relational head other than Equal.  NSolve hands this
 * collector equations only -- constraints are split off and decided by
 * nsolve_constraints.c -- so meeting one here means the system was not split,
 * and the engine must decline rather than solve without it (issue #226: the
 * relation used to be skipped, and its solutions returned unfiltered). */
static bool is_relation(const Expr* e) {
    return is_head(e, SYM_Unequal) || is_head(e, SYM_Greater)
        || is_head(e, SYM_GreaterEqual) || is_head(e, SYM_Less)
        || is_head(e, SYM_LessEqual) || is_head(e, SYM_Inequality)
        || is_head(e, SYM_Element) || is_head(e, SYM_NotElement)
        || is_head(e, SYM_Or) || is_head(e, SYM_Not);
}

/* Recursively collect residual polynomials (lhs - rhs, or a bare expression)
 * from an And / List / Equal system.  A relation sets *bad. */
static void collect_residuals_rec(Expr* e, Expr*** out, size_t* n, size_t* cap,
                                  bool* bad) {
    if (is_head(e, SYM_And) || is_head(e, SYM_List)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_residuals_rec(e->data.function.args[i], out, n, cap, bad);
        return;
    }
    if (is_relation(e)) { *bad = true; return; }

    Expr* resid;
    if (is_head(e, SYM_Equal) && e->data.function.arg_count == 2) {
        Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer(-1),
                                   expr_copy(e->data.function.args[1]) }, 2);
        resid = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(e->data.function.args[0]), neg }, 2);
    } else {
        resid = expr_copy(e);  /* bare expression == 0 */
    }
    if (*n == *cap) { *cap = *cap ? *cap * 2 : 4; *out = realloc(*out, sizeof(Expr*) * (*cap)); }
    (*out)[(*n)++] = resid;
}

/* Try the numeric polynomial-system engine.  Builds residuals, rationalises
 * inexact coefficients, checks each is polynomial in `vars`, then calls
 * nsolve_polynomial_system.  Returns the solution list on success, NULL to
 * fall through to the Solve specialist.  `expr` and `varlist` are borrowed. */
static Expr* nsolve_system_path(Expr* expr, Expr* varlist, bool reals_only,
                                bool want_machine, long bits,
                                const NSolveOpts* o) {
    Expr** vars = varlist->data.function.args;
    int nvar = (int)varlist->data.function.arg_count;

    Expr** resid = NULL; size_t nres = 0, cap = 0;
    bool bad = false;
    collect_residuals_rec(expr, &resid, &nres, &cap, &bad);
    if (bad || nres == 0) {
        for (size_t i = 0; i < nres; i++) expr_free(resid[i]);
        free(resid);
        return NULL;
    }

    /* Rationalise inexact coefficients and confirm each residual is a
     * polynomial in the variables. */
    long rbits = want_machine ? 53 : bits;
    bool all_poly = true;
    Expr** polys = (Expr**)malloc(sizeof(Expr*) * nres);
    for (size_t i = 0; i < nres; i++) {
        polys[i] = common_rationalize_input(resid[i], rbits);
        /* Distribute products / powers of sums so gb_from_expr (single-term
         * parser) can ingest e.g. (x-1)^2 + y^2 - 1. Covers both downstream
         * engines (nsolve_polynomial_system and nsolve_system_eliminate).
         * internal_expand consumes its arg; eval_and_free fixes to a point. */
        polys[i] = eval_and_free(internal_expand((Expr*[]){ polys[i] }, 1));
        if (!is_polynomial(polys[i], vars, (size_t)nvar)) { all_poly = false; }
    }
    for (size_t i = 0; i < nres; i++) expr_free(resid[i]);
    free(resid);

    Expr* out = NULL;
    if (all_poly) {
        int verify = (o->verify != 0);      /* Automatic (-1) and True (1) both verify */
        if (o->method != NSM_SYMBOLIC) {
            NSysMethod m = o->method == NSM_HOMOTOPY ? NSYS_HOMOTOPY
                         : o->method == NSM_ENDOMORPHISM ? NSYS_ENDOMORPHISM
                         : NSYS_AUTOMATIC;
            int dim = 0;
            out = nsolve_polynomial_system(polys, (int)nres, vars, nvar, m,
                                           reals_only, want_machine, bits,
                                           o->max_roots, verify, o->seed, &dim);
            if (!out && dim > 0) {
                /* Positive-dimensional: witness points.  Intersect with
                 * random hyperplanes  a . x == 1  (NSolve::infsolns for each)
                 * until the system is zero-dimensional, then solve that. */
                uint64_t st = (uint64_t)o->seed * UINT64_C(2862933555777941757)
                            + UINT64_C(3037000493);
                while (!out && dim > 0) {
                    Expr** terms = malloc(sizeof(Expr*) * (size_t)nvar);
                    for (int k = 0; k < nvar; k++) {
                        st = st * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
                        int64_t num = (int64_t)((st >> 33) % 300001u) - 150000;
                        if (num == 0) num = 1;
                        st = st * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
                        int64_t den = (int64_t)((st >> 33) % 180001u) + 20000;
                        terms[k] = expr_new_function(expr_new_symbol(SYM_Times),
                                       (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Rational),
                                                      (Expr*[]){ expr_new_integer(num),
                                                                 expr_new_integer(den) }, 2),
                                                  expr_copy(vars[k]) }, 2);
                    }
                    Expr* form = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                                                 terms, (size_t)nvar));
                    free(terms);
                    char* shown = expr_to_string(form);
                    mth_message("NSolve", "infsolns",
                                "Infinite solution set has dimension at least %d. "
                                "Returning intersection of solutions with %s == 1.",
                                dim, shown ? shown : "?");
                    free(shown);
                    polys = realloc(polys, sizeof(Expr*) * (nres + 1));
                    polys[nres++] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                        (Expr*[]){ form, expr_new_integer(-1) }, 2));
                    dim = 0;
                    out = nsolve_polynomial_system(polys, (int)nres, vars, nvar, m,
                                                   reals_only, want_machine, bits,
                                                   o->max_roots, verify, o->seed, &dim);
                }
                if (!out) {
                    for (size_t i = 0; i < nres; i++) expr_free(polys[i]);
                    free(polys);
                    return NULL;
                }
            }
        }
        /* Method -> "Symbolic", or eigenvalue engine bailed: elimination. */
        if (!out) {
            out = nsolve_system_eliminate(polys, (int)nres, vars, nvar,
                                          reals_only, want_machine, bits,
                                          o->max_roots, verify);
        }
    }
    for (size_t i = 0; i < nres; i++) expr_free(polys[i]);
    free(polys);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Real solutions by interval branch-and-prune (issue #277)
 * ------------------------------------------------------------------ */

/* Every real solution of an elementary-function system (nsolve_bnp.h): a
 * square or over-determined system in `varlist` whose residuals compile to the
 * interval tape, subject to the inequality constraints g_k > 0 (strict[k]) or
 * g_k >= 0.  The search is certified (Krawczyk) at machine precision; a higher
 * WorkingPrecision polishes each root with FindRoot on the square system that
 * certified it (its rows of an over-determined system, or the deflated system
 * of a singular root), so the answer carries the requested precision.  Returns
 * the solution list on BNP_OK and NULL otherwise, with the outcome in *status
 * (BNP_INFINITE / BNP_UNRESOLVED also set *where for the message).  Borrowed
 * arguments. */
static Expr* nsolve_bnp_path(Expr* expr, Expr* varlist, bool want_machine,
                             long bits, long max_roots, long max_boxes,
                             Expr* const* ineqs, const bool* strict, size_t nineq,
                             BnpStatus* status, Expr** where) {
    Expr** resid = NULL; size_t nres = 0, cap = 0;
    bool bad = false;
    collect_residuals_rec(expr, &resid, &nres, &cap, &bad);
    Expr* out = NULL;
    Expr* polish = NULL;
    *status = BNP_DECLINE;
    if (!bad && nres > 0) {
        for (size_t i = 0; i < nres; i++) resid[i] = eval_and_free(resid[i]);
        BnpOpts bo = { ineqs, strict, nineq, max_roots, NULL, max_boxes };
        *status = nsolve_bnp_reals(resid, nres, varlist->data.function.args,
                                   varlist->data.function.arg_count, &bo, &out,
                                   want_machine ? NULL : &polish, where);
        if (*status != BNP_OK) out = NULL;
    }
    if (out && polish && out->data.function.arg_count > 0) {
        /* FindRoot at the requested precision on each root's square system */
        size_t nv = varlist->data.function.arg_count;
        long digits = (long)numeric_bits_to_digits(bits);
        size_t ns = out->data.function.arg_count;
        Expr** pol = calloc(ns, sizeof(Expr*));
        bool ok = true;
        for (size_t k = 0; k < ns && ok; k++) {
            Expr* P = polish->data.function.args[k];
            Expr* peqs = P->data.function.args[0];
            Expr* pvars = P->data.function.args[1];
            Expr* pstart = P->data.function.args[2];
            size_t q = pvars->data.function.arg_count;
            Expr** eqs = malloc(q * sizeof(Expr*));
            Expr** st = malloc(q * sizeof(Expr*));
            for (size_t i = 0; i < q; i++) {
                eqs[i] = expr_new_function(expr_new_symbol(SYM_Equal),
                             (Expr*[]){ expr_copy(peqs->data.function.args[i]), expr_new_integer(0) }, 2);
                st[i] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                            expr_copy(pvars->data.function.args[i]),
                            expr_copy(pstart->data.function.args[i]) }, 2);
            }
            Expr* call = expr_new_function(expr_new_symbol(SYM_FindRoot), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_List), eqs, q),
                expr_new_function(expr_new_symbol(SYM_List), st, q),
                expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
                    expr_new_symbol(SYM_WorkingPrecision), expr_new_integer(digits) }, 2) }, 3);
            free(eqs); free(st);
            /* a certified simple root: FindRoot's diagnostics are not the user's */
            mth_msg_suppress_push();
            Expr* fr = eval_and_free(call);
            mth_msg_suppress_pop();
            /* pick the original variables out of the rules */
            Expr** rules = malloc(nv * sizeof(Expr*));
            size_t got = 0;
            if (fr && is_head(fr, SYM_List)) {
                for (size_t j = 0; j < nv; j++) {
                    Expr* v = varlist->data.function.args[j];
                    for (size_t r = 0; r < fr->data.function.arg_count; r++) {
                        Expr* rule = fr->data.function.args[r];
                        if (is_head(rule, SYM_Rule) && rule->data.function.arg_count == 2 &&
                            expr_eq(rule->data.function.args[0], v)) {
                            rules[got++] = expr_copy(rule);
                            break;
                        }
                    }
                    if (got != j + 1) break;
                }
            }
            if (got == nv) pol[k] = expr_new_function(expr_new_symbol(SYM_List), rules, nv);
            else { for (size_t j = 0; j < got; j++) expr_free(rules[j]); ok = false; }
            free(rules);
            if (fr) expr_free(fr);
        }
        if (ok) {
            expr_free(out);
            out = expr_new_function(expr_new_symbol(SYM_List), pol, ns);
        } else {
            for (size_t k = 0; k < ns; k++) if (pol[k]) expr_free(pol[k]);
        }
        free(pol);
    }
    if (polish) expr_free(polish);
    for (size_t i = 0; i < nres; i++) expr_free(resid[i]);
    free(resid);
    return out;
}

/* The message for a branch-and-prune search that could not return a finite,
 * certified solution list (and that Solve could not answer either). */
static void nsolve_bnp_message(Expr* expr, BnpStatus st, Expr* where) {
    char* shown = expr_to_string(expr);
    char* at = where ? expr_to_string(where) : NULL;
    if (st == BNP_INFINITE)
        mth_message("NSolve", "infsol",
                    "The real solution set of %s is infinite, or accumulates where machine arithmetic cannot isolate its points: an oscillating function's argument is unbounded near %s. NSolve returns finite solution sets only; bounds on the variables make it finite.",
                    shown ? shown : "?", at ? at : "the boundary of the region");
    else if (st == BNP_UNRESOLVED)
        mth_message("NSolve", "nsing",
                    "The real solutions of %s near %s could not be isolated and certified: the solution set there is not zero-dimensional, or a solution is singular beyond what machine arithmetic resolves.",
                    shown ? shown : "?", at ? at : "a cluster");
    free(shown);
    free(at);
}

/* ------------------------------------------------------------------ *
 *  Transcendental systems over the complexes (issue #318)
 * ------------------------------------------------------------------ */

/* True when some subexpression depending on a variable has a head other than
 * the algebraic ones (Plus, Times, a Power with a variable-free exponent) --
 * Exp, Log, a trig or hyperbolic function, a variable exponent, ...  The
 * solution set of a system without one is algebraic, and Solve's answer for
 * it is complete. */
static bool nsolve_has_transcendental(const Expr* e, Expr* varlist) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (is_head(e, SYM_Equal) || is_head(e, SYM_And) || is_head(e, SYM_List)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (nsolve_has_transcendental(e->data.function.args[i], varlist)) return true;
        return false;
    }
    bool dep = false;
    for (size_t j = 0; j < varlist->data.function.arg_count && !dep; j++)
        dep = expr_mentions(e, varlist->data.function.args[j]);
    if (!dep) return false;
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2) {
        for (size_t j = 0; j < varlist->data.function.arg_count; j++)
            if (expr_mentions(e->data.function.args[1], varlist->data.function.args[j])) return true;
        return nsolve_has_transcendental(e->data.function.args[0], varlist);
    }
    if (is_head(e, SYM_Plus) || is_head(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (nsolve_has_transcendental(e->data.function.args[i], varlist)) return true;
        return false;
    }
    return true;
}

/* NSolve with no domain (or Complexes) of a transcendental system the
 * polynomial engines did not take.  Solve alone answered this before, and on a
 * transcendental system it takes a principal branch of each inverse function
 * (Solve::ifun): of x E^y == 1 && x + y == 2, i.e. (2 - y) E^y == 1, it
 * returned the ProductLog branch 0 root and lost the real root on branch -1;
 * where it has no inverse at all (Sin[x] == y && x^2 + y^2 == 1) NSolve stayed
 * unevaluated.
 *
 *  1. Solve runs first, as a probe (messages held back).  An answer with no
 *     principal branch taken is complete -- a finite set, or the C[k] families
 *     of E^x == -1 and Sin[x] == 0 -- and is returned as before.
 *  2. Otherwise the certified branch-and-prune search finds every real root
 *     (complete over the whole real space), with a box budget: it improves on
 *     an answer that exists (step 4), and a few systems drive it into an
 *     endless descent towards a point at infinity.
 *  3. Then the answer is every real root, followed by non-real roots up to a
 *     total of NSOLVE_TRANS_SAMPLE (the reference's count; MaxRoots when
 *     given): Solve's principal-branch roots and Newton from complex starting
 *     points, each certified by Krawczyk on the realified system
 *     (nsolve_trans.c).  The complex solution set of a transcendental system
 *     is in general infinite, so that part is a selection, as in the
 *     univariate seeder; Solve::ifun is not reported, because inverse
 *     functions no longer decide which solutions are found: the real ones are
 *     all there, proven.  An infinite or unresolved real set leaves NSolve
 *     unevaluated with the search's message -- never a partial list.
 *  4. A system outside the search's tape (special functions, parameters), or
 *     one that exhausts the budget, gets the old answer: Solve's, with
 *     Solve::ifun, or the univariate grid seeder's.
 * Borrowed arguments; the result is owned (NULL: unevaluated). */
#define NSOLVE_TRANS_SAMPLE 16
#define NSOLVE_TRANS_BOXES  (1L << 18)
static Expr* nsolve_seed_transcendental(Expr* expr, Expr* var, bool reals_only,
                                        bool want_machine, long bits,
                                        long max_roots, const NsCons* cons);
static Expr* nsolve_complex_transcendental(Expr* expr, Expr* varlist, Expr* dom,
                                           bool want_machine, long bits,
                                           const NSolveOpts* o) {
    size_t n = varlist->data.function.arg_count;

    /* 1. Solve, as a probe: is its answer complete? */
    unsigned long ifun0 = solve_ifun_incomplete_count();
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* sv = nsolve_via_solve(expr, varlist, dom, want_machine, bits, -1);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    bool ifun = solve_ifun_incomplete_count() != ifun0;
    if (sv && !ifun) return cap_solutions(sv, o->max_roots);

    /* 2. every real root */
    BnpStatus bst = BNP_DECLINE;
    Expr* bwhere = NULL;
    Expr* reals = nsolve_bnp_path(expr, varlist, want_machine, bits, -1, NSOLVE_TRANS_BOXES,
                                  NULL, NULL, 0, &bst, &bwhere);
    if (bst == BNP_DECLINE || bst == BNP_BUDGET) {
        /* 4. the old answer */
        if (reals) expr_free(reals);
        if (bwhere) expr_free(bwhere);
        if (sv) {
            mth_message("Solve", "ifun",
                        "Inverse functions are being used by Solve, "
                        "so some solutions may not be found; "
                        "use Reduce for complete solution information.");
            return cap_solutions(sv, o->max_roots);
        }
        if (n == 1)
            return nsolve_seed_transcendental(expr, varlist->data.function.args[0], false,
                                              want_machine, bits, o->max_roots, NULL);
        return NULL;
    }
    if (bst != BNP_OK) {
        if (bst != BNP_TIMEOUT) nsolve_bnp_message(expr, bst, bwhere);
        if (sv) expr_free(sv);
        if (reals) expr_free(reals);
        if (bwhere) expr_free(bwhere);
        return NULL;
    }
    if (bwhere) expr_free(bwhere);

    /* 3. then a certified selection of complex roots */
    long nreal = (long)reals->data.function.arg_count;
    long total = o->max_roots >= 0 ? o->max_roots : NSOLVE_TRANS_SAMPLE;
    long want = total - nreal;
    Expr* out = reals;
    if (want > 0) {
        Expr** resid = NULL; size_t nres = 0, cap = 0;
        bool bad = false;
        collect_residuals_rec(expr, &resid, &nres, &cap, &bad);
        for (size_t i = 0; i < nres; i++) resid[i] = eval_and_free(resid[i]);
        Expr* cx = bad ? NULL
                 : nsolve_trans_complex(resid, nres, varlist->data.function.args, n,
                                        sv, want, o->seed, want_machine, bits);
        for (size_t i = 0; i < nres; i++) expr_free(resid[i]);
        free(resid);
        if (!cx && !bad) {                 /* a time / memory limit */
            if (sv) expr_free(sv);
            expr_free(reals);
            return NULL;
        }
        if (cx) out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Join),
                                                      (Expr*[]){ reals, cx }, 2));
    }
    if (sv) expr_free(sv);
    return cap_solutions(out, o->max_roots);
}

/* ------------------------------------------------------------------ *
 *  Transcendental grid-seeding (univariate, last resort after Solve)
 * ------------------------------------------------------------------ */

/* Read a numeric Expr as a complex double; false for symbolic input. */
static bool to_cdouble(const Expr* e, double* re, double* im) {
    int64_t n, d;
    *im = 0.0;
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: *re = (double)e->data.integer; return true;
        case EXPR_REAL:    *re = e->data.real;            return true;
        case EXPR_BIGINT:  *re = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *re = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        case EXPR_FUNCTION:
            if (is_rational((Expr*)e, &n, &d) && d != 0) { *re = (double)n / (double)d; return true; }
            if (is_head(e, SYM_Complex) && e->data.function.arg_count == 2) {
                double a, b, t;
                if (to_cdouble(e->data.function.args[0], &a, &t)
                    && to_cdouble(e->data.function.args[1], &b, &t)) { *re = a; *im = b; return true; }
            }
            return false;
        default: return false;
    }
}

/* |residual(var -> val)| at machine precision. */
static double residual_mag_at(Expr* residual, Expr* var, Expr* val) {
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                     (Expr*[]){ expr_copy(var), expr_copy(val) }, 2);
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ rule }, 1);
    Expr* ra = expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                   (Expr*[]){ expr_copy(residual), rl }, 2);
    Expr* sub = eval_and_free(ra);
    NumericSpec spec = numeric_machine_spec();
    Expr* num = eval_and_free(numericalize(sub, spec));
    expr_free(sub);
    double re, im;
    double m = to_cdouble(num, &re, &im) ? hypot(re, im) : INFINITY;
    expr_free(num);
    return m;
}

/* Newton-solve `residual == 0` from the seed (re0, im0) via FindRoot; returns
 * the owned value Expr, or NULL if FindRoot fails. */
static Expr* findroot_at(Expr* residual, Expr* var, double re0, double im0,
                         bool want_machine, long bits) {
    Expr* x0 = (im0 == 0.0)
        ? expr_new_real(re0)
        : expr_new_function(expr_new_symbol(SYM_Complex),
              (Expr*[]){ expr_new_real(re0), expr_new_real(im0) }, 2);
    Expr* spec = expr_new_function(expr_new_symbol(SYM_List),
                     (Expr*[]){ expr_copy(var), x0 }, 2);
    Expr* call;
    if (!want_machine) {
        Expr* wp = expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_new_symbol(SYM_WorkingPrecision),
                                  expr_new_real(numeric_bits_to_digits(bits)) }, 2);
        call = expr_new_function(expr_new_symbol(SYM_FindRoot),
                   (Expr*[]){ expr_copy(residual), spec, wp }, 3);
    } else {
        call = expr_new_function(expr_new_symbol(SYM_FindRoot),
                   (Expr*[]){ expr_copy(residual), spec }, 2);
    }
    /* NSolve#4: a grid seed is a speculative probe -- most diverge, and the
     * roots kept are verified by the caller -- so its FindRoot diagnostics
     * (nlnum, lstol, cvmit, General::ovfl, ...) are not the user's. */
    mth_msg_suppress_push();
    Expr* fr = builtin_findroot(call);
    mth_msg_suppress_pop();
    expr_free(call);
    if (!fr) return NULL;
    Expr* val = NULL;
    if (is_head(fr, SYM_List) && fr->data.function.arg_count >= 1) {
        Expr* rule = fr->data.function.args[0];
        if (is_head(rule, SYM_Rule) && rule->data.function.arg_count == 2)
            val = expr_copy(rule->data.function.args[1]);
    }
    expr_free(fr);
    return val;
}

/* Seed FindRoot from a grid and collect distinct verified roots of a single
 * non-polynomial equation over the COMPLEXES.  Inherently incomplete (a finite
 * sample of what is in general an infinite set of complex roots, as the
 * reference's own answer is), and therefore never used over the reals: there
 * the branch-and-prune search is complete or declines (issue #277 review,
 * item 2).  With `cons` non-NULL only roots satisfying the constraints are kept
 * (and count towards the cap); an undecidable root is dropped -- the seeder
 * never saw the constraints, so it cannot vouch for one.  The roots are
 * returned sorted by real part, then imaginary part. */
static const double* seed_re;
static const double* seed_im;
static int seed_cmp(const void* a, const void* b) {
    int i = *(const int*)a, j = *(const int*)b;
    if (seed_re[i] != seed_re[j]) return seed_re[i] < seed_re[j] ? -1 : 1;
    if (seed_im[i] != seed_im[j]) return seed_im[i] < seed_im[j] ? -1 : 1;
    return 0;
}
static Expr* nsolve_seed_transcendental(Expr* expr, Expr* var, bool reals_only,
                                        bool want_machine, long bits,
                                        long max_roots, const NsCons* cons) {
    Expr* residual = equation_residual(expr);
    if (!residual) return NULL;

    double vtol = want_machine ? 1e-6 : pow(10.0, -0.4 * numeric_bits_to_digits(bits));
    if (vtol < 1e-12) vtol = 1e-12;
    long cap = (max_roots >= 0) ? max_roots : 16;

    double* gr = NULL; double* gi = NULL;   /* found-root grid for dedup */
    Expr**  vals = NULL; int nv = 0;

    /* Real seeds across a wide interval; for the complexes, a coarse grid. */
    for (int phase = 0; phase < 2 && nv < cap; phase++) {
        if (phase == 1 && reals_only) break;
        for (double s = -30.0; s <= 30.0 && nv < cap; s += 1.5) {
            int npt = (phase == 0) ? 1 : 2;
            for (int p = 0; p < npt && nv < cap; p++) {
                double im0 = (phase == 0) ? 0.0 : ((p == 0) ? 2.0 : -2.0);
                Expr* val = findroot_at(residual, var, s, im0, want_machine, bits);
                if (!val) continue;
                double vre, vim;
                bool num = to_cdouble(val, &vre, &vim);
                if (!num || residual_mag_at(residual, var, val) > vtol
                    || (reals_only && fabs(vim) > 1e-6)) { expr_free(val); continue; }
                bool dup = false;
                for (int k = 0; k < nv; k++)
                    if (hypot(vre - gr[k], vim - gi[k]) < 1e-5) { dup = true; break; }
                if (dup) { expr_free(val); continue; }
                if (cons) {
                    Expr* sol = make_rule_list(var, expr_copy(val));
                    int ok = nsolve_cons_check(cons, sol, -1.0);
                    expr_free(sol);
                    if (ok != 1) { expr_free(val); continue; }
                }
                gr = realloc(gr, sizeof(double) * (size_t)(nv + 1));
                gi = realloc(gi, sizeof(double) * (size_t)(nv + 1));
                vals = realloc(vals, sizeof(Expr*) * (size_t)(nv + 1));
                gr[nv] = vre; gi[nv] = vim; vals[nv] = val; nv++;
            }
        }
    }
    expr_free(residual);

    if (nv == 0) { free(vals); free(gr); free(gi); return NULL; }
    int* ord = malloc(sizeof(int) * (size_t)nv);
    for (int i = 0; i < nv; i++) ord[i] = i;
    seed_re = gr; seed_im = gi;
    qsort(ord, (size_t)nv, sizeof(int), seed_cmp);
    Expr** sols = (Expr**)malloc(sizeof(Expr*) * (size_t)nv);
    for (int i = 0; i < nv; i++) sols[i] = make_rule_list(var, vals[ord[i]]);
    free(vals); free(ord); free(gr); free(gi);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), sols, (size_t)nv);
    free(sols);
    /* snap the values the constraints show real */
    if (cons) out = nsolve_cons_filter(cons, out, false, NULL);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Constrained systems (issue #226)
 * ------------------------------------------------------------------ */

/* Solve a system whose conjunction holds constraints (!=, <, <=, >, >=,
 * Inequality chains, Element / NotElement) besides the equations `eqexpr`.
 * `expr` is the whole system.  Every argument is borrowed.
 *
 *  1. The constraints are compiled once into a numeric predicate.
 *  2. The equations alone go to the numeric engines (NRoots for a univariate
 *     polynomial, the eigenvalue / elimination engines for a polynomial
 *     system), and their finite solution set is filtered by the predicate.
 *     The engines never see the constraints; a solution the predicate cannot
 *     decide sends the whole system on to step 3.
 *  3. Over the reals (the domain, or every variable in an inequality), a
 *     system the polynomial engines did not take goes to the interval
 *     branch-and-prune search WITH the constraints: their simple bounds are
 *     its initial box, and every inequality prunes each box it certainly
 *     fails -- so a constraint also bounds a set that is infinite without it
 *     (Tan[x] == x && 0 < x < 20).  Its complete answer is filtered by the
 *     predicate (the tolerance semantics); an infinite or unresolved set goes
 *     on to Solve, and a message if that declines too.
 *  4. Otherwise Solve gets the WHOLE system (constraints included), and its
 *     numericalised answer is filtered again where decidable.
 *  5. Last, over the complexes only, a univariate non-polynomial equation is
 *     grid-seeded, the predicate deciding which roots count.
 * MaxRoots applies after filtering.  A constraint that cannot be compiled
 * (a parameter, an unsupported domain) is never dropped: only step 3 runs, and
 * if Solve declines NSolve stays unevaluated with NSolve::ncon. */
static Expr* nsolve_constrained(Expr* expr, Expr* eqexpr, Expr** cons, size_t ncons,
                                Expr* varlist, Expr* dom, bool reals_only,
                                bool integers_dom, bool want_machine, long bits,
                                const NSolveOpts* opts) {
    size_t nvars = varlist->data.function.arg_count;

    /* Constraints and no equation: the solution set of inequalities and
     * inequations is open (or empty) -- not isolated points.  Over the
     * integers it can be finite, and Solve enumerates it. */
    if (!eqexpr && !integers_dom) {
        char* shown = expr_to_string(expr);
        mth_message("NSolve", "ineqs",
                    "The system %s has constraints but no equations; its solution set is not a finite set of points, which is what NSolve returns.",
                    shown ? shown : "?");
        free(shown);
        return NULL;
    }

    NsCons* c = nsolve_cons_compile(cons, ncons, varlist, want_machine, bits);
    NSolveOpts all = *opts;
    all.max_roots = -1;          /* cap after filtering, not before */
    Expr* out = NULL;
    bool undecidable = false;    /* a constraint did not decide on a solution */

    if (c && !integers_dom && eqexpr) {
        if (nvars == 1) {
            Expr* var = varlist->data.function.args[0];
            if (!degree_fits_memory(eqexpr, var)) {
                mth_message("NSolve", "deg", "the polynomial's roots cannot all be held in the available memory; leaving unevaluated.");
                nsolve_cons_free(c);
                return NULL;
            }
            out = nsolve_polynomial(eqexpr, var, reals_only, &all);
        } else {
            out = nsolve_system_path(eqexpr, varlist, reals_only, want_machine, bits, &all);
        }
        if (out) out = nsolve_cons_filter(c, out, true, &undecidable);
    }

    /* the real branch-and-prune search, constraints included */
    BnpStatus bst = BNP_DECLINE;
    Expr* bwhere = NULL;
    bool real_dom = reals_only;
    if (!out && !undecidable && c && !integers_dom && eqexpr) {
        Expr** gq = NULL; bool* gs = NULL; size_t ng = 0;
        if (nsolve_cons_inequalities(cons, ncons, &gq, &gs, &ng)) {
            /* a variable in an inequality is real; all of them: a real search */
            if (!real_dom && ng > 0) {
                real_dom = true;
                for (size_t j = 0; j < nvars && real_dom; j++) {
                    bool in = false;
                    for (size_t k = 0; k < ng && !in; k++) in = expr_mentions(gq[k], varlist->data.function.args[j]);
                    if (!in) real_dom = false;
                }
            }
            if (real_dom) {
                out = nsolve_bnp_path(eqexpr, varlist, want_machine, bits, -1, 0, gq, gs, ng, &bst, &bwhere);
                if (out) out = nsolve_cons_filter(c, out, false, NULL);
            }
            for (size_t k = 0; k < ng; k++) expr_free(gq[k]);
            free(gq); free(gs);
        }
        if (bst == BNP_TIMEOUT) {
            nsolve_cons_free(c);
            if (bwhere) expr_free(bwhere);
            return NULL;
        }
    }

    if (!out) {
        out = nsolve_via_solve(expr, varlist, dom, want_machine, bits, -1);
        if (out && c) out = nsolve_cons_filter(c, out, false, NULL);
    }
    if (!out && (bst == BNP_INFINITE || bst == BNP_UNRESOLVED)) {
        nsolve_bnp_message(expr, bst, bwhere);
        nsolve_cons_free(c);
        if (bwhere) expr_free(bwhere);
        return NULL;
    }
    if (bwhere) expr_free(bwhere);

    if (!out && c && eqexpr && nvars == 1 && !integers_dom && !real_dom) {
        Expr* var = varlist->data.function.args[0];
        out = nsolve_seed_transcendental(eqexpr, var, reals_only, want_machine,
                                         bits, opts->max_roots, c);
    }

    if (!out && (!c || undecidable)) {
        char* shown = NULL;
        for (size_t i = 0; i < ncons && !shown; i++) {
            NsCons* one = nsolve_cons_compile(&cons[i], 1, varlist, want_machine, bits);
            if (one) nsolve_cons_free(one);
            else     shown = expr_to_string(cons[i]);
        }
        if (!shown && ncons == 1) shown = expr_to_string(cons[0]);
        if (!shown) {
            /* each compiles: the one that did not decide is a function with
             * no numeric value at the solutions */
            Expr** cc = malloc(sizeof(Expr*) * ncons);
            for (size_t i = 0; i < ncons; i++) cc[i] = expr_copy(cons[i]);
            Expr* all_c = expr_new_function(expr_new_symbol(SYM_And), cc, ncons);
            free(cc);
            shown = expr_to_string(all_c);
            expr_free(all_c);
        }
        mth_message("NSolve", "ncon",
                    "The constraint %s cannot be decided at the numeric solutions (a symbol other than the variables, an unsupported domain, or a function with no numeric value); NSolve leaves the system unevaluated rather than ignore it.",
                    shown ? shown : "?");
        free(shown);
    }
    nsolve_cons_free(c);
    if (out) out = cap_solutions(out, opts->max_roots);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Builtin entry
 * ------------------------------------------------------------------ */

/* A LinkedList of equations is a system, as the List of them is: their
 * conjunction, And of its elements read from the slots (a List of
 * LinkedLists: each one's conjunction). The system with that done, or NULL
 * when it holds no LinkedList. */
static Expr* nsolve_ll_system(const Expr* e) {
    if (e->type == EXPR_LINKEDLIST)
        return eval_and_free(ll_call_with_elements(expr_new_symbol(SYM_And), e->data.llist));
    if (!ll_has_ll_level1(e)) return NULL;
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* c = nsolve_ll_system(e->data.function.args[i]);
        a[i] = c ? c : expr_copy(e->data.function.args[i]);
    }
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

Expr* builtin_nsolve(Expr* res) {
    /* Its condition logic is written against Inequality: a same-operator
     * chain (0 <= x <= 10, parsed as LessEqual[0, x, 10]) is read as one. */
    { Expr* cc = solver_equations_call(res, 0); if (cc) return cc; }
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;
    {
        Expr* sys = nsolve_ll_system(res->data.function.args[0]);
        if (sys) {
            Expr** a = malloc(sizeof(Expr*) * argc);
            a[0] = sys;
            for (size_t i = 1; i < argc; i++) a[i] = expr_copy(res->data.function.args[i]);
            Expr* again = eval_and_free(expr_new_function(expr_copy(res->data.function.head), a, argc));
            free(a);
            /* the conjunction declined too: the call stays as it was written */
            if (head_is(again, SYM_NSolve)) { expr_free(again); return NULL; }
            return again;
        }
    }

    /* Peel trailing options. */
    size_t pos_end = argc;
    while (pos_end > 0 && nsolve_is_option_arg(res->data.function.args[pos_end - 1]))
        pos_end--;
    for (size_t i = pos_end; i < argc; i++) {
        if (!nsolve_is_option_arg(res->data.function.args[i])) return NULL;
    }
    if (pos_end < 1 || pos_end > 4) return NULL;

    NSolveOpts opts = { -1, -1.0, NSM_AUTOMATIC, -1, 1234UL,
                        NUMERIC_MACHINE_PRECISION_DIGITS, false };
    for (size_t i = pos_end; i < argc; i++)
        nsolve_apply_option(res->data.function.args[i], &opts);

    Expr* expr = res->data.function.args[0];

    /* A numeric second argument is not a variable (x = 5; NSolve[x^2 == 2, x]
     * evaluates x away): NSolve::ivar, left unevaluated, like Solve -- not the
     * silent {} the False short-circuit below would return. */
    if (pos_end >= 2) {
        const Expr* v1 = res->data.function.args[1];
        if (v1->type == EXPR_INTEGER || v1->type == EXPR_BIGINT ||
            v1->type == EXPR_REAL || expr_is_numeric_quantity(v1)) {
            char* shown = expr_to_string((Expr*)v1);
            mth_message("NSolve", "ivar", "%s is not a valid variable.", shown ? shown : "?");
            free(shown);
            return NULL;
        }
    }

    /* Tautology / contradiction short-circuits (the equation system is
     * evaluated before NSolve sees it). */
    if (expr->type == EXPR_SYMBOL && expr->data.symbol.name == SYM_True) {
        Expr* empty = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ empty }, 1);
    }
    if (expr->type == EXPR_SYMBOL && expr->data.symbol.name == SYM_False)
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);

    /* Parse the optional positional vars / domain / precision arguments. */
    size_t idx = 1;
    Expr* vars = NULL;   /* borrowed from res, or NULL = auto */
    Expr* dom  = NULL;   /* borrowed from res, or NULL = Complexes */

    if (idx < pos_end && is_var_spec(res->data.function.args[idx])) {
        vars = res->data.function.args[idx];
        idx++;
    }
    /* A pole both sides of an equation share is kept as an inequation before
     * anything subtracts the sides (solve_canon_keep_poles). */
    if (vars) {
        Expr* kp = solve_canon_keep_poles(expr, vars, false);
        if (kp) {
            Expr** a = malloc(sizeof(Expr*) * argc);
            a[0] = kp;
            for (size_t i = 1; i < argc; i++) a[i] = expr_copy(res->data.function.args[i]);
            Expr* again = eval_and_free(expr_new_function(expr_copy(res->data.function.head), a, argc));
            free(a);
            if (head_is(again, SYM_NSolve)) { expr_free(again); return NULL; }
            return again;
        }
    }
    if (idx < pos_end && is_domain_symbol(res->data.function.args[idx])) {
        dom = res->data.function.args[idx];
        idx++;
    }
    {
        double v;
        if (idx < pos_end && expr_to_double(res->data.function.args[idx], &v)) {
            if (v > 0.0 && opts.prec_digits < 0.0) opts.prec_digits = v;
            idx++;
        }
    }
    if (idx != pos_end) return NULL;  /* leftover positional args */

    bool reals_only = dom && dom->data.symbol.name == SYM_Reals;

    /* Logical structure below the conjunction -- x^2 == 1 && (x > 0 || x < -5),
     * Implies, Xor, a Not of a compound -- is put in disjunctive normal form,
     * and the call is made again on it: each disjunct is then a plain
     * conjunction of equations and constraints, split by the Or branch below.
     * LogicalExpand is idempotent on its output, so the re-dispatched call does
     * not come back here. */
    if (nsolve_needs_logical_expand(expr)) {
        Expr* src;
        if (head_is(expr, SYM_List)) {
            size_t m = expr->data.function.arg_count;
            Expr** ca = malloc(sizeof(Expr*) * (m ? m : 1));
            for (size_t i = 0; i < m; i++) ca[i] = expr_copy(expr->data.function.args[i]);
            src = expr_new_function(expr_new_symbol(SYM_And), ca, m);
            free(ca);
        } else {
            src = expr_copy(expr);
        }
        Expr* le = eval_and_free(expr_new_function(expr_new_symbol(SYM_LogicalExpand),
                                                   (Expr*[]){ expr_copy(src) }, 1));
        bool changed = !expr_eq(le, src) && !expr_eq(le, expr);
        expr_free(src);
        if (changed) {
            Expr** a = malloc(sizeof(Expr*) * argc);
            a[0] = le;
            for (size_t i = 1; i < argc; i++) a[i] = expr_copy(res->data.function.args[i]);
            Expr* again = eval_and_free(expr_new_function(expr_copy(res->data.function.head), a, argc));
            free(a);
            if (head_is(again, SYM_NSolve)) { expr_free(again); return NULL; }
            return again;
        }
        expr_free(le);
    }

    /* NSolve#1: a disjunction is the union of its branches' solution sets.
     * Nothing below splits an Or, so x^2 == 1 || x == 3 fell through to the
     * transcendental grid seeding (a flood of FindRoot::nlnum) and stayed
     * unevaluated.  Solve each branch over the same variables, domain and
     * options; if any branch declines, so does the whole call. */
    if (head_is(expr, SYM_Or)) {
        Expr* vl = vars ? expr_copy(vars) : auto_variable_list(expr);
        if (!vl) return NULL;
        size_t nb = expr->data.function.arg_count;
        Expr** sols = malloc(sizeof(Expr*) * (nb ? nb : 1));
        size_t ns = 0;
        bool declined = false;
        for (size_t k = 0; k < nb && !declined; k++) {
            Expr** a = malloc(sizeof(Expr*) * (argc + 1));
            size_t w = 0;
            a[w++] = expr_copy(expr->data.function.args[k]);
            a[w++] = expr_copy(vl);
            for (size_t i = vars ? 2 : 1; i < argc; i++)
                a[w++] = expr_copy(res->data.function.args[i]);
            Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_NSolve), a, w));
            free(a);
            if (!head_is(r, SYM_List)) { expr_free(r); declined = true; break; }
            sols[ns++] = r;
        }
        expr_free(vl);
        if (declined) {
            for (size_t k = 0; k < ns; k++) expr_free(sols[k]);
            free(sols);
            return NULL;
        }
        Expr* joined = expr_new_function(expr_new_symbol(SYM_Join), sols, ns);
        free(sols);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_DeleteDuplicates),
                                               (Expr*[]){ joined }, 1));
    }

    /* Working precision -> machine flag + bit width. */
    bool want_machine = (opts.prec_digits < 0.0);
    long bits = 53;
    if (!want_machine) {
        bits = numeric_digits_to_bits(opts.prec_digits);
        if (bits <= 53) { bits = 53; want_machine = true; }
    }

    /* Resolve the variable list (owned). */
    Expr* varlist;
    if (vars) {
        varlist = (vars->type == EXPR_SYMBOL)
            ? expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(vars) }, 1)
            : expr_copy(vars);
    } else {
        varlist = auto_variable_list(expr);
        if (!varlist) return NULL;  /* no variables found */
    }
    size_t nvars = varlist->data.function.arg_count;

    bool integers_dom = dom && dom->data.symbol.name == SYM_Integers;

    /* Constraints (issue #226): split them from the equations and decide them
     * on the solutions.  A system without any pays one structural walk of its
     * top-level conjunction here and is otherwise untouched. */
    {
        Expr* eqexpr = NULL; Expr** cons = NULL; size_t ncons = 0;
        int sp = nsolve_split_system(expr, &eqexpr, &cons, &ncons);
        if (sp < 0) {
            expr_free(varlist);
            return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        }
        if (sp > 0) {
            Expr* cout = nsolve_constrained(expr, eqexpr, cons, ncons, varlist, dom,
                                            reals_only, integers_dom, want_machine,
                                            bits, &opts);
            if (eqexpr) expr_free(eqexpr);
            for (size_t i = 0; i < ncons; i++) expr_free(cons[i]);
            free(cons);
            expr_free(varlist);
            return cout;
        }
    }

    /* Univariate polynomial -> NRoots (the explicit requirement).  The Integers
     * domain is left to Solve, which can restrict to concrete integers. */
    Expr* out = NULL;
    if (nvars == 1 && !integers_dom) {
        Expr* var = varlist->data.function.args[0];
        /* Memory guard: the result has one rule per root, so a degree whose
         * rules cannot be allocated is declined before either path is entered
         * (x^(10^30) - 2 x + 3).  Any representable degree is solved: the
         * NRoots engines are sparse-aware and poll TimeConstrained. */
        if (!degree_fits_memory(expr, var)) {
            mth_message("NSolve", "deg", "the polynomial's roots cannot all be held in the available memory; leaving unevaluated.");
            expr_free(varlist);
            return NULL;
        }
        out = nsolve_polynomial(expr, var, reals_only, &opts);
    }

    /* Multivariate polynomial system -> numeric system engine (eigenvalue /
     * multiplication-matrix method).  Returns NULL for non-polynomial,
     * positive-dimensional, or inexact-nonlinear systems -> Solve fallback. */
    if (!out && nvars >= 2 && !integers_dom) {
        out = nsolve_system_path(expr, varlist, reals_only, want_machine, bits, &opts);
    }

    /* Over the reals, a system the polynomial engines did not take: every root
     * by certified interval branch-and-prune (issue #277), before Solve.  A
     * completed search is complete (each root proven by the Krawczyk test, the
     * rest of the region excluded), where Solve over inverse functions is
     * explicitly not (Solve::ifun) and returns families over an integer
     * parameter (ConditionalExpression[..., C[1] in Integers]) for a set that
     * may well be finite: Sin[x y] == 1/2 on the bounded ellipse
     * x^2 + 4 y^2 == 5 has eight real solutions.  A search that runs out of
     * budget (the mark of infinitely many roots) or a system outside the tape's
     * functions declines, and Solve runs as before. */
    BnpStatus bst = BNP_DECLINE;
    Expr* bwhere = NULL;
    if (!out && reals_only && !integers_dom) {
        out = nsolve_bnp_path(expr, varlist, want_machine, bits, opts.max_roots, 0,
                              NULL, NULL, 0, &bst, &bwhere);
        if (bst == BNP_TIMEOUT) { expr_free(varlist); return NULL; }
    }

    /* No domain (or Complexes) and a transcendental system: every real root
     * by the certified search, then a certified selection of complex ones,
     * unless Solve's answer is complete (issue #318). */
    if (!out && !reals_only && !integers_dom && nsolve_has_transcendental(expr, varlist)) {
        out = nsolve_complex_transcendental(expr, varlist, dom, want_machine, bits, &opts);
        expr_free(varlist);
        return out;
    }

    /* Fallback: Solve symbolically, then numericalise.  For a real set the
     * search found infinite this is where a family over an integer parameter
     * (Sin[x] == 0) comes from; if Solve declines too, NSolve stays
     * unevaluated with the search's message -- never a partial list. */
    if (!out) {
        out = nsolve_via_solve(expr, varlist, dom, want_machine, bits, opts.max_roots);
    }
    if (!out && (bst == BNP_INFINITE || bst == BNP_UNRESOLVED))
        nsolve_bnp_message(expr, bst, bwhere);
    if (bwhere) expr_free(bwhere);

    /* Last resort over the complexes for a univariate non-polynomial equation
     * Solve could not reduce: seed FindRoot from a grid (a finite sample).
     * Never over the reals, where the search above is complete or declines. */
    if (!out && nvars == 1 && !integers_dom && !reals_only) {
        Expr* var = varlist->data.function.args[0];
        out = nsolve_seed_transcendental(expr, var, reals_only, want_machine,
                                         bits, opts.max_roots, NULL);
    }

    expr_free(varlist);
    return out;  /* evaluator frees res on non-NULL return */
}

/* ------------------------------------------------------------------ *
 *  Registration
 * ------------------------------------------------------------------ */
void nsolve_init(void) {
    symtab_add_builtin("NSolve", builtin_nsolve);
    /* Protected only.  The equation system is evaluated normally before NSolve
     * runs (numeric (in)equalities fold, variables stay symbolic). */
    symtab_get_def("NSolve")->attributes |= ATTR_PROTECTED;
}
