/*
 * solve.c
 *
 * The `Solve` router: classifies the input equation system, parses
 * options, and dispatches to a specialist solver.  The only specialist
 * wired up in this initial cut is Solve`SolvePolynomialEquality
 * (src/solvepoly.c) for a single polynomial equality in one variable.
 *
 * `Solve` does not hold its arguments -- the evaluator delivers
 * `expr` and `vars` already evaluated, matching Mathematica's
 * attribute set ({Protected}).  When `vars` has been substituted to
 * a non-symbol (typically because the user previously assigned
 * `x = 5` and then called `Solve[..., x]`), the router emits
 * `Solve::ivar` and returns unevaluated.
 */

#include "solve.h"
#include "modular.h"           /* mth_scratch_symbol */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

#include "arithmetic.h"   /* is_rational: the sum-of-squares split over the Reals */
#include "attr.h"
#include "common.h"
#include "eval.h"
#include "expr.h"
#include "internal.h"
#include "print.h"
#include "solveinv.h"
#include "solve_intfam.h"
#include "solve_explog.h"   /* explog_linearize: exact exponential Integers path */  /* integer members of inverse-function families */
#include "solvelinsys.h"
#include "solvemod.h"
#include "solveint.h"
#include "solvenlsys.h"
#include "solvepoly.h"
#include "reduce_zerodim.h"
#include "reduce_eq.h"     /* reduce_collapse_reals_family_values: real members of a family */
#include "reduce_trigregion.h"   /* reduce_is_periodic_region_conj */
#include "solverad.h"
#include "solvetrig.h"
#include "solvetrigpair.h"
#include "solve_canon.h"   /* the canonical spelling every specialist sees */
#include "solve_surd.h"    /* Surd[g, n]: the real root, through an auxiliary unknown */
#include "sym_intern.h"
#include "sym_names.h"
#include "symtab.h"
#include "zero_test.h"
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "core.h"      /* tc_register_unwind_counter */
#include "simp_internal.h"   /* is_real_constant_symbol: Pi/E/... are never implicit vars */
#include "poly.h"            /* poly_binding_operator_captures: scoped occurrences */

/* ------------------------------------------------------------------ *
 *  Option parsing.                                                    *
 * ------------------------------------------------------------------ */

typedef struct {
    SolvePolyOpts poly;
    SolveInvOpts  inv;
    Expr* dom;             /* borrowed; default = NULL ( = Complexes) */
    Expr* modulus;         /* borrowed; rhs of Modulus -> p, else NULL  */
    bool  verify_on;       /* VerifySolutions -> True                   */
    Expr* assumptions;     /* borrowed; rhs of Assumptions -> a, else NULL */
} SolveOpts;

/* Recognised Solve option-name symbols. */
static bool is_known_option_name(const char* s) {
    return s == SYM_Cubics
        || s == SYM_Quartics
        || s == SYM_GeneratedParameters
        || s == SYM_VerifySolutions
        || s == SYM_Assumptions
        || s == SYM_InverseFunctions
        || s == SYM_Method
        || s == SYM_Modulus;
}

/* True iff `e` is Rule[opt, _] or RuleDelayed[opt, _] for a recognised
 * Solve option name.  Used to peel options off the end of the arg list. */
static bool is_option_arg(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    const Expr* lhs = e->data.function.args[0];
    if (lhs->type != EXPR_SYMBOL) return false;
    return is_known_option_name(lhs->data.symbol.name);
}

/* Returns true iff `e` is the symbol True. */
static bool is_true(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* True iff `e` is the symbol False. */
static bool is_false(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_False;
}

/* Apply a single option rule to `opts`.  Unknown values do not abort
 * (they are silently ignored for now) -- only unknown option *names*
 * are rejected, by is_known_option_name. */
static void apply_option(const Expr* rule, SolveOpts* opts) {
    const Expr* lhs = rule->data.function.args[0];
    const Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;
    if (name == SYM_Cubics)   { opts->poly.cubics_radical = is_true(rhs); return; }
    if (name == SYM_Quartics) { opts->poly.quartics_radical = is_true(rhs); return; }
    if (name == SYM_InverseFunctions) {
        /* InverseFunctions -> False disables the specialist; any other
         * value (True / Automatic / unrecognised) leaves the default
         * `enabled = true` in place. */
        if (is_false(rhs)) opts->inv.enabled = false;
        return;
    }
    if (name == SYM_GeneratedParameters) {
        /* Bare symbol form only -- the Function form is reserved. */
        if (rhs && rhs->type == EXPR_SYMBOL) {
            opts->inv.param_head = rhs->data.symbol.name;
        }
        return;
    }
    if (name == SYM_Modulus) {
        /* Store the modulus rhs (borrowed).  builtin_solve dispatches to
         * the modular pre-pass when this is set; the value is validated
         * there.  Modulus -> 0, the registered default, is characteristic 0:
         * the ordinary solve (it reached the modular solver, which declined,
         * and the call stayed unevaluated). */
        opts->modulus = (rhs->type == EXPR_INTEGER && rhs->data.integer == 0)
                      ? NULL : (Expr*)rhs;
        return;
    }
    if (name == SYM_VerifySolutions) {
        /* VerifySolutions -> True enables the post-dispatch
         * PossibleZeroQ back-substitution filter (below).  False /
         * Automatic keep the default per-specialist behaviour. */
        opts->verify_on = is_true(rhs);
        return;
    }
    if (name == SYM_Assumptions) {
        /* Decides the parametric conditions over the Reals (the pass at the
         * Reals funnel); the default is $Assumptions. */
        opts->assumptions = (Expr*)rhs;
        return;
    }
    /* Method: parsed but not yet wired into the polynomial specialist. */
}

/* Warn once per distinct unevaluated form that the second argument
 * is not a valid variable specification (a symbol or a list of
 * symbols).  Mirrors Mathematica's `Solve::ivar`. */
static void warn_ivar(const Expr* vars) {
    static uint64_t last_warned_hash = 0;
    if (!vars) return;
    uint64_t h = expr_hash(vars);
    if (h == last_warned_hash) return;
    last_warned_hash = h;
    char* shown = expr_to_string((Expr*)vars);
    mth_message("Solve", "ivar", "%s is not a valid variable.", shown ? shown : "?");
    free(shown);
}

/* Warn once per distinct unevaluated form about an unrecognised
 * option.  Mirrors the integrate.c:254-262 idiom. */
static void warn_bad_option(const Expr* res, const Expr* opt) {
    static uint64_t last_warned_hash = 0;
    uint64_t h = expr_hash(res);
    if (h == last_warned_hash) return;
    last_warned_hash = h;
    const Expr* lhs = (opt && opt->type == EXPR_FUNCTION
                       && opt->data.function.arg_count == 2)
        ? opt->data.function.args[0] : NULL;
    const char* name = (lhs && lhs->type == EXPR_SYMBOL)
        ? lhs->data.symbol.name : "?";
    mth_message("Solve", "optx", "Unknown option %s in Solve.", name);
}

/* ------------------------------------------------------------------ *
 *  Argument classification.                                           *
 * ------------------------------------------------------------------ */

/* Returns the single variable contained in `vars` (a symbol or a
 * length-1 List of one symbol) and writes it to *var_out.  Returns
 * false if `vars` is not a supported shape (e.g. multivariate). */
static bool classify_single_var(Expr* vars, Expr** var_out) {
    if (vars->type == EXPR_SYMBOL) { *var_out = vars; return true; }
    if (vars->type == EXPR_FUNCTION
        && vars->data.function.head->type == EXPR_SYMBOL
        && vars->data.function.head->data.symbol.name == SYM_List
        && vars->data.function.arg_count == 1
        && vars->data.function.args[0]->type == EXPR_SYMBOL) {
        *var_out = vars->data.function.args[0];
        return true;
    }
    return false;
}

/* True iff `expr` is the kind of compound that the linear-system
 * specialist accepts: an `And` of equations, a `List` of equations,
 * or a single `Equal` that the caller has marked as multivariate.
 * The detailed shape check (each conjunct is `Equal[_, _]`) is done
 * inside solvelinsys_solve_linear_system itself. */
static bool is_conjunction_of_equations(const Expr* expr) {
    if (!expr || expr->type != EXPR_FUNCTION) return false;
    if (expr->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = expr->data.function.head->data.symbol.name;
    return h == SYM_And || h == SYM_List;
}

/* True for anything Mathematica would reject as a "solve variable":
 * a bare numeric atom (Integer / BigInt / Real / MPFR), a string, or
 * a packaged numeric head (`Rational[_, _]`, `Complex[_, _]`).  Bare
 * compound expressions like `Dt[y]`, `f[a, b]`, or `x^2` are allowed
 * as solve variables -- the dispatch later substitutes them through
 * a fresh internal symbol. */
static bool is_numeric_literal(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_REAL:
        case EXPR_BIGINT:
        case EXPR_STRING:
#ifdef USE_MPFR
        case EXPR_MPFR:
#endif
            return true;
        case EXPR_FUNCTION:
            if (e->data.function.head->type == EXPR_SYMBOL) {
                const char* h = e->data.function.head->data.symbol.name;
                if (h == SYM_Complex || h == SYM_Rational) return true;
            }
            return false;
        default:
            return false;
    }
}

/* Mathematica-style validation of the `vars` argument.  Accepts a
 * single non-numeric expression (symbol or compound), or a non-empty
 * List of such expressions.  Everything else triggers `Solve::ivar`
 * and leaves Solve unevaluated. */
static bool is_valid_solve_vars(const Expr* vars) {
    if (!vars) return false;
    if (vars->type == EXPR_FUNCTION
        && vars->data.function.head->type == EXPR_SYMBOL
        && vars->data.function.head->data.symbol.name == SYM_List) {
        if (vars->data.function.arg_count == 0) return false;
        for (size_t i = 0; i < vars->data.function.arg_count; i++) {
            const Expr* v = vars->data.function.args[i];
            if (!v || is_numeric_literal(v)) return false;
        }
        return true;
    }
    return !is_numeric_literal(vars);
}

/* ------------------------------------------------------------------ *
 *  Implicit variables: Solve[eqns] and Solve[eqns, {}].               *
 *                                                                     *
 *  An omitted or empty variable list means "solve for every variable  *
 *  the system mentions".  A variable is a maximal non-numeric          *
 *  subexpression that is not built by a numeric function: the walk    *
 *  descends through relations, logical connectives, lists and heads    *
 *  carrying NumericFunction (Plus, Times, Power, Sin, ...), so          *
 *  Sin[x] == a contributes x and a, while an inert call f[a] is itself  *
 *  a variable.  Named constants (Pi, E, I, ...) are never variables.   *
 *  The list is sorted canonically, which is the order the reference    *
 *  reports the rules in ({{b -> 2, f[a] -> -1}}).                       *
 * ------------------------------------------------------------------ */

static bool solve_implicit_descends(const char* h) {
    if (h == SYM_List || h == SYM_And || h == SYM_Or || h == SYM_Not
        || h == SYM_Equal || h == SYM_Unequal || h == SYM_Less
        || h == SYM_Greater || h == SYM_LessEqual || h == SYM_GreaterEqual)
        return true;
    SymbolDef* d = symtab_lookup(h);
    return d && (d->attributes & ATTR_NUMERICFUNCTION);
}

static void solve_implicit_collect(const Expr* e, Expr*** arr, size_t* n, size_t* cap) {
    if (!e || is_numeric_literal(e)) return;
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (is_real_constant_symbol(nm) || nm == SYM_I || nm == SYM_True
            || nm == SYM_False || nm == SYM_Infinity || nm == SYM_ComplexInfinity
            || nm == SYM_Indeterminate)
            return;
    } else if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
               && solve_implicit_descends(e->data.function.head->data.symbol.name)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            solve_implicit_collect(e->data.function.args[i], arr, n, cap);
        return;
    } else if (e->type != EXPR_FUNCTION) {
        return;
    }
    for (size_t i = 0; i < *n; i++)
        if (expr_eq((*arr)[i], e)) return;
    if (*n == *cap) {
        *cap = *cap ? *cap * 2 : 8;
        *arr = (Expr**)realloc(*arr, *cap * sizeof(Expr*));
    }
    (*arr)[(*n)++] = expr_copy((Expr*)e);
}

static int solve_implicit_cmp(const void* a, const void* b) {
    return expr_compare(*(Expr* const*)a, *(Expr* const*)b);
}

/* Decide a system with no variable: {{}} if every statement is True
 * (including the empty system), {} if any is False, NULL otherwise. */
static Expr* solve_constant_system(const Expr* eqns) {
    bool all_true = true;
    size_t n = 1;
    const Expr* const* items = &eqns;
    if (eqns->type == EXPR_FUNCTION && eqns->data.function.head->type == EXPR_SYMBOL
        && (eqns->data.function.head->data.symbol.name == SYM_List
            || eqns->data.function.head->data.symbol.name == SYM_And)) {
        n = eqns->data.function.arg_count;
        items = (const Expr* const*)eqns->data.function.args;
    }
    for (size_t i = 0; i < n; i++) {
        const Expr* it = items[i];
        if (it->type == EXPR_SYMBOL && it->data.symbol.name == SYM_False)
            return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        if (!(it->type == EXPR_SYMBOL && it->data.symbol.name == SYM_True))
            all_true = false;
    }
    if (!all_true) return NULL;
    Expr* empty = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    return expr_new_function(expr_new_symbol(SYM_List), &empty, 1);
}

/* Owned List of the implicit variables of `eqns` (possibly empty). */
static Expr* solve_implicit_vars(const Expr* eqns) {
    Expr** arr = NULL;
    size_t n = 0, cap = 0;
    solve_implicit_collect(eqns, &arr, &n, &cap);
    if (n > 1) qsort(arr, n, sizeof(Expr*), solve_implicit_cmp);
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), arr, n);
    free(arr);   /* expr_new_function copied the array and adopted the elements */
    return list;
}

/* ------------------------------------------------------------------ *
 *  Compound-variable substitution.                                    *
 *                                                                     *
 *  Mathematica lets `Solve[..., g]` take a non-symbol generalised      *
 *  variable -- typical examples are `Dt[y]`, `f[a, b]`, or `x^2`.     *
 *  Mathilda's specialists (polynomial, linear-system, inverse-       *
 *  function, radicals, trig) all expect a bare symbol, so the router  *
 *  rewrites compound vars by substituting each one with a fresh       *
 *  internal symbol (`Solve$var$N`) before dispatch, then reverses     *
 *  the substitution on the result so the user sees `{{g -> ...}}`.   *
 *                                                                     *
 *  The substitution table is sized to the variable list (no cap: a   *
 *  fixed 32-entry table used to leave the 33rd and later indexed      *
 *  variables unsubstituted, and the symbol-only specialists then      *
 *  declined the whole system -- Solve over c[m, k] unknowns came back *
 *  unevaluated from 33 of them on).                                   *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr* original;     /* borrowed from caller (lives as long as `res`) */
    const char* fresh;  /* interned symbol name                          */
} SolveVarSub;

/* A fresh internal symbol for a compound variable.  The symbols are never
 * visible to the user (they only exist between the dispatch and unsubst), so
 * each is a scratch symbol, reclaimed once nothing names it; vars_subst holds
 * the node, and with it the name, until unsubst has run. */
static Expr* gen_fresh_var(void) {
    return mth_scratch_symbol("Solve$var");
}

/* Replace every subexpression structurally equal to `from` with a
 * copy of `to`.  Used to substitute a compound variable with its
 * fresh internal symbol throughout the equation. */
static Expr* subst_expr(Expr* e, Expr* from, Expr* to) {
    if (!e) return NULL;
    if (expr_eq(e, from)) return expr_copy(to);
    /* Inside an operator that binds or differentiates in a symbol of `from`
     * (Integrate[y'[t]/Sqrt[y[t]], {t, 0, t}] for the unknown y[t]) the
     * occurrence is a different object, and replacing it is unsound (#252):
     * the subtree is kept, so the unknown stays visible and Solve declines. */
    if (poly_binding_operator_captures(e, from)) return expr_copy(e);
    if (e->type == EXPR_FUNCTION) {
        Expr* new_head = subst_expr(e->data.function.head, from, to);
        size_t n = e->data.function.arg_count;
        Expr** new_args = (n > 0) ? malloc(sizeof(Expr*) * n) : NULL;
        for (size_t i = 0; i < n; i++) {
            new_args[i] = subst_expr(e->data.function.args[i], from, to);
        }
        Expr* result = expr_new_function(new_head, new_args, n);
        if (new_args) free(new_args);
        return result;
    }
    return expr_copy(e);
}

/* True iff `target` occurs in `e` outside every operator that binds or
 * differentiates in one of its symbols (poly_binding_operator_captures): an
 * occurrence a substitution target -> value would reach. */
static bool occurs_free(const Expr* e, const Expr* target) {
    if (expr_eq(e, target)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (poly_binding_operator_captures(e, target)) return false;
    if (occurs_free(e->data.function.head, target)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (occurs_free(e->data.function.args[i], target)) return true;
    return false;
}

/* True iff `e` mentions `target` anywhere, scoped occurrences included. */
static bool occurs_anywhere(const Expr* e, const Expr* target) {
    if (expr_eq(e, target)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (occurs_anywhere(e->data.function.head, target)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (occurs_anywhere(e->data.function.args[i], target)) return true;
    return false;
}

/* True iff some rule v -> rhs of the solution set `out` has `v` free in `rhs`:
 * the unknown was not isolated (y[t] -> -(y[t] - y[0])^2/t^2, #252), and the
 * "solution" is a restatement of the equation, not an answer. */
static bool solution_restates_unknown(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && (h->data.symbol.name == SYM_Rule ||
                                   h->data.symbol.name == SYM_RuleDelayed) &&
        e->data.function.arg_count == 2)
        return occurs_free(e->data.function.args[1], e->data.function.args[0]);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (solution_restates_unknown(e->data.function.args[i])) return true;
    return false;
}

/* Reverse pass: replace every fresh-symbol leaf in `e` with the
 * original compound it stood for.  Each Rule LHS produced by the
 * dispatch carries the fresh symbol; this puts the user's `Dt[y]`
 * (etc.) back so the result reads `{{Dt[y] -> ...}}`. */
static Expr* unsubst_compound_vars(
    Expr* e,
    const SolveVarSub* subs,
    size_t n_subs)
{
    if (!e) return NULL;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < n_subs; i++) {
            if (e->data.symbol.name == subs[i].fresh) {
                return expr_copy(subs[i].original);
            }
        }
        return expr_copy(e);
    }
    if (e->type == EXPR_FUNCTION) {
        Expr* new_head = unsubst_compound_vars(e->data.function.head, subs, n_subs);
        size_t n = e->data.function.arg_count;
        Expr** new_args = (n > 0) ? malloc(sizeof(Expr*) * n) : NULL;
        for (size_t i = 0; i < n; i++) {
            new_args[i] = unsubst_compound_vars(e->data.function.args[i], subs, n_subs);
        }
        Expr* result = expr_new_function(new_head, new_args, n);
        if (new_args) free(new_args);
        return result;
    }
    return expr_copy(e);
}

/* Pre-pass that wraps the dispatch.  Walks `vars_in`, allocates a
 * fresh symbol for every non-symbol entry, substitutes that entry
 * through `*expr_inout`, and builds `*vars_out_owned` -- a freshly
 * owned variable specification where every element is a symbol.
 *
 * Ownership:
 *   - `*expr_inout` enters owned and stays owned (possibly replaced).
 *   - `*vars_out_owned` is freshly allocated; caller must free.
 *   - `subs[i].original` borrows from the caller's `vars_in`; valid
 *     as long as `res` is.
 *
 * Returns the number of fresh-symbol substitutions installed (0
 * means the user's vars were already symbol-only and no substitution
 * happened -- `*vars_out_owned` is then just a copy of `vars_in`). */
static size_t collect_and_subst_compound_vars(
    Expr* vars_in,
    Expr** expr_inout,
    SolveVarSub* subs,
    Expr** vars_out_owned)
{
    size_t n_subs = 0;

    bool is_list = (vars_in->type == EXPR_FUNCTION
        && vars_in->data.function.head->type == EXPR_SYMBOL
        && vars_in->data.function.head->data.symbol.name == SYM_List);

    if (!is_list) {
        if (vars_in->type == EXPR_SYMBOL) {
            *vars_out_owned = expr_copy(vars_in);
            return 0;
        }
        /* Bare compound variable. */
        Expr* fresh_sym = gen_fresh_var();
        const char* fresh = fresh_sym->data.symbol.name;
        Expr* new_expr = subst_expr(*expr_inout, vars_in, fresh_sym);
        expr_free(*expr_inout);
        *expr_inout = new_expr;
        subs[0].original = vars_in;
        subs[0].fresh = fresh;
        *vars_out_owned = fresh_sym;
        return 1;
    }

    size_t n = vars_in->data.function.arg_count;
    Expr** new_args = (n > 0) ? malloc(sizeof(Expr*) * n) : NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* v = vars_in->data.function.args[i];
        if (v->type == EXPR_SYMBOL) {
            new_args[i] = expr_copy(v);
            continue;
        }
        Expr* fresh_sym = gen_fresh_var();
        const char* fresh = fresh_sym->data.symbol.name;
        Expr* new_expr = subst_expr(*expr_inout, v, fresh_sym);
        expr_free(*expr_inout);
        *expr_inout = new_expr;
        subs[n_subs].original = v;
        subs[n_subs].fresh = fresh;
        n_subs++;
        new_args[i] = fresh_sym;
    }
    *vars_out_owned = expr_new_function(expr_new_symbol(SYM_List), new_args, n);
    if (new_args) free(new_args);
    return n_subs;
}

/* True iff `vars` is a List of at least two symbols.  Used to route
 * single-Equal-but-multi-variable inputs through the linear-system
 * specialist. */
static bool is_multi_var_list(const Expr* vars) {
    return vars
        && vars->type == EXPR_FUNCTION
        && vars->data.function.head->type == EXPR_SYMBOL
        && vars->data.function.head->data.symbol.name == SYM_List
        && vars->data.function.arg_count >= 2;
}

/* Wrap a single Expr* (borrowed) in a freshly allocated `List[expr]`.
 * The caller takes ownership of the returned wrapper. */
static Expr* wrap_in_list(Expr* expr) {
    return expr_new_function(expr_new_symbol(SYM_List),
                             (Expr*[]){ expr_copy(expr) }, 1);
}

/* Recognise Equal[Abs[u], 0] / Equal[0, Abs[u]] and rewrite as
 * Equal[u, 0] so the polynomial dispatch can solve u directly.
 * Mirrors Maxima's easy-cases `mabs` shortcut.  Returns a freshly
 * owned Expr* on rewrite, NULL otherwise. */
static Expr* try_abs_zero_rewrite(const Expr* expr) {
    if (!expr || expr->type != EXPR_FUNCTION) return NULL;
    if (expr->data.function.head->type != EXPR_SYMBOL) return NULL;
    if (expr->data.function.head->data.symbol.name != SYM_Equal) return NULL;
    if (expr->data.function.arg_count != 2) return NULL;
    const Expr* lhs = expr->data.function.args[0];
    const Expr* rhs = expr->data.function.args[1];
    const Expr* abs_side = NULL;
    const Expr* zero_side = NULL;
    if (lhs->type == EXPR_FUNCTION
        && lhs->data.function.head->type == EXPR_SYMBOL
        && lhs->data.function.head->data.symbol.name == SYM_Abs
        && lhs->data.function.arg_count == 1) {
        abs_side = lhs; zero_side = rhs;
    } else if (rhs->type == EXPR_FUNCTION
        && rhs->data.function.head->type == EXPR_SYMBOL
        && rhs->data.function.head->data.symbol.name == SYM_Abs
        && rhs->data.function.arg_count == 1) {
        abs_side = rhs; zero_side = lhs;
    }
    if (!abs_side) return NULL;
    if (zero_side->type != EXPR_INTEGER || zero_side->data.integer != 0)
        return NULL;
    Expr* u = abs_side->data.function.args[0];
    return expr_new_function(expr_new_symbol(SYM_Equal),
        (Expr*[]){ expr_copy(u), expr_new_integer(0) }, 2);
}

/* ------------------------------------------------------------------ *
 *  Builtin entry.                                                     *
 * ------------------------------------------------------------------ */

/* True unless some Equal in `eqn` back-substitutes, under the solution
 * rule-list `sol`, to a residual that PossibleZeroQ proves non-zero
 * (zero_test_decide == ZERO_TEST_FALSE).  And / List systems are
 * descended into.  Undecidable residuals (Root[], free parameters,
 * ConditionalExpression) are ZERO_TEST_UNKNOWN and therefore kept --
 * matching Mathematica's "verify only when you can" policy. */
static bool solution_verifies(const Expr* eqn, Expr* sol) {
    if (!eqn || eqn->type != EXPR_FUNCTION
        || eqn->data.function.head->type != EXPR_SYMBOL) {
        return true;
    }
    const char* h = eqn->data.function.head->data.symbol.name;
    if (h == SYM_And || h == SYM_List) {
        for (size_t i = 0; i < eqn->data.function.arg_count; i++)
            if (!solution_verifies(eqn->data.function.args[i], sol)) return false;
        return true;
    }
    if (h == SYM_Equal && eqn->data.function.arg_count == 2) {
        Expr* lhs = eqn->data.function.args[0];
        Expr* rhs = eqn->data.function.args[1];
        Expr* residual = eval_and_free(expr_new_function(
            expr_new_symbol(SYM_Plus),
            (Expr*[]){
                expr_copy(lhs),
                expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy(rhs) }, 2)
            }, 2));
        Expr* subbed = eval_and_free(internal_replace_all(
            (Expr*[]){ residual, expr_copy(sol) }, 2));
        ZeroTestResult zt = zero_test_decide(subbed);
        expr_free(subbed);
        return zt != ZERO_TEST_FALSE;
    }
    return true;  /* non-equation operand (e.g. True): trivially satisfied */
}

/* VerifySolutions -> True: drop every solution rule-list in `out` whose
 * back-substitution into `equation` is decidably non-zero.  `out` is
 * List[List[Rule...], ...]; takes ownership and returns the filtered
 * List.  `equation` is borrowed (the substituted / rationalised form
 * seen by the dispatch). */
static Expr* verify_solutions_filter(Expr* out, const Expr* equation) {
    if (!out || out->type != EXPR_FUNCTION
        || out->data.function.head->type != EXPR_SYMBOL
        || out->data.function.head->data.symbol.name != SYM_List) {
        return out;
    }
    size_t n = out->data.function.arg_count;
    Expr** kept = n ? (Expr**)malloc(sizeof(Expr*) * n) : NULL;
    size_t nkept = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* sol = out->data.function.args[i];
        if (solution_verifies(equation, sol)) {
            kept[nkept++] = sol;
        } else {
            expr_free(sol);
        }
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), kept, nkept);
    free(kept);
    /* Detach the moved args so freeing the old wrapper does not touch
     * them (kept args now belong to `result`; dropped ones are freed). */
    out->data.function.arg_count = 0;
    expr_free(out);
    return result;
}

/* Read a *concrete* numeric leaf (Integer / Real / BigInt / Rational / MPFR)
 * as a double.  Returns false for symbolic / non-numeric forms.  Used only
 * to inspect the imaginary part of a numericalized Complex[re, im]. */
static bool solve_concrete_double(const Expr* e, double* out) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;   return true;
        case EXPR_REAL:    *out = e->data.real;              return true;
        case EXPR_BIGINT:  *out = mpz_get_d(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        default: break;
    }
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2) {
        double n, d;
        if (solve_concrete_double(e->data.function.args[0], &n)
            && solve_concrete_double(e->data.function.args[1], &d) && d != 0.0) {
            *out = n / d;
            return true;
        }
    }
    return false;
}

/* True iff `val` numericalizes to a Complex number with a concrete,
 * non-negligible imaginary part -- i.e. `val` is *provably* non-real.  A
 * Root[] object (companion-matrix + Sturm + Newton) numericalizes to a real
 * MPFR/Real for a real root and to Complex[re, im] for a complex one, so this
 * distinguishes them; likewise for closed-form radical values and any
 * arithmetic expression over them (e.g. a system's x-component).  Values that
 * do NOT reduce to a concrete Complex -- ordinary reals, or symbolic /
 * parametric residues like Sqrt[a] and un-numericalizable Root objects -- are
 * not provably non-real and return false, so they are kept.  `val` is
 * borrowed. */
static bool value_is_provably_nonreal(Expr* val) {
    Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
        (Expr*[]){ expr_copy(val) }, 1));
    bool nonreal = false;
    if (nv && nv->type == EXPR_FUNCTION
        && nv->data.function.head->type == EXPR_SYMBOL
        && nv->data.function.head->data.symbol.name == SYM_Complex
        && nv->data.function.arg_count == 2) {
        double im;
        if (solve_concrete_double(nv->data.function.args[1], &im)
            && fabs(im) > 1e-9) {
            nonreal = true;
        }
    }
    expr_free(nv);
    return nonreal;
}

/* Reals-domain reality filter.  Drops every solution rule-list in `out` that
 * binds any variable to a *provably* non-real value.  `out` is
 * List[List[Rule...], ...] -- one Rule per variable, several for a system --
 * so the whole tuple is dropped when any component is complex.  Takes
 * ownership and returns the filtered List; mirrors verify_solutions_filter's
 * alloc / detach / free shape.  Conservative by construction (see
 * value_is_provably_nonreal): symbolic and parametric real answers survive. */
static Expr* filter_reals_solutions(Expr* out) {
    if (!out || out->type != EXPR_FUNCTION
        || out->data.function.head->type != EXPR_SYMBOL
        || out->data.function.head->data.symbol.name != SYM_List) {
        return out;
    }
    size_t n = out->data.function.arg_count;
    Expr** kept = n ? (Expr**)malloc(sizeof(Expr*) * n) : NULL;
    size_t nkept = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* sol = out->data.function.args[i];
        bool nonreal = false;
        if (sol->type == EXPR_FUNCTION
            && sol->data.function.head->type == EXPR_SYMBOL
            && sol->data.function.head->data.symbol.name == SYM_List) {
            for (size_t j = 0; j < sol->data.function.arg_count && !nonreal; j++) {
                Expr* rule = sol->data.function.args[j];
                if (rule->type == EXPR_FUNCTION
                    && rule->data.function.head->type == EXPR_SYMBOL
                    && (rule->data.function.head->data.symbol.name == SYM_Rule
                        || rule->data.function.head->data.symbol.name
                               == SYM_RuleDelayed)
                    && rule->data.function.arg_count == 2) {
                    if (value_is_provably_nonreal(rule->data.function.args[1]))
                        nonreal = true;
                }
            }
        }
        if (nonreal) {
            expr_free(sol);
        } else {
            kept[nkept++] = sol;
        }
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), kept, nkept);
    free(kept);
    out->data.function.arg_count = 0;
    expr_free(out);
    return result;
}

/* Element[vars, Reals] over a statement whose function values may be
 * non-real: the Complexes answer `out` (consumed) restricted to the
 * solutions whose every value is real.  Families a + b C[k] are first
 * collapsed to their real members (Reduce's collapse); a value whose reality
 * is undecided (a symbolic parameter) leaves the whole call unevaluated
 * (NULL), never a guess. */
static bool mentions_integer_family(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Element) && e->data.function.arg_count == 2
        && e->data.function.args[1]->type == EXPR_SYMBOL
        && e->data.function.args[1]->data.symbol.name == SYM_Integers) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_integer_family(e->data.function.args[i])) return true;
    return false;
}

static Expr* element_reals_filter(Expr* out) {
    if (!out || !head_is(out, SYM_List)) { expr_free(out); return NULL; }
    if (mentions_integer_family(out)) {
        Expr* coll = reduce_collapse_reals_assuming(expr_copy(out), true, NULL);
        expr_free(out);
        if (!coll || !head_is(coll, SYM_List)) { expr_free(coll); return NULL; }
        out = coll;
    }
    size_t n = out->data.function.arg_count;
    Expr** kept = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nk = 0;
    bool undecided = false;
    for (size_t i = 0; i < n && !undecided; i++) {
        const Expr* sol = out->data.function.args[i];
        bool real = true;
        for (size_t j = 0; head_is(sol, SYM_List) && j < sol->data.function.arg_count
                           && real && !undecided; j++) {
            const Expr* rule = sol->data.function.args[j];
            if (!head_is(rule, SYM_Rule) || rule->data.function.arg_count != 2) continue;
            Expr* v = rule->data.function.args[1];
            Expr* im = eval_and_free(expr_new_function(expr_new_symbol(SYM_Im),
                                                       (Expr*[]){ expr_copy(v) }, 1));
            Expr* z = eval_and_free(expr_new_function(expr_new_symbol(SYM_PossibleZeroQ),
                                                      (Expr*[]){ expr_copy(im) }, 1));
            if (z && z->type == EXPR_SYMBOL && z->data.symbol.name == SYM_True) {
                /* real */
            } else if (value_is_provably_nonreal(v)) {
                real = false;
            } else {
                undecided = true;
            }
            expr_free(im); expr_free(z);
        }
        if (real && !undecided) kept[nk++] = expr_copy((Expr*)sol);
    }
    expr_free(out);
    if (undecided) {
        for (size_t i = 0; i < nk; i++) expr_free(kept[i]);
        free(kept);
        return NULL;
    }
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), kept, nk);
    free(kept);
    return r;
}

/* True iff `val` is provably NOT an integer: a concrete numeric value that
 * does not sit on an integer.  Symbolic / parametric values (free variables,
 * ConditionalExpression, un-numericalizable Root objects) are not provably
 * non-integer and return false, so they survive -- matching the conservative
 * "only drop what you can decide" policy of the reals filter.  `val` is
 * borrowed. */
static bool value_is_provably_non_integer(Expr* val) {
    if (!val) return false;
    if (val->type == EXPR_INTEGER || val->type == EXPR_BIGINT) return false;
    Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
        (Expr*[]){ expr_copy(val) }, 1));
    bool nonint = false;
    if (nv && nv->type == EXPR_FUNCTION
        && nv->data.function.head->type == EXPR_SYMBOL
        && nv->data.function.head->data.symbol.name == SYM_Complex
        && nv->data.function.arg_count == 2) {
        double im;
        if (solve_concrete_double(nv->data.function.args[1], &im) && fabs(im) > 1e-9)
            nonint = true;                     /* non-real -> non-integer */
    } else {
        double d;
        if (solve_concrete_double(nv, &d)) {
            double r = (d < 0) ? -floor(-d + 0.5) : floor(d + 0.5);
            if (fabs(d - r) > 1e-9) nonint = true;
        }
    }
    expr_free(nv);
    return nonint;
}

/* Integers-domain restriction: drop every solution tuple that binds any
 * variable to a provably-non-integer value.  Mirrors the alloc / detach /
 * free shape of filter_reals_solutions.  Takes ownership of `out`. */
static Expr* filter_integers_solutions(Expr* out) {
    if (!out || out->type != EXPR_FUNCTION
        || out->data.function.head->type != EXPR_SYMBOL
        || out->data.function.head->data.symbol.name != SYM_List) {
        return out;
    }
    size_t n = out->data.function.arg_count;
    Expr** kept = n ? (Expr**)malloc(sizeof(Expr*) * n) : NULL;
    size_t nkept = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* sol = out->data.function.args[i];
        bool bad = false;
        if (sol->type == EXPR_FUNCTION
            && sol->data.function.head->type == EXPR_SYMBOL
            && sol->data.function.head->data.symbol.name == SYM_List) {
            for (size_t j = 0; j < sol->data.function.arg_count && !bad; j++) {
                Expr* rule = sol->data.function.args[j];
                if (rule->type == EXPR_FUNCTION
                    && rule->data.function.head->type == EXPR_SYMBOL
                    && (rule->data.function.head->data.symbol.name == SYM_Rule
                        || rule->data.function.head->data.symbol.name == SYM_RuleDelayed)
                    && rule->data.function.arg_count == 2) {
                    if (value_is_provably_non_integer(rule->data.function.args[1]))
                        bad = true;
                }
            }
        }
        if (bad) expr_free(sol); else kept[nkept++] = sol;
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), kept, nkept);
    free(kept);
    out->data.function.arg_count = 0;
    expr_free(out);
    return result;
}

/* Does the interned symbol name `sym` occur anywhere in `e`? */
static bool expr_mentions_symbol(const Expr* e, const char* sym) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == sym;
    if (e->type != EXPR_FUNCTION) return false;
    if (expr_mentions_symbol(e->data.function.head, sym)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_mentions_symbol(e->data.function.args[i], sym)) return true;
    return false;
}

/* True iff `eq` is a lone `Equal` (not a conjunction / list / system) that
 * mentions at least two of the solve variables -- i.e. a positive-dimensional
 * curve/surface.  Its integer points are the exclusive province of the
 * `solveint` pre-pass; once that has declined, the Complexes-oriented
 * parametric dispatch (try_single_eq_multivar / the poly specialist over
 * Integers) can only fabricate a spurious `{}` -- e.g. y^2 == x^3 - 2 or
 * y == x^2 -- because the closed-form root is not integer-valued for the
 * symbolic parameter.  This predicate lets the caller convert that `{}` into
 * an unevaluated Solve (safe: an unbounded curve has no finite integer
 * enumeration we could offer here anyway). */
static bool is_single_multivar_equation(const Expr* eq, const Expr* vars) {
    if (!eq || eq->type != EXPR_FUNCTION
        || eq->data.function.head->type != EXPR_SYMBOL
        || eq->data.function.head->data.symbol.name != SYM_Equal
        || eq->data.function.arg_count != 2) return false;
    if (!vars || vars->type != EXPR_FUNCTION
        || vars->data.function.head->type != EXPR_SYMBOL
        || vars->data.function.head->data.symbol.name != SYM_List) return false;
    int mentioned = 0;
    for (size_t i = 0; i < vars->data.function.arg_count; i++) {
        Expr* v = vars->data.function.args[i];
        if (v->type == EXPR_SYMBOL
            && expr_mentions_symbol(eq, v->data.symbol.name)) mentioned++;
    }
    return mentioned >= 2;
}

/* True iff `e` mentions any of the solve variables in `vars` (a bare symbol
 * or a List of symbols).  Borrowed. */
static bool mentions_any_solve_var(const Expr* e, const Expr* vars) {
    if (!e || !vars) return false;
    if (vars->type == EXPR_SYMBOL)
        return expr_mentions_symbol(e, vars->data.symbol.name);
    if (vars->type == EXPR_FUNCTION
        && vars->data.function.head->type == EXPR_SYMBOL
        && vars->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < vars->data.function.arg_count; i++) {
            Expr* v = vars->data.function.args[i];
            if (v && v->type == EXPR_SYMBOL
                && expr_mentions_symbol(e, v->data.symbol.name)) return true;
        }
    }
    return false;
}

/* True iff the Solve result `out` (a List of solution branches, each a List
 * of Rule[var, rhs]) binds some variable to an expression that still mentions
 * a solve variable -- the signature of a positive-dimensional / parametric
 * answer (the `Solve::svars` case, e.g. {{y -> (4 + 2 x)/5, z -> ...}} for an
 * underdetermined linear system, or {{y -> Sqrt[x^3 - 2]}} for a lone curve).
 *
 * Over the Integers this distinguishes a genuine empty set -- every concrete
 * branch failed the integer test, a real proof of no solution (e.g. x + y ==
 * 2 && x - y == 1 -> {3/2, 1/2} -> {}) -- from a parametric family the integer
 * filter merely could not represent, which must NOT collapse to a spurious
 * `{}` (an underdetermined system has integer points; leaving Solve
 * unevaluated is the honest answer until the HNF path expresses them). */
static bool solution_set_is_parametric(const Expr* out, const Expr* vars) {
    if (!out || out->type != EXPR_FUNCTION
        || out->data.function.head->type != EXPR_SYMBOL
        || out->data.function.head->data.symbol.name != SYM_List) return false;
    for (size_t b = 0; b < out->data.function.arg_count; b++) {
        Expr* branch = out->data.function.args[b];
        if (!branch || branch->type != EXPR_FUNCTION
            || branch->data.function.head->type != EXPR_SYMBOL
            || branch->data.function.head->data.symbol.name != SYM_List) continue;
        for (size_t r = 0; r < branch->data.function.arg_count; r++) {
            Expr* rule = branch->data.function.args[r];
            if (rule && rule->type == EXPR_FUNCTION
                && rule->data.function.head->type == EXPR_SYMBOL
                && (rule->data.function.head->data.symbol.name == SYM_Rule
                    || rule->data.function.head->data.symbol.name == SYM_RuleDelayed)
                && rule->data.function.arg_count == 2
                && mentions_any_solve_var(rule->data.function.args[1], vars))
                return true;
        }
    }
    return false;
}

/* Single equation in >= 2 variables: solve for the earliest-listed
 * variable the equation is polynomial in, treating the other variables
 * as symbolic parameters.  Mathematica's Solve returns explicit rules
 * for these -- {{x -> 1/y}} for x y == 1, {{x -> -Sqrt[1-y^2]}, {x ->
 * Sqrt[1-y^2]}} for x^2 + y^2 == 1 -- NOT a Reduce-style case split, so
 * this stays firmly on the explicit-rules side of the Solve/Reduce line.
 * Returns the solution List, or NULL to defer to the nonlinear-system
 * specialist (which emits Solve::nsdim for genuinely positive-
 * dimensional systems it cannot express as rules for one variable).
 * All arguments are borrowed. */
static Expr* single_eq_product_split(const Expr* equation, const Expr* vars_list,
                                     const Expr* dom);

static Expr* try_single_eq_multivar(Expr* equation, Expr* vars_list,
                                    Expr* dom, const SolvePolyOpts* polyopts) {
    if (!equation || equation->type != EXPR_FUNCTION
        || equation->data.function.head->type != EXPR_SYMBOL
        || equation->data.function.head->data.symbol.name != SYM_Equal
        || equation->data.function.arg_count != 2) {
        return NULL;
    }
    if (!vars_list || vars_list->type != EXPR_FUNCTION
        || vars_list->data.function.head->type != EXPR_SYMBOL
        || vars_list->data.function.head->data.symbol.name != SYM_List
        || vars_list->data.function.arg_count < 2) {
        return NULL;
    }
    /* A polynomial that factors into several factors in the variables
     * vanishes where any one of them does: x y == 0 is x == 0 or y == 0.
     * Solved for the first variable alone it lost every component on which
     * that variable's coefficient vanishes (Solve[x y == 0, {x, y}] was
     * {{x -> 0}}, and Solve[x y == 0 && x != 0, {x, y}] then {}). */
    {
        Expr* sp = single_eq_product_split(equation, vars_list, dom);
        if (sp) return sp;
    }
    for (size_t i = 0; i < vars_list->data.function.arg_count; i++) {
        Expr* v = vars_list->data.function.args[i];
        if (v->type != EXPR_SYMBOL) continue;
        if (!expr_mentions_symbol(equation, v->data.symbol.name)) continue;
        Expr* sol = solvepoly_solve_polynomial_equality(
            equation, v, dom, polyopts);
        if (sol) return sol;
    }
    return NULL;
}

/* ---- Transcendental systems by elimination ---------------------------- *
 *
 * The system specialists are algebraic: solvelinsys wants affine equations,
 * solvenlsys polynomial ones (it declines anything else -- see
 * nl_is_poly_in_vars).  A system in which some equation carries a variable
 * inside a transcendental or radical kernel -- {Y1 == x k1, Y2 == Log[x + k2]},
 * the characteristic curves DSolve inverts for its constants -- reaches neither
 * and is answered here by elimination: pick an equation the single-equation
 * Solve inverts for one variable, substitute each root into the rest, and
 * solve what remains with the FULL dispatcher (so a polynomial remainder still
 * gets the Gröbner specialist, and a transcendental one comes back here).  Each
 * level removes one variable, so the recursion terminates.
 *
 * Every value is the one the single-equation path gives: a root that comes
 * back as ConditionalExpression[v, c] keeps that form (v and c rewritten in
 * the parameters once the later variables are known), so
 * Solve[{a == Log[k2], b == k1}, {k1, k2}] is
 * {{k1 -> b, k2 -> ConditionalExpression[E^a, -Pi < Im[a] <= Pi]}}, the two
 * single-equation answers side by side.
 *
 * Correctness policy, as in solvenlsys: {} only on proof.  A root set {} for
 * an equation in ONE remaining variable is the single-equation Solve's own
 * proof that the equation -- hence the system -- has no solution; an equation
 * left with no variable must evaluate to False, or be a numeric constant the
 * zero test proves nonzero.  Anything undecided (a parameter condition such as
 * Log[a] == b, a remainder some specialist declines, a variable no equation
 * determines) declines the whole system: Solve stays unevaluated. */

#define ELIM_MAX_BRANCHES 256

static bool elim_mentions_var(const Expr* e, Expr* const* vs, size_t nv) {
    for (size_t i = 0; i < nv; i++)
        if (expr_mentions_symbol(e, vs[i]->data.symbol.name)) return true;
    return false;
}

static size_t elim_count_vars(const Expr* e, Expr* const* vs, size_t nv) {
    size_t c = 0;
    for (size_t i = 0; i < nv; i++)
        if (expr_mentions_symbol(e, vs[i]->data.symbol.name)) c++;
    return c;
}

/* True iff some variable of `vs` sits inside a non-rational kernel of `e`: any
 * head other than the rational operations (Plus, Times, an integer Power) and
 * the system connectives (List, And, Equal).  E^k, Log[k], Sqrt[k], Sin[k] all
 * qualify; x^2 k1 and 1/(k1 + k2) do not. */
static bool elim_var_in_kernel(const Expr* e, Expr* const* vs, size_t nv) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return elim_mentions_var(e, vs, nv);
    const char* h = e->data.function.head->data.symbol.name;
    size_t na = e->data.function.arg_count;
    if (h == SYM_Plus || h == SYM_Times || h == SYM_List || h == SYM_And
        || h == SYM_Equal) {
        for (size_t i = 0; i < na; i++)
            if (elim_var_in_kernel(e->data.function.args[i], vs, nv)) return true;
        return false;
    }
    if (h == SYM_Power && na == 2
        && (e->data.function.args[1]->type == EXPR_INTEGER
            || e->data.function.args[1]->type == EXPR_BIGINT))
        return elim_var_in_kernel(e->data.function.args[0], vs, nv);
    return elim_mentions_var(e, vs, nv);
}

/* True iff `e` names a free symbol (a parameter): one that is not a numeric
 * constant.  A residual free of them is a number the zero test can decide. */
static bool elim_has_free_symbol(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        return !(is_real_constant_symbol(nm) || nm == SYM_I || nm == SYM_Infinity
                 || nm == SYM_ComplexInfinity || nm == SYM_Indeterminate);
    }
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (elim_has_free_symbol(e->data.function.args[i])) return true;
    return false;
}

/* Decide an (evaluated) equation that no longer mentions a variable:
 * 1 = holds, 0 = provably fails, -1 = undecided (decline). */
static int elim_decide(const Expr* eq) {
    if (eq->type == EXPR_SYMBOL) {
        if (eq->data.symbol.name == SYM_True) return 1;
        if (eq->data.symbol.name == SYM_False) return 0;
        return -1;
    }
    if (!head_is(eq, SYM_Equal) || eq->data.function.arg_count != 2) return -1;
    Expr* diff = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy(eq->data.function.args[0]),
                   expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_new_integer(-1),
                                  expr_copy(eq->data.function.args[1]) }, 2) }, 2));
    ZeroTestResult z = zero_test_decide(diff);
    int r = -1;
    if (z == ZERO_TEST_TRUE) r = 1;
    /* A parameter-dependent residual (Log[a] - b) is a CONDITION on the
     * parameters, not a contradiction: only a numeric one may be refuted. */
    else if (z == ZERO_TEST_FALSE && !elim_has_free_symbol(diff)) r = 0;
    expr_free(diff);
    return r;
}

/* e /. rules, evaluated.  Borrows both. */
static Expr* elim_subst(const Expr* e, const Expr* rules) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ expr_copy((Expr*)e), expr_copy((Expr*)rules) }, 2));
}

/* Solve[eqs, vars, tail...], evaluated.  Consumes `eqs` and `vars`. */
static Expr* elim_call_solve(Expr* eqs, Expr* vars, Expr* const* tail, size_t ntail) {
    Expr** a = (Expr**)malloc(sizeof(Expr*) * (2 + ntail));
    a[0] = eqs; a[1] = vars;
    for (size_t i = 0; i < ntail; i++) a[2 + i] = expr_copy(tail[i]);
    Expr* call = expr_new_function(expr_new_symbol(SYM_Solve), a, 2 + ntail);
    free(a);
    return eval_and_free(call);
}

/* The Rule for `v` in `rules` (a List of Rule[sym, val]), or NULL. */
static Expr* elim_lookup_rule(const Expr* rules, const Expr* v) {
    for (size_t r = 0; r < rules->data.function.arg_count; r++) {
        Expr* rule = rules->data.function.args[r];
        if (expr_eq(rule->data.function.args[0], (Expr*)v)) return rule;
    }
    return NULL;
}

/* True iff `out` is a Solve answer -- a List of Lists of Rule[symbol, _] --
 * in which every branch assigns every variable of `vs`. */
static bool elim_answer_ok(const Expr* out, Expr* const* vs, size_t nv) {
    if (!head_is(out, SYM_List)) return false;
    for (size_t b = 0; b < out->data.function.arg_count; b++) {
        Expr* br = out->data.function.args[b];
        if (!head_is(br, SYM_List)) return false;
        for (size_t r = 0; r < br->data.function.arg_count; r++) {
            Expr* rule = br->data.function.args[r];
            if (!head_is(rule, SYM_Rule) || rule->data.function.arg_count != 2
                || rule->data.function.args[0]->type != EXPR_SYMBOL) return false;
        }
        for (size_t i = 0; i < nv; i++)
            if (!elim_lookup_rule(br, vs[i])) return false;
    }
    return true;
}

/* Split a solution value into its plain value and its condition (NULL when
 * there is none).  Both are returned owned. */
static void elim_split(const Expr* v, Expr** val, Expr** cond) {
    if (head_is(v, SYM_ConditionalExpression) && v->data.function.arg_count == 2) {
        *val = expr_copy(v->data.function.args[0]);
        *cond = expr_copy(v->data.function.args[1]);
    } else {
        *val = expr_copy((Expr*)v);
        *cond = NULL;
    }
}

/* ---- Pivot choice ------------------------------------------------------ *
 *
 * The answer must not depend on the order the equations or the variables were
 * written in, so the pivot is chosen by how hard it is to invert, not by
 * position (issue #254: {z == E^x + y, y == x + 1} pivoted on x inside E^x,
 * whose root family Log[z - y] + 2 I Pi C[1] leaves a remainder no solver
 * inverts, while the reversed order pivoted on the affine y and found
 * ProductLog).  A pivot (equation i, variable j) is ranked by
 *   1. pass: an equation in ONE variable first -- its {} is a proof -- then
 *      the variables of an equation in several;
 *   2. cost (elim_pivot_cost): the polynomial degree of the equation in the
 *      variable, so an affine occurrence (a unique root, rational in the rest)
 *      comes first; a variable in a denominator next; a variable inside a
 *      transcendental or radical kernel last;
 *   3. ties: canonical order of the equation, then of the variable, so two
 *      spellings of one system take the same pivot and give the same answer. */

typedef struct { size_t eq, var; int pass, cost; } ElimPivot;

#define ELIM_COST_RATIONAL 64
#define ELIM_COST_KERNEL   128

/* Polynomial degree of `e` in the symbol `v`, or -1 when `e` is not a
 * polynomial in v (v in a denominator, a fractional power, or a kernel). */
static long elim_poly_degree(const Expr* e, const char* v) {
    if (!expr_mentions_symbol(e, v)) return 0;
    if (e->type == EXPR_SYMBOL) return 1;          /* mentions v: is v */
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return -1;
    const char* h = e->data.function.head->data.symbol.name;
    size_t na = e->data.function.arg_count;
    if (h == SYM_Plus || h == SYM_Equal) {
        long d = 0;
        for (size_t k = 0; k < na; k++) {
            long dk = elim_poly_degree(e->data.function.args[k], v);
            if (dk < 0) return -1;
            if (dk > d) d = dk;
        }
        return d;
    }
    if (h == SYM_Times) {
        long d = 0;
        for (size_t k = 0; k < na; k++) {
            long dk = elim_poly_degree(e->data.function.args[k], v);
            if (dk < 0) return -1;
            d += dk;
            if (d > ELIM_COST_RATIONAL) return ELIM_COST_RATIONAL;
        }
        return d;
    }
    if (h == SYM_Power && na == 2
        && e->data.function.args[1]->type == EXPR_INTEGER
        && e->data.function.args[1]->data.integer > 0) {
        long db = elim_poly_degree(e->data.function.args[0], v);
        if (db < 0) return -1;
        int64_t n = e->data.function.args[1]->data.integer;
        if (n >= ELIM_COST_RATIONAL || db * n >= ELIM_COST_RATIONAL)
            return ELIM_COST_RATIONAL;
        return db * (long)n;
    }
    return -1;
}

/* How hard `eq` is to invert for `v`: its degree in v when it is a polynomial
 * in v; ELIM_COST_RATIONAL when v enters only rationally (a denominator);
 * ELIM_COST_KERNEL when v sits inside a transcendental or radical kernel. */
static int elim_pivot_cost(const Expr* eq, const Expr* v) {
    long d = elim_poly_degree(eq, v->data.symbol.name);
    if (d > 0) return (int)(d < ELIM_COST_RATIONAL ? d : ELIM_COST_RATIONAL - 1);
    Expr* const one[1] = { (Expr*)v };
    return elim_var_in_kernel(eq, one, 1) ? ELIM_COST_KERNEL : ELIM_COST_RATIONAL;
}

/* True iff `eq` is affine in `v` with a nonzero NUMERIC coefficient
 * (y == x + 1, 2 y - Sin[x] == a): its one root holds for every value of the
 * other variables, unlike x y == 1's x -> 1/y (wrong at y = 0).  An empty
 * remainder behind such a pivot is therefore a proof that the system has no
 * solution, not merely a generic one. */
static bool elim_pivot_exact(const Expr* eq, const Expr* v) {
    if (elim_poly_degree(eq, v->data.symbol.name) != 1) return false;
    Expr* lhs = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy(eq->data.function.args[0]),
                   expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_new_integer(-1),
                                  expr_copy(eq->data.function.args[1]) }, 2) }, 2);
    Expr* coef = eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
        (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                       (Expr*[]){ lhs }, 1)),
                   expr_copy((Expr*)v) }, 2));
    bool ok = !elim_has_free_symbol(coef)
              && !head_is(coef, SYM_Coefficient)
              && zero_test_decide(coef) == ZERO_TEST_FALSE;
    expr_free(coef);
    return ok;
}

/* Strict "a ranks before b" (see the block comment above). */
static bool elim_pivot_before(const ElimPivot* a, const ElimPivot* b,
                              Expr* const* eqs, Expr* const* vs) {
    if (a->pass != b->pass) return a->pass < b->pass;
    if (a->cost != b->cost) return a->cost < b->cost;
    if (a->eq != b->eq) {
        int c = expr_compare(eqs[a->eq], eqs[b->eq]);
        if (c != 0) return c < 0;
    }
    if (a->var != b->var) {
        int c = expr_compare(vs[a->var], vs[b->var]);
        if (c != 0) return c < 0;
    }
    return false;
}

/* Solve the system `eqs` (evaluated equations, borrowed) for `vs` (symbols,
 * borrowed).  Returns an owned List of branches, each a List of Rule[v, value]
 * covering every variable of `vs` in that order; {} only on proof; NULL to
 * decline.  `tail` is the caller's domain/option arguments, forwarded to every
 * nested Solve so InverseFunctions, GeneratedParameters, a domain, ... apply
 * at every level. */
static Expr* solve_by_elimination(Expr* const* eqs, size_t neq,
                                  Expr* const* vs, size_t nv,
                                  Expr* const* tail, size_t ntail) {
    if (nv == 0) return NULL;
    for (size_t i = 0; i < neq; i++)
        if (!head_is(eqs[i], SYM_Equal) || eqs[i]->data.function.arg_count != 2)
            return NULL;

    /* Variable-free equations first: a refuted one is a proof of {}. */
    for (size_t i = 0; i < neq; i++) {
        if (elim_mentions_var(eqs[i], vs, nv)) continue;
        int d = elim_decide(eqs[i]);
        if (d == 0) return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        if (d < 0) return NULL;
    }

    /* Pivots (see elim_pivot_before): every (equation, variable) pair the
     * equation mentions, easiest first.  A pivot whose elimination declines
     * -- its roots do not substitute into a remainder the dispatcher can
     * solve -- hands over to the next one; only when every pivot declines
     * does the system. */
    size_t ncand = 0;
    ElimPivot* cand = (ElimPivot*)malloc(sizeof(ElimPivot) * (neq * nv > 0 ? neq * nv : 1));
    for (size_t i = 0; i < neq; i++) {
        size_t cnt = elim_count_vars(eqs[i], vs, nv);
        if (cnt == 0) continue;
        for (size_t j = 0; j < nv; j++) {
            if (!expr_mentions_symbol(eqs[i], vs[j]->data.symbol.name)) continue;
            ElimPivot pv;
            pv.eq = i; pv.var = j; pv.pass = cnt == 1 ? 0 : 1;
            pv.cost = elim_pivot_cost(eqs[i], vs[j]);
            size_t at = ncand;                   /* insertion sort: n is tiny */
            while (at > 0 && elim_pivot_before(&pv, &cand[at - 1], eqs, vs)) {
                cand[at] = cand[at - 1];
                at--;
            }
            cand[at] = pv;
            ncand++;
        }
    }

    for (size_t c = 0; c < ncand; c++) {
        size_t i = cand[c].eq, j = cand[c].var;
        int pass = cand[c].pass;
        Expr* v = vs[j];
        Expr* roots = elim_call_solve(expr_copy(eqs[i]), expr_copy(v),
                                      tail, ntail);
        if (!elim_answer_ok(roots, &vs[j], 1)) { expr_free(roots); continue; }
        if (roots->data.function.arg_count == 0) {
            if (pass == 0) { free(cand); return roots; }  /* proof: no root */
            expr_free(roots);
            continue;
        }

        /* The other variables. */
        Expr** rv = (Expr**)malloc(sizeof(Expr*) * nv);
        size_t nrv = 0;
        for (size_t k = 0; k < nv; k++) if (k != j) rv[nrv++] = vs[k];

        Expr** out = NULL; size_t nout = 0, cap = 0;
        bool declined = false;
        for (size_t r = 0; r < roots->data.function.arg_count && !declined; r++) {
            Expr* vval; Expr* vcond;
            elim_split(elim_lookup_rule(roots->data.function.args[r], v)
                           ->data.function.args[1], &vval, &vcond);
            Expr* vrule = expr_new_function(expr_new_symbol(SYM_Rule),
                              (Expr*[]){ expr_copy(v), expr_copy(vval) }, 2);

            /* Substitute into the other equations; settle the ones
             * left without a variable. */
            Expr** rest = (Expr**)malloc(sizeof(Expr*) * neq);
            size_t nrest = 0;
            bool refuted = false;
            for (size_t k = 0; k < neq && !declined && !refuted; k++) {
                if (k == i) continue;
                Expr* s = elim_subst(eqs[k], vrule);
                if (nrv > 0 && elim_mentions_var(s, rv, nrv)) {
                    rest[nrest++] = s;
                    continue;
                }
                int d = elim_decide(s);
                expr_free(s);
                if (d == 0) refuted = true;
                else if (d < 0) declined = true;
            }

            Expr* sub = NULL;            /* branches for rv */
            if (!declined && !refuted) {
                if (nrv == 0) {
                    Expr* none = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
                    sub = expr_new_function(expr_new_symbol(SYM_List),
                                            (Expr*[]){ none }, 1);
                } else if (nrest == 0) {
                    declined = true;     /* a variable nothing determines */
                } else {
                    Expr** ec = (Expr**)malloc(sizeof(Expr*) * nrest);
                    for (size_t k = 0; k < nrest; k++) ec[k] = expr_copy(rest[k]);
                    Expr** vc = (Expr**)malloc(sizeof(Expr*) * nrv);
                    for (size_t k = 0; k < nrv; k++) vc[k] = expr_copy(rv[k]);
                    sub = elim_call_solve(
                        expr_new_function(expr_new_symbol(SYM_List), ec, nrest),
                        expr_new_function(expr_new_symbol(SYM_List), vc, nrv),
                        tail, ntail);
                    free(ec); free(vc);
                    if (!elim_answer_ok(sub, rv, nrv)) {
                        expr_free(sub); sub = NULL; declined = true;
                    }
                }
            }
            for (size_t k = 0; k < nrest; k++) expr_free(rest[k]);
            free(rest);

            /* Compose: v's value and condition, rewritten in the
             * parameters through each branch of the remainder. */
            for (size_t b = 0; sub && b < sub->data.function.arg_count && !declined; b++) {
                Expr* br = sub->data.function.args[b];
                Expr** plain = (Expr**)malloc(sizeof(Expr*) * (nrv ? nrv : 1));
                for (size_t k = 0; k < nrv; k++) {
                    Expr* pv; Expr* pc;
                    elim_split(elim_lookup_rule(br, rv[k])->data.function.args[1],
                               &pv, &pc);
                    if (pc) expr_free(pc);
                    plain[k] = expr_new_function(expr_new_symbol(SYM_Rule),
                                   (Expr*[]){ expr_copy(rv[k]), pv }, 2);
                }
                Expr* plist = expr_new_function(expr_new_symbol(SYM_List), plain, nrv);
                free(plain);
                Expr* value = elim_subst(vval, plist);
                if (vcond) {
                    Expr* fc = elim_subst(vcond, plist);
                    value = eval_and_free(expr_new_function(
                        expr_new_symbol(SYM_ConditionalExpression),
                        (Expr*[]){ value, fc }, 2));
                }
                expr_free(plist);

                Expr** rules = (Expr**)malloc(sizeof(Expr*) * nv);
                for (size_t k = 0; k < nv; k++) {
                    rules[k] = (k == j)
                        ? expr_new_function(expr_new_symbol(SYM_Rule),
                              (Expr*[]){ expr_copy(vs[k]), expr_copy(value) }, 2)
                        : expr_copy(elim_lookup_rule(br, vs[k]));
                }
                expr_free(value);
                Expr* tuple = expr_new_function(expr_new_symbol(SYM_List), rules, nv);
                free(rules);
                bool dup = false;
                for (size_t q = 0; q < nout && !dup; q++) dup = expr_eq(out[q], tuple);
                if (dup) { expr_free(tuple); continue; }
                if (nout >= ELIM_MAX_BRANCHES) { expr_free(tuple); declined = true; break; }
                if (nout == cap) {
                    cap = cap ? cap * 2 : 4;
                    out = (Expr**)realloc(out, sizeof(Expr*) * cap);
                }
                out[nout++] = tuple;
            }
            if (sub) expr_free(sub);
            expr_free(vrule);
            expr_free(vval);
            if (vcond) expr_free(vcond);
        }
        free(rv);
        expr_free(roots);
        /* An empty set read off a multi-variable pivot is only generic
         * (its roots hold for generic values of the other variables),
         * so it is no proof -- unless the pivot is affine with a numeric
         * coefficient, whose root is exact: decline otherwise. */
        if (declined
            || (pass == 1 && nout == 0 && !elim_pivot_exact(eqs[i], v))) {
            for (size_t q = 0; q < nout; q++) expr_free(out[q]);
            free(out);
            continue;                    /* try the next pivot */
        }
        Expr* res = expr_new_function(expr_new_symbol(SYM_List), out, nout);
        free(out);
        free(cand);
        return res;
    }
    free(cand);
    return NULL;
}

/* Copy of `e` with every generated parameter head[k] (positive integer k)
 * replaced by the placeholder symbol Solve`Private`param$k (`hide`), or the
 * placeholders mapped back to head[k] (`!hide`). */
static Expr* shield_params(const Expr* e, const char* head, bool hide) {
    static const char prefix[] = "Solve`Private`param$";
    if (!e) return NULL;
    if (hide && e->type == EXPR_FUNCTION && e->data.function.arg_count == 1
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == head
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[0]->data.integer > 0) {
        char name[64];
        snprintf(name, sizeof name, "%s%lld", prefix,
                 (long long)e->data.function.args[0]->data.integer);
        return expr_new_symbol(name);
    }
    if (!hide && e->type == EXPR_SYMBOL
        && strncmp(e->data.symbol.name, prefix, sizeof prefix - 1) == 0) {
        long long k = atoll(e->data.symbol.name + sizeof prefix - 1);
        return expr_new_function(expr_new_symbol(head),
                                 (Expr*[]){ expr_new_integer((int64_t)k) }, 1);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = shield_params(e->data.function.args[i], head, hide);
    Expr* out = expr_new_function(shield_params(e->data.function.head, head, hide), args, n);
    free(args);
    return out;
}


/* Solve#6: Solve::ifun is reported once per top-level Solve call.  The
 * inverse-function solver makes a fresh context for every sub-equation
 * (E^x == 1 and E^x == 2 of a quadratic in E^x), and each context's own
 * one-shot fired again.  g_solve_depth (a TimeConstrained unwind counter) is
 * the nesting depth of builtin_solve; the flag resets on entry at depth 0. */
static int  g_solve_depth = 0;
static bool g_solve_ifun_fired = false;

bool solve_in_progress(void) { return g_solve_depth > 0; }

/* Every point where Solve takes a principal branch (where Solve::ifun is due)
 * bumps this counter, whether or not the message is then printed: NSolve
 * snapshots it around its internal Solve to learn whether Solve's answer is
 * complete, with the message itself held back (mth_msg_ifun_suppress_push). */
static unsigned long g_solve_ifun_events = 0;
void solve_ifun_note_incomplete(void) { g_solve_ifun_events++; }
unsigned long solve_ifun_incomplete_count(void) { return g_solve_ifun_events; }

bool solve_ifun_claim(void) {
    if (g_solve_depth == 0) return true;      /* not under Solve: no shared scope */
    if (g_solve_ifun_fired) return false;
    g_solve_ifun_fired = true;
    return true;
}

static Expr* builtin_solve_impl(Expr* res);

/* True for a relation conjunct (Less/.../Unequal/Inequality). */
static bool is_relation_conjunct(const Expr* e) {
    return head_is(e, SYM_Less) || head_is(e, SYM_LessEqual) || head_is(e, SYM_Greater)
        || head_is(e, SYM_GreaterEqual) || head_is(e, SYM_Unequal)
        || head_is(e, SYM_Inequality);
}

/* Inspect the original shape before the single-variable dispatch strips
 * singleton lists. In particular, {{eq, cond}} is not a flat system. */
static bool is_mixed_relation_list(const Expr* e) {
    if (!head_is(e, SYM_List)) return false;
    bool equation = false, condition = false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* item = e->data.function.args[i];
        if (head_is(item, SYM_Equal)) equation = true;
        else if (is_relation_conjunct(item)) condition = true;
        else return false;
    }
    return equation && condition;
}

/* x0 + N C[k] (N a nonzero integer, x0 an integer) inside
 * ConditionalExpression[_, Element[C[k], Integers]]: sets *x0 / *n (borrowed
 * evaluation results, owned by the caller) and returns true. */
static bool int_family_parts(const Expr* v, Expr** x0, Expr** n) {
    if (!head_is(v, SYM_ConditionalExpression) || v->data.function.arg_count != 2) return false;
    const Expr* c = v->data.function.args[1];
    if (!head_is(c, SYM_Element) || c->data.function.arg_count != 2
        || !head_is(c->data.function.args[0], SYM_C)) return false;
    const Expr* ck = c->data.function.args[0];
    const Expr* body = v->data.function.args[0];
    Expr* a = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ expr_copy((Expr*)body),
                   expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_copy((Expr*)ck), expr_new_integer(0) }, 2) }, 2));
    Expr* p = eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
        (Expr*[]){ expr_copy((Expr*)body), expr_copy((Expr*)ck) }, 2));
    if ((a->type == EXPR_INTEGER) && p->type == EXPR_INTEGER && p->data.integer != 0) {
        *x0 = a; *n = p;
        return true;
    }
    expr_free(a); expr_free(p);
    return false;
}

/* ---- Zero products and principal inverses ------------------------------ */

/* Nesting depth of a zero-product split over the Complexes.  While it is
 * positive a transcendental factor is solved by its PRINCIPAL inverse values
 * (the reference: y Cos[y^2] == 0 gives y^2 == +-Pi/2, not the families). */
static int g_solve_principal = 0;

static Expr* sv_fn1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}
static Expr* sv_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
static Expr* sv_neg(Expr* a) { return sv_fn2(SYM_Times, expr_new_integer(-1), a); }

static bool sv_is_true(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* lhs - rhs of an Equal (owned, evaluated), or NULL. */
static Expr* sv_residual(const Expr* eq) {
    if (!head_is(eq, SYM_Equal) || eq->data.function.arg_count != 2) return NULL;
    return eval_and_free(sv_fn2(SYM_Plus, expr_copy(eq->data.function.args[0]),
                                sv_neg(expr_copy(eq->data.function.args[1]))));
}

/* Is `e` a polynomial in every solve variable of `vars`? */
static bool sv_polynomial(const Expr* e, const Expr* vars) {
    Expr* q = eval_and_free(sv_fn2(SYM_PolynomialQ, expr_copy((Expr*)e), expr_copy((Expr*)vars)));
    bool p = sv_is_true(q);
    expr_free(q);
    return p;
}

/* The principal inverse values of head h at c: the values u with h[u] == c
 * the reference's inverse-function answer takes, one per principal branch
 * (an even function contributes +-), or NULL when h has none here. */
static Expr* principal_inverse_values(const char* h, const Expr* c) {
    const char* inv = NULL;
    bool even = false;
    if (h == SYM_Sin) inv = SYM_ArcSin;
    else if (h == SYM_Cos) { inv = SYM_ArcCos; even = true; }
    else if (h == SYM_Tan) inv = SYM_ArcTan;
    else if (h == SYM_Cot) inv = SYM_ArcCot;
    else if (h == SYM_Sec) { inv = SYM_ArcSec; even = true; }
    else if (h == SYM_Csc) inv = SYM_ArcCsc;
    else if (h == SYM_Sinh) inv = SYM_ArcSinh;
    else if (h == SYM_Cosh) { inv = SYM_ArcCosh; even = true; }
    else if (h == SYM_Tanh) inv = SYM_ArcTanh;
    else if (h == SYM_Coth) inv = SYM_ArcCoth;
    else if (h == SYM_Sech) { inv = SYM_ArcSech; even = true; }
    else if (h == SYM_Csch) inv = SYM_ArcCsch;
    else if (h == SYM_Exp) inv = SYM_Log;
    if (!inv) return NULL;
    if (h == SYM_Exp && c->type == EXPR_INTEGER && c->data.integer == 0)
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);   /* E^u != 0 */
    Expr* v = eval_and_free(sv_fn1(inv, expr_copy((Expr*)c)));
    if (!even) return sv_fn1(SYM_List, v);
    Expr* l = sv_fn2(SYM_List, eval_and_free(sv_neg(expr_copy(v))), v);
    return eval_and_free(sv_fn1(SYM_DeleteDuplicates, l));
}

/* Solve lhs == rhs in one variable by principal inverse values: the single
 * term a h[u] carrying the variable, with h periodic or Exp, gives
 * u == v for each principal value v of h at the isolated right side, and
 * each is solved in turn.  NULL when the equation is not of that shape. */
static Expr* solve_principal_single(const Expr* eq, const Expr* var) {
    Expr* r = sv_residual(eq);
    if (!r || sv_polynomial(r, var)) { expr_free(r); return NULL; }
    size_t n = head_is(r, SYM_Plus) ? r->data.function.arg_count : 1;
    Expr* t = NULL;
    Expr** rest = (Expr**)malloc(n * sizeof(Expr*));
    size_t nr = 0;
    bool ok = true;
    for (size_t i = 0; i < n; i++) {
        Expr* ti = head_is(r, SYM_Plus) ? r->data.function.args[i] : r;
        if (mentions_any_solve_var(ti, var)) { if (t) ok = false; t = ti; }
        else rest[nr++] = expr_copy(ti);
    }
    Expr* b = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), rest, nr));
    free(rest);
    Expr* out = NULL;
    Expr* a = NULL; const Expr* hterm = NULL;
    if (ok && t) {
        if (head_is(t, SYM_Times)) {
            size_t nf = t->data.function.arg_count, nv = 0;
            Expr** cs = (Expr**)malloc(nf * sizeof(Expr*));
            size_t nc = 0;
            for (size_t i = 0; i < nf; i++) {
                if (mentions_any_solve_var(t->data.function.args[i], var)) { nv++; hterm = t->data.function.args[i]; }
                else cs[nc++] = expr_copy(t->data.function.args[i]);
            }
            a = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), cs, nc));
            free(cs);
            if (nv != 1) ok = false;
        } else {
            hterm = t;
            a = expr_new_integer(1);
        }
    }
    const char* h = NULL;
    Expr* u = NULL;
    if (ok && hterm && hterm->type == EXPR_FUNCTION && hterm->data.function.head->type == EXPR_SYMBOL) {
        if (head_is(hterm, SYM_Power) && hterm->data.function.arg_count == 2
            && !mentions_any_solve_var(hterm->data.function.args[0], var)) {
            const Expr* base = hterm->data.function.args[0];
            h = SYM_Exp;
            u = (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E)
              ? expr_copy(hterm->data.function.args[1])
              : eval_and_free(sv_fn2(SYM_Times, expr_copy(hterm->data.function.args[1]),
                                     sv_fn1(SYM_Log, expr_copy((Expr*)base))));
        } else if (hterm->data.function.arg_count == 1) {
            h = hterm->data.function.head->data.symbol.name;
            u = expr_copy(hterm->data.function.args[0]);
        }
    }
    Expr* vals = NULL;
    if (h && u) {
        Expr* c = eval_and_free(sv_fn2(SYM_Times, sv_neg(expr_copy(b)),
                                       sv_fn2(SYM_Power, expr_copy(a), expr_new_integer(-1))));
        vals = principal_inverse_values(h, c);
        expr_free(c);
    }
    if (vals) {
        Expr* agg = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        bool good = true;
        for (size_t i = 0; i < vals->data.function.arg_count && good; i++) {
            Expr* s = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), (Expr*[]){
                sv_fn2(SYM_Equal, expr_copy(u), expr_copy(vals->data.function.args[i])),
                expr_copy((Expr*)var) }, 2));
            if (!head_is(s, SYM_List)) { good = false; expr_free(s); break; }
            agg = eval_and_free(sv_fn2(SYM_Join, agg, s));
        }
        if (good) {
            out = eval_and_free(sv_fn1(SYM_Sort, eval_and_free(sv_fn1(SYM_DeleteDuplicates, agg))));
            solve_ifun_note_incomplete();
            if (!mth_msg_ifun_suppressed() && solve_ifun_claim())
                mth_message("Solve", "ifun",
                    "Inverse functions are being used by Solve, "
                    "so some solutions may not be found; "
                    "use Reduce for complete solution information.");
        } else {
            expr_free(agg);
        }
        expr_free(vals);
    }
    expr_free(u); expr_free(a); expr_free(b); expr_free(r);
    return out;
}

/* How a factor of a zero product contributes, for the solve variables:
 *   ZF_NONE   free of the variables (a nonzero constant factor);
 *   ZF_NEVER  never zero: b^u with a variable-free base;
 *   ZF_POLE   u^e with a numeric e < 0: a denominator, whose zeros must be
 *             excluded from the other factors' -- the rational-function
 *             path's business, so the split declines (x^2 - 1)/(x - 1);
 *   ZF_COND   u^e with a non-rational exponent (x^a, x^Pi, x^x): zero only
 *             conditionally (Re e > 0), which Solve's generic answer drops,
 *             as the reference does (x^a (2 - 3 x) == 0 gives x == 2/3);
 *   ZF_BASE   u^e with a positive rational e: zero exactly where u is;
 *   ZF_SOLVE  any other factor: solved as it stands. */
enum { ZF_NONE, ZF_NEVER, ZF_POLE, ZF_COND, ZF_BASE, ZF_SOLVE };

static int zero_factor_kind(const Expr* f, const Expr* vars) {
    if (!mentions_any_solve_var(f, vars)) return ZF_NONE;
    if (head_is(f, SYM_Power) && f->data.function.arg_count == 2) {
        const Expr* b = f->data.function.args[0];
        const Expr* e = f->data.function.args[1];
        if (!mentions_any_solve_var(b, vars)) return ZF_NEVER;
        if (e->type == EXPR_INTEGER) return e->data.integer > 0 ? ZF_BASE : ZF_POLE;
        if (head_is(e, SYM_Rational) && e->data.function.arg_count == 2
            && e->data.function.args[0]->type == EXPR_INTEGER)
            return e->data.function.args[0]->data.integer > 0 ? ZF_BASE : ZF_POLE;
        return ZF_COND;
    }
    return ZF_SOLVE;
}

/* One polynomial equation in several variables whose residual factors into
 * two or more factors in the variables: the union of the solutions of the
 * factors, each solved by the full dispatcher (Solve[f == 0, vars, dom]), in
 * canonical order.  NULL when the residual is not a polynomial, does not
 * split, or some factor's Solve declines. */
static Expr* single_eq_product_split(const Expr* equation, const Expr* vars_list,
                                     const Expr* dom) {
    Expr* r = sv_residual(equation);
    if (!r || !sv_polynomial(r, vars_list)) { expr_free(r); return NULL; }
    Expr* F = eval_and_free(sv_fn1(SYM_Factor, r));
    if (!head_is(F, SYM_Times)) { expr_free(F); return NULL; }
    size_t nvf = 0;
    for (size_t j = 0; j < F->data.function.arg_count; j++) {
        int k = zero_factor_kind(F->data.function.args[j], vars_list);
        if (k == ZF_BASE || k == ZF_SOLVE) nvf++;
        else if (k != ZF_NONE) { expr_free(F); return NULL; }
    }
    if (nvf < 2) { expr_free(F); return NULL; }
    Expr* agg = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    bool ok = true;
    /* the factors' own Solve::svars would repeat once per factor: silenced,
     * and said once below for the union */
    mth_msg_suppress_push();
    for (size_t j = 0; j < F->data.function.arg_count && ok; j++) {
        const Expr* f = F->data.function.args[j];
        int k = zero_factor_kind(f, vars_list);
        if (k == ZF_NONE) continue;
        const Expr* g = (k == ZF_BASE) ? f->data.function.args[0] : f;
        Expr* sargs[3] = { sv_fn2(SYM_Equal, expr_copy((Expr*)g), expr_new_integer(0)),
                           expr_copy((Expr*)vars_list), dom ? expr_copy((Expr*)dom) : NULL };
        Expr* s = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), sargs, dom ? 3 : 2));
        if (!head_is(s, SYM_List)) { ok = false; expr_free(s); break; }
        agg = eval_and_free(sv_fn2(SYM_Join, agg, s));
    }
    mth_msg_suppress_pop();
    expr_free(F);
    if (!ok) { expr_free(agg); return NULL; }
    Expr* out = eval_and_free(sv_fn1(SYM_Sort, eval_and_free(sv_fn1(SYM_DeleteDuplicates, agg))));
    /* A row that leaves a variable without a rule: the union is
     * underdetermined, as one equation in several variables is. */
    bool partial = false;
    size_t nv = vars_list->data.function.arg_count;
    for (size_t i = 0; i < out->data.function.arg_count && !partial; i++)
        if (head_is(out->data.function.args[i], SYM_List)
            && out->data.function.args[i]->data.function.arg_count < nv) partial = true;
    /* Said once per equation: a probe (the zero-dimensional pre-pass, the
     * inequation filter) may solve the same equation again right after. */
    static uint64_t last_hash = 0;
    static bool have_last = false;
    uint64_t h = expr_hash(equation);
    if (partial && !(have_last && h == last_hash))
        mth_message("Solve", "svars", "Equations may not give solutions for all \"solve\" variables.");
    if (partial) { last_hash = h; have_last = true; }
    return out;
}

/* The rows of `agg` (consumed) at which no singular base of the product `r`
 * vanishes: a root of one factor that is a pole of another, x == 1 in
 * (x^2 - 1) (1 + 1/(x - 1)), is no zero of the product. */
static Expr* drop_pole_rows(Expr* agg, const Expr* r, const Expr* vars) {
    Expr* bases = solve_canon_singular_bases(r, vars);
    size_t nb = bases->data.function.arg_count, n = agg->data.function.arg_count, nk = 0;
    if (nb == 0 || n == 0) { expr_free(bases); return agg; }
    Expr** kept = (Expr**)malloc(n * sizeof(Expr*));
    mth_msg_suppress_push();
    for (size_t i = 0; i < n; i++) {
        bool pole = false;
        for (size_t j = 0; j < nb && !pole; j++) {
            Expr* z = eval_and_free(sv_fn1(SYM_PossibleZeroQ,
                sv_fn2(SYM_ReplaceAll, expr_copy(bases->data.function.args[j]),
                       expr_copy(agg->data.function.args[i]))));
            pole = sv_is_true(z);
            expr_free(z);
        }
        if (!pole) kept[nk++] = expr_copy(agg->data.function.args[i]);
    }
    mth_msg_suppress_pop();
    expr_free(bases);
    expr_free(agg);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), kept, nk);
    free(kept);
    return out;
}

/* Solve f1 f2 ... fk == 0 in one variable factor by factor (a product that is
 * not a polynomial: x Sin[x], y Cos[y^2], x^a (1 - x)^b (2 - 3 x)).  Over the
 * Complexes a transcendental factor gives its principal inverse values; over
 * a domain the factors are solved over it, and a conditional symbolic-power
 * factor declines.  NULL when not a product or a factor declines. */
static Expr* solve_zero_product(const Expr* eq, const Expr* var, const Expr* dom) {
    Expr* r = sv_residual(eq);
    if (!r || !head_is(r, SYM_Times) || sv_polynomial(r, var)) { expr_free(r); return NULL; }
    size_t n = r->data.function.arg_count, nvf = 0;
    for (size_t i = 0; i < n; i++)
        if (mentions_any_solve_var(r->data.function.args[i], var)) nvf++;
    bool complexes = !dom || (dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Complexes);
    if (nvf < 2) {
        /* One factor carrying the variable: only a conditional power with a
         * constant cofactor is ours (x^a y == 0 keeps the inverse path). */
        expr_free(r); return NULL;
    }
    Expr* agg = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    bool ok = true;
    if (complexes) g_solve_principal++;
    for (size_t i = 0; i < n && ok; i++) {
        const Expr* f = r->data.function.args[i];
        int k = zero_factor_kind(f, var);
        if (k == ZF_NONE || k == ZF_NEVER) continue;
        if (k == ZF_POLE) { ok = false; break; }
        if (k == ZF_COND) { if (complexes) continue; ok = false; break; }
        const Expr* g = (k == ZF_BASE) ? f->data.function.args[0] : f;
        Expr** args = (Expr**)malloc(3 * sizeof(Expr*));
        size_t na = 0;
        args[na++] = sv_fn2(SYM_Equal, expr_copy((Expr*)g), expr_new_integer(0));
        args[na++] = expr_copy((Expr*)var);
        if (dom) args[na++] = expr_copy((Expr*)dom);
        Expr* s = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), args, na));
        free(args);
        if (!head_is(s, SYM_List)) { ok = false; expr_free(s); break; }
        agg = eval_and_free(sv_fn2(SYM_Join, agg, s));
    }
    if (complexes && g_solve_principal > 0) g_solve_principal--;
    if (ok) agg = drop_pole_rows(agg, r, var);
    expr_free(r);
    if (!ok) { expr_free(agg); return NULL; }
    /* The reference lists the union in canonical order. */
    return eval_and_free(sv_fn1(SYM_Sort, eval_and_free(sv_fn1(SYM_DeleteDuplicates, agg))));
}

/* A system with a zero-product equation, solved branch by branch: the
 * equation is replaced by each of its factors == 0 and the resulting systems
 * are solved with the same variables and domain (the substitution across the
 * system is the ordinary system solve of each branch).  {x == 0,
 * y Cos[y^2] == 0} is {x == 0, y == 0} or {x == 0, Cos[y^2] == 0}.  NULL when
 * no equation is a product of two or more variable factors, or a branch
 * declines. */
static Expr* solve_system_product_split(const Expr* sys, const Expr* vars, const Expr* dom) {
    if (!head_is(sys, SYM_List) && !head_is(sys, SYM_And)) return NULL;
    size_t n = sys->data.function.arg_count, ip = n;
    Expr* r = NULL;
    for (size_t i = 0; i < n && ip == n; i++) {
        Expr* ri = sv_residual(sys->data.function.args[i]);
        if (ri && head_is(ri, SYM_Times)) {
            size_t nvf = 0;
            for (size_t j = 0; j < ri->data.function.arg_count; j++)
                if (zero_factor_kind(ri->data.function.args[j], vars) >= ZF_COND) nvf++;
            if (nvf >= 2 && !sv_polynomial(ri, vars)) { ip = i; r = ri; continue; }
        }
        expr_free(ri);
    }
    if (ip == n) return NULL;
    bool complexes = !dom || (dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Complexes);
    Expr* agg = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    bool ok = true;
    if (complexes) g_solve_principal++;
    for (size_t j = 0; j < r->data.function.arg_count && ok; j++) {
        const Expr* f = r->data.function.args[j];
        int k = zero_factor_kind(f, vars);
        if (k == ZF_NONE || k == ZF_NEVER) continue;
        if (k == ZF_POLE) { ok = false; break; }
        if (k == ZF_COND) { if (complexes) continue; ok = false; break; }
        const Expr* g = (k == ZF_BASE) ? f->data.function.args[0] : f;
        Expr** eqs = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++)
            eqs[i] = (i == ip) ? sv_fn2(SYM_Equal, expr_copy((Expr*)g), expr_new_integer(0))
                               : expr_copy(sys->data.function.args[i]);
        Expr* nsys = expr_new_function(expr_new_symbol(SYM_List), eqs, n);
        free(eqs);
        Expr* sargs[3] = { nsys, expr_copy((Expr*)vars), dom ? expr_copy((Expr*)dom) : NULL };
        Expr* s = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), sargs, dom ? 3 : 2));
        if (!head_is(s, SYM_List)) { ok = false; expr_free(s); break; }
        agg = eval_and_free(sv_fn2(SYM_Join, agg, s));
    }
    if (complexes && g_solve_principal > 0) g_solve_principal--;
    if (ok) agg = drop_pole_rows(agg, r, vars);
    expr_free(r);
    if (!ok) { expr_free(agg); return NULL; }
    /* The reference lists the union in canonical order. */
    return eval_and_free(sv_fn1(SYM_Sort, eval_and_free(sv_fn1(SYM_DeleteDuplicates, agg))));
}

/* Does `e` contain a free parameter: a symbol that is neither a solve
 * variable nor a numeric constant?  Over the Integers the parameter is integer
 * too (the reference parametrises it), so an empty answer from the
 * Complexes-oriented specialists is no proof: Solve[y == x^2, y, Integers]
 * returned {}. */
static bool has_free_parameter(const Expr* e, const Expr* vars) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        if (mentions_any_solve_var(e, vars)) return false;
        const char* n = e->data.symbol.name;
        if (is_real_constant_symbol(n) || n == SYM_I || n == SYM_True || n == SYM_False
            || n == SYM_Infinity || n == SYM_ComplexInfinity) return false;
        return true;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_FUNCTION
        && has_free_parameter(e->data.function.head, vars)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_free_parameter(e->data.function.args[i], vars)) return true;
    return false;
}

/* ---- Elimination: Solve[eqns, vars, elims] ------------------------------ */

static bool is_domain_symbol(const Expr* e) {
    if (!e || e->type != EXPR_SYMBOL) return false;
    const char* n = e->data.symbol.name;
    return n == SYM_Reals || n == SYM_Integers || n == SYM_Complexes || n == SYM_Rationals
        || n == SYM_Algebraics || n == SYM_Booleans || n == SYM_Primes;
}

/* A symbol (not a domain) or a non-empty List of symbols. */
static bool is_elimination_spec(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return !is_domain_symbol(e) && !is_real_constant_symbol(e->data.symbol.name);
    if (!head_is(e, SYM_List) || e->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* v = e->data.function.args[i];
        if (v->type != EXPR_SYMBOL || is_domain_symbol(v)) return false;
    }
    return true;
}

/* Replace every C[k] by 0 and strip a family's Element condition: the
 * principal member, as the reference's elimination answers (Log[x]^2 for
 * {x == E^t, y == t^2}).  Owned result. */
static Expr* elim_principal(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (head_is(e, SYM_C) && e->data.function.arg_count == 1) return expr_new_integer(0);
    if (head_is(e, SYM_ConditionalExpression) && e->data.function.arg_count == 2) {
        const Expr* c = e->data.function.args[1];
        if (head_is(c, SYM_Element) && c->data.function.arg_count == 2
            && head_is(c->data.function.args[0], SYM_C))
            return elim_principal(e->data.function.args[0]);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = elim_principal(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

/* Solve[eqns, vars, elims (, dom)]: eliminate `elims` (Eliminate, the
 * Groebner-basis engine) and solve what remains for the variables of `vars`
 * not eliminated.  When Eliminate cannot remove them (a transcendental
 * system Eliminate declines), solve for vars and elims together and keep the
 * principal member of each family with the elimination rules dropped.
 * Unevaluated when neither works. */
static Expr* solve_with_elimination(Expr* res, size_t pos_end) {
    Expr* eqns = res->data.function.args[0];
    Expr* vars = res->data.function.args[1];
    Expr* elims = res->data.function.args[2];
    Expr* dom = pos_end == 4 ? res->data.function.args[3] : NULL;
    Expr* elist = elims->type == EXPR_SYMBOL ? sv_fn1(SYM_List, expr_copy(elims)) : expr_copy(elims);
    Expr* vlist = vars->type == EXPR_SYMBOL ? sv_fn1(SYM_List, expr_copy(vars)) : expr_copy(vars);
    if (!head_is(vlist, SYM_List)) { expr_free(elist); expr_free(vlist); return NULL; }
    /* vars that are eliminated are not solved for */
    {
        size_t n = vlist->data.function.arg_count, k = 0;
        Expr** keep = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            bool el = false;
            for (size_t j = 0; j < elist->data.function.arg_count; j++)
                if (expr_eq(vlist->data.function.args[i], elist->data.function.args[j])) el = true;
            if (!el) keep[k++] = expr_copy(vlist->data.function.args[i]);
        }
        expr_free(vlist);
        vlist = expr_new_function(expr_new_symbol(SYM_List), keep, k);
        free(keep);
    }
    Expr* sys = head_is(eqns, SYM_And) ? expr_new_function(expr_new_symbol(SYM_List),
                    NULL, 0) : NULL;
    if (sys) {
        expr_free(sys);
        size_t n = eqns->data.function.arg_count;
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = expr_copy(eqns->data.function.args[i]);
        sys = expr_new_function(expr_new_symbol(SYM_List), a, n);
        free(a);
    } else {
        sys = head_is(eqns, SYM_List) ? expr_copy(eqns) : sv_fn1(SYM_List, expr_copy(eqns));
    }
    Expr* out = NULL;
    Expr* red = eval_and_free(sv_fn2(SYM_Eliminate, expr_copy(sys), expr_copy(elist)));
    bool elim_ok = !head_is(red, SYM_Eliminate) && !mentions_any_solve_var(red, elist);
    if (elim_ok) {
        if (red->type == EXPR_SYMBOL && red->data.symbol.name == SYM_True)
            out = sv_fn1(SYM_List, expr_new_function(expr_new_symbol(SYM_List), NULL, 0));
        else if (red->type == EXPR_SYMBOL && red->data.symbol.name == SYM_False)
            out = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        else {
            Expr* sargs[3] = { expr_copy(red), expr_copy(vlist), dom ? expr_copy(dom) : NULL };
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), sargs, dom ? 3 : 2));
            if (!head_is(out, SYM_List)) { expr_free(out); out = NULL; }
            /* An underdetermined remainder is solved for the LAST listed
             * variable, as the reference does ({x == t + 1, y == t^2} for
             * {x, y} gives y -> (-1 + x)^2).  When the answer leaves the last
             * variable free, solve with the list reversed and restore the
             * listed order in each row. */
            size_t nvl = vlist->data.function.arg_count;
            bool last_free = out && nvl > 1 && out->data.function.arg_count > 0;
            for (size_t i = 0; last_free && i < out->data.function.arg_count; i++) {
                const Expr* row = out->data.function.args[i];
                for (size_t j = 0; head_is(row, SYM_List) && j < row->data.function.arg_count; j++) {
                    const Expr* r = row->data.function.args[j];
                    if (head_is(r, SYM_Rule) && expr_eq(r->data.function.args[0],
                                                        vlist->data.function.args[nvl - 1]))
                        last_free = false;
                }
            }
            if (last_free) {
                Expr* rev = eval_and_free(sv_fn1(SYM_Reverse, expr_copy(vlist)));
                Expr* rargs[3] = { expr_copy(red), rev, dom ? expr_copy(dom) : NULL };
                Expr* alt = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), rargs, dom ? 3 : 2));
                if (head_is(alt, SYM_List)) { expr_free(out); out = alt; } else expr_free(alt);
            }
            if (out) {
                for (size_t i = 0; i < out->data.function.arg_count; i++) {
                    Expr* row = out->data.function.args[i];
                    if (head_is(row, SYM_List) && row->data.function.arg_count > 1) {
                        Expr* srt = eval_and_free(sv_fn2(SYM_SortBy, expr_copy(row),
                            sv_fn1(SYM_Function, sv_fn2(SYM_Position, expr_copy(vlist),
                                expr_new_function(expr_new_symbol(SYM_Part), (Expr*[]){
                                    sv_fn1(SYM_Slot, expr_new_integer(1)), expr_new_integer(1) }, 2)))));
                        expr_free(out->data.function.args[i]);
                        out->data.function.args[i] = srt;
                    }
                }
            }
            if (out && !dom) {
                /* Eliminate returns the relations expanded; the reference
                 * states the values simplified ((-1 + x)^2, not 1 - 2 x + x^2). */
                for (size_t i = 0; i < out->data.function.arg_count; i++) {
                    Expr* row = out->data.function.args[i];
                    for (size_t j = 0; head_is(row, SYM_List) && j < row->data.function.arg_count; j++) {
                        Expr* r = row->data.function.args[j];
                        if (!head_is(r, SYM_Rule) || r->data.function.arg_count != 2) continue;
                        Expr* ov = r->data.function.args[1];
                        Expr* nv = eval_and_free(sv_fn1(SYM_Simplify, expr_copy(ov)));
                        Expr* lo = eval_and_free(sv_fn1(SYM_LeafCount, expr_copy(ov)));
                        Expr* ln = eval_and_free(sv_fn1(SYM_LeafCount, expr_copy(nv)));
                        /* only a clearly smaller form ((-1 + x)^2), not a
                         * reshuffle ((x^2 - y^2)/4 stays). */
                        bool take = lo->type == EXPR_INTEGER && ln->type == EXPR_INTEGER
                                 && ln->data.integer + 2 <= lo->data.integer;
                        expr_free(lo); expr_free(ln);
                        if (!take) { expr_free(nv); nv = expr_copy(ov); }
                        Expr* nr = sv_fn2(SYM_Rule, expr_copy(r->data.function.args[0]), nv);
                        expr_free(row->data.function.args[j]);
                        row->data.function.args[j] = nr;
                    }
                }
            }
        }
    } else {
        Expr* all = eval_and_free(sv_fn2(SYM_Join, expr_copy(vlist), expr_copy(elist)));
        Expr* sargs[3] = { expr_copy(sys), all, dom ? expr_copy(dom) : NULL };
        Expr* s = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), sargs, dom ? 3 : 2));
        if (head_is(s, SYM_List)) {
            size_t n = s->data.function.arg_count;
            Expr** rows = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
            size_t nr = 0;
            bool ok = true;
            for (size_t i = 0; i < n && ok; i++) {
                const Expr* row = s->data.function.args[i];
                if (!head_is(row, SYM_List)) { ok = false; break; }
                size_t m = row->data.function.arg_count, k = 0;
                Expr** rs = (Expr**)malloc((m ? m : 1) * sizeof(Expr*));
                for (size_t j = 0; j < m; j++) {
                    const Expr* r = row->data.function.args[j];
                    if (head_is(r, SYM_Rule) && r->data.function.arg_count == 2
                        && mentions_any_solve_var(r->data.function.args[0], elist)) continue;
                    rs[k++] = eval_and_free(elim_principal(r));
                }
                Expr* nrow = expr_new_function(expr_new_symbol(SYM_List), rs, k);
                free(rs);
                if (mentions_any_solve_var(nrow, elist)) { expr_free(nrow); ok = false; break; }
                rows[nr++] = nrow;
            }
            if (ok) {
                Expr* l = expr_new_function(expr_new_symbol(SYM_List), rows, nr);
                out = eval_and_free(sv_fn1(SYM_DeleteDuplicates, l));
            } else {
                for (size_t i = 0; i < nr; i++) expr_free(rows[i]);
            }
            free(rows);
        }
        expr_free(s);
    }
    expr_free(red); expr_free(sys); expr_free(elist); expr_free(vlist);
    return out;
}

/* ---- Parameter-only conjuncts over the Reals ---------------------------- */

/* Nesting depth of the parameter-constraint pre-pass: the inner Solve on the
 * rest of the statement must not split again. */
static int g_solve_paramcons_depth = 0;

/* A relation free of every variable (a > 1, 0 < a < 2, a != 0, a in Reals)
 * with at least one free symbol: a condition on the parameters. */
static bool is_param_constraint(const Expr* c, const Expr* vars) {
    if (!(head_is(c, SYM_Less) || head_is(c, SYM_Greater) || head_is(c, SYM_LessEqual)
          || head_is(c, SYM_GreaterEqual) || head_is(c, SYM_Inequality)
          || head_is(c, SYM_Unequal) || head_is(c, SYM_Element)))
        return false;
    if (mentions_any_solve_var(c, vars)) return false;
    return has_free_parameter(c, vars);
}

/* Split the conjunction `expr` (an And or a List, borrowed) into its
 * parameter-only conjuncts (*cons, owned, an And or a single relation) and the
 * rest (*rest, owned, of the same head, or the single remaining conjunct).
 * False, with nothing allocated, when there is no such conjunct or nothing
 * else. */
static bool split_param_constraints(const Expr* expr, const Expr* vars,
                                    Expr** rest, Expr** cons) {
    *rest = NULL; *cons = NULL;
    if (!head_is(expr, SYM_And) && !head_is(expr, SYM_List)) return false;
    size_t n = expr->data.function.arg_count, nc = 0;
    for (size_t i = 0; i < n; i++)
        if (is_param_constraint(expr->data.function.args[i], vars)) nc++;
    if (nc == 0 || nc == n) return false;
    Expr** cs = (Expr**)malloc(nc * sizeof(Expr*));
    Expr** rs = (Expr**)malloc((n - nc) * sizeof(Expr*));
    size_t ic = 0, ir = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* c = expr->data.function.args[i];
        if (is_param_constraint(c, vars)) cs[ic++] = expr_copy(c);
        else                              rs[ir++] = expr_copy(c);
    }
    *cons = nc == 1 ? cs[0] : eval_and_free(expr_new_function(expr_new_symbol(SYM_And), cs, nc));
    *rest = ir == 1 ? rs[0]
          : expr_new_function(expr_copy(expr->data.function.head), rs, ir);
    free(cs);
    free(rs);
    return true;
}

/* The assumptions deciding Solve's parametric Reals conditions (owned, NULL
 * for none): the Assumptions option, else $Assumptions; True is none. */
static Expr* solve_effective_assumptions(const Expr* opt) {
    Expr* a = opt ? expr_copy((Expr*)opt)
                  : eval_and_free(expr_new_symbol("$Assumptions"));
    if (!a || (a->type == EXPR_SYMBOL && (a->data.symbol.name == SYM_True
               || strcmp(a->data.symbol.name, "$Assumptions") == 0))) {
        expr_free(a);
        return NULL;
    }
    return a;
}

/* ---- Piecewise heads via Reduce ---------------------------------------- */

/* Nesting depth of solve_piecewise_via_reduce: Reduce over the Integers itself
 * asks Solve first, which must then decline instead of asking Reduce again. */
static int g_solve_piecewise_depth = 0;

static bool is_piecewise_head(const Expr* e) {
    return head_is(e, SYM_Abs) || head_is(e, SYM_Max) || head_is(e, SYM_Min)
        || head_is(e, SYM_Sign) || head_is(e, SYM_UnitStep)
        || head_is(e, SYM_Piecewise) || head_is(e, SYM_Clip);
}

/* Does `e` contain a piecewise head applied to an expression in `vars`?
 * *only_abs is cleared by any other piecewise head; Abs atoms are collected
 * (distinct) into abs/nabs (borrowed pointers into `e`, at most 2 kept). */
static bool scan_piecewise(const Expr* e, const Expr* vars, bool* only_abs,
                           const Expr** abs, size_t* nabs) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    bool found = false;
    if (is_piecewise_head(e) && mentions_any_solve_var(e, vars)) {
        found = true;
        if (!head_is(e, SYM_Abs)) *only_abs = false;
        else {
            bool dup = false;
            for (size_t i = 0; i < *nabs && i < 2; i++) if (expr_eq(abs[i], e)) dup = true;
            if (!dup) { if (*nabs < 2) abs[*nabs] = e; (*nabs)++; }
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (scan_piecewise(e->data.function.args[i], vars, only_abs, abs, nabs)) found = true;
    return found;
}

/* True when the conjunction `expr` has its equations free of piecewise heads
 * of the variables (those belong to the Reduce route, which splits on their
 * cases); the side relations may use any head (Abs[x] < 10). */
static bool family_equation_plain(const Expr* expr, const Expr* vars) {
    if (!head_is(expr, SYM_And) && !head_is(expr, SYM_List)) return false;
    for (size_t i = 0; i < expr->data.function.arg_count; i++) {
        const Expr* c = expr->data.function.args[i];
        if (!head_is(c, SYM_Equal)) continue;
        bool only_abs = true;
        const Expr* abs[2] = { NULL, NULL };
        size_t nabs = 0;
        if (scan_piecewise(c, vars, &only_abs, abs, &nabs)) return false;
    }
    return true;
}

/* Reduce's answer `r` (borrowed) as a Solve rule list over `vars`, or NULL
 * when it is not a finite union of points (an interval, a family, a residual
 * condition). */
static Expr* reduce_answer_to_rules(const Expr* r, const Expr* vars) {
    if (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_False)
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    Expr* const* vs = (vars->type == EXPR_SYMBOL) ? (Expr* const*)&vars
                                                   : (Expr* const*)vars->data.function.args;
    size_t nv = (vars->type == EXPR_SYMBOL) ? 1 : vars->data.function.arg_count;
    const Expr* const* ds = head_is(r, SYM_Or) ? (const Expr* const*)r->data.function.args
                                               : (const Expr* const*)&r;
    size_t nd = head_is(r, SYM_Or) ? r->data.function.arg_count : 1;
    Expr** rows = (Expr**)malloc((nd ? nd : 1) * sizeof(Expr*));
    Expr** rules = (Expr**)malloc((nv ? nv : 1) * sizeof(Expr*));
    size_t nr = 0;
    bool ok = nv > 0;
    for (size_t i = 0; i < nd && ok; i++) {
        const Expr* d = ds[i];
        const Expr* const* cs = head_is(d, SYM_And) ? (const Expr* const*)d->data.function.args
                                                    : (const Expr* const*)&d;
        size_t nc = head_is(d, SYM_And) ? d->data.function.arg_count : 1;
        if (nc != nv) { ok = false; break; }
        for (size_t j = 0; j < nv; j++) rules[j] = NULL;
        for (size_t k = 0; k < nc && ok; k++) {
            const Expr* c = cs[k];
            if (!head_is(c, SYM_Equal) || c->data.function.arg_count != 2
                || mentions_any_solve_var(c->data.function.args[1], vars)) { ok = false; break; }
            size_t j = 0;
            while (j < nv && !expr_eq(vs[j], c->data.function.args[0])) j++;
            if (j == nv || rules[j]) { ok = false; break; }
            rules[j] = expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_copy(vs[j]), expr_copy(c->data.function.args[1]) }, 2);
        }
        if (!ok) { for (size_t j = 0; j < nv; j++) expr_free(rules[j]); break; }
        rows[nr++] = expr_new_function(expr_new_symbol(SYM_List), rules, nv);
    }
    free(rules);
    if (!ok) {
        for (size_t i = 0; i < nr; i++) expr_free(rows[i]);
        free(rows);
        return NULL;
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, nr);
    free(rows);
    return out;
}

/* Abs[u] == c over the Complexes, with one Abs atom: u == c or u == -c, the
 * reference's inverse-function answer (Abs[x^2 - 4] == 5 gives +-3 and +-I),
 * reported with Solve::ifun.  NULL when the equation is not of that shape. */
static Expr* solve_single_abs_complex(const Expr* expr, const Expr* vars, const Expr* absat) {
    if (!head_is(expr, SYM_Equal) || expr->data.function.arg_count != 2) return NULL;
    Expr* resid = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_copy(expr->data.function.args[0]),
                       expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(-1),
                                      expr_copy(expr->data.function.args[1]) }, 2) }, 2) }, 1));
    Expr* coef = eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
        (Expr*[]){ expr_copy(resid), expr_copy((Expr*)absat) }, 2));
    Expr* rest = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_copy(resid), expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_integer(-1), expr_copy(coef), expr_copy((Expr*)absat) }, 3) }, 2) }, 1));
    expr_free(resid);
    Expr* out = NULL;
    if (!mentions_any_solve_var(coef, vars) && !mentions_any_solve_var(rest, vars)
        && !(coef->type == EXPR_INTEGER && coef->data.integer == 0)) {
        Expr* c = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), expr_copy(rest),
                       expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ expr_copy(coef), expr_new_integer(-1) }, 2) }, 3));
        double cv;
        if (solve_concrete_double(c, &cv)) {
            if (cv < 0) {
                out = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
            } else {
                Expr* u = absat->data.function.args[0];
                Expr* disj = expr_new_function(expr_new_symbol(SYM_Or), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ expr_copy(u), expr_copy(c) }, 2),
                    expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ expr_copy(u),
                        expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ expr_new_integer(-1), expr_copy(c) }, 2) }, 2) }, 2);
                Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve),
                    (Expr*[]){ disj, expr_copy((Expr*)vars) }, 2));
                if (head_is(r, SYM_List)) {
                    out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Sort), &r, 1));
                    solve_ifun_note_incomplete();
                    if (!mth_msg_ifun_suppressed() && solve_ifun_claim())
                        mth_message("Solve", "ifun",
                            "Inverse functions are being used by Solve, "
                            "so some solutions may not be found; "
                            "use Reduce for complete solution information.");
                } else {
                    expr_free(r);
                }
            }
        }
        expr_free(c);
    }
    expr_free(coef); expr_free(rest);
    return out;
}

/* Solve over the Integers / Reals of an equation system with piecewise heads
 * of the variables, through Reduce: the finite union of points Reduce returns
 * becomes the rule list.  Over the Complexes a single Abs[u] == c is inverted
 * (u == +-c); any other piecewise system is solved over the Reals (the
 * piecewise heads are real-argument functions; the reference does the same).
 * NULL when not applicable or Reduce's answer is not a finite point set. */
static Expr* solve_piecewise_via_reduce(const Expr* expr, const Expr* vars, const Expr* dom) {
    if (g_solve_piecewise_depth > 0) return NULL;
    const char* d = (dom && dom->type == EXPR_SYMBOL) ? dom->data.symbol.name : NULL;
    if (dom && d != SYM_Integers && d != SYM_Reals && d != SYM_Complexes) return NULL;
    bool only_abs = true;
    const Expr* abs[2] = { NULL, NULL };
    size_t nabs = 0;
    if (!scan_piecewise(expr, vars, &only_abs, abs, &nabs)) return NULL;
    bool complexes = !d || d == SYM_Complexes;
    if (complexes && only_abs && nabs == 1) {
        Expr* r = solve_single_abs_complex(expr, vars, abs[0]);
        if (r) return r;
    }
    Expr* rdom = expr_new_symbol(complexes ? SYM_Reals : d);
    g_solve_piecewise_depth++;
    mth_msg_suppress_push();
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ expr_copy((Expr*)expr), expr_copy((Expr*)vars), rdom }, 3));
    mth_msg_suppress_pop();
    if (g_solve_piecewise_depth > 0) g_solve_piecewise_depth--;
    Expr* out = head_is(r, SYM_Reduce) ? NULL : reduce_answer_to_rules(r, vars);
    expr_free(r);
    if (out) out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Sort), &out, 1));
    return out;
}

/* Solve[f[A(x)] == c && bounds, x, Reals] for a periodic f: the bounded
 * region selects finitely many members of the periodic families, which
 * Reduce's periodic-region enumerator lists (Solve[Sin[x^2] == 0 &&
 * 0 <= x <= 5, x, Reals] stayed unevaluated).  NULL when not this shape or
 * Reduce's answer is not a finite point set. */
static Expr* solve_periodic_region_via_reduce(const Expr* expr, const Expr* vars,
                                              const Expr* dom) {
    /* No domain is fine too: the bounds force a real variable. */
    if (dom && !(dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Reals))
        return NULL;
    const Expr* v = vars;
    if (head_is(v, SYM_List) && v->data.function.arg_count == 1) v = v->data.function.args[0];
    if (!v || v->type != EXPR_SYMBOL || !reduce_is_periodic_region_conj(expr, v))
        return NULL;
    mth_msg_suppress_push();
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ expr_copy((Expr*)expr), expr_copy((Expr*)vars),
                   expr_new_symbol(SYM_Reals) }, 3));
    mth_msg_suppress_pop();
    Expr* out = head_is(r, SYM_Reduce) ? NULL : reduce_answer_to_rules(r, vars);
    expr_free(r);
    if (out) out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Sort), &out, 1));
    return out;
}

/* Solve[eq && rel1 && ..., x] (Complexes or Reals) for one equation whose
 * solutions include a periodic family x0 + p C[k], C[k] in Integers, with
 * side relations that select finitely many members: Exp[I x] == 1 &&
 * 0 <= x <= 13, Exp[x] == 1 && -10 < Im[x] < 10, Sin[x] == 0 && 0 <= x <= 6.
 * The equation is solved alone; each finite value is kept when the relations
 * decide True at it, and each family is intersected with them by substituting
 * its body into the relations (ComplexExpand: C[k] is an integer, so real) and
 * solving those for C[k] over the Integers -- a finite set of integers, whose
 * members are substituted back.  This needs no recognizer of the periodic head:
 * every family the equation solvers produce is handled alike.  NULL (decline)
 * when a relation is undecided at a value, a family meets an unbounded or
 * undecided integer set, or the equation is not solved. */
static Expr* solve_family_constrained(const Expr* expr, const Expr* var, const Expr* dom) {
    if (!var || var->type != EXPR_SYMBOL) return NULL;
    if (dom && !(dom->type == EXPR_SYMBOL && (dom->data.symbol.name == SYM_Reals ||
                                              dom->data.symbol.name == SYM_Complexes)))
        return NULL;
    if (!head_is(expr, SYM_And) && !head_is(expr, SYM_List)) return NULL;
    size_t n = expr->data.function.arg_count, ieq = n;
    for (size_t i = 0; i < n; i++) {
        const Expr* c = expr->data.function.args[i];
        if (head_is(c, SYM_Equal)) { if (ieq != n) return NULL; ieq = i; }
        else if (!is_relation_conjunct(c)) return NULL;
    }
    if (ieq == n || n < 2) return NULL;
    const Expr* eq = expr->data.function.args[ieq];
    Expr* sols = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve),
        dom ? (Expr*[]){ expr_copy((Expr*)eq), expr_copy((Expr*)var), expr_copy((Expr*)dom) }
            : (Expr*[]){ expr_copy((Expr*)eq), expr_copy((Expr*)var) }, dom ? 3 : 2));
    if (!head_is(sols, SYM_List)) { expr_free(sols); return NULL; }
    /* only worth it when some solution is a family (else the ordinary
     * zero-dimensional filtering already applies) */
    bool any_family = false;
    for (size_t i = 0; i < sols->data.function.arg_count && !any_family; i++) {
        const Expr* row = sols->data.function.args[i];
        const Expr* rule = (head_is(row, SYM_List) && row->data.function.arg_count == 1)
                         ? row->data.function.args[0] : NULL;
        any_family = rule && head_is(rule, SYM_Rule) && rule->data.function.arg_count == 2 &&
                     head_is(rule->data.function.args[1], SYM_ConditionalExpression);
    }
    if (!any_family) { expr_free(sols); return NULL; }

    Expr** rels = (Expr**)malloc(n * sizeof(Expr*));
    size_t nr = 0;
    for (size_t i = 0; i < n; i++)
        if (i != ieq) rels[nr++] = expr_copy(expr->data.function.args[i]);
    Expr* cons = expr_new_function(expr_new_symbol(SYM_And), rels, nr);
    free(rels);

    size_t ns = sols->data.function.arg_count, nk = 0, cap = 16;
    Expr** kept = (Expr**)malloc(cap * sizeof(Expr*));
    bool ok = true;
    for (size_t i = 0; i < ns && ok; i++) {
        const Expr* row = sols->data.function.args[i];
        const Expr* rule = (head_is(row, SYM_List) && row->data.function.arg_count == 1)
                         ? row->data.function.args[0] : NULL;
        if (!rule || !head_is(rule, SYM_Rule) || rule->data.function.arg_count != 2) { ok = false; break; }
        const Expr* v = rule->data.function.args[1];
        Expr** vals = NULL;
        size_t nv = 0;
        if (head_is(v, SYM_ConditionalExpression) && v->data.function.arg_count == 2) {
            const Expr* c = v->data.function.args[1];
            if (!head_is(c, SYM_Element) || c->data.function.arg_count != 2 ||
                !head_is(c->data.function.args[0], SYM_C) ||
                !(c->data.function.args[1]->type == EXPR_SYMBOL &&
                  c->data.function.args[1]->data.symbol.name == SYM_Integers)) { ok = false; break; }
            const Expr* ck = c->data.function.args[0];
            const Expr* body = v->data.function.args[0];
            /* the relations on the family, with C[k] real: an inequation in C[k] */
            Expr* sub = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                (Expr*[]){ expr_copy(cons), expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_copy((Expr*)var), expr_copy((Expr*)body) }, 2) }, 2));
            Expr* kv = mth_scratch_symbol("Solve$k");
            Expr* sub2 = eval_and_free(expr_new_function(expr_new_symbol(SYM_ComplexExpand),
                (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                    (Expr*[]){ sub, expr_new_function(expr_new_symbol(SYM_Rule),
                        (Expr*[]){ expr_copy((Expr*)ck), expr_copy(kv) }, 2) }, 2)) }, 1));
            mth_msg_suppress_push();
            Expr* pts = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                (Expr*[]){ sub2, expr_copy(kv), expr_new_symbol(SYM_Integers) }, 3));
            mth_msg_suppress_pop();
            const Expr* const* alts = NULL;
            size_t na = 0;
            if (pts->type == EXPR_SYMBOL && pts->data.symbol.name == SYM_False) na = 0;
            else if (head_is(pts, SYM_Or)) { alts = (const Expr* const*)pts->data.function.args;
                                             na = pts->data.function.arg_count; }
            else if (head_is(pts, SYM_Equal)) { alts = (const Expr* const*)&pts; na = 1; }
            else ok = false;
            vals = (Expr**)malloc((na ? na : 1) * sizeof(Expr*));
            for (size_t j = 0; j < na && ok; j++) {
                const Expr* eqj = alts[j];
                if (!head_is(eqj, SYM_Equal) || eqj->data.function.arg_count != 2 ||
                    !expr_eq(eqj->data.function.args[0], kv) ||
                    !expr_is_integer_like(eqj->data.function.args[1])) { ok = false; break; }
                vals[nv++] = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                    (Expr*[]){ expr_copy((Expr*)body), expr_new_function(expr_new_symbol(SYM_Rule),
                        (Expr*[]){ expr_copy((Expr*)ck), expr_copy(eqj->data.function.args[1]) }, 2) }, 2));
            }
            expr_free(pts);
            expr_free(kv);
        } else {
            /* a single value: the relations must decide at it */
            Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify),
                (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                    (Expr*[]){ expr_copy(cons), expr_new_function(expr_new_symbol(SYM_Rule),
                        (Expr*[]){ expr_copy((Expr*)var), expr_copy((Expr*)v) }, 2) }, 2)) }, 1));
            vals = (Expr**)malloc(sizeof(Expr*));
            if (t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_True) vals[nv++] = expr_copy((Expr*)v);
            else if (!(t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_False)) ok = false;
            expr_free(t);
        }
        for (size_t j = 0; j < nv; j++) {
            if (!ok) { expr_free(vals[j]); continue; }
            bool dup = false;
            for (size_t q = 0; q < nk && !dup; q++) dup = expr_eq(kept[q], vals[j]);
            if (dup) { expr_free(vals[j]); continue; }
            if (nk == cap) { cap *= 2; kept = (Expr**)realloc(kept, cap * sizeof(Expr*)); }
            kept[nk++] = vals[j];
        }
        free(vals);
    }
    expr_free(cons);
    expr_free(sols);
    if (!ok) {
        for (size_t q = 0; q < nk; q++) expr_free(kept[q]);
        free(kept);
        return NULL;
    }
    Expr** rows = (Expr**)malloc((nk ? nk : 1) * sizeof(Expr*));
    for (size_t q = 0; q < nk; q++)
        rows[q] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
            expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_copy((Expr*)var), kept[q] }, 2) }, 1);
    free(kept);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, nk);
    free(rows);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Sort), &out, 1));
}

/* Solve[eq && rel1 && ..., x, Integers] for a single equation the Diophantine
 * pre-pass declined (a transcendental eq: Sin[Pi x/2] == 1 && 0 < x < 10).
 * Solve the equation alone over the Integers, then keep the members that
 * satisfy the relations: a finite value is substituted and decided; an integer
 * family x0 + N C is intersected with the finite integer set of the relations
 * (Reduce[rels, x, Integers]).  NULL (decline) when a relation is undecided at
 * a value, or a family meets an unbounded relation set. */
static Expr* solve_int_eq_constrained(const Expr* expr, const Expr* var) {
    if ((!head_is(expr, SYM_And) && !head_is(expr, SYM_List)) || var->type != EXPR_SYMBOL)
        return NULL;
    size_t n = expr->data.function.arg_count, ieq = n, neq = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* c = expr->data.function.args[i];
        if (head_is(c, SYM_Equal)) { if (ieq == n) ieq = i; neq++; }
        else if (!is_relation_conjunct(c)) return NULL;
    }
    if (neq == 0 || n < 2) return NULL;
    Expr* sols = NULL;
    if (neq == 1) {
        sols = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve),
            (Expr*[]){ expr_copy(expr->data.function.args[ieq]), expr_copy((Expr*)var),
                       expr_new_symbol(SYM_Integers) }, 3));
    } else {
        /* Several equations in one variable ({Sin[Pi x] == 0, x^2 == 4}): the
         * first whose integer solutions are a finite list supplies the
         * candidates; every other conjunct is then decided at each. */
        Expr* phead = expr_new_symbol(SYM_C);
        for (size_t i = 0; i < n && !sols; i++) {
            if (!head_is(expr->data.function.args[i], SYM_Equal)) continue;
            Expr* si = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve),
                (Expr*[]){ expr_copy(expr->data.function.args[i]), expr_copy((Expr*)var),
                           expr_new_symbol(SYM_Integers) }, 3));
            Expr* fq = head_is(si, SYM_List) ? eval_and_free(expr_new_function(
                expr_new_symbol(SYM_FreeQ), (Expr*[]){ expr_copy(si), expr_copy(phead) }, 2)) : NULL;
            bool finite = fq && fq->type == EXPR_SYMBOL && fq->data.symbol.name == SYM_True;
            expr_free(fq);
            if (finite) { sols = si; ieq = i; } else expr_free(si);
        }
        expr_free(phead);
    }
    if (!sols || !head_is(sols, SYM_List)) { expr_free(sols); return NULL; }
    Expr** rels = (Expr**)malloc(n * sizeof(Expr*));
    size_t nr = 0;
    for (size_t i = 0; i < n; i++)
        if (i != ieq) rels[nr++] = expr_copy(expr->data.function.args[i]);
    Expr* cons = expr_new_function(expr_new_symbol(SYM_And), rels, nr);
    free(rels);

    Expr* pts = NULL;            /* Reduce[cons, x, Integers], computed lazily */
    size_t ns = sols->data.function.arg_count, nk = 0;
    Expr** kept = NULL;
    bool ok = true;
    for (size_t i = 0; i < ns && ok; i++) {
        const Expr* row = sols->data.function.args[i];
        const Expr* rule = (head_is(row, SYM_List) && row->data.function.arg_count == 1)
                         ? row->data.function.args[0] : NULL;
        if (!rule || !head_is(rule, SYM_Rule) || rule->data.function.arg_count != 2) { ok = false; break; }
        const Expr* v = rule->data.function.args[1];
        Expr* x0 = NULL; Expr* m = NULL;
        if (int_family_parts(v, &x0, &m)) {
            if (!pts) {
                pts = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                    (Expr*[]){ expr_copy(cons), expr_copy((Expr*)var),
                               expr_new_symbol(SYM_Integers) }, 3));
            }
            const Expr* const* alts = NULL;
            size_t na = 0;
            if (pts->type == EXPR_SYMBOL && pts->data.symbol.name == SYM_False) na = 0;
            else if (head_is(pts, SYM_Or)) { alts = (const Expr* const*)pts->data.function.args;
                                             na = pts->data.function.arg_count; }
            else if (head_is(pts, SYM_Equal)) { alts = (const Expr* const*)&pts; na = 1; }
            else ok = false;
            for (size_t j = 0; j < na && ok; j++) {
                const Expr* eqj = alts[j];
                if (!head_is(eqj, SYM_Equal) || eqj->data.function.arg_count != 2
                    || !expr_eq(eqj->data.function.args[0], var)
                    || eqj->data.function.args[1]->type != EXPR_INTEGER) { ok = false; break; }
                int64_t t = eqj->data.function.args[1]->data.integer;
                int64_t mm = m->data.integer < 0 ? -m->data.integer : m->data.integer;
                int64_t d = (t - x0->data.integer) % mm;
                if (d == 0) {
                    kept = (Expr**)realloc(kept, (nk + 1) * sizeof(Expr*));
                    kept[nk++] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                        expr_new_function(expr_new_symbol(SYM_Rule),
                            (Expr*[]){ expr_copy((Expr*)var), expr_new_integer(t) }, 2) }, 1);
                }
            }
            expr_free(x0); expr_free(m);
            continue;
        }
        Expr* test = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
            (Expr*[]){ expr_copy(cons), expr_copy((Expr*)rule) }, 2));
        if (test->type == EXPR_SYMBOL && test->data.symbol.name == SYM_True) {
            kept = (Expr**)realloc(kept, (nk + 1) * sizeof(Expr*));
            kept[nk++] = expr_copy((Expr*)row);
        } else if (!(test->type == EXPR_SYMBOL && test->data.symbol.name == SYM_False)) {
            ok = false;
        }
        expr_free(test);
    }
    expr_free(pts); expr_free(cons); expr_free(sols);
    if (!ok) {
        for (size_t i = 0; i < nk; i++) expr_free(kept[i]);
        free(kept);
        return NULL;
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), kept, nk);
    free(kept);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Union), &out, 1));
}

/* ---- Inequations: equations conjoined with lhs != rhs -------------------- *
 *
 * Solve[eqns && u1 != v1 && ..., vars]: no specialist below accepts an
 * Unequal conjunct, and the zero-dimensional pre-pass decides each one exactly
 * or declines -- so an inequation whose value at a solution is symbolic
 * (Solve[{a x == b, x != 0}, x], issue #319) left the whole system
 * unevaluated.  Solve gives the GENERIC solution, and an inequation is a
 * generic condition like any other: the equations are solved alone, and each
 * inequation is substituted into each solution,
 *
 *   - the solution is dropped when the difference u - v vanishes identically
 *     there (zero_test_decide TRUE: Solve[{x^2 == a, x != Sqrt[a]}, x] keeps
 *     only -Sqrt[a]);
 *   - it is kept when the difference is non-zero, or depends on the free
 *     parameters or free variables and is not identically zero -- it then
 *     fails only on a measure-zero set (b/a != 0 fails only at b == 0), which
 *     Solve drops as it drops a != 0 from a x == b -> x -> b/a -- or when the
 *     zero test cannot decide.
 *
 * A periodic family x -> ConditionalExpression[x0 + p C[k], C[k] in Integers]
 * is exact in its integer parameter: the members where the inequation fails,
 * Reduce[u - v == 0, C[k], Integers], are excluded from the condition
 * (Sin[x] == 0 && x != 0 gives 2 Pi C[1] with C[1] != 0), and the family is
 * dropped when every member fails.
 *
 * A variable that no equation mentions is free; its component of the solution
 * set is full-dimensional, so the solutions of the other variables are given
 * with Solve::fulldim (and {{}} for inequations alone).  Over the Integers a
 * system of inequations alone is Solve::nsmet, unevaluated.
 *
 * Returns the owned solution List, or NULL to decline (some conjunct is not an
 * Equal / Unequal, no inequation, or Solve declines the equations). */

/* Append to *ne the difference of every pair of arguments of an Unequal
 * (x != y != z means pairwise distinct). */
static void ineq_push_pairs(const Expr* u, Expr*** ne, size_t* n, size_t* cap) {
    size_t m = u->data.function.arg_count;
    for (size_t i = 0; i < m; i++)
        for (size_t j = i + 1; j < m; j++) {
            if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *ne = (Expr**)realloc(*ne, *cap * sizeof(Expr*)); }
            (*ne)[(*n)++] = eval_and_free(sv_fn2(SYM_Plus, expr_copy(u->data.function.args[i]),
                                                 sv_neg(expr_copy(u->data.function.args[j]))));
        }
}

/* Sort the conjunct `c` (negated when `neg`) into equations eqs[] and
 * inequation differences ne[]: a nested And is spliced, a negated Or is the
 * And of the negations (!(x == 1 || x == 2) is x != 1 && x != 2), Not is
 * pushed inward.  False when some piece is neither an equation nor an
 * inequation. */
static bool ineq_split_conjunct(const Expr* c, bool neg, Expr*** eqs, size_t* neq, size_t* capq,
                                Expr*** ne, size_t* nne, size_t* cap) {
    if (sv_is_true(c) && !neg) return true;
    if (head_is(c, SYM_Not) && c->data.function.arg_count == 1)
        return ineq_split_conjunct(c->data.function.args[0], !neg, eqs, neq, capq, ne, nne, cap);
    if ((!neg && head_is(c, SYM_And)) || (neg && head_is(c, SYM_Or))) {
        for (size_t i = 0; i < c->data.function.arg_count; i++)
            if (!ineq_split_conjunct(c->data.function.args[i], neg, eqs, neq, capq, ne, nne, cap))
                return false;
        return true;
    }
    bool eq = head_is(c, SYM_Equal) && c->data.function.arg_count == 2;
    bool un = head_is(c, SYM_Unequal) && c->data.function.arg_count >= 2;
    if ((eq && !neg) || (un && neg && c->data.function.arg_count == 2)) {
        if (*neq == *capq) { *capq = *capq ? 2 * *capq : 4; *eqs = (Expr**)realloc(*eqs, *capq * sizeof(Expr*)); }
        (*eqs)[(*neq)++] = sv_fn2(SYM_Equal, expr_copy(c->data.function.args[0]),
                                  expr_copy(c->data.function.args[1]));
        return true;
    }
    if (un && !neg) { ineq_push_pairs(c, ne, nne, cap); return true; }
    if (eq && neg) {
        Expr* u = sv_fn2(SYM_Unequal, expr_copy(c->data.function.args[0]),
                         expr_copy(c->data.function.args[1]));
        ineq_push_pairs(u, ne, nne, cap);
        expr_free(u);
        return true;
    }
    return false;
}

/* Collect the distinct C[k]-style parameters (head `ph`) of `e` into ps (at
 * most `max`, borrowed).  Returns the count found (may exceed max). */
static size_t ineq_collect_params(const Expr* e, const char* ph, const Expr** ps, size_t n, size_t max) {
    if (!e || e->type != EXPR_FUNCTION) return n;
    if (head_is(e, ph) && e->data.function.arg_count == 1) {
        for (size_t i = 0; i < n && i < max; i++) if (expr_eq(ps[i], e)) return n;
        if (n < max) ps[n] = e;
        return n + 1;
    }
    if (e->data.function.head->type == EXPR_FUNCTION)
        n = ineq_collect_params(e->data.function.head, ph, ps, n, max);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        n = ineq_collect_params(e->data.function.args[i], ph, ps, n, max);
    return n;
}

/* True when `e` has a free symbol other than the C[k] parameters (head ph)
 * and the named constants: a free parameter or a free solve variable. */
static bool ineq_has_free_symbol(const Expr* e, const char* ph) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        return !(is_real_constant_symbol(n) || n == SYM_I || n == SYM_True || n == SYM_False
                 || n == SYM_Infinity || n == SYM_ComplexInfinity);
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, ph)) return false;
    if (e->data.function.head->type == EXPR_FUNCTION
        && ineq_has_free_symbol(e->data.function.head, ph)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ineq_has_free_symbol(e->data.function.args[i], ph)) return true;
    return false;
}

/* The integer members of a family where `V` (free of everything but the one
 * C[k] parameter `ck`) vanishes, decided by Reduce over the Integers on the
 * real and imaginary parts (C[k] stood in by a real scratch symbol, which
 * Reduce accepts as a variable): 1 = none (V != 0 throughout), 0 = every
 * member (drop the family), 2 = finitely many, *excl set to their exclusion
 * C[k] != c && ... (owned), -1 = undecided. */
static int ineq_family_members(const Expr* V, const Expr* ck, Expr** excl) {
    *excl = NULL;
    Expr* kv = mth_scratch_symbol("Solve$k");
    Expr* Vk = eval_and_free(internal_replace_all((Expr*[]){ expr_copy((Expr*)V),
        sv_fn2(SYM_Rule, expr_copy((Expr*)ck), expr_copy(kv)) }, 2));
    /* An identity in the integer parameter first (Cos[2 Pi k] - 1 is 0 for
     * every integer k), which Reduce over the Integers does not see. */
    {
        Expr* sv = eval_and_free(sv_fn2(SYM_Simplify, expr_copy(Vk),
            sv_fn2(SYM_Element, expr_copy(kv), expr_new_symbol(SYM_Integers))));
        ZeroTestResult zt = zero_test_decide(sv);
        bool constant = !mentions_any_solve_var(sv, kv);
        expr_free(sv);
        if (zt == ZERO_TEST_TRUE || (constant && zt == ZERO_TEST_FALSE)) {
            expr_free(Vk);
            expr_free(kv);
            return zt == ZERO_TEST_TRUE ? 0 : 1;
        }
    }
    Expr* re = eval_and_free(sv_fn1(SYM_ComplexExpand, sv_fn1(SYM_Re, expr_copy(Vk))));
    Expr* im = eval_and_free(sv_fn1(SYM_ComplexExpand, sv_fn1(SYM_Im, Vk)));
    mth_msg_suppress_push();
    Expr* z = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ sv_fn2(SYM_And, sv_fn2(SYM_Equal, re, expr_new_integer(0)),
                                   sv_fn2(SYM_Equal, im, expr_new_integer(0))),
                   expr_copy(kv), expr_new_symbol(SYM_Integers) }, 3));
    mth_msg_suppress_pop();
    int rc = -1;
    if (z->type == EXPR_SYMBOL && z->data.symbol.name == SYM_False) rc = 1;
    else if (z->type == EXPR_SYMBOL && z->data.symbol.name == SYM_True) rc = 0;
    else {
        /* kv == c, or an Or of them, with c an integer */
        size_t m = head_is(z, SYM_Or) ? z->data.function.arg_count : 1;
        bool ok = true;
        Expr** parts = (Expr**)malloc(m * sizeof(Expr*));
        size_t k = 0;
        for (size_t i = 0; i < m && ok; i++) {
            const Expr* d = head_is(z, SYM_Or) ? z->data.function.args[i] : z;
            if (!head_is(d, SYM_Equal) || d->data.function.arg_count != 2
                || !expr_eq(d->data.function.args[0], kv)
                || !expr_is_integer_like(d->data.function.args[1])) { ok = false; break; }
            parts[k++] = sv_fn2(SYM_Unequal, expr_copy((Expr*)ck),
                                expr_copy(d->data.function.args[1]));
        }
        if (ok && k > 0) {
            *excl = k == 1 ? parts[0] : expr_new_function(expr_new_symbol(SYM_And), parts, k);
            rc = 2;
        } else {
            for (size_t i = 0; i < k; i++) expr_free(parts[i]);
        }
        free(parts);
    }
    expr_free(z);
    expr_free(kv);
    return rc;
}

/* Conjoin `extra` (borrowed) to the condition of every ConditionalExpression
 * rule value in `row` (owned; returned, possibly rebuilt). */
static Expr* ineq_row_add_condition(Expr* row, const Expr* extra) {
    size_t n = row->data.function.arg_count;
    Expr** rs = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) {
        const Expr* r = row->data.function.args[j];
        const Expr* v = r->data.function.args[1];
        if (head_is(v, SYM_ConditionalExpression) && v->data.function.arg_count == 2) {
            Expr* c = eval_and_free(sv_fn2(SYM_And, expr_copy(v->data.function.args[1]),
                                           expr_copy((Expr*)extra)));
            rs[j] = sv_fn2(SYM_Rule, expr_copy(r->data.function.args[0]),
                           sv_fn2(SYM_ConditionalExpression, expr_copy(v->data.function.args[0]), c));
        } else {
            rs[j] = expr_copy((Expr*)r);
        }
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rs, n);
    free(rs);
    expr_free(row);
    return out;
}

static Expr* solve_with_inequations(const Expr* expr, const Expr* vars, const Expr* dom,
                                    Expr* const* optv, size_t nopt, const char* param_head) {
    const Expr* const* cs = &expr;
    size_t nc = 1;
    if (head_is(expr, SYM_And) || head_is(expr, SYM_List)) {
        cs = (const Expr* const*)expr->data.function.args;
        nc = expr->data.function.arg_count;
    }
    Expr** eqs = NULL;
    size_t neq = 0, capq = 0, nne = 0, cap = 0;
    Expr** ne = NULL;
    bool ok = true;
    for (size_t i = 0; i < nc && ok; i++)
        ok = ineq_split_conjunct(cs[i], false, &eqs, &neq, &capq, &ne, &nne, &cap);
    Expr* out = NULL;
    if (!ok || nne == 0) goto done;

    Expr* vlist = vars->type == EXPR_SYMBOL ? sv_fn1(SYM_List, expr_copy((Expr*)vars))
                                            : expr_copy((Expr*)vars);
    bool integers = dom && dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Integers;

    if (neq == 0) {
        /* Inequations alone: the complement of finitely many hypersurfaces. */
        if (integers) {
            if (!mth_msg_ifun_suppressed())          /* not from inside Reduce */
                mth_message("Solve", "nsmet", "This system cannot be solved with the methods "
                        "available to Solve. Try Reduce or FindInstance instead.");
            expr_free(vlist);
            goto done;
        }
        bool empty = false;
        for (size_t i = 0; i < nne && !empty; i++)
            empty = zero_test_decide(ne[i]) == ZERO_TEST_TRUE;
        if (empty) out = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        else {
            if (!mth_msg_ifun_suppressed())          /* moot from inside Reduce */
                mth_message("Solve", "fulldim", "The solution set contains a full-dimensional "
                            "component; use Reduce for complete solution information.");
            out = sv_fn1(SYM_List, expr_new_function(expr_new_symbol(SYM_List), NULL, 0));
        }
        expr_free(vlist);
        goto done;
    }

    /* The variables the equations mention are solved for; the others are free. */
    size_t nv = vlist->data.function.arg_count, nveq = 0;
    Expr** ve = (Expr**)malloc((nv ? nv : 1) * sizeof(Expr*));
    Expr* eqsys = neq == 1 ? expr_copy(eqs[0])
        : expr_new_function(expr_new_symbol(SYM_List), eqs, neq);
    if (neq > 1) for (size_t i = 0; i < neq; i++) eqs[i] = expr_copy(eqs[i]);  /* eqs[] stays owned */
    for (size_t i = 0; i < nv; i++)
        if (mentions_any_solve_var(eqsys, vlist->data.function.args[i]))
            ve[nveq++] = expr_copy(vlist->data.function.args[i]);
    bool free_vars = nveq > 0 && nveq < nv;
    Expr* vsolve;
    if (nveq == 0 || nveq == nv) {
        for (size_t i = 0; i < nveq; i++) expr_free(ve[i]);
        vsolve = expr_copy((Expr*)vars);
    } else {
        vsolve = expr_new_function(expr_new_symbol(SYM_List), ve, nveq);
    }
    free(ve);
    size_t na = 2 + (dom ? 1 : 0) + nopt, w = 0;
    Expr** sa = (Expr**)malloc(na * sizeof(Expr*));
    sa[w++] = eqsys;
    sa[w++] = vsolve;
    if (dom) sa[w++] = expr_copy((Expr*)dom);
    for (size_t i = 0; i < nopt; i++) sa[w++] = expr_copy(optv[i]);
    Expr* sols = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), sa, na));
    free(sa);
    expr_free(vlist);
    if (!head_is(sols, SYM_List)) { expr_free(sols); goto done; }

    size_t ns = sols->data.function.arg_count, nk = 0;
    Expr** kept = (Expr**)malloc((ns ? ns : 1) * sizeof(Expr*));
    for (size_t s = 0; s < ns && ok; s++) {
        const Expr* row = sols->data.function.args[s];
        if (!head_is(row, SYM_List)) { ok = false; break; }
        /* the substitution: each rule with a ConditionalExpression value read
         * as its body */
        size_t nr = row->data.function.arg_count;
        Expr** rules = (Expr**)malloc((nr ? nr : 1) * sizeof(Expr*));
        for (size_t j = 0; j < nr && ok; j++) {
            const Expr* r = row->data.function.args[j];
            if (!head_is(r, SYM_Rule) || r->data.function.arg_count != 2) { ok = false; nr = j; break; }
            const Expr* v = r->data.function.args[1];
            if (head_is(v, SYM_ConditionalExpression) && v->data.function.arg_count == 2)
                v = v->data.function.args[0];
            rules[j] = sv_fn2(SYM_Rule, expr_copy(r->data.function.args[0]), expr_copy((Expr*)v));
        }
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, nr);
        free(rules);
        if (!ok) { expr_free(rl); break; }
        Expr* nrow = expr_copy((Expr*)row);
        bool keep = true;
        for (size_t i = 0; i < nne && keep; i++) {
            Expr* V = eval_and_free(internal_replace_all((Expr*[]){ expr_copy(ne[i]), expr_copy(rl) }, 2));
            const Expr* ps[4];
            size_t np = ineq_collect_params(V, param_head, ps, 0, 4);
            if (np == 1 && !ineq_has_free_symbol(V, param_head)) {
                /* a family, exact in its integer parameter */
                Expr* excl = NULL;
                int m = ineq_family_members(V, ps[0], &excl);
                if (m == 0) keep = false;
                else if (m == 2) nrow = ineq_row_add_condition(nrow, excl);
                expr_free(excl);
            } else if (zero_test_decide(V) == ZERO_TEST_TRUE) {
                keep = false;   /* the inequation fails identically */
            }
            expr_free(V);
        }
        expr_free(rl);
        if (keep) kept[nk++] = nrow; else expr_free(nrow);
    }
    if (ok) {
        if (free_vars && nk > 0 && !mth_msg_ifun_suppressed())
            mth_message("Solve", "fulldim", "The solution set contains a full-dimensional "
                        "component; use Reduce for complete solution information.");
        out = expr_new_function(expr_new_symbol(SYM_List), kept, nk);
    } else {
        for (size_t i = 0; i < nk; i++) expr_free(kept[i]);
    }
    free(kept);
    expr_free(sols);

done:
    for (size_t i = 0; i < neq; i++) expr_free(eqs[i]);
    free(eqs);
    for (size_t i = 0; i < nne; i++) expr_free(ne[i]);
    free(ne);
    return out;
}

Expr* builtin_solve(Expr* res) {
    /* Its condition logic is written against Inequality: a same-operator
     * chain (0 <= x <= 10, parsed as LessEqual[0, x, 10]) is read as one. */
    { Expr* cc = solver_equations_call(res, 0); if (cc) return cc; }
    if (g_solve_depth == 0) { g_solve_ifun_fired = false; solveinv_params_reset(); }
    /* Every head[k] the problem mentions -- the unknowns included, before a
     * compound unknown such as C[1] is replaced by a placeholder -- is taken:
     * a generated parameter must not reuse one (issue #246). */
    solveinv_params_note(res);
    g_solve_depth++;
    Expr* r = builtin_solve_impl(res);
    if (g_solve_depth > 0) g_solve_depth--;
    if (g_solve_depth == 0) solveinv_params_reset();
    return r;
}

/* An equation between power series (a SeriesData side) is the conjunction of
 * its coefficient equations, one per power up to the lower order: rewrite each
 * such equation of the system (a bare equation, or one inside a List or And)
 * through LogicalExpand, which does exactly that (issue #215).  Without this
 * the system dispatch solved for the whole SeriesData as if it were a
 * variable.  Returns an owned copy of `sys`; *changed reports a rewrite. */
static bool solve_eq_has_series(const Expr* eq) {
    if (!head_is(eq, SYM_Equal)) return false;
    for (size_t i = 0; i < eq->data.function.arg_count; i++)
        if (head_is(eq->data.function.args[i], SYM_SeriesData)) return true;
    return false;
}
static Expr* solve_expand_series_eqs(const Expr* sys, bool* changed) {
    if (solve_eq_has_series(sys)) {
        Expr* le = expr_new_function(expr_new_symbol(SYM_LogicalExpand),
                                     (Expr*[]){ expr_copy((Expr*)sys) }, 1);
        Expr* r = eval_and_free(le);
        if (r && !expr_eq(r, sys)) { *changed = true; return r; }
        if (r) expr_free(r);
        return expr_copy((Expr*)sys);
    }
    if (head_is(sys, SYM_List) || head_is(sys, SYM_And)) {
        size_t n = sys->data.function.arg_count;
        bool any = false;
        for (size_t i = 0; i < n && !any; i++)
            any = solve_eq_has_series(sys->data.function.args[i]);
        if (!any) return expr_copy((Expr*)sys);
        /* a conjunction produced for an element is spliced into the List */
        size_t cap = n ? n : 1, m = 0;
        Expr** a = (Expr**)malloc(cap * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr* r = solve_expand_series_eqs(sys->data.function.args[i], changed);
            size_t k = head_is(r, SYM_And) ? r->data.function.arg_count : 1;
            if (m + k > cap) { while (m + k > cap) cap *= 2; a = (Expr**)realloc(a, cap * sizeof(Expr*)); }
            if (head_is(r, SYM_And)) {
                for (size_t j = 0; j < k; j++) a[m++] = expr_copy(r->data.function.args[j]);
                expr_free(r);
            } else {
                a[m++] = r;
            }
        }
        Expr* out = expr_new_function(expr_copy(sys->data.function.head), a, m);
        free(a);
        return out;
    }
    return expr_copy((Expr*)sys);
}

/* Copy the system before dispatch. A list is a conjunction, so an
 * identical pair of vector components contributes no equation (#320).
 * Keep the list shape for the usual one-variable unwrapping below. */
static Expr* solve_copy_system(Expr* sys) {
    if (!head_is(sys, SYM_List)) return expr_copy(sys);
    size_t n = sys->data.function.arg_count, keep = 0;
    Expr** args = sys->data.function.args;
    for (size_t i = 0; i < n; i++) {
        if (is_false(args[i])) return expr_new_symbol(SYM_False);
        if (!is_true(args[i])) keep++;
    }
    if (keep == n) return expr_copy(sys);
    if (!keep) return expr_new_symbol(SYM_True);
    Expr** a = malloc(keep * sizeof(*a));
    size_t j = 0;
    for (size_t i = 0; i < n; i++)
        if (!is_true(args[i])) a[j++] = expr_copy(args[i]);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, keep);
    free(a);
    return out;
}

static Expr* builtin_solve_impl(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;

    /* Series equations -> coefficient equations (issue #215); the rewritten
     * call is re-evaluated by the evaluator. */
    {
        bool changed = false;
        Expr* sys = solve_expand_series_eqs(res->data.function.args[0], &changed);
        if (changed) {
            Expr** na = (Expr**)malloc(argc * sizeof(Expr*));
            na[0] = sys;
            for (size_t i = 1; i < argc; i++) na[i] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), na, argc);
            free(na);
            return call;
        }
        expr_free(sys);
    }

    /* Walk trailing args, peeling options.  Position of first option
     * = end of positional args. */
    size_t pos_end = argc;
    while (pos_end > 0) {
        Expr* a = res->data.function.args[pos_end - 1];
        if (a->type == EXPR_FUNCTION
            && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && a->data.function.arg_count == 2
            && a->data.function.args[0]->type == EXPR_SYMBOL) {
            const char* name = a->data.function.args[0]->data.symbol.name;
            if (is_known_option_name(name)) {
                pos_end--;
                continue;
            }
            /* Trailing Rule[] that is not a recognised option name is
             * a syntax error in Solve -- bail. */
            if (!is_option_arg(a)) {
                /* shape is right (Rule[sym, _]) but name is wrong */
                warn_bad_option(res, a);
                return NULL;
            }
        }
        break;
    }

    /* Solve[eqns] and Solve[eqns, {}] solve for every variable the system
     * mentions: rewrite to the explicit form and let the evaluator run it.
     * A system with no variable at all (Solve[{}, {}], Solve[{2 == 2}]) is
     * decided outright: {{}} when every statement is True, {} when one is
     * False, unevaluated otherwise. */
    if (pos_end >= 1) {
        Expr* v1 = (pos_end >= 2) ? res->data.function.args[1] : NULL;
        bool implicit = (pos_end == 1)
            || (v1->type == EXPR_FUNCTION && v1->data.function.head->type == EXPR_SYMBOL
                && v1->data.function.head->data.symbol.name == SYM_List
                && v1->data.function.arg_count == 0);
        if (implicit) {
            Expr* vars_list = solve_implicit_vars(res->data.function.args[0]);
            if (vars_list->data.function.arg_count == 0) {
                expr_free(vars_list);
                return solve_constant_system(res->data.function.args[0]);
            }
            size_t skip = (pos_end == 1) ? 1 : 2;
            size_t nargs = argc - skip + 2;
            Expr** na = (Expr**)malloc(nargs * sizeof(Expr*));
            na[0] = expr_copy(res->data.function.args[0]);
            na[1] = vars_list;
            for (size_t i = skip; i < argc; i++)
                na[2 + i - skip] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), na, nargs);
            free(na);
            return call;
        }
    }

    /* Solve[eqns, vars, elims (, dom)]: a third argument that is not a domain
     * names variables to eliminate (issue #162). */
    if ((pos_end == 3 || pos_end == 4) && is_elimination_spec(res->data.function.args[2])
        && (pos_end == 3 || is_domain_symbol(res->data.function.args[3])))
        return solve_with_elimination(res, pos_end);

    /* Positional args: expr [, vars [, dom]] */
    if (pos_end < 2 || pos_end > 3) {
        if (pos_end < 2) return NULL;
        /* pos_end > 3: too many positional args before options.  */
        return NULL;
    }

    /* Parse options. */
    SolveOpts opts = {
        { false, false },                /* poly: cubics, quartics */
        { true, intern_symbol("C") },    /* inv: enabled, param_head */
        NULL,                            /* dom */
        NULL,                            /* modulus */
        false,                           /* verify_on */
        NULL                             /* assumptions */
    };
    for (size_t i = pos_end; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (is_option_arg(a)) apply_option(a, &opts);
    }

    /* Solve does not hold its args: both `expr` and `vars` arrive
     * already evaluated.  Take an owned copy of `expr` so the
     * downstream rationalisation/abs-zero rewrites can free-and-
     * replace it; `vars` and `dom` stay borrowed from `res`. */
    Expr* vars = res->data.function.args[1];
    Expr* dom  = (pos_end >= 3) ? res->data.function.args[2] : NULL;

    /* Mathematica-compatible bad-variable handling: emit `Solve::ivar`
     * and return unevaluated if `vars` is not a symbol or list of
     * symbols.  This is the path taken when a previously-assigned
     * OwnValue substitutes the variable to a non-symbol (most often a
     * number). */
    if (!is_valid_solve_vars(vars)) {
        warn_ivar(vars);
        return NULL;
    }

    /* A pole both sides share is kept as an inequation before anything
     * subtracts the sides (solve_canon_keep_poles).  Not under Modulus.  A
     * declined rewrite leaves the call as it was written. */
    if (!opts.modulus) {
        Expr* kp = solve_canon_keep_poles(res->data.function.args[0], vars, false);
        if (kp) {
            Expr** na = (Expr**)malloc(argc * sizeof(Expr*));
            na[0] = kp;
            for (size_t i = 1; i < argc; i++) na[i] = expr_copy(res->data.function.args[i]);
            Expr* r = eval_and_free(expr_new_function(expr_copy(res->data.function.head), na, argc));
            free(na);
            if (head_is(r, SYM_Solve)) { expr_free(r); return NULL; }
            return r;
        }
    }

    /* Element conditions naming every variable are the domain argument
     * (solve_canon_element_domain decides when the two mean the same). */
    {
        Expr *est = NULL, *edom = NULL;
        bool real_filter = false;
        if (solve_canon_element_domain(res->data.function.args[0], vars, dom, &est, &edom,
                                       &real_filter)) {
            size_t nargs = argc - pos_end + (edom ? 3 : 2);
            Expr** na = (Expr**)malloc(nargs * sizeof(Expr*));
            size_t w = 0;
            na[w++] = est;
            na[w++] = expr_copy(vars);
            if (edom) na[w++] = edom;
            for (size_t i = pos_end; i < argc; i++) na[w++] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), na, nargs);
            free(na);
            if (!real_filter) return call;
            /* The variables are real, the function values need not be: the
             * Complexes answer restricted to its real solutions. */
            Expr* cx = eval_and_free(call);
            return element_reals_filter(cx);
        }
    }

    /* A real n-th root Surd[g, n] of a variable-dependent g: one auxiliary
     * unknown per Surd, kept where it is the real root (solve_surd.h). */
    {
        Expr* sr = solve_surd(res, pos_end, vars, dom);
        if (sr) return sr;
    }

    /* Over the reals a sum of even-power monomials with coefficients of one
     * sign vanishes only where every monomial does: x^2 + y^2 == 0 is
     * x == 0 && y == 0 (audit Solve#4; the generic path parametrised x by
     * y and returned x -> +-Sqrt[-y^2], which is not real). */
    if (dom && dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Reals &&
        head_is(res->data.function.args[0], SYM_Equal) &&
        res->data.function.args[0]->data.function.arg_count == 2) {
        /* On the canonical spelling: (2 + Sqrt[3]) (x^2 + y^2) == 0 is
         * x^2 + y^2 == 0. */
        Expr* const* cvs = head_is(vars, SYM_List) ? vars->data.function.args : &vars;
        size_t cnv = head_is(vars, SYM_List) ? vars->data.function.arg_count : 1;
        Expr* ceq = solve_canon_equation(res->data.function.args[0], cvs, cnv, true);
        Expr* eq = ceq ? ceq : res->data.function.args[0];
        Expr* p = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                      (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                          (Expr*[]){ expr_copy(eq->data.function.args[0]),
                                     eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                         (Expr*[]){ expr_new_integer(-1),
                                                    expr_copy(eq->data.function.args[1]) }, 2)) }, 2)) }, 1));
        expr_free(ceq);
        bool sos = head_is(p, SYM_Plus) && p->data.function.arg_count >= 2;
        int sign = 0;
        size_t nt = sos ? p->data.function.arg_count : 0;
        Expr** mons = sos ? (Expr**)malloc(nt * sizeof(Expr*)) : NULL;
        for (size_t i = 0; i < nt && sos; i++) {
            Expr* t = p->data.function.args[i];
            size_t nf = head_is(t, SYM_Times) ? t->data.function.arg_count : 1;
            int ts = 1;
            Expr** fs = (Expr**)malloc(nf * sizeof(Expr*));
            size_t nm = 0;
            for (size_t j = 0; j < nf && sos; j++) {
                Expr* f = head_is(t, SYM_Times) ? t->data.function.args[j] : t;
                int64_t rn, rd;
                if (is_rational(f, &rn, &rd)) { if (rn < 0) ts = -ts; continue; }
                if (head_is(f, SYM_Power) && f->data.function.args[0]->type == EXPR_SYMBOL &&
                    f->data.function.args[1]->type == EXPR_INTEGER &&
                    f->data.function.args[1]->data.integer > 0 &&
                    f->data.function.args[1]->data.integer % 2 == 0) {
                    fs[nm++] = expr_copy(f);
                    continue;
                }
                sos = false;
            }
            if (sos && nm == 0) sos = false;          /* a constant term */
            if (sos && sign != 0 && ts != sign) sos = false;
            sign = ts;
            if (sos) mons[i] = (nm == 1) ? fs[0]
                             : expr_new_function(expr_new_symbol(SYM_Times), fs, nm);
            else for (size_t j = 0; j < nm; j++) expr_free(fs[j]);
            free(fs);
            if (!sos) { for (size_t j = 0; j < i; j++) expr_free(mons[j]); }
        }
        expr_free(p);
        if (sos) {
            Expr** eqs = (Expr**)malloc(nt * sizeof(Expr*));
            for (size_t i = 0; i < nt; i++)
                eqs[i] = expr_new_function(expr_new_symbol(SYM_Equal),
                             (Expr*[]){ mons[i], expr_new_integer(0) }, 2);
            free(mons);
            Expr* sys = expr_new_function(expr_new_symbol(SYM_List), eqs, nt);
            free(eqs);
            Expr** ca = (Expr**)malloc(sizeof(Expr*) * argc);
            ca[0] = sys;
            for (size_t j = 1; j < argc; j++) ca[j] = expr_copy(res->data.function.args[j]);
            /* a probe: a declined system leaves the generic path to answer */
            mth_msg_suppress_push();
            Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), ca, argc));
            mth_msg_suppress_pop();
            free(ca);
            if (r && head_is(r, SYM_List)) return r;
            if (r) expr_free(r);
        } else {
            free(mons);
        }
    }

    /* A disjunction is the union of its disjuncts' solution sets:
     * Solve[x == 1 || x == 2, x] is {{x -> 1}, {x -> 2}} (audit Solve#5).
     * Each disjunct is solved by its own Solve call with the same variables,
     * domain and options; one that stays unevaluated leaves the whole call
     * unevaluated (no partial answer). */
    if (head_is(res->data.function.args[0], SYM_Or)) {
        Expr* disj = res->data.function.args[0];
        size_t nd = disj->data.function.arg_count;
        Expr** parts = (Expr**)malloc(sizeof(Expr*) * (nd ? nd : 1));
        size_t got = 0;
        bool ok = true;
        for (size_t i = 0; i < nd && ok; i++) {
            Expr** ca = (Expr**)malloc(sizeof(Expr*) * argc);
            ca[0] = expr_copy(disj->data.function.args[i]);
            for (size_t j = 1; j < argc; j++) ca[j] = expr_copy(res->data.function.args[j]);
            Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), ca, argc));
            free(ca);
            if (!r || !head_is(r, SYM_List)) { ok = false; if (r) expr_free(r); break; }
            parts[got++] = r;
        }
        Expr* out_or = NULL;
        if (ok) {
            Expr* joined = expr_new_function(expr_new_symbol(SYM_Join), parts, got);
            out_or = eval_and_free(expr_new_function(expr_new_symbol(SYM_DeleteDuplicates),
                                                     &joined, 1));
        } else {
            for (size_t i = 0; i < got; i++) expr_free(parts[i]);
        }
        free(parts);
        return out_or;
    }

    Expr* expr = solve_copy_system(res->data.function.args[0]);
    /* {eqn} in ONE variable is eqn: it goes down the same path as the bare
     * equation (the List branch is the system dispatch, which has no
     * transcendental solver -- Solve[{Log[y] == 3}, y] stayed unevaluated).
     * Several variables keep the system dispatch's own conventions. */
    bool one_var = vars->type == EXPR_SYMBOL
        || (vars->type == EXPR_FUNCTION && vars->data.function.head->type == EXPR_SYMBOL
            && vars->data.function.head->data.symbol.name == SYM_List
            && vars->data.function.arg_count == 1);
    while (one_var && expr->type == EXPR_FUNCTION && expr->data.function.head->type == EXPR_SYMBOL
           && expr->data.function.head->data.symbol.name == SYM_List
           && expr->data.function.arg_count == 1) {
        /* expr_copy is a reference-count bump, so `expr` may be the very List node
         * still owned by `res`: take a counted reference to the element instead of
         * stealing it (NULLing args[0] here mutated the caller's input, and a
         * declined Solve then printed as Solve[{Null}, x]). */
        Expr* inner = expr_copy(expr->data.function.args[0]);
        expr_free(expr);
        expr = inner;
    }

    /* Compound-variable pre-pass: every non-symbol entry in `vars` is
     * substituted with a fresh internal symbol throughout `expr` so
     * the dispatch specialists -- which only understand symbol
     * variables -- can run.  The substitution is reversed on the
     * result so the user sees `{{Dt[y] -> ...}}` (etc.) verbatim. */
    /* One slot per variable (a bare compound variable needs one). */
    size_t n_var_slots = (vars->type == EXPR_FUNCTION) ? vars->data.function.arg_count : 1;
    SolveVarSub* subs = (SolveVarSub*)malloc(sizeof(SolveVarSub) * (n_var_slots ? n_var_slots : 1));
    Expr* vars_subst = NULL;
    size_t n_subs = collect_and_subst_compound_vars(
        vars, &expr, subs, &vars_subst);
    vars = vars_subst;  /* dispatch sees the symbol-only spec */

    /* A compound unknown that survives the substitution occurs only inside an
     * operator binding one of its symbols: no specialist can isolate it, so
     * Solve stays unevaluated (#252). */
    for (size_t i = 0; i < n_subs; i++) {
        if (occurs_anywhere(expr, subs[i].original)) {
            expr_free(expr);
            expr_free(vars_subst);
            free(subs);
            return NULL;
        }
    }

    /* Approximate-number preprocessing: if the equation system contains
     * any inexact numeric leaf, force-rationalise it so the downstream
     * specialists (polynomial / linear-system) -- which assume exact
     * arithmetic -- can run.  The result is numericalised back at the
     * tail so the user observes inexact-in / inexact-out semantics
     * consistent with Integrate and the exact-symbolic builtins
     * (Apart, Cancel, Together, Factor, ...).
     *
     * The scan also captures the *minimum* precision (in bits) across
     * every inexact leaf: that precision is then used both as the
     * rationalisation tolerance and as the precision of the final
     * numericalised result, so a 100-bit MPFR input flows back out at
     * 100 bits, a mixed Real + MPFR input drops to the lower 53 bits,
     * etc.  The vars argument (always a symbol or a list of symbols)
     * is never touched. */
    CommonInexactInfo inexact = common_scan_inexact(expr);
    if (inexact.has_inexact) {
        Expr* rationalised = common_rationalize_input(expr, inexact.min_bits);
        expr_free(expr);
        expr = rationalised;
    }

    /* The canonical spelling (solve_canon.h): every equation lhs == rhs
     * becomes T == F with the variable-free scale divided out, constant
     * factors distributed at every depth and a polynomial in one kernel
     * expanded, so equivalent spellings reach the same specialist.  Not under
     * Modulus, where dividing by a rational scale is not an identity. */
    bool nested_list = false;
    if (head_is(res->data.function.args[0], SYM_List))
        for (size_t i = 0; i < res->data.function.args[0]->data.function.arg_count; i++)
            if (head_is(res->data.function.args[0]->data.function.args[i], SYM_List))
                nested_list = true;
    /* A nested list {{x^2 == 4, x < 0}} is no system of equations and
     * inequalities (the reference leaves it unevaluated): left as it is. */
    if (!opts.modulus && !nested_list) {
        bool changed = false;
        Expr* canon = solve_canon_statement(expr, vars, true, &changed);
        expr_free(expr);
        expr = canon;
    }

    /* True/False short-circuits regardless of the var shape.
     *   True  -> {{}}   (tautology: full-dimensional solution set)
     *   False -> {}     (contradiction: no solutions)             */
    Expr* out = NULL;
    Expr* verify_eq = NULL;   /* owned copy of the equation for VerifySolutions */
    Expr* reals_assume = NULL; /* Reals: the parameter condition the equation forces */
    Expr* param_constraint = NULL; /* Reals: the statement's parameter-only conjuncts */
    bool integer_prepass_used = false;  /* solveint returned a (possibly empty) answer */
    bool lone_multivar_int_eq = false;  /* Integers + lone Equal in >= 2 vars */
    bool int_has_params = false;        /* Integers + a free parameter symbol */
    if (expr->type == EXPR_SYMBOL && expr->data.symbol.name == SYM_True) {
        Expr* empty = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        out = expr_new_function(expr_new_symbol(SYM_List),
                                (Expr*[]){ empty }, 1);
        expr_free(expr);
        expr_free(vars_subst);
        free(subs);
        return out;
    }
    if (expr->type == EXPR_SYMBOL && expr->data.symbol.name == SYM_False) {
        out = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        expr_free(expr);
        expr_free(vars_subst);
        free(subs);
        return out;
    }

    /* Easy-case: Abs[u] == 0  -->  u == 0.  Lets the polynomial
     * dispatch solve u directly without seeing the non-polynomial Abs
     * head.  Mirrors Maxima's easy-cases `mabs` branch.  Only the bare
     * `Abs[u] == 0` shape is rewritten -- products and powers of Abs
     * are intentionally left to the standard dispatch. */
    {
        Expr* rewritten = try_abs_zero_rewrite(expr);
        if (rewritten) {
            expr_free(expr);
            expr = rewritten;
        }
    }

    /* Modulus pre-pass: Solve[poly == 0, x, Modulus -> p] solves over
     * the finite ring Z/pZ, a different value domain from the ordinary
     * characteristic-0 dispatch (whose radical / Cardano / Root[]
     * machinery is meaningless mod p).  It must therefore run before
     * dispatch and, on refusal (systems, multivariable, non-polynomial,
     * or an out-of-range modulus), return NULL so Solve stays
     * unevaluated -- never silently discarding the Modulus option.  The
     * result flows through the shared unsubst / numericalise tail (which
     * is a no-op for the integer residues modular solving returns). */
    if (opts.modulus) {
        out = solvemod_solve_modular(expr, vars, dom, opts.modulus);
        expr_free(expr);
        goto solve_finish;
    }

    /* Integer-domain (Diophantine) pre-pass: Solve[eqns && constraints,
     * vars, Integers].  Runs before the ordinary dispatch because the
     * default machinery cannot separate inequality constraints from
     * equations (an And of Greater[] conjuncts is otherwise mis-routed to
     * the linear/nonlinear system solvers, which refuse it).  Returns a
     * finite solution list, the empty List for a provably empty set, or
     * NULL to decline -- in which case we fall through to the ordinary
     * dispatch (so a bare Solve[x^2 == 4, x, Integers] still works via the
     * polynomial specialist + the integer-restriction filter below). */
    if (dom && dom->type == EXPR_SYMBOL
        && dom->data.symbol.name == SYM_Integers) {
        Expr* iout = solveint_solve_integer(expr, vars, dom);
        if (iout) {
            integer_prepass_used = true;
            expr_free(expr);
            out = iout;
            goto solve_finish;
        }
        /* A transcendental equation with side relations (Sin[Pi x/2] == 1 &&
         * 0 < x < 10): its integer members that satisfy them. */
        if (vars->type == EXPR_SYMBOL) {
            Expr* cout = solve_int_eq_constrained(expr, vars);
            if (cout) {
                integer_prepass_used = true;
                expr_free(expr);
                out = cout;
                goto solve_finish;
            }
        }
        /* solveint declined.  Remember whether this was a lone multivariable
         * equation so the shared tail can suppress a spurious `{}` fabricated
         * by the Complexes-oriented parametric dispatch (see the guard at
         * solve_finish). */
        lone_multivar_int_eq = is_single_multivar_equation(expr, vars);
        int_has_params = has_free_parameter(expr, vars);
    }

    /* Parameter-only conjuncts over the Reals (Solve[x^2 == a && a > 1, x,
     * Reals]): the rest is solved alone and the conjuncts become a condition
     * of every solution, decided with the reality conditions at the Reals
     * funnel (the reference's ConditionalExpression[+-Sqrt[a], a > 1]).  No
     * specialist accepts a relation free of the variables, so these stayed
     * unevaluated. */
    if (dom && dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Reals
        && g_solve_paramcons_depth == 0) {
        Expr* rest = NULL;
        if (split_param_constraints(expr, vars, &rest, &param_constraint)) {
            size_t nopt = argc - pos_end;
            Expr** ca = (Expr**)malloc((3 + nopt) * sizeof(Expr*));
            ca[0] = rest;
            ca[1] = expr_copy(vars);
            ca[2] = expr_copy(dom);
            for (size_t i = 0; i < nopt; i++) ca[3 + i] = expr_copy(res->data.function.args[pos_end + i]);
            Expr* call = expr_new_function(expr_new_symbol(SYM_Solve), ca, 3 + nopt);
            free(ca);
            g_solve_paramcons_depth++;
            Expr* r = eval_and_free(call);
            g_solve_paramcons_depth--;
            if (head_is(r, SYM_List)) {
                expr_free(expr);
                out = r;
                goto solve_finish;
            }
            expr_free(r);
            expr_free(param_constraint);
            param_constraint = NULL;
        }
    }

    /* One equation with a periodic family of solutions, and side relations
     * selecting finitely many members (Exp[I x] == 1 && 0 <= x <= 13):
     * intersect each family with the relations over the integer parameter.
     * Ahead of the zero-dimensional pre-pass (which keeps only the principal
     * member) and the Reduce routes (which read every relation as forcing a
     * real variable): Exp[x] == 1 && -10 < Im[x] < 10 lost its members
     * +-2 Pi I. */
    if (vars->type == EXPR_SYMBOL && family_equation_plain(expr, vars)) {
        Expr* fout = solve_family_constrained(expr, vars, dom);
        if (fout) { expr_free(expr); out = fout; goto solve_finish; }
    }

    /* Equations-with-constraints pre-pass (Complexes / Reals): Solve[eqns &&
     * ineqs, vars] where the equational subsystem is zero-dimensional.  Like
     * the Integers pre-pass above, the ordinary system specialists refuse an
     * And that mixes Equal with Less/Greater/Unequal, so separate the two:
     * solve the zero-dimensional equations and keep only the branches that
     * satisfy the side relations (and, over the Reals, are real), decided
     * exactly with the algebraic-number oracle.  Declines (NULL) for a
     * positive-dimensional or non-polynomial system, or when there is no side
     * constraint at all, in which case we fall through to the ordinary
     * dispatch. */
    {
        /* Give only this pre-pass a conjunction. Keep the original list for
         * the other specialists if the pre-pass declines. */
        Expr* conj = NULL;
        if (head_is(expr, SYM_List) && is_mixed_relation_list(res->data.function.args[0])) {
            conj = expr_unshare(expr_copy(expr));
            if (conj && conj != expr) {
                expr_free(conj->data.function.head);
                conj->data.function.head = expr_new_symbol(SYM_And);
            }
        }
        Expr* cout = reduce_zerodim_solve(conj ? conj : expr, vars, dom, &opts.poly);
        expr_free(conj);
        if (cout) { expr_free(expr); out = cout; goto solve_finish; }
    }

    /* Piecewise heads of the variables (Abs, Max, Min, Sign, UnitStep,
     * Piecewise, Clip): no specialist below splits on their cases, while
     * Reduce does, so Solve reuses Reduce and reads its finite answer back as
     * rules (Solve[Abs[x - 3] + Abs[x + 1] == 10, x, Integers] stayed
     * unevaluated while Reduce gave x == -4 || x == 6). */
    {
        Expr* pout = solve_piecewise_via_reduce(expr, vars, dom);
        if (pout) { expr_free(expr); out = pout; goto solve_finish; }
    }

    /* One periodic equation conjoined with bounds over the Reals. */
    {
        Expr* pout = solve_periodic_region_via_reduce(expr, vars, dom);
        if (pout) { expr_free(expr); out = pout; goto solve_finish; }
    }

    /* Equations and inequations the pre-passes above did not decide (an
     * inequation symbolic at a solution, a positive-dimensional or periodic
     * solution set): the equations solved alone, each inequation a generic
     * condition on the solutions (issue #319). */
    {
        Expr* iout = solve_with_inequations(expr, vars, dom, res->data.function.args + pos_end,
                                            argc - pos_end, opts.inv.param_head);
        if (iout) { expr_free(expr); out = iout; goto solve_finish; }
    }

    /* VerifySolutions -> True: snapshot the (substituted / rationalised)
     * equation now, before dispatch frees `expr`, so the post-dispatch
     * PossibleZeroQ filter can back-substitute against it. */
    if (opts.verify_on) verify_eq = expr_copy(expr);

    /* Over the Reals, f(x) == g with f real at every real x forces g real
     * (Sinh[x] == Sqrt[a] needs a >= 0): the family collapse below decides
     * parametric offsets under that condition. */
    if (dom && dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Reals
        && vars->type == EXPR_SYMBOL && head_is(expr, SYM_Equal))
        reals_assume = reduce_reals_rhs_assumption(expr, vars);

    /* Dispatch.
     *
     *   Multi-var single Equal  ->  linear-system specialist.
     *   And/List of Equals      ->  linear-system specialist.
     *   Single var single Equal ->  polynomial-equality specialist.
     *
     * The linear-system specialist canonicalises each equation to
     * `lhs - rhs` itself and returns NULL when the input is non-affine
     * in the vars, in which case we leave Solve unevaluated. */
    bool conj = is_conjunction_of_equations(expr);
    bool multi_var = is_multi_var_list(vars);

    if (conj || multi_var) {
        /* The linear-system specialist wants `vars` as a List of
         * symbols.  When the caller passed a bare symbol, wrap it. */
        Expr* vars_list = NULL;
        if (vars->type == EXPR_SYMBOL) {
            vars_list = wrap_in_list(vars);
        } else {
            vars_list = expr_copy(vars);
        }
        out = solvelinsys_solve_linear_system(expr, vars_list, dom);
        /* A single non-affine equation in several variables is
         * underdetermined but still expressible as explicit rules for
         * one variable (x y == 1 -> {{x -> 1/y}}); try that before the
         * Gröbner specialist, which would refuse it as positive-
         * dimensional.  Only fires for a lone Equal, never a conjunction. */
        if (!out) {
            out = try_single_eq_multivar(expr, vars_list, dom, &opts.poly);
        }
        /* Remaining non-affine systems fall through to the nonlinear
         * specialist, which solves zero-dimensional polynomial systems
         * via a lex Gröbner basis and triangular back-substitution.
         * `expr` and `vars_list` are still owned here and borrowed by
         * the call. */
        if (!out) {
            out = solvenlsys_solve_nonlinear_system(expr, vars_list, dom,
                                                    &opts.poly);
        }
        /* A system with a variable inside a transcendental or radical kernel
         * is no algebraic specialist's (both declined): eliminate one
         * variable at a time through the single-equation solvers. */
        /* A zero-product equation in the system: solve branch by branch. */
        if (!out && conj && opts.inv.enabled)
            out = solve_system_product_split(expr, vars_list, dom);
        if (!out && conj && head_is(vars_list, SYM_List)) {
            Expr* const* vs = vars_list->data.function.args;
            size_t nv = vars_list->data.function.arg_count;
            bool all_syms = nv > 0;
            for (size_t i = 0; i < nv && all_syms; i++)
                all_syms = vs[i]->type == EXPR_SYMBOL;
            if (all_syms && elim_var_in_kernel(expr, vs, nv)) {
                size_t nargs = res->data.function.arg_count;
                out = solve_by_elimination(expr->data.function.args,
                                           expr->data.function.arg_count, vs, nv,
                                           res->data.function.args + 2,
                                           nargs > 2 ? nargs - 2 : 0);
            }
        }
        expr_free(vars_list);
        expr_free(expr);
    } else {
        /* Single-variable path. */
        Expr* var = NULL;
        if (!classify_single_var(vars, &var)) {
            expr_free(expr);
            expr_free(vars_subst);
            free(subs);
            expr_free(verify_eq);
            expr_free(reals_assume);
            return NULL;
        }

        if (expr->type == EXPR_FUNCTION
            && expr->data.function.head->type == EXPR_SYMBOL
            && expr->data.function.head->data.symbol.name == SYM_Equal
            && expr->data.function.arg_count == 2) {
            /* Inside a zero-product split over the Complexes a transcendental
             * factor takes its principal inverse values; a zero product itself
             * is split factor by factor (issues #164, #165). */
            if (g_solve_principal > 0 && opts.inv.enabled)
                out = solve_principal_single(expr, var);
            /* A factor that is a rational function of one exponential
             * generator (E^(I x) - E^(-I x), Sin[x] - Cos[x]): the principal
             * value of each generator root, as for a single kernel. */
            if (!out && g_solve_principal > 0 && opts.inv.enabled) {
                out = solvetrig_solve_exp_principal(expr, var);
                if (out) solve_ifun_note_incomplete();
                if (out && !mth_msg_ifun_suppressed() && solve_ifun_claim())
                    mth_message("Solve", "ifun",
                        "Inverse functions are being used by Solve, "
                        "so some solutions may not be found; "
                        "use Reduce for complete solution information.");
            }
            if (!out && opts.inv.enabled)
                out = solve_zero_product(expr, var, dom);
            if (!out)
                out = solvepoly_solve_polynomial_equality(expr, var, dom, &opts.poly);
            /* Over the Integers the transcendental solvers below answer over
             * the Complexes (tdom = NULL) and their families a + p C[k] are
             * then intersected with Z exactly (solve_intfam_restrict): handing
             * them the Integers domain made the inner x == 2 Pi C[1] step drop
             * every family, so Solve[Sin[x] == 0, x, Integers] returned {}.
             * The reference reports no Solve::ifun for an integer answer, so
             * the message is pre-claimed. */
            bool int_dom = dom && dom->type == EXPR_SYMBOL
                        && dom->data.symbol.name == SYM_Integers;
            Expr* tdom = int_dom ? NULL : dom;
            bool from_poly = out != NULL, from_trans = false;
            if (!out && int_dom) g_solve_ifun_fired = true;
            /* Exponentials of numeric bases keep their exact Integers path in
             * solveinv (independence of the basis logarithms decides the
             * rational solutions, e.g. 2^(x^2) == 16 -> x = +-2, whose
             * Complexes families are not affine in C[k]). */
            if (!out && int_dom && opts.inv.enabled) {
                Expr* resid = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(expr->data.function.args[0]),
                               expr_new_function(expr_new_symbol(SYM_Times),
                                   (Expr*[]){ expr_new_integer(-1),
                                              expr_copy(expr->data.function.args[1]) }, 2) }, 2));
                ExplogLinear L;
                if (explog_linearize(resid, var, &L)) {
                    explog_linear_free(&L);
                    out = solveinv_solve_inverse_equality(expr, var, dom, &opts.inv);
                    from_poly = out != NULL;    /* already an integer answer */
                }
                expr_free(resid);
            }
            /* Polynomial specialist returns NULL when the equation is
             * not a polynomial in `var` -- typically because it carries
             * a transcendental head over var (Sin, Log, ...) or radical
             * subterms (Sqrt, x^(p/q), nested radicals).  Try the
             * inverse-function specialist first (cheap if no peelable
             * head is present), then the radicals specialist. */
            if (!out && opts.inv.enabled
                && solveinv_looks_invertible(expr, var)) {
                out = solveinv_solve_inverse_equality(
                    expr, var, tdom, &opts.inv);
            }
            /* Argument-pair reducer (primary trig path): generalized
             * two-argument equations f[A(y)] +/- g[B(y)] == c that the
             * single-peel isolator declines (>1 var term).  Sum-to-product
             * / reciprocal reduction with a pole gate; handles symbolic
             * coefficients and yields clean periodic output. */
            if (!out && opts.inv.enabled
                && solvetrigpair_looks_applicable(expr, var)) {
                out = solvetrigpair_solve(expr, var, tdom, &opts.inv);
            }
            /* Trig canonicalisation fallback: TrigToExp polynomial-in-u
             * for equations whose arguments are integer multiples of a
             * single variable (Sin[3x]-Sin[x]==0), and the generalized
             * exponential-generator cases the pair reducer declines. */
            if (!out && opts.inv.enabled
                && solvetrig_has_trig(expr, var)) {
                out = solvetrig_solve_trig_equality(
                    expr, var, tdom, &opts.inv);
            }
            /* Polynomial in a single transcendental kernel g(x) -- e.g.
             * E^(2x)-3E^x+2 (u=E^x) or Log[x]^2-3Log[x]+2 (u=Log[x]):
             * substitute u=g(x), solve the polynomial, unwind each root
             * through the inverse-function peel.  Runs after the single-
             * peel and multi-trig passes have declined. */
            if (!out && opts.inv.enabled) {
                out = solvetrig_solve_poly_in_kernel(
                    expr, var, tdom, &opts.inv);
            }
            from_trans = out != NULL && !from_poly;
            if (!out) {
                out = solverad_solve_radicals_equality(expr, var, dom);
            }
            if (out && from_trans && int_dom) {
                out = solve_intfam_restrict(out);
                if (!out) {                 /* membership undecided: unevaluated */
                    expr_free(expr);
                    expr_free(vars_subst);
                    free(subs);
                    expr_free(verify_eq);
                    expr_free(reals_assume);
                    return NULL;
                }
            }
        }
        expr_free(expr);
    }

solve_finish:
    /* VerifySolutions -> True: drop solutions that fail back-substitution.
     * Runs before the unsubst / numericalise tail, while `out` and
     * `verify_eq` are both in the specialists' substituted / exact form. */
    if (verify_eq) {
        if (out) out = verify_solutions_filter(out, verify_eq);
        expr_free(verify_eq);
        verify_eq = NULL;
    }

    /* Over the Integers, snapshot whether the raw dispatch answer was a
     * positive-dimensional parametric family BEFORE the reals/integers filters
     * can empty it.  A subsequent collapse to `{}` is then not a proof of no
     * solutions but the Complexes/Reals parametric answer failing the integer
     * test for its free parameter -- see the guard below.  Only meaningful
     * when the integer pre-pass declined (a genuine solveint `{}` is a proof). */
    bool parametric_int_family =
        (out && dom && dom->type == EXPR_SYMBOL
         && dom->data.symbol.name == SYM_Integers && !integer_prepass_used)
        ? solution_set_is_parametric(out, vars) : false;

    /* Reals-domain reality filter.  A radical / polynomial / system
     * specialist can hand back Root[] objects (or Root tuples) that are
     * complex -- e.g. the two extraneous branches of Sqrt[x] + 3 x^(1/3) == 5,
     * or the complex roots of an irreducible cubic/quintic.  Over Reals (and
     * its subsets Integers / Rationals) those are not solutions.  Running the
     * drop here, at the shared post-dispatch funnel, covers every specialist
     * uniformly (single-variable and systems alike) and complements the
     * radical solver's own satisfaction check, which handles the default
     * Complexes domain.  Conservative: only *provably* non-real values are
     * dropped, so symbolic / parametric real answers survive. */
    if (out && dom && dom->type == EXPR_SYMBOL
        && (dom->data.symbol.name == SYM_Reals
            || dom->data.symbol.name == SYM_Integers
            || dom->data.symbol.name == SYM_Rationals)) {
        /* Periodic families first: an inverse-function family a + b C[k] is
         * not a provably non-real VALUE, so the filter below keeps it whole --
         * Solve[Sinh[x - 1] == 0, x, Reals] used to return the complex
         * families 1 + 2 I Pi C[1] and 1 + I Pi + 2 I Pi C[1].  Collapse each
         * to its real members (the one integer member of an imaginary-period
         * family, the whole of a real family, nothing for Sin[x] == 2) with
         * Reduce's collapse, which also conjoins a parametric offset's reality
         * condition (Sin[x] == a -> -1 <= a <= 1).  It declines (NULL) when
         * some value's reality is undecided; the answer is then kept as it was. */
        if (head_is(out, SYM_List)) {
            Expr* coll = reduce_collapse_reals_assuming(expr_copy(out), true, reals_assume);
            if (coll) { expr_free(out); out = coll; }
        }
        out = filter_reals_solutions(out);
    }
    expr_free(reals_assume);
    reals_assume = NULL;

    /* Over the Reals every parameter is real, and a value with parameters is
     * real for all, some or none of their values: drop a row that is never
     * real (Solve[(x - a)^2 + 1 == 0, x, Reals] gave the roots a +- I, and
     * Integrate read them as poles), condition one that is real only somewhere
     * (Solve[x^2 == a, x, Reals] is ConditionalExpression[+-Sqrt[a], a >= 0]),
     * under the assumptions (Assumptions, else $Assumptions) and the
     * statement's parameter-only conjuncts. */
    if (out && dom && dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Reals
        && head_is(out, SYM_List)) {
        Expr* assume = solve_effective_assumptions(opts.assumptions);
        out = reduce_reals_param_rows(out, assume, param_constraint, opts.inv.param_head);
        expr_free(assume);
    }
    expr_free(param_constraint);
    param_constraint = NULL;

    /* Integers-domain: additionally drop any binding to a provably-non-integer
     * value.  The dedicated integer solver already emits only integers, so this
     * mainly backstops the fall-through polynomial path (e.g. Solve[2 x == 3,
     * x, Integers] -> {}, Solve[x^2 == 2, x, Integers] -> {}). */
    if (out && dom && dom->type == EXPR_SYMBOL
        && dom->data.symbol.name == SYM_Integers) {
        out = filter_integers_solutions(out);
    }

    /* Spurious-`{}` guard (correctness).  When solveint DECLINED and the
     * Complexes-oriented dispatch produced a positive-dimensional parametric
     * answer over the Integers, any empty result reaching here is not a proof
     * of no solutions -- it is the closed-form root / free-parameter family
     * failing the integer test.  Two shapes reach it: a lone multivariable
     * equation (y^2 == x^3 - 2, y == x^2, ...) and an underdetermined linear
     * *system* ({x + 2 y + 3 z == 10, x - y + z == 2} -> parametric in x,
     * which the integer filter emptied to a silent wrong `{}`).  Leave Solve
     * unevaluated instead -- an unproven `{}` would be a silent wrong answer,
     * and these families do have integer points.  (A legitimate solveint `{}`
     * took the `goto solve_finish` above with integer_prepass_used set, so it
     * is never touched here; a fully-determined concrete set that filters to
     * `{}` is a real proof and is not flagged parametric.) */
    if (out && !integer_prepass_used
        && (lone_multivar_int_eq || parametric_int_family || int_has_params)
        && out->type == EXPR_FUNCTION
        && out->data.function.head->type == EXPR_SYMBOL
        && out->data.function.head->data.symbol.name == SYM_List
        && out->data.function.arg_count == 0) {
        expr_free(out);
        expr_free(vars_subst);
        free(subs);
        return NULL;
    }

    /* If we rationalised the input, round-trip the bindings back to
     * floating-point at the original (minimum) precision.  The
     * traversal recurses through List / Rule so {{x -> 1/2}} comes out
     * as {{x -> 0.5}}.  It runs BEFORE the unsubst pass below, while a
     * compound unknown such as f[2] is still its fresh placeholder
     * symbol: N would otherwise rewrite it to f[2.0] on the rule LHS
     * (and inside a parametric RHS), so `f[2] /. sol` would no longer
     * match (#176).  When
     * the original inputs were MPFR at > 53 bits, the result also
     * carries MPFR precision. */
    if (inexact.has_inexact && out) {
        /* The generated integer parameters C[k] are names, not numbers of the
         * answer: shield them so N does not turn C[1] into C[1.0]. */
        Expr* shielded = shield_params(out, opts.inv.param_head, true);
        Expr* numeric = common_numericalize_result(shielded, inexact.min_bits);
        expr_free(shielded);
        expr_free(out);
        out = shield_params(numeric, opts.inv.param_head, false);
        expr_free(numeric);
    }

    /* Unsubst pass: if we substituted any compound variables with
     * fresh symbols on the way in, restore the user's original
     * expression in every Rule LHS (and anywhere else the fresh
     * symbol leaked through). */
    if (n_subs > 0 && out) {
        Expr* restored = unsubst_compound_vars(out, subs, n_subs);
        expr_free(out);
        out = restored;
    }
    expr_free(vars_subst);
    free(subs);

    /* A rule whose right side still names its unknown is no solution. */
    if (out && solution_restates_unknown(out)) {
        expr_free(out);
        return NULL;
    }

    return out;  /* evaluator frees res on non-NULL return */
}

/* ------------------------------------------------------------------ *
 *  Init.                                                              *
 * ------------------------------------------------------------------ */

void solve_init(void) {
    symtab_add_builtin("Solve", builtin_solve);
    roots_init();
    tc_register_unwind_counter(&g_solve_depth);
    tc_register_unwind_counter(&g_solve_piecewise_depth);
    tc_register_unwind_counter(&g_solve_paramcons_depth);
    tc_register_unwind_counter(&g_solve_principal);
    SymbolDef* def = symtab_get_def("Solve");
    if (def) def->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Solve",
        "Solve[expr, vars]\n"
        "\tAttempts to solve the equation or system expr for the\n"
        "\tvariables vars.\n"
        "Solve[expr]  |  Solve[expr, {}]\n"
        "\tSolves for every variable expr mentions.\n"
        "Solve[expr, vars, elims]  |  Solve[expr, vars, elims, dom]\n"
        "\tEliminates the variables elims (a symbol or list) and solves\n"
        "\tthe remaining system for vars.\n"
        "Solve[expr, vars, dom]\n"
        "\tSolves over the domain dom.  Default Complexes; Reals filters\n"
        "\tdown to real roots via per-degree discriminant and sign tests;\n"
        "\tIntegers finds all integer solutions.  For a single univariate\n"
        "\tpolynomial it filters the roots to concrete integers; a\n"
        "\tpolynomial equation or system with constraints invokes a\n"
        "\tDiophantine engine -- linear via Hermite Normal Form, Pell and\n"
        "\tgeneralised/negative Pell by continued fractions, binary and\n"
        "\tternary quadratic forms, Mordell curves, Thue equations\n"
        "\t(Tzanakis-de Weger), sum-of-three-cubes (Booker; the mod-9\n"
        "\timpossibility globally), exponential Diophantine (Catalan,\n"
        "\tRamanujan-Nagell), and additive power-sum searches\n"
        "\t(meet-in-the-middle).  An empty result {} is always a proof of\n"
        "\tno solution; an out-of-reach input is left unevaluated, never\n"
        "\tguessed.\n"
        "\n"
        "Options:\n"
        "    Cubics              -> False     (radical form for cubics)\n"
        "    Quartics            -> False     (radical form for quartics)\n"
        "    InverseFunctions    -> Automatic (use inverse-function peel)\n"
        "    GeneratedParameters -> C         (head for parameters C[k])\n"
        "    VerifySolutions     -> Automatic (True: drop non-verifying)\n"
        "    Modulus             -> 0         (solve over Z/pZ when p>0)\n"
        "\n"
        "Solves single polynomial equalities, radical equations, linear\n"
        "systems, zero-dimensional nonlinear polynomial systems (via a\n"
        "lexicographic Groebner basis and triangular back-substitution;\n"
        "positive-dimensional systems emit Solve::nsdim and stay\n"
        "unevaluated), a single non-affine equation in several variables\n"
        "(solved for the earliest variable it is polynomial in, e.g.\n"
        "x y == 1 -> {{x -> 1/y}}), equations that are a polynomial in one\n"
        "transcendental kernel g(x) (u = g(x); e.g. E^(2x)-3E^x+2 and\n"
        "Log[x]^2-3Log[x]+2), and -- via the inverse-function specialist --\n"
        "single-variable equations whose outermost dependence is an elementary\n"
        "invertible head (Log, Exp, Sin/Cos/Tan/Cot/Sec/Csc, their\n"
        "hyperbolic counterparts, the inverse trig/hyperbolic forms,\n"
        "and Power[g, n] for integer n >= 2).  Multi-branch heads\n"
        "introduce an integer parameter C[k] wrapped in\n"
        "ConditionalExpression[..., Element[C[k], Integers]].  Emits\n"
        "Solve::ifun the first time inverse functions are used.");

    symtab_set_docstring("Cubics",
        "Cubics is an option for Solve that controls whether cubic\n"
        "\tequations are solved via explicit radical formulas\n"
        "\t(Cubics -> True) or returned as held Root[] objects\n"
        "\t(default Cubics -> False).");
    symtab_set_docstring("Quartics",
        "Quartics is an option for Solve that controls whether quartic\n"
        "\tequations are solved via explicit radical formulas\n"
        "\t(Quartics -> True) or returned as held Root[] objects\n"
        "\t(default Quartics -> False).");
    symtab_set_docstring("GeneratedParameters",
        "GeneratedParameters is an option for Solve specifying the\n"
        "\thead used for fresh integer-parameter symbols introduced by\n"
        "\tthe inverse-function specialist.  Default: C, giving\n"
        "\tC[1], C[2], ...  Only the bare-symbol form is honoured;\n"
        "\tthe Function form is reserved.");
    symtab_set_docstring("InverseFunctions",
        "InverseFunctions is an option for Solve that enables the\n"
        "\tinverse-function specialist for elementary invertible heads\n"
        "\t(Log, Exp, Sin, Cos, Tan, ArcSin, ArcCos, Sinh, ..., and\n"
        "\tinteger Power).  Default: Automatic (enabled).  Setting it\n"
        "\tto False disables the specialist; equations that can only\n"
        "\tbe solved through inversion then return unevaluated.");
    symtab_set_docstring("VerifySolutions",
        "VerifySolutions is an option for Solve.  With VerifySolutions ->\n"
        "\tTrue every returned solution is back-substituted into the\n"
        "\tequation(s) and dropped when PossibleZeroQ proves the residual\n"
        "\tnon-zero; solutions that verify or are undecidable (Root[],\n"
        "\tfree parameters, ConditionalExpression) are kept.  Default:\n"
        "\tAutomatic (per-specialist verification, e.g. radicals).");
    symtab_set_docstring("Modulus",
        "Modulus is an option for Solve.  Solve[poly == 0, x, Modulus -> p]\n"
        "\tsolves a single-variable polynomial equation over the finite\n"
        "\tring Z/pZ by residue enumeration, returning {{x -> r}, ...}\n"
        "\twith r ascending in [0, p).  Supported for 2 <= p <= 100000;\n"
        "\tsystems, multivariable specs, non-polynomial equations, or an\n"
        "\tout-of-range modulus leave Solve unevaluated.");

    solvepoly_init();
    solvelinsys_init();
    solvenlsys_init();
    solverad_init();
    solveinv_init();
    solvetrig_init();
    solvetrigpair_init();
    solvemod_init();
}
