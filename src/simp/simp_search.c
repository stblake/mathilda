#include "simp.h"
#include "simp_internal.h"
#include "simp_stats.h"
#include "core.h"
#include "arithmetic.h"
#include "attr.h"
#include "common.h"
#include "eval.h"
#include "expand.h"
#include "facpoly.h"
#include "numeric.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "expr.h"
#include "rationalize.h"
#include "sym_names.h"
#include "sym_intern.h"
#include "trigrat.h"
#include "radrat.h"
#include "qa.h"
#include "qafactor.h"
#include "flint_qqbar.h"
#include "simp_log.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif


/* ----------------------------------------------------------------------- */
/* Heuristic search                                                        */
/* ----------------------------------------------------------------------- */

/* Forward declarations: defined below alongside the rest of the
 * simp_factorial cluster. transform_can_fire (a few hundred lines down)
 * needs to ask "does this input contain a Factorial atom?" before
 * firing the FactorialRules seed, and simp_search uses simp_eq_head_sym
 * to count factorials in candidates -- both must be visible here. */
bool contains_factorial(const Expr* e);
bool contains_factorial_like(const Expr* e);
bool simp_eq_head_sym(const Expr* e, const char* name);

/* True if `e` contains a Root[...] head anywhere.  Two uses:
 *  (1) RootReduce canonicalises an algebraic number to a Root[] object when no
 *      shorter radical spelling exists; such an output is worse than the radical
 *      input, so the RootReduce pre-pass only accepts a result that collapsed to
 *      a Root-free (rational / radical) form.
 *  (2) A Root[...] object is a CONSTANT algebraic number, but the multivariate
 *      poly engine (collect_variables, poly.c) treats each distinct Root as an
 *      independent generator -- algebraically-dependent roots then produce a
 *      degenerate pseudo-remainder sequence that blows up exponentially. So the
 *      algebraic fast paths (Factor/Together) decline on Root-bearing inputs and
 *      leave the algebra to the qqbar coefficient pass instead of hanging.
 * Exported via simp_internal.h for the gates in simp_builtins.c. */
bool simp_contains_root_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Root)
        return true;
    if (simp_contains_root_head(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (simp_contains_root_head(e->data.function.args[i])) return true;
    return false;
}

/* Per-Simplify-call TimeConstraint budget in seconds; HUGE_VAL == no limit.
 * A dynamically-scoped value: builtin_simplify saves the current value, sets
 * its own (from the TimeConstraint option), and restores it before returning,
 * so nested Simplify calls stack correctly and the default (unset) path leaves
 * it at HUGE_VAL -- every deadline check is then inert. simp_search reads it
 * once at entry to arm a LOCAL deadline (so a nested search cannot clobber an
 * outer one). See simp_internal.h. */
static double g_simp_time_budget = HUGE_VAL;

double simp_current_time_budget(void) { return g_simp_time_budget; }
void   simp_set_time_budget(double seconds) { g_simp_time_budget = seconds; }

/* Whole-call absolute deadline in monotonic seconds; HUGE_VAL == no limit.
 * Unlike the per-subexpression budget above (which simp_search re-arms as a
 * LOCAL window on every call, so a bottom-up walk of N nodes can cost up to
 * N*budget), this is a single absolute instant armed ONCE by builtin_simplify
 * and honoured on every heavy path -- simp_dispatch, the specialised pipelines,
 * the bottom-up descent, the seed phase and the round loop. It is what makes a
 * user-set TimeConstraint bound the ENTIRE call, including the SHAPE_RATIONAL
 * input that routes straight to simp_dispatch and never touches simp_search's
 * local window. Dynamically scoped: builtin_simplify saves the current value,
 * tightens it for its own work, and restores it, so nested Simplify calls can
 * only ever shorten (never relax) an outer deadline. */
static double g_simp_call_deadline = HUGE_VAL;

double simp_call_deadline(void) { return g_simp_call_deadline; }
void   simp_set_call_deadline(double abs_deadline) {
    g_simp_call_deadline = abs_deadline;
}
/* Arm from a RELATIVE budget (seconds from now), never relaxing an outer
 * deadline already in force (the tighter of the two wins). */
void simp_arm_call_deadline(double seconds) {
    if (seconds > 0.0 && seconds < HUGE_VAL) {
        double d = simp_budget_seconds() + seconds;
        if (d < g_simp_call_deadline) g_simp_call_deadline = d;
    }
}
bool simp_deadline_expired(void) {
    return g_simp_call_deadline < HUGE_VAL &&
           simp_budget_seconds() > g_simp_call_deadline;
}

/* Combined test used inside simp_search: expired if EITHER the local
 * per-subexpression window (passed in) OR the whole-call deadline has passed.
 * Reads the clock at most once. */
static bool simp_past_deadline(double local_deadline) {
    double now = -1.0;
    if (local_deadline < HUGE_VAL) {
        now = simp_budget_seconds();
        if (now > local_deadline) return true;
    }
    if (g_simp_call_deadline < HUGE_VAL) {
        if (now < 0.0) now = simp_budget_seconds();
        if (now > g_simp_call_deadline) return true;
    }
    return false;
}

static const char* SIMP_TRANSFORMS[] = {
    "Together",
    "Cancel",
    "Expand",
    "ExpandNumerator",
    "ExpandDenominator",
    "Factor",
    "FactorSquareFree",
    "FactorTerms",
    "Apart",
    "TrigExpand",
    "TrigFactor",
    /* TrigReduce shrinks angle-addition forms (Sin[a]Cos[b]+Cos[a]Sin[b]
     * -> Sin[a+b]) and pulls integer powers / products of single-arg
     * trig calls into single trig calls of compound arguments. The
     * round-loop's score-gate keeps the reduction only when its leaf
     * count is no greater than the parent's, which is the typical case
     * for genuine angle-addition shapes. */
    "TrigReduce",
    /* TrigToExp surfaces the exp form directly, as a seed: an exponential
     * intermediate can collapse (Log[Cosh[x] + Sinh[x]] - x under x > 0 ->
     * 0; (Cosh[x] + Sinh[x])/E^x -> 1), which the full roundtrip, ending in
     * ExpToTrig, would hide.  The exponential form itself wins only where
     * the exponential-form gate allows it (an input that already carries an
     * exponential): Simplify[Cosh[x] + Sinh[x]] stays, as in the reference. */
    "TrigToExp"
    /* RootReduce is NOT a general round transform (it would introduce Root[]
     * objects on subexpressions).  It runs as a filtered pre-pass in
     * simp_search, gated to variable-free radical constants and accepted only
     * when it collapses to a Root-free form. */
};
static const size_t SIMP_TRANSFORM_COUNT =
    sizeof(SIMP_TRANSFORMS) / sizeof(SIMP_TRANSFORMS[0]);

/* Does `e` mention the imaginary unit (I, or a Complex number)? */
static bool mentions_imaginary(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Complex)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_imaginary(e->data.function.args[i])) return true;
    return false;
}
/* True iff `e` contains a complex exponential E^u whose exponent u carries
 * the imaginary unit (E^(I x), E^((-1 + 2 I) t)). */
static bool contains_complex_exp(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[0]->data.symbol.name == SYM_E
        && mentions_imaginary(e->data.function.args[1]))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_complex_exp(e->data.function.args[i])) return true;
    return false;
}

/* Returns true if the expression contains any Power with a non-integer
 * exponent (e.g. Sqrt forms, Rational exponents, symbolic exponents).
 * Mathilda's Factor / FactorSquareFree call its trial-division loop in
 * factor_roots which can stall on multivariate inputs that include such
 * Power atoms, so we skip those transforms when this returns true. */
bool has_non_integer_power(const Expr* e) {
    if (!e) return false;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        Expr* exp = e->data.function.args[1];
        if (exp->type != EXPR_INTEGER && exp->type != EXPR_BIGINT) return true;
    }
    if (has_non_integer_power(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_non_integer_power(e->data.function.args[i])) return true;
    }
    return false;
}

/* True for an exponential kernel b^u: base E or a positive exact rational,
 * exponent a non-numeric expression (E^x, 2^(n+1), E^(-x^2/2)).  To the
 * polynomial machinery such a power is an ordinary opaque generator, like
 * Exp[x] or Sin[x]: it has no algebraic relation to a variable the way a
 * radical x^(1/2) has to x. */
static bool is_exponential_kernel(const Expr* e) {
    if (!head_is(e, SYM_Power) || e->data.function.arg_count != 2) return false;
    const Expr* b = e->data.function.args[0];
    const Expr* u = e->data.function.args[1];
    bool base_ok = (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E)
                || (b->type == EXPR_INTEGER && b->data.integer > 1)
                || (b->type == EXPR_BIGINT && mpz_sgn(b->data.bigint) > 0)
                || (is_rational_literal(b)
                    && numeric_sign(b->data.function.args[0]) > 0);
    if (!base_ok) return false;
    /* A numeric exponent (E^(1/2), 2^(1/3)) is a radical constant. */
    if (u->type == EXPR_INTEGER || u->type == EXPR_BIGINT
        || u->type == EXPR_REAL || is_rational_literal(u)
        || head_is(u, SYM_Complex)) return false;
    return contains_variable(u);
}

/* has_non_integer_power for the Factor-family gate: the same test, except
 * that an exponential kernel (see is_exponential_kernel) counts as an
 * ordinary generator.  Factor handles E^x exactly as it handles Exp[x], so
 * C[1] E^x + C[2] x^2 E^x factors to E^x (C[1] + C[2] x^2); gating it out
 * left only the ExpToTrig seed's Cosh[x] + Sinh[x] form to win. */
static bool has_radical_power(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (is_exponential_kernel(e)) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* exp = e->data.function.args[1];
        if (exp->type != EXPR_INTEGER && exp->type != EXPR_BIGINT) return true;
    }
    if (has_radical_power(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_radical_power(e->data.function.args[i])) return true;
    return false;
}

/* Collect the distinct exponential kernels of `e` (see is_exponential_kernel),
 * deduplicated by structural equality, capped at `cap`.  An exponential
 * kernel is not descended into: E^(x + E^y) contributes E^(x + E^y) only. */
static void collect_exp_kernels_capped(const Expr* e, const Expr** ks,
                                       size_t* n, size_t cap) {
    if (!e || *n >= cap || e->type != EXPR_FUNCTION) return;
    if (is_exponential_kernel(e)) {
        for (size_t i = 0; i < *n; i++)
            if (expr_eq((Expr*)ks[i], (Expr*)e)) return;
        ks[(*n)++] = e;
        return;
    }
    for (size_t i = 0; i < e->data.function.arg_count && *n < cap; i++)
        collect_exp_kernels_capped(e->data.function.args[i], ks, n, cap);
}

/* Collect distinct polynomial "generators" of `e` -- the maximal
 * subexpressions the polynomial machinery (poly.c collect_variables) treats
 * as independent indeterminates: non-constant symbols and function kernels
 * whose head is not Plus/Times. Power[base, integer-exp] descends into base;
 * any other opaque head (Sin, Cosh, Log, f[...], or a non-integer Power such
 * as a radical) is itself a generator. Deduplicated by structural equality,
 * capped at `cap` (stops as soon as the cap is reached). */
static void collect_generators_capped(const Expr* e, const Expr** gens,
                                      size_t* n, size_t cap) {
    if (!e || *n >= cap) return;
    if (e->type == EXPR_SYMBOL) {
        if (is_real_constant_symbol(e->data.symbol.name)) return;
        for (size_t i = 0; i < *n; i++)
            if (expr_eq((Expr*)gens[i], (Expr*)e)) return;
        gens[(*n)++] = e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;  /* Integer/Real/String: not a generator */
    const Expr* head = e->data.function.head;
    if (head && head->type == EXPR_SYMBOL) {
        const char* h = head->data.symbol.name;
        if (h == SYM_Plus || h == SYM_Times) {
            for (size_t i = 0; i < e->data.function.arg_count && *n < cap; i++)
                collect_generators_capped(e->data.function.args[i], gens, n, cap);
            return;
        }
        if (h == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* exp = e->data.function.args[1];
            if (exp->type == EXPR_INTEGER || exp->type == EXPR_BIGINT) {
                collect_generators_capped(e->data.function.args[0], gens, n, cap);
                return;
            }
            /* non-integer exponent -> the whole Power is an opaque generator */
        }
        if (h == SYM_Rational || h == SYM_Complex) return;  /* numeric literal */
    }
    for (size_t i = 0; i < *n; i++)
        if (expr_eq((Expr*)gens[i], (Expr*)e)) return;
    gens[(*n)++] = e;
}

/* Number of distinct polynomial generators of `e`, capped at `cap`. */
static size_t expr_generator_count_capped(const Expr* e, size_t cap) {
    const Expr* gens[16];
    if (cap > 16) cap = 16;
    size_t n = 0;
    collect_generators_capped(e, gens, &n, cap);
    return n;
}

/* Centralised cheap-precondition gate. Returns false only when the
 * predicate proves the named transform cannot possibly fire on `e` (and
 * `ctx`, where applicable). Conservative: returns true if uncertain.
 *
 * Names cover both the SIMP_TRANSFORMS table entries and the open-coded
 * seed/round transforms ("AbsRules", "LogExpRules", "AssumptionRules",
 * "TrigRoundtrip", "CollectPerVariable") so every call site shares one
 * dispatch table.
 *
 * `ctx` may be NULL; transforms that don't consult it ignore the parameter. */
bool transform_can_fire(const char* name, const Expr* e,
                               const AssumeCtx* ctx) {
    /* Polynomial machinery: Factor / FactorSquareFree / FactorTerms / TrigFactor
     * stall on non-integer Power exponents (Sqrt, Rational exponents, ...). */
    if (strcmp(name, "Factor") == 0 ||
        strcmp(name, "FactorSquareFree") == 0 ||
        strcmp(name, "FactorTerms") == 0 ||
        strcmp(name, "TrigFactor") == 0) {
        if (has_radical_power(e)) return false;
    }
    /* Polynomial / partial-fraction transforms are no-ops on numeric-only
     * inputs (no symbol leaves). */
    if (strcmp(name, "Factor") == 0 ||
        strcmp(name, "FactorSquareFree") == 0 ||
        strcmp(name, "FactorTerms") == 0 ||
        strcmp(name, "Apart") == 0) {
        if (!contains_variable(e)) return false;
        /* Multivariate-explosion gate. Factor / Apart (and FactorTerms /
         * FactorSquareFree, which share the heuristic_factor machinery) run
         * recursive content / Hensel / variable-specialisation whose cost is
         * exponential in the number of polynomial generators. With >= 4
         * generators the result almost never beats the running best, yet it
         * dominates the run: Simplify of a derivative in Tanh[x/2]/Sech[x/2]
         * builds a rational in {Sinh[x/2], Cosh[x/2], Sinh[x], Cosh[x], ...}
         * and these transforms (re-applied at every bottom-up node) were the
         * bulk of an ~18s call. Genuine wins -- univariate Factor (1
         * generator), Pythagorean trig identities (2: Sin[x]/Cos[x]),
         * bi/trivariate polynomials -- are below the threshold and unaffected.
         * The simpler form, when one exists at this generator count, is still
         * reached via Together/Cancel/TrigReduce/TrigToExp. */
        if (expr_generator_count_capped(e, 4) >= 4) return false;
    }
    /* Trig family: skip when there's no trig or hyperbolic head anywhere.
     * The roundtrip composite is gated identically. */
    if (strcmp(name, "TrigExpand") == 0 ||
        strcmp(name, "TrigFactor") == 0 ||
        strcmp(name, "TrigToExp") == 0 ||
        strcmp(name, "TrigRoundtrip") == 0 ||
        strcmp(name, "TrigReduce") == 0) {
        if (!contains_trig_or_hyperbolic(e)) return false;
    }
    /* TrigReduce additionally needs Plus or Times anywhere in the input;
     * a single trig call with no enclosing arithmetic produces no
     * product-to-sum work and the rule list is a no-op. Without this
     * gate every Sin/Cos seed would seed a TrigReduce candidate and
     * waste a memo slot per leaf. */
    if (strcmp(name, "TrigReduce") == 0) {
        if (!contains_plus_or_times(e)) return false;
    }
    /* RootReduce: only on radical NUMERIC constants (no free variables).  On
     * symbolic inputs it is a no-op or prohibitively slow, and on non-radical
     * numbers it does nothing useful; restricting it keeps the exact algebraic-
     * number canonicalisation available exactly where the multi-spelling
     * radical cancellation problem arises. */
    if (strcmp(name, "RootReduce") == 0) {
        if (!has_non_integer_power(e)) return false;
        /* Variable-free only: Variables[] ignores function heads (contains_variable
         * would count the `Power` head of a Sqrt as a variable). */
        Expr* vars = call_unary_copy("Variables", e);
        bool has_vars = vars && vars->type == EXPR_FUNCTION
                        && vars->data.function.head
                        && vars->data.function.head->type == EXPR_SYMBOL
                        && vars->data.function.head->data.symbol.name == SYM_List
                        && vars->data.function.arg_count > 0;
        if (vars) expr_free(vars);
        if (has_vars) return false;
    }
    /* Abs rules. */
    if (strcmp(name, "AbsRules") == 0) {
        if (!contains_abs(e)) return false;
    }
    /* Sqrt[_^2] rules. */
    if (strcmp(name, "SqrtSquareRules") == 0) {
        if (!contains_sqrt_of_square(e)) return false;
    }
    /* LogExp identity cascade: requires Log or Power somewhere (the
     * positivity-aware rewrites — Log[a*b] -> Log[a]+Log[b] etc. — are
     * gated on ctx facts internally; the unconditional Exp-distribute
     * rewrite Power[E, Plus[...]] -> Product Power[E, ti] fires
     * regardless and is needed for `Exp[k(Log a + Log b)] -> a^k b^k`
     * with integer k where no positivity assumption is required). */
    if (strcmp(name, "LogExpRules") == 0) {
        if (!contains_log(e) && !contains_power(e)) return false;
    }
    /* simp_log rewriter: nothing fires without a Log somewhere. */
    if (strcmp(name, "SimpLogRules") == 0) {
        if (!contains_log(e)) return false;
    }
    /* PowBaseToExp: needs both a Power and a Log to do anything; the
     * positivity (prov_pos) checks are internal to the transform. */
    if (strcmp(name, "PowBaseToExp") == 0) {
        if (!contains_log(e) || !contains_power(e)) return false;
    }
    /* Assumption rewriter: nothing fires without facts. */
    if (strcmp(name, "AssumptionRules") == 0) {
        if (!ctx_has_facts(ctx)) return false;
    }
    /* Per-variable Collect: meaningful only when there are at least two
     * distinct variables to choose between, or an exponential kernel to
     * collect by (E^x + x^2 E^x has one variable but collects to
     * E^x (1 + x^2)). */
    if (strcmp(name, "CollectPerVariable") == 0) {
        if (expr_variables_count_capped(e, 2) < 2) {
            const Expr* ks[1];
            size_t nk = 0;
            collect_exp_kernels_capped(e, ks, &nk, 1);
            if (nk == 0) return false;
        }
    }
    /* Factorial rewriter: nothing fires unless the input mentions
     * Factorial somewhere in the tree. */
    if (strcmp(name, "FactorialRules") == 0) {
        if (!contains_factorial_like(e)) return false;
    }
    return true;
}

/* The exponential-form gate of the current Simplify call.  Simplify keeps
 * circular and hyperbolic forms, as the reference does even where the
 * exponential is smaller: Simplify[Cos[x] + I Sin[x]] and Simplify[Cosh[x] +
 * Sinh[x]] stay as they are, and Simplify[ExpToTrig[e]] no longer undoes the
 * ExpToTrig.  So no candidate may introduce an exponential that the input of
 * the Simplify call lacks:
 *   EXPGATE_NO_EXP      the input has no E^u: no candidate with an E^u wins;
 *   EXPGATE_NO_COMPLEX  the input has only real E^u: no candidate with a
 *                       complex E^(I u) wins (E^-t (Cos[2 t] + I Sin[2 t])
 *                       keeps its trig factor, not E^((-1 + 2 I) t));
 *   EXPGATE_OPEN        the input already has a complex exponential, or the
 *                       search was not entered through Simplify.
 * The gate is set from the WHOLE input by builtin_simplify (simp_exp_gate_enter)
 * and read by every candidate test here, so a subexpression of a mixed input
 * may still go exponential: Log[E^(I x)] - Log[Cos[x] + I Sin[x]] -> 0.
 * TrigToExp still runs and seeds the search, so an exponential intermediate
 * that collapses to an exponential-free form is kept: Log[Cosh[x] + Sinh[x]]
 * - x under x > 0 is 0, and mixed inputs still convert ((Cosh[x] +
 * Sinh[x])/E^x -> 1, E^(2 x) + Cosh[x] + Sinh[x] -> E^x + E^(2 x)).
 * FullSimplify offers TrigToExp as a transformation function of its own,
 * applied outside this search, so it does give E^(I x) and E^x. */
enum { EXPGATE_UNSET = -1, EXPGATE_OPEN = 0, EXPGATE_NO_EXP = 1,
       EXPGATE_NO_COMPLEX = 2 };
static int g_simp_exp_gate = EXPGATE_UNSET;
int* simp_exp_gate_slot(void) { return &g_simp_exp_gate; }

int simp_exp_gate_enter(const Expr* input) {
    int saved = g_simp_exp_gate;
    int own = !contains_exp_form(input) ? EXPGATE_NO_EXP
            : contains_complex_exp(input) ? EXPGATE_OPEN
            : EXPGATE_NO_COMPLEX;
    /* A Simplify nested inside another (on a piece of the outer input) is no
     * stricter than the outer one. */
    g_simp_exp_gate = (saved == EXPGATE_UNSET || own < saved) ? own : saved;
    return saved;
}
void simp_exp_gate_leave(int saved) { g_simp_exp_gate = saved; }

static bool exp_gate_rejects(const Expr* c) {
    if (g_simp_exp_gate == EXPGATE_NO_EXP) return contains_exp_form(c);
    if (g_simp_exp_gate == EXPGATE_NO_COMPLEX) return contains_complex_exp(c);
    return false;
}

/* Score a candidate; if it beats the running best, replace best. The
 * candidate `c` is *borrowed* (caller still owns the source); `best` is
 * a slot the caller manages. */
/* Replace `best` with a copy of `c` when the PRE-COMPUTED score `s` beats the
 * running best. Lets a caller that has already scored `c` (the common case in
 * the round loop, where the same candidate is also tested against the parent
 * score and a blow-up bound) avoid re-scoring it -- scoring is O(nodes) for the
 * native scorer and a full evaluate() under a custom ComplexityFunction. */
static void update_best_scored(Expr** best, size_t* best_score, const Expr* c,
                               size_t s) {
    if (s < *best_score && !exp_gate_rejects(c)) {
        expr_free(*best);
        *best = expr_copy((Expr*)c);
        *best_score = s;
    }
}

static void update_best(Expr** best, size_t* best_score, const Expr* c,
                        const Expr* complexity_func) {
    update_best_scored(best, best_score, c, score_with_func(c, complexity_func));
}

/* The common per-candidate-extra idiom in the round loop: score `x` once, let
 * it update `best`, then keep it as a next-round seed unless it is unchanged
 * from `seed` or scores strictly worse than the parent. Takes ownership of `x`
 * (NULL tolerated). Folds five near-identical blocks (TrigRoundtrip,
 * PythagSquareComplete, PythagReduce, HalfAngle, Radicals) into one call site
 * and scores each candidate ONCE instead of twice. Behaviour is identical to
 * the inlined `if eq free; else if score>parent free; else adopt`. */
static void consider_candidate(Expr* x, const Expr* seed, size_t parent_score,
                               CandSet* next, Expr** best, size_t* best_score,
                               const Expr* complexity_func) {
    if (!x) return;
    size_t s = score_with_func(x, complexity_func);
    update_best_scored(best, best_score, x, s);
    if (expr_eq(x, seed) || s > parent_score) {
        expr_free(x);
    } else {
        cs_add_or_free(next, x);
    }
}

/* True when `best` is the literal integer 0 -- the canonical
 * "input was an identity" outcome. Once Simplify reaches 0 there
 * is nothing left to improve, but the round loop would otherwise
 * keep grinding through the remaining transforms (Factor, TrigFactor,
 * etc.) on the still-large seeds. Early-exiting on this hit
 * trims the (Sin[x]+Cos[x])^4 - (1+Sin[2x])^2 case from ~220 ms to a
 * few ms by stopping as soon as TrigReduce produces 0.
 *
 * Restricted to literal 0 (rather than "any atomic with score 1") so
 * a custom complexity_func that ranks structurally-larger forms below
 * an atomic still gets full search coverage. The literal-zero case
 * is unambiguous: no transform we apply can produce a structurally
 * simpler form than 0. */
static bool simp_best_is_zero(const Expr* best) {
    return best && best->type == EXPR_INTEGER && best->data.integer == 0;
}

/* Apply Collect[expr, v] for each free variable v of expr, scoring the
 * results against `best` and adding novel ones to `next`. Collect can
 * surface a more compact form by grouping like powers (e.g. it can
 * recover x*(a+b) from a*x + b*x), and which variable to collect by is
 * not knowable up front -- Mathematica's Simplify likewise tries each
 * variable. We rely on Variables[] to enumerate the candidates. */
static void try_collect_per_variable(const Expr* seed, size_t parent_score,
                                     CandSet* next,
                                     Expr** best, size_t* best_score,
                                     const Expr* complexity_func) {
    Expr* vars = call_unary_copy("Variables", seed);
    if (vars && (vars->type != EXPR_FUNCTION ||
        !vars->data.function.head ||
        vars->data.function.head->type != EXPR_SYMBOL ||
        vars->data.function.head->data.symbol.name != SYM_List)) {
        expr_free(vars);
        vars = NULL;
    }
    /* The targets: every variable, then every exponential kernel.  Variables[]
     * reports E^x as x, so the kernels are collected separately; collecting
     * by E^x is what recovers E^x (a + b x) from a E^x + b x E^x when Factor
     * is gated out by the generator count. */
    const Expr* ks[4];
    size_t nk = 0;
    collect_exp_kernels_capped(seed, ks, &nk, 4);
    size_t nv = vars ? vars->data.function.arg_count : 0;
    bool dbg = simp_debug_enabled();
    for (size_t i = 0; i < nv + nk; i++) {
        const Expr* v = (i < nv) ? vars->data.function.args[i] : ks[i - nv];
        Expr* args[2] = { expr_copy((Expr*)seed), expr_copy((Expr*)v) };
        Expr* call = expr_new_function(expr_new_symbol(SYM_Collect), args, 2);
        clock_t t0 = dbg ? clock() : 0;
        Expr* r = evaluate(call);
        expr_free(call);
        if (dbg) {
            char* vname = expr_to_string((Expr*)v);
            char buf[64];
            snprintf(buf, sizeof(buf), "Collect[_,%s]",
                     vname ? vname : "?");
            simp_debug_log(buf, seed, r, simp_debug_elapsed_ms(t0));
            free(vname);
        }
        if (!r) continue;
        update_best(best, best_score, r, complexity_func);
        /* Branch-pruning: only propagate if the candidate is no worse
         * than its parent. Strictly worse forms cannot lead to a better
         * result through any further unary transform we run. */
        if (expr_eq(r, seed)) {
            expr_free(r);
        } else if (score_with_func(r, complexity_func) > parent_score) {
            expr_free(r);
        } else {
            cs_add_or_free(next, r);
        }
    }
    if (vars) expr_free(vars);
}

/* ----------------------------------------------------------------------- */
/* Shape classifier + pipeline dispatch                                    */
/* ----------------------------------------------------------------------- */

/*
 * simp_classify performs one O(n) walk over the input and assigns it to a
 * shape bucket. simp_dispatch then routes to a specialised pipeline that
 * runs only the transforms relevant for that shape. The classifier is
 * conservative: borderline inputs fall through to SIMP_SHAPE_GENERAL,
 * which calls simp_search (the original full search), so misclassification
 * cannot change behaviour, only performance.
 *
 * Priority order (first matching wins):
 *   1. TRIG       -- any Sin/Cos/.../Sinh/.../ArcXxx head present
 *   2. LOGEXP     -- Log present (after trig is excluded)
 *   3. POLYNOMIAL -- no trig/log/abs, every Power has integer exponent,
 *                    PolynomialQ over Variables[input] is True
 *   4. RATIONAL   -- no trig/log/abs, Together[input] is poly/poly
 *   5. GENERAL    -- everything else
 *
 * Inputs containing Abs route to GENERAL: Abs rewrites are best handled
 * by the existing search machinery (the bottom-up walker hits Abs heads
 * directly via apply_abs_rules), and a specialised Abs pipeline buys
 * little.
 */
/* SimpShape is declared in simp_internal.h (simp_builtins.c uses it
 * for the SIMP_SHAPE_RATIONAL fast path). */

/* Helper: PolynomialQ[e, Variables[e]] using the existing builtins. */
static bool simp_is_polynomial_in_own_vars(const Expr* e) {
    Expr* vars = call_unary_copy("Variables", e);
    if (!vars) return false;
    if (vars->type != EXPR_FUNCTION ||
        !vars->data.function.head ||
        vars->data.function.head->type != EXPR_SYMBOL ||
        vars->data.function.head->data.symbol.name != SYM_List) {
        expr_free(vars);
        return false;
    }
    /* Zero-variable input: a numeric literal. PolynomialQ returns True
     * trivially, but a numeric leaf doesn't benefit from the polynomial
     * pipeline (no Factor / Collect target), so report false to fall
     * through to GENERAL. */
    if (vars->data.function.arg_count == 0) {
        expr_free(vars);
        return false;
    }
    Expr* args[2] = { expr_copy((Expr*)e), vars };
    Expr* pq = expr_new_function(expr_new_symbol(SYM_PolynomialQ), args, 2);
    Expr* r = evaluate(pq);
    expr_free(pq);
    bool ok = (r && r->type == EXPR_SYMBOL &&
               r->data.symbol.name == SYM_True);
    if (r) expr_free(r);
    return ok;
}

/* Helper: build Together[e], extract Numerator/Denominator, check both
 * are polynomial in their own variables. Returns false (and frees nothing
 * external) if any step fails.
 *
 * Numeric collapse: when Together[e] reduces to a numeric leaf (or
 * Rational[p,q]), Numerator/Denominator yield zero-variable
 * expressions which simp_is_polynomial_in_own_vars rejects (its
 * empty-Variables clause is intentional for the polynomial classifier
 * but spurious here). Treat that case as trivially rational so the
 * shortcut still fires -- e.g. ((x-y)/(x+y) - (x+y)/(x-y)) /
 * (1 - (x^2-x*y-y^2)/(x^2-y^2)) collapses to -4 and routes to the
 * rational pipeline instead of falling through to GENERAL/bottomup. */
static bool simp_is_rational(const Expr* e) {
    Expr* tg = call_unary_copy("Together", e);
    if (!tg) return false;
    bool tg_is_numeric_leaf =
        tg->type == EXPR_INTEGER ||
        tg->type == EXPR_BIGINT ||
        tg->type == EXPR_REAL ||
        is_rational_literal(tg);
    if (tg_is_numeric_leaf) {
        expr_free(tg);
        return true;
    }
    Expr* num = call_unary_copy("Numerator", tg);
    Expr* den = call_unary_copy("Denominator", tg);
    bool ok = false;
    if (num && den &&
        !has_non_integer_power(num) &&
        !has_non_integer_power(den) &&
        simp_is_polynomial_in_own_vars(num) &&
        simp_is_polynomial_in_own_vars(den)) {
        ok = true;
    }
    if (num) expr_free(num);
    if (den) expr_free(den);
    expr_free(tg);
    return ok;
}

SimpShape simp_classify(const Expr* e) {
    if (contains_trig_or_hyperbolic(e)) return SIMP_SHAPE_TRIG;
    if (contains_abs(e))                return SIMP_SHAPE_GENERAL;
    /* Factorial-bearing inputs MUST flow through the general pipeline so
     * the FactorialRules seed in simp_search can fire. The rational and
     * polynomial pipelines short-circuit past it, leaving Factorial[arg]
     * structurally opaque to Together/Cancel and missing the shift-
     * normalization that closes (n+3)!/(n+1)! -> (n+2)(n+3) etc. */
    if (contains_factorial_like(e))     return SIMP_SHAPE_GENERAL;
    if (contains_log(e))                return SIMP_SHAPE_LOGEXP;
    /* No trig, no abs, no log. Decide poly / rational / general. */
    if (!has_non_integer_power(e) && simp_is_polynomial_in_own_vars(e)) {
        return SIMP_SHAPE_POLYNOMIAL;
    }
    if (simp_is_rational(e)) return SIMP_SHAPE_RATIONAL;
    return SIMP_SHAPE_GENERAL;
}

/* Forward declaration: simp_search is the GENERAL pipeline. */
Expr* simp_search(const Expr* original_input, const AssumeCtx* ctx,
                         const Expr* complexity_func);

/* Forward declaration for simp_factorial (defined alongside simp_bottomup
 * further down). contains_factorial was forward-declared above. */
Expr* simp_factorial(const Expr* e, const AssumeCtx* ctx);

/* ----------------------------------------------------------------------- */
/* Specialised pipelines                                                   */
/* ----------------------------------------------------------------------- */

/* ----------------------------------------------------------------------- */
/* Factor tie-breaking (issue #126)                                        */
/* ----------------------------------------------------------------------- */

/* Sign of an exact numeric literal (Integer, BigInt, Rational): -1, 0, +1,
 * or 2 when `e` is not one. */
static int exact_number_sign(const Expr* e) {
    if (!e) return 2;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT)
        return numeric_sign(e);
    if (is_rational_literal(e)) return numeric_sign(e->data.function.args[0]);
    return 2;
}



/* Factor's output reduced to the candidate Simplify should score, or NULL.
 *
 * Factor puts the sign on the numeric content and gives every Plus factor a
 * positive leading variable term, which is not always the cheapest spelling:
 * 5 y - 3 y^2 factors as -y (-5 + 3 y) (score 10) where (5 - 3 y) y scores 8.
 * When the content c is negative, each variant that moves the sign into one
 * Plus factor (-c, Expand[-p]) is scored and the cheapest wins on a STRICT
 * improvement, so -4 (-1 + eps) y (8) is kept over 4 (1 - eps) y (9). The
 * magnitude of c is never folded back into a factor: 2 (1 + 2 eps) y z is
 * the factored form, (2 + 4 eps) y z merely the input again.
 *
 * NULL when Factor found no factorisation (it handed back a Plus): an
 * expanded sum is no more simplified than the input and is already offered
 * as the Expand candidate. */
/* Sign-normalised factor: of a Plus `p` and its negation Expand[-p], the one
 * that sorts first; Power[base, k] normalises its base. Anything else is
 * returned as a copy. Two factors that differ only by a sign normalise to the
 * same expression. */
static Expr* sign_normal_factor(const Expr* f) {
    if (simp_eq_head_sym(f, "Plus")) {
        Expr* neg_args[2] = { expr_new_integer(-1), expr_copy((Expr*)f) };
        Expr* neg = call_unary_owned("Expand",
            expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2));
        if (!neg) return expr_copy((Expr*)f);
        if (expr_compare(neg, f) < 0) return neg;
        expr_free(neg);
        return expr_copy((Expr*)f);
    }
    if (simp_eq_head_sym(f, "Power") && f->data.function.arg_count == 2) {
        Expr* args[2] = { sign_normal_factor(f->data.function.args[0]),
                          expr_copy(f->data.function.args[1]) };
        return expr_new_function(expr_new_symbol(SYM_Power), args, 2);
    }
    return expr_copy((Expr*)f);
}

/* Shape key of a product: {Abs[numeric content], Sort[{sign-normal factors}]}.
 * NULL when a numeric factor is not an exact literal. */
static Expr* factor_shape_key(const Expr* e) {
    const Expr* const* fs = (const Expr* const*)&e;
    size_t n = 1;
    if (simp_eq_head_sym(e, "Times")) {
        fs = (const Expr* const*)e->data.function.args;
        n = e->data.function.arg_count;
    }
    Expr** nums = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    Expr** others = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nn = 0, no = 0;
    for (size_t i = 0; i < n; i++) {
        int sg = exact_number_sign(fs[i]);
        if (sg == 2) {
            others[no++] = sign_normal_factor(fs[i]);
        } else {
            nums[nn++] = expr_copy((Expr*)fs[i]);
        }
    }
    Expr* content = call_unary_owned("Abs",
        expr_new_function(expr_new_symbol(SYM_Times), nums, nn));
    free(nums);
    Expr* sorted = call_unary_owned("Sort",
        expr_new_function(expr_new_symbol(SYM_List), others, no));
    free(others);
    if (!content || !sorted) {
        if (content) expr_free(content);
        if (sorted) expr_free(sorted);
        return NULL;
    }
    Expr* key_args[2] = { content, sorted };
    return expr_new_function(expr_new_symbol(SYM_List), key_args, 2);
}

/* True when `factored` is `input` with only the signs moved between factors:
 * same |content| and the same factors up to sign, e.g. Factor turning
 * (5 - 3 z)^2 x z into x z (-5 + 3 z)^2, or (1 - a) (-2 + 3 eps) into
 * -((-1 + a) (-2 + 3 eps)). Such a rewrite is no more simplified than the
 * input, so it must not win a score tie. */
static bool factor_is_sign_rearrangement(const Expr* input,
                                         const Expr* factored) {
    Expr* ki = factor_shape_key(input);
    Expr* kf = factor_shape_key(factored);
    bool same = ki && kf && expr_eq(ki, kf);
    if (ki) expr_free(ki);
    if (kf) expr_free(kf);
    return same;
}

/* Is e c P m^-k... : a numeric factor c, exactly one sum P, and otherwise
 * only negative powers of symbols (the denominator a monomial)? */
static bool quotient_numeric_times_sum_over_monomial(const Expr* e) {
    if (!simp_eq_head_sym(e, "Times")) return false;
    size_t nsum = 0, nden = 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* f = e->data.function.args[i];
        if (exact_number_sign(f) != 2) continue;
        if (simp_eq_head_sym(f, "Plus")) { nsum++; continue; }
        if (f->type == EXPR_SYMBOL) return false;            /* a numerator symbol */
        if (simp_eq_head_sym(f, "Power") && f->data.function.arg_count == 2 &&
            f->data.function.args[0]->type == EXPR_SYMBOL &&
            exact_number_sign(f->data.function.args[1]) == -1) { nden++; continue; }
        return false;
    }
    return nsum == 1 && nden >= 1;
}

/* Do a and b carry the same leading numeric factor (1 when none)? */
static bool same_numeric_content(const Expr* a, const Expr* b) {
    const Expr* ca = simp_eq_head_sym(a, "Times") && a->data.function.arg_count ? a->data.function.args[0] : NULL;
    const Expr* cb = simp_eq_head_sym(b, "Times") && b->data.function.arg_count ? b->data.function.args[0] : NULL;
    bool na = ca && exact_number_sign(ca) != 2, nb = cb && exact_number_sign(cb) != 2;
    if (!na && !nb) return true;
    if (na && nb) return expr_eq(ca, cb);
    const Expr* c = na ? ca : cb;
    return c->type == EXPR_INTEGER && c->data.integer == 1;
}

/* The numerator of a quotient e (Numerator[e]), or NULL. */
static Expr* quotient_numerator(const Expr* e) {
    return call_unary_owned("Numerator", expr_copy((Expr*)e));
}

/* Does a factored candidate cand win a SimplifyCount tie against best for the
 * quotient input?  As for a product (v0.6164, #126), only when the input's
 * numerator is itself a product -- a bare sum keeps its form, so
 * (2 - 2 a)/(1 + b) and (1 + x)/(1 - x) stay, while ((4 - 4 eps) y)/(...)
 * takes -4 (-1 + eps) y -- and not when the candidate only re-orients the
 * input's factors with the same content. */
static bool quotient_tie_ok(const Expr* input, const Expr* best, const Expr* cand) {
    Expr* num = quotient_numerator(input);
    bool sum_num = num && simp_eq_head_sym(num, "Plus");
    if (num) expr_free(num);
    if (sum_num) return false;
    return !(expr_eq(best, input) && factor_is_sign_rearrangement(input, cand) &&
             same_numeric_content(input, cand));
}

/* Factor[Numerator[e]] / Denominator[e], or NULL when e has no denominator
 * or the numerator does not change. */
static Expr* numerator_factored(const Expr* e) {
    Expr* num = quotient_numerator(e);
    Expr* den = call_unary_owned("Denominator", expr_copy((Expr*)e));
    Expr* out = NULL;
    if (num && den && !(den->type == EXPR_INTEGER && den->data.integer == 1)) {
        factor_memo_push(NULL);
        Expr* fn = call_unary_owned("Factor", expr_copy(num));
        factor_memo_pop();
        if (fn && !expr_eq(fn, num)) {
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ fn, expr_new_function(expr_new_symbol(SYM_Power),
                                   (Expr*[]){ expr_copy(den), expr_new_integer(-1) }, 2) }, 2));
            fn = NULL;
        }
        if (fn) expr_free(fn);
    }
    if (num) expr_free(num);
    if (den) expr_free(den);
    return out;
}


/* Collect[Numerator[e], v, Factor] / Denominator[e] for each variable v of a
 * numerator that is a sum of at least SIMP_NCF_MIN_TERMS terms: the numerator
 * grouped by the powers of one variable, each coefficient factored, over the
 * denominator as it stands.  A candidate replaces `best` only when it scores
 * strictly lower.
 *
 * Why: a polynomial with many terms in several parameters is usually far
 * shorter grouped and factored than expanded -- the 24-term numerator
 * b^2 B c^3 + 3 A b^2 c^2 d - ... of Rubi's (e x)^m (a + b x^2)^p (A + B x^2)/
 * (c + d x^2)^3 has leaf count 259 expanded and 103 as Collect[_, c, Factor].
 * None of Together, Cancel, Factor (it is irreducible), plain Collect or
 * Expand reaches such a form, so Simplify returned the expanded numerator over
 * an expanded denominator, scoring above its own input.  Rubi then handed that
 * sum to rules such as FixSimplify[w_. (a_ + b_)^m_. (c_ + d_)^n_], whose
 * a_ + b_ has 2^24 splittings: a TimeConstrained cut-off in every such Int.
 * Plain Collect without Factor is tried elsewhere (try_collect_per_variable);
 * this is the grouped form with its coefficients factored. */
#define SIMP_NCF_MIN_TERMS 6
#define SIMP_NCF_MAX_VARS 12
static void try_numerator_collect_factor(const Expr* e, Expr** best, size_t* bs,
                                         const Expr* complexity_func) {
    Expr* num = quotient_numerator(e);
    if (!num || !simp_eq_head_sym(num, "Plus") ||
        num->data.function.arg_count < SIMP_NCF_MIN_TERMS || has_non_integer_power(num)) {
        if (num) expr_free(num);
        return;
    }
    Expr* den = call_unary_owned("Denominator", expr_copy((Expr*)e));
    Expr* vars = call_unary_copy("Variables", num);
    if (den && vars && simp_eq_head_sym(vars, "List") &&
        vars->data.function.arg_count >= 2 &&
        vars->data.function.arg_count <= SIMP_NCF_MAX_VARS) {
        bool unit_den = den->type == EXPR_INTEGER && den->data.integer == 1;
        for (size_t i = 0; i < vars->data.function.arg_count && !simp_deadline_expired(); i++) {
            Expr* ca[3] = { expr_copy(num), expr_copy(vars->data.function.args[i]),
                            expr_new_symbol(SYM_Factor) };
            factor_memo_push(NULL);
            Expr* c = eval_and_free(expr_new_function(expr_new_symbol(SYM_Collect), ca, 3));
            factor_memo_pop();
            if (!c) continue;
            Expr* cand = unit_den ? c : eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ c, expr_new_function(expr_new_symbol(SYM_Power),
                                   (Expr*[]){ expr_copy(den), expr_new_integer(-1) }, 2) }, 2));
            if (!cand) continue;
            size_t cs = score_with_func(cand, complexity_func);
            if (cs < *bs) {
                expr_free(*best);
                *best = cand;
                *bs = cs;
            } else {
                expr_free(cand);
            }
        }
    }
    if (vars) expr_free(vars);
    if (den) expr_free(den);
    expr_free(num);
}

/* Is p a positive constant multiple of a Plus factor of `input` (a top-level
 * Times argument, or the base of one of its powers, or input itself)? */
static bool plus_matches_input_orientation(const Expr* p, const Expr* input) {
    const Expr* const* fs = &input;
    size_t nf = 1;
    if (simp_eq_head_sym(input, "Times")) {
        fs = (const Expr* const*)input->data.function.args;
        nf = input->data.function.arg_count;
    }
    for (size_t i = 0; i < nf; i++) {
        const Expr* f = fs[i];
        if (simp_eq_head_sym(f, "Power") && f->data.function.arg_count == 2)
            f = f->data.function.args[0];
        if (!simp_eq_head_sym(f, "Plus")) continue;
        Expr* q = call_unary_owned("Cancel", eval_and_free(expr_new_function(
            expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_copy((Expr*)p),
                       expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ expr_copy((Expr*)f), expr_new_integer(-1) }, 2) }, 2)));
        bool pos = q && exact_number_sign(q) == 1;
        if (q) expr_free(q);
        if (pos) return true;
    }
    return false;
}

static Expr* factored_tie_candidate(const Expr* factored, const Expr* input,
                                    const Expr* complexity_func) {
    if (simp_eq_head_sym(factored, "Power")) return expr_copy((Expr*)factored);
    if (!simp_eq_head_sym(factored, "Times")) return NULL;

    Expr* best = expr_copy((Expr*)factored);
    size_t n = factored->data.function.arg_count;
    const Expr* c = n ? factored->data.function.args[0] : NULL;
    if (exact_number_sign(c) != -1) return best;

    size_t bs = score_with_func(best, complexity_func);
    for (size_t j = 1; j < n; j++) {
        const Expr* fj = factored->data.function.args[j];
        if (!simp_eq_head_sym(fj, "Plus")) continue;
        Expr** args = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            const Expr* a = factored->data.function.args[i];
            if (i == 0 || i == j) {
                Expr* nargs[2] = { expr_new_integer(-1), expr_copy((Expr*)a) };
                Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                                              nargs, 2);
                args[i] = (i == j) ? call_unary_owned("Expand", neg)
                                   : eval_and_free(neg);
            } else {
                args[i] = expr_copy((Expr*)a);
            }
        }
        /* Never re-orient a factor Factor already wrote as the input does:
         * -7 (7 d - 6 x) x keeps (7 d - 6 x), though 7 x (-7 d + 6 x)
         * scores lower, as in the reference. */
        if (plus_matches_input_orientation(fj, input)) {
            for (size_t i = 0; i < n; i++) expr_free(args[i]);
            free(args);
            continue;
        }
        Expr* var = eval_and_free(
            expr_new_function(expr_new_symbol(SYM_Times), args, n));
        free(args);
        if (!var) continue;
        size_t s = score_with_func(var, complexity_func);
        if (s < bs) {
            expr_free(best);
            best = var;
            bs = s;
        } else {
            expr_free(var);
        }
    }
    return best;
}

/*
 * Polynomial pipeline. Skips every transform that targets trig, log,
 * abs, rational, or assumption-driven structure -- none of which can
 * fire on a SHAPE_POLYNOMIAL input. The candidate set is:
 *   - the input itself
 *   - Expand[input]
 *   - Factor[input], FactorTerms[input]   (gated by has_non_integer_power)
 *   - Collect[input, v]   for each variable v
 *   - Collect[Expand[input], v]   for each variable v
 *
 * The Expand-then-Collect path is the one that recovers c + x*(a+b)
 * from a*x + b*x + c (test_simplify_collect_by_variable). Factor wins
 * on cases like (x-1)*(x+1)*(x^2+1)+1 -> x^4 because it emits the
 * already-expanded form when no nontrivial factorisation exists, but
 * it ties on score and the Expand candidate wins by SimplifyCount.
 *
 * No round loop: every winning move on a polynomial is reachable in
 * one application of the listed transforms; iterating doesn't help.
 */
static Expr* simp_pipeline_polynomial(const Expr* input,
                                      const AssumeCtx* ctx,
                                      const Expr* complexity_func) {
    (void)ctx;
    if (simp_deadline_expired()) return expr_copy((Expr*)input);
    Expr* best = expr_copy((Expr*)input);
    size_t bs = score_with_func(best, complexity_func);

    Expr* expanded = traced_call_unary("Expand", input);
    if (expanded) update_best(&best, &bs, expanded, complexity_func);

    /* No sign-pair flip of the input's Plus factors as a candidate: the
     * reference has no such move, and a flipped pair that scores lower
     * replaced its Factor form ((3 - d) y stays -((-3 + d) y) there). */
    if (!has_non_integer_power(input)) {
        /* Factor wins TIES when it refines a product (issue #126):
         * (4 - 4 eps) y and -4 (-1 + eps) y both score 8, and the factored
         * form, with the content pulled out, is the more simplified one.
         * See factored_tie_candidate for the candidate itself. */
        Expr* factored = traced_call_unary("Factor", input);
        if (factored) {
            Expr* fc = factored_tie_candidate(factored, input, complexity_func);
            if (fc) {
                size_t fs = score_with_func(fc, complexity_func);
                /* A tie is Factor's when the input is already a product
                 * (two factorisations compete), sign-only rewrites included:
                 * (3 - d) y -> -((-3 + d) y), (1 - a) (-2 + 3 eps) ->
                 * -((-1 + a) (-2 + 3 eps)), as in the reference.
                 * A tie with a SUM input stays with the sum: the top-level
                 * polish (simp_lift_common_factor at <=) reaches cheaper
                 * partially-factored forms from it, e.g.
                 * (1 - eps) eps - 4 eps z (4 + z) -> eps (1 - eps - 4 z (4 + z))
                 * (15), where Factor's -eps (-1 + eps + 16 z + 4 z^2) is 17. */
                /* ... except a pure re-orientation of the input that keeps
                 * its content, sign included: (5 - 3 z)^2 x z stays (not
                 * x z (-5 + 3 z)^2), while 6 (-1 + 5 d - 6 a) -> -6 (1 + 6 a
                 * - 5 d). Once another candidate (Expand) beat the input the
                 * tie is Factor's: (2 - D) (3 - D) -> (-3 + D) (-2 + D). */
                bool tie_ok = !simp_eq_head_sym(input, "Plus") &&
                              !(expr_eq(best, input) &&
                                factor_is_sign_rearrangement(input, fc) &&
                                same_numeric_content(input, fc));
                if (fs < bs || (tie_ok && fs == bs && !expr_eq(fc, best))) {
                    expr_free(best);
                    best = fc;
                    bs = fs;
                } else {
                    expr_free(fc);
                }
            }
            expr_free(factored);
        }
        Expr* fterms = traced_call_unary("FactorTerms", input);
        if (fterms) update_best(&best, &bs, fterms, complexity_func);
        if (fterms) expr_free(fterms);
    }

    /* Per-variable Collect on input AND on the expanded form. The
     * Expand-then-Collect path catches cases the input-Collect misses,
     * because Collect groups like powers of v and a Plus-of-Times input
     * already in factored shape doesn't expose them. */
    if (transform_can_fire("CollectPerVariable", input, NULL)) {
        CandSet next; cs_init(&next);
        try_collect_per_variable(input, bs, &next, &best, &bs, complexity_func);
        if (expanded) {
            try_collect_per_variable(expanded, bs, &next, &best, &bs, complexity_func);
        }
        cs_free(&next);
    }

    try_numerator_collect_factor(expanded ? expanded : input, &best, &bs, complexity_func);

    if (expanded) expr_free(expanded);
    return best;
}

/*
 * Rational pipeline. For inputs whose Together-form is poly/poly with
 * no trig/log/abs heads. The candidate set covers:
 *   - Together  (canonical fraction form)
 *   - Cancel    (gcd reduction)
 *   - ExpandNumerator / ExpandDenominator
 *   - Apart     (partial-fraction decomposition)
 *   - Factor on the Cancel'd form
 *   - Per-variable Collect on the Cancel'd form
 *   - AssumptionRules force-take, when ctx has facts (covers cases like
 *     (1-a^2)/b^2 with a^2+b^2==1)
 *
 * No round loop. Every meaningful win on a rational expression is one
 * of these transforms applied directly.
 */
/* The sum `input` with every quotient term (a Times with a sum raised to a
 * negative power) simplified on its own; NULL when no term changes. */
static bool term_has_sum_denominator(const Expr* t) {
    if (!head_is(t, SYM_Times)) return false;
    for (size_t i = 0; i < t->data.function.arg_count; i++) {
        const Expr* f = t->data.function.args[i];
        if (head_is(f, SYM_Power) && f->data.function.arg_count == 2 &&
            head_is(f->data.function.args[0], SYM_Plus) &&
            exact_number_sign(f->data.function.args[1]) == -1) return true;
    }
    return false;
}

static Expr* simp_rational_termwise(const Expr* input, const AssumeCtx* ctx,
                                    const Expr* complexity_func) {
    size_t n = input->data.function.arg_count;
    bool any = false;
    for (size_t i = 0; i < n && !any; i++) any = term_has_sum_denominator(input->data.function.args[i]);
    if (!any) return NULL;
    Expr** terms = malloc(sizeof(Expr*) * n);
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        const Expr* t = input->data.function.args[i];
        if (term_has_sum_denominator(t)) {
            terms[i] = simp_dispatch(t, ctx, complexity_func);
            if (!expr_eq(terms[i], (Expr*)t)) changed = true;
        } else {
            terms[i] = expr_copy((Expr*)t);
        }
    }
    if (!changed) {
        for (size_t i = 0; i < n; i++) expr_free(terms[i]);
        free(terms);
        return NULL;
    }
    Expr* r = expr_new_function(expr_new_symbol(SYM_Plus), terms, n);
    free(terms);
    return eval_and_free(r);
}

static Expr* simp_pipeline_rational(const Expr* input,
                                    const AssumeCtx* ctx,
                                    const Expr* complexity_func) {
    if (simp_deadline_expired()) return expr_copy((Expr*)input);
    Expr* best = expr_copy((Expr*)input);
    size_t bs = score_with_func(best, complexity_func);

    /* AssumptionRules force-take, mirroring the seed-phase semantics in
     * simp_search: assumption-driven rewrites are correctness-preserving
     * under the assumption set and qualitatively "more simplified", so we
     * accept them at equal or lower complexity. */
    Expr* assum_seed = NULL;
    if (transform_can_fire("AssumptionRules", input, ctx)) {
        Expr* ar = apply_assumption_rules(input, ctx);
        if (ar && !expr_eq(ar, input)) {
            size_t s = score_with_func(ar, complexity_func);
            if (s <= bs) {
                expr_free(best);
                best = expr_copy(ar);
                bs = s;
            }
            assum_seed = ar;  /* keep for downstream Together/Cancel */
        } else if (ar) {
            expr_free(ar);
        }
    }

    const Expr* seed = assum_seed ? assum_seed : input;

    Expr* tg = traced_call_unary("Together", seed);
    if (tg) update_best(&best, &bs, tg, complexity_func);

    Expr* cn_src = tg ? tg : (Expr*)seed;
    Expr* cn = traced_call_unary("Cancel", cn_src);
    if (cn) update_best(&best, &bs, cn, complexity_func);

    Expr* en = traced_call_unary("ExpandNumerator", cn ? cn : (Expr*)seed);
    if (en) update_best(&best, &bs, en, complexity_func);

    Expr* ed = traced_call_unary("ExpandDenominator", cn ? cn : (Expr*)seed);
    if (ed) update_best(&best, &bs, ed, complexity_func);

    Expr* ap = traced_call_unary("Apart", seed);
    if (ap) update_best(&best, &bs, ap, complexity_func);

    /* Factor on the most-canonical form available.  Prefer the Cancel'd
     * form when it exists, but fall through to seed/input when Cancel
     * returned NULL (no change to apply) -- otherwise Simplify would
     * never try Factor on inputs like `x/(x^3 + a b + a x + b x^2)`
     * which are already cancelled.  Gated against non-integer powers,
     * which shouldn't appear on a SHAPE_RATIONAL input but is
     * defensive.
     *
     * Push a NULL factor_memo around the Factor call so it uses its
     * normal (separate num/den variable lists) behaviour rather than
     * the inside-Simplify combined-scope path.  The combined-scope
     * mode refuses to factor parametric denominators like
     * `x^3 + a b + a x + b x^2` (which factors over Z[a, b][x] as
     * (a + x^2)(b + x)); the separate-scope mode handles them
     * correctly. */
    {
        const Expr* fc_src = cn ? cn : (tg ? tg : seed);
        if (!has_non_integer_power(fc_src)) {
            factor_memo_push(NULL);
            Expr* fc = traced_call_unary("Factor", fc_src);
            factor_memo_pop();
            if (fc) {
                size_t fs = score_with_func(fc, complexity_func);
                if (fs < bs || (quotient_tie_ok(input, best, fc) && fs == bs &&
                                !expr_eq(fc, best))) {
                    expr_free(best);
                    best = expr_copy(fc);
                    bs = fs;
                }
                expr_free(fc);
            }
            /* The numerator factored over the denominator as it stands
             * (issue #126): ((4 - 4 eps) y)/(-1 + y^2) ->
             * (-4 (-1 + eps) y)/(-1 + y^2), where Factor of the whole also
             * splits the denominator into (-1 + y) (1 + y) and costs more. */
            for (int pass = 0; pass < 2; pass++) {
                /* from the input (keeps its denominator), then from the
                 * Together form ((3 - 3 a) b/(1 - b^2) -> 3 (-1 + a) b/(-1 + b^2)) */
                Expr* nf = numerator_factored(pass == 0 ? input : fc_src);
                if (!nf) continue;
                size_t ns = score_with_func(nf, complexity_func);
                if (ns < bs || (pass == 0 && quotient_tie_ok(input, best, nf) && ns == bs &&
                                !expr_eq(nf, best))) {
                    expr_free(best);
                    best = nf;
                    bs = ns;
                } else {
                    expr_free(nf);
                }
            }
        }
    }

    /* The numerator grouped by one variable with factored coefficients, over
     * the input's own denominator. */
    try_numerator_collect_factor(input, &best, &bs, complexity_func);
    if (cn) try_numerator_collect_factor(cn, &best, &bs, complexity_func);

    /* A number times one sum over a monomial takes the expanded numerator
     * on a tie: (-2 (-1 + x))/y -> (2 - 2 x)/y, -((-3 + d)/x) -> (3 - d)/x,
     * as in the reference (which keeps (2 - 2 x)/y as it is). */
    if (quotient_numeric_times_sum_over_monomial(best)) {
        Expr* en2 = traced_call_unary("ExpandNumerator", best);
        if (en2) {
            size_t s2 = score_with_func(en2, complexity_func);
            if (s2 <= bs && !expr_eq(en2, best)) {
                expr_free(best);
                best = en2;
                bs = s2;
            } else {
                expr_free(en2);
            }
        }
    }

    /* Per-variable Collect on the most-canonical form (Cancel'd if
     * available, otherwise seed/input -- same fall-through reason as
     * the Factor branch above). */
    {
        const Expr* col_src = cn ? cn : (tg ? tg : seed);
        if (transform_can_fire("CollectPerVariable", col_src, NULL)) {
            CandSet next; cs_init(&next);
            try_collect_per_variable(col_src, bs, &next, &best, &bs, complexity_func);
            cs_free(&next);
        }
    }

    /* Term by term (issue #126): a sum none of whose whole-expression forms
     * improved on it gets each quotient term simplified on its own, so the
     * per-term tie rules above apply as they do to a lone quotient:
     * ((4 - 4 eps) y)/(-1 + y^2) + z -> (-4 (-1 + eps) y)/(-1 + y^2) + z,
     * as in the reference.  Taken at no worse score and only while the
     * input is still the best, so a combined form that is strictly simpler
     * (((6 - 6 a) b)/(1 + b) + c/(1 + b) -> (6 b - 6 a b + c)/(1 + b)) wins. */
    if (head_is(input, SYM_Plus) && expr_eq(best, (Expr*)input)) {
        Expr* tw = simp_rational_termwise(input, ctx, complexity_func);
        if (tw) {
            size_t ts = score_with_func(tw, complexity_func);
            if (ts <= bs && !expr_eq(tw, best)) {
                expr_free(best);
                best = tw;
                bs = ts;
            } else {
                expr_free(tw);
            }
        }
    }

    if (tg) expr_free(tg);
    if (cn) expr_free(cn);
    if (en) expr_free(en);
    if (ed) expr_free(ed);
    if (ap) expr_free(ap);
    if (assum_seed) expr_free(assum_seed);
    return best;
}

/*
 * Log/Exp pipeline. For inputs containing Log (and no trig/hyperbolic).
 * The cascade in apply_logexp_rules implements the positivity-aware
 * Log/Power identities (Log[a*b] -> Log[a]+Log[b], (a*b)^c -> a^c b^c,
 * Log[x^p] -> p Log[x], (x^p)^q -> x^(p*q)). It is force-take in
 * simp_search (correctness-preserving under positivity assumptions) and
 * we replicate that here.
 *
 * Candidate set:
 *   - LogExpRules cascade (force-take when it changes the form)
 *   - AssumptionRules (e.g. Log[Exp[x]] -> x via Log[E^x] -> x*Log[E])
 *   - Together, Cancel, Expand on the cascade output
 *
 * No round loop; no trig transforms.
 */
static Expr* simp_pipeline_logexp(const Expr* input,
                                  const AssumeCtx* ctx,
                                  const Expr* complexity_func) {
    if (simp_deadline_expired()) return expr_copy((Expr*)input);
    Expr* best = expr_copy((Expr*)input);
    size_t bs = score_with_func(best, complexity_func);

    /* SimpLogRules + LogExpRules + AssumptionRules iterated to fixed
     * point.  Order matters: SimpLogRules can produce a fused Log whose
     * argument is then collapsible by LogExpRules (e.g. fusion yields
     * Log[E^(-x)] which LogExpRules turns into -x under realness), and
     * the AssumptionRules pass can in turn expose a fresh
     * Log[positive_rational] for SimpLogRules. Two rounds suffice for
     * all observed test cases; cap at 3 to keep the cost bounded. */
    for (int rd = 0; rd < 3; rd++) {
        bool changed = false;
        if (transform_can_fire("SimpLogRules", best, ctx)) {
            clock_t t0 = simp_debug_enabled() ? clock() : 0;
            Expr* sl = simp_log_apply(best, ctx);
            if (simp_debug_enabled()) {
                simp_debug_log("SimpLogRules", best, sl,
                               simp_debug_elapsed_ms(t0));
            }
            if (sl && !expr_eq(sl, best)) {
                expr_free(best);
                best = expr_copy(sl);
                bs = score_with_func(best, complexity_func);
                changed = true;
            }
            if (sl) expr_free(sl);
        }
        if (transform_can_fire("LogExpRules", best, ctx)) {
            Expr* lr = apply_logexp_rules(best, ctx);
            if (lr && !expr_eq(lr, best)) {
                expr_free(best);
                best = expr_copy(lr);
                bs = score_with_func(best, complexity_func);
                changed = true;
            }
            if (lr) expr_free(lr);
        }
        if (!changed) break;
    }

    /* Assumption-driven rewrites on the (possibly rewritten) best.
     * Force-take semantics: an assumption-aware rewrite that actually
     * changed the form is correctness-preserving under the assumption
     * set and counts as "more simplified" even when the leaf-count
     * tiebreak is even (e.g. Log[a^p] -> p Log[a] both score 4). This
     * matches the seed-phase behaviour in simp_search. */
    if (transform_can_fire("AssumptionRules", best, ctx)) {
        Expr* ar = apply_assumption_rules(best, ctx);
        if (ar && !expr_eq(ar, best)) {
            size_t s = score_with_func(ar, complexity_func);
            if (s <= bs) {
                expr_free(best);
                best = expr_copy(ar);
                bs = s;
            }
        }
        if (ar) expr_free(ar);
    }

    /* PowBaseToExp (assumption-gated): normalize base^exp -> Exp[exp Log[base]]
     * under two-sided positivity so the hidden log-power symmetry
     * x^Log[y] = y^Log[x] is exposed and the siblings cancel. Kept only on a
     * strict complexity win (update_best), so a non-cancelling standalone
     * power is left alone. Inert without positivity facts. */
    if (ctx_has_facts(ctx) && transform_can_fire("PowBaseToExp", best, ctx)) {
        Expr* pe = transform_powbase_to_exp_assuming(best, ctx);
        if (pe) update_best(&best, &bs, pe, complexity_func);
        if (pe) expr_free(pe);
    }

    /* Log content candidate (simp_log.h): Log[2 + 2 x] -> Log[2] + Log[1 + x],
     * Log[Sqrt[u]] -> Log[u]/2, kept on a score win -- the Logs of one argument
     * written two ways cancel only once both are over their content. */
    {
        Expr* lc = simp_log_expand_content(best);
        if (lc) {
            /* x Log[3] + x Log[1 + x] - x Log[3 + 3 x] cancels only once the
             * expanded Log is distributed back over its coefficient */
            Expr* le = traced_call_unary("Expand", lc);
            Expr* lt = traced_call_unary("Together", lc);
            update_best(&best, &bs, lc, complexity_func);
            if (le) { update_best(&best, &bs, le, complexity_func); expr_free(le); }
            if (lt) { update_best(&best, &bs, lt, complexity_func); expr_free(lt); }
            expr_free(lc);
        }
    }

    /* Standard cleanup. */
    Expr* tg = traced_call_unary("Together", best);
    if (tg) update_best(&best, &bs, tg, complexity_func);
    Expr* cn = traced_call_unary("Cancel", best);
    if (cn) update_best(&best, &bs, cn, complexity_func);
    Expr* ex = traced_call_unary("Expand", best);
    if (ex) update_best(&best, &bs, ex, complexity_func);

    if (tg) expr_free(tg);
    if (cn) expr_free(cn);
    if (ex) expr_free(ex);
    return best;
}

/* ----------------------------------------------------------------------- */
/* Additive-subexpression splitter                                         */
/* ----------------------------------------------------------------------- */

/*
 * When the input is a Plus whose addends partition into >=2 disjoint
 * connected components in the free-symbol-sharing graph (e.g.
 * Cos[x] + Sin[x] + Cos[y] + Sin[y] splits into the {x} group and the
 * {y} group), simplify each component independently and return the
 * sum.
 *
 * Why: simp_search's trig transforms (Together, TrigExpand, Cancel)
 * cost super-linearly in the number of addends. When the addends
 * decompose over disjoint user-symbol sets, those pieces cannot
 * interact under any of those transforms -- simplifying each component
 * independently preserves the result while keeping each call cheap.
 * The concrete trigger was the 6-term sum
 *   Cos[x]/Sqrt[6] + Sin[x]/Sqrt[2] + Cos[y]/Sqrt[6]/3 + Sin[y]/Sqrt[2]/3
 *     - Sqrt[6] Sin[x+Pi/6]/3 - Sqrt[6] Sin[y+Pi/6]/9
 * which hits $RecursionLimit and runs for minutes when simplified as a
 * whole; each three-term piece simplifies to 0 in ~1s on its own.
 *
 * Free-symbol semantics: an addend's "free symbols" are symbol leaves
 * appearing in its argument tree, EXCLUDING numeric constants
 * (Pi, E, EulerGamma, ...) and symbols that appear ONLY as function
 * heads. So Sin[x] contributes {x}, Cos[x+y] contributes {x, y}, but
 * Sin and Cos themselves are not counted -- otherwise every all-trig
 * addend would glom into a single component and the split would never
 * fire on inputs like the case above.
 */

typedef struct {
    const char** names;     /* borrowed pointers into the input expr */
    size_t count;
    size_t cap;
} SplitSymSet;

static void split_symset_init(SplitSymSet* s) {
    s->names = NULL; s->count = 0; s->cap = 0;
}
static void split_symset_free(SplitSymSet* s) {
    free((void*)s->names);
    s->names = NULL; s->count = 0; s->cap = 0;
}
static bool split_symset_contains(const SplitSymSet* s, const char* name) {
    for (size_t i = 0; i < s->count; i++) {
        if (strcmp(s->names[i], name) == 0) return true;
    }
    return false;
}
static void split_symset_add(SplitSymSet* s, const char* name) {
    if (split_symset_contains(s, name)) return;
    if (s->count == s->cap) {
        size_t nc = s->cap == 0 ? 4 : s->cap * 2;
        const char** nn = (const char**)realloc((void*)s->names,
                                                nc * sizeof(char*));
        if (!nn) return;
        s->names = nn;
        s->cap = nc;
    }
    s->names[s->count++] = name;
}
static bool split_symset_intersects(const SplitSymSet* a,
                                    const SplitSymSet* b) {
    for (size_t i = 0; i < a->count; i++) {
        if (split_symset_contains(b, a->names[i])) return true;
    }
    return false;
}

/* Walk into args only (skip the head). Symbol leaves that aren't
 * numeric constants are added to `out`. */
static void split_collect_addend_symbols(const Expr* e, SplitSymSet* out) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (is_real_constant_symbol(e->data.symbol.name)) return;
        split_symset_add(out, e->data.symbol.name);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        split_collect_addend_symbols(e->data.function.args[i], out);
    }
}

/* Tiny union-find (path-compressed). */
static int split_uf_find(int* parent, int x) {
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}
static void split_uf_union(int* parent, int x, int y) {
    int rx = split_uf_find(parent, x);
    int ry = split_uf_find(parent, y);
    if (rx != ry) parent[rx] = ry;
}

/* Forward declaration: the splitter recurses through simp_dispatch. */
Expr* simp_dispatch(const Expr* input, const AssumeCtx* ctx,
                           const Expr* complexity_func);

/* Returns NULL when the input doesn't decompose, has fewer than 4
 * addends, or every component is a singleton (no win). On a successful
 * split, returns a freshly allocated, evaluated sum of per-component
 * simplifications. */
static Expr* simp_split_additive(const Expr* input, const AssumeCtx* ctx,
                                 const Expr* complexity_func) {
    if (!input || input->type != EXPR_FUNCTION) return NULL;
    if (!input->data.function.head ||
        input->data.function.head->type != EXPR_SYMBOL ||
        input->data.function.head->data.symbol.name != SYM_Plus)
        return NULL;
    size_t n = input->data.function.arg_count;
    if (n < 4) return NULL;

    SplitSymSet* sets = (SplitSymSet*)calloc(n, sizeof(SplitSymSet));
    int* parent = (int*)malloc(n * sizeof(int));
    if (!sets || !parent) {
        free(sets); free(parent);
        return NULL;
    }
    for (size_t i = 0; i < n; i++) {
        split_symset_init(&sets[i]);
        split_collect_addend_symbols(input->data.function.args[i], &sets[i]);
        parent[i] = (int)i;
    }
    /* Pairwise union by symbol intersection. */
    for (size_t i = 0; i < n; i++) {
        if (sets[i].count == 0) continue;
        for (size_t j = i + 1; j < n; j++) {
            if (sets[j].count == 0) continue;
            if (split_symset_intersects(&sets[i], &sets[j])) {
                split_uf_union(parent, (int)i, (int)j);
            }
        }
    }
    /* Glom each constant addend (empty symset) into the first variable
     * component so it gets simplified alongside variable terms. Without
     * this, splitting `1 + Plus[..variable terms..]` into `{1}` and the
     * rest can mask outer/inner constant cancellations: simplifying the
     * variable component independently may introduce a new constant
     * (e.g. Factor turning -1 - x^3/6 - x^4/6 into -1/6*(6 + x^3 + x^4))
     * that no longer cancels with the split-out `1`, leaving Simplify
     * non-idempotent. The glom is into a single non-empty component, not
     * duplicated, so the variable structure of the split is preserved. */
    {
        int first_non_empty = -1;
        for (size_t i = 0; i < n; i++) {
            if (sets[i].count != 0) { first_non_empty = (int)i; break; }
        }
        if (first_non_empty >= 0) {
            for (size_t i = 0; i < n; i++) {
                if (sets[i].count == 0) {
                    split_uf_union(parent, (int)i, first_non_empty);
                }
            }
        }
    }
    int* root_per = (int*)malloc(n * sizeof(int));
    for (size_t i = 0; i < n; i++) root_per[i] = split_uf_find(parent, (int)i);
    int* size_by_root = (int*)calloc(n, sizeof(int));
    for (size_t i = 0; i < n; i++) size_by_root[root_per[i]]++;

    int comp_count = 0, max_size = 0;
    for (size_t i = 0; i < n; i++) {
        if (size_by_root[i] == 0) continue;
        comp_count++;
        if (size_by_root[i] > max_size) max_size = size_by_root[i];
    }
    /* Useful split: 2+ components AND at least one component has 2+
     * addends (otherwise we'd just be re-dispatching every atom for no
     * win, and bottomup has already simplified each addend in
     * isolation). */
    if (comp_count < 2 || max_size < 2) {
        for (size_t i = 0; i < n; i++) split_symset_free(&sets[i]);
        free(sets); free(parent); free(root_per); free(size_by_root);
        return NULL;
    }

    /* Compact root -> 0..comp_count-1 index. */
    int* root_to_idx = (int*)malloc(n * sizeof(int));
    for (size_t i = 0; i < n; i++) root_to_idx[i] = -1;
    int next_idx = 0;
    for (size_t i = 0; i < n; i++) {
        int r = root_per[i];
        if (root_to_idx[r] == -1) root_to_idx[r] = next_idx++;
    }
    /* Bucket addend pointers per component. */
    Expr*** comp_addends = (Expr***)calloc(comp_count, sizeof(Expr**));
    int* comp_alloc = (int*)calloc(comp_count, sizeof(int));
    int* comp_n = (int*)calloc(comp_count, sizeof(int));
    for (size_t i = 0; i < n; i++) {
        int idx = root_to_idx[root_per[i]];
        if (comp_n[idx] == comp_alloc[idx]) {
            int nc = comp_alloc[idx] == 0 ? 4 : comp_alloc[idx] * 2;
            comp_addends[idx] = (Expr**)realloc(comp_addends[idx],
                                                nc * sizeof(Expr*));
            comp_alloc[idx] = nc;
        }
        comp_addends[idx][comp_n[idx]++] =
            expr_copy(input->data.function.args[i]);
    }

    /* Simplify each component, place results into a Plus. */
    Expr** results = (Expr**)calloc(comp_count, sizeof(Expr*));
    for (int c = 0; c < comp_count; c++) {
        Expr* sub;
        if (comp_n[c] == 1) {
            sub = comp_addends[c][0];
        } else {
            Expr* p = expr_new_function(expr_new_symbol(SYM_Plus),
                                        comp_addends[c], comp_n[c]);
            sub = evaluate(p);
            expr_free(p);
        }
        results[c] = simp_dispatch(sub, ctx, complexity_func);
        expr_free(sub);
    }
    Expr* sum_raw = expr_new_function(expr_new_symbol(SYM_Plus),
                                      results, comp_count);
    Expr* sum = evaluate(sum_raw);
    expr_free(sum_raw);

    for (size_t i = 0; i < n; i++) split_symset_free(&sets[i]);
    free(sets); free(parent); free(root_per); free(size_by_root);
    free(root_to_idx);
    for (int c = 0; c < comp_count; c++) free(comp_addends[c]);
    free(comp_addends); free(comp_alloc); free(comp_n);
    free(results);

    return sum;
}

/* simp_split_multiplicative: the multiplicative analog of
 * simp_split_additive. Decomposes a Times node whose factors fall into
 * 2+ variable-disjoint components (with at least one component holding
 * 2+ factors). Each component's sub-Times is dispatched in isolation,
 * then the per-component results are multiplied.
 *
 * Same correctness argument as the additive splitter: every transform
 * in SIMP_TRANSFORMS (Together, Cancel, Expand, Factor, TrigExpand,
 * TrigToExp, TrigFactor, TrigRoundtrip, Collect, Pythag*, half-angle,
 * Radicals) acts within a single variable's algebraic/trigonometric
 * structure -- variable-disjoint factors cannot interact under any of
 * them, so component-wise simplification preserves the answer.
 *
 * Without this pass, a stray independent factor inflates simp_search's
 * effective free-symbol budget and the heuristic gives up. With it,
 *   Tan[z] Cos[x] Cos[y] Sec[x+y] (Tan[x]+Tan[y])
 *     -> Tan[z] * simp_dispatch[Cos[x] Cos[y] Sec[x+y] (Tan[x]+Tan[y])]
 *     -> Tan[z] Tan[x+y]
 */
static Expr* simp_split_multiplicative_impl(const Expr* input,
                                       const AssumeCtx* ctx,
                                       const Expr* complexity_func) {
    if (!input || input->type != EXPR_FUNCTION) return NULL;
    if (!input->data.function.head ||
        input->data.function.head->type != EXPR_SYMBOL ||
        input->data.function.head->data.symbol.name != SYM_Times)
        return NULL;
    size_t n = input->data.function.arg_count;
    if (n < 3) return NULL;

    SplitSymSet* sets = (SplitSymSet*)calloc(n, sizeof(SplitSymSet));
    int* parent = (int*)malloc(n * sizeof(int));
    if (!sets || !parent) {
        free(sets); free(parent);
        return NULL;
    }
    for (size_t i = 0; i < n; i++) {
        split_symset_init(&sets[i]);
        split_collect_addend_symbols(input->data.function.args[i], &sets[i]);
        parent[i] = (int)i;
    }
    /* Pairwise union by symbol intersection. Empty sets (constants) stay
     * in their own singleton component -- no point dragging them in. */
    for (size_t i = 0; i < n; i++) {
        if (sets[i].count == 0) continue;
        for (size_t j = i + 1; j < n; j++) {
            if (sets[j].count == 0) continue;
            if (split_symset_intersects(&sets[i], &sets[j])) {
                split_uf_union(parent, (int)i, (int)j);
            }
        }
    }
    int* root_per = (int*)malloc(n * sizeof(int));
    for (size_t i = 0; i < n; i++) root_per[i] = split_uf_find(parent, (int)i);
    int* size_by_root = (int*)calloc(n, sizeof(int));
    for (size_t i = 0; i < n; i++) size_by_root[root_per[i]]++;

    int comp_count = 0, max_size = 0;
    for (size_t i = 0; i < n; i++) {
        if (size_by_root[i] == 0) continue;
        comp_count++;
        if (size_by_root[i] > max_size) max_size = size_by_root[i];
    }
    /* Useful split: 2+ components AND at least one component holds 2+
     * factors (singleton-only splits would just re-dispatch each atom
     * for no win). */
    if (comp_count < 2 || max_size < 2) {
        for (size_t i = 0; i < n; i++) split_symset_free(&sets[i]);
        free(sets); free(parent); free(root_per); free(size_by_root);
        return NULL;
    }

    int* root_to_idx = (int*)malloc(n * sizeof(int));
    for (size_t i = 0; i < n; i++) root_to_idx[i] = -1;
    int next_idx = 0;
    for (size_t i = 0; i < n; i++) {
        int r = root_per[i];
        if (root_to_idx[r] == -1) root_to_idx[r] = next_idx++;
    }
    Expr*** comp_factors = (Expr***)calloc(comp_count, sizeof(Expr**));
    int* comp_alloc = (int*)calloc(comp_count, sizeof(int));
    int* comp_n = (int*)calloc(comp_count, sizeof(int));
    for (size_t i = 0; i < n; i++) {
        int idx = root_to_idx[root_per[i]];
        if (comp_n[idx] == comp_alloc[idx]) {
            int nc = comp_alloc[idx] == 0 ? 4 : comp_alloc[idx] * 2;
            comp_factors[idx] = (Expr**)realloc(comp_factors[idx],
                                                nc * sizeof(Expr*));
            comp_alloc[idx] = nc;
        }
        comp_factors[idx][comp_n[idx]++] =
            expr_copy(input->data.function.args[i]);
    }

    Expr** results = (Expr**)calloc(comp_count, sizeof(Expr*));
    for (int c = 0; c < comp_count; c++) {
        Expr* sub;
        if (comp_n[c] == 1) {
            sub = comp_factors[c][0];
        } else {
            Expr* p = expr_new_function(expr_new_symbol(SYM_Times),
                                        comp_factors[c], comp_n[c]);
            sub = evaluate(p);
            expr_free(p);
        }
        results[c] = simp_dispatch(sub, ctx, complexity_func);
        expr_free(sub);
    }
    Expr* prod_raw = expr_new_function(expr_new_symbol(SYM_Times),
                                       results, comp_count);
    Expr* prod = evaluate(prod_raw);
    expr_free(prod_raw);

    for (size_t i = 0; i < n; i++) split_symset_free(&sets[i]);
    free(sets); free(parent); free(root_per); free(size_by_root);
    free(root_to_idx);
    for (int c = 0; c < comp_count; c++) free(comp_factors[c]);
    free(comp_factors); free(comp_alloc); free(comp_n);
    free(results);

    return prod;
}

static bool split_is_number(const Expr* f) {
    return f->type == EXPR_INTEGER || f->type == EXPR_BIGINT || f->type == EXPR_REAL ||
           head_is(f, SYM_Rational) || head_is(f, SYM_Complex);
}

/* Do the non-number factors of the Times `e` form one variable component? */
static bool split_rest_connected(const Expr* e) {
    size_t n = e->data.function.arg_count;
    SplitSymSet* sets = (SplitSymSet*)calloc(n, sizeof(SplitSymSet));
    int* parent = (int*)malloc(n * sizeof(int));
    for (size_t i = 0; i < n; i++) {
        split_symset_init(&sets[i]);
        if (!split_is_number(e->data.function.args[i]))
            split_collect_addend_symbols(e->data.function.args[i], &sets[i]);
        parent[i] = (int)i;
    }
    for (size_t i = 0; i < n; i++) {
        if (sets[i].count == 0) continue;
        for (size_t j = i + 1; j < n; j++)
            if (sets[j].count && split_symset_intersects(&sets[i], &sets[j]))
                split_uf_union(parent, (int)i, (int)j);
    }
    int root = -1;
    bool one = true;
    for (size_t i = 0; i < n && one; i++) {
        if (sets[i].count == 0) continue;
        int r = split_uf_find(parent, (int)i);
        if (root < 0) root = r; else if (r != root) one = false;
    }
    for (size_t i = 0; i < n; i++) split_symset_free(&sets[i]);
    free(sets); free(parent);
    return one && root >= 0;
}

/* The input whose dispatch must not split (set while it is simplified whole). */
static const Expr* g_split_whole = NULL;

/* When the split only lifts number factors off one variable component, the
 * number may distribute over a sum, so the whole product is simplified too
 * and kept when strictly simpler: Simplify[(a + 3 b)/(3 b)] is 1 + a/(3 b) as
 * in the reference (the split gave (3 + a/b)/3), while
 * 4 (-1 + z^2)/(z (1 + z^2)) keeps its 4 in front. */
static Expr* simp_split_multiplicative(const Expr* input, const AssumeCtx* ctx,
                                       const Expr* complexity_func) {
    if (input == g_split_whole) return NULL;
    Expr* split = simp_split_multiplicative_impl(input, ctx, complexity_func);
    if (!split) return NULL;
    /* Only a number other than +-1 can distribute, and only over a sum
     * factor; anything else keeps the plain split (a -1 on every negated
     * term would otherwise double the work at each level). */
    bool has_number = false, has_sum = false;
    for (size_t i = 0; i < input->data.function.arg_count; i++) {
        const Expr* f = input->data.function.args[i];
        if (split_is_number(f) &&
            !(f->type == EXPR_INTEGER && (f->data.integer == 1 || f->data.integer == -1)))
            has_number = true;
        if (head_is(f, SYM_Plus)) has_sum = true;
    }
    bool sum_den = false;
    for (size_t i = 0; i < input->data.function.arg_count; i++) {
        const Expr* f = input->data.function.args[i];
        if (head_is(f, SYM_Power) && f->data.function.arg_count == 2 &&
            head_is(f->data.function.args[0], SYM_Plus) &&
            exact_number_sign(f->data.function.args[1]) == -1) sum_den = true;
    }
    /* A sum in the denominator: the whole fraction is simplified too, so
     * its Together/Factor normal form competes with the split's:
     * (-4 (1 - eps) y)/(1 - y^2) -> (-4 (-1 + eps) y)/(-1 + y^2). */
    if (!sum_den && (!has_number || !has_sum || !split_rest_connected(input))) return split;
    const Expr* saved = g_split_whole;
    g_split_whole = input;
    Expr* whole = simp_dispatch(input, ctx, complexity_func);
    g_split_whole = saved;
    size_t sw = whole ? score_with_func(whole, complexity_func) : 0;
    size_t ss = score_with_func(split, complexity_func);
    /* A fraction with a sum denominator is the rational pipeline's to
     * decide, ties included (#126: ((4 - 4 eps) y)/(-1 + y^2)). */
    if (whole && (sw < ss || (sum_den && sw == ss))) {
        expr_free(split);
        return whole;
    }
    if (whole) expr_free(whole);
    return split;
}

/* simp_dispatch is the public entry point. It runs the shape classifier
 * and forwards to a specialised pipeline. SHAPE_TRIG and SHAPE_GENERAL
 * fall through to simp_search; trig is the heuristic search's strongest
 * domain, and general inputs need the full machinery. */
/* Is e built from numbers and symbols by Plus, Times and Power alone? */
static bool simp_kernel_free(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return e->type != EXPR_STRING;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const char* n = h->data.symbol.name;
    if (n != SYM_Plus && n != SYM_Times && n != SYM_Power && n != SYM_Rational && n != SYM_Complex)
        return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!simp_kernel_free(e->data.function.args[i])) return false;
    return true;
}

static Expr* simp_dispatch_impl(const Expr* input, const AssumeCtx* ctx,
                                const Expr* complexity_func);

/* simp_dispatch: the per-node chain below, counted for Internal`SimplifyStats
 * (simp_stats.h; one branch when the stats are off). */
Expr* simp_dispatch(const Expr* input, const AssumeCtx* ctx,
                           const Expr* complexity_func) {
    double ss_t;
    Expr* out;
    return SS_TIMED(SS_DISPATCH, out, simp_dispatch_impl(input, ctx, complexity_func));
}

static Expr* simp_dispatch_impl(const Expr* input, const AssumeCtx* ctx,
                                const Expr* complexity_func) {
    double ss_t;                        /* SS_TIMED's clock */
    Expr* ss_out;
    /* Whole-call TimeConstraint: bail with the input unchanged if the deadline
     * has passed. This is the one check that covers the SHAPE_RATIONAL input
     * routed straight here from builtin_simplify (bypassing simp_search's local
     * window) and every recursive dispatch below. */
    if (simp_deadline_expired()) return expr_copy((Expr*)input);
    /* Universal Power-identity seeds: PrimeRebase and PowerOneify are
     * cheap, inert-by-default rewrites that benefit every pipeline
     * (POLYNOMIAL, RATIONAL, LOGEXP, TRIG, GENERAL alike).  Both are
     * idempotent on their fixed point, so the strict-win recursion
     * below terminates after at most one rebase + one oneify cascade.
     * Score-gated: only adopt the rewrite when it strictly beats the
     * input; otherwise fall through to the normal classifier route. */
    {
        Expr* alt = transform_prime_rebase(input);
        if (alt) {
            if (!expr_eq(alt, input)) {
                size_t s_alt = score_with_func(alt, complexity_func);
                size_t s_in = score_with_func(input, complexity_func);
                if (s_alt < s_in) {
                    Expr* result = simp_dispatch(alt, ctx, complexity_func);
                    expr_free(alt);
                    return result;
                }
            }
            expr_free(alt);
        }
    }
    {
        Expr* alt = transform_power_oneify(input);
        if (alt) {
            if (!expr_eq(alt, input)) {
                size_t s_alt = score_with_func(alt, complexity_func);
                size_t s_in = score_with_func(input, complexity_func);
                if (s_alt < s_in) {
                    Expr* result = simp_dispatch(alt, ctx, complexity_func);
                    expr_free(alt);
                    return result;
                }
            }
            expr_free(alt);
        }
    }
    /* PowerDistribute: principal-branch power-distribution rewrites that
     * are universally sound -- (-c)^e split, constant-positive base
     * distribute, and integer-exponent distribute (via ctx).  Same
     * recursion shape as the rebase / oneify gates above: only adopt
     * the rewrite when it strictly beats the input on score. */
    {
        Expr* alt = transform_power_distribute(input, ctx);
        if (alt) {
            if (!expr_eq(alt, input)) {
                size_t s_alt = score_with_func(alt, complexity_func);
                size_t s_in = score_with_func(input, complexity_func);
                if (s_alt < s_in) {
                    Expr* result = simp_dispatch(alt, ctx, complexity_func);
                    expr_free(alt);
                    return result;
                }
            }
            expr_free(alt);
        }
    }
    /* PowerContent: (c u)^e -> c^e u^e for the positive rational content c
     * of a sum base (non-integer e).  Ties go to the rewrite, as in the
     * reference (Simplify[(4 a + 4 b)^e] is 4^e (a + b)^e); the result is
     * its own fixed point (the sums are left content-free), so the
     * recursion stops after one step. */
    {
        Expr* alt = transform_power_content(input);
        if (alt) {
            if (!expr_eq(alt, input)) {
                size_t s_alt = score_with_func(alt, complexity_func);
                size_t s_in = score_with_func(input, complexity_func);
                if (s_alt <= s_in) {
                    Expr* result = simp_dispatch(alt, ctx, complexity_func);
                    expr_free(alt);
                    return result;
                }
            }
            expr_free(alt);
        }
    }
    /* NegativeBasePower: c^(k + r) -> c^k c^r for a negative rational c and
     * an exact number k.  Ties go to the rewrite, as in the reference
     * (Simplify[(-1)^(2 + n) a] is (-1)^n a, Simplify[(-1)^(1 + x) a] is
     * -(-1)^x a); the result has no number left in such an exponent, so the
     * recursion stops after one step. */
    {
        Expr* alt = transform_negative_base_power(input);
        if (alt) {
            if (!expr_eq(alt, input)) {
                size_t s_alt = score_with_func(alt, complexity_func);
                size_t s_in = score_with_func(input, complexity_func);
                if (s_alt <= s_in) {
                    Expr* result = simp_dispatch(alt, ctx, complexity_func);
                    expr_free(alt);
                    return result;
                }
            }
            expr_free(alt);
        }
    }
    /* RadicalCanon: split Power[Rational[a,b], q] into Power[a,q] *
     * Power[b,-q] and rationalise Power[positive_int, negative_rational]
     * into Power[..., positive_residue] / a^k.  Forces equivalent radical
     * shapes (Sqrt[1/2] vs 1/Sqrt[2] vs Sqrt[2]/2) into a single canonical
     * representation so additive cancellations like
     *     -Sqrt[1/2]/3 + Sqrt[2]/6  ->  0
     * fire instead of being trapped behind shape divergence.  This is
     * NOT a strict-win gate: even when the score is the same, the rewrite
     * is correctness-preserving and always yields the more useful form
     * for downstream additive cancellation; the score check below uses
     * <= rather than <. */
    {
        Expr* alt = transform_radical_canon(input);
        if (alt) {
            if (!expr_eq(alt, input)) {
                size_t s_alt = score_with_func(alt, complexity_func);
                size_t s_in = score_with_func(input, complexity_func);
                if (s_alt <= s_in) {
                    Expr* result = simp_dispatch(alt, ctx, complexity_func);
                    expr_free(alt);
                    return result;
                }
            }
            expr_free(alt);
        }
    }

    /* Try to decompose a Plus into disjoint-variable components and
     * simplify each independently. Each connected component's sub-Plus
     * cannot itself decompose further, so the recursion through
     * simp_dispatch terminates in one level. */
    Expr* split;
    SS_RUN(SS_D_SPLIT, split, simp_split_additive(input, ctx, complexity_func));
    if (split) return split;
    /* Same idea for Times: lift variable-disjoint factors out of the
     * search space. */
    Expr* tsplit;
    SS_RUN(SS_D_SPLIT, tsplit, simp_split_multiplicative(input, ctx, complexity_func));
    if (tsplit) return tsplit;

    /* Multi-generator radical-rational fast path: combine rational
     * functions of two or more distinct radical generators (e.g.
     * a^(1/3) and (a+b x)^(1/3)) by reducing modulo their generator
     * relations.  Returns NULL when fewer than two positive radical
     * bases are present or the reduction does not strictly improve the
     * input, so every other case falls through unchanged. */
    /* Canonical form over the algebraic function field of the radicals
     * (rationalised denominator, radicand factors absorbed back): a decision
     * procedure for radical-rational identities, any number of radicals,
     * parameters and nesting. NULL unless it strictly improves the input. */
    /* Both normalise over the radicals with every other kernel opaque, so a
     * win can still hide a trig or special-function identity among those
     * kernels: 2/3 Sqrt[2/3] Cos[x] + 2/3 Sqrt[2] Sin[x] - 4/3 Sqrt[2/3]
     * Sin[x + Pi/6] lifts to 2/3 Sqrt[2/3] (Cos[x] + Sqrt[3] Sin[x] -
     * 2 Sin[x + Pi/6]), which is 0.  The improved form goes through the
     * dispatch again; it is the stage's own fixed point (each returns NULL
     * unless it strictly lowers the score), so this recursion is one deep. */
    {
        Expr* af;
        SS_RUN(SS_D_ALGFIELD, af, simp_algebraic_field_node(input, ctx, complexity_func));
        /* A large kernel-free result (numbers, symbols, Plus / Times / Power
         * only) has no other kernel for the second pass to find an identity
         * among, and that pass is a whole search (~0.6 s at 400 leaves, run on
         * every sub-node of a Trager answer) which then only refactors. */
        if (af && simp_kernel_free(af) && leaf_count_internal(af, true) > 150) return af;
        if (af) {
            Expr* again = simp_dispatch(af, ctx, complexity_func);
            if (again && score_with_func(again, complexity_func) < score_with_func(af, complexity_func)) {
                expr_free(af);
                return again;
            }
            if (again) expr_free(again);
            return af;
        }
    }
    {
        Expr* rr;
        SS_RUN(SS_D_RADRAT, rr, simp_radical_rational(input, ctx, complexity_func));
        if (rr) {
            Expr* again = simp_dispatch(rr, ctx, complexity_func);
            if (again && score_with_func(again, complexity_func) < score_with_func(rr, complexity_func)) {
                expr_free(rr);
                return again;
            }
            if (again) expr_free(again);
            return rr;
        }
    }

    /* Special-function families: kernels whose shift arguments differ by
     * integers (Bessel orders, Gamma arguments, hypergeometric parameters,
     * ...) are tied by exact recurrences, so rewrite each family onto one
     * basis -- plus canonical generators, reflections and Wronskian pairs --
     * before the shape pipelines treat them as independent generators.
     * NULL after one cheap tree scan on inputs with no registered head, and
     * whenever the rewrite does not strictly lower the score. */
    {
        Expr* sf;
        SS_RUN(SS_D_SFENGINE, sf, simp_special_functions(input, ctx, complexity_func));
        if (sf) return sf;
    }

    SimpShape shape = simp_classify(input);
    switch (shape) {
        case SIMP_SHAPE_POLYNOMIAL:
            return SS_TIMED(SS_P_POLYNOMIAL, ss_out, simp_pipeline_polynomial(input, ctx, complexity_func));
        case SIMP_SHAPE_RATIONAL:
            return SS_TIMED(SS_P_RATIONAL, ss_out, simp_pipeline_rational(input, ctx, complexity_func));
        case SIMP_SHAPE_LOGEXP:
            return SS_TIMED(SS_P_LOGEXP, ss_out, simp_pipeline_logexp(input, ctx, complexity_func));
        case SIMP_SHAPE_TRIG: {
            /* Fast algebraic normal-form pre-check for rational
             * functions of Sin/Cos/Sinh/Cosh (and Tan/Cot/Sec/Csc/Tanh/
             * etc. after preprocessing). Strict leaf-count gate inside:
             * returns NULL when the algorithm does not apply or does
             * not strictly improve the input, so we fall through to
             * simp_search unchanged in those cases. */
            double t_trig = simp_stats_t0(SS_P_TRIG);
            Expr* tr = simp_trig_rational(input, ctx, complexity_func);
            if (!tr) tr = simp_search(input, ctx, complexity_func);
            simp_stats_note(SS_P_TRIG, t_trig, tr != NULL);
            return tr;
        }
        case SIMP_SHAPE_GENERAL:
        default:
            return SS_TIMED(SS_P_GENERAL, ss_out, simp_search(input, ctx, complexity_func));
    }
}

Expr* simp_search(const Expr* original_input, const AssumeCtx* ctx,
                         const Expr* complexity_func) {
    /* Phase 0: pre-apply the Abs structural rules. These (idempotent,
     * force-take) rewrites canonicalise Abs[Times[...]] -> product of Abs,
     * Abs[Abs[x]] -> Abs[x], Abs[E^z] -> E^Re[z], etc. Doing it here
     * (rather than as a regular seed) means the rest of the search starts
     * from the rewritten form -- otherwise the original (often smaller in
     * leaf count) re-enters the candidate set and the leaf-count tiebreak
     * brings us right back. */
    Expr* abs_pre = transform_can_fire("AbsRules", original_input, ctx)
                        ? apply_abs_rules(original_input, ctx)
                        : NULL;
    const Expr* input;
    if (abs_pre && !expr_eq(abs_pre, original_input)) {
        if (simp_debug_enabled()) {
            simp_debug_log("AbsRules", original_input, abs_pre, 0.0);
        }
        input = abs_pre;
    } else {
        if (abs_pre) { expr_free(abs_pre); abs_pre = NULL; }
        input = original_input;
    }

    /* Phase 0b: pre-apply Sqrt[_^2] rewrites. Same rationale as the Abs
     * pre-apply above: turn Sqrt[e^2] into e / -e / Abs[e] before the
     * candidate search starts, so the rewritten form anchors the leaf-
     * count tiebreak. Built on top of the (already canonicalised) `input`
     * so the two phases compose. */
    Expr* sqsq_pre = transform_can_fire("SqrtSquareRules", input, ctx)
                         ? apply_sqrt_of_square_rules(input, ctx)
                         : NULL;
    if (sqsq_pre && !expr_eq(sqsq_pre, input)) {
        if (simp_debug_enabled()) {
            simp_debug_log("SqrtSquareRules", input, sqsq_pre, 0.0);
        }
        input = sqsq_pre;
    } else {
        if (sqsq_pre) { expr_free(sqsq_pre); sqsq_pre = NULL; }
    }

    /* Phase 0c: radical NUMERIC-CONSTANT canonicalisation via RootReduce.  The
     * evaluator keeps distinct radical spellings of one algebraic number
     * (Sqrt[3/2] vs Sqrt[6]/2, Power[2,-1/2] vs Sqrt[2]/2) that block
     * cancellation in the leaf-count search, so a genuinely-zero difference of
     * radical constants survives as a nonzero-looking form.  RootReduce
     * canonicalises the algebraic number exactly; anchor the search on it when
     * strictly simpler (gated to variable-free radical inputs in
     * transform_can_fire, so this is a no-op on symbolic expressions). */
    Expr* rr_pre = transform_can_fire("RootReduce", input, ctx)
                       ? traced_call_unary("RootReduce", input)
                       : NULL;
    if (rr_pre && !expr_eq(rr_pre, input) &&
        !simp_contains_root_head(rr_pre) &&
        score_with_func(rr_pre, complexity_func)
            < score_with_func((Expr*)input, complexity_func)) {
        if (simp_debug_enabled())
            simp_debug_log("RootReduce", input, rr_pre, 0.0);
        input = rr_pre;
    } else {
        if (rr_pre) { expr_free(rr_pre); rr_pre = NULL; }
    }

    /* Phase 0d: qqbar coefficient canonicalisation.  Unlike Phase 0c (which is
     * gated to variable-FREE radical constants), this fires whenever a Root[...]
     * object is present, even alongside a free variable, and canonicalises every
     * maximal constant-algebraic subexpression via qqbar:
     *   - bare Root arithmetic collapses: Root[1+#^4&,2]^3 + Root[1+#^4&,2] ->
     *     I Sqrt[2];
     *   - the algebraic-number COEFFICIENTS of a polynomial / rational / trig
     *     form are folded and unified, so a vanishing combination drops out and
     *     the downstream search sees canonical (and fewer distinct) constants.
     * flint_qqbar_reduce_coeffs only reduces numbers (never the multivariate
     * poly engine) so it is cheap and cannot blow up; it returns NULL when FLINT
     * is compiled out.  Evaluate once (folding Times[0,_] etc.) and anchor the
     * search on the result when it is no worse (<=, so canonicalising Root
     * coefficients that merely tie is still taken). */
    Expr* qq_pre = simp_contains_root_head(input)
                       ? flint_qqbar_reduce_coeffs(input, QQBAR_METHOD_AUTOMATIC)
                       : NULL;
    if (qq_pre) qq_pre = eval_and_free(qq_pre);
    if (qq_pre && !expr_eq(qq_pre, input) &&
        score_with_func(qq_pre, complexity_func)
            <= score_with_func((Expr*)input, complexity_func)) {
        if (simp_debug_enabled())
            simp_debug_log("QQBarCoeffs", input, qq_pre, 0.0);
        input = qq_pre;
    } else {
        if (qq_pre) { expr_free(qq_pre); qq_pre = NULL; }
    }

    /* Phase 0e: inverse-trig complementary-angle collapse.  ArcSin[u]+
     * ArcCos[u], ArcTan[u]+ArcCot[u], ArcSec[u]+ArcCsc[u] -> Pi/2 are
     * unconditional identities that replace a variable-bearing pair with
     * a constant.  Anchor the search on the collapsed form (as with the
     * Abs / Sqrt[_^2] pre-passes) so it is not lost to the leaf-count
     * tiebreak: Pi/2 scores 5 (the Rational[1,2] digit penalty), so a
     * scored seed ties on the bare pair and loses outright once the input
     * carries extra terms (the pair + y: Pi/2+y scores 7 > 6).  The
     * transform is inert (returns an equal copy) on inputs with no
     * complementary pair. */
    Expr* invc_pre = transform_invtrig_complement(input);
    if (invc_pre && !expr_eq(invc_pre, input)) {
        if (simp_debug_enabled())
            simp_debug_log("InvtrigComplement", input, invc_pre, 0.0);
        input = invc_pre;
    } else {
        if (invc_pre) { expr_free(invc_pre); invc_pre = NULL; }
    }

    Expr* best = expr_copy((Expr*)input);
    size_t best_score = score_with_func(best, complexity_func);

    /* TimeConstraint: arm a LOCAL per-subexpression deadline from the current
     * dynamically-scoped budget. The HUGE_VAL sentinel keeps the unlimited
     * (default) path free of any clock read -- deadline stays HUGE_VAL and
     * every check below short-circuits. On expiry we `goto search_done`, which
     * returns the best-so-far form and frees seeds/abs_pre/sqsq_pre/rr_pre via
     * the existing cleanup -- a normal C return, so nothing leaks. */
    double simp_deadline = HUGE_VAL;
    {
        double budget = simp_current_time_budget();
        if (budget > 0.0 && budget < HUGE_VAL)
            simp_deadline = simp_budget_seconds() + budget;
    }

    CandSet seeds;
    cs_init(&seeds);
    cs_add_or_free(&seeds, expr_copy((Expr*)input));

    /* Assumption-derived alternatives. An assumption-aware rewrite that
     * actually changed the form is correctness-preserving under the
     * assumption set and is by definition more "simplified" than the
     * input, even if the leaf-count tiebreak is even (e.g.
     * Log[x^p] -> p Log[x] both score 4). Force-take it as the new best
     * so long as it isn't strictly worse. */
    if (transform_can_fire("AssumptionRules", input, ctx)) {
        bool dbg = simp_debug_enabled();
        clock_t t0 = dbg ? clock() : 0;
        Expr* alt = apply_assumption_rules(input, ctx);
        if (dbg) simp_debug_log("AssumptionRules", input, alt, simp_debug_elapsed_ms(t0));
        if (alt && !expr_eq(alt, input)) {
            size_t s = score_with_func(alt, complexity_func);
            if (s <= best_score) {
                expr_free(best);
                best = expr_copy(alt);
                best_score = s;
            }
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Logexp rewriter seed. The Log/Power identities (Log[a b] -> Log[a] +
     * Log[b], (a b)^c -> a^c b^c, (a^p)^q -> a^(p q), ...) typically
     * INCREASE leaf count, so they cannot win the standard complexity
     * tiebreak. We force them as the new best regardless of score: the
     * cascade is correctness-preserving under positivity assumptions and
     * the user's intent (per the documented rule cascade) is that they
     * fire whenever conditions are met. Downstream transforms (Cancel,
     * Together, ...) cannot recombine an expanded log/power, so the
     * expanded form persists through the rest of the search. */
    if (transform_can_fire("LogExpRules", input, ctx)) {
        bool dbg = simp_debug_enabled();
        clock_t t0 = dbg ? clock() : 0;
        Expr* alt = apply_logexp_rules(input, ctx);
        if (dbg) simp_debug_log("LogExpRules", input, alt, simp_debug_elapsed_ms(t0));
        if (alt && !expr_eq(alt, input)) {
            expr_free(best);
            best = expr_copy(alt);
            best_score = score_with_func(best, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* SimpLogRules seed. Force-take when it changes the form: Pass A
     * (prime decomposition of Log[rational]) and Pass B (linear
     * combination fuser) are correctness-preserving under positivity
     * and frequently expose dramatic cancellations on inputs with both
     * trig and log heads (e.g. Log[Sin] - Log[Tan] - Log[Cos] in
     * SIMP_SHAPE_TRIG inputs that bypass simp_pipeline_logexp). */
    if (contains_log(input)) {
        bool dbg = simp_debug_enabled();
        clock_t t0 = dbg ? clock() : 0;
        Expr* alt = simp_log_apply(input, ctx);
        if (dbg) simp_debug_log("SimpLogRules", input, alt,
                                simp_debug_elapsed_ms(t0));
        if (alt && !expr_eq(alt, input)) {
            expr_free(best);
            best = expr_copy(alt);
            best_score = score_with_func(best, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }
    /* Log content seed (simp_log.h), score-gated like any other candidate. */
    if (contains_log(input)) {
        Expr* lc = simp_log_expand_content(best);
        if (lc) {
            size_t s_lc = score_with_func(lc, complexity_func);
            if (s_lc < best_score) {
                expr_free(best);
                best = expr_copy(lc);
                best_score = s_lc;
            }
            cs_add_or_free(&seeds, lc);
        }
    }


    /* Roundtrip seed. Score-gate the seed propagation: TrigRoundtrip
     * runs Together inside, which on pure-real Sinh/Cosh exp forms can
     * factor out an asymmetric E^(-kx) that introduces a high-frequency
     * E^(2kx) term in the cofactor (e.g.
     * Together[-1/2 + 1/4 E^(-2x) + 1/4 E^(2x)]
     *   ->  1/4 E^(-2x) (1 - 2 E^(2x) + E^(4x))).
     * ExpToTrig then turns that into a 16-term Cosh/Sinh product that
     * subsequent transforms (Together, Cancel, Factor) all consume
     * 100s of ms on. update_best still picks the result if it's a win;
     * we only refuse to propagate dramatic blow-ups as a seed for
     * further exploration. */
    if (transform_can_fire("TrigRoundtrip", input, NULL)) {
        Expr* alt = transform_trig_roundtrip(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            size_t alt_score = score_with_func(alt, complexity_func);
            size_t input_score = score_with_func(input, complexity_func);
            if (alt_score <= 2 * input_score + 8) {
                cs_add_or_free(&seeds, alt);
            } else {
                expr_free(alt);
            }
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* ExpToTrig seed. TrigRoundtrip is gated on contains_trig_or_hyperbolic
     * which rejects pure-Exp inputs (e.g.
     * `-1 + (-E^-x + E^x)^2/(E^-x + E^x)^2` has no Cosh/Sinh head and so
     * misses the entire trig pipeline). ExpToTrig converts E^... into
     * Cosh/Sinh form, after which PythagReduce / Together / Cancel can
     * collapse the result (the example above lands at `-Sech[x]^2`).
     * Score-gate the seed propagation the same way TrigRoundtrip does:
     * keep wins as the new best, but only forward seeds that haven't
     * blown up the structure. Skip when the input already has trig or
     * hyperbolic heads -- TrigRoundtrip handles that case. */
    if (contains_exp_form(input) && !contains_trig_or_hyperbolic(input)) {
        bool dbg = simp_debug_enabled();
        clock_t t0 = dbg ? clock() : 0;
        Expr* alt = call_unary_copy("ExpToTrig", input);
        if (dbg) simp_debug_log("ExpToTrigSeed", input, alt,
                                simp_debug_elapsed_ms(t0));
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            size_t alt_score = score_with_func(alt, complexity_func);
            size_t input_score = score_with_func(input, complexity_func);
            if (alt_score <= 2 * input_score + 8) {
                cs_add_or_free(&seeds, alt);
            } else {
                expr_free(alt);
            }
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* PowBaseToExp seed (assumption-gated). Under positivity, rewrite
     * base^exp -> Exp[exp Log[base]] so the hidden log-power symmetry
     * x^Log[y] = y^Log[x] is exposed and cancels. Score-gate the seed
     * propagation exactly like the ExpToTrig seed above: keep a win as the
     * new best, forward only non-blown-up seeds. Run only with non-empty
     * facts -- prov_pos on a free symbol is false, so it is inert without
     * positivity assumptions and costs nothing on the common path. */
    if (ctx_has_facts(ctx) && transform_can_fire("PowBaseToExp", input, ctx)) {
        bool dbg = simp_debug_enabled();
        clock_t t0 = dbg ? clock() : 0;
        Expr* alt = transform_powbase_to_exp_assuming(input, ctx);
        if (dbg) simp_debug_log("PowBaseToExp", input, alt,
                                simp_debug_elapsed_ms(t0));
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            size_t alt_score = score_with_func(alt, complexity_func);
            size_t input_score = score_with_func(input, complexity_func);
            if (alt_score <= 2 * input_score + 8) {
                cs_add_or_free(&seeds, alt);
            } else {
                expr_free(alt);
            }
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Pythagorean square-completion seed. Idempotent on inputs without the
     * 1 +/- 2 Sin Cos shape, so always cheap to try. */
    {
        Expr* alt = transform_pythag_square_complete(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Pythagorean reduction seed (1 - Cos^2 -> Sin^2, etc.). Strict
     * leaf-count win when it fires; inert otherwise. */
    {
        Expr* alt = transform_pythag_reduce(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Pythagorean canonicalizer seed: substitute Cos^(2k) -> (1 - Sin^2)^k
     * (or the reverse) globally and Expand. Catches difference-of-squares
     * trig products that, after Expand, leave coefficient-bearing Cos^2
     * factors PythagReduce cannot match. The transform itself only
     * returns a strict-score win, so passing it through update_best is
     * safe: it never propagates a worse seed. */
    {
        Expr* alt = transform_pythag_canon(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Trig-log canonicalization seed: Log[Sec[u]^2] -> -Log[Cos[u]^2] (and the
     * Csc/1+Tan^2/1+Cot^2/hyperbolic analogues). Normalizing a log of a
     * reciprocal-squared trig form into the Cos/Sin base lets the log-fusion
     * pass cancel it against a sibling Log[Cos^2]/Log[Sin^2] (SIMPLIFY_GAPS.md
     * Family 2 / SIMPLIFY_DEFICIENCIES.md D2). Valid only for real u (on the
     * complex plane Log[1/w] = -Log[w] fails where w < 0), so it is applied
     * only where the assumptions prove u real; seeded (score-gated) so it
     * propagates only when it does not enlarge. */
    {
        Expr* alt = transform_trig_log_canon(input, ctx);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }
    if (simp_best_is_zero(best)) goto search_done;

    /* TrigReduce seed.  The product-to-sum / power-reduction pass
     * collapses inputs like `(Sin[x]+Cos[x])^4 - (1+Sin[2x])^2` directly
     * to 0 (after internal Expand + angle-addition collapse) in a few
     * ms.  The same call appears later in the round loop's
     * SIMP_TRANSFORMS table at index 11, which means without this seed
     * the search runs Factor (~28 ms), TrigFactor (~14 ms),
     * FactorSquareFree (~9 ms), etc. on the input *before* TrigReduce
     * gets a turn, even though TrigReduce alone is enough.  Promoting
     * it to the seed phase + relying on simp_best_is_zero to short-
     * circuit afterwards turns ~220 ms into ~5 ms on this shape.  Inert
     * (returns the input unchanged via the trig_memo no-op cycle) when
     * the input has no trig-product structure to reduce. */
    if (transform_can_fire("TrigReduce", input, NULL)) {
        Expr* alt = traced_call_unary("TrigReduce", input);
        if (alt) {
            if (!expr_eq(alt, input)) {
                update_best(&best, &best_score, alt, complexity_func);
                size_t alt_score = score_with_func(alt, complexity_func);
                size_t input_score = score_with_func(input, complexity_func);
                /* Same blow-up guard TrigRoundtrip uses: keep the wins,
                 * drop catastrophically larger candidates from the seed
                 * set so they don't seed a wave of expensive Factor/
                 * TrigFactor work in subsequent rounds. */
                if (alt_score <= 2 * input_score + 8) {
                    cs_add_or_free(&seeds, alt);
                } else {
                    expr_free(alt);
                }
            } else {
                expr_free(alt);
            }
        }
    }
    if (simp_best_is_zero(best)) goto search_done;

    /* Trig-at-rational-Pi canonicalization seed.  Picks a unique
     * Sin-vs-Cos / Tan-vs-Cot / Sec-vs-Csc representation per pair,
     * which lets pairs like Cos[4 Pi/9] - Sin[Pi/18] (both lower to
     * Sin[Pi/18]) and 1/8 (Cos[4 Pi/9] + Cos[5 Pi/9]) (lowers to
     * 1/8 (Sin[Pi/18] + (-Sin[Pi/18])) = 0) cancel additively in
     * the surrounding Plus.  Idempotent and inert when the input
     * has no rational-Pi trig calls. */
    {
        Expr* alt = simp_trig_pi_canon(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* TanAddition seed: search for triples (a, b, c=a+b) among the trig
     * args appearing in the input and rewrite Tan[c]/Cot[c]/etc. via
     * the angle-addition formula in terms of Tan[a], Tan[b].  Catches
     * shapes like Tan[2] Tan[3] - 1 + (Tan[2]+Tan[3])/Tan[5] -> 0 (since
     * 5 = 2+3) which would otherwise go un-recognised because TrigExpand
     * only fires on literal-Plus arguments.  Inert when fewer than three
     * distinct trig args appear or when no pair sums to a third arg. */
    {
        Expr* alt = transform_tan_addition(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }
    if (simp_best_is_zero(best)) goto search_done;

    /* Half-angle tangent / Tanh seed. Idempotent on inputs without
     * the Sin/(1+Cos) (resp. Sinh/(1+Cosh)) shape. */
    {
        Expr* alt = transform_halfangle(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* TimeConstraint checkpoint, mid seed phase: the radical machinery that
     * follows (Radicals, DenestSqrt, Cuberoot, Algebraic, Factorial) is the
     * most expensive cluster of seed transforms, so bail here with the
     * best-so-far (set by the cheaper seeds above) rather than entering it on
     * an already-exhausted budget. */
    if (simp_past_deadline(simp_deadline))
        goto search_done;

    /* Radical product seed: collapses Sqrt[a]*Sqrt[b] -> Sqrt[a*b] for
     * positive integer a, b (and similarly for higher rational
     * exponents).  Inert on inputs without Power[+integer, Rational]
     * factors. */
    {
        Expr* alt = simp_radicals(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Assumption-gated radical-product combine seed: Sqrt[a] Sqrt[b] ->
     * Sqrt[a b] (symbolic bases) when each base is provably non-negative under
     * the active assumptions.  Inert without assumptions.  Closes e.g.
     * Sqrt[x-1] Sqrt[x+1] - Sqrt[x^2-1] under x > 1. */
    if (ctx && ctx_has_facts(ctx)) {
        Expr* alt = simp_radical_combine_assuming(input, ctx);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* The common-factor lift is applied as a final-form polish after
     * simp_bottomup completes (see builtin_simplify), not as a search
     * seed. Wiring it into the round loop or the seed phase changes the
     * structural shape of intermediate forms in ways that interact badly
     * with TrigExpand / TrigReduce on multi-variable trig inputs. */

    /* Sqrt-of-Sqrt denesting seed (phase-1 radical denesting). Fires the
     * half-sum identity Sqrt[A + b Sqrt[C]] -> Sqrt[(A+s)/2] +/- Sqrt[(A-s)/2]
     * where s^2 = A^2 - b^2 C is detected via integer/rational
     * perfect-square or polynomial FactorSquareFree. Inert (returns the
     * input copy) when no Sqrt[Plus[...]] subtree denests cleanly under
     * the active assumption set. See the simp_denest_sqrt section above
     * for branch-soundness preconditions. */
    {
        Expr* alt = simp_denest_sqrt(input, ctx);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Denominator-rationalisation seed (phase-2 radical simplification).
     * Walks the tree looking for Power[denom, -1] where denom is a
     * polynomial in radicals over a single positive integer base c,
     * and computes the inverse via extended-Euclidean in
     * Q[α]/(α^n - c). Closes user cases like 1/(2^(1/3) - 1) ->
     * 4^(1/3) + 2^(1/3) + 1. Inert when no such Power[denom, -1]
     * subtree exists or when denom involves multiple distinct integer
     * bases (out of scope for the current single-extension
     * implementation). */
    {
        Expr* alt = simp_rationalize_denom(input, ctx);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Cube-root denesting / sum-of-conjugates seed (phase-3). Pattern A:
     * (a + b sqrt(c))^(1/3) -> p + q sqrt(c) via small-grid search.
     * Pattern B: (a+b sqrt(c))^(1/3) + (a-b sqrt(c))^(1/3) -> rational
     * via Cardano discriminant + rational-root test. Inert otherwise. */
    {
        Expr* alt = simp_cuberoot(input, ctx);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Algebraic-extension seed: substitute each Sqrt[u_i] by a fresh
     * generator g_i, reduce in K(vars)[g_1,...,g_n]/(g_i^2 - u_i), and
     * rationalise the denominator by successive sigma-conjugation.
     * Collapses identities ordinary Together / Cancel cannot see, e.g.
     *   (x/Sqrt[x^2+1] + 1) / ((Sqrt[x^2+1] + x)^2 + 1)  ->  1/(2 + 2 x^2)
     * Inert when there is no surd, when any surd has q != 2, or when
     * the input contains an explicit complex literal. */
    {
        Expr* alt = simp_algebraic(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Roots-of-unity seed. Reduces sums of (-1)^(p/q) and E^(I p Pi/q)
     * via the minimal polynomial Phi_{2Q}(x); see
     * simp_roots_of_unity above. Idempotent and inert when the input
     * has no root-of-unity atoms. */
    {
        Expr* alt = simp_roots_of_unity(input);
        if (alt && !expr_eq(alt, input)) {
            update_best(&best, &best_score, alt, complexity_func);
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Factorial seed. Decomposes every Factorial[arg] as arg = sym + c,
     * groups by sym, and rewrites each call into Factorial[base] times
     * an explicit Pochhammer product so common Factorial[base] factors
     * cancel/absorb under Together / Cancel / Expand. A re-fold pass
     * then absorbs (base+1)(base+2)...(base+k) cofactors back into
     * Factorial[base+k] (with up to two missing-factor gap-fills). The
     * separate (2v)!/(2^v v!) -> Factorial2[2v-1] check piggybacks on
     * the same walk. Inert when the input has no Factorial atoms.
     *
     * Force-take semantics (mirroring LogExpRules / AssumptionRules): a
     * shape-changing factorial rewrite is by definition "more simplified"
     * even when the SimplifyCount tiebreak ties. The default complexity
     * measure cannot distinguish (n-2)!/n! (count 11) from 1/(n^2-n)
     * (count 11) but the latter is unambiguously the canonical form. We
     * force-take whenever the number of Factorial atoms strictly drops
     * (or stays the same and the leaf count is no worse). */
    if (transform_can_fire("FactorialRules", input, NULL)) {
        Expr* alt = simp_factorial(input, ctx);
        if (alt && !expr_eq(alt, input)) {
            size_t s = score_with_func(alt, complexity_func);
            /* Count Factorial atoms in input and alt. */
            size_t fc_in = 0, fc_alt = 0;
            {
                /* Inline tiny tree walk -- avoid threading a counter into
                 * the contains_factorial signature. */
                CandSet stack;
                cs_init(&stack);
                cs_add_or_free(&stack, expr_copy((Expr*)input));
                while (stack.count) {
                    Expr* top = stack.items[stack.count - 1];
                    stack.count--;
                    if (top && top->type == EXPR_FUNCTION) {
                        if (simp_eq_head_sym(top, "Factorial")) fc_in++;
                        cs_add_or_free(&stack, expr_copy(top->data.function.head));
                        for (size_t i = 0; i < top->data.function.arg_count; i++) {
                            cs_add_or_free(&stack,
                                expr_copy(top->data.function.args[i]));
                        }
                    }
                    expr_free(top);
                }
                cs_free(&stack);
            }
            {
                CandSet stack;
                cs_init(&stack);
                cs_add_or_free(&stack, expr_copy(alt));
                while (stack.count) {
                    Expr* top = stack.items[stack.count - 1];
                    stack.count--;
                    if (top && top->type == EXPR_FUNCTION) {
                        if (simp_eq_head_sym(top, "Factorial")) fc_alt++;
                        cs_add_or_free(&stack, expr_copy(top->data.function.head));
                        for (size_t i = 0; i < top->data.function.arg_count; i++) {
                            cs_add_or_free(&stack,
                                expr_copy(top->data.function.args[i]));
                        }
                    }
                    expr_free(top);
                }
                cs_free(&stack);
            }
            bool force_take = (fc_alt < fc_in) ||
                              (fc_alt == fc_in && s <= best_score);
            if (force_take) {
                expr_free(best);
                best = expr_copy(alt);
                best_score = s;
            } else {
                update_best(&best, &best_score, alt, complexity_func);
            }
            cs_add_or_free(&seeds, alt);
        } else if (alt) {
            expr_free(alt);
        }
    }

    /* Per-variable Collect seed. parent_score = score(input). */
    if (transform_can_fire("CollectPerVariable", input, NULL)) {
        try_collect_per_variable(input, best_score, &seeds, &best, &best_score,
                                 complexity_func);
    }

    /*
     * Round loop. Branch-pruning rule: a candidate produced by a
     * transform on `seed` is propagated to `next` only when its
     * complexity is no greater than `seed`'s. Strictly worse forms
     * cannot lead to a better best through any further unary transform
     * we apply (they'd just feed transforms more work and grow the
     * candidate set), so we drop them. They may still beat the running
     * best on this very step (update_best already handles that), but
     * they won't seed further exploration.
     *
     * Assumption-aware rewrites and the logexp cascade keep their
     * "force-win" behaviour for the best slot (they're correctness-
     * preserving under the assumption set and qualitatively "more
     * simplified"), but the same parent-score gate applies to whether
     * they propagate as a new seed.
     */
    for (int round = 0; round < SIMP_ROUNDS; round++) {
        /* TimeConstraint checkpoint: bail with the best-so-far if EITHER this
         * subexpression's LOCAL budget OR the whole-call deadline has passed
         * (covers a slow seed phase too, since this runs before round 0's
         * work -- but the seed phase also checks between its heavy transforms
         * so a single slow seed can bail before the round loop is reached). */
        if (simp_past_deadline(simp_deadline))
            goto search_done;
        CandSet next;
        cs_init(&next);
        for (size_t i = 0; i < seeds.count; i++) {
            if (simp_past_deadline(simp_deadline)) {
                cs_free(&next);
                goto search_done;
            }
            const Expr* seed = seeds.items[i];
            size_t parent_score = score_with_func(seed, complexity_func);

            for (size_t t = 0; t < SIMP_TRANSFORM_COUNT; t++) {
                if (!transform_can_fire(SIMP_TRANSFORMS[t], seed, ctx)) continue;
                Expr* r = traced_call_unary(SIMP_TRANSFORMS[t], seed);
                if (!r) continue;
                /* Score r ONCE; reused below for update_best, the propagation
                 * gate, and the TrigExpand blow-up bound (r is not mutated by
                 * the const chained passes in between). */
                size_t rs = score_with_func(r, complexity_func);
                update_best_scored(&best, &best_score, r, rs);
                /* Chain a PythagReduce pass on the transform output so a
                 * candidate produced in the final round (e.g. FactorSquareFree
                 * surfacing Cos[x]^2 - 1 inside a product) still gets the
                 * Pythagorean rewrite applied -- otherwise the reduction
                 * would only fire when this candidate became a seed in a
                 * subsequent round, which doesn't happen at SIMP_ROUNDS-1. */
                {
                    Expr* pr = transform_pythag_reduce(r);
                    if (pr) {
                        if (!expr_eq(pr, r)) {
                            update_best(&best, &best_score, pr, complexity_func);
                        }
                        expr_free(pr);
                    }
                }
                /* Chain a simp_radicals pass on the transform output.
                 * Together / Cancel after TrigExpand can surface
                 * intermediate forms with adjacent radical factors
                 * (Sqrt[a] Sqrt[b]) -- e.g.
                 * Together[4/3 Sin/Sqrt[2] - 2/9 Sqrt[3] Sqrt[6] Sin + ...]
                 *   -> (-12 Sqrt[2] Sqrt[3] Sin + 12 Sqrt[6] Sin)/(9 Sqrt[2] Sqrt[6])
                 * whose combination collapses the numerator to 0. Without
                 * this chain, simp_radicals would only fire when r becomes
                 * a seed next round -- which doesn't happen at the final
                 * round. */
                {
                    Expr* rd = simp_radicals(r);
                    if (rd) {
                        if (!expr_eq(rd, r)) {
                            update_best(&best, &best_score, rd, complexity_func);
                        }
                        expr_free(rd);
                    }
                }
                /* Chain a trig-Pi canonicalization pass on the transform
                 * output.  TrigReduce on Cos[Pi/9] Cos[2Pi/9] Cos[3Pi/9]
                 * Cos[4Pi/9] - 1/16 surfaces the intermediate
                 * 1/8 (Cos[4 Pi/9] + Cos[5 Pi/9]); only after canonicalising
                 * Cos[5 Pi/9] -> -Sin[Pi/18] (equivalently -Cos[4 Pi/9])
                 * does the Plus collapse to 0.  Without this chain the
                 * canonicalizer would have to wait for r to become a seed
                 * next round, which does not happen at SIMP_ROUNDS-1. */
                {
                    Expr* tc = simp_trig_pi_canon(r);
                    if (tc) {
                        if (!expr_eq(tc, r)) {
                            update_best(&best, &best_score, tc, complexity_func);
                        }
                        expr_free(tc);
                    }
                }
                if (expr_eq(r, seed)) {
                    expr_free(r);
                } else if (rs > parent_score) {
                    /* TrigExpand expands Sin[a+b]/Cos[a+b] into
                     * Sin[a]Cos[b]+Cos[a]Sin[b] etc., which usually grows
                     * the leaf count but surfaces radical products
                     * (Sqrt[a]Sqrt[b]) and rationalisable coefficients that
                     * subsequent transforms (Together, simp_radicals,
                     * Collect) can collapse -- sometimes all the way to 0.
                     * The default score gate would drop those candidates;
                     * loosen it for TrigExpand using the same bound
                     * TrigRoundtrip uses at the seed phase (2*input + 8) so
                     * pathological blow-ups (Sin[a+b+c+d]) still get
                     * pruned. */
                    if (strcmp(SIMP_TRANSFORMS[t], "TrigExpand") == 0 &&
                        rs <= 2 * parent_score + 8) {
                        cs_add_or_free(&next, r);
                    } else {
                        expr_free(r);
                    }
                } else {
                    cs_add_or_free(&next, r);
                }
            }
            /* Also try the trig roundtrip on each candidate. */
            if (transform_can_fire("TrigRoundtrip", seed, NULL)) {
                consider_candidate(transform_trig_roundtrip(seed), seed,
                                   parent_score, &next, &best, &best_score,
                                   complexity_func);
            }
            /* Pythagorean square completion on each candidate. The Factor
             * transform run earlier may have produced (1 + 2 Sin Cos)^2;
             * this round step lets the rule fire on that intermediate. */
            consider_candidate(transform_pythag_square_complete(seed), seed,
                               parent_score, &next, &best, &best_score,
                               complexity_func);
            /* Pythagorean reduction on each candidate (1 - Cos^2 -> Sin^2,
             * Cosh^2 - 1 -> Sinh^2, etc.). Strict leaf-count win when
             * matched. */
            consider_candidate(transform_pythag_reduce(seed), seed,
                               parent_score, &next, &best, &best_score,
                               complexity_func);
            /* Half-angle tangent / Tanh on each candidate. Lets Together
             * /Cancel intermediates (which can surface (1+Cos[x]) or
             * (1+Cosh[x]) factors after partial cancellation) feed into
             * the rule. */
            consider_candidate(transform_halfangle(seed), seed,
                               parent_score, &next, &best, &best_score,
                               complexity_func);
            /* Radical product combine on each candidate. Together /
             * Cancel can surface fresh Sqrt[a]*Sqrt[b] products in their
             * output; this lets the combine fire on the intermediate. */
            consider_candidate(simp_radicals(seed), seed,
                               parent_score, &next, &best, &best_score,
                               complexity_func);
            /* Common-factor lift not applied per-candidate -- see comment
             * in seed phase above and the final-form polish in
             * builtin_simplify. */
            /* Abs rewrites on each candidate. Same force-take semantics
             * as the seed phase (idempotent rules, structural answer). */
            if (transform_can_fire("AbsRules", seed, ctx)) {
                bool dbg = simp_debug_enabled();
                clock_t t0 = dbg ? clock() : 0;
                Expr* abr = apply_abs_rules(seed, ctx);
                if (dbg) simp_debug_log("AbsRules", seed, abr, simp_debug_elapsed_ms(t0));
                if (abr) {
                    if (!expr_eq(abr, seed)) {
                        size_t s = score_with_func(abr, complexity_func);
                        expr_free(best);
                        best = expr_copy(abr);
                        best_score = s;
                        if (s <= parent_score) {
                            cs_add_or_free(&next, abr);
                        } else {
                            expr_free(abr);
                        }
                    } else {
                        expr_free(abr);
                    }
                }
            }
            /* Sqrt[_^2] rewrites on each candidate. Same force-take. New
             * Sqrt[X^2] subexpressions can surface mid-search via Expand
             * or Together, so re-running per candidate (not just at seed
             * time) catches the late-arriving ones. */
            if (transform_can_fire("SqrtSquareRules", seed, ctx)) {
                bool dbg = simp_debug_enabled();
                clock_t t0 = dbg ? clock() : 0;
                Expr* sqr = apply_sqrt_of_square_rules(seed, ctx);
                if (dbg) simp_debug_log("SqrtSquareRules", seed, sqr, simp_debug_elapsed_ms(t0));
                if (sqr) {
                    if (!expr_eq(sqr, seed)) {
                        size_t s = score_with_func(sqr, complexity_func);
                        if (s < best_score) {
                            expr_free(best);
                            best = expr_copy(sqr);
                            best_score = s;
                        }
                        if (s <= parent_score) {
                            cs_add_or_free(&next, sqr);
                        } else {
                            expr_free(sqr);
                        }
                    } else {
                        expr_free(sqr);
                    }
                }
            }
            /* And per-variable Collect on each candidate. */
            if (transform_can_fire("CollectPerVariable", seed, NULL)) {
                try_collect_per_variable(seed, parent_score, &next, &best, &best_score,
                                         complexity_func);
            }
            /* And the assumption rewriter on each candidate. Bias as in
             * the seed phase: prefer assumption-driven forms at equal
             * complexity for `best`; gate seeding on parent_score. */
            if (transform_can_fire("AssumptionRules", seed, ctx)) {
                bool dbg = simp_debug_enabled();
                clock_t t0 = dbg ? clock() : 0;
                Expr* ar = apply_assumption_rules(seed, ctx);
                if (dbg) simp_debug_log("AssumptionRules", seed, ar, simp_debug_elapsed_ms(t0));
                if (ar) {
                    if (!expr_eq(ar, seed)) {
                        size_t s = score_with_func(ar, complexity_func);
                        if (s <= best_score) {
                            expr_free(best);
                            best = expr_copy(ar);
                            best_score = s;
                        }
                        if (s <= parent_score) {
                            cs_add_or_free(&next, ar);
                        } else {
                            expr_free(ar);
                        }
                    } else {
                        expr_free(ar);
                    }
                }
            }
            if (transform_can_fire("LogExpRules", seed, ctx)) {
                bool dbg = simp_debug_enabled();
                clock_t t1 = dbg ? clock() : 0;
                Expr* lr = apply_logexp_rules(seed, ctx);
                if (dbg) simp_debug_log("LogExpRules", seed, lr, simp_debug_elapsed_ms(t1));
                if (lr) {
                    if (!expr_eq(lr, seed)) {
                        /* Force-win for `best` (correctness-preserving
                         * under positivity assumptions). Still gate the
                         * seeding step. */
                        size_t s = score_with_func(lr, complexity_func);
                        expr_free(best);
                        best = expr_copy(lr);
                        best_score = s;
                        if (s <= parent_score) {
                            cs_add_or_free(&next, lr);
                        } else {
                            expr_free(lr);
                        }
                    } else {
                        expr_free(lr);
                    }
                }
            }
        }
        cs_free(&seeds);
        seeds = next;
        if (seeds.count == 0) break;
        if (simp_best_is_zero(best)) break;
    }
search_done:
    cs_free(&seeds);
    if (abs_pre) expr_free(abs_pre);
    if (sqsq_pre) expr_free(sqsq_pre);
    if (rr_pre) expr_free(rr_pre);
    if (qq_pre) expr_free(qq_pre);
    if (invc_pre) expr_free(invc_pre);
    return best;
}

