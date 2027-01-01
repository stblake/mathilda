/* ============================================================================
 * limit.c -- Symbolic limits for Mathilda.
 * ============================================================================
 *
 * Implements the Mathematica-style Limit built-in per the pipeline sketched
 * in docs/notes/plans/limit_candidate_spec.md. The architecture is a layered dispatcher;
 * each layer either resolves the limit and short-circuits or passes the
 * problem down to the next layer:
 *
 *     Layer 0 -- Interface normalization (three calling forms, Direction).
 *     Layer 1 -- Cheap structural fast paths.
 *     Layer 2 -- Series-based evaluation (leverages Series[] natively).
 *     Layer 3 -- Rational-function dispatch (P(x)/Q(x) short-cuts).
 *     Layer 5 -- L'Hospital + logarithmic reduction heuristics.
 *     Layer 6 -- Bound analysis (Interval[] returns).
 *
 * The series layer in Mathilda is powerful enough that it subsumes most
 * classical DELIMITER cases. L'Hospital is reserved for those shapes
 * where Series cannot compute a useful expansion (unknown heads, non-
 * analytic inputs, etc.).
 *
 * Memory conventions follow Mathilda standards: every helper that returns
 * an Expr* returns a freshly-allocated tree owned by the caller. The
 * top-level built-in returns a newly-allocated result on success (the
 * evaluator frees the original `res` for us on a non-NULL return) or
 * NULL to leave `res` unevaluated. In particular we never free `res`
 * ourselves -- that would be a double-free against src/eval.c.
 *
 * The module is intentionally layered with small single-purpose helpers
 * so new test failures can be addressed by extending or swapping a single
 * layer rather than re-plumbing the whole pipeline.
 * ========================================================================= */

#include "linkedlist.h"
#include "limit.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "common.h"
#include "print.h"       /* expr_to_string -- Method::method diagnostic */
#include "rationalize.h"
#include "arithmetic.h"  /* arith_warnings_mute_push/pop -- silences the
                          * Power::infy / Infinity::indet messages that our
                          * internal probes would otherwise emit while poking
                          * at candidate sub-expressions. */
#include "sym_names.h"
#include "limit_expoly.h" /* exponential polynomials with constant bases */
#include "simp.h"         /* AssumeCtx + assume_known_* : assumption-aware
                          * parameter sign/magnitude reasoning (Limit[x^n, ...,
                          * Assumptions -> n > 0], ambient Assuming[]/$Assumptions) */
#include "gruntz.h"       /* Gruntz mrv-algorithm limit engine (layer_gruntz) */
#include "limit_osc.h"    /* oscillatory normal form (layer_oscillatory)     */
#include "limit_leadterm.h" /* leading-term limits (layer_leading_term)       */
#include "limit_mv.h"      /* multivariate certification (run_multivariate)   */
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "numeric.h"   /* expr_is_numeric_quantity: Limit::ivar */
#include "zero_test.h" /* zero_test_decide: closed-form series coefficients */
#include "flint_num_bridge.h" /* flint_cert_real_sign: a cut side proved */
#include "poly/flint_qqbar.h"  /* flint_qqbar_part_sign: an exact zero */
/* Note: Series and D are invoked symbolically (through the evaluator),
 * not via direct C calls, so series.h / deriv.h are intentionally not
 * included here. Adding the Series and Derivative symbols to the symbol
 * table is the responsibility of series_init / deriv_init, which run
 * before limit_init in core_init(). */

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* ---------------------------------------------------------------------- */
/* Configuration                                                           */
/* ---------------------------------------------------------------------- */

/* Orders of the series probe: first the leading term alone (order 0), then
 * LIMIT_SERIES_START_ORDER, doubled up to the cap.  Series returns every term
 * it is asked for, so asking for four orders where the constant term already
 * decides the limit pays for three orders of coefficients -- at a branch point
 * with radical coefficients (the one-sided limits of a Trager ArcTanh term)
 * those are the whole cost: seconds to minutes for what order 0 settles in
 * milliseconds. */
#define LIMIT_SERIES_START_ORDER   4
#define LIMIT_SERIES_MAX_ORDER    32

/* Maximum recursion depth across nested Limit invocations (iterated, log
 * reduction, 1/t substitution, L'Hospital, etc.). Pathological inputs
 * abort into `unevaluated` rather than blowing the C stack. */
#define LIMIT_MAX_DEPTH           24

/* L'Hospital guardrails. */
#define LIMIT_LH_MAX_ITERATIONS   12
#define LIMIT_LH_MAX_GROWTH       3

/* ---------------------------------------------------------------------- */
/* Internal direction encoding                                             */
/*                                                                         */
/* Two-sided = 0; approach from above (x -> x*+) = +1; from below = -1.    */
/* Note: the public `Direction -> ...` option uses Mathematica's sign      */
/* convention (which is opposite of MACSYMA's); the flip is applied at     */
/* parse time, so the rest of the pipeline only ever sees these values.    */
/* A distinct tag is used for Complexes, where one-sided splitting is      */
/* meaningless.                                                            */
/* ---------------------------------------------------------------------- */
#define LIMIT_DIR_TWOSIDED   0
#define LIMIT_DIR_FROMABOVE  1
#define LIMIT_DIR_FROMBELOW (-1)
#define LIMIT_DIR_COMPLEX    2
/* LIMIT_DIR_REALS is the *explicit* real-line two-sided mode. It differs
 * from the implicit TWOSIDED default at sign-disagreement poles: where
 * TWOSIDED returns ComplexInfinity (matching the complex-plane fall-back
 * Mathematica used for unflagged two-sided limits on rational functions),
 * Direction -> Reals asks for the on-reals answer, which is Indeterminate
 * because the one-sided limits disagree in sign. */
#define LIMIT_DIR_REALS      3
/* Approach along +I direction (upper-half-plane): Direction -> I tells
 * us to pick the "other" branch at a branch cut on the negative real
 * axis. For Sqrt and Log the sign of the imaginary part flips relative
 * to the principal branch. */
#define LIMIT_DIR_IMAGINARY  4

/* ---------------------------------------------------------------------- */
/* Method selection (the Method -> m option)                               */
/* ---------------------------------------------------------------------- */
/* The compute_limit cascade is a sequence of strategy layers. By default  */
/* (Automatic) all of them run in order. A named Method restricts the      */
/* *outermost* compute_limit call to a single strategy group; if that      */
/* group produces no answer the whole Limit is left unevaluated. The       */
/* restriction is deliberately confined to the top-level call (see the     */
/* depth==1 gate in compute_limit) so recursive sub-limits -- one-sided    */
/* probes, L'Hospital, Abs splitting -- keep the full cascade.             */
#define LIMIT_M_AUTOMATIC     0
#define LIMIT_M_SUBSTITUTION  1
#define LIMIT_M_RATIONAL      2
#define LIMIT_M_ASYMPTOTIC    3
#define LIMIT_M_BOUNDED       4
#define LIMIT_M_SERIES        5
#define LIMIT_M_LHOSPITAL     6
#define LIMIT_M_GRUNTZ        7
#define LIMIT_M_OSCILLATORY   8

/* ---------------------------------------------------------------------- */
/* LimitCtx -- threaded through the pipeline                               */
/* ---------------------------------------------------------------------- */
typedef struct {
    Expr* x;       /* limit variable, borrowed */
    Expr* point;   /* limit point, borrowed */
    int   dir;     /* one of LIMIT_DIR_* */
    int   depth;   /* recursion depth guard */
    int   method;  /* one of LIMIT_M_*; enforced only at depth==1 */
    const AssumeCtx* assume;  /* borrowed; NULL when no informative
                              * assumption. Propagates for free through the
                              * `LimitCtx sub = *ctx` copies every layer makes. */
} LimitCtx;

/* ---------------------------------------------------------------------- */
/* Tiny Expr builders                                                      */
/* ---------------------------------------------------------------------- */

static Expr* mk_int(int64_t v)           { return expr_new_integer(v); }
static Expr* mk_sym(const char* s)       { return expr_new_symbol(s); }

static Expr* mk_fn1(const char* n, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(mk_sym(n), args, 1);
}

static Expr* mk_fn2(const char* n, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(mk_sym(n), args, 2);
}

static Expr* mk_fn3(const char* n, Expr* a, Expr* b, Expr* c) {
    Expr* args[3] = { a, b, c };
    return expr_new_function(mk_sym(n), args, 3);
}
static Expr* mk_times(Expr* a, Expr* b)  { return mk_fn2("Times", a, b); }
static Expr* mk_neg(Expr* a)             { return mk_times(mk_int(-1), a); }

/* Evaluate + free the source. We rely on the fact that evaluate() copies
 * its input internally. */
static Expr* simp(Expr* e) {
    if (!e) return NULL;
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

/* ---------------------------------------------------------------------- */
/* Predicates                                                              */
/* ---------------------------------------------------------------------- */

static bool is_sym(Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}

static int literal_sign(Expr* e);  /* forward */

static bool is_lit_zero(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_REAL)    return e->data.real == 0.0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) == 0;
    return false;
}

/* is_infinity_sym is shared via arithmetic.h (identical semantics). */

static bool is_neg_infinity(Expr* e) {
    /* Canonical form of -Infinity is Times[-1, Infinity]. */
    if (!head_is(e, SYM_Times) || e->data.function.arg_count != 2) return false;
    Expr* a = e->data.function.args[0];
    Expr* b = e->data.function.args[1];
    bool has_inf = is_infinity_sym(a) || is_infinity_sym(b);
    Expr* other = is_infinity_sym(a) ? b : a;
    if (!has_inf) return false;
    if (other->type == EXPR_INTEGER && other->data.integer < 0) return true;
    if (other->type == EXPR_REAL && other->data.real < 0.0)     return true;
    return false;
}

static bool is_complex_infinity(Expr* e) {
    return is_sym(e, "ComplexInfinity");
}

static bool is_indeterminate(Expr* e) {
    return is_sym(e, "Indeterminate");
}

/* c Infinity with c a numeric factor: the evaluated form of an infinity in
 * direction c.  DirectedInfinity[d] evaluates to it for every d off the
 * positive reals (DirectedInfinity[2 I] is Times[I, Infinity]), so a limit
 * built by simp(c * Infinity) arrives in this form, not as DirectedInfinity.
 * -Infinity (Times[-1, Infinity]) is the real signed infinity is_neg_infinity
 * reads, and is not counted here. */
static bool is_scaled_infinity(Expr* e) {
    if (!head_is(e, SYM_Times) || is_neg_infinity(e)) return false;
    size_t n = e->data.function.arg_count, ninf = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* a = e->data.function.args[i];
        if (is_infinity_sym(a)) { ninf++; continue; }
        if (!expr_is_numeric_quantity(a)) return false;
    }
    return ninf == 1 && n >= 2;
}

/* An infinity with a direction other than +-1 (or the same one, spelled as
 * DirectedInfinity): DirectedInfinity[d], or its evaluated form c Infinity. */
static bool is_directed_infinity(Expr* e) {
    return head_is(e, SYM_DirectedInfinity) || is_scaled_infinity(e);
}

/* The direction of an infinity, owned: 1 for Infinity, d for
 * DirectedInfinity[d], the product of the numeric factors for c Infinity;
 * NULL for anything else (ComplexInfinity has no direction). */
static Expr* infinity_direction(Expr* e) {
    if (is_infinity_sym(e)) return expr_new_integer(1);
    if (is_neg_infinity(e)) return expr_new_integer(-1);
    if (head_is(e, SYM_DirectedInfinity))
        return e->data.function.arg_count == 1 ? expr_copy(e->data.function.args[0]) : NULL;
    if (!is_scaled_infinity(e)) return NULL;
    size_t n = e->data.function.arg_count, k = 0;
    Expr** a = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        if (!is_infinity_sym(e->data.function.args[i]))
            a[k++] = expr_copy(e->data.function.args[i]);
    Expr* d = (k == 1) ? a[0]
                       : simp(expr_new_function(expr_new_symbol(SYM_Times), a, k));
    free(a);
    return d;
}

/* Returns true for any flavour of infinity or undefined value anywhere
 * inside `e`. The fast paths use this to refuse an answer that "looks"
 * finite but still has an un-simplified Infinity / Indeterminate buried
 * in a sub-expression (e.g. 3 + 6/(Infinity^2 - 2), which Mathilda does
 * not fold). */
static bool is_divergent(Expr* e) {
    if (!e) return true;
    if (is_infinity_sym(e) || is_complex_infinity(e) ||
        is_indeterminate(e) || is_neg_infinity(e) ||
        is_directed_infinity(e)) return true;
    if (e->type == EXPR_FUNCTION) {
        if (is_divergent(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (is_divergent(e->data.function.args[i])) return true;
        }
    }
    return false;
}

/* Structural "does the expression contain the target subtree anywhere?". */
static bool expr_contains(Expr* e, Expr* target) {
    if (!e) return false;
    if (expr_eq(e, target)) return true;
    if (e->type == EXPR_FUNCTION) {
        if (expr_contains(e->data.function.head, target)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (expr_contains(e->data.function.args[i], target)) return true;
        }
    }
    return false;
}

static bool free_of(Expr* e, Expr* target) { return !expr_contains(e, target); }

/* A function head is "known" if it has a C builtin, OwnValues, or DownValues
 * in the symbol table. Anything else (e.g. FractionalPart when that module
 * is not implemented; user symbol `f` with no definition) is treated as
 * opaque: we cannot assume continuity, so Limit refuses to substitute a
 * limit point into it. We additionally treat a curated list of
 * discontinuous heads (Floor, Ceiling, Sign, ...) as opaque even when a
 * builtin exists, because plain substitution would silently pick one
 * side's value at a jump and produce a wrong-looking "clean" answer. */
static bool is_discontinuous_head(const char* name) {
    return name == SYM_Floor
        || name == SYM_Ceiling
        || name == SYM_Round
        || name == SYM_FractionalPart
        || name == SYM_IntegerPart
        || name == SYM_Sign
        || name == SYM_UnitStep
        || name == SYM_HeavisideTheta
        || name == SYM_KroneckerDelta
        || name == SYM_DiscreteDelta
        || name == SYM_Piecewise
        || name == SYM_Boole
        || name == SYM_Mod
        || name == SYM_Quotient;
}

static bool is_known_head_symbol(const char* name) {
    if (is_discontinuous_head(name)) return false;
    /* A List is a container, continuous elementwise; it carries no builtin
     * (it is inert), and the parameter lists of HypergeometricPFQ[{a}, {b}, z]
     * made every pFq in the variable opaque. */
    if (name == SYM_List) return true;
    SymbolDef* def = symtab_get_def(name);
    return def->builtin_func || def->down_values || def->own_values;
}

/* True iff `e` applies an opaque head to any sub-expression containing `x`.
 * Used by the top-level dispatcher to bail out for shapes like f[x] or
 * FractionalPart[x^2] Sin[x] where no layer has a hope of making progress
 * and returning a symbolic value would be unsafe. */
static bool contains_opaque_head_over(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* name = e->data.function.head->data.symbol.name;
        /* A partial sum / product is not continuous in its bounds: one the
         * partial-sum rule (try_partial_sum_limit) did not resolve must not
         * have the point substituted into its iterator. */
        if (!is_known_head_symbol(name) || name == SYM_Sum || name == SYM_Product) {
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                if (expr_contains(e->data.function.args[i], x)) return true;
            }
        }
    }
    if (contains_opaque_head_over(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (contains_opaque_head_over(e->data.function.args[i], x)) return true;
    }
    return false;
}

/* Leaf count (used for L'Hospital complexity-growth guardrail). */
static int64_t leaf_count(Expr* e) {
    if (!e) return 0;
    if (e->type != EXPR_FUNCTION) return 1;
    int64_t c = leaf_count(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        c += leaf_count(e->data.function.args[i]);
    }
    return c;
}

/* ---------------------------------------------------------------------- */
/* Substitution                                                            */
/* ---------------------------------------------------------------------- */

/* ---- hidden zeros at a symbolic point (issue #312) ------------------------
 *
 * Substituting a symbolic point can leave a radicand or a denominator that is
 * identically zero but not visibly so: Sqrt[225 - 25 x^2 - 9 y^2] at
 * y = (5/3) Sqrt[9 - x^2] is Sqrt[225 - 25 x^2 - 25 (9 - x^2)], because Plus
 * does not distribute.  Every layer then reads a finite value where f is
 * singular or not analytic (ArcTan[3 y/Sqrt[...]] substituted to a "closed
 * form" whose later Expand met 1/0).  So a substituted value has the base of
 * each radical or reciprocal power that is such a sum replaced by a literal
 * 0, and the guards that look for a zero base or a divergence see it.
 * Together decides the zero exactly for a rational function of the
 * parameters and of their radicals (atoms to it).  Only a non-numeric Plus is
 * asked; a numeric point substitutes to numbers the evaluator folds itself. */
static bool lim_is_radical_or_reciprocal_exp(const Expr* p) {
    if (p->type == EXPR_INTEGER) return p->data.integer < 0;
    if (p->type == EXPR_BIGINT) return mpz_sgn(p->data.bigint) < 0;
    return head_is((Expr*)p, SYM_Rational);
}

/* Collect (as Rule[b, 0], deduplicated) every radical or reciprocal base b
 * of e that is a hidden zero.  Read-only: the tree may be shared. */
static void lim_collect_hidden_zero_bases(const Expr* e, Expr*** rules, size_t* n,
                                          size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        lim_collect_hidden_zero_bases(e->data.function.args[i], rules, n, cap);
    if (!(head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
          lim_is_radical_or_reciprocal_exp(e->data.function.args[1])))
        return;
    Expr* b = e->data.function.args[0];
    if (!head_is(b, SYM_Plus) || expr_is_numeric_quantity(b) || arg_is_inexact(b)) return;
    for (size_t k = 0; k < *n; k++)
        if (expr_eq((*rules)[k]->data.function.args[0], b)) return;
    Expr* t = simp(mk_fn1("Together", expr_copy(b)));
    bool z = t && is_lit_zero(t);
    if (t) expr_free(t);
    if (!z) return;
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 4;
        *rules = realloc(*rules, *cap * sizeof(Expr*));
    }
    (*rules)[(*n)++] = mk_fn2("Rule", expr_copy(b), mk_int(0));
}

static bool lim_point_is_symbolic(const Expr* to) {
    if (!to || (to->type != EXPR_FUNCTION && to->type != EXPR_SYMBOL)) return false;
    return !expr_is_numeric_quantity(to) && !is_divergent((Expr*)to);
}

/* ReplaceAll helper: returns evaluated expr with `from` -> `to` everywhere.
 * Caller owns the returned Expr*; inputs are untouched.
 * At a symbolic point, hidden-zero radical / reciprocal bases are zeroed
 * (see above). */
static Expr* subst_eval(Expr* e, Expr* from, Expr* to) {
    Expr* rule = mk_fn2("Rule", expr_copy(from), expr_copy(to));
    Expr* ra   = mk_fn2("ReplaceAll", expr_copy(e), rule);
    Expr* r = simp(ra);
    if (r && lim_point_is_symbolic(to)) {
        Expr** rules = NULL;
        size_t n = 0, cap = 0;
        lim_collect_hidden_zero_bases(r, &rules, &n, &cap);
        if (n > 0) {
            Expr* rl = expr_new_function(mk_sym("List"), rules, n);
            r = simp(mk_fn1("Quiet", mk_fn2("ReplaceAll", r, rl)));
        }
        free(rules);
    }
    return r;
}

/* subst_eval that consumes `e` and `to` (both may be fresh temporaries). */
static Expr* subst_eval_own(Expr* e, Expr* from, Expr* to) {
    Expr* r = subst_eval(e, from, to);
    expr_free(e); expr_free(to);
    return r;
}

/* ---------------------------------------------------------------------- */
/* Forward declarations                                                    */
/* ---------------------------------------------------------------------- */
static Expr* compute_limit(Expr* f, LimitCtx* ctx);
static Expr* layer1_fast_paths(Expr* f, LimitCtx* ctx);
static Expr* layer2_series(Expr* f, LimitCtx* ctx);
static Expr* layer3_rational(Expr* f, LimitCtx* ctx);
static Expr* layer5_lhospital(Expr* f, LimitCtx* ctx);
static Expr* layer5_log_reduction(Expr* f, LimitCtx* ctx);
static Expr* layer6_bounded(Expr* f, LimitCtx* ctx);
static Expr* layer_compose_at_infinity(Expr* f, LimitCtx* ctx);
static Expr* layer_bounded_envelope(Expr* f, LimitCtx* ctx);
static Expr* layer_log_merge(Expr* f, LimitCtx* ctx);
static Expr* layer_log_of_finite(Expr* f, LimitCtx* ctx);
static Expr* layer_plus_termwise(Expr* f, LimitCtx* ctx);
static Expr* layer_plus_split_convergent(Expr* f, LimitCtx* ctx);
static Expr* layer_abs_rewrite(Expr* f, LimitCtx* ctx);
static Expr* layer_gruntz(Expr* f, LimitCtx* ctx);
static Expr* layer_oscillatory(Expr* f, LimitCtx* ctx);
static Expr* rewrite_reciprocal_trig(Expr* e);
static Expr* magnitude_upper_bound(Expr* e, Expr* x, bool var_abs);
static bool  contains_bounded_head(Expr* e);
static bool  contains_head_symbol(Expr* e, const char* head_sym);
static Expr* layer_maxmin_bounded(Expr* f, LimitCtx* ctx);
static Expr* layer_param_power(Expr* f, LimitCtx* ctx);
static bool  dp_has_param(const Expr* e, const Expr* x);
static bool  dp_has_complex(const Expr* e);
static Expr* layer_branch_cut_side(Expr* f, LimitCtx* ctx);
static Expr* layer_logsingular_special(Expr* f, LimitCtx* ctx);
#define LIMIT_UNKNOWN_GROWTH INT64_MAX
static int64_t growth_exponent_upper(Expr* e, Expr* x);
static int64_t growth_exponent_exact(Expr* e, Expr* x);
static int dominant_summand_index(Expr* e, Expr* x);

/* ---------------------------------------------------------------------- */
/* Reciprocal trig normalization                                           */
/*                                                                         */
/* Rewrite Csc/Sec/Cot (and hyperbolic twins) in terms of Sin/Cos/Sinh/    */
/* Cosh. This must run before any layer that substitutes the limit point  */
/* into f, because Mathilda's evaluator aggressively folds                  */
/*     0 * Csc[0] = 0 * ComplexInfinity -> 0                               */
/* whereas the equivalent `0 / Sin[0] = 0/0` survives as an indeterminate */
/* 0/0 form that Series / L'Hospital can actually handle.                  */
/* ---------------------------------------------------------------------- */
/* ---------------------------------------------------------------------- */
/* Hyperbolic -> exponential rewrite for limits at Infinity                */
/*                                                                         */
/* Sinh[z]   = (E^z - E^-z) / 2                                            */
/* Cosh[z]   = (E^z + E^-z) / 2                                            */
/* Tanh[z]   = (E^z - E^-z) / (E^z + E^-z)                                 */
/*                                                                         */
/* Rewriting these before the Series layer matters at Infinity, where the */
/* Exp form exposes the dominant E^z factor while the Sinh/Cosh form is   */
/* asymptotically opaque. Concretely it resolves (1 + Sinh[x])/Exp[x] at  */
/* Infinity to 1/2: after the rewrite the numerator becomes               */
/* 1 + E^x/2 - E^-x/2 and division by E^x cancels to E^-x + 1/2 - ...,    */
/* which the termwise-Plus layer then folds to 1/2.                       */
/* ---------------------------------------------------------------------- */
/* True iff e is a single-argument application of a hyperbolic head that has a
 * well-defined value at Infinity (so the compose-at-infinity layer can fold it
 * directly instead of going through the exp rewrite). */
static bool is_bare_hyperbolic_call(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1)
        return false;
    return head_is(e, SYM_Sinh) || head_is(e, SYM_Cosh) || head_is(e, SYM_Tanh) ||
           head_is(e, SYM_Coth) || head_is(e, SYM_Sech) || head_is(e, SYM_Csch);
}

/* Fibonacci[a] -> (GoldenRatio^a - Cos[Pi a] GoldenRatio^-a)/Sqrt[5] and
 * LucasL[a] -> GoldenRatio^a + Cos[Pi a] GoldenRatio^-a, for every one-argument
 * call whose argument mentions x (the functions' definitions for real a).
 * Returns an owned rewrite, or NULL when there is no such call. */
static bool limit_mentions(const Expr* e, const Expr* x) {
    if (expr_eq((Expr*)e, (Expr*)x)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (limit_mentions(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (limit_mentions(e->data.function.args[i], x)) return true;
    return false;
}

static Expr* rewrite_fibonacci_binet(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    size_t n = e->data.function.arg_count;
    bool fib = head_is(e, SYM_Fibonacci), luc = head_is(e, SYM_LucasL);
    if ((fib || luc) && n == 1 && limit_mentions(e->data.function.args[0], x)) {
        Expr* a = e->data.function.args[0];
        Expr* up = mk_fn2("Power", mk_sym("GoldenRatio"), expr_copy(a));
        Expr* dn = mk_fn2("Times", mk_fn1("Cos", mk_fn2("Times", mk_sym("Pi"), expr_copy(a))),
                          mk_fn2("Power", mk_sym("GoldenRatio"),
                                 mk_fn2("Times", mk_int(-1), expr_copy(a))));
        if (luc) return mk_fn2("Plus", up, dn);
        return mk_fn2("Times",
                      mk_fn2("Plus", up, mk_fn2("Times", mk_int(-1), dn)),
                      mk_fn2("Power", mk_int(5), mk_fn2("Rational", mk_int(-1), mk_int(2))));
    }
    bool any = false;
    Expr** args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* r = rewrite_fibonacci_binet(e->data.function.args[i], x);
        if (r) any = true;
        args[i] = r ? r : expr_copy(e->data.function.args[i]);
    }
    if (!any) {
        for (size_t i = 0; i < n; i++) expr_free(args[i]);
        free(args);
        return NULL;
    }
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return out;
}

/* Expand stays small: no power of a sum would expand into more than a few
 * thousand terms (C(n + k - 1, k - 1) for a k-term sum to the n). */
static bool lim_expand_is_cheap(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[0], SYM_Plus)) {
        const Expr* p = e->data.function.args[1];
        if (p->type == EXPR_BIGINT) return false;
        if (p->type == EXPR_INTEGER) {
            int64_t n = p->data.integer < 0 ? -p->data.integer : p->data.integer;
            size_t k = e->data.function.args[0]->data.function.arg_count;
            double terms = 1.0;                 /* C(n + k - 1, k - 1) */
            for (size_t j = 1; j < k && terms < 1e9; j++)
                terms = terms * (double)(n + (int64_t)j) / (double)j;
            if (terms > 4096.0) return false;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!lim_expand_is_cheap(e->data.function.args[i])) return false;
    return true;
}

static Expr* rewrite_hyperbolic_to_exp(Expr* e) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    size_t n = e->data.function.arg_count;
    if (e->data.function.head->type == EXPR_SYMBOL && n == 1) {
        const char* hn = e->data.function.head->data.symbol.name;
        Expr* z = rewrite_hyperbolic_to_exp(e->data.function.args[0]);
        if (hn == SYM_Sinh) {
            /* (E^z - E^-z)/2 */
            Expr* ez  = mk_fn1("Exp", expr_copy(z));
            Expr* enz = mk_fn1("Exp", mk_neg(expr_copy(z)));
            expr_free(z);
            Expr* diff = mk_fn2("Plus", ez, mk_neg(enz));
            return mk_fn2("Times", mk_fn2("Power", mk_int(2), mk_int(-1)), diff);
        }
        if (hn == SYM_Cosh) {
            Expr* ez  = mk_fn1("Exp", expr_copy(z));
            Expr* enz = mk_fn1("Exp", mk_neg(expr_copy(z)));
            expr_free(z);
            Expr* sum = mk_fn2("Plus", ez, enz);
            return mk_fn2("Times", mk_fn2("Power", mk_int(2), mk_int(-1)), sum);
        }
        if (hn == SYM_Tanh) {
            Expr* ez1 = mk_fn1("Exp", expr_copy(z));
            Expr* enz1 = mk_fn1("Exp", mk_neg(expr_copy(z)));
            Expr* num = mk_fn2("Plus", ez1, mk_neg(enz1));
            Expr* ez2 = mk_fn1("Exp", expr_copy(z));
            Expr* enz2 = mk_fn1("Exp", mk_neg(expr_copy(z)));
            expr_free(z);
            Expr* den = mk_fn2("Plus", ez2, enz2);
            return mk_fn2("Times", num, mk_fn2("Power", den, mk_int(-1)));
        }
        /* other unary heads keep the rewritten argument (no 2^depth rework) */
        return expr_new_function(expr_copy(e->data.function.head), (Expr*[]){ z }, 1);
    }

    Expr* head = rewrite_hyperbolic_to_exp(e->data.function.head);
    Expr** args = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        args[i] = rewrite_hyperbolic_to_exp(e->data.function.args[i]);
    }
    Expr* out = expr_new_function(head, args, n);
    free(args);
    return out;
}

static Expr* rewrite_reciprocal_trig(Expr* e) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    size_t n = e->data.function.arg_count;

    if (e->data.function.head->type == EXPR_SYMBOL && n == 1) {
        const char* hn = e->data.function.head->data.symbol.name;
        /* Recurse into the argument first so nested reciprocal-trig
         * expressions are all rewritten. */
        Expr* z = rewrite_reciprocal_trig(e->data.function.args[0]);
        if      (hn == SYM_Csc) {
            Expr* r = mk_fn2("Power", mk_fn1("Sin", z), mk_int(-1));
            return r;
        }
        else if (hn == SYM_Sec) {
            Expr* r = mk_fn2("Power", mk_fn1("Cos", z), mk_int(-1));
            return r;
        }
        else if (hn == SYM_Cot) {
            Expr* r = mk_times(mk_fn1("Cos", expr_copy(z)),
                               mk_fn2("Power", mk_fn1("Sin", z), mk_int(-1)));
            return r;
        }
        else if (hn == SYM_Csch) {
            Expr* r = mk_fn2("Power", mk_fn1("Sinh", z), mk_int(-1));
            return r;
        }
        else if (hn == SYM_Sech) {
            Expr* r = mk_fn2("Power", mk_fn1("Cosh", z), mk_int(-1));
            return r;
        }
        else if (hn == SYM_Coth) {
            Expr* r = mk_times(mk_fn1("Cosh", expr_copy(z)),
                               mk_fn2("Power", mk_fn1("Sinh", z), mk_int(-1)));
            return r;
        }
        else if (hn == SYM_Tan) {
            /* Rewriting Tan -> Sin/Cos lets the Series layer expand
             * around Cos-zeros (e.g. Tan[3x] at x = Pi/2) where a direct
             * Series on Tan would hit the Tan[Pi/2] = ComplexInfinity
             * pole and fold the product to 0 via 0 * ComplexInfinity. */
            Expr* r = mk_times(mk_fn1("Sin", expr_copy(z)),
                               mk_fn2("Power", mk_fn1("Cos", z), mk_int(-1)));
            return r;
        }
        else if (hn == SYM_Tanh) {
            Expr* r = mk_times(mk_fn1("Sinh", expr_copy(z)),
                               mk_fn2("Power", mk_fn1("Cosh", z), mk_int(-1)));
            return r;
        }
        /* Any other unary head: keep the rewritten argument.  Freeing it and
         * falling through to the generic recursion rewrote the argument a
         * second time at every level -- 2^depth work, so Limit[Nest[Sin, x,
         * 50], x -> 0] never finished. */
        return expr_new_function(expr_copy(e->data.function.head), (Expr*[]){ z }, 1);
    }

    /* Generic recursion: rebuild the function node with rewritten children. */
    Expr* head = rewrite_reciprocal_trig(e->data.function.head);
    Expr** args = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        args[i] = rewrite_reciprocal_trig(e->data.function.args[i]);
    }
    Expr* out = expr_new_function(head, args, n);
    free(args);
    return out;
}

/* ---------------------------------------------------------------------- */
/* Bounded envelope                                                        */
/*                                                                         */
/* `magnitude_upper_bound(e, x)` returns an expression that dominates      */
/* |e(x)| pointwise for every real x. The bound uses:                     */
/*     |Sin[g]|, |Cos[g]|, |Tanh[g]|   <= 1                                */
/*     |ArcTan[g]|, |ArcCot[g]|        <= Pi/2                             */
/*     |a + b + ...|                   <= |a| + |b| + ...                  */
/*     |a b ...|                       =  |a| |b| ...                      */
/*     |a^n| for integer n >= 0        =  |a|^n                            */
/* Anything else is wrapped in Abs[...]. The bound is useful only when    */
/* the caller can show that its limit is zero: then by squeeze f -> 0.    */
/* ---------------------------------------------------------------------- */
static bool contains_bounded_head(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Sin) || head_is(e, SYM_Cos) ||
        head_is(e, SYM_Tanh) || head_is(e, SYM_ArcTan) ||
        head_is(e, SYM_ArcCot) ||
        head_is(e, SYM_BesselJ) || head_is(e, SYM_BesselY)) return true;
    if (contains_bounded_head(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (contains_bounded_head(e->data.function.args[i])) return true;
    }
    return false;
}

/* A positive numeric constant L with |e| >= L wherever e is real (Sin and
 * Cos of a real argument), or NULL: a sum c + r with |c| greater than the
 * numeric bound of r, and products / positive powers of such. */
static int lim_numeric_sign(Expr* v);
static Expr* magnitude_const_lower_bound(Expr* e, Expr* x) {
    if (!e) return NULL;
    if (free_of(e, x)) {
        if (!expr_is_numeric_quantity(e)) return NULL;
        Expr* a = simp(mk_fn1("Abs", expr_copy(e)));
        if (lim_numeric_sign(expr_copy(a)) == 1) return a;
        expr_free(a);
        return NULL;
    }
    if (head_is(e, SYM_Plus)) {
        Expr* c = mk_int(0); Expr* rest = mk_int(0);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            Expr* t = e->data.function.args[i];
            if (free_of(t, x)) c = mk_fn2("Plus", c, expr_copy(t));
            else rest = mk_fn2("Plus", rest, expr_copy(t));
        }
        c = simp(c); rest = simp(rest);
        Expr* br = magnitude_upper_bound(rest, x, true);
        expr_free(rest);
        Expr* out = NULL;
        if (br && free_of(br, x) && expr_is_numeric_quantity(br) && expr_is_numeric_quantity(c)) {
            Expr* d = simp(mk_fn2("Plus", mk_fn1("Abs", expr_copy(c)), mk_neg(expr_copy(br))));
            if (lim_numeric_sign(expr_copy(d)) == 1) out = d; else expr_free(d);
        }
        if (br) expr_free(br);
        expr_free(c);
        return out;
    }
    if (head_is(e, SYM_Times)) {
        Expr* p = mk_int(1);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            Expr* l = magnitude_const_lower_bound(e->data.function.args[i], x);
            if (!l) { expr_free(p); return NULL; }
            p = simp(mk_times(p, l));
        }
        return p;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER && e->data.function.args[1]->data.integer > 0) {
        Expr* l = magnitude_const_lower_bound(e->data.function.args[0], x);
        return l ? simp(mk_fn2("Power", l, expr_copy(e->data.function.args[1]))) : NULL;
    }
    return NULL;
}

static Expr* magnitude_upper_bound(Expr* e, Expr* x, bool var_abs) {
    if (!e) return mk_int(0);
    if (free_of(e, x)) return mk_fn1("Abs", expr_copy(e));
    if (e->type != EXPR_FUNCTION) {
        /* Bare variable. With var_abs the true magnitude |x| = Abs[x] is
         * returned, so the bound is sound at a finite point too (used by
         * envelope_bounded_power for shapes like x Sin[1/x] at x -> 0).
         * Without it we return `x` (not Abs[x]): the +Infinity-only general
         * squeeze relies on `x` being eventually positive, and keeping Abs
         * around causes Limit[1/Abs[x], x->Infinity] to bottom out through
         * L'Hospital on a non-polynomial denominator with no useful
         * progress. */
        return var_abs ? mk_fn1("Abs", expr_copy(e)) : expr_copy(e);
    }

    if (head_is(e, SYM_Sin) || head_is(e, SYM_Cos) || head_is(e, SYM_Tanh)) {
        return mk_int(1);
    }
    /* |Abs[g]| = |g|. */
    if (head_is(e, SYM_Abs) && e->data.function.arg_count == 1)
        return magnitude_upper_bound(e->data.function.args[0], x, var_abs);
    if (head_is(e, SYM_ArcTan) || head_is(e, SYM_ArcCot)) {
        return mk_fn2("Times", mk_fn2("Power", mk_int(2), mk_int(-1)),
                               mk_sym("Pi"));
    }
    if ((head_is(e, SYM_BesselJ) || head_is(e, SYM_BesselY)) &&
        e->data.function.arg_count == 2) {
        /* |J_nu(z)|, |Y_nu(z)| ~ Sqrt[2/(Pi z)] = O(z^-1/2) -> 0 as z -> +oo.
         * A z^-1/2 envelope is a valid eventual upper bound (leading constant
         * Sqrt[2/Pi] < 1) and drives the general squeeze: bare BesselJ[nu,x] ->
         * 0, BesselJ[nu,x]/x -> 0, while x BesselJ[nu,x] (envelope Sqrt[x] ->
         * oo) and Sqrt[x] BesselJ[nu,x] (envelope const) stay inconclusive and
         * abstain -- exactly right, since those genuinely have no limit. */
        return simp(mk_fn2("Power", expr_copy(e->data.function.args[1]),
                           mk_fn2("Times", mk_int(-1),
                                  mk_fn2("Power", mk_int(2), mk_int(-1)))));
    }

    if (head_is(e, SYM_Plus)) {
        Expr* sum = mk_int(0);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            sum = mk_fn2("Plus", sum, magnitude_upper_bound(
                                            e->data.function.args[i], x, var_abs));
        }
        return simp(sum);
    }

    if (head_is(e, SYM_Times)) {
        Expr* prod = mk_int(1);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            prod = mk_times(prod, magnitude_upper_bound(
                                        e->data.function.args[i], x, var_abs));
        }
        return simp(prod);
    }

    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        if (exp->type == EXPR_INTEGER) {
            int64_t n = exp->data.integer;
            if (n >= 0) {
                Expr* bb = magnitude_upper_bound(base, x, var_abs);
                return simp(mk_fn2("Power", bb, mk_int(n)));
            }
            /* negative integer: an UPPER bound on |base| raised to n < 0 is a
             * LOWER bound on |base^n| (1/(x Sin[x] + 1/x) is x at x = k Pi, so
             * bounding x Sin[x] + 1/x by x + 1/x and reading 0 was wrong).  Use
             * the exact magnitude |base|^n; the bare variable is its own. */
            if (expr_eq(base, x))
                return simp(mk_fn2("Power", var_abs ? mk_fn1("Abs", expr_copy(base))
                                                    : expr_copy(base), mk_int(n)));
            /* A positive constant LOWER bound on |base| does give one:
             * |2 + Sin[x]| >= 1, so |(2 + Sin[x])^-1| <= 1. */
            {
                Expr* lb = magnitude_const_lower_bound(base, x);
                if (lb) return simp(mk_fn2("Power", lb, mk_int(n)));
            }
            return simp(mk_fn2("Power", mk_fn1("Abs", expr_copy(base)), mk_int(n)));
        }
        /* Exp[bounded]: bound by E. */
        if (is_sym(base, "E") && contains_bounded_head(exp) &&
            head_is(exp, SYM_Sin)) {
            return mk_sym("E");
        }
        return mk_fn1("Abs", expr_copy(e));
    }

    /* For Log, Exp, Sqrt etc. when free_of check missed them, default to
     * Abs wrapping (the limit of Abs[Log[...]] etc. is the true
     * magnitude; if it's not zero we fall through anyway). */
    return mk_fn1("Abs", expr_copy(e));
}

/* ---------------------------------------------------------------------- */
/* Layer 0 -- Interface normalization                                      */
/*                                                                         */
/* The calling forms are unpacked in builtin_limit() (below). This section */
/* provides the Direction-option parser.                                   */
/* ---------------------------------------------------------------------- */

/* Translate a user-facing Direction value to the internal direction tag.
 * Returns true on success; false for an unrecognised / symbolic value.    */
static int lim_numeric_sign(Expr* v);   /* forward; consumes v */
static bool parse_direction(Expr* dir, int* out) {
    if (!dir) { *out = LIMIT_DIR_TWOSIDED; return true; }
    /* Direction -> Automatic is the default: the same as no Direction. */
    if (is_sym(dir, "Automatic")) { *out = LIMIT_DIR_TWOSIDED; return true; }
    if (is_sym(dir, "Reals"))     { *out = LIMIT_DIR_REALS;     return true; }
    if (is_sym(dir, "TwoSided"))  { *out = LIMIT_DIR_TWOSIDED;  return true; }
    if (is_sym(dir, "Complexes")) { *out = LIMIT_DIR_COMPLEX;   return true; }
    if (dir->type == EXPR_STRING) {
        if (strcmp(dir->data.string, "TwoSided")   == 0) { *out = LIMIT_DIR_TWOSIDED;  return true; }
        if (strcmp(dir->data.string, "Reals")      == 0) { *out = LIMIT_DIR_REALS;     return true; }
        if (strcmp(dir->data.string, "Complexes")  == 0) { *out = LIMIT_DIR_COMPLEX;   return true; }
        /* Mathematica sign convention: "FromAbove" == Direction -> -1,
         * "FromBelow" == Direction -> +1. Internally +1 = FromAbove,
         * -1 = FromBelow (so the math layer never has to remember the flip). */
        if (strcmp(dir->data.string, "FromAbove")  == 0) { *out = LIMIT_DIR_FROMABOVE; return true; }
        if (strcmp(dir->data.string, "FromBelow")  == 0) { *out = LIMIT_DIR_FROMBELOW; return true; }
    }
    if (dir->type == EXPR_INTEGER) {
        /* Apply the sign flip once and only here. */
        if (dir->data.integer == -1) { *out = LIMIT_DIR_FROMABOVE; return true; }
        if (dir->data.integer == +1) { *out = LIMIT_DIR_FROMBELOW; return true; }
    }
    /* Any other nonzero numeric d: Direction -> d approaches along the ray
     * x = a - d t, t -> 0+ (so -1 is "FromAbove", +1 "FromBelow").  A real d
     * is the one-sided limit of its sign; a non-real d is the ray limit
     * (LIMIT_DIR_IMAGINARY, computed by limit_along_direction). */
    if (expr_is_numeric_quantity(dir)) {
        int im = lim_numeric_sign(mk_fn1("Im", expr_copy(dir)));
        int re = lim_numeric_sign(mk_fn1("Re", expr_copy(dir)));
        if (im == 0) {
            if (re == 1)  { *out = LIMIT_DIR_FROMBELOW; return true; }
            if (re == -1) { *out = LIMIT_DIR_FROMABOVE; return true; }
            return false;                               /* d = 0 */
        }
        if (im == 1 || im == -1) { *out = LIMIT_DIR_IMAGINARY; return true; }
    }
    return false;
}

/* Translate a user-facing Method value to the internal method tag. Accepts
 * the symbol Automatic and the six strategy-group names (as strings).
 * Returns true on success; false for an unrecognised value.               */
static bool parse_method(Expr* m, int* out) {
    if (!m) { *out = LIMIT_M_AUTOMATIC; return true; }
    if (is_sym(m, "Automatic")) { *out = LIMIT_M_AUTOMATIC; return true; }
    if (is_sym(m, "Gruntz"))    { *out = LIMIT_M_GRUNTZ;    return true; }
    if (m->type == EXPR_STRING) {
        const char* s = m->data.string;
        if (strcmp(s, "Automatic")        == 0) { *out = LIMIT_M_AUTOMATIC;    return true; }
        if (strcmp(s, "Substitution")     == 0) { *out = LIMIT_M_SUBSTITUTION; return true; }
        if (strcmp(s, "RationalFunction") == 0) { *out = LIMIT_M_RATIONAL;     return true; }
        if (strcmp(s, "Asymptotic")       == 0) { *out = LIMIT_M_ASYMPTOTIC;   return true; }
        if (strcmp(s, "Bounded")          == 0) { *out = LIMIT_M_BOUNDED;      return true; }
        if (strcmp(s, "Series")           == 0) { *out = LIMIT_M_SERIES;       return true; }
        if (strcmp(s, "LHospital")        == 0) { *out = LIMIT_M_LHOSPITAL;    return true; }
        if (strcmp(s, "Gruntz")           == 0) { *out = LIMIT_M_GRUNTZ;       return true; }
        if (strcmp(s, "Oscillatory")      == 0) { *out = LIMIT_M_OSCILLATORY;  return true; }
    }
    return false;
}

/* ---------------------------------------------------------------------- */
/* Direction helpers                                                       */
/* ---------------------------------------------------------------------- */

/* ---------------------------------------------------------------------- */
/* Infinity/sign helpers                                                   */
/* ---------------------------------------------------------------------- */

/* Sign of a numeric literal: +1 / 0 / -1, or 0 if not decidable. */
static int literal_sign(Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer > 0) return +1;
        if (e->data.integer < 0) return -1;
        return 0;
    }
    if (e->type == EXPR_REAL) {
        if (e->data.real > 0.0) return +1;
        if (e->data.real < 0.0) return -1;
        return 0;
    }
    if (e->type == EXPR_BIGINT) {
        int s = mpz_sgn(e->data.bigint);
        if (s > 0) return +1;
        if (s < 0) return -1;
        return 0;
    }
    /* Rational[n, d]: sign follows numerator's. */
    if (head_is(e, SYM_Rational) && e->data.function.arg_count == 2) {
        return literal_sign(e->data.function.args[0]);
    }
    /* Positive real constants. */
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (nm == SYM_Pi || nm == SYM_E || nm == SYM_EulerGamma ||
            nm == SYM_GoldenRatio || nm == SYM_Catalan || nm == SYM_Degree)
            return +1;
        return 0;
    }
    /* Power[b, e]: a positive base raised to a real exponent is positive
     * (Sqrt[2] = 2^(1/2), 1/Sqrt[2] = 2^(-1/2), ...). A negative base with
     * an integer exponent follows the parity of the exponent; any other
     * shape (negative base, fractional exponent -> complex) is undecidable. */
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* b = e->data.function.args[0];
        Expr* ex = e->data.function.args[1];
        int sb = literal_sign(b);
        if (sb > 0) return +1;
        if (sb < 0 && ex->type == EXPR_INTEGER)
            return (ex->data.integer % 2 == 0) ? +1 : -1;
        return 0;
    }
    /* Times[...]: product of the signs of every factor. Undecidable (0) as
     * soon as any factor's sign is unknown -- covers 1/(2 Sqrt[2]) ArcTan...
     * coefficients whose sign the old leading-factor-only test missed. */
    if (head_is(e, SYM_Times) && e->data.function.arg_count > 0) {
        int prod = 1;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            int s = literal_sign(e->data.function.args[i]);
            if (s == 0) return 0;
            prod *= s;
        }
        return prod;
    }
    /* Plus[...]: decidable only when every summand shares one nonzero sign. */
    if (head_is(e, SYM_Plus) && e->data.function.arg_count > 0) {
        int common = 0;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            int s = literal_sign(e->data.function.args[i]);
            if (s == 0) return 0;
            if (common == 0) common = s;
            else if (common != s) return 0;
        }
        return common;
    }
    /* Log[c] for a positive real literal c: sign follows c vs 1.
     * This is the narrow shape the log-reduction layer leaves behind
     * after folding b^(g(x)) = Exp[g(x) Log[b]]: whether the Limit is
     * +Infinity or -Infinity depends on Sign[Log[b]], which the series
     * sign test would otherwise miss (Log[3] is symbolic to literal_sign
     * without this arm). */
    if (head_is(e, SYM_Log) && e->data.function.arg_count == 1) {
        Expr* a = e->data.function.args[0];
        if (a->type == EXPR_INTEGER) {
            if (a->data.integer >  1) return +1;
            if (a->data.integer == 1) return  0;
            if (a->data.integer >  0) return -1;  /* 0 < c < 1: impossible for Integer, no-op */
        } else if (a->type == EXPR_REAL) {
            if (a->data.real > 1.0) return +1;
            if (a->data.real == 1.0) return 0;
            if (a->data.real > 0.0) return -1;
        } else if (a->type == EXPR_BIGINT) {
            if (mpz_cmp_ui(a->data.bigint, 1) > 0) return +1;
            if (mpz_cmp_ui(a->data.bigint, 1) == 0) return 0;
        } else if (head_is(a, SYM_Rational) && a->data.function.arg_count == 2) {
            /* Positive rational: compare numerator and denominator. */
            Expr* rn = a->data.function.args[0];
            Expr* rd = a->data.function.args[1];
            if (rn->type == EXPR_INTEGER && rd->type == EXPR_INTEGER &&
                rd->data.integer > 0 && rn->data.integer > 0) {
                if (rn->data.integer > rd->data.integer) return +1;
                if (rn->data.integer < rd->data.integer) return -1;
                return 0;
            }
        }
    }
    return 0;
}

/* Assumption-aware sign oracle. Falls back to the numeric `literal_sign`
 * first (so a NULL ctx reproduces it byte-for-byte), then consults the
 * assumption fact set for the symbolic cases it leaves at 0:
 *   - a bare symbol or general expression whose sign a fact pins
 *     (Limit[c x, ..., Assumptions -> c > 0]);
 *   - Log[b], whose sign is Sign[b - 1] (Limit[x Log[a], ..., a > 1]) -- this
 *     is exactly the shape layer5_log_reduction leaves behind for a^x;
 *   - Times / Plus, recursively, so a product/sum with one assumption-signed
 *     factor is decided (-c with c>0, c x^2 + x with c<0).
 * Sound: every arm only fires on an entailed fact. */
static int literal_sign_ctx(Expr* e, const AssumeCtx* ctx) {
    int s = literal_sign(e);
    if (s != 0 || !ctx || !e) return s;

    /* Times: product of the ctx-aware signs of every factor. */
    if (head_is(e, SYM_Times) && e->data.function.arg_count > 0) {
        int prod = 1;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            int sf = literal_sign_ctx(e->data.function.args[i], ctx);
            if (sf == 0) { prod = 0; break; }
            prod *= sf;
        }
        if (prod != 0) return prod;
    }
    /* Plus: decidable only when every summand shares one nonzero sign. */
    if (head_is(e, SYM_Plus) && e->data.function.arg_count > 0) {
        int common = 0;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            int sf = literal_sign_ctx(e->data.function.args[i], ctx);
            if (sf == 0) { common = 0; break; }
            if (common == 0) common = sf;
            else if (common != sf) { common = 0; break; }
        }
        if (common != 0) return common;
        /* Affine A + k with k a numeric literal: sign from A vs -k
         * (s - 1 is positive under s > 1, a + 1 positive under a > -1).
         * The assumption oracle cannot prove `s - 1 > 0` from `s > 1` by
         * itself (single-expression facts), so read the threshold off. */
        if (e->data.function.arg_count == 2) {
            Expr* a0 = e->data.function.args[0];
            Expr* a1 = e->data.function.args[1];
            Expr* A = NULL; Expr* kexpr = NULL;
            bool lit0 = a0->type == EXPR_INTEGER || a0->type == EXPR_BIGINT ||
                        a0->type == EXPR_REAL || head_is(a0, SYM_Rational);
            bool lit1 = a1->type == EXPR_INTEGER || a1->type == EXPR_BIGINT ||
                        a1->type == EXPR_REAL || head_is(a1, SYM_Rational);
            if (lit1 && !lit0) { A = a0; kexpr = a1; }
            else if (lit0 && !lit1) { A = a1; kexpr = a0; }
            if (A) {
                Expr* thr = simp(mk_neg(expr_copy(kexpr)));   /* -k */
                int r = 0;
                if (assume_known_gt(ctx, A, thr)) r = +1;
                else if (assume_known_lt(ctx, A, thr)) r = -1;
                expr_free(thr);
                if (r) return r;
            }
        }
    }
    /* Power[b, k] with an integer exponent: an odd power keeps the sign of
     * b, an even power of a nonzero-signed b is positive (1/(s - 1) under
     * s > 1). A positive base to any power is covered by the fact oracle
     * below (prov_pos). */
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER) {
        int sb = literal_sign_ctx(e->data.function.args[0], ctx);
        if (sb != 0) {
            int64_t k = e->data.function.args[1]->data.integer;
            return (k % 2 == 0) ? +1 : sb;
        }
    }
    /* Log[b]: sign follows b vs 1. */
    if (head_is(e, SYM_Log) && e->data.function.arg_count == 1) {
        Expr* b = e->data.function.args[0];
        Expr* one = expr_new_integer(1);
        int r = 0;
        if (assume_known_gt(ctx, b, one)) r = +1;
        else if (assume_known_positive(ctx, b) && assume_known_lt(ctx, b, one)) r = -1;
        expr_free(one);
        if (r != 0) return r;
    }
    /* Bare symbol / general expression: sign pinned directly by a fact. */
    if (assume_known_positive(ctx, e)) return +1;
    if (assume_known_negative(ctx, e)) return -1;
    return 0;
}

/* If `t` is the negation Times[-1, mag] of a single magnitude, return `mag`
 * (borrowed from `t`); otherwise NULL. Used to read an exponent difference
 * A - B written as Plus[A, Times[-1, B]]. */
static Expr* neg_term_magnitude(Expr* t) {
    if (!head_is(t, SYM_Times) || t->data.function.arg_count != 2) return NULL;
    Expr* c0 = t->data.function.args[0];
    if (c0->type == EXPR_INTEGER && c0->data.integer == -1)
        return t->data.function.args[1];
    return NULL;
}

/* Sign of an exponent expression under ctx. Extends literal_sign_ctx with a
 * two-term difference arm A - B (parsed as Plus[A, Times[-1, B]] or the
 * reverse), decided via a direct A > B / B > A ordering fact -- this is what
 * ranks x^n against x^m once n^m simplifies to the single power x^(n-m). */
static int exponent_sign_ctx(Expr* e, const AssumeCtx* ctx) {
    int s = literal_sign_ctx(e, ctx);
    if (s != 0 || !ctx) return s;
    if (head_is(e, SYM_Plus) && e->data.function.arg_count == 2) {
        Expr* a0 = e->data.function.args[0];
        Expr* a1 = e->data.function.args[1];
        Expr* mag0 = neg_term_magnitude(a0);   /* a0 == -mag0 */
        Expr* mag1 = neg_term_magnitude(a1);   /* a1 == -mag1 */
        if (!mag0 && mag1) {                    /* A - B, A=a0, B=mag1 */
            if (assume_known_gt_expr(ctx, a0, mag1)) return +1;
            if (assume_known_gt_expr(ctx, mag1, a0)) return -1;
        } else if (mag0 && !mag1) {             /* -A + B = B - A */
            if (assume_known_gt_expr(ctx, a1, mag0)) return +1;
            if (assume_known_gt_expr(ctx, mag0, a1)) return -1;
        }
    }
    /* Any other real exponent (1 + n under n > -1, 2 a - 1 under a > 1/2):
     * ask Refine with the facts in scope.  The fast checks above only see a
     * bare symbol or a two-term difference. */
    if (ctx->count > 0 && !ctx->inconsistent && e->type == EXPR_FUNCTION) {
        Expr** fa = malloc(sizeof(Expr*) * ctx->count);
        for (size_t i = 0; i < ctx->count; i++) fa[i] = expr_copy(ctx->facts[i]);
        Expr* assum = expr_new_function(mk_sym("And"), fa, ctx->count);
        free(fa);
        /* Quiet: an internal probe.  A complex exponent (the I^a of an
         * incomplete-Gamma asymptotic) makes Greater[e, 0] emit
         * Greater::nord, which reached the user from Integrate. */
        Expr* pos = simp(mk_fn1("Quiet", mk_fn2("Refine", mk_fn2("Greater", expr_copy(e), mk_int(0)),
                                expr_copy(assum))));
        if (pos && is_sym(pos, "True")) s = +1;
        if (pos) expr_free(pos);
        if (s == 0) {
            Expr* neg = simp(mk_fn1("Quiet", mk_fn2("Refine", mk_fn2("Less", expr_copy(e), mk_int(0)),
                                    expr_copy(assum))));
            if (neg && is_sym(neg, "True")) s = -1;
            if (neg) expr_free(neg);
        }
        expr_free(assum);
    }
    return s;
}

/* Produce +Infinity or -Infinity from a sign. */
static Expr* signed_infinity(int sign) {
    if (sign >= 0) return mk_sym("Infinity");
    return mk_neg(mk_sym("Infinity"));
}

/* ---------------------------------------------------------------------- */
/* Continuous substitution (Layer 1c)                                      */
/*                                                                         */
/* Substitute the limit point into f and check whether the result is a     */
/* clean, finite expression free of the limit variable. We accept any      */
/* answer that is not divergent and does not still mention x.              */
/* ---------------------------------------------------------------------- */
/* True iff `e` contains an exponential form Power[base, exp] with the
 * limit variable appearing in `exp`. These shapes (x^x, (1+Ax)^(1/x),
 * etc.) are classic indeterminate 1^inf / 0^0 / inf^0 forms that the
 * continuous-substitution fast path cannot handle correctly because
 * Mathilda's arithmetic happily folds 1^ComplexInfinity to 1. We refuse
 * the fast path and let the log-reduction layer deal with them. */
static bool has_var_in_exponent(Expr* e, Expr* x) {
    if (!e) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* exp = e->data.function.args[1];
        if (expr_contains(exp, x)) return true;
    }
    if (e->type == EXPR_FUNCTION) {
        if (has_var_in_exponent(e->data.function.head, x)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (has_var_in_exponent(e->data.function.args[i], x)) return true;
        }
    }
    return false;
}

/* True iff `e` is a numeric literal (integer, bigint, real, or Rational).
 * Such a limit point is "plain old number": if substituting it produces a
 * finite value with no residual variable, the expression is analytic
 * there and we can return the substituted value directly, skipping the
 * expensive Together / Numerator / Denominator pipeline used by the
 * generic continuous-substitution path. */
static bool is_numeric_literal_point(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL ||
        e->type == EXPR_BIGINT) return true;
    if (head_is(e, SYM_Rational) && e->data.function.arg_count == 2) return true;
    /* A symbolic `Times[-1, <numeric>]` (e.g. user wrote `-5`) is also a
     * numeric literal once evaluated; the caller has already evaluated
     * the point, so we only need to recognise the canonical forms. */
    if (head_is(e, SYM_Times) && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[0]->data.integer == -1) {
        return is_numeric_literal_point(e->data.function.args[1]);
    }
    return false;
}

/* Cheap fast path: if the limit point is a plain numeric literal and a
 * single substitution + evaluate produces a clean result (not divergent,
 * no residual limit variable), return it. This avoids ever running
 * Together on expressions like `Log[1 - (Log[Exp[z]/z - 1] + Log[z])/z]/z`
 * at z = 100, where Together's sub-expression normalisation can spin in
 * the evaluator even though the input is analytic at the point. */
/* True iff `e` contains a `Power[base, exp]` subterm whose exponent
 * diverges when the limit point is substituted. Divergent exponents are
 * the classic 1^inf / 0^0 / inf^0 indeterminate seeds, and Mathilda
 * arithmetic folds them to "clean" (but wrong) values -- we must refuse
 * the direct-substitution fast path in that case. */
static bool has_divergent_exponent_at(Expr* e, Expr* x, Expr* point) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* exp = e->data.function.args[1];
        if (expr_contains(exp, x)) {
            Expr* exp_at = subst_eval(exp, x, point);
            bool bad = is_divergent(exp_at);
            expr_free(exp_at);
            if (bad) return true;
        }
    }
    if (has_divergent_exponent_at(e->data.function.head, x, point)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_divergent_exponent_at(e->data.function.args[i], x, point)) return true;
    }
    return false;
}

/* True iff some *argument* of a function node inside `e` blows up at the
 * point. Plain substitution is only a limit when f is continuous there, and
 * a divergent inner argument is exactly discontinuity — but the evaluator
 * will happily fold the substituted tree anyway and hand back a clean-looking
 * value. The failure that motivates the check:
 *
 *     Limit[Cos[1/x] - Cos[1/x + 1], x -> 0]
 *
 * substitutes to Cos[ComplexInfinity] - Cos[1 + ComplexInfinity], both terms
 * canonicalise to Cos[ComplexInfinity], and the Plus cancels them to a
 * confident 0. The true function oscillates over [-2 Sin[1/2], 2 Sin[1/2]].
 * The top-level is_divergent(sub) guard cannot see this: the divergence has
 * already cancelled by the time it looks. */
static bool has_divergent_inner_arg_at(Expr* e, Expr* x, Expr* point) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* a = e->data.function.args[i];
        if (!expr_contains(a, x)) continue;
        if (has_divergent_inner_arg_at(a, x, point)) return true;
        if (expr_eq(a, x)) continue;          /* the variable itself is fine */
        Expr* v = subst_eval(a, x, point);
        bool bad = is_divergent(v);
        expr_free(v);
        if (bad) return true;
    }
    return false;
}

/* The value of a denominator at the limit point is zero, also when that is
 * only visible under the assumptions: a - (a^4)^(1/4) is 0 for a > 0, but no
 * literal 0.  A parameter radical, Abs or Log is the only way a symbolic
 * value hides a zero from evaluation, so only then is Simplify (which reads
 * the ambient $Assumptions that Limit installs) asked. */
static bool lim_has_branch_atom(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Abs) || head_is((Expr*)e, SYM_Log)) return true;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
        && head_is(e->data.function.args[1], SYM_Rational)
        && e->data.function.args[0]->type != EXPR_INTEGER) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lim_has_branch_atom(e->data.function.args[i])) return true;
    return false;
}
static bool den_vanishes_at(Expr* v) {
    if (is_lit_zero(v)) return true;
    if (!v || v->type != EXPR_FUNCTION || !lim_has_branch_atom(v)) return false;
    Expr* s = simp(mk_fn1("Simplify", expr_copy(v)));
    bool z = is_lit_zero(s);
    expr_free(s);
    return z;
}

/* True when f has a power g^p whose base vanishes at the point and whose
 * exponent p is symbolic with Re p > 0 not proved (under the ambient
 * $Assumptions, which Limit installs).  Substitution then leaves the husk
 * 0^p, which the evaluator does not decide and Together, Times and Plus
 * then treat as an ordinary nonzero (or zero) factor: Limit[x^(1 - a)/(a - 1)
 * + c, x -> 0, Direction -> "FromAbove", Assumptions -> 1 < a < 3] was c, and
 * the Newton-Leibniz value of Integrate[(1 - Sin[x]/x)/x^a, {x, 0,
 * Infinity}] for 1 < a < 3 lost its constant and was 0.  For Re p > 0 the
 * power vanishes and substitution is sound; otherwise it must not run. */
static bool has_undecided_zero_power(Expr* e, LimitCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, ctx->x)) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* p = e->data.function.args[1];
        if (free_of(p, ctx->x) && !expr_is_numeric_quantity(p)) {
            Expr* b0 = subst_eval(e->data.function.args[0], ctx->x, ctx->point);
            bool z = b0 && is_lit_zero(b0);
            if (b0) expr_free(b0);
            if (z) {
                Expr* c = simp(mk_fn1("Quiet", mk_fn2("Refine",
                               mk_fn2("Greater", mk_fn1("Re", expr_copy(p)), mk_int(0)),
                               mk_sym("$Assumptions"))));
                bool pos = c && c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_True;
                if (c) expr_free(c);
                if (!pos) return true;
            }
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_undecided_zero_power(e->data.function.args[i], ctx)) return true;
    return false;
}

/* An exact constant that is zero, proved: a ball evaluation that cannot
 * separate it from 0 at its top precision, then the minimal polynomial of a
 * constant algebraic number (flint_qqbar_part_sign, both parts).  A literal
 * number is read directly; anything undecided is not a zero. */
static bool lim_exact_zero(const Expr* v) {
    if (!v) return false;
    if (is_lit_zero((Expr*)v)) return true;
    if (v->type != EXPR_FUNCTION || !expr_is_numeric_quantity(v) || arg_is_inexact(v)) return false;
    int rs, is;
    if (flint_cert_parts_sign(v, &rs, &is) && ((rs != 2 && rs != 0) || (is != 2 && is != 0)))
        return false;                                /* certified nonzero */
    return flint_qqbar_part_sign(v, 0) == 0 && flint_qqbar_part_sign(v, 1) == 0;
}

/* True when e has a negative power b^p of a base b that vanishes at the point
 * exactly but not visibly: the polynomial D of an ArcTanh argument N/D at its
 * own root Root[D, k] is an unsimplified 0, so substitution read a finite
 * ArcTanh[N(r)/D(r)] where the argument is infinite and the one-sided limits
 * differ by I Pi (the Newton-Leibniz breakpoints of TRAGER_ADVERSARIAL_R3
 * D04).  Only a base whose value is not a plain number is tested: a literal
 * zero is already caught by the checks that follow. */
static bool has_hidden_zero_denominator_at(Expr* e, LimitCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, ctx->x)) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* p = e->data.function.args[1];
        bool neg = (p->type == EXPR_INTEGER && p->data.integer < 0) ||
                   (head_is(p, SYM_Rational) && p->data.function.args[0]->type == EXPR_INTEGER &&
                    p->data.function.args[0]->data.integer < 0);
        if (neg && !free_of(e->data.function.args[0], ctx->x)) {
            Expr* b0 = subst_eval(e->data.function.args[0], ctx->x, ctx->point);
            bool z = b0 && b0->type == EXPR_FUNCTION && lim_exact_zero(b0);
            if (b0) expr_free(b0);
            if (z) return true;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_hidden_zero_denominator_at(e->data.function.args[i], ctx)) return true;
    return false;
}

/* True when f holds a head that jumps at a FINITE argument value on the real
 * line and its argument takes that value at the point: ArcCot[g] and
 * ArcCoth[g] with g -> 0 (ArcCot[0+] = Pi/2, ArcCot[0-] = -Pi/2: the cut
 * [-I, I] crosses the real axis there), ArcTan[a, b] with b -> 0 and a(point)
 * <= 0 (the angle jumps from Pi to -Pi), Arg[g] with g(point) <= 0.  The
 * evaluator folds the substituted node to its one value at the jump
 * (ArcCot[0] = Pi/2), so substitution must not run: Limit[ArcCot[x], x -> 0,
 * Direction -> 1] was Pi/2, its value from above.  Heads whose cut values
 * diverge or whose jump needs a complex approach (Log, Sqrt at a negative
 * real) are left to the divergent-argument and branch-cut-side layers. */
static bool has_real_jump_at(Expr* e, LimitCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, ctx->x)) return false;
    size_t n = e->data.function.arg_count;
    if ((head_is(e, SYM_ArcCot) || head_is(e, SYM_ArcCoth) || head_is(e, SYM_Arg)) &&
        n == 1 && !free_of(e->data.function.args[0], ctx->x)) {
        Expr* g0 = subst_eval(e->data.function.args[0], ctx->x, ctx->point);
        bool jump;
        if (head_is(e, SYM_Arg)) {
            Expr* c = simp(mk_fn1("Quiet", mk_fn2("Refine",
                              mk_fn2("LessEqual", expr_copy(g0), mk_int(0)),
                              mk_sym("$Assumptions"))));
            jump = c && c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_True;
            if (c) expr_free(c);
        } else {
            jump = g0 && is_lit_zero(g0);
        }
        if (g0) expr_free(g0);
        if (jump) return true;
    }
    if (head_is(e, SYM_ArcTan) && n == 2 && !free_of(e, ctx->x)) {
        Expr* b0 = subst_eval(e->data.function.args[1], ctx->x, ctx->point);
        bool bz = b0 && is_lit_zero(b0);
        if (b0) expr_free(b0);
        if (bz) {
            Expr* a0 = subst_eval(e->data.function.args[0], ctx->x, ctx->point);
            Expr* c = simp(mk_fn1("Quiet", mk_fn2("Refine",
                              mk_fn2("Greater", a0, mk_int(0)), mk_sym("$Assumptions"))));
            bool pos = c && c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_True;
            if (c) expr_free(c);
            if (!pos) return true;
        }
    }
    for (size_t i = 0; i < n; i++)
        if (has_real_jump_at(e->data.function.args[i], ctx)) return true;
    return false;
}

/* f has a reciprocal (a power with an exponent not known positive) whose
 * base vanishes or diverges at the point, or cannot be shown not to. */
static bool has_vanishing_reciprocal_at(Expr* e, LimitCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, ctx->x)) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* p = e->data.function.args[1];
        bool pos = (p->type == EXPR_INTEGER && p->data.integer > 0) ||
                   (p->type == EXPR_BIGINT && mpz_sgn(p->data.bigint) > 0);
        if (!pos) {
            Expr* b0 = subst_eval(e->data.function.args[0], ctx->x, ctx->point);
            bool bad = !b0 || is_lit_zero(b0) || is_divergent(b0) || !expr_is_numeric_quantity(b0) ||
                       lim_numeric_sign(simp(mk_fn1("Abs", expr_copy(b0)))) != 1;
            if (b0) expr_free(b0);
            if (bad) return true;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_vanishing_reciprocal_at(e->data.function.args[i], ctx)) return true;
    return false;
}

static Expr* try_numeric_point_substitution(Expr* f, LimitCtx* ctx) {
    if (!is_numeric_literal_point(ctx->point)) return NULL;
    if (has_undecided_zero_power(f, ctx)) return NULL;
    if (has_real_jump_at(f, ctx)) return NULL;

    /* Refuse when any Power[_, exp] has x in the exponent AND exp diverges
     * at the point. That's the 1^inf / 0^0 / inf^0 indeterminate family
     * that Mathilda's arithmetic silently folds to a plausible-looking but
     * wrong answer (e.g. 1^ComplexInfinity -> 1). */
    if (has_divergent_exponent_at(f, ctx->x, ctx->point)) return NULL;

    /* A power that would expand enormously, and every reciprocal in f
     * finite and nonzero at the point: substitute f itself.  Together would
     * expand (1 + x)^(10^6)/(1 + 10^6 x) into a
     * million-term numerator first (Limit took over 20 s for a value read by
     * continuity). */
    if (!lim_expand_is_cheap(f) &&
        !has_vanishing_reciprocal_at(f, ctx) && !has_divergent_inner_arg_at(f, ctx->x, ctx->point)) {
        Expr* sub = subst_eval(f, ctx->x, ctx->point);
        if (sub && !is_divergent(sub) && !expr_contains(sub, ctx->x)) return sub;
        if (sub) expr_free(sub);
    }

    /* Denominator-at-point zero check. If Together's denominator vanishes
     * at the point we have a potential 0/0 or non-zero/0 shape; either
     * way, direct substitution is unsafe -- defer. */
    Expr* tog = simp(mk_fn1("Together", expr_copy(f)));
    Expr* den = simp(mk_fn1("Denominator", expr_copy(tog)));
    Expr* den_at = subst_eval(den, ctx->x, ctx->point);
    expr_free(den);
    bool den_bad = is_lit_zero(den_at) || is_divergent(den_at);
    expr_free(den_at);
    if (den_bad) { expr_free(tog); return NULL; }

    /* Refuse when an inner argument of the *cancelled* form blows up: that is
     * discontinuity, and the substituted tree can still fold to a clean-
     * looking value (see has_divergent_inner_arg_at). Testing `tog` rather
     * than `f` keeps removable singularities -- (x^2-1)/(x-1) at 1, where
     * Together has already cancelled the 1/(x-1) -- on the fast path. */
    if (has_divergent_inner_arg_at(tog, ctx->x, ctx->point)) {
        expr_free(tog);
        return NULL;
    }

    /* Substitute into the *Together-normalised* form. This matters when
     * the cancel-first form has a non-zero denominator at the point while
     * the original has a 0/0 shape that Mathilda's arithmetic folds to 0.
     * Example: (r Sin[t])/(r (Cos[t]+Sin[t])) at r = 0 -- Together
     * cancels the r and we get Sin[t]/(Cos[t]+Sin[t]) without the 0/0
     * trap. */
    Expr* sub = subst_eval(tog, ctx->x, ctx->point);
    expr_free(tog);
    if (!sub) return NULL;
    if (is_divergent(sub) || expr_contains(sub, ctx->x)) {
        expr_free(sub);
        return NULL;
    }
    return sub;
}

static Expr* try_continuous_substitution(Expr* f, LimitCtx* ctx) {
    /* Skip for non-finite limit points; those need a different path. */
    if (is_infinity_sym(ctx->point) || is_neg_infinity(ctx->point) ||
        is_complex_infinity(ctx->point)) {
        return NULL;
    }
    /* Refuse exponential-indeterminate shapes; see has_var_in_exponent. */
    if (has_var_in_exponent(f, ctx->x)) return NULL;
    if (has_undecided_zero_power(f, ctx)) return NULL;
    if (has_real_jump_at(f, ctx)) return NULL;

    /* Guard rails. Mathilda's evaluator aggressively folds 0 * ComplexInfinity
     * to 0 and 1/0 to ComplexInfinity, which would produce misleading
     * "clean" answers for shapes like Sin[x]/x at x=0. Rule out anything
     * that could be a division by zero, log of zero, or similar:
     *
     *   - Together-normalize f to a single quotient N/D and evaluate the
     *     denominator at the point. If D(point) = 0, the expression is
     *     not continuous there and we bail to the next layer.
     *   - Rejecting "looks clean" is not enough: we also need to refuse
     *     inputs whose closed-form substitution hit Power::infy along the
     *     way, so we scan intermediate sub-expressions too.
     */
    Expr* tog = simp(mk_fn1("Together", expr_copy(f)));
    /* Discontinuity carried by a divergent inner argument of the *cancelled*
     * form; the numerator/denominator checks below cannot see it once the
     * substituted tree has folded it away. */
    if (has_divergent_inner_arg_at(tog, ctx->x, ctx->point)) {
        expr_free(tog);
        return NULL;
    }
    Expr* num = simp(mk_fn1("Numerator",   expr_copy(tog)));
    Expr* den = simp(mk_fn1("Denominator", expr_copy(tog)));
    expr_free(tog);
    Expr* den_at = subst_eval(den, ctx->x, ctx->point);
    bool den_bad = den_vanishes_at(den_at) || is_divergent(den_at);
    expr_free(den_at);
    if (den_bad) {
        expr_free(num); expr_free(den);
        return NULL;
    }
    /* Denominator is safe: compose N(point)/D(point). We use the original
     * expression for the substitution so that trivially-evaluable heads
     * (Sin, Cos, ...) at the point still simplify exactly. */
    Expr* num_at = subst_eval(num, ctx->x, ctx->point);
    Expr* den_at2 = subst_eval(den, ctx->x, ctx->point);
    expr_free(num); expr_free(den);
    if (is_divergent(num_at) || is_divergent(den_at2) ||
        expr_contains(num_at, ctx->x) || expr_contains(den_at2, ctx->x)) {
        expr_free(num_at); expr_free(den_at2);
        return NULL;
    }
    Expr* s = simp(mk_fn2("Divide", num_at, den_at2));
    if (is_divergent(s) || expr_contains(s, ctx->x)) {
        expr_free(s);
        return NULL;
    }
    return s;
}

/* ---------------------------------------------------------------------- */
/* Layer 1 -- Fast paths                                                   */
/* ---------------------------------------------------------------------- */
static Expr* layer1_fast_paths(Expr* f, LimitCtx* ctx) {
    /* free of x -> constant expression, pass through. */
    if (free_of(f, ctx->x)) return expr_copy(f);

    /* f is exactly the variable: answer is the target point. */
    if (expr_eq(f, ctx->x)) return expr_copy(ctx->point);

    /* An exact zero denominator that evaluation does not see (a polynomial at
     * its own Root): no substitution layer may run. */
    if (!is_numeric_literal_point(ctx->point) && !is_infinity_sym(ctx->point) &&
        !is_neg_infinity(ctx->point) && !is_complex_infinity(ctx->point) &&
        expr_is_numeric_quantity(ctx->point) && has_hidden_zero_denominator_at(f, ctx))
        return NULL;

    /* Layer 1a: cheap numeric-point substitution. Skips Together entirely,
     * so expressions that happen to be analytic at a numeric point return
     * in microseconds even if Together would have triggered a pathological
     * evaluator loop. */
    Expr* r = try_numeric_point_substitution(f, ctx);
    if (r) return r;

    /* Layer 1b: generic continuous substitution via Together +
     * Numerator/Denominator zero-check. Handles non-literal points and
     * shapes where the naive substitution would emit Power::infy. */
    return try_continuous_substitution(f, ctx);
}

/* ---------------------------------------------------------------------- */
/* Layer 2 -- Series-based evaluation                                      */
/*                                                                         */
/* Call Series[f, {x, point, k}] with increasing order k until we can      */
/* read off a leading term. Handles Infinity / MInfinity by substitution.  */
/* ---------------------------------------------------------------------- */

/* Try to interpret `s` as a SeriesData and read off the leading term.
 * Returns a freshly-allocated Expr* for the limit on success, or NULL if
 * the input is not a SeriesData / the direction disagreement is
 * ambiguous. Fills *unbounded_sign with -1/0/+1 when the answer is a
 * directional infinity (caller may re-sign). */
static Expr* series_side_assumption(LimitCtx* ctx, int side);

/* The zero test of a leading-coefficient candidate free of the expansion
 * variable: a product is zero when one factor is, so each factor is tested
 * apart -- the tester's sampler substitutes symbols, not a generated constant
 * C[2], and so could not decide C[2] (Gamma[-1/7] terms that cancel) as a
 * whole (issue #289). */
/* The parameters of c: its generated constants C[k] and non-numeric symbols. */
static void rlt_params(const Expr* e, Expr*** v, size_t* n) {
    if (!e) return;
    bool param = (e->type == EXPR_SYMBOL && !expr_is_numeric_quantity((Expr*)e)) ||
                 (head_is((Expr*)e, SYM_C) && e->data.function.arg_count == 1);
    if (param) {
        for (size_t i = 0; i < *n; i++) if (expr_eq((*v)[i], (Expr*)e)) return;
        *v = realloc(*v, (*n + 1) * sizeof(Expr*));
        (*v)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        rlt_params(e->data.function.args[i], v, n);
}

static bool rlt_coef_zero(const Expr* c) {
    if (zero_test_decide(c) == ZERO_TEST_TRUE) return true;
    /* A polynomial in its parameters is zero exactly when every one of its
     * (numeric) coefficients is. */
    Expr** ps = NULL; size_t np = 0;
    rlt_params(c, &ps, &np);
    if (np == 0) { free(ps); return false; }
    Expr* pl = expr_new_function(mk_sym("List"), ps, np);
    free(ps);
    Expr* cr = simp(mk_fn2("CoefficientRules", expr_copy((Expr*)c), pl));
    bool zero = head_is(cr, SYM_List);
    for (size_t i = 0; zero && i < cr->data.function.arg_count; i++) {
        const Expr* r = cr->data.function.args[i];
        if (!head_is((Expr*)r, SYM_Rule) || r->data.function.arg_count != 2) { zero = false; break; }
        const Expr* q = r->data.function.args[1];
        zero = expr_is_numeric_quantity((Expr*)q) &&
               (is_lit_zero((Expr*)q) || zero_test_decide(q) == ZERO_TEST_TRUE);
    }
    if (cr) expr_free(cr);
    return zero;
}

static Expr* read_leading_term_limit(Expr* s, LimitCtx* ctx) {
    /* s may be free of x (Series returned a constant) -- just return it. */
    if (!s) return NULL;
    if (free_of(s, ctx->x)) return expr_copy(s);

    /* Unwrap the Series may be wrapped in Times[prefactor, SeriesData[...]]. */
    Expr* prefactor = NULL;
    Expr* sd = s;
    if (head_is(s, SYM_Times)) {
        /* find the SeriesData factor (at most one) */
        Expr* found = NULL;
        Expr* pf = mk_int(1);
        for (size_t i = 0; i < s->data.function.arg_count; i++) {
            Expr* a = s->data.function.args[i];
            if (head_is(a, SYM_SeriesData) && !found) {
                found = a;
            } else {
                pf = simp(mk_times(pf, expr_copy(a)));
            }
        }
        if (found) {
            sd = found;
            prefactor = pf;
        } else {
            expr_free(pf);
        }
    }

    /* A prefactor that still mentions x (Series[t Re[1/t], {t, 0, 2}] is
     * Re[1/t] (t + O[t]^3): Re, Im, Conjugate, Abs of the variable are not
     * analytic and are pulled out whole) is not a constant: multiplying it
     * into a 0 or ComplexInfinity read off the series folds Re[1/t] 0 to 0. */
    Expr* pf_limit = NULL;      /* the prefactor's own limit when it mentions x */
    bool pf_bounded_only = false; /* a bounded prefactor with no limit */
    if (prefactor && expr_contains(prefactor, ctx->x)) {
        LimitCtx sub = *ctx; sub.depth += 1; sub.method = LIMIT_M_AUTOMATIC;
        pf_limit = compute_limit(prefactor, &sub);
        if (!pf_limit || is_indeterminate(pf_limit) || expr_contains(pf_limit, ctx->x) ||
            contains_head_symbol(pf_limit, SYM_Interval)) {
            if (pf_limit) expr_free(pf_limit);
            /* No limit, but bounded (|Abs[Sin[1/t]]| <= 1): stands in as the
             * bound, and only a vanishing series makes a product limit. */
            Expr* b = magnitude_upper_bound(prefactor, ctx->x, true);
            bool bounded = b && free_of(b, ctx->x) && expr_is_numeric_quantity(b) && !is_divergent(b);
            if (b) expr_free(b);
            expr_free(prefactor);
            if (!bounded) return NULL;
            prefactor = NULL;
            pf_bounded_only = true;
        } else {
            expr_free(prefactor);
            prefactor = pf_limit;
        }
        /* From here on the prefactor stands for its limit; the product rule
         * at apply_prefactor refuses 0 times an infinity. */
    }

    if (!head_is(sd, SYM_SeriesData) || sd->data.function.arg_count != 6) {
        /* Not a recognised series shape; if the expression is still in a
         * closed form free of x we already handled that above. */
        if (prefactor) expr_free(prefactor);
        return NULL;
    }

    /* SeriesData[var, x0, {a0, a1, ...}, nmin, nmax, den] */
    Expr* var   = sd->data.function.args[0];
    Expr* x0    = sd->data.function.args[1];
    Expr* coefs = sd->data.function.args[2];
    Expr* nmin_e= sd->data.function.args[3];
    Expr* den_e = sd->data.function.args[5];

    if (!head_is(coefs, SYM_List) || nmin_e->type != EXPR_INTEGER ||
        den_e->type != EXPR_INTEGER) {
        if (prefactor) expr_free(prefactor);
        return NULL;
    }
    int64_t nmin = nmin_e->data.integer;
    int64_t den  = den_e->data.integer;
    (void)var; (void)x0;

    /* Find first nonzero coefficient index. A coefficient that is a closed-
     * form constant but not a literal number (2 PolyGamma[2, 1] + 4 Zeta[3],
     * E^(Log[30]/3) - 30^(1/3)) is zero-tested: Series does not normalise
     * special-function values at their special points, so a term the input
     * cancels exactly can survive as an unsimplified zero, and reading it as
     * the leading term turns a finite limit into a pole (the LogGamma Taylor
     * cancellation read ComplexInfinity). Such a coefficient counts as zero
     * only when the tester proves it; any other verdict keeps it. */
    size_t k = 0;
    size_t kn = coefs->data.function.arg_count;
    while (k < kn) {
        Expr* ck = coefs->data.function.args[k];
        if (is_lit_zero(ck)) { k++; continue; }
        /* An x-free coefficient may carry the problem's parameters (the
         * constants C[k] of a DSolve basis, a symbolic a): the tester's
         * verdict on it is as good as on a pure constant. */
        if (ck->type == EXPR_FUNCTION && !head_is(ck, SYM_Rational) &&
            !head_is(ck, SYM_Complex) && !expr_contains(ck, ctx->x) &&
            rlt_coef_zero(ck)) { k++; continue; }
        /* A coefficient that mentions x only through a branch phase which is
         * constant on the approach side ((x^(5/2))^(4/5)/x^2 is 1 for x > 0)
         * is read on that side: simplified under the side assumption, an
         * x-free constant the tester proves zero is a zero coefficient.  The
         * second Bessel solution Sqrt[x] BesselY[1/5, 2 x^(5/2)/5] has such a
         * cancelled x^(-1) term in its derivative (Gamma[-1/5] = -5 Gamma[4/5]),
         * which read as a pole made y'(0+) infinite, so DSolve could not fit
         * y'[0] (issue #289). */
        /* (Only with a further coefficient to read: a last coefficient keeps
         * the recursive limit below, which an all-zero series would forfeit to
         * the caller's stuck bail.) */
        if (ck->type == EXPR_FUNCTION && expr_contains(ck, ctx->x) && k + 1 < kn &&
            (ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW) &&
            !is_divergent(ctx->point) && free_of(ctx->point, ctx->x)) {
            Expr* as = series_side_assumption(ctx, ctx->dir);
            Expr* cs = simp(mk_fn2("Simplify", expr_copy(ck), as));
            bool zero = cs && !expr_contains(cs, ctx->x) &&
                        (is_lit_zero(cs) || rlt_coef_zero(cs));
            if (cs) expr_free(cs);
            if (zero) { k++; continue; }
        }
        break;
    }
    if (k == kn) {
        /* All coefficients are literally zero within the computed range.
         * The leading behaviour is below the O-term; we can't read off a
         * value without expanding further. The caller will retry at a
         * higher order. */
        if (prefactor) expr_free(prefactor);
        return NULL;
    }

    int64_t leading_num = nmin + (int64_t)k;
    Expr* leading_coef = expr_copy(coefs->data.function.args[k]);

    /* A genuine power-series coefficient cannot depend on the expansion
     * variable. Mathilda's Series does not always enforce this -- for
     * asymptotic shapes like Log[E^x - E^a] at x -> a it emits a Log[x-a]
     * term as the "constant coefficient" (the logarithmic part of an
     * asymptotic expansion). Treating that as the limit value gives a
     * result that still depends on x, which is structurally wrong.
     * Escalating the Series order won't remove the residual -- the
     * Log-term is part of the expansion's form, not a truncation
     * artefact -- so we bail out of the whole series layer by setting the
     * variable to NULL and returning. The caller's escalation loop will
     * move on to subsequent attempts. We can't easily tell layer2_series
     * to skip further k values without a side-channel flag; instead, to
     * avoid an expensive retry at k=32 (Series on these shapes is O(n^3)
     * in the expansion order), we detect the same residual early. */
    if (expr_contains(leading_coef, ctx->x)) {
        /* For a leading exponent of exactly 0 the residual x is the
         * logarithmic-constant part of an asymptotic expansion (e.g.
         * ExpIntegralEi[x] at x -> 0, whose x^0 coefficient is
         * EulerGamma + Log[x]). Every higher-order term carries a strictly
         * positive power of x and vanishes at the point, so the limit of f
         * equals the limit of this leading coefficient. Recurse to resolve
         * it; only accept an answer that no longer mentions x. If the
         * recursion can't make progress we fall through to the bail below,
         * preserving the old behaviour for genuinely-stuck shapes. */
        if (leading_num == 0) {
            LimitCtx sub = *ctx; sub.depth += 1;
            Expr* lim_c = compute_limit(leading_coef, &sub);
            if (lim_c && !expr_contains(lim_c, ctx->x) && !(pf_bounded_only && !is_lit_zero(lim_c))) {
                expr_free(leading_coef);
                if (prefactor) lim_c = simp(mk_times(prefactor, lim_c));
                return lim_c;
            }
            if (lim_c) expr_free(lim_c);
        }
        /* A POSITIVE leading exponent whose coefficient mentions x only through
         * logarithms (x Log[x] + (I Pi/2) x: Series of x Log[1 - E^(-I x)] at 0)
         * still vanishes -- x^p Log[x]^m -> 0 for p > 0.  Replace each Log of an
         * x-bearing argument by a fresh symbol; an x-free remainder settles it. */
        if (leading_num > 0 && (!prefactor || !expr_contains(prefactor, ctx->x))) {
            Expr* lg = mk_sym("Limit`logpart");
            Expr* rule = expr_new_function(expr_new_symbol(SYM_RuleDelayed),
                (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Log),
                               (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Pattern),
                                   (Expr*[]){ mk_sym("Limit`la"), expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2) }, 1),
                           lg }, 2);
            Expr* stripped = simp(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                                  (Expr*[]){ expr_copy(leading_coef), rule }, 2));
            bool only_logs = !expr_contains(stripped, ctx->x);
            expr_free(stripped);
            if (only_logs) {
                expr_free(leading_coef);
                if (prefactor) expr_free(prefactor);
                return mk_int(0);
            }
        }
        expr_free(leading_coef);
        if (prefactor) expr_free(prefactor);
        return NULL;
    }

    /* Decide the limit from the leading exponent leading_num/den.
     *    > 0  -> 0
     *    = 0  -> leading coefficient
     *    < 0  -> directional infinity
     * All three cases apply whether the expansion is around a finite point
     * or around infinity (we normalize to t -> 0+ before calling Series).
     */
    Expr* result = NULL;
    if (leading_num > 0) {
        result = mk_int(0);
        expr_free(leading_coef);
    } else if (leading_num == 0) {
        result = leading_coef;
    } else {
        /* Infinity with a direction. The side of approach is settled FIRST
         * and independently of the coefficient's sign: for one-sided 0+ the
         * direction is the coefficient's; for 0- it is multiplied by
         * (-1)^leading_num (integer exponents only -- a fractional exponent
         * on the negative side is a branch cut); a two-sided odd pole is
         * ComplexInfinity (Reals: Indeterminate). Deciding the side before
         * the sign is what keeps an unknown-sign coefficient c honest:
         * c/x at 0- is DirectedInfinity[-c], not DirectedInfinity[c]. */
        int side_factor = +1;
        if (ctx->dir == LIMIT_DIR_FROMBELOW) {
            if (den == 1) {
                side_factor = (leading_num % 2 == 0) ? +1 : -1;
            } else {
                expr_free(leading_coef);
                if (prefactor) expr_free(prefactor);
                return NULL;
            }
        } else if (ctx->dir == LIMIT_DIR_TWOSIDED) {
            /* Default (un-qualified) two-sided: for an odd-order integer
             * pole the two one-sided limits disagree in sign. Pick the
             * complex-plane fall-back (ComplexInfinity). For non-integer
             * exponents (sqrt-type), the negative side is off the real
             * line anyway and the one-sided reading stands. */
            if (den == 1 && (leading_num % 2 != 0)) {
                expr_free(leading_coef);
                result = mk_sym("ComplexInfinity");
                goto apply_prefactor;
            }
        } else if (ctx->dir == LIMIT_DIR_REALS) {
            /* Explicit Direction -> Reals. Unlike the default TWOSIDED
             * mode, this specifically asks for the real-line answer: a
             * pole with disagreeing signs on the two sides has no real
             * limit, so return Indeterminate. Non-integer exponents hit
             * a branch cut on the negative side; also Indeterminate. */
            if (den != 1 || (leading_num % 2 != 0)) {
                expr_free(leading_coef);
                result = mk_sym("Indeterminate");
                goto apply_prefactor;
            }
        } else if (ctx->dir == LIMIT_DIR_COMPLEX) {
            /* Direction -> Complexes asks for the radial / all-
             * direction answer. Any isolated pole (integer or
             * fractional order) is ComplexInfinity. */
            expr_free(leading_coef);
            result = mk_sym("ComplexInfinity");
            goto apply_prefactor;
        }

        int coef_sign = literal_sign_ctx(leading_coef, ctx->assume);
        if (coef_sign != 0) {
            expr_free(leading_coef);
            result = signed_infinity(coef_sign * side_factor);
        } else {
            /* Unknown sign -- only meaningful when the coefficient is a
             * pure constant (no residual limit variable). If x survived
             * into the coefficient (e.g. Log[x] in Log[x]/x at x=0), a
             * `DirectedInfinity[Log[x]]` answer is misleading; bail so the
             * remaining layers get a shot. */
            if (expr_contains(leading_coef, ctx->x)) {
                expr_free(leading_coef);
                if (prefactor) expr_free(prefactor);
                return NULL;
            }
            if (side_factor < 0) leading_coef = simp(mk_neg(leading_coef));
            result = mk_fn1("DirectedInfinity", leading_coef);
        }
    }

apply_prefactor:
    if (pf_bounded_only) {
        /* bounded times a series tending to 0 is 0; anything else unknown */
        if (result && is_lit_zero(result)) return result;
        if (result) expr_free(result);
        return NULL;
    }
    if (prefactor) {
        /* A prefactor that was a limit (pf_limit): 0 times an infinity is no
         * product rule. */
        if (pf_limit && result &&
            ((is_lit_zero(prefactor) && is_divergent(result)) ||
             (is_divergent(prefactor) && is_lit_zero(result)))) {
            expr_free(prefactor); expr_free(result);
            return NULL;
        }
        /* Fold the prefactor into the result. For Infinity we'd like to
         * keep a sensible sign; let the evaluator's arithmetic handle it. */
        result = simp(mk_times(prefactor, result));
    }
    return result;
}

/* Read the limit off Series[f, {x, x0, k}] for k = START, 2 START, ... MAX.
 * `assum` (borrowed, may be NULL) is passed as the Series Assumptions option.
 * *stuck is set when the expansion's coefficients still depend on x (escalating
 * the order cannot help then). */
/* Do the coefficients (or a prefactor) of the series `s` -- not merely its
 * expansion variable -- mention x?  Such an expansion (Log[x - a] terms, a
 * branch phase) holds on one sheet only: a composed ArcTanh/Log at a branch
 * point is expanded on the x > a side when the side is not known. */
static bool contains_imaginary_unit(Expr* e);  /* defined below */

static bool series_coefs_mention(Expr* s, Expr* x) {
    if (!s) return false;
    if (head_is(s, SYM_SeriesData) && s->data.function.arg_count == 6)
        return expr_contains(s->data.function.args[2], x);
    if (head_is(s, SYM_Times)) {
        for (size_t i = 0; i < s->data.function.arg_count; i++)
            if (series_coefs_mention(s->data.function.args[i], x) ||
                (!head_is(s->data.function.args[i], SYM_SeriesData) &&
                 expr_contains(s->data.function.args[i], x)))
                return true;
    }
    return false;
}

/* Do the coefficients of a SeriesData (bare, or the series factor of a Times)
 * mention x?  Unlike series_coefs_mention, a prefactor outside the series
 * (the x^(1/2) of a Puiseux term at Infinity) does not count. */
static bool series_data_coefs_mention(Expr* s, Expr* x) {
    if (!s) return false;
    if (head_is(s, SYM_SeriesData) && s->data.function.arg_count == 6)
        return expr_contains(s->data.function.args[2], x);
    if (head_is(s, SYM_Times))
        for (size_t i = 0; i < s->data.function.arg_count; i++)
            if (head_is(s->data.function.args[i], SYM_SeriesData) &&
                series_data_coefs_mention(s->data.function.args[i], x))
                return true;
    return false;
}

/* s is SeriesData[v, v0, {0, ..., 0}, nmin, nmax, den] with nmax/den > 0: f
 * is O((x - x0)^(nmax/den)), every computed coefficient literally zero. */
static bool series_is_zero_positive_order(Expr* s) {
    if (!head_is(s, SYM_SeriesData) || s->data.function.arg_count != 6) return false;
    Expr* coefs = s->data.function.args[2];
    Expr* nmax = s->data.function.args[4];
    Expr* den = s->data.function.args[5];
    if (!head_is(coefs, SYM_List) || nmax->type != EXPR_INTEGER ||
        den->type != EXPR_INTEGER || den->data.integer <= 0 || nmax->data.integer <= 0)
        return false;
    for (size_t i = 0; i < coefs->data.function.arg_count; i++)
        if (!is_lit_zero(coefs->data.function.args[i])) return false;
    return true;
}

static Expr* series_probe_limit(Expr* f_use, Expr* x_use, Expr* x0_use,
                                int effective_dir, LimitCtx* ctx,
                                Expr* assum, bool* stuck_out, bool* sheeted_out) {
    Expr* result = NULL;
    bool stuck = false;
    if (sheeted_out) *sheeted_out = false;
    for (int64_t k = 0;
         k <= LIMIT_SERIES_MAX_ORDER;
         k = k == 0 ? LIMIT_SERIES_START_ORDER : 2 * k) {
        Expr* spec = expr_new_function(
            mk_sym("List"),
            (Expr*[]){ expr_copy(x_use), expr_copy(x0_use), mk_int(k) }, 3);
        Expr* call = assum
            ? expr_new_function(mk_sym("Series"),
                  (Expr*[]){ expr_copy(f_use), spec,
                             mk_fn2("Rule", mk_sym("Assumptions"), expr_copy(assum)) }, 3)
            : mk_fn2("Series", expr_copy(f_use), spec);
        Expr* s    = simp(call);
        LimitCtx leaf = { x_use, x0_use, effective_dir, ctx->depth, ctx->method, ctx->assume };
        result = read_leading_term_limit(s, &leaf);
        /* Under a side assumption the expansion is that side's, so an all-zero
         * series of positive order is the limit 0 (Arg[x] at 0 from above is
         * O[x]^k).  Without one it may be one sheet's cancellation only
         * (Log[x^2] - 2 Log[x] vanishes for x > 0 alone), and the reader's
         * decline stands. */
        if (!result && assum && series_is_zero_positive_order(s)) result = mk_int(0);
        /* A genuine limit value is free of the expansion variable. If the
         * leading-term reader handed back something that still depends on it
         * -- e.g. the undecidable symbolic exponent in Log[x]/x^s, whose
         * "leading term" came out as `Infinity x^-s` -- it did NOT resolve the
         * limit; discard it so the cascade abstains instead of returning a
         * malformed (x-dependent) answer. */
        if (result && expr_contains(result, x_use)) {
            expr_free(result); result = NULL;
        }
        /* If the series expansion still mentions the limit variable in
         * its coefficients (asymptotic shapes like Log[E^x-E^a] at x->a
         * whose leading "coefficient" is Log[x-a], or the branch phase
         * Sqrt[x^2]/x of Sqrt[x^2]), escalating to higher order won't help
         * and is expensive (O(k^3) for common heads). Short-circuit and hand
         * off to the caller / the later layers. */
        /* At order 0 only a SeriesData coefficient that mentions x is stuck:
         * the reader has already taken the Limit of that coefficient (the
         * Log tower of Gruntz 8.19 is its own x^0 coefficient), and the
         * order-4 probe would take it again -- at every level of that
         * recursion, doubling the work per level.  A failed order-0 probe for
         * any other reason (a Puiseux prefactor outside the SeriesData, a
         * term that needs a higher order) goes on to LIMIT_SERIES_START_ORDER
         * as it always did. */
        stuck = (result == NULL) && s &&
                (k > 0 ? expr_contains(s, x_use) : series_data_coefs_mention(s, x_use));
        if (result && sheeted_out) *sheeted_out = series_coefs_mention(s, x_use);
        expr_free(s);
        if (result) break;
        if (stuck) break;
    }
    *stuck_out = stuck;
    return result;
}

/* The ctx's assumption facts plus the side of the point (x > x0 or x < x0),
 * as one And[...] for the Series Assumptions option. Owned. */
static Expr* series_side_assumption(LimitCtx* ctx, int side) {
    size_t nf = ctx->assume ? ctx->assume->count : 0;
    Expr** a = (Expr**)malloc((nf + 1) * sizeof(Expr*));
    for (size_t i = 0; i < nf; i++) a[i] = expr_copy(ctx->assume->facts[i]);
    a[nf] = mk_fn2(side > 0 ? "Greater" : "Less",
                   expr_copy(ctx->x), expr_copy(ctx->point));
    Expr* r = expr_new_function(mk_sym("And"), a, nf + 1);
    free(a);
    return simp(r);
}

static Expr* layer2_series(Expr* f, LimitCtx* ctx) {
    /* The limit variable must be a symbol before we probe with Series. split_rule
     * does not check, and Limit does not hold its arguments, so `x = 5;
     * Limit[Sin[x]/x, x -> 0]` arrives as `Limit[Sin[5]/5, 5 -> 0]` with
     * ctx->x == 5. Series rejects a non-symbol expansion variable with
     * Series::ivar (series_spec_vars_ok), and this is a SPECULATIVE probe inside
     * a cascade -- a message from it would leak out of Limit and, because the
     * funnel notes a firing even under Quiet, flip an enclosing Check[] to its
     * failure branch. Decline silently instead and let the cascade continue. */
    if (!ctx->x || ctx->x->type != EXPR_SYMBOL) return NULL;
    /* Max/Min are piecewise, not analytic: Series would Taylor-expand them into
     * meaningless Derivative[Max][...] terms. Bail so the cascade reaches the
     * Gruntz layer, which resolves Max/Min by eventual dominance. (Symbols are
     * interned, so contains_head_symbol takes the SYM_* pointers, not literals.) */
    if (contains_head_symbol(f, SYM_Max) || contains_head_symbol(f, SYM_Min))
        return NULL;
    /* We rely on Series's native at-Infinity handling: Series[f, {x,
     * Infinity, k}] produces SeriesData[Power[x, -1], 0, ...] -- i.e.
     * the expansion variable is 1/x. The leading-term reader only looks
     * at the exponent and its sign, so no additional substitution is
     * required for +Infinity.
     *
     * For -Infinity we can't feed Series directly (it only recognises
     * the bare Infinity symbol as a special expansion point), so we
     * substitute x -> -y first, reduce to a +Infinity problem in y, and
     * recurse. The direction flips accordingly. */
    Expr* f_use = f;
    Expr* x_use = ctx->x;
    Expr* x0_use = ctx->point;
    Expr* x0_owned = NULL;
    Expr* f_owned = NULL;
    Expr* y_sym = NULL;
    int effective_dir = ctx->dir;

    if (is_infinity_sym(ctx->point)) {
        effective_dir = LIMIT_DIR_FROMABOVE;
    } else if (is_neg_infinity(ctx->point)) {
        y_sym = mk_sym("$LimitNegInfVar$");
        Expr* neg_y = mk_neg(expr_copy(y_sym));
        f_owned = subst_eval(f, ctx->x, neg_y);
        expr_free(neg_y);
        f_use = f_owned;
        x_use = y_sym;
        x0_owned = mk_sym("Infinity");
        x0_use = x0_owned;
        effective_dir = LIMIT_DIR_FROMABOVE;
    }

    bool stuck = false, sheeted = false;
    /* A one-sided limit at a finite point expands on its own side from the
     * start: the side assumption gives Series the sign of x - x0, which
     * resolves every branch phase of a fractional power of a vanishing base
     * as it is built.  Expanded side-blind, the coefficients carried those
     * phases symbolically ((t^2)^(1/4)/((-t)^(1/4) t^(1/4))), each sent to
     * the algebraic-field canonicaliser as four independent radicals over
     * Q(x), 0.27 s apiece for nothing, before the probe got stuck and
     * re-expanded with the side anyway (issue #272: a Newton-Leibniz endpoint
     * of (12 - x^2)^(3/2) at 2 Sqrt[3] cost 1.7 s). */
    Expr* side_as = NULL;
    if (!y_sym && !is_divergent(ctx->point) && ctx->x->type == EXPR_SYMBOL &&
        free_of(ctx->point, ctx->x) &&
        (ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW))
        side_as = series_side_assumption(ctx, ctx->dir);
    Expr* result = series_probe_limit(f_use, x_use, x0_use, effective_dir,
                                      ctx, side_as, &stuck, &sheeted);
    if (side_as) {
        expr_free(side_as);
        /* already the side's expansion: no per-sheet re-derivation below */
        sheeted = false;
    }
    /* A nonzero value read off a one-sheet expansion (coefficients carrying
     * Log[x - a] or a phase) is the x > a side's value only: re-derive it per
     * side below.  2 ArcTanh[1 - 2 z] - Log[1 - z] at z -> 1 expands, side
     * unknown, as the z > 1 sheet's Log[-1 + z] - Log[1 - z] + I Pi, which
     * from below is 2 I Pi; with the side assumed both sheets give 0.
     * Re-derived are a finite NON-REAL value -- a sheet change shifts the
     * value by a branch offset (I Pi, a phase (-1)^r), so a real one is not
     * sheet-dependent -- and Indeterminate (the two-sided read of the sum
     * above).  A zero (positive leading exponent) or an infinite value is
     * the same on every sheet; re-deriving those re-entered this layer
     * recursively through the per-side probes of every Log-carrying
     * subterm, and limit_tests went from 9 s to over 120 s. */
    /* An infinite value read off one sheet is the same on every sheet for a
     * Log (Re -> -Infinity either side), but not for an odd function such as
     * ArcCsch[x] = Log[2] - Log[x] + ... on x > 0, which is -Infinity from
     * below: a REAL signed infinity is re-derived when the approach is not
     * the x > a side (from below, or two-sided where the sides may differ). */
    bool below_or_two = !y_sym && !is_divergent(ctx->point) &&
        (ctx->dir == LIMIT_DIR_FROMBELOW || ctx->dir == LIMIT_DIR_TWOSIDED ||
         ctx->dir == LIMIT_DIR_REALS);
    Expr* sheet_result = NULL;
    if (result && sheeted &&
        (is_indeterminate(result) ||
         (below_or_two && (is_infinity_sym(result) || is_neg_infinity(result))) ||
         (!is_lit_zero(result) && !is_divergent(result) &&
          contains_imaginary_unit(result)))) {
        sheet_result = result;
        result = NULL;
        stuck = true;
    }

    /* A coefficient that still depends on x at a FINITE point is typically the
     * branch phase of a fractional power of a vanishing base: Series[Sqrt[x^2],
     * {x, 0, k}] = SeriesData[x, 0, {Sqrt[x^2]/x}, 1, ...], the phase being
     * Sign[x] on the real line. It is constant on each side, so re-expand with
     * the side as an assumption, which resolves it (Series reduces the phase to
     * its value at x - x0 = +-1). Two-sided: both sides, Indeterminate when
     * they disagree. Only reached on the stuck path, so ordinary expansions pay
     * nothing. */
    if (!result && stuck && !y_sym && !is_divergent(ctx->point) &&
        ctx->x->type == EXPR_SYMBOL && free_of(ctx->point, ctx->x)) {
        int d = ctx->dir;
        if (d == LIMIT_DIR_FROMABOVE || d == LIMIT_DIR_FROMBELOW) {
            Expr* as = series_side_assumption(ctx, d);
            bool st2 = false;
            result = series_probe_limit(f_use, x_use, x0_use, d, ctx, as, &st2, NULL);
            expr_free(as);
        } else if (d == LIMIT_DIR_TWOSIDED || d == LIMIT_DIR_REALS) {
            Expr* asL = series_side_assumption(ctx, -1);
            Expr* asR = series_side_assumption(ctx, +1);
            bool st2 = false;
            Expr* L = series_probe_limit(f_use, x_use, x0_use,
                                         LIMIT_DIR_FROMBELOW, ctx, asL, &st2, NULL);
            Expr* R = series_probe_limit(f_use, x_use, x0_use,
                                         LIMIT_DIR_FROMABOVE, ctx, asR, &st2, NULL);
            expr_free(asL); expr_free(asR);
            /* One side resolved and the other did not (e.g. Log[x^2] - 2 Log[x]
             * is identically 0 for x > 0, an all-zero series the leading-term
             * reader declines): settle the missing side with the full
             * one-sided cascade. Only after partial progress, and depth-
             * guarded, so a shape neither side can read costs nothing extra. */
            if ((L != NULL) != (R != NULL) && ctx->depth <= 3) {
                LimitCtx side = *ctx;
                side.dir = L ? LIMIT_DIR_FROMABOVE : LIMIT_DIR_FROMBELOW;
                Expr* o = compute_limit(f, &side);
                if (o && expr_contains(o, ctx->x)) { expr_free(o); o = NULL; }
                if (L) R = o; else L = o;
            }
            if (L && R && !is_indeterminate(L) && !is_indeterminate(R)) {
                if (expr_eq(L, R)) { result = L; L = NULL; }
                else result = mk_sym("Indeterminate");
            }
            if (L) expr_free(L);
            if (R) expr_free(R);
        }
    }

    /* The one-sheet value stands where its sheet is the approach: x > a
     * (FromAbove, and the 1/x > 0 of an infinite point), or a direction the
     * per-side re-derivation does not cover.  From below, or two-sided, it
     * is not evidence of anything, and is dropped. */
    if (sheet_result) {
        bool sheet_ok = y_sym || is_divergent(ctx->point) ||
                        ctx->dir == LIMIT_DIR_FROMABOVE ||
                        !(ctx->dir == LIMIT_DIR_FROMBELOW || ctx->dir == LIMIT_DIR_TWOSIDED ||
                          ctx->dir == LIMIT_DIR_REALS);
        if (!result && sheet_ok) result = sheet_result;
        else expr_free(sheet_result);
    }

    if (f_owned)  expr_free(f_owned);
    if (x0_owned) expr_free(x0_owned);
    if (y_sym)    expr_free(y_sym);
    return result;
}

/* Leading-term limit at a finite point (limit_leadterm.c). */
static Expr* layer_leading_term(Expr* f, LimitCtx* ctx) {
    if (!ctx->x || ctx->x->type != EXPR_SYMBOL || is_divergent(ctx->point) ||
        !free_of(ctx->point, ctx->x))
        return NULL;
    if (contains_head_symbol(f, SYM_Max) || contains_head_symbol(f, SYM_Min))
        return NULL;
    return limit_leading_term_value(f, ctx->x, ctx->point);
}

/* ---------------------------------------------------------------------- */
/* Layer 3 -- Rational function short-cut                                  */
/*                                                                         */
/* Handles the classical P(x)/Q(x) cases where the series layer would be   */
/* overkill. We lean on Together / Numerator / Denominator rather than     */
/* re-implementing polynomial arithmetic here.                             */
/* ---------------------------------------------------------------------- */
/* Degree of a univariate polynomial in `x`: use CoefficientList which
 * is a native builtin in Mathilda. Returns -1 on failure. */
/* Leading term c x^d of a polynomial p, read structurally: products and
 * positive integer powers multiply leading terms, a sum takes the top degree.
 * Avoids expanding (1 + x)^100000 to read its degree.  False when a top-degree
 * cancellation (or a shape it does not know) needs the expanded form. */
static bool poly_lead_struct(Expr* p, Expr* x, int64_t* d, Expr** c) {
    if (free_of(p, x)) { *d = 0; *c = expr_copy(p); return !is_lit_zero(p); }
    if (expr_eq(p, x)) { *d = 1; *c = mk_int(1); return true; }
    if (head_is(p, SYM_Times)) {
        int64_t dd = 0; Expr* cc = mk_int(1);
        for (size_t i = 0; i < p->data.function.arg_count; i++) {
            int64_t di; Expr* ci;
            if (!poly_lead_struct(p->data.function.args[i], x, &di, &ci)) { expr_free(cc); return false; }
            dd += di; cc = simp(mk_times(cc, ci));
        }
        *d = dd; *c = cc; return true;
    }
    if (head_is(p, SYM_Power) && p->data.function.arg_count == 2 &&
        p->data.function.args[1]->type == EXPR_INTEGER && p->data.function.args[1]->data.integer > 0) {
        int64_t n = p->data.function.args[1]->data.integer, db; Expr* cb;
        if (!poly_lead_struct(p->data.function.args[0], x, &db, &cb)) return false;
        if (db > 0 && n > INT32_MAX / db) { expr_free(cb); return false; }
        *d = db * n; *c = simp(mk_fn2("Power", cb, mk_int(n))); return true;
    }
    if (head_is(p, SYM_Plus)) {
        int64_t best = -1; Expr* cc = NULL;
        for (size_t i = 0; i < p->data.function.arg_count; i++) {
            int64_t di; Expr* ci;
            if (!poly_lead_struct(p->data.function.args[i], x, &di, &ci)) { if (cc) expr_free(cc); return false; }
            if (di > best) { if (cc) expr_free(cc); cc = ci; best = di; }
            else if (di == best) cc = simp(mk_fn2("Plus", cc, ci));
            else expr_free(ci);
        }
        if (!cc || is_lit_zero(cc)) { if (cc) expr_free(cc); return false; }
        *d = best; *c = cc; return true;
    }
    return false;
}

static int poly_degree_in(Expr* p, Expr* x) {
    {
        int64_t d; Expr* c;
        if (poly_lead_struct(p, x, &d, &c)) {
            bool ok = expr_is_numeric_quantity(c) && d <= INT32_MAX;
            expr_free(c);
            if (ok) return (int)d;
        }
    }
    Expr* call = mk_fn2("CoefficientList", expr_copy(p), expr_copy(x));
    Expr* cl = simp(call);
    int deg = -1;
    if (head_is(cl, SYM_List) && cl->data.function.arg_count > 0) {
        /* Walk from the tail back to the first non-zero coefficient.
         * CoefficientList returns {c0, c1, ..., cn}, i.e. ordered by
         * ascending power. */
        for (size_t i = cl->data.function.arg_count; i > 0; i--) {
            if (!is_lit_zero(cl->data.function.args[i - 1])) { deg = (int)(i - 1); break; }
        }
    }
    expr_free(cl);
    return deg;
}

static Expr* poly_leading_coeff(Expr* p, Expr* x) {
    {
        int64_t d; Expr* c;
        if (poly_lead_struct(p, x, &d, &c)) {
            if (expr_is_numeric_quantity(c)) return c;
            expr_free(c);
        }
    }
    int deg = poly_degree_in(p, x);
    if (deg < 0) return NULL;
    Expr* call = mk_fn2("CoefficientList", expr_copy(p), expr_copy(x));
    Expr* cl = simp(call);
    Expr* out = NULL;
    if (head_is(cl, SYM_List) && (int)cl->data.function.arg_count > deg) {
        out = expr_copy(cl->data.function.args[deg]);
    }
    expr_free(cl);
    return out;
}

static bool is_polynomial_in(Expr* p, Expr* x) {
    Expr* call = mk_fn2("PolynomialQ", expr_copy(p), expr_copy(x));
    Expr* r = simp(call);
    bool ok = is_sym(r, "True");
    expr_free(r);
    return ok;
}

/* f = Times of integer powers whose bases are polynomials in x (sums of
 * monomials, x, constants): *num / *den are the factors of positive /
 * negative exponent, unexpanded.  Leaves them NULL for any other shape. */
static void lim_split_factored_ratio(Expr* f, Expr* x, Expr** num, Expr** den) {
    *num = *den = NULL;
    size_t n = head_is(f, SYM_Times) ? f->data.function.arg_count : 1;
    Expr** fs = head_is(f, SYM_Times) ? f->data.function.args : &f;
    Expr* N = mk_int(1); Expr* D = mk_int(1);
    for (size_t i = 0; i < n; i++) {
        Expr* t = fs[i];
        Expr* b = t; int64_t e = 1;
        if (head_is(t, SYM_Power) && t->data.function.arg_count == 2) {
            if (t->data.function.args[1]->type != EXPR_INTEGER) { expr_free(N); expr_free(D); return; }
            b = t->data.function.args[0]; e = t->data.function.args[1]->data.integer;
        }
        if (!free_of(b, x) && !head_is(b, SYM_Plus) && !expr_eq(b, x)) { expr_free(N); expr_free(D); return; }
        if (e >= 0) N = mk_times(N, expr_copy(t));
        else D = mk_times(D, mk_fn2("Power", expr_copy(b), mk_int(-e)));
    }
    *num = simp(N); *den = simp(D);
}

static Expr* layer3_rational(Expr* f, LimitCtx* ctx) {
    /* Together-normalize and extract numerator/denominator. */
    /* A product of integer powers of polynomials is already N/D: split it by
     * exponent sign instead of calling Together, which multiplies the
     * factors out ((1 + x)^100000/x spent seconds there). */
    Expr *num = NULL, *den = NULL;
    if (!lim_expand_is_cheap(f)) lim_split_factored_ratio(f, ctx->x, &num, &den);
    if (!num) {
        Expr* together = simp(mk_fn1("Together", expr_copy(f)));
        num = simp(mk_fn1("Numerator",   expr_copy(together)));
        den = simp(mk_fn1("Denominator", expr_copy(together)));
        expr_free(together);
    }
    if (!is_polynomial_in(num, ctx->x) || !is_polynomial_in(den, ctx->x)) {
        expr_free(num); expr_free(den);
        return NULL;
    }

    Expr* result = NULL;

    if (is_infinity_sym(ctx->point) || is_neg_infinity(ctx->point)) {
        int dn = poly_degree_in(num, ctx->x);
        int dd = poly_degree_in(den, ctx->x);
        if (dn < 0 || dd < 0) goto done;

        if (dn < dd) {
            result = mk_int(0);
        } else if (dn > dd) {
            Expr* ln = poly_leading_coeff(num, ctx->x);
            Expr* ld = poly_leading_coeff(den, ctx->x);
            if (!ln || !ld) { if (ln) expr_free(ln); if (ld) expr_free(ld); goto done; }
            int sn = literal_sign_ctx(ln, ctx->assume);
            int sd = literal_sign_ctx(ld, ctx->assume);
            int parity = 1;
            if (is_neg_infinity(ctx->point)) {
                /* As x -> -infty, sign of x^(dn-dd) depends on parity of dn-dd. */
                parity = ((dn - dd) % 2 == 0) ? 1 : -1;
            }
            if (sn != 0 && sd != 0) {
                result = signed_infinity(sn * sd * parity);
            } else {
                /* Give up on symbolic leading coefficients here. */
                expr_free(ln); expr_free(ld);
                goto done;
            }
            expr_free(ln); expr_free(ld);
        } else {
            /* Equal degree: ratio of leading coefficients. */
            Expr* ln = poly_leading_coeff(num, ctx->x);
            Expr* ld = poly_leading_coeff(den, ctx->x);
            if (!ln || !ld) { if (ln) expr_free(ln); if (ld) expr_free(ld); goto done; }
            result = simp(mk_fn2("Divide", ln, ld));
        }
        goto done;
    }

    /* Finite limit point: substitute and, if we hit 0/0, cancel and
     * recurse. We cap iterations to avoid surprises on pathological
     * inputs; the outer dispatcher falls through to the series layer if
     * we return NULL here. */
    Expr* num_at = subst_eval(num, ctx->x, ctx->point);
    Expr* den_at = subst_eval(den, ctx->x, ctx->point);
    bool num_zero = is_lit_zero(num_at);
    bool den_zero = is_lit_zero(den_at);

    if (!den_zero) {
        result = simp(mk_fn2("Divide", expr_copy(num_at), expr_copy(den_at)));
    } else if (num_zero && den_zero) {
        /* 0/0 -- let the series / L'Hospital layers handle it. */
        result = NULL;
    } else {
        /* 0 in denominator, nonzero numerator: the pole's order parity
         * determines the answer. Defer to the series layer unconditionally
         * -- it inspects the leading exponent and produces Infinity for an
         * even-order pole (e.g. 1/(x-2)^2 -> +Infinity) and ComplexInfinity
         * for an odd-order pole with a two-sided direction. */
        (void)num_at;
        result = NULL;
    }
    expr_free(num_at); expr_free(den_at);

done:
    expr_free(num);
    expr_free(den);
    return result;
}

/* ---------------------------------------------------------------------- */
/* Layer 5 -- L'Hospital + logarithmic reduction                           */
/* ---------------------------------------------------------------------- */

/* Apply L'Hospital's rule repeatedly. We only engage this layer when
 * the pointwise evaluation is a recognised indeterminate form (0/0 or
 * Indeterminate). Strict growth of the leaf count in three consecutive
 * iterations is treated as "not making progress". */
/* g is a real exp-log function of x: x, real constants, Plus, Times, real
 * powers of such, Exp and Log of such.  Such a function is eventually
 * monotone (it lies in a Hardy field), so g' has no zeros near Infinity. */
static bool lim_exp_log_real(Expr* g, Expr* x) {
    if (!g) return false;
    if (free_of(g, x)) return expr_is_numeric_quantity(g) &&
                              lim_numeric_sign(mk_fn1("Im", expr_copy(g))) == 0;
    if (expr_eq(g, x)) return true;
    if (g->type != EXPR_FUNCTION) return false;
    size_t n = g->data.function.arg_count;
    if (head_is(g, SYM_Plus) || head_is(g, SYM_Times) ||
        (head_is(g, SYM_Power) && n == 2) || (head_is(g, SYM_Log) && n == 1)) {
        for (size_t i = 0; i < n; i++)
            if (!lim_exp_log_real(g->data.function.args[i], x)) return false;
        return true;
    }
    return false;
}

/* N/D at +-Infinity with a strictly dominant summand h of D (a power-law
 * term that outgrows every other summand): lim N/D = lim(N/h) / lim(D/h)
 * when the latter is finite and nonzero -- the quotient rule, no
 * differentiation.  (x - Sin[x])/(x + Sin[x]) -> 1, where L'Hospital's
 * ratio (1 - Cos[x])/(1 + Cos[x]) has no limit. */
static Expr* layer_quotient_rescale(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point) && !is_neg_infinity(ctx->point)) return NULL;
    Expr* tog = simp(mk_fn1("Together", expr_copy(f)));
    Expr* num = simp(mk_fn1("Numerator", expr_copy(tog)));
    Expr* den = simp(mk_fn1("Denominator", tog));
    Expr* out = NULL;
    if (!head_is(den, SYM_Plus) && lim_expand_is_cheap(den)) {
        Expr* de = simp(mk_fn1("Expand", expr_copy(den)));
        expr_free(den); den = de;
    }
    if (head_is(den, SYM_Plus) && !free_of(den, ctx->x) && den->data.function.arg_count <= 6) {
        /* The power-law dominant summand if there is one; otherwise every
         * summand free of oscillating heads is tried, the sub-limit of D/h
         * being finite and nonzero is itself the proof of dominance
         * (Fibonacci's Binet form: GoldenRatio^n - Cos[n Pi] GoldenRatio^-n). */
        int k0 = dominant_summand_index(den, ctx->x);
        size_t nd = den->data.function.arg_count;
        for (size_t ki = 0; ki < nd && !out; ki++) {
            int k = k0 >= 0 ? k0 : (int)ki;
            if (k0 >= 0 && ki > 0) break;
            Expr* h = den->data.function.args[k];
            if (free_of(h, ctx->x) || contains_bounded_head(h)) continue;
            LimitCtx sub = *ctx; sub.depth += 1; sub.method = LIMIT_M_AUTOMATIC;
            Expr* qd = simp(mk_fn1("Expand", mk_fn2("Divide", expr_copy(den), expr_copy(h))));
            Expr* ld = compute_limit(qd, &sub);
            expr_free(qd);
            bool ok = ld && !is_divergent(ld) && !is_lit_zero(ld) && !expr_contains(ld, ctx->x) &&
                      !contains_head_symbol(ld, SYM_Interval);
            if (ok) {
                Expr* qn = simp(mk_fn1("Expand", mk_fn2("Divide", expr_copy(num), expr_copy(h))));
                Expr* ln = compute_limit(qn, &sub);
                expr_free(qn);
                if (ln && !expr_contains(ln, ctx->x) && !contains_head_symbol(ln, SYM_Interval) &&
                    !is_indeterminate(ln))
                    out = simp(mk_fn2("Divide", ln, expr_copy(ld)));
                else if (ln) expr_free(ln);
            }
            if (ld) expr_free(ld);
        }
    }
    expr_free(num); expr_free(den);
    return out;
}

static Expr* layer5_lhospital(Expr* f, LimitCtx* ctx) {
    /* Max/Min are not differentiable in general -- differentiating them yields
     * meaningless Derivative[Max][...] terms. Bail (the Gruntz layer, which runs
     * before this one, resolves Max/Min by dominance). */
    if (contains_head_symbol(f, SYM_Max) || contains_head_symbol(f, SYM_Min))
        return NULL;
    /* Require f = N/D structurally via Together + Numerator/Denominator. */
    Expr* together = simp(mk_fn1("Together", expr_copy(f)));
    Expr* num = simp(mk_fn1("Numerator",   expr_copy(together)));
    Expr* den = simp(mk_fn1("Denominator", expr_copy(together)));
    expr_free(together);

    /* Denominator must not be constant 1 -- that means `f` isn't written
     * as a quotient and L'Hospital doesn't directly apply. */
    if (free_of(den, ctx->x)) {
        expr_free(num); expr_free(den);
        return NULL;
    }

    int64_t last_leaves = leaf_count(num) + leaf_count(den);
    int grown = 0;

    Expr* result = NULL;
    for (int iter = 0; iter < LIMIT_LH_MAX_ITERATIONS; iter++) {
        Expr* n_at = subst_eval(num, ctx->x, ctx->point);
        Expr* d_at = subst_eval(den, ctx->x, ctx->point);
        /* After a differentiation, an oscillating factor evaluated at an
         * infinity (Cos[Infinity] = Interval[{-1, 1}]) is no value: f'/g'
         * then has no limit, and L'Hospital's rule, a sufficient condition
         * only, says nothing about f/g (x/(x + Sin[x]) at Infinity read
         * Interval[{1/2, Infinity}]; it is 1).  Before any differentiation
         * the substituted quotient is f's own range enclosure (1/(2 + Sin[x])
         * -> Interval[{1/3, 1}]), the bounded-oscillation answer. */
        if (iter > 0 &&
            (contains_head_symbol(n_at, SYM_Interval) || contains_head_symbol(d_at, SYM_Interval))) {
            expr_free(n_at); expr_free(d_at);
            break;
        }
        bool n_zero = is_lit_zero(n_at);
        bool d_zero = is_lit_zero(d_at);
        /* Infinity^2, 3*Infinity etc. all count as "diverging to infinity"
         * for the purposes of classifying this as an inf/inf indeterminate
         * form -- sign / scaling doesn't matter here since we're about to
         * differentiate. */
        bool n_inf  = is_divergent(n_at) && !n_zero;
        bool d_inf  = is_divergent(d_at) && !d_zero;

        if (!n_zero && !d_zero && !n_inf && !d_inf) {
            /* Quotient determinate (and clean); compute and return. */
            result = simp(mk_fn2("Divide", expr_copy(n_at), expr_copy(d_at)));
            expr_free(n_at); expr_free(d_at);
            break;
        }

        /* The rule also holds when only |g| -> oo, whatever f does, provided
         * g is real and eventually monotone (g' != 0): an exp-log g with no
         * oscillating head is (Hardy field).  That is the case the
         * numerator's substituted value cannot classify:
         * Log[Abs[c]^n/n]/n at Infinity. */
        bool g_only = d_inf && !n_zero && !n_inf && !(ctx->dir == LIMIT_DIR_IMAGINARY ||
                      ctx->dir == LIMIT_DIR_COMPLEX) && lim_exp_log_real(den, ctx->x) &&
                      !expr_is_numeric_quantity(n_at);
        if (!((n_zero && d_zero) || (n_inf && d_inf) || g_only)) {
            /* 0/finite or finite/0 -- not L'Hospital territory. */
            expr_free(n_at); expr_free(d_at);
            break;
        }
        expr_free(n_at); expr_free(d_at);

        /* Differentiate both. */
        Expr* dn = simp(mk_fn2("D", num, expr_copy(ctx->x)));
        Expr* dd = simp(mk_fn2("D", den, expr_copy(ctx->x)));
        num = dn;
        den = dd;
        /* A constant derivative of g leaves f' alone, often unsimplified
         * (n (-(c^n/n^2) + c^n Log[c]/n)/c^n); substitution would read the
         * husk c^Infinity.  Its limit is a plain sub-limit. */
        if (free_of(den, ctx->x) && !is_lit_zero(den)) {
            Expr* q = simp(mk_fn1("Together", mk_fn2("Divide", expr_copy(num), expr_copy(den))));
            LimitCtx sub = *ctx; sub.depth += 1; sub.method = LIMIT_M_AUTOMATIC;
            result = compute_limit(q, &sub);
            expr_free(q);
            if (result && (expr_contains(result, ctx->x) ||
                           contains_head_symbol(result, SYM_Interval))) {
                expr_free(result); result = NULL;
            }
            break;
        }

        int64_t leaves = leaf_count(num) + leaf_count(den);
        if (leaves > last_leaves) {
            grown++;
            if (grown >= LIMIT_LH_MAX_GROWTH) break;
        } else {
            grown = 0;
        }
        last_leaves = leaves;
    }

    expr_free(num);
    expr_free(den);
    return result;
}

/* Logarithmic reduction for exponential indeterminate forms
 *     f = f1^g1 * f2^g2 * ...    ->    Exp[Limit[Sum[g_i Log[f_i]]]]
 *
 * Fires whenever any Power factor in f has the limit variable in its
 * exponent (not just a bare Power at the top level -- that covered the
 * (1+a/x)^(bx) family but missed shapes like ((2+3x)/x)^x / 2^x where
 * the indeterminate behaviour comes from a *product* of Powers).
 *
 * We construct `log_expr = Sum[g_i Log[f_i]]` by walking the Times args,
 * reducing each Power[f_i, g_i] (or bare factor) to its log contribution.
 * Other factors are handled via a catch-all `Log[factor]` term -- the
 * evaluator usually simplifies these to closed form when they are free
 * of x.                                                                  */
static Expr* log_contribution(Expr* factor) {
    if (head_is(factor, SYM_Power) && factor->data.function.arg_count == 2) {
        /* Log[a^b] = b Log[a]. */
        return mk_times(expr_copy(factor->data.function.args[1]),
                        mk_fn1("Log", expr_copy(factor->data.function.args[0])));
    }
    return mk_fn1("Log", expr_copy(factor));
}

/* +1 / -1 for a numeric real of that sign, 0 for a numeric zero, 2 when
 * not a numeric real (symbolic, complex, unknown).  Consumes v. */
static int lim_numeric_sign(Expr* v) {
    if (!v) return 2;
    Expr* n = simp(mk_fn1("N", v));
    int r = 2;
    if (n && n->type == EXPR_INTEGER) r = n->data.integer > 0 ? 1 : n->data.integer < 0 ? -1 : 0;
    else if (n && n->type == EXPR_REAL) r = n->data.real > 0 ? 1 : n->data.real < 0 ? -1 : 0;
    if (n) expr_free(n);
    return r;
}

/* Post-process a log-limit into a finite/zero/Infinity answer.
 * Returns NULL when the value is ambiguous (ComplexInfinity, Indeterminate). */
static Expr* exp_of_limit(Expr* lim_log) {
    if (is_infinity_sym(lim_log))   return mk_sym("Infinity");
    if (is_neg_infinity(lim_log))   return mk_int(0);
    if (is_complex_infinity(lim_log) || is_indeterminate(lim_log)) return NULL;
    Expr* out = simp(mk_fn1("Exp", expr_copy(lim_log)));
    /* A divergent log-limit along any ray other than the real axis leaves
     * Exp[...] unfolded -- Limit[E^(I x)] would come back as the meaningless
     * `E^DirectedInfinity[I]` (E^(I x) has no limit; it spins on the unit
     * circle) and, worse, Limit[E^(I x)/x] would report it instead of 0.
     * Refuse any residual infinity rather than pass it off as determinate;
     * the oscillatory layer downstream handles these shapes properly. */
    if (is_divergent(out)) { expr_free(out); return NULL; }
    return out;
}

static Expr* layer5_log_reduction(Expr* f, LimitCtx* ctx) {
    if (!has_var_in_exponent(f, ctx->x)) return NULL;

    /* Only fire when f is a "pure power product": a top-level Power, or
     * a top-level Times whose factors are each a constant or a Power.
     * This keeps us away from expressions like (Cos[x]-1)/(Exp[x^2]-1)
     * where `has_var_in_exponent` is true only because of an Exp buried
     * inside a Plus. Log-reducing those shapes would split a determinate
     * 0/0 into two divergent Log terms and trigger infinite Series
     * escalation. */
    bool top_ok = false;
    if (head_is(f, SYM_Power) && f->data.function.arg_count == 2) {
        top_ok = true;
    } else if (head_is(f, SYM_Times)) {
        top_ok = true;
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            Expr* a = f->data.function.args[i];
            bool is_factor_power = (head_is(a, SYM_Power) &&
                                    a->data.function.arg_count == 2) ||
                                   expr_eq(a, ctx->x);   /* x = x^1 */
            if (!is_factor_power && !free_of(a, ctx->x)) { top_ok = false; break; }
        }
    }
    if (!top_ok) return NULL;

    /* Build log_expr = Sum[log_contribution(factor)]. If f itself is a
     * Power head we treat it as a single-factor product. */
    /* Only the x-dependent factors are log-reduced; the constant ones multiply
     * the result afterwards.  Folding a constant in as Log[c] loses its sign:
     * -E^E^x gave Log[-1] + E^x = I Pi + E^x, whose limit reads as Infinity,
     * so Limit[-E^E^x] was Infinity, and E^(-E^x) (through its exponent) too. */
    Expr* log_expr = NULL;
    Expr* cfac = mk_int(1);
    if (head_is(f, SYM_Times)) {
        log_expr = mk_int(0);
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            Expr* a = f->data.function.args[i];
            if (free_of(a, ctx->x)) { cfac = mk_times(cfac, expr_copy(a)); continue; }
            /* A factor with no x in its exponent (x, x^3) may be eventually
             * negative: Log[x] at x -> -Infinity is Log[-x] + I Pi, whose I Pi
             * the log-limit (Infinity) drops, so Limit[x E^-x, x -> -Infinity]
             * was Infinity, not -Infinity.  Its sign is read off its own limit
             * and moved into the constant; -a is then eventually positive. */
            bool var_exp = head_is(a, SYM_Power) && a->data.function.arg_count == 2 &&
                           !free_of(a->data.function.args[1], ctx->x);
            if (!var_exp) {
                LimitCtx sa = *ctx; sa.depth += 1;
                Expr* la = compute_limit(a, &sa);
                bool neg = la && !expr_contains(la, ctx->x) &&
                           (is_neg_infinity(la) || lim_numeric_sign(expr_copy(la)) == -1);
                if (la) expr_free(la);
                if (neg) {
                    cfac = mk_times(cfac, mk_int(-1));
                    Expr* na = simp(mk_times(mk_int(-1), expr_copy(a)));
                    log_expr = mk_fn2("Plus", log_expr, mk_fn1("Log", na));
                    continue;
                }
            }
            log_expr = mk_fn2("Plus", log_expr, log_contribution(a));
        }
    } else {
        log_expr = log_contribution(f);
    }
    cfac = simp(cfac);
    Expr* log_s = simp(log_expr);

    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* lim_log = compute_limit(log_s, &sub);

    if (!lim_log) { expr_free(log_s); expr_free(cfac); return NULL; }
    if (expr_contains(lim_log, ctx->x)) {
        expr_free(lim_log); expr_free(log_s); expr_free(cfac); return NULL;
    }

    /* The log tends to an infinity off the real axis, in direction d: the
     * modulus E^Re[log] goes to Infinity (Re d > 0) or 0 (Re d < 0) while
     * the phase turns, so f tends to ComplexInfinity or 0.  (-2)^t at
     * Infinity has log t (Log[2] + I Pi), and the Exp of that infinity is
     * no value, so the limit was left unevaluated.  A purely imaginary
     * direction is decided only when Re[log] itself converges: the modulus
     * then settles while the phase winds without bound, and no limit
     * exists -- (-1)^t, I^t at Infinity. */
    if (is_directed_infinity(lim_log)) {
        Expr* d = infinity_direction(lim_log);
        int rs = d ? lim_numeric_sign(simp(mk_fn1("Re", d))) : 2;
        Expr* verdict = NULL;
        if (rs == 1) verdict = mk_sym("ComplexInfinity");
        else if (rs == -1) verdict = mk_int(0);
        else if (rs == 0 && !dp_has_param(log_s, ctx->x)) {
            /* Purely imaginary: the modulus E^Re[log] decides alone when
             * Re[log] diverges (x (-1)^x -> ComplexInfinity, (-1)^x/x -> 0). */
            Expr* re = simp(mk_fn2("Refine",
                                   mk_fn1("ComplexExpand", mk_fn1("Re", expr_copy(log_s))),
                                   mk_fn2("Element", expr_copy(ctx->x), mk_sym("Reals"))));
            Expr* lre = compute_limit(re, &sub);
            expr_free(re);
            if (lre && !expr_contains(lre, ctx->x)) {
                if (is_infinity_sym(lre)) verdict = mk_sym("ComplexInfinity");
                else if (is_neg_infinity(lre)) verdict = mk_int(0);
                else if (!is_divergent(lre)) verdict = mk_sym("Indeterminate");
            }
            if (lre) expr_free(lre);
        }
        if (verdict) {
            expr_free(lim_log); expr_free(log_s); expr_free(cfac);
            return verdict;
        }
    }
    expr_free(log_s);

    Expr* out = exp_of_limit(lim_log);
    expr_free(lim_log);
    if (!out) { expr_free(cfac); return NULL; }
    /* An infinite result takes the constant's sign: Times leaves a symbolic
     * positive constant beside Infinity unfolded (Sqrt[2 Pi] Infinity from
     * Gamma[x]'s Stirling form), so ask Sign directly.  A constant of unknown
     * or complex sign gives up rather than guess a direction. */
    if (is_infinity_sym(out)) {
        Expr* sg = simp(mk_fn1("Sign", cfac));          /* consumes cfac */
        bool pos = sg->type == EXPR_INTEGER && sg->data.integer == 1;
        bool neg = sg->type == EXPR_INTEGER && sg->data.integer == -1;
        Expr* r = pos ? mk_sym("Infinity")
                : neg ? simp(mk_times(mk_int(-1), mk_sym("Infinity")))
                : NULL;
        expr_free(sg); expr_free(out);
        return r;
    }
    return simp(mk_times(cfac, out));
}

/* ---------------------------------------------------------------------- */
/* Layer 6 -- Bound analysis (Interval returns)                            */
/*                                                                         */
/* We cover one concrete case for now: a bounded head (Sin, Cos) of an    */
/* expression that diverges in the limit -- e.g. Sin[1/x] at x=0. This     */
/* is the main shape exercised by the test suite.                          */
/* ---------------------------------------------------------------------- */
static Expr* layer6_bounded(Expr* f, LimitCtx* ctx) {
    if (!head_is(f, SYM_Sin) && !head_is(f, SYM_Cos)) return NULL;
    if (f->data.function.arg_count != 1) return NULL;

    /* Check that the inner argument has no limit at this point (diverges).
     * The simplest positive check: inner argument has ComplexInfinity or
     * Infinity-like behaviour, or we failed to compute a limit on it. */
    Expr* inner = f->data.function.args[0];
    if (free_of(inner, ctx->x)) return NULL; /* handled elsewhere */

    /* An unbounded-oscillation at the limit point does not converge. The
     * earlier Interval[{-1,1}] return was useful as a bound but it wasn't
     * a *limit* -- Mathematica returns Indeterminate in these shapes
     * (Sin[1/x] at 0, Sin[x] at Infinity). Match that behaviour: the caller
     * only reaches this layer after the squeeze / substitution / Series
     * paths have already failed, so we know the oscillation is real. */
    return mk_sym("Indeterminate");
}

/* Recursively true iff any node of `e` is a function application whose head is
 * the interned symbol `head_sym`. Used to decide whether `head[Infinity]`
 * actually reduced (head gone) or stayed unevaluated. */
static bool contains_head_symbol(Expr* e, const char* head_sym) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == head_sym) return true;
    if (contains_head_symbol(e->data.function.head, head_sym)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_head_symbol(e->data.function.args[i], head_sym)) return true;
    return false;
}

/* ---------------------------------------------------------------------- */
/* Layer -- f[g(x)] at +/-Infinity via the head's own value at Infinity     */
/*                                                                         */
/* Generalises the old ArcTan/ArcCot special case. For a single-argument   */
/* f[inner] whose inner argument diverges to +/-Infinity, apply f to that   */
/* infinite limit and let the builtin fold it:                             */
/*     Erf[Infinity] = 1,   Tanh[Infinity] = 1,   ArcTan[Infinity] = Pi/2,  */
/*     Exp[Infinity] = Infinity,   Gamma[Infinity] = Infinity,   ...        */
/* This is exact for every f that self-evaluates at Infinity -- precisely   */
/* the functions that have a well-defined value there. Series cannot see    */
/* through such heads at an infinite inner argument, so we intercept early. */
/* Oscillatory heads (Sin, Cos) leave f[Infinity] unevaluated, so the       */
/* residual-head guard rejects them and we fall through to the bounded/     */
/* Interval layers (which return Indeterminate). Restricting to +/-Infinity  */
/* (not ComplexInfinity) avoids direction-ambiguous folds.                  */
/* ---------------------------------------------------------------------- */
/* Heads with a branch cut running along the real axis out to +/-Infinity
 * whose two boundary values there are FINITE and differ: approached from
 * above the cut and from below it the head tends to different constants,
 *     Ei(-oo +/- I 0) = +/- I Pi,   Ci(-oo +/- I 0) = +/- I Pi,
 *     ArcTanh(+/-oo + I 0) - ArcTanh(+/-oo - I 0) = I Pi.
 * Folding head[Limit[g]] is sound for them only when g is real: the finite
 * imaginary part of g (t - I, Log[x] + 7 I/3) is exactly what picks the side,
 * and Limit[g] = -Infinity has already discarded it. Heads whose cut values
 * diverge there (Log, Sqrt, ExpIntegralE, Gamma[a, z]) fold to the same
 * infinite answer from either side and need no guard. */
bool limit_head_has_finite_cut_at_infinity(const char* hn) {
    return hn == SYM_ExpIntegralEi || hn == SYM_CosIntegral ||
           hn == SYM_ArcTanh;
}

/* True unless g is provably real for real x (Im[g] refines to 0 under
 * Element[x, Reals] and the ambient $Assumptions). */
static bool lim_arg_maybe_nonreal(const Expr* g, const Expr* x) {
    Expr* assum = mk_fn2("And",
        mk_fn2("Element", expr_copy((Expr*)x), mk_sym("Reals")),
        mk_sym("$Assumptions"));
    Expr* im = simp(mk_fn2("Refine", mk_fn1("Im", expr_copy((Expr*)g)), assum));
    bool nonreal = !is_lit_zero(im);
    expr_free(im);
    return nonreal;
}

static Expr* layer_compose_at_infinity(Expr* f, LimitCtx* ctx) {
    if (f->type != EXPR_FUNCTION || f->data.function.arg_count != 1) return NULL;
    Expr* head = f->data.function.head;
    if (!head || head->type != EXPR_SYMBOL) return NULL;
    Expr* inner = f->data.function.args[0];
    if (free_of(inner, ctx->x)) return NULL;

    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* lim_inner = compute_limit(inner, &sub);
    if (!lim_inner) return NULL;
    if (expr_contains(lim_inner, ctx->x)) { expr_free(lim_inner); return NULL; }

    bool inner_real_inf = is_infinity_sym(lim_inner) || is_neg_infinity(lim_inner);
    /* A cut head at a real infinity reached by a non-real argument: the side
     * of the cut is in the discarded imaginary part (see
     * limit_head_has_finite_cut_at_infinity). Leave it to the Gruntz layer, whose
     * Ei expansion carries the connection constant I Pi Sign[Im g]. */
    if (inner_real_inf && limit_head_has_finite_cut_at_infinity(head->data.symbol.name) &&
        lim_arg_maybe_nonreal(inner, ctx->x)) {
        expr_free(lim_inner);
        return NULL;
    }
    /* A directionless (ComplexInfinity) or directed (DirectedInfinity[d])
     * inner limit is also foldable when the head has a definite value there,
     * e.g. ArcTan[DirectedInfinity[I Sqrt[2]]] = Pi/2. */
    bool inner_dir_inf = is_complex_infinity(lim_inner) || is_directed_infinity(lim_inner);
    if (!inner_real_inf && !inner_dir_inf) {
        expr_free(lim_inner);
        return NULL;
    }

    /* Apply the head to the infinite inner limit and let the builtin evaluate
     * it. mk_fn1 adopts lim_inner (via expr_new_function). */
    Expr* val = simp(mk_fn1(head->data.symbol.name, lim_inner));

    /* Accept only when the head actually resolved (no residual head[...] and no
     * pending x). Rejects Sin[Infinity], Cos[Infinity], ... that stay symbolic. */
    bool resolved = val && !contains_head_symbol(val, head->data.symbol.name) &&
                    !expr_contains(val, ctx->x);
    /* Sin[Infinity] = Interval[{-1, 1}] is the oscillation's envelope, not a
     * limit: leave it to the bounded/Interval layers (which say Indeterminate). */
    if (resolved && head_is(val, SYM_Interval)) resolved = false;
    /* For a directionless / complex inner infinity, additionally require an
     * unambiguous value: reject Indeterminate and any residual infinity
     * (ArcTan[ComplexInfinity] = Indeterminate must NOT be accepted as a
     * limit). A clean finite value or a real signed Infinity is genuine. */
    if (resolved && inner_dir_inf &&
        (is_indeterminate(val) || is_complex_infinity(val) ||
         is_directed_infinity(val))) {
        resolved = false;
    }
    if (resolved) return val;
    expr_free(val);
    return NULL;
}

/* ---------------------------------------------------------------------- */
/* Layer -- Bounded envelope (squeeze theorem)                             */
/*                                                                         */
/* Try to show |f| -> 0 by bounding |f| pointwise with an expression       */
/* whose limit is easier to compute. Fires when f actually contains a      */
/* bounded oscillatory head; otherwise no value is added over the other    */
/* layers. Returns 0 on success, NULL otherwise. This gives us the         */
/* Sin[h(x)]/p(x), (1 +/- Cos[x])/x, x Sin[x]/(5 + x^2) family at infinity */
/* as well as x^2 Sin[1/x] at 0.                                           */
/* ---------------------------------------------------------------------- */
/* ---------------------------------------------------------------------- */
/* Bounded base raised to a divergent positive power                       */
/*                                                                         */
/* Handles f = base^exp where `base` carries a bounded oscillatory head    */
/* (Sin/Cos/Tanh/ArcTan/ArcCot) and exp -> +Infinity at the limit point.   */
/* For real exp, |base^exp| = |base|^exp, and because exp is eventually     */
/* positive the magnitude is bounded above by B^exp, with B the *constant*  */
/* magnitude bound of the base. When B^exp -> 0 the squeeze forces f -> 0   */
/* (the value is complex where base < 0, but its magnitude still vanishes,  */
/* so the two-sided complex limit is 0). Unlike the general envelope this   */
/* uses no bare-variable magnitude reasoning, so it is valid at a finite    */
/* point as well as at Infinity.                                            */
/* Example: (Sin[1/x]/2)^(1/x^2) at x -> 0  =>  <= (1/2)^(1/x^2) -> 0.      */
/* ---------------------------------------------------------------------- */
/* True iff `e` is a concrete real number in [0, 1). Symbolic values fail
 * the comparison (stay unevaluated, not True), so only comparable literals
 * -- Integer, Real, Rational -- can satisfy it. */
static bool lit_in_unit_interval(Expr* e) {
    if (!e) return false;
    Expr* lo = simp(mk_fn2("GreaterEqual", expr_copy(e), mk_int(0)));
    Expr* hi = simp(mk_fn2("Less",         expr_copy(e), mk_int(1)));
    bool ok = is_sym(lo, "True") && is_sym(hi, "True");
    expr_free(lo); expr_free(hi);
    return ok;
}

/* True iff `e` is a concrete real number strictly greater than 1. */
static bool lit_gt_one(Expr* e) {
    if (!e) return false;
    Expr* hi = simp(mk_fn2("Greater", expr_copy(e), mk_int(1)));
    bool ok = is_sym(hi, "True");
    expr_free(hi);
    return ok;
}

static Expr* envelope_bounded_power(Expr* f, LimitCtx* ctx) {
    if (!head_is(f, SYM_Power) || f->data.function.arg_count != 2) return NULL;
    Expr* base = f->data.function.args[0];
    Expr* exp  = f->data.function.args[1];

    /* The base must be the oscillatory factor; the exponent must vary. */
    if (!contains_bounded_head(base)) return NULL;
    if (free_of(exp, ctx->x)) return NULL;

    /* Require exp -> +Infinity. This makes exp eventually positive (so the
     * squeeze direction is fixed): B^exp -> 0 forces base^exp -> 0, and a
     * base bounded below by a constant > 1 forces base^exp -> Infinity. A
     * -Infinity or finite exponent limit is rejected: the inequalities flip
     * and neither conclusion holds. */
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* lim_exp = compute_limit(exp, &sub);
    if (!lim_exp) return NULL;
    bool pos_inf = is_infinity_sym(lim_exp);
    expr_free(lim_exp);
    if (!pos_inf) return NULL;

    /* --- Upper-bound squeeze to 0 ---------------------------------------
     * B(x) >= |base(x)| pointwise (var_abs makes the bare-variable bound
     * sound at a finite point, e.g. |x Sin[1/x]/2| <= Abs[x]/2). When
     * Limit[B] = L with 0 <= L < 1 then eventually B < r < 1, so
     * |base^exp| = |base|^exp <= B^exp <= r^exp -> 0 (exp -> +Infinity).
     * The two-sided complex limit is then 0 (magnitude vanishes even where
     * base < 0). Firing on Limit[B] rather than Limit[B^exp] lets a
     * *shrinking* x-dependent bound (Limit[B] = 0) succeed, not just a
     * constant one. */
    Expr* B = magnitude_upper_bound(base, ctx->x, /*var_abs=*/true);
    if (B) {
        Expr* lim_B = compute_limit(B, &sub);
        expr_free(B);
        if (lim_B) {
            bool decays = lit_in_unit_interval(lim_B);
            expr_free(lim_B);
            if (decays) return mk_int(0);
        }
    }

    /* --- Lower-bound blow-up to Infinity --------------------------------
     * For base = c + g(x) with c an x-free real constant and g the bounded
     * oscillatory remainder, |base| >= |c| - U where U >= |g|. If
     * |c| - U -> L > 1 and c > 0, then base is eventually positive and
     * base >= L > 1, so base^exp -> +Infinity (exp -> +Infinity). */
    if (head_is(base, SYM_Plus)) {
        Expr* c    = mk_int(0);   /* sum of x-free terms   */
        Expr* rest = mk_int(0);   /* sum of x-bearing terms */
        for (size_t i = 0; i < base->data.function.arg_count; i++) {
            Expr* t = base->data.function.args[i];
            if (free_of(t, ctx->x))
                c    = mk_fn2("Plus", c,    expr_copy(t));
            else
                rest = mk_fn2("Plus", rest, expr_copy(t));
        }
        c = simp(c); rest = simp(rest);

        if (literal_sign(c) > 0) {
            Expr* U     = magnitude_upper_bound(rest, ctx->x, /*var_abs=*/true);
            Expr* lower = simp(mk_fn2("Plus", mk_fn1("Abs", expr_copy(c)),
                                              mk_neg(U)));
            Expr* lim_L = compute_limit(lower, &sub);
            expr_free(lower);
            bool blows_up = lim_L && lit_gt_one(lim_L);
            if (lim_L) expr_free(lim_L);
            if (blows_up) { expr_free(c); expr_free(rest); return mk_sym("Infinity"); }
        }
        expr_free(c); expr_free(rest);
    }

    return NULL;
}

/* ---------------------------------------------------------------------- */
/* Max/Min at +Infinity where one argument oscillates within a *constant*
 * magnitude bound and the other converges to (or diverges past) that bound,
 * so the definite argument wins: Max[Sin[x], 2] -> 2, Max[Sin[x], x] ->
 * Infinity, Min[Cos[x], -x] -> -Infinity. The mrv engine's resolve_maxmin
 * abstains here (bounded oscillation has no leading-term sign), so this
 * squeeze-style layer closes the gap. Only concludes when the ordering is
 * unambiguous; otherwise returns NULL (e.g. Min[Sin[x], 2] genuinely has no
 * limit -- the 2 never wins the Min, and Sin[x] oscillates). */
static Expr* layer_maxmin_bounded(Expr* f, LimitCtx* ctx) {
    if (!f || f->type != EXPR_FUNCTION) return NULL;
    bool is_max = head_is(f, SYM_Max);
    bool is_min = head_is(f, SYM_Min);
    if (!is_max && !is_min) return NULL;
    if (!is_infinity_sym(ctx->point)) return NULL;   /* +Infinity only */
    if (f->data.function.arg_count != 2) return NULL;

    for (int swap = 0; swap < 2; swap++) {
        Expr* dom = f->data.function.args[swap ? 1 : 0];  /* candidate winner */
        Expr* osc = f->data.function.args[swap ? 0 : 1];  /* bounded arg      */
        /* osc must have a finite, x-free magnitude bound M (|osc| <= M). */
        Expr* mb = magnitude_upper_bound(osc, ctx->x, /*var_abs=*/false);
        if (!mb || !free_of(mb, ctx->x) || contains_bounded_head(mb)) {
            if (mb) expr_free(mb);
            continue;
        }
        /* dom must have a definite limit L (finite constant or +/-Infinity). */
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* Ld = compute_limit(dom, &sub);
        if (!Ld || !free_of(Ld, ctx->x)) { if (Ld) expr_free(Ld); expr_free(mb); continue; }

        bool pos_inf = is_infinity_sym(Ld);
        bool neg_inf = is_neg_infinity(Ld);
        Expr* result = NULL;
        if (is_max) {
            /* dom wins Max if L = +oo, or L finite with L > M. */
            if (pos_inf) result = expr_copy(Ld);
            else if (!neg_inf) {
                Expr* diff = simp(mk_fn2("Plus", expr_copy(Ld), mk_neg(expr_copy(mb))));
                if (literal_sign(diff) > 0) result = expr_copy(Ld);
                expr_free(diff);
            }
        } else {
            /* dom wins Min if L = -oo, or L finite with L < -M. */
            if (neg_inf) result = expr_copy(Ld);
            else if (!pos_inf) {
                Expr* sum = simp(mk_fn2("Plus", expr_copy(Ld), expr_copy(mb)));
                if (literal_sign(sum) < 0) result = expr_copy(Ld);
                expr_free(sum);
            }
        }
        expr_free(mb); expr_free(Ld);
        if (result) return result;
    }
    return NULL;
}

/* ---------------------------------------------------------------------- */
static Expr* layer_bounded_envelope(Expr* f, LimitCtx* ctx) {
    if (!contains_bounded_head(f)) return NULL;

    /* Bounded base raised to a divergent positive power. Valid at finite
     * points too, so it runs before the +Infinity-only general squeeze. */
    Expr* bp = envelope_bounded_power(f, ctx);
    if (bp) return bp;

    /* General squeeze is +Infinity-only: magnitude_upper_bound returns `x`
     * (not Abs[x]) for the bare variable, which is only an actual upper
     * bound on |x| when x is positive. Negative-infinity limits must first
     * be transformed via x -> -y. */
    if (!is_infinity_sym(ctx->point)) return NULL;

    Expr* bound = magnitude_upper_bound(f, ctx->x, /*var_abs=*/false);
    if (!bound) return NULL;

    /* Guard: if the bound itself still mentions a bounded head, the
     * magnitude reduction failed to replace the oscillator by its constant
     * envelope -- it survived buried inside an Abs[Log[..]] / Abs[E^(..)]
     * default wrap. Recursing compute_limit on such a bound re-enters this
     * layer and re-wraps another Abs each level down to the depth cap (an
     * expensive simp per level), so bail: the squeeze cannot make progress.
     * This is what makes Limit[x Log[Sin[x]/2], x->Infinity] terminate,
     * and thereby unblocks the (Sin[x]/2)^x / (1+Sin[x]/x)^(x^2) families. */
    if (contains_bounded_head(bound)) { expr_free(bound); return NULL; }

    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* lim_bound = compute_limit(bound, &sub);
    expr_free(bound);
    if (!lim_bound) return NULL;

    bool zero = is_lit_zero(lim_bound);
    expr_free(lim_bound);
    if (zero) return mk_int(0);
    return NULL;
}

/* ---------------------------------------------------------------------- */
/* Layer -- Log / polynomial merge at infinity                             */
/*                                                                         */
/* Rewrites `Sum(Log[g_i]) + Sum(h_j)` into a single `Log[∏ g_i * ∏ Exp[h_j]]`  */
/* and re-computes the limit. Meant for shapes like `-x + Log[2 + E^x]` at  */
/* infinity, where the individual summands diverge but after Expand the    */
/* combined argument has a finite positive limit (here 1).                 */
/* ---------------------------------------------------------------------- */
static Expr* layer_log_merge(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point) && !is_neg_infinity(ctx->point)) return NULL;
    if (!head_is(f, SYM_Plus)) return NULL;
    /* Log[a] + Log[b] = Log[a b] and h = Log[E^h] hold only on the real
     * line: a non-real summand moves the sum by 2 Pi I k, and I Pi x +
     * Log[x] (the log of x (-1)^x, which tends to I Infinity) was merged
     * into Log[x E^(I Pi x)], whose limit is Infinity. */
    if (dp_has_complex(f)) return NULL;
    size_t n = f->data.function.arg_count;

    bool has_x_log = false;
    for (size_t i = 0; i < n; i++) {
        Expr* t = f->data.function.args[i];
        if (head_is(t, SYM_Log) && t->data.function.arg_count == 1 &&
            !free_of(t, ctx->x)) { has_x_log = true; break; }
    }
    if (!has_x_log) return NULL;

    Expr** factors = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        Expr* t = f->data.function.args[i];
        if (head_is(t, SYM_Log) && t->data.function.arg_count == 1) {
            factors[i] = expr_copy(t->data.function.args[0]);
        } else {
            factors[i] = mk_fn1("Exp", expr_copy(t));
        }
    }
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), factors, n);
    free(factors);
    Expr* prod_s = simp(prod);
    Expr* prod_expanded = simp(mk_fn1("Expand", prod_s));
    Expr* new_f = simp(mk_fn1("Log", prod_expanded));

    /* Require a structural change to avoid unbounded recursion. */
    if (expr_eq(new_f, f)) { expr_free(new_f); return NULL; }

    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(new_f, &sub);
    expr_free(new_f);
    return r;
}

/* ---------------------------------------------------------------------- */
/* Gruntz-lite: Log of a sum where one summand dominates                   */
/*                                                                         */
/* For `Log[a + b + ...]` at +Infinity where one summand dominates the    */
/* rest (strictly larger growth_exponent), rewrite as                      */
/*   Log[dom * (1 + rest/dom)] = Log[dom] + Log[1 + rest/dom]              */
/* and recurse. The `rest/dom` terms go to 0 so `Log[1 + small]` folds to  */
/* its Taylor series `small + ...`. Handles the iterated-log shapes that  */
/* the generic Series / L'Hospital layers can't peel.                     */
/* ---------------------------------------------------------------------- */
/* One-level rewrite of a Log[sum] at +Infinity with a unique dominant summand:
 *   Log[dom + rest] = Log[dom] + Log[1 + rest/dom].
 * The dominant summand is found either by the integer growth_exponent
 * classifier, or -- when that is inconclusive (a symbolic power x^a) -- by an
 * assumption-aware rule: a single summand Power[x, a] (or x) with
 * exponent_sign_ctx(a) > 0, with every other summand free of x. Returns the
 * rewritten expression (owned) or NULL; does NOT recurse. */
static Expr* log_sum_rewrite(Expr* logexpr, LimitCtx* ctx) {
    if (!head_is(logexpr, SYM_Log) || logexpr->data.function.arg_count != 1) return NULL;
    Expr* inner = logexpr->data.function.args[0];
    if (!head_is(inner, SYM_Plus)) return NULL;
    size_t n = inner->data.function.arg_count;
    if (n < 2) return NULL;

    int max_idx = -1;

    /* Integer growth classifier: a divergent summand whose exact exponent
     * beats every other summand's upper bound.  Choosing it by upper bounds
     * alone took (1 - x)/x^2 (bound 1) over 1 in Log[1 + (1 - x)/x^2], and
     * the split Log[(1 - x)/x^2] + Log[1 + x^2/(1 - x)] wraps by 2 Pi I (both
     * arguments negative): Limit[2 Log[1 + x + x^2] - 2 Log[1 - x + x^2],
     * x -> Infinity] was -20 I Pi. */
    max_idx = dominant_summand_index(inner, ctx->x);
    bool integer_dom = max_idx >= 0 &&
        growth_exponent_exact(inner->data.function.args[max_idx], ctx->x) > 0;

    if (!integer_dom) {
        /* Assumption-aware: a single positive-power summand x^a (a>0 known),
         * all other summands free of x. */
        max_idx = -1;
        if (!ctx->assume) return NULL;
        for (size_t i = 0; i < n; i++) {
            Expr* si = inner->data.function.args[i];
            Expr* aexp = NULL;
            if (expr_eq(si, ctx->x)) aexp = mk_int(1);
            else if (head_is(si, SYM_Power) && si->data.function.arg_count == 2 &&
                     expr_eq(si->data.function.args[0], ctx->x) &&
                     free_of(si->data.function.args[1], ctx->x))
                aexp = expr_copy(si->data.function.args[1]);
            if (aexp) {
                int ps = exponent_sign_ctx(aexp, ctx->assume);
                expr_free(aexp);
                if (ps > 0) {
                    if (max_idx >= 0) return NULL;   /* two positive powers: ambiguous */
                    max_idx = (int)i;
                }
            }
        }
        if (max_idx < 0) return NULL;
        for (size_t i = 0; i < n; i++) {
            if ((int)i == max_idx) continue;
            if (!free_of(inner->data.function.args[i], ctx->x)) return NULL;
        }
    }

    Expr* dom = expr_copy(inner->data.function.args[max_idx]);
    size_t rc = n - 1;
    Expr** rest_args = calloc(rc, sizeof(Expr*));
    size_t k = 0;
    for (size_t i = 0; i < n; i++) {
        if ((int)i == max_idx) continue;
        rest_args[k++] = expr_copy(inner->data.function.args[i]);
    }
    Expr* rest;
    if (rc == 1) { rest = rest_args[0]; free(rest_args); }
    else { rest = expr_new_function(mk_sym("Plus"), rest_args, rc); free(rest_args); }

    Expr* ratio = simp(mk_fn2("Times", rest,
                              mk_fn2("Power", expr_copy(dom), mk_int(-1))));
    Expr* log1p = mk_fn1("Log", mk_fn2("Plus", mk_int(1), ratio));
    Expr* log_dom = mk_fn1("Log", dom);
    return simp(mk_fn2("Plus", log_dom, log1p));
}

static Expr* layer_log_sum_gruntz(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* rewritten = log_sum_rewrite(f, ctx);
    if (!rewritten) return NULL;
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(rewritten, &sub);
    expr_free(rewritten);
    return r;
}

/* Higher-level Gruntz shortcut: when the OUTER expression is a quotient
 * and both numerator and denominator have top-level Log[sum] shapes at
 * +Infinity, running `layer_log_sum_gruntz` on each side and letting
 * the termwise layer pick up the asymptotic cancellation produces the
 * iterated-log limits. This is called from the top dispatcher before
 * the generic Series layer. */
/* Rewrite every Log[sum]-with-a-dominant-summand subterm of e via
 * log_sum_rewrite (not recursing into the rewritten form). Sets *changed. */
static Expr* rewrite_log_sums(Expr* e, LimitCtx* ctx, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy(e);
    if (head_is(e, SYM_Log) && e->data.function.arg_count == 1) {
        Expr* rw = log_sum_rewrite(e, ctx);
        if (rw) { *changed = true; return rw; }
        /* Log[g] with g a SUM that -> a finite nonzero constant -> Log[that
         * constant], so a buried Log[x^a + y^a] (a<0: -> Log[y^a]) folds and
         * Log[.]/Log[x] -> 0. Gated to a Plus argument: computing the inner
         * limit of a Power tower (Log[x^(...)]) here is both pointless and a
         * deep recursion that overflows the stack on log-tower inputs. */
        Expr* g = e->data.function.args[0];
        if (head_is(g, SYM_Plus) && expr_contains(g, ctx->x)) {
            LimitCtx sub = *ctx; sub.depth += 1;
            Expr* gc = expr_copy(g);
            Expr* lg = compute_limit(gc, &sub); expr_free(gc);
            if (lg && !is_divergent(lg) && !is_lit_zero(lg) &&
                !expr_contains(lg, ctx->x)) {
                Expr* logL = simp(mk_fn1("Log", lg));   /* consumes lg */
                /* Only fold when Log[L] != 0 (L != 1). When L == 1 the Log -> 0,
                 * and dropping it loses a sub-leading term that an enclosing
                 * factor can amplify (x Log[1 + c/x] -> c, not 0). */
                if (!is_lit_zero(logL)) { *changed = true; return logL; }
                expr_free(logL);
            } else if (lg) expr_free(lg);
        }
    }
    size_t n = e->data.function.arg_count;
    Expr* head = rewrite_log_sums(e->data.function.head, ctx, changed);
    Expr** args = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        args[i] = rewrite_log_sums(e->data.function.args[i], ctx, changed);
    Expr* r = expr_new_function(head, args, n);
    free(args);
    return r;
}

static Expr* layer_gruntz_iterated_log(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;

    /* Direct Log[sum]. */
    if (head_is(f, SYM_Log)) {
        Expr* r = layer_log_sum_gruntz(f, ctx);
        if (r) return r;
    }

    /* Subterm pass: rewrite Log[sum] subexpressions anywhere in f (reaches a
     * Log[x^a+1] buried in a quotient like Log[x^a+1]/Log[x]). Expand so the
     * Times * Plus distributes into a termwise-summable Plus, then recurse. */
    bool changed = false;
    Expr* rw = rewrite_log_sums(f, ctx, &changed);
    if (!changed) { expr_free(rw); return NULL; }
    Expr* ex = simp(mk_fn1("Expand", rw));
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(ex, &sub);
    expr_free(ex);
    return r;
}

/* ---------------------------------------------------------------------- */
/* Layer -- Log of an expression with a finite non-zero limit              */
/*                                                                         */
/* If f = Log[g] and Limit[g] is a finite value c, return Log[c]. The      */
/* evaluator will produce the correct value for any real c (including      */
/* -Infinity for c = 0). Refuses divergent inner limits, which are picked  */
/* up elsewhere.                                                           */
/* ---------------------------------------------------------------------- */
static Expr* layer_log_of_finite(Expr* f, LimitCtx* ctx) {
    if (!head_is(f, SYM_Log) || f->data.function.arg_count != 1) return NULL;
    Expr* g = f->data.function.args[0];
    if (free_of(g, ctx->x)) return NULL;

    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* lim_g = compute_limit(g, &sub);
    if (!lim_g) return NULL;
    if (is_divergent(lim_g) || expr_contains(lim_g, ctx->x)) {
        expr_free(lim_g); return NULL;
    }
    return simp(mk_fn1("Log", lim_g));
}

/* Upper bound on the growth exponent of `e` viewed as a function of x
 * as x -> Infinity. Returns 0 for constants and bounded heads
 * (Sin, Cos, Tanh, ArcTan, ArcCot of anything), 1 for x, and adds /
 * multiplies through Plus/Times/Power. Returns INT64_MAX to signal "I
 * don't know" -- the caller must then refuse. Used by the dominant-term
 * classifier for Plus at infinity: a term with strictly larger growth
 * than everything else drives the sum to its own limit. */
static int64_t growth_exponent_upper(Expr* e, Expr* x) {
    if (!e) return 0;
    if (free_of(e, x)) return 0;
    if (expr_eq(e, x)) return 1;
    if (e->type != EXPR_FUNCTION) return LIMIT_UNKNOWN_GROWTH;

    /* Bounded heads. */
    if (head_is(e, SYM_Sin) || head_is(e, SYM_Cos) || head_is(e, SYM_Tanh) ||
        head_is(e, SYM_ArcTan) || head_is(e, SYM_ArcCot)) {
        return 0;
    }

    if (head_is(e, SYM_Plus)) {
        int64_t m = 0;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            int64_t g = growth_exponent_upper(e->data.function.args[i], x);
            if (g == LIMIT_UNKNOWN_GROWTH) return LIMIT_UNKNOWN_GROWTH;
            if (g > m) m = g;
        }
        return m;
    }
    if (head_is(e, SYM_Times)) {
        int64_t total = 0;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            int64_t g = growth_exponent_upper(e->data.function.args[i], x);
            if (g == LIMIT_UNKNOWN_GROWTH) return LIMIT_UNKNOWN_GROWTH;
            total += g;
        }
        return total;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (p->type == EXPR_INTEGER && p->data.integer >= 0) {
            int64_t g = growth_exponent_upper(b, x);
            if (g == LIMIT_UNKNOWN_GROWTH) return LIMIT_UNKNOWN_GROWTH;
            return g * p->data.integer;
        }
        if (p->type == EXPR_INTEGER && p->data.integer < 0) {
            /* Negative-power term: treat as bounded (<= const) when the
             * base diverges. Conservative: if base is polynomial in x
             * with positive growth, then 1/base -> 0, safely < any
             * diverging term. */
            int64_t g = growth_exponent_upper(b, x);
            if (g > 0 && g != LIMIT_UNKNOWN_GROWTH) return 0;
        }
    }

    /* Log at infinity is sub-polynomial -- treat as 0 for ordering but
     * we don't know if it ever wins against a positive polynomial
     * degree. Conservative: return 0 so Log[x] alongside x is clearly
     * dominated by x. */
    if (head_is(e, SYM_Log) && e->data.function.arg_count == 1) {
        int64_t g = growth_exponent_upper(e->data.function.args[0], x);
        if (g > 0 && g != LIMIT_UNKNOWN_GROWTH) return 0;
    }

    return LIMIT_UNKNOWN_GROWTH;
}

/* The EXACT growth exponent d of `e` at +Infinity (|e| ~ c x^d, c != 0), or
 * LIMIT_UNKNOWN_GROWTH when it cannot be read off structurally.  Unlike
 * growth_exponent_upper this is also a LOWER bound, which is what choosing a
 * dominant summand needs: (1 - x)/x^2 has upper bound 1 (1/x^2 is bounded),
 * but its exact exponent is -1.  A sum is exact only when one summand has a
 * strictly larger exact exponent than every other summand's upper bound, so a
 * leading cancellation ((x + 1)^2 - x^2) is never misread. */
static int64_t growth_exponent_exact(Expr* e, Expr* x) {
    if (!e) return LIMIT_UNKNOWN_GROWTH;
    if (free_of(e, x)) return is_lit_zero(e) ? LIMIT_UNKNOWN_GROWTH : 0;
    if (expr_eq(e, x)) return 1;
    if (e->type != EXPR_FUNCTION) return LIMIT_UNKNOWN_GROWTH;
    if (head_is(e, SYM_Times)) {
        int64_t total = 0;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            int64_t g = growth_exponent_exact(e->data.function.args[i], x);
            if (g == LIMIT_UNKNOWN_GROWTH) return LIMIT_UNKNOWN_GROWTH;
            total += g;
        }
        return total;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER) {
        int64_t g = growth_exponent_exact(e->data.function.args[0], x);
        int64_t k = e->data.function.args[1]->data.integer;
        if (g == LIMIT_UNKNOWN_GROWTH || k > 4096 || k < -4096 ||
            g > 4096 || g < -4096)
            return LIMIT_UNKNOWN_GROWTH;
        return g * k;
    }
    if (head_is(e, SYM_Plus)) {
        int idx = dominant_summand_index(e, x);
        return idx < 0 ? LIMIT_UNKNOWN_GROWTH
                       : growth_exponent_exact(e->data.function.args[idx], x);
    }
    return LIMIT_UNKNOWN_GROWTH;
}

/* Index of the summand of the Plus `e` that strictly dominates the others at
 * +Infinity -- its exact growth exponent exceeds every other summand's upper
 * bound -- or -1.  Any exponent is admitted; callers that need a divergent
 * dominant check its exponent themselves. */
static int dominant_summand_index(Expr* e, Expr* x) {
    size_t n = e->data.function.arg_count;
    int best = -1;
    int64_t best_g = 0;
    for (size_t i = 0; i < n; i++) {
        int64_t g = growth_exponent_exact(e->data.function.args[i], x);
        if (g == LIMIT_UNKNOWN_GROWTH) continue;
        if (best < 0 || g > best_g) { best = (int)i; best_g = g; }
    }
    if (best < 0) return -1;
    for (size_t i = 0; i < n; i++) {
        if ((int)i == best) continue;
        int64_t u = growth_exponent_upper(e->data.function.args[i], x);
        if (u == LIMIT_UNKNOWN_GROWTH || u >= best_g) return -1;
    }
    return best;
}

/* True iff `e` is structurally bounded over the reals: every reachable
 * sub-expression's magnitude is dominated by a constant, via the family
 * |Sin|, |Cos|, |Tanh|, |ArcTan|, |ArcCot| <= const, products of
 * bounded things, sums of bounded things, constants. A non-exhaustive
 * but conservative check -- used by the dominant-term Plus layer to
 * allow a clean Infinity answer when one term diverges and the others
 * are merely bounded (not convergent). */
static bool is_structurally_bounded(Expr* e, Expr* x) {
    if (!e) return true;
    if (free_of(e, x)) return true;   /* constant in x */
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL ||
        e->type == EXPR_BIGINT || e->type == EXPR_STRING) return true;
    if (e->type == EXPR_SYMBOL) return !expr_eq(e, x);
    if (e->type != EXPR_FUNCTION) return false;

    /* Heads that are bounded regardless of argument. */
    if (head_is(e, SYM_Sin) || head_is(e, SYM_Cos) || head_is(e, SYM_Tanh) ||
        head_is(e, SYM_ArcTan) || head_is(e, SYM_ArcCot)) {
        return true;
    }

    /* Plus / Times of bounded things is bounded. */
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (!is_structurally_bounded(e->data.function.args[i], x)) return false;
        }
        return true;
    }
    /* Power[bounded, constant_non_negative_int]. */
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (p->type == EXPR_INTEGER && p->data.integer >= 0) {
            return is_structurally_bounded(b, x);
        }
    }
    return false;
}

/* ---------------------------------------------------------------------- */
/* Layer -- Term-wise sum at infinity                                      */
/*                                                                         */
/* For a Plus at ±Infinity, compute each term's limit.                     */
/*   - If every term has a finite limit, return the sum.                   */
/*   - If exactly one term has a +Infinity / -Infinity limit and the       */
/*     remaining terms are structurally bounded (Sin/Cos/Tanh/ArcTan       */
/*     applied to anything) or have finite limits, the dominant term       */
/*     wins: return its limit. This is the `x^2 + x Sin[x^2]` -> Infinity */
/*     and `x + Sin[x]` -> Infinity family.                                */
/*   - Otherwise refuse (NULL).                                            */
/* ---------------------------------------------------------------------- */
static Expr* layer_plus_termwise(Expr* f, LimitCtx* ctx) {
    if (!head_is(f, SYM_Plus)) return NULL;
    bool at_infinity = is_infinity_sym(ctx->point) || is_neg_infinity(ctx->point);
    size_t n = f->data.function.arg_count;
    if (n == 0) return NULL;

    /* First, try the growth-exponent dominant-term shortcut. If one
     * term has strictly larger growth than every other term and its
     * individual limit is +/- Infinity, return that -- every other
     * term is at most O(x^(lower)) which the dominant absorbs. This
     * reasoning is asymptotic, so it only applies at infinity. */
    if (at_infinity) {
    /* The dominant term's exponent must be exact (a lower bound too):
     * (1 + x^3)/(1 + x^2) has upper bound 3 but grows like x, so it does not
     * dominate -x^2. */
    int max_idx = dominant_summand_index(f, ctx->x);
    if (max_idx >= 0 &&
        growth_exponent_exact(f->data.function.args[max_idx], ctx->x) > 0) {
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* lim_dom = compute_limit(f->data.function.args[max_idx], &sub);
        if (lim_dom && (is_infinity_sym(lim_dom) || is_neg_infinity(lim_dom))) {
            return lim_dom;
        }
        if (lim_dom) expr_free(lim_dom);
    }
    } /* end at_infinity growth-exponent shortcut */

    Expr** terms = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) terms[i] = NULL;

    int dominant_count = 0;
    int dominant_idx = -1;
    Expr* dominant_lim = NULL;

    for (size_t i = 0; i < n; i++) {
        Expr* t = f->data.function.args[i];
        if (free_of(t, ctx->x)) {
            terms[i] = expr_copy(t);
            continue;
        }
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* lim_t = compute_limit(t, &sub);
        /* Three outcomes for the term: finite (keep), ±Infinity
         * (potential dominant), or bounded-but-unresolved (admissible
         * alongside a single dominant term). */
        bool is_pos_inf = lim_t && is_infinity_sym(lim_t);
        bool is_neg_inf = lim_t && is_neg_infinity(lim_t);
        bool is_signed_inf = is_pos_inf || is_neg_inf;
        bool ok_finite = lim_t && !is_divergent(lim_t) &&
                         !expr_contains(lim_t, ctx->x);
        if (is_signed_inf) {
            dominant_count++;
            dominant_idx = (int)i;
            if (dominant_lim) expr_free(dominant_lim);
            dominant_lim = lim_t;
            continue;
        }
        if (ok_finite) { terms[i] = lim_t; continue; }
        /* Unresolved or non-signed-infinity divergent. Accept as
         * structurally-bounded only if we have a dominant term elsewhere
         * -- we don't know the actual limit value, but its magnitude is
         * capped, so it doesn't change the dominant term's infinity. */
        if (lim_t) expr_free(lim_t);
        if (is_structurally_bounded(t, ctx->x)) {
            /* Placeholder only usable if a dominant term eventually
             * appears. Tag via a negative dominant_count signal. */
            terms[i] = mk_int(0);
            dominant_idx = -1000;  /* flag: saw a placeholder */
            continue;
        }
        /* Can't classify -> bail. */
        for (size_t j = 0; j < n; j++) if (terms[j]) expr_free(terms[j]);
        if (dominant_lim) expr_free(dominant_lim);
        free(terms);
        return NULL;
    }

    if (dominant_count == 1) {
        /* Dominant-term win: ignore the finite / bounded terms. */
        for (size_t j = 0; j < n; j++) if (terms[j]) expr_free(terms[j]);
        free(terms);
        (void)dominant_idx;
        return dominant_lim;
    }
    if (dominant_count > 1) {
        /* Two or more ±Infinity; we'd have to rank them. Not handled
         * here; let later layers try. */
        for (size_t j = 0; j < n; j++) if (terms[j]) expr_free(terms[j]);
        if (dominant_lim) expr_free(dominant_lim);
        free(terms);
        return NULL;
    }
    /* dominant_count == 0: normal termwise sum. But if we had a
     * bounded-unresolved placeholder and no dominant term actually
     * fired, the sum is not valid -- bail. */
    if (dominant_idx == -1000) {
        for (size_t j = 0; j < n; j++) if (terms[j]) expr_free(terms[j]);
        free(terms);
        return NULL;
    }
    /* dominant_count == 0 and no bounded placeholder: every term has a
     * finite limit. The limit of a sum equals the sum of the limits whenever
     * each summand converges -- valid at a finite point as well as at
     * infinity. Any summand that diverges (ComplexInfinity, an unresolved
     * oscillation, ...) has already caused a bail above, so a cancellation
     * shape like 1/x - Cot[x] never reaches here and is left to Series; only
     * genuinely convergent sums are folded. This closes branch-point
     * boundaries such as  -2 Sqrt[r]/(1+r) + 2 ArcTan[Sqrt[r]]  at r -> oo,
     * where each summand converges but Series cannot expand. */
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, n);
    free(terms);
    return simp(sum);
}

/* ---------------------------------------------------------------------- */
/* Layer -- Plus split: convergent terms + jointly-convergent remainder    */
/*                                                                         */
/* layer_plus_termwise fails when two-or-more summands each diverge, even   */
/* if their divergences cancel.  The archetype is the real log-part of a    */
/* rational-function antiderivative,                                        */
/*                                                                         */
/*     ... + a ArcTan[p] + a ArcTan[q]                                      */
/*         - b Log[1 - c x + x^2] + b Log[1 + c x + x^2]                    */
/*                                                                         */
/* at x -> +/-Infinity: the two ArcTan terms converge, but each Log term    */
/* individually -> +/-Infinity so termwise sees two dominant infinities and */
/* bails -- even though the Log pair together -> 0 (their ratio -> 1).      */
/*                                                                         */
/* The rescue rests on the identity                                        */
/*                                                                         */
/*     lim (A + B) = (lim A) + (lim B)   whenever  lim A  exists (finite),  */
/*                                                                         */
/* so it is always valid to (1) sum the summands whose INDIVIDUAL limit is  */
/* a finite value, then (2) take the limit of the leftover group as a       */
/* SINGLE sub-expression and add it.  The leftover group -- handed back to  */
/* compute_limit intact -- reaches layer_log_merge / Series, which cancel   */
/* the mutual divergences that no single term's limit exposes.  Requires at */
/* least one finite ("easy") summand, so the recursion runs on a strictly   */
/* smaller expression (termination), and at least one leftover summand.     */
/* ---------------------------------------------------------------------- */

/* A limit value is directly usable as a finite contribution iff it is a
 * concrete value free of the limit variable, not a divergence sentinel, and
 * not an Interval (an oscillation envelope has no single limit). */
static bool limit_value_is_finite(Expr* v, Expr* x) {
    return v && !is_divergent(v) && !expr_contains(v, x) &&
           !head_is(v, SYM_Interval);
}

static Expr* layer_plus_split_convergent(Expr* f, LimitCtx* ctx) {
    if (!head_is(f, SYM_Plus)) return NULL;
    size_t n = f->data.function.arg_count;
    if (n < 2) return NULL;

    Expr** easy = malloc(sizeof(Expr*) * n);   /* owned finite limits */
    Expr** hard = malloc(sizeof(Expr*) * n);   /* borrowed leftover terms */
    size_t ne = 0, nh = 0;

    for (size_t i = 0; i < n; i++) {
        Expr* t = f->data.function.args[i];
        if (free_of(t, ctx->x)) { easy[ne++] = expr_copy(t); continue; }
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* lim_t = compute_limit(t, &sub);
        if (limit_value_is_finite(lim_t, ctx->x)) {
            easy[ne++] = lim_t;                 /* finite -> peel off */
        } else {
            if (lim_t) expr_free(lim_t);
            hard[nh++] = t;                     /* borrowed leftover */
        }
    }

    /* Need >=1 finite term (recursion strictly shrinks) and a leftover. */
    if (ne == 0 || nh == 0) {
        for (size_t i = 0; i < ne; i++) expr_free(easy[i]);
        free(easy); free(hard);
        return NULL;
    }

    /* Limit of the leftover group, taken together so cancellations show. */
    Expr* sub_f;
    if (nh == 1) {
        sub_f = expr_copy(hard[0]);
    } else {
        Expr** ha = malloc(sizeof(Expr*) * nh);
        for (size_t i = 0; i < nh; i++) ha[i] = expr_copy(hard[i]);
        sub_f = expr_new_function(expr_new_symbol(SYM_Plus), ha, nh);
        free(ha);
    }
    free(hard);

    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* H = compute_limit(sub_f, &sub);
    expr_free(sub_f);

    if (!H || expr_contains(H, ctx->x)) {
        for (size_t i = 0; i < ne; i++) expr_free(easy[i]);
        free(easy);
        if (H) expr_free(H);
        return NULL;
    }

    /* (sum of finite limits) + H.  simp folds finite+finite, and
     * finite + (+/-Infinity) -> that infinity, so a genuinely divergent
     * leftover still surfaces correctly rather than being masked. */
    Expr** all = malloc(sizeof(Expr*) * (ne + 1));
    for (size_t i = 0; i < ne; i++) all[i] = easy[i];
    all[ne] = H;
    free(easy);
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), all, ne + 1);
    free(all);
    return simp(sum);
}

/* ---------------------------------------------------------------------- */
/* Layer -- Atom substitution for Power-in-x-exponent shapes               */
/*                                                                         */
/* Replaces a uniform Power[b, e(x)] subterm with a fresh symbol u, then   */
/* recurses on Limit[f_sub, u -> Limit[atom, x -> point]]. Works for       */
/* shapes like                                                             */
/*                                                                         */
/*     (-1 + 3^(2/x)) / (1 + 3^(2/x))     at x -> 0 one-sided              */
/*                                                                         */
/* where Series cannot expand around the essential singularity of the      */
/* inner Power, but the expression IS polynomial in the atom itself and   */
/* the atom has a clean one-sided limit (+Infinity for x -> 0+, 0 for     */
/* x -> 0-). The rational-function layer then closes out u -> Infinity.   */
/*                                                                         */
/* The atom must appear in every x-dependent position of f; if x survives */
/* outside the atom we can't reason about f by u alone. This is exactly    */
/* the condition that subst_eval(f, atom, u) leaves no x behind. We only  */
/* try when the original pipeline (Series + L'Hospital) has already       */
/* failed, so the extra cost is amortised over genuinely hard inputs.     */
/* ---------------------------------------------------------------------- */
static Expr* find_mrv_power(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* exp = e->data.function.args[1];
        /* Require the exponent to depend on x AND the base to NOT depend
         * on x; otherwise the "atom" is actually a moving target and the
         * substitution trick gives the wrong answer. */
        Expr* base = e->data.function.args[0];
        if (expr_contains(exp, x) && free_of(base, x)) return e;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* r = find_mrv_power(e->data.function.args[i], x);
        if (r) return r;
    }
    return NULL;
}

static Expr* layer_atom_substitute(Expr* f, LimitCtx* ctx) {
    /* Narrow gating: the trigger shape is a Power[constant, e(x)] where
     * e diverges at the point. If no such subtree already exists in f we
     * save an expensive Together call and bail immediately. */
    if (!find_mrv_power(f, ctx->x)) return NULL;

    /* Numeric literal limit points are the working scope. Symbolic points
     * (Limit[..., x -> a]) don't produce a clean "atom -> infinity" shape;
     * attempting Together here can also cost seconds on exponential
     * subexpressions like E^x - E^a. */
    if (!is_numeric_literal_point(ctx->point)) return NULL;

    /* Depth guard: Together on a recursively-substituted f can explode in
     * size. Keep this layer to the top few recursion levels. */
    if (ctx->depth > 3) return NULL;

    /* Need a Together-normalised view: the trigger shape (e.g.
     * (3^(1/x) - 3^(-1/x))/(3^(1/x) + 3^(-1/x))) only exposes a single
     * atom after Together factors out the shared 3^(-1/x) and collapses
     * to (-1 + 3^(2/x))/(1 + 3^(2/x)). */
    Expr* g = simp(mk_fn1("Together", expr_copy(f)));

    Expr* atom = find_mrv_power(g, ctx->x);
    if (!atom) { expr_free(g); return NULL; }

    /* Compute the atom's limit with the current direction. If the atom's
     * limit is divergent *or* the atom itself doesn't resolve, we can't
     * make progress by substituting (a dangling symbol with no value would
     * defeat the whole point). */
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* atom_copy = expr_copy(atom);   /* atom is borrowed from g */
    Expr* atom_lim = compute_limit(atom_copy, &sub);
    expr_free(atom_copy);
    if (!atom_lim) { expr_free(g); return NULL; }
    if (expr_contains(atom_lim, ctx->x)) { expr_free(atom_lim); expr_free(g); return NULL; }

    /* Substitute atom -> u. We want a symbol that cannot clash with any
     * user variable in f; the `$` prefix convention in Mathilda marks
     * system-local symbols. */
    Expr* u_sym = mk_sym("$LimitAtomU$");
    Expr* f_sub = subst_eval(g, atom, u_sym);
    expr_free(g);

    /* If x survives outside the atom, the atom trick is invalid. */
    if (expr_contains(f_sub, ctx->x)) {
        expr_free(f_sub); expr_free(u_sym); expr_free(atom_lim);
        return NULL;
    }

    /* Run the u-limit. Use TWOSIDED inside -- u takes a one-sided value
     * (e.g. Infinity or 0) driven by the direction on x, but once we're
     * asking for Limit in u the approach is along the real line of u
     * itself. */
    LimitCtx sub2 = { u_sym, atom_lim, LIMIT_DIR_TWOSIDED, ctx->depth, ctx->method, ctx->assume };
    Expr* result = compute_limit(f_sub, &sub2);
    expr_free(f_sub); expr_free(u_sym); expr_free(atom_lim);
    return result;
}

/* Collect the distinct non-constant symbols of `e` (variable leaves, never a
 * function head) into the growable array `*arr`. Known numeric constants
 * (E, Pi, EulerGamma, ...) are excluded so they are treated as real by
 * ComplexExpand. Used by free_symbol_list for layer_exp_decay_re. */
static void collect_vars(Expr* e, Expr*** arr, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (nm == SYM_Pi || nm == SYM_E || nm == SYM_EulerGamma ||
            nm == SYM_GoldenRatio || nm == SYM_Catalan || nm == SYM_Degree)
            return;
        for (size_t i = 0; i < *n; i++)
            if (expr_eq((*arr)[i], e)) return;   /* dedup */
        if (*n == *cap) {
            *cap = *cap ? *cap * 2 : 4;
            *arr = (Expr**)realloc(*arr, *cap * sizeof(Expr*));
        }
        (*arr)[(*n)++] = expr_copy(e);
        return;
    }
    if (e->type == EXPR_FUNCTION) {
        /* Skip the head (Times/Plus/Re/Complex/...); only operands are vars. */
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_vars(e->data.function.args[i], arr, n, cap);
    }
}

/* Build List[v1, v2, ...] of the distinct non-constant symbols of `e`. */
static Expr* free_symbol_list(Expr* e) {
    Expr** arr = NULL; size_t n = 0, cap = 0;
    collect_vars(e, &arr, &n, &cap);
    Expr* list = expr_new_function(mk_sym("List"), arr, n);
    free(arr);   /* expr_new_function copies the pointer array; it owns elements */
    return list;
}

/* Group D -- exponential decay governed by the real part of the rate.
 *
 * For f = E^(c x) with c free of the limit variable x and x -> +/-Infinity, the
 * magnitude is |E^(c x)| = E^(Re[c] x), so the limit is 0 exactly when
 * Re[c] * (direction of x) < 0. This closes the parametric shapes
 *   Limit[E^(-w t), t -> Infinity, Re[w] > 0] = 0
 *   Limit[E^(I w t), t -> Infinity, Im[w] > 0] = 0
 * uniformly: forming Re[c] with the rate's free symbols declared complex
 * (ComplexExpand) turns -w into -Re[w] and I w into -Im[w], which the existing
 * literal_sign_ctx oracle signs because the assumption fact Re[w] > 0 / Im[w] > 0
 * is matched structurally. Assumption-gated; returns NULL on any uncertainty
 * (unknown sign, nonlinear exponent, pure-imaginary rate), so the legacy path
 * is untouched. */
static Expr* layer_exp_decay_re(Expr* f, LimitCtx* ctx) {
    if (!ctx->assume) return NULL;

    int at_pos;                                  /* +1 at +Infinity, -1 at -Infinity */
    if (is_infinity_sym(ctx->point))      at_pos = +1;
    else if (is_neg_infinity(ctx->point)) at_pos = -1;
    else return NULL;

    if (!head_is(f, SYM_Power) || f->data.function.arg_count != 2) return NULL;
    Expr* base = f->data.function.args[0];
    if (!is_sym(base, "E")) return NULL;
    Expr* arg = f->data.function.args[1];

    /* rate c = slope = d(arg)/dx; free of x iff the exponent is linear in x (a
     * constant intercept is harmless -- it is a bounded factor Exp[intercept]). */
    Expr* c = simp(mk_fn2("D", expr_copy(arg), expr_copy(ctx->x)));
    if (!c || expr_contains(c, ctx->x)) { if (c) expr_free(c); return NULL; }

    /* s = sign of Re[c] via ComplexExpand[Re[c]] + literal_sign_ctx (reads the
     * complex-part facts Re[w]>0, Im[w]>0). */
    Expr* vars = free_symbol_list(c);
    Expr* re_c = simp(mk_fn2("ComplexExpand", mk_fn1("Re", expr_copy(c)), vars));
    int s = literal_sign_ctx(re_c, ctx->assume);
    expr_free(re_c);
    int s_adj = (at_pos < 0) ? -s : s;           /* at -Infinity, decay iff Re[c] > 0 */

    if (s_adj < 0) { expr_free(c); return mk_int(0); }   /* decay */
    if (s_adj > 0) {                                     /* growth */
        Expr* vars2 = free_symbol_list(c);
        Expr* im_c = simp(mk_fn2("ComplexExpand", mk_fn1("Im", expr_copy(c)), vars2));
        bool im_zero = (im_c && im_c->type == EXPR_INTEGER && im_c->data.integer == 0);
        expr_free(im_c);
        expr_free(c);
        /* Real rate -> E of a real argument diverging to +Infinity is +Infinity;
         * a nonzero imaginary part makes the phase spin -> ComplexInfinity. */
        return im_zero ? mk_sym("Infinity") : mk_sym("ComplexInfinity");
    }

    /* Undecided by the Re-part facts: a real rate whose sign is an ORDERING fact
     * (b > d) is caught by exponent_sign_ctx. Use it ONLY for a decay verdict
     * (-> 0, sound for any phase); growth needs the real/complex distinction
     * this path cannot make, so abstain and let the ordinary layers decide. */
    int sf = exponent_sign_ctx(c, ctx->assume);
    int sf_adj = (at_pos < 0) ? -sf : sf;
    expr_free(c);
    return (sf_adj < 0) ? mk_int(0) : NULL;
}

/* ---------------------------------------------------------------------- */
/* Group A -- dominant-factor products (assumption-gated).                 */
/*                                                                         */
/* Three sound, shape-gated arms for a Times whose growth ordering the      */
/* assumptions pin. Each concludes 0 only when a proven ordering makes one  */
/* factor dominate; a genuinely indeterminate 0*Infinity is left to Gruntz. */
/* ---------------------------------------------------------------------- */

/* True iff every occurrence of x in e is as the argument of Log[x] -- i.e. e
 * is a poly-logarithmic factor (products/powers of Log[x] and x-free consts).
 * Detected by substituting Log[x] -> dummy and checking x is then gone. */
static bool only_via_log(Expr* e, Expr* x) {
    Expr* L    = mk_sym("$DP_Log$");
    Expr* logx = mk_fn1("Log", expr_copy(x));
    Expr* s    = subst_eval(e, logx, L);
    bool ok = s && !expr_contains(s, x);
    if (s) expr_free(s);
    expr_free(logx); expr_free(L);
    return ok;
}

/* True iff x occurs in e only polynomially: x, Power[x, m] (m free of x), an
 * x-free constant, or a Times of those. Such a factor is beaten by any
 * exponential decay. */
static bool only_poly_in_x(Expr* e, Expr* x) {
    if (free_of(e, x)) return true;
    if (expr_eq(e, x)) return true;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2)
        return expr_eq(e->data.function.args[0], x) &&
               free_of(e->data.function.args[1], x);
    if (head_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!only_poly_in_x(e->data.function.args[i], x)) return false;
        return true;
    }
    return false;
}

/* Arm 2 (#3, #4): x^p * (poly-log in x) * const -> 0. A power whose sign is
 * pinned so x^p -> 0 (p > 0 at 0+, p < 0 at +Infinity) beats any power of
 * Log[x]: |x^p| |Log x|^k -> 0. Only at 0+ (FromAbove) or +Infinity, where the
 * factors are real. */
static Expr* dp_power_beats_log(Expr* f, LimitCtx* ctx) {
    bool at0   = is_lit_zero(ctx->point) && ctx->dir == LIMIT_DIR_FROMABOVE;
    bool atinf = is_infinity_sym(ctx->point);
    if (!at0 && !atinf) return NULL;

    Expr* pexp = NULL;          /* net exponent of x (owned) */
    bool have_log = false;
    for (size_t i = 0; i < f->data.function.arg_count; i++) {
        Expr* fi = f->data.function.args[i];
        if (expr_eq(fi, ctx->x)) {
            pexp = pexp ? simp(mk_fn2("Plus", pexp, mk_int(1))) : mk_int(1);
        } else if (head_is(fi, SYM_Power) && fi->data.function.arg_count == 2 &&
                   expr_eq(fi->data.function.args[0], ctx->x) &&
                   free_of(fi->data.function.args[1], ctx->x)) {
            Expr* e = expr_copy(fi->data.function.args[1]);
            pexp = pexp ? simp(mk_fn2("Plus", pexp, e)) : e;
        } else if (free_of(fi, ctx->x)) {
            /* x-free constant: harmless */
        } else if (only_via_log(fi, ctx->x)) {
            have_log = true;
        } else {
            if (pexp) expr_free(pexp);
            return NULL;        /* some other x-dependence: not this shape */
        }
    }
    if (!pexp) return NULL;
    if (!have_log) { expr_free(pexp); return NULL; }   /* pure power: handled elsewhere */
    int ps = exponent_sign_ctx(pexp, ctx->assume);
    expr_free(pexp);
    bool vanish = (at0 && ps > 0) || (atinf && ps < 0);
    return vanish ? mk_int(0) : NULL;
}

/* Arm 3 (#40): (polynomial in x) * a^x -> 0 when the exponential part decays.
 * Exponential decay beats any polynomial, so x^m E^(c x) -> 0 whenever the
 * E^(c x) part -> 0. Abstains if a companion factor is neither polynomial nor
 * an exponential (a second transcendental shape is Gruntz territory). */
static Expr* dp_exp_beats_poly(Expr* f, LimitCtx* ctx) {
    if (!(is_infinity_sym(ctx->point) || is_neg_infinity(ctx->point))) return NULL;

    Expr* expprod = NULL;       /* product of exponential factors (owned) */
    for (size_t i = 0; i < f->data.function.arg_count; i++) {
        Expr* fi = f->data.function.args[i];
        bool is_exp = head_is(fi, SYM_Power) && fi->data.function.arg_count == 2 &&
                      free_of(fi->data.function.args[0], ctx->x) &&
                      !free_of(fi->data.function.args[1], ctx->x);
        if (is_exp) {
            expprod = expprod ? mk_times(expprod, expr_copy(fi)) : expr_copy(fi);
        } else if (only_poly_in_x(fi, ctx->x)) {
            /* polynomial companion: dominated by the decay */
        } else {
            if (expprod) expr_free(expprod);
            return NULL;
        }
    }
    if (!expprod) return NULL;
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* le = compute_limit(expprod, &sub);
    expr_free(expprod);
    bool decays = le && is_lit_zero(le);
    if (le) expr_free(le);
    return decays ? mk_int(0) : NULL;
}

/* A factor that is bounded by a constant for ALL x (so a vanishing co-factor
 * squeezes the product to 0): an x-free constant, or a globally bounded call
 * (Sin, Cos, Tanh, ArcTan, ArcCot of any argument). Deliberately narrow and
 * SOUND -- unlike magnitude_upper_bound, which is a lower bound for negative
 * powers and would wrongly call (x^b-1)^(-1) bounded. */
static bool is_globally_bounded_factor(Expr* fi, Expr* x) {
    if (free_of(fi, x)) return true;
    return head_is(fi, SYM_Sin) || head_is(fi, SYM_Cos) ||
           head_is(fi, SYM_Tanh) || head_is(fi, SYM_ArcTan) ||
           head_is(fi, SYM_ArcCot);
}

/* Arm 1 (#23): vanishing * bounded -> 0 by the squeeze. Requires at least one
 * factor whose limit is a literal 0, and every other factor to be globally
 * bounded (constant or a bounded oscillation like Sin[1/x]). */
static Expr* dp_vanishing_times_bounded(Expr* f, LimitCtx* ctx) {
    int n_vanish = 0;
    for (size_t i = 0; i < f->data.function.arg_count; i++) {
        Expr* fi = f->data.function.args[i];
        Expr* fic = expr_copy(fi);
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* li = compute_limit(fic, &sub);
        expr_free(fic);
        bool vanish = li && is_lit_zero(li);
        if (li) expr_free(li);
        if (vanish) { n_vanish++; continue; }
        if (!is_globally_bounded_factor(fi, ctx->x)) return NULL;
    }
    return n_vanish >= 1 ? mk_int(0) : NULL;
}

/* Dispatcher: assumption-gated, Times-only; tries the three arms in order. */
static Expr* layer_dominant_product(Expr* f, LimitCtx* ctx) {
    if (!ctx->assume) return NULL;
    if (!head_is(f, SYM_Times)) return NULL;
    Expr* r;
    if ((r = dp_power_beats_log(f, ctx)))        return r;
    if ((r = dp_exp_beats_poly(f, ctx)))         return r;
    if ((r = dp_vanishing_times_bounded(f, ctx))) return r;
    return NULL;
}

/* ---------------------------------------------------------------------- */
/* Groups E & F -- special-function leading asymptotics (limit-layer        */
/* rewrites, NOT series hooks: the symbolic exponents x^a, x^(1-a),         */
/* (x/2)^a cannot live in a SeriesData, and a Gamma series hook would       */
/* reintroduce the documented tower hang). Each rewrites a special-function */
/* shape to its leading term (free of the special function) and recurses.   */
/* Dropping the sub-leading corrections is NOT sound by itself: where the   */
/* expression cancels the leading term (x^2 (Sqrt[Pi] x E^(x^2) Erfc[x] -1) */
/* -> -1/2, x (Gamma[x] E^x x^(1/2 - x)/Sqrt[2 Pi] - 1) -> 1/12) the        */
/* dropped correction IS the answer, and the truncated form read 0.  Every  */
/* rewrite therefore carries its remainder as c R, c a fresh symbol and R   */
/* the order of the first dropped term (sfa_finish): a limit that depends   */
/* on c depended on what was dropped, and the rewrite declines.             */
/* ---------------------------------------------------------------------- */

/* head is symbol `nm` with the given arg count (argc < 0: any). */
static bool head_name_is(Expr* e, const char* nm, int argc) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, nm) == 0 &&
           (argc < 0 || (int)e->data.function.arg_count == argc);
}

/* First subterm of `e` with head `nm`/`argc` that contains x. */
static Expr* find_fn_subterm(Expr* e, const char* nm, int argc, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (head_name_is(e, nm, argc) && expr_contains(e, x)) return e;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* r = find_fn_subterm(e->data.function.args[i], nm, argc, x);
        if (r) return r;
    }
    return NULL;
}

/* The fresh remainder symbol of the special-function rewrites. */
static Expr* sfa_remainder_symbol(void) { return mk_sym("Limit`sfaRemainder$"); }

/* Does `target` enter f only as a factor -- f a product of powers, with
 * exponents free of x, of target and of target-free factors?  Then
 * target ~ approx gives f ~ f[target -> approx] (the ratio tends to 1) and
 * the leading term alone is exact for the limit. */
static bool sfa_only_multiplicative(Expr* f, Expr* target, Expr* x) {
    if (expr_eq(f, target)) return true;
    if (!expr_contains(f, target)) return true;
    if (head_is(f, SYM_Times)) {
        for (size_t i = 0; i < f->data.function.arg_count; i++)
            if (!sfa_only_multiplicative(f->data.function.args[i], target, x)) return false;
        return true;
    }
    if (head_is(f, SYM_Power) && f->data.function.arg_count == 2)
        return free_of(f->data.function.args[1], x) &&
               sfa_only_multiplicative(f->data.function.args[0], target, x);
    return false;
}

/* Replace `target` in f by approx + c rem (c the remainder symbol; rem the
 * order of the first dropped term, NULL when approx is exact) and take the
 * limit.  The answer stands only if it is free of c: then the dropped part,
 * of order rem, cannot have contributed.  Where target is only a factor of f
 * the remainder cannot contribute and is not carried.  approx and rem are
 * consumed. */
static Expr* sfa_split_var_powers(Expr* e, Expr* x, int sign);

/* sfa_finish with split != 0: the substituted f is put through
 * sfa_split_var_powers (x of sign `split` near the point) and Expand before
 * its limit, so symbolic powers of c x combine with those of x. */
static Expr* sfa_finish_ex(Expr* f, LimitCtx* ctx, Expr* target, Expr* approx, Expr* rem,
                           int split) {
    if (rem && sfa_only_multiplicative(f, target, ctx->x)) { expr_free(rem); rem = NULL; }
    Expr* c = sfa_remainder_symbol();
    Expr* repl = rem ? simp(mk_fn2("Plus", approx, mk_fn2("Times", expr_copy(c), rem)))
                     : approx;
    Expr* f2 = subst_eval(f, target, repl);
    expr_free(repl);
    if (split && f2) {
        Expr* f3 = simp(mk_fn1("Expand", sfa_split_var_powers(f2, ctx->x, split)));
        expr_free(f2);
        f2 = f3;
    }
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(f2, &sub);
    expr_free(f2);
    if (r && (expr_contains(r, c) || is_indeterminate(r))) { expr_free(r); r = NULL; }
    expr_free(c);
    return r;
}

static Expr* sfa_finish(Expr* f, LimitCtx* ctx, Expr* target, Expr* approx, Expr* rem) {
    return sfa_finish_ex(f, ctx, target, approx, rem, 0);
}

/* The O-term of a Series result as a monomial: every SeriesData[v, x0, cs,
 * nmin, nmax, den] replaced by v^(nmax/den) (mono) or by 0, the remainder
 * being the difference -- so a multiplicative prefactor (E^(-y^2) of Erfc)
 * rides along and an additive growth head (LogGamma's (y - 1/2) Log[y])
 * cancels out.  Owned. */
static Expr* sfa_seriesdata_swap(Expr* e, bool mono) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy(e);
    if (head_is(e, SYM_SeriesData) && e->data.function.arg_count == 6) {
        if (!mono) return mk_int(0);
        Expr* v = e->data.function.args[0];
        return mk_fn2("Power", expr_copy(v),
                      mk_fn2("Times", expr_copy(e->data.function.args[4]),
                             mk_fn2("Power", expr_copy(e->data.function.args[5]), mk_int(-1))));
    }
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = sfa_seriesdata_swap(e->data.function.args[i], mono);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

static bool sfa_has_seriesdata(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_SeriesData)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sfa_has_seriesdata(e->data.function.args[i])) return true;
    return false;
}

/* The asymptotic expansion of `target` = H[..., z] (z its last argument,
 * z -> +Infinity) to order n, from Series at Infinity in a dummy y: *approx
 * the truncated sum and *rem its O-term monomial, both with y -> z.  False
 * (nothing set) when Series has no expansion there. */
static bool sfa_series_at_infinity(Expr* target, Expr* z, int64_t n,
                                   Expr** approx, Expr** rem) {
    size_t ac = target->data.function.arg_count;
    Expr* y = mk_sym("Limit`sfaY$");
    Expr** a = (Expr**)malloc(ac * sizeof(Expr*));
    for (size_t i = 0; i + 1 < ac; i++) a[i] = expr_copy(target->data.function.args[i]);
    a[ac - 1] = expr_copy(y);
    Expr* fy = expr_new_function(expr_copy(target->data.function.head), a, ac);
    free(a);
    Expr* spec = expr_new_function(mk_sym("List"),
        (Expr*[]){ expr_copy(y), mk_sym("Infinity"), mk_int(n) }, 3);
    Expr* S = simp(mk_fn2("Series", fy, spec));
    bool ok = S && sfa_has_seriesdata(S) && !head_is(S, SYM_Series);
    if (ok) {
        Expr* rule = mk_fn2("Rule", expr_copy(y), expr_copy(z));
        Expr* nm = simp(mk_fn1("Normal", expr_copy(S)));
        *approx = simp(mk_fn2("ReplaceAll", nm, expr_copy(rule)));
        Expr* r1 = sfa_seriesdata_swap(S, true);
        Expr* r0 = sfa_seriesdata_swap(S, false);
        Expr* d = simp(mk_fn2("Plus", r1, mk_fn2("Times", mk_int(-1), r0)));
        *rem = simp(mk_fn2("ReplaceAll", d, rule));
    }
    if (S) expr_free(S);
    expr_free(y);
    return ok;
}

/* Asymptotic rewrite of `target` at +Infinity through Series, at increasing
 * order until the limit no longer depends on the dropped remainder. */
static Expr* sfa_series_rewrite(Expr* f, LimitCtx* ctx, Expr* target, Expr* z) {
    static const int64_t ORD[] = { 1, 3, 6, 10 };
    for (size_t k = 0; k < sizeof(ORD) / sizeof(ORD[0]); k++) {
        Expr* approx = NULL; Expr* rem = NULL;
        if (!sfa_series_at_infinity(target, z, ORD[k], &approx, &rem)) return NULL;
        Expr* r = sfa_finish(f, ctx, target, approx, rem);
        if (r) return r;
    }
    return NULL;
}

/* #31: Gamma[A]/Gamma[B] ~ x^(A-B) as x->+Infinity (A-B free of x). Replaces
 * the Gamma numerator/denominator pair inside a Times by Power[x, A-B]. */
static Expr* sfa_gamma_ratio(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    if (!head_is(f, SYM_Times)) return NULL;
    int num = -1, den = -1;
    size_t n = f->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        Expr* fi = f->data.function.args[i];
        if (num < 0 && head_name_is(fi, "Gamma", 1) && expr_contains(fi, ctx->x)) {
            num = (int)i; continue;
        }
        if (den < 0 && head_is(fi, SYM_Power) && fi->data.function.arg_count == 2 &&
            head_name_is(fi->data.function.args[0], "Gamma", 1) &&
            fi->data.function.args[1]->type == EXPR_INTEGER &&
            fi->data.function.args[1]->data.integer == -1 &&
            expr_contains(fi->data.function.args[0], ctx->x)) {
            den = (int)i; continue;
        }
    }
    if (num < 0 || den < 0) return NULL;
    Expr* A = f->data.function.args[num]->data.function.args[0];
    Expr* B = f->data.function.args[den]->data.function.args[0]->data.function.args[0];
    Expr* shift = simp(mk_fn2("Plus", expr_copy(A), mk_neg(expr_copy(B))));
    if (expr_contains(shift, ctx->x)) { expr_free(shift); return NULL; }

    Expr** args = (Expr**)malloc(n * sizeof(Expr*));   /* n-2 kept + 1 new <= n */
    size_t k = 0;
    for (size_t i = 0; i < n; i++) {
        if ((int)i == num || (int)i == den) continue;
        args[k++] = expr_copy(f->data.function.args[i]);
    }
    /* Gamma[A]/Gamma[B] = A^(A-B) (1 + O(1/A)): the power of A itself (not of
     * x: Gamma[2 x + 1]/Gamma[2 x] is 2 x).  The pair is a factor of the
     * product f, so the O(1/A) cannot reach the limit. */
    args[k++] = simp(mk_fn2("Power", expr_copy(A), shift));
    Expr* f2 = simp(expr_new_function(mk_sym("Times"), args, k));
    free(args);
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(f2, &sub);
    expr_free(f2);
    return r;
}

/* #37: Hurwitz Zeta[s, q] ~ q^(1-s)/(s-1) + q^(-s)/2 as q->+Infinity (s free of
 * x, q the 2nd arg containing x). TWO terms: the q^(-s)/2 term is needed when an
 * expression subtracts the leading q^(1-s)/(s-1) to probe the next order
 * (x^s (Zeta[s,x] - 1/((s-1) x^(s-1))) -> 1/2). */
static Expr* sfa_zeta(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* z = find_fn_subterm(f, "Zeta", 2, ctx->x);
    if (!z) return NULL;
    Expr* s = z->data.function.args[0];
    Expr* q = z->data.function.args[1];
    if (!free_of(s, ctx->x) || free_of(q, ctx->x)) return NULL;
    Expr* term1 = mk_fn2("Times",
        mk_fn2("Power", expr_copy(q),
               simp(mk_fn2("Plus", mk_int(1), mk_neg(expr_copy(s))))),
        mk_fn2("Power", simp(mk_fn2("Plus", expr_copy(s), mk_int(-1))), mk_int(-1)));
    Expr* term2 = mk_fn2("Times",
        mk_fn2("Power", expr_copy(q), mk_neg(expr_copy(s))),
        mk_fn2("Power", mk_int(2), mk_int(-1)));
    Expr* repl = simp(mk_fn2("Plus", term1, term2));
    /* next term: s q^(-s-1)/12 */
    Expr* rem = simp(mk_fn2("Power", expr_copy(q),
                            mk_fn2("Plus", mk_neg(expr_copy(s)), mk_int(-1))));
    return sfa_finish(f, ctx, z, repl, rem);
}

/* #32: BesselJ[nu, z] ~ (z/2)^nu / Gamma[nu+1] as z->0 (nu free of x and
 * provably positive, z the 2nd arg -> 0 from above). */
static Expr* sfa_bessel(Expr* f, LimitCtx* ctx) {
    if (!is_lit_zero(ctx->point) || ctx->dir != LIMIT_DIR_FROMABOVE) return NULL;
    Expr* bj = find_fn_subterm(f, "BesselJ", 2, ctx->x);
    if (!bj) return NULL;
    Expr* nu = bj->data.function.args[0];
    Expr* z  = bj->data.function.args[1];
    if (!free_of(nu, ctx->x) || free_of(z, ctx->x)) return NULL;
    bool nu_pos = (nu->type == EXPR_INTEGER && nu->data.integer > 0) ||
                  (ctx->assume && assume_known_positive(ctx->assume, nu));
    if (!nu_pos) return NULL;
    /* (z/2)^nu / Gamma[nu+1], written pre-distributed as z^nu * 2^(-nu) * ...
     * (valid since z -> 0 from above, z > 0) so the z^nu factor combines with a
     * companion z^(-nu) by exponent addition rather than relying on the
     * symbolic-exponent power rule (x/2)^a = x^a 2^(-a), which does not fire. */
    Expr* repl = simp(mk_fn2("Times",
        mk_fn2("Times",
            mk_fn2("Power", expr_copy(z), expr_copy(nu)),
            mk_fn2("Power", mk_int(2), mk_neg(expr_copy(nu)))),
        mk_fn2("Power", mk_fn1("Gamma", mk_fn2("Plus", expr_copy(nu), mk_int(1))),
               mk_int(-1))));
    /* relative correction -z^2/(4 (nu + 1)): remainder repl z^2 */
    Expr* rem = simp(mk_fn2("Times", expr_copy(repl),
                            mk_fn2("Power", expr_copy(z), mk_int(2))));
    return sfa_finish(f, ctx, bj, repl, rem);
}

/* #38/#39: Erfc[z] ~ Exp[-z^2]/(z Sqrt[Pi]) as z -> +Infinity. */
static Expr* sfa_erfc(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* e = find_fn_subterm(f, "Erfc", 1, ctx->x);
    if (!e) return NULL;
    Expr* z = e->data.function.args[0];
    LimitCtx s = *ctx; s.depth += 1;
    Expr* zc = expr_copy(z);
    Expr* lz = compute_limit(zc, &s); expr_free(zc);
    bool zpos = lz && is_infinity_sym(lz);
    if (lz) expr_free(lz);
    if (!zpos) return NULL;
    /* E^(-z^2)/Sqrt[Pi] (1/z - 1/(2 z^3) + 3/(4 z^5) - ...), as many terms as
     * the expression cancels: x^6 (Sqrt[Pi] x E^(x^2) Erfc[x] - 1 + 1/(2 x^2)
     * - 3/(4 x^4)) -> -15/8 needs four. */
    return sfa_series_rewrite(f, ctx, e, z);
}

/* True when the limit `lz` of an argument z is an infinity off the negative
 * real axis: +Infinity, or DirectedInfinity[d] with d not a negative real.
 * The incomplete Gamma's asymptotic series holds for |Arg z| < 3 Pi/2, so
 * z = I x (Gamma[-1, I x], the antiderivative of Cos[x]/x^2) qualifies. */
static bool sfa_infinity_off_negative_axis(Expr* lz) {
    if (!lz) return false;
    if (is_infinity_sym(lz)) return true;
    /* DirectedInfinity[d] or its evaluated form d Infinity (I x^2 -> I Infinity) */
    Expr* d = infinity_direction(lz);
    if (!d) return false;
    /* d numeric and not (Im d == 0 && Re d < 0) */
    Expr* q = simp(mk_fn2("And", mk_fn1("NumericQ", expr_copy(d)),
        mk_fn1("Not", mk_fn2("And",
            mk_fn2("Equal", mk_fn1("Im", expr_copy(d)), mk_int(0)),
            mk_fn2("Less", mk_fn1("Re", d), mk_int(0))))));
    bool ok = q && is_sym(q, "True");
    if (q) expr_free(q);
    return ok;
}

/* For a symbolic s: the least k <= 8 with Re[s] + k > 0 proved under the
 * ambient assumptions (Limit installs them as $Assumptions), so every term
 * of the Gamma[s, z] sum past index k vanishes at z = 0; -1 when no such k
 * is proved. */
static int sfa_gamma_kept_terms(Expr* s) {
    for (int k = 0; k <= 8; k++) {
        Expr* c = simp(mk_fn1("Quiet", mk_fn2("Refine",
                       mk_fn2("Greater", mk_fn2("Plus", mk_fn1("Re", expr_copy(s)), mk_int(k)),
                              mk_int(0)),
                       mk_sym("$Assumptions"))));
        bool t = c && c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_True;
        if (c) expr_free(c);
        if (t) return k;
    }
    return -1;
}

/* (c x)^p -> c^p x^p for every c free of x, valid where x > 0 (sign +1:
 * arg(c x) = arg c), and (c x)^p -> (-c)^p (-x)^p where x < 0 (sign -1).
 * At a one-sided limit at 0 this is what lets the symbolic powers of the
 * Gamma[s, z] expansion, z = I x and z = -I x, meet the integrand's own x^p
 * and cancel; the evaluator never splits a power of a product.  Owned. */
static Expr* sfa_split_var_powers(Expr* e, Expr* x, int sign) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    if (head_is(e, SYM_Power) && n == 2 && free_of(e->data.function.args[1], x) &&
        head_is(e->data.function.args[0], SYM_Times)) {
        Expr* b = e->data.function.args[0];
        size_t nb = b->data.function.arg_count, hits = 0, others_x = 0;
        for (size_t i = 0; i < nb; i++) {
            Expr* f = b->data.function.args[i];
            if (expr_eq(f, x)) hits++;
            else if (!free_of(f, x)) others_x++;
        }
        if (hits == 1 && others_x == 0) {
            Expr** c = malloc(nb * sizeof(Expr*));
            size_t nc = 0;
            for (size_t i = 0; i < nb; i++)
                if (!expr_eq(b->data.function.args[i], x)) c[nc++] = expr_copy(b->data.function.args[i]);
            Expr* cf = expr_new_function(mk_sym("Times"), c, nc);
            free(c);
            Expr* p = e->data.function.args[1];
            Expr* vx = expr_copy(x);
            if (sign < 0) { cf = mk_neg(cf); vx = mk_neg(vx); }
            return mk_times(mk_fn2("Power", cf, expr_copy(p)), mk_fn2("Power", vx, expr_copy(p)));
        }
    }
    Expr** a = n ? malloc(n * sizeof(Expr*)) : NULL;
    for (size_t i = 0; i < n; i++) a[i] = sfa_split_var_powers(e->data.function.args[i], x, sign);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

/* #40b: incomplete Gamma[s, z] as z -> 0 (DLMF 8.7.3 and, for s = -n, 8.4.15
 * with 8.7.3's n-th term replaced by its logarithm):
 *
 *   s not in {0, -1, -2, ...}:  Gamma[s, z] = Gamma[s] - Sum_k (-1)^k z^(s+k)/(k! (s+k))
 *   s = -n:                     Gamma[-n, z] = (-1)^n/n! (PolyGamma[0, n + 1] - Log[z])
 *                                              - Sum_{k != n} (-1)^k z^(k-n)/(k! (k-n))
 *
 * kept through the singular and constant terms, with the remainder of the
 * first dropped one.  Gamma[-n, c x] is what the integral tables give for
 * Cos[x]/x^(n+1) and Sin[x]/x^(n+1) (1/2 (I Gamma[-1, -I x] - I Gamma[-1, I x])
 * for Cos[x]/x^2), so without this Newton-Leibniz could not take the lower
 * endpoint of Integrate[(1 - Cos[x])/x^2, {x, 0, Infinity}]: the poles of the
 * two Gamma terms cancel the 1/x, their logarithms leave -Pi/2.
 *
 * A symbolic s (free of x) takes the first sum, kept through the least k
 * with Re(s + k) > 0 proved under the assumptions (sfa_gamma_kept_terms; no
 * such k: decline) -- generic in s, the exceptional integers being the
 * removable points of the identity.  Without it the point was substituted:
 * Gamma[s, 0] evaluates to Gamma[s], right only for Re s > 0, and
 * Integrate[(1 - Sin[x]/x)/x^a, {x, 0, Infinity}] for 1 < a < 3 was 0.  At
 * a one-sided limit at 0 the powers of z = c x are split (sfa_finish_ex) so
 * that they cancel against the integrand's own symbolic powers of x. */
static Expr* sfa_incomplete_gamma_zero(Expr* f, LimitCtx* ctx) {
    if (is_divergent(ctx->point)) return NULL;
    Expr* e = find_fn_subterm(f, "Gamma", 2, ctx->x);
    if (!e) return NULL;
    Expr* s = e->data.function.args[0];
    Expr* z = e->data.function.args[1];
    if (free_of(z, ctx->x)) return NULL;
    int64_t sn = 0, sd = 0;              /* sd == 0: symbolic s */
    int ksym = -1;
    if (s->type == EXPR_INTEGER) { sn = s->data.integer; sd = 1; }
    else if (head_is(s, SYM_Rational) && s->data.function.args[0]->type == EXPR_INTEGER
             && s->data.function.args[1]->type == EXPR_INTEGER) {
        sn = s->data.function.args[0]->data.integer;
        sd = s->data.function.args[1]->data.integer;
    } else if (!free_of(s, ctx->x) || expr_is_numeric_quantity(s)) {
        return NULL;
    }
    if (sd != 0 && (sd <= 0 || sn < -64 || sn > 64 * sd)) return NULL;   /* a term count, not a bignum */
    LimitCtx sl = *ctx; sl.depth += 1;
    Expr* zc = expr_copy(z);
    Expr* lz = compute_limit(zc, &sl); expr_free(zc);
    bool zzero = lz && is_lit_zero(lz);
    if (lz) expr_free(lz);
    if (!zzero) return NULL;
    if (sd == 0 && (ksym = sfa_gamma_kept_terms(s)) < 0) return NULL;
    Expr* approx;
    int64_t kmax;                        /* last kept power index */
    if (sd == 1 && sn <= 0) {
        int64_t n = -sn;
        Expr* nfact = simp(mk_fn1("Factorial", mk_int(n)));
        approx = mk_times(simp(mk_fn2("Times", mk_int(n % 2 ? -1 : 1),
                                      mk_fn2("Power", nfact, mk_int(-1)))),
                          mk_fn2("Plus", mk_fn2("PolyGamma", mk_int(0), mk_int(n + 1)),
                                 mk_neg(mk_fn1("Log", expr_copy(z)))));
        for (int64_t k = 0; k < n; k++) {
            /* - (-1)^k z^(k-n) / (k! (k-n)) */
            Expr* kf = simp(mk_fn1("Factorial", mk_int(k)));
            Expr* coef = simp(mk_fn2("Times", mk_int(k % 2 ? 1 : -1),
                mk_fn2("Power", mk_fn2("Times", kf, mk_int(k - n)), mk_int(-1))));
            approx = mk_fn2("Plus", approx,
                            mk_times(coef, mk_fn2("Power", expr_copy(z), mk_int(k - n))));
        }
        kmax = n;
    } else {
        /* keep every k with s + k <= 0, and k = 0 always */
        kmax = 0;
        if (sd == 0) kmax = ksym;
        else while ((sn + kmax * sd) < 0) kmax++;
        if (kmax > 64) return NULL;
        approx = mk_fn1("Gamma", expr_copy(s));
        for (int64_t k = 0; k <= kmax; k++) {
            Expr* sk = simp(mk_fn2("Plus", expr_copy(s), mk_int(k)));
            Expr* kf = simp(mk_fn1("Factorial", mk_int(k)));
            Expr* coef = simp(mk_fn2("Times", mk_int(k % 2 ? 1 : -1),
                mk_fn2("Power", mk_fn2("Times", kf, expr_copy(sk)), mk_int(-1))));
            approx = mk_fn2("Plus", approx,
                            mk_times(coef, mk_fn2("Power", expr_copy(z), sk)));
        }
    }
    approx = simp(approx);
    /* the first dropped term is of order z^(s + kmax + 1) */
    Expr* rem = simp(mk_fn2("Power", expr_copy(z),
                            mk_fn2("Plus", expr_copy(s), mk_int(kmax + 1))));
    int split = (sd == 0 && is_lit_zero(ctx->point) &&
                 (ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW))
                ? ctx->dir : 0;
    return sfa_finish_ex(f, ctx, e, approx, rem, split);
}

/* #40: incomplete Gamma[s, z] ~ z^(s-1) Exp[-z] as z -> Infinity, in any
 * direction off the negative real axis (DLMF 8.11.2, |Arg z| < 3 Pi/2). */
static Expr* sfa_incomplete_gamma(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* e = find_fn_subterm(f, "Gamma", 2, ctx->x);
    if (!e) return NULL;
    Expr* s = e->data.function.args[0];
    Expr* z = e->data.function.args[1];
    if (!free_of(s, ctx->x) || free_of(z, ctx->x)) return NULL;
    LimitCtx sl = *ctx; sl.depth += 1;
    Expr* zc = expr_copy(z);
    Expr* lz = compute_limit(zc, &sl); expr_free(zc);
    bool zpos = sfa_infinity_off_negative_axis(lz);
    if (lz) expr_free(lz);
    if (!zpos) return NULL;
    /* z^(s-1) Exp[-z] (1 + (s-1)/z): the leading factor z^(s-1) Exp[-z] is kept
     * intact (so cases where it survives, like x^(2-2a) Exp[x^2] Gamma[a,x^2]->1,
     * still fold cleanly), and the (1 + (s-1)/z) correction supplies the
     * sub-leading term a probe needs (x (Gamma[a,x]/(x^(a-1) Exp[-x]) - 1) -> a-1). */
    Expr* repl = simp(mk_fn2("Times",
        mk_fn2("Times",
            mk_fn2("Power", expr_copy(z), simp(mk_fn2("Plus", expr_copy(s), mk_int(-1)))),
            mk_fn1("Exp", mk_neg(expr_copy(z)))),
        mk_fn2("Plus", mk_int(1),
               mk_fn2("Times", simp(mk_fn2("Plus", expr_copy(s), mk_int(-1))),
                      mk_fn2("Power", expr_copy(z), mk_int(-1))))));
    /* next term (s-1)(s-2) z^(s-3) E^(-z) */
    Expr* rem = simp(mk_fn2("Times",
        mk_fn2("Power", expr_copy(z), simp(mk_fn2("Plus", expr_copy(s), mk_int(-3)))),
        mk_fn1("Exp", mk_neg(expr_copy(z)))));
    return sfa_finish(f, ctx, e, repl, rem);
}

/* #33: BesselY[nu, z] ~ -(Gamma[nu]/Pi) (2/z)^nu as z -> 0+ (nu > 0). Written
 * pre-distributed (z^(-nu) 2^nu) so a companion z^nu cancels by exponent sum. */
static Expr* sfa_bessely(Expr* f, LimitCtx* ctx) {
    if (!is_lit_zero(ctx->point) || ctx->dir != LIMIT_DIR_FROMABOVE) return NULL;
    Expr* e = find_fn_subterm(f, "BesselY", 2, ctx->x);
    if (!e) return NULL;
    Expr* nu = e->data.function.args[0];
    Expr* z  = e->data.function.args[1];
    if (!free_of(nu, ctx->x) || free_of(z, ctx->x)) return NULL;
    bool nu_pos = (nu->type == EXPR_INTEGER && nu->data.integer > 0) ||
                  (ctx->assume && assume_known_positive(ctx->assume, nu));
    if (!nu_pos) return NULL;
    /* -(Gamma[nu]/Pi) * 2^nu * z^(-nu) */
    Expr* repl = simp(mk_fn2("Times",
        mk_fn2("Times",
            mk_neg(mk_fn2("Times", mk_fn1("Gamma", expr_copy(nu)),
                          mk_fn2("Power", mk_sym("Pi"), mk_int(-1)))),
            mk_fn2("Power", mk_int(2), expr_copy(nu))),
        mk_fn2("Power", expr_copy(z), mk_neg(expr_copy(nu)))));
    /* The relative correction is O(z^2) for nu > 1, O(z^2 Log[z]) at nu = 1
     * and O(z^(2 nu)) for 0 < nu < 1: carry all three. */
    Expr* rel = mk_fn2("Plus",
        mk_fn2("Power", expr_copy(z), mk_fn2("Times", mk_int(2), expr_copy(nu))),
        mk_fn2("Times", mk_fn2("Power", expr_copy(z), mk_int(2)),
               mk_fn2("Plus", mk_int(1), mk_neg(mk_fn1("Log", expr_copy(z))))));
    Expr* rem = simp(mk_fn2("Times", expr_copy(repl), rel));
    return sfa_finish(f, ctx, e, repl, rem);
}

/* #31: Stirling Gamma[z] ~ Sqrt[2 Pi] z^(z - 1/2) Exp[-z] as z -> +Infinity.
 * Runs after the ratio arm (which cancels Gamma[A]/Gamma[B] without a tower).
 * Replaces Gamma by an explicit power/exp form that the f^g log-reduction layer
 * resolves -- Series is never applied to Gamma, so the documented tower hang
 * is not reached. */
static Expr* sfa_gamma_stirling(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* e = find_fn_subterm(f, "Gamma", 1, ctx->x);
    if (!e) return NULL;
    Expr* z = e->data.function.args[0];
    LimitCtx sl = *ctx; sl.depth += 1;
    Expr* zc = expr_copy(z);
    Expr* lz = compute_limit(zc, &sl); expr_free(zc);
    bool zpos = lz && is_infinity_sym(lz);
    if (lz) expr_free(lz);
    if (!zpos) return NULL;
    Expr* halfneg = mk_fn2("Times", mk_int(-1), mk_fn2("Power", mk_int(2), mk_int(-1)));
    Expr* repl = simp(mk_fn2("Times",
        mk_fn2("Times",
            mk_fn2("Power", mk_fn2("Times", mk_int(2), mk_sym("Pi")),
                   mk_fn2("Power", mk_int(2), mk_int(-1))),          /* (2 Pi)^(1/2) */
            mk_fn2("Power", expr_copy(z),
                   simp(mk_fn2("Plus", expr_copy(z), halfneg)))),    /* z^(z - 1/2) */
        mk_fn1("Exp", mk_neg(expr_copy(z)))));
    /* Gamma[z] = Stirling (1 + 1/(12 z) + O(1/z^2)): remainder repl/z */
    Expr* rem = simp(mk_fn2("Times", expr_copy(repl),
                            mk_fn2("Power", expr_copy(z), mk_int(-1))));
    return sfa_finish(f, ctx, e, repl, rem);
}

/* HarmonicNumber[u] = PolyGamma[0, u + 1] + EulerGamma and, for r != 1,
 * HarmonicNumber[u, r] = Zeta[r] - Zeta[r, u + 1]: exact identities (no
 * remainder) that hand an argument u -> +Infinity to the digamma / Hurwitz
 * zeta asymptotics, n^2 (H_n - Log[n] - EulerGamma - 1/(2 n)) -> -1/12. */
static Expr* sfa_harmonic(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* e = find_fn_subterm(f, "HarmonicNumber", 1, ctx->x);
    if (!e) e = find_fn_subterm(f, "HarmonicNumber", 2, ctx->x);
    if (!e) return NULL;
    Expr* u = e->data.function.args[0];
    Expr* r = e->data.function.arg_count == 2 ? e->data.function.args[1] : NULL;
    if (free_of(u, ctx->x) || (r && !free_of(r, ctx->x))) return NULL;
    bool order1 = !r || (r->type == EXPR_INTEGER && r->data.integer == 1);
    if (!order1 && !expr_is_numeric_quantity(r)) return NULL;   /* r = 1 undecided */
    LimitCtx sl = *ctx; sl.depth += 1;
    Expr* uc = expr_copy(u);
    Expr* lu = compute_limit(uc, &sl); expr_free(uc);
    bool upos = lu && is_infinity_sym(lu);
    if (lu) expr_free(lu);
    if (!upos) return NULL;
    Expr* u1 = mk_fn2("Plus", expr_copy(u), mk_int(1));
    Expr* repl = order1
        ? simp(mk_fn2("Plus", mk_fn2("PolyGamma", mk_int(0), u1), mk_sym("EulerGamma")))
        : simp(mk_fn2("Plus", mk_fn1("Zeta", expr_copy(r)),
                      mk_neg(mk_fn2("Zeta", expr_copy(r), u1))));
    Expr* f2 = subst_eval(f, e, repl);
    expr_free(repl);
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* res = compute_limit(f2, &sub);
    expr_free(f2);
    return res;
}

/* Does the sub-limit of g at the point equal +Infinity? */
static bool sfa_tends_to_infinity(Expr* g, LimitCtx* ctx) {
    LimitCtx sl = *ctx; sl.depth += 1;
    Expr* gc = expr_copy(g);
    Expr* lg = compute_limit(gc, &sl); expr_free(gc);
    bool inf = lg && is_infinity_sym(lg);
    if (lg) expr_free(lg);
    return inf;
}

/* #279: incomplete Gamma[s, z] of large ORDER, s -> +Infinity with z free of
 * x (any complex z).  Gamma[s, z] = Gamma[s] - gamma[s, z] and
 *     gamma[s, z] = z^s E^(-z) Sum_{j>=0} z^j/((s)(s + 1)...(s + j))
 *                 = z^s E^(-z)/s (1 + O(1/s))      (DLMF 8.7.1),
 * so Gamma[s, z] = Gamma[s] - z^s E^(-z)/s + O(z^s E^(-z)/s^2).  The
 * regularised ratio Gamma[k + 1, z]/k! -> 1, which is what the partial sums
 * of an exponential series E^z Gamma[k + 1, z]/k! tend to. */
static Expr* sfa_incomplete_gamma_large_order(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* e = find_fn_subterm(f, "Gamma", 2, ctx->x);
    if (!e) return NULL;
    Expr* s = e->data.function.args[0];
    Expr* z = e->data.function.args[1];
    if (free_of(s, ctx->x) || !free_of(z, ctx->x)) return NULL;
    if (!sfa_tends_to_infinity(s, ctx)) return NULL;
    /* For z not a positive number the leading gamma term z^s E^(-z)/s
     * oscillates in sign ((-1)^(2 k + 2)); it is carried only as the
     * remainder, of magnitude |z|^s/s, so an answer that needs it declines. */
    if (!(expr_is_numeric_quantity(z) && literal_sign(z) > 0)) {
        Expr* rem = simp(mk_fn2("Times", mk_fn2("Power", mk_fn1("Abs", expr_copy(z)), expr_copy(s)),
                                mk_fn2("Power", expr_copy(s), mk_int(-1))));
        return sfa_finish(f, ctx, e, mk_fn1("Gamma", expr_copy(s)), rem);
    }
    /* z^s E^(-z)/s */
    Expr* lead = simp(mk_fn2("Times",
        mk_fn2("Times", mk_fn2("Power", expr_copy(z), expr_copy(s)),
                        mk_fn1("Exp", mk_neg(expr_copy(z)))),
        mk_fn2("Power", expr_copy(s), mk_int(-1))));
    Expr* repl = simp(mk_fn2("Plus", mk_fn1("Gamma", expr_copy(s)), mk_neg(expr_copy(lead))));
    Expr* rem = simp(mk_fn2("Times", lead, mk_fn2("Power", expr_copy(s), mk_int(-1))));
    return sfa_finish(f, ctx, e, repl, rem);
}

/* #321: regularized incomplete Gamma and Beta of a growing parameter.
 *
 * Q(s, z) = GammaRegularized[s, z] with s -> +Infinity.
 *   z fixed (any complex z): P = 1 - Q = z^s Sum (-z)^n/(n! (s + n))/Gamma[s]
 *     (DLMF 8.7.1), so |P| <= E^|z| |z|^s/Gamma[s + 1] -> 0 and Q -> 1, the
 *     bound carried as the remainder.  The exponential partial sum
 *     Sum[1/(n - 1)!, {n, 1, k}] = E GammaRegularized[k, 1] -> E.
 *   z real, z -> +Infinity: P(s, z) is the distribution function at z of a
 *     Gamma(s) variable (mean s, variance s), so with
 *     m = lim (z - s)/Sqrt[s] in [-Infinity, Infinity]:
 *       m = -Infinity: P <= s/(s - z)^2 -> 0 (Chebyshev), Q -> 1;
 *       m = +Infinity: Q <= s/(z - s)^2 -> 0, Q -> 0;
 *       m finite: the central limit theorem (uniform, the normal law being
 *       continuous), Q -> Erfc[m/Sqrt[2]]/2 -- Q(s, s) -> 1/2.
 *     No rate is claimed, so this value is used only for Q itself or for a
 *     nonzero Q entering f as a factor.
 * GammaRegularized[s, z0, z1] = Q(s, z0) - Q(s, z1) (Q(s, Infinity) = 0).
 *
 * I_z(a, b) = BetaRegularized[z, a, b], z fixed in (0, 1), the distribution
 * function at z of a Beta(a, b) variable (mean a/(a + b), variance
 * a b/((a + b)^2 (a + b + 1))): a -> +Infinity with b fixed positive sends
 * the mean to 1 and the variance to 0, so I_z -> 0; b -> +Infinity with a
 * fixed positive sends the mean to 0, so I_z -> 1 (Chebyshev both ways). */
static bool contains_complex_atom(Expr* e);
static Expr* sfa_value_as_factor(Expr* f, LimitCtx* ctx, Expr* target, Expr* val) {
    if (expr_eq(f, target)) return val;
    if (!is_lit_zero(val) && sfa_only_multiplicative(f, target, ctx->x))
        return sfa_finish(f, ctx, target, val, NULL);
    expr_free(val);
    return NULL;
}

static Expr* sfa_regularized_gamma_beta(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    if (ctx->dir == LIMIT_DIR_COMPLEX || ctx->dir == LIMIT_DIR_IMAGINARY) return NULL;
    Expr* e3 = find_fn_subterm(f, "GammaRegularized", 3, ctx->x);
    if (e3) {
        Expr* s = e3->data.function.args[0];
        Expr* z0 = e3->data.function.args[1];
        Expr* z1 = e3->data.function.args[2];
        Expr* q0 = is_infinity_sym(z0) ? mk_int(0) : mk_fn2("GammaRegularized", expr_copy(s), expr_copy(z0));
        Expr* q1 = is_infinity_sym(z1) ? mk_int(0) : mk_fn2("GammaRegularized", expr_copy(s), expr_copy(z1));
        Expr* repl = mk_fn2("Plus", q0, mk_neg(q1));
        Expr* f2 = subst_eval(f, e3, repl);
        expr_free(repl);
        Expr* r = NULL;
        if (f2 && !find_fn_subterm(f2, "GammaRegularized", 3, ctx->x)) {
            LimitCtx sub = *ctx; sub.depth += 1;
            r = compute_limit(f2, &sub);
        }
        if (f2) expr_free(f2);
        return r;
    }
    Expr* e = find_fn_subterm(f, "GammaRegularized", 2, ctx->x);
    if (e) {
        Expr* s = e->data.function.args[0];
        Expr* z = e->data.function.args[1];
        if (free_of(s, ctx->x) || !sfa_tends_to_infinity(s, ctx)) return NULL;
        if (free_of(z, ctx->x)) {
            /* the bound holds for any complex z, symbolic or not */
            Expr* rem = simp(mk_fn2("Times",
                mk_fn2("Power", mk_fn1("Abs", expr_copy(z)), expr_copy(s)),
                mk_fn2("Power", mk_fn1("Gamma", mk_fn2("Plus", expr_copy(s), mk_int(1))), mk_int(-1))));
            return sfa_finish(f, ctx, e, mk_int(1), rem);
        }
        if (contains_imaginary_unit(z) || contains_complex_atom(z) ||
            !sfa_tends_to_infinity(z, ctx)) return NULL;
        Expr* m = simp(mk_fn2("Times", mk_fn2("Plus", expr_copy(z), mk_neg(expr_copy(s))),
                              mk_fn2("Power", expr_copy(s), make_rational(-1, 2))));
        LimitCtx sl = *ctx; sl.depth += 1;
        Expr* lm = compute_limit(m, &sl);
        expr_free(m);
        if (!lm) return NULL;
        Expr* val = NULL;
        if (is_infinity_sym(lm)) val = mk_int(0);
        else if (is_neg_infinity(lm)) val = mk_int(1);
        else if (!is_divergent(lm) && !expr_contains(lm, ctx->x) &&
                 expr_is_numeric_quantity(lm) &&
                 lim_numeric_sign(mk_fn1("Im", expr_copy(lm))) == 0)
            val = simp(mk_times(make_rational(1, 2),
                       mk_fn1("Erfc", mk_times(expr_copy(lm),
                              mk_fn2("Power", mk_int(2), make_rational(-1, 2))))));
        expr_free(lm);
        if (!val) return NULL;
        return sfa_value_as_factor(f, ctx, e, val);
    }
    /* Gamma[s, z] with a growing z: Gamma[s, z] = Gamma[s] Q(s, z) exactly,
     * so Gamma[k, Sqrt[k]]/Gamma[k] is Q(k, Sqrt[k]) -> 1.  (A fixed z is
     * sfa_incomplete_gamma_large_order's.) */
    Expr* g2 = find_fn_subterm(f, "Gamma", 2, ctx->x);
    if (g2 && !free_of(g2->data.function.args[1], ctx->x) &&
        !free_of(g2->data.function.args[0], ctx->x) &&
        sfa_tends_to_infinity(g2->data.function.args[0], ctx)) {
        Expr* s = g2->data.function.args[0];
        Expr* repl = mk_times(mk_fn1("Gamma", expr_copy(s)),
                              mk_fn2("GammaRegularized", expr_copy(s), expr_copy(g2->data.function.args[1])));
        Expr* f2 = subst_eval(f, g2, repl);
        expr_free(repl);
        Expr* r = NULL;
        if (f2 && !find_fn_subterm(f2, "Gamma", 2, ctx->x)) {
            LimitCtx sub = *ctx; sub.depth += 1;
            r = compute_limit(f2, &sub);
        }
        if (f2) expr_free(f2);
        if (r) return r;
    }
    Expr* b = find_fn_subterm(f, "BetaRegularized", 3, ctx->x);
    if (b) {
        Expr* z = b->data.function.args[0];
        Expr* a = b->data.function.args[1];
        Expr* bb = b->data.function.args[2];
        if (!free_of(z, ctx->x) || !expr_is_numeric_quantity(z)) return NULL;
        if (lim_numeric_sign(simp(mk_fn1("Im", expr_copy(z)))) != 0 ||
            lim_numeric_sign(expr_copy(z)) != 1 ||
            lim_numeric_sign(mk_fn2("Plus", mk_int(1), mk_neg(expr_copy(z)))) != 1) return NULL;
        Expr* val = NULL;
        if (!free_of(a, ctx->x) && free_of(bb, ctx->x) && expr_is_numeric_quantity(bb) &&
            lim_numeric_sign(expr_copy(bb)) == 1 && sfa_tends_to_infinity(a, ctx))
            val = mk_int(0);
        else if (!free_of(bb, ctx->x) && free_of(a, ctx->x) && expr_is_numeric_quantity(a) &&
                 lim_numeric_sign(expr_copy(a)) == 1 && sfa_tends_to_infinity(bb, ctx))
            val = mk_int(1);
        if (!val) return NULL;
        return sfa_value_as_factor(f, ctx, b, val);
    }
    return NULL;
}

/* The parameter lists of a generalized hypergeometric call: *ups / *los
 * borrowed argument arrays, *z its argument.  HypergeometricPFQ[{a}, {b}, z]
 * and the named 0F1 / 1F1 / 2F1. */
static bool sfa_pfq_parts(Expr* e, Expr*** ups, size_t* nu, Expr*** los, size_t* nl, Expr** z) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    Expr** a = e->data.function.args;
    size_t n = e->data.function.arg_count;
    if (h == SYM_HypergeometricPFQ && n == 3 && head_is(a[0], SYM_List) && head_is(a[1], SYM_List)) {
        *ups = a[0]->data.function.args; *nu = a[0]->data.function.arg_count;
        *los = a[1]->data.function.args; *nl = a[1]->data.function.arg_count;
        *z = a[2];
        return true;
    }
    if (h == SYM_Hypergeometric0F1 && n == 2) { *ups = a; *nu = 0; *los = a;     *nl = 1; *z = a[1]; return true; }
    if (h == SYM_Hypergeometric1F1 && n == 3) { *ups = a; *nu = 1; *los = a + 1; *nl = 1; *z = a[2]; return true; }
    if (h == SYM_Hypergeometric2F1 && n == 4) { *ups = a; *nu = 2; *los = a + 2; *nl = 1; *z = a[3]; return true; }
    return false;
}

/* First pFq subterm of e that contains x. */
static Expr* sfa_find_pfq(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    Expr **u = NULL, **l = NULL, *z = NULL; size_t nu = 0, nl = 0;
    if (sfa_pfq_parts(e, &u, &nu, &l, &nl, &z) && expr_contains(e, x)) return e;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* r = sfa_find_pfq(e->data.function.args[i], x);
        if (r) return r;
    }
    return NULL;
}

/* #279: pFq({a}, {b}, z) -> 1 when its lower parameters that involve x tend
 * to +Infinity and everything else (the upper parameters, z) is free of x:
 * the m-th term z^m prod (a)_m/(prod (b)_m m!) carries (b_inf)_m in its
 * denominator and dominated convergence sends every m >= 1 term to 0.  The
 * series must converge for the x-free parameters: p <= q, or p = q + 1 with
 * |z| < 1.  The first omitted term is O(1/b_inf).  This is the tail
 * t(k + 1) pFq(..., k + c, ...) of a partial sum (Sum`Tail). */
static Expr* sfa_pfq_large_lower(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* e = sfa_find_pfq(f, ctx->x);
    if (!e) return NULL;
    Expr **u = NULL, **l = NULL, *z = NULL; size_t nu = 0, nl = 0;
    sfa_pfq_parts(e, &u, &nu, &l, &nl, &z);
    if (!free_of(z, ctx->x)) return NULL;
    for (size_t i = 0; i < nu; i++) if (!free_of(u[i], ctx->x)) return NULL;
    Expr* binf = NULL;
    for (size_t j = 0; j < nl; j++) {
        if (free_of(l[j], ctx->x)) continue;
        if (!sfa_tends_to_infinity(l[j], ctx)) return NULL;
        if (!binf) binf = l[j];
    }
    if (!binf) return NULL;
    if (nu > nl + 1) return NULL;
    if (nu == nl + 1) {
        Expr* az = simp(mk_fn1("N", mk_fn1("Abs", expr_copy(z))));
        bool inside = az && az->type == EXPR_REAL && az->data.real < 1.0 - 1e-12;
        if (az) expr_free(az);
        if (!inside) return NULL;
    }
    Expr* rem = mk_fn2("Power", expr_copy(binf), mk_int(-1));
    return sfa_finish(f, ctx, e, mk_int(1), rem);
}

static Expr* layer_special_fn_asymptotic(Expr* f, LimitCtx* ctx) {
    Expr* r;
    if ((r = sfa_harmonic(f, ctx)))          return r;
    if ((r = sfa_incomplete_gamma_large_order(f, ctx))) return r;
    if ((r = sfa_regularized_gamma_beta(f, ctx))) return r;
    if ((r = sfa_pfq_large_lower(f, ctx)))   return r;
    if ((r = sfa_gamma_ratio(f, ctx)))       return r;
    if ((r = sfa_gamma_stirling(f, ctx)))    return r;
    if ((r = sfa_zeta(f, ctx)))              return r;
    if ((r = sfa_bessel(f, ctx)))            return r;
    if ((r = sfa_erfc(f, ctx)))              return r;
    if ((r = sfa_incomplete_gamma(f, ctx)))  return r;
    if ((r = sfa_incomplete_gamma_zero(f, ctx))) return r;
    if ((r = sfa_bessely(f, ctx)))           return r;
    return NULL;
}

/* Find a Power[x, a] atom -- x in the base, a free of x and provably positive
 * under the assumptions, so x^a -> +Infinity. The mirror of find_mrv_power
 * (which wants x in the exponent). */
static Expr* find_positive_param_power(Expr* e, Expr* x, const AssumeCtx* assume) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        if (expr_eq(base, x) && free_of(exp, x) &&
            assume_known_positive(assume, exp))
            return e;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* r = find_positive_param_power(e->data.function.args[i], x, assume);
        if (r) return r;
    }
    return NULL;
}

/* Mirror of find_positive_param_power for a *vanishing* monomial: Power[x, a]
 * with a free of x and provably negative under the assumptions, so x^a -> 0+
 * as x -> +Infinity. */
static Expr* find_negative_param_power(Expr* e, Expr* x, const AssumeCtx* assume) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        if (expr_eq(base, x) && free_of(exp, x) &&
            assume_known_negative(assume, exp))
            return e;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* r = find_negative_param_power(e->data.function.args[i], x, assume);
        if (r) return r;
    }
    return NULL;
}

/* Limit at x -> +Infinity of a function built from a single parametric monomial
 * x^a whose sign is pinned by the assumptions. Two sound change-of-variable arms:
 *   a > 0 known: x^a -> +Infinity. Substitute t = x^a -> Infinity, recurse --
 *                x^a/(x^a + 1) -> t/(t + 1) -> 1.
 *   a < 0 known: x^a -> 0+.        Substitute t = x^a -> 0 (from above), recurse
 *                -- 1/(x^a + 1) -> 1/(t + 1) -> 1.
 * Each substitution is a valid change of variable because x^a is strictly
 * monotone (increasing for a > 0, decreasing to 0+ for a < 0) on x -> +Infinity;
 * it is sound only when x occurs nowhere outside the atom, which is exactly the
 * condition that the substituted body is free of x. Assumption-gated, so it is
 * inert on the legacy (no-assumption) path. */
static Expr* layer_param_monomial_substitute(Expr* f, LimitCtx* ctx) {
    if (!ctx->assume) return NULL;
    if (!is_infinity_sym(ctx->point)) return NULL;

    /* Positive arm: x^a -> +Infinity (a > 0). */
    Expr* atom = find_positive_param_power(f, ctx->x, ctx->assume);
    if (atom) {
        Expr* u_sym = mk_sym("$LimitAtomU$");
        Expr* f_sub = subst_eval(f, atom, u_sym);
        if (!f_sub || expr_contains(f_sub, ctx->x)) {
            if (f_sub) expr_free(f_sub);
            expr_free(u_sym);
            return NULL;
        }
        Expr* inf = mk_sym("Infinity");
        LimitCtx sub = { u_sym, inf, LIMIT_DIR_TWOSIDED, ctx->depth + 1, ctx->method, ctx->assume };
        Expr* result = compute_limit(f_sub, &sub);
        expr_free(f_sub); expr_free(u_sym); expr_free(inf);
        return result;
    }

    /* Negative arm: x^a -> 0+ (a < 0). */
    Expr* natom = find_negative_param_power(f, ctx->x, ctx->assume);
    if (natom) {
        Expr* u_sym = mk_sym("$LimitAtomU$");
        Expr* f_sub = subst_eval(f, natom, u_sym);
        if (!f_sub || expr_contains(f_sub, ctx->x)) {
            if (f_sub) expr_free(f_sub);
            expr_free(u_sym);
            return NULL;
        }
        Expr* zero = mk_int(0);
        LimitCtx sub = { u_sym, zero, LIMIT_DIR_FROMABOVE, ctx->depth + 1, ctx->method, ctx->assume };
        Expr* result = compute_limit(f_sub, &sub);
        expr_free(f_sub); expr_free(u_sym); expr_free(zero);
        return result;
    }

    return NULL;
}

/* ---------------------------------------------------------------------- */
/* Layer -- Two-sided disagreement probe                                   */
/*                                                                         */
/* When a two-sided limit at a finite numeric point has reached the end of */
/* the pipeline without resolving, compute the one-sided limits from both  */
/* sides and compare. This catches shapes like                             */
/*                                                                         */
/*     (3^(1/x) - 3^(-1/x)) / (3^(1/x) + 3^(-1/x))    at x -> 0            */
/*                                                                         */
/* where Series / L'Hospital can't expand around the essential singularity */
/* but the one-sided limits (+1 from above, -1 from below) are both        */
/* reachable through the standard layers (the divergent Power collapses to */
/* 0 or Infinity on one side and the quotient simplifies).                 */
/*                                                                         */
/* Gating is deliberately narrow: only at a finite numeric point, only     */
/* with dir == TWOSIDED, only when f has the variable in some exponent     */
/* (the failure mode we're after), and only near the top of the recursion */
/* (depth cap prevents a combinatorial explosion in deeply nested Limits). */
/* ---------------------------------------------------------------------- */

/* ------------------------------------------------------------------ */
/* Abs rewrite layer                                                  */
/*                                                                    */
/* For one-sided limits, rewrite Abs[g(x)] -> g(x) or -g(x) according */
/* to the sign of g approaching the limit point in the given          */
/* direction. For two-sided limits where the rewrite would give       */
/* different answers on the two sides, return Indeterminate. This     */
/* layer catches the canonical Limit[Abs[g(x)]/h(x), x -> a, ...]     */
/* shapes where the kink at the zero of g would otherwise reach       */
/* L'Hospital / Series and produce Derivative[1][Abs][a] (a non-      */
/* numeric symbolic value that those layers cannot classify and       */
/* mistakenly accept as "determinate").                               */
/*                                                                    */
/* Sign analysis for a g that vanishes at a finite point uses the     */
/* iterated derivative test: if g^(k)(a) is the first nonzero         */
/* derivative, then g(a + t) = g^(k)(a)/k! * t^k + O(t^(k+1)), so     */
/*   FromAbove (t > 0+):  sign(g) = sign(g^(k)(a))                    */
/*   FromBelow (t < 0):   sign(g) = sign(g^(k)(a)) * (-1)^k           */
/* ------------------------------------------------------------------ */
static int sign_at_finite_zero(Expr* g, LimitCtx* ctx) {
    Expr* current = expr_copy(g);
    int sign = 0;
    for (int order = 1; order <= 5; order++) {
        Expr* d = simp(mk_fn2("D", current, expr_copy(ctx->x)));
        current = d;
        Expr* at_pt = subst_eval(current, ctx->x, ctx->point);
        int s = literal_sign(at_pt);
        bool zero = is_lit_zero(at_pt);
        bool divergent = is_divergent(at_pt);
        bool x_residual = expr_contains(at_pt, ctx->x);
        expr_free(at_pt);
        if (s != 0) {
            int side = +1;
            if (ctx->dir == LIMIT_DIR_FROMBELOW) {
                side = (order % 2 == 0) ? +1 : -1;
            }
            sign = s * side;
            break;
        }
        if (zero) continue;          /* derivative still vanishes -- try next order */
        if (divergent || x_residual) break; /* unresolved symbolic -- give up */
        break;                       /* unsigned literal we can't classify -- give up */
    }
    expr_free(current);
    return sign;
}

/* Use a recursive one-sided Limit on g to classify its sign. Falls back
 * to 0 (undetermined) when the inner limit cannot be resolved or the
 * value still depends on x. */
static int sign_via_inner_limit(Expr* g, LimitCtx* ctx) {
    LimitCtx sub = { ctx->x, ctx->point, ctx->dir, ctx->depth, ctx->method, ctx->assume };
    Expr* g_lim = compute_limit(g, &sub);
    if (!g_lim) return 0;
    int sgn = 0;
    if (is_infinity_sym(g_lim)) sgn = +1;
    else if (is_neg_infinity(g_lim)) sgn = -1;
    else if (!expr_contains(g_lim, ctx->x)) sgn = literal_sign(g_lim);
    expr_free(g_lim);
    return sgn;
}

/* Returns +1 / -1 / 0 (undetermined). Only meaningful for one-sided dir. */
static int sign_near_point(Expr* g, LimitCtx* ctx) {
    if (ctx->dir != LIMIT_DIR_FROMABOVE && ctx->dir != LIMIT_DIR_FROMBELOW) {
        return 0;
    }

    Expr* g_at = subst_eval(g, ctx->x, ctx->point);
    if (is_infinity_sym(g_at)) { expr_free(g_at); return +1; }
    if (is_neg_infinity(g_at)) { expr_free(g_at); return -1; }
    int s = literal_sign(g_at);
    if (s != 0) { expr_free(g_at); return s; }
    bool zero = is_lit_zero(g_at);
    bool divergent = is_divergent(g_at);
    bool x_residual = expr_contains(g_at, ctx->x);
    expr_free(g_at);

    /* g(point) is a literal zero: leading-order derivative test
     * (only applies at finite points; at infinity we'd need a 1/x
     * substitution which is delegated to the inner-limit fallback below). */
    if (zero && !is_infinity_sym(ctx->point) && !is_neg_infinity(ctx->point) &&
        !is_complex_infinity(ctx->point)) {
        int s2 = sign_at_finite_zero(g, ctx);
        if (s2 != 0) return s2;
    }

    /* Either g(point) is divergent (ComplexInfinity, DirectedInfinity,
     * Indeterminate, ...), or naive substitution left an x-residual, or
     * the leading-order test was inconclusive. Recurse: compute the
     * proper one-sided Limit of g. This handles Abs[1/x] (1/x diverges
     * with a definite one-sided sign), Abs[Tan[x]] near Pi/2, Abs[Log[x]]
     * near 0+, etc. */
    if (divergent || x_residual || zero) {
        return sign_via_inner_limit(g, ctx);
    }
    return 0;
}

/* Walk e, rewriting each x-dependent Abs[g] to g or -g per direction
 * sign. Sets *changed if any rewrite fires. */
static Expr* rewrite_abs_in_expr(Expr* e, LimitCtx* ctx, bool* changed) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    size_t n = e->data.function.arg_count;
    Expr* head = rewrite_abs_in_expr(e->data.function.head, ctx, changed);
    Expr** args = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        args[i] = rewrite_abs_in_expr(e->data.function.args[i], ctx, changed);
    }
    Expr* current = expr_new_function(head, args, n);
    free(args);

    if (current->data.function.head->type == EXPR_SYMBOL && n == 1 &&
        current->data.function.head->data.symbol.name == SYM_Abs &&
        expr_contains(current->data.function.args[0], ctx->x)) {
        Expr* g = current->data.function.args[0];
        int s = sign_near_point(g, ctx);
        if (s == +1) {
            Expr* gcopy = expr_copy(g);
            expr_free(current);
            *changed = true;
            return gcopy;
        }
        if (s == -1) {
            Expr* neg = simp(mk_neg(expr_copy(g)));
            expr_free(current);
            *changed = true;
            return neg;
        }
    }
    return current;
}

static bool contains_abs_over(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Abs &&
        e->data.function.arg_count == 1 &&
        expr_contains(e->data.function.args[0], x)) {
        return true;
    }
    if (contains_abs_over(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (contains_abs_over(e->data.function.args[i], x)) return true;
    }
    return false;
}

static Expr* layer_abs_rewrite(Expr* f, LimitCtx* ctx) {
    if (!contains_abs_over(f, ctx->x)) return NULL;

    /* Fast path: f is exactly Abs[g(x)]. Abs is continuous everywhere
     * (including the kink at zero), so Limit[Abs[g], x->a] = Abs[Limit[g,
     * x->a]] for every direction. Resolves shapes like Abs[Tan[x]] near
     * Pi/2, Abs[1/x] near 0, Abs[Log[x]] near 0+, etc., where the inner
     * limit diverges and the structural rewrite path would produce an
     * intermediate -g that the rest of the pipeline cannot simplify. */
    if (head_is(f, SYM_Abs) && f->data.function.arg_count == 1 &&
        expr_contains(f->data.function.args[0], ctx->x)) {
        LimitCtx sub = { ctx->x, ctx->point, ctx->dir, ctx->depth, ctx->method, ctx->assume };
        Expr* g_lim = compute_limit(f->data.function.args[0], &sub);
        if (g_lim) {
            if (is_infinity_sym(g_lim) || is_neg_infinity(g_lim) ||
                is_complex_infinity(g_lim) || is_directed_infinity(g_lim)) {
                expr_free(g_lim);
                return mk_sym("Infinity");
            }
            if (is_indeterminate(g_lim)) {
                return g_lim;
            }
            if (!expr_contains(g_lim, ctx->x)) {
                return simp(mk_fn1("Abs", g_lim));
            }
            expr_free(g_lim);
        }
        /* Inner limit unresolved; fall through to the structural rewrite
         * which may still resolve via direction-aware sign analysis. */
    }

    /* One-sided: rewrite x-dependent Abs[g] using the direction's sign,
     * then recurse on the (Abs-free, or strictly simpler) rewritten form. */
    if (ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW) {
        bool changed = false;
        Expr* rewritten = rewrite_abs_in_expr(f, ctx, &changed);
        if (!changed) {
            expr_free(rewritten);
            return NULL;
        }
        Expr* result = compute_limit(rewritten, ctx);
        expr_free(rewritten);
        return result;
    }

    /* Two-sided / Reals: probe the two sides. If they agree we have the
     * common limit; if they disagree the two-sided limit is genuinely
     * Indeterminate. Only fires when an x-dependent Abs is present so we
     * don't reroute every two-sided limit through the disagree pair. */
    if (ctx->dir == LIMIT_DIR_TWOSIDED || ctx->dir == LIMIT_DIR_REALS) {
        if (ctx->depth > LIMIT_MAX_DEPTH - 4) return NULL;
        LimitCtx left  = { ctx->x, ctx->point, LIMIT_DIR_FROMBELOW, ctx->depth, ctx->method, ctx->assume };
        LimitCtx right = { ctx->x, ctx->point, LIMIT_DIR_FROMABOVE, ctx->depth, ctx->method, ctx->assume };
        Expr* L = compute_limit(f, &left);
        if (!L) return NULL;
        if (expr_contains(L, ctx->x) || is_indeterminate(L)) {
            expr_free(L);
            return NULL;
        }
        Expr* R = compute_limit(f, &right);
        if (!R) { expr_free(L); return NULL; }
        if (expr_contains(R, ctx->x) || is_indeterminate(R)) {
            expr_free(L); expr_free(R);
            return NULL;
        }
        if (expr_eq(L, R)) {
            expr_free(R);
            return L;
        }
        expr_free(L); expr_free(R);
        return mk_sym("Indeterminate");
    }

    return NULL;
}

static Expr* layer_onesided_disagree(Expr* f, LimitCtx* ctx) {
    if (ctx->dir != LIMIT_DIR_TWOSIDED) return NULL;
    if (!is_numeric_literal_point(ctx->point)) return NULL;
    if (is_divergent(ctx->point)) return NULL;
    /* Only fire for shapes that defeat the closed-form layers. Having x in
     * an exponent is the canonical trigger (3^(1/x), (1+1/x)^x, and the
     * family); it also keeps the cost in check -- ordinary rationals and
     * analytic points never reach this layer because the earlier pipeline
     * resolves them. */
    if (!has_var_in_exponent(f, ctx->x)) return NULL;
    /* Depth guard so recursive inner Limits don't expand the pair on every
     * step. The two recursive compute_limit calls below run with a FROM*
     * direction, so the early dir!=TWOSIDED check above prevents re-entry. */
    if (ctx->depth > 3) return NULL;

    LimitCtx left  = { ctx->x, ctx->point, LIMIT_DIR_FROMBELOW, ctx->depth, ctx->method, ctx->assume };
    LimitCtx right = { ctx->x, ctx->point, LIMIT_DIR_FROMABOVE, ctx->depth, ctx->method, ctx->assume };

    Expr* L = compute_limit(f, &left);
    if (!L) return NULL;
    if (expr_contains(L, ctx->x)) { expr_free(L); return NULL; }

    Expr* R = compute_limit(f, &right);
    if (!R) { expr_free(L); return NULL; }
    if (expr_contains(R, ctx->x)) { expr_free(L); expr_free(R); return NULL; }

    /* Both sides agree -> that's the two-sided value. */
    if (expr_eq(L, R)) { expr_free(R); return L; }

    /* Both sides well-defined but distinct -> Indeterminate. The one-sided
     * outputs are kept long enough to confirm they are both not divergent
     * (an Indeterminate on either side would be a wash and we should stay
     * unevaluated; Infinity on exactly one side is a genuine disagreement). */
    bool L_indet = is_indeterminate(L);
    bool R_indet = is_indeterminate(R);
    expr_free(L); expr_free(R);
    if (L_indet || R_indet) return NULL;
    return mk_sym("Indeterminate");
}

/* ---------------------------------------------------------------------- */
/* Layer -- constant-factor linearity                                      */
/*                                                                         */
/* Limit[c f(x), x -> a] = c Limit[f(x), x -> a] for any factor c free of  */
/* the limit variable. Runs late in the cascade -- only after the analytic */
/* layers have failed -- so it never pre-empts a direct evaluation. It      */
/* rescues composite shapes like 2 ArcTan[g(x)] whose constant multiple    */
/* keeps the single-argument layer_compose_at_infinity from firing on the  */
/* enclosing Times (also fixes Limit[3 ArcTan[t], t -> Infinity]).         */
/* ---------------------------------------------------------------------- */
static Expr* layer_constant_factor(Expr* f, LimitCtx* ctx) {
    if (!head_is(f, SYM_Times)) return NULL;
    size_t n = f->data.function.arg_count;

    Expr* c = mk_int(1);
    Expr** var_factors = (Expr**)malloc(n * sizeof(Expr*));
    size_t nv = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* a = f->data.function.args[i];
        if (free_of(a, ctx->x)) c = simp(mk_times(c, expr_copy(a)));
        else var_factors[nv++] = expr_copy(a);
    }

    /* Need a genuine split (at least one constant and one x-dependent
     * factor) and a finite, nonzero constant so that c * (a possibly
     * divergent inner limit) stays well-defined -- 0 * Infinity would be
     * an indeterminate form we must not fabricate. */
    if (nv == 0 || nv == n || is_divergent(c) || is_lit_zero(c)) {
        expr_free(c);
        for (size_t i = 0; i < nv; i++) expr_free(var_factors[i]);
        free(var_factors);
        return NULL;
    }

    Expr* rest = (nv == 1)
        ? var_factors[0]
        : expr_new_function(expr_new_symbol(SYM_Times), var_factors, nv);
    free(var_factors);

    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* lim_rest = compute_limit(rest, &sub);
    expr_free(rest);
    if (!lim_rest || expr_contains(lim_rest, ctx->x) || is_indeterminate(lim_rest)) {
        expr_free(c);
        if (lim_rest) expr_free(lim_rest);
        return NULL;
    }
    return simp(mk_times(c, lim_rest));
}

/* ---------------------------------------------------------------------- */
/* Gruntz mrv-algorithm layer. Thin adapter around gruntz_limit(): the      */
/* engine works at a fixed limit point/direction, so we hand it the ctx's   */
/* variable, point, and direction. Only real directions are supported;      */
/* complex/branch-cut requests fall through. Returns a fresh Expr* or NULL. */
/* ---------------------------------------------------------------------- */
static Expr* layer_gruntz(Expr* f, LimitCtx* ctx) {
    int gdir;
    switch (ctx->dir) {
        case LIMIT_DIR_FROMABOVE: gdir =  1; break;
        case LIMIT_DIR_FROMBELOW: gdir = -1; break;
        case LIMIT_DIR_TWOSIDED:
        case LIMIT_DIR_REALS:     gdir =  0; break;
        default:                  return NULL; /* complex / imaginary: skip */
    }
    return gruntz_limit(f, ctx->x, ctx->point, gdir, ctx->depth);
}

/* ---------------------------------------------------------------------- */
/* Oscillatory normal-form layer (src/calculus/limit_osc.c).               */
/*                                                                         */
/* Decides the amplitude-modulated-oscillation class at +/-Infinity: sums   */
/* of c_j(x) E^(I theta_j(x)) with distinct real phases. Either the         */
/* oscillations provably wash out (a limit), or one provably survives (no   */
/* limit -> Indeterminate), or it abstains. It needs sub-limits of the      */
/* amplitudes, which it requests through this adapter so that our recursion */
/* depth and Direction bookkeeping stay in force.                          */
/* ---------------------------------------------------------------------- */
static Expr* osc_sublimit(Expr* g, void* vctx) {
    LimitCtx* outer = (LimitCtx*)vctx;
    LimitCtx sub = *outer;
    sub.method = LIMIT_M_AUTOMATIC;   /* sub-limits always get the full cascade */
    return compute_limit(g, &sub);
}

/* One side of a finite limit point: x = a + s/t with t -> +Infinity, so that
 * s = +1 walks down onto `a` from above and s = -1 from below. An oscillation
 * at a finite point (Sin[1/x] at 0) becomes an oscillation at infinity in t
 * with the very same normal form, so the whole analysis carries over. */
static Expr* osc_at_finite_side(Expr* f, LimitCtx* ctx, int side) {
    Expr* t_sym = mk_sym("$LimitOscT$");
    Expr* xsub  = simp(mk_fn2("Plus", expr_copy(ctx->point),
                              mk_fn2("Times", mk_int(side),
                                     mk_fn2("Power", expr_copy(t_sym), mk_int(-1)))));
    Expr* g = subst_eval(f, ctx->x, xsub);
    expr_free(xsub);

    Expr* inf = mk_sym("Infinity");
    LimitCtx sub = { t_sym, inf, LIMIT_DIR_TWOSIDED, ctx->depth, LIMIT_M_AUTOMATIC, ctx->assume };
    Expr* r = limit_oscillatory(g, t_sym, inf, osc_sublimit, &sub);
    expr_free(g);
    expr_free(inf);
    /* A residual $LimitOscT$ would be a bug, not an answer. */
    if (r && expr_contains(r, t_sym)) { expr_free(r); r = NULL; }
    expr_free(t_sym);
    return r;
}

/* ---------------------------------------------------------------------- */
/* Exponential-polynomial layer (src/calculus/limit_expoly.c).             */
/*                                                                         */
/* A rational function of atoms b^(k G(x)) with constant bases of any sign  */
/* or phase and one real scale G -> +/-Infinity: the geometric sum          */
/* (1 - r^n)/(1 - r) under -1 < r < 1, ((-2)^n + 1)/((-2)^n + 3). The       */
/* module compares moduli |b|^(k G) through the assumptions and asks this   */
/* adapter for the sub-limits of the atom-free coefficients.                */
/* ---------------------------------------------------------------------- */
static Expr* expoly_bound(Expr* g, void* vctx) {
    LimitCtx* ctx = (LimitCtx*)vctx;
    if (!contains_bounded_head(g)) return NULL;
    return magnitude_upper_bound(g, ctx->x, true);
}

/* ---------------------------------------------------------------------- */
/* Layer -- a unimodular factor times a vanishing product                  */
/*                                                                         */
/* c^g with a numeric |c| = 1 and a real exponent g has modulus 1 along a  */
/* real approach, whatever g does: (-1)^k, E^(I k), (-1)^(k^2).  A product */
/* U V of such factors with lim V = 0 is therefore 0 (|U V| = |V|).  The   */
/* remainder of an alternating Taylor partial sum is exactly this shape,   */
/* (-1)^k Pi^(2k+3) HypergeometricPFQ[{1}, {k + 5/2, k + 2}, -Pi^2/4] /    */
/* (2k + 3)!, and without the factor split the sign base sent it through  */
/* the exponential-polynomial and series machinery, which left the sine   */
/* partial sum at Pi held and the cosine one held after 20 s (issue #322). */
/* Only a vanishing V decides anything; any other limit of V is left to   */
/* the cascade (a unimodular factor times a nonzero limit oscillates or    */
/* not, depending on g).                                                  */
/* ---------------------------------------------------------------------- */
static bool lim_real_valued(Expr* e, Expr* x);
static bool lim_is_unimodular_factor(Expr* e, Expr* x) {
    if (!head_is(e, SYM_Power) || e->data.function.arg_count != 2) return false;
    Expr* c = e->data.function.args[0];
    Expr* g = e->data.function.args[1];
    if (free_of(g, x) || !free_of(c, x) || !lim_real_valued(g, x)) return false;
    if (!expr_is_numeric_quantity(c) || is_divergent(c)) return false;
    Expr* d = simp(mk_fn2("Plus", mk_fn1("Abs", expr_copy(c)), mk_int(-1)));
    bool one = d && is_lit_zero(d);
    if (d) expr_free(d);
    return one;
}

static Expr* layer_unimodular_vanishing(Expr* f, LimitCtx* ctx);

/* A Plus with such vanishing summands: lim (A + B) = lim A when B -> 0, so
 * the vanishing summands are dropped before the rest is asked for, ahead
 * of the special-function layer, which would otherwise expand the whole
 * sum (Stirling for the factorial, the PFQ remainder) and pay seconds for
 * the -1 + (-1)^k Pi^(2k+2) .../(2k+2)! of the cosine partial sum. */
static Expr* lim_drop_unimodular_vanishing(Expr* f, LimitCtx* ctx) {
    size_t n = f->data.function.arg_count, nk = 0;
    Expr** keep = (Expr**)malloc(n * sizeof(Expr*));
    bool dropped = false;
    for (size_t i = 0; i < n; i++) {
        Expr* t = f->data.function.args[i];
        Expr* z = head_is(t, SYM_Times) ? layer_unimodular_vanishing(t, ctx) : NULL;
        if (z) { expr_free(z); dropped = true; continue; }
        keep[nk++] = expr_copy(t);
    }
    if (!dropped) {
        for (size_t i = 0; i < nk; i++) expr_free(keep[i]);
        free(keep);
        return NULL;
    }
    Expr* rest = nk == 0 ? mk_int(0)
               : nk == 1 ? keep[0]
               : expr_new_function(expr_new_symbol(SYM_Plus), keep, nk);
    free(keep);
    Expr* re = simp(rest);
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(re, &sub);
    expr_free(re);
    return r;
}

static Expr* layer_unimodular_vanishing(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point) && !is_neg_infinity(ctx->point)) return NULL;
    if (ctx->dir == LIMIT_DIR_COMPLEX || ctx->dir == LIMIT_DIR_IMAGINARY) return NULL;
    if (head_is(f, SYM_Plus)) return lim_drop_unimodular_vanishing(f, ctx);
    if (!head_is(f, SYM_Times)) return NULL;
    size_t n = f->data.function.arg_count, nu = 0;
    Expr** rest = (Expr**)malloc(n * sizeof(Expr*));
    size_t nr = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* a = f->data.function.args[i];
        if (lim_is_unimodular_factor(a, ctx->x)) nu++;
        else rest[nr++] = expr_copy(a);
    }
    if (nu == 0 || nr == 0) {
        for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
        free(rest);
        return NULL;
    }
    Expr* v = nr == 1 ? rest[0] : expr_new_function(expr_new_symbol(SYM_Times), rest, nr);
    free(rest);
    Expr* ve = simp(v);
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* lv = compute_limit(ve, &sub);
    expr_free(ve);
    bool zero = lv && is_lit_zero(lv);
    if (lv) expr_free(lv);
    return zero ? mk_int(0) : NULL;
}

static Expr* layer_exp_polynomial(Expr* f, LimitCtx* ctx) {
    int side;
    switch (ctx->dir) {
        case LIMIT_DIR_FROMABOVE: side = +1; break;
        case LIMIT_DIR_FROMBELOW: side = -1; break;
        case LIMIT_DIR_TWOSIDED:
        case LIMIT_DIR_REALS:     side =  0; break;
        default:                  return NULL;   /* complex approach */
    }
    if (ctx->depth >= LIMIT_MAX_DEPTH - 2) return NULL;
    return limit_expoly(f, ctx->x, ctx->point, side, ctx->assume != NULL,
                        osc_sublimit, expoly_bound, ctx);
}

static Expr* layer_oscillatory(Expr* f, LimitCtx* ctx) {
    if (ctx->dir == LIMIT_DIR_COMPLEX || ctx->dir == LIMIT_DIR_IMAGINARY)
        return NULL;   /* the whole analysis is on the real line */

    if (is_infinity_sym(ctx->point) || is_neg_infinity(ctx->point))
        return limit_oscillatory(f, ctx->x, ctx->point, osc_sublimit, ctx);

    /* Finite point: reduce to +Infinity through x = a +/- 1/t. Only a real
     * numeric point makes the two "sides" meaningful. */
    if (!expr_is_numeric_like(ctx->point) || head_is(ctx->point, SYM_Complex))
        return NULL;
    if (ctx->depth >= LIMIT_MAX_DEPTH - 1) return NULL;
    /* Nothing can oscillate when every phase has a finite value at the point;
     * building the normal form (TrigToExp + Expand of all of f) would then
     * only cost -- 20 s on a sum of nested Sin/Tan compositions at 0. */
    if (!limit_osc_may_oscillate_at(f, ctx->x, ctx->point)) return NULL;

    if (ctx->dir == LIMIT_DIR_FROMABOVE) return osc_at_finite_side(f, ctx, +1);
    if (ctx->dir == LIMIT_DIR_FROMBELOW) return osc_at_finite_side(f, ctx, -1);

    /* Two-sided: both sides must exist and agree. Indeterminate on either
     * side settles it immediately -- that side already has no limit. */
    Expr* up = osc_at_finite_side(f, ctx, +1);
    if (!up) return NULL;
    if (is_indeterminate(up)) return up;
    Expr* down = osc_at_finite_side(f, ctx, -1);
    if (!down) { expr_free(up); return NULL; }
    if (is_indeterminate(down)) { expr_free(up); return down; }
    bool agree = expr_eq(up, down);
    expr_free(down);
    if (agree) return up;
    expr_free(up);
    return mk_sym("Indeterminate");
}

/* ---------------------------------------------------------------------- */
/* Top-level dispatch                                                      */
/* ---------------------------------------------------------------------- */
/* Group G -- one-sided limit of a step function at an integer point.
 *
 * Floor/Ceiling/Round/IntegerPart/FractionalPart are on the discontinuous-head
 * list, so compute_limit's opaque-head gate otherwise refuses them outright
 * (even for a literal-integer point) and continuous substitution would silently
 * pick one side of the jump. This handler, run before both gates, resolves
 * H[g] when the inner one-sided limit m = lim g is an integer (literal, or
 * assume_known_integer for a symbolic point a in Integers) and g approaches m
 * from a determinable side. Jump table (approaching integer m):
 *     Floor:          below m-1, above m
 *     Ceiling:        below m,   above m+1
 *     Round:          m          (continuous at integers)
 *     FractionalPart: below 1,   above 0
 *     IntegerPart:    like Floor for m>0, like Ceiling for m<0, 0 at m==0
 * One-sided only; a non-integer m, undeterminable side, or unknown-sign m (for
 * IntegerPart) all abstain -> NULL (today's unevaluated result preserved). */
static Expr* try_step_function_onesided(Expr* f, LimitCtx* ctx) {
    if (ctx->dir != LIMIT_DIR_FROMABOVE && ctx->dir != LIMIT_DIR_FROMBELOW)
        return NULL;
    if (!f || f->type != EXPR_FUNCTION) return NULL;
    if (f->data.function.head->type != EXPR_SYMBOL) return NULL;
    if (f->data.function.arg_count != 1) return NULL;
    const char* hn = f->data.function.head->data.symbol.name;
    bool is_floor = hn == SYM_Floor;
    bool is_ceil  = hn == SYM_Ceiling;
    bool is_round = hn == SYM_Round;
    bool is_frac  = hn == SYM_FractionalPart;
    bool is_ipart = hn == SYM_IntegerPart;
    bool is_sign  = hn == SYM_Sign;
    bool is_step  = hn == SYM_UnitStep || hn == SYM_HeavisideTheta;
    if (!(is_floor || is_ceil || is_round || is_frac || is_ipart || is_sign || is_step))
        return NULL;

    Expr* g = f->data.function.args[0];
    if (!expr_contains(g, ctx->x)) return NULL;   /* constant arg: nothing to do */

    /* Sign / UnitStep / HeavisideTheta jump only where g crosses 0: one-sided,
     * the value is the head at the sign of g on that side -- Sign[x] from
     * above is 1, UnitStep[x] from below is 0 (audit Limit#1). */
    if (is_sign || is_step) {
        int side = sign_near_point(g, ctx);
        if (side == 0) return NULL;
        if (is_sign) return mk_int(side > 0 ? 1 : -1);
        return mk_int(side > 0 ? 1 : 0);
    }

    /* Inner one-sided limit m of g; must be an integer (literal or assumed). */
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* gc = expr_copy(g);
    Expr* m = compute_limit(gc, &sub);
    expr_free(gc);                       /* compute_limit does not take ownership */
    if (!m) return NULL;
    bool m_int = (m->type == EXPR_INTEGER) || (m->type == EXPR_BIGINT) ||
                 (ctx->assume && assume_known_integer(ctx->assume, m));
    if (!m_int || expr_contains(m, ctx->x)) { expr_free(m); return NULL; }

    /* Side at which g approaches m (sign of g - m near the point). */
    Expr* gm = simp(mk_fn2("Plus", expr_copy(g), mk_neg(expr_copy(m))));
    int side = sign_near_point(gm, ctx);
    expr_free(gm);
    if (side == 0) { expr_free(m); return NULL; }
    bool from_below = (side < 0);

    if (is_round) return m;                         /* continuous at integers */
    if (is_frac) { expr_free(m); return from_below ? mk_int(1) : mk_int(0); }
    if (is_floor)
        return from_below ? simp(mk_fn2("Plus", m, mk_int(-1))) : m;
    if (is_ceil)
        return from_below ? m : simp(mk_fn2("Plus", m, mk_int(1)));
    /* IntegerPart truncates toward zero: the jump depends on sign(m). */
    if (m->type == EXPR_INTEGER && m->data.integer == 0) { expr_free(m); return mk_int(0); }
    int sm = literal_sign_ctx(m, ctx->assume);
    if (sm > 0) return from_below ? simp(mk_fn2("Plus", m, mk_int(-1))) : m;
    if (sm < 0) return from_below ? m : simp(mk_fn2("Plus", m, mk_int(1)));
    expr_free(m);
    return NULL;                                    /* unknown-sign m: abstain */
}

/* Replace every HeavisideTheta[g] / UnitStep[g] / Sign[g] (g depending on x)
 * that is locally constant at the limit point by that constant: the inner
 * limit of g is a nonzero real or +-Infinity (a point of continuity), or 0
 * approached from one known side. Limit[HeavisideTheta[x], x -> Infinity] = 1,
 * Limit[HeavisideTheta[x - 1], x -> 2] = 1 and the one-sided
 * Limit[HeavisideTheta[x], x -> 0, Direction -> -1] = 1
 * (HeavisideTheta#2 of the 2026-11 audit). Owned result; *changed set when a
 * step was replaced. */
static Expr* replace_locally_constant_steps(Expr* e, LimitCtx* ctx, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    const char* hn = e->data.function.head->type == EXPR_SYMBOL
                   ? e->data.function.head->data.symbol.name : NULL;
    if (n == 1 && hn && (hn == SYM_HeavisideTheta || hn == SYM_UnitStep || hn == SYM_Sign)
        && expr_contains(e->data.function.args[0], ctx->x)) {
        Expr* g = e->data.function.args[0];
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* gc = expr_copy(g);
        Expr* m = compute_limit(gc, &sub);
        expr_free(gc);
        int sg = 0;
        if (m && !expr_contains(m, ctx->x)) {
            if (is_infinity_sym(m)) sg = 1;
            else if (is_neg_infinity(m)) sg = -1;
            else if (is_lit_zero(m)) sg = sign_near_point(g, ctx);
            else sg = literal_sign(m);
        }
        if (m) expr_free(m);
        if (sg != 0) {
            *changed = true;
            if (hn == SYM_Sign) return mk_int(sg);
            return mk_int(sg > 0 ? 1 : 0);
        }
        return expr_copy(e);
    }
    /* Integer-step heads Floor / Ceiling / Round / IntegerPart are locally
     * constant too: at a point where the inner limit m is a real number off
     * the jump set (an integer; a half-integer for Round), on both sides, with
     * the value H[m]; at a jump, on the one side of a directed limit, with the
     * value try_step_function_onesided reads off the jump table.  Replacing
     * them where they sit (not only as the whole expression) is what lets a
     * SUM through a step close: the continuous Weierstrass antiderivative
     * (2/Sqrt[3]) ArcTan[Tan[x/2]/Sqrt[3]] + (2 Pi/Sqrt[3]) Floor[(x - Pi)/(2 Pi)]
     * at x -> 3 Pi from below, the endpoint Newton-Leibniz needs for
     * 1/(2 + Cos[x]) on [0, 3 Pi].  (FractionalPart is not locally constant.) */
    if (n == 1 && hn && (hn == SYM_Floor || hn == SYM_Ceiling || hn == SYM_Round ||
                         hn == SYM_IntegerPart)
        && expr_contains(e->data.function.args[0], ctx->x)) {
        Expr* v = NULL;
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* gc = expr_copy(e->data.function.args[0]);
        Expr* m = compute_limit(gc, &sub);
        expr_free(gc);
        if (m && !expr_contains(m, ctx->x) && !is_divergent(m)) {
            /* m off the jump set: a real number whose distance to the
             * nearest jump is not a rounding residue */
            Expr* nm = simp(mk_fn1("N", expr_copy(m)));
            double dv = 0.0;
            bool num = nm && (nm->type == EXPR_REAL || nm->type == EXPR_INTEGER);
            if (num) dv = nm->type == EXPR_REAL ? nm->data.real : (double)nm->data.integer;
            if (nm) expr_free(nm);
            double off = (hn == SYM_Round) ? dv - 0.5 : dv;
            if (num && isfinite(dv) && fabs(off - floor(off + 0.5)) > 1e-9) {
                Expr* hv = simp(mk_fn1(hn, expr_copy(m)));
                if (hv && (hv->type == EXPR_INTEGER || hv->type == EXPR_BIGINT)) v = hv;
                else if (hv) expr_free(hv);
            }
        }
        if (m) expr_free(m);
        if (!v) v = try_step_function_onesided(e, ctx);
        if (v && (v->type == EXPR_INTEGER || v->type == EXPR_BIGINT)) {
            *changed = true;
            return v;
        }
        if (v) expr_free(v);
        return expr_copy(e);
    }
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    bool any = false;
    for (size_t i = 0; i < n; i++) {
        bool c = false;
        a[i] = replace_locally_constant_steps(e->data.function.args[i], ctx, &c);
        any |= c;
    }
    if (!any) {
        for (size_t i = 0; i < n; i++) expr_free(a[i]);
        free(a);
        return expr_copy(e);
    }
    *changed = true;
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

/* `f` is a Times with exactly one Floor/Ceiling/Round/IntegerPart[g] factor
 * whose argument g -> +/-Infinity, and the product of the OTHER factors -> 0.
 * Then the O(1) step error washes out and H[g] ~ g: replace it and recurse.
 * (Floor[x/a] a/x -> 1, x Floor[a/x] -> a, Floor[a x]/(a x) -> 1.) The rest->0
 * gate is what keeps `Floor[x] - x` — which oscillates — from folding to 0. */
static Expr* try_step_asymptotic(Expr* f, LimitCtx* ctx) {
    if (!head_is(f, SYM_Times)) return NULL;
    size_t n = f->data.function.arg_count;
    int idx = -1;
    for (size_t i = 0; i < n; i++) {
        Expr* fi = f->data.function.args[i];
        if ((head_name_is(fi, "Floor", 1) || head_name_is(fi, "Ceiling", 1) ||
             head_name_is(fi, "Round", 1) || head_name_is(fi, "IntegerPart", 1)) &&
            expr_contains(fi, ctx->x)) {
            if (idx >= 0) return NULL;      /* more than one: bail */
            idx = (int)i;
        }
    }
    if (idx < 0) return NULL;
    Expr* g = f->data.function.args[idx]->data.function.args[0];

    LimitCtx s1 = *ctx; s1.depth += 1;
    Expr* gc = expr_copy(g);
    Expr* lg = compute_limit(gc, &s1); expr_free(gc);
    /* g -> infinite magnitude in any direction (incl. ComplexInfinity for a
     * two-sided a/x): |Floor[g] - g| < 1, and the rest->0 gate below makes that
     * bounded error vanish regardless of direction. Indeterminate is excluded. */
    bool ginf = lg && (is_infinity_sym(lg) || is_neg_infinity(lg) ||
                       is_complex_infinity(lg) || is_directed_infinity(lg));
    if (lg) expr_free(lg);
    if (!ginf) return NULL;

    Expr* rest = mk_int(1);
    for (size_t i = 0; i < n; i++)
        if ((int)i != idx) rest = mk_times(rest, expr_copy(f->data.function.args[i]));
    rest = simp(rest);
    LimitCtx s2 = *ctx; s2.depth += 1;
    Expr* rc = expr_copy(rest);
    Expr* lr = compute_limit(rc, &s2); expr_free(rc); expr_free(rest);
    bool rzero = lr && is_lit_zero(lr);
    if (lr) expr_free(lr);
    if (!rzero) return NULL;

    Expr* f2 = subst_eval(f, f->data.function.args[idx], g);
    LimitCtx s3 = *ctx; s3.depth += 1;
    Expr* r = compute_limit(f2, &s3);
    expr_free(f2);
    return r;
}

/* `f` is a Times with a FractionalPart[g] factor (bounded in [0,1)) and the
 * product of the other factors -> 0; the whole product -> 0. */
static Expr* try_bounded_opaque_vanishing(Expr* f, LimitCtx* ctx) {
    if (!head_is(f, SYM_Times)) return NULL;
    size_t n = f->data.function.arg_count;
    int idx = -1;
    for (size_t i = 0; i < n; i++) {
        Expr* fi = f->data.function.args[i];
        if (head_name_is(fi, "FractionalPart", 1) && expr_contains(fi, ctx->x)) {
            if (idx >= 0) return NULL;
            idx = (int)i;
        }
    }
    if (idx < 0) return NULL;
    Expr* rest = mk_int(1);
    for (size_t i = 0; i < n; i++)
        if ((int)i != idx) rest = mk_times(rest, expr_copy(f->data.function.args[i]));
    rest = simp(rest);
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* rc = expr_copy(rest);
    Expr* lr = compute_limit(rc, &sub); expr_free(rc); expr_free(rest);
    bool rzero = lr && is_lit_zero(lr);
    if (lr) expr_free(lr);
    return rzero ? mk_int(0) : NULL;
}

/* Mod[a, x] with a free of x and provably >= 0, at x -> +Infinity: for x > a
 * (eventually true) a mod x = a, so the limit is a. */
static Expr* try_mod_at_infinity(Expr* f, LimitCtx* ctx) {
    if (!is_infinity_sym(ctx->point)) return NULL;
    Expr* m = find_fn_subterm(f, "Mod", 2, ctx->x);
    if (!m) return NULL;
    Expr* a = m->data.function.args[0];
    Expr* mod = m->data.function.args[1];
    if (!free_of(a, ctx->x) || !expr_eq(mod, ctx->x)) return NULL;
    bool a_nonneg = literal_sign(a) > 0 ||
                    (a->type == EXPR_INTEGER && a->data.integer == 0) ||
                    (ctx->assume && assume_known_nonneg(ctx->assume, a));
    if (!a_nonneg) return NULL;
    Expr* f2 = subst_eval(f, m, a);
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(f2, &sub);
    expr_free(f2);
    return r;
}

/* Heads h with h(u) ~ u as u -> 0 (leading Taylor coefficient 1). */
static bool is_linearizable_head(Expr* e) {
    return head_name_is(e, "Sin", 1) || head_name_is(e, "Tan", 1) ||
           head_name_is(e, "Sinh", 1) || head_name_is(e, "Tanh", 1) ||
           head_name_is(e, "ArcSin", 1) || head_name_is(e, "ArcTan", 1) ||
           head_name_is(e, "ArcSinh", 1) || head_name_is(e, "ArcTanh", 1);
}

/* First H[g] with H in the ~identity family and g -> 0 (g contains x) that is
 * a MULTIPLICATIVE factor of e: reached through Times arguments and the bases
 * of x-free powers only.  There H[g] = g (1 + o(1)) carries over to the
 * limit; inside a sum it does not -- the dropped o(g) can be the leading
 * term after cancellation, and Sin[x]^2 + Cos[x]^2 - 1 linearized to x^2 +
 * Cos[x]^2 - 1 made Limit[(Sin[x]^2 + Cos[x]^2 - 1)/x^5, x -> 0] come out
 * ComplexInfinity instead of 0. */
static Expr* find_linearizable(Expr* e, LimitCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        if (!free_of(e->data.function.args[1], ctx->x)) return NULL;
        return find_linearizable(e->data.function.args[0], ctx);
    }
    if (is_linearizable_head(e) && expr_contains(e->data.function.args[0], ctx->x)) {
        Expr* g = e->data.function.args[0];
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* gc = expr_copy(g);
        Expr* lg = compute_limit(gc, &sub); expr_free(gc);
        bool zero = lg && is_lit_zero(lg);
        if (lg) expr_free(lg);
        if (zero) return e;
        return NULL;
    }
    if (!head_is(e, SYM_Times)) return NULL;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* r = find_linearizable(e->data.function.args[i], ctx);
        if (r) return r;
    }
    return NULL;
}

/* Small-argument linearization: replace an H[g] (H ~ identity at 0) whose
 * argument g -> 0 by its leading term g, then recurse. Closes shapes with a
 * SYMBOLIC vanishing argument that Series cannot expand (x^a Sin[b/x^a] -> b,
 * x^a Sin[b/x^c] -> 0 for c > a). A LATE fallback: placed after Series /
 * L'Hospital so it never pre-empts an exact expansion (and so an adversarial
 * sub-leading probe like (Sin[x]-x)/x^3 is resolved by Series first, not here).
 * Dropping the O(g^3) tail is sound for the limit -- it vanishes relative to
 * the leading term -- for a multiplicative factor (see find_linearizable). */
static Expr* layer_small_arg_linearize(Expr* f, LimitCtx* ctx) {
    Expr* h = find_linearizable(f, ctx);
    if (!h) return NULL;
    Expr* f2 = subst_eval(f, h, h->data.function.args[0]);
    if (!f2 || expr_eq(f2, f)) { if (f2) expr_free(f2); return NULL; }
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(f2, &sub);
    expr_free(f2);
    return r;
}

/* L'Hopital at a finite SYMBOLIC point, for a 0/0 quotient whose zeros are
 * visible only under the assumptions (radicals of the parameters):
 * (-a (a^2 x)^(1/3) + Sqrt[2 a^3 x - x^4])/(a - (a x^3)^(1/4)) at x -> a, a > 0.
 * Series cannot expand those radicals around a symbolic point (it returns
 * Indeterminate + O[t]); differentiating N and D, up to three times, until
 * D^(k)(point) is nonzero (Simplify under the ambient assumptions) gives
 * N^(k)(point)/D^(k)(point) = 16 a/9.  Declines on anything else. */
static Expr* layer_lhopital_symbolic(Expr* f, LimitCtx* ctx) {
    if (is_infinity_sym(ctx->point) || is_neg_infinity(ctx->point)
        || is_complex_infinity(ctx->point)) return NULL;
    if (is_numeric_literal_point(ctx->point) || !lim_has_branch_atom(f)) return NULL;
    Expr* tog = simp(mk_fn1("Together", expr_copy(f)));
    Expr* num = simp(mk_fn1("Numerator", expr_copy(tog)));
    Expr* den = simp(mk_fn1("Denominator", tog));
    Expr* out = NULL;
    for (int k = 0; k < 3 && !out; k++) {
        Expr* nk = subst_eval(num, ctx->x, ctx->point);
        Expr* dk = subst_eval(den, ctx->x, ctx->point);
        bool nz = den_vanishes_at(nk), dz = den_vanishes_at(dk);
        bool bad = is_divergent(nk) || is_divergent(dk);
        if (bad || (k == 0 && !(nz && dz))) {
            expr_free(nk); expr_free(dk);
            break;
        }
        if (!dz) {
            Expr* q = simp(mk_fn1("Simplify", mk_fn2("Divide", nk, dk)));
            if (q && !is_divergent(q) && !expr_contains(q, ctx->x)) out = q;
            else if (q) expr_free(q);
            break;
        }
        expr_free(nk); expr_free(dk);
        if (!nz) break;                              /* c/0: not this layer */
        Expr* n1 = simp(mk_fn2("D", num, expr_copy(ctx->x)));
        Expr* d1 = simp(mk_fn2("D", den, expr_copy(ctx->x)));
        num = n1; den = d1;
    }
    expr_free(num); expr_free(den);
    return out;
}

/* ---------------------------------------------------------------------- */
/* Layer -- degenerate constant powers and infinite constant factors       */
/*                                                                         */
/* A power c^e(x) whose base c is a constant 0 or infinity is not a        */
/* continuous function of its exponent: for every exponent with Re e != 0  */
/* it is LOCALLY CONSTANT,                                                 */
/*     0^e        = 0 (Re e > 0),   ComplexInfinity (Re e < 0),            */
/*     Infinity^e = Infinity (e real > 0, else ComplexInfinity for         */
/*                  Re e > 0),      0 (Re e < 0),                          */
/* and undefined (Indeterminate) on Re e = 0.  Likewise an infinite        */
/* constant times g(x) is the constant infinity in direction Sign[g]       */
/* wherever g != 0.  Nothing in the analytic cascade knows this: the       */
/* log reduction reads 0^t as Exp[t Log[0]] = Exp[-(t Infinity)], Series   */
/* differentiates 0^t into 1 - Infinity t + ..., and substitution meets    */
/* 0^0 -- so Limit[0^t, t -> 0] was 1 from every direction (issue #151),   */
/* where the answer is 0 from above, ComplexInfinity from below and        */
/* Indeterminate two-sided.                                                */
/*                                                                         */
/* The layer decides the sign of Re e (of g) on the approach side, swaps   */
/* the node for its constant value there -- which IS the function on a     */
/* one-sided punctured neighbourhood, so the swap is exact -- and takes    */
/* the limit of what is left.  Two-sided limits at a finite point take     */
/* both sides and agree only if they do.  A node whose side sign cannot    */
/* be decided stops the cascade (unevaluated): every layer below would     */
/* read it as an ordinary analytic power and answer wrongly.  The one      */
/* exception is a symbolic exponent limit e0 (a parameter, 0^(x + y) at    */
/* x -> 0): the power is then c^e0 for every e0 off Re e0 = 0, the         */
/* generic answer, as for any parameter.                                   */
/* ---------------------------------------------------------------------- */

/* An x-free constant 0 (exact or inexact) or infinity of any direction. */
static bool dp_degenerate_const(Expr* c) {
    return is_lit_zero(c) || is_infinity_sym(c) || is_neg_infinity(c) ||
           is_complex_infinity(c) || is_directed_infinity(c);
}

/* An infinite factor of a product: Infinity, ComplexInfinity, or
 * DirectedInfinity[d] (a scaled infinity is split into its factors). */
static bool dp_infinite_factor(Expr* a) {
    return is_infinity_sym(a) || is_complex_infinity(a) ||
           head_is(a, SYM_DirectedInfinity);
}

/* True for c^e with c a degenerate constant and e depending on x. */
static bool dp_is_power_node(Expr* e, Expr* x) {
    return head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
           free_of(e->data.function.args[0], x) &&
           dp_degenerate_const(e->data.function.args[0]) &&
           !free_of(e->data.function.args[1], x);
}

/* True for a product holding an infinite constant factor and a factor
 * depending on x. */
static bool dp_is_times_node(Expr* e, Expr* x) {
    if (!head_is(e, SYM_Times) || free_of(e, x)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dp_infinite_factor(e->data.function.args[i])) return true;
    return false;
}

/* True for b(x)^E with E the constant Infinity or -Infinity: by |b| against
 * 1 (and the sign of b) it is locally 0, Infinity or ComplexInfinity. */
static bool dp_is_infexp_node(Expr* e, Expr* x) {
    return head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
           !free_of(e->data.function.args[0], x) &&
           (is_infinity_sym(e->data.function.args[1]) ||
            is_neg_infinity(e->data.function.args[1]));
}

/* The innermost degenerate node of e (borrowed), or NULL. */
static Expr* dp_find(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, x)) return NULL;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* n = dp_find(e->data.function.args[i], x);
        if (n) return n;
    }
    if (dp_is_power_node(e, x) || dp_is_times_node(e, x) || dp_is_infexp_node(e, x)) return e;
    return NULL;
}

/* A copy of e with every occurrence of node replaced by val (copied). */
static Expr* dp_replace(Expr* e, Expr* node, Expr* val) {
    if (expr_eq(e, node)) return expr_copy(val);
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = dp_replace(e->data.function.args[i], node, val);
    Expr* r = expr_new_function(dp_replace(e->data.function.head, node, val), a, n);
    free(a);
    return r;
}

/* True iff e holds the imaginary unit or a Complex literal. */
static bool dp_has_complex(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Complex)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dp_has_complex(e->data.function.args[i])) return true;
    return false;
}

/* True iff e holds a symbol other than x that is not a numeric constant. */
static bool dp_has_param(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name != x->data.symbol.name &&
               !expr_is_numeric_quantity(e);
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dp_has_param(e->data.function.args[i], x)) return true;
    return false;
}

/* Re e for real x (owned), or NULL when it cannot be formed soundly: e is
 * its own real part when it holds no imaginary unit (a parameter is then
 * decided only through an assumption that makes it real); with an imaginary
 * unit and no parameter, ComplexExpand under x real. */
static Expr* dp_real_part(Expr* e, Expr* x) {
    if (!dp_has_complex(e)) return expr_copy(e);
    if (dp_has_param(e, x)) return NULL;
    Expr* re = simp(mk_fn2("Refine", mk_fn1("ComplexExpand", mk_fn1("Re", expr_copy(e))),
                           mk_fn2("Element", expr_copy(x), mk_sym("Reals"))));
    if (re && dp_has_complex(re)) { expr_free(re); return NULL; }
    return re;
}

/* The one-sided context of side s (+1 above, -1 below); at an infinite
 * point the approach is already one-sided and the direction is kept. */
static LimitCtx dp_side_ctx(LimitCtx* ctx, int s) {
    LimitCtx sub = *ctx;
    sub.depth += 1;
    if (!is_divergent(ctx->point)) sub.dir = s > 0 ? LIMIT_DIR_FROMABOVE : LIMIT_DIR_FROMBELOW;
    return sub;
}

/* Sign of a real-valued g on the approach side (+1 / -1; 0 undecided), from
 * its leading behaviour: the first k with g / d^k tending to a nonzero
 * constant or an infinity, d the positive infinitesimal of the approach
 * (s (x - x0), or 1/|x| at an infinite point).  The k = 0 limit (g's own,
 * owned) is handed back through *lim0 when lim0 is not NULL. */
static int dp_side_sign(Expr* g, LimitCtx* ctx, int s, Expr** lim0) {
    if (lim0) *lim0 = NULL;
    LimitCtx sub = dp_side_ctx(ctx, s);
    Expr* d;
    if (is_infinity_sym(ctx->point))      d = mk_fn2("Power", expr_copy(ctx->x), mk_int(-1));
    else if (is_neg_infinity(ctx->point)) d = mk_neg(mk_fn2("Power", expr_copy(ctx->x), mk_int(-1)));
    else if (is_divergent(ctx->point))    return 0;
    else d = mk_times(mk_int(s), mk_fn2("Plus", expr_copy(ctx->x), mk_neg(expr_copy(ctx->point))));
    d = simp(d);
    int sign = 0;
    for (int k = 0; k <= 6; k++) {
        Expr* q = k == 0 ? expr_copy(g)
                         : simp(mk_times(expr_copy(g), mk_fn2("Power", expr_copy(d), mk_int(-k))));
        Expr* c = compute_limit(q, &sub);
        expr_free(q);
        if (!c) break;
        if (expr_contains(c, ctx->x)) { expr_free(c); break; }
        if (k == 0 && lim0) *lim0 = expr_copy(c);
        if (is_lit_zero(c)) { expr_free(c); continue; }
        if (is_infinity_sym(c)) sign = +1;
        else if (is_neg_infinity(c)) sign = -1;
        else if (!is_divergent(c)) sign = literal_sign_ctx(c, ctx->assume);
        expr_free(c);
        break;
    }
    expr_free(d);
    return sign;
}

/* x-free, finite, not a literal zero, and holding a parameter: the generic
 * value of an exponent (or factor) limit whose sign no assumption decides. */
static bool dp_generic_param(Expr* v, Expr* x) {
    return v && !expr_contains(v, x) && !is_divergent(v) && !is_lit_zero(v) &&
           dp_has_param(v, x);
}

/* The constant value of the degenerate node on side s (owned), or NULL when
 * the side sign is undecided.  *generic is set when the value is the
 * symbolic c^e0 / c e0 of an undecided parameter (see the section comment),
 * which the caller holds behind a placeholder: the cascade would otherwise
 * discard the 0^e0 husk as unresolved (lim_resolve_zero_power_husk). */
static Expr* dp_node_value(Expr* node, LimitCtx* ctx, int s, bool* generic) {
    *generic = false;
    Expr* x = ctx->x;
    if (dp_is_infexp_node(node, x)) {
        /* b^(+-Infinity) for real b: the representative +-2 (|b| > 1) or
         * +-1/2 (|b| < 1) raised to the same infinity has its value. */
        Expr* b = node->data.function.args[0];
        Expr* E = node->data.function.args[1];
        if (dp_has_complex(b) || dp_find(b, x)) return NULL;
        Expr* m = simp(mk_fn2("Plus", mk_fn2("Power", expr_copy(b), mk_int(2)), mk_int(-1)));
        int sm = dp_side_sign(m, ctx, s, NULL);
        expr_free(m);
        if (sm == 0) return NULL;
        bool to_inf = is_infinity_sym(E);
        int sb = 1;
        if ((to_inf && sm > 0) || (!to_inf && sm < 0)) {
            sb = dp_side_sign(b, ctx, s, NULL);
            if (sb == 0) return NULL;
        }
        Expr* rep = sm > 0 ? mk_int(2 * sb)
                           : mk_fn2("Rational", mk_int(sb), mk_int(2));
        return simp(mk_fn2("Power", simp(rep), expr_copy(E)));
    }
    if (head_is(node, SYM_Power)) {
        Expr* c = node->data.function.args[0];
        Expr* e = node->data.function.args[1];
        if (dp_find(e, x)) return NULL;             /* nested degenerate: decline */
        Expr* re = dp_real_part(e, x);
        if (!re) return NULL;
        if (is_lit_zero(re)) { expr_free(re); return mk_sym("Indeterminate"); }
        Expr* re0 = NULL;
        int sg = dp_side_sign(re, ctx, s, &re0);
        expr_free(re);
        if (sg == 0) {
            /* A parameter exponent limit off the imaginary axis: c^e0. */
            Expr* v = NULL;
            if (dp_generic_param(re0, x)) {
                LimitCtx sub = dp_side_ctx(ctx, s);
                Expr* e0 = compute_limit(e, &sub);
                if (dp_generic_param(e0, x)) {
                    v = mk_fn2("Power", expr_copy(c), e0);
                    *generic = true;
                } else if (e0) expr_free(e0);
            }
            if (re0) expr_free(re0);
            return v;
        }
        if (re0) expr_free(re0);
        bool real_e = !dp_has_complex(e);
        if (is_lit_zero(c)) {
            if (sg < 0) return mk_sym("ComplexInfinity");
            return c->type == EXPR_REAL ? expr_new_real(0.0) : mk_int(0);
        }
        if (sg < 0) return mk_int(0);
        if (is_infinity_sym(c) && real_e) return mk_sym("Infinity");
        return mk_sym("ComplexInfinity");
    }
    /* c1 ... ck g(x) with an infinite constant among the ci. */
    size_t n = node->data.function.arg_count, nk = 0, ng = 0;
    Expr** kf = (Expr**)malloc(n * sizeof(Expr*));
    Expr** gf = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        Expr* a = node->data.function.args[i];
        if (free_of(a, x)) kf[nk++] = expr_copy(a); else gf[ng++] = expr_copy(a);
    }
    Expr* k = expr_new_function(mk_sym("Times"), kf, nk);
    Expr* g = simp(expr_new_function(mk_sym("Times"), gf, ng));
    free(kf); free(gf);
    Expr* v = NULL;
    if (!dp_find(g, x)) {
        /* g's own limit fixes the direction when it is not 0 (a continuous
         * nonzero factor, or another infinity); only a vanishing g needs its
         * side sign, and then g must be real. */
        LimitCtx sub = dp_side_ctx(ctx, s);
        Expr* g0 = compute_limit(g, &sub);
        if (g0 && !expr_contains(g0, x) && !is_indeterminate(g0) && !is_lit_zero(g0)) {
            if (!is_divergent(g0) && dp_has_param(g0, x) &&
                literal_sign_ctx(g0, ctx->assume) == 0)
                *generic = true;
            v = simp(mk_times(expr_copy(k), expr_copy(g0)));
        } else if (g0 && is_lit_zero(g0) && !dp_has_complex(g)) {
            int sg = dp_side_sign(g, ctx, s, NULL);
            if (sg != 0) v = simp(mk_times(expr_copy(k), mk_int(sg)));
        }
        if (g0) expr_free(g0);
    }
    expr_free(k); expr_free(g);
    return v;
}

/* The limit from side s of f with its degenerate node swapped for its
 * value there; NULL when undecided. */
static Expr* dp_one_side(Expr* f, Expr* node, LimitCtx* ctx, int s) {
    bool generic = false;
    Expr* val = dp_node_value(node, ctx, s, &generic);
    if (!val) return NULL;
    Expr* ph = NULL;
    if (generic) {
        char name[48];
        snprintf(name, sizeof name, "$LimitDegenerate%d$", ctx->depth);
        ph = mk_sym(name);
    }
    Expr* g = simp(dp_replace(f, node, ph ? ph : val));
    LimitCtx sub = *ctx;
    if (!is_divergent(ctx->point)) sub.dir = s > 0 ? LIMIT_DIR_FROMABOVE : LIMIT_DIR_FROMBELOW;
    Expr* r = compute_limit(g, &sub);
    expr_free(g);
    if (r && expr_contains(r, ctx->x)) { expr_free(r); r = NULL; }
    if (r && ph) { Expr* t = subst_eval(r, ph, val); expr_free(r); r = t; }
    if (ph) expr_free(ph);
    expr_free(val);
    return r;
}

/* Returns the limit, or NULL; *stop is set when f holds a degenerate node
 * the layer could not decide, so the caller leaves the limit unevaluated. */
static Expr* layer_degenerate_power(Expr* f, LimitCtx* ctx, bool* stop) {
    *stop = false;
    if (!ctx->x || ctx->x->type != EXPR_SYMBOL) return NULL;
    Expr* node = dp_find(f, ctx->x);
    if (!node) return NULL;
    if (is_complex_infinity(ctx->point) || ctx->depth > LIMIT_MAX_DEPTH - 4) {
        *stop = true;
        return NULL;
    }
    Expr* r = NULL;
    if (is_infinity_sym(ctx->point)) {
        r = dp_one_side(f, node, ctx, -1);
    } else if (is_neg_infinity(ctx->point)) {
        r = dp_one_side(f, node, ctx, +1);
    } else if (ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW) {
        r = dp_one_side(f, node, ctx, ctx->dir);
    } else {
        /* Two-sided on the real line: both sides, Indeterminate unless they
         * agree.  An Indeterminate side is already a proof of nonexistence. */
        Expr* L = dp_one_side(f, node, ctx, -1);
        Expr* R = L ? dp_one_side(f, node, ctx, +1) : NULL;
        if (L && R) {
            if (expr_eq(L, R)) { r = L; L = NULL; }
            else r = mk_sym("Indeterminate");
        }
        if (L) expr_free(L);
        if (R) expr_free(R);
    }
    if (!r) *stop = true;
    return r;
}

/* A layer's answer that holds a 0^p husk (p symbolic; see
 * has_undecided_zero_power) is not a limit: some substitution inside the
 * layer read a parametric power at a zero of its base.  Refine under the
 * ambient assumptions decides the husk (0^p -> 0 for Re p > 0); an answer
 * that still holds one, or that only became infinite through it, is
 * discarded so the cascade goes on.  Consumes r. */
static bool lim_has_zero_power_husk(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
        is_lit_zero(e->data.function.args[0]) &&
        !expr_is_numeric_quantity(e->data.function.args[1]))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lim_has_zero_power_husk(e->data.function.args[i])) return true;
    return false;
}

/* True when e holds Derivative[k][h] (or Derivative[k][h][...]) for a head
 * h that is not complex-analytic: Arg, Abs, Re, Im, Conjugate, Sign.  The
 * chain rule D[Arg[1 + I x], x] = I Arg'[1 + I x] is formal only -- Arg has
 * no complex derivative -- so a limit that reaches such a node through
 * L'Hospital or a series step has not been computed, and
 * Limit[Sin[Arg[1 + I x]/2]/x, x -> 0] read (I/2) Arg'[1] for 1/2. */
static bool lim_has_nonanalytic_derivative(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (head_is((Expr*)h, SYM_Derivative) && h->type == EXPR_FUNCTION) {
        /* e = Derivative[k][f] */
        if (e->data.function.arg_count == 1) {
            const Expr* fn = e->data.function.args[0];
            if (fn->type == EXPR_SYMBOL) {
                const char* n = fn->data.symbol.name;
                if (n == SYM_Arg || n == SYM_Abs || n == SYM_Re || n == SYM_Im ||
                    n == SYM_Conjugate || n == SYM_Sign) return true;
            }
        }
    }
    if (lim_has_nonanalytic_derivative(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lim_has_nonanalytic_derivative(e->data.function.args[i])) return true;
    return false;
}

static Expr* lim_resolve_zero_power_husk(Expr* r) {
    if (!r || !lim_has_zero_power_husk(r)) return r;
    Expr* rr = simp(mk_fn1("Quiet", mk_fn2("Refine", r, mk_sym("$Assumptions"))));
    if (rr && !lim_has_zero_power_husk(rr) && !is_divergent(rr)) return rr;
    if (rr) expr_free(rr);
    return NULL;
}

/* ---------------------------------------------------------------------- */
/* Partial sums and products (#279)                                        */
/*                                                                         */
/* The limit of the partial sums of a series IS the series: for a summand   */
/* free of x,                                                              */
/*     Limit[Sum[t(n), {n, a, b(x)}], x -> x0] = Sum[t(n), {n, a, Infinity}] */
/* whenever b(x) -> +Infinity, the right side convergent or properly        */
/* divergent (the partial sums s_N have that limit as N -> Infinity, and     */
/* s_{Floor[b(x)]} runs through them).  Likewise a lower bound -> -Infinity, */
/* both bounds (a convergent bilateral series), and Product.  Sum decides     */
/* the series itself and leaves a divergent one unevaluated (Sum::div), so   */
/* an answer is only taken when it is free of Sum/Product.                  */
/* ---------------------------------------------------------------------- */

/* The limit of the single partial sum/product node e, or NULL. */
static Expr* psl_node_limit(Expr* e, LimitCtx* ctx) {
    if (!(head_is(e, SYM_Sum) || head_is(e, SYM_Product)) || e->data.function.arg_count != 2)
        return NULL;
    Expr* body = e->data.function.args[0];
    Expr* it = e->data.function.args[1];
    if (!head_is(it, SYM_List)) return NULL;
    size_t ic = it->data.function.arg_count;
    if (ic != 2 && ic != 3) return NULL;
    Expr* n = it->data.function.args[0];
    if (n->type != EXPR_SYMBOL || expr_eq(n, ctx->x) || !free_of(body, ctx->x)) return NULL;
    Expr* lo = ic == 3 ? it->data.function.args[1] : NULL;
    Expr* hi = it->data.function.args[ic - 1];
    if (free_of(hi, ctx->x) && (!lo || free_of(lo, ctx->x))) return NULL;

    LimitCtx sub = *ctx; sub.depth += 1;
    int hi_inf = 0, lo_inf = 0;          /* +1: hi -> +Infinity; -1: lo -> -Infinity */
    if (!free_of(hi, ctx->x)) {
        Expr* hc = expr_copy(hi);
        Expr* lh = compute_limit(hc, &sub); expr_free(hc);
        if (lh && is_infinity_sym(lh)) hi_inf = 1;
        if (lh) expr_free(lh);
        if (!hi_inf) return NULL;
    }
    if (lo && !free_of(lo, ctx->x)) {
        Expr* lc = expr_copy(lo);
        Expr* ll = compute_limit(lc, &sub); expr_free(lc);
        if (ll && is_neg_infinity(ll)) lo_inf = -1;
        if (ll) expr_free(ll);
        if (!lo_inf) return NULL;
    }
    Expr* nlo = lo_inf ? mk_neg(mk_sym("Infinity")) : (lo ? expr_copy(lo) : mk_int(1));
    Expr* nhi = hi_inf ? mk_sym("Infinity") : expr_copy(hi);
    Expr* spec = expr_new_function(mk_sym("List"), (Expr*[]){ expr_copy(n), nlo, nhi }, 3);
    Expr* call = expr_new_function(expr_copy(e->data.function.head),
                                   (Expr*[]){ expr_copy(body), spec }, 2);
    mth_msg_suppress_push();
    Expr* v = simp(call);
    mth_msg_suppress_pop();
    bool ok = v && !contains_head_symbol(v, SYM_Sum) && !contains_head_symbol(v, SYM_Product)
              && !expr_contains(v, ctx->x) && !is_indeterminate(v) && !is_complex_infinity(v);
    /* A properly divergent value is the limit of a one-sided series only: a
     * bilateral sum diverging to Infinity says nothing of the symmetric
     * partial sums. */
    if (ok && is_divergent(v) && hi_inf && lo_inf) ok = false;
    if (!ok) { if (v) expr_free(v); return NULL; }
    return v;
}

static bool psl_is_node(Expr* e, Expr* x) {
    return (head_is(e, SYM_Sum) || head_is(e, SYM_Product)) && expr_contains(e, x);
}

/* f itself a partial sum/product, or a Plus / Times of terms some of which
 * are: each such term with a FINITE limit S is replaced by S (finite and
 * nonzero for a Times factor) and the limit of the rest taken -- lim (s + g)
 * = S + lim g and lim (s g) = S lim g hold whenever S is finite (nonzero) and
 * lim g exists, finite or not.  A term whose limit is infinite is left, so
 * the cancelling k (s_k - S) is never taken apart. */
static Expr* try_partial_sum_limit(Expr* f, LimitCtx* ctx) {
    if (!contains_head_symbol(f, SYM_Sum) && !contains_head_symbol(f, SYM_Product)) return NULL;
    if (psl_is_node(f, ctx->x)) return psl_node_limit(f, ctx);
    bool plus = head_is(f, SYM_Plus), times = head_is(f, SYM_Times);
    if (!plus && !times) return NULL;
    size_t n = f->data.function.arg_count;
    Expr** a = (Expr**)malloc(n * sizeof(Expr*));
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        Expr* t = f->data.function.args[i];
        Expr* v = psl_is_node(t, ctx->x) ? psl_node_limit(t, ctx) : NULL;
        if (v && (is_divergent(v) || (times && is_lit_zero(v)))) { expr_free(v); v = NULL; }
        if (v) { a[i] = v; changed = true; }
        else a[i] = expr_copy(t);
    }
    Expr* g = expr_new_function(expr_copy(f->data.function.head), a, n);
    free(a);
    if (!changed) { expr_free(g); return NULL; }
    Expr* gs = simp(g);
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(gs, &sub);
    expr_free(gs);
    return r;
}

/* c is provably >= 0 (a nonnegative number, or Refine under the ambient
 * $Assumptions, which Limit installs).  Abs[x] and x^2 with x real qualify. */
static bool lim_provably_nonneg(Expr* c) {
    if (expr_is_numeric_quantity(c)) {
        int sg = lim_numeric_sign(expr_copy(c));
        return sg == 1 || sg == 0;
    }
    if (head_is(c, SYM_Abs)) return true;
    Expr* r = simp(mk_fn1("Quiet", mk_fn2("Refine", mk_fn2("GreaterEqual", expr_copy(c), mk_int(0)),
                                           mk_sym("$Assumptions"))));
    bool ok = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return ok;
}

/* e holds c^h with c free of x, not provably >= 0, and h depending on x:
 * a power that winds around the origin as x moves (x^n with x a parameter,
 * (-2)^n). */
static bool lim_has_rotating_power(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, x)) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* c = e->data.function.args[0];
        if (free_of(c, x) && !is_sym(c, "E") && !free_of(e->data.function.args[1], x) &&
            !lim_provably_nonneg(c))
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lim_has_rotating_power(e->data.function.args[i], x)) return true;
    return false;
}

/* f takes a branch (Log, or a non-integer / x-dependent power) of an
 * argument that holds a winding power.  The argument then crosses the cut
 * infinitely often, so f is discontinuous along the approach: L'Hospital
 * differentiates through the jumps (Limit[Log[x^n]/n, n -> Infinity] read
 * Log[x]; the truth is Log[Abs[x]]) and every log-identity layer drops the
 * branch ((x^n)^(1/n) read x; the truth is Abs[x]).  No layer below is
 * sound on such an f, so it is refused outright. */
static bool cx_maybe_on_cut(Expr* c);
/* The branch argument g (which holds a winding power) has a limit off the
 * cut (-oo, 0]: then the winding has died out ((-1/2)^n -> 0 in
 * Sqrt[4 + (-1/2)^n]) and the branch is continuous along the approach. */
static bool lim_branch_arg_settles(Expr* g, LimitCtx* ctx) {
    LimitCtx sub = *ctx; sub.depth += 1; sub.method = LIMIT_M_AUTOMATIC;
    Expr* L = compute_limit(g, &sub);
    bool ok = L && !is_divergent(L) && !expr_contains(L, ctx->x) && !is_lit_zero(L) &&
              !cx_maybe_on_cut(L);
    if (L) expr_free(L);
    return ok;
}
static bool lim_has_rotating_branch(Expr* e, LimitCtx* ctx) {
    Expr* x = ctx->x;
    if (!e || e->type != EXPR_FUNCTION || free_of(e, x)) return false;
    size_t n = e->data.function.arg_count;
    Expr* g = NULL;
    if (head_is(e, SYM_Log) && n == 1) g = e->data.function.args[0];
    if (head_is(e, SYM_Power) && n == 2) {
        Expr* p = e->data.function.args[1];
        if (!(p->type == EXPR_INTEGER || p->type == EXPR_BIGINT)) g = e->data.function.args[0];
    }
    if (g && lim_has_rotating_power(g, x) && !lim_branch_arg_settles(g, ctx)) return true;
    for (size_t i = 0; i < n; i++)
        if (lim_has_rotating_branch(e->data.function.args[i], ctx)) return true;
    return false;
}

/* Arg[g] of a real-valued g is Pi (1 - Sign[g])/2 off the zeros of g, which
 * is all a limit sees: the one-sided Sign layers then read the side (the
 * prefactor Cos[Arg[12 - x^2]/2] of a Series at 2 Sqrt[3] from below is 1,
 * and the cut reader's sub-limits stop falling through to slow layers). */
static bool lim_real_valued(Expr* e, Expr* x);
static int64_t cut_puiseux_den(const Expr* e, Expr* x);
static Expr* lim_realify(Expr* e, Expr* x, bool* changed);
static Expr* lim_rewrite_real_arg(Expr* e, Expr* x, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, x)) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = lim_rewrite_real_arg(e->data.function.args[i], x, changed);
    Expr* node = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    if (head_is(node, SYM_Arg) && n == 1 && lim_real_valued(node->data.function.args[0], x)) {
        Expr* r = mk_times(mk_times(mk_sym("Pi"), mk_fn2("Power", mk_int(2), mk_int(-1))),
                           mk_fn2("Plus", mk_int(1), mk_neg(mk_fn1("Sign", expr_copy(node->data.function.args[0])))));
        expr_free(node);
        *changed = true;
        return r;
    }
    return node;
}

/* Arg is invariant under positive scaling: on one side of a finite real
 * point, with d = side (x - x0) > 0, Arg[g] = Arg[g / d^k] exactly.  For a
 * g -> 0 whose leading term is c d^k (c != 0, found as the one-sided limit
 * of g / d^k over k = j/D, D the Puiseux denominator of g), Arg[g] tends to
 * Arg[c] when c is off the negative real axis (Arg is continuous there).
 * Each such node is replaced by Arg[c]; a node whose c is negative real (the
 * cut) or whose order is not found is kept, and *changed reports a
 * replacement.  Limit[Arg[x], x -> 0, Direction -> I] runs along x = -I s
 * and is Arg[-I] = -Pi/2; it was left unevaluated. */
static Expr* lim_arg_at_zero_onesided(Expr* e, LimitCtx* ctx, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, ctx->x)) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = lim_arg_at_zero_onesided(e->data.function.args[i], ctx, changed);
    Expr* node = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    if (!head_is(node, SYM_Arg) || n != 1) return node;
    Expr* g = node->data.function.args[0];
    if (free_of(g, ctx->x) || contains_head_symbol(g, SYM_Arg)) return node;
    Expr* g0 = subst_eval(g, ctx->x, ctx->point);
    bool z = g0 && is_lit_zero(g0);
    if (g0) expr_free(g0);
    if (!z) return node;
    int side = ctx->dir == LIMIT_DIR_FROMABOVE ? 1 : -1;
    int64_t D = cut_puiseux_den(g, ctx->x);
    Expr* c = NULL;
    for (int64_t j = 1; j <= 6 * D && !c; j++) {
        Expr* d = side > 0 ? mk_fn2("Plus", expr_copy(ctx->x), mk_neg(expr_copy(ctx->point)))
                           : mk_fn2("Plus", expr_copy(ctx->point), mk_neg(expr_copy(ctx->x)));
        Expr* k = D == 1 ? mk_int(-j) : simp(mk_fn2("Rational", mk_int(-j), mk_int(D)));
        Expr* r = simp(mk_fn2("Times", expr_copy(g), mk_fn2("Power", d, k)));
        LimitCtx sub = *ctx; sub.depth += 1;
        Expr* cj = compute_limit(r, &sub);
        expr_free(r);
        if (!cj) break;
        if (is_lit_zero(cj)) { expr_free(cj); continue; }         /* higher order */
        if (is_divergent(cj) || is_indeterminate(cj) || expr_contains(cj, ctx->x) ||
            contains_head_symbol(cj, SYM_Interval)) { expr_free(cj); break; }
        c = cj;
    }
    if (!c) return node;
    /* Off the cut: Re c > 0, or Im c != 0 (a numeric c only). */
    bool off = false;
    if (expr_is_numeric_quantity(c)) {
        int re = lim_numeric_sign(mk_fn1("Re", expr_copy(c)));
        int im = lim_numeric_sign(mk_fn1("Im", expr_copy(c)));
        off = re == 1 || im == 1 || im == -1;
    }
    if (!off) {
        /* c on the cut (negative real): keep the rescaled argument h, whose
         * value at the point is c, so the branch-cut reader picks the side
         * from Im h -- Arg[x + I x^2] from below is Arg[-1 - I x] -> -Pi. */
        Expr* d = side > 0 ? mk_fn2("Plus", expr_copy(ctx->x), mk_neg(expr_copy(ctx->point)))
                           : mk_fn2("Plus", expr_copy(ctx->point), mk_neg(expr_copy(ctx->x)));
        Expr* r = NULL;
        for (int64_t j = 1; j <= 6 * D && !r; j++) {
            Expr* kk = D == 1 ? mk_int(-j) : simp(mk_fn2("Rational", mk_int(-j), mk_int(D)));
            Expr* hj = simp(mk_fn1("Cancel", mk_fn2("Times", expr_copy(g),
                                  mk_fn2("Power", expr_copy(d), kk))));
            Expr* h0 = subst_eval(hj, ctx->x, ctx->point);
            bool hit = h0 && !is_divergent(h0) && expr_is_numeric_quantity(h0);
            if (hit) {
                Expr* df = simp(mk_fn2("Plus", expr_copy(h0), mk_neg(expr_copy(c))));
                hit = df && is_lit_zero(df);
                if (df) expr_free(df);
            }
            if (h0) expr_free(h0);
            if (hit) r = hj; else expr_free(hj);
        }
        expr_free(d);
        expr_free(c);
        if (!r) return node;
        expr_free(node);
        *changed = true;
        return mk_fn1("Arg", r);
    }
    expr_free(node);
    *changed = true;
    return mk_fn1("Arg", c);
}

/* f holds a head that can jump at a finite real point (a step, a sign, an
 * angle) applied to an argument depending on x: a two-sided limit through
 * such a point is decided by its two one-sided limits. */
static bool lim_has_jump_head(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, x)) return false;
    if (e->data.function.arg_count == 1 && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Sign || h == SYM_UnitStep || h == SYM_HeavisideTheta ||
            h == SYM_Floor || h == SYM_Ceiling || h == SYM_Round ||
            h == SYM_IntegerPart || h == SYM_FractionalPart || h == SYM_Arg)
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lim_has_jump_head(e->data.function.args[i], x)) return true;
    return false;
}

/* The two-sided limit at a finite real point from its one-sided limits:
 * their common value when they agree, Indeterminate when both exist and
 * differ (a two-sided limit exists iff both one-sided ones do and are
 * equal), NULL when either is undecided.  Limit[Arg[x], x -> 0] is 0 from
 * above and Pi from below, so Indeterminate; it was left unevaluated. */
static Expr* lim_two_sided_by_halves(Expr* f, LimitCtx* ctx) {
    LimitCtx left  = *ctx; left.dir  = LIMIT_DIR_FROMBELOW;
    LimitCtx right = *ctx; right.dir = LIMIT_DIR_FROMABOVE;
    Expr* L = compute_limit(f, &left);
    if (!L) return NULL;
    if (expr_contains(L, ctx->x) || is_indeterminate(L) ||
        contains_head_symbol(L, SYM_Interval)) { expr_free(L); return NULL; }
    Expr* R = compute_limit(f, &right);
    if (!R) { expr_free(L); return NULL; }
    if (expr_contains(R, ctx->x) || is_indeterminate(R) ||
        contains_head_symbol(R, SYM_Interval)) { expr_free(L); expr_free(R); return NULL; }
    bool same = expr_eq(L, R);
    if (!same && !is_divergent(L) && !is_divergent(R)) {
        Expr* d = simp(mk_fn2("Plus", expr_copy(L), mk_neg(expr_copy(R))));
        same = d && (is_lit_zero(d) || zero_test_decide(d) == ZERO_TEST_TRUE);
        if (d) expr_free(d);
    }
    if (same) { expr_free(R); return L; }
    /* Distinct only when the difference is proved nonzero: two symbolic
     * values that merely look different stay undecided. */
    bool dl = is_divergent(L), dr = is_divergent(R);
    bool differ = false;
    if (dl != dr) differ = true;                    /* one side finite */
    else if (dl && dr) differ = expr_is_numeric_quantity(L) && expr_is_numeric_quantity(R);
    else {
        Expr* d = simp(mk_fn2("Plus", expr_copy(L), mk_neg(expr_copy(R))));
        differ = d && expr_is_numeric_quantity(d) && zero_test_decide(d) == ZERO_TEST_FALSE;
        if (d) expr_free(d);
    }
    expr_free(L); expr_free(R);
    return differ ? mk_sym("Indeterminate") : NULL;
}

/* ---------------------------------------------------------------------- */
/* Layer -- a power whose exponent vanishes                                */
/*                                                                         */
/* With the principal branch g^h = Exp[h Log[g]] and Log[g] = Log[Abs[g]]  */
/* + I Arg[g], Arg[g] in (-Pi, Pi]:                                        */
/*     g^h = Abs[g]^h Exp[I h Arg[g]],   |h Arg[g]| <= Pi |h|,             */
/* so when h -> 0 the phase factor tends to 1 whatever g does, and         */
/*     lim g^h = lim Abs[g]^h                                              */
/* (both sides 0 together where g = 0 and Re h > 0).  The same holds for a  */
/* factor of a product, the ratio of the two products tending to 1.         */
/* (x^n)^(1/n) at n -> Infinity is Abs[x], for complex x and at x = 0: the */
/* modulus form Abs[x^n]^(1/n) is a real exponential the other layers       */
/* decide, where the phase Arg[x^n]/n -- bounded by Pi/n, not n Arg[x]/n --  */
/* defeats them.  Only factors whose base is not already Abs are rewritten, */
/* and the layer sits late, so a base the cascade handles directly keeps    */
/* its own derivation.                                                     */
/* ---------------------------------------------------------------------- */
static bool pve_exponent_vanishes(Expr* h, LimitCtx* ctx) {
    if (free_of(h, ctx->x)) return false;
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* hl = compute_limit(h, &sub);
    bool z = hl && is_lit_zero(hl);
    if (hl) expr_free(hl);
    return z;
}

static Expr* pve_rewrite_factor(Expr* e, LimitCtx* ctx, bool* changed) {
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* g = e->data.function.args[0];
        Expr* h = e->data.function.args[1];
        if (!free_of(g, ctx->x) && !head_is(g, SYM_Abs) && pve_exponent_vanishes(h, ctx)) {
            *changed = true;
            return mk_fn2("Power", mk_fn1("Abs", expr_copy(g)), expr_copy(h));
        }
    }
    return expr_copy(e);
}

static Expr* layer_power_vanishing_exponent(Expr* f, LimitCtx* ctx) {
    if (ctx->depth > 30) return NULL;
    bool ch = false;
    Expr* fr;
    if (head_is(f, SYM_Times)) {
        size_t n = f->data.function.arg_count;
        Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = pve_rewrite_factor(f->data.function.args[i], ctx, &ch);
        fr = expr_new_function(expr_new_symbol(SYM_Times), a, n);
        free(a);
    } else {
        fr = pve_rewrite_factor(f, ctx, &ch);
    }
    if (!ch) { expr_free(fr); return NULL; }
    /* Along a real approach x is real: Abs[x^n] = Abs[x]^n (lim_realify). */
    if ((ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW ||
         ctx->dir == LIMIT_DIR_TWOSIDED || ctx->dir == LIMIT_DIR_REALS) &&
        (is_divergent(ctx->point) ||
         (expr_is_numeric_quantity(ctx->point) &&
          lim_numeric_sign(mk_fn1("Im", expr_copy(ctx->point))) == 0))) {
        bool rc = false;
        Expr* t = lim_realify(fr, ctx->x, &rc);
        expr_free(fr);
        fr = t;
    }
    Expr* fe = simp(fr);
    LimitCtx sub = *ctx; sub.depth += 1;
    Expr* r = compute_limit(fe, &sub);
    expr_free(fe);
    return r;
}

static Expr* compute_limit(Expr* f_in, LimitCtx* ctx) {
    if (ctx->depth >= LIMIT_MAX_DEPTH) return NULL;
    /* A branch whose argument rotates (x^n under a fractional power) has no
     * phase the layers can follow -- except through a vanishing exponent,
     * which takes the modulus (layer_power_vanishing_exponent). */
    if (lim_has_rotating_branch(f_in, ctx))
        return layer_power_vanishing_exponent(f_in, ctx);
    if ((ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW ||
         ctx->dir == LIMIT_DIR_TWOSIDED || ctx->dir == LIMIT_DIR_REALS) &&
        contains_head_symbol(f_in, SYM_Arg)) {
        bool ch = false;
        Expr* fr = lim_rewrite_real_arg(f_in, ctx->x, &ch);
        if (ch) {
            Expr* fe = simp(fr);
            Expr* r = compute_limit(fe, ctx);
            expr_free(fe);
            return r;
        }
        expr_free(fr);
        if ((ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW) &&
            expr_is_numeric_quantity(ctx->point) && !is_divergent(ctx->point) &&
            lim_numeric_sign(mk_fn1("Im", expr_copy(ctx->point))) == 0) {
            ch = false;
            fr = lim_arg_at_zero_onesided(f_in, ctx, &ch);
            if (ch) {
                Expr* fe = simp(fr);
                Expr* r = compute_limit(fe, ctx);
                expr_free(fe);
                return r;
            }
            expr_free(fr);
        }
    }
    ctx->depth++;

    {
        Expr* ps = try_partial_sum_limit(f_in, ctx);
        if (ps) { ctx->depth--; return ps; }
    }

    /* Opaque-head limits that must precede the opaque-head gate (which rejects
     * Floor/Ceiling/FractionalPart/Mod outright) and continuous substitution:
     *  - one-sided step function at an integer point;
     *  - Floor/Ceiling asymptotic in a product whose other factors vanish;
     *  - FractionalPart (bounded) times a vanishing factor;
     *  - Mod[a, x] -> a at +Infinity. */
    {
        Expr* sg = try_step_function_onesided(f_in, ctx);
        if (!sg) {
            bool stepped = false;
            Expr* fr = replace_locally_constant_steps(f_in, ctx, &stepped);
            if (stepped) {
                Expr* fe = simp(fr);
                if (!contains_opaque_head_over(fe, ctx->x) || !expr_contains(fe, ctx->x))
                    sg = compute_limit(fe, ctx);
                expr_free(fe);
            } else {
                expr_free(fr);
            }
        }
        /* A two-sided limit through a jump of a step / sign / angle head:
         * from its one-sided limits, which the layers above decide. */
        if (!sg && (ctx->dir == LIMIT_DIR_TWOSIDED || ctx->dir == LIMIT_DIR_REALS) &&
            ctx->depth <= 20 && expr_is_numeric_quantity(ctx->point) &&
            !is_divergent(ctx->point) &&
            lim_numeric_sign(mk_fn1("Im", expr_copy(ctx->point))) == 0 &&
            lim_has_jump_head(f_in, ctx->x))
            sg = lim_two_sided_by_halves(f_in, ctx);
        if (!sg) sg = try_step_asymptotic(f_in, ctx);
        if (!sg) sg = try_bounded_opaque_vanishing(f_in, ctx);
        if (!sg) sg = try_mod_at_infinity(f_in, ctx);
        if (sg) { ctx->depth--; return sg; }
    }

    /* Refuse early if f applies an undefined/opaque head to anything
     * involving the limit variable. Without a continuity assumption we
     * cannot simplify `f[x]` to `f[a]`, and none of the analytic layers
     * (Series, L'Hospital, log reduction) can make progress either. */
    if (contains_opaque_head_over(f_in, ctx->x)) {
        ctx->depth--;
        return NULL;
    }

    /* At an infinite point, a *bare* single hyperbolic call (Tanh[g], Coth[g],
     * Sech[g], Csch[g], Sinh[g], Cosh[g]) is left completely intact -- both the
     * reciprocal-trig normalization and the exp rewrite are skipped -- so
     * layer_compose_at_infinity can fold it via the head's own value at
     * Infinity (Tanh[Infinity]=1, Sech[Infinity]=0, Sinh[Infinity]=Infinity...).
     * rewrite_reciprocal_trig would otherwise turn Tanh/Coth/Sech/Csch into
     * Sinh/Cosh ratios, which the exp rewrite then expands into an
     * asymptotically opaque quotient that the Series/termwise layers miss. */
    bool at_inf = is_infinity_sym(ctx->point) || is_neg_infinity(ctx->point);
    bool bare_hyp_at_inf = at_inf && is_bare_hyperbolic_call(f_in);

    /* Normalize reciprocal trig up-front. This is cheap (one tree walk + one
     * evaluate) and rescues the continuous-substitution path on shapes like
     * x Csc[x], x Cot[a x], Sec[2x] (1 - Tan[x]), etc. */
    Expr* rewritten = bare_hyp_at_inf ? expr_copy(f_in)
                                      : rewrite_reciprocal_trig(f_in);

    /* At Infinity the Sinh/Cosh/Tanh series kernels are misleading because
     * their leading behaviour is dominated by a single Exp term. Rewrite them
     * in exponential form so Series can see the dominant growth and the
     * term-wise Plus layer can cancel decaying tails. We also Expand so shapes
     * like `E^(-x) (1 + (E^x - E^-x)/2)` fold into `1/2 - E^(-2x)/2 + E^(-x)`,
     * which the term-wise Plus layer can directly sum. */
    /* Limit#2: Fibonacci / LucasL of the variable at Infinity, in Binet form
     * (their definition for real argument), so the dominant GoldenRatio^a is
     * visible: Limit[Fibonacci[n + 1]/Fibonacci[n], n -> Infinity] is
     * GoldenRatio. */
    if (at_inf) {
        Expr* rb = rewrite_fibonacci_binet(rewritten, ctx->x);
        if (rb) { expr_free(rewritten); rewritten = rb; }
    }
    if (at_inf && !bare_hyp_at_inf) {
        Expr* r2 = rewrite_hyperbolic_to_exp(rewritten);
        expr_free(rewritten);
        /* Not when expanding explodes: (1 + x)^100000/x at Infinity spent
         * minutes building a 10^5-term polynomial that layer3_rational then
         * reads off its leading term anyway. */
        rewritten = lim_expand_is_cheap(r2) ? simp(mk_fn1("Expand", r2)) : r2;
    }

    Expr* f = simp(rewritten);

    /* Re-check for opaque / discontinuous heads AFTER evaluation. User-
     * defined wrappers (`h[n_] := Ceiling[n]`) look "known" to the pre-simp
     * gate — h has DownValues — but the expression they unfold to may
     * involve a discontinuous head (Ceiling, Floor, Sign, ...) applied to
     * something that still depends on x. If we let the continuous-
     * substitution fast path run we would silently pick one side's value
     * at a jump. Bail out here so the caller sees an unevaluated Limit.
     * The check is also useful against `Ceiling[g[x]]` written directly
     * with a finite numeric point: the naive substitution would produce
     * `Ceiling[finite]` and then return it as if analytic. */
    if (contains_opaque_head_over(f, ctx->x)) {
        expr_free(f);
        ctx->depth--;
        return NULL;
    }

    /* A constant 0 or infinity raised to an x-dependent power, or an
     * infinite constant times an x-dependent factor, is locally constant off
     * the zeros of (the real part of) its exponent / factor; every layer
     * below would read it as analytic (#151).  Runs whatever the Method,
     * since the remaining layers' answers on such shapes are wrong. */
    {
        bool dp_stop = false;
        Expr* dp = layer_degenerate_power(f, ctx, &dp_stop);
        if (dp || dp_stop) { expr_free(f); ctx->depth--; return dp; }
    }

    Expr* r = NULL;

    /* Method gating. `only` is 0 (unrestricted) unless a specific Method
     * was requested AND this is the outermost call (depth==1). Restricting
     * only at the top level keeps recursive sub-limits on the full cascade.
     * TRY runs a layer if it belongs to the selected group, and short-
     * circuits the whole function on the first success. */
    int only = (ctx->method != LIMIT_M_AUTOMATIC && ctx->depth == 1)
               ? ctx->method : 0;

    /* Numeric constant factor: Limit[c g, x -> a] = c Limit[g, x -> a] for a
     * finite nonzero NUMBER c (-1/(90 Sqrt[6]), 3 I, Pi/2), whatever g does --
     * a convergent, divergent or nonexistent limit of g is the same kind of
     * limit of c g.  So the whole cascade runs on g alone, ONCE, instead of
     * on the product: every single-head layer (layer_compose_at_infinity
     * folding ArcTan[g] -> Pi/2 at Infinity, the special-function asymptotics)
     * sees only a bare call, and a Times wrapper sent such a term on to the
     * Series layers, where c ArcTan[R(z)/Sqrt[P(z)]] at Infinity cost 7 s
     * against 0.01 s bare (the Newton-Leibniz boundary value of a
     * Carlson-reduced elliptic antiderivative).  A symbolic factor is left to
     * the late layer_constant_factor, since it may vanish (a Infinity at
     * a = 0); so is a pinned Method at the top level, which names the layers
     * that may answer. */
    if (!only && head_is(f, SYM_Times)) {
        size_t n = f->data.function.arg_count, nv = 0;
        Expr* c = mk_int(1);
        Expr** var_factors = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr* a = f->data.function.args[i];
            if (free_of(a, ctx->x)) c = simp(mk_times(c, expr_copy(a)));
            else var_factors[nv++] = expr_copy(a);
        }
        if (nv > 0 && nv < n && expr_is_numeric_quantity(c) &&
            !is_divergent(c) && !is_lit_zero(c) && !is_indeterminate(c)) {
            Expr* rest = (nv == 1)
                ? var_factors[0]
                : expr_new_function(expr_new_symbol(SYM_Times), var_factors, nv);
            free(var_factors);
            expr_free(f);
            /* At this frame's depth: a renormalisation, not a sub-limit (rest
             * holds no x-free factor, so it cannot strip again). */
            ctx->depth--;
            Expr* lim_rest = compute_limit(rest, ctx);
            expr_free(rest);
            if (!lim_rest) { expr_free(c); return NULL; }
            if (expr_contains(lim_rest, ctx->x)) {
                expr_free(c); expr_free(lim_rest); return NULL;
            }
            /* c Indeterminate = Indeterminate: no limit of g, none of c g. */
            return simp(mk_times(c, lim_rest));
        }
        expr_free(c);
        for (size_t i = 0; i < nv; i++) expr_free(var_factors[i]);
        free(var_factors);
    }
    #define TRY(grp, call) do {                                  \
        if (!only || only == (grp)) {                            \
            r = lim_resolve_zero_power_husk(call);               \
            if (r && lim_has_nonanalytic_derivative(r) &&        \
                !lim_has_nonanalytic_derivative(f)) {            \
                expr_free(r); r = NULL;                          \
            }                                                    \
            if (r) { expr_free(f); ctx->depth--; return r; }     \
        } } while (0)

    /* Assumption-parametrised power limits (x^n with Sign[n] known, a^x with
     * |a| vs 1 known). Runs first: it only fires when an assumption is in
     * scope and f is exactly a power, and it must pre-empt the continuous-
     * substitution fast path, which would otherwise return the useless husk
     * 0^n for x^n at x -> 0. Inert (NULL) when no assumption is present. */
    /* A branch cut of Log / Arg / ArcTan[u, v] / a fractional power ON the
     * limit point, approached by a non-real argument: substitution reads the
     * principal value on the cut, which is one side only. Must pre-empt every
     * substituting layer below. */
    TRY(LIMIT_M_SUBSTITUTION, layer_logsingular_special(f, ctx));
    TRY(LIMIT_M_SUBSTITUTION, layer_branch_cut_side(f, ctx));
    TRY(LIMIT_M_SUBSTITUTION, layer_param_power(f, ctx));

    /* Special-function leading asymptotics (Gamma ratio -> x^a, Hurwitz Zeta,
     * small-argument BesselJ). Must run before continuous substitution, which
     * would otherwise substitute the point into e.g. BesselJ[a,x]/x^a and
     * return the husk BesselJ[a,0] 0^(-a). Also the Gamma firewall: the ratio
     * becomes a pure power, so no Gamma[x] tower ever reaches Series/Gruntz.
     * Shape-gated (Gamma ratio / Hurwitz Zeta at +Infinity, BesselJ at 0+);
     * inert on every other shape. */
    /* A unimodular factor (-1)^k times a vanishing product is 0, and such
     * summands drop out of a Plus: before the special-function expansions,
     * which would rewrite the whole remainder of a partial sum. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_unimodular_vanishing(f, ctx));
    TRY(LIMIT_M_ASYMPTOTIC, layer_special_fn_asymptotic(f, ctx));

    /* Layer 1: structural fast paths, including continuous substitution. */
    TRY(LIMIT_M_SUBSTITUTION, layer1_fast_paths(f, ctx));

    /* Abs[g(x)] direction-aware rewrite. Runs early so the kink at the
     * zero of g is resolved before L'Hospital / Series can latch onto
     * Derivative[1][Abs][...] as a "clean" answer. */
    TRY(LIMIT_M_SUBSTITUTION, layer_abs_rewrite(f, ctx));

    /* Exponential polynomials with constant bases of any sign or phase,
     * decided by comparing moduli |b|^G under the assumptions (#291). Before
     * the analytic layers, which read r^n with r of unknown sign as an
     * ordinary exponential: 1/(1 + (-1/2)^n) at Infinity came back Infinity.
     * Engages only when some base is not a positive number. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_exp_polynomial(f, ctx));

    /* f[g(x)] at +/-Infinity via the head's own value there (Erf, Tanh,
     * ArcTan, Exp, Gamma, ...). Generalises the old ArcTan/ArcCot rule. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_compose_at_infinity(f, ctx));

    /* Exponential decay/growth governed by Re[rate] under a complex-part
     * assumption (E^(-w t), Re[w] > 0 -> 0; E^(I w t), Im[w] > 0 -> 0). Runs
     * after compose-at-infinity (which cannot see through the symbolic rate)
     * and before the analytic layers. Assumption-gated; inert otherwise. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_exp_decay_re(f, ctx));

    /* Layer 3: rational function short-cut (P(x)/Q(x) classical forms). */
    TRY(LIMIT_M_RATIONAL, layer3_rational(f, ctx));

    /* Log[g(x)] at infinity when g has a finite inner limit. Runs before
     * Series because Series can miss Log[1 + decay] at infinity shapes. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_log_of_finite(f, ctx));

    /* Gruntz-lite: Log[sum] at Infinity with a unique dominant summand. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_gruntz_iterated_log(f, ctx));

    /* Log + linear merge at infinity for shapes like -x + Log[2 + E^x],
     * which individually diverge but combine to a finite Log. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_log_merge(f, ctx));

    /* Plus at infinity where every summand has a finite limit; sum them. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_plus_termwise(f, ctx));

    /* Layer 5.3: f^g log reduction. Must run before Series because
     * Series does not have a kernel for Power[base, exp] where exp is
     * itself an expression in x (e.g. (1 + a/x)^(b x)). */
    TRY(LIMIT_M_ASYMPTOTIC, layer5_log_reduction(f, ctx));

    /* Bounded envelope before Series. Series often blows up on bounded
     * heads at infinity (Sin[t^2] has no Taylor expansion at infinity),
     * so we try to squeeze to 0 first. Gating is enforced inside the
     * layer (currently only fires at +Infinity). */
    TRY(LIMIT_M_BOUNDED, layer_bounded_envelope(f, ctx));

    /* Assumption-pinned product dominance (x^p Log[x] -> 0, x a^x -> 0 for
     * 0<a<1, x^a Sin[1/x] -> 0). Runs after the established squeeze (so its
     * passing cases are not re-attributed) and before oscillatory/series,
     * because a vanishing*bounded product genuinely -> 0 even when the bounded
     * factor oscillates, and Series cannot read Sin[1/x] at 0 or symbolic x^a.
     * Assumption-gated; inert otherwise. */
    TRY(LIMIT_M_BOUNDED, layer_dominant_product(f, ctx));

    /* Max/Min of a bounded oscillation vs a dominating definite limit
     * (Max[Sin[x], 2] -> 2). The mrv engine's dominance test can't order a
     * bounded oscillator, so this bounded-comparison layer handles it. */
    TRY(LIMIT_M_BOUNDED, layer_maxmin_bounded(f, ctx));

    /* Oscillatory normal form at +/-Infinity. Runs after the cheap squeeze
     * (which already resolves the decaying-envelope shapes) but before
     * Series, because Series has no expansion at infinity for Sin[x^2] and
     * would either fail or -- worse -- fold an oscillation into a spurious
     * leading term. This is the layer that proves a limit does *not* exist
     * for a sum of oscillations with no single dominant summand. */
    TRY(LIMIT_M_OSCILLATORY, layer_oscillatory(f, ctx));

    /* Layer 1.9: L'Hopital for a 0/0 at a symbolic point hidden by
     * parameter radicals, which Series cannot expand. */
    TRY(LIMIT_M_SERIES, layer_lhopital_symbolic(f, ctx));

    /* Layer 2: series-based evaluation -- the workhorse. */
    TRY(LIMIT_M_SERIES, layer2_series(f, ctx));

    /* Leading terms at a finite point, composed structurally (products,
     * powers, F(G(x)) with G -> 0) so a deep cancellation is resolved at the
     * order it needs and no further: f(g(x))/g(f(x)) with both sides
     * cancelling to x^165. */
    TRY(LIMIT_M_SERIES, layer_leading_term(f, ctx));

    /* Gruntz's mrv algorithm. Reached exclusively under Method->"Gruntz",
     * and as a last-resort fallback under Automatic (fires only when the
     * cheaper series/log layers above returned NULL). Handles the hard
     * cancellation-heavy nested-exponential exp-log limits. */
    TRY(LIMIT_M_GRUNTZ, layer_gruntz(f, ctx));

    /* Layer 5.1: L'Hospital's rule with guardrails. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_quotient_rescale(f, ctx));
    TRY(LIMIT_M_LHOSPITAL, layer5_lhospital(f, ctx));

    /* Layer 6: bounded-oscillation Interval. */
    TRY(LIMIT_M_BOUNDED, layer6_bounded(f, ctx));

    /* Last-resort Plus split: peel off the summands with a finite individual
     * limit and recurse on the leftover group so its mutual divergences can
     * cancel (e.g. the  a ArcTan[p] + a ArcTan[q] - b Log[u] + b Log[v]  real
     * log-part of a rational antiderivative at +/-Infinity). Placed after
     * Series / L'Hospital so it only fires on Plus shapes those cannot fold,
     * never pre-empting a cleaner whole-expression evaluation. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_plus_split_convergent(f, ctx));

    /* Atom substitution: rewrite a Power[b, e(x)] subterm as a fresh
     * symbol u and recurse on the u-limit. Catches shapes like
     * (-1 + 3^(2/x))/(1 + 3^(2/x)) at x -> 0 one-sided, where Series
     * hits the essential singularity but the ratio is polynomial-in-u. */
    TRY(LIMIT_M_SUBSTITUTION, layer_atom_substitute(f, ctx));

    /* Function of a single divergent parametric monomial x^a (a > 0), e.g.
     * x^a/(x^a + 1) -> 1, via the t = x^a substitution. Assumption-gated. */
    TRY(LIMIT_M_SUBSTITUTION, layer_param_monomial_substitute(f, ctx));

    /* Late fallback: linearize H[g] ~ g for a vanishing argument g -> 0 (H in
     * the Sin/Tan/Sinh/ArcTan/... ~identity family). Reaches symbolic shapes
     * Series cannot expand (x^a Sin[b/x^a] -> b). After Series/L'Hospital so it
     * never overrides an exact expansion. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_small_arg_linearize(f, ctx));

    /* Constant-factor linearity: Limit[c f, x->a] = c Limit[f, x->a]. Runs
     * late so it only rescues shapes the analytic layers left unresolved
     * (e.g. 2 ArcTan[g] where compose-at-infinity can't see through the
     * enclosing Times). */
    TRY(LIMIT_M_SUBSTITUTION, layer_constant_factor(f, ctx));

    /* g^h with h -> 0 is Abs[g]^h in the limit: (x^n)^(1/n) -> Abs[x]. */
    TRY(LIMIT_M_ASYMPTOTIC, layer_power_vanishing_exponent(f, ctx));

    /* Last-resort one-sided disagreement probe for two-sided limits at a
     * finite numeric point with an x-bearing exponent. Returns
     * Indeterminate for the 3^(1/x)-family shapes. */
    TRY(LIMIT_M_SUBSTITUTION, layer_onesided_disagree(f, ctx));

    #undef TRY

    expr_free(f);
    ctx->depth--;
    return NULL; /* leave unevaluated */
}

/* ---------------------------------------------------------------------- */
/* Interface normalization                                                 */
/* ---------------------------------------------------------------------- */

/* Given a single Rule[x, a], fill *out_var / *out_point and return true.
 * The caller retains ownership of rule; the out-pointers are borrowed
 * into rule's children (callers must not free them separately). */
static bool split_rule(Expr* rule, Expr** out_var, Expr** out_point) {
    if (!head_is(rule, SYM_Rule) || rule->data.function.arg_count != 2) return false;
    *out_var   = rule->data.function.args[0];
    *out_point = rule->data.function.args[1];
    return true;
}

/* Extract the `Assumptions -> ...` option (if any). Returns the raw
 * option value (borrowed from opts) or NULL when not supplied. */
static Expr* find_assumptions_opt(Expr** opts, size_t nopts) {
    for (size_t i = 0; i < nopts; i++) {
        Expr* o = opts[i];
        if (head_is(o, SYM_Rule) && o->data.function.arg_count == 2 &&
            is_sym(o->data.function.args[0], "Assumptions")) {
            return o->data.function.args[1];
        }
        if (head_is(o, SYM_RuleDelayed) && o->data.function.arg_count == 2 &&
            is_sym(o->data.function.args[0], "Assumptions")) {
            return o->data.function.args[1];
        }
    }
    return NULL;
}

/* Build the effective AssumeCtx for a Limit call, mirroring how PossibleZeroQ
 * and Simplify gather assumptions. The Assumptions option (when present and
 * not Automatic) overrides the ambient $Assumptions; otherwise the ambient
 * assumptions -- set by an enclosing Assuming[...] or a direct $Assumptions
 * assignment -- are used. The option value has already been evaluated by the
 * time Limit runs (Limit is not a Hold* head), so it is copied, not
 * re-evaluated.
 *
 * Returns NULL when there is no informative assumption (True / Automatic /
 * empty) or the fact set is inconsistent. In every NULL case Limit falls
 * through to the assumption-free machinery, so a NULL ctx reproduces today's
 * behaviour byte-for-byte. The caller owns the result (assume_ctx_free). */
static AssumeCtx* limit_effective_assumptions(Expr** opts, size_t nopts) {
    Expr* opt = find_assumptions_opt(opts, nopts);   /* borrowed */
    Expr* effective;
    if (opt && !is_sym(opt, "Automatic")) {
        effective = expr_copy(opt);
    } else {
        effective = read_dollar_assumptions();       /* owned; True when unset */
    }
    if (!effective) return NULL;
    if (is_sym(effective, "True") || is_sym(effective, "Automatic")) {
        expr_free(effective);
        return NULL;
    }
    AssumeCtx* ctx = assume_ctx_from_expr(effective);
    expr_free(effective);
    if (!ctx) return NULL;
    if (ctx->inconsistent || ctx->count == 0) {
        assume_ctx_free(ctx);
        return NULL;
    }
    return ctx;
}

/* Parse an Abs-comparison assumption clause:
 *   Less[Abs[expr], c],     LessEqual[Abs[expr], c]
 *   Greater[Abs[expr], c],  GreaterEqual[Abs[expr], c]
 *   Equal[Abs[expr], c]
 * (and the swapped variants where the constant appears on the left)
 * On success: *out_expr -> NON-owned pointer to the Abs argument,
 *             *out_op   -> -1 (<), -2 (<=), +1 (>), +2 (>=), 0 (==)
 *             *out_const -> NON-owned pointer to the constant.
 * Returns false otherwise. The constant is required to be numeric so a
 * caller can compare it against 1 (the threshold separating contraction
 * from blow-up for x^n at infinity). */
static bool assumption_abs_compare(Expr* a, Expr** out_expr, int* out_op,
                                   Expr** out_const) {
    if (!a || a->type != EXPR_FUNCTION || a->data.function.arg_count != 2) return false;
    const char* head_name = NULL;
    if (a->data.function.head->type == EXPR_SYMBOL) {
        head_name = a->data.function.head->data.symbol.name;
    }
    if (!head_name) return false;

    int op;
    bool can_swap = false;
    if (head_name == SYM_Less)           { op = -1; can_swap = true; }
    else if (head_name == SYM_LessEqual) { op = -2; can_swap = true; }
    else if (head_name == SYM_Greater)   { op = +1; can_swap = true; }
    else if (head_name == SYM_GreaterEqual) { op = +2; can_swap = true; }
    else if (head_name == SYM_Equal)     { op = 0;  can_swap = true; }
    else return false;

    Expr* lhs = a->data.function.args[0];
    Expr* rhs = a->data.function.args[1];

    /* Try lhs = Abs[expr], rhs = constant. */
    if (head_is(lhs, SYM_Abs) && lhs->data.function.arg_count == 1 &&
        expr_is_numeric_like(rhs)) {
        *out_expr  = lhs->data.function.args[0];
        *out_op    = op;
        *out_const = rhs;
        return true;
    }
    /* Try the swapped form: lhs = const, rhs = Abs[expr]. The op flips
     * sense (Less <-> Greater, LessEqual <-> GreaterEqual). */
    if (can_swap && head_is(rhs, SYM_Abs) && rhs->data.function.arg_count == 1 &&
        expr_is_numeric_like(lhs)) {
        *out_expr  = rhs->data.function.args[0];
        if (op == -1) *out_op = +1;
        else if (op == -2) *out_op = +2;
        else if (op == +1) *out_op = -1;
        else if (op == +2) *out_op = -2;
        else *out_op = 0;            /* Equal stays Equal */
        *out_const = lhs;
        return true;
    }
    return false;
}

/* Compare a numeric `c` against integer 1. Returns -1 (c < 1), 0 (c == 1),
 * +1 (c > 1). Used to dispatch Limit[B^var, var->Infinity] under an
 * assumption Abs[B] R c. */
static int compare_numeric_to_one(Expr* c) {
    if (c->type == EXPR_INTEGER) {
        if (c->data.integer < 1) return -1;
        if (c->data.integer > 1) return +1;
        return 0;
    }
    if (c->type == EXPR_BIGINT) {
        int s = mpz_cmp_ui(c->data.bigint, 1);
        return (s < 0) ? -1 : (s > 0) ? +1 : 0;
    }
    if (c->type == EXPR_REAL) {
        if (c->data.real < 1.0) return -1;
        if (c->data.real > 1.0) return +1;
        return 0;
    }
    int64_t n, d;
    if (is_rational(c, &n, &d)) {
        /* sign(n - d) when d > 0 (canonical Rational guarantees d > 0). */
        if (n < d) return -1;
        if (n > d) return +1;
        return 0;
    }
    return 0;            /* unknown */
}

/* If f matches Power[base, lim_var] with base free of lim_var, set
 * *out_base and return true. Otherwise return false. */
static bool match_power_in_var(Expr* f, Expr* lim_var, Expr** out_base) {
    if (f && f->type == EXPR_FUNCTION &&
        is_sym(f->data.function.head, "Power") &&
        f->data.function.arg_count == 2 &&
        expr_eq(f->data.function.args[1], lim_var) &&
        free_of(f->data.function.args[0], lim_var)) {
        *out_base = f->data.function.args[0];
        return true;
    }
    return false;
}

/* Dispatch Limit[Power[B, var], var -> ±Infinity] under an assumption
 * that pins Abs[B] against 1. Returns a fresh result Expr* on a clean
 * dispatch, or NULL when the assumption does not apply (caller falls
 * back to the standard Limit machinery).
 *
 * Decision table (var -> +Infinity):
 *   Abs[B] < 1    -> 0
 *   Abs[B] <= 1   -> 0  if strict-comparison is sound; here we conservatively
 *                       use Indeterminate at the |B| == 1 boundary, so we
 *                       only reduce strict <.
 *   Abs[B] > 1    -> ComplexInfinity
 *   Abs[B] >= 1   -> ditto: only reduce strict >.
 *   Abs[B] == 1   -> Indeterminate
 *
 * For var -> -Infinity, swap (< and > inversion).
 */
static Expr* limit_power_under_abs_assumption(Expr* f, Expr* lim_var,
                                              Expr* point, Expr* assumption) {
    Expr* base = NULL;
    if (!match_power_in_var(f, lim_var, &base)) return NULL;

    Expr* a_expr = NULL;
    int op = 0;
    Expr* a_const = NULL;
    if (!assumption_abs_compare(assumption, &a_expr, &op, &a_const)) return NULL;

    /* The assumption must constrain the limit's base. */
    if (!expr_eq(a_expr, base)) return NULL;

    int c_vs_one = compare_numeric_to_one(a_const);

    bool to_pos_inf = is_infinity_sym(point);
    bool to_neg_inf = is_neg_infinity(point);
    if (!to_pos_inf && !to_neg_inf) return NULL;

    /* Translate (op, c vs 1) into a verdict on |B| relative to 1 under
     * the assumption:
     *   verdict = -1 (|B| < 1),  +1 (|B| > 1),  0 (|B| == 1),
     *             else 99 (no determinate verdict from this assumption). */
    int verdict = 99;
    if (op == 0 && c_vs_one == 0) verdict = 0;     /* Abs[B] == 1 */
    else if (op == -1 && c_vs_one <= 0) verdict = -1;   /* Abs[B] < 1 */
    else if (op == -2 && c_vs_one < 0)  verdict = -1;   /* Abs[B] <= c < 1 */
    else if (op == +1 && c_vs_one >= 0) verdict = +1;   /* Abs[B] > c >= 1 */
    else if (op == +2 && c_vs_one > 0)  verdict = +1;   /* Abs[B] >= c > 1 */
    if (verdict == 99) return NULL;

    if (to_neg_inf) verdict = -verdict;            /* invert for x^(-Infinity) */

    if (verdict == -1) return mk_int(0);
    if (verdict == +1) return mk_sym("ComplexInfinity");
    return mk_sym("Indeterminate");                /* boundary |B|==1 */
}

/* Dispatch Limit[Power[base, var], var -> ±Infinity] for a REAL base whose
 * magnitude relative to 1 is pinned by assumptions. Distinct from the
 * Abs[base] R c dispatch above: a base known to be a real number > 1 gives a
 * real +Infinity (not ComplexInfinity -- the phase is known), and a base in
 * (0, 1) gives 0. Returns NULL when the base's real magnitude is undetermined.
 *
 *   var -> +Infinity:  base > 1 -> Infinity,  0 < base < 1 -> 0
 *   var -> -Infinity:  inverted.
 */
static Expr* limit_real_base_power(Expr* f, Expr* lim_var, Expr* point,
                                   const AssumeCtx* actx) {
    if (!actx) return NULL;
    Expr* base = NULL;
    if (!match_power_in_var(f, lim_var, &base)) return NULL;
    bool to_pos = is_infinity_sym(point);
    bool to_neg = is_neg_infinity(point);
    if (!to_pos && !to_neg) return NULL;

    Expr* one = mk_int(1);
    int mag = 0;                       /* +1: base>1 ; -1: 0<base<1 ; 0: n/a */
    if (assume_known_gt(actx, base, one)) mag = +1;
    else if (assume_known_positive(actx, base) && assume_known_lt(actx, base, one)) mag = -1;
    expr_free(one);
    if (mag == 0) return NULL;

    bool blows_up = (mag == +1);       /* magnitude grows at +Infinity */
    if (to_neg) blows_up = !blows_up;
    return blows_up ? mk_sym("Infinity") : mk_int(0);
}

/* Dispatch Limit[Power[var, exp], var -> {±Infinity, 0}] with exp free of var
 * and its sign pinned by assumptions. exp may be a bare symbol (n > 0), a
 * domain-constrained symbol (Element[n, PositiveIntegers]), or a two-term
 * difference n - m carried by an ordering fact (from x^n / x^m).
 *
 *   var -> +Infinity:            exp > 0 -> Infinity, exp < 0 -> 0
 *   var -> 0, Direction FromAbove: exp > 0 -> 0,      exp < 0 -> Infinity
 *   var -> -Infinity:            only when exp is a known even integer
 *                                (exp > 0 -> Infinity); otherwise the negative
 *                                base makes the value complex -> bail (sound).
 */
static Expr* limit_var_power(Expr* f, Expr* lim_var, Expr* point, int dir,
                             const AssumeCtx* actx) {
    if (!actx) return NULL;
    if (!head_is(f, SYM_Power) || f->data.function.arg_count != 2) return NULL;
    Expr* b   = f->data.function.args[0];
    Expr* exp = f->data.function.args[1];
    if (!expr_eq(b, lim_var)) return NULL;
    if (!free_of(exp, lim_var)) return NULL;

    int es = exponent_sign_ctx(exp, actx);
    if (es == 0) return NULL;

    if (is_infinity_sym(point)) {
        return (es > 0) ? mk_sym("Infinity") : mk_int(0);
    }
    if (is_lit_zero(point) && dir == LIMIT_DIR_FROMABOVE) {
        return (es > 0) ? mk_int(0) : mk_sym("Infinity");
    }
    /* From any other direction a positive real exponent still sends the
     * power to 0: |x^e| = |x|^e for real e, whatever the phase of x. */
    if (is_lit_zero(point) && es > 0) return mk_int(0);
    if (is_neg_infinity(point)) {
        if (es > 0 && assume_known_even(actx, exp)) return mk_sym("Infinity");
        return NULL;
    }
    return NULL;
}

/* Cascade layer wrapping the two assumption-parametrised power dispatches so
 * they run for recursive sub-limits too (e.g. the 1/x^p the bounded envelope
 * hands back for Sin[x]/x^p), not only at the top level. Inert without an
 * assumption in scope. */
/* ---------------------------------------------------------------------- */
/* Layer -- one-sided limits at a branch cut                               */
/*                                                                         */
/* Log[g], Arg[g], g^p (p not an integer) and ArcTan[u, v] = Arg[u + I v]  */
/* are discontinuous across their cut (g on the negative real axis; v = 0  */
/* with u < 0). When g(x0) lies on the cut but g is not real near x0, the  */
/* side of the cut g approaches from is the sign s of Im g on the approach */
/* side, and on that side                                                  */
/*     Log[g]       = Log[-g] + s I Pi                                     */
/*     Arg[g]       = Arg[-g] + s Pi                                       */
/*     ArcTan[u, v] = ArcTan[-u, -v] + s Pi                                */
/*     g^p          = (-g)^p E^(s I Pi p)                                  */
/* each continuous at x0. Substituting x0 instead read the principal value */
/* on the cut, which is the s = +1 side whatever the direction:            */
/* Limit[ArcTan[-1, y], y -> 0, Direction -> "FromBelow"] was Pi (-Pi),    */
/* Limit[Log[-1 + I y], y -> 0, Direction -> "FromBelow"] was I Pi (-I Pi), */
/* and every Newton-Leibniz evaluation of an ArcTan[Cos[2x], -Sin[2x]]     */
/* antiderivative at x = Pi/2 telescoped across a 2 Pi jump.               */
/* A two-sided limit takes both sides and agrees only if they do. A g that */
/* is real near x0 (Log[x - 2] at x = 1) stays on the cut, where the       */
/* principal value IS the limit, and is left to substitution.              */
/*                                                                         */
/* The logarithmic special functions carry the same cut, with the same    */
/* s I Pi jump, because each is a logarithm plus an entire function       */
/* (DLMF 6.2, 6.6):                                                        */
/*     Ei[g]  = -ExpIntegralE[1, -g] + s I Pi                              */
/*     Ci[g]  = CosIntegral[-g] + s I Pi       (the entire part is even)   */
/*     Chi[g] = CoshIntegral[-g] + s I Pi                                  */
/* each continuous at x0 (-g is positive there).  Ei's value ON the cut is */
/* the real mean of the two sides, so substitution was wrong from either  */
/* side: the Newton-Leibniz antiderivative of Cos[x]^2/(a^2 + x^2) has    */
/* Ei[-2 a -/+ 2 I x] terms whose lower limit at x = 0+ read 0 for         */
/* -(Pi/(4 a)) E^(2a), and the integral gained a growing exponential.      */
/* ---------------------------------------------------------------------- */
typedef enum { CUT_LOG, CUT_ARG, CUT_ATAN2, CUT_POW, CUT_EI, CUT_CI, CUT_CHI } CutKind;

/* +1 / -1 for a numeric real of that sign, 0 for an exact or numeric zero,
 * 2 otherwise (symbolic, complex, unknown). */
static int cut_numeric_sign(Expr* v) {
    if (!v) return 2;
    /* An exact constant's sign is proved, not read off its machine value: an
     * unsimplified radical zero (the second argument of a pinned-cut ArcTan
     * at its pin point) is rounding noise of either sign, so the cut went
     * unseen and the limit read the principal value from the wrong side
     * (TRAGER_ADVERSARIAL_R3 D02). */
    if (expr_is_numeric_quantity(v) && !arg_is_inexact(v)) {
        int cs = flint_cert_real_sign(v);
        if (cs != -2) return cs;
    }
    Expr* n = simp(mk_fn1("N", expr_copy(v)));
    int r = 2;
    if (n && n->type == EXPR_INTEGER) r = n->data.integer > 0 ? 1 : n->data.integer < 0 ? -1 : 0;
    else if (n && n->type == EXPR_REAL) r = n->data.real > 0 ? 1 : n->data.real < 0 ? -1 : 0;
    if (n) expr_free(n);
    return r;
}

/* True iff e has a symbol other than x that is not a numeric constant. */
static bool cut_has_param(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name != x->data.symbol.name &&
               !expr_is_numeric_quantity(e);
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cut_has_param(e->data.function.args[i], x)) return true;
    return false;
}

/* e with every Arg[w] (w depending on x, all symbols real) replaced by
 * ArcTan[Re w, Im w], the two parts ComplexExpand-ed (owned).  ComplexExpand
 * keeps Arg symbolic, and Im of a square root comes back as
 * |w|^(1/2) Sin[Arg[w]/2]: the side-sign sub-limits then differentiated Arg
 * as if it were analytic (Derivative[1][Arg][1]) and the cut of
 * Log[-3 + Sqrt[1 + I x]] went unread.  ArcTan[u, v] is the same angle for
 * real u, v, and the limit layers know its cut. */
static Expr* cut_arg_to_atan(Expr* e, Expr* x, Expr* point) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, x)) return expr_copy(e);
    if (head_is(e, SYM_Arg) && e->data.function.arg_count == 1) {
        /* Only where w stays away from 0 at the point: ArcTan[0, 0] is
         * undefined (and messages), where Arg[0] is quietly 0. */
        Expr* w0 = subst_eval(e->data.function.args[0], x, point);
        bool nz = w0 && !is_divergent(w0) && expr_is_numeric_quantity(w0) &&
                  !is_lit_zero(w0) && zero_test_decide(w0) == ZERO_TEST_FALSE;
        if (w0) expr_free(w0);
        if (!nz) return expr_copy(e);
        Expr* w = cut_arg_to_atan(e->data.function.args[0], x, point);
        Expr* re = simp(mk_fn1("ComplexExpand", mk_fn1("Re", expr_copy(w))));
        Expr* im = simp(mk_fn1("ComplexExpand", mk_fn1("Im", w)));
        return mk_fn2("ArcTan", re, im);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = cut_arg_to_atan(e->data.function.args[i], x, point);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

/* The imaginary part of g for real x (owned): ComplexExpand when g holds no
 * parameter (x is the only symbol, and real), else Refine under x real and
 * the ambient assumptions, which does not presume a parameter real. */
static Expr* cut_imag_part(Expr* g, Expr* x, Expr* point) {
    /* Near a nonzero point x has the point's sign: under Element[x, Reals]
     * alone Im[Log[x]] is Arg[x], which made every real Log argument look
     * non-real and sent it down the side-sign machinery (minutes per limit). */
    int ps = cut_numeric_sign(point);
    Expr* xr = ps > 0 ? mk_fn2("Greater", expr_copy(x), mk_int(0))
             : ps < 0 ? mk_fn2("Less", expr_copy(x), mk_int(0))
             : mk_fn2("Element", expr_copy(x), mk_sym("Reals"));
    Expr* im;
    if (!cut_has_param(g, x)) {
        im = simp(mk_fn2("Refine", mk_fn1("ComplexExpand", mk_fn1("Im", expr_copy(g))), xr));
        if (im && contains_head_symbol(im, SYM_Arg)) {
            Expr* t = cut_arg_to_atan(im, x, point);
            expr_free(im);
            im = simp(t);
        }
    } else
        im = simp(mk_fn2("Refine", mk_fn1("Im", expr_copy(g)),
                         mk_fn2("And", xr, mk_sym("$Assumptions"))));
    return im;
}

/* The cut nodes of f on their cut at the point, collected post-order
 * (innermost first).  Each entry carries its kind and the quantity q (owned)
 * whose side sign picks the branch: v for ArcTan[u, v], Im g otherwise. */
typedef struct { Expr* node; CutKind kind; Expr* q; } CutNode;
typedef struct { CutNode* v; size_t n, cap; } CutSet;

static void cut_push(CutSet* cs, Expr* node, CutKind k, Expr* q) {
    if (cs->n == cs->cap) {
        cs->cap = cs->cap ? 2 * cs->cap : 8;
        cs->v = realloc(cs->v, cs->cap * sizeof(CutNode));
    }
    cs->v[cs->n].node = node; cs->v[cs->n].kind = k; cs->v[cs->n].q = q;
    cs->n++;
}

static void cut_find_all(Expr* e, LimitCtx* ctx, CutSet* cs) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, ctx->x)) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        cut_find_all(e->data.function.args[i], ctx, cs);
    size_t ac = e->data.function.arg_count;
    Expr* g = NULL;
    CutKind k = CUT_LOG;
    if (head_is(e, SYM_Log) && ac == 1) { g = e->data.function.args[0]; k = CUT_LOG; }
    else if (head_is(e, SYM_Arg) && ac == 1) { g = e->data.function.args[0]; k = CUT_ARG; }
    else if (head_is(e, SYM_ExpIntegralEi) && ac == 1) { g = e->data.function.args[0]; k = CUT_EI; }
    else if (head_is(e, SYM_CosIntegral) && ac == 1) { g = e->data.function.args[0]; k = CUT_CI; }
    else if (head_is(e, SYM_CoshIntegral) && ac == 1) { g = e->data.function.args[0]; k = CUT_CHI; }
    else if (head_is(e, SYM_Power) && ac == 2 && free_of(e->data.function.args[1], ctx->x)) {
        Expr* p = e->data.function.args[1];
        bool frac = (p->type == EXPR_REAL && p->data.real != floor(p->data.real)) ||
                    head_is(p, SYM_Rational);
        if (frac) { g = e->data.function.args[0]; k = CUT_POW; }
    } else if (head_is(e, SYM_ArcTan) && ac == 2) {
        Expr* u = e->data.function.args[0];
        Expr* v = e->data.function.args[1];
        if (free_of(v, ctx->x)) return;
        Expr* u0 = subst_eval(u, ctx->x, ctx->point);
        Expr* v0 = subst_eval(v, ctx->x, ctx->point);
        bool on = cut_numeric_sign(u0) == -1 && cut_numeric_sign(v0) == 0;
        expr_free(u0); expr_free(v0);
        if (on) cut_push(cs, e, CUT_ATAN2, expr_copy(v));
        return;
    }
    if (!g || free_of(g, ctx->x)) return;
    Expr* g0 = subst_eval(g, ctx->x, ctx->point);
    bool neg = cut_numeric_sign(g0) == -1;
    expr_free(g0);
    if (!neg) return;
    Expr* im = cut_imag_part(g, ctx->x, ctx->point);
    if (!im || is_lit_zero(im)) { if (im) expr_free(im); return; }   /* real g */
    cut_push(cs, e, k, im);
}

static void cut_set_free(CutSet* cs) {
    for (size_t i = 0; i < cs->n; i++) expr_free(cs->v[i].q);
    free(cs->v);
}

bool limit_point_on_branch_cut(Expr* f, Expr* x, Expr* point) {
    if (!f || !x || x->type != EXPR_SYMBOL || !point) return false;
    if (!expr_is_numeric_quantity(point)) return false;
    int ps = cut_numeric_sign(point);
    if (ps == 2) return false;                     /* not a finite real */
    LimitCtx ctx = { x, point, LIMIT_DIR_TWOSIDED, 0, 0, NULL };
    CutSet cs = { NULL, 0, 0 };
    cut_find_all(f, &ctx, &cs);
    bool on = cs.n > 0;
    cut_set_free(&cs);
    return on;
}

/* The least common denominator of the rational exponents on x-dependent
 * bases in e (1 when there are none), capped at 24: the denominator of the
 * Puiseux exponents q can have at a branch point. */
static int64_t cut_puiseux_den(const Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return 1;
    int64_t d = 1;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_Rational) &&
        !free_of(e->data.function.args[0], x)) {
        const Expr* den = e->data.function.args[1]->data.function.args[1];
        if (den->type == EXPR_INTEGER && den->data.integer > 1 && den->data.integer <= 24)
            d = den->data.integer;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int64_t di = cut_puiseux_den(e->data.function.args[i], x);
        int64_t a = d, b = di;
        while (b) { int64_t t = a % b; a = b; b = t; }
        d = d / a * di;
        if (d > 24) return 24;
    }
    return d;
}

/* Sign of q on the approach side (side = +1 from above, -1 from below) from
 * its leading term c (side (x - x0))^k: sign(c), (side (x - x0))^k being
 * positive there.  The order k runs over j/D, D the denominator of the
 * Puiseux exponents q can have (cut_puiseux_den), up to 6: at a branch point
 * of q the leading term has a fractional order -- v of the pinned ArcTan of
 * E1 (SI II) is c (x - 1)^(1/4) + ... at x = 1, which no integer k found, so
 * the limit at the branch point was left open and the definite integral on
 * {1, 21/20} came back unevaluated (R6-C04).  0 when undecided. */
static int cut_side_sign(Expr* q, LimitCtx* ctx, int side) {
    int64_t D = cut_puiseux_den(q, ctx->x);
    for (int64_t j = 1; j <= 6 * D; j++) {
        Expr* d = side > 0 ? mk_fn2("Plus", expr_copy(ctx->x), mk_neg(expr_copy(ctx->point)))
                           : mk_fn2("Plus", expr_copy(ctx->point), mk_neg(expr_copy(ctx->x)));
        Expr* k = D == 1 ? mk_int(-j) : simp(mk_fn2("Rational", mk_int(-j), mk_int(D)));
        Expr* r = simp(mk_fn2("Times", expr_copy(q), mk_fn2("Power", d, k)));
        LimitCtx sub = *ctx; sub.depth += 1; sub.dir = side;
        Expr* c = compute_limit(r, &sub);
        expr_free(r);
        if (!c) return 0;
        int sg = cut_numeric_sign(c);
        expr_free(c);
        if (sg == 0) continue;                       /* vanishes faster */
        if (sg == 2) return 0;
        return sg;
    }
    return 0;
}

/* The side-continuous branch of one cut node (owned). */
static Expr* cut_branch(const CutNode* c, int s) {
    Expr* node = c->node;
    if (c->kind == CUT_ATAN2)
        return mk_fn2("Plus",
                   mk_fn2("ArcTan", mk_neg(expr_copy(node->data.function.args[0])),
                                    mk_neg(expr_copy(node->data.function.args[1]))),
                   mk_times(mk_int(s), mk_sym("Pi")));
    Expr* g = node->data.function.args[0];
    if (c->kind == CUT_LOG)
        return mk_fn2("Plus", mk_fn1("Log", mk_neg(expr_copy(g))),
                      mk_times(mk_times(mk_int(s), mk_sym("I")), mk_sym("Pi")));
    if (c->kind == CUT_ARG)
        return mk_fn2("Plus", mk_fn1("Arg", mk_neg(expr_copy(g))),
                      mk_times(mk_int(s), mk_sym("Pi")));
    if (c->kind == CUT_EI || c->kind == CUT_CI || c->kind == CUT_CHI) {
        Expr* cont = c->kind == CUT_EI
            ? mk_neg(mk_fn2("ExpIntegralE", mk_int(1), mk_neg(expr_copy(g))))
            : mk_fn1(c->kind == CUT_CI ? "CosIntegral" : "CoshIntegral",
                     mk_neg(expr_copy(g)));
        return mk_fn2("Plus", cont,
                      mk_times(mk_times(mk_int(s), mk_sym("I")), mk_sym("Pi")));
    }
    Expr* p = node->data.function.args[1];
    return mk_times(mk_fn2("Power", mk_neg(expr_copy(g)), expr_copy(p)),
                    mk_fn2("Power", mk_sym("E"),
                           mk_times(mk_times(mk_times(mk_int(s), mk_sym("I")),
                                             mk_sym("Pi")), expr_copy(p))));
}

/* e with each cut node (pointer identity) replaced by its branch (copied). */
static Expr* cut_replace_all(Expr* e, const CutSet* cs, Expr** repl) {
    for (size_t i = 0; i < cs->n; i++)
        if (e == cs->v[i].node) return expr_copy(repl[i]);
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = n ? malloc(n * sizeof(Expr*)) : NULL;
    for (size_t i = 0; i < n; i++) a[i] = cut_replace_all(e->data.function.args[i], cs, repl);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

/* -ExpIntegralE[1, c] for a positive numeric c is ExpIntegralEi[-c] (Ei is
 * real on its cut, the mean of the two sides): the Ei branch below goes
 * through E1 only to stay continuous at the point, so its constant is put
 * back in the integrand's own vocabulary.  Owned copy. */
static Expr* cut_e1_to_ei(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy(e);
    if (head_is(e, SYM_ExpIntegralE) && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[0]->data.integer == 1 &&
        expr_is_numeric_quantity(e->data.function.args[1]) &&
        cut_numeric_sign(e->data.function.args[1]) == 1)
        return mk_neg(mk_fn1("ExpIntegralEi", mk_neg(expr_copy(e->data.function.args[1]))));
    size_t n = e->data.function.arg_count;
    Expr** a = n ? malloc(n * sizeof(Expr*)) : NULL;
    for (size_t i = 0; i < n; i++) a[i] = cut_e1_to_ei(e->data.function.args[i]);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

/* The limit from one side: every cut node replaced at once by its branch on
 * that side (outermost replacement wins, so a node nested inside another
 * cut node is subsumed -- its own branch is re-derived by the recursion). */
static Expr* cut_one_sided(Expr* f, const CutSet* cs, LimitCtx* ctx, int side) {
    Expr** repl = calloc(cs->n, sizeof(Expr*));
    int* sgn = calloc(cs->n, sizeof(int));
    bool ok = true;
    for (size_t i = 0; i < cs->n && ok; i++) {
        int s = 0;
        for (size_t j = 0; j < i && !s; j++)     /* the same q: the same sign */
            if (expr_eq(cs->v[j].q, cs->v[i].q)) s = sgn[j];
        if (!s) s = cut_side_sign(cs->v[i].q, ctx, side);
        if (s != 1 && s != -1) { ok = false; break; }
        sgn[i] = s;
        repl[i] = cut_branch(&cs->v[i], s);
    }
    free(sgn);
    Expr* r = NULL;
    if (ok) {
        Expr* f2 = simp(cut_replace_all(f, cs, repl));
        LimitCtx sub = *ctx; sub.depth += 1; sub.dir = side;
        r = compute_limit(f2, &sub);
        expr_free(f2);
        bool ei = false;
        for (size_t i = 0; i < cs->n; i++) if (cs->v[i].kind == CUT_EI) ei = true;
        if (r && ei) {
            Expr* t = simp(cut_e1_to_ei(r));
            expr_free(r);
            r = t;
        }
    }
    for (size_t i = 0; i < cs->n; i++) if (repl[i]) expr_free(repl[i]);
    free(repl);
    return r;
}

/* ---------------------------------------------------------------------- */
/* Layer -- Ei / Ci / Chi at a zero of their argument                      */
/*                                                                         */
/* At g = 0 these heads are EulerGamma + a logarithm + a convergent power  */
/* series in g (DLMF 6.6.1-2, 6.6.5):                                      */
/*   Ei[g]  = EulerGamma + (Log[g] - Log[1/g])/2 + Sum g^k/(k k!)          */
/*   Ci[g]  = EulerGamma + Log[g] + Sum (-1)^k g^(2k)/(2k (2k)!)           */
/*   Chi[g] = EulerGamma + Log[g] + Sum g^(2k)/(2k (2k)!)                  */
/* (Ei is real on the negative axis, hence the symmetric log; Ci and Chi   */
/* take the principal Log there.)  A limit in which the log singularity    */
/* cancels against another log -- an antiderivative x Log[g] - c Ei[g] at  */
/* a zero of g -- is then an ordinary limit of logarithms.  The series is  */
/* truncated at two orders and the limit accepted only when they agree, so */
/* a factor that amplifies the remainder is caught as a disagreement.      */
/* ---------------------------------------------------------------------- */

static Expr* ls_find(Expr* e, LimitCtx* ctx, int* kind) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, ctx->x)) return NULL;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* r = ls_find(e->data.function.args[i], ctx, kind);
        if (r) return r;
    }
    if (e->data.function.arg_count != 1) return NULL;
    int k = head_is(e, SYM_ExpIntegralEi) ? 1 : head_is(e, SYM_CosIntegral) ? 2
          : head_is(e, SYM_CoshIntegral) ? 3 : 0;
    if (!k) return NULL;
    Expr* g = e->data.function.args[0];
    if (free_of(g, ctx->x)) return NULL;
    Expr* g0 = subst_eval(g, ctx->x, ctx->point);
    bool z = g0 && is_lit_zero(g0);
    if (g0) expr_free(g0);
    if (!z) return NULL;
    *kind = k;
    return e;
}

static Expr* ls_expansion(Expr* g, int kind, int K, int gsign) {
    Expr* lg = mk_fn1("Log", expr_copy(g));
    /* gsign = the sign of a REAL g on the approach side (0: unknown): Ei's log
     * term is then the plain real Log[gsign g] -- the symmetric form's
     * Log[1/g] costs the later layers minutes at a log singularity. */
    if (kind == 1 && gsign != 0) {
        expr_free(lg);
        lg = mk_fn1("Log", mk_times(mk_int(gsign), expr_copy(g)));
    }
    Expr* logpart = (kind == 1 && gsign == 0)
        ? mk_times(make_rational(1, 2),
                   mk_fn2("Plus", lg, mk_neg(mk_fn1("Log", mk_fn2("Power", expr_copy(g), mk_int(-1))))))
        : lg;
    Expr* acc = mk_fn2("Plus", mk_sym("EulerGamma"), logpart);
    for (int k = 1; k <= K; k++) {
        int p = (kind == 1) ? k : 2 * k;
        Expr* fact = simp(mk_fn1("Factorial", mk_int(p)));
        Expr* den = mk_times(mk_int(p), fact);
        Expr* term = mk_times(mk_fn2("Power", den, mk_int(-1)),
                              mk_fn2("Power", expr_copy(g), mk_int(p)));
        if (kind == 2 && (k & 1)) term = mk_neg(term);
        acc = mk_fn2("Plus", acc, term);
    }
    return acc;
}

static Expr* layer_logsingular_special(Expr* f, LimitCtx* ctx) {
    if (!is_numeric_literal_point(ctx->point) &&
        !(expr_is_numeric_quantity(ctx->point) && cut_numeric_sign(ctx->point) != 2))
        return NULL;
    if (ctx->depth > 40) return NULL;
    int kind = 0;
    Expr* node = ls_find(f, ctx, &kind);

    if (!node) return NULL;
    Expr* g = node->data.function.args[0];
    int gsign = 0;
    if (kind == 1 && (ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW)) {
        Expr* im = cut_imag_part(g, ctx->x, ctx->point);
        if (im && is_lit_zero(im)) gsign = cut_side_sign(g, ctx, ctx->dir);
        if (im) expr_free(im);
    }
    Expr* lim[2] = { NULL, NULL };
    /* Orders 1 and 2: the power terms vanish at g = 0, so the agreement of
     * two low orders is the check; high orders only multiply the cost of
     * the nested limits (g^6 of 5 + 6 Log[x] cost minutes). */
    static const int KS[2] = { 1, 2 };
    for (int t = 0; t < 2; t++) {
        Expr* rep = ls_expansion(g, kind, KS[t], gsign);
        CutSet one = { NULL, 0, 0 };
        cut_push(&one, node, CUT_LOG, mk_int(0));
        Expr* reps[1] = { rep };
        Expr* f2 = simp(cut_replace_all(f, &one, reps));
        cut_set_free(&one);
        expr_free(rep);
        LimitCtx sub = *ctx; sub.depth += 1;
        lim[t] = f2 ? compute_limit(f2, &sub) : NULL;

        if (f2) expr_free(f2);
        if (!lim[t]) break;
    }
    Expr* out = NULL;
    if (lim[0] && lim[1]) {
        Expr* d = simp(mk_fn2("Plus", expr_copy(lim[0]), mk_neg(expr_copy(lim[1]))));
        bool same = expr_eq(lim[0], lim[1]) || is_lit_zero(d) ||
                    (d && zero_test_decide(d) == ZERO_TEST_TRUE);
        if (d) expr_free(d);
        if (same) { out = lim[1]; lim[1] = NULL; }
    }
    if (lim[0]) expr_free(lim[0]);
    if (lim[1]) expr_free(lim[1]);
    return out;
}

static bool contains_imaginary_unit(Expr* e);
static bool contains_complex_atom(Expr* e);
/* Sign of N[v] (+1/0/-1, 2 undecided); consumes v. */
static int ic_sign(Expr* v) { return lim_numeric_sign(v); }

/* g0 (the argument's value at the point) lies on the principal cut of the
 * inverse function `h`.  Cuts: ArcTan, ArcSinh on the imaginary axis beyond
 * +-I; ArcTanh, ArcSin, ArcCos on the real axis beyond +-1; ArcCosh on the
 * real axis below 1. */
static bool invtrig_on_cut(const char* h, Expr* g0) {
    if (!expr_is_numeric_quantity(g0)) return false;
    int re = ic_sign(mk_fn1("Re", expr_copy(g0)));
    int im = ic_sign(mk_fn1("Im", expr_copy(g0)));
    if (h == SYM_ArcTan || h == SYM_ArcSinh) {
        if (re != 0) return false;
        int c = ic_sign(mk_fn2("Plus", mk_fn1("Abs", mk_fn1("Im", expr_copy(g0))), mk_int(-1)));
        return c == 1 || c == 0;            /* the branch points +-I too */
    }
    if (im != 0) return false;
    if (h == SYM_ArcCosh)
        return ic_sign(mk_fn2("Plus", mk_fn1("Re", expr_copy(g0)), mk_int(-1))) == -1;
    /* Strictly beyond +-1: at the branch points themselves ArcSin, ArcCos
     * are continuous and ArcTanh's log pole is read by the other layers. */
    return ic_sign(mk_fn2("Plus", mk_fn1("Abs", mk_fn1("Re", expr_copy(g0))), mk_int(-1))) == 1;
}

/* Replace each inverse trig/hyperbolic node whose argument sits on its cut
 * at the point by its principal Log form (DLMF 4.23.19, 4.23.26, 4.37.19,
 * 4.37.24), so the Log/power cut machinery below decides the side
 * the approach comes from: ArcTan[2 I + x] from below is -Pi + I ArcTanh[2],
 * not its principal value I ArcTanh[2]. */
static Expr* rewrite_invtrig_on_cut(Expr* e, LimitCtx* ctx, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, ctx->x)) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = rewrite_invtrig_on_cut(e->data.function.args[i], ctx, changed);
    Expr* node = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    if (n != 1 || node->data.function.head->type != EXPR_SYMBOL) return node;
    const char* h = node->data.function.head->data.symbol.name;
    /* The reciprocal heads are their base head at 1/z, off the cut and so
     * wherever a one-sided limit looks (ArcSec[z] = ArcCos[1/z], ArcCsc =
     * ArcSin, ArcCot = ArcTan, ArcSech = ArcCosh, ArcCsch = ArcSinh,
     * ArcCoth = ArcTanh): the base head's cut test and Log form below then
     * decide the side.  ArcSech[2 + I x] from above was its principal value
     * I Pi/3 from both sides (-I Pi/3 from above). */
    bool recip = true;
    if (h == SYM_ArcSec) h = SYM_ArcCos;
    else if (h == SYM_ArcCsc) h = SYM_ArcSin;
    else if (h == SYM_ArcCot) h = SYM_ArcTan;
    else if (h == SYM_ArcSech) h = SYM_ArcCosh;
    else if (h == SYM_ArcCsch) h = SYM_ArcSinh;
    else if (h == SYM_ArcCoth) h = SYM_ArcTanh;
    else recip = false;
    if (h != SYM_ArcTan && h != SYM_ArcTanh && h != SYM_ArcSin && h != SYM_ArcCos &&
        h != SYM_ArcSinh && h != SYM_ArcCosh) return node;
    Expr* z0 = node->data.function.args[0];
    /* A real argument on a real-axis cut stays on the cut along a real
     * approach: the principal value is continuous there, no side to pick. */
    if ((h == SYM_ArcTanh || h == SYM_ArcSin || h == SYM_ArcCos || h == SYM_ArcCosh) &&
        (ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW ||
         ctx->dir == LIMIT_DIR_TWOSIDED || ctx->dir == LIMIT_DIR_REALS) &&
        !contains_imaginary_unit(z0) && !contains_complex_atom(z0) &&
        lim_numeric_sign(mk_fn1("Im", expr_copy(ctx->point))) == 0)
        return node;
    Expr* z = recip ? simp(mk_fn2("Power", expr_copy(z0), mk_int(-1))) : expr_copy(z0);
    Expr* g0 = subst_eval(z, ctx->x, ctx->point);
    bool on = g0 && !is_divergent(g0) && invtrig_on_cut(h, g0);
    if (g0) expr_free(g0);
    if (!on) { expr_free(z); return node; }
    Expr* I = mk_sym("I");
    Expr* r;
    if (h == SYM_ArcTan)        /* (I/2)(Log[1 - I z] - Log[1 + I z]) */
        r = mk_times(mk_times(expr_copy(I), mk_fn2("Power", mk_int(2), mk_int(-1))),
                     mk_fn2("Plus", mk_fn1("Log", mk_fn2("Plus", mk_int(1), mk_neg(mk_times(expr_copy(I), expr_copy(z))))),
                                    mk_neg(mk_fn1("Log", mk_fn2("Plus", mk_int(1), mk_times(expr_copy(I), expr_copy(z)))))));
    else if (h == SYM_ArcTanh)  /* (Log[1 + z] - Log[1 - z])/2 */
        r = mk_times(mk_fn2("Power", mk_int(2), mk_int(-1)),
                     mk_fn2("Plus", mk_fn1("Log", mk_fn2("Plus", mk_int(1), expr_copy(z))),
                                    mk_neg(mk_fn1("Log", mk_fn2("Plus", mk_int(1), mk_neg(expr_copy(z)))))));
    else if (h == SYM_ArcSin || h == SYM_ArcCos) {   /* -I Log[I z + Sqrt[1 - z^2]] */
        Expr* as = mk_times(mk_neg(expr_copy(I)),
            mk_fn1("Log", mk_fn2("Plus", mk_times(expr_copy(I), expr_copy(z)),
                mk_fn2("Power", mk_fn2("Plus", mk_int(1), mk_neg(mk_fn2("Power", expr_copy(z), mk_int(2)))),
                       mk_fn2("Power", mk_int(2), mk_int(-1))))));
        r = (h == SYM_ArcSin) ? as
            : mk_fn2("Plus", mk_times(mk_sym("Pi"), mk_fn2("Power", mk_int(2), mk_int(-1))), mk_neg(as));
    } else if (h == SYM_ArcSinh) /* Log[z + Sqrt[1 + z^2]] */
        r = mk_fn1("Log", mk_fn2("Plus", expr_copy(z),
                mk_fn2("Power", mk_fn2("Plus", mk_int(1), mk_fn2("Power", expr_copy(z), mk_int(2))),
                       mk_fn2("Power", mk_int(2), mk_int(-1)))));
    else {
        /* ArcCosh: 2 Log[Sqrt[(z + 1)/2] + Sqrt[(z - 1)/2]] (Kahan), exact
         * for the principal branch everywhere.  Both roots have Re >= 0, so
         * the Log's argument never meets the negative real axis: the whole
         * jump is carried by the two square roots, whose arguments are linear
         * in z and whose sides the cut reader reads directly.  The textbook
         * Log[z + Sqrt[z + 1] Sqrt[z - 1]] puts the Log itself on its cut
         * with an argument whose imaginary part nests both roots. */
        Expr* half = make_rational(1, 2);
        r = mk_times(mk_int(2), mk_fn1("Log", mk_fn2("Plus",
                mk_fn2("Power", mk_times(expr_copy(half), mk_fn2("Plus", expr_copy(z), mk_int(1))), expr_copy(half)),
                mk_fn2("Power", mk_times(expr_copy(half), mk_fn2("Plus", expr_copy(z), mk_int(-1))), expr_copy(half)))));
        expr_free(half);
    }
    expr_free(I);
    expr_free(z);
    expr_free(node);
    *changed = true;
    return r;
}

static Expr* layer_branch_cut_side(Expr* f, LimitCtx* ctx) {
    if (ctx->dir != LIMIT_DIR_FROMABOVE && ctx->dir != LIMIT_DIR_FROMBELOW &&
        ctx->dir != LIMIT_DIR_TWOSIDED && ctx->dir != LIMIT_DIR_REALS) return NULL;
    if (ctx->depth > 40) return NULL;
    /* Inverse functions on their cut, at any numeric point (ArcTan at I). */
    if (expr_is_numeric_quantity(ctx->point) && !is_divergent(ctx->point)) {
        bool ch = false;
        Expr* fr = rewrite_invtrig_on_cut(f, ctx, &ch);
        if (ch) {
            Expr* fe = simp(fr);
            LimitCtx sub = *ctx; sub.depth += 1;
            Expr* r = compute_limit(fe, &sub);
            expr_free(fe);
            /* A constant read through the Log forms is stated as Re + I Im:
             * 2 Log[-I Sqrt[3/2] - I/Sqrt[2]] is -I Pi + Log[2 + Sqrt[3]]. */
            if (r && expr_is_numeric_quantity(r) && !is_divergent(r) &&
                (contains_imaginary_unit(r) || contains_complex_atom(r))) {
                Expr* ce = simp(mk_fn1("ComplexExpand", expr_copy(r)));
                if (ce && expr_is_numeric_quantity(ce) && !is_divergent(ce)) {
                    expr_free(r);
                    r = ce;
                } else if (ce) {
                    expr_free(ce);
                }
            }
            return r;
        }
        expr_free(fr);
    }
    /* A finite numeric point: a literal, or an exact constant like Pi/2. */
    if (!is_numeric_literal_point(ctx->point) &&
        !(expr_is_numeric_quantity(ctx->point) && cut_numeric_sign(ctx->point) != 2))
        return NULL;
    CutSet cs = { NULL, 0, 0 };
    cut_find_all(f, ctx, &cs);
    if (cs.n == 0) { free(cs.v); return NULL; }
    Expr* out = NULL;
    if (ctx->dir == LIMIT_DIR_FROMABOVE || ctx->dir == LIMIT_DIR_FROMBELOW) {
        out = cut_one_sided(f, &cs, ctx, ctx->dir);
    } else {
        Expr* up = cut_one_sided(f, &cs, ctx, LIMIT_DIR_FROMABOVE);
        Expr* dn = up ? cut_one_sided(f, &cs, ctx, LIMIT_DIR_FROMBELOW) : NULL;
        if (up && dn) {
            Expr* d = simp(mk_fn2("Plus", expr_copy(up), mk_neg(expr_copy(dn))));
            bool same = is_lit_zero(d) ||
                        (d && zero_test_decide(d) == ZERO_TEST_TRUE);
            if (d) expr_free(d);
            if (same) { out = up; up = NULL; }
            else out = mk_sym("Indeterminate");   /* the two sides differ */
        }
        if (up) expr_free(up);
        if (dn) expr_free(dn);
    }
    cut_set_free(&cs);
    return out;
}

static Expr* layer_param_power(Expr* f, LimitCtx* ctx) {
    if (!ctx->assume) return NULL;
    Expr* r = limit_var_power(f, ctx->x, ctx->point, ctx->dir, ctx->assume);
    if (r) return r;
    return limit_real_base_power(f, ctx->x, ctx->point, ctx->assume);
}

/* Extract the `Direction -> ...` option (if any) from a list of option
 * arguments. Returns the raw option value (borrowed from opts) or NULL
 * when no Direction option was supplied. */
static Expr* find_direction_opt(Expr** opts, size_t nopts) {
    for (size_t i = 0; i < nopts; i++) {
        Expr* o = opts[i];
        if (head_is(o, SYM_Rule) && o->data.function.arg_count == 2 &&
            is_sym(o->data.function.args[0], "Direction")) {
            return o->data.function.args[1];
        }
        if (head_is(o, SYM_RuleDelayed) && o->data.function.arg_count == 2 &&
            is_sym(o->data.function.args[0], "Direction")) {
            return o->data.function.args[1];
        }
    }
    return NULL;
}

/* Extract the `Method -> ...` option (if any) from a list of option
 * arguments. Returns the raw option value (borrowed from opts) or NULL
 * when no Method option was supplied. */
static Expr* find_method_opt(Expr** opts, size_t nopts) {
    for (size_t i = 0; i < nopts; i++) {
        Expr* o = opts[i];
        if ((head_is(o, SYM_Rule) || head_is(o, SYM_RuleDelayed)) &&
            o->data.function.arg_count == 2 &&
            is_sym(o->data.function.args[0], "Method")) {
            return o->data.function.args[1];
        }
    }
    return NULL;
}

/* Handle Limit[f, {x1 -> a1, ..., xn -> an}] by iterated right-to-left
 * folding: the innermost (rightmost) rule's Limit is computed first. */
static Expr* run_iterated(Expr* f, Expr* rule_list, int dir, int method, int depth,
                          const AssumeCtx* assume) {
    Expr* current = expr_copy(f);
    size_t n = rule_list->data.function.arg_count;
    for (size_t i = n; i-- > 0; ) {
        Expr* rule = rule_list->data.function.args[i];
        Expr *var, *point;
        if (!split_rule(rule, &var, &point)) { expr_free(current); return NULL; }
        LimitCtx ctx = { var, point, dir, depth, method, assume };
        Expr* next = compute_limit(current, &ctx);
        expr_free(current);
        if (!next) return NULL;
        current = next;
    }
    return current;
}

/* ---------------------------------------------------------------------- */
/* Multivariate limits: polar/spherical path-dependence analysis           */
/* ---------------------------------------------------------------------- */
/* run_multivariate moves the point to the origin, then mv_origin either
 * CERTIFIES the joint limit (limit_mv.c: continuity, squeeze, a norm
 * majorant uniform in the direction, radial and removable reductions,
 * definite rational functions), or REFUTES it with two paths of provably
 * different limits (rays from the polar / spherical radial limit, sampled
 * rays, coordinate hyperplanes, curves hugging the denominator's zero set
 * with powers from its Newton polygon), or leaves it unevaluated.  Rays
 * that agree prove nothing: the polar radial limit at a fixed angle is
 * only ever a path value. */

/* Compute Limit[f_polar, r -> r0, Direction -> "FromAbove"]. r is a
 * fresh symbol; r0 is 0 (origin) or Infinity. Returns a new Expr* or
 * NULL if the inner limit cannot be resolved. */
static Expr* limit_r_fromabove(Expr* f_polar, Expr* r_sym, int kind) {
    Expr* point = (kind == 0) ? mk_int(0) : mk_sym("Infinity");
    /* Multivariate/polar path does not yet thread parameter assumptions. */
    LimitCtx sub = { r_sym, point, LIMIT_DIR_FROMABOVE, 0, LIMIT_M_AUTOMATIC, NULL };
    Expr* res = compute_limit(f_polar, &sub);
    expr_free(point);
    return res;
}

/* For every multi-argument angle substitution we make, check that the
 * substituted `f` is free of the original variables. Mathilda's
 * ReplaceAll doesn't recurse through evaluation so we always simp().
 *
 * Order of substitution matters: we must replace all variables
 * simultaneously rather than one at a time, otherwise e.g. replacing
 * `x -> r Cos[t]` then `y -> r Sin[t]` would leave the expression
 * referencing the fresh `r` and `t` while `y` has only just vanished.
 * We ReplaceAll with a list of rules. */
static Expr* subst_all(Expr* f, Expr** vars, Expr** vals, size_t n) {
    Expr** rules = calloc(n, sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        rules[i] = mk_fn2("Rule", expr_copy(vars[i]), expr_copy(vals[i]));
    }
    Expr* rule_list = expr_new_function(mk_sym("List"), rules, n);
    free(rules);
    Expr* ra = mk_fn2("ReplaceAll", expr_copy(f), rule_list);
    return simp(ra);
}

/* Polar substitution at origin or infinity for 2D. Returns the r-limit
 * result as an expression in `angle_sym`, or NULL. */
static Expr* polar_2d_limit(Expr* f, Expr** vars, int kind,
                            Expr* r_sym, Expr* t_sym) {
    /* x = r Cos[t], y = r Sin[t] */
    Expr* rcos = simp(mk_times(expr_copy(r_sym), mk_fn1("Cos", expr_copy(t_sym))));
    Expr* rsin = simp(mk_times(expr_copy(r_sym), mk_fn1("Sin", expr_copy(t_sym))));
    Expr* vals[2] = { rcos, rsin };
    Expr* f_polar = subst_all(f, vars, vals, 2);
    expr_free(rcos); expr_free(rsin);

    /* Simplify before the r-limit: cancelling the common r-powers exposes
     * shapes like ArcTan[(r Sin[t])^2/((r Cos[t])^2 + (r Cos[t])^3)] as
     * ArcTan[Tan[t]^2/(1 + r Cos[t])], removing the buried 0/0 that
     * Mathilda's arithmetic would otherwise fold to a spurious 0. */
    Expr* f_simp = simp(mk_fn1("Simplify", f_polar));
    Expr* rlim = limit_r_fromabove(f_simp, r_sym, kind);
    expr_free(f_simp);
    return rlim;
}

/* Spherical substitution for 3D joint limits at the origin. */
static Expr* polar_3d_limit(Expr* f, Expr** vars, int kind,
                            Expr* r_sym, Expr* t_sym, Expr* p_sym) {
    /* x = r Sin[p] Cos[t], y = r Sin[p] Sin[t], z = r Cos[p] */
    Expr* sp = mk_fn1("Sin", expr_copy(p_sym));
    Expr* cp = mk_fn1("Cos", expr_copy(p_sym));
    Expr* ct = mk_fn1("Cos", expr_copy(t_sym));
    Expr* st = mk_fn1("Sin", expr_copy(t_sym));
    Expr* vx = simp(mk_times(expr_copy(r_sym), mk_times(expr_copy(sp), expr_copy(ct))));
    Expr* vy = simp(mk_times(expr_copy(r_sym), mk_times(expr_copy(sp), expr_copy(st))));
    Expr* vz = simp(mk_times(expr_copy(r_sym), expr_copy(cp)));
    expr_free(sp); expr_free(cp); expr_free(ct); expr_free(st);
    Expr* vals[3] = { vx, vy, vz };
    Expr* f_sph = subst_all(f, vars, vals, 3);
    expr_free(vx); expr_free(vy); expr_free(vz);

    /* Simplify first (see polar_2d_limit) so buried 0/0 shapes cancel. */
    Expr* f_simp = simp(mk_fn1("Simplify", f_sph));
    Expr* rlim = limit_r_fromabove(f_simp, r_sym, kind);
    expr_free(f_simp);
    return rlim;
}

static int cx_same_value(Expr* a, Expr* b);

/* ---------------------------------------------------------------------- */
/* Refutation by path values                                               */
/* ---------------------------------------------------------------------- */
/* A path value is the limit of f along one concrete path into the origin  */
/* (a ray, a curve, a coordinate hyperplane).  Two provably different path */
/* values, or a path along which the limit provably does not exist         */
/* (Indeterminate), prove the joint limit does not exist.  Agreement of    */
/* any number of paths proves nothing: x^2 y/(x^4 + y^2) is 0 on every     */
/* line.  An Interval (an envelope) is no value and is ignored.            */
typedef struct { Expr* ref; bool refuted; } MvPaths;

static bool mv_has_interval(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Interval)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mv_has_interval(e->data.function.args[i])) return true;
    return false;
}

/* Record a path value (consumed); true once refuted. */
static bool mv_paths_add(MvPaths* pr, Expr* L) {
    if (!L) return pr->refuted;
    if (pr->refuted || mv_has_interval(L)) { expr_free(L); return pr->refuted; }
    if (is_indeterminate(L)) { expr_free(L); pr->refuted = true; return true; }
    if (!pr->ref) { pr->ref = L; return false; }
    if (cx_same_value(L, pr->ref) == 0) pr->refuted = true;
    expr_free(L);
    return pr->refuted;
}

/* The limit of f along (x1, ..., xn) = path(t), t -> 0+ (NULL when f is
 * undefined all along the path, or the limit is unresolved). */
static Expr* mv_path_limit(Expr* f, Expr** vars, Expr** path, size_t n, Expr* t) {
    Expr* g = subst_all(f, vars, path, n);
    /* A path inside a hole of f's domain (Sin[x y]/(x y) on y = 0) is no
     * path: f is undefined all along it. */
    if (!g || is_divergent(g)) { if (g) expr_free(g); return NULL; }
    Expr* zero = mk_int(0);
    LimitCtx c = { t, zero, LIMIT_DIR_FROMABOVE, 1, LIMIT_M_AUTOMATIC, NULL };
    Expr* r = compute_limit(g, &c);
    expr_free(g); expr_free(zero);
    if (r && expr_contains(r, t)) { expr_free(r); r = NULL; }
    return r;
}

/* Rays x_j = c_j t: the axes (when the coordinate hyperplanes belong to the
 * domain), the diagonal, a mixed-sign diagonal and a skewed one. */
static void mv_sample_rays(Expr* f, Expr** vars, size_t n, bool axes_ok, MvPaths* pr) {
    size_t maxd = n + 3, nd = 0;
    int* dirs = (int*)calloc(maxd * n, sizeof(int));
    if (axes_ok)
        for (size_t i = 0; i < n; i++, nd++) dirs[nd * n + i] = 1;
    for (size_t j = 0; j < n; j++) dirs[nd * n + j] = 1;
    nd++;
    for (size_t j = 0; j < n; j++) dirs[nd * n + j] = (j + 1 == n) ? -1 : 1;
    nd++;
    for (size_t j = 0; j < n; j++) dirs[nd * n + j] = (int)j + 1;
    nd++;
    Expr* t = mk_sym("$LimitPathT$");
    Expr** path = (Expr**)calloc(n, sizeof(Expr*));
    for (size_t d = 0; d < nd && !pr->refuted; d++) {
        for (size_t j = 0; j < n; j++) {
            int c = dirs[d * n + j];
            path[j] = c == 0 ? mk_int(0) : simp(mk_times(mk_int(c), expr_copy(t)));
        }
        mv_paths_add(pr, mv_path_limit(f, vars, path, n, t));
        for (size_t j = 0; j < n; j++) { expr_free(path[j]); path[j] = NULL; }
    }
    free(path);
    free(dirs);
    expr_free(t);
}

/* One sample value for a polar angle: rational multiples of Pi and a
 * plain rational, all strictly inside (0, Pi/2) so they name valid
 * directions in every quadrant convention, while avoiding the axis
 * degeneracies at 0 / Pi/2 where Tan blows up. */
static Expr* mk_angle_value(int idx) {
    static const int tbl[][3] = {   /* {numerator, denominator, timesPi} */
        {1, 6, 1}, {1, 4, 1}, {1, 3, 1}, {1, 5, 1}, {2, 7, 1}, {2, 5, 0}
    };
    int n = (int)(sizeof(tbl) / sizeof(tbl[0]));
    const int* t = tbl[((idx % n) + n) % n];
    Expr* frac = mk_fn2("Times", mk_int(t[0]),
                        mk_fn2("Power", mk_int(t[1]), mk_int(-1)));
    return t[2] ? mk_times(frac, mk_sym("Pi")) : frac;
}
#define N_ANGLE_SAMPLES 6

/* Path values from the polar radial limit `rlim` (a function of the angle
 * symbols): the r-limit at a fixed angle is the limit along that ray.  An
 * angle-free value is the common value of every ray -- a path value, NOT
 * the joint limit.  Does not take ownership of `rlim`. */
static void mv_polar_rays(Expr* rlim, Expr** angle_syms, size_t n_angles, Expr* r_sym, MvPaths* pr) {
    Expr* s = simp(expr_copy(rlim));
    if (expr_contains(s, r_sym)) { expr_free(s); return; }
    bool angular = false;
    for (size_t j = 0; j < n_angles; j++)
        if (expr_contains(s, angle_syms[j])) { angular = true; break; }
    if (!angular) { mv_paths_add(pr, s); return; }
    for (int k = 0; k < N_ANGLE_SAMPLES && !pr->refuted; k++) {
        Expr* v = expr_copy(s);
        for (size_t j = 0; j < n_angles; j++) {
            Expr* a = mk_angle_value(k + (int)j);
            Expr* nv = subst_eval(v, angle_syms[j], a);
            expr_free(a); expr_free(v); v = nv;
        }
        bool clean = true;
        for (size_t j = 0; j < n_angles && clean; j++)
            if (expr_contains(v, angle_syms[j])) clean = false;
        if (!clean) { expr_free(v); continue; }
        mv_paths_add(pr, v);
    }
    expr_free(s);
}

/* The lowest-degree homogeneous part of the polynomial p in (x, y); *deg its
 * degree.  NULL for p = 0. */
static Expr* mv2_lowest_part(Expr* p, Expr* x, Expr* y, int* deg) {
    Expr* s = mk_sym("$LimitMVs$");
    Expr* ps = simp(mk_fn1("Expand", subst_eval_own(subst_eval_own(expr_copy(p), x, mk_times(expr_copy(s), expr_copy(x))),
                                                    y, mk_times(expr_copy(s), expr_copy(y)))));
    Expr* cl = simp(mk_fn2("CoefficientList", ps, expr_copy(s)));
    expr_free(s);
    Expr* out = NULL;
    if (head_is(cl, SYM_List))
        for (size_t i = 0; i < cl->data.function.arg_count; i++)
            if (!is_lit_zero(cl->data.function.args[i])) {
                out = expr_copy(cl->data.function.args[i]); *deg = (int)i; break;
            }
    expr_free(cl);
    return out;
}

/* The exponent vectors {a, b} of the monomials x^a y^b of the polynomial
 * p, appended to (ea, eb) up to `cap`. */
static void mv2_monomial_exponents(Expr* p, Expr* x, Expr* y, int64_t* ea, int64_t* eb,
                                   size_t* ne, size_t cap) {
    Expr* cr = simp(mk_fn2("CoefficientRules", expr_copy(p), mk_fn2("List", expr_copy(x), expr_copy(y))));
    if (head_is(cr, SYM_List))
        for (size_t i = 0; i < cr->data.function.arg_count && *ne < cap; i++) {
            Expr* r = cr->data.function.args[i];
            if (!head_is(r, SYM_Rule)) continue;
            Expr* ex = r->data.function.args[0];
            if (!head_is(ex, SYM_List) || ex->data.function.arg_count != 2) continue;
            Expr* a = ex->data.function.args[0];
            Expr* b = ex->data.function.args[1];
            if (a->type != EXPR_INTEGER || b->type != EXPR_INTEGER) continue;
            ea[*ne] = a->data.integer; eb[*ne] = b->data.integer; (*ne)++;
        }
    expr_free(cr);
}

/* Exponents k > 0 balancing two monomials x^a1 y^b1, x^a2 y^b2 on y ~ x^k
 * (a1 + k b1 = a2 + k b2): the slopes of the Newton polygon of N and D,
 * and of every other monomial pair, so a numerator monomial balanced
 * against a denominator one is among them.  Appended to ks (owned) up to
 * `cap`. */
static void mv2_newton_exponents(const int64_t* ea, const int64_t* eb, size_t ne,
                                 Expr** ks, size_t* nk, size_t cap) {
    for (size_t i = 0; i < ne && *nk < cap; i++)
        for (size_t j = i + 1; j < ne && *nk < cap; j++) {
            int64_t num = ea[i] - ea[j], den = eb[j] - eb[i];
            if (den == 0 || num == 0 || (num > 0) != (den > 0)) continue;
            Expr* k = simp(mk_fn2("Rational", mk_int(num), mk_int(den)));
            bool dup = false;
            for (size_t q = 0; q < *nk && !dup; q++) dup = expr_eq(ks[q], k);
            if (dup) expr_free(k); else ks[(*nk)++] = k;
        }
}

/* Curves x = s t, y = lambda s t + c t^k (and x = c t^k, y = s t when the
 * x-axis direction is a zero direction), s = +-1, for each zero direction
 * lambda and each exponent k.  `axes_ok` false drops the curves lying in a
 * coordinate hyperplane (outside f's domain after x -> 1/x^2). */
static void mv2_curves(Expr* f, Expr* x, Expr* y, Expr** lams, size_t nl, bool xdir,
                       Expr** ks, size_t nk, bool axes_ok, MvPaths* pr) {
    static const int cs[] = { 0, 1, -1, 2 };
    Expr* t = mk_sym("$LimitMVt$");
    Expr* vars[2] = { x, y };
    for (size_t li = 0; li <= nl && !pr->refuted; li++) {
        bool on_x = (li == nl);
        if (on_x && !xdir) break;
        bool lam_zero = on_x || is_lit_zero(lams[li]);
        for (size_t ki = 0; ki < nk && !pr->refuted; ki++)
            for (int ci = 0; ci < 4 && !pr->refuted; ci++) {
                int c = cs[ci];
                if (c == 0 && (ki > 0 || (lam_zero && !axes_ok))) continue;
                for (int s = 1; s >= -1 && !pr->refuted; s -= 2) {
                    Expr* tk = mk_fn2("Power", expr_copy(t), expr_copy(ks[ki]));
                    Expr* st = mk_times(mk_int(s), expr_copy(t));
                    Expr* path[2];
                    if (on_x) { path[0] = mk_times(mk_int(c), tk); path[1] = st; }
                    else {
                        path[0] = st;
                        path[1] = mk_fn2("Plus", mk_times(expr_copy(lams[li]), expr_copy(path[0])),
                                         mk_times(mk_int(c), tk));
                    }
                    path[0] = simp(path[0]); path[1] = simp(path[1]);
                    mv_paths_add(pr, mv_path_limit(f, vars, path, 2, t));
                    expr_free(path[0]); expr_free(path[1]);
                }
            }
    }
    expr_free(t);
}

/* Two-variable refutation from the denominator's geometry.  For f = N/D
 * with D polynomial, the paths that can carry a different value hug a real
 * zero direction y = lambda x of D's lowest homogeneous part D_m (a curve
 * where |D| is small), with a power k read off the Newton polygon of D (and
 * N when it is polynomial).  For a rational f whose D_m is definite the
 * ratio N_m/D_m varies with the direction unless it is constant, and
 * nn == m with a non-constant ratio is refuted on two rays. */
static void mv2_refute(Expr* f, Expr* x, Expr* y, bool axes_ok, MvPaths* pr) {
    Expr* tog = simp(mk_fn1("Together", expr_copy(f)));
    Expr* num = simp(mk_fn1("Numerator", expr_copy(tog)));
    Expr* den = simp(mk_fn1("Denominator", tog));
    Expr* vl = mk_fn2("List", expr_copy(x), expr_copy(y));
    Expr* q1 = simp(mk_fn2("PolynomialQ", expr_copy(num), expr_copy(vl)));
    Expr* q2 = simp(mk_fn2("PolynomialQ", expr_copy(den), vl));
    bool num_poly = is_sym(q1, "True"), den_poly = is_sym(q2, "True");
    expr_free(q1); expr_free(q2);

    static const int kn[] = { 1, 3, 2, 5, 3, 4, 6 };     /* default k = kn/kd */
    static const int kd[] = { 1, 2, 1, 2, 1, 1, 1 };
    Expr* ks[16]; size_t nk = 0;
    for (int i = 0; i < 7; i++) ks[nk++] = simp(mk_fn2("Rational", mk_int(kn[i]), mk_int(kd[i])));

    Expr** lams = NULL; size_t nl = 0;
    bool xdir = true;
    if (den_poly && !is_lit_zero(den)) {
        int m = 0;
        Expr* Dm = mv2_lowest_part(den, x, y, &m);
        if (Dm) {
            Expr* l = mk_sym("$LimitMVl$");
            Expr* d1 = simp(mk_fn1("Expand", subst_eval_own(subst_eval_own(expr_copy(Dm), x, mk_int(1)), y, expr_copy(l))));
            Expr* d0 = subst_eval_own(subst_eval_own(expr_copy(Dm), x, mk_int(0)), y, mk_int(1));
            xdir = is_lit_zero(d0);
            lams = (Expr**)calloc(1, sizeof(Expr*));
            if (!free_of(d1, l)) {
                Expr* sol = simp(mk_fn1("Quiet", mk_fn3("NSolve", mk_fn2("Equal", expr_copy(d1), mk_int(0)),
                                                        expr_copy(l), mk_sym("Reals"))));
                if (head_is(sol, SYM_List)) {
                    free(lams);
                    lams = (Expr**)calloc(sol->data.function.arg_count + 1, sizeof(Expr*));
                    for (size_t i = 0; i < sol->data.function.arg_count; i++) {
                        Expr* r = sol->data.function.args[i];
                        if (head_is(r, SYM_List) && r->data.function.arg_count == 1 &&
                            head_is(r->data.function.args[0], SYM_Rule)) {
                            Expr* v = r->data.function.args[0]->data.function.args[1];
                            lams[nl++] = simp(mk_fn1("Rationalize", expr_copy(v)));
                        }
                    }
                }
                expr_free(sol);
            }
            /* Definite D_m (no zero direction): rational f with nn == m and
             * a direction-dependent N_m/D_m has no limit (two rays). */
            bool definite = !xdir;
            if (definite && !free_of(d1, l)) {
                Expr* cr = simp(mk_fn2("CountRoots", expr_copy(d1), expr_copy(l)));
                definite = cr->type == EXPR_INTEGER && cr->data.integer == 0;
                expr_free(cr);
            }
            if (definite && num_poly && !is_lit_zero(num)) {
                int nn = 0;
                Expr* Nn = mv2_lowest_part(num, x, y, &nn);
                if (Nn && nn == m) {
                    Expr* qq = simp(mk_fn1("Together", mk_fn2("Divide", expr_copy(Nn), expr_copy(Dm))));
                    if (!(free_of(qq, x) && free_of(qq, y))) pr->refuted = true;
                    expr_free(qq);
                }
                if (Nn) expr_free(Nn);
            }
            expr_free(l); expr_free(d1); expr_free(d0); expr_free(Dm);
        }
        int64_t ea[32], eb[32];
        size_t ne = 0;
        mv2_monomial_exponents(den, x, y, ea, eb, &ne, 16);
        if (num_poly) mv2_monomial_exponents(num, x, y, ea, eb, &ne, 32);
        mv2_newton_exponents(ea, eb, ne, ks, &nk, 16);
    }
    if (!lams) lams = (Expr**)calloc(1, sizeof(Expr*));
    if (nl == 0) {
        /* No zero direction found (or D not polynomial): the axis-tangent
         * curves y = c x^k still probe the non-polynomial structure. */
        lams[nl++] = mk_int(0);
    }
    if (!pr->refuted) mv2_curves(f, x, y, lams, nl, xdir, ks, nk, axes_ok, pr);
    for (size_t i = 0; i < nl; i++) expr_free(lams[i]);
    free(lams);
    for (size_t i = 0; i < nk; i++) expr_free(ks[i]);
    expr_free(num); expr_free(den);
}

/* Univariate sub-limits for the certification layer (limit_mv.c). */
static Expr* mv_uni_cb(Expr* g, Expr* var, Expr* point, bool from_above, void* ctx) {
    (void)ctx;
    LimitCtx c = { var, point, from_above ? LIMIT_DIR_FROMABOVE : LIMIT_DIR_TWOSIDED, 1,
                   LIMIT_M_AUTOMATIC, NULL };
    Expr* r = compute_limit(g, &c);
    if (r && expr_contains(r, var)) { expr_free(r); r = NULL; }
    return r;
}

/* The joint limit at the origin: a certificate (limit_mv.c), or a proof of
 * two different path values (Indeterminate), or NULL (left unevaluated).
 * `axes_ok` is false when the coordinate hyperplanes are not in f's domain
 * (an infinite coordinate mapped to x -> 1/x^2). */
static Expr* mv_origin(Expr* f, Expr** vars, size_t n, bool axes_ok) {
    Expr* cert = limit_mv_certify(f, vars, n, mv_uni_cb, NULL);
    if (cert) return cert;

    MvPaths pr = { NULL, false };
    /* Rays, read off the polar / spherical radial limit. */
    if (n == 2 || n == 3) {
        Expr* r_sym = mk_sym("$LimitPolarR$");
        Expr* t_sym = mk_sym("$LimitPolarTheta$");
        Expr* p_sym = mk_sym("$LimitPolarPhi$");
        Expr* rlim = (n == 2) ? polar_2d_limit(f, vars, 0, r_sym, t_sym)
                              : polar_3d_limit(f, vars, 0, r_sym, t_sym, p_sym);
        if (rlim) {
            Expr* angs[2] = { t_sym, p_sym };
            mv_polar_rays(rlim, angs, n - 1, r_sym, &pr);
            expr_free(rlim);
        }
        expr_free(r_sym); expr_free(t_sym); expr_free(p_sym);
    }
    if (!pr.refuted) mv_sample_rays(f, vars, n, axes_ok, &pr);

    /* The polar form reads the angle generically, so a coordinate
     * hyperplane on which f is a different function is invisible to it:
     * x^y is (r Cos[t])^(r Sin[t]) -> 1 for every Cos[t] != 0, but on x = 0
     * it is 0^y, which has no limit.  A restriction undefined identically
     * (Sin[x y]/(x y) at x = 0) is a hole in f's domain and is skipped. */
    for (size_t i = 0; i < n && axes_ok && !pr.refuted; i++) {
        Expr* zero = mk_int(0);
        Expr* g = subst_eval(f, vars[i], zero);
        expr_free(zero);
        if (!is_divergent(g)) {
            Expr* li = NULL;
            if (n == 2) {
                Expr* z0 = mk_int(0);
                LimitCtx ctx = { vars[1 - i], z0, LIMIT_DIR_TWOSIDED, 0, LIMIT_M_AUTOMATIC, NULL };
                li = compute_limit(g, &ctx);
                expr_free(z0);
                if (li && expr_contains(li, vars[1 - i])) { expr_free(li); li = NULL; }
            } else {
                Expr** vv = (Expr**)malloc((n - 1) * sizeof(Expr*));
                for (size_t j = 0, k = 0; j < n; j++) if (j != i) vv[k++] = vars[j];
                li = mv_origin(g, vv, n - 1, true);
                free(vv);
            }
            mv_paths_add(&pr, li);
        }
        expr_free(g);
    }
    /* Curves hugging the zero set of the denominator. */
    if (!pr.refuted && n == 2) mv2_refute(f, vars[0], vars[1], axes_ok, &pr);

    if (pr.ref) expr_free(pr.ref);
    return pr.refuted ? mk_sym("Indeterminate") : NULL;
}

/* The value v of a branch-cut head's argument lies where the head is
 * analytic (off its cut): a positive real for Log and a non-integer power,
 * a real strictly inside (-1, 1) for ArcSin/ArcCos/ArcTanh, any real for
 * ArcTan/ArcSinh, a real > 1 for ArcCosh, |v| > 1 for ArcCoth/ArcSec/ArcCsc,
 * a nonzero real for ArcCot.  Anything else is undecided (false). */
static bool mv_off_cut(const char* h, Expr* v) {
    if (!expr_is_numeric_quantity(v)) return false;
    if (lim_numeric_sign(mk_fn1("Im", expr_copy(v))) != 0) return false;
    if (h == SYM_Log || h == SYM_Power) return lim_numeric_sign(expr_copy(v)) == 1;
    if (h == SYM_ArcTan || h == SYM_ArcSinh) return true;
    if (h == SYM_ArcCot) return lim_numeric_sign(expr_copy(v)) != 0;
    Expr* a1 = mk_fn2("Plus", mk_fn1("Abs", expr_copy(v)), mk_int(-1));   /* |v| - 1 */
    int s = lim_numeric_sign(a1);
    if (h == SYM_ArcSin || h == SYM_ArcCos || h == SYM_ArcTanh) return s == -1;
    if (h == SYM_ArcCoth || h == SYM_ArcSec || h == SYM_ArcCsc) return s == 1;
    if (h == SYM_ArcCosh) return lim_numeric_sign(mk_fn2("Plus", expr_copy(v), mk_int(-1))) == 1;
    return false;
}

/* Structural continuity at a finite point: every subterm containing a
 * variable has a finite value at the point (so no reciprocal of a
 * vanishing quantity, no Csc[0], no Log[0]); no discontinuous or unknown
 * head (Floor, Sign, an undefined f) is applied to the variables; every
 * branch-cut head's argument is off its cut.  `rules` substitutes the
 * point simultaneously. */
static bool mv_subterms_continuous(Expr* e, Expr* vars, Expr* rules, int depth) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    bool has_var = false;
    for (size_t i = 0; i < vars->data.function.arg_count && !has_var; i++)
        if (expr_contains(e, vars->data.function.args[i])) has_var = true;
    if (!has_var) return true;
    if (depth > 64) return false;
    Expr* v = simp(mk_fn2("ReplaceAll", expr_copy(e), expr_copy(rules)));
    bool ok = !is_divergent(v);
    expr_free(v);
    if (!ok) return false;
    Expr* hd = e->data.function.head;
    if (hd->type != EXPR_SYMBOL) return false;
    const char* h = hd->data.symbol.name;
    if (!is_known_head_symbol(h) || h == SYM_Sum || h == SYM_Product) return false;
    size_t n = e->data.function.arg_count;
    bool cut = h == SYM_Log || h == SYM_ArcSin || h == SYM_ArcCos || h == SYM_ArcTan ||
               h == SYM_ArcCot || h == SYM_ArcSinh || h == SYM_ArcCosh || h == SYM_ArcTanh ||
               h == SYM_ArcCoth || h == SYM_ArcSec || h == SYM_ArcCsc;
    if (h == SYM_Power && n == 2) {
        Expr* p = e->data.function.args[1];
        bool int_p = p->type == EXPR_INTEGER || p->type == EXPR_BIGINT;
        if (!int_p) {
            /* b^p off the cut of b, with an exponent free of the variables
             * (a variable exponent: b^p = E^(p Log b), the same cut). */
            Expr* bv = simp(mk_fn2("ReplaceAll", expr_copy(e->data.function.args[0]), expr_copy(rules)));
            bool off = is_sym(e->data.function.args[0], "E") || mv_off_cut(SYM_Power, bv);
            expr_free(bv);
            if (!off) return false;
        }
    } else if (cut) {
        if (n != 1) return false;
        Expr* av = simp(mk_fn2("ReplaceAll", expr_copy(e->data.function.args[0]), expr_copy(rules)));
        bool off = mv_off_cut(h, av);
        expr_free(av);
        if (!off) return false;
    }
    for (size_t i = 0; i < n; i++)
        if (!mv_subterms_continuous(e->data.function.args[i], vars, rules, depth + 1)) return false;
    return true;
}

/* Handle Limit[f, {x1,...,xn} -> {a1,...,an}] as a joint limit. */
static Expr* run_multivariate(Expr* f_in, Expr* vars, Expr* points) {
    if (!head_is(vars, SYM_List) || !head_is(points, SYM_List)) return NULL;
    size_t n = vars->data.function.arg_count;
    if (n != points->data.function.arg_count) return NULL;
    if (n < 2) return NULL;

    /* Limit is HoldAll, so any user-defined `f[x, y]` reaches us
     * unexpanded. Run one evaluation pass so subsequent structural
     * checks see the real expression tree (e.g. so the 0/0 scan can
     * find Power[x^2 + x^3, -1] inside an ArcTan). */
    Expr* f = simp(expr_copy(f_in));

    /* Continuity at a finite point: f, or its cancelled form ((x^2 - y^2)/
     * (x - y) is x + y), is the value at the point when every subterm is
     * finite there (mv_subterms_continuous).  The substitution is
     * simultaneous: x -> 0 first would fold Sin[x] Csc[y] to 0 before
     * Csc[0] is ever seen. */
    bool all_finite = true;
    for (size_t i = 0; i < n; i++) {
        Expr* p = points->data.function.args[i];
        if (is_divergent(p)) { all_finite = false; break; }
    }
    if (all_finite) {
        Expr** rr = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++)
            rr[i] = mk_fn2("Rule", expr_copy(vars->data.function.args[i]),
                           expr_copy(points->data.function.args[i]));
        Expr* rules = expr_new_function(mk_sym("List"), rr, n);
        free(rr);
        Expr* tg = simp(mk_fn1("Together", expr_copy(f)));
        Expr* forms[2] = { f, tg };
        Expr* value = NULL;
        for (int k = 0; k < 2 && !value; k++) {
            if (k == 1 && expr_eq(tg, f)) break;
            if (!mv_subterms_continuous(forms[k], vars, rules, 0)) continue;
            Expr* v = simp(mk_fn2("ReplaceAll", expr_copy(forms[k]), expr_copy(rules)));
            bool clean = !is_divergent(v);
            for (size_t i = 0; i < n && clean; i++)
                if (expr_contains(v, vars->data.function.args[i])) clean = false;
            if (clean) value = v; else expr_free(v);
        }
        expr_free(tg); expr_free(rules);
        if (value) { expr_free(f); return value; }
    }

    /* Move the point to the origin: x -> a + x at a finite coordinate,
     * x -> 1/x^2 (-1/x^2) at Infinity (-Infinity).  Every path into the
     * origin with all coordinates nonzero is then a path to the point and
     * conversely; the coordinate hyperplanes at an infinite coordinate are
     * outside the domain (axes_ok false).  A mixed point such as
     * {0, Infinity} is handled the same way. */
    bool axes_ok = true;
    Expr** vals = (Expr**)calloc(n, sizeof(Expr*));
    Expr** vars_arr = (Expr**)calloc(n, sizeof(Expr*));
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        Expr* v = vars->data.function.args[i];
        Expr* p = points->data.function.args[i];
        vars_arr[i] = v;
        if (is_lit_zero(p)) vals[i] = expr_copy(v);
        else if (is_infinity_sym(p)) {
            vals[i] = mk_fn2("Power", expr_copy(v), mk_int(-2)); axes_ok = false;
        } else if (is_neg_infinity(p)) {
            vals[i] = mk_neg(mk_fn2("Power", expr_copy(v), mk_int(-2))); axes_ok = false;
        } else if (!is_divergent(p) && expr_is_numeric_quantity(p)) {
            vals[i] = mk_fn2("Plus", expr_copy(p), expr_copy(v));
        } else ok = false;
    }
    /* The variables must be distinct symbols for the shift to be a change
     * of coordinates. */
    for (size_t i = 0; i < n && ok; i++) {
        if (vars_arr[i]->type != EXPR_SYMBOL) ok = false;
        for (size_t j = 0; j < i && ok; j++) if (expr_eq(vars_arr[i], vars_arr[j])) ok = false;
    }
    Expr* result = NULL;
    if (ok) {
        Expr* g = subst_all(f, vars_arr, vals, n);
        result = mv_origin(g, vars_arr, n, axes_ok);
        expr_free(g);
    }
    for (size_t i = 0; i < n; i++) if (vals[i]) expr_free(vals[i]);
    free(vals);
    free(vars_arr);
    expr_free(f);
    return result;
}

/* ---------------------------------------------------------------------- */
/* Public entry point                                                      */
/* ---------------------------------------------------------------------- */
/* True iff `e` structurally contains the imaginary unit I -- as a bare
 * Symbol "I", as Complex[a, b] with b != 0, or nested inside any
 * function-call / Plus / Times children. Used by the branch-cut
 * post-pass to tell whether the principal-branch result actually
 * picked up an imaginary part. */
static bool contains_imaginary_unit(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type == EXPR_FUNCTION) {
        if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2) {
            Expr* im = e->data.function.args[1];
            if (im->type == EXPR_INTEGER) return im->data.integer != 0;
            if (im->type == EXPR_REAL)    return im->data.real != 0.0;
            return true;
        }
        if (contains_imaginary_unit(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (contains_imaginary_unit(e->data.function.args[i])) return true;
        }
    }
    return false;
}

/* True iff e contains an explicit Complex[] (the imaginary unit I is
 * Complex[0, 1]). */
static bool contains_complex_atom(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Complex", -1)) return true;
    if (contains_complex_atom(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_complex_atom(e->data.function.args[i])) return true;
    return false;
}

/* Replace each Abs[z] whose argument is complex-valued (contains Complex[]) by
 * ComplexExpand[Abs[z], {}] = Sqrt[Re[z]^2 + Im[z]^2], so Abs[x + I a] folds to
 * Sqrt[x^2 + a^2] before the limit sees it (otherwise the modulus is dropped). */
static Expr* rewrite_abs_complex(Expr* e, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy(e);
    if (head_name_is(e, "Abs", 1) && contains_complex_atom(e->data.function.args[0])) {
        *changed = true;
        return simp(mk_fn2("ComplexExpand", mk_fn1("Abs", expr_copy(e->data.function.args[0])),
                           expr_new_function(mk_sym("List"), NULL, 0)));
    }
    size_t n = e->data.function.arg_count;
    Expr* head = rewrite_abs_complex(e->data.function.head, changed);
    Expr** args = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        args[i] = rewrite_abs_complex(e->data.function.args[i], changed);
    Expr* r = expr_new_function(head, args, n);
    free(args);
    return r;
}

/* Preprocess the integrand once at the top level: fold Abs-of-complex, then
 * Refine under the effective assumptions (so e.g. Sin[a Pi + x] with
 * a in Integers reduces to (-1)^a Sin[x] before the cascade). Always returns an
 * owned expression (a copy when nothing changed); the caller frees it. */
static Expr* limit_preprocess(Expr* f, Expr** opts, size_t nopts) {
    bool changed = false;
    Expr* cur = rewrite_abs_complex(f, &changed);

    Expr* opt = find_assumptions_opt(opts, nopts);     /* borrowed */
    Expr* assum = NULL;
    if (opt && !is_sym(opt, "Automatic")) {
        assum = expr_copy(opt);
    } else {
        Expr* amb = read_dollar_assumptions();          /* owned; True when unset */
        if (amb && !is_sym(amb, "True") && !is_sym(amb, "Automatic")) assum = amb;
        else if (amb) expr_free(amb);
    }
    if (assum) {
        /* Under builtin_limit's Block the ambient $Assumptions IS the option.
         * Passing it again as Refine's second argument would evaluate it first,
         * and Element[a, Integers] evaluates to True when $Assumptions holds it,
         * so Refine would see no assumption at all.  One-argument Refine reads
         * the ambient value instead. */
        Expr* amb = read_dollar_assumptions();
        bool ambient_is_assum = amb && expr_eq(amb, assum);
        if (amb) expr_free(amb);
        Expr* refined;
        if (ambient_is_assum) {
            expr_free(assum);
            refined = simp(mk_fn1("Refine", expr_copy(cur)));
        } else {
            refined = simp(mk_fn2("Refine", expr_copy(cur), assum)); /* consumes assum */
        }
        if (refined && !expr_eq(refined, cur)) { expr_free(cur); cur = refined; }
        else if (refined) expr_free(refined);
    }
    return cur;
}

/* ---------------------------------------------------------------------- */
/* Real approach: the variable is real                                     */
/*                                                                         */
/* On a real approach (a real point or +-Infinity, a real direction) the   */
/* variable is real, so Re[x] = x, Im[x] = 0, Conjugate[x] = x, and the    */
/* modulus of a power with a real exponent is the power of the modulus.    */
/* Those heads are not analytic, and left in place they reach the Series   */
/* and log layers as opaque "constants" (Abs[2^n/n]^(1/n) read 1).         */
/* ---------------------------------------------------------------------- */

/* e is real-valued for real x: built from x and real numeric constants by
 * Plus, Times, integer powers, powers of a positive constant base, and the
 * real elementary functions of a real argument. */
static bool lim_real_valued(Expr* e, Expr* x) {
    if (!e) return false;
    if (expr_eq(e, x)) return true;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
    if (head_is(e, SYM_Rational)) return true;
    if (e->type == EXPR_SYMBOL)
        return is_sym(e, "Pi") || is_sym(e, "E") || is_sym(e, "EulerGamma") ||
               is_sym(e, "GoldenRatio") || is_sym(e, "Catalan");
    if (e->type != EXPR_FUNCTION) return false;
    size_t n = e->data.function.arg_count;
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < n; i++)
            if (!lim_real_valued(e->data.function.args[i], x)) return false;
        return true;
    }
    if (head_is(e, SYM_Power) && n == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (!lim_real_valued(b, x) || !lim_real_valued(p, x)) return false;
        if (p->type == EXPR_INTEGER || p->type == EXPR_BIGINT) return true;
        if (!free_of(b, x)) return false;
        return is_sym(b, "E") || lim_numeric_sign(expr_copy(b)) == 1;
    }
    static const char* const realfn[] = { "Exp", "Sin", "Cos", "Sinh", "Cosh", "Tanh",
        "ArcTan", "ArcSinh", "Abs", "Erf", NULL };
    if (n == 1)
        for (int k = 0; realfn[k]; k++)
            if (head_name_is(e, realfn[k], 1)) return lim_real_valued(e->data.function.args[0], x);
    return false;
}

/* Rewrite Re/Im/Conjugate of a real-valued g, and split Abs over products
 * and real-exponent powers (|c^h| = |c|^h for real h: |Exp[h Log c]| =
 * Exp[h Log|c|]).  Owned copy; *changed set when anything moved. */
static Expr* lim_realify(Expr* e, Expr* x, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, x)) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = lim_realify(e->data.function.args[i], x, changed);
    Expr* node = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    /* DiracDelta[g] vanishes wherever g != 0, and a nonconstant g has only
     * isolated zeros on the real line, so off the point (where a limit
     * looks) it is identically 0: Limit[DiracDelta[x], x -> 0] is 0, not the
     * substituted DiracDelta[0]. */
    if (head_is(node, SYM_DiracDelta) && n >= 1) {
        expr_free(node);
        *changed = true;
        return mk_int(0);
    }
    if (n != 1) return node;
    Expr* g = node->data.function.args[0];
    if (!lim_real_valued(g, x)) {
        if (head_is(node, SYM_Abs) && head_is(g, SYM_Times)) {
            size_t m = g->data.function.arg_count;
            Expr** b = (Expr**)malloc(m * sizeof(Expr*));
            for (size_t i = 0; i < m; i++) b[i] = mk_fn1("Abs", expr_copy(g->data.function.args[i]));
            Expr* t = expr_new_function(expr_new_symbol(SYM_Times), b, m);
            free(b);
            expr_free(node);
            *changed = true;
            bool c2 = false;
            Expr* r = lim_realify(t, x, &c2);
            expr_free(t);
            return r;
        }
        if (head_is(node, SYM_Abs) && head_is(g, SYM_Power) && g->data.function.arg_count == 2 &&
            lim_real_valued(g->data.function.args[1], x) && !free_of(g->data.function.args[1], x)) {
            Expr* r = mk_fn2("Power", mk_fn1("Abs", expr_copy(g->data.function.args[0])),
                             expr_copy(g->data.function.args[1]));
            expr_free(node);
            *changed = true;
            return r;
        }
        return node;
    }
    Expr* r = NULL;
    if (head_is(node, SYM_Re) || head_is(node, SYM_Conjugate)) r = expr_copy(g);
    else if (head_is(node, SYM_Im)) r = mk_int(0);
    if (!r) return node;
    expr_free(node);
    *changed = true;
    return r;
}

/* The limit of f along the ray x = a + d s, s -> 0+ (NULL if undecided). */
static Expr* dp_ray_limit(Expr* f, Expr* x, Expr* point, Expr* d, int method,
                          const AssumeCtx* actx) {
    Expr* s = mk_sym("$LimitRay$");
    Expr* xs = simp(mk_fn2("Plus", expr_copy(point), mk_times(expr_copy(d), expr_copy(s))));
    Expr* g = subst_eval(f, x, xs);
    expr_free(xs);
    Expr* zero = mk_int(0);
    LimitCtx ctx = { s, zero, LIMIT_DIR_FROMABOVE, 0, method, actx };
    Expr* r = compute_limit(g, &ctx);
    expr_free(g);
    if (r && expr_contains(r, s)) { expr_free(r); r = NULL; }
    expr_free(zero); expr_free(s);
    return r;
}

/* True when every degenerate node of f is constant on a whole complex
 * neighbourhood of the point: a power whose exponent has a numeric value
 * with nonzero real part there, or an infinite constant times a factor with
 * a finite nonzero numeric value there. */
static bool dp_all_locally_constant(Expr* e, Expr* x, Expr* point) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!dp_all_locally_constant(e->data.function.args[i], x, point)) return false;
    Expr* v = NULL;
    if (dp_is_power_node(e, x)) {
        Expr* e0 = subst_eval(e->data.function.args[1], x, point);
        v = mk_fn1("Re", e0);
    } else if (dp_is_times_node(e, x)) {
        Expr* g = mk_int(1);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!free_of(e->data.function.args[i], x))
                g = mk_times(g, expr_copy(e->data.function.args[i]));
        Expr* g0 = subst_eval(g, x, point);
        expr_free(g);
        v = mk_fn1("Abs", g0);
    } else if (dp_is_infexp_node(e, x)) {
        return false;
    } else {
        return true;
    }
    Expr* vv = simp(v);
    bool ok = !is_divergent(vv) && expr_is_numeric_quantity(vv);
    int sg = ok ? lim_numeric_sign(expr_copy(vv)) : 2;
    expr_free(vv);
    return ok && (sg == 1 || sg == -1);
}

/* Direction -> I (d the direction) or Complexes (d NULL) for an f holding a
 * degenerate constant power (layer_degenerate_power): 0^(t^2) is 0 along the
 * real axis but ComplexInfinity along the imaginary one, so a complex
 * approach cannot be read off the real two-sided limit.  Direction -> d is
 * the ray a + d s.  Complexes is every direction: rays that disagree prove
 * Indeterminate; rays that agree prove the value only when every node is
 * locally constant on a full neighbourhood (finitely many rays cannot see a
 * high-order zero of the exponent), and otherwise the limit is undecided. */
static Expr* dp_complex_direction_limit(Expr* f, Expr* x, Expr* point, Expr* d,
                                        int method, const AssumeCtx* actx) {
    if (d) return dp_ray_limit(f, x, point, d, method, actx);
    static const int ray_re[4] = { 1, -1, 0, 0 };
    static const int ray_im[4] = { 0, 0, 1, -1 };
    Expr* common = NULL;
    for (int i = 0; i < 4; i++) {
        Expr* di = simp(mk_fn2("Complex", mk_int(ray_re[i]), mk_int(ray_im[i])));
        Expr* r = dp_ray_limit(f, x, point, di, method, actx);
        expr_free(di);
        if (r && is_indeterminate(r)) {
            if (common) expr_free(common);
            return r;
        }
        if (!r) continue;
        if (!common) { common = r; continue; }
        if (!expr_eq(common, r)) {
            expr_free(common); expr_free(r);
            return mk_sym("Indeterminate");
        }
        expr_free(r);
    }
    if (common && !dp_all_locally_constant(f, x, point)) { expr_free(common); common = NULL; }
    return common;
}

/* ---------------------------------------------------------------------- */
/* Complex directions                                                      */
/*                                                                         */
/* Direction -> d (d non-real) is the limit along the ray x = a - d t,      */
/* t -> 0+: dp_ray_limit with -d.  Direction -> Complexes (and the point   */
/* ComplexInfinity, reached as w -> 0 with x = 1/w) asks for the limit over */
/* a whole punctured complex neighbourhood.  Finitely many rays cannot      */
/* prove that: rays that disagree prove Indeterminate, but rays that agree  */
/* prove the common value only when f is uniformly continuous in the angle */
/* near the point, which cx_uniform certifies structurally.                */
/* ---------------------------------------------------------------------- */

/* Two ray limits are the same value: structurally, or by a difference that
 * simplifies to 0.  Returns 1 equal, 0 provably different (a numeric
 * nonzero difference, or one infinite and one finite), -1 undecided. */
static int cx_same_value(Expr* a, Expr* b) {
    if (expr_eq(a, b)) return 1;
    bool ia = is_divergent(a), ib = is_divergent(b);
    if (ia && ib) return 1;                 /* both infinite: |f| -> oo */
    if (ia != ib) return 0;
    Expr* d = simp(mk_fn1("Quiet", mk_fn1("Simplify",
                   mk_fn2("Plus", expr_copy(a), mk_neg(expr_copy(b))))));
    int r = -1;
    if (d && is_lit_zero(d)) r = 1;
    else if (d && expr_is_numeric_quantity(d)) {
        Expr* ad = simp(mk_fn1("Abs", expr_copy(d)));
        int sg = lim_numeric_sign(ad);
        r = sg == 1 ? 0 : sg == 0 ? 1 : -1;
    }
    if (d) expr_free(d);
    return r;
}

/* The limit of a subterm g at the point over the reals (two-sided); for the
 * subterms cx_uniform accepts this equals the complex limit. Owned / NULL. */
static Expr* cx_sub_limit(Expr* g, Expr* x, Expr* point, int method, const AssumeCtx* actx) {
    LimitCtx c = { x, point, LIMIT_DIR_TWOSIDED, 1, method, actx };
    return compute_limit(g, &c);
}

/* A value c that lies on the principal branch cut (-oo, 0) of Log and the
 * non-integer powers, or might (a non-numeric value).  0 is the branch
 * point and is handled by the caller. */
static bool cx_maybe_on_cut(Expr* c) {
    if (!expr_is_numeric_quantity(c)) return true;
    int im = lim_numeric_sign(mk_fn1("Im", expr_copy(c)));
    if (im != 0) return im == 2;
    int re = lim_numeric_sign(mk_fn1("Re", expr_copy(c)));
    return re != 1;
}

/* True when f, near the point, is built only from pieces whose limit over a
 * complex neighbourhood is the limit along any one ray: rational operations,
 * powers with an x-free exponent (off the cut, or a base tending to 0 or oo
 * with Re p != 0), Log (same), and the meromorphic heads below with a finite
 * argument limit.  Any other head -- a non-holomorphic Re/Abs/Conjugate, a
 * transcendental function of a divergent argument (an essential
 * singularity), a cut that the argument tends to -- is not certified. */
static bool cx_uniform(Expr* e, Expr* x, Expr* point, int method, const AssumeCtx* actx, int depth) {
    if (!e || free_of(e, x) || expr_eq(e, x)) return true;
    if (e->type != EXPR_FUNCTION || depth > 12) return false;
    size_t n = e->data.function.arg_count;
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < n; i++)
            if (!cx_uniform(e->data.function.args[i], x, point, method, actx, depth + 1)) return false;
        return true;
    }
    bool is_pow = head_is(e, SYM_Power) && n == 2;
    bool is_log = head_is(e, SYM_Log) && n == 1;
    if (is_pow && free_of(e->data.function.args[1], x)) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (!cx_uniform(b, x, point, method, actx, depth + 1)) return false;
        if (p->type == EXPR_INTEGER || p->type == EXPR_BIGINT) return true;
        if (!expr_is_numeric_quantity(p)) return false;
        Expr* L = cx_sub_limit(b, x, point, method, actx);
        if (!L) return false;
        bool ok;
        if (is_lit_zero(L) || is_divergent(L)) {
            int rp = lim_numeric_sign(mk_fn1("Re", expr_copy(p)));
            ok = (rp == 1 || rp == -1) && !is_indeterminate(L);
        } else {
            ok = !cx_maybe_on_cut(L);
        }
        expr_free(L);
        return ok;
    }
    if (is_log) {
        Expr* g = e->data.function.args[0];
        if (!cx_uniform(g, x, point, method, actx, depth + 1)) return false;
        Expr* L = cx_sub_limit(g, x, point, method, actx);
        if (!L) return false;
        bool ok = !is_indeterminate(L) &&
                  (is_lit_zero(L) || is_divergent(L) || !cx_maybe_on_cut(L));
        expr_free(L);
        return ok;
    }
    /* Meromorphic in their argument: a finite argument limit keeps f
     * meromorphic at the point (a pole is then |f| -> oo uniformly). */
    static const char* const mero[] = { "Exp", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
        "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch", NULL };
    bool m = false;
    for (int k = 0; mero[k]; k++) if (head_name_is(e, mero[k], 1)) { m = true; break; }
    if (is_pow) {                       /* b^g, g depending on x: Exp[g Log[b]] */
        Expr* t = mk_fn1("Exp", mk_times(expr_copy(e->data.function.args[1]),
                                         mk_fn1("Log", expr_copy(e->data.function.args[0]))));
        bool ok = cx_uniform(t, x, point, method, actx, depth + 1);
        expr_free(t);
        return ok;
    }
    if (!m) return false;
    Expr* g = e->data.function.args[0];
    if (!cx_uniform(g, x, point, method, actx, depth + 1)) return false;
    Expr* L = cx_sub_limit(g, x, point, method, actx);
    bool ok = L && !is_divergent(L);
    if (L) expr_free(L);
    return ok;
}

/* Direction -> Complexes at a finite point: eight rays, then the
 * uniformity certificate.  NULL when undecided. */
static Expr* limit_complexes(Expr* f, Expr* x, Expr* point, int method, const AssumeCtx* actx) {
    static const int ray_re[8] = { 1, -1, 0, 0, 1, -1, 1, -1 };
    static const int ray_im[8] = { 0, 0, 1, -1, 1, 1, -1, -1 };
    Expr* common = NULL;
    bool undecided = false;
    for (int i = 0; i < 8; i++) {
        Expr* di = simp(mk_fn2("Complex", mk_int(ray_re[i]), mk_int(ray_im[i])));
        Expr* r = dp_ray_limit(f, x, point, di, method, actx);
        expr_free(di);
        if (!r) { undecided = true; continue; }
        if (is_indeterminate(r)) { if (common) expr_free(common); return r; }
        if (!common) { common = r; continue; }
        int same = cx_same_value(common, r);
        expr_free(r);
        if (same == 0) { expr_free(common); return mk_sym("Indeterminate"); }
        if (same < 0) undecided = true;
    }
    if (!common) return NULL;
    if (undecided || !cx_uniform(f, x, point, method, actx, 0)) { expr_free(common); return NULL; }
    if (is_divergent(common)) { expr_free(common); return mk_sym("ComplexInfinity"); }
    return common;
}

/* The point ComplexInfinity (or any complex-direction limit at an infinite
 * point taken over all directions): x = 1/w, w -> 0 over Complexes. */
static Expr* limit_at_complex_infinity(Expr* f, Expr* x, int method, const AssumeCtx* actx) {
    Expr* w = mk_sym("$LimitW$");
    Expr* g = subst_eval_own(expr_copy(f), x, mk_fn2("Power", expr_copy(w), mk_int(-1)));
    Expr* zero = mk_int(0);
    Expr* r = g ? limit_complexes(g, w, zero, method, actx) : NULL;
    if (r && expr_contains(r, w)) { expr_free(r); r = NULL; }
    if (g) expr_free(g);
    expr_free(zero); expr_free(w);
    return r;
}

/* c + I Infinity is I Infinity: a sum of one infinity and finite numbers,
 * which the evaluator leaves unabsorbed for a non-real direction (Limit[ArcTan[x],
 * x -> I] printed Pi/4 + I Infinity + I Log[2]/2).  Consumes r. */
static Expr* lim_absorb_finite_into_infinity(Expr* r) {
    if (!r || !head_is(r, SYM_Plus)) return r;
    size_t n = r->data.function.arg_count, ninf = 0, k = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* t = r->data.function.args[i];
        if (is_infinity_sym(t) || is_neg_infinity(t) || is_directed_infinity(t)) { ninf++; k = i; }
        else if (!expr_is_numeric_quantity(t) || is_divergent(t)) return r;
    }
    if (ninf != 1) return r;
    Expr* out = expr_copy(r->data.function.args[k]);
    expr_free(r);
    return out;
}

/* ---------------------------------------------------------------------- */
/* Non-existence at +/-Infinity by sampling the phase of one oscillation   */
/*                                                                         */
/* Let f = F(x, Sin[u], Cos[u]) with every trigonometric head of f taken   */
/* at the one phase u (Tan, Cot, Sec, Csc written through Sin and Cos), u  */
/* real and continuous on a tail with u -> +/-Infinity, and F otherwise     */
/* built from x by Plus, Times, Power, Log and Abs.  For every angle t the  */
/* phase takes the values t + 2 k Pi at points x_k -> Infinity (the         */
/* intermediate value theorem), where f(x_k) = F(x_k, Sin[t], Cos[t]).  So  */
/* at the four angles t = 0, Pi/2, Pi, 3 Pi/2:                              */
/*   - when g_t(x) = F(x, Sin[t], Cos[t]) has a limit L_t, f has the limit  */
/*     L_t along x_k;                                                       */
/*   - when g_t is singular (a pole, Log[0]) and F(x, Sin[t + e], Cos[t + e]) */
/*     diverges as e -> 0+ for symbolic x, f is unbounded near every x_k   */
/*     (each x_k has points just past it with the phase t + e).            */
/* Two limits L_t proved different, or unboundedness together with one     */
/* finite L_t, prove the limit does not exist: Indeterminate.  Anything     */
/* else is no verdict.  Run only when the cascade has left the limit held,  */
/* so no value it does find is overruled:                                  */
/*   Exp[-x] Sec[x]          poles at Pi/2 + k Pi, 0 along x = 2 k Pi;      */
/*   Log[Abs[Sin[x]]]/x      -Infinity near k Pi, 0 along Pi/2 + 2 k Pi;    */
/*   1/(x Sin[x] + 1/x)      x along 2 k Pi, 0 along Pi/2 + 2 k Pi.         */
/* ---------------------------------------------------------------------- */
typedef struct { Expr* u; Expr* x; bool ok; } OscSampleCtx;

static bool expr_contains_indeterminate(Expr* e) {
    if (!e) return false;
    if (is_indeterminate(e)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_contains_indeterminate(e->data.function.args[i])) return true;
    return false;
}

/* e with Sin/Cos/Tan/Cot/Sec/Csc of an x-dependent argument written over the
 * symbols S = Sin[u], C = Cos[u] (unevaluated, so Sin/Cos never refolds to
 * Tan); all arguments must be the one u, else c->ok is cleared. */
static Expr* osc_sample_abstract(Expr* e, OscSampleCtx* c, Expr* S, Expr* C) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, c->x)) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    const char* h = e->data.function.head->type == EXPR_SYMBOL
                  ? e->data.function.head->data.symbol.name : NULL;
    if (n == 1 && h && (h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot ||
                        h == SYM_Sec || h == SYM_Csc)) {
        Expr* u = e->data.function.args[0];
        if (!c->u) c->u = u;
        else if (!expr_eq(c->u, u)) { c->ok = false; return expr_copy(e); }
        if (h == SYM_Sin) return expr_copy(S);
        if (h == SYM_Cos) return expr_copy(C);
        if (h == SYM_Tan) return mk_times(expr_copy(S), mk_fn2("Power", expr_copy(C), mk_int(-1)));
        if (h == SYM_Cot) return mk_times(expr_copy(C), mk_fn2("Power", expr_copy(S), mk_int(-1)));
        if (h == SYM_Sec) return mk_fn2("Power", expr_copy(C), mk_int(-1));
        return mk_fn2("Power", expr_copy(S), mk_int(-1));
    }
    if (!(h == SYM_Plus || h == SYM_Times || h == SYM_Power || h == SYM_Log || h == SYM_Abs)) {
        c->ok = false;
        return expr_copy(e);
    }
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = osc_sample_abstract(e->data.function.args[i], c, S, C);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

/* u is built from x and numeric constants by Plus, Times, Power, Log only:
 * real and continuous on a tail once its limit is a real infinity. */
static bool osc_phase_is_tame(const Expr* u, const Expr* x) {
    if (!u) return false;
    if (u->type == EXPR_SYMBOL)
        return u->data.symbol.name == x->data.symbol.name ||
               (expr_is_numeric_quantity(u) && !is_sym((Expr*)u, "I"));
    if (u->type != EXPR_FUNCTION)
        return u->type == EXPR_INTEGER || u->type == EXPR_REAL || u->type == EXPR_BIGINT;
    if (head_is(u, SYM_Rational)) return true;
    if (!(head_is(u, SYM_Plus) || head_is(u, SYM_Times) || head_is(u, SYM_Power) ||
          head_is(u, SYM_Log))) return false;
    for (size_t i = 0; i < u->data.function.arg_count; i++)
        if (!osc_phase_is_tame(u->data.function.args[i], x)) return false;
    return true;
}

/* Two limits proved different (one finite and one infinite, two distinct
 * signed infinities, or a numeric difference proved nonzero). */
static bool osc_limits_differ(Expr* a, Expr* b) {
    if (expr_eq(a, b)) return false;
    bool da = is_divergent(a), db = is_divergent(b);
    if (da != db) return true;
    if (da) return (is_infinity_sym(a) || is_neg_infinity(a)) &&
                   (is_infinity_sym(b) || is_neg_infinity(b));
    Expr* d = simp(mk_fn2("Plus", expr_copy(a), mk_neg(expr_copy(b))));
    bool r = d && expr_is_numeric_quantity(d) && zero_test_decide(d) == ZERO_TEST_FALSE;
    if (d) expr_free(d);
    return r;
}

static Expr* lim_osc_sample_verdict(Expr* f, Expr* x, Expr* point, int dir, int method,
                                    const AssumeCtx* actx) {
    if (!is_infinity_sym(point) && !is_neg_infinity(point)) return NULL;
    if (method != LIMIT_M_AUTOMATIC && method != LIMIT_M_OSCILLATORY) return NULL;
    if (x->type != EXPR_SYMBOL) return NULL;
    Expr* S = mk_sym("$LimitOscS$");
    Expr* C = mk_sym("$LimitOscC$");
    OscSampleCtx oc = { NULL, x, true };
    Expr* F0 = osc_sample_abstract(f, &oc, S, C);
    Expr* out = NULL;
    Expr* lims[4] = { NULL, NULL, NULL, NULL };
    bool unbounded = false;
    if (!oc.ok || !oc.u || !osc_phase_is_tame(oc.u, x) ||
        contains_imaginary_unit(oc.u) || contains_complex_atom(oc.u)) goto done;
    {
        LimitCtx uc = { x, point, dir, 1, LIMIT_M_AUTOMATIC, actx };
        Expr* ul = compute_limit(oc.u, &uc);
        bool inf = ul && (is_infinity_sym(ul) || is_neg_infinity(ul));
        if (ul) expr_free(ul);
        if (!inf) goto done;
    }
    {
        Expr* F = simp(F0);
        F0 = NULL;
        static const int sv[4] = { 0, 1, 0, -1 };
        static const int cv[4] = { 1, 0, -1, 0 };
        Expr* eps = mk_sym("$LimitOscEps$");
        for (int t = 0; t < 4; t++) {
            Expr* si = mk_int(sv[t]); Expr* ci = mk_int(cv[t]);
            Expr* ga = subst_eval(F, S, si);
            Expr* g = subst_eval(ga, C, ci);
            expr_free(ga); expr_free(si); expr_free(ci);
            if (is_divergent(g)) {
                /* singular sample: unbounded near each x_k? */
                Expr* th = mk_times(make_rational(t, 2), mk_sym("Pi"));
                Expr* arg = simp(mk_fn2("Plus", th, expr_copy(eps)));
                Expr* sn = simp(mk_fn1("Sin", expr_copy(arg)));
                Expr* cs = simp(mk_fn1("Cos", arg));
                Expr* Ga = subst_eval(F, S, sn);
                Expr* G = subst_eval(Ga, C, cs);
                expr_free(Ga); expr_free(sn); expr_free(cs);
                Expr* zero = mk_int(0);
                LimitCtx ec = { eps, zero, LIMIT_DIR_FROMABOVE, 1, LIMIT_M_AUTOMATIC, actx };
                Expr* el = compute_limit(G, &ec);
                expr_free(G); expr_free(zero);
                /* Any infinity, possibly times a factor in x (-Infinity/x
                 * for Log[Abs[Sin[e]]]/x): infinite magnitude for all but
                 * the isolated x where that factor vanishes. */
                if (el && is_divergent(el) && !contains_head_symbol(el, SYM_Interval) &&
                    !expr_contains_indeterminate(el))
                    unbounded = true;
                if (el) expr_free(el);
            } else {
                LimitCtx sc = { x, point, dir, 1, LIMIT_M_AUTOMATIC, actx };
                Expr* L = compute_limit(g, &sc);
                if (L && (expr_contains(L, x) || is_indeterminate(L) ||
                          contains_head_symbol(L, SYM_Interval) ||
                          (is_divergent(L) && !is_infinity_sym(L) && !is_neg_infinity(L)))) {
                    expr_free(L); L = NULL;
                }
                lims[t] = L;
            }
            expr_free(g);
        }
        expr_free(eps);
        expr_free(F);
        bool verdict = false;
        for (int i = 0; i < 4 && !verdict; i++) {
            if (!lims[i]) continue;
            if (unbounded && !is_divergent(lims[i])) verdict = true;
            for (int j = i + 1; j < 4 && !verdict; j++)
                if (lims[j] && osc_limits_differ(lims[i], lims[j])) verdict = true;
        }
        if (verdict) out = mk_sym("Indeterminate");
    }
done:
    if (F0) expr_free(F0);
    for (int i = 0; i < 4; i++) if (lims[i]) expr_free(lims[i]);
    expr_free(S); expr_free(C);
    return out;
}

static Expr* builtin_limit_impl(Expr* res) {
    /* Contract: the evaluator frees `res` on a non-NULL return (see
     * src/eval.c); we must not free it ourselves. Return NULL to leave
     * the expression unevaluated. */
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;

    Expr* f   = res->data.function.args[0];
    Expr* spec= res->data.function.args[1];

    /* Thread over a top-level List in the first argument. Mathematica's
     * Limit is effectively listable on its first argument (with
     * HoldAll), so Limit[{a, b}, x -> c] maps to {Limit[a, x -> c],
     * Limit[b, x -> c]} with the options forwarded unchanged. */
    if (head_is(f, SYM_List)) {
        size_t k = f->data.function.arg_count;
        Expr** results = calloc(k, sizeof(Expr*));
        for (size_t i = 0; i < k; i++) {
            size_t nargs = res->data.function.arg_count;
            Expr** new_args = calloc(nargs, sizeof(Expr*));
            new_args[0] = expr_copy(f->data.function.args[i]);
            for (size_t j = 1; j < nargs; j++) {
                new_args[j] = expr_copy(res->data.function.args[j]);
            }
            Expr* call = expr_new_function(mk_sym("Limit"), new_args, nargs);
            free(new_args);
            results[i] = eval_and_free(call);
        }
        Expr* out = expr_new_function(mk_sym("List"), results, k);
        free(results);
        return out;
    }

    /* Collect option args (positions 2..argc-1). */
    Expr** opts = (argc > 2) ? &res->data.function.args[2] : NULL;
    size_t nopts = (argc > 2) ? argc - 2 : 0;

    Expr* dir_opt = find_direction_opt(opts, nopts);
    int dir = LIMIT_DIR_TWOSIDED;
    if (dir_opt && !parse_direction(dir_opt, &dir)) {
        /* Unknown direction -- keep unevaluated. */
        return NULL;
    }

    /* Method -> m selects the internal strategy. Automatic (the default)
     * runs the full cascade; a named method restricts the top-level call
     * to one strategy group and leaves Limit unevaluated if it fails. An
     * unrecognised value is reported and left unevaluated. */
    Expr* method_opt = find_method_opt(opts, nopts);
    int method = LIMIT_M_AUTOMATIC;
    if (method_opt && !parse_method(method_opt, &method)) {
        char* s = expr_to_string(method_opt);
        mth_message("Limit", "method", "%s is not a recognised setting for Method.", s ? s : "?");
        free(s);
        return NULL;
    }

    /* Effective assumptions: the Assumptions option overrides an ambient
     * Assuming[]/$Assumptions; NULL means "no informative assumption" and
     * reproduces the legacy path. Built once and threaded through the whole
     * cascade via LimitCtx.assume; freed at the single cleanup exit below. */
    AssumeCtx* actx = limit_effective_assumptions(opts, nopts);
    Expr* out = NULL;

    /* Preprocess the integrand once (Abs-of-complex fold + assumption Refine).
     * `f` henceforth points at the owned preprocessed form; the original
     * args[0] is untouched (the evaluator frees res). f_pre is freed at cleanup. */
    Expr* f_pre = limit_preprocess(f, opts, nopts);
    f = f_pre;

    /* Abs[B] R c option form -> 0 / ComplexInfinity / Indeterminate. This one
     * reads the raw option (not the AssumeCtx) and stays a pre-pass; the ctx-
     * based power dispatches (x^n, a^x) run inside compute_limit as
     * layer_param_power so recursive sub-limits reach them too. */
    if (head_is(spec, SYM_Rule) && spec->data.function.arg_count == 2) {
        Expr* assumptions_opt = find_assumptions_opt(opts, nopts);
        if (assumptions_opt) {
            out = limit_power_under_abs_assumption(f, spec->data.function.args[0],
                                                   spec->data.function.args[1],
                                                   assumptions_opt);
            if (out) goto cleanup;
        }
    }

    /* --- Form A: Limit[f, x -> a]
     * --- Form C: Limit[f, {x1,...,xn} -> {a1,...,an}]   (multivariate) */
    if (head_is(spec, SYM_Rule) && spec->data.function.arg_count == 2) {
        if (head_is(spec->data.function.args[0], SYM_List) &&
            head_is(spec->data.function.args[1], SYM_List)) {
            out = run_multivariate(f, spec->data.function.args[0],
                                      spec->data.function.args[1]);
            goto cleanup;
        }
        Expr *var = NULL, *point = NULL;
        if (!split_rule(spec, &var, &point)) goto cleanup;
        /* A degenerate constant power under Complexes: its own ray test with
         * a local-constancy certificate (see dp_complex_direction_limit). */
        if (dir == LIMIT_DIR_COMPLEX && var->type == EXPR_SYMBOL && !is_divergent(point) &&
            free_of(point, var) && dp_find(f, var)) {
            out = dp_complex_direction_limit(f, var, point, NULL, method, actx);
            goto cleanup;
        }
        /* Direction -> d, d non-real: the ray x = a - d t, t -> 0+. */
        if (dir == LIMIT_DIR_IMAGINARY) {
            if (var->type != EXPR_SYMBOL || is_divergent(point) || !free_of(point, var))
                goto cleanup;
            Expr* md = simp(mk_neg(expr_copy(dir_opt)));
            out = dp_ray_limit(f, var, point, md, method, actx);
            expr_free(md);
            goto cleanup;
        }
        /* The point ComplexInfinity is approached from every direction. */
        if (is_complex_infinity(point) && var->type == EXPR_SYMBOL) {
            out = limit_at_complex_infinity(f, var, method, actx);
            goto cleanup;
        }
        if (dir == LIMIT_DIR_COMPLEX) {
            if (var->type != EXPR_SYMBOL || !free_of(point, var)) goto cleanup;
            if (is_divergent(point)) {
                out = limit_at_complex_infinity(f, var, method, actx);
                goto cleanup;
            }
            out = limit_complexes(f, var, point, method, actx);
            goto cleanup;
        }
        /* A real approach makes the variable real (see lim_realify). */
        if (var->type == EXPR_SYMBOL &&
            (is_infinity_sym(point) || is_neg_infinity(point) ||
             (expr_is_numeric_quantity(point) &&
              lim_numeric_sign(mk_fn1("Im", expr_copy(point))) == 0))) {
            bool ch = false;
            Expr* fr = lim_realify(f, var, &ch);
            if (ch) {
                Expr* fe = simp(fr);
                expr_free(f_pre);
                f_pre = fe;
                f = f_pre;
            } else {
                expr_free(fr);
            }
        }
        LimitCtx ctx = { var, point, dir, 0, method, actx };
        out = lim_absorb_finite_into_infinity(compute_limit(f, &ctx));
        if (!out && dir != LIMIT_DIR_COMPLEX && dir != LIMIT_DIR_IMAGINARY)
            out = lim_osc_sample_verdict(f, var, point, dir, method, actx);
        goto cleanup;
    }

    /* --- Form B: Limit[f, {x1 -> a1, ..., xn -> an}] iterated --- */
    if (head_is(spec, SYM_List)) {
        size_t n = spec->data.function.arg_count;
        if (n == 0) goto cleanup;
        for (size_t i = 0; i < n; i++) {
            if (!head_is(spec->data.function.args[i], SYM_Rule)) goto cleanup;
        }
        out = run_iterated(f, spec, dir, method, 0, actx);
        goto cleanup;
    }

cleanup:
    assume_ctx_free(actx);
    expr_free(f_pre);
    return out;
}

/* Public entry point. Wraps the implementation with the arithmetic-warning
 * mute: Limit's internal probes (Together, Series, L'Hospital, polar
 * substitutions, direct sub-at-point attempts) routinely generate transient
 * Power::infy / Infinity::indet messages. Those are noise to the user --
 * the divergent sub-expression is expected and handled. Muting applies only
 * while Limit is running; nested Limit calls nest cleanly via the counter. */
/* A copy of e with every Factorial / Pochhammer / Binomial whose arguments
 * involve v replaced by its Gamma ratio (bottom-up, unevaluated):
 *   Factorial[u]      -> Gamma[1 + u]
 *   Pochhammer[a, b]  -> Gamma[a + b] / Gamma[a]
 *   Binomial[a, b]    -> Gamma[1 + a] / (Gamma[1 + b] Gamma[1 + a - b]). */
static Expr* lg_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
static Expr* lg_gamma(Expr* a) { return expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){ a }, 1); }
static Expr* lg_inv(Expr* a) { return lg_fn2(SYM_Power, a, expr_new_integer(-1)); }
static Expr* lg_neg(Expr* a) { return lg_fn2(SYM_Times, expr_new_integer(-1), a); }

static Expr* limit_gamma_rewrite(Expr* e, Expr* v) {
    if (!e || e->type != EXPR_FUNCTION || free_of(e, v)) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = limit_gamma_rewrite(e->data.function.args[i], v);
    Expr* out = NULL;
    if (head_is(e, SYM_Factorial) && n == 1) {
        out = lg_gamma(lg_fn2(SYM_Plus, expr_new_integer(1), a[0]));
    } else if (head_is(e, SYM_Pochhammer) && n == 2) {
        out = lg_fn2(SYM_Times, lg_gamma(lg_fn2(SYM_Plus, expr_copy(a[0]), a[1])),
                     lg_inv(lg_gamma(a[0])));
    } else if (head_is(e, SYM_Binomial) && n == 2) {
        Expr* amb = expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_new_integer(1), expr_copy(a[0]), lg_neg(expr_copy(a[1])) }, 3);
        out = lg_fn2(SYM_Times, lg_gamma(lg_fn2(SYM_Plus, expr_new_integer(1), a[0])),
                     lg_inv(lg_fn2(SYM_Times, lg_gamma(lg_fn2(SYM_Plus, expr_new_integer(1), a[1])),
                                   lg_gamma(amb))));
    } else {
        out = expr_new_function(expr_copy(e->data.function.head), a, n);
    }
    free(a);
    return out;
}

Expr* builtin_limit(Expr* res) {
    /* An Assumptions -> lo < x < hi option is read as the Inequality it
     * abbreviates (the assumption readers are written against Inequality). */
    { Expr* cc = comparison_chains_assumptions_call(res); if (cc) return cc; }
    /* A number is not a limit variable: Block[{x}, x = 5; Limit[f, x -> 0]]
     * asks for Limit[f, 5 -> 0], which the reference rejects with Limit::ivar
     * and leaves unevaluated (so Check[...] takes its failure branch). */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 2) {
        Expr* spec = res->data.function.args[1];
        if (head_is(spec, SYM_Rule) && spec->data.function.arg_count == 2 &&
            expr_is_numeric_quantity(spec->data.function.args[0])) {
            char* v = expr_to_string_outputform(spec->data.function.args[0]);
            mth_message("Limit", "ivar", "%s is not a valid variable.", v ? v : "");
            free(v);
            return NULL;
        }
    }
    /* Inexact coefficients break the symbolic limit machinery (which
     * leans on Together / Cancel / Series, all rational-coefficient
     * algorithms). Rationalise inputs, run, and numericalise the limit
     * value — done outside the mute_push so warnings still nest cleanly. */
    if (internal_args_contain_inexact(res)) {
        return internal_rationalize_then_numericalize(res, builtin_limit);
    }
    /* A LinkedList maps as a List does: one Limit per element, the answers in
     * a new LinkedList (linkedlist.h, ll_map_arg). */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 2 &&
        res->data.function.args[0]->type == EXPR_LINKEDLIST)
        return ll_map_arg(res, 0);
    /* Factorial, Pochhammer and Binomial of the limit variable are Gamma
     * ratios everywhere (Factorial[u] = Gamma[1+u], Pochhammer[a, b] =
     * Gamma[a+b]/Gamma[a], Binomial[a, b] = Gamma[1+a]/(Gamma[1+b] Gamma[1+a-b])),
     * and the asymptotic machinery (LogGamma's Stirling series in the MRV
     * rewrite) knows Gamma: Stirling's n!/(Sqrt[2 Pi n] (n/E)^n) -> 1, Lalescu's
     * (n+1)!^(1/(n+1)) - n!^(1/n) -> 1/E, Gauss's n! n^z/Pochhammer[z, n+1]
     * -> Gamma[z] were all left unevaluated.  Rewrite once and re-run; an
     * unevaluated rewritten limit is not returned (the user keeps the original). */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 2
        && head_is(res->data.function.args[1], SYM_Rule)
        && res->data.function.args[1]->data.function.arg_count == 2) {
        Expr* f0 = res->data.function.args[0];
        Expr* v0 = res->data.function.args[1]->data.function.args[0];
        if ((contains_head_symbol(f0, SYM_Factorial) || contains_head_symbol(f0, SYM_Pochhammer)
                     || contains_head_symbol(f0, SYM_Binomial))) {
            Expr* f1 = eval_and_free(limit_gamma_rewrite(f0, v0));
            if (f1 && !expr_eq(f1, f0)) {
                size_t n = res->data.function.arg_count;
                Expr** a = malloc(n * sizeof(Expr*));
                a[0] = f1; f1 = NULL;
                for (size_t i = 1; i < n; i++) a[i] = expr_copy(res->data.function.args[i]);
                Expr* call = expr_new_function(expr_copy(res->data.function.head), a, n);
                free(a);
                Expr* r = eval_and_free(call);
                if (r && !contains_head_symbol(r, SYM_Limit)) return r;
                if (r) expr_free(r);
            }
            if (f1) expr_free(f1);
        }
    }
    /* An Assumptions option is threaded through Limit's own layers as an
     * AssumeCtx, but the Series, Simplify and zero tests those layers call read
     * the AMBIENT $Assumptions -- so Limit[x (ArcTan[a x] - Pi/2), x ->
     * Infinity, Assumptions -> a > 0] expanded ArcTan without a > 0, kept a
     * (-1 + Sqrt[a^2]/a) Pi/2 term and answered DirectedInfinity[...].
     * Evaluate the call inside Block[{$Assumptions = assum}, ...], as Assuming
     * does (the option overrides the ambient value, so it is not and-ed in).
     * The inner call sees $Assumptions === assum and proceeds. */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count > 2) {
        Expr* opt = find_assumptions_opt(res->data.function.args + 2,
                                         res->data.function.arg_count - 2);
        if (opt && !is_sym(opt, "Automatic")) {
            Expr* cur = read_dollar_assumptions();
            bool scoped = cur && expr_eq(cur, opt);
            if (cur) expr_free(cur);
            if (!scoped) {
                Expr* set = expr_new_function(expr_new_symbol(SYM_Set),
                    (Expr*[]){ expr_new_symbol(SYM_DollarAssumptions), expr_copy(opt) }, 2);
                /* The body is Limit`Scoped[call]: HoldAllComplete, so the
                 * already-evaluated arguments are not evaluated again under
                 * the new $Assumptions (Element[n, Integers] would become
                 * True and the option would be lost). */
                Expr* blk = expr_new_function(expr_new_symbol(SYM_Block),
                    (Expr*[]){ expr_new_function(expr_new_symbol(SYM_List),
                                   (Expr*[]){ set }, 1),
                               expr_new_function(expr_new_symbol("Limit`Scoped"),
                                   (Expr*[]){ expr_copy(res) }, 1) }, 2);
                Expr* r = evaluate(blk);
                expr_free(blk);
                if (r && r->type == EXPR_FUNCTION
                    && r->data.function.head->type == EXPR_SYMBOL
                    && strcmp(r->data.function.head->data.symbol.name, "Limit`Scoped") == 0) {
                    expr_free(r);            /* the scoped call declined */
                    return NULL;
                }
                return r;
            }
        }
    }
    arith_warnings_mute_push();
    Expr* out = builtin_limit_impl(res);
    arith_warnings_mute_pop();
    return out;
}

/* Limit`Scoped[Limit[...]]: run a Limit call whose arguments are ALREADY
 * evaluated, without evaluating them again (HoldAllComplete).  Only built by
 * builtin_limit, inside the Block that scopes $Assumptions to an Assumptions
 * option.  NULL (the call declined) leaves Limit`Scoped[...] for the caller to
 * recognise. */
static Expr* builtin_limit_scoped(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* call = res->data.function.args[0];
    if (!head_is(call, SYM_Limit)) return NULL;
    /* The enclosing Block has already scoped $Assumptions, so go straight to
     * the implementation. Re-entering builtin_limit re-ran the "already
     * scoped?" test, cur === opt. Set[$Assumptions, opt] evaluates opt, and
     * whenever that changed its form the test failed. The call then
     * re-scoped itself without bound: unbounded Limit recursion under
     * DiffUnderInt -> Simplify -> NewtonLeibniz PV, on
     * Integrate[(a^2-x^2)^(n-1/2), {x,0,a}, Assumptions -> a>0 && n>0]. */
    Expr* c = expr_copy(call);
    arith_warnings_mute_push();
    Expr* r = builtin_limit_impl(c);
    arith_warnings_mute_pop();
    expr_free(c);
    return r;
}

/* ---------------------------------------------------------------------- */
/* Per-method entry points                                                 */
/*                                                                         */
/* Every Method setting is also callable as a head of its own --           */
/* Limit`Series[f, x -> a] is exactly Limit[f, x -> a, Method -> "Series"] */
/* -- mirroring how the Integrate and Sum cascades expose their            */
/* sub-algorithms (Integrate`DerivativeDivides, Sum`Gosper, ...). The      */
/* argument forms, the Direction / Assumptions options and the contract    */
/* are all inherited unchanged, including the important one: a named       */
/* method leaves the call unevaluated when it does not apply, rather than  */
/* silently falling back to the full cascade. That makes these heads the   */
/* natural way to ask "does *this* strategy decide the limit?" when        */
/* testing or debugging a layer.                                           */
/* ---------------------------------------------------------------------- */

/* Limit takes two positional arguments (f and the x -> a spec); everything
 * after them is an option. See common_method_alias for the rewrite. */
#define LIMIT_METHOD_ENTRY(fn, name)                                   \
    static Expr* fn(Expr* res) {                                       \
        return common_method_alias(res, "Limit", 2, name, builtin_limit); \
    }

LIMIT_METHOD_ENTRY(builtin_limit_automatic,   "Automatic")
LIMIT_METHOD_ENTRY(builtin_limit_substitution,"Substitution")
LIMIT_METHOD_ENTRY(builtin_limit_rational,    "RationalFunction")
LIMIT_METHOD_ENTRY(builtin_limit_asymptotic,  "Asymptotic")
LIMIT_METHOD_ENTRY(builtin_limit_bounded,     "Bounded")
LIMIT_METHOD_ENTRY(builtin_limit_series,      "Series")
LIMIT_METHOD_ENTRY(builtin_limit_lhospital,   "LHospital")
LIMIT_METHOD_ENTRY(builtin_limit_gruntz,      "Gruntz")
LIMIT_METHOD_ENTRY(builtin_limit_oscillatory, "Oscillatory")

#undef LIMIT_METHOD_ENTRY

static void register_limit_method(const char* sym, Expr* (*fn)(Expr*),
                                  const char* doc) {
    symtab_add_builtin(sym, fn);
    /* Same attributes as Limit itself: arguments are evaluated (the spec
     * rule x -> a must fold to Rule[x, a]), and the definition is not
     * user-redefinable. */
    symtab_get_def(sym)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(sym, doc);
}

/* ---------------------------------------------------------------------- */
/* Registration                                                            */
/* ---------------------------------------------------------------------- */
void limit_init(void) {
    gruntz_init();
    symtab_add_builtin("Limit", builtin_limit);
    symtab_add_builtin("Limit`Scoped", builtin_limit_scoped);
    symtab_get_def("Limit`Scoped")->attributes |= ATTR_HOLDALLCOMPLETE | ATTR_PROTECTED;
    symtab_set_docstring("Limit`Scoped",
        "Limit`Scoped[Limit[...]] evaluates an already-evaluated Limit call without "
        "re-evaluating its arguments; internal, used to scope $Assumptions to an "
        "Assumptions option.");

    /* Limit does not hold its arguments in Mathematica -- Attributes[Limit]
     * is {Protected}. The first argument f must be evaluated
     * so forms like Limit[%, x -> Infinity] (where % is Out[-1]) see the
     * actual expression, and the spec rule x -> a evaluates to Rule[x, a]
     * for a free symbol x. The internal layers evaluate/substitute as
     * needed, so they remain correct with pre-evaluated arguments. */
    symtab_get_def("Limit")->attributes |=
        ATTR_PROTECTED;

    symtab_set_docstring("Limit",
        "Limit[f, x -> a]\n"
        "\tfinds the limit of f as x approaches a.\n"
        "Limit[f, {x1 -> a1, ..., xn -> an}]\n"
        "\titerated limit, applied rightmost-first.\n"
        "Limit[f, {x1, ..., xn} -> {a1, ..., an}]\n"
        "\tmultivariate (joint) limit.\n"
        "Limit[f, x -> a, Direction -> d]\n"
        "\tspecifies the direction of approach:\n"
        "\t  Reals or \"TwoSided\" -- default two-sided limit\n"
        "\t  \"FromAbove\" or -1   -- approach from above (x -> a^+)\n"
        "\t  \"FromBelow\" or +1   -- approach from below (x -> a^-)\n"
        "\t  Complexes           -- limit over all complex directions\n"
        "Limit[f, x -> a, Method -> m]\n"
        "\tselects the internal strategy:\n"
        "\t  Automatic          -- (default) try all strategies in order\n"
        "\t  \"Substitution\"     -- continuity, Abs kink, atom/one-sided probes\n"
        "\t  \"RationalFunction\" -- degree comparison for P(x)/Q(x)\n"
        "\t  \"Series\"           -- Taylor/Laurent/Puiseux leading term\n"
        "\t  \"LHospital\"        -- L'Hospital's rule for 0/0 and Inf/Inf\n"
        "\t  \"Asymptotic\"       -- dominant-term / log / exp reductions\n"
        "\t  \"Bounded\"          -- squeeze and bounded-oscillation Interval\n"
        "\t  \"Oscillatory\"      -- normal form c0 + Sum cj E^(I thetaj) at +-Inf\n"
        "\t  \"Gruntz\"           -- Gruntz mrv algorithm for exp-log towers\n"
        "\tA named method leaves Limit unevaluated when it does not apply.\n"
        "\tEach method is also callable directly as Limit`m[f, x -> a].\n"
        "Limit[f, x -> a, Assumptions -> assum]\n"
        "\tuses the sign, magnitude, or domain of a symbolic parameter (also\n"
        "\tread from an ambient Assuming[...] / $Assumptions; the option wins)\n"
        "\tto decide otherwise-indeterminate parametric limits, e.g.\n"
        "\tLimit[x^n, x -> Infinity, Assumptions -> n > 0] = Infinity and\n"
        "\tLimit[a^x, x -> Infinity, Assumptions -> a > 1] = Infinity. With no\n"
        "\tinformative assumption the result is the ordinary one.\n"
        "\n"
        "May return a finite value, Infinity, -Infinity, ComplexInfinity,\n"
        "Indeterminate, Interval[{lo, hi}], or the original unevaluated\n"
        "expression when the limit cannot be determined.");

    /* --- The Method settings, exposed as heads --------------------------- */

    register_limit_method("Limit`Automatic", builtin_limit_automatic,
        "Limit`Automatic[f, x -> a] is Limit[f, x -> a, Method -> Automatic]: "
        "the full cascade, trying every strategy in the order substitution, "
        "asymptotic reductions, rational-degree comparison, bounded/squeeze, "
        "oscillatory normal form, Series, Gruntz, L'Hospital.  This is what "
        "plain Limit does; the head exists so that every Method setting has a "
        "callable form.  Accepts the same argument forms and the same "
        "Direction and Assumptions options as Limit.");

    register_limit_method("Limit`Substitution", builtin_limit_substitution,
        "Limit`Substitution[f, x -> a] is Limit[f, x -> a, Method -> "
        "\"Substitution\"]: the structural fast paths.  Substitutes the point "
        "into the Together-normalised form when f is continuous there (a "
        "non-vanishing denominator and no inner argument that blows up), "
        "rewrites Abs[g] by the sign of g on the approached side, replaces a "
        "Power[b, e(x)] subterm by a fresh symbol and recurses, pulls out a "
        "constant factor, and probes the two one-sided limits for "
        "disagreement.  Returns unevaluated when none of these apply.");

    register_limit_method("Limit`RationalFunction", builtin_limit_rational,
        "Limit`RationalFunction[f, x -> a] is Limit[f, x -> a, Method -> "
        "\"RationalFunction\"]: the classical degree comparison for a rational "
        "function P(x)/Q(x).  At +-Infinity the limit is 0, the ratio of "
        "leading coefficients, or a signed infinity according to "
        "deg P vs deg Q; at a finite point it reads off the pole order and "
        "the sign of the approach.  Returns unevaluated when f is not "
        "rational in x.");

    register_limit_method("Limit`Asymptotic", builtin_limit_asymptotic,
        "Limit`Asymptotic[f, x -> a] is Limit[f, x -> a, Method -> "
        "\"Asymptotic\"]: the dominant-term, log and exp reductions.  Folds "
        "h[g(x)] at +-Infinity through the head's own value there (ArcTan, "
        "Erf, Tanh, Exp, Gamma, ...), evaluates Log[g] with a finite inner "
        "limit, reduces Log of a sum with a unique dominant summand, merges a "
        "diverging Log against a diverging linear term, sums a Plus whose "
        "summands each converge, splits off the convergent part of a Plus so "
        "the divergences left behind can cancel, and reduces f^g to "
        "Exp[Limit[g Log f]].  Returns unevaluated when none apply.");

    register_limit_method("Limit`Bounded", builtin_limit_bounded,
        "Limit`Bounded[f, x -> a] is Limit[f, x -> a, Method -> \"Bounded\"]: "
        "the squeeze theorem and the bounded-oscillation Interval.  Bounds a "
        "bounded head (Sin, Cos, and the other oscillators) by its envelope "
        "and returns the common limit when the envelope collapses, orders a "
        "bounded oscillation against a dominating Max/Min argument, and "
        "returns Interval[{lo, hi}] for an oscillation that neither decays "
        "nor is dominated.  Returns unevaluated when f carries no bounded "
        "factor to squeeze.");

    register_limit_method("Limit`Series", builtin_limit_series,
        "Limit`Series[f, x -> a] is Limit[f, x -> a, Method -> \"Series\"]: "
        "the series workhorse.  Expands f about the point as a Taylor, "
        "Laurent or Puiseux series and reads the limit off the leading term "
        "-- the value of the constant term, 0 for a positive leading "
        "exponent, and a signed or complex infinity for a negative one, with "
        "the sign taken from the approach direction and the parity of the "
        "pole.  Returns unevaluated when no series expansion exists at the "
        "point (an essential singularity, or an oscillation at infinity).");

    register_limit_method("Limit`LHospital", builtin_limit_lhospital,
        "Limit`LHospital[f, x -> a] is Limit[f, x -> a, Method -> "
        "\"LHospital\"]: L'Hospital's rule.  Requires f to present as a "
        "quotient in a genuine 0/0 or Infinity/Infinity indeterminate form, "
        "then differentiates numerator and denominator and recurses, with a "
        "bounded number of rounds and a growth guard so a differentiation "
        "that makes the quotient worse is abandoned rather than iterated.  "
        "Returns unevaluated otherwise.");

    register_limit_method("Limit`Gruntz", builtin_limit_gruntz,
        "Limit`Gruntz[f, x -> a] is Limit[f, x -> a, Method -> \"Gruntz\"]: "
        "Gruntz's most-rapidly-varying (mrv) algorithm for exp-log functions "
        "(his 1996 ETH thesis).  Determines the mrv subexpression set, "
        "rewrites f as a series in w -> 0+ where w is built from it, and "
        "recurses on the leading coefficient.  This is the method for the "
        "cancellation-heavy nested-exponential limits that defeat Series and "
        "L'Hospital.  Returns unevaluated outside the exp-log class.");

    register_limit_method("Limit`Oscillatory", builtin_limit_oscillatory,
        "Limit`Oscillatory[f, x -> a] is Limit[f, x -> a, Method -> "
        "\"Oscillatory\"]: the oscillatory normal form.  Rewrites f as "
        "c0(x) + Sum cj(x) E^(I thetaj(x)) with distinct real phases and "
        "oscillation-free amplitudes, then decides the limit -- the value of "
        "Limit[c0] when the oscillations are squeezed away or dominated by "
        "c0, and Indeterminate (a proof that no limit exists) when one "
        "oscillation provably survives, either by the intermediate value "
        "theorem for a dominant group or by the Cesaro mean of |f|^2 for "
        "polynomial phases.  A finite point a is reduced to +Infinity via "
        "x = a +- 1/t.  Returns unevaluated when a hypothesis cannot be "
        "verified, notably for a symbolic amplitude.");
}
