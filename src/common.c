/* Mathilda — common preprocessing helpers.  See common.h. */

#include "common.h"

#include "numeric.h"
#include "rationalize.h"
#include "sym_names.h"   /* SYM_Rule / SYM_RuleDelayed / SYM_Method */
#include "sym_intern.h"  /* intern_symbol: the exponential hold */
#include "message.h"
#include "eval.h"      /* eval_and_free: alg_thread_call */
#include "print.h"     /* expr_to_string for the ::normal message */     /* mth_message: route arg-count errors through Quiet/Check */

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>

#ifdef USE_MPFR
#include <mpfr.h>
#endif

bool head_is(const Expr* e, const char* sym) {
    return e && sym &&
           e->type == EXPR_FUNCTION &&
           e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == sym;
}

Expr* builtin_arg_error(const char* head, size_t got, size_t min, size_t max) {
    const char* got_s = (got == 1) ? "" : "s"; /* "argument" vs "arguments" */

    if (min == max) {
        /* Fixed arity. The reference tags an expected count of one `argx`, and
         * a call with ONE argument against a larger fixed count `argr`. */
        const char* tag = (min == 1) ? "argx" : (got == 1) ? "argr" : "argrx";
        mth_message(head, tag,
                "%s called with %zu argument%s; %zu argument%s %s expected.",
                head, got, got_s,
                min, (min == 1) ? "" : "s", (min == 1) ? "is" : "are");
    } else if (max == SIZE_MAX) {
        mth_message(head, (got == 1) ? "argmu" : "argm",
                "%s called with %zu argument%s; %zu or more arguments are expected.",
                head, got, got_s, min);
    } else if (max == min + 1) {
        mth_message(head, (got == 1) ? "argtu" : "argt",
                "%s called with %zu argument%s; %zu or %zu arguments are expected.",
                head, got, got_s, min, max);
    } else {
        mth_message(head, (got == 1) ? "argbu" : "argb",
                "%s called with %zu argument%s; between %zu and %zu arguments are expected.",
                head, got, got_s, min, max);
    }
    return NULL;
}

bool alg_thread_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_Rule || h == SYM_Equal || h == SYM_Unequal || h == SYM_Less ||
           h == SYM_Greater || h == SYM_LessEqual || h == SYM_GreaterEqual ||
           h == SYM_Inequality || h == SYM_And || h == SYM_Or || h == SYM_Not ||
           h == SYM_Xor || h == SYM_Implies;
}

Expr* alg_thread_call(const Expr* res) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    const Expr* e = res->data.function.args[0];
    if (!alg_thread_head(e)) return NULL;
    size_t n = e->data.function.arg_count, argc = res->data.function.arg_count;
    bool ineq = e->data.function.head->data.symbol.name == SYM_Inequality;
    /* Threading is transparent, as Listable threading is: the inner calls run
     * at the caller's builtin depth, so a user-level Together[x -> ...] still
     * answers in its user-level form.  (The counter is registered with the
     * TimeConstrained unwind, which restores it on an abort.) */
    int* depth = eval_builtin_depth_counter();
    int saved = *depth;
    if (*depth > 0) (*depth)--;
    Expr** na = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        if (ineq && (i & 1u)) { na[i] = expr_copy(e->data.function.args[i]); continue; }
        Expr** fa = malloc(sizeof(Expr*) * argc);
        fa[0] = expr_copy(e->data.function.args[i]);
        for (size_t k = 1; k < argc; k++) fa[k] = expr_copy(res->data.function.args[k]);
        na[i] = eval_and_free(expr_new_function(expr_copy(res->data.function.head), fa, argc));
        free(fa);
    }
    Expr* out = expr_new_function(expr_copy(e->data.function.head), na, n);
    free(na);
    out = eval_and_free(out);
    *depth = saved;
    return out;
}

Expr* comparison_chain_as_inequality(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Less && h != SYM_LessEqual && h != SYM_Greater &&
        h != SYM_GreaterEqual && h != SYM_Equal) return NULL;
    size_t k = e->data.function.arg_count;
    if (k < 3) return NULL;
    Expr** a = malloc(sizeof(Expr*) * (2 * k - 1));
    for (size_t i = 0; i < k; i++) {
        if (i) a[2 * i - 1] = expr_new_symbol(h);
        a[2 * i] = expr_copy(e->data.function.args[i]);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_Inequality), a, 2 * k - 1);
    free(a);
    return out;
}

/* The heads whose arguments are themselves conditions: the logical
 * connectives, a List of conditions (Solve's equation list), and the
 * quantifiers (whose condition and body arguments are walked; the variable
 * slot holds no comparison). */
static bool chain_walk_head(const char* h) {
    return h == SYM_And || h == SYM_Or || h == SYM_Not || h == SYM_Xor ||
           h == SYM_Nand || h == SYM_Nor || h == SYM_Implies || h == SYM_Equivalent ||
           h == SYM_List || h == SYM_ForAll || h == SYM_Exists;
}

bool expr_has_comparison_chain(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (e->data.function.arg_count >= 3 &&
        (h == SYM_Less || h == SYM_LessEqual || h == SYM_Greater ||
         h == SYM_GreaterEqual || h == SYM_Equal))
        return true;
    if (!chain_walk_head(h)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_has_comparison_chain(e->data.function.args[i])) return true;
    return false;
}

Expr* comparison_chains_as_inequalities(const Expr* e) {
    Expr* chain = comparison_chain_as_inequality(e);
    if (chain) return chain;
    if (!expr_has_comparison_chain(e)) return expr_copy((Expr*)e);
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = comparison_chains_as_inequalities(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_new_symbol(h), a, n);
    free(a);
    return out;
}

Expr* comparison_chains_call(const Expr* res, size_t argi) {
    if (!res || res->type != EXPR_FUNCTION || argi >= res->data.function.arg_count) return NULL;
    if (!expr_has_comparison_chain(res->data.function.args[argi])) return NULL;
    size_t n = res->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++)
        a[i] = i == argi ? comparison_chains_as_inequalities(res->data.function.args[i])
                         : expr_copy(res->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(res->data.function.head), a, n);
    free(a);
    return out;
}

Expr* comparison_chains_assumptions_call(const Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count, hit = n;
    for (size_t i = 0; i < n; i++) {
        const Expr* o = res->data.function.args[i];
        if (o->type == EXPR_FUNCTION && o->data.function.arg_count == 2 &&
            o->data.function.head->type == EXPR_SYMBOL &&
            (o->data.function.head->data.symbol.name == SYM_Rule ||
             o->data.function.head->data.symbol.name == SYM_RuleDelayed) &&
            o->data.function.args[0]->type == EXPR_SYMBOL &&
            o->data.function.args[0]->data.symbol.name == SYM_Assumptions &&
            expr_has_comparison_chain(o->data.function.args[1])) { hit = i; break; }
    }
    if (hit == n) return NULL;
    Expr** a = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        const Expr* o = res->data.function.args[i];
        if (i == hit) {
            Expr* ra[2] = { expr_copy(o->data.function.args[0]),
                            comparison_chains_as_inequalities(o->data.function.args[1]) };
            a[i] = expr_new_function(expr_copy(o->data.function.head), ra, 2);
        } else {
            a[i] = expr_copy((Expr*)o);
        }
    }
    Expr* out = expr_new_function(expr_copy(res->data.function.head), a, n);
    free(a);
    /* any further Assumptions option is rewritten when this call is evaluated */
    return out;
}

/* ------------------------------------------------------------------------
 * Equations between lists (issue #161)
 *
 * A solver reads `{a, b} == {c, d}` as `a == c && b == d`: Equal is threaded
 * over lists of equal length, recursively (nested lists, matrices), with a
 * non-list member broadcast against every element (`{x, y} == 0`).  Lists of
 * different lengths can never be equal, so that comparison is False.
 * `{a, b} != {c, d}` is its negation, `a != c || b != d` (True for unequal
 * lengths).  Equal's own evaluation is untouched: `{x, y} == {1, 2}` stays an
 * Equal of lists everywhere except where a solver reads its equations.
 * ---------------------------------------------------------------------- */

static bool is_list_expr(const Expr* e) { return head_is(e, SYM_List); }

/* An Equal (any arity >= 2) or binary Unequal with a List member -- with
 * every member a List when `bc` (broadcast a non-list member) is false. */
static bool is_list_equation(const Expr* e, bool bc) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (!((h == SYM_Equal && n >= 2) || (h == SYM_Unequal && n == 2))) return false;
    size_t lists = 0;
    for (size_t i = 0; i < n; i++)
        if (is_list_expr(e->data.function.args[i])) lists++;
    return bc ? lists > 0 : lists == n;
}

bool expr_has_list_equation(const Expr* e, bool bc) {
    if (is_list_equation(e, bc)) return true;
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    if (!chain_walk_head(e->data.function.head->data.symbol.name)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_has_list_equation(e->data.function.args[i], bc)) return true;
    return false;
}

/* Growable argument buffer for the splicing below. */
typedef struct { Expr** a; size_t n, cap; } EqBuf;

static void eqbuf_push(EqBuf* b, Expr* e) {
    if (b->n == b->cap) {
        b->cap = b->cap ? 2 * b->cap : 8;
        b->a = realloc(b->a, sizeof(Expr*) * b->cap);
    }
    b->a[b->n++] = e;
}

/* Push `e` into `b`; when `e` has head `splice` its arguments are pushed
 * instead (and its shell freed), so a threaded conjunction flattens into the
 * enclosing And / List rather than nesting inside it. */
static void eqbuf_push_spliced(EqBuf* b, Expr* e, const char* splice) {
    if (head_is(e, splice)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            eqbuf_push(b, e->data.function.args[i]);
            e->data.function.args[i] = NULL;
        }
        expr_free(e);
        return;
    }
    eqbuf_push(b, e);
}

/* Build head[b...]; an empty buffer gives `empty`, a single member itself. */
static Expr* eqbuf_finish(EqBuf* b, const char* head, const char* empty) {
    Expr* out;
    if (b->n == 0) out = expr_new_symbol(empty);
    else if (b->n == 1) out = b->a[0];
    else out = expr_new_function(expr_new_symbol(head), b->a, b->n);
    free(b->a);
    return out;
}

/* Thread one Equal/Unequal whose members may be lists.  Owned. */
static Expr* thread_list_equation(const Expr* e, bool bc) {
    const char* h = e->data.function.head->data.symbol.name;
    bool eq = (h == SYM_Equal);
    size_t k = e->data.function.arg_count;
    const Expr* const* m = (const Expr* const*)e->data.function.args;
    /* the common length of the List members */
    size_t len = 0;
    bool have = false;
    for (size_t i = 0; i < k; i++) {
        if (!is_list_expr(m[i])) continue;
        size_t l = m[i]->data.function.arg_count;
        if (have && l != len) return expr_new_symbol(eq ? SYM_False : SYM_True);
        len = l; have = true;
    }
    if (!have) return expr_copy((Expr*)e);
    /* Equal: the conjunction over positions; Unequal: the disjunction. */
    const char* join = eq ? SYM_And : SYM_Or;
    EqBuf b = { NULL, 0, 0 };
    Expr** fa = malloc(sizeof(Expr*) * k);
    for (size_t j = 0; j < len; j++) {
        for (size_t i = 0; i < k; i++)
            fa[i] = expr_copy((Expr*)(is_list_expr(m[i]) ? m[i]->data.function.args[j] : m[i]));
        Expr* cmp = expr_new_function(expr_new_symbol(h), fa, k);
        Expr* t = is_list_equation(cmp, bc) ? thread_list_equation(cmp, bc) : expr_copy(cmp);
        expr_free(cmp);
        eqbuf_push_spliced(&b, t, join);
    }
    free(fa);
    return eqbuf_finish(&b, join, eq ? SYM_True : SYM_False);
}

/* `e` with its list equations threaded, under the condition-bearing heads;
 * a threaded conjunction flattens into an enclosing And or List.  Owned. */
static Expr* thread_list_equations_in(const Expr* e, bool bc) {
    if (is_list_equation(e, bc)) return thread_list_equation(e, bc);
    if (!expr_has_list_equation(e, bc)) return expr_copy((Expr*)e);
    const char* h = e->data.function.head->data.symbol.name;
    bool flat = (h == SYM_And || h == SYM_List);
    EqBuf b = { NULL, 0, 0 };
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* t = thread_list_equations_in(e->data.function.args[i], bc);
        if (flat) eqbuf_push_spliced(&b, t, SYM_And);
        else eqbuf_push(&b, t);
    }
    Expr* out = expr_new_function(expr_new_symbol(h), b.a, b.n);
    free(b.a);
    return out;
}

Expr* expr_thread_list_equations(const Expr* e, bool bc) {
    /* A threaded top-level Equal is handed on as a List of equations, the
     * form every solver reads; an Unequal stays the Or it threads to. */
    Expr* t = thread_list_equations_in(e, bc);
    if (head_is(e, SYM_Equal) && head_is(t, SYM_And)) {
        EqBuf b = { NULL, 0, 0 };
        eqbuf_push_spliced(&b, t, SYM_And);
        t = expr_new_function(expr_new_symbol(SYM_List), b.a, b.n);
        free(b.a);
    }
    return t;
}

Expr* equation_lists_call(const Expr* res, size_t argi, bool bc) {
    if (!res || res->type != EXPR_FUNCTION || argi >= res->data.function.arg_count) return NULL;
    const Expr* eqs = res->data.function.args[argi];
    if (!expr_has_list_equation(eqs, bc)) return NULL;
    size_t n = res->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++)
        a[i] = i == argi ? expr_thread_list_equations(eqs, bc)
                         : expr_copy(res->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(res->data.function.head), a, n);
    free(a);
    return out;
}

Expr* solver_equations_call(const Expr* res, size_t argi) {
    /* a comparison chain left after threading is rewritten when the threaded
     * call is evaluated */
    Expr* t = equation_lists_call(res, argi, true);
    return t ? t : comparison_chains_call(res, argi);
}

bool expr_is_number_atom(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
           e->data.function.head->type == EXPR_SYMBOL &&
           (e->data.function.head->data.symbol.name == SYM_Rational ||
            e->data.function.head->data.symbol.name == SYM_Complex);
}

bool expr_is_plain_atom(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_REAL: case EXPR_SYMBOL: case EXPR_STRING:
        case EXPR_BIGINT:
            return true;
#ifdef USE_MPFR
        case EXPR_MPFR:
            return true;
#endif
        case EXPR_FUNCTION:
            return expr_is_number_atom(e);
        default:
            return false;
    }
}

Expr* builtin_normal_error(const char* head, const Expr* call, int pos) {
    char* shown = expr_to_string((Expr*)call);
    mth_message(head, "normal", "Nonatomic expression expected at position %d in %s.",
                pos, shown ? shown : "");
    free(shown);
    return NULL;
}

/* Bit precision of a single inexact leaf.  Real → 53 (IEEE 754 double).
 * MPFR → mpfr_get_prec().  Caller is expected to only invoke this on
 * leaves where is_inexact_leaf would have returned true. */
static long leaf_precision_bits(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) return 53;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return (long)mpfr_get_prec(e->data.mpfr);
#endif
    return 0;
}

static bool is_inexact_leaf(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return false;
}

/* Recursive walk: update *info in place with min precision and has_inexact
 * flag.  We track the running minimum so a single pass captures both. */
static void scan_inexact_walk(const Expr* e, CommonInexactInfo* info) {
    if (!e) return;
    if (is_inexact_leaf(e)) {
        long bits = leaf_precision_bits(e);
        if (!info->has_inexact || bits < info->min_bits) {
            info->min_bits = bits;
        }
        info->has_inexact = true;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    scan_inexact_walk(e->data.function.head, info);
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        scan_inexact_walk(e->data.function.args[i], info);
    }
}

CommonInexactInfo common_scan_inexact(const Expr* e) {
    CommonInexactInfo info = { false, 0 };
    scan_inexact_walk(e, &info);
    return info;
}

Expr* common_rationalize_input(const Expr* e, long bits) {
    return internal_force_rationalize_bits(e, bits);
}

bool common_has_machine_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
    if (e->type == EXPR_NDARRAY)
        return e->data.ndarray.dtype != NDT_INT64;
    if (e->type == EXPR_FUNCTION) {
        if (common_has_machine_real(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (common_has_machine_real(e->data.function.args[i])) return true;
    }
    return false;
}

bool common_machine_real_value(const Expr* e, double* out) {
    if (!e || !out) return false;
    switch (e->type) {
        case EXPR_REAL:    *out = e->data.real;              return true;
        case EXPR_INTEGER: *out = (double)e->data.integer;   return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
        case EXPR_FUNCTION: {
            /* Rational[p, q]. Deliberately NOT a general numeric reader: MPFR
             * and Complex are excluded because the contagion rule this serves
             * is about MACHINE reals, and neither is one. An MPFR diagonal
             * keeps its exact zeros in Mathematica, so it must decline here. */
            const Expr* h = e->data.function.head;
            if (h && h->type == EXPR_SYMBOL &&
                h->data.symbol.name == SYM_Rational &&
                e->data.function.arg_count == 2) {
                double p, q;
                if (common_machine_real_value(e->data.function.args[0], &p) &&
                    common_machine_real_value(e->data.function.args[1], &q) &&
                    q != 0.0) {
                    *out = p / q;
                    return true;
                }
            }
            return false;
        }
        default: return false;
    }
}

Expr* common_numericalize_result(const Expr* e, long bits) {
    if (!e) return NULL;
    NumericSpec spec = numeric_machine_spec();
#ifdef USE_MPFR
    if (bits > 53) {
        spec.mode = NUMERIC_MODE_MPFR;
        spec.bits = bits;
    }
#else
    (void)bits;
#endif
    return common_numericalize_keep_exp(e, spec);
}

/* E^u <-> Common`Private`expHold[u] for a non-numeric exponent u
 * (unevaluated structural rebuild; borrows e). */
static Expr* common_hold_exp(const Expr* e, bool hold) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const char* hs = intern_symbol("Common`Private`expHold");
    size_t n = e->data.function.arg_count;
    if (hold && head_is(e, SYM_Power) && n == 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL &&
        e->data.function.args[0]->data.symbol.name == SYM_E &&
        !expr_is_numeric_quantity(e->data.function.args[1]))
        return expr_new_function(expr_new_symbol(hs),
                   (Expr*[]){ common_hold_exp(e->data.function.args[1], hold) }, 1);
    if (!hold && head_is(e, hs) && n == 1)
        return expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                   expr_new_symbol(SYM_E), common_hold_exp(e->data.function.args[0], hold) }, 2);
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = common_hold_exp(e->data.function.args[i], hold);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

Expr* common_numericalize_keep_exp(const Expr* e, NumericSpec spec) {
    if (!e) return NULL;
    Expr* held = common_hold_exp(e, true);
    Expr* num = numericalize(held, spec);
    expr_free(held);
    if (!num) return NULL;
    Expr* out = eval_and_free(common_hold_exp(num, false));
    expr_free(num);
    return out;
}

/* Is `e` a `Method -> ...` (or `Method :> ...`) option rule? */
static bool is_method_option(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (!head_is(e, SYM_Rule) && !head_is(e, SYM_RuleDelayed)) return false;
    if (e->data.function.arg_count != 2) return false;
    const Expr* lhs = e->data.function.args[0];
    return lhs && lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == SYM_Method;
}

Expr* common_method_alias(Expr* res, const char* head, size_t n_positional,
                          const char* method, Expr* (*impl)(Expr*)) {
    if (!res || res->type != EXPR_FUNCTION || !head || !method || !impl) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < n_positional) return NULL;

    /* One extra slot for the Method option we append; dropping the caller's
     * Method options only shortens the list. */
    Expr** args = calloc(argc + 1, sizeof(Expr*));
    if (!args) return NULL;

    size_t n = 0;
    for (size_t i = 0; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (i >= n_positional && is_method_option(a)) continue;
        args[n++] = expr_copy(a);
    }

    /* expr_new_function copies the argument array into its own storage, so a
     * stack array is enough here (the Expr* elements themselves are adopted). */
    Expr* opt_args[2];
    opt_args[0] = expr_new_symbol(SYM_Method);
    opt_args[1] = expr_new_string(method);
    args[n++] = expr_new_function(expr_new_symbol(SYM_Rule), opt_args, 2);

    Expr* call = expr_new_function(expr_new_symbol(head), args, n);
    free(args);

    /* Direct call, so the ownership contract makes us the evaluator here. */
    Expr* out = impl(call);
    expr_free(call);
    return out;
}
