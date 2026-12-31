#include "ds_ops.h"
#include "stack_guard.h"
#include "patterns.h"
#include "linkedlist.h"
#include "symtab.h"
#include "eval.h"
#include "match.h"
#include "core.h"
#include "sym_names.h"
#include "assoc.h"
#include "assoc_struct.h"  /* associations are atomic: walkers see values only */
#include "ndarray.h"   /* is_ndarray — see patterns_delist_visible */
#include "funcprog.h"  /* mth_level_spec_parse */
#include "message.h"   /* mth_message: Cases::innf */
#include "print.h"     /* expr_to_string */
#include "options.h"   /* options_is_option_arg, options_find */
#include "common.h"    /* head_is */
#include <stdlib.h>
#include <string.h>

/* A VISIBLE NDArray[...] is an ATOM to everything in this file.
 *
 * The matcher walks `data.function.args`, and an EXPR_NDARRAY has none — so
 * every head here searched an expression with no elements and answered, with
 * complete confidence, that it found nothing:
 *
 *     MemberQ[NDArray[Range[1., 300.]], 5.]   ->  False   (List: True)
 *     Count[NDArray[Range[300]], 5]           ->  0       (List: 1)
 *     Position[NDArray[Range[300]], 5]        ->  {}      (List: {{5}})
 *     Cases[NDArray[Range[300]], 5]           ->  {}      (List: {5})
 *
 * That is worse than declining: a wrong answer that looks like a right one.
 *
 * The PACKED representation was never affected, because these heads are not on
 * pack.c's AWARE list and the transparency gate materialises their arguments
 * before they run. This is the same asymmetry that let every real kernel
 * truncate a visible int64 buffer (ndarray_map_unary): the gate protects one
 * representation and the other has to be handled where it arrives.
 *
 * Materialising is the right answer rather than a buffer-aware matcher: a
 * pattern here is an arbitrary expression, so there is no fast path to reach —
 * only a correct answer to produce. By the time a builtin runs, a packed
 * argument has already been materialised by the gate, so this fires only for a
 * genuinely visible array and costs nothing otherwise.
 *
 * ONLY args[0], the expression being searched -- never the PATTERN. The two
 * arguments are not the same kind of thing: materialising the searched
 * expression preserves the answer by the transparency contract, while
 * materialising a pattern would change what it matches, since a visible
 * NDArray[...] and the plain List of the same values are distinct expressions.
 * `MemberQ[list, NDArray[{1., 2.}]]` asks for elements equal to that array and
 * must keep asking for exactly that. The single-argument OPERATOR forms
 * (`Cases[patt]`, `MemberQ[patt]`) are skipped for the same reason: their one
 * argument is the pattern.
 *
 * Rebuilt by hand rather than through ndarray_delist_and_reeval, which
 * materialises EVERY array argument -- the pattern included, which is precisely
 * what must not happen here.
 *
 * Returns the re-evaluated call, or NULL when args[0] is not an array. */
static Expr* patterns_delist_visible(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n < 2) return NULL;                                 /* operator form */
    if (!is_ndarray(res->data.function.args[0])) return NULL;

    Expr** args = malloc(sizeof(Expr*) * n);
    if (!args) return NULL;
    args[0] = ndarray_to_nested_list(res->data.function.args[0]);
    for (size_t i = 1; i < n; i++)
        args[i] = expr_copy(res->data.function.args[i]);
    Expr* rebuilt = expr_new_function(expr_copy(res->data.function.head), args, n);
    free(args);
    return eval_and_free(rebuilt);
}

static int64_t get_expr_depth_patterns(Expr* e, bool heads);
struct DepthCtx { int64_t max_d; bool heads; };
static bool depth_fn(Expr* el, void* ud) {
    struct DepthCtx* dc = (struct DepthCtx*)ud;
    int64_t d = get_expr_depth_patterns(el, dc->heads);
    if (d > dc->max_d) dc->max_d = d;
    return true;
}

static int64_t get_expr_depth_patterns(Expr* e, bool heads) {
    if (ds_has_each(e->type)) {
        /* A payload sequence (LinkedList, PVector, ...) nests like the List it
         * stands for: an empty one has depth 1, typed storage holds atoms of
         * depth 1 (so depth 2 without visiting them), a boxed one is one more
         * than its deepest element. */
        const DsOps* o = ds_ops(e->type);
        if (o->length(e) == 0) return 1;
        if (ds_atoms_only(e)) return 2;
        struct DepthCtx dc = { 0, heads };
        ds_each(e, depth_fn, &dc);
        return dc.max_d + 1;
    }
    if (e->type != EXPR_FUNCTION) return 1;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Rational || h == SYM_Complex) return 1;
    }
    bool assoc = assoc_is_wellformed(e);     /* parts = values */
    int64_t max_d = assoc ? 1 : 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int64_t d = get_expr_depth_patterns(struct_part(e, i, assoc), heads);
        if (d > max_d) max_d = d;
    }
    if (heads) {
        int64_t d_head = get_expr_depth_patterns(e->data.function.head, heads);
        if (d_head > max_d) max_d = d_head;
    }
    return max_d + 1;
}

/* Is `e`, found at `level` (0 = the whole expression), inside the levelspec
 * {min_l, max_l}? A non-negative bound counts levels down from the top; a
 * negative bound -k counts by Depth (atoms have depth 1). The two kinds
 * combine independently, so a mixed spec like {2, -1} means "level >= 2 and
 * depth >= 1" (everything from level 2 down to the leaves). The depth walk is
 * only paid when a bound is negative. */
static bool in_level_spec(Expr* e, int64_t level, int64_t min_l, int64_t max_l,
                          bool heads) {
    if (min_l >= 0 && level < min_l) return false;
    if (max_l >= 0 && level > max_l) return false;
    if (min_l >= 0 && max_l >= 0) return true;
    int64_t d = get_expr_depth_patterns(e, heads);
    if (min_l < 0 && d > -min_l) return false;
    if (max_l < 0 && d < -max_l) return false;
    return true;
}

/* Heads -> True / False among the option arguments from args[2] on (a rule,
 * or a possibly empty, possibly nested list of rules: Cases[e, p, {}] and
 * Cases[e, p, Infinity, {Heads -> True}] are options, issue #146); *heads is
 * left alone when the option is absent or has another value. */
static void pat_heads_option(Expr* res, bool* heads) {
    size_t argc = res->data.function.arg_count;
    if (argc <= 2) return;
    const Expr* v = options_find(res->data.function.args + 2, argc - 2, SYM_Heads);
    if (v && v->type == EXPR_SYMBOL) {
        if (v->data.symbol.name == SYM_True) *heads = true;
        else if (v->data.symbol.name == SYM_False) *heads = false;
    }
}

/* Is args[i] (i >= 2) an option argument rather than a positional slot? */
static bool pat_is_opt(Expr* res, size_t i) {
    Expr* a = res->data.function.args[i];
    return is_rule2(a) || options_is_option_arg(a);
}

/* The level spec (3rd argument, default {1}) and Heads option shared by
 * Cases, DeleteCases, Position, Count and MemberQ.  A bare negative integer
 * -n means levels 1 through -n, as for every other head: these used to read
 * it as {-n}, so Count[{a, {b}}, _, -1] was 2 where Level gives three parts
 * (audit Count#1, DeleteCases#1, MemberQ#1). */
static void pat_level_args(Expr* res, int64_t* min_out, int64_t* max_out, bool* heads_out,
                           bool* ok_out) {
    *ok_out = true;
    size_t argc = res->data.function.arg_count;
    int64_t min_l = 1, max_l = 1;
    bool heads = false;

    /* The shared level-spec parser (funcprog.h); an option in the third slot
     * is not a level spec.  *ok is false (Head::level said) for a bad spec. */
    if (argc >= 3 && !pat_is_opt(res, 2) &&
        !mth_level_spec_parse(res->data.function.args[2], &min_l, &max_l)) {
        mth_level_spec_message(res->data.function.head->data.symbol.name,
                               res->data.function.args[2]);
        *ok_out = false;
    }
    pat_heads_option(res, &heads);
    *min_out = min_l; *max_out = max_l; *heads_out = heads;
}


/* A Rational or Complex number is an atom to Cases / Count / Position: its
 * parts (the 2 of 1/2) and its head are never visited, as in the reference --
 * Count[{1/2}, 2, Infinity] is 0 and Position[{I}, Complex] is {}.  (FreeQ and
 * MemberQ do see the head, at the atom's level; see funcprog.c.) */
static bool pat_number_atom(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           (e->data.function.head->data.symbol.name == SYM_Rational ||
            e->data.function.head->data.symbol.name == SYM_Complex);
}

static void do_cases_at_level(Expr* e, int64_t current_level, int64_t min_l, int64_t max_l, bool heads, Expr* pattern, Expr* replacement, bool delayed, Expr*** results, size_t* count, size_t* cap, int64_t max_results) {
    if (max_results >= 0 && (int64_t)(*count) >= max_results) return;

    /* A LinkedList is walked like the List it stands for: an atom at its own
     * level (no head part), its elements one level down, read in place from
     * a snapshot (a :> replacement may change the list). */
    if (e->type == EXPR_LINKEDLIST && !(min_l >= 0 && max_l >= 0 && current_level >= max_l)) {
        LinkedList* snap = ll_copy(e->data.llist);
        int64_t n = ll_length(snap);
        for (int64_t i = 0; i < n; i++) {
            if (max_results >= 0 && (int64_t)(*count) >= max_results) break;
            bool own;
            Expr* el = ll_elem_view(snap, i, &own);
            do_cases_at_level(el, current_level + 1, min_l, max_l, heads, pattern, replacement, delayed, results, count, cap, max_results);
            ll_elem_done(el, own);
        }
        ll_release(snap);
    }

    if (e->type == EXPR_FUNCTION && !pat_number_atom(e)) {
        if (heads) {
            do_cases_at_level(e->data.function.head, current_level + 1, min_l, max_l, heads, pattern, replacement, delayed, results, count, cap, max_results);
        }
        bool assoc = assoc_is_wellformed(e);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (max_results >= 0 && (int64_t)(*count) >= max_results) break;
            do_cases_at_level(struct_part(e, i, assoc), current_level + 1, min_l, max_l, heads, pattern, replacement, delayed, results, count, cap, max_results);
        }
    }

    if (max_results >= 0 && (int64_t)(*count) >= max_results) return;
    if (min_l >= 0 && max_l >= 0 && current_level > max_l) return;

    bool match_level = in_level_spec(e, current_level, min_l, max_l, heads);

    /* `_h` against a compound node is a head comparison: skip the matcher and
     * its MatchEnv allocation.  Cases[expr, _g, Infinity] visits every node of
     * a large sum (issue #112), almost all of which fail this test.  Atoms and
     * packed arrays (non-EXPR_FUNCTION) still go through match(). */
    if (match_level && e->type == EXPR_FUNCTION &&
        e->data.function.head->type == EXPR_SYMBOL &&
        pattern->type == EXPR_FUNCTION &&
        pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_Blank &&
        pattern->data.function.arg_count == 1 &&
        pattern->data.function.args[0]->type == EXPR_SYMBOL) {
        if (pattern->data.function.args[0]->data.symbol.name !=
            e->data.function.head->data.symbol.name)
            return;                                   /* no match */
        if (!replacement) {                           /* a match: the node itself */
            if (*count >= *cap) {
                *cap = (*cap == 0) ? 16 : (*cap * 2);
                *results = realloc(*results, sizeof(Expr*) * (*cap));
            }
            (*results)[(*count)++] = expr_copy(e);
            return;
        }
    }

    if (match_level) {
        MatchEnv* env = env_new();
        if (match(e, pattern, env)) {
            Expr* res;
            if (replacement) {
                Expr* repl_bound = replace_bindings(replacement, env);
                if (delayed && symtab_rhs_has_scoped_condition(replacement)) {
                    /* p :> Module[{...}, v /; c]: a failing guard is no match */
                    res = symtab_try_scoped_condition(repl_bound);
                    expr_free(repl_bound);
                } else if (delayed) {
                    res = eval_and_free(repl_bound);
                } else {
                    res = repl_bound;
                }
            } else {
                res = expr_copy(e);
            }
            if (!res) { env_free(env); return; }
            if (*count >= *cap) {
                *cap = (*cap == 0) ? 16 : (*cap * 2);
                *results = realloc(*results, sizeof(Expr*) * (*cap));
            }
            (*results)[(*count)++] = res;
        }
        env_free(env);
    }
}

/* FirstCase[expr, patt] / FirstCase[expr, patt, default] — the first element
 * matching patt (or the first matching value, for an association), else the
 * default or Missing["NotFound"]. Reuses Cases (which already handles the
 * pattern and association-value threading) and takes the first match. */
/* Is every rule in the option argument `a` (a rule or nested lists of them)
 * a Heads setting? */
static bool fc_heads_only(const Expr* a) {
    if (is_rule2(a)) {
        const Expr* k = a->data.function.args[0];
        return k->type == EXPR_SYMBOL && k->data.symbol.name == SYM_Heads;
    }
    for (size_t j = 0; j < a->data.function.arg_count; j++)
        if (!fc_heads_only(a->data.function.args[j])) return false;
    return true;
}

Expr* builtin_first_case(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* A visible NDArray is an atom to the matcher; materialise it first.
     * See patterns_delist_visible. */
    { Expr* nd_ = patterns_delist_visible(res); if (nd_) return nd_; }
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;
    /* FirstCase[expr, patt, default, levelspec, opts]: the level spec and a
     * Heads option go to Cases with a count of 1, which stops the walk at the
     * first case (audit FirstCase#2: the four-argument form stayed
     * unevaluated).  The default slot holds no option. */
    Expr* lspec = NULL;
    Expr* heads_opt = NULL;
    for (size_t i = 2; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (i >= 3 && is_rule2(a)) {
            Expr* k = a->data.function.args[0];
            if (k->type != EXPR_SYMBOL || k->data.symbol.name != SYM_Heads) return NULL;
            heads_opt = a;
        } else if (i >= 3 && options_is_option_arg(a)) {
            /* a list of options, {} included (issue #146), forwarded to
             * Cases -- FirstCase's only option is Heads */
            if (!fc_heads_only(a)) return NULL;
            heads_opt = a;
        } else if (i == 3) {
            lspec = a;
        } else if (i > 3) {
            return NULL;
        }
    }
    /* FirstCase is HoldRest: the level spec is evaluated here, once. */
    Expr* lspec_v = lspec ? evaluate(lspec) : NULL;
    int64_t lmin, lmax;
    if (lspec_v && !mth_level_spec_parse(lspec_v, &lmin, &lmax)) {
        mth_level_spec_message("FirstCase", lspec_v);
        expr_free(lspec_v);
        return NULL;
    }

    /* Always with a count of 1: Cases then stops at the first case, so a
     * RuleDelayed right side is evaluated for that case alone (audit
     * FirstCase#4: it ran for every match). */
    Expr* cases;
    {
        Expr* ca[5];
        size_t k = 0;
        ca[k++] = expr_copy(res->data.function.args[0]);
        ca[k++] = expr_copy(res->data.function.args[1]);
        if (lspec_v) {
            ca[k++] = lspec_v;                   /* adopted */
        } else {
            Expr* one[1] = { expr_new_integer(1) };
            ca[k++] = expr_new_function(expr_new_symbol(SYM_List), one, 1);
        }
        ca[k++] = expr_new_integer(1);
        if (heads_opt) ca[k++] = expr_copy(heads_opt);
        cases = expr_new_function(expr_new_symbol(SYM_Cases), ca, k);
    }
    Expr* matches = evaluate(cases);
    expr_free(cases);

    Expr* result = NULL;
    if (matches && matches->type == EXPR_FUNCTION &&
        matches->data.function.head->data.symbol.name == SYM_List &&
        matches->data.function.arg_count >= 1) {
        result = expr_copy(matches->data.function.args[0]);
    } else if (matches && matches->type == EXPR_LINKEDLIST && ll_length(matches->data.llist) > 0) {
        result = ll_get(matches->data.llist, 0);     /* Cases of a LinkedList */
    }
    if (matches) expr_free(matches);
    if (result) return result;

    if (argc >= 3) return expr_copy(res->data.function.args[2]);
    Expr* margs[1] = { expr_new_string("NotFound") };
    return expr_new_function(expr_new_symbol(SYM_Missing), margs, 1);
}

/* FirstPosition[expr, pattern] gives the position (a list of indices) of the
 * first element of expr matching pattern in depth-first order, or
 * Missing["NotFound"] if none is found.
 * FirstPosition[expr, pattern, default] returns default instead of the Missing.
 * default is held (FirstPosition is HoldRest) and only evaluated when returned.
 * FirstPosition[expr, pattern, default, levelspec] searches only the specified
 * levels; a Heads -> True|False option is honoured (default True).
 *
 * This delegates to Position and takes the first result, so it inherits
 * Position's levelspec parsing, Heads handling, association value -> Key[...]
 * remapping, depth-first ordering, and first-n-match early stop unchanged. */
Expr* builtin_first_position(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* A visible NDArray is an atom to the matcher; materialise it first.
     * See patterns_delist_visible. */
    { Expr* nd_ = patterns_delist_visible(res); if (nd_) return nd_; }
    size_t argc = res->data.function.arg_count;

    /* Split the (held) trailing Heads -> True|False option from the positional
     * arguments expr, pattern, default, levelspec (default before levelspec). */
    Expr* heads_opt = NULL;              /* borrowed pointer into res */
    Expr* pos_args[4];
    size_t np = 0;
    for (size_t i = 0; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (a->type == EXPR_FUNCTION && a->data.function.arg_count == 2 &&
            a->data.function.head->type == EXPR_SYMBOL &&
            a->data.function.head->data.symbol.name == SYM_Rule &&
            a->data.function.args[0]->type == EXPR_SYMBOL &&
            a->data.function.args[0]->data.symbol.name == SYM_Heads) {
            heads_opt = a;
        } else if (np < 4) {
            pos_args[np++] = a;
        } else {
            return NULL;                 /* too many positional arguments */
        }
    }
    if (np < 2) return NULL;             /* need at least expr and pattern */

    Expr* expr    = pos_args[0];
    Expr* pattern = pos_args[1];
    Expr* deflt   = (np >= 3) ? pos_args[2] : NULL;   /* held; only if returned */
    /* FirstPosition is HoldRest: the level spec is evaluated here, once.  A
     * bad one is FirstPosition's to report: the delegated Position said
     * Position::level and the default came back (audit FirstPosition#2). */
    Expr* lspec   = (np >= 4) ? evaluate(pos_args[3]) : NULL;
    int64_t lmin, lmax;
    if (lspec && !mth_level_spec_parse(lspec, &lmin, &lmax)) {
        mth_level_spec_message(SYM_FirstPosition, lspec);
        expr_free(lspec);
        return NULL;
    }

    /* Build the delegated Position call. */
    Expr* pcall;
    if (is_association(expr) && lspec == NULL) {
        /* Only the 2-arg Position form performs the value -> Key[k] remapping. */
        Expr* pa[2] = { expr_copy(expr), expr_copy(pattern) };
        pcall = expr_new_function(expr_new_symbol(SYM_Position), pa, 2);
    } else {
        /* levelspec: the supplied one, or the {0, Infinity} default (which
         * includes level 0 == the whole expression, giving position {}). */
        Expr* ls;
        if (lspec) {
            ls = lspec;                          /* adopted */
            lspec = NULL;
        } else {
            Expr* largs[2] = { expr_new_integer(0), expr_new_symbol(SYM_Infinity) };
            ls = expr_new_function(expr_new_symbol(SYM_List), largs, 2);
        }
        Expr* pa[5];
        size_t k = 0;
        pa[k++] = expr_copy(expr);
        pa[k++] = expr_copy(pattern);
        pa[k++] = ls;
        pa[k++] = expr_new_integer(1);   /* n = 1: stop at the first match */
        if (heads_opt) pa[k++] = expr_copy(heads_opt);
        pcall = expr_new_function(expr_new_symbol(SYM_Position), pa, k);
    }

    Expr* raw = evaluate(pcall);
    expr_free(pcall);

    Expr* result = NULL;
    if (raw && raw->type == EXPR_FUNCTION &&
        raw->data.function.head->data.symbol.name == SYM_List &&
        raw->data.function.arg_count >= 1) {
        result = expr_copy(raw->data.function.args[0]);
    }
    if (raw) expr_free(raw);
    if (result) return result;

    /* No match: the (held) default, evaluated by the fixed-point loop when it is
     * returned, else Missing["NotFound"]. */
    if (deflt) return expr_copy(deflt);
    Expr* margs[1] = { expr_new_string("NotFound") };
    return expr_new_function(expr_new_symbol(SYM_Missing), margs, 1);
}

/* DeleteMissing[expr] — remove all Missing[...] elements. Equivalent to
 * DeleteCases[expr, _Missing], so it inherits list and association-value
 * handling (over an association it drops entries whose value is Missing[...]). */
Expr* builtin_delete_missing(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    /* pattern _Missing == Blank[Missing] */
    Expr* blank_args[1] = { expr_new_symbol(SYM_Missing) };
    Expr* pattern = expr_new_function(expr_new_symbol(SYM_Blank), blank_args, 1);
    Expr* dc_args[2] = { expr_copy(res->data.function.args[0]), pattern };
    Expr* dc = expr_new_function(expr_new_symbol(SYM_DeleteCases), dc_args, 2);
    Expr* result = evaluate(dc);
    expr_free(dc);
    return result;
}

Expr* builtin_cases(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* A visible NDArray is an atom to the matcher; materialise it first.
     * See patterns_delist_visible. */
    { Expr* nd_ = patterns_delist_visible(res); if (nd_) return nd_; }
    size_t argc = res->data.function.arg_count;
    
    if (argc == 1) {
        Expr* slot_args[1] = { expr_new_integer(1) };
        Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot), slot_args, 1);
        Expr* inner_args[2] = { slot, expr_copy(res->data.function.args[0]) };
        Expr* inner_cases = expr_new_function(expr_new_symbol(SYM_Cases), inner_args, 2);
        Expr* func_args[1] = { inner_cases };
        return expr_new_function(expr_new_symbol(SYM_Function), func_args, 1);
    }

    /* Cases[assoc, patt] collects matching values (Cases[Values[assoc], patt]).
     * With a level spec or option the association-aware walker below runs, so
     * that e.g. Cases[<|a -> 1|>, _, {0}] is {<|a -> 1|>} and not {{1}}. */
    if (argc == 2 && assoc_is_wellformed(res->data.function.args[0])) {
        Expr* r = assoc_apply_over_values(res); if (r) return r;
    }

    if (argc < 2) return NULL;

    Expr* expr = res->data.function.args[0];
    Expr* patt_arg = res->data.function.args[1];

    int64_t min_l, max_l;
    bool heads, lvl_ok;
    pat_level_args(res, &min_l, &max_l, &heads, &lvl_ok);
    if (!lvl_ok) return NULL;

    /* The count n: a non-negative integer or Infinity (a BigInt is past any
     * count); anything else is Cases::innf and the call stays unevaluated
     * (audit Cases#2: Cases[{1, 2}, _, 1, -1] returned every case). */
    int64_t max_results = -1;
    if (argc >= 4 && !pat_is_opt(res, 3)) {
        Expr* n_expr = res->data.function.args[3];
        if (n_expr->type == EXPR_INTEGER && n_expr->data.integer >= 0) {
            max_results = n_expr->data.integer;
        } else if (!(n_expr->type == EXPR_BIGINT && mpz_sgn(n_expr->data.bigint) > 0) &&
                   !(n_expr->type == EXPR_SYMBOL && n_expr->data.symbol.name == SYM_Infinity)) {
            char* str = expr_to_string(res);
            mth_message(SYM_Cases, "innf",
                        "Non-negative integer or Infinity expected at position 4 in %s.",
                        str ? str : "?");
            free(str);
            return NULL;
        }
    }

    Expr* pattern = patt_arg;
    Expr* owned_pattern = NULL;
    Expr* replacement = NULL;
    bool delayed = false;

    if (patt_arg->type == EXPR_FUNCTION && (patt_arg->data.function.head->data.symbol.name == SYM_Rule || patt_arg->data.function.head->data.symbol.name == SYM_RuleDelayed) && patt_arg->data.function.arg_count == 2) {
        pattern = patt_arg->data.function.args[0];
        replacement = patt_arg->data.function.args[1];
        delayed = (patt_arg->data.function.head->data.symbol.name == SYM_RuleDelayed);
        /* p :> v /; c is the case p /; c :> v (see eval_hoist_rhs_conditions) */
        if (delayed) {
            Expr* hoisted = eval_hoist_rhs_conditions(pattern, replacement, &replacement);
            if (hoisted != pattern) pattern = owned_pattern = hoisted;
        }
    } else if (patt_arg->type == EXPR_FUNCTION && SYM_IS_HOLDPATTERN(patt_arg->data.function.head->data.symbol.name) && patt_arg->data.function.arg_count == 1) {
        Expr* hp_arg = patt_arg->data.function.args[0];
        if (hp_arg->type == EXPR_FUNCTION && (hp_arg->data.function.head->data.symbol.name == SYM_Rule || hp_arg->data.function.head->data.symbol.name == SYM_RuleDelayed) && hp_arg->data.function.arg_count == 2) {
            pattern = hp_arg; // Just match the rule itself
        }
    }

    size_t count = 0;
    size_t cap = 16;
    Expr** results = malloc(sizeof(Expr*) * cap);

    do_cases_at_level(expr, 0, min_l, max_l, heads, pattern, replacement, delayed, &results, &count, &cap, max_results);
    if (owned_pattern) expr_free(owned_pattern);

    /* The cases found in a LinkedList are a LinkedList (as Select gives). */
    if (expr->type == EXPR_LINKEDLIST) {
        LinkedList* out = ll_new();
        for (size_t i = 0; i < count; i++) ll_push_back(out, results[i]);
        free(results);
        return expr_new_linkedlist(out);
    }
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), results, count);
    free(results);
    return list;
}

/*
 * do_delete_cases_at_level
 *
 * Returns a freshly-allocated transformed copy of `e` with descendants matching
 * `pattern` (within levelspec [min_l, max_l]) removed. Traversal is depth-first
 * post-order ("leaves before roots"), mirroring `do_cases_at_level`.
 *
 * Out-parameter `*delete_me` is set to true when the parent should drop `e`
 * from its argument list. Mirroring Mathematica's semantics, the match test is
 * applied to the ORIGINAL `e` (not the transformed copy), so a parent that
 * matches the pattern is dropped even if some of its children were already
 * removed; the work done on the discarded children is harmless but charged
 * against the `n` budget like any other match.
 *
 * Heads -> True (heads = true) lets the head of a function be tested too. A
 * matching head behaves like FlattenAt: the function call is replaced by
 * Sequence[args...], which the surrounding loop splices into the parent.
 *
 * `*count_remaining` follows the same convention as Cases:
 *   -1 -> unlimited deletions, > 0 -> deletions left, 0 -> budget exhausted.
 * It is decremented only for positive budgets.
 */
static Expr* do_delete_cases_at_level(Expr* e, int64_t current_level, int64_t min_l, int64_t max_l, bool heads, Expr* pattern, int64_t* count_remaining, bool* delete_me) {
    MTH_STACK_CHECK();   /* allocates before it descends: the shared depth guard */
    *delete_me = false;
    Expr* result;

    if (assoc_is_wellformed(e)) {
        /* An atomic association: its parts are its values, and deleting a
         * value drops the whole entry, so the result stays well formed:
         * DeleteCases[{<|a -> 1, b -> 2|>}, 1, Infinity] is {<|b -> 2|>}.
         * Keys are never tested (assoc_struct.h). */
        size_t n = e->data.function.arg_count;
        Expr** kept = malloc(sizeof(Expr*) * (n ? n : 1));
        size_t nk = 0;
        bool head_delete = false;
        Expr* new_head = heads
            ? do_delete_cases_at_level(e->data.function.head, current_level + 1, min_l, max_l, heads, pattern, count_remaining, &head_delete)
            : expr_copy(e->data.function.head);
        for (size_t i = 0; i < n; i++) {
            Expr* entry = e->data.function.args[i];
            bool del = false;
            Expr* nv = do_delete_cases_at_level(struct_part(e, i, true), current_level + 1, min_l, max_l, heads, pattern, count_remaining, &del);
            if (del) { expr_free(nv); continue; }
            Expr* rargs[2] = { expr_copy(entry->data.function.args[0]), nv };
            kept[nk++] = expr_new_function(expr_copy(entry->data.function.head), rargs, 2);
        }
        if (head_delete) {
            expr_free(new_head);
            new_head = expr_new_symbol(SYM_Sequence);
        }
        result = expr_new_function(new_head, kept, nk);
        free(kept);
    } else if (e->type == EXPR_FUNCTION && !pat_number_atom(e)) {
        size_t orig_count = e->data.function.arg_count;
        size_t cap = orig_count > 0 ? orig_count : 1;
        Expr** new_args = malloc(sizeof(Expr*) * cap);
        size_t new_count = 0;

        Expr* new_head;
        bool head_delete = false;
        if (heads) {
            new_head = do_delete_cases_at_level(e->data.function.head, current_level + 1, min_l, max_l, heads, pattern, count_remaining, &head_delete);
        } else {
            new_head = expr_copy(e->data.function.head);
        }

        for (size_t i = 0; i < orig_count; i++) {
            bool arg_delete = false;
            Expr* new_arg = do_delete_cases_at_level(e->data.function.args[i], current_level + 1, min_l, max_l, heads, pattern, count_remaining, &arg_delete);
            if (arg_delete) {
                expr_free(new_arg);
                continue;
            }
            /* Splice Sequence[...] inline so head-deletions flatten outwards. */
            if (new_arg->type == EXPR_FUNCTION &&
                new_arg->data.function.head->type == EXPR_SYMBOL &&
                new_arg->data.function.head->data.symbol.name == SYM_Sequence) {
                size_t seq_count = new_arg->data.function.arg_count;
                while (new_count + seq_count > cap) {
                    cap = cap * 2 + 1;
                    new_args = realloc(new_args, sizeof(Expr*) * cap);
                }
                for (size_t j = 0; j < seq_count; j++) {
                    new_args[new_count++] = new_arg->data.function.args[j];
                    new_arg->data.function.args[j] = NULL;
                }
                expr_free(new_arg);
            } else {
                if (new_count >= cap) {
                    cap = cap * 2 + 1;
                    new_args = realloc(new_args, sizeof(Expr*) * cap);
                }
                new_args[new_count++] = new_arg;
            }
        }

        if (head_delete) {
            expr_free(new_head);
            result = expr_new_function(expr_new_symbol(SYM_Sequence), new_args, new_count);
        } else {
            result = expr_new_function(new_head, new_args, new_count);
        }
        free(new_args);
    } else if (e->type == EXPR_LINKEDLIST &&
               !(min_l >= 0 && max_l >= 0 && current_level >= max_l)) {
        /* A new LinkedList of the kept elements, transformed below; a kept
         * element that comes back unchanged is copied slot for slot. */
        LinkedList* snap = ll_copy(e->data.llist);
        int64_t n = ll_length(snap);
        LinkedList* out = ll_new();
        for (int64_t i = 0; i < n; i++) {
            bool own, del = false;
            Expr* el = ll_elem_view(snap, i, &own);
            Expr* ne = do_delete_cases_at_level(el, current_level + 1, min_l, max_l, heads, pattern, count_remaining, &del);
            bool same = !del && expr_eq(ne, el);
            ll_elem_done(el, own);
            if (del) { expr_free(ne); continue; }
            if (same) { expr_free(ne); ll_push_back_from(out, snap, i); }
            else ll_push_back(out, ne);
        }
        ll_release(snap);
        result = expr_new_linkedlist(out);
    } else {
        result = expr_copy(e);
    }

    /* Decide whether `e` should be removed from its parent. */
    if (*count_remaining != 0) {
        bool match_level = in_level_spec(e, current_level, min_l, max_l, heads);
        if (match_level) {
            MatchEnv* env = env_new();
            if (match(e, pattern, env)) {
                *delete_me = true;
                if (*count_remaining > 0) (*count_remaining)--;
            }
            env_free(env);
        }
    }

    return result;
}

Expr* builtin_delete_cases(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* A visible NDArray is an atom to the matcher; materialise it first.
     * See patterns_delist_visible. */
    { Expr* nd_ = patterns_delist_visible(res); if (nd_) return nd_; }
    size_t argc = res->data.function.arg_count;

    if (argc == 1) {
        Expr* slot_args[1] = { expr_new_integer(1) };
        Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot), slot_args, 1);
        Expr* inner_args[2] = { slot, expr_copy(res->data.function.args[0]) };
        Expr* inner_dc = expr_new_function(expr_new_symbol(SYM_DeleteCases), inner_args, 2);
        Expr* func_args[1] = { inner_dc };
        return expr_new_function(expr_new_symbol(SYM_Function), func_args, 1);
    }

    /* DeleteCases[assoc, patt] drops entries whose value matches patt, keeping
     * the result an association. */
    if (argc == 2 && assoc_is_wellformed(res->data.function.args[0]))
        return assoc_delete_cases(res->data.function.args[0], res->data.function.args[1]);

    if (argc < 2) return NULL;

    Expr* expr = res->data.function.args[0];
    Expr* pattern = res->data.function.args[1];

    int64_t min_l = 1, max_l = 1;
    bool heads = false;

    /* The shared level-spec parser (funcprog.h). */
    if (argc >= 3 && !pat_is_opt(res, 2) &&
        !mth_level_spec_parse(res->data.function.args[2], &min_l, &max_l)) {
        mth_level_spec_message(SYM_DeleteCases, res->data.function.args[2]);
        return NULL;
    }

    pat_heads_option(res, &heads);

    int64_t count_remaining = -1;
    if (argc >= 4) {
        Expr* n_expr = res->data.function.args[3];
        if (n_expr->type == EXPR_INTEGER && n_expr->data.integer >= 0) {
            count_remaining = n_expr->data.integer;
        }
    }

    bool dummy = false;
    Expr* result = do_delete_cases_at_level(expr, 0, min_l, max_l, heads, pattern, &count_remaining, &dummy);

    return result;
}

/* `current_path` holds the integer position components; `current_keys` runs
 * parallel to it and is non-NULL at a component that lies inside an atomic
 * association, where the component is Key[current_keys[i]] (a borrowed key)
 * instead of an integer: Position[{<|a -> 1|>}, 1] is {{1, Key[a]}}. */
/* The part specification of the subexpression being visited: index k of
 * level k+1 (0 for a head), or the key when that level is an Association.
 * ONE buffer for the whole walk, written at depth path_len and read below it:
 * a child only ever extends its parent's path.  (Each level used to copy its
 * parent's path into a fresh array that stayed live for the duration of its
 * subtree, so a walk n levels deep held n(n+1)/2 entries at once -- Position
 * on Nest[Sin, y, 10^5] asked for ~80 GB.) */
typedef struct { int64_t* idx; Expr** keys; size_t cap; } PosPath;

/* Room for entry `at`; false when out of memory. */
static bool pos_path_reserve(PosPath* pp, size_t at) {
    if (at < pp->cap) return true;
    size_t ncap = pp->cap ? pp->cap * 2 : 16;
    while (ncap <= at) ncap *= 2;
    int64_t* ni = realloc(pp->idx, sizeof(int64_t) * ncap);
    if (!ni) return false;
    pp->idx = ni;
    Expr** nk = realloc(pp->keys, sizeof(Expr*) * ncap);
    if (!nk) return false;
    pp->keys = nk;
    pp->cap = ncap;
    return true;
}

static void do_position_at_level(Expr* e, int64_t current_level, int64_t min_l, int64_t max_l, bool heads, Expr* pattern, Expr*** results, size_t* count, size_t* cap, int64_t max_results, PosPath* pp, size_t path_len) {
    MTH_STACK_CHECK();   /* one C frame per level: the shared depth guard */
    if (max_results >= 0 && (int64_t)(*count) >= max_results) return;

    /* A LinkedList: element i is part {..., i}, as in the List; no head part. */
    if (e->type == EXPR_LINKEDLIST && !(min_l >= 0 && max_l >= 0 && current_level >= max_l)) {
        LinkedList* snap = ll_copy(e->data.llist);
        int64_t n = ll_length(snap);
        if (!pos_path_reserve(pp, path_len)) n = 0;
        for (int64_t i = 0; i < n; i++) {
            if (max_results >= 0 && (int64_t)(*count) >= max_results) break;
            pp->idx[path_len] = i + 1;
            pp->keys[path_len] = NULL;
            bool own;
            Expr* el = ll_elem_view(snap, i, &own);
            do_position_at_level(el, current_level + 1, min_l, max_l, heads, pattern, results, count, cap, max_results, pp, path_len + 1);
            ll_elem_done(el, own);
        }
        ll_release(snap);
    }

    /* No part below a non-negative max level can match: do not descend there
     * (Position[expr, p, {1}] on a 10^5-deep expr walked all of it). */
    bool below_max = min_l >= 0 && max_l >= 0 && current_level >= max_l;
    if (e->type == EXPR_FUNCTION && !pat_number_atom(e) && !below_max && pos_path_reserve(pp, path_len)) {
        bool assoc = assoc_is_wellformed(e);   /* parts = values, at Key[k] */

        if (heads) {
            pp->idx[path_len] = 0;
            pp->keys[path_len] = NULL;
            do_position_at_level(e->data.function.head, current_level + 1, min_l, max_l, heads, pattern, results, count, cap, max_results, pp, path_len + 1);
        }
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (max_results >= 0 && (int64_t)(*count) >= max_results) break;
            /* re-written each time: the subtree just visited wrote only the
             * entries past path_len, but a reserve there may have moved the
             * buffer, so index through pp, never a cached pointer */
            pp->idx[path_len] = (int64_t)i + 1;
            pp->keys[path_len] = assoc ? e->data.function.args[i]->data.function.args[0] : NULL;
            do_position_at_level(struct_part(e, i, assoc), current_level + 1, min_l, max_l, heads, pattern, results, count, cap, max_results, pp, path_len + 1);
        }
    }

    if (max_results >= 0 && (int64_t)(*count) >= max_results) return;
    if (min_l >= 0 && max_l >= 0 && current_level > max_l) return;

    bool match_level = in_level_spec(e, current_level, min_l, max_l, heads);

    if (match_level) {
        MatchEnv* env = env_new();
        if (match(e, pattern, env)) {
            // Add path to results
            Expr** path_exprs = malloc(sizeof(Expr*) * (path_len ? path_len : 1));
            for (size_t i = 0; i < path_len; i++) {
                if (pp->keys[i]) {
                    Expr* k = expr_copy(pp->keys[i]);
                    path_exprs[i] = expr_new_function(expr_new_symbol(SYM_Key), &k, 1);
                } else {
                    path_exprs[i] = expr_new_integer(pp->idx[i]);
                }
            }
            Expr* pos_expr = expr_new_function(expr_new_symbol(SYM_List), path_exprs, path_len);
            free(path_exprs);
            
            if (*count >= *cap) {
                *cap = (*cap == 0) ? 16 : (*cap * 2);
                *results = realloc(*results, sizeof(Expr*) * (*cap));
            }
            (*results)[(*count)++] = pos_expr;
        }
        env_free(env);
    }
}

Expr* builtin_position(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* A visible NDArray is an atom to the matcher; materialise it first.
     * See patterns_delist_visible. */
    { Expr* nd_ = patterns_delist_visible(res); if (nd_) return nd_; }
    size_t argc = res->data.function.arg_count;
    
    /* Position[pattern] is an inert operator form; Position[pattern][expr] is
     * applied through the opform table (src/opform.c) -- it used to become a
     * pure Function (audit Position#4). */
    if (argc < 2) return NULL;

    /* Position inside an association reports {Key[k], subpos...} for its
     * values (and {0} for its head, {} for itself) -- handled by the
     * association-aware walker, at any nesting depth (assoc_struct.h). */

    Expr* expr = res->data.function.args[0];
    Expr* pattern = res->data.function.args[1];

    int64_t min_l = 0, max_l = MTH_LEVEL_INF;
    bool heads = true;

    /* The shared level-spec parser (funcprog.h). */
    if (argc >= 3 && !pat_is_opt(res, 2) &&
        !mth_level_spec_parse(res->data.function.args[2], &min_l, &max_l)) {
        mth_level_spec_message(SYM_Position, res->data.function.args[2]);
        return NULL;
    }

    pat_heads_option(res, &heads);

    int64_t max_results = -1;
    if (argc >= 4) {
        Expr* n_expr = res->data.function.args[3];
        /* A non-negative integer or Infinity (an option there is not a
         * count); anything else is Position::innf and the call stays
         * unevaluated -- it used to be ignored (audit Position#2). */
        if (n_expr->type == EXPR_INTEGER && n_expr->data.integer >= 0) {
            max_results = n_expr->data.integer;
        } else if (!(n_expr->type == EXPR_SYMBOL && n_expr->data.symbol.name == SYM_Infinity)
                   && !pat_is_opt(res, 3)) {
            char* rs = expr_to_string(res);
            mth_message(SYM_Position, "innf",
                        "Non-negative integer or Infinity expected at position 4 in %s.",
                        rs ? rs : "");
            free(rs);
            return NULL;
        }
    }

    size_t count = 0;
    size_t cap = 16;
    Expr** results = malloc(sizeof(Expr*) * cap);

    PosPath pp = { NULL, NULL, 0 };
    do_position_at_level(expr, 0, min_l, max_l, heads, pattern, &results, &count, &cap, max_results, &pp, 0);
    free(pp.idx);
    free(pp.keys);

    Expr* list = expr_new_function(expr_new_symbol(SYM_List), results, count);
    free(results);
    return list;
}

static int64_t ll_descend(Expr* llx, int64_t level, int64_t min_l, int64_t max_l,
                          bool heads, Expr* pattern, bool first_only);

static int64_t ds_descend(Expr* x, int64_t level, int64_t min_l, int64_t max_l,
                          bool heads, Expr* pattern, bool first_only);

static void do_count_at_level(Expr* e, int64_t current_level, int64_t min_l, int64_t max_l, bool heads, Expr* pattern, size_t* count) {
    MTH_STACK_CHECK();   /* one C frame per level: the shared depth guard */
    if (ds_descender(e->type))
        *count += (size_t)ds_descender(e->type)(e, current_level + 1, min_l, max_l, heads, pattern, false);
    else if (ds_has_each(e->type))
        *count += (size_t)ds_descend(e, current_level + 1, min_l, max_l, heads, pattern, false);
    if (e->type == EXPR_FUNCTION && !pat_number_atom(e)
        && !(min_l >= 0 && max_l >= 0 && current_level >= max_l)) {   /* nothing below matches */
        if (heads) {
            do_count_at_level(e->data.function.head, current_level + 1, min_l, max_l, heads, pattern, count);
        }
        bool assoc = assoc_is_wellformed(e);   /* parts = values */
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            do_count_at_level(struct_part(e, i, assoc), current_level + 1, min_l, max_l, heads, pattern, count);
        }
    }

    if (min_l >= 0 && max_l >= 0 && current_level > max_l) return;

    bool match_level = in_level_spec(e, current_level, min_l, max_l, heads);

    if (match_level) {
        MatchEnv* env = env_new();
        if (match(e, pattern, env)) {
            (*count)++;
        }
        env_free(env);
    }
}

/* ------------------------------------------------------------------------
 * MemberQ / Count over a LinkedList, natively (docs/design/linkedlist.md §3.2).
 *
 * The list is level 0 -- an atom, with no head part to visit -- and each
 * element is level 1, below which the List path's own walk runs unchanged
 * (do_member_at_level / do_count_at_level), so every level spec, negative
 * levels and Heads -> True mean what they mean for the List.
 *
 * Elements are read in place. A boxed slot is lent to the matcher as a
 * borrowed pointer: no Expr is created and no List is built. A typed list
 * (machine Integers, Reals or Complexes only, all atoms at level 1) first
 * asks whether the pattern decides every element at once from the storage
 * kind -- _, _Integer, _Real, _Complex, a literal Integer -- and answers by
 * scanning raw int64 slots, or without reading them at all.
 * ---------------------------------------------------------------------- */

static bool do_member_at_level(Expr* e, int64_t current_level, int64_t min_l, int64_t max_l, bool heads, Expr* pattern);

/* Verdict of `pattern` on every element of a typed list of `kind`:
 * 1 all match, 0 none match, -1 undecided. *literal is set when the answer
 * is "the int64 slots equal *lit". */
static int ll_typed_verdict(LLKind kind, const Expr* pattern, bool* literal, int64_t* lit) {
    *literal = false;
    if (pattern->type == EXPR_INTEGER) {
        if (kind != LL_I64) return 0;           /* 5 never matches 5. or 5. + 0. I */
        *literal = true;
        *lit = pattern->data.integer;
        return -1;
    }
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_Blank) {
        if (pattern->data.function.arg_count == 0) return 1;
        const Expr* h = pattern->data.function.args[0];
        if (pattern->data.function.arg_count != 1 || h->type != EXPR_SYMBOL) return -1;
        const char* want = kind == LL_I64 ? SYM_Integer : kind == LL_REAL ? SYM_Real : SYM_Complex;
        return h->data.symbol.name == want ? 1 : 0;
    }
    return -1;
}

static void do_count_at_level(Expr* e, int64_t current_level, int64_t min_l, int64_t max_l, bool heads, Expr* pattern, size_t* count);

/* Matches among the elements of a LinkedList whose elements sit at
 * `level`; stops at the first when `first_only` (MemberQ). The level walkers
 * call this where a List would recurse into its arguments, so a LinkedList
 * at any depth -- the target itself or one nested inside a List or another
 * LinkedList -- is walked like a List. */
static int64_t ll_descend(Expr* llx, int64_t level, int64_t min_l, int64_t max_l,
                          bool heads, Expr* pattern, bool first_only) {
    LinkedList* ll = llx->data.llist;
    int64_t n = ll_length(ll), hits = 0;
    if (n == 0 || (min_l >= 0 && max_l >= 0 && level > max_l)) return 0;

    LLKind kind = ll_kind(ll);
    if (kind != LL_BOXED && !(heads && kind == LL_CPLX)) {
        /* Typed elements are atoms of depth 1 with nothing below them, so one
         * probe settles whether the spec includes their level at all. */
        Expr* probe = ll_get(ll, 0);
        bool in = in_level_spec(probe, level, min_l, max_l, heads);
        expr_free(probe);
        if (!in) return 0;
        bool literal;
        int64_t lit = 0;
        int v = ll_typed_verdict(kind, pattern, &literal, &lit);
        if (v == 1) return first_only ? 1 : n;
        if (v == 0) return 0;
        if (literal) {
            for (int64_t i = 0; i < n; ) {
                const void* p;
                int dir;
                int64_t k = ll_span_at(ll, i, &p, &dir);
                const int64_t* d = (const int64_t*)p;
                for (int64_t t = 0; t < k; t++) {
                    if (d[dir > 0 ? t : -t] == lit) {
                        hits++;
                        if (first_only) return hits;
                    }
                }
                i += k;
            }
            return hits;
        }
    }

    for (int64_t i = 0; i < n; i++) {
        /* Boxed: lend the slot itself. Typed: one machine-number node. */
        Expr* owned = kind == LL_BOXED ? NULL : ll_get(ll, i);
        Expr* e = owned ? owned : (Expr*)ll_peek_boxed(ll, i);
        if (first_only) {
            if (do_member_at_level(e, level, min_l, max_l, heads, pattern)) hits = 1;
        } else {
            size_t c = 0;
            do_count_at_level(e, level, min_l, max_l, heads, pattern, &c);
            hits += (int64_t)c;
        }
        if (owned) expr_free(owned);
        if (hits && first_only) return hits;
    }
    return hits;
}

/* Matches among the elements of any payload sequence with an each slot (the
 * generic form of ll_descend, which keeps its typed-slot fast paths): the
 * elements sit at `level`; stops at the first when `first_only` (MemberQ). */
struct DescCtx { int64_t level, min_l, max_l, hits; bool heads, first_only; Expr* pattern; };
static bool desc_fn(Expr* el, void* ud) {
    struct DescCtx* c = (struct DescCtx*)ud;
    if (c->first_only) {
        if (do_member_at_level(el, c->level, c->min_l, c->max_l, c->heads, c->pattern)) { c->hits = 1; return false; }
    } else {
        size_t n = 0;
        do_count_at_level(el, c->level, c->min_l, c->max_l, c->heads, c->pattern, &n);
        c->hits += (int64_t)n;
    }
    return true;
}
static int64_t ds_descend(Expr* x, int64_t level, int64_t min_l, int64_t max_l,
                          bool heads, Expr* pattern, bool first_only) {
    const DsOps* o = ds_ops(x->type);
    if (o->length(x) == 0 || (min_l >= 0 && max_l >= 0 && level > max_l)) return 0;
    struct DescCtx c = { level, min_l, max_l, 0, heads, first_only, pattern };
    ds_each(x, desc_fn, &c);
    return c.hits;
}

/* The LinkedList row's descend slot (keeps the typed-slot fast paths). */
int64_t ll_descend_expr(Expr* x, int64_t level, int64_t min_l, int64_t max_l,
                        bool heads, Expr* pattern, bool first_only) {
    return ll_descend(x, level, min_l, max_l, heads, pattern, first_only);
}

Expr* funcprog_count_pred(const Expr* test, const Expr* v);   /* funcprog.c */

Expr* builtin_count(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* Count[v, _?test] over machine Reals (packed: Count is on pack.c's
     * AWARE list): the compiled predicate on the buffer.  Before the
     * materialisation below, which every other form still takes. */
    if (res->data.function.arg_count == 2) {
        const Expr* pattern = res->data.function.args[1];
        if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL
            && pattern->data.function.head->data.symbol.name == SYM_PatternTest
            && pattern->data.function.arg_count == 2
            && pattern->data.function.args[0]->type == EXPR_FUNCTION
            && pattern->data.function.args[0]->data.function.head->type == EXPR_SYMBOL
            && pattern->data.function.args[0]->data.function.head->data.symbol.name == SYM_Blank
            && pattern->data.function.args[0]->data.function.arg_count == 0) {
            Expr* fast = funcprog_count_pred(pattern->data.function.args[1], res->data.function.args[0]);
            if (fast) return fast;
        }
    }
    /* A visible NDArray is an atom to the matcher; materialise it first.
     * See patterns_delist_visible. */
    { Expr* nd_ = patterns_delist_visible(res); if (nd_) return nd_; }
    size_t argc = res->data.function.arg_count;
    
    if (argc == 1) {
        Expr* slot_args[1] = { expr_new_integer(1) };
        Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot), slot_args, 1);
        Expr* inner_args[2] = { slot, expr_copy(res->data.function.args[0]) };
        Expr* inner_count = expr_new_function(expr_new_symbol(SYM_Count), inner_args, 2);
        Expr* func_args[1] = { inner_count };
        return expr_new_function(expr_new_symbol(SYM_Function), func_args, 1);
    }

    /* Count[assoc, patt] counts matching values (Count[Values[assoc], patt]). */
    if (argc == 2 && assoc_is_wellformed(res->data.function.args[0])) {
        Expr* r = assoc_apply_over_values(res); if (r) return r;
    }

    if (argc < 2) return NULL;

    Expr* expr = res->data.function.args[0];
    Expr* pattern = res->data.function.args[1];

    int64_t min_l, max_l;
    bool heads, lvl_ok;
    pat_level_args(res, &min_l, &max_l, &heads, &lvl_ok);
    if (!lvl_ok) return NULL;

    size_t count = 0;
    do_count_at_level(expr, 0, min_l, max_l, heads, pattern, &count);

    return expr_new_integer(count);
}


/* An atomic MemberQ form -- a number, string or symbol -- matches only an
 * expression identical to itself, so MemberQ compares instead of allocating
 * a binding environment and running the matcher per element (MemberQ[list, k]
 * over a 10^4 list, 10^4 times, cost ~20-50 ns per element).  Decided per call
 * from the form alone, O(1), with no state that an unwind could strand. */
static bool member_form_is_atom(const Expr* p) {
    switch (p->type) {
        case EXPR_INTEGER: case EXPR_REAL: case EXPR_BIGINT: case EXPR_STRING:
        case EXPR_SYMBOL:
#ifdef USE_MPFR
        case EXPR_MPFR:
#endif
            return true;
        default:
            return false;
    }
}

/* A compound form that, like an atom, can match only an expression identical
 * to itself: no pattern construct, no Flat or Orderless head (those match a
 * sub-sequence or a permutation) and no association, at any depth. */
static bool member_form_is_exact(const Expr* p) {
    if (member_form_is_atom(p)) return true;
    if (p->type != EXPR_FUNCTION) return false;
    const Expr* hd = p->data.function.head;
    if (hd->type == EXPR_SYMBOL) {
        const char* h = hd->data.symbol.name;
        if (h == SYM_Blank || h == SYM_BlankSequence || h == SYM_BlankNullSequence ||
            h == SYM_Pattern || h == SYM_Alternatives || h == SYM_Except ||
            h == SYM_PatternTest || h == SYM_Condition || h == SYM_Optional ||
            h == SYM_Repeated || h == SYM_RepeatedNull || SYM_IS_HOLDPATTERN(h) ||
            h == SYM_Verbatim || h == SYM_Longest || h == SYM_Shortest ||
            h == SYM_OptionsPattern || h == SYM_PatternSequence ||
            h == SYM_OrderlessPatternSequence || h == SYM_KeyValuePattern ||
            h == SYM_Association)
            return false;
        if (get_attributes(h) & (ATTR_FLAT | ATTR_ORDERLESS)) return false;
    } else if (!member_form_is_exact(hd)) {
        return false;
    }
    for (size_t i = 0; i < p->data.function.arg_count; i++)
        if (!member_form_is_exact(p->data.function.args[i])) return false;
    return true;
}

static bool do_member_at_level(Expr* e, int64_t current_level, int64_t min_l, int64_t max_l, bool heads, Expr* pattern) {
    if (min_l >= 0 && max_l >= 0 && current_level > max_l) return false;

    bool match_level = in_level_spec(e, current_level, min_l, max_l, heads);

    if (match_level) {
        if (member_form_is_atom(pattern)) {
            if (expr_eq(e, pattern)) return true;
        } else {
            MatchEnv* env = env_new();
            if (match(e, pattern, env)) {
                env_free(env);
                return true;
            }
            env_free(env);
        }
        /* With Heads -> True, a number's head counts at the number's own
         * level, as FreeQ sees it: MemberQ[f[1/2], Rational, {1}, Heads -> True]
         * is True. Its parts are never visible. */
        if (heads && pat_number_atom(e)) {
            MatchEnv* henv = env_new();
            bool hit = match(e->data.function.head, pattern, henv);
            env_free(henv);
            if (hit) return true;
        }
    }

    if (ds_descender(e->type))
        return ds_descender(e->type)(e, current_level + 1, min_l, max_l, heads, pattern, true) > 0;
    if (ds_has_each(e->type))
        return ds_descend(e, current_level + 1, min_l, max_l, heads, pattern, true) > 0;
    if (e->type == EXPR_FUNCTION && !pat_number_atom(e)) {
        if (heads) {
            if (do_member_at_level(e->data.function.head, current_level + 1, min_l, max_l, heads, pattern)) return true;
        }
        bool assoc = assoc_is_wellformed(e);   /* parts = values */
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (do_member_at_level(struct_part(e, i, assoc), current_level + 1, min_l, max_l, heads, pattern)) return true;
        }
    }
    return false;
}

/* An integer, string or symbol: a form that matches only itself. */
static bool memberq_atomic_literal(const Expr* p) {
    return p->type == EXPR_INTEGER || p->type == EXPR_BIGINT ||
           p->type == EXPR_STRING || p->type == EXPR_SYMBOL;
}

static Expr* memberq_core(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* A visible NDArray is an atom to the matcher; materialise it first.
     * See patterns_delist_visible. */
    { Expr* nd_ = patterns_delist_visible(res); if (nd_) return nd_; }
    size_t argc = res->data.function.arg_count;
    
    if (argc == 1) {
        Expr* slot_args[1] = { expr_new_integer(1) };
        Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot), slot_args, 1);
        Expr* inner_args[2] = { slot, expr_copy(res->data.function.args[0]) };
        Expr* inner_memberq = expr_new_function(expr_new_symbol(SYM_MemberQ), inner_args, 2);
        Expr* func_args[1] = { inner_memberq };
        return expr_new_function(expr_new_symbol(SYM_Function), func_args, 1);
    }

    /* MemberQ[assoc, form] tests the association's values. */
    if (argc == 2 && assoc_is_wellformed(res->data.function.args[0])) {
        Expr* r = assoc_apply_over_values(res); if (r) return r;
    }

    if (argc < 2) return NULL;

    Expr* expr = res->data.function.args[0];
    Expr* pattern = res->data.function.args[1];

    int64_t min_l, max_l;
    bool heads, lvl_ok;
    pat_level_args(res, &min_l, &max_l, &heads, &lvl_ok);
    if (!lvl_ok) return NULL;

    /* The common call, MemberQ[list, form] with an exact form: one pass of
     * comparisons over the elements (the form's shape is checked once here,
     * not per element). */
    if (min_l == 1 && max_l == 1 && !heads && head_is(expr, SYM_List) &&
        member_form_is_exact(pattern)) {
        for (size_t i = 0; i < expr->data.function.arg_count; i++)
            if (expr_eq(expr->data.function.args[i], pattern)) return expr_new_symbol(SYM_True);
        return expr_new_symbol(SYM_False);
    }

    /* Level {1} with an atomic literal form: it matches an element exactly
     * when the two are identical, so the scan compares instead of allocating
     * a match environment per element (3.6x on a 10^4-element List). */
    if (min_l == 1 && max_l == 1 && !heads && memberq_atomic_literal(pattern) &&
        expr->type == EXPR_FUNCTION && !pat_number_atom(expr) &&
        !assoc_is_wellformed(expr)) {
        for (size_t i = 0; i < expr->data.function.arg_count; i++)
            if (expr_eq(expr->data.function.args[i], pattern))
                return expr_new_symbol(SYM_True);
        return expr_new_symbol(SYM_False);
    }
    bool hit = do_member_at_level(expr, 0, min_l, max_l, heads, pattern);
    return expr_new_symbol(hit ? SYM_True : SYM_False);
}

/* MemberQ is on pack.c's AWARE (and INT64_OK) list, so a packed argument
 * reaches it unmaterialised.  MemberQ[buffer, k] with an atomic literal k at
 * the default level reads the machine words: an Integer k matches an equal
 * int64 element, and nothing else matches an element of an int64 or float64
 * buffer (a Real never matches an exact or symbolic atom).  MemberQ[Range[10^4],
 * k] for 10^4 values of k took 5 s, nearly all of it the gate boxing the
 * buffer.  Every other call materialises its packed arguments here -- the
 * matcher walks args[] -- and runs the general path. */
Expr* builtin_memberq(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    const Expr* a0 = argc >= 1 ? res->data.function.args[0] : NULL;
    const Expr* pat = argc == 2 ? res->data.function.args[1] : NULL;
    /* The same scan answers a visible NDArray (which the general path would
     * materialise to the identical List) -- the form Compile[]'s delegate
     * hands over (compile_ndtables.c, ND_REDS). */
    if (pat && is_ndarray(a0) && memberq_atomic_literal(pat) &&
        a0->data.ndarray.rank == 1 &&
        (a0->data.ndarray.dtype == NDT_INT64 || a0->data.ndarray.dtype == NDT_FLOAT64)) {
        if (a0->data.ndarray.dtype == NDT_INT64 && pat->type == EXPR_INTEGER) {
            const int64_t* buf = (const int64_t*)a0->data.ndarray.data;
            int64_t v = pat->data.integer, n = a0->data.ndarray.dims[0];
            for (int64_t i = 0; i < n; i++)
                if (buf[i] == v) return expr_new_symbol(SYM_True);
        }
        return expr_new_symbol(SYM_False);
    }
    bool packed = false;
    for (size_t i = 0; i < argc && !packed; i++) packed = is_packed_list(res->data.function.args[i]);
    if (!packed) return memberq_core(res);
    Expr** args = malloc(sizeof(Expr*) * argc);
    if (!args) return NULL;
    for (size_t i = 0; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        args[i] = is_packed_list(a) ? ndarray_to_nested_list(a) : expr_copy(a);
    }
    Expr* m = expr_new_function(expr_copy(res->data.function.head), args, argc);
    free(args);
    Expr* r = memberq_core(m);
    expr_free(m);
    return r;
}

void patterns_init(void) {
    symtab_add_builtin("Cases", builtin_cases);
    symtab_get_def("Cases")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("FirstCase", builtin_first_case);
    /* HoldRest: the default is evaluated only when nothing matches (audit
     * FirstCase#1); the pattern is evaluated by the Cases call built below. */
    symtab_get_def("FirstCase")->attributes |= ATTR_HOLDREST | ATTR_PROTECTED;
    symtab_set_docstring("FirstCase",
        "FirstCase[expr, patt]\n\tGives the first element of expr matching patt,\n"
        "\tor Missing[\"NotFound\"]. FirstCase[expr, patt, default] uses default.\n"
        "\tOver an association, matches values and returns the first match.");
    symtab_add_builtin("DeleteCases", builtin_delete_cases);
    symtab_get_def("DeleteCases")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("DeleteMissing", builtin_delete_missing);
    symtab_get_def("DeleteMissing")->attributes |= ATTR_PROTECTED;
    /* KeyValuePattern is an inert pattern head (handled by the matcher, no
     * builtin); mark it Protected and give it a docstring. */
    symtab_get_def("KeyValuePattern")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyValuePattern",
        "KeyValuePattern[{k1 -> p1, ...}]\n\tA pattern matching an association (or\n"
        "\tlist of rules) that contains keys matching k1, ... with values matching\n"
        "\tp1, .... Value patterns may bind (e.g. KeyValuePattern[{\"a\" -> v_}]).\n"
        "\tKeyValuePattern[k -> p] is the single-key form.");
    symtab_set_docstring("DeleteMissing",
        "DeleteMissing[expr]\n\tRemoves all Missing[...] elements (equivalent to\n"
        "\tDeleteCases[expr, _Missing]). Over an association, drops entries whose\n"
        "\tvalue is Missing[...].");
    symtab_add_builtin("Position", builtin_position);
    symtab_get_def("Position")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("FirstPosition", builtin_first_position);
    symtab_get_def("FirstPosition")->attributes |= ATTR_HOLDREST | ATTR_PROTECTED;
    symtab_add_builtin("Count", builtin_count);
    symtab_get_def("Count")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("MemberQ", builtin_memberq);
    symtab_get_def("MemberQ")->attributes |= ATTR_PROTECTED;
}