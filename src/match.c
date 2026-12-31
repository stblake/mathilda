#include "match.h"
#include "stack_guard.h"
#include "symsum.h"
#include "ds_ops.h"
#include "options.h"   /* optionvalue_inject_context: OptionValue in /; guards */
#include <gmp.h>
#include "part.h"
#include "modular.h"
#include "eval.h"
#include "print.h"
#include "symtab.h"
#include "attr.h"
#include "default_helper.h"
#include "sym_names.h"
#include "message.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <limits.h>

static bool pp_has_optional(Expr* q);   /* per-element property cache, below */

/* An option argument: Rule[name,val] / RuleDelayed[name,val] with a
 * symbol/string name. Used by OptionsPattern matching. */
static bool mo_is_option_rule(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return false;
    if (h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    const Expr* lhs = e->data.function.args[0];
    return lhs && (lhs->type == EXPR_SYMBOL || lhs->type == EXPR_STRING);
}
static bool mo_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Bounded free-list pool of MatchEnv objects. The DownValue dispatch path
 * (apply_down_values_def) allocates and frees one env per candidate rule, so a
 * recursive program like fib[n_]:=fib[n-1]+fib[n-2] churns millions of them.
 * env_new's three mallocs dominated that path; recycling the whole struct
 * INCLUDING its symbols/values arrays across matches makes reuse allocation-free
 * after warm-up. Single-threaded REPL, so a plain static free-list is safe and
 * reentrant (nested matches just draw more from the pool). Mirrors the bounded
 * Expr node pool in expr.c; pooled envs are program-lifetime "still reachable",
 * not leaked. env_free preserves its per-binding cleanup (the strdup'd keys and
 * the value refs are still released); only the arrays and the struct are kept. */
#define ENV_POOL_CAP 256
static MatchEnv* g_env_pool[ENV_POOL_CAP];
static size_t    g_env_pool_len = 0;

MatchEnv* env_new(void) {
    if (g_env_pool_len > 0) {
        MatchEnv* env = g_env_pool[--g_env_pool_len];
        env->count = 0;                 /* arrays + capacity retained */
        env->callback = NULL;
        env->callback_data = NULL;
        env->top_pattern = NULL;
        return env;
    }
    MatchEnv* env = malloc(sizeof(MatchEnv));
    env->count = 0;
    env->capacity = 8;
    env->callback = NULL;
    env->callback_data = NULL;
    env->top_pattern = NULL;
    env->symbols = malloc(sizeof(char*) * env->capacity);
    env->values = malloc(sizeof(Expr*) * env->capacity);
    return env;
}

/* KEY OWNERSHIP: env BORROWS the symbol-name pointer, it does not own it.
 * Every env_set / env_get caller passes an INTERNED name -- a symbol node's
 * name, or SYM_EnvOptionsPattern / SYM_EnvOptionsPatternHead for the
 * OptionsPattern bookkeeping -- which outlives any MatchEnv (per match
 * attempt). So the key is stored directly with no strdup, and env_free /
 * env_rollback never free it. That removes one malloc + one free per binding
 * (millions in recursive rewriting), on top of the struct pool above.
 * Comparison is by pointer alone. A strcmp fallback for string-literal keys
 * made every MISS -- the common case in replace_bindings, which looks up each
 * symbol of a right-hand side -- compare whole names, and FeynCalc's share a
 * 30-character context prefix (FeynCalc`SharedObjects`Private`x). A new
 * caller must intern its key (intern_symbol), never pass a literal. */
void env_free(MatchEnv* env) {
    if (!env) return;
    for (size_t i = 0; i < env->count; i++)
        expr_free(env->values[i]);            /* keys are borrowed -- never freed */
    env->count = 0;
    if (g_env_pool_len < ENV_POOL_CAP) {
        g_env_pool[g_env_pool_len++] = env;   /* recycle struct + arrays */
        return;
    }
    free(env->symbols);
    free(env->values);
    free(env);
}

void env_set(MatchEnv* env, const char* symbol, Expr* value) {
    for (size_t i = 0; i < env->count; i++) {
        if (env->symbols[i] == symbol) {
            expr_free(env->values[i]);
            env->values[i] = expr_copy(value);
            return;
        }
    }
    if (env->count >= env->capacity) {
        env->capacity *= 2;
        env->symbols = realloc(env->symbols, sizeof(char*) * env->capacity);
        env->values = realloc(env->values, sizeof(Expr*) * env->capacity);
    }
    env->symbols[env->count] = (char*)symbol;   /* borrowed; see note above */
    env->values[env->count] = expr_copy(value);
    env->count++;
}

static void env_rollback(MatchEnv* env, size_t saved_count) {
    while (env->count > saved_count) {
        env->count--;
        expr_free(env->values[env->count]);   /* keys are borrowed -- never freed */
    }
}

Expr* env_get(MatchEnv* env, const char* symbol) {
    for (size_t i = 0; i < env->count; i++) {
        if (env->symbols[i] == symbol) {
            return env->values[i];
        }
    }
    return NULL;
}

static bool is_pattern(Expr* e, Expr** sym_out, Expr** pat_out) {
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        if (e->data.function.head->data.symbol.name == SYM_Pattern) {
            if (e->data.function.arg_count == 2) {
                if (sym_out) *sym_out = e->data.function.args[0];
                if (pat_out) *pat_out = e->data.function.args[1];
                return true;
            }
        }
    }
    return false;
}

static bool is_blank(Expr* e, Expr** head_out) {
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        if (e->data.function.head->data.symbol.name == SYM_Blank) {
            if (e->data.function.arg_count == 0) {
                if (head_out) *head_out = NULL;
                return true;
            } else if (e->data.function.arg_count == 1) {
                if (head_out) *head_out = e->data.function.args[0];
                return true;
            }
        }
    }
    return false;
}

static bool is_sequence_blank(Expr* e, Expr** head_out, int* min_len) {
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* head = e->data.function.head->data.symbol.name;
        if (head == SYM_BlankSequence) {
            if (min_len) *min_len = 1;
            if (head_out) *head_out = (e->data.function.arg_count == 1) ? e->data.function.args[0] : NULL;
            return true;
        }
        if (head == SYM_BlankNullSequence) {
            if (min_len) *min_len = 0;
            if (head_out) *head_out = (e->data.function.arg_count == 1) ? e->data.function.args[0] : NULL;
            return true;
        }
    }
    return false;
}

/* Read one repeat bound of a Repeated / RepeatedNull spec. A machine integer
 * is taken as is; a BigInt (necessarily huge -- normalised integers that fit
 * stay EXPR_INTEGER) or one beyond INT_MAX is as good as unbounded, since no
 * argument list can be that long, and becomes -1; `Infinity` is -1 when
 * `allow_inf`. Anything else -- a symbol, a negative count, a real -- is not
 * a valid bound and yields false. */
static bool repeat_bound(Expr* b, bool allow_inf, int* out) {
    if (b->type == EXPR_INTEGER) {
        if (b->data.integer < 0) return false;
        *out = (b->data.integer > INT_MAX) ? -1 : (int)b->data.integer;
        return true;
    }
    if (b->type == EXPR_BIGINT) {
        if (mpz_sgn(b->data.bigint) < 0) return false;
        *out = -1;
        return true;
    }
    if (allow_inf && b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_Infinity) {
        *out = -1;
        return true;
    }
    return false;
}

/* Repeated::range / Repeated::order for a malformed repeat spec, as WL. */
static void repeat_spec_message(Expr* e, bool order) {
    char* txt = expr_to_string(e);
    if (order)
        mth_message(e->data.function.head->data.symbol.name, "order",
                    "Range out of order in %s.", txt ? txt : "");
    else
        mth_message(e->data.function.head->data.symbol.name, "range",
                    "Range specification in integers (max or {min, max}) expected "
                    "at position 2 in %s.", txt ? txt : "");
    free(txt);
}

/* Recognise Repeated[p] / RepeatedNull[p] with an optional repeat spec:
 *   p..  / p...                    1.. / 0.. repeats (unbounded)
 *   Repeated[p, max]               min .. max   (min = 1, or 0 for RepeatedNull)
 *   Repeated[p, {n}]               exactly n
 *   Repeated[p, {min, max}]        min .. max   (max may be Infinity)
 * On success fills rep_pat / min_len / max_len (-1 = no upper bound). An
 * invalid spec (negative or symbolic count, min > max, wrong shape) returns
 * false: the expression is then not a repeat pattern at all and is matched
 * structurally, so it matches nothing -- it must never silently behave as an
 * unbounded repeat. With `warn` (the matcher's dispatch sites) the malformed
 * spec is reported as Repeated::range / Repeated::order, as in WL. */
static bool is_repeated_ex(Expr* e, Expr** rep_pat, int* min_len, int* max_len, bool warn) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* head = e->data.function.head->data.symbol.name;
    bool is_rep = (head == SYM_Repeated);
    bool is_rep_null = (head == SYM_RepeatedNull);
    if (!is_rep && !is_rep_null) return false;
    size_t argc = e->data.function.arg_count;
    if (argc < 1 || argc > 2) return false;

    int lo = is_rep ? 1 : 0;
    int hi = -1;   /* -1 means infinity */
    if (argc == 2) {
        Expr* spec = e->data.function.args[1];
        if (spec->type == EXPR_FUNCTION && spec->data.function.head->type == EXPR_SYMBOL
            && spec->data.function.head->data.symbol.name == SYM_List) {
            size_t sc = spec->data.function.arg_count;
            if (sc == 1) {
                if (!repeat_bound(spec->data.function.args[0], false, &lo)) goto bad_range;
                if (lo == -1) return false;   /* exactly 10^30 args: valid, unsatisfiable */
                hi = lo;
            } else if (sc == 2) {
                if (!repeat_bound(spec->data.function.args[0], false, &lo)) goto bad_range;
                if (lo == -1) return false;   /* likewise at least 10^30 */
                if (!repeat_bound(spec->data.function.args[1], true, &hi)) goto bad_range;
            } else {
                goto bad_range;
            }
        } else if (!repeat_bound(spec, true, &hi)) {
            goto bad_range;
        }
        if (hi != -1 && lo > hi) {
            if (warn) repeat_spec_message(e, true);
            return false;
        }
    }
    *rep_pat = e->data.function.args[0];
    *min_len = lo;
    *max_len = hi;
    return true;

bad_range:
    if (warn) repeat_spec_message(e, false);
    return false;
}

/* The cheap head test is_repeated_ex starts with, for the per-element hot
 * path of match_args_internal (no call for the common non-Repeated element). */
static inline bool pat_head_is_repeated(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_Repeated || h == SYM_RepeatedNull;
}

static bool is_repeated(Expr* e, Expr** rep_pat, int* min_len, int* max_len) {
    return is_repeated_ex(e, rep_pat, min_len, max_len, false);
}

/* True when pattern element `p` matches a *variable* number of subject
 * elements -- a BlankSequence (__) or BlankNullSequence (___), optionally
 * wrapped in Pattern[name, ...]. These are the elements whose Orderless
 * subset enumeration is exponential, so for an Orderless head they must be
 * matched only after the fixed-arity elements have pruned. */
static bool pat_is_variable_seq(Expr* p) {
    Expr* sym = NULL;
    Expr* inner = NULL;
    if (!is_pattern(p, &sym, &inner)) inner = p;
    Expr* h = NULL;
    int ml = 0;
    return is_sequence_blank(inner, &h, &ml);
}

/* True when pattern element `p` is (or wraps) an Optional -- x_. or
 * Optional[...]. x_. carries a *positional* default resolved via
 * get_default_value(pat_head, index, ...), so an Orderless pattern list that
 * contains one is reordered only when that default cannot depend on the
 * index (defaults_position_free). */
static bool pat_has_optional(Expr* p) {
    Expr* cur = p;
    while (cur && cur->type == EXPR_FUNCTION
           && cur->data.function.head
           && cur->data.function.head->type == EXPR_SYMBOL
           && cur->data.function.arg_count >= 1) {
        const char* h = cur->data.function.head->data.symbol.name;
        if (h == SYM_Optional) return true;
        if (h == SYM_Pattern && cur->data.function.arg_count == 2) {
            cur = cur->data.function.args[1];
        } else if (h == SYM_Shortest || h == SYM_Longest) {
            cur = cur->data.function.args[0];
        } else {
            break;
        }
    }
    return false;
}

/* pat_has_optional, restricted to an Optional WITHOUT its own default (x_.):
 * only that one reads get_default_value at its position.  x_:0 carries its
 * default, so moving it does not change what it binds. */
static bool pat_has_positional_optional(Expr* p) {
    Expr* cur = p;
    while (cur && cur->type == EXPR_FUNCTION && cur->data.function.head
           && cur->data.function.head->type == EXPR_SYMBOL
           && cur->data.function.arg_count >= 1) {
        const char* h = cur->data.function.head->data.symbol.name;
        if (h == SYM_Optional) return cur->data.function.arg_count == 1;
        if (h == SYM_Pattern && cur->data.function.arg_count == 2) cur = cur->data.function.args[1];
        else if (h == SYM_Shortest || h == SYM_Longest) cur = cur->data.function.args[0];
        else break;
    }
    return false;
}

/* True when `p` contains no pattern construct at any depth (heads included),
 * so it can only match an expression structurally equal to itself. */
static bool pat_is_literal(const Expr* p) {
    if (p->type != EXPR_FUNCTION) return true;
    const Expr* hd = p->data.function.head;
    if (hd->type == EXPR_SYMBOL) {
        const char* h = hd->data.symbol.name;
        if (h == SYM_Blank || h == SYM_BlankSequence || h == SYM_BlankNullSequence ||
            h == SYM_Pattern || h == SYM_Alternatives || h == SYM_Except ||
            h == SYM_PatternTest || h == SYM_Condition || h == SYM_Optional ||
            h == SYM_Repeated || h == SYM_RepeatedNull || SYM_IS_HOLDPATTERN(h) ||
            h == SYM_Verbatim || h == SYM_Longest || h == SYM_Shortest ||
            h == SYM_OptionsPattern || h == SYM_PatternSequence ||
            h == SYM_OrderlessPatternSequence || h == SYM_KeyValuePattern)
            return false;
    } else if (!pat_is_literal(hd)) {
        return false;
    }
    for (size_t i = 0; i < p->data.function.arg_count; i++)
        if (!pat_is_literal(p->data.function.args[i])) return false;
    return true;
}

/* True when `p` is `_`, `_h`, `x_` or `x_h`: in an ordered, non-Flat head it
 * takes exactly one argument and has a single way to match it. */
static bool pat_is_blank_single(const Expr* p) {
    if (p->type != EXPR_FUNCTION || p->data.function.head->type != EXPR_SYMBOL) return false;
    if (p->data.function.head->data.symbol.name == SYM_Pattern) {
        if (p->data.function.arg_count != 2 || p->data.function.args[0]->type != EXPR_SYMBOL)
            return false;
        p = p->data.function.args[1];
        if (p->type != EXPR_FUNCTION || p->data.function.head->type != EXPR_SYMBOL) return false;
    }
    return p->data.function.head->data.symbol.name == SYM_Blank && p->data.function.arg_count <= 1;
}

/* ------------------------------------------------------------------
 *  Span analysis for elements of an ordered Flat call pattern
 *  (Dot, **, And, Or, StringJoin, a user head with only Flat).
 *
 *  In a Flat head a non-sequence element normally absorbs a GROUP of 1..n
 *  operands (shortest first), so `ff[x_, y_]` against ff[a1..an] tries every
 *  split.  These predicates let the matcher -- and the rule-application
 *  leftover search (match_flat_leftover) -- skip splits that provably cannot
 *  succeed WITHOUT changing which split is found first:
 *
 *   - flat_elem_single_span: the element can only ever consume exactly ONE
 *     operand (a literal, or a call like op[j_] whose head is not the Flat
 *     head nor a pattern construct).  It is an "anchor": in an ordered head it
 *     sits at one known operand position.
 *   - flat_elem_screenable: an anchor whose standalone match (fresh, empty
 *     env) is a NECESSARY condition for its match under any earlier bindings.
 *     Pattern-variable reuse only adds equality constraints and a PatternTest
 *     sees only the element, so this holds unless the element contains a
 *     construct that is not monotone in the bindings: a Condition (its guard
 *     can read an earlier binding) or an Except (more bindings make its inner
 *     pattern STRICTER, i.e. the Except looser).
 *   - flat_elem_min_span: a lower bound on the operands an element consumes.
 * ------------------------------------------------------------------ */

/* True when pattern element `p` (an argument of a `flat_head` call pattern) can
 * only ever match exactly ONE operand -- never a group, never zero.  Mirrors
 * the matcher's own Flat-element span pruning in match_args_internal: a literal
 * atom, or a call whose head is neither `flat_head` nor a pattern construct.
 * Conservative: false when unsure.
 * PatternSequence / OrderlessPatternSequence are spliced or reordered by the
 * matcher rather than matched against one operand, so they are excluded. */
static bool flat_elem_single_span(Expr* p, const char* flat_head) {
    if (!p) return false;
    if (p->type == EXPR_FUNCTION && p->data.function.head &&
        p->data.function.head->type == EXPR_SYMBOL &&
        p->data.function.head->data.symbol.name == SYM_Pattern &&
        p->data.function.arg_count == 2)
        p = p->data.function.args[1];              /* name:inner -> inner */
    if (p->type != EXPR_FUNCTION) return true;     /* literal atom */
    Expr* hd = p->data.function.head;
    if (!hd || hd->type != EXPR_SYMBOL) return false;
    const char* h = hd->data.symbol.name;
    if (h == flat_head || h == SYM_Blank || h == SYM_BlankSequence ||
        h == SYM_BlankNullSequence || h == SYM_Pattern || SYM_IS_HOLDPATTERN(h) ||
        h == SYM_Alternatives || h == SYM_Condition || h == SYM_PatternTest ||
        h == SYM_Optional || h == SYM_Shortest || h == SYM_Longest ||
        h == SYM_Repeated || h == SYM_RepeatedNull || h == SYM_Except ||
        h == SYM_Verbatim || h == SYM_OptionsPattern ||
        h == SYM_PatternSequence || h == SYM_OrderlessPatternSequence)
        return false;
    return true;      /* OneIdentity never lets it take a group: see below */
}

/* Exported for the DownValue-order cover test (symtab.c pattern_subsumes),
 * which must reason with exactly the matcher's notion of a single-operand
 * Flat element and of an element that carries an Optional. */
bool match_flat_elem_single_span(const Expr* p, const char* flat_head) {
    return flat_elem_single_span((Expr*)p, flat_head);
}

bool match_pat_has_optional(const Expr* p) {
    return pat_has_optional((Expr*)p);
}

/* True when `p` contains (at any depth, heads included) a call whose head is
 * the symbol `h1` or `h2` (h2 may be NULL). */
static bool pat_contains_head(const Expr* p, const char* h1, const char* h2) {
    if (!p || p->type != EXPR_FUNCTION) return false;
    const Expr* hd = p->data.function.head;
    if (hd && hd->type == EXPR_SYMBOL &&
        (hd->data.symbol.name == h1 || (h2 && hd->data.symbol.name == h2)))
        return true;
    if (pat_contains_head(hd, h1, h2)) return true;
    for (size_t i = 0; i < p->data.function.arg_count; i++)
        if (pat_contains_head(p->data.function.args[i], h1, h2)) return true;
    return false;
}

/* Condition and Except: the constructs whose match is not monotone in the
 * earlier bindings. */
static bool pat_has_nonmonotone(const Expr* p) {
    return pat_contains_head(p, SYM_Condition, SYM_Except);
}

static bool flat_elem_screenable(Expr* p, const char* flat_head) {
    return flat_elem_single_span(p, flat_head) && !pat_has_nonmonotone(p);
}

/* An anchor that is a call op[...] (after its name) can only match a call
 * with head op -- unless op is OneIdentity or the pattern carries an Optional
 * default (x^n_., op[x_:d, y_] may match a non-op operand).  Returns op when
 * that head shortcut is sound, else NULL.  Computed once per anchor, not per
 * operand, since it costs an attribute lookup and a pattern walk. */
static const char* flat_anchor_head(Expr* anchor) {
    Expr* a = anchor;
    if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
        a->data.function.head->data.symbol.name == SYM_Pattern &&
        a->data.function.arg_count == 2)
        a = a->data.function.args[1];
    if (a->type != EXPR_FUNCTION || !a->data.function.head ||
        a->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = a->data.function.head->data.symbol.name;
    if ((get_attributes_def(symtab_node_def(a->data.function.head)) & ATTR_ONEIDENTITY) ||
        pat_contains_head(a, SYM_Optional, NULL))
        return NULL;
    return h;
}

/* Standalone (fresh-env) match of one operand against an anchor element, with
 * the head shortcut `fast_head` (from flat_anchor_head, or NULL) tried first. */
static bool flat_anchor_accepts(Expr* operand, Expr* anchor, const char* fast_head) {
    if (fast_head) {
        switch (operand->type) {
            case EXPR_INTEGER: case EXPR_BIGINT: case EXPR_REAL:
            case EXPR_SYMBOL:  case EXPR_STRING:
#ifdef USE_MPFR
            case EXPR_MPFR:
#endif
                return false;      /* an atom is never a fast_head[...] call */
            case EXPR_FUNCTION:
                if (!operand->data.function.head ||
                    operand->data.function.head->type != EXPR_SYMBOL ||
                    operand->data.function.head->data.symbol.name != fast_head)
                    return false;
                break;
            default:               /* packed arrays, associations, ...: ask match() */
                break;
        }
    }
    MatchEnv* probe = env_new();
    bool ok = match(operand, anchor, probe);
    env_free(probe);
    return ok;
}

/* Lower bound on the number of operands element `p` consumes in a Flat call:
 * 1 for an anchor, a (named / tested / guarded) Blank or BlankSequence; 0 for
 * anything else (BlankNullSequence, Optional, Repeated, PatternSequence, ...),
 * which is always a sound bound. */
static size_t flat_elem_min_span(Expr* p, const char* flat_head) {
    if (flat_elem_single_span(p, flat_head)) return 1;
    for (;;) {
        if (!p || p->type != EXPR_FUNCTION || !p->data.function.head ||
            p->data.function.head->type != EXPR_SYMBOL) return 0;
        const char* h = p->data.function.head->data.symbol.name;
        if (h == SYM_Pattern && p->data.function.arg_count == 2)
            p = p->data.function.args[1];
        else if ((h == SYM_PatternTest || h == SYM_Condition) &&
                 p->data.function.arg_count == 2)
            p = p->data.function.args[0];
        else
            return (h == SYM_Blank || h == SYM_BlankSequence) ? 1 : 0;
    }
}

/* Could the k-operand group  pat_head[subset[0..k)]  (k > 1) be SameQ to the
 * existing binding `existing`?  Exactly expr_eq(existing, <that group>) except
 * that it never builds the group, and it answers "maybe" (true) for a packed /
 * NDArray binding, which expr_eq compares by its own rules.  NULL (unbound)
 * is "maybe" too. */
static bool flat_group_may_equal(const Expr* existing, const Expr* pat_head,
                                 Expr** subset, size_t k) {
    if (!existing || existing->type == EXPR_NDARRAY) return true;
    if (existing->type != EXPR_FUNCTION) return false;   /* group is a call */
    if (existing->data.function.arg_count != k) return false;
    if (!expr_eq(existing->data.function.head, pat_head)) return false;
    for (size_t i = 0; i < k; i++)
        if (!expr_eq(existing->data.function.args[i], subset[i])) return false;
    return true;
}

/* Cap on the top-level pattern-element count for which the Orderless
 * constraint-reordering buffer is stack-allocated. Real patterns have a
 * handful of top-level elements; above this we skip the (purely
 * performance) reordering and match in source order. */
#define MATCH_REORDER_CAP 64

/* A continuation: "match exprs[0..n_exprs) against pats[0..n_pats) at the
 * level whose head is pat_head, then `condition`, then `parent`".  `kind`
 * (zero in every positional initialiser) selects three special frames used by
 * the deferred-alternatives order of match_args_internal (see the comment
 * "Enumeration order" there):
 *   PM_DEFER -- a DeferFrame: the level has slots whose internal alternatives
 *               were deferred; reaching it means every element of the level is
 *               assigned, so the deferred matches run now (oldest first), then
 *               the level's condition, then the level's real parent.
 *   PM_RUN   -- a RunFrame: "run deferred match idx of the chain, and so on".
 *   PM_CHECK -- a CheckFrame: a later slot of a level with deferrals has just
 *               matched; if it bound anything, probe the deferred chain with
 *               those bindings before going deeper. */
enum { PM_NORMAL = 0, PM_DEFER = 1, PM_RUN = 2, PM_CHECK = 3 };
typedef struct ParentMatch {
    Expr** exprs;
    size_t n_exprs;
    Expr** pats;
    size_t n_pats;
    Expr* condition;
    Expr* pat_head;
    size_t total_pats;
    struct ParentMatch* parent;
    unsigned char kind;
} ParentMatch;

/* One deferred slot of a level: element (or Flat group) `elem` is assigned to
 * slot pattern `pat`, whose match -- with all of its internal alternatives --
 * runs once the whole level is assigned.  pm.condition / pm.parent are the
 * level's guard and real continuation; `prev` is the previous deferral of the
 * same level (NULL for the first).  Lives on the C stack of the deferring
 * match_args_internal call, which outlives every use. */
typedef struct DeferFrame {
    ParentMatch pm;
    Expr* elem;
    Expr* pat;
    struct DeferFrame* prev;
} DeferFrame;

/* Continuation inside the deferred chain: run chain[idx..m), then (unless
 * `probe`) the level condition and parent.  A probe only asks whether the
 * chain has a consistent assignment at all, and stops at the first. */
typedef struct RunFrame {
    ParentMatch pm;
    DeferFrame** chain;
    size_t idx, m;
    Expr* condition;
    ParentMatch* parent;
    bool probe;
} RunFrame;

/* Continuation after a slot matched in place at a level that already has
 * deferrals: if the slot's match bound anything (env->count > mark), the
 * deferred chain must still have a consistent assignment with those bindings,
 * else the element is rejected here -- before the later slots search (and a
 * leftover-taker builds its group) for an assignment the deferred matches
 * would reject anyway.  `next` is the slot's real continuation. */
typedef struct CheckFrame {
    ParentMatch pm;
    DeferFrame* chain;
    size_t mark;
    ParentMatch* next;
} CheckFrame;

static bool match_internal(Expr* expr, Expr* pattern, MatchEnv* env, ParentMatch* parent);
/* Is `h` a OneIdentity symbol? Out of line so the recursive matcher's frame
 * does not grow (deep-nesting cases sit close to the C stack limit). */
static bool head_is_oneidentity(const Expr* h) {
    return h->type == EXPR_SYMBOL &&
           (get_attributes_def(symtab_node_def(h)) & ATTR_ONEIDENTITY);
}

static bool match_internal_impl(Expr* expr, Expr* pattern, MatchEnv* env, ParentMatch* parent);
static bool match_args_internal(Expr** exprs, size_t n_exprs, Expr** pats, size_t n_pats, MatchEnv* env, Expr* condition, Expr* pat_head, size_t total_pats, ParentMatch* parent);
/* Success continuation for rep_units_match: called once the units cover the
 * whole span; returning false makes the search try the next way to split it. */
typedef bool (*RepCont)(MatchEnv* env, void* data);
static bool rep_units_match(Expr** xs, size_t n, Expr** unit, size_t m,
                            int min_reps, int max_reps,
                            MatchEnv* env, Expr* pat_head,
                            RepCont k, void* kdata);
static bool rep_unit_split(Expr* rep_pat, Expr** slot, Expr*** unit, size_t* m);
static bool pat_is_single_elem(Expr* p);
static void pat_width(Expr* p, size_t* lo, size_t* hi);

/* C-stack-overflow guard for the mutually-recursive matcher.  match_internal
 * is the per-expression-level entry (the descent that overflows on deeply
 * nested subjects/patterns), so counting live depth here bounds the stack.
 * The bound is the SAME user-visible $RecursionLimit the evaluator honours, so
 * it is adjustable and WL-consistent rather than a hidden magic cap; exceeding
 * it degrades to a graceful non-match instead of a SIGSEGV.  Raising
 * $RecursionLimit far past the C-stack capacity can still overflow, exactly as
 * for the evaluator itself. */
static int match_recursion_depth = 0;
/* Registered with tc_register_unwind_counter (core.c): each timeout that unwound
 * out of a match left the depth raised by the frames it skipped, until matching
 * failed everywhere. */
int* match_recursion_depth_counter(void) { return &match_recursion_depth; }
static bool match_internal(Expr* expr, Expr* pattern, MatchEnv* env, ParentMatch* parent) {
    if (match_recursion_depth >= eval_get_recursion_limit()) return false;
    /* The stack can run out before the depth bound does (a raised
     * $RecursionLimit, or a match entered from an already-deep walker): then
     * the computation is abandoned with General::stack rather than answering
     * a silent non-match (stack_guard.h). */
    MTH_STACK_CHECK();
    match_recursion_depth++;
    bool r = match_internal_impl(expr, pattern, env, parent);
    match_recursion_depth--;
    return r;
}

/* Evaluate a Condition guard with the current bindings substituted.
 *
 * Mathematica parses nested `/;` right-associatively, so
 *   f[a, b] /; c1 /; c2
 * becomes
 *   Condition[f[a, b], Condition[c1, c2]]
 * with the guard being `Condition[c1, c2]`.  Mathilda's `Condition`
 * head has no evaluator rule that collapses `Condition[True, True]`
 * to `True` (it's primarily a pattern wrapper), so a naive "evaluate
 * and check `result == True`" gives False here.  We treat any chain
 * of Condition[...] guards as conjunction: every leaf must evaluate
 * to True.  Equivalent to substituting `And` for `Condition` at the
 * guard level, without changing the global Condition semantics. */
/* Recursively AND the leaves of a (possibly nested) Condition guard.
 *
 * `Condition` is HoldAll, so a nested guard like Condition[c1, c2] is NOT
 * reduced by the top-level evaluate() -- its arguments arrive unevaluated.
 * Each leaf that is neither literally True nor another Condition must
 * therefore be evaluated on its own before we can judge it.  Recursion (vs a
 * fixed-size stack) means an arbitrarily deep `/;` chain is handled without a
 * magic cap. */
static bool guard_all_true(Expr* g) {
    if (!g) return false;
    if (g->type == EXPR_SYMBOL && g->data.symbol.name == SYM_True) return true;
    if (g->type == EXPR_FUNCTION && g->data.function.head
        && g->data.function.head->type == EXPR_SYMBOL
        && g->data.function.head->data.symbol.name == SYM_Condition
        && g->data.function.arg_count == 2) {
        return guard_all_true(g->data.function.args[0])
            && guard_all_true(g->data.function.args[1]);
    }
    /* evaluate() borrows its argument (it copies internally), so the temporary
     * we hand it is ours to free -- keep it in a variable rather than inlining
     * expr_copy(g), which would orphan one node per non-True guard leaf. */
    Expr* gc = expr_copy(g);
    Expr* leaf = eval_callback(gc);
    expr_free(gc);
    bool t = leaf && leaf->type == EXPR_SYMBOL && leaf->data.symbol.name == SYM_True;
    if (leaf) expr_free(leaf);
    return t;
}

/* Head of the definition whose rule is being matched (see match_set_rule_head),
 * so a `/;` guard can resolve OptionValue like the rule's RHS does. */
static const char* g_guard_rule_head = NULL;

const char* match_get_rule_head(void) { return g_guard_rule_head; }

const char* match_set_rule_head(const char* head) {
    const char* prev = g_guard_rule_head;
    g_guard_rule_head = head;
    return prev;
}

static bool eval_guard_true(Expr* guard, MatchEnv* env) {
    Expr* expanded = replace_bindings(guard, env);
    /* A guard of a rule whose LHS carries OptionsPattern[] sees OptionValue
     * exactly as the RHS does: `f[x_, OptionsPattern[]] := x /; OptionValue[o] == 1`
     * stores the condition in the pattern, so it is evaluated here, before
     * the RHS is ever built. */
    Expr* opts = g_guard_rule_head ? env_get(env, SYM_EnvOptionsPattern) : NULL;
    if (opts) {
        const char* head = g_guard_rule_head;
        Expr* oh = env_get(env, SYM_EnvOptionsPatternHead);
        if (oh && oh->type == EXPR_SYMBOL) head = oh->data.symbol.name;
        Expr* resolved = optionvalue_inject_context(expanded, head, opts);
        expr_free(expanded);
        expanded = resolved;
    }
    Expr* result = eval_callback(expanded);
    expr_free(expanded);
    if (!result) return false;
    bool ok = guard_all_true(result);
    expr_free(result);
    return ok;
}

/* Evaluate the guard chain of a Condition-wrapped SEQUENCE pattern element such
 * as `block___ /; c1 /; c2`, i.e. Condition[Condition[base, c1], c2] where the
 * innermost `base` is the (possibly named) sequence blank / Repeated -- NOT a
 * guard.  eval_guard_true cannot be handed the whole node (its guard_all_true
 * would try to evaluate `base` as a boolean leaf and fail); instead we descend
 * args[0] to skip the base and evaluate only the args[1] guards.  Mathematica's
 * `p /; c1 /; c2` checks the inner guard first, so we recurse before evaluating
 * this layer's guard, short-circuiting on the first failure (this is what makes
 * `block___ /; Length[{block}] > 0 /; Total[{block}] == k` test the cheap length
 * guard before the sum).  Bindings for the sequence variable must already be in
 * `env`.  Returns true once the base (a non-Condition) is reached. */
static bool eval_seq_conditions(Expr* p, MatchEnv* env) {
    if (p && p->type == EXPR_FUNCTION && p->data.function.head
        && p->data.function.head->type == EXPR_SYMBOL
        && p->data.function.head->data.symbol.name == SYM_Condition
        && p->data.function.arg_count == 2) {
        return eval_seq_conditions(p->data.function.args[0], env)   /* inner /; first */
            && eval_guard_true(p->data.function.args[1], env);
    }
    return true;   /* reached the base pattern: no guards left */
}

#include "part.h" // for expr_head

/* Head-typed Blank check: does `expr` have head `b_head`?  b_head == NULL is a
 * plain Blank[] and matches anything.  Covers every atom type -- Integer and
 * BigInt both report Integer, Real and MPFR both report Real, plus Symbol and
 * String -- and the Rational/Complex "structured atoms", which are EXPR_FUNCTION
 * nodes with a Rational/Complex head (is_atom() returns true for them, which is
 * why the old get_expr_head_borrowed()-based check missed `_Rational`/`_Complex`
 * entirely). */
static bool blank_head_matches(Expr* expr, Expr* b_head) {
    if (!b_head) return true;
    if (!expr) return false;
    if (expr->type == EXPR_FUNCTION && expr->data.function.head) {
        return expr_eq(expr->data.function.head, b_head);
    }
    if (b_head->type != EXPR_SYMBOL) return false;
    const char* hn = b_head->data.symbol.name;
    switch (expr->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:  return hn == SYM_Integer;
        case EXPR_REAL:    return hn == SYM_Real;
#ifdef USE_MPFR
        case EXPR_MPFR:    return hn == SYM_Real;
#endif
        case EXPR_SYMBOL:  return hn == SYM_Symbol;
        case EXPR_STRING:  return hn == SYM_String;
        case EXPR_COMPILED: return hn == SYM_CompiledFunction;
        default: {
            /* a registered payload kind answers for its own head (SparseArray,
             * LinkedList, ...); the packed-array row provides no head_is, which is
             * the old `default: return false` for that kind */
            const DsOps* ops = ds_ops(expr->type);
            return ops && ops->head_is && ops->head_is(expr, hn);
        }
    }
}

/* PatternTest predicate: is test_func[elem] === True?  Shared by the
 * single-element PatternTest handler and the __?test / ___?test per-element
 * sequence check. */
static bool apply_pattern_test(Expr* elem, Expr* test_func) {
    Expr* call_args[1] = { expr_copy(elem) };
    Expr* test_call = expr_new_function(expr_copy(test_func), call_args, 1);
    Expr* result = eval_callback(test_call);
    expr_free(test_call);
    bool ok = result && result->type == EXPR_SYMBOL
              && result->data.symbol.name == SYM_True;
    if (result) expr_free(result);
    return ok;
}

static bool next_combination(int* comb, int n, int k) {
    if (k == 0) return false;
    int i = k - 1;
    while (i >= 0 && comb[i] == n - k + i) {
        i--;
    }
    if (i < 0) return false;
    comb[i]++;
    for (int j = i + 1; j < k; j++) {
        comb[j] = comb[j - 1] + 1;
    }
    return true;
}

/* Split `exprs` into the `comb`-selected `subset` and the `remainder`. `subset`
 * may be NULL: callers that only consume the remainder (an unnamed, untyped
 * sequence blank -- a plain `__`/`___` whose matched elements are never
 * inspected) pass NULL to skip the copy while the comb index still advances so
 * the remainder is partitioned correctly. */
static void extract_subset(Expr** exprs, size_t n_exprs, int* comb, int k, Expr** subset, Expr** remainder) {
    int c_idx = 0;
    int r_idx = 0;
    for (int i = 0; i < (int)n_exprs; i++) {
        if (c_idx < k && comb[c_idx] == i) {
            if (subset) subset[c_idx] = exprs[i];
            c_idx++;
        } else {
            remainder[r_idx++] = exprs[i];
        }
    }
}

// Call parent if exists, otherwise return true (or check top condition)

static ParentMatch top_level_sentinel = {0};

/* Bind every pattern name in `p` that the match left unbound to Sequence[].
 * A name can stay unbound only when it sits in an Alternatives branch that was
 * not taken (or under Except); it then stands for
 * nothing on the right-hand side: 1 /. (x_ | y_) :> {x, y} is {1}. Done once,
 * at the point a whole match is accepted -- not when the branch is chosen --
 * so a later occurrence can still bind the name: f[1, 2] /. f[x_ | y_, y_]
 * gives x -> 1, y -> 2. Only pattern positions are walked: Verbatim content
 * is literal data, and the test / condition / default operand of PatternTest,
 * Condition and Optional is an expression whose own patterns (a nested
 * MatchQ, say) belong to an inner scope. Runs only on success, so failed
 * attempts -- the DownValue hot path -- pay nothing. */
static void bind_leftover_names(Expr* p, MatchEnv* env) {
    if (p->type != EXPR_FUNCTION) return;
    Expr* h = p->data.function.head;
    size_t n = p->data.function.arg_count;
    if (h->type == EXPR_SYMBOL) {
        const char* hn = h->data.symbol.name;
        if (hn == SYM_Verbatim) return;
        if (hn == SYM_Pattern && n == 2 && p->data.function.args[0]->type == EXPR_SYMBOL) {
            const char* name = p->data.function.args[0]->data.symbol.name;
            if (!env_get(env, name)) {
                Expr* empty = expr_new_function(expr_new_symbol(SYM_Sequence), NULL, 0);
                env_set(env, name, empty);
                expr_free(empty);
            }
            bind_leftover_names(p->data.function.args[1], env);
            return;
        }
        if ((hn == SYM_PatternTest || hn == SYM_Condition || hn == SYM_Optional) && n >= 1) {
            bind_leftover_names(p->data.function.args[0], env);
            return;
        }
    } else {
        bind_leftover_names(h, env);
    }
    for (size_t i = 0; i < n; i++)
        bind_leftover_names(p->data.function.args[i], env);
}

static bool call_parent(MatchEnv* env, ParentMatch* parent);

/* Run deferred match chain[idx], with the rest of the chain (and then the
 * level's condition and parent) as its continuation, so a failure downstream
 * backtracks into that slot's other internal alternatives. */
static bool defer_step(MatchEnv* env, DeferFrame** chain, size_t idx, size_t m,
                       Expr* condition, ParentMatch* parent, bool probe) {
    if (idx == m) {
        if (probe) return true;
        if (condition && !eval_guard_true(condition, env)) return false;
        return call_parent(env, parent);
    }
    RunFrame rf;
    memset(&rf, 0, sizeof rf);
    rf.pm.kind = PM_RUN;
    rf.chain = chain; rf.idx = idx + 1; rf.m = m;
    rf.condition = condition; rf.parent = parent; rf.probe = probe;
    size_t saved = env->count;
    if (match_internal(chain[idx]->elem, chain[idx]->pat, env, &rf.pm)) return true;
    env_rollback(env, saved);
    return false;
}

/* Run every deferred match of the level whose newest deferral is `last`, in
 * slot order (oldest first).  The chain is short -- one entry per deferred
 * slot -- so it is gathered into a stack array, with a heap fallback. */
static bool defer_run_all(MatchEnv* env, DeferFrame* last, bool probe) {
    size_t m = 0;
    for (DeferFrame* f = last; f; f = f->prev) m++;
    DeferFrame* local[16];
    DeferFrame** chain = m <= 16 ? local : malloc(m * sizeof(DeferFrame*));
    size_t i = m;
    for (DeferFrame* f = last; f; f = f->prev) chain[--i] = f;
    bool r = defer_step(env, chain, 0, m, last->pm.condition, last->pm.parent, probe);
    if (chain != local) free(chain);
    return r;
}

static bool call_parent(MatchEnv* env, ParentMatch* parent) {
    if (parent && parent->kind != PM_NORMAL) {      /* deferred-alternatives frames */
        if (parent->kind == PM_DEFER)
            return defer_run_all(env, (DeferFrame*)parent, false);
        if (parent->kind == PM_CHECK) {
            CheckFrame* cf = (CheckFrame*)parent;
            if (env->count > cf->mark) {
                size_t s = env->count;
                bool ok = defer_run_all(env, cf->chain, true);
                env_rollback(env, s);
                if (!ok) return false;
            }
            return call_parent(env, cf->next);
        }
        RunFrame* rf = (RunFrame*)parent;
        return defer_step(env, rf->chain, rf->idx, rf->m, rf->condition, rf->parent, rf->probe);
    }
    if (parent == &top_level_sentinel) {
        size_t saved = env->count;
        if (env->top_pattern) bind_leftover_names(env->top_pattern, env);
        if (env->callback) {
            if (env->callback(env, env->callback_data)) return true;
            env_rollback(env, saved);
            return false;
        }
        return true;
    }
    if (parent) {
        return match_args_internal(parent->exprs, parent->n_exprs, parent->pats, parent->n_pats, env, parent->condition, parent->pat_head, parent->total_pats, parent->parent);
    }
    return true;
}

/* RepCont adapter: continue with the enclosing match. */
static bool rep_cont_parent(MatchEnv* env, void* data) {
    return call_parent(env, (ParentMatch*)data);
}

/* True iff `e` is a two-argument Rule/RuleDelayed. */
static bool kvp_is_rule2(Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           (e->data.function.head->data.symbol.name == SYM_Rule ||
            e->data.function.head->data.symbol.name == SYM_RuleDelayed) &&
           e->data.function.arg_count == 2;
}

/* Backtracking matcher for KeyValuePattern requirements: assign requirement
 * `ri` to some entry of `subj` whose key matches ki and value matches pi, then
 * recurse to the next requirement; on failure, undo the bindings and try
 * another entry. When all requirements are satisfied (ri == nreq), call_parent
 * finalizes — and if that fails, the search backtracks to try other
 * assignments. This makes e.g. KeyValuePattern[{k_ -> _, _ -> k_}] solvable. */
static bool kvp_match_reqs(Expr** reqs, size_t nreq, size_t ri, Expr* subj,
                           MatchEnv* env, ParentMatch* parent) {
    if (ri == nreq) return call_parent(env, parent);
    Expr* rule = reqs[ri];
    if (!kvp_is_rule2(rule)) {
        /* An element pattern that is not itself a rule -- _Rule, an
         * Alternatives of rules, a rule under a Condition -- is matched
         * against each whole entry (audit KeyValuePattern#1). */
        for (size_t i = 0; i < subj->data.function.arg_count; i++) {
            Expr* entry = subj->data.function.args[i];
            if (!kvp_is_rule2(entry)) continue;
            size_t es = env->count;
            if (match_internal(entry, rule, env, NULL) &&
                kvp_match_reqs(reqs, nreq, ri + 1, subj, env, parent))
                return true;
            env_rollback(env, es);
        }
        return false;
    }
    Expr* kpat = rule->data.function.args[0];
    Expr* vpat = rule->data.function.args[1];
    for (size_t i = 0; i < subj->data.function.arg_count; i++) {
        Expr* entry = subj->data.function.args[i];
        if (!kvp_is_rule2(entry)) continue;
        size_t es = env->count;
        if (match_internal(entry->data.function.args[0], kpat, env, NULL) &&
            match_internal(entry->data.function.args[1], vpat, env, NULL) &&
            kvp_match_reqs(reqs, nreq, ri + 1, subj, env, parent)) {
            return true;
        }
        env_rollback(env, es);
    }
    return false;
}

/* If `e` is an OrderlessPatternSequence[...] (optionally wrapped in a
 * Pattern[name, ...]), return the OPS node and set *bind_out to the binding
 * name symbol (or NULL). Otherwise return NULL. */
/* The OrderlessPatternSequence a pattern element is, through an optional
 * name and any Condition layers (x:OPS[..], OPS[..] /; c, x:(OPS[..] /; c),
 * (x:OPS[..]) /; c), or NULL.  *bind_out gets the name and *cond_out (when
 * non-NULL) the outermost Condition, whose guards are checked once the run is
 * bound -- a Condition around an OPS used to bypass the run matcher and never
 * match (audit OrderlessPatternSequence#1). */
static bool ops_is_pattern(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Pattern
        && e->data.function.arg_count == 2;
}
static bool ops_is_condition(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Condition
        && e->data.function.arg_count == 2;
}
static Expr* ops_unwrap_c(Expr* e, Expr** bind_out, Expr** cond_out) {
    *bind_out = NULL;
    if (cond_out) *cond_out = NULL;
    Expr* cur = e;
    if (ops_is_pattern(cur)) { *bind_out = cur->data.function.args[0]; cur = cur->data.function.args[1]; }
    if (ops_is_condition(cur)) {
        Expr* outer = cur;
        while (ops_is_condition(cur)) cur = cur->data.function.args[0];
        if (!*bind_out && ops_is_pattern(cur)) {
            *bind_out = cur->data.function.args[0];
            cur = cur->data.function.args[1];
        }
        if (!cond_out) { *bind_out = NULL; return NULL; }   /* caller cannot guard */
        *cond_out = outer;
    }
    if (cur && cur->type == EXPR_FUNCTION && cur->data.function.head
        && cur->data.function.head->type == EXPR_SYMBOL
        && cur->data.function.head->data.symbol.name == SYM_OrderlessPatternSequence) {
        return cur;
    }
    *bind_out = NULL;
    if (cond_out) *cond_out = NULL;
    return NULL;
}
static Expr* ops_unwrap(Expr* e, Expr** bind_out) {
    Expr* c = NULL;
    return ops_unwrap_c(e, bind_out, &c);
}

/* Assign the elements qs[qi..nq) of an OrderlessPatternSequence to the
 * still-unused elements of `run` (the contiguous block of arguments the OPS
 * occupies), in any order. A single-element pattern takes one element; a
 * literal one (no pattern construct) takes only the FIRST equal element, as
 * every equal choice leaves the same state; a variable-width one (x__, x___,
 * p..) takes an order-preserving subset, and the last pattern takes whatever
 * is left. Once every pattern is placed and the whole run consumed, the OPS
 * name (if any) binds the run in its ORIGINAL order and matching continues
 * with the arguments after the run against pats[1..]. */
static bool ops_assign(Expr** run, size_t L, bool* used,
                       Expr** qs, size_t qi, size_t nq,
                       Expr** tail, size_t n_tail,
                       Expr** pats, size_t n_pats, MatchEnv* env,
                       Expr* condition, Expr* pat_head, size_t total_pats,
                       ParentMatch* parent, Expr* bind_sym, Expr* seq_cond) {
    if (qi == nq) {
        for (size_t i = 0; i < L; i++) if (!used[i]) return false;
        size_t saved = env->count;
        if (bind_sym && bind_sym->type == EXPR_SYMBOL) {
            Expr* seqv = expr_new_function(expr_new_symbol(SYM_Sequence), NULL, L);
            for (size_t i = 0; i < L; i++) seqv->data.function.args[i] = expr_copy(run[i]);
            Expr* existing = env_get(env, bind_sym->data.symbol.name);
            bool okbind = true;
            if (existing) okbind = expr_eq(seqv, existing);
            else env_set(env, bind_sym->data.symbol.name, seqv);
            expr_free(seqv);
            if (!okbind) return false;
        }
        if (seq_cond && !eval_seq_conditions(seq_cond, env)) {
            env_rollback(env, saved);
            return false;
        }
        if (match_args_internal(tail, n_tail, pats + 1, n_pats - 1, env,
                                condition, pat_head, total_pats, parent))
            return true;
        env_rollback(env, saved);
        return false;
    }
    Expr* q = qs[qi];
    if (pat_is_single_elem(q)) {
        bool lit = pat_is_literal(q);
        for (size_t p = 0; p < L; p++) {
            if (used[p]) continue;
            if (lit && !expr_eq(run[p], q)) continue;
            size_t saved = env->count;
            used[p] = true;
            if (match_internal(run[p], q, env, NULL)
                && ops_assign(run, L, used, qs, qi + 1, nq, tail, n_tail, pats, n_pats,
                              env, condition, pat_head, total_pats, parent, bind_sym, seq_cond))
                return true;
            used[p] = false;
            env_rollback(env, saved);
            if (lit) break;
        }
        return false;
    }
    /* Variable width: choose `w` of the free elements (kept in run order). */
    size_t free_n = 0;
    for (size_t i = 0; i < L; i++) if (!used[i]) free_n++;
    size_t lo, hi;
    pat_width(q, &lo, &hi);
    size_t wmin = lo, wmax = hi < free_n ? hi : free_n;
    if (qi + 1 == nq) { if (free_n < lo || free_n > hi) return false; wmin = wmax = free_n; }
    int* freeidx = malloc((free_n ? free_n : 1) * sizeof(int));
    size_t fw = 0;
    for (size_t i = 0; i < L; i++) if (!used[i]) freeidx[fw++] = (int)i;
    Expr** sub = malloc((free_n ? free_n : 1) * sizeof(Expr*));
    int* comb = malloc((free_n ? free_n : 1) * sizeof(int));
    bool r = false;
    for (size_t w = wmin; w <= wmax && !r; w++) {
        for (size_t i = 0; i < w; i++) comb[i] = (int)i;
        do {
            for (size_t i = 0; i < w; i++) sub[i] = run[freeidx[comb[i]]];
            size_t saved = env->count;
            if (match_args_internal(sub, w, &q, 1, env, NULL, pat_head, 1, NULL)) {
                for (size_t i = 0; i < w; i++) used[freeidx[comb[i]]] = true;
                r = ops_assign(run, L, used, qs, qi + 1, nq, tail, n_tail, pats, n_pats,
                               env, condition, pat_head, total_pats, parent, bind_sym, seq_cond);
                for (size_t i = 0; i < w; i++) used[freeidx[comb[i]]] = false;
            }
            if (r) break;
            env_rollback(env, saved);
        } while (next_combination(comb, (int)free_n, (int)w));
    }
    free(comb); free(sub); free(freeidx);
    return r;
}


/* Could the symbol name `h` (interned) head one of the pattern constructs
 * match_internal_impl dispatches on before it compares structure?  A 256-bit
 * Bloom filter over the constructs' interned name pointers: "no" is exact, so
 * a call on any other head (Plus, Power, f, ... -- most nodes of a pattern)
 * skips the construct tests; "maybe" runs them as before. */
static uint64_t g_construct_bloom[4];
static bool g_construct_bloom_ready = false;

static inline unsigned construct_bloom_bit(const char* h) {
    uint64_t a = (uint64_t)(uintptr_t)h;
    return (unsigned)(((a >> 4) * UINT64_C(0x9E3779B97F4A7C15)) >> 56);
}

static void construct_bloom_build(void) {
    const char* names[] = {
        SYM_HoldPattern, SYM_Literal, SYM_OptionsPattern, SYM_Verbatim, SYM_Longest,
        SYM_Shortest, SYM_Optional, SYM_KeyValuePattern, SYM_Except, SYM_Condition,
        SYM_Blank, SYM_BlankSequence, SYM_BlankNullSequence, SYM_Repeated,
        SYM_RepeatedNull, SYM_Pattern, SYM_Alternatives, SYM_PatternTest
    };
    size_t n = sizeof names / sizeof names[0];
    for (size_t i = 0; i < n; i++) if (!names[i]) return;   /* not interned yet */
    for (size_t i = 0; i < n; i++) {
        unsigned b = construct_bloom_bit(names[i]);
        g_construct_bloom[b >> 6] |= UINT64_C(1) << (b & 63);
    }
    g_construct_bloom_ready = true;
}

static inline bool head_maybe_construct(const char* h) {
    if (!g_construct_bloom_ready) {
        construct_bloom_build();
        if (!g_construct_bloom_ready) return true;
    }
    unsigned b = construct_bloom_bit(h);
    return (g_construct_bloom[b >> 6] >> (b & 63)) & 1;
}

static bool match_internal_impl(Expr* expr, Expr* pattern, MatchEnv* env, ParentMatch* parent) {
    if (!pattern) return false;
    if (!expr) return false;

    /* A call on a head that is not a pattern construct is compared
     * structurally: none of the construct cases below can apply. */
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL
        && !head_maybe_construct(pattern->data.function.head->data.symbol.name))
        goto structural;

    /* HoldPattern[p] is equivalent to p for matching purposes. The
     * HoldAll attribute on HoldPattern prevents the inner expression from
     * being evaluated when the rule LHS is formed, so patterns that would
     * otherwise simplify (e.g. _+_ becoming 2 Blank[]) are preserved. */
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        SYM_IS_HOLDPATTERN(pattern->data.function.head->data.symbol.name) &&
        pattern->data.function.arg_count == 1) {
        return match_internal(expr, pattern->data.function.args[0], env, parent);
    }

    /* OptionsPattern[...] against ONE expression (MatchQ[{}, OptionsPattern[]],
     * Cases[{.., {a -> 1}, ..}, OptionsPattern[]], o:OptionsPattern[] /. ...):
     * a one-argument sequence, so the argument-run branch decides -- a rule or
     * a list of rules nested to any depth, the empty list included -- and binds
     * the options for OptionValue exactly as in f[x_, OptionsPattern[]].  It
     * used to fall through to structural comparison and never match (issue
     * #146: MatchQ[{}, OptionsPattern[{}]] was False). */
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_OptionsPattern) {
        size_t saved_env_count = env->count;
        Expr* args[1] = { expr };
        Expr* pats[1] = { pattern };
        if (match_args_internal(args, 1, pats, 1, env, NULL, NULL, 1, parent)) return true;
        env_rollback(env, saved_env_count);
        return false;
    }

    /* Verbatim[p] matches expr iff expr is structurally identical to p, with p
     * taken LITERALLY -- its pattern constructs (Blank, Pattern, ...) are not
     * interpreted.  So Verbatim[x_] matches only the literal Pattern[x,Blank[]],
     * not an arbitrary expression. */
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_Verbatim &&
        pattern->data.function.arg_count == 1) {
        if (expr_eq(expr, pattern->data.function.args[0])) return call_parent(env, parent);
        return false;
    }

    /* Longest[p] / Shortest[p] at a non-sequence position are transparent: the
     * min/max preference only bites inside a sequence slot (handled by the
     * wrapper peeling in match_args_internal).  Unwrapping here lets a bare
     * top-level MatchQ[e, Longest[p]] / Shortest[p] work. */
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        (pattern->data.function.head->data.symbol.name == SYM_Longest ||
         pattern->data.function.head->data.symbol.name == SYM_Shortest) &&
        pattern->data.function.arg_count == 1) {
        return match_internal(expr, pattern->data.function.args[0], env, parent);
    }

    /* Optional[p] / Optional[p, d] in a single-expression position (the whole
     * subject, not an argument slot) has nothing to be absent from, so it
     * matches what p matches: MatchQ[2, x_:0] is True and
     * Cases[{1, a, 2}, _Integer:0] is {1, 2} (audit Optional#1; both matched
     * nothing).  Argument slots peel the Optional before reaching here. */
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_Optional &&
        (pattern->data.function.arg_count == 1 || pattern->data.function.arg_count == 2)) {
        return match_internal(expr, pattern->data.function.args[0], env, parent);
    }

    /* KeyValuePattern[{k1 -> p1, ...}] (or a single k -> p) matches an
     * association — or a list of rules — that contains, for each required
     * ki -> pi, an entry whose key matches ki and whose value matches pi.
     * Requirements are matched with backtracking (kvp_match_reqs), so a
     * consistent assignment is found whenever one exists even when requirements
     * share bound variables. An empty spec matches any association. This is a
     * new pattern head, so it cannot affect existing matching. */
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_KeyValuePattern &&
        pattern->data.function.arg_count == 1) {
        Expr* subj = expr;
        bool subj_ok = subj->type == EXPR_FUNCTION && subj->data.function.head->type == EXPR_SYMBOL &&
            (subj->data.function.head->data.symbol.name == SYM_Association ||
             subj->data.function.head->data.symbol.name == SYM_List);
        if (!subj_ok) return false;

        Expr* spec = pattern->data.function.args[0];
        Expr** reqs; size_t nreq;
        if (spec->type == EXPR_FUNCTION && spec->data.function.head->type == EXPR_SYMBOL &&
            spec->data.function.head->data.symbol.name == SYM_List) {
            reqs = spec->data.function.args; nreq = spec->data.function.arg_count;
        } else {
            reqs = &spec; nreq = 1;   /* a single rule */
        }

        size_t saved = env->count;
        if (kvp_match_reqs(reqs, nreq, 0, subj, env, parent)) return true;
        env_rollback(env, saved);
        return false;
    }

    // Handle Except
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_Except) {
        if (pattern->data.function.arg_count == 1) {
            size_t saved_env_count = env->count;
            if (match_internal(expr, pattern->data.function.args[0], env, NULL)) {
                env_rollback(env, saved_env_count);
                return false;
            }
            return call_parent(env, parent);
        }
        if (pattern->data.function.arg_count == 2) {
            size_t saved_env_count = env->count;
            if (!match_internal(expr, pattern->data.function.args[1], env, NULL)) {
                env_rollback(env, saved_env_count);
                return false;
            }
            size_t inner_saved = env->count;
            if (match_internal(expr, pattern->data.function.args[0], env, NULL)) {
                env_rollback(env, saved_env_count);
                return false;
            }
            env_rollback(env, inner_saved);
            return call_parent(env, parent);
        }
    }

    // Handle Condition
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_Condition) {
        if (pattern->data.function.arg_count != 2) return false;

        Expr* inner_pat = pattern->data.function.args[0];
        Expr* cond = pattern->data.function.args[1];

        /* The "structured" branch threads cond through match_args_internal
         * so the guard runs once all bindings are established. It only
         * applies when inner_pat is a literal-headed function call (so we
         * can route argument matching). When inner_pat is itself a
         * pattern wrapper -- a nested Condition/PatternTest/HoldPattern/
         * Verbatim guard OR a pattern object whose head only *looks* like
         * a function call (Pattern[x, Blank[]] for `x_`, Blank[], etc.) --
         * we MUST fall through to the simpler recursive path below, which
         * re-enters this handler for the inner wrapper. Without this gate,
         * e.g. `f[a_,b_] /; c1 /; c2` would try to structurally match
         * input's head against `Condition`, and `e_ /; cond` would match
         * input's head against `Pattern`, both wrong dispatches. */
        bool inner_is_wrapper = false;
        if (inner_pat->type == EXPR_FUNCTION && inner_pat->data.function.head
            && inner_pat->data.function.head->type == EXPR_SYMBOL) {
            const char* ih = inner_pat->data.function.head->data.symbol.name;
            if (ih == SYM_Condition || ih == SYM_PatternTest
                || SYM_IS_HOLDPATTERN(ih) || ih == SYM_Verbatim
                || ih == SYM_Pattern || ih == SYM_Blank
                || ih == SYM_BlankSequence || ih == SYM_BlankNullSequence
                || ih == SYM_Alternatives || ih == SYM_Optional
                || ih == SYM_Repeated || ih == SYM_RepeatedNull
                || ih == SYM_Shortest || ih == SYM_Longest
                || ih == SYM_Except || ih == SYM_KeyValuePattern
                || ih == SYM_OptionsPattern) {
                inner_is_wrapper = true;
            }
        }

        if (!inner_is_wrapper
            && inner_pat->type == EXPR_FUNCTION && expr->type == EXPR_FUNCTION) {
            size_t saved_env_count = env->count;
            /* The arguments (and the guard) are the head match's continuation:
             * a head with patterns of its own -- a SubValue LHS
             * R[n_, k_][i___, mm:(_Integer)..][a_List] /; cond -- must retry its
             * other assignments when the guard fails, not commit to the first. */
            ParentMatch args_frame = { expr->data.function.args, expr->data.function.arg_count,
                                       inner_pat->data.function.args, inner_pat->data.function.arg_count,
                                       cond, inner_pat->data.function.head,
                                       inner_pat->data.function.arg_count, parent, PM_NORMAL };
            if (match_internal(expr->data.function.head, inner_pat->data.function.head, env, &args_frame))
                return true;
            env_rollback(env, saved_env_count);
            /* A head that matched with no workable arguments is final, as is a
             * mismatch -- unless the inner head is OneIdentity (below). */
            bool head_ok = false;
            if (head_is_oneidentity(inner_pat->data.function.head)) {
                head_ok = match_internal(expr->data.function.head, inner_pat->data.function.head, env, NULL);
                env_rollback(env, saved_env_count);
            }
            if (head_ok) return false;
            /* A head mismatch is final -- unless the inner head is OneIdentity,
             * where f[p1, ..., pn] can still match a lone non-f subject through
             * an Optional's default (h[g] against Times[a_., h[b_]] as a -> 1).
             * That reading lives at the end of match_internal, which the
             * generic path below reaches with the guard as continuation. */
            if (!head_is_oneidentity(inner_pat->data.function.head)) return false;
        }

        /* The guard is the inner match's continuation (an empty argument level
         * carrying `cond`, then the parent), so a guard that fails backtracks into
         * the inner pattern's other assignments instead of ending the match. */
        size_t saved_env_count = env->count;
        ParentMatch guard_cont = { NULL, 0, NULL, 0, cond, NULL, 0, parent, PM_NORMAL };
        if (!match_internal(expr, inner_pat, env, &guard_cont)) {
            env_rollback(env, saved_env_count);
            return false;
        }
        return true;
    }

    Expr* b_head = NULL;
    if (is_blank(pattern, &b_head)) {
        if (blank_head_matches(expr, b_head)) return call_parent(env, parent);
        return false;
    }

    int min_len = 0;
    if (is_sequence_blank(pattern, &b_head, &min_len)) {
        if (min_len > 1) return false;
        if (blank_head_matches(expr, b_head)) return call_parent(env, parent);
        return false;
    }

    /* Top-level Repeated / RepeatedNull. A `p..` / `p...` pattern matches a
     * sequence; at the top level the single subject `expr` is a length-1
     * sequence, so it matches iff 1 is within the [min, max] repeat bounds and
     * `expr` matches the inner pattern. Without this, `MatchQ[a, a..]` was
     * False (should be True), and nested repeats routed through here --
     * `Repeated[RepeatedNull[a]]` checks each element with a top-level
     * `match_internal(elem, RepeatedNull[a])` -- also failed. */
    {
        Expr* rep_pat = NULL;
        int rmin = 0, rmax = -1;
        /* No warning here: a malformed spec inside a pattern list is
         * reported once at the sequence site, which then falls back to
         * matching it as a single element -- and so lands here again. */
        if (is_repeated(pattern, &rep_pat, &rmin, &rmax)) {
            size_t saved = env->count;
            Expr* slot = NULL; Expr** unit = NULL; size_t um = 0;
            if (rep_unit_split(rep_pat, &slot, &unit, &um)) {
                /* A variable-width body ((PatternSequence[...])..): the lone
                 * subject is a one-argument sequence for the units to cover. */
                if (rep_units_match(&expr, 1, unit, um, rmin, rmax, env, NULL,
                                    rep_cont_parent, parent)) return true;
                env_rollback(env, saved);
            } else if (rmin <= 1 && (rmax == -1 || rmax >= 1)) {
                if (match_internal(expr, rep_pat, env, NULL)) {
                    if (call_parent(env, parent)) return true;
                }
                env_rollback(env, saved);
            }
            return false;
        }
    }

    Expr* p_sym = NULL;
    Expr* p_pat = NULL;
    if (is_pattern(pattern, &p_sym, &p_pat)) {
        if (p_sym->type == EXPR_SYMBOL) {
            /* Bind (or check) the name FIRST, then match the inner pattern with
             * the real continuation. The name's value is `expr` whatever the
             * inner pattern binds, so binding early changes no result; but
             * matching the inner pattern with a NULL continuation (as this
             * once did) committed to its first assignment, so a parent that
             * failed could not backtrack into the others: ReplaceList[2 x,
             * p:x_.*y_ :> ...] found one of the three matches. */
            size_t saved_env_count = env->count;
            Expr* existing = env_get(env, p_sym->data.symbol.name);
            if (existing) {
                if (!expr_eq(expr, existing)) return false;
            } else {
                env_set(env, p_sym->data.symbol.name, expr);
            }
            if (match_internal(expr, p_pat, env, parent)) return true;
            env_rollback(env, saved_env_count);
            return false;
        }
    }

    // Handle Alternatives
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_Alternatives) {
        size_t saved_env_count = env->count;
        for (size_t i = 0; i < pattern->data.function.arg_count; i++) {
            if (match_internal(expr, pattern->data.function.args[i], env, parent)) return true;
            env_rollback(env, saved_env_count);
        }
        return false;
    }

    // Handle PatternTest
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL &&
        pattern->data.function.head->data.symbol.name == SYM_PatternTest) {
        if (pattern->data.function.arg_count != 2) return false;
        size_t saved_env_count = env->count;
        if (!match_internal(expr, pattern->data.function.args[0], env, NULL)) {
            return false;
        }

        if (!apply_pattern_test(expr, pattern->data.function.args[1])) {
            env_rollback(env, saved_env_count);
            return false;
        }
        if (call_parent(env, parent)) return true;
        env_rollback(env, saved_env_count);
        return false;
    }

structural:
    if (expr->type == pattern->type) {
        switch (expr->type) {
            case EXPR_INTEGER:
                if (expr->data.integer == pattern->data.integer) return call_parent(env, parent);
                return false;
            case EXPR_REAL:
                if (expr->data.real == pattern->data.real) return call_parent(env, parent);
                return false;
            case EXPR_SYMBOL:
                /* A literal symbol is literal even when a pattern variable of
                 * the same name is bound: {i, b} matches {b_, b} (b_ -> i), as
                 * in the reference.  FeynCalc writes FV[a, b_] FV[q, b_] +
                 * FV[b, c_] ... and the literal b used to be read as i. */
                if (strcmp(expr->data.symbol.name, pattern->data.symbol.name) == 0) return call_parent(env, parent);
                return false;
            case EXPR_STRING:
                if (strcmp(expr->data.string, pattern->data.string) == 0) return call_parent(env, parent);
                return false;
            case EXPR_BIGINT:
                if (mpz_cmp(expr->data.bigint, pattern->data.bigint) == 0) return call_parent(env, parent);
                return false;
#ifdef USE_MPFR
            case EXPR_MPFR:
                /* Match identical-precision MPFR values bit-for-bit. */
                if (mpfr_get_prec(expr->data.mpfr) == mpfr_get_prec(pattern->data.mpfr)
                    && mpfr_equal_p(expr->data.mpfr, pattern->data.mpfr)) {
                    return call_parent(env, parent);
                }
                return false;
#endif
            case EXPR_NDARRAY:
                /* A literal NDArray pattern matches an identical dense array. */
                if (expr_eq(expr, pattern)) return call_parent(env, parent);
                return false;
            case EXPR_COMPILED:
                /* CompiledFunction objects match by identity. */
                if (expr_eq(expr, pattern)) return call_parent(env, parent);
                return false;
            case EXPR_SPARSE:
                /* A SparseArray is a raw object: a literal one matches only a
                 * SameQ array, never by destructuring. */
                if (expr_eq(expr, pattern)) return call_parent(env, parent);
                return false;
            case EXPR_PVEC:
                /* A PVector literal matches an equal PVector, never by destructuring. */
                if (expr_eq(expr, pattern)) return call_parent(env, parent);
                return false;
            case EXPR_LINKEDLIST:
                /* A LinkedList matches only itself (identity). */
                if (expr_eq(expr, pattern)) return call_parent(env, parent);
                return false;
            case EXPR_FUNCTION: {
                size_t saved_env_count = env->count;
                /* Arguments as the head match's continuation, so a patterned
                 * head (f[n_][i___, j__]) backtracks when they fail. */
                ParentMatch args_frame = { expr->data.function.args, expr->data.function.arg_count,
                                           pattern->data.function.args, pattern->data.function.arg_count,
                                           NULL, pattern->data.function.head,
                                           pattern->data.function.arg_count, parent, PM_NORMAL };
                if (match_internal(expr->data.function.head, pattern->data.function.head, env, &args_frame))
                    return true;
                env_rollback(env, saved_env_count);
                break;
            }
        }
    }

    /* OneIdentity: f[p1, ..., pn] may match a lone x as if it were f[x] --
     * but only through DEFAULTS: some pi must be
     * Optional, so the others can match x while it takes its default
     * (x matches Times[n_., x_] as n -> 1). Without an Optional, f[x_] does
     * not match x, nor f[a, b] (which would otherwise bind x -> f[a, b]), nor
     * f[] under Flat; and f[a] gets one match from the ordinary path above,
     * not a second one through f[f[a]]. */
    if (pattern->type == EXPR_FUNCTION && pattern->data.function.head->type == EXPR_SYMBOL) {
        SymbolDef* def = symtab_node_def(pattern->data.function.head);
        bool any_optional = false;
        if (def && (def->attributes & ATTR_ONEIDENTITY)) {
            for (size_t i = 0; i < pattern->data.function.arg_count && !any_optional; i++)
                any_optional = pp_has_optional(pattern->data.function.args[i]);
        }
        /* Under Flat, a subject that already has this head is covered by the
         * ordinary path (the defaulted element leaves the rest to group into
         * one f[...] operand), so the f[f[...]] reading would only repeat that
         * match: ReplaceList[a + x, x_. + y_ :> ...] lists {0, a + x} once. */
        if (any_optional && (def->attributes & ATTR_FLAT) && expr->type == EXPR_FUNCTION
            && expr_eq(expr->data.function.head, pattern->data.function.head)) {
            /* ...unless the one element left once the defaults are taken is a
             * call on another head, which the ordinary path never offers a
             * group: x_. y_^n_. against 2 x has the reading y -> 2 x only
             * through f[f[...]] (with x_. and n_. defaulted). */
            size_t n_req = 0;
            Expr* req = NULL;
            for (size_t i = 0; i < pattern->data.function.arg_count; i++)
                if (!pp_has_optional(pattern->data.function.args[i])) {
                    n_req++;
                    req = pattern->data.function.args[i];
                }
            if (!(n_req == 1 && flat_elem_single_span(req, pattern->data.function.head->data.symbol.name)))
                any_optional = false;
        }
        if (any_optional) {
            size_t saved_env_count = env->count;
            Expr* args[1] = { expr };
            if (match_args_internal(args, 1, pattern->data.function.args, pattern->data.function.arg_count, env, NULL, pattern->data.function.head, pattern->data.function.arg_count, parent)) {
                return true;
            }
            env_rollback(env, saved_env_count);
        }
    }

    return false;
}

bool match(Expr* expr, Expr* pattern, MatchEnv* env) {
    Expr* outer = env->top_pattern;          /* match() may nest via conditions */
    env->top_pattern = pattern;
    bool r = match_internal(expr, pattern, env, &top_level_sentinel);
    env->top_pattern = outer;
    return r;
}

/* True when pattern `p` always consumes exactly ONE argument of a sequence:
 * a blank, a literal, or a structural pattern, possibly named, tested,
 * conditioned or alternated. Sequence blanks, repeats, Optional (which may
 * consume zero), Longest/Shortest and (Orderless)PatternSequence have a
 * variable width and return false. Used to give a Repeated[PatternSequence]
 * unit a fixed width so it can be matched chunk by chunk. */
static bool pat_is_single_elem(Expr* p) {
    while (p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL) {
        const char* h = p->data.function.head->data.symbol.name;
        size_t ac = p->data.function.arg_count;
        if (h == SYM_BlankSequence || h == SYM_BlankNullSequence
            || h == SYM_Repeated || h == SYM_RepeatedNull || h == SYM_Optional
            || h == SYM_Longest || h == SYM_Shortest
            || h == SYM_PatternSequence || h == SYM_OrderlessPatternSequence)
            return false;
        if (h == SYM_Pattern && ac == 2) { p = p->data.function.args[1]; continue; }
        if ((h == SYM_Condition || h == SYM_PatternTest) && ac == 2) {
            p = p->data.function.args[0]; continue;
        }
        if (SYM_IS_HOLDPATTERN(h) && ac == 1) { p = p->data.function.args[0]; continue; }
        if (h == SYM_Alternatives) {
            for (size_t i = 0; i < ac; i++)
                if (!pat_is_single_elem(p->data.function.args[i])) return false;
            return true;
        }
        return true;
    }
    return true;
}

/* Can pattern `p` match ONE given expression in more than one way, i.e. does
 * it have internal alternatives (given whatever is already bound)?  Sources:
 * a nested call on an Orderless head with two or more non-literal arguments
 * (Aa[i_, j_] has two orientations), a nested Flat call with two or more
 * arguments (its splits), a call with two variable-width arguments
 * (f[x__, y__]), a non-literal Alternatives, an Optional inside a call
 * (default or not), Repeated, (Orderless)PatternSequence, KeyValuePattern.
 * Conservative: "true" when unsure -- a false "true" only costs a deferral; a
 * false "false" would give the wrong enumeration order.  PatternTest and
 * Except commit to the first match of their operand, so they have none.
 * A slot that answers false is matched in place, exactly as before.
 *
 * Computed together with pat_is_literal, bottom-up, each node visited once:
 * *lit = pat_is_literal(p), *malt = the answer.  (Asked separately, the
 * literal walk at every level of the multi-way recursion made the property
 * of one element quadratic in its depth, and so matching a deeply nested
 * pattern, whose every level is an element, cubic.) */
static void pat_lit_malt(Expr* p, bool* lit, bool* malt) {
    *lit = true;
    *malt = false;
    if (p->type != EXPR_FUNCTION) return;
    Expr* hd = p->data.function.head;
    size_t n = p->data.function.arg_count;
    Expr** a = p->data.function.args;

    /* The arguments, each once: are they all literal, and what the generic
     * rule below needs of the non-literal ones. */
    bool args_lit = true, nonlit_malt = false, malt0 = false, malt1 = false;
    size_t nonlit = 0, nvar = 0;
    for (size_t i = 0; i < n; i++) {
        bool l, m;
        pat_lit_malt(a[i], &l, &m);
        if (i == 0) malt0 = m;
        if (i == 1) malt1 = m;
        if (l) continue;
        args_lit = false;
        nonlit++;
        if (m) nonlit_malt = true;
        if (!pat_is_single_elem(a[i])) nvar++;
    }

    if (hd->type == EXPR_SYMBOL) {
        const char* h = hd->data.symbol.name;
        bool construct = h == SYM_Blank || h == SYM_BlankSequence || h == SYM_BlankNullSequence ||
            h == SYM_Pattern || h == SYM_Alternatives || h == SYM_Except ||
            h == SYM_PatternTest || h == SYM_Condition || h == SYM_Optional ||
            h == SYM_Repeated || h == SYM_RepeatedNull || SYM_IS_HOLDPATTERN(h) ||
            h == SYM_Verbatim || h == SYM_Longest || h == SYM_Shortest ||
            h == SYM_OptionsPattern || h == SYM_PatternSequence ||
            h == SYM_OrderlessPatternSequence || h == SYM_KeyValuePattern;
        *lit = !construct && args_lit;
        if (h == SYM_Blank || h == SYM_BlankSequence || h == SYM_BlankNullSequence
            || h == SYM_Verbatim || h == SYM_PatternTest || h == SYM_Except)
            return;
        if (h == SYM_Pattern) { *malt = n == 2 && malt1; return; }
        if ((h == SYM_Condition || SYM_IS_HOLDPATTERN(h) || h == SYM_Longest
             || h == SYM_Shortest) && n >= 1) { *malt = malt0; return; }
        if (h == SYM_Alternatives) { *malt = nonlit > 0; return; }
        if (h == SYM_Optional || h == SYM_Repeated || h == SYM_RepeatedNull
            || h == SYM_PatternSequence || h == SYM_OrderlessPatternSequence
            || h == SYM_KeyValuePattern || h == SYM_OptionsPattern) { *malt = true; return; }
    } else {
        bool hl, hm;
        pat_lit_malt(hd, &hl, &hm);
        *lit = hl && args_lit;
        if (hm) { *malt = true; return; }
    }
    if (nonlit_malt) { *malt = true; return; }
    if (nonlit == 0) return;
    /* Two variable-width arguments split in several ways; one (LorentzIndex[
     * z_, dim___]) takes whatever the fixed-width ones leave, in one way. */
    if (nvar >= 2) { *malt = true; return; }
    if (hd->type == EXPR_SYMBOL) {
        uint32_t at = get_attributes_def(symtab_node_def(hd));
        if ((at & ATTR_ORDERLESS) && nonlit >= 2) { *malt = true; return; }
        if ((at & ATTR_FLAT) && n >= 2) { *malt = true; return; }
    }
}

/* ---- Per-element pattern properties, computed once (issue #211) ---------
 *
 * The Orderless and Flat paths of match_args_internal ask the same questions
 * of every pattern element on every attempt -- is it a literal, does it wrap
 * an Optional (a positional one), does it take a variable number of operands
 * or (under a Flat head) a group, is it an OrderlessPatternSequence wrapper,
 * a multi-way alternative -- although every answer depends on the element
 * alone (and, for the group question, on the Flat head's name).  Recomputed,
 * those walks were about a quarter of the matching time.
 *
 * They are kept here, per element NODE, in a two-way set-associative table
 * keyed by address (declared in expr.h).  The table holds no reference: expr_free
 * drops a node's entry when the node is physically freed, and
 * expr_invalidate_hash when it is rewritten in place, so an address can never
 * answer for a dead or changed node, and caching retains no memory.  Every
 * property is a function of the element's structure, except the multi-way
 * one, which also reads the Orderless and Flat attributes of the heads inside
 * the element: each entry records the attribute epoch it was computed in
 * (g_pp_attr_epoch, advanced by every change of either bit, attr.h) and is
 * recomputed when that has moved.  None reads Default or definitions
 * (defaults_position_free, which does, is still asked at the call).  Atoms
 * are answered without the table.
 * MATHILDA_NO_PATPROP=1
 * computes everything afresh (the A/B baseline). */

enum {
    PP_LIT      = 1u << 0,   /* pat_is_literal */
    PP_OPT      = 1u << 1,   /* pat_has_optional */
    PP_POSOPT   = 1u << 2,   /* pat_has_positional_optional */
    PP_VARSEQ   = 1u << 3,   /* pat_is_variable_seq of the Optional-stripped element */
    PP_FLATGRP  = 1u << 4,   /* !flat_elem_single_span(stripped, flat_hn) for entry's flat_hn */
    PP_OPS      = 1u << 5,   /* ops_unwrap_c finds an OrderlessPatternSequence */
    PP_MULTIALT = 1u << 6,   /* multi-way (pat_lit_malt) */
    PP_FLATSET  = 1u << 7,   /* PP_FLATGRP has been computed for entry's flat_hn */
    PP_HOLDPAT  = 1u << 8,   /* HoldPattern[p]: the level is unwrapped first */
    PP_PRIORITY = 1u << 9,   /* Shortest[p, pri] / Longest[p, pri] (pat_priority) */
    PP_BLANK1   = 1u << 10,  /* pat_is_blank_single */
    PP_PSEQ     = 1u << 11,  /* PatternSequence[...] (spliced in place) */
    PP_SEQALT   = 1u << 12,  /* Alternatives with a branch of other width than one */
    PP_PEELED   = 1u << 13   /* the entry's ElemPeel (below) is valid */
};

static bool pat_priority(const Expr* p, double* pri, int* pref);

PatPropEntry g_pp_cache[1u << PP_CACHE_BITS];
unsigned g_pp_attr_epoch = 1;      /* see expr.h; entries start at 0 = stale */
static int g_pp_off = -1;          /* MATHILDA_NO_PATPROP, read once */

static Expr* pp_strip_optional(Expr* q) {
    if (q->type == EXPR_FUNCTION && q->data.function.head->type == EXPR_SYMBOL
        && q->data.function.head->data.symbol.name == SYM_Optional
        && q->data.function.arg_count >= 1)
        return q->data.function.args[0];
    return q;
}

static unsigned pp_compute(Expr* q) {
    unsigned f = 0;
    bool lit, malt;
    pat_lit_malt(q, &lit, &malt);
    if (lit) f |= PP_LIT;
    if (pat_has_optional(q)) f |= PP_OPT;
    if (pat_has_positional_optional(q)) f |= PP_POSOPT;
    if (pat_is_variable_seq(pp_strip_optional(q))) f |= PP_VARSEQ;
    Expr* b = NULL; Expr* c = NULL;
    if (ops_unwrap_c(q, &b, &c)) f |= PP_OPS;
    if (malt) f |= PP_MULTIALT;
    if (q->type == EXPR_FUNCTION && q->data.function.head->type == EXPR_SYMBOL) {
        const char* h = q->data.function.head->data.symbol.name;
        double pr; int pf;
        if (SYM_IS_HOLDPATTERN(h) && q->data.function.arg_count == 1) f |= PP_HOLDPAT;
        if (pat_priority(q, &pr, &pf)) f |= PP_PRIORITY;
        if (h == SYM_PatternSequence) f |= PP_PSEQ;
        if (h == SYM_Alternatives && !pat_is_single_elem(q)) f |= PP_SEQALT;
    }
    if (pat_is_blank_single(q)) f |= PP_BLANK1;
    return f;
}

/* An element destructured (see "The element descriptor" below); kept in the
 * slot of g_pp_peel that matches the element's g_pp_cache entry. */
typedef struct ElemPeel {
    Expr* bind_sym;        /* the peeled Pattern name (or the Condition's) */
    Expr* opt_container;   /* the Optional peeled, else the element */
    Expr* opt_pat;         /* the element with its wrappers peeled */
    Expr* seq_test;        /* __?test: the test */
    Expr* seq_cond;        /* block___ /; c: the guard chain */
    Expr* extra_bind_sym;  /* x:(b___ /; c): the inner name */
    Expr* inner_p;         /* opt_pat without its name */
    Expr* p_sym;           /* the name binding the element's match */
    Expr* b_head;          /* the sequence blank's head */
    Expr* rep_pat;         /* the Repeated body */
    const char* cap_hn;    /* EP_CAP_HEAD: inner_p's head */
    int min_len, max_len;  /* sequence / repeat bounds */
    unsigned bits;         /* EP_* */
} ElemPeel;

static ElemPeel g_pp_peel[1u << PP_CACHE_BITS];
static ElemPeel g_pp_peel_tmp;     /* atoms, and MATHILDA_NO_PATPROP */

/* The entry of q, keyed to q: found in q's set, or made by moving the set's
 * first entry (with its descriptor) to the second -- the older one is
 * evicted -- and computing q's flags afresh.  NULL when caching is off. */
static PatPropEntry* pp_entry(Expr* q) {
    if (g_pp_off < 0) {
        const char* v = getenv("MATHILDA_NO_PATPROP");
        g_pp_off = (v && *v && *v != '0') ? 1 : 0;
    }
    if (g_pp_off) return NULL;
    size_t slot = patprop_slot(q);
    PatPropEntry* e = &g_pp_cache[slot];
    PatPropEntry* hit = e[0].node == q ? &e[0] : e[1].node == q ? &e[1] : NULL;
    if (hit) {
        if (hit->epoch != g_pp_attr_epoch) {   /* an Orderless / Flat bit changed */
            hit->flags = pp_compute(q);
            hit->flat_hn = NULL;
            hit->epoch = g_pp_attr_epoch;
        }
        return hit;
    }
    if (e[0].node) {
        e[1] = e[0];
        if (e[1].flags & PP_PEELED) g_pp_peel[slot + 1] = g_pp_peel[slot];
    }
    e[0].flags = pp_compute(q);
    e[0].flat_hn = NULL;
    e[0].epoch = g_pp_attr_epoch;
    e[0].node = q;
    return &e[0];
}

static unsigned pat_props_slow(Expr* q, const char* flat_hn) {
    PatPropEntry* e = pp_entry(q);
    if (!e) {
        unsigned f = pp_compute(q);
        if (flat_hn && !flat_elem_single_span(pp_strip_optional(q), flat_hn)) f |= PP_FLATGRP;
        return f;
    }
    if (flat_hn && !((e->flags & PP_FLATSET) && e->flat_hn == flat_hn)) {
        e->flags &= ~(unsigned)PP_FLATGRP;
        if (!flat_elem_single_span(pp_strip_optional(q), flat_hn)) e->flags |= PP_FLATGRP;
        e->flags |= PP_FLATSET;
        e->flat_hn = flat_hn;
    }
    return e->flags;
}

/* The properties of element q; when flat_hn is non-NULL, PP_FLATGRP is valid
 * for that Flat head.  A hit is a load and a compare or two. */
static inline unsigned pat_props(Expr* q, const char* flat_hn) {
    if (q->type != EXPR_FUNCTION) return PP_LIT;          /* an atom */
    PatPropEntry* e = &g_pp_cache[patprop_slot(q)];
    if (e->node != q) {
        e++;
        if (e->node != q) return pat_props_slow(q, flat_hn);
    }
    if (e->epoch == g_pp_attr_epoch
        && (!flat_hn || ((e->flags & PP_FLATSET) && e->flat_hn == flat_hn)))
        return e->flags;
    return pat_props_slow(q, flat_hn);
}


static bool pp_is_literal(Expr* q) { return (pat_props(q, NULL) & PP_LIT) != 0; }
static bool pp_has_optional(Expr* q) { return (pat_props(q, NULL) & PP_OPT) != 0; }

/* ---- The element descriptor: an element destructured once -----------------
 *
 * Every call of match_args_internal takes its first element apart before it
 * can enumerate anything: it peels Pattern / Shortest / Longest / Optional,
 * strips a PatternTest or Condition off a sequence blank, recognises a named
 * PatternSequence, an OptionsPattern, a sequence blank, a Repeated, and asks
 * whether the element's inner pattern is a call that takes a single operand
 * under a Flat head.  The level is entered once per recursion step,
 * candidate assignment and continuation, so the same element was
 * destructured afresh hundreds of times per match -- with the property
 * walks, about a third of the matching time on the issue #211 loops.
 *
 * The answer is a function of the element's structure alone, so it is kept
 * in an ElemPeel beside the element's PatPropEntry (the same slot of a
 * parallel table, valid while the entry is keyed to the node and carries
 * PP_PEELED).  The fields point into the element's own subtree, which lives
 * exactly as long as the node; the entry is dropped when its node is freed or
 * rewritten in place (expr.h), and a nested match may overwrite any entry, so
 * callers copy the fields out before matching anything.  One thing is not
 * structural: a malformed Repeated spec is reported (Repeated::range /
 * ::order) every time it is reached, so the descriptor only records that it
 * is malformed (EP_REP_BAD) and the caller asks is_repeated_ex again to warn.
 * Only O(1) steps are taken here: the questions that walk the inner
 * pattern's subtree (literal? multi-way? holds a Condition?) are asked where
 * the enumeration needs them, through the property table, as before -- asked
 * eagerly for every element they made matching a deeply nested pattern
 * cubic.  peel_compute must not touch the property table: pat_peel writes the
 * descriptor into the slot of an entry that a nested insertion could move.
 * The steps themselves are described where match_args_internal uses them. */
enum {
    EP_OPTIONAL   = 1u << 0,   /* an Optional was peeled (opt_container) */
    EP_SHORTEST   = 1u << 1,
    EP_LONGEST    = 1u << 2,
    EP_NAMEDPS    = 1u << 3,   /* the named / Longest / Shortest / guarded
                                * PatternSequence (or sequence-alternative) branch */
    EP_NAMEDALT   = 1u << 4,   /* ... with opt_pat a sequence Alternatives */
    EP_OPTSPAT    = 1u << 5,   /* opt_pat is OptionsPattern[...] */
    EP_SEQ        = 1u << 6,   /* inner_p is a sequence blank */
    EP_REP        = 1u << 7,   /* inner_p is a well-formed Repeated */
    EP_REP_BAD    = 1u << 8,   /* inner_p is a malformed Repeated (warns) */
    EP_REP_VARW   = 1u << 9,   /* EP_REP with a variable-width body */
    EP_CAP_ALWAYS = 1u << 10,  /* under a Flat head inner_p takes one operand */
    EP_CAP_HEAD   = 1u << 11   /* ... unless its head (cap_hn) is the Flat head */
};


/* A head the Flat single-operand cap does not apply to: a construct that may
 * match a group (the Flat head itself is compared by the caller). */
static bool peel_cap_exempt_head(const char* h) {
    return h == SYM_Blank || h == SYM_BlankSequence || h == SYM_BlankNullSequence
        || h == SYM_Pattern || SYM_IS_HOLDPATTERN(h) || h == SYM_Alternatives
        || h == SYM_Condition || h == SYM_PatternTest || h == SYM_Optional
        || h == SYM_Shortest || h == SYM_Longest || h == SYM_Repeated
        || h == SYM_RepeatedNull;
}

/* Destructure element p exactly as match_args_internal reads it; no side
 * effects (a malformed repeat spec is recorded, not reported). */
static void peel_compute(Expr* p, ElemPeel* d) {
    memset(d, 0, sizeof *d);
    unsigned bits = 0;
    Expr* bind_sym = NULL;
    Expr* opt_container = p;
    Expr* cur = p;
    while (cur->type == EXPR_FUNCTION && cur->data.function.head->type == EXPR_SYMBOL
           && cur->data.function.arg_count >= 1) {
        const char* head = cur->data.function.head->data.symbol.name;
        if (head == SYM_Pattern && cur->data.function.arg_count == 2) {
            bind_sym = cur->data.function.args[0];
            cur = cur->data.function.args[1];
        } else if (head == SYM_Shortest) {
            bits |= EP_SHORTEST;
            cur = cur->data.function.args[0];
        } else if (head == SYM_Longest) {
            bits |= EP_LONGEST;
            bits &= ~(unsigned)EP_SHORTEST;
            cur = cur->data.function.args[0];
        } else if (head == SYM_Optional) {
            bits |= EP_OPTIONAL;
            opt_container = cur;
            cur = cur->data.function.args[0];
        } else {
            break;
        }
    }
    Expr* opt_pat = cur;

    /* __?test / ___?test: a PatternTest wrapping a sequence blank applies the
     * predicate to EVERY matched element.  Strip the PatternTest here (leaving
     * the bare sequence blank / named sequence blank for the machinery below)
     * and remember the test; the subset loop re-applies it per element.  A
     * PatternTest on a non-sequence pattern is deliberately left intact so
     * match_internal's single-element PatternTest handler runs instead. */
    Expr* seq_test = NULL;
    if (opt_pat->type == EXPR_FUNCTION && opt_pat->data.function.head->type == EXPR_SYMBOL
        && opt_pat->data.function.head->data.symbol.name == SYM_PatternTest
        && opt_pat->data.function.arg_count == 2) {
        Expr* pt_inner = opt_pat->data.function.args[0];
        Expr* tsym = NULL, *tpat = NULL;
        Expr* seqcheck = pt_inner;
        if (is_pattern(pt_inner, &tsym, &tpat)) seqcheck = tpat;
        Expr* dummy_h = NULL; int dummy_ml = 0;
        if (is_sequence_blank(seqcheck, &dummy_h, &dummy_ml)) {
            seq_test = opt_pat->data.function.args[1];
            opt_pat = pt_inner;
        }
    }

    /* block___ /; c   (also nested  block___ /; c1 /; c2,  and named
     * x:(block___ /; c)):  a Condition wrapping a SEQUENCE blank / Repeated.
     * match_internal's Condition handler can only gate a single matched element,
     * so a multi-element `x__ /; test` silently failed to match (only the
     * width-1 case slipped through, because a BlankSequence also matches one
     * element).  Strip the Condition layer(s) here -- leaving the bare (possibly
     * named) sequence blank / Repeated for the machinery below -- and remember
     * the guard chain in `seq_cond`; it is evaluated once, after the sequence is
     * bound, at each commit point.  Left intact when the inner pattern is NOT a
     * sequence blank / Repeated, so the well-tested single-element `x_ /; test`
     * path is unchanged.  A surviving inner name under an already-peeled outer
     * name (x:(block___ /; c) binds both x and block to the same sequence) is
     * remembered in `extra_bind_sym`. */
    Expr* seq_cond = NULL;
    Expr* extra_bind_sym = NULL;
    if (opt_pat->type == EXPR_FUNCTION && opt_pat->data.function.head->type == EXPR_SYMBOL
        && opt_pat->data.function.head->data.symbol.name == SYM_Condition
        && opt_pat->data.function.arg_count == 2) {
        Expr* base = opt_pat;
        while (base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL
               && base->data.function.head->data.symbol.name == SYM_Condition
               && base->data.function.arg_count == 2) {
            base = base->data.function.args[0];
        }
        Expr* iname = NULL, *ipat = NULL;
        Expr* seqcheck = base;
        if (is_pattern(base, &iname, &ipat)) seqcheck = ipat;
        Expr* dh = NULL; int dml = 0;
        Expr* drp = NULL; int drmin = 0, drmax = -1;
        bool opts_pat = seqcheck->type == EXPR_FUNCTION
            && seqcheck->data.function.head->type == EXPR_SYMBOL
            && seqcheck->data.function.head->data.symbol.name == SYM_OptionsPattern;
        if (opts_pat) {
            /* (opts:OptionsPattern[]) /; test: the guard is checked once the
             * options are bound (the OptionsPattern block below), as for a
             * sequence blank. It used to never match: FeynCalc's
             * Isolate[ex_, (opts:OptionsPattern[]) /; opts =!= {}] was dead. */
            seq_cond = opt_pat;
            if (iname && !bind_sym) bind_sym = iname;
            else if (iname) extra_bind_sym = iname;
            opt_pat = seqcheck;
        } else if (seqcheck->type == EXPR_FUNCTION
                   && seqcheck->data.function.head->type == EXPR_SYMBOL
                   && seqcheck->data.function.head->data.symbol.name == SYM_PatternSequence) {
            /* PatternSequence[q..] /; test (named or not): the guard needs the
             * whole consumed run bound, so it is checked by the (named)
             * PatternSequence block below once the prefix has matched.  Left
             * to match_internal it was a one-argument test and never matched
             * (audit PatternSequence#1). */
            seq_cond = opt_pat;
            if (iname && !bind_sym) bind_sym = iname;
            else if (iname) extra_bind_sym = iname;
            opt_pat = seqcheck;
        } else if (is_sequence_blank(seqcheck, &dh, &dml)
            || is_repeated(seqcheck, &drp, &drmin, &drmax)) {
            seq_cond = opt_pat;
            if (iname && bind_sym) {
                extra_bind_sym = iname;
                opt_pat = seqcheck;
            } else {
                opt_pat = base;
            }
        }
    }

    /* Named / guarded PatternSequence, sequence alternative, OptionsPattern */
    bool opt_sym_head = opt_pat->type == EXPR_FUNCTION
        && opt_pat->data.function.head->type == EXPR_SYMBOL;
    const char* oh = opt_sym_head ? opt_pat->data.function.head->data.symbol.name : NULL;
    bool named_seq_alt = opt_sym_head && oh == SYM_Alternatives && !pat_is_single_elem(opt_pat);
    bool cond_ps = seq_cond && opt_sym_head && oh == SYM_PatternSequence;
    if (named_seq_alt) bits |= EP_NAMEDALT;
    if (cond_ps || (((bind_sym && bind_sym->type == EXPR_SYMBOL)
                     || (bits & (EP_LONGEST | EP_SHORTEST)))
                    && opt_sym_head && (oh == SYM_PatternSequence || named_seq_alt)))
        bits |= EP_NAMEDPS;
    if (opt_sym_head && oh == SYM_OptionsPattern) bits |= EP_OPTSPAT;

    /* The name, the inner pattern, sequence blank / Repeated */
    Expr* inner_p = opt_pat;
    Expr* p_sym = bind_sym;
    if (!p_sym) is_pattern(opt_pat, &p_sym, &inner_p);
    Expr* b_head = NULL;
    Expr* rep_pat = NULL;
    int min_len = 0, max_len = -1;
    if (is_sequence_blank(inner_p, &b_head, &min_len)) {
        bits |= EP_SEQ;
    } else if (pat_head_is_repeated(inner_p)) {
        if (is_repeated_ex(inner_p, &rep_pat, &min_len, &max_len, false)) {
            bits |= EP_REP;
            if (!pat_is_single_elem(rep_pat)) bits |= EP_REP_VARW;
        } else {
            bits |= EP_REP_BAD;
        }
    }

    /* What the inner pattern is, for the enumeration */
    const char* cap_hn = NULL;
    if (inner_p->type != EXPR_FUNCTION) {
        bits |= EP_CAP_ALWAYS;                   /* a literal atom */
    } else if (inner_p->data.function.head
               && inner_p->data.function.head->type != EXPR_SYMBOL) {
        bits |= EP_CAP_ALWAYS;                   /* a pattern or compound head */
    } else if (inner_p->data.function.head) {
        const char* ih = inner_p->data.function.head->data.symbol.name;
        if (!peel_cap_exempt_head(ih)) { bits |= EP_CAP_HEAD; cap_hn = ih; }
    }

    d->bind_sym = bind_sym;
    d->opt_container = opt_container;
    d->opt_pat = opt_pat;
    d->seq_test = seq_test;
    d->seq_cond = seq_cond;
    d->extra_bind_sym = extra_bind_sym;
    d->inner_p = inner_p;
    d->p_sym = p_sym;
    d->b_head = b_head;
    d->rep_pat = rep_pat;
    d->cap_hn = cap_hn;
    d->min_len = min_len;
    d->max_len = max_len;
    d->bits = bits;
}

/* The descriptor of element q.  The pointer is valid only until the next
 * match: copy what is needed first. */
static const ElemPeel* pat_peel(Expr* q) {
    if (q->type == EXPR_FUNCTION) {
        PatPropEntry* e = &g_pp_cache[patprop_slot(q)];
        if (e->node != q) e++;
        if (e->node == q && (e->flags & PP_PEELED) && e->epoch == g_pp_attr_epoch)
            return &g_pp_peel[e - g_pp_cache];
        e = pp_entry(q);            /* keys an entry to q (NULL: caching is off) */
        if (e) {
            ElemPeel* d = &g_pp_peel[e - g_pp_cache];
            peel_compute(q, d);
            e->flags |= PP_PEELED;
            return d;
        }
    }
    peel_compute(q, &g_pp_peel_tmp);
    return &g_pp_peel_tmp;
}


/* Static bounds on how many arguments pattern `p` can consume in a sequence:
 * [*lo, *hi], *hi == SIZE_MAX when unbounded. Conservative -- the true widths
 * always lie inside -- so it only prunes spans that could never match. Lets
 * rep_units_match try just the feasible unit widths instead of every span. */
static void pat_width(Expr* p, size_t* lo, size_t* hi) {
    *lo = 1; *hi = 1;
    if (p->type != EXPR_FUNCTION || p->data.function.head->type != EXPR_SYMBOL) return;
    const char* h = p->data.function.head->data.symbol.name;
    size_t ac = p->data.function.arg_count;
    if (h == SYM_Pattern && ac == 2) { pat_width(p->data.function.args[1], lo, hi); return; }
    if ((h == SYM_Condition || h == SYM_PatternTest) && ac == 2) {
        pat_width(p->data.function.args[0], lo, hi); return;
    }
    if ((SYM_IS_HOLDPATTERN(h) || h == SYM_Longest || h == SYM_Shortest) && ac >= 1) {
        pat_width(p->data.function.args[0], lo, hi); return;
    }
    if (h == SYM_Optional && ac >= 1) {
        pat_width(p->data.function.args[0], lo, hi); *lo = 0; return;
    }
    if (h == SYM_BlankSequence) { *lo = 1; *hi = SIZE_MAX; return; }
    if (h == SYM_BlankNullSequence) { *lo = 0; *hi = SIZE_MAX; return; }
    if (h == SYM_Repeated || h == SYM_RepeatedNull) {
        Expr* rp = NULL; int rmin = 0, rmax = -1;
        if (!is_repeated(p, &rp, &rmin, &rmax)) return;
        size_t ilo, ihi;
        pat_width(rp, &ilo, &ihi);
        *lo = ilo * (size_t)rmin;
        *hi = (rmax == -1 || ihi == SIZE_MAX) ? SIZE_MAX
              : (ihi > SIZE_MAX / ((size_t)rmax + 1) ? SIZE_MAX : ihi * (size_t)rmax);
        if (rmax != -1 && rmax == 0) *hi = 0;
        return;
    }
    if (h == SYM_PatternSequence || h == SYM_OrderlessPatternSequence) {
        size_t tlo = 0, thi = 0;
        for (size_t i = 0; i < ac; i++) {
            size_t a, b;
            pat_width(p->data.function.args[i], &a, &b);
            tlo += a;
            thi = (thi == SIZE_MAX || b == SIZE_MAX) ? SIZE_MAX : thi + b;
        }
        *lo = tlo; *hi = thi;
        return;
    }
    if (h == SYM_Alternatives && ac > 0) {
        size_t tlo = SIZE_MAX, thi = 0;
        for (size_t i = 0; i < ac; i++) {
            size_t a, b;
            pat_width(p->data.function.args[i], &a, &b);
            if (a < tlo) tlo = a;
            if (b > thi) thi = b;
        }
        *lo = tlo; *hi = thi;
        return;
    }
}

/* Does xs[0..n) split into r consecutive units, min_reps <= r <= max_reps
 * (max_reps -1 = unbounded), each unit matching the pattern sequence
 * unit[0..m)? This is the sequence semantics of a Repeated whose body can
 * span a variable number of arguments: {a,b,a,b} matches
 * {PatternSequence[a,b]..} (unit = a, b), {c,a,b} matches
 * {(PatternSequence[a,b] | c)..} and {1,2,1,2} matches {x__..} with x bound
 * to Sequence[1,2] (unit = the one body pattern). Bindings made by the units
 * accumulate in `env`, so a named sub-pattern must bind the same value in
 * every repetition, exactly as for single-argument repeats; on failure
 * everything this call bound is rolled back.
 *
 * When the unit is a PatternSequence of single-argument patterns (the common
 * PatternSequence[a, b] / PatternSequence[x_, _Integer]) its width is fixed
 * and the split is unique, so the units are checked in one linear pass.
 * Otherwise the split is searched depth-first over the width of each unit,
 * with an explicit stack (no recursion, so a long subject cannot exhaust the
 * C stack); each unit takes its first inner match at a given width. */
static bool rep_cont_call(RepCont k, void* kdata, MatchEnv* env) {
    if (!k) return true;
    size_t mark = env->count;
    if (k(env, kdata)) return true;
    env_rollback(env, mark);
    return false;
}

static bool rep_units_match(Expr** xs, size_t n, Expr** unit, size_t m,
                            int min_reps, int max_reps,
                            MatchEnv* env, Expr* pat_head,
                            RepCont k, void* kdata) {
    size_t saved = env->count;
    if (n == 0) {
        /* Zero units suffice when the bounds allow it; otherwise min_reps
         * units must each match nothing -- one empty match stands for all of
         * them, since repeating it binds nothing new. */
        if (min_reps == 0) return rep_cont_call(k, kdata, env);
        if (max_reps == 0) return false;
        if (match_args_internal(xs, 0, unit, m, env, NULL, pat_head, m, NULL)
            && rep_cont_call(k, kdata, env)) return true;
        env_rollback(env, saved);
        return false;
    }

    bool fixed = (m > 0);
    for (size_t i = 0; i < m && fixed; i++) fixed = pat_is_single_elem(unit[i]);
    if (fixed) {
        if (n % m != 0) return false;
        size_t reps = n / m;
        if (reps < (size_t)min_reps) return false;
        if (max_reps != -1 && reps > (size_t)max_reps) return false;
        for (size_t off = 0; off < n; off += m) {
            if (!match_args_internal(xs + off, m, unit, m, env, NULL, pat_head, m, NULL)) {
                env_rollback(env, saved);
                return false;
            }
        }
        if (rep_cont_call(k, kdata, env)) return true;
        env_rollback(env, saved);
        return false;
    }

    /* Depth-first search over unit widths. Frame d records where unit d
     * started, the width it took, and the env mark to roll back to when that
     * width is abandoned. A unit always consumes at least one argument here
     * (n > 0; a zero-width unit would repeat forever without progress), and
     * only widths inside the unit's static bounds are tried, which keeps a
     * bounded unit such as (PatternSequence[a, b] | c) linear in n. */
    size_t wlo = 0, whi = 0;
    for (size_t i = 0; i < m; i++) {
        size_t a, b;
        pat_width(unit[i], &a, &b);
        wlo += a;
        whi = (whi == SIZE_MAX || b == SIZE_MAX) ? SIZE_MAX : whi + b;
    }
    if (wlo < 1) wlo = 1;
    if (whi == 0) return false;   /* only zero-width units, and n > 0 */
    size_t cap = 16, depth = 0;
    size_t* f_off = malloc(cap * sizeof(size_t));
    size_t* f_w = malloc(cap * sizeof(size_t));
    size_t* f_env = malloc(cap * sizeof(size_t));
    size_t off = 0, next_w = wlo;
    bool ok = false;
    for (;;) {
        if (off == n) {
            /* A complete cover: accept it only if the continuation does too;
             * otherwise fall through to the dead-end step and re-split, so
             * f[a, a] /. f[x__..] can give x -> a (two units) and, on
             * backtracking, x -> Sequence[a, a] (one unit). */
            if (depth >= (size_t)min_reps && rep_cont_call(k, kdata, env)) { ok = true; break; }
        } else if (max_reps == -1 || depth < (size_t)max_reps) {
            bool pushed = false;
            size_t wmax = (whi < n - off) ? whi : n - off;
            for (size_t w = next_w; w <= wmax; w++) {
                size_t mark = env->count;
                if (match_args_internal(xs + off, w, unit, m, env, NULL, pat_head, m, NULL)) {
                    if (depth == cap) {
                        cap *= 2;
                        f_off = realloc(f_off, cap * sizeof(size_t));
                        f_w = realloc(f_w, cap * sizeof(size_t));
                        f_env = realloc(f_env, cap * sizeof(size_t));
                    }
                    f_off[depth] = off; f_w[depth] = w; f_env[depth] = mark;
                    depth++;
                    off += w;
                    next_w = wlo;
                    pushed = true;
                    break;
                }
                env_rollback(env, mark);
            }
            if (pushed) continue;
        }
        /* Dead end: abandon the last unit's width and try the next one. */
        if (depth == 0) break;
        depth--;
        env_rollback(env, f_env[depth]);
        off = f_off[depth];
        next_w = f_w[depth] + 1;
    }
    free(f_off); free(f_w); free(f_env);
    if (!ok) env_rollback(env, saved);
    return ok;
}

/* Split the body of a repeat into the unit pattern sequence rep_units_match
 * walks: the arguments of a PatternSequence, otherwise the body itself as a
 * one-pattern sequence (*slot holds it, so `unit` may point at it). Returns
 * false for a body that always consumes exactly one argument -- the caller's
 * per-argument loop handles that case faster. */
static bool rep_unit_split(Expr* rep_pat, Expr** slot, Expr*** unit, size_t* m) {
    if (pat_is_single_elem(rep_pat)) return false;
    if (rep_pat->type == EXPR_FUNCTION && rep_pat->data.function.head->type == EXPR_SYMBOL
        && rep_pat->data.function.head->data.symbol.name == SYM_PatternSequence) {
        *unit = rep_pat->data.function.args;
        *m = rep_pat->data.function.arg_count;
    } else {
        *slot = rep_pat;
        *unit = slot;
        *m = 1;
    }
    return true;
}

/* The commit step of a sequence element (x__, x___, p.., ...) that has taken
 * the k arguments `subset`: bind its name(s) to Sequence[subset] -- a name
 * already bound (nonlinear reuse, or the outer/inner names of x:(b___/;c))
 * must agree -- evaluate its element-level Condition guard, then match the
 * rest of the argument list. Bindings it adds are left for the caller to roll
 * back on failure. Also used as a RepCont, so a Repeated unit search can
 * resume when the rest fails. */
typedef struct {
    Expr** subset; size_t k;
    Expr* p_sym; Expr* extra_bind_sym; Expr* seq_cond;
    Expr** remainder; size_t n_rem;
    Expr** pats; size_t n_pats;
    Expr* condition; Expr* pat_head; size_t total_pats; ParentMatch* parent;
} SeqCommit;

static bool seq_commit(MatchEnv* env, void* data) {
    SeqCommit* c = (SeqCommit*)data;
    if (c->p_sym) {
        Expr* seq_val = expr_new_function(expr_new_symbol(SYM_Sequence), NULL, c->k);
        for (size_t i = 0; i < c->k; i++) seq_val->data.function.args[i] = expr_copy(c->subset[i]);
        bool bound_ok = true;
        Expr* existing = env_get(env, c->p_sym->data.symbol.name);
        if (existing) { if (!expr_eq(seq_val, existing)) bound_ok = false; }
        else env_set(env, c->p_sym->data.symbol.name, seq_val);
        if (bound_ok && c->extra_bind_sym) {
            Expr* ex2 = env_get(env, c->extra_bind_sym->data.symbol.name);
            if (ex2) { if (!expr_eq(seq_val, ex2)) bound_ok = false; }
            else env_set(env, c->extra_bind_sym->data.symbol.name, seq_val);
        }
        expr_free(seq_val);
        if (!bound_ok) return false;
    }
    /* Element-level Condition guard (block___ /; ...): evaluated once, now
     * that the sequence variable is bound. */
    if (c->seq_cond && !eval_seq_conditions(c->seq_cond, env)) return false;
    return match_args_internal(c->remainder, c->n_rem, c->pats, c->n_pats, env,
                               c->condition, c->pat_head, c->total_pats, c->parent);
}

/* OptionsPattern slot `opt_pat` taking exprs[0..take) (each an option rule
 * or a list of them) and the later pattern elements matching the rest; see
 * the OptionsPattern branch of match_args_internal. */
static bool opt_match_prefix(Expr** exprs, size_t take, size_t n_exprs, Expr** pats, size_t n_pats,
                             Expr* opt_pat, Expr* bind_sym, Expr* extra_bind_sym, Expr* seq_cond,
                             MatchEnv* env, Expr* condition, Expr* pat_head, size_t total_pats,
                             ParentMatch* parent) {
        size_t cap = (take ? take : 1), cnt = 0;
        Expr** collected = malloc(sizeof(Expr*) * cap);
        bool ok = true;
        /* Each argument is a rule or a list of rules, lists nested to any
         * depth ({{a -> 5}}), flattened in order, as the reference accepts. */
        size_t sp = 0, scap = 8;
        Expr** stack = malloc(sizeof(Expr*) * scap);
        for (size_t i = take; i-- > 0; ) {
            if (sp == scap) { scap *= 2; stack = realloc(stack, sizeof(Expr*) * scap); }
            stack[sp++] = exprs[i];
        }
        while (sp > 0 && ok) {
            Expr* a = stack[--sp];
            if (mo_is_option_rule(a)) {
                if (cnt == cap) { cap *= 2; collected = realloc(collected, sizeof(Expr*) * cap); }
                collected[cnt++] = a;
            } else if (mo_is_list(a)) {
                for (size_t j = a->data.function.arg_count; j-- > 0; ) {
                    if (sp == scap) { scap *= 2; stack = realloc(stack, sizeof(Expr*) * scap); }
                    stack[sp++] = a->data.function.args[j];
                }
            } else {
                ok = false;
            }
        }
        free(stack);
        if (ok) {
            /* OptionsPattern[{o -> v, ...}] (or a single rule) carries its own
             * defaults: append them AFTER the passed options, so OptionValue's
             * first-match lookup sees a passed value first and the default
             * otherwise. A symbol argument is handled below. */
            Expr* dflt = (opt_pat->data.function.arg_count >= 1)
                         ? opt_pat->data.function.args[0] : NULL;
            size_t nd = 0;
            if (dflt && mo_is_list(dflt)) nd = dflt->data.function.arg_count;
            else if (dflt && mo_is_option_rule(dflt)) nd = 1;
            Expr** items = malloc(sizeof(Expr*) * (cnt + nd ? cnt + nd : 1));
            for (size_t i = 0; i < cnt; i++) items[i] = expr_copy(collected[i]);
            for (size_t i = 0; i < nd; i++)
                items[cnt + i] = expr_copy(mo_is_list(dflt) ? dflt->data.function.args[i] : dflt);
            Expr* optlist = expr_new_function(expr_new_symbol(SYM_List), items, cnt + nd);
            free(items);
            size_t saved = env->count;
            env_set(env, SYM_EnvOptionsPattern, optlist);  /* env_set copies value */
            expr_free(optlist);
            /* If the pattern is OptionsPattern[s] (a target symbol), record s so
             * OptionValue resolves an unpassed option's DEFAULT against s's
             * Options, not the enclosing definition's own (A9). A bare
             * OptionsPattern[] leaves this unset -> the enclosing head is used. */
            if (opt_pat->data.function.arg_count >= 1
                && opt_pat->data.function.args[0]->type == EXPR_SYMBOL) {
                Expr* tgt = expr_copy(opt_pat->data.function.args[0]);
                env_set(env, SYM_EnvOptionsPatternHead, tgt);
                expr_free(tgt);
            }
            /* If the OptionsPattern was named (opts : OptionsPattern[]), also
             * bind that symbol to a Sequence of the matched options so the RHS
             * can splice them -- Sequence @@ ..., {opts}, or passing opts down
             * to another call. WL binds the name to the option sequence; an
             * empty match binds Sequence[] which vanishes on splice. Without
             * this only OptionValue (via $OptionsPattern$) works, not the
             * common opts-forwarding idiom. */
            /* The name binds the arguments as written -- {a -> 1}, b -> 2 stays
             * a list and a rule, not the flattened rules -- as in the reference
             * (f[x_, o:OptionsPattern[]] := {o}; f[1, {a->1}, b->2] is
             * {{a -> 1}, b -> 2}). */
            Expr* named[2] = { bind_sym, extra_bind_sym };
            for (int nb = 0; nb < 2; nb++) {
                if (!named[nb] || named[nb]->type != EXPR_SYMBOL) continue;
                Expr** sitems = malloc(sizeof(Expr*) * (take ? take : 1));
                for (size_t i = 0; i < take; i++) sitems[i] = expr_copy(exprs[i]);
                Expr* seq = expr_new_function(expr_new_symbol(SYM_Sequence), sitems, take);
                free(sitems);
                env_set(env, named[nb]->data.symbol.name, seq);
                expr_free(seq);
            }
            /* The rest of the pattern list matches the arguments after the prefix. */
            if ((!seq_cond || eval_seq_conditions(seq_cond, env)) &&
                match_args_internal(exprs + take, n_exprs - take, pats + 1, n_pats - 1, env,
                                    condition, pat_head, total_pats, parent)) {
                free(collected);
                return true;
            }
            env_rollback(env, saved);
        }
        free(collected);
        return false;
}

/* Is the positional default Default[h, i, n] independent of i for head h?
 * Plus and Times (Protected, fixed defaults 0 and 1) always; any head while
 * Default has no rules at all (there is then no default but the built-in). */
static bool defaults_position_free(Expr* pat_head) {
    const char* hn = pat_head->data.symbol.name;
    if (hn == SYM_Plus || hn == SYM_Times) return true;
    SymbolDef* d = intern_symbol_node(SYM_Default);
    eval_dep_note(d);
    return !d || d->down_values == NULL;
}

/* Must the Optional slots of this (reordered) Orderless level be enumerated
 * as default VARIANTS, outermost (see match_optional_variants)?  Not when the
 * in-place default already gives that order: an Optional slot that is first,
 * or last behind slots that each consume a fixed number of elements (then it
 * can take its default only when nothing is left, and an element only when
 * something is).  Not either when an Optional is wrapped (p:(x_.), Shortest),
 * which keeps the in-place handling. */
static bool opt_variants_needed(Expr** pats, size_t n_pats, const char* flat_hn) {
    bool varied_before = false, need = false;
    size_t n_opt = 0;
    for (size_t i = 0; i < n_pats; i++) {
        Expr* q = pats[i];
        unsigned f = pat_props(q, flat_hn);
        bool opt = (f & PP_OPT) != 0;
        if (opt) {
            if (q->type != EXPR_FUNCTION || q->data.function.head->type != EXPR_SYMBOL
                || q->data.function.head->data.symbol.name != SYM_Optional) return false;
            if (++n_opt > 16) return false;
            if (i > 0 && (i + 1 < n_pats || varied_before)) need = true;
        }
        if (opt || (f & PP_VARSEQ) || (flat_hn && (f & PP_FLATGRP))) varied_before = true;
    }
    return need;
}

/* The Optional slots of one Orderless level, enumerated as variants: for each
 * subset D of them (in the order: none, then counting with the LAST Optional
 * slot as the low bit), the slots in D take their defaults and drop out, the
 * others lose their Optional (so they must take elements), and the level is
 * matched in full.  Defaults are position-free here (the caller checked), so
 * the default of a slot does not depend on where reordering put it. */
static bool match_optional_variants(Expr** exprs, size_t n_exprs, Expr** pats, size_t n_pats,
                                    MatchEnv* env, Expr* condition, Expr* pat_head,
                                    size_t total_pats, ParentMatch* parent) {
    size_t m = 0;
    for (size_t i = 0; i < n_pats; i++)
        if (pp_has_optional(pats[i])) m++;
    Expr** np = malloc(n_pats * sizeof(Expr*));
    bool r = false;
    for (uint32_t v = 0; v < (UINT32_C(1) << m) && !r; v++) {
        size_t saved = env->count;
        bool ok = true;
        size_t w = 0, t = 0;
        for (size_t i = 0; i < n_pats && ok; i++) {
            Expr* q = pats[i];
            if (!pp_has_optional(q)) { np[w++] = q; continue; }
            bool use_default = (v >> (m - 1 - t)) & 1;
            t++;
            if (!use_default) { np[w++] = q->data.function.args[0]; continue; }
            Expr* dv = q->data.function.arg_count == 2
                ? expr_copy(q->data.function.args[1])
                : get_default_value(pat_head, (int)(i + 1), (int)total_pats);
            if (!dv) { ok = false; break; }
            Expr* sym = NULL; Expr* inner = NULL;
            if (is_pattern(q->data.function.args[0], &sym, &inner) && sym->type == EXPR_SYMBOL) {
                Expr* ex = env_get(env, sym->data.symbol.name);
                if (ex) ok = expr_eq(ex, dv);
                else env_set(env, sym->data.symbol.name, dv);
            }
            expr_free(dv);
        }
        if (ok)
            r = match_args_internal(exprs, n_exprs, np, w, env, condition, pat_head, w, parent);
        if (!r) env_rollback(env, saved);
    }
    free(np);
    return r;
}

/* ---- Shortest[p, pri] / Longest[p, pri]: explicit priorities -------------
 *
 * Without priorities a level is enumerated left to right: the first element's
 * width is the outermost choice, so the first Shortest is made shortest first.
 * An explicit priority reorders that: the element with the HIGHEST priority
 * gets its preferred width first, then the next, and the elements with no
 * priority follow in position order. So {a, b, c, d} against
 * {Shortest[x__, 1], Shortest[y__, 2]} makes y shortest: x = a, b, c; y = d.
 *
 * Implemented by enumerating the width assignments of the level in that order
 * and matching each with the widths forced (g_forced): the length loop of a
 * forced element tries only its assigned width. The table is a stack, so a
 * nested level with priorities of its own pushes above an outer one. */
typedef struct { const Expr* pat; size_t width; } ForcedWidth;
static ForcedWidth* g_forced = NULL;
static size_t g_forced_n = 0, g_forced_cap = 0;

static bool forced_width_of(const Expr* p, size_t* w) {
    for (size_t i = g_forced_n; i-- > 0; )
        if (g_forced[i].pat == p) { *w = g_forced[i].width; return true; }
    return false;
}

/* Priority of Shortest[p, pri] / Longest[p, pri]; false when absent. */
static bool pat_priority(const Expr* p, double* pri, int* pref) {
    if (p->type != EXPR_FUNCTION || p->data.function.head->type != EXPR_SYMBOL ||
        p->data.function.arg_count != 2) return false;
    const char* h = p->data.function.head->data.symbol.name;
    if (h != SYM_Shortest && h != SYM_Longest) return false;
    const Expr* q = p->data.function.args[1];
    if (q->type == EXPR_INTEGER) *pri = (double)q->data.integer;
    else if (q->type == EXPR_REAL) *pri = q->data.real;
    else return false;
    *pref = (h == SYM_Longest) ? -1 : 1;
    return true;
}

typedef struct {
    Expr** exprs; size_t n_exprs; Expr** pats; size_t n_pats; MatchEnv* env;
    Expr* condition; Expr* pat_head; size_t total_pats; ParentMatch* parent;
    size_t* order;      /* element indices, highest priority first */
    size_t* lo; size_t* hi; int* pref;
    size_t* width;      /* the assignment being built, by element index */
    size_t base;        /* g_forced_n before this level's entries */
} PriorityLevel;

static bool priority_enumerate(PriorityLevel* L, size_t depth, size_t used,
                               size_t min_rest, size_t max_rest) {
    if (depth == L->n_pats) {
        if (used != L->n_exprs) return false;
        for (size_t i = 0; i < L->n_pats; i++) {
            g_forced[L->base + i].pat = L->pats[i];
            g_forced[L->base + i].width = L->width[i];
        }
        g_forced_n = L->base + L->n_pats;
        size_t saved = L->env->count;
        bool r = match_args_internal(L->exprs, L->n_exprs, L->pats, L->n_pats, L->env,
                                     L->condition, L->pat_head, L->total_pats, L->parent);
        g_forced_n = L->base;
        if (!r) env_rollback(L->env, saved);
        return r;
    }
    size_t i = L->order[depth];
    size_t lo = L->lo[i], hi = L->hi[i];
    /* min_rest / max_rest: the bounds of the elements not yet assigned,
     * this one excluded. */
    min_rest -= L->lo[i];
    max_rest -= L->hi[i];
    if (hi > L->n_exprs - used) hi = L->n_exprs - used;
    if (lo > hi) return false;
    for (size_t step = 0; step <= hi - lo; step++) {
        size_t w = L->pref[i] < 0 ? hi - step : lo + step;
        size_t now = used + w;
        if (now + min_rest > L->n_exprs) continue;
        if (now + max_rest < L->n_exprs) continue;
        L->width[i] = w;
        if (priority_enumerate(L, depth + 1, now, min_rest, max_rest)) return true;
    }
    return false;
}

/* Returns 1 (matched) / 0 (no match) when the level carries an explicit
 * priority and was handled here, -1 when it does not. */
static int match_args_priority(Expr** exprs, size_t n_exprs, Expr** pats, size_t n_pats,
                               MatchEnv* env, Expr* condition, Expr* pat_head,
                               size_t total_pats, ParentMatch* parent) {
    if (n_pats < 2) return -1;
    bool any = false;
    for (size_t i = 0; i < n_pats && !any; i++) {
        double pr; int pf;
        if (pat_priority(pats[i], &pr, &pf)) any = true;
    }
    if (!any) return -1;
    size_t w0;
    if (g_forced_n && forced_width_of(pats[0], &w0)) return -1;  /* being forced */
    if (pat_head && pat_head->type == EXPR_SYMBOL) {
        SymbolDef* def = symtab_node_def(pat_head);
        if (def && (def->attributes & (ATTR_ORDERLESS | ATTR_FLAT))) return -1;
    }
    if (g_forced_n + n_pats > g_forced_cap) {
        size_t nc = (g_forced_n + n_pats) * 2;
        ForcedWidth* g = realloc(g_forced, nc * sizeof(ForcedWidth));
        if (!g) return -1;
        g_forced = g;
        g_forced_cap = nc;
    }
    size_t* buf = malloc(sizeof(size_t) * 4 * n_pats);
    int* pref = malloc(sizeof(int) * n_pats);
    double* pri = malloc(sizeof(double) * n_pats);
    bool* has = malloc(sizeof(bool) * n_pats);
    PriorityLevel L = { exprs, n_exprs, pats, n_pats, env, condition, pat_head,
                        total_pats, parent, buf, buf + n_pats, buf + 2 * n_pats, pref,
                        buf + 3 * n_pats, g_forced_n };
    /* Widths are bounded by the level (an unbounded hi is clamped to it), so
     * the sums below cannot overflow. */
    size_t min_all = 0, max_all = 0;
    for (size_t i = 0; i < n_pats; i++) {
        pat_width(pats[i], &L.lo[i], &L.hi[i]);
        if (L.hi[i] > n_exprs) L.hi[i] = n_exprs;
        if (L.lo[i] > n_exprs) L.lo[i] = n_exprs + 1;
        int pf = 1;
        double pr = 0;
        has[i] = pat_priority(pats[i], &pr, &pf);
        pri[i] = pr;
        pref[i] = pf;
        if (!has[i] && pats[i]->type == EXPR_FUNCTION &&
            pats[i]->data.function.head->type == EXPR_SYMBOL &&
            pats[i]->data.function.head->data.symbol.name == SYM_Longest)
            pref[i] = -1;
        min_all += L.lo[i];
        max_all += L.hi[i];
        L.order[i] = i;
    }
    /* Stable insertion sort: explicit priorities first, highest first; then
     * the rest in position order. */
    for (size_t i = 1; i < n_pats; i++) {
        size_t v = L.order[i], j = i;
        while (j > 0) {
            size_t u = L.order[j - 1];
            bool before = has[v] && (!has[u] || pri[v] > pri[u]);
            if (!before) break;
            L.order[j] = u;
            j--;
        }
        L.order[j] = v;
    }
    bool r = min_all <= n_exprs && max_all >= n_exprs &&
             priority_enumerate(&L, 0, 0, min_all, max_all);
    free(buf); free(pref); free(pri); free(has);
    return r ? 1 : 0;
}

/* The rarely taken branches of match_args_internal, out of line so that its
 * frame and its hot path (the enumeration) stay small: each is entered with
 * the level as match_args_internal received it and returns its answer. */
#if defined(__GNUC__)
#  define MATCH_NOINLINE __attribute__((noinline))
#else
#  define MATCH_NOINLINE
#endif

static MATCH_NOINLINE bool mai_first_seq(Expr** exprs, size_t n_exprs, Expr** pats,
                                         size_t n_pats, MatchEnv* env, Expr* condition,
                                         Expr* pat_head, size_t total_pats,
                                         ParentMatch* parent, unsigned f0) {
    /* PatternSequence[q1, ..., qm] as a pattern element expands in place to the
     * m sub-patterns q1..qm; PatternSequence[] matches zero arguments.  Splice
     * it into the pattern list and recurse.  total_pats grows by the net number
     * of spliced elements so Optional positional defaults downstream keep a
     * consistent arity.  (A named x:PatternSequence[...] is not spliced here --
     * it needs the sequence bound to a name, handled separately.) */
    if (f0 & PP_PSEQ) {
        Expr* ps = pats[0];
        size_t m = ps->data.function.arg_count;
        size_t new_n = m + (n_pats - 1);
        Expr** newpats = malloc(sizeof(Expr*) * (new_n ? new_n : 1));
        for (size_t i = 0; i < m; i++) newpats[i] = ps->data.function.args[i];
        for (size_t i = 1; i < n_pats; i++) newpats[m + i - 1] = pats[i];
        bool r = match_args_internal(exprs, n_exprs, newpats, new_n, env, condition,
                                     pat_head, total_pats + m - 1, parent);
        free(newpats);
        return r;
    }

    /* Sequence alternatives: an unnamed Alternatives element with a branch
     * that can span other than exactly one argument (PatternSequence[a, b] | c,
     * __ | x_) is not a single-argument test -- each branch is spliced into
     * the pattern list in turn, like PatternSequence above, so the branch takes
     * as many arguments as it needs and the rest of the list continues after
     * it. {a, b, d} matches {PatternSequence[a, b] | c, d}. Plain alternatives
     * (a | b | _h) keep the cheaper single-argument path in match_internal. */
    if (f0 & PP_SEQALT) {
        Expr* alts = pats[0];
        Expr** newpats = malloc(sizeof(Expr*) * n_pats);
        for (size_t i = 1; i < n_pats; i++) newpats[i] = pats[i];
        size_t saved = env->count;
        bool r = false;
        for (size_t a = 0; a < alts->data.function.arg_count && !r; a++) {
            newpats[0] = alts->data.function.args[a];
            r = match_args_internal(exprs, n_exprs, newpats, n_pats, env, condition,
                                    pat_head, total_pats, parent);
            if (!r) env_rollback(env, saved);
        }
        free(newpats);
        return r;
    }

    /* OrderlessPatternSequence[q1, ..., qm] in first position: it occupies a
     * CONTIGUOUS run of the arguments starting here -- as any sequence
     * element does -- and the qi match the run's elements in any order
     * (f[2, 1, b] matches f[OrderlessPatternSequence[1, 2], ___], f[1, b, 2]
     * does not). Run lengths are tried shortest first; when the OPS is the
     * last element it must take everything that is left. Literal qi are
     * placed first, so each settles on one element before the variable ones
     * enumerate (one match, not two, for f[a, a] against OPS[x_, a]). */
    {
        Expr* ops_bind = NULL;
        Expr* ops_cond = NULL;
        Expr* ops = ops_unwrap_c(pats[0], &ops_bind, &ops_cond);
        if (ops) {
            size_t nq = ops->data.function.arg_count;
            Expr** qs = malloc((nq ? nq : 1) * sizeof(Expr*));
            size_t w = 0;
            for (size_t i = 0; i < nq; i++)
                if (pat_is_literal(ops->data.function.args[i])) qs[w++] = ops->data.function.args[i];
            for (size_t i = 0; i < nq; i++)
                if (!pat_is_literal(ops->data.function.args[i])) qs[w++] = ops->data.function.args[i];
            size_t lo, hi;
            pat_width(ops, &lo, &hi);
            size_t lmin = lo, lmax = hi < n_exprs ? hi : n_exprs;
            if (n_pats == 1) { lmin = n_exprs; if (n_exprs < lo || n_exprs > hi) lmax = 0, lmin = 1; }
            bool r = false;
            bool* used = calloc(n_exprs ? n_exprs : 1, sizeof(bool));
            for (size_t L = lmin; L <= lmax && !r; L++) {
                r = ops_assign(exprs, L, used, qs, 0, nq, exprs + L, n_exprs - L,
                               pats, n_pats, env, condition, pat_head, total_pats,
                               parent, ops_bind, ops_cond);
            }
            free(used);
            free(qs);
            return r;
        }
    }

    return false;
}

/* Named PatternSequence / sequence alternative, Longest / Shortest or a
 * guarded PatternSequence (see where match_args_internal calls it). */
static MATCH_NOINLINE bool mai_named_seq(Expr** exprs, size_t n_exprs, Expr** pats,
                                         size_t n_pats, MatchEnv* env, Expr* condition,
                                         Expr* pat_head, size_t total_pats,
                                         ParentMatch* parent, Expr* opt_pat,
                                         Expr* bind_sym, Expr* extra_bind_sym,
                                         Expr* seq_cond, bool is_longest, bool named_seq_alt) {
    Expr* named_alt_slot = opt_pat;
    Expr** qs = named_seq_alt ? &named_alt_slot : opt_pat->data.function.args;
    size_t m = named_seq_alt ? 1 : opt_pat->data.function.arg_count;
    for (size_t t = 0; t <= n_exprs; t++) {
        size_t k = is_longest ? n_exprs - t : t;
        size_t saved = env->count;
        /* Full boolean sub-match of exprs[0..k) against q1..qm (parent NULL
         * => success when both sub-lists are exhausted, without firing the
         * outer callback). */
        if (match_args_internal(exprs, k, qs, m, env, NULL, pat_head, m, NULL)) {
            bool okbind = true;
            Expr* names[2] = { bind_sym, extra_bind_sym };
            for (int nb = 0; nb < 2 && okbind; nb++) {
                if (!names[nb] || names[nb]->type != EXPR_SYMBOL) continue;
                Expr* seqv = expr_new_function(expr_new_symbol(SYM_Sequence), NULL, k);
                for (size_t i = 0; i < k; i++)
                    seqv->data.function.args[i] = expr_copy(exprs[i]);
                Expr* existing = env_get(env, names[nb]->data.symbol.name);
                if (existing) { if (!expr_eq(seqv, existing)) okbind = false; }
                else env_set(env, names[nb]->data.symbol.name, seqv);
                expr_free(seqv);
            }
            if (okbind && seq_cond && !eval_seq_conditions(seq_cond, env)) okbind = false;
            if (okbind && match_args_internal(exprs + k, n_exprs - k, pats + 1,
                    n_pats - 1, env, condition, pat_head, total_pats, parent))
                return true;
        }
        env_rollback(env, saved);
    }
    return false;
}

/* OptionsPattern[] in first position (see where match_args_internal calls it). */
static MATCH_NOINLINE bool mai_options_seq(Expr** exprs, size_t n_exprs, Expr** pats,
                                           size_t n_pats, MatchEnv* env, Expr* condition,
                                           Expr* pat_head, size_t total_pats,
                                           ParentMatch* parent, Expr* opt_pat,
                                           Expr* bind_sym, Expr* extra_bind_sym,
                                           Expr* seq_cond, uint32_t hattr) {
    /* Not necessarily the last pattern element: s[a__, OptionsPattern[]]
     * on an Orderless head is sorted to s[OptionsPattern[], a__], and
     * t[OptionsPattern[], a_] matches t[x] in the reference. So the slot
     * takes a PREFIX of option arguments -- the longest first, down to
     * none -- and the rest goes to the later pattern elements. As the last
     * element only the whole run can succeed, as before. */
    if ((hattr & ATTR_ORDERLESS) && n_exprs > 0) {
        /* Under an Orderless head the arguments are in canonical order, so
         * the options need not lead: h[1, o -> v] against the sorted LHS
         * h[OptionsPattern[], a_] (issue #123). Move the option arguments
         * to the front -- stable, so their relative order is kept -- and
         * take a prefix of THAT, longest first, as below. */
        Expr** ord = malloc(sizeof(Expr*) * n_exprs);
        size_t nopt = 0, k = 0;
        for (size_t i = 0; i < n_exprs; i++)
            if (mo_is_option_rule(exprs[i]) || mo_is_list(exprs[i])) ord[k++] = exprs[i];
        nopt = k;
        for (size_t i = 0; i < n_exprs; i++)
            if (!(mo_is_option_rule(exprs[i]) || mo_is_list(exprs[i]))) ord[k++] = exprs[i];
        bool ok = false;
        for (size_t take = nopt + 1; take-- > 0 && !ok; ) {
            if (n_pats == 1 && take != n_exprs) continue;
            ok = opt_match_prefix(ord, take, n_exprs, pats, n_pats, opt_pat, bind_sym,
                                  extra_bind_sym, seq_cond, env, condition, pat_head,
                                  total_pats, parent);
        }
        free(ord);
        return ok;
    }
    size_t run = 0;                    /* leading arguments that are options */
    while (run < n_exprs && (mo_is_option_rule(exprs[run]) || mo_is_list(exprs[run]))) run++;
    for (size_t take = run + 1; take-- > 0; ) {
        if (n_pats == 1 && take != n_exprs) continue;   /* last slot: everything */
        if (opt_match_prefix(exprs, take, n_exprs, pats, n_pats, opt_pat, bind_sym,
                             extra_bind_sym, seq_cond, env, condition, pat_head,
                             total_pats, parent))
            return true;
    }
    return false;
}

static bool match_args_internal(Expr** exprs, size_t n_exprs, Expr** pats, size_t n_pats, MatchEnv* env, Expr* condition, Expr* pat_head, size_t total_pats, ParentMatch* parent) {

    if (n_pats == 0) {
        if (n_exprs != 0) return false;

        if (condition && !eval_guard_true(condition, env)) return false;

        return call_parent(env, parent);
    }

    /* The head's attributes, and the level's element properties in one pass
     * (a table load each, see pat_props): which constructs the level holds at
     * all decides which of the steps below can apply.  PP_FLATGRP is asked
     * only under an Orderless and Flat head (lvl_flat), and masked otherwise. */
    uint32_t hattr = 0;
    if (pat_head && pat_head->type == EXPR_SYMBOL) {
        SymbolDef* hd = symtab_node_def(pat_head);
        hattr = hd ? hd->attributes : 0;
    }
    const char* lvl_flat =
        ((hattr & (ATTR_ORDERLESS | ATTR_FLAT)) == (ATTR_ORDERLESS | ATTR_FLAT))
        ? pat_head->data.symbol.name : NULL;
    unsigned f0 = pat_props(pats[0], lvl_flat);
    unsigned lvl = f0;
    for (size_t i = 1; i < n_pats; i++) lvl |= pat_props(pats[i], lvl_flat);
    if (!lvl_flat) { f0 &= ~(unsigned)PP_FLATGRP; lvl &= ~(unsigned)PP_FLATGRP; }

    /* HoldPattern is transparent to matching, including for the width of an
     * argument: {HoldPattern[({1} | {-1})..]} matches {{1}, {1}} and
     * {HoldPattern[__]} matches {1, 2}, as in the reference (FeynCalc's
     * FCMellinJoin checks its eta signs that way).  Unwrapped into a
     * temporary array; every continuation runs inside the recursive call. */
    if (lvl & PP_HOLDPAT) {
        Expr** np = malloc(sizeof(Expr*) * n_pats);
        for (size_t j = 0; j < n_pats; j++) {
            Expr* pj = pats[j];
            while (pj->type == EXPR_FUNCTION && pj->data.function.head->type == EXPR_SYMBOL
                   && SYM_IS_HOLDPATTERN(pj->data.function.head->data.symbol.name)
                   && pj->data.function.arg_count == 1)
                pj = pj->data.function.args[0];
            np[j] = pj;
        }
        bool r = match_args_internal(exprs, n_exprs, np, n_pats, env, condition,
                                     pat_head, total_pats, parent);
        free(np);
        return r;
    }

    if (n_pats >= 2 && (lvl & PP_PRIORITY)) {
        /* Shortest[p, pri] / Longest[p, pri] reorder the level's choices. */
        int pr = match_args_priority(exprs, n_exprs, pats, n_pats, env, condition,
                                     pat_head, total_pats, parent);
        if (pr >= 0) return pr == 1;
    }

    /* Deterministic prefix, matched iteratively.  Each pattern element is
     * otherwise matched with "the rest of this level" as its continuation, so
     * the C stack -- and match_recursion_depth, bounded by $RecursionLimit --
     * grows by one level PER ARGUMENT: MatchQ[e, e] failed for a 512-term sum
     * (issue #116).  An element that can match in exactly one way never needs
     * that continuation, because there is no alternative assignment to
     * backtrack into, so a leading run of them is consumed in a loop:
     *   - ordered, non-Flat head: a literal, `_`, `_h`, `x_` or `x_h` takes
     *     exactly the next argument;
     *   - Orderless head: a literal takes the FIRST equal argument, as the
     *     lit_elem path below does (one candidate, no bindings).
     * Only a leading run is taken, so the order in which the remaining
     * elements enumerate their matches (ReplaceList) is unchanged. */
    if (n_pats >= 2 && n_exprs > 0 && pat_head && pat_head->type == EXPR_SYMBOL
        && (f0 & (PP_BLANK1 | PP_LIT))) {
        uint32_t at = hattr;
        size_t saved = env->count;
        if (!(at & (ATTR_FLAT | ATTR_ORDERLESS))) {
            size_t i = 0;
            while (i < n_pats && i < n_exprs
                   && (pat_props(pats[i], NULL) & (PP_BLANK1 | PP_LIT))) {
                if (!match_internal(exprs[i], pats[i], env, NULL)) {
                    env_rollback(env, saved);
                    return false;
                }
                i++;
            }
            bool r = match_args_internal(exprs + i, n_exprs - i, pats + i, n_pats - i, env,
                                         condition, pat_head, total_pats, parent);
            if (!r) env_rollback(env, saved);
            return r;
        }
        if ((at & ATTR_ORDERLESS) && (f0 & PP_LIT)) {
            /* A literal headed by a Flat pattern head could equal a GROUP of
             * arguments; leave that to the general path. */
            Expr** rem = malloc(n_exprs * sizeof(Expr*));
            memcpy(rem, exprs, n_exprs * sizeof(Expr*));
            size_t m = n_exprs, j = 0;
            while (j < n_pats && pp_is_literal(pats[j])
                   && !(pats[j]->type == EXPR_FUNCTION && expr_eq(pats[j]->data.function.head, pat_head))) {
                size_t idx = 0;
                while (idx < m && !expr_eq(rem[idx], pats[j])) idx++;
                if (idx == m) { free(rem); return false; }
                memmove(rem + idx, rem + idx + 1, (m - idx - 1) * sizeof(Expr*));
                m--;
                j++;
            }
            if (j > 0) {
                bool r = match_args_internal(rem, m, pats + j, n_pats - j, env,
                                             condition, pat_head, total_pats, parent);
                free(rem);
                if (!r) env_rollback(env, saved);
                return r;
            }
            free(rem);
        }
    }

    /* PatternSequence, a sequence alternative or an OrderlessPatternSequence
     * in first position (mai_first_seq). */
    if (f0 & (PP_PSEQ | PP_SEQALT | PP_OPS))
        return mai_first_seq(exprs, n_exprs, pats, n_pats, env, condition, pat_head,
                             total_pats, parent, f0);

    /* Constraint ordering for Orderless AC-matching.  In an Orderless head a
     * leading variable-length sequence blank (__/___) forces the matcher to
     * enumerate every subset of the subject for that blank *before* a later,
     * highly-selective fixed element gets a chance to fail-fast -- making the
     * match exponential on large sums/products.  (Concretely, the trig
     * Pythagorean simplification rules `Cosh[x_]^2 - Sinh[x_]^2 + r___`
     * applied to a ~20-term expansion cost ~2 s per rule, and the enclosing
     * Simplify hung.)  Pattern-element order is semantically irrelevant for an
     * Orderless head, so stably move the variable-length sequence blanks to
     * the end; the fixed elements then prune first (O(n) instead of O(2^n)).
     * Under a Flat head a plain blank (x_, x_:0) also takes a group, and so
     * enumerates subsets like x__: it moves too, behind every element that
     * takes exactly one operand (Plus[n_?NumberQ o1_., o2_:0] sorts o2_ first
     * and enumerated every subset of a sum for it).  This is also the order
     * the reference enumerates in: leftover-takers come last.  An Optional
     * element is judged by what it wraps -- r_. in a Flat head takes the
     * leftover like r_, and its default only when nothing is left over:
     * ReplaceList[s[1] s[2] s[3], r_. s[a_] :> {r, a}] lists a = 1, 2, 3 in
     * turn with r the rest, as r_ s[a_] does.  Skipped (as before) when an
     * element carries a positional default (x_.) whose value may depend on its
     * index, which reordering would shift: a head other than Plus/Times while
     * Default has rules.  x_:0 carries its own default and moves freely. */
    /* Stack scratch shared by the reorder below (its first n_pats slots, when
     * it reorders) and the Orderless subset / remainder / combination block
     * (oscratch, after them), so neither costs a malloc in the common case. */
    Expr* reorder_storage[MATCH_REORDER_CAP];
    size_t local_used = 0;
    /* Nothing to move and no Optional to vary when the level holds neither an
     * Optional nor a leftover-taker (the common case, and every continuation
     * of a level already reordered). */
    if (n_pats >= 2 && (hattr & ATTR_ORDERLESS) && pat_head && pat_head->type == EXPR_SYMBOL
        && (lvl & (PP_OPT | PP_VARSEQ | PP_FLATGRP))) {
        const char* flat_hn = lvl_flat;
        /* Is an element a leftover-taker -- a sequence blank, or (Flat head
         * flat_hn) an element that may take a group -- judged by what an
         * Optional wraps?  Those are matched after the fixed elements.  Read
         * from its flags taken with flat_hn (PP_FLATGRP is masked without a
         * Flat head, as in the level pass). */
#define MATCH_LATE_F(f) (((f) & (PP_VARSEQ | PP_FLATGRP)) != 0)
#define MATCH_LATE(q) \
        MATCH_LATE_F(pat_props((q), flat_hn) & (flat_hn ? ~0u : ~(unsigned)PP_FLATGRP))
        bool any_opt = false, pos_dep = false, need = false, seen_seq = false;
        for (size_t i = 0; i < n_pats; i++) {
            unsigned pf = pat_props(pats[i], flat_hn);
            if (!flat_hn) pf &= ~(unsigned)PP_FLATGRP;
            if (pf & PP_OPT) {
                any_opt = true;
                if ((pf & PP_POSOPT) && !defaults_position_free(pat_head)) { pos_dep = true; break; }
            }
            if (MATCH_LATE_F(pf)) seen_seq = true;
            else if (seen_seq) need = true;  /* fixed element after a blank */
        }
        if (!pos_dep && need) {
            /* Fast path: reorder into the stack buffer for the common case.
             * For a very wide pattern (> MATCH_REORDER_CAP elements) fall
             * back to a heap buffer and recurse once so the fail-fast
             * ordering still applies -- the recursive call sees fixed
             * elements first, so `need` is false and it does not re-reorder.
             * This keeps the O(2^n) blowup fix working at any width without
             * an arbitrary element cap or a per-call malloc in the common
             * case. */
            Expr** dst = reorder_storage;
            Expr** heap = NULL;
            if (n_pats > MATCH_REORDER_CAP) {
                heap = malloc(n_pats * sizeof(Expr*));
                dst = heap;
            }
            size_t w = 0;
            for (size_t i = 0; i < n_pats; i++)
                if (!MATCH_LATE(pats[i])) dst[w++] = pats[i];
            for (size_t i = 0; i < n_pats; i++)
                if (MATCH_LATE(pats[i])) dst[w++] = pats[i];
            if (heap) {
                bool r = match_args_internal(exprs, n_exprs, heap, n_pats, env,
                                             condition, pat_head, total_pats, parent);
                free(heap);
                return r;
            }
            pats = dst;
            local_used = n_pats;
        }
        /* Optional defaults are the OUTERMOST loop of a level: every match
         * with no slot defaulted comes first, then those with the last
         * Optional slot defaulted, ..., the earliest one counting most:
         * ReplaceList[s[1] s[2] s[3], r_. q_. s[a_] :> {r, q, a}] gives
         * the six {s[i], s[j], a} first, then the three r -> 1, then the
         * three q -> 1.  The in-place default (after the element's own
         * choices) gives that order on its own when the Optional slot is
         * first, or last behind slots of fixed width (whose consumption
         * fixes whether anything is left for it); otherwise split here. */
        if (any_opt && !pos_dep && opt_variants_needed(pats, n_pats, flat_hn))
            return match_optional_variants(exprs, n_exprs, pats, n_pats, env, condition,
                                           pat_head, total_pats, parent);
    }
#undef MATCH_LATE
#undef MATCH_LATE_F

    Expr* p = pats[0];

    /* The element, destructured once (ElemPeel): the wrappers peeled from it
     * (Pattern name, Shortest / Longest, Optional), and what each step below
     * found.  Copied out at once: a nested match may reuse the table slot. */
    const ElemPeel* pk_d = pat_peel(p);
    const unsigned pk = pk_d->bits;
    bool is_optional = (pk & EP_OPTIONAL) != 0;
    bool is_shortest = (pk & EP_SHORTEST) != 0;
    bool is_longest = (pk & EP_LONGEST) != 0;
    Expr* opt_container = pk_d->opt_container;
    Expr* bind_sym = pk_d->bind_sym;
    Expr* opt_pat = pk_d->opt_pat;
    Expr* seq_test = pk_d->seq_test;
    Expr* seq_cond = pk_d->seq_cond;
    Expr* extra_bind_sym = pk_d->extra_bind_sym;
    Expr* inner_p = pk_d->inner_p;
    Expr* p_sym = pk_d->p_sym;
    Expr* b_head = pk_d->b_head;
    Expr* rep_pat = pk_d->rep_pat;
    const char* cap_hn = pk_d->cap_hn;
    int min_len = pk_d->min_len;
    int max_len = pk_d->max_len;
    pk_d = NULL;

    /* Named PatternSequence: x:PatternSequence[q1..qm] binds x to the Sequence
     * of the arguments consumed by q1..qm.  (The unnamed form is spliced away
     * before the reorder block; this handles the bound form, which the peeling
     * loop leaves as bind_sym=x, opt_pat=PatternSequence[...].)  We enumerate
     * the prefix length k, require exprs[0..k) to fully match the sub-patterns,
     * bind x to that prefix, and recurse on the remainder.  Note: the prefix
     * sub-match takes the first internal assignment of q1..qm; it does not
     * backtrack the internal split against the outer remainder, which only
     * matters for PatternSequence bodies that themselves contain sequence
     * blanks. */
    /* The same applies to a named sequence alternative, x:(PatternSequence[a,
     * b] | c): the body is matched as a one-pattern sequence (the unnamed
     * splice above then picks the branch) and x binds what it consumed. */
    bool named_seq_alt = (pk & EP_NAMEDALT) != 0;
    /* Longest[...] / Shortest[...] around a PatternSequence (named or not)
     * also lands here once the wrapper is peeled: Longest tries the longest
     * prefix first, Shortest (the default order) the shortest.  The unnamed
     * Longest[PatternSequence[a, b]] used to fall through to the
     * single-argument matcher and never match (audit PatternSequence#2). */
    if (pk & EP_NAMEDPS)
        return mai_named_seq(exprs, n_exprs, pats, n_pats, env, condition, pat_head,
                             total_pats, parent, opt_pat, bind_sym, extra_bind_sym,
                             seq_cond, is_longest, named_seq_alt);

    /* OptionsPattern[]: consume the remaining option arguments (each a
     * Rule/RuleDelayed with a symbol/string name, or a List of such rules),
     * flatten them, and bind the collected options under the reserved key
     * SYM_EnvOptionsPattern so OptionValue can resolve them when the rule fires.
     * It is the least-specific, variable-arity slot, so it greedily takes the
     * whole trailing option run; any remaining non-option argument makes this
     * rule fail to match (e.g. f[OptionsPattern[]] does not match f[x]). */
    if (pk & EP_OPTSPAT)
        return mai_options_seq(exprs, n_exprs, pats, n_pats, env, condition, pat_head,
                               total_pats, parent, opt_pat, bind_sym, extra_bind_sym,
                               seq_cond, hattr);

    if (is_optional && is_shortest) {
        size_t saved_env_count = env->count;
        Expr* def_val = NULL;
        if (opt_container->data.function.arg_count == 2) {
            def_val = expr_copy(opt_container->data.function.args[1]);
        } else {
            def_val = get_default_value(pat_head, total_pats - n_pats + 1, total_pats);
        }

        if (def_val) {
            Expr* p_sym = bind_sym;
            Expr* inner_p = opt_pat;
            if (!p_sym) is_pattern(opt_pat, &p_sym, &inner_p);
            bool consistent = true;
            if (p_sym && p_sym->type == EXPR_SYMBOL) {
                Expr* existing = env_get(env, p_sym->data.symbol.name);
                if (existing) {
                    if (!expr_eq(existing, def_val)) consistent = false;
                } else {
                    env_set(env, p_sym->data.symbol.name, def_val);
                }
            }
            expr_free(def_val);


            if (consistent && match_args_internal(exprs, n_exprs, pats + 1, n_pats - 1, env, condition, pat_head, total_pats, parent)) {
                return true;
            }
            env_rollback(env, saved_env_count);
        }
    }

    /* inner_p / p_sym: the element without its name, and the name.  A
     * sequence blank or a Repeated takes a run of arguments.  A malformed
     * repeat spec is reported here, at every attempt as before, and the
     * element is then matched as one argument. */
    bool is_seq = (pk & EP_SEQ) != 0;
    bool is_rep = (pk & EP_REP) != 0;
    if (pk & EP_REP_BAD) {
        Expr* rp = NULL; int rlo = 0, rhi = -1;
        (void)is_repeated_ex(inner_p, &rp, &rlo, &rhi, true);
    }

    bool is_orderless = pat_head && pat_head->type == EXPR_SYMBOL && (hattr & ATTR_ORDERLESS);
    bool is_flat = pat_head && pat_head->type == EXPR_SYMBOL && (hattr & ATTR_FLAT);

    size_t min_k, max_k;
    if (is_seq) {
        min_k = min_len;
        max_k = n_exprs;
        /* The LAST pattern element must consume every remaining argument --
         * nothing follows it to take the rest -- so only k = n_exprs can
         * succeed. Fixing it here avoids enumerating all C(n_exprs, k) subsets
         * for each k < n_exprs under an Orderless head: that is the 2^n blowup
         * that made e.g. Plus[x__, y__] over a wide sum hang, because the
         * trailing y__ tried every subset before taking all of them. */
        if (n_pats == 1) {
            if ((size_t)min_len <= n_exprs) { min_k = max_k = n_exprs; }
            else { min_k = 1; max_k = 0; }   /* not enough args for this blank */
        }
    } else if (is_rep && (pk & EP_REP_VARW)) {
        /* A variable-width body (PatternSequence[...].., (p | PatternSequence[
         * ...]).., x__..): the repeat bounds count UNITS, not arguments, and a
         * unit's width is only known while matching, so offer every span and
         * let rep_units_match decide. The last pattern element must consume
         * everything that is left. */
        min_k = 0;
        max_k = n_exprs;
        if (n_pats == 1) min_k = n_exprs;
    } else if (is_rep) {
        min_k = min_len;
        max_k = (max_len == -1 || max_len > (int)n_exprs) ? n_exprs : (size_t)max_len;
        if (n_pats == 1) {
            /* Same "last element consumes all" constraint, within the repeat
             * bounds; k = n_exprs is the only candidate. */
            if ((size_t)min_len <= n_exprs
                && (max_len == -1 || (size_t)max_len >= n_exprs)) {
                min_k = max_k = n_exprs;
            } else { min_k = 1; max_k = 0; }
        }
    } else if (is_flat) {
        min_k = 1;
        max_k = n_exprs;
        /* Pruning: if inner_p is a specific Function pattern whose head
         * is neither pat_head's symbol nor a pattern-construct head that
         * may match anything, then no constructed
         * Function[pat_head, subset...] (k > 1) can ever match it -- it
         * would fail at the head check, and OneIdentity does not make
         * one (see below). Without this guard the orderless+Flat enumeration is
         * exponential in the factor count even though k > 1 cannot
         * succeed -- dominates Simplify on multi-factor trig products. */
        if ((pk & EP_CAP_HEAD) && cap_hn != pat_head->data.symbol.name) {
            /* A call on another head matches ONE operand, never a group
             * pat_head[subset]: not even when that head is OneIdentity and
             * its other arguments have defaults.  In the reference
             * MatchQ[2 x y, y_^n_. x] is False and ReplaceList[a + b + c,
             * n_ o1_. + o2_ :> ...] binds n to a, b or c alone; offering the
             * group spans gave those extra matches and made the pattern
             * n_?NumberQ o1_. + o2_:0 exponential in the length of the sum
             * (FeynCalc's DotSimplify: 4 s on a 16-term sum).  (A head that
             * is a pattern construct may match a group, and is not capped.) */
            max_k = (n_exprs > 0) ? 1 : 0;
        } else if (pk & EP_CAP_ALWAYS) {
            /* A call with a pattern (or compound) head, g_[y__] or _[x_],
             * matches one operand, never a group pat_head[subset]: in the
             * reference ReplaceList[ff[a[1], b[2], c[3]], ff[g_[y__], c[3]]
             * :> ...] (ff Flat, Orderless) is {}, and an UpValue
             * q[z_, x_] f_[y__] never tries f -> Times over the other
             * factors (FeynCalc's DiracTrace PairContract rules).
             * A literal atom (integer/real/symbol/string/bigint) as a
             * pattern element can only match a single subject element that
             * is structurally equal to it: a constructed pat_head[subset]
             * with k > 1 is a Function and can never equal an atom, so the
             * Flat subset enumeration (max_k = n_exprs) is pure wasted work,
             * exponential in the argument count. Cap it at 1. This is the
             * atomic analogue of the Function-pattern pruning above; e.g.
             * the Pythagorean rule `1 - Cos[x_]^2 + r___`, whose literal `1`
             * element otherwise drove a 2^n subset scan over a large sum. */
            max_k = (n_exprs > 0) ? 1 : 0;
        }
        /* The last element must consume every remaining operand, as for a
         * trailing sequence blank above: only k = n_exprs can succeed. */
        if (n_pats == 1) {
            if (n_exprs >= min_k && n_exprs <= max_k) min_k = max_k = n_exprs;
            else { min_k = 1; max_k = 0; }
        }
    } else {
        min_k = 1;
        max_k = (n_exprs > 0) ? 1 : 0;
    }

    /* Anchor screen (ordered Flat head only).  When this element can take a
     * variable span and the NEXT element is a screenable anchor (it consumes
     * exactly the one operand that follows this element's span, and its
     * standalone match is necessary -- see flat_elem_screenable), a span k is
     * viable only if exprs[k] exists and passes the anchor on its own.  Skipping
     * the other spans removes the group build + downstream match for each, so
     * `And[x_, Not[x_]]` against a long conjunction costs one cheap operand
     * test per span instead of an And[...] group per span.  Only spans that
     * would fail anyway are skipped, in the same order, so the first match --
     * and therefore the result -- is unchanged. */
    Expr* anchor_next = NULL;
    const char* anchor_head = NULL;
    if (is_flat && !is_orderless && n_pats >= 2 && min_k < max_k &&
        pat_head && pat_head->type == EXPR_SYMBOL &&
        flat_elem_screenable(pats[1], pat_head->data.symbol.name)) {
        anchor_next = pats[1];
        anchor_head = flat_anchor_head(anchor_next);
        if (max_k >= n_exprs) {
            if (n_exprs == 0) { min_k = 1; max_k = 0; }  /* no operand for the anchor */
            else max_k = n_exprs - 1;
        }
    }

    /* A width forced by a priority level (match_args_priority). */
    if (g_forced_n) {
        size_t fw;
        if (forced_width_of(p, &fw)) {
            if (fw >= min_k && fw <= max_k) min_k = max_k = fw;
            else { min_k = 1; max_k = 0; }
        }
    }

    /* Orderless scratch: the subset (k elements), the remainder (n - k) and the
     * index combination (k ints) of every span and every combination tried by
     * the loop below fit in ONE block of n_exprs pointers + n_exprs ints.  Each
     * combination's recursion has returned before the next combination is
     * extracted, so the block is reused throughout.  It lives in the frame's
     * scratch (reorder_storage, after the reorder's slots) whenever it fits,
     * and on the heap only for a wider level: the malloc/free pair it cost at
     * every Orderless call was a sixth of the time of the issue #211 loops. */
    Expr** oscratch = NULL;
    bool oscratch_heap = false;
    if (is_orderless && min_k <= max_k && n_exprs > 0) {
        /* n_exprs pointers, then n_exprs ints rounded up to pointer slots:
         * in the frame's scratch after the reorder's slots when they fit. */
        size_t slots = n_exprs + (n_exprs * sizeof(int) + sizeof(Expr*) - 1) / sizeof(Expr*);
        if (local_used + slots <= MATCH_REORDER_CAP) {
            oscratch = reorder_storage + local_used;
        } else {
            oscratch = malloc(slots * sizeof(Expr*));
            oscratch_heap = true;
        }
    }
#define OSCRATCH_RELEASE() do { if (oscratch_heap) free(oscratch); } while (0)

    /* Enumeration order.  The reference enumerates the matches of one level
     * (one call's arguments) in this order, for every head:
     *   1. outermost, the Optional defaults of the level's slots
     *      (match_optional_variants);
     *   2. then WHICH elements go to which slot -- slots in canonical pattern
     *      order, leftover-takers last (the reorder above); for an ordered
     *      head this is the sequence split;
     *   3. innermost, for that fixed assignment, each slot's own internal
     *      alternatives (the orientations of a nested Orderless Aa[i_, j_],
     *      a nested split f[x__, y__], an Alternatives branch, an inner
     *      Optional), slot by slot in slot order -- before any element moves
     *      to another slot.
     * So with Aa Orderless, ReplaceList[ch[e, j] ch[x, i] Aa[i, j],
     * r_ ch[a_, ii_] Aa[ii_, jj_] :> {ii, r}] is {{j, ch[x, i]}, {i, ch[e, j]}}:
     * the ch slot takes ch[e, j] first, and Aa's second orientation is tried
     * before ch moves on to ch[x, i].  A rule condition is checked at the end
     * of the whole assignment, so it backtracks into the alternatives first.
     *
     * Plain backtracking nests 2 inside 3 for a slot that matches with
     * alternatives (its match is the continuation's outer loop), so such a
     * slot is DEFERRED: its element is chosen and recorded, the later slots
     * choose theirs, and once the level is fully assigned the deferred matches
     * run in slot order (defer_run_all), with their alternatives backtracking
     * against each other, then the condition, then the parent.  Deferral only
     * happens where it changes the order: the slot has alternatives
     * (pat_lit_malt) and some later slot still has a choice of elements --
     * or an earlier slot of the level is already deferred (whose alternatives
     * must then stay outside this slot's).  A slot that matches its element
     * in at most one way -- the common case -- is matched in place as before,
     * so both nestings visit the same states and nothing extra is done.
     * Before recording a deferral the whole chain is probed once (does it
     * have any consistent assignment with this element?), so an element that
     * cannot match its slot is still pruned before the later slots search. */
    bool defer_slot = false, defer_probe = false;
    if (!is_seq && !is_rep && min_k <= max_k) {
        bool parent_defer = parent && parent->kind == PM_DEFER;
        bool later = false;
        if (n_pats >= 3) {
            if (is_orderless || is_flat) later = true;
            else
                for (size_t i = 1; i < n_pats && !later; i++)
                    if (!pat_is_single_elem(pats[i])) later = true;
        }
        if ((later || parent_defer) && !(parent_defer && condition)) {
            defer_slot = (pat_props(inner_p, NULL) & PP_MULTIALT)
                || (parent_defer && pat_contains_head(inner_p, SYM_Condition, NULL));
            /* A probe pays whenever some slot follows: even a forced
             * leftover-taker builds its group before the end of the level. */
            defer_probe = n_pats >= 2;
        }
    }
    /* After a deferral, a slot matched in place re-checks the deferred chain
     * against what it bound (CheckFrame) -- unless it is the last slot, whose
     * continuation runs the chain anyway. */
    bool defer_check = !defer_slot && n_pats >= 2 && parent && parent->kind == PM_DEFER;

    if (min_k <= max_k) {
        for (size_t step = 0; step <= max_k - min_k; step++) {
            size_t k = is_longest ? (max_k - step) : (min_k + step);
            if (k > n_exprs) continue;
            if (anchor_next && !flat_anchor_accepts(exprs[k], anchor_next, anchor_head)) continue;

            /* comb (the index combination) is only consumed by extract_subset
             * and advanced by next_combination -- both Orderless-only below.
             * For an ordered head the consumed run is always the prefix, so skip
             * filling it entirely. */
            int* comb = NULL;
            if (k > 0 && is_orderless) {
                comb = (int*)(oscratch + n_exprs);
                for (int i = 0; i < (int)k; i++) comb[i] = i;
            }

        /* The matched elements of a plain, unnamed, untyped sequence blank
         * (`__`/`___` with no bound name, head restriction, or per-element
         * test, and not a Repeated) are never read -- only the remainder is
         * recursed into. Skip allocating and filling `subset` in that case; for
         * a leading `___` scanned across a long list this halves the per-attempt
         * memory traffic (e.g. the duplicate-search `{___, x_, ___, x_, ___}`). */
        bool need_subset = !(is_seq && !b_head && !seq_test && !p_sym);
        /* A literal element (no pattern construct, no name) of an Orderless
         * head can only take an argument equal to itself, and every such
         * argument leaves the same bindings and an equal remainder. So it is
         * matched against the FIRST equal argument only:
         * ReplaceList[o[a, a], o[a, x_] :> x] is {a}, not {a, a}.
         * Unequal candidates are skipped without building the continuation. */
        bool lit_elem = is_orderless && k == 1 && !is_seq && !is_rep && !p_sym
                        && pp_is_literal(inner_p);
        bool lit_done = false;
        do {
            /* For an ordered (non-Orderless) head the do-while runs exactly once
             * with comb = [0..k-1] (next_combination is gated on is_orderless
             * below): the consumed elements are the contiguous prefix
             * exprs[0..k-1] and the remainder is the contiguous suffix exprs[k..].
             * Borrow both as slices of the caller's array instead of
             * malloc+extract_subset -- this removes the O(n) remainder copy paid
             * at EVERY pattern element, which (once atomic re-eval became cheap)
             * dominated `list //. {a_, b_, r___}`. The borrowed arrays are
             * read-only here (type checks, and expr_copy into seq_val/matched_val)
             * and in the recursive callee, so sharing is safe. `_owned` holds the
             * heap copies to free; they stay NULL in the borrow case, so the
             * Only the Orderless path copies, into the per-call oscratch. */
            Expr** subset = NULL;
            Expr** remainder = NULL;
            if (!is_orderless) {
                subset = exprs;                 /* only [0..k-1] are read */
                remainder = exprs + k;          /* contiguous suffix */
            } else {
                Expr** subset_buf = (k > 0 && need_subset) ? oscratch : NULL;
                Expr** remainder_buf = (n_exprs - k > 0) ? oscratch + k : NULL;
                extract_subset(exprs, n_exprs, comb, (int)k, subset_buf, remainder_buf);
                subset = subset_buf;
                remainder = remainder_buf;
            }

            size_t saved_env = env->count;

            if (is_seq || is_rep) {
                bool type_ok = true;
                bool rep_variable = false;
                Expr* rep_slot = NULL; Expr** rep_unit = NULL; size_t rep_um = 0;
                if (p_sym) {
                    /* Already-bound sequence name of a different length: the
                     * Sequence built below can never equal it -- reject before
                     * the per-element tests and the O(k) build. */
                    Expr* ex = env_get(env, p_sym->data.symbol.name);
                    if (ex && ex->type == EXPR_FUNCTION && ex->data.function.head &&
                        ex->data.function.head->type == EXPR_SYMBOL &&
                        ex->data.function.head->data.symbol.name == SYM_Sequence &&
                        ex->data.function.arg_count != k)
                        type_ok = false;
                }
                if (!type_ok) {
                    /* fall through to the rollback below */
                } else if (is_seq) {
                    if (b_head) {
                        for (size_t i = 0; i < k; i++) {
                            if (!blank_head_matches(subset[i], b_head)) { type_ok = false; break; }
                        }
                    }
                    /* __?test / ___?test: the PatternTest applies to every
                     * matched element of the sequence. */
                    if (type_ok && seq_test) {
                        for (size_t i = 0; i < k; i++) {
                            if (!apply_pattern_test(subset[i], seq_test)) { type_ok = false; break; }
                        }
                    }
                } else if (is_rep) {
                    if (rep_unit_split(rep_pat, &rep_slot, &rep_unit, &rep_um)) {
                        rep_variable = true;    /* matched below, with a continuation */
                    } else {
                        for (size_t i = 0; i < k; i++) {
                            if (!match_internal(subset[i], rep_pat, env, NULL)) { type_ok = false; break; }
                        }
                    }
                }

                if (type_ok) {
                    SeqCommit sc = { subset, k, p_sym, extra_bind_sym, seq_cond,
                                     remainder, n_exprs - k, pats + 1, n_pats - 1,
                                     condition, pat_head, total_pats, parent };
                    /* A variable-width repeat hands the commit step to the unit
                     * search as its continuation, so a failure after it (or
                     * ReplaceList asking for more) re-splits the units. */
                    bool done = rep_variable
                        ? rep_units_match(subset, k, rep_unit, rep_um, min_len, max_len, env,
                                          is_orderless ? NULL : pat_head, seq_commit, &sc)
                        : seq_commit(env, &sc);
                    if (done) {
                        OSCRATCH_RELEASE();
                        return true;
                    }
                }
            } else {
                Expr* matched_val = NULL;
                if (k > 1 && p_sym && !flat_group_may_equal(
                        env_get(env, p_sym->data.symbol.name), pat_head, subset, k)) {
                    /* Already-bound name (x_ ... x_): the group head[subset]
                     * cannot equal the binding, so bind_ok below would fail.
                     * Skip it without building the k-operand group -- for a
                     * repeated name in a Flat head this turns the per-split
                     * O(k) build into an O(1) reject. */
                } else if (k == 1) {
                    matched_val = expr_copy(subset[0]);
                } else if (k > 1) {
                    matched_val = expr_new_function(expr_copy(pat_head), NULL, k);
                    for (size_t i = 0; i < k; i++) {
                        matched_val->data.function.args[i] = expr_copy(subset[i]);
                    }
                }

                if (matched_val && lit_elem && !expr_eq(matched_val, inner_p)) {
                    expr_free(matched_val);     /* cannot equal the literal */
                    matched_val = NULL;
                } else if (lit_elem) {
                    lit_done = true;            /* the one candidate worth trying */
                }

                if (matched_val) {
                    size_t saved_env_inner = env->count;
                    /* Bind the element's name first, then match the inner pattern
                     * with the REST OF THIS LEVEL as its continuation.  Matching
                     * the inner pattern with no continuation committed to its first
                     * internal assignment: a nested Orderless Times could never
                     * re-split when the remaining arguments or the rule's /;
                     * condition then failed, so IntegrateTable[a_ f_, x_] /;
                     * FreeQ[a, x] missed z x^k whenever x^k sorted first (and
                     * MatchQ[g[z x^k], g[a_ f_] /; FreeQ[a, x]] was False).  With
                     * the continuation, a failure downstream backtracks into the
                     * nested enumeration, as in Mathematica; a pattern with a single
                     * inner assignment behaves exactly as before. */
                    bool bind_ok = true;
                    if (p_sym) {
                        Expr* existing = env_get(env, p_sym->data.symbol.name);
                        if (existing) bind_ok = expr_eq(matched_val, existing);
                        else env_set(env, p_sym->data.symbol.name, matched_val);
                    }
                    if (bind_ok && defer_slot) {
                        /* Record the assignment; the match runs at the end
                         * of the level (see "Enumeration order" above). */
                        DeferFrame df;
                        memset(&df, 0, sizeof df);
                        df.pm.kind = PM_DEFER;
                        df.elem = matched_val;
                        df.pat = inner_p;
                        if (parent && parent->kind == PM_DEFER) {
                            df.prev = (DeferFrame*)parent;
                            df.pm.condition = parent->condition;
                            df.pm.parent = parent->parent;
                        } else {
                            df.pm.condition = condition;
                            df.pm.parent = parent;
                        }
                        bool feasible = true;
                        if (defer_probe) {
                            size_t ps = env->count;
                            feasible = defer_run_all(env, &df, true);
                            env_rollback(env, ps);
                        }
                        if (feasible && match_args_internal(remainder, n_exprs - k, pats + 1,
                                                            n_pats - 1, env, NULL, pat_head,
                                                            total_pats, &df.pm)) {
                            expr_free(matched_val);
                            OSCRATCH_RELEASE();
                            return true;
                        }
                    } else if (bind_ok) {
                        ParentMatch cont = { remainder, n_exprs - k, pats + 1, n_pats - 1,
                                             condition, pat_head, total_pats, parent,
                                             PM_NORMAL };
                        ParentMatch* kont = &cont;
                        CheckFrame cf;
                        if (defer_check) {
                            memset(&cf, 0, sizeof cf);
                            cf.pm.kind = PM_CHECK;
                            cf.chain = (DeferFrame*)parent;
                            cf.mark = saved_env_inner;
                            cf.next = &cont;
                            kont = &cf.pm;
                        }
                        if (match_internal(matched_val, inner_p, env, kont)) {
                            expr_free(matched_val);
                            OSCRATCH_RELEASE();
                            return true;
                        }
                    }
                    env_rollback(env, saved_env_inner);
                    expr_free(matched_val);
                }

            }

            env_rollback(env, saved_env);

        } while (is_orderless && !lit_done && next_combination(comb, n_exprs, (int)k));
        }
    }
    OSCRATCH_RELEASE();
#undef OSCRATCH_RELEASE

    if (is_optional && !is_shortest) {
        size_t saved_env_count = env->count;
        Expr* def_val = NULL;
        if (opt_container->data.function.arg_count == 2) {
            def_val = expr_copy(opt_container->data.function.args[1]);
        } else {
            def_val = get_default_value(pat_head, total_pats - n_pats + 1, total_pats);
        }

        if (def_val) {
            Expr* p_sym = bind_sym;
            Expr* inner_p = opt_pat;
            if (!p_sym) is_pattern(opt_pat, &p_sym, &inner_p);
            bool consistent = true;
            if (p_sym && p_sym->type == EXPR_SYMBOL) {
                Expr* existing = env_get(env, p_sym->data.symbol.name);
                if (existing) {
                    /* Don't overwrite an existing binding for this name; the
                     * Optional fallback can only commit to the default value if
                     * it is consistent with what is already bound. Otherwise the
                     * pattern would produce inconsistent bindings such as
                     * `a_. Sin[x_]^2 + a_. Cos[x_]^2` matching `Sin[x]^2 -
                     * Cos[x]^2` with one a=1 and another a=-1. */
                    if (!expr_eq(existing, def_val)) consistent = false;
                } else {
                    env_set(env, p_sym->data.symbol.name, def_val);
                }
            }
            expr_free(def_val);


            if (consistent && match_args_internal(exprs, n_exprs, pats + 1, n_pats - 1, env, condition, pat_head, total_pats, parent)) {
                return true;
            }
            env_rollback(env, saved_env_count);
        }
    }

    return false;
}

/* Collect the distinct symbol names occurring in `e` into out[0..*n) (bounded by
 * cap). Used to find which pattern-binding values carry a symbol that a scoping
 * construct in the RHS could capture (see rb_rec / scoping_capture_avoid). */
static void rb_collect_symbol_names(Expr* e, const char** out, size_t* n, size_t cap) {
    if (!e || *n >= cap) return;
    if (e->type == EXPR_SYMBOL) {
        /* Symbol names are interned (see intern_symbol in symtab.c), so the
         * canonical pointer IS the identity -- no strcmp fallback needed. */
        for (size_t i = 0; i < *n; i++)
            if (out[i] == e->data.symbol.name) return;
        out[(*n)++] = e->data.symbol.name;
        return;
    }
    if (e->type == EXPR_FUNCTION) {
        rb_collect_symbol_names(e->data.function.head, out, n, cap);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            rb_collect_symbol_names(e->data.function.args[i], out, n, cap);
    }
}

/* The capture-avoidance "danger set" of one replace_bindings call: the names a
 * scoping construct in the RHS could capture if a binding value carrying them
 * were substituted into its body (MATHILDA_DIVERGENCES A11).
 *
 * It is built LAZILY and at most ONCE per top-level call.  Building it walks
 * every binding value, and the overwhelming majority of rule applications have
 * no scoping construct in the RHS at all, so the walk is pure cost there; the
 * set is materialised only when rb_rec actually meets a Module/With/
 * Function binder.  (Before this, it was rebuilt on every NODE of
 * the RHS -- rb_rec recursed into arguments through the public entry point --
 * which is what made the small Charlwood rows double in cost when the A11 fix
 * landed in v0.212.) */
#define RB_DANGER_CAP 256
typedef struct {
    MatchEnv* env;
    const char* buf[RB_DANGER_CAP];
    size_t n;
    bool built;
    /* Binder summaries (symsum.h): the pattern variables' bits | SCOPE.  A
     * subtree whose summary misses the mask holds no pattern variable (nothing
     * to substitute or splice) and no binding scope (nothing to rename), which
     * is exactly the subtree the slow walk hands back shared. */
    uint64_t mask;
    bool fast;
    int renames;        /* capture-avoiding renames made (MATHILDA_SYMSUM_DIFF) */
} RbDanger;

static void rb_danger_build(RbDanger* d) {
    if (d->built) return;
    d->built = true;
    MatchEnv* env = d->env;
    if (!env) return;
    for (size_t i = 0; i < env->count && d->n < RB_DANGER_CAP; i++) {
        /* Free symbols of the value -- a local of that name would CAPTURE it. */
        rb_collect_symbol_names(env->values[i], d->buf, &d->n, RB_DANGER_CAP);
        /* The bound variable's own name -- a local of that name SHADOWS it, so
         * the binding must not be substituted into the (renamed) body:
         * sh[e_] := Module[{e = 1}, e + 1]; sh[99] must give 2, not 100. */
        if (d->n < RB_DANGER_CAP && env->symbols[i]) {
            bool seen = false;
            for (size_t k = 0; k < d->n; k++)
                if (d->buf[k] == env->symbols[i]) { seen = true; break; }
            if (!seen) d->buf[d->n++] = env->symbols[i];
        }
    }
}

static Expr* rb_rec(Expr* expr, MatchEnv* env, RbDanger* danger, bool frozen);

/* Is `name` a pattern variable whose value can stand where a scoping
 * construct names its locals -- a symbol, or a Sequence of symbols (v__ in
 * Function[{v}, f])?  Such a local is substituted, not renamed (rb_rec). */
static bool rb_binds_to_local(const char* name, MatchEnv* env) {
    Expr* v = env_get(env, name);
    if (!v) return false;
    if (v->type == EXPR_SYMBOL) return true;
    if (v->type != EXPR_FUNCTION || v->data.function.head->type != EXPR_SYMBOL
        || v->data.function.head->data.symbol.name != SYM_Sequence
        || v->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < v->data.function.arg_count; i++)
        if (v->data.function.args[i]->type != EXPR_SYMBOL) return false;
    return true;
}

/* Can a capture-avoiding rename of the binding scope `scope` be needed at
 * all?  A rename happens only when one of the scope's locals is in the danger
 * set: a free symbol of some binding value, or a pattern variable's own name.
 * Every local is registered as a binder here, so a local in a value shows up
 * in that value's summary; when every value's summary is valid and none of
 * them, nor the pattern-variable mask, shares a bit with the locals, the
 * scope is left alone without building the danger set -- which walks every
 * binding value, and on the Trager case was built 119,197 times to rename
 * 30.  Any doubt (a value with no valid summary, a bit in common) returns
 * true and the exact path decides. */
/* A binding value's binder bits: its own summary, or -- for a node that has
 * none, such as an Association whose slot holds its key index -- the OR of
 * its children's, one level down.  False when that is not known. */
static bool rb_value_bits(const Expr* v, uint64_t* out) {
    if (symsum_get(v, out)) return true;
    uint64_t acc = 0;
    for (size_t i = 0; i <= v->data.function.arg_count; i++) {
        const Expr* c = i == 0 ? v->data.function.head : v->data.function.args[i - 1];
        uint64_t b = 0;
        if (!c) return false;
        if (c->type == EXPR_SYMBOL) b = symsum_sym_bit(c);
        else if (c->type == EXPR_FUNCTION && !symsum_get(c, &b)) return false;
        acc |= b;
    }
    *out = acc;
    return true;
}

static bool rb_scope_may_clash(Expr* scope, RbDanger* d) {
    if (!d->fast) return true;
    uint64_t locals = 0;
    Expr* vars = scope->data.function.args[0];
    if (vars->type == EXPR_SYMBOL) {
        SymbolDef* ld = symsum_node_def(vars);
        symsum_register_binder(ld);
        locals |= symsum_def_bit(ld);
    } else if (vars->type == EXPR_FUNCTION && vars->data.function.head->type == EXPR_SYMBOL
               && vars->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < vars->data.function.arg_count; i++) {
            Expr* v = vars->data.function.args[i];
            if (v->type == EXPR_FUNCTION && v->data.function.arg_count == 2
                && v->data.function.head->type == EXPR_SYMBOL
                && v->data.function.head->data.symbol.name == SYM_Set)
                v = v->data.function.args[0];
            if (v->type != EXPR_SYMBOL) return true;
            SymbolDef* ld = symsum_node_def(v);
            symsum_register_binder(ld);
            locals |= symsum_def_bit(ld);
        }
    } else {
        return true;
    }
    if (!g_symsum_on) return true;            /* a registration exhausted the epoch */
    if (locals & d->mask & ~SYMSUM_SCOPE) return true;   /* shadows a pattern variable */
    MatchEnv* env = d->env;
    for (size_t i = 0; i < env->count; i++) {
        Expr* v = env->values[i];
        if (!v) continue;
        uint64_t b;
        if (v->type == EXPR_SYMBOL) b = symsum_sym_bit(v);
        else if (v->type == EXPR_FUNCTION) { if (!rb_value_bits(v, &b)) return true; }
        else continue;                        /* an atom carries no symbol */
        if (b & locals) return true;
    }
    SCOPE_STAT(dg_avoided);
    return false;
}

/* One rule application.  `frozen`: `expr` belongs to a stored rule (immutable
 * while stored), so the summaries the walk fills on it stay true; otherwise
 * only nodes below a shared one are filled. */
static Expr* replace_bindings_ex(Expr* expr, MatchEnv* env, bool frozen) {
    if (!expr) return NULL;
    /* No bindings: nothing to substitute, splice or rename, so the result is
     * the expression itself.  A literal rule (res[14] = <135135-term sum>)
     * otherwise walked its whole right-hand side on every application, only
     * to share every node back (issue #112: 20 ms per read of res[12]). */
    if (!env || env->count == 0) return expr_copy(expr);
    SCOPE_STAT(rb_top);
    RbDanger danger;
    danger.env = env; danger.n = 0; danger.built = false;
    danger.mask = SYMSUM_SCOPE; danger.fast = false; danger.renames = 0;
#ifndef MTH_NO_SYMSUM
    if (g_symsum_on) {
        /* Pattern variables are normally registered when their rule is stored
         * (symsum_register_rule); this covers ReplaceAll and the rest.
         * env->symbols may hold a literal, not interned, name: intern it. */
        for (size_t i = 0; i < env->count; i++) {
            if (!env->symbols[i]) continue;
            SymbolDef* d = intern_symbol_node(env->symbols[i]);
            symsum_register_binder(d);
            danger.mask |= symsum_def_bit(d);
        }
        danger.fast = g_symsum_on != 0;
    }
#endif
    Expr* r = rb_rec(expr, env, &danger, frozen || expr->refcount >= 2);
#ifndef MTH_NO_SYMSUM
    if (danger.fast && g_symsum_diff) {
        /* Renames mint fresh names, so two walks that rename differ in those
         * names: compare the rename COUNTS always (a skip that dropped a
         * needed rename shows here) and the trees when neither renamed. */
        RbDanger slow;
        slow.env = env; slow.n = 0; slow.built = false;
        slow.mask = 0; slow.fast = false; slow.renames = 0;
        Expr* r2 = rb_rec(expr, env, &slow, false);
        if (slow.renames != danger.renames ||
            (slow.renames == 0 && !expr_eq(r, r2))) {
            char* a = expr_to_string(r); char* b = expr_to_string(r2);
            fprintf(stderr, "MATHILDA_SYMSUM_DIFF: replace_bindings differs\n  fast: %s\n  slow: %s\n",
                    a ? a : "?", b ? b : "?");
            abort();
        }
        expr_free(r2);
    }
#endif
    return r;
}

Expr* replace_bindings(Expr* expr, MatchEnv* env) {
    return replace_bindings_ex(expr, env, false);
}

Expr* replace_bindings_stored(Expr* expr, MatchEnv* env) {
    return replace_bindings_ex(expr, env, true);
}

static Expr* rb_rec(Expr* expr, MatchEnv* env, RbDanger* danger, bool frozen) {
    if (!expr) return NULL;
    SCOPE_STAT(rb_nodes);

    if (expr->type == EXPR_SYMBOL) {
        /* Not a pattern variable's bit: not bound (skips the env lookup). */
        if (danger->fast && !(symsum_sym_bit(expr) & danger->mask)) return expr_copy(expr);
        Expr* bound = env_get(env, expr->data.symbol.name);
        if (bound) {
            return expr_copy(bound);
        }
    }

    if (expr->type == EXPR_FUNCTION && danger->fast) {
        uint64_t b;
        if (symsum_get(expr, &b) && !(b & danger->mask)) { SCOPE_STAT(rb_skip); return expr_copy(expr); }
    }
    bool cfrozen = frozen || expr->refcount >= 2;

    if (expr->type == EXPR_FUNCTION) {
        /* Capture-avoiding substitution: if this is a scoping construct whose
         * bound locals collide with a name in a value we are about to inject,
         * alpha-rename those locals first, then substitute into the safe copy. */
        if (expr_is_binding_scope(expr) && rb_scope_may_clash(expr, danger)) {
            SCOPE_STAT(dg_builds);
            rb_danger_build(danger);                 /* only now is the set needed */
            /* A local that is itself a pattern variable bound to a symbol is
             * not a local of the result at all: substitution replaces it
             * there like everywhere else, so mk[f_, x_] := Function[x, f]
             * gives Function[y, y^2] for mk[y^2, y].  Renaming it (to protect
             * against capture or to shadow the pattern variable) would
             * detach the body from the parameter, so its name is dropped
             * from the danger set for this scope.  A value that cannot stand
             * as a local (sh[e_] := Module[{e = 1}, e + 1]; sh[99]) keeps
             * the shadowing rename. */
            const char* fbuf[RB_DANGER_CAP];
            size_t fn = 0;
            for (size_t k = 0; k < danger->n; k++)
                if (!rb_binds_to_local(danger->buf[k], env)) fbuf[fn++] = danger->buf[k];
            if (fn > 0) {
                Expr* safe = scoping_capture_avoid(expr, fbuf, fn);
                if (safe) {
                    danger->renames++;
                    SCOPE_STAT(rb_renames);
                    Expr* result = rb_rec(safe, env, danger, false);   /* fresh copy */
                    expr_free(safe);
                    return result;
                }
            }
        }

        Expr* new_head = rb_rec(expr->data.function.head, env, danger, cfrozen);
        
        bool skip_flattening = false;
        if (new_head->type == EXPR_SYMBOL && (
            new_head->data.symbol.name == SYM_Set ||
            new_head->data.symbol.name == SYM_SetDelayed ||
            new_head->data.symbol.name == SYM_Rule ||
            new_head->data.symbol.name == SYM_RuleDelayed)) {
            skip_flattening = true;
        }

        /* A Sequence is spliced only where a pattern variable's value is
         * substituted (f[x__] := HoldComplete[x] gives HoldComplete[1, 2]), as
         * in the reference. A literal Sequence written in the replacement is
         * left to the evaluator, which removes it except where the head keeps
         * it -- Unevaluated[Sequence[]] and HoldComplete[Sequence[], n] stay.
         * Splicing it here made Unevaluated[], so a Table whose body returns
         * Unevaluated[Sequence[]] gave {Unevaluated[], ...} instead of {}. */
        /* Small arities (nearly every node) use stack buffers: three heap
         * allocations per node were most of a rule application's cost
         * (f[x_, y___] := Module[...] applied in a loop, issue #112). */
        enum { RB_STACK_N = 8 };
        Expr* temp_stack[RB_STACK_N];
        bool spliced_stack[RB_STACK_N];
        size_t an = expr->data.function.arg_count;
        Expr** temp_args = an <= RB_STACK_N ? temp_stack : malloc(sizeof(Expr*) * an);
        bool* spliced = an <= RB_STACK_N ? spliced_stack : malloc(sizeof(bool) * (an ? an : 1));
        size_t new_count = 0;
        for (size_t i = 0; i < expr->data.function.arg_count; i++) {
            /* rb_rec, not replace_bindings: the danger set belongs to the whole
             * substitution and must not be rebuilt once per argument node. */
            Expr* a = expr->data.function.args[i];
            temp_args[i] = rb_rec(a, env, danger, cfrozen);
            spliced[i] = !skip_flattening && a->type == EXPR_SYMBOL &&
                env_get(env, a->data.symbol.name) != NULL &&
                temp_args[i]->type == EXPR_FUNCTION &&
                temp_args[i]->data.function.head->type == EXPR_SYMBOL &&
                temp_args[i]->data.function.head->data.symbol.name == SYM_Sequence;
            new_count += spliced[i] ? temp_args[i]->data.function.arg_count : 1;
        }

        /* Structural sharing: a subtree no binding reached comes back as the
         * very nodes it started from (leaves are returned by expr_copy, a
         * refcount bump), so share the original node instead of rebuilding
         * it.  A rebuilt copy is not merely an allocation per node: it loses
         * the evaluation stamp and cached hash, so the evaluator re-sorts and
         * re-evaluates a large stored right-hand side on every application --
         * res[n] := <135135-term sum> was rebuilt and re-canonicalised on each
         * read (issue #112).  Sharing is the OwnValue path's long-standing
         * behaviour (symtab apply_own_values returns expr_copy(replacement)). */
        if (new_head == expr->data.function.head &&
            new_count == expr->data.function.arg_count) {
            bool unchanged = true;
            for (size_t i = 0; i < expr->data.function.arg_count; i++) {
                if (spliced[i] || temp_args[i] != expr->data.function.args[i]) {
                    unchanged = false;
                    break;
                }
            }
            if (unchanged) {
                for (size_t i = 0; i < expr->data.function.arg_count; i++)
                    expr_free(temp_args[i]);
                expr_free(new_head);
                if (temp_args != temp_stack) free(temp_args);
                if (spliced != spliced_stack) free(spliced);
                if (danger->fast && cfrozen) { symsum_fill(expr); SCOPE_STAT(rb_fill); }
                return expr_copy(expr);
            }
        }

        Expr* final_stack[RB_STACK_N];
        Expr** final_args = new_count <= RB_STACK_N ? final_stack
                          : malloc(sizeof(Expr*) * (new_count ? new_count : 1));
        size_t idx = 0;
        for (size_t i = 0; i < expr->data.function.arg_count; i++) {
            if (spliced[i]) {
                for (size_t j = 0; j < temp_args[i]->data.function.arg_count; j++) {
                    final_args[idx++] = expr_copy(temp_args[i]->data.function.args[j]);
                }
                expr_free(temp_args[i]);
            } else {
                final_args[idx++] = temp_args[i];
            }
        }
        if (temp_args != temp_stack) free(temp_args);
        if (spliced != spliced_stack) free(spliced);

        Expr* result = expr_new_function(new_head, final_args, new_count);
        if (final_args != final_stack) free(final_args);
        return result;
    }
    
    return expr_copy(expr);
}

/* ------------------------------------------------------------------ *
 *  Flat-head "leftover" rule application
 *
 *  Mathematica applies a rewrite rule whose LHS head is Flat (Plus, Times,
 *  Dot, ...) to a SUBSET of a longer operand sequence: it rewrites the matched
 *  part and keeps the rest.  E.g. with
 *      mod /: mod[a_,p_] + mod[b_,p_] := mod[Mod[a+b,p],p]
 *  the sum  mod[1,5] + mod[2,5] + mod[3,5]  rewrites a matching pair and leaves
 *  the third term (which then re-fires to a fixed point).  The generic matcher
 *  has no such "leftover" path: its argument base case requires every operand
 *  to be consumed, and concrete-head pattern elements (mod[a_,p_]) cannot
 *  group-absorb the surplus the way a bare blank can.
 *
 *  We add this ONLY here, at the rule-application layer, never inside match()
 *  itself -- so MatchQ stays a whole-expression test (MatchQ[a+b+c, f[_]+f[_]]
 *  is still False).  The strategy is "normal match first, augment on failure":
 *
 *    1. Try the ordinary match.  This preserves today's Flat group-absorption,
 *       which is the WL-correct result whenever a trailing blank CAN swallow the
 *       surplus (pp /: Plus[pp,a_]:=... on pp+x+y binds a_ = x+y).  Trying this
 *       first is load-bearing for correctness, not just speed: augmenting that
 *       case would wrongly split a_ = x, leftover = y.  This step stays INLINE in
 *       each caller (a bare match()+replace_bindings, exactly as before), so the
 *       common path pays nothing for this feature.
 *    2. Only if that fails, the caller calls match_flat_leftover below: if the
 *       enclosing head is Flat with MORE operands than the pattern's flat-call
 *       arity, it retries against an augmented pattern
 *           head[p1, ..., pk, $FlatRest$___]
 *       with the replacement wrapped as  head[replacement, $FlatRest$].  The
 *       BlankNullSequence binds the surplus operands, which rb_rec then splices
 *       back into the (Flat) head.
 *
 *  Orderless heads (Plus, Times): the subset enumeration already reaches every
 *  position, so the one augmented match against the whole subject suffices.
 *
 *  Ordered Flat heads (Dot, **, And, Or, a user head with only Flat): the
 *  matcher consumes arguments left to right, so the augmented pattern alone
 *  finds only a PREFIX run.  The matched run may sit anywhere (b.c in a.b.c.d,
 *  y**z in x**y**z), so the augmented match is retried at each start offset
 *  i = 0, 1, ... against the suffix head[a_i, ..., a_n]; the first offset that
 *  matches wins -- the LEFTMOST run, as in WL -- and the operands before it are
 *  re-attached: head[a_1, ..., a_(i-1), <rewritten suffix>].  Offset 0 is
 *  exactly the prefix-run match.  This is equivalent to the pattern
 *  head[pre___, p1, ..., pk, rest___] with pre___ enumerated shortest-first,
 *  but cheaper, because offsets and spans that cannot succeed are skipped
 *  before any work is done (see the span-analysis helpers near the top):
 *    - the first ANCHOR (an element that consumes exactly one operand, e.g.
 *      op[i_] or Not[x_]) bounds the viable offsets: exactly when every
 *      element before it is single-operand, else by the last operand the
 *      anchor accepts; a failing rule whose anchor accepts nothing costs O(n)
 *      operand tests;
 *    - inside the matcher, a variable-span element followed by an anchor
 *      only tries spans whose next operand passes the anchor, and an
 *      already-bound name (ff[x_, x_]) rejects a group of the wrong size or
 *      contents without building it.
 *  What remains is the work the semantics requires: a test on a
 *  group-absorbing first element (ff[a_?Negative, b_]) is a distinct call for
 *  every (offset, span) group, so a failing rule of that shape still makes
 *  ~n^2/2 test calls.
 *
 *  One rewrite per application: like ReplaceAll at a single position, only the
 *  first (leftmost) run is rewritten -- ff[a,b,a,b] /. ff[a,b] -> w gives
 *  ff[w, a, b]; ReplaceRepeated (or a DownValue/UpValue re-firing to a fixed
 *  point) rewrites the rest.  This mirrors the Plus/Times leftover behaviour.
 * ------------------------------------------------------------------ */

/* Unwrap HoldPattern/Condition down to the inner flat-call node; return it when
 * its head is `flat_head`, else NULL. */
static Expr* flat_inner_call(Expr* pattern, const char* flat_head) {
    while (pattern && pattern->type == EXPR_FUNCTION &&
           pattern->data.function.head &&
           pattern->data.function.head->type == EXPR_SYMBOL) {
        const char* h = pattern->data.function.head->data.symbol.name;
        if (SYM_IS_HOLDPATTERN(h) && pattern->data.function.arg_count == 1)
            pattern = pattern->data.function.args[0];
        else if (h == SYM_Condition && pattern->data.function.arg_count == 2)
            pattern = pattern->data.function.args[0];
        else
            return (h == flat_head) ? pattern : NULL;
    }
    return NULL;
}

/* Pattern[$FlatRest$, BlankNullSequence[]] -- the trailing leftover catcher.
 * `$FlatRest$` is a reserved, dollar-delimited internal name (cf. the
 * `$OptionsPattern$` convention above); it is transient -- only ever bound in a
 * MatchEnv and spliced out by rb_rec -- so it never reaches Names[] or output. */
static Expr* flat_rest_pattern(void) {
    Expr* bnull = expr_new_function(expr_new_symbol(SYM_BlankNullSequence), NULL, 0);
    Expr** pa = malloc(sizeof(Expr*) * 2);
    pa[0] = expr_new_symbol(SYM_DollarFlatRestDollar);
    pa[1] = bnull;
    Expr* p = expr_new_function(expr_new_symbol(SYM_Pattern), pa, 2);
    free(pa);
    return p;
}

/* Rebuild `pattern` with the leftover catcher appended to the inner flat-call's
 * argument list, preserving any HoldPattern / Condition wrappers (so a `/;`
 * guard, whose bound variables are untouched, still fires).  Returns a fully
 * owned copy, or NULL if `pattern` is not a (wrapped) `flat_head` call. */
static Expr* flat_augment_pattern(Expr* pattern, const char* flat_head) {
    if (!pattern || pattern->type != EXPR_FUNCTION ||
        !pattern->data.function.head ||
        pattern->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = pattern->data.function.head->data.symbol.name;
    if (SYM_IS_HOLDPATTERN(h) && pattern->data.function.arg_count == 1) {
        Expr* inner = flat_augment_pattern(pattern->data.function.args[0], flat_head);
        if (!inner) return NULL;
        Expr** a = malloc(sizeof(Expr*));
        a[0] = inner;
        Expr* r = expr_new_function(expr_new_symbol(SYM_HoldPattern), a, 1);
        free(a);
        return r;
    }
    if (h == SYM_Condition && pattern->data.function.arg_count == 2) {
        Expr* inner = flat_augment_pattern(pattern->data.function.args[0], flat_head);
        if (!inner) return NULL;
        Expr** a = malloc(sizeof(Expr*) * 2);
        a[0] = inner;
        a[1] = expr_copy(pattern->data.function.args[1]);
        Expr* r = expr_new_function(expr_new_symbol(SYM_Condition), a, 2);
        free(a);
        return r;
    }
    if (h == flat_head) {
        size_t k = pattern->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * (k + 1));
        for (size_t i = 0; i < k; i++) a[i] = expr_copy(pattern->data.function.args[i]);
        a[k] = flat_rest_pattern();
        Expr* r = expr_new_function(expr_copy(pattern->data.function.head), a, k + 1);
        free(a);
        return r;
    }
    return NULL;
}

/* Occurrences of the symbol `name` anywhere in `e` (heads included). */
static size_t flat_symbol_count(const Expr* e, const char* name) {
    if (!e) return 0;
    if (e->type == EXPR_SYMBOL) return strcmp(e->data.symbol.name, name) == 0;
    if (e->type != EXPR_FUNCTION) return 0;
    size_t c = flat_symbol_count(e->data.function.head, name);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        c += flat_symbol_count(e->data.function.args[i], name);
    return c;
}

/* True when `name` occurs in the guard of some Condition inside `e`. */
static bool flat_guard_mentions(const Expr* e, const char* name) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Condition
        && e->data.function.arg_count == 2
        && flat_symbol_count(e->data.function.args[1], name) > 0) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (flat_guard_mentions(e->data.function.args[i], name)) return true;
    return false;
}

/* True when the flat call `inner` (of `pattern`) has an element that is an
 * untyped, untested sequence blank -- `___`, `__`, or `r___` / `r__` whose name
 * occurs nowhere else in the pattern and in no guard of the replacement.  For
 * an Orderless head such an element makes the leftover retry redundant: any
 * augmented match {non-r elements -> their operands, r -> S, $FlatRest$ -> L}
 * is also a plain match with r -> S + L, because nothing reads r's binding to
 * accept or reject it.  The plain match has already failed, so the augmented
 * one must too -- and with r no longer last it would enumerate every subset of
 * the operands for r (2^n tries), e.g. the TrigReduce cancellation rule
 * c1_. Cosh[a_] + c2_. Cosh[b_] + r___ /; ... over a 16-term sum (20 s). */
static bool flat_has_free_rest(Expr* pattern, Expr* inner, Expr* replacement) {
    for (size_t i = 0; i < inner->data.function.arg_count; i++) {
        Expr* a = inner->data.function.args[i];
        const char* name = NULL;
        if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL
            && a->data.function.head->data.symbol.name == SYM_Pattern
            && a->data.function.arg_count == 2
            && a->data.function.args[0]->type == EXPR_SYMBOL) {
            name = a->data.function.args[0]->data.symbol.name;
            a = a->data.function.args[1];
        }
        if (a->type != EXPR_FUNCTION || a->data.function.head->type != EXPR_SYMBOL
            || a->data.function.arg_count != 0) continue;
        const char* bh = a->data.function.head->data.symbol.name;
        if (bh != SYM_BlankSequence && bh != SYM_BlankNullSequence) continue;
        if (!name) return true;
        if (flat_symbol_count(pattern, name) == 1
            && !flat_guard_mentions(replacement, name)) return true;
    }
    return false;
}

/* head[replacement, $FlatRest$] -- the matched RHS plus the spliced leftovers. */
static Expr* flat_augment_replacement(Expr* replacement, const char* flat_head) {
    Expr** a = malloc(sizeof(Expr*) * 2);
    a[0] = expr_copy(replacement);
    a[1] = expr_new_symbol(SYM_DollarFlatRestDollar);
    Expr* r = expr_new_function(expr_new_symbol(flat_head), a, 2);
    free(a);
    return r;
}

/* The augmented match at one start offset: `sub` is the subject (the whole
 * expression, or a suffix of it).  Returns the rewritten `sub`, or NULL. */
static Expr* flat_try_augmented(Expr* sub, Expr* aug_pat, Expr* replacement,
                                const char* flat_head, MatchEnv* env) {
    env_rollback(env, 0);       /* drop the previous attempt's partial bindings */
    if (!match(sub, aug_pat, env)) return NULL;
    Expr* aug_rep = flat_augment_replacement(replacement, flat_head);
    Expr* r = replace_bindings(aug_rep, env);      /* env left populated for caller */
    expr_free(aug_rep);
    return r;
}

Expr* match_flat_leftover(Expr* expr, Expr* pattern, Expr* replacement, MatchEnv* env) {
    /* Called by a rule-dispatch site AFTER its own inline match() has failed
     * (that failed match may have left partial bindings in `env`, which must be
     * a fresh per-rule env). Gate cheapest-first: the CHEAP, highly-selective
     * structural checks run before the (symbol-table) attribute lookup, so an
     * ordinary failed match on a non-Flat head costs only a few pointer derefs.
     * The dispatch prefilters relax the arity key ONLY for Flat heads, so for a
     * non-Flat head the pattern arity equals the input arity and the (b) test
     * below bails before get_attributes(). */
    if (!expr || expr->type != EXPR_FUNCTION || !env) return NULL;
    Expr* headnode = expr->data.function.head;
    if (!headnode || headnode->type != EXPR_SYMBOL) return NULL;
    const char* flat_head = headnode->data.symbol.name;

    /* (a) pattern must be a (HoldPattern/Condition-wrapped) call on this head */
    Expr* inner = flat_inner_call(pattern, flat_head);
    if (!inner) return NULL;
    /* (b) and the subject must carry strictly more operands than it specifies */
    size_t pat_arity = inner->data.function.arg_count;
    size_t n = expr->data.function.arg_count;
    if (pat_arity < 1 || n <= pat_arity) return NULL;
    /* (c) only now, the attribute lookup: the head must actually be Flat */
    uint32_t attrs = get_attributes_def(symtab_node_def(headnode));
    if (!(attrs & ATTR_FLAT)) return NULL;
    /* (d) an Orderless head with a free trailing catcher cannot gain a match */
    if ((attrs & ATTR_ORDERLESS) && flat_has_free_rest(pattern, inner, replacement))
        return NULL;

    Expr* aug_pat = flat_augment_pattern(pattern, flat_head);
    if (!aug_pat) return NULL;

    /* Offset 0: the prefix run (the only offset an Orderless head needs). */
    Expr* result = flat_try_augmented(expr, aug_pat, replacement, flat_head, env);

    if (!result && !(attrs & ATTR_ORDERLESS)) {
        /* Ordered head: slide the start offset rightwards, leftmost first.
         *
         * Offset screen.  Let p_t be the first anchor of the pattern (an
         * element that consumes exactly one operand; for t > 0 it must also be
         * screenable, since p_0..p_(t-1) are bound before it).  At offset i
         * the anchor lands on operand i + t when every element before it is
         * single-span ("exact"), else at some operand >= i + minpre.  An
         * offset is viable only if that operand (exact) or SOME operand at or
         * after i + minpre (inexact: <= the last accepting operand, jmax)
         * passes the anchor standalone.  Independently, the suffix must hold
         * at least `minall` operands.  Every skipped offset would fail the full
         * match, so the leftmost viable match -- the result -- is unchanged;
         * a failing rule whose anchor accepts no operand now costs O(n)
         * operand tests instead of n full matches. */
        Expr** pargs = inner->data.function.args;
        size_t t = pat_arity, minpre = 0, minall = 0;
        bool exact = true, has_ops = false;
        for (size_t e = 0; e < pat_arity; e++) {
            Expr* bnd = NULL;
            if (ops_unwrap(pargs[e], &bnd)) has_ops = true;
            minall += flat_elem_min_span(pargs[e], flat_head);
        }
        if (!has_ops) {
            for (size_t e = 0; e < pat_arity && t == pat_arity; e++) {
                bool single = flat_elem_single_span(pargs[e], flat_head);
                if (single && (e == 0 || flat_elem_screenable(pargs[e], flat_head))) {
                    t = e;
                    break;
                }
                exact = exact && single;
                minpre += flat_elem_min_span(pargs[e], flat_head);
            }
        }
        Expr** args = expr->data.function.args;
        const char* thead = (t < pat_arity) ? flat_anchor_head(pargs[t]) : NULL;
        /* inexact anchor: the last operand it accepts bounds the viable offsets */
        size_t jmax = 0;
        bool have_jmax = false;
        if (t < pat_arity && !exact) {
            for (size_t j = n; j-- > minpre + 1; ) {
                if (flat_anchor_accepts(args[j], pargs[t], thead)) { jmax = j; have_jmax = true; break; }
            }
            if (!have_jmax) { expr_free(aug_pat); return NULL; }  /* no offset >= 1 viable */
        }
        for (size_t i = 1; i < n && !result; i++) {
            if (n - i < minall) break;            /* suffix too short, and shrinking */
            if (t < pat_arity) {
                if (exact) {
                    if (i + t >= n || !flat_anchor_accepts(args[i + t], pargs[t], thead)) continue;
                } else if (i + minpre > jmax) {
                    break;                        /* anchor cannot land at or after i+minpre */
                }
            }
            size_t m = n - i;
            Expr** sa = malloc(sizeof(Expr*) * m);
            for (size_t j = 0; j < m; j++) sa[j] = expr_copy(args[i + j]);
            Expr* sub = expr_new_function(expr_copy(headnode), sa, m);
            free(sa);
            Expr* rew = flat_try_augmented(sub, aug_pat, replacement, flat_head, env);
            expr_free(sub);
            if (!rew) continue;
            /* head[a_1, ..., a_(i-1), <rewritten suffix>]; the Flat head
             * re-flattens the nested call when the result is evaluated. */
            Expr** ra = malloc(sizeof(Expr*) * (i + 1));
            for (size_t j = 0; j < i; j++) ra[j] = expr_copy(args[j]);
            ra[i] = rew;
            result = expr_new_function(expr_copy(headnode), ra, i + 1);
            free(ra);
        }
    }
    expr_free(aug_pat);
    return result;
}

Expr* builtin_matchq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    
    /* The argument arrives evaluated (MatchQ holds nothing); evaluating it
     * again undid Unevaluated: MatchQ[Unevaluated[1 + 1], _Plus] matched 2
     * (audit MatchQ#2, HoldPattern#1). */
    Expr* expr = res->data.function.args[0];
    Expr* pattern = res->data.function.args[1];

    MatchEnv* env = env_new();
    bool result = match(expr, pattern, env);
    env_free(env);
    
    return expr_new_symbol(result ? "True" : "False");
}
