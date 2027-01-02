/* funcutil.c -- functional and sequence utilities:
 *
 *   FoldPairList / FoldPair     fold with a separate output and state
 *   FoldWhile / FoldWhileList   fold while a test holds
 *   BlockMap                    Map over Partition
 *   SequenceCases / SequenceReplace / SequencePosition
 *                               contiguous sublists matching a list pattern
 *   Assert                      a test that issues Assert::asrtf when not True
 *
 * Each is a direct loop over the evaluator: f is applied with
 * expr_new_function + evaluate, exactly as Fold and Nest apply it, so a pure
 * function, a symbol with DownValues or a builtin all behave the same. */

#include "common.h"
#include "funcutil.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include "print.h"
#include "linkedlist_seq.h"   /* one reader over a List or a LinkedList */
#include <stdlib.h>
#include <string.h>

static bool fu_is_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}
static bool fu_is_list(const Expr* e) { return fu_is_head(e, SYM_List); }
static bool fu_is_true(const Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* Evaluate f[a] / f[a, b] (copies of the arguments; the result is owned). */
static Expr* fu_apply1(Expr* f, Expr* a) {
    Expr* args[1] = { expr_copy(a) };
    Expr* call = expr_new_function(expr_copy(f), args, 1);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}
static Expr* fu_apply2(Expr* f, Expr* a, Expr* b) {
    Expr* args[2] = { expr_copy(a), expr_copy(b) };
    Expr* call = expr_new_function(expr_copy(f), args, 2);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* List[items...]: takes the elements; the array itself stays the caller's. */
static Expr* fu_list(Expr** items, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), items, n);
}

/* As fu_list, and frees the (malloc'd) array too. */
static Expr* fu_list_take(Expr** items, size_t n) {
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    return r;
}

/* ---- FoldPairList / FoldPair ---------------------------------------------- */

/* FoldPairList[f, y0, {a1, ..., an}] gives {x1, ..., xn} where each step
 * evaluates f[y_{i-1}, a_i] = {x_i, y_i}.  With a fourth argument g the
 * outputs are g[{x_i, y_i}] (g = First by default) and the state is always
 * the second element.  FoldPair gives the last output; a step whose result is
 * not a two-element list leaves the call unevaluated. */
static Expr* foldpair_core(Expr* res, bool list_out, const char* head) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 3 || argc > 4) {
        mth_message(head, "argt", "%s called with %zu arguments; 3 or 4 arguments are expected.",
                    head, argc);
        return NULL;
    }
    Expr** A = res->data.function.args;
    if (!fu_is_list(A[2])) return NULL;
    size_t n = A[2]->data.function.arg_count;
    Expr* g = argc == 4 ? A[3] : NULL;
    Expr** outs = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t no = 0;
    Expr* y = expr_copy(A[1]);
    for (size_t i = 0; i < n; i++) {
        Expr* r = fu_apply2(A[0], y, A[2]->data.function.args[i]);
        if (!fu_is_list(r) || r->data.function.arg_count != 2) {
            expr_free(r); expr_free(y);
            for (size_t j = 0; j < no; j++) expr_free(outs[j]);
            free(outs);
            return NULL;
        }
        Expr* x = g ? fu_apply1(g, r) : expr_copy(r->data.function.args[0]);
        expr_free(y);
        y = expr_copy(r->data.function.args[1]);
        expr_free(r);
        outs[no++] = x;
    }
    expr_free(y);
    if (list_out) return fu_list_take(outs, no);
    Expr* last = NULL;
    if (no == 0) {
        free(outs);
        return NULL;               /* FoldPair[f, y0, {}] has no output */
    }
    last = outs[no - 1];
    for (size_t j = 0; j + 1 < no; j++) expr_free(outs[j]);
    free(outs);
    return last;
}

Expr* builtin_foldpairlist(Expr* res) { return foldpair_core(res, true, "FoldPairList"); }
Expr* builtin_foldpair(Expr* res)     { return foldpair_core(res, false, "FoldPair"); }

/* ---- FoldWhile / FoldWhileList -------------------------------------------- */

/* FoldWhile[f, x, {a1, a2, ...}, test] folds f from x for as long as test of
 * the current value is True: x, f[x, a1], f[f[x, a1], a2], ... and returns
 * the first value for which test is not True (or the last if the list runs
 * out).  FoldWhileList gives every value visited, x first. */
static Expr* foldwhile_core(Expr* res, bool list_out, const char* head) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 4) {
        mth_message(head, "argrx", "%s called with %zu arguments; 4 arguments are expected.",
                    head, argc);
        return NULL;
    }
    Expr** A = res->data.function.args;
    if (!fu_is_list(A[2])) return NULL;
    size_t n = A[2]->data.function.arg_count;
    Expr** vals = malloc(sizeof(Expr*) * (n + 1));
    size_t nv = 0;
    Expr* cur = expr_copy(A[1]);
    vals[nv++] = expr_copy(cur);
    for (size_t i = 0; i < n; i++) {
        Expr* t = fu_apply1(A[3], cur);
        bool go = fu_is_true(t);
        expr_free(t);
        if (!go) break;
        Expr* nx = fu_apply2(A[0], cur, A[2]->data.function.args[i]);
        expr_free(cur);
        cur = nx;
        vals[nv++] = expr_copy(cur);
    }
    if (list_out) {
        expr_free(cur);
        return fu_list_take(vals, nv);
    }
    for (size_t j = 0; j < nv; j++) expr_free(vals[j]);
    free(vals);
    return cur;
}

Expr* builtin_foldwhile(Expr* res)     { return foldwhile_core(res, false, "FoldWhile"); }
Expr* builtin_foldwhilelist(Expr* res) { return foldwhile_core(res, true, "FoldWhileList"); }

/* ---- BlockMap --------------------------------------------------------------- */

/* BlockMap[f, list, n] is Map[f, Partition[list, n]]; BlockMap[f, list, n, d]
 * uses blocks with offset d.  The partition is Partition's own, so a nested
 * list and a block-size list ({n1, n2}) work wherever Partition does. */
Expr* builtin_blockmap(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 3 || argc > 4) {
        mth_message("BlockMap", "argt", "BlockMap called with %zu arguments; 3 or 4 arguments are expected.",
                    argc);
        return NULL;
    }
    Expr** A = res->data.function.args;
    Expr** pa = malloc(sizeof(Expr*) * (argc - 1));
    for (size_t i = 1; i < argc; i++) pa[i - 1] = expr_copy(A[i]);
    Expr* part = expr_new_function(expr_new_symbol(SYM_Partition), pa, argc - 1);
    free(pa);
    Expr* pv = evaluate(part);
    expr_free(part);
    if (!fu_is_list(pv)) { expr_free(pv); return NULL; }
    Expr* ma[2] = { expr_copy(A[0]), pv };
    return expr_new_function(expr_new_symbol(SYM_Map), ma, 2);
}

/* ---- SequenceCases / SequenceReplace / SequencePosition ------------------- */

/* Does the sublist list[i .. i+len) match patt (a List pattern)?  The match is
 * MatchQ's, through the evaluator, so conditions and pattern tests apply. */
/* The matched window is a List, whatever holds the data: that is what the
 * pattern {x_, y_} describes. */
static Expr* fu_sublist(LLSeq* q, size_t i, size_t len) {
    Expr** items = malloc(sizeof(Expr*) * (len ? len : 1));
    for (size_t k = 0; k < len; k++) items[k] = expr_copy(llq_peek(q, i + k));
    Expr* sub = fu_list(items, len);
    free(items);
    return sub;
}

/* A LinkedList given as the sequence pattern: usable when each element is an
 * atom, so that it stands for itself and is compared in place. Any other
 * element could be a pattern, whose names bind across the whole sequence. */
static bool fu_patt_usable(const Expr* p) {
    if (p->type != EXPR_LINKEDLIST) return true;
    LLReader r;
    ll_rd_open(p, &r);
    bool ok = true;
    for (size_t i = 0; i < r.n && ok; i++) ok = expr_is_plain_atom(ll_rd_at(&r, i));
    ll_rd_close(&r);
    return ok;
}

static bool fu_seq_match(LLSeq* q, size_t i, size_t len, Expr* patt) {
    if (patt->type == EXPR_LINKEDLIST) {
        const LinkedList* pl = patt->data.llist;
        bool same = (size_t)ll_length(pl) == len;
        for (size_t k = 0; k < len && same; k++) {
            Expr* e = ll_get(pl, (int64_t)k);
            same = expr_eq(e, llq_peek(q, i + k));
            expr_free(e);
        }
        return same;
    }
    Expr* ma[2] = { fu_sublist(q, i, len), expr_copy(patt) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_MatchQ), ma, 2);
    Expr* r = evaluate(call);
    expr_free(call);
    bool ok = fu_is_true(r);
    expr_free(r);
    return ok;
}

/* Does p match exactly one element? Only forms where that is certain. */
static bool fu_patt_single(const Expr* p) {
    if (p->type == EXPR_INTEGER || p->type == EXPR_REAL || p->type == EXPR_STRING ||
        p->type == EXPR_BIGINT || p->type == EXPR_SYMBOL) return true;
    if (fu_is_head(p, SYM_Blank) || fu_is_list(p)) return true;
    size_t n = p->type == EXPR_FUNCTION ? p->data.function.arg_count : 0;
    if (fu_is_head(p, SYM_Pattern) && n == 2) return fu_patt_single(p->data.function.args[1]);
    if ((fu_is_head(p, SYM_PatternTest) || fu_is_head(p, SYM_Condition)) && n == 2)
        return fu_patt_single(p->data.function.args[0]);
    return false;
}

/* The one window length the pattern can match, or SIZE_MAX when it may match
 * several: {x_, y_} /; x < y needs windows of 2 only, not every length. */
static size_t fu_patt_len(const Expr* p) {
    if (p->type == EXPR_LINKEDLIST) return (size_t)ll_length(p->data.llist);
    while ((fu_is_head(p, SYM_PatternTest) || fu_is_head(p, SYM_Condition) ||
            fu_is_head(p, SYM_Pattern)) && p->data.function.arg_count == 2)
        p = p->data.function.args[fu_is_head(p, SYM_Pattern) ? 1 : 0];
    if (!fu_is_list(p)) return SIZE_MAX;
    for (size_t i = 0; i < p->data.function.arg_count; i++)
        if (!fu_patt_single(p->data.function.args[i])) return SIZE_MAX;
    return p->data.function.arg_count;
}

/* The longest window at i that matches patt (flen = fu_patt_len(patt)), or 0. */
static size_t fu_seq_longest(LLSeq* q, size_t i, Expr* patt, size_t flen) {
    if (flen != SIZE_MAX)
        return flen >= 1 && flen <= q->n - i && fu_seq_match(q, i, flen, patt) ? flen : 0;
    for (size_t L = q->n - i; L >= 1; L--)
        if (fu_seq_match(q, i, L, patt)) return L;
    return 0;
}

/* Scan list left to right for non-overlapping (or, with overlaps, every-start)
 * nonempty contiguous sublists matching patt, preferring the longest match at
 * each start.  Calls `hit` for each; stops after `maxn` hits (SIZE_MAX = no limit). */
typedef void (*SeqHit)(size_t start, size_t len, void* ctx);

static void fu_seq_scan(LLSeq* q, Expr* patt, bool overlaps, size_t maxn,
                        SeqHit hit, void* ctx) {
    size_t n = q->n, found = 0, flen = fu_patt_len(patt);
    size_t i = 0;
    while (i < n && found < maxn) {
        size_t len = fu_seq_longest(q, i, patt, flen);
        if (len) {
            hit(i, len, ctx);
            found++;
            i += overlaps ? 1 : len;
        } else {
            i++;
        }
    }
}

typedef struct { LLSeq* q; Expr* rhs_rule; Expr** out; size_t n, cap; } SeqCollect;

static void seq_push(SeqCollect* c, Expr* e) {
    if (c->n == c->cap) { c->cap = c->cap ? 2 * c->cap : 8; c->out = realloc(c->out, sizeof(Expr*) * c->cap); }
    c->out[c->n++] = e;
}

static void hit_cases(size_t start, size_t len, void* ctx) {
    SeqCollect* c = ctx;
    Expr* sub = c->rhs_rule ? fu_sublist(c->q, start, len) : llq_range(c->q, start, start + len);
    if (c->rhs_rule) {
        Expr* ra[2] = { sub, expr_copy(c->rhs_rule) };
        Expr* call = expr_new_function(expr_new_symbol("Replace"), ra, 2);
        sub = evaluate(call);
        expr_free(call);
    }
    seq_push(c, sub);
}

static void hit_position(size_t start, size_t len, void* ctx) {
    SeqCollect* c = ctx;
    Expr* pr[2] = { expr_new_integer((int64_t)start + 1), expr_new_integer((int64_t)(start + len)) };
    seq_push(c, fu_list(pr, 2));
}

/* Split a pattern argument into the pattern and an optional rule. */
static Expr* fu_seq_pattern(Expr* p, Expr** rule) {
    *rule = NULL;
    if ((fu_is_head(p, SYM_Rule) || fu_is_head(p, SYM_RuleDelayed)) && p->data.function.arg_count == 2) {
        *rule = p;
        return p->data.function.args[0];
    }
    return p;
}

static bool fu_overlaps_opt(Expr** A, size_t argc, size_t first_opt) {
    for (size_t i = first_opt; i < argc; i++)
        if (fu_is_head(A[i], SYM_Rule) && A[i]->data.function.arg_count == 2 &&
            A[i]->data.function.args[0]->type == EXPR_SYMBOL &&
            strcmp(A[i]->data.function.args[0]->data.symbol.name, "Overlaps") == 0)
            return fu_is_true(A[i]->data.function.args[1]);
    return false;
}

/* Read [list, patt, (n), (Overlaps -> b)]; false on a malformed call. */
static bool fu_seq_args(Expr* res, Expr** list, Expr** patt, Expr** rule,
                        size_t* maxn, bool* overlaps) {
    if (res->type != EXPR_FUNCTION) return false;
    size_t argc = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    if (argc < 2 || !(fu_is_list(A[0]) || A[0]->type == EXPR_LINKEDLIST)) return false;
    *list = A[0];
    *patt = fu_seq_pattern(A[1], rule);
    if (*rule ? (*patt)->type == EXPR_LINKEDLIST : !fu_patt_usable(*patt)) return false;
    *maxn = SIZE_MAX;
    size_t first_opt = 2;
    if (argc >= 3 && A[2]->type == EXPR_INTEGER) {
        if (A[2]->data.integer < 0) return false;
        *maxn = (size_t)A[2]->data.integer;
        first_opt = 3;
    }
    for (size_t i = first_opt; i < argc; i++) if (!fu_is_head(A[i], SYM_Rule)) return false;
    *overlaps = fu_overlaps_opt(A, argc, first_opt);
    return true;
}

/* SequenceCases[list, patt] gives the sublists of list that match the
 * sequence pattern patt (a List pattern such as {x_, y_} /; x < y);
 * SequenceCases[list, patt -> rhs] gives rhs for each; SequenceCases[list,
 * patt, n] at most n.  Matches are taken left to right, longest first at each
 * position, and do not overlap unless Overlaps -> True. */
Expr* builtin_sequencecases(Expr* res) {
    Expr *list, *patt, *rule; size_t maxn; bool ov;
    if (!fu_seq_args(res, &list, &patt, &rule, &maxn, &ov)) return NULL;
    LLSeq q;
    llq_open(list, &q);
    SeqCollect c = { &q, rule, NULL, 0, 0 };
    fu_seq_scan(&q, patt, ov, maxn, hit_cases, &c);
    Expr* r = llq_result(&q, c.out, c.n);
    free(c.out);
    llq_close(&q);
    return r;
}

/* SequencePosition[list, patt] gives the {start, end} spans of the sublists
 * SequenceCases would return. */
Expr* builtin_sequenceposition(Expr* res) {
    Expr *list, *patt, *rule; size_t maxn; bool ov;
    if (!fu_seq_args(res, &list, &patt, &rule, &maxn, &ov) || rule) return NULL;
    LLSeq q;
    llq_open(list, &q);
    SeqCollect c = { &q, NULL, NULL, 0, 0 };
    fu_seq_scan(&q, patt, ov, maxn, hit_position, &c);
    Expr* r = fu_list(c.out, c.n);
    free(c.out);
    llq_close(&q);
    return r;
}

/* SequenceReplace[list, patt -> rhs] replaces each non-overlapping sublist
 * matching patt by the single element rhs (evaluated with the pattern's
 * bindings); a list of rules tries each in turn at every position;
 * SequenceReplace[list, rules, n] replaces at most n sublists. */
Expr* builtin_sequencereplace(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    if (argc < 2 || argc > 3 || !(fu_is_list(A[0]) || A[0]->type == EXPR_LINKEDLIST)) return NULL;
    size_t maxn = SIZE_MAX;
    if (argc == 3) {
        if (A[2]->type != EXPR_INTEGER || A[2]->data.integer < 0) return NULL;
        maxn = (size_t)A[2]->data.integer;
    }
    Expr** rules; size_t nr;
    Expr* one[1];
    if (fu_is_list(A[1])) { rules = A[1]->data.function.args; nr = A[1]->data.function.arg_count; }
    else { one[0] = A[1]; rules = one; nr = 1; }
    for (size_t k = 0; k < nr; k++)
        if (!(fu_is_head(rules[k], SYM_Rule) || fu_is_head(rules[k], SYM_RuleDelayed)) ||
            rules[k]->data.function.arg_count != 2) return NULL;

    LLSeq q;
    llq_open(A[0], &q);
    size_t* flen = malloc(sizeof(size_t) * (nr ? nr : 1));
    for (size_t k = 0; k < nr; k++) flen[k] = fu_patt_len(rules[k]->data.function.args[0]);
    /* A LinkedList answer is filled as it is found; a List's in `out`. */
    LinkedList* lo = llq_linked(&q) ? ll_new() : NULL;
    Expr** out = lo ? NULL : malloc(sizeof(Expr*) * (q.n ? q.n : 1));
    size_t no = 0, done = 0, i = 0;
    while (i < q.n) {
        size_t len = 0, which = 0;
        if (done < maxn)
            for (size_t k = 0; k < nr && !len; k++) {
                len = fu_seq_longest(&q, i, rules[k]->data.function.args[0], flen[k]);
                which = k;
            }
        if (len) {
            Expr* ra[2] = { fu_sublist(&q, i, len), expr_copy(rules[which]) };
            Expr* call = expr_new_function(expr_new_symbol("Replace"), ra, 2);
            Expr* v = evaluate(call);
            expr_free(call);
            if (lo) ll_push_back(lo, v); else out[no++] = v;
            done++;
            i += len;
        } else {
            if (lo) llq_push(lo, &q, i); else out[no++] = expr_copy(llq_peek(&q, i));
            i++;
        }
    }
    free(flen);
    llq_close(&q);
    if (lo) return expr_new_linkedlist(lo);
    Expr* r = fu_list(out, no);
    free(out);
    return r;
}

/* ---- Assert ------------------------------------------------------------------ */

/* Assert[test] evaluates test and, unless it gives True, issues
 * Assert::asrtf naming the (unevaluated) test; Assert[test, tag] names the
 * tag as well.  The result is always Null.  HoldAll; the message goes
 * through the funnel, so Quiet / Off[Assert::asrtf] silence it and Check
 * sees it. */
Expr* builtin_assert(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) {
        mth_message("Assert", "argt", "Assert called with %zu arguments; 1 or 2 arguments are expected.",
                    argc);
        return NULL;
    }
    Expr* t = evaluate(res->data.function.args[0]);
    bool ok = fu_is_true(t);
    expr_free(t);
    if (!ok) {
        char* ts = expr_to_string(res->data.function.args[0]);
        if (argc == 2) {
            char* tg = expr_to_string(res->data.function.args[1]);
            mth_message("Assert", "asrtfl", "Assertion %s in %s failed.", ts, tg);
            free(tg);
        } else {
            mth_message("Assert", "asrtf", "Assertion %s failed.", ts);
        }
        free(ts);
    }
    return expr_new_symbol(SYM_Null);
}

/* ---- registration -------------------------------------------------------------- */

void funcutil_init(void) {
    symtab_add_builtin("FoldPairList", builtin_foldpairlist);
    symtab_add_builtin("FoldPair", builtin_foldpair);
    symtab_add_builtin("FoldWhile", builtin_foldwhile);
    symtab_add_builtin("FoldWhileList", builtin_foldwhilelist);
    symtab_add_builtin("BlockMap", builtin_blockmap);
    symtab_add_builtin("SequenceCases", builtin_sequencecases);
    symtab_add_builtin("SequencePosition", builtin_sequenceposition);
    symtab_add_builtin("SequenceReplace", builtin_sequencereplace);
    symtab_add_builtin("Assert", builtin_assert);

    const char* prot[] = { "FoldPairList", "FoldPair", "FoldWhile", "FoldWhileList", "BlockMap",
                           "SequenceCases", "SequencePosition", "SequenceReplace" };
    for (size_t i = 0; i < sizeof prot / sizeof prot[0]; i++)
        symtab_get_def(prot[i])->attributes |= ATTR_PROTECTED;
    symtab_get_def("Assert")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;

    symtab_set_docstring("FoldPairList",
        "FoldPairList[f, y0, {a1, ..., an}]\n\tgives {x1, ..., xn}, where each step evaluates\n"
        "\tf[y_{i-1}, a_i] = {x_i, y_i}: x_i is the output and y_i the state passed on.\n"
        "FoldPairList[f, y0, list, g]\n\tgives g[{x_i, y_i}] at each step.");
    symtab_set_docstring("FoldPair",
        "FoldPair[f, y0, list]\n\tgives the last element of FoldPairList[f, y0, list].\n"
        "FoldPair[f, y0, list, g]\n\tthe last element of FoldPairList[f, y0, list, g].");
    symtab_set_docstring("FoldWhile",
        "FoldWhile[f, x, {a1, a2, ...}, test]\n\tfolds f from x, f[f[x, a1], a2] ..., while test of the current\n"
        "\tvalue gives True, and returns the first value for which it does not (or the\n"
        "\tlast value when the list runs out).");
    symtab_set_docstring("FoldWhileList",
        "FoldWhileList[f, x, list, test]\n\tgives the list of the values FoldWhile visits, x first.");
    symtab_set_docstring("BlockMap",
        "BlockMap[f, list, n]\n\tapplies f to the non-overlapping blocks of length n: Map[f, Partition[list, n]].\n"
        "BlockMap[f, list, n, d]\n\tuses blocks with offset d.");
    symtab_set_docstring("SequenceCases",
        "SequenceCases[list, patt]\n\tgives the contiguous sublists of list matching the list pattern patt,\n"
        "\tleft to right, longest first at each position, non-overlapping.\n"
        "SequenceCases[list, patt -> rhs]\n\tgives rhs for each match. SequenceCases[list, patt, n] gives at\n"
        "\tmost n. Option Overlaps -> True starts a match at every position.");
    symtab_set_docstring("SequencePosition",
        "SequencePosition[list, patt]\n\tgives the {start, end} positions of the sublists of list matching\n"
        "\tthe list pattern patt (the matches of SequenceCases).");
    symtab_set_docstring("SequenceReplace",
        "SequenceReplace[list, patt -> rhs]\n\treplaces each non-overlapping contiguous sublist matching patt\n"
        "\tby the single element rhs. A list of rules is tried in order at each position;\n"
        "\tSequenceReplace[list, rules, n] replaces at most n sublists.");
    symtab_set_docstring("Assert",
        "Assert[test]\n\tissues the message Assert::asrtf if test does not evaluate to True; the result\n"
        "\tis Null. Assert[test, tag] names tag in the message (Assert::asrtfl). HoldAll.");
}
