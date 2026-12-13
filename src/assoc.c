/* ---------------------------------------------------------------------------
 * assoc.c — the Association (<| ... |>) data structure and its builtins.
 *
 * See assoc.h for the representation and performance rationale.  In short: an
 * association is Association[Rule[k,v], ...] with unique, insertion-ordered
 * keys, and every bulk operation is driven by a transient open-addressing
 * hash index (KeyIndex) so construction, de-duplication, Merge, KeyDrop,
 * Counts and GroupBy run in amortised O(n) rather than O(n^2).
 * -------------------------------------------------------------------------- */

#include "assoc.h"
#include "match.h"   /* KeyMemberQ / KeyFreeQ key patterns */
#include "assoc_index.h"
#include "assoc_struct.h"  /* assoc_is_wellformed: AssociationQ */
#include "ndreduce.h"
#include "ndarray.h"
#include "sym_names.h"
#include "symtab.h"
#include "attr.h"
#include "common.h"
#include "eval.h"
#include "print.h"     /* expr_to_string: AssociationThread::idim */
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "linkedlist_seq.h" /* LLSeq: LinkedList arguments */
#include "comparisons.h"   /* sameq_merge_classes: Gather by SameQ */

#include <stdlib.h>
#include <string.h>
#include <stdint.h>

/* ======================================================================
 * KeyIndex — a fixed-capacity open-addressing hash set over Expr* keys.
 *
 * The table stores 1-based indices into a caller-owned array of key
 * pointers (`keys`), so 0 marks an empty slot.  It is sized once, up
 * front, for the maximum number of distinct keys (never grows / rehashes),
 * which keeps every probe branch-predictable and the whole structure a
 * single malloc.  Keys are *borrowed* — the index never owns them.
 * ====================================================================== */
typedef struct {
    size_t* pos;   /* pos[slot] = (entry index into keys[]) + 1; 0 = empty */
    size_t  cap;   /* power of two */
    size_t  mask;  /* cap - 1 */
} KeyIndex;

/* Smallest power of two strictly greater than 2*n (load factor < 0.5),
 * with a floor of 8 so tiny associations still get a real table. */
static size_t ki_capacity_for(size_t n) {
    size_t want = (n < 4 ? 4 : n) * 2 + 1;
    size_t cap = 8;
    while (cap < want) cap <<= 1;
    return cap;
}

static bool ki_init(KeyIndex* ki, size_t n) {
    ki->cap = ki_capacity_for(n);
    ki->mask = ki->cap - 1;
    ki->pos = calloc(ki->cap, sizeof(size_t));
    return ki->pos != NULL;
}

static void ki_free(KeyIndex* ki) {
    free(ki->pos);
    ki->pos = NULL;
}

/* Look up `key`.  Returns the entry index if present, else SIZE_MAX and
 * writes the empty slot to *empty_slot (ready for ki_insert). */
static size_t ki_lookup(const KeyIndex* ki, Expr* const* keys,
                        const Expr* key, size_t* empty_slot) {
    size_t slot = (size_t)expr_hash(key) & ki->mask;
    while (ki->pos[slot] != 0) {
        size_t entry = ki->pos[slot] - 1;
        if (expr_eq(keys[entry], key)) return entry;
        slot = (slot + 1) & ki->mask;
    }
    *empty_slot = slot;
    return SIZE_MAX;
}

static void ki_insert(KeyIndex* ki, size_t slot, size_t entry_index) {
    ki->pos[slot] = entry_index + 1;
}

/* ======================================================================
 * Small expression constructors used throughout this module.
 * ====================================================================== */

/* Build List[...] adopting the `count` expressions in `elems` (the array
 * itself is not freed). */
static Expr* make_list(Expr** elems, size_t count) {
    return expr_new_function(expr_new_symbol(SYM_List), elems, count);
}

/* Build Rule[key, val] adopting both children. */
static Expr* make_rule(Expr* key, Expr* val) {
    Expr* args[2] = { key, val };
    return expr_new_function(expr_new_symbol(SYM_Rule), args, 2);
}

/* Build Missing["KeyAbsent", key] with a fresh copy of `key`. */
static Expr* make_missing(const Expr* key) {
    Expr* args[2] = { expr_new_string("KeyAbsent"), expr_copy((Expr*)key) };
    return expr_new_function(expr_new_symbol(SYM_Missing), args, 2);
}

/* ======================================================================
 * Rule / association predicates and accessors.
 * ====================================================================== */

bool is_association(const Expr* e) {
    return head_is(e, SYM_Association);
}

/* True for a two-argument Rule[k,v] or RuleDelayed[k,v]. */
bool is_rule2(const Expr* e) {
    return (head_is(e, SYM_Rule) || head_is(e, SYM_RuleDelayed)) &&
           e->data.function.arg_count == 2;
}

/* Rebuild an entry around a new value rather than assigning into the old one.
 * See the contract in assoc.h: entries are refcount-shared with the caller's
 * input, so an in-place write reaches every other holder of the association. */
Expr* assoc_entry_with_value(const Expr* entry, Expr* newval) {
    Expr* rargs[2] = { expr_copy(entry->data.function.args[0]), newval };  /* adopted */
    return expr_new_function(expr_copy(entry->data.function.head), rargs, 2);
}

static Expr* rule_key(const Expr* rule) { return rule->data.function.args[0]; }
static Expr* rule_val(const Expr* rule) { return rule->data.function.args[1]; }

/* ======================================================================
 * Canonicalisation: turn a flat list of Rule nodes into a deduplicated,
 * insertion-ordered Association.  First occurrence fixes position; last
 * occurrence fixes value.  Amortised O(count) via the KeyIndex.
 *
 * `rules` are borrowed; the result shares them (refcount copies).
 * ====================================================================== */
Expr* assoc_from_rules(Expr** rules, size_t count) {
    KeyIndex ki;
    if (!ki_init(&ki, count)) return NULL;

    Expr** keys  = malloc(sizeof(Expr*) * (count ? count : 1)); /* borrowed */
    size_t* value_slot = malloc(sizeof(size_t) * (count ? count : 1));
    Expr** out   = malloc(sizeof(Expr*) * (count ? count : 1)); /* owned rules */
    size_t nout = 0;

    for (size_t i = 0; i < count; i++) {
        Expr* k = rule_key(rules[i]);
        size_t slot;
        size_t idx = ki_lookup(&ki, keys, k, &slot);
        if (idx == SIZE_MAX) {
            keys[nout] = k;
            value_slot[nout] = nout;
            ki_insert(&ki, slot, nout);
            /* The entry node itself is shared (a refcount bump), not rebuilt
             * around its key and value: entries are immutable, and a shared
             * node keeps its evaluation stamp.  Rebuilt, every entry of the
             * result was a fresh unstamped Rule the evaluator then re-walked,
             * so a = Append[a, k -> v] in a loop re-evaluated all n entries per
             * step (~0.6 us each; 8000 steps took 84 s). */
            out[nout] = expr_copy(rules[i]);
            nout++;
        } else {
            /* Key already present: overwrite the stored value (last wins). */
            size_t p = value_slot[idx];
            expr_free(out[p]);
            out[p] = expr_copy(rules[i]);
        }
    }

    Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association),out, nout);
    free(out);
    free(keys);
    free(value_slot);
    ki_free(&ki);
    return assoc;
}

/* ======================================================================
 * Association[...] — normalise arguments into a canonical association.
 *
 * Accepts, as arguments, any mix of Rule/RuleDelayed nodes, Lists of such
 * rules, and existing Associations (which are spliced).  Returns NULL when
 * the arguments are already a canonical association (all direct 2-arg rules
 * with unique keys) so the evaluator leaves the node untouched — the common
 * <|a->1, b->2|> literal path therefore costs nothing to re-evaluate.
 * ====================================================================== */

/* Append every rule reachable from `arg` to the (dynamic) collector.
 * Returns false if `arg` is not a rule / list-of-rules / association. */
static bool collect_entries(Expr* arg, Expr*** buf, size_t* n, size_t* cap,
                            bool* spliced) {
    if (is_rule2(arg)) {
        if (*n == *cap) { *cap *= 2; *buf = realloc(*buf, sizeof(Expr*) * *cap); }
        (*buf)[(*n)++] = arg;
        return true;
    }
    if (is_association(arg) || head_is(arg, SYM_List)) {
        *spliced = true;
        for (size_t i = 0; i < arg->data.function.arg_count; i++) {
            if (!is_rule2(arg->data.function.args[i])) return false;
            if (*n == *cap) { *cap *= 2; *buf = realloc(*buf, sizeof(Expr*) * *cap); }
            (*buf)[(*n)++] = arg->data.function.args[i];
        }
        return true;
    }
    return false;
}

/* Association[...] with a LinkedList of rules among its arguments: the
 * association is built entry by entry as the rules are read from the slots
 * (each copied into the answer as it is read, first position and last value
 * winning, as assoc_from_rules), never from a collected array of them. NULL
 * when an argument is not a rule, a rule list, an association or a
 * LinkedList of rules. */
static Expr* association_with_ll(Expr* res) {
    size_t argc = res->data.function.arg_count, total = 0;
    for (size_t i = 0; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (a->type == EXPR_LINKEDLIST) total += (size_t)ll_length(a->data.llist);
        else if (is_rule2(a)) total++;
        else if (is_association(a) || head_is(a, SYM_List)) total += a->data.function.arg_count;
        else return NULL;
    }
    KeyIndex ki;
    if (!ki_init(&ki, total)) return NULL;
    Expr** out  = malloc(sizeof(Expr*) * (total ? total : 1));   /* owned entries */
    Expr** keys = malloc(sizeof(Expr*) * (total ? total : 1));   /* out[k]'s key, borrowed */
    size_t nout = 0;
    bool ok = true;
    for (size_t i = 0; i < argc && ok; i++) {
        Expr* a = res->data.function.args[i];
        LLSeq q;
        bool single = a->type != EXPR_LINKEDLIST && is_rule2(a);
        if (!single) llq_open(a, &q);
        size_t m = single ? 1 : q.n;
        for (size_t j = 0; j < m && ok; j++) {
            Expr* r = single ? a : llq_peek(&q, j);
            if (!is_rule2(r)) { ok = false; break; }
            Expr* entry = assoc_entry_with_value(r, expr_copy(rule_val(r)));
            size_t slot, idx = ki_lookup(&ki, keys, rule_key(entry), &slot);
            if (idx == SIZE_MAX) {
                out[nout] = entry;
                keys[nout] = rule_key(entry);
                ki_insert(&ki, slot, nout);
                nout++;
            } else {                       /* last value wins, position stays */
                expr_free(out[idx]);
                out[idx] = entry;
                keys[idx] = rule_key(entry);
            }
        }
        if (!single) llq_close(&q);
    }
    Expr* result = NULL;
    if (ok) result = expr_new_function(expr_new_symbol(SYM_Association), out, nout);
    else for (size_t k = 0; k < nout; k++) expr_free(out[k]);
    free(out); free(keys); ki_free(&ki);
    return result;
}

Expr* builtin_association(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;

    for (size_t i = 0; i < argc; i++)
        if (res->data.function.args[i]->type == EXPR_LINKEDLIST) return association_with_ll(res);

    size_t cap = argc ? argc : 1, n = 0;
    Expr** entries = malloc(sizeof(Expr*) * cap);
    bool spliced = false;

    for (size_t i = 0; i < argc; i++) {
        if (!collect_entries(res->data.function.args[i], &entries, &n, &cap, &spliced)) {
            free(entries);
            return NULL; /* invalid argument: leave unevaluated */
        }
    }

    /* Detect whether the input is already canonical: all direct rules (no
     * splicing) and no duplicate keys.  If so, no rebuild is needed. */
    bool changed = spliced;
    Expr* result = assoc_from_rules(entries, n);
    if (!changed && result && result->data.function.arg_count != n) {
        changed = true; /* de-duplication removed some keys */
    }
    free(entries);

    if (!changed) {
        expr_free(result);
        /* Already canonical: leave `res` as-is. We do NOT attach an index here —
         * evaluate()'s fixed-point step keeps the ORIGINAL node and discards this
         * rebuilt `res`, so an index built here would be thrown away. The index
         * is instead attached lazily by the first single-key read
         * (assoc_lookup_value), on whichever node actually survives. */
        return NULL;
    }
    return result;
}

/* ======================================================================
 * AssociationQ[expr] — True iff expr is an association.
 * ====================================================================== */
/* Only a WELL-FORMED association answers True: the constructor leaves a
 * malformed Association[1, 2] (or a Map/Apply result such as
 * Association[f[a -> 1]]) unevaluated, and such a node is an ordinary
 * expression, not an association (assoc_struct.h). */
Expr* builtin_associationq(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    return expr_new_symbol(assoc_is_wellformed(res->data.function.args[0])
                           ? SYM_True : SYM_False);
}

/* ======================================================================
 * Keys[assoc] / Values[assoc] — the keys / values as a List.
 * Also accept a single rule or a List of rules (Wolfram parity).
 * ====================================================================== */
static Expr* keys_or_values(Expr* res, bool want_keys) {
    if (res->data.function.arg_count != 1) return NULL;
    Expr* a = res->data.function.args[0];

    if (is_rule2(a))
        return expr_copy(want_keys ? rule_key(a) : rule_val(a));

    if (is_association(a) || head_is(a, SYM_List)) {
        size_t count = a->data.function.arg_count;
        Expr** out = malloc(sizeof(Expr*) * (count ? count : 1));
        for (size_t i = 0; i < count; i++) {
            Expr* el = a->data.function.args[i];
            if (!is_rule2(el)) { while (i--) expr_free(out[i]); free(out); return NULL; }
            out[i] = expr_copy(want_keys ? rule_key(el) : rule_val(el));
        }
        Expr* list = make_list(out, count);
        free(out);
        return list;
    }
    return NULL;
}

Expr* builtin_keys(Expr* res)   { return keys_or_values(res, true);  }
Expr* builtin_values(Expr* res) { return keys_or_values(res, false); }

/* ======================================================================
 * Lookup[assoc, key] / Lookup[assoc, key, default] / Lookup[assoc, {keys}].
 * Missing keys yield Missing["KeyAbsent", key] (or the supplied default).
 * A list of keys builds the index once → O(n + m).
 * ====================================================================== */

/* Linear-scan lookup for a single key (fast path; building an index for one
 * probe is not worth it).  Returns a *borrowed* value pointer or NULL. */
static Expr* assoc_scan(const Expr* assoc, const Expr* key) {
    for (size_t i = 0; i < assoc->data.function.arg_count; i++) {
        Expr* r = assoc->data.function.args[i];
        if (is_rule2(r) && expr_eq(rule_key(r), key)) return rule_val(r);
    }
    return NULL;
}

/* Borrowed value stored under `key`, or NULL if absent.  O(1) amortised when
 * the association carries a persistent index (built at canonicalisation), else
 * the O(n) assoc_scan.  Never mutates `assoc`: no lazy index build on a
 * borrowed/shared node, which keeps single-key reads pure and race-free under
 * the parallel compiled evaluator.  Also accepts a bare List of rules (index
 * absent -> scan), matching the callers that take is_assoc_or_rule_list. */
Expr* assoc_lookup_value(const Expr* assoc, const Expr* key) {
    AssocIndex* idx = expr_fn_assoc_index(assoc);
    if (!idx && is_association(assoc) && assoc->data.function.arg_count > 0) {
        /* Lazily build and cache the index on the FIRST single-key read. Eager
         * attachment at canonicalisation does not survive: evaluate()'s
         * fixed-point step keeps the original association node and frees the
         * rebuilt one an eager index would have been attached to. The reader,
         * by contrast, sees the surviving node — and evaluate()'s in-loop
         * timestamp short-circuit keeps that node stable across a Do/Table/Sum
         * loop, so this O(n) build happens once and every later probe is O(1).
         *
         * Mutating a `const` node is deliberate: the index is benign
         * acceleration metadata on an immutable association (the same discipline
         * as last_evaluated_at), and the interpreter is single-threaded. The
         * compiled evaluator pre-builds the index at its marshalling boundary,
         * so a shared association never reaches this lazy path from a worker
         * thread. assoc_index_build returns NULL for a non-canonical node
         * (an entry that is not a 2-arg rule), leaving the scan below correct. */
        idx = assoc_index_build(assoc->data.function.args, assoc->data.function.arg_count);
        if (idx) expr_fn_set_assoc_index((Expr*)assoc, idx);
    }
    if (idx) {
        int64_t e = assoc_index_lookup(idx, assoc->data.function.args, key);
        return e < 0 ? NULL : rule_val(assoc->data.function.args[e]);
    }
    return assoc_scan(assoc, key);
}

/* Borrowed ENTRY (the Rule or RuleDelayed) stored under `key`, or NULL: what
 * a builtin copies when it carries an entry over unchanged, so a delayed
 * value stays delayed (KeyIntersection, KeyUnion).  Same index as
 * assoc_lookup_value. */
Expr* assoc_lookup_entry(const Expr* assoc, const Expr* key) {
    if (!assoc_lookup_value(assoc, key)) return NULL;     /* builds the index */
    AssocIndex* idx = expr_fn_assoc_index(assoc);
    if (idx) {
        int64_t e = assoc_index_lookup(idx, assoc->data.function.args, key);
        return e < 0 ? NULL : assoc->data.function.args[e];
    }
    for (size_t i = 0; i < assoc->data.function.arg_count; i++) {
        Expr* r = assoc->data.function.args[i];
        if (is_rule2(r) && expr_eq(rule_key(r), (Expr*)key)) return r;
    }
    return NULL;
}

/* A new entry with key `newkey` (adopted) and the value of `entry`, under the
 * entry's own head: a RuleDelayed stays a RuleDelayed (KeyMap, AssociationMap
 * over an association). */
Expr* assoc_entry_with_key(const Expr* entry, Expr* newkey) {
    Expr* rargs[2] = { newkey, expr_copy(entry->data.function.args[1]) };
    return expr_new_function(expr_copy(entry->data.function.head), rargs, 2);
}

/* Build and cache the single-key index NOW.  The compiled evaluator calls this
 * at its marshalling boundary (cf_box), where evaluation is single-threaded, so
 * a subsequent parallel VM run never triggers assoc_lookup_value's lazy index
 * build — which mutates the shared node — from a worker thread.  Idempotent;
 * a no-op if the index already exists, the node is empty, or it is not a
 * canonical association (assoc_index_build returns NULL for a non-2-arg entry). */
void assoc_prebuild_index(const Expr* assoc) {
    if (!assoc || expr_fn_assoc_index(assoc)) return;
    if (!is_association(assoc) || assoc->data.function.arg_count == 0) return;
    AssocIndex* idx = assoc_index_build(assoc->data.function.args, assoc->data.function.arg_count);
    if (idx) expr_fn_set_assoc_index((Expr*)assoc, idx);
}

/* Machine-scalar key lookup for the compiled evaluator (B2 runtime keys).
 * Probes the index (O(1)) with a STACK Expr so a `Lookup[a, i]`-in-a-loop pays
 * no per-iteration malloc.  assoc_lookup_value reads only the key's type and
 * numeric payload (via expr_eq / expr_hash), never its refcount or metadata, so
 * a zeroed stack node is safe.  Returns a borrowed value pointer or NULL. */
Expr* assoc_lookup_value_i64(const Expr* assoc, int64_t key) {
    Expr k; memset(&k, 0, sizeof k);
    k.type = EXPR_INTEGER; k.refcount = 1; k.data.integer = key;
    return assoc_lookup_value(assoc, &k);
}
Expr* assoc_lookup_value_real(const Expr* assoc, double key) {
    Expr k; memset(&k, 0, sizeof k);
    k.type = EXPR_REAL; k.refcount = 1; k.data.real = key;
    return assoc_lookup_value(assoc, &k);
}

/* Lookup / KeyExistsQ accept an association or a bare list of rules (like
 * Keys/Values). A list with non-rule elements simply has no matching keys. */
static bool is_assoc_or_rule_list(const Expr* e) {
    return is_association(e) || head_is(e, SYM_List);
}

/* The body of Lookup once its first two arguments are evaluated.  `deflt` is
 * still HELD: it is evaluated only where a key is actually absent (once per
 * absent key), so Lookup[<|a -> 1|>, a, Print["x"]] prints nothing. */
/* A LinkedList of rules, read from its slots: the value of the first rule
 * whose key is `key` (borrowed from the view), or NULL. The bare-List-of-rules
 * form of Lookup / KeyExistsQ / KeyMemberQ / KeyFreeQ. */
static Expr* ll_rules_value(LLSeq* v, const Expr* key) {
    for (size_t i = 0; i < v->n; i++) {
        Expr* r = llq_peek(v, i);
        if (is_rule2(r) && expr_eq(rule_key(r), (Expr*)key)) return rule_val(r);
    }
    return NULL;
}

static Expr* lookup_core(Expr* res);

/* Lookup[ll, ...]: a LinkedList of associations threads (a LinkedList of the
 * lookups), a LinkedList of rules is looked up like a List of rules. */
static Expr* lookup_ll(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr* key   = res->data.function.args[1];
    Expr* deflt = argc == 3 ? res->data.function.args[2] : NULL;
    LLSeq v;
    llq_open(res->data.function.args[0], &v);
    bool all_assoc = v.n > 0;
    for (size_t i = 0; i < v.n && all_assoc; i++) all_assoc = is_association(llq_peek(&v, i));
    Expr* out;
    if (all_assoc) {
        Expr** rs = malloc(sizeof(Expr*) * v.n);
        for (size_t i = 0; i < v.n; i++) {
            Expr* largs[3] = { expr_copy(llq_peek(&v, i)), expr_copy(key), deflt ? expr_copy(deflt) : NULL };
            Expr* call = expr_new_function(expr_copy(res->data.function.head), largs, argc);
            rs[i] = eval_callback(call);
            expr_free(call);
        }
        out = ll_seq_of(true, rs, v.n);
        free(rs);
    } else if (head_is(key, SYM_Key) && key->data.function.arg_count == 1) {
        Expr* inner = key->data.function.args[0];
        Expr* val = ll_rules_value(&v, inner);
        out = val ? expr_copy(val) : deflt ? evaluate(deflt) : make_missing(inner);
    } else if (head_is(key, SYM_List)) {
        size_t nk = key->data.function.arg_count;
        Expr** vals = malloc(sizeof(Expr*) * (nk ? nk : 1));
        for (size_t j = 0; j < nk; j++) {
            Expr* qk = key->data.function.args[j];
            if (head_is(qk, SYM_Key) && qk->data.function.arg_count == 1)
                qk = qk->data.function.args[0];
            Expr* val = ll_rules_value(&v, qk);
            vals[j] = val ? expr_copy(val) : deflt ? evaluate(deflt) : make_missing(qk);
        }
        out = make_list(vals, nk);
        free(vals);
    } else {
        Expr* val = ll_rules_value(&v, key);
        out = val ? expr_copy(val) : deflt ? evaluate(deflt) : make_missing(key);
    }
    llq_close(&v);
    return out;
}

static Expr* lookup_core(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr* assoc = res->data.function.args[0];
    Expr* key   = res->data.function.args[1];
    Expr* deflt = argc == 3 ? res->data.function.args[2] : NULL;
    if (key->type == EXPR_LINKEDLIST && (assoc->type == EXPR_LINKEDLIST || is_assoc_or_rule_list(assoc))) {
        /* A LinkedList of keys: a LinkedList of the lookups, key by key. */
        LLSeq kv;
        llq_open(key, &kv);
        Expr** rs = malloc(sizeof(Expr*) * (kv.n ? kv.n : 1));
        for (size_t i = 0; i < kv.n; i++) {
            Expr* largs[3] = { expr_copy(assoc), expr_copy(llq_peek(&kv, i)), deflt ? expr_copy(deflt) : NULL };
            Expr* call = expr_new_function(expr_copy(res->data.function.head), largs, argc);
            rs[i] = lookup_core(call);
            if (!rs[i]) rs[i] = eval_callback(call);
            expr_free(call);
        }
        Expr* out = ll_seq_of(true, rs, kv.n);
        free(rs);
        llq_close(&kv);
        return out;
    }
    if (assoc->type == EXPR_LINKEDLIST) return lookup_ll(res);
    if (!is_assoc_or_rule_list(assoc)) return NULL;

    /* Lookup threads over a (non-empty) list of associations, extracting the
     * key from each: Lookup[{a1, a2, ...}, key] -> {Lookup[a1, key], ...}. This
     * is distinct from the rule-list form (whose elements are Rules, not
     * associations). Each element is delegated to Lookup, so a key-list and a
     * default thread through unchanged. */
    if (head_is(assoc, SYM_List) && assoc->data.function.arg_count > 0) {
        bool all_assoc = true;
        for (size_t i = 0; i < assoc->data.function.arg_count; i++)
            if (!is_association(assoc->data.function.args[i])) { all_assoc = false; break; }
        if (all_assoc) {
            size_t m = assoc->data.function.arg_count;
            Expr** out = malloc(sizeof(Expr*) * m);
            for (size_t i = 0; i < m; i++) {
                Expr** largs = malloc(sizeof(Expr*) * argc);
                largs[0] = expr_copy(assoc->data.function.args[i]);
                largs[1] = expr_copy(key);
                if (argc == 3) largs[2] = expr_copy(deflt);
                Expr* call = expr_new_function(expr_copy(res->data.function.head), largs, argc);
                free(largs);
                out[i] = eval_callback(call);
                expr_free(call);
            }
            Expr* list = make_list(out, m);
            free(out);
            return list;
        }
    }

    /* Key[k] wraps a single literal key -- even a list-valued one -- so it must
     * bypass the list-of-keys threading below (A5): Lookup[a, Key[{1,0}]] looks
     * up the one key {1,0}, not the two keys 1 and 0. (Placed after the
     * list-of-associations threading so Lookup[{a1,a2}, Key[k]] still threads.) */
    if (head_is(key, SYM_Key) && key->data.function.arg_count == 1) {
        Expr* inner = key->data.function.args[0];
        Expr* v = assoc_lookup_value(assoc, inner);
        if (v) return expr_copy(v);
        return deflt ? evaluate(deflt) : make_missing(inner);
    }

    /* Lookup over a list of keys: single index build, then O(1) per key. */
    if (head_is(key, SYM_List)) {
        size_t na = assoc->data.function.arg_count;
        size_t nk = key->data.function.arg_count;
        KeyIndex ki;
        if (!ki_init(&ki, na)) return NULL;
        Expr** akeys = malloc(sizeof(Expr*) * (na ? na : 1));
        for (size_t i = 0; i < na; i++) {
            Expr* r = assoc->data.function.args[i];
            if (!is_rule2(r)) continue;
            size_t slot, idx = ki_lookup(&ki, akeys, rule_key(r), &slot);
            if (idx == SIZE_MAX) { akeys[i] = rule_key(r); ki_insert(&ki, slot, i); }
        }
        Expr** out = malloc(sizeof(Expr*) * (nk ? nk : 1));
        for (size_t j = 0; j < nk; j++) {
            Expr* qk = key->data.function.args[j];
            /* Key[k] inside the list is the literal key k, as in the
             * single-key form above: Lookup[a, {Key[{1,0}], Key[{2,1}]}]
             * looks up the two list-valued keys {1,0} and {2,1}. */
            if (head_is(qk, SYM_Key) && qk->data.function.arg_count == 1)
                qk = qk->data.function.args[0];
            size_t slot, idx = ki_lookup(&ki, akeys, qk, &slot);
            if (idx != SIZE_MAX)
                out[j] = expr_copy(rule_val(assoc->data.function.args[idx]));
            else
                out[j] = deflt ? evaluate(deflt) : make_missing(qk);
        }
        Expr* list = make_list(out, nk);
        free(out); free(akeys); ki_free(&ki);
        return list;
    }

    Expr* v = assoc_lookup_value(assoc, key);
    if (v) return expr_copy(v);
    return deflt ? evaluate(deflt) : make_missing(key);
}

/* Lookup is HoldAll (as in Mathematica) so that the default stays lazy: the
 * association and key(s) are evaluated here, the default only on a miss.
 * When the arguments do not form a lookup, the call is returned with its
 * first two arguments evaluated (or left alone if they were already). */
Expr* builtin_lookup(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* a0 = evaluate(res->data.function.args[0]);
    Expr* a1 = evaluate(res->data.function.args[1]);
    Expr* cargs[3] = { a0, a1, argc == 3 ? expr_copy(res->data.function.args[2]) : NULL };
    Expr* call = expr_new_function(expr_copy(res->data.function.head), cargs, argc);
    Expr* out = lookup_core(call);
    if (!out && !(expr_eq(a0, res->data.function.args[0]) &&
                  expr_eq(a1, res->data.function.args[1])))
        return call;                     /* args changed: expose evaluated form */
    expr_free(call);
    return out;
}

/* ======================================================================
 * KeyExistsQ[assoc, key] — True iff the key is present.
 * ====================================================================== */
Expr* builtin_keyexistsq(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* assoc = res->data.function.args[0];
    Expr* key   = res->data.function.args[1];
    if (assoc->type == EXPR_LINKEDLIST) {        /* a LinkedList of rules */
        LLSeq v;
        llq_open(assoc, &v);
        bool found = ll_rules_value(&v, key) != NULL;
        llq_close(&v);
        return expr_new_symbol(found ? SYM_True : SYM_False);
    }
    if (!is_assoc_or_rule_list(assoc)) return NULL;
    return expr_new_symbol(assoc_lookup_value(assoc, key) ? SYM_True : SYM_False);
}

/* True when `e` contains a pattern construct, so it must be matched rather
 * than looked up.  A pattern-free key keeps the O(1) index probe. */
static bool key_contains_pattern(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Blank || n == SYM_BlankSequence || n == SYM_BlankNullSequence ||
            n == SYM_Pattern || n == SYM_Alternatives || n == SYM_Except ||
            n == SYM_PatternTest || n == SYM_Condition || n == SYM_Optional ||
            n == SYM_Repeated || n == SYM_RepeatedNull || SYM_IS_HOLDPATTERN(n) ||
            n == SYM_Verbatim || n == SYM_PatternSequence ||
            n == SYM_OrderlessPatternSequence || n == SYM_Longest || n == SYM_Shortest ||
            n == SYM_KeyValuePattern)    /* audit KeyMemberQ#1 */
            return true;
    } else if (key_contains_pattern(h)) {
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (key_contains_pattern(e->data.function.args[i])) return true;
    return false;
}

/* True iff some key of `assoc` (association or rule list) matches `patt`.
 * KeyMemberQ/KeyFreeQ treat their second argument as a pattern, as in
 * Mathematica (KeyMemberQ[a, _] is True for any non-empty a); KeyExistsQ does
 * not (KeyExistsQ[a, _] looks for the literal key `_`). */
static bool assoc_some_key_matches(const Expr* assoc, Expr* patt) {
    if (assoc->type == EXPR_LINKEDLIST) {        /* a LinkedList of rules */
        LLSeq v;
        llq_open(assoc, &v);
        bool any = false;
        for (size_t i = 0; i < v.n && !any; i++) {
            Expr* r = llq_peek(&v, i);
            if (!is_rule2(r)) continue;
            if (!key_contains_pattern(patt)) { any = expr_eq(rule_key(r), patt); continue; }
            MatchEnv* env = env_new();
            any = match(rule_key(r), patt, env);
            env_free(env);
        }
        llq_close(&v);
        return any;
    }
    if (!key_contains_pattern(patt)) return assoc_lookup_value(assoc, patt) != NULL;
    for (size_t i = 0; i < assoc->data.function.arg_count; i++) {
        Expr* r = assoc->data.function.args[i];
        if (!is_rule2(r)) continue;
        MatchEnv* env = env_new();
        bool ok = match(rule_key(r), patt, env);
        env_free(env);
        if (ok) return true;
    }
    return false;
}

/* KeyMemberQ[assoc, patt]: does any key match patt?  KeyFreeQ is its
 * complement.  Both accept an association or a bare list of rules. */
Expr* builtin_keymemberq(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* assoc = res->data.function.args[0];
    if (!is_assoc_or_rule_list(assoc) && assoc->type != EXPR_LINKEDLIST) return NULL;
    return expr_new_symbol(assoc_some_key_matches(assoc, res->data.function.args[1]) ? SYM_True : SYM_False);
}

Expr* builtin_keyfreeq(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* assoc = res->data.function.args[0];
    if (!is_assoc_or_rule_list(assoc) && assoc->type != EXPR_LINKEDLIST) return NULL;
    return expr_new_symbol(assoc_some_key_matches(assoc, res->data.function.args[1]) ? SYM_False : SYM_True);
}

/* ======================================================================
 * KeyDrop[assoc, key|{keys}] / KeyTake[assoc, key|{keys}].
 * Both preserve association order; a drop/keep set is indexed once.
 * ====================================================================== */

/* Native single-association core: a fresh Association with the keys in `karg`
 * (a key or a List of keys) dropped (take=false) or kept (take=true).  Borrows
 * `assoc` and `karg`; returns an owned node, or NULL if `assoc` is not an
 * association.  The compiled evaluator (B3) calls this directly — no evaluator,
 * no call-node round-trip — and the result carries no index yet (the caller
 * prebuilds one when the result feeds further O(1) reads). */
Expr* assoc_key_select(const Expr* assoc, const Expr* karg, bool take) {
    if (!is_association(assoc)) return NULL;

    /* Normalise the key argument to an array of key pointers. */
    Expr** wanted; size_t nwanted;
    if (head_is(karg, SYM_List)) {
        nwanted = karg->data.function.arg_count;
        wanted = karg->data.function.args;
    } else {
        nwanted = 1;
        wanted = (Expr**)&karg;
    }

    KeyIndex ki;
    if (!ki_init(&ki, nwanted)) return NULL;
    Expr** wk = malloc(sizeof(Expr*) * (nwanted ? nwanted : 1));
    /* last[f] = position of the LAST occurrence of the key first seen at f. */
    size_t* last = malloc(sizeof(size_t) * (nwanted ? nwanted : 1));
    for (size_t i = 0; i < nwanted; i++) {
        size_t slot, idx = ki_lookup(&ki, wk, wanted[i], &slot);
        if (idx == SIZE_MAX) { wk[i] = wanted[i]; ki_insert(&ki, slot, i); last[i] = i; }
        else last[idx] = i;
    }

    size_t na = assoc->data.function.arg_count;
    if (take) {
        /* KeyTake keeps the REQUESTED order (Mathematica 15): KeyTake[<|a -> 1,
         * b -> 2, c -> 3|>, {c, a}] is <|c -> 3, a -> 1|>. A repeated key is
         * placed at its last occurrence ({c, a, c} gives <|a -> .., c -> ..|>),
         * and absent keys are skipped. The association's entries are indexed
         * once (keeping the entry, so a RuleDelayed stays delayed): O(n + m). */
        KeyIndex ai;
        Expr** ak = malloc(sizeof(Expr*) * (na ? na : 1));
        if (!ki_init(&ai, na)) { free(ak); free(wk); free(last); ki_free(&ki); return NULL; }
        for (size_t j = 0; j < na; j++) {
            Expr* r = assoc->data.function.args[j];
            ak[j] = NULL;
            if (!is_rule2(r)) continue;
            size_t slot;
            if (ki_lookup(&ai, ak, rule_key(r), &slot) == SIZE_MAX) {
                ak[j] = rule_key(r);
                ki_insert(&ai, slot, j);
            }
        }
        Expr** out = malloc(sizeof(Expr*) * (nwanted ? nwanted : 1));
        size_t nout = 0;
        for (size_t i = 0; i < nwanted; i++) {
            size_t slot, f = ki_lookup(&ki, wk, wanted[i], &slot);
            if (f == SIZE_MAX || last[f] != i) continue;   /* not its last occurrence */
            size_t j = ki_lookup(&ai, ak, wanted[i], &slot);
            if (j != SIZE_MAX) out[nout++] = expr_copy(assoc->data.function.args[j]);
        }
        Expr* result = expr_new_function(expr_new_symbol(SYM_Association), out, nout);
        free(out); free(ak); ki_free(&ai);
        free(wk); free(last); ki_free(&ki);
        return result;
    }
    free(last);
    Expr** out = malloc(sizeof(Expr*) * (na ? na : 1));
    size_t nout = 0;
    for (size_t i = 0; i < na; i++) {
        Expr* r = assoc->data.function.args[i];
        size_t slot;
        bool present = ki_lookup(&ki, wk, rule_key(r), &slot) != SIZE_MAX;
        if (present == take) out[nout++] = expr_copy(r);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association), out, nout);
    free(out); free(wk); ki_free(&ki);
    return result;
}

/* Functional key set (compiled B5): a fresh Association equal to `assoc` with
 * `key` mapped to `newval` — the value replaced IN PLACE (order preserved) if the
 * key is already present, else a new entry appended at the end.  Borrows `assoc`
 * and `key`; ADOPTS `newval` (used exactly once).  Owned result, or NULL if
 * `assoc` is not an association (then the caller must free `newval`). */
Expr* assoc_set_key(const Expr* assoc, const Expr* key, Expr* newval) {
    if (!is_association(assoc)) return NULL;
    size_t n = assoc->data.function.arg_count;
    Expr** rules = malloc((n + 1) * sizeof(Expr*));
    if (!rules) return NULL;
    size_t m = 0;
    bool replaced = false;
    for (size_t i = 0; i < n; i++) {
        Expr* entry = assoc->data.function.args[i];
        if (!replaced && is_rule2(entry) && expr_eq(rule_key(entry), key)) {
            rules[m++] = assoc_entry_with_value(entry, newval);   /* adopts newval */
            replaced = true;
        } else {
            rules[m++] = expr_copy(entry);
        }
    }
    if (!replaced) rules[m++] = make_rule(expr_copy((Expr*)key), newval);  /* adopts newval */
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association), rules, m);
    free(rules);
    return result;
}

/* Append[assoc, key -> newval] with the interpreter's (the reference) key
 * order: an existing entry with that key is REMOVED from where it was and the
 * new rule goes at the END, so Append[<|a -> 1, b -> 2|>, a -> 9] is
 * <|b -> 2, a -> 9|>.  (assoc_set_key, which replaces in place, is the older
 * behaviour and is kept for its other callers.)  Adopts `newval`. */
Expr* assoc_append_key(const Expr* assoc, const Expr* key, Expr* newval) {
    if (!is_association(assoc)) return NULL;
    size_t n = assoc->data.function.arg_count;
    Expr** rules = malloc((n + 1) * sizeof(Expr*));
    if (!rules) return NULL;
    size_t m = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* entry = assoc->data.function.args[i];
        if (is_rule2(entry) && expr_eq(rule_key(entry), key)) continue;   /* moved to the end */
        rules[m++] = expr_copy(entry);
    }
    rules[m++] = make_rule(expr_copy((Expr*)key), newval);                /* adopts newval */
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association), rules, m);
    free(rules);
    return result;
}

static Expr* key_drop_take(Expr* res, bool take) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* assoc = res->data.function.args[0];
    Expr* karg  = res->data.function.args[1];

    /* KeyDrop[5, "a"]: an atom is no association -- ::invrl (audit KeyDrop#3). */
    if (expr_is_plain_atom(assoc)) {
        char* s = expr_to_string(assoc);
        mth_message(take ? "KeyTake" : "KeyDrop", "invrl",
                    "The argument %s is not a valid Association or a list of rules.", s ? s : "");
        free(s);
        return NULL;
    }

    /* Thread over a (non-empty) list of associations, dropping/keeping the keys
     * in each: KeyDrop[{a1, a2, ...}, keys] -> {KeyDrop[a1, keys], ...}. This is
     * the column-of-records form (matching Wolfram and Lookup's threading). Each
     * element is delegated to the same builtin, so a single key or a key-list
     * both thread. */
    if (head_is(assoc, SYM_List) && assoc->data.function.arg_count > 0) {
        bool all_assoc = true;
        for (size_t i = 0; i < assoc->data.function.arg_count; i++)
            if (!is_association(assoc->data.function.args[i])) { all_assoc = false; break; }
        if (all_assoc) {
            size_t m = assoc->data.function.arg_count;
            Expr** out = malloc(sizeof(Expr*) * m);
            for (size_t i = 0; i < m; i++) {
                Expr* a2[2] = { expr_copy(assoc->data.function.args[i]), expr_copy(karg) };
                Expr* call = expr_new_function(expr_copy(res->data.function.head), a2, 2);
                out[i] = eval_callback(call);
                expr_free(call);
            }
            Expr* list = make_list(out, m);
            free(out);
            return list;
        }
    }

    /* A list of rules selects like the association it names, and answers as
     * a list of the surviving rules (KeyTake[{"a" -> 1, "b" -> 2}, {"a"}] is
     * {"a" -> 1}; audit KeyDrop#1, KeyTake#1). */
    if (head_is(assoc, SYM_List)) {
        size_t m = assoc->data.function.arg_count;
        for (size_t i = 0; i < m; i++)
            if (!is_rule2(assoc->data.function.args[i])) return NULL;
        Expr* a = assoc_from_rules(assoc->data.function.args, m);
        Expr* sel = a ? assoc_key_select(a, karg, take) : NULL;
        if (a) expr_free(a);
        if (!sel) return NULL;
        if (!is_association(sel)) return sel;
        size_t k = sel->data.function.arg_count;
        Expr** ents = malloc(sizeof(Expr*) * (k ? k : 1));
        for (size_t i = 0; i < k; i++) ents[i] = expr_copy(sel->data.function.args[i]);
        Expr* list = make_list(ents, k);
        free(ents);
        expr_free(sel);
        return list;
    }

    return assoc_key_select(assoc, karg, take);
}

Expr* builtin_keydrop(Expr* res) { return key_drop_take(res, false); }
Expr* builtin_keytake(Expr* res) { return key_drop_take(res, true);  }

/* ======================================================================
 * KeyUnion[{assoc1, assoc2, ...}] — pad every association to the shared key
 * set (the union of all keys, in first-appearance order). A key absent from a
 * given association is filled with Missing["KeyAbsent", key]. Returns the list
 * of equalised associations, ready for row-wise / tabular processing.
 *
 * The union is collected in one O(sum of sizes) hash pass; each association is
 * then rebuilt against a hash index of its own keys, so the whole operation is
 * linear rather than the O(keys * entries) of repeated membership scans.
 * ====================================================================== */
Expr* builtin_keyunion(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;   /* list form only */
    Expr* lst = res->data.function.args[0];
    if (!head_is(lst, SYM_List)) return NULL;
    size_t m = lst->data.function.arg_count;
    for (size_t j = 0; j < m; j++)
        if (!is_association(lst->data.function.args[j])) return NULL;

    /* Upper bound on distinct keys: the total number of entries. */
    size_t total = 0;
    for (size_t j = 0; j < m; j++)
        total += lst->data.function.args[j]->data.function.arg_count;

    KeyIndex uki;
    if (!ki_init(&uki, total)) return NULL;
    Expr** ukeys = malloc(sizeof(Expr*) * (total ? total : 1)); /* borrowed */
    size_t nu = 0;
    for (size_t j = 0; j < m; j++) {
        Expr* a = lst->data.function.args[j];
        size_t na = a->data.function.arg_count;
        for (size_t i = 0; i < na; i++) {
            Expr* k = rule_key(a->data.function.args[i]);
            size_t slot;
            if (ki_lookup(&uki, ukeys, k, &slot) == SIZE_MAX) {
                ukeys[nu] = k; ki_insert(&uki, slot, nu); nu++;
            }
        }
    }

    Expr** outer = malloc(sizeof(Expr*) * (m ? m : 1));
    for (size_t j = 0; j < m; j++) {
        Expr* a = lst->data.function.args[j];
        size_t na = a->data.function.arg_count;
        /* Index this association's own keys so each union key is one lookup. */
        KeyIndex jki;
        ki_init(&jki, na);
        Expr** jkeys = malloc(sizeof(Expr*) * (na ? na : 1)); /* borrowed */
        for (size_t i = 0; i < na; i++) {
            Expr* k = rule_key(a->data.function.args[i]);
            size_t slot;
            if (ki_lookup(&jki, jkeys, k, &slot) == SIZE_MAX) {
                jkeys[i] = k; ki_insert(&jki, slot, i);
            }
        }
        Expr** entries = malloc(sizeof(Expr*) * (nu ? nu : 1));
        for (size_t u = 0; u < nu; u++) {
            Expr* k = ukeys[u];
            size_t slot, idx = ki_lookup(&jki, jkeys, k, &slot);
            /* a present entry is carried over whole, so a RuleDelayed stays
             * delayed (audit KeyUnion#1); a padded one is a Rule to Missing */
            if (idx == SIZE_MAX) {
                Expr* rargs[2] = { expr_copy(k), make_missing(k) };
                entries[u] = expr_new_function(expr_new_symbol(SYM_Rule), rargs, 2);
            } else {
                entries[u] = expr_copy(a->data.function.args[idx]);
            }
        }
        outer[j] = expr_new_function(expr_new_symbol(SYM_Association),entries, nu);
        free(entries); free(jkeys); ki_free(&jki);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), outer, m);
    free(outer); free(ukeys); ki_free(&uki);
    return result;
}

/* ======================================================================
 * KeyValueMap[f, assoc] — List[f[k1,v1], f[k2,v2], ...].
 * The applications are left for the evaluator to reduce.
 * ====================================================================== */
Expr* builtin_keyvaluemap(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* f     = res->data.function.args[0];
    Expr* assoc = res->data.function.args[1];
    if (!is_association(assoc)) return NULL;

    size_t n = assoc->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* r = assoc->data.function.args[i];
        Expr* fargs[2] = { expr_copy(rule_key(r)), expr_copy(rule_val(r)) };
        out[i] = expr_new_function(expr_copy(f), fargs, 2);
    }
    Expr* list = make_list(out, n);
    free(out);
    return list;
}

/* ======================================================================
 * AssociationThread[keys, values] / AssociationThread[keys -> values].
 * ====================================================================== */
Expr* builtin_associationthread(Expr* res) {
    Expr *keys = NULL, *vals = NULL;
    size_t argc = res->data.function.arg_count;
    if (argc == 1 && is_rule2(res->data.function.args[0])) {
        keys = rule_key(res->data.function.args[0]);
        vals = rule_val(res->data.function.args[0]);
    } else if (argc == 2) {
        keys = res->data.function.args[0];
        vals = res->data.function.args[1];
    } else {
        return NULL;
    }
    if (!head_is(keys, SYM_List) && keys->type != EXPR_LINKEDLIST) return NULL;
    /* Keys and values may be LinkedLists, read from their slots. */
    LLSeq kv, vv;
    memset(&vv, 0, sizeof vv);
    llq_open(keys, &kv);
    size_t n = kv.n;
    /* A non-List value is given to every key: AssociationThread[{a, b} -> 1]
     * is <|a -> 1, b -> 1|>. */
    bool scalar = !head_is(vals, SYM_List) && vals->type != EXPR_LINKEDLIST;
    if (!scalar) llq_open(vals, &vv);
    if (!scalar && n != vv.n) {
        llq_close(&kv);
        llq_close(&vv);
        char* ks = expr_to_string(keys);
        char* vs = expr_to_string(vals);
        mth_message("AssociationThread", "idim", "%s and %s must have the same length.",
                    ks ? ks : "?", vs ? vs : "?");
        free(ks); free(vs);
        return NULL;
    }

    Expr** rules = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++)
        rules[i] = make_rule(expr_copy(llq_peek(&kv, i)), expr_copy(scalar ? vals : llq_peek(&vv, i)));
    Expr* assoc = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    free(rules);
    llq_close(&kv);
    llq_close(&vv);
    return assoc;
}

/* ======================================================================
 * Counts[list] — <|element -> count, ...|> by first appearance.
 * Hash-indexed: one pass, O(n).
 * ====================================================================== */
/* Counts[buffer]: run Tally over the machine words and relabel its {key, count}
 * pairs as key -> count rules. Returns NULL if Tally did not answer with the
 * pair-list shape, in which case the caller carries on as before. */
static Expr* counts_from_ndarray(Expr* list) {
    Expr** targs = malloc(sizeof(Expr*) * 1);
    if (!targs) return NULL;
    targs[0] = expr_copy(list);
    Expr* tcall = expr_new_function(expr_new_symbol(SYM_Tally), targs, 1);
    free(targs);
    Expr* tally = ndred_tally(tcall);
    expr_free(tcall);
    if (!tally) return NULL;

    /* Tally answers in EITHER of two shapes and both have to be read here.
     * Over an int64 buffer its {key, count} pairs are themselves machine
     * words, so it hands back a rank-2 ARRAY -- which is the whole point of
     * the direct-indexed path -- while the float64 route builds an ordinary
     * List of pairs. Reading only the List shape silently left Counts
     * unevaluated for exactly the integer data it exists for. */
    size_t nd;
    if (is_ndarray(tally)) {
        if (tally->data.ndarray.rank != 2 || tally->data.ndarray.dims[1] != 2) {
            expr_free(tally); return NULL;
        }
        nd = (size_t)tally->data.ndarray.dims[0];
    } else if (head_is(tally, SYM_List)) {
        nd = tally->data.function.arg_count;
    } else {
        expr_free(tally); return NULL;
    }

    Expr** rules = malloc(sizeof(Expr*) * (nd ? nd : 1));
    if (!rules) { expr_free(tally); return NULL; }
    for (size_t i = 0; i < nd; i++) {
        Expr *key, *cnt;
        if (is_ndarray(tally)) {
            /* ndarray_element_to_expr is the one place that decides an
             * element's head, so an int64 count comes back an exact Integer. */
            key = ndarray_element_to_expr(tally, 2 * i);
            cnt = ndarray_element_to_expr(tally, 2 * i + 1);
        } else {
            Expr* pair = tally->data.function.args[i];
            if (!head_is(pair, SYM_List) || pair->data.function.arg_count != 2) {
                for (size_t j = 0; j < i; j++) expr_free(rules[j]);
                free(rules); expr_free(tally);
                return NULL;
            }
            key = expr_copy(pair->data.function.args[0]);
            cnt = expr_copy(pair->data.function.args[1]);
        }
        rules[i] = make_rule(key, cnt);
    }
    Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association),rules, nd);
    free(rules);
    expr_free(tally);
    return assoc;
}

/* Counts over a machine array -> <|element -> count|>, native (via ndred_tally,
 * no evaluator).  Borrows `arr`; owned result, or NULL if `arr` is not an
 * NDArray or the tally could not be formed.  Exposed for the compiled evaluator. */
Expr* assoc_counts_ndarray(const Expr* arr) {
    if (!arr || !is_ndarray(arr)) return NULL;
    return counts_from_ndarray((Expr*)arr);
}

Expr* builtin_counts(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    Expr* list = res->data.function.args[0];
    /* A buffer is counted by Tally's machine-word hash, then relabelled.
     *
     * Counts and Tally answer the same question in two presentations -- a
     * key -> count Association against a list of {key, count} pairs -- and
     * ndred_tally already does the counting on the raw int64/float64 words,
     * direct-indexed when the value range allows and hashed otherwise. Running
     * it and rewriting the pairs as rules costs one pass over the DISTINCT
     * values, which is the small number here; the alternative was ki_lookup
     * over 10^6 boxed Exprs. Tally declines exactly the dtypes and ranks it
     * cannot key faithfully (complex, rank > 1, non-finite floats) and returns
     * the List-path answer for them, which arrives here as an ordinary List of
     * pairs and is rewritten the same way. */
    if (is_ndarray(list)) { Expr* r = counts_from_ndarray(list); if (r) return r; }
    /* Counts over an association tallies its values (Counts[Values[assoc]]). */
    if (is_association(list)) { Expr* r = assoc_apply_over_values(res); if (r) return r; }
    if (list->type == EXPR_LINKEDLIST) {
        /* A typed LinkedList is counted on the packed Tally's kernel (its
         * gathered slots as machine words), first-appearance order. */
        const LinkedList* ll = list->data.llist;
        LLKind k = ll_kind(ll);
        size_t m = (size_t)ll_length(ll);
        if (m > 0 && (k == LL_I64 || k == LL_REAL)) {
            void* buf = malloc(sizeof(double) * m);
            uint64_t* words; int64_t* cs; size_t nu;
            ll_gather(ll, 0, (int64_t)m, buf);
            bool ok = ndred_tally_words_raw(buf, k == LL_I64 ? NDT_INT64 : NDT_FLOAT64, m, &words, &cs, &nu);
            free(buf);
            if (ok) {
                Expr** rules = malloc(sizeof(Expr*) * (nu ? nu : 1));
                for (size_t u = 0; u < nu; u++) {
                    Expr* key;
                    if (k == LL_I64) key = expr_new_integer((int64_t)words[u]);
                    else { double x; memcpy(&x, &words[u], sizeof x); key = expr_new_real(x); }
                    rules[u] = make_rule(key, expr_new_integer(cs[u]));
                }
                Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association), rules, nu);
                free(rules); free(words); free(cs);
                return assoc;
            }
        }
    }
    if (!head_is(list, SYM_List) && list->type != EXPR_LINKEDLIST) return NULL;
    /* The distinct elements by index, read on demand (a LinkedList from a
     * snapshot of its slots). */
    LLSeq lv;
    llq_open(list, &lv);
    size_t n = lv.n;

    LLIdxSet seen;
    llis_init(&seen, n);
    size_t* first = malloc(sizeof(size_t) * (n ? n : 1));   /* class -> first index */
    size_t* cls   = malloc(sizeof(size_t) * (n ? n : 1));   /* index -> class */
    int64_t* cnt = malloc(sizeof(int64_t) * (n ? n : 1));
    size_t ndistinct = 0;

    for (size_t i = 0; i < n; i++) {
        size_t j = llis_add(&seen, llq_peek_fn, &lv, i);
        if (j == SIZE_MAX) {
            cls[i] = ndistinct;
            first[ndistinct] = i;
            cnt[ndistinct] = 1;
            ndistinct++;
        } else {
            cls[i] = cls[j];
            cnt[cls[j]]++;
        }
    }

    Expr** rules = malloc(sizeof(Expr*) * (ndistinct ? ndistinct : 1));
    for (size_t i = 0; i < ndistinct; i++)
        rules[i] = make_rule(expr_copy(llq_peek(&lv, first[i])), expr_new_integer(cnt[i]));
    Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association),rules, ndistinct);
    free(rules); free(first); free(cls); free(cnt);
    llis_free(&seen);
    llq_close(&lv);
    return assoc;
}

/* ======================================================================
 * GroupBy[list, f] — <|f[x] -> {x, ...}, ...|> preserving first-key order.
 * f is applied once per element (O(n) evaluations) and grouping is
 * hash-indexed, so the whole operation is O(n) plus f's cost.
 * ====================================================================== */
/* The grouping engine of GroupBy and GatherBy/Gather, over element INDICES
 * of q (elements read on demand; a LinkedList from a snapshot). Each element
 * is keyed by keyfn[subject] (subject = the value of an association entry, else
 * the element), or by the element itself when keyfn is NULL. Groups are in
 * first-appearance order: group g holds the indices order[start[g] ..
 * start[g] + cnt[g]). *keys_out receives the owned group keys when keyfn is
 * given (NULL otherwise). Returns the group count. */
static size_t group_indices(LLSeq* q, bool assoc_in, Expr* keyfn, Expr*** keys_out,
                            size_t** order, size_t** start, size_t** cnt) {
    size_t n = q->n;
    size_t* cls = malloc(sizeof(size_t) * (n ? n : 1));      /* element -> group */
    size_t* gc  = calloc(n ? n : 1, sizeof(size_t));
    size_t ng = 0;
    Expr** keys = NULL;
    if (keyfn || assoc_in) {
        KeyIndex ki;
        ki_init(&ki, n);
        keys = malloc(sizeof(Expr*) * (n ? n : 1));          /* owned group keys */
        for (size_t i = 0; i < n; i++) {
            Expr* x = llq_peek(q, i);
            Expr* key_input = assoc_in ? rule_val(x) : x;
            Expr* key;
            if (keyfn) {
                Expr* fx_args[1] = { expr_copy(key_input) };
                Expr* fx = expr_new_function(expr_copy(keyfn), fx_args, 1);
                key = eval_callback(fx);
                expr_free(fx);
            } else {
                key = expr_copy(key_input);
            }
            size_t slot, idx = ki_lookup(&ki, keys, key, &slot);
            if (idx == SIZE_MAX) { keys[ng] = key; ki_insert(&ki, slot, ng); idx = ng++; }
            else expr_free(key);
            cls[i] = idx;
            gc[idx]++;
        }
        ki_free(&ki);
    } else {
        /* the element is its own key: an index set over the elements */
        LLIdxSet seen;
        llis_init(&seen, n);
        for (size_t i = 0; i < n; i++) {
            size_t j = llis_add(&seen, llq_peek_fn, q, i);
            cls[i] = (j == SIZE_MAX) ? ng++ : cls[j];
            gc[cls[i]]++;
        }
        llis_free(&seen);
    }
    size_t* st = malloc(sizeof(size_t) * (ng ? ng : 1));
    size_t* fill = calloc(ng ? ng : 1, sizeof(size_t));
    for (size_t g = 0, at = 0; g < ng; g++) { st[g] = at; at += gc[g]; }
    size_t* ord = malloc(sizeof(size_t) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) ord[st[cls[i]] + fill[cls[i]]++] = i;
    free(fill); free(cls);
    *keys_out = keys; *order = ord; *start = st; *cnt = gc;
    return ng;
}

Expr* builtin_groupby(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 2 && argc != 3) return NULL;
    Expr* list = res->data.function.args[0];
    Expr* f    = res->data.function.args[1];
    Expr* reducer = (argc == 3) ? res->data.function.args[2] : NULL;
    /* GroupBy[assoc, f]: group the entries by f[value] into sub-associations
     * (keys preserved); GroupBy[assoc, f, red] reduces each sub-association. The
     * keyfn -> valfn transform form is list-only, so leave it unevaluated on an
     * association. */
    bool assoc_in = is_association(list);
    if (!head_is(list, SYM_List) && !assoc_in && list->type != EXPR_LINKEDLIST) return NULL;

    /* GroupBy[list, {f1, f2, ...}(, red)]: multi-level grouping into nested
     * associations -- group by f1, then each group by {f2, ...}, the reducer
     * applying only at the innermost level (Mathematica 15). A level given as
     * keyfn -> valfn transforms the elements the next level sees. */
    if (head_is(f, SYM_List) || f->type == EXPR_LINKEDLIST) {
        /* the functions, from a List or a LinkedList (whose rest stays one) */
        LLSeq fv;
        llq_open(f, &fv);
        size_t nf = fv.n;
        if (nf == 0) { llq_close(&fv); return NULL; }
        if (nf == 1) {   /* GroupBy[list, {f}(, red)] == GroupBy[list, f(, red)] */
            Expr* a3[3] = { expr_copy(list), expr_copy(llq_peek(&fv, 0)),
                            reducer ? expr_copy(reducer) : NULL };
            llq_close(&fv);
            return expr_new_function(expr_new_symbol(SYM_GroupBy), a3, reducer ? 3 : 2);
        }
        Expr* first_args[2] = { expr_copy(list), expr_copy(llq_peek(&fv, 0)) };
        Expr* first_call = expr_new_function(expr_new_symbol(SYM_GroupBy), first_args, 2);
        Expr* outer = evaluate(first_call);
        expr_free(first_call);
        if (!is_association(outer)) { expr_free(outer); llq_close(&fv); return NULL; }
        Expr** rest = malloc(sizeof(Expr*) * (nf - 1));
        for (size_t i = 1; i < nf; i++) rest[i - 1] = expr_copy(llq_peek(&fv, i));
        Expr* rest_list = ll_seq_of(llq_linked(&fv), rest, nf - 1);
        free(rest);
        llq_close(&fv);
        size_t ng = outer->data.function.arg_count;
        Expr** rules = malloc(sizeof(Expr*) * (ng ? ng : 1));
        for (size_t i = 0; i < ng; i++) {
            Expr* r = outer->data.function.args[i];
            Expr* sub[3] = { expr_copy(rule_val(r)), expr_copy(rest_list),
                             reducer ? expr_copy(reducer) : NULL };
            Expr* inner = expr_new_function(expr_new_symbol(SYM_GroupBy), sub, reducer ? 3 : 2);
            rules[i] = make_rule(expr_copy(rule_key(r)), inner);   /* evaluator reduces inner */
        }
        Expr* result = expr_new_function(expr_new_symbol(SYM_Association), rules, ng);
        free(rules);
        expr_free(rest_list);
        expr_free(outer);
        return result;
    }

    if (assoc_in && is_rule2(f)) return NULL;
    /* A LinkedList groups from a snapshot of its slots; each group is a
     * LinkedList. */
    LLSeq lv;
    llq_open(list, &lv);
    bool linked = llq_linked(&lv);
    size_t n = lv.n;

    /* GroupBy[list, keyfn -> valfn, ...]: group by keyfn[x] but collect
     * valfn[x] in each group (Wolfram's key -> value transform form). */
    Expr* keyfn = f;
    Expr* valfn = NULL;
    if (is_rule2(f)) { keyfn = rule_key(f); valfn = rule_val(f); }

    (void)n;
    Expr** keys; size_t *order, *start, *gcnt;
    size_t ngroups = group_indices(&lv, assoc_in, keyfn, &keys, &order, &start, &gcnt);

    Expr** rules = malloc(sizeof(Expr*) * (ngroups ? ngroups : 1));
    for (size_t g = 0; g < ngroups; g++) {
        /* Each group is a sub-association for an association input, else a
         * list (a LinkedList, copied slot to slot, for a LinkedList); with a
         * value transform, the List (LinkedList) of valfn[x]. */
        Expr* group_list;
        if (valfn) {
            Expr** vals = malloc(sizeof(Expr*) * (gcnt[g] ? gcnt[g] : 1));
            for (size_t t = 0; t < gcnt[g]; t++) {
                Expr* vx_args[1] = { expr_copy(llq_peek(&lv, order[start[g] + t])) };
                Expr* vx = expr_new_function(expr_copy(valfn), vx_args, 1);
                vals[t] = eval_callback(vx);
                expr_free(vx);
            }
            group_list = ll_seq_of(linked, vals, gcnt[g]);
            free(vals);
        } else {
            group_list = llq_emit(&lv, order + start[g], gcnt[g]);
        }
        /* GroupBy[list, f, g] applies the reducer g to each group; the
         * g[{group}] application is left for the evaluator to reduce. */
        Expr* value = reducer
            ? expr_new_function(expr_copy(reducer), &group_list, 1)
            : group_list;
        rules[g] = make_rule(keys[g], value); /* adopts key + value */
    }
    Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association),rules, ngroups);
    free(rules); free(keys); free(order); free(start); free(gcnt);
    llq_close(&lv);
    return assoc;
}

/* ======================================================================
 * GatherBy[list, f] / Gather[list] — {group1, group2, ...}: gather elements
 * with equal f[x] into sublists, in first-appearance order (like GroupBy but
 * returning the groups as a plain list of lists). Hash-indexed, O(n) plus the
 * cost of f.
 *
 * assoc_gather_core is the single grouping engine behind both builtins. A NULL
 * `f` means "group by the element itself" — the identity key function — which
 * is exactly what Gather[list] needs; taking that path as a NULL check rather
 * than as f = Identity avoids n redundant Identity[x] evaluations and makes
 * Gather[l] === GatherBy[l, Identity] structural rather than coincidental.
 * ====================================================================== */
/* Gather's equivalence is SameQ, which treats approximate numbers within
 * Internal`$SameQTolerance as the same (Gather[{0.1 + 0.2, 0.3}] is one group,
 * audit Gather#2); the hash grouping is exact (a tolerance that is not
 * transitive cannot be hashed), so the exact groups whose keys are SameQ are
 * joined afterwards by sameq_merge_classes.  Rewrites order/start/gcnt (and
 * keys, freeing the merged-away ones) in place for the *ngp -> nc groups; each
 * merged group keeps its elements in input order and its first group's
 * position. */
typedef struct { LLSeq* lv; Expr** keys; const size_t* order; const size_t* start; } GatherKeyCtx;

static const Expr* gather_key_at(void* c, size_t g) {
    GatherKeyCtx* x = c;
    return x->keys ? x->keys[g] : llq_peek(x->lv, x->order[x->start[g]]);
}

static int gather_idx_cmp(const void* a, const void* b) {
    size_t x = *(const size_t*)a, y = *(const size_t*)b;
    return (x > y) - (x < y);
}

static void gather_merge_sameq(LLSeq* lv, Expr** keys, size_t* order, size_t* start,
                               size_t* gcnt, size_t* ngp) {
    size_t ng = *ngp;
    size_t* cls = malloc(sizeof(size_t) * ng);
    if (!cls) return;
    GatherKeyCtx ctx = { lv, keys, order, start };
    size_t nc = sameq_merge_classes(gather_key_at, &ctx, ng, cls);
    if (nc == ng) { free(cls); return; }
    size_t n = 0;
    for (size_t g = 0; g < ng; g++) n += gcnt[g];
    size_t* ccnt = calloc(nc, sizeof(size_t));
    size_t* cst = malloc(sizeof(size_t) * nc);
    size_t* fill = calloc(nc, sizeof(size_t));
    size_t* norder = malloc(sizeof(size_t) * (n ? n : 1));
    if (!ccnt || !cst || !fill || !norder) {
        free(ccnt); free(cst); free(fill); free(norder); free(cls); return;
    }
    for (size_t g = 0; g < ng; g++) ccnt[cls[g]] += gcnt[g];
    for (size_t c = 0, at = 0; c < nc; c++) { cst[c] = at; at += ccnt[c]; }
    for (size_t g = 0; g < ng; g++) {
        size_t c = cls[g];
        memcpy(norder + cst[c] + fill[c], order + start[g], gcnt[g] * sizeof(size_t));
        fill[c] += gcnt[g];
    }
    for (size_t c = 0; c < nc; c++)
        qsort(norder + cst[c], ccnt[c], sizeof(size_t), gather_idx_cmp);
    memcpy(order, norder, n * sizeof(size_t));
    /* keys: class c keeps the key of its first group (cls[g] <= g, so the
     * compaction never overwrites a key still to be read) */
    if (keys) {
        size_t next = 0;
        for (size_t g = 0; g < ng; g++) {
            if (cls[g] == next) { keys[next] = keys[g]; next++; }
            else expr_free(keys[g]);
        }
    }
    for (size_t c = 0; c < nc; c++) { start[c] = cst[c]; gcnt[c] = ccnt[c]; }
    *ngp = nc;
    free(ccnt); free(cst); free(fill); free(norder); free(cls);
}

Expr* assoc_gather_core(Expr* list, Expr* f) {
    /* GatherBy[assoc, f] gathers the entries by f[value] into sub-associations
     * (keys preserved), returned as a list in first-appearance order -- like
     * GroupBy[assoc, f] but without the outer group keys. */
    bool assoc_in = is_association(list);
    if (!head_is(list, SYM_List) && !assoc_in && list->type != EXPR_LINKEDLIST) return NULL;
    /* A LinkedList gathers from a snapshot of its slots into a LinkedList of
     * LinkedList groups. */
    LLSeq lv;
    llq_open(list, &lv);
    bool linked = llq_linked(&lv);
    size_t n = lv.n;

    (void)n;
    Expr** keys; size_t *order, *start, *gcnt;
    size_t ng = group_indices(&lv, assoc_in, f, &keys, &order, &start, &gcnt);
    if (ng > 1 && !assoc_in) gather_merge_sameq(&lv, keys, order, start, gcnt, &ng);

    /* the groups are returned bare; keys are dropped */
    Expr** outer = malloc(sizeof(Expr*) * (ng ? ng : 1));
    for (size_t g = 0; g < ng; g++) {
        outer[g] = llq_emit(&lv, order + start[g], gcnt[g]);
        if (keys) expr_free(keys[g]);
    }
    Expr* result = ll_seq_of(linked, outer, ng);
    free(outer); free(keys); free(order); free(start); free(gcnt);
    llq_close(&lv);
    return result;
}

/* GatherBy[list, {f1, f2, ...}]: gather by f1, then each group by f2, ...,
 * a nested list of groups (audit GatherBy#1: the list {f1, f2} was used as
 * the key function itself, {f1, f2}[x] distinct for every x). Each group --
 * a List, LinkedList or association -- is regathered by the rest. */
static Expr* gatherby_nested(Expr* list, Expr* const* fs, size_t nf) {
    Expr* groups = assoc_gather_core(list, fs[0]);
    if (!groups || nf == 1) return groups;
    int64_t m = ll_seq_length(groups);
    if (m < 0) return groups;
    Expr** out = malloc(sizeof(Expr*) * (size_t)(m ? m : 1));
    if (!out) { expr_free(groups); return NULL; }
    for (int64_t i = 0; i < m; i++) {
        Expr* g = ll_seq_element(groups, i);
        out[i] = gatherby_nested(g, fs + 1, nf - 1);
        expr_free(g);
        if (!out[i]) {
            for (int64_t k = 0; k < i; k++) expr_free(out[k]);
            free(out);
            expr_free(groups);
            return NULL;
        }
    }
    Expr* r = ll_seq_like(groups, out, (size_t)m);
    free(out);
    expr_free(groups);
    return r;
}

Expr* builtin_gatherby(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* f = res->data.function.args[1];
    if (head_is(f, SYM_List) && f->data.function.arg_count > 0)
        return gatherby_nested(res->data.function.args[0], f->data.function.args,
                               f->data.function.arg_count);
    return assoc_gather_core(res->data.function.args[0], f);
}

/* ======================================================================
 * Merge[{assoc1, assoc2, ...}, f] — combine associations, applying f to the
 * List of values collected for each key (in first-seen key order).
 * ====================================================================== */
Expr* builtin_merge(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* col = res->data.function.args[0];
    Expr* f   = res->data.function.args[1];
    if (!head_is(col, SYM_List)) {
        /* Merge also accepts an association *of* associations — merge its
         * values. Delegate to the list form via Merge[Values[col], f]. */
        if (is_association(col)) {
            Expr* vals = assoc_values_list(col);
            Expr* margs[2] = { vals, expr_copy(f) };
            Expr* call = expr_new_function(expr_new_symbol(SYM_Merge), margs, 2);
            Expr* r = eval_callback(call);
            expr_free(call);
            return r;
        }
        return NULL;
    }

    /* Upper bound on distinct keys = total rules across all associations. */
    size_t total = 0;
    for (size_t i = 0; i < col->data.function.arg_count; i++) {
        Expr* a = col->data.function.args[i];
        if (!is_association(a)) return NULL;
        total += a->data.function.arg_count;
    }

    KeyIndex ki;
    if (!ki_init(&ki, total)) return NULL;
    Expr**  keys  = malloc(sizeof(Expr*)  * (total ? total : 1)); /* borrowed */
    Expr*** vals  = malloc(sizeof(Expr**) * (total ? total : 1)); /* owned copies */
    size_t* vcap  = malloc(sizeof(size_t) * (total ? total : 1));
    size_t* vcnt  = malloc(sizeof(size_t) * (total ? total : 1));
    size_t ndistinct = 0;

    for (size_t i = 0; i < col->data.function.arg_count; i++) {
        Expr* a = col->data.function.args[i];
        for (size_t j = 0; j < a->data.function.arg_count; j++) {
            Expr* r = a->data.function.args[j];
            Expr* k = rule_key(r);
            size_t slot, idx = ki_lookup(&ki, keys, k, &slot);
            if (idx == SIZE_MAX) {
                keys[ndistinct] = k;
                vcap[ndistinct] = 4;
                vcnt[ndistinct] = 0;
                vals[ndistinct] = malloc(sizeof(Expr*) * vcap[ndistinct]);
                ki_insert(&ki, slot, ndistinct);
                idx = ndistinct;
                ndistinct++;
            }
            if (vcnt[idx] == vcap[idx]) {
                vcap[idx] *= 2;
                vals[idx] = realloc(vals[idx], sizeof(Expr*) * vcap[idx]);
            }
            vals[idx][vcnt[idx]++] = expr_copy(rule_val(r));
        }
    }

    Expr** rules = malloc(sizeof(Expr*) * (ndistinct ? ndistinct : 1));
    for (size_t i = 0; i < ndistinct; i++) {
        Expr* vlist = make_list(vals[i], vcnt[i]);
        Expr* fargs[1] = { vlist };
        Expr* fapp = expr_new_function(expr_copy(f), fargs, 1); /* f[{v...}] */
        rules[i] = make_rule(expr_copy(keys[i]), fapp);
        free(vals[i]);
    }
    Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association),rules, ndistinct);
    free(rules); free(keys); free(vals); free(vcap); free(vcnt); ki_free(&ki);
    return assoc;
}

/* ======================================================================
 * AssociateTo[symbol, key->val | {rules}] — HoldFirst in-place update.
 * Mirrors AppendTo: read the symbol's current association, produce the
 * updated one, and assign it back.
 * ====================================================================== */
/* In-place single-rule upsert on an EXCLUSIVELY OWNED association (the caller
 * has proved refcount ownership).  An existing key keeps its position and gets
 * the new rule; a new key is appended and registered in the key index.  This is
 * what makes an AssociateTo / a[k]=v loop O(1) amortised per update instead of
 * rebuilding the whole node (O(n)) each time.  Returns false -- leaving the
 * association untouched -- when it is not a canonical indexable association. */
bool assoc_upsert_inplace(Expr* assoc, Expr* rule) {
    if (!is_association(assoc) || !is_rule2(rule)) return false;
    size_t n = assoc->data.function.arg_count;
    AssocIndex* idx = assoc->data.function.index;
    if (!idx && n > 0) {
        idx = assoc_index_build(assoc->data.function.args, n);
        if (!idx) return false;                 /* non-canonical: scan path */
        assoc->data.function.index = idx;
    }
    int64_t e = (n > 0) ? assoc_index_lookup(idx, assoc->data.function.args, rule_key(rule)) : -1;
    if (e >= 0) {
        Expr* old = assoc->data.function.args[e];
        /* Keep the entry's Rule/RuleDelayed head unless identical; a mismatch
         * takes the general (rebuilding) path, which owns that policy. */
        if (old->data.function.head != rule->data.function.head &&
            !expr_eq(old->data.function.head, rule->data.function.head)) return false;
        assoc->data.function.args[e] = expr_copy(rule);
        expr_free(old);
    } else {
        Expr** na = realloc(assoc->data.function.args, sizeof(Expr*) * (n + 1));
        if (!na) return false;
        assoc->data.function.args = na;
        na[n] = expr_copy(rule);
        assoc->data.function.arg_count = n + 1;
        assoc->data.function.index = assoc_index_append(idx, na, n + 1);
    }
    /* The node's structure changed: drop every cached derivation of it. */
    expr_invalidate_hash(assoc);
    return true;
}

/* Fast path shared by AssociateTo and AppendTo: a single rule onto an
 * association the variable owns exclusively.  `current` is the caller's
 * reference (from evaluate(sym)); the symbol's OwnValue holds the other.  If
 * that is exactly the node we were handed and nobody else holds it (refcount 2:
 * OwnValue + caller), mutating it in place is unobservable, so the O(n) rebuild
 * is skipped.  Any additional holder (a saved Block value, a second variable, an
 * enclosing expression) raises the count and the caller takes its copying path,
 * preserving value semantics.  `append_new_only`: AppendTo semantics move an
 * existing key to the END, which is not an in-place operation, so that case
 * declines when the key is present (AssociateTo keeps the position instead).
 * Returns true if `current` was updated in place (caller returns `current`). */
bool assoc_try_inplace_update(Expr* sym, Expr* current, Expr* rule, bool append_new_only) {
    if (!is_rule2(rule) || !symtab_value_exclusively_owned(sym, current)) return false;
    if (append_new_only && current->data.function.arg_count > 0 &&
        assoc_lookup_value(current, rule_key(rule))) return false;
    uint64_t old_stamp = current->last_evaluated_at;
    if (!assoc_upsert_inplace(current, rule)) return false;
    /* Cached evaluations that read `sym` must not survive the change. */
    eval_clock_bump_binding(symtab_get_def(sym->data.symbol.name));
    /* The mutated node is still a fixed point: its entries were already
     * evaluated and `rule` is an evaluated argument.  Re-stamp it (leaving it at
     * 0 would make the next evaluate(sym) re-walk all n entries, i.e. quadratic
     * again).  The GROUND (bit 63) and INERT (bit 62) flags let the stamp survive
     * iterator churn; they stay valid only if the new rule is made of atoms, so a
     * symbolic or compound rule drops them and gets the exact-clock stamp alone. */
    uint64_t flags = old_stamp & ((UINT64_C(1) << 63) | (UINT64_C(1) << 62));
    const Expr* k = rule_key(rule); const Expr* v = rule_val(rule);
    bool atoms = (k->type == EXPR_INTEGER || k->type == EXPR_REAL || k->type == EXPR_STRING) &&
                 (v->type == EXPR_INTEGER || v->type == EXPR_REAL || v->type == EXPR_STRING);
    current->last_evaluated_at = eval_clock_get() | (atoms ? flags : 0);
    return true;
}

Expr* builtin_associate_to(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* sym = res->data.function.args[0];
    Expr* kv  = res->data.function.args[1];
    if (sym->type != EXPR_SYMBOL) return NULL;
    /* A symbol with no value is no variable to update: ::rvalue (audit
     * AssociateTo#2). */
    if (!symtab_get_own_values(sym->data.symbol.name)) {
        mth_message("AssociateTo", "rvalue", "%s is not a variable with a value, so its value "
                    "cannot be changed.", sym->data.symbol.name);
        return NULL;
    }

    Expr* current = evaluate(sym);
    if (!current || !is_association(current)) { if (current) expr_free(current); return NULL; }

    /* An association of new entries merges like the List of its rules
     * (AssociateTo[a, <|"y" -> 2|>]; audit AssociateTo#1). */
    bool several = head_is(kv, SYM_List) || is_association(kv);
    if (!several && assoc_try_inplace_update(sym, current, kv, false))
        return current;

    /* Gather current rules plus the new one(s), then re-canonicalise. */
    size_t base = current->data.function.arg_count;
    size_t extra = several ? kv->data.function.arg_count : 1;
    Expr** all = malloc(sizeof(Expr*) * (base + extra));
    size_t n = 0;
    for (size_t i = 0; i < base; i++) all[n++] = current->data.function.args[i];
    if (several) {
        for (size_t i = 0; i < extra; i++) {
            if (!is_rule2(kv->data.function.args[i])) { free(all); expr_free(current); return NULL; }
            all[n++] = kv->data.function.args[i];
        }
    } else {
        if (!is_rule2(kv)) { free(all); expr_free(current); return NULL; }
        all[n++] = kv;
    }

    Expr* updated = assoc_from_rules(all, n);
    free(all);
    expr_free(current);

    /* Assign back to the symbol (HoldFirst guarantees `sym` is the symbol). */
    symtab_add_own_value(sym->data.symbol.name, sym, updated);
    return updated;
}

/* ======================================================================
 * KeyDropFrom[symbol, key | {keys}] -- HoldFirst in-place removal, the
 * mutating twin of KeyDrop (as AssociateTo is of Append).  Also the engine of
 * `s[key] =.` on a symbol holding an association (core.c's Unset).
 * ====================================================================== */

/* Drop `keys` (one key or a List of keys, as KeyDrop takes them) from the
 * association held by the symbol `sym`, assign the result back and return a
 * fresh copy of it; `head` names the caller in messages.  NULL (no message)
 * when `sym` holds no association; ::rvalue when it holds no value at all. */
Expr* assoc_drop_keys_from_symbol(const char* head, Expr* sym, const Expr* keys) {
    if (sym->type != EXPR_SYMBOL) return NULL;
    if (!symtab_get_own_values(sym->data.symbol.name)) {
        mth_message(head, "rvalue", "%s is not a variable with a value, so its value "
                    "cannot be changed.", sym->data.symbol.name);
        return NULL;
    }
    Expr* current = evaluate(sym);
    if (!current || !is_association(current)) { if (current) expr_free(current); return NULL; }
    Expr* a2[2] = { current, expr_copy((Expr*)keys) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_KeyDrop), a2, 2);
    Expr* updated = eval_callback(call);
    expr_free(call);
    if (!updated || !is_association(updated)) { if (updated) expr_free(updated); return NULL; }
    symtab_add_own_value(sym->data.symbol.name, sym, updated);   /* copies */
    return updated;
}

Expr* builtin_key_drop_from(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    return assoc_drop_keys_from_symbol("KeyDropFrom", res->data.function.args[0],
                                       res->data.function.args[1]);
}

/* Apply f to a single argument and evaluate: evaluate(f[arg]). Owns result. */
static Expr* apply1(Expr* f, const Expr* arg) {
    Expr* a = expr_copy((Expr*)arg);
    Expr* call = expr_new_function(expr_copy(f), &a, 1);
    Expr* r = eval_callback(call);
    expr_free(call);
    return r;
}

/* ======================================================================
 * Map / Select threading over association values (Wolfram semantics):
 * Map[f, <|k -> v|>]     -> <|k -> f[v]|>   (keys preserved)
 * Select[<|k -> v|>, p]  -> the entries where p[v] is True.
 * ====================================================================== */
Expr* assoc_map_values(Expr* f, const Expr* assoc) {
    size_t n = assoc->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* r = assoc->data.function.args[i];
        /* is_association() only checks the head, and builtin_association leaves
         * a malformed Association[a, b] intact, so an entry is not guaranteed
         * to be a rule. Reading args[0]/args[1] of a symbol type-puns its
         * SymbolDef*; pass anything that is not a rule through untouched. */
        if (!is_rule2(r)) { out[i] = expr_copy(r); continue; }
        Expr* fv_arg = expr_copy(rule_val(r));
        Expr* fv = expr_new_function(expr_copy(f), &fv_arg, 1); /* f[v], evaluated later */
        out[i] = make_rule(expr_copy(rule_key(r)), fv);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),out, n);
    free(out);
    return result;
}

Expr* assoc_select_values(Expr* pred, const Expr* assoc, int64_t max) {
    size_t n = assoc->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nout = 0;
    for (size_t i = 0; i < n; i++) {
        if (max >= 0 && (int64_t)nout >= max) break;
        Expr* r = assoc->data.function.args[i];
        Expr* verdict = apply1(pred, rule_val(r));
        if (verdict->type == EXPR_SYMBOL && verdict->data.symbol.name == SYM_True)
            out[nout++] = expr_copy(r);
        expr_free(verdict);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),out, nout);
    free(out);
    return result;
}

/* ======================================================================
 * Aggregation over values: Total / Min / Max / Mean / ... act on the values
 * of an association. assoc_apply_over_values rewrites head[assoc, rest] as
 * head[Values[assoc], rest] and re-evaluates, reusing the existing builtin.
 * ====================================================================== */
Expr* assoc_values_list(const Expr* assoc) {
    size_t n = assoc->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++)
        out[i] = expr_copy(rule_val(assoc->data.function.args[i]));
    Expr* list = make_list(out, n);
    free(out);
    return list;
}

Expr* assoc_apply_over_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    if (!is_association(res->data.function.args[0])) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * argc);
    args[0] = assoc_values_list(res->data.function.args[0]);
    for (size_t i = 1; i < argc; i++) args[i] = expr_copy(res->data.function.args[i]);
    Expr* call = expr_new_function(expr_copy(res->data.function.head), args, argc);
    free(args);
    Expr* r = eval_callback(call);
    expr_free(call);
    return r;
}

/* Re-pair the elements of a values List with the *trailing* keys of assoc,
 * producing an association: length n_result aligns with the last n_result keys,
 * so a windowed transform that dropped leading values drops the leading keys.
 * Returns NULL when `values` is not a List or is longer than assoc. */
Expr* assoc_rekey_from_list(const Expr* assoc, const Expr* values) {
    if (!head_is(values, SYM_List)) return NULL;
    size_t na   = assoc->data.function.arg_count;
    size_t nres = values->data.function.arg_count;
    if (nres > na) return NULL;
    size_t offset = na - nres;                     /* leading keys dropped, if any */
    Expr** entries = malloc(sizeof(Expr*) * (nres ? nres : 1));
    for (size_t i = 0; i < nres; i++) {
        Expr* key = rule_key(assoc->data.function.args[offset + i]);
        Expr* rargs[2] = { expr_copy(key), expr_copy(values->data.function.args[i]) };
        entries[i] = expr_new_function(expr_new_symbol(SYM_Rule), rargs, 2);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),entries, nres);
    free(entries);
    return result;
}

/* Like assoc_apply_over_values, but for windowed value transforms whose result
 * is a List that stays parallel to the association's entries (Accumulate keeps
 * every entry; Differences drops the leading one). Returns NULL (leave to the
 * caller) when the first argument is not an association or the transform did
 * not yield a same-or-shorter List. */
Expr* assoc_rekey_over_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    Expr* assoc = res->data.function.args[0];
    if (!is_association(assoc)) return NULL;

    Expr* out = assoc_apply_over_values(res);      /* head[Values[assoc], ...] */
    if (!out) return NULL;
    Expr* result = assoc_rekey_from_list(assoc, out);
    expr_free(out);
    return result;                                 /* NULL if out was not a valid List */
}

/* ======================================================================
 * Sort[assoc] — reorder entries by their values in canonical order.
 * ====================================================================== */
/* A rule paired with its original position, so ties can be broken by position
 * — giving a stable sort by value (Sort[assoc] preserves input order for
 * equal values, matching Wolfram). */
typedef struct { Expr* rule; size_t idx; } RuleWithIndex;

static int rule_value_stable_cmp(const void* a, const void* b) {
    const RuleWithIndex* ra = (const RuleWithIndex*)a;
    const RuleWithIndex* rb = (const RuleWithIndex*)b;
    int c = expr_compare(rule_val(ra->rule), rule_val(rb->rule));
    if (c != 0) return c;
    return (ra->idx < rb->idx) ? -1 : (ra->idx > rb->idx ? 1 : 0);
}

Expr* assoc_sort_by_value(const Expr* assoc) {
    size_t n = assoc->data.function.arg_count;
    RuleWithIndex* pairs = malloc(sizeof(RuleWithIndex) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) { pairs[i].rule = assoc->data.function.args[i]; pairs[i].idx = i; }
    qsort(pairs, n, sizeof(RuleWithIndex), rule_value_stable_cmp);
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) out[i] = expr_copy(pairs[i].rule);
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),out, n);
    free(out); free(pairs);
    return result;
}

/* DeleteCases[assoc, patt] — drop entries whose VALUE matches patt, testing each
 * value with MatchQ[value, patt]. */
Expr* assoc_delete_cases(const Expr* assoc, Expr* pattern) {
    size_t n = assoc->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nout = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* r = assoc->data.function.args[i];
        Expr* mq_args[2] = { expr_copy(rule_val(r)), expr_copy(pattern) };
        Expr* mq = expr_new_function(expr_new_symbol(SYM_MatchQ), mq_args, 2);
        Expr* verdict = evaluate(mq);
        expr_free(mq);
        bool matches = (verdict->type == EXPR_SYMBOL && verdict->data.symbol.name == SYM_True);
        expr_free(verdict);
        if (!matches) out[nout++] = expr_copy(r);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),out, nout);
    free(out);
    return result;
}

/* DeleteDuplicates[assoc]: keep the first entry for each distinct value.
 * The seen values are indexed in a transient hash table so the whole scan is
 * O(n) rather than the O(n^2) of comparing every value against every kept one. */
Expr* assoc_delete_duplicate_values(const Expr* assoc) {
    size_t n = assoc->data.function.arg_count;
    KeyIndex ki;
    if (!ki_init(&ki, n)) return NULL;
    Expr** seen = malloc(sizeof(Expr*) * (n ? n : 1)); /* borrowed distinct values */
    size_t nseen = 0;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));  /* kept rule copies */
    size_t nout = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* r = assoc->data.function.args[i];
        if (!is_rule2(r)) { out[nout++] = expr_copy(r); continue; }
        Expr* v = rule_val(r);
        size_t slot, idx = ki_lookup(&ki, seen, v, &slot);
        if (idx == SIZE_MAX) {          /* first time we see this value: keep it */
            seen[nseen] = v;
            ki_insert(&ki, slot, nseen);
            nseen++;
            out[nout++] = expr_copy(r);
        }
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),out, nout);
    free(out);
    free(seen);
    ki_free(&ki);
    return result;
}

/* ======================================================================
 * KeySort[assoc] / KeySortBy[assoc, f] — order entries by key (or by f[key]).
 * ====================================================================== */
static int rule_key_cmp(const void* a, const void* b) {
    const Expr* ra = *(const Expr* const*)a;
    const Expr* rb = *(const Expr* const*)b;
    return expr_compare(rule_key(ra), rule_key(rb));
}

/* KeySort[assoc, p]: order the entries by their keys under the ordering
 * function p, exactly as Sort[keys, p] would (Ordering shares Sort's merge
 * sort, so ties and non-boolean p behave identically). */
static Expr* keysort_with_p(const Expr* assoc, Expr* p) {
    size_t n = assoc->data.function.arg_count;
    Expr** keys = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        if (!is_rule2(assoc->data.function.args[i])) {
            for (size_t k = 0; k < i; k++) expr_free(keys[k]);
            free(keys);
            return NULL;
        }
        keys[i] = expr_copy(rule_key(assoc->data.function.args[i]));
    }
    Expr* ord_args[3] = { make_list(keys, n), expr_new_symbol(SYM_All), expr_copy(p) };
    free(keys);
    Expr* call = expr_new_function(expr_new_symbol(SYM_Ordering), ord_args, 3);
    Expr* perm = eval_callback(call);
    expr_free(call);

    /* Read the permutation as a sequence: Ordering hands back a PACKED list
     * once it is long enough, which is not a List-headed call -- every
     * association of 4 or more keys stayed unevaluated (audit KeySort#1). */
    Expr* result = NULL;
    if (ll_seq_length(perm) == (int64_t)n) {
        Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
        size_t k = 0;
        for (; k < n; k++) {
            Expr* pk = ll_seq_element(perm, (int64_t)k);
            bool ok = pk->type == EXPR_INTEGER && pk->data.integer >= 1 && pk->data.integer <= (int64_t)n;
            int64_t at = ok ? pk->data.integer : 0;
            expr_free(pk);
            if (!ok) break;
            out[k] = expr_copy(assoc->data.function.args[at - 1]);
        }
        if (k == n) result = expr_new_function(expr_new_symbol(SYM_Association), out, n);
        else for (size_t q = 0; q < k; q++) expr_free(out[q]);
        free(out);
    }
    expr_free(perm);
    return result;
}

Expr* builtin_keysort(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 2) return NULL;
    Expr* assoc = res->data.function.args[0];
    if (!is_association(assoc)) return NULL;
    if (argc == 2) return keysort_with_p(assoc, res->data.function.args[1]);
    size_t n = assoc->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) out[i] = expr_copy(assoc->data.function.args[i]);
    qsort(out, n, sizeof(Expr*), rule_key_cmp);   /* keys are distinct: total order */
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),out, n);
    free(out);
    return result;
}

Expr* builtin_keysortby(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* assoc = res->data.function.args[0];
    Expr* f     = res->data.function.args[1];
    if (!is_association(assoc)) return NULL;
    size_t n = assoc->data.function.arg_count;

    Expr** out  = malloc(sizeof(Expr*) * (n ? n : 1));
    Expr** fkey = malloc(sizeof(Expr*) * (n ? n : 1)); /* f[key], owned */
    for (size_t i = 0; i < n; i++) {
        out[i]  = expr_copy(assoc->data.function.args[i]);
        fkey[i] = apply1(f, rule_key(assoc->data.function.args[i]));
    }
    /* Stable insertion sort keyed by fkey (ties keep association order). */
    for (size_t i = 1; i < n; i++) {
        Expr* ro = out[i]; Expr* fo = fkey[i];
        size_t j = i;
        while (j > 0 && expr_compare(fkey[j - 1], fo) > 0) {
            out[j] = out[j - 1]; fkey[j] = fkey[j - 1]; j--;
        }
        out[j] = ro; fkey[j] = fo;
    }
    for (size_t i = 0; i < n; i++) expr_free(fkey[i]);
    free(fkey);
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),out, n);
    free(out);
    return result;
}

/* ======================================================================
 * KeyMap[f, assoc] — apply f to each key (values kept); re-canonicalise since
 * f may map distinct keys together.
 * ====================================================================== */
Expr* builtin_keymap(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* f     = res->data.function.args[0];
    Expr* assoc = res->data.function.args[1];
    if (!is_association(assoc)) return NULL;
    size_t n = assoc->data.function.arg_count;
    Expr** rules = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* r = assoc->data.function.args[i];
        Expr* newkey = apply1(f, rule_key(r));
        rules[i] = assoc_entry_with_key(r, newkey);   /* a RuleDelayed stays delayed (audit KeyMap#1) */
    }
    Expr* result = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    free(rules);
    return result;
}

/* ======================================================================
 * KeySelect[assoc, pred] — keep entries whose key satisfies pred.
 * ====================================================================== */
Expr* builtin_keyselect(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* assoc = res->data.function.args[0];
    Expr* pred  = res->data.function.args[1];
    if (!is_association(assoc)) return NULL;
    size_t n = assoc->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nout = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* r = assoc->data.function.args[i];
        Expr* verdict = apply1(pred, rule_key(r));
        if (verdict->type == EXPR_SYMBOL && verdict->data.symbol.name == SYM_True)
            out[nout++] = expr_copy(r);
        expr_free(verdict);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_Association),out, nout);
    free(out);
    return result;
}

/* ======================================================================
 * CountsBy[list, f] — <|f[x] -> count of elements with that f-value|>.
 * ====================================================================== */
Expr* builtin_countsby(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* list = res->data.function.args[0];
    Expr* f    = res->data.function.args[1];
    /* CountsBy over an association tallies its values by f. */
    if (is_association(list)) { Expr* r = assoc_apply_over_values(res); if (r) return r; }
    if (!head_is(list, SYM_List) && list->type != EXPR_LINKEDLIST) return NULL;
    LLSeq lv;                                  /* a LinkedList: a snapshot of its slots */
    llq_open(list, &lv);
    size_t n = lv.n;

    KeyIndex ki;
    if (!ki_init(&ki, n)) { llq_close(&lv); return NULL; }
    Expr** keys  = malloc(sizeof(Expr*) * (n ? n : 1)); /* owned f-values */
    int64_t* cnt = malloc(sizeof(int64_t) * (n ? n : 1));
    size_t nd = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* key = apply1(f, llq_peek(&lv, i));
        size_t slot, idx = ki_lookup(&ki, keys, key, &slot);
        if (idx == SIZE_MAX) { keys[nd] = key; cnt[nd] = 1; ki_insert(&ki, slot, nd); nd++; }
        else { cnt[idx]++; expr_free(key); }
    }
    Expr** rules = malloc(sizeof(Expr*) * (nd ? nd : 1));
    for (size_t i = 0; i < nd; i++) rules[i] = make_rule(keys[i], expr_new_integer(cnt[i]));
    Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association),rules, nd);
    free(rules); free(keys); free(cnt); ki_free(&ki);
    llq_close(&lv);
    return assoc;
}

/* ======================================================================
 * PositionIndex[list] — <|value -> {1-based positions}|>. Hash-indexed, O(n).
 * ====================================================================== */
Expr* builtin_positionindex(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    Expr* list = res->data.function.args[0];
    if (!head_is(list, SYM_List) && list->type != EXPR_LINKEDLIST) return NULL;
    LLSeq lv;                       /* a LinkedList: read from its slots on demand */
    llq_open(list, &lv);

    Expr** keys; size_t *order, *start, *gcnt;
    size_t nd = group_indices(&lv, false, NULL, &keys, &order, &start, &gcnt);
    Expr** rules = malloc(sizeof(Expr*) * (nd ? nd : 1));
    for (size_t g = 0; g < nd; g++) {
        Expr** pos = malloc(sizeof(Expr*) * (gcnt[g] ? gcnt[g] : 1));  /* the positions: a List */
        for (size_t t = 0; t < gcnt[g]; t++) pos[t] = expr_new_integer((int64_t)order[start[g] + t] + 1);
        Expr* plist = make_list(pos, gcnt[g]);
        free(pos);
        rules[g] = make_rule(expr_copy(llq_peek(&lv, order[start[g]])), plist);
    }
    Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association),rules, nd);
    free(rules); free(order); free(start); free(gcnt);
    llq_close(&lv);
    return assoc;
}

/* ======================================================================
 * AssociationMap[f, {k1, ...}] — <|k1 -> f[k1], ...|>.
 * ====================================================================== */
Expr* builtin_associationmap(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* f    = res->data.function.args[0];
    Expr* keys = res->data.function.args[1];
    if (!head_is(keys, SYM_List) && keys->type != EXPR_LINKEDLIST) return NULL;
    LLSeq kv;                                  /* a LinkedList: read from its slots */
    llq_open(keys, &kv);
    size_t n = kv.n;
    Expr** rules = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* k = llq_peek(&kv, i);
        Expr* karg = expr_copy(k);
        Expr* fv = expr_new_function(expr_copy(f), &karg, 1); /* f[k], evaluated later */
        rules[i] = make_rule(expr_copy(k), fv);
    }
    Expr* assoc = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    free(rules);
    llq_close(&kv);
    return assoc;
}

/* ======================================================================
 * Registration.
 * ====================================================================== */
void assoc_init(void) {
    symtab_add_builtin("Association", builtin_association);
    symtab_get_def("Association")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Association",
        "Association[key1 -> val1, key2 -> val2, ...]  (also written <|...|>)\n"
        "\tRepresents an association mapping keys to values with unique,\n"
        "\tinsertion-ordered keys (last value wins on duplicates).\n"
        "\tArguments may be rules, lists of rules, or other associations.");

    symtab_add_builtin("AssociationQ", builtin_associationq);
    symtab_get_def("AssociationQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AssociationQ",
        "AssociationQ[expr]\n\tGives True if expr is a valid Association (every entry a "
        "Rule or RuleDelayed), else False.");

    symtab_add_builtin("Keys", builtin_keys);
    symtab_get_def("Keys")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Keys",
        "Keys[assoc]\n\tGives a list of the keys of an association (or rules).");

    symtab_add_builtin("Values", builtin_values);
    symtab_get_def("Values")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Values",
        "Values[assoc]\n\tGives a list of the values of an association (or rules).");

    symtab_add_builtin("Lookup", builtin_lookup);
    symtab_get_def("Lookup")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Lookup",
        "Lookup[assoc, key]\n\tGives the value for key, or Missing[\"KeyAbsent\", key].\n"
        "Lookup[assoc, key, default]\n\tUses default when key is absent (HoldAll: default is\n"
        "\tevaluated only on a miss).\n"
        "Lookup[assoc, {k1, k2, ...}]\n\tLooks up several keys at once (O(n+m)).");

    symtab_add_builtin("KeyExistsQ", builtin_keyexistsq);
    symtab_get_def("KeyExistsQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyExistsQ",
        "KeyExistsQ[assoc, key]\n\tGives True if key is present in assoc, else False.");

    symtab_add_builtin("KeyMemberQ", builtin_keymemberq);
    symtab_get_def("KeyMemberQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyMemberQ",
        "KeyMemberQ[assoc, patt]\n\tGives True if some key of assoc matches the pattern patt\n"
        "\t(a literal key is an O(1) probe), else False.");

    symtab_add_builtin("KeyFreeQ", builtin_keyfreeq);
    symtab_get_def("KeyFreeQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyFreeQ",
        "KeyFreeQ[assoc, patt]\n\tGives True if no key of assoc matches the pattern patt\n"
        "\t(the complement of KeyMemberQ), else False.");

    symtab_add_builtin("KeyDrop", builtin_keydrop);
    symtab_get_def("KeyDrop")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyDrop",
        "KeyDrop[assoc, key]  |  KeyDrop[assoc, {k1, ...}]\n"
        "\tGives assoc with the specified keys removed (order preserved).");

    symtab_add_builtin("KeyTake", builtin_keytake);
    symtab_get_def("KeyTake")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyTake",
        "KeyTake[assoc, {k1, ...}]\n"
        "\tGives the association of only the specified keys, in the requested order.");

    symtab_add_builtin("KeyUnion", builtin_keyunion);
    symtab_get_def("KeyUnion")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyUnion",
        "KeyUnion[{assoc1, assoc2, ...}]\n"
        "\tGives the list of associations padded to the union of all their keys;\n"
        "\ta key absent from an association is filled with Missing[\"KeyAbsent\", key].");

    symtab_add_builtin("KeyValueMap", builtin_keyvaluemap);
    symtab_get_def("KeyValueMap")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyValueMap",
        "KeyValueMap[f, assoc]\n\tGives {f[k1, v1], f[k2, v2], ...}.");

    symtab_add_builtin("AssociationThread", builtin_associationthread);
    symtab_get_def("AssociationThread")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AssociationThread",
        "AssociationThread[{k...}, {v...}]  |  AssociationThread[keys -> values]\n"
        "\tBuilds <|k1 -> v1, ...|> from parallel key and value lists;\n"
        "\ta non-list value is given to every key.");

    symtab_add_builtin("Counts", builtin_counts);
    symtab_get_def("Counts")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Counts",
        "Counts[list]\n\tGives <|element -> count, ...|> tallying each distinct\n"
        "\telement. Hash-indexed: one O(n) pass.");

    symtab_add_builtin("GroupBy", builtin_groupby);
    symtab_get_def("GroupBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("GroupBy",
        "GroupBy[list, f]\n\tGroups the elements of list by the value of f[element],\n"
        "\tgiving <|f[x] -> {matching elements}, ...|>.\n"
        "GroupBy[list, f, g]\n\tApplies the reducer g to each group, giving\n"
        "\t<|f[x] -> g[{matching elements}], ...|> (split-apply-combine).");

    symtab_add_builtin("GatherBy", builtin_gatherby);
    symtab_get_def("GatherBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("GatherBy",
        "GatherBy[list, f]\n\tGathers elements with equal f[element] into sublists,\n"
        "\tin first-appearance order: {{group1}, {group2}, ...}.");

    symtab_add_builtin("Merge", builtin_merge);
    symtab_get_def("Merge")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Merge",
        "Merge[{assoc1, assoc2, ...}, f]\n"
        "\tCombines associations, applying f to the list of values collected\n"
        "\tfor each key (e.g. Merge[{...}, Total]).");

    symtab_add_builtin("AssociateTo", builtin_associate_to);
    symtab_get_def("AssociateTo")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_set_docstring("AssociateTo",
        "AssociateTo[s, key -> val]  |  AssociateTo[s, {rules}]\n"
        "\tAdds or updates key-value pairs in the association held by symbol s,\n"
        "\tmodifying s in place.");

    symtab_add_builtin("KeyDropFrom", builtin_key_drop_from);
    symtab_get_def("KeyDropFrom")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_set_docstring("KeyDropFrom",
        "KeyDropFrom[s, key]  |  KeyDropFrom[s, {keys}]\n"
        "\tRemoves the given keys from the association held by symbol s,\n"
        "\tmodifying s in place, and returns the new association.");

    symtab_add_builtin("KeySort", builtin_keysort);
    symtab_get_def("KeySort")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeySort",
        "KeySort[assoc]\n\tSorts an association into canonical key order.\n"
        "KeySort[assoc, p]\n\tSorts the entries by key using the ordering function p.");

    symtab_add_builtin("KeySortBy", builtin_keysortby);
    symtab_get_def("KeySortBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeySortBy",
        "KeySortBy[assoc, f]\n\tSorts an association by f applied to each key (stable).");

    symtab_add_builtin("KeyMap", builtin_keymap);
    symtab_get_def("KeyMap")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeyMap",
        "KeyMap[f, assoc]\n\tApplies f to every key, keeping values (keys that\n"
        "\tcollide collapse with last-value-wins).");

    symtab_add_builtin("KeySelect", builtin_keyselect);
    symtab_get_def("KeySelect")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("KeySelect",
        "KeySelect[assoc, pred]\n\tKeeps the entries whose key satisfies pred.");

    symtab_add_builtin("CountsBy", builtin_countsby);
    symtab_get_def("CountsBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("CountsBy",
        "CountsBy[list, f]\n\tGives <|f[x] -> count, ...|> tallying elements by f[x].");

    symtab_add_builtin("PositionIndex", builtin_positionindex);
    symtab_get_def("PositionIndex")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("PositionIndex",
        "PositionIndex[list]\n\tGives <|value -> {positions}|> mapping each distinct\n"
        "\telement to the list of 1-based positions where it occurs. O(n).");

    symtab_add_builtin("AssociationMap", builtin_associationmap);
    symtab_get_def("AssociationMap")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AssociationMap",
        "AssociationMap[f, {k1, k2, ...}]\n\tGives <|k1 -> f[k1], k2 -> f[k2], ...|>.");
}
