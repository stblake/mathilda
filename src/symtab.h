#ifndef SYMTAB_H
#define SYMTAB_H

#include "expr.h"
#include "eval.h"

// A simple rule in a rewrite system (e.g. pattern -> replacement)
typedef struct Rule {
    Expr* pattern;
    Expr* replacement;
    /* §3.5 DownValue dispatch index. Cheap pre-computed key used by
     * apply_down_values to skip rules whose top-level shape cannot match
     * the input before invoking the matcher.
     *
     *   dispatch_arity  : number of args the pattern's top-level call
     *                     accepts. -1 means "variable arity" because the
     *                     pattern contains a top-level BlankSequence,
     *                     BlankNullSequence, Optional, Repeated,
     *                     RepeatedNull or OptionsPattern. A wildcard arity
     *                     also forces first_arg_head_canon to NULL.
     *   first_arg_head_canon : canonical (interned) head of the first
     *                     argument's pattern -- e.g. "Plus" for
     *                     f[Plus[x_,y_], _], "Integer" for f[5, _], or
     *                     "Integer" for f[Pattern[n, Blank[Integer]], _].
     *                     NULL means the first arg accepts any head, so
     *                     the rule passes the filter unconditionally.
     *
     * Both keys may also be set to wildcard for OwnValues (where dispatch
     * does not apply); the filter then degrades to a no-op. */
    int32_t dispatch_arity;
    const char* first_arg_head_canon;
    /* §3.6 specificity score: a cheap key that rules out most candidates in
     * add_rule's alpha-equivalent-redefinition search.  It does not order
     * the list -- pattern generality does (see pattern_subsumes). */
    int32_t specificity;
    /* Hash of the pattern up to renaming of its pattern variables, so an
     * alpha-equivalent redefinition is found without normalising every
     * stored rule (see add_rule). Computed lazily; 0 = not yet computed. */
    uint64_t alpha_hash;
    /* 1 when the rule was made by a delayed assignment (:=, ^:=, /: :=), 0
     * for an immediate one (=, ^=, /: =). Presentation only: Definition
     * renders it; matching and rewriting never read it. */
    uint8_t delayed;
    /* 1 when the replacement is a Module / With / Block whose body ends (in
     * tail position) in `val /; cond`: the rule is CONDITIONAL -- the guard
     * is tested inside the scope when the rule is tried, and a failing guard
     * falls through to the next rule.  Such a rule is not replaced by a later
     * definition with the same LHS. */
    uint8_t scoped_cond;
    /* The number of outermost Condition wrappers of `pattern` that were
     * hoisted there from the right-hand side of a delayed assignment
     * (lhs := v /; c is stored as lhs /; c :> v, see eval.c
     * hoist_rhs_conditions).  Presentation only: DownValues / Definition
     * render those guards back on the right (HoldPattern[lhs] :> v /; c),
     * so the rule lists as it was written; matching never reads it. */
    uint8_t rhs_conds;
    /* 1 when the replacement mentions Return: applying the rule then
     * evaluates the result and yields v for a top-level Return[v], as the
     * reference returns from a definition (f[x_] := If[x > 0, Return[1], 2]).
     * -1 until first needed: computed when the rule is first applied, so an
     * assignment (x = big) never walks its value for it. */
    int8_t has_return;
    /* Ordering facts about the pattern, fixed at insertion: 1 when it holds
     * no pattern object at all (f[1]; such rules lead the list), and 1 when
     * it names a pattern variable twice (f[x_, x_]; never taken as more
     * general than another pattern). */
    uint8_t literal;
    uint8_t nonlinear;
    /* 1 for a LIBRARY rule: one installed while a kernel module was loading
     * (mathilda_load_module: init.m and every src/internal file it or a lazy
     * loader reads), or made while a library rule's right-hand side was being
     * evaluated (a helper a .m definition defines at run time).  While its
     * right-hand side evaluates, the calls it makes are the library's own,
     * not the user's: they get no option stored by SetOptions (eval.c,
     * g_eval_library).  A user redefinition of the same left-hand side makes
     * the rule a user rule. */
    uint8_t library;
    /* 1 when the pattern is h[x1_, ..., xn_]: n distinct names, each a plain
     * Blank[] -- the commonest definition shape, which apply_down_values_def
     * binds argument by argument without the matcher; 2 when it is not; 0
     * until first needed. */
    uint8_t all_blanks;
    /* 1 when the pattern is h[...] with every argument x_ or a flat list
     * {x1_, ..., xk_} of distinct names (what the DownValue JIT, jit.c, can
     * compile beyond all_blanks); 2 when not; 0 until first needed. */
    uint8_t jit_shape;
    /* Identity of this rule's current definition for caches keyed on it (the
     * DownValue JIT, src/compile/jit.c): a fresh value from a global counter
     * when the rule is made and whenever its right-hand side or pattern is
     * replaced in place, so a cache entry for a freed rule whose address is
     * reused, or for an edited one, never matches. */
    uint32_t gen;
    /* The DownValue JIT's state for this rule (src/compile/jit.c: its shape,
     * compiled entries, and the "does not compile" verdicts), NULL until the
     * rule is first called with machine-typed arguments.  Owned by the rule:
     * freed with it through jit_rule_release, so one rule's verdicts are never
     * evicted by another's. */
    struct JitSlot* jit;
    /* §3.5 per-argument shape keys, a wider sieve than first_arg_head_canon:
     * one RuleSlotKey per leading fixed-length argument slot of the pattern
     * (up to RULE_SLOT_KEYS; all slots when the head is Orderless, which then
     * needs a fixed arity).  A slot's key is the set of heads a matching
     * argument can have (nheads 0 = any; Alternatives and pattern-named
     * heads, (a:h1|h2)[...], give several) and, when the slot is a call with
     * no variable-length argument, its argument count (arity -1 = any).
     * Dispatch skips a rule whose keys no assignment of the input's arguments
     * satisfies (see rule_slot_keys_reject). */
    /* The pattern's own head when it is a plain symbol (HoldPattern, /; and ?
     * looked through), else NULL.  For a DownValue it is the defined symbol;
     * an UpValue keyed on g with pattern Set[g[a_], c_] can only match a Set
     * call, so its dispatch skips every other enclosing head at once. */
    const char* outer_head;
    /* Does the replacement mention OptionValue?  -1 not yet known (computed
     * on the first OptionsPattern match), 0 no, 1 yes.  Without one there is
     * nothing to resolve, and the substituted result -- arguments included --
     * need not be walked (an OptionValue inside an argument is the caller's,
     * not the definition's: fo[x_, OptionsPattern[]] := {x} leaves
     * fo[Hold[OptionValue[aa]]] as {Hold[OptionValue[aa]]}, as the reference). */
    int8_t ov_tmpl;
#define RULE_SLOT_KEYS 4
#define RULE_SLOT_HEADS 3
    uint8_t nslot_keys;
    struct RuleSlotKey {
        const char* heads[RULE_SLOT_HEADS];
        int8_t nheads;
        int8_t arity;
    } slot_keys[RULE_SLOT_KEYS];
    struct Rule* next;
} Rule;

/* The next Rule.gen (never 0). */
uint32_t symtab_rule_gen_next(void);

// Typedef for built-in C functions evaluating expressions
typedef Expr* (*BuiltinFunc)(Expr* res);

// A symbol definition containing rules associated with the symbol.
//
// Phase 2 (EVAL_SYMTAB_IMPROVEMENTS): the string interner and the symbol table
// are unified -- this node IS the intern entry. A single hash table keyed on the
// name backs both interning (canonical `const char*`) and definition lookup, so
// resolving a symbol to its definition no longer hashes twice across two tables.
typedef struct SymbolDef {
    char* symbol_name;  // owned: the canonical interned name (freed by intern_clear)
    Rule* own_values;   // x = 4
    Rule* down_values;  // f[x_] = x + 1
    Rule* sub_values;   // f[x_][y_] := ... -- keyed on the innermost head symbol
#if UP_VALUES
    /* UpValues: rules keyed on THIS symbol but matched against an ENCLOSING
     * call in which this symbol appears at level one. Installed by UpSet (^=),
     * UpSetDelayed (^:=), TagSet / TagSetDelayed (g /: lhs = / := rhs). Tried
     * before the enclosing head's DownValues/builtin -- see apply_up_values. */
    Rule* up_values;
#endif
    /* FormatValues: display rules keyed on this symbol, installed by
     * Format[lhs] := rhs and tag /: MakeBoxes[lhs, form] := rhs (or Format).
     * Never consulted by evaluation; the OutputForm printer applies the ones
     * that are not MakeBoxes rules. */
    Rule* format_values;
    /* NValues: N[x] = v, N[f[...], p_] := ..., x /: N[x] = v -- the values N
     * gives the symbol x or calls of f. An N[lhs] rule is stored as
     * N[lhs, {MachinePrecision, MachinePrecision}], as the reference shows
     * it. Consulted only by N (numeric.c n_value). */
    Rule* n_values;
    BuiltinFunc builtin_func; // C function evaluating this symbol
    uint32_t attributes;
    /* Phase 2 unified-table bookkeeping.
     *   is_system : migrated from the old InternEntry; set by
     *               intern_mark_all_system() for every kernel-interned name.
     *   has_def   : 1 once the name has been materialized as a real definition
     *               (symtab_get_def called). Distinguishes a defined symbol
     *               (enumerated by Names[], visible to symtab_lookup) from an
     *               interned-only node whose name was merely canonicalized.
     *               symtab_remove_symbol / symtab_clear reset this to 0 (the
     *               node and its name survive so live Exprs' pointers stay
     *               valid); intern_clear frees the node outright. */
    uint8_t  is_system;      /* 1: System`, 2: Mathilda` (Mathilda-only), 0: neither,
                              * 3: System` by an explicit System`name spelling
                              *    (intern_mark_system; issue #201) */
    uint8_t  has_def;
    /* Nonzero once an INERT fixed point (eval.c) has been stamped relying on
     * this symbol -- its having no value and no rules, as a leaf or a head, or
     * (dependency-recorded fixed points) its value or rules as a failed
     * dispatch read them.  Changing the symbol must then invalidate those
     * stamps (eval_clock_bump_binding); binding a symbol never so observed (an
     * iterator, a Module local) leaves them valid.  Cleared by that bump.
     * 2: a stamp relies on it.  1: TENTATIVE -- read inside a dispatch frame
     * that has not certified anything yet; logged, and cleared again if no
     * certificate ends up relying on it (eval_dep_note). */
    uint8_t  inert_observed;
    /* Nonzero when the head has a declared argument count (ARITY_F_* bits,
     * src/arity.h): the evaluator's arity check reads only this byte for an
     * undeclared head, so it sits here, in the padding of the line the
     * evaluator already reads for `attributes`.  0, the calloc default: no
     * check. */
    uint8_t  arity_flags;
    /* Position of the symbol's latest tentative entry in the dependency log
     * (eval.c), so a frame can tell a mark of its own from an enclosing
     * frame's.  Meaningful only while inert_observed == 1. */
    uint32_t dep_log_idx;
    /* >0 while a Block entered inside dispatch frame number dep_scoped (the
     * frame depth then, g_eval_dep_depth) scopes this symbol: its bindings
     * are put back when that Block exits, before those frames end, so the
     * frames at depth <= dep_scoped never see them (eval.c, "frame-scoped
     * bindings").  Saved and restored by Block like the values themselves. */
    int32_t  dep_scoped;
    /* Calls on this head known to fire no rule (eval.c, "no-fire memo"):
     * NULL until the first certificate; freed with the definitions. */
    struct NoFireMemo* nofire;
    /* 1 for a builtin that only evaluates the code it is given (CompoundExpression,
     * Module, If, Table, Map, ...): the evaluator does not count it in the
     * builtin nesting depth (eval_builtin_depth), so a Together inside it is
     * still a user-level call.  Internal, not an Attribute. */
    uint8_t  eval_transparent;
    /* 1 for a builtin whose result is a function of its (evaluated) arguments
     * alone: it reads no symbol value, option, attribute or other global state
     * except through evaluate() -- structural predicates, arithmetic, list
     * operations, control flow.  A rule condition that calls only such
     * builtins lets the head's failed dispatch be certified as a fixed point
     * (see eval.c, "dependency-recorded fixed points").  Internal. */
    uint8_t  eval_pure;
    /* 1 after NumericQ[s] = True: the symbol counts as a numeric quantity
     * (NumericQ[s], and so NumericQ[Sin[s]], are True). NumericQ[s] = False
     * clears it. */
    uint8_t  numeric_q;
    /* 1 while the head's rules are switched off for the rest of the top-level
     * evaluation: it was re-entered on the chain of calls that exceeded
     * $RecursionLimit (eval.c, "the recursion limit's unwind").  Its
     * DownValues, UpValues and SubValues do not fire, so evaluating what the
     * overflow left behind cannot recurse again. */
    uint8_t  ovf_poisoned;
    /* Binder bit for the scoping summaries (symsum.h): 0 = none, 1..46 a
     * binder name's bit, 47 the SCOPE bit of Module/With/Function.  Assigned
     * once (symsum_register_binder) and never changed. */
    uint8_t  ss_bit;
    /* The declared argument count in one byte, for the evaluator's inline
     * test (src/arity.h, arity_call_suspect): low nibble a lower bound >= the
     * declared minimum, high nibble an upper bound <= the declared maximum
     * (15: 15 or more).  A call whose count lies inside is within the
     * declaration; any other goes to the full check.  Here, in padding of the
     * line the evaluator reads for `attributes`, so an undeclared or
     * well-formed call touches no other line. */
    uint8_t  arity_fast;
    /* SetOptions on a builtin (src/options_builtin.c, "SetOptions on a
     * builtin"): SYMTAB_OPT_TRACKED once a snapshot of the head's registered
     * defaults is kept, SYMTAB_OPT_MODIFIED while a stored option differs from
     * that snapshot -- the evaluator then appends the modified options to a
     * call of the builtin that does not name them (eval.c, step 5).  One byte
     * in padding the builtin path already reads; 0 for every other head. */
    uint8_t  options_state;
    /* Full 32-bit hash of symbol_name (the bucket is this mod the table size):
     * a chain walk compares it before strcmp.  Module mints a fresh name per
     * call, so a long session interns 10^5-10^6 symbols and every miss used to
     * strcmp a whole chain (issue #112). */
    uint32_t name_hash;
    /* Module-local reclamation (symtab_temp_*).  module_temp: a fresh Module
     * local, counted from birth -- every live Expr symbol node naming it caches
     * this SymbolDef and is counted in temp_nodes (expr_new_symbol /
     * expr_unshare / renames add, expr_free subtracts).  temp_pending: queued
     * for a reclamation retry.  Never set for a pre-existing name. */
    uint8_t  module_temp;
    uint8_t  temp_pending;
    /* The summary epoch in which a summary last saw this symbol as a bitless
     * leaf: registering it as a binder in that same epoch must invalidate the
     * summaries (symsum_register_binder).  Fills existing padding. */
    uint16_t ss_seen_epoch;
    uint32_t temp_nodes;
    /* The symbol's canonical Expr node, shared by every occurrence (made on
     * first use by expr_new_symbol, holding one reference of its own).  A
     * symbol node is immutable once shared -- a mutator unshares first -- so
     * one node serves all: f[x], {x, x} and a million terms naming Times cost
     * a pointer each, not a 56-byte node each.  NULL for a Module local, which
     * gets a fresh, counted node per occurrence (temp_nodes). */
    struct Expr* node;
    char* docstring;
    /* Default option settings for this symbol, the DefaultValues-equivalent
     * backing Options[f] / SetOptions[f]. A List[Rule[name,val], ...] owned
     * by the SymbolDef, or NULL when the symbol has no registered options.
     * Survives Clear[f] (only rules are cleared), freed on symbol removal. */
    Expr* default_options;
    /* Optional machine-precision element-wise kernels for NDArray arguments.
     * Opaque (const NDUnaryKernel* / const NDBinaryKernel* from ndarray.h) to
     * keep symtab.h free of an ndarray.h include cycle; the evaluator casts.
     * NULL (the calloc default) means "no NDArray fast path for this head".
     * Point at static-const descriptors, so the SymbolDef never owns them. */
    const void* ndarray_unary_kernel;
    const void* ndarray_binary_kernel;
    const void* ndarray_nary_kernel;   /* const NDNaryKernel*, arity >= 3 */
    /* Packed-list opt-in. A PACKED LIST is an ordinary List stored as a dense
     * buffer (EXPR_NDARRAY, present_as == NDA_HEAD_LIST -- see pack.h). It is
     * a single node with no args[] array, so a builtin that walks
     * arg->data.function.args past one either crashes or, worse, takes the
     * "not a function" branch and returns a confidently wrong answer:
     * Count[packed, _Real] would say 0.
     *
     * There are ~7100 sites in the tree that touch data.function.args
     * directly, so this cannot be retrofitted behind an accessor. Instead the
     * evaluator MATERIALISES every packed argument before calling any head
     * that has not set this flag. That makes the ~400 files that know nothing
     * about packing correct by construction, at the cost of one unpack -- and
     * it means opting a head in is a claim that it has actually been checked,
     * not a default.
     *
     * Implied for any head with an ndarray kernel above; set explicitly with
     * symtab_set_packed_aware for the rest. */
    uint8_t  packed_aware;
    /* Narrower still: this head is packed-aware AND exact on an NDT_INT64
     * buffer. The generic ndt_get/ndt_set pair routes through `double` and is
     * exact only to 2^53, and most of the ND layer was written when only
     * Compile[] could create an integer buffer, so it uses that pair freely.
     * Packed lists infer int64 from an all-Integer list, which puts integer
     * buffers in front of that code for the first time.
     *
     * Until each site has an exact int64 path, the gate materialises an int64
     * packed argument for every head NOT marked here -- so `Total[{1,2,3}]`
     * stays the Integer 6 rather than 6., and `Sin[{1,2,3}]` stays symbolic
     * rather than becoming {0,0,0}. Both of those were live before this bit
     * existed. Marking a head here is a claim it reads the buffer through
     * ndt_get_i / memcpy only. */
    uint8_t  packed_int64_ok;
    /* This head's buffer path handles operands of DIFFERENT RANK, by pairing
     * the lower-rank one against the leading axes of the higher (Listable
     * threading across levels: {{1,2,3},{4,5,6}} + {10,20}). Only Plus and
     * Times, via ndarray_elementwise's broadcast pre-pass.
     *
     * Consulted only by the gate in evaluate_step, and only to decide whether a
     * plain numeric List argument may be PACKED UP to meet a buffer instead of
     * the buffer being materialised down to meet it. Same-shape operands need no
     * flag -- every ND kernel handles those -- but a rank mismatch is dispatched
     * differently by different heads (ndarray_elementwise_power still requires
     * same_shape), and packing there would route the call somewhere its kernel
     * declines. So this is the narrow claim: "a rank mismatch is still mine". */
    uint8_t  packed_broadcast_ok;
    /* Nested-aware: this head may receive a packed list NESTED inside a List,
     * Rule or Association argument (and, for a builtin, may see one inside a
     * value it evaluates itself), so the gate leaves such buffers in place.
     * Invariant D3 lifted (docs/design/packed_arrays.md): a packed node may
     * sit inside a plain expression tree, but every head NOT marked here sees
     * the tree with its nested buffers materialised -- by the gate for its
     * arguments, and by evaluate() for what it evaluates from C -- so the
     * ~7100 sites that read a List's children as Lists keep D3's guarantee.
     * Marking a head is a claim that it moves values and never walks into one
     * expecting List children: the containers (List, Rule, RuleDelayed,
     * Association) and audited pass-through heads (pack_mark_aware_heads).
     * 2 marks a container, which also comes to rest holding buffers (the
     * post-gate in evaluate_step leaves its arguments packed); 1 a
     * pass-through head, whose declined call is materialised and retried. */
    uint8_t  packed_nested_ok;
    /* How this head treats a SparseArray (EXPR_SPARSE) argument: 0 leaves it an
     * atom, otherwise an SPG_* mode from sparse/sparse.h that the evaluator's
     * sparse transparency gate applies (sparse/sparse_gate.c). Opt-in, because
     * the language itself treats a SparseArray as an atom for pattern and
     * container heads. */
    uint8_t  sparse_mode;
    /* How this head treats an Association argument: an AG_* mode and the argument
     * positions it covers (src/assoc_gate.h). 0: the builtin sees it as it is. */
    uint8_t  assoc_mode;
    uint8_t  assoc_pos;
    /* NDG_* bits (src/nd_gate.h): where a visible NDArray is read as its List. */
    uint8_t  nd_mode;
    /* LLG_* bits (src/linkedlist_gate.h): a LinkedList argument. */
    uint8_t  ll_mode;
    /* Declared argument count (src/arity.h, symtab_set_arity): the number of
     * positional arguments, [arity_min, arity_max] (ARITY_UNBOUNDED: no
     * maximum), checked by the evaluator before the builtin runs (arity_flags
     * holds the ARITY_F_* bits; see above).  arity_vfrom: the first argument
     * index whose option names are validated (-1: none).  These fill the
     * padding before sparse_native. */
    uint8_t  arity_min;
    uint8_t  arity_max;
    int8_t   arity_vfrom;
    /* A native SparseArray kernel for this head (an SpNativeFn from
     * sparse/sparse.h), tried before the sparse_mode gate whenever an argument
     * is a SparseArray. It borrows the call and returns the answer, or NULL to
     * decline -- and then the gate (if any) answers. NULL: no kernel. */
    const void* sparse_native;
    /* Hash index of the leading pattern-free DownValues (f[1] = ..., the
     * memo entries of f[n_] := f[n] = ...), private to symtab.c: lookup and
     * redefinition of such a rule are O(1) instead of a scan of every stored
     * rule.  Valid only while it records the current down_values head;
     * dropped at every removal. NULL: not built. */
    struct LitIndex* lit_index;
    struct SymbolDef* next;   // hash-bucket chain (replaces the old SymEntry)
    /* Insertion order: every node is also on one doubly-linked list in the
     * order it was first interned.  symtab_for_each and the whole-table walks
     * follow it, so enumeration is definition order and does not change when
     * the bucket array grows or a node is reclaimed (O(1) unlink). */
    struct SymbolDef* ins_prev;
    struct SymbolDef* ins_next;
} SymbolDef;

// Initialize the symbol table
void symtab_init(void);

// Clear and free the entire symbol table
void symtab_clear(void);

// Clear own_values and down_values for a specific symbol
void symtab_clear_symbol(const char* symbol_name);

// Remove a symbol entirely: free its definition (values, attributes,
// docstring) and unlink it from the table. The interned name itself is
// owned by sym_intern and is NOT freed, so a later reference recreates a
// fresh, empty definition. No-op if the symbol is not present.
void symtab_remove_symbol(const char* symbol_name);
/* Drop every message s::tag of `symbol_name` (ClearAll / Remove). */
void symtab_clear_messages(const char* symbol_name);

/* The Default values of `symbol_name`: Default[s] = v, Default[s, i] = v and
 * Default[s, i, n] = v are stored as DownValues of Default, keyed by their
 * first argument.  symtab_remove_default_values drops every one whose first
 * argument is the symbol (ClearAll / Remove); symtab_default_value_rule says
 * whether a Default rule belongs to the symbol (DefaultValues / Definition). */
void symtab_remove_default_values(const char* symbol_name);
bool symtab_default_value_rule(const Rule* r, const char* symbol_name);

// Remove the single OwnValue (own_value=true) or DownValue (own_value=false)
// rule on `symbol_name` whose left-hand side is identical to `lhs` up to
// renaming of bound pattern variables (alpha-equivalence). Backs Unset /
// `lhs =.`. Returns true iff a matching rule was found and removed.
bool symtab_remove_matching_rule(const char* symbol_name, const Expr* lhs,
                                 bool own_value);
// Remove the NValue of symbol_name whose pattern is lhs (an N[x, prec] form);
// false when there is none.
bool symtab_remove_n_value(const char* symbol_name, const Expr* lhs);

// SubValues: rules whose left-hand side has a compound head, f[x_][y_] (any
// depth), keyed on the innermost head symbol f.  Tried for a call whose head
// is compound, after the head has been evaluated (see apply_sub_values).
/* A delayed replacement that is a Module/With/Block ending in val /; cond (a
 * scoped guard): does `rhs` have one, and -- for a bound replacement -- its
 * evaluated value, or NULL when the guard did not give True. Shared by the
 * DownValue dispatcher and the rule-applying builtins (ReplaceAll, Cases). */
bool  symtab_rhs_has_scoped_condition(Expr* rhs);
Expr* symtab_try_scoped_condition(Expr* bound);
void symtab_add_sub_value(const char* symbol_name, Expr* pattern, Expr* replacement,
                          bool delayed);
Rule* symtab_get_sub_values(const char* symbol_name);
Expr* apply_sub_values(SymbolDef* def, Expr* expr);
// Unset of a SubValue (alpha-equivalent LHS); true iff one was removed.
bool symtab_remove_matching_sub_value(const char* symbol_name, const Expr* lhs);
// The innermost symbol of a compound head g[x][y] -> "g", or NULL.
const char* symtab_innermost_head(const Expr* e);

// Get definition for a symbol, or create it if it doesn't exist
SymbolDef* symtab_get_def(const char* symbol_name);
/* Dependency recording (eval.c, "dependency-recorded fixed points").  While a
 * user head's rules are being tried and fail, every definition the attempt
 * consults is flagged inert_observed -- so a later change to it invalidates a
 * fixed point certified from that attempt -- and anything that reads state no
 * flag can watch (an impure builtin, a reused exact-clock stamp) taints it. */
extern int    g_eval_dep_depth;
extern bool   g_eval_dep_taint;
/* Frames deeper than this are tainted (a write to a symbol a Block scoped at
 * that depth: invisible to the frames enclosing the Block, not to those inside
 * it).  INT32_MAX: none. */
extern int32_t g_dep_taint_above;
extern size_t g_dep_frame_log0;            /* the innermost frame's first entry */
void eval_dep_note_slow(SymbolDef* d);     /* logs a tentative mark */
/* Record that the innermost dispatch frame read `d`: a mark not yet committed
 * (0), or a tentative one an enclosing frame logged, is logged in this
 * frame's range so that this frame's certificate commits it. */
static inline void eval_dep_note(SymbolDef* d) {
    /* A symbol a Block inside the innermost frame scoped holds a value that
     * frame computed itself (frame-scoped bindings, eval.c): no dependency.
     * Recording it made the next Block's binding of FeynCalc's FCI locals
     * advance the INERT epoch, 3 global invalidations per FCI call. */
    if (d && d->dep_scoped >= g_eval_dep_depth && d->dep_scoped > 0) return;
    if (g_eval_dep_depth && d &&
        (d->inert_observed == 0 ||
         (d->inert_observed == 1 && d->dep_log_idx < g_dep_frame_log0)))
        eval_dep_note_slow(d);
}
/* `d` is about to be freed (Module-local reclamation): drop it from the log. */
void eval_dep_forget(SymbolDef* d);
/* Release `d`'s no-fire memo (its definitions are being dropped). */
void eval_nofire_free(SymbolDef* d);
static inline void eval_dep_taint(void) {
    if (g_eval_dep_depth) g_eval_dep_taint = true;
}

/* The definition a symbol node names, through the def pointer the node caches
 * (resolved and stored on first touch).  The pattern the evaluator uses for
 * call heads: SymbolDef nodes are stable, so the cache stays valid across
 * redefinition, and writing it on a shared node is benign metadata.  Use it
 * instead of symtab_get_def(sym->data.symbol.name) wherever the Expr is in
 * hand: that call hashes the whole name on every use, which the matcher was
 * paying once per candidate match attempt. */
static inline SymbolDef* symtab_node_def(const Expr* sym) {
    Expr* s = (Expr*)sym;
    SymbolDef* d = s->data.symbol.def;
    if (!d) { d = symtab_get_def(s->data.symbol.name); s->data.symbol.def = d; }
    return d;
}
/* The node for `name`, interned (not materialised) if new. */
SymbolDef* intern_symbol_node(const char* name);
/* symtab_get_def that also reports whether the name was new (*created). */
SymbolDef* symtab_intern_def(const char* symbol_name, bool* created);
/* symtab_add_own_value for a SymbolDef already in hand (no name lookup). */
void symtab_add_own_value_def(SymbolDef* def, Expr* pattern, Expr* replacement);
/* symtab_add_own_value_def for a Module local minted this call: no clock
 * bump (no stamp can depend on a fresh symbol). See symtab.c. */
void symtab_bind_fresh_local(SymbolDef* def, Expr* pattern, Expr* replacement);
/* The OwnValue of a diagnostic-bookkeeping symbol ($MessageList), replaced
 * WITHOUT the evaluation-clock bump: see symtab.c. */
void symtab_set_bookkeeping_value(const char* symbol_name, Expr* pattern, Expr* replacement);
/* Module-local reclamation: mark a FRESH local (returns false and leaves the
 * symbol uncounted when the name already existed), and try to reclaim locals
 * at Module exit / in deferred sweeps.  See symtab.c. */
bool symtab_temp_begin(SymbolDef* d);
/* Has `name` ever been interned (defined or merely mentioned)? */
bool symtab_name_interned(const char* name);
void symtab_temp_release(SymbolDef* d);
void symtab_temp_sweep(void);
void symtab_temp_sweep_if_queued(void);
extern unsigned long g_temp_dirty;
/* Nested-sweep gate read by evaluate(): sweep when the queue of escaped locals
 * reaches g_temp_sweep_at (doubling over the survivors of the last sweep). */
extern size_t g_temp_pending_n;
extern size_t g_temp_sweep_at;

// Look up a symbol without creating one. Returns NULL if not present.
// Used by the context resolver to test whether a qualified name exists.
SymbolDef* symtab_lookup(const char* symbol_name);

// Visit every symbol currently in the table, in unspecified order. `name` is
// the interned (borrowed) symbol name -- do not free it. `user` is passed
// through untouched. Used by Names[] to enumerate the symbol namespace.
void symtab_for_each(void (*visit)(const char* name, SymbolDef* def,
                                   void* user), void* user);

// Register a built-in C function for a symbol
void symtab_add_builtin(const char* symbol_name, BuiltinFunc func);

// Set/get docstring for a symbol
void symtab_set_docstring(const char* symbol_name, const char* doc);
const char* symtab_get_docstring(const char* symbol_name);

// Register an NDArray element-wise machine kernel for a function head. `kernel`
// points at a static-const NDUnaryKernel / NDBinaryKernel (see ndarray.h); the
// SymbolDef stores it opaquely and never owns it. The evaluator maps it over an
// NDArray argument at C speed instead of falling back to List threading.
void symtab_set_ndarray_unary_kernel(const char* symbol_name, const void* kernel);
void symtab_set_ndarray_binary_kernel(const char* symbol_name, const void* kernel);
void symtab_set_ndarray_nary_kernel(const char* symbol_name, const void* kernel);

/* Declare that `symbol_name` handles a PACKED LIST argument correctly -- see
 * SymbolDef.packed_aware. Implied by the kernel setters above. Setting this on
 * a head that has not actually been checked is a silent-wrong-answer bug, so
 * the list of heads that use it lives in one place (pack_mark_aware_heads) and
 * is reviewed as a unit rather than sprinkled across modules. */
void symtab_set_packed_aware(const char* symbol_name);
/* Set packed_nested_ok (see SymbolDef). */
void symtab_set_packed_nested(const char* symbol_name);
/* Clear packed_aware. Needed because the ndarray kernel setters set it
 * implicitly, and a handful of kernels change an element's HEAD (Floor,
 * Ceiling, Round, IntegerPart, Sign, Im, Clip) or collapse a Listable answer to
 * a scalar (Precision, Accuracy) -- correct for a visible NDArray[...], wrong
 * for a packed List, which must answer exactly as the plain List does. */
void symtab_clear_packed_aware(const char* symbol_name);

/* Additionally declare that `symbol_name` is EXACT on an int64 buffer -- see
 * SymbolDef.packed_int64_ok. Implies packed_aware. */
void symtab_set_packed_int64_ok(const char* symbol_name);
/* SymbolDef.packed_broadcast_ok. Implies packed_aware. */
void symtab_set_packed_broadcast_ok(const char* symbol_name);
/* SymbolDef.sparse_mode (an SPG_* value from sparse/sparse.h). */
void symtab_set_sparse_mode(const char* symbol_name, int mode);
/* SymbolDef.assoc_mode / assoc_pos (AG_* from assoc_gate.h). */
void symtab_set_assoc_mode(const char* symbol_name, int mode, int pos);
/* SymbolDef.sparse_native (an SpNativeFn from sparse/sparse.h). */
void symtab_set_sparse_native(const char* symbol_name, const void* fn);

// Set/get the default option settings (a List[Rule[name,val], ...]) for a
// symbol -- the store behind Options[f] and SetOptions[f]. symtab_set_options
// takes ownership of `list` (freeing any previously stored options); pass NULL
// to clear. symtab_get_options returns a borrowed pointer (do not free),
// or NULL when the symbol has no registered options.
void symtab_set_options(const char* symbol_name, Expr* list);
#define SYMTAB_OPT_TRACKED  0x01u   /* a defaults snapshot is kept */
#define SYMTAB_OPT_MODIFIED 0x02u   /* a stored option differs from it: inject */
#define SYMTAB_OPT_SELFREAD 0x04u   /* differs, on a head that reads Options[]
                                     * itself (options_effective, below) */
Expr* symtab_get_options(const char* symbol_name);
/* For a builtin that reads Options[head] itself for the options its call omits
 * (OPT_SELF_READERS, src/options_builtin.c): the list to read.  Options[head] as
 * stored for a user-level call of head (eval_call_is_user_level); for a call
 * the library makes internally -- from a builtin's C code or a library rule --
 * the registered defaults, so SetOptions on head does not reach it.  Borrowed. */
Expr* options_effective(const char* head);

// Add an OwnValue rule (e.g., x = 4)
void symtab_add_own_value(const char* symbol_name, Expr* pattern, Expr* replacement);

/* Part assignment support (x[[i]] = v rebinds x to its value with one part
 * replaced).  Whether a value mentions Return (Rule.has_return) is a walk of
 * the whole value, and the rebinding resets it, so a loop that reads x and
 * assigns one part of it walked the whole value every step: O(n^2) for n
 * steps over an n-element list (Rubi's StepFunction over its 7303 rules took
 * two and a half minutes).  The new value mentions Return only where the old
 * one did or where v does, so the answer carries over:
 *   prior = symtab_own_value_return_state(name, current);   (before)
 *   ... symtab_add_own_value(name, sym, new_value) ...
 *   symtab_own_value_part_assigned(name, prior, v);          (after)
 * The state is -1 (unknown) unless `current` is the stored value of the
 * symbol's single OwnValue, so a value the read transformed is never
 * vouched for. */
int8_t symtab_own_value_return_state(const char* symbol_name, const Expr* current);
void symtab_own_value_part_assigned(const char* symbol_name, int8_t prior, const Expr* part_value);
/* Count of symtab_init calls so far; a load-once memo keys itself on it. */
unsigned symtab_generation(void);

// Add a DownValue rule (e.g., f[x_] = x + 1)
void symtab_add_down_value(const char* symbol_name, Expr* pattern, Expr* replacement);

// The same, recording whether the rule came from a delayed assignment
// (SetDelayed / UpSetDelayed / TagSetDelayed) or an immediate one. The flag only
// affects how Definition renders the rule (`=` vs `:=`, `^=` vs `^:=`). The
// plain forms above default to immediate for OwnValues, delayed otherwise.
void symtab_add_own_value_as(const char* symbol_name, Expr* pattern, Expr* replacement, bool delayed);
void symtab_add_down_value_as(const char* symbol_name, Expr* pattern, Expr* replacement, bool delayed);

// The next rule installed (by any symtab_add_* / *_values setter) has its
// outermost `n` pattern Conditions recorded as hoisted from the right-hand
// side (Rule.rhs_conds).  Call it immediately before the add; every add
// consumes and clears it.
void symtab_mark_next_rule_rhs_conditions(size_t n);

// Between begin and end, the symtab_add_* calls put back ONE rule list of one
// symbol, in the order it was listed in (a DumpSave file).  When the symbol had
// no such rules, each pattern rule goes to the end as it comes: its place was
// decided when it was first defined.  Placing it again would be wrong, since of
// two patterns that cover each other the newer goes first and the pair would
// swap, and quadratic in the number of rules.  When the symbol already has
// rules the calls add to them as usual.  Nothing may be evaluated in between.
void symtab_restore_list_begin(void);
void symtab_restore_list_end(void);

// The left- and right-hand sides of `r` as listed by DownValues / UpValues /
// SubValues / Definition: fresh copies, with the rule's hoisted right-hand
// side guards moved back onto the replacement (lhs /; c :> v lists as
// lhs :> v /; c when the condition was written on the right).
void symtab_rule_display_parts(const Rule* r, Expr** lhs, Expr** rhs);

// Get rules
Rule* symtab_get_own_values(const char* symbol_name);
/* In-place update proof.  `current` is the caller's reference obtained from
 * evaluate(sym).  True iff `sym` is a plain symbol whose ONLY OwnValue holds
 * exactly that node and nobody else references it (refcount 2: the OwnValue
 * plus the caller).  Then mutating `current` is unobservable.  Any extra holder
 * -- a second variable, a saved Block value, an enclosing expression -- makes
 * this false and the caller must copy. */
bool symtab_value_exclusively_owned(const Expr* sym, const Expr* current);
Rule* symtab_get_down_values(const char* symbol_name);
// Unlink the DownValue whose LHS is exactly `lhs` (canonicalised); caller owns
// the returned rule (or NULL). Free a detached rule with symtab_rule_free.
Rule* symtab_detach_down_value_exact(const char* symbol_name, Expr* lhs);
void  symtab_rule_free(Rule* r);

// Apply DownValues to an expression f[...]
// Returns new evaluated expression if a rule applied, else NULL
Expr* apply_down_values(Expr* expr);

// Phase 3a: def-threaded variant. `def` must be the definition of `expr`'s
// (symbol) head; lets the evaluator avoid re-resolving the head. NULL def or
// non-function expr returns NULL.
Expr* apply_down_values_def(SymbolDef* def, Expr* expr);

// Apply OwnValues to a symbol x
// Returns new evaluated expression if a rule applied, else NULL
Expr* apply_own_values(Expr* expr);

#if UP_VALUES
/* ============================================================
 * UpValues (trial, gated on UP_VALUES).
 *
 * An UpValue associated with symbol `s` fires when `s` appears at LEVEL ONE of
 * an enclosing call g[..., s, ...] / g[..., s[...], ...] -- i.e. `s` is a direct
 * argument, or the head of a direct argument. Matching UpValues are tried BEFORE
 * the enclosing head g's DownValues and builtin.
 * ============================================================ */

/* Running total of UpValue rules across all symbols. The evaluator's per-call
 * hook early-outs on `== 0`, so a tree with no UpValues pays a single load+branch
 * before DownValue dispatch. Maintained by the add/remove/set helpers below. */
extern size_t symtab_up_value_count;

/* Generation of the rules users attach to BUILT-IN heads (Unprotect[Sin];
 * Sin[x_Real] := 0.): advanced whenever a DownValue, SubValue or UpValue is
 * added to a symbol with a builtin function, or such a symbol is cleared.
 * Compiled code lowers a built-in head to its machine operation, so it must
 * not run once the head carries rules (symtab_builtin_has_rules), and a cached
 * compiled program built before the rule was added is stale (the JIT keys its
 * entries on this). */
extern uint32_t g_symtab_builtin_rules_gen;
/* True when the built-in head `name` (interned) carries DownValues, SubValues
 * or UpValues: a compiler must leave its calls to the interpreter. */
bool symtab_builtin_has_rules(const char* name);

// Add an UpValue rule on `symbol_name` (the tag), with `pattern` the enclosing
// call to match and `replacement` its rewrite. Bumps the eval clock + rule epoch.
void symtab_add_up_value(const char* symbol_name, Expr* pattern, Expr* replacement);
void symtab_add_up_value_as(const char* symbol_name, Expr* pattern, Expr* replacement, bool delayed);

// Borrowed UpValue list for a symbol (may be NULL).
Rule* symtab_get_up_values(const char* symbol_name);

// Apply UpValues during evaluation of the function call `expr`. Borrows `expr`;
// returns a freshly-owned rewrite if some level-one symbol's UpValue matched,
// else NULL (same ownership contract as apply_down_values_def). First match
// across the level-one candidates, left-to-right, wins.
Expr* apply_up_values(Expr* expr);
Expr* apply_before_threading(Expr* expr);

// Remove the single UpValue rule on `symbol_name` whose LHS is alpha-equivalent
// to `lhs`. Backs TagUnset (f /: lhs =.). Returns true iff one was removed.
bool symtab_remove_matching_up_value(const char* symbol_name, const Expr* lhs);

/* Replace a symbol's entire OwnValue / DownValue / UpValue list from a List of
 * rules (Rule/RuleDelayed[lhs, rhs], an outer HoldPattern on lhs stripped).
 * Backs OwnValues[f]=list / DownValues[f]=list / UpValues[f]=list. The previous
 * list is freed. Bumps the eval clock + rule epoch. */
void symtab_set_own_values(const char* symbol_name, const Expr* list);
void symtab_set_down_values(const char* symbol_name, const Expr* list);
void symtab_set_up_values(const char* symbol_name, const Expr* list);
/* FormatValues[f] = list / NValues[f] = list (NULL or {} clears); share the
 * backend above. */
void symtab_set_format_values(const char* symbol_name, const Expr* list);
void symtab_set_n_values(const char* symbol_name, const Expr* list);
/* SubValues[f] = {lhs :> rhs, ...}: replace f's SubValues by the listed rules. */
void symtab_set_sub_values(const char* symbol_name, const Expr* list);
#endif // UP_VALUES

/* FormatValues. symtab_format_value_count is the total number of rules across
 * every symbol, so the printer's format hook early-outs on 0. Add copies its
 * arguments (a same-LHS rule is replaced). */
extern size_t symtab_format_value_count;
void  symtab_add_format_value(const char* symbol_name, Expr* pattern, Expr* replacement, bool delayed);
Rule* symtab_get_format_values(const char* symbol_name);
/* Remove the FormatValue whose pattern is lhs (up to pattern renaming). */
bool  symtab_remove_format_value(const char* symbol_name, const Expr* lhs);

/* NValues: as FormatValues (see SymbolDef.n_values). */
extern size_t symtab_n_value_count;
void  symtab_add_n_value(const char* symbol_name, Expr* pattern, Expr* replacement, bool delayed);
Rule* symtab_get_n_values(const char* symbol_name);

#endif // SYMTAB_H
