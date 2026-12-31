/* Mathilda — Compile[]: the type-inference engine.
 *
 * A bottom-up walk over the Expr that computes each node's CompileType WITHOUT
 * emitting code — the emitter needs a result type before it lowers (e.g. to type
 * an If's result register before either branch is lowered, or to route an array
 * head).  It mirrors emit's result-type rules exactly and returns false for
 * anything outside the compilable subset.  Also here: the integer-closed head
 * table lookup (int_closed_head / int_only_head / all_args_int) that decides
 * when integer arguments keep a head's result an Integer, and the fixed-point
 * type helpers for the functional heads (Nest / Fold / FixedPoint / ...). */
#include "handle_ops.h"          /* CompileHandleOps: value-semantics handles */
#include "compile_emit.h"        /* Ctx / Val / FnSpec / LoopSpec / IntClosed + emit-core */
#include "../arithmetic.h"       /* is_rational */
#include "../symtab.h"           /* symtab_lookup, SymbolDef, ndarray_unary_kernel */
#include "../attr.h"             /* ATTR_FLAT / ATTR_LISTABLE / ATTR_ORDERLESS -- n-ary kernel fold */
#include "compiled_function.h"   /* compiled_function_body — a CompiledFunction callee's body */
#include "../sym_names.h"        /* SYM_SameTest / SYM_List ... */
#include "../special_functions/dirichlet.h" /* dch_labels_real */
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>

/* Defined below infer_apply, which they all use; declared here because the
 * inference branches for Nest/Fold/FixedPoint/NestWhile need them. */
bool infer_apply(Ctx* c, const FnSpec* s, const CompileType* argt, int n,
                        CompileType* out);
int nest_fixed_type(Ctx* c, const FnSpec* s, CompileType t0);
int accum_fixed_type(Ctx* c, const FnSpec* s, CompileType t0,
                             const CompileType* rest, int nrest);
CompileType vec_elem_type(Ctx* c, const Expr* e);

/* Inference twin of emit_arr_unary: the array type a registered unary kernel
 * will produce over an operand of array type `ta`.  Both go through
 * nd_unary_elem, so the two cannot disagree about the element type -- which
 * they did, and which is what made Total[Floor[v]] answer with reinterpreted
 * integer bits. */
static bool infer_arr_unary(Ctx* c, const char* head, CompileType ta,
                            CompileType* out) {
    (void)c;
    SymbolDef* d = symtab_lookup(head);
    const NDUnaryKernel* k = d ? (const NDUnaryKernel*)d->ndarray_unary_kernel : NULL;
    CompileType er = nd_unary_elem(k, CT_ELEM(ta));
    if ((int)er < 0) return false;
    *out = CT_ARRAY(er, CT_RANK(ta));
    return true;
}

/* Rank-1 array form of a hand-lowered elementwise head (Chop/Clip): infer the
 * type of the synthesised Map[Function[H[#, rest...]], arr], so this pass accepts
 * the array form on exactly the inputs the emitter does (both route through the
 * same Map lowering). */
static bool infer_elem_over_array(Ctx* c, const char* h,
                                  Expr* const* A, size_t na, CompileType* out) {
    Expr* m = build_map_scalar_over_array(h, A, na);
    if (!m) return false;
    bool r = infer_type(c, m, out);
    expr_free(m);
    return r;
}

bool fp_opts(Expr* const* A, size_t na, size_t start,
                    const Expr** max_out, const Expr** same_out);

/* Pure type inference (no code emission) — needed to type an If's result
 * register before both branches are lowered.  Mirrors emit's result-type rules;
 * returns false for anything not compilable. */
/* Lift a scalar result element type back over an array operand.
 *
 * Several inference branches compute "the element type this head produces" and
 * then returned it directly, which silently turned an array-valued node into a
 * scalar one.  That was invisible while every array operation was delegated to
 * the ND layer — which decides its own result dtype — and became two distinct
 * bugs once fusion started trusting these types: the wrong output buffer, and
 * whole bodies (anything rooted at Sin/Exp/Log/ArcTan over an array) never
 * being recognised as fusable at all. */
static CompileType arr_like(CompileType operand, CompileType elem_result) {
    return CT_IS_ARRAY(operand) ? CT_ARRAY(elem_result, CT_RANK(operand)) : elem_result;
}
static CompileType elem_of(CompileType t) { return CT_IS_ARRAY(t) ? CT_ELEM(t) : t; }

/* Heads that are integer-CLOSED: given integer arguments the interpreter returns
 * an Integer, so a compiled body must too.  Every one of them also has a
 * registered real kernel — which is the trap, because reaching the kernel first
 * silently answers `35.` where the interpreter says `35`, and the numeric parity
 * tests cannot see the difference (see docs: result-HEAD parity).
 *
 * ONE table, consulted by both infer_type and emit, so the type a body is
 * declared to have and the opcode it actually runs cannot drift apart.
 *
 * Heads that look like they belong here and do NOT:
 *   LegendreP   `LegendreP[2, 2]` is 11/2 — Rational for some integer arguments.
 *   Beta        Rational.       HarmonicNumber  Rational.
 *   Divide      Rational; `Divide[7,3]` is 7/3 and no machine type holds it. */
static const IntClosed INT_CLOSED[] = {
    { "Factorial",  1, OP_FACT_I  },
    { "Gamma",      1, OP_GAMMA_I },
    { "Fibonacci",  1, OP_FIB_I   },
    { "LucasL",     1, OP_LUCAS_I },
    { "Binomial",   2, OP_BINOM_I },
    { "Pochhammer", 2, OP_POCH_I  },
};
const IntClosed* int_closed_head(const char* h, size_t na) {
    for (size_t i = 0; i < sizeof INT_CLOSED / sizeof INT_CLOSED[0]; i++)
        if (INT_CLOSED[i].arity == na && strcmp(INT_CLOSED[i].name, h) == 0)
            return &INT_CLOSED[i];
    return NULL;
}
/* Result type of binary kernel `k` over operand types ta, tb -- the inference
 * twin of compile.c's kernel2_vals, and the two must agree.  Over an array the
 * result is an ARRAY, mirroring the unary branch and the emit-side lowering
 * (reporting a scalar would mis-size a fused loop's output buffer).  Two arrays
 * must share a rank, and pick the element arm at their common type. */
static bool kernel2_type(const NDBinaryKernel* k, CompileType ta, CompileType tb,
                         CompileType* out) {
    if (k->a0_exact_int && ta != CT_INT) return false;   /* StieltjesGamma's index */
    CompileType t = num_common(ta, tb);
    if ((int)t < 0) return false;
    if (CT_IS_ARRAY(t)) {
        bool both = CT_IS_ARRAY(ta) && CT_IS_ARRAY(tb);
        if (both && CT_RANK(ta) != CT_RANK(tb)) return false;
        CompileType ea = both ? CT_ELEM(t)
                       : CT_IS_ARRAY(ta) ? CT_ELEM(ta) : CT_ELEM(tb);
        CompileType es = both ? CT_ELEM(t) : CT_IS_ARRAY(ta) ? tb : ta;
        CompileType er = nd_binary_elem(k, ea, es);
        if ((int)er < 0) return false;
        *out = CT_ARRAY(er, CT_RANK(t));
        return true;
    }
    if (!k->cplx) {
        /* scalar narrowing kernel: KERN2_II / KERN2_RI (compile.c) */
        if (!k->to_int || t == CT_BOOL || t == CT_COMPLEX) return false;
        if (!(t == CT_INT && k->to_int_i) && !k->to_int_r) return false;
        *out = CT_INT;
        return true;
    }
    *out = (t <= CT_REAL && k->real_closed) ? CT_REAL : CT_COMPLEX;
    return true;
}

/* Integer-ONLY heads: ones with no real counterpart at all.  Unlike INT_CLOSED
 * above there is no kernel behind them to fall through to — non-integer
 * arguments simply bail, exactly as they did before.
 *
 * `*pred` distinguishes the ones that answer True/False (CT_BOOL) from the ones
 * that answer an Integer.  GCD, LCM, BitXor, BitAnd and BitOr are Flat and n-ary in the
 * interpreter, so any arity from 2 up is accepted and folded left. */
bool int_only_head(const char* h, size_t na, bool* pred) {
    *pred = false;
    if (na >= 2 && (strcmp(h, "GCD") == 0 || strcmp(h, "LCM") == 0
                    || strcmp(h, "BitXor") == 0 || strcmp(h, "BitAnd") == 0
                    || strcmp(h, "BitOr") == 0)) return true;
    if ((na == 1 || na == 2)
        && (strcmp(h, "IntegerLength") == 0 || strcmp(h, "IntegerExponent") == 0)) return true;
    if (na == 1 && (strcmp(h, "BitLength") == 0 || strcmp(h, "BitNot") == 0)) return true;
    if (na == 2 && (strcmp(h, "BitSet") == 0 || strcmp(h, "BitClear") == 0
                    || strcmp(h, "BitGet") == 0)) return true;
    if ((na == 1 || na == 2)
        && (strcmp(h, "BitShiftLeft") == 0 || strcmp(h, "BitShiftRight") == 0)) return true;
    if (na == 1 && strcmp(h, "PrimePowerQ") == 0) { *pred = true; return true; }
    if (na == 1 && strcmp(h, "PrimeQ") == 0) { *pred = true; return true; }
    if (na == 2 && strcmp(h, "CoprimeQ") == 0) { *pred = true; return true; }
    if (na == 3 && strcmp(h, "PowerMod") == 0) return true;
    if (na == 2 && (strcmp(h, "DivisorSigma") == 0 || strcmp(h, "JacobiSymbol") == 0
                    || strcmp(h, "KroneckerSymbol") == 0 || strcmp(h, "ModularInverse") == 0)) return true;
    if (na == 1 && (strcmp(h, "EulerPhi") == 0 || strcmp(h, "MoebiusMu") == 0)) return true;
    if (na == 1 && (strcmp(h, "PartitionsP") == 0 || strcmp(h, "PartitionsQ") == 0)) return true;
    if ((na == 1 && (strcmp(h, "EvenQ") == 0 || strcmp(h, "OddQ") == 0))
        || (na == 2 && strcmp(h, "Divisible") == 0)) { *pred = true; return true; }
    return false;
}

/* Peek at the argument types without emitting anything, so a head that is
 * integer-closed only on integer arguments can decline to the ordinary real
 * lowering for every other case. */
bool all_args_int(Ctx* c, Expr* const* A, size_t na) {
    for (size_t i = 0; i < na; i++) {
        CompileType t;
        if (!infer_type(c, A[i], &t) || t != CT_INT) return false;
    }
    return true;
}

bool compile_mc_infinite(const Expr* b) {
    if (b->type == EXPR_SYMBOL) return b->data.symbol.name == SYM_Infinity;
    return b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL &&
           b->data.function.head->data.symbol.name == SYM_DirectedInfinity &&
           b->data.function.arg_count == 1 &&
           b->data.function.args[0]->type == EXPR_INTEGER &&
           b->data.function.args[0]->data.integer == 1;
}

/* MemoryConstrained[body, b] has the body's type (an overrun fails the call to
 * the interpreter, which answers $Aborted); with a failexpr the two branches
 * join like If's, so array values are refused there.  The budget must be a
 * machine integer (a non-positive one fails the call at run time, and the
 * interpreter issues MemoryConstrained::ipnfm); Infinity is no constraint. */
bool compile_mc_type(Ctx* c, Expr** A, size_t na, CompileType* out) {
    CompileType tb, t0, tf;
    if (!infer_type(c, A[0], &t0)) return false;
    if (compile_mc_infinite(A[1])) { *out = t0; return true; }
    if (!infer_type(c, A[1], &tb) || tb != CT_INT) return false;
    if (na == 2) { *out = t0; return true; }
    if (!infer_type(c, A[2], &tf) || CT_NOT_SCALAR(t0) || CT_NOT_SCALAR(tf)) return false;
    *out = (t0 == tf) ? t0 : num_common(t0, tf);
    return (int)*out >= 0;
}

bool list_literal_elem_type(Ctx* c, Expr* const* A, size_t na, CompileType* et) {
    if (na == 0 || na > (1u << 16)) return false;
    CompileType t0 = (CompileType)-1;
    for (size_t i = 0; i < na; i++) {
        CompileType t;
        if (!infer_type(c, A[i], &t)) return false;
        if (t != CT_INT && t != CT_REAL && t != CT_COMPLEX) return false;
        if (i == 0) t0 = t;
        else if (t != t0) return false;
    }
    *et = t0;
    return true;
}

/* ------------------------------------------------------------------ *
 *  infer_type memo                                                    *
 * ------------------------------------------------------------------ *
 * infer_type is a recursive walk, and it is asked about the same node over and
 * over: the emitter types each operand before lowering it, exact_ints_ok types
 * every node and its arguments, and the CSE planner types every candidate.
 * Unmemoised, each of those re-walked the whole subtree, so compiling a body of
 * n nodes cost O(n * depth) -- quadratic for the long Plus/Times chains Nest,
 * D and Series produce (3201 leaves: 0.26 s, against 2 ms here).
 *
 * The answer is a function of the node and of the INFERENCE STATE: the lexical
 * scope (names, registers, types), the Slot frame of an inlined Function, the
 * flags and the inlining / fusion / vector depths, the exact-quotient permits
 * and the LinkedList guesses.  The state is serialised into a word string and
 * interned, so a memo key is (node pointer, state id) and two lookups agree
 * exactly when every input agrees.  Everything else infer_type touches is
 * either constant for the compile (argument names and types, the symbol table)
 * or a monotone cache whose content does not depend on who filled it (the
 * inlined-call table).
 *
 * A result is stored only when computing it changed nothing outside the
 * memo: c->ok stayed true, the state came back as it went in, and no counter
 * of emitted code or owned side tables moved.  A replay therefore has exactly
 * the effects the first computation had -- none.  The key node is HELD (one
 * reference) until the compile ends, so a transient node built by a lowering
 * and freed again cannot have its address recycled into a false hit; that is
 * the discipline the inlined-call cache already follows.
 *
 * MATHILDA_COMPILE_MEMO_CHECK=1 recomputes every hit and aborts on a mismatch;
 * MATHILDA_COMPILE_NO_MEMO=1 turns the memo off (for A/B comparison). */

#define IM_NOT_WRITTEN ((CompileType)-0x7ff0)   /* `*out` left untouched */
#define IM_STATE_MAX   512                      /* words; the state is bounded */

typedef struct {
    const Expr* node;     /* held; NULL = empty slot */
    uint32_t    sid;      /* interned state id */
    bool        r;        /* infer_type's return value */
    CompileType t;        /* *out afterwards, or IM_NOT_WRITTEN */
} IMSlot;

struct InferMemo {
    /* interned states: words[off[i] .. off[i] + len[i]) */
    uint64_t* words; size_t nwords, capwords;
    size_t*   st_off; uint32_t* st_len; uint64_t* st_hash;
    uint32_t  nst, capst;
    uint32_t* st_tab; uint32_t st_tabcap;     /* open addressing: state id + 1 */
    /* (node, sid) -> result */
    IMSlot*   tab; size_t cap, cnt;
};

/* The counters and flags a side effect of infer_type would move. */
typedef struct {
    size_t n; bool ok, uses_llist, pv_plain;
    int nparts, nassocs, nnatives, nvsites, ncallees, nllrefs, ncfdeps;
    int temp_top, maxreg, arr_top, arr_max, tile_top, tile_max, nlocals, ncse;
    int mgd_top, nmgd_consts, nmgd_memo;
    size_t cse_nocc;
    const Expr* bail_node;
    const char* ll_want_name; CompileType ll_want_elem;
} IMEffects;

static void im_effects(const Ctx* c, IMEffects* f) {
    memset(f, 0, sizeof *f);
    f->n = c->n; f->ok = c->ok; f->uses_llist = c->uses_llist; f->pv_plain = c->pv_plain;
    f->nparts = c->nparts; f->nassocs = c->nassocs; f->nnatives = c->nnatives;
    f->nvsites = c->nvsites; f->ncallees = c->ncallees; f->nllrefs = c->nllrefs;
    f->ncfdeps = c->ncfdeps; f->temp_top = c->temp_top; f->maxreg = c->maxreg;
    f->arr_top = c->arr_top; f->arr_max = c->arr_max; f->tile_top = c->tile_top;
    f->tile_max = c->tile_max; f->nlocals = c->nlocals; f->ncse = c->ncse;
    f->mgd_top = c->mgd_top; f->nmgd_consts = c->nmgd_consts; f->nmgd_memo = c->nmgd_memo;
    f->cse_nocc = c->cse_nocc; f->bail_node = c->bail_node;
    f->ll_want_name = c->ll_want_name; f->ll_want_elem = c->ll_want_elem;
}

static bool im_effects_eq(const IMEffects* a, const IMEffects* b) {
    return a->n == b->n && a->ok == b->ok && a->uses_llist == b->uses_llist
        && a->pv_plain == b->pv_plain && a->nparts == b->nparts && a->nassocs == b->nassocs
        && a->nnatives == b->nnatives && a->nvsites == b->nvsites
        && a->ncallees == b->ncallees && a->nllrefs == b->nllrefs && a->ncfdeps == b->ncfdeps
        && a->temp_top == b->temp_top && a->maxreg == b->maxreg && a->arr_top == b->arr_top
        && a->arr_max == b->arr_max && a->tile_top == b->tile_top && a->tile_max == b->tile_max
        && a->nlocals == b->nlocals && a->ncse == b->ncse && a->mgd_top == b->mgd_top
        && a->nmgd_consts == b->nmgd_consts && a->nmgd_memo == b->nmgd_memo
        && a->cse_nocc == b->cse_nocc && a->bail_node == b->bail_node
        && a->ll_want_name == b->ll_want_name && a->ll_want_elem == b->ll_want_elem;
}

/* Serialise every input of infer_type that can change during a compile. */
static size_t im_state(const Ctx* c, uint64_t* w) {
    size_t k = 0;
    #define IMW(x) (w[k++] = (uint64_t)(x))
    IMW(c->nscope);
    for (int i = 0; i < c->nscope; i++) {
        IMW((uintptr_t)c->scope[i].name);
        IMW(((uint64_t)(uint32_t)c->scope[i].reg << 32) | (uint32_t)(int)c->scope[i].type);
        IMW(c->scope[i].built);
    }
    IMW(c->nslot);
    for (int i = 0; i < c->nslot; i++)
        IMW(((uint64_t)(uint32_t)c->slot[i].reg << 32) | (uint32_t)(int)c->slot[i].type);
    IMW(c->flags); IMW((int64_t)c->inlining); IMW((int64_t)c->fusing);
    IMW(c->vector_mode); IMW(c->array_args); IMW((int64_t)c->inl_depth);
    IMW((int64_t)c->prec_bits); IMW(c->allow_bigint);
    IMW((int64_t)c->nexq);
    for (int i = 0; i < c->nexq && i < 16; i++) IMW((uintptr_t)c->exq_allow[i]);
    IMW((uintptr_t)c->ll_init_name); IMW((int64_t)c->nll_guess);
    for (int i = 0; i < c->nll_guess && i < 8; i++) {
        IMW((uintptr_t)c->ll_guess[i].name); IMW((int64_t)(int)c->ll_guess[i].elem);
    }
    IMW((uintptr_t)c->ll_want_name); IMW((int64_t)(int)c->ll_want_elem);
    #undef IMW
    return k;
}

static uint64_t im_hash_words(const uint64_t* w, size_t n) {
    uint64_t h = 0x9E3779B97F4A7C15u ^ (uint64_t)n;
    for (size_t i = 0; i < n; i++) {
        h ^= w[i];
        h *= 0xff51afd7ed558ccdu;
        h ^= h >> 32;
    }
    h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53u;
    return h ^ (h >> 33);
}

static uint64_t im_hash_key(const Expr* e, uint32_t sid) {
    uint64_t h = (uint64_t)(uintptr_t)e ^ ((uint64_t)sid << 40) ^ ((uint64_t)sid >> 24);
    h ^= h >> 33; h *= 0xff51afd7ed558ccdu;
    h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53u;
    return h ^ (h >> 33);
}

/* Interned id of the current state, or UINT32_MAX when out of memory. */
static uint32_t im_state_id(Ctx* c) {
    struct InferMemo* m = c->imemo;
    uint64_t w[IM_STATE_MAX];
    size_t n = im_state(c, w);
    uint64_t h = im_hash_words(w, n);
    if (m->st_tabcap) {
        uint32_t mask = m->st_tabcap - 1;
        for (uint32_t i = (uint32_t)h & mask; m->st_tab[i]; i = (i + 1) & mask) {
            uint32_t id = m->st_tab[i] - 1;
            if (m->st_hash[id] == h && m->st_len[id] == n
                && memcmp(m->words + m->st_off[id], w, n * sizeof *w) == 0) return id;
        }
    }
    /* new state */
    if (m->nwords + n > m->capwords) {
        size_t nc = m->capwords ? 2 * m->capwords : 1024;
        while (nc < m->nwords + n) nc *= 2;
        uint64_t* nw = realloc(m->words, nc * sizeof *nw);
        if (!nw) return UINT32_MAX;
        m->words = nw; m->capwords = nc;
    }
    if (m->nst == m->capst) {
        uint32_t nc = m->capst ? 2 * m->capst : 64;
        size_t* no = realloc(m->st_off, nc * sizeof *no);
        if (!no) return UINT32_MAX;
        m->st_off = no;
        uint32_t* nl = realloc(m->st_len, nc * sizeof *nl);
        if (!nl) return UINT32_MAX;
        m->st_len = nl;
        uint64_t* nh = realloc(m->st_hash, nc * sizeof *nh);
        if (!nh) return UINT32_MAX;
        m->st_hash = nh;
        m->capst = nc;
    }
    if (2 * (m->nst + 1) > m->st_tabcap) {          /* keep the table half empty */
        uint32_t nc = m->st_tabcap ? 2 * m->st_tabcap : 128;
        uint32_t* nt = calloc(nc, sizeof *nt);
        if (!nt) return UINT32_MAX;
        for (uint32_t id = 0; id < m->nst; id++) {
            uint32_t i = (uint32_t)m->st_hash[id] & (nc - 1);
            while (nt[i]) i = (i + 1) & (nc - 1);
            nt[i] = id + 1;
        }
        free(m->st_tab); m->st_tab = nt; m->st_tabcap = nc;
    }
    uint32_t id = m->nst++;
    memcpy(m->words + m->nwords, w, n * sizeof *w);
    m->st_off[id] = m->nwords; m->st_len[id] = (uint32_t)n; m->st_hash[id] = h;
    m->nwords += n;
    uint32_t mask = m->st_tabcap - 1, i = (uint32_t)h & mask;
    while (m->st_tab[i]) i = (i + 1) & mask;
    m->st_tab[i] = id + 1;
    return id;
}

static IMSlot* im_find(struct InferMemo* m, const Expr* e, uint32_t sid) {
    if (!m->cap) return NULL;
    size_t mask = m->cap - 1;
    for (size_t i = (size_t)im_hash_key(e, sid) & mask; m->tab[i].node; i = (i + 1) & mask)
        if (m->tab[i].node == e && m->tab[i].sid == sid) return &m->tab[i];
    return NULL;
}

static void im_put(struct InferMemo* m, const Expr* e, uint32_t sid, bool r, CompileType t) {
    if (2 * (m->cnt + 1) > m->cap) {
        size_t nc = m->cap ? 2 * m->cap : 256;
        IMSlot* nt = calloc(nc, sizeof *nt);
        if (!nt) return;                          /* no memo is still correct */
        for (size_t j = 0; j < m->cap; j++) {
            if (!m->tab[j].node) continue;
            size_t i = (size_t)im_hash_key(m->tab[j].node, m->tab[j].sid) & (nc - 1);
            while (nt[i].node) i = (i + 1) & (nc - 1);
            nt[i] = m->tab[j];
        }
        free(m->tab); m->tab = nt; m->cap = nc;
    }
    size_t mask = m->cap - 1, i = (size_t)im_hash_key(e, sid) & mask;
    while (m->tab[i].node) i = (i + 1) & mask;
    m->tab[i].node = expr_copy((Expr*)e);         /* held: see above */
    m->tab[i].sid = sid; m->tab[i].r = r; m->tab[i].t = t;
    m->cnt++;
}

void infer_memo_free(Ctx* c) {
    struct InferMemo* m = c->imemo;
    if (!m) return;
    for (size_t j = 0; j < m->cap; j++)
        if (m->tab[j].node) expr_free((Expr*)m->tab[j].node);
    free(m->tab); free(m->words); free(m->st_off); free(m->st_len);
    free(m->st_hash); free(m->st_tab); free(m);
    c->imemo = NULL;
}

/* 0 = unread, 1 = off, 2 = on */
static int im_env_flag(int* cache, const char* name) {
    if (!*cache) { const char* v = getenv(name); *cache = (v && *v && *v != '0') ? 2 : 1; }
    return *cache == 2;
}

static bool infer_type_core(Ctx* c, const Expr* e, CompileType* out);

bool infer_type(Ctx* c, const Expr* e, CompileType* out) {
    static int env_off = 0, env_check = 0;
    /* Leaves are O(1) to type; only calls are worth a slot.  Nothing is
     * recorded on a failing compile (c->ok false): its answers are moot. */
    if (!e || e->type != EXPR_FUNCTION || !c->ok || im_env_flag(&env_off, "MATHILDA_COMPILE_NO_MEMO"))
        return infer_type_core(c, e, out);
    if (!c->imemo) {
        c->imemo = calloc(1, sizeof *c->imemo);
        if (!c->imemo) return infer_type_core(c, e, out);
    }
    uint32_t sid = im_state_id(c);
    if (sid == UINT32_MAX) return infer_type_core(c, e, out);
    IMSlot* hit = im_find(c->imemo, e, sid);
    if (hit) {
        bool r = hit->r; CompileType t = hit->t;
        if (im_env_flag(&env_check, "MATHILDA_COMPILE_MEMO_CHECK")) {
            IMEffects pre, post;
            im_effects(c, &pre);
            CompileType t2 = IM_NOT_WRITTEN;
            bool r2 = infer_type_core(c, e, &t2);
            im_effects(c, &post);
            if (r2 != r || t2 != t || !im_effects_eq(&pre, &post) || im_state_id(c) != sid) {
                fprintf(stderr, "compile memo check failed: memo (%d, %d) recomputed (%d, %d)\n",
                        (int)r, (int)t, (int)r2, (int)t2);
                abort();
            }
        }
        if (t != IM_NOT_WRITTEN) *out = t;
        return r;
    }
    IMEffects pre, post;
    im_effects(c, &pre);
    CompileType t = IM_NOT_WRITTEN;
    bool r = infer_type_core(c, e, &t);
    im_effects(c, &post);
    /* c->imemo may have been created by a nested call only if it was NULL --
     * it was not; it is never freed mid-compile. */
    if (im_effects_eq(&pre, &post) && im_state_id(c) == sid)
        im_put(c->imemo, e, sid, r, t);
    if (t != IM_NOT_WRITTEN) *out = t;
    return r;
}

/* The inference itself.  Recursive calls go through infer_type, so every
 * subtree is memoised on the way. */
static bool infer_type_core(Ctx* c, const Expr* e, CompileType* out) {
    if (!e) return false;
    Slot imm; CompileType lt;
    if (literal(e, &imm, &lt)) { *out = lt; return true; }
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        CompileType st; if (scope_find(c, nm, &st, NULL) >= 0) { *out = st; return true; }
        int k = arg_find(c, nm);
        if (k >= 0) { *out = c->arg_types[k]; return true; }
        if (nm == SYM_True || nm == SYM_False) { *out = CT_BOOL; return true; }
        if (nm == SYM_I) { *out = CT_COMPLEX; return true; }
        double cv; if (named_const(nm, &cv)) { *out = CT_REAL; return true; }
        Slot gi; CompileType gt;
        if (global_const(c, nm, &gi, &gt)) { *out = gt; return true; }
        if (llist_global_type(c, nm, out)) return true;        /* a global LinkedList */
        return false;
    }
    /* An applied InterpolatingFunction (compile_interp.c), before the
     * symbol-head gate: its head is the object, or a global holding one. */
    { CompileType it; if (e->type == EXPR_FUNCTION && try_infer_ifn(c, e, &it)) { *out = it; return true; } }
    /* A call of a user definition or a pure function, inlined (compile.c). */
    if (e->type == EXPR_FUNCTION) {
        const Expr* inl = compile_inline_user_call(c, e);
        if (inl) {
            if (c->inl_depth >= 8) return false;
            c->inl_depth++;
            bool ok = infer_type(c, inl, out);
            c->inl_depth--;
            return ok;
        }
    }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    Expr** A = e->data.function.args; size_t na = e->data.function.arg_count;
    /* Slot[k] inside an inlined Function[body].  An index past the bound frame
     * falls through and fails, which is right: the interpreter would leave that
     * Slot unsubstituted, so its answer is not a machine number either. */
    if (h == SYM_Slot) { int k = fn_slot_index(c, A, na); if (k >= 0) { *out = c->slot[k].type; return true; } }
    /* Norm[{e1,...}, p] over a List literal -> scalar arithmetic: type the same
     * expansion emit_node lowers, so the two passes agree.  A declared-array
     * operand yields NULL and drops through to the array/reduction branches. */
    if (h == SYM_Norm) {
        Expr* ex = norm_try_expand(e);
        if (ex) { bool ok = infer_type(c, ex, out); expr_free(ex); return ok; }
    }
    if (h == SYM_Multinomial) {   /* product of Binomials (multinomial_try_expand) */
        Expr* ex = multinomial_try_expand(e);
        if (ex) { bool ok = infer_type(c, ex, out); expr_free(ex); return ok; }
    }
    if (h == SYM_Power) {         /* E^x lowers as Exp[x] (compile_e_power_as_exp) */
        Expr* ex = compile_e_power_as_exp(e);
        if (ex) { bool ok = infer_type(c, ex, out); expr_free(ex); return ok; }
    }
    /* Association read ops (B1): typed by the shared resolver.  Returns false for
     * a non-association Length/Values so the array branch below still handles it. */
    { CompileType at; if (try_infer_assoc(c, h, A, na, &at)) { *out = at; return true; } }
    { CompileType lt; if (try_infer_llist(c, h, A, na, &lt)) { *out = lt; return true; } }
    { CompileType pt; if (try_infer_pvec(c, h, A, na, &pt)) { *out = pt; return true; } }
    CompileType ta, tb;
    #define IT(idx, dst) do { if (!infer_type(c, A[idx], &dst)) return false; } while (0)
    if (h == SYM_Plus || h == SYM_Times) {
        if (na == 0) { *out = CT_INT; return true; }
        IT(0, ta); for (size_t i = 1; i < na; i++) { IT(i, tb); ta = num_common(ta, tb); if ((int)ta < 0) return false; }
        *out = ta; return true;
    }
    if (h == SYM_Subtract && na == 2) { IT(0, ta); IT(1, tb); ta = num_common(ta, tb); if ((int)ta < 0) return false; *out = ta; return true; }
    if (h == SYM_Minus && na == 1)    { IT(0, ta); if (ta == CT_BOOL) return false; *out = ta; return true; }
    if (h == SYM_Divide && na == 2)   { IT(0, ta); IT(1, tb); ta = num_common(ta, tb); if ((int)ta < 0) return false; if (ta < CT_REAL) ta = CT_REAL; *out = ta; return true; }
    if ((h == SYM_Mod || h == SYM_Quotient) && na == 2) {
        IT(0, ta); IT(1, tb);
        /* An array operand is the registered binary kernel's business.  Both
         * heads have exact int64 arms and no complex one, so this branch used
         * to be the end of the road for them: Mod[x, 3] compiled and
         * Mod[v, 3] did not, and being outside the subset costs the whole
         * body, not just the Mod. */
        if (CT_IS_ARRAY(ta) || CT_IS_ARRAY(tb)) {
            if (CT_IS_ARRAY(ta) && CT_IS_ARRAY(tb)) return false;
            SymbolDef* dk = symtab_lookup(h);
            const NDBinaryKernel* kb = dk ? (const NDBinaryKernel*)dk->ndarray_binary_kernel : NULL;
            CompileType ea = CT_IS_ARRAY(ta) ? CT_ELEM(ta) : CT_ELEM(tb);
            CompileType es = CT_IS_ARRAY(ta) ? tb : ta;
            CompileType er = nd_binary_elem(kb, ea, es);
            if ((int)er < 0) return false;
            *out = CT_ARRAY(er, CT_RANK(CT_IS_ARRAY(ta) ? ta : tb));
            return true;
        }
        if (ta == CT_INT && tb == CT_INT) { *out = CT_INT; return true; }
        if (ta <= CT_REAL && tb <= CT_REAL && ta != CT_BOOL && tb != CT_BOOL) {
            /* Real Mod/Quotient: the interpreter evaluates both (Mod[2.5,1.2] is
             * 0.1, Quotient[7.5,2.] is 3), so declining here would drop a whole
             * body to the interpreter over an operation we can do. */
            *out = (h[0] == 'M') ? CT_REAL : CT_INT;
            return true;
        }
        return false;
    }
    if (h == SYM_Power && na == 2) {
        IT(0, ta);
        if (A[1]->type == EXPR_INTEGER) {
            CompileType el = elem_of(ta);
            CompileType res = (el == CT_INT && A[1]->data.integer >= 0)
                            ? CT_INT : (el == CT_COMPLEX ? CT_COMPLEX : CT_REAL);
            *out = arr_like(ta, res); return true;
        }
        int64_t rn, rd;
        if (is_rational(A[1], &rn, &rd) && rd == 2 && (rn == 1 || rn == -1)) {
            *out = arr_like(ta, elem_of(ta) == CT_COMPLEX ? CT_COMPLEX : CT_REAL);
            return true;
        }
        IT(1, tb); ta = num_common(ta, tb); if ((int)ta < 0) return false;
        /* Integer base and integer exponent stay INTEGER, even though the
         * exponent's sign is only known per call: `2^n` is the Integer 1024 at
         * n = 10, and answering 1024. would be the wrong head.  OP_POW_II
         * abandons the call when the exponent turns out negative, because 2^-3
         * is the Rational 1/8 and no machine type holds it. */
        if (ta == CT_INT) { *out = CT_INT; return true; }
        if (ta < CT_REAL) ta = CT_REAL;
        *out = ta;
        return true;
    }
    uint16_t or_, oc_;
    if (na == 1 && (unary_math(h, &or_, &oc_) || h == SYM_Tanh)) {
        IT(0, ta);
        *out = arr_like(ta, elem_of(ta) == CT_COMPLEX ? CT_COMPLEX : CT_REAL);
        return true;
    }
    if (h == SYM_Log && na == 2) {
        IT(0, ta); IT(1, tb); ta = num_common(ta, tb);
        if ((int)ta < 0) return false;
        *out = arr_like(ta, elem_of(ta) == CT_COMPLEX ? CT_COMPLEX : CT_REAL);
        return true;
    }
    /* Projections: the result is real even for a complex operand, and over an
     * array that means a REAL-element array, not an array of the operand's own
     * element type.  Getting this wrong is invisible while each operation is
     * delegated to the ND layer (which decides the result dtype itself), and
     * becomes a wrong answer the moment a fused loop allocates the output buffer
     * from this type instead. */
    if (h == SYM_Abs && na == 1) {
        IT(0, ta);
        if (CT_IS_ARRAY(ta)) {
            CompileType el = CT_ELEM(ta) == CT_COMPLEX ? CT_REAL : CT_ELEM(ta);
            *out = CT_ARRAY(el, CT_RANK(ta)); return true;
        }
        *out = ta == CT_COMPLEX ? CT_REAL : ta; return true;
    }
    /* Integer-closed heads on integer arguments (see INT_CLOSED).  Must be tested
     * BEFORE the generic kernel dispatch below: each of these HAS a registered
     * real kernel, and reaching it first is exactly how `Binomial[7,3]` came back
     * as 35. instead of 35. */
    if (int_closed_head(h, na) && all_args_int(c, A, na)) { *out = CT_INT; return true; }
    /* Integer-ONLY heads: no real counterpart, so they exist over CT_INT or not
     * at all.  The three predicates answer True/False, hence CT_BOOL. */
    {
        bool pred = false;
        if (int_only_head(h, na, &pred) && all_args_int(c, A, na)) {
            *out = pred ? CT_BOOL : CT_INT; return true;
        }
    }
    /* Sign of a real is the INTEGER -1, 0 or 1 — `Sign[-2.5]` is `-1`, not
     * `-1.` — so the result type is CT_INT, not the argument's type.  Sign of a
     * complex is z/|z|, which is genuinely complex. */
    if (h == SYM_Sign && na == 1) {
        IT(0, ta);
        if (CT_IS_ARRAY(ta)) return infer_arr_unary(c, h, ta, out);
        *out = (ta == CT_COMPLEX) ? CT_COMPLEX : CT_INT;
        return true;
    }
    if ((h == SYM_Floor || h == SYM_Ceiling || h == SYM_Round
         || h == SYM_IntegerPart) && na == 1) {
        IT(0, ta);
        /* The ARRAY case used to `return false` here, so a narrowing head could
         * only ever be a whole compiled body and never a subexpression:
         * Total[Floor[v]] had no inferable type.  It now reports what the
         * kernel will really produce, which for these four is an int64 buffer
         * — the same answer emit_arr_unary reaches. */
        if (CT_IS_ARRAY(ta)) return infer_arr_unary(c, h, ta, out);
        *out = CT_INT; return true; }
    if (h == SYM_N && na == 1) {             /* N of a machine number (emit_mathfn) */
        IT(0, ta);
        if (CT_IS_ARRAY(ta)) {
            if (CT_ELEM(ta) == CT_INT) { *out = CT_ARRAY(CT_REAL, CT_RANK(ta)); return true; }
            if (CT_ELEM(ta) == CT_REAL || CT_ELEM(ta) == CT_COMPLEX) { *out = ta; return true; }
            return false;
        }
        if (ta == CT_INT) { *out = CT_REAL; return true; }
        if (ta == CT_REAL || ta == CT_COMPLEX) { *out = ta; return true; }
        return false;
    }
    if ((h == SYM_Re || h == SYM_Im || h == SYM_Arg) && na == 1) {
        IT(0, ta);
        if (ta == CT_BOOL) return false;
        /* Over the integers all three stay integral: Re is the value, Im is 0,
         * and Arg is 0 (or Pi, which ARG_I hands back to the interpreter). */
        if (ta == CT_INT) { *out = CT_INT; return true; }
        *out = CT_IS_ARRAY(ta) ? CT_ARRAY(CT_REAL, CT_RANK(ta)) : CT_REAL;
        return true;
    }
    /* FractionalPart of an integer is the Integer 0, not 0. */
    if (h == SYM_FractionalPart && na == 1) {
        IT(0, ta);
        if (ta == CT_INT) { *out = CT_INT; return true; }
        if (CT_IS_ARRAY(ta) || ta == CT_BOOL) return false;
        *out = ta; return true;
    }
    if (h == SYM_Conjugate && na == 1) { IT(0, ta); *out = ta; return true; }
    if ((h == SYM_HypergeometricPFQ || h == SYM_HypergeometricPFQRegularized) && na == 3) {
        const Expr* la = A[0];
        const Expr* lb = A[1];
        if (la->type != EXPR_FUNCTION || la->data.function.head->type != EXPR_SYMBOL
            || la->data.function.head->data.symbol.name != SYM_List
            || lb->type != EXPR_FUNCTION || lb->data.function.head->type != EXPR_SYMBOL
            || lb->data.function.head->data.symbol.name != SYM_List) return false;
        size_t np = la->data.function.arg_count, nq = lb->data.function.arg_count;
        if (np + nq + 2 > KERNN_MAX_OPERANDS) return false;
        for (size_t i = 0; i < np; i++) {
            CompileType t;
            if (!infer_type(c, la->data.function.args[i], &t) || CT_IS_ARRAY(t) || t == CT_BOOL) return false;
        }
        for (size_t j = 0; j < nq; j++) {
            CompileType t;
            if (!infer_type(c, lb->data.function.args[j], &t) || CT_IS_ARRAY(t) || t == CT_BOOL) return false;
        }
        /* z a scalar or an ARRAY: the head threads over z (a buffer z is
         * what its builtin maps), and the fused loop feeds it as a tile. */
        IT(2, ta);
        CompileType ez = CT_IS_ARRAY(ta) ? CT_ELEM(ta) : ta;
        if (ez == CT_BOOL) return false;
        /* Complex anywhere -> the kernel's complex arm (OP_KERNN_C). */
        bool cx = (ez == CT_COMPLEX);
        for (size_t i = 0; i < np && !cx; i++) {
            CompileType t; infer_type(c, la->data.function.args[i], &t); cx = (t == CT_COMPLEX);
        }
        for (size_t j = 0; j < nq && !cx; j++) {
            CompileType t; infer_type(c, lb->data.function.args[j], &t); cx = (t == CT_COMPLEX);
        }
        CompileType et = cx ? CT_COMPLEX : CT_REAL;
        *out = CT_IS_ARRAY(ta) ? CT_ARRAY(et, CT_RANK(ta)) : et;
        return true;
    }
    /* WeierstrassP / PPrime / Zeta / Sigma [u, {g2, g3}]: a literal two-element
     * List of scalar invariants, u a scalar or an ARRAY (the head threads over
     * u; the fused loop feeds it as a tile). Real invariants at real u give a
     * real value; complex anywhere -> complex. */
    if ((h == SYM_WeierstrassP || h == SYM_WeierstrassPPrime || h == SYM_WeierstrassZeta ||
         h == SYM_WeierstrassSigma) && na == 2) {
        const Expr* L = A[1];
        if (L->type != EXPR_FUNCTION || L->data.function.head->type != EXPR_SYMBOL ||
            L->data.function.head->data.symbol.name != SYM_List || L->data.function.arg_count != 2)
            return false;
        CompileType t2, t3, tu;
        if (!infer_type(c, L->data.function.args[0], &t2) ||
            !infer_type(c, L->data.function.args[1], &t3)) return false;
        if (CT_IS_ARRAY(t2) || CT_IS_ARRAY(t3) || t2 == CT_BOOL || t3 == CT_BOOL) return false;
        IT(0, tu);
        CompileType eu = CT_IS_ARRAY(tu) ? CT_ELEM(tu) : tu;
        if (eu == CT_BOOL) return false;
        bool cx = eu == CT_COMPLEX || t2 == CT_COMPLEX || t3 == CT_COMPLEX;
        CompileType et = cx ? CT_COMPLEX : CT_REAL;
        *out = CT_IS_ARRAY(tu) ? CT_ARRAY(et, CT_RANK(tu)) : et;
        return true;
    }
    /* DirichletL[k, j, s]: scalar integer labels k, j; s a scalar or an ARRAY
     * (DirichletL is Listable; the fused loop feeds s as a tile). The value is
     * real only for a real character at real s -- decidable at compile time
     * only from literal labels, so anything else is typed Complex (a Real slot
     * would make every complex-character call bail to the interpreter). */
    if (h == SYM_DirichletL && na == 3) {
        CompileType tk, tj, ts;
        IT(0, tk); IT(1, tj); IT(2, ts);
        if (CT_IS_ARRAY(tk) || CT_IS_ARRAY(tj) || tk == CT_BOOL || tj == CT_BOOL
            || tk == CT_COMPLEX || tj == CT_COMPLEX) return false;
        CompileType es = CT_IS_ARRAY(ts) ? CT_ELEM(ts) : ts;
        if (es == CT_BOOL) return false;
        bool cx = (es == CT_COMPLEX) || !dch_labels_real(A[0], A[1]);
        CompileType et = cx ? CT_COMPLEX : CT_REAL;
        *out = CT_IS_ARRAY(ts) ? CT_ARRAY(et, CT_RANK(ts)) : et;
        return true;
    }
    /* MeijerG: parameter Lists of scalars, z scalar -- or a real/complex ARRAY,
     * over which MeijerG threads (the fused loop then feeds z as a tile; see
     * the emitter). Complex anywhere -> complex. */
    if (h == SYM_MeijerG && (na == 3 || na == 4)) {
        size_t cnt = 0;
        bool cx = false;
        for (int s = 0; s < 2; s++) {
            const Expr* L = A[s];
            if (L->type != EXPR_FUNCTION || L->data.function.head->type != EXPR_SYMBOL
                || L->data.function.head->data.symbol.name != SYM_List
                || L->data.function.arg_count != 2) return false;
            for (int t = 0; t < 2; t++) {
                const Expr* G = L->data.function.args[t];
                if (G->type != EXPR_FUNCTION || G->data.function.head->type != EXPR_SYMBOL
                    || G->data.function.head->data.symbol.name != SYM_List) return false;
                for (size_t i = 0; i < G->data.function.arg_count; i++) {
                    CompileType ty;
                    if (!infer_type(c, G->data.function.args[i], &ty) || CT_IS_ARRAY(ty)
                        || ty == CT_BOOL) return false;
                    cx |= (ty == CT_COMPLEX);
                    cnt++;
                }
            }
        }
        if (cnt + 3 > KERNN_MAX_OPERANDS) return false;
        if (na == 4) {
            CompileType tr;
            if (!infer_type(c, A[3], &tr) || CT_IS_ARRAY(tr) || tr == CT_BOOL || tr == CT_COMPLEX)
                return false;
        }
        CompileType tz;
        IT(2, tz);
        if (tz == CT_BOOL) return false;
        if (CT_IS_ARRAY(tz)) {
            CompileType ez = CT_ELEM(tz);
            if (ez == CT_BOOL) return false;
            *out = CT_ARRAY((cx || ez == CT_COMPLEX) ? CT_COMPLEX : CT_REAL, CT_RANK(tz));
            return true;
        }
        *out = (cx || tz == CT_COMPLEX) ? CT_COMPLEX : CT_REAL;
        return true;
    }
    if (h == SYM_Boole && na == 1) {
        /* Boole[b]: a truth value -> the exact Integer 1/0.  Only a Boolean
         * operand lowers -- the interpreter leaves Boole[5] unevaluated, so a
         * numeric operand must bail rather than answer.  A rank-1 bool array
         * maps the scalar arm over the buffer (an int64 result, as Boole of a
         * packed bool List gives); see the emitter. */
        IT(0, ta);
        if (CT_IS_ARRAY(ta)) return infer_elementwise_over_array(c, h, A[0], out);
        if (ta != CT_BOOL) return false;
        *out = CT_INT; return true;
    }
    if (na == 1 && (h == SYM_Positive || h == SYM_Negative
                    || h == SYM_NonNegative || h == SYM_NonPositive)) {
        /* The sign predicates: a compare against zero for a real or integer
         * operand (see emit_logic); a rank-1 array applies that per element
         * into a bool buffer, as the interpreter's buffer path answers. */
        IT(0, ta);
        if (CT_IS_ARRAY(ta)) return infer_elementwise_over_array(c, h, A[0], out);
        if (ta != CT_INT && ta != CT_REAL) return false;
        *out = CT_BOOL; return true;
    }
    if (h == SYM_UnitStep && na >= 1) {
        /* One array argument is the kernel's business, not the product-of-
         * comparisons lowering below: UnitStep's kernel is narrowing-only (no
         * real and no complex arm at all), so before this the array form had
         * no lowering and took the whole body down with it. */
        if (na == 1) { IT(0, ta); if (CT_IS_ARRAY(ta)) return infer_arr_unary(c, h, ta, out); }
        for (size_t i = 0; i < na; i++) { IT(i, ta); if (CT_IS_ARRAY(ta) || ta == CT_BOOL) return false; }
        *out = CT_INT; return true;                    /* UnitStep[0.5] is 1, not 1. */
    }
    if (h == SYM_Unitize && (na == 1 || na == 2)) {
        /* Unitize answers with an exact Integer 0/1 (Unitize[2.5] is 1, not
         * 1.), so CT_INT. One array argument routes to the narrowing kernel;
         * Unitize[v, dx] maps the scalar lowering over a rank-1 buffer. The
         * threshold is a real-valued scalar (guarded > 0 at run time). */
        IT(0, ta);
        if (na == 1 && CT_IS_ARRAY(ta)) return infer_arr_unary(c, h, ta, out);
        if (na == 2) {
            IT(1, tb);
            if (CT_IS_ARRAY(tb) || tb == CT_BOOL || tb == CT_COMPLEX) return false;
            if (CT_IS_ARRAY(ta)) {
                /* Unitize[v, dx]: the registered binary narrowing kernel (the
                 * same one the packed surface runs), like Mod / Quotient. */
                SymbolDef* dk = symtab_lookup(h);
                const NDBinaryKernel* kb = dk ? (const NDBinaryKernel*)dk->ndarray_binary_kernel : NULL;
                CompileType er = nd_binary_elem(kb, CT_ELEM(ta), tb);
                if ((int)er < 0) return false;
                *out = CT_ARRAY(er, CT_RANK(ta));
                return true;
            }
        }
        if (ta == CT_BOOL) return false;
        *out = CT_INT; return true;
    }
    if (h == SYM_UnitBox && na == 1) {
        /* Single-argument box (UnitBox[x, y] takes the generic binary narrowing
         * kernel, KERN2_RI / KERN2_II). An array argument routes to the narrowing
         * kernel; a scalar lowers to the pair of comparisons in the emitter and
         * answers with an exact Integer 0/1, so CT_INT like UnitStep. */
        IT(0, ta);
        if (CT_IS_ARRAY(ta)) return infer_arr_unary(c, h, ta, out);
        if (ta == CT_BOOL || ta == CT_COMPLEX) return false;
        *out = CT_INT; return true;                    /* UnitBox[0.5] is 1, not 1. */
    }
    if (h == SYM_Chop && (na == 1 || na == 2)) {
        IT(0, ta);
        /* A rank-1 array maps the scalar lowering over the buffer (see emit). */
        if (CT_IS_ARRAY(ta))
            return CT_RANK(ta) == 1 ? infer_elem_over_array(c, h, A, na, out) : false;
        if (ta == CT_BOOL || ta == CT_COMPLEX) return false;
        /* The tolerance is any real-valued scalar operand: a machine literal,
         * an exact one (`10^-6`, `1/1000`, a bigint -- literal() and the Power
         * lowering already carry those into a real slot, and the optimiser
         * folds a constant one), or a runtime argument. */
        if (na == 2) {
            IT(1, tb);
            if (CT_IS_ARRAY(tb) || tb == CT_BOOL || tb == CT_COMPLEX) return false;
        }
        *out = ta;   /* CT_INT -> identity; CT_REAL -> Real */
        return true;
    }
    if (h == SYM_Clip && na == 1) {          /* default bounds {-1, 1} */
        IT(0, ta);
        if (CT_IS_ARRAY(ta))
            return CT_RANK(ta) == 1 ? infer_elem_over_array(c, h, A, na, out) : false;
        if (ta == CT_BOOL || ta == CT_COMPLEX) return false;
        *out = CT_REAL; return true;
    }
    if ((h == SYM_Clip || h == SYM_Rescale) && na == 2) {
        /* A rank-1 array first arg maps the scalar lowering over the buffer. */
        { CompileType ta0; if (infer_type(c, A[0], &ta0) && CT_IS_ARRAY(ta0))
            return CT_RANK(ta0) == 1 ? infer_elem_over_array(c, h, A, na, out) : false; }
        const Expr* bnd = A[1];
        if (bnd->type != EXPR_FUNCTION || bnd->data.function.head->type != EXPR_SYMBOL
            || bnd->data.function.head->data.symbol.name != SYM_List
            || bnd->data.function.arg_count != 2) return false;
        IT(0, ta);
        CompileType tl, tu;
        if (!infer_type(c, bnd->data.function.args[0], &tl)
            || !infer_type(c, bnd->data.function.args[1], &tu)) return false;
        if (tl != CT_REAL || tu != CT_REAL || CT_IS_ARRAY(ta) || ta == CT_BOOL) return false;
        /* Rescale carries a complex argument through; Clip cannot (Min/Max need
         * an order, and the interpreter leaves complex Clip unevaluated). */
        if (ta == CT_COMPLEX) {
            if (h[0] == 'C') return false;
            *out = CT_COMPLEX; return true;
        }
        *out = CT_REAL; return true;
    }
    /* Max / Min over SCALARS fold pairwise.  An array operand is a different
     * operation entirely -- Max[v] is the largest ELEMENT, and Max[v, 3] is the
     * largest of the flattened whole -- so every array spelling is refused
     * here and left to the delegated reduction below (na == 1) or to the
     * interpreter (na >= 2).
     *
     * Refusing it is a CORRECTNESS fix, not a coverage one.  The pairwise fold
     * used to accept an array unchecked, so `Max[v]` lowered to the identity
     * (an empty fold returns its accumulator) and
     *     Compile[{{v, _Real, 1}}, Max[v] + 1.][{3., 1., 7., 2.}]
     * answered {4., 2., 8., 3.} where the interpreter answers 8.  Alone,
     * `Max[v]` happened to be rejected downstream, which is why nothing had
     * noticed: the wrong answer needed the head to appear inside a larger
     * expression.  Found by tools/compile_coverage.py on 2026-08-02. */
    if ((h == SYM_Max || h == SYM_Min) && na >= 2) {
        IT(0, ta);
        if (CT_IS_ARRAY(ta)) return false;
        for (size_t i = 1; i < na; i++) {
            IT(i, tb);
            if (CT_IS_ARRAY(tb)) return false;
            ta = num_common(ta, tb);
            if ((int)ta < 0 || ta == CT_COMPLEX) return false;
        }
        *out = ta; return true;
    }
    if ((h == SYM_Max || h == SYM_Min) && na == 1) {
        IT(0, ta);
        if (!CT_IS_ARRAY(ta)) { *out = ta; return true; }   /* Max[x] is x */
        /* falls through to the delegated-reduction block below */
    }
    if (h == SYM_ArcTan) {
        if (na == 1) {
            IT(0, ta);
            *out = arr_like(ta, elem_of(ta) == CT_COMPLEX ? CT_COMPLEX : CT_REAL);
            return true;
        }
        if (na == 2) {
            IT(0, ta); IT(1, tb); ta = num_common(ta, tb);
            if ((int)ta < 0) return false;
            *out = arr_like(ta, CT_REAL);
            return true;
        }
        return false;
    }
    if (na == 2 && (h == SYM_Less || h == SYM_LessEqual || h == SYM_Greater || h == SYM_GreaterEqual || h == SYM_Equal || h == SYM_Unequal)) { *out = CT_BOOL; return true; }
    /* Order[a,b] is the canonical comparison {1,0,-1}: always the INTEGER, like
     * Sign.  Only ordered scalars (Integer/Real, unified) compile; complex,
     * boolean and array args fall back to the interpreter. */
    /* KroneckerDelta[x1, ..., xn] of numbers: the exact Integer 1 when every
     * pair is Equal (KroneckerDelta[x] compares with 0), else 0 -- the
     * builtin's answer.  It is NOT Listable, so an array argument is a whole-
     * value comparison, not an element-wise one: arrays and Booleans bail. */
    if (na >= 1 && na <= 8 && h == SYM_KroneckerDelta) {
        for (size_t i = 0; i < na; i++) {
            CompileType t;
            if (!infer_type(c, A[i], &t) || t == CT_BOOL || CT_IS_ARRAY(t)) return false;
        }
        *out = CT_INT; return true;
    }
    if (na == 2 && h == SYM_Order) { IT(0, ta); IT(1, tb); ta = num_common(ta, tb); if ((int)ta < 0 || ta == CT_COMPLEX || CT_IS_ARRAY(ta)) return false; *out = CT_INT; return true; }
    if (h == SYM_And || h == SYM_Or || h == SYM_Xor || h == SYM_Not) { *out = CT_BOOL; return true; }
    if (h == SYM_MemoryConstrained && (na == 2 || na == 3)) return compile_mc_type(c, A, na, out);
    if (h == SYM_If && na == 3) {
        CompileType tt, te; if (!infer_type(c, A[1], &tt) || !infer_type(c, A[2], &te)) return false;
        if (ct_has_value_semantics(tt) || ct_has_value_semantics(te)) return false;   /* no value joins of handles */
        if (tt == te) { *out = tt; return true; }
        *out = num_common(tt, te); return (int)*out >= 0;
    }
    /* Which / Switch / Piecewise: the ladder's result type, computed the same way
     * emit_ctrl does (shared collect_ladder), so the two cannot disagree. */
    if (h == SYM_Which || h == SYM_Switch || h == SYM_Piecewise) {
        int nr; bool hd; CompileType rt;
        if (!collect_ladder(c, h, A, na, NULL, &nr, &hd, &rt) || CT_NOT_SCALAR(rt)) return false;
        *out = rt; return true;
    }
    if ((h == SYM_Sum || h == SYM_Product) && na == 2) {
        LoopSpec s;
        /* s.var != NULL: the interpreter's Sum/Product reject a bare count
         * ({n}), so the compiled path must reject it too — only Do accepts it. */
        if (!loop_spec_parse(A[1], &s) || !s.var || !loop_spec_int_bounds(c, &s)
            || c->nscope >= CTX_MAX_SCOPE) return false;
        c->scope[c->nscope].name = s.var;
        c->scope[c->nscope].reg = 0; c->scope[c->nscope].type = CT_INT; c->nscope++;
        CompileType T; bool okT = infer_type(c, A[0], &T);
        c->nscope--;
        if (!okT || T == CT_BOOL) return false;
        *out = T; return true;
    }
    if (h == SYM_CompoundExpression && na >= 1) return infer_type(c, A[na - 1], out);
    if ((h == SYM_With || (h == SYM_Module || h == SYM_Block)) && na == 2) {
        const Expr* L = A[0];
        if (L->type != EXPR_FUNCTION || L->data.function.head->type != EXPR_SYMBOL
            || L->data.function.head->data.symbol.name != SYM_List
            || L->data.function.arg_count == 0
            || (int)(c->nscope + L->data.function.arg_count) > CTX_MAX_SCOPE) return false;
        int pushed = 0;
        CompileType utypes[64];
        bool infer_locals = (c->flags & COMPILE_INFER_LOCALS) && (h == SYM_Module || h == SYM_Block);
        if (infer_locals && (L->data.function.arg_count > 64 ||
                             !module_uninit_local_types(c, L, A[1], utypes))) return false;
        if (!infer_locals && (h == SYM_Module || h == SYM_Block) && L->data.function.arg_count <= 64 &&
            module_local_types_opportunistic(c, L, A[1], utypes))
            infer_locals = true;              /* the emitter's choice, exactly */
        for (size_t i = 0; i < L->data.function.arg_count; i++) {
            const Expr* spec = L->data.function.args[i];
            const char* vname = NULL; CompileType vt = CT_REAL;
            if (spec->type == EXPR_SYMBOL) { vname = spec->data.symbol.name; if (infer_locals) vt = utypes[i]; }
            else if (spec->type == EXPR_FUNCTION && spec->data.function.head->type == EXPR_SYMBOL
                     && spec->data.function.head->data.symbol.name == SYM_Set
                     && spec->data.function.arg_count == 2 && spec->data.function.args[0]->type == EXPR_SYMBOL) {
                vname = spec->data.function.args[0]->data.symbol.name;
                const char* saved_init = c->ll_init_name;
                c->ll_init_name = vname;      /* LinkedList[] takes this local's guess */
                bool okv = infer_type(c, spec->data.function.args[1], &vt);
                c->ll_init_name = saved_init;
                if (!okv) { c->nscope -= pushed; return false; }
            } else { c->nscope -= pushed; return false; }
            c->scope[c->nscope].name = vname; c->scope[c->nscope].reg = 0; c->scope[c->nscope].type = vt;
            c->nscope++; pushed++;
        }
        bool okb = infer_type(c, A[1], out);
        c->nscope -= pushed; return okb;
    }
    if ((h == SYM_Set || h == SYM_AddTo || h == SYM_SubtractFrom
         || h == SYM_TimesBy || h == SYM_DivideBy) && na == 2
        && A[0]->type == EXPR_SYMBOL) {
        CompileType vt; if (scope_find(c, A[0]->data.symbol.name, &vt, NULL) < 0) return false; *out = vt; return true;
    }
    /* List assignment {a, b, ...} = rhs: only a rank-1 RHS destructuring into
     * flat scalar locals of its element type is lowered.  A scalar RHS does
     * not thread ({a, b} = c is Set::shape in the interpreter), so it is
     * non-compilable and the body bails, matching emit_ctrl. */
    if (h == SYM_Set && na == 2 && A[0]->type == EXPR_FUNCTION
        && A[0]->data.function.head->type == EXPR_SYMBOL
        && A[0]->data.function.head->data.symbol.name == SYM_List) {
        CompileType vt;
        if (!infer_type(c, A[1], &vt)) return false;
        if (!CT_IS_ARRAY(vt)) return false;     /* {a, b} = scalar: Set::shape */
        {
            /* destructuring: a rank-1 RHS into flat scalar locals of its type */
            if (CT_RANK(vt) != 1) return false;
            const Expr* L = A[0];
            for (size_t i = 0; i < L->data.function.arg_count; i++) {
                CompileType lt2;
                if (L->data.function.args[i]->type != EXPR_SYMBOL
                    || scope_find(c, L->data.function.args[i]->data.symbol.name, &lt2, NULL) < 0
                    || lt2 != CT_ELEM(vt)) return false;
            }
        }
        *out = vt; return true;
    }
    if ((h == SYM_Increment || h == SYM_Decrement) && na == 1 && A[0]->type == EXPR_SYMBOL) {
        CompileType vt; if (scope_find(c, A[0]->data.symbol.name, &vt, NULL) < 0) return false; *out = vt; return true;
    }
    if ((h == SYM_Do && na >= 2) || (h == SYM_While && na == 2) || (h == SYM_For && na == 4)
        || (h == SYM_If && na == 2)) { *out = CT_INT; return true; }
    /* loop control: a statement (the emitter checks it belongs to the loop) */
    if ((h == SYM_Break || h == SYM_Continue) && na == 0) { *out = CT_INT; return true; }
    if (h == SYM_Nest && na == 3) {
        FnSpec s; CompileType tn, tx;
        if (!fn_resolve(A[0], 1, &s) || !infer_type(c, A[2], &tn) || tn != CT_INT
            || !infer_type(c, A[1], &tx)) return false;
        int tfp = nest_fixed_type(c, &s, tx);
        if (tfp < 0) return false;
        *out = (CompileType)tfp; return true;
    }
    /* Delegated structural heads — the rank rule lives with the table. */
    {
        const NdFnSpec* nf = nd_fn_lookup(h, na);
        if (nf) {
            IT(0, ta);
            for (int i = 0; i < nf->nextra; i++) {
                CompileType te;
                if (!infer_type(c, A[1 + i], &te)) return false;
                if (te != CT_INT && !(te == CT_REAL && nd_fn_lookup_real(h, na))) return false;
            }
            CompileType rt = nd_fn_result(nf, ta);
            if ((int)rt < 0) return false;
            *out = rt; return true;
        }
    }
    /* Delegated two-array heads (COMPILE_MISSING.md §3).  Required, not optional:
     * compile_expr emits without pre-inferring, so a STANDALONE Dot[m,v] would
     * compile from the emit branch alone — but a COMPOSED body (Total[Dot[m,v]],
     * a.b + 1.0) infers its subterms, and without this it would bail wholesale,
     * which is exactly the cliff this lowering exists to remove. */
    {
        const NdFn2Spec* nf2 = nd_fn2_lookup(h, na);
        CompileType ta, tb;
        /* An operand with no compiled type (a literal kernel of mixed machine
         * types) is not refused here: the A_NDFNV table below may take it as
         * a literal. */
        if (nf2 && infer_type(c, A[0], &ta) && infer_type(c, A[1], &tb)) {
            CompileType rt = nd_fn2_result(nf2, ta, tb);
            if ((int)rt < 0) return false;
            *out = rt; return true;
        }
    }
    /* Variadic delegated heads (RecurrenceFilter[{a, b}, x], ListConvolve with
     * an overhang, the signal heads' option literals): the A_NDFNV table. */
    {
        int vr = infer_ndfnv(c, h, A, na, out);
        if (vr != 0) return vr > 0;
    }
    /* Select / TakeWhile / LengthWhile / All-, Any-, NoneTrue — one predicate
     * loop; see the emit-side block. */
    if (na == 2 && (h == SYM_Select || h == SYM_TakeWhile
                    || h == SYM_LengthWhile || h == SYM_AllTrue
                    || h == SYM_AnyTrue || h == SYM_NoneTrue)) {
        FnSpec s; if (!fn_resolve(A[1], 1, &s)) return false;
        CompileType el = vec_elem_type(c, A[0]);
        if ((int)el < 0) return false;
        CompileType tb;
        if (!infer_apply(c, &s, &el, 1, &tb) || tb != CT_BOOL) return false;
        if (h == SYM_Select || h == SYM_TakeWhile) *out = CT_ARRAY(el, 1);
        else if (h == SYM_LengthWhile)                  *out = CT_INT;
        else                                                 *out = CT_BOOL;
        return true;
    }
    /* First[v] / Last[v] are v[[1]] and v[[-1]]. */
    if ((h == SYM_First || h == SYM_Last) && na == 1) {
        IT(0, ta);
        if (!CT_IS_ARRAY(ta)) return false;
        *out = CT_RANK(ta) == 1 ? CT_ELEM(ta) : CT_ARRAY(CT_ELEM(ta), CT_RANK(ta) - 1);
        return true;
    }
    /* Map / Scan over a rank-1 array — see the emit-side block for why the
     * result element type must equal the source's. */
    if ((h == SYM_Map || h == SYM_Scan) && na == 2) {
        bool scan = h[0] == 'S';
        FnSpec s; if (!fn_resolve(A[0], 1, &s)) return false;
        CompileType el = vec_elem_type(c, A[1]);
        if ((int)el < 0) return false;
        CompileType rt;
        if (!infer_apply(c, &s, &el, 1, &rt) || CT_IS_ARRAY(rt)) return false;
        if (scan) { *out = CT_INT; return true; }
        if (rt != el) return false;
        *out = CT_ARRAY(rt, 1); return true;
    }
    /* Fold[f, x0, v] / Fold[f, v]: the accumulator's widening fixed point with
     * the element type held fixed. */
    if (h == SYM_Fold && (na == 2 || na == 3)) {
        FnSpec s; if (!fn_resolve(A[0], 2, &s)) return false;
        CompileType el = vec_elem_type(c, A[na - 1]);
        if ((int)el < 0) return false;
        CompileType t0 = el;                       /* Fold[f, v] seeds from v[[1]] */
        if (na == 3 && !infer_type(c, A[1], &t0)) return false;
        int tfp = accum_fixed_type(c, &s, t0, &el, 1);
        if (tfp < 0 || CT_IS_ARRAY((CompileType)tfp)) return false;
        *out = (CompileType)tfp; return true;
    }
    /* NestList / FoldList — see the emit-side block for the element-type rule. */
    if ((h == SYM_NestList && na == 3)
        || (h == SYM_FoldList && (na == 2 || na == 3))) {
        bool nest = h[0] == 'N';
        FnSpec s; if (!fn_resolve(A[0], nest ? 1 : 2, &s)) return false;
        CompileType T;
        if (nest) {
            CompileType tn, tx;
            if (!infer_type(c, A[2], &tn) || tn != CT_INT
                || !infer_type(c, A[1], &tx)) return false;
            int tfp = nest_fixed_type(c, &s, tx);
            if (tfp < 0) return false;
            T = (CompileType)tfp;
        } else {
            CompileType el = vec_elem_type(c, A[na - 1]);
            if ((int)el < 0) return false;
            CompileType t0 = el;
            if (na == 3 && !infer_type(c, A[1], &t0)) return false;
            int tfp = accum_fixed_type(c, &s, t0, &el, 1);
            if (tfp < 0) return false;
            T = (CompileType)tfp;
        }
        if (!ct_is_elem(T)) return false;
        *out = CT_ARRAY(T, 1); return true;
    }
    /* FixedPointList / NestWhileList — a BUILT history, so Real/Complex only. */
    if ((h == SYM_FixedPointList && na >= 2 && na <= 4)
        || (h == SYM_NestWhileList && na == 3)) {
        bool fp = h[0] == 'F';
        FnSpec s, ss, ts; const Expr *mx = NULL, *st = NULL;
        if (!fn_resolve(A[0], 1, &s)) return false;
        if (fp) { if (!fp_opts(A, na, 2, &mx, &st)) return false; }
        else if (!fn_resolve(A[2], 1, &ts)) return false;
        CompileType tn;
        if (mx && (!infer_type(c, mx, &tn) || tn != CT_INT)) return false;
        CompileType tx; if (!infer_type(c, A[1], &tx)) return false;
        int tfp = nest_fixed_type(c, &s, tx);
        if (tfp < 0) return false;
        CompileType T = (CompileType)tfp;
        if (!ct_is_elem(T)) return false;
        CompileType tb;
        if (fp && st) {
            CompileType at[2] = { T, T };
            if (!fn_resolve(st, 2, &ss) || !infer_apply(c, &ss, at, 2, &tb) || tb != CT_BOOL)
                return false;
        }
        if (!fp && (!infer_apply(c, &ts, &T, 1, &tb) || tb != CT_BOOL)) return false;
        *out = CT_ARRAY(T, 1); return true;
    }
    if (h == SYM_FixedPoint && na >= 2 && na <= 4) {
        FnSpec s; const Expr *mx, *st;
        if (!fn_resolve(A[0], 1, &s) || !fp_opts(A, na, 2, &mx, &st)) return false;
        CompileType tn;
        if (mx && (!infer_type(c, mx, &tn) || tn != CT_INT)) return false;
        CompileType tx; if (!infer_type(c, A[1], &tx)) return false;
        int tfp = nest_fixed_type(c, &s, tx);
        if (tfp < 0 || CT_IS_ARRAY((CompileType)tfp)) return false;
        if (st) {                                  /* SameTest must yield a Bool */
            FnSpec ss; CompileType tb, at[2] = { (CompileType)tfp, (CompileType)tfp };
            if (!fn_resolve(st, 2, &ss) || !infer_apply(c, &ss, at, 2, &tb) || tb != CT_BOOL)
                return false;
        }
        *out = (CompileType)tfp; return true;
    }
    if (h == SYM_NestWhile && na == 3) {
        FnSpec s, ts; CompileType tx, tb;
        if (!fn_resolve(A[0], 1, &s) || !fn_resolve(A[2], 1, &ts)
            || !infer_type(c, A[1], &tx)) return false;
        int tfp = nest_fixed_type(c, &s, tx);
        if (tfp < 0 || CT_IS_ARRAY((CompileType)tfp)) return false;
        CompileType at = (CompileType)tfp;
        if (!infer_apply(c, &ts, &at, 1, &tb) || tb != CT_BOOL) return false;
        *out = at; return true;
    }
    /* Part (M3c).  A full run of scalar subscripts drops every axis and lands
     * back in the scalar lattice; anything else keeps at least one axis and
     * stays an array, with the rank counted the way build_axis_selector counts
     * it: a spec keeps its axis, a scalar subscript drops it, and axes past the
     * last subscript are implicit Alls and survive. */
    if (h == SYM_Part && na >= 2) {
        IT(0, ta);
        if (!CT_IS_ARRAY(ta) || (int)(na - 1) > CT_RANK(ta)) return false;
        if (part_is_scalar_indexed(c, ta, (const Expr* const*)A + 1, na - 1)) {
            *out = CT_ELEM(ta); return true;
        }
        int keep = CT_RANK(ta) - (int)(na - 1);
        for (size_t i = 1; i < na; i++) if (subscript_is_literal_spec(A[i])) keep++;
        if (keep < 1 || keep > CT_MAX_RANK) return false;
        *out = CT_ARRAY(CT_ELEM(ta), keep);
        return true;
    }
    if (h == SYM_List && na >= 1) {
        CompileType et;
        if (!list_literal_elem_type(c, A, na, &et)) return false;
        *out = CT_ARRAY(et, 1); return true;
    }
    if (h == SYM_ConstantArray && na == 2) {
        int rank; CompileType elem;
        if (!const_array_shape(c, (const Expr* const*)A, &rank, &elem)) return false;
        *out = CT_ARRAY(elem, rank); return true;
    }
    /* Range[hi] / Range[lo, hi] / Range[lo, hi, di] — see the emit-side block. */
    if (h == SYM_Range && na >= 1 && na <= 3) {
        LoopSpec s;
        if (!range_spec(c, A, na, &s)) return false;
        *out = CT_ARRAY(CT_INT, 1); return true;
    }
    /* Table[body, spec...] — see the emit-side block for why the iterators must
     * be integer-bounded and the element type Real or Complex. */
    if (h == SYM_Table && na >= 2 && (int)na - 1 <= CT_MAX_RANK) {
        int rank = (int)na - 1;
        LoopSpec sp[CT_MAX_RANK];
        for (int j = 0; j < rank; j++)
            if (!loop_spec_parse(A[j + 1], &sp[j]) || !loop_spec_int_bounds(c, &sp[j])) return false;
        if (c->nscope + rank > CTX_MAX_SCOPE) return false;
        int pushed = 0;
        for (int j = 0; j < rank; j++)
            if (sp[j].var) {
                c->scope[c->nscope].name = sp[j].var; c->scope[c->nscope].reg = 0;
                c->scope[c->nscope].type = CT_INT; c->scope[c->nscope].built = false;
                c->nscope++; pushed++;
            }
        CompileType et; bool okT = infer_type(c, A[0], &et);
        c->nscope -= pushed;
        if (!okT || !ct_is_elem(et)) return false;
        *out = CT_ARRAY(et, rank); return true;
    }

    /* array -> scalar reductions (M3a): the only way an array type re-enters
     * the scalar lattice, so these must be inferable inside If/Sum/... */
    if ((h == SYM_Total || h == SYM_Length) && na == 1) {
        IT(0, ta);
        if (!CT_IS_ARRAY(ta) || (h[0] == 'T' && CT_RANK(ta) != 1)) return false;
        *out = (h[0] == 'L') ? CT_INT : CT_ELEM(ta);
        return true;
    }
    /* Norm[array, p] two-arg form (V_NORM): valid literal p over a real array
     * operand -> Real.  The bare Norm[array] is the reduction below. */
    if (h == SYM_Norm && na == 2) {
        CompileType ta; IT(0, ta);
        double immr;
        if (!nd_norm2_encode(A[1], ta, &immr)) return false;
        *out = CT_REAL; return true;
    }
    /* Mean / Median / Variance / StandardDeviation / RootMeanSquare / Max /
     * Min of a rank-1 array — the delegated reductions, table above. */
    {
        const NdRedSpec* nr = nd_red_lookup(h, na);
        if (nr) {
            IT(0, ta);
            if (nr->nextra == 1) {   /* RankedMin/Max: trailing rank must be an Integer */
                CompileType tk; IT(1, tk);
                if (tk != CT_INT) return false;
            }
            CompileType rt = nd_red_result(nr, ta);
            if ((int)rt < 0) return false;
            *out = rt; return true;
        }
    }
    if (na == 1) { SymbolDef* d = symtab_lookup(h); if (d && d->ndarray_unary_kernel) { const NDUnaryKernel* k = d->ndarray_unary_kernel; if (k->cplx || k->real) { IT(0, ta); if (CT_IS_ARRAY(ta)) { *out = CT_ARRAY(k->to_real ? CT_REAL : CT_ELEM(ta), CT_RANK(ta)); return true; } if (k->to_real) { *out = CT_REAL; return true; } if (ta == CT_COMPLEX) { if (!k->cplx) return false; *out = CT_COMPLEX; return true; } *out = (k->real_closed || k->real) ? CT_REAL : CT_COMPLEX; return true; }
        /* Narrowing-only kernel over an array: NDT_INT64 out.  Mirrors the
         * branch in emit_arr_unary, and must agree with it or a body that
         * infers here and emits there disagrees about the element type. */
        if (k->to_int_r) { IT(0, ta); if (CT_IS_ARRAY(ta) && CT_ELEM(ta) != CT_COMPLEX) { *out = CT_ARRAY(CT_INT, CT_RANK(ta)); return true; }
            /* the scalar twin: try_kernel's OP_KERN_RI */
            if (!k->cplx && !k->real && (ta == CT_REAL || ta == CT_INT)) { *out = CT_INT; return true; } }
        /* An exact-integer kernel (to_int_i only: CarmichaelLambda,
         * IntegerSqrt, ...): an Integer scalar (try_kernel's OP_KERN_II) or an
         * integer array (nd_unary_elem's int64 arm). */
        else if (!k->cplx && !k->real && k->to_int && k->to_int_i) { IT(0, ta);
            if (ta == CT_INT) { *out = CT_INT; return true; }
            if (CT_IS_ARRAY(ta) && CT_ELEM(ta) == CT_INT) { *out = CT_ARRAY(CT_INT, CT_RANK(ta)); return true; } } } }
    if (na >= 3 && na <= 8) {
        SymbolDef* d = symtab_lookup(h);
        if (d && d->ndarray_nary_kernel) {
            const NDNaryKernel* k = (const NDNaryKernel*)d->ndarray_nary_kernel;
            if (k->cplx && (k->nargs == na || (k->nargs_alt != 0 && k->nargs_alt == na))) {
                /* Scalar arguments, except that ONE of them -- any one: the z of
                 * WhittakerM/W, HypergeometricU, 1F1, 2F1, or LerchPhi's z, s or a
                 * -- may be an ARRAY, over which the Listable head threads; the
                 * fused loop then feeds it as a tile to VKERNN_* with the others
                 * broadcast (compile.c). MeijerG / DirichletL, which have their
                 * own emitters, keep the array in the last slot. Complex
                 * anywhere -> KERNN_C. */
                bool any_c = false;            /* complex argument -> KERNN_C */
                int rank = 0;
                bool last_only = h == SYM_MeijerG || h == SYM_DirichletL;
                for (size_t i = 0; i < na; i++) {
                    CompileType t;
                    if (!infer_type(c, A[i], &t) || t == CT_BOOL) return false;
                    if (CT_IS_ARRAY(t)) {
                        if (rank || CT_ELEM(t) == CT_BOOL || (last_only && i + 1 != na))
                            return false;
                        rank = CT_RANK(t);
                        t = CT_ELEM(t);
                    }
                    if (t == CT_COMPLEX) any_c = true;
                }
                CompileType et = any_c ? CT_COMPLEX : CT_REAL;
                *out = rank ? CT_ARRAY(et, rank) : et; return true;
            }
        }
    }
    if (na >= 3) {
        /* Flat + Listable + Orderless head with a binary kernel and no n-ary
         * one (GCD, LCM, BitXor, BitAnd, BitOr) and an array operand: folded left from an
         * array operand, one kernel step per operand -- mirrors try_kernel. */
        SymbolDef* d = symtab_lookup(h);
        unsigned at = get_attributes(h);
        if (d && d->ndarray_binary_kernel && !d->ndarray_nary_kernel
            && (at & ATTR_FLAT) && (at & ATTR_LISTABLE) && (at & ATTR_ORDERLESS)) {
            const NDBinaryKernel* k = d->ndarray_binary_kernel;
            size_t first = na;
            for (size_t i = 0; i < na && first == na; i++) {
                CompileType t;
                if (infer_type(c, A[i], &t) && CT_IS_ARRAY(t)) first = i;
            }
            if (first < na && (k->cplx || k->to_int)) {
                CompileType acc; IT(first, acc);
                for (size_t i = 0; i < na; i++) {
                    if (i == first) continue;
                    CompileType ti;
                    if (!infer_type(c, A[i], &ti)) return false;
                    if (!kernel2_type(k, acc, ti, &acc)) return false;
                }
                *out = acc;
                return true;
            }
        }
    }
    if (na == 2) {
        SymbolDef* d = symtab_lookup(h);
        if (d && d->ndarray_binary_kernel) {
            const NDBinaryKernel* k = d->ndarray_binary_kernel;
            if (k->cplx || k->to_int) {
                IT(0, ta); IT(1, tb);
                return kernel2_type(k, ta, tb, out);
            }
        }
    }
    #undef IT
    /* Inlined CompiledFunction call — must type here too, or a call inside an
     * If branch / Sum body could not be lowered.  Mirrors emit's binding. */
    {
        const CompiledFunction* cf = compiled_callee(c, h);
        if (cf && na >= 1 && compiled_function_num_args(cf) == na
            && na + (size_t)c->nscope <= CTX_MAX_SCOPE && c->inlining < 8) {
            const char* const* pn = compiled_function_arg_names(cf);
            const CompileType* pt = compiled_function_arg_types(cf);
            /* Type every argument in the CALLER's environment first — binding a
             * parameter before the later arguments are typed would let it
             * shadow a caller variable of the same name. */
            for (size_t i = 0; i < na; i++) {
                CompileType ta;
                if (!infer_type(c, A[i], &ta) || CT_IS_ARRAY(ta) || CT_IS_ARRAY(pt[i]))
                    return false;
            }
            int saved_scope = c->nscope;
            for (size_t i = 0; i < na; i++) {
                c->scope[c->nscope].name = pn[i];
                c->scope[c->nscope].reg = 0;
                c->scope[c->nscope].type = pt[i];
                c->nscope++;
            }
            c->inlining++;
            bool okb = infer_type(c, compiled_function_body(cf), out);
            c->inlining--;
            c->nscope = saved_scope;
            return okb && !CT_IS_ARRAY(*out);
        }
    }
    return false;
}

/* Type `f[a1, ..., an]` for an already-resolved function value.  Mirrors
 * emit_apply's binding exactly — the two must agree or a construct types as one
 * thing and lowers as another. */
static bool infer_apply_core(Ctx* c, const FnSpec* s, const CompileType* argt, int n,
                             CompileType* out);
/* A PVector is an owned handle with value semantics: it never flows through a
 * function application (Nest / Fold / Map / ...), whose lowerings MOVE values
 * between registers.  Refused here once, for every higher-order form. */
bool infer_apply(Ctx* c, const FnSpec* s, const CompileType* argt, int n,
                        CompileType* out) {
    for (int i = 0; i < n; i++) if (ct_has_value_semantics(argt[i])) return false;
    return infer_apply_core(c, s, argt, n, out) && !ct_has_value_semantics(*out);
}
static bool infer_apply_core(Ctx* c, const FnSpec* s, const CompileType* argt, int n,
                             CompileType* out) {
    switch (s->kind) {
        case FN_IDENTITY:
            if (n != 1) return false;
            *out = argt[0]; return true;

        case FN_LAMBDA: {
            if (n != s->nparams || c->nscope + n > CTX_MAX_SCOPE) return false;
            int saved_scope = c->nscope, saved_nslot = c->nslot;
            for (int i = 0; i < n; i++) {
                c->scope[c->nscope].name = s->pname[i];
                c->scope[c->nscope].reg = 0;
                c->scope[c->nscope].type = argt[i];
                c->nscope++;
            }
            c->nslot = 0;                    /* see emit_apply for why */
            bool ok = infer_type(c, s->body, out);
            c->nslot = saved_nslot; c->nscope = saved_scope;
            return ok;
        }

        case FN_SLOTS: {
            if (n > FN_MAX_PARAMS) return false;
            int saved_nslot = c->nslot;
            struct { int reg; CompileType type; } saved[FN_MAX_PARAMS];
            memcpy(saved, c->slot, sizeof saved);
            for (int i = 0; i < n; i++) { c->slot[i].reg = 0; c->slot[i].type = argt[i]; }
            c->nslot = n;
            bool ok = infer_type(c, s->body, out);
            c->nslot = saved_nslot;
            memcpy(c->slot, saved, sizeof saved);
            return ok;
        }

        case FN_COMPOSE: {
            /* Composition[f1,...,fk][a...] = f1[f2[...fk[a...]]] — the INNERMOST
             * takes every argument, each outer takes one (src/eval.c:1449). */
            /* RightComposition applies its arguments in the opposite order:
             * fn_at(j) is the j-th function applied, 0 the innermost. */
            Expr* const* F = s->fexpr->data.function.args;
            size_t nf = s->fexpr->data.function.arg_count;
            bool rc = s->fexpr->data.function.head->data.symbol.name == SYM_RightComposition;
#define FN_AT(j) F[rc ? (j) : nf - 1 - (j)]
            CompileType t; FnSpec inner;
            if (!fn_resolve(FN_AT(0), n, &inner) || !infer_apply(c, &inner, argt, n, &t))
                return false;
            for (size_t j = 1; j < nf; j++) {
                FnSpec g;
                if (!fn_resolve(FN_AT(j), 1, &g) || !infer_apply(c, &g, &t, 1, &t)) return false;
            }
#undef FN_AT
            *out = t; return true;
        }

        case FN_HEAD: {
            if (n > FN_MAX_PARAMS || c->nscope + n > CTX_MAX_SCOPE) return false;
            Expr* call = fn_head_call(s->head, n);
            if (!call) return false;
            int saved_scope = c->nscope;
            for (int i = 0; i < n; i++) {
                c->scope[c->nscope].name = fn_placeholder(i);
                c->scope[c->nscope].reg = 0;
                c->scope[c->nscope].type = argt[i];
                c->nscope++;
            }
            bool ok = infer_type(c, call, out);
            c->nscope = saved_scope;
            expr_free(call);
            return ok;
        }
    }
    return false;
}

/* Fixed-point accumulator type for an iteration that feeds its own output back
 * in (Nest, Fold, FixedPoint, NestWhile): the register must hold a type wide
 * enough to absorb every iteration.  Starting from t0, widen until the output
 * type stops growing — the lattice is bounded, so this converges in a few
 * passes or not at all.
 *
 * Argument 0 is the accumulator; `rest` carries the types of any further
 * arguments, which do not vary (Fold's list element). */
int accum_fixed_type(Ctx* c, const FnSpec* s, CompileType t0,
                            const CompileType* rest, int nrest) {
    if (nrest < 0 || nrest + 1 > FN_MAX_PARAMS) return -1;
    CompileType t = t0;
    for (int iter = 0; iter < 4; iter++) {
        CompileType at[FN_MAX_PARAMS], tb;
        at[0] = t;
        for (int i = 0; i < nrest; i++) at[i + 1] = rest[i];
        if (!infer_apply(c, s, at, nrest + 1, &tb) || (int)tb < 0) return -1;
        if (tb == CT_BOOL && t != CT_BOOL) return -1;    /* can't fold a bool into a number */
        if (tb <= t) return (int)t;                       /* output coerces down into the accumulator */
        t = tb;                                           /* output widened it; grow and re-check */
    }
    return -1;
}
int nest_fixed_type(Ctx* c, const FnSpec* s, CompileType t0) {
    return accum_fixed_type(c, s, t0, NULL, 0);
}

/* The element type of a rank-1 array-valued expression, or CT_ERR.  Fold, Map
 * and the other list-consuming heads all need exactly this test. */
CompileType vec_elem_type(Ctx* c, const Expr* e) {
    CompileType t;
    if (!infer_type(c, e, &t) || !CT_IS_ARRAY(t) || CT_RANK(t) != 1) return CT_ERR;
    return CT_ELEM(t);
}

/* FixedPoint's trailing arguments: an application bound and/or SameTest -> s,
 * in either order, exactly as parse_fp_opts accepts them (src/funcprog.c:2511).
 * Returns false for a spelling the interpreter itself refuses. */
bool fp_opts(Expr* const* A, size_t na, size_t start,
                    const Expr** max_out, const Expr** same_out) {
    *max_out = NULL; *same_out = NULL;
    for (size_t i = start; i < na; i++) {
        const Expr* a = A[i];
        if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && a->data.function.arg_count == 2
            && a->data.function.args[0]->type == EXPR_SYMBOL
            && a->data.function.args[0]->data.symbol.name == SYM_SameTest) {
            if (*same_out) return false;
            *same_out = a->data.function.args[1];
        } else if (!*max_out) {
            *max_out = a;        /* the bound; must infer as CT_INT to compile */
        } else return false;
    }
    return true;
}
