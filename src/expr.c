#include "expr.h"
#include "stack_guard.h"
#include "checked_alloc.h"   /* mth_nomem_abort */
#include "pvec.h"
#include "arithmetic.h"
#include "sym_intern.h"
#include "sym_names.h"
#include "ndarray.h"   /* ndt_elem_size for dtype-aware copy/eq/hash */
#include "assoc_index.h" /* assoc_index_free — the cached Association key index */
#include "symtab.h"      /* SymbolDef: Module-local node counting */
#include "memacct.h"     /* MTH_MEM_CHARGE / RELEASE: MemoryConstrained accounting */
#include "pack.h"        /* pack_g_any_created: a buffer opens the gate */
#include <stdbool.h>
#include <limits.h>
#include <math.h>
#include <ctype.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>   /* MATHILDA_HASH_VERIFY diagnostic */

/* EXPR_COMPILED payload lifecycle — implemented in compile/compiled_function.c.
 * Forward-declared here so the core Expr node can adopt / share / release the
 * opaque payload without pulling the compiler headers into expr.c. */
struct CompiledFunction* compiled_function_ref(struct CompiledFunction* cf);
void                     compiled_function_free(struct CompiledFunction* cf);
uint64_t                 compiled_function_identity(const struct CompiledFunction* cf);

/* EXPR_SPARSE payload lifecycle and identity -- implemented in
 * sparse/sparse_core.c, forward-declared for the same layering reason. */
struct SparseArray* sp_retain(struct SparseArray* sa);
void                sp_release(struct SparseArray* sa);
bool                sp_eq(const struct SparseArray* a, const struct SparseArray* b);
uint64_t            sp_hash(const struct SparseArray* sa);

/* EXPR_LINKEDLIST payload lifecycle and identity -- linkedlist.c. */
struct LinkedList* ll_retain(struct LinkedList* ll);
void               ll_release(struct LinkedList* ll);
uint64_t           ll_id(const struct LinkedList* ll);

/* Portable strdup (strdup is POSIX, not C99). See expr.h. */
char* mathilda_strdup(const char* s) {
    if (!s) return NULL;
    size_t n = strlen(s) + 1;
    char* r = (char*)malloc(n);
    if (r) memcpy(r, s, n);
    return r;
}

/* ------------------------------------------------------------------------
 *  Expr node pool (bounded free-list)
 *
 *  Profiling the logistic-map benchmark (Do[x = 3.5 x (1-x), {10^6}]) showed
 *  ~65% of wall time in the system allocator: the evaluator churns fixed-size
 *  Expr structs, allocating and freeing tens of nodes per iteration. Because
 *  every Expr is exactly sizeof(Expr) bytes, freed nodes are recycled through a
 *  singly-linked free-list instead of round-tripping through malloc/free. The
 *  link is stored in the dead node's payload (data.function.head, a genuine
 *  Expr* at union offset 0 — no aliasing games). The REPL is single-threaded,
 *  so no locking is needed.
 *
 *  The free-list is BOUNDED (EXPR_POOL_CAP nodes). This is the crucial detail:
 *  an unbounded pool accumulates every freed node and, after mixed churn,
 *  threads across memory in scrambled order — so a large batch allocation (e.g.
 *  KeySort building a 40k-key association, then sorting it) pulls scattered
 *  nodes and the sort thrashes the cache (its O(n log n) doubling ratio
 *  regressed from ~2.2 to ~3.8). Capping keeps the recycled set small and
 *  cache-hot: the evaluator's working set (tens of nodes) always hits it, while
 *  a large batch drains the cap and then falls to fresh malloc, whose natural
 *  burst locality restores the sort's scaling. Frees past the cap go straight
 *  back to the system allocator.
 *
 *  expr_pool_free_all() drains the (bounded) free-list back to the OS; it is
 *  registered with atexit() on first use so every binary leaves a clean heap
 *  for valgrind. Nodes still in use at exit are freed by their owners exactly
 *  as before — the pool only holds nodes that have already been expr_free'd.
 *
 *  Under AddressSanitizer (or with -DMTH_EXPR_NO_POOL, for MallocScribble /
 *  Guard Malloc runs) both pools are disabled: a recycled node is never
 *  poisoned, so a use-after-free of an Expr would read a live, unrelated node
 *  instead of being reported.
 * ---------------------------------------------------------------------- */
#if !defined(MTH_EXPR_NO_POOL)
#  if defined(__SANITIZE_ADDRESS__)
#    define MTH_EXPR_NO_POOL 1
#  elif defined(__has_feature)
#    if __has_feature(address_sanitizer)
#      define MTH_EXPR_NO_POOL 1
#    endif
#  endif
#endif
#ifdef MTH_EXPR_NO_POOL
#define EXPR_POOL_CAP 0
#else
#define EXPR_POOL_CAP 8192                /* max recycled nodes held (~0.5 MB) */
#endif
static Expr*  g_expr_pool = NULL;         /* free-list head */
static size_t g_expr_pool_size = 0;       /* current free-list length */
static bool   g_expr_pool_atexit_registered = false;

static void expr_args_pool_free_all(void);  /* args-array buckets; defined below */

/* Drain the free-list back to the system allocator. Idempotent; registered
 * with atexit(). Only touches already-freed (pooled) nodes. */
void expr_pool_free_all(void) {
    Expr* e = g_expr_pool;
    while (e) {
        Expr* next = e->data.function.head;
        free(e);
        e = next;
    }
    g_expr_pool = NULL;
    g_expr_pool_size = 0;
    expr_args_pool_free_all();
}

static Expr* expr_alloc_node(void) {
    Expr* e = g_expr_pool;
    if (e) {
        g_expr_pool = e->data.function.head;   /* pop */
        g_expr_pool_size--;
        e->hash_cache = 0;   /* recycled node: drop any stale memoized hash */
        e->pk = 0;           /* ... and any packed-below status */
        MTH_MEM_CHARGE(sizeof(Expr));
        return e;
    }
    if (!g_expr_pool_atexit_registered) {
        g_expr_pool_atexit_registered = true;
        atexit(expr_pool_free_all);
    }
    e = (Expr*)malloc(sizeof(Expr));
    if (e) { e->hash_cache = 0; e->pk = 0; MTH_MEM_CHARGE(sizeof(Expr)); }   /* fresh node: "not yet hashed" */
    return e;
}

/* Return a physically-dead node to the pool, or to the OS once the pool is at
 * capacity. Caller must have already released any owned payload. */
static void expr_release_node(Expr* e) {
    patprop_forget(e);          /* the matcher's property table (expr.h) */
    MTH_MEM_RELEASE(sizeof(Expr));
    if (g_expr_pool_size >= EXPR_POOL_CAP) {
        free(e);
        return;
    }
    e->data.function.head = g_expr_pool;       /* push */
    g_expr_pool = e;
    g_expr_pool_size++;
}

/* ------------------------------------------------------------------------
 *  Function args-array pool (bucketed free-list)
 *
 *  Beyond the fixed-size node struct, every EXPR_FUNCTION owns a heap array of
 *  `arg_count` Expr* slots. In tight numeric loops the evaluator rebuilds a
 *  handful of small function nodes per pass (e.g. Times[3.5,x,Plus[1,Times[-1,
 *  x]]] rebuilds 3), so these small malloc/free pairs are the dominant residual
 *  allocator traffic once the node struct itself is pooled. We recycle the
 *  arrays through per-length free-lists (bucket[k] holds arrays of exactly k
 *  slots), mirroring the bounded node pool.
 *
 *  Safety: an array is returned to bucket[k] only when it was allocated for
 *  exactly k slots (every allocation site sizes to arg_count, and reuse only
 *  ever touches arg_count slots), so a popped array always has room for the
 *  requested count. Arrays freed directly with free() elsewhere (parse.c,
 *  eval.c flatten, ...) simply bypass the pool — harmless, just unpooled.
 *  Only lengths 1..EXPR_ARGS_POOL_MAXLEN are pooled; larger arrays go straight
 *  to malloc/free. Each bucket is capped so a big transient batch drains to
 *  fresh malloc (same locality rationale as the node pool's cap). */
#define EXPR_ARGS_POOL_MAXLEN   8      /* pool arrays of 1..8 slots */
#ifdef MTH_EXPR_NO_POOL
#define EXPR_ARGS_POOL_CAP_EACH 0      /* sanitizer build: see the node pool */
#else
#define EXPR_ARGS_POOL_CAP_EACH 1024   /* max recycled arrays per length */
#endif
static Expr** g_args_pool[EXPR_ARGS_POOL_MAXLEN + 1];   /* [len] -> free-list head */
static size_t g_args_pool_size[EXPR_ARGS_POOL_MAXLEN + 1];

/* Drain every args-array bucket back to the OS. Called from expr_pool_free_all
 * (which is atexit-registered) so binaries leave a clean heap for valgrind. */
static void expr_args_pool_free_all(void) {
    for (size_t k = 1; k <= EXPR_ARGS_POOL_MAXLEN; k++) {
        Expr** a = g_args_pool[k];
        while (a) {
            Expr** next = (Expr**)a[0];   /* link stored in slot 0 */
            free(a);
            a = next;
        }
        g_args_pool[k] = NULL;
        g_args_pool_size[k] = 0;
    }
}

/* Allocate an args array of `len` slots (contents uninitialised — the caller
 * fills them). Pops from bucket[len] when available. */
static Expr** expr_args_alloc(size_t len) {
    if (len >= 1 && len <= EXPR_ARGS_POOL_MAXLEN && g_args_pool[len]) {
        Expr** a = g_args_pool[len];
        g_args_pool[len] = (Expr**)a[0];   /* pop */
        g_args_pool_size[len]--;
        return a;
    }
    return (Expr**)malloc(sizeof(Expr*) * len);
}

/* Return an args array of `len` slots to its bucket, or to the OS if the length
 * is out of range or the bucket is at capacity. */
static void expr_args_free(Expr** a, size_t len) {
    if (!a) return;
    if (len < 1 || len > EXPR_ARGS_POOL_MAXLEN ||
        g_args_pool_size[len] >= EXPR_ARGS_POOL_CAP_EACH) {
        free(a);
        return;
    }
    a[0] = (Expr*)g_args_pool[len];        /* push (link in slot 0) */
    g_args_pool[len] = a;
    g_args_pool_size[len]++;
}

/* Small integers are shared: one immutable node per value in
 * [EXPR_SMALLINT_MIN, EXPR_SMALLINT_MAX], made on first use and holding one
 * reference of its own.  Integer nodes are never written after construction
 * (a mutator unshares first), so sharing is invisible -- and coefficients,
 * exponents and indices are mostly small, so a polynomial with 10^5 terms
 * holds 10^5 pointers to a handful of nodes instead of 10^5 nodes. */
#define EXPR_SMALLINT_MIN (-256)
#define EXPR_SMALLINT_MAX 1024
static Expr* g_smallint[EXPR_SMALLINT_MAX - EXPR_SMALLINT_MIN + 1];

// Create/allocate a new integer expression.
Expr* expr_new_integer(int64_t value) {
    if (value >= EXPR_SMALLINT_MIN && value <= EXPR_SMALLINT_MAX) {
        Expr** slot = &g_smallint[value - EXPR_SMALLINT_MIN];
        if (*slot) { (*slot)->refcount++; return *slot; }
        Expr* e = expr_alloc_node();
        if (!e) return NULL;
        e->type = EXPR_INTEGER;
        e->refcount = 2;                 /* the cache's reference + the caller's */
        e->last_evaluated_at = 0;
        e->data.integer = value;
        *slot = e;
        return e;
    }
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_INTEGER;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.integer = value;
    return e;
}

// Create/allocate a new real (double) expression.
Expr* expr_new_real(double value) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_REAL;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.real = value;
    return e;
}

// Create/allocate a new symbol expression.
//
// The symbol name is funneled through the global interner so that two
// symbols with the same name share the same `const char*`. This makes:
//   - expr_eq() on symbols a pointer compare,
//   - expr_copy() of a symbol a pointer copy,
//   - expr_free() of a symbol a no-op for the name field.
//
// The cast to `char*` is intentional: `data.symbol.name` retains its existing
// type for ABI stability, but the memory is owned by the interner and
// must never be freed by Expr code.
Expr* expr_new_symbol(const char* name) {
    return expr_new_symbol_def(intern_symbol_node(name));
}

/* The node for a symbol whose SymbolDef is in hand.  An ordinary symbol shares
 * its canonical node (SymbolDef.node); a Module local gets a fresh node, with
 * its def cached and the node counted, so the local can be reclaimed when its
 * last node goes (symtab_temp_release). */
Expr* expr_new_symbol_def(SymbolDef* d) {
    if (!d) return NULL;
    if (!d->module_temp && d->node) {
        d->node->refcount++;
        return d->node;
    }
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_SYMBOL;
    e->last_evaluated_at = 0;
    e->data.symbol.name = d->symbol_name;
    if (d->module_temp) {
        e->data.symbol.def = d;          /* cached at once: the node is counted */
        e->refcount = 1;
        d->temp_nodes++;
    } else {
        /* Left for the evaluator to resolve through symtab_get_def, which also
         * marks a merely-interned symbol defined (True, Null, ... made by C
         * code become Names entries on first evaluation, as before). */
        e->data.symbol.def = NULL;
        e->refcount = 2;                 /* the SymbolDef's reference + the caller's */
        d->node = e;
    }
    return e;
}

// Create/allocate a new string expression.
Expr* expr_new_string(const char* str) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;

    e->type = EXPR_STRING;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.string = mathilda_strdup(str);
    if (!e->data.string) {
        expr_release_node(e);
        return NULL;
    }
    MTH_MEM_CHARGE_BLOCK(strlen(e->data.string) + 1);
    return e;
}

/* A String that ADOPTS `buf` (malloc'd, NUL-terminated) instead of copying it:
 * builtins assemble their result in a heap buffer and hand it over, saving a
 * malloc + copy per result. `buf` is freed on failure; NULL buf gives NULL. */
Expr* expr_new_string_adopt(char* buf) {
    if (!buf) return NULL;
    Expr* e = expr_alloc_node();
    if (!e) { free(buf); return NULL; }
    e->type = EXPR_STRING;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.string = buf;
    MTH_MEM_CHARGE_BLOCK(strlen(buf) + 1);
    return e;
}

/* A String holding the `n` bytes at `s` (a substring; no NUL needed at s+n). */
Expr* expr_new_string_n(const char* s, size_t n) {
    char* buf = (char*)malloc(n + 1);
    if (!buf) return NULL;
    memcpy(buf, s, n);
    buf[n] = '\0';
    return expr_new_string_adopt(buf);
}

// Create/allocate an expression: h[arg1, arg2, ...]
Expr* expr_new_function(Expr* head, Expr** args, size_t arg_count) {
    /* Every walker that builds a compound passes through here, so this one
     * probe bounds the stack of all of them (stack_guard.h): a walker recursing
     * past the margin is abandoned with General::stack instead of overflowing.
     * Taken before anything is allocated, so the jump strands only what the
     * caller already owned -- the bounded leak every recovery-frame unwind has. */
    MTH_STACK_CHECK();
    Expr* e = expr_alloc_node();
    if (!e) return NULL;

    e->type = EXPR_FUNCTION;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.function.head = head;
    if (arg_count > 0) {
        e->data.function.args = expr_args_alloc(arg_count);
        if (!e->data.function.args) {
            expr_release_node(e);
            return NULL;
        }
        /* expr_args_alloc returns uninitialised storage; fill every slot so a
         * later expr_free never dereferences garbage. memcpy covers all slots
         * when args is supplied; otherwise zero them (callers that pass NULL
         * expect NULL slots to fill in themselves). */
        if (args) memcpy(e->data.function.args, args, sizeof(Expr*) * arg_count);
        else      memset(e->data.function.args, 0, sizeof(Expr*) * arg_count);
    } else {
        e->data.function.args = NULL;
    }
    e->data.function.arg_count = arg_count;
    /* No cached Association index yet. MUST be set: expr_alloc_node recycles
     * pooled nodes through this same union arm (data.function.head), so the
     * slot holds garbage until initialised. assoc_from_rules attaches an index
     * to canonical associations after construction. */
    e->data.function.index = NULL;
    return e;
}

// BigInt constructors
Expr* expr_new_bigint_from_mpz(const mpz_t val) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_BIGINT;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    mpz_init_set(e->data.bigint, val);
    return e;
}

Expr* expr_new_bigint_take(mpz_t val) {
    Expr* e = expr_alloc_node();
    if (!e) { mpz_clear(val); return NULL; }
    e->type = EXPR_BIGINT;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    /* mpz_t is __mpz_struct[1]: moving the header moves ownership of the
     * limbs, as mpz_swap does. */
    memcpy(e->data.bigint, val, sizeof(e->data.bigint));
    return e;
}

Expr* expr_new_bigint_from_int64(int64_t val) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_BIGINT;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    mth_mpz_init_set_i64(e->data.bigint, val);
    return e;
}

Expr* expr_new_bigint_from_str(const char* str) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_BIGINT;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    if (mpz_init_set_str(e->data.bigint, str, 10) == -1) {
        mpz_clear(e->data.bigint);
        expr_release_node(e);
        return NULL;
    }
    return e;
}

/* The bytes an NDArray node accounts for: its buffer and its dims vector.
 * MemoryConstrained charges this at construction and releases it at the free,
 * so a site that changes a live node's dims in place (the Compile VM's A_PUSH)
 * charges the difference itself. */
int64_t expr_ndarray_payload_bytes(const Expr* e) {
    int64_t n = 1;
    for (int i = 0; i < e->data.ndarray.rank; i++) n *= e->data.ndarray.dims[i];
    return n * (int64_t)ndt_elem_size(e->data.ndarray.dtype) +
           (int64_t)e->data.ndarray.rank * (int64_t)sizeof(int64_t);
}

Expr* expr_new_ndarray_raw(int rank, const int64_t* dims, void* data, NDType dtype) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_NDARRAY;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.ndarray.rank = rank;
    e->data.ndarray.dims = malloc(sizeof(int64_t) * (size_t)rank);
    if (!e->data.ndarray.dims) { expr_release_node(e); return NULL; }
    memcpy(e->data.ndarray.dims, dims, sizeof(int64_t) * (size_t)rank);
    e->data.ndarray.data = data;
    e->data.ndarray.dtype = dtype;
    e->data.ndarray.present_as = NDA_HEAD_NDARRAY;
    e->data.ndarray.cap_rows = 0;
    MTH_MEM_CHARGE_BLOCK(expr_ndarray_payload_bytes(e));
    /* Any buffer opens the evaluator's transparency gate, a visible NDArray
     * too: in a session that had packed nothing yet, NDArray[{1., 2.}] +
     * {10, 20} skipped the List lift and came back a List (audit NDArray#5). */
    pack_g_any_created = true;
    return e;
}

Expr* expr_new_ndarray_like(const Expr* src, int rank, const int64_t* dims,
                            void* data, NDType dtype) {
    Expr* e = expr_new_ndarray_raw(rank, dims, data, dtype);
    if (e && src && src->type == EXPR_NDARRAY)
        e->data.ndarray.present_as = src->data.ndarray.present_as;
    return e;
}

/* EXPR_COMPILED.  The payload is reference-counted in its own module; this node
 * simply adopts the single reference handed in. */
Expr* expr_new_compiled(struct CompiledFunction* cf) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_COMPILED;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.compiled = cf;
    return e;
}

/* EXPR_SPARSE. Like EXPR_COMPILED, the payload is reference-counted in its own
 * module and immutable once built; the node adopts the one reference. */
Expr* expr_new_sparse(struct SparseArray* sa) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_SPARSE;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.sparse = sa;
    return e;
}

/* EXPR_PVEC. An immutable, reference-counted payload: the node adopts one
 * reference, expr_copy retains it, expr_free releases it. */
bool g_pvec_created = false;
Expr* expr_new_pvec(struct PVec* pv) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_PVEC;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.pvec = pv;
    g_pvec_created = true;
    return e;
}

/* EXPR_LINKEDLIST. The payload is reference-counted in linkedlist.c and,
 * unlike every other payload, MUTABLE: the node adopts the one reference. */
Expr* expr_new_linkedlist(struct LinkedList* ll) {
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_LINKEDLIST;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    e->data.llist = ll;
    return e;
}

#ifdef USE_MPFR
/* MPFR constructors. All allocate an Expr and initialize the payload
 * `mpfr_t` at the requested precision; the caller owns the result and
 * should free it with `expr_free`, which calls `mpfr_clear`. */
/* $MinPrecision / $MaxPrecision (numeric.c installs the clamp: numeric_init).
 * EVERY arbitrary-precision Expr is made by the two constructors below, so the
 * bounds hold for literals, arithmetic, functions, N, contagion and compiled
 * outputs alike. NULL (no clamp) until numeric_init runs. */
static mpfr_prec_t (*g_mpfr_prec_clamp)(mpfr_prec_t) = NULL;
void expr_set_mpfr_prec_clamp(mpfr_prec_t (*clamp)(mpfr_prec_t)) { g_mpfr_prec_clamp = clamp; }

Expr* expr_new_mpfr_bits(mpfr_prec_t bits) {
    if (g_mpfr_prec_clamp) bits = g_mpfr_prec_clamp(bits);
    Expr* e = expr_alloc_node();
    if (!e) return NULL;
    e->type = EXPR_MPFR;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    mpfr_init2(e->data.mpfr, bits);
    mpfr_set_zero(e->data.mpfr, +1);
    return e;
}
Expr* expr_new_mpfr_from_d(double v, mpfr_prec_t bits) {
    Expr* e = expr_new_mpfr_bits(bits);
    if (e) mpfr_set_d(e->data.mpfr, v, MPFR_RNDN);
    return e;
}
Expr* expr_new_mpfr_from_si(long v, mpfr_prec_t bits) {
    Expr* e = expr_new_mpfr_bits(bits);
    if (e) mpfr_set_si(e->data.mpfr, v, MPFR_RNDN);
    return e;
}
Expr* expr_new_mpfr_from_mpz(const mpz_t z, mpfr_prec_t bits) {
    Expr* e = expr_new_mpfr_bits(bits);
    if (e) mpfr_set_z(e->data.mpfr, z, MPFR_RNDN);
    return e;
}
Expr* expr_new_mpfr_from_str(const char* str, mpfr_prec_t bits) {
    Expr* e = expr_new_mpfr_bits(bits);
    if (!e) return NULL;
    if (mpfr_set_str(e->data.mpfr, str, 10, MPFR_RNDN) != 0) {
        mpfr_clear(e->data.mpfr);
        expr_release_node(e);
        return NULL;
    }
    return e;
}
Expr* expr_new_mpfr_move(mpfr_t src) {
    Expr* e = expr_alloc_node();
    if (!e) { mpfr_clear(src); return NULL; }
    e->type = EXPR_MPFR;
    e->refcount = 1;
    e->last_evaluated_at = 0;
    /* mpfr_t is an array-type alias for __mpfr_struct[1]; `memcpy` moves
     * the header — MPFR's documentation (mpfr_swap, GMP's mpz semantics)
     * sanctions this as long as the source is then treated as uninit. */
    memcpy(e->data.mpfr, src, sizeof(e->data.mpfr));
    if (g_mpfr_prec_clamp) {
        /* An adopted value outside [$MinPrecision, $MaxPrecision] is rounded
         * to the bound (raising the width is exact). */
        mpfr_prec_t want = g_mpfr_prec_clamp(mpfr_get_prec(e->data.mpfr));
        if (want != mpfr_get_prec(e->data.mpfr)) mpfr_prec_round(e->data.mpfr, want, MPFR_RNDN);
    }
    return e;
}
Expr* expr_new_mpfr_copy(const mpfr_t src) {
    Expr* e = expr_new_mpfr_bits(mpfr_get_prec(src));
    if (e) mpfr_set(e->data.mpfr, src, MPFR_RNDN);
    return e;
}
#endif

void expr_to_mpz(const Expr* e, mpz_t out) {
    if (e->type == EXPR_INTEGER) {
        mth_mpz_init_set_i64(out, e->data.integer);
    } else { // EXPR_BIGINT
        mpz_init_set(out, e->data.bigint);
    }
}

void expr_set_mpz(const Expr* e, mpz_t out) {
    if (e->type == EXPR_INTEGER) {
        mth_mpz_set_i64(out, e->data.integer);
    } else { // EXPR_BIGINT
        mpz_set(out, e->data.bigint);
    }
}

mpz_srcptr expr_mpz_borrow(const Expr* e, mpz_t scratch) {
    if (e->type == EXPR_BIGINT) return e->data.bigint;
    mth_mpz_init_set_i64(scratch, e->data.integer);
    return scratch;
}

void expr_mpz_release(const Expr* e, mpz_t scratch) {
    if (e->type != EXPR_BIGINT) mpz_clear(scratch);
}

bool expr_is_integer_like(const Expr* e) {
    return e && (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT);
}

bool expr_is_numeric_like(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
        case EXPR_REAL:
#ifdef USE_MPFR
        case EXPR_MPFR:
#endif
            return true;
        case EXPR_FUNCTION:
            /* Rational[n,d] and Complex[re,im] with numeric components.
             * Use the bigint-aware rational check so rationals whose
             * components have overflowed int64 still fold via the GMP
             * fallback in multiply_numbers / add_numbers (otherwise
             * Times[BigInt, Rational[1, BigInt]] survives unsimplified
             * and breaks exact polynomial division). */
            if (is_rational_like((Expr*)e)) return true;
            {
                Expr *re, *im;
                if (is_complex((Expr*)e, &re, &im)) {
                    return expr_is_numeric_like(re) && expr_is_numeric_like(im);
                }
            }
            return false;
        default:
            return false;
    }
}

/* Portable "does z fit int64, and what is it": mpz_fits_slong_p/mpz_get_si
 * test a `long`, which is only 32 bits on LLP64 Windows, so normalisation and
 * hashing silently disagreed there for 2^31 <= |z| < 2^63. */
bool expr_get_int64_saturated(const Expr* e, int64_t* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) {
        *out = e->data.integer == INT64_MIN ? -INT64_MAX : e->data.integer;
        return true;
    }
    if (e->type != EXPR_BIGINT) return false;
    int64_t v;
    if (expr_mpz_get_int64(e->data.bigint, &v))
        *out = v == INT64_MIN ? -INT64_MAX : v;
    else
        *out = mpz_sgn(e->data.bigint) > 0 ? INT64_MAX : -INT64_MAX;
    return true;
}

bool expr_mpz_get_int64(const mpz_t z, int64_t* out) {
    int sgn = mpz_sgn(z);
    if (sgn == 0) { *out = 0; return true; }
    if (mpz_sizeinbase(z, 2) > 64) return false;
    uint64_t mag = 0;
    size_t count = 0;
    mpz_export(&mag, &count, -1, sizeof(uint64_t), 0, 0, z);
    if (sgn > 0) {
        if (mag > (uint64_t)INT64_MAX) return false;
        *out = (int64_t)mag;
        return true;
    }
    if (mag > (uint64_t)INT64_MAX + 1u) return false;
    *out = (mag == (uint64_t)INT64_MAX + 1u) ? INT64_MIN : -(int64_t)mag;
    return true;
}

Expr* expr_bigint_normalize(Expr* e) {
    int64_t val;
    if (e->type == EXPR_BIGINT && expr_mpz_get_int64(e->data.bigint, &val)) {
        Expr* result = expr_new_integer(val);
        /* Refcount-safe: dec-ref the BigInt; if shared, the original
         * stays alive for other holders (each will normalize on their
         * own); if unique (refcount==1, the common case), expr_free
         * physically clears the mpz_t and frees the node. */
        expr_free(e);
        return result;
    }
    return e;
}

/* Inc-ref. NULL passes through. */
Expr* expr_ref(Expr* e) {
    if (e) e->refcount++;
    return e;
}

/* M3 phase-2 copy-on-write helper. See header doc. */
Expr* expr_unshare(Expr* e) {
    if (!e) return NULL;
    if (e->refcount == 1) {
        /* Exclusively owned: the caller mutates it in place next, so drop a
         * binder summary (symsum.h) the change could make stale.  The node
         * may have been summarised while it was still shared. */
        if (e->type == EXPR_FUNCTION && ((uintptr_t)e->data.function.index & 1))
            e->data.function.index = NULL;
        e->pk = 0;           /* likewise the packed-below status */
        return e;
    }

    /* Build a one-level private copy. Children stay shared (inc-ref). */
    Expr* fresh = expr_alloc_node();
    if (!fresh) return e;  /* OOM: fall back to (still-shared) original */
    fresh->type = e->type;
    fresh->refcount = 1;
    /* Reset the eval timestamp on unshare. The caller is preparing to
     * mutate this node; even if they do not, treating the node as
     * "never evaluated" only costs one extra evaluation, whereas
     * inheriting the timestamp risks a false cache hit on a node that
     * the caller subsequently rewrites. */
    fresh->last_evaluated_at = 0;

    switch (e->type) {
        case EXPR_INTEGER:
            fresh->data.integer = e->data.integer;
            break;
        case EXPR_REAL:
            fresh->data.real = e->data.real;
            break;
        case EXPR_SYMBOL:
            fresh->data.symbol.name = e->data.symbol.name;  /* interned */
            fresh->data.symbol.def = e->data.symbol.def;    /* same symbol: cache carries over */
            if (fresh->data.symbol.def && fresh->data.symbol.def->module_temp)
                fresh->data.symbol.def->temp_nodes++;       /* one more node names it */
            break;
        case EXPR_STRING:
            fresh->data.string = e->data.string ? mathilda_strdup(e->data.string) : NULL;
            if (fresh->data.string) MTH_MEM_CHARGE_BLOCK(strlen(fresh->data.string) + 1);
            break;
        case EXPR_BIGINT:
            mpz_init(fresh->data.bigint);
            mpz_set(fresh->data.bigint, e->data.bigint);
            break;
        case EXPR_NDARRAY: {
            int rank = e->data.ndarray.rank;
            NDType dt = e->data.ndarray.dtype;
            size_t n = 1;
            for (int i = 0; i < rank; i++) n *= (size_t)e->data.ndarray.dims[i];
            size_t bytes = ndt_elem_size(dt) * n;
            fresh->data.ndarray.rank = rank;
            fresh->data.ndarray.dtype = dt;
            /* A private copy is the SAME value, so it must present the same
             * way: a copy-on-write of a packed List that came back a visible
             * NDArray would break transparency on any mutation path. */
            fresh->data.ndarray.present_as = e->data.ndarray.present_as;
            fresh->data.ndarray.cap_rows = 0;      /* exact buffer */
            fresh->data.ndarray.dims = malloc(sizeof(int64_t) * (size_t)rank);
            memcpy(fresh->data.ndarray.dims, e->data.ndarray.dims, sizeof(int64_t) * (size_t)rank);
            fresh->data.ndarray.data = malloc(bytes);
            memcpy(fresh->data.ndarray.data, e->data.ndarray.data, bytes);
            MTH_MEM_CHARGE_BLOCK(expr_ndarray_payload_bytes(fresh));
            break;
        }
        case EXPR_COMPILED:
            /* Immutable payload: share it (inc its own refcount). */
            fresh->data.compiled = compiled_function_ref(e->data.compiled);
            break;
        case EXPR_SPARSE:
            /* Immutable payload: share it. */
            fresh->data.sparse = sp_retain(e->data.sparse);
            break;
        case EXPR_LINKEDLIST:
            /* NOT a value copy: a LinkedList has reference semantics, so a
             * physical copy of the node still names the same list. */
            fresh->data.llist = ll_retain(e->data.llist);
            break;
        case EXPR_PVEC:
            /* Immutable payload: share it (updates build a new payload). */
            fresh->data.pvec = pv_retain(e->data.pvec);
            break;
#ifdef USE_MPFR
        case EXPR_MPFR:
            mpfr_init2(fresh->data.mpfr, mpfr_get_prec(e->data.mpfr));
            mpfr_set(fresh->data.mpfr, e->data.mpfr, MPFR_RNDN);
            break;
#endif
        case EXPR_FUNCTION:
            /* A physical copy is a distinct object: do NOT alias the source's
             * cached Association index (that would double-free), and do not
             * rebuild it here — unshare precedes an in-place mutation, after
             * which any index would be stale. Absent index => O(n) scan, always
             * correct. */
            fresh->data.function.index = NULL;
            fresh->data.function.head = expr_copy(e->data.function.head);
            fresh->data.function.arg_count = e->data.function.arg_count;
            if (e->data.function.arg_count > 0) {
                fresh->data.function.args = expr_args_alloc(e->data.function.arg_count);
                if (!fresh->data.function.args) {
                    if (fresh->data.function.head) expr_free(fresh->data.function.head);
                    expr_release_node(fresh);
                    return e;
                }
                for (size_t i = 0; i < e->data.function.arg_count; i++) {
                    fresh->data.function.args[i] = expr_copy(e->data.function.args[i]);
                }
            } else {
                fresh->data.function.args = NULL;
            }
            break;
        default:
            break;
    }

    /* Drop the caller's ref on the original. */
    expr_free(e);
    return fresh;
}

// Deallocate an expression. Decrements the refcount; only physically
// destroys the node (and its children, for FUNCTION) when refcount
// drops to 0. Atoms are eligible to have refcount > 1 starting in M3
// (see expr_copy). FUNCTION nodes always have refcount == 1 today
// because expr_copy still deep-copies them.
//
// The last argument of a call is released by looping rather than recursing,
// so a chain-shaped expression (Nest[f, x, 10^5], the tail of a long
// FixedPointList) is freed in constant C stack: recursion overflowed the 8 MB
// default stack at ~10^5 levels.  The head and the other arguments still
// recurse, which is depth-bounded for anything that is not a chain -- the
// same shape as expr_eq's tail loop.
void expr_free(Expr* e) {
  for (;;) {
    if (!e) return;
    if (e->refcount > 1) {
        e->refcount--;
        return;
    }
    /* refcount == 1 (or, defensively, 0 — should not happen, but treat
     * as last reference). Physically free -- unless this is a shared
     * canonical node (a small integer's, a symbol's), whose owner holds a
     * reference of its own: arriving here means 2^32 references wrapped the
     * count, or an over-free.  Re-pin it rather than free a node every
     * occurrence of the value points at.  Rare path: canonical nodes are
     * almost never at refcount 1. */
    if (e->type == EXPR_INTEGER) {
        int64_t v = e->data.integer;
        if (v >= EXPR_SMALLINT_MIN && v <= EXPR_SMALLINT_MAX &&
            g_smallint[v - EXPR_SMALLINT_MIN] == e) {
            e->refcount = 1u << 30;
            return;
        }
    } else if (e->type == EXPR_SYMBOL &&
               !(e->data.symbol.def && e->data.symbol.def->module_temp)) {
        SymbolDef* d = e->data.symbol.def ? e->data.symbol.def
                                          : symtab_lookup(e->data.symbol.name);
        if (d && d->node == e) {
            e->refcount = 1u << 30;
            return;
        }
    }

    switch (e->type) {
        case EXPR_SYMBOL:
            /* data.symbol.name is interned (owned by sym_intern); never free.
             * A Module local's node count drops (its def is always cached). */
            if (e->data.symbol.def && e->data.symbol.def->module_temp &&
                e->data.symbol.def->temp_nodes > 0) {
                e->data.symbol.def->temp_nodes--;
                /* a queued (escaped) local lost a reference: it may now be
                 * reclaimable at the next top-level sweep */
                if (e->data.symbol.def->temp_pending) g_temp_dirty++;
            }
            break;
        case EXPR_STRING:
            if (e->data.string) {
                MTH_MEM_RELEASE(strlen(e->data.string) + 1);
                free(e->data.string);
            }
            break;
        case EXPR_FUNCTION:
            /* Free the cached Association index (NULL for every non-association
             * function node; assoc_index_free is a no-op on NULL). */
            assoc_index_free(expr_fn_assoc_index(e));
        {
            Expr* last = NULL;
            size_t n = e->data.function.arg_count;
            if (e->data.function.head) expr_free(e->data.function.head);
            if (e->data.function.args) {
                for (size_t i = 0; i + 1 < n; i++) {
                    if (e->data.function.args[i])
                        expr_free(e->data.function.args[i]);
                }
                if (n > 0) last = e->data.function.args[n - 1];
                expr_args_free(e->data.function.args, n);
            }
            /* Tail position: release this node, then continue with the last
             * argument instead of recursing into it. */
            expr_release_node(e);
            e = last;
            continue;
        }
        case EXPR_BIGINT:
            mpz_clear(e->data.bigint);
            break;
        case EXPR_NDARRAY:
            /* Released by shape whether or not the buffer is owned: a borrowed
             * view (data NULLed before the free) was charged the same way. */
            MTH_MEM_RELEASE(expr_ndarray_payload_bytes(e));
            free(e->data.ndarray.dims);
            free(e->data.ndarray.data);
            break;
        case EXPR_COMPILED:
            compiled_function_free(e->data.compiled);
            break;
        case EXPR_SPARSE:
            sp_release(e->data.sparse);
            break;
        case EXPR_LINKEDLIST:
            ll_release(e->data.llist);
            break;
        case EXPR_PVEC:
            pv_release(e->data.pvec);
            break;
#ifdef USE_MPFR
        case EXPR_MPFR:
            mpfr_clear(e->data.mpfr);
            break;
#endif
        default:
            break;
    }
    /* Recycle the fixed-size node through the pool instead of free() —
     * see the free-list note above expr_new_integer. */
    expr_release_node(e);
    return;
  }
}



// Logically copy an expression. M3 phase-2: every node type, INCLUDING
// FUNCTION, is shared via inc-ref. Mutating helpers must call
// expr_unshare() to obtain a private (refcount==1) version before
// rewriting fields in place. The audit (commit notes) verified that
// the only sites that mutated a possibly-shared FUNCTION node lived
// in print.c; those now wrap their expr_copy() in expr_unshare().
// Other mutators (eval_flatten_args, flatten_sequences, builtin_plus
// numeric-contagion args[i] writes, parse.c arg appending, match.c
// sequence-binding writes, core.c QuotientRemainder zeroing, etc.)
// all act on freshly-constructed FUNCTION nodes whose refcount is
// guaranteed to be 1 at the point of mutation.
Expr* expr_copy(Expr* e) {
    if (!e) return NULL;
    e->refcount++;
    return e;
}

/* ---------------------------------------------------------------------------
 * Packed-List identity.
 *
 * A packed list (EXPR_NDARRAY with present_as == NDA_HEAD_LIST) must be
 * indistinguishable from the nested List it materialises to. That obligation
 * lands on exactly three functions -- expr_eq, expr_hash and expr_compare --
 * because they sit BELOW the evaluator, where the transparency gate that
 * protects every builtin cannot reach them.
 *
 * All three answer the same question: "what would ndarray_to_nested_list give?"
 * None of them may actually call it -- these run on 10^6-element values in
 * Association lookups and Union, and materialising there would be a disaster --
 * so each walks the buffer and mirrors rebuild_level's shape instead. The unit
 * tests assert agreement with the materialised form directly, since a drift
 * here is silent.
 * ------------------------------------------------------------------------- */

/* Element k of `a`'s buffer against an arbitrary Expr leaf. Fast paths for the
 * heads ndarray_buffer_element_to_expr actually produces; anything else falls
 * back to building the leaf and using the general expr_eq (which picks up e.g.
 * the cross-type Integer/BigInt case). */
static bool nd_leaf_eq(const Expr* a, size_t k, const Expr* leaf) {
    const void* buf = a->data.ndarray.data;
    NDType dt = a->data.ndarray.dtype;
    if (!leaf) return false;
    if (dt == NDT_INT64) {
        if (leaf->type == EXPR_INTEGER)
            return leaf->data.integer == ndt_get_i(buf, k, dt);
    } else if (leaf->type == EXPR_REAL) {
        /* A complex element with a zero imaginary part is the Real it
         * evaluates to (Complex[x, 0.] canonicalises to x): the reference
         * also has ToPackedArray[{1., 2. I}] === {1., 2. I}.  The element
         * still DISPLAYS as 1. + 0. I (ndarray_buffer_element_to_expr is
         * unchanged); only SameQ and the hash treat it as Real. */
        double re, im;
        ndt_get(buf, k, dt, &re, &im);
        if (ndt_is_complex(dt) && im != 0.0) return false;
        if (isnan(re) && isnan(leaf->data.real)) return true;
        return re == leaf->data.real;
    }
    Expr* tmp = ndarray_buffer_element_to_expr(buf, k, dt);
    bool r = expr_eq(tmp, leaf);
    expr_free(tmp);
    return r;
}

/* Walk `a`'s axes against a nested List Expr, in row-major order. */
static bool nd_eq_level(const Expr* a, int level, size_t* idx, const Expr* node) {
    const NDArrayData* nd = &a->data.ndarray;
    if (level == nd->rank) return nd_leaf_eq(a, (*idx)++, node);
    if (!node || node->type != EXPR_FUNCTION) return false;
    const Expr* h = node->data.function.head;
    if (h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_List) return false;
    if (node->data.function.arg_count != (size_t)nd->dims[level]) return false;
    for (int64_t i = 0; i < nd->dims[level]; i++)
        if (!nd_eq_level(a, level + 1, idx, node->data.function.args[i])) return false;
    return true;
}

/* Two packed lists. Shapes must match; dtype must NOT be compared directly,
 * only through what it materialises as -- an int64 buffer produces Integers and
 * a float buffer produces Reals, so those never match, but float32 and float64
 * both produce Reals and do. */
static bool nd_packed_eq(const Expr* a, const Expr* b) {
    const NDArrayData* x = &a->data.ndarray;
    const NDArrayData* y = &b->data.ndarray;
    if (x->rank != y->rank) return false;
    size_t n = 1;
    for (int i = 0; i < x->rank; i++) {
        if (x->dims[i] != y->dims[i]) return false;
        n *= (size_t)x->dims[i];
    }
    bool xi = (x->dtype == NDT_INT64), yi = (y->dtype == NDT_INT64);
    if (xi != yi) return false;                      /* Integer vs Real heads */
    if (xi) {
        for (size_t k = 0; k < n; k++)
            if (ndt_get_i(x->data, k, x->dtype) != ndt_get_i(y->data, k, y->dtype))
                return false;
        return true;
    }
    /* A complex element with a zero imaginary part materialises as a Real
     * (ndarray_buffer_element_to_expr), so a complex and a real buffer are
     * compared value by value: the real side reads im = 0. */
    for (size_t k = 0; k < n; k++) {
        double xr, xim, yr, yim;
        ndt_get(x->data, k, x->dtype, &xr, &xim);
        ndt_get(y->data, k, y->dtype, &yr, &yim);
        if (!((isnan(xr) && isnan(yr)) || xr == yr)) return false;
        if (!((isnan(xim) && isnan(yim)) || xim == yim)) return false;
    }
    return true;
}

/* Structural equality.  The last argument of a call is compared by looping
 * rather than recursing, so a chain-shaped expression (Nest[f, x, n],
 * Nest[List, x, n], a long Rest/Prepend chain) is compared in constant stack:
 * `Nest[f, x, 10^5] === Nest[f, x, 10^5]` overflowed the 8 MB C stack.  Other
 * arguments and heads still recurse, which is depth-bounded by any expression
 * that is not a chain. */
bool expr_eq(const Expr* a, const Expr* b) {
  for (;;) {
    if (a == b) return true;
    if (!a || !b) return false;
    /* A packed list is a List, so it must compare equal to the nested List it
     * materialises to. A VISIBLE NDArray[...] must not -- its Head is NDArray. */
    if (is_packed_list(a) && b->type == EXPR_FUNCTION) {
        size_t idx = 0;
        return nd_eq_level(a, 0, &idx, b);
    }
    if (is_packed_list(b) && a->type == EXPR_FUNCTION) {
        size_t idx = 0;
        return nd_eq_level(b, 0, &idx, a);
    }
    if (a->type != b->type) {
        // Cross-type equality: EXPR_INTEGER vs EXPR_BIGINT
        if ((a->type == EXPR_INTEGER && b->type == EXPR_BIGINT) ||
            (a->type == EXPR_BIGINT && b->type == EXPR_INTEGER)) {
            mpz_t va, vb;
            expr_to_mpz(a, va);
            expr_to_mpz(b, vb);
            bool result = (mpz_cmp(va, vb) == 0);
            mpz_clear(va);
            mpz_clear(vb);
            return result;
        }
        return false;
    }

    switch (a->type) {
        case EXPR_INTEGER:
            return a->data.integer == b->data.integer;
        case EXPR_REAL:
            if (isnan(a->data.real) && isnan(b->data.real)) return true;
            return a->data.real == b->data.real;
        case EXPR_SYMBOL:
            /* Interned: same name guarantees same pointer. */
            return a->data.symbol.name == b->data.symbol.name;
        case EXPR_STRING:
            return strcmp(a->data.string, b->data.string) == 0;
        case EXPR_FUNCTION: {
            size_t n = a->data.function.arg_count;
            if (n != b->data.function.arg_count) return false;
            if (!expr_eq(a->data.function.head, b->data.function.head)) return false;
            if (n == 0) return true;
            for (size_t i = 0; i + 1 < n; i++) {
                if (!expr_eq(a->data.function.args[i], b->data.function.args[i])) return false;
            }
            /* Tail position: compare the last argument by iterating. */
            a = a->data.function.args[n - 1];
            b = b->data.function.args[n - 1];
            continue;
        }
        case EXPR_BIGINT:
            return mpz_cmp(a->data.bigint, b->data.bigint) == 0;
        case EXPR_NDARRAY: {
            /* The two surfaces are different values: one has Head NDArray, the
             * other Head List, and nothing with different Heads is SameQ. */
            if (a->data.ndarray.present_as != b->data.ndarray.present_as) return false;
            /* Packed lists compare as the Lists they are, so dtype is invisible
             * (float32 and float64 both materialise to Reals). */
            if (a->data.ndarray.present_as == NDA_HEAD_LIST)
                return nd_packed_eq(a, b);
            /* Visible NDArray[...]: dtype is part of identity (a float32 array
             * is not SameQ to a float64 one with equal values, matching the
             * MPFR-precision rule below). */
            if (a->data.ndarray.dtype != b->data.ndarray.dtype) return false;
            if (a->data.ndarray.rank != b->data.ndarray.rank) return false;
            size_t n = 1;
            for (int i = 0; i < a->data.ndarray.rank; i++) {
                if (a->data.ndarray.dims[i] != b->data.ndarray.dims[i]) return false;
                n *= (size_t)a->data.ndarray.dims[i];
            }
            size_t bytes = ndt_elem_size(a->data.ndarray.dtype) * n;
            return memcmp(a->data.ndarray.data, b->data.ndarray.data, bytes) == 0;
        }
        case EXPR_COMPILED:
            /* Value equality: the same signature, body and options are the
             * same CompiledFunction, built once or twice. */
            return compiled_function_same(a->data.compiled, b->data.compiled);
        case EXPR_SPARSE:
            /* Value identity: the representation is canonical (sparse.h), so
             * equal arrays have equal dims, background, pattern and values. */
            return sp_eq(a->data.sparse, b->data.sparse);
        case EXPR_LINKEDLIST:
            /* Identity: SameQ iff the same list object (the contents of a
             * mutable list are not part of its identity). */
            return a->data.llist == b->data.llist;
        case EXPR_PVEC:
            /* Value equality: same length and equal elements. */
            return pv_equal(a->data.pvec, b->data.pvec);
#ifdef USE_MPFR
        case EXPR_MPFR:
            /* Equal iff same precision AND same value (matches SameQ
             * semantics: 1.`20 and 1.`30 are not SameQ even though
             * their values agree). */
            if (mpfr_get_prec(a->data.mpfr) != mpfr_get_prec(b->data.mpfr)) return false;
            return mpfr_equal_p(a->data.mpfr, b->data.mpfr) != 0;
#endif
    }
    return false;
  }
}

/* Does `e` mention one of names[0..n)?  An explicit-stack walk: it runs on the
 * whole right-hand side of an assignment (and of every stored rule, for
 * Return / OptionValue), and a chain nested through its heads
 * (Nest[g[#][x] &, y, 10^5]) is as deep as it is long, which overflowed the C
 * stack when this recursed into heads and arguments alike.  Depth-first, so a
 * mention near the root still answers early; the first 256 slots are on the C
 * stack, so an ordinary right-hand side never allocates. */
bool expr_mentions_any(const Expr* e, const char* const* names, size_t n) {
    const Expr* buf[256];
    const Expr** st = buf;
    size_t sp = 0, cap = 256;
    bool found = false;
    st[sp++] = e;
    while (sp > 0 && !found) {
        const Expr* x = st[--sp];
        if (x->type == EXPR_SYMBOL) {
            for (size_t i = 0; i < n; i++)
                if (names[i] == x->data.symbol.name) { found = true; break; }
            continue;
        }
        if (x->type != EXPR_FUNCTION) continue;
        size_t need = sp + x->data.function.arg_count + 1;
        if (need > cap) {
            size_t ncap = cap * 2;
            while (ncap < need) ncap *= 2;
            const Expr** grown = malloc(sizeof(*grown) * ncap);
            if (!grown) { found = true; break; }   /* OOM: answer conservatively */
            memcpy(grown, st, sizeof(*st) * sp);
            if (st != buf) free((void*)st);
            st = grown;
            cap = ncap;
        }
        /* push in reverse, so the head and then args[0] come off first */
        for (size_t i = x->data.function.arg_count; i > 0; i--)
            if (x->data.function.args[i - 1]) st[sp++] = x->data.function.args[i - 1];
        if (x->data.function.head) st[sp++] = x->data.function.head;
    }
    if (st != buf) free((void*)st);
    return found;
}

/* expr_compare lives in sort.c so the canonical-order policy stays in
 * one place alongside the user-facing Sort/OrderedQ builtins.  The
 * helpers it needs (is_atomic_numeric, expr_poly_degree, etc.) are
 * static there. */

/* ---------------------------------------------------------------------------
 * Packed-List hashing.
 *
 * expr_hash is FNV-1a, and the crucial property here is that it composes: a
 * child's hash is an independent full run seeded at FNV_OFFSET, folded into the
 * parent with (h ^= child; h *= FNV_PRIME) -- see the EXPR_FUNCTION arm. That is
 * what lets a packed list reproduce its materialised List's hash by walking the
 * buffer, with no allocation and no ndarray_to_nested_list call.
 *
 * Each helper below must stay byte-identical to expr_hash of the node
 * ndarray_buffer_element_to_expr would have built. tests/test_packed_list.c
 * asserts exactly that against the real materialised form, at every rank and
 * dtype, because a drift here fails silently and only in a hash table.
 * ------------------------------------------------------------------------- */
#define FNV_OFFSET 14695981039346656037ULL
#define FNV_PRIME  1099511628211ULL

static uint64_t fnv_mix(uint64_t h, uint64_t x) { return (h ^ x) * FNV_PRIME; }

/* The bits a double hashes by. expr_eq treats 0. and -0. as equal (==) and
 * every NaN as equal to every other, so both collapse to one representative:
 * equal expressions must hash equally, or a hash mismatch could not prove two
 * expressions different (FixedPoint's O(1) SameQ pre-check relies on it, as
 * do Union and Association lookup). */
static uint64_t real_hash_bits(double v) {
    if (v == 0.0) v = 0.0;
    else if (isnan(v)) v = NAN;
    uint64_t bits; memcpy(&bits, &v, 8);
    return bits;
}

static uint64_t hash_as_real(double v) {
    uint64_t bits = real_hash_bits(v);
    return fnv_mix(fnv_mix(FNV_OFFSET, (uint64_t)EXPR_REAL), bits);
}
static uint64_t hash_as_integer(int64_t v) {
    uint64_t bits; memcpy(&bits, &v, 8);
    return fnv_mix(fnv_mix(FNV_OFFSET, (uint64_t)EXPR_INTEGER), bits);
}
/* Hashes the bytes AS STORED in data.symbol.name -- symbols are interned, so
 * passing the SYM_* pointer hashes exactly what a real head node would. */
static uint64_t hash_as_symbol(const char* name) {
    uint64_t h = fnv_mix(FNV_OFFSET, (uint64_t)EXPR_SYMBOL);
    for (const char* s = name; s && *s; s++) h = fnv_mix(h, (uint8_t)*s);
    return h;
}
static uint64_t hash_as_complex(double re, double im) {
    uint64_t h = fnv_mix(FNV_OFFSET, (uint64_t)EXPR_FUNCTION);
    h = fnv_mix(h, hash_as_symbol(SYM_Complex));
    h = fnv_mix(h, hash_as_real(re));
    h = fnv_mix(h, hash_as_real(im));
    return h;
}

/* One axis level, mirroring rebuild_level's tree exactly. */
static uint64_t hash_packed_level(const Expr* a, int level, size_t* idx) {
    const NDArrayData* nd = &a->data.ndarray;
    if (level == nd->rank) {
        size_t k = (*idx)++;
        if (nd->dtype == NDT_INT64)
            return hash_as_integer(ndt_get_i(nd->data, k, nd->dtype));
        double re, im;
        ndt_get(nd->data, k, nd->dtype, &re, &im);
        return (ndt_is_complex(nd->dtype) && im != 0.0) ? hash_as_complex(re, im) : hash_as_real(re);
    }
    uint64_t h = fnv_mix(FNV_OFFSET, (uint64_t)EXPR_FUNCTION);
    h = fnv_mix(h, hash_as_symbol(SYM_List));
    for (int64_t i = 0; i < nd->dims[level]; i++)
        h = fnv_mix(h, hash_packed_level(a, level + 1, idx));
    return h;
}

/* Memoize `h` as e's hash.  Under MATHILDA_HASH_VERIFY a cache value that
 * survives must equal the freshly computed hash, or an in-place mutation
 * failed to invalidate. */
static uint64_t hash_store(const Expr* e, uint64_t h) {
#ifdef MATHILDA_HASH_VERIFY
    if (e->hash_cache && e->hash_cache != h) {
        fprintf(stderr,
                "MATHILDA_HASH_VERIFY: stale hash_cache on node type %d: "
                "cached %llu != computed %llu\n",
                (int)e->type, (unsigned long long)e->hash_cache,
                (unsigned long long)h);
        abort();
    }
#endif
    /* Benign mutable-cache write (like symbol.def / last_evaluated_at): store
     * the memoized hash so the next call is O(1). */
    ((Expr*)e)->hash_cache = h;
    return h;
}

/* The hash of an atom (any node but EXPR_FUNCTION). */
static uint64_t hash_atom(const Expr* e) {
    uint64_t h = 14695981039346656037ULL;
    const uint64_t prime = 1099511628211ULL;

    h ^= (uint64_t)e->type;
    h *= prime;

    switch (e->type) {
        case EXPR_INTEGER: {
            uint64_t v;
            memcpy(&v, &e->data.integer, 8);
            h ^= v; h *= prime;
            break;
        }
        case EXPR_REAL: {
            uint64_t v = real_hash_bits(e->data.real);
            h ^= v; h *= prime;
            break;
        }
        case EXPR_SYMBOL:
        case EXPR_STRING: {
            const char* s = e->data.symbol.name;
            if (s) {
                while (*s) {
                    h ^= (uint8_t)(*s++);
                    h *= prime;
                }
            }
            break;
        }
        case EXPR_FUNCTION:
            break;   /* never reached: expr_hash walks compounds itself */
        case EXPR_BIGINT: {
            /* An int64-sized BigInt (unnormalised: a 20-digit literal like
             * 000000000000000000001, or a producer that skipped
             * expr_bigint_normalize) is expr_eq to the Integer of the same
             * value, so it must hash identically -- otherwise Union,
             * DeleteDuplicates, Association lookup and Hash disagree with
             * SameQ. Restart the hash exactly as the EXPR_INTEGER arm does. */
            int64_t iv;
            if (expr_mpz_get_int64(e->data.bigint, &iv)) {
                uint64_t v;
                memcpy(&v, &iv, 8);
                h = 14695981039346656037ULL;
                h ^= (uint64_t)EXPR_INTEGER; h *= prime;
                h ^= v; h *= prime;
                break;
            }
            h ^= (uint64_t)(mpz_sgn(e->data.bigint) + 2);
            h *= prime;
            size_t nlimbs = mpz_size(e->data.bigint);
            for (size_t i = 0; i < nlimbs; i++) {
                h ^= mpz_getlimbn(e->data.bigint, i);
                h *= prime;
            }
            break;
        }
        case EXPR_NDARRAY: {
            /* A packed list must hash EXACTLY as the nested List it
             * materialises to, or an Association keyed by one cannot be looked
             * up with the other, and Union/DeleteDuplicates split a value in
             * two. See hash_packed_level. */
            if (e->data.ndarray.present_as == NDA_HEAD_LIST) {
                size_t idx = 0;
                /* Mirrors the materialised List's hash exactly; fall through to
                 * the shared cache-write tail rather than returning raw. */
                h = hash_packed_level(e, 0, &idx);
                break;
            }
            h ^= (uint64_t)e->data.ndarray.rank;
            h *= prime;
            h ^= (uint64_t)e->data.ndarray.dtype;
            h *= prime;
            size_t n = 1;
            for (int i = 0; i < e->data.ndarray.rank; i++) {
                h ^= (uint64_t)e->data.ndarray.dims[i];
                h *= prime;
                n *= (size_t)e->data.ndarray.dims[i];
            }
            /* Hash the raw buffer as bytes so all dtypes (incl. 4-byte float /
             * float32-complex) hash correctly. */
            const unsigned char* bytes = (const unsigned char*)e->data.ndarray.data;
            size_t nbytes = ndt_elem_size(e->data.ndarray.dtype) * n;
            for (size_t i = 0; i < nbytes; i++) {
                h ^= (uint64_t)bytes[i]; h *= prime;
            }
            break;
        }
        case EXPR_COMPILED:
            /* Structural hash, consistent with compiled_function_same. */
            h ^= compiled_function_identity(e->data.compiled); h *= prime;
            break;
        case EXPR_SPARSE:
            h ^= sp_hash(e->data.sparse); h *= prime;
            break;
        case EXPR_LINKEDLIST:
            /* Identity hash, stable across mutation (see expr_eq). */
            h ^= ll_id(e->data.llist) * UINT64_C(0x9E3779B97F4A7C15); h *= prime;
            break;
        case EXPR_PVEC:
            h ^= pv_hash(e->data.pvec); h *= prime;
            break;
#ifdef USE_MPFR
        case EXPR_MPFR: {
            /* Hash precision + IEEE double approximation. Not perfectly
             * collision-free across precisions with equal double value,
             * but it's a hash, not an equality. */
            h ^= (uint64_t)mpfr_get_prec(e->data.mpfr);
            h *= prime;
            double d = mpfr_get_d(e->data.mpfr, MPFR_RNDN);
            uint64_t v = real_hash_bits(d);
            h ^= v; h *= prime;
            break;
        }
#endif
    }
    return hash_store(e, h);
}

/* A memoized hash, or 0 when it must be computed. */
static inline uint64_t hash_cached(const Expr* e) {
#ifndef MATHILDA_HASH_VERIFY
    return e->hash_cache;
#else
    (void)e;
    return 0;
#endif
}

/* The structural hash.  A compound is
 *     h = mix(mix(FNV basis, EXPR_FUNCTION), hash(head)),
 *     then h = mix(h, hash(arg_i)) for each argument,
 * with mix(h, x) = (h ^ x) * FNV prime.  The walk is iterative, over an
 * explicit stack of (node, next child, running h) frames, so its depth is
 * bounded by the heap rather than the C stack: hashing Nest[f, x, 10^5] (and
 * so Union, DeleteDuplicates, an Association key of one) used to recurse once
 * per level and overflow.  Memoized: the hash is a pure function of the node's
 * structure, filled on first call and invalidated (expr_invalidate_hash) at
 * every in-place mutation.  A cached 0 is indistinguishable from "unhashed"
 * and simply recomputes -- harmless, since the recomputed value is identical. */
uint64_t expr_hash(const Expr* e) {
    if (!e) return 0;
    uint64_t c = hash_cached(e);
    if (c) return c;
    if (e->type != EXPR_FUNCTION) return hash_atom(e);

    const uint64_t basis = 14695981039346656037ULL;
    const uint64_t prime = 1099511628211ULL;
    typedef struct { const Expr* n; size_t next; uint64_t h; } HashFrame;
    HashFrame local[64];
    HashFrame* st = local;
    size_t cap = sizeof local / sizeof local[0], top = 0;
    st[0].n = e; st[0].next = 0; st[0].h = (basis ^ (uint64_t)EXPR_FUNCTION) * prime;
    for (;;) {
        HashFrame* f = &st[top];
        if (f->next <= f->n->data.function.arg_count) {
            /* next == 0 is the head, next == k the k-th argument */
            const Expr* ch = f->next == 0 ? f->n->data.function.head
                                          : f->n->data.function.args[f->next - 1];
            f->next++;
            uint64_t hc;
            if (!ch) hc = 0;
            else if ((hc = hash_cached(ch)) != 0) { /* memoized */ }
            else if (ch->type != EXPR_FUNCTION) hc = hash_atom(ch);
            else {
                if (top + 1 == cap) {
                    size_t ncap = cap * 2;
                    HashFrame* ns = (HashFrame*)malloc(ncap * sizeof *ns);
                    if (!ns) { mth_nomem_abort(); return 0; }
                    memcpy(ns, st, cap * sizeof *ns);
                    if (st != local) free(st);
                    st = ns; cap = ncap;
                }
                top++;
                st[top].n = ch; st[top].next = 0;
                st[top].h = (basis ^ (uint64_t)EXPR_FUNCTION) * prime;
                continue;
            }
            f->h = (f->h ^ hc) * prime;
            continue;
        }
        uint64_t done = hash_store(f->n, f->h);
        if (top == 0) {
            if (st != local) free(st);
            return done;
        }
        top--;
        st[top].h = (st[top].h ^ done) * prime;
    }
}

