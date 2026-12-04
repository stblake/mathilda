/* eval_fused.c -- Mod of an integer polynomial expression, in one pass.
 *
 * Mod[u q, p], Mod[l^2 - x1 - x2, p], Mod[a^k, m]: the inner loop of every
 * hand-written modular algorithm (elliptic-curve formulas, ECDSA, Cipolla,
 * Blum-Blum-Shub, Garner, Shamir).  The ordinary evaluation dispatches each
 * Times / Plus / Power on its own, builds an unreduced bignum Expr for every
 * intermediate, and only then reduces: a 256-bit Mod[u q, p] step cost about
 * 1 us, almost all of it dispatch and allocation, against 0.3 us of GMP work.
 *
 * eval_fused_mod is consulted when the evaluator meets Mod[x, m] BEFORE its
 * arguments are evaluated.  It succeeds only when x is a tree of Plus, Times
 * and Power with a non-negative integer exponent whose leaves are integers,
 * or symbols whose value is a plain integer (x = 5, not x := f[]), and m is
 * such a leaf too and nonzero.  The value is then computed in mpz arithmetic,
 * reducing intermediates mod m (exact for +, *, and powers), and returned as
 * the integer the ordinary evaluation would give.  Anything else -- a symbolic
 * or rational leaf, a negative exponent, Mod[x, 0], a user rule or Hold
 * attribute on Plus, Times, Power or Mod, a leaf symbol with a conditional or
 * non-integer value -- gives
 * NULL and the ordinary path runs, so the answer never depends on whether the
 * fast path fired.
 *
 * Reading a leaf symbol records the dependency (eval_dep_note) exactly as
 * evaluating it would, so the fixed-point memo sees the same reads.
 *
 * Memory: e is borrowed; the result is fresh. */

#include "eval_fused.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include <gmp.h>
#include <stdbool.h>
#include <stddef.h>

/* Tree size and depth caps: the walk is for formula-sized expressions; a
 * larger tree goes the ordinary way (and pays nothing much for the attempt). */
#define FUSED_MAX_NODES 64
#define FUSED_MAX_DEPTH 8
/* An exponent whose unreduced power would be larger than this many bits is
 * left to the ordinary path, so a power the unfused evaluation could not
 * represent is not given a value here. */
#define FUSED_MAX_POW_BITS (UINT64_C(1) << 34)

/* A head with no user rules (DownValues on Plus, Times, ... after Unprotect),
 * so the builtin is what the ordinary evaluation would run.  The SymbolDef
 * nodes are permanent, so they are looked up once. */
static bool plain_def(SymbolDef** cache, const char* name) {
    if (!*cache) *cache = symtab_get_def(name);
    /* A Hold attribute (a user's SetAttributes after Unprotect) would leave
     * the inner expression unevaluated on the ordinary path. */
    const uint32_t hold = ATTR_HOLDFIRST | ATTR_HOLDREST | ATTR_HOLDALL | ATTR_HOLDALLCOMPLETE;
    return !(*cache)->down_values && !(*cache)->sub_values && !((*cache)->attributes & hold);
}
static SymbolDef* g_def_plus;
static SymbolDef* g_def_times;
static SymbolDef* g_def_power;
static SymbolDef* g_def_mod;

/* The integer value of a leaf, borrowed: an Integer / BigInt atom, or a symbol
 * whose first OwnValue is the bare-symbol rule with an integer right-hand side
 * (immediate or delayed: an integer evaluates to itself either way). */
static const Expr* int_leaf(const Expr* x) {
    if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT) return x;
    if (x->type != EXPR_SYMBOL) return NULL;
    SymbolDef* d = x->data.symbol.def;
    if (!d) {
        d = symtab_get_def(x->data.symbol.name);
        ((Expr*)x)->data.symbol.def = d;
    }
    Rule* r = d->own_values;
    if (!r || r->pattern->type != EXPR_SYMBOL ||
        r->pattern->data.symbol.name != x->data.symbol.name) return NULL;
    const Expr* v = r->replacement;
    if (v->type != EXPR_INTEGER && v->type != EXPR_BIGINT) return NULL;
    eval_dep_note(d);
    return v;
}

static void leaf_to_mpz(mpz_t out, const Expr* v) {
    if (v->type == EXPR_INTEGER) mth_mpz_set_i64(out, v->data.integer);
    else mpz_set(out, v->data.bigint);
}

typedef struct {
    const mpz_t* m;
    size_t mbits;             /* bits of |m| */
    int nodes;
} Fuse;

static bool head_allowed(const char* sym) {
    if (sym == SYM_Plus) return plain_def(&g_def_plus, SYM_Plus);
    if (sym == SYM_Times) return plain_def(&g_def_times, SYM_Times);
    return plain_def(&g_def_power, SYM_Power);
}

/* Intermediates are any representative of their class mod m: one is reduced
 * (truncating) only once it has outgrown m, and the caller's final floor
 * reduction gives Mod's representative.  Reducing every leaf and every step
 * cost three divisions for Mod[a b, p] where one is needed. */
static inline void fuse_trim(const Fuse* F, mpz_t x) {
    if (mpz_sizeinbase(x, 2) > F->mbits) mpz_tdiv_r(x, x, *F->m);
}

static bool fuse_eval(Fuse* F, mpz_t out, const Expr* x, int depth);

/* The operand x of a Plus / Times: a leaf's own mpz when it is a BigInt no
 * larger than m (no copy), else its value computed into tmp (initialised on
 * first use; *tmp_live says so).  NULL when x is not fusable. */
static const mpz_t* fuse_operand(Fuse* F, const Expr* x, mpz_t tmp, bool* tmp_live, int depth) {
    const Expr* v = int_leaf(x);
    if (v && v->type == EXPR_BIGINT && mpz_sizeinbase(v->data.bigint, 2) <= F->mbits) {
        if (++F->nodes > FUSED_MAX_NODES) return NULL;
        return (const mpz_t*)&v->data.bigint;
    }
    if (!*tmp_live) { mpz_init(tmp); *tmp_live = true; }
    return fuse_eval(F, tmp, x, depth) ? (const mpz_t*)tmp : NULL;
}

/* out = a value congruent to x mod m, or false when x is not fusable. */
static bool fuse_eval(Fuse* F, mpz_t out, const Expr* x, int depth) {
    if (++F->nodes > FUSED_MAX_NODES || depth > FUSED_MAX_DEPTH) return false;
    const Expr* v = int_leaf(x);
    if (v) {
        leaf_to_mpz(out, v);
        fuse_trim(F, out);
        return true;
    }
    if (x->type != EXPR_FUNCTION || x->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = x->data.function.head->data.symbol.name;
    size_t n = x->data.function.arg_count;
    if (h == SYM_Plus || h == SYM_Times) {
        if (n == 0 || !head_allowed(h)) return false;
        mpz_t t;
        bool t_live = false, ok = true;
        const mpz_t* a = fuse_operand(F, x->data.function.args[0], t, &t_live, depth + 1);
        if (!a) ok = false;
        else if (a != (const mpz_t*)t) mpz_set(out, *a);
        else mpz_swap(out, t);
        for (size_t i = 1; ok && i < n; i++) {
            const mpz_t* b = fuse_operand(F, x->data.function.args[i], t, &t_live, depth + 1);
            if (!b) { ok = false; break; }
            if (h == SYM_Plus) mpz_add(out, out, *b);
            else { mpz_mul(out, out, *b); fuse_trim(F, out); }
        }
        if (ok && h == SYM_Plus) fuse_trim(F, out);
        if (t_live) mpz_clear(t);
        return ok;
    }
    if (h == SYM_Power && n == 2) {
        if (!head_allowed(h)) return false;
        const Expr* k = int_leaf(x->data.function.args[1]);
        if (!k) return false;
        mpz_t e;
        mpz_init(e);
        leaf_to_mpz(e, k);
        const Expr* bl = int_leaf(x->data.function.args[0]);
        bool ok = mpz_sgn(e) >= 0;
        if (ok && bl) {
            /* Refuse a power the ordinary path could not build unreduced. */
            size_t bbits = bl->type == EXPR_INTEGER ? 64 : mpz_sizeinbase(bl->data.bigint, 2);
            ok = mpz_sizeinbase(e, 2) <= 40 &&
                 (double)bbits * mpz_get_d(e) <= (double)FUSED_MAX_POW_BITS;
            /* 0^0 is Indeterminate, with a message: Power's to give. */
            if (ok && mpz_sgn(e) == 0) {
                bool zero = bl->type == EXPR_INTEGER ? bl->data.integer == 0
                                                     : mpz_sgn(bl->data.bigint) == 0;
                ok = !zero;
            }
        } else if (ok) {
            /* A compound base: its unreduced size (and whether it is 0) is
             * not known here, so only small positive exponents. */
            ok = mpz_sgn(e) > 0 && mpz_cmp_ui(e, 64) <= 0;
        }
        if (ok) ok = fuse_eval(F, out, x->data.function.args[0], depth + 1);
        if (ok) {
            if (mpz_sizeinbase(e, 2) <= 6) {
                /* x^2, x^3, ...: plain square-and-multiply.  mpz_powm's
                 * Montgomery set-up cost more than the one product of the
                 * common Mod[x^2, n] (Blum-Blum-Shub at 1024 bits). */
                unsigned long k = mpz_get_ui(e);
                mpz_t b;
                mpz_init_set(b, out);
                mpz_set_ui(out, 1);
                for (int bit = 5; bit >= 0; bit--) {
                    mpz_mul(out, out, out);
                    fuse_trim(F, out);
                    if ((k >> bit) & 1) { mpz_mul(out, out, b); fuse_trim(F, out); }
                }
                mpz_clear(b);
            } else {
                mpz_powm(out, out, e, *F->m);     /* in [0, |m|) */
            }
        }
        mpz_clear(e);
        return ok;
    }
    return false;
}

Expr* eval_fused_mod(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return NULL;
    const Expr* x = e->data.function.args[0];
    /* Only a compound first argument is worth the walk: Mod[5, 3] and
     * Mod[u, p] are already a single dispatch. */
    if (x->type != EXPR_FUNCTION) return NULL;
    const Expr* mv = int_leaf(e->data.function.args[1]);
    if (!mv) return NULL;
    if (!plain_def(&g_def_mod, SYM_Mod)) return NULL;
    mpz_t mloc;
    const mpz_t* m;
    bool mloc_live = false;
    if (mv->type == EXPR_BIGINT) m = (const mpz_t*)&mv->data.bigint;
    else {
        if (mv->data.integer == 0) return NULL;              /* Mod::indet */
        mpz_init(mloc);
        mth_mpz_set_i64(mloc, mv->data.integer);
        m = (const mpz_t*)&mloc;
        mloc_live = true;
    }
    Expr* out = NULL;
    if (mpz_sgn(*m) != 0) {
        mpz_t r;
        mpz_init(r);
        Fuse F = { m, mpz_sizeinbase(*m, 2), 0 };
        if (fuse_eval(&F, r, x, 0)) {
            mpz_fdiv_r(r, r, *m);                            /* Mod's sign: m's */
            out = expr_bigint_normalize(expr_new_bigint_take(r));
        } else {
            mpz_clear(r);
        }
    }
    if (mloc_live) mpz_clear(mloc);
    return out;
}
