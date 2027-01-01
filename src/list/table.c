#include "list_common.h"
#include "linkedlist.h"
#include "table.h"
#include "../mth_machine_elem.h"   /* the builtins' machine elementary functions */
#include "../term/term_progress.h"   /* the REPL spinner's loop progress */
#include "compile/autocompile.h"
#include "iter.h"
#include "../pack.h"
#include "numeric.h"       /* numeric_mpq_to_double */
#include "checked_int.h"   /* ci_*_i64 */
#include "checked_alloc.h" /* mth_alloc_ok, mth_nomem_abort */
#include <gmp.h>
#include <complex.h>   /* csin & co.: the builtins' machine formula */
#include <float.h>     /* DBL_MIN */
#include "compile/compile_underflow.h"   /* E9 */

/* Table's elements are user-visible, so a compiled element that underflowed
 * (the IEEE flag, or a subnormal value) is left to the interpreter, which
 * keeps it at machine precision in MPFR: Table[x x, {x, {1.*^-200}}] was
 * {0.} (numeric-tower review E9). A false / NULL here takes the existing
 * per-element fallback. */
/* The packed loop's per-element step: the flag is read once per BUFFER by
 * the caller (table_ac_loop_underflowed), not per element. */
static bool table_ac_real(const AutoCompiled* ac, const double* xs, double* out) {
    return autocompiled_eval_real(ac, xs, out) && !cvm_subnormal(*out);
}
static Expr* table_ac_boxed(const AutoCompiled* ac, const double* xs) {
    cvm_fpflags_clear();
    Expr* e = autocompiled_eval_boxed(ac, xs);
    if (e && (cvm_fpflags_raised() || (e->type == EXPR_REAL && cvm_subnormal(e->data.real)))) {
        expr_free(e);
        return NULL;
    }
    return e;
}


/* Element backstop for a finite Table range, matching Sum's SUM_MAX_FINITE_TERMS
 * and Product's PRODUCT_MAX_FINITE_TERMS. Reaching it returns Table[...]
 * unevaluated rather than silently truncating (the old 1000000 cap did the
 * latter, and at a hundredth of this size — so Table[i,{i,1,2000000}] came back
 * with 1000001 elements). With the exact termination test in iter_range_continue
 * a well-formed finite range terminates on its own; this only guards a range
 * whose element count genuinely exceeds the limit. */
#define TABLE_MAX_FINITE_ELEMENTS 100000000LL

/* ===========================================================================
 * Exact-rational body kernel for an integer iterator.
 *
 * Table[N[1/((i + j - 1) (i + j - 2)/2 + j)], {i, n}, {j, n}] spent ~2 us per
 * element in the evaluator -- rebuilding and re-evaluating the Plus / Times /
 * Power tree, making a Rational, then N -- against a few ns of arithmetic.
 * The machine auto-compiler cannot take it: the iterator is an exact Integer,
 * so the interpreter's answer is the EXACT value (correctly rounded by N), and
 * a double evaluation with intermediate roundings would differ in the last
 * bits.
 *
 * So this kernel evaluates the body exactly, in int64 rationals with
 * overflow-checked arithmetic. Exact rational arithmetic has one answer, so
 * every element it completes equals the interpreter's; an element it cannot
 * complete (an overflow, a zero base to a negative power, a non-integer
 * exponent, Factorial out of range) is handed to the interpreter on its own,
 * which then produces the authoritative value and any message. A top-level
 * N[g] / N[g, MachinePrecision] rounds the exact quotient once, the same
 * correctly-rounded conversion numericalize applies to a Rational leaf.
 *
 * Accepted body: integer and int64-Rational literals, the iterator, any other
 * symbol whose OwnValue is already an exact int64 number (an enclosing
 * iterator, a constant n), combined by Plus, Times, Power, Abs, Min, Max and
 * Factorial. Nothing else -- no user rule ever runs, so skipping the evaluator
 * is not observable.
 *
 * Under a top-level N, also Sin, Cos, Tan, Sinh and Cosh of an exact INTEGER
 * (Table[N[Cos[i j]/(i + j)], ...]).  The interpreter keeps Cos[6] symbolic,
 * folds every exact factor of a product into one Rational (Times is Flat) and
 * every exact term of a sum into one number, and N then numericalises the
 * leaves and multiplies / adds the machine numbers.  So an inexact value is
 * carried as a DEFERRED product coef * atom -- coef the exact Rational, atom
 * the machine value of the one transcendental factor -- and materialised
 * exactly where N would form it: as N[coef] * atom, or N[c] + N[coef] * atom
 * inside a sum.  A product or sum with two inexact operands, a transcendental
 * of a non-integer, a power or Abs/Min/Max of an inexact value, or a
 * non-normal result hands that ELEMENT to the interpreter: there the exact
 * evaluator's term merging or a different numericalisation could change the
 * rounding.  The machine value of f[k] is the builtin's own formula,
 * mth_<f>_machine_z (src/mth_machine_elem.h: the real libm function for a
 * real k), and f[0] is the exact
 * 0 or 1 the builtin returns. Compiled once per Table call (a nested Table recompiles
 * its inner body per outer value, which is what folds the outer iterator in
 * as a constant).
 * ======================================================================== */
typedef struct { int64_t n, d; } TxRat;          /* d > 0, gcd(|n|, d) = 1 */

typedef enum {
    TX_CONST, TX_VAR, TX_PLUS, TX_TIMES, TX_POWER, TX_ABS, TX_MIN, TX_MAX, TX_FACT,
    TX_FN                       /* machine mode only: a = TxFn */
} TxOp;

typedef enum { TXF_SIN, TXF_COS, TXF_TAN, TXF_SINH, TXF_COSH } TxFn;

typedef struct { uint8_t op; int32_t a; } TxInsn;

typedef struct {
    TxInsn* code;   size_t ncode, ccode;
    TxRat*  consts; size_t nconst, cconst;
    long    depth, max_depth;
    bool    ok;
    bool    machine;            /* body was N[g]: answer the rounded double */
    bool    has_fn;             /* contains TX_FN: run by tx_run_machine */
    const char* var;            /* interned iterator name */
} TxProg;

/* Binary gcd of a, b >= 0: shifts and subtractions only. The Euclidean
 * loop's 64-bit divisions dominated the kernel's cost (~40 cycles each). */
static int tx_ctz(uint64_t v) {                  /* v != 0 */
#if defined(__GNUC__)
    return __builtin_ctzll(v);
#else
    int k = 0;
    while (!(v & 1)) { v >>= 1; k++; }
    return k;
#endif
}
static int64_t tx_gcd(int64_t a0, int64_t b0) {
    uint64_t a = (uint64_t)a0, b = (uint64_t)b0;
    if (a == 0) return (int64_t)b;
    if (b == 0 || a == 1 || b == 1) return a == 0 ? (int64_t)b : (b == 0 ? (int64_t)a : 1);
    int sh = tx_ctz(a | b);
    a >>= tx_ctz(a);
    do {
        b >>= tx_ctz(b);
        if (a > b) { uint64_t t = a; a = b; b = t; }
        if (a == 1) break;                       /* coprime odd parts */
        b -= a;
    } while (b);
    return (int64_t)(a << sh);
}

static void tx_emit(TxProg* p, TxOp op, int32_t a, long delta) {
    if (!p->ok) return;
    if (p->ncode == p->ccode) {
        size_t nc = p->ccode ? 2 * p->ccode : 32;
        TxInsn* g = realloc(p->code, nc * sizeof(TxInsn));
        if (!g) { p->ok = false; return; }
        p->code = g; p->ccode = nc;
    }
    p->code[p->ncode].op = (uint8_t)op;
    p->code[p->ncode].a = a;
    p->ncode++;
    p->depth += delta;
    if (p->depth > p->max_depth) p->max_depth = p->depth;
}

static void tx_const(TxProg* p, int64_t n, int64_t d) {
    if (!p->ok) return;
    if (n == INT64_MIN || d <= 0) { p->ok = false; return; }
    if (p->nconst == p->cconst) {
        size_t nc = p->cconst ? 2 * p->cconst : 8;
        TxRat* g = realloc(p->consts, nc * sizeof(TxRat));
        if (!g) { p->ok = false; return; }
        p->consts = g; p->cconst = nc;
    }
    p->consts[p->nconst].n = n;
    p->consts[p->nconst].d = d;
    tx_emit(p, TX_CONST, (int32_t)p->nconst++, +1);
}

/* Parameter bindings while compiling an inlined pure function: a parameter
 * (named, or Slot[k] when `slots`) compiles as its argument expression, which
 * is compiled in the CALLER's environment -- exactly beta-reduction. */
typedef struct TxEnv {
    const char* const* names;    /* NULL for a slot function */
    const Expr* const* args;
    size_t n;
    const struct TxEnv* parent;
} TxEnv;

#define TX_MAX_INLINE_DEPTH 16

static void tx_walk(TxProg* p, const Expr* e, const TxEnv* env, int depth);

/* The pure Function a call head names, when finding it is a pure lookup:
 *   - a symbol whose OwnValue is a Function (f = Function[...]; f[i, j]);
 *   - sym[lits...] matching a literal DownValue of sym exactly, when EVERY
 *     DownValue of sym is literal and sym has no OwnValue (ent[1] =
 *     Function[...]; ent[1][i, j]). Literal rules are tried first and an
 *     exact match is unique, so this is the rule the interpreter applies.
 * NULL otherwise. Nothing is evaluated. */
static const Expr* tx_lookup_function(const Expr* h) {
    const Expr* v = NULL;
    if (h->type == EXPR_SYMBOL) {
        SymbolDef* def = symtab_lookup(h->data.symbol.name);
        if (def && def->own_values && !def->own_values->next)
            v = def->own_values->replacement;
    } else if (h->type == EXPR_FUNCTION && h->data.function.head->type == EXPR_SYMBOL) {
        SymbolDef* def = symtab_lookup(h->data.function.head->data.symbol.name);
        if (!def || def->own_values || !def->down_values) return NULL;
        for (const Rule* r = def->down_values; r; r = r->next) {
            if (!r->literal || r->scoped_cond) return NULL;
            if (!v && expr_eq(r->pattern, (Expr*)h)) v = r->replacement;
        }
    }
    if (!v || v->type != EXPR_FUNCTION || v->data.function.head->type != EXPR_SYMBOL ||
        v->data.function.head->data.symbol.name != SYM_Function) return NULL;
    size_t fa = v->data.function.arg_count;
    if (fa != 1 && fa != 2) return NULL;          /* no attribute argument */
    return v;
}

/* Compile f[args...] for a pure function f by inlining its body. */
static void tx_inline_call(TxProg* p, const Expr* fn, const Expr* call,
                           const TxEnv* env, int depth) {
    if (depth >= TX_MAX_INLINE_DEPTH) { p->ok = false; return; }
    size_t argc = call->data.function.arg_count;
    const char* names[16];
    TxEnv inner = { NULL, (const Expr* const*)call->data.function.args, argc, env };
    const Expr* body;
    if (fn->data.function.arg_count == 1) {
        body = fn->data.function.args[0];         /* Function[body]: slots */
    } else {
        const Expr* ps = fn->data.function.args[0];
        body = fn->data.function.args[1];
        if (ps->type == EXPR_SYMBOL) {
            if (argc != 1) { p->ok = false; return; }
            names[0] = ps->data.symbol.name;
        } else if (ps->type == EXPR_FUNCTION && ps->data.function.head->type == EXPR_SYMBOL &&
                   ps->data.function.head->data.symbol.name == SYM_List &&
                   ps->data.function.arg_count == argc && argc <= 16) {
            for (size_t i = 0; i < argc; i++) {
                if (ps->data.function.args[i]->type != EXPR_SYMBOL) { p->ok = false; return; }
                names[i] = ps->data.function.args[i]->data.symbol.name;
            }
        } else {
            p->ok = false;
            return;
        }
        inner.names = names;
    }
    tx_walk(p, body, &inner, depth + 1);
}

static void tx_walk(TxProg* p, const Expr* e, const TxEnv* env, int depth) {
    if (!p->ok) return;
    int64_t rn, rd;
    if (e->type == EXPR_INTEGER) { tx_const(p, e->data.integer, 1); return; }
    if (e->type == EXPR_SYMBOL) {
        if (env && env->names)
            for (size_t i = 0; i < env->n; i++)
                if (env->names[i] == e->data.symbol.name) {
                    tx_walk(p, env->args[i], env->parent, depth);
                    return;
                }
        if (e->data.symbol.name == p->var) { tx_emit(p, TX_VAR, 0, +1); return; }
        /* A symbol already holding an exact int64 number is a constant for the
         * whole run: the accepted body cannot assign anything. */
        SymbolDef* def = symtab_lookup(e->data.symbol.name);
        const Expr* v = (def && def->own_values) ? def->own_values->replacement : NULL;
        if (v && v->type == EXPR_INTEGER) { tx_const(p, v->data.integer, 1); return; }
        if (v && is_rational(v, &rn, &rd)) { tx_const(p, rn, rd); return; }
        p->ok = false;
        return;
    }
    if (e->type != EXPR_FUNCTION) { p->ok = false; return; }
    const Expr* head = e->data.function.head;
    size_t argc = e->data.function.arg_count;
    if (head->type == EXPR_SYMBOL && head->data.symbol.name == SYM_Slot) {
        /* Slot[k] of the innermost slot function. */
        if (!env || env->names || argc != 1 || e->data.function.args[0]->type != EXPR_INTEGER) {
            p->ok = false;
            return;
        }
        int64_t k = e->data.function.args[0]->data.integer;
        if (k < 1 || (uint64_t)k > env->n) { p->ok = false; return; }
        tx_walk(p, env->args[k - 1], env->parent, depth);
        return;
    }
    if (is_rational(e, &rn, &rd)) { tx_const(p, rn, rd); return; }
    TxOp op = TX_CONST;
    bool known = false;
    if (head->type == EXPR_SYMBOL && argc == 1 && p->machine) {
        const char* h = head->data.symbol.name;
        int fn = h == SYM_Sin ? TXF_SIN : h == SYM_Cos ? TXF_COS : h == SYM_Tan ? TXF_TAN :
                 h == SYM_Sinh ? TXF_SINH : h == SYM_Cosh ? TXF_COSH : -1;
        if (fn >= 0) {
            tx_walk(p, e->data.function.args[0], env, depth);
            tx_emit(p, TX_FN, fn, 0);
            p->has_fn = true;
            return;
        }
    }
    if (head->type == EXPR_SYMBOL) {
        const char* h = head->data.symbol.name;
        known = true;
        if      (h == SYM_Plus  && argc >= 1) op = TX_PLUS;
        else if (h == SYM_Times && argc >= 1) op = TX_TIMES;
        else if (h == SYM_Power && argc == 2) op = TX_POWER;
        else if (h == SYM_Abs   && argc == 1) op = TX_ABS;
        else if (h == SYM_Min   && argc >= 1) op = TX_MIN;
        else if (h == SYM_Max   && argc >= 1) op = TX_MAX;
        else if (h == SYM_Factorial && argc == 1) op = TX_FACT;
        else known = false;
    }
    if (!known) {
        /* A call of a pure function the head names by lookup: inline it. */
        const Expr* fn = tx_lookup_function(head);
        if (!fn) { p->ok = false; return; }
        tx_inline_call(p, fn, e, env, depth);
        return;
    }
    if (argc > 1000000) { p->ok = false; return; }
    for (size_t i = 0; i < argc; i++) tx_walk(p, e->data.function.args[i], env, depth);
    tx_emit(p, op, (int32_t)argc, 1 - (long)argc);
}

static void tx_free(TxProg* p) { free(p->code); free(p->consts); }

/* Compile `body` over iterator `var`. False (nothing to free) to decline. */
static bool tx_compile(TxProg* p, const Expr* body, const Expr* var) {
    memset(p, 0, sizeof(*p));
    p->ok = true;
    p->var = var->data.symbol.name;
    if (body->type == EXPR_FUNCTION && body->data.function.head->type == EXPR_SYMBOL &&
        body->data.function.head->data.symbol.name == SYM_N &&
        (body->data.function.arg_count == 1 ||
         (body->data.function.arg_count == 2 &&
          body->data.function.args[1]->type == EXPR_SYMBOL &&
          body->data.function.args[1]->data.symbol.name == SYM_MachinePrecision))) {
        p->machine = true;
        body = body->data.function.args[0];
    }
    tx_walk(p, body, NULL, 0);
    if (!p->ok || p->depth != 1) { tx_free(p); return false; }
    return true;
}

/* r = a + b; false on overflow. */
static bool tx_add(TxRat a, TxRat b, TxRat* r) {
    int64_t x, y, n, d;
    if (a.d == 1 && b.d == 1) {
        if (ci_add_i64(a.n, b.n, &n) || n == INT64_MIN) return false;
        r->n = n; r->d = 1;
        return true;
    }
    if (a.d == 1 || b.d == 1) {
        /* integer + p/q = (integer q + p)/q, already reduced: gcd(kq + p, q)
         * = gcd(p, q) = 1. No gcd loop. */
        if (b.d == 1) { TxRat t = a; a = b; b = t; }      /* a is the integer */
        if (ci_mul_i64(a.n, b.d, &x) || ci_add_i64(x, b.n, &n) || n == INT64_MIN)
            return false;
        r->n = n; r->d = b.d;
        return true;
    }
    if (ci_mul_i64(a.n, b.d, &x) || ci_mul_i64(b.n, a.d, &y) ||
        ci_add_i64(x, y, &n) || ci_mul_i64(a.d, b.d, &d) || n == INT64_MIN) return false;
    int64_t g = tx_gcd(n < 0 ? -n : n, d);
    if (g > 1) { n /= g; d /= g; }
    r->n = n; r->d = d;
    return true;
}

/* r = a * b, cross-reduced first so the products stay small. */
static bool tx_mul(TxRat a, TxRat b, TxRat* r) {
    if (a.d == 1 && b.d == 1) {
        int64_t n;
        if (ci_mul_i64(a.n, b.n, &n) || n == INT64_MIN) return false;
        r->n = n; r->d = 1;
        return true;
    }
    int64_t g1 = tx_gcd(a.n < 0 ? -a.n : a.n, b.d);   /* >= 1: b.d >= 1 */
    int64_t g2 = tx_gcd(b.n < 0 ? -b.n : b.n, a.d);
    int64_t n, d;
    if (g1 > 1) { a.n /= g1; b.d /= g1; }
    if (g2 > 1) { b.n /= g2; a.d /= g2; }
    if (ci_mul_i64(a.n, b.n, &n) || ci_mul_i64(a.d, b.d, &d) ||
        n == INT64_MIN) return false;
    if (n == 0) d = 1;
    r->n = n; r->d = d;
    return true;
}

/* *c = sign(a - b); false on overflow. */
static bool tx_cmp(TxRat a, TxRat b, int* c) {
    int64_t x, y;
    if (ci_mul_i64(a.n, b.d, &x) || ci_mul_i64(b.n, a.d, &y)) return false;
    *c = (x < y) ? -1 : (x > y);
    return true;
}

static const int64_t TX_FACTORIALS[21] = {
    INT64_C(1), INT64_C(1), INT64_C(2), INT64_C(6), INT64_C(24), INT64_C(120),
    INT64_C(720), INT64_C(5040), INT64_C(40320), INT64_C(362880), INT64_C(3628800),
    INT64_C(39916800), INT64_C(479001600), INT64_C(6227020800), INT64_C(87178291200),
    INT64_C(1307674368000), INT64_C(20922789888000), INT64_C(355687428096000),
    INT64_C(6402373705728000), INT64_C(121645100408832000), INT64_C(2432902008176640000)
};

/* Evaluate at iterator value `x`. False: this element must be interpreted. */
static bool tx_run(const TxProg* p, int64_t x, TxRat* stack, TxRat* out) {
    size_t sp = 0;
    for (size_t i = 0; i < p->ncode; i++) {
        const TxInsn* in = &p->code[i];
        switch ((TxOp)in->op) {
            case TX_CONST: stack[sp++] = p->consts[in->a]; break;
            case TX_VAR:   /* INT64_MIN has no negation: let the interpreter */
                           if (x == INT64_MIN) return false;
                           stack[sp].n = x; stack[sp].d = 1; sp++; break;
            case TX_PLUS: case TX_TIMES: {
                size_t k = (size_t)in->a, base = sp - k;
                TxRat acc = stack[base];
                for (size_t j = 1; j < k; j++) {
                    bool ok = (in->op == TX_PLUS) ? tx_add(acc, stack[base + j], &acc)
                                                  : tx_mul(acc, stack[base + j], &acc);
                    if (!ok) return false;
                }
                sp = base;
                stack[sp++] = acc;
                break;
            }
            case TX_MIN: case TX_MAX: {
                size_t k = (size_t)in->a, base = sp - k;
                TxRat acc = stack[base];
                for (size_t j = 1; j < k; j++) {
                    int c;
                    if (!tx_cmp(stack[base + j], acc, &c)) return false;
                    if ((in->op == TX_MIN) ? (c < 0) : (c > 0)) acc = stack[base + j];
                }
                sp = base;
                stack[sp++] = acc;
                break;
            }
            case TX_POWER: {
                TxRat b = stack[sp - 2], e = stack[sp - 1];
                sp -= 2;
                if (e.d != 1) return false;                 /* a radical */
                int64_t k = e.n, n = b.n, d = b.d;
                if (k == 0) {
                    if (n == 0) return false;               /* 0^0: Indeterminate */
                    n = 1; d = 1;
                } else {
                    if (k < 0) {
                        if (n == 0) return false;           /* 1/0: ComplexInfinity */
                        if (k == INT64_MIN) return false;   /* -k does not exist */
                        int64_t t = n; n = d; d = t;        /* invert, sign to n */
                        if (d < 0) { n = -n; d = -d; }
                        k = -k;
                    }
                    if (ci_powi_i64(n, k, &n) || ci_powi_i64(d, k, &d) ||
                        n == INT64_MIN || d == INT64_MIN) return false;
                }
                stack[sp].n = n; stack[sp].d = d; sp++;
                break;
            }
            case TX_ABS:
                if (stack[sp - 1].n < 0) stack[sp - 1].n = -stack[sp - 1].n;
                break;
            case TX_FACT: {
                TxRat a = stack[sp - 1];
                if (a.d != 1 || a.n < 0 || a.n > 20) return false;
                stack[sp - 1].n = TX_FACTORIALS[a.n];
                break;
            }
            case TX_FN: return false;               /* tx_run_machine's */
        }
    }
    *out = stack[0];
    return true;
}

/* int64 -> mpz without assuming long is 64 bits (LLP64). */
static void tx_mpz_set_i64(mpz_ptr z, int64_t v) {
    uint64_t m = v < 0 ? (uint64_t)0 - (uint64_t)v : (uint64_t)v;
    mpz_import(z, 1, 1, sizeof(uint64_t), 0, 0, &m);
    if (v < 0) mpz_neg(z, z);
}

static void tx_mpq_set(mpq_ptr q, TxRat r) {       /* r already canonical */
    tx_mpz_set_i64(mpq_numref(q), r.n);
    tx_mpz_set_i64(mpq_denref(q), r.d);
}

/* The double N gives a Rational/Integer leaf: one correctly-rounded division
 * when both parts are exact doubles, else the exact rounding numericalize uses. */
static double tx_to_double(TxRat r) {
    const int64_t lim = INT64_C(1) << 53;
    if (r.n <= lim && r.n >= -lim && r.d <= lim)
        return (double)r.n / (double)r.d;
    mpq_t q;
    mpq_init(q);
    tx_mpq_set(q, r);
    double v = numeric_mpq_to_double(q);
    mpq_clear(q);
    return v;
}


/* ---- machine tier: transcendental leaves under N -----------------------
 * A stack value is exact (r) or the deferred product r * atom (see the kernel
 * comment above).  Mirrors the interpreter's exact phase -- Flat products and
 * sums fold their exact parts -- and then N's numericalisation of the result. */
typedef struct { TxRat r; double atom; bool inexact; } TxM;

/* N of a deferred product: N[coef] * atom, or atom itself for coef 1. */
static double txm_value(TxM v) {
    if (!v.inexact) return tx_to_double(v.r);
    if (v.r.n == 1 && v.r.d == 1) return v.atom;
    return tx_to_double(v.r) * v.atom;
}

static bool txm_normal(double v) { return isfinite(v) && (v == 0.0 || fabs(v) >= DBL_MIN); }

static int tx_bitlen(uint64_t a) { int b = 0; for (; a; a >>= 1) b++; return b; }

/* Would this exact leaf, left in the expression N sees, make N raise the
 * evaluation to MPFR?  numeric_plan_working_spec does that when the expression
 * has a call and an exact leaf whose double is not its value with error worse
 * than the output can absorb: an integer beyond 53 bits that is no double, or
 * a non-dyadic rational with more numerator than denominator bits (N[-12/7 +
 * Sinh[12]/50] is evaluated at 128 bits and rounded, not leaf by leaf).  Such
 * an element is the interpreter's. */
static bool tx_leaf_raises(TxRat r) {
    if (r.n == 0) return false;
    uint64_t a = r.n < 0 ? (uint64_t)0 - (uint64_t)r.n : (uint64_t)r.n;
    uint64_t b = (uint64_t)r.d;
    int la = tx_bitlen(a);
    bool a_exact = la <= 53 || (a & ((((uint64_t)1) << (la - 53)) - 1u)) == 0;
    if (b == 1) return !a_exact;
    if ((b & (b - 1)) == 0 && a_exact) return false;      /* dyadic: its own double */
    return la - tx_bitlen(b) > 0;
}

/* Scratch for tx_run_machine's exact ops, each sized max_depth + 1. */
typedef struct { TxInsn* code; TxRat* consts; TxRat* stack; } TxScratch;

static bool tx_run_machine(const TxProg* p, int64_t x, TxM* st, const TxScratch* sc,
                           double* out) {
    size_t sp = 0;
    for (size_t i = 0; i < p->ncode; i++) {
        const TxInsn* in = &p->code[i];
        switch ((TxOp)in->op) {
            case TX_CONST: st[sp].r = p->consts[in->a]; st[sp].inexact = false; sp++; break;
            case TX_VAR:
                if (x == INT64_MIN) return false;
                st[sp].r.n = x; st[sp].r.d = 1; st[sp].inexact = false; sp++;
                break;
            case TX_PLUS: case TX_TIMES: {
                size_t k = (size_t)in->a, base = sp - k;
                bool plus = in->op == TX_PLUS;
                TxRat c = { plus ? 0 : 1, 1 };
                const TxM* one = NULL;               /* the single inexact operand */
                for (size_t j = 0; j < k; j++) {
                    const TxM* v = &st[base + j];
                    if (v->inexact) {
                        if (one) return false;       /* two inexact operands */
                        one = v;
                        continue;
                    }
                    if (!(plus ? tx_add(c, v->r, &c) : tx_mul(c, v->r, &c))) return false;
                }
                TxM res;
                if (!one) {
                    res.r = c; res.inexact = false;
                } else if (plus) {
                    if (c.n == 0) res = *one;        /* Plus[0, t] is t */
                    else {
                        if (tx_leaf_raises(c) || tx_leaf_raises(one->r)) return false;
                        res.atom = tx_to_double(c) + txm_value(*one);
                        if (!txm_normal(res.atom)) return false;
                        res.r.n = 1; res.r.d = 1; res.inexact = true;
                    }
                } else {
                    TxRat cr;
                    if (!tx_mul(c, one->r, &cr)) return false;
                    if (cr.n == 0) { res.r = cr; res.inexact = false; }   /* 0 * t */
                    else { res.r = cr; res.atom = one->atom; res.inexact = true; }
                }
                sp = base;
                st[sp++] = res;
                break;
            }
            case TX_FN: {
                TxM a = st[sp - 1];
                if (a.inexact || a.r.d != 1) return false;     /* integer argument only */
                const int64_t lim = INT64_C(1) << 53;
                if (a.r.n > lim || a.r.n < -lim) return false;
                if (a.r.n == 0) {                              /* the builtins' exact f[0] */
                    st[sp - 1].r.n = (in->a == TXF_COS || in->a == TXF_COSH) ? 1 : 0;
                    st[sp - 1].r.d = 1;
                    break;
                }
                double complex z = (double)a.r.n;
                double complex w;
                switch ((TxFn)in->a) {
                    /* the builtins' own helpers (mth_machine_elem.h): the real
                     * libm function for a real k, as every surface since
                     * numeric-tower review G4 */
                    case TXF_SIN:  w = mth_sin_machine_z(z);  break;
                    case TXF_COS:  w = mth_cos_machine_z(z);  break;
                    case TXF_TAN:  w = mth_tan_machine_z(z);  break;
                    case TXF_SINH: w = mth_sinh_machine_z(z); break;
                    default:       w = mth_cosh_machine_z(z); break;
                }
                double v = creal(w);
                if (!txm_normal(v) || v == 0.0) return false;
                st[sp - 1].r.n = 1; st[sp - 1].r.d = 1;
                st[sp - 1].atom = v; st[sp - 1].inexact = true;
                break;
            }
            default: {
                /* Power, Abs, Min, Max, Factorial: exact operands only, run by
                 * tx_run itself as a program that loads the k operands as
                 * constants and applies this one instruction -- the exact
                 * kernel's own arithmetic, with no second copy of it. */
                size_t k = (in->op == TX_POWER) ? 2
                         : (in->op == TX_ABS || in->op == TX_FACT) ? 1 : (size_t)in->a;
                size_t base = sp - k;
                for (size_t j = 0; j < k; j++) {
                    if (st[base + j].inexact) return false;
                    sc->consts[j] = st[base + j].r;
                    sc->code[j].op = (uint8_t)TX_CONST;
                    sc->code[j].a = (int32_t)j;
                }
                sc->code[k] = *in;
                TxProg one = *p;
                one.code = sc->code;   one.ncode = k + 1;
                one.consts = sc->consts; one.nconst = k;
                TxRat r;
                if (!tx_run(&one, x, sc->stack, &r)) return false;
                sp = base;
                st[sp].r = r; st[sp].inexact = false; sp++;
                break;
            }
        }
    }
    if (st[0].inexact && tx_leaf_raises(st[0].r)) return false;
    double v = txm_value(st[0]);
    if (!txm_normal(v)) return false;
    *out = v;
    return true;
}

/* ---- GMP tier ---------------------------------------------------------
 * An element whose int64 run overflowed (2^-i 3^-j, 1/(i! j!) at i = 30) is
 * rerun here in mpq_t before falling back to the interpreter: still exact,
 * so still the interpreter's value, at a fraction of its cost. Sizes are
 * capped so a runaway power goes to the interpreter rather than being built
 * here. */
#define TX_MPQ_MAX_BITS 1000000

typedef struct { mpq_t* s; size_t n; bool init; } TxMpqStack;

static bool tx_mpq_too_big(mpq_srcptr q) {
    return mpz_sizeinbase(mpq_numref(q), 2) > TX_MPQ_MAX_BITS ||
           mpz_sizeinbase(mpq_denref(q), 2) > TX_MPQ_MAX_BITS;
}

static bool tx_run_mpq(const TxProg* p, int64_t x, TxMpqStack* st, mpq_ptr out) {
    if (!st->init) {
        st->s = malloc(st->n * sizeof(mpq_t));
        if (!st->s) return false;
        for (size_t i = 0; i < st->n; i++) mpq_init(st->s[i]);
        st->init = true;
    }
    mpq_t* S = st->s;
    size_t sp = 0;
    for (size_t i = 0; i < p->ncode; i++) {
        const TxInsn* in = &p->code[i];
        switch ((TxOp)in->op) {
            case TX_CONST: tx_mpq_set(S[sp++], p->consts[in->a]); break;
            case TX_VAR: {
                TxRat r = { x, 1 };
                tx_mpq_set(S[sp++], r);
                break;
            }
            case TX_PLUS: case TX_TIMES: {
                size_t k = (size_t)in->a, base = sp - k;
                for (size_t j = 1; j < k; j++) {
                    if (in->op == TX_PLUS) mpq_add(S[base], S[base], S[base + j]);
                    else                   mpq_mul(S[base], S[base], S[base + j]);
                    if (tx_mpq_too_big(S[base])) return false;
                }
                sp = base + 1;
                break;
            }
            case TX_MIN: case TX_MAX: {
                size_t k = (size_t)in->a, base = sp - k;
                for (size_t j = 1; j < k; j++) {
                    int c = mpq_cmp(S[base + j], S[base]);
                    if ((in->op == TX_MIN) ? (c < 0) : (c > 0)) mpq_set(S[base], S[base + j]);
                }
                sp = base + 1;
                break;
            }
            case TX_POWER: {
                mpq_ptr b = S[sp - 2], e = S[sp - 1];
                if (mpz_cmp_ui(mpq_denref(e), 1) != 0 ||
                    !mpz_fits_slong_p(mpq_numref(e))) return false;
                long k = mpz_get_si(mpq_numref(e));
                sp -= 1;                                   /* the result replaces b */
                if (k == 0) {
                    if (mpq_sgn(b) == 0) return false;     /* 0^0 */
                    mpq_set_ui(b, 1, 1);
                    break;
                }
                if (k < 0) {
                    if (mpq_sgn(b) == 0) return false;     /* 1/0 */
                    if (k == LONG_MIN) return false;       /* -k does not exist */
                    mpq_inv(b, b);
                    k = -k;
                }
                /* the result has ~k * bits(base) bits: refuse a runaway */
                size_t bn = mpz_sizeinbase(mpq_numref(b), 2);
                size_t bd = mpz_sizeinbase(mpq_denref(b), 2);
                size_t bb = bn > bd ? bn : bd;
                if (bb > 1 && (unsigned long)k > TX_MPQ_MAX_BITS / (bb - 1)) return false;
                /* powers of coprime parts stay coprime: still canonical */
                mpz_pow_ui(mpq_numref(b), mpq_numref(b), (unsigned long)k);
                mpz_pow_ui(mpq_denref(b), mpq_denref(b), (unsigned long)k);
                break;
            }
            case TX_ABS:
                mpq_abs(S[sp - 1], S[sp - 1]);
                break;
            case TX_FACT: {
                mpq_ptr a = S[sp - 1];
                if (mpz_cmp_ui(mpq_denref(a), 1) != 0 || mpz_sgn(mpq_numref(a)) < 0 ||
                    mpz_cmp_ui(mpq_numref(a), 20000) > 0) return false;
                mpz_fac_ui(mpq_numref(a), mpz_get_ui(mpq_numref(a)));
                break;
            }
            case TX_FN: return false;               /* tx_run_machine's */
        }
    }
    mpq_set(out, S[0]);
    return true;
}

static void tx_mpq_stack_free(TxMpqStack* st) {
    if (st->init) {
        for (size_t i = 0; i < st->n; i++) mpq_clear(st->s[i]);
        free(st->s);
    }
}

/* The element loop of table_exact_int for a program with transcendental
 * leaves (tx_run_machine), kept apart so the exact loop stays exactly as it
 * was: sharing one loop cost the plain exact kernel ~10%.  Takes ownership of
 * *p.  Every result is a machine number under N, so the list is built packed;
 * an element the machine tier declines is the interpreter's, as in the exact
 * loop. */
static Expr* table_exact_int_fn(TxProg* p, Expr* body, Expr* var, int64_t imin,
                                int64_t di, size_t n) {
    size_t depth = (size_t)p->max_depth + 1;
    TxM* mstack = malloc(depth * sizeof(TxM));
    TxScratch sc = { malloc((depth + 1) * sizeof(TxInsn)), malloc(depth * sizeof(TxRat)),
                     malloc(depth * sizeof(TxRat)) };
    double* dbuf = NULL;
    bool alloc_ok = mstack && sc.code && sc.consts && sc.stack;
    Expr* packed = alloc_ok ? ndbuild_open_f64((int64_t)n, &dbuf) : NULL;
    if (!packed) {
        free(mstack); free(sc.code); free(sc.consts); free(sc.stack); tx_free(p);
        return NULL;
    }
    Expr** results = NULL;
    Expr* stop = NULL;          /* an in-flight Throw / Abort, or a timeout */
    size_t i = 0;
    for (; i < n; i++) {
        if (AUTOCOMPILE_STOP_DUE()) { stop = autocompile_stop_result(); break; }
        int64_t x = (int64_t)((uint64_t)imin + (uint64_t)i * (uint64_t)di);
        double dv;
        if (tx_run_machine(p, x, mstack, &sc, &dv)) {
            if (packed) dbuf[i] = dv;
            else        results[i] = expr_new_real(dv);
            continue;
        }
        /* This element is the interpreter's: bind and evaluate it. */
        Expr* xv = expr_new_integer(x);
        iter_bind(var, xv);
        expr_free(xv);
        Expr* v = evaluate(body);
        if (eval_is_inflight_unwind(v)) { stop = v; break; }
        if (packed) {
            if (v && v->type == EXPR_REAL) { dbuf[i] = v->data.real; expr_free(v); continue; }
            /* Not a machine real: finish as a boxed List. */
            results = malloc(sizeof(Expr*) * n);
            if (!results) {
                expr_free(v); expr_free(packed); free(mstack);
                free(sc.code); free(sc.consts); free(sc.stack); tx_free(p);
                return NULL;
            }
            ndbuild_abandon(packed, i, results);
            packed = NULL;
        }
        results[i] = v;
    }
    free(mstack);
    free(sc.code); free(sc.consts); free(sc.stack);
    tx_free(p);
    if (stop) {
        if (packed) expr_free(packed);
        else { for (size_t j = 0; j < i; j++) expr_free(results[j]); free(results); }
        return stop;
    }
    if (packed) return packed;
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), results, n);
    free(results);
    return pack_offer(list);
}

/* Table[body, {var, imin, imax, di}] over exact int64 imin/imax/di through the
 * kernel. Returns the finished list, or NULL (having evaluated nothing) when
 * the body is outside the kernel's subset. `var` must already be shadowed by
 * the caller; an element the kernel declines is bound and interpreted. */
/* Below this many elements an Integer-iterator Table is not compiled: the
 * compile costs 3-15 us, about what the interpreter spends on a dozen elements
 * of a small body (review P1.4 measured both). */
#define TABLE_INT_COMPILE_MIN 32

/* An exact machine-Integer iterator whose body the exact-rational kernel
 * declined (a transcendental of a Real, say Sin[0.001 i]^2): compile the body
 * with the iterator typed Integer under the JIT's exactness rules
 * (autocompile_new_int), so whatever compiles answers as the interpreter does
 * at Integer inputs -- Sin[i] and i/2 refuse.  Before v0.7626 only a
 * machine-Real iterator ever compiled, so the commonest numeric spelling,
 * Table[f[0.001 i], {i, n}], ran in the interpreter at ~900 ns/element.
 *
 * A Real-typed program fills a packed buffer directly; an element it declines
 * (non-finite, complex, overflow, underflow) abandons the buffer into a List
 * and the rest run element by element -- compiled where they can be, else the
 * interpreter with the iterator bound -- exactly the real-iterator path's
 * fallback.  The caller holds the iterator shadow (iter_bind is safe). */
/* The element count of an exact iterator worth compiling, or 0. */
static uint64_t table_int_compile_count(Expr* var, int64_t imin, int64_t imax, int64_t di) {
    if (di == 0 || var->type != EXPR_SYMBOL) return 0;
    uint64_t total;
    if (di > 0) {
        if (imax < imin) return 0;
        total = ((uint64_t)imax - (uint64_t)imin) / (uint64_t)di + 1;
    } else {
        if (imax > imin) return 0;
        total = ((uint64_t)imin - (uint64_t)imax) / ((uint64_t)0 - (uint64_t)di) + 1;
    }
    if (total < TABLE_INT_COMPILE_MIN || total > (uint64_t)TABLE_MAX_FINITE_ELEMENTS) return 0;
    return total;
}

/* Runs the compiled body `ac` (consumed) over the iterator.  An Integer-typed
 * program fills a packed int64 buffer the same way the Real one fills a
 * float64 buffer: Table[i^2 + 3 i, {i, n}] ran in the exact-rational kernel
 * at ~120 ns an element (it is taken ahead of this path for bodies with a
 * Rational intermediate), ~10-20 compiled; an element that overflows int64
 * declines, and the rest are answered one by one as below. */
static Expr* table_int_compiled(Expr* body, Expr* var, int64_t imin, int64_t di, uint64_t total,
                                AutoCompiled* ac) {
    size_t n = (size_t)total, k = 0;
    Expr** results = NULL;
    int ptok = mth_progress_push(SYM_Table, (long)n);
    if (autocompiled_int_result_is_int(ac)) {
        int64_t* ib = NULL;
        Expr* packed = ndbuild_open_i64((int64_t)n, &ib);
        if (packed) {
            for (; k < n; k++) {
                if (AUTOCOMPILE_STOP_DUE()) {
                    expr_free(packed); mth_progress_pop(ptok); autocompiled_free(ac);
                    return autocompile_stop_result();
                }
                int64_t iv = imin + (int64_t)k * di;
                if (!autocompiled_eval_int_i(ac, &iv, &ib[k])) break;
            }
            if (k == n) {
                mth_progress_pop(ptok);
                autocompiled_free(ac);
                return packed;
            }
            results = malloc(sizeof(Expr*) * n);
            if (!results) { expr_free(packed); mth_progress_pop(ptok); autocompiled_free(ac); return NULL; }
            ndbuild_abandon(packed, k, results);
        }
    } else if (autocompiled_int_result_is_real(ac)) {
        double* buf = NULL;
        Expr* packed = ndbuild_open_f64((int64_t)n, &buf);
        if (packed) {
            cvm_fpflags_clear();
            for (; k < n; k++) {
                if (AUTOCOMPILE_STOP_DUE()) {
                    expr_free(packed); mth_progress_pop(ptok); autocompiled_free(ac);
                    return autocompile_stop_result();
                }
                int64_t iv = imin + (int64_t)k * di;   /* within [imin, imax]: no overflow */
                if (!autocompiled_eval_real_i(ac, &iv, &buf[k]) || cvm_subnormal(buf[k])) break;
            }
            if (k == n && cvm_fpflags_raised()) k = 0;     /* redo the range element-wise */
            if (k == n) {
                mth_progress_pop(ptok);
                autocompiled_free(ac);
                return packed;
            }
            results = malloc(sizeof(Expr*) * n);
            if (!results) { expr_free(packed); mth_progress_pop(ptok); autocompiled_free(ac); return NULL; }
            ndbuild_abandon(packed, k, results);
        }
    }
    if (!results) {
        results = malloc(sizeof(Expr*) * n);
        if (!results) { mth_progress_pop(ptok); autocompiled_free(ac); return NULL; }
    }
    for (; k < n; k++) {
        mth_progress_step(ptok, (long)k);
        Expr* stop = AUTOCOMPILE_STOP_DUE() ? autocompile_stop_result() : NULL;
        int64_t iv = imin + (int64_t)k * di;
        Expr* e = NULL;
        if (!stop) {
            cvm_fpflags_clear();
            e = autocompiled_eval_boxed_i(ac, &iv);
            if (e && (cvm_fpflags_raised() || (e->type == EXPR_REAL && cvm_subnormal(e->data.real)))) {
                expr_free(e); e = NULL;
            }
            if (!e) {                                   /* this element: the interpreter */
                Expr* i_val = expr_new_integer(iv);
                iter_bind(var, i_val);
                e = evaluate(body);
                expr_free(i_val);
                if (eval_is_inflight_unwind(e)) { stop = e; e = NULL; }
            }
        }
        if (stop) {             /* a timeout, an abort or a Throw: leave now */
            for (size_t j = 0; j < k; j++) expr_free(results[j]);
            free(results); mth_progress_pop(ptok); autocompiled_free(ac);
            return stop;
        }
        results[k] = e;
    }
    mth_progress_pop(ptok);
    autocompiled_free(ac);
    Expr* lst = expr_new_function(expr_new_symbol(SYM_List), results, n);
    free(results);
    return pack_offer(lst);
}

/* A literal machine Integer, or a symbol whose single plain OwnValue is one:
 * a bound read without evaluating anything. */
static bool table_lit_int(const Expr* e, int64_t* out) {
    if (e->type == EXPR_INTEGER) { *out = e->data.integer; return true; }
    if (e->type != EXPR_SYMBOL) return false;
    Rule* r = symtab_get_own_values(e->data.symbol.name);
    if (!r || r->next || !r->pattern || r->pattern->type != EXPR_SYMBOL
        || r->pattern->data.symbol.name != e->data.symbol.name
        || !r->replacement || r->replacement->type != EXPR_INTEGER) return false;
    *out = r->replacement->data.integer;
    return true;
}

/* Table[body, s1, ..., sr], 2 <= r <= 3, over RECTANGULAR exact iterators
 * (each bound a literal Integer or a symbol holding one, none naming another
 * iterator) compiles the body ONCE over all r iterators and fills one packed
 * rank-r buffer.  The nested rewrite below compiled only the innermost level,
 * again for every row: Table[If[Mod[5 z + 3 y + 7 x, 23] == 0, 0., 1.], {z, 46},
 * {y, 46}, {x, 46}] spent ~19x a single compile's time.  The program is pure
 * (a compiled body assigns nothing), so on any declined element the whole
 * array is dropped and the nested path answers as before. */
static Expr* table_multi_compiled(Expr* res) {
    size_t na = res->data.function.arg_count;
    int r = (int)na - 1;
    if (r < 2 || r > 3) return NULL;
    Expr* body = res->data.function.args[0];
    const Expr* vars[3];
    int64_t lo[3], di[3], dims[3];
    uint64_t total = 1;
    for (int k = 0; k < r; k++) {
        const Expr* sp = res->data.function.args[k + 1];
        if (sp->type != EXPR_FUNCTION || !head_is((Expr*)sp, SYM_List)) return NULL;
        size_t len = sp->data.function.arg_count;
        Expr* const* a = sp->data.function.args;
        if (len < 2 || len > 4 || a[0]->type != EXPR_SYMBOL) return NULL;
        for (int q = 0; q < k; q++) if (vars[q]->data.symbol.name == a[0]->data.symbol.name) return NULL;
        /* a bound naming an enclosing iterator ({j, i}) is not rectangular: its
         * global value is not what the interpreter iterates with */
        for (size_t m = 1; m < len; m++)
            if (a[m]->type == EXPR_SYMBOL)
                for (int q = 0; q < k; q++)
                    if (vars[q]->data.symbol.name == a[m]->data.symbol.name) return NULL;
        int64_t l = 1, h, d = 1;
        if (len == 2) { if (!table_lit_int(a[1], &h)) return NULL; }
        else {
            if (!table_lit_int(a[1], &l) || !table_lit_int(a[2], &h)) return NULL;
            if (len == 4 && (!table_lit_int(a[3], &d) || d == 0)) return NULL;
        }
        uint64_t cnt;
        if (d > 0) { if (h < l) return NULL; cnt = ((uint64_t)h - (uint64_t)l) / (uint64_t)d + 1; }
        else       { if (h > l) return NULL; cnt = ((uint64_t)l - (uint64_t)h) / ((uint64_t)0 - (uint64_t)d) + 1; }
        if (cnt > (uint64_t)TABLE_MAX_FINITE_ELEMENTS || total > (uint64_t)TABLE_MAX_FINITE_ELEMENTS / cnt) return NULL;
        total *= cnt;
        vars[k] = a[0]; lo[k] = l; di[k] = d; dims[k] = (int64_t)cnt;
    }
    if (total < TABLE_INT_COMPILE_MIN) return NULL;
    AutoCompiled* ac = autocompile_new_int(body, vars, (size_t)r);
    if (!ac) return NULL;
    bool isint = autocompiled_int_result_is_int(ac);
    if (!isint && !autocompiled_int_result_is_real(ac)) { autocompiled_free(ac); return NULL; }
    void* buf = NULL;
    Expr* nd = ndbuild_open(r, dims, isint ? NDT_INT64 : NDT_FLOAT64, &buf);
    if (!nd) { autocompiled_free(ac); return NULL; }
    int64_t idx[3] = { 0, 0, 0 }, iv[3];
    bool ok = true, stopped = false;
    cvm_fpflags_clear();
    for (uint64_t p = 0; p < total && ok; p++) {
        if (AUTOCOMPILE_STOP_DUE()) { ok = false; stopped = true; break; }
        for (int k = 0; k < r; k++) iv[k] = lo[k] + idx[k] * di[k];   /* within the bounds */
        if (isint) ok = autocompiled_eval_int_i(ac, iv, &((int64_t*)buf)[p]);
        else ok = autocompiled_eval_real_i(ac, iv, &((double*)buf)[p]) && !cvm_subnormal(((double*)buf)[p]);
        for (int k = r - 1; k >= 0; k--) { if (++idx[k] < dims[k]) break; idx[k] = 0; }
    }
    if (ok && !isint && cvm_fpflags_raised()) ok = false;
    autocompiled_free(ac);
    if (!ok) {
        expr_free(nd);
        /* stopped: end with the abort, not NULL -- the nested path would start
         * the same work over in the interpreter */
        return stopped ? autocompile_stop_result() : NULL;
    }
    return nd;
}

static Expr* table_exact_int(Expr* body, Expr* var, int64_t imin, int64_t imax, int64_t di) {
    if (di == 0 || var->type != EXPR_SYMBOL) return NULL;
    uint64_t total;   /* element count, exactly, in unsigned arithmetic */
    if (di > 0) {
        if (imax < imin) return NULL;          /* empty: the general path answers {} */
        total = ((uint64_t)imax - (uint64_t)imin) / (uint64_t)di + 1;
    } else {
        if (imax > imin) return NULL;
        total = ((uint64_t)imin - (uint64_t)imax) / ((uint64_t)0 - (uint64_t)di) + 1;
    }
    if (total < 2 || total > (uint64_t)TABLE_MAX_FINITE_ELEMENTS) return NULL;

    TxProg p;
    if (!tx_compile(&p, body, var)) return NULL;
    if (p.has_fn) return table_exact_int_fn(&p, body, var, imin, di, (size_t)total);
    TxRat* stack = malloc((size_t)(p.max_depth + 1) * sizeof(TxRat));
    if (!stack) { tx_free(&p); return NULL; }

    size_t n = (size_t)total;
    double* dbuf = NULL;
    Expr* packed = p.machine ? ndbuild_open_f64((int64_t)n, &dbuf) : NULL;
    Expr** results = packed ? NULL : malloc(sizeof(Expr*) * n);
    if (!packed && !results) { free(stack); tx_free(&p); return NULL; }
    TxMpqStack mst = { NULL, (size_t)p.max_depth + 1, false };
    mpq_t mres;
    mpq_init(mres);

    Expr* stop = NULL;          /* an in-flight Throw / Abort, or a timeout */
    size_t i = 0;
    for (; i < n; i++) {
        if (AUTOCOMPILE_STOP_DUE()) { stop = autocompile_stop_result(); break; }
        /* imin + i*di stays within [imin, imax] (or [imax, imin]): no overflow */
        int64_t x = (int64_t)((uint64_t)imin + (uint64_t)i * (uint64_t)di);
        TxRat r;
        if (tx_run(&p, x, stack, &r)) {
            if (packed)         dbuf[i] = tx_to_double(r);
            else if (p.machine) results[i] = expr_new_real(tx_to_double(r));
            else                results[i] = (r.d == 1) ? expr_new_integer(r.n)
                                                        : make_rational(r.n, r.d);
            continue;
        }
        /* int64 overflowed (or an edge case): try exact GMP rationals. */
        if (tx_run_mpq(&p, x, &mst, mres)) {
            if (p.machine) {
                double dv = numeric_mpq_to_double(mres);
                /* Outside the double range numericalize answers an MPFR
                 * value: leave that to the interpreter. */
                if (isfinite(dv) && (dv != 0.0 || mpq_sgn(mres) == 0)) {
                    if (packed) dbuf[i] = dv;
                    else        results[i] = expr_new_real(dv);
                    continue;
                }
            } else {
                Expr* q = make_rational_mpz(mpq_numref(mres), mpq_denref(mres));
                if (q) { results[i] = q; continue; }   /* exact: never packed */
            }
        }
        /* This element is the interpreter's: bind and evaluate it. */
        Expr* xv = expr_new_integer(x);
        iter_bind(var, xv);
        expr_free(xv);
        Expr* v = evaluate(body);
        if (eval_is_inflight_unwind(v)) { stop = v; break; }
        if (packed) {
            if (v && v->type == EXPR_REAL) { dbuf[i] = v->data.real; expr_free(v); continue; }
            /* Not a machine real: finish as a boxed List. */
            results = malloc(sizeof(Expr*) * n);
            if (!results) {
                expr_free(v); expr_free(packed); free(stack); tx_free(&p);
                tx_mpq_stack_free(&mst); mpq_clear(mres);
                return NULL;
            }
            ndbuild_abandon(packed, i, results);
            packed = NULL;
        }
        results[i] = v;
    }
    free(stack);
    tx_free(&p);
    tx_mpq_stack_free(&mst);
    mpq_clear(mres);
    if (stop) {
        if (packed) expr_free(packed);
        else { for (size_t j = 0; j < i; j++) expr_free(results[j]); free(results); }
        return stop;
    }
    if (packed) return packed;
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), results, n);
    free(results);
    return pack_offer(list);
}

#ifdef USE_MPFR
/* The common MPFR precision of a List whose elements are ALL arbitrary-precision
 * reals at one precision, and long enough to repay a compilation; else 0. */
static long table_mpfr_list_bits(const Expr* list) {
    size_t n = list->data.function.arg_count;
    if (n < 8) return 0;
    long bits = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* x = list->data.function.args[i];
        if (x->type != EXPR_MPFR) return 0;
        long p = (long)mpfr_get_prec(x->data.mpfr);
        if (bits && p != bits) return 0;
        bits = p;
    }
    return bits;
}
#endif

/* True when an iterator spec of Table[body, spec_1, ..., spec_n] can never be
 * iterated, so the whole call must stay unevaluated (audit Table#1/#2).  The
 * multi-iterator form is rewritten into nested Tables, and an inner Table that
 * failed would otherwise come back as a list of unevaluated inner Tables (or,
 * for a bad OUTER spec, as a different expression altogether).  Checked
 * before the rewrite:
 *   - a List spec with no elements or more than four, or whose first element
 *     (with two or more) is not a symbol or indexed variable: Table::itform;
 *   - a literal zero step {i, a, b, 0}: Table::iterb;
 *   - a bare count that is not numeric, unless it mentions the variable of an
 *     enclosing spec (Table[x, {i, 3}, i] counts i at each step): itform.
 * A spec that mentions an enclosing variable is otherwise left for the
 * iteration itself to judge. */
static bool table_spec_mentions_outer(const Expr* spec, Expr* const* specs, size_t j) {
    for (size_t k = 0; k < j; k++) {
        const Expr* o = specs[k];
        if (o->type != EXPR_FUNCTION || !head_is((Expr*)o, SYM_List) ||
            o->data.function.arg_count < 2) continue;
        const Expr* v = o->data.function.args[0];
        if (v->type == EXPR_SYMBOL && iter_expr_mentions_symbol(spec, v->data.symbol.name))
            return true;
    }
    return false;
}

static bool table_specs_invalid(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr* const* specs = res->data.function.args + 1;
    for (size_t j = 0; j + 1 < argc; j++) {
        Expr* spec = specs[j];
        bool bad_form = false, bad_bounds = false;
        if (spec->type == EXPR_FUNCTION && head_is(spec, SYM_List)) {
            size_t len = spec->data.function.arg_count;
            if (len == 0 || len > 4) bad_form = true;
            else if (len >= 2) {
                Expr* v = spec->data.function.args[0];
                if (v->type != EXPR_SYMBOL && !iter_var_is_indexed(v)) bad_form = true;
            }
            if (!bad_form && len == 4) {
                Expr* di = spec->data.function.args[3];
                if ((di->type == EXPR_INTEGER && di->data.integer == 0) ||
                    (di->type == EXPR_REAL && di->data.real == 0.0))
                    bad_bounds = true;
            }
        } else if (!table_spec_mentions_outer(spec, specs, j)) {
            double v;
            Expr* c = evaluate(spec);
            bad_form = !(c && (iter_real_value(c, &v) || head_is(c, SYM_List)));
            if (c) expr_free(c);
        }
        if (bad_form || bad_bounds) {
            char* ss = expr_to_string(spec);
            if (bad_form)
                mth_message("Table", "itform", "Argument %s at position %zu does not have "
                            "the correct form for an iterator.", ss ? ss : "", j + 2);
            else
                mth_message("Table", "iterb", "Iterator %s does not have appropriate bounds.",
                            ss ? ss : "");
            free(ss);
            return true;
        }
    }
    return false;
}

static void table_iterb_message(Expr* spec) {
    char* ss = expr_to_string(spec);
    mth_message("Table", "iterb", "Iterator %s does not have appropriate bounds.", ss ? ss : "");
    free(ss);
}

Expr* builtin_table(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    
    if (res->data.function.arg_count > 2) {
        if (table_specs_invalid(res)) return NULL;
        Expr* whole = table_multi_compiled(res);
        if (whole) return whole;
        Expr** inner_args = malloc(sizeof(Expr*) * 2);
        inner_args[0] = expr_copy(res->data.function.args[0]);
        inner_args[1] = expr_copy(res->data.function.args[res->data.function.arg_count - 1]);
        Expr* inner_table = expr_new_function(expr_new_symbol(SYM_Table), inner_args, 2);
        free(inner_args);
        
        Expr** outer_args = malloc(sizeof(Expr*) * (res->data.function.arg_count - 1));
        outer_args[0] = inner_table;
        for (size_t i = 1; i < res->data.function.arg_count - 1; i++) {
            outer_args[i] = expr_copy(res->data.function.args[i]);
        }
        Expr* outer_table = expr_new_function(expr_new_symbol(SYM_Table), outer_args, res->data.function.arg_count - 1);
        free(outer_args);
        
        Expr* eval_outer = evaluate(outer_table);
        expr_free(outer_table);
        return eval_outer;
    }
    
    Expr* expr = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];

    /* A literal zero step {i, a, b, 0} never advances: Table::iterb before
     * the bounds are read (audit Table#4). */
    if (head_is(spec, SYM_List) && spec->data.function.arg_count == 4) {
        Expr* di = spec->data.function.args[3];
        if ((di->type == EXPR_INTEGER && di->data.integer == 0) ||
            (di->type == EXPR_REAL && di->data.real == 0.0)) {
            table_iterb_message(spec);
            return NULL;
        }
    }

    /* ---- Parse the iterator spec (shared helper) ---- */
    IterSpec s;
    if (!iter_spec_parse_lattice(spec, &s)) return NULL;
    {   /* a Throw out of an iterator bound leaves the call (audit For#1 class) */
        Expr* u = iter_spec_take_unwind(&s);
        if (u) { iter_spec_free(&s); return u; }
    }

    /* Symbolic bounds a fixed number of steps apart, {i, a, a + 3}: iterate
     * the lattice {a, 1 + a, 2 + a, 3 + a} as a list (audit Table#3). */
    if (s.kind == ITER_KIND_RANGE) {
        Expr* lat = iter_symbolic_lattice(s.imin, s.imax, s.di, TABLE_MAX_FINITE_ELEMENTS);
        if (lat) { s.kind = ITER_KIND_LIST; s.list = lat; }
    }
    int is_n_times   = (s.kind == ITER_KIND_COUNT);
    int is_list_iter = (s.kind == ITER_KIND_LIST);
    double min_val = 0, max_val = 0, di_val = 0;
    bool is_real = false, is_inf = false;

    /* Table does not iterate to Infinity; allow_inf = false. */
    if (!is_list_iter) {
        if (iter_spec_resolve_numeric(&s, /*allow_inf=*/false,
                                      &min_val, &max_val, &di_val,
                                      &is_real, &is_inf)) {
            /* numeric bounds */
        } else if (iter_spec_symbolic_range_to_list(&s)) {
            is_list_iter = 1;      /* {i, a, a + 2}: the values a, 1 + a, 2 + a */
        } else {
            /* bounds that are not numbers: Table::iterb (audit Table#4) */
            iter_spec_free(&s);
            table_iterb_message(spec);
            return NULL;
        }
    }

    /* Convenience aliases into the owned IterSpec (freed via iter_spec_free). */
    Expr* var_sym = s.var;
    Expr* imin_e  = s.imin;
    Expr* imax_e  = s.imax;
    Expr* di_e    = s.di;
    Expr* list_e  = s.list;

    size_t results_cap = 16;
    size_t results_count = 0;
    Expr** results = malloc(sizeof(Expr*) * results_cap);
    bool overflow = false;   /* element count exceeded TABLE_MAX_FINITE_ELEMENTS */
    /* An element that evaluated to an in-flight Throw / Abort (a timeout is an
     * Abort), or the stop of a compiled run: the loop ends there and Table
     * hands it up at once.  Before, the loop evaluated every remaining element
     * -- Catch[Table[(If[k == 5, Throw[k]]; Print[k]), {k, 8}]] printed 6, 7
     * and 8 -- and a timed-out loop ignored the abort until TimeConstrained's
     * backstop unwound it, leaking every element collected. */
    Expr* unwind = NULL;

    /* Exact-integer range longer than the backstop: decline up front, before
     * allocating a single element. The in-loop guard below (and Sum/Product)
     * only discover the overflow mid-fill; for an integer range the length is
     * O(1) to compute, so Table[i, {i, 1, 10^9}] returns unevaluated at once
     * instead of allocating a hundred million Exprs and then giving up. Real and
     * rational ranges fall through to the in-loop backstop. */
    if (!is_n_times && !is_list_iter && !is_real
        && expr_is_integer_like(imin_e) && expr_is_integer_like(imax_e)
        && di_e && expr_is_integer_like(di_e)) {
        mpz_t lo, hi, step, span;
        mpz_inits(lo, hi, step, span, NULL);
        expr_to_mpz(imin_e, lo);
        expr_to_mpz(imax_e, hi);
        expr_to_mpz(di_e, step);
        mpz_sub(span, hi, lo);                    /* imax - imin */
        bool decline = false;
        if (mpz_sgn(span) != 0 && mpz_sgn(span) == mpz_sgn(step)) {
            mpz_abs(span, span);
            mpz_abs(step, step);
            mpz_fdiv_q(span, span, step);         /* q = floor(|span|/|step|); count = q + 1 */
            decline = mpz_cmp_si(span, (long)TABLE_MAX_FINITE_ELEMENTS) >= 0;  /* count > cap */
        }
        mpz_clears(lo, hi, step, span, NULL);
        if (decline) { free(results); iter_spec_free(&s); return NULL; }
    }

    IterShadow old_own = iter_spec_shadow(var_sym);

    /* Exact integer iterator with a body in the exact-rational kernel's subset:
     * the kernel builds the whole list (see table_exact_int). */
    if (!is_n_times && !is_list_iter && !is_real && var_sym->type == EXPR_SYMBOL &&
        imin_e->type == EXPR_INTEGER && imax_e->type == EXPR_INTEGER &&
        di_e && di_e->type == EXPR_INTEGER) {
        int64_t ilo = imin_e->data.integer, ihi = imax_e->data.integer, idi = di_e->data.integer;
        uint64_t ctot = table_int_compile_count(var_sym, ilo, ihi, idi);
        const Expr* cvars[1] = { var_sym };
        AutoCompiled* cac = ctot ? autocompile_new_int(expr, cvars, 1) : NULL;
        Expr* fast = NULL;
        /* an Integer-valued body runs compiled ahead of the exact kernel */
        if (cac && autocompiled_int_result_is_int(cac)) {
            fast = table_int_compiled(expr, var_sym, ilo, idi, ctot, cac);
            cac = NULL;
        }
        if (!fast) fast = table_exact_int(expr, var_sym, ilo, ihi, idi);
        if (!fast && cac) { fast = table_int_compiled(expr, var_sym, ilo, idi, ctot, cac); cac = NULL; }
        if (cac) autocompiled_free(cac);
        if (fast) {
            iter_spec_restore(var_sym, old_own);
            iter_spec_free(&s);
            free(results);
            return fast;
        }
    }

    if (is_n_times) {
        int64_t n = imax_e->data.integer;
        /* The count is a user integer: a list no memory can hold
         * (Table[1, {10^12}]) is refused up front with General::nomem rather
         * than grown by doubling until realloc fails. */
        if (!mth_alloc_ok(n, sizeof(Expr*), NULL)) {
            free(results);
            iter_spec_restore(var_sym, old_own);
            iter_spec_free(&s);
            return mth_nomem_abort();
        }
        int ptok = mth_progress_push(SYM_Table, (long)n);
        for (int64_t i = 0; i < n; i++) {
            mth_progress_step(ptok, (long)i);
            Expr* eval_expr = evaluate(expr);
            if (eval_is_inflight_unwind(eval_expr)) { unwind = eval_expr; break; }
            /* a memoised body (Table[x^2, {10^7}]) reaches no evaluator poll */
            if (AUTOCOMPILE_STOP_DUE()) { expr_free(eval_expr); unwind = autocompile_stop_result(); break; }
            if (results_count == results_cap) { results_cap *= 2; results = realloc(results, sizeof(Expr*) * results_cap); }
            results[results_count++] = eval_expr;
        }
        mth_progress_pop(ptok);
    } else if (is_list_iter) {
        /* A list of arbitrary-precision reals at one precision (the abscissae
         * of a high-precision sweep): the body is compiled once in MPFR at that
         * precision and each element runs through it; any element the program
         * declines (another type or precision, a value outside its real
         * domain) is interpreted, exactly as before. */
        size_t nl = (size_t)iter_list_length(&s);
        AutoCompiled* acp = NULL;
#ifdef USE_MPFR
        long lbits = list_e ? table_mpfr_list_bits(list_e) : 0;
        if (lbits > 0 && var_sym->type == EXPR_SYMBOL)
            acp = autocompile_new_prec(expr, (const Expr* const*)&var_sym, 1, lbits);
#endif
        int ptok = mth_progress_push(SYM_Table, (long)nl);
        for (size_t i = 0; i < nl; i++) {
            mth_progress_step(ptok, (long)i);
            bool xown;
            const Expr* xe = iter_list_element(&s, (int64_t)i, &xown);
            Expr* eval_expr = NULL;
#ifdef USE_MPFR
            if (acp && xe->type == EXPR_MPFR && (long)mpfr_get_prec(xe->data.mpfr) == lbits)
                eval_expr = autocompiled_eval_mpfr(acp, &xe);
#endif
            if (!eval_expr) {
                iter_bind(var_sym, (Expr*)xe);
                eval_expr = evaluate(expr);
            }
            ll_elem_done((Expr*)xe, xown);
            if (eval_is_inflight_unwind(eval_expr)) { unwind = eval_expr; break; }
            if (AUTOCOMPILE_STOP_DUE()) { expr_free(eval_expr); unwind = autocompile_stop_result(); break; }
            if (results_count == results_cap) { results_cap *= 2; results = realloc(results, sizeof(Expr*) * results_cap); }
            results[results_count++] = eval_expr;
        }
        mth_progress_pop(ptok);
        autocompiled_free(acp);
    } else {
        /* Auto-compile fast path — ONLY for an inexact (machine-real) iterator,
         * where the interpreter already produces machine reals, so exactness is
         * never at stake.  Exact (Integer/BigInt/Rational) iterators keep the
         * pure-interpreter path below and their results are bit-for-bit
         * unchanged.  A non-finite / complex compiled result falls back to the
         * interpreter for that element (which yields the complex/singular value).
         * When compiling, the exact running value `curr_e` is not needed, so its
         * per-element evaluate(Plus[...]) advance is skipped too. */
        AutoCompiled* ac = (is_real && var_sym->type == EXPR_SYMBOL)
                               ? autocompile_new_exact(expr, (const Expr* const*)&var_sym, 1) : NULL;
        double val = min_val;
        /* A machine-real range runs over imin + k di for the count the
         * reference gives (iter_real_count), never an accumulated `val += di`,
         * which drifted by an ulp per step: Table[i, {i, 0., 1., 0.01}] ended
         * at 1.0000000000000007 (audit Table#5). Range uses the same two. */
        size_t rcount = 0;
        if (is_real) {
            double est = (max_val - min_val) / di_val;   /* past the backstop: overflow below */
            rcount = (est < (double)TABLE_MAX_FINITE_ELEMENTS)
                         ? iter_real_count(min_val, max_val, di_val)
                         : (size_t)TABLE_MAX_FINITE_ELEMENTS + 1;
        }
        Expr* curr_e = ac ? NULL : expr_copy(imin_e);
        /* An arbitrary-precision range ({x, 1/10`30, 1, 1/400`30}): the running
         * value stays the interpreter's own (curr_e, advanced below exactly as
         * before), and each one at the program's precision is evaluated through
         * the body compiled in MPFR. */
        AutoCompiled* acp = NULL;
        long rbits = 0;
#ifdef USE_MPFR
        if (!ac && !is_real && var_sym->type == EXPR_SYMBOL && curr_e
            && curr_e->type == EXPR_MPFR) {
            rbits = (long)mpfr_get_prec(curr_e->data.mpfr);
            acp = autocompile_new_prec(expr, (const Expr* const*)&var_sym, 1, rbits);
        }
#endif

        /* Packed fast path: a compiled body whose result type is CT_REAL emits
         * nothing but machine reals, so the whole list can be written straight
         * into a buffer. Counted first with the loop's own recurrence -- doubles
         * only, no evaluation -- so the packed and interpreted paths produce the
         * same number of elements from the same sequence of `val`s.
         *
         * compiled_eval_real still self-guards finiteness, so an element where
         * the interpreter would give ComplexInfinity or a complex value returns
         * false. That abandons the buffer, hands back the elements already
         * written, and the ordinary loop below picks up from exactly where it
         * stopped -- same fallback the boxed path has always had, per element. */
        if (ac && autocompiled_result_is_real(ac)) {
            /* Real packed path: is_real is true here, so the count is the
             * fill's own (iter_real_count; no curr_e). */
            size_t total = rcount;
            if ((int64_t)total > TABLE_MAX_FINITE_ELEMENTS) overflow = true;
            double* buf = NULL;
            Expr* packed = overflow ? NULL : ndbuild_open_f64((int64_t)total, &buf);
            if (packed) {
                size_t i = 0;
                cvm_fpflags_clear();
                bool stopped = false;
                while (i < total) {
                    if (AUTOCOMPILE_STOP_DUE()) { stopped = true; break; }
                    if (!table_ac_real(ac, &val, &buf[i])) break;
                    i++;
                    val = iter_real_at(min_val, max_val, di_val, i);
                }
                if (stopped) {   /* a timeout / trip / interrupt, not a declined element */
                    expr_free(packed);
                    autocompiled_free(ac);
                    iter_spec_restore(var_sym, old_own);
                    iter_spec_free(&s);
                    free(results);
                    return autocompile_stop_result();
                }
                /* An underflow anywhere in the buffer: abandon all of it and
                 * let the per-element path below redo the range (rare). */
                if (i == total && cvm_fpflags_raised()) {
                    i = 0;
                }
                val = iter_real_at(min_val, max_val, di_val, i);
                if (i == total) {
                    autocompiled_free(ac);
                    iter_spec_restore(var_sym, old_own);
                    iter_spec_free(&s);
                    free(results);
                    return packed;
                }
                /* Element i is not machine-real: finish on the List path. */
                if (total > results_cap) {
                    results_cap = total;
                    results = realloc(results, sizeof(Expr*) * results_cap);
                }
                ndbuild_abandon(packed, i, results);
                results_count = i;
            }
        }

        /* results_count is the step count (the packed abandon above resumes it) */
        int ptok = mth_progress_push(SYM_Table, mth_progress_range_count(min_val, max_val, di_val));
        while (is_real ? results_count < rcount
                       : iter_range_continue(is_real, /*is_inf=*/false, curr_e, imax_e,
                                             val, max_val, di_val)) {
            if (is_real) val = iter_real_at(min_val, max_val, di_val, results_count);
            mth_progress_step(ptok, (long)results_count);
            if ((int64_t)results_count >= TABLE_MAX_FINITE_ELEMENTS) { overflow = true; break; }
            /* Boxed (not _eval_real) so an integer-valued body stays an Integer
             * — the element type is user-visible in the returned list. */
            Expr* eval_expr = ac ? table_ac_boxed(ac, &val) : NULL;
#ifdef USE_MPFR
            if (acp && curr_e->type == EXPR_MPFR
                && (long)mpfr_get_prec(curr_e->data.mpfr) == rbits) {
                const Expr* xe = curr_e;
                eval_expr = autocompiled_eval_mpfr(acp, &xe);
            }
#endif
            if (!eval_expr) {   /* interpreter path (and per-element fallback) */
                Expr* i_val = is_real ? expr_new_real(val) : expr_copy(curr_e);
                iter_bind(var_sym, i_val);
                eval_expr = evaluate(expr);
                expr_free(i_val);
            }
            if (eval_is_inflight_unwind(eval_expr)) { unwind = eval_expr; break; }
            /* compiled elements reach no evaluator step, and neither does a
             * memoised one (Table[x^2, {10^7}]): poll */
            if (AUTOCOMPILE_STOP_DUE()) { expr_free(eval_expr); unwind = autocompile_stop_result(); break; }
            if (results_count == results_cap) { results_cap *= 2; results = realloc(results, sizeof(Expr*) * results_cap); }
            results[results_count++] = eval_expr;

            if (!ac) {   /* advance the exact running value (unused when compiling) */
                Expr* next_e = iter_step_add(curr_e, di_e);
                if (!next_e) {
                    Expr* next_args[2] = { expr_copy(curr_e), expr_copy(di_e) };
                    Expr* next_expr = expr_new_function(expr_new_symbol(SYM_Plus), next_args, 2);
                    next_e = evaluate(next_expr);
                    expr_free(next_expr);
                }
                expr_free(curr_e);
                curr_e = next_e;
            }

            val += di_val;
        }
        mth_progress_pop(ptok);
        if (curr_e) expr_free(curr_e);
        autocompiled_free(ac);
        autocompiled_free(acp);
    }

    /* A finite range whose element count exceeded the backstop: free what was
     * collected and leave Table[...] unevaluated, as Sum/Product do on overflow,
     * rather than returning a silently-truncated list. */
    if (overflow || unwind) {
        for (size_t i = 0; i < results_count; i++) expr_free(results[i]);
        free(results);
        iter_spec_restore(var_sym, old_own);
        iter_spec_free(&s);
        return unwind;
    }

    iter_spec_restore(var_sym, old_own);
    iter_spec_free(&s);

    Expr* result_list = expr_new_function(expr_new_symbol(SYM_List), results, results_count);
    free(results);
    /* Catches every branch the direct path above does not: the exact-iterator
     * loop, Table[expr, {n}], Table[expr, {i, list}], and a body that compiled to
     * an integer or complex result. Declines in O(1) on anything symbolic. */
    return pack_offer(result_list);
}
