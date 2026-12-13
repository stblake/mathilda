/*
 * Mathilda — generic validity of an expression at sample points.
 * See zero_test_generic.h for the contract.
 */
#include "zero_test_generic.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "arithmetic.h"   /* arith_warnings_mute_push/pop */
#include "eval.h"
#include "internal.h"
#include "attr.h"
#include "sym_names.h"
#include "symtab.h"

static Expr* zg_fn2(const char* head, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(head), (Expr*[]){ a, b }, 2);
}

/* Named numeric constants and the infinity / indeterminate markers: never
 * sampled. */
static bool zg_is_constant_sym(const char* n) {
    return n == SYM_Pi || n == SYM_E || n == SYM_I || n == SYM_EulerGamma
        || n == SYM_Catalan || n == SYM_GoldenRatio || n == SYM_Degree
        || n == SYM_Glaisher || n == SYM_Khinchin || n == SYM_GoldenAngle
        || n == SYM_Indeterminate || n == SYM_ComplexInfinity
        || n == SYM_Infinity || n == SYM_Undefined || n == SYM_DirectedInfinity
        || n == SYM_True || n == SYM_False;
}

static bool zg_contains_sym(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (zg_contains_sym(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (zg_contains_sym(e->data.function.args[i], name)) return true;
    return false;
}

void zt_gen_init(ZtGenSampler* g) { memset(g, 0, sizeof *g); }

static void zg_add_atom(ZtGenSampler* g, const Expr* a) {
    for (size_t i = 0; i < g->n_atoms; i++)
        if (expr_eq(g->atoms[i], (Expr*)a)) return;
    if (g->n_atoms == g->cap) {
        g->cap = g->cap ? 2 * g->cap : 4;
        g->atoms = (Expr**)realloc(g->atoms, sizeof(Expr*) * g->cap);
    }
    g->atoms[g->n_atoms++] = expr_copy((Expr*)a);
}

void zt_gen_collect(ZtGenSampler* g, const Expr* e, const Expr* exclude) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        if (exclude && exclude->type == EXPR_SYMBOL && n == exclude->data.symbol.name)
            return;
        if (zg_is_constant_sym(n)) return;
        SymbolDef* d = symtab_lookup(n);
        if (d && d->own_values) return;
        zg_add_atom(g, e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && !zg_is_constant_sym(h->data.symbol.name)) {
        /* A call of a head with no evaluation rule and no numeric meaning is an
         * opaque quantity (DSolve's C[1]): sample it whole. */
        SymbolDef* d = symtab_lookup(h->data.symbol.name);
        if (!d || (!d->builtin_func && !d->down_values
                   && !(d->attributes & ATTR_NUMERICFUNCTION))) {
            if (!(exclude && zg_contains_sym(e, exclude->data.symbol.name)))
                zg_add_atom(g, e);
            return;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        zt_gen_collect(g, e->data.function.args[i], exclude);
}

/* Deterministic LCG: the same question always gets the same points. */
static uint64_t zg_next(uint64_t* s) {
    *s = *s * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
    return *s >> 33;
}

/* A signed rational n/d, n and d in [1, 23]: magnitudes from 1/23 to 23, spread
 * evenly on a log scale, so a point lands inside |u| < 1 as often as outside it
 * and in every other region a branch condition (the sign of a real part, ...)
 * carves out; small enough that exact evaluation stays cheap and Exp of a
 * polynomial stays representable. */
static Expr* zg_rational(uint64_t* s, int64_t range) {
    int64_t n = (int64_t)(zg_next(s) % (uint64_t)range) + 1;
    int64_t d = (int64_t)(zg_next(s) % (uint64_t)range) + 1;
    if (zg_next(s) & 1) n = -n;
    return eval_and_free(zg_fn2("Rational", expr_new_integer(n), expr_new_integer(d)));
}

void zt_gen_build(ZtGenSampler* g, bool real_only) {
    uint64_t s = UINT64_C(0x9E3779B97F4A7C15);
    for (size_t k = 0; k < ZT_GEN_POINTS + ZT_GEN_CONFIRM; k++) {
        /* the confirmation points reach further out (and further in) */
        int64_t range = (k < ZT_GEN_POINTS) ? 23 : 97;
        Expr** row = (Expr**)malloc(sizeof(Expr*) * (g->n_atoms ? g->n_atoms : 1));
        /* Half the confirmation points hug the real axis (Im = Re/m with
         * 10 <= m <= 97): a region of validity that is open but thin around
         * real parameters is met there, while a candidate valid ON the real
         * axis only -- a measure-zero set, the cut of a principal branch --
         * still fails at every such point. */
        bool near_real = k >= ZT_GEN_POINTS && (k % 2 == 0);
        for (size_t i = 0; i < g->n_atoms; i++) {
            Expr* re = zg_rational(&s, range);
            if (real_only) { row[i] = re; continue; }
            Expr* im;
            if (near_real) {
                int64_t m = (int64_t)(zg_next(&s) % 88) + 10;
                if (zg_next(&s) & 1) m = -m;
                im = eval_and_free(zg_fn2("Times", expr_copy(re),
                         zg_fn2("Rational", expr_new_integer(1), expr_new_integer(m))));
            } else {
                im = zg_rational(&s, range);
            }
            row[i] = eval_and_free(zg_fn2("Complex", re, im));
        }
        g->pts[k] = row;
    }
    g->n_pts = ZT_GEN_POINTS + ZT_GEN_CONFIRM;
}

void zt_gen_free(ZtGenSampler* g) {
    for (size_t k = 0; k < g->n_pts; k++) {
        for (size_t i = 0; i < g->n_atoms; i++) expr_free(g->pts[k][i]);
        free(g->pts[k]);
    }
    for (size_t i = 0; i < g->n_atoms; i++) expr_free(g->atoms[i]);
    free(g->atoms);
    memset(g, 0, sizeof *g);
}

int zt_gen_zero_at(const ZtGenSampler* g, size_t k, const Expr* e) {
    if (k >= g->n_pts) return -1;
    arith_warnings_mute_push();
    Expr* v;
    if (g->n_atoms == 0) {
        v = eval_and_free(expr_copy((Expr*)e));
    } else {
        Expr** rules = (Expr**)malloc(sizeof(Expr*) * g->n_atoms);
        for (size_t i = 0; i < g->n_atoms; i++)
            rules[i] = zg_fn2("Rule", expr_copy(g->atoms[i]), expr_copy(g->pts[k][i]));
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, g->n_atoms);
        free(rules);
        v = eval_and_free(internal_replace_all((Expr*[]){ expr_copy((Expr*)e), rl }, 2));
    }
    int r = -1;
    if (!zg_contains_sym(v, SYM_Indeterminate) && !zg_contains_sym(v, SYM_ComplexInfinity)
        && !zg_contains_sym(v, SYM_DirectedInfinity) && !zg_contains_sym(v, SYM_Infinity)) {
        ZeroTestResult z = zero_test_decide(v);
        r = (z == ZERO_TEST_TRUE) ? 1 : (z == ZERO_TEST_FALSE) ? 0 : -1;
    }
    expr_free(v);
    arith_warnings_mute_pop();
    return r;
}

ZtGenClass zt_gen_classify(const ZtGenSampler* g, const Expr* e, int* valid) {
    size_t yes = 0, no = 0;
    for (size_t k = 0; k < ZT_GEN_POINTS; k++) {
        int v = (k < g->n_pts) ? zt_gen_zero_at(g, k, e) : -1;
        if (valid) valid[k] = v;
        if (v == 1) yes++;
        else if (v == 0) no++;
    }
    if (yes + no < ZT_GEN_MIN_DECIDED) return ZT_GEN_UNDECIDED;
    if (no == 0) return ZT_GEN_ALL;
    if (yes == 0) return ZT_GEN_NONE;
    return ZT_GEN_SOME;
}

bool zt_gen_none_confirmed(const ZtGenSampler* g, const Expr* e) {
    size_t decided = 0;
    for (size_t k = ZT_GEN_POINTS; k < g->n_pts; k++) {
        int v = zt_gen_zero_at(g, k, e);
        if (v == 1) return false;
        if (v == 0) decided++;
    }
    return decided >= ZT_GEN_CONFIRM / 2;
}

ZeroTestResult zero_test_decide_complex_generic(const Expr* e) {
    ZtGenSampler g;
    zt_gen_init(&g);
    zt_gen_collect(&g, e, NULL);
    if (g.n_atoms == 0) { zt_gen_free(&g); return ZERO_TEST_UNKNOWN; }
    zt_gen_build(&g, false);
    size_t yes = 0;
    ZeroTestResult r = ZERO_TEST_UNKNOWN;
    for (size_t k = 0; k < ZT_GEN_POINTS; k++) {
        int v = zt_gen_zero_at(&g, k, e);
        if (v == 0) { r = ZERO_TEST_FALSE; break; }   /* one non-zero point decides */
        if (v == 1) yes++;
    }
    if (r == ZERO_TEST_UNKNOWN && yes >= ZT_GEN_MIN_DECIDED) r = ZERO_TEST_TRUE;
    zt_gen_free(&g);
    return r;
}
