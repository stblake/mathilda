/*
 * ac_cache.c
 * ----------
 * The invariant cache of the algebraic-curves package.
 *
 * One AcCurve record per canonical AlgebraicCurve[...] expression, keyed on
 * (expr_hash, expr_eq) of the canonical form.  A record holds the parsed
 * polynomial and lazily filled invariant slots (genus, singularities, integral
 * basis, monodromy, ...), so c["Genus"] followed by c["PeriodMatrix"] computes
 * the shared sub-results once.
 *
 * The presence of a record also certifies that its key passed validation:
 * re-evaluating a canonical object (which the evaluator does every time the
 * object flows through an expression) is then a hash probe, not a fresh
 * irreducibility test.
 *
 * Records are refcounted.  The cache holds one reference; every caller of
 * ac_curve_lookup holds another until ac_curve_release.  Eviction (LRU, a fixed
 * AC_CACHE_SIZE slots) only drops the cache's reference, so a record in use by
 * a running computation -- possibly one that re-enters the package and causes
 * an eviction -- stays alive until its user lets go.
 */
#include "ac_internal.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include "alg_curves.h"
#include "sym_names.h"

#define AC_CACHE_SIZE 32

static AcCurve* g_cache[AC_CACHE_SIZE];   /* most recently used first */
static int g_cache_n = 0;
static int g_atexit = 0;

static void ac_curve_free(AcCurve* c) {
    for (int k = 0; k < AC_SLOT_COUNT; k++)
        if (c->slot[k]) expr_free(c->slot[k]);
    for (int k = 0; k < 4; k++)
        if (c->ext[k] && c->ext_free[k]) c->ext_free[k](c->ext[k]);
    ac_bpoly_clear(c->f);
    expr_free(c->key);
    free(c);
}

void ac_curve_retain(AcCurve* c) {
    if (c) c->refs++;
}

void ac_curve_release(AcCurve* c) {
    if (c && --c->refs == 0) ac_curve_free(c);
}

void ac_cache_clear(void) {
    for (int i = 0; i < g_cache_n; i++) ac_curve_release(g_cache[i]);
    g_cache_n = 0;
}

static int cache_find(const Expr* canon, uint64_t h) {
    for (int i = 0; i < g_cache_n; i++)
        if (g_cache[i]->hash == h && expr_eq(g_cache[i]->key, canon)) return i;
    return -1;
}

static void cache_touch(int i) {
    AcCurve* c = g_cache[i];
    memmove(g_cache + 1, g_cache, (size_t)i * sizeof(AcCurve*));
    g_cache[0] = c;
}

int ac_cache_contains(const Expr* canon) {
    return cache_find(canon, expr_hash(canon)) >= 0;
}

AcCurve* ac_curve_lookup(const Expr* canon) {
    int i = cache_find(canon, expr_hash(canon));
    if (i < 0) return NULL;
    cache_touch(i);
    AcCurve* c = g_cache[0];
    ac_curve_retain(c);
    return c;
}

/* Take ownership of a fully built record (refs == 1, the cache's) and insert it
 * at the front; the caller receives an extra retained reference. */
AcCurve* ac_cache_insert(AcCurve* c) {
    if (!g_atexit) { atexit(ac_cache_clear); g_atexit = 1; }
    int i = cache_find(c->key, c->hash);
    if (i >= 0) {                 /* raced in by a nested computation */
        ac_curve_release(c);
        cache_touch(i);
        ac_curve_retain(g_cache[0]);
        return g_cache[0];
    }
    if (g_cache_n == AC_CACHE_SIZE) {
        ac_curve_release(g_cache[AC_CACHE_SIZE - 1]);
        g_cache_n--;
    }
    memmove(g_cache + 1, g_cache, (size_t)g_cache_n * sizeof(AcCurve*));
    g_cache[0] = c;
    g_cache_n++;
    ac_curve_retain(c);
    return c;
}

AcCurve* ac_curve_new(Expr* key, const ac_bpoly_t f) {
    AcCurve* c = mth_xcalloc(1, sizeof(AcCurve));
    c->refs = 1;
    c->key = key;
    c->hash = expr_hash(key);
    const Expr* vars = key->data.function.args[1];
    c->x = vars->data.function.args[0];
    c->y = vars->data.function.args[1];
    c->z = vars->data.function.arg_count == 3 ? vars->data.function.args[2] : NULL;
    ac_bpoly_init(c->f);
    ac_bpoly_set(c->f, f);
    c->degree = ac_bpoly_total_degree(c->f);
    return c;
}

#else /* !USE_FLINT */

#include "alg_curves.h"

void ac_cache_clear(void) {}

#endif /* USE_FLINT */
