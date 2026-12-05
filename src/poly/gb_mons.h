/* gb_mons.h -- the monomial table shared by the GF(p) Groebner engines
 * (gb_f4.c, gb_f5.c).
 *
 * Exponent vectors are interned in an open-addressing hash table and named by
 * a dense id (the hash is linear, so a product hashes by one addition), so a polynomial is an array of ids, a monomial product is one
 * lookup, and a dense per-monomial array (a reduction accumulator, a column
 * map) is indexed directly.  Each id carries its total degree, a divisibility
 * mask (bit v set when the exponent of variable v is positive) and its hash.
 *
 * The orders are FLINT's (ORD_LEX, ORD_DEGLEX, ORD_DEGREVLEX, variable 0 most
 * significant); gbm_cmp is < 0 when the first monomial is the LARGER, i.e. the
 * descending term order FLINT stores polynomials in.
 *
 * Header-only (static inline): the comparison and divisibility tests sit in
 * the engines' inner loops. */
#ifndef GB_MONS_H
#define GB_MONS_H

#ifdef USE_FLINT
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/mpoly.h>
#include "gb_prof.h"        /* gbm_profile */

typedef struct {
    slong nv;
    int ord;
    ulong* ex;          /* n * nv */
    ulong* deg;         /* total degree */
    ulong* mask;        /* divisibility mask (gbm_mask) */
    ulong* hash;        /* the LINEAR hash: sum of e[v] * rv[v] (gbm_hash) */
    slong n, cap;
    slong* tab; slong tcap; int tlg;    /* open addressing, id + 1; tcap = 2^tlg */
    ulong* rv;          /* nv random odd multipliers of the hash */
    int mbits;          /* mask thresholds per variable (1 when nv > 64) */
    ulong onebits;      /* the "exponent >= 1" bit of every variable */
} GbMons;

/* The divisibility mask.  Variable v owns mbits bits; bit k is set when the
 * exponent reaches the k-th threshold (1, 2, 3, 4, 6, 8, 12, 16).  If a
 * divides b, every bit of a is a bit of b, so `mask[a] & ~mask[b]` rejects
 * most non-divisors with one instruction -- with one bit per variable (the
 * exponent is positive) it rejected almost nothing in a dense system.  Past
 * 64 variables each variable gets one bit, shared modulo 64, which is still a
 * necessary condition.  The first bit of each variable (exponent >= 1) is in
 * onebits: two monomials are coprime when their masks share none of those. */
static const ulong gbm_thresholds[8] = {1, 2, 3, 4, 6, 8, 12, 16};
static inline ulong gbm_mask(const GbMons* M, const ulong* e) {
    ulong m = 0;
    slong nv = M->nv;
    if (M->mbits == 1) {
        for (slong v = 0; v < nv; v++) if (e[v]) m |= UWORD(1) << (v % FLINT_BITS);
        return m;
    }
    for (slong v = 0; v < nv; v++) {
        ulong x = e[v];
        for (int k = 0; k < M->mbits && x >= gbm_thresholds[k]; k++)
            m |= UWORD(1) << (v * M->mbits + k);
    }
    return m;
}

/* The hash of an exponent vector: linear, so the hash of a product is the sum
 * of the hashes (gbm_mul_h) -- a row's monomials hash with one addition each. */
static inline ulong gbm_hash(const GbMons* M, const ulong* e) {
    ulong h = 0;
    for (slong v = 0; v < M->nv; v++) h += e[v] * M->rv[v];
    return h;
}
/* The table slot of a hash (the linear hash's low bits are mixed first). */
static inline ulong gbm_slot(const GbMons* M, ulong h) {
    return ((h ^ (h >> 31)) * UWORD(0x9E3779B97F4A7C15)) >> (FLINT_BITS - M->tlg);
}

static inline void gbm_init(GbMons* M, slong nv, int ord) {
    memset(M, 0, sizeof *M);
    M->nv = nv; M->ord = ord;
    M->tlg = 10; M->tcap = WORD(1) << M->tlg;
    M->tab = flint_calloc((size_t)M->tcap, sizeof(slong));
    M->rv = flint_malloc((size_t)(nv ? nv : 1) * sizeof(ulong));
    ulong z = UWORD(0x243F6A8885A308D3);            /* splitmix64: fixed, reproducible */
    for (slong v = 0; v < nv; v++) {
        z += UWORD(0x9E3779B97F4A7C15);
        ulong x = z;
        x = (x ^ (x >> 30)) * UWORD(0xBF58476D1CE4E5B9);
        x = (x ^ (x >> 27)) * UWORD(0x94D049BB133111EB);
        M->rv[v] = (x ^ (x >> 31)) | 1;
    }
    if (nv > FLINT_BITS || nv < 1) { M->mbits = 1; M->onebits = ~UWORD(0); }
    else {
        slong b = FLINT_BITS / nv;
        M->mbits = (int)(b > 8 ? 8 : b);
        for (slong v = 0; v < nv; v++) M->onebits |= UWORD(1) << (v * M->mbits);
    }
}
static inline void gbm_clear(GbMons* M) {
    flint_free(M->ex); flint_free(M->deg); flint_free(M->mask); flint_free(M->hash); flint_free(M->tab);
    flint_free(M->rv);
}

/* The id of exponent vector e whose hash is h, inserted when new. */
static inline slong gbm_id_h(GbMons* M, const ulong* e, ulong h) {
    slong nv = M->nv;
    ulong at = gbm_slot(M, h);
    while (M->tab[at]) {
        slong k = M->tab[at] - 1;
        if (M->hash[k] == h) {
            const ulong* ek = M->ex + k * nv;
            slong v = 0;
            while (v < nv && ek[v] == e[v]) v++;
            if (v == nv) return k;
        }
        at = (at + 1) & (ulong)(M->tcap - 1);
    }
    if (M->n == M->cap) {
        M->cap = M->cap ? 2 * M->cap : 1024;
        M->ex = flint_realloc(M->ex, (size_t)(M->cap * nv) * sizeof(ulong));
        M->deg = flint_realloc(M->deg, (size_t)M->cap * sizeof(ulong));
        M->mask = flint_realloc(M->mask, (size_t)M->cap * sizeof(ulong));
        M->hash = flint_realloc(M->hash, (size_t)M->cap * sizeof(ulong));
    }
    slong k = M->n++;
    memcpy(M->ex + k * nv, e, (size_t)nv * sizeof(ulong));
    ulong d = 0;
    for (slong v = 0; v < nv; v++) d += e[v];
    M->deg[k] = d; M->mask[k] = gbm_mask(M, e); M->hash[k] = h;
    M->tab[at] = k + 1;
    if (2 * M->n > M->tcap) {                         /* rehash */
        flint_free(M->tab);
        M->tlg++; M->tcap *= 2;
        M->tab = flint_calloc((size_t)M->tcap, sizeof(slong));
        for (slong i = 0; i < M->n; i++) {
            ulong a = gbm_slot(M, M->hash[i]);
            while (M->tab[a]) a = (a + 1) & (ulong)(M->tcap - 1);
            M->tab[a] = i + 1;
        }
    }
    return k;
}

/* The id of exponent vector e, inserted when new. */
static inline slong gbm_id(GbMons* M, const ulong* e) {
    return gbm_id_h(M, e, gbm_hash(M, e));
}

/* The id of the product of monomial a (an id) and the exponent vector u whose
 * hash is hu (gbm_hash): the hash is one addition. */
static inline slong gbm_mul_h(GbMons* M, slong a, const ulong* u, ulong hu, ulong* tmp) {
    const ulong* ea = M->ex + a * M->nv;
    for (slong v = 0; v < M->nv; v++) tmp[v] = ea[v] + u[v];
    return gbm_id_h(M, tmp, M->hash[a] + hu);
}

/* The id of the product of monomials a (an id) and the exponent vector u. */
static inline slong gbm_mul(GbMons* M, slong a, const ulong* u, ulong* tmp) {
    return gbm_mul_h(M, a, u, gbm_hash(M, u), tmp);
}

/* < 0 when monomial a is the larger (FLINT's descending term order). */
static inline int gbm_cmp(const GbMons* M, slong a, slong b) {
    if (a == b) return 0;
    slong nv = M->nv;
    if (M->ord != ORD_LEX && M->deg[a] != M->deg[b]) return M->deg[a] > M->deg[b] ? -1 : 1;
    const ulong* ea = M->ex + a * nv; const ulong* eb = M->ex + b * nv;
    if (M->ord == ORD_DEGREVLEX) {
        for (slong v = nv - 1; v >= 0; v--)
            if (ea[v] != eb[v]) return ea[v] < eb[v] ? -1 : 1;
        return 0;
    }
    for (slong v = 0; v < nv; v++)
        if (ea[v] != eb[v]) return ea[v] > eb[v] ? -1 : 1;
    return 0;
}

static inline int gbm_divides(const GbMons* M, slong a, slong b) {      /* a | b */
    if (M->mask[a] & ~M->mask[b]) return 0;
    const ulong* ea = M->ex + a * M->nv; const ulong* eb = M->ex + b * M->nv;
    for (slong v = 0; v < M->nv; v++) if (ea[v] > eb[v]) return 0;
    return 1;
}

/* Sort ids descending in the order (merge sort: qsort has no context). */
static inline void gbm_sort(const GbMons* M, slong* a, slong n, slong* tmp) {
    if (n < 2) return;
    if (n < 16) {
        for (slong i = 1; i < n; i++) {
            slong x = a[i], j = i;
            while (j > 0 && gbm_cmp(M, a[j - 1], x) > 0) { a[j] = a[j - 1]; j--; }
            a[j] = x;
        }
        return;
    }
    slong h = n / 2;
    gbm_sort(M, a, h, tmp);
    gbm_sort(M, a + h, n - h, tmp);
    slong i = 0, j = h, k = 0;
    while (i < h && j < n) tmp[k++] = gbm_cmp(M, a[i], a[j]) <= 0 ? a[i++] : a[j++];
    while (i < h) tmp[k++] = a[i++];
    while (j < n) tmp[k++] = a[j++];
    memcpy(a, tmp, (size_t)n * sizeof(slong));
}

/* MATHILDA_GB_PROFILE: record the table's size and its mean probe length (a
 * successful lookup of entry k walks from its home slot to its own: the
 * displacement + 1 slots, each a hash compare).  Called once per engine run,
 * only while profiling; the largest table of the call is kept. */
static inline void gbm_profile(const GbMons* M) {
    if (M->n <= gbp_cnt[GBC_TABLE]) return;
    int64_t sum = 0;
    for (slong a = 0; a < M->tcap; a++) {
        if (!M->tab[a]) continue;
        ulong home = gbm_slot(M, M->hash[M->tab[a] - 1]);
        sum += (int64_t)(((ulong)a - home) & (ulong)(M->tcap - 1)) + 1;
    }
    gbp_cnt[GBC_TABLE] = M->n; gbp_cnt[GBC_TABLE_NV] = M->nv; gbp_cnt[GBC_PROBE_SUM] = sum;
}

/* MATHILDA_GB_PROFILE=3: the row census (gb_prof.h) for the row u g, g's
 * key `key` >= 0, u the multiplier's id, len its terms. */
static inline void gbm_census(const GbMons* M, int64_t key, slong u, slong len) {
    int ph = gbp_switch(GBP_CENSUS);
    GbpList* L = gbp_census_list(key);
    int exact = 0, div = 0;
    for (int64_t k = 0; k < L->n && !exact; k++) {
        if (L->m[k] == u) exact = 1;
        else if (!div && gbm_divides(M, (slong)L->m[k], u)) div = 1;
    }
    gbp_cnt[GBC_CENSUS_ROWS]++; gbp_cnt[GBC_CENSUS_TERMS] += len;
    if (exact) { gbp_cnt[GBC_CENSUS_EXACT]++; gbp_cnt[GBC_CENSUS_EXACT_TERMS] += len; }
    else if (div) { gbp_cnt[GBC_CENSUS_DIV]++; gbp_cnt[GBC_CENSUS_DIV_TERMS] += len; }
    if (!exact) {
        if (L->n == L->c) {
            L->c = L->c ? 2 * L->c : 8;
            L->m = realloc(L->m, (size_t)L->c * sizeof(int64_t));
        }
        L->m[L->n++] = u;
    }
    gbp_switch(ph);
}

/* A max-heap of monomial ids in the order. */
typedef struct { slong* a; slong n, c; } GbmHeap;
static inline void gbm_heap_push(GbmHeap* H, const GbMons* M, slong x) {
    if (H->n == H->c) { H->c = H->c ? 2 * H->c : 256; H->a = flint_realloc(H->a, (size_t)H->c * sizeof(slong)); }
    slong i = H->n++;
    while (i > 0) {
        slong up = (i - 1) / 2;
        if (gbm_cmp(M, H->a[up], x) <= 0) break;       /* parent larger: stop */
        H->a[i] = H->a[up]; i = up;
    }
    H->a[i] = x;
}
static inline slong gbm_heap_pop(GbmHeap* H, const GbMons* M) {
    slong top = H->a[0], x = H->a[--H->n], i = 0;
    for (;;) {
        slong l = 2 * i + 1, r = l + 1, b = i;
        slong bv = x;
        if (l < H->n && gbm_cmp(M, H->a[l], bv) < 0) { b = l; bv = H->a[l]; }
        if (r < H->n && gbm_cmp(M, H->a[r], bv) < 0) { b = r; bv = H->a[r]; }
        if (b == i) break;
        H->a[i] = H->a[b]; i = b;
    }
    if (H->n) H->a[i] = x;
    return top;
}

#endif /* USE_FLINT */
#endif /* GB_MONS_H */
