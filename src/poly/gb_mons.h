/* gb_mons.h -- the monomial table shared by the GF(p) Groebner engines
 * (gb_f4.c, gb_f5.c).
 *
 * Exponent vectors are interned in an open-addressing hash table and named by
 * a dense id, so a polynomial is an array of ids, a monomial product is one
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
#include <string.h>
#include <flint/flint.h>
#include <flint/mpoly.h>

typedef struct {
    slong nv;
    int ord;
    ulong* ex;          /* n * nv */
    ulong* deg;         /* total degree */
    ulong* mask;        /* divisibility mask: bit v set when exponent of v > 0 */
    ulong* hash;
    slong n, cap;
    slong* tab; slong tcap;     /* open addressing, id + 1 */
} GbMons;

static inline ulong gbm_hash(const ulong* e, slong nv) {
    ulong h = UWORD(1469598103934665603);
    for (slong v = 0; v < nv; v++) h = (h ^ e[v]) * UWORD(1099511628211);
    return h ^ (h >> 29);
}

static inline void gbm_init(GbMons* M, slong nv, int ord) {
    memset(M, 0, sizeof *M);
    M->nv = nv; M->ord = ord;
    M->tcap = 1024;
    M->tab = flint_calloc((size_t)M->tcap, sizeof(slong));
}
static inline void gbm_clear(GbMons* M) {
    flint_free(M->ex); flint_free(M->deg); flint_free(M->mask); flint_free(M->hash); flint_free(M->tab);
}

static inline ulong gbm_mask(const ulong* e, slong nv) {
    ulong m = 0;
    for (slong v = 0; v < nv; v++) if (e[v]) m |= UWORD(1) << (v % FLINT_BITS);
    return m;
}

/* The id of exponent vector e, inserted when new. */
static inline slong gbm_id(GbMons* M, const ulong* e) {
    slong nv = M->nv;
    ulong h = gbm_hash(e, nv);
    ulong at = h & (ulong)(M->tcap - 1);
    while (M->tab[at]) {
        slong k = M->tab[at] - 1;
        if (M->hash[k] == h && memcmp(M->ex + k * nv, e, (size_t)nv * sizeof(ulong)) == 0) return k;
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
    M->deg[k] = d; M->mask[k] = gbm_mask(e, nv); M->hash[k] = h;
    M->tab[at] = k + 1;
    if (2 * M->n > M->tcap) {                         /* rehash */
        flint_free(M->tab);
        M->tcap *= 2;
        M->tab = flint_calloc((size_t)M->tcap, sizeof(slong));
        for (slong i = 0; i < M->n; i++) {
            ulong a = M->hash[i] & (ulong)(M->tcap - 1);
            while (M->tab[a]) a = (a + 1) & (ulong)(M->tcap - 1);
            M->tab[a] = i + 1;
        }
    }
    return k;
}

/* The id of the product of monomials a (an id) and the exponent vector u. */
static inline slong gbm_mul(GbMons* M, slong a, const ulong* u, ulong* tmp) {
    const ulong* ea = M->ex + a * M->nv;
    for (slong v = 0; v < M->nv; v++) tmp[v] = ea[v] + u[v];
    return gbm_id(M, tmp);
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
