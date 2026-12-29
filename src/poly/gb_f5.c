/*
 * gb_f5.c -- signature-based Groebner bases over GF(p), word-size p: the F5
 * family in its modern formulation, the "rewrite basis" algorithm (Eder and
 * Roune, "Signature rewriting in Groebner basis computation", ISSAC 2013;
 * Eder and Faugere, "A survey on signature-based algorithms for computing
 * Groebner bases", J. Symb. Comp. 2017, Algorithm RB).  See
 * docs/notes/f5_plan.md.
 *
 * Every element carries a SIGNATURE: the leading term of a module
 * representation sum h_i e_i -> sum h_i f_i, here a monomial times a unit
 * vector, ordered position over term (the larger index first, then the
 * polynomial order on the monomial) -- so all of <f_1..f_{i-1}> is finished
 * before e_i, as Faugere's incremental F5.  The S-pairs are processed in
 * increasing signature, ONE per signature, and an S-pair is dropped before
 * any reduction when
 *   - SYZYGY criterion: a known syzygy signature divides its signature.  The
 *     known syzygies are the principal ones, lm(g) e_i for every g of index
 *     < i (Faugere's F5 criterion), and the signature of every earlier
 *     reduction to zero;
 *   - REWRITE criterion: an element added after its generator has a
 *     signature dividing it (the "add" rewrite order: the latest element
 *     whose signature divides T is the canonical rewriter of T, and only its
 *     S-pair is computed).
 * The survivor (T / sig(r)) r is reduced REGULARLY: a term m may be reduced
 * by g only when sig((m / lm g) g) < T.  A reduction to zero is a new
 * syzygy signature; anything else is a new element -- including a SINGULAR
 * one (its leading term divisible by an element of the same signature),
 * which the add rewrite order needs as a rewriter (f5_reduce).  The equal-
 * signature S-pairs (both multiples of one signature) are never formed.
 * For a regular sequence no reduction reaches zero (Faugere's
 * theorem), which is where F5 saves the work F4 spends on zero rows
 * (katsura-9: msolve's F4 reduces 1708 rows to zero).
 *
 * The result is a Groebner basis (every S-pair of the signature basis is
 * covered); its reduced form comes from gb_f4_reduce_nmod (gb_f4.c), the
 * same minimalisation and interreduction F4 ends with.
 *
 * Arithmetic: monomials interned in the table of gb_mons.h (shared with F4);
 * a reduction runs on a dense coefficient array indexed by monomial id and a
 * max-heap of the live monomials, the shape of F4's interreduction.  This is
 * the polynomial-at-a-time core (phase 1 of the plan); the matrix form, all
 * S-pairs of one signature degree as the rows of one signature-ordered
 * matrix, is phase 2.
 *
 * TimeConstrained: tc_deadline_passed is polled per signature and every 4096
 * reduction steps (the sequential loop); in the matrix form every 256
 * popped S-pairs and inside every phase of a batch (S-rows, symbolic
 * preprocessing, the sorts, column setup, elimination, results).  Polling
 * only between batches overshot by up to 5 s on boolean MQ mod 2, where one
 * batch ran for tens of seconds.  On expiry everything is freed and *expired returned.  No
 * global state is written: the multimodular routes run it on worker threads.
 */
#include "gb_f5.h"

#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>
#include <flint/nmod.h>

#include "core.h"           /* tc_deadline_passed */
#include "gb_f4.h"          /* gb_f4_reduce_nmod */
#include "gb_mons.h"        /* the monomial table */
#include "gb_f4_internal.h" /* the matrix kernel (gb_mat_*) */
#include "gb_prof.h"         /* MATHILDA_GB_PROFILE: the phase switches */
#include <stdio.h>

/* GroebnerBasis[..., Method -> "F5"] nesting counter and the hit count. */
static int f5_depth = 0;
int* gb_f5_counter(void) { return &f5_depth; }
static long f5_hits = 0;
long gb_f5_hits(void) { return f5_hits; }

/* ------------------------------------------------------------------ */
/*  State                                                              */
/* ------------------------------------------------------------------ */

typedef struct {
    slong len; slong* mon; ulong* cf;   /* monic, descending in the order */
    uint32_t* cf32;                     /* the coefficients as 32-bit words (p < 2^32), else NULL */
    slong sm, si;                       /* the signature sm e_si */
    ulong* lx;                          /* 2 nv: the exponents of the leading monomial,
                                         * then of sm (f5_add's pair loop reads them
                                         * unpacked; the table's vectors are packed) */
} F5Elt;

/* Fill element g's unpacked leading monomial and signature (F5Elt.lx). */
static void f5_elt_unpack(GbMons* M, F5Elt* g) {
    g->lx = flint_malloc((size_t)(2 * (M->nv ? M->nv : 1)) * sizeof(ulong));
    gbm_exp(M, g->mon[0], g->lx);
    gbm_exp(M, g->sm, g->lx + M->nv);
}

/* An S-pair: its signature and the element it multiplies (gen >= 0), or the
 * input -1 - gen itself (the signature e_i). */
typedef struct { slong sm, si, gen; } F5Pair;

/* The known syzygy signatures of one index: monomial ids, minimal, with
 * their divisibility masks alongside (mk[k] = the table's mask of m[k]).
 * Almost every S-pair candidate dies by this criterion (noon-8 mod p: 99 %
 * of 1.18 million), after a scan that averaged 450 entries: the masks are
 * read contiguously, not through the table, and the entry that killed a
 * candidate moves to the front (the set is all that matters, not its
 * order), so the next candidate -- usually of the same element, with a
 * similar signature -- meets it first. */
typedef struct { slong* m; ulong* mk; slong n, c; } F5Syz;

/* Entry k of h to the front (order is immaterial; see F5Syz). */
static void f5_syz_front(F5Syz* h, slong k) {
    if (k == 0) return;
    slong m = h->m[k]; ulong mk = h->mk[k];
    h->m[k] = h->m[0]; h->mk[k] = h->mk[0];
    h->m[0] = m; h->mk[0] = mk;
}

typedef struct {
    GbMons M;
    nmod_t mod;
    slong nv;
    F5Elt* G; slong ng, cg;             /* the signature basis, increasing signature */
    slong* glm; ulong* glk;             /* by element (room for cg): its leading monomial's id
                                         * and mask, side by side for f5_divisors' scan */
    F5Syz* H; slong nidx;               /* syzygy signatures, by index */
    F5Pair* Q; slong nq, cq;            /* min-heap of S-pairs by signature */
    slong* in_len; slong** in_mon; ulong** in_cf;   /* the inputs, by index */
    ulong* coef; char* inh; slong ccap; /* reduction accumulator, by monomial id */
    /* the divisors of each monomial among the elements' leading monomials,
     * by monomial id: dv[m][0..dn[m]) for the elements G[0..dscan[m]) --
     * elements are never removed, so the list only grows (f5_divisors) */
    slong** dv; slong* dn; slong* dc; slong* dscan;
    GbmHeap hp;
    ulong *e1, *e2, *e3, *e4;           /* nv scratch each */
    ulong* ex;                          /* nv scratch: an unpacked output term */
    GbmVec qv;                          /* an S-pair candidate signature, packed */
    GbF5Stats st;
    slong one;                          /* the id of the monomial 1 */
    int small;                          /* p < 2^32 */
    GbRowCache RC;                      /* row reuse (G3.2): the rows' monomials by (source, multiplier) */
} F5;

/* > 0 when the exponent vector a is the LARGER (as -gbm_cmp, on raw vectors:
 * no table lookup). */
static int f5_raw_cmp(const GbMons* M, const ulong* a, const ulong* b) {
    slong nv = M->nv;
    if (M->ord != ORD_LEX) {
        ulong da = 0, db = 0;
        for (slong v = 0; v < nv; v++) { da += a[v]; db += b[v]; }
        if (da != db) return da > db ? 1 : -1;
    }
    if (M->ord == ORD_DEGREVLEX) {
        for (slong v = nv - 1; v >= 0; v--)
            if (a[v] != b[v]) return a[v] < b[v] ? 1 : -1;
        return 0;
    }
    for (slong v = 0; v < nv; v++)
        if (a[v] != b[v]) return a[v] > b[v] ? 1 : -1;
    return 0;
}

/* Signature comparison, position over term: > 0 when (am, ai) is larger. */
static int f5_sig_cmp(const F5* S, slong am, slong ai, slong bm, slong bi) {
    if (ai != bi) return ai > bi ? 1 : -1;
    if (am == bm) return 0;
    return -gbm_cmp(&S->M, am, bm);
}

/* The same on raw monomials (index, exponent vector). */
static int f5_sig_cmp_raw(const F5* S, const ulong* a, slong ai, const ulong* b, slong bi) {
    if (ai != bi) return ai > bi ? 1 : -1;
    return f5_raw_cmp(&S->M, a, b);
}

/* The same on packed vectors out of the table. */
static int f5_sig_cmp_vec(F5* S, GbmVec* a, slong ai, GbmVec* b, slong bi) {
    if (ai != bi) return ai > bi ? 1 : -1;
    return -gbm_vec_cmp(&S->M, a, b);
}

/* The exponent vector of monomial id, unpacked into S->ex (one at a time:
 * the conversions to nmod_mpoly). */
static const ulong* f5_ex(F5* S, slong id) { gbm_exp(&S->M, id, S->ex); return S->ex; }

/* ------------------------------------------------------------------ */
/*  The S-pair heap                                                    */
/* ------------------------------------------------------------------ */

static int f5_pair_lt(const F5* S, const F5Pair* a, const F5Pair* b) {
    return f5_sig_cmp(S, a->sm, a->si, b->sm, b->si) < 0;
}

static void f5_pair_push(F5* S, F5Pair x) {
    if (S->nq == S->cq) {
        S->cq = S->cq ? 2 * S->cq : 256;
        S->Q = flint_realloc(S->Q, (size_t)S->cq * sizeof(F5Pair));
    }
    slong i = S->nq++;
    while (i > 0) {
        slong up = (i - 1) / 2;
        if (!f5_pair_lt(S, &x, S->Q + up)) break;
        S->Q[i] = S->Q[up]; i = up;
    }
    S->Q[i] = x;
}

static F5Pair f5_pair_pop(F5* S) {
    F5Pair top = S->Q[0], x = S->Q[--S->nq];
    slong i = 0;
    for (;;) {
        slong l = 2 * i + 1, r = l + 1, b = i;
        const F5Pair* bv = &x;
        if (l < S->nq && f5_pair_lt(S, S->Q + l, bv)) { b = l; bv = S->Q + l; }
        if (r < S->nq && f5_pair_lt(S, S->Q + r, bv)) { b = r; bv = S->Q + r; }
        if (b == i) break;
        S->Q[i] = S->Q[b]; i = b;
    }
    if (S->nq) S->Q[i] = x;
    return top;
}

/* ------------------------------------------------------------------ */
/*  Syzygies and rewriters                                             */
/* ------------------------------------------------------------------ */

static int f5_syz_divides(F5* S, slong sm, slong si) {
    F5Syz* h = S->H + si;
    ulong em = S->M.mask[sm];
    for (slong k = 0; k < h->n; k++) {
        if (h->mk[k] & ~em) continue;
        if (gbm_divides(&S->M, h->m[k], sm)) { f5_syz_front(h, k); return 1; }
    }
    return 0;
}

/* The same on a raw exponent vector (no table lookup): the S-pair
 * candidates are tested before they are interned -- most of them die here,
 * and interning them all filled the table with monomials never used again
 * (reimer-6: 1.8 million candidates for 4800 pairs kept). */
/* gbm_mask's bits by lookup (f5_mask): gbm_mask_bits[x] (x <= 16) are the
 * threshold bits of exponent x, all eight -- the thresholds are increasing,
 * so the bits set are a prefix and a larger x has all of them.  One lookup
 * per variable where gbm_mask branches on every threshold: the S-pair
 * candidates are masked by the million (noon-8 mod p: 1.2 million).  Kept
 * here, not in gb_mons.h: there the same change cost 35 % of the reducer
 * search on an 18-variable system (code layout of the table's inline
 * functions), though the masks are identical. */
static const unsigned char f5_mask_bits[17] = {
    0x00, 0x01, 0x03, 0x07, 0x0F, 0x0F, 0x1F, 0x1F, 0x3F, 0x3F, 0x3F, 0x3F, 0x7F, 0x7F, 0x7F, 0x7F, 0xFF };
static ulong f5_mask(const GbMons* M, const ulong* e) {
    if (M->mbits == 1) return gbm_mask(M, e);
    ulong m = 0;
    int mb = M->mbits;
    ulong keep = (UWORD(1) << mb) - 1;
    for (slong v = 0; v < M->nv; v++) {
        ulong x = e[v] < 16 ? e[v] : 16;
        m |= ((ulong)f5_mask_bits[x] & keep) << (v * mb);
    }
    return m;
}

static int f5_syz_divides_raw(F5* S, const ulong* e, slong si) {
    F5Syz* h = S->H + si;
    if (!h->n) return 0;
    const GbMons* M = &S->M;
    ulong em = f5_mask(M, e);
    slong nv = M->nv;
    for (slong k = 0; k < h->n; k++) {
        if (h->mk[k] & ~em) continue;
        /* against the raw vector, lane by lane: the candidate is packed only
         * if it survives (G5.2; 99 % die here) */
        const ulong* pk = M->pk + h->m[k] * M->nw;
        slong v = 0;
        while (v < nv && ((pk[M->vw[v]] >> M->vs[v]) & M->lmask) <= e[v]) v++;
        if (v == nv) { f5_syz_front(h, k); return 1; }
    }
    return 0;
}

/* Record the syzygy signature sm e_si, keeping the set minimal. */
static void f5_syz_add(F5* S, slong sm, slong si) {
    if (f5_syz_divides(S, sm, si)) return;
    F5Syz* h = S->H + si;
    slong w = 0;
    for (slong k = 0; k < h->n; k++)
        if (!gbm_divides(&S->M, sm, h->m[k])) { h->m[w] = h->m[k]; h->mk[w] = h->mk[k]; w++; }
    h->n = w;
    if (h->n == h->c) {
        h->c = h->c ? 2 * h->c : 16;
        h->m = flint_realloc(h->m, (size_t)h->c * sizeof(slong));
        h->mk = flint_realloc(h->mk, (size_t)h->c * sizeof(ulong));
    }
    h->mk[h->n] = S->M.mask[sm];
    h->m[h->n++] = sm;
}

/* The canonical rewriter of the signature sm e_si: the latest element whose
 * signature divides it, -1 when none. */
static slong f5_rewriter(const F5* S, slong sm, slong si) {
    for (slong k = S->ng - 1; k >= 0; k--) {
        const F5Elt* g = S->G + k;
        if (g->si != si) { if (g->si < si) break; continue; }
        if (gbm_divides(&S->M, g->sm, sm)) return k;
    }
    return -1;
}

/* ------------------------------------------------------------------ */
/*  New elements: S-pairs and principal syzygies                       */
/* ------------------------------------------------------------------ */

/* Append the element (taken) and form its S-pairs with every earlier one. */
static void f5_add(F5* S, slong len, slong* mon, ulong* cf, slong sm, slong si) {
    int ph = gbp_switch(GBP_ADD);
    if (S->ng == S->cg) {
        S->cg = S->cg ? 2 * S->cg : 64;
        S->G = flint_realloc(S->G, (size_t)S->cg * sizeof(F5Elt));
        S->glm = flint_realloc(S->glm, (size_t)S->cg * sizeof(slong));
        S->glk = flint_realloc(S->glk, (size_t)S->cg * sizeof(ulong));
    }
    slong k = S->ng++;
    F5Elt* b = S->G + k;
    b->len = len; b->mon = mon; b->cf = cf; b->sm = sm; b->si = si;
    S->glm[k] = mon[0]; S->glk[k] = S->M.mask[mon[0]];
    f5_elt_unpack(&S->M, b);
    b->cf32 = NULL;
    if (S->small) {
        b->cf32 = flint_malloc((size_t)len * sizeof(uint32_t));
        for (slong t = 0; t < len; t++) b->cf32[t] = (uint32_t)cf[t];
    }
    S->st.elements++;
    gbp_switch(GBP_PAIRS);
    slong nv = S->nv;
    ulong *l = S->e1, *sa = S->e2, *sb = S->e3;
    const ulong* lb = b->lx; const ulong* mb = b->lx + nv;
    for (slong j = 0; j < k; j++) {
        const F5Elt* a = S->G + j;
        const ulong* la = a->lx; const ulong* ma = a->lx + nv;
        /* the principal syzygy lm(a) e_si, a of a smaller index: the F5
         * criterion.  Only when the first element of index si (signature
         * e_si) arrives -- a later one's would be a multiple.  The other
         * Koszul syzygies (GVW's, lm(a) sig(b) - lm(b) sig(a) of one index)
         * are sound too, but recording them costs a scan of the syzygy list
         * per PAIR of elements: reimer-6 spent 13.8 s there (F4: 0.13 s) */
        int c;
        if (sm == S->one && a->si < si) f5_syz_add(S, a->mon[0], si);
        /* the S-pair: the multiples of a and b reaching lcm(lm a, lm b).  An
         * a of a smaller index (most of them) loses the signature comparison
         * by position alone: only b's multiple is formed. */
        if (a->si < si) {
            for (slong v = 0; v < nv; v++) {
                ulong lv = la[v] > lb[v] ? la[v] : lb[v];
                sb[v] = lv - lb[v] + mb[v];
            }
            c = -1;
        } else {
            for (slong v = 0; v < nv; v++) {
                l[v] = la[v] > lb[v] ? la[v] : lb[v];
                sa[v] = l[v] - la[v] + ma[v];
                sb[v] = l[v] - lb[v] + mb[v];
            }
            c = f5_sig_cmp_raw(S, sa, a->si, sb, si);
        }
        if (c == 0) continue;                       /* singular pair */
        const ulong* qe = c > 0 ? sa : sb;
        slong qi = c > 0 ? a->si : si;
        if (f5_syz_divides_raw(S, qe, qi)) { S->st.syzygy++; continue; }
        gbm_vec_pack(&S->M, &S->qv, qe);
        S->qv.h = gbm_hash(&S->M, qe);              /* hashed only when it is kept */
        F5Pair q;
        q.sm = gbm_vec_id(&S->M, &S->qv); q.si = qi; q.gen = c > 0 ? j : k;
        f5_pair_push(S, q);
    }
    gbp_switch(ph);
}

/* ------------------------------------------------------------------ */
/*  Regular reduction                                                  */
/* ------------------------------------------------------------------ */

/* Room in the per-monomial arrays for monomial id. */
static void f5_grow(F5* S, slong id) {
    slong nc = 2 * id + 1024, oc = S->ccap;
    S->coef = flint_realloc(S->coef, (size_t)nc * sizeof(ulong));
    S->inh = flint_realloc(S->inh, (size_t)nc);
    S->dv = flint_realloc(S->dv, (size_t)nc * sizeof(slong*));
    S->dn = flint_realloc(S->dn, (size_t)nc * sizeof(slong));
    S->dc = flint_realloc(S->dc, (size_t)nc * sizeof(slong));
    S->dscan = flint_realloc(S->dscan, (size_t)nc * sizeof(slong));
    memset(S->coef + oc, 0, (size_t)(nc - oc) * sizeof(ulong));
    memset(S->inh + oc, 0, (size_t)(nc - oc));
    memset(S->dv + oc, 0, (size_t)(nc - oc) * sizeof(slong*));
    memset(S->dn + oc, 0, (size_t)(nc - oc) * sizeof(slong));
    memset(S->dc + oc, 0, (size_t)(nc - oc) * sizeof(slong));
    memset(S->dscan + oc, 0, (size_t)(nc - oc) * sizeof(slong));
    S->ccap = nc;
}
#define F5_GROW(id) do { if ((id) >= S->ccap) f5_grow(S, (id)); } while (0)

/* The elements whose leading monomial divides m (m < S->ccap): the cached
 * list, extended over the elements added since it was last asked for.  A
 * reduction asks this of every monomial it meets; scanning the whole basis
 * each time was most of the engine's time. */
static const slong* f5_divisors(F5* S, slong m, slong* n) {
    if (S->dscan[m] < S->ng) {
        ulong mmask = S->M.mask[m];
        const ulong* glk = S->glk;
        for (slong k = S->dscan[m]; k < S->ng; k++) {
            if (glk[k] & ~mmask) continue;
            slong lg = S->glm[k];
            if (!gbm_divides(&S->M, lg, m)) continue;
            if (S->dn[m] == S->dc[m]) {
                S->dc[m] = S->dc[m] ? 2 * S->dc[m] : 4;
                S->dv[m] = flint_realloc(S->dv[m], (size_t)S->dc[m] * sizeof(slong));
            }
            S->dv[m][S->dn[m]++] = k;
        }
        S->dscan[m] = S->ng;
    }
    *n = S->dn[m];
    return S->dv[m];
}

/* Clear whatever the heap still holds. */
static void f5_drain(F5* S) {
    while (S->hp.n) {
        slong m = gbm_heap_pop(&S->hp, &S->M);
        S->coef[m] = 0; S->inh[m] = 0;
    }
}

/* Reduce u = mult * (mon, cf, len) (mult an exponent vector, NULL for 1),
 * whose signature is sm e_si, regularly by the basis.  1: the nonzero result
 * in *rmon / *rcf / *rlen (allocated, monic, descending); 0: zero; -2: the
 * deadline.
 *
 * A SINGULAR result (its leading term divisible by an element with a multiple
 * of the same signature) is redundant as a reducer, but it is still returned
 * and becomes an element: with the add rewrite order the elements are also
 * the rewriters, and discarding a singular result leaves the signatures it
 * would rewrite to a stale rewriter, whose S-pairs are then wrongly skipped.
 * (noon-5 mod p lost 7 of its 72 reduced-basis elements to exactly that; the
 * regression test pins it.)  The count is kept for the statistics. */
static int f5_reduce(F5* S, GbmVec* mult, const slong* mon, const ulong* cf, slong len,
                     slong sm, slong si, slong** rmon, ulong** rcf, slong* rlen) {
    GbmVec tsig, q;
    gbm_vec_init(&S->M, &tsig); gbm_vec_init(&S->M, &q);
    gbm_vec_of(&S->M, &tsig, sm);
    for (slong t = 0; t < len; t++) {
        slong m = mult ? gbm_mul_vec(&S->M, mon[t], mult) : mon[t];
        F5_GROW(m);
        S->coef[m] = cf[t];
        S->inh[m] = 1;
        gbm_heap_push(&S->hp, &S->M, m);
    }
    slong n = 0, cap = len > 4 ? len : 4;
    slong* rm = flint_malloc((size_t)cap * sizeof(slong));
    ulong* rc = flint_malloc((size_t)cap * sizeof(ulong));
    int res = 0, top = 1;
    slong steps = 0;
    while (S->hp.n) {
        if ((++steps & 4095) == 0 && tc_deadline_passed()) { res = -2; break; }
        slong m = gbm_heap_pop(&S->hp, &S->M);
        S->inh[m] = 0;
        ulong c = S->coef[m]; S->coef[m] = 0;
        if (!c) continue;
        /* the shortest regular reducer of m; sing: one of equal signature
         * (then m, if it is the leading term, makes the result SINGULAR) */
        slong best = -1; int sing = 0;
        slong ndv; const slong* dvs = f5_divisors(S, m, &ndv);
        for (slong d = 0; d < ndv; d++) {
            slong k = dvs[d];
            const F5Elt* g = S->G + k;
            slong lg = g->mon[0];
            if (best >= 0 && g->len >= S->G[best].len) continue;
            int c2 = -1;
            if (g->si == si) {
                gbm_vec_quo_mul(&S->M, &q, m, lg, g->sm);
                c2 = -gbm_vec_cmp(&S->M, &q, &tsig);
            }
            if (c2 == 0) { sing = 1; continue; }
            if (c2 > 0) continue;                       /* larger signature */
            if (best < 0 || g->len < S->G[best].len) best = k;
        }
        if (best < 0) {
            if (top && sing) S->st.singular++;
            if (n == cap) {
                cap *= 2;
                rm = flint_realloc(rm, (size_t)cap * sizeof(slong));
                rc = flint_realloc(rc, (size_t)cap * sizeof(ulong));
            }
            rm[n] = m; rc[n] = c; n++;
            top = 0;
            continue;
        }
        /* subtract c (m / lm g) g, past its leading term */
        const F5Elt* g = S->G + best;
        gbm_vec_quo(&S->M, &q, m, g->mon[0]);
        ulong nc = nmod_neg(c, S->mod);
        for (slong t = 1; t < g->len; t++) {
            slong mm = gbm_mul_vec(&S->M, g->mon[t], &q);
            F5_GROW(mm);
            S->coef[mm] = nmod_add(S->coef[mm], nmod_mul(nc, g->cf[t], S->mod), S->mod);
            if (!S->inh[mm]) { S->inh[mm] = 1; gbm_heap_push(&S->hp, &S->M, mm); }
        }
    }
    f5_drain(S);
    gbm_vec_clear(&tsig); gbm_vec_clear(&q);
    if (res == 0 && n > 0) {
        ulong inv = n_invmod(rc[0], S->mod.n);
        for (slong t = 0; t < n; t++) rc[t] = nmod_mul(rc[t], inv, S->mod);
        *rmon = rm; *rcf = rc; *rlen = n;
        return 1;
    }
    flint_free(rm); flint_free(rc);
    return res;
}

/* ------------------------------------------------------------------ */
/*  The matrix form (phase 2): one signature degree per matrix          */
/* ------------------------------------------------------------------ */

/* A row of the batch matrix: the multiple u * src of an element (src >= 0)
 * or of the input -1 - src, whose signature is sm e_si.  S-rows are the
 * S-pairs of the batch; the others are reducer rows. */
typedef struct {
    slong sm, si;           /* the signature */
    slong src;              /* G index, or -1 - input index */
    slong mult;             /* monomial id of u */
    slong* mon;             /* monomial ids of the terms */
    uint32_t* col;          /* their columns */
    slong len;
    slong cmax;
    int srow;
} F5Row;

/* The rows of one batch, and the arena their term arrays (mon, col) are
 * carved from: a batch holds up to millions of rows, all freed together at
 * its end, and two free() per row took 4.9 s for 1.6 million rows (mq18
 * mod 2) -- after the deadline, when a batch is abandoned, as much as on a
 * normal end. */
typedef struct { char** blk; slong nb, cb; size_t used, cap; } F5Arena;
typedef struct { F5Row* r; slong n, c; F5Arena A; } F5Rows;

/* n bytes from the arena, 8-byte aligned (slong and uint32_t arrays). */
static void* f5_arena_alloc(F5Arena* A, size_t n) {
    n = (n + 7) & ~(size_t)7;
    if (!A->nb || A->used + n > A->cap) {
        size_t cap = n > ((size_t)1 << 20) ? n : ((size_t)1 << 20);
        if (A->nb == A->cb) {
            A->cb = A->cb ? 2 * A->cb : 16;
            A->blk = flint_realloc(A->blk, (size_t)A->cb * sizeof(char*));
        }
        A->blk[A->nb++] = flint_malloc(cap);
        A->used = 0; A->cap = cap;
    }
    void* p = A->blk[A->nb - 1] + A->used;
    A->used += n;
    return p;
}

static void f5_arena_clear(F5Arena* A) {
    for (slong k = 0; k < A->nb; k++) flint_free(A->blk[k]);
    flint_free(A->blk);
    memset(A, 0, sizeof *A);
}

static F5Row* f5_rows_push(F5Rows* R) {
    if (R->n == R->c) {
        R->c = R->c ? 2 * R->c : 64;
        R->r = flint_realloc(R->r, (size_t)R->c * sizeof(F5Row));
    }
    F5Row* w = R->r + R->n++;
    memset(w, 0, sizeof *w);
    return w;
}

static void f5_row_terms(F5* S, slong src, const slong** mon, const ulong** cf, slong* len) {
    if (src >= 0) { *mon = S->G[src].mon; *cf = S->G[src].cf; *len = S->G[src].len; }
    else { slong i = -1 - src; *mon = S->in_mon[i]; *cf = S->in_cf[i]; *len = S->in_len[i]; }
}

/* The monomials of row w: u times its source's. */
static void f5_row_monomials(F5* S, F5Arena* A, F5Row* w) {
    const slong* mon; const ulong* cf; slong len;
    f5_row_terms(S, w->src, &mon, &cf, &len);
    w->len = len;
    w->mon = f5_arena_alloc(A, (size_t)len * sizeof(slong));
    if (w->mult == S->one) { memcpy(w->mon, mon, (size_t)len * sizeof(slong)); return; }
    slong key = w->src >= 0 ? 2 * w->src : 2 * (-1 - w->src) + 1;
    if (gbp_census()) gbm_census(&S->M, key, w->mult, len);
    /* row reuse: built before in this run (an earlier batch), read back */
    if (S->RC.on && gb_rows_get(&S->RC, key, w->mult, w->mon, len)) return;
    int ph = gbp_switch(GBP_SYM_PROD);
    GBP_COUNT(GBC_PRODUCTS, len);
    for (slong t = 0; t < len; t++) w->mon[t] = gbm_mul(&S->M, mon[t], w->mult);
    if (S->RC.on) gb_rows_put(&S->RC, key, w->mult, w->mon, len, S->M.n);
    gbp_switch(ph);
}

/* Rows by increasing signature (a merge sort: qsort has no context, and
 * this runs on the multimodular worker threads).  0 when the deadline passed
 * (a half of 2^16 rows or more polls it before merging: a batch of 10^6 rows
 * sorts for a second). */
static int f5_rows_sort(const F5* S, slong* a, slong n, slong* tmp, const F5Row* R) {
    if (n < 2) return 1;
    if (n < 16) {
        for (slong i = 1; i < n; i++) {
            slong x = a[i], j = i;
            while (j > 0 && f5_sig_cmp(S, R[a[j - 1]].sm, R[a[j - 1]].si, R[x].sm, R[x].si) > 0) {
                a[j] = a[j - 1]; j--;
            }
            a[j] = x;
        }
        return 1;
    }
    slong h = n / 2;
    if (!f5_rows_sort(S, a, h, tmp, R) || !f5_rows_sort(S, a + h, n - h, tmp, R)) return 0;
    if (n >= (WORD(1) << 17) && tc_deadline_passed()) return 0;
    slong i = 0, j = h, k = 0;
    while (i < h && j < n)
        tmp[k++] = f5_sig_cmp(S, R[a[i]].sm, R[a[i]].si, R[a[j]].sm, R[a[j]].si) <= 0 ? a[i++] : a[j++];
    while (i < h) tmp[k++] = a[i++];
    while (j < n) tmp[k++] = a[j++];
    memcpy(a, tmp, (size_t)n * sizeof(slong));
    return 1;
}

/* The columns, descending in the order: gbm_sort, in halves polling the
 * deadline (0 when it passed) once the halves reach 2^16 monomials. */
static int f5_cols_sort(const GbMons* M, slong* a, slong n, slong* tmp) {
    if (n < (WORD(1) << 17)) { gbm_sort(M, a, n, tmp); return 1; }
    slong h = n / 2;
    if (!f5_cols_sort(M, a, h, tmp) || !f5_cols_sort(M, a + h, n - h, tmp)) return 0;
    if (tc_deadline_passed()) return 0;
    slong i = 0, j = h, k = 0;
    while (i < h && j < n) tmp[k++] = gbm_cmp(M, a[i], a[j]) <= 0 ? a[i++] : a[j++];
    while (i < h) tmp[k++] = a[i++];
    while (j < n) tmp[k++] = a[j++];
    memcpy(a, tmp, (size_t)n * sizeof(slong));
    return 1;
}

/* A batch S-pair that survived the criteria: its signature and the element
 * (or input -1 - i) whose multiple it is. */
typedef struct { slong sm, si, src; } F5Sig;

/* One batch: the surviving S-pairs T[0..nt) (increasing signature, one
 * index, one signature degree) as the S-rows of one matrix.
 *
 *  - SYMBOLIC PREPROCESSING: every monomial m of a row gets the reducer row
 *    (m / lm g) g of SMALLEST signature over the elements g whose leading
 *    monomial divides m -- if that signature is below the batch's largest:
 *    no S-row could use it otherwise.  Its monomials join.
 *  - ELIMINATION, rows in increasing signature: a row is reduced only by the
 *    pivots registered before it, i.e. by rows of strictly smaller signature
 *    (rows of equal signature register together, after all of them): this is
 *    regular reduction.  A reducer row becomes the pivot of its leading
 *    column when that is free, unreduced (otherwise it is dropped: a smaller
 *    signature already leads there).  An S-row is reduced in full; zero is a
 *    syzygy signature, anything else a new element (a singular one included,
 *    as in f5_reduce).
 *  - The results are ADDED in increasing signature, exactly as the sequential
 *    loop would.  The rows of one index and signature degree cannot reduce
 *    each other by multiples (a multiple has a larger signature degree), so
 *    each result equals what the sequential loop computes -- unless adding an
 *    element creates an S-pair of SMALLER signature than a result not yet
 *    added (possible when a reduction dropped the degree): then the rest of
 *    the batch is discarded and its S-pairs queued again, to be redone after
 *    that pair.
 * Returns 1, 0 on the deadline; *unit when the unit ideal was reached;
 * *trouble when the batch was cut short or a row reduced to zero (the cases
 * the hybrid driver hands to F4). */
static int f5_batch(F5* S, const F5Sig* T, slong nt, int* unit, int* trouble) {
    int ph0 = gbp_switch(GBP_SYM_OTHER);
    F5Rows R = {0};
    int ok = 1;
    slong pcap = S->M.n + 1024;
    slong* pivot_of = flint_malloc((size_t)pcap * sizeof(slong));     /* -2 unseen, -1 none, else row */
    for (slong k = 0; k < pcap; k++) pivot_of[k] = -2;
    slong* todo = NULL; slong ntodo = 0, ctodo = 0;
    GbmVec e1, best, tmax;
    gbm_vec_init(&S->M, &e1); gbm_vec_init(&S->M, &best); gbm_vec_init(&S->M, &tmax);
#define F5_SEEN(id) do { \
        if ((id) >= pcap) { slong nc_ = 2 * pcap + (id); \
            pivot_of = flint_realloc(pivot_of, (size_t)nc_ * sizeof(slong)); \
            for (slong z_ = pcap; z_ < nc_; z_++) pivot_of[z_] = -2; \
            pcap = nc_; } \
        if (pivot_of[id] == -2) { pivot_of[id] = -1; \
            if (ntodo == ctodo) { ctodo = ctodo ? 2 * ctodo : 1024; \
                todo = flint_realloc(todo, (size_t)ctodo * sizeof(slong)); } \
            todo[ntodo++] = (id); } } while (0)
    /* the S-rows */
    slong tsi = T[0].si;
    gbm_vec_of(&S->M, &tmax, T[nt - 1].sm);
    for (slong k = 0; k < nt; k++) {
        F5Row* w = f5_rows_push(&R);
        w->sm = T[k].sm; w->si = T[k].si; w->src = T[k].src; w->srow = 1;
        slong ssm = T[k].src >= 0 ? S->G[T[k].src].sm : S->one;
        w->mult = gbm_div(&S->M, T[k].sm, ssm);
    }
    for (slong k = 0; k < R.n; k++) {
        if ((k & 255) == 255 && tc_deadline_passed()) { ok = 0; break; }
        f5_row_monomials(S, &R.A, R.r + k);
        for (slong t = 0; t < R.r[k].len; t++) F5_SEEN(R.r[k].mon[t]);
    }
    /* symbolic preprocessing */
    for (slong a = 0; ok && a < ntodo; a++) {
        if ((a & 31) == 31 && tc_deadline_passed()) { ok = 0; break; }
        slong m = todo[a];
        F5_GROW(m);
        gbp_switch(GBP_SYM_SEARCH);
        slong nd; const slong* dv = f5_divisors(S, m, &nd);
        slong bk = -1, bsi = 0;
        for (slong d = 0; d < nd; d++) {
            const F5Elt* g = S->G + dv[d];
            gbm_vec_quo_mul(&S->M, &e1, m, g->mon[0], g->sm);
            int better;
            if (bk < 0) better = 1;
            else if (g->si < tsi && bsi < tsi)
                /* both of a smaller index: either may reduce every row of
                 * the batch (position over term), so the shorter one */
                better = g->len < S->G[bk].len;
            else better = f5_sig_cmp_vec(S, &e1, g->si, &best, bsi) < 0;
            if (better) {
                bk = dv[d]; bsi = g->si;
                gbm_vec_copy(&S->M, &best, &e1);
            }
        }
        /* useless unless below the batch's largest signature */
        gbp_switch(GBP_SYM_OTHER);
        if (bk < 0 || f5_sig_cmp_vec(S, &best, bsi, &tmax, tsi) >= 0) continue;
        F5Row* w = f5_rows_push(&R);
        w->sm = gbm_vec_id(&S->M, &best); w->si = bsi; w->src = bk; w->srow = 0;
        w->mult = gbm_div(&S->M, m, S->G[bk].mon[0]);
        f5_row_monomials(S, &R.A, w);
        pivot_of[m] = R.n - 1;
        for (slong t = 1; t < w->len; t++) F5_SEEN(w->mon[t]);
    }
#undef F5_SEEN
    slong ncols = ntodo;
    slong* colof = NULL; ulong* acc = NULL; slong* order = NULL;
    GbMat X; memset(&X, 0, sizeof X);
    slong* res = NULL;              /* by S-row (batch order): -1 zero, else the pivot number of its result */
    if (!ok) goto out;
    gbp_switch(GBP_ASSEMBLY);
    {
        slong* tmp = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
        ok = f5_cols_sort(&S->M, todo, ncols, tmp);
        flint_free(tmp);
    }
    if (!ok || tc_deadline_passed()) { ok = 0; goto out; }
    colof = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong c = 0; c < ncols; c++) colof[todo[c]] = c;
    for (slong k = 0; k < R.n; k++) {
        if ((k & 1023) == 1023 && tc_deadline_passed()) { ok = 0; goto out; }
        F5Row* w = R.r + k;
        w->col = f5_arena_alloc(&R.A, (size_t)w->len * sizeof(uint32_t));
        slong cm = 0;
        for (slong t = 0; t < w->len; t++) {
            w->col[t] = (uint32_t)colof[w->mon[t]];
            if ((slong)w->col[t] > cm) cm = w->col[t];
        }
        w->cmax = cm;
    }
    /* the pivots: the reducer rows (borrowed arrays) and the reduced S-rows
     * (allocated here), by pivot number */
    gb_mat_set_mod(&X, S->mod, S->small);
    X.prow = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
    for (slong c = 0; c < ncols; c++) X.prow[c] = -1;
    slong cpv = R.n + 1, npv = 0;
    X.col = flint_calloc((size_t)cpv, sizeof(uint32_t*));
    X.cf32 = flint_calloc((size_t)cpv, sizeof(uint32_t*));
    X.cf = flint_calloc((size_t)cpv, sizeof(ulong*));
    X.len = flint_calloc((size_t)cpv, sizeof(slong));
    X.cmax = flint_calloc((size_t)cpv, sizeof(slong));
    char* own = flint_calloc((size_t)cpv, 1);
    slong* plead = flint_malloc((size_t)cpv * sizeof(slong));
    res = flint_malloc((size_t)nt * sizeof(slong));
    for (slong k = 0; k < nt; k++) res[k] = -1;
    order = flint_malloc((size_t)R.n * sizeof(slong));
    {
        slong* tmp = flint_malloc((size_t)R.n * sizeof(slong));
        for (slong k = 0; k < R.n; k++) order[k] = k;
        ok = f5_rows_sort(S, order, R.n, tmp, R.r);
        flint_free(tmp);
    }
    acc = flint_calloc((size_t)(2 * (ncols ? ncols : 1)), sizeof(ulong));
    if (gbp_on) {
        int64_t nz = 0;
        for (slong k = 0; k < R.n; k++) nz += R.r[k].len;
        GBP_COUNT(GBC_BATCHES, 1); GBP_COUNT(GBC_SROWS, nt); GBP_COUNT(GBC_RROWS, R.n - nt);
        GBP_COUNT(GBC_COLS, ncols); GBP_COUNT(GBC_NNZ, nz);
        if (ncols > gbp_cnt[GBC_MAXCOLS]) { gbp_cnt[GBC_MAXCOLS] = ncols; gbp_cnt[GBC_MAXROWS] = R.n; }
        if (gbp_verbose())
            fprintf(stderr, "  F5 batch: index %ld deg %lu, %ld S-rows + %ld reducer x %ld cols, %lld entries\n",
                    (long)T[0].si, (unsigned long)S->M.deg[T[0].sm], (long)nt, (long)(R.n - nt),
                    (long)ncols, (long long)nz);
    }
    gbp_switch(GBP_RED_SPARSE);
    for (slong a = 0; a < R.n && ok; ) {
        /* the group of rows of equal signature [a, b) */
        slong b = a + 1;
        while (b < R.n && R.r[order[b]].sm == R.r[order[a]].sm && R.r[order[b]].si == R.r[order[a]].si) b++;
        slong g0 = npv;
        for (slong q = a; q < b; q++) {
            if (tc_deadline_passed()) { ok = 0; break; }
            F5Row* w = R.r + order[q];
            if (!w->srow) {
                slong lead = w->col[0];
                if (X.prow[lead] >= 0) continue;         /* led there already */
                const F5Elt* g = S->G + w->src;
                X.col[npv] = w->col; X.cf32[npv] = g->cf32; X.cf[npv] = g->cf;
                X.len[npv] = w->len; X.cmax[npv] = w->cmax; plead[npv] = lead;
                npv++;
                continue;
            }
            const slong* mon; const ulong* cf; slong len;
            f5_row_terms(S, w->src, &mon, &cf, &len);
            slong first = ncols, last = -1;
            for (slong t = 0; t < len; t++) {
                slong c = w->col[t];
                if (X.small) acc[c] = cf[t]; else { acc[2 * c] = cf[t]; acc[2 * c + 1] = 0; }
                if (c < first) first = c;
                if (c > last) last = c;
            }
            slong nnz;
            slong lead = gb_mat_reduce(&X, acc, first, &last, &nnz);
            if (lead < 0) continue;                        /* a syzygy: res stays -1 */
            gb_mat_extract(&X, acc, first, lead, last, nnz, &X.cf[npv], &X.cf32[npv], &X.col[npv], &X.len[npv]);
            X.cmax[npv] = X.col[npv][X.len[npv] - 1];
            own[npv] = 1; plead[npv] = lead;
            /* which S-row: order[q] < nt are the S-rows, in batch order */
            res[order[q]] = npv;
            npv++;
        }
        /* register the group's pivots (the first to reach a column keeps it;
         * an S-row losing its column to one of equal signature is singular) */
        for (slong k = g0; k < npv; k++) {
            if (X.prow[plead[k]] < 0) X.prow[plead[k]] = k;
            else if (own[k]) S->st.singular++;
        }
        a = b;
    }
    gbp_switch(GBP_ADD);
    if (ok) {
        /* the results, in increasing signature (the S-rows are in batch
         * order, which is increasing) */
        for (slong k = 0; k < nt; k++) {
            if (tc_deadline_passed()) { ok = 0; break; }
            if (k > 0 && S->nq && f5_sig_cmp(S, S->Q[0].sm, S->Q[0].si, T[k].sm, T[k].si) < 0) {
                /* a new S-pair below T[k]: redo the rest after it */
                for (slong j = k; j < nt; j++) {
                    F5Pair q; q.sm = T[j].sm; q.si = T[j].si; q.gen = T[j].src >= 0 ? T[j].src : T[j].src;
                    f5_pair_push(S, q);
                }
                S->st.redone += nt - k;
                *trouble = 1;
                break;
            }
            if (res[k] < 0) { S->st.zero++; GBP_COUNT(GBC_ZERO, 1); *trouble = 1; f5_syz_add(S, T[k].sm, T[k].si); continue; }
            slong pk = res[k];
            slong len = X.len[pk];
            slong* mon = flint_malloc((size_t)len * sizeof(slong));
            for (slong t = 0; t < len; t++) mon[t] = todo[X.col[pk][t]];
            ulong* cf = X.cf[pk]; X.cf[pk] = NULL;
            flint_free(X.cf32[pk]); X.cf32[pk] = NULL;
            if (S->M.deg[mon[0]] == 0) *unit = 1;
            GBP_COUNT(GBC_NEW, 1);
            f5_add(S, len, mon, cf, T[k].sm, T[k].si);
            if (*unit) break;
        }
    }
    gbp_switch(GBP_CLEANUP);
    for (slong k = 0; k < npv; k++)
        if (own[k]) { flint_free(X.col[k]); flint_free(X.cf32[k]); flint_free(X.cf[k]); }
    flint_free(own); flint_free(plead);
out:
    gbp_switch(GBP_CLEANUP);
    f5_arena_clear(&R.A);
    flint_free(R.r);
    flint_free(pivot_of); flint_free(todo);
    gbm_vec_clear(&e1); gbm_vec_clear(&best); gbm_vec_clear(&tmax);
    flint_free(colof); flint_free(acc); flint_free(order); flint_free(res);
    flint_free(X.prow); flint_free(X.col); flint_free(X.cf32); flint_free(X.cf); flint_free(X.len); flint_free(X.cmax);
    gbp_switch(ph0);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  F5C: the finished indices, interreduced (phase 3)                   */
/* ------------------------------------------------------------------ */

/* Before the first S-pair of index bi: every element has a smaller index, so
 * it is only ever a reducer (any multiple has a signature below every one of
 * index bi) and a source of principal syzygies lm(g) e_bi -- for both, the
 * REDUCED Groebner basis of <f_1..f_bi-1> does the same job with fewer and
 * shorter elements (Eder and Perry's F5C).  The queue holds only the inputs'
 * pairs at that moment, so the elements can be renumbered.  They keep index
 * bi - 1 and signature 1 e_(bi-1): below everything still to come.  1, or 0
 * on the deadline. */
static int f5_interreduce_lower(F5* S, slong bi, const nmod_mpoly_ctx_t ctx) {
    if (S->ng < 2) return 1;
    slong nv = S->nv;
    nmod_mpoly_struct* B = flint_malloc((size_t)S->ng * sizeof(nmod_mpoly_struct));
    for (slong k = 0; k < S->ng; k++) {
        const F5Elt* g = S->G + k;
        nmod_mpoly_init(B + k, ctx);
        for (slong t = 0; t < g->len; t++)
            nmod_mpoly_push_term_ui_ui(B + k, g->cf[t], f5_ex(S, g->mon[t]), ctx);
    }
    nmod_mpoly_struct* R = NULL; slong nr = 0; int exp = 0;
    int ok = gb_f4_reduce_nmod(B, S->ng, ctx, &R, &nr, &exp);
    for (slong k = 0; k < S->ng; k++) nmod_mpoly_clear(B + k, ctx);
    flint_free(B);
    if (!ok) return 0;
    for (slong k = 0; k < S->ng; k++) {
        flint_free(S->G[k].mon); flint_free(S->G[k].cf); flint_free(S->G[k].cf32); flint_free(S->G[k].lx);
    }
    for (slong m = 0; m < S->ccap; m++) { S->dn[m] = 0; S->dscan[m] = 0; }
    S->ng = 0;
    ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
    for (slong k = 0; k < nr; k++) {
        const nmod_mpoly_struct* r = R + k;
        if (S->ng == S->cg) {
            S->cg = S->cg ? 2 * S->cg : 64;
            S->G = flint_realloc(S->G, (size_t)S->cg * sizeof(F5Elt));
            S->glm = flint_realloc(S->glm, (size_t)S->cg * sizeof(slong));
            S->glk = flint_realloc(S->glk, (size_t)S->cg * sizeof(ulong));
        }
        F5Elt* g = S->G + S->ng++;
        g->len = r->length;
        g->mon = flint_malloc((size_t)g->len * sizeof(slong));
        g->cf = flint_malloc((size_t)g->len * sizeof(ulong));
        g->cf32 = S->small ? flint_malloc((size_t)g->len * sizeof(uint32_t)) : NULL;
        for (slong t = 0; t < g->len; t++) {
            nmod_mpoly_get_term_exp_ui(ex, r, t, ctx);
            g->mon[t] = gbm_id(&S->M, ex);
            g->cf[t] = r->coeffs[t];
            if (g->cf32) g->cf32[t] = (uint32_t)r->coeffs[t];
        }
        g->sm = S->one; g->si = bi - 1;
        S->glm[S->ng - 1] = g->mon[0]; S->glk[S->ng - 1] = S->M.mask[g->mon[0]];
        f5_elt_unpack(&S->M, g);
        nmod_mpoly_clear(R + k, ctx);
    }
    flint_free(R); flint_free(ex);
    gb_rows_clear(&S->RC);              /* the elements were renumbered */
    S->st.interreduced++;
    return 1;
}

/* ------------------------------------------------------------------ */
/*  Driver                                                             */
/* ------------------------------------------------------------------ */

static void f5_clear(F5* S) {
    for (slong k = 0; k < S->ng; k++) {
        flint_free(S->G[k].mon); flint_free(S->G[k].cf); flint_free(S->G[k].cf32); flint_free(S->G[k].lx);
    }
    flint_free(S->G); flint_free(S->glm); flint_free(S->glk);
    for (slong i = 0; i < S->nidx; i++) {
        flint_free(S->H[i].m); flint_free(S->H[i].mk);
        flint_free(S->in_mon[i]); flint_free(S->in_cf[i]);
    }
    flint_free(S->H); flint_free(S->in_mon); flint_free(S->in_cf); flint_free(S->in_len);
    flint_free(S->Q);
    for (slong m = 0; m < S->ccap; m++) flint_free(S->dv[m]);
    flint_free(S->dv); flint_free(S->dn); flint_free(S->dc); flint_free(S->dscan);
    flint_free(S->coef); flint_free(S->inh); flint_free(S->hp.a);
    flint_free(S->e1); flint_free(S->e2); flint_free(S->e3); flint_free(S->e4);
    flint_free(S->ex); gbm_vec_clear(&S->qv);
    gb_rows_clear(&S->RC);
    gbm_clear(&S->M);
}

typedef struct { slong idx; ulong deg; } F5Order;
static int f5_order_cmp(const void* a, const void* b) {
    const F5Order* x = a; const F5Order* y = b;
    if (x->deg != y->deg) return x->deg < y->deg ? -1 : 1;
    return x->idx < y->idx ? -1 : (x->idx > y->idx);
}

/* The finished indices 0..bi-1 (a Groebner basis of <f_1..f_bi>) as the
 * seed of F4, with the inputs of index bi.. as its other generators: the
 * hybrid's hand-over (gb_f4_nmod_seeded). */
static int f5_handover(F5* S, slong bi, const nmod_mpoly_ctx_t ctx,
                       nmod_mpoly_struct** Gout, slong* ngout, int* expired) {
    int ph = gbp_switch(GBP_CONV);
    slong ns = 0;
    nmod_mpoly_struct* Gs = flint_malloc((size_t)(S->ng ? S->ng : 1) * sizeof(nmod_mpoly_struct));
    for (slong k = 0; k < S->ng; k++) {
        const F5Elt* g = S->G + k;
        if (g->si >= bi) continue;
        nmod_mpoly_init(Gs + ns, ctx);
        for (slong t = 0; t < g->len; t++)
            nmod_mpoly_push_term_ui_ui(Gs + ns, g->cf[t], f5_ex(S, g->mon[t]), ctx);
        ns++;
    }
    slong nf = 0;
    nmod_mpoly_struct* Fr = flint_malloc((size_t)(S->nidx ? S->nidx : 1) * sizeof(nmod_mpoly_struct));
    for (slong i = bi; i < S->nidx; i++) {
        nmod_mpoly_init(Fr + nf, ctx);
        for (slong t = 0; t < S->in_len[i]; t++)
            nmod_mpoly_push_term_ui_ui(Fr + nf, S->in_cf[i][t], f5_ex(S, S->in_mon[i][t]), ctx);
        nf++;
    }
    gbp_switch(ph);
    int ok = gb_f4_nmod_seeded(Gs, ns, Fr, nf, ctx, Gout, ngout, expired);
    gbp_switch(GBP_CONV);
    for (slong k = 0; k < ns; k++) nmod_mpoly_clear(Gs + k, ctx);
    for (slong k = 0; k < nf; k++) nmod_mpoly_clear(Fr + k, ctx);
    flint_free(Gs); flint_free(Fr);
    gbp_switch(ph);
    return ok;
}

static int f5_run(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                  nmod_mpoly_struct** Gout, slong* ngout, int* expired, GbF5Stats* st, int hybrid);

int gb_f5_nmod_stats(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                     nmod_mpoly_struct** Gout, slong* ngout, int* expired, GbF5Stats* st) {
    return f5_run(F, n, ctx, Gout, ngout, expired, st, 0);
}

/* The hybrid runs F5 only on a system that can be a regular sequence: at
 * most as many nonzero inputs as variables.  An OVERDETERMINED system goes
 * to F4 whole.  The position-over-term order finishes the basis of each
 * prefix f_1..f_i before it looks at f_(i+1), and a prefix is computed up to
 * its own degree of regularity -- for generic equations, the first degree
 * where the series (1-z^d_1)...(1-z^d_m)/(1-z)^n has a coefficient <= 0,
 * which falls as m grows past n.  The later equations of an overdetermined
 * system are what bring the degree down, so the prefixes' bases reach
 * degrees the whole system never needs, and the hand-over (f5_handover)
 * seeds F4 with exactly those bases, whose pairs F4 must then form at their
 * degree.  Boolean MQ mod 2 (2n random quadratics, then the n field
 * equations x^2 + x): mq20 handed over at index 5 with a seed of degree 7
 * and took 172 s, against 1.8 s for F4 on the inputs.  A regular sequence
 * has at most n elements, so nothing F5 is there for is given up. */
int gb_f5_nmod_hybrid(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** Gout, slong* ngout, int* expired, GbF5Stats* st) {
    slong m = 0;
    for (slong i = 0; i < n; i++) if (F[i].length) m++;
    if (m > ctx->minfo->nvars) {
        if (st) memset(st, 0, sizeof *st);
        return gb_f4_nmod(F, n, ctx, Gout, ngout, expired);
    }
    return f5_run(F, n, ctx, Gout, ngout, expired, st, 1);
}

static int f5_run(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                  nmod_mpoly_struct** Gout, slong* ngout, int* expired, GbF5Stats* st, int hybrid) {
    *expired = 0; *Gout = NULL; *ngout = 0;
    if (st) memset(st, 0, sizeof *st);
    slong nv = ctx->minfo->nvars;
    if (nv < 1) return 0;
    /* the exponents must fit (as F4: 2^20) */
    for (slong i = 0; i < n; i++) {
        if (!F[i].length) continue;
        if (!nmod_mpoly_degrees_fit_si(F + i, ctx)) return 0;
        slong* d = flint_malloc((size_t)nv * sizeof(slong));
        nmod_mpoly_degrees_si(d, F + i, ctx);
        int big = 0;
        for (slong v = 0; v < nv; v++) if (d[v] > (WORD(1) << 20)) big = 1;
        flint_free(d);
        if (big) return 0;
    }
    int ph = gbp_switch(GBP_CONV);
    if (gbp_census()) gbp_census_reset();
    F5 S; memset(&S, 0, sizeof S);
    gbm_init(&S.M, nv, (int)ctx->minfo->ord);
    S.mod = ctx->mod; S.nv = nv;
    S.small = ctx->mod.n < (UWORD(1) << 32);
    S.e1 = flint_malloc((size_t)nv * sizeof(ulong)); S.e2 = flint_malloc((size_t)nv * sizeof(ulong));
    S.e3 = flint_malloc((size_t)nv * sizeof(ulong)); S.e4 = flint_malloc((size_t)nv * sizeof(ulong));
    S.ex = flint_malloc((size_t)nv * sizeof(ulong));
    gbm_vec_init(&S.M, &S.qv);
    gb_rows_init(&S.RC);
    /* the nonzero inputs, by increasing degree: index i is the i-th */
    F5Order* ord = flint_malloc((size_t)(n ? n : 1) * sizeof(F5Order));
    slong m = 0;
    for (slong i = 0; i < n; i++)
        if (F[i].length) { ord[m].idx = i; ord[m].deg = (ulong)nmod_mpoly_total_degree_si(F + i, ctx); m++; }
    qsort(ord, (size_t)m, sizeof(F5Order), f5_order_cmp);
    S.nidx = m;
    S.H = flint_calloc((size_t)(m ? m : 1), sizeof(F5Syz));
    S.in_len = flint_malloc((size_t)(m ? m : 1) * sizeof(slong));
    S.in_mon = flint_malloc((size_t)(m ? m : 1) * sizeof(slong*));
    S.in_cf = flint_malloc((size_t)(m ? m : 1) * sizeof(ulong*));
    ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
    memset(ex, 0, (size_t)nv * sizeof(ulong));
    slong one = gbm_id(&S.M, ex);
    S.one = one;
    for (slong i = 0; i < m; i++) {
        const nmod_mpoly_struct* f = F + ord[i].idx;
        S.in_len[i] = f->length;
        S.in_mon[i] = flint_malloc((size_t)f->length * sizeof(slong));
        S.in_cf[i] = flint_malloc((size_t)f->length * sizeof(ulong));
        ulong inv = n_invmod(f->coeffs[0], ctx->mod.n);
        for (slong t = 0; t < f->length; t++) {
            nmod_mpoly_get_term_exp_ui(ex, f, t, ctx);
            S.in_mon[i][t] = gbm_id(&S.M, ex);
            S.in_cf[i][t] = nmod_mul(f->coeffs[t], inv, ctx->mod);
        }
        F5Pair q; q.sm = one; q.si = i; q.gen = -1 - i;
        f5_pair_push(&S, q);
    }
    flint_free(ord);
    gbp_switch(GBP_PAIRS);
    int ok = 1, unit = 0;
    /* a degree order: the matrix form, one batch per index and signature
     * degree (f5_batch); Lex orders signatures by a non-degree order, so it
     * keeps the sequential loop below */
    int matrix = ctx->minfo->ord != ORD_LEX && !getenv("MATHILDA_GB_F5_SEQ");
    if (hybrid && !matrix) {
        f5_clear(&S); flint_free(ex);
        gbp_switch(ph);
        return gb_f4_nmod(F, n, ctx, Gout, ngout, expired);
    }
    F5Sig* bat = NULL; slong cbat = 0;
    slong cur_index = 0, handover = -1;
    /* F5C (f5_interreduce_lower) is opt-in: measured, the reduced lower
     * basis is denser than the signature elements it replaces, and the longer
     * reducer rows cost more than the fewer elements save (katsura-9 mod p
     * 0.14 -> 0.21 s, eco-10 0.07 -> 0.09 s; cyclic-7 level) */
    int f5c = getenv("MATHILDA_GB_F5C") != NULL;
    while (matrix && S.nq && !unit) {
        if (tc_deadline_passed()) { ok = 0; break; }
        slong bi = S.Q[0].si;
        if (bi != cur_index) {                  /* a new index: F5C */
            cur_index = bi;
            if (f5c && !f5_interreduce_lower(&S, bi, ctx)) { ok = 0; break; }
        }
        ulong bd = S.M.deg[S.Q[0].sm];
        slong nb = 0;
        while (S.nq && S.Q[0].si == bi && S.M.deg[S.Q[0].sm] == bd) {
            if ((S.st.pairs & 255) == 255 && tc_deadline_passed()) { ok = 0; break; }
            F5Pair T = f5_pair_pop(&S);
            slong rew = f5_rewriter(&S, T.sm, T.si);
            int keep = T.gen < 0 || T.gen == rew;
            while (S.nq && S.Q[0].si == T.si && S.Q[0].sm == T.sm) {   /* one per signature */
                F5Pair U = f5_pair_pop(&S);
                if (U.gen < 0 || U.gen == rew) keep = 1;
            }
            S.st.pairs++;
            if (f5_syz_divides(&S, T.sm, T.si)) { S.st.syzygy++; continue; }
            if (!keep) { S.st.rewritten++; continue; }
            if (nb == cbat) {
                cbat = cbat ? 2 * cbat : 64;
                bat = flint_realloc(bat, (size_t)cbat * sizeof(F5Sig));
            }
            bat[nb].sm = T.sm; bat[nb].si = T.si; bat[nb].src = rew >= 0 ? rew : -1 - T.si;
            nb++;
        }
        if (!ok) break;
        if (!nb) continue;
        S.st.matrices++;
        int trouble = 0;
        if (!f5_batch(&S, bat, nb, &unit, &trouble)) { ok = 0; break; }
        if (hybrid && trouble && !unit) { handover = bi; break; }
    }
    flint_free(bat);
    if (handover >= 0) {
        /* the hybrid: at index `handover` a row reduced to zero or a batch
         * was cut short -- no regular sequence there, and there F5's
         * matrices lose to F4's; F4 continues from the finished indices */
        flint_free(ex);
        gb_rows_clear(&S.RC);               /* F4 keeps its own */
        S.st.handover = handover + 1;
        if (st) *st = S.st;
        int r = f5_handover(&S, handover, ctx, Gout, ngout, expired);
        if (gbp_on) gbm_profile(&S.M);
        f5_clear(&S);
        gbp_switch(ph);
        if (r) f5_hits++;
        return r;
    }
    while (ok && S.nq && !unit) {
        if (tc_deadline_passed()) { ok = 0; break; }
        F5Pair T = f5_pair_pop(&S);
        slong rew = f5_rewriter(&S, T.sm, T.si);
        int keep = T.gen < 0 || T.gen == rew;
        while (S.nq && S.Q[0].si == T.si && S.Q[0].sm == T.sm) {   /* one per signature */
            F5Pair U = f5_pair_pop(&S);
            if (U.gen < 0 || U.gen == rew) keep = 1;
        }
        S.st.pairs++;
        if (f5_syz_divides(&S, T.sm, T.si)) { S.st.syzygy++; continue; }
        if (!keep) { S.st.rewritten++; continue; }
        slong *rmon = NULL; ulong* rcf = NULL; slong rlen = 0;
        int r;
        if (rew >= 0) {
            const F5Elt* g = S.G + rew;
            GbmVec u; gbm_vec_init(&S.M, &u);
            gbm_vec_quo(&S.M, &u, T.sm, g->sm);
            /* the element's arrays may move when S.G grows: none is added
             * during the reduction, so g stays valid */
            r = f5_reduce(&S, &u, g->mon, g->cf, g->len, T.sm, T.si, &rmon, &rcf, &rlen);
            gbm_vec_clear(&u);
        } else {
            r = f5_reduce(&S, NULL, S.in_mon[T.si], S.in_cf[T.si], S.in_len[T.si],
                          T.sm, T.si, &rmon, &rcf, &rlen);
        }
        if (r == -2) { ok = 0; break; }
        if (r == 0) { S.st.zero++; f5_syz_add(&S, T.sm, T.si); continue; }
        if (S.M.deg[rmon[0]] == 0) unit = 1;
        f5_add(&S, rlen, rmon, rcf, T.sm, T.si);
    }
    flint_free(ex);
    if (st) *st = S.st;
    if (gbp_on) gbm_profile(&S.M);
    if (ok) {
        /* the Groebner basis, as nmod_mpoly, to its reduced form */
        /* the elements, in F5's own monomial table, handed to the final
         * interreduction as they are (gb_f4_reduce_table takes the table
         * and the term arrays) */
        gbp_switch(GBP_FINISH);
        slong ng = 0;
        slong* blen = flint_malloc((size_t)(S.ng ? S.ng : 1) * sizeof(slong));
        slong** bmon = flint_malloc((size_t)(S.ng ? S.ng : 1) * sizeof(slong*));
        ulong** bcf = flint_malloc((size_t)(S.ng ? S.ng : 1) * sizeof(ulong*));
        for (slong k = 0; k < S.ng; k++) {
            F5Elt* g = S.G + k;
            if (unit && S.M.deg[g->mon[0]] != 0) continue;
            blen[ng] = g->len; bmon[ng] = g->mon; bcf[ng] = g->cf; ng++;
            g->mon = NULL; g->cf = NULL;
        }
        int exp2 = 0;
        ok = gb_f4_reduce_table(&S.M, ng, blen, bmon, bcf, ctx, Gout, ngout, &exp2);
        flint_free(blen); flint_free(bmon); flint_free(bcf);
        f5_clear(&S);
        gbp_switch(ph);
        if (!ok) { *expired = 1; return 0; }
        f5_hits++;
        return 1;
    }
    f5_clear(&S);
    gbp_switch(ph);
    *expired = 1;
    return 0;
}

int gb_f5_nmod(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
               nmod_mpoly_struct** G, slong* ng, int* expired) {
    return gb_f5_nmod_stats(F, n, ctx, G, ng, expired, NULL);
}

#else  /* !USE_FLINT */

static int f5_depth_stub = 0;
int* gb_f5_counter(void) { return &f5_depth_stub; }
long gb_f5_hits(void) { return 0; }

#endif /* USE_FLINT */
