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
 * reduction steps; on expiry everything is freed and *expired returned.  No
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
    slong sm, si;                       /* the signature sm e_si */
} F5Elt;

/* An S-pair: its signature and the element it multiplies (gen >= 0), or the
 * input -1 - gen itself (the signature e_i). */
typedef struct { slong sm, si, gen; } F5Pair;

/* The known syzygy signatures of one index: monomial ids, minimal. */
typedef struct { slong* m; slong n, c; } F5Syz;

typedef struct {
    GbMons M;
    nmod_t mod;
    slong nv;
    F5Elt* G; slong ng, cg;             /* the signature basis, increasing signature */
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
    GbF5Stats st;
    slong one;                          /* the id of the monomial 1 */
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

static const ulong* f5_ex(const F5* S, slong id) { return S->M.ex + id * S->nv; }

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

static int f5_syz_divides(const F5* S, slong sm, slong si) {
    const F5Syz* h = S->H + si;
    for (slong k = 0; k < h->n; k++)
        if (gbm_divides(&S->M, h->m[k], sm)) return 1;
    return 0;
}

/* The same on a raw exponent vector (no table lookup): the S-pair
 * candidates are tested before they are interned -- most of them die here,
 * and interning them all filled the table with monomials never used again
 * (reimer-6: 1.8 million candidates for 4800 pairs kept). */
static int f5_syz_divides_raw(const F5* S, const ulong* e, slong si) {
    const F5Syz* h = S->H + si;
    slong nv = S->nv;
    ulong em = gbm_mask(&S->M, e);
    for (slong k = 0; k < h->n; k++) {
        slong id = h->m[k];
        if (S->M.mask[id] & ~em) continue;
        const ulong* eh = S->M.ex + id * nv;
        slong v = 0;
        while (v < nv && eh[v] <= e[v]) v++;
        if (v == nv) return 1;
    }
    return 0;
}

/* Record the syzygy signature sm e_si, keeping the set minimal. */
static void f5_syz_add(F5* S, slong sm, slong si) {
    if (f5_syz_divides(S, sm, si)) return;
    F5Syz* h = S->H + si;
    slong w = 0;
    for (slong k = 0; k < h->n; k++)
        if (!gbm_divides(&S->M, sm, h->m[k])) h->m[w++] = h->m[k];
    h->n = w;
    if (h->n == h->c) {
        h->c = h->c ? 2 * h->c : 16;
        h->m = flint_realloc(h->m, (size_t)h->c * sizeof(slong));
    }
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
    if (S->ng == S->cg) {
        S->cg = S->cg ? 2 * S->cg : 64;
        S->G = flint_realloc(S->G, (size_t)S->cg * sizeof(F5Elt));
    }
    slong k = S->ng++;
    F5Elt* b = S->G + k;
    b->len = len; b->mon = mon; b->cf = cf; b->sm = sm; b->si = si;
    S->st.elements++;
    slong nv = S->nv;
    ulong *l = S->e1, *sa = S->e2, *sb = S->e3, *lb = S->e4;
    memcpy(lb, f5_ex(S, mon[0]), (size_t)nv * sizeof(ulong));
    for (slong j = 0; j < k; j++) {
        const F5Elt* a = S->G + j;
        const ulong* la = f5_ex(S, a->mon[0]);
        const ulong* ma = f5_ex(S, a->sm);
        const ulong* mb = f5_ex(S, sm);
        /* the principal syzygy lm(a) e_si, a of a smaller index: the F5
         * criterion.  Only when the first element of index si (signature
         * e_si) arrives -- a later one's would be a multiple.  The other
         * Koszul syzygies (GVW's, lm(a) sig(b) - lm(b) sig(a) of one index)
         * are sound too, but recording them costs a scan of the syzygy list
         * per PAIR of elements: reimer-6 spent 13.8 s there (F4: 0.13 s) */
        int c;
        if (sm == S->one && a->si < si) {
            for (slong v = 0; v < nv; v++) sb[v] = la[v];
            f5_syz_add(S, gbm_id(&S->M, sb), si);
        }
        /* the S-pair: the multiples of a and b reaching lcm(lm a, lm b) */
        la = f5_ex(S, a->mon[0]); ma = f5_ex(S, a->sm); mb = f5_ex(S, sm);
        for (slong v = 0; v < nv; v++) {
            l[v] = la[v] > lb[v] ? la[v] : lb[v];
            sa[v] = l[v] - la[v] + ma[v];
            sb[v] = l[v] - lb[v] + mb[v];
        }
        c = f5_sig_cmp_raw(S, sa, a->si, sb, si);
        if (c == 0) continue;                       /* singular pair */
        const ulong* qe = c > 0 ? sa : sb;
        slong qi = c > 0 ? a->si : si;
        if (f5_syz_divides_raw(S, qe, qi)) { S->st.syzygy++; continue; }
        F5Pair q;
        q.sm = gbm_id(&S->M, qe); q.si = qi; q.gen = c > 0 ? j : k;
        f5_pair_push(S, q);
    }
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
        for (slong k = S->dscan[m]; k < S->ng; k++) {
            slong lg = S->G[k].mon[0];
            if (S->M.mask[lg] & ~mmask) continue;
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
static int f5_reduce(F5* S, const ulong* mult, const slong* mon, const ulong* cf, slong len,
                     slong sm, slong si, slong** rmon, ulong** rcf, slong* rlen) {
    slong nv = S->nv;
    ulong* u = flint_malloc((size_t)nv * sizeof(ulong));
    ulong* tmp = flint_malloc((size_t)nv * sizeof(ulong));
    ulong* tsig = flint_malloc((size_t)nv * sizeof(ulong));
    ulong* q = flint_malloc((size_t)nv * sizeof(ulong));
    if (mult) memcpy(u, mult, (size_t)nv * sizeof(ulong));
    memcpy(tsig, f5_ex(S, sm), (size_t)nv * sizeof(ulong));   /* the table may move */
    for (slong t = 0; t < len; t++) {
        slong m = mult ? gbm_mul(&S->M, mon[t], u, tmp) : mon[t];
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
        const ulong* em = f5_ex(S, m);
        for (slong d = 0; d < ndv; d++) {
            slong k = dvs[d];
            const F5Elt* g = S->G + k;
            slong lg = g->mon[0];
            if (best >= 0 && g->len >= S->G[best].len) continue;
            int c2 = -1;
            if (g->si == si) {
                const ulong* el = f5_ex(S, lg); const ulong* es = f5_ex(S, g->sm);
                for (slong v = 0; v < nv; v++) q[v] = em[v] - el[v] + es[v];
                c2 = f5_raw_cmp(&S->M, q, tsig);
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
        const ulong* el = f5_ex(S, g->mon[0]);
        for (slong v = 0; v < nv; v++) q[v] = em[v] - el[v];
        ulong nc = nmod_neg(c, S->mod);
        for (slong t = 1; t < g->len; t++) {
            slong mm = gbm_mul(&S->M, g->mon[t], q, tmp);
            F5_GROW(mm);
            S->coef[mm] = nmod_add(S->coef[mm], nmod_mul(nc, g->cf[t], S->mod), S->mod);
            if (!S->inh[mm]) { S->inh[mm] = 1; gbm_heap_push(&S->hp, &S->M, mm); }
        }
    }
    f5_drain(S);
    flint_free(u); flint_free(tmp); flint_free(tsig); flint_free(q);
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
/*  Driver                                                             */
/* ------------------------------------------------------------------ */

static void f5_clear(F5* S) {
    for (slong k = 0; k < S->ng; k++) { flint_free(S->G[k].mon); flint_free(S->G[k].cf); }
    flint_free(S->G);
    for (slong i = 0; i < S->nidx; i++) {
        flint_free(S->H[i].m);
        flint_free(S->in_mon[i]); flint_free(S->in_cf[i]);
    }
    flint_free(S->H); flint_free(S->in_mon); flint_free(S->in_cf); flint_free(S->in_len);
    flint_free(S->Q);
    for (slong m = 0; m < S->ccap; m++) flint_free(S->dv[m]);
    flint_free(S->dv); flint_free(S->dn); flint_free(S->dc); flint_free(S->dscan);
    flint_free(S->coef); flint_free(S->inh); flint_free(S->hp.a);
    flint_free(S->e1); flint_free(S->e2); flint_free(S->e3); flint_free(S->e4);
    gbm_clear(&S->M);
}

typedef struct { slong idx; ulong deg; } F5Order;
static int f5_order_cmp(const void* a, const void* b) {
    const F5Order* x = a; const F5Order* y = b;
    if (x->deg != y->deg) return x->deg < y->deg ? -1 : 1;
    return x->idx < y->idx ? -1 : (x->idx > y->idx);
}

int gb_f5_nmod_stats(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                     nmod_mpoly_struct** Gout, slong* ngout, int* expired, GbF5Stats* st) {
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
    F5 S; memset(&S, 0, sizeof S);
    gbm_init(&S.M, nv, (int)ctx->minfo->ord);
    S.mod = ctx->mod; S.nv = nv;
    S.e1 = flint_malloc((size_t)nv * sizeof(ulong)); S.e2 = flint_malloc((size_t)nv * sizeof(ulong));
    S.e3 = flint_malloc((size_t)nv * sizeof(ulong)); S.e4 = flint_malloc((size_t)nv * sizeof(ulong));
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
    int ok = 1, unit = 0;
    while (S.nq && !unit) {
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
            const ulong* et = f5_ex(&S, T.sm); const ulong* eg = f5_ex(&S, g->sm);
            for (slong v = 0; v < nv; v++) ex[v] = et[v] - eg[v];
            /* the element's arrays may move when S.G grows: none is added
             * during the reduction, so g stays valid */
            r = f5_reduce(&S, ex, g->mon, g->cf, g->len, T.sm, T.si, &rmon, &rcf, &rlen);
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
    if (ok) {
        /* the Groebner basis, as nmod_mpoly, to its reduced form */
        slong ng = 0;
        nmod_mpoly_struct* B = flint_malloc((size_t)(S.ng ? S.ng : 1) * sizeof(nmod_mpoly_struct));
        for (slong k = 0; k < S.ng; k++) {
            const F5Elt* g = S.G + k;
            if (unit && S.M.deg[g->mon[0]] != 0) continue;
            nmod_mpoly_struct* b = B + ng++;
            nmod_mpoly_init(b, ctx);
            for (slong t = 0; t < g->len; t++)
                nmod_mpoly_push_term_ui_ui(b, g->cf[t], f5_ex(&S, g->mon[t]), ctx);
        }
        f5_clear(&S);
        int exp2 = 0;
        ok = gb_f4_reduce_nmod(B, ng, ctx, Gout, ngout, &exp2);
        for (slong k = 0; k < ng; k++) nmod_mpoly_clear(B + k, ctx);
        flint_free(B);
        if (!ok) { *expired = 1; return 0; }
        f5_hits++;
        return 1;
    }
    f5_clear(&S);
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
