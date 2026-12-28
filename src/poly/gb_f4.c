/*
 * gb_f4.c -- Faugere's F4 over GF(p), word-size p.
 *
 * Buchberger reduces one S-polynomial at a time by heap division; F4 reduces
 * all the S-polynomials of one degree together, as the rows of one matrix,
 * by linear algebra over GF(p).  The steps, per round:
 *
 *  1. SELECTION (normal strategy): every pair of the smallest degree --
 *     deg lcm in a degree order, the sugar degree in Lex.  Pairs are kept by
 *     the Gebauer-Moeller criteria (chain criterion and product criterion on
 *     the new pairs, criterion B on the old ones), as gb_flint.c does.
 *  2. SYMBOLIC PREPROCESSING: the two halves m_i f_i, m_j f_j of each pair
 *     are rows; then, until closure, every monomial of a row that some
 *     leading monomial divides gets a REDUCER row u g (the shortest such g;
 *     every element ever added may reduce, as in gb_flint.c).  A row's
 *     coefficients are its polynomial's: rows share them, only the column
 *     indices are built.
 *  3. The MATRIX: columns are the monomials in decreasing order; the reducer
 *     rows are the pivot rows (distinct leading columns, monic).  Each
 *     S-row is loaded into a dense accumulator and reduced, column by column
 *     from the left, by the pivot rows -- and by the S-rows reduced before it,
 *     which become pivots themselves (the GBLA structure: the known-pivot
 *     block first, then the echelon form of what is left).  The products are
 *     accumulated lazily in two words per column (unsigned 128-bit sums of
 *     products below p^2) and reduced when the column is reached, or when
 *     the sum nears 2^128 -- about one reduction per entry, not one per
 *     product.
 *  4. Every nonzero reduced S-row has a leading monomial no basis element
 *     divides: it is a new basis element (the pairs updated).
 *
 * The output is the reduced basis: the minimal one, each element's tail
 * replaced by its normal form, all of them in one matrix (f4_interreduce;
 * F5 ends here too, through gb_f4_reduce_nmod).
 *
 * Threads (v0.6973): the S-rows of a round are first reduced by the known
 * pivots alone, each independently, on the mp_parallel_for pool (above a work
 * threshold; serial inside another region, so the multimodular driver's
 * per-prime workers do not multiply); their remainders, the D rows, are then
 * echelonised serially in their order.  The new elements and their order are
 * those of the sequential elimination, whatever the number of threads.
 * The D rows go through a dense kernel (f4_dense_d, gb_dense.c: AVX2 when
 * the CPU has it) when p < 2^31 and they fit, with the same arithmetic.
 *
 * TimeConstrained: tc_deadline_passed is polled every round and every 256
 * rows (every 64 on the workers); on expiry everything is freed and
 * *expired returned.
 */
#include "gb_f4.h"

#ifdef USE_FLINT

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/mpoly.h>

#include "core.h"           /* tc_deadline_passed */
#include "gb_mons.h"        /* the monomial table (shared with gb_f5.c) */
#include "gb_f4_internal.h" /* the matrix kernel (shared with gb_f5.c) */
#include "mp_parallel.h"     /* mp_parallel_for: phase 1 of a round on worker threads */
#include "gb_dense.h"        /* gb_dense_axpy: the D block's dense update (AVX2 or scalar) */
#include "gb_prof.h"         /* MATHILDA_GB_PROFILE: the phase switches */
#include "gb_gf2.h"          /* G3.6: p = 2 on bit rows, the boolean engine */

static int f4_on = -1;
int gb_f4_enable(int on) {
    int was = f4_on < 0 ? 1 : f4_on;
    f4_on = on;
    return was;
}
/* GroebnerBasis[..., Method -> "Buchberger"]: > 0 while a call runs that must
 * not use F4.  A nesting counter (not a flag) registered with the
 * TimeConstrained unwind registry, so a timeout restores it. */
static int f4_off_depth = 0;
int* gb_f4_off_counter(void) { return &f4_off_depth; }
/* Bases F4 has produced: Method -> "F4" compares it across a call. */
static long f4_hits = 0;
long gb_f4_hits(void) { return f4_hits; }
/* Rounds whose S-rows ran on more than one thread (tests).  Only an
 * outermost region runs threads (a round on a multimodular worker stays
 * serial), so only that thread ever increments it. */
static long f4_par_rounds = 0;
long gb_f4_parallel_rounds(void) { return f4_par_rounds; }
static int f4_enabled(void) {
    if (f4_on < 0) {
        const char* e = getenv("MATHILDA_GB_F4");
        f4_on = !(e && strcmp(e, "off") == 0);
    }
    return f4_on && f4_off_depth == 0;
}
int gb_f4_active(void) { return f4_enabled(); }


/* ------------------------------------------------------------------ */
/*  The basis and the pairs                                            */
/* ------------------------------------------------------------------ */

/* monic, descending; cf32: the coefficients as 32-bit words when p < 2^32
 * (the matrix rows read them: half the memory traffic), else NULL */
typedef struct { slong len; slong* mon; ulong* cf; uint32_t* cf32; } F4Poly;

typedef struct { slong i, j, lcm; ulong deg; } F4Pair;

/* Above this many variables the pair update runs on the leading monomials'
 * supports (f4_update_sparse). */
#define GB_F4_SPARSE_NV 24

/* ------------------------------------------------------------------ */
/*  The trace (gb_f4_nmod_learn / gb_f4_nmod_replay)                   */
/* ------------------------------------------------------------------ */

/* One round of a learned run.  Elements are numbered as in the run: the
 * nonzero inputs first, then the new elements in the order they were added.
 * An element's coefficients at a replay are aligned with its LEARNED support
 * (emon), a coefficient that vanishes at the replay prime stored as 0, so a
 * row u g is the learned column of each of g's learned terms. */
typedef struct {
    slong ncols;
    slong npiv;  slong* ppoly; uint32_t** pcol; slong* pcmax;   /* the reducer rows */
    slong nkeep; slong* kpoly; uint32_t** kcol; uint32_t* klead; /* the S-rows that did not
                                                                 * reduce to zero, the column
                                                                 * each led in */
    uint32_t** ncol; slong* nlen;   /* kept row i's new element: its columns (ascending) after
                                     * the round's reduced echelon form */
} F4TRound;

struct GbF4Trace {
    slong nv; int ord; slong nF;    /* the context shape and input count it was learned for */
    slong nin; slong* in_idx;       /* element j < nin is input in_idx[j] */
    slong nel, cel; slong** emon; slong* elen;   /* each element's support when added (ids) */
    slong nr, cr; F4TRound* R;
    slong nmons; ulong* ex;         /* the learned monomial table's exponents */
    /* the result: output position a is element sel[a], its reduced support
     * omon[a] (descending); its interreduction, nstep[a] steps: the term at
     * monomial sm[a][s] cancelled by output position sb[a][s] < a, the
     * monomials of that multiple's tail in sp[a] (consecutively) */
    slong nsel; slong* sel; slong** omon; slong* olen;
    slong* nstep; slong** sm; slong** sb; slong** sp;
    /* the output elements' exponents packed as FLINT packs them (obits[a]
     * bits a field, as nmod_mpoly_push_term would choose): a replay copies
     * them instead of packing every term again */
    flint_bitcnt_t* obits; ulong** oexp;
    size_t bytes, cap; int dead;
};

static void* tr_dup(const void* a, size_t n) {
    void* b = flint_malloc(n ? n : 1);
    if (n) memcpy(b, a, n);
    return b;
}

/* Charge n bytes to the trace; past its cap it is given up (the run itself
 * goes on, unrecorded). */
static int tr_charge(GbF4Trace* T, size_t n) {
    if (T->dead) return 0;
    T->bytes += n;
    if (T->bytes > T->cap) T->dead = 1;
    return !T->dead;
}

static void tr_round_clear(F4TRound* R) {
    for (slong k = 0; k < R->npiv; k++) flint_free(R->pcol[k]);
    for (slong k = 0; k < R->nkeep; k++) { flint_free(R->kcol[k]); flint_free(R->ncol[k]); }
    flint_free(R->ppoly); flint_free(R->pcol); flint_free(R->pcmax);
    flint_free(R->kpoly); flint_free(R->kcol); flint_free(R->klead);
    flint_free(R->ncol); flint_free(R->nlen);
}

void gb_f4_trace_free(GbF4Trace* T) {
    if (!T) return;
    flint_free(T->in_idx);
    for (slong k = 0; k < T->nel; k++) flint_free(T->emon[k]);
    flint_free(T->emon); flint_free(T->elen);
    for (slong r = 0; r < T->nr; r++) tr_round_clear(T->R + r);
    flint_free(T->R);
    flint_free(T->ex);
    for (slong a = 0; a < T->nsel; a++) {
        flint_free(T->omon[a]); flint_free(T->sm[a]); flint_free(T->sb[a]); flint_free(T->sp[a]);
        if (T->oexp) flint_free(T->oexp[a]);
    }
    flint_free(T->oexp); flint_free(T->obits);
    flint_free(T->sel); flint_free(T->omon); flint_free(T->olen);
    flint_free(T->nstep); flint_free(T->sm); flint_free(T->sb); flint_free(T->sp);
    flint_free(T);
}

size_t gb_f4_trace_bytes(const GbF4Trace* T) { return T ? T->bytes : 0; }

/* Record element h's support (f4_add). */
static void tr_element(GbF4Trace* T, const slong* mon, slong len) {
    if (T->dead) return;
    if (T->nel == T->cel) {
        T->cel = T->cel ? 2 * T->cel : 64;
        T->emon = flint_realloc(T->emon, (size_t)T->cel * sizeof(slong*));
        T->elen = flint_realloc(T->elen, (size_t)T->cel * sizeof(slong));
    }
    T->emon[T->nel] = tr_dup(mon, (size_t)len * sizeof(slong));
    T->elen[T->nel++] = len;
    tr_charge(T, (size_t)len * sizeof(slong));
}

typedef struct {
    GbMons M;
    nmod_t mod;
    F4Poly* B; slong nb, cb;
    ulong* sugar;
    char* active;           /* in the minimal set the pairs are formed from */
    F4Pair* P; slong np, cp;
    ulong* PM;              /* by pair (with P): its lcm's divisibility mask, read
                             * contiguously by criterion B, which scans every pair
                             * for every new element (brent-232: 17 million) */
    ulong* tmp;             /* nv scratch */
    /* the reducer of each monomial id: rbest[m] the shortest element whose
     * leading monomial divides m among B[0..rscan[m]) (-1: none).  Elements
     * are never removed and never change during the run, so a later lookup
     * only scans the elements added since (f4_reducer) */
    slong* rbest; slong* rscan; slong rcap;
    ulong* lmask;           /* by element: the divisibility mask of its leading monomial */
    ulong* lx; slong lxn, lxc;  /* by element: its leading monomial unpacked (nv words),
                                 * rows 0..lxn filled (f4_lx_fill), room for lxc */
    uint32_t* sp; slong* spo; slong* spn; slong spc;  /* by element (room for lxc): the
                             * variables of its leading monomial, sp[spo[k] ..
                             * spo[k] + spn[k]) (f4_lx_fill; read by f4_update_sparse) */
    slong sparse_nv;        /* f4_update_sparse above this many variables
                             * (GB_F4_SPARSE_NV; MATHILDA_GB_SPARSE_UPDATE_NV) */
    char* divr;             /* by element (room for lxc): its leading monomial properly
                             * divides that of an element added after it while it was
                             * active (f4_update; never cleared: an over-estimate) */
    int small;              /* p < 2^32: one-word matrix arithmetic, 32-bit coefficients */
    ulong trace;            /* a hash of every element added, in order (gb_f4_nmod_traced) */
    GbF4Trace* T;           /* the run being learned (gb_f4_nmod_learn), else NULL */
    GbRowCache RC;          /* row reuse (G3.2): the rows' monomials by (element, multiplier) */
} F4;

static void f4_poly_clear(F4Poly* f) { flint_free(f->mon); flint_free(f->cf); flint_free(f->cf32); }

static ulong f4_pair_deg(const F4* S, slong i, slong j, slong l) {
    if (S->M.ord != ORD_LEX) return S->M.deg[l];
    /* sugar */
    ulong dl = S->M.deg[l];
    ulong si = S->sugar[i] + dl - S->M.deg[S->B[i].mon[0]];
    ulong sj = S->sugar[j] + dl - S->M.deg[S->B[j].mon[0]];
    return si > sj ? si : sj;
}

static int f4_coprime(const F4* S, slong a, slong b) { return gbm_coprime(&S->M, a, b); }

/* 1 when lcm(a, b) is the monomial l, compared on the exponents (criterion B
 * asks this of every old pair: interning each lcm filled the table). */
static int f4_lcm_is(const F4* S, slong a, slong b, slong l) { return gbm_lcm_is(&S->M, a, b, l); }

/* Register the new element h (Gebauer-Moeller).  The lcm of each candidate
 * pair (g, h) is kept as an exponent vector with its degree and mask until
 * the criteria have run: only the pairs that survive are interned (interning
 * every candidate filled the table with monomials never used again).
 *
 * The cost is in the candidates, one per active element and new element
 * (sat-pret60-25 mod p: 686,000 candidates over 1,498 elements of 60
 * variables, and 89 % of the call in this function), so each is made from
 * the elements' unpacked leading monomials (S->lx, unpacked once per
 * element), its mask is the OR of the two leading monomials' masks (the
 * divisibility mask is unary per variable, so the mask of a max is the OR of
 * the masks), and its hash is computed only when it survives.  The chain
 * criterion tests each candidate only against the survivors so far (a dead
 * divisor has a surviving divisor of its own), and lcm(b, t) | lcm(a, t) is
 * tested as lm(b) | lcm(a, t), t dividing both. */
typedef struct { slong g; ulong deg, mask; slong at; } F4Cand;
static int f4_cand_cmp(const void* x, const void* y) {
    const F4Cand* a = x; const F4Cand* b = y;
    if (a->deg != b->deg) return a->deg < b->deg ? -1 : 1;
    return a->g < b->g ? -1 : (a->g > b->g);
}

/* S->lx rows for every element (the leading monomials never change while
 * pairs are formed): filled up to S->nb. */
static void f4_lx_fill(F4* S) {
    slong nv = S->M.nv ? S->M.nv : 1;
    if (S->lxn >= S->nb) return;
    if (S->lxc < S->nb) {
        S->lxc = S->nb > 2 * S->lxc ? S->nb : 2 * S->lxc;
        S->lx = flint_realloc(S->lx, (size_t)S->lxc * (size_t)nv * sizeof(ulong));
        S->divr = flint_realloc(S->divr, (size_t)S->lxc);
        S->spo = flint_realloc(S->spo, (size_t)S->lxc * sizeof(slong));
        S->spn = flint_realloc(S->spn, (size_t)S->lxc * sizeof(slong));
    }
    for (slong k = S->lxn; k < S->nb; k++) {
        ulong* e = S->lx + k * nv;
        gbm_exp(&S->M, S->B[k].mon[0], e);
        S->divr[k] = 0;
        slong used = k ? S->spo[k - 1] + S->spn[k - 1] : 0, c = 0;
        for (slong v = 0; v < S->M.nv; v++) c += e[v] != 0;
        if (used + c > S->spc) {
            S->spc = 2 * (used + c) + 64;
            S->sp = flint_realloc(S->sp, (size_t)S->spc * sizeof(uint32_t));
        }
        S->spo[k] = used; S->spn[k] = c;
        for (slong v = 0, q = 0; v < S->M.nv; v++) if (e[v]) S->sp[used + q++] = (uint32_t)v;
    }
    S->lxn = S->nb;
}

/* f4_update for many variables (bivium: 414, sat: 60, brent: 32): the same
 * candidates, criteria and pairs, in the same order, with every test run
 * over the leading monomials' supports (a few variables) instead of nv
 * words.  lcm(g, t) is never formed for a candidate, only for a pair that
 * survives: its degree is deg g + deg t - sum over the shared variables of
 * the smaller exponent, the chain test lm(b) | lcm(a, t) reads
 * max(lm(a)[v], t[v]) for v in the support of lm(b), and two lcms are equal
 * when they agree on the union of the two supports (t's other variables
 * are common).  On bivium-112 mod 2 the dense update was 74 % of the call. */
static int f4_lcm_eq_sparse(const F4* S, slong ga, slong gb, const ulong* et) {
    slong nv = S->M.nv;
    const ulong* ea = S->lx + ga * nv; const ulong* eb = S->lx + gb * nv;
    for (int r = 0; r < 2; r++) {
        slong g = r ? gb : ga;
        const uint32_t* sp = S->sp + S->spo[g];
        for (slong q = 0; q < S->spn[g]; q++) {
            uint32_t v = sp[q];
            ulong x = ea[v] > et[v] ? ea[v] : et[v], y = eb[v] > et[v] ? eb[v] : et[v];
            if (x != y) return 0;
        }
    }
    return 1;
}

static void f4_update_sparse(F4* S, slong h) {
    slong t = S->B[h].mon[0];
    slong nv = S->M.nv;
    slong nc = 0;
    F4Cand* C = flint_malloc((size_t)(h + 1) * sizeof(F4Cand));
    char* keep = flint_malloc((size_t)(h + 1));
    ulong* smask = flint_malloc((size_t)(h + 1) * sizeof(ulong));
    slong* sg = flint_malloc((size_t)(h + 1) * sizeof(slong));
    ulong* la = flint_malloc((size_t)(nv ? nv : 1) * sizeof(ulong));
    const ulong* et = S->lx + h * nv;
    ulong tmask = S->M.mask[t];
    ulong dmin = ~UWORD(0), dmax = 0, dt = S->M.deg[t];
    for (slong g = 0; g < h; g++) {
        if (!S->active[g]) continue;
        ulong dg = S->M.deg[S->B[g].mon[0]];
        int skipcop = dg > 0 && !S->divr[g];
        if (skipcop && !(S->lmask[g] & tmask & S->M.onebits)) continue;     /* coprime */
        const ulong* eg = S->lx + g * nv;
        const uint32_t* gsp = S->sp + S->spo[g];
        ulong shared = 0;
        int gdivt = 1;
        for (slong q = 0; q < S->spn[g]; q++) {
            uint32_t v = gsp[q];
            ulong a = eg[v], b = et[v];
            shared += a < b ? a : b;
            if (a > b) gdivt = 0;
        }
        if (gdivt && dg < dt) S->divr[g] = 1;           /* lm(g) properly divides t */
        if (skipcop && shared == 0) continue;                                 /* coprime */
        ulong d = dg + dt - shared;
        C[nc].g = g; C[nc].deg = d; C[nc].mask = S->lmask[g] | tmask; C[nc].at = nc;
        if (d < dmin) dmin = d;
        if (d > dmax) dmax = d;
        nc++;
    }
    if (nc > 1) {
        ulong span = dmax - dmin;
        if (span < (ulong)(4 * nc + 1024)) {
            slong* cnt = flint_calloc((size_t)span + 2, sizeof(slong));
            F4Cand* D = flint_malloc((size_t)nc * sizeof(F4Cand));
            for (slong a = 0; a < nc; a++) cnt[C[a].deg - dmin + 1]++;
            for (ulong k = 1; k <= span + 1; k++) cnt[k] += cnt[k - 1];
            for (slong a = 0; a < nc; a++) D[cnt[C[a].deg - dmin]++] = C[a];
            memcpy(C, D, (size_t)nc * sizeof(F4Cand));
            flint_free(D); flint_free(cnt);
        } else
            qsort(C, (size_t)nc, sizeof(F4Cand), f4_cand_cmp);
    }
    /* the chain criterion: lm(b) | lcm(a, t) on the support of lm(b) */
    slong ns = 0;
    for (slong a = 0; a < nc; a++) {
        keep[a] = 1;
        const ulong* ea = S->lx + C[a].g * nv;
        ulong ma = C[a].mask;
        for (slong q = 0; q < ns && keep[a]; q++) {
            if (smask[q] & ~ma) continue;
            slong gb = sg[q];
            const ulong* eb = S->lx + gb * nv;
            const uint32_t* bsp = S->sp + S->spo[gb];
            slong r = 0, bn = S->spn[gb];
            for (; r < bn; r++) {
                uint32_t v = bsp[r];
                ulong m = ea[v] > et[v] ? ea[v] : et[v];
                if (eb[v] > m) break;
            }
            if (r == bn) keep[a] = 0;
        }
        if (keep[a]) { smask[ns] = S->lmask[C[a].g]; sg[ns] = C[a].g; ns++; }
    }
    /* the product criterion */
    for (slong a = 0; a < nc; a++) {
        if (!keep[a]) continue;
        int cop = 0;
        for (slong b = a; b < nc && C[b].deg == C[a].deg && !cop; b++) {
            if (C[b].mask != C[a].mask) continue;
            if (b != a && !f4_lcm_eq_sparse(S, C[a].g, C[b].g, et)) continue;
            cop = f4_coprime(S, S->B[C[b].g].mon[0], t);
        }
        for (slong b = a - 1; b >= 0 && C[b].deg == C[a].deg && !cop; b--) {
            if (C[b].mask != C[a].mask) continue;
            if (!f4_lcm_eq_sparse(S, C[a].g, C[b].g, et)) continue;
            cop = f4_coprime(S, S->B[C[b].g].mon[0], t);
        }
        if (cop) keep[a] = 0;
    }
    /* criterion B on the old pairs */
    slong w = 0;
    for (slong k = 0; k < S->np; k++) {
        int dead = 0;
        if (!(tmask & ~S->PM[k])) {
            const F4Pair* q = S->P + k;
            if (gbm_divides(&S->M, t, q->lcm))
                dead = !f4_lcm_is(S, S->B[q->i].mon[0], t, q->lcm)
                    && !f4_lcm_is(S, S->B[q->j].mon[0], t, q->lcm);
        }
        if (!dead) {
            if (w != k) { S->P[w] = S->P[k]; S->PM[w] = S->PM[k]; }
            w++;
        }
    }
    S->np = w;
    for (slong a = 0; a < nc; a++) {
        if (!keep[a]) continue;
        if (S->np == S->cp) {
            S->cp = S->cp ? 2 * S->cp : 64;
            S->P = flint_realloc(S->P, (size_t)S->cp * sizeof(F4Pair));
            S->PM = flint_realloc(S->PM, (size_t)S->cp * sizeof(ulong));
        }
        slong g = C[a].g;
        const ulong* eg = S->lx + g * nv;
        memcpy(la, et, (size_t)nv * sizeof(ulong));
        const uint32_t* gsp = S->sp + S->spo[g];
        for (slong q = 0; q < S->spn[g]; q++) { uint32_t v = gsp[q]; if (eg[v] > la[v]) la[v] = eg[v]; }
        slong l = gbm_id_h(&S->M, la, gbm_hash(&S->M, la));
        S->PM[S->np] = C[a].mask;
        F4Pair* q = S->P + S->np++;
        q->i = g; q->j = h; q->lcm = l; q->deg = f4_pair_deg(S, g, h, l);
    }
    flint_free(C); flint_free(keep); flint_free(smask); flint_free(sg); flint_free(la);
    for (slong g = 0; g < h; g++)
        if (S->active[g] && gbm_divides(&S->M, t, S->B[g].mon[0])) S->active[g] = 0;
    S->active[h] = 1;
}

static void f4_update(F4* S, slong h) {
    slong t = S->B[h].mon[0];
    slong nv = S->M.nv;
    slong nc = 0;
    f4_lx_fill(S);
    if (nv > S->sparse_nv) { f4_update_sparse(S, h); return; }
    F4Cand* C = flint_malloc((size_t)(h + 1) * sizeof(F4Cand));
    ulong* L = flint_malloc((size_t)(h + 1) * (size_t)(nv ? nv : 1) * sizeof(ulong));
    char* keep = flint_malloc((size_t)(h + 1));
    /* the survivors of the chain criterion: their elements' masks and
     * leading monomials side by side (the scan is nc x survivors) */
    ulong* smask = flint_malloc((size_t)(h + 1) * sizeof(ulong));
    const ulong** sx = flint_malloc((size_t)(h + 1) * sizeof(ulong*));
    const ulong* et = S->lx + h * nv;
    ulong tmask = S->M.mask[t];
    ulong dmin = ~UWORD(0), dmax = 0, dt = S->M.deg[t];
    /* A candidate whose leading monomials are coprime is dropped itself (by
     * the chain criterion or the product criterion), and its lcm lm(g) t
     * divides lcm(g', t) only when lm(g) | lm(g') (on the variables of t,
     * lm(g) is 0): unless lm(g) divides another active leading monomial, it
     * kills no other candidate and joins no equal-lcm group, and it is not
     * formed at all (sat-pret60-25 mod p: most candidates).  An active lm
     * divides another only through the inputs, which F4 adds unreduced; such
     * g are marked in divr when the relation arises. */
    for (slong g = 0; g < h; g++) {
        if (!S->active[g]) continue;
        ulong dg = S->M.deg[S->B[g].mon[0]];
        int skipcop = dg > 0 && !S->divr[g];
        if (skipcop && !(S->lmask[g] & tmask & S->M.onebits)) continue;     /* coprime */
        const ulong* eg = S->lx + g * nv;
        ulong* l = L + nc * nv;
        ulong d = 0;
        for (slong v = 0; v < nv; v++) { l[v] = eg[v] > et[v] ? eg[v] : et[v]; d += l[v]; }
        if (d == dt && dg < dt) S->divr[g] = 1;         /* lm(g) properly divides t */
        if (skipcop && d == dg + dt) continue;                                /* coprime */
        C[nc].g = g; C[nc].deg = d; C[nc].mask = S->lmask[g] | tmask; C[nc].at = nc;
        if (d < dmin) dmin = d;
        if (d > dmax) dmax = d;
        nc++;
    }
    /* by lcm degree (then element): a strict divisor of an lcm has a smaller
     * degree, so each candidate is tested only against the survivors before
     * it.  The candidates come in increasing g, so a stable counting sort by
     * degree gives that order when the degrees span a small range */
    if (nc > 1) {
        ulong span = dmax - dmin;
        if (span < (ulong)(4 * nc + 1024)) {
            slong* cnt = flint_calloc((size_t)span + 2, sizeof(slong));
            F4Cand* D = flint_malloc((size_t)nc * sizeof(F4Cand));
            for (slong a = 0; a < nc; a++) cnt[C[a].deg - dmin + 1]++;
            for (ulong k = 1; k <= span + 1; k++) cnt[k] += cnt[k - 1];
            for (slong a = 0; a < nc; a++) D[cnt[C[a].deg - dmin]++] = C[a];
            memcpy(C, D, (size_t)nc * sizeof(F4Cand));
            flint_free(D); flint_free(cnt);
        } else
            qsort(C, (size_t)nc, sizeof(F4Cand), f4_cand_cmp);
    }
    slong ns = 0;
    for (slong a = 0; a < nc; a++) {
        keep[a] = 1;
        const ulong* la = L + C[a].at * nv;
        ulong ma = C[a].mask;
        for (slong q = 0; q < ns; q++) {
            if (smask[q] & ~ma) continue;
            const ulong* eb = sx[q];
            slong v = 0;
            while (v < nv && eb[v] <= la[v]) v++;
            if (v == nv) { keep[a] = 0; break; }    /* strict divisor, or an equal lcm kept before */
        }
        if (keep[a]) { smask[ns] = S->lmask[C[a].g]; sx[ns] = S->lx + C[a].g * nv; ns++; }
    }
    /* the product criterion: an equal-lcm group with a coprime member goes */
    for (slong a = 0; a < nc; a++) {
        if (!keep[a]) continue;
        const ulong* la = L + C[a].at * nv;
        int cop = 0;
        for (slong b = a; b < nc && C[b].deg == C[a].deg && !cop; b++) {
            if (C[b].mask != C[a].mask) continue;
            const ulong* lb = L + C[b].at * nv;
            if (b != a && memcmp(la, lb, (size_t)nv * sizeof(ulong)) != 0) continue;
            cop = f4_coprime(S, S->B[C[b].g].mon[0], t);
        }
        for (slong b = a - 1; b >= 0 && C[b].deg == C[a].deg && !cop; b--) {
            if (C[b].mask != C[a].mask) continue;
            const ulong* lb = L + C[b].at * nv;
            if (memcmp(la, lb, (size_t)nv * sizeof(ulong)) != 0) continue;
            cop = f4_coprime(S, S->B[C[b].g].mon[0], t);
        }
        if (cop) keep[a] = 0;
    }
    /* criterion B on the old pairs */
    slong w = 0;
    for (slong k = 0; k < S->np; k++) {
        int dead = 0;
        if (!(tmask & ~S->PM[k])) {
            const F4Pair* q = S->P + k;
            if (gbm_divides(&S->M, t, q->lcm))
                dead = !f4_lcm_is(S, S->B[q->i].mon[0], t, q->lcm)
                    && !f4_lcm_is(S, S->B[q->j].mon[0], t, q->lcm);
        }
        if (!dead) {
            if (w != k) { S->P[w] = S->P[k]; S->PM[w] = S->PM[k]; }
            w++;
        }
    }
    S->np = w;
    for (slong a = 0; a < nc; a++) {
        if (!keep[a]) continue;
        if (S->np == S->cp) {
            S->cp = S->cp ? 2 * S->cp : 64;
            S->P = flint_realloc(S->P, (size_t)S->cp * sizeof(F4Pair));
            S->PM = flint_realloc(S->PM, (size_t)S->cp * sizeof(ulong));
        }
        const ulong* la = L + C[a].at * nv;
        slong l = gbm_id_h(&S->M, la, gbm_hash(&S->M, la));
        S->PM[S->np] = C[a].mask;
        F4Pair* q = S->P + S->np++;
        q->i = C[a].g; q->j = h; q->lcm = l; q->deg = f4_pair_deg(S, C[a].g, h, l);
    }
    flint_free(C); flint_free(L); flint_free(keep); flint_free(smask); flint_free(sx);
    for (slong g = 0; g < h; g++)
        if (S->active[g] && gbm_divides(&S->M, t, S->B[g].mon[0])) S->active[g] = 0;
    S->active[h] = 1;
}

/* Append f (taken) with the given sugar and update the pairs. */
static void f4_add(F4* S, F4Poly* f, ulong sugar) {
    int ph = gbp_switch(GBP_ADD);
    if (S->nb == S->cb) {
        S->cb = S->cb ? 2 * S->cb : 32;
        S->B = flint_realloc(S->B, (size_t)S->cb * sizeof(F4Poly));
        S->sugar = flint_realloc(S->sugar, (size_t)S->cb * sizeof(ulong));
        S->active = flint_realloc(S->active, (size_t)S->cb);
        S->lmask = flint_realloc(S->lmask, (size_t)S->cb * sizeof(ulong));
    }
    slong h = S->nb++;
    S->B[h] = *f;
    S->sugar[h] = sugar;
    S->active[h] = 0;
    S->lmask[h] = S->M.mask[f->mon[0]];
    /* the trace: which elements, in which order -- the path, not only the
     * reduced basis at the end (tests: threads and kernels give the same) */
    for (slong t = 0; t < f->len; t++)
        S->trace = (S->trace ^ (S->M.hash[f->mon[t]] + f->cf[t])) * UWORD(0x100000001B3);
    if (S->T) tr_element(S->T, f->mon, f->len);
    if (S->small && !f->cf32) {
        F4Poly* g = S->B + h;
        g->cf32 = flint_malloc((size_t)g->len * sizeof(uint32_t));
        for (slong t = 0; t < g->len; t++) g->cf32[t] = (uint32_t)g->cf[t];
    }
    gbp_switch(GBP_PAIRS);
    f4_update(S, h);
    gbp_switch(ph);
}

/* ------------------------------------------------------------------ */
/*  One round: rows, symbolic preprocessing, the matrix                */
/* ------------------------------------------------------------------ */

typedef struct {
    slong poly;         /* basis element */
    slong mult;         /* monomial id of the multiplier */
    uint32_t* col;      /* column of each term (after numbering) */
    slong* mon;         /* monomial id of each term */
    ulong sugar;
} F4Row;

typedef struct {
    F4Row* r; slong n, c;
} F4Rows;

static void rows_push(F4Rows* R, slong poly, slong mult, ulong sugar) {
    if (R->n == R->c) {
        R->c = R->c ? 2 * R->c : 64;
        R->r = flint_realloc(R->r, (size_t)R->c * sizeof(F4Row));
    }
    F4Row* w = R->r + R->n++;
    w->poly = poly; w->mult = mult; w->col = NULL; w->mon = NULL; w->sugar = sugar;
}

/* The monomials of row w (multiplier times its polynomial). */
static void row_monomials(F4* S, F4Row* w) {
    const F4Poly* f = S->B + w->poly;
    if (gbp_census() && S->M.deg[w->mult] > 0) gbm_census(&S->M, w->poly, w->mult, f->len);
    w->mon = flint_malloc((size_t)f->len * sizeof(slong));
    /* row reuse: built before in this run, read back */
    if (S->RC.on && gb_rows_get(&S->RC, w->poly, w->mult, w->mon, f->len)) return;
    int ph = gbp_switch(GBP_SYM_PROD);
    GBP_COUNT(GBC_PRODUCTS, f->len);
    for (slong t = 0; t < f->len; t++) w->mon[t] = gbm_mul(&S->M, f->mon[t], w->mult);
    if (S->RC.on) gb_rows_put(&S->RC, w->poly, w->mult, w->mon, f->len, S->M.n);
    gbp_switch(ph);
}

/* The reducer for monomial m: the shortest basis element whose leading
 * monomial divides m, -1 when none. */
static slong f4_reducer(F4* S, slong m) {
    if (m >= S->rcap) {
        slong nc = 2 * S->M.n + 1024, oc = S->rcap;
        S->rbest = flint_realloc(S->rbest, (size_t)nc * sizeof(slong));
        S->rscan = flint_realloc(S->rscan, (size_t)nc * sizeof(slong));
        for (slong z = oc; z < nc; z++) { S->rbest[z] = -1; S->rscan[z] = 0; }
        S->rcap = nc;
    }
    slong best = S->rbest[m];
    ulong mm = S->M.mask[m];
    const ulong* lmask = S->lmask;
    for (slong k = S->rscan[m]; k < S->nb; k++) {
        if (lmask[k] & ~mm) continue;
        if (best >= 0 && S->B[k].len >= S->B[best].len) continue;
        if (gbm_divides(&S->M, S->B[k].mon[0], m)) best = k;
    }
    S->rbest[m] = best; S->rscan[m] = S->nb;
    return best;
}

/* The delayed-reduction kernel (G3.3): see gb_mat_set_mod. */
static ulong gb_mat_dcap = 0;

void gb_mat_delay_cap(ulong cap) { gb_mat_dcap = cap; }

void gb_mat_set_mod(GbMat* X, nmod_t mod, int small) {
    ulong p = mod.n;
    X->mod = mod; X->small = small;
    X->p2 = small ? p * p : 0;
    X->dlim = 0;
    if (!small || p < 2 || p >= (UWORD(1) << 31)) return;
    const char* e = getenv("MATHILDA_GB_DELAY");
    if (e && strcmp(e, "off") == 0) return;
    /* an entry below p^2 (a loaded coefficient, or one reduced when the
     * window was) takes k products below (p - 1)^2 without passing 2^64 */
    uint64_t q = (uint64_t)(p - 1) * (uint64_t)(p - 1);
    uint64_t k = (UINT64_MAX - (uint64_t)p * (uint64_t)p) / q;
    if (gb_mat_dcap && k > gb_mat_dcap) k = gb_mat_dcap;
    if (k >= GB_MAT_DELAY_MIN || gb_mat_dcap) X->dlim = (ulong)k;
}

void gb_mat_tails_alloc(GbMat* X, slong cap) {
    X->dt = NULL; X->ds = NULL; X->dsl = NULL;
    if (!X->small || X->mod.n >= (UWORD(1) << 31)) return;
    const char* e = getenv("MATHILDA_GB_TAILS");
    if (e && strcmp(e, "off") == 0) return;
    if (cap < 1) cap = 1;
    X->dt = flint_calloc((size_t)cap, sizeof(uint32_t*));
    X->ds = flint_malloc((size_t)cap * sizeof(slong));
    X->dsl = flint_malloc((size_t)cap * sizeof(slong));
}

/* The dense tail of pivot r, when it pays.  The candidates are the suffixes
 * of its entry list whose columns ascend and end at cmax (a reducer row
 * under F4's column split lists its pivot-block entries first, so only its
 * last ascending run qualifies).  A sparse entry -- a scattered
 * read-modify-write -- costs about GB_TAIL_RATIO dense slots (a quarter of
 * a four-lane AVX2 multiply-add), so the split i maximises
 * GB_TAIL_RATIO (len - i) - (cmax - col[i] + 1), and the tail is built when
 * that gain passes 32 slots.  Measured on cyclic-8 mod 65521: ratios 2 and 4
 * are level, 8 is worse.  Building costs one pass over the tail, so it is
 * done only where a row is applied many times: F4's reducer rows (about 100
 * applications each on cyclic-8), not F5's (about 15: tails made katsura-11
 * slower) nor the final interreduction's (no gain on eco-12, noon-8). */
#define GB_TAIL_RATIO 4
void gb_mat_tail(GbMat* X, slong r) {
    if (!X->dt) return;
    X->dt[r] = NULL;
    slong len = X->len[r];
    if (len < 9) return;
    const uint32_t* col = X->col[r];
    slong cm = X->cmax[r];
    if ((slong)col[len - 1] != cm) return;
    slong best = 32, bi = -1;
    for (slong i = len - 1; i >= 1; i--) {
        if (i < len - 1 && col[i] >= col[i + 1]) break;
        slong g = GB_TAIL_RATIO * (len - i) - (cm - (slong)col[i] + 1);
        if (g > best) { best = g; bi = i; }
    }
    if (bi < 0) return;
    slong s0 = col[bi], w = cm - s0 + 1;
    uint32_t* d = flint_calloc((size_t)w, sizeof(uint32_t));
    const uint32_t* cf = X->cf32[r];
    for (slong t = bi; t < len; t++) d[col[t] - s0] = cf[t];
    X->dt[r] = d; X->ds[r] = s0; X->dsl[r] = bi;
}

void gb_mat_tails_free(GbMat* X, slong n) {
    if (!X->dt) return;
    for (slong r = 0; r < n; r++) flint_free(X->dt[r]);
    flint_free(X->dt); flint_free(X->ds); flint_free(X->dsl);
    X->dt = NULL; X->ds = NULL; X->dsl = NULL;
}

/* Reduce the row loaded in the dense accumulator acc (columns first..*last;
 * small p: one word per column; else two words, lazy 128-bit sums) by the
 * pivot rows, column by column from the left.  Returns its leading column
 * (-1: the row is zero), *nnz its nonzero count, and extends *last to its
 * last possibly nonzero column.  Every column first..*last is left reduced
 * to [0, p) (the pivot columns zero), whichever of the three kernels ran, so
 * the result -- and what gb_mat_extract reads -- does not depend on it. */
slong gb_mat_reduce(const GbMat* X, ulong* acc, slong first, slong* lastp, slong* nnzp) {
    slong last = *lastp, lead = -1, nnz = 0;
    ulong p = X->mod.n;
    if (X->small && X->dlim) {
        /* delayed reduction, msolve's "17-bit" kernel generalised: the update
         * is acc[c] += (p - x) * pivot, a plain multiply-add with no compare.
         * An entry starts below p^2 and gains at most one product below
         * (p - 1)^2 per pivot row applied, so it stays below 2^64 for dlim
         * rows (about 2^32 at p = 65521: in practice never reached).  When the
         * count reaches dlim, every entry right of the current column is
         * reduced mod p and the count restarts.  A column is reduced when it
         * is reached, as before. */
        ulong dlim = X->dlim, napp = 0;
        for (slong c = first; c <= last; c++) {
            ulong v = acc[c];
            if (!v) continue;
            ulong x;
            NMOD_RED(x, v, X->mod);
            acc[c] = x;
            if (!x) continue;
            slong pr = X->prow[c];
            if (pr < 0) { if (lead < 0) lead = c; nnz++; continue; }
            GBP_COUNT(GBC_APPLY, 1); GBP_COUNT(GBC_MADD, X->len[pr] - 1);
            acc[c] = 0;
            if (napp == dlim) {
                ulong p2 = X->p2;
                for (slong c2 = c + 1; c2 <= last; c2++)
                    if (acc[c2] >= p2) NMOD_RED(acc[c2], acc[c2], X->mod);
                napp = 0;
            }
            napp++;
            const uint32_t* pc = X->cf32[pr]; const uint32_t* pcol = X->col[pr];
            slong pl = X->len[pr];
            uint64_t a = p - x;
            const uint32_t* dt = X->dt ? X->dt[pr] : NULL;
            if (dt) {
                /* the dense tail (AVX2), then the sparse head */
                slong s0 = X->ds[pr];
                gb_dense_addmul((uint64_t*)acc + s0, dt, X->cmax[pr] - s0 + 1, a);
                pl = X->dsl[pr];
            }
            if (pl > 32) gb_sparse_addmul((uint64_t*)acc, pcol + 1, pc + 1, pl - 1, a);
            else {
                /* a short row: inline (no call, no kernel dispatch) */
                for (slong t = 1; t < pl; t++) acc[pcol[t]] += a * pc[t];
            }
            if (X->cmax[pr] > last) last = X->cmax[pr];
        }
    } else if (X->small) {
        /* a product x c < p^2 is subtracted and p^2 added back on a borrow --
         * branch-free, no reduction until the column is reached (then by the
         * precomputed inverse, not a hardware division) */
        ulong p2 = X->p2;
        for (slong c = first; c <= last; c++) {
            ulong v = acc[c];
            if (!v) continue;
            ulong x;
            NMOD_RED(x, v, X->mod);
            acc[c] = x;
            if (!x) continue;
            slong pr = X->prow[c];
            if (pr < 0) { if (lead < 0) lead = c; nnz++; continue; }
            GBP_COUNT(GBC_APPLY, 1); GBP_COUNT(GBC_MADD, X->len[pr] - 1);
            const uint32_t* pc = X->cf32[pr]; const uint32_t* pcol = X->col[pr];
            slong pl = X->len[pr];
            acc[c] = 0;
            /* unrolled by four: the columns of one row are distinct, so the
             * four updates are independent */
            slong t = 1;
            const uint32_t* dt = X->dt ? X->dt[pr] : NULL;
            if (dt) {
                /* the dense tail by the D block's kernel (AVX2), the sparse
                 * head below */
                slong s0 = X->ds[pr];
                gb_dense_axpy((uint64_t*)acc + s0, dt, X->cmax[pr] - s0 + 1, x, p2);
                pl = X->dsl[pr];
            }
#define F4_AXPY(j) do { uint32_t cc_ = pcol[j]; ulong o_ = acc[cc_], d_ = o_ - x * (ulong)pc[j]; \
                        acc[cc_] = d_ + (d_ > o_ ? p2 : 0); } while (0)
            for (; t + 3 < pl; t += 4) { F4_AXPY(t); F4_AXPY(t + 1); F4_AXPY(t + 2); F4_AXPY(t + 3); }
            for (; t < pl; t++) F4_AXPY(t);
#undef F4_AXPY
            if (X->cmax[pr] > last) last = X->cmax[pr];
        }
    } else {
        /* the lazy sums stay below 2^128: past 2^126 an entry is reduced, so
         * the next product -- below p^2 < 2^126 when p < 2^63 -- cannot carry
         * out.  For p >= 2^63 a product nears 2^128 itself, so every sum is
         * reduced at once (lim 0).  Until v0.6968 the 2^126 rule held for
         * every p: a prime past 2^63 overflowed and gave a wrong basis. */
        ulong lim = p < (UWORD(1) << (FLINT_BITS - 1)) ? UWORD(1) << (FLINT_BITS - 2) : 0;
        for (slong c = first; c <= last; c++) {
            ulong hi = acc[2 * c + 1], lo = acc[2 * c];
            if (!hi && !lo) continue;
            ulong x;
            NMOD2_RED2(x, hi, lo, X->mod);       /* the true entry mod p */
            acc[2 * c] = x; acc[2 * c + 1] = 0;
            if (!x) continue;
            slong pr = X->prow[c];
            if (pr < 0) { if (lead < 0) lead = c; nnz++; continue; }
            GBP_COUNT(GBC_APPLY, 1); GBP_COUNT(GBC_MADD, X->len[pr] - 1);
            /* acc -= x * pivot: add (p - x) * pivot as unsigned 128-bit sums,
             * reduced only when the high word nears overflow */
            ulong a = p - x;
            const ulong* pc = X->cf[pr]; const uint32_t* pcol = X->col[pr]; slong pl = X->len[pr];
            acc[2 * c] = 0;
            for (slong t = 1; t < pl; t++) {
                slong cc = pcol[t];
                ulong ph, plo;
                umul_ppmm(ph, plo, a, pc[t]);
                add_ssaaaa(acc[2 * cc + 1], acc[2 * cc], acc[2 * cc + 1], acc[2 * cc], ph, plo);
                if (acc[2 * cc + 1] >= lim) {
                    ulong r;
                    NMOD2_RED2(r, acc[2 * cc + 1], acc[2 * cc], X->mod);
                    acc[2 * cc] = r; acc[2 * cc + 1] = 0;
                }
            }
            if (X->cmax[pr] > last) last = X->cmax[pr];
        }
    }
    *lastp = last; *nnzp = nnz;
    return lead;
}

/* The reduced row in acc (leading column lead, nnz nonzero entries, columns
 * first..last) as a monic sparse row: *cf, *cf32 (small p) and *col, *len;
 * acc is cleared over first..last. */
void gb_mat_extract(const GbMat* X, ulong* acc, slong first, slong lead, slong last,
                           slong nnz, ulong** cfp, uint32_t** cf32p, uint32_t** colp, slong* lenp) {
    slong st = X->small ? 1 : 2;
    ulong inv = n_invmod(acc[st * lead], X->mod.n);
    ulong* cf = flint_malloc((size_t)nnz * sizeof(ulong));
    uint32_t* cf32 = X->small ? flint_malloc((size_t)nnz * sizeof(uint32_t)) : NULL;
    uint32_t* col = flint_malloc((size_t)nnz * sizeof(uint32_t));
    slong q = 0;
    (void)first;        /* left of lead every column is zero already (gb_mat_reduce) */
    for (slong c = lead; c <= last; c++) {
        ulong x = acc[st * c];
        acc[st * c] = 0; acc[st * c + st - 1] = 0;
        if (!x) continue;
        cf[q] = c == lead ? 1 : nmod_mul(x, inv, X->mod);
        if (cf32) cf32[q] = (uint32_t)cf[q];
        col[q] = (uint32_t)c; q++;
    }
    *cfp = cf; *cf32p = cf32; *colp = col; *lenp = q;
}

/* Load the sparse row (cf, col, len) into acc. */
void gb_mat_load(const GbMat* X, ulong* acc, const ulong* cf, const uint32_t* col, slong len) {
    if (X->small) for (slong t = 0; t < len; t++) acc[col[t]] = cf[t];
    else for (slong t = 0; t < len; t++) { acc[2 * col[t]] = cf[t]; acc[2 * col[t] + 1] = 0; }
}

/* ------------------------------------------------------------------ */
/*  Row reuse (G3.2): the rows' monomials, by (element, multiplier)    */
/* ------------------------------------------------------------------ */

static int gb_rows_forced = -1;
static long gb_rows_hit_total = 0;
void gb_rows_force(int on) { gb_rows_forced = on; }
long gb_rows_hits(void) { return gb_rows_hit_total; }
int gb_rows_enabled(void) {
    if (gb_rows_forced >= 0) return gb_rows_forced;
    const char* e = getenv("MATHILDA_GB_REUSE");
    return !(e && strcmp(e, "off") == 0);
}

void gb_rows_init(GbRowCache* C) {
    memset(C, 0, sizeof *C);
    C->on = gb_rows_enabled();
    const char* e = getenv("MATHILDA_GB_REUSE_MB");
    long mb = e && *e ? atol(e) : GB_ROWS_CAP_MB;
    C->cap = mb > 0 ? (size_t)mb << 20 : 0;
}

void gb_rows_clear(GbRowCache* C) {
    gb_rows_hit_total += C->hits;
    for (slong k = 0; k < C->n; k++) flint_free(C->mon[k]);
    flint_free(C->key); flint_free(C->u); flint_free(C->len); flint_free(C->mon);
    flint_free(C->tab);
    int on = C->on, defer = C->defer; size_t cap = C->cap;
    memset(C, 0, sizeof *C);
    C->on = on; C->cap = cap; C->defer = defer;
}

static ulong gb_rows_hash(slong key, slong u) {
    ulong h = (ulong)key * UWORD(0x9E3779B97F4A7C15) ^ (ulong)u * UWORD(0xC2B2AE3D27D4EB4F);
    return h ^ (h >> 29);
}

/* The entry of row (key, u), -1 when there is none. */
static slong gb_rows_find(const GbRowCache* C, slong key, slong u) {
    if (!C->n) return -1;
    ulong msk = (ulong)C->tcap - 1;
    for (ulong s = gb_rows_hash(key, u) & msk;; s = (s + 1) & msk) {
        slong r = C->tab[s] - 1;
        if (r < 0 || (C->key[r] == key && C->u[r] == u)) return r;
    }
}

/* A new entry (key, u) -> (m, len); m NULL: a mark (built once, not kept). */
static void gb_rows_insert(GbRowCache* C, slong key, slong u, uint32_t* m, slong len) {
    if (C->n == C->c) {
        C->c = C->c ? 2 * C->c : 1024;
        C->key = flint_realloc(C->key, (size_t)C->c * sizeof(slong));
        C->u = flint_realloc(C->u, (size_t)C->c * sizeof(slong));
        C->len = flint_realloc(C->len, (size_t)C->c * sizeof(slong));
        C->mon = flint_realloc(C->mon, (size_t)C->c * sizeof(uint32_t*));
    }
    if (2 * (C->n + 1) > C->tcap) {             /* load at most 1/2: rehash */
        slong nc = C->tcap ? 2 * C->tcap : 2048;
        flint_free(C->tab);
        C->tab = flint_calloc((size_t)nc, sizeof(slong));
        C->tcap = nc;
        for (slong r = 0; r < C->n; r++) {
            ulong s = gb_rows_hash(C->key[r], C->u[r]) & (ulong)(nc - 1);
            while (C->tab[s]) s = (s + 1) & (ulong)(nc - 1);
            C->tab[s] = r + 1;
        }
    }
    slong r = C->n++;
    C->key[r] = key; C->u[r] = u; C->len[r] = len; C->mon[r] = m;
    ulong s = gb_rows_hash(key, u) & (ulong)(C->tcap - 1);
    while (C->tab[s]) s = (s + 1) & (ulong)(C->tcap - 1);
    C->tab[s] = r + 1;
    C->bytes += GB_ROWS_ENTRY;
}

int gb_rows_get(GbRowCache* C, slong key, slong u, slong* mon, slong len) {
    slong r = gb_rows_find(C, key, u);
    /* a mark (F4: built once), or -- it cannot happen, the element is
     * fixed -- another length: not kept */
    if (r < 0 || !C->mon[r] || C->len[r] != len) return 0;
    const uint32_t* m = C->mon[r];
    for (slong t = 0; t < len; t++) mon[t] = (slong)m[t];
    C->hits++;
    GBP_COUNT(GBC_REUSE_HITS, 1);
    return 1;
}

void gb_rows_put(GbRowCache* C, slong key, slong u, const slong* mon, slong len, slong ntab) {
    size_t sz = (size_t)len * sizeof(uint32_t);
    if (!C->on || C->bytes + sz + GB_ROWS_ENTRY > C->cap || ntab > (slong)UINT32_MAX) return;
    slong r = gb_rows_find(C, key, u);
    if (r >= 0 && C->mon[r]) return;            /* kept already */
    if (C->defer && r < 0) { gb_rows_insert(C, key, u, NULL, 0); return; }     /* the first build: a mark */
    uint32_t* m = flint_malloc(sz ? sz : 1);
    for (slong t = 0; t < len; t++) m[t] = (uint32_t)mon[t];
    if (r >= 0) { C->mon[r] = m; C->len[r] = len; }
    else gb_rows_insert(C, key, u, m, len);
    C->bytes += sz;
    GBP_COUNT(GBC_REUSE_KEPT, 1);
    if (gbp_on && (int64_t)C->bytes > gbp_cnt[GBC_REUSE_BYTES]) gbp_cnt[GBC_REUSE_BYTES] = (int64_t)C->bytes;
}

/* Phase 1 of a round's S-rows (f4_round): rows [lo, hi) reduced by the
 * known pivots, each into the task's own accumulator; the result (monic,
 * ascending columns, all in the non-pivot block) in dcf/dcol/dlen[k], or
 * dlen[k] = 0.  Reads the matrix only.  Polls the deadline every 64 rows. */
typedef struct {
    const GbMat* X; const F4* S; const F4Rows* red; const slong* colof; slong ncols;
    ulong** dcf; uint32_t** dcol; slong* dlen;
    int sparse;             /* reduce by f4_reduce_sparse (a very sparse matrix) */
    volatile int expired;
} F4RedJob;

/* The row loaded in acc at columns rc[0..rn) (distinct), reduced by the
 * pivot rows as gb_mat_reduce does, but visiting only the columns the row
 * and its reducers touch, in increasing order, through a min-heap -- not
 * every column from the first to the last.  On the boolean-like systems
 * (brent, sat, colour) a round's matrix has 20,000 columns and rows of two
 * or three entries: gb_mat_reduce's dense scan of the span was the whole
 * cost of the reduction (brent-223 over Q: 256 ms for 65,000 multiply-adds).
 * The arithmetic is exact mod p column by column, so the surviving entries
 * are those of gb_mat_reduce.  The surviving columns, ascending, go to
 * out[0..*nout) with their entries reduced mod p in acc; every other column
 * is left zero.  heap and mark are scratch (the heap sized for every column;
 * mark zero on entry and exit).
 *
 * A row that fills in is handed to the dense scan once its pending columns
 * are more than 1/GB_SPARSE_K of the span still ahead: the heap then costs
 * more than the scan (Geometry.Chou.393_1 mod p: rows of a few entries that
 * fill to thousands, 3.2x slower on the heap alone).  Then
 * *sw is the first column not yet visited and *swlast the last one any
 * entry reached; the caller finishes with gb_mat_reduce from *sw (every
 * entry is below p, a valid accumulator for it).  Otherwise *sw is -1. */
/* The heap hands a row to the dense scan once GB_SPARSE_K times its pending
 * columns exceed the span still ahead: a heap step costs about that many
 * dense column visits.  Measured mod 65521 (K = 4, 8, 16, 32, 64):
 * Geometry.Chou.451_1 0.48, 0.38, 0.33, 0.31, 0.32 s (the dense scan alone
 * 0.31 s); brent-232 0.14 s at every K up to 32 (0.45 s dense). */
#define GB_SPARSE_K 32
static void f4_reduce_sparse(const GbMat* X, ulong* acc, const uint32_t* rc, slong rn,
                             uint32_t* heap, char* mark, uint32_t* out, slong* nout,
                             slong* sw, slong* swlast) {
    slong hn = 0, no = 0, lastseen = -1;
    *sw = -1;
    nmod_t mod = X->mod;
    slong st = X->small ? 1 : 2;
#define F4H_PUSH(cv) do { uint32_t c_ = (cv); slong i_ = hn++; \
        while (i_ > 0) { slong u_ = (i_ - 1) / 2; if (heap[u_] <= c_) break; heap[i_] = heap[u_]; i_ = u_; } \
        heap[i_] = c_; } while (0)
    for (slong t = 0; t < rn; t++) {
        mark[rc[t]] = 1; F4H_PUSH(rc[t]);
        if ((slong)rc[t] > lastseen) lastseen = rc[t];
    }
    while (hn) {
        if (GB_SPARSE_K * hn > lastseen - (slong)heap[0]) {
            /* filled in: the dense scan from here */
            for (slong i = 0; i < hn; i++) mark[heap[i]] = 0;
            *sw = heap[0]; *swlast = lastseen;
            break;
        }
        uint32_t c = heap[0], x0 = heap[--hn];
        {   /* pop */
            slong i = 0;
            for (;;) {
                slong l = 2 * i + 1, r = l + 1, b = i;
                uint32_t bv = x0;
                if (l < hn && heap[l] < bv) { b = l; bv = heap[l]; }
                if (r < hn && heap[r] < bv) { b = r; bv = heap[r]; }
                if (b == i) break;
                heap[i] = heap[b]; i = b;
            }
            if (hn) heap[i] = x0;
        }
        mark[c] = 0;
        ulong x;
        if (X->small) NMOD_RED(x, acc[c], mod);
        else NMOD2_RED2(x, acc[2 * c + 1], acc[2 * c], mod);
        acc[st * c] = x; if (st == 2) acc[2 * c + 1] = 0;
        if (!x) continue;
        slong pr = X->prow[c];
        if (pr < 0) { out[no++] = c; continue; }
        GBP_COUNT(GBC_APPLY, 1); GBP_COUNT(GBC_MADD, X->len[pr] - 1);
        acc[st * c] = 0;
        ulong a = mod.n - x;
        const uint32_t* pcol = X->col[pr];
        slong pl = X->len[pr];
        if (X->small) {
            const uint32_t* pc = X->cf32[pr];
            for (slong t = 1; t < pl; t++) {
                uint32_t cc = pcol[t];
                ulong v = acc[cc] + a * (ulong)pc[t];          /* < p + p^2 < 2^64 */
                NMOD_RED(acc[cc], v, mod);
                if (!mark[cc]) { mark[cc] = 1; F4H_PUSH(cc); }
            }
            if (X->cmax[pr] > lastseen) lastseen = X->cmax[pr];
        } else {
            const ulong* pc = X->cf[pr];
            for (slong t = 1; t < pl; t++) {
                uint32_t cc = pcol[t];
                acc[2 * cc] = nmod_add(acc[2 * cc], nmod_mul(a, pc[t], mod), mod);
                acc[2 * cc + 1] = 0;
                if (!mark[cc]) { mark[cc] = 1; F4H_PUSH(cc); }
            }
            if (X->cmax[pr] > lastseen) lastseen = X->cmax[pr];
        }
    }
#undef F4H_PUSH
    *nout = no;
}

static void f4_red_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    F4RedJob* J = vctx;
    const GbMat* X = J->X;
    ulong* acc = flint_calloc((size_t)(2 * (J->ncols ? J->ncols : 1)), sizeof(ulong));
    uint32_t *heap = NULL, *rc = NULL, *out = NULL; char* mark = NULL;
    slong rcap = 0;
    if (J->sparse) {
        heap = flint_malloc((size_t)(J->ncols ? J->ncols : 1) * sizeof(uint32_t));
        out = flint_malloc((size_t)(J->ncols ? J->ncols : 1) * sizeof(uint32_t));
        mark = flint_calloc((size_t)(J->ncols ? J->ncols : 1), 1);
    }
    for (int64_t k = lo; k < hi; k++) {
        if (((k - lo) & 63) == 63 && (J->expired || tc_deadline_passed())) { J->expired = 1; break; }
        const F4Row* w = J->red->r + k;
        const F4Poly* f = J->S->B + w->poly;
        if (J->sparse) {
            if (f->len > rcap) { rcap = 2 * f->len; rc = flint_realloc(rc, (size_t)rcap * sizeof(uint32_t)); }
            for (slong t = 0; t < f->len; t++) {
                slong c = J->colof[w->mon[t]];
                rc[t] = (uint32_t)c;
                if (X->small) acc[c] = f->cf[t];
                else { acc[2 * c] = f->cf[t]; acc[2 * c + 1] = 0; }
            }
            slong no, sw, swlast;
            f4_reduce_sparse(X, acc, rc, f->len, heap, mark, out, &no, &sw, &swlast);
            slong st = X->small ? 1 : 2;
            if (sw >= 0) {
                /* filled in: the rest by the dense scan, its survivors after
                 * the heap's (every column it leaves is reduced mod p) */
                slong nnz2, last2 = swlast;
                gb_mat_reduce(X, acc, sw, &last2, &nnz2);
                for (slong c = sw; c <= last2; c++) {
                    if (st == 2) acc[2 * c + 1] = 0;
                    if (acc[st * c]) out[no++] = (uint32_t)c;
                }
            }
            if (no == 0) { J->dlen[k] = 0; continue; }
            slong lead = out[0];
            /* monic, as gb_mat_extract; acc cleared at the survivors */
            ulong inv = n_invmod(acc[st * lead], X->mod.n);
            ulong* cf = flint_malloc((size_t)no * sizeof(ulong));
            uint32_t* col = flint_malloc((size_t)no * sizeof(uint32_t));
            for (slong q = 0; q < no; q++) {
                uint32_t c = out[q];
                cf[q] = q == 0 ? 1 : nmod_mul(acc[st * c], inv, X->mod);
                col[q] = c;
                acc[st * c] = 0; if (st == 2) acc[2 * c + 1] = 0;
            }
            J->dcf[k] = cf; J->dcol[k] = col; J->dlen[k] = no;
            continue;
        }
        slong first = J->ncols, last = -1;
        for (slong t = 0; t < f->len; t++) {
            slong c = J->colof[w->mon[t]];
            if (X->small) acc[c] = f->cf[t];
            else { acc[2 * c] = f->cf[t]; acc[2 * c + 1] = 0; }
            if (c < first) first = c;
            if (c > last) last = c;
        }
        slong nnz;
        slong lead = gb_mat_reduce(X, acc, first, &last, &nnz);
        if (lead < 0) { J->dlen[k] = 0; continue; }
        uint32_t* cf32 = NULL;
        gb_mat_extract(X, acc, first, lead, last, nnz, &J->dcf[k], &cf32, &J->dcol[k], &J->dlen[k]);
        flint_free(cf32);
    }
    flint_free(acc);
    flint_free(heap); flint_free(out); flint_free(mark); flint_free(rc);
}

/* Phase 2 of a round's S-rows on the DENSE D block: the D rows (columns
 * b0.. of the matrix, b0 the first column any of them uses) echelonised in
 * their order, each pivot kept as a dense 32-bit row from its leading column
 * on, each update a dense gb_dense_axpy (AVX2 where the CPU has it).  The
 * arithmetic is the sparse path's exactly -- the same residues in [0, p^2),
 * the same reduction when a column is reached -- so the new pivots are
 * identical.  For p < 2^31 (the kernel's 64-bit lazy sums) and when the
 * dense pivots fit 2^24 words; MATHILDA_GB_KERNEL=sparse keeps the sparse
 * path.  Returns 1 when it ran (with *ok cleared on the deadline, -1 when a
 * row of a replay missed its predicted leading column want[k]), else 0.
 * srcrow[np]: the D row that new pivot np came from. */
static int f4_dense_d(nmod_t mod, GbMat* X, ulong** dcf, uint32_t** dcol, const slong* dlen,
                      slong nred, slong ncols, const uint32_t* want,
                      ulong** ncf, char* owned, slong* srcrow, slong* nlist, slong* nn, slong* npv, int* ok) {
    ulong p = mod.n;
    if (p >= (UWORD(1) << 31)) return 0;
    const char* e = getenv("MATHILDA_GB_KERNEL");
    if (e && strcmp(e, "sparse") == 0) return 0;
    slong b0 = ncols, nd = 0;
    for (slong k = 0; k < nred; k++)
        if (dlen[k]) { nd++; if ((slong)dcol[k][0] < b0) b0 = dcol[k][0]; }
    if (nd == 0) return 1;
    slong w = ncols - b0;
    if ((double)(nd < w ? nd : w) * (double)w > 16777216.0) return 0;
    ulong p2 = p * p;
    ulong dlim = X->dlim;                       /* > 0: delayed updates (gb_mat_set_mod) */
    uint64_t* dacc = flint_calloc((size_t)w, sizeof(uint64_t));
    uint32_t** dpiv = flint_calloc((size_t)w, sizeof(uint32_t*));
    slong done = 0;
    for (slong k = 0; k < nred; k++) {
        if (!dlen[k]) continue;
        if ((++done & 63) == 0 && tc_deadline_passed()) { *ok = 0; break; }
        for (slong t = 0; t < dlen[k]; t++) dacc[dcol[k][t] - b0] = dcf[k][t];
        slong lead = -1, nnz = 0;
        ulong napp = 0;
        for (slong c = (slong)dcol[k][0] - b0; c < w; c++) {
            ulong v = dacc[c];
            if (!v) continue;
            ulong x;
            NMOD_RED(x, v, mod);
            dacc[c] = x;
            if (!x) continue;
            if (dpiv[c]) {
                dacc[c] = 0;
                if (!dlim) gb_dense_axpy(dacc + c + 1, dpiv[c], w - c - 1, x, p2);
                else {
                    /* delayed: dacc += (p - x) * pivot, reduced mod p every
                     * dlim pivots (gb_mat_reduce's rule) */
                    if (napp == dlim) {
                        for (slong c2 = c + 1; c2 < w; c2++)
                            if (dacc[c2] >= p2) NMOD_RED(dacc[c2], dacc[c2], mod);
                        napp = 0;
                    }
                    napp++;
                    gb_dense_addmul(dacc + c + 1, dpiv[c], w - c - 1, p - x);
                }
            } else {
                if (lead < 0) lead = c;
                nnz++;
            }
        }
        if (want && (lead < 0 || (slong)want[k] != lead + b0)) { *ok = -1; break; }
        if (lead < 0) continue;                 /* every column it passed is zero */
        /* the new pivot: monic, sparse (for the back-substitution and the
         * basis) and dense (for the later D rows) */
        ulong inv = n_invmod(dacc[lead], p);
        ulong* cf = flint_malloc((size_t)nnz * sizeof(ulong));
        uint32_t* cf32 = flint_malloc((size_t)nnz * sizeof(uint32_t));
        uint32_t* col = flint_malloc((size_t)nnz * sizeof(uint32_t));
        uint32_t* dense = flint_calloc((size_t)(w - lead > 1 ? w - lead - 1 : 1), sizeof(uint32_t));
        slong q = 0;
        for (slong c = lead; c < w; c++) {
            ulong x = dacc[c];
            dacc[c] = 0;
            if (!x) continue;
            cf[q] = c == lead ? 1 : nmod_mul(x, inv, mod);
            cf32[q] = (uint32_t)cf[q];
            col[q] = (uint32_t)(c + b0);
            if (c > lead) dense[c - lead - 1] = (uint32_t)cf[q];
            q++;
        }
        dpiv[lead] = dense;
        slong np = *npv;
        ncf[np] = cf; X->cf[np] = cf; X->cf32[np] = cf32; X->col[np] = col; X->len[np] = q;
        X->cmax[np] = col[q - 1];
        owned[np] = 2;
        srcrow[np] = k;
        nlist[(*nn)++] = np;
        X->prow[lead + b0] = np;
        *npv = np + 1;
    }
    for (slong c = 0; c < w; c++) flint_free(dpiv[c]);
    flint_free(dpiv); flint_free(dacc);
    return 1;
}

/* MATHILDA_GB_THREADS=off keeps the rounds serial (A/B; the result is the
 * same).  Read per call: this runs on the multimodular worker threads. */
static int f4_threads_on(void) {
    const char* e = getenv("MATHILDA_GB_THREADS");
    return !(e && strcmp(e, "off") == 0);
}

/* Phase 2 of a round (the D rows dcf/dcol/dlen[0..nred), the remainders of
 * phase 1, echelonised in their order: by the dense kernel when it applies,
 * else sparse), then the round's REDUCED echelon form.  Shared by a learned
 * run (want NULL) and a replay (want[k]: the column D row k must lead in;
 * every row given must survive).  New pivots are numbered from *npv on,
 * srcrow[np] the D row each came from, nlist[0..*nn) the new pivots.
 * Returns 1, 0 on the deadline, -1 when a replay row missed its column. */
static int f4_echelon_d(nmod_t mod, GbMat* X, ulong* acc, ulong** dcf, uint32_t** dcol, const slong* dlen,
                        slong nred, slong ncols, const uint32_t* want,
                        ulong** ncf, char* owned, slong* srcrow, slong* nlist, slong* nn, slong* npv) {
    int ok = 1;
    if (f4_dense_d(mod, X, dcf, dcol, dlen, nred, ncols, want, ncf, owned, srcrow, nlist, nn, npv, &ok)) {
        /* phase 2 done by the dense kernel */
        GBP_COUNT(GBC_DENSE_RUNS, 1);
    } else
    for (slong k = 0; k < nred && ok == 1; k++) {
        if ((k & 255) == 255 && tc_deadline_passed()) { ok = 0; break; }
        if (!dlen[k]) continue;                         /* zero after phase 1 */
        gb_mat_load(X, acc, dcf[k], dcol[k], dlen[k]);
        slong first = dcol[k][0], last = dcol[k][dlen[k] - 1];
        slong nnz;
        slong lead = gb_mat_reduce(X, acc, first, &last, &nnz);
        if (want && lead != (slong)want[k]) {
            /* a replay row off its column: the round is abandoned (acc,
             * owned by the caller, is freed with it) */
            ok = -1; break;
        }
        /* reduced to zero: gb_mat_reduce left every column it passed at zero
         * (eliminated, or zero mod p), so the accumulator is clean */
        if (lead < 0) continue;
        slong np = *npv;
        gb_mat_extract(X, acc, first, lead, last, nnz, &ncf[np], &X->cf32[np], &X->col[np], &X->len[np]);
        X->cf[np] = ncf[np];
        X->cmax[np] = X->col[np][X->len[np] - 1];      /* extracted ascending */
        owned[np] = 2;
        srcrow[np] = k;
        nlist[(*nn)++] = np;
        X->prow[lead] = np;
        *npv = np + 1;
    }
    if (ok != 1) return ok;
    gbp_switch(GBP_ECHELON);
    /* the REDUCED echelon form of the new rows: each is reduced by the new
     * pivots right of its leading column, rightmost first (those are final
     * by then).  Without it a new element keeps the leading terms of the
     * ones found after it in its tail; the longer elements then pull more
     * reducer rows into the later rounds (katsura-9: 41k rows against
     * msolve's 26k) */
    if (*nn > 1) {
        /* sort the new pivots by leading column, descending (insertion sort
         * on a small list: one round's new elements) */
        for (slong i = 1; i < *nn; i++) {
            slong x = nlist[i], j = i;
            while (j > 0 && X->col[nlist[j - 1]][0] < X->col[x][0]) { nlist[j] = nlist[j - 1]; j--; }
            nlist[j] = x;
        }
        for (slong i = 1; i < *nn; i++) {
            if ((i & 63) == 63 && tc_deadline_passed()) return 0;
            slong k = nlist[i];
            slong lead = X->col[k][0], last = X->cmax[k];
            if (X->len[k] == 1) continue;
            gb_mat_load(X, acc, ncf[k], X->col[k], X->len[k]);
            X->prow[lead] = -1;                 /* not by itself */
            slong nnz;
            slong l2 = gb_mat_reduce(X, acc, lead, &last, &nnz);
            X->prow[lead] = k;
            (void)l2;                           /* = lead: its entry is 1 */
            flint_free(ncf[k]); flint_free(X->cf32[k]); flint_free(X->col[k]);
            gb_mat_extract(X, acc, lead, lead, last, nnz, &ncf[k], &X->cf32[k], &X->col[k], &X->len[k]);
            X->cf[k] = ncf[k];
            X->cmax[k] = X->col[k][X->len[k] - 1];
        }
    }
    return 1;
}

/* Record a finished round into the trace being learned: the reducer rows
 * that can matter to a surviving S-row (the structural closure of the
 * surviving rows' columns under the pivots: no prime can make any other one
 * apply), the surviving S-rows (new pivots piv->n..npv-1, from D row
 * srcrow[np]) with their leading columns, and their new elements' columns.
 * The reducer rows' column arrays are taken (piv->r[k].col set NULL). */
static void f4_record_round(GbF4Trace* T, F4Rows* piv, const F4Rows* red, const GbMat* X,
                            const slong* colof, slong ncols, const slong* srcrow, slong npv) {
    if (T->nr == T->cr) {
        T->cr = T->cr ? 2 * T->cr : 16;
        T->R = flint_realloc(T->R, (size_t)T->cr * sizeof(F4TRound));
    }
    F4TRound* R = T->R + T->nr++;
    memset(R, 0, sizeof *R);
    R->ncols = ncols;
    slong nk = npv - piv->n;
    R->nkeep = nk;
    R->kpoly = flint_malloc((size_t)(nk ? nk : 1) * sizeof(slong));
    R->kcol = flint_malloc((size_t)(nk ? nk : 1) * sizeof(uint32_t*));
    R->klead = flint_malloc((size_t)(nk ? nk : 1) * sizeof(uint32_t));
    R->ncol = flint_malloc((size_t)(nk ? nk : 1) * sizeof(uint32_t*));
    R->nlen = flint_malloc((size_t)(nk ? nk : 1) * sizeof(slong));
    size_t bytes = 0;
    /* the structural closure: columns reachable from the kept rows */
    char* need = flint_calloc((size_t)(ncols ? ncols : 1), 1);
    slong* stack = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
    slong sp = 0;
    for (slong i = 0; i < nk; i++) {
        const F4Row* w = red->r + srcrow[piv->n + i];
        slong len = T->elen[w->poly];
        R->kpoly[i] = w->poly;
        R->kcol[i] = flint_malloc((size_t)len * sizeof(uint32_t));
        for (slong t = 0; t < len; t++) {
            slong c = colof[w->mon[t]];
            R->kcol[i][t] = (uint32_t)c;
            if (!need[c]) { need[c] = 1; stack[sp++] = c; }
        }
        const uint32_t* nc = X->col[piv->n + i];
        R->klead[i] = nc[0];
        R->nlen[i] = X->len[piv->n + i];
        R->ncol[i] = tr_dup(nc, (size_t)R->nlen[i] * sizeof(uint32_t));
        bytes += (size_t)(len + R->nlen[i]) * sizeof(uint32_t) + 2 * sizeof(slong) + 2 * sizeof(void*);
    }
    while (sp > 0) {
        slong c = stack[--sp];
        slong k = X->prow[c];
        if (k < 0 || k >= piv->n) continue;             /* not a reducer row's column */
        for (slong t = 1; t < X->len[k]; t++) {
            slong cc = X->col[k][t];
            if (!need[cc]) { need[cc] = 1; stack[sp++] = cc; }
        }
    }
    slong np = 0;
    for (slong k = 0; k < piv->n; k++) if (need[X->col[k][0]]) np++;
    R->npiv = np;
    R->ppoly = flint_malloc((size_t)(np ? np : 1) * sizeof(slong));
    R->pcol = flint_malloc((size_t)(np ? np : 1) * sizeof(uint32_t*));
    R->pcmax = flint_malloc((size_t)(np ? np : 1) * sizeof(slong));
    np = 0;
    for (slong k = 0; k < piv->n; k++) {
        if (!need[X->col[k][0]]) continue;
        R->ppoly[np] = piv->r[k].poly;
        R->pcol[np] = piv->r[k].col; piv->r[k].col = NULL;      /* taken */
        R->pcmax[np] = X->cmax[k];
        bytes += (size_t)X->len[k] * sizeof(uint32_t) + 2 * sizeof(slong) + sizeof(void*);
        np++;
    }
    flint_free(need); flint_free(stack);
    tr_charge(T, bytes);
}

/* G3.6: a round's linear algebra at p = 2 on bit rows (gb_gf2_matrix) in
 * place of phases 1 and 2 below: the same new pivots -- the reduced echelon
 * form of the S-rows' remainders is unique -- numbered from *npv on as
 * f4_echelon_d numbers them, monic (every coefficient 1).  Returns 1, 0 on
 * the deadline, -1 when not taken (p != 2, MATHILDA_GB_GF2=off, a trace
 * being learned, or past the bit rows' size cap). */
static int f4_round_gf2(F4* S, GbMat* X, const F4Rows* red, const slong* colof, slong ncols,
                        ulong** ncf, char* owned, slong* srcrow, slong* npv) {
    if (S->mod.n != 2 || S->T || !gb_gf2_matrix_on()) return -1;
    slong na = 0;                       /* the pivot block: the reducer rows' columns */
    while (na < ncols && X->prow[na] >= 0) na++;
    uint32_t** rcol = flint_malloc((size_t)(red->n ? red->n : 1) * sizeof(uint32_t*));
    slong* rlen = flint_malloc((size_t)(red->n ? red->n : 1) * sizeof(slong));
    slong src = 0;                      /* the new rows' sugar: the round's largest */
    for (slong k = 0; k < red->n; k++) {
        const F4Row* w = red->r + k;
        rlen[k] = S->B[w->poly].len;
        rcol[k] = flint_malloc((size_t)rlen[k] * sizeof(uint32_t));
        for (slong t = 0; t < rlen[k]; t++) rcol[k][t] = (uint32_t)colof[w->mon[t]];
        if (w->sugar > red->r[src].sugar) src = k;
    }
    slong nnew = 0; uint32_t** ncol = NULL; slong* nlen = NULL;
    int r = gb_gf2_matrix(ncols, na, X->prow, X->col, X->len, red->n, rcol, rlen, 1, &nnew, &ncol, &nlen);
    for (slong k = 0; k < red->n; k++) flint_free(rcol[k]);
    flint_free(rcol); flint_free(rlen);
    if (r != 1) return r;
    for (slong i = 0; i < nnew; i++) {
        slong np = (*npv)++, len = nlen[i];
        X->col[np] = ncol[i]; X->len[np] = len; X->cmax[np] = ncol[i][len - 1];
        ncf[np] = flint_malloc((size_t)len * sizeof(ulong));
        X->cf32[np] = flint_malloc((size_t)len * sizeof(uint32_t));
        for (slong t = 0; t < len; t++) { ncf[np][t] = 1; X->cf32[np][t] = 1; }
        X->cf[np] = ncf[np];
        owned[np] = 2;
        srcrow[np] = src;
        X->prow[ncol[i][0]] = np;
    }
    flint_free(ncol); flint_free(nlen);
    return 1;
}

/* One F4 round over the pairs sel[0..ns).  New elements are added to S.
 * Returns 1, 0 on the deadline. */
static int f4_round(F4* S, const F4Pair* sel, slong ns) {
    int ph0 = gbp_switch(GBP_SYM_OTHER);
    F4Rows piv = {0}, red = {0};
    /* the monomial -> pivot row table, by monomial id (grown as ids appear) */
    slong pcap = S->M.n + 1024;
    slong* pivot_of = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong k = 0; k < pcap; k++) pivot_of[k] = -2;      /* -2: unseen */
    int ok = 1;
#define SEEN_GROW(id) do { \
        if ((id) >= pcap) { \
            slong nc = 2 * pcap + (id); \
            pivot_of = flint_realloc(pivot_of, (size_t)nc * sizeof(slong)); \
            for (slong z = pcap; z < nc; z++) pivot_of[z] = -2; \
            pcap = nc; \
        } } while (0)
    /* every monomial of the matrix is a column: todo lists them as seen */
    slong* todo = NULL; slong ntodo = 0, ctodo = 0;
#define TODO_PUSH(id) do { \
        if (ntodo == ctodo) { ctodo = ctodo ? 2 * ctodo : 1024; \
            todo = flint_realloc(todo, (size_t)ctodo * sizeof(slong)); } \
        todo[ntodo++] = (id); } while (0)
    /* the halves of the pairs: the first to reach an lcm is its pivot row.
     * The S-rows met so far are hashed by (element, multiplier), so a
     * duplicate is found in O(1): the scan over every earlier S-row it
     * replaced was quadratic in the round's pairs (visible on mq) */
    slong dcap = 16;
    while (dcap < 4 * ns) dcap *= 2;
    slong* dtab = flint_calloc((size_t)dcap, sizeof(slong));    /* red row + 1, 0 empty */
    for (slong k = 0; k < ns; k++) {
        const F4Pair* q = sel + k;
        slong ij[2] = {q->i, q->j};
        for (int h = 0; h < 2; h++) {
            slong g = ij[h];
            slong mult = gbm_div(&S->M, q->lcm, S->B[g].mon[0]);
            ulong sug = S->sugar[g] + S->M.deg[mult];
            SEEN_GROW(q->lcm);
            if (pivot_of[q->lcm] == -2) TODO_PUSH(q->lcm);
            if (pivot_of[q->lcm] < 0) {
                rows_push(&piv, g, mult, sug);
                pivot_of[q->lcm] = piv.n - 1;
            } else {
                /* a duplicate of a pivot or reducible row is skipped */
                int dup = 0;
                F4Row* pr = piv.r + pivot_of[q->lcm];
                if (pr->poly == g && pr->mult == mult) dup = 1;
                ulong hs = ((ulong)g * UWORD(0x9E3779B97F4A7C15) ^ (ulong)mult * UWORD(0xC2B2AE3D27D4EB4F));
                ulong s0 = (hs ^ (hs >> 29)) & (ulong)(dcap - 1);
                while (!dup && dtab[s0]) {
                    const F4Row* t = red.r + dtab[s0] - 1;
                    dup = t->poly == g && t->mult == mult;
                    s0 = (s0 + 1) & (ulong)(dcap - 1);
                }
                if (!dup) {
                    rows_push(&red, g, mult, sug);
                    dtab[s0] = red.n;                   /* at most 2 ns rows: load <= 1/2 */
                }
            }
        }
    }
    flint_free(dtab);
    /* symbolic preprocessing: a reducer for every reducible monomial */
    for (int pass = 0; pass < 2; pass++) {
        F4Rows* R = pass ? &red : &piv;
        for (slong k = 0; k < R->n; k++) {
            row_monomials(S, R->r + k);
            const F4Poly* f = S->B + R->r[k].poly;
            for (slong t = 0; t < f->len; t++) {
                slong m = R->r[k].mon[t];
                SEEN_GROW(m);
                if (pivot_of[m] == -2) { pivot_of[m] = -1; TODO_PUSH(m); }
            }
        }
    }
    for (slong a = 0; a < ntodo; a++) {
        if ((a & 255) == 255 && tc_deadline_passed()) { ok = 0; break; }
        slong m = todo[a];
        if (pivot_of[m] >= 0) continue;
        gbp_switch(GBP_SYM_SEARCH);
        slong g = f4_reducer(S, m);
        gbp_switch(GBP_SYM_OTHER);
        if (g < 0) continue;
        slong mult = gbm_div(&S->M, m, S->B[g].mon[0]);
        rows_push(&piv, g, mult, 0);
        pivot_of[m] = piv.n - 1;
        F4Row* w = piv.r + piv.n - 1;
        row_monomials(S, w);
        const F4Poly* f = S->B + g;
        for (slong t = 1; t < f->len; t++) {
            slong mm = w->mon[t];
            SEEN_GROW(mm);
            if (pivot_of[mm] == -2) { pivot_of[mm] = -1; TODO_PUSH(mm); }
        }
    }
    slong ncols = ntodo;
    slong* colmon = todo; todo = NULL;          /* the column monomials */
    slong* colof = NULL;                        /* monomial id -> column */
    ulong* acc = NULL;                          /* dense accumulator (1 or 2 words per column) */
    GbMat X; memset(&X, 0, sizeof X);
    char* owned = NULL;     /* 1: the round allocated col; 2: also cf/cf32 (a new pivot) */
    ulong** ncf = NULL;     /* a new pivot's full-word coefficients */
    slong* srcrow = NULL; slong* nlist = NULL; slong nn = 0;
    slong npv = 0;
    if (!ok) goto out;
    gbp_switch(GBP_ASSEMBLY);
    {
        slong* tmp = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
        gbm_sort(&S->M, colmon, ncols, tmp);
        /* the Faugere-Lachartre split: the pivot columns (a reducer row leads
         * there: the A|B rows) first, then the others, each in the order.  A
         * reducer row's other entries lie right of its leading column either
         * way, so the elimination is the same; but an S-row is done with the
         * pivot block at its end, its remainder and every new pivot live in
         * the non-pivot block alone, and the reduced echelon form below runs
         * on that block only */
        slong na = 0, nb2 = 0;
        for (slong c = 0; c < ncols; c++) if (pivot_of[colmon[c]] >= 0) na++;
        for (slong c = 0; c < ncols; c++) {
            slong m = colmon[c];
            if (pivot_of[m] >= 0) tmp[nb2++] = m;
        }
        for (slong c = 0; c < ncols; c++) {
            slong m = colmon[c];
            if (pivot_of[m] < 0) tmp[nb2++] = m;
        }
        memcpy(colmon, tmp, (size_t)ncols * sizeof(slong));
        (void)na;
        flint_free(tmp);
    }
    colof = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong c = 0; c < ncols; c++) colof[colmon[c]] = c;
    /* pivots by column: the reducer rows, then reduced S-rows join.  Columns
     * and (p < 2^32) coefficients are 32-bit words: the elimination streams
     * through a pivot row's two arrays, so their width is its memory traffic */
    gb_mat_set_mod(&X, S->mod, S->small);
    X.prow = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
    for (slong c = 0; c < ncols; c++) X.prow[c] = -1;
    slong cpv = piv.n + red.n + 1;
    X.cf32 = flint_calloc((size_t)cpv, sizeof(uint32_t*));
    X.cf = flint_calloc((size_t)cpv, sizeof(ulong*));
    X.col = flint_malloc((size_t)cpv * sizeof(uint32_t*));
    X.len = flint_malloc((size_t)cpv * sizeof(slong));
    X.cmax = flint_malloc((size_t)cpv * sizeof(slong));
    owned = flint_calloc((size_t)cpv, 1);
    ncf = flint_calloc((size_t)cpv, sizeof(ulong*));
    srcrow = flint_malloc((size_t)cpv * sizeof(slong));
    nlist = flint_malloc((size_t)cpv * sizeof(slong));
    for (slong k = 0; k < piv.n; k++) {
        F4Row* w = piv.r + k;
        const F4Poly* f = S->B + w->poly;
        w->col = flint_malloc((size_t)f->len * sizeof(uint32_t));
        slong cm = 0;
        for (slong t = 0; t < f->len; t++) {
            w->col[t] = (uint32_t)colof[w->mon[t]];
            if ((slong)w->col[t] > cm) cm = w->col[t];
        }
        X.cmax[npv] = cm;
        X.cf32[npv] = f->cf32; X.cf[npv] = f->cf;
        X.col[npv] = w->col; X.len[npv] = f->len;
        X.prow[w->col[0]] = npv++;
    }
    /* their dense tails: each reducer row meets many S-rows */
    gb_mat_tails_alloc(&X, cpv);
    for (slong k = 0; k < piv.n; k++) gb_mat_tail(&X, k);
    /* The S-rows, in two phases (the Faugere-Lachartre order, as msolve's):
     *  1. each S-row reduced by the known pivots alone -- the reducer rows,
     *     which lead every column of the pivot block -- leaving it in the
     *     non-pivot block (the D rows).  The rows are independent: they run
     *     on worker threads (f4_red_task), each into a private accumulator;
     *  2. the D rows, in their order, by the pivots found among them so far
     *     (serial; the dense kernel of gb_mat_dense when it applies).
     * A row is nonzero after 2 exactly when it is after the sequential
     * "known pivots and every earlier new pivot" reduction, with the same
     * leading column; the reduced echelon form below is unique.  So the
     * round's new elements are the same, in the same order, whatever the
     * number of threads. */
    if (gbp_on) {
        int64_t nz = 0;
        for (slong k = 0; k < piv.n; k++) nz += X.len[k];
        for (slong k = 0; k < red.n; k++) nz += S->B[red.r[k].poly].len;
        GBP_COUNT(GBC_ROUNDS, 1); GBP_COUNT(GBC_RROWS, piv.n); GBP_COUNT(GBC_SROWS, red.n);
        GBP_COUNT(GBC_COLS, ncols); GBP_COUNT(GBC_NNZ, nz);
        if (ncols > gbp_cnt[GBC_MAXCOLS]) { gbp_cnt[GBC_MAXCOLS] = ncols; gbp_cnt[GBC_MAXROWS] = piv.n + red.n; }
        if (gbp_verbose())
            fprintf(stderr, "  F4 round: deg %lu, %ld pairs, %ld reducer + %ld S-rows x %ld cols, %lld entries\n",
                    (unsigned long)sel[0].deg, (long)ns, (long)piv.n, (long)red.n, (long)ncols, (long long)nz);
    }
    gbp_switch(GBP_RED_SPARSE);
    F4RedJob J;
    J.X = &X; J.S = S; J.red = &red; J.colof = colof; J.ncols = ncols; J.expired = 0; J.sparse = 0;
    J.dcf = flint_calloc((size_t)(red.n ? red.n : 1), sizeof(ulong*));
    J.dcol = flint_calloc((size_t)(red.n ? red.n : 1), sizeof(uint32_t*));
    J.dlen = flint_calloc((size_t)(red.n ? red.n : 1), sizeof(slong));
    double nnzA = 0.0;
    for (slong k = 0; k < npv; k++) nnzA += (double)X.len[k];
    /* p = 2: bit rows (G3.6), unless the matrix is so sparse that a bit row
     * (ncols / 64 words per update) costs more than the sparse rows with the
     * heap (sr-12 mod 2: reducer rows of about 60 entries over 92,000
     * columns, 11.2 s on bit rows against 7.2 s) */
    int g2 = nnzA * 256.0 < (double)npv * (double)ncols ? -1
           : f4_round_gf2(S, &X, &red, colof, ncols, ncf, owned, srcrow, &npv);   /* -1: not taken */
    if (g2 < 0) {
        /* the cost, in multiply-adds: measured, an S-row meets about half of
         * the pivot block's entries (katsura-9 mod p: 327M against 0.65 x
         * rows x entries) */
        /* very sparse (pivot rows of a few entries over many columns): the
         * heap path, which visits only the columns a row touches.
         * MATHILDA_GB_SPARSE_RED=off keeps the dense scan (A/B) */
        {
            const char* e = getenv("MATHILDA_GB_SPARSE_RED");
            int off = e && strcmp(e, "off") == 0;
            J.sparse = !off && npv > 0 && nnzA * 64.0 < (double)npv * (double)ncols;
        }
        double work = f4_threads_on() ? 0.5 * (double)red.n * nnzA : 0.0;
        if (mp_parallel_for(f4_red_task, &J, red.n, work) > 1) f4_par_rounds++;
    }
    if (J.expired || tc_deadline_passed()) ok = 0;
    acc = flint_calloc((size_t)(2 * (ncols ? ncols : 1)), sizeof(ulong));
    if (gbp_on) {
        slong nd = 0;
        for (slong k = 0; k < red.n; k++) if (J.dlen[k]) nd++;
        GBP_COUNT(GBC_DROWS, nd);
    }
    gbp_switch(GBP_RED_DENSE);
    if (g2 >= 0) { if (!g2) ok = 0; }
    else if (ok && f4_echelon_d(S->mod, &X, acc, J.dcf, J.dcol, J.dlen, red.n, ncols, NULL,
                                ncf, owned, srcrow, nlist, &nn, &npv) <= 0) ok = 0;
    gbp_switch(GBP_CLEANUP);
    if (ok && S->T && !S->T->dead) f4_record_round(S->T, &piv, &red, &X, colof, ncols, srcrow, npv);
    for (slong k = 0; k < red.n; k++) { flint_free(J.dcf[k]); flint_free(J.dcol[k]); }
    flint_free(J.dcf); flint_free(J.dcol); flint_free(J.dlen);
    GBP_COUNT(GBC_NEW, npv - piv.n);
    GBP_COUNT(GBC_ZERO, red.n - (npv - piv.n));
    /* the new basis elements, in the order they were found */
    if (ok) {
        for (slong k = piv.n; k < npv; k++) {
            F4Poly nf; nf.len = X.len[k];
            nf.mon = flint_malloc((size_t)nf.len * sizeof(slong));
            nf.cf = ncf[k]; nf.cf32 = X.cf32[k];
            for (slong t = 0; t < nf.len; t++) nf.mon[t] = colmon[X.col[k][t]];
            ulong sug = red.r[srcrow[k]].sugar;
            if (S->M.deg[nf.mon[0]] > sug) sug = S->M.deg[nf.mon[0]];
            owned[k] = 1;                       /* cf, cf32 now the basis element's */
            f4_add(S, &nf, sug);
        }
    }
out:
    gbp_switch(GBP_CLEANUP);
    for (slong k = 0; k < npv; k++) {
        if (owned[k]) flint_free(X.col[k]);
        if (owned[k] == 2) { flint_free(ncf[k]); flint_free(X.cf32[k]); }
    }
    flint_free(owned); flint_free(ncf); flint_free(srcrow); flint_free(nlist);
    flint_free(X.prow); flint_free(X.cf32); flint_free(X.cf); flint_free(X.col); flint_free(X.len);
    flint_free(X.cmax);
    gb_mat_tails_free(&X, piv.n);
    for (slong k = 0; k < piv.n; k++) { flint_free(piv.r[k].col); flint_free(piv.r[k].mon); }
    for (slong k = 0; k < red.n; k++) { flint_free(red.r[k].col); flint_free(red.r[k].mon); }
    flint_free(piv.r); flint_free(red.r);
    flint_free(pivot_of); flint_free(todo); flint_free(colmon); flint_free(colof);
    flint_free(acc);
    gbp_switch(ph0);
#undef SEEN_GROW
#undef TODO_PUSH
    return ok;
}

/* ------------------------------------------------------------------ */
/*  The reduced basis                                                  */
/* ------------------------------------------------------------------ */

/* Tail-reduce the minimal basis sel[0..ns) (ascending by leading monomial)
 * in place: each element by the ones before it, which are already reduced,
 * so every reducer is final.  A heap of monomial ids and a coefficient per
 * id: no FLINT division (whose stack use does not suit worker threads). */
static int f4_interreduce_heap(F4* S, const slong* sel, slong ns) {
    ulong* coef = NULL; char* inh = NULL; slong ccap = 0;
    /* the reducer of monomial m among sel[0..iscan[m]): ibest[m] (a position
     * in sel, -1 none) -- the tails share most of their monomials (the
     * staircase), so each is searched for once, then only over the elements
     * reduced since */
    slong* ibest = NULL; slong* iscan = NULL;
    ulong* smask = flint_malloc((size_t)(ns ? ns : 1) * sizeof(ulong));
    for (slong b = 0; b < ns; b++) smask[b] = S->M.mask[S->B[sel[b]].mon[0]];
    GbmHeap H = {0};
    GbmVec u; gbm_vec_init(&S->M, &u);
    int ok = 1;
    /* learning: the steps of each element's reduction (the trace's finish) */
    GbF4Trace* T = (S->T && !S->T->dead) ? S->T : NULL;
    if (T) {
        T->nsel = ns;
        T->sel = tr_dup(sel, (size_t)ns * sizeof(slong));
        T->omon = flint_calloc((size_t)(ns ? ns : 1), sizeof(slong*));
        T->olen = flint_calloc((size_t)(ns ? ns : 1), sizeof(slong));
        T->nstep = flint_calloc((size_t)(ns ? ns : 1), sizeof(slong));
        T->sm = flint_calloc((size_t)(ns ? ns : 1), sizeof(slong*));
        T->sb = flint_calloc((size_t)(ns ? ns : 1), sizeof(slong*));
        T->sp = flint_calloc((size_t)(ns ? ns : 1), sizeof(slong*));
    }
    slong tsc = 0, tpc = 0, tpn = 0;     /* the current element's step / product capacities */
#define GROWC(id) do { if ((id) >= ccap) { slong nc = 2 * (id) + 1024; \
        coef = flint_realloc(coef, (size_t)nc * sizeof(ulong)); inh = flint_realloc(inh, (size_t)nc); \
        ibest = flint_realloc(ibest, (size_t)nc * sizeof(slong)); iscan = flint_realloc(iscan, (size_t)nc * sizeof(slong)); \
        memset(coef + ccap, 0, (size_t)(nc - ccap) * sizeof(ulong)); memset(inh + ccap, 0, (size_t)(nc - ccap)); \
        for (slong z_ = ccap; z_ < nc; z_++) { ibest[z_] = -1; iscan[z_] = 0; } \
        ccap = nc; } } while (0)
    for (slong a = 0; a < ns && ok; a++) {
        if ((a & 15) == 15 && tc_deadline_passed()) { ok = 0; break; }
        F4Poly* f = S->B + sel[a];
        slong rlen = 0, rcap = f->len;
        slong* rm = flint_malloc((size_t)rcap * sizeof(slong));
        ulong* rc = flint_malloc((size_t)rcap * sizeof(ulong));
        rm[rlen] = f->mon[0]; rc[rlen] = f->cf[0]; rlen++;
        tsc = tpc = tpn = 0;
        for (slong t = 1; t < f->len; t++) {
            GROWC(f->mon[t]);
            coef[f->mon[t]] = f->cf[t];
            inh[f->mon[t]] = 1;
            gbm_heap_push(&H, &S->M, f->mon[t]);
        }
        while (H.n) {
            slong m = gbm_heap_pop(&H, &S->M);
            inh[m] = 0;
            ulong c = coef[m]; coef[m] = 0;
            if (!c) continue;
            /* a reducer among the earlier (reduced) elements: the shortest */
            slong gb = ibest[m];
            ulong mm = S->M.mask[m];
            for (slong b = iscan[m]; b < a; b++) {
                if (smask[b] & ~mm) continue;
                const F4Poly* h = S->B + sel[b];
                if (gb >= 0 && h->len >= S->B[sel[gb]].len) continue;
                if (gbm_divides(&S->M, h->mon[0], m)) gb = b;
            }
            ibest[m] = gb; iscan[m] = a;
            slong g = gb < 0 ? -1 : sel[gb];
            if (g < 0) {                                /* irreducible: in the result */
                if (rlen == rcap) {
                    rcap *= 2;
                    rm = flint_realloc(rm, (size_t)rcap * sizeof(slong));
                    rc = flint_realloc(rc, (size_t)rcap * sizeof(ulong));
                }
                rm[rlen] = m; rc[rlen] = c; rlen++;
                continue;
            }
            const F4Poly* h = S->B + g;
            gbm_vec_quo(&S->M, &u, m, h->mon[0]);
            ulong nc = nmod_neg(c, S->mod);
            if (T) {
                slong s_ = T->nstep[a];
                if (s_ == tsc) {
                    tsc = tsc ? 2 * tsc : 16;
                    T->sm[a] = flint_realloc(T->sm[a], (size_t)tsc * sizeof(slong));
                    T->sb[a] = flint_realloc(T->sb[a], (size_t)tsc * sizeof(slong));
                }
                T->sm[a][s_] = m; T->sb[a][s_] = gb; T->nstep[a] = s_ + 1;
                if (tpn + h->len > tpc) {
                    tpc = 2 * (tpn + h->len) + 64;
                    T->sp[a] = flint_realloc(T->sp[a], (size_t)tpc * sizeof(slong));
                }
            }
            for (slong t = 1; t < h->len; t++) {
                slong mm = gbm_mul_vec(&S->M, h->mon[t], &u);
                if (T) T->sp[a][tpn++] = mm;
                GROWC(mm);
                coef[mm] = nmod_add(coef[mm], nmod_mul(nc, h->cf[t], S->mod), S->mod);
                if (!inh[mm]) { inh[mm] = 1; gbm_heap_push(&H, &S->M, mm); }
            }
        }
        f4_poly_clear(f);
        f->len = rlen; f->mon = rm; f->cf = rc; f->cf32 = NULL;
        if (T) {
            T->omon[a] = tr_dup(rm, (size_t)rlen * sizeof(slong));
            T->olen[a] = rlen;
            tr_charge(T, (size_t)(rlen + 2 * T->nstep[a] + tpn) * sizeof(slong));
        }
    }
    if (!ok) {                                          /* leave nothing behind */
        while (H.n) { slong m = gbm_heap_pop(&H, &S->M); coef[m] = 0; inh[m] = 0; }
    }
#undef GROWC
    flint_free(coef); flint_free(inh); flint_free(H.a); gbm_vec_clear(&u);
    flint_free(ibest); flint_free(iscan); flint_free(smask);
    return ok;
}

/* The final interreduction as ONE matrix (G3.8, msolve's "reduce final
 * basis").  The minimal basis sel[0..ns) is a Groebner basis with distinct
 * leading monomials, so the reduced form of element g is
 *     LM(g) + NF(tail(g)),
 * the normal form being unique whatever reducers produce it.  So:
 *  1. SYMBOLIC PREPROCESSING: the columns are the monomials of the tails
 *     and, to closure, of the reducer rows: every column some leading
 *     monomial divides gets a pivot row -- the element itself when the column
 *     is its leading monomial (a minimal basis: no other leading monomial
 *     divides it), else u b for the shortest such element b.
 *  2. Each element's TAIL is loaded and reduced by those pivot rows, column
 *     by column from the left (gb_mat_reduce): what survives lies in the
 *     columns no leading monomial divides, i.e. it is the normal form.
 * The pivot rows are never changed, so the rows are independent: they run on
 * the mp_parallel_for pool, each into its own accumulator, and the result is
 * the same for any number of threads.  The matrix is the F4 kernel's
 * (gb_f4_internal.h).
 *
 * Against the heap path (f4_interreduce_heap, the path before G3.8): it reduced the
 * elements in ascending order, each popped monomial a heap pop (gbm_cmp per
 * level), a reducer search, a product per reducer term interned through the
 * hash table and an nmod_mul per term -- one product per entry, recomputed
 * for every element that met the same reducer.  Here each reducer row's
 * monomials are interned once, and an entry costs one 32-bit multiply-add in
 * the accumulator.
 *
 * 1, or 0 on the deadline (everything freed, the basis untouched). */
typedef struct {
    const GbMat* X; slong ncols;
    const slong* bfirst;    /* by element: the first column of its tail, -1 none */
    const slong* lcol;      /* by element: its leading column */
    const slong* npc; slong nnp;    /* the columns without a pivot, ascending */
    ulong** rcf; uint32_t** rcol; slong* rlen;     /* the reduced elements */
    volatile int expired;
} F4IrJob;

static void f4_ir_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    F4IrJob* J = vctx;
    const GbMat* X = J->X;
    slong st = X->small ? 1 : 2;
    ulong* acc = flint_calloc((size_t)(2 * (J->ncols ? J->ncols : 1)), sizeof(ulong));
    for (int64_t a = lo; a < hi; a++) {
        if (((a - lo) & 15) == 15 && (J->expired || tc_deadline_passed())) { J->expired = 1; break; }
        slong first = J->bfirst[a];
        slong nnz = 0, last = -1, lead = -1;
        if (first >= 0) {
            /* the tail alone: pivot row a's entries right of its lead */
            const uint32_t* col = X->col[a];
            slong len = X->len[a];
            if (X->small) for (slong t = 1; t < len; t++) acc[col[t]] = X->cf32[a][t];
            else for (slong t = 1; t < len; t++) { acc[2 * col[t]] = X->cf[a][t]; acc[2 * col[t] + 1] = 0; }
            last = X->cmax[a];
            lead = gb_mat_reduce(X, acc, first, &last, &nnz);
        }
        /* every column first..last is now reduced mod p, the pivot columns
         * zero: the survivors, in the columns without a pivot, are the normal
         * form of the tail.  Only those columns are read (noon-8: 1.6k of
         * 15.6k; a scan of every column cost as much as the reduction) */
        ulong* cf = flint_malloc((size_t)(nnz + 1) * sizeof(ulong));
        uint32_t* cl = flint_malloc((size_t)(nnz + 1) * sizeof(uint32_t));
        cf[0] = 1; cl[0] = (uint32_t)J->lcol[a];
        slong q = 1;
        if (lead >= 0) {
            slong lo2 = 0, hi2 = J->nnp;                /* the first non-pivot column >= lead */
            while (lo2 < hi2) { slong mid = (lo2 + hi2) / 2; if (J->npc[mid] < lead) lo2 = mid + 1; else hi2 = mid; }
            for (slong i = lo2; i < J->nnp && J->npc[i] <= last; i++) {
                slong c = J->npc[i];
                ulong x = acc[st * c];
                if (!x) continue;
                acc[st * c] = 0; acc[st * c + st - 1] = 0;
                cf[q] = x; cl[q] = (uint32_t)c; q++;
            }
        }
        J->rcf[a] = cf; J->rcol[a] = cl; J->rlen[a] = q;
    }
    flint_free(acc);
}

/* A candidate reducer: its length and its position in sel. */
typedef struct { slong len, pos; } F4IrKey;
static int f4_ir_key_cmp(const void* x, const void* y) {
    const F4IrKey* a = x; const F4IrKey* b = y;
    if (a->len != b->len) return a->len < b->len ? -1 : 1;
    return a->pos < b->pos ? -1 : a->pos > b->pos;
}

static int f4_interreduce(F4* S, const slong* sel, slong ns) {
    if (ns == 0) return 1;
    int ok = 1;
    /* the pivot rows: 0..ns-1 the elements themselves, then the reducers */
    slong npv = ns, cpv = 2 * ns + 64;
    slong* rpoly = flint_malloc((size_t)cpv * sizeof(slong));     /* row -> element of B */
    slong** rmon = flint_calloc((size_t)cpv, sizeof(slong*));     /* reducer rows' monomials */
    for (slong a = 0; a < ns; a++) rpoly[a] = sel[a];
    /* monomial id -> pivot row (-1: a column with none, -2: unseen) */
    slong pcap = S->M.n + 1024;
    slong* pivot_of = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong k = 0; k < pcap; k++) pivot_of[k] = -2;
    slong* todo = NULL; slong ntodo = 0, ctodo = 0;
#define IR_SEEN(id) do { \
        if ((id) >= pcap) { slong nc_ = 2 * pcap + (id); \
            pivot_of = flint_realloc(pivot_of, (size_t)nc_ * sizeof(slong)); \
            for (slong z_ = pcap; z_ < nc_; z_++) pivot_of[z_] = -2; \
            pcap = nc_; } \
        if (pivot_of[(id)] == -2) { pivot_of[(id)] = -1; \
            if (ntodo == ctodo) { ctodo = ctodo ? 2 * ctodo : 1024; \
                todo = flint_realloc(todo, (size_t)ctodo * sizeof(slong)); } \
            todo[ntodo++] = (id); } } while (0)
    for (slong a = 0; a < ns; a++) {
        const F4Poly* f = S->B + sel[a];
        for (slong t = 0; t < f->len; t++) IR_SEEN(f->mon[t]);
        pivot_of[f->mon[0]] = a;
    }
    /* the candidate reducers shortest first (ties by position): the first
     * whose leading monomial divides a column is its reducer, so the scan
     * stops there instead of running over every element (noon-8: 1338) */
    F4IrKey* key = flint_malloc((size_t)ns * sizeof(F4IrKey));
    for (slong a = 0; a < ns; a++) { key[a].len = S->B[sel[a]].len; key[a].pos = a; }
    qsort(key, (size_t)ns, sizeof(F4IrKey), f4_ir_key_cmp);
    ulong* smask = flint_malloc((size_t)ns * sizeof(ulong));
    slong* slm = flint_malloc((size_t)ns * sizeof(slong));
    for (slong k = 0; k < ns; k++) {
        slm[k] = S->B[sel[key[k].pos]].mon[0];
        smask[k] = S->M.mask[slm[k]];
    }
    /* symbolic preprocessing, to closure */
    GbmVec u; gbm_vec_init(&S->M, &u);
    for (slong i = 0; i < ntodo; i++) {
        if ((i & 255) == 255 && tc_deadline_passed()) { ok = 0; break; }
        slong m = todo[i];
        if (pivot_of[m] >= 0) continue;
        ulong mm = S->M.mask[m];
        slong b = -1;
        for (slong k = 0; k < ns; k++) {
            if (smask[k] & ~mm) continue;
            if (gbm_divides(&S->M, slm[k], m)) { b = key[k].pos; break; }
        }
        if (b < 0) continue;                    /* in the normal form */
        const F4Poly* g = S->B + sel[b];
        gbm_vec_quo(&S->M, &u, m, g->mon[0]);
        if (npv == cpv) {
            cpv *= 2;
            rpoly = flint_realloc(rpoly, (size_t)cpv * sizeof(slong));
            rmon = flint_realloc(rmon, (size_t)cpv * sizeof(slong*));
        }
        slong r = npv++;
        rpoly[r] = sel[b];
        rmon[r] = flint_malloc((size_t)g->len * sizeof(slong));
        rmon[r][0] = m;
        for (slong t = 1; t < g->len; t++) {
            slong mt = gbm_mul_vec(&S->M, g->mon[t], &u);
            rmon[r][t] = mt;
            IR_SEEN(mt);
        }
        pivot_of[m] = r;
    }
#undef IR_SEEN
    gbm_vec_clear(&u); flint_free(smask); flint_free(slm); flint_free(key);
    slong ncols = ntodo;
    slong* colof = NULL;
    GbMat X; memset(&X, 0, sizeof X);
    slong* bfirst = NULL; slong* lcol = NULL;
    slong* npc = NULL; slong nnp = 0;
    F4IrJob J; memset(&J, 0, sizeof J);
    if (!ok) goto out;
    {
        slong* stmp = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
        gbm_sort(&S->M, todo, ncols, stmp);         /* descending: column 0 the largest */
        flint_free(stmp);
    }
    colof = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong c = 0; c < ncols; c++) colof[todo[c]] = c;
    gb_mat_set_mod(&X, S->mod, S->small);
    X.prow = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
    for (slong c = 0; c < ncols; c++) X.prow[c] = -1;
    X.cf32 = flint_calloc((size_t)npv, sizeof(uint32_t*));
    X.cf = flint_calloc((size_t)npv, sizeof(ulong*));
    X.col = flint_calloc((size_t)npv, sizeof(uint32_t*));
    X.len = flint_malloc((size_t)npv * sizeof(slong));
    X.cmax = flint_malloc((size_t)npv * sizeof(slong));
    for (slong r = 0; r < npv; r++) {
        F4Poly* g = S->B + rpoly[r];
        if (S->small && !g->cf32) {             /* the inputs of gb_f4_reduce_nmod */
            g->cf32 = flint_malloc((size_t)g->len * sizeof(uint32_t));
            for (slong t = 0; t < g->len; t++) g->cf32[t] = (uint32_t)g->cf[t];
        }
        const slong* mon = r < ns ? g->mon : rmon[r];
        uint32_t* col = flint_malloc((size_t)g->len * sizeof(uint32_t));
        for (slong t = 0; t < g->len; t++) col[t] = (uint32_t)colof[mon[t]];   /* ascending */
        X.col[r] = col; X.len[r] = g->len; X.cmax[r] = col[g->len - 1];
        X.cf[r] = g->cf; X.cf32[r] = g->cf32;
        X.prow[col[0]] = r;
    }
    bfirst = flint_malloc((size_t)ns * sizeof(slong));
    lcol = flint_malloc((size_t)ns * sizeof(slong));
    double nnzA = 0.0;
    for (slong r = 0; r < npv; r++) nnzA += (double)X.len[r];
    for (slong a = 0; a < ns; a++) { lcol[a] = X.col[a][0]; bfirst[a] = X.len[a] > 1 ? (slong)X.col[a][1] : -1; }
    if (gbp_verbose())
        fprintf(stderr, "  final interreduction: %ld elements + %ld reducer rows x %ld cols, %.0f entries\n",
                (long)ns, (long)(npv - ns), (long)ncols, nnzA);
    npc = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
    for (slong c = 0; c < ncols; c++) if (X.prow[c] < 0) npc[nnp++] = c;
    J.X = &X; J.ncols = ncols; J.bfirst = bfirst; J.lcol = lcol; J.expired = 0;
    J.npc = npc; J.nnp = nnp;
    J.rcf = flint_calloc((size_t)ns, sizeof(ulong*));
    J.rcol = flint_calloc((size_t)ns, sizeof(uint32_t*));
    J.rlen = flint_calloc((size_t)ns, sizeof(slong));
    {
        /* the cost in multiply-adds, as F4's phase 1: a row meets about half
         * of the pivot rows' entries -- a bound; most tails meet far fewer */
        double work = f4_threads_on() ? 0.5 * nnzA * (double)(ns < 64 ? ns : 64) : 0.0;
        mp_parallel_for(f4_ir_task, &J, ns, work);
    }
    if (J.expired || tc_deadline_passed()) ok = 0;
    if (ok) {
        for (slong a = 0; a < ns; a++) {
            F4Poly* f = S->B + sel[a];
            slong q = J.rlen[a];
            slong* mon = flint_malloc((size_t)q * sizeof(slong));
            for (slong t = 0; t < q; t++) mon[t] = todo[J.rcol[a][t]];
            f4_poly_clear(f);
            f->len = q; f->mon = mon; f->cf = J.rcf[a]; f->cf32 = NULL;
            J.rcf[a] = NULL;
        }
    }
out:
    if (J.rcf) for (slong a = 0; a < ns; a++) { flint_free(J.rcf[a]); flint_free(J.rcol[a]); }
    flint_free(J.rcf); flint_free(J.rcol); flint_free(J.rlen);
    if (X.col) for (slong r = 0; r < npv; r++) flint_free(X.col[r]);
    flint_free(X.prow); flint_free(X.cf32); flint_free(X.cf); flint_free(X.col);
    flint_free(X.len); flint_free(X.cmax);
    flint_free(bfirst); flint_free(lcol); flint_free(colof); flint_free(npc);
    for (slong r = ns; r < npv; r++) flint_free(rmon[r]);
    flint_free(rmon); flint_free(rpoly); flint_free(pivot_of); flint_free(todo);
    return ok;
}

/* The interreduction: the matrix (f4_interreduce), or the heap path when
 * MATHILDA_GB_INTERREDUCE=heap (A/B and the tests: the reduced basis is
 * unique, so the two agree).  A learning run (gb_f4_nmod_learn) always takes
 * the heap path: only it records the per-element steps (nstep/sm/sb/sp) that
 * the trace's replayed finish reads.  That is one interreduction per lift, at
 * the learning prime; the replays never run either path. */
static int f4_interreduce_any(F4* S, const slong* sel, slong ns) {
    const char* e = getenv("MATHILDA_GB_INTERREDUCE");
    if (S->T && !S->T->dead) return f4_interreduce_heap(S, sel, ns);
    if (e && strcmp(e, "heap") == 0) return f4_interreduce_heap(S, sel, ns);
    return f4_interreduce(S, sel, ns);
}

/* ------------------------------------------------------------------ */
/*  Driver                                                             */
/* ------------------------------------------------------------------ */

/* 1 when F4 can take F: every exponent fits (below 2^20). */
static int f4_degrees_ok(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx) {
    slong nv = ctx->minfo->nvars;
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
    return 1;
}

static void f4_state_init(F4* S, const nmod_mpoly_ctx_t ctx) {
    memset(S, 0, sizeof *S);
    gbm_init(&S->M, ctx->minfo->nvars, (int)ctx->minfo->ord);
    gb_rows_init(&S->RC);
    S->RC.defer = 1;                /* F4 repeats fewer rows than F5: keep on the second build */
    {
        /* the pair update's sparse form above GB_F4_SPARSE_NV variables;
         * MATHILDA_GB_SPARSE_UPDATE_NV=n moves the threshold (tests: 0
         * runs it everywhere) */
        const char* e = getenv("MATHILDA_GB_SPARSE_UPDATE_NV");
        S->sparse_nv = e && *e ? atol(e) : GB_F4_SPARSE_NV;
    }
    S->mod = ctx->mod;
    S->small = ctx->mod.n < (UWORD(1) << 32);
    S->tmp = flint_malloc((size_t)ctx->minfo->nvars * sizeof(ulong));
}

static void f4_state_clear(F4* S) {
    if (gbp_on) gbm_profile(&S->M);
    for (slong k = 0; k < S->nb; k++) f4_poly_clear(S->B + k);
    flint_free(S->B); flint_free(S->sugar); flint_free(S->active); flint_free(S->P); flint_free(S->PM);
    flint_free(S->tmp); flint_free(S->rbest); flint_free(S->rscan); flint_free(S->lmask); flint_free(S->lx); flint_free(S->divr); flint_free(S->sp); flint_free(S->spo); flint_free(S->spn);
    gb_rows_clear(&S->RC);
    gbm_clear(&S->M);
}

/* F (nonzero) as a monic F4Poly in S's monomial table; *sugar its degree. */
static F4Poly f4_poly_from(F4* S, const nmod_mpoly_struct* F, const nmod_mpoly_ctx_t ctx,
                           ulong* ex, ulong* sugar) {
    int ph = gbp_switch(GBP_CONV);
    F4Poly f; f.len = F->length; f.cf32 = NULL;
    f.mon = flint_malloc((size_t)f.len * sizeof(slong));
    f.cf = flint_malloc((size_t)f.len * sizeof(ulong));
    ulong inv = n_invmod(F->coeffs[0], ctx->mod.n);
    *sugar = 0;
    for (slong t = 0; t < f.len; t++) {
        nmod_mpoly_get_term_exp_ui(ex, F, t, ctx);
        f.mon[t] = gbm_id(&S->M, ex);
        f.cf[t] = nmod_mul(F->coeffs[t], inv, ctx->mod);
        if (S->M.deg[f.mon[t]] > *sugar) *sugar = S->M.deg[f.mon[t]];
    }
    gbp_switch(ph);
    return f;
}

/* The reduced basis of the Groebner basis held by S's active elements: the
 * minimal ones (of equal leading monomials the first stays; a unit alone),
 * ascending, each tail-reduced by the smaller ones, into *G (as gb_f4_nmod).
 * 1, or 0 on the deadline. */
static int f4_finish(F4* S, const nmod_mpoly_ctx_t ctx, nmod_mpoly_struct** G, slong* ng) {
    int ph = gbp_switch(GBP_FINISH);
    {
        /* the leading monomials, their masks and degrees side by side: the
         * scan is quadratic in the elements (an F5 basis: thousands) */
        slong nb = S->nb;
        slong* lm = flint_malloc((size_t)(nb ? nb : 1) * sizeof(slong));
        ulong* lmk = flint_malloc((size_t)(nb ? nb : 1) * sizeof(ulong));
        ulong* ldg = flint_malloc((size_t)(nb ? nb : 1) * sizeof(ulong));
        for (slong k = 0; k < nb; k++) {
            lm[k] = S->B[k].mon[0]; lmk[k] = S->M.mask[lm[k]]; ldg[k] = S->M.deg[lm[k]];
        }
        for (slong k = 0; k < nb; k++) {
            if (!S->active[k]) continue;
            ulong mk = lmk[k], dk = ldg[k];
            for (slong j = 0; j < nb; j++) {
                if (j == k || !S->active[j] || (lmk[j] & ~mk) || ldg[j] > dk) continue;
                if (gbm_divides(&S->M, lm[j], lm[k]) && (lm[j] != lm[k] || j < k)) { S->active[k] = 0; break; }
            }
        }
        flint_free(lm); flint_free(lmk); flint_free(ldg);
    }
    slong unit = -1;
    for (slong k = 0; k < S->nb && unit < 0; k++)
        if (S->active[k] && S->M.deg[S->B[k].mon[0]] == 0) unit = k;
    slong cnt = 0;
    slong* sel = flint_malloc((size_t)(S->nb ? S->nb : 1) * sizeof(slong));
    if (unit >= 0) {                                /* (1): the constant, monic */
        S->B[unit].len = 1;
        sel[cnt++] = unit;
    } else
        for (slong k = 0; k < S->nb; k++) if (S->active[k]) sel[cnt++] = k;
    /* ascending by leading monomial (distinct: a total order), by a merge
     * sort of the leading monomials -- an insertion sort was quadratic */
    if (cnt > 1) {
        slong* lm = flint_malloc((size_t)cnt * sizeof(slong));
        slong* tmp = flint_malloc((size_t)cnt * sizeof(slong));
        slong* elt = flint_malloc((size_t)S->M.n * sizeof(slong));   /* leading monomial -> element */
        for (slong a = 0; a < cnt; a++) { lm[a] = S->B[sel[a]].mon[0]; elt[lm[a]] = sel[a]; }
        gbm_sort(&S->M, lm, cnt, tmp);                                /* descending */
        for (slong a = 0; a < cnt; a++) sel[a] = elt[lm[cnt - 1 - a]];
        flint_free(lm); flint_free(tmp); flint_free(elt);
    }
    int ok = f4_interreduce_any(S, sel, cnt);
    gbp_switch(GBP_CONV);
    if (ok) {
        *G = flint_malloc((size_t)(cnt ? cnt : 1) * sizeof(nmod_mpoly_struct));
        for (slong a = 0; a < cnt; a++) {
            nmod_mpoly_struct* g = *G + a;
            nmod_mpoly_init(g, ctx);
            const F4Poly* f = S->B + sel[a];
            for (slong t = 0; t < f->len; t++) {            /* descending: no sort */
                gbm_exp(&S->M, f->mon[t], S->tmp);
                nmod_mpoly_push_term_ui_ui(g, f->cf[t], S->tmp, ctx);
            }
        }
        *ng = cnt;
    }
    flint_free(sel);
    gbp_switch(ph);
    return ok;
}

int gb_f4_nmod(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
               nmod_mpoly_struct** G, slong* ng, int* expired) {
    return gb_f4_nmod_seeded(NULL, 0, F, n, ctx, G, ng, expired);
}

static int f4_run(const nmod_mpoly_struct* Gs, slong ns,
                  const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                  nmod_mpoly_struct** G, slong* ng, int* expired, ulong* trace, GbF4Trace** Tout);

int gb_f4_nmod_seeded(const nmod_mpoly_struct* Gs, slong ns,
                      const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** G, slong* ng, int* expired) {
    return f4_run(Gs, ns, F, n, ctx, G, ng, expired, NULL, NULL);
}

int gb_f4_nmod_traced(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** G, slong* ng, int* expired, ulong* trace) {
    return f4_run(NULL, 0, F, n, ctx, G, ng, expired, trace, NULL);
}

/* The trace's size cap: MATHILDA_GB_TRACE_MB (default 1024). */
static size_t f4_trace_cap(void) {
    const char* e = getenv("MATHILDA_GB_TRACE_MB");
    long mb = e ? atol(e) : 1024;
    if (mb < 0) mb = 0;
    return (size_t)mb << 20;
}

/* The output elements' packed exponents (GbF4Trace.oexp). */
static void f4_trace_pack_output(GbF4Trace* T, const nmod_mpoly_ctx_t ctx) {
    slong nv = T->nv;
    T->obits = flint_malloc((size_t)(T->nsel ? T->nsel : 1) * sizeof(flint_bitcnt_t));
    T->oexp = flint_calloc((size_t)(T->nsel ? T->nsel : 1), sizeof(ulong*));
    size_t bytes = 0;
    for (slong a = 0; a < T->nsel; a++) {
        flint_bitcnt_t bits = MPOLY_MIN_BITS;
        for (slong t = 0; t < T->olen[a]; t++) {
            flint_bitcnt_t b = mpoly_fix_bits(mpoly_exp_bits_required_ui(T->ex + T->omon[a][t] * nv, ctx->minfo),
                                              ctx->minfo);
            if (b > bits) bits = b;
        }
        slong N = mpoly_words_per_exp(bits, ctx->minfo);
        T->obits[a] = bits;
        T->oexp[a] = flint_malloc((size_t)(N * (T->olen[a] ? T->olen[a] : 1)) * sizeof(ulong));
        for (slong t = 0; t < T->olen[a]; t++)
            mpoly_set_monomial_ui(T->oexp[a] + N * t, T->ex + T->omon[a][t] * nv, bits, ctx->minfo);
        bytes += (size_t)(N * T->olen[a]) * sizeof(ulong);
    }
    tr_charge(T, bytes);
}

int gb_f4_nmod_learn(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                     nmod_mpoly_struct** G, slong* ng, int* expired, GbF4Trace** T) {
    *T = NULL;
    return f4_run(NULL, 0, F, n, ctx, G, ng, expired, NULL, T);
}

static int f4_run(const nmod_mpoly_struct* Gs, slong ns,
                  const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                  nmod_mpoly_struct** G, slong* ng, int* expired, ulong* trace, GbF4Trace** Tout) {
    *expired = 0; *G = NULL; *ng = 0;
    if (!f4_enabled()) return 0;
    slong nv = ctx->minfo->nvars;
    if (nv < 1 || !f4_degrees_ok(F, n, ctx) || !f4_degrees_ok(Gs, ns, ctx)) return 0;
    if (!Tout && !trace && ns == 0) {
        /* G3.6: over GF(2) with the field equations, the boolean engine */
        int b = gb_gf2_boolean(F, n, ctx, G, ng, expired);
        if (b >= 0) { if (b) f4_hits++; return b; }
    }
    F4 S; f4_state_init(&S, ctx);
    if (Tout && ns == 0) {                          /* learning (never seeded) */
        S.T = flint_calloc(1, sizeof(GbF4Trace));
        S.T->nv = nv; S.T->ord = (int)ctx->minfo->ord; S.T->nF = n;
        S.T->cap = f4_trace_cap();
        S.T->in_idx = flint_malloc((size_t)(n ? n : 1) * sizeof(slong));
    }
    if (gbp_census()) gbp_census_reset();
    ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
    /* the seed: a Groebner basis already, so its own S-pairs reduce to zero
     * and none is formed (Buchberger's criterion holds for them); its
     * minimal elements are the active ones the later pairs are formed with */
    for (slong i = 0; i < ns; i++) {
        if (!Gs[i].length) continue;
        ulong sug;
        F4Poly f = f4_poly_from(&S, Gs + i, ctx, ex, &sug);
        if (S.nb == S.cb) {
            S.cb = S.cb ? 2 * S.cb : 32;
            S.B = flint_realloc(S.B, (size_t)S.cb * sizeof(F4Poly));
            S.sugar = flint_realloc(S.sugar, (size_t)S.cb * sizeof(ulong));
            S.active = flint_realloc(S.active, (size_t)S.cb);
            S.lmask = flint_realloc(S.lmask, (size_t)S.cb * sizeof(ulong));
        }
        slong h = S.nb++;
        S.B[h] = f; S.sugar[h] = sug; S.active[h] = 1;
        S.lmask[h] = S.M.mask[f.mon[0]];
        if (S.small) {
            S.B[h].cf32 = flint_malloc((size_t)f.len * sizeof(uint32_t));
            for (slong t = 0; t < f.len; t++) S.B[h].cf32[t] = (uint32_t)f.cf[t];
        }
    }
    for (slong k = 0; k < S.nb; k++)
        for (slong j = 0; j < S.nb && S.active[k]; j++) {
            if (j == k || !S.active[j]) continue;
            slong lj = S.B[j].mon[0], lk = S.B[k].mon[0];
            if (gbm_divides(&S.M, lj, lk) && (lj != lk || j < k)) S.active[k] = 0;
        }
    /* the inputs, monic; each is its own row set of degree 0 pairs: they are
     * added directly (the first rounds reduce them against each other; a
     * duplicate leading monomial is reduced through a pair whose lcm is the
     * monomial itself) */
    for (slong i = 0; i < n; i++) {
        if (!F[i].length) continue;
        ulong sug;
        F4Poly f = f4_poly_from(&S, F + i, ctx, ex, &sug);
        if (S.T) S.T->in_idx[S.T->nin++] = i;
        f4_add(&S, &f, sug);
    }
    int ok = 1;
    while (S.np > 0) {
        if (tc_deadline_passed()) { ok = 0; break; }
        /* a unit element: the ideal is (1) */
        int unit = 0;
        for (slong k = 0; k < S.nb && !unit; k++) unit = S.active[k] && S.M.deg[S.B[k].mon[0]] == 0;
        if (unit) break;
        int ph = gbp_switch(GBP_PAIRS);
        ulong dmin = S.P[0].deg;
        for (slong k = 1; k < S.np; k++) if (S.P[k].deg < dmin) dmin = S.P[k].deg;
        slong ns = 0;
        F4Pair* sel = flint_malloc((size_t)S.np * sizeof(F4Pair));
        slong w = 0;
        for (slong k = 0; k < S.np; k++) {
            if (S.P[k].deg == dmin) sel[ns++] = S.P[k];
            else { S.PM[w] = S.PM[k]; S.P[w++] = S.P[k]; }
        }
        S.np = w;
        gbp_switch(ph);
        ok = f4_round(&S, sel, ns);
        flint_free(sel);
        if (!ok) break;
    }
    if (ok) ok = f4_finish(&S, ctx, G, ng);
    if (!ok) *expired = 1;
    if (S.T) {
        /* kept when complete: not given up, not the unit ideal */
        GbF4Trace* T = S.T;
        int unit = ok && *ng == 1 && nmod_mpoly_is_one(*G, ctx);
        if (ok && !T->dead && !unit && T->nsel == *ng && tr_charge(T, (size_t)(S.M.n * nv) * sizeof(ulong))) {
            T->nmons = S.M.n;
            T->ex = flint_malloc((size_t)((S.M.n ? S.M.n : 1) * nv) * sizeof(ulong));
            for (slong k = 0; k < S.M.n; k++) gbm_exp(&S.M, k, T->ex + k * nv);
            f4_trace_pack_output(T, ctx);
            *Tout = T;
        } else gb_f4_trace_free(T);
        S.T = NULL;
    }
    f4_state_clear(&S);
    flint_free(ex);
    if (ok && trace) *trace = S.trace;
    if (ok) f4_hits++;
    return ok;
}

int gb_f4_reduce_nmod(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** G, slong* ng, int* expired) {
    *expired = 0; *G = NULL; *ng = 0;
    slong nv = ctx->minfo->nvars;
    if (nv < 1 || !f4_degrees_ok(F, n, ctx)) return 0;
    F4 S; f4_state_init(&S, ctx);
    ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
    for (slong i = 0; i < n; i++) {
        if (!F[i].length) continue;
        ulong sug;
        F4Poly f = f4_poly_from(&S, F + i, ctx, ex, &sug);
        if (S.nb == S.cb) {
            S.cb = S.cb ? 2 * S.cb : 32;
            S.B = flint_realloc(S.B, (size_t)S.cb * sizeof(F4Poly));
            S.sugar = flint_realloc(S.sugar, (size_t)S.cb * sizeof(ulong));
            S.active = flint_realloc(S.active, (size_t)S.cb);
        }
        S.B[S.nb] = f; S.sugar[S.nb] = sug; S.active[S.nb] = 1; S.nb++;
    }
    int ok = f4_finish(&S, ctx, G, ng);
    if (!ok) *expired = 1;
    f4_state_clear(&S);
    flint_free(ex);
    return ok;
}

int gb_f4_reduce_table(GbMons* M, slong n, slong* len, slong** mon, ulong** cf,
                       const nmod_mpoly_ctx_t ctx, nmod_mpoly_struct** G, slong* ng, int* expired) {
    *expired = 0; *G = NULL; *ng = 0;
    /* every exponent below 2^20, as gb_f4_reduce_nmod demands of its inputs
     * (f4_degrees_ok): only a monomial of total degree past it can fail */
    {
        int big = 0;
        ulong* e = flint_malloc((size_t)(M->nv ? M->nv : 1) * sizeof(ulong));
        for (slong k = 0; k < n && !big; k++)
            for (slong t = 0; t < len[k] && !big; t++) {
                slong id = mon[k][t];
                if (M->deg[id] <= (UWORD(1) << 20)) continue;
                gbm_exp(M, id, e);
                for (slong v = 0; v < M->nv; v++) if (e[v] > (UWORD(1) << 20)) big = 1;
            }
        flint_free(e);
        if (big) {
            for (slong k = 0; k < n; k++) { flint_free(mon[k]); flint_free(cf[k]); }
            gbm_clear(M);
            memset(M, 0, sizeof *M);
            return 0;
        }
    }
    F4 S; f4_state_init(&S, ctx);
    gbm_clear(&S.M);
    S.M = *M;                               /* the caller's table: its ids stay valid */
    memset(M, 0, sizeof *M);
    S.B = flint_malloc((size_t)(n ? n : 1) * sizeof(F4Poly));
    S.sugar = flint_calloc((size_t)(n ? n : 1), sizeof(ulong));
    S.active = flint_malloc((size_t)(n ? n : 1));
    S.cb = n ? n : 1;
    for (slong k = 0; k < n; k++) {
        if (!len[k]) { flint_free(mon[k]); flint_free(cf[k]); continue; }
        F4Poly* f = S.B + S.nb;
        f->len = len[k]; f->mon = mon[k]; f->cf = cf[k]; f->cf32 = NULL;
        if (f->cf[0] != 1) {                /* monic */
            ulong inv = n_invmod(f->cf[0], ctx->mod.n);
            for (slong t = 0; t < f->len; t++) f->cf[t] = nmod_mul(f->cf[t], inv, ctx->mod);
        }
        S.active[S.nb] = 1;
        S.nb++;
    }
    int ok = f4_finish(&S, ctx, G, ng);
    if (!ok) *expired = 1;
    f4_state_clear(&S);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Replay                                                             */
/* ------------------------------------------------------------------ */

/* Phase 1 of a replayed round: kept S-row k (element kpoly[k], learned
 * columns kcol[k]) reduced by the reducer rows, as f4_red_task. */
typedef struct {
    const GbMat* X; const F4TRound* R; ulong* const* ecf; const slong* elen; slong ncols;
    ulong** dcf; uint32_t** dcol; slong* dlen;
    volatile int expired;
} F4RepJob;

static void f4_rep_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    F4RepJob* J = vctx;
    const GbMat* X = J->X; const F4TRound* R = J->R;
    ulong* acc = flint_calloc((size_t)(2 * (J->ncols ? J->ncols : 1)), sizeof(ulong));
    for (int64_t k = lo; k < hi; k++) {
        if (((k - lo) & 63) == 63 && (J->expired || tc_deadline_passed())) { J->expired = 1; break; }
        slong g = R->kpoly[k], len = J->elen[g];
        const ulong* cf = J->ecf[g]; const uint32_t* cc = R->kcol[k];
        slong first = J->ncols, last = -1;
        for (slong t = 0; t < len; t++) {
            slong c = cc[t];
            if (X->small) acc[c] = cf[t];
            else { acc[2 * c] = cf[t]; acc[2 * c + 1] = 0; }
            if (c < first) first = c;
            if (c > last) last = c;
        }
        slong nnz;
        slong lead = gb_mat_reduce(X, acc, first, &last, &nnz);
        if (lead < 0) { J->dlen[k] = 0; continue; }
        uint32_t* cf32 = NULL;
        gb_mat_extract(X, acc, first, lead, last, nnz, &J->dcf[k], &cf32, &J->dcol[k], &J->dlen[k]);
        flint_free(cf32);
    }
    flint_free(acc);
}

/* The coefficients of an element at the replay prime, aligned with its
 * learned support: ecf (and e32, the 32-bit copy when p < 2^32). */
static void f4_rep_set32(uint32_t** e32, ulong* const* ecf, slong k, slong len) {
    if (!e32) return;
    e32[k] = flint_malloc((size_t)(len ? len : 1) * sizeof(uint32_t));
    for (slong t = 0; t < len; t++) e32[k][t] = (uint32_t)ecf[k][t];
}

int gb_f4_nmod_replay(const GbF4Trace* T, const nmod_mpoly_struct* F, slong n,
                      const nmod_mpoly_ctx_t ctx, nmod_mpoly_struct** G, slong* ng, int* expired) {
    *expired = 0; *G = NULL; *ng = 0;
    slong nv = ctx->minfo->nvars;
    if (!T || nv != T->nv || (int)ctx->minfo->ord != T->ord || n != T->nF) return -1;
    int ph0 = gbp_switch(GBP_CONV);
    nmod_t mod = ctx->mod;
    int small = mod.n < (UWORD(1) << 32);
    slong ne = T->nel;
    ulong** ecf = flint_calloc((size_t)(ne ? ne : 1), sizeof(ulong*));
    uint32_t** e32 = small ? flint_calloc((size_t)(ne ? ne : 1), sizeof(uint32_t*)) : NULL;
    int res = 1;
    /* the inputs: each one's terms a subsequence of its learned support,
     * its leading term present; made monic */
    ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
    char* used = flint_calloc((size_t)(n ? n : 1), 1);
    for (slong j = 0; j < T->nin && res == 1; j++) {
        slong i = T->in_idx[j], L = T->elen[j];
        const slong* em = T->emon[j];
        const nmod_mpoly_struct* f = F + i;
        used[i] = 1;
        ecf[j] = flint_calloc((size_t)(L ? L : 1), sizeof(ulong));
        slong q = 0;
        for (slong t = 0; t < f->length; t++, q++) {
            nmod_mpoly_get_term_exp_ui(ex, f, t, ctx);
            while (q < L && memcmp(T->ex + em[q] * nv, ex, (size_t)nv * sizeof(ulong)) != 0) q++;
            if (q == L) { res = -1; break; }
            ecf[j][q] = f->coeffs[t];
        }
        if (res != 1) break;
        if (!ecf[j][0]) { res = -1; break; }
        ulong inv = n_invmod(ecf[j][0], mod.n);
        for (slong t = 0; t < L; t++) ecf[j][t] = nmod_mul(ecf[j][t], inv, mod);
        f4_rep_set32(e32, ecf, j, L);
    }
    for (slong i = 0; i < n && res == 1; i++) if (!used[i] && F[i].length) res = -1;
    flint_free(used); flint_free(ex);
    /* the rounds */
    slong el = T->nin;
    for (slong r = 0; r < T->nr && res == 1; r++) {
        if (tc_deadline_passed()) { res = 0; break; }
        gbp_switch(GBP_ASSEMBLY);
        const F4TRound* R = T->R + r;
        slong ncols = R->ncols, np0 = R->npiv, nk = R->nkeep;
        GbMat X; memset(&X, 0, sizeof X);
        gb_mat_set_mod(&X, mod, small);
        X.prow = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
        for (slong c = 0; c < ncols; c++) X.prow[c] = -1;
        slong cpv = np0 + nk + 1;
        X.cf32 = flint_calloc((size_t)cpv, sizeof(uint32_t*));
        X.cf = flint_calloc((size_t)cpv, sizeof(ulong*));
        X.col = flint_calloc((size_t)cpv, sizeof(uint32_t*));
        X.len = flint_calloc((size_t)cpv, sizeof(slong));
        X.cmax = flint_calloc((size_t)cpv, sizeof(slong));
        char* owned = flint_calloc((size_t)cpv, 1);
        ulong** ncf = flint_calloc((size_t)cpv, sizeof(ulong*));
        slong* srcrow = flint_malloc((size_t)cpv * sizeof(slong));
        slong* nlist = flint_malloc((size_t)cpv * sizeof(slong));
        slong nn = 0, npv = np0;
        double nnzA = 0.0;
        for (slong k = 0; k < np0; k++) {
            slong g = R->ppoly[k];
            X.col[k] = R->pcol[k]; X.len[k] = T->elen[g]; X.cmax[k] = R->pcmax[k];
            X.cf[k] = ecf[g]; X.cf32[k] = e32 ? e32[g] : NULL;
            X.prow[R->pcol[k][0]] = k;
            nnzA += (double)X.len[k];
        }
        gb_mat_tails_alloc(&X, cpv);
        for (slong k = 0; k < np0; k++) gb_mat_tail(&X, k);
        if (gbp_on) {
            GBP_COUNT(GBC_ROUNDS, 1); GBP_COUNT(GBC_RROWS, np0); GBP_COUNT(GBC_SROWS, nk);
            GBP_COUNT(GBC_COLS, ncols);
            if (gbp_verbose()) {
                int64_t nz = 0;
                for (slong k = 0; k < np0; k++) nz += X.len[k];
                fprintf(stderr, "  F4 replay round %ld: %ld reducer (%lld entries) + %ld S-rows x %ld cols\n",
                        (long)r, (long)np0, (long long)nz, (long)nk, (long)ncols);
            }
        }
        gbp_switch(GBP_RED_SPARSE);
        F4RepJob J;
        J.X = &X; J.R = R; J.ecf = ecf; J.elen = T->elen; J.ncols = ncols; J.expired = 0;
        J.dcf = flint_calloc((size_t)(nk ? nk : 1), sizeof(ulong*));
        J.dcol = flint_calloc((size_t)(nk ? nk : 1), sizeof(uint32_t*));
        J.dlen = flint_calloc((size_t)(nk ? nk : 1), sizeof(slong));
        double work = f4_threads_on() ? 0.5 * (double)nk * nnzA : 0.0;
        if (mp_parallel_for(f4_rep_task, &J, nk, work) > 1) f4_par_rounds++;
        if (J.expired || tc_deadline_passed()) res = 0;
        for (slong k = 0; k < nk && res == 1; k++) if (!J.dlen[k]) res = -1;   /* a kept row vanished */
        ulong* acc = flint_calloc((size_t)(2 * (ncols ? ncols : 1)), sizeof(ulong));
        gbp_switch(GBP_RED_DENSE);
        if (res == 1)
            res = f4_echelon_d(mod, &X, acc, J.dcf, J.dcol, J.dlen, nk, ncols, R->klead,
                               ncf, owned, srcrow, nlist, &nn, &npv);
        if (res == 1 && npv != np0 + nk) res = -1;
        gbp_switch(GBP_ADD);
        /* the new elements, aligned with their learned supports */
        for (slong i = 0; i < nk && res == 1; i++) {
            slong np = np0 + i, L = R->nlen[i];
            const uint32_t* lc = R->ncol[i];
            if (srcrow[np] != i || T->elen[el] != L) { res = -1; break; }
            ecf[el] = flint_calloc((size_t)(L ? L : 1), sizeof(ulong));
            slong q = 0;
            for (slong t = 0; t < X.len[np]; t++, q++) {
                uint32_t c = X.col[np][t];
                while (q < L && lc[q] < c) q++;
                if (q == L || lc[q] != c) { res = -1; break; }
                ecf[el][q] = ncf[np][t];
            }
            if (res != 1) break;
            f4_rep_set32(e32, ecf, el, L);
            el++;
        }
        gbp_switch(GBP_CLEANUP);
        for (slong k = 0; k < nk; k++) { flint_free(J.dcf[k]); flint_free(J.dcol[k]); }
        flint_free(J.dcf); flint_free(J.dcol); flint_free(J.dlen);
        for (slong k = np0; k < npv; k++)
            if (owned[k]) { flint_free(X.col[k]); flint_free(ncf[k]); flint_free(X.cf32[k]); }
        flint_free(owned); flint_free(ncf); flint_free(srcrow); flint_free(nlist);
        flint_free(X.prow); flint_free(X.cf32); flint_free(X.cf); flint_free(X.col); flint_free(X.len);
        flint_free(X.cmax); flint_free(acc);
        gb_mat_tails_free(&X, np0);
    }
    if (res == 1 && el != ne) res = -1;
    /* the minimal basis, interreduced by the learned steps; whatever the
     * learning prime cancelled must stay zero here */
    gbp_switch(GBP_FINISH);
    slong ns = T->nsel;
    ulong** ocf = flint_calloc((size_t)(ns ? ns : 1), sizeof(ulong*));
    if (res == 1) {
        ulong* acc = flint_calloc((size_t)(T->nmons ? T->nmons : 1), sizeof(ulong));
        for (slong a = 0; a < ns && res == 1; a++) {
            if ((a & 15) == 15 && tc_deadline_passed()) { res = 0; break; }
            slong k = T->sel[a], L = T->elen[k];
            const slong* em = T->emon[k];
            for (slong t = 0; t < L; t++) acc[em[t]] = ecf[k][t];
            slong off = 0;
            const slong* sm = T->sm[a]; const slong* sb = T->sb[a]; const slong* sp = T->sp[a];
            for (slong s = 0; s < T->nstep[a]; s++) {
                slong m = sm[s], b = sb[s], hl = T->olen[b];
                ulong c = acc[m];
                acc[m] = 0;
                if (c) {
                    ulong nc = nmod_neg(c, mod);
                    const ulong* hc = ocf[b];
                    for (slong t = 1; t < hl; t++) {
                        slong id = sp[off + t - 1];
                        acc[id] = nmod_add(acc[id], nmod_mul(nc, hc[t], mod), mod);
                    }
                }
                off += hl - 1;
            }
            slong ol = T->olen[a];
            ocf[a] = flint_malloc((size_t)(ol ? ol : 1) * sizeof(ulong));
            for (slong t = 0; t < ol; t++) { ocf[a][t] = acc[T->omon[a][t]]; acc[T->omon[a][t]] = 0; }
            if (ocf[a][0] != 1) res = -1;
            /* every other monomial touched must have cancelled */
            for (slong t = 0; t < L; t++) if (acc[em[t]]) { res = -1; acc[em[t]] = 0; }
            for (slong q = 0; q < off; q++) if (acc[sp[q]]) { res = -1; acc[sp[q]] = 0; }
        }
        flint_free(acc);
    }
    if (res == 1) {
        gbp_switch(GBP_CONV);
        *G = flint_malloc((size_t)(ns ? ns : 1) * sizeof(nmod_mpoly_struct));
        for (slong a = 0; a < ns; a++) {
            nmod_mpoly_struct* g = *G + a;
            nmod_mpoly_init(g, ctx);
            /* descending: no sort; the exponents packed already */
            slong cnt = 0, N = mpoly_words_per_exp(T->obits[a], ctx->minfo);
            for (slong t = 0; t < T->olen[a]; t++) cnt += ocf[a][t] != 0;
            nmod_mpoly_fit_length_reset_bits(g, cnt, T->obits[a], ctx);
            slong q = 0;
            for (slong t = 0; t < T->olen[a]; t++) {
                if (!ocf[a][t]) continue;
                memcpy(g->exps + N * q, T->oexp[a] + N * t, (size_t)N * sizeof(ulong));
                g->coeffs[q++] = ocf[a][t];
            }
            _nmod_mpoly_set_length(g, q, ctx);
        }
        *ng = ns;
        f4_hits++;
    }
    for (slong a = 0; a < ns; a++) flint_free(ocf[a]);
    flint_free(ocf);
    for (slong k = 0; k < ne; k++) { flint_free(ecf[k]); if (e32) flint_free(e32[k]); }
    flint_free(ecf); flint_free(e32);
    if (res == 0) *expired = 1;
    gbp_switch(ph0);
    return res;
}

#endif /* USE_FLINT */

#ifndef USE_FLINT
static int f4_off_depth_stub = 0;
int* gb_f4_off_counter(void) { return &f4_off_depth_stub; }
long gb_f4_hits(void) { return 0; }
long gb_f4_parallel_rounds(void) { return 0; }
#endif
