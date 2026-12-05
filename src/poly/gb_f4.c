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

#include "core.h"           /* tc_deadline_passed */
#include "gb_mons.h"        /* the monomial table (shared with gb_f5.c) */
#include "gb_f4_internal.h" /* the matrix kernel (shared with gb_f5.c) */
#include "mp_parallel.h"     /* mp_parallel_for: phase 1 of a round on worker threads */
#include "gb_dense.h"        /* gb_dense_axpy: the D block's dense update (AVX2 or scalar) */
#include "gb_prof.h"         /* MATHILDA_GB_PROFILE: the phase switches */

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

typedef struct {
    GbMons M;
    nmod_t mod;
    F4Poly* B; slong nb, cb;
    ulong* sugar;
    char* active;           /* in the minimal set the pairs are formed from */
    F4Pair* P; slong np, cp;
    ulong* tmp;             /* nv scratch */
    /* the reducer of each monomial id: rbest[m] the shortest element whose
     * leading monomial divides m among B[0..rscan[m]) (-1: none).  Elements
     * are never removed and never change during the run, so a later lookup
     * only scans the elements added since (f4_reducer) */
    slong* rbest; slong* rscan; slong rcap;
    ulong* lmask;           /* by element: the divisibility mask of its leading monomial */
    int small;              /* p < 2^32: one-word matrix arithmetic, 32-bit coefficients */
    ulong trace;            /* a hash of every element added, in order (gb_f4_nmod_traced) */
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

static int f4_coprime(const F4* S, slong a, slong b) {
    if (!(S->M.mask[a] & S->M.mask[b] & S->M.onebits)) return 1;
    const ulong* ea = S->M.ex + a * S->M.nv; const ulong* eb = S->M.ex + b * S->M.nv;
    for (slong v = 0; v < S->M.nv; v++) if (ea[v] && eb[v]) return 0;
    return 1;
}

/* 1 when lcm(a, b) is the monomial l, compared on the exponents (criterion B
 * asks this of every old pair: interning each lcm filled the table). */
static int f4_lcm_is(const F4* S, slong a, slong b, slong l) {
    const ulong* ea = S->M.ex + a * S->M.nv; const ulong* eb = S->M.ex + b * S->M.nv;
    const ulong* el = S->M.ex + l * S->M.nv;
    for (slong v = 0; v < S->M.nv; v++) if ((ea[v] > eb[v] ? ea[v] : eb[v]) != el[v]) return 0;
    return 1;
}

/* Register the new element h (Gebauer-Moeller).  The lcm of each candidate
 * pair (g, h) is kept as an exponent vector with its degree and mask until
 * the criteria have run: only the pairs that survive are interned (interning
 * every candidate filled the table with monomials never used again). */
typedef struct { slong g; ulong deg, mask, hash; slong at; } F4Cand;
static int f4_cand_cmp(const void* x, const void* y) {
    const F4Cand* a = x; const F4Cand* b = y;
    if (a->deg != b->deg) return a->deg < b->deg ? -1 : 1;
    return a->g < b->g ? -1 : (a->g > b->g);
}
static void f4_update(F4* S, slong h) {
    slong t = S->B[h].mon[0];
    slong nv = S->M.nv;
    slong nc = 0;
    F4Cand* C = flint_malloc((size_t)(h + 1) * sizeof(F4Cand));
    ulong* L = flint_malloc((size_t)(h + 1) * (size_t)(nv ? nv : 1) * sizeof(ulong));
    char* keep = flint_malloc((size_t)(h + 1));
    const ulong* et = S->M.ex + t * nv;
    for (slong g = 0; g < h; g++) {
        if (!S->active[g]) continue;
        const ulong* eg = S->M.ex + S->B[g].mon[0] * nv;
        ulong* l = L + nc * nv;
        ulong d = 0;
        for (slong v = 0; v < nv; v++) { l[v] = eg[v] > et[v] ? eg[v] : et[v]; d += l[v]; }
        C[nc].g = g; C[nc].deg = d; C[nc].mask = gbm_mask(&S->M, l);
        C[nc].hash = gbm_hash(&S->M, l); C[nc].at = nc;
        nc++;
    }
    /* by lcm degree (then element): a strict divisor of an lcm has a smaller
     * degree, so each candidate is tested only against the survivors before
     * it -- a dead divisor has a surviving divisor of its own */
    qsort(C, (size_t)nc, sizeof(F4Cand), f4_cand_cmp);
    for (slong a = 0; a < nc; a++) {
        keep[a] = 1;
        const ulong* la = L + C[a].at * nv;
        for (slong b = 0; b < a && keep[a]; b++) {
            if (!keep[b] || (C[b].mask & ~C[a].mask)) continue;
            const ulong* lb = L + C[b].at * nv;
            slong v = 0;
            while (v < nv && lb[v] <= la[v]) v++;
            if (v == nv) keep[a] = 0;       /* strict divisor, or an equal lcm kept before */
        }
    }
    /* the product criterion: an equal-lcm group with a coprime member goes */
    for (slong a = 0; a < nc; a++) {
        if (!keep[a]) continue;
        const ulong* la = L + C[a].at * nv;
        int cop = 0;
        for (slong b = a; b < nc && C[b].deg == C[a].deg && !cop; b++) {
            if (C[b].hash != C[a].hash) continue;
            const ulong* lb = L + C[b].at * nv;
            if (b != a && memcmp(la, lb, (size_t)nv * sizeof(ulong)) != 0) continue;
            cop = f4_coprime(S, S->B[C[b].g].mon[0], t);
        }
        for (slong b = a - 1; b >= 0 && C[b].deg == C[a].deg && !cop; b--) {
            if (C[b].hash != C[a].hash) continue;
            const ulong* lb = L + C[b].at * nv;
            if (memcmp(la, lb, (size_t)nv * sizeof(ulong)) != 0) continue;
            cop = f4_coprime(S, S->B[C[b].g].mon[0], t);
        }
        if (cop) keep[a] = 0;
    }
    /* criterion B on the old pairs */
    slong w = 0;
    for (slong k = 0; k < S->np; k++) {
        F4Pair* q = S->P + k;
        int dead = 0;
        if (gbm_divides(&S->M, t, q->lcm))
            dead = !f4_lcm_is(S, S->B[q->i].mon[0], t, q->lcm)
                && !f4_lcm_is(S, S->B[q->j].mon[0], t, q->lcm);
        if (!dead) S->P[w++] = *q;
    }
    S->np = w;
    for (slong a = 0; a < nc; a++) {
        if (!keep[a]) continue;
        if (S->np == S->cp) {
            S->cp = S->cp ? 2 * S->cp : 64;
            S->P = flint_realloc(S->P, (size_t)S->cp * sizeof(F4Pair));
        }
        slong l = gbm_id_h(&S->M, L + C[a].at * nv, C[a].hash);
        F4Pair* q = S->P + S->np++;
        q->i = C[a].g; q->j = h; q->lcm = l; q->deg = f4_pair_deg(S, C[a].g, h, l);
    }
    flint_free(C); flint_free(L); flint_free(keep);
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
    int ph = gbp_switch(GBP_SYM_PROD);
    GBP_COUNT(GBC_PRODUCTS, f->len);
    w->mon = flint_malloc((size_t)f->len * sizeof(slong));
    /* a copy: gbm_mul may grow (move) the exponent table */
    ulong* u = flint_malloc((size_t)S->M.nv * sizeof(ulong));
    memcpy(u, S->M.ex + w->mult * S->M.nv, (size_t)S->M.nv * sizeof(ulong));
    ulong* tmp = flint_malloc((size_t)S->M.nv * sizeof(ulong));
    ulong hu = S->M.hash[w->mult];
    for (slong t = 0; t < f->len; t++) w->mon[t] = gbm_mul_h(&S->M, f->mon[t], u, hu, tmp);
    flint_free(tmp); flint_free(u);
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

/* Reduce the row loaded in the dense accumulator acc (columns first..*last;
 * small p: one word per column in [0, p^2); else two words, lazy 128-bit
 * sums) by the pivot rows, column by column from the left.  Returns its
 * leading column (-1: the row is zero), *nnz its nonzero count, and extends
 * *last to its last possibly nonzero column. */
slong gb_mat_reduce(const GbMat* X, ulong* acc, slong first, slong* lastp, slong* nnzp) {
    slong last = *lastp, lead = -1, nnz = 0;
    ulong p = X->mod.n;
    if (X->small) {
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
            const uint32_t* pc = X->cf32[pr]; const uint32_t* pcol = X->col[pr];
            slong pl = X->len[pr];
            acc[c] = 0;
            /* unrolled by four: the columns of one row are distinct, so the
             * four updates are independent */
            slong t = 1;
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

/* Phase 1 of a round's S-rows (f4_round): rows [lo, hi) reduced by the
 * known pivots, each into the task's own accumulator; the result (monic,
 * ascending columns, all in the non-pivot block) in dcf/dcol/dlen[k], or
 * dlen[k] = 0.  Reads the matrix only.  Polls the deadline every 64 rows. */
typedef struct {
    const GbMat* X; const F4* S; const F4Rows* red; const slong* colof; slong ncols;
    ulong** dcf; uint32_t** dcol; slong* dlen;
    volatile int expired;
} F4RedJob;

static void f4_red_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    F4RedJob* J = vctx;
    const GbMat* X = J->X;
    ulong* acc = flint_calloc((size_t)(2 * (J->ncols ? J->ncols : 1)), sizeof(ulong));
    for (int64_t k = lo; k < hi; k++) {
        if (((k - lo) & 63) == 63 && (J->expired || tc_deadline_passed())) { J->expired = 1; break; }
        const F4Row* w = J->red->r + k;
        const F4Poly* f = J->S->B + w->poly;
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
}

/* Phase 2 of a round's S-rows on the DENSE D block: the D rows (columns
 * b0.. of the matrix, b0 the first column any of them uses) echelonised in
 * their order, each pivot kept as a dense 32-bit row from its leading column
 * on, each update a dense gb_dense_axpy (AVX2 where the CPU has it).  The
 * arithmetic is the sparse path's exactly -- the same residues in [0, p^2),
 * the same reduction when a column is reached -- so the new pivots are
 * identical.  For p < 2^31 (the kernel's 64-bit lazy sums) and when the
 * dense pivots fit 2^24 words; MATHILDA_GB_KERNEL=sparse keeps the sparse
 * path.  Returns 1 when it ran (with *ok cleared on the deadline), else 0. */
static int f4_dense_d(F4* S, GbMat* X, F4RedJob* J, slong nred, slong ncols, const slong* colmon,
                      ulong** ncf, char* owned, slong* nsug, slong* nlist, slong* nn, slong* npv, int* ok) {
    (void)colmon;
    ulong p = S->mod.n;
    if (p >= (UWORD(1) << 31)) return 0;
    const char* e = getenv("MATHILDA_GB_KERNEL");
    if (e && strcmp(e, "sparse") == 0) return 0;
    slong b0 = ncols, nd = 0;
    for (slong k = 0; k < nred; k++)
        if (J->dlen[k]) { nd++; if ((slong)J->dcol[k][0] < b0) b0 = J->dcol[k][0]; }
    if (nd == 0) return 1;
    slong w = ncols - b0;
    if ((double)(nd < w ? nd : w) * (double)w > 16777216.0) return 0;
    ulong p2 = p * p;
    uint64_t* dacc = flint_calloc((size_t)w, sizeof(uint64_t));
    uint32_t** dpiv = flint_calloc((size_t)w, sizeof(uint32_t*));
    slong done = 0;
    for (slong k = 0; k < nred; k++) {
        if (!J->dlen[k]) continue;
        if ((++done & 63) == 0 && tc_deadline_passed()) { *ok = 0; break; }
        for (slong t = 0; t < J->dlen[k]; t++) dacc[J->dcol[k][t] - b0] = J->dcf[k][t];
        slong lead = -1, nnz = 0;
        for (slong c = (slong)J->dcol[k][0] - b0; c < w; c++) {
            ulong v = dacc[c];
            if (!v) continue;
            ulong x;
            NMOD_RED(x, v, S->mod);
            dacc[c] = x;
            if (!x) continue;
            if (dpiv[c]) {
                dacc[c] = 0;
                gb_dense_axpy(dacc + c + 1, dpiv[c], w - c - 1, x, p2);
            } else {
                if (lead < 0) lead = c;
                nnz++;
            }
        }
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
            cf[q] = c == lead ? 1 : nmod_mul(x, inv, S->mod);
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
        nsug[np] = (slong)J->red->r[k].sugar;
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

/* One F4 round over the pairs sel[0..ns).  New elements are added to S.
 * Returns 1, 0 on the deadline. */
static int f4_round(F4* S, const F4Pair* sel, slong ns) {
    int ph0 = gbp_switch(GBP_SYM_OTHER);
    slong nv = S->M.nv;
    F4Rows piv = {0}, red = {0};
    /* the monomial -> pivot row table, by monomial id (grown as ids appear) */
    slong pcap = S->M.n + 1024;
    slong* pivot_of = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong k = 0; k < pcap; k++) pivot_of[k] = -2;      /* -2: unseen */
    ulong* u = flint_malloc((size_t)nv * sizeof(ulong));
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
    /* the halves of the pairs: the first to reach an lcm is its pivot row */
    for (slong k = 0; k < ns; k++) {
        const F4Pair* q = sel + k;
        slong ij[2] = {q->i, q->j};
        for (int h = 0; h < 2; h++) {
            slong g = ij[h];
            const ulong* el = S->M.ex + q->lcm * nv;
            const ulong* eg = S->M.ex + S->B[g].mon[0] * nv;
            for (slong v = 0; v < nv; v++) u[v] = el[v] - eg[v];
            slong mult = gbm_id(&S->M, u);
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
                for (slong t = 0; t < red.n && !dup; t++)
                    dup = red.r[t].poly == g && red.r[t].mult == mult;
                if (!dup) rows_push(&red, g, mult, sug);
            }
        }
    }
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
        const ulong* em = S->M.ex + m * nv;
        const ulong* eg = S->M.ex + S->B[g].mon[0] * nv;
        for (slong v = 0; v < nv; v++) u[v] = em[v] - eg[v];
        slong mult = gbm_id(&S->M, u);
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
    slong* nsug = NULL; slong* nlist = NULL; slong nn = 0;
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
    X.mod = S->mod; X.small = S->small; X.p2 = X.small ? S->mod.n * S->mod.n : 0;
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
    nsug = flint_malloc((size_t)cpv * sizeof(slong));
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
    J.X = &X; J.S = S; J.red = &red; J.colof = colof; J.ncols = ncols; J.expired = 0;
    J.dcf = flint_calloc((size_t)(red.n ? red.n : 1), sizeof(ulong*));
    J.dcol = flint_calloc((size_t)(red.n ? red.n : 1), sizeof(uint32_t*));
    J.dlen = flint_calloc((size_t)(red.n ? red.n : 1), sizeof(slong));
    {
        /* the cost, in multiply-adds: measured, an S-row meets about half of
         * the pivot block's entries (katsura-9 mod p: 327M against 0.65 x
         * rows x entries) */
        double nnzA = 0.0;
        for (slong k = 0; k < npv; k++) nnzA += (double)X.len[k];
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
    if (ok && f4_dense_d(S, &X, &J, red.n, ncols, colmon, ncf, owned, nsug, nlist, &nn, &npv, &ok)) {
        /* phase 2 done by the dense kernel */
        GBP_COUNT(GBC_DENSE_RUNS, 1);
    } else
    for (slong k = 0; k < red.n && ok; k++) {
        if ((k & 255) == 255 && tc_deadline_passed()) { ok = 0; break; }
        if (!J.dlen[k]) continue;                       /* zero after phase 1 */
        F4Row* w = red.r + k;
        gb_mat_load(&X, acc, J.dcf[k], J.dcol[k], J.dlen[k]);
        slong first = J.dcol[k][0], last = J.dcol[k][J.dlen[k] - 1];
        slong nnz;
        slong lead = gb_mat_reduce(&X, acc, first, &last, &nnz);
        /* reduced to zero: gb_mat_reduce left every column it passed at zero
         * (eliminated, or zero mod p), so the accumulator is clean */
        if (lead < 0) continue;
        gb_mat_extract(&X, acc, first, lead, last, nnz, &ncf[npv], &X.cf32[npv], &X.col[npv], &X.len[npv]);
        X.cf[npv] = ncf[npv];
        X.cmax[npv] = X.col[npv][X.len[npv] - 1];      /* extracted ascending */
        owned[npv] = 2;
        nsug[npv] = (slong)w->sugar;
        nlist[nn++] = npv;
        X.prow[lead] = npv++;
    }
    gbp_switch(GBP_CLEANUP);
    for (slong k = 0; k < red.n; k++) { flint_free(J.dcf[k]); flint_free(J.dcol[k]); }
    flint_free(J.dcf); flint_free(J.dcol); flint_free(J.dlen);
    GBP_COUNT(GBC_NEW, npv - piv.n);
    GBP_COUNT(GBC_ZERO, red.n - (npv - piv.n));
    gbp_switch(GBP_ECHELON);
    /* the REDUCED echelon form of the new rows: each is reduced by the new
     * pivots right of its leading column, rightmost first (those are final
     * by then).  Without it a new element keeps the leading terms of the
     * ones found after it in its tail; the longer elements then pull more
     * reducer rows into the later rounds (katsura-9: 41k rows against
     * msolve's 26k) */
    if (ok && nn > 1) {
        /* sort the new pivots by leading column, descending (insertion sort
         * on a small list: one round's new elements) */
        for (slong i = 1; i < nn; i++) {
            slong x = nlist[i], j = i;
            while (j > 0 && X.col[nlist[j - 1]][0] < X.col[x][0]) { nlist[j] = nlist[j - 1]; j--; }
            nlist[j] = x;
        }
        for (slong i = 1; i < nn && ok; i++) {
            if ((i & 63) == 63 && tc_deadline_passed()) { ok = 0; break; }
            slong k = nlist[i];
            slong lead = X.col[k][0], last = X.cmax[k];
            if (X.len[k] == 1) continue;
            gb_mat_load(&X, acc, ncf[k], X.col[k], X.len[k]);
            X.prow[lead] = -1;                  /* not by itself */
            slong nnz;
            slong l2 = gb_mat_reduce(&X, acc, lead, &last, &nnz);
            X.prow[lead] = k;
            (void)l2;                           /* = lead: its entry is 1 */
            flint_free(ncf[k]); flint_free(X.cf32[k]); flint_free(X.col[k]);
            gb_mat_extract(&X, acc, lead, lead, last, nnz, &ncf[k], &X.cf32[k], &X.col[k], &X.len[k]);
            X.cf[k] = ncf[k];
            X.cmax[k] = X.col[k][X.len[k] - 1];
        }
    }
    /* the new basis elements, in the order they were found */
    if (ok) {
        for (slong k = piv.n; k < npv; k++) {
            F4Poly nf; nf.len = X.len[k];
            nf.mon = flint_malloc((size_t)nf.len * sizeof(slong));
            nf.cf = ncf[k]; nf.cf32 = X.cf32[k];
            for (slong t = 0; t < nf.len; t++) nf.mon[t] = colmon[X.col[k][t]];
            ulong sug = (ulong)nsug[k];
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
    flint_free(owned); flint_free(ncf); flint_free(nsug); flint_free(nlist);
    flint_free(X.prow); flint_free(X.cf32); flint_free(X.cf); flint_free(X.col); flint_free(X.len);
    flint_free(X.cmax);
    for (slong k = 0; k < piv.n; k++) { flint_free(piv.r[k].col); flint_free(piv.r[k].mon); }
    for (slong k = 0; k < red.n; k++) { flint_free(red.r[k].col); flint_free(red.r[k].mon); }
    flint_free(piv.r); flint_free(red.r);
    flint_free(pivot_of); flint_free(u); flint_free(todo); flint_free(colmon); flint_free(colof);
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
    slong nv = S->M.nv;
    ulong* coef = NULL; char* inh = NULL; slong ccap = 0;
    /* the reducer of monomial m among sel[0..iscan[m]): ibest[m] (a position
     * in sel, -1 none) -- the tails share most of their monomials (the
     * staircase), so each is searched for once, then only over the elements
     * reduced since */
    slong* ibest = NULL; slong* iscan = NULL;
    ulong* smask = flint_malloc((size_t)(ns ? ns : 1) * sizeof(ulong));
    for (slong b = 0; b < ns; b++) smask[b] = S->M.mask[S->B[sel[b]].mon[0]];
    GbmHeap H = {0};
    ulong* u = flint_malloc((size_t)nv * sizeof(ulong));
    ulong* tmp = flint_malloc((size_t)nv * sizeof(ulong));
    int ok = 1;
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
            const ulong* em = S->M.ex + m * nv; const ulong* eh = S->M.ex + h->mon[0] * nv;
            for (slong v = 0; v < nv; v++) u[v] = em[v] - eh[v];
            ulong nc = nmod_neg(c, S->mod);
            ulong hu = gbm_hash(&S->M, u);
            for (slong t = 1; t < h->len; t++) {
                slong mm = gbm_mul_h(&S->M, h->mon[t], u, hu, tmp);
                GROWC(mm);
                coef[mm] = nmod_add(coef[mm], nmod_mul(nc, h->cf[t], S->mod), S->mod);
                if (!inh[mm]) { inh[mm] = 1; gbm_heap_push(&H, &S->M, mm); }
            }
        }
        f4_poly_clear(f);
        f->len = rlen; f->mon = rm; f->cf = rc; f->cf32 = NULL;
    }
    if (!ok) {                                          /* leave nothing behind */
        while (H.n) { slong m = gbm_heap_pop(&H, &S->M); coef[m] = 0; inh[m] = 0; }
    }
#undef GROWC
    flint_free(coef); flint_free(inh); flint_free(H.a); flint_free(u); flint_free(tmp);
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
    slong nv = S->M.nv;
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
    ulong* u = flint_malloc((size_t)nv * sizeof(ulong));
    ulong* tmp = flint_malloc((size_t)nv * sizeof(ulong));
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
        const ulong* em = S->M.ex + m * nv;
        const ulong* eg = S->M.ex + g->mon[0] * nv;
        for (slong v = 0; v < nv; v++) u[v] = em[v] - eg[v];
        ulong hu = gbm_hash(&S->M, u);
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
            slong mt = gbm_mul_h(&S->M, g->mon[t], u, hu, tmp);
            rmon[r][t] = mt;
            IR_SEEN(mt);
        }
        pivot_of[m] = r;
    }
#undef IR_SEEN
    flint_free(u); flint_free(tmp); flint_free(smask); flint_free(slm); flint_free(key);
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
    X.mod = S->mod; X.small = S->small; X.p2 = X.small ? S->mod.n * S->mod.n : 0;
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
 * unique, so the two agree). */
static int f4_interreduce_any(F4* S, const slong* sel, slong ns) {
    const char* e = getenv("MATHILDA_GB_INTERREDUCE");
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
    S->mod = ctx->mod;
    S->small = ctx->mod.n < (UWORD(1) << 32);
    S->tmp = flint_malloc((size_t)ctx->minfo->nvars * sizeof(ulong));
}

static void f4_state_clear(F4* S) {
    if (gbp_on) gbm_profile(&S->M);
    for (slong k = 0; k < S->nb; k++) f4_poly_clear(S->B + k);
    flint_free(S->B); flint_free(S->sugar); flint_free(S->active); flint_free(S->P);
    flint_free(S->tmp); flint_free(S->rbest); flint_free(S->rscan); flint_free(S->lmask);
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
    slong nv = S->M.nv;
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
            for (slong t = 0; t < f->len; t++)              /* descending: no sort */
                nmod_mpoly_push_term_ui_ui(g, f->cf[t], S->M.ex + f->mon[t] * nv, ctx);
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
                  nmod_mpoly_struct** G, slong* ng, int* expired, ulong* trace);

int gb_f4_nmod_seeded(const nmod_mpoly_struct* Gs, slong ns,
                      const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** G, slong* ng, int* expired) {
    return f4_run(Gs, ns, F, n, ctx, G, ng, expired, NULL);
}

int gb_f4_nmod_traced(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** G, slong* ng, int* expired, ulong* trace) {
    return f4_run(NULL, 0, F, n, ctx, G, ng, expired, trace);
}

static int f4_run(const nmod_mpoly_struct* Gs, slong ns,
                  const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                  nmod_mpoly_struct** G, slong* ng, int* expired, ulong* trace) {
    *expired = 0; *G = NULL; *ng = 0;
    if (!f4_enabled()) return 0;
    slong nv = ctx->minfo->nvars;
    if (nv < 1 || !f4_degrees_ok(F, n, ctx) || !f4_degrees_ok(Gs, ns, ctx)) return 0;
    F4 S; f4_state_init(&S, ctx);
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
            else S.P[w++] = S.P[k];
        }
        S.np = w;
        gbp_switch(ph);
        ok = f4_round(&S, sel, ns);
        flint_free(sel);
        if (!ok) break;
    }
    if (ok) ok = f4_finish(&S, ctx, G, ng);
    if (!ok) *expired = 1;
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

#endif /* USE_FLINT */

#ifndef USE_FLINT
static int f4_off_depth_stub = 0;
int* gb_f4_off_counter(void) { return &f4_off_depth_stub; }
long gb_f4_hits(void) { return 0; }
long gb_f4_parallel_rounds(void) { return 0; }
#endif
