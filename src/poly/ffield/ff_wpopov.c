/*
 * ff_wpopov.c -- shifted weak Popov forms over K[u]: the direct pair-by-pair
 * reduction over any FLINT generic field, the certified multi-modular form
 * (or one row of it) over Q and number fields, and the row degrees modulo one
 * prime.  See ff_wpopov.h for the contracts and the certificates.
 */
#include "ff_wpopov.h"
#include "ff_hnf.h"

#ifdef USE_FLINT
#include <stdlib.h>
#include <string.h>

#include <flint/fmpq.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#define FF_AT(e, nc, i, j) ((e) + (i) * (nc) + (j))
#define FF_ENTRY(ptr, i, sz) ((gr_ptr)((char*)(ptr) + (i) * (sz)))

static void ff_wp_lcm_den(fmpz_t L, const ff_qtpoly_struct* a);

/* ------------------------------------------------------------------ */
/*  The direct reduction                                               */
/* ------------------------------------------------------------------ */

slong ff_wpopov_lead(const gr_poly_struct* e, slong c, slong i, slong scale,
                     const slong* shift, slong* key) {
    slong col = -1, best = 0;
    for (slong j = 0; j < c; j++) {
        slong len = FF_AT(e, c, i, j)->length;
        if (len == 0) continue;
        slong k = scale * (len - 1) + shift[j];
        if (col < 0 || k > best) { col = j; best = k; }
    }
    *key = best;
    return col;
}

int ff_wpopov_gr(gr_poly_struct* e, slong r, slong c, slong scale, const slong* shift,
                 slong cap, gr_ctx_t K) {
    slong sz = gr_ctx_sizeof_elem(K);
    slong* col = malloc((size_t)(r > 0 ? r : 1) * sizeof(slong));
    slong* key = malloc((size_t)(r > 0 ? r : 1) * sizeof(slong));
    gr_ptr f = gr_heap_init(K);
    gr_poly_t tmp; gr_poly_init(tmp, K);
    int ok = 1, st = GR_SUCCESS;
    for (slong i = 0; i < r; i++) col[i] = ff_wpopov_lead(e, c, i, scale, shift, key + i);
    for (slong it = 0; ok; it++) {
        if (it > cap) { ok = 0; break; }
        slong ci = -1, cj = -1;
        for (slong i = 0; i < r && ci < 0; i++)
            for (slong j = i + 1; j < r; j++)
                if (col[i] >= 0 && col[i] == col[j]) { ci = i; cj = j; break; }
        if (ci < 0) break;
        slong lo = key[ci] >= key[cj] ? ci : cj, hi = lo == ci ? cj : ci;
        slong cc = col[ci];
        slong diff = key[lo] - key[hi];
        if (diff % scale != 0) { ok = 0; break; }
        slong sh = diff / scale;
        gr_poly_struct* el = FF_AT(e, c, lo, cc);
        gr_poly_struct* eh = FF_AT(e, c, hi, cc);
        st |= gr_div(f, FF_ENTRY(el->coeffs, el->length - 1, sz),
                     FF_ENTRY(eh->coeffs, eh->length - 1, sz), K);
        for (slong k = 0; k < c; k++) {
            gr_poly_struct* rh = FF_AT(e, c, hi, k);
            if (rh->length == 0) continue;
            st |= gr_poly_shift_left(tmp, rh, sh, K);
            st |= gr_poly_mul_scalar(tmp, tmp, f, K);
            st |= gr_poly_sub(FF_AT(e, c, lo, k), FF_AT(e, c, lo, k), tmp, K);
        }
        if (st != GR_SUCCESS) { ok = 0; break; }
        col[lo] = ff_wpopov_lead(e, c, lo, scale, shift, key + lo);
    }
    gr_poly_clear(tmp, K);
    gr_heap_clear(f, K);
    free(col); free(key);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  The multi-modular form: a client of ff_mm_solve                    */
/* ------------------------------------------------------------------ */

/* The profile of an image: per row i, (big - key_i, column_i).  The input
 * keeps the degrees of its diagonal in every image used (det M keeps its
 * degree), so the key sum, deg det M + Sum shift, is the same at every prime;
 * the driver accepts the vector seen most often. */
typedef struct {
    slong n;
    const ff_qtpoly_struct* in;    /* M, n*n                                   */
    const slong* shift;
    slong cap, big;
    ff_qtpoly_struct* R;           /* the answer: n*n, or one row (partial)   */
    slong* start;                  /* first position of entry (i, k)          */
    int partial;                   /* only the first row of key <= bound      */
    slong bound;
    slong sel;                     /* partial: that row (-1: none)            */
    /* The power: reduce HNF(I^N) instead of M (N >= 2), I the ideal of the
     * rows of M in the K[u]-algebra with structure constants: w_i w_j =
     * Sum_{q in [off[i n + j], off[i n + j + 1])} tf_q w_{tk[q]}, the term
     * polynomials tf being the inputs after M (driver inputs n*n ..). */
    slong N;
    const slong* off;
    const slong* tk;
    slong nterms;
} ff_wp_ctx;

typedef struct { gr_poly_struct* e; slong n; } ff_wp_img;

/* the rows reconstructed: all, or (partial) the selected one */
static int ff_wp_row_used(const ff_wp_ctx* C, slong i) {
    return !C->partial || i == C->sel;
}

/* entry (i, k) of a form whose row i has key key_i: degree <= key_i - shift_k */
static slong ff_wp_entry_len(const ff_wp_ctx* C, const slong* prof, slong i, slong k) {
    slong len = (C->big - prof[2 * i]) - C->shift[k] + 1;
    return len > 0 ? len : 0;
}

static slong ff_wp_npos(void* vctx, const slong* prof) {
    ff_wp_ctx* C = vctx;
    slong pos = 0;
    if (C->partial) {
        C->sel = -1;
        for (slong i = 0; i < C->n && C->sel < 0; i++)
            if (C->big - prof[2 * i] <= C->bound) C->sel = i;
    }
    for (slong i = 0; i < C->n; i++)
        for (slong k = 0; k < C->n; k++) {
            C->start[i * C->n + k] = pos;
            if (ff_wp_row_used(C, i)) pos += ff_wp_entry_len(C, prof, i, k);
        }
    return pos;
}

/* The Hermite form of I^N over the factor field G, in place of the image of
 * M in e (n*n entries): P <- HNF(P M) modulo det(M)^k, k = 2..Nupto, the
 * products by the structure constants (inputs n*n .. of Rd).  det(M) O lies
 * in I, so det(M)^k O lies in I^k and the form modulo it is the form of I^k;
 * its diagonal degrees must add up to k deg det M (else the prime is bad for
 * the problem: 0).  With found != NULL the search mode: after each k >= 2
 * the keys of a weak Popov form of P (a copy) are read, and the first k with
 * a key <= k * degden stops the chain (*found = k; 0 when none <= Nupto). */
static int ff_pw_power(gr_poly_struct* e, const ff_wp_ctx* C, const ff_mm_reduced* Rd,
                       ff_img_field* G, nmod_poly_t scratch, slong Nupto, slong* found,
                       const slong* degden) {
    gr_ctx_struct* K = G->K;
    slong n = C->n, nn = n * n, rows = nn + n;
    int ok = 1, st = GR_SUCCESS;
    gr_poly_struct* M = malloc((size_t)nn * sizeof(gr_poly_struct));
    gr_poly_struct* T = malloc((size_t)(C->nterms > 0 ? C->nterms : 1) * sizeof(gr_poly_struct));
    gr_poly_struct* W = malloc((size_t)(rows * n) * sizeof(gr_poly_struct));
    gr_poly_struct* Q = malloc((size_t)nn * sizeof(gr_poly_struct));
    for (slong i = 0; i < nn; i++) { gr_poly_init(M + i, K); gr_poly_init(Q + i, K); }
    for (slong i = 0; i < rows * n; i++) gr_poly_init(W + i, K);
    for (slong q = 0; q < C->nterms; q++) gr_poly_init(T + q, K);
    gr_poly_t dM, D, u, w; gr_poly_init(dM, K); gr_poly_init(D, K); gr_poly_init(u, K); gr_poly_init(w, K);
    for (slong i = 0; i < nn; i++) st |= gr_poly_set(M + i, e + i, K);
    for (slong q = 0; q < C->nterms && ok; q++) {
        slong idx = nn + q;
        ok = ff_img_poly(T + q, Rd->red + Rd->off[idx], Rd->len[idx], G, scratch);
    }
    st |= gr_poly_one(dM, K);
    slong degM = 0;
    for (slong j = 0; j < n; j++) {
        st |= gr_poly_mul(dM, dM, FF_AT(M, n, j, j), K);
        degM += FF_AT(M, n, j, j)->length - 1;
    }
    st |= gr_poly_make_monic(dM, dM, K);
    st |= gr_poly_set(D, dM, K);
    if (found) *found = 0;
    for (slong k = 2; k <= Nupto && ok && st == GR_SUCCESS; k++) {
        st |= gr_poly_mul(D, D, dM, K);
        /* the n*n products (row a of P) (row b of M), reduced mod D */
        for (slong i = 0; i < rows * n; i++) st |= gr_poly_zero(W + i, K);
        for (slong a = 0; a < n; a++)
            for (slong b = 0; b < n; b++) {
                gr_poly_struct* out = FF_AT(W, n, a * n + b, 0);
                for (slong i = 0; i < n; i++) {
                    if (FF_AT(e, n, a, i)->length == 0) continue;
                    for (slong j = 0; j < n; j++) {
                        slong q0 = C->off[i * n + j], q1 = C->off[i * n + j + 1];
                        if (FF_AT(M, n, b, j)->length == 0 || q0 == q1) continue;
                        st |= gr_poly_mul(u, FF_AT(e, n, a, i), FF_AT(M, n, b, j), K);
                        for (slong q = q0; q < q1; q++) {
                            if (T[q].length == 0) continue;
                            st |= gr_poly_mul(w, u, T + q, K);
                            st |= gr_poly_add(out + C->tk[q], out + C->tk[q], w, K);
                        }
                    }
                }
                for (slong c = 0; c < n; c++)
                    if (out[c].length >= D->length) st |= gr_poly_rem(out + c, out + c, D, K);
            }
        for (slong c = 0; c < n; c++) st |= gr_poly_set(FF_AT(W, n, nn + c, c), D, K);
        ok = st == GR_SUCCESS && ff_hnf_gr(W, rows, n, D, K);
        slong dsum = 0;
        for (slong j = 0; ok && j < n; j++) dsum += FF_AT(W, n, j, j)->length - 1;
        ok = ok && dsum == k * degM;
        for (slong i = 0; ok && i < nn; i++) st |= gr_poly_set(e + i, W + i, K);
        if (ok && found && st == GR_SUCCESS) {
            for (slong i = 0; i < nn; i++) st |= gr_poly_set(Q + i, e + i, K);
            ok = st == GR_SUCCESS && ff_wpopov_gr(Q, n, n, 1, C->shift, C->cap, K);
            for (slong i = 0; ok && i < n; i++) {
                slong key;
                if (ff_wpopov_lead(Q, n, i, 1, C->shift, &key) < 0) { ok = 0; break; }
                if (key <= k * *degden) { *found = k; break; }
            }
            if (*found) break;
        }
    }
    ok = ok && st == GR_SUCCESS;
    gr_poly_clear(dM, K); gr_poly_clear(D, K); gr_poly_clear(u, K); gr_poly_clear(w, K);
    for (slong i = 0; i < nn; i++) { gr_poly_clear(M + i, K); gr_poly_clear(Q + i, K); }
    for (slong i = 0; i < rows * n; i++) gr_poly_clear(W + i, K);
    for (slong q = 0; q < C->nterms; q++) gr_poly_clear(T + q, K);
    free(M); free(T); free(W); free(Q);
    return ok;
}

static void* ff_wp_image(void* vctx, const ff_mm_reduced* Rd, ff_img_field* G, slong* prof) {
    ff_wp_ctx* C = vctx;
    slong n = C->n, nn = n * n;
    ff_wp_img* I = malloc(sizeof *I);
    I->n = nn;
    I->e = malloc((size_t)nn * sizeof(gr_poly_struct));
    for (slong i = 0; i < nn; i++) gr_poly_init(I->e + i, G->K);
    nmod_poly_t scratch; nmod_poly_init(scratch, G->f->mod.n);
    int ok = 1;
    /* every input entry keeps its degree: the image starts from the same keys */
    for (slong i = 0; ok && i < nn; i++)
        ok = ff_img_poly(I->e + i, Rd->red + Rd->off[i], Rd->len[i], G, scratch) &&
             I->e[i].length == C->in[i].len;
    if (ok && C->N > 1) ok = ff_pw_power(I->e, C, Rd, G, scratch, C->N, NULL, NULL);
    ok = ok && ff_wpopov_gr(I->e, n, n, 1, C->shift, C->cap, G->K);
    for (slong i = 0; ok && i < n; i++) {
        slong key;
        slong col = ff_wpopov_lead(I->e, n, i, 1, C->shift, &key);
        if (col < 0) { ok = 0; break; }
        prof[2 * i] = C->big - key;
        prof[2 * i + 1] = col;
    }
    nmod_poly_clear(scratch);
    if (!ok) {
        for (slong i = 0; i < nn; i++) gr_poly_clear(I->e + i, G->K);
        free(I->e); free(I);
        return NULL;
    }
    return I;
}

static void ff_wp_extract(void* vctx, void* vimg, ff_img_field* G, const slong* prof,
                          nmod_poly_struct* out) {
    ff_wp_ctx* C = vctx;
    ff_wp_img* I = vimg;
    slong n = C->n;
    for (slong i = 0; i < n; i++)
        for (slong k = 0; k < n && ff_wp_row_used(C, i); k++) {
            const gr_poly_struct* x = FF_AT(I->e, n, i, k);
            slong len = ff_wp_entry_len(C, prof, i, k);
            for (slong d = 0; d < len; d++) {
                nmod_poly_struct* o = out + C->start[i * n + k] + d;
                if (d < x->length) ff_img_get(o, FF_ENTRY(x->coeffs, d, G->sz), G);
                else nmod_poly_zero(o);
            }
        }
}

static void ff_wp_img_clear(void* vctx, void* vimg, ff_img_field* G) {
    (void)vctx;
    ff_wp_img* I = vimg;
    for (slong i = 0; i < I->n; i++) gr_poly_clear(I->e + i, G->K);
    free(I->e); free(I);
}

/* Is the row vector v (n entries over K) in L(M), M upper triangular with
 * nonzero diagonal?  Back substitution, exact; v is consumed. */
static int ff_wp_in_module(gr_poly_struct* v, const gr_poly_struct* m, slong n, gr_ctx_t K) {
    gr_poly_t q, rem, tmp; gr_poly_init(q, K); gr_poly_init(rem, K); gr_poly_init(tmp, K);
    int ok = 1, st = GR_SUCCESS;
    for (slong j = 0; j < n && ok; j++) {
        if (v[j].length == 0) continue;
        st |= gr_poly_divrem(q, rem, v + j, FF_AT(m, n, j, j), K);
        if (st != GR_SUCCESS || rem->length != 0) { ok = 0; break; }
        for (slong k = j; k < n; k++) {
            if (FF_AT(m, n, j, k)->length == 0) continue;
            st |= gr_poly_mul(tmp, q, FF_AT(m, n, j, k), K);
            st |= gr_poly_sub(v + k, v + k, tmp, K);
        }
        if (st != GR_SUCCESS || v[j].length != 0) ok = 0;
    }
    gr_poly_clear(q, K); gr_poly_clear(rem, K); gr_poly_clear(tmp, K);
    return ok && st == GR_SUCCESS;
}

/* The certificate (ff_wpopov.h).  Full: (a) weak Popov shape with the
 * profile's keys and columns, (c) deg det R = deg det M, (b) L(R) inside L(M).
 * Partial: the selected row is nonzero with the profile's column and key,
 * key <= bound, and lies in L(M).  Exact, over K. */
static int ff_wp_check(const ff_wp_ctx* C, const slong* prof, ff_k0* Z) {
    gr_ctx_struct* K = Z->K;
    slong n = C->n, nn = n * n, nr = C->partial ? 1 : n;
    gr_poly_struct* r = malloc((size_t)(nr * n) * sizeof(gr_poly_struct));
    gr_poly_struct* m = malloc((size_t)nn * sizeof(gr_poly_struct));
    char* used = calloc((size_t)n, 1);
    for (slong i = 0; i < nr * n; i++) gr_poly_init(r + i, K);
    for (slong i = 0; i < nn; i++) gr_poly_init(m + i, K);
    int ok = 1;
    for (slong i = 0; i < nr * n && ok; i++) ok = ff_k0_poly(r + i, C->R + i, Z);
    for (slong i = 0; i < nn && ok; i++) ok = ff_k0_poly(m + i, C->in + i, Z);
    /* (a) the shape: the profile's columns (distinct) and keys */
    slong keysum = 0;
    for (slong g = 0; g < nr && ok; g++) {
        slong i = C->partial ? C->sel : g;
        slong key, col = ff_wpopov_lead(r, n, g, 1, C->shift, &key);
        ok = col >= 0 && col == prof[2 * i + 1] && key == C->big - prof[2 * i] && !used[col];
        if (ok) { used[col] = 1; keysum += key; }
        if (ok && C->partial) ok = key <= C->bound;
    }
    /* (c) deg det R (row reduced: Sum key - Sum shift) = deg det M (triangular) */
    if (ok && !C->partial) {
        slong shiftsum = 0, detdeg = 0;
        for (slong j = 0; j < n; j++) {
            shiftsum += C->shift[j];
            detdeg += FF_AT(m, n, j, j)->length - 1;
        }
        ok = keysum - shiftsum == detdeg;
    }
    /* (b) every row lies in L(M) */
    for (slong g = 0; g < nr && ok; g++) ok = ff_wp_in_module(FF_AT(r, n, g, 0), m, n, K);
    for (slong i = 0; i < nr * n; i++) gr_poly_clear(r + i, K);
    for (slong i = 0; i < nn; i++) gr_poly_clear(m + i, K);
    free(r); free(m); free(used);
    return ok;
}

static int ff_wp_certify(void* vctx, const fmpq* cand, const slong* prof, ff_k0* Z) {
    ff_wp_ctx* C = vctx;
    slong n = C->n, dmu = Z->isnf ? fmpq_poly_degree(Z->nf->pol) : 1;
    if (C->partial && C->sel < 0) return 0;
    slong nr = C->partial ? 1 : n;
    for (slong g = 0; g < nr; g++) {
        slong i = C->partial ? C->sel : g;
        for (slong k = 0; k < n; k++) {
            ff_qtpoly_struct* x = C->R + g * n + k;
            slong len = ff_wp_entry_len(C, prof, i, k);
            ff_qtpoly_set_length(x, len);
            for (slong d = 0; d < len; d++) {
                fmpq_poly_zero(x->c + d);
                slong base = (C->start[i * n + k] + d) * dmu;
                for (slong j = 0; j < dmu; j++) fmpq_poly_set_coeff_fmpq(x->c + d, j, cand + base + j);
            }
            ff_qtpoly_normalise(x);
        }
    }
    return ff_wp_check(C, prof, Z);
}

/* In scope: square, upper triangular, nonzero diagonal.  *big <- 1 + the
 * largest key of an entry (no key grows under the reduction). */
static int ff_wp_scope(const ff_qtpoly_struct* M, slong n, const slong* shift, slong* big) {
    if (n < 1) return 0;
    *big = 0;
    for (slong i = 0; i < n; i++)
        for (slong k = 0; k < n; k++) {
            const ff_qtpoly_struct* x = M + i * n + k;
            if ((k < i && x->len != 0) || (k == i && x->len == 0)) return 0;
            if (x->len > 0 && x->len + shift[k] > *big) *big = x->len + shift[k];
        }
    return 1;
}

static int ff_wp_run(ff_wp_ctx* C, const fmpq_poly_struct* mu, ff_mm_stats* stats) {
    ff_mm_problem P = { C, C->in, C->n * C->n + C->nterms, mu, 2 * C->n, 0, ff_wp_image, ff_wp_npos,
                        ff_wp_extract, ff_wp_img_clear, ff_wp_certify };
    return ff_mm_solve(&P, stats);
}

int ff_wpopov_modular(ff_qtpoly_struct* R, const ff_qtpoly_struct* M, slong n,
                      const slong* shift, slong cap, const fmpq_poly_struct* mu,
                      ff_mm_stats* stats) {
    if (stats) memset(stats, 0, sizeof *stats);
    slong big;
    if (!ff_wp_scope(M, n, shift, &big)) return 0;
    ff_wp_ctx C = { n, M, shift, cap, big, R, malloc((size_t)(n * n) * sizeof(slong)), 0, 0, -1,
                    1, NULL, NULL, 0 };
    int ok = ff_wp_run(&C, mu, stats);
    if (!ok)
        for (slong i = 0; i < n * n; i++) ff_qtpoly_set_length(R + i, 0);
    free(C.start);
    return ok;
}

int ff_wpopov_row_modular(ff_qtpoly_struct* v, slong* index, const ff_qtpoly_struct* M, slong n,
                          const slong* shift, slong cap, slong bound,
                          const fmpq_poly_struct* mu, ff_mm_stats* stats) {
    if (stats) memset(stats, 0, sizeof *stats);
    slong big;
    if (!ff_wp_scope(M, n, shift, &big)) return 0;
    ff_wp_ctx C = { n, M, shift, cap, big, v, malloc((size_t)(n * n) * sizeof(slong)), 1, bound, -1,
                    1, NULL, NULL, 0 };
    int ok = ff_wp_run(&C, mu, stats);
    if (ok) *index = C.sel;
    else for (slong k = 0; k < n; k++) ff_qtpoly_set_length(v + k, 0);
    free(C.start);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  The regular row of a power I^N                                     */
/* ------------------------------------------------------------------ */

int ff_wpopov_power_row(ff_qtpoly_struct* v, slong* Nout, const ff_qtpoly_struct* in,
                        slong n, slong nterms, const slong* off, const slong* tk,
                        slong Nmin, slong Nmax, const slong* shift, slong cap, slong degden,
                        const fmpq_poly_struct* mu, ff_mm_stats* stats) {
    if (stats) memset(stats, 0, sizeof *stats);
    slong big0;
    if (Nmin < 2 || Nmax < Nmin || !ff_wp_scope(in, n, shift, &big0)) return 0;
    slong degM = 0, maxshift = 0;
    for (slong j = 0; j < n; j++) {
        degM += in[j * n + j].len - 1;
        if (shift[j] > maxshift) maxshift = shift[j];
    }
    ff_wp_ctx C = { n, in, shift, cap, 0, v, malloc((size_t)(n * n) * sizeof(slong)), 1, 0, -1,
                    1, off, tk, nterms };
    /* the search: at two primes, the least N in [Nmin, Nmax] whose power has
     * a row of key <= N deg den (both must agree; 0 at both: none) */
    fmpq_poly_t mul; fmpq_poly_init(mul);
    if (mu && fmpq_poly_degree(mu) >= 1) fmpq_poly_make_monic(mul, mu);
    else fmpq_poly_set_coeff_si(mul, 1, 1);
    slong dmu = fmpq_poly_degree(mul);
    fmpz_t L; fmpz_init_set_ui(L, 1);
    for (slong i = 0; i < n * n + nterms; i++) ff_wp_lcm_den(L, in + i);
    fmpz_lcm(L, L, fmpq_poly_denref(mul));
    slong agreed = -1, seen = 0;
    int clash = 0;
    ulong p = UWORD(1) << 62;
    for (slong tries = 0; tries < 40 && seen < 2 && !clash; tries++) {
        p = n_nextprime(p, 1);
        if (fmpz_fdiv_ui(L, p) == 0) continue;
        nmod_poly_t mup, dm, gg; nmod_poly_init(mup, p); nmod_poly_init(dm, p); nmod_poly_init(gg, p);
        ff_reduce_fmpq_poly(mup, mul, p);
        nmod_poly_derivative(dm, mup);
        nmod_poly_gcd(gg, mup, dm);
        nmod_poly_factor_t fac; nmod_poly_factor_init(fac);
        if (nmod_poly_degree(mup) == dmu && nmod_poly_degree(gg) == 0) {
            nmod_poly_factor(fac, mup);
            slong best = 0;
            for (slong f = 1; f < fac->num; f++)
                if (nmod_poly_degree(fac->p + f) < nmod_poly_degree(fac->p + best)) best = f;
            ff_img_field G;
            ff_img_field_init(&G, fac->p + best, p);
            ff_mm_reduced Rd;
            ff_mm_reduced_init(&Rd, in, n * n + nterms, p);
            nmod_poly_t scratch; nmod_poly_init(scratch, p);
            gr_poly_struct* e = malloc((size_t)(n * n) * sizeof(gr_poly_struct));
            for (slong i = 0; i < n * n; i++) gr_poly_init(e + i, G.K);
            int ok = 1;
            for (slong i = 0; ok && i < n * n; i++)
                ok = ff_img_poly(e + i, Rd.red + Rd.off[i], Rd.len[i], &G, scratch) &&
                     e[i].length == in[i].len;
            slong found = 0;
            ok = ok && ff_pw_power(e, &C, &Rd, &G, scratch, Nmax, &found, &degden);
            if (ok) {
                if (found < Nmin) found = 0;
                if (seen == 0) agreed = found;
                else if (agreed != found) clash = 1;
                seen++;
            }
            for (slong i = 0; i < n * n; i++) gr_poly_clear(e + i, G.K);
            free(e);
            nmod_poly_clear(scratch);
            ff_mm_reduced_clear(&Rd);
            ff_img_field_clear(&G);
        }
        nmod_poly_factor_clear(fac);
        nmod_poly_clear(mup); nmod_poly_clear(dm); nmod_poly_clear(gg);
    }
    fmpz_clear(L);
    fmpq_poly_clear(mul);
    int ret = 0;
    if (seen == 2 && !clash && agreed == 0) {
        *Nout = 0;                     /* no N in range at either prime */
        ret = 1;
    } else if (seen == 2 && !clash) {
        /* the row of that power, from images */
        C.N = agreed;
        C.bound = agreed * degden;
        C.big = agreed * degM + maxshift + 1;
        if (ff_wp_run(&C, mu, stats)) { *Nout = agreed; ret = 1; }
    }
    if (!ret) for (slong k = 0; k < n; k++) ff_qtpoly_set_length(v + k, 0);
    free(C.start);
    return ret;
}

/* ------------------------------------------------------------------ */
/*  The row degrees modulo one prime of K: a certificate of absence    */
/* ------------------------------------------------------------------ */

static void ff_wp_lcm_den(fmpz_t L, const ff_qtpoly_struct* a) {
    for (slong d = 0; d < a->len; d++) fmpz_lcm(L, L, fmpq_poly_denref(a->c + d));
}

int ff_wpopov_keys_modp(slong* keys, ulong* pout, const ff_qtpoly_struct* M, slong n,
                        const slong* shift, slong cap, const ff_qtpoly_struct* den,
                        const fmpq_poly_struct* mu) {
    slong big;
    if (!ff_wp_scope(M, n, shift, &big) || den->len == 0) return 0;
    fmpq_poly_t mul; fmpq_poly_init(mul);
    if (mu && fmpq_poly_degree(mu) >= 1) fmpq_poly_make_monic(mul, mu);
    else fmpq_poly_set_coeff_si(mul, 1, 1);            /* Q: K = Q[t]/(t) */
    slong dmu = fmpq_poly_degree(mul);
    fmpz_t L; fmpz_init_set_ui(L, 1);
    for (slong i = 0; i < n * n; i++) ff_wp_lcm_den(L, M + i);
    ff_wp_lcm_den(L, den);
    fmpz_lcm(L, L, fmpq_poly_denref(mul));
    int done = 0;
    ulong p = UWORD(1) << 62;
    for (slong tries = 0; tries < 20 && !done; tries++) {
        p = n_nextprime(p, 1);
        if (fmpz_fdiv_ui(L, p) == 0) continue;
        nmod_poly_t mup, dm, gg; nmod_poly_init(mup, p); nmod_poly_init(dm, p); nmod_poly_init(gg, p);
        ff_reduce_fmpq_poly(mup, mul, p);
        nmod_poly_derivative(dm, mup);
        nmod_poly_gcd(gg, mup, dm);
        /* mu squarefree mod p: (p, f) is a prime of K with residue field
         * F_p[t]/(f), and Z_(p)[t]/(mu) localised there is a DVR */
        int good = nmod_poly_degree(mup) == dmu && nmod_poly_degree(gg) == 0;
        nmod_poly_factor_t fac; nmod_poly_factor_init(fac);
        if (good) {
            nmod_poly_factor(fac, mup);
            /* the factor of least degree: the cheapest residue field */
            slong best = 0;
            for (slong f = 1; f < fac->num; f++)
                if (nmod_poly_degree(fac->p + f) < nmod_poly_degree(fac->p + best)) best = f;
            ff_img_field G;
            ff_img_field_init(&G, fac->p + best, p);
            gr_poly_struct* e = malloc((size_t)(n * n) * sizeof(gr_poly_struct));
            for (slong i = 0; i < n * n; i++) gr_poly_init(e + i, G.K);
            gr_poly_t dg; gr_poly_init(dg, G.K);
            nmod_poly_t scratch; nmod_poly_init(scratch, p);
            nmod_poly_struct* red = NULL;
            slong nred = 0;
            int ok = 1;
            /* the images; the diagonal of M and den keep their degrees (their
             * leading coefficients are units at the prime) */
            for (slong i = 0; i < n * n + 1 && ok; i++) {
                const ff_qtpoly_struct* a = i < n * n ? M + i : den;
                gr_poly_struct* P = i < n * n ? e + i : dg;
                if (a->len > nred) {
                    red = realloc(red, (size_t)a->len * sizeof(nmod_poly_struct));
                    for (slong d = nred; d < a->len; d++) nmod_poly_init(red + d, p);
                    nred = a->len;
                }
                for (slong d = 0; d < a->len; d++) ff_reduce_fmpq_poly(red + d, a->c + d, p);
                ok = ff_img_poly(P, red, a->len, &G, scratch);
                if (ok && (i == n * n || i / n == i % n)) ok = P->length == a->len;
            }
            ok = ok && ff_wpopov_gr(e, n, n, 1, shift, cap, G.K);
            for (slong i = 0; i < n && ok; i++)
                ok = ff_wpopov_lead(e, n, i, 1, shift, keys + i) >= 0;
            if (ok) { *pout = p; done = 1; }
            for (slong d = 0; d < nred; d++) nmod_poly_clear(red + d);
            free(red);
            nmod_poly_clear(scratch);
            gr_poly_clear(dg, G.K);
            for (slong i = 0; i < n * n; i++) gr_poly_clear(e + i, G.K);
            free(e);
            ff_img_field_clear(&G);
        }
        nmod_poly_factor_clear(fac);
        nmod_poly_clear(mup); nmod_poly_clear(dm); nmod_poly_clear(gg);
    }
    fmpz_clear(L);
    fmpq_poly_clear(mul);
    return done;
}

#endif /* USE_FLINT */
