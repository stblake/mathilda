/*
 * ff_hnf.c -- Hermite normal forms over K[u]: the direct elimination over any
 * FLINT generic field, and the certified multi-modular form over Q and number
 * fields.  See ff_hnf.h for the contract and the certificate.
 */
#include "ff_hnf.h"

#ifdef USE_FLINT
#include <stdlib.h>
#include <string.h>

#include <flint/fmpq.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpq_vec.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_q.h>
#include "ff_fnx.h"
#include "core.h"                  /* tc_deadline_passed */

/* gr_poly_xgcd arrived in FLINT 3.2 (see flint_bridge.c). */
#if defined(__FLINT_RELEASE) && __FLINT_RELEASE >= 30200
#define FF_GR_POLY_XGCD gr_poly_xgcd
#else
#define FF_GR_POLY_XGCD gr_poly_xgcd_euclidean
#endif

#define FF_AT(e, nc, i, j) ((e) + (i) * (nc) + (j))
#define FF_ENTRY(ptr, i, sz) ((gr_ptr)((char*)(ptr) + (i) * (sz)))

/* ------------------------------------------------------------------ */
/*  The direct elimination                                             */
/* ------------------------------------------------------------------ */

int ff_hnf_gr(gr_poly_struct* e, slong nr, slong nc, const gr_poly_struct* D, gr_ctx_t K) {
    slong sz = gr_ctx_sizeof_elem(K);
    int st = GR_SUCCESS;
    gr_poly_t g, s, t, a, b, q, r1, r2, tmp, tmp2;
    gr_poly_init(g, K); gr_poly_init(s, K); gr_poly_init(t, K); gr_poly_init(a, K);
    gr_poly_init(b, K); gr_poly_init(q, K); gr_poly_init(r1, K); gr_poly_init(r2, K);
    gr_poly_init(tmp, K); gr_poly_init(tmp2, K);
    gr_ptr lc = gr_heap_init(K);
    int ok = 1;
    for (slong j = 0; j < nc && ok; j++) {
        /* pivot: least degree in column j among rows j.. */
        slong piv = -1, best = 0;
        for (slong i = j; i < nr; i++) {
            slong len = FF_AT(e, nc, i, j)->length;
            if (len > 0 && (piv < 0 || len < best)) { piv = i; best = len; }
        }
        if (piv < 0) { ok = 0; break; }
        if (piv != j)
            for (slong k = 0; k < nc; k++) gr_poly_swap(FF_AT(e, nc, j, k), FF_AT(e, nc, piv, k), K);
        for (slong i = j + 1; i < nr && ok; i++) {
            if (FF_AT(e, nc, i, j)->length == 0) continue;
            st |= gr_poly_set(a, FF_AT(e, nc, j, j), K);
            st |= gr_poly_set(b, FF_AT(e, nc, i, j), K);
            st |= FF_GR_POLY_XGCD(g, s, t, a, b, K);      /* s a + t b = g */
            st |= gr_poly_divexact(a, a, g, K);           /* a/g */
            st |= gr_poly_divexact(b, b, g, K);           /* b/g */
            for (slong k = j; k < nc; k++) {
                gr_poly_struct* rj = FF_AT(e, nc, j, k);
                gr_poly_struct* ri = FF_AT(e, nc, i, k);
                st |= gr_poly_set(r1, rj, K);
                st |= gr_poly_set(r2, ri, K);
                st |= gr_poly_mul(tmp, s, r1, K);
                st |= gr_poly_mul(tmp2, t, r2, K);
                st |= gr_poly_add(rj, tmp, tmp2, K);
                st |= gr_poly_mul(tmp, a, r2, K);
                st |= gr_poly_mul(tmp2, b, r1, K);
                st |= gr_poly_sub(ri, tmp, tmp2, K);
                if (D && k > j) {
                    st |= gr_poly_rem(rj, rj, D, K);
                    st |= gr_poly_rem(ri, ri, D, K);
                }
            }
            if (st != GR_SUCCESS) ok = 0;
        }
        if (!ok) break;
        /* monic pivot */
        gr_poly_struct* pv = FF_AT(e, nc, j, j);
        if (pv->length == 0) { ok = 0; break; }
        st |= gr_inv(lc, FF_ENTRY(pv->coeffs, pv->length - 1, sz), K);
        for (slong k = j; k < nc; k++)
            st |= gr_poly_mul_scalar(FF_AT(e, nc, j, k), FF_AT(e, nc, j, k), lc, K);
        if (st != GR_SUCCESS) ok = 0;
    }
    /* rows below the form must have vanished (always so modulo D) */
    for (slong i = nc; i < nr && ok; i++)
        for (slong k = 0; k < nc; k++)
            if (FF_AT(e, nc, i, k)->length != 0) { ok = 0; break; }
    /* reduce above the pivots, column by column */
    for (slong j = 0; j < nc && ok; j++) {
        gr_poly_struct* pv = FF_AT(e, nc, j, j);
        for (slong i = 0; i < j; i++) {
            gr_poly_struct* x = FF_AT(e, nc, i, j);
            if (x->length < pv->length) continue;
            st |= gr_poly_divrem(q, tmp, x, pv, K);
            for (slong k = j; k < nc; k++) {
                st |= gr_poly_mul(tmp, q, FF_AT(e, nc, j, k), K);
                st |= gr_poly_sub(FF_AT(e, nc, i, k), FF_AT(e, nc, i, k), tmp, K);
            }
        }
        if (st != GR_SUCCESS) ok = 0;
    }
    gr_heap_clear(lc, K);
    gr_poly_clear(g, K); gr_poly_clear(s, K); gr_poly_clear(t, K); gr_poly_clear(a, K);
    gr_poly_clear(b, K); gr_poly_clear(q, K); gr_poly_clear(r1, K); gr_poly_clear(r2, K);
    gr_poly_clear(tmp, K); gr_poly_clear(tmp2, K);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  The multi-modular Hermite form: a client of ff_mm_solve            */
/* ------------------------------------------------------------------ */

typedef struct {
    slong nr, nc;
    const ff_qtpoly_struct* in;    /* rows (nr*nc entries), then D            */
    ff_qtpoly_struct* H;           /* the answer, nc*nc                        */
    slong* start;                  /* first position of entry (i, k)          */
} ff_hnf_ctx;

typedef struct { gr_poly_struct* e; slong n; } ff_hnf_img;

/* positions of the coefficients of a Hermite form with diagonal degrees deg:
 * entry (i, k), k >= i, has deg[i] + 1 (k == i) or deg[k] (k > i) of them */
static slong ff_entry_len(const slong* deg, slong i, slong k) {
    return k < i ? 0 : (k == i ? deg[i] + 1 : deg[k]);
}

static slong ff_hnf_npos(void* vctx, const slong* deg) {
    ff_hnf_ctx* C = vctx;
    slong pos = 0;
    for (slong i = 0; i < C->nc; i++)
        for (slong k = 0; k < C->nc; k++) {
            C->start[i * C->nc + k] = pos;
            pos += ff_entry_len(deg, i, k);
        }
    return pos;
}

static void* ff_hnf_image(void* vctx, const ff_mm_reduced* R, ff_img_field* G, slong* deg) {
    ff_hnf_ctx* C = vctx;
    slong nr = C->nr, nc = C->nc, rows = nr + nc;
    ff_hnf_img* I = malloc(sizeof *I);
    I->n = rows * nc;
    I->e = malloc((size_t)I->n * sizeof(gr_poly_struct));
    for (slong i = 0; i < I->n; i++) gr_poly_init(I->e + i, G->K);
    nmod_poly_t scratch; nmod_poly_init(scratch, G->f->mod.n);
    gr_poly_t Dg; gr_poly_init(Dg, G->K);
    slong iD = nr * nc;
    int ok = ff_img_poly(Dg, R->red + R->off[iD], R->len[iD], G, scratch);
    ok = ok && Dg->length == C->in[iD].len;       /* D monic: its degree is kept */
    int st = GR_SUCCESS;
    for (slong i = 0; ok && i < nr * nc; i++) {
        ok = ff_img_poly(I->e + i, R->red + R->off[i], R->len[i], G, scratch);
        if (ok && I->e[i].length >= Dg->length) st |= gr_poly_rem(I->e + i, I->e + i, Dg, G->K);
    }
    for (slong k = 0; ok && k < nc; k++) st |= gr_poly_set(FF_AT(I->e, nc, nr + k, k), Dg, G->K);
    ok = ok && st == GR_SUCCESS && ff_hnf_gr(I->e, rows, nc, Dg, G->K);
    for (slong j = 0; ok && j < nc; j++) deg[j] = FF_AT(I->e, nc, j, j)->length - 1;
    gr_poly_clear(Dg, G->K);
    nmod_poly_clear(scratch);
    if (!ok) {
        for (slong i = 0; i < I->n; i++) gr_poly_clear(I->e + i, G->K);
        free(I->e); free(I);
        return NULL;
    }
    return I;
}

static void ff_hnf_extract(void* vctx, void* vimg, ff_img_field* G, const slong* deg, nmod_poly_struct* out) {
    ff_hnf_ctx* C = vctx;
    ff_hnf_img* I = vimg;
    slong nc = C->nc;
    for (slong i = 0; i < nc; i++)
        for (slong k = i; k < nc; k++) {
            const gr_poly_struct* x = FF_AT(I->e, nc, i, k);
            slong len = ff_entry_len(deg, i, k);
            for (slong d = 0; d < len; d++) {
                nmod_poly_struct* o = out + C->start[i * nc + k] + d;
                if (d < x->length) ff_img_get(o, FF_ENTRY(x->coeffs, d, G->sz), G);
                else nmod_poly_zero(o);
            }
        }
}

static void ff_hnf_img_clear(void* vctx, void* vimg, ff_img_field* G) {
    (void)vctx;
    ff_hnf_img* I = vimg;
    for (slong i = 0; i < I->n; i++) gr_poly_clear(I->e + i, G->K);
    free(I->e); free(I);
}

/* (a) the Hermite shape of H (given the degree profile) and (b) every
 * generator of span(rows) + D K[u]^nc reduces to 0 by H.  Exact. */
static int ff_hnf_check(const ff_qtpoly_struct* H, const slong* deg, const ff_qtpoly_struct* rows,
                        slong nr, slong nc, const ff_qtpoly_struct* D, ff_k0* Z) {
    gr_ctx_struct* K = Z->K;
    gr_poly_struct* h = malloc((size_t)(nc * nc) * sizeof(gr_poly_struct));
    gr_poly_struct* r = malloc((size_t)nc * sizeof(gr_poly_struct));
    for (slong i = 0; i < nc * nc; i++) gr_poly_init(h + i, K);
    for (slong k = 0; k < nc; k++) gr_poly_init(r + k, K);
    gr_poly_t q, rem, tmp; gr_poly_init(q, K); gr_poly_init(rem, K); gr_poly_init(tmp, K);
    int ok = 1, st = GR_SUCCESS;
    for (slong i = 0; i < nc * nc && ok; i++) ok = ff_k0_poly(h + i, H + i, Z);
    /* (a) shape */
    for (slong i = 0; i < nc && ok; i++)
        for (slong k = 0; k < nc && ok; k++) {
            const gr_poly_struct* x = FF_AT(h, nc, i, k);
            if (k < i) ok = x->length == 0;
            else if (k == i)
                ok = x->length == deg[i] + 1 &&
                     gr_is_one(FF_ENTRY(x->coeffs, x->length - 1, Z->sz), K) == T_TRUE;
            else ok = x->length <= deg[k];
        }
    /* (b) membership of the generators: the nr rows, then D e_k */
    for (slong g = 0; g < nr + nc && ok; g++) {
        for (slong k = 0; k < nc && ok; k++) {
            if (g < nr) ok = ff_k0_poly(r + k, FF_AT(rows, nc, g, k), Z);
            else if (k == g - nr) ok = ff_k0_poly(r + k, D, Z);
            else st |= gr_poly_zero(r + k, K);
        }
        for (slong j = 0; j < nc && ok; j++) {
            if (r[j].length == 0) continue;
            st |= gr_poly_divrem(q, rem, r + j, FF_AT(h, nc, j, j), K);
            if (st != GR_SUCCESS || rem->length != 0) { ok = 0; break; }
            for (slong k = j; k < nc; k++) {
                st |= gr_poly_mul(tmp, q, FF_AT(h, nc, j, k), K);
                st |= gr_poly_sub(r + k, r + k, tmp, K);
            }
            if (st != GR_SUCCESS || r[j].length != 0) ok = 0;
        }
    }
    gr_poly_clear(q, K); gr_poly_clear(rem, K); gr_poly_clear(tmp, K);
    for (slong i = 0; i < nc * nc; i++) gr_poly_clear(h + i, K);
    for (slong k = 0; k < nc; k++) gr_poly_clear(r + k, K);
    free(h); free(r);
    return ok && st == GR_SUCCESS;
}

static int ff_hnf_certify(void* vctx, const fmpq* cand, const slong* deg, ff_k0* Z) {
    ff_hnf_ctx* C = vctx;
    slong nc = C->nc, n = Z->isnf ? fmpq_poly_degree(Z->nf->pol) : 1;
    for (slong i = 0; i < nc * nc; i++) {
        slong len = ff_entry_len(deg, i / nc, i % nc);
        ff_qtpoly_set_length(C->H + i, len);
        for (slong d = 0; d < len; d++) {
            fmpq_poly_zero(C->H[i].c + d);
            slong base = (C->start[i] + d) * n;
            for (slong j = 0; j < n; j++) fmpq_poly_set_coeff_fmpq(C->H[i].c + d, j, cand + base + j);
        }
        ff_qtpoly_normalise(C->H + i);
    }
    return ff_hnf_check(C->H, deg, C->in, C->nr, nc, C->in + C->nr * nc, Z);
}

int ff_hnf_modular(ff_qtpoly_struct* H, const ff_qtpoly_struct* rows, slong nr, slong nc,
                   const ff_qtpoly_struct* D, const fmpq_poly_struct* mu, ff_mm_stats* stats) {
    if (stats) memset(stats, 0, sizeof *stats);
    if (nc < 1 || nr < 0 || D->len < 2 || !fmpq_poly_is_one(D->c + D->len - 1)) return 0;
    /* the inputs, contiguous (shallow copies: read only) */
    slong nin = nr * nc + 1;
    ff_qtpoly_struct* in = malloc((size_t)nin * sizeof(ff_qtpoly_struct));
    for (slong i = 0; i < nr * nc; i++) in[i] = rows[i];
    in[nr * nc] = *D;
    ff_hnf_ctx C = { nr, nc, in, H, malloc((size_t)(nc * nc) * sizeof(slong)) };
    ff_mm_problem P = { &C, in, nin, mu, nc, 0, ff_hnf_image, ff_hnf_npos, ff_hnf_extract,
                        ff_hnf_img_clear, ff_hnf_certify };
    int ok = ff_mm_solve(&P, stats);
    if (!ok)
        for (slong i = 0; i < nc * nc; i++) ff_qtpoly_set_length(H + i, 0);
    free(C.start);
    free(in);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Over Q(theta)(a): specialisation of the parameter and              */
/*  rational reconstruction (ff_hnf_param)                             */
/* ------------------------------------------------------------------ */

/* The t-polynomial over Q of the element c of K = Q(theta)(a) at a = v; 0 when
 * a denominator vanishes there. */
static int ffp_eval_elem(fmpq_poly_t out, gr_srcptr c, const fmpz_t v, ff_fnx_data* Dd) {
    fmpq_poly_zero(out);
    fmpz_t nv, dv; fmpz_init(nv); fmpz_init(dv);
    fmpq_t q; fmpq_init(q);
    fmpz* vals[1];
    vals[0] = (fmpz*)v;
    int ok = 1;
    for (slong j = 0; j < Dd->n && ok; j++) {
        const fmpz_mpoly_q_struct* x = FF_FNX_COEFF((gr_ptr)c, j);
        if (fmpz_mpoly_is_zero(fmpz_mpoly_q_numref(x), Dd->mctx)) continue;
        ok = fmpz_mpoly_evaluate_all_fmpz(nv, fmpz_mpoly_q_numref(x), vals, Dd->mctx) &&
             fmpz_mpoly_evaluate_all_fmpz(dv, fmpz_mpoly_q_denref(x), vals, Dd->mctx);
        if (!ok || fmpz_is_zero(dv)) { ok = 0; break; }
        fmpq_set_fmpz_frac(q, nv, dv);
        fmpq_poly_set_coeff_fmpq(out, j, q);
    }
    fmpq_clear(q); fmpz_clear(nv); fmpz_clear(dv);
    return ok;
}

static int ffp_eval_poly(ff_qtpoly_struct* a, const gr_poly_struct* P, const fmpz_t v, ff_fnx_data* Dd, slong sz) {
    ff_qtpoly_set_length(a, P->length);
    for (slong d = 0; d < P->length; d++)
        if (!ffp_eval_elem(a->c + d, FF_ENTRY(P->coeffs, d, sz), v, Dd)) return 0;
    ff_qtpoly_normalise(a);
    return 1;
}

/* The rational function num/den of a (fmpz_poly, in the one parameter) as an
 * element coefficient of K: x <- (pn dd)/(pd dn). */
static void ffp_set_ratfun(fmpz_mpoly_q_struct* x, const fmpq_poly_t num, const fmpq_poly_t den, ff_fnx_data* Dd) {
    fmpz_mpoly_struct* N = fmpz_mpoly_q_numref(x);
    fmpz_mpoly_struct* M = fmpz_mpoly_q_denref(x);
    fmpz_mpoly_zero(N, Dd->mctx); fmpz_mpoly_zero(M, Dd->mctx);
    fmpz_t c; fmpz_init(c);
    ulong e[1];
    for (slong d = 0; d < fmpq_poly_length(num); d++) {
        fmpz_mul(c, num->coeffs + d, fmpq_poly_denref(den));
        if (fmpz_is_zero(c)) continue;
        e[0] = (ulong)d;
        fmpz_mpoly_set_coeff_fmpz_ui(N, c, e, Dd->mctx);
    }
    for (slong d = 0; d < fmpq_poly_length(den); d++) {
        fmpz_mul(c, den->coeffs + d, fmpq_poly_denref(num));
        if (fmpz_is_zero(c)) continue;
        e[0] = (ulong)d;
        fmpz_mpoly_set_coeff_fmpz_ui(M, c, e, Dd->mctx);
    }
    fmpz_clear(c);
    fmpz_mpoly_q_canonicalise(x, Dd->mctx);
}

/* The polynomial of degree < n through (xs[m], ys[m]), m < n, by Newton's
 * divided differences over Q.  FLINT's fmpq_poly_interpolate_fmpz_fmpq_vec
 * does this but arrived after FLINT 3.0 (Ubuntu 24.04 LTS ships 3.0.1), so the
 * few lines are kept here.  0 when two abscissae coincide. */
static int ffp_interpolate(fmpq_poly_t V, const fmpz* xs, const fmpq* ys, slong n) {
    for (slong i = 0; i < n; i++)
        for (slong j = i + 1; j < n; j++)
            if (fmpz_equal(xs + i, xs + j)) return 0;
    fmpq* c = _fmpq_vec_init(n);
    for (slong i = 0; i < n; i++) fmpq_set(c + i, ys + i);
    fmpq_t d; fmpq_init(d);
    fmpz_t dx; fmpz_init(dx);
    for (slong k = 1; k < n; k++)
        for (slong i = n - 1; i >= k; i--) {
            fmpq_sub(d, c + i, c + i - 1);
            fmpz_sub(dx, xs + i, xs + i - k);
            fmpq_div_fmpz(c + i, d, dx);
        }
    fmpq_poly_t lin; fmpq_poly_init(lin);
    fmpq_poly_zero(V);
    fmpq_poly_set_fmpq(V, c + n - 1);
    for (slong i = n - 2; i >= 0; i--) {
        fmpq_poly_zero(lin);
        fmpq_poly_set_coeff_si(lin, 1, 1);
        fmpz_neg(dx, xs + i);
        fmpq_poly_set_coeff_fmpz(lin, 0, dx);
        fmpq_poly_mul(V, V, lin);
        fmpq_poly_t cst; fmpq_poly_init(cst);
        fmpq_poly_set_fmpq(cst, c + i);
        fmpq_poly_add(V, V, cst);
        fmpq_poly_clear(cst);
    }
    fmpq_poly_clear(lin);
    fmpz_clear(dx); fmpq_clear(d);
    _fmpq_vec_clear(c, n);
    return 1;
}

/* A rational function R of degree type (k, n - 1 - k), k = (n - 1)/2, through
 * the first n of the N points (xs, ys), by the extended Euclidean algorithm on
 * (prod (x - x_m), the interpolating polynomial), checked at the remaining
 * N - n points.  1 with num/den set, 0 when no such R exists or a check fails. */
static int ffp_ratrecon(fmpq_poly_t num, fmpq_poly_t den, const fmpz* xs, const fmpq* ys, slong N, slong nchk) {
    slong n = N - nchk;
    if (n < 1) return 0;
    int allsame = 1;
    for (slong m = 1; m < N && allsame; m++) allsame = fmpq_equal(ys + m, ys);
    if (allsame) {
        fmpq_poly_set_fmpq(num, ys); fmpq_poly_one(den);
        return 1;
    }
    fmpq_poly_t V, r0, r1, w0, w1, q, tmp, lin;
    fmpq_poly_init(V); fmpq_poly_init(r0); fmpq_poly_init(r1); fmpq_poly_init(w0);
    fmpq_poly_init(w1); fmpq_poly_init(q); fmpq_poly_init(tmp); fmpq_poly_init(lin);
    int ok = ffp_interpolate(V, xs, ys, n);
    if (ok) {
        fmpq_poly_one(r0);
        for (slong m = 0; m < n; m++) {
            fmpq_poly_zero(lin);
            fmpq_poly_set_coeff_si(lin, 1, 1);
            fmpz_t mx; fmpz_init(mx); fmpz_neg(mx, xs + m);
            fmpq_poly_set_coeff_fmpz(lin, 0, mx);
            fmpz_clear(mx);
            fmpq_poly_mul(r0, r0, lin);
        }
        fmpq_poly_set(r1, V);
        fmpq_poly_zero(w0); fmpq_poly_one(w1);
        slong k = (n - 1) / 2;
        while (!fmpq_poly_is_zero(r1) && fmpq_poly_degree(r1) > k) {
            fmpq_poly_divrem(q, tmp, r0, r1);
            fmpq_poly_swap(r0, r1); fmpq_poly_swap(r1, tmp);
            fmpq_poly_mul(tmp, q, w1);
            fmpq_poly_sub(tmp, w0, tmp);
            fmpq_poly_swap(w0, w1); fmpq_poly_swap(w1, tmp);
        }
        ok = !fmpq_poly_is_zero(w1) && fmpq_poly_degree(w1) <= n - 1 - k;
        if (ok) { fmpq_poly_set(num, r1); fmpq_poly_set(den, w1); }
    }
    /* the den has no root at a point, and the checks */
    fmpq_t dv, nv; fmpq_init(dv); fmpq_init(nv);
    for (slong m = 0; m < N && ok; m++) {
        fmpq_poly_evaluate_fmpz(dv, den, xs + m);
        if (fmpq_is_zero(dv)) { ok = 0; break; }
        if (m < n) continue;
        fmpq_poly_evaluate_fmpz(nv, num, xs + m);
        fmpq_div(nv, nv, dv);
        ok = fmpq_equal(nv, ys + m);
    }
    fmpq_clear(dv); fmpq_clear(nv);
    fmpq_poly_clear(V); fmpq_poly_clear(r0); fmpq_poly_clear(r1); fmpq_poly_clear(w0);
    fmpq_poly_clear(w1); fmpq_poly_clear(q); fmpq_poly_clear(tmp); fmpq_poly_clear(lin);
    return ok;
}

/* (a) the Hermite shape and (b) membership of every generator of
 * span(rows) + D K[u]^nc, over the generic field K (the check of ff_hnf_check
 * with gr arithmetic). */
static int ffp_check(const gr_poly_struct* h, const slong* deg, const gr_poly_struct* rows, slong nr, slong nc,
                     const gr_poly_struct* D, gr_ctx_t K) {
    slong sz = gr_ctx_sizeof_elem(K);
    int ok = 1, st = GR_SUCCESS;
    for (slong i = 0; i < nc && ok; i++)
        for (slong k = 0; k < nc && ok; k++) {
            const gr_poly_struct* x = FF_AT(h, nc, i, k);
            if (k < i) ok = x->length == 0;
            else if (k == i)
                ok = x->length == deg[i] + 1 &&
                     gr_is_one(FF_ENTRY(x->coeffs, x->length - 1, sz), K) == T_TRUE;
            else ok = x->length <= deg[k];
        }
    gr_poly_struct* r = malloc((size_t)nc * sizeof(gr_poly_struct));
    for (slong k = 0; k < nc; k++) gr_poly_init(r + k, K);
    gr_poly_t q, rem, tmp; gr_poly_init(q, K); gr_poly_init(rem, K); gr_poly_init(tmp, K);
    for (slong g = 0; g < nr + nc && ok; g++) {
        for (slong k = 0; k < nc; k++) {
            if (g < nr) st |= gr_poly_set(r + k, FF_AT(rows, nc, g, k), K);
            else if (k == g - nr) st |= gr_poly_set(r + k, D, K);
            else st |= gr_poly_zero(r + k, K);
        }
        for (slong j = 0; j < nc && ok; j++) {
            if (r[j].length == 0) continue;
            st |= gr_poly_divrem(q, rem, r + j, FF_AT(h, nc, j, j), K);
            if (st != GR_SUCCESS || rem->length != 0) { ok = 0; break; }
            for (slong k = j; k < nc; k++) {
                st |= gr_poly_mul(tmp, q, FF_AT(h, nc, j, k), K);
                st |= gr_poly_sub(r + k, r + k, tmp, K);
            }
            if (st != GR_SUCCESS || r[j].length != 0) ok = 0;
        }
    }
    gr_poly_clear(q, K); gr_poly_clear(rem, K); gr_poly_clear(tmp, K);
    for (slong k = 0; k < nc; k++) gr_poly_clear(r + k, K);
    free(r);
    return ok && st == GR_SUCCESS;
}

#define FFP_MAX_POINTS 32

int ff_hnf_param(gr_poly_struct* H, const gr_poly_struct* rows, slong nr, slong nc,
                 const gr_poly_struct* D, gr_ctx_t K) {
    ff_fnx_data* Dd = FF_FNX_DATA(K);
    if (Dd->nvars != 1 || Dd->muq || nc < 1 || nr < 1 || D->length < 2) return 0;
    slong sz = gr_ctx_sizeof_elem(K), n = Dd->n;
    if (gr_is_one(FF_ENTRY(D->coeffs, D->length - 1, sz), K) != T_TRUE) return 0;
    fmpq_poly_t mu; fmpq_poly_init(mu);
    if (n >= 2) for (slong j = 0; j <= n; j++) fmpq_poly_set_coeff_fmpq(mu, j, Dd->mu + j);
    /* the points: a = v, its form over Q(theta) and its profile */
    slong cap = FFP_MAX_POINTS, np = 0;
    fmpz* xs = _fmpz_vec_init(cap);
    ff_qtpoly_struct** Hs = calloc((size_t)cap, sizeof(ff_qtpoly_struct*));
    slong** prof = calloc((size_t)cap, sizeof(slong*));
    ff_qtpoly_struct* rq = malloc((size_t)(nr * nc) * sizeof(ff_qtpoly_struct));
    for (slong i = 0; i < nr * nc; i++) ff_qtpoly_init(rq + i);
    ff_qtpoly_struct Dq; ff_qtpoly_init(&Dq);
    fmpz_t v; fmpz_init(v);
    slong vi = 0, tried = 0, target = 8;
    int done = 0;
    fmpq* ys = _fmpq_vec_init(cap);
    fmpz* xu = _fmpz_vec_init(cap);
    fmpq_poly_t num, den, tp; fmpq_poly_init(num); fmpq_poly_init(den); fmpq_poly_init(tp);
    gr_poly_struct* cand = malloc((size_t)(nc * nc) * sizeof(gr_poly_struct));
    for (slong i = 0; i < nc * nc; i++) gr_poly_init(cand + i, K);
    gr_ptr el = gr_heap_init(K);
    while (!done && target <= cap) {
        /* gather until target points share the least profile */
        for (;;) {
            if (tc_deadline_passed()) goto out;
            /* the least total degree and the points that have it */
            slong best = -1, cnt = 0;
            for (slong m = 0; m < np; m++) {
                slong s = 0;
                for (slong i = 0; i < nc; i++) s += prof[m][i];
                if (best < 0 || s < best) best = s;
            }
            for (slong m = 0; m < np; m++) {
                slong s = 0;
                for (slong i = 0; i < nc; i++) s += prof[m][i];
                if (s == best) cnt++;
            }
            if (np > 0 && cnt >= target) break;
            if (np >= cap || tried > 4 * cap) goto out;
            /* a = 7, -8, 9, -10, ... (away from the small special values) */
            vi++; tried++;
            fmpz_set_si(v, (vi % 2 ? 1 : -1) * (slong)(6 + vi));
            int ok = 1;
            for (slong i = 0; i < nr * nc && ok; i++) ok = ffp_eval_poly(rq + i, rows + i, v, Dd, sz);
            ok = ok && ffp_eval_poly(&Dq, D, v, Dd, sz) && Dq.len == D->length;
            if (!ok) continue;
            ff_qtpoly_struct* Hk = malloc((size_t)(nc * nc) * sizeof(ff_qtpoly_struct));
            for (slong i = 0; i < nc * nc; i++) ff_qtpoly_init(Hk + i);
            if (!ff_hnf_modular(Hk, rq, nr, nc, &Dq, n >= 2 ? mu : NULL, NULL)) {
                for (slong i = 0; i < nc * nc; i++) ff_qtpoly_clear(Hk + i);
                free(Hk);
                continue;
            }
            fmpz_set(xs + np, v);
            Hs[np] = Hk;
            prof[np] = malloc((size_t)nc * sizeof(slong));
            for (slong i = 0; i < nc; i++) prof[np][i] = Hk[i * nc + i].len - 1;
            np++;
        }
        /* the points of the least total degree (a bad point has a smaller
         * module, so a larger total: deg det only rises under specialisation),
         * and among them the most frequent profile */
        slong best = -1, ref = -1, refcnt = 0, nu = 0;
        for (slong m = 0; m < np; m++) {
            slong s = 0;
            for (slong i = 0; i < nc; i++) s += prof[m][i];
            if (best < 0 || s < best) best = s;
        }
        for (slong m = 0; m < np; m++) {
            slong s = 0, c = 0;
            for (slong i = 0; i < nc; i++) s += prof[m][i];
            if (s != best) continue;
            for (slong m2 = 0; m2 < np; m2++) {
                int same = 1;
                for (slong i = 0; i < nc && same; i++) same = prof[m2][i] == prof[m][i];
                c += same;
            }
            if (c > refcnt) { refcnt = c; ref = m; }
        }
        slong* use = malloc((size_t)np * sizeof(slong));
        for (slong m = 0; m < np; m++) {
            int same = 1;
            for (slong i = 0; i < nc && same; i++) same = prof[m][i] == prof[ref][i];
            if (same) use[nu++] = m;
        }
        const slong* dg = prof[ref];
        int ok = nu >= target;
        for (slong m = 0; m < nu; m++) fmpz_set(xu + m, xs + use[m]);
        /* each coefficient (entry (i, k), u^d, t^j) reconstructed from the points */
        for (slong i = 0; i < nc && ok; i++)
            for (slong k = 0; k < nc && ok; k++) {
                gr_poly_struct* P = cand + i * nc + k;
                int st = gr_poly_zero(P, K);
                slong len = k < i ? 0 : (k == i ? dg[i] + 1 : dg[k]);
                for (slong d = 0; d < len && ok; d++) {
                    st |= gr_zero(el, K);
                    for (slong j = 0; j < n && ok; j++) {
                        for (slong m = 0; m < nu; m++) {
                            const ff_qtpoly_struct* e = Hs[use[m]] + i * nc + k;
                            if (d < e->len) fmpq_poly_get_coeff_fmpq(ys + m, e->c + d, j);
                            else fmpq_zero(ys + m);
                        }
                        /* the fewest points that reproduce all the others: most
                         * coefficients have a small degree in a, and the Euclidean
                         * steps over Q cost with the number of points */
                        ok = 0;
                        for (slong nt = 1; nt <= nu - 2 && !ok; nt = nt < 4 ? nt + 1 : nt + nt / 2) {
                            ok = ffp_ratrecon(num, den, xu, ys, nu, nu - nt);
                            if (!ok && nt < nu - 2 && nt + nt / 2 > nu - 2 && nt >= 4) {
                                ok = ffp_ratrecon(num, den, xu, ys, nu, 2);
                                break;
                            }
                        }
                        if (ok) ffp_set_ratfun(FF_FNX_COEFF(el, j), num, den, Dd);
                    }
                    if (ok) st |= gr_poly_set_coeff_scalar(P, d, el, K);
                }
                if (st != GR_SUCCESS) ok = 0;
            }
        free(use);
        if (ok) ok = ffp_check(cand, dg, rows, nr, nc, D, K);

        if (ok) {
            for (slong i = 0; i < nc * nc; i++) gr_poly_swap(H + i, cand + i, K);
            done = 1;
        } else {
            target *= 2;
        }
    }
out:
    gr_heap_clear(el, K);
    for (slong i = 0; i < nc * nc; i++) gr_poly_clear(cand + i, K);
    free(cand);
    fmpq_poly_clear(num); fmpq_poly_clear(den); fmpq_poly_clear(tp);
    _fmpq_vec_clear(ys, cap);
    _fmpz_vec_clear(xu, cap);
    for (slong m = 0; m < np; m++) {
        for (slong i = 0; i < nc * nc; i++) ff_qtpoly_clear(Hs[m] + i);
        free(Hs[m]); free(prof[m]);
    }
    free(Hs); free(prof);
    for (slong i = 0; i < nr * nc; i++) ff_qtpoly_clear(rq + i);
    free(rq);
    ff_qtpoly_clear(&Dq);
    fmpz_clear(v);
    _fmpz_vec_clear(xs, cap);
    fmpq_poly_clear(mu);
    return done;
}

#endif /* USE_FLINT */
