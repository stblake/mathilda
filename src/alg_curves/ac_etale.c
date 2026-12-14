/*
 * ac_etale.c
 * ----------
 * The fibre of a curve over a prime, split into singular Puiseux classes and
 * the etale algebra of its simple roots (see ac_etale.h).
 */
#include "ac_etale.h"
#include "ac_internal.h"

#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

void ac_etale_list_init(AcEtaleList* L) { memset(L, 0, sizeof *L); }

void ac_etale_list_clear(AcEtaleList* L) {
    for (slong i = 0; i < L->num; i++) {
        AcEtale* E = L->e + i;
        gr_ctx_struct* R = E->F->K;
        gr_poly_clear(E->s, R);
        for (slong t = 0; t < E->prec; t++) gr_poly_clear(E->W + t, R);
        flint_free(E->W);
        ac_nf_elem_free(E->alpha, E->F);
        if (E->extra) ac_nf_elem_free(E->extra, E->F);
        ac_nf_free(E->F);
    }
    flint_free(L->e);
    memset(L, 0, sizeof *L);
}

/* ---- arithmetic in A[[T]] (A = F[y]/(s)) ----------------------------------- */

static int amul(gr_poly_t r, const gr_poly_t a, const gr_poly_t b, const gr_poly_t s, gr_ctx_struct* R) {
    gr_poly_t t, q;
    gr_poly_init(t, R);
    gr_poly_init(q, R);
    int st = gr_poly_mul(t, a, b, R);
    st |= gr_poly_divrem(q, r, t, s, R);
    gr_poly_clear(t, R);
    gr_poly_clear(q, R);
    return st;
}

/* c = a * b mod T^n for A-series (arrays of n polys). */
static int smul(gr_poly_struct* c, const gr_poly_struct* a, const gr_poly_struct* b, slong n,
                const gr_poly_t s, gr_ctx_struct* R) {
    int st = GR_SUCCESS;
    gr_poly_t p;
    gr_poly_init(p, R);
    gr_poly_struct* acc = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    for (slong t = 0; t < n; t++) {
        gr_poly_init(acc + t, R);
        for (slong i = 0; i <= t; i++) {
            if (a[i].length == 0 || b[t - i].length == 0) continue;
            st |= amul(p, a + i, b + t - i, s, R);
            st |= gr_poly_add(acc + t, acc + t, p, R);
        }
    }
    for (slong t = 0; t < n; t++) {
        gr_poly_swap(c + t, acc + t, R);
        gr_poly_clear(acc + t, R);
    }
    flint_free(acc);
    gr_poly_clear(p, R);
    return st;
}

/* Sum_j S_j(T) W^j for scalar series S_j (gr_poly in T over F), as an A-series. */
static int horner_scalar(gr_poly_struct* out, const gr_poly_struct* S, slong len,
                         const gr_poly_struct* W, slong n, const gr_poly_t s, gr_ctx_struct* R) {
    int st = GR_SUCCESS;
    for (slong t = 0; t < n; t++) st |= gr_poly_zero(out + t, R);
    gr_ptr c = gr_heap_init(R);
    for (slong j = len - 1; j >= 0; j--) {
        if (j < len - 1) st |= smul(out, out, W, n, s, R);
        for (slong t = 0; t < n && t < S[j].length; t++) {
            st |= gr_poly_get_coeff_scalar(c, S + j, t, R);
            gr_poly_t cc;
            gr_poly_init(cc, R);
            st |= gr_poly_set_scalar(cc, c, R);
            st |= gr_poly_add(out + t, out + t, cc, R);
            gr_poly_clear(cc, R);
        }
    }
    gr_heap_clear(c, R);
    return st;
}

/* a(alpha + T) mod T^n (scalar series). */
static int at_shift(gr_poly_t out, const gr_poly_t a, gr_srcptr alpha, slong n, gr_ctx_struct* R) {
    int st = gr_poly_taylor_shift(out, a, alpha, R);
    st |= gr_poly_truncate(out, out, n, R);
    return st;
}

int ac_etale_series(gr_poly_struct* out, const AcEtale* E, const gr_poly_struct* A, slong len, slong n) {
    gr_ctx_struct* R = E->F->K;
    gr_poly_struct* S = flint_malloc((size_t)(len > 0 ? len : 1) * sizeof(gr_poly_struct));
    int st = GR_SUCCESS;
    for (slong j = 0; j < len; j++) {
        gr_poly_init(S + j, R);
        st |= at_shift(S + j, A + j, E->alpha, n, R);
    }
    st |= horner_scalar(out, S, len, E->W, n, E->s, R);
    for (slong j = 0; j < len; j++) gr_poly_clear(S + j, R);
    flint_free(S);
    return st == GR_SUCCESS;
}

int ac_etale_mul_scalar_series(gr_poly_struct* out, const AcEtale* E, const gr_poly_struct* a,
                               const gr_poly_t b, slong n) {
    gr_ctx_struct* R = E->F->K;
    int st = GR_SUCCESS;
    gr_ptr c = gr_heap_init(R);
    gr_poly_t p;
    gr_poly_init(p, R);
    gr_poly_struct* acc = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    for (slong t = 0; t < n; t++) {
        gr_poly_init(acc + t, R);
        for (slong i = 0; i <= t; i++) {
            if (t - i >= b->length || a[i].length == 0) continue;
            st |= gr_poly_get_coeff_scalar(c, b, t - i, R);
            st |= gr_poly_mul_scalar(p, a + i, c, R);
            st |= gr_poly_add(acc + t, acc + t, p, R);
        }
    }
    for (slong t = 0; t < n; t++) {
        gr_poly_swap(out + t, acc + t, R);
        gr_poly_clear(acc + t, R);
    }
    flint_free(acc);
    gr_poly_clear(p, R);
    gr_heap_clear(c, R);
    return st == GR_SUCCESS;
}

int ac_etale_conditions(const AcEtale* E, slong d, slong dp, slong nK, gr_srcptr scal,
                        gr_poly_struct* const* N, const gr_poly_struct* Q, slong prec,
                        AcRowFn addrow, void* rows) {
    AcNF* F = E->F;
    gr_ctx_struct* R = F->K;
    if (prec > E->prec) return 0;
    int st = GR_SUCCESS;
    slong sz = R->sizeof_elem;
    /* X^t = (alpha + T)^t */
    gr_poly_struct* PX = flint_malloc((size_t)(dp + 1) * sizeof(gr_poly_struct));
    gr_poly_t mono;
    gr_poly_init(mono, R);
    for (slong t = 0; t < dp; t++) {
        gr_poly_init(PX + t, R);
        st |= gr_poly_zero(mono, R);
        st |= gr_poly_set_coeff_si(mono, t, 1, R);
        st |= at_shift(PX + t, mono, E->alpha, prec, R);
    }
    gr_poly_clear(mono, R);
    slong nu = d * dp * nK;
    gr_poly_struct** col = flint_malloc((size_t)(nu + 1) * sizeof(gr_poly_struct*));
    for (slong j = 0; j <= nu; j++) {
        col[j] = flint_malloc((size_t)prec * sizeof(gr_poly_struct));
        for (slong t = 0; t < prec; t++) gr_poly_init(col[j] + t, R);
    }
    gr_poly_struct* Ns = flint_malloc((size_t)prec * sizeof(gr_poly_struct));
    gr_poly_struct* NQ = flint_malloc((size_t)prec * sizeof(gr_poly_struct));
    gr_poly_struct* tmp = flint_malloc((size_t)prec * sizeof(gr_poly_struct));
    for (slong t = 0; t < prec; t++) { gr_poly_init(Ns + t, R); gr_poly_init(NQ + t, R); gr_poly_init(tmp + t, R); }
    gr_poly_t Qs;
    gr_poly_init(Qs, R);
    int ok = st == GR_SUCCESS;
    for (slong i = 0; ok && i <= d; i++) {
        ok = ac_etale_series(Ns, E, N[i], i + 1, prec);
        if (!ok) break;
        if (i == d) {
            for (slong t = 0; t < prec; t++) st |= gr_poly_set(col[nu] + t, Ns + t, R);
            break;
        }
        st |= at_shift(Qs, Q + i, E->alpha, prec, R);
        ok = ac_etale_mul_scalar_series(NQ, E, Ns, Qs, prec);
        for (slong t = 0; ok && t < dp; t++) {
            ok = ac_etale_mul_scalar_series(tmp, E, NQ, PX + t, prec);
            for (slong k = 0; ok && k < nK; k++)
                for (slong u = 0; u < prec; u++) {
                    gr_poly_struct* dst = col[(i * dp + t) * nK + k] + u;
                    if (scal) st |= gr_poly_mul_scalar(dst, tmp + u, (const char*)scal + k * sz, R);
                    else st |= gr_poly_set(dst, tmp + u, R);
                }
        }
    }
    gr_srcptr* coef = flint_malloc((size_t)(nu + 1) * sizeof(gr_srcptr));
    gr_ptr zero = ac_nf_elem_new(F);
    st |= gr_zero(zero, R);
    for (slong u = 0; ok && u < prec; u++)
        for (slong b = 0; b < E->m; b++) {
            for (slong j = 0; j <= nu; j++)
                coef[j] = b < col[j][u].length ? mth_gr_poly_coeff_srcptr(col[j] + u, b, R) : zero;
            addrow(rows, coef, F);
        }
    ac_nf_elem_free(zero, F);
    flint_free(coef);
    for (slong j = 0; j <= nu; j++) {
        for (slong t = 0; t < prec; t++) gr_poly_clear(col[j] + t, R);
        flint_free(col[j]);
    }
    flint_free(col);
    for (slong t = 0; t < prec; t++) { gr_poly_clear(Ns + t, R); gr_poly_clear(NQ + t, R); gr_poly_clear(tmp + t, R); }
    flint_free(Ns); flint_free(NQ); flint_free(tmp);
    for (slong t = 0; t < dp; t++) gr_poly_clear(PX + t, R);
    flint_free(PX);
    gr_poly_clear(Qs, R);
    return ok && st == GR_SUCCESS;
}

/* ---- the etale lift ---------------------------------------------------------- */

/* W in A[[T]] with g(alpha + T, W) = 0, W(0) = y mod s; Newton, one step per
 * precision (n is small: k + 1). */
static int etale_lift(AcEtale* E, const gr_poly_struct* c, slong len) {
    gr_ctx_struct* R = E->F->K;
    slong n = E->prec;
    int st = GR_SUCCESS;
    /* scalar series g_j(alpha + T) and their y-derivative coefficients */
    gr_poly_struct* S = flint_malloc((size_t)len * sizeof(gr_poly_struct));
    gr_poly_struct* Sd = flint_malloc((size_t)(len > 1 ? len - 1 : 1) * sizeof(gr_poly_struct));
    for (slong j = 0; j < len; j++) {
        gr_poly_init(S + j, R);
        st |= at_shift(S + j, c + j, E->alpha, n, R);
    }
    for (slong j = 1; j < len; j++) {
        gr_poly_init(Sd + j - 1, R);
        st |= mth_gr_poly_mul_si(Sd + j - 1, S + j, j, R);
    }
    E->W = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    for (slong t = 0; t < n; t++) gr_poly_init(E->W + t, R);
    /* W(0) = y mod s */
    {
        gr_poly_t yv;
        gr_poly_init(yv, R);
        st |= gr_poly_set_coeff_si(yv, 1, 1, R);
        gr_poly_t q;
        gr_poly_init(q, R);
        st |= gr_poly_divrem(q, E->W + 0, yv, E->s, R);
        gr_poly_clear(q, R);
        gr_poly_clear(yv, R);
    }
    /* the inverse of g_y(alpha, y) mod s */
    gr_poly_struct* G = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    gr_poly_struct* Gd = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    gr_poly_struct* D = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    for (slong t = 0; t < n; t++) { gr_poly_init(G + t, R); gr_poly_init(Gd + t, R); gr_poly_init(D + t, R); }
    gr_poly_t inv0, gg, u, v;
    gr_poly_init(inv0, R);
    gr_poly_init(gg, R);
    gr_poly_init(u, R);
    gr_poly_init(v, R);
    st |= horner_scalar(Gd, Sd, len - 1, E->W, 1, E->s, R);
    st |= ac_nf_poly_xgcd(gg, u, v, Gd + 0, E->s, E->F);            /* u g_y + v s = gg (const) */
    int ok = st == GR_SUCCESS && gg->length == 1;
    if (ok) {
        gr_ptr gi = gr_heap_init(R);
        st |= gr_inv(gi, mth_gr_poly_coeff_srcptr(gg, 0, R), R);
        st |= gr_poly_mul_scalar(inv0, u, gi, R);
        gr_heap_clear(gi, R);
        gr_poly_t q, r;
        gr_poly_init(q, R);
        gr_poly_init(r, R);
        st |= gr_poly_divrem(q, r, inv0, E->s, R);
        gr_poly_swap(inv0, r, R);
        gr_poly_clear(q, R);
        gr_poly_clear(r, R);
    }
    /* Newton: W <- W - G / G_y, precision doubling (linear steps are enough
     * at this size: one correction per T-degree would also do) */
    for (slong cur = 1; ok && cur < n; cur = FLINT_MIN(2 * cur, n)) {
        slong p = FLINT_MIN(2 * cur, n);
        st |= horner_scalar(G, S, len, E->W, p, E->s, R);
        st |= horner_scalar(Gd, Sd, len - 1, E->W, p, E->s, R);
        /* D = 1/Gd mod T^p: D0 = inv0, D_t = -inv0 Sum_(i>=1) Gd_i D_(t-i) */
        st |= gr_poly_set(D + 0, inv0, R);
        gr_poly_t acc, pr;
        gr_poly_init(acc, R);
        gr_poly_init(pr, R);
        for (slong t = 1; t < p; t++) {
            st |= gr_poly_zero(acc, R);
            for (slong i = 1; i <= t; i++) {
                st |= amul(pr, Gd + i, D + t - i, E->s, R);
                st |= gr_poly_add(acc, acc, pr, R);
            }
            st |= amul(D + t, acc, inv0, E->s, R);
            st |= gr_poly_neg(D + t, D + t, R);
        }
        gr_poly_clear(acc, R);
        gr_poly_clear(pr, R);
        /* W -= G D */
        gr_poly_struct* C = flint_malloc((size_t)p * sizeof(gr_poly_struct));
        for (slong t = 0; t < p; t++) gr_poly_init(C + t, R);
        st |= smul(C, G, D, p, E->s, R);
        for (slong t = 0; t < p; t++) st |= gr_poly_sub(E->W + t, E->W + t, C + t, R);
        for (slong t = 0; t < p; t++) gr_poly_clear(C + t, R);
        flint_free(C);
        if (p == n) break;
    }
    gr_poly_clear(inv0, R);
    gr_poly_clear(gg, R);
    gr_poly_clear(u, R);
    gr_poly_clear(v, R);
    for (slong t = 0; t < n; t++) { gr_poly_clear(G + t, R); gr_poly_clear(Gd + t, R); gr_poly_clear(D + t, R); }
    flint_free(G);
    flint_free(Gd);
    flint_free(D);
    for (slong j = 0; j < len; j++) gr_poly_clear(S + j, R);
    for (slong j = 1; j < len; j++) gr_poly_clear(Sd + j - 1, R);
    flint_free(S);
    flint_free(Sd);
    return ok && st == GR_SUCCESS;
}

/* ---- ordinary multiple points --------------------------------------------------- */

/* A-series a + b (same length n). */
static void sadd(gr_poly_struct* a, const gr_poly_struct* b, slong n, gr_ctx_struct* R, int* st) {
    for (slong t = 0; t < n; t++) *st |= gr_poly_add(a + t, a + t, b + t, R);
}

/* The chart G(u, v) (over F) at an ordinary point of multiplicity h >= 2: the
 * lowest form G_h(u, v) = Sum_(i+j=h) G_ij u^i v^j has phi(xi) = G_h(1, xi) of
 * degree h (no vertical tangent) and squarefree.  Then the h branches are
 * smooth and unramified over x: v = T (xi + V(T)), xi a root of phi, V(0) = 0,
 * with H(U, V) = U^-h G(U, U (xi + V)) and H_V(0, 0) = phi'(xi) a unit of
 * A = F[xi]/(phi).  Appends the etale record (W = y0 + T xi + T V) and returns
 * 1; 0 when the point is not ordinary (the caller runs Duval). */
static int try_ordinary(const AcLoc* G, AcNF* F, gr_srcptr alpha, gr_srcptr y0, gr_srcptr extra,
                        slong kprec, AcEtaleList* et) {
    gr_ctx_struct* R = F->K;
    slong h = ac_loc_order(G);
    if (h < 2 || G->len <= h) return 0;
    int st = GR_SUCCESS;
    /* phi(xi) = Sum_j G_(h-j, j) xi^j */
    gr_poly_t phi;
    gr_poly_init(phi, R);
    gr_ptr c = gr_heap_init(R);
    for (slong j = 0; j <= h; j++) {
        if (h - j < G->c[j].length) {
            st |= gr_poly_get_coeff_scalar(c, G->c + j, h - j, R);
            st |= gr_poly_set_coeff_scalar(phi, j, c, R);
        }
    }
    int ok = st == GR_SUCCESS && phi->length == h + 1;
    if (ok) {
        gr_poly_t d, g;
        gr_poly_init(d, R);
        gr_poly_init(g, R);
        st |= gr_poly_derivative(d, phi, R);
        st |= ac_nf_poly_gcd(g, phi, d, F);
        ok = st == GR_SUCCESS && g->length == 1;
        gr_poly_clear(d, R);
        gr_poly_clear(g, R);
    }
    if (!ok) {
        gr_heap_clear(c, R);
        gr_poly_clear(phi, R);
        return 0;
    }
    st |= gr_poly_make_monic(phi, phi, R);
    slong n = kprec;                       /* V to precision kprec: W to kprec + 1 */
    /* H_l(U) = Sum_(i,j) G_ij binom(j, l) xi^(j-l) U^(i+j-h), l <= deg_v G */
    slong L = G->len;
    gr_poly_struct** H = flint_malloc((size_t)L * sizeof(gr_poly_struct*));
    for (slong l = 0; l < L; l++) {
        H[l] = flint_malloc((size_t)n * sizeof(gr_poly_struct));
        for (slong t = 0; t < n; t++) gr_poly_init(H[l] + t, R);
    }
    gr_poly_t xp, term, q, r;
    gr_poly_init(xp, R); gr_poly_init(term, R); gr_poly_init(q, R); gr_poly_init(r, R);
    fmpz_t bin;
    fmpz_init(bin);
    for (slong j = 0; j < L; j++) {
        for (slong i = 0; i < G->c[j].length; i++) {
            slong t = i + j - h;
            if (t < 0 || t >= n) continue;
            st |= gr_poly_get_coeff_scalar(c, G->c + j, i, R);
            if (gr_is_zero(c, R) == T_TRUE) continue;
            for (slong l = 0; l <= j; l++) {
                /* binom(j, l) xi^(j - l) c mod phi */
                fmpz_bin_uiui(bin, (ulong)j, (ulong)l);
                st |= gr_poly_zero(xp, R);
                st |= gr_poly_set_coeff_scalar(xp, j - l, c, R);
                st |= mth_gr_poly_mul_fmpz(xp, xp, bin, R);
                st |= gr_poly_divrem(q, r, xp, phi, R);
                st |= gr_poly_add(H[l] + t, H[l] + t, r, R);
            }
        }
    }
    fmpz_clear(bin);
    /* Newton for V: V0 = 0; V <- V - H(U, V) / H_V(U, V), linear in the
     * precision (n is small) */
    gr_poly_struct* V = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    gr_poly_struct* Hv = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    gr_poly_struct* Hd = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    gr_poly_struct* Dinv = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    gr_poly_struct* C = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    for (slong t = 0; t < n; t++) {
        gr_poly_init(V + t, R); gr_poly_init(Hv + t, R); gr_poly_init(Hd + t, R);
        gr_poly_init(Dinv + t, R); gr_poly_init(C + t, R);
    }
    gr_poly_t inv0, gg, u, w;
    gr_poly_init(inv0, R); gr_poly_init(gg, R); gr_poly_init(u, R); gr_poly_init(w, R);
    for (slong it = 0; ok && it < n; it++) {
        /* Hv = H(U, V), Hd = H_V(U, V) by Horner over l */
        for (slong t = 0; t < n; t++) { st |= gr_poly_zero(Hv + t, R); st |= gr_poly_zero(Hd + t, R); }
        for (slong l = L - 1; l >= 0; l--) {
            st |= smul(Hd, Hd, V, n, phi, R);
            sadd(Hd, Hv, n, R, &st);                         /* Hd = Hd V + Hv_old */
            st |= smul(Hv, Hv, V, n, phi, R);
            sadd(Hv, H[l], n, R, &st);
        }
        if (it == 0) {
            st |= ac_nf_poly_xgcd(gg, u, w, Hd + 0, phi, F);
            ok = st == GR_SUCCESS && gg->length == 1;
            if (!ok) break;
            gr_ptr gi = gr_heap_init(R);
            st |= gr_inv(gi, mth_gr_poly_coeff_srcptr(gg, 0, R), R);
            st |= gr_poly_mul_scalar(inv0, u, gi, R);
            gr_heap_clear(gi, R);
            st |= gr_poly_divrem(q, r, inv0, phi, R);
            gr_poly_swap(inv0, r, R);
        }
        /* Dinv = 1 / Hd mod U^n */
        st |= gr_poly_set(Dinv + 0, inv0, R);
        for (slong t = 1; t < n; t++) {
            st |= gr_poly_zero(term, R);
            for (slong i = 1; i <= t; i++) {
                st |= amul(xp, Hd + i, Dinv + t - i, phi, R);
                st |= gr_poly_add(term, term, xp, R);
            }
            st |= amul(Dinv + t, term, inv0, phi, R);
            st |= gr_poly_neg(Dinv + t, Dinv + t, R);
        }
        st |= smul(C, Hv, Dinv, n, phi, R);
        for (slong t = 0; t < n; t++) st |= gr_poly_sub(V + t, V + t, C + t, R);
    }
    ok = ok && st == GR_SUCCESS;
    if (ok) {
        if (et->num == et->alloc) {
            et->alloc = et->alloc ? 2 * et->alloc : 4;
            et->e = flint_realloc(et->e, (size_t)et->alloc * sizeof(AcEtale));
        }
        AcEtale* E = et->e + et->num;
        memset(E, 0, sizeof *E);
        E->F = ac_nf_clone(F);
        gr_ctx_struct* RE = E->F->K;
        E->m = h;
        E->prec = n + 1;
        gr_poly_init(E->s, RE);
        E->alpha = ac_nf_elem_new(E->F);
        E->extra = extra ? ac_nf_elem_new(E->F) : NULL;
        st |= ac_nf_elem_transfer(E->alpha, E->F, alpha, F);
        if (extra) st |= ac_nf_elem_transfer(E->extra, E->F, extra, F);
        /* copy a polynomial over F into the clone */
#define XFER(dst, src) do { \
            gr_poly_fit_length(dst, (src)->length, RE); \
            for (slong _i = 0; _i < (src)->length; _i++) \
                st |= ac_nf_elem_transfer(mth_gr_poly_coeff_ptr(dst, _i, RE), E->F, mth_gr_poly_coeff_srcptr(src, _i, R), F); \
            _gr_poly_set_length(dst, (src)->length, RE); \
            _gr_poly_normalise(dst, RE); } while (0)
        XFER(E->s, phi);
        E->W = flint_malloc((size_t)E->prec * sizeof(gr_poly_struct));
        for (slong t = 0; t < E->prec; t++) gr_poly_init(E->W + t, RE);
        /* W = y0 + T (xi + V(T)) */
        {
            gr_poly_t y0p;
            gr_poly_init(y0p, R);
            st |= gr_poly_set_scalar(y0p, y0, R);
            XFER(E->W + 0, y0p);
            gr_poly_clear(y0p, R);
            gr_poly_t xi;
            gr_poly_init(xi, R);
            st |= gr_poly_set_coeff_si(xi, 1, 1, R);
            st |= gr_poly_divrem(q, r, xi, phi, R);
            st |= gr_poly_add(r, r, V + 0, R);
            XFER(E->W + 1, r);
            gr_poly_clear(xi, R);
            for (slong t = 1; t < n; t++) XFER(E->W + t + 1, V + t);
        }
#undef XFER
        et->num++;
        ok = st == GR_SUCCESS;
    }
    for (slong t = 0; t < n; t++) {
        gr_poly_clear(V + t, R); gr_poly_clear(Hv + t, R); gr_poly_clear(Hd + t, R);
        gr_poly_clear(Dinv + t, R); gr_poly_clear(C + t, R);
    }
    flint_free(V); flint_free(Hv); flint_free(Hd); flint_free(Dinv); flint_free(C);
    for (slong l = 0; l < L; l++) {
        for (slong t = 0; t < n; t++) gr_poly_clear(H[l] + t, R);
        flint_free(H[l]);
    }
    flint_free(H);
    gr_poly_clear(inv0, R); gr_poly_clear(gg, R); gr_poly_clear(u, R); gr_poly_clear(w, R);
    gr_poly_clear(xp, R); gr_poly_clear(term, R); gr_poly_clear(q, R); gr_poly_clear(r, R);
    gr_heap_clear(c, R);
    gr_poly_clear(phi, R);
    return ok ? 1 : -1;
}

/* ---- the split fibre ---------------------------------------------------------- */

int ac_fibre_split(AcNF* K0, gr_srcptr alpha, gr_srcptr extra, const gr_poly_struct* c, slong len,
                   slong kprec, AcBranchCache* cache, AcEtaleList* et) {
    gr_ctx_struct* R = K0->K;
    int st = GR_SUCCESS;
    /* fa = g(alpha, y) */
    gr_poly_t fa;
    gr_poly_init(fa, R);
    gr_ptr v = ac_nf_elem_new(K0);
    for (slong j = 0; j < len; j++) {
        st |= gr_poly_evaluate(v, c + j, alpha, R);
        st |= gr_poly_set_coeff_scalar(fa, j, v, R);
    }
    ac_nf_elem_free(v, K0);
    /* fa = s * r with s the product of the simple roots: s = fa / gcd(fa,
     * fa')^{...}: s1 = squarefree part / (squarefree part of gcd) */
    gr_poly_t df, g1, sq, s1, rest, q, sg;
    gr_poly_init(df, R); gr_poly_init(g1, R); gr_poly_init(sq, R); gr_poly_init(s1, R);
    gr_poly_init(rest, R); gr_poly_init(q, R); gr_poly_init(sg, R);
    st |= gr_poly_derivative(df, fa, R);
    st |= ac_nf_poly_gcd(g1, fa, df, K0);                  /* the repeated part, reduced */
    st |= gr_poly_make_monic(g1, g1, R);
    st |= gr_poly_div(sq, fa, g1, R);                  /* squarefree part of fa */
    st |= gr_poly_make_monic(sq, sq, R);
    st |= ac_nf_poly_gcd(sg, sq, g1, K0);                  /* the roots that repeat */
    st |= gr_poly_make_monic(sg, sg, R);
    st |= gr_poly_div(s1, sq, sg, R);                  /* the simple roots */
    st |= gr_poly_make_monic(s1, s1, R);
    int ok = st == GR_SUCCESS;
    /* singular part: the repeated roots, factored (low degree) */
    if (ok && sg->length >= 2) {
        AcNFFactor fac;
        ok = ac_nf_factor(&fac, sg, K0);
        for (slong t = 0; ok && t < fac.num; t++) {
            const gr_poly_struct* r = fac.fac + t;
            AcNF* K1 = K0;
            gr_ptr y0 = NULL, a1 = NULL, x1 = NULL, img = NULL;
            if (r->length == 2) {
                y0 = ac_nf_elem_new(K0);
                a1 = ac_nf_elem_new(K0);
                x1 = ac_nf_elem_new(K0);
                ok = gr_neg(y0, mth_gr_poly_coeff_srcptr(r, 0, R), R) == GR_SUCCESS &&
                     gr_set(a1, alpha, R) == GR_SUCCESS &&
                     (extra ? gr_set(x1, extra, R) : gr_zero(x1, R)) == GR_SUCCESS;
            } else {
                K1 = ac_nf_extend(K0, r, fac.norm + t, fac.shift[t], &img, &y0);
                if (!K1) { ok = 0; break; }
                a1 = ac_nf_elem_new(K1);
                x1 = ac_nf_elem_new(K1);
                ok = ac_nf_map(a1, K1, alpha, K0, img) == GR_SUCCESS &&
                     (extra ? ac_nf_map(x1, K1, extra, K0, img) : gr_zero(x1, K1->K)) == GR_SUCCESS;
            }
            if (ok) {
                AcLoc G;
                ac_loc_init(&G, K1);
                gr_srcptr carry[3] = { a1, y0, x1 };
                ok = ac_loc_from_gpoly_shift(&G, c, len, K1 == K0 ? NULL : K0, img, a1, y0);
                /* an ordinary multiple point: its smooth branches as one etale
                 * algebra over the tangent cone (no extension by the slopes);
                 * otherwise Duval's expansion */
                int ord = ok ? try_ordinary(&G, K1, a1, y0, extra ? x1 : NULL, kprec, et) : 0;
                if (ord < 0) ok = 0;
                else if (ok && ord == 0)
                    ok = ac_branches_from_loc(&G, carry, 3, -kprec, 0, ac_branch_cache_add, cache);
                ac_loc_clear(&G);
            }
            ac_nf_elem_free(y0, K1);
            ac_nf_elem_free(a1, K1);
            ac_nf_elem_free(x1, K1);
            if (K1 != K0) {
                ac_nf_elem_free(img, K1);
                ac_nf_free(K1);
            }
        }
        ac_nf_factor_clear(&fac);
    }
    /* etale part */
    if (ok && s1->length >= 2) {
        if (et->num == et->alloc) {
            et->alloc = et->alloc ? 2 * et->alloc : 4;
            et->e = flint_realloc(et->e, (size_t)et->alloc * sizeof(AcEtale));
        }
        AcEtale* E = et->e + et->num;
        memset(E, 0, sizeof *E);
        E->F = ac_nf_clone(K0);
        gr_ctx_struct* RE = E->F->K;
        gr_poly_init(E->s, RE);
        E->m = s1->length - 1;
        E->prec = kprec + 1;
        E->alpha = ac_nf_elem_new(E->F);
        E->extra = extra ? ac_nf_elem_new(E->F) : NULL;
        st |= ac_nf_elem_transfer(E->alpha, E->F, alpha, K0);
        if (extra) st |= ac_nf_elem_transfer(E->extra, E->F, extra, K0);
        /* s and the curve's coefficients in the clone */
        gr_poly_fit_length(E->s, s1->length, RE);
        for (slong i = 0; i < s1->length; i++)
            st |= ac_nf_elem_transfer(mth_gr_poly_coeff_ptr(E->s, i, RE), E->F, mth_gr_poly_coeff_srcptr(s1, i, R), K0);
        _gr_poly_set_length(E->s, s1->length, RE);
        gr_poly_struct* cc = flint_malloc((size_t)len * sizeof(gr_poly_struct));
        for (slong j = 0; j < len; j++) {
            gr_poly_init(cc + j, RE);
            gr_poly_fit_length(cc + j, c[j].length, RE);
            for (slong i = 0; i < c[j].length; i++)
                st |= ac_nf_elem_transfer(mth_gr_poly_coeff_ptr(cc + j, i, RE), E->F, mth_gr_poly_coeff_srcptr(c + j, i, R), K0);
            _gr_poly_set_length(cc + j, c[j].length, RE);
            _gr_poly_normalise(cc + j, RE);
        }
        ok = st == GR_SUCCESS && etale_lift(E, cc, len);
        for (slong j = 0; j < len; j++) gr_poly_clear(cc + j, RE);
        flint_free(cc);
        et->num++;          /* owned by the list even on failure (cleared there) */
        if (!ok && !E->W) {
            E->prec = 0;
        }
    }
    gr_poly_clear(df, R); gr_poly_clear(g1, R); gr_poly_clear(sq, R); gr_poly_clear(s1, R);
    gr_poly_clear(rest, R); gr_poly_clear(q, R); gr_poly_clear(sg, R);
    gr_poly_clear(fa, R);
    return ok;
}

#endif /* USE_FLINT */
