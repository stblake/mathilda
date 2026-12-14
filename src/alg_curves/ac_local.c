/*
 * ac_local.c
 * ----------
 * Duval's rational Newton-Puiseux algorithm over a number field; see
 * ac_local.h for the contract.
 *
 * ONE STEP.  At a node G(u, v) with h roots v(u) -> 0 (h = the first j with
 * c_j(0) != 0), take the lower convex hull of the support points (j, val c_j)
 * for j <= h.  An edge from (ja, ia) to (jb, ib) with
 *     (ia - ib) / (jb - ja) = m / q   (lowest terms)
 * carries jb - ja roots with v ~ u^(m/q) and the characteristic polynomial
 *     phi(Z) = sum_k [u^(ia - k m)] c_(ja + k q) * Z^k.
 * For each irreducible factor psi of phi over K (multiplicity h_psi), with
 * xi a root of psi (an extension of K when deg psi > 1) and u' q - v' m = 1,
 * Duval's substitution
 *     u = xi^v' U^q,   v = U^m (xi^u' + V),   G1 = U^-l G(...),
 *     l = q ia + m ja,
 * gives a child G1 with h_psi roots V(U) -> 0, analysed recursively.  A node
 * with h = 1 is a leaf: one smooth branch.  A leaf reached through steps
 * (q_1, psi_1), ..., (q_r, psi_r) is a class of prod deg psi_k places, each of
 * ramification prod q_k (Duval, Theorem 2).
 *
 * CONTACT ORDERS.  Two roots on different edges e, e' meet with valuation
 * min(s_e, s_e'); two roots of one edge with different leading coefficients
 * (a different conjugate of xi, or a different q-th root, i.e. a different
 * U-branch: (1 - w^m) != 0 since gcd(m, q) = 1) meet with valuation exactly
 * s_e = m/q; two roots sharing the leading coefficient meet with valuation
 * s_e + v_U(V_i - V_j)/q.  Each factor psi of an edge spawns deg(psi) * q
 * identical groups of h_psi roots, so the child's own pairsum enters with
 * weight deg(psi) * q / q = deg(psi).  Altogether
 *
 *   pairsum = sum_{e != e'} n_e n_e' min(s_e, s_e')
 *           + sum_e n_e (n_e - 1) s_e + sum_psi deg(psi) pairsum(child_psi).
 */
#include "ac_local.h"

#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpz.h>
#include <flint/fmpq.h>

#define AC_LOC_MAX_DEPTH 4096

/* ------------------------------------------------------------------ */
/*  AcLoc                                                              */
/* ------------------------------------------------------------------ */

void ac_loc_init(AcLoc* G, AcNF* F) {
    G->F = F;
    G->len = 0;
    G->c = NULL;
}

void ac_loc_clear(AcLoc* G) {
    for (slong j = 0; j < G->len; j++) gr_poly_clear(G->c + j, G->F->K);
    flint_free(G->c);
    G->c = NULL;
    G->len = 0;
}

static void loc_alloc(AcLoc* G, slong len) {
    ac_loc_clear(G);
    G->len = len;
    G->c = flint_malloc((size_t)(len > 0 ? len : 1) * sizeof(gr_poly_struct));
    for (slong j = 0; j < len; j++) gr_poly_init(G->c + j, G->F->K);
}

static void loc_normalise(AcLoc* G) {
    while (G->len > 0 && G->c[G->len - 1].length == 0) {
        gr_poly_clear(G->c + G->len - 1, G->F->K);
        G->len--;
    }
}

int ac_loc_from_bpoly_shift(AcLoc* G, const ac_bpoly_t f, gr_srcptr x0, gr_srcptr y0) {
    AcNF* F = G->F;
    slong n = f->len;
    /* c_j(x0 + u) */
    AcLoc T;
    ac_loc_init(&T, F);
    loc_alloc(&T, n);
    int st = GR_SUCCESS;
    for (slong j = 0; j < n; j++) {
        st |= gr_poly_set_fmpz_poly(T.c + j, f->c + j, F->K);
        st |= gr_poly_taylor_shift(T.c + j, T.c + j, x0, F->K);
    }
    /* v -> y0 + v: Horner, acc = acc * (v + y0) + c_j, from the top. */
    loc_alloc(G, n);
    gr_poly_t tmp;
    gr_poly_init(tmp, F->K);
    for (slong j = n - 1; j >= 0; j--) {
        /* acc * (v + y0): new[k] = acc[k-1] + y0 acc[k] (k from high to low) */
        for (slong k = n - 1; k >= 0; k--) {
            st |= gr_poly_mul_scalar(tmp, G->c + k, y0, F->K);
            if (k > 0) st |= gr_poly_add(tmp, tmp, G->c + k - 1, F->K);
            gr_poly_swap(tmp, G->c + k, F->K);
        }
        st |= gr_poly_add(G->c + 0, G->c + 0, T.c + j, F->K);
    }
    gr_poly_clear(tmp, F->K);
    ac_loc_clear(&T);
    loc_normalise(G);
    return st == GR_SUCCESS;
}

int ac_loc_from_gpoly_shift(AcLoc* G, const gr_poly_struct* c, slong len, AcNF* Kc,
                            gr_srcptr theta_img, gr_srcptr x0, gr_srcptr y0) {
    AcNF* F = G->F;
    AcLoc T;
    ac_loc_init(&T, F);
    loc_alloc(&T, len);
    int st = GR_SUCCESS;
    gr_ptr m = ac_nf_elem_new(F);
    AcNFMap M;
    M.pw = NULL;
    if (Kc) st |= ac_nf_map_init(&M, F, Kc, theta_img);
    for (slong j = 0; j < len; j++) {
        if (Kc) {
            gr_poly_fit_length(T.c + j, c[j].length, F->K);
            for (slong i = 0; i < c[j].length; i++) {
                st |= ac_nf_map_apply(m, &M, mth_gr_poly_coeff_srcptr(c + j, i, Kc->K));
                st |= gr_poly_set_coeff_scalar(T.c + j, i, m, F->K);
            }
        } else {
            st |= gr_poly_set(T.c + j, c + j, F->K);
        }
        st |= gr_poly_taylor_shift(T.c + j, T.c + j, x0, F->K);
    }
    if (Kc) ac_nf_map_clear(&M);
    ac_nf_elem_free(m, F);
    loc_alloc(G, len);
    gr_poly_t tmp;
    gr_poly_init(tmp, F->K);
    for (slong j = len - 1; j >= 0; j--) {
        for (slong k = len - 1; k >= 0; k--) {
            st |= gr_poly_mul_scalar(tmp, G->c + k, y0, F->K);
            if (k > 0) st |= gr_poly_add(tmp, tmp, G->c + k - 1, F->K);
            gr_poly_swap(tmp, G->c + k, F->K);
        }
        st |= gr_poly_add(G->c + 0, G->c + 0, T.c + j, F->K);
    }
    gr_poly_clear(tmp, F->K);
    ac_loc_clear(&T);
    loc_normalise(G);
    return st == GR_SUCCESS;
}

int ac_loc_from_bpoly_inf(AcLoc* G, const ac_bpoly_t f, gr_srcptr x0) {
    AcNF* F = G->F;
    slong n = f->len;
    loc_alloc(G, n);
    int st = GR_SUCCESS;
    for (slong j = 0; j < n; j++) {
        gr_poly_struct* d = G->c + (n - 1 - j);
        st |= gr_poly_set_fmpz_poly(d, f->c + j, F->K);
        st |= gr_poly_taylor_shift(d, d, x0, F->K);
    }
    loc_normalise(G);
    return st == GR_SUCCESS;
}

/* Lowest index with a nonzero coefficient; -1 for the zero polynomial. */
slong ac_poly_val(const gr_poly_struct* p, gr_ctx_t K) {
    for (slong i = 0; i < p->length; i++)
        if (gr_is_zero(mth_gr_poly_coeff_srcptr(p, i, K), K) != T_TRUE) return i;
    return -1;
}

slong ac_loc_order(const AcLoc* G) {
    slong best = -1;
    for (slong j = 0; j < G->len; j++) {
        slong v = ac_poly_val(G->c + j, G->F->K);
        if (v >= 0 && (best < 0 || v + j < best)) best = v + j;
    }
    return best;
}

/* ------------------------------------------------------------------ */
/*  Results                                                            */
/* ------------------------------------------------------------------ */

void ac_locres_init(AcLocResult* R) {
    R->nbr = 0;
    R->br = NULL;
    fmpq_init(R->pairsum);
    R->roots = 0;
}

void ac_locres_clear(AcLocResult* R) {
    flint_free(R->br);
    R->br = NULL;
    R->nbr = 0;
    fmpq_clear(R->pairsum);
}

static void res_push(AcLocResult* R, slong e, slong count) {
    R->br = flint_realloc(R->br, (size_t)(R->nbr + 1) * sizeof(AcBranch));
    R->br[R->nbr].e = e;
    R->br[R->nbr].count = count;
    R->nbr++;
    R->roots += e * count;
}

slong ac_locres_ramification(const AcLocResult* R) {
    slong s = 0;
    for (slong i = 0; i < R->nbr; i++) s += (R->br[i].e - 1) * R->br[i].count;
    return s;
}

slong ac_locres_places(const AcLocResult* R) {
    slong s = 0;
    for (slong i = 0; i < R->nbr; i++) s += R->br[i].count;
    return s;
}

int ac_locres_delta(slong* delta, const AcLocResult* R) {
    fmpq_t d;
    fmpq_init(d);
    fmpq_sub_si(d, R->pairsum, ac_locres_ramification(R));
    int ok = fmpz_is_one(fmpq_denref(d)) && fmpz_is_even(fmpq_numref(d)) &&
             fmpz_sgn(fmpq_numref(d)) >= 0;
    if (ok) {
        fmpz_t h;
        fmpz_init(h);
        fmpz_fdiv_q_2exp(h, fmpq_numref(d), 1);
        *delta = fmpz_get_si(h);
        fmpz_clear(h);
    }
    fmpq_clear(d);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Hull                                                               */
/* ------------------------------------------------------------------ */

/* Lower convex hull (strict: collinear interior points dropped) of the points
 * (j, val_j), j in [lo, hi], val_j >= 0 (val_j < 0: absent).  Writes vertex
 * j-indices to out; returns their count. */
slong ac_lower_hull(const slong* val, slong lo, slong hi, slong* out) {
    slong n = 0;
    for (slong j = lo; j <= hi; j++) {
        if (val[j] < 0) continue;
        while (n >= 2) {
            slong oj = out[n - 2], aj = out[n - 1];
            /* cross((oj,vo),(aj,va),(j,vj)) <= 0 -> pop */
            slong cx = (aj - oj) * (val[j] - val[oj]) - (val[aj] - val[oj]) * (j - oj);
            if (cx <= 0) n--;
            else break;
        }
        out[n++] = j;
    }
    return n;
}

slong ac_loc_newton_polygon(const AcLoc* G, slong** vj, slong** vi) {
    slong n = G->len;
    slong* val = flint_malloc((size_t)(n > 0 ? n : 1) * sizeof(slong));
    slong* idx = flint_malloc((size_t)(n > 0 ? n : 1) * sizeof(slong));
    for (slong j = 0; j < n; j++) val[j] = ac_poly_val(G->c + j, G->F->K);
    slong k = n > 0 ? ac_lower_hull(val, 0, n - 1, idx) : 0;
    *vj = flint_malloc((size_t)(k > 0 ? k : 1) * sizeof(slong));
    *vi = flint_malloc((size_t)(k > 0 ? k : 1) * sizeof(slong));
    for (slong t = 0; t < k; t++) {
        (*vj)[t] = idx[t];
        (*vi)[t] = val[idx[t]];
    }
    flint_free(val);
    flint_free(idx);
    return k;
}

/* ------------------------------------------------------------------ */
/*  The recursion                                                      */
/* ------------------------------------------------------------------ */

/* Map every coefficient of G (over K) into E. */
int ac_loc_map(AcLoc* out, const AcLoc* G, AcNF* E, gr_srcptr theta_img) {
    ac_loc_init(out, E);
    loc_alloc(out, G->len);
    int st = GR_SUCCESS;
    gr_ptr t = ac_nf_elem_new(E);
    AcNFMap M;
    st |= ac_nf_map_init(&M, E, G->F, theta_img);
    for (slong j = 0; j < G->len; j++) {
        const gr_poly_struct* p = G->c + j;
        gr_poly_fit_length(out->c + j, p->length, E->K);
        for (slong i = 0; i < p->length; i++) {
            st |= ac_nf_map_apply(t, &M, mth_gr_poly_coeff_srcptr(p, i, G->F->K));
            st |= gr_poly_set_coeff_scalar(out->c + j, i, t, E->K);
        }
    }
    ac_nf_map_clear(&M);
    ac_nf_elem_free(t, E);
    return st == GR_SUCCESS;
}

/* Duval's child: G1(U, V) = U^-l G(xi^vp U^q, U^m (xi^up + V)). */
int ac_loc_child(AcLoc* G1, const AcLoc* G, gr_srcptr xi, slong m, slong q,
                     slong up, slong vp, slong l) {
    AcNF* F = G->F;
    gr_ctx_struct* K = F->K;
    int st = GR_SUCCESS;
    ac_loc_init(G1, F);
    loc_alloc(G1, G->len);
    gr_ptr xu = ac_nf_elem_new(F), xv = ac_nf_elem_new(F), xmu = ac_nf_elem_new(F);
    gr_ptr base = ac_nf_elem_new(F), term = ac_nf_elem_new(F), acc = ac_nf_elem_new(F);
    gr_ptr pi = ac_nf_elem_new(F), pj = ac_nf_elem_new(F);
    st |= gr_pow_si(xu, xi, up, K);
    st |= gr_pow_si(xv, xi, vp, K);
    st |= gr_pow_si(xmu, xi, -up, K);
    fmpz_t bin;
    fmpz_init(bin);
    st |= gr_one(pj, K);                     /* (xi^up)^j */
    for (slong j = 0; j < G->len && st == GR_SUCCESS; j++) {
        const gr_poly_struct* p = G->c + j;
        st |= gr_one(pi, K);                 /* (xi^vp)^i */
        for (slong i = 0; i < p->length; i++) {
            gr_srcptr a = mth_gr_poly_coeff_srcptr(p, i, K);
            if (i > 0) st |= gr_mul(pi, pi, xv, K);
            if (gr_is_zero(a, K) == T_TRUE) continue;
            slong E = q * i + m * j - l;
            if (E < 0) { st |= GR_UNABLE; break; }
            st |= gr_mul(base, a, pi, K);
            st |= gr_mul(base, base, pj, K);
            /* sum_k C(j,k) xi^(-up k) V^k */
            st |= gr_set(acc, base, K);
            fmpz_one(bin);
            for (slong k = 0; k <= j; k++) {
                if (k > 0) {
                    fmpz_mul_ui(bin, bin, (ulong)(j - k + 1));
                    fmpz_divexact_ui(bin, bin, (ulong)k);
                    st |= gr_mul(acc, acc, xmu, K);
                }
                st |= gr_mul_fmpz(term, acc, bin, K);
                gr_poly_struct* d = G1->c + k;
                if (d->length <= E) {
                    gr_poly_fit_length(d, E + 1, K);
                    for (slong z = d->length; z <= E; z++)
                        st |= gr_zero(GR_ENTRY(d->coeffs, z, K->sizeof_elem), K);
                    _gr_poly_set_length(d, E + 1, K);
                }
                gr_ptr dst = GR_ENTRY(d->coeffs, E, K->sizeof_elem);
                st |= gr_add(dst, dst, term, K);
            }
        }
        st |= gr_mul(pj, pj, xu, K);
    }
    for (slong k = 0; k < G1->len; k++) _gr_poly_normalise(G1->c + k, K);
    loc_normalise(G1);
    fmpz_clear(bin);
    ac_nf_elem_free(xu, F); ac_nf_elem_free(xv, F); ac_nf_elem_free(xmu, F);
    ac_nf_elem_free(base, F); ac_nf_elem_free(term, F); ac_nf_elem_free(acc, F);
    ac_nf_elem_free(pi, F); ac_nf_elem_free(pj, F);
    return st == GR_SUCCESS;
}

/* u' q - v' m = 1 */
void ac_bezout(slong q, slong m, slong* up, slong* vp) {
    /* extended Euclid on (q, m): a q + b m = 1 */
    slong r0 = q, r1 = m, a0 = 1, a1 = 0, b0 = 0, b1 = 1;
    while (r1 != 0) {
        slong t = r0 / r1, r;
        r = r0 - t * r1; r0 = r1; r1 = r;
        r = a0 - t * a1; a0 = a1; a1 = r;
        r = b0 - t * b1; b0 = b1; b1 = r;
    }
    if (r0 < 0) { a0 = -a0; b0 = -b0; }
    *up = a0;
    *vp = -b0;
}

slong ac_slong_gcd(slong a, slong b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { slong t = a % b; a = b; b = t; }
    return a;
}

static int analyze_rec(AcLocResult* R, const AcLoc* G, int depth);

/* Process one factor psi of an edge's characteristic polynomial. */
static int analyze_factor(AcLocResult* R, const AcLoc* G, const AcNFFactor* fac, slong t,
                          slong m, slong q, slong l, int depth) {
    AcNF* F = G->F;
    const gr_poly_struct* psi = fac->fac + t;
    slong dpsi = psi->length - 1;
    AcNF* E = F;
    AcLoc Gm;
    const AcLoc* Gw = G;
    gr_ptr xi = NULL, theta_img = NULL;
    int ok = 1;
    if (dpsi == 1) {
        xi = ac_nf_elem_new(F);
        /* monic: xi = -psi_0 */
        ok = gr_neg(xi, mth_gr_poly_coeff_srcptr(psi, 0, F->K), F->K) == GR_SUCCESS;
    } else {
        E = ac_nf_extend(F, psi, fac->norm + t, fac->shift[t], &theta_img, &xi);
        if (!E) return 0;
        ok = ac_loc_map(&Gm, G, E, theta_img);
        Gw = &Gm;
    }
    slong up, vp;
    ac_bezout(q, m, &up, &vp);
    AcLoc G1;
    ac_loc_init(&G1, E);
    AcLocResult C;
    ac_locres_init(&C);
    if (ok) ok = ac_loc_child(&G1, Gw, xi, m, q, up, vp, l);
    if (ok) ok = analyze_rec(&C, &G1, depth + 1);
    if (ok) ok = C.roots == fac->mult[t];
    if (ok) {
        for (slong b = 0; b < C.nbr; b++) res_push(R, C.br[b].e * q, C.br[b].count * dpsi);
        fmpq_t w;
        fmpq_init(w);
        fmpq_mul_si(w, C.pairsum, dpsi);
        fmpq_add(R->pairsum, R->pairsum, w);
        fmpq_clear(w);
    }
    ac_loc_clear(&G1);
    ac_locres_clear(&C);
    ac_nf_elem_free(xi, E);
    if (E != F) {
        ac_nf_elem_free(theta_img, E);
        ac_loc_clear(&Gm);
        ac_nf_free(E);
    }
    return ok;
}

static int analyze_rec(AcLocResult* R, const AcLoc* G, int depth) {
    if (depth > AC_LOC_MAX_DEPTH) return 0;
    AcNF* F = G->F;
    slong n = G->len;
    if (n == 0) return 0;
    slong* val = flint_malloc((size_t)n * sizeof(slong));
    slong h = -1, jmin = -1;
    for (slong j = 0; j < n; j++) {
        val[j] = ac_poly_val(G->c + j, F->K);
        if (val[j] >= 0 && jmin < 0) jmin = j;
        if (val[j] == 0 && h < 0) h = j;
    }
    int ok = 1;
    if (h < 0) ok = 0;                       /* G(0, v) == 0 */
    else if (h == 0) { /* no root through the origin */ }
    else if (h == 1) {
        res_push(R, 1, 1);
    } else if (jmin >= 2) {
        ok = 0;                              /* v^2 | G: not squarefree */
    } else {
        slong* hull = flint_malloc((size_t)(h + 1) * sizeof(slong));
        slong lo = jmin;
        slong nh = ac_lower_hull(val, lo, h, hull);
        /* edge slopes and counts */
        slong ne = nh - 1;
        fmpq* s = flint_malloc((size_t)(ne > 0 ? ne : 1) * sizeof(fmpq));
        slong* cnt = flint_malloc((size_t)(ne > 0 ? ne : 1) * sizeof(slong));
        for (slong e = 0; e < ne; e++) {
            fmpq_init(s + e);
            slong ja = hull[e], jb = hull[e + 1];
            fmpq_set_si(s + e, val[ja] - val[jb], (ulong)(jb - ja));
            cnt[e] = jb - ja;
        }
        /* the exact root v = 0 (jmin == 1): a leaf meeting every edge root
         * with that edge's valuation */
        if (jmin == 1) {
            res_push(R, 1, 1);
            for (slong e = 0; e < ne; e++) {
                fmpq_t w;
                fmpq_init(w);
                fmpq_mul_si(w, s + e, 2 * cnt[e]);
                fmpq_add(R->pairsum, R->pairsum, w);
                fmpq_clear(w);
            }
        }
        /* pairs across edges */
        for (slong a = 0; a < ne; a++)
            for (slong b = 0; b < ne; b++) {
                if (a == b) continue;
                fmpq_t w;
                fmpq_init(w);
                fmpq_set(w, fmpq_cmp(s + a, s + b) < 0 ? s + a : s + b);
                fmpq_mul_si(w, w, cnt[a] * cnt[b]);
                fmpq_add(R->pairsum, R->pairsum, w);
                fmpq_clear(w);
            }
        for (slong e = 0; e < ne && ok; e++) {
            slong ja = hull[e], jb = hull[e + 1];
            slong ia = val[ja], ib = val[jb];
            slong di = ia - ib, dj = jb - ja, g = ac_slong_gcd(di, dj);
            slong m = di / g, q = dj / g;
            slong l = q * ia + m * ja;
            /* within-edge base valuation */
            fmpq_t w;
            fmpq_init(w);
            fmpq_mul_si(w, s + e, cnt[e] * (cnt[e] - 1));
            fmpq_add(R->pairsum, R->pairsum, w);
            fmpq_clear(w);
            /* characteristic polynomial */
            gr_poly_t phi;
            gr_poly_init(phi, F->K);
            int st = GR_SUCCESS;
            for (slong k = 0; k <= g; k++) {
                slong j = ja + k * q, i = ia - k * m;
                const gr_poly_struct* p = G->c + j;
                if (i < p->length)
                    st |= gr_poly_set_coeff_scalar(phi, k, mth_gr_poly_coeff_srcptr(p, i, F->K), F->K);
            }
            AcNFFactor fac;
            ok = st == GR_SUCCESS && ac_nf_factor(&fac, phi, F);
            if (ok) {
                for (slong t = 0; t < fac.num && ok; t++)
                    ok = analyze_factor(R, G, &fac, t, m, q, l, depth);
                ac_nf_factor_clear(&fac);
            }
            gr_poly_clear(phi, F->K);
        }
        for (slong e = 0; e < ne; e++) fmpq_clear(s + e);
        flint_free(s);
        flint_free(cnt);
        flint_free(hull);
    }
    flint_free(val);
    return ok;
}

int ac_loc_analyze(AcLocResult* R, const AcLoc* G) {
    return analyze_rec(R, G, 0);
}

#endif /* USE_FLINT */
