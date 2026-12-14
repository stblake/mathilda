/*
 * ac_puiseux.c
 * ------------
 * PuiseuxSeries: the fractional power series y(x) of every branch of a curve
 * over x = x0, one representative per rational (Galois) class, with exact
 * algebraic coefficients.
 *
 * Duval's recursion (ac_local.c) is re-run with the path recorded: each step k
 * substitutes
 *     u_(k-1) = xi_k^vp_k U_k^q_k,   v_(k-1) = U_k^m_k (xi_k^up_k + v_k),
 * and a leaf is a node with one root V(U) -> 0, solved as a power series by
 * Newton iteration with precision doubling on G(U, V) = 0 (G_V(0, 0) != 0).  Composing the
 * substitutions back up the path, with T the leaf's variable,
 *     U_k = d_k T^E_k,   d_(k-1) = xi_k^vp_k d_k^q_k,   E_(k-1) = q_k E_k,
 *     v_(k-1)(T) = d_k^m_k T^(m_k E_k) (xi_k^up_k + v_k(T)),
 * gives the rational parametrization x - x0 = gamma T^e, y - y0 = v_0(T) of
 * the class (gamma = d_0, e = E_0).  The series in x follows with
 * T = gamma^(-1/e) (x - x0)^(1/e), gamma^(1/e) the principal root.
 *
 * Coefficients live in one number field Q(eta) (ac_nf.c keeps towers simple);
 * they are converted to exact Exprs through qqbar at a fixed root of eta's
 * minimal polynomial, so all coefficients of a branch use one embedding.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "alg_curves.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/qqbar.h>
#include <flint/fmpz_poly_factor.h>

#include "eval.h"
#include "flint_qqbar.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

#define PZ_MAX_DEPTH 512

typedef struct {
    slong m, q, up, vp;
} PzStep;

typedef struct {
    slong   nterms;          /* O[x]^nterms                                  */
    int     inf_y;           /* the branches through y = infinity             */
    int     parametric;      /* rational parametrization output               */
    const Expr* x;
    const Expr* y;
    const Expr* t;           /* parameter symbol (parametric)                 */
    const Expr* x0;          /* the expansion point as given (or Infinity)    */
    int     x_at_inf;
    Expr**  out;
    size_t  nout, cap;
    int     ok;
    /* generic branch enumeration (ac_branches_at_point): when fn is set,
     * every branch class is handed to fn instead of being printed */
    AcBranchFn fn;
    void*   ud;
    slong   prec_x;
    slong   ncarry;          /* carry[0] = x0, carry[1] = y0, then extras    */
} PzCtx;

static void pz_push(PzCtx* C, Expr* e) {
    if (C->nout == C->cap) {
        C->cap = C->cap ? 2 * C->cap : 8;
        C->out = mth_xrealloc(C->out, C->cap * sizeof(Expr*));
    }
    C->out[C->nout++] = e;
}

/* ------------------------------------------------------------------ */
/*  Exact output                                                       */
/* ------------------------------------------------------------------ */

/* eta (the generator of F) as a qqbar at the first root of its minpoly. */
static void field_gen_qqbar(qqbar_t eta, AcNF* F) {
    fmpz_poly_t mz;
    fmpz_poly_init(mz);
    fmpq_poly_get_numerator(mz, F->m);
    slong d = fmpz_poly_degree(mz);
    qqbar_ptr r = _qqbar_vec_init(d);
    qqbar_roots_fmpz_poly(r, mz, QQBAR_ROOTS_IRREDUCIBLE);
    qqbar_set(eta, r + 0);
    _qqbar_vec_clear(r, d);
    fmpz_poly_clear(mz);
}

static void elem_qqbar(qqbar_t out, gr_srcptr a, AcNF* F, const qqbar_t eta) {
    fmpq_poly_t p;
    fmpq_poly_init(p);
    ac_nf_get_fmpq_poly(p, a, F);
    if (F->deg == 1) {
        fmpq_t c;
        fmpq_init(c);
        fmpq_poly_get_coeff_fmpq(c, p, 0);
        qqbar_set_fmpq(out, c);
        fmpq_clear(c);
    } else {
        qqbar_evaluate_fmpq_poly(out, p, eta);
    }
    fmpq_poly_clear(p);
}

/* ------------------------------------------------------------------ */
/*  Leaf series                                                        */
/* ------------------------------------------------------------------ */

/* The root V(U) = O(U) of G (G_V(0,0) != 0), mod U^prec, by Newton iteration
 * with precision doubling: V <- V - G(U, V) / G_V(U, V). */
static int leaf_series(gr_poly_t V, const AcLoc* G, slong prec) {
    AcNF* F = G->F;
    gr_ctx_struct* K = F->K;
    int st = gr_poly_zero(V, K);
    if (prec <= 0) return st == GR_SUCCESS;
    if (G->len < 2 || G->c[1].length == 0) return 0;
    if (gr_is_zero(mth_gr_poly_coeff_srcptr(G->c + 1, 0, K), K) == T_TRUE) return 0;
    gr_poly_t R, D, Dinv, tmp, E1;
    gr_poly_init(R, K);
    gr_poly_init(D, K);
    gr_poly_init(Dinv, K);
    gr_poly_init(tmp, K);
    gr_poly_init(E1, K);
    /* 1/G_V(U, V) is carried along by its own Newton step, Dinv <- Dinv +
     * Dinv (1 - D Dinv): only the constant G_V(0, 0) -- the same at every
     * step -- is ever inverted.  (gr_poly_inv_series inverts it afresh each
     * call; over a deep number field one nf inversion is an extended gcd, and
     * that dominated deep Puiseux towers.) */
    {
        gr_ptr c0 = ac_nf_elem_new(F);
        st |= gr_inv(c0, mth_gr_poly_coeff_srcptr(G->c + 1, 0, K), K);
        st |= gr_poly_set_scalar(Dinv, c0, K);
        ac_nf_elem_free(c0, F);
    }
    slong cur = 1;
    while (st == GR_SUCCESS) {
        slong p = cur < prec ? (2 * cur < prec ? 2 * cur : prec) : prec;
        /* R = G(U, V), D = G_V(U, V) mod U^p (Horner in V) */
        st |= gr_poly_zero(R, K);
        st |= gr_poly_zero(D, K);
        for (slong j = G->len - 1; j >= 0; j--) {
            st |= gr_poly_mullow(D, D, V, p, K);
            st |= gr_poly_add(D, D, R, K);              /* D = D V + R   */
            st |= gr_poly_mullow(R, R, V, p, K);
            st |= gr_poly_truncate(tmp, G->c + j, p, K);
            st |= gr_poly_add(R, R, tmp, K);            /* R = R V + c_j */
        }
        /* (Horner for the derivative: D_new = D V + R_old, so D = G_V) */
        if (R->length == 0 && p == prec) break;
        /* Dinv: correct to precision cur against the previous D, which agrees
         * with this D mod U^cur; one Newton step doubles it to p <= 2 cur */
        st |= gr_poly_mullow(E1, D, Dinv, p, K);
        st |= gr_poly_neg(E1, E1, K);
        st |= mth_gr_poly_add_si(E1, E1, 1, K);                  /* 1 - D Dinv */
        st |= gr_poly_mullow(E1, E1, Dinv, p, K);
        st |= gr_poly_add(Dinv, Dinv, E1, K);
        st |= gr_poly_truncate(Dinv, Dinv, p, K);
        st |= gr_poly_mullow(tmp, R, Dinv, p, K);
        st |= gr_poly_sub(V, V, tmp, K);
        st |= gr_poly_truncate(V, V, p, K);
        if (p == prec) {
            if (R->length == 0) break;
            if (cur == prec) break;      /* converged at full precision */
        }
        cur = p;
    }
    gr_poly_clear(R, K);
    gr_poly_clear(D, K);
    gr_poly_clear(Dinv, K);
    gr_poly_clear(tmp, K);
    gr_poly_clear(E1, K);
    return st == GR_SUCCESS;
}

/* ------------------------------------------------------------------ */
/*  Emitting one branch class                                          */
/* ------------------------------------------------------------------ */

static Expr* qq_expr(const qqbar_t a) { return flint_qqbar_get_expr(a); }

/* v_0(T) mod T^P and gamma = d_0 for a leaf reached through steps. */
static int compose_branch(gr_poly_t v, gr_ptr d, AcNF* F, const AcLoc* leaf,
                          const PzStep* steps, gr_ptr* xis, slong nsteps,
                          const slong* E, slong shift, slong P) {
    gr_ctx_struct* K = F->K;
    int st = GR_SUCCESS;
    slong Pleaf = P - shift;
    int ok = leaf_series(v, leaf, Pleaf > 0 ? Pleaf : 0);
    gr_ptr dm = ac_nf_elem_new(F), ck = ac_nf_elem_new(F), c0 = ac_nf_elem_new(F);
    st |= gr_one(d, K);
    gr_poly_t w;
    gr_poly_init(w, K);
    for (slong k = nsteps; k >= 1 && ok; k--) {
        const PzStep* s = steps + k - 1;
        gr_srcptr xi = xis[k - 1];
        /* v_(k-1) = d^m T^(m E_k) (xi^up + v) */
        st |= gr_pow_si(ck, xi, s->up, K);
        st |= gr_poly_set(w, v, K);
        if (w->length > 0) st |= gr_set(c0, mth_gr_poly_coeff_srcptr(w, 0, K), K);
        else st |= gr_zero(c0, K);
        st |= gr_add(c0, c0, ck, K);
        st |= gr_poly_set_coeff_scalar(w, 0, c0, K);
        st |= gr_pow_si(dm, d, s->m, K);
        st |= gr_poly_mul_scalar(w, w, dm, K);
        st |= gr_poly_shift_left(w, w, s->m * E[k], K);
        st |= gr_poly_truncate(v, w, P, K);
        /* d_(k-1) = xi^vp d^q */
        st |= gr_pow_si(dm, d, s->q, K);
        st |= gr_pow_si(ck, xi, s->vp, K);
        st |= gr_mul(d, ck, dm, K);
    }
    if (nsteps == 0) st |= gr_poly_truncate(v, v, P, K);
    gr_poly_clear(w, K);
    ac_nf_elem_free(dm, F);
    ac_nf_elem_free(ck, F);
    ac_nf_elem_free(c0, F);
    return ok && st == GR_SUCCESS;
}

/* x - x0 = gamma T^e, y = y0 + v0(T) (or 1/v0(T) when inf_y); emit. */
static int pz_emit(PzCtx* C, AcNF* F, const AcLoc* leaf, const PzStep* steps,
                   gr_ptr* xis, gr_ptr* carry, slong nsteps, slong count) {
    gr_ctx_struct* K = F->K;
    gr_srcptr y0 = carry[1];
    int st = GR_SUCCESS;
    /* E_k, d_k */
    slong* E = flint_malloc((size_t)(nsteps + 1) * sizeof(slong));
    E[nsteps] = 1;
    for (slong k = nsteps; k >= 1; k--) E[k - 1] = steps[k - 1].q * E[k];
    slong e = E[0];
    slong a = nsteps >= 1 ? steps[0].m * E[1] : 0;        /* leading exponent */
    slong shift = 0;
    for (slong k = 1; k <= nsteps; k++) shift += steps[k - 1].m * E[k];
    if (C->fn) {
        /* generic branch enumeration: hand the class to the consumer */
        gr_poly_t vg;
        gr_poly_init(vg, K);
        gr_ptr dg = ac_nf_elem_new(F);
        /* absolute T-precision; a negative prec_x asks for e |prec_x| + 1, the
         * precision a valuation test of order |prec_x| in x needs on a branch
         * of ramification e (the integral-basis loops: a node needs 3 terms,
         * not n k + 1) */
        slong Pg = C->prec_x >= 0 ? C->prec_x : e * (-C->prec_x) + 1;
        int okg = compose_branch(vg, dg, F, leaf, steps, xis, nsteps, E, shift, Pg);
        if (okg) {
            AcBranchData bd;
            bd.F = F;
            bd.e = e;
            bd.gamma = dg;
            bd.carry = (gr_srcptr*)carry;
            bd.ncarry = C->ncarry;
            bd.v = vg;
            bd.prec = Pg;
            bd.count = count;
            bd.inf_y = C->inf_y;
            okg = C->fn(C->ud, &bd);
        }
        gr_poly_clear(vg, K);
        ac_nf_elem_free(dg, F);
        flint_free(E);
        return okg;
    }
    gr_poly_t v;
    gr_poly_init(v, K);
    gr_ptr d = ac_nf_elem_new(F);
    slong P = C->nterms * e + (C->inf_y ? 2 * (a > 0 ? a : 1) + 1 : 0);
    int ok = 0;
    for (int round = 0; round < 32; round++) {
        ok = compose_branch(v, d, F, leaf, steps, xis, nsteps, E, shift, P);
        if (!ok || !C->inf_y) break;
        a = ac_poly_val(v, K);
        if (a >= 0 && P >= C->nterms * e + 2 * a + 1) break;
        P = a >= 0 ? C->nterms * e + 2 * a + 1 : 2 * P;
    }
    if (C->inf_y && a < 0) ok = 0;
    /* y-series coefficients b_k, k from kmin, as qqbar */
    slong kmin = 0, kmax = C->nterms * e;  /* exponents k/e < nterms */
    qqbar_ptr b = NULL;
    slong nb = 0;
    qqbar_t eta, g, groot, tmpq;
    qqbar_init(eta); qqbar_init(g); qqbar_init(groot); qqbar_init(tmpq);
    if (ok) {
        if (F->deg > 1) field_gen_qqbar(eta, F);
        if (!C->inf_y) {
            nb = kmax;
            b = _qqbar_vec_init(nb);
            for (slong k = 0; k < kmax && k < v->length; k++)
                elem_qqbar(b + k, mth_gr_poly_coeff_srcptr(v, k, K), F, eta);
            elem_qqbar(tmpq, y0, F, eta);
            qqbar_add(b + 0, b + 0, tmpq);
        } else {
            /* y = 1/v0 = T^-a / w(T), v0 = T^a w(T) */
            gr_poly_t wv, inv;
            gr_poly_init(wv, K);
            gr_poly_init(inv, K);
            st |= gr_poly_shift_right(wv, v, a, K);
            slong len = kmax + a;
            if (wv->length == 0 || gr_is_zero(mth_gr_poly_coeff_srcptr(wv, 0, K), K) == T_TRUE) ok = 0;
            else st |= gr_poly_inv_series(inv, wv, len, K);
            ok = ok && st == GR_SUCCESS;
            kmin = -a;
            nb = kmax - kmin;
            b = _qqbar_vec_init(nb);
            for (slong j = 0; ok && j < nb && j < inv->length; j++)
                elem_qqbar(b + j, mth_gr_poly_coeff_srcptr(inv, j, K), F, eta);
            gr_poly_clear(wv, K);
            gr_poly_clear(inv, K);
        }
        elem_qqbar(g, d, F, eta);                 /* gamma */
    }
    if (ok && !C->parametric) {
        /* coefficient of (x - x0)^(k/e): b_k gamma^(-k/e) */
        qqbar_root_ui(groot, g, (ulong)e);
        qqbar_inv(groot, groot);
        Expr** cs = mth_xmalloc((size_t)(nb > 0 ? nb : 1) * sizeof(Expr*));
        for (slong j = 0; j < nb; j++) {
            slong k = kmin + j;
            if (k >= 0) qqbar_pow_ui(tmpq, groot, (ulong)k);
            else {
                qqbar_inv(tmpq, groot);
                qqbar_pow_ui(tmpq, tmpq, (ulong)(-k));
            }
            qqbar_mul(tmpq, tmpq, b + j);
            cs[j] = qq_expr(tmpq);
        }
        /* at x0 = Infinity the kernel's convention is SeriesData[1/x, 0, ...] */
        Expr* xv = C->x_at_inf ? ac_fn(SYM_Power, 2, expr_copy((Expr*)C->x), expr_new_integer(-1))
                               : expr_copy((Expr*)C->x);
        Expr* x0e = C->x_at_inf ? expr_new_integer(0) : expr_copy((Expr*)C->x0);
        Expr* sd = expr_new_function(expr_new_symbol(SYM_SeriesData),
            (Expr*[]){ xv, x0e, ac_list(cs, (size_t)nb),
                       expr_new_integer(kmin), expr_new_integer(kmax), expr_new_integer(e) }, 6);
        free(cs);
        pz_push(C, ac_eval(sd));
    } else if (ok) {
        /* {x -> x0 + gamma t^e, y -> sum b_k t^k + O[t]^kmax} */
        Expr** cs = mth_xmalloc((size_t)(nb > 0 ? nb : 1) * sizeof(Expr*));
        for (slong j = 0; j < nb; j++) cs[j] = qq_expr(b + j);
        Expr* ys = ac_eval(expr_new_function(expr_new_symbol(SYM_SeriesData),
            (Expr*[]){ expr_copy((Expr*)C->t), expr_new_integer(0), ac_list(cs, (size_t)nb),
                       expr_new_integer(kmin), expr_new_integer(kmax), expr_new_integer(1) }, 6));
        free(cs);
        Expr* gt = ac_fn(SYM_Times, 2, qq_expr(g),
                         ac_fn(SYM_Power, 2, expr_copy((Expr*)C->t), expr_new_integer(e)));
        Expr* xs;
        if (C->x_at_inf) xs = ac_fn(SYM_Power, 2, gt, expr_new_integer(-1));
        else xs = ac_fn(SYM_Plus, 2, expr_copy((Expr*)C->x0), gt);
        Expr* pair[2] = { ac_rule(expr_copy((Expr*)C->x), ac_eval(xs)),
                          ac_rule(expr_copy((Expr*)C->y), ys) };
        pz_push(C, ac_list(pair, 2));
    }
    if (b) _qqbar_vec_clear(b, nb);
    qqbar_clear(eta); qqbar_clear(g); qqbar_clear(groot); qqbar_clear(tmpq);
    gr_poly_clear(v, K);
    ac_nf_elem_free(d, F);
    flint_free(E);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  The recursion                                                      */
/* ------------------------------------------------------------------ */

static int pz_rec(PzCtx* C, const AcLoc* G, PzStep* steps, gr_ptr* xis, gr_ptr* carry,
                  slong nsteps, slong count);

static int pz_factor(PzCtx* C, const AcLoc* G, const AcNFFactor* fac, slong t,
                     slong m, slong q, slong l, PzStep* steps, gr_ptr* xis, gr_ptr* carry,
                     slong nsteps, slong count) {
    AcNF* F = G->F;
    const gr_poly_struct* psi = fac->fac + t;
    AcNF* E = F;
    AcLoc Gm;
    const AcLoc* Gw = G;
    gr_ptr xi = NULL, th = NULL;
    gr_ptr* xs = xis;
    gr_ptr* cw = carry;
    int ok = 1;
    if (psi->length == 2) {
        xi = ac_nf_elem_new(F);
        ok = gr_neg(xi, mth_gr_poly_coeff_srcptr(psi, 0, F->K), F->K) == GR_SUCCESS;
    } else {
        E = ac_nf_extend(F, psi, fac->norm + t, fac->shift[t], &th, &xi);
        if (!E) return 0;
        ok = ac_loc_map(&Gm, G, E, th);
        Gw = &Gm;
        xs = flint_malloc((size_t)(nsteps + 1) * sizeof(gr_ptr));
        for (slong k = 0; k < nsteps; k++) {
            xs[k] = ac_nf_elem_new(E);
            ok = ok && ac_nf_map(xs[k], E, xis[k], F, th) == GR_SUCCESS;
        }
        cw = flint_malloc((size_t)C->ncarry * sizeof(gr_ptr));
        for (slong k = 0; k < C->ncarry; k++) {
            cw[k] = ac_nf_elem_new(E);
            ok = ok && ac_nf_map(cw[k], E, carry[k], F, th) == GR_SUCCESS;
        }
    }
    slong up, vp;
    ac_bezout(q, m, &up, &vp);
    steps[nsteps].m = m;
    steps[nsteps].q = q;
    steps[nsteps].up = up;
    steps[nsteps].vp = vp;
    gr_ptr* xs2 = flint_malloc((size_t)(nsteps + 1) * sizeof(gr_ptr));
    for (slong k = 0; k < nsteps; k++) xs2[k] = xs[k];
    xs2[nsteps] = xi;
    AcLoc G1;
    ac_loc_init(&G1, E);
    if (ok) ok = ac_loc_child(&G1, Gw, xi, m, q, up, vp, l);
    if (ok) ok = pz_rec(C, &G1, steps, xs2, cw, nsteps + 1, count * (psi->length - 1));
    ac_loc_clear(&G1);
    flint_free(xs2);
    ac_nf_elem_free(xi, E);
    if (E != F) {
        for (slong k = 0; k < nsteps; k++) ac_nf_elem_free(xs[k], E);
        flint_free(xs);
        for (slong k = 0; k < C->ncarry; k++) ac_nf_elem_free(cw[k], E);
        flint_free(cw);
        ac_nf_elem_free(th, E);
        ac_loc_clear(&Gm);
        ac_nf_free(E);
    }
    return ok;
}

static int pz_rec(PzCtx* C, const AcLoc* G, PzStep* steps, gr_ptr* xis, gr_ptr* carry,
                  slong nsteps, slong count) {
    if (nsteps >= PZ_MAX_DEPTH) return 0;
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
    if (h < 0) ok = 0;
    else if (h == 0) { }
    else if (h == 1) ok = pz_emit(C, F, G, steps, xis, carry, nsteps, count);
    else if (jmin >= 2) ok = 0;
    else {
        if (jmin == 1) {
            /* the exact root v = 0: a leaf with V = 0 at this node; G itself
             * has G(U, 0) = 0, so the leaf solver returns 0 */
            AcLoc Z;
            ac_loc_init(&Z, F);
            /* G / v restricted to the root v = 0: a linear leaf v = 0 */
            Z.len = 2;
            Z.c = flint_malloc(2 * sizeof(gr_poly_struct));
            gr_poly_init(Z.c + 0, F->K);
            gr_poly_init(Z.c + 1, F->K);
            ok = gr_poly_one(Z.c + 1, F->K) == GR_SUCCESS;
            if (ok) ok = pz_emit(C, F, &Z, steps, xis, carry, nsteps, count);
            ac_loc_clear(&Z);
        }
        slong* hull = flint_malloc((size_t)(h + 1) * sizeof(slong));
        slong nh = ac_lower_hull(val, jmin, h, hull);
        for (slong e = 0; e + 1 < nh && ok; e++) {
            slong ja = hull[e], jb = hull[e + 1];
            slong ia = val[ja], ib = val[jb];
            slong di = ia - ib, dj = jb - ja, g = ac_slong_gcd(di, dj);
            slong m = di / g, q = dj / g;
            slong l = q * ia + m * ja;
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
                    ok = pz_factor(C, G, &fac, t, m, q, l, steps, xis, carry, nsteps, count);
                ac_nf_factor_clear(&fac);
            }
            gr_poly_clear(phi, F->K);
        }
        flint_free(hull);
    }
    flint_free(val);
    return ok;
}

/* All branches of f over x0 (f already shifted so that x0 is the root of the
 * linear p, i.e. alpha is rational). */
static int pz_fibre(PzCtx* C, const ac_bpoly_t f, const fmpq_t x0q) {
    AcNF* K0 = ac_nf_new_q();
    gr_ptr a = ac_nf_elem_new(K0);
    int st = gr_set_fmpq(a, x0q, K0->K);
    int ok = st == GR_SUCCESS;
    /* f(x0, y) */
    gr_poly_t fa, c;
    gr_poly_init(fa, K0->K);
    gr_poly_init(c, K0->K);
    gr_ptr v = ac_nf_elem_new(K0);
    for (slong j = 0; j < f->len; j++) {
        st |= gr_poly_set_fmpz_poly(c, f->c + j, K0->K);
        st |= gr_poly_evaluate(v, c, a, K0->K);
        st |= gr_poly_set_coeff_scalar(fa, j, v, K0->K);
    }
    ok = ok && st == GR_SUCCESS;
    PzStep* steps = flint_malloc(PZ_MAX_DEPTH * sizeof(PzStep));
    AcNFFactor fac;
    memset(&fac, 0, sizeof fac);
    if (ok && fa->length >= 2) ok = ac_nf_factor(&fac, fa, K0);
    for (slong t = 0; ok && t < fac.num; t++) {
        const gr_poly_struct* r = fac.fac + t;
        AcNF* K1 = K0;
        gr_ptr y0 = NULL, a1 = NULL, th = NULL;
        if (r->length == 2) {
            y0 = ac_nf_elem_new(K0);
            a1 = ac_nf_elem_new(K0);
            ok = gr_neg(y0, mth_gr_poly_coeff_srcptr(r, 0, K0->K), K0->K) == GR_SUCCESS &&
                 gr_set(a1, a, K0->K) == GR_SUCCESS;
        } else {
            K1 = ac_nf_extend(K0, r, fac.norm + t, fac.shift[t], &th, &y0);
            if (!K1) { ok = 0; break; }
            a1 = ac_nf_elem_new(K1);
            ok = ac_nf_map(a1, K1, a, K0, th) == GR_SUCCESS;
        }
        if (ok) {
            AcLoc G;
            ac_loc_init(&G, K1);
            C->inf_y = 0;
            gr_ptr carry[2] = { a1, y0 };
            C->ncarry = 2;
            ok = ac_loc_from_bpoly_shift(&G, f, a1, y0) && pz_rec(C, &G, steps, NULL, carry, 0, 1);
            ac_loc_clear(&G);
        }
        ac_nf_elem_free(y0, K1);
        ac_nf_elem_free(a1, K1);
        if (K1 != K0) {
            ac_nf_elem_free(th, K1);
            ac_nf_free(K1);
        }
    }
    if (fac.num) ac_nf_factor_clear(&fac);
    /* y = infinity */
    if (ok && f->len - fa->length >= 1) {
        AcLoc G;
        ac_loc_init(&G, K0);
        gr_ptr zero = ac_nf_elem_new(K0);
        ok = gr_zero(zero, K0->K) == GR_SUCCESS;
        C->inf_y = 1;
        gr_ptr carry[2] = { a, zero };
        C->ncarry = 2;
        ok = ok && ac_loc_from_bpoly_inf(&G, f, a) && pz_rec(C, &G, steps, NULL, carry, 0, 1);
        C->inf_y = 0;
        ac_nf_elem_free(zero, K0);
        ac_loc_clear(&G);
    }
    flint_free(steps);
    ac_nf_elem_free(v, K0);
    gr_poly_clear(c, K0->K);
    gr_poly_clear(fa, K0->K);
    ac_nf_elem_free(a, K0);
    ac_nf_free(K0);
    return ok;
}

int ac_branches_from_loc(const AcLoc* G, gr_srcptr* carry, slong ncarry, slong prec_x,
                         int inf_y, AcBranchFn fn, void* ud) {
    PzCtx C;
    memset(&C, 0, sizeof C);
    C.fn = fn;
    C.ud = ud;
    C.prec_x = prec_x;
    C.inf_y = inf_y;
    C.ncarry = ncarry;
    gr_ptr* cw = flint_malloc((size_t)(ncarry > 0 ? ncarry : 1) * sizeof(gr_ptr));
    for (slong k = 0; k < ncarry; k++) cw[k] = (gr_ptr)carry[k];
    PzStep* steps = flint_malloc(PZ_MAX_DEPTH * sizeof(PzStep));
    int ok = pz_rec(&C, G, steps, NULL, cw, 0, 1);
    flint_free(steps);
    flint_free(cw);
    return ok;
}

int ac_branches_at_point(const ac_bpoly_t f, AcNF* K, gr_srcptr x0, gr_srcptr y0,
                         gr_srcptr* extra, slong nextra, slong prec_x, int inf_y,
                         AcBranchFn fn, void* ud) {
    slong ncarry = 2 + nextra;
    gr_srcptr* carry = flint_malloc((size_t)ncarry * sizeof(gr_srcptr));
    carry[0] = x0;
    carry[1] = y0;
    for (slong k = 0; k < nextra; k++) carry[2 + k] = extra[k];
    AcLoc G;
    ac_loc_init(&G, K);
    int ok = inf_y ? ac_loc_from_bpoly_inf(&G, f, x0) : ac_loc_from_bpoly_shift(&G, f, x0, y0);
    if (ok) ok = ac_branches_from_loc(&G, carry, ncarry, prec_x, inf_y, fn, ud);
    ac_loc_clear(&G);
    flint_free(carry);
    return ok;
}

/* The fibre over the Galois class of roots alpha = theta of K0's modulus:
 * shared by the Q and GF(p) entry points.  Frees K0. */
static int fibre_branches_in(const ac_bpoly_t f, AcNF* K0, slong prec,
                             AcBranchFn fn, void* ud) {
    gr_ptr a = ac_nf_elem_new(K0);
    int st = ac_nf_gen(a, K0);
    gr_poly_t fa, c;
    gr_poly_init(fa, K0->K);
    gr_poly_init(c, K0->K);
    gr_ptr v = ac_nf_elem_new(K0);
    for (slong j = 0; j < f->len; j++) {
        st |= gr_poly_set_fmpz_poly(c, f->c + j, K0->K);
        st |= gr_poly_evaluate(v, c, a, K0->K);
        st |= gr_poly_set_coeff_scalar(fa, j, v, K0->K);
    }
    int ok = st == GR_SUCCESS;
    AcNFFactor fac;
    memset(&fac, 0, sizeof fac);
    if (ok && fa->length >= 2) ok = ac_nf_factor(&fac, fa, K0);
    for (slong t = 0; ok && t < fac.num; t++) {
        const gr_poly_struct* r = fac.fac + t;
        AcNF* K1 = K0;
        gr_ptr y0 = NULL, a1 = NULL, th = NULL;
        if (r->length == 2) {
            y0 = ac_nf_elem_new(K0);
            a1 = ac_nf_elem_new(K0);
            ok = gr_neg(y0, mth_gr_poly_coeff_srcptr(r, 0, K0->K), K0->K) == GR_SUCCESS &&
                 gr_set(a1, a, K0->K) == GR_SUCCESS;
        } else {
            K1 = ac_nf_extend(K0, r, fac.norm + t, fac.shift[t], &th, &y0);
            if (!K1) { ok = 0; break; }
            a1 = ac_nf_elem_new(K1);
            ok = ac_nf_map(a1, K1, a, K0, th) == GR_SUCCESS;
        }
        if (ok) ok = ac_branches_at_point(f, K1, a1, y0, NULL, 0, prec, 0, fn, ud);
        ac_nf_elem_free(y0, K1);
        ac_nf_elem_free(a1, K1);
        if (K1 != K0) {
            ac_nf_elem_free(th, K1);
            ac_nf_free(K1);
        }
    }
    if (fac.num) ac_nf_factor_clear(&fac);
    if (ok && f->len - fa->length >= 1) {
        gr_ptr zero = ac_nf_elem_new(K0);
        ok = gr_zero(zero, K0->K) == GR_SUCCESS &&
             ac_branches_at_point(f, K0, a, zero, NULL, 0, prec, 1, fn, ud);
        ac_nf_elem_free(zero, K0);
    }
    ac_nf_elem_free(v, K0);
    gr_poly_clear(c, K0->K);
    gr_poly_clear(fa, K0->K);
    ac_nf_elem_free(a, K0);
    ac_nf_free(K0);
    return ok;
}

int ac_fibre_branches(const ac_bpoly_t f, const fmpz_poly_t p, slong prec,
                      AcBranchFn fn, void* ud) {
    fmpq_poly_t mq;
    fmpq_poly_init(mq);
    fmpq_poly_set_fmpz_poly(mq, p);
    AcNF* K0 = ac_nf_new(mq);
    fmpq_poly_clear(mq);
    return fibre_branches_in(f, K0, prec, fn, ud);
}

int ac_fibre_branches_mod(const ac_bpoly_t f, const nmod_poly_t P, slong prec,
                          AcBranchFn fn, void* ud) {
    AcNF* K0 = ac_nf_new_fq(P->mod.n, P);
    return fibre_branches_in(f, K0, prec, fn, ud);
}

/* ------------------------------------------------------------------ */
/*  Branch cache                                                       */
/* ------------------------------------------------------------------ */

void ac_branch_cache_init(AcBranchCache* C) { memset(C, 0, sizeof *C); }

void ac_branch_cache_clear(AcBranchCache* C) {
    for (slong i = 0; i < C->num; i++) {
        AcCachedBranch* c = C->b + i;
        ac_nf_elem_free(c->gamma, c->F);
        for (slong k = 0; k < c->ncarry; k++) ac_nf_elem_free(c->carry[k], c->F);
        gr_poly_clear(c->v, c->F->K);
        ac_nf_free(c->F);
    }
    flint_free(C->b);
    memset(C, 0, sizeof *C);
}

int ac_branch_cache_add(void* ud, const AcBranchData* b) {
    AcBranchCache* C = ud;
    if (C->num == C->alloc) {
        C->alloc = C->alloc ? 2 * C->alloc : 8;
        C->b = flint_realloc(C->b, (size_t)C->alloc * sizeof(AcCachedBranch));
    }
    AcCachedBranch* c = C->b + C->num;
    c->F = ac_nf_clone(b->F);
    c->e = b->e;
    c->prec = b->prec;
    c->count = b->count;
    c->inf_y = b->inf_y;
    c->gamma = ac_nf_elem_new(c->F);
    c->ncarry = FLINT_MIN(b->ncarry, AC_CACHE_CARRY);
    gr_poly_init(c->v, c->F->K);
    int st = ac_nf_elem_transfer(c->gamma, c->F, b->gamma, b->F);
    for (slong k = 0; k < c->ncarry; k++) {
        c->carry[k] = ac_nf_elem_new(c->F);
        st |= ac_nf_elem_transfer(c->carry[k], c->F, b->carry[k], b->F);
    }
    gr_poly_fit_length(c->v, b->v->length, c->F->K);
    for (slong i = 0; i < b->v->length; i++)
        st |= ac_nf_elem_transfer(mth_gr_poly_coeff_ptr(c->v, i, c->F->K), c->F,
                                  mth_gr_poly_coeff_srcptr(b->v, i, b->F->K), b->F);
    _gr_poly_set_length(c->v, b->v->length, c->F->K);
    _gr_poly_normalise(c->v, c->F->K);
    C->num++;
    return st == GR_SUCCESS;
}

int ac_branch_cache_run(const AcBranchCache* C, AcBranchFn fn, void* ud) {
    for (slong i = 0; i < C->num; i++) {
        const AcCachedBranch* c = C->b + i;
        gr_srcptr carry[AC_CACHE_CARRY];
        for (slong k = 0; k < c->ncarry; k++) carry[k] = c->carry[k];
        AcBranchData bd;
        bd.F = c->F;
        bd.e = c->e;
        bd.gamma = c->gamma;
        bd.carry = carry;
        bd.ncarry = c->ncarry;
        bd.v = c->v;
        bd.prec = c->prec;
        bd.count = c->count;
        bd.inf_y = c->inf_y;
        if (!fn(ud, &bd)) return 0;
    }
    return 1;
}

/* PuiseuxSeries[c, {x, x0, n}] and PuiseuxSeries[c, {x, x0, n}, t]. */
static Expr* prop_puiseux(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_PuiseuxSeries;
    if (n < 1 || n > 2) return NULL;
    const Expr* spec = r[0];
    if (!ac_is_head(spec, SYM_List) || spec->data.function.arg_count != 3 ||
        spec->data.function.args[0]->type != EXPR_SYMBOL ||
        spec->data.function.args[0]->data.symbol.name != c->x->data.symbol.name ||
        spec->data.function.args[2]->type != EXPR_INTEGER ||
        spec->data.function.args[2]->data.integer < 1 ||
        spec->data.function.args[2]->data.integer > 100000) {
        char* s = ac_str(spec);
        ac_msg(H, "spec", "%s is not a specification {x, x0, n} with x the curve's first variable and n a positive integer.", s);
        free(s);
        return NULL;
    }
    if (n == 2 && r[1]->type != EXPR_SYMBOL) {
        char* s = ac_str(r[1]);
        ac_msg(H, "par", "%s is not a symbol to use as the parameter.", s);
        free(s);
        return NULL;
    }
    if (c->z) {
        ac_msg(H, "proj", "%s", "Use the affine chart: PuiseuxSeries[c[\"AffineCurve\"], ...].");
        return NULL;
    }
    const Expr* x0 = spec->data.function.args[1];
    PzCtx C;
    memset(&C, 0, sizeof C);
    C.nterms = (slong)spec->data.function.args[2]->data.integer;
    C.x = c->x;
    C.y = c->y;
    C.x0 = x0;
    C.parametric = (n == 2);
    C.t = n == 2 ? r[1] : NULL;
    C.x_at_inf = ac_is_head(x0, SYM_DirectedInfinity) ||
                 (x0->type == EXPR_SYMBOL && x0->data.symbol.name == SYM_Infinity);
    fmpq_t q;
    fmpq_init(q);
    ac_bpoly_t f;
    ac_bpoly_init(f);
    int ok = 1;
    if (C.x_at_inf) {
        slong dx = ac_bpoly_deg_x(c->f);
        ac_bpoly_set(f, c->f);
        for (slong j = 0; j < f->len; j++) fmpz_poly_reverse(f->c + j, f->c + j, dx + 1);
        ac_bpoly_normalise(f);
    } else if (ac_expr_to_fmpq(x0, q)) {
        ac_bpoly_set(f, c->f);
    } else {
        char* s = ac_str(x0);
        ac_msg(H, "alg", "Expansions at the algebraic point %s are not yet supported; give a rational point or Infinity.", s);
        free(s);
        ok = 0;
    }
    Expr* out = NULL;
    if (ok) {
        ok = pz_fibre(&C, f, q);
        if (ok) out = ac_list(C.out, C.nout);
        else {
            for (size_t i = 0; i < C.nout; i++) expr_free(C.out[i]);
            ac_msg(H, "fail", "%s", "The Newton-Puiseux expansion failed.");
        }
    }
    free(C.out);
    ac_bpoly_clear(f);
    fmpq_clear(q);
    return out;
}

void ac_puiseux_register(void) {
    ac_register_property("PuiseuxSeries", SYM_PuiseuxSeries, prop_puiseux, 1, 2,
        "PuiseuxSeries[c, {x, x0, n}] gives the Puiseux expansions of all branches of the curve c over "
        "x = x0: the fractional power series y(x) with f(x, y(x)) = 0, to order (x - x0)^n. "
        "The curve c is an affine AlgebraicCurve[f, {x, y}], or the two arguments f, {x, y}; x must be its "
        "first variable, x0 an exact rational or Infinity (series in 1/x, SeriesData[1/x, 0, ...]), and n a "
        "positive integer. The branches are grouped into Galois classes (Duval's rational Puiseux "
        "expansions): one series is returned per class, a representative with exact algebraic coefficients "
        "(radicals or Root objects at one fixed embedding), so a class of conjugate branches appears once. "
        "Branches through finite points (x0, y0) for every root y0 of f(x0, y), and branches with "
        "y -> Infinity (Laurent terms in (x - x0)^(1/e)), are all included; each series has denominator e, "
        "its ramification index. PuiseuxSeries[c, {x, x0, n}, t] returns instead each class as Duval's "
        "rational parametrization {x -> x0 + gamma t^e, y -> series in t}, whose coefficients lie in the "
        "residue field of the class with no e-th roots (x -> 1/(gamma t^e) at Infinity). Algorithm: Duval's "
        "rational Newton-Puiseux recursion over exact number fields (towers kept as one simple field by "
        "primitive elements), each regular leaf solved as a power series by Newton iteration, then "
        "composed back through the substitutions u = xi^v' U^q, v = U^m (xi^u' + V). Covers Maple's "
        "algcurves[puiseux] and algcurves[algfun_series_sol]. The same as c[\"PuiseuxSeries\", {x, x0, n}]. "
        "Messages: ::spec (bad {x, x0, n}), ::par (parameter not a symbol), ::alg (algebraic x0, not yet "
        "supported), ::proj (use the affine chart), ::fail.");
}

#else /* !USE_FLINT */

void ac_puiseux_register(void) {
    ac_register_property("PuiseuxSeries", SYM_PuiseuxSeries, NULL, 1, 2,
        "PuiseuxSeries[c, {x, x0, n}] gives the Puiseux expansions of the branches of the curve c over x = x0.");
}

#endif /* USE_FLINT */
