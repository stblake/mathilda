/*
 * ac_nf.c
 * -------
 * Number fields for the local analysis (see ac_nf.h).
 *
 * FACTORISATION OVER K = Q(theta) (Trager 1976).  For a squarefree phi in
 * K[Z], choose an integer s such that the norm
 *     N_s(Z) = Res_t( m(t), phi(Z - s t)|_{theta -> t} )
 * is squarefree.  Then N_s factors over Q as N_1 ... N_r, and the irreducible
 * factors of phi over K are phi_i = gcd_K(phi(Z), N_i(Z + s theta)).  Moreover
 * N_i is the minimal polynomial over Q of xi_i + s theta for any root xi_i of
 * phi_i -- a primitive element of K(xi_i), which ac_nf_extend uses directly.
 * Multiplicities come from FLINT's squarefree factorisation over K first.
 *
 * EXTENSION.  K' = K(xi) = Q(eta), eta = xi + s theta with minimal polynomial
 * N_i.  theta is recovered as the root of gcd_{K'}( m(t), psi(eta - s t) ),
 * which is linear in t (Trager's lemma), and xi = eta - s theta.
 */
#include "ac_nf.h"

#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpq.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpq_mpoly.h>
#include <flint/fmpz_vec.h>
#include <flint/nmod.h>
#include <flint/fmpq_mat.h>
#include <flint/fq_nmod_poly.h>
#include <flint/fq_nmod_poly_factor.h>

#include "ffield/ff_xgcd.h"

/* ------------------------------------------------------------------ */
/*  Fields and elements                                                */
/* ------------------------------------------------------------------ */

AcNF* ac_nf_new(const fmpq_poly_t m) {
    AcNF* F = flint_malloc(sizeof(AcNF));
    fmpq_poly_init(F->m);
    fmpq_poly_set(F->m, m);
    gr_ctx_init_nf(F->K, m);
    F->deg = fmpq_poly_degree(m);
    F->kind = AC_NF_KIND_Q;
    F->p = 0;
    nmod_poly_init(F->mp, 2);
    F->fq = NULL;
    return F;
}

AcNF* ac_nf_new_fq(ulong p, const nmod_poly_t mp) {
    AcNF* F = flint_malloc(sizeof(AcNF));
    fmpq_poly_init(F->m);
    F->kind = AC_NF_KIND_FQ;
    F->p = p;
    nmod_poly_init(F->mp, p);
    nmod_poly_make_monic(F->mp, mp);
    F->deg = nmod_poly_degree(mp);
    F->fq = flint_malloc(sizeof(fq_nmod_ctx_struct));
    fq_nmod_ctx_init_modulus(F->fq, F->mp, "t");
    _gr_ctx_init_fq_nmod_from_ref(F->K, F->fq);
    return F;
}

AcNF* ac_nf_new_fp(ulong p) {
    nmod_poly_t t;
    nmod_poly_init(t, p);
    nmod_poly_set_coeff_ui(t, 1, 1);
    AcNF* F = ac_nf_new_fq(p, t);
    nmod_poly_clear(t);
    return F;
}

void ac_nf_get_nmod_poly(nmod_poly_t out, gr_srcptr a, AcNF* F) {
    /* an fq_nmod element IS an nmod_poly of degree < deg, reduced mod mp */
    (void)F;
    nmod_poly_set(out, (const nmod_poly_struct*)a);
}

AcNF* ac_nf_new_q(void) {
    fmpq_poly_t t;
    fmpq_poly_init(t);
    fmpq_poly_set_coeff_si(t, 1, 1);
    AcNF* F = ac_nf_new(t);
    fmpq_poly_clear(t);
    return F;
}

void ac_nf_free(AcNF* F) {
    if (!F) return;
    /* FQ: the gr context took ownership of F->fq (_gr_ctx_init_fq_nmod_from_ref
     * stores the pointer; its ctx_clear clears and frees it). */
    gr_ctx_clear(F->K);
    nmod_poly_clear(F->mp);
    fmpq_poly_clear(F->m);
    flint_free(F);
}

AcNF* ac_nf_clone(const AcNF* F) {
    if (F->kind == AC_NF_KIND_FQ) return ac_nf_new_fq(F->p, F->mp);
    return ac_nf_new(F->m);
}

int ac_nf_elem_transfer(gr_ptr out, AcNF* dst, gr_srcptr a, AcNF* src) {
    if (src->kind == AC_NF_KIND_FQ) {
        nmod_poly_set((nmod_poly_struct*)out, (const nmod_poly_struct*)a);
        return GR_SUCCESS;
    }
    fmpq_poly_t p;
    fmpq_poly_init(p);
    ac_nf_get_fmpq_poly(p, a, src);
    int st = ac_nf_set_fmpq_poly(out, p, dst);
    fmpq_poly_clear(p);
    return st;
}

gr_ptr ac_nf_elem_new(AcNF* F) {
    return gr_heap_init(F->K);
}

void ac_nf_elem_free(gr_ptr a, AcNF* F) {
    if (a) gr_heap_clear(a, F->K);
}

void ac_nf_get_fmpq_poly(fmpq_poly_t p, gr_srcptr a, AcNF* F) {
    nf_elem_get_fmpq_poly(p, (const nf_elem_struct*)a, AC_NF_PTR(F));
}

int ac_nf_set_fmpq_poly(gr_ptr a, const fmpq_poly_t p, AcNF* F) {
    fmpq_poly_t r;
    fmpq_poly_init(r);
    fmpq_poly_rem(r, p, F->m);
    nf_elem_set_fmpq_poly((nf_elem_struct*)a, r, AC_NF_PTR(F));
    fmpq_poly_clear(r);
    return GR_SUCCESS;
}

int ac_nf_gen(gr_ptr a, AcNF* F) {
    if (F->kind == AC_NF_KIND_FQ) {
        /* theta = t mod mp; for deg 1 the root of mp = t + c0 is -c0 */
        if (F->deg == 1)
            return gr_set_ui(a, nmod_neg(nmod_poly_get_coeff_ui(F->mp, 0), F->mp->mod), F->K);
        nmod_poly_struct* e = (nmod_poly_struct*)a;
        nmod_poly_zero(e);
        nmod_poly_set_coeff_ui(e, 1, 1);
        return GR_SUCCESS;
    }
    if (F->deg == 1) {
        /* theta is the root of m(t) = m1 t + m0. */
        fmpq_t c0, c1;
        fmpq_init(c0);
        fmpq_init(c1);
        fmpq_poly_get_coeff_fmpq(c0, F->m, 0);
        fmpq_poly_get_coeff_fmpq(c1, F->m, 1);
        fmpq_div(c0, c0, c1);
        fmpq_neg(c0, c0);
        int st = gr_set_fmpq(a, c0, F->K);
        fmpq_clear(c0);
        fmpq_clear(c1);
        return st;
    }
    return gr_gen(a, F->K);
}

int ac_nf_map(gr_ptr out, AcNF* Knew, gr_srcptr a, AcNF* K, gr_srcptr theta_img) {
    if (K->kind == AC_NF_KIND_FQ) {
        const nmod_poly_struct* pa = (const nmod_poly_struct*)a;
        int st = gr_zero(out, Knew->K);
        for (slong i = nmod_poly_degree(pa); i >= 0; i--) {
            st |= gr_mul(out, out, theta_img, Knew->K);
            st |= gr_add_ui(out, out, nmod_poly_get_coeff_ui(pa, i), Knew->K);
        }
        return st;
    }
    fmpq_poly_t p;
    fmpq_poly_init(p);
    ac_nf_get_fmpq_poly(p, a, K);
    /* Horner in Knew. */
    int st = gr_zero(out, Knew->K);
    gr_ptr c = ac_nf_elem_new(Knew);
    fmpq_t q;
    fmpq_init(q);
    for (slong i = fmpq_poly_degree(p); i >= 0; i--) {
        st |= gr_mul(out, out, theta_img, Knew->K);
        fmpq_poly_get_coeff_fmpq(q, p, i);
        st |= gr_set_fmpq(c, q, Knew->K);
        st |= gr_add(out, out, c, Knew->K);
    }
    fmpq_clear(q);
    ac_nf_elem_free(c, Knew);
    fmpq_poly_clear(p);
    return st;
}

int ac_nf_map_init(AcNFMap* M, AcNF* E, AcNF* K, gr_srcptr theta_img) {
    M->K = K;
    M->E = E;
    M->pw = NULL;
    M->qp = NULL;
    slong d = K->deg;
    int st = GR_SUCCESS;
    if (K->kind == AC_NF_KIND_FQ) {
        M->pw = gr_heap_init_vec(d, E->K);
        slong sz = E->K->sizeof_elem;
        st |= gr_one(M->pw, E->K);
        for (slong i = 1; i < d; i++)
            st |= gr_mul((char*)M->pw + i * sz, (char*)M->pw + (i - 1) * sz, theta_img, E->K);
        return st;
    }
    /* over Q the images are combined as rational polynomials in E's
     * generator (one common denominator), not by element arithmetic, which
     * renormalises its rationals at every addition */
    M->qp = flint_malloc((size_t)(d > 0 ? d : 1) * sizeof(fmpq_poly_struct));
    gr_ptr cur = ac_nf_elem_new(E);
    st |= gr_one(cur, E->K);
    for (slong i = 0; i < d; i++) {
        fmpq_poly_init(M->qp + i);
        ac_nf_get_fmpq_poly(M->qp + i, cur, E);
        if (i + 1 < d) st |= gr_mul(cur, cur, theta_img, E->K);
    }
    ac_nf_elem_free(cur, E);
    return st;
}

int ac_nf_map_apply(gr_ptr out, const AcNFMap* M, gr_srcptr a) {
    AcNF* K = M->K;
    AcNF* E = M->E;
    int st = GR_SUCCESS;
    if (K->kind == AC_NF_KIND_FQ) {
        slong sz = E->K->sizeof_elem;
        st |= gr_zero(out, E->K);
        const nmod_poly_struct* pa = (const nmod_poly_struct*)a;
        gr_ptr t = ac_nf_elem_new(E);
        for (slong i = 0; i <= nmod_poly_degree(pa); i++) {
            ulong c = nmod_poly_get_coeff_ui(pa, i);
            if (!c) continue;
            st |= gr_mul_ui(t, (char*)M->pw + i * sz, c, E->K);
            st |= gr_add(out, out, t, E->K);
        }
        ac_nf_elem_free(t, E);
        return st;
    }
    fmpq_poly_t p, acc, tmp;
    fmpq_poly_init(p);
    fmpq_poly_init(acc);
    fmpq_poly_init(tmp);
    ac_nf_get_fmpq_poly(p, a, K);
    fmpq_t q;
    fmpq_init(q);
    for (slong i = 0; i <= fmpq_poly_degree(p); i++) {
        fmpq_poly_get_coeff_fmpq(q, p, i);
        if (fmpq_is_zero(q)) continue;
        fmpq_poly_scalar_mul_fmpq(tmp, M->qp + i, q);
        fmpq_poly_add(acc, acc, tmp);
    }
    st |= ac_nf_set_fmpq_poly(out, acc, E);
    fmpq_clear(q);
    fmpq_poly_clear(p);
    fmpq_poly_clear(acc);
    fmpq_poly_clear(tmp);
    return st;
}

void ac_nf_map_clear(AcNFMap* M) {
    if (M->pw) gr_heap_clear_vec(M->pw, M->K->deg, M->E->K);
    if (M->qp) {
        for (slong i = 0; i < M->K->deg; i++) fmpq_poly_clear(M->qp + i);
        flint_free(M->qp);
    }
    M->pw = NULL;
    M->qp = NULL;
}

/* ------------------------------------------------------------------ */
/*  Factorisation                                                      */
/* ------------------------------------------------------------------ */

/* phi in K[Z] -> Phi(Z, t) in Q[Z, t] (theta -> t); ctx has 2 vars (Z, t). */
static void phi_to_mpoly(fmpq_mpoly_t P, const gr_poly_t phi, AcNF* F,
                         const fmpq_mpoly_ctx_t ctx) {
    fmpq_mpoly_zero(P, ctx);
    fmpq_poly_t c;
    fmpq_poly_init(c);
    fmpq_t q;
    fmpq_init(q);
    ulong e[2];
    for (slong k = 0; k < phi->length; k++) {
        ac_nf_get_fmpq_poly(c, mth_gr_poly_coeff_srcptr(phi, k, F->K), F);
        for (slong i = 0; i <= fmpq_poly_degree(c); i++) {
            fmpq_poly_get_coeff_fmpq(q, c, i);
            if (fmpq_is_zero(q)) continue;
            e[0] = (ulong)k;
            e[1] = (ulong)(F->deg == 1 ? 0 : i);
            fmpq_mpoly_t mono;
            fmpq_mpoly_init(mono, ctx);
            fmpq_mpoly_set_coeff_fmpq_ui(mono, q, e, ctx);
            fmpq_mpoly_add(P, P, mono, ctx);
            fmpq_mpoly_clear(mono, ctx);
        }
    }
    fmpq_clear(q);
    fmpq_poly_clear(c);
}

/* N_s(Z) = Res_t(m(t), Phi(Z - s t, t)) as fmpq_poly; 1 on success. */
static int trager_norm(fmpq_poly_t N, const fmpq_mpoly_t Phi, AcNF* F, slong s,
                       const fmpq_mpoly_ctx_t ctx) {
    if (F->deg == 1) {
        /* K = Q: the norm is phi itself, with theta substituted (Phi has no t). */
        fmpq_poly_zero(N);
        slong n = fmpq_mpoly_length(Phi, ctx);
        fmpq_t q;
        fmpq_init(q);
        ulong e[2];
        for (slong k = 0; k < n; k++) {
            fmpq_mpoly_get_term_coeff_fmpq(q, Phi, k, ctx);
            fmpq_mpoly_get_term_exp_ui(e, Phi, k, ctx);
            fmpq_t old;
            fmpq_init(old);
            fmpq_poly_get_coeff_fmpq(old, N, (slong)e[0]);
            fmpq_add(old, old, q);
            fmpq_poly_set_coeff_fmpq(N, (slong)e[0], old);
            fmpq_clear(old);
        }
        fmpq_clear(q);
        return 1;
    }
    /* Horner in Z with Z -> Z - s t: Phi = sum_k c_k(t) Z^k. */
    fmpq_mpoly_t L, acc, ck, M, R;
    fmpq_mpoly_init(L, ctx);
    fmpq_mpoly_init(acc, ctx);
    fmpq_mpoly_init(ck, ctx);
    fmpq_mpoly_init(M, ctx);
    fmpq_mpoly_init(R, ctx);
    ulong e[2];
    /* L = Z - s t */
    e[0] = 1; e[1] = 0;
    {
        fmpq_t one;
        fmpq_init(one);
        fmpq_one(one);
        fmpq_mpoly_set_coeff_fmpq_ui(L, one, e, ctx);
        fmpq_clear(one);
    }
    if (s != 0) {
        fmpq_t sq;
        fmpq_init(sq);
        fmpq_set_si(sq, -s, 1);
        e[0] = 0; e[1] = 1;
        fmpq_mpoly_set_coeff_fmpq_ui(L, sq, e, ctx);
        fmpq_clear(sq);
    }
    slong degZ = fmpq_mpoly_degree_si(Phi, 0, ctx);
    fmpq_t q;
    fmpq_init(q);
    for (slong k = degZ; k >= 0; k--) {
        fmpq_mpoly_mul(acc, acc, L, ctx);
        /* c_k(t): the terms of Phi with Z-exponent k */
        fmpq_mpoly_zero(ck, ctx);
        slong n = fmpq_mpoly_length(Phi, ctx);
        ulong ex[2];
        for (slong j = 0; j < n; j++) {
            fmpq_mpoly_get_term_exp_ui(ex, Phi, j, ctx);
            if ((slong)ex[0] != k) continue;
            fmpq_mpoly_get_term_coeff_fmpq(q, Phi, j, ctx);
            ex[0] = 0;
            fmpq_mpoly_t mono;
            fmpq_mpoly_init(mono, ctx);
            fmpq_mpoly_set_coeff_fmpq_ui(mono, q, ex, ctx);
            fmpq_mpoly_add(ck, ck, mono, ctx);
            fmpq_mpoly_clear(mono, ctx);
        }
        fmpq_mpoly_add(acc, acc, ck, ctx);
    }
    /* M(t) */
    fmpq_mpoly_zero(M, ctx);
    for (slong i = 0; i <= fmpq_poly_degree(F->m); i++) {
        fmpq_poly_get_coeff_fmpq(q, F->m, i);
        if (fmpq_is_zero(q)) continue;
        e[0] = 0; e[1] = (ulong)i;
        fmpq_mpoly_set_coeff_fmpq_ui(M, q, e, ctx);
    }
    int ok = fmpq_mpoly_resultant(R, M, acc, 1, ctx);
    if (ok) {
        fmpq_poly_zero(N);
        slong n = fmpq_mpoly_length(R, ctx);
        for (slong j = 0; j < n; j++) {
            fmpq_mpoly_get_term_exp_ui(e, R, j, ctx);
            if (e[1] != 0) { ok = 0; break; }
            fmpq_mpoly_get_term_coeff_fmpq(q, R, j, ctx);
            fmpq_poly_set_coeff_fmpq(N, (slong)e[0], q);
        }
    }
    fmpq_clear(q);
    fmpq_mpoly_clear(L, ctx);
    fmpq_mpoly_clear(acc, ctx);
    fmpq_mpoly_clear(ck, ctx);
    fmpq_mpoly_clear(M, ctx);
    fmpq_mpoly_clear(R, ctx);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  gcd over K[Z]: certified modular over a number field               */
/* ------------------------------------------------------------------ */

static int nf_modular_ok(const AcNF* F, const gr_poly_t a, const gr_poly_t b) {
    return F->kind != AC_NF_KIND_FQ && F->deg >= 2 && a->length >= 2 && b->length >= 2;
}

static void poly_to_qt(ff_qtpoly_struct* q, const gr_poly_t a, AcNF* F) {
    ff_qtpoly_set_length(q, a->length);
    for (slong i = 0; i < a->length; i++)
        ac_nf_get_fmpq_poly(q->c + i, mth_gr_poly_coeff_srcptr(a, i, F->K), F);
    ff_qtpoly_normalise(q);
}

static int poly_from_qt(gr_poly_t a, const ff_qtpoly_struct* q, AcNF* F) {
    int st = gr_poly_zero(a, F->K);
    gr_ptr e = ac_nf_elem_new(F);
    for (slong i = 0; i < q->len; i++) {
        st |= ac_nf_set_fmpq_poly(e, q->c + i, F);
        st |= gr_poly_set_coeff_scalar(a, i, e, F->K);
    }
    ac_nf_elem_free(e, F);
    return st;
}

int ac_nf_poly_gcd(gr_poly_t g, const gr_poly_t a, const gr_poly_t b, AcNF* F) {
    if (nf_modular_ok(F, a, b)) {
        ff_qtpoly_struct qa, qb, qg;
        ff_qtpoly_init(&qa); ff_qtpoly_init(&qb); ff_qtpoly_init(&qg);
        fmpq_poly_t mu;
        fmpq_poly_init(mu);
        fmpq_poly_make_monic(mu, F->m);
        poly_to_qt(&qa, a, F);
        poly_to_qt(&qb, b, F);
        int ok = ff_gcd_modular(&qg, &qa, &qb, mu, NULL);
        int st = ok ? poly_from_qt(g, &qg, F) : GR_UNABLE;
        fmpq_poly_clear(mu);
        ff_qtpoly_clear(&qa); ff_qtpoly_clear(&qb); ff_qtpoly_clear(&qg);
        if (ok && st == GR_SUCCESS) return gr_poly_make_monic(g, g, F->K);
    }
    int st = gr_poly_gcd(g, a, b, F->K);
    if (st == GR_SUCCESS && g->length > 0) st |= gr_poly_make_monic(g, g, F->K);
    return st;
}

int ac_nf_poly_xgcd(gr_poly_t g, gr_poly_t s, gr_poly_t t, const gr_poly_t a, const gr_poly_t b, AcNF* F) {
    if (nf_modular_ok(F, a, b)) {
        ff_qtpoly_struct qa, qb, qg, qs, qt;
        ff_qtpoly_init(&qa); ff_qtpoly_init(&qb); ff_qtpoly_init(&qg);
        ff_qtpoly_init(&qs); ff_qtpoly_init(&qt);
        fmpq_poly_t mu;
        fmpq_poly_init(mu);
        fmpq_poly_make_monic(mu, F->m);
        poly_to_qt(&qa, a, F);
        poly_to_qt(&qb, b, F);
        int ok = ff_xgcd_modular(&qg, &qs, &qt, &qa, &qb, mu, NULL);
        int st = GR_UNABLE;
        if (ok) {
            st = poly_from_qt(g, &qg, F);
            st |= poly_from_qt(s, &qs, F);
            st |= poly_from_qt(t, &qt, F);
        }
        fmpq_poly_clear(mu);
        ff_qtpoly_clear(&qa); ff_qtpoly_clear(&qb); ff_qtpoly_clear(&qg);
        ff_qtpoly_clear(&qs); ff_qtpoly_clear(&qt);
        if (ok && st == GR_SUCCESS) return GR_SUCCESS;
    }
    return gr_poly_xgcd_euclidean(g, s, t, a, b, F->K);
}

static int fmpq_poly_squarefree_q(const fmpq_poly_t p) {
    fmpq_poly_t d, g;
    fmpq_poly_init(d);
    fmpq_poly_init(g);
    fmpq_poly_derivative(d, p);
    fmpq_poly_gcd(g, p, d);
    int r = fmpq_poly_degree(g) == 0;
    fmpq_poly_clear(d);
    fmpq_poly_clear(g);
    return r;
}

/* Append a factor (takes ownership of nothing; copies). */
static void push_factor(AcNFFactor* out, const gr_poly_t f, slong mult,
                        const fmpz_poly_t norm, slong shift, AcNF* F) {
    slong k = out->num++;
    out->fac = flint_realloc(out->fac, (size_t)out->num * sizeof(gr_poly_struct));
    out->mult = flint_realloc(out->mult, (size_t)out->num * sizeof(slong));
    out->norm = flint_realloc(out->norm, (size_t)out->num * sizeof(fmpz_poly_struct));
    out->shift = flint_realloc(out->shift, (size_t)out->num * sizeof(slong));
    gr_poly_init(out->fac + k, F->K);
    GR_MUST_SUCCEED(gr_poly_set(out->fac + k, f, F->K));
    out->mult[k] = mult;
    fmpz_poly_init(out->norm + k);
    fmpz_poly_set(out->norm + k, norm);
    out->shift[k] = shift;
}

/* Irreducible factors of a squarefree monic g over K, each with multiplicity
 * `mult`. */
static int factor_squarefree_part(AcNFFactor* out, const gr_poly_t g, slong mult, AcNF* F) {
    slong dg = g->length - 1;
    if (dg <= 0) return 1;
    if (dg == 1 && F->deg > 1) {
        /* A linear factor is irreducible: no norm is needed.  Every caller
         * reads the Trager data (norm, shift) only to extend K by a factor of
         * degree >= 2 (ac_nf_extend), so it is left zero here.  Computing it
         * cost a resultant and a factorisation over Q of degree [K : Q]: 42 s
         * of a 51 s integral basis over Q(3^(1/6)), on a repeated root of a
         * fibre over a residue field of degree 36. */
        fmpz_poly_t zero;
        fmpz_poly_init(zero);
        gr_poly_t G;
        gr_poly_init(G, F->K);
        int st = gr_poly_make_monic(G, g, F->K);
        if (st == GR_SUCCESS) push_factor(out, G, mult, zero, 0, F);
        gr_poly_clear(G, F->K);
        fmpz_poly_clear(zero);
        return st == GR_SUCCESS;
    }
    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_ctx_init(ctx, 2, ORD_LEX);
    fmpq_mpoly_t Phi;
    fmpq_mpoly_init(Phi, ctx);
    phi_to_mpoly(Phi, g, F, ctx);
    fmpq_poly_t N;
    fmpq_poly_init(N);
    int ok = 0;
    slong s = 0;
    static const slong shifts[] = {0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 7, -7, 11, 13, 17};
    for (size_t k = 0; k < sizeof shifts / sizeof shifts[0]; k++) {
        s = shifts[k];
        if (F->deg == 1 && s != 0) break;
        if (!trager_norm(N, Phi, F, s, ctx)) break;
        if (fmpq_poly_degree(N) == dg * F->deg && fmpq_poly_squarefree_q(N)) { ok = 1; break; }
    }
    if (ok) {
        fmpz_poly_t Nz;
        fmpz_poly_init(Nz);
        fmpq_poly_get_numerator(Nz, N);
        fmpz_poly_primitive_part(Nz, Nz);
        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, Nz);
        gr_ptr c = ac_nf_elem_new(F);
        gr_poly_t Ni, G;
        gr_poly_init(Ni, F->K);
        gr_poly_init(G, F->K);
        int st = GR_SUCCESS;
        if (F->deg == 1) {
            /* Over Q the norm factors ARE the factors. */
            for (slong i = 0; i < fac->num; i++) {
                fmpz_poly_struct* Nf = fac->p + i;
                st |= gr_poly_set_fmpz_poly(G, Nf, F->K);
                st |= gr_poly_make_monic(G, G, F->K);
                fmpz_poly_t lin;
                fmpz_poly_init(lin);
                fmpz_poly_set(lin, Nf);
                push_factor(out, G, mult, lin, 0, F);
                fmpz_poly_clear(lin);
            }
        } else {
            st |= ac_nf_gen(c, F);
            st |= gr_mul_si(c, c, s, F->K);      /* s theta */
            for (slong i = 0; i < fac->num; i++) {
                st |= gr_poly_set_fmpz_poly(Ni, fac->p + i, F->K);
                st |= gr_poly_taylor_shift(Ni, Ni, c, F->K);   /* N_i(Z + s theta) */
                st |= ac_nf_poly_gcd(G, g, Ni, F);
                st |= gr_poly_make_monic(G, G, F->K);
                if (G->length >= 2) push_factor(out, G, mult, fac->p + i, s, F);
            }
        }
        ok = (st == GR_SUCCESS);
        gr_poly_clear(Ni, F->K);
        gr_poly_clear(G, F->K);
        ac_nf_elem_free(c, F);
        fmpz_poly_factor_clear(fac);
        fmpz_poly_clear(Nz);
    }
    fmpq_poly_clear(N);
    fmpq_mpoly_clear(Phi, ctx);
    fmpq_mpoly_ctx_clear(ctx);
    return ok;
}

/* Over GF(p^k): FLINT's factorisation (Berlekamp / Cantor-Zassenhaus, with the
 * characteristic-p squarefree split), no norms. */
static int fq_factor(AcNFFactor* out, const gr_poly_t phi, AcNF* F) {
    const fq_nmod_ctx_struct* ctx = F->fq;
    fq_nmod_poly_t P;
    fq_nmod_poly_init(P, ctx);
    for (slong i = 0; i < phi->length; i++)
        fq_nmod_poly_set_coeff(P, i, (const fq_nmod_struct*)mth_gr_poly_coeff_srcptr(phi, i, F->K), ctx);
    int ok = !fq_nmod_poly_is_zero(P, ctx);
    if (ok) {
        fq_nmod_poly_factor_t fac;
        fq_nmod_poly_factor_init(fac, ctx);
        fq_nmod_t lead;
        fq_nmod_init(lead, ctx);
        fq_nmod_poly_factor(fac, lead, P, ctx);
        fmpz_poly_t zero;
        fmpz_poly_init(zero);
        gr_poly_t G;
        gr_poly_init(G, F->K);
        for (slong i = 0; ok && i < fac->num; i++) {
            const fq_nmod_poly_struct* fi = fac->poly + i;
            int st = gr_poly_zero(G, F->K);
            for (slong j = 0; j < fi->length; j++)
                st |= gr_poly_set_coeff_scalar(G, j, fi->coeffs + j, F->K);
            st |= gr_poly_make_monic(G, G, F->K);
            if (st != GR_SUCCESS) { ok = 0; break; }
            push_factor(out, G, fac->exp[i], zero, 0, F);
        }
        gr_poly_clear(G, F->K);
        fmpz_poly_clear(zero);
        fq_nmod_clear(lead, ctx);
        fq_nmod_poly_factor_clear(fac, ctx);
    }
    fq_nmod_poly_clear(P, ctx);
    if (!ok) ac_nf_factor_clear(out);
    return ok;
}

/* Squarefree decomposition by Yun's algorithm over the number field F->K
 * (characteristic 0), from gcd / derivative / division alone: the vector
 * types of gr_poly_factor_squarefree changed between FLINT 3 releases
 * (gr_vec_t over a polynomial ring before 3.3-ish, gr_poly_vec_t / fmpz_vec_t
 * in 3.6), and the primitives used here have one signature in every 3.x
 * (issue #144).  With f monic, b = gcd(f, f'), c = f/b, d = f'/b: repeatedly
 * d <- d - c', a = gcd(c, d) is the factor of multiplicity i, c <- c/a,
 * d <- d/a. */
int ac_nf_factor(AcNFFactor* out, const gr_poly_t phi, AcNF* F) {
    memset(out, 0, sizeof(*out));
    out->F = F;
    if (phi->length < 2) return 1;
    if (F->kind == AC_NF_KIND_FQ) return fq_factor(out, phi, F);
    gr_ctx_struct* K = F->K;
    gr_poly_t f, df, b, c, d, a, t, dc;
    gr_poly_init(f, K); gr_poly_init(df, K); gr_poly_init(b, K); gr_poly_init(c, K);
    gr_poly_init(d, K); gr_poly_init(a, K); gr_poly_init(t, K); gr_poly_init(dc, K);
    int st = GR_SUCCESS;
    st |= gr_poly_make_monic(f, phi, K);
    st |= gr_poly_derivative(df, f, K);
    st |= ac_nf_poly_gcd(b, f, df, F);
    st |= gr_poly_make_monic(b, b, K);
    st |= gr_poly_div(c, f, b, K);
    st |= gr_poly_div(d, df, b, K);
    int ok = st == GR_SUCCESS;
    for (slong i = 1; ok && c->length > 1; i++) {
        st |= gr_poly_derivative(dc, c, K);
        st |= gr_poly_sub(d, d, dc, K);
        st |= ac_nf_poly_gcd(a, c, d, F);
        st |= gr_poly_make_monic(a, a, K);
        if (st != GR_SUCCESS) { ok = 0; break; }
        if (a->length > 1) ok = factor_squarefree_part(out, a, i, F);
        st |= gr_poly_div(t, c, a, K);
        gr_poly_swap(c, t, K);
        st |= gr_poly_div(t, d, a, K);
        gr_poly_swap(d, t, K);
        if (st != GR_SUCCESS) ok = 0;
    }
    gr_poly_clear(f, K); gr_poly_clear(df, K); gr_poly_clear(b, K); gr_poly_clear(c, K);
    gr_poly_clear(d, K); gr_poly_clear(a, K); gr_poly_clear(t, K); gr_poly_clear(dc, K);
    if (!ok) ac_nf_factor_clear(out);
    return ok;
}

void ac_nf_factor_clear(AcNFFactor* f) {
    for (slong i = 0; i < f->num; i++) {
        gr_poly_clear(f->fac + i, f->F->K);
        fmpz_poly_clear(f->norm + i);
    }
    flint_free(f->fac);
    flint_free(f->mult);
    flint_free(f->norm);
    flint_free(f->shift);
    memset(f, 0, sizeof(*f));
}

/* ------------------------------------------------------------------ */
/*  Extension                                                          */
/* ------------------------------------------------------------------ */

/* One root in E of P, a product of distinct linear factors over E. */
static int fq_one_root(fq_nmod_t r, const fq_nmod_poly_t P, const fq_nmod_ctx_t ctx) {
    if (fq_nmod_poly_degree(P, ctx) < 1) return 0;
    fq_nmod_poly_t lin;
    fq_nmod_poly_init(lin, ctx);
    if (fq_nmod_poly_degree(P, ctx) == 1) fq_nmod_poly_make_monic(lin, P, ctx);
    else fq_nmod_poly_factor_split_single(lin, P, ctx);
    int ok = fq_nmod_poly_degree(lin, ctx) == 1;
    if (ok) {
        fq_nmod_poly_get_coeff(r, lin, 0, ctx);   /* lin = Z + c0 monic */
        fq_nmod_neg(r, r, ctx);
    }
    fq_nmod_poly_clear(lin, ctx);
    return ok;
}

/* GF(q) -> GF(q^l), l = deg psi: a fresh field of degree deg * l over GF(p);
 * theta's image is a root there of K's modulus, xi a root of psi mapped by it
 * (psi irreducible of degree l over GF(q) splits in GF(q^l), with distinct
 * roots since finite fields are perfect). */
static AcNF* fq_extend(AcNF* K, const gr_poly_t psi, gr_ptr* theta_img, gr_ptr* xi_img) {
    slong l = psi->length - 1;
    fq_nmod_ctx_t tmp;
    mth_fq_nmod_ctx_init_ui(tmp, K->p, K->deg * l, "t");
    AcNF* E = ac_nf_new_fq(K->p, fq_nmod_ctx_modulus(tmp));
    fq_nmod_ctx_clear(tmp);
    const fq_nmod_ctx_struct* ectx = E->fq;
    *theta_img = ac_nf_elem_new(E);
    *xi_img = ac_nf_elem_new(E);
    fq_nmod_poly_t P;
    fq_nmod_poly_init(P, ectx);
    fq_nmod_t c;
    fq_nmod_init(c, ectx);
    int ok = 1;
    if (K->deg == 1) {
        ok = gr_set_ui(*theta_img, nmod_neg(nmod_poly_get_coeff_ui(K->mp, 0), K->mp->mod),
                       E->K) == GR_SUCCESS;
    } else {
        for (slong i = 0; i <= nmod_poly_degree(K->mp); i++) {
            fq_nmod_set_ui(c, nmod_poly_get_coeff_ui(K->mp, i), ectx);
            fq_nmod_poly_set_coeff(P, i, c, ectx);
        }
        ok = fq_one_root((fq_nmod_struct*)*theta_img, P, ectx);
    }
    if (ok) {
        fq_nmod_poly_zero(P, ectx);
        for (slong i = 0; ok && i < psi->length; i++) {
            ok = ac_nf_map(c, E, mth_gr_poly_coeff_srcptr(psi, i, K->K), K, *theta_img) == GR_SUCCESS;
            fq_nmod_poly_set_coeff(P, i, c, ectx);
        }
        ok = ok && fq_one_root((fq_nmod_struct*)*xi_img, P, ectx);
    }
    fq_nmod_clear(c, ectx);
    fq_nmod_poly_clear(P, ectx);
    if (!ok) {
        ac_nf_elem_free(*theta_img, E);
        ac_nf_elem_free(*xi_img, E);
        *theta_img = *xi_img = NULL;
        ac_nf_free(E);
        return NULL;
    }
    return E;
}

/* theta's image in E = K(xi) = Q(eta), eta = xi + s theta, by linear algebra
 * over Q instead of a gcd over E (whose Euclidean remainders invert large nf
 * elements: the dominant cost of deep Puiseux towers, e.g. ~60 s for one
 * integral basis).  E has the Q-basis theta^a xi^b (a < deg K, b < deg psi);
 * the coordinates of eta^0 .. eta^(D-1) (D = [E:Q]) in it form an invertible
 * D x D rational matrix A (eta is primitive), and theta = Sum c_i eta^i with
 * A^T c = coords(theta).  Arithmetic is in K[xi]/(psi) with K-coefficients:
 * D multiplications by eta, one rational solve.  0 when A is singular (not
 * expected; the caller falls back to the gcd). */
static int theta_by_linear_algebra(AcNF* K, AcNF* E, const gr_poly_t psi, slong shift,
                                   gr_srcptr eta, gr_ptr theta_img) {
    (void)eta;
    slong d = K->deg, l = psi->length - 1, D = d * l;
    if (D != E->deg || l < 1) return 0;
    gr_ctx_struct* R = K->K;
    int st = GR_SUCCESS;
    /* cur = eta^i as l coefficients over K (in xi); psi monic */
    gr_ptr cur = gr_heap_init_vec(l + 1, R), nxt = gr_heap_init_vec(l + 1, R);
    gr_ptr th = ac_nf_elem_new(K), sth = ac_nf_elem_new(K), tmp = ac_nf_elem_new(K);
    slong sz = R->sizeof_elem;
#define CUR(b) ((gr_ptr)((char*)cur + (b) * sz))
#define NXT(b) ((gr_ptr)((char*)nxt + (b) * sz))
    st |= ac_nf_gen(th, K);
    st |= gr_mul_si(sth, th, shift, R);
    for (slong b = 0; b <= l; b++) st |= gr_zero(CUR(b), R);
    st |= gr_one(CUR(0), R);
    fmpq_mat_t A, X, rhs;
    fmpq_mat_init(A, D, D);
    fmpq_mat_init(X, D, 1);
    fmpq_mat_init(rhs, D, 1);
    fmpq_poly_t c;
    fmpq_poly_init(c);
    for (slong i = 0; i < D && st == GR_SUCCESS; i++) {
        /* column i of A^T = coordinates of eta^i */
        for (slong b = 0; b < l; b++) {
            ac_nf_get_fmpq_poly(c, CUR(b), K);
            for (slong a = 0; a < d; a++)
                fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(A, b * d + a, i), c, a);
        }
        if (i == D - 1) break;
        /* nxt = cur * (xi + s theta) mod psi */
        for (slong b = 0; b <= l; b++) st |= gr_zero(NXT(b), R);
        for (slong b = 0; b < l; b++) {
            st |= gr_add(NXT(b + 1), NXT(b + 1), CUR(b), R);          /* * xi        */
            st |= gr_mul(tmp, CUR(b), sth, R);
            st |= gr_add(NXT(b), NXT(b), tmp, R);                      /* * s theta   */
        }
        /* reduce xi^l = -sum psi_b xi^b */
        for (slong b = 0; b < l; b++) {
            st |= gr_mul(tmp, NXT(l), mth_gr_poly_coeff_srcptr(psi, b, R), R);
            st |= gr_sub(NXT(b), NXT(b), tmp, R);
        }
        st |= gr_zero(NXT(l), R);
        gr_ptr sw = cur; cur = nxt; nxt = sw;
    }
#undef CUR
#undef NXT
    /* coords(theta): xi^0 theta^1 */
    fmpq_one(fmpq_mat_entry(rhs, d >= 2 ? 1 : 0, 0));
    int ok = st == GR_SUCCESS && fmpq_mat_solve(X, A, rhs);
    if (ok) {
        fmpq_poly_zero(c);
        for (slong i = 0; i < D; i++) fmpq_poly_set_coeff_fmpq(c, i, fmpq_mat_entry(X, i, 0));
        ok = ac_nf_set_fmpq_poly(theta_img, c, E) == GR_SUCCESS;
    }
    fmpq_poly_clear(c);
    fmpq_mat_clear(A);
    fmpq_mat_clear(X);
    fmpq_mat_clear(rhs);
    gr_heap_clear_vec(cur, l + 1, R);
    gr_heap_clear_vec(nxt, l + 1, R);
    ac_nf_elem_free(th, K);
    ac_nf_elem_free(sth, K);
    ac_nf_elem_free(tmp, K);
    return ok;
}

AcNF* ac_nf_extend(const AcNF* Kc, const gr_poly_t psi, const fmpz_poly_t norm,
                   slong shift, gr_ptr* theta_img, gr_ptr* xi_img) {
    AcNF* K = (AcNF*)Kc;
    if (K->kind == AC_NF_KIND_FQ) return fq_extend(K, psi, theta_img, xi_img);
    fmpq_poly_t mn;
    fmpq_poly_init(mn);
    fmpq_poly_set_fmpz_poly(mn, norm);
    AcNF* E = ac_nf_new(mn);
    fmpq_poly_clear(mn);
    *theta_img = ac_nf_elem_new(E);
    *xi_img = ac_nf_elem_new(E);
    int st = GR_SUCCESS;
    gr_ptr eta = ac_nf_elem_new(E);
    st |= gr_gen(eta, E->K);
    if (K->deg == 1) {
        /* theta is rational (the root of the linear m); shift == 0. */
        gr_ptr th = ac_nf_elem_new(K);
        st |= ac_nf_gen(th, K);
        fmpq_poly_t p;
        fmpq_poly_init(p);
        ac_nf_get_fmpq_poly(p, th, K);
        fmpq_t q;
        fmpq_init(q);
        fmpq_poly_get_coeff_fmpq(q, p, 0);
        st |= gr_set_fmpq(*theta_img, q, E->K);
        fmpq_clear(q);
        fmpq_poly_clear(p);
        ac_nf_elem_free(th, K);
        st |= gr_set(*xi_img, eta, E->K);
        st |= gr_submul_si(*xi_img, *theta_img, shift, E->K);
    } else if (theta_by_linear_algebra(K, E, psi, shift, eta, *theta_img)) {
        st |= gr_set(*xi_img, eta, E->K);
        st |= gr_submul_si(*xi_img, *theta_img, shift, E->K);
    } else {
        /* fallback: G(t) = sum_k psi_k(t) (eta - s t)^k in E[t]; gcd with m(t) is t - theta. */
        gr_poly_t G, L, P, ck, Mt, g;
        gr_poly_init(G, E->K);
        gr_poly_init(L, E->K);
        gr_poly_init(P, E->K);
        gr_poly_init(ck, E->K);
        gr_poly_init(Mt, E->K);
        gr_poly_init(g, E->K);
        /* L = eta - s t */
        st |= gr_poly_set_scalar(L, eta, E->K);
        gr_ptr ms = ac_nf_elem_new(E);
        st |= gr_set_si(ms, -shift, E->K);
        st |= gr_poly_set_coeff_scalar(L, 1, ms, E->K);
        fmpq_poly_t c;
        fmpq_poly_init(c);
        fmpq_t q;
        fmpq_init(q);
        gr_ptr cq = ac_nf_elem_new(E);
        st |= gr_poly_zero(G, E->K);
        for (slong k = psi->length - 1; k >= 0; k--) {
            st |= gr_poly_mul(G, G, L, E->K);
            ac_nf_get_fmpq_poly(c, mth_gr_poly_coeff_srcptr(psi, k, K->K), K);
            st |= gr_poly_zero(ck, E->K);
            for (slong i = 0; i <= fmpq_poly_degree(c); i++) {
                fmpq_poly_get_coeff_fmpq(q, c, i);
                st |= gr_set_fmpq(cq, q, E->K);
                st |= gr_poly_set_coeff_scalar(ck, i, cq, E->K);
            }
            st |= gr_poly_add(G, G, ck, E->K);
        }
        st |= gr_poly_zero(Mt, E->K);
        for (slong i = 0; i <= fmpq_poly_degree(K->m); i++) {
            fmpq_poly_get_coeff_fmpq(q, K->m, i);
            st |= gr_set_fmpq(cq, q, E->K);
            st |= gr_poly_set_coeff_scalar(Mt, i, cq, E->K);
        }
        st |= gr_poly_gcd(g, Mt, G, E->K);
        if (st == GR_SUCCESS && g->length == 2) {
            /* t - theta: theta = -g0/g1 */
            st |= gr_div(*theta_img, mth_gr_poly_coeff_srcptr(g, 0, E->K),
                         mth_gr_poly_coeff_srcptr(g, 1, E->K), E->K);
            st |= gr_neg(*theta_img, *theta_img, E->K);
            st |= gr_set(*xi_img, eta, E->K);
            st |= gr_submul_si(*xi_img, *theta_img, shift, E->K);
        } else {
            st |= GR_UNABLE;
        }
        ac_nf_elem_free(cq, E);
        ac_nf_elem_free(ms, E);
        fmpq_clear(q);
        fmpq_poly_clear(c);
        gr_poly_clear(G, E->K);
        gr_poly_clear(L, E->K);
        gr_poly_clear(P, E->K);
        gr_poly_clear(ck, E->K);
        gr_poly_clear(Mt, E->K);
        gr_poly_clear(g, E->K);
    }
    ac_nf_elem_free(eta, E);
    if (st != GR_SUCCESS) {
        ac_nf_elem_free(*theta_img, E);
        ac_nf_elem_free(*xi_img, E);
        *theta_img = *xi_img = NULL;
        ac_nf_free(E);
        return NULL;
    }
    return E;
}

#endif /* USE_FLINT */
