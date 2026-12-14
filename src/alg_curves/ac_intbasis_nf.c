/*
 * ac_intbasis_nf.c
 * ----------------
 * IntegralBasis over a number field K = Q(theta): a basis of the integral
 * closure of K[x] in K(x)[y]/(f) for f with coefficients in K (Trager plan,
 * P2b).  Two entry points:
 *
 *   IntegralBasis[f, {x, y}, Extension -> a]      (user level; every algebraic
 *       number in f is written in Q(a) by ToNumberField, a's minimal
 *       polynomial is the modulus, and the result is written back in a);
 *   AlgebraicCurves`IntegralBasisData[F, {x, y}, {t, mu}]   (internal, for
 *       Trager's general-curve engine over a base field Q(t)/(mu): F a
 *       polynomial in x, y, t; the {N_d, D_d} pairs come back as polynomials
 *       in x, y, t reduced mod mu, D_d monic over K).
 *
 * ALGORITHM.  The van Hoeij loop of ac_intbasis.c with every Q replaced by K:
 *   - the curve's coefficients c_j(x) in K[x] (gr_poly over the nf context);
 *     monic model w = a y, a = lc_y f, g_j = c_j a^(n-1-j);
 *   - disc_w(g) over K[x] -- the resultant over Q[x, t] reduced mod mu (a
 *     resultant is a polynomial in the coefficients) -- factored over K by
 *     Trager's norm method (ac_nf_factor), whose norm/shift data build each
 *     prime's residue field K0 = K[x]/(P) directly (ac_nf_extend);
 *   - the branches over P: f(alpha, y) factored over K0, a chart per root
 *     class built from the K-coefficients mapped into the branch field
 *     (ac_loc_from_gpoly_shift), Duval's expansion (ac_branches_from_loc) with
 *     the image of theta carried along -- enumerated ONCE per prime at the
 *     per-branch precision e k + 1 and replayed from a cache;
 *   - numerators N_d = Sum_j A_dj(x) w^j with A_dj in K[x], evaluated on a
 *     branch by binomial substitution x = alpha + gamma T^e and Horner in W;
 *   - the unknowns c_i(x) in K[x], deg c_i < deg P, written on the Q-basis
 *     theta^k x^t: the integrality conditions over the branch field E are
 *     rational equations (acq_add_field_equation).  Conditions at one branch
 *     of a K-conjugacy class imply those at the others (the unknowns lie in K,
 *     which the conjugations fix).
 *
 * CERTIFICATE.  deg disc = 2 sum deg D_d + finite ramification (Dedekind, over
 * K), the ramification from the cached classes: a class with branch field E
 * stands for [E : K] geometric places of index e, census sum [E : K] e =
 * n deg_K P; a prime with v_P(disc) = 1 contributes deg_K P.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "ac_linalg.h"
#include "alg_curves.h"

#include "sym_names.h"
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpq_mpoly.h>
#include <flint/fmpq_mat.h>

#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "flint_bridge_internal.h"
#include "ac_etale.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

typedef struct {
    AcNF*             K;
    slong             n;        /* deg_w g                                   */
    gr_poly_struct*   g;        /* g_0..g_n over K (g_n = 1)                  */
    gr_poly_struct**  N;        /* N[d][j], j <= d: numerator of b_d          */
    gr_poly_struct*   D;        /* denominators over K, monic                 */
} NBasis;

/* ---- K-element <-> expressions ------------------------------------------- */

static Expr* kelem_expr(gr_srcptr a, AcNF* K, const Expr* t) {
    fmpq_poly_t p;
    fmpq_poly_init(p);
    ac_nf_get_fmpq_poly(p, a, K);
    slong d = fmpq_poly_degree(p);
    Expr** terms = mth_xmalloc((size_t)(d + 2) * sizeof(Expr*));
    slong m = 0;
    fmpq_t q;
    fmpq_init(q);
    for (slong k = 0; k <= d; k++) {
        fmpq_poly_get_coeff_fmpq(q, p, k);
        if (fmpq_is_zero(q)) continue;
        terms[m++] = ac_fn(SYM_Times, 2, ac_fmpq_to_expr(q),
                           ac_fn(SYM_Power, 2, expr_copy((Expr*)t), expr_new_integer((int64_t)k)));
    }
    fmpq_clear(q);
    fmpq_poly_clear(p);
    Expr* r = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)m);
    free(terms);
    return r;
}

static Expr* kpoly_expr(const gr_poly_t a, AcNF* K, const Expr* x, const Expr* t) {
    Expr** terms = mth_xmalloc((size_t)(a->length + 1) * sizeof(Expr*));
    slong m = 0;
    for (slong i = 0; i < a->length; i++) {
        gr_srcptr c = mth_gr_poly_coeff_srcptr(a, i, K->K);
        if (gr_is_zero(c, K->K) == T_TRUE) continue;
        terms[m++] = ac_fn(SYM_Times, 2, kelem_expr(c, K, t),
                           ac_fn(SYM_Power, 2, expr_copy((Expr*)x), expr_new_integer((int64_t)i)));
    }
    Expr* r = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)m);
    free(terms);
    return r;
}

/* ---- branches over a prime of K[x] ---------------------------------------- */

/* The fibre of the K-curve g over the K-conjugacy class of roots alpha of the
 * monic irreducible P (over K, with its Trager data norm/shift): K0 = K[x]/(P)
 * built directly from the norm data, g's coefficients mapped into K0, then
 * ac_fibre_split -- singular classes to `cache` (carry {alpha, y0, theta}),
 * the simple roots as one etale algebra to `et` (extra = theta). */
static int nf_fibre_split(const NBasis* B, const gr_poly_t P, const fmpz_poly_t norm, slong shift,
                          slong kprec, AcBranchCache* cache, AcEtaleList* et) {
    AcNF* K = B->K;
    AcNF* K0 = K;
    gr_ptr th0 = NULL, alpha = NULL;
    int st = GR_SUCCESS;
    if (P->length == 2) {
        th0 = ac_nf_elem_new(K);
        alpha = ac_nf_elem_new(K);
        st |= ac_nf_gen(th0, K);
        st |= gr_neg(alpha, mth_gr_poly_coeff_srcptr(P, 0, K->K), K->K);
    } else {
        K0 = ac_nf_extend(K, P, norm, shift, &th0, &alpha);
        if (!K0) return 0;
    }
    gr_poly_struct* c0 = flint_malloc((size_t)(B->n + 1) * sizeof(gr_poly_struct));
    AcNFMap M;
    st |= ac_nf_map_init(&M, K0, K, th0);
    gr_ptr m = ac_nf_elem_new(K0);
    for (slong j = 0; j <= B->n; j++) {
        gr_poly_init(c0 + j, K0->K);
        for (slong i = 0; i < B->g[j].length; i++) {
            st |= ac_nf_map_apply(m, &M, mth_gr_poly_coeff_srcptr(B->g + j, i, K->K));
            st |= gr_poly_set_coeff_scalar(c0 + j, i, m, K0->K);
        }
    }
    ac_nf_elem_free(m, K0);
    ac_nf_map_clear(&M);
    int ok = st == GR_SUCCESS && ac_fibre_split(K0, alpha, th0, c0, B->n + 1, kprec, cache, et);
    for (slong j = 0; j <= B->n; j++) gr_poly_clear(c0 + j, K0->K);
    flint_free(c0);
    ac_nf_elem_free(th0, K0);
    ac_nf_elem_free(alpha, K0);
    if (K0 != K) ac_nf_free(K0);
    return ok;
}

/* ---- one integrality step ------------------------------------------------- */

typedef struct {
    NBasis*  B;
    slong    d, dp, k;
    const gr_poly_struct* Dd;
    AcQRows  rows;
} NStep;

/* a (over K) mapped into E by theta's image th. */
static int kpoly_to(gr_poly_t out, const gr_poly_t a, const AcNFMap* M) {
    AcNF* E = M->E;
    int st = gr_poly_zero(out, E->K);
    gr_ptr m = ac_nf_elem_new(E);
    for (slong i = 0; i < a->length; i++) {
        st |= ac_nf_map_apply(m, M, mth_gr_poly_coeff_srcptr(a, i, M->K->K));
        st |= gr_poly_set_coeff_scalar(out, i, m, E->K);
    }
    ac_nf_elem_free(m, E);
    return st;
}

/* N(alpha + gamma T^e, W) mod T^n, N = Sum_j A_j(x) w^j over K. */
static int nnum_series(gr_poly_t out, gr_poly_struct* A, slong len, const AcNFMap* Mp,
                       const AcBranchData* b, const gr_poly_t W, slong n) {
    AcNF* E = b->F;
    gr_poly_struct* S = flint_malloc((size_t)(len > 0 ? len : 1) * sizeof(gr_poly_struct));
    gr_poly_t tmp;
    gr_poly_init(tmp, E->K);
    int ok = 1;
    for (slong j = 0; j < len; j++) {
        gr_poly_init(S + j, E->K);
        ok = ok && kpoly_to(tmp, A + j, Mp) == GR_SUCCESS &&
             ac_series_at_binomial(S + j, tmp, b->carry[0], b->gamma, b->e, n, E);
    }
    ok = ok && ac_series_horner(out, S, len, W, n, E);
    for (slong j = 0; j < len; j++) gr_poly_clear(S + j, E->K);
    flint_free(S);
    gr_poly_clear(tmp, E->K);
    return ok;
}

static int nstep_branch(void* ud, const AcBranchData* b) {
    NStep* S = ud;
    NBasis* B = S->B;
    AcNF* K = B->K;
    AcNF* E = b->F;
    gr_ctx_struct* R = E->K;
    if (b->inf_y || b->ncarry < 3) return 0;
    slong prec = b->e * S->k;
    if (prec > b->prec) return 0;
    int st = GR_SUCCESS;
    gr_poly_t W;
    gr_poly_init(W, R);
    st |= gr_poly_set(W, b->v, R);
    if (W->length == 0) st |= gr_poly_set_scalar(W, b->carry[1], R);
    else st |= gr_add(mth_gr_poly_coeff_ptr(W, 0, R), mth_gr_poly_coeff_ptr(W, 0, R), b->carry[1], R);
    st |= gr_poly_truncate(W, W, prec, R);
    slong dK = K->deg, dp = S->dp;
    /* theta^k (k < dK) and X^t (t < dp) */
    gr_ptr thp = gr_heap_init_vec(dK, R);
    slong sz = R->sizeof_elem;
    st |= gr_one(thp, R);
    for (slong k = 1; k < dK; k++)
        st |= gr_mul((char*)thp + k * sz, (char*)thp + (k - 1) * sz, b->carry[2], R);
    gr_poly_struct* PX = flint_malloc((size_t)(dp + 1) * sizeof(gr_poly_struct));
    gr_poly_t mono;
    gr_poly_init(mono, R);
    for (slong t = 0; t < dp; t++) {
        gr_poly_init(PX + t, R);
        st |= gr_poly_zero(mono, R);
        st |= gr_poly_set_coeff_si(mono, t, 1, R);
        if (!ac_series_at_binomial(PX + t, mono, b->carry[0], b->gamma, b->e, prec, E)) st |= GR_UNABLE;
    }
    gr_poly_clear(mono, R);
    slong nu = S->d * dp * dK;
    gr_poly_struct* col = flint_malloc((size_t)(nu + 1) * sizeof(gr_poly_struct));
    for (slong j = 0; j <= nu; j++) gr_poly_init(col + j, R);
    int ok = st == GR_SUCCESS;
    gr_poly_t M, Q, qK, qE, MX;
    gr_poly_init(M, R);
    gr_poly_init(Q, R);
    gr_poly_init(qE, R);
    gr_poly_init(MX, R);
    gr_poly_init(qK, K->K);
    AcNFMap Mp;
    st |= ac_nf_map_init(&Mp, E, K, b->carry[2]);
    for (slong i = 0; ok && i < S->d; i++) {
        st |= gr_poly_div(qK, S->Dd, B->D + i, K->K);               /* D_d / D_i */
        ok = nnum_series(M, B->N[i], i + 1, &Mp, b, W, prec) &&
             kpoly_to(qE, qK, &Mp) == GR_SUCCESS &&
             ac_series_at_binomial(Q, qE, b->carry[0], b->gamma, b->e, prec, E);
        st |= gr_poly_mullow(M, M, Q, prec, R);
        for (slong t = 0; t < dp; t++) {
            st |= gr_poly_mullow(MX, M, PX + t, prec, R);
            for (slong k = 0; k < dK; k++)
                st |= gr_poly_mul_scalar(col + (i * dp + t) * dK + k, MX, (char*)thp + k * sz, R);
        }
    }
    ok = ok && nnum_series(col + nu, B->N[S->d], S->d + 1, &Mp, b, W, prec);
    ac_nf_map_clear(&Mp);
    gr_srcptr* coef = flint_malloc((size_t)(nu + 1) * sizeof(gr_srcptr));
    gr_ptr zero = ac_nf_elem_new(E);
    st |= gr_zero(zero, R);
    for (slong s = 0; ok && s < prec; s++) {
        for (slong j = 0; j <= nu; j++)
            coef[j] = s < col[j].length ? mth_gr_poly_coeff_srcptr(col + j, s, R) : zero;
        acq_add_field_equation(&S->rows, coef, E);
    }
    ac_nf_elem_free(zero, E);
    flint_free(coef);
    for (slong j = 0; j <= nu; j++) gr_poly_clear(col + j, R);
    flint_free(col);
    for (slong t = 0; t < dp; t++) gr_poly_clear(PX + t, R);
    flint_free(PX);
    gr_heap_clear_vec(thp, dK, R);
    gr_poly_clear(M, R);
    gr_poly_clear(Q, R);
    gr_poly_clear(qE, R);
    gr_poly_clear(MX, R);
    gr_poly_clear(qK, K->K);
    gr_poly_clear(W, R);
    return ok && st == GR_SUCCESS;
}

static void acq_row_adder(void* rows, gr_srcptr* coef, AcNF* F) {
    acq_add_field_equation((AcQRows*)rows, coef, F);
}

/* The conditions at an etale part (simple roots, ordinary points): the
 * numerators and D_d / D_i mapped into its field, theta^k as the scalars. */
static int nstep_etale(NStep* S, const AcEtale* Et) {
    NBasis* B = S->B;
    AcNF* K = B->K;
    AcNF* F = Et->F;
    gr_ctx_struct* R = F->K;
    slong dK = K->deg;
    int st = GR_SUCCESS;
    AcNFMap Mp;
    st |= ac_nf_map_init(&Mp, F, K, Et->extra);
    slong sz = R->sizeof_elem;
    gr_ptr thp = gr_heap_init_vec(dK, R);
    st |= gr_one(thp, R);
    for (slong k = 1; k < dK; k++) st |= gr_mul((char*)thp + k * sz, (char*)thp + (k - 1) * sz, Et->extra, R);
    gr_poly_struct** N = flint_malloc((size_t)(S->d + 1) * sizeof(gr_poly_struct*));
    for (slong i = 0; i <= S->d; i++) {
        N[i] = flint_malloc((size_t)(i + 1) * sizeof(gr_poly_struct));
        for (slong j = 0; j <= i; j++) { gr_poly_init(N[i] + j, R); st |= kpoly_to(N[i] + j, B->N[i] + j, &Mp); }
    }
    gr_poly_struct* Q = flint_malloc((size_t)(S->d > 0 ? S->d : 1) * sizeof(gr_poly_struct));
    gr_poly_t qK;
    gr_poly_init(qK, K->K);
    for (slong i = 0; i < S->d; i++) {
        gr_poly_init(Q + i, R);
        st |= gr_poly_div(qK, S->Dd, B->D + i, K->K);
        st |= kpoly_to(Q + i, qK, &Mp);
    }
    int ok = st == GR_SUCCESS &&
             ac_etale_conditions(Et, S->d, S->dp, dK, thp, N, Q, S->k, acq_row_adder, &S->rows);
    for (slong i = 0; i <= S->d; i++) {
        for (slong j = 0; j <= i; j++) gr_poly_clear(N[i] + j, R);
        flint_free(N[i]);
    }
    flint_free(N);
    for (slong i = 0; i < S->d; i++) gr_poly_clear(Q + i, R);
    flint_free(Q);
    gr_poly_clear(qK, K->K);
    gr_heap_clear_vec(thp, dK, R);
    ac_nf_map_clear(&Mp);
    return ok;
}

/* Try to divide b_d by P once more: 1 divided, 0 not, -1 failure. */
static int ntry_divide(NBasis* B, const AcBranchCache* cache, const AcEtaleList* et,
                       slong d, const gr_poly_t P, slong k) {
    AcNF* K = B->K;
    NStep S;
    memset(&S, 0, sizeof S);
    S.B = B;
    S.d = d;
    S.dp = P->length - 1;
    S.Dd = B->D + d;
    S.k = k;
    slong dK = K->deg;
    slong nu = d * S.dp * dK;
    acq_init(&S.rows, nu + 1);
    int res = -1;
    int okb = ac_branch_cache_run(cache, nstep_branch, &S);
    for (slong i = 0; okb && i < et->num; i++) okb = nstep_etale(&S, et->e + i);
    if (okb) {
        fmpq_mat_t Nm;
        slong dim = acq_nullspace(Nm, &S.rows);
        res = 0;
        for (slong c = 0; c < dim && !res; c++) {
            const fmpq* last = fmpq_mat_entry(Nm, nu, c);
            if (fmpq_is_zero(last)) continue;
            fmpq_t sc, cf;
            fmpq_init(sc);
            fmpq_init(cf);
            fmpq_inv(sc, last);
            gr_ctx_struct* R = K->K;
            int st = GR_SUCCESS;
            gr_poly_t ci, q, prod;
            gr_poly_init(ci, R);
            gr_poly_init(q, R);
            gr_poly_init(prod, R);
            gr_ptr th = ac_nf_elem_new(K), el = ac_nf_elem_new(K), tk = ac_nf_elem_new(K);
            st |= ac_nf_gen(th, K);
            for (slong i = 0; i < d; i++) {
                /* c_i(x) = Sum_(t,k) q theta^k x^t */
                st |= gr_poly_zero(ci, R);
                for (slong t = 0; t < S.dp; t++) {
                    st |= gr_zero(el, R);
                    st |= gr_one(tk, R);
                    for (slong kk = 0; kk < dK; kk++) {
                        fmpq_mul(cf, fmpq_mat_entry(Nm, (i * S.dp + t) * dK + kk, c), sc);
                        if (!fmpq_is_zero(cf)) {
                            gr_ptr term = ac_nf_elem_new(K);
                            st |= gr_set_fmpq(term, cf, R);
                            st |= gr_mul(term, term, tk, R);
                            st |= gr_add(el, el, term, R);
                            ac_nf_elem_free(term, K);
                        }
                        st |= gr_mul(tk, tk, th, R);
                    }
                    st |= gr_poly_set_coeff_scalar(ci, t, el, R);
                }
                if (ci->length == 0) continue;
                /* N_d += c_i (D_d / D_i) N_i */
                st |= gr_poly_div(q, B->D + d, B->D + i, R);
                st |= gr_poly_mul(q, q, ci, R);
                for (slong j = 0; j <= i; j++) {
                    st |= gr_poly_mul(prod, q, B->N[i] + j, R);
                    st |= gr_poly_add(B->N[d] + j, B->N[d] + j, prod, R);
                }
            }
            st |= gr_poly_mul(B->D + d, B->D + d, P, R);
            gr_poly_clear(ci, R);
            gr_poly_clear(q, R);
            gr_poly_clear(prod, R);
            ac_nf_elem_free(th, K);
            ac_nf_elem_free(el, K);
            ac_nf_elem_free(tk, K);
            fmpq_clear(sc);
            fmpq_clear(cf);
            res = st == GR_SUCCESS ? 1 : -1;
        }
        fmpq_mat_clear(Nm);
    }
    acq_clear(&S.rows);
    return res;
}

/* v_P(a) for a nonzero polynomial a over K. */
static slong kval(const gr_poly_t a, const gr_poly_t P, AcNF* K) {
    gr_poly_t q, r, t;
    gr_poly_init(q, K->K);
    gr_poly_init(r, K->K);
    gr_poly_init(t, K->K);
    int st = gr_poly_set(t, a, K->K);
    slong v = 0;
    while (st == GR_SUCCESS && t->length > 0) {
        st |= gr_poly_divrem(q, r, t, P, K->K);
        if (r->length != 0) break;
        gr_poly_swap(t, q, K->K);
        v++;
    }
    gr_poly_clear(q, K->K);
    gr_poly_clear(r, K->K);
    gr_poly_clear(t, K->K);
    return v;
}

/* ---- the driver ------------------------------------------------------------ */

/* F in Q[x, y, t] (lex ctx, 3 vars), mu monic irreducible over Q of degree >= 1.
 * Returns the {N_d, D_d} pairs in x, y, t (NULL after a message). */
static Expr* nf_integral_basis(const fmpq_mpoly_t Fm, const fmpq_mpoly_ctx_t ctx, const fmpq_poly_t mu,
                               const Expr* x, const Expr* y, const Expr* t, const char* H) {
    slong n = fmpq_mpoly_degree_si(Fm, 1, ctx);
    if (n < 1) {
        ac_msg(H, "fail", "%s", "The curve must have positive degree in y.");
        return NULL;
    }
    AcNF* K = ac_nf_new(mu);
    gr_ctx_struct* R = K->K;
    int st = GR_SUCCESS;
    /* c_j(x) over K */
    gr_poly_struct* c = flint_malloc((size_t)(n + 1) * sizeof(gr_poly_struct));
    for (slong j = 0; j <= n; j++) gr_poly_init(c + j, R);
    {
        fmpq_t q;
        fmpq_init(q);
        ulong e[3];
        gr_ptr el = ac_nf_elem_new(K), th = ac_nf_elem_new(K), old = ac_nf_elem_new(K);
        st |= ac_nf_gen(th, K);
        for (slong i = 0; i < fmpq_mpoly_length(Fm, ctx); i++) {
            fmpq_mpoly_get_term_coeff_fmpq(q, Fm, i, ctx);
            fmpq_mpoly_get_term_exp_ui(e, Fm, i, ctx);
            st |= gr_pow_ui(el, th, e[2], R);
            gr_ptr qq = ac_nf_elem_new(K);
            st |= gr_set_fmpq(qq, q, R);
            st |= gr_mul(el, el, qq, R);
            ac_nf_elem_free(qq, K);
            st |= gr_poly_get_coeff_scalar(old, c + e[1], (slong)e[0], R);
            st |= gr_add(el, el, old, R);
            st |= gr_poly_set_coeff_scalar(c + e[1], (slong)e[0], el, R);
        }
        ac_nf_elem_free(el, K);
        ac_nf_elem_free(th, K);
        ac_nf_elem_free(old, K);
        fmpq_clear(q);
    }
    int ok = st == GR_SUCCESS && c[n].length > 0;
    NBasis B;
    memset(&B, 0, sizeof B);
    B.K = K;
    B.n = n;
    B.g = flint_malloc((size_t)(n + 1) * sizeof(gr_poly_struct));
    gr_poly_t apow;
    gr_poly_init(apow, R);
    for (slong j = 0; j <= n; j++) {
        gr_poly_init(B.g + j, R);
        if (j == n) st |= gr_poly_one(B.g + j, R);
        else {
            st |= gr_poly_pow_ui(apow, c + n, (ulong)(n - 1 - j), R);
            st |= gr_poly_mul(B.g + j, c + j, apow, R);
        }
    }
    gr_poly_clear(apow, R);
    /* disc_w g over K[x]: the resultant over Q[x, w, t], reduced mod mu */
    gr_poly_t disc;
    gr_poly_init(disc, R);
    if (ok) {
        fmpq_mpoly_t G, Gw, Rs;
        fmpq_mpoly_init(G, ctx);
        fmpq_mpoly_init(Gw, ctx);
        fmpq_mpoly_init(Rs, ctx);
        fmpq_poly_t cp;
        fmpq_poly_init(cp);
        fmpq_t q;
        fmpq_init(q);
        ulong e[3];
        for (slong j = 0; j <= n; j++)
            for (slong i = 0; i < B.g[j].length; i++) {
                ac_nf_get_fmpq_poly(cp, mth_gr_poly_coeff_srcptr(B.g + j, i, R), K);
                for (slong k = 0; k <= fmpq_poly_degree(cp); k++) {
                    fmpq_poly_get_coeff_fmpq(q, cp, k);
                    if (fmpq_is_zero(q)) continue;
                    e[0] = (ulong)i; e[1] = (ulong)j; e[2] = (ulong)k;
                    fmpq_mpoly_t mono;
                    fmpq_mpoly_init(mono, ctx);
                    fmpq_mpoly_set_coeff_fmpq_ui(mono, q, e, ctx);
                    fmpq_mpoly_add(G, G, mono, ctx);
                    fmpq_mpoly_clear(mono, ctx);
                }
            }
        fmpq_mpoly_derivative(Gw, G, 1, ctx);
        ok = fmpq_mpoly_resultant(Rs, G, Gw, 1, ctx);
        /* Rs(x, t) -> K[x] */
        if (ok) {
            gr_ptr el = ac_nf_elem_new(K), th = ac_nf_elem_new(K), old = ac_nf_elem_new(K), qq = ac_nf_elem_new(K);
            st |= ac_nf_gen(th, K);
            for (slong i = 0; i < fmpq_mpoly_length(Rs, ctx); i++) {
                fmpq_mpoly_get_term_coeff_fmpq(q, Rs, i, ctx);
                fmpq_mpoly_get_term_exp_ui(e, Rs, i, ctx);
                st |= gr_pow_ui(el, th, e[2], R);
                st |= gr_set_fmpq(qq, q, R);
                st |= gr_mul(el, el, qq, R);
                st |= gr_poly_get_coeff_scalar(old, disc, (slong)e[0], R);
                st |= gr_add(el, el, old, R);
                st |= gr_poly_set_coeff_scalar(disc, (slong)e[0], el, R);
            }
            ac_nf_elem_free(el, K); ac_nf_elem_free(th, K); ac_nf_elem_free(old, K); ac_nf_elem_free(qq, K);
        }
        fmpq_clear(q);
        fmpq_poly_clear(cp);
        fmpq_mpoly_clear(G, ctx);
        fmpq_mpoly_clear(Gw, ctx);
        fmpq_mpoly_clear(Rs, ctx);
        if (ok && disc->length == 0) {
            ac_msg(H, "sqfree", "%s", "The curve is not squarefree in y over the number field.");
            ok = 0;
        }
    }
    B.N = flint_malloc((size_t)n * sizeof(gr_poly_struct*));
    B.D = flint_malloc((size_t)n * sizeof(gr_poly_struct));
    for (slong d = 0; d < n; d++) {
        B.N[d] = flint_malloc((size_t)(d + 1) * sizeof(gr_poly_struct));
        for (slong j = 0; j <= d; j++) gr_poly_init(B.N[d] + j, R);
        st |= gr_poly_one(B.N[d] + d, R);
        gr_poly_init(B.D + d, R);
        st |= gr_poly_one(B.D + d, R);
    }
    AcNFFactor fac;
    memset(&fac, 0, sizeof fac);
    if (ok && disc->length > 1) ok = ac_nf_factor(&fac, disc, K);
    AcBranchCache* caches = flint_calloc((size_t)(fac.num > 0 ? fac.num : 1), sizeof(AcBranchCache));
    slong* cprec = flint_calloc((size_t)(fac.num > 0 ? fac.num : 1), sizeof(slong));
    AcEtaleList* etales = flint_calloc((size_t)(fac.num > 0 ? fac.num : 1), sizeof(AcEtaleList));
    int timed_out = 0, reported = !ok;
    for (slong d = 1; ok && d < n; d++) {
        /* b_d = w b_(d-1) */
        for (slong j = 0; j < d; j++) st |= gr_poly_set(B.N[d] + j + 1, B.N[d - 1] + j, R);
        st |= gr_poly_zero(B.N[d] + 0, R);
        st |= gr_poly_set(B.D + d, B.D + d - 1, R);
        for (slong i = 0; ok && i < fac.num; i++) {
            if (fac.mult[i] < 2) continue;
            slong vmax = fac.mult[i] / 2;
            for (slong guard = 0; guard <= vmax; guard++) {
                if (tc_deadline_passed()) { tc_note_deadline(); timed_out = 1; ok = 0; break; }
                slong kk = kval(B.D + d, fac.fac + i, K) + 1;
                if (cprec[i] < kk) {
                    slong want = vmax <= 1 ? vmax + 1
                               : FLINT_MIN(FLINT_MAX(kk, 2 * cprec[i]), vmax + 1);
                    if (want < kk) want = kk;
                    if (cprec[i]) { ac_branch_cache_clear(caches + i); ac_etale_list_clear(etales + i); }
                    cprec[i] = want;
                    if (!nf_fibre_split(&B, fac.fac + i, fac.norm + i, fac.shift[i], want,
                                        caches + i, etales + i)) { ok = 0; break; }
                }
                int rr = ntry_divide(&B, caches + i, etales + i, d, fac.fac + i, kk);
                if (rr < 0) { ok = 0; break; }
                if (rr == 0) break;
            }
        }
    }
    /* certificate */
    slong sumdeg = 0, ram = 0;
    for (slong d = 0; d < n; d++) sumdeg += B.D[d].length - 1;
    for (slong i = 0; ok && i < fac.num; i++) {
        slong dp = fac.fac[i].length - 1;
        if (fac.mult[i] == 1) { ram += dp; continue; }
        if (!cprec[i]) {
            cprec[i] = 1;
            if (!nf_fibre_split(&B, fac.fac + i, fac.norm + i, fac.shift[i], 1,
                                caches + i, etales + i)) { ok = 0; break; }
        }
        slong fe = 0;
        for (slong j = 0; j < etales[i].num; j++)       /* simple roots: e = 1 */
            fe += etales[i].e[j].m * (etales[i].e[j].F->deg / K->deg);
        for (slong j = 0; j < caches[i].num; j++) {
            slong rel = caches[i].b[j].F->deg / K->deg;           /* [E : K] */
            ram += rel * (caches[i].b[j].e - 1);
            fe += rel * caches[i].b[j].e;
        }
        if (fe != n * dp) {
            ac_msg(H, "intern", "Internal inconsistency: the places over a prime account for degree %ld, not %ld.",
                   (long)fe, (long)(n * dp));
            ok = 0;
            reported = 1;
        }
    }
    if (ok && (disc->length - 1) - 2 * sumdeg != ram) {
        ac_msg(H, "intern", "Internal inconsistency over the number field: index degree %ld, discriminant degree %ld, finite ramification %ld.",
               (long)sumdeg, (long)(disc->length - 1), (long)ram);
        ok = 0;
        reported = 1;
    }
    if (!ok && !timed_out && !reported)
        ac_msg(H, "fail", "%s", "The integral basis computation failed.");
    Expr* out = NULL;
    if (ok && st == GR_SUCCESS) {
        /* w -> a y; then reduced mod mu(t) */
        Expr* ae = kpoly_expr(c + n, K, x, t);
        Expr* mue = NULL;
        {
            fmpq_t q;
            fmpq_init(q);
            Expr** tm = mth_xmalloc((size_t)(fmpq_poly_degree(mu) + 1) * sizeof(Expr*));
            for (slong k = 0; k <= fmpq_poly_degree(mu); k++) {
                fmpq_poly_get_coeff_fmpq(q, mu, k);
                tm[k] = ac_fn(SYM_Times, 2, ac_fmpq_to_expr(q),
                              ac_fn(SYM_Power, 2, expr_copy((Expr*)t), expr_new_integer((int64_t)k)));
            }
            mue = ac_eval(expr_new_function(expr_new_symbol(SYM_Plus), tm, (size_t)(fmpq_poly_degree(mu) + 1)));
            free(tm);
            fmpq_clear(q);
        }
        Expr** items = mth_xmalloc((size_t)n * sizeof(Expr*));
        for (slong d = 0; d < n; d++) {
            Expr** terms = mth_xmalloc((size_t)(d + 1) * sizeof(Expr*));
            for (slong j = 0; j <= d; j++)
                terms[j] = ac_fn(SYM_Times, 2, kpoly_expr(B.N[d] + j, K, x, t),
                                 ac_fn(SYM_Power, 2, ac_fn(SYM_Times, 2, expr_copy(ae), expr_copy((Expr*)y)),
                                       expr_new_integer((int64_t)j)));
            Expr* num = ac_eval(ac_fn(SYM_PolynomialRemainder, 3,
                ac_fn(SYM_Expand, 1, expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)(d + 1))),
                expr_copy(mue), expr_copy((Expr*)t)));
            free(terms);
            Expr* den = ac_eval(ac_fn(SYM_Expand, 1, kpoly_expr(B.D + d, K, x, t)));
            items[d] = ac_fn(SYM_List, 2, ac_eval(ac_fn(SYM_Expand, 1, num)), den);
        }
        out = ac_list(items, (size_t)n);
        free(items);
        expr_free(ae);
        expr_free(mue);
    }
    for (slong i = 0; i < fac.num; i++) if (cprec[i]) { ac_branch_cache_clear(caches + i); ac_etale_list_clear(etales + i); }
    flint_free(caches);
    flint_free(cprec);
    flint_free(etales);
    if (fac.num) ac_nf_factor_clear(&fac);
    gr_poly_clear(disc, R);
    for (slong d = 0; d < n; d++) {
        for (slong j = 0; j <= d; j++) gr_poly_clear(B.N[d] + j, R);
        flint_free(B.N[d]);
        gr_poly_clear(B.D + d, R);
    }
    flint_free(B.N);
    flint_free(B.D);
    for (slong j = 0; j <= n; j++) {
        gr_poly_clear(B.g + j, R);
        gr_poly_clear(c + j, R);
    }
    flint_free(B.g);
    flint_free(c);
    ac_nf_free(K);
    return out;
}

/* Expr F (polynomial in x, y, t with rational coefficients) -> fmpq_mpoly. */
static int expr_to_mpoly3(fmpq_mpoly_t out, const Expr* F, const Expr* x, const Expr* y, const Expr* t,
                          const fmpq_mpoly_ctx_struct* ctx) {
    VarSet vs;
    char* names[3] = { (char*)x->data.symbol.name, (char*)y->data.symbol.name, (char*)t->data.symbol.name };
    vs.names = names;
    vs.count = 3;
    vs.cap = 3;
    return fb_to_mpoly(F, out, ctx, &vs);
}

/* mu: a univariate polynomial expression in t with rational coefficients. */
static int expr_to_mu(fmpq_poly_t mu, const Expr* e, const Expr* t) {
    const fmpq_mpoly_ctx_struct* ctx = fb_ctx_lex(1);
    fmpq_mpoly_t m;
    fmpq_mpoly_init(m, ctx);
    VarSet vs;
    char* names[1] = { (char*)t->data.symbol.name };
    vs.names = names;
    vs.count = 1;
    vs.cap = 1;
    int ok = fb_to_mpoly(e, m, ctx, &vs);
    if (ok) {
        fmpq_poly_zero(mu);
        fmpq_t q;
        fmpq_init(q);
        ulong ex[1];
        for (slong i = 0; i < fmpq_mpoly_length(m, ctx); i++) {
            fmpq_mpoly_get_term_coeff_fmpq(q, m, i, ctx);
            fmpq_mpoly_get_term_exp_ui(ex, m, i, ctx);
            fmpq_poly_set_coeff_fmpq(mu, (slong)ex[0], q);
        }
        fmpq_clear(q);
        if (fmpq_poly_degree(mu) < 1) ok = 0;
        else fmpq_poly_make_monic(mu, mu);
    }
    fmpq_mpoly_clear(m, ctx);
    return ok;
}

static int is_sym(const Expr* e) { return e && e->type == EXPR_SYMBOL; }

/* AlgebraicCurves`IntegralBasisData[F, {x, y}, {t, mu}] */
static Expr* builtin_ib_data_nf(Expr* res) {
    const char* H = "AlgebraicCurves`IntegralBasisData";
    if (res->data.function.arg_count != 3) return NULL;
    const Expr* F = res->data.function.args[0];
    const Expr* v = res->data.function.args[1];
    const Expr* tm = res->data.function.args[2];
    if (!ac_is_head(v, SYM_List) || v->data.function.arg_count != 2 ||
        !is_sym(v->data.function.args[0]) || !is_sym(v->data.function.args[1]) ||
        !ac_is_head(tm, SYM_List) || tm->data.function.arg_count != 2 || !is_sym(tm->data.function.args[0]))
        return NULL;
    const Expr* x = v->data.function.args[0];
    const Expr* y = v->data.function.args[1];
    const Expr* t = tm->data.function.args[0];
    fmpq_poly_t mu;
    fmpq_poly_init(mu);
    const fmpq_mpoly_ctx_struct* ctx = fb_ctx_lex(3);
    fmpq_mpoly_t Fm;
    fmpq_mpoly_init(Fm, ctx);
    Expr* out = NULL;
    if (!expr_to_mu(mu, tm->data.function.args[1], t)) {
        ac_msg(H, "extn", "%s", "The modulus must be a polynomial of positive degree in t with rational coefficients.");
    } else if (!expr_to_mpoly3(Fm, F, x, y, t, ctx)) {
        ac_msg(H, "extn", "%s", "The curve must be a polynomial in x, y and t with rational coefficients.");
    } else {
        /* reduce mod mu(t) */
        fmpq_mpoly_t M, Q, Rr;
        fmpq_mpoly_init(M, ctx);
        fmpq_mpoly_init(Q, ctx);
        fmpq_mpoly_init(Rr, ctx);
        fmpq_t q;
        fmpq_init(q);
        ulong e[3] = {0, 0, 0};
        for (slong k = 0; k <= fmpq_poly_degree(mu); k++) {
            fmpq_poly_get_coeff_fmpq(q, mu, k);
            if (fmpq_is_zero(q)) continue;
            e[2] = (ulong)k;
            fmpq_mpoly_t mono;
            fmpq_mpoly_init(mono, ctx);
            fmpq_mpoly_set_coeff_fmpq_ui(mono, q, e, ctx);
            fmpq_mpoly_add(M, M, mono, ctx);
            fmpq_mpoly_clear(mono, ctx);
        }
        fmpq_mpoly_divrem(Q, Rr, Fm, M, ctx);
        out = nf_integral_basis(Rr, ctx, mu, x, y, t, H);
        fmpq_clear(q);
        fmpq_mpoly_clear(M, ctx);
        fmpq_mpoly_clear(Q, ctx);
        fmpq_mpoly_clear(Rr, ctx);
    }
    fmpq_mpoly_clear(Fm, ctx);
    fmpq_poly_clear(mu);
    return out;
}

/* Collect the maximal algebraic-number subexpressions of e (numeric, not
 * rational): Power[q, r], Root, AlgebraicNumber, Complex, Sqrt (a Power). */
static void collect_alg(const Expr* e, Expr*** out, size_t* n, size_t* cap) {
    if (!e) return;
    int atom = 0;
    if (e->type == EXPR_FUNCTION) {
        if ((ac_is_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
             (e->data.function.args[0]->type == EXPR_INTEGER || ac_is_head(e->data.function.args[0], SYM_Rational)) &&
             ac_is_head(e->data.function.args[1], SYM_Rational)) ||
            ac_is_head(e, SYM_Root) || ac_is_head(e, SYM_AlgebraicNumber) || ac_is_head(e, SYM_Complex))
            atom = 1;
    }
    if (atom) {
        for (size_t i = 0; i < *n; i++) if (expr_eq((*out)[i], e)) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *out = mth_xrealloc(*out, *cap * sizeof(Expr*)); }
        (*out)[(*n)++] = (Expr*)e;
        return;
    }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_alg(e->data.function.args[i], out, n, cap);
}

Expr* ac_intbasis_extension(Expr* res, const char* H) {
    size_t n = res->data.function.arg_count;
    if (n != 3) return NULL;
    const Expr* f = res->data.function.args[0];
    const Expr* v = res->data.function.args[1];
    const Expr* o = res->data.function.args[2];
    if (!ac_is_head(v, SYM_List) || v->data.function.arg_count != 2 ||
        !is_sym(v->data.function.args[0]) || !is_sym(v->data.function.args[1])) {
        ac_msg(H, "extn", "%s", "With Extension -> a the curve must be given as f, {x, y}.");
        return NULL;
    }
    const Expr* a = o->data.function.args[1];
    Expr* t = expr_new_symbol("AlgebraicCurves`Private`theta");
    Expr* mu = ac_eval(ac_fn(SYM_MinimalPolynomial, 2, expr_copy((Expr*)a), expr_copy(t)));
    Expr** atoms = NULL;
    size_t na = 0, cap = 0;
    collect_alg(f, &atoms, &na, &cap);
    Expr** rules = mth_xmalloc((na + 1) * sizeof(Expr*));
    int ok = 1;
    for (size_t i = 0; ok && i < na; i++) {
        Expr* r = ac_eval(ac_fn(SYM_ToNumberField, 2, expr_copy(atoms[i]), expr_copy((Expr*)a)));
        if (!ac_is_head(r, SYM_AlgebraicNumber) || r->data.function.arg_count != 2 ||
            !ac_is_head(r->data.function.args[1], SYM_List)) {
            char* s = ac_str(atoms[i]);
            char* sa = ac_str(a);
            ac_msg(H, "extn", "The coefficient %s does not lie in the field Q(%s).", s, sa);
            free(s);
            free(sa);
            ok = 0;
        } else {
            const Expr* cl = r->data.function.args[1];
            size_t m = cl->data.function.arg_count;
            Expr** tm = mth_xmalloc((m + 1) * sizeof(Expr*));
            for (size_t k = 0; k < m; k++)
                tm[k] = ac_fn(SYM_Times, 2, expr_copy(cl->data.function.args[k]),
                              ac_fn(SYM_Power, 2, expr_copy(t), expr_new_integer((int64_t)k)));
            rules[i] = ac_rule(expr_copy(atoms[i]), expr_new_function(expr_new_symbol(SYM_Plus), tm, m));
            free(tm);
        }
        expr_free(r);
        if (!ok) { for (size_t k = 0; k < i; k++) expr_free(rules[k]); }
    }
    Expr* out = NULL;
    if (ok) {
        Expr* fr = ac_eval(ac_fn(SYM_Expand, 1,
            ac_fn(SYM_ReplaceAll, 2, expr_copy((Expr*)f), ac_list(rules, na))));
        Expr* call = ac_fn("AlgebraicCurves`IntegralBasisData", 3, fr, expr_copy((Expr*)v),
                           ac_fn(SYM_List, 2, expr_copy(t), expr_copy(mu)));
        Expr* data = builtin_ib_data_nf(call);
        expr_free(call);
        if (data) {
            /* N_d / D_d with theta -> a */
            size_t len = data->data.function.arg_count;
            Expr** items = mth_xmalloc((len > 0 ? len : 1) * sizeof(Expr*));
            for (size_t d = 0; d < len; d++) {
                Expr* pr = data->data.function.args[d];
                Expr* b = ac_fn(SYM_Times, 2, expr_copy(pr->data.function.args[0]),
                                ac_fn(SYM_Power, 2, expr_copy(pr->data.function.args[1]), expr_new_integer(-1)));
                items[d] = ac_eval(ac_fn(SYM_Together, 1,
                    ac_fn(SYM_ReplaceAll, 2, b, ac_rule(expr_copy(t), expr_copy((Expr*)a)))));
            }
            out = ac_list(items, len);
            free(items);
            expr_free(data);
        }
    } else {
        free(rules);
        rules = NULL;
    }
    if (rules) free(rules);
    free(atoms);
    expr_free(mu);
    expr_free(t);
    return out;
}

void ac_intbasis_nf_register(void) {
    symtab_add_builtin("AlgebraicCurves`IntegralBasisData", builtin_ib_data_nf);
    symtab_get_def("AlgebraicCurves`IntegralBasisData")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AlgebraicCurves`IntegralBasisData",
        "AlgebraicCurves`IntegralBasisData[F, {x, y}, {t, mu}] is the integral basis of the curve F(x, y) = 0 over the "
        "number field Q(t)/(mu(t)) (F a polynomial in x, y, t with rational coefficients, mu irreducible over Q): "
        "pairs {N_d, D_d} with b_d = N_d/D_d, N_d a polynomial in x, y, t and D_d in x, t (monic over the field), "
        "reduced mod mu. van Hoeij's algorithm over the number field; see IntegralBasis.");
}

#else

void ac_intbasis_nf_register(void) {}
Expr* ac_intbasis_extension(Expr* res, const char* H) { (void)res; (void)H; return NULL; }

#endif /* USE_FLINT */
