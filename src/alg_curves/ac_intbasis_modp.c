/*
 * ac_intbasis_modp.c
 * ------------------
 * IntegralBasis over GF(p): a basis of the integral closure of GF(p)[x] in
 * GF(p)(x)[y]/(f mod p), for a curve f with integer coefficients and a prime
 * p > deg_y f.  This is the reduction Trager's torsion test needs (Trager 1984,
 * Ch 6): a prime is good when the reduced curve keeps its genus, and the order
 * of a divisor class in Jac(C_p)(GF(q)) bounds the order over Q.
 *
 * ALGORITHM.  The van Hoeij loop of ac_intbasis.c, run with
 *   - numerators in GF(p)[x, w] (nmod_mpoly), denominators in GF(p)[x];
 *   - the primes of disc_w(g) mod p from nmod_poly_factor;
 *   - Puiseux branches over GF(p^k) (ac_fibre_branches_mod: Duval's rational
 *     algorithm with fq_nmod residue fields, AC_NF_KIND_FQ);
 *   - integrality conditions written over GF(p): an equation over GF(p^k) on
 *     GF(p)-unknowns is k equations, one per coordinate in the power basis.
 * p > n = deg_w g keeps every ramification index e <= n prime to p, i.e. the
 * extension is tame, where Duval's algorithm and the Dedekind discriminant
 * formula hold exactly as in characteristic 0.
 *
 * MONIC MODEL.  As over Q: w = a y with a = lc_y f, g = a^(n-1) f(x, w/a),
 * computed over Z and reduced (g is monic, so disc(g mod p) = disc(g) mod p).
 * a must not vanish mod p (else the reduced curve has lower degree in y).
 *
 * CERTIFICATE.  deg disc_w(g mod p) = 2 sum deg D_i + sum over finite places
 * of (e - 1) (tame Dedekind), with the ramification counted from the branches
 * over EVERY prime factor of the discriminant: a rational class with residue
 * field GF(p^f) (the branch's field) stands for f geometric places.  The
 * branch census is itself checked: sum over classes of f * e = n deg P.
 *
 * REJECTED PRIMES (::modp, NULL): p not prime, p <= n, lc_y f = 0 mod p, or
 * f mod p not squarefree in y (disc = 0 mod p).  The reduced curve may be
 * reducible; its integral closure is then that of a product of fields, which
 * the algorithm computes all the same (Trager's good-prime test rejects such
 * primes separately, by genus).
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "ac_etale.h"
#include "alg_curves.h"

#include "sym_names.h"
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/nmod_mpoly.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>

#include "eval.h"
#include "core.h"     /* tc_deadline_passed / tc_note_deadline */
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

typedef struct {
    slong              n;        /* deg_w g                                 */
    ulong              p;
    nmod_mpoly_ctx_t   ctx;      /* (x, w) over GF(p)                       */
    nmod_mpoly_struct* N;        /* numerators                               */
    nmod_poly_struct*  D;        /* denominators                             */
} PBasis;

/* ---- GF(p) linear conditions -------------------------------------------- */

typedef struct {
    slong  ncols, nrows, alloc;
    ulong* data;                 /* nrows x ncols, row-major                 */
} PRows;

static void prows_init(PRows* R, slong ncols) {
    memset(R, 0, sizeof *R);
    R->ncols = ncols;
}

static void prows_clear(PRows* R) { flint_free(R->data); memset(R, 0, sizeof *R); }

/* sum_k coef[k] u_k = 0 over GF(p^deg), u_k in GF(p): deg rows. */
static void prows_add_field_equation(PRows* R, gr_srcptr* coef, AcNF* F) {
    slong D = F->deg;
    if (R->nrows + D > R->alloc) {
        R->alloc = FLINT_MAX(2 * R->alloc, R->nrows + D + 16);
        R->data = flint_realloc(R->data, (size_t)R->alloc * (size_t)R->ncols * sizeof(ulong));
    }
    ulong* rows = R->data + R->nrows * R->ncols;
    memset(rows, 0, (size_t)D * (size_t)R->ncols * sizeof(ulong));
    nmod_poly_t e;
    nmod_poly_init(e, F->p);
    for (slong k = 0; k < R->ncols; k++) {
        ac_nf_get_nmod_poly(e, coef[k], F);
        for (slong t = 0; t < D; t++) rows[t * R->ncols + k] = nmod_poly_get_coeff_ui(e, t);
    }
    nmod_poly_clear(e);
    /* keep the non-zero rows */
    slong w = R->nrows;
    for (slong t = 0; t < D; t++) {
        ulong* r = rows + t * R->ncols;
        int zero = 1;
        for (slong k = 0; k < R->ncols && zero; k++) zero = r[k] == 0;
        if (zero) continue;
        if (R->data + w * R->ncols != r)
            memmove(R->data + w * R->ncols, r, (size_t)R->ncols * sizeof(ulong));
        w++;
    }
    R->nrows = w;
}

/* Null space: X (ncols x ncols), the first returned-count columns a basis. */
static slong prows_nullspace(nmod_mat_t X, const PRows* R, ulong p) {
    nmod_mat_t A;
    nmod_mat_init(A, FLINT_MAX(R->nrows, 1), R->ncols, p);
    for (slong i = 0; i < R->nrows; i++)
        for (slong k = 0; k < R->ncols; k++)
            nmod_mat_entry(A, i, k) = R->data[i * R->ncols + k];
    nmod_mat_init(X, R->ncols, R->ncols, p);
    slong dim = nmod_mat_nullspace(X, A);
    nmod_mat_clear(A);
    return dim;
}

/* ---- series ---------------------------------------------------------------- */

/* P(X(T), W(T)) mod T^n for P in GF(p)[x, w]. */
static int pmpoly_series(gr_poly_t out, const nmod_mpoly_t P, const nmod_mpoly_ctx_t ctx,
                         gr_poly_struct* PX, gr_poly_struct* PW, slong n, AcNF* F) {
    gr_ctx_struct* K = F->K;
    int st = gr_poly_zero(out, K);
    gr_poly_t t;
    gr_poly_init(t, K);
    ulong e[2];
    slong nt = nmod_mpoly_length(P, ctx);
    for (slong i = 0; i < nt; i++) {
        ulong c = nmod_mpoly_get_term_coeff_ui(P, i, ctx);
        nmod_mpoly_get_term_exp_ui(e, P, i, ctx);
        st |= gr_poly_mullow(t, PX + e[0], PW + e[1], n, K);
        st |= mth_gr_poly_mul_ui(t, t, c, K);
        st |= gr_poly_add(out, out, t, K);
    }
    gr_poly_clear(t, K);
    return st == GR_SUCCESS;
}

/* q(X(T)) mod T^n, q in GF(p)[x] (Horner). */
static int pcompose(gr_poly_t out, const nmod_poly_t q, const gr_poly_t X, slong n, AcNF* F) {
    gr_ctx_struct* K = F->K;
    int st = gr_poly_zero(out, K);
    gr_ptr c = ac_nf_elem_new(F);
    for (slong i = nmod_poly_degree(q); i >= 0; i--) {
        st |= gr_poly_mullow(out, out, X, n, K);
        st |= gr_set_ui(c, nmod_poly_get_coeff_ui(q, i), K);
        st |= mth_gr_poly_add_scalar(out, out, c, K);
    }
    ac_nf_elem_free(c, F);
    return st == GR_SUCCESS;
}

/* ---- one integrality step at a prime ---------------------------------------- */

typedef struct {
    PBasis*  B;
    slong    d, dp, k;
    const nmod_poly_struct* Dd;
    PRows    rows;
} PStep;

static int pstep_branch(void* ud, const AcBranchData* b) {
    PStep* S = ud;
    PBasis* B = S->B;
    AcNF* F = b->F;
    gr_ctx_struct* K = F->K;
    if (b->inf_y) return 0;                  /* g is monic: no such branch */
    slong prec = b->e * S->k;
    if (prec > b->prec) return 0;
    int st = GR_SUCCESS;
    gr_poly_t X, W;
    gr_poly_init(X, K);
    gr_poly_init(W, K);
    st |= gr_poly_set_scalar(X, b->carry[0], K);
    st |= gr_poly_set_coeff_scalar(X, b->e, b->gamma, K);
    st |= gr_poly_set(W, b->v, K);
    if (W->length == 0) st |= gr_poly_set_scalar(W, b->carry[1], K);
    else st |= gr_add(mth_gr_poly_coeff_ptr(W, 0, K), mth_gr_poly_coeff_ptr(W, 0, K), b->carry[1], K);
    st |= gr_poly_truncate(W, W, prec, K);
    slong mx = 0, mw = 0;
    for (slong i = 0; i <= S->d; i++) {
        mx = FLINT_MAX(mx, nmod_mpoly_degree_si(B->N + i, 0, B->ctx));
        mw = FLINT_MAX(mw, nmod_mpoly_degree_si(B->N + i, 1, B->ctx));
    }
    mx += nmod_poly_degree(S->Dd) + S->dp + 1;
    gr_poly_struct* PX = flint_malloc((size_t)(mx + 1) * sizeof(gr_poly_struct));
    gr_poly_struct* PW = flint_malloc((size_t)(mw + 1) * sizeof(gr_poly_struct));
    for (slong i = 0; i <= mx; i++) {
        gr_poly_init(PX + i, K);
        if (i == 0) st |= gr_poly_one(PX, K);
        else st |= gr_poly_mullow(PX + i, PX + i - 1, X, prec, K);
    }
    for (slong i = 0; i <= mw; i++) {
        gr_poly_init(PW + i, K);
        if (i == 0) st |= gr_poly_one(PW, K);
        else st |= gr_poly_mullow(PW + i, PW + i - 1, W, prec, K);
    }
    slong nu = S->d * S->dp;
    gr_poly_struct* col = flint_malloc((size_t)(nu + 1) * sizeof(gr_poly_struct));
    for (slong j = 0; j <= nu; j++) gr_poly_init(col + j, K);
    int ok = 1;
    gr_poly_t M, Q;
    gr_poly_init(M, K);
    gr_poly_init(Q, K);
    nmod_poly_t qq;
    nmod_poly_init(qq, B->p);
    for (slong i = 0; i < S->d && ok; i++) {
        nmod_poly_div(qq, S->Dd, B->D + i);                /* D_d / D_i */
        ok = pmpoly_series(M, B->N + i, B->ctx, PX, PW, prec, F) &&
             pcompose(Q, qq, X, prec, F);
        st |= gr_poly_mullow(M, M, Q, prec, K);
        for (slong t = 0; t < S->dp; t++)
            st |= gr_poly_mullow(col + i * S->dp + t, M, PX + t, prec, K);
    }
    ok = ok && pmpoly_series(col + nu, B->N + S->d, B->ctx, PX, PW, prec, F);
    nmod_poly_clear(qq);
    gr_srcptr* coef = flint_malloc((size_t)(nu + 1) * sizeof(gr_srcptr));
    gr_ptr zero = ac_nf_elem_new(F);
    st |= gr_zero(zero, K);
    for (slong s = 0; ok && s < prec; s++) {
        for (slong j = 0; j <= nu; j++)
            coef[j] = s < col[j].length ? mth_gr_poly_coeff_srcptr(col + j, s, K) : zero;
        prows_add_field_equation(&S->rows, coef, F);
    }
    ac_nf_elem_free(zero, F);
    flint_free(coef);
    for (slong j = 0; j <= nu; j++) gr_poly_clear(col + j, K);
    flint_free(col);
    gr_poly_clear(M, K);
    gr_poly_clear(Q, K);
    for (slong i = 0; i <= mx; i++) gr_poly_clear(PX + i, K);
    for (slong i = 0; i <= mw; i++) gr_poly_clear(PW + i, K);
    flint_free(PX);
    flint_free(PW);
    gr_poly_clear(X, K);
    gr_poly_clear(W, K);
    return ok && st == GR_SUCCESS;
}

/* q(x) as an element of GF(p)[x, w]. */
static void nmod_poly_to_mpoly_x(nmod_mpoly_t r, const nmod_poly_t q, const nmod_mpoly_ctx_t ctx) {
    nmod_mpoly_zero(r, ctx);
    ulong e[2] = {0, 0};
    for (slong t = 0; t <= nmod_poly_degree(q); t++) {
        ulong c = nmod_poly_get_coeff_ui(q, t);
        if (!c) continue;
        e[0] = (ulong)t;
        nmod_mpoly_set_coeff_ui_ui(r, c, e, ctx);
    }
}

static void p_row_adder(void* rows, gr_srcptr* coef, AcNF* F) {
    prows_add_field_equation((PRows*)rows, coef, F);
}

/* The fibre over the roots of the prime P of GF(p)[x], split (ac_etale.h). */
static int p_fibre_split(const ac_bpoly_t g, const nmod_poly_t P, slong kprec,
                         AcBranchCache* cache, AcEtaleList* et) {
    AcNF* K0 = ac_nf_new_fq(P->mod.n, P);
    gr_ptr a = ac_nf_elem_new(K0);
    int st = ac_nf_gen(a, K0);
    gr_poly_struct* c = flint_malloc((size_t)g->len * sizeof(gr_poly_struct));
    for (slong j = 0; j < g->len; j++) {
        gr_poly_init(c + j, K0->K);
        st |= gr_poly_set_fmpz_poly(c + j, g->c + j, K0->K);
    }
    int ok = st == GR_SUCCESS && ac_fibre_split(K0, a, NULL, c, g->len, kprec, cache, et);
    for (slong j = 0; j < g->len; j++) gr_poly_clear(c + j, K0->K);
    flint_free(c);
    ac_nf_elem_free(a, K0);
    ac_nf_free(K0);
    return ok;
}

static int p_step_etale(PStep* S, const AcEtale* Et) {
    PBasis* B = S->B;
    gr_ctx_struct* R = Et->F->K;
    int st = GR_SUCCESS;
    gr_poly_struct** N = flint_malloc((size_t)(S->d + 1) * sizeof(gr_poly_struct*));
    gr_ptr c = gr_heap_init(R), old = gr_heap_init(R);
    ulong e[2];
    for (slong i = 0; i <= S->d; i++) {
        N[i] = flint_malloc((size_t)(i + 1) * sizeof(gr_poly_struct));
        for (slong j = 0; j <= i; j++) gr_poly_init(N[i] + j, R);
        for (slong t = 0; t < nmod_mpoly_length(B->N + i, B->ctx); t++) {
            ulong cf = nmod_mpoly_get_term_coeff_ui(B->N + i, t, B->ctx);
            nmod_mpoly_get_term_exp_ui(e, B->N + i, t, B->ctx);
            if ((slong)e[1] > i) { st |= GR_UNABLE; continue; }
            st |= gr_set_ui(c, cf, R);
            st |= gr_poly_get_coeff_scalar(old, N[i] + e[1], (slong)e[0], R);
            st |= gr_add(c, c, old, R);
            st |= gr_poly_set_coeff_scalar(N[i] + e[1], (slong)e[0], c, R);
        }
    }
    gr_heap_clear(c, R);
    gr_heap_clear(old, R);
    gr_poly_struct* Q = flint_malloc((size_t)(S->d > 0 ? S->d : 1) * sizeof(gr_poly_struct));
    nmod_poly_t qq;
    nmod_poly_init(qq, B->p);
    for (slong i = 0; i < S->d; i++) {
        gr_poly_init(Q + i, R);
        nmod_poly_div(qq, S->Dd, B->D + i);
        for (slong t = 0; t <= nmod_poly_degree(qq); t++)
            st |= gr_poly_set_coeff_ui(Q + i, t, nmod_poly_get_coeff_ui(qq, t), R);
    }
    nmod_poly_clear(qq);
    int ok = st == GR_SUCCESS &&
             ac_etale_conditions(Et, S->d, S->dp, 1, NULL, N, Q, S->k, p_row_adder, &S->rows);
    for (slong i = 0; i <= S->d; i++) {
        for (slong j = 0; j <= i; j++) gr_poly_clear(N[i] + j, R);
        flint_free(N[i]);
    }
    flint_free(N);
    for (slong i = 0; i < S->d; i++) gr_poly_clear(Q + i, R);
    flint_free(Q);
    return ok;
}

/* Try to divide b_d by P once more; 1 if it was, 0 if not, -1 on failure. */
static int ptry_divide(PBasis* B, const AcBranchCache* cache, const AcEtaleList* et, slong d, const nmod_poly_t P) {
    PStep S;
    memset(&S, 0, sizeof S);
    S.B = B;
    S.d = d;
    S.dp = nmod_poly_degree(P);
    S.Dd = B->D + d;
    /* k = v_P(D_d) + 1 */
    nmod_poly_t t, q, r;
    nmod_poly_init(t, B->p);
    nmod_poly_init(q, B->p);
    nmod_poly_init(r, B->p);
    nmod_poly_set(t, B->D + d);
    slong k = 1;
    for (;;) {
        nmod_poly_divrem(q, r, t, P);
        if (!nmod_poly_is_zero(r)) break;
        nmod_poly_swap(t, q);
        k++;
    }
    S.k = k;
    slong nu = d * S.dp;
    prows_init(&S.rows, nu + 1);
    int res = -1;
    int okb = ac_branch_cache_run(cache, pstep_branch, &S);
    for (slong i = 0; okb && i < et->num; i++) okb = p_step_etale(&S, et->e + i);
    if (okb) {
        nmod_mat_t X;
        slong dim = prows_nullspace(X, &S.rows, B->p);
        res = 0;
        for (slong c = 0; c < dim && !res; c++) {
            ulong last = nmod_mat_entry(X, nu, c);
            if (last == 0) continue;
            ulong sc = n_invmod(last, B->p);
            nmod_mpoly_t acc, ci, term;
            nmod_mpoly_init(acc, B->ctx);
            nmod_mpoly_init(ci, B->ctx);
            nmod_mpoly_init(term, B->ctx);
            nmod_mpoly_set(acc, B->N + d, B->ctx);
            nmod_poly_t quo;
            nmod_poly_init(quo, B->p);
            ulong e[2] = {0, 0};
            for (slong i = 0; i < d; i++) {
                /* c_i(x) (D_d / D_i) N_i */
                nmod_mpoly_zero(ci, B->ctx);
                for (slong tt = 0; tt < S.dp; tt++) {
                    ulong cf = n_mulmod2_preinv(nmod_mat_entry(X, i * S.dp + tt, c), sc,
                                                B->p, n_preinvert_limb(B->p));
                    if (!cf) continue;
                    e[0] = (ulong)tt;
                    nmod_mpoly_set_coeff_ui_ui(ci, cf, e, B->ctx);
                }
                nmod_poly_div(quo, B->D + d, B->D + i);
                nmod_poly_to_mpoly_x(term, quo, B->ctx);
                nmod_mpoly_mul(ci, ci, term, B->ctx);
                nmod_mpoly_mul(ci, ci, B->N + i, B->ctx);
                nmod_mpoly_add(acc, acc, ci, B->ctx);
            }
            nmod_mpoly_swap(B->N + d, acc, B->ctx);
            nmod_poly_mul(B->D + d, B->D + d, P);
            nmod_poly_clear(quo);
            nmod_mpoly_clear(acc, B->ctx);
            nmod_mpoly_clear(ci, B->ctx);
            nmod_mpoly_clear(term, B->ctx);
            res = 1;
        }
        nmod_mat_clear(X);
    }
    prows_clear(&S.rows);
    nmod_poly_clear(t);
    nmod_poly_clear(q);
    nmod_poly_clear(r);
    return res;
}

/* ---- ramification census ---------------------------------------------------- */

/* A rational class over GF(p) with residue field GF(p^f) (the branch's field)
 * stands for f geometric places, each of ramification e. */
typedef struct { slong ram, fe; } PRam;

/* ---- the driver --------------------------------------------------------------- */

/* g = a^(n-1) f(x, w/a) over Z (as ac_intbasis.c). */
static void pmonic_model(ac_bpoly_t g, const ac_bpoly_t f) {
    slong n = f->len - 1;
    const fmpz_poly_struct* a = f->c + n;
    ac_bpoly_set(g, f);
    fmpz_poly_t pw;
    fmpz_poly_init(pw);
    for (slong j = 0; j <= n; j++) {
        fmpz_poly_pow(pw, a, (ulong)(n > j + 1 ? n - 1 - j : 0));
        if (j <= n - 1) fmpz_poly_mul(g->c + j, f->c + j, pw);
        else fmpz_poly_one(g->c + j);
    }
    fmpz_poly_clear(pw);
}

static Expr* nmod_poly_expr(const nmod_poly_t q, const Expr* x) {
    slong d = nmod_poly_degree(q);
    if (d < 0) return expr_new_integer(0);
    Expr** t = mth_xmalloc((size_t)(d + 1) * sizeof(Expr*));
    slong m = 0;
    for (slong i = 0; i <= d; i++) {
        ulong c = nmod_poly_get_coeff_ui(q, i);
        if (!c) continue;
        t[m++] = ac_fn(SYM_Times, 2, expr_new_integer((int64_t)c),
                       ac_fn(SYM_Power, 2, expr_copy((Expr*)x), expr_new_integer((int64_t)i)));
    }
    Expr* r = ac_eval(expr_new_function(expr_new_symbol(SYM_Plus), t, (size_t)m));
    free(t);
    return r;
}

/* N(x, y) = sum c x^i y^j in GF(p)[x, y] as an expression. */
static Expr* nmod_mpoly_expr(const nmod_mpoly_t P, const nmod_mpoly_ctx_t ctx,
                             const Expr* x, const Expr* y) {
    slong nt = nmod_mpoly_length(P, ctx);
    Expr** t = mth_xmalloc((size_t)(nt > 0 ? nt : 1) * sizeof(Expr*));
    ulong e[2];
    for (slong i = 0; i < nt; i++) {
        ulong c = nmod_mpoly_get_term_coeff_ui(P, i, ctx);
        nmod_mpoly_get_term_exp_ui(e, P, i, ctx);
        t[i] = ac_fn(SYM_Times, 3, expr_new_integer((int64_t)c),
                     ac_fn(SYM_Power, 2, expr_copy((Expr*)x), expr_new_integer((int64_t)e[0])),
                     ac_fn(SYM_Power, 2, expr_copy((Expr*)y), expr_new_integer((int64_t)e[1])));
    }
    Expr* r = ac_eval(expr_new_function(expr_new_symbol(SYM_Plus), t, (size_t)nt));
    free(t);
    return r;
}

Expr* ac_integral_basis_data_mod(AcCurve* c, ulong p, const char* H) {
    const ac_bpoly_struct* f = c->f;
    slong n = f->len - 1;
    if (!n_is_prime(p)) {
        ac_msg(H, "modp", "The modulus %lu is not a prime.", (unsigned long)p);
        return NULL;
    }
    if (p <= (ulong)n) {
        ac_msg(H, "modp", "The modulus %lu must exceed the degree %ld of the curve in %s (tame reduction).",
               (unsigned long)p, (long)n, c->y->data.symbol.name);
        return NULL;
    }
    nmod_poly_t a;
    nmod_poly_init(a, p);
    fmpz_poly_get_nmod_poly(a, f->c + n);
    if (nmod_poly_is_zero(a)) {
        nmod_poly_clear(a);
        ac_msg(H, "modp", "The leading coefficient in %s vanishes mod %lu.",
               c->y->data.symbol.name, (unsigned long)p);
        return NULL;
    }
    ac_bpoly_t g;
    ac_bpoly_init(g);
    pmonic_model(g, f);
    fmpz_poly_t discz;
    fmpz_poly_init(discz);
    int ok = ac_bpoly_disc_y(discz, g);
    nmod_poly_t disc;
    nmod_poly_init(disc, p);
    if (ok) fmpz_poly_get_nmod_poly(disc, discz);
    fmpz_poly_clear(discz);
    if (ok && nmod_poly_is_zero(disc)) {
        ac_msg(H, "modp", "The curve is not squarefree in %s mod %lu.",
               c->y->data.symbol.name, (unsigned long)p);
        ok = 0;
    }
    PBasis B;
    B.n = n;
    B.p = p;
    nmod_mpoly_ctx_init(B.ctx, 2, ORD_LEX, p);
    B.N = flint_malloc((size_t)n * sizeof(nmod_mpoly_struct));
    B.D = flint_malloc((size_t)n * sizeof(nmod_poly_struct));
    ulong e[2];
    for (slong d = 0; d < n; d++) {
        nmod_mpoly_init(B.N + d, B.ctx);
        nmod_poly_init(B.D + d, p);
        nmod_poly_one(B.D + d);
        e[0] = 0;
        e[1] = (ulong)d;
        nmod_mpoly_set_coeff_ui_ui(B.N + d, 1, e, B.ctx);
    }
    int timed_out = 0, reported = !ok;
    nmod_poly_factor_t fac;
    nmod_poly_factor_init(fac);
    if (ok && nmod_poly_degree(disc) > 0) {
        nmod_poly_t dm;
        nmod_poly_init(dm, p);
        nmod_poly_make_monic(dm, disc);
        nmod_poly_factor(fac, dm);
        nmod_poly_clear(dm);
    }
    AcBranchCache* caches = flint_calloc((size_t)(fac->num > 0 ? fac->num : 1), sizeof(AcBranchCache));
    slong* cprec = flint_calloc((size_t)(fac->num > 0 ? fac->num : 1), sizeof(slong));
    AcEtaleList* etales = flint_calloc((size_t)(fac->num > 0 ? fac->num : 1), sizeof(AcEtaleList));
    for (slong d = 1; ok && d < n; d++) {
        nmod_mpoly_t w;
        nmod_mpoly_init(w, B.ctx);
        nmod_mpoly_gen(w, 1, B.ctx);
        nmod_mpoly_mul(B.N + d, B.N + d - 1, w, B.ctx);
        nmod_mpoly_clear(w, B.ctx);
        nmod_poly_set(B.D + d, B.D + d - 1);
        for (slong i = 0; ok && i < fac->num; i++) {
            if (fac->exp[i] < 2) continue;
            slong vmax = fac->exp[i] / 2;
            for (slong guard = 0; guard <= vmax; guard++) {
                if (tc_deadline_passed()) { tc_note_deadline(); timed_out = 1; ok = 0; break; }
                /* the branches over this prime, enumerated once and replayed
                 * (every d, every division step), at the precision this step
                 * needs: k = v_P(D_d) + 1, T-precision n k + 1; a deeper step
                 * re-enumerates at twice that (at most n (vmax + 1) + 1) */
                {
                    slong kk = 1;
                    {
                        nmod_poly_t qq, rr, tt;
                        nmod_poly_init(qq, B.p); nmod_poly_init(rr, B.p); nmod_poly_init(tt, B.p);
                        nmod_poly_set(tt, B.D + d);
                        for (;;) {
                            nmod_poly_divrem(qq, rr, tt, fac->p + i);
                            if (!nmod_poly_is_zero(rr)) break;
                            nmod_poly_swap(tt, qq);
                            kk++;
                        }
                        nmod_poly_clear(qq); nmod_poly_clear(rr); nmod_poly_clear(tt);
                    }
                    /* cprec = the largest k the cache serves: each branch carries
                     * T-precision e k + 1 (a negative prec to the enumeration) */
                    slong need = kk;
                    if (cprec[i] < need) {
                        /* vmax <= 1: k <= 2 at once -- one enumeration (its
                         * factorisations dominate deep fields) */
                        slong want = vmax <= 1 ? vmax + 1
                                   : FLINT_MIN(FLINT_MAX(need, 2 * cprec[i]), vmax + 1);
                        if (want < need) want = need;
                        if (cprec[i]) { ac_branch_cache_clear(caches + i); ac_etale_list_clear(etales + i); }
                        cprec[i] = want;
                        if (!p_fibre_split(g, fac->p + i, want, caches + i, etales + i)) {
                            ok = 0; break;
                        }
                    }
                }
                int rr = ptry_divide(&B, caches + i, etales + i, d, fac->p + i);
                if (rr < 0) { ok = 0; break; }
                if (rr == 0) break;
            }
        }
    }
    /* certificate: tame Dedekind with the branch census over every prime */
    slong sumdeg = 0;
    for (slong d = 0; d < n; d++) sumdeg += nmod_poly_degree(B.D + d);
    PRam R = {0, 0};
    for (slong i = 0; ok && i < fac->num; i++) {
        slong dp = nmod_poly_degree(fac->p + i);
        /* v_P(disc) = 1: a simple branch point over each root (tame) */
        if (fac->exp[i] == 1) { R.ram += dp; continue; }
        if (!cprec[i]) {
            cprec[i] = 1;
            if (!p_fibre_split(g, fac->p + i, 1, caches + i, etales + i)) { ok = 0; break; }
        }
        slong fe0 = R.fe;
        for (slong j = 0; j < etales[i].num; j++) R.fe += etales[i].e[j].m * etales[i].e[j].F->deg;
        for (slong j = 0; j < caches[i].num; j++) {
            R.ram += caches[i].b[j].F->deg * (caches[i].b[j].e - 1);
            R.fe += caches[i].b[j].F->deg * caches[i].b[j].e;
        }
        if (R.fe - fe0 != n * dp) {
            ac_msg(H, "intern", "Internal inconsistency: the places over a prime mod %lu account for degree %ld, not %ld.",
                   (unsigned long)p, (long)(R.fe - fe0), (long)(n * dp));
            ok = 0;
            reported = 1;
        }
    }
    if (ok && nmod_poly_degree(disc) - 2 * sumdeg != R.ram) {
        ac_msg(H, "intern", "Internal inconsistency mod %lu: index degree %ld, discriminant degree %ld, finite ramification %ld.",
               (unsigned long)p, (long)sumdeg, (long)nmod_poly_degree(disc), (long)R.ram);
        ok = 0;
        reported = 1;
    }
    if (!ok && !timed_out && !reported)
        ac_msg(H, "fail", "%s", "The integral basis computation failed.");
    Expr* out = NULL;
    if (ok) {
        /* w -> a y: N(x, a(x) y), reduced mod p */
        nmod_mpoly_ctx_t yctx;
        nmod_mpoly_ctx_init(yctx, 2, ORD_LEX, p);
        nmod_mpoly_t ay, acc, term, pw;
        nmod_mpoly_init(ay, yctx);
        nmod_mpoly_init(acc, yctx);
        nmod_mpoly_init(term, yctx);
        nmod_mpoly_init(pw, yctx);
        nmod_poly_to_mpoly_x(ay, a, yctx);
        nmod_mpoly_t yv;
        nmod_mpoly_init(yv, yctx);
        nmod_mpoly_gen(yv, 1, yctx);
        nmod_mpoly_mul(ay, ay, yv, yctx);
        nmod_mpoly_clear(yv, yctx);
        Expr** items = mth_xmalloc((size_t)n * sizeof(Expr*));
        for (slong d = 0; d < n; d++) {
            nmod_mpoly_zero(acc, yctx);
            slong nt = nmod_mpoly_length(B.N + d, B.ctx);
            for (slong t = 0; t < nt; t++) {
                ulong cf = nmod_mpoly_get_term_coeff_ui(B.N + d, t, B.ctx);
                nmod_mpoly_get_term_exp_ui(e, B.N + d, t, B.ctx);
                nmod_mpoly_pow_ui(pw, ay, e[1], yctx);
                ulong ex[2] = { e[0], 0 };
                nmod_mpoly_zero(term, yctx);
                nmod_mpoly_set_coeff_ui_ui(term, cf, ex, yctx);
                nmod_mpoly_mul(term, term, pw, yctx);
                nmod_mpoly_add(acc, acc, term, yctx);
            }
            items[d] = ac_fn(SYM_List, 2, nmod_mpoly_expr(acc, yctx, c->x, c->y),
                             nmod_poly_expr(B.D + d, c->x));
        }
        out = ac_list(items, (size_t)n);
        free(items);
        nmod_mpoly_clear(ay, yctx);
        nmod_mpoly_clear(acc, yctx);
        nmod_mpoly_clear(term, yctx);
        nmod_mpoly_clear(pw, yctx);
        nmod_mpoly_ctx_clear(yctx);
    }
    for (slong i = 0; i < fac->num; i++) if (cprec[i]) { ac_branch_cache_clear(caches + i); ac_etale_list_clear(etales + i); }
    flint_free(caches);
    flint_free(cprec);
    flint_free(etales);
    nmod_poly_factor_clear(fac);
    nmod_poly_clear(disc);
    nmod_poly_clear(a);
    for (slong d = 0; d < n; d++) {
        nmod_mpoly_clear(B.N + d, B.ctx);
        nmod_poly_clear(B.D + d);
    }
    flint_free(B.N);
    flint_free(B.D);
    nmod_mpoly_ctx_clear(B.ctx);
    ac_bpoly_clear(g);
    return out;
}

#endif /* USE_FLINT */
