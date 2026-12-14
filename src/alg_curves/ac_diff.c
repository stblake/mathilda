/*
 * ac_diff.c
 * ---------
 * HolomorphicDifferentials: a basis of the holomorphic 1-forms (differentials
 * of the first kind) of a plane curve.
 *
 * BRILL-NOETHER.  For a curve f(x, y) = 0 of degree d, every holomorphic
 * differential is
 *     omega = P(x, y) dx / f_y(x, y),     deg P <= d - 3,
 * with P ADJOINT: at every singular point Q of the projective closure and every
 * branch through Q, parametrized by u = u0 + gamma T^e in a chart (u, v)
 * where the curve is G(u, v) = 0,
 *     v_T(P_chart) >= v_T(G_v) - (e - 1),
 * (the conductor condition; P_chart is the homogenisation of P to degree
 * d - 3 restricted to the chart).  At smooth points, affine or at infinity,
 * deg P <= d - 3 already makes omega holomorphic.  The conditions are linear
 * in the coefficients of P; they are written at one branch per Galois class
 * (the unknowns are rational, so the conjugate conditions follow) as exact
 * rational equations, and the solution space has dimension exactly g -- which
 * is checked against AlgebraicCurveGenus.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "ac_linalg.h"
#include "alg_curves.h"
#include "sym_names.h"   /* both branches register a property symbol */

#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

typedef struct {
    slong   d3;             /* d - 3                                         */
    slong   nm;
    slong*  mi;             /* monomial x^mi y^mj                            */
    slong*  mj;
    AcQRows* rows;
    int     chart;
    ac_bpoly_t Gv;          /* d/dv of the chart polynomial                  */
    int     ok;
} DiffCtx;

int ac_form_rows(AcQRows* rows, const gr_poly_t U, const gr_poly_t V, AcNF* F, int chart,
                 slong m, slong nm, const slong* mi, const slong* mj, slong target) {
    gr_ctx_struct* K = F->K;
    int st = GR_SUCCESS;
    if (target <= 0) return 1;
    slong np = m + 1;
    gr_poly_struct* PU = flint_malloc((size_t)np * sizeof(gr_poly_struct));
    gr_poly_struct* PV = flint_malloc((size_t)np * sizeof(gr_poly_struct));
    for (slong k = 0; k < np; k++) {
        gr_poly_init(PU + k, K);
        gr_poly_init(PV + k, K);
        if (k == 0) {
            st |= gr_poly_one(PU + 0, K);
            st |= gr_poly_one(PV + 0, K);
        } else {
            st |= gr_poly_mullow(PU + k, PU + k - 1, U, target, K);
            st |= gr_poly_mullow(PV + k, PV + k - 1, V, target, K);
        }
    }
    gr_poly_struct* M = flint_malloc((size_t)(nm > 0 ? nm : 1) * sizeof(gr_poly_struct));
    for (slong k = 0; k < nm; k++) {
        gr_poly_init(M + k, K);
        slong i = mi[k], j = mj[k], r = m - i - j;
        switch (chart) {
        case AC_CHART_AFFINE:   /* x^i y^j: x = U, y = V          */
            st |= gr_poly_mullow(M + k, PU + i, PV + j, target, K);
            break;
        case AC_CHART_INF_Y1:   /* t^i z^r: z = U, t = V           */
            st |= gr_poly_mullow(M + k, PV + i, PU + r, target, K);
            break;
        default:                /* y^j z^r: z = U, y = V           */
            st |= gr_poly_mullow(M + k, PV + j, PU + r, target, K);
            break;
        }
    }
    gr_srcptr* coef = flint_malloc((size_t)(nm > 0 ? nm : 1) * sizeof(gr_srcptr));
    gr_ptr zero = ac_nf_elem_new(F);
    st |= gr_zero(zero, K);
    for (slong s = 0; s < target && st == GR_SUCCESS; s++) {
        for (slong k = 0; k < nm; k++)
            coef[k] = s < M[k].length ? mth_gr_poly_coeff_srcptr(M + k, s, K) : zero;
        acq_add_field_equation(rows, coef, F);
    }
    ac_nf_elem_free(zero, F);
    flint_free(coef);
    for (slong k = 0; k < nm; k++) gr_poly_clear(M + k, K);
    flint_free(M);
    for (slong k = 0; k < np; k++) {
        gr_poly_clear(PU + k, K);
        gr_poly_clear(PV + k, K);
    }
    flint_free(PU);
    flint_free(PV);
    return st == GR_SUCCESS;
}

int ac_branch_coords(gr_poly_t U, gr_poly_t V, const AcBranchData* b) {
    gr_ctx_struct* K = b->F->K;
    int st = gr_poly_set_scalar(U, b->carry[0], K);
    st |= gr_poly_set_coeff_scalar(U, b->e, b->gamma, K);
    st |= gr_poly_set(V, b->v, K);
    if (V->length == 0) st |= gr_poly_set_scalar(V, b->carry[1], K);
    else st |= gr_add(mth_gr_poly_coeff_ptr(V, 0, K), mth_gr_poly_coeff_ptr(V, 0, K), b->carry[1], K);
    return st == GR_SUCCESS;
}

static int diff_branch(void* ud, const AcBranchData* b) {
    DiffCtx* D = ud;
    AcNF* F = b->F;
    gr_ctx_struct* K = F->K;
    slong prec = b->prec;
    int st = GR_SUCCESS;
    gr_poly_t U, V, W;
    gr_poly_init(U, K);
    gr_poly_init(V, K);
    gr_poly_init(W, K);
    /* U = x0 + gamma T^e, V = y0 + v */
    st |= gr_poly_set_scalar(U, b->carry[0], K);
    st |= gr_poly_set_coeff_scalar(U, b->e, b->gamma, K);
    st |= gr_poly_set(V, b->v, K);
    if (V->length == 0) st |= gr_poly_set_scalar(V, b->carry[1], K);
    else st |= gr_add(mth_gr_poly_coeff_ptr(V, 0, K), mth_gr_poly_coeff_ptr(V, 0, K), b->carry[1], K);
    int ok = st == GR_SUCCESS && ac_series_eval_bpoly(W, D->Gv, U, V, prec, F);
    slong w = ok ? ac_series_val(W, F) : -1;
    if (w < 0) ok = 0;                          /* precision too low */
    slong target = w - (b->e - 1);
    if (ok && target > prec) ok = 0;
    if (ok && target > 0)
        ok = ac_form_rows(D->rows, U, V, F, D->chart, D->d3, D->nm, D->mi, D->mj, target);
    gr_poly_clear(U, K);
    gr_poly_clear(V, K);
    gr_poly_clear(W, K);
    return ok;
}

static int diff_sing(void* ud, int chart, const ac_bpoly_t fchart, AcNF* K,
                     gr_srcptr x0, gr_srcptr y0, slong delta, slong ram) {
    DiffCtx* D = ud;
    D->chart = chart;
    ac_bpoly_deriv_y(D->Gv, fchart);
    /* v_T(G_v) = e r_i for a root i of a branch of ramification e, r_i its
     * row of contact orders; the e roots of the branch share r_i, so
     * v_T(G_v) <= sum_i r_i = 2 delta + ram (in T-units, any e). */
    slong prec = 2 * delta + ram + 2;
    return ac_branches_at_point(fchart, K, x0, y0, NULL, 0, prec, 0, diff_branch, D);
}

int ac_adjoint_conditions(AcQRows* rows, const ac_bpoly_t f, slong m, slong nm,
                          slong* mi, slong* mj) {
    DiffCtx D;
    memset(&D, 0, sizeof D);
    D.d3 = m;
    D.nm = nm;
    D.mi = mi;
    D.mj = mj;
    D.rows = rows;
    ac_bpoly_init(D.Gv);
    int ok = ac_walk_singular_points(f, diff_sing, &D);
    ac_bpoly_clear(D.Gv);
    return ok;
}

/* The adjoint polynomials of degree <= d - 3 of f: returns the number of basis
 * vectors and sets *N (columns) and the monomial lists; -1 on failure. */
static slong adjoint_space(const ac_bpoly_t f, slong d3, fmpq_mat_t N,
                           slong** mi_out, slong** mj_out, slong* nm_out) {
    DiffCtx D;
    memset(&D, 0, sizeof D);
    D.d3 = d3;
    D.nm = (d3 + 1) * (d3 + 2) / 2;
    D.mi = flint_malloc((size_t)D.nm * sizeof(slong));
    D.mj = flint_malloc((size_t)D.nm * sizeof(slong));
    slong k = 0;
    for (slong t = 0; t <= d3; t++)            /* graded: total degree t */
        for (slong j = 0; j <= t; j++) {
            D.mi[k] = t - j;
            D.mj[k] = j;
            k++;
        }
    AcQRows rows;
    acq_init(&rows, D.nm);
    D.rows = &rows;
    ac_bpoly_init(D.Gv);
    int ok = ac_walk_singular_points(f, diff_sing, &D);
    slong dim = -1;
    if (ok) dim = acq_nullspace(N, &rows);
    acq_clear(&rows);
    ac_bpoly_clear(D.Gv);
    *mi_out = D.mi;
    *mj_out = D.mj;
    *nm_out = D.nm;
    return dim;
}

static Expr* prop_differentials(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    Expr* v = ac_slot_get(c, AC_SLOT_DIFFERENTIALS);
    if (v) return v;
    const char* H = SYM_HolomorphicDifferentials;
    Expr* ge = ac_apply_property(c, "Genus");
    if (!ge) return NULL;
    slong g = ge->type == EXPR_INTEGER ? (slong)ge->data.integer : -1;
    expr_free(ge);
    if (g < 0) return NULL;
    if (g == 0) return ac_slot_set(c, AC_SLOT_DIFFERENTIALS, ac_list(NULL, 0));
    slong d3 = c->degree - 3;
    fmpq_mat_t N;
    slong *mi = NULL, *mj = NULL, nm = 0;
    slong dim = adjoint_space(c->f, d3, N, &mi, &mj, &nm);
    if (dim != g) {
        if (dim >= 0) fmpq_mat_clear(N);
        flint_free(mi);
        flint_free(mj);
        ac_msg(H, "intern", "Internal inconsistency: %ld adjoint polynomials for genus %ld.",
               (long)dim, (long)g);
        return NULL;
    }
    /* f_y */
    ac_bpoly_t fy;
    ac_bpoly_init(fy);
    ac_bpoly_deriv_y(fy, c->f);
    Expr* fye = ac_bpoly_to_expr(fy, c->x, c->y);
    ac_bpoly_clear(fy);
    Expr** out = mth_xmalloc((size_t)dim * sizeof(Expr*));
    for (slong col = 0; col < dim; col++) {
        Expr** terms = mth_xmalloc((size_t)nm * sizeof(Expr*));
        size_t nt = 0;
        for (slong k = 0; k < nm; k++) {
            const fmpq* q = fmpq_mat_entry(N, k, col);
            if (fmpq_is_zero(q)) continue;
            Expr* mono = ac_fn(SYM_Times, 3, ac_fmpq_to_expr(q),
                               ac_fn(SYM_Power, 2, expr_copy((Expr*)c->x), expr_new_integer(mi[k])),
                               ac_fn(SYM_Power, 2, expr_copy((Expr*)c->y), expr_new_integer(mj[k])));
            terms[nt++] = mono;
        }
        Expr* P = expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
        free(terms);
        out[col] = ac_eval(ac_fn(SYM_Times, 2, P,
                                 ac_fn(SYM_Power, 2, expr_copy(fye), expr_new_integer(-1))));
    }
    expr_free(fye);
    fmpq_mat_clear(N);
    flint_free(mi);
    flint_free(mj);
    Expr* res = ac_list(out, (size_t)dim);
    free(out);
    return ac_slot_set(c, AC_SLOT_DIFFERENTIALS, res);
}

/* "AdjointPolynomials", m: a basis of the adjoint polynomials of degree <= m
 * (m >= d - 3 is allowed: the adjoint conditions are those at the singular
 * points only).  Exposed for W3 (parametrization uses m = d - 2). */
static Expr* prop_adjoints(AcCurve* c, Expr* const* r, size_t n) {
    if (n != 1 || r[0]->type != EXPR_INTEGER || r[0]->data.integer < 0 ||
        r[0]->data.integer > 1000) return NULL;
    slong m = (slong)r[0]->data.integer;
    fmpq_mat_t N;
    slong *mi = NULL, *mj = NULL, nm = 0;
    slong dim = adjoint_space(c->f, m, N, &mi, &mj, &nm);
    Expr* res = NULL;
    if (dim >= 0) {
        Expr** out = mth_xmalloc((size_t)(dim > 0 ? dim : 1) * sizeof(Expr*));
        for (slong col = 0; col < dim; col++) {
            Expr** terms = mth_xmalloc((size_t)nm * sizeof(Expr*));
            size_t nt = 0;
            for (slong k = 0; k < nm; k++) {
                const fmpq* q = fmpq_mat_entry(N, k, col);
                if (fmpq_is_zero(q)) continue;
                terms[nt++] = ac_fn(SYM_Times, 3, ac_fmpq_to_expr(q),
                    ac_fn(SYM_Power, 2, expr_copy((Expr*)c->x), expr_new_integer(mi[k])),
                    ac_fn(SYM_Power, 2, expr_copy((Expr*)c->y), expr_new_integer(mj[k])));
            }
            out[col] = ac_eval(expr_new_function(expr_new_symbol(SYM_Plus), terms, nt));
            free(terms);
        }
        res = ac_list(out, (size_t)dim);
        free(out);
        fmpq_mat_clear(N);
    }
    flint_free(mi);
    flint_free(mj);
    return res;
}

static const char* DOC_DIFF =
    "HolomorphicDifferentials[c] gives a basis of the holomorphic differentials (differentials of the "
    "first kind) of the absolutely irreducible plane curve c, as a list of g rational functions "
    "P_k(x, y)/f_y(x, y), each to be multiplied by dx (g the genus, f the affine defining polynomial). "
    "The curve c is an AlgebraicCurve[f, {x, y}] or AlgebraicCurve[F, {x, y, z}] object, or the two "
    "arguments f, {x, y}; f is a polynomial with rational coefficients, irreducible over the algebraic "
    "closure (::absirr otherwise). Algorithm (Brill-Noether): the P_k span the adjoint polynomials of "
    "degree <= d - 3, d the total degree: at each singular point of the projective closure (affine, or "
    "on the line at infinity through the charts y = 1 and x = 1) and each branch through it, parametrized "
    "u = u0 + gamma T^e in the chart, P must satisfy the conductor condition v_T(P) >= v_T(f_v) - (e - 1). "
    "The branches come from Duval's rational Newton-Puiseux algorithm over exact number fields; the "
    "conditions are imposed at one branch per Galois class as exact rational linear equations, and the "
    "basis is the reduced nullspace (integral, primitive coefficients). The dimension is checked against "
    "AlgebraicCurveGenus (::intern on a mismatch). A genus-0 curve gives {}. Corresponds to Maple's "
    "algcurves[differentials]. The same as c[\"HolomorphicDifferentials\"]; "
    "c[\"AdjointPolynomials\", m] gives a basis of the adjoint polynomials of degree <= m.";

void ac_diff_register(void) {
    ac_register_property("HolomorphicDifferentials", SYM_HolomorphicDifferentials,
                         prop_differentials, 0, 0, DOC_DIFF);
    ac_register_property("AdjointPolynomials", NULL, prop_adjoints, 1, 1, NULL);
}

#else /* !USE_FLINT */

void ac_diff_register(void) {
    ac_register_property("HolomorphicDifferentials", SYM_HolomorphicDifferentials, NULL, 0, 0,
        "HolomorphicDifferentials[c] gives a basis of the holomorphic differentials of the curve c.");
}

#endif /* USE_FLINT */
