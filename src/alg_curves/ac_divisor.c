/*
 * ac_divisor.c
 * ------------
 * CurveDivisor (divisors on the normalisation of a plane curve) and
 * RiemannRochBasis (bases of Riemann-Roch spaces L(D)).
 *
 * DIVISORS.  CurveDivisor[c, <|P -> m, ...|>] with P a rational point of the
 * projective closure, given as {x0, y0} (affine) or {x0, y0, z0}; the point
 * must be smooth, so it is a single place.  The canonical form keys the
 * normalised projective coordinates ({x, y, 1}, {t, 1, 0} or {1, 0, 0}),
 * sorted, with zero multiplicities dropped.  Divisors of one curve add and
 * scale through UpValues (D1 + D2, n D, D1 - D2), installed on first use.
 *
 * RIEMANN-ROCH (Brill-Noether residue theorem, as in Haché's algorithm and
 * Singular's brnoeth).  The series cut on C by adjoint forms of degree m,
 * less the conductor, is complete for m >= d - 3 (Noether).  So, with B an
 * adjoint form of degree m, not divisible by f, vanishing on D+ (div(B) >= D+
 * at the places of D):
 *     L(D) = { A/B : A adjoint of degree m, div(A) >= div(B) - D } / (f),
 * i.e. at every place P of C, v_P(A) >= v_P(B) - D(P).  The places where this
 * says anything are those of C . B (B adjoint vanishes at the singular points,
 * which makes A adjoint too) and those of D with D(P) < 0; all are reached
 * through the Duval branches of the common points (ac_common_branches) and
 * give exact rational linear conditions on the coefficients of A.  Multiples
 * of f satisfy every condition and are factored out.  If deg D > 2g - 2 the
 * dimension must be deg D - g + 1 (Riemann-Roch), which is checked.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "ac_linalg.h"
#include "alg_curves.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpz_mpoly.h>
#include <flint/fmpq_vec.h>

#include "attr.h"
#include "common.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* ------------------------------------------------------------------ */
/*  Places                                                             */
/* ------------------------------------------------------------------ */

typedef struct {
    fmpq_t X, Y, Z;         /* normalised projective coordinates            */
    int    chart;           /* AC_CHART_*                                   */
    fmpq_t u0, v0;          /* chart coordinates of the point               */
    slong  m;               /* multiplicity in the divisor                  */
    int    singular;        /* a unibranch singular point (one place)       */
} AcPlace;

static void place_init(AcPlace* p) {
    fmpq_init(p->X); fmpq_init(p->Y); fmpq_init(p->Z);
    fmpq_init(p->u0); fmpq_init(p->v0);
    p->m = 0;
    p->singular = 0;
    p->chart = AC_CHART_AFFINE;
}

static void place_clear(AcPlace* p) {
    fmpq_clear(p->X); fmpq_clear(p->Y); fmpq_clear(p->Z);
    fmpq_clear(p->u0); fmpq_clear(p->v0);
}

/* Parse a point {x0, y0} or {x0, y0, z0} with rational entries and normalise. */
static int place_parse(AcPlace* p, const Expr* key) {
    if (!ac_is_head(key, SYM_List)) return 0;
    size_t n = key->data.function.arg_count;
    if (n != 2 && n != 3) return 0;
    fmpq_t c[3];
    for (int i = 0; i < 3; i++) fmpq_init(c[i]);
    int ok = 1;
    for (size_t i = 0; i < n && ok; i++) ok = ac_expr_to_fmpq(key->data.function.args[i], c[i]);
    if (n == 2) fmpq_one(c[2]);
    if (ok && fmpq_is_zero(c[0]) && fmpq_is_zero(c[1]) && fmpq_is_zero(c[2])) ok = 0;
    if (ok) {
        if (!fmpq_is_zero(c[2])) {
            fmpq_div(p->X, c[0], c[2]);
            fmpq_div(p->Y, c[1], c[2]);
            fmpq_one(p->Z);
            p->chart = AC_CHART_AFFINE;
            fmpq_set(p->u0, p->X);
            fmpq_set(p->v0, p->Y);
        } else if (!fmpq_is_zero(c[1])) {
            fmpq_div(p->X, c[0], c[1]);
            fmpq_one(p->Y);
            fmpq_zero(p->Z);
            p->chart = AC_CHART_INF_Y1;
            fmpq_zero(p->u0);
            fmpq_set(p->v0, p->X);
        } else {
            fmpq_one(p->X);
            fmpq_zero(p->Y);
            fmpq_zero(p->Z);
            p->chart = AC_CHART_INF_X1;
            fmpq_zero(p->u0);
            fmpq_zero(p->v0);
        }
    }
    for (int i = 0; i < 3; i++) fmpq_clear(c[i]);
    return ok;
}

/* F and its gradient at the point: 1 if on the curve, and *smooth. */
static int place_on_curve(const AcPlace* p, const ac_bpoly_t f, int* smooth) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx3();
    fmpz_mpoly_t F, dF;
    fmpz_mpoly_init(F, ctx);
    fmpz_mpoly_init(dF, ctx);
    ac_bpoly_homogenize(F, f);
    /* integral representative of the point */
    fmpz_t L, v;
    fmpz_init(L);
    fmpz_init(v);
    fmpz_one(L);
    fmpz_lcm(L, L, fmpq_denref(p->X));
    fmpz_lcm(L, L, fmpq_denref(p->Y));
    fmpz_lcm(L, L, fmpq_denref(p->Z));
    fmpz pt[3];
    fmpz* P[3];
    const fmpq* src[3] = { p->X, p->Y, p->Z };
    for (int i = 0; i < 3; i++) {
        fmpz_init(pt + i);
        fmpz_divexact(pt + i, L, fmpq_denref(src[i]));
        fmpz_mul(pt + i, pt + i, fmpq_numref(src[i]));
        P[i] = pt + i;
    }
    fmpz_mpoly_evaluate_all_fmpz(v, F, P, ctx);
    int on = fmpz_is_zero(v);
    *smooth = 0;
    for (int k = 0; k < 3 && on; k++) {
        fmpz_mpoly_derivative(dF, F, k, ctx);
        fmpz_mpoly_evaluate_all_fmpz(v, dF, P, ctx);
        if (!fmpz_is_zero(v)) *smooth = 1;
    }
    for (int i = 0; i < 3; i++) fmpz_clear(pt + i);
    fmpz_clear(L);
    fmpz_clear(v);
    fmpz_mpoly_clear(F, ctx);
    fmpz_mpoly_clear(dF, ctx);
    return on;
}

static Expr* place_key(const AcPlace* p) {
    Expr* c[3] = { ac_fmpq_to_expr(p->X), ac_fmpq_to_expr(p->Y), ac_fmpq_to_expr(p->Z) };
    return ac_list(c, 3);
}

static int count_branch(void* ud, const AcBranchData* b) {
    *(slong*)ud += b->count;
    return 1;
}

/* Number of places of f at the rational point p (-1 on failure). */
static slong place_branch_count(const AcPlace* p, const ac_bpoly_t f) {
    ac_bpoly_t Y1, X1;
    ac_bpoly_init(Y1);
    ac_bpoly_init(X1);
    ac_charts_at_infinity(Y1, X1, f);
    const ac_bpoly_struct* fc = p->chart == AC_CHART_AFFINE ? f : p->chart == AC_CHART_INF_Y1 ? Y1 : X1;
    AcNF* Q = ac_nf_new_q();
    gr_ptr u0 = ac_nf_elem_new(Q), v0 = ac_nf_elem_new(Q);
    slong cnt = 0;
    int ok = gr_set_fmpq(u0, p->u0, Q->K) == GR_SUCCESS && gr_set_fmpq(v0, p->v0, Q->K) == GR_SUCCESS &&
             ac_branches_at_point(fc, Q, u0, v0, NULL, 0, 2, 0, count_branch, &cnt);
    ac_nf_elem_free(u0, Q);
    ac_nf_elem_free(v0, Q);
    ac_nf_free(Q);
    ac_bpoly_clear(Y1);
    ac_bpoly_clear(X1);
    return ok ? cnt : -1;
}

/* Parse the places of an Association / List of rules.  Returns the count, or
 * -1 after a message. */
static slong places_parse(AcPlace** out, const Expr* a, const ac_bpoly_t f, const char* H) {
    *out = NULL;
    if (!ac_is_head(a, SYM_Association) && !ac_is_head(a, SYM_List)) return -1;
    size_t n = a->data.function.arg_count;
    AcPlace* P = flint_malloc((size_t)(n > 0 ? n : 1) * sizeof(AcPlace));
    slong k = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* r = a->data.function.args[i];
        if (!(ac_is_head(r, SYM_Rule) || ac_is_head(r, SYM_RuleDelayed)) || r->data.function.arg_count != 2 ||
            r->data.function.args[1]->type != EXPR_INTEGER) {
            char* s = ac_str(r);
            ac_msg(H, "place", "%s is not a rule point -> integer multiplicity.", s);
            free(s);
            goto fail;
        }
        place_init(P + k);
        if (!place_parse(P + k, r->data.function.args[0])) {
            char* s = ac_str(r->data.function.args[0]);
            ac_msg(H, "pt", "%s is not a point {x0, y0} or {x0, y0, z0} with rational coordinates.", s);
            free(s);
            place_clear(P + k);
            goto fail;
        }
        int smooth = 0;
        if (!place_on_curve(P + k, f, &smooth)) {
            char* s = ac_str(r->data.function.args[0]);
            ac_msg(H, "notpt", "%s is not a point of the curve.", s);
            free(s);
            place_clear(P + k);
            goto fail;
        }
        if (!smooth) {
            if (place_branch_count(P + k, f) != 1) {
                char* s = ac_str(r->data.function.args[0]);
                ac_msg(H, "sing", "%s is a singular point with several branches; it is not a single place.", s);
                free(s);
                place_clear(P + k);
                goto fail;
            }
            P[k].singular = 1;
        }
        P[k].m = (slong)r->data.function.args[1]->data.integer;
        /* merge a repeated point */
        slong j;
        for (j = 0; j < k; j++)
            if (fmpq_equal(P[j].X, P[k].X) && fmpq_equal(P[j].Y, P[k].Y) && fmpq_equal(P[j].Z, P[k].Z))
                break;
        if (j < k) {
            P[j].m += P[k].m;
            place_clear(P + k);
        } else {
            k++;
        }
    }
    *out = P;
    return k;
fail:
    for (slong j = 0; j < k; j++) place_clear(P + j);
    flint_free(P);
    return -1;
}

static void places_free(AcPlace* P, slong n) {
    for (slong i = 0; i < n; i++) place_clear(P + i);
    flint_free(P);
}

/* ------------------------------------------------------------------ */
/*  The CurveDivisor object                                            */
/* ------------------------------------------------------------------ */

static int g_div_rules = 0;

/* D1 + D2 and n D, as UpValues of CurveDivisor (installed once). */
static void div_install_rules(void) {
    if (g_div_rules) return;
    g_div_rules = 1;
    SymbolDef* d = symtab_get_def("CurveDivisor");
    uint32_t saved = d->attributes;
    d->attributes &= ~ATTR_PROTECTED;
    static const char* defs[] = {
        "CurveDivisor /: CurveDivisor[c_, a_Association] + CurveDivisor[c_, b_Association] := "
        "CurveDivisor[c, Merge[{a, b}, Total]]",
        "CurveDivisor /: (n_Integer) CurveDivisor[c_, a_Association] := CurveDivisor[c, Map[n # &, a]]",
    };
    for (size_t i = 0; i < sizeof defs / sizeof defs[0]; i++) {
        Expr* p = parse_expression(defs[i]);
        if (p) { Expr* r = evaluate(p); expr_free(p); if (r) expr_free(r); }
    }
    d->attributes = saved;
}

/* Canonical CurveDivisor[c, assoc]; NULL after a message. */
static Expr* div_canonical(AcCurve* c, const Expr* a, const char* H) {
    AcPlace* P;
    slong n = places_parse(&P, a, c->f, H);
    if (n < 0) return NULL;
    Expr** rules = mth_xmalloc((size_t)(n > 0 ? n : 1) * sizeof(Expr*));
    size_t k = 0;
    for (slong i = 0; i < n; i++)
        if (P[i].m != 0) rules[k++] = ac_rule(place_key(P + i), expr_new_integer((int64_t)P[i].m));
    places_free(P, n);
    Expr* assoc = ac_eval(ac_fn(SYM_KeySort, 1, expr_new_function(expr_new_symbol(SYM_Association), rules, k)));
    free(rules);
    return ac_fn(SYM_CurveDivisor, 2, expr_copy(c->key), assoc);
}

static int is_divisor_expr(const Expr* e) {
    return ac_is_head(e, SYM_CurveDivisor) && e->data.function.arg_count == 2 &&
           ac_is_curve_expr(e->data.function.args[0]) &&
           ac_is_head(e->data.function.args[1], SYM_Association);
}

static Expr* builtin_curve_divisor(Expr* res) {
    div_install_rules();
    size_t n = res->data.function.arg_count;
    if (n < 2 || n > 3) return builtin_arg_error("CurveDivisor", n, 2, 3);
    size_t used = 0;
    AcCurve* c = ac_curve_from_args(SYM_CurveDivisor, res->data.function.args, n - 1, &used);
    if (!c) return NULL;
    if (used != n - 1) { ac_curve_release(c); return NULL; }
    Expr* out = div_canonical(c, res->data.function.args[n - 1], SYM_CurveDivisor);
    ac_curve_release(c);
    if (out && expr_eq(out, res)) { expr_free(out); return NULL; }
    return out;
}

/* ------------------------------------------------------------------ */
/*  Riemann-Roch                                                       */
/* ------------------------------------------------------------------ */

typedef struct {
    slong      m, nm;
    slong     *mi, *mj;
    AcQRows*   rows;
    AcPlace*   P;
    slong      np;
    ac_bpoly_t Baff, BY, BX;     /* B in the three charts                  */
    slong      target;           /* for single-point conditions            */
    const ac_bpoly_struct* Gv;   /* add the conductor exponent when set     */
} RRCtx;

/* Is the branch's point the place P?  (chart and coordinates in F) */
static int branch_is_place(const AcBranchData* b, int chart, const AcPlace* p) {
    if (chart != p->chart) return 0;
    AcNF* F = b->F;
    gr_ptr t = ac_nf_elem_new(F);
    int eq = gr_set_fmpq(t, p->u0, F->K) == GR_SUCCESS &&
             gr_equal(t, b->carry[0], F->K) == T_TRUE;
    eq = eq && gr_set_fmpq(t, p->v0, F->K) == GR_SUCCESS &&
         gr_equal(t, b->carry[1], F->K) == T_TRUE;
    ac_nf_elem_free(t, F);
    return eq;
}

/* A must vanish to order v(B) - D(P) along every branch at C . B. */
static int rr_common_branch(void* ud, int chart, const AcBranchData* b) {
    RRCtx* R = ud;
    AcNF* F = b->F;
    gr_ctx_struct* K = F->K;
    gr_poly_t U, V, W;
    gr_poly_init(U, K);
    gr_poly_init(V, K);
    gr_poly_init(W, K);
    int ok = ac_branch_coords(U, V, b);
    const ac_bpoly_struct* Bc = chart == AC_CHART_AFFINE ? R->Baff
                              : chart == AC_CHART_INF_Y1 ? R->BY : R->BX;
    ok = ok && ac_series_eval_bpoly(W, Bc, U, V, b->prec, F);
    slong vB = ok ? ac_series_val(W, F) : -1;
    if (vB < 0) ok = 0;
    slong Dp = 0;
    for (slong i = 0; ok && i < R->np; i++)
        if (branch_is_place(b, chart, R->P + i)) { Dp = R->P[i].m; break; }
    if (ok) ok = ac_form_rows(R->rows, U, V, F, chart, R->m, R->nm, R->mi, R->mj, vB - Dp);
    gr_poly_clear(U, K);
    gr_poly_clear(V, K);
    gr_poly_clear(W, K);
    return ok;
}

/* A form vanishes to order R->target at one branch (a rational place). */
static int rr_point_branch(void* ud, const AcBranchData* b) {
    RRCtx* R = ud;
    AcNF* F = b->F;
    gr_poly_t U, V;
    gr_poly_init(U, F->K);
    gr_poly_init(V, F->K);
    int ok = ac_branch_coords(U, V, b);
    slong target = R->target;
    if (ok && R->Gv) {
        /* conductor exponent v_T(G_v) - (e - 1) at a unibranch singular place */
        gr_poly_t W;
        gr_poly_init(W, F->K);
        ok = ac_series_eval_bpoly(W, R->Gv, U, V, b->prec, F);
        slong w = ok ? ac_series_val(W, F) : -1;
        if (w < 0) ok = 0;
        else target += w - (b->e - 1);
        gr_poly_clear(W, F->K);
    }
    ok = ok && ac_form_rows(R->rows, U, V, F, R->P[0].chart, R->m, R->nm, R->mi, R->mj, target);
    gr_poly_clear(U, F->K);
    gr_poly_clear(V, F->K);
    return ok;
}

/* Conditions: the form vanishes to order `target` at the rational place p. */
static int rr_place_rows(RRCtx* R, const AcPlace* p, const ac_bpoly_t f, slong target,
                         int with_conductor) {
    if (target <= 0) return 1;
    ac_bpoly_t Y1, X1;
    ac_bpoly_init(Y1);
    ac_bpoly_init(X1);
    ac_charts_at_infinity(Y1, X1, f);
    const ac_bpoly_struct* fc = p->chart == AC_CHART_AFFINE ? f : p->chart == AC_CHART_INF_Y1 ? Y1 : X1;
    AcNF* Q = ac_nf_new_q();
    gr_ptr u0 = ac_nf_elem_new(Q), v0 = ac_nf_elem_new(Q);
    int ok = gr_set_fmpq(u0, p->u0, Q->K) == GR_SUCCESS && gr_set_fmpq(v0, p->v0, Q->K) == GR_SUCCESS;
    AcPlace* saveP = R->P;
    slong savenp = R->np;
    R->P = (AcPlace*)p;
    R->np = 1;
    R->target = target;
    ac_bpoly_t Gv;
    ac_bpoly_init(Gv);
    slong prec = target + 1;
    if (p->singular && with_conductor) {
        ac_bpoly_deriv_y(Gv, fc);
        R->Gv = Gv;
        prec += 4 * (ac_bpoly_total_degree(f) + 1) * (ac_bpoly_total_degree(f) + 1);
    }
    if (ok) ok = ac_branches_at_point(fc, Q, u0, v0, NULL, 0, prec, 0, rr_point_branch, R);
    R->Gv = NULL;
    ac_bpoly_clear(Gv);
    R->P = saveP;
    R->np = savenp;
    ac_nf_elem_free(u0, Q);
    ac_nf_elem_free(v0, Q);
    ac_nf_free(Q);
    ac_bpoly_clear(Y1);
    ac_bpoly_clear(X1);
    return ok;
}

/* The form of degree m with coefficient column `col` of N, as a bpoly
 * (rational coefficients cleared). */
static void column_bpoly(ac_bpoly_t B, const fmpq_mat_t N, slong col, slong nm,
                         const slong* mi, const slong* mj) {
    fmpz_t L, t;
    fmpz_init(L);
    fmpz_init(t);
    fmpz_one(L);
    for (slong k = 0; k < nm; k++) fmpz_lcm(L, L, fmpq_denref(fmpq_mat_entry(N, k, col)));
    ac_bpoly_zero(B);
    for (slong k = 0; k < nm; k++) {
        const fmpq* q = fmpq_mat_entry(N, k, col);
        if (fmpq_is_zero(q)) continue;
        fmpz_divexact(t, L, fmpq_denref(q));
        fmpz_mul(t, t, fmpq_numref(q));
        ac_bpoly_set_coeff(B, mi[k], mj[k], t);
    }
    fmpz_clear(L);
    fmpz_clear(t);
}

/* Index of x^i y^j in the graded monomial list. */
static slong mono_index(slong i, slong j) {
    slong t = i + j;
    return t * (t + 1) / 2 + j;
}

/* An exact semi-echelon basis over Q, grown one vector at a time: row r has a
 * pivot column piv[r] with entry 1, and every row added after it is 0 there,
 * so a vector reduced against the rows in insertion order is 0 exactly when it
 * lies in their span. */
typedef struct {
    slong   n, len, cap;
    fmpq**  rows;
    slong*  piv;
} QEchelon;

static void qe_init(QEchelon* E, slong n) {
    E->n = n; E->len = 0; E->cap = 0; E->rows = NULL; E->piv = NULL;
}

static void qe_clear(QEchelon* E) {
    for (slong r = 0; r < E->len; r++) _fmpq_vec_clear(E->rows[r], E->n);
    free(E->rows);
    free(E->piv);
}

/* Reduce v (length n, modified) and add it if independent; 1 if added. */
static int qe_add(QEchelon* E, fmpq* v) {
    fmpq_t c;
    fmpq_init(c);
    for (slong r = 0; r < E->len; r++) {
        const fmpq* vp = v + E->piv[r];
        if (fmpq_is_zero(vp)) continue;
        fmpq_set(c, vp);
        for (slong j = 0; j < E->n; j++)
            if (!fmpq_is_zero(E->rows[r] + j)) fmpq_submul(v + j, c, E->rows[r] + j);
    }
    slong p = -1;
    for (slong j = 0; j < E->n && p < 0; j++) if (!fmpq_is_zero(v + j)) p = j;
    if (p >= 0) {
        fmpq_inv(c, v + p);
        if (E->len == E->cap) {
            E->cap = E->cap ? 2 * E->cap : 16;
            E->rows = mth_xrealloc(E->rows, (size_t)E->cap * sizeof(fmpq*));
            E->piv = mth_xrealloc(E->piv, (size_t)E->cap * sizeof(slong));
        }
        fmpq* row = _fmpq_vec_init(E->n);
        for (slong j = 0; j < E->n; j++) if (!fmpq_is_zero(v + j)) fmpq_mul(row + j, v + j, c);
        E->rows[E->len] = row;
        E->piv[E->len] = p;
        E->len++;
    }
    fmpq_clear(c);
    return p >= 0;
}

/* Columns of N not in span(F-multiples + earlier picks): returned as indices.
 * One incremental exact elimination: each candidate is reduced against the rows
 * kept so far (a full rref per candidate made l(kP) on an elliptic curve cost
 * 0.7 s at k = 40 and 10 s at k = 60). */
static slong quotient_columns(slong* pick, const fmpq_mat_t N, slong k, const ac_bpoly_t f,
                              slong m, slong nm) {
    slong d = ac_bpoly_total_degree(f);
    QEchelon E;
    qe_init(&E, nm);
    fmpq* v = _fmpq_vec_init(nm);
    /* f x^a y^b, a + b <= m - d */
    fmpz_t c;
    fmpz_init(c);
    for (slong t = 0; t <= m - d; t++)
        for (slong b = 0; b <= t; b++) {
            slong a = t - b;
            for (slong j = 0; j < nm; j++) fmpq_zero(v + j);
            for (slong j = 0; j < f->len; j++)
                for (slong i = 0; i <= fmpz_poly_degree(f->c + j); i++) {
                    fmpz_poly_get_coeff_fmpz(c, f->c + j, i);
                    if (fmpz_is_zero(c)) continue;
                    fmpq_set_fmpz(v + mono_index(i + a, j + b), c);
                }
            qe_add(&E, v);
        }
    fmpz_clear(c);
    slong np = 0;
    for (slong col = 0; col < k; col++) {
        for (slong j = 0; j < nm; j++) fmpq_set(v + j, fmpq_mat_entry(N, j, col));
        if (qe_add(&E, v)) pick[np++] = col;
    }
    _fmpq_vec_clear(v, nm);
    qe_clear(&E);
    return np;
}

static Expr* form_expr(const fmpq_mat_t N, slong col, slong nm, const slong* mi, const slong* mj,
                       const Expr* x, const Expr* y) {
    Expr** terms = mth_xmalloc((size_t)(nm > 0 ? nm : 1) * sizeof(Expr*));
    size_t nt = 0;
    for (slong k = 0; k < nm; k++) {
        const fmpq* q = fmpq_mat_entry(N, k, col);
        if (fmpq_is_zero(q)) continue;
        terms[nt++] = ac_fn(SYM_Times, 3, ac_fmpq_to_expr(q),
            ac_fn(SYM_Power, 2, expr_copy((Expr*)x), expr_new_integer(mi[k])),
            ac_fn(SYM_Power, 2, expr_copy((Expr*)y), expr_new_integer(mj[k])));
    }
    Expr* r = ac_eval(expr_new_function(expr_new_symbol(SYM_Plus), terms, nt));
    free(terms);
    return r;
}

/* L(D) for the places P[0..np).  Sets *dim; returns the basis or NULL. */
static Expr* rr_basis(AcCurve* c, AcPlace* P, slong np, slong* dim, const char* H) {
    Expr* ge = ac_apply_property(c, "Genus");
    if (!ge) return NULL;
    slong g = ge->type == EXPR_INTEGER ? (slong)ge->data.integer : -1;
    expr_free(ge);
    if (g < 0) return NULL;
    slong degD = 0, degP = 0;
    for (slong i = 0; i < np; i++) {
        degD += P[i].m;
        if (P[i].m > 0) degP += P[i].m;
    }
    *dim = 0;
    if (degD < 0) return ac_list(NULL, 0);
    slong d = c->degree;
    Expr* out = NULL;
    for (slong m = (d >= 3 ? d - 3 : 0); m <= d + degP + 8 && !out; m++) {
        slong nm = (m + 1) * (m + 2) / 2;
        slong* mi = flint_malloc((size_t)nm * sizeof(slong));
        slong* mj = flint_malloc((size_t)nm * sizeof(slong));
        slong k = 0;
        for (slong t = 0; t <= m; t++)
            for (slong j = 0; j <= t; j++) { mi[k] = t - j; mj[k] = j; k++; }
        RRCtx R;
        memset(&R, 0, sizeof R);
        R.m = m; R.nm = nm; R.mi = mi; R.mj = mj; R.P = P; R.np = np;
        ac_bpoly_init(R.Baff); ac_bpoly_init(R.BY); ac_bpoly_init(R.BX);
        /* B: adjoint, vanishing on D+ */
        AcQRows rowsB;
        acq_init(&rowsB, nm);
        R.rows = &rowsB;
        int ok = ac_adjoint_conditions(&rowsB, c->f, m, nm, mi, mj);
        for (slong i = 0; ok && i < np; i++)
            if (P[i].m > 0) ok = rr_place_rows(&R, P + i, c->f, P[i].m, 1);
        fmpq_mat_t NB;
        slong kB = ok ? acq_nullspace(NB, &rowsB) : -1;
        acq_clear(&rowsB);
        slong pickB = -1;
        if (kB > 0) {
            slong* pk = flint_malloc((size_t)kB * sizeof(slong));
            slong npk = quotient_columns(pk, NB, kB, c->f, m, nm);
            if (npk > 0) pickB = pk[0];
            flint_free(pk);
        }
        if (kB >= 0 && pickB >= 0) {
            column_bpoly(R.Baff, NB, pickB, nm, mi, mj);
            ac_charts_at_infinity_deg(R.BY, R.BX, R.Baff, m);
            AcQRows rowsA;
            acq_init(&rowsA, nm);
            R.rows = &rowsA;
            ok = ac_common_branches(c->f, R.Baff, m, d * m + 2, rr_common_branch, &R);
            /* places of D- off C . B */
            for (slong i = 0; ok && i < np; i++) {
                if (P[i].m >= 0) continue;
                /* does B vanish at P? (then the walk covered it) */
                int vanishes = 0;
                {
                    /* homogeneous evaluation of B at the rational point */
                    const fmpz_mpoly_ctx_struct* ctx3 = ac_mctx3();
                    fmpz_mpoly_t Bh;
                    fmpz_mpoly_init(Bh, ctx3);
                    /* B^h of degree m: homogenise then multiply by z^(m - deg) */
                    ac_bpoly_t Bt;
                    ac_bpoly_init(Bt);
                    ac_bpoly_set(Bt, R.Baff);
                    slong dB = ac_bpoly_total_degree(Bt);
                    ac_bpoly_homogenize(Bh, Bt);
                    fmpq_t v, q;
                    fmpq_init(v);
                    fmpq_init(q);
                    /* evaluate at (X, Y, Z) */
                    fmpq* pt[3] = { P[i].X, P[i].Y, P[i].Z };
                    fmpq_t acc;
                    fmpq_init(acc);
                    slong nt = fmpz_mpoly_length(Bh, ctx3);
                    ulong e[3];
                    fmpz_t cc;
                    fmpz_init(cc);
                    for (slong t = 0; t < nt; t++) {
                        fmpz_mpoly_get_term_coeff_fmpz(cc, Bh, t, ctx3);
                        fmpz_mpoly_get_term_exp_ui(e, Bh, t, ctx3);
                        fmpq_set_fmpz(q, cc);
                        for (int a = 0; a < 3; a++) {
                            fmpq_pow_si(v, pt[a], (slong)e[a]);
                            fmpq_mul(q, q, v);
                        }
                        fmpq_add(acc, acc, q);
                    }
                    if (m > dB && fmpq_is_zero(P[i].Z)) fmpq_zero(acc);   /* z^(m - deg) factor */
                    vanishes = fmpq_is_zero(acc);
                    fmpz_clear(cc);
                    fmpq_clear(acc);
                    fmpq_clear(v);
                    fmpq_clear(q);
                    ac_bpoly_clear(Bt);
                    fmpz_mpoly_clear(Bh, ctx3);
                }
                if (!vanishes) ok = rr_place_rows(&R, P + i, c->f, -P[i].m, 0);
            }
            fmpq_mat_t NA;
            slong kA = ok ? acq_nullspace(NA, &rowsA) : -1;
            acq_clear(&rowsA);
            if (kA >= 0) {
                slong* pk = flint_malloc((size_t)(kA > 0 ? kA : 1) * sizeof(slong));
                slong l = quotient_columns(pk, NA, kA, c->f, m, nm);
                if (degD > 2 * g - 2 && l != degD - g + 1) {
                    ac_msg(H, "intern", "Internal inconsistency: dimension %ld, Riemann-Roch gives %ld.",
                           (long)l, (long)(degD - g + 1));
                    flint_free(pk);
                    fmpq_mat_clear(NA);
                    fmpq_mat_clear(NB);
                    ac_bpoly_clear(R.Baff); ac_bpoly_clear(R.BY); ac_bpoly_clear(R.BX);
                    flint_free(mi);
                    flint_free(mj);
                    return NULL;
                }
                Expr* Bexpr = form_expr(NB, pickB, nm, mi, mj, c->x, c->y);
                Expr** items = mth_xmalloc((size_t)(l > 0 ? l : 1) * sizeof(Expr*));
                for (slong t = 0; t < l; t++) {
                    Expr* A = form_expr(NA, pk[t], nm, mi, mj, c->x, c->y);
                    items[t] = ac_eval(ac_fn(SYM_Cancel, 1,
                        ac_fn(SYM_Times, 2, A, ac_fn(SYM_Power, 2, expr_copy(Bexpr), expr_new_integer(-1)))));
                }
                expr_free(Bexpr);
                out = ac_list(items, (size_t)l);
                free(items);
                *dim = l;
                flint_free(pk);
                fmpq_mat_clear(NA);
            }
        }
        if (kB >= 0) fmpq_mat_clear(NB);
        ac_bpoly_clear(R.Baff); ac_bpoly_clear(R.BY); ac_bpoly_clear(R.BX);
        flint_free(mi);
        flint_free(mj);
        if (!ok) break;
    }
    if (!out) ac_msg(H, "fail", "%s", "The Riemann-Roch space could not be computed.");
    return out;
}

/* RiemannRochBasis[c, D]: D a CurveDivisor of c or an Association of places. */
static Expr* prop_rr(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_RiemannRochBasis;
    if (n != 1) return NULL;
    const Expr* a = r[0];
    if (is_divisor_expr(a)) {
        if (!expr_eq(a->data.function.args[0], c->key)) {
            ac_msg(H, "curve", "%s", "The divisor belongs to a different curve.");
            return NULL;
        }
        a = a->data.function.args[1];
    }
    AcPlace* P;
    slong np = places_parse(&P, a, c->f, H);
    if (np < 0) return NULL;
    slong dim = 0;
    Expr* out = rr_basis(c, P, np, &dim, H);
    places_free(P, np);
    return out;
}

/* ------------------------------------------------------------------ */
/*  C entry points for the normal forms (ac_forms.c)                   */
/* ------------------------------------------------------------------ */

Expr* ac_riemann_roch(AcCurve* c, const Expr* assoc, slong* dim, const char* H) {
    AcPlace* P;
    slong np = places_parse(&P, assoc, c->f, H);
    if (np < 0) return NULL;
    Expr* out = rr_basis(c, P, np, dim, H);
    places_free(P, np);
    return out;
}

int ac_rational_place_ok(AcCurve* c, const Expr* key) {
    AcPlace p;
    place_init(&p);
    int ok = place_parse(&p, key);
    int smooth = 0;
    if (ok) ok = place_on_curve(&p, c->f, &smooth);
    if (ok && !smooth) ok = place_branch_count(&p, c->f) == 1;
    place_clear(&p);
    return ok;
}

typedef struct {
    slong nf, lo, hi;
    ac_bpoly_struct* A;      /* numerators in the chart (nf)              */
    ac_bpoly_struct* B;      /* denominators                              */
    fmpq*  scale;            /* content ratios                            */
    fmpq_mat_struct* out;
    int    done;
} LaurentCtx;

static int laurent_branch(void* ud, const AcBranchData* b) {
    LaurentCtx* L = ud;
    AcNF* F = b->F;
    gr_ctx_struct* K = F->K;
    if (b->count != 1 || F->deg != 1 || L->done) return 0;
    gr_poly_t U, V, NA, NB, inv, q;
    gr_poly_init(U, K); gr_poly_init(V, K); gr_poly_init(NA, K); gr_poly_init(NB, K);
    gr_poly_init(inv, K); gr_poly_init(q, K);
    int ok = ac_branch_coords(U, V, b);
    fmpq_poly_t cp;
    fmpq_poly_init(cp);
    fmpq_t cq;
    fmpq_init(cq);
    for (slong k = 0; ok && k < L->nf; k++) {
        ok = ac_series_eval_bpoly(NA, L->A + k, U, V, b->prec, F) &&
             ac_series_eval_bpoly(NB, L->B + k, U, V, b->prec, F);
        slong vb = ok ? ac_series_val(NB, F) : -1;
        if (vb < 0) { ok = 0; break; }
        slong va = ac_series_val(NA, F);
        if (va >= 0 && va - vb < L->lo) { ok = 0; break; }   /* pole deeper than lo */
        slong need = L->hi - L->lo + 1;
        /* Laurent = T^-vb NA / (NB / T^vb) */
        int st = gr_poly_shift_right(q, NB, vb, K);
        st |= gr_poly_inv_series(inv, q, L->hi + vb + 1 > 0 ? L->hi + vb + 1 : 1, K);
        st |= gr_poly_mullow(q, NA, inv, L->hi + vb + 1 > 0 ? L->hi + vb + 1 : 1, K);
        if (st != GR_SUCCESS || L->hi + vb + 1 > b->prec) { ok = 0; break; }
        for (slong j = 0; j < need; j++) {
            slong e = L->lo + j + vb;          /* index in q */
            fmpq* dst = fmpq_mat_entry(L->out, k, j);
            if (e < 0 || e >= q->length) { fmpq_zero(dst); continue; }
            ac_nf_get_fmpq_poly(cp, mth_gr_poly_coeff_srcptr(q, e, K), F);
            fmpq_poly_get_coeff_fmpq(cq, cp, 0);
            fmpq_mul(dst, cq, L->scale + k);
        }
    }
    fmpq_clear(cq);
    fmpq_poly_clear(cp);
    gr_poly_clear(U, K); gr_poly_clear(V, K); gr_poly_clear(NA, K); gr_poly_clear(NB, K);
    gr_poly_clear(inv, K); gr_poly_clear(q, K);
    if (ok) L->done = 1;
    return ok;
}

int ac_place_laurent(AcCurve* c, const Expr* key, Expr* const* funcs, slong nf,
                     slong lo, slong hi, fmpq_mat_t out) {
    AcPlace p;
    place_init(&p);
    int ok = place_parse(&p, key);
    int smooth = 0;
    if (ok) ok = place_on_curve(&p, c->f, &smooth);
    LaurentCtx L;
    memset(&L, 0, sizeof L);
    L.nf = nf; L.lo = lo; L.hi = hi; L.out = out;
    L.A = flint_malloc((size_t)nf * sizeof(ac_bpoly_struct));
    L.B = flint_malloc((size_t)nf * sizeof(ac_bpoly_struct));
    L.scale = flint_malloc((size_t)nf * sizeof(fmpq));
    for (slong k = 0; k < nf; k++) {
        ac_bpoly_init(L.A + k);
        ac_bpoly_init(L.B + k);
        fmpq_init(L.scale + k);
    }
    slong dmax = 0;
    fmpq_t ca, cb;
    fmpq_init(ca);
    fmpq_init(cb);
    for (slong k = 0; ok && k < nf; k++) {
        Expr* t = ac_eval(ac_fn(SYM_Together, 1, expr_copy(funcs[k])));
        Expr* nu = ac_eval(ac_fn(SYM_Numerator, 1, expr_copy(t)));
        Expr* de = ac_eval(ac_fn(SYM_Denominator, 1, t));
        ok = ac_bpoly_from_expr_content(L.A + k, nu, c->x, c->y, ca) &&
             ac_bpoly_from_expr_content(L.B + k, de, c->x, c->y, cb) && !fmpq_is_zero(cb);
        if (ok) {
            fmpq_div(L.scale + k, ca, cb);
            /* a homogenisation degree common to numerator and denominator */
            slong m = FLINT_MAX(ac_bpoly_total_degree(L.A + k), ac_bpoly_total_degree(L.B + k));
            if (m < 0) m = 0;
            dmax = FLINT_MAX(dmax, m);
            if (p.chart != AC_CHART_AFFINE) {
                ac_bpoly_t Y1, X1;
                ac_bpoly_init(Y1); ac_bpoly_init(X1);
                ac_charts_at_infinity_deg(Y1, X1, L.A + k, m);
                ac_bpoly_set(L.A + k, p.chart == AC_CHART_INF_Y1 ? Y1 : X1);
                ac_charts_at_infinity_deg(Y1, X1, L.B + k, m);
                ac_bpoly_set(L.B + k, p.chart == AC_CHART_INF_Y1 ? Y1 : X1);
                ac_bpoly_clear(Y1); ac_bpoly_clear(X1);
            }
        }
        expr_free(nu);
        expr_free(de);
    }
    fmpq_clear(ca);
    fmpq_clear(cb);
    if (ok) {
        ac_bpoly_t Y1, X1;
        ac_bpoly_init(Y1); ac_bpoly_init(X1);
        ac_charts_at_infinity(Y1, X1, c->f);
        const ac_bpoly_struct* fc = p.chart == AC_CHART_AFFINE ? c->f : p.chart == AC_CHART_INF_Y1 ? Y1 : X1;
        AcNF* Q = ac_nf_new_q();
        gr_ptr u0 = ac_nf_elem_new(Q), v0 = ac_nf_elem_new(Q);
        slong prec = hi + c->degree * dmax + 4 + (hi - lo);
        ok = gr_set_fmpq(u0, p.u0, Q->K) == GR_SUCCESS && gr_set_fmpq(v0, p.v0, Q->K) == GR_SUCCESS &&
             ac_branches_at_point(fc, Q, u0, v0, NULL, 0, prec, 0, laurent_branch, &L) && L.done;
        ac_nf_elem_free(u0, Q);
        ac_nf_elem_free(v0, Q);
        ac_nf_free(Q);
        ac_bpoly_clear(Y1); ac_bpoly_clear(X1);
    }
    for (slong k = 0; k < nf; k++) {
        ac_bpoly_clear(L.A + k);
        ac_bpoly_clear(L.B + k);
        fmpq_clear(L.scale + k);
    }
    flint_free(L.A); flint_free(L.B); flint_free(L.scale);
    place_clear(&p);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Divisor properties: D["prop"]                                      */
/* ------------------------------------------------------------------ */

Expr* ac_divisor_apply(const Expr* D, Expr* const* args, size_t nargs) {
    if (!is_divisor_expr(D) || nargs != 1 || args[0]->type != EXPR_STRING) return NULL;
    const char* name = args[0]->data.string;
    const Expr* a = D->data.function.args[1];
    size_t n = a->data.function.arg_count;
    if (strcmp(name, "Degree") == 0) {
        int64_t s = 0;
        for (size_t i = 0; i < n; i++) s += a->data.function.args[i]->data.function.args[1]->data.integer;
        return expr_new_integer(s);
    }
    if (strcmp(name, "EffectiveQ") == 0) {
        for (size_t i = 0; i < n; i++)
            if (a->data.function.args[i]->data.function.args[1]->data.integer < 0)
                return expr_new_symbol(SYM_False);
        return expr_new_symbol(SYM_True);
    }
    if (strcmp(name, "Support") == 0) return ac_eval(ac_fn(SYM_Keys, 1, expr_copy((Expr*)a)));
    if (strcmp(name, "Curve") == 0) return expr_copy(D->data.function.args[0]);
    if (strcmp(name, "RiemannRochBasis") == 0 || strcmp(name, "Dimension") == 0) {
        Expr* const one[1] = { D->data.function.args[0] };
        size_t used = 0;
        AcCurve* c = ac_curve_from_args(SYM_CurveDivisor, one, 1, &used);
        if (!c) return NULL;
        AcPlace* P;
        slong np = places_parse(&P, a, c->f, SYM_CurveDivisor);
        Expr* out = NULL;
        if (np >= 0) {
            slong dim = 0;
            Expr* b = rr_basis(c, P, np, &dim, SYM_RiemannRochBasis);
            places_free(P, np);
            if (b && strcmp(name, "Dimension") == 0) { expr_free(b); out = expr_new_integer(dim); }
            else out = b;
        }
        ac_curve_release(c);
        return out;
    }
    if (strcmp(name, "Properties") == 0) {
        static const char* props[] = { "Curve", "Degree", "Dimension", "EffectiveQ", "RiemannRochBasis", "Support" };
        Expr* it[6];
        for (int i = 0; i < 6; i++) it[i] = expr_new_string(props[i]);
        return ac_list(it, 6);
    }
    ac_msg(SYM_CurveDivisor, "nomthd", "There is no property %s for CurveDivisor objects.", name);
    return NULL;
}

static const char* DOC_DIV =
    "CurveDivisor[c, <|P1 -> m1, P2 -> m2, ...|>] represents the divisor m1 P1 + m2 P2 + ... on the "
    "normalisation of the plane curve c. The curve c is an AlgebraicCurve object (or the two arguments "
    "f, {x, y}); each P is a smooth point of its projective closure with rational coordinates, given as "
    "{x0, y0} (affine) or {x0, y0, z0} (projective, possibly at infinity), and each m an integer; a list "
    "of rules may replace the Association. A singular point is allowed when it has a single branch (one "
    "place); points not on the curve give ::notpt, multi-branch singular points ::sing, malformed "
    "entries ::place and ::pt. The canonical form keys the "
    "normalised projective coordinates ({x, y, 1}, {t, 1, 0} or {1, 0, 0}), sorted, merging repeated "
    "points and dropping zero multiplicities. Divisors of the same curve add (D1 + D2, D1 - D2) and scale "
    "by integers (n D). Properties D[\"name\"]: \"Degree\" (the sum of the multiplicities), \"EffectiveQ\" "
    "(no negative multiplicity), \"Support\" (the points), \"Curve\", \"RiemannRochBasis\" (a basis of "
    "L(D), as RiemannRochBasis[c, D]), \"Dimension\" (dim L(D)), and \"Properties\".";

static const char* DOC_RR =
    "RiemannRochBasis[c, D] gives a basis of the Riemann-Roch space L(D) = {h : div(h) + D >= 0} of the "
    "divisor D on the absolutely irreducible plane curve c, as a list of rational functions in x and y "
    "(defined modulo the curve equation). The curve c is an AlgebraicCurve object or the two arguments f, "
    "{x, y}; D is a CurveDivisor of c, or an Association (or list of rules) of rational smooth points -> "
    "integer multiplicities in the form CurveDivisor accepts. A divisor of negative degree gives {}. "
    "Algorithm (Brill-Noether residue theorem): for the least degree m >= d - 3 for which one exists, an "
    "adjoint form B of degree m, not divisible by f, vanishing on the positive part of D is chosen; then "
    "L(D) = {A/B : A adjoint of degree m with v_P(A) >= v_P(B) - D(P) at every place P}, modulo multiples "
    "of f. The adjoint series of degree m >= d - 3 is complete (Noether), which makes this exact. Every "
    "place of the intersection of the curve with B, and of the negative part of D, is reached through "
    "Duval's rational Puiseux branches over exact number fields; the conditions are exact rational linear "
    "equations solved in the monomial basis. When deg D > 2g - 2 the dimension is checked against the "
    "Riemann-Roch theorem, deg D - g + 1 (::intern on a mismatch). The same as c[\"RiemannRochBasis\", D] "
    "and D[\"RiemannRochBasis\"]; D[\"Dimension\"] gives the dimension.";

void ac_divisor_register(void) {
    symtab_add_builtin("CurveDivisor", builtin_curve_divisor);
    symtab_get_def("CurveDivisor")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("CurveDivisor", DOC_DIV);
    ac_register_property("RiemannRochBasis", SYM_RiemannRochBasis, prop_rr, 1, 1, DOC_RR);
}

#else /* !USE_FLINT */

#include "attr.h"
#include "message.h"
#include "symtab.h"
#include "sym_names.h"

static Expr* builtin_curve_divisor(Expr* res) {
    (void)res;
    mth_message("CurveDivisor", "noflint", "%s", "The algebraic-curves package requires FLINT.");
    return NULL;
}

Expr* ac_divisor_apply(const Expr* D, Expr* const* args, size_t nargs) {
    (void)D; (void)args; (void)nargs;
    return NULL;
}

void ac_divisor_register(void) {
    symtab_add_builtin("CurveDivisor", builtin_curve_divisor);
    symtab_get_def("CurveDivisor")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("CurveDivisor", "CurveDivisor[c, <|P -> m, ...|>] represents a divisor on the curve c.");
    ac_register_property("RiemannRochBasis", SYM_RiemannRochBasis, NULL, 1, 1,
        "RiemannRochBasis[c, D] gives a basis of the Riemann-Roch space L(D).");
}

#endif /* USE_FLINT */
