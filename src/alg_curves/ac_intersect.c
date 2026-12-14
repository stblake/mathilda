/*
 * ac_intersect.c
 * --------------
 * AlgebraicCurveIntersections: the intersection points of two plane curves in
 * the projective plane, with intersection multiplicities.
 *
 * At a common point P, the intersection multiplicity is
 *     I_P(f, g) = sum over the places b of f at P of v_b(g),
 * the order of g along the branch (Fulton, Algebraic Curves, Sec. 3.3): with
 * the Duval branch x = x0 + gamma T^e, y = y0 + v(T) of f, v_b(g) = v_T(g(x, y)),
 * and a class of `count` conjugate places at P contributes count * v_T.
 * Common points are found over the roots of Res_y(f, g) (one representative per
 * Galois class, y0 a root of gcd_K(f(x0, y), g(x0, y))), and on the line at
 * infinity in the charts y = 1 and x = 1.  Bezout certifies the result: the
 * multiplicities add up to deg f * deg g, or the call fails with ::intern.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "ac_linalg.h"
#include "alg_curves.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpz_poly_factor.h>
#include <flint/fmpz_mpoly.h>

#include "eval.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

typedef struct {
    const ac_bpoly_struct* g;
    slong mult;
    int   ok;
} IxCtx;

static int ix_branch(void* ud, const AcBranchData* b) {
    IxCtx* C = ud;
    AcNF* F = b->F;
    gr_ctx_struct* K = F->K;
    if (b->inf_y) return 0;
    int st = GR_SUCCESS;
    gr_poly_t U, V, W;
    gr_poly_init(U, K);
    gr_poly_init(V, K);
    gr_poly_init(W, K);
    st |= gr_poly_set_scalar(U, b->carry[0], K);
    st |= gr_poly_set_coeff_scalar(U, b->e, b->gamma, K);
    st |= gr_poly_set(V, b->v, K);
    if (V->length == 0) st |= gr_poly_set_scalar(V, b->carry[1], K);
    else st |= gr_add(mth_gr_poly_coeff_ptr(V, 0, K), mth_gr_poly_coeff_ptr(V, 0, K), b->carry[1], K);
    int ok = st == GR_SUCCESS && ac_series_eval_bpoly(W, C->g, U, V, b->prec, F);
    slong w = ok ? ac_series_val(W, F) : -1;
    if (w < 0) ok = 0;
    if (ok) C->mult += b->count * w;
    gr_poly_clear(U, K);
    gr_poly_clear(V, K);
    gr_poly_clear(W, K);
    return ok;
}

typedef struct {
    Expr** items;
    size_t n, cap;
    slong  total;        /* sum of multiplicities over all points (with conjugates) */
} IxOut;

static void ix_push(IxOut* O, Expr* e) {
    if (O->n == O->cap) {
        O->cap = O->cap ? 2 * O->cap : 8;
        O->items = mth_xrealloc(O->items, O->cap * sizeof(Expr*));
    }
    O->items[O->n++] = e;
}

/* Common points of f and g over the roots of p (only y0 = 0 if only_zero). */
typedef struct {
    AcPointBranchFn fn;
    void* ud;
    int   chart;
} IxGen;

static int ix_gen_branch(void* ud, const AcBranchData* b) {
    IxGen* G = ud;
    return G->fn(G->ud, G->chart, b);
}

/* With gen == NULL: collect intersection points and multiplicities into O.
 * With gen: hand every branch of f at every common point to gen->fn.
 * mres > 0 (affine chart, (0:1:0) not common to f and g): p occurs to the power
 * mres in Res_y(f, g), and ord_{x0} Res_y = sum of I_P over the affine common
 * points on the line x = x0 (Fulton, Sec. 3.3, Prop. 2 with the projection
 * centre (0:1:0) off F n G).  When gcd(f(x0, y), g(x0, y)) is linear there is
 * one such point, so I_P = mres with no branch expansion -- for two general
 * nonics 81 points over fields of degree up to 81 took 19 s in Puiseux series
 * arithmetic over Q(x0, y0). */
static int ix_fibre_ex(IxOut* O, IxGen* gen, const ac_bpoly_t f, const ac_bpoly_t g,
                       const fmpz_poly_t p, int chart, int only_zero, slong prec, slong mres) {
    fmpq_poly_t mq;
    fmpq_poly_init(mq);
    fmpq_poly_set_fmpz_poly(mq, p);
    AcNF* K0 = ac_nf_new(mq);
    fmpq_poly_clear(mq);
    gr_ptr a = ac_nf_elem_new(K0);
    int st = ac_nf_gen(a, K0);
    gr_poly_t fa, ga, c, h;
    gr_poly_init(fa, K0->K);
    gr_poly_init(ga, K0->K);
    gr_poly_init(c, K0->K);
    gr_poly_init(h, K0->K);
    gr_ptr v = ac_nf_elem_new(K0);
    for (slong j = 0; j < f->len; j++) {
        st |= gr_poly_set_fmpz_poly(c, f->c + j, K0->K);
        st |= gr_poly_evaluate(v, c, a, K0->K);
        st |= gr_poly_set_coeff_scalar(fa, j, v, K0->K);
    }
    for (slong j = 0; j < g->len; j++) {
        st |= gr_poly_set_fmpz_poly(c, g->c + j, K0->K);
        st |= gr_poly_evaluate(v, c, a, K0->K);
        st |= gr_poly_set_coeff_scalar(ga, j, v, K0->K);
    }
    int ok = st == GR_SUCCESS;
    if (ok && ga->length == 0)                  /* x - x0 divides g */
        ok = gr_poly_set(h, fa, K0->K) == GR_SUCCESS;
    else if (ok && fa->length >= 2 && ga->length >= 2)
        ok = ac_nf_poly_gcd(h, fa, ga, K0) == GR_SUCCESS;
    AcNFFactor fac;
    memset(&fac, 0, sizeof fac);
    if (ok && h->length >= 2) ok = ac_nf_factor(&fac, h, K0);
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
        if (ok && gen && (!only_zero || gr_is_zero(y0, K1->K) == T_TRUE)) {
            gen->chart = chart;
            ok = ac_branches_at_point(f, K1, a1, y0, NULL, 0, prec, 0, ix_gen_branch, gen);
        } else if (ok && (!only_zero || gr_is_zero(y0, K1->K) == T_TRUE)) {
            IxCtx C = { g, 0, 1 };
            if (mres > 0 && fac.num == 1 && r->length == 2) C.mult = mres;
            else ok = ac_branches_at_point(f, K1, a1, y0, NULL, 0, prec, 0, ix_branch, &C);
            if (ok) {
                Expr* pts = ac_class_coordinates(chart, p, r, K0);
                if (!pts) ok = 0;
                else {
                    for (size_t i = 0; i < pts->data.function.arg_count; i++) {
                        Expr* rules[2] = {
                            ac_srule("Point", expr_copy(pts->data.function.args[i])),
                            ac_srule("Multiplicity", expr_new_integer((int64_t)C.mult)) };
                        ix_push(O, ac_eval(expr_new_function(expr_new_symbol(SYM_Association), rules, 2)));
                        O->total += C.mult;
                    }
                    expr_free(pts);
                }
            }
        }
        ac_nf_elem_free(y0, K1);
        ac_nf_elem_free(a1, K1);
        if (K1 != K0) {
            ac_nf_elem_free(th, K1);
            ac_nf_free(K1);
        }
    }
    if (fac.num) ac_nf_factor_clear(&fac);
    ac_nf_elem_free(v, K0);
    gr_poly_clear(fa, K0->K);
    gr_poly_clear(ga, K0->K);
    gr_poly_clear(c, K0->K);
    gr_poly_clear(h, K0->K);
    ac_nf_elem_free(a, K0);
    ac_nf_free(K0);
    return ok;
}

static int ix_fibre(IxOut* O, const ac_bpoly_t f, const ac_bpoly_t g, const fmpz_poly_t p,
                    int chart, int only_zero, slong prec, slong mres) {
    return ix_fibre_ex(O, NULL, f, g, p, chart, only_zero, prec, mres);
}

int ac_common_branches(const ac_bpoly_t f, const ac_bpoly_t g, slong gdeg, slong prec,
                       AcPointBranchFn fn, void* ud) {
    IxGen G = { fn, ud, 0 };
    int ok = 1;
    fmpz_poly_t R;
    fmpz_poly_init(R);
    ok = ac_bpoly_resultant_y(R, f, g);
    if (ok && fmpz_poly_degree(R) > 0) {
        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, R);
        for (slong i = 0; ok && i < fac->num; i++)
            ok = ix_fibre_ex(NULL, &G, f, g, fac->p + i, AC_CHART_AFFINE, 0, prec, 0);
        fmpz_poly_factor_clear(fac);
    } else if (ok && fmpz_poly_is_zero(R)) {
        ok = 0;
    }
    fmpz_poly_clear(R);
    if (ok) {
        ac_bpoly_t fY, fX, gY, gX;
        ac_bpoly_init(fY); ac_bpoly_init(fX); ac_bpoly_init(gY); ac_bpoly_init(gX);
        ac_charts_at_infinity(fY, fX, f);
        ac_charts_at_infinity_deg(gY, gX, g, gdeg);
        fmpz_poly_t pz;
        fmpz_poly_init(pz);
        fmpz_poly_set_coeff_si(pz, 1, 1);
        if (fY->len >= 2) ok = ix_fibre_ex(NULL, &G, fY, gY, pz, AC_CHART_INF_Y1, 0, prec, 0);
        if (ok && fX->len >= 2) ok = ix_fibre_ex(NULL, &G, fX, gX, pz, AC_CHART_INF_X1, 1, prec, 0);
        fmpz_poly_clear(pz);
        ac_bpoly_clear(fY); ac_bpoly_clear(fX); ac_bpoly_clear(gY); ac_bpoly_clear(gX);
    }
    return ok;
}

/* The intersections of f and g (same variables); NULL with a message. */
static Expr* intersections(const ac_bpoly_t f, const ac_bpoly_t g, const char* H) {
    /* a common component? */
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx2();
    fmpz_mpoly_t fm, gm, gc;
    fmpz_mpoly_init(fm, ctx);
    fmpz_mpoly_init(gm, ctx);
    fmpz_mpoly_init(gc, ctx);
    ac_bpoly_to_mpoly(fm, f);
    ac_bpoly_to_mpoly(gm, g);
    int common = fmpz_mpoly_gcd(gc, fm, gm, ctx) && fmpz_mpoly_total_degree_si(gc, ctx) > 0;
    fmpz_mpoly_clear(fm, ctx);
    fmpz_mpoly_clear(gm, ctx);
    fmpz_mpoly_clear(gc, ctx);
    if (common) {
        ac_msg(H, "comp", "%s", "The curves have a common component; they meet in infinitely many points.");
        return NULL;
    }
    slong d1 = ac_bpoly_total_degree(f), d2 = ac_bpoly_total_degree(g);
    slong prec = d1 * d2 + 2;
    IxOut O;
    memset(&O, 0, sizeof O);
    int ok = 1;
    fmpz_poly_t R;
    fmpz_poly_init(R);
    ok = ac_bpoly_resultant_y(R, f, g);
    if (ok && fmpz_poly_degree(R) > 0) {
        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, R);
        /* (0:1:0) lies on a curve iff its y-degree is below its total degree */
        int vert_free = (f->len - 1 == d1) || (g->len - 1 == d2);
        for (slong i = 0; ok && i < fac->num; i++)
            ok = ix_fibre(&O, f, g, fac->p + i, AC_CHART_AFFINE, 0, prec, vert_free ? (slong)fac->exp[i] : 0);
        fmpz_poly_factor_clear(fac);
    } else if (ok && fmpz_poly_is_zero(R)) {
        ok = 0;
    }
    fmpz_poly_clear(R);
    if (ok) {
        ac_bpoly_t fY, fX, gY, gX;
        ac_bpoly_init(fY); ac_bpoly_init(fX); ac_bpoly_init(gY); ac_bpoly_init(gX);
        ac_charts_at_infinity(fY, fX, f);
        ac_charts_at_infinity(gY, gX, g);
        fmpz_poly_t pz;
        fmpz_poly_init(pz);
        fmpz_poly_set_coeff_si(pz, 1, 1);
        if (fY->len >= 2 && gY->len >= 2) ok = ix_fibre(&O, fY, gY, pz, AC_CHART_INF_Y1, 0, prec, 0);
        if (ok && fX->len >= 2 && gX->len >= 2) ok = ix_fibre(&O, fX, gX, pz, AC_CHART_INF_X1, 1, prec, 0);
        fmpz_poly_clear(pz);
        ac_bpoly_clear(fY); ac_bpoly_clear(fX); ac_bpoly_clear(gY); ac_bpoly_clear(gX);
    }
    Expr* out = NULL;
    if (ok && O.total != d1 * d2) {
        ac_msg(H, "intern", "Internal inconsistency: the multiplicities add up to %ld, Bezout gives %ld.",
               (long)O.total, (long)(d1 * d2));
        ok = 0;
    } else if (!ok) {
        ac_msg(H, "fail", "%s", "The intersection computation failed.");
    }
    if (ok) out = ac_list(O.items, O.n);
    else for (size_t i = 0; i < O.n; i++) expr_free(O.items[i]);
    free(O.items);
    return out;
}

/* c1["Intersections", c2] and AlgebraicCurveIntersections[c1, c2]. */
static Expr* prop_intersections(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_AlgebraicCurveIntersections;
    if (n != 1) return NULL;
    ac_bpoly_t g;
    ac_bpoly_init(g);
    int ok = 0;
    if (ac_is_curve_expr(r[0])) {
        size_t used = 0;
        Expr* const one[1] = { r[0] };
        AcCurve* c2 = ac_curve_from_args(H, one, 1, &used);
        if (c2) {
            if (c2->x->data.symbol.name == c->x->data.symbol.name &&
                c2->y->data.symbol.name == c->y->data.symbol.name) {
                ac_bpoly_set(g, c2->f);
                ok = 1;
            } else {
                ac_msg(H, "vars", "%s", "The two curves must be given in the same variables.");
            }
            ac_curve_release(c2);
        }
    } else {
        /* a polynomial g in the curve's variables (need not be irreducible) */
        ok = ac_bpoly_from_expr(g, r[0], c->x, c->y) && g->len >= 1 && ac_bpoly_total_degree(g) >= 1;
        if (!ok) {
            char* s = ac_str(r[0]);
            ac_msg(H, "poly", "%s is not a nonconstant polynomial with rational coefficients in the curve's variables.", s);
            free(s);
        }
    }
    Expr* out = ok ? intersections(c->f, g, H) : NULL;
    ac_bpoly_clear(g);
    return out;
}

static const char* DOC_IX =
    "AlgebraicCurveIntersections[c1, c2] gives the intersection points of the plane curves c1 and c2 in "
    "the projective plane, each as an Association <|\"Point\" -> {x0, y0, z0}, \"Multiplicity\" -> m|> "
    "with exact algebraic projective coordinates (z0 = 1 for affine points; {t, 1, 0} or {1, 0, 0} on the "
    "line at infinity) and the intersection multiplicity m. c1 is an AlgebraicCurve object or the two "
    "arguments f, {x, y}; c2 is an AlgebraicCurve object in the same variables, or any nonconstant "
    "polynomial g with rational coefficients in them (reducible g is allowed). Curves with a common "
    "component meet in infinitely many points: ::comp. Algorithm: affine common points lie over the roots "
    "of Res_y(f, g), one Galois class at a time (y0 a root of gcd(f(x0, y), g(x0, y)) over Q(x0)); points "
    "at infinity are found in the charts y = 1 and x = 1. The multiplicity is I_P = sum over the branches "
    "of f through P of the order of g along the branch, from Duval's rational Puiseux parametrizations "
    "over exact number fields. Certified by Bezout's theorem: the multiplicities sum to deg c1 * deg c2 "
    "(::intern otherwise). Corresponds to Maple's algcurves[intersectcurves]. The same as "
    "c1[\"Intersections\", c2].";

void ac_intersect_register(void) {
    ac_register_property("Intersections", SYM_AlgebraicCurveIntersections, prop_intersections, 1, 1, DOC_IX);
}

#else /* !USE_FLINT */

void ac_intersect_register(void) {
    ac_register_property("Intersections", SYM_AlgebraicCurveIntersections, NULL, 1, 1,
        "AlgebraicCurveIntersections[c1, c2] gives the intersection points of two plane curves with multiplicities.");
}

#endif /* USE_FLINT */
