/* plotrange_features2d.c -- the feature routines of two variables,
 * Plot3D`EstimatePlotRange`<Kind>[f, {x, y}], and the 2-D estimator's
 * composition of them.
 *
 * As in one variable (plotrange_features.c), every routine reads the
 * candidate pool of f (plotrange.c: pr_pool2_build) -- the critical points of
 * the gradient, the bounding points of the curves h == 0 (each the extremes
 * of a coordinate on the curve, solved from h == 0 and dh/d(other) == 0), the
 * features of sections, and the classes of the grid scans -- built once by
 * the stages the 2-D estimator runs, each candidate tagged by its source.
 * The estimator selects each axis from the union of the routines' own
 * sources; the routines answer with points {x, y}.  Design:
 * docs/design/plot_range_estimation.md §12. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "plot.h"
#include "assoc.h"
#include "message.h"
#include "print.h"
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define B(t) PR_SRC_BIT(PR_SRC_##t)

/* The 2-D kinds with point answers, in the order the estimator unions them,
 * and the sources each owns (a partition of the 2-D sources; sections and
 * grid ridges are the estimator's own and owned by none). */
enum { QK_CRIT, QK_ZERO, QK_SINGULAR, QK_JUMPS, QK_DOMAIN, QK_N };

static const unsigned qk_owned[QK_N] = {
    B(CRIT), B(F), B(DEN) | B(POLE), B(STEP) | B(NUMJUMP), B(DOMAIN) | B(KINK)
};

/* The sources each curve kind draws on (the classifier decides). */
static const unsigned qk_draws[QK_N] = {
    B(CRIT), B(F), B(DEN) | B(POLE) | B(DOMAIN), B(STEP) | B(NUMJUMP), B(DOMAIN)
};

static const char* const qk_name[QK_N] = {
    "Plot3D`EstimatePlotRange`CriticalPoints", "Plot3D`EstimatePlotRange`ZeroCurves",
    "Plot3D`EstimatePlotRange`SingularCurves", "Plot3D`EstimatePlotRange`Jumps",
    "Plot3D`EstimatePlotRange`DomainBoundaries",
};

bool pr_estimator_candidates_2d(const PrPool2* pool, int axis, DVec* out) {
    unsigned all = 0;
    for (int k = 0; k < QK_N; k++) {
        pr_pool2_collect(pool, axis, qk_owned[k], out);
        all |= qk_owned[k];
    }
    /* sections, ridges, and anything no routine owns */
    return pr_pool2_collect(pool, axis, ~all, out);
}

/* ------------------------------------------------------------------ */
/* Calls                                                               */
/* ------------------------------------------------------------------ */

/* The variables of a 2-D routine call: [f, {x, y}] or [f] (the two free
 * variables of f in canonical order). */
static bool pr_call_vars_2d(const char* head, Expr* res, Expr* vars[2]) {
    size_t argc = res->data.function.arg_count;
    if (argc == 1) return pr_call_vars(head, res, 2, vars);
    if (argc != 2) return false;
    Expr* vl = res->data.function.args[1];
    if (head_name(vl) != SYM_List || vl->data.function.arg_count != 2
        || vl->data.function.args[0]->type != EXPR_SYMBOL || vl->data.function.args[1]->type != EXPR_SYMBOL
        || vl->data.function.args[0]->data.symbol.name == vl->data.function.args[1]->data.symbol.name) {
        char* vs = expr_to_string(vl);
        mth_message(head, "ivar", "%s is not a list of two distinct variables.", vs ? vs : "?");
        free(vs);
        return false;
    }
    vars[0] = expr_copy(vl->data.function.args[0]);
    vars[1] = expr_copy(vl->data.function.args[1]);
    return true;
}

typedef struct {
    PrScope* s;
    PrPool2  pool;
    PrFn     f;
    Expr*    g;
} PrCtx2;

typedef Expr* (*PrPer2)(PrCtx2* c, int kind);

/* Runs `fn` on the evaluated body in its two variables, quietly, under the
 * 2-D budget, with the pool built when `need_pool`; a List body gives a List
 * of answers. */
static Expr* pr_call_2d(const char* head, Expr* res, PrPer2 fn, int kind, bool need_pool) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* vars[2];
    if (!pr_call_vars_2d(head, res, vars)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
    Expr* g = pr_eval(&s, expr_copy(res->data.function.args[0]));
    bool list = head_name(g) == SYM_List && g->data.function.arg_count > 0;
    size_t n = list ? g->data.function.arg_count : 1;
    Expr** outs = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        PrCtx2 c;
        memset(&c, 0, sizeof c);
        c.s = &s;
        c.g = list ? g->data.function.args[i] : g;
        s.deadline = pr_now() + fmax(0.5, PR_BUDGET_2D / (double)n) * s.scale;
        pr_hp_budget = PR_HP_MAX_PROBES;
        prfn_init(&c.f, &s, c.g);
        bool live = mentions(c.g, vars[0]) || mentions(c.g, vars[1]);
        if (need_pool && live) pr_pool2_build(&s, c.g, &c.f, &c.pool);
        outs[i] = fn(&c, live ? kind : -1);
        if (need_pool && live) pr_pool2_free(&c.pool);
        prfn_free(&c.f);
    }
    Expr* out = list ? expr_new_function(expr_new_symbol(SYM_List), outs, n) : outs[0];
    free(outs);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(vars[0]);
    expr_free(vars[1]);
    return out;
}

/* ------------------------------------------------------------------ */
/* Results                                                             */
/* ------------------------------------------------------------------ */

static Expr* mk0_list(void) {
    return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
}

static Expr* pr_rule(const char* key, Expr* val) {
    return mk2(SYM_Rule, expr_new_string(key), val);
}

static Expr* pr_assoc(Expr** rules, size_t n) {
    Expr* a = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    return a;
}

static int pt_cmp(const void* a, const void* b) {
    const PrPt* p = a;
    const PrPt* q = b;
    if (p->x != q->x) return (p->x > q->x) - (p->x < q->x);
    return (p->y > q->y) - (p->y < q->y);
}

/* Sort, snap coordinates within 1e-9 of 0 to 0, and drop points within the
 * larger of 1e-7 (relative) and their placement tolerance of a kept one. */
static void pts_sort_unique(PrPts* P) {
    for (size_t i = 0; i < P->n; i++) {
        if (fabs(P->p[i].x) < 1e-9) P->p[i].x = 0.0;
        if (fabs(P->p[i].y) < 1e-9) P->p[i].y = 0.0;
    }
    if (P->n == 0) return;
    qsort(P->p, P->n, sizeof(PrPt), pt_cmp);
    size_t m = 0;
    for (size_t i = 0; i < P->n; i++) {
        bool dup = false;
        for (size_t j = 0; j < m && !dup; j++) {
            double tol = fmax(fmax(P->p[i].tol, P->p[j].tol),
                              1e-7 * fmax(1.0, fabs(P->p[i].x) + fabs(P->p[i].y)));
            if (fabs(P->p[i].x - P->p[j].x) <= tol && fabs(P->p[i].y - P->p[j].y) <= tol) {
                /* keep the better placed one */
                if (P->p[i].tol < P->p[j].tol) P->p[j] = P->p[i];
                dup = true;
            }
        }
        if (!dup) P->p[m++] = P->p[i];
    }
    P->n = m;
    qsort(P->p, P->n, sizeof(PrPt), pt_cmp);
}

static Expr* pts_list(const PrPts* P) {
    Expr** a = malloc(sizeof(Expr*) * (P->n ? P->n : 1));
    for (size_t i = 0; i < P->n; i++)
        a[i] = mk2(SYM_List, expr_new_real(P->p[i].x), expr_new_real(P->p[i].y));
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, P->n);
    free(a);
    return l;
}

/* The periods along both axes (0: none or quasi-periodic). */
static void pr_periods(PrCtx2* c, double P[2]) {
    for (int a = 0; a < 2; a++) {
        bool quasi;
        P[a] = mentions(c->g, c->s->vars[a]) ? pr_period_q(c->s, c->g, (size_t)a, &quasi) : 0;
        if (P[a] > 0 && quasi) P[a] = 0;
    }
}

/* The representatives of an infinite point set: within two periods of the
 * origin along a periodic axis, within 10 along another; at most 48, the
 * nearest the origin. */
static void pts_representatives(PrPts* P, const double per[2]) {
    size_t m = 0;
    for (size_t i = 0; i < P->n; i++) {
        double lx = per[0] > 0 ? 2 * per[0] * (1 + 1e-9) : 10;
        double ly = per[1] > 0 ? 2 * per[1] * (1 + 1e-9) : 10;
        if (fabs(P->p[i].x) <= lx && fabs(P->p[i].y) <= ly) P->p[m++] = P->p[i];
    }
    P->n = m;
    while (P->n > 48) {
        size_t far = 0;
        for (size_t i = 1; i < P->n; i++)
            if (hypot(P->p[i].x, P->p[i].y) > hypot(P->p[far].x, P->p[far].y)) far = i;
        P->p[far] = P->p[P->n - 1];
        P->n--;
    }
    qsort(P->p, P->n, sizeof(PrPt), pt_cmp);
}

/* ------------------------------------------------------------------ */
/* CriticalPoints                                                      */
/* ------------------------------------------------------------------ */

typedef struct { PrFn gx, gy, gxx, gxy, gyy; Expr* e[3]; } PrHess;

static void pr_hess_open(PrCtx2* c, PrHess* h) {
    memset(h, 0, sizeof *h);
    Expr* x = c->s->vars[0];
    Expr* y = c->s->vars[1];
    if (c->pool.gx) h->e[0] = pr_derivative(c->s, c->pool.gx, x);
    if (c->pool.gx) h->e[1] = pr_derivative(c->s, c->pool.gx, y);
    if (c->pool.gy) h->e[2] = pr_derivative(c->s, c->pool.gy, y);
    prfn_init(&h->gx, c->s, c->pool.gx);
    prfn_init(&h->gy, c->s, c->pool.gy);
    prfn_init(&h->gxx, c->s, h->e[0]);
    prfn_init(&h->gxy, c->s, h->e[1]);
    prfn_init(&h->gyy, c->s, h->e[2]);
}

static void pr_hess_close(PrHess* h) {
    prfn_free(&h->gx);
    prfn_free(&h->gy);
    prfn_free(&h->gxx);
    prfn_free(&h->gxy);
    prfn_free(&h->gyy);
    for (int i = 0; i < 3; i++) expr_free(h->e[i]);
}

/* Newton's method on the gradient from p (placed to within tol): true, with
 * p refined, when it converges to a point no farther than 2 tol + 1e-9. */
static bool pr_newton_crit(PrCtx2* c, PrHess* h, double p[2], double tol) {
    double q[2] = { p[0], p[1] };
    for (int it = 0; it < 40; it++) {
        double gx, gy, a, b, d;
        if (!prfn_eval(c->s, &h->gx, q, &gx) || !prfn_eval(c->s, &h->gy, q, &gy)
            || !prfn_eval(c->s, &h->gxx, q, &a) || !prfn_eval(c->s, &h->gxy, q, &b)
            || !prfn_eval(c->s, &h->gyy, q, &d)) return false;
        double det = a * d - b * b;
        if (det == 0 || !isfinite(det)) return false;
        double dx = (d * gx - b * gy) / det, dy = (a * gy - b * gx) / det;
        q[0] -= dx;
        q[1] -= dy;
        double sc = 1e-12 * fmax(1.0, fabs(q[0]) + fabs(q[1]));
        if (fabs(dx) <= sc && fabs(dy) <= sc) {
            if (fabs(q[0] - p[0]) > 2 * tol + 1e-9 || fabs(q[1] - p[1]) > 2 * tol + 1e-9) return false;
            p[0] = q[0];
            p[1] = q[1];
            return true;
        }
    }
    return false;
}

/* 1 maximum, 2 minimum, 3 saddle, 0 none: by the Hessian when it is not
 * singular, else by f on a ring of radius r around p. */
static int pr_crit_class(PrCtx2* c, PrHess* h, const double p[2], double r) {
    double a, b, d, f0;
    if (prfn_eval(c->s, &h->gxx, p, &a) && prfn_eval(c->s, &h->gxy, p, &b) && prfn_eval(c->s, &h->gyy, p, &d)) {
        double det = a * d - b * b, sc = a * a + d * d + 2 * b * b;
        if (det < -1e-10 * sc) return 3;
        if (det > 1e-10 * sc) return a < 0 ? 1 : 2;
    }
    if (!prfn_eval(c->s, &c->f, p, &f0)) return 0;
    int above = 0, below = 0;
    for (int k = 0; k < 16; k++) {
        double t = 2 * M_PI * k / 16, q[2] = { p[0] + r * cos(t), p[1] + r * sin(t) }, v;
        if (!prfn_eval(c->s, &c->f, q, &v)) return 0;
        if (v > f0) above++;
        else if (v < f0) below++;
    }
    if (above == 16) return 2;
    if (below == 16) return 1;
    if (above && below) return 3;
    return 0;
}

static Expr* pr_crit_one(PrCtx2* c, int kind) {
    (void)kind;
    PrPts cls[3] = { { NULL, 0, 0 }, { NULL, 0, 0 }, { NULL, 0, 0 } };
    bool infinite = false;
    double per[2] = { 0, 0 };
    if (kind >= 0 && c->pool.gx && c->pool.gy) {
        PrHess h;
        pr_hess_open(c, &h);
        PrPts cand = { NULL, 0, 0 };
        for (size_t i = 0; i < c->pool.pts.n; i++)
            if (c->pool.pts.p[i].tag == PR_SRC_CRIT) {
                const PrPt* q = &c->pool.pts.p[i];
                pts_push(&cand, q->x, q->y, q->tag, q->tol);
            }
        pts_sort_unique(&cand);
        for (size_t i = 0; i < cand.n && !eval_abort_raised(); i++) {
            double p[2] = { cand.p[i].x, cand.p[i].y };
            /* Solve's points are exact; grid cells are refined */
            if (cand.p[i].tol > 0 && !pr_newton_crit(c, &h, p, cand.p[i].tol)) continue;
            double r = 1e-4 * fmax(1.0, fabs(p[0]) + fabs(p[1]));
            int k = pr_crit_class(c, &h, p, r);
            if (k) pts_push(&cls[k - 1], p[0], p[1], PR_SRC_CRIT, 0.0);
        }
        free(cand.p);
        pr_hess_close(&h);
        infinite = pr_pool2_unbounded(&c->pool, PR_SRC_CRIT);
        if (infinite) pr_periods(c, per);
    }
    Expr* rules[6];
    size_t n = 0;
    static const char* const key[3] = { "Maxima", "Minima", "Saddles" };
    for (int k = 0; k < 3; k++) {
        pts_sort_unique(&cls[k]);
        if (infinite) pts_representatives(&cls[k], per);
        rules[n++] = pr_rule(key[k], pts_list(&cls[k]));
        free(cls[k].p);
    }
    if (infinite) {
        rules[n++] = pr_rule("Infinite", expr_new_symbol(SYM_True));
        if (per[0] > 0 && per[1] > 0)
            rules[n++] = pr_rule("Period", mk2(SYM_List, expr_new_real(per[0]), expr_new_real(per[1])));
    }
    return pr_assoc(rules, n);
}

Expr* builtin_pr3_critical_points(Expr* res) {
    return pr_call_2d(qk_name[QK_CRIT], res, pr_crit_one, QK_CRIT, true);
}

/* ------------------------------------------------------------------ */
/* The curve kinds: bounding points, classified on rings               */
/* ------------------------------------------------------------------ */

/* f on a ring of radius r around p (16 points): the count defined, the
 * extreme values and magnitudes, whether the values change sign. */
typedef struct { int ndef; double vmin, vmax, mmax; bool sign_change; } PrRing;

static void pr_ring(PrCtx2* c, const double p[2], double r, PrRing* R) {
    R->ndef = 0;
    R->vmin = INFINITY;
    R->vmax = -INFINITY;
    R->mmax = 0;
    int pos = 0, neg = 0;
    for (int k = 0; k < 16; k++) {
        double t = 2 * M_PI * (k + 0.5) / 16, q[2] = { p[0] + r * cos(t), p[1] + r * sin(t) }, v;
        if (!prfn_eval(c->s, &c->f, q, &v)) continue;
        R->ndef++;
        if (v < R->vmin) R->vmin = v;
        if (v > R->vmax) R->vmax = v;
        if (fabs(v) > R->mmax) R->mmax = fabs(v);
        if (v > 0) pos++;
        if (v < 0) neg++;
    }
    R->sign_change = pos && neg;
}

/* Is the candidate point (placed to within tol, 0 = exact) on a curve of the
 * kind?  Rings of radius r1 = max(2 tol, 1e-4 scale) and r1/100 (exact
 * points only). */
static bool pr_curve_point(PrCtx2* c, int kind, const PrPt* q) {
    double p[2] = { q->x, q->y };
    double sc = fmax(1.0, fabs(p[0]) + fabs(p[1]));
    double r1 = fmax(2 * q->tol, 1e-4 * sc), r2 = 1e-2 * r1;
    PrRing A, Bq;
    pr_ring(c, p, r1, &A);
    switch (kind) {
    case QK_ZERO: {
        double v;
        if (prfn_eval(c->s, &c->f, p, &v) && (v == 0 || fabs(v) <= 1e-6 * A.mmax)) return true;
        return A.ndef == 16 && A.sign_change;
    }
    case QK_DOMAIN:
        if (!(A.ndef > 0 && A.ndef < 16)) return false;
        if (q->tol > 0) return true;
        pr_ring(c, p, r2, &Bq);
        return Bq.ndef > 0 && Bq.ndef < 16;
    case QK_SINGULAR:
        if (q->tol > 0) return A.ndef < 16 || A.mmax > 1e6;
    {
        /* |f| grows toward the point, at radii r1, r1/100, r1/10^4, without
         * decelerating (as in one variable: Log[x^2 + y^2] gains equal
         * amounts) */
        PrRing C;
        pr_ring(c, p, r2, &Bq);
        pr_ring(c, p, 1e-2 * r2, &C);
        if (!A.ndef || !Bq.ndef || !C.ndef) return false;
        double m0 = A.mmax, m1 = Bq.mmax, m2 = C.mmax;
        return m0 < m1 && m1 < m2 && m2 - m1 >= 0.8 * (m1 - m0) && m2 > 1.2 * m0;
    }
    case QK_JUMPS:
        if (A.ndef < 16) return false;
        if (q->tol > 0) return true;
        pr_ring(c, p, r2, &Bq);
        return Bq.ndef == 16 && (Bq.vmax - Bq.vmin) >= 0.5 * (A.vmax - A.vmin)
            && Bq.vmax - Bq.vmin > 1e-9 * (fabs(Bq.vmax) + fabs(Bq.vmin)) + 1e-300
            && Bq.mmax <= 2 * A.mmax;
    default:
        return false;
    }
}

static Expr* pr_curve_one(PrCtx2* c, int kind) {
    PrPts out = { NULL, 0, 0 };
    bool infinite = false;
    double per[2] = { 0, 0 };
    if (kind >= 0) {
        int k = kind;
        for (size_t i = 0; i < c->pool.pts.n && !eval_abort_raised(); i++) {
            const PrPt* q = &c->pool.pts.p[i];
            if (!(qk_draws[k] & PR_SRC_BIT(q->tag))) continue;
            if (pr_curve_point(c, k, q)) pts_push(&out, q->x, q->y, q->tag, q->tol);
        }
        for (int t = 0; t < PR_SRC_N; t++)
            if ((qk_draws[k] & PR_SRC_BIT(t)) && pr_pool2_unbounded(&c->pool, t)) infinite = true;
        if (infinite) pr_periods(c, per);
    }
    pts_sort_unique(&out);
    Expr* res;
    if (!infinite) {
        res = pts_list(&out);
    } else {
        pts_representatives(&out, per);
        Expr* rules[3];
        size_t n = 0;
        rules[n++] = pr_rule("Points", pts_list(&out));
        rules[n++] = pr_rule("Infinite", expr_new_symbol(SYM_True));
        if (per[0] > 0 && per[1] > 0)
            rules[n++] = pr_rule("Period", mk2(SYM_List, expr_new_real(per[0]), expr_new_real(per[1])));
        res = pr_assoc(rules, n);
    }
    free(out.p);
    return res;
}

Expr* builtin_pr3_zero_curves(Expr* res) {
    return pr_call_2d(qk_name[QK_ZERO], res, pr_curve_one, QK_ZERO, true);
}
Expr* builtin_pr3_singular_curves(Expr* res) {
    return pr_call_2d(qk_name[QK_SINGULAR], res, pr_curve_one, QK_SINGULAR, true);
}
Expr* builtin_pr3_jumps(Expr* res) {
    return pr_call_2d(qk_name[QK_JUMPS], res, pr_curve_one, QK_JUMPS, true);
}
Expr* builtin_pr3_domain_boundaries(Expr* res) {
    return pr_call_2d(qk_name[QK_DOMAIN], res, pr_curve_one, QK_DOMAIN, true);
}

/* ------------------------------------------------------------------ */
/* Period, Symmetries                                                  */
/* ------------------------------------------------------------------ */

static Expr* pr_period2_one(PrCtx2* c, int kind) {
    (void)kind;
    return mk2(SYM_List, pr_period_expr(c->s, c->g, 0), pr_period_expr(c->s, c->g, 1));
}

Expr* builtin_pr3_period(Expr* res) {
    return pr_call_2d("Plot3D`EstimatePlotRange`Period", res, pr_period2_one, 0, false);
}

static Expr* pr_symmetries_one(PrCtx2* c, int kind) {
    if (kind < 0) return mk0_list();
    static const char* const name[2][3] = { { NULL, "EvenX", "OddX" }, { NULL, "EvenY", "OddY" } };
    Expr* a[3];
    size_t n = 0;
    for (int ax = 0; ax < 2; ax++) {
        int k = pr_parity_kind(c->s, &c->f, ax);
        if (k) a[n++] = expr_new_string(name[ax][k]);
    }
    if (pr_swap_symmetric(c->s, &c->f)) a[n++] = expr_new_string("Swap");
    return expr_new_function(expr_new_symbol(SYM_List), a, n);
}

Expr* builtin_pr3_symmetries(Expr* res) {
    return pr_call_2d("Plot3D`EstimatePlotRange`Symmetries", res, pr_symmetries_one, 0, false);
}

/* ------------------------------------------------------------------ */
/* CurvatureRegions                                                    */
/* ------------------------------------------------------------------ */

/* The surface as drawn: x and y scaled by the window's widths, z by its range
 * R and the box ratio 0.4 (Plot3D's BoxRatios {1, 1, 0.4}).  kappa is the
 * larger magnitude of the two principal curvatures in those units, from the
 * first and second fundamental forms of z = v(X, Y).  High / Low / Peaks as in
 * one variable: kappa >= max(3 median, 1), kappa <= 0.05 over at least 5% of
 * the window's area, the local maxima of kappa inside the high regions. */
#define PR_K2_N      61
#define PR_K2_BOX    0.4

static Expr* pr_box(double x0, double x1, double y0, double y1) {
    return mk2(SYM_List, mk2(SYM_List, expr_new_real(x0), expr_new_real(x1)),
               mk2(SYM_List, expr_new_real(y0), expr_new_real(y1)));
}

static int pr_dcmp2(const void* a, const void* b) { return dbl_cmp(a, b); }

static Expr* pr_curv2_one(PrCtx2* c, int kind) {
    Expr* rules[5];
    size_t nr = 0;
    if (kind < 0 || !c->pool.gx || !c->pool.gy) {
        rules[nr++] = pr_rule("High", mk0_list());
        rules[nr++] = pr_rule("Low", mk0_list());
        rules[nr++] = pr_rule("Peaks", mk0_list());
        return pr_assoc(rules, nr);
    }
    double r[4];
    pr_window_2d(c->s, c->g, &c->pool, r);
    PrHess h;
    pr_hess_open(c, &h);
    enum { N = PR_K2_N };
    double* kap = malloc(sizeof(double) * N * N);
    double* fv = malloc(sizeof(double) * N * N);
    unsigned char* def = calloc(N * N, 1);
    double Wx = r[1] - r[0], Wy = r[3] - r[2];
    int nf = 0;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            double p[2] = { r[0] + Wx * i / (N - 1), r[2] + Wy * j / (N - 1) }, v;
            if (prfn_eval(c->s, &c->f, p, &v)) fv[nf++] = v;
        }
    double R = 0;
    if (nf >= 10) {
        qsort(fv, (size_t)nf, sizeof(double), pr_dcmp2);
        R = fv[(int)(0.98 * (nf - 1))] - fv[(int)(0.02 * (nf - 1))];
        if (!(R > 0)) R = fv[nf - 1] - fv[0];
    }
    int nk = 0;
    for (int i = 0; i < N && R > 0; i++)
        for (int j = 0; j < N; j++) {
            double p[2] = { r[0] + Wx * i / (N - 1), r[2] + Wy * j / (N - 1) };
            double gx, gy, a, b, d;
            int q = i * N + j;
            if (!prfn_eval(c->s, &h.gx, p, &gx) || !prfn_eval(c->s, &h.gy, p, &gy)) continue;
            /* a partial free of the variables was not kept (a plane): 0 */
            if (!(h.gxx.body ? prfn_eval(c->s, &h.gxx, p, &a) : (a = 0, true))) continue;
            if (!(h.gxy.body ? prfn_eval(c->s, &h.gxy, p, &b) : (b = 0, true))) continue;
            if (!(h.gyy.body ? prfn_eval(c->s, &h.gyy, p, &d) : (d = 0, true))) continue;
            double s = PR_K2_BOX / R;
            double P = gx * Wx * s, Q = gy * Wy * s;
            double Lr = a * Wx * Wx * s, Mr = b * Wx * Wy * s, Nr = d * Wy * Wy * s;
            double E = 1 + P * P, F = P * Q, G = 1 + Q * Q, w = sqrt(1 + P * P + Q * Q);
            double L = Lr / w, M = Mr / w, Nn = Nr / w, D = E * G - F * F;
            double K = (L * Nn - M * M) / D, Hm = (E * Nn - 2 * F * M + G * L) / (2 * D);
            double disc = sqrt(fmax(Hm * Hm - K, 0.0));
            double k = fmax(fabs(Hm + disc), fabs(Hm - disc));
            if (!isfinite(k)) continue;
            kap[q] = k;
            def[q] = 1;
            fv[nk++] = k;
        }
    double med = 0;
    if (nk) {
        qsort(fv, (size_t)nk, sizeof(double), pr_dcmp2);
        med = fv[nk / 2];
    }
    double hth = fmax(3 * med, 1.0);
    if (pr_debug()) {
        double kmax = nk ? fv[nk - 1] : 0;
        fprintf(stderr, "[plotrange] curvature 2-D: window {%g, %g} x {%g, %g}, range %g, median %g, max %g\n",
                r[0], r[1], r[2], r[3], R, med, kmax);
    }
    PrPts peaks = { NULL, 0, 0 };
    Expr** hb = NULL;
    size_t hn = 0, hc = 0;
    Expr** lb = NULL;
    size_t ln = 0, lc = 0;
    if (R > 0) {
        int* lab = calloc(N * N, sizeof(int));
        int* stack = malloc(sizeof(int) * N * N);
        for (int pass = 0; pass < 2; pass++) {
            memset(lab, 0, sizeof(int) * N * N);
            for (int q0 = 0; q0 < N * N; q0++) {
#define INSET(q) (def[q] && (pass == 0 ? kap[q] >= hth : kap[q] <= 0.05))
                if (lab[q0] || !INSET(q0)) continue;
                int sp = 0, cnt = 0, i0 = N, i1 = -1, j0 = N, j1 = -1;
                stack[sp++] = q0;
                lab[q0] = 1;
                while (sp) {
                    int q = stack[--sp], i = q / N, j = q % N;
                    cnt++;
                    if (i < i0) i0 = i;
                    if (i > i1) i1 = i;
                    if (j < j0) j0 = j;
                    if (j > j1) j1 = j;
                    static const int di[4] = { 1, -1, 0, 0 }, dj[4] = { 0, 0, 1, -1 };
                    for (int e = 0; e < 4; e++) {
                        int a = i + di[e], b = j + dj[e];
                        if (a < 0 || b < 0 || a >= N || b >= N) continue;
                        int nq = a * N + b;
                        if (!lab[nq] && INSET(nq)) { lab[nq] = 1; stack[sp++] = nq; }
                    }
                }
#undef INSET
                double x0 = r[0] + Wx * i0 / (N - 1), x1 = r[0] + Wx * i1 / (N - 1);
                double y0 = r[2] + Wy * j0 / (N - 1), y1 = r[2] + Wy * j1 / (N - 1);
                if (pass == 0) {
                    if (hn == hc) { hc = hc ? 2 * hc : 8; hb = realloc(hb, sizeof(Expr*) * hc); }
                    hb[hn++] = pr_box(x0, x1, y0, y1);
                } else if (cnt >= 0.05 * N * N) {
                    if (ln == lc) { lc = lc ? 2 * lc : 8; lb = realloc(lb, sizeof(Expr*) * lc); }
                    lb[ln++] = pr_box(x0, x1, y0, y1);
                }
            }
        }
        /* peaks: local maxima (8 neighbours) among the high samples */
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                int q = i * N + j;
                if (!def[q] || kap[q] < hth) continue;
                bool mx = true;
                for (int a = i - 1; a <= i + 1 && mx; a++)
                    for (int b = j - 1; b <= j + 1; b++) {
                        if (a < 0 || b < 0 || a >= N || b >= N || (a == i && b == j)) continue;
                        int nq = a * N + b;
                        if (def[nq] && (kap[nq] > kap[q] || (kap[nq] == kap[q] && nq < q))) { mx = false; break; }
                    }
                if (mx) pts_push(&peaks, r[0] + Wx * i / (N - 1), r[2] + Wy * j / (N - 1), PR_SRC_NONE, 0.0);
            }
        free(lab);
        free(stack);
    } else {
        lb = malloc(sizeof(Expr*));
        lb[ln++] = pr_box(r[0], r[1], r[2], r[3]);
    }
    pts_sort_unique(&peaks);
    rules[nr++] = pr_rule("High", expr_new_function(expr_new_symbol(SYM_List), hb, hn));
    rules[nr++] = pr_rule("Low", expr_new_function(expr_new_symbol(SYM_List), lb, ln));
    rules[nr++] = pr_rule("Peaks", pts_list(&peaks));
    free(hb);
    free(lb);
    double per[2];
    pr_periods(c, per);
    if (per[0] > 0 && per[1] > 0) {
        rules[nr++] = pr_rule("Infinite", expr_new_symbol(SYM_True));
        rules[nr++] = pr_rule("Period", mk2(SYM_List, expr_new_real(per[0]), expr_new_real(per[1])));
    }
    free(peaks.p);
    free(kap);
    free(fv);
    free(def);
    pr_hess_close(&h);
    return pr_assoc(rules, nr);
}

Expr* builtin_pr3_curvature_regions(Expr* res) {
    return pr_call_2d("Plot3D`EstimatePlotRange`CurvatureRegions", res, pr_curv2_one, 0, true);
}
