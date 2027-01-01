/* plotrange_3d.c -- plot ranges for the 3-D plots:
 *
 *   ContourPlot3D`EstimatePlotRange[f | lhs == rhs | {...}, x, y, z]
 *   RegionPlot3D`EstimatePlotRange[pred, x, y, z]
 *   ParametricPlot3D`EstimatePlotRange[{x, y, z}, t] / [{x, y, z}, u, v]
 *
 * their feature routines, and the iterator-less ContourPlot3D / RegionPlot3D /
 * ParametricPlot3D forms (plot_auto_range_rewrite_kind, plotrange.c).
 *
 * The 2-D machinery generalised to a third variable: the same scope, guarded
 * evaluation, samplers, Solve readers, window selection (pr_select) and
 * safeguards, with the implicit curves of §14.3 becoming implicit surfaces
 * (extremes of x, y and z on the surface, singular points, points nearest
 * the origin, axis crossings, grid scans, the approach to an asymptotic
 * cone).  A space curve is ParametricPlot's curve estimator read over three
 * components (plus the helix: a period up to a translation); a surface is
 * the region parametrisation of §15.6, each point covered once.
 * Design: docs/design/plot_range_estimation.md §20. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "plot.h"
#include "plot_common.h"
#include "assoc.h"
#include "message.h"
#include "print.h"
#include "symtab.h"
#include "attr.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Parameters                                                          */
/* ------------------------------------------------------------------ */

#define P3_GRID_N       25      /* nodes per axis of a 3-D grid scan */
#define P3_SOLVE_SECS   0.04    /* each Solve of a surface system */
#define P3_BUDGET_SURF  1.0     /* seconds per surface, scaled */
#define P3_BUDGET       4.0     /* seconds per estimate, scaled */
#define P3_TRACE_M      48      /* polar nodes of a trace on a sphere (twice as many azimuthal) */

/* The feature points of a surface, by kind (below PR_SRC_N, as the curve
 * tags are). */
enum {
    PS_XEXT = 1,    /* extremes of x on the surface: h == h_y == h_z == 0     */
    PS_YEXT,        /* extremes of y: h == h_x == h_z == 0                    */
    PS_ZEXT,        /* extremes of z: h == h_x == h_y == 0                    */
    PS_SING,        /* singular points: h == grad h == 0                      */
    PS_NEAR,        /* nearest / farthest from the origin: grad h || (x, y, z) */
    PS_AXIS,        /* crossings of the axes                                  */
    PS_GRID,        /* the extreme crossings of the finest grid holding it    */
    PS_INTER,       /* extremes of the intersection curve of two surfaces     */
    PS_CRIT         /* critical points of a function                          */
};

/* ------------------------------------------------------------------ */
/* Points in space                                                     */
/* ------------------------------------------------------------------ */

typedef struct { double p[3]; double tol; unsigned char tag; } P3Pt;
typedef struct { P3Pt* v; size_t n, cap; } P3Pts;

static void p3_push(P3Pts* P, const double p[3], unsigned char tag, double tol) {
    if (!isfinite(p[0]) || !isfinite(p[1]) || !isfinite(p[2]) || P->n >= PR_MAX_FEATURES) return;
    if (P->n == P->cap) {
        P->cap = P->cap ? 2 * P->cap : 32;
        P->v = realloc(P->v, sizeof(P3Pt) * P->cap);
    }
    memcpy(P->v[P->n].p, p, sizeof(double) * 3);
    P->v[P->n].tol = tol;
    P->v[P->n].tag = tag;
    P->n++;
}

static int p3_cmp(const void* a, const void* b) {
    const P3Pt* x = a;
    const P3Pt* y = b;
    for (int i = 0; i < 3; i++) {
        if (x->p[i] < y->p[i]) return -1;
        if (x->p[i] > y->p[i]) return 1;
    }
    return 0;
}

/* Sort, snap near-zero coordinates, drop near duplicates (within the larger
 * of 1e-7 relative and the placement tolerances). */
static double p3_mag(const double p[3]) {
    return fmax(fabs(p[0]), fmax(fabs(p[1]), fabs(p[2])));
}

static void p3_sort_unique(P3Pts* P) {
    /* relative to the points' own scale, not to 1: a sphere of radius 1e-10
     * keeps its extremes apart */
    double set = 0;
    for (size_t i = 0; i < P->n; i++) set = fmax(set, p3_mag(P->v[i].p));
    for (size_t i = 0; i < P->n; i++) {
        double sc = fmax(p3_mag(P->v[i].p), 1e-3 * set);
        for (int k = 0; k < 3; k++)
            if (fabs(P->v[i].p[k]) < 1e-10 * sc) P->v[i].p[k] = 0.0;
    }
    if (P->n > 1) qsort(P->v, P->n, sizeof(P3Pt), p3_cmp);
    size_t m = 0;
    for (size_t i = 0; i < P->n; i++) {
        bool dup = false;
        for (size_t j = 0; j < m && !dup; j++) {
            double d = 0, sc = fmax(p3_mag(P->v[i].p), p3_mag(P->v[j].p));
            for (int k = 0; k < 3; k++) d = fmax(d, fabs(P->v[i].p[k] - P->v[j].p[k]));
            if (d <= fmax(1e-7 * sc, fmin(P->v[i].tol, P->v[j].tol) * 0.5)) dup = true;
        }
        if (!dup) P->v[m++] = P->v[i];
    }
    P->n = m;
}

static Expr* p3_point_expr(const double p[3]) {
    return mk3(SYM_List, expr_new_real(p[0]), expr_new_real(p[1]), expr_new_real(p[2]));
}

/* The points as a List of {x, y, z} (sorted, unique). */
static Expr* p3_list(P3Pts* P) {
    p3_sort_unique(P);
    Expr** a = malloc(sizeof(Expr*) * (P->n ? P->n : 1));
    for (size_t i = 0; i < P->n; i++) a[i] = p3_point_expr(P->v[i].p);
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, P->n);
    free(a);
    return l;
}

static double p3_norm(const double v[3]) {
    return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

/* ------------------------------------------------------------------ */
/* Sampling and solving in three variables                             */
/* ------------------------------------------------------------------ */

static bool p3_at(PrScope* s, const PrFn* f, const double p[3], double* v) {
    return prfn_eval(s, f, p, v);
}

/* Is the function identically zero (at seven scattered points)? */
static bool p3_zero_everywhere(PrScope* s, const PrFn* f) {
    static const double q[7][3] = { { 0.37, 1.13, -0.71 }, { 1.71, -0.52, 0.29 }, { -2.9, 3.3, 1.7 },
                                    { 0.11, -2.4, -3.1 }, { 4.7, 0.83, 2.2 }, { -0.62, -0.29, 0.53 },
                                    { 7.3, -5.1, -1.3 } };
    int n = 0;
    for (int i = 0; i < 7; i++) {
        double v;
        if (!p3_at(s, f, q[i], &v)) continue;
        if (fabs(v) > 1e-12) return false;
        n++;
    }
    return n >= 3;
}

/* The points of a Solve / NSolve answer: each solution giving a numeric
 * value to all three variables (a family expanded at C[_] = -2 .. 2, marking
 * *family); a solution that leaves a variable free is a curve or a sheet of
 * solutions and pins no point. */
static bool p3_read_points(PrScope* s, const Expr* r, unsigned char tag, P3Pts* out, bool* family) {
    if (head_name(r) != SYM_List) return false;
    size_t nsol = r->data.function.arg_count;
    if (nsol > PR_MAX_SOLUTIONS) nsol = PR_MAX_SOLUTIONS;
    for (size_t i = 0; i < nsol; i++) {
        const Expr* sol = r->data.function.args[i];
        if (head_name(sol) != SYM_List) continue;
        const Expr* val[3] = { NULL, NULL, NULL };
        for (size_t j = 0; j < sol->data.function.arg_count; j++) {
            const Expr* rule = sol->data.function.args[j];
            if (head_name(rule) != SYM_Rule || rule->data.function.arg_count != 2) continue;
            for (size_t k = 0; k < 3; k++)
                if (sym_is(rule->data.function.args[0], s->vars[k]->data.symbol.name))
                    val[k] = rule->data.function.args[1];
        }
        if (!val[0] || !val[1] || !val[2]) continue;
        bool fam = pr_has_C(val[0]) || pr_has_C(val[1]) || pr_has_C(val[2]);
        if (fam) {
            if (family) *family = true;
            for (int64_t c = -2; c <= 2; c++) {
                double p[3];
                for (int k = 0; k < 3; k++) p[k] = pr_family_at(s, val[k], c, 0);
                p3_push(out, p, tag, 0.0);
            }
            continue;
        }
        double p[3];
        bool ok = true;
        for (int k = 0; k < 3 && ok; k++) {
            const Expr* v = val[k];
            if (head_name(v) == SYM_ConditionalExpression && v->data.function.arg_count == 2)
                v = v->data.function.args[0];
            if (pr_mentions_any(s, v) || !numericize_bound((Expr*)v, &p[k])) ok = false;
        }
        if (ok) p3_push(out, p, tag, 0.0);
    }
    return true;
}

/* Solve a system (a List of expressions, each == 0; owned) over the reals in
 * the three variables, NSolve on the box |x|, |y|, |z| < 100 when Solve
 * declines; the solutions as points tagged `tag`. */
static void p3_solve(PrScope* s, Expr* eqs, unsigned char tag, P3Pts* out, bool* family, double secs) {
    size_t n = eqs->data.function.arg_count;
    bool ok = n > 0;
    for (size_t i = 0; i < n; i++) if (!pr_solvable(eqs->data.function.args[i])) ok = false;
    if (!ok || pr_expired(s)) { expr_free(eqs); return; }
    Expr** es = malloc(sizeof(Expr*) * (n + 3));
    for (size_t i = 0; i < n; i++)
        es[i] = mk2(SYM_Equal, expr_copy(eqs->data.function.args[i]), expr_new_integer(0));
    Expr* sys = expr_new_function(expr_new_symbol(SYM_List), es, n);
    Expr* vl = mk3(SYM_List, expr_copy(s->vars[0]), expr_copy(s->vars[1]), expr_copy(s->vars[2]));
    Expr* r = pr_guarded(s, mk3(SYM_Solve, expr_copy(sys), expr_copy(vl), expr_new_symbol(SYM_Reals)), secs);
    bool got = r && p3_read_points(s, r, tag, out, family);
    expr_free(r);
    if (!got && !pr_expired(s)) {
        for (size_t i = 0; i < n; i++)
            es[i] = mk2(SYM_Equal, expr_copy(eqs->data.function.args[i]), expr_new_integer(0));
        for (int k = 0; k < 3; k++)
            es[n + k] = mk3(SYM_Less, expr_new_integer(-100), expr_copy(s->vars[k]), expr_new_integer(100));
        Expr* sys2 = expr_new_function(expr_new_symbol(SYM_List), es, n + 3);
        r = pr_guarded(s, mk3(SYM_NSolve, sys2, expr_copy(vl), expr_new_symbol(SYM_Reals)), secs * 0.6);
        if (r) p3_read_points(s, r, tag, out, NULL);
        expr_free(r);
    }
    free(es);
    expr_free(sys);
    expr_free(vl);
    expr_free(eqs);
}

/* ------------------------------------------------------------------ */
/* Implicit surfaces h(x, y, z) == 0                                    */
/* ------------------------------------------------------------------ */

typedef struct {
    Expr*  h;            /* owned: the surface is h == 0 */
    Expr*  d[3];         /* owned partials (NULL: none) */
    Expr*  num;          /* owned: Numerator[Together[h]] (NULL: h itself) */
    PrFn   f, fd[3], fn; /* h, its partials, the numerator (the far scans) */
    P3Pts  pts;          /* feature points, tagged PS_* */
    bool   family;       /* a Solve family: infinitely many features */
    bool   unbounded;    /* the surface leaves every grid */
    bool   any;          /* real points were found */
    double per[3];       /* periods (0: none) */
} PsSurf;

/* The gradient of h at p from the symbolic partials; false when not all
 * three are defined. */
static bool ps_grad(PrScope* s, const PsSurf* c, const double p[3], double g[3]) {
    for (int k = 0; k < 3; k++) {
        if (!c->fd[k].body) return false;
        if (!p3_at(s, &c->fd[k], p, &g[k])) return false;
    }
    return true;
}

/* Is the gradient at p negligible beside its size a little way off (a
 * singular point: the vertex of a cone, a crossing of two sheets)? */
static bool ps_singular_at(PrScope* s, const PsSurf* c, const double p[3]) {
    double g[3];
    if (!ps_grad(s, c, p, g)) return false;
    double g0 = p3_norm(g), g1 = 0, d = 1e-3 * fmax(1.0, p3_norm(p));
    for (int k = 0; k < 6; k++) {
        double q[3] = { p[0], p[1], p[2] }, a[3];
        q[k / 2] += (k % 2 ? -d : d);
        if (ps_grad(s, c, q, a)) g1 = fmax(g1, p3_norm(a));
    }
    return g1 > 0 && g0 <= 1e-6 * g1;
}

/* The Hessian of h at p (central differences of the symbolic partials) and
 * its gradient; false when not defined there. */
static bool ps_hessian(PrScope* s, const PsSurf* c, const double p[3], double H[3][3], double g[3]) {
    if (!ps_grad(s, c, p, g)) return false;
    double d = 1e-4 * fmax(1.0, p3_norm(p));
    for (int j = 0; j < 3; j++) {
        double qp[3] = { p[0], p[1], p[2] }, qm[3] = { p[0], p[1], p[2] }, a[3], b[3];
        qp[j] += d;
        qm[j] -= d;
        if (!ps_grad(s, c, qp, a) || !ps_grad(s, c, qm, b)) return false;
        for (int i = 0; i < 3; i++) H[i][j] = (a[i] - b[i]) / (2 * d);
    }
    for (int i = 0; i < 3; i++)
        for (int j = i + 1; j < 3; j++) H[i][j] = H[j][i] = 0.5 * (H[i][j] + H[j][i]);
    return true;
}

/* The larger principal curvature of h == 0 at the regular point p (the
 * Hessian restricted to the tangent plane, over |grad h|); 0 when unknown. */
static double ps_curvature(PrScope* s, const PsSurf* c, const double p[3]) {
    double H[3][3], g[3];
    if (!ps_hessian(s, c, p, H, g)) return 0;
    double gn = p3_norm(g);
    if (!(gn > 0)) return 0;
    double n[3] = { g[0] / gn, g[1] / gn, g[2] / gn };
    /* a tangent basis: n x e_k for the axis least aligned with n */
    int k = 0;
    for (int i = 1; i < 3; i++) if (fabs(n[i]) < fabs(n[k])) k = i;
    double e[3] = { 0, 0, 0 };
    e[k] = 1;
    double t1[3] = { n[1] * e[2] - n[2] * e[1], n[2] * e[0] - n[0] * e[2], n[0] * e[1] - n[1] * e[0] };
    double l1 = p3_norm(t1);
    for (int i = 0; i < 3; i++) t1[i] /= l1;
    double t2[3] = { n[1] * t1[2] - n[2] * t1[1], n[2] * t1[0] - n[0] * t1[2], n[0] * t1[1] - n[1] * t1[0] };
    double A[2][2];
    const double* t[2] = { t1, t2 };
    for (int a = 0; a < 2; a++)
        for (int b = 0; b < 2; b++) {
            double v = 0;
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++) v += t[a][i] * H[i][j] * t[b][j];
            A[a][b] = v / gn;
        }
    double tr = 0.5 * (A[0][0] + A[1][1]);
    double disc = sqrt(0.25 * (A[0][0] - A[1][1]) * (A[0][0] - A[1][1]) + A[0][1] * A[0][1]);
    return fmax(fabs(tr + disc), fabs(tr - disc));
}

/* Bisect a sign change of f along p -> q (f(p), f(q) of strict opposite
 * signs); true with the crossing in out[] when |f| shrinks (not a pole). */
static bool ps_bisect(PrScope* s, const PrFn* f, const double p0[3], double hp, const double q0[3],
                      double hq, int iters, double out[3]) {
    double p[3], q[3], ha = hp, hb = hq;
    memcpy(p, p0, sizeof p);
    memcpy(q, q0, sizeof q);
    for (int it = 0; it < iters; it++) {
        double m[3] = { 0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2]) }, hm;
        if (!p3_at(s, f, m, &hm)) return false;
        if (hm == 0) { memcpy(p, m, sizeof m); memcpy(q, m, sizeof m); ha = hb = 0; break; }
        if ((hm > 0) == (ha > 0)) { memcpy(p, m, sizeof m); ha = hm; }
        else { memcpy(q, m, sizeof m); hb = hm; }
    }
    if (fmin(fabs(ha), fabs(hb)) > fmax(fabs(hp), fabs(hq))) return false;   /* a pole */
    for (int k = 0; k < 3; k++) out[k] = 0.5 * (p[k] + q[k]);
    return true;
}

/* A grid edge with a crossing of the field: its ends and values. */
typedef struct { double a[3], b[3], va, vb, x[3]; bool set; } P3Edge;

/* The surface on the grids [-S, S]^3, S = 1, 10, 100 (P3_GRID_N nodes per
 * axis): every sign change along a grid edge is a crossing (placed by linear
 * interpolation; one across which |h| grows at the midpoint is a pole and
 * dropped).  The finest grid whose crossings all stay clear of its faces
 * holds the whole surface: its six extreme crossings, bisected, become
 * features (placed to the grid step).  A surface reaching the faces of every
 * grid is unbounded.  Along an axis in which h is periodic the grid spans
 * two periods and its faces do not count. */
static void ps_grid(PrScope* s, PsSurf* c) {
    enum { N = P3_GRID_N };
    static const double scales[3] = { 1.0, 10.0, 100.0 };
    if (c->per[0] > 0 && c->per[1] > 0 && c->per[2] > 0) return;
    double* v = malloc(sizeof(double) * N * N * N);
    unsigned char* d = malloc(N * N * N);
    bool done_loc = false, any = false, reached = false;
    for (int k = 0; k < 3 && !pr_expired(s); k++) {
        double S[3], hs[3];
        for (int a = 0; a < 3; a++) {
            S[a] = c->per[a] > 0 ? c->per[a] : scales[k];
            hs[a] = 2 * S[a] / (N - 1);
        }
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                for (int l = 0; l < N; l++) {
                    double p[3] = { -S[0] + hs[0] * i, -S[1] + hs[1] * j, -S[2] + hs[2] * l };
                    size_t id = ((size_t)i * N + j) * N + l;
                    d[id] = p3_at(s, &c->f, p, &v[id]);
                }
        if (pr_expired(s)) break;
        P3Edge ext[6];
        memset(ext, 0, sizeof ext);
        int cnt = 0;
        bool edge = false;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                for (int l = 0; l < N; l++)
                    for (int dir = 0; dir < 3; dir++) {
                        int i2 = i + (dir == 0), j2 = j + (dir == 1), l2 = l + (dir == 2);
                        if (i2 >= N || j2 >= N || l2 >= N) continue;
                        size_t ia = ((size_t)i * N + j) * N + l, ib = ((size_t)i2 * N + j2) * N + l2;
                        if (!d[ia] || !d[ib]) continue;
                        double va = v[ia], vb = v[ib];
                        bool cross = (va > 0 && vb < 0) || (va < 0 && vb > 0);
                        if (!cross && !(va == 0 && dir == 0)) continue;
                        double pa[3] = { -S[0] + hs[0] * i, -S[1] + hs[1] * j, -S[2] + hs[2] * l };
                        double pb[3] = { -S[0] + hs[0] * i2, -S[1] + hs[1] * j2, -S[2] + hs[2] * l2 };
                        double x[3];
                        if (cross) {
                            double t = va / (va - vb), hm;
                            for (int a = 0; a < 3; a++) x[a] = pa[a] + t * (pb[a] - pa[a]);
                            double mid[3] = { 0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2]) };
                            if (!p3_at(s, &c->f, mid, &hm) || fabs(hm) > fmax(fabs(va), fabs(vb))) continue;
                        } else {
                            memcpy(x, pa, sizeof x);
                        }
                        for (int e = 0; e < 6; e++) {
                            int ax = e / 2;
                            bool better = !ext[e].set || (e % 2 == 0 ? x[ax] < ext[e].x[ax] : x[ax] > ext[e].x[ax]);
                            if (!better) continue;
                            ext[e].set = true;
                            memcpy(ext[e].a, pa, sizeof pa);
                            memcpy(ext[e].b, pb, sizeof pb);
                            memcpy(ext[e].x, x, sizeof x);
                            ext[e].va = va;
                            ext[e].vb = cross ? vb : va;
                        }
                        cnt++;
                        for (int ax = 0; ax < 3; ax++)
                            if (!(c->per[ax] > 0) && fabs(x[ax]) > S[ax] - hs[ax]) edge = true;
                    }
        if (cnt) any = true;
        if (pr_debug()) fprintf(stderr, "[plotrange3d] grid %g: %d crossings%s\n", scales[k], cnt, edge ? ", at the faces" : "");
        if (cnt && !edge && !done_loc) {
            done_loc = true;
            double tol = fmax(hs[0], fmax(hs[1], hs[2]));
            for (int e = 0; e < 6; e++) {
                if (!ext[e].set || c->per[e / 2] > 0) continue;
                double x[3];
                memcpy(x, ext[e].x, sizeof x);
                if (ext[e].va != ext[e].vb) ps_bisect(s, &c->f, ext[e].a, ext[e].va, ext[e].b, ext[e].vb, 30, x);
                p3_push(&c->pts, x, PS_GRID, tol);
            }
        }
        if (cnt && edge) reached = true;
    }
    /* reaching the faces of a grid and held by none: unbounded (the wide
     * grid may miss it altogether: 1/x + 1/y + 1/z == 1 hugs the coordinate
     * planes between its nodes) */
    if (reached && !done_loc && !pr_expired(s)) c->unbounded = true;
    if (any) c->any = true;
    free(v);
    free(d);
}

/* Open a surface h == 0 (h owned) and find its features. */
static void ps_open(PrScope* s, Expr* h, PsSurf* c) {
    memset(c, 0, sizeof *c);
    c->h = h;
    prfn_init(&c->f, s, h);
    for (int k = 0; k < 3; k++) {
        c->d[k] = pr_derivative(s, h, s->vars[k]);
        prfn_init(&c->fd[k], s, c->d[k]);
    }
    /* the far scans read the numerator of Together[h] (as the curves do) */
    Expr* num = pr_guarded(s, mk1(SYM_Numerator, mk1(SYM_Together, expr_copy(h))), 0.05);
    if (num && pr_mentions_any(s, num) && !expr_eq(num, h)
        && pr_leaf_count(num, PR_MAX_LEAVES + 1) <= PR_MAX_LEAVES) {
        c->num = num;
        prfn_init(&c->fn, s, num);
    } else {
        expr_free(num);
        prfn_init(&c->fn, s, h);
    }
    for (int a = 0; a < 3; a++) {
        bool quasi = false;
        c->per[a] = mentions(h, s->vars[a]) ? pr_period_q(s, h, (size_t)a, &quasi) : 0;
        if (quasi) c->per[a] = 0;
    }
    /* the extremes of each coordinate: h == 0 with the other two partials 0
     * (the normal along that axis); a partial that vanishes identically (the
     * cylinder x^2 + y^2 == 1 along z) gives none */
    bool zero[3];
    for (int k = 0; k < 3; k++) zero[k] = !c->d[k] || p3_zero_everywhere(s, &c->fd[k]);
    for (int a = 0; a < 3 && !pr_expired(s); a++) {
        int b = (a + 1) % 3, e = (a + 2) % 3;
        /* a vanishing partial leaves a coordinate free: the "extreme" is a
         * line of the surface, and NSolve would invent a point on it */
        if (zero[a] || zero[b] || zero[e]) continue;
        p3_solve(s, mk3(SYM_List, expr_copy(h), expr_copy(c->d[b]), expr_copy(c->d[e])),
                 (unsigned char)(PS_XEXT + a), &c->pts, &c->family, P3_SOLVE_SECS);
    }
    /* singular points among them */
    size_t nb = c->pts.n;
    for (size_t i = 0; i < nb; i++)
        if (ps_singular_at(s, c, c->pts.v[i].p)) p3_push(&c->pts, c->pts.v[i].p, PS_SING, 0.0);
    /* the points nearest to (and farthest from) the origin: grad h parallel
     * to (x, y, z), its cross product with it 0 (the vertices of x y z == 1);
     * skipped when that holds identically (a sphere about the origin) */
    if (c->d[0] && c->d[1] && c->d[2] && !pr_expired(s)) {
        Expr* cr[3];
        bool all_zero = true;
        for (int a = 0; a < 3; a++) {
            int b = (a + 1) % 3, e = (a + 2) % 3;
            cr[a] = pr_eval(s, mk2(SYM_Plus, mk2(SYM_Times, expr_copy(s->vars[b]), expr_copy(c->d[e])),
                                   mk2(SYM_Times, expr_new_integer(-1),
                                       mk2(SYM_Times, expr_copy(s->vars[e]), expr_copy(c->d[b])))));
            PrFn fr;
            prfn_init(&fr, s, cr[a]);
            if (cr[a] && !p3_zero_everywhere(s, &fr)) all_zero = false;
            prfn_free(&fr);
        }
        if (!cr[0] || !cr[1] || !cr[2]) all_zero = true;
        if (!all_zero) {
            Expr* sys[4] = { expr_copy(h), cr[0], cr[1], cr[2] };
            p3_solve(s, expr_new_function(expr_new_symbol(SYM_List), sys, 4), PS_NEAR, &c->pts, &c->family,
                     P3_SOLVE_SECS);
        } else {
            for (int a = 0; a < 3; a++) expr_free(cr[a]);
        }
    }
    /* the crossings of the axes */
    for (int a = 0; a < 3 && !pr_expired(s); a++) {
        Expr* sec = expr_copy(h);
        for (int b = 0; b < 3 && sec; b++)
            if (b != a) sec = pr_replace_body(s, sec, mk2(SYM_Rule, expr_copy(s->vars[b]), expr_new_integer(0)));
        if (sec && mentions(sec, s->vars[a])) {
            DVec z = DV_INIT;
            bool u = false;
            pr_solve_1d(s, sec, s->vars[a], &z, &u);
            for (size_t i = 0; i < z.n && i < 64; i++) {
                double p[3] = { 0, 0, 0 };
                p[a] = z.v[i];
                p3_push(&c->pts, p, PS_AXIS, 0.0);
            }
            if (u) c->family = true;
            free(z.v);
        }
        expr_free(sec);
    }
    ps_grid(s, c);
    if (c->pts.n) c->any = true;
    if (pr_debug())
        fprintf(stderr, "[plotrange3d] surface: %zu points, unbounded %d, family %d, periods %g %g %g\n",
                c->pts.n, c->unbounded, c->family, c->per[0], c->per[1], c->per[2]);
}

static void ps_close(PsSurf* c) {
    prfn_free(&c->f);
    prfn_free(&c->fn);
    for (int k = 0; k < 3; k++) {
        prfn_free(&c->fd[k]);
        expr_free(c->d[k]);
    }
    expr_free(c->num);
    expr_free(c->h);
    free(c->pts.v);
    memset(c, 0, sizeof *c);
}

/* The extremes of the intersection curve of two surfaces: h1 == h2 == 0
 * with the curve's tangent grad h1 x grad h2 normal to an axis. */
static void ps_intersections(PrScope* s, const PsSurf* a, const PsSurf* b, P3Pts* out) {
    for (int k = 0; k < 3 && !pr_expired(s); k++) {
        int i = (k + 1) % 3, j = (k + 2) % 3;
        if (!a->d[i] || !a->d[j] || !b->d[i] || !b->d[j]) continue;
        Expr* tk = pr_eval(s, mk2(SYM_Plus, mk2(SYM_Times, expr_copy(a->d[i]), expr_copy(b->d[j])),
                                  mk2(SYM_Times, expr_new_integer(-1),
                                      mk2(SYM_Times, expr_copy(a->d[j]), expr_copy(b->d[i])))));
        if (!tk || !pr_mentions_any(s, tk)) {
            /* the tangent's k component is a nonzero constant (no extreme)
             * or identically 0 (the curve lies in a plane k = const: solve
             * without it, which pins nothing) */
            expr_free(tk);
            continue;
        }
        p3_solve(s, mk3(SYM_List, expr_copy(a->h), expr_copy(b->h), tk), PS_INTER, out, NULL, P3_SOLVE_SECS);
    }
}

/* ------------------------------------------------------------------ */
/* The approach to an asymptotic cone                                  */
/* ------------------------------------------------------------------ */

/* The trace of the surface on the sphere of radius rho, scaled to the unit
 * sphere: the crossings of the field (its numerator) along the lines of a
 * P3_TRACE_M x 2 P3_TRACE_M grid in the polar and azimuthal angles, each
 * bisected in the angles (a feature of the trace smaller than the grid step
 * -- the cylinder's circles of angular radius 1/rho about the poles -- is
 * placed where it is); a zero of the numerator where h is undefined is not
 * on the surface.  A sphere, not a cube: a cone meets a cube along its edges
 * (x^2 + y^2 == z^2 touches the face x = rho only at its edge), where the
 * trace degenerates. */
static bool ps_sphere_at(PrScope* s, const PrFn* f, double rho, double th, double ph, double* v) {
    double p[3] = { rho * sin(th) * cos(ph), rho * sin(th) * sin(ph), rho * cos(th) };
    return p3_at(s, f, p, v);
}

static void ps_trace(PrScope* s, const PsSurf* c, double rho, P3Pts* out) {
    enum { MT = P3_TRACE_M, MP = 2 * P3_TRACE_M };
    double* v = malloc(sizeof(double) * (MT + 1) * MP);
    unsigned char* d = malloc((size_t)(MT + 1) * MP);
    for (int i = 0; i <= MT; i++)
        for (int j = 0; j < MP; j++)
            d[i * MP + j] = ps_sphere_at(s, &c->fn, rho, M_PI * i / MT, 2 * M_PI * j / MP, &v[i * MP + j]);
    for (int i = 0; i <= MT && !pr_expired(s); i++)
        for (int j = 0; j < MP; j++)
            for (int dir = 0; dir < 2; dir++) {
                int i2 = i + (dir == 0), j2 = dir == 1 ? j + 1 : j;
                if (i2 > MT || (dir == 1 && (i == 0 || i == MT))) continue;   /* the poles are points */
                int ia = i * MP + j, ib = i2 * MP + (j2 % MP);
                if (!d[ia] || !d[ib]) continue;
                double va = v[ia], vb = v[ib];
                double ta = M_PI * i / MT, pa = 2 * M_PI * j / MP;
                double tb = M_PI * i2 / MT, pb = 2 * M_PI * j2 / MP;
                if ((va > 0 && vb < 0) || (va < 0 && vb > 0)) {
                    double fa = va;
                    for (int it = 0; it < 32; it++) {
                        double tm = 0.5 * (ta + tb), pm = 0.5 * (pa + pb), vm;
                        if (!ps_sphere_at(s, &c->fn, rho, tm, pm, &vm)) break;
                        if (vm == 0) { ta = tb = tm; pa = pb = pm; break; }
                        if ((vm > 0) == (fa > 0)) { ta = tm; pa = pm; fa = vm; }
                        else { tb = tm; pb = pm; }
                    }
                } else if (!(va == 0 && dir == 0)) {
                    continue;
                }
                double th = 0.5 * (ta + tb), ph = 0.5 * (pa + pb), hv;
                double q[3] = { sin(th) * cos(ph), sin(th) * sin(ph), cos(th) };
                if (c->num && !ps_sphere_at(s, &c->f, rho, th, ph, &hv)) continue;
                p3_push(out, q, 0, 0.0);
            }
    free(v);
    free(d);
}

#define P3_CONE_FAR 1e6   /* the radius at which the surface stands for its cone */

/* The distance of the surface at radius rho from its asymptotic cone: rho
 * times the largest angular distance of a point q of its trace (ps_trace)
 * from the surface's trace at radius R = P3_CONE_FAR, read to first order as
 * |h(R q)| / (R |grad h(R q)|) -- a distance to the far zero set itself, not
 * to a sampling of it, whose grid would put a floor of half a step under
 * every distance.  INFINITY when the trace is empty or no point of it reads
 * at R. */
static double ps_cone_distance(PrScope* s, const PsSurf* c, double rho) {
    P3Pts t = { NULL, 0, 0 };
    ps_trace(s, c, rho, &t);
    double H = 0;
    size_t used = 0;
    for (size_t i = 0; i < t.n; i++) {
        double p[3], v, g[3];
        for (int k = 0; k < 3; k++) p[k] = P3_CONE_FAR * t.v[i].p[k];
        if (!p3_at(s, &c->f, p, &v) || !ps_grad(s, c, p, g)) continue;
        double gn = p3_norm(g);
        double dq = v == 0 ? 0 : gn > 0 ? fabs(v) / (P3_CONE_FAR * gn) : INFINITY;
        if (dq > H) H = dq;
        used++;
    }
    free(t.v);
    if (used == 0 || 2 * used < t.n) return INFINITY;
    return rho * H;
}

/* Does the unbounded surface approach an asymptotic cone through the origin
 * -- its distance d(rho) from the cone falling toward 0 over rho = 10^2,
 * 10^3, 10^4 (the hyperboloid x^2 + y^2 - z^2 == 1, x y z == 1; not a
 * paraboloid, whose distance grows, nor a cylinder or a plane off the
 * origin, whose distance stays)?  Then *radius is the innermost rho <= 100
 * from which on the surface stays within 5% of the window's width 2 rho of
 * the cone.  False when there is no such cone (or the surface is the cone
 * itself: nothing to approach). */
static bool ps_cone(PrScope* s, const PsSurf* c, double* radius) {
    if (!c->fd[0].body || !c->fd[1].body || !c->fd[2].body || pr_expired(s)) return false;
    double d2 = ps_cone_distance(s, c, 1e2);
    double d3 = ps_cone_distance(s, c, 1e3);
    double d4 = ps_cone_distance(s, c, 1e4);
    if (pr_debug()) fprintf(stderr, "[plotrange3d] cone distances %g %g %g\n", d2, d3, d4);
    bool itself = d2 <= 1e-9 * 1e2 && d3 <= 1e-9 * 1e3;
    if (itself || !isfinite(d2) || !isfinite(d3) || !isfinite(d4) || !(d3 < 0.7 * d2) || !(d4 < 0.7 * d3)
        || !(d2 <= 0.1 * 1e2))
        return false;
    double rho = 1e2, last = 1e2;
    while (rho > 1e-2 && !pr_expired(s)) {
        double next = rho / 1.2;
        double dn = ps_cone_distance(s, c, next);
        if (!(dn <= 0.1 * next)) break;
        last = rho = next;
    }
    *radius = last;
    return true;
}

/* ------------------------------------------------------------------ */
/* Window selection                                                    */
/* ------------------------------------------------------------------ */

typedef struct {
    P3Pts  pts;          /* the feature points */
    double per[3];       /* common periods (0: none) */
    bool   unbounded;    /* some surface (or the region) is unbounded */
    bool   whole;        /* a bounded region: keep every point (no outliers) */
    double pad;          /* the margin, a fraction of the hull */
} P3Feat;

static void p3_round_axis(double* lo, double* hi) {
    double step = gfx_nice_step(*hi - *lo, 20);
    *lo = pc_tidy(floor(*lo / step + 1e-9) * step);
    *hi = pc_tidy(ceil(*hi / step - 1e-9) * step);
}

static void p3_default(double r[6]) {
    for (int a = 0; a < 3; a++) {
        r[2 * a] = -PR_DEFAULT_HALF;
        r[2 * a + 1] = PR_DEFAULT_HALF;
    }
}

/* Make the non-periodic axes a cube, each keeping its centre. */
static void p3_cube(double r[6], const bool periodic[3]) {
    double w = 0;
    for (int a = 0; a < 3; a++) if (!periodic[a]) w = fmax(w, r[2 * a + 1] - r[2 * a]);
    for (int a = 0; a < 3; a++) {
        if (periodic[a]) continue;
        double cc = 0.5 * (r[2 * a] + r[2 * a + 1]);
        r[2 * a] = cc - w / 2;
        r[2 * a + 1] = cc + w / 2;
    }
}

/* The scale about a lone feature: eight radii of the larger principal
 * curvature at a regular point of a surface (the paraboloid z == x^2 + y^2 at
 * its vertex: radius 1/2, half-width 4), capped at the default half-width;
 * 0 when none applies. */
static double p3_single_scale(PrScope* s, const P3Feat* F, PsSurf* sv, int n) {
    double best = 0;
    for (int i = 0; i < n; i++)
        for (size_t k = 0; k < F->pts.n; k++) {
            double v;
            const double* p = F->pts.v[k].p;
            if (!p3_at(s, &sv[i].f, p, &v) || fabs(v) > 1e-8 * (1 + fabs(p[0]) + fabs(p[1]) + fabs(p[2])))
                continue;
            if (ps_singular_at(s, &sv[i], p)) continue;
            double kap = ps_curvature(s, &sv[i], p);
            if (kap > 0) best = fmax(best, fmin(PR_DEFAULT_HALF, 8 / kap));
        }
    return best;
}

/* The window from the feature points: per axis the hull (far outliers
 * dropped as Plot does; a bounded region keeps all), with the margin; a lone
 * feature gets the curvature scale (`single`; 2 without one); a periodic
 * axis two periods; an axis without features the widest other's width. */
static bool p3_window(const P3Feat* F, double single, double r[6], bool periodic[3]) {
    bool have[3] = { false, false, false }, lone[3] = { false, false, false };
    double at[3] = { 0, 0, 0 };
    for (int a = 0; a < 3; a++) {
        periodic[a] = false;
        if (F->per[a] > 0) {
            r[2 * a] = -F->per[a];
            r[2 * a + 1] = F->per[a];
            have[a] = periodic[a] = true;
            continue;
        }
        DVec v = DV_INIT;
        for (size_t i = 0; i < F->pts.n; i++) dv_push(&v, F->pts.v[i].p[a]);
        pr_sort_unique(&v);
        PrHull hl;
        double lo, hi;
        bool sel;
        if (F->whole && v.n > 0) {
            hl.a = v.v[0];
            hl.b = v.v[v.n - 1];
            hl.bounded = true;
            sel = true;
        } else {
            sel = pr_select(&v, false, 6, 0, &lo, &hi, &hl);
        }
        if (sel && hl.bounded) {
            double W = hl.b - hl.a;
            if (W <= 1e-9 * fmax(1.0, fabs(hl.a) + fabs(hl.b))) {
                /* one coordinate: decided below, with the other axes */
                lone[a] = true;
                at[a] = hl.a;
            } else {
                r[2 * a] = hl.a - F->pad * W;
                r[2 * a + 1] = hl.b + F->pad * W;
                have[a] = true;
            }
        }
        free(v.v);
    }
    double wmax = 0;
    for (int a = 0; a < 3; a++) if (have[a]) wmax = fmax(wmax, r[2 * a + 1] - r[2 * a]);
    if (!(wmax > 0)) {
        /* a lone feature point (every axis at one coordinate): the surface's
         * own scale there (the paraboloid's vertex: eight radii of
         * curvature), 2 without one */
        bool anylone = false;
        for (int a = 0; a < 3; a++) if (lone[a]) anylone = true;
        if (!anylone) return false;
        wmax = 2 * (single > 0 ? single : 2.0);
    }
    /* an axis whose features share one coordinate (the waist z = 0 of the
     * hyperboloid x^2 + y^2 - z^2 == 1), or has none, takes the widest
     * other's width, centred on that coordinate (or 0) */
    for (int a = 0; a < 3; a++)
        if (!have[a]) {
            double cc = lone[a] ? at[a] : 0.0;
            r[2 * a] = cc - wmax / 2;
            r[2 * a + 1] = cc + wmax / 2;
        }
    return true;
}

/* Shrink each non-periodic axis of the box to the extent of the surfaces
 * inside it (a 25^3 grid, crossings placed by interpolation) plus 5% of the
 * box's width: the cube chosen for an unbounded picture is mostly empty along
 * an axis in which the surfaces occupy only part of it (the paraboloid
 * z == x^2 + y^2 lies above z = 0). */
static void p3_trim_to_extent(PrScope* s, PsSurf* sv, int n, double r[6], const bool periodic[3]) {
    enum { N = P3_GRID_N };
    double ext[6] = { INFINITY, -INFINITY, INFINITY, -INFINITY, INFINITY, -INFINITY };
    double h[3], W = 0;
    for (int a = 0; a < 3; a++) {
        h[a] = (r[2 * a + 1] - r[2 * a]) / (N - 1);
        W = fmax(W, r[2 * a + 1] - r[2 * a]);
    }
    double* v = malloc(sizeof(double) * N * N * N);
    unsigned char* d = malloc(N * N * N);
    bool any = false;
    for (int c = 0; c < n && !pr_expired(s); c++) {
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                for (int l = 0; l < N; l++) {
                    double p[3] = { r[0] + h[0] * i, r[2] + h[1] * j, r[4] + h[2] * l };
                    size_t id = ((size_t)i * N + j) * N + l;
                    d[id] = p3_at(s, &sv[c].f, p, &v[id]);
                }
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                for (int l = 0; l < N; l++)
                    for (int dir = 0; dir < 3; dir++) {
                        int i2 = i + (dir == 0), j2 = j + (dir == 1), l2 = l + (dir == 2);
                        if (i2 >= N || j2 >= N || l2 >= N) continue;
                        size_t ia = ((size_t)i * N + j) * N + l, ib = ((size_t)i2 * N + j2) * N + l2;
                        if (!d[ia] || !d[ib]) continue;
                        double va = v[ia], vb = v[ib], t;
                        if ((va > 0 && vb < 0) || (va < 0 && vb > 0)) t = va / (va - vb);
                        else if (va == 0) t = 0;
                        else continue;
                        double pa[3] = { r[0] + h[0] * i, r[2] + h[1] * j, r[4] + h[2] * l };
                        double pb[3] = { r[0] + h[0] * i2, r[2] + h[1] * j2, r[4] + h[2] * l2 };
                        for (int a = 0; a < 3; a++) {
                            double x = pa[a] + t * (pb[a] - pa[a]);
                            if (x < ext[2 * a]) ext[2 * a] = x;
                            if (x > ext[2 * a + 1]) ext[2 * a + 1] = x;
                        }
                        any = true;
                    }
    }
    free(v);
    free(d);
    if (!any) return;
    for (int a = 0; a < 3; a++) {
        if (periodic[a]) continue;
        double lo = ext[2 * a] - 0.05 * W, hi = ext[2 * a + 1] + 0.05 * W;
        if (hi - lo >= 0.9 * (r[2 * a + 1] - r[2 * a])) continue;
        if (lo > r[2 * a]) r[2 * a] = lo;
        if (hi < r[2 * a + 1]) r[2 * a + 1] = hi;
    }
}

/* Round, tidy and check every axis; false when an axis is not sane. */
static bool p3_finish(double r[6], const bool periodic[3]) {
    for (int a = 0; a < 3; a++) {
        if (!periodic[a]) p3_round_axis(&r[2 * a], &r[2 * a + 1]);
        if (!pr_sane(&r[2 * a], &r[2 * a + 1])) return false;
    }
    return true;
}

/* The common periods of the surfaces per axis (0 unless all share one: the
 * largest). */
static void p3_common_periods(const PsSurf* sv, int n, double per[3]) {
    for (int a = 0; a < 3; a++) {
        double P = 0;
        bool all = n > 0;
        for (int i = 0; i < n; i++) {
            if (!(sv[i].per[a] > 0)) { all = false; break; }
            if (sv[i].per[a] > P) P = sv[i].per[a];
        }
        per[a] = all ? P : 0;
    }
}

/* Grow the window of an unbounded picture until every surface that
 * approaches an asymptotic cone has come within 5% of the window's width of
 * it (ps_cone), then square it again. */
static void p3_cone_extend(PrScope* s, PsSurf* sv, int n, double r[6], const bool periodic[3]) {
    for (int i = 0; i < n && !pr_expired(s); i++) {
        if (!sv[i].unbounded) continue;
        double rho;
        if (!ps_cone(s, &sv[i], &rho)) continue;
        if (pr_debug()) fprintf(stderr, "[plotrange3d] surface %d approaches its cone from radius %g\n", i, rho);
        double m = 1.05 * rho;
        for (int a = 0; a < 3; a++) {
            if (periodic[a]) continue;
            if (-m < r[2 * a]) r[2 * a] = -m;
            if (m > r[2 * a + 1]) r[2 * a + 1] = m;
        }
    }
    p3_cube(r, periodic);
}

/* The window of the surfaces hs[0 .. n) == 0 (owned; closed here). */
static void p3_surfaces_window(PrScope* s, Expr** hs, int n, double r[6]) {
    PsSurf sv[PC_MAX_CURVES];
    double t0 = pr_now();
    for (int i = 0; i < n; i++) {
        s->deadline = pr_now() + P3_BUDGET_SURF * s->scale;
        ps_open(s, hs[i], &sv[i]);
    }
    s->deadline = pr_now() + P3_BUDGET_SURF * s->scale;
    P3Feat F;
    memset(&F, 0, sizeof F);
    p3_common_periods(sv, n, F.per);
    bool bounded = true, any = false;
    for (int i = 0; i < n; i++) {
        for (size_t k = 0; k < sv[i].pts.n; k++)
            p3_push(&F.pts, sv[i].pts.v[k].p, sv[i].pts.v[k].tag, sv[i].pts.v[k].tol);
        if (sv[i].unbounded || sv[i].family) bounded = false;
        if (sv[i].any) any = true;
    }
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n && !pr_expired(s); j++) ps_intersections(s, &sv[i], &sv[j], &F.pts);
    p3_sort_unique(&F.pts);
    F.unbounded = !bounded;
    F.pad = bounded ? 0.1 : 0.25;
    if (pr_debug()) {
        fprintf(stderr, "[plotrange3d] surfaces: %zu points%s (%.0f ms):", F.pts.n, bounded ? "" : " (unbounded)",
                1e3 * (pr_now() - t0));
        for (size_t i = 0; i < F.pts.n && i < 40; i++)
            fprintf(stderr, " (%.4g, %.4g, %.4g)#%d", F.pts.v[i].p[0], F.pts.v[i].p[1], F.pts.v[i].p[2],
                    F.pts.v[i].tag);
        fprintf(stderr, "\n");
    }
    bool periodic[3];
    bool ok = (any || F.pts.n) && p3_window(&F, p3_single_scale(s, &F, sv, n), r, periodic);
    if (ok && F.unbounded) {
        p3_cube(r, periodic);
        p3_cone_extend(s, sv, n, r, periodic);
        p3_trim_to_extent(s, sv, n, r, periodic);
    }
    if (ok) ok = p3_finish(r, periodic);
    if (!ok) p3_default(r);
    free(F.pts.v);
    for (int i = 0; i < n; i++) ps_close(&sv[i]);
}

/* ------------------------------------------------------------------ */
/* ContourPlot3D of a function: its level surfaces                      */
/* ------------------------------------------------------------------ */

/* Sylvester's criterion on a symmetric 3 x 3 matrix: 1 positive definite,
 * -1 negative definite, 2 indefinite (non-singular), 0 singular. */
static int p3_definiteness(double H[3][3]) {
    double d1 = H[0][0], d2 = H[0][0] * H[1][1] - H[0][1] * H[1][0];
    double d3 = H[0][0] * (H[1][1] * H[2][2] - H[1][2] * H[2][1])
              - H[0][1] * (H[1][0] * H[2][2] - H[1][2] * H[2][0])
              + H[0][2] * (H[1][0] * H[2][1] - H[1][1] * H[2][0]);
    double sc = 0;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) sc = fmax(sc, fabs(H[i][j]));
    if (!(sc > 0) || fabs(d3) <= 1e-9 * sc * sc * sc) return 0;
    if (d1 > 0 && d2 > 0 && d3 > 0) return 1;
    if (d1 < 0 && d2 > 0 && d3 < 0) return -1;
    return 2;
}

/* The critical points of f (Solve on the gradient, NSolve on the box when it
 * declines); *family when a solution family gives infinitely many.  The
 * gradient's partials are in c->d (c opened on f without its features). */
static void p3_critical(PrScope* s, PsSurf* c, P3Pts* out, bool* family) {
    if (!c->d[0] || !c->d[1] || !c->d[2]) return;
    int live = 0;
    Expr* eq[3];
    for (int k = 0; k < 3; k++)
        if (pr_mentions_any(s, c->d[k])) eq[live++] = expr_copy(c->d[k]);
    if (live == 0) return;
    /* a partial free of the variables is a nonzero constant (no critical
     * point) unless it is 0, in which case it drops out */
    bool none = false;
    for (int k = 0; k < 3; k++) {
        double v;
        if (!pr_mentions_any(s, c->d[k]) && numericize_bound(c->d[k], &v) && v != 0) none = true;
    }
    if (none) {
        for (int i = 0; i < live; i++) expr_free(eq[i]);
        return;
    }
    if (live < 3) {
        /* f free of a variable: its critical set is a line or a plane */
        for (int i = 0; i < live; i++) expr_free(eq[i]);
        *family = true;
        return;
    }
    p3_solve(s, expr_new_function(expr_new_symbol(SYM_List), eq, 3), PS_CRIT, out, family, P3_SOLVE_SECS * 1.5);
}

/* Open f as a "surface" for its gradient only (no surface features). */
static void p3_open_function(PrScope* s, const Expr* g, PsSurf* c) {
    memset(c, 0, sizeof *c);
    c->h = expr_copy((Expr*)g);
    prfn_init(&c->f, s, c->h);
    prfn_init(&c->fn, s, c->h);
    for (int k = 0; k < 3; k++) {
        c->d[k] = pr_derivative(s, c->h, s->vars[k]);
        prfn_init(&c->fd[k], s, c->d[k]);
    }
}

/* The window of the level surfaces of one function g (evaluated).  Each of
 * the three coordinate sections through the origin (through 1 when the
 * section degenerates: x y z along z = 0 is 0) is a surface whose window the
 * 2-D estimator gives (Plot3D`EstimatePlotRange: its critical points, zero,
 * singular and jump curves, domain, periods); each axis takes the hull of
 * its two sections.  The 3-D critical points of f and the bounding points of
 * its zero surface then join, with a 10% margin; a periodic axis keeps two
 * periods. */
static void p3_function_window(PrScope* s, Expr* g, double r[6]) {
    bool live[3];
    int nlive = 0;
    for (int a = 0; a < 3; a++) {
        live[a] = mentions(g, s->vars[a]);
        if (live[a]) nlive++;
    }
    if (nlive == 0) { p3_default(r); return; }
    double per[3] = { 0, 0, 0 };
    for (int a = 0; a < 3; a++) {
        bool quasi = false;
        if (live[a]) per[a] = pr_period_q(s, g, (size_t)a, &quasi);
        if (quasi) per[a] = 0;
    }
    double lo[3] = { INFINITY, INFINITY, INFINITY }, hi[3] = { -INFINITY, -INFINITY, -INFINITY };
    for (int c = 0; c < 3 && !pr_expired(s); c++) {
        int a = (c + 1) % 3, b = (c + 2) % 3;
        if (a > b) { int t = a; a = b; b = t; }
        Expr* sec = live[c] ? pr_replace_body(s, expr_copy(g), mk2(SYM_Rule, expr_copy(s->vars[c]), expr_new_integer(0)))
                            : expr_copy(g);
        if (sec && live[c] && !(mentions(sec, s->vars[a]) && mentions(sec, s->vars[b]))
            && live[a] && live[b]) {
            expr_free(sec);
            sec = pr_replace_body(s, expr_copy(g), mk2(SYM_Rule, expr_copy(s->vars[c]), expr_new_integer(1)));
        }
        if (!sec) continue;
        bool ma = mentions(sec, s->vars[a]), mb = mentions(sec, s->vars[b]);
        double w[4];
        if (ma && mb) {
            plot_estimate_range_2d(sec, s->vars[a], s->vars[b], w);
        } else if (ma || mb) {
            int k = ma ? a : b;
            plot_estimate_range_1d(sec, s->vars[k], &w[0], &w[1]);
            if (mb) { w[2] = w[0]; w[3] = w[1]; }
        } else {
            expr_free(sec);
            continue;
        }
        if (pr_debug())
            fprintf(stderr, "[plotrange3d] section %d: {%g, %g} {%g, %g}\n", c, w[0], w[1], w[2], w[3]);
        if (ma) { lo[a] = fmin(lo[a], w[0]); hi[a] = fmax(hi[a], w[1]); }
        if (mb) { lo[b] = fmin(lo[b], w[2]); hi[b] = fmax(hi[b], w[3]); }
        expr_free(sec);
    }
    /* the 3-D critical points and the bounding points of the zero surface */
    P3Pts P = { NULL, 0, 0 };
    if (nlive == 3) {
        PsSurf fc;
        p3_open_function(s, g, &fc);
        bool fam = false;
        s->deadline = fmax(s->deadline, pr_now() + 0.5 * s->scale);
        p3_critical(s, &fc, &P, &fam);
        ps_close(&fc);
        PsSurf z;
        ps_open(s, expr_copy(g), &z);
        for (size_t k = 0; k < z.pts.n; k++)
            if (z.pts.v[k].tag != PS_GRID || !z.unbounded) p3_push(&P, z.pts.v[k].p, z.pts.v[k].tag, z.pts.v[k].tol);
        ps_close(&z);
    }
    for (int a = 0; a < 3; a++) {
        if (!live[a]) continue;
        if (per[a] > 0) { lo[a] = -per[a]; hi[a] = per[a]; continue; }
        double pl = lo[a], ph = hi[a];
        for (size_t k = 0; k < P.n; k++) {
            if (fabs(P.v[k].p[a]) > 1e6) continue;
            pl = fmin(pl, P.v[k].p[a]);
            ph = fmax(ph, P.v[k].p[a]);
        }
        if (isfinite(lo[a]) && (pl < lo[a] || ph > hi[a])) {
            double W = ph - pl;
            if (pl < lo[a]) lo[a] = pl - 0.1 * W;
            if (ph > hi[a]) hi[a] = ph + 0.1 * W;
            p3_round_axis(&lo[a], &hi[a]);
        } else if (!isfinite(lo[a]) && ph >= pl) {
            double W = ph - pl;
            if (W <= 0) W = 2;
            lo[a] = pl - 0.1 * W;
            hi[a] = ph + 0.1 * W;
            p3_round_axis(&lo[a], &hi[a]);
        }
    }
    free(P.v);
    /* an axis the function does not mention (or without a window) takes the
     * widest other's width */
    double wmax = 0;
    for (int a = 0; a < 3; a++)
        if (isfinite(lo[a]) && isfinite(hi[a]) && hi[a] > lo[a]) wmax = fmax(wmax, hi[a] - lo[a]);
    if (!(wmax > 0)) wmax = 2 * PR_DEFAULT_HALF;
    for (int a = 0; a < 3; a++) {
        if (!(isfinite(lo[a]) && isfinite(hi[a]) && hi[a] > lo[a])) {
            lo[a] = -wmax / 2;
            hi[a] = wmax / 2;
        }
        r[2 * a] = lo[a];
        r[2 * a + 1] = hi[a];
        if (!pr_sane(&r[2 * a], &r[2 * a + 1])) {
            r[2 * a] = -PR_DEFAULT_HALF;
            r[2 * a + 1] = PR_DEFAULT_HALF;
        }
    }
}

/* The hull r |= q per axis. */
static void p3_hull(double r[6], const double q[6], bool first) {
    for (int a = 0; a < 3; a++) {
        if (first || q[2 * a] < r[2 * a]) r[2 * a] = q[2 * a];
        if (first || q[2 * a + 1] > r[2 * a + 1]) r[2 * a + 1] = q[2 * a + 1];
    }
}

void plot_estimate_range_contour3d(Expr* body, Expr* xv, Expr* yv, Expr* zv, double r[6]) {
    mth_msg_suppress_push();
    PrScope s;
    Expr* vars[3] = { xv, yv, zv };
    pr_scope_open(&s, vars, 3, P3_BUDGET);
    pr_hp_budget = PR_HP_MAX_PROBES;
    Expr* g = pr_eval_body(&s, body);
    if (!pc_has_equation(g)) {
        /* the level surfaces of a function (a List: the hull) */
        if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
            size_t n = g->data.function.arg_count;
            bool first = true;
            for (size_t i = 0; i < n; i++) {
                double q[6];
                s.deadline = pr_now() + fmax(0.5, P3_BUDGET / (double)n) * s.scale;
                p3_function_window(&s, g->data.function.args[i], q);
                p3_hull(r, q, first);
                first = false;
            }
        } else {
            p3_function_window(&s, g, r);
        }
    } else {
        Expr* hs[PC_MAX_CURVES];
        int n = 0;
        pc_collect_equations(&s, g, true, hs, &n);
        if (n == 0) p3_default(r);
        else p3_surfaces_window(&s, hs, n, r);
    }
    for (int a = 0; a < 3; a++)
        if (!pr_sane(&r[2 * a], &r[2 * a + 1])) { r[2 * a] = -PR_DEFAULT_HALF; r[2 * a + 1] = PR_DEFAULT_HALF; }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

/* ------------------------------------------------------------------ */
/* RegionPlot3D                                                         */
/* ------------------------------------------------------------------ */

static bool p3_inside(PrScope* s, const PrFn* ind, const double p[3]) {
    double v;
    return p3_at(s, ind, p, &v) && v > 0.5;
}

/* The k-th of n points of a Fibonacci sphere (unit). */
static void p3_fib(int k, int n, double u[3]) {
    double z = 1.0 - (2.0 * k + 1.0) / n, rr = sqrt(fmax(0.0, 1.0 - z * z));
    double t = k * M_PI * (3.0 - sqrt(5.0));
    u[0] = rr * cos(t);
    u[1] = rr * sin(t);
    u[2] = z;
}

/* Bounded: no point of the region on the spheres of radius 10^4, 10^5, 10^6
 * (2000 points each).  An empty region counts as bounded. */
static bool p3_region_bounded(PrScope* s, const PrFn* ind) {
    for (int k = 4; k <= 6; k++) {
        double rho = pow(10.0, k);
        for (int i = 0; i < 2000; i++) {
            double u[3];
            p3_fib(i, 2000, u);
            double p[3] = { rho * u[0], rho * u[1], rho * u[2] };
            if (p3_inside(s, ind, p)) return false;
        }
    }
    return true;
}

/* Is p on the region's boundary: inside and outside points both on a small
 * sphere around it (the six axis directions, the eight diagonals, then 114
 * Fibonacci directions, so that a wide region decides early and a sharp
 * corner is still seen)? */
static bool p3_on_boundary(PrScope* s, const PrFn* ind, const double p[3]) {
    double e = 1e-4 * (1 + p3_norm(p));
    bool in = false, out = false;
    for (int k = 0; k < 128 && !(in && out); k++) {
        double u[3];
        if (k < 6) {
            u[0] = u[1] = u[2] = 0;
            u[k / 2] = k % 2 ? -1 : 1;
        } else if (k < 14) {
            int m = k - 6;
            double c = 1 / sqrt(3.0);
            u[0] = (m & 1) ? -c : c;
            u[1] = (m & 2) ? -c : c;
            u[2] = (m & 4) ? -c : c;
        } else {
            p3_fib(k - 14, 114, u);
        }
        double q[3] = { p[0] + e * u[0], p[1] + e * u[1], p[2] + e * u[2] };
        if (p3_inside(s, ind, q)) in = true; else out = true;
    }
    return in && out;
}

/* Bisect from the inside point p toward the outside point q; the last inside
 * point in p. */
static void p3_bisect_region(PrScope* s, const PrFn* ind, double p[3], const double q0[3]) {
    double q[3];
    memcpy(q, q0, sizeof q);
    for (int it = 0; it < 40; it++) {
        double m[3] = { 0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2]) };
        if (p3_inside(s, ind, m)) memcpy(p, m, sizeof m);
        else memcpy(q, m, sizeof m);
    }
}

/* The region on the grids [-S, S]^3: the bounding box of the inside nodes of
 * the finest grid whose inside nodes stay clear of its faces, each extreme
 * pushed out to the boundary by bisection toward its outside neighbour;
 * false when no grid holds the region (*any: some inside node was seen). */
static bool p3_region_grid(PrScope* s, const PrFn* ind, P3Pts* out, bool* any) {
    enum { N = P3_GRID_N };
    static const double scales[3] = { 1.0, 10.0, 100.0 };
    unsigned char* in = malloc(N * N * N);
    bool found = false;
    for (int k = 0; k < 3 && !pr_expired(s) && !found; k++) {
        double S = scales[k], hs = 2 * S / (N - 1);
        int ext[6] = { N, -1, N, -1, N, -1 };
        bool edge = false;
        int cnt = 0;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                for (int l = 0; l < N; l++) {
                    double p[3] = { -S + hs * i, -S + hs * j, -S + hs * l };
                    size_t id = ((size_t)i * N + j) * N + l;
                    in[id] = p3_inside(s, ind, p);
                    if (!in[id]) continue;
                    cnt++;
                    int ijk[3] = { i, j, l };
                    for (int a = 0; a < 3; a++) {
                        if (ijk[a] == 0 || ijk[a] == N - 1) edge = true;
                        if (ijk[a] < ext[2 * a]) ext[2 * a] = ijk[a];
                        if (ijk[a] > ext[2 * a + 1]) ext[2 * a + 1] = ijk[a];
                    }
                }
        if (cnt) *any = true;
        if (!cnt || edge) continue;
        found = true;
        for (int side = 0; side < 6; side++) {
            int axis = side / 2, dirn = (side % 2) ? 1 : -1, layer = ext[side];
            double best[3] = { NAN, NAN, NAN };
            for (int t1 = 0; t1 < N; t1++)
                for (int t2 = 0; t2 < N; t2++) {
                    int ijk[3];
                    ijk[axis] = layer;
                    ijk[(axis + 1) % 3] = t1;
                    ijk[(axis + 2) % 3] = t2;
                    size_t id = ((size_t)ijk[0] * N + ijk[1]) * N + ijk[2];
                    if (!in[id]) continue;
                    double p[3] = { -S + hs * ijk[0], -S + hs * ijk[1], -S + hs * ijk[2] }, q[3];
                    memcpy(q, p, sizeof q);
                    q[axis] += dirn * hs;
                    p3_bisect_region(s, ind, p, q);
                    if (isnan(best[axis]) || dirn * (p[axis] - best[axis]) > 0) memcpy(best, p, sizeof best);
                }
            if (!isnan(best[axis])) p3_push(out, best, PS_GRID, hs);
        }
    }
    free(in);
    return found;
}

void plot_estimate_range_region3d(Expr* body, Expr* xv, Expr* yv, Expr* zv, double r[6]) {
    mth_msg_suppress_push();
    PrScope s;
    Expr* vars[3] = { xv, yv, zv };
    pr_scope_open(&s, vars, 3, P3_BUDGET);
    pr_hp_budget = PR_HP_MAX_PROBES;
    Expr* g = pr_eval_body(&s, body);
    Expr* hs[PC_MAX_CURVES];
    int n = 0;
    pc_collect_boundaries(&s, g, hs, &n);
    Expr* indb = pc_indicator(g);
    PrFn ind;
    prfn_init(&ind, &s, indb);
    PsSurf sv[PC_MAX_CURVES];
    for (int i = 0; i < n; i++) {
        s.deadline = pr_now() + P3_BUDGET_SURF * s.scale;
        ps_open(&s, hs[i], &sv[i]);
    }
    s.deadline = pr_now() + P3_BUDGET_SURF * s.scale;
    P3Feat F;
    memset(&F, 0, sizeof F);
    p3_common_periods(sv, n, F.per);
    bool curves_bounded = true;
    P3Pts all = { NULL, 0, 0 };
    for (int i = 0; i < n; i++) {
        for (size_t k = 0; k < sv[i].pts.n; k++)
            p3_push(&all, sv[i].pts.v[k].p, sv[i].pts.v[k].tag, sv[i].pts.v[k].tol);
        if (sv[i].unbounded || sv[i].family) curves_bounded = false;
    }
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n && !pr_expired(&s); j++) ps_intersections(&s, &sv[i], &sv[j], &all);
    /* only the features on the region's boundary */
    for (size_t i = 0; i < all.n && !pr_expired(&s); i++)
        if (p3_on_boundary(&s, &ind, all.v[i].p)) p3_push(&F.pts, all.v[i].p, all.v[i].tag, all.v[i].tol);
    free(all.v);
    bool any = false;
    s.deadline = pr_now() + P3_BUDGET_SURF * s.scale;
    p3_region_grid(&s, &ind, &F.pts, &any);
    bool bounded = p3_region_bounded(&s, &ind);
    F.unbounded = !bounded;
    F.whole = bounded;
    /* a bounded region: 10%; outside a bounded boundary (x^2 + y^2 + z^2 > 1)
     * the space beyond it as much as the boundary itself; else 25% */
    F.pad = bounded ? 0.1 : curves_bounded ? 0.5 : 0.25;
    p3_sort_unique(&F.pts);
    if (pr_debug()) {
        fprintf(stderr, "[plotrange3d] region: %d boundaries, %zu points, bounded %d:", n, F.pts.n, bounded);
        for (size_t i = 0; i < F.pts.n && i < 40; i++)
            fprintf(stderr, " (%.4g, %.4g, %.4g)#%d", F.pts.v[i].p[0], F.pts.v[i].p[1], F.pts.v[i].p[2],
                    F.pts.v[i].tag);
        fprintf(stderr, "\n");
    }
    bool periodic[3];
    bool ok = (any || F.pts.n) && p3_window(&F, bounded ? 0 : p3_single_scale(&s, &F, sv, n), r, periodic);
    if (ok && !bounded) {
        p3_cube(r, periodic);
        p3_cone_extend(&s, sv, n, r, periodic);
    }
    if (ok) ok = p3_finish(r, periodic);
    if (!ok) p3_default(r);
    free(F.pts.v);
    for (int i = 0; i < n; i++) ps_close(&sv[i]);
    prfn_free(&ind);
    expr_free(indb);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

/* ------------------------------------------------------------------ */
/* ParametricPlot3D                                                     */
/* ------------------------------------------------------------------ */

/* Does every component at t + T equal the component at t plus a constant
 * shift[k] (the same at nine scattered t, at least four defined)? */
static bool pp_translates(PrScope* s, const Expr* g, double T, double shift[3]) {
    static const double ts[9] = { 0.137, 0.71, 1.29, 2.03, 2.77, 3.41, 4.6, 5.33, -1.9 };
    size_t nc = g->data.function.arg_count < 3 ? g->data.function.arg_count : 3;
    bool set[3] = { false, false, false };
    int n = 0;
    for (int i = 0; i < 9; i++) {
        bool all = true;
        for (size_t k = 0; k < nc; k++) {
            const Expr* c = g->data.function.args[k];
            double p = pr_value_at(s, c, 0, ts[i], 0), q = pr_value_at(s, c, 0, ts[i] + T, 0);
            if (isfinite(p) != isfinite(q)) return false;
            if (!isfinite(p)) { all = false; continue; }
            double dlt = q - p;
            if (!set[k]) { shift[k] = dlt; set[k] = true; }
            else if (fabs(dlt - shift[k]) > 1e-7 * (1 + fabs(p) + fabs(q))) return false;
        }
        if (all) n++;
    }
    return n >= 4;
}

double pp_translation_period(PrScope* s, const Expr* g, double shift[3]) {
    shift[0] = shift[1] = shift[2] = 0;
    if (!pp_is_curve(g) || s->nvar != 1) return 0;
    size_t nc = g->data.function.arg_count < 3 ? g->data.function.arg_count : 3;
    Expr* per[3];
    int np = 0;
    bool drift = false;
    for (size_t k = 0; k < nc; k++) {
        const Expr* c = g->data.function.args[k];
        if (!mentions(c, s->vars[0])) continue;
        bool quasi = false;
        double P = pr_period_q(s, c, 0, &quasi);
        if (P > 0 && !quasi) per[np++] = expr_copy((Expr*)c);
        else drift = true;
    }
    double T = 0;
    if (np > 0 && drift) {
        Expr* l = expr_new_function(expr_new_symbol(SYM_List), per, (size_t)np);
        bool quasi = false;
        double P = pr_period_q(s, l, 0, &quasi);
        expr_free(l);
        double sh[3] = { 0, 0, 0 };
        if (P > 0 && !quasi && pp_translates(s, g, P, sh) && p3_norm(sh) > 1e-9 * P) {
            T = P;
            memcpy(shift, sh, sizeof sh);
            for (int k = 24; k >= 2; k--) {
                double sk[3] = { 0, 0, 0 };
                if (pp_translates(s, g, P / k, sk) && p3_norm(sk) > 1e-9 * P) {
                    T = P / k;
                    memcpy(shift, sk, sizeof sk);
                    break;
                }
            }
        }
    } else {
        for (int i = 0; i < np; i++) expr_free(per[i]);
    }
    for (int k = 0; k < 3; k++) if (fabs(shift[k]) < 1e-12 * (1 + T)) shift[k] = 0;
    return T;
}

/* A space curve is ParametricPlot's curve estimator read over its three
 * components: one closing period of a closed curve, two turns of a helix,
 * two periods of the slowest component of a quasi-periodic one, else the
 * components' features (or the curve's own scale about a lone one). */
void plot_estimate_range_parametric3d(Expr* body, Expr* tv, double* lo, double* hi) {
    plot_estimate_range_parametric(body, tv, lo, hi);
}

/* A surface is the region parametrisation of §15.6 over three components:
 * the Plot3D windows of the components unioned, then each point covered
 * once. */
void plot_estimate_range_parametric3d_surface(Expr* body, Expr* uv, Expr* vv, double r[4]) {
    plot_estimate_range_parametric2(body, uv, vv, r);
}

/* ------------------------------------------------------------------ */
/* Builtins: the estimator heads                                        */
/* ------------------------------------------------------------------ */

static Expr* p3_range(double lo, double hi) {
    return mk2(SYM_List, expr_new_real(lo), expr_new_real(hi));
}

static Expr* p3_box(const double* r, int n) {
    Expr* a[3];
    for (int i = 0; i < n; i++) a[i] = p3_range(r[2 * i], r[2 * i + 1]);
    return expr_new_function(expr_new_symbol(SYM_List), a, (size_t)n);
}

static Expr* builtin_contour3d_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 4) return NULL;
    Expr* vars[3];
    if (!pr_call_vars("ContourPlot3D`EstimatePlotRange", res, 3, vars)) return NULL;
    double r[6];
    plot_estimate_range_contour3d(res->data.function.args[0], vars[0], vars[1], vars[2], r);
    for (int i = 0; i < 3; i++) expr_free(vars[i]);
    return p3_box(r, 3);
}

static Expr* builtin_region3d_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 4) return NULL;
    Expr* vars[3];
    if (!pr_call_vars("RegionPlot3D`EstimatePlotRange", res, 3, vars)) return NULL;
    double r[6];
    plot_estimate_range_region3d(res->data.function.args[0], vars[0], vars[1], vars[2], r);
    for (int i = 0; i < 3; i++) expr_free(vars[i]);
    return p3_box(r, 3);
}

static Expr* builtin_parametric3d_estimate_range(Expr* res) {
    const char* head = "ParametricPlot3D`EstimatePlotRange";
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 3) return NULL;
    Expr* body = res->data.function.args[0];
    Expr* vars[2] = { NULL, NULL };
    size_t nv;
    if (argc == 1) {
        /* one free variable: a curve; two: a surface */
        Expr* got[PR_MAX_VARS] = { NULL, NULL, NULL };
        nv = pr_free_vars(body, got, PR_MAX_VARS, 1);
        if (nv != 1 && nv != 2) {
            for (int i = 0; i < PR_MAX_VARS; i++) expr_free(got[i]);
            pr_novar(head, body, 1, nv);
            return NULL;
        }
        vars[0] = got[0];
        vars[1] = got[1];
        expr_free(got[2]);
    } else {
        nv = argc - 1;
        if (!pr_call_vars(head, res, nv, vars)) return NULL;
    }
    Expr* out;
    if (nv == 1) {
        double lo, hi;
        plot_estimate_range_parametric3d(body, vars[0], &lo, &hi);
        out = p3_range(lo, hi);
    } else {
        double r[4];
        plot_estimate_range_parametric3d_surface(body, vars[0], vars[1], r);
        out = p3_box(r, 2);
    }
    expr_free(vars[0]);
    expr_free(vars[1]);
    return out;
}

/* ------------------------------------------------------------------ */
/* Builtins: the routines                                              */
/* ------------------------------------------------------------------ */

/* The variables of a 3-D routine call: [body, {x, y, z}] or [body] (the three
 * free variables in canonical order). */
static bool p3_call_vars(const char* head, Expr* res, Expr* vars[3]) {
    size_t argc = res->data.function.arg_count;
    if (argc == 1) return pr_call_vars(head, res, 3, vars);
    if (argc != 2) return false;
    Expr* vl = res->data.function.args[1];
    bool ok = head_name(vl) == SYM_List && vl->data.function.arg_count == 3;
    for (size_t i = 0; ok && i < 3; i++) {
        if (vl->data.function.args[i]->type != EXPR_SYMBOL) ok = false;
        for (size_t j = 0; ok && j < i; j++)
            if (vl->data.function.args[i]->data.symbol.name == vl->data.function.args[j]->data.symbol.name) ok = false;
    }
    if (!ok) {
        char* vs = expr_to_string(vl);
        mth_message(head, "ivar", "%s is not a list of three distinct variables.", vs ? vs : "?");
        free(vs);
        return false;
    }
    for (int i = 0; i < 3; i++) vars[i] = expr_copy(vl->data.function.args[i]);
    return true;
}

typedef Expr* (*P3Routine)(PrScope* s, Expr* g, void* data);

/* Runs a 3-D routine: the body evaluated in its three variables, quietly,
 * under the budget. */
static Expr* p3_call(const char* head, Expr* res, P3Routine fn, void* data) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* vars[3];
    if (!p3_call_vars(head, res, vars)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, vars, 3, P3_BUDGET);
    pr_hp_budget = PR_HP_MAX_PROBES;
    Expr* g = pr_eval_body(&s, res->data.function.args[0]);
    Expr* out = fn(&s, g, data);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    for (int i = 0; i < 3; i++) expr_free(vars[i]);
    return out;
}

static Expr* p3_rule(const char* key, Expr* val) {
    return mk2(SYM_Rule, expr_new_string(key), val);
}

static Expr* p3_assoc(Expr** rules, size_t n) {
    Expr* a = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    return a;
}

/* A point list, or <|"Points" -> ..., "Infinite" -> True|>. */
static Expr* p3_points_result(P3Pts* P, bool infinite) {
    Expr* l = p3_list(P);
    if (!infinite) return l;
    Expr* rules[2] = { p3_rule("Points", l), p3_rule("Infinite", expr_new_symbol(SYM_True)) };
    return p3_assoc(rules, 2);
}

/* The surfaces of a routine body: every lhs == rhs, a non-equation read as
 * f == 0; opened with their features. */
static int p3_open_all(PrScope* s, Expr* g, PsSurf* sv) {
    Expr* hs[PC_MAX_CURVES];
    int n = 0;
    pc_collect_equations(s, g, true, hs, &n);
    for (int i = 0; i < n; i++) {
        s->deadline = pr_now() + P3_BUDGET_SURF * s->scale;
        ps_open(s, hs[i], &sv[i]);
    }
    s->deadline = pr_now() + P3_BUDGET_SURF * s->scale;
    return n;
}

static Expr* p3_singular_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    PsSurf sv[PC_MAX_CURVES];
    int n = p3_open_all(s, g, sv);
    P3Pts P = { NULL, 0, 0 };
    bool fam = false;
    for (int i = 0; i < n; i++) {
        P3Pts cand = { NULL, 0, 0 };
        for (size_t k = 0; k < sv[i].pts.n; k++) p3_push(&cand, sv[i].pts.v[k].p, PS_SING, 0.0);
        if (sv[i].d[0] && sv[i].d[1] && sv[i].d[2]) {
            Expr* sys[4] = { expr_copy(sv[i].h), expr_copy(sv[i].d[0]), expr_copy(sv[i].d[1]),
                             expr_copy(sv[i].d[2]) };
            bool f2 = false;
            p3_solve(s, expr_new_function(expr_new_symbol(SYM_List), sys, 4), PS_SING, &cand, &f2,
                     P3_SOLVE_SECS * 2);
            if (f2) fam = true;
        }
        for (size_t k = 0; k < cand.n; k++) {
            double v;
            const double* p = cand.v[k].p;
            if (!p3_at(s, &sv[i].f, p, &v) || fabs(v) > 1e-8 * (1 + p3_norm(p))) continue;
            if (ps_singular_at(s, &sv[i], p)) p3_push(&P, p, PS_SING, 0.0);
        }
        free(cand.v);
    }
    Expr* out = p3_points_result(&P, fam);
    free(P.v);
    for (int i = 0; i < n; i++) ps_close(&sv[i]);
    return out;
}

static Expr* builtin_pc3_singular_points(Expr* res) {
    return p3_call("ContourPlot3D`EstimatePlotRange`SingularPoints", res, p3_singular_one, NULL);
}

/* The kind of the extreme of coordinate `axis` at p on h == 0: locally the
 * surface is x_axis = c + q(the other two), q = -(their Hessian block)/(2 h_axis);
 * q positive definite: a minimum (1), negative: a maximum (-1); else 0. */
static int p3_extreme_kind(PrScope* s, const PsSurf* c, const double p[3], int axis) {
    double H[3][3], g[3];
    if (!ps_hessian(s, c, p, H, g)) return 0;
    if (!(fabs(g[axis]) > 0)) return 0;
    int i = (axis + 1) % 3, j = (axis + 2) % 3;
    double a = -H[i][i] / g[axis], b = -H[i][j] / g[axis], d = -H[j][j] / g[axis];
    double det = a * d - b * b, sc = fmax(fabs(a), fmax(fabs(b), fabs(d)));
    if (!(sc > 0) || det <= 1e-9 * sc * sc) return 0;
    return a > 0 ? 1 : -1;
}

static Expr* p3_extremes_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    PsSurf sv[PC_MAX_CURVES];
    int n = p3_open_all(s, g, sv);
    P3Pts P[6];
    memset(P, 0, sizeof P);
    bool fam = false;
    for (int i = 0; i < n; i++) {
        if (sv[i].family) fam = true;
        for (size_t k = 0; k < sv[i].pts.n; k++) {
            int t = sv[i].pts.v[k].tag;
            if (t < PS_XEXT || t > PS_ZEXT) continue;
            int axis = t - PS_XEXT;
            const double* p = sv[i].pts.v[k].p;
            if (ps_singular_at(s, &sv[i], p)) continue;
            int kind = p3_extreme_kind(s, &sv[i], p, axis);
            if (kind) p3_push(&P[2 * axis + (kind > 0 ? 0 : 1)], p, (unsigned char)t, 0.0);
        }
    }
    static const char* keys[6] = { "XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax" };
    Expr* rules[7];
    for (int k = 0; k < 6; k++) {
        rules[k] = p3_rule(keys[k], p3_list(&P[k]));
        free(P[k].v);
    }
    size_t nr = 6;
    if (fam) rules[nr++] = p3_rule("Infinite", expr_new_symbol(SYM_True));
    for (int i = 0; i < n; i++) ps_close(&sv[i]);
    return p3_assoc(rules, nr);
}

static Expr* builtin_pc3_surface_extremes(Expr* res) {
    return p3_call("ContourPlot3D`EstimatePlotRange`SurfaceExtremes", res, p3_extremes_one, NULL);
}

static Expr* p3_critical_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    P3Pts P = { NULL, 0, 0 };
    bool fam = false;
    if (pr_mentions_any(s, g) && head_name(g) != SYM_List) {
        PsSurf fc;
        p3_open_function(s, g, &fc);
        p3_critical(s, &fc, &P, &fam);
        P3Pts K[4];
        memset(K, 0, sizeof K);
        p3_sort_unique(&P);
        for (size_t k = 0; k < P.n; k++) {
            double H[3][3], gr[3];
            int cls = ps_hessian(s, &fc, P.v[k].p, H, gr) ? p3_definiteness(H) : 0;
            /* positive definite Hessian: a minimum */
            int idx = cls == 1 ? 0 : cls == -1 ? 1 : cls == 2 ? 2 : 3;
            p3_push(&K[idx], P.v[k].p, PS_CRIT, 0.0);
        }
        ps_close(&fc);
        static const char* keys[4] = { "Minima", "Maxima", "Saddles", "Degenerate" };
        Expr* rules[5];
        for (int k = 0; k < 4; k++) {
            rules[k] = p3_rule(keys[k], p3_list(&K[k]));
            free(K[k].v);
        }
        size_t nr = 4;
        if (fam) rules[nr++] = p3_rule("Infinite", expr_new_symbol(SYM_True));
        free(P.v);
        return p3_assoc(rules, nr);
    }
    free(P.v);
    /* a constant (or a list): no critical points to report */
    static const char* keys0[4] = { "Minima", "Maxima", "Saddles", "Degenerate" };
    Expr* rules[4];
    for (int k = 0; k < 4; k++) rules[k] = p3_rule(keys0[k], expr_new_function(expr_new_symbol(SYM_List), NULL, 0));
    return p3_assoc(rules, 4);
}

static Expr* builtin_pc3_critical_points(Expr* res) {
    return p3_call("ContourPlot3D`EstimatePlotRange`CriticalPoints", res, p3_critical_one, NULL);
}

static Expr* p3_cone_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    PsSurf sv[PC_MAX_CURVES];
    int n = p3_open_all(s, g, sv);
    Expr** outs = malloc(sizeof(Expr*) * (size_t)(n ? n : 1));
    for (int i = 0; i < n; i++) {
        s->deadline = pr_now() + P3_BUDGET_SURF * s->scale;
        bool unb = sv[i].unbounded || sv[i].family;
        double rho = 0;
        bool cone = unb && ps_cone(s, &sv[i], &rho);
        Expr* rules[3];
        rules[0] = p3_rule("Bounded", expr_new_symbol(unb ? SYM_False : SYM_True));
        rules[1] = p3_rule("Cone", expr_new_symbol(cone ? SYM_True : SYM_False));
        rules[2] = p3_rule("Radius", cone ? expr_new_real(rho) : mk1(SYM_Missing, expr_new_string(unb ? "NoCone" : "Bounded")));
        outs[i] = p3_assoc(rules, 3);
    }
    Expr* out;
    if (head_name(g) == SYM_List) out = expr_new_function(expr_new_symbol(SYM_List), outs, (size_t)n);
    else if (n == 1) out = outs[0];
    else out = expr_new_function(expr_new_symbol(SYM_List), outs, (size_t)n);
    free(outs);
    for (int i = 0; i < n; i++) ps_close(&sv[i]);
    return out;
}

static Expr* builtin_pc3_asymptotic_cone(Expr* res) {
    return p3_call("ContourPlot3D`EstimatePlotRange`AsymptoticCone", res, p3_cone_one, NULL);
}

static Expr* p3_bounded_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    Expr* indb = pc_indicator(g);
    PrFn ind;
    prfn_init(&ind, s, indb);
    bool b = p3_region_bounded(s, &ind);
    prfn_free(&ind);
    expr_free(indb);
    return expr_new_symbol(b ? SYM_True : SYM_False);
}

static Expr* builtin_pr3d_bounded(Expr* res) {
    return p3_call("RegionPlot3D`EstimatePlotRange`Bounded", res, p3_bounded_one, NULL);
}

/* ParametricPlot3D`EstimatePlotRange`TranslationPeriod[{x, y, z}, t]:
 * <|"Period" -> T, "Shift" -> {dx, dy, dz}|>, or None. */
static Expr* p3_translation_one(PrScope* s, Expr* g) {
    double shift[3];
    double T = pp_is_curve(g) ? pp_translation_period(s, g, shift) : 0;
    if (!(T > 0)) return expr_new_symbol(SYM_None);
    Expr* rules[2] = { p3_rule("Period", expr_new_real(T)), p3_rule("Shift", p3_point_expr(shift)) };
    return p3_assoc(rules, 2);
}

static Expr* builtin_pp3_translation_period(Expr* res) {
    const char* head = "ParametricPlot3D`EstimatePlotRange`TranslationPeriod";
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars(head, res, 1, &var)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &var, 1, PR_BUDGET_1D);
    Expr* g = pr_eval_body(&s, res->data.function.args[0]);
    Expr* out;
    if (!pp_is_curve(g) && head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        size_t n = g->data.function.arg_count;
        Expr** outs = malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) outs[i] = p3_translation_one(&s, g->data.function.args[i]);
        out = expr_new_function(expr_new_symbol(SYM_List), outs, n);
        free(outs);
    } else {
        out = p3_translation_one(&s, g);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(var);
    return out;
}

/* ParametricPlot3D`EstimatePlotRange`CoveringPeriods[{x, y, z}, {u, v}]:
 * {Tu, Tv}, the extent in each periodic parameter over which the surface is
 * covered once (the sphere: {2 Pi, Pi}), None for a parameter that is not
 * periodic. */
static Expr* builtin_pp3_covering_periods(Expr* res) {
    const char* head = "ParametricPlot3D`EstimatePlotRange`CoveringPeriods";
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* vars[2] = { NULL, NULL };
    if (argc == 1) {
        if (!pr_call_vars(head, res, 2, vars)) return NULL;
    } else {
        Expr* vl = res->data.function.args[1];
        if (head_name(vl) != SYM_List || vl->data.function.arg_count != 2
            || vl->data.function.args[0]->type != EXPR_SYMBOL || vl->data.function.args[1]->type != EXPR_SYMBOL
            || vl->data.function.args[0]->data.symbol.name == vl->data.function.args[1]->data.symbol.name) {
            char* vs = expr_to_string(vl);
            mth_message(head, "ivar", "%s is not a list of two distinct variables.", vs ? vs : "?");
            free(vs);
            return NULL;
        }
        vars[0] = expr_copy(vl->data.function.args[0]);
        vars[1] = expr_copy(vl->data.function.args[1]);
    }
    /* the covering box: the estimator's window, whose periodic parameters
     * start at 0 (pp_region_once); a non-periodic one is not reported */
    double r[4];
    plot_estimate_range_parametric3d_surface(res->data.function.args[0], vars[0], vars[1], r);
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, vars, 2, PR_BUDGET_1D);
    Expr* g = pr_eval_body(&s, res->data.function.args[0]);
    Expr* out[2];
    for (int a = 0; a < 2; a++) {
        bool quasi = false;
        double P = (head_name(g) == SYM_List && mentions(g, vars[a])) ? pr_period_q(&s, g, (size_t)a, &quasi) : 0;
        bool periodic = P > 0 && !quasi && r[2 * a] == 0 && r[2 * a + 1] <= P * (1 + 1e-9);
        out[a] = periodic ? expr_new_real(r[2 * a + 1]) : expr_new_symbol(SYM_None);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(vars[0]);
    expr_free(vars[1]);
    return mk2(SYM_List, out[0], out[1]);
}

/* ------------------------------------------------------------------ */
/* Registration                                                        */
/* ------------------------------------------------------------------ */

void plotrange_3d_init(void) {
    static const struct { const char* name; Expr* (*fn)(Expr*); const char* doc; } heads[] = {
        { "ContourPlot3D`EstimatePlotRange", builtin_contour3d_estimate_range,
          "ContourPlot3D`EstimatePlotRange[f, x, y, z]\n\tA window {{xmin, xmax}, {ymin, ymax}, "
          "{zmin, zmax}} for ContourPlot3D. For a function f, its level surfaces: each axis the hull "
          "of the Plot3D`EstimatePlotRange windows of the two coordinate sections through the "
          "origin that contain it, with the critical points of f and the bounding points of its "
          "zero surface, periodic axes two periods. For an equation lhs == rhs or a list of them, "
          "the implicit surfaces: the extremes of x, y and z on them, singular points, the points "
          "nearest the origin, axis crossings, grid scans, the extremes of their intersection "
          "curves; a 10% margin for bounded surfaces (x^2 + y^2 + z^2 == 1: {-1.2, 1.2} each); an "
          "unbounded picture is a cube, grown until a surface that approaches an asymptotic cone "
          "has come within 5% of the window of it, and trimmed to the surfaces' extent. [f] uses "
          "the three free variables in canonical order. Used by ContourPlot3D[f] and "
          "ContourPlot3D[f, x, y, z]." },
        { "RegionPlot3D`EstimatePlotRange", builtin_region3d_estimate_range,
          "RegionPlot3D`EstimatePlotRange[pred, x, y, z]\n\tA window {{xmin, xmax}, {ymin, ymax}, "
          "{zmin, zmax}} for RegionPlot3D: the features of the boundary surfaces (every comparison "
          "a < b gives a - b == 0) that lie on the region's boundary, the extremes of their "
          "intersection curves, and the region on grids; a bounded region whole with a 10% margin "
          "(x^2 + y^2 + z^2 < 1: {-1.2, 1.2} each); an unbounded one a cube shaped by its "
          "boundary. [pred] uses the three free variables. Used by RegionPlot3D[pred] and "
          "RegionPlot3D[pred, x, y, z]." },
        { "ParametricPlot3D`EstimatePlotRange", builtin_parametric3d_estimate_range,
          "ParametricPlot3D`EstimatePlotRange[{x, y, z}, t]\n\tA parameter interval {tmin, tmax} "
          "for the space curve {x(t), y(t), z(t)}: one closing period of a closed curve, two turns "
          "{0, 2 T} of a helix (r(t + T) = r(t) + shift: {Cos[t], Sin[t], t/5} gives {0, 4 Pi}), "
          "two periods of the slowest component when they are incommensurate, otherwise the "
          "features of the components or the curve's own scale about a lone one (four radii of "
          "curvature). ParametricPlot3D`EstimatePlotRange[{x, y, z}, u, v] gives {{umin, umax}, "
          "{vmin, vmax}} for a surface, each point covered once (the sphere {Cos[u] Sin[v], "
          "Sin[u] Sin[v], Cos[v]}: {{0, 2 Pi}, {0, Pi}}); [{x, y, z}] uses the free variables "
          "(one: a curve, two: a surface); a list of curves gives the hull. Used by "
          "ParametricPlot3D[{x, y, z}] and ParametricPlot3D[{x, y, z}, t]." },
        { "ContourPlot3D`EstimatePlotRange`SingularPoints", builtin_pc3_singular_points,
          "ContourPlot3D`EstimatePlotRange`SingularPoints[eq, {x, y, z}]\n\tThe singular points "
          "{x, y, z} of the surfaces lhs == rhs (h == 0 with grad h == 0 for h = lhs - rhs): cone "
          "vertices, crossings of sheets, isolated points. A non-equation f is read as f == 0, a "
          "list gives the union, [eq] uses the three free variables; a solution family gives "
          "<|\"Points\" -> ..., \"Infinite\" -> True|>." },
        { "ContourPlot3D`EstimatePlotRange`SurfaceExtremes", builtin_pc3_surface_extremes,
          "ContourPlot3D`EstimatePlotRange`SurfaceExtremes[eq, {x, y, z}]\n\t<|\"XMin\" -> "
          "{{x, y, z}, ...}, \"XMax\" -> ..., \"YMin\", \"YMax\", \"ZMin\", \"ZMax\"|>: the points "
          "where a coordinate is locally extreme on the surfaces (h == 0 with the normal along "
          "that axis), classified by the surface's second fundamental form there; saddle-like and "
          "singular points excluded." },
        { "ContourPlot3D`EstimatePlotRange`CriticalPoints", builtin_pc3_critical_points,
          "ContourPlot3D`EstimatePlotRange`CriticalPoints[f, {x, y, z}]\n\t<|\"Minima\" -> "
          "{{x, y, z}, ...}, \"Maxima\" -> ..., \"Saddles\" -> ..., \"Degenerate\" -> ...|>: the "
          "critical points of the function f, where its level surfaces are born, vanish or change "
          "topology (Solve on the gradient, NSolve on |x|, |y|, |z| < 100 when it declines), "
          "classified by the Hessian; infinitely many add \"Infinite\" -> True." },
        { "ContourPlot3D`EstimatePlotRange`AsymptoticCone", builtin_pc3_asymptotic_cone,
          "ContourPlot3D`EstimatePlotRange`AsymptoticCone[eq, {x, y, z}]\n\t<|\"Bounded\" -> b, "
          "\"Cone\" -> c, \"Radius\" -> r|>: whether the surface is bounded, whether it approaches "
          "an asymptotic cone through the origin (its distance from the cone, read off its traces "
          "on cubes of half-width 10^2 .. 10^6, falling toward 0: the hyperboloid "
          "x^2 + y^2 - z^2 == 1, x y z == 1; not a paraboloid, a cylinder or a plane off the "
          "origin), and the radius from which on it stays within 5% of the window of the cone "
          "(Missing[...] otherwise). A list of surfaces gives a list." },
        { "RegionPlot3D`EstimatePlotRange`Bounded", builtin_pr3d_bounded,
          "RegionPlot3D`EstimatePlotRange`Bounded[pred, {x, y, z}]\n\tTrue when the region is "
          "bounded: none of its points on the spheres of radius 10^4, 10^5, 10^6 (2000 points "
          "each). An empty region is bounded." },
        { "ParametricPlot3D`EstimatePlotRange`TranslationPeriod", builtin_pp3_translation_period,
          "ParametricPlot3D`EstimatePlotRange`TranslationPeriod[{x, y, z}, t]\n\t<|\"Period\" -> T, "
          "\"Shift\" -> {dx, dy, dz}|>: the least T > 0 with r(t + T) == r(t) + shift for a nonzero "
          "constant shift (a helix: {Cos[t], Sin[t], t/5} gives 2 Pi and {0, 0, 2 Pi/5}), or None. "
          "[{x, y, z}] uses the free variable; a list of curves gives a list." },
        { "ParametricPlot3D`EstimatePlotRange`CoveringPeriods", builtin_pp3_covering_periods,
          "ParametricPlot3D`EstimatePlotRange`CoveringPeriods[{x, y, z}, {u, v}]\n\t{Tu, Tv}: the "
          "extent of each periodic parameter over which the surface is covered once -- the least "
          "period after which the point repeats, halved when the point at (u + Tu/2, -v) is the "
          "point at (u, v) (the sphere {Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}: {2 Pi, Pi}; the "
          "torus: {2 Pi, 2 Pi}); None for a parameter that is not periodic." },
    };
    for (size_t i = 0; i < sizeof heads / sizeof heads[0]; i++) {
        symtab_add_builtin(heads[i].name, heads[i].fn);
        symtab_get_def(heads[i].name)->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
        symtab_set_docstring(heads[i].name, heads[i].doc);
    }
}
