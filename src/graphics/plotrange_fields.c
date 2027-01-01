/* plotrange_fields.c -- plot ranges for the field plots:
 *
 *   DensityPlot`EstimatePlotRange[f, x, y]        the scalar field's window
 *   VectorPlot`EstimatePlotRange[{vx, vy}, x, y]  the phase portrait's window
 *   StreamPlot`EstimatePlotRange[{vx, vy}, x, y]  the same estimator
 *
 * and the feature routines of a planar vector field,
 *
 *   VectorPlot`EstimatePlotRange`Equilibria      zeros of the field, classified
 *                                                from the Jacobian (saddle,
 *                                                node, focus, centre)
 *   VectorPlot`EstimatePlotRange`Singularities   where the field blows up:
 *                                                isolated points (source, sink,
 *                                                vortex) and singular curves
 *   VectorPlot`EstimatePlotRange`Nullclines      vx == 0 and vy == 0
 *   VectorPlot`EstimatePlotRange`LimitCycles     isolated closed orbits
 *   VectorPlot`EstimatePlotRange`Separatrices    the branches of the saddles'
 *                                                stable and unstable manifolds
 *
 * A density plot shows the surface's values as colour, so its window is the
 * surface's (plot_estimate_range_2d outright).  A vector or stream plot
 * shows the direction field, and what a reader needs of it is the phase
 * portrait: where the flow stops (equilibria) and what it does there, where
 * it is singular, the closed orbits that attract or repel it, and the
 * separatrices that divide it into basins.  The window holds all of those
 * that are bounded, with a margin; about a lone equilibrium it is the scale
 * at which the direction field stops being self-similar (a linear field has
 * none).  Design: docs/design/plot_range_estimation.md §18.
 *
 * Every symbolic step is a guarded Solve/NSolve under the scope's budget
 * (pr_solve_2d); trajectories are integrated in C on the compiled
 * components (arc-length RK4), with step and revolution caps and the
 * deadline checked per step. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "plot.h"
#include "plot_common.h"
#include "assoc.h"
#include "message.h"
#include "print.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define VF_MAX_EQ      512    /* equilibria kept (a periodic field has many) */
#define VF_MAX_SING    32     /* isolated singular points */
#define VF_MAX_CYC     16
#define VF_MAX_SEP     32
#define VF_MAX_CENTRES 4      /* equilibria searched for limit cycles */
#define VF_MAX_SADDLES 8      /* saddles whose separatrices are followed */
#define VF_SOLVE_SECS  0.06
#define VF_CURVE_SECS  0.02
#define VF_LONE_HALF   3.0    /* a scale-free lone equilibrium: +-3 */
#define VF_MARGIN      0.25   /* of the larger hull width, each side */
#define VF_MIN_ASPECT  0.25   /* no axis narrower than this times the other */

/* ------------------------------------------------------------------ */
/* The field and what is found in it                                   */
/* ------------------------------------------------------------------ */

enum { VF_SADDLE, VF_SNODE, VF_UNODE, VF_SFOCUS, VF_UFOCUS, VF_CENTER, VF_DEGEN, VF_NT };
static const char* const vf_type_name[VF_NT] = {
    "Saddle", "StableNode", "UnstableNode", "StableFocus", "UnstableFocus", "Center", "Degenerate"
};

typedef struct {
    double x, y;
    double j[4];     /* the Jacobian {{Px, Py}, {Qx, Qy}} */
    double l[4];     /* eigenvalues: re1, im1, re2, im2 */
    int type;
    int index;       /* Poincare index: +1 node/focus/centre, -1 saddle */
    double nb;       /* half-width of the neighbourhood the window shows (0: none) */
} VfEq;

typedef struct {
    double x, y;
    int index;
    double flux, circ;   /* mean radial / tangential component of F/|F| */
} VfSing;

typedef struct {
    int eq;              /* the equilibrium (or -1 - k: singular point k) it encloses */
    double px, py;       /* a point of the cycle */
    double box[4];
    int stable;          /* 1 stable, -1 unstable */
} VfCycle;

enum { VF_TO_ESCAPE = -1, VF_TO_UNRESOLVED = -2 };

typedef struct {
    int saddle;
    bool unstable;       /* unstable manifold (forward); else stable (backward) */
    int to;              /* the equilibrium reached, or VF_TO_* */
    double box[4];
} VfSep;

typedef struct {
    Expr*  P, *Q;              /* owned, evaluated components */
    PrFn   fP, fQ;
    Expr*  D[4];               /* Px, Py, Qx, Qy (NULL: finite differences) */
    PrFn   fD[4];
    Expr*  guard;              /* P^2 + Q^2 where both are real (held If) */
    PrFn   fg;
    VfEq   eq[VF_MAX_EQ];
    int    neq;
    bool   eq_family;          /* Solve found a family of equilibria */
    double period[2];          /* 0: not periodic in that variable */
    bool   quasi[2];
    VfSing sing[VF_MAX_SING];
    int    nsing;
    PrPts  scurve;             /* bounding points of singular curves */
    bool   scurve_unb;
    PrPts  ncl[2];             /* bounding points of vx == 0, vy == 0 */
    bool   ncl_unb[2];
    VfCycle cyc[VF_MAX_CYC];
    int    ncyc;
    VfSep  sep[VF_MAX_SEP];
    int    nsep;
    double win[4];             /* provisional window (cycles, separatrices) */
} VField;

static double vf_tidy(double v);

static bool vf_F(PrScope* s, const VField* v, double x, double y, double F[2]) {
    double xs[2] = { x, y };
    return prfn_eval(s, &v->fP, xs, &F[0]) && prfn_eval(s, &v->fQ, xs, &F[1]);
}

/* The Jacobian at (x, y): the symbolic partials, else central differences. */
static bool vf_J(PrScope* s, const VField* v, double x, double y, double J[4]) {
    double xs[2] = { x, y };
    bool ok = true;
    for (int k = 0; k < 4 && ok; k++) ok = v->fD[k].body && prfn_eval(s, &v->fD[k], xs, &J[k]);
    if (ok) return true;
    double h = 1e-6 * fmax(1.0, hypot(x, y)), a[2], b[2], c[2], d[2];
    if (!vf_F(s, v, x + h, y, a) || !vf_F(s, v, x - h, y, b) || !vf_F(s, v, x, y + h, c)
        || !vf_F(s, v, x, y - h, d))
        return false;
    J[0] = (a[0] - b[0]) / (2 * h);
    J[1] = (c[0] - d[0]) / (2 * h);
    J[2] = (a[1] - b[1]) / (2 * h);
    J[3] = (c[1] - d[1]) / (2 * h);
    return true;
}

/* Saddle, node, focus or centre from the trace and determinant of the
 * Jacobian; eigenvalues; the Poincare index of a hyperbolic point. */
static void vf_classify(VfEq* e) {
    double a = e->j[0], b = e->j[1], c = e->j[2], d = e->j[3];
    double tr = a + d, det = a * d - b * c, sc = fabs(a) + fabs(b) + fabs(c) + fabs(d);
    double disc = tr * tr - 4 * det;
    if (disc >= 0) {
        double q = sqrt(disc);
        e->l[0] = 0.5 * (tr - q);
        e->l[2] = 0.5 * (tr + q);
        e->l[1] = e->l[3] = 0;
    } else {
        e->l[0] = e->l[2] = 0.5 * tr;
        e->l[3] = 0.5 * sqrt(-disc);
        e->l[1] = -e->l[3];
    }
    double tol = 1e-9 * sc * sc;
    if (!(sc > 0) || fabs(det) <= tol) { e->type = VF_DEGEN; e->index = 0; return; }
    e->index = det > 0 ? 1 : -1;
    if (det < 0) e->type = VF_SADDLE;
    else if (disc >= -tol) e->type = tr < 0 ? VF_SNODE : VF_UNODE;
    else if (fabs(tr) <= 1e-9 * sc) e->type = VF_CENTER;
    else e->type = tr < 0 ? VF_SFOCUS : VF_UFOCUS;
}

/* The winding number of F about (x0, y0) on the circle of radius rho; false
 * when F is undefined on it or turns too fast to be followed. */
static bool vf_winding(PrScope* s, const VField* v, double x0, double y0, double rho, int* idx,
                       double* flux, double* circ) {
    enum { M = 96 };
    double total = 0, prev = 0, fl = 0, ci = 0;
    for (int k = 0; k <= M; k++) {
        double t = 2 * M_PI * k / M, ct = cos(t), st = sin(t), F[2];
        if (!vf_F(s, v, x0 + rho * ct, y0 + rho * st, F)) return false;
        double n = hypot(F[0], F[1]);
        if (!(n > 0)) return false;
        double a = atan2(F[1], F[0]);
        if (k > 0) {
            double d = a - prev;
            while (d > M_PI) d -= 2 * M_PI;
            while (d <= -M_PI) d += 2 * M_PI;
            if (fabs(d) > 0.6 * M_PI) return false;
            total += d;
            fl += (F[0] * ct + F[1] * st) / n;
            ci += (-F[0] * st + F[1] * ct) / n;
        }
        prev = a;
    }
    *idx = (int)floor(total / (2 * M_PI) + 0.5);
    if (flux) *flux = fl / M;
    if (circ) *circ = ci / M;
    return true;
}

/* The distance from (x, y) to the nearest other equilibrium (INFINITY: none). */
static double vf_nearest_eq(const VField* v, double x, double y, int skip) {
    double d = INFINITY;
    for (int i = 0; i < v->neq; i++) {
        if (i == skip) continue;
        double e = hypot(v->eq[i].x - x, v->eq[i].y - y);
        if (e > 0 && e < d) d = e;
    }
    return d;
}

/* Record an equilibrium after checking that F vanishes there relative to its
 * size close by (a zero of a numerator at a pole is not one). */
static void vf_add_eq(PrScope* s, VField* v, double x, double y) {
    if (v->neq >= VF_MAX_EQ || !isfinite(x) || !isfinite(y)) return;
    double sc = fmax(1.0, hypot(x, y));
    for (int i = 0; i < v->neq; i++)
        if (hypot(v->eq[i].x - x, v->eq[i].y - y) <= 1e-7 * sc) return;
    double F[2], G[2], H[2], rho = 1e-3 * sc;
    if (!vf_F(s, v, x, y, F)) return;
    double near = 0;
    if (vf_F(s, v, x + rho, y, G)) near = fmax(near, hypot(G[0], G[1]));
    if (vf_F(s, v, x, y + rho, H)) near = fmax(near, hypot(H[0], H[1]));
    if (hypot(F[0], F[1]) > 1e-8 * near + 1e-300) return;
    VfEq* e = &v->eq[v->neq];
    memset(e, 0, sizeof *e);
    e->x = fabs(x) < 1e-12 * sc ? 0.0 : x;
    e->y = fabs(y) < 1e-12 * sc ? 0.0 : y;
    /* no Jacobian (an equilibrium on the domain boundary, Sqrt[x] at 0):
     * degenerate, of unknown index */
    if (!vf_J(s, v, e->x, e->y, e->j)) memset(e->j, 0, sizeof e->j);
    vf_classify(e);
    v->neq++;
}

/* Newton's method for F == 0 from (x, y), staying within `reach`. */
static bool vf_newton(PrScope* s, const VField* v, double* x, double* y, double reach) {
    double x0 = *x, y0 = *y;
    for (int it = 0; it < 60; it++) {
        double F[2], J[4];
        if (!vf_F(s, v, *x, *y, F) || !vf_J(s, v, *x, *y, J)) return false;
        double det = J[0] * J[3] - J[1] * J[2];
        if (det == 0 || !isfinite(det)) return false;
        double dx = (J[3] * F[0] - J[1] * F[1]) / det, dy = (-J[2] * F[0] + J[0] * F[1]) / det;
        *x -= dx;
        *y -= dy;
        if (hypot(*x - x0, *y - y0) > reach) return false;
        if (fabs(dx) + fabs(dy) <= 1e-14 * (1 + fabs(*x) + fabs(*y))) return true;
    }
    return false;
}

/* Equilibria on the N x N grid over [-S, S]^2: every cell where both
 * components change sign (or vanish) is a start for Newton's method. */
static void vf_grid_equilibria(PrScope* s, VField* v, double S) {
    enum { N = PR_GRID2 };
    double* P = malloc(sizeof(double) * N * N);
    double* Q = malloc(sizeof(double) * N * N);
    unsigned char* d = calloc(N * N, 1);
    double h = 2 * S / (N - 1);
    for (int i = 0; i < N && !pr_expired(s); i++)
        for (int j = 0; j < N; j++) {
            double F[2];
            if (vf_F(s, v, -S + i * h, -S + j * h, F)) {
                P[i * N + j] = F[0];
                Q[i * N + j] = F[1];
                d[i * N + j] = 1;
            }
        }
    for (int i = 0; i + 1 < N && !pr_expired(s); i++)
        for (int j = 0; j + 1 < N; j++) {
            int c[4] = { i * N + j, (i + 1) * N + j, i * N + j + 1, (i + 1) * N + j + 1 };
            if (!d[c[0]] || !d[c[1]] || !d[c[2]] || !d[c[3]]) continue;
            double pmin = INFINITY, pmax = -INFINITY, qmin = INFINITY, qmax = -INFINITY;
            for (int k = 0; k < 4; k++) {
                pmin = fmin(pmin, P[c[k]]);
                pmax = fmax(pmax, P[c[k]]);
                qmin = fmin(qmin, Q[c[k]]);
                qmax = fmax(qmax, Q[c[k]]);
            }
            if (pmin > 0 || pmax < 0 || qmin > 0 || qmax < 0) continue;
            double x = -S + (i + 0.5) * h, y = -S + (j + 0.5) * h;
            if (vf_newton(s, v, &x, &y, 2 * h)) vf_add_eq(s, v, x, y);
        }
    free(P);
    free(Q);
    free(d);
}

/* Solve (then NSolve on the box) a List of expressions == 0 (owned); the
 * points to `out`, *family when Solve gave a family. */
static void vf_solve_pts(PrScope* s, Expr* eqs, double secs, bool nsolve_too, PrPts* out, bool* family) {
    PrPool2 tmp;
    memset(&tmp, 0, sizeof tmp);
    DVec fx = DV_INIT, fy = DV_INIT;
    fx.cur = fy.cur = PR_SRC_CRIT;
    pr_solve_2d(s, eqs, &fx, &fy, secs, nsolve_too, NULL, &tmp);
    for (size_t k = 0; k < tmp.pts.n; k++) pts_push(out, tmp.pts.p[k].x, tmp.pts.p[k].y, PR_SRC_CRIT, 0.0);
    if (family && tmp.unb_src[PR_SRC_CRIT]) *family = true;
    free(tmp.pts.p);
    free(fx.v);
    free(fy.v);
}

/* The bounding points of the curve h == 0: its extremes in x ({h, h_y}) and
 * in y ({h, h_x}), as the 2-D estimator reads a curve. */
static void vf_curve_points(PrScope* s, Expr* h, PrPts* out) {
    for (int a = 0; a < 2 && !pr_expired(s); a++) {
        Expr* dh = pr_eval(s, mk2(SYM_D, expr_copy(h), expr_copy(s->vars[1 - a])));
        if (!dh) continue;
        if (!pr_mentions_any(s, dh)) { expr_free(dh); continue; }
        vf_solve_pts(s, mk2(SYM_List, expr_copy(h), dh), VF_CURVE_SECS, false, out, NULL);
    }
}

/* Does h change sign (or vanish) on the circle of radius R?  An unbounded
 * curve h == 0 crosses every large circle. */
static bool vf_ring_crosses(PrScope* s, const PrFn* f, double R) {
    enum { M = 3600 };
    int sg0 = 0;
    for (int k = 0; k < M; k++) {
        double t = 2 * M_PI * (k + 0.37) / M, xs[2] = { R * cos(t), R * sin(t) }, y;
        if (!prfn_eval(s, f, xs, &y)) continue;
        int g = sgn(y);
        if (g == 0) return true;
        if (sg0 == 0) sg0 = g;
        else if (g != sg0) return true;
    }
    return false;
}

static bool vf_unbounded_curve(PrScope* s, Expr* h) {
    PrFn f;
    prfn_init(&f, s, h);
    bool u = vf_ring_crosses(s, &f, 1e4) && vf_ring_crosses(s, &f, 1e5);
    prfn_free(&f);
    return u;
}

/* Is the zero set of h near p just p (h stays away from 0 on two small
 * circles about it) rather than a curve through it? */
static bool vf_isolated_zero(PrScope* s, const PrFn* f, double x, double y) {
    double sc = fmax(1.0, hypot(x, y));
    for (int r = 0; r < 2; r++) {
        double rho = (r ? 1e-2 : 1e-3) * sc, mn = INFINITY, mx = 0;
        int sg0 = 0;
        for (int k = 0; k < 32; k++) {
            double t = 2 * M_PI * (k + 0.5) / 32, xs[2] = { x + rho * cos(t), y + rho * sin(t) }, h;
            if (!prfn_eval(s, f, xs, &h)) return false;
            if (sg0 == 0) sg0 = sgn(h);
            else if (sgn(h) != sg0) return false;   /* a curve crosses the circle */
            mn = fmin(mn, fabs(h));
            mx = fmax(mx, fabs(h));
        }
        /* a square (x - y)^2 touches 0 along its line: min/max ~ 0.002 */
        if (!(mn > 1e-2 * mx)) return false;
    }
    return true;
}

/* The singular set: the zeros of each component's denominator.  Isolated
 * points are classified by the index of the field about them and by its
 * mean radial and tangential parts; a curve contributes its bounding
 * points. */
static void vf_singular_sets(PrScope* s, VField* v) {
    Expr* comp[2] = { v->P, v->Q };
    Expr* seen[2] = { NULL, NULL };
    for (int c = 0; c < 2 && !pr_expired(s); c++) {
        Expr* den = pr_eval(s, mk1(SYM_Denominator, mk1(SYM_Together, expr_copy(comp[c]))));
        /* a denominator both components share is read once */
        if (!den || !pr_mentions_any(s, den) || (seen[0] && expr_eq(seen[0], den))) {
            expr_free(den);
            continue;
        }
        seen[c] = den;
        PrPts pts = { NULL, 0, 0 };
        vf_curve_points(s, den, &pts);
        PrFn f;
        prfn_init(&f, s, den);
        for (size_t k = 0; k < pts.n; k++) {
            double x = pts.p[k].x, y = pts.p[k].y;
            if (vf_isolated_zero(s, &f, x, y)) {
                bool dup = false;
                for (int i = 0; i < v->nsing && !dup; i++)
                    dup = hypot(v->sing[i].x - x, v->sing[i].y - y) <= 1e-7 * fmax(1.0, hypot(x, y));
                if (dup || v->nsing >= VF_MAX_SING) continue;
                VfSing* g = &v->sing[v->nsing];
                g->x = x;
                g->y = y;
                g->index = 0;
                g->flux = g->circ = 0;
                double rho = 1e-3 * fmax(1.0, hypot(x, y));
                if (!vf_winding(s, v, x, y, rho, &g->index, &g->flux, &g->circ)) g->index = 0;
                v->nsing++;
            } else {
                pts_push(&v->scurve, x, y, PR_SRC_DEN, 0.0);
            }
        }
        if (!v->scurve_unb && vf_unbounded_curve(s, den)) v->scurve_unb = true;
        prfn_free(&f);
        free(pts.p);
    }
    expr_free(seen[0]);
    expr_free(seen[1]);
}

static const char* vf_sing_type(const VfSing* g) {
    if (g->index == -1) return "Saddle";
    if (g->flux >= 0.3 && fabs(g->circ) >= 0.3) return "SpiralSource";
    if (g->flux <= -0.3 && fabs(g->circ) >= 0.3) return "SpiralSink";
    if (g->flux >= 0.3) return "Source";
    if (g->flux <= -0.3) return "Sink";
    if (fabs(g->circ) >= 0.3) return "Vortex";
    return "Other";
}

/* ------------------------------------------------------------------ */
/* Trajectories                                                        */
/* ------------------------------------------------------------------ */

/* The unit direction of the flow (sgn = -1: backward) at (x, y). */
static bool vf_dir(PrScope* s, const VField* v, double x, double y, double sg, double d[2]) {
    double F[2];
    if (!vf_F(s, v, x, y, F)) return false;
    double n = hypot(F[0], F[1]);
    if (!(n > 0) || !isfinite(n)) return false;
    d[0] = sg * F[0] / n;
    d[1] = sg * F[1] / n;
    return true;
}

/* One RK4 step of length at most h along the (unit) direction field; the
 * step is halved while the direction turns by more than 0.05 rad across it,
 * so a trajectory is followed as accurately through the sharp bends near a
 * saddle as along its straight stretches. */
static bool vf_step(PrScope* s, const VField* v, double* x, double* y, double h, double sg) {
    double k1[2], k2[2], k3[2], k4[2];
    if (!vf_dir(s, v, *x, *y, sg, k1)) return false;
    for (int halve = 0; halve < 40; halve++, h *= 0.5) {
        if (!vf_dir(s, v, *x + 0.5 * h * k1[0], *y + 0.5 * h * k1[1], sg, k2)) continue;
        if (!vf_dir(s, v, *x + 0.5 * h * k2[0], *y + 0.5 * h * k2[1], sg, k3)) continue;
        if (!vf_dir(s, v, *x + h * k3[0], *y + h * k3[1], sg, k4)) continue;
        double turn = fabs(atan2(k1[0] * k4[1] - k1[1] * k4[0], k1[0] * k4[0] + k1[1] * k4[1]));
        if (turn > 0.05 && halve < 39) continue;
        *x += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
        *y += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
        return isfinite(*x) && isfinite(*y);
    }
    return false;
}

static void vf_box_add(double b[4], double x, double y) {
    if (x < b[0]) b[0] = x;
    if (x > b[1]) b[1] = x;
    if (y < b[2]) b[2] = y;
    if (y > b[3]) b[3] = y;
}

/* The other stationary points near a centre: a trajectory that reaches one
 * is not a closed orbit (and following it into the point is what costs). */
#define VF_NEAR 32
typedef struct { double x[VF_NEAR], y[VF_NEAR], tol[VF_NEAR]; int n; } VfNear;

static void vf_near_points(const VField* v, double x0, double y0, VfNear* N) {
    N->n = 0;
    double dmax = INFINITY;
    for (int pass = 0; pass < 2; pass++) {
        int cnt = pass ? v->nsing : v->neq;
        for (int i = 0; i < cnt; i++) {
            double x = pass ? v->sing[i].x : v->eq[i].x, y = pass ? v->sing[i].y : v->eq[i].y;
            double d = hypot(x - x0, y - y0);
            if (!(d > 0)) continue;
            if (N->n < VF_NEAR) {
                N->x[N->n] = x; N->y[N->n] = y; N->tol[N->n] = 1e-3 * d; N->n++;
                continue;
            }
            /* replace the farthest kept */
            int far = 0;
            dmax = 0;
            for (int k = 0; k < N->n; k++) {
                double e = hypot(N->x[k] - x0, N->y[k] - y0);
                if (e > dmax) { dmax = e; far = k; }
            }
            if (d < dmax) { N->x[far] = x; N->y[far] = y; N->tol[far] = 1e-3 * d; }
        }
    }
}

static bool vf_near_hit(const VfNear* N, double x, double y) {
    for (int k = 0; k < N->n; k++)
        if (fabs(x - N->x[k]) < N->tol[k] && fabs(y - N->y[k]) < N->tol[k]) return true;
    return false;
}

/* The first return to the ray p0 + r u of the trajectory from p0 + r u
 * (forward in time): the distance along the ray after one full turn about
 * p0; INFINITY when it leaves the disc of radius rmax, 0 when it falls into
 * p0, NAN when it stalls, is undefined, reaches another stationary point, or
 * does not turn.  `box` (may be NULL) receives the turn's bounding box. */
static double vf_return_dir(PrScope* s, const VField* v, const VfNear* N, double x0, double y0, double ux,
                            double uy, double r, double rmax, double box[4], double sg) {
    double x = x0 + r * ux, y = y0 + r * uy, wind = 0, prev = atan2(y - y0, x - x0);
    if (box) { box[0] = box[1] = x; box[2] = box[3] = y; }
    for (int it = 0; it < 4000; it++) {
        if ((it & 63) == 0 && pr_expired(s)) return NAN;
        double dist = hypot(x - x0, y - y0);
        double px = x, py = y;
        if (!vf_step(s, v, &x, &y, 0.02 * dist, sg)) return NAN;
        double nd = hypot(x - x0, y - y0);
        if (nd > rmax) return INFINITY;
        if (nd < 1e-7 * r) return 0.0;
        if (vf_near_hit(N, x, y)) return NAN;
        double a = atan2(y - y0, x - x0), d = a - prev;
        while (d > M_PI) d -= 2 * M_PI;
        while (d <= -M_PI) d += 2 * M_PI;
        prev = a;
        double w0 = wind;
        wind += d;
        if (box) vf_box_add(box, x, y);
        /* a trajectory that has not begun to turn about p0 in 1000 steps
         * is going elsewhere */
        if (it == 1000 && fabs(wind) < 0.5) return NAN;
        if (fabs(wind) >= 2 * M_PI) {
            double t = (2 * M_PI - fabs(w0)) / fabs(d);
            double qx = px + t * (x - px), qy = py + t * (y - py);
            return (qx - x0) * ux + (qy - y0) * uy;
        }
    }
    return NAN;
}

static double vf_return(PrScope* s, const VField* v, const VfNear* N, double x0, double y0, double ux,
                        double uy, double r, double rmax, double box[4]) {
    return vf_return_dir(s, v, N, x0, y0, ux, uy, r, rmax, box, 1.0);
}

/* The drift of the return map at radius r, relative to r: > 0 outward. */
static double vf_drift(PrScope* s, const VField* v, const VfNear* N, double x0, double y0, double ux,
                       double uy, double r, double rmax) {
    double p = vf_return(s, v, N, x0, y0, ux, uy, r, rmax, NULL);
    if (isnan(p)) return NAN;
    if (isinf(p)) return INFINITY;
    return (p - r) / r;
}

#define VF_DRIFT_TOL 1e-4   /* below: a closed orbit to the integrator's accuracy */

/* Limit cycles about the centre (x0, y0) (an equilibrium or singular point
 * of index +1: every closed orbit encloses such points): the sign changes of
 * the return map's drift along a ray, over radii from 1e-3 L to 100 L,
 * refined by bisection.  Also reports whether every orbit that returns is
 * closed (*centre; a nonlinear centre), or the sign of the drift near the
 * point (*weak: a linear centre that is a weak focus). */
static void vf_cycles_about(PrScope* s, VField* v, int who, double x0, double y0, double L,
                            bool* centre, int* weak) {
    enum { K = 28 };
    double ux = cos(0.61), uy = sin(0.61);
    double r[K], dr[K], rmax = 1e3 * L;
    int nret = 0, nclosed = 0, inner = 0;
    VfNear N;
    vf_near_points(v, x0, y0, &N);
    bool escaped = false;
    for (int k = 0; k < K; k++) {
        r[k] = 1e-3 * L * pow(1e5, (double)k / (K - 1));
        /* beyond a trajectory that escapes there is no closed orbit about p0
         * (it would trap that trajectory): the rest escape too */
        dr[k] = escaped ? INFINITY : pr_expired(s) ? NAN : vf_drift(s, v, &N, x0, y0, ux, uy, r[k], rmax);
        if (isinf(dr[k])) escaped = true;
        if (isfinite(dr[k])) {
            nret++;
            if (fabs(dr[k]) <= VF_DRIFT_TOL) nclosed++;
            else if (k < 6 && inner == 0) inner = dr[k] > 0 ? 1 : -1;
        }
    }
    if (pr_debug())
        for (int k = 0; k < K; k++) fprintf(stderr, "[plotrange] cycle about (%g, %g): r %g drift %g\n", x0, y0, r[k], dr[k]);
    *centre = nret >= 3 && nclosed == nret;
    *weak = inner;
    for (int k = 0; k + 1 < K && v->ncyc < VF_MAX_CYC; k++) {
        double a = dr[k], b = dr[k + 1];
        if (isnan(a) || isnan(b) || fabs(a) <= VF_DRIFT_TOL || fabs(b) <= VF_DRIFT_TOL) continue;
        if ((a > 0) == (b > 0)) continue;
        /* a closed orbit between r[k] and r[k + 1] */
        double lo = r[k], hi = r[k + 1], dlo = a;
        bool ok = true;
        for (int it = 0; it < 40 && hi - lo > 1e-9 * hi; it++) {
            double m = sqrt(lo * hi), dm = vf_drift(s, v, &N, x0, y0, ux, uy, m, rmax);
            if (isnan(dm)) { ok = false; break; }
            if ((dm > 0) == (dlo > 0)) { lo = m; dlo = dm; }
            else hi = m;
        }
        if (!ok) continue;
        /* the cycle's box from one turn, followed in the direction in which
         * it attracts (an unstable cycle repels too fast to be followed
         * forward: r (r^2 - 1) (r^2 - 4) grows by e^150 a turn at r = 2) */
        double rc = sqrt(lo * hi), box[4];
        double p = vf_return_dir(s, v, &N, x0, y0, ux, uy, rc, rmax, box, a > 0 ? 1.0 : -1.0);
        if (!isfinite(p) || fabs(p - rc) > 1e-2 * rc) continue;
        VfCycle* c = &v->cyc[v->ncyc++];
        c->eq = who;
        c->px = x0 + rc * ux;
        c->py = y0 + rc * uy;
        memcpy(c->box, box, sizeof box);
        c->stable = a > 0 ? 1 : -1;
    }
}

/* Follow a separatrix from start (x, y) near saddle `sd`, with direction
 * sign sg; the window size W sets the escape radius and the arrival
 * tolerance. */
static void vf_follow(PrScope* s, VField* v, int sd, double x, double y, double sg, double W, VfSep* out) {
    const VfEq* e = &v->eq[sd];
    out->to = VF_TO_UNRESOLVED;
    out->box[0] = out->box[1] = e->x;
    out->box[2] = out->box[3] = e->y;
    vf_box_add(out->box, x, y);
    double cx = 0.5 * (v->win[0] + v->win[1]), cy = 0.5 * (v->win[2] + v->win[3]);
    double tol = 1e-3 * W;
    bool left = false;
    /* the equilibria within 1.2 W, refreshed every 32 steps (a step is at
     * most 0.01 W, so none closer than 0.5 W can be missed in between, and a
     * farther one does not shorten the step below its cap) */
    int* cand = malloc(sizeof(int) * (size_t)(v->neq > 0 ? v->neq : 1));
    int nc = 0;
    for (int it = 0; it < 20000; it++) {
        if ((it & 31) == 0) {
            if (pr_expired(s)) break;
            nc = 0;
            for (int i = 0; i < v->neq; i++)
                if (i == sd || hypot(v->eq[i].x - x, v->eq[i].y - y) <= 1.2 * W) cand[nc++] = i;
        }
        /* arrival at an equilibrium (the own saddle only once left behind) */
        double dmin = INFINITY;
        bool arrived = false;
        for (int k = 0; k < nc && !arrived; k++) {
            int i = cand[k];
            double d = hypot(v->eq[i].x - x, v->eq[i].y - y);
            if (i == sd) {
                if (d > 100 * tol) left = true;
                if (!left) { dmin = fmin(dmin, fmax(d, tol)); continue; }
            }
            if (d < tol) { out->to = i; arrived = true; }
            dmin = fmin(dmin, d);
        }
        if (arrived) break;
        if (hypot(x - cx, y - cy) > 5 * W) { out->to = VF_TO_ESCAPE; break; }
        double h = fmin(0.02 * dmin, 0.01 * W);
        if (!vf_step(s, v, &x, &y, h, sg)) break;
        vf_box_add(out->box, x, y);
    }
    free(cand);
}

static void vf_separatrices(PrScope* s, VField* v) {
    double W = fmax(v->win[1] - v->win[0], v->win[3] - v->win[2]);
    int done = 0;
    for (int i = 0; i < v->neq && done < VF_MAX_SADDLES && !pr_expired(s); i++) {
        const VfEq* e = &v->eq[i];
        if (e->type != VF_SADDLE) continue;
        if (e->x < v->win[0] || e->x > v->win[1] || e->y < v->win[2] || e->y > v->win[3]) continue;
        done++;
        double a = e->j[0], b = e->j[1], c = e->j[2], d = e->j[3];
        for (int br = 0; br < 2; br++) {
            double lam = br == 0 ? e->l[2] : e->l[0];   /* unstable, then stable */
            double v1[2] = { b, lam - a }, v2[2] = { lam - d, c }, *u = hypot(v1[0], v1[1]) >= hypot(v2[0], v2[1]) ? v1 : v2;
            double n = hypot(u[0], u[1]);
            if (!(n > 0)) continue;
            double eps = 1e-4 * fmin(W, fmin(vf_nearest_eq(v, e->x, e->y, i), W));
            for (int side = -1; side <= 1 && v->nsep < VF_MAX_SEP; side += 2) {
                VfSep* out = &v->sep[v->nsep];
                out->saddle = i;
                out->unstable = br == 0;
                vf_follow(s, v, i, e->x + side * eps * u[0] / n, e->y + side * eps * u[1] / n,
                          br == 0 ? 1.0 : -1.0, W, out);
                v->nsep++;
            }
        }
    }
}

/* ------------------------------------------------------------------ */
/* The window                                                          */
/* ------------------------------------------------------------------ */

/* The scale of the direction field about a lone point p0: the least radius
 * at which the directions at rho and at rho/2 differ by more than 0.3 rad
 * somewhere on the circle (a field homogeneous about p0 -- a linear one,
 * x/(x^2 + y^2) -- has the same directions at every radius, and no scale);
 * the window's half-width is twice that; 0 when there is none. */
static double vf_lone_half(PrScope* s, const VField* v, double x0, double y0) {
    double L = fmax(1.0, hypot(x0, y0));
    for (double rho = 1e-3 * L; rho <= 1e4 * L && !pr_expired(s); rho *= 1.25) {
        for (int k = 0; k < 16; k++) {
            double t = 2 * M_PI * (k + 0.3) / 16, ct = cos(t), st = sin(t), A[2], B[2];
            if (!vf_F(s, v, x0 + rho * ct, y0 + rho * st, A)) continue;
            if (!vf_F(s, v, x0 + 0.5 * rho * ct, y0 + 0.5 * rho * st, B)) continue;
            double na = hypot(A[0], A[1]), nb = hypot(B[0], B[1]);
            if (!(na > 0) || !(nb > 0)) continue;
            double cr = (A[0] * B[1] - A[1] * B[0]) / (na * nb), dt = (A[0] * B[0] + A[1] * B[1]) / (na * nb);
            if (fabs(atan2(cr, dt)) > 0.3) return 2 * rho;
        }
    }
    return 0;
}

/* Is p inside the (closed) box b? */
static bool vf_in(const double b[4], double x, double y) {
    return x >= b[0] && x <= b[1] && y >= b[2] && y <= b[3];
}

/* The least S on the 1-2-5 ladder (1e-6 .. 1e4) whose square [-S, S]^2
 * holds `need` equilibria; 0 when none does. */
static double vf_square_holding(const VField* v, int need) {
    static const double m125[3] = { 1, 2, 5 };
    for (int d = -6; d <= 4; d++)
        for (int j = 0; j < 3; j++) {
            double c = m125[j] * pow(10.0, d);
            int cnt = 0;
            for (int i = 0; i < v->neq; i++)
                if (fabs(v->eq[i].x) <= c && fabs(v->eq[i].y) <= c) cnt++;
            if (cnt >= need) return c;
        }
    return 0;
}

/* Choose the window from the point features (per axis their hull, or
 * pr_select's [-S, S] for infinitely many), then pad: VF_MARGIN of the larger
 * hull width each side; an axis with one coordinate takes the other's
 * width; a lone point the direction field's scale; a periodic axis two
 * periods.  False when there are no features. */
static bool vf_choose(PrScope* s, const VField* v, DVec f[2], bool unb[2], double r[4], bool periodic[2]) {
    double hull[4] = { 0, 0, 0, 0 };
    bool have[2] = { false, false }, spread[2] = { false, false };
    for (int a = 0; a < 2; a++) {
        periodic[a] = v->period[a] > 0 && !v->quasi[a];
        if (periodic[a]) {
            r[2 * a] = -v->period[a];
            r[2 * a + 1] = v->period[a];
            have[a] = spread[a] = true;
            hull[2 * a] = r[2 * a];
            hull[2 * a + 1] = r[2 * a + 1];
            continue;
        }
        pr_sort_unique(&f[a]);
        if (f[a].n == 0) continue;
        have[a] = true;
        if (unb[a] || pr_crowded_outer_decades(&f[a])) {
            /* infinitely many equilibria: [-S, S], the least S on the 1-2-5
             * ladder whose square holds five of them (counted in the plane:
             * the zeros of Sin[x y] crowd each axis near 0, far out along
             * the other) */
            double lo, hi, S = vf_square_holding(v, 5);
            if (S > 0) { lo = -S; hi = S; }
            else {
                PrHull H;
                if (!pr_select(&f[a], true, 12, 0, &lo, &hi, &H)) { lo = -PR_DEFAULT_HALF; hi = PR_DEFAULT_HALF; }
            }
            r[2 * a] = hull[2 * a] = lo;
            r[2 * a + 1] = hull[2 * a + 1] = hi;
            spread[a] = periodic[a] = true;   /* keep it as chosen */
            continue;
        }
        /* finitely many: every one is shown (an equilibrium far from the
         * others is still part of the portrait) */
        hull[2 * a] = f[a].v[0];
        hull[2 * a + 1] = f[a].v[f[a].n - 1];
        PrHull H;
        H.a = hull[2 * a];
        H.b = hull[2 * a + 1];
        spread[a] = H.b - H.a > 1e-9 * fmax(1.0, fabs(H.a) + fabs(H.b));
    }
    if (pr_debug())
        fprintf(stderr, "[plotrange] field: x %s [%g, %g] (%zu), y %s [%g, %g] (%zu)\n",
                have[0] ? (spread[0] ? "spread" : "one") : "none", hull[0], hull[1], f[0].n,
                have[1] ? (spread[1] ? "spread" : "one") : "none", hull[2], hull[3], f[1].n);
    if (!have[0] && !have[1]) return false;
    if (!spread[0] && !spread[1]) {
        /* a lone point (or one per axis): the field's own scale about it */
        double x0 = have[0] ? hull[0] : 0, y0 = have[1] ? hull[2] : 0;
        double h = vf_lone_half(s, v, x0, y0);
        if (!(h > 0)) h = VF_LONE_HALF;
        r[0] = x0 - h;
        r[1] = x0 + h;
        r[2] = y0 - h;
        r[3] = y0 + h;
        return true;
    }
    double Wmax = 0;
    for (int a = 0; a < 2; a++)
        if (spread[a] && !periodic[a]) Wmax = fmax(Wmax, hull[2 * a + 1] - hull[2 * a]);
    for (int a = 0; a < 2; a++) {
        if (periodic[a]) continue;
        if (spread[a]) {
            r[2 * a] = hull[2 * a] - VF_MARGIN * Wmax;
            r[2 * a + 1] = hull[2 * a + 1] + VF_MARGIN * Wmax;
        }
    }
    for (int a = 0; a < 2; a++) {
        if (spread[a]) continue;
        int b = 1 - a;
        double c = have[a] ? hull[2 * a] : 0, W = r[2 * b + 1] - r[2 * b];
        r[2 * a] = c - W / 2;
        r[2 * a + 1] = c + W / 2;
    }
    /* the neighbourhoods of the nodes, foci and centres in the window are
     * shown whole (they are a margin of their own: not padded again) */
    double r0[4];
    memcpy(r0, r, sizeof r0);
    for (int i = 0; i < v->neq; i++) {
        const VfEq* e = &v->eq[i];
        if (!(e->nb > 0) || !vf_in(r0, e->x, e->y)) continue;
        for (int a = 0; a < 2; a++) {
            if (periodic[a]) continue;
            double c = a ? e->y : e->x;
            r[2 * a] = fmin(r[2 * a], c - e->nb);
            r[2 * a + 1] = fmax(r[2 * a + 1], c + e->nb);
        }
    }
    /* no axis squashed beside the other */
    for (int a = 0; a < 2; a++) {
        int b = 1 - a;
        double W = r[2 * a + 1] - r[2 * a], Wo = r[2 * b + 1] - r[2 * b];
        if (!periodic[a] && W < VF_MIN_ASPECT * Wo) {
            double c = 0.5 * (r[2 * a] + r[2 * a + 1]);
            r[2 * a] = c - 0.5 * VF_MIN_ASPECT * Wo;
            r[2 * a + 1] = c + 0.5 * VF_MIN_ASPECT * Wo;
        }
    }
    return true;
}

/* The point features as per-axis coordinates: equilibria, isolated singular
 * points, bounding points of singular curves and of bounded nullclines, and
 * (with `orbits`) the boxes of the limit cycles and of the separatrices that
 * connect equilibria. */
static void vf_features(const VField* v, bool orbits, DVec f[2], bool unb[2]) {
    /* a family of equilibria is unbounded along an axis on which they differ
     * (the pendulum's lie on y == 0, a family in x only) */
    unb[0] = unb[1] = false;
    for (int i = 1; i < v->neq && v->eq_family; i++) {
        double sc = fmax(1.0, hypot(v->eq[0].x, v->eq[0].y));
        if (fabs(v->eq[i].x - v->eq[0].x) > 1e-7 * sc) unb[0] = true;
        if (fabs(v->eq[i].y - v->eq[0].y) > 1e-7 * sc) unb[1] = true;
    }
    for (int i = 0; i < v->neq; i++) {
        dv_push(&f[0], v->eq[i].x);
        dv_push(&f[1], v->eq[i].y);
    }
    for (int i = 0; i < v->nsing; i++) {
        dv_push(&f[0], v->sing[i].x);
        dv_push(&f[1], v->sing[i].y);
    }
    for (size_t k = 0; k < v->scurve.n; k++) {
        dv_push(&f[0], v->scurve.p[k].x);
        dv_push(&f[1], v->scurve.p[k].y);
    }
    for (int c = 0; c < 2; c++)
        for (size_t k = 0; k < v->ncl[c].n; k++) {
            dv_push(&f[0], v->ncl[c].p[k].x);
            dv_push(&f[1], v->ncl[c].p[k].y);
        }
    if (!orbits) return;
    for (int i = 0; i < v->ncyc; i++) {
        dv_push(&f[0], v->cyc[i].box[0]);
        dv_push(&f[0], v->cyc[i].box[1]);
        dv_push(&f[1], v->cyc[i].box[2]);
        dv_push(&f[1], v->cyc[i].box[3]);
    }
    for (int i = 0; i < v->nsep; i++) {
        if (v->sep[i].to < 0) continue;
        dv_push(&f[0], v->sep[i].box[0]);
        dv_push(&f[0], v->sep[i].box[1]);
        dv_push(&f[1], v->sep[i].box[2]);
        dv_push(&f[1], v->sep[i].box[3]);
    }
}

static bool vf_window(PrScope* s, const VField* v, bool orbits, double r[4], bool periodic[2]) {
    DVec f[2] = { DV_INIT, DV_INIT };
    bool unb[2];
    vf_features(v, orbits, f, unb);
    bool ok = vf_choose(s, v, f, unb, r, periodic);
    free(f[0].v);
    free(f[1].v);
    return ok;
}

/* ------------------------------------------------------------------ */
/* Opening a field                                                     */
/* ------------------------------------------------------------------ */

/* Is g a List of two components (a field), not a list of fields? */
static bool vf_is_field(const Expr* g) {
    if (head_name(g) != SYM_List || g->data.function.arg_count != 2) return false;
    for (int i = 0; i < 2; i++)
        if (head_name(g->data.function.args[i]) == SYM_List) return false;
    return true;
}

/* Is g a List of fields {{vx, vy}, {wx, wy}, ...}? */
static bool vf_is_field_list(const Expr* g) {
    if (head_name(g) != SYM_List || g->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < g->data.function.arg_count; i++)
        if (!vf_is_field(g->data.function.args[i])) return false;
    return true;
}

/* |F|^2 where every component is real, held (the samples read it at
 * numbers): the function the safeguards trim the window's domain by.
 * Sqrt[x]^2 evaluates to x, real where Sqrt[x] is not, hence the guard. */
static Expr* vf_guard(const Expr* comps) {
    size_t n = comps->data.function.arg_count;
    Expr** sq = malloc(sizeof(Expr*) * (n ? n : 1));
    Expr** re = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* c = comps->data.function.args[i];
        sq[i] = mk2(SYM_Power, expr_copy(c), expr_new_integer(2));
        re[i] = mk2(SYM_Equal, mk1(SYM_Im, expr_copy(c)), expr_new_integer(0));
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), sq, n);
    Expr* cond = expr_new_function(expr_new_symbol(SYM_And), re, n);
    free(sq);
    free(re);
    return mk2(SYM_If, cond, sum);
}

/* Everything the window and the routines read, for the field g = {P, Q}
 * (borrowed, evaluated): equilibria (Solve / NSolve, grid and Newton),
 * period, singular sets, nullclines, then about the provisional window the
 * limit cycles and the separatrices.  `orbits` false skips the last two. */
static void vf_open(PrScope* s, const Expr* g, VField* v, bool orbits) {
    memset(v, 0, sizeof *v);
    v->P = expr_copy(g->data.function.args[0]);
    v->Q = expr_copy(g->data.function.args[1]);
    prfn_init(&v->fP, s, v->P);
    prfn_init(&v->fQ, s, v->Q);
    Expr* comp[2] = { v->P, v->Q };
    for (int c = 0; c < 2; c++)
        for (int a = 0; a < 2; a++) {
            Expr* d = pr_derivative(s, comp[c], s->vars[a]);
            v->D[2 * c + a] = d;
            prfn_init(&v->fD[2 * c + a], s, d);
        }
    Expr* pair = mk2(SYM_List, expr_copy(v->P), expr_copy(v->Q));
    v->guard = vf_guard(pair);
    expr_free(pair);
    prfn_init(&v->fg, s, v->guard);

    /* equilibria: Solve, then the grids (whatever Solve declined or missed) */
    PrPts E = { NULL, 0, 0 };
    vf_solve_pts(s, mk2(SYM_List, expr_copy(v->P), expr_copy(v->Q)), VF_SOLVE_SECS, true, &E, &v->eq_family);
    for (size_t k = 0; k < E.n; k++) vf_add_eq(s, v, E.p[k].x, E.p[k].y);
    static const double S[3] = { 1, 10, 100 };
    for (int k = 0; k < 3 && !pr_expired(s); k++) vf_grid_equilibria(s, v, S[k]);
    if (pr_debug())
        fprintf(stderr, "[plotrange] field: %d equilibria (%zu from Solve%s), %.3f s left\n", v->neq, E.n,
                v->eq_family ? ", a family" : "", s->deadline - pr_now());
    free(E.p);
    /* the index of a degenerate equilibrium, from the winding number */
    for (int i = 0; i < v->neq; i++) {
        VfEq* e = &v->eq[i];
        if (e->type != VF_DEGEN) continue;
        double rho = fmin(1e-3 * fmax(1.0, hypot(e->x, e->y)), 0.25 * vf_nearest_eq(v, e->x, e->y, i));
        if (!vf_winding(s, v, e->x, e->y, rho, &e->index, NULL, NULL)) e->index = 0;
    }

    /* periodic directions of the field (both components together) */
    pair = mk2(SYM_List, expr_copy(v->P), expr_copy(v->Q));
    for (int a = 0; a < 2; a++) {
        v->period[a] = 0;
        if (mentions(pair, s->vars[a])) {
            double P = pr_period_q(s, pair, (size_t)a, &v->quasi[a]);
            if (P > 0) v->period[a] = P;
        }
    }
    expr_free(pair);

    double t0 = pr_now();
    vf_singular_sets(s, v);
    for (int c = 0; c < 2 && !pr_expired(s); c++) {
        Expr* num = pr_eval(s, mk1(SYM_Numerator, mk1(SYM_Together, expr_copy(comp[c]))));
        if (num && pr_mentions_any(s, num)) {
            vf_curve_points(s, num, &v->ncl[c]);
            v->ncl_unb[c] = vf_unbounded_curve(s, num);
        }
        expr_free(num);
    }
    if (pr_debug()) fprintf(stderr, "[plotrange] field: singular sets, nullclines %.3f s\n", pr_now() - t0);
    if (!orbits) return;

    /* the provisional window: what the closed orbits and separatrices are
     * sought in (and measured against) */
    bool per[2];
    if (!vf_window(s, v, false, v->win, per)) {
        v->win[0] = v->win[2] = -PR_DEFAULT_HALF;
        v->win[1] = v->win[3] = PR_DEFAULT_HALF;
    }
    /* the neighbourhoods of the nodes, foci and centres in it: out to the
     * scale of their direction field, at most halfway to the nearest other
     * equilibrium (only with another one: a lone point already has that
     * scale from vf_choose); then the window again */
    if (v->neq > 1) {
        bool any = false;
        for (int i = 0, done = 0; i < v->neq && done < 16 && !pr_expired(s); i++) {
            VfEq* e = &v->eq[i];
            if (e->type == VF_SADDLE || e->type == VF_DEGEN || !vf_in(v->win, e->x, e->y)) continue;
            done++;
            double h = vf_lone_half(s, v, e->x, e->y);
            e->nb = fmin(h, 0.5 * vf_nearest_eq(v, e->x, e->y, i));
            if (e->nb > 0) any = true;
        }
        if (any && !vf_window(s, v, false, v->win, per)) {
            v->win[0] = v->win[2] = -PR_DEFAULT_HALF;
            v->win[1] = v->win[3] = PR_DEFAULT_HALF;
        }
    }
    double L = 0.5 * fmax(v->win[1] - v->win[0], v->win[3] - v->win[2]);
    /* limit cycles about the points of index +1 in the window, nearest its
     * centre first */
    int order[VF_MAX_EQ], no = 0;
    double cx = 0.5 * (v->win[0] + v->win[1]), cy = 0.5 * (v->win[2] + v->win[3]);
    for (int i = 0; i < v->neq; i++)
        if (v->eq[i].index == 1 && vf_in(v->win, v->eq[i].x, v->eq[i].y)) order[no++] = i;
    for (int i = 1; i < no; i++)
        for (int j = i; j > 0; j--) {
            const VfEq* p = &v->eq[order[j]];
            const VfEq* q = &v->eq[order[j - 1]];
            if (hypot(p->x - cx, p->y - cy) >= hypot(q->x - cx, q->y - cy)) break;
            int t = order[j]; order[j] = order[j - 1]; order[j - 1] = t;
        }
    for (int k = 0; k < no && k < VF_MAX_CENTRES && !pr_expired(s); k++) {
        VfEq* e = &v->eq[order[k]];
        bool centre;
        int weak;
        vf_cycles_about(s, v, order[k], e->x, e->y, fmax(L, 1e-300), &centre, &weak);
        /* a linear centre is a nonlinear one only if the orbits close */
        if (e->type == VF_CENTER && !centre && weak) e->type = weak < 0 ? VF_SFOCUS : VF_UFOCUS;
    }
    for (int k = 0; k < v->nsing && k < VF_MAX_CENTRES && !pr_expired(s); k++) {
        if (v->sing[k].index != 1 || !vf_in(v->win, v->sing[k].x, v->sing[k].y)) continue;
        bool centre;
        int weak;
        vf_cycles_about(s, v, -1 - k, v->sing[k].x, v->sing[k].y, fmax(L, 1e-300), &centre, &weak);
    }
    if (pr_debug()) fprintf(stderr, "[plotrange] field: %d cycles %.3f s\n", v->ncyc, pr_now() - t0);
    vf_separatrices(s, v);
    if (pr_debug()) fprintf(stderr, "[plotrange] field: %d separatrices %.3f s\n", v->nsep, pr_now() - t0);
}

static void vf_close(VField* v) {
    prfn_free(&v->fP);
    prfn_free(&v->fQ);
    for (int k = 0; k < 4; k++) { prfn_free(&v->fD[k]); expr_free(v->D[k]); }
    prfn_free(&v->fg);
    expr_free(v->guard);
    expr_free(v->P);
    expr_free(v->Q);
    free(v->scurve.p);
    free(v->ncl[0].p);
    free(v->ncl[1].p);
}

/* The window for one field g (evaluated) in the open scope; false when the
 * field has no point features (the caller falls back to the components'
 * surface windows). */
static bool vf_estimate_one(PrScope* s, const Expr* g, double r[4]) {
    VField* v = malloc(sizeof *v);
    vf_open(s, g, v, true);
    bool periodic[2];
    bool ok = vf_window(s, v, true, r, periodic);
    if (ok && !pr_finalize_2d(s, &v->fg, r, periodic)) {
        /* the default window, domain-trimmed; else as is */
        static const bool np[2] = { false, false };
        r[0] = r[2] = -PR_DEFAULT_HALF;
        r[1] = r[3] = PR_DEFAULT_HALF;
        if (!pr_finalize_2d(s, &v->fg, r, np)) {
            r[0] = r[2] = -PR_DEFAULT_HALF;
            r[1] = r[3] = PR_DEFAULT_HALF;
        }
    }
    vf_close(v);
    free(v);
    return ok;
}

void plot_estimate_range_vector(Expr* body, Expr* xv, Expr* yv, double r[4]) {
    mth_msg_suppress_push();
    PrScope s;
    Expr* vars[2] = { xv, yv };
    pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
    pr_hp_budget = PR_HP_MAX_PROBES;
    Expr* g = pr_eval_body(&s, body);
    Expr* fields[64];
    size_t nf = 0;
    if (vf_is_field(g)) fields[nf++] = g;
    else if (vf_is_field_list(g))
        for (size_t i = 0; i < g->data.function.arg_count && nf < 64; i++) fields[nf++] = g->data.function.args[i];
    r[0] = r[2] = INFINITY;
    r[1] = r[3] = -INFINITY;
    Expr* flat = NULL;        /* the components of the fields with no point features */
    Expr* rest[128];
    size_t nrest = 0;
    double per = nf ? PR_BUDGET_2D / (double)nf : PR_BUDGET_2D;
    if (per < 0.5) per = 0.5;
    for (size_t i = 0; i < nf; i++) {
        double q[4];
        s.deadline = pr_now() + per * s.scale;
        if (vf_estimate_one(&s, fields[i], q)) {
            for (int a = 0; a < 2; a++) {
                if (q[2 * a] < r[2 * a]) r[2 * a] = q[2 * a];
                if (q[2 * a + 1] > r[2 * a + 1]) r[2 * a + 1] = q[2 * a + 1];
            }
        } else if (nrest + 2 <= 128) {
            rest[nrest++] = expr_copy(fields[i]->data.function.args[0]);
            rest[nrest++] = expr_copy(fields[i]->data.function.args[1]);
        }
    }
    if (nf == 0) rest[nrest++] = expr_copy(g);   /* not a field: read as a surface */
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    if (nrest) {
        /* no equilibrium, singular point, cycle or bounded nullcline: the
         * components' own surface windows (zero curves, periods, domains) */
        flat = expr_new_function(expr_new_symbol(SYM_List), rest, nrest);
        double q[4];
        plot_estimate_range_2d(flat, xv, yv, q);
        /* trimmed to where the whole field is defined ({Log[x], 1/y}: the
         * surface windows of the components are unioned, Log's domain lost) */
        mth_msg_suppress_push();
        pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
        Expr* fe = pr_eval_body(&s, flat);
        if (head_name(fe) == SYM_List && fe->data.function.arg_count > 0) {
            Expr* gd = vf_guard(fe);
            PrFn fg;
            prfn_init(&fg, &s, gd);
            bool per[2];
            for (int a = 0; a < 2; a++) {
                bool quasi = false;
                per[a] = mentions(fe, vars[a]) && pr_period_q(&s, fe, (size_t)a, &quasi) > 0 && !quasi;
            }
            double w[4];
            memcpy(w, q, sizeof w);
            if (pr_finalize_2d(&s, &fg, w, per)) memcpy(q, w, sizeof w);
            prfn_free(&fg);
            expr_free(gd);
        }
        expr_free(fe);
        pr_scope_close(&s);
        mth_msg_suppress_pop();
        expr_free(flat);
        for (int a = 0; a < 2; a++) {
            if (q[2 * a] < r[2 * a]) r[2 * a] = q[2 * a];
            if (q[2 * a + 1] > r[2 * a + 1]) r[2 * a + 1] = q[2 * a + 1];
        }
    }
    for (int a = 0; a < 2; a++)
        if (!pr_sane(&r[2 * a], &r[2 * a + 1])) {
            r[2 * a] = -PR_DEFAULT_HALF;
            r[2 * a + 1] = PR_DEFAULT_HALF;
        }
    for (int a = 0; a < 4; a++) r[a] = vf_tidy(r[a]);
}

/* ------------------------------------------------------------------ */
/* Builtins: the estimators                                             */
/* ------------------------------------------------------------------ */

static Expr* vf_range(double lo, double hi) {
    return mk2(SYM_List, expr_new_real(lo), expr_new_real(hi));
}

/* A window end rounded to a nice step by floor/ceil times the step carries
 * the product's rounding (-3 * 0.1 = -0.30000000000000004): such an end is
 * replaced by the short decimal it stands for when one lies within a few
 * ulps (an exact period end, 2 Pi, has none and is kept). */
static double vf_tidy(double v) {
    char buf[40];
    snprintf(buf, sizeof buf, "%.15g", v);
    int digits = 0;
    bool lead = true;
    for (const char* p = buf; *p && *p != 'e' && *p != 'E'; p++) {
        if (*p < '0' || *p > '9') continue;
        if (lead && *p == '0') continue;
        lead = false;
        digits++;
    }
    double w = strtod(buf, NULL);
    return (digits <= 10 && fabs(w - v) <= 4e-16 * fabs(v)) ? w : v;
}

static Expr* vf_box_expr(const double r[4]) {
    return mk2(SYM_List, vf_range(r[0], r[1]), vf_range(r[2], r[3]));
}

Expr* builtin_density_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 3) return NULL;
    Expr* vars[2];
    if (!pr_call_vars("DensityPlot`EstimatePlotRange", res, 2, vars)) return NULL;
    double r[4];
    plot_estimate_range_2d(res->data.function.args[0], vars[0], vars[1], r);
    expr_free(vars[0]);
    expr_free(vars[1]);
    return vf_box_expr(r);
}

static Expr* vf_estimate_call(const char* head, Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 3) return NULL;
    Expr* vars[2];
    if (!pr_call_vars(head, res, 2, vars)) return NULL;
    double r[4];
    plot_estimate_range_vector(res->data.function.args[0], vars[0], vars[1], r);
    expr_free(vars[0]);
    expr_free(vars[1]);
    return vf_box_expr(r);
}

Expr* builtin_vector_estimate_range(Expr* res) {
    return vf_estimate_call("VectorPlot`EstimatePlotRange", res);
}

Expr* builtin_stream_estimate_range(Expr* res) {
    return vf_estimate_call("StreamPlot`EstimatePlotRange", res);
}

/* ------------------------------------------------------------------ */
/* Builtins: the routines                                              */
/* ------------------------------------------------------------------ */

static Expr* vf_rule(const char* key, Expr* val) {
    return mk2(SYM_Rule, expr_new_string(key), val);
}

static Expr* vf_assoc(Expr** rules, size_t n) {
    Expr* a = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    return a;
}

static double vf_snap(double c, double sc) {
    return fabs(c) < 1e-10 * sc ? 0.0 : c;
}

static Expr* vf_point(double x, double y) {
    double sc = fmax(1.0, hypot(x, y));
    return mk2(SYM_List, expr_new_real(vf_snap(x, sc)), expr_new_real(vf_snap(y, sc)));
}

static Expr* vf_list(Expr** items, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), items, n);
}

/* The variables of a routine call: [field, {x, y}] or [field] (the two free
 * variables in canonical order). */
static bool vf_call_vars(const char* head, Expr* res, Expr* vars[2]) {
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

typedef Expr* (*VfRoutine)(PrScope* s, VField* v);

/* Runs a routine over the field of the call (a list of fields gives a list
 * of answers), quietly, under the budget; NULL (unevaluated) when the body
 * is not a field. */
static Expr* vf_call(const char* head, Expr* res, VfRoutine fn, bool orbits) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* vars[2];
    if (!vf_call_vars(head, res, vars)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
    pr_hp_budget = PR_HP_MAX_PROBES;
    Expr* g = pr_eval_body(&s, res->data.function.args[0]);
    Expr* out = NULL;
    if (vf_is_field(g) || vf_is_field_list(g)) {
        bool one = vf_is_field(g);
        size_t n = one ? 1 : g->data.function.arg_count;
        Expr** items = malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            s.deadline = pr_now() + PR_BUDGET_2D * s.scale / (double)n;
            VField* v = malloc(sizeof *v);
            vf_open(&s, one ? g : g->data.function.args[i], v, orbits);
            items[i] = fn(&s, v);
            vf_close(v);
            free(v);
        }
        out = one ? items[0] : vf_list(items, n);
        free(items);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    if (!out) {
        char* bs = expr_to_string(res->data.function.args[0]);
        mth_message(head, "field", "%s is not a vector field {vx, vy} or a list of them.", bs ? bs : "?");
        free(bs);
    }
    expr_free(vars[0]);
    expr_free(vars[1]);
    return out;
}

static int vf_eq_cmp(const void* a, const void* b) {
    const VfEq* p = a;
    const VfEq* q = b;
    if (p->x != q->x) return (p->x > q->x) - (p->x < q->x);
    return (p->y > q->y) - (p->y < q->y);
}

static Expr* vf_eigen(const VfEq* e) {
    Expr* l[2];
    for (int k = 0; k < 2; k++) {
        double re = e->l[2 * k], im = e->l[2 * k + 1];
        if (im == 0) l[k] = expr_new_real(re);
        else {
            Expr* c = mk2(SYM_Complex, expr_new_real(re), expr_new_real(im));
            l[k] = evaluate(c);
            expr_free(c);
        }
    }
    return mk2(SYM_List, l[0], l[1]);
}

static Expr* vf_eq_expr(const VfEq* e) {
    Expr* rules[4] = {
        vf_rule("Point", vf_point(e->x, e->y)),
        vf_rule("Type", expr_new_string(vf_type_name[e->type])),
        vf_rule("Eigenvalues", vf_eigen(e)),
        vf_rule("Index", expr_new_integer(e->index)),
    };
    return vf_assoc(rules, 4);
}

static Expr* vf_period_expr(const VField* v, int a) {
    if (v->period[a] > 0 && !v->quasi[a]) return expr_new_real(v->period[a]);
    if (v->period[a] > 0)
        return mk2(SYM_Missing, expr_new_string("QuasiPeriodic"), expr_new_real(v->period[a]));
    return expr_new_symbol(SYM_None);
}

/* An infinite set is answered by its members in the estimator's window. */
static bool vf_infinite(const VField* v) {
    return v->eq_family || (v->period[0] > 0 && !v->quasi[0]) || (v->period[1] > 0 && !v->quasi[1]);
}

static Expr* vf_equilibria_one(PrScope* s, VField* v) {
    double r[4];
    bool per[2];
    bool inf = vf_infinite(v) && v->neq > 0;
    if (inf && !vf_window(s, v, true, r, per)) inf = false;
    VfEq* sorted = malloc(sizeof(VfEq) * (size_t)(v->neq > 0 ? v->neq : 1));
    int n = 0;
    for (int i = 0; i < v->neq; i++)
        if (!inf || vf_in(r, v->eq[i].x, v->eq[i].y)) sorted[n++] = v->eq[i];
    qsort(sorted, (size_t)n, sizeof(VfEq), vf_eq_cmp);
    Expr** items = malloc(sizeof(Expr*) * (size_t)(n > 0 ? n : 1));
    for (int i = 0; i < n; i++) items[i] = vf_eq_expr(&sorted[i]);
    Expr* l = vf_list(items, (size_t)n);
    free(items);
    free(sorted);
    if (!inf) return l;
    Expr* rules[3] = {
        vf_rule("Points", l),
        vf_rule("Infinite", expr_new_symbol(SYM_True)),
        vf_rule("Period", mk2(SYM_List, vf_period_expr(v, 0), vf_period_expr(v, 1))),
    };
    return vf_assoc(rules, 3);
}

Expr* builtin_prv_equilibria(Expr* res) {
    return vf_call("VectorPlot`EstimatePlotRange`Equilibria", res, vf_equilibria_one, true);
}

/* A point list, or <|"Points" -> ..., "Infinite" -> True|> for an unbounded
 * curve. */
static Expr* vf_points_result(PrPts* P, bool infinite) {
    pts_sort_unique(P);
    Expr* l = pts_list(P);
    if (!infinite) return l;
    Expr* rules[2] = { vf_rule("Points", l), vf_rule("Infinite", expr_new_symbol(SYM_True)) };
    return vf_assoc(rules, 2);
}

static Expr* vf_singularities_one(PrScope* s, VField* v) {
    (void)s;
    Expr** items = malloc(sizeof(Expr*) * (size_t)(v->nsing > 0 ? v->nsing : 1));
    for (int i = 0; i < v->nsing; i++) {
        Expr* rules[3] = {
            vf_rule("Point", vf_point(v->sing[i].x, v->sing[i].y)),
            vf_rule("Type", expr_new_string(vf_sing_type(&v->sing[i]))),
            vf_rule("Index", expr_new_integer(v->sing[i].index)),
        };
        items[i] = vf_assoc(rules, 3);
    }
    Expr* pts = vf_list(items, (size_t)v->nsing);
    free(items);
    Expr* rules[2] = {
        vf_rule("Points", pts),
        vf_rule("Curves", vf_points_result(&v->scurve, v->scurve_unb)),
    };
    return vf_assoc(rules, 2);
}

Expr* builtin_prv_singularities(Expr* res) {
    return vf_call("VectorPlot`EstimatePlotRange`Singularities", res, vf_singularities_one, false);
}

static Expr* vf_nullclines_one(PrScope* s, VField* v) {
    (void)s;
    Expr* rules[2] = {
        vf_rule("XNullcline", vf_points_result(&v->ncl[0], v->ncl_unb[0])),
        vf_rule("YNullcline", vf_points_result(&v->ncl[1], v->ncl_unb[1])),
    };
    return vf_assoc(rules, 2);
}

Expr* builtin_prv_nullclines(Expr* res) {
    return vf_call("VectorPlot`EstimatePlotRange`Nullclines", res, vf_nullclines_one, false);
}

static Expr* vf_centre_point(const VField* v, int who) {
    if (who >= 0) return vf_point(v->eq[who].x, v->eq[who].y);
    int k = -1 - who;
    return vf_point(v->sing[k].x, v->sing[k].y);
}

static Expr* vf_cycles_one(PrScope* s, VField* v) {
    (void)s;
    Expr** items = malloc(sizeof(Expr*) * (size_t)(v->ncyc > 0 ? v->ncyc : 1));
    for (int i = 0; i < v->ncyc; i++) {
        const VfCycle* c = &v->cyc[i];
        Expr* rules[4] = {
            vf_rule("Around", vf_centre_point(v, c->eq)),
            vf_rule("Point", vf_point(c->px, c->py)),
            vf_rule("Extent", vf_box_expr(c->box)),
            vf_rule("Stability", expr_new_string(c->stable > 0 ? "Stable" : "Unstable")),
        };
        items[i] = vf_assoc(rules, 4);
    }
    Expr* out = vf_list(items, (size_t)v->ncyc);
    free(items);
    return out;
}

Expr* builtin_prv_limit_cycles(Expr* res) {
    return vf_call("VectorPlot`EstimatePlotRange`LimitCycles", res, vf_cycles_one, true);
}

static Expr* vf_separatrices_one(PrScope* s, VField* v) {
    (void)s;
    Expr** items = malloc(sizeof(Expr*) * (size_t)(v->nsep > 0 ? v->nsep : 1));
    for (int i = 0; i < v->nsep; i++) {
        const VfSep* p = &v->sep[i];
        Expr* to;
        if (p->to >= 0) to = vf_point(v->eq[p->to].x, v->eq[p->to].y);
        else if (p->to == VF_TO_ESCAPE) to = expr_new_symbol(SYM_Infinity);
        else to = mk1(SYM_Missing, expr_new_string("Unresolved"));
        Expr* rules[4] = {
            vf_rule("Saddle", vf_point(v->eq[p->saddle].x, v->eq[p->saddle].y)),
            vf_rule("Manifold", expr_new_string(p->unstable ? "Unstable" : "Stable")),
            vf_rule(p->unstable ? "To" : "From", to),
            vf_rule("Extent", vf_box_expr(p->box)),
        };
        items[i] = vf_assoc(rules, 4);
    }
    Expr* out = vf_list(items, (size_t)v->nsep);
    free(items);
    return out;
}

Expr* builtin_prv_separatrices(Expr* res) {
    return vf_call("VectorPlot`EstimatePlotRange`Separatrices", res, vf_separatrices_one, true);
}
