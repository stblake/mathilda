/* plotrange_curves.c -- plot ranges for the curve plots:
 *
 *   ContourPlot`EstimatePlotRange[f | lhs == rhs | {...}, x, y]
 *   RegionPlot`EstimatePlotRange[ineq, x, y]
 *   ParametricPlot`EstimatePlotRange[{x, y}, t] / [{x, y}, u, v]
 *   PolarPlot`EstimatePlotRange[r, theta]
 *
 * and the iterator-less ContourPlot / RegionPlot / ParametricPlot / PolarPlot
 * forms (plot_auto_range_rewrite_kind, plotrange.c).  Built on the Plot and
 * Plot3D estimators: ContourPlot of a function is the 2-D estimator outright.
 * Design: docs/design/plot_range_estimation.md §14. */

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

/* ------------------------------------------------------------------ */
/* Small helpers                                                       */
/* ------------------------------------------------------------------ */

/* A window end rounded to a nice step by floor/ceil times the step carries
 * the product's rounding (12 * 0.1 = 1.2000000000000002): such an end is
 * replaced by the short decimal it stands for, when one lies within a few
 * ulps (an exact period end, Pi, has no short decimal and is kept). */
double pc_tidy(double v) {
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

static void pc_tidy_box(double r[4]) {
    for (int i = 0; i < 4; i++) r[i] = pc_tidy(r[i]);
}

static Expr* pr_range_list2(double lo, double hi) {
    return mk2(SYM_List, expr_new_real(lo), expr_new_real(hi));
}

static Expr* pr_box_list(const double r[4]) {
    return mk2(SYM_List, pr_range_list2(r[0], r[1]), pr_range_list2(r[2], r[3]));
}

/* ================================================================== */
/* Implicit curves h(x, y) == 0: ContourPlot equations, RegionPlot      */
/* boundaries                                                           */
/* ================================================================== */

/* The feature points of a curve, by kind.  The values stay below PR_SRC_N:
 * pr_solve_2d keeps per-tag bookkeeping indexed by them. */
enum {
    PC_XEXT = 1,    /* extremes of x on the curve: h == 0, h_y == 0       */
    PC_YEXT,        /* extremes of y: h == 0, h_x == 0                    */
    PC_SING,        /* singular points: h == h_x == h_y == 0              */
    PC_NEAR,        /* nearest / farthest from the origin: x h_y == y h_x  */
    PC_AXIS,        /* crossings of the axes: h(x, 0), h(0, y)            */
    PC_GRID,        /* the extreme crossings of the finest grid that holds
                       the whole curve                                    */
    PC_INTER,       /* intersections of two curves                        */
    PC_ASYM         /* where a branch has come close to its asymptote     */
};

#define PC_MAX_ASYM    16
#define PC_GRID_N      61      /* nodes per axis of a curve grid */
#define PC_SOLVE_SECS  0.04
#define PC_BUDGET      1.0     /* seconds per curve set, scaled */

/* An asymptote of an unbounded branch: y == m x + c, or x == c (vertical);
 * (ux, uy) the branch's outward direction, delta its offset
 * ux y - uy x on the line. */
typedef struct {
    double m, c;
    bool vertical;
    double ux, uy, delta;
    double theta;      /* the branch's angle on the circle of radius 100 */
} PcAsym;

typedef struct {
    Expr*  h;               /* owned: the curve is h == 0 */
    Expr*  hx, *hy;         /* owned partials (NULL: none) */
    Expr*  num;             /* owned: Numerator[Together[h]] (NULL: h itself) */
    PrFn   f, fx, fy, fn;   /* h, its partials, the numerator (the far scans) */
    PrPts  pts;             /* feature points, tagged PC_* */
    bool   family;          /* a Solve family: infinitely many features */
    bool   unbounded;       /* a branch leaves every grid */
    bool   any;             /* real points were found */
    double per[2];          /* periods (0: none) */
    PcAsym asym[PC_MAX_ASYM];
    int    nasym;
} PcCurve;

/* h's value at (x, y); false when not a finite real. */
static bool pc_at(PrScope* s, const PrFn* f, double x, double y, double* v) {
    double xs[2] = { x, y };
    return prfn_eval(s, f, xs, v);
}

/* Solve a system (a List of expressions == 0, owned) and add the solutions
 * as points tagged `tag`; NSolve on the box |x|, |y| < 100 when Solve
 * declines.  A family marks the curve. */
static void pc_solve_pts(PrScope* s, PcCurve* c, Expr* eqs, unsigned char tag, PrPts* out) {
    PrPool2 tmp;
    memset(&tmp, 0, sizeof tmp);
    DVec fx = DV_INIT, fy = DV_INIT;
    fx.cur = fy.cur = tag;
    pr_solve_2d(s, eqs, &fx, &fy, PC_SOLVE_SECS, true, NULL, &tmp);
    for (size_t i = 0; i < tmp.pts.n; i++) pts_push(out, tmp.pts.p[i].x, tmp.pts.p[i].y, tag, 0.0);
    if (tmp.unb_src[tag] && c) c->family = true;
    free(tmp.pts.p);
    free(fx.v);
    free(fy.v);
}

/* Is the gradient of h at p negligible beside its size a little way off: a
 * singular point (the crossing of the lemniscate, a cusp, an isolated point)? */
static bool pc_singular_at(PrScope* s, const PcCurve* c, double x, double y) {
    if (!c->fx.body || !c->fy.body) return false;
    double gx, gy;
    if (!pc_at(s, &c->fx, x, y, &gx) || !pc_at(s, &c->fy, x, y, &gy)) return false;
    double g0 = hypot(gx, gy), g1 = 0, d = 1e-3 * fmax(1.0, hypot(x, y));
    static const double dir[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
    for (int k = 0; k < 4; k++) {
        double ax, ay;
        if (pc_at(s, &c->fx, x + d * dir[k][0], y + d * dir[k][1], &ax)
            && pc_at(s, &c->fy, x + d * dir[k][0], y + d * dir[k][1], &ay))
            g1 = fmax(g1, hypot(ax, ay));
    }
    return g1 > 0 && g0 <= 1e-6 * g1;
}

/* Is the function identically zero (at seven scattered points)? */
static bool pc_zero_everywhere(PrScope* s, const PrFn* f) {
    static const double p[7][2] = { { 0.37, 1.13 }, { 1.71, -0.52 }, { -2.9, 3.3 }, { 0.11, -2.4 },
                                    { 4.7, 0.83 }, { -0.62, -0.29 }, { 7.3, -5.1 } };
    int n = 0;
    for (int i = 0; i < 7; i++) {
        double v;
        if (!pc_at(s, f, p[i][0], p[i][1], &v)) continue;
        if (fabs(v) > 1e-12) return false;
        n++;
    }
    return n >= 3;
}

/* Bisect a sign change of h along the segment p -> q (h(p), h(q) of strict
 * opposite signs); true, with the crossing in out[], when it is a zero and
 * not a pole across which h changes sign (|h| must shrink). */
static bool pc_bisect(PrScope* s, const PrFn* f, const double p0[2], double hp, const double q0[2],
                      double hq, int iters, double out[2]) {
    double p[2] = { p0[0], p0[1] }, q[2] = { q0[0], q0[1] }, ha = hp, hb = hq;
    for (int it = 0; it < iters; it++) {
        double m[2] = { 0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]) }, hm;
        if (!pc_at(s, f, m[0], m[1], &hm)) return false;
        if (hm == 0) { p[0] = q[0] = m[0]; p[1] = q[1] = m[1]; ha = hb = 0; break; }
        if ((hm > 0) == (ha > 0)) { p[0] = m[0]; p[1] = m[1]; ha = hm; }
        else { q[0] = m[0]; q[1] = m[1]; hb = hm; }
    }
    if (fmin(fabs(ha), fabs(hb)) > fmax(fabs(hp), fabs(hq))) return false;   /* a pole */
    out[0] = 0.5 * (p[0] + q[0]);
    out[1] = 0.5 * (p[1] + q[1]);
    return true;
}

/* The curve on grids [-S, S]^2, S = 1, 10, 100: every crossing of h along a
 * grid line, bisected.  The finest grid whose crossings all stay clear of
 * its edge holds the whole curve: its extreme crossings become features
 * (placed to the grid step).  A curve with crossings at the edge of every
 * grid is unbounded.  Along an axis in which the curve is periodic the grid
 * spans two periods at every scale and its edges do not count (y == Sin[x]
 * is held in y by [-1, 1] on the strip). */
static void pc_grid(PrScope* s, PcCurve* c) {
    enum { N = PC_GRID_N };
    static const double scales[3] = { 1.0, 10.0, 100.0 };
    if (c->per[0] > 0 && c->per[1] > 0) return;
    double* v = malloc(sizeof(double) * N * N);
    unsigned char* d = malloc(N * N);
    bool done_loc = false, any = false;
    for (int k = 0; k < 3 && !pr_expired(s); k++) {
        double S[2], hs[2];
        for (int a = 0; a < 2; a++) {
            S[a] = c->per[a] > 0 ? c->per[a] : scales[k];
            hs[a] = 2 * S[a] / (N - 1);
        }
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                d[i * N + j] = pc_at(s, &c->f, -S[0] + hs[0] * i, -S[1] + hs[1] * j, &v[i * N + j]);
        double ext[4][2] = { { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 } };   /* min x, max x, min y, max y */
        int cnt = 0;
        bool edge = false;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                for (int dir = 0; dir < 2; dir++) {
                    int i2 = i + (dir == 0), j2 = j + (dir == 1);
                    if (i2 >= N || j2 >= N) continue;
                    int a = i * N + j, b = i2 * N + j2;
                    if (!d[a] || !d[b]) continue;
                    bool cross = (v[a] > 0 && v[b] < 0) || (v[a] < 0 && v[b] > 0);
                    double pt[2];
                    if (cross) {
                        double p[2] = { -S[0] + hs[0] * i, -S[1] + hs[1] * j };
                        double q[2] = { -S[0] + hs[0] * i2, -S[1] + hs[1] * j2 };
                        if (!pc_bisect(s, &c->f, p, v[a], q, v[b], 24, pt)) continue;
                    } else if (v[a] == 0 && dir == 0) {
                        pt[0] = -S[0] + hs[0] * i;
                        pt[1] = -S[1] + hs[1] * j;
                    } else {
                        continue;
                    }
                    if (cnt == 0 || pt[0] < ext[0][0]) { ext[0][0] = pt[0]; ext[0][1] = pt[1]; }
                    if (cnt == 0 || pt[0] > ext[1][0]) { ext[1][0] = pt[0]; ext[1][1] = pt[1]; }
                    if (cnt == 0 || pt[1] < ext[2][1]) { ext[2][0] = pt[0]; ext[2][1] = pt[1]; }
                    if (cnt == 0 || pt[1] > ext[3][1]) { ext[3][0] = pt[0]; ext[3][1] = pt[1]; }
                    cnt++;
                    for (int ax = 0; ax < 2; ax++)
                        if (!(c->per[ax] > 0) && fabs(pt[ax]) > S[ax] - hs[ax]) edge = true;
                }
            }
        if (cnt) any = true;
        if (cnt && !edge && !done_loc) {
            done_loc = true;
            for (int e = 0; e < 4; e++)
                if (!(c->per[e / 2] > 0))
                    pts_push(&c->pts, ext[e][0], ext[e][1], PC_GRID, fmax(hs[0], hs[1]));
        }
        if (k == 2 && cnt && edge && !done_loc) c->unbounded = true;
    }
    if (any) c->any = true;
    free(v);
    free(d);
}

/* The crossings of the curve with the circle of radius rho, as angles, each
 * bisected to machine precision; at most `max`. */
static int pc_circle(PrScope* s, const PrFn* f, double rho, double th0, double th1, int M,
                     double* th, int max) {
    double* v = malloc(sizeof(double) * (M + 1));
    unsigned char* d = malloc(M + 1);
    for (int i = 0; i <= M; i++) {
        double t = th0 + (th1 - th0) * i / M;
        d[i] = pc_at(s, f, rho * cos(t), rho * sin(t), &v[i]);
    }
    int n = 0;
    for (int i = 0; i < M && n < max; i++) {
        if (!d[i] || !d[i + 1]) continue;
        if (!((v[i] > 0 && v[i + 1] < 0) || (v[i] < 0 && v[i + 1] > 0))) continue;
        double a = th0 + (th1 - th0) * i / M, b = th0 + (th1 - th0) * (i + 1) / M;
        double ha = v[i], hb = v[i + 1];
        for (int it = 0; it < 64; it++) {
            double m = 0.5 * (a + b), hm;
            if (!pc_at(s, f, rho * cos(m), rho * sin(m), &hm)) break;
            if (hm == 0) { a = b = m; ha = hb = 0; break; }
            if ((hm > 0) == (ha > 0)) { a = m; ha = hm; } else { b = m; hb = hm; }
        }
        if (fmin(fabs(ha), fabs(hb)) > fmax(fabs(v[i]), fabs(v[i + 1]))) continue;   /* a pole */
        th[n++] = 0.5 * (a + b);
    }
    free(v);
    free(d);
    return n;
}

static double pc_angdist(double a, double b) {
    double d = fmod(fabs(a - b), 2 * M_PI);
    return d > M_PI ? 2 * M_PI - d : d;
}

static double pc_snap(double v) {
    if (fabs(v) < 1e-6) return 0.0;
    double r = floor(v * 1e6 + 0.5) / 1e6;
    return fabs(r - v) < 1e-6 * fmax(1.0, fabs(v)) ? r : v;
}

/* The crossings of the curve with the boundary of the square [-rho, rho]^2,
 * as points: each edge is sampled (M points) and every sign change bisected
 * in the edge's own coordinate, which keeps a crossing near an axis exact to
 * machine precision (x y == 1 meets the edge x = 10^8 at y = 10^-8, an angle
 * no double resolves near Pi/2).  At most `max`. */
static int pc_square(PrScope* s, const PrFn* f, const PrFn* orig, double rho, int M, double (*pt)[2],
                     int max) {
    double* v = malloc(sizeof(double) * (M + 1));
    unsigned char* d = malloc(M + 1);
    int n = 0;
    for (int e = 0; e < 4 && n < max; e++) {
        /* edge e: x = +-rho (e = 0, 1) with t = y, or y = +-rho (e = 2, 3) with t = x */
        double fixed = (e % 2) ? -rho : rho;
#define PC_EDGE_PT(t, X, Y) do { if (e < 2) { X = fixed; Y = (t); } else { X = (t); Y = fixed; } } while (0)
        for (int i = 0; i <= M; i++) {
            double t = -rho + 2 * rho * i / M, X, Y;
            PC_EDGE_PT(t, X, Y);
            d[i] = pc_at(s, f, X, Y, &v[i]);
        }
        for (int i = 0; i <= M && n < max; i++) {
            /* an exact zero at a sample (the corner of x^2 - y^2 - 1 at
             * 10^8 evaluates to 0), not one of a run */
            if (d[i] && v[i] == 0 && (i == 0 || !d[i - 1] || v[i - 1] != 0)
                && (i == M || !d[i + 1] || v[i + 1] != 0)) {
                double X, Y;
                PC_EDGE_PT(-rho + 2 * rho * i / M, X, Y);
                pt[n][0] = X;
                pt[n][1] = Y;
                n++;
                continue;
            }
            if (i == M || !d[i] || !d[i + 1]) continue;
            if (!((v[i] > 0 && v[i + 1] < 0) || (v[i] < 0 && v[i + 1] > 0))) continue;
            double a = -rho + 2 * rho * i / M, b = -rho + 2 * rho * (i + 1) / M;
            double ha = v[i], hb = v[i + 1];
            for (int it = 0; it < 80; it++) {
                double m = 0.5 * (a + b), hm, X, Y;
                if (m == a || m == b) break;
                PC_EDGE_PT(m, X, Y);
                if (!pc_at(s, f, X, Y, &hm)) break;
                if (hm == 0) { a = b = m; ha = hb = 0; break; }
                if ((hm > 0) == (ha > 0)) { a = m; ha = hm; } else { b = m; hb = hm; }
            }
            if (fmin(fabs(ha), fabs(hb)) > fmax(fabs(v[i]), fabs(v[i + 1]))) continue;   /* a pole */
            double X, Y;
            PC_EDGE_PT(0.5 * (a + b), X, Y);
            if (orig && orig != f) {
                /* a zero of the numerator only (x y - Sin[x] of y - Sin[x]/x
                 * along x = 0) is not on the curve: h there is not small
                 * beside h a step of rho/100 along the edge */
                double h0, h1, X1, Y1, t1 = 0.5 * (a + b) + (0.5 * (a + b) > 0 ? -0.01 : 0.01) * rho;
                PC_EDGE_PT(t1, X1, Y1);
                if (!pc_at(s, orig, X, Y, &h0) || !pc_at(s, orig, X1, Y1, &h1)
                    || !(fabs(h0) <= 1e-6 * fabs(h1)))
                    continue;
            }
            pt[n][0] = X;
            pt[n][1] = Y;
            n++;
        }
#undef PC_EDGE_PT
    }
    free(v);
    free(d);
    return n;
}

/* The asymptotes of the curve's unbounded branches.  Each branch is followed
 * across the squares of half-width 10^2 .. 10^8 (its crossings matched by
 * direction); the chord between two consecutive crossings is a line whose
 * direction and offset settle when the branch has an asymptote (x y == 1:
 * y == 0) and keep turning or drifting when it does not (a parabola, Log). */
static void pc_asymptotes(PrScope* s, PcCurve* c) {
    enum { NR = 7, MAXC = 32 };
    double pt[NR][MAXC][2];
    int n[NR];
    for (int k = 0; k < NR; k++) {
        if (pr_expired(s)) return;
        n[k] = pc_square(s, &c->fn, &c->f, pow(10.0, 2 + k), 900, pt[k], MAXC);
    }
    for (int i = 0; i < n[0] && c->nasym < PC_MAX_ASYM; i++) {
        /* follow the branch outward */
        double px[NR], py[NR], ux[NR], uy[NR], dl[NR];
        px[0] = pt[0][i][0];
        py[0] = pt[0][i][1];
        bool ok = true;
        for (int k = 1; k < NR && ok; k++) {
            int best = -1;
            double bd = 0.1, a0 = atan2(py[k - 1], px[k - 1]);
            for (int j = 0; j < n[k]; j++) {
                double dd = pc_angdist(atan2(pt[k][j][1], pt[k][j][0]), a0);
                if (dd < bd) { bd = dd; best = j; }
            }
            if (best < 0) ok = false;
            else { px[k] = pt[k][best][0]; py[k] = pt[k][best][1]; }
        }
        if (!ok) continue;
        for (int k = 1; k < NR; k++) {
            double dx = px[k] - px[k - 1], dy = py[k] - py[k - 1], L = hypot(dx, dy);
            ux[k] = dx / L;
            uy[k] = dy / L;
            dl[k] = ux[k] * py[k] - uy[k] * px[k];
        }
        /* settled over the last three squares */
        double dang = fabs(atan2(ux[NR - 1] * uy[NR - 2] - uy[NR - 1] * ux[NR - 2],
                                 ux[NR - 1] * ux[NR - 2] + uy[NR - 1] * uy[NR - 2]));
        double dd = fabs(dl[NR - 1] - dl[NR - 2]);
        if (pr_debug())
            fprintf(stderr, "[plotrange] branch (%g, %g): dang %g, offsets %g %g\n", px[0], py[0], dang,
                    dl[NR - 2], dl[NR - 1]);
        if (!(dang < 1e-4 && dd <= 1e-3 * (1 + fabs(dl[NR - 1])))) continue;
        PcAsym A;
        A.ux = ux[NR - 1];
        A.uy = uy[NR - 1];
        A.delta = pc_snap(dl[NR - 1]);
        A.theta = atan2(py[0], px[0]);
        A.vertical = fabs(A.ux) < 1e-6 * fabs(A.uy);
        if (A.vertical) { A.m = 0; A.c = pc_snap(-A.delta / A.uy); }
        else { A.m = pc_snap(A.uy / A.ux); A.c = pc_snap(A.delta / A.ux); }
        c->asym[c->nasym++] = A;
    }
}

/* Add (or make exact) the asymptote with outward direction (ux, uy) and
 * offset delta = ux y - uy x on the line, found from the asymptotic
 * behaviour of an explicit graph. */
static void pc_merge_asym(PcCurve* c, double ux, double uy, double delta, double theta) {
    PcAsym A;
    A.ux = ux;
    A.uy = uy;
    A.delta = pc_snap(delta);
    A.theta = theta;
    A.vertical = fabs(ux) < 1e-6 * fabs(uy);
    if (A.vertical) { A.m = 0; A.c = pc_snap(-A.delta / A.uy); }
    else { A.m = pc_snap(A.uy / A.ux); A.c = pc_snap(A.delta / A.ux); }
    for (int i = 0; i < c->nasym; i++) {
        PcAsym* B = &c->asym[i];
        if (B->ux * ux + B->uy * uy > 1 - 1e-6 && fabs(B->delta - A.delta) <= 1e-3 * (1 + fabs(A.delta))) {
            A.theta = B->theta;          /* the scan's branch angle is measured */
            *B = A;
            return;
        }
    }
    if (c->nasym < PC_MAX_ASYM) c->asym[c->nasym++] = A;
}

/* A curve that is the graph of a function -- h linear in y with a
 * coefficient free of y (y == f(x), x y == 1), or likewise in x -- has its
 * horizontal and oblique asymptotes given exactly by the asymptotic
 * behaviour of that function (Plot`EstimatePlotRange`AsymptoticBehavior):
 * each one found by the scan is replaced by it, and one the scan missed (a
 * slow approach that had not settled by 10^8) is added. */
static void pc_explicit_asymptotes(PrScope* s, PcCurve* c) {
    for (int a = 0; a < 2 && !pr_expired(s); a++) {
        Expr* v = s->vars[1 - a];          /* solved for: y (a = 0), x (a = 1) */
        Expr* u = s->vars[a];              /* the graph's variable */
        Expr* hv = a == 0 ? c->hy : c->hx;
        if (!hv || mentions(hv, v) || pc_zero_everywhere(s, a == 0 ? &c->fy : &c->fx)) continue;
        Expr* fe = pr_guarded(s, mk1(SYM_Together, mk2(SYM_Plus, expr_copy(v),
            mk2(SYM_Times, expr_new_integer(-1), mk2(SYM_Times, expr_copy(c->h),
                                                     mk2(SYM_Power, expr_copy(hv), expr_new_integer(-1)))))),
            0.05);
        if (!fe || mentions(fe, v) || !mentions(fe, u)) { expr_free(fe); continue; }
        PrScope s1;
        pr_scope_open(&s1, &u, 1, 0);
        s1.deadline = s->deadline;
        PrFn ff;
        prfn_init(&ff, &s1, fe);
        for (int side = -1; side <= 1; side += 2) {
            PrAsym A;
            pr_asymptotic(&s1, fe, &ff, side, &A);
            if (A.has_line && (A.kind == PA_CONSTANT || A.kind == PA_LINEAR)) {
                /* v == p u + q along u -> side Infinity */
                double p = A.a, q = A.b, nrm = hypot(1.0, p);
                double du = side / nrm, dv = side * p / nrm;          /* outward, in (u, v) */
                double ux = a == 0 ? du : dv, uy = a == 0 ? dv : du;
                double X = side * 100 / nrm, Y = p * X + q;           /* the line near radius 100 */
                double px = a == 0 ? X : Y, py = a == 0 ? Y : X;
                pc_merge_asym(c, ux, uy, ux * py - uy * px, atan2(py, px));
            }
            pr_asym_free(&A);
        }
        prfn_free(&ff);
        pr_scope_close(&s1);
        expr_free(fe);
    }
}

/* Open a curve h == 0 (h owned) and find its features. */
static void pc_curve_open(PrScope* s, Expr* h, PcCurve* c, bool asymptotes) {
    memset(c, 0, sizeof *c);
    c->h = h;
    Expr* x = s->vars[0];
    Expr* y = s->vars[1];
    c->hx = pr_derivative(s, h, x);
    c->hy = pr_derivative(s, h, y);
    prfn_init(&c->f, s, h);
    prfn_init(&c->fx, s, c->hx);
    prfn_init(&c->fy, s, c->hy);
    /* the far scans read the numerator of Together[h]: a branch hugging a
     * pole line (y == (2 x^2 + 1)/(x - 1) beside x = 1) crosses an edge
     * between two samples that straddle the pole too, so h itself shows no
     * sign change there; its numerator has no pole */
    Expr* num = pr_guarded(s, mk1(SYM_Numerator, mk1(SYM_Together, expr_copy(h))), 0.05);
    if (num && pr_mentions_any(s, num) && !expr_eq(num, h)
        && pr_leaf_count(num, PR_MAX_LEAVES + 1) <= PR_MAX_LEAVES) {
        c->num = num;
        prfn_init(&c->fn, s, num);
    } else {
        expr_free(num);
        prfn_init(&c->fn, s, h);
    }
    for (int a = 0; a < 2; a++) {
        bool quasi;
        c->per[a] = mentions(h, s->vars[a]) ? pr_period_q(s, h, (size_t)a, &quasi) : 0;
        if (quasi) c->per[a] = 0;
    }
    /* the bounding points: the extremes of x (h == 0, h_y == 0) and of y */
    /* (a partial that vanishes identically -- the vertical lines of
     * x^2 == 1 -- has no extremes to give: NSolve would invent a y) */
    if (c->hy && !pc_zero_everywhere(s, &c->fy))
        pc_solve_pts(s, c, mk2(SYM_List, expr_copy(h), expr_copy(c->hy)), PC_XEXT, &c->pts);
    if (c->hx && !pc_zero_everywhere(s, &c->fx))
        pc_solve_pts(s, c, mk2(SYM_List, expr_copy(h), expr_copy(c->hx)), PC_YEXT, &c->pts);
    /* singular points among them (both partials vanish) */
    size_t nb = c->pts.n;
    for (size_t i = 0; i < nb; i++)
        if (pc_singular_at(s, c, c->pts.p[i].x, c->pts.p[i].y))
            pts_push(&c->pts, c->pts.p[i].x, c->pts.p[i].y, PC_SING, 0.0);
    /* the points nearest to (and farthest from) the origin: the vertices of
     * x y == 1, where its branches turn */
    if (c->hx && c->hy) {
        Expr* rad = pr_eval(s, mk2(SYM_Plus, mk2(SYM_Times, expr_copy(x), expr_copy(c->hy)),
                                   mk2(SYM_Times, expr_new_integer(-1),
                                       mk2(SYM_Times, expr_copy(y), expr_copy(c->hx)))));
        PrFn fr;
        prfn_init(&fr, s, rad);
        bool zero = !rad || pc_zero_everywhere(s, &fr);
        prfn_free(&fr);
        if (!zero) pc_solve_pts(s, c, mk2(SYM_List, expr_copy(h), rad), PC_NEAR, &c->pts);
        else expr_free(rad);
    }
    /* the crossings of the axes */
    for (int a = 0; a < 2 && !pr_expired(s); a++) {
        Expr* other = s->vars[1 - a];
        Expr* sec = pr_replace_body(s, expr_copy(h), mk2(SYM_Rule, expr_copy(other), expr_new_integer(0)));
        if (sec && mentions(sec, s->vars[a])) {
            DVec z = DV_INIT;
            bool u = false;
            pr_solve_1d(s, sec, s->vars[a], &z, &u);
            for (size_t i = 0; i < z.n && i < 64; i++)
                pts_push(&c->pts, a == 0 ? z.v[i] : 0.0, a == 0 ? 0.0 : z.v[i], PC_AXIS, 0.0);
            if (u) c->family = true;
            free(z.v);
        }
        expr_free(sec);
    }
    pc_grid(s, c);
    if (c->pts.n) c->any = true;
    if (pr_debug()) fprintf(stderr, "[plotrange] curve: %zu points, unbounded %d, family %d\n", c->pts.n, c->unbounded, c->family);
    if (asymptotes && c->unbounded) {
        pc_asymptotes(s, c);
        pc_explicit_asymptotes(s, c);
    }
}

static void pc_curve_close(PcCurve* c) {
    prfn_free(&c->fn);
    expr_free(c->num);
    prfn_free(&c->f);
    prfn_free(&c->fx);
    prfn_free(&c->fy);
    expr_free(c->h);
    expr_free(c->hx);
    expr_free(c->hy);
    free(c->pts.p);
    memset(c, 0, sizeof *c);
}

/* The curvature of h == 0 at a regular point, from the partials (finite
 * differences of the symbolic first partials); 0 when unknown. */
static double pc_curvature(PrScope* s, const PcCurve* c, double x, double y) {
    if (!c->fx.body || !c->fy.body) return 0;
    double gx, gy, d = 1e-4 * fmax(1.0, hypot(x, y));
    double a1, a2, b1, b2, e1, e2;
    if (!pc_at(s, &c->fx, x, y, &gx) || !pc_at(s, &c->fy, x, y, &gy)) return 0;
    if (!pc_at(s, &c->fx, x + d, y, &a1) || !pc_at(s, &c->fx, x - d, y, &a2)) return 0;
    if (!pc_at(s, &c->fy, x, y + d, &b1) || !pc_at(s, &c->fy, x, y - d, &b2)) return 0;
    if (!pc_at(s, &c->fx, x, y + d, &e1) || !pc_at(s, &c->fx, x, y - d, &e2)) return 0;
    double hxx = (a1 - a2) / (2 * d), hyy = (b1 - b2) / (2 * d), hxy = (e1 - e2) / (2 * d);
    double g = hypot(gx, gy);
    if (!(g > 0)) return 0;
    return fabs(hxx * gy * gy - 2 * hxy * gx * gy + hyy * gx * gx) / (g * g * g);
}

/* Where along the branch of asymptote A the curve has come within 5% of the
 * window's width W of the line: the branch is followed inward from radius
 * 100 (its crossing on each circle matched by angle) and the innermost point
 * from which on it stays that close is returned in p (false: none). */
static bool pc_asym_point(PrScope* s, const PcCurve* c, const PcAsym* A, double W, double p[2]) {
    enum { K = 48 };
    double rho = 100, ang = A->theta, pts[K][2];
    int n = 0;
    for (int k = 0; k < K && rho > 1e-3 * W && !pr_expired(s); k++, rho /= 1.2) {
        double th[16];
        int m = pc_circle(s, &c->fn, rho, ang - 0.6, ang + 0.6, 96, th, 16);
        int best = -1;
        double bd = 0.6;
        for (int j = 0; j < m; j++)
            if (pc_angdist(th[j], ang) < bd) { bd = pc_angdist(th[j], ang); best = j; }
        if (best < 0) break;
        ang = th[best];
        pts[n][0] = rho * cos(ang);
        pts[n][1] = rho * sin(ang);
        n++;
    }
    /* pts runs inward: find the innermost index from which every point
     * outward is within the band */
    int keep = -1;
    for (int k = 0; k < n; k++) {
        double dist = fabs(A->ux * pts[k][1] - A->uy * pts[k][0] - A->delta);
        double w = fmax(W, 2 * fmax(fabs(pts[k][0]), fabs(pts[k][1])));
        if (dist <= 0.05 * w) keep = k;
        else break;
    }
    if (keep < 0) return false;
    p[0] = pts[keep][0];
    p[1] = pts[keep][1];
    return true;
}

/* The equations of a ContourPlot body (evaluated): each lhs == rhs gives
 * lhs - rhs; with `all`, any other element is read as f == 0. */
void pc_collect_equations(PrScope* s, const Expr* g, bool all, Expr** hs, int* n) {
    if (head_name(g) == SYM_List) {
        for (size_t i = 0; i < g->data.function.arg_count; i++)
            pc_collect_equations(s, g->data.function.args[i], all, hs, n);
        return;
    }
    if (*n >= PC_MAX_CURVES) return;
    if (head_name(g) == SYM_Equal && g->data.function.arg_count == 2) {
        Expr* h = pr_difference(s, g->data.function.args[0], g->data.function.args[1]);
        if (h && pr_mentions_any(s, h)) hs[(*n)++] = h;
        else expr_free(h);
    } else if (all && pr_mentions_any(s, g)) {
        hs[(*n)++] = expr_copy((Expr*)g);
    }
}

bool pc_has_equation(const Expr* g) {
    if (head_name(g) == SYM_Equal) return true;
    if (head_name(g) != SYM_List) return false;
    for (size_t i = 0; i < g->data.function.arg_count; i++)
        if (pc_has_equation(g->data.function.args[i])) return true;
    return false;
}

/* The intersections of curves a and b (Solve on {h_a, h_b}). */
static void pc_intersections(PrScope* s, const PcCurve* a, const PcCurve* b, PrPts* out) {
    pc_solve_pts(s, NULL, mk2(SYM_List, expr_copy(a->h), expr_copy(b->h)), PC_INTER, out);
}

/* Round the ends of a window outward to a nice step (non-periodic axes). */
static void pc_round(double r[4], const bool periodic[2]) {
    for (int a = 0; a < 2; a++) {
        if (periodic[a]) continue;
        double step = gfx_nice_step(r[2 * a + 1] - r[2 * a], 20);
        r[2 * a] = floor(r[2 * a] / step + 1e-9) * step;
        r[2 * a + 1] = ceil(r[2 * a + 1] / step - 1e-9) * step;
    }
}

/* What a curve window is chosen from. */
typedef struct {
    PrPts  pts;            /* the feature points (any tag) */
    double per[2];         /* common periods (0: none) */
    bool   unbounded;      /* some curve (or the region) is unbounded */
    bool   bounded_pad;    /* everything shown is bounded: a 10% margin */
    bool   whole;          /* a bounded region: every point is part of it,
                              so the hull keeps all of them (no outlier) */
    double pad;            /* the margin, as a fraction of the hull */
} PcFeat;

/* The window from the points: per axis the hull (far outliers dropped, as
 * Plot does), with a margin; a single point gets a scale from the curvature
 * there (`single`, 0: none); an axis without features takes the other's
 * width; an unbounded picture is made square (each axis keeps its centre);
 * then each asymptote extends the window until its branch has come close to
 * it. */
static bool pc_window(PrScope* s, PcFeat* F, PcCurve* cv, int ncv, double single, double r[4]) {
    bool have[2] = { false, false }, periodic[2] = { false, false };
    for (int a = 0; a < 2; a++) {
        if (F->per[a] > 0) {
            r[2 * a] = -F->per[a];
            r[2 * a + 1] = F->per[a];
            have[a] = periodic[a] = true;
            continue;
        }
        DVec v = DV_INIT;
        for (size_t i = 0; i < F->pts.n; i++) dv_push(&v, a == 0 ? F->pts.p[i].x : F->pts.p[i].y);
        pr_sort_unique(&v);
        PrHull hl;
        double lo, hi;
        bool sel;
        if (F->whole && v.n > 0) {
            /* a bounded region is shown whole: Plot's outlier rule dropped
             * the bottom of 0 < y < Sqrt[x] && x < 4 (y = 0, one feature
             * against two near y = 2) and showed {1.905, 2.01} (issue #353) */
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
                /* a lone feature without a curvature scale (the cusp of
                 * y^2 == x^3) is seen at the unit scale */
                double half = single > 0 ? single : 2.0;
                r[2 * a] = hl.a - half;
                r[2 * a + 1] = hl.a + half;
            } else {
                r[2 * a] = hl.a - F->pad * W;
                r[2 * a + 1] = hl.b + F->pad * W;
            }
            have[a] = true;
        }
        free(v.v);
    }
    for (int a = 0; a < 2; a++)
        if (!have[a] && have[1 - a]) {
            double half = 0.5 * (r[2 * (1 - a) + 1] - r[2 * (1 - a)]);
            r[2 * a] = -half;
            r[2 * a + 1] = half;
            have[a] = true;
        }
    if (!have[0]) return false;
    if (F->unbounded && !periodic[0] && !periodic[1]) {
        double w = fmax(r[1] - r[0], r[3] - r[2]);
        for (int a = 0; a < 2; a++) {
            double cc = 0.5 * (r[2 * a] + r[2 * a + 1]);
            r[2 * a] = cc - w / 2;
            r[2 * a + 1] = cc + w / 2;
        }
    }
    /* the asymptotes: each branch shown until it has come close */
    double W = fmax(r[1] - r[0], r[3] - r[2]);
    double box[4] = { r[0], r[1], r[2], r[3] };
    for (int i = 0; i < ncv; i++)
        for (int k = 0; k < cv[i].nasym; k++) {
            double p[2];
            if (!pc_asym_point(s, &cv[i], &cv[i].asym[k], W, p)) continue;
            if (pr_debug()) fprintf(stderr, "[plotrange] asymptote point %g %g\n", p[0], p[1]);
            for (int a = 0; a < 2; a++) {
                if (periodic[a]) continue;
                double m = 0.05 * W;
                if (p[a] - m < box[2 * a]) box[2 * a] = p[a] - m;
                if (p[a] + m > box[2 * a + 1]) box[2 * a + 1] = p[a] + m;
            }
        }
    memcpy(r, box, sizeof box);
    if (F->unbounded && !periodic[0] && !periodic[1]) {
        double w = fmax(r[1] - r[0], r[3] - r[2]);
        for (int a = 0; a < 2; a++) {
            double cc = 0.5 * (r[2 * a] + r[2 * a + 1]);
            r[2 * a] = cc - w / 2;
            r[2 * a + 1] = cc + w / 2;
        }
    }
    return true;
}

/* The single-point scale: eight radii of curvature at the curve's lone
 * feature point (y == x^2 at its vertex: radius 1/2, window +-4), capped at
 * the default half-width. */
static double pc_single_scale(PrScope* s, PcFeat* F, PcCurve* cv, int ncv) {
    double best = 0;
    for (int i = 0; i < ncv; i++)
        for (size_t k = 0; k < F->pts.n; k++) {
            double kap = pc_curvature(s, &cv[i], F->pts.p[k].x, F->pts.p[k].y);
            double v;
            if (kap > 0 && pc_at(s, &cv[i].f, F->pts.p[k].x, F->pts.p[k].y, &v)
                && fabs(v) <= 1e-8 * (1 + fabs(F->pts.p[k].x) + fabs(F->pts.p[k].y)))
                best = fmax(best, fmin(PR_DEFAULT_HALF, 8 / kap));
        }
    return best;
}

/* Merge the features of the curves (and their intersections) into F. */
static void pc_gather(PrScope* s, PcCurve* cv, int ncv, PcFeat* F) {
    memset(F, 0, sizeof *F);
    F->bounded_pad = true;
    for (int a = 0; a < 2; a++) {
        double P = 0;
        bool all = ncv > 0;
        for (int i = 0; i < ncv; i++) {
            if (!(cv[i].per[a] > 0)) { all = false; break; }
            if (P == 0 || cv[i].per[a] > P) P = cv[i].per[a];
        }
        F->per[a] = all ? P : 0;
    }
    for (int i = 0; i < ncv; i++) {
        for (size_t k = 0; k < cv[i].pts.n; k++)
            pts_push(&F->pts, cv[i].pts.p[k].x, cv[i].pts.p[k].y, cv[i].pts.p[k].tag, cv[i].pts.p[k].tol);
        if (cv[i].unbounded || cv[i].family) { F->unbounded = true; F->bounded_pad = false; }
    }
    for (int i = 0; i < ncv; i++)
        for (int j = i + 1; j < ncv && !pr_expired(s); j++) pc_intersections(s, &cv[i], &cv[j], &F->pts);
    F->pad = F->bounded_pad ? 0.1 : 0.25;
}

/* The window of the curves hs[0 .. n) == 0 (owned), the curves closed. */
static void pc_curves_window(PrScope* s, Expr** hs, int n, double r[4]) {
    PcCurve cv[PC_MAX_CURVES];
    for (int i = 0; i < n; i++) {
        s->deadline = pr_now() + PC_BUDGET * s->scale;
        pc_curve_open(s, hs[i], &cv[i], true);
    }
    PcFeat F;
    pc_gather(s, cv, n, &F);
    pts_sort_unique(&F.pts);
    if (pr_debug()) {
        fprintf(stderr, "[plotrange] curves: %zu points%s:", F.pts.n, F.unbounded ? " (unbounded)" : "");
        for (size_t i = 0; i < F.pts.n; i++)
            fprintf(stderr, " (%.4g, %.4g)#%d", F.pts.p[i].x, F.pts.p[i].y, F.pts.p[i].tag);
        fprintf(stderr, "\n");
    }
    double single = pc_single_scale(s, &F, cv, n);
    bool ok = pc_window(s, &F, cv, n, single, r);
    bool periodic[2] = { F.per[0] > 0, F.per[1] > 0 };
    if (ok) {
        if (n == 1) ok = pr_finalize_2d(s, &cv[0].f, r, periodic);
        else {
            pc_round(r, periodic);
            ok = pr_sane(&r[0], &r[1]) && pr_sane(&r[2], &r[3]);
        }
    }
    if (!ok) {
        r[0] = r[2] = -PR_DEFAULT_HALF;
        r[1] = r[3] = PR_DEFAULT_HALF;
    }
    free(F.pts.p);
    for (int i = 0; i < n; i++) pc_curve_close(&cv[i]);
}

void plot_estimate_range_contour(Expr* body, Expr* xv, Expr* yv, double r[4]) {
    mth_msg_suppress_push();
    PrScope s;
    Expr* vars[2] = { xv, yv };
    pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
    Expr* g = pr_eval_body(&s, body);
    if (!pc_has_equation(g)) {
        /* the level sets of a surface: the 2-D estimator outright */
        expr_free(g);
        pr_scope_close(&s);
        mth_msg_suppress_pop();
        plot_estimate_range_2d(body, xv, yv, r);
        return;
    }
    pr_hp_budget = PR_HP_MAX_PROBES;
    Expr* hs[PC_MAX_CURVES];
    int n = 0;
    pc_collect_equations(&s, g, true, hs, &n);
    if (n == 0) {
        r[0] = r[2] = -PR_DEFAULT_HALF;
        r[1] = r[3] = PR_DEFAULT_HALF;
    } else {
        pc_curves_window(&s, hs, n, r);
        pc_tidy_box(r);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

/* ------------------------------------------------------------------ */
/* RegionPlot                                                           */
/* ------------------------------------------------------------------ */

/* The boundaries of a region: every comparison a < b, a == b, ... in it
 * (And / Or / Not / Xor / Implies recurse, chains split) gives a - b. */
void pc_collect_boundaries(PrScope* s, const Expr* c, Expr** hs, int* n) {
    if (!c || c->type != EXPR_FUNCTION || *n >= PC_MAX_CURVES) return;
    const char* hn = head_name(c);
    size_t argc = c->data.function.arg_count;
    Expr* const* a = c->data.function.args;
    if (hn == SYM_And || hn == SYM_Or || hn == SYM_Not || hn == SYM_List || hn == SYM_Xor
        || hn == SYM_Implies || hn == SYM_Nand || hn == SYM_Nor) {
        for (size_t i = 0; i < argc; i++) pc_collect_boundaries(s, a[i], hs, n);
    } else if (hn == SYM_Less || hn == SYM_LessEqual || hn == SYM_Greater || hn == SYM_GreaterEqual
               || hn == SYM_Equal || hn == SYM_Unequal) {
        for (size_t i = 0; i + 1 < argc && *n < PC_MAX_CURVES; i++) {
            Expr* h = pr_difference(s, a[i], a[i + 1]);
            bool dup = false;
            for (int k = 0; k < *n; k++) if (expr_eq(hs[k], h)) dup = true;
            if (h && pr_mentions_any(s, h) && !dup) hs[(*n)++] = h;
            else expr_free(h);
        }
    } else if (hn == SYM_Inequality) {
        for (size_t i = 0; i + 2 < argc && *n < PC_MAX_CURVES; i += 2) {
            Expr* h = pr_difference(s, a[i], a[i + 2]);
            if (h && pr_mentions_any(s, h)) hs[(*n)++] = h;
            else expr_free(h);
        }
    }
}

/* The region's indicator: 1 inside, 0 outside (If keeps the Boolean
 * semantics, compiled or interpreted, as RegionPlot samples it). */
Expr* pc_indicator(const Expr* g) {
    Expr* p = head_name(g) == SYM_List ? expr_copy((Expr*)g) : NULL;
    Expr* cond;
    if (p) {
        cond = expr_new_function(expr_new_symbol(SYM_Or), p->data.function.args, p->data.function.arg_count);
        p->data.function.arg_count = 0;
        free(p->data.function.args);
        p->data.function.args = NULL;
        expr_free(p);
        Expr* tmp = cond;
        cond = evaluate(tmp);
        expr_free(tmp);
    } else {
        cond = expr_copy((Expr*)g);
    }
    return mk3(SYM_If, cond, expr_new_real(1.0), expr_new_real(0.0));
}

static bool pc_inside(PrScope* s, const PrFn* ind, double x, double y) {
    double v;
    return pc_at(s, ind, x, y, &v) && v > 0.5;
}

/* Rings of radius 10^k, k = -1 .. 6 (3600 points each): the count of
 * points inside the region on each. */
static void pc_rings(PrScope* s, const PrFn* ind, int cnt[8]) {
    for (int k = 0; k < 8; k++) {
        double rho = pow(10.0, k - 1);
        cnt[k] = 0;
        for (int i = 0; i < 3600; i++) {
            double t = 2 * M_PI * i / 3600;
            if (pc_inside(s, ind, rho * cos(t), rho * sin(t))) cnt[k]++;
        }
    }
}

/* Bounded: no point of the region on the three outer rings, but some
 * point of it found (on a ring or the grids).  An empty region counts as
 * bounded. */
static bool pc_region_bounded(PrScope* s, const PrFn* ind) {
    int cnt[8];
    pc_rings(s, ind, cnt);
    return cnt[5] == 0 && cnt[6] == 0 && cnt[7] == 0;
}

/* Bisect from the inside point p toward the outside point q to the region's
 * boundary; the last inside point. */
static void pc_bisect_region(PrScope* s, const PrFn* ind, double p[2], const double q0[2]) {
    double q[2] = { q0[0], q0[1] };
    for (int it = 0; it < 40; it++) {
        double m[2] = { 0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]) };
        if (pc_inside(s, ind, m[0], m[1])) { p[0] = m[0]; p[1] = m[1]; }
        else { q[0] = m[0]; q[1] = m[1]; }
    }
}

/* The region on the grids [-S, S]^2: the bounding box of the inside nodes of
 * the finest grid whose inside nodes stay clear of its edge, each extreme
 * pushed out to the boundary by bisection toward its outside neighbour;
 * false when no grid holds the region. */
static bool pc_region_grid(PrScope* s, const PrFn* ind, PrPts* out, bool* any) {
    enum { N = PC_GRID_N };
    static const double scales[3] = { 1.0, 10.0, 100.0 };
    unsigned char* in = malloc(N * N);
    bool found = false;
    for (int k = 0; k < 3 && !pr_expired(s) && !found; k++) {
        double S = scales[k], hs = 2 * S / (N - 1);
        int ext[4] = { N, -1, N, -1 };
        bool edge = false;
        int cnt = 0;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                in[i * N + j] = pc_inside(s, ind, -S + hs * i, -S + hs * j);
                if (!in[i * N + j]) continue;
                cnt++;
                if (i == 0 || j == 0 || i == N - 1 || j == N - 1) edge = true;
                if (i < ext[0]) ext[0] = i;
                if (i > ext[1]) ext[1] = i;
                if (j < ext[2]) ext[2] = j;
                if (j > ext[3]) ext[3] = j;
            }
        if (cnt) *any = true;
        if (!cnt || edge) continue;
        found = true;
        for (int side = 0; side < 4; side++) {
            int axis = side / 2, dirn = (side % 2) ? 1 : -1, line = ext[side];
            double best = NAN, other = 0;
            for (int t = 0; t < N; t++) {
                int i = axis == 0 ? line : t, j = axis == 0 ? t : line;
                if (!in[i * N + j]) continue;
                double p[2] = { -S + hs * i, -S + hs * j }, q[2] = { p[0], p[1] };
                q[axis] += dirn * hs;
                pc_bisect_region(s, ind, p, q);
                if (isnan(best) || dirn * (p[axis] - best) > 0) { best = p[axis]; other = p[1 - axis]; }
            }
            if (axis == 0) pts_push(out, best, other, PC_GRID, hs);
            else pts_push(out, other, best, PC_GRID, hs);
        }
    }
    free(in);
    return found;
}

/* Is p on the region's boundary: inside and outside points both within a
 * small ring around it?  The ring has 128 directions (2.8 degrees apart): a
 * corner where two boundary curves meet is often sharp, and with 16 the
 * 12.5-degree wedge of x^2 < y < 2 x at its corner {2, 4} fell between two
 * directions, so the corner was read as outside the region and dropped
 * (issue #353).  Stops at the first direction of each kind. */
static bool pc_on_boundary(PrScope* s, const PrFn* ind, double x, double y) {
    enum { K = 128 };
    double e = 1e-4 * (1 + hypot(x, y));
    bool in = false, out = false;
    /* coarse directions first (bit-reversed order), so a wide region decides
     * in a few probes and only a sharp corner pays for the fine ones */
    for (int k = 0; k < K && !(in && out); k++) {
        int r = 0;
        for (int b = 0, v = k; b < 7; b++, v >>= 1) r = (r << 1) | (v & 1);
        double t = 2 * M_PI * (r + 0.5) / K;
        if (pc_inside(s, ind, x + e * cos(t), y + e * sin(t))) in = true; else out = true;
    }
    return in && out;
}

void plot_estimate_range_region(Expr* body, Expr* xv, Expr* yv, double r[4]) {
    mth_msg_suppress_push();
    PrScope s;
    Expr* vars[2] = { xv, yv };
    pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
    pr_hp_budget = PR_HP_MAX_PROBES;
    Expr* g = pr_eval_body(&s, body);
    Expr* hs[PC_MAX_CURVES];
    int n = 0;
    pc_collect_boundaries(&s, g, hs, &n);
    Expr* indb = pc_indicator(g);
    PrFn ind;
    prfn_init(&ind, &s, indb);
    PcCurve cv[PC_MAX_CURVES];
    for (int i = 0; i < n; i++) {
        s.deadline = pr_now() + PC_BUDGET * s.scale;
        pc_curve_open(&s, hs[i], &cv[i], true);
    }
    s.deadline = pr_now() + PC_BUDGET * s.scale;
    PcFeat F, G;
    pc_gather(&s, cv, n, &G);
    memset(&F, 0, sizeof F);
    memcpy(F.per, G.per, sizeof F.per);
    /* only the features on the region's boundary */
    for (size_t i = 0; i < G.pts.n; i++)
        if (pc_on_boundary(&s, &ind, G.pts.p[i].x, G.pts.p[i].y))
            pts_push(&F.pts, G.pts.p[i].x, G.pts.p[i].y, G.pts.p[i].tag, G.pts.p[i].tol);
    free(G.pts.p);
    bool any = false;
    bool loc = pc_region_grid(&s, &ind, &F.pts, &any);
    bool bounded = pc_region_bounded(&s, &ind);
    bool curves_bounded = !G.unbounded;
    /* a bounded region is shown as it is, whatever its boundary curves do
     * beyond it (no square, no asymptotes) */
    F.unbounded = !bounded;
    F.whole = bounded;
    /* a bounded region: a 10% margin; outside a bounded boundary (x^2 + y^2
     * > 1) the plane beyond it is shown as much as the boundary itself */
    F.pad = bounded ? 0.1 : curves_bounded ? 0.5 : 0.25;
    (void)loc;
    pts_sort_unique(&F.pts);
    if (pr_debug()) {
        fprintf(stderr, "[plotrange] region: %d boundaries, %zu points, bounded %d:", n, F.pts.n, bounded);
        for (size_t i = 0; i < F.pts.n; i++)
            fprintf(stderr, " (%.4g, %.4g)#%d", F.pts.p[i].x, F.pts.p[i].y, F.pts.p[i].tag);
        fprintf(stderr, "\n");
    }
    double single = pc_single_scale(&s, &F, cv, n);
    bool periodic[2] = { F.per[0] > 0, F.per[1] > 0 };
    bool ok = (any || F.pts.n) && pc_window(&s, &F, cv, bounded ? 0 : n, single, r);
    if (ok) {
        pc_round(r, periodic);
        ok = pr_sane(&r[0], &r[1]) && pr_sane(&r[2], &r[3]);
    }
    if (!ok) {
        r[0] = r[2] = -PR_DEFAULT_HALF;
        r[1] = r[3] = PR_DEFAULT_HALF;
    }
    pc_tidy_box(r);
    free(F.pts.p);
    for (int i = 0; i < n; i++) pc_curve_close(&cv[i]);
    prfn_free(&ind);
    expr_free(indb);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}


/* ================================================================== */
/* ParametricPlot curves {x(t), y(t)}                                  */
/* ================================================================== */

#define PB(t) PR_SRC_BIT(PR_SRC_##t)
/* The sources of a component's pool that are features of the curve: axis
 * crossings (zeros), vertical and horizontal tangents (extrema), poles,
 * holes, jumps, domain ends, kinks -- not a component's inflections. */
#define PP_MASK (PB(F) | PB(F1) | PB(DEN) | PB(POLE) | PB(HOLE) | PB(STEP) | PB(NUMJUMP) \
                 | PB(DOMAIN) | PB(KINK))
#define PP_MAX_COMP 3
#define PP_TURNS    3      /* a non-periodic polar curve from one feature: three turns */

typedef struct {
    Expr* c[PP_MAX_COMP];   /* borrowed components */
    int   n;
    PrFn  f[PP_MAX_COMP];
    Expr* dist;             /* owned: the distance from the origin, undefined
                               where a component is not real */
    PrFn  fd;
    Expr* dist2;            /* owned: x^2 + y^2, evaluated (its extrema are
                               the curve's vertices) */
} PpCurve;

static void pp_open(PrScope* s, Expr* g, PpCurve* c) {
    memset(c, 0, sizeof *c);
    size_t n = g->data.function.arg_count;
    c->n = (int)(n < PP_MAX_COMP ? n : PP_MAX_COMP);
    Expr** sq = malloc(sizeof(Expr*) * (size_t)(c->n ? c->n : 1));
    for (int i = 0; i < c->n; i++) {
        c->c[i] = g->data.function.args[i];
        prfn_init(&c->f[i], s, c->c[i]);
        sq[i] = mk2(SYM_Power, expr_copy(c->c[i]), expr_new_integer(2));
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), sq, (size_t)c->n);
    free(sq);
    c->dist2 = pr_eval(s, expr_copy(sum));
    /* Sqrt[t]^2 evaluates to t, real where Sqrt[t] is not: the distance is
     * guarded by the components' realness (the If is held, the samples read
     * it at numbers) */
    Expr** re = malloc(sizeof(Expr*) * (size_t)(c->n ? c->n : 1));
    for (int i = 0; i < c->n; i++)
        re[i] = mk2(SYM_Equal, mk1(SYM_Im, expr_copy(c->c[i])), expr_new_integer(0));
    Expr* cond = expr_new_function(expr_new_symbol(SYM_And), re, (size_t)c->n);
    free(re);
    c->dist = mk2(SYM_If, cond, mk1(SYM_Sqrt, sum));
    prfn_init(&c->fd, s, c->dist);
}

static void pp_close(PpCurve* c) {
    for (int i = 0; i < c->n; i++) prfn_free(&c->f[i]);
    prfn_free(&c->fd);
    expr_free(c->dist);
    expr_free(c->dist2);
}

/* The curve's point at t (its first two components); false when undefined. */
static bool pp_point(PrScope* s, const PpCurve* c, double t, double p[2]) {
    p[1] = 0;
    for (int i = 0; i < c->n && i < 2; i++)
        if (!prfn_at(s, &c->f[i], t, &p[i])) return false;
    return true;
}

/* The same with up to three components (a space curve; missing ones 0). */
static bool pp_point3(PrScope* s, const PpCurve* c, double t, double p[3]) {
    p[1] = p[2] = 0;
    for (int i = 0; i < c->n && i < 3; i++)
        if (!prfn_at(s, &c->f[i], t, &p[i])) return false;
    return true;
}

static double pp_norm3(const double v[3]) {
    return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

static double pp_dist3(const double a[3], const double b[3]) {
    double d[3] = { a[0] - b[0], a[1] - b[1], a[2] - b[2] };
    return pp_norm3(d);
}

/* Does every component repeat after T (sign -1: negated -- the polar
 * r(theta + T) == -r(theta)), at nine scattered t? */
static bool pp_closes(PrScope* s, const PrFn* fs, int nc, double T, double sign) {
    static const double ts[9] = { 0.137, 0.71, 1.29, 2.03, 2.77, 3.41, 4.6, 5.33, -1.9 };
    int n = 0;
    for (int i = 0; i < 9; i++) {
        bool all = true;
        for (int k = 0; k < nc; k++) {
            double a, b;
            bool da = prfn_at(s, &fs[k], ts[i], &a), db = prfn_at(s, &fs[k], ts[i] + T, &b);
            if (da != db) return false;
            if (!da) { all = false; continue; }
            if (fabs(a - sign * b) > 1e-7 * (1 + fabs(a) + fabs(b))) return false;
        }
        if (all) n++;
    }
    return n >= 4;
}

/* The closing period of the curve: the least T after which every component
 * repeats -- the common period of the components (Plot's structural
 * period, read over the List), or the smallest of its divisors that already
 * closes the curve.  0 when not periodic; with *quasi the components'
 * periods are incommensurate and the longest is returned. */
static double pp_closing_period(PrScope* s, Expr* g, PpCurve* c, bool* quasi) {
    *quasi = false;
    if (!mentions(g, s->vars[0])) return 0;
    double P = pr_period_q(s, g, 0, quasi);
    if (!(P > 0) || *quasi) return P;
    for (int k = 24; k >= 2; k--)
        if (pp_closes(s, c->f, c->n, P / k, 1)) return P / k;
    return P;
}

/* The curvature of the curve at t (central differences); *singular when its
 * velocity vanishes there (a cusp of {t^2, t^3}). */
static double pp_curvature(PrScope* s, const PpCurve* c, double t, bool* singular) {
    double h = 1e-4 * fmax(1.0, fabs(t)), a[3], b[3], m[3], v1[3], v2[3];
    *singular = false;
    if (!pp_point3(s, c, t - h, a) || !pp_point3(s, c, t + h, b) || !pp_point3(s, c, t, m)) return 0;
    for (int i = 0; i < 3; i++) {
        v1[i] = (b[i] - a[i]) / (2 * h);
        v2[i] = (b[i] - 2 * m[i] + a[i]) / (h * h);
    }
    if (c->n < 3) {
        /* a plane curve: exactly as before the space curves came */
        double sp = hypot(v1[0], v1[1]);
        if (sp <= 1e-6 * (1 + hypot(m[0], m[1]))) { *singular = true; return 0; }
        return fabs(v1[0] * v2[1] - v1[1] * v2[0]) / (sp * sp * sp);
    }
    double sp = pp_norm3(v1);
    if (sp <= 1e-6 * (1 + pp_norm3(m))) { *singular = true; return 0; }
    /* |r' x r''| / |r'|^3: in the plane (third components 0) |x' y'' - y' x''| */
    double cr[3] = { v1[1] * v2[2] - v1[2] * v2[1], v1[2] * v2[0] - v1[0] * v2[2],
                     v1[0] * v2[1] - v1[1] * v2[0] };
    return pp_norm3(cr) / (sp * sp * sp);
}

/* The half-width of a window about a lone feature c0 (or the origin): the
 * curve must have moved, on each defined side, by four radii of curvature at
 * c0 ({Sinh[t], Cosh[t]}: radius 1 at its vertex, t in +-2.1), or by 2 at a
 * cusp or on a straight line ({t^2, t^3}: +-1.2). */
static double pp_scale(PrScope* s, const PpCurve* c, double c0) {
    double p0[3];
    if (!pp_point3(s, c, c0, p0)) return PR_DEFAULT_HALF;
    bool sing;
    double k = pp_curvature(s, c, c0, &sing);
    double L = (!sing && k > 1e-6) ? fmin(4 / k, 50.0) : 2.0;
    for (double a = 0.02; a <= PR_DEFAULT_HALF; a *= 1.1) {
        double q[3];
        bool any = false, reached = true;
        for (int sd = -1; sd <= 1; sd += 2) {
            if (!pp_point3(s, c, c0 + sd * a, q)) continue;
            any = true;
            if ((c->n < 3 ? hypot(q[0] - p0[0], q[1] - p0[1]) : pp_dist3(q, p0)) < L) reached = false;
        }
        if (any && reached) return a;
    }
    return PR_DEFAULT_HALF;
}

/* The candidate features of the curve: each component's pool, read through
 * PP_MASK; *unb when any has infinitely many; *wave the slowest wave. */
static void pp_features(PrScope* s, PpCurve* c, DVec* feat, bool* unb, double* wave) {
    *unb = false;
    *wave = 0;
    int live = 0;
    for (int i = 0; i < c->n; i++) if (mentions(c->c[i], s->vars[0])) live++;
    for (int i = 0; i < c->n && !pr_expired(s); i++) {
        if (!mentions(c->c[i], s->vars[0])) continue;
        PrPool1 pool;
        pr_pool1_build(s, c->c[i], &pool, pr_now() + PR_BUDGET_SYM_1D * s->scale / live);
        if (pr_pool1_collect(&pool, PP_MASK, feat)) *unb = true;
        pr_pool1_free(&pool);
        *wave = fmax(*wave, pr_wave_scale(s, c->c[i], 0));
    }
    /* the vertices: the extrema of the distance from the origin (the
     * nearest points t = +-1 of {1/t, t}, where its branches turn) */
    if (c->dist2 && mentions(c->dist2, s->vars[0]) && !pr_expired(s)) {
        PrPool1 pool;
        pr_pool1_build(s, c->dist2, &pool, pr_now() + 0.5 * PR_BUDGET_SYM_1D * s->scale);
        if (pr_pool1_collect(&pool, PB(F1), feat)) *unb = true;
        pr_pool1_free(&pool);
    }
}

/* A branch that leaves along an asymptote as t -> +-Infinity ({1/t, t}:
 * the line x == 0) is shown until the curve has come within 5% of the
 * picture's extent of the line, as ContourPlot shows the branches of
 * x y == 1 (pr_curve_asymptote: each component's AsymptoticBehavior). */
static void pp_asym_widen(PrScope* s, PpCurve* c, double* lo, double* hi) {
    if (c->n < 2) return;
    /* a space curve approaching a line: its projection on each coordinate
     * plane approaches the line's projection (a line, or a point when the
     * line is normal to the plane); each end goes as far as the furthest of
     * the three projections asks (§20) */
    static const int pairs[3][2] = { { 0, 1 }, { 0, 2 }, { 1, 2 } };
    int np = c->n >= 3 ? 3 : 1;
    double w[2] = { *lo, *hi }, W = *hi - *lo;
    for (int side = -1; side <= 1; side += 2)
        for (int k = 0; k < np; k++) {
            int i = pairs[k][0], j = pairs[k][1];
            double line[3], l2 = *lo, h2 = *hi;
            if (!pr_curve_asymptote(s, c->c[i], c->c[j], side, line)) continue;
            pr_extend_curve_to_line(s, &c->f[i], &c->f[j], side, line, 4 * W, &l2, &h2);
            if (pr_debug()) fprintf(stderr, "[plotrange] curve asymptote %g x%d + %g x%d == %g toward %d: {%g, %g}\n",
                                    line[0], i, line[1], j, line[2], side, l2, h2);
            if (side < 0) w[0] = fmin(w[0], l2); else w[1] = fmax(w[1], h2);
        }
    *lo = w[0];
    *hi = w[1];
}

/* The t-window of one curve g = {x(t), y(t)} (an evaluated List). */
static void pp_window(PrScope* s, Expr* g, double* lo, double* hi) {
    PpCurve c;
    pp_open(s, g, &c);
    pr_hp_budget = PR_HP_MAX_PROBES;
    bool quasi;
    double T = pp_closing_period(s, g, &c, &quasi);
    if (T > 0) {
        /* a closed curve is drawn once: one closing period; a quasi-periodic
         * one (it never closes) for two periods of its slowest component */
        *lo = 0;
        *hi = quasi ? 2 * T : T;
        if (pr_finalize_1d(s, &c.fd, lo, hi, true)) { pp_close(&c); return; }
    }
    if (c.n >= 3) {
        /* a space curve that repeats up to a translation (a helix): two of
         * its turns (docs/design/plot_range_estimation.md §20) */
        double shift[3];
        double Tt = pp_translation_period(s, g, shift);
        if (Tt > 0) {
            *lo = 0;
            *hi = 2 * Tt;
            if (pr_finalize_1d(s, &c.fd, lo, hi, true)) { pp_close(&c); return; }
        }
    }
    DVec feat = DV_INIT;
    bool unb;
    double wave;
    pp_features(s, &c, &feat, &unb, &wave);
    pr_sort_unique(&feat);
    pr_verify_features(s, &c.fd, &feat);
    if (pr_debug()) {
        fprintf(stderr, "[plotrange] parametric: %zu features%s:", feat.n, unb ? " (unbounded)" : "");
        for (size_t i = 0; i < feat.n; i++) fprintf(stderr, " %.6g", feat.v[i]);
        fprintf(stderr, "\n");
    }
    PrHull hull;
    bool ok = pr_select(&feat, unb, 6, wave, lo, hi, &hull);
    if (!ok || (hull.bounded && hull.b - hull.a <= 1e-9 * fmax(1.0, fabs(hull.a) + fabs(hull.b)))) {
        /* one feature or none: the curve's own scale about it */
        double c0 = ok ? hull.a : 0.0;
        if (fabs(c0) < 1e-9) c0 = 0.0;
        double a = pp_scale(s, &c, c0);
        *lo = c0 - a;
        *hi = c0 + a;
        if (pr_debug()) fprintf(stderr, "[plotrange] parametric: lone feature %g, scale %g\n", c0, a);
    } else if (hull.bounded) {
        /* the scale beyond the features, read off the distance from the origin */
        pr_widen_1d(s, &c.fd, &hull, lo, hi);
    }
    if (!ok || hull.bounded) pp_asym_widen(s, &c, lo, hi);
    else {
        /* infinitely many: toward a finite limit of the distance (a spiral
         * converging to the origin), far enough to see it settle */
        double W = *hi - *lo, L;
        for (int side = -1; side <= 1; side += 2)
            if (pr_limit(s, &c.fd, side, &L)) pr_extend_to_limit(s, &c.fd, side, L, 10 * W, lo, hi);
    }
    free(feat.v);
    if (!pr_finalize_1d(s, &c.fd, lo, hi, false)) pr_fallback_1d(s, &c.fd, lo, hi);
    *lo = pc_tidy(*lo);
    *hi = pc_tidy(*hi);
    pp_close(&c);
}

/* Is g a single curve {x, y} (a List of non-Lists)? */
bool pp_is_curve(const Expr* g) {
    if (head_name(g) != SYM_List || g->data.function.arg_count < 2) return false;
    for (size_t i = 0; i < g->data.function.arg_count; i++)
        if (head_name(g->data.function.args[i]) == SYM_List) return false;
    return true;
}

void plot_estimate_range_parametric(Expr* body, Expr* tv, double* lo, double* hi) {
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &tv, 1, PR_BUDGET_1D);
    Expr* g = pr_eval_body(&s, body);
    if (pr_interp_window(&s, g, 0, lo, hi)) {
        /* an interpolated curve (an NDSolve solution) on its t-domain */
    } else if (pp_is_curve(g)) {
        pp_window(&s, g, lo, hi);
    } else if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        /* several curves: the hull of their windows */
        size_t n = g->data.function.arg_count;
        *lo = INFINITY;
        *hi = -INFINITY;
        for (size_t i = 0; i < n; i++) {
            double a, b;
            s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
            Expr* gi = g->data.function.args[i];
            if (pp_is_curve(gi)) pp_window(&s, gi, &a, &b);
            else continue;
            if (a < *lo) *lo = a;
            if (b > *hi) *hi = b;
        }
        if (!pr_sane(lo, hi)) { *lo = -PR_DEFAULT_HALF; *hi = PR_DEFAULT_HALF; }
    } else {
        *lo = -PR_DEFAULT_HALF;
        *hi = PR_DEFAULT_HALF;
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

/* Do the components of g (a List) at (vars[a] + T, other) equal them at
 * (vars[a], other) -- or, with `flip`, the components at vars[a] + T and the
 * other variable negated -- at nine scattered points (at least four
 * defined)? */
static bool pp_region_repeats(PrScope* s, const Expr* g, int a, double T, bool flip) {
    static const double ts[9] = { 0.137, 0.71, 1.29, 2.03, 2.77, 3.41, 4.6, 5.33, -1.9 };
    static const double os[9] = { 0.61, 1.37, 0.23, 2.11, 0.87, 1.73, 0.41, 2.49, 1.07 };
    int n = 0;
    for (int i = 0; i < 9; i++) {
        bool all = true;
        for (size_t k = 0; k < g->data.function.arg_count; k++) {
            const Expr* c = g->data.function.args[k];
            double p = pr_value_at(s, c, (size_t)a, ts[i], os[i]);
            double q = pr_value_at(s, c, (size_t)a, ts[i] + T, flip ? -os[i] : os[i]);
            if (isfinite(p) != isfinite(q)) return false;
            if (!isfinite(p)) { all = false; continue; }
            if (fabs(p - q) > 1e-7 * (1 + fabs(p) + fabs(q))) return false;
        }
        if (all) n++;
    }
    return n >= 4;
}

/* Is the image of the other parameter's 0 a single point: the components
 * at (vars[a] = t, other = 0) the same for every t over the period T (nine
 * scattered t, at least four defined)? */
static bool pp_region_collapses(PrScope* s, const Expr* g, int a, double T) {
    double first[PP_MAX_COMP];
    size_t nc = g->data.function.arg_count < PP_MAX_COMP ? g->data.function.arg_count : PP_MAX_COMP;
    int n = 0;
    for (int i = 0; i < 9; i++) {
        double t = T * (0.071 + 0.103 * i), p[PP_MAX_COMP];
        bool ok = true;
        for (size_t k = 0; k < nc && ok; k++) {
            p[k] = pr_value_at(s, g->data.function.args[k], (size_t)a, t, 0.0);
            if (!isfinite(p[k])) ok = false;
        }
        if (!ok) continue;
        if (n == 0) memcpy(first, p, sizeof(double) * nc);
        else
            for (size_t k = 0; k < nc; k++)
                if (fabs(p[k] - first[k]) > 1e-9 * (1 + fabs(p[k]) + fabs(first[k]))) return false;
        n++;
    }
    return n >= 4;
}

/* A region parametrisation should cover each point once.  For each
 * parameter in which every component is periodic (with the other one fixed):
 * the closing period T -- the least divisor P/k, k <= 24, of the common
 * period after which the point repeats -- and the window {0, T} (the Plot3D
 * windows gave two periods, {-2 Pi, 2 Pi}).  When the point at (u + T/2, -v)
 * is the point at (u, v), a radial v that changes sign covers the region
 * twice over: it is restricted to v >= 0 ({r Cos[t], r Sin[t]}: r in
 * {0, 10}, t in {0, 2 Pi}, the disk once). */
static void pp_region_once(PrScope* s, const Expr* g, double r[4]) {
    if (head_name(g) != SYM_List || g->data.function.arg_count < 2) return;
    double T[2] = { 0, 0 };
    for (int a = 0; a < 2; a++) {
        if (!mentions(g, s->vars[a])) continue;
        bool quasi;
        double P = pr_period_q(s, g, (size_t)a, &quasi);
        if (!(P > 0) || quasi || !pp_region_repeats(s, g, a, P, false)) continue;
        T[a] = P;
        for (int k = 24; k >= 2; k--)
            if (pp_region_repeats(s, g, a, P / k, false)) { T[a] = P / k; break; }
    }
    /* the point at (u + T/2, -v) is the point at (u, v): v and -v trace the
     * same points.  A non-periodic v straddling 0 whose v = 0 is a single
     * point (a centre: the disk) is radial, restricted to v >= 0; one whose
     * v = 0 is a curve (the Moebius strip's centre circle) keeps its sign and
     * u needs only half its period; a periodic v needs only half its period,
     * {0, T_v/2} (the sphere {Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}: u in
     * {0, 2 Pi}, v in {0, Pi}; §20).  At most one variable is halved. */
    bool radial[2] = { false, false }, half[2] = { false, false };
    for (int a = 0; a < 2; a++) {
        if (!(T[a] > 0)) continue;
        int b = 1 - a;
        bool flip = pp_region_repeats(s, g, a, 0.5 * T[a], true);
        if (!flip) continue;
        if (T[b] > 0) {
            half[b] = !half[a];
        } else if (r[2 * b] < 0 && r[2 * b + 1] > 0) {
            if (pp_region_collapses(s, g, a, T[a])) radial[b] = true;
            else half[a] = !half[b];
        }
    }
    for (int a = 0; a < 2; a++) {
        if (pr_debug() && T[a] > 0)
            fprintf(stderr, "[plotrange] region: closing period %g in variable %d%s%s\n", T[a], a,
                    radial[1 - a] ? ", the other radial" : "", half[1 - a] ? ", the other halved" : "");
        if (T[a] > 0) {
            r[2 * a] = 0;
            r[2 * a + 1] = half[a] ? 0.5 * T[a] : T[a];
        } else if (radial[a]) {
            r[2 * a + 1] = fmax(-r[2 * a], r[2 * a + 1]);
            r[2 * a] = 0;
        }
    }
}

/* ParametricPlot[{x(u, v), y(u, v)}, u, v]: the 2-D estimator per
 * component, the windows unioned per axis; then each point covered once
 * (pp_region_once). */
void plot_estimate_range_parametric2(Expr* body, Expr* uv, Expr* vv, double r[4]) {
    mth_msg_suppress_push();
    Expr* call = mk1(SYM_Flatten, mk1(SYM_Hold, expr_copy(body)));
    Expr* fl = evaluate(call);
    expr_free(call);
    mth_msg_suppress_pop();
    /* Flatten[Hold[{...}]] keeps the Hold: the components are its List */
    Expr* comps = NULL;
    if (head_name(fl) == SYM_Hold && fl->data.function.arg_count == 1)
        comps = expr_copy(fl->data.function.args[0]);
    expr_free(fl);
    if (!comps) comps = expr_copy(body);
    plot_estimate_range_2d(comps, uv, vv, r);
    mth_msg_suppress_push();
    PrScope s;
    Expr* vars[2] = { uv, vv };
    pr_scope_open(&s, vars, 2, PR_BUDGET_1D);
    Expr* g = pr_eval_body(&s, comps);
    pr_hp_budget = PR_HP_MAX_PROBES;
    pp_region_once(&s, g, r);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(comps);
}


/* ------------------------------------------------------------------ */
/* Builtins                                                            */
/* ------------------------------------------------------------------ */

Expr* builtin_contour_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 3) return NULL;
    Expr* vars[2];
    if (!pr_call_vars("ContourPlot`EstimatePlotRange", res, 2, vars)) return NULL;
    double r[4];
    plot_estimate_range_contour(res->data.function.args[0], vars[0], vars[1], r);
    expr_free(vars[0]);
    expr_free(vars[1]);
    return pr_box_list(r);
}

Expr* builtin_region_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 3) return NULL;
    Expr* vars[2];
    if (!pr_call_vars("RegionPlot`EstimatePlotRange", res, 2, vars)) return NULL;
    double r[4];
    plot_estimate_range_region(res->data.function.args[0], vars[0], vars[1], r);
    expr_free(vars[0]);
    expr_free(vars[1]);
    return pr_box_list(r);
}

/* ------------------------------------------------------------------ */
/* The curve routines: ContourPlot`EstimatePlotRange`<Kind>,            */
/* RegionPlot`EstimatePlotRange`Bounded                                 */
/* ------------------------------------------------------------------ */

/* The variables of a 2-D curve routine call: [body, {x, y}] or [body] (the
 * two free variables in canonical order). */
static bool pc_call_vars(const char* head, Expr* res, Expr* vars[2]) {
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

typedef Expr* (*PcRoutine)(PrScope* s, PcCurve* cv, int n, Expr* g);

/* Runs a curve routine: the body evaluated in its two variables, its curves
 * (every lhs == rhs, a non-equation read as f == 0) opened with their
 * features, quietly, under the budget. */
static Expr* pc_call(const char* head, Expr* res, PcRoutine fn, bool asymptotes) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* vars[2];
    if (!pc_call_vars(head, res, vars)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
    pr_hp_budget = PR_HP_MAX_PROBES;
    Expr* g = pr_eval_body(&s, res->data.function.args[0]);
    Expr* hs[PC_MAX_CURVES];
    int n = 0;
    pc_collect_equations(&s, g, true, hs, &n);
    PcCurve cv[PC_MAX_CURVES];
    for (int i = 0; i < n; i++) {
        s.deadline = pr_now() + PC_BUDGET * s.scale;
        pc_curve_open(&s, hs[i], &cv[i], asymptotes);
    }
    s.deadline = pr_now() + PC_BUDGET * s.scale;
    Expr* out = fn(&s, cv, n, g);
    for (int i = 0; i < n; i++) pc_curve_close(&cv[i]);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(vars[0]);
    expr_free(vars[1]);
    return out;
}

static Expr* pc_rule(const char* key, Expr* val) {
    return mk2(SYM_Rule, expr_new_string(key), val);
}

static Expr* pc_assoc(Expr** rules, size_t n) {
    Expr* a = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    return a;
}

/* A point list, or <|"Points" -> ..., "Infinite" -> True|> for a family. */
static Expr* pc_points_result(PrPts* P, bool infinite) {
    pts_sort_unique(P);
    Expr* l = pts_list(P);
    if (!infinite) return l;
    Expr* rules[2] = { pc_rule("Points", l), pc_rule("Infinite", expr_new_symbol(SYM_True)) };
    return pc_assoc(rules, 2);
}

static Expr* pc_singular_one(PrScope* s, PcCurve* cv, int n, Expr* g) {
    (void)g;
    PrPts P = { NULL, 0, 0 };
    bool inf = false;
    for (int i = 0; i < n; i++) {
        for (size_t k = 0; k < cv[i].pts.n; k++)
            if (cv[i].pts.p[k].tag == PC_SING) pts_push(&P, cv[i].pts.p[k].x, cv[i].pts.p[k].y, PC_SING, 0.0);
        /* the system itself, for a singular point the bounding solves missed */
        if (cv[i].hx && cv[i].hy) {
            PrPts Q = { NULL, 0, 0 };
            pc_solve_pts(s, NULL, mk3(SYM_List, expr_copy(cv[i].h), expr_copy(cv[i].hx), expr_copy(cv[i].hy)),
                         PC_SING, &Q);
            for (size_t k = 0; k < Q.n; k++)
                if (pc_singular_at(s, &cv[i], Q.p[k].x, Q.p[k].y)) pts_push(&P, Q.p[k].x, Q.p[k].y, PC_SING, 0.0);
            free(Q.p);
        }
        if (cv[i].family && P.n) inf = true;
    }
    Expr* out = pc_points_result(&P, inf);
    free(P.p);
    return out;
}

Expr* builtin_prc_singular_points(Expr* res) {
    return pc_call("ContourPlot`EstimatePlotRange`SingularPoints", res, pc_singular_one, false);
}

/* Is the x-extreme (axis 0; y-extreme: axis 1) at p a minimum (-1), a
 * maximum (+1), or neither (0: an inflection of the curve, an isolated
 * point)?  The curve is followed a step e to either side along the other
 * axis (Newton's method in this axis's coordinate from p). */
static int pc_extreme_kind(PrScope* s, const PcCurve* c, double x0, double y0, int axis) {
    const PrFn* fd = axis == 0 ? &c->fx : &c->fy;
    if (!fd->body) return 0;
    double e = 1e-4 * fmax(1.0, hypot(x0, y0)), d[2];
    double p0 = axis == 0 ? x0 : y0;
    for (int sd = 0; sd < 2; sd++) {
        double q = (axis == 0 ? y0 : x0) + (sd ? e : -e), p = p0;
        bool ok = false;
        for (int it = 0; it < 40; it++) {
            double h, hd;
            double X = axis == 0 ? p : q, Y = axis == 0 ? q : p;
            if (!pc_at(s, &c->f, X, Y, &h) || !pc_at(s, fd, X, Y, &hd) || hd == 0) break;
            double step = h / hd;
            p -= step;
            if (fabs(p - p0) > 100 * e) break;
            if (fabs(step) <= 1e-15 * fmax(1.0, fabs(p))) { ok = true; break; }
        }
        if (!ok) return 0;
        d[sd] = p - p0;
    }
    double tol = 1e-13 * fmax(1.0, fabs(p0));
    if (d[0] > tol && d[1] > tol) return -1;
    if (d[0] < -tol && d[1] < -tol) return 1;
    return 0;
}

static Expr* pc_extremes_one(PrScope* s, PcCurve* cv, int n, Expr* g) {
    (void)g;
    PrPts P[4];
    memset(P, 0, sizeof P);
    bool inf = false;
    for (int i = 0; i < n; i++) {
        if (cv[i].family) inf = true;
        for (size_t k = 0; k < cv[i].pts.n; k++) {
            const PrPt* q = &cv[i].pts.p[k];
            if (q->tag != PC_XEXT && q->tag != PC_YEXT) continue;
            if (pc_singular_at(s, &cv[i], q->x, q->y)) continue;
            int axis = q->tag == PC_XEXT ? 0 : 1;
            int kind = pc_extreme_kind(s, &cv[i], q->x, q->y, axis);
            if (kind) pts_push(&P[2 * axis + (kind > 0)], q->x, q->y, q->tag, 0.0);
        }
    }
    static const char* const keys[4] = { "XMin", "XMax", "YMin", "YMax" };
    Expr* rules[5];
    size_t nr = 0;
    for (int k = 0; k < 4; k++) {
        pts_sort_unique(&P[k]);
        rules[nr++] = pc_rule(keys[k], pts_list(&P[k]));
        free(P[k].p);
    }
    if (inf) rules[nr++] = pc_rule("Infinite", expr_new_symbol(SYM_True));
    return pc_assoc(rules, nr);
}

Expr* builtin_prc_curve_extremes(Expr* res) {
    return pc_call("ContourPlot`EstimatePlotRange`CurveExtremes", res, pc_extremes_one, false);
}

static int pc_asym_cmp(const void* a, const void* b) {
    const PcAsym* p = a;
    const PcAsym* q = b;
    if (p->vertical != q->vertical) return p->vertical - q->vertical;
    if (p->m != q->m) return (p->m > q->m) - (p->m < q->m);
    return (p->c > q->c) - (p->c < q->c);
}

static Expr* pc_asymptotes_one(PrScope* s, PcCurve* cv, int n, Expr* g) {
    (void)g;
    PcAsym L[PC_MAX_CURVES * PC_MAX_ASYM];
    int nl = 0;
    for (int i = 0; i < n; i++)
        for (int k = 0; k < cv[i].nasym; k++) {
            const PcAsym* A = &cv[i].asym[k];
            bool dup = false;
            for (int j = 0; j < nl && !dup; j++)
                if (L[j].vertical == A->vertical && fabs(L[j].m - A->m) <= 1e-6 * fmax(1.0, fabs(A->m))
                    && fabs(L[j].c - A->c) <= 1e-6 * fmax(1.0, fabs(A->c)))
                    dup = true;
            if (!dup) L[nl++] = *A;
        }
    qsort(L, (size_t)nl, sizeof(PcAsym), pc_asym_cmp);
    Expr** a = malloc(sizeof(Expr*) * (nl ? nl : 1));
    Expr* x = s->vars[0];
    Expr* y = s->vars[1];
    for (int j = 0; j < nl; j++) {
        if (L[j].vertical) { a[j] = mk2(SYM_Equal, expr_copy(x), expr_new_real(L[j].c)); continue; }
        Expr* rhs;
        if (L[j].m == 0) rhs = expr_new_real(L[j].c);
        else {
            Expr* mx = mk2(SYM_Times, expr_new_real(L[j].m), expr_copy(x));
            rhs = L[j].c == 0 ? mx : mk2(SYM_Plus, mx, expr_new_real(L[j].c));
        }
        a[j] = mk2(SYM_Equal, expr_copy(y), rhs);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, (size_t)nl);
    free(a);
    return out;
}

Expr* builtin_prc_asymptotes(Expr* res) {
    return pc_call("ContourPlot`EstimatePlotRange`Asymptotes", res, pc_asymptotes_one, true);
}

static Expr* pc_intersections_one(PrScope* s, PcCurve* cv, int n, Expr* g) {
    (void)g;
    PrPts P = { NULL, 0, 0 };
    bool inf = false;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n && !pr_expired(s); j++) {
            PrPool2 tmp;
            memset(&tmp, 0, sizeof tmp);
            DVec fx = DV_INIT, fy = DV_INIT;
            fx.cur = fy.cur = PC_INTER;
            pr_solve_2d(s, mk2(SYM_List, expr_copy(cv[i].h), expr_copy(cv[j].h)), &fx, &fy,
                        PC_SOLVE_SECS, true, NULL, &tmp);
            for (size_t k = 0; k < tmp.pts.n; k++) pts_push(&P, tmp.pts.p[k].x, tmp.pts.p[k].y, PC_INTER, 0.0);
            if (tmp.unb_src[PC_INTER]) inf = true;
            free(tmp.pts.p);
            free(fx.v);
            free(fy.v);
        }
    Expr* out = pc_points_result(&P, inf);
    free(P.p);
    return out;
}

Expr* builtin_prc_intersections(Expr* res) {
    return pc_call("ContourPlot`EstimatePlotRange`Intersections", res, pc_intersections_one, false);
}

Expr* builtin_prr_bounded(Expr* res) {
    const char* head = "RegionPlot`EstimatePlotRange`Bounded";
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* vars[2];
    if (!pc_call_vars(head, res, vars)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
    Expr* g = pr_eval_body(&s, res->data.function.args[0]);
    Expr* indb = pc_indicator(g);
    PrFn ind;
    prfn_init(&ind, &s, indb);
    bool b = pc_region_bounded(&s, &ind);
    prfn_free(&ind);
    expr_free(indb);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(vars[0]);
    expr_free(vars[1]);
    return expr_new_symbol(b ? SYM_True : SYM_False);
}

/* ------------------------------------------------------------------ */
/* ParametricPlot`EstimatePlotRange and its routines                    */
/* ------------------------------------------------------------------ */

Expr* builtin_parametric_estimate_range(Expr* res) {
    const char* head = "ParametricPlot`EstimatePlotRange";
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 3) return NULL;
    Expr* body = res->data.function.args[0];
    Expr* vars[2] = { NULL, NULL };
    size_t nv;
    if (argc == 1) {
        /* one free variable: a curve; two: a region */
        nv = pr_free_vars(body, vars, 2, 1);
        if (nv != 1 && nv != 2) {
            expr_free(vars[0]);
            expr_free(vars[1]);
            pr_novar(head, body, 1, nv);
            return NULL;
        }
    } else {
        nv = argc - 1;
        if (!pr_call_vars(head, res, nv, vars)) return NULL;
    }
    Expr* out;
    if (nv == 1) {
        double lo, hi;
        plot_estimate_range_parametric(body, vars[0], &lo, &hi);
        out = pr_range_list2(lo, hi);
    } else {
        double r[4];
        plot_estimate_range_parametric2(body, vars[0], vars[1], r);
        out = pr_box_list(r);
    }
    expr_free(vars[0]);
    expr_free(vars[1]);
    return out;
}

typedef Expr* (*PpRoutine)(PrScope* s, Expr* g);

/* Runs a routine of one variable over the evaluated body (quietly, under the
 * 1-D budget): a single curve (or radius) gives its answer; a List of curves
 * a List of answers.  `curves`: the body is a curve {x, y} (ParametricPlot)
 * rather than a radius (PolarPlot). */
static Expr* pp_call(const char* head, Expr* res, PpRoutine fn, bool curves) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars(head, res, 1, &var)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &var, 1, PR_BUDGET_1D);
    Expr* g = pr_eval_body(&s, res->data.function.args[0]);
    bool many = curves ? (!pp_is_curve(g) && head_name(g) == SYM_List && g->data.function.arg_count > 0)
                       : (head_name(g) == SYM_List && g->data.function.arg_count > 0);
    size_t n = many ? g->data.function.arg_count : 1;
    Expr** outs = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        Expr* gi = many ? g->data.function.args[i] : g;
        s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
        pr_hp_budget = PR_HP_MAX_PROBES;
        outs[i] = (!curves || pp_is_curve(gi)) ? fn(&s, gi) : expr_new_symbol(SYM_None);
    }
    Expr* out = many ? expr_new_function(expr_new_symbol(SYM_List), outs, n) : outs[0];
    free(outs);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(var);
    return out;
}

/* A period answer: T, Missing["QuasiPeriodic", P] or None. */
static Expr* pp_period_result(double T, bool quasi) {
    if (!(T > 0)) return expr_new_symbol(SYM_None);
    if (quasi) return mk2(SYM_Missing, expr_new_string("QuasiPeriodic"), expr_new_real(T));
    return expr_new_real(T);
}

static Expr* pp_closing_one(PrScope* s, Expr* g) {
    PpCurve c;
    pp_open(s, g, &c);
    bool quasi;
    double T = pp_closing_period(s, g, &c, &quasi);
    pp_close(&c);
    return pp_period_result(T, quasi);
}

Expr* builtin_prp_closing_period(Expr* res) {
    return pp_call("ParametricPlot`EstimatePlotRange`ClosingPeriod", res, pp_closing_one, true);
}

/* t reduced into [0, T). */
static double pp_mod(double t, double T) {
    double r = fmod(t, T);
    if (r < 0) r += T;
    if (r >= T * (1 - 1e-7) || r < 1e-7 * T) r = 0;
    return r;
}

/* Sort and merge values reduced modulo T: candidates found far out (a
 * bisected zero near 100) carry an absolute error the reduction keeps. */
static void pp_unique_mod(DVec* v, double T) {
    pr_sort_unique(v);
    size_t m = 0;
    for (size_t i = 0; i < v->n; i++)
        if (m == 0 || v->v[i] - v->v[m - 1] > 1e-6 * fmax(1.0, T)) v->v[m++] = v->v[i];
    v->n = m;
}

/* The points of v reduced into [0, T): those already there first (as
 * found), then the reductions of the others that fill a gap -- a candidate
 * found far out keeps the absolute error of its bisection. */
static void pp_reduce_mod(DVec* v, double T) {
    DVec out = DV_INIT;
    double tol = 1e-6 * fmax(1.0, T);
    for (size_t i = 0; i < v->n; i++)
        if (v->v[i] >= -1e-9 * T && v->v[i] < T * (1 - 1e-7)) dv_push(&out, pp_mod(v->v[i], T));
    pp_unique_mod(&out, T);
    size_t keep = out.n;
    for (size_t i = 0; i < v->n; i++) {
        double r = pp_mod(v->v[i], T);
        bool near = false;
        for (size_t j = 0; j < keep && !near; j++) {
            double d = fabs(out.v[j] - r);
            if (d <= tol || T - d <= tol) near = true;
        }
        if (!near) dv_push(&out, r);
    }
    pp_unique_mod(&out, T);
    free(v->v);
    *v = out;
}

/* Is the velocity of the curve zero at t: every component's derivative
 * (fd[k], NULL: a constant component) negligible beside its size a little
 * way off? */
static bool pp_stationary(PrScope* s, const PrFn* fd, int n, double t) {
    double H = 1e-3 * fmax(1.0, fabs(t)), big = 0, at = 0;
    for (int k = 0; k < n; k++) {
        if (!fd[k].body) continue;
        double v, l, r;
        if (!prfn_at(s, &fd[k], t, &v)) return false;
        at = fmax(at, fabs(v));
        if (prfn_at(s, &fd[k], t - H, &l)) big = fmax(big, fabs(l));
        if (prfn_at(s, &fd[k], t + H, &r)) big = fmax(big, fabs(r));
    }
    return big > 0 && at <= 1e-7 * big;
}

/* The cusps of the curve: the parameters where its velocity vanishes (both
 * x' and y' zero: {t^2, t^3} at 0, the cycloid at every 2 Pi k).  The
 * candidates are the zeros of each component's derivative (its pool's
 * F1 source); a family whose members are stationary makes the set
 * infinite.  A closed curve answers within one closing period [0, T). */
static Expr* pp_cusps_one(PrScope* s, Expr* g) {
    PpCurve c;
    pp_open(s, g, &c);
    bool quasi;
    double T = pp_closing_period(s, g, &c, &quasi);
    if (quasi) T = 0;
    PrPool1 pools[PP_MAX_COMP];
    PrFn fd[PP_MAX_COMP];
    memset(fd, 0, sizeof fd);
    DVec cand = DV_INIT;
    int live = 0;
    for (int k = 0; k < c.n; k++) if (mentions(c.c[k], s->vars[0])) live++;
    for (int k = 0; k < c.n; k++) {
        memset(&pools[k], 0, sizeof pools[k]);
        if (!mentions(c.c[k], s->vars[0])) continue;
        pr_pool1_build(s, c.c[k], &pools[k], pr_now() + PR_BUDGET_SYM_1D * s->scale / live);
        pr_pool1_collect(&pools[k], PB(F1), &cand);
        prfn_init(&fd[k], s, pools[k].g1);
    }
    PrSet set;
    set.pts = (DVec)DV_INIT;
    set.infinite = false;
    set.period = 0;
    set.acc = NAN;
    pr_sort_unique(&cand);
    for (size_t i = 0; i < cand.n; i++)
        if (pp_stationary(s, fd, c.n, cand.v[i])) dv_push(&set.pts, cand.v[i]);
    for (int k = 0; k < c.n && T == 0; k++)
        for (int j = 0; j < pools[k].fams.n; j++) {
            if (pools[k].fams.tag[j] != PR_SRC_F1) continue;
            int good = 0;
            for (int m = -3; m <= 3; m++) {
                double t = pr_family_at(s, pools[k].fams.e[j], m, 0);
                if (isfinite(t) && pp_stationary(s, fd, c.n, t)) good++;
            }
            if (good >= 2) set.infinite = true;
        }
    for (size_t i = 0; i < set.pts.n; i++) if (fabs(set.pts.v[i]) < 1e-9) set.pts.v[i] = 0.0;
    if (T > 0) pp_reduce_mod(&set.pts, T);
    else pr_sort_unique(&set.pts);
    if (set.infinite) set.period = pr_spacing(&set.pts);
    Expr* out = pr_set_result(&set);
    free(set.pts.v);
    free(cand.v);
    for (int k = 0; k < c.n; k++) {
        prfn_free(&fd[k]);
        if (mentions(c.c[k], s->vars[0])) pr_pool1_free(&pools[k]);
    }
    pp_close(&c);
    return out;
}

Expr* builtin_prp_cusps(Expr* res) {
    return pp_call("ParametricPlot`EstimatePlotRange`Cusps", res, pp_cusps_one, true);
}

/* Newton's method on p(t1) == p(t2), from a crossing of two sampled
 * segments; false when it does not converge. */
static bool pp_newton_pair(PrScope* s, const PpCurve* c, double* t1, double* t2) {
    for (int it = 0; it < 30; it++) {
        double a[2], b[2], a1[2], a0[2], b1[2], b0[2];
        double h1 = 1e-6 * fmax(1.0, fabs(*t1)), h2 = 1e-6 * fmax(1.0, fabs(*t2));
        if (!pp_point(s, c, *t1, a) || !pp_point(s, c, *t2, b)) return false;
        if (!pp_point(s, c, *t1 + h1, a1) || !pp_point(s, c, *t1 - h1, a0)) return false;
        if (!pp_point(s, c, *t2 + h2, b1) || !pp_point(s, c, *t2 - h2, b0)) return false;
        double J[2][2] = { { (a1[0] - a0[0]) / (2 * h1), -(b1[0] - b0[0]) / (2 * h2) },
                           { (a1[1] - a0[1]) / (2 * h1), -(b1[1] - b0[1]) / (2 * h2) } };
        double F[2] = { a[0] - b[0], a[1] - b[1] };
        double det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
        if (det == 0 || !isfinite(det)) return false;
        double d1 = (F[0] * J[1][1] - F[1] * J[0][1]) / det;
        double d2 = (J[0][0] * F[1] - J[1][0] * F[0]) / det;
        *t1 -= d1;
        *t2 -= d2;
        if (fabs(d1) <= 1e-13 * fmax(1.0, fabs(*t1)) && fabs(d2) <= 1e-13 * fmax(1.0, fabs(*t2))) return true;
    }
    return false;
}

typedef struct { double a, b; } PpPair;

static int pp_pair_cmp(const void* x, const void* y) {
    const PpPair* p = x;
    const PpPair* q = y;
    if (p->a != q->a) return (p->a > q->a) - (p->a < q->a);
    return (p->b > q->b) - (p->b < q->b);
}

/* The self-intersections of the curve: pairs {t1, t2}, t1 < t2, with the
 * same point -- within one closing period [0, T) for a closed curve, else
 * within the estimator's window.  Crossings of the sampled polyline (2000
 * segments), refined by Newton's method. */
static Expr* pp_self_one(PrScope* s, Expr* g) {
    enum { N = 2000, MAXP = 256 };
    PpCurve c;
    pp_open(s, g, &c);
    bool quasi;
    double T = pp_closing_period(s, g, &c, &quasi);
    double lo, hi;
    if (T > 0 && !quasi) { lo = 0; hi = T; }
    else {
        double saved = s->deadline;
        pp_window(s, g, &lo, &hi);
        s->deadline = saved;
        T = 0;
    }
    double (*p)[2] = malloc(sizeof(double[2]) * (N + 1));
    unsigned char* d = malloc(N + 1);
    double dt = (hi - lo) / N;
    for (int i = 0; i <= N; i++) d[i] = pp_point(s, &c, lo + dt * i, p[i]);
    PpPair* pr = malloc(sizeof(PpPair) * MAXP);
    int np = 0;
    for (int i = 0; i < N && np < MAXP && !pr_expired(s); i++) {
        if (!d[i] || !d[i + 1]) continue;
        double ax0 = fmin(p[i][0], p[i + 1][0]), ax1 = fmax(p[i][0], p[i + 1][0]);
        double ay0 = fmin(p[i][1], p[i + 1][1]), ay1 = fmax(p[i][1], p[i + 1][1]);
        for (int j = i + 2; j < N && np < MAXP; j++) {
            if (!d[j] || !d[j + 1]) continue;
            if (T > 0 && i == 0 && j == N - 1) continue;          /* adjacent across the period */
            if (fmax(p[j][0], p[j + 1][0]) < ax0 || fmin(p[j][0], p[j + 1][0]) > ax1
                || fmax(p[j][1], p[j + 1][1]) < ay0 || fmin(p[j][1], p[j + 1][1]) > ay1)
                continue;
            /* p[i] + u (p[i+1] - p[i]) == p[j] + v (p[j+1] - p[j]) */
            double rx = p[i + 1][0] - p[i][0], ry = p[i + 1][1] - p[i][1];
            double sx = p[j + 1][0] - p[j][0], sy = p[j + 1][1] - p[j][1];
            double den = rx * sy - ry * sx;
            if (den == 0) continue;
            double qx = p[j][0] - p[i][0], qy = p[j][1] - p[i][1];
            double u = (qx * sy - qy * sx) / den, v = (qx * ry - qy * rx) / den;
            if (u < 0 || u >= 1 || v < 0 || v >= 1) continue;
            double t1 = lo + dt * (i + u), t2 = lo + dt * (j + v);
            if (!pp_newton_pair(s, &c, &t1, &t2)) continue;
            if (T > 0) { t1 = pp_mod(t1, T); t2 = pp_mod(t2, T); }
            else if (t1 < lo - 1e-9 * (hi - lo) || t2 > hi + 1e-9 * (hi - lo)) continue;
            if (t1 > t2) { double tt = t1; t1 = t2; t2 = tt; }
            if (t2 - t1 <= 1e-6 * fmax(1.0, fabs(t2))) continue;
            if (fabs(t1) < 1e-9) t1 = 0.0;
            bool dup = false;
            for (int k = 0; k < np && !dup; k++)
                if (fabs(pr[k].a - t1) <= 1e-7 * fmax(1.0, fabs(t1))
                    && fabs(pr[k].b - t2) <= 1e-7 * fmax(1.0, fabs(t2)))
                    dup = true;
            if (!dup) { pr[np].a = t1; pr[np].b = t2; np++; }
        }
    }
    qsort(pr, (size_t)np, sizeof(PpPair), pp_pair_cmp);
    Expr** a = malloc(sizeof(Expr*) * (np ? np : 1));
    for (int k = 0; k < np; k++) a[k] = pr_range_list2(pr[k].a, pr[k].b);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, (size_t)np);
    free(a);
    free(pr);
    free(p);
    free(d);
    pp_close(&c);
    return out;
}

Expr* builtin_prp_self_intersections(Expr* res) {
    return pp_call("ParametricPlot`EstimatePlotRange`SelfIntersections", res, pp_self_one, true);
}

/* ================================================================== */
/* PolarPlot r(theta)                                                   */
/* ================================================================== */

/* The closing angle of the polar curve r(theta): the least T for which the
 * curve is drawn whole -- r(theta + T) == r(theta) with T a multiple of
 * 2 Pi, or r(theta + T) == -r(theta) with T an odd multiple of Pi (the point
 * (-r, theta + Pi) is (r, theta)).  T is sought among the half-multiples of
 * r's period P: Cos[3 theta] closes at Pi, Cos[2 theta] at 2 Pi, the rose
 * Cos[5 theta/3] at 3 Pi (p q odd: q Pi).  A radius free of theta (a
 * circle) closes at 2 Pi.  0: not periodic; *quasi as for the period. */
static double pq_closing_angle(PrScope* s, const Expr* r, const PrFn* fr, bool* quasi, double* Pq) {
    *quasi = false;
    *Pq = 0;
    if (!mentions(r, s->vars[0])) return 2 * M_PI;
    double P = pr_period_q(s, r, 0, quasi);
    *Pq = P;
    if (!(P > 0) || *quasi) return 0;
    for (int j = 1; j <= 96; j++) {
        double T = 0.5 * j * P, m = T / (2 * M_PI);
        double frac = m - floor(m + 0.5);
        if (fabs(frac) < 1e-9 && pp_closes(s, fr, 1, T, 1)) return T;
        double half = m - floor(m) - 0.5;
        if (fabs(half) < 1e-9 && pp_closes(s, fr, 1, T, -1)) return T;
    }
    /* periodic but never closing (Cos[Sqrt[2] theta]: no multiple of its
     * period is one of 2 Pi): quasi-periodic as a curve */
    *quasi = true;
    return 0;
}

/* A closed polar curve with asymptotic directions (1/Cos[theta]: the line
 * x == 1, r infinite at Pi/2; Tan[theta]: x == +-1 at Pi/2 and 3 Pi/2): the
 * window is moved so that the first pole p0 falls at its ends
 * ({p0, p0 + T}), whose neighbourhoods are then cut where |r| exceeds five
 * times its median -- the curve is drawn whole and the plotter is not handed
 * the infinite stretch.  The other poles fall inside the window: ParametricPlot
 * breaks the curve at each and trims their runaway tails from the band it
 * shows (plot_pole_exclusions, plot_band_trim), so every asymptotic direction
 * is cut.  Each end is cut from the point midway to the nearest other pole
 * (half the closing angle when there is one pole).  False when r has no
 * pole. */
static bool pq_pole_window(PrScope* s, Expr* r, const PrFn* fa, double T, double* lo, double* hi) {
    PrPool1 pool;
    DVec cand = DV_INIT;
    pr_pool1_build(s, r, &pool, pr_now() + 0.5 * PR_BUDGET_SYM_1D * s->scale);
    pr_pool1_collect(&pool, PB(DEN) | PB(POLE), &cand);
    pr_pool1_free(&pool);
    /* the median of |r| over the closing angle */
    enum { M = 201 };
    double v[M];
    int nv = 0;
    for (int i = 0; i < M; i++) {
        double y;
        if (prfn_at(s, fa, T * (i + 0.5) / M, &y)) v[nv++] = y;
    }
    if (nv < 20) { free(cand.v); return false; }
    qsort(v, (size_t)nv, sizeof(double), dbl_cmp);
    double med = v[nv / 2], cap = 5 * med;
    DVec poles = DV_INIT;
    for (size_t i = 0; i < cand.n; i++) {
        double p = cand.v[i], y1, y2, d = 1e-7 * fmax(1.0, fabs(p));
        if (prfn_at(s, fa, p - d, &y1) && prfn_at(s, fa, p + d, &y2) && fmin(y1, y2) > 1e4 * med)
            dv_push(&poles, pp_mod(p, T));
        else if ((prfn_at(s, fa, p - d, &y1) && y1 > 1e4 * med) || (prfn_at(s, fa, p + d, &y2) && y2 > 1e4 * med))
            dv_push(&poles, pp_mod(p, T));
    }
    free(cand.v);
    pp_unique_mod(&poles, T);
    bool ok = poles.n >= 1 && med > 0;
    if (ok) {
        qsort(poles.v, poles.n, sizeof(double), dbl_cmp);
        double p = poles.v[0];
        double k = floor(-p / T - 0.5 + 0.5);
        double a = p + k * T, b = a + T;
        /* where each end's cut starts: midway to the nearest other pole */
        double next = poles.n > 1 ? poles.v[1] - p : T, prev = poles.n > 1 ? p + T - poles.v[poles.n - 1] : T;
        /* cut each end where |r| has come down to the cap */
        for (int side = 0; side < 2; side++) {
            double inner = side == 0 ? a + 0.5 * next : b - 0.5 * prev, outer = side == 0 ? a : b, y;
            if (!prfn_at(s, fa, inner, &y) || y > cap) { ok = false; break; }
            for (int it = 0; it < 60; it++) {
                double m = 0.5 * (inner + outer);
                if (prfn_at(s, fa, m, &y) && y <= cap) inner = m; else outer = m;
            }
            if (side == 0) a = inner; else b = inner;
        }
        if (ok) { *lo = a; *hi = b; }
        if (pr_debug()) fprintf(stderr, "[plotrange] polar: %zu poles per closing angle, window {%g, %g}\n",
                                poles.n, *lo, *hi);
    }
    free(poles.v);
    return ok;
}

/* The theta-window of one radius r (evaluated). */
static void pq_window(PrScope* s, Expr* r, double* lo, double* hi) {
    PrFn fr, fa;
    prfn_init(&fr, s, r);
    Expr* ab = mk1(SYM_Abs, expr_copy(r));
    prfn_init(&fa, s, ab);
    pr_hp_budget = PR_HP_MAX_PROBES;
    bool quasi;
    double P;
    double T = pq_closing_angle(s, r, &fr, &quasi, &P);
    bool done = false;
    if (T > 0) {
        /* a closed curve is drawn once: one closing angle (its asymptotic
         * direction, if it has one, at the ends) */
        *lo = 0;
        *hi = T;
        if (pq_pole_window(s, r, &fa, T, lo, hi)) done = pr_sane(lo, hi);
        else done = pr_finalize_1d(s, &fa, lo, hi, true);
    } else if (quasi && P > 0) {
        /* it never closes: two turns of the slowest wave, at least two turns */
        *lo = 0;
        *hi = 2 * fmax(P, 2 * M_PI);
        done = pr_finalize_1d(s, &fa, lo, hi, true);
    }
    if (!done) {
        PrPool1 pool;
        DVec feat = DV_INIT;
        pr_pool1_build(s, r, &pool, pr_now() + PR_BUDGET_SYM_1D * s->scale);
        bool unb = pr_pool1_collect(&pool, PP_MASK, &feat);
        pr_pool1_free(&pool);
        pr_sort_unique(&feat);
        pr_verify_features(s, &fa, &feat);
        if (pr_debug()) {
            fprintf(stderr, "[plotrange] polar: %zu features%s:", feat.n, unb ? " (unbounded)" : "");
            for (size_t i = 0; i < feat.n; i++) fprintf(stderr, " %.6g", feat.v[i]);
            fprintf(stderr, "\n");
        }
        PrHull hull;
        bool ok = pr_select(&feat, unb, 6, pr_wave_scale(s, r, 0), lo, hi, &hull);
        if (!ok || (hull.bounded && hull.b - hull.a <= 1e-9 * fmax(1.0, fabs(hull.a) + fabs(hull.b)))) {
            /* one feature or none (the spiral theta from its passage through
             * the origin): a few turns from it */
            double c0 = ok ? hull.a : 0.0;
            if (fabs(c0) < 1e-9) c0 = 0.0;
            *lo = c0;
            *hi = c0 + PP_TURNS * 2 * M_PI;
        } else if (hull.bounded) {
            pr_widen_1d(s, &fa, &hull, lo, hi);
        } else {
            double W = *hi - *lo, L;
            for (int side = -1; side <= 1; side += 2)
                if (pr_limit(s, &fa, side, &L)) pr_extend_to_limit(s, &fa, side, L, 10 * W, lo, hi);
        }
        free(feat.v);
        /* the turns of a lone feature are kept exact; the rest rounded */
        bool exact = !ok || (hull.bounded && hull.b - hull.a <= 1e-9 * fmax(1.0, fabs(hull.a) + fabs(hull.b)));
        if (!pr_finalize_1d(s, &fa, lo, hi, exact)) {
            *lo = 0;
            *hi = 2 * M_PI;
            if (!pr_finalize_1d(s, &fa, lo, hi, true)) { *lo = 0; *hi = 2 * M_PI; }
        }
        *lo = pc_tidy(*lo);
        *hi = pc_tidy(*hi);
    }
    prfn_free(&fa);
    prfn_free(&fr);
    expr_free(ab);
}

void plot_estimate_range_polar(Expr* body, Expr* tv, double* lo, double* hi) {
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &tv, 1, PR_BUDGET_1D);
    Expr* g = pr_eval_body(&s, body);
    if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        /* several radii: the hull of their windows */
        size_t n = g->data.function.arg_count;
        *lo = INFINITY;
        *hi = -INFINITY;
        for (size_t i = 0; i < n; i++) {
            double a, b;
            s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
            pq_window(&s, g->data.function.args[i], &a, &b);
            if (a < *lo) *lo = a;
            if (b > *hi) *hi = b;
        }
        if (!pr_sane(lo, hi)) { *lo = 0; *hi = 2 * M_PI; }
    } else {
        pq_window(&s, g, lo, hi);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

Expr* builtin_polar_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars("PolarPlot`EstimatePlotRange", res, 1, &var)) return NULL;
    double lo, hi;
    plot_estimate_range_polar(res->data.function.args[0], var, &lo, &hi);
    expr_free(var);
    return pr_range_list2(lo, hi);
}

static Expr* pq_closing_one(PrScope* s, Expr* r) {
    PrFn fr;
    prfn_init(&fr, s, r);
    bool quasi;
    double P, T = pq_closing_angle(s, r, &fr, &quasi, &P);
    prfn_free(&fr);
    if (quasi) return pp_period_result(P, true);
    return pp_period_result(T, false);
}

Expr* builtin_prq_closing_angle(Expr* res) {
    return pp_call("PolarPlot`EstimatePlotRange`ClosingAngle", res, pq_closing_one, false);
}

/* The angles where the curve passes through the origin: the zeros of r (as
 * Plot`EstimatePlotRange`Zeros), within one closing angle [0, T) of a closed
 * curve (1 + Cos[theta]: {Pi}). */
static Expr* pq_origin_one(PrScope* s, Expr* r) {
    PrFn fr;
    prfn_init(&fr, s, r);
    bool quasi;
    double P, T = pq_closing_angle(s, r, &fr, &quasi, &P);
    prfn_free(&fr);
    PrSet set;
    pr_zeros_set(s, r, &set);
    if (T > 0 && mentions(r, s->vars[0])) {
        /* the representatives of a periodic set cover two periods of r,
         * which span at least the closing angle's half-multiples; reduce */
        pp_reduce_mod(&set.pts, T);
        set.infinite = false;
    }
    Expr* out = pr_set_result(&set);
    free(set.pts.v);
    return out;
}

Expr* builtin_prq_origin_passages(Expr* res) {
    return pp_call("PolarPlot`EstimatePlotRange`OriginPassages", res, pq_origin_one, false);
}
