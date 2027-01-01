/* Tests for ContourPlot3D`EstimatePlotRange, RegionPlot3D`EstimatePlotRange,
 * ParametricPlot3D`EstimatePlotRange, their feature routines, and the
 * iterator-less ContourPlot3D[f] / RegionPlot3D[pred] / ParametricPlot3D[{x, y, z}]
 * forms (src/graphics/plotrange_3d.c; design in
 * docs/design/plot_range_estimation.md §20).
 *
 * Every window is checked against the safeguards (finite, ordered, capped,
 * a minimum width, inside the time budget) and then against what the picture
 * must show.  Headless: MATHILDA_NO_GRAPHICS_WINDOW keeps the plotters from
 * opening a window. */
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "core.h"
#include "mtime.h"
#include "test_utils.h"
#include "plotrange.h"
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#define C3 "ContourPlot3D`EstimatePlotRange"
#define R3 "RegionPlot3D`EstimatePlotRange"
#define P3 "ParametricPlot3D`EstimatePlotRange"

/* The budget every estimate must meet (the estimators' own budgets are a few
 * seconds for a pathological body; every case here takes far less). */
#define MAX_SECONDS 12.0

static void failf(const char* what, const char* call) {
    fprintf(stderr, "FAIL: %s: %s\n", what, call);
    abort();
}

/* Evaluate `call` to a box of n {lo, hi} pairs (n = 1: a single {lo, hi}),
 * check the safeguards and the budget; r gets lo/hi per axis. */
static void est_box(const char* call, int n, double* r) {
    Expr* p = parse_expression(call);
    if (!p) failf("does not parse", call);
    double t0 = mth_mono_seconds();
    Expr* res = evaluate(p);
    double dt = mth_mono_seconds() - t0;
    expr_free(p);
    res = test_delist(res);
    char* str = expr_to_string(res);
    bool ok = res->type == EXPR_FUNCTION;
    for (int a = 0; ok && a < n; a++) {
        const Expr* pair = n == 1 ? res : (a < (int)res->data.function.arg_count ? res->data.function.args[a] : NULL);
        if (n > 1 && (int)res->data.function.arg_count != n) { ok = false; break; }
        if (!pair || pair->type != EXPR_FUNCTION || pair->data.function.arg_count != 2
            || pair->data.function.args[0]->type != EXPR_REAL || pair->data.function.args[1]->type != EXPR_REAL) {
            ok = false;
            break;
        }
        r[2 * a] = pair->data.function.args[0]->data.real;
        r[2 * a + 1] = pair->data.function.args[1]->data.real;
    }
    if (!ok) {
        fprintf(stderr, "FAIL: %s returned %s\n", call, str ? str : "?");
        abort();
    }
    for (int a = 0; a < n; a++) {
        double lo = r[2 * a], hi = r[2 * a + 1];
        if (!isfinite(lo) || !isfinite(hi) || !(lo < hi) || fabs(lo) > 1e15 || fabs(hi) > 1e15
            || hi - lo < fmax(1e-10, 1e-6 * fabs(0.5 * (lo + hi))) * 0.999) {
            fprintf(stderr, "FAIL: unsafe window %s for %s\n", str ? str : "?", call);
            abort();
        }
    }
    if (dt > MAX_SECONDS) {
        fprintf(stderr, "FAIL: %s took %.2f s\n", call, dt);
        abort();
    }
    free(str);
    expr_free(res);
}

static void expect_true(const char* e) { assert_eval_eq(e, "True", 0); }

/* near3[r, v]: equal to 1e-6 element-wise (same shape) */
static void define_near(void) {
    assert_eval_eq("near3[a_List, b_List] := Dimensions[a] == Dimensions[b] && "
                   "(Length[a] == 0 || Max[Abs[N[Flatten[a] - Flatten[b]]]] < 10^-6); "
                   "near3[___] := False; "
                   "inside3[r_List, pts_List] := And @@ Flatten[Table[r[[k, 1]] < p[[k]] < r[[k, 2]], {p, pts}, {k, 3}]]; "
                   "width3[r_List] := Max[r[[All, 2]] - r[[All, 1]]]; Null",
                   "Null", 0);
}

/* The window of `call` equals `expect` (a box, to 1e-6). */
static void expect_box(const char* call, const char* expect) {
    char buf[2048];
    snprintf(buf, sizeof buf, "near3[%s, %s]", call, expect);
    assert_eval_eq(buf, "True", 0);
}

/* ------------------------------------------------------------------ */
/* ContourPlot3D: implicit surfaces                                     */
/* ------------------------------------------------------------------ */

void test_contour3d_bounded_surfaces(void) {
    define_near();
    double r[6];
    est_box(C3 "[x^2 + y^2 + z^2 == 1]", 3, r);
    /* the sphere whole, a 10% margin */
    expect_box(C3 "[x^2 + y^2 + z^2 == 1]", "{{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}");
    /* axes independent: the ellipsoid's semi-axes 2, 1, 3 */
    expect_box(C3 "[x^2/4 + y^2 + z^2/9 == 1]", "{{-2.4, 2.4}, {-1.2, 1.2}, {-4, 4}}");
    /* the torus: outer radius 3, tube radius 1 */
    est_box(C3 "[(Sqrt[x^2 + y^2] - 2)^2 + z^2 == 1]", 3, r);
    expect_true("inside3[" C3 "[(Sqrt[x^2 + y^2] - 2)^2 + z^2 == 1], {{3, 0, 0}, {-3, 0, 0}, {0, 3, 0}, {0, -3, 0}, {2, 0, 1}, {2, 0, -1}}]");
    expect_true("width3[" C3 "[(Sqrt[x^2 + y^2] - 2)^2 + z^2 == 1]] <= 8");
    /* off the origin: the sphere about (3, -2, 0), with the origin near it
     * kept in view (the shared per-axis selection, as ContourPlot's circle
     * (x - 3)^2 + (y + 2)^2 == 1 gets {{-0.4, 4.4}, {-3.4, 0.4}}); far off,
     * the sphere alone */
    expect_box(C3 "[(x - 3)^2 + (y + 2)^2 + z^2 == 1]", "{{-0.4, 4.4}, {-3.4, 0.4}, {-1.2, 1.2}}");
    expect_box(C3 "[(x - 30)^2 + (y + 20)^2 + z^2 == 1]", "{{28.8, 31.2}, {-21.2, -18.8}, {-1.2, 1.2}}");
    /* a quartic with its bumps: (x^2 + y^2 + z^2 - 1)^2 == x y z stays near the unit sphere */
    expect_true("width3[" C3 "[(x^2 + y^2 + z^2 - 1)^2 == x y z]] <= 3");
    /* scaling: the sphere of radius 5 gets five times the window */
    expect_box(C3 "[x^2 + y^2 + z^2 == 25]", "{{-6, 6}, {-6, 6}, {-6, 6}}");
    /* other variable names, canonical order */
    expect_box(C3 "[a^2 + b^2/4 + c^2 == 1]", "{{-1.2, 1.2}, {-2.4, 2.4}, {-1.2, 1.2}}");
    expect_true(C3 "[a^2 + b^2/4 + c^2 == 1] == " C3 "[a^2 + b^2/4 + c^2 == 1, a, b, c]");
}

void test_contour3d_unbounded_surfaces(void) {
    define_near();
    /* the one-sheet hyperboloid: the waist, and the flare until the surface
     * has come within 5% of the window of its asymptotic cone */
    expect_box(C3 "[x^2 + y^2 - z^2 == 1]", "{{-2.8, 2.8}, {-2.8, 2.8}, {-2.8, 2.8}}");
    /* the same along another axis, and the two-sheet hyperboloid */
    expect_box(C3 "[z^2 + y^2 - x^2 == 1]", "{{-2.8, 2.8}, {-2.8, 2.8}, {-2.8, 2.8}}");
    expect_box(C3 "[z^2 - x^2 - y^2 == 1]", "{{-2.8, 2.8}, {-2.8, 2.8}, {-2.8, 2.8}}");
    /* x y z == 1 approaches the coordinate planes: the 2-D x y == 1 gets {-4, 4} */
    expect_box(C3 "[x y z == 1]", "{{-4, 4}, {-4, 4}, {-4, 4}}");
    /* a larger hyperboloid waist: a larger window */
    expect_true("width3[" C3 "[x^2 + y^2 - z^2 == 4]] > width3[" C3 "[x^2 + y^2 - z^2 == 1]]");
    /* the paraboloid: eight radii of curvature at its vertex, the empty half
     * below it trimmed away */
    expect_box(C3 "[z == x^2 + y^2]", "{{-2.4, 2.4}, {-2.4, 2.4}, {-0.4, 4}}");
    expect_box(C3 "[x == y^2 + z^2]", "{{-0.4, 4}, {-2.4, 2.4}, {-2.4, 2.4}}");
    /* the plane: its three axis crossings and the point nearest the origin */
    expect_true("inside3[" C3 "[x + y + z == 1], {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, 0}}]");
    expect_true("width3[" C3 "[x + y + z == 1]] <= 2");
    /* the cylinder (z not in the equation): the circle, and a height of its
     * scale; the cone: its vertex */
    expect_true("Module[{r = " C3 "[x^2 + y^2 == 1, x, y, z]}, r[[1]] == r[[2]] == {-1.2, 1.2} && r[[3, 2]] - r[[3, 1]] <= 4]");
    expect_box(C3 "[x^2 + y^2 == z^2]", "{{-2, 2}, {-2, 2}, {-2, 2}}");
    /* the saddle z == x y: a lone feature at the origin, eight radii */
    double r[6];
    est_box(C3 "[z == x y]", 3, r);
    if (!(r[0] < -2 && r[1] > 2 && r[1] - r[0] <= 20)) failf("saddle window", "z == x y");
}

void test_contour3d_functions(void) {
    define_near();
    /* the level surfaces of a function: the sections' windows (Plot3D's
     * estimator), the 3-D critical points, periods */
    expect_box(C3 "[x^4 + y^4 + z^4 - 2 (x^2 + y^2 + z^2)]", "{{-3.5, 3.5}, {-3.5, 3.5}, {-3.5, 3.5}}");
    expect_true(C3 "[Sin[x] Sin[y] Sin[z]] == {{-2 Pi, 2 Pi}, {-2 Pi, 2 Pi}, {-2 Pi, 2 Pi}} // N");
    /* a section's window is Plot3D's */
    expect_true("Module[{r = " C3 "[x Exp[-x^2 - y^2 - z^2]], p = Plot3D`EstimatePlotRange[x Exp[-x^2 - y^2]]}, "
                "r[[1]] == p[[1]] && r[[2]] == p[[2]]]");
    /* an off-centre minimum is inside */
    expect_true("inside3[" C3 "[(x - 3)^2 + (y - 3)^2 + (z - 3)^2], {{3, 3, 3}}]");
    /* a list of functions: the hull */
    double r[6];
    est_box(C3 "[{Sin[x] Sin[y] Sin[z], (x - 20)^2 + y^2 + z^2}]", 3, r);
    if (!(r[1] >= 20)) failf("list hull", "{Sin[x] Sin[y] Sin[z], (x - 20)^2 + y^2 + z^2}");
    /* the domain of a radicand */
    expect_box(C3 "[Sqrt[1 - x^2 - y^2 - z^2]]", "{{-1, 1}, {-1, 1}, {-1, 1}}");
}

void test_contour3d_lists(void) {
    define_near();
    /* two surfaces: both whole, their intersection curve's extremes inside */
    expect_box(C3 "[{x^2 + y^2 + z^2 == 4, z == x^2}]", "{{-2.4, 2.4}, {-3, 3}, {-3, 3}}");
    expect_true("inside3[" C3 "[{x^2 + y^2 + z^2 == 1, (x - 3)^2 + y^2 + z^2 == 1}], {{-1, 0, 0}, {4, 0, 0}}]");
}

/* ------------------------------------------------------------------ */
/* RegionPlot3D                                                         */
/* ------------------------------------------------------------------ */

void test_region3d(void) {
    define_near();
    double r[6];
    est_box(R3 "[x^2 + y^2 + z^2 < 1]", 3, r);
    expect_box(R3 "[x^2 + y^2 + z^2 < 1]", "{{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}");
    /* bounded by a paraboloid and a plane: whole, its top at 4 */
    expect_box(R3 "[z > x^2 + y^2 && z < 4]", "{{-2.4, 2.4}, {-2.4, 2.4}, {-0.4, 4.4}}");
    /* a box: each axis its own extent */
    expect_box(R3 "[0 < x < 1 && 0 < y < 2 && 0 < z < 3]", "{{-0.1, 1.1}, {-0.2, 2.2}, {-0.4, 3.4}}");
    /* outside a ball: the ball and as much space beyond it */
    expect_box(R3 "[x^2 + y^2 + z^2 > 1]", "{{-2, 2}, {-2, 2}, {-2, 2}}");
    /* unbounded, approaching its cone */
    expect_box(R3 "[x y z > 1]", "{{-4, 4}, {-4, 4}, {-4, 4}}");
    /* the Steinmetz solid */
    expect_box(R3 "[x^2 + y^2 < 1 && x^2 + z^2 < 1]", "{{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}");
    /* off the origin, and a union */
    expect_true("inside3[" R3 "[(x - 5)^2 + y^2 + z^2 < 1], {{4.01, 0, 0}, {5.99, 0, 0}}] && "
                "width3[" R3 "[(x - 5)^2 + y^2 + z^2 < 1]] < 4");
    expect_true("inside3[" R3 "[x^2 + y^2 + z^2 < 1 || (x - 4)^2 + y^2 + z^2 < 1], {{-0.99, 0, 0}, {4.99, 0, 0}}]");
    /* a list of predicates is their union */
    expect_true(R3 "[{x^2 + y^2 + z^2 < 1, (x - 4)^2 + y^2 + z^2 < 1}] == "
                R3 "[x^2 + y^2 + z^2 < 1 || (x - 4)^2 + y^2 + z^2 < 1]");
}

/* ------------------------------------------------------------------ */
/* ParametricPlot3D                                                     */
/* ------------------------------------------------------------------ */

void test_parametric3d_curves(void) {
    define_near();
    double r[2];
    /* the helix: two turns */
    est_box(P3 "[{Cos[t], Sin[t], t/5}]", 1, r);
    expect_true(P3 "[{Cos[t], Sin[t], t/5}] == {0, 4 Pi} // N");
    expect_true(P3 "[{Cos[t], Sin[t], 3 t}, t] == {0, 4 Pi} // N");
    expect_true(P3 "[{Cos[2 t], Sin[2 t], t}] == {0, 2 Pi} // N");
    /* a helix with a wobble: still a translation period */
    expect_true(P3 "[{Cos[t], Sin[t], t + Sin[3 t]/5}] == {0, 4 Pi} // N");
    /* a closed space curve: once (the trefoil, Viviani's curve with period 4 Pi) */
    expect_true(P3 "[{Sin[t] + 2 Sin[2 t], Cos[t] - 2 Cos[2 t], -Sin[3 t]}] == {0, 2 Pi} // N");
    expect_true(P3 "[{1 + Cos[t], Sin[t], 2 Sin[t/2]}] == {0, 4 Pi} // N");
    /* quasi-periodic: two periods of the slowest component */
    expect_true(P3 "[{Cos[t], Sin[t], Cos[Sqrt[2] t]}] == {0, 4 Pi} // N");
    /* the twisted cubic: its own scale about the lone feature at 0 */
    est_box(P3 "[{t, t^2, t^3}]", 1, r);
    if (!(r[0] < -0.8 && r[1] > 0.8 && r[1] - r[0] < 4)) failf("twisted cubic", "{t, t^2, t^3}");
    /* a list of curves: the hull */
    est_box(P3 "[{{Cos[t], Sin[t], 0}, {t, 0, t^2}}, t]", 1, r);
    if (!(r[0] < -1 && r[1] >= 2 * M_PI - 1e-9)) failf("curve hull", "{{Cos[t], Sin[t], 0}, {t, 0, t^2}}");
}

void test_parametric3d_surfaces(void) {
    define_near();
    double r[4];
    est_box(P3 "[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}]", 2, r);
    /* the sphere covered once: u one period, v half of its own */
    expect_true(P3 "[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, u, v] == {{0, 2 Pi}, {0, Pi}} // N");
    /* the torus: one period in each angle */
    expect_true(P3 "[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u], Sin[v]}] == {{0, 2 Pi}, {0, 2 Pi}} // N");
    /* the Moebius strip: its centre circle is a curve, so the width keeps its
     * sign and u needs half of its period 4 Pi */
    est_box(P3 "[{(1 + v Cos[u/2]) Cos[u], (1 + v Cos[u/2]) Sin[u], v Sin[u/2]}, u, v]", 2, r);
    if (!(r[0] == 0 && fabs(r[1] - 2 * M_PI) < 1e-9 && r[2] < 0 && r[3] > 0)) failf("Moebius", "covered once");
    /* a paraboloid parametrised by radius and angle: r = 0 is one point and
     * (t + Pi, -r) the same point, so the radius is radial (r >= 0); the
     * double cone {r Cos[t], r Sin[t], r} has no such symmetry (-r is the
     * other nappe) and keeps both signs */
    est_box(P3 "[{r Cos[t], r Sin[t], r^2}, r, t]", 2, r);
    if (!(r[0] == 0 && r[1] > 0 && r[2] == 0 && fabs(r[3] - 2 * M_PI) < 1e-9)) failf("paraboloid", "radial");
    est_box(P3 "[{r Cos[t], r Sin[t], r}, r, t]", 2, r);
    if (!(r[0] < 0 && r[1] > 0 && r[2] == 0 && fabs(r[3] - 2 * M_PI) < 1e-9)) failf("double cone", "both nappes");
    /* a graph: the components' windows */
    est_box(P3 "[{u, v, u^2 - v^2}]", 2, r);
}

/* ------------------------------------------------------------------ */
/* Routines                                                             */
/* ------------------------------------------------------------------ */

void test_routines(void) {
    define_near();
    /* singular points: the cone's vertex, none on a sphere; two touching spheres */
    expect_true("near3[" C3 "`SingularPoints[x^2 + y^2 == z^2], {{0, 0, 0}}]");
    expect_true("near3[" C3 "`SingularPoints[x^2 + y^2 + z^2 == 1, {x, y, z}], {}]");
    expect_true("near3[" C3 "`SingularPoints[x^2 + y^2 == z^2 (1 - z)], {{0, 0, 0}}]");
    /* extremes of the coordinates, classified */
    assert_eval_eq(C3 "`SurfaceExtremes[x^2/4 + y^2 + z^2/9 == 1]",
                   "<|\"XMin\" -> {{-2.0, 0.0, 0.0}}, \"XMax\" -> {{2.0, 0.0, 0.0}}, "
                   "\"YMin\" -> {{0.0, -1.0, 0.0}}, \"YMax\" -> {{0.0, 1.0, 0.0}}, "
                   "\"ZMin\" -> {{0.0, 0.0, -3.0}}, \"ZMax\" -> {{0.0, 0.0, 3.0}}|>", 0);
    /* the paraboloid has a lowest point and no highest; the hyperboloid's
     * waist points are not extremes of z */
    expect_true("Module[{e = " C3 "`SurfaceExtremes[z == x^2 + y^2]}, near3[e[\"ZMin\"], {{0, 0, 0}}] && e[\"ZMax\"] == {}]");
    expect_true("Module[{e = " C3 "`SurfaceExtremes[x^2 + y^2 - z^2 == 1]}, e[\"ZMin\"] == {} && e[\"ZMax\"] == {}]");
    /* critical points of a function */
    expect_true("Module[{c = " C3 "`CriticalPoints[x^4 + y^4 + z^4 - 2 (x^2 + y^2 + z^2)]}, "
                "Length[c[\"Minima\"]] == 8 && near3[c[\"Maxima\"], {{0, 0, 0}}] && Length[c[\"Saddles\"]] == 18]");
    expect_true("Module[{c = " C3 "`CriticalPoints[x^2 + y^2 - z^2, {x, y, z}]}, near3[c[\"Saddles\"], {{0, 0, 0}}]]");
    expect_true("Module[{c = " C3 "`CriticalPoints[x + y + z]}, c[\"Minima\"] == c[\"Maxima\"] == c[\"Saddles\"] == {}]");
    /* asymptotic cones */
    expect_true("Module[{a = " C3 "`AsymptoticCone[{x^2 + y^2 - z^2 == 1, z == x^2 + y^2, x^2 + y^2 + z^2 == 1, x + y + z == 1}]}, "
                "a[[1, \"Cone\"]] && a[[1, \"Radius\"]] > 1 && !a[[2, \"Cone\"]] && a[[3, \"Bounded\"]] && "
                "!a[[4, \"Cone\"]] && !a[[4, \"Bounded\"]]]");
    /* RegionPlot3D: bounded? */
    assert_eval_eq(R3 "`Bounded[x^2 + y^2 + z^2 < 1]", "True", 0);
    assert_eval_eq(R3 "`Bounded[x y z > 1, {x, y, z}]", "False", 0);
    assert_eval_eq(R3 "`Bounded[x^2 + y^2 + z^2 < -1]", "True", 0);
    /* the helix's translation period and shift */
    expect_true("Module[{h = " P3 "`TranslationPeriod[{Cos[t], Sin[t], t/5}]}, "
                "Abs[h[\"Period\"] - 2 Pi] < 10^-9 && near3[h[\"Shift\"], {0, 0, 2 Pi/5}]]");
    expect_true("Module[{h = " P3 "`TranslationPeriod[{t - Sin[t], 1 - Cos[t], Sin[t]}, t]}, "
                "Abs[h[\"Period\"] - 2 Pi] < 10^-9 && near3[h[\"Shift\"], {2 Pi, 0, 0}]]");
    assert_eval_eq(P3 "`TranslationPeriod[{Cos[t], Sin[t], Sin[2 t]}]", "None", 0);
    assert_eval_eq(P3 "`TranslationPeriod[{t, t^2, t^3}]", "None", 0);
    /* covering periods of surfaces */
    expect_true(P3 "`CoveringPeriods[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, {u, v}] == {2 Pi, Pi} // N");
    expect_true(P3 "`CoveringPeriods[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u], Sin[v]}] == {2 Pi, 2 Pi} // N");
    assert_eval_eq(P3 "`CoveringPeriods[{u, v, u v}]", "{None, None}", 0);
}

/* ------------------------------------------------------------------ */
/* The plotters                                                         */
/* ------------------------------------------------------------------ */

void test_plotter_rewrite(void) {
    define_near();
    assert_eval_eq("prBox[g_Graphics3D] := PlotRange /. Options[g, PlotRange]; prBox[g_] := g; Null", "Null", 0);
    expect_true("near3[prBox[ContourPlot3D[x^2 + y^2 + z^2 == 1]], {{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}]");
    expect_true("near3[prBox[ContourPlot3D[a^2 + b^2 + c^2 == 4, a, b, c]], {{-2.4, 2.4}, {-2.4, 2.4}, {-2.4, 2.4}}]");
    expect_true("near3[prBox[ContourPlot3D[x^2 + y^2 + z^2 == 1, Mesh -> None]], {{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}]");
    expect_true("near3[prBox[ContourPlot3D[x^2 + y^2 + z^2 == 1, x, y, z, PlotPoints -> 10]], {{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}]");
    expect_true("near3[prBox[RegionPlot3D[x^2 + y^2 + z^2 < 1]], {{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}]");
    expect_true("near3[prBox[RegionPlot3D[x^2 + y^2 < 1, x, y, z, PlotPoints -> 10]], {{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}]");
    /* the explicit-iterator forms are untouched */
    expect_true("near3[prBox[ContourPlot3D[x^2 + y^2 + z^2 == 1, {x, -2, 2}, {y, -2, 2}, {z, -2, 2}]], {{-2, 2}, {-2, 2}, {-2, 2}}]");
    expect_true("near3[prBox[RegionPlot3D[x^2 + y^2 + z^2 < 1, {x, -3, 3}, {y, -3, 3}, {z, -3, 3}]], {{-3, 3}, {-3, 3}, {-3, 3}}]");
    /* ParametricPlot3D: a curve, a curve with its variable and options, a surface */
    assert_eval_eq("Head[ParametricPlot3D[{Cos[t], Sin[t], t/5}]]", "Graphics3D", 0);
    assert_eval_eq("Head[ParametricPlot3D[{Cos[s], Sin[s], s/5}, s, PlotStyle -> Red]]", "Graphics3D", 0);
    assert_eval_eq("Head[ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, u, v]]", "Graphics3D", 0);
    assert_eval_eq("Head[ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}]]", "Graphics3D", 0);
    assert_eval_eq("Head[ParametricPlot3D[{Cos[t], Sin[t], t}, {t, 0, 1}]]", "Graphics3D", 0);
    /* no suitable free variables: ::novar (seen by Check), unevaluated */
    assert_eval_eq("Check[ContourPlot3D[x^2 + y^2 == 1], $Failed]", "$Failed", 0);
    assert_eval_eq("Quiet[ContourPlot3D[x^2 + y^2 == 1]]", "ContourPlot3D[x^2 + y^2 == 1]", 0);
    assert_eval_eq("Quiet[RegionPlot3D[x > 0]]", "RegionPlot3D[x > 0]", 0);
    assert_eval_eq("Quiet[ParametricPlot3D[{1, 2, 3}]]", "ParametricPlot3D[{1, 2, 3}]", 0);
    assert_eval_eq("Check[ParametricPlot3D[{1, 2, 3}], $Failed]", "$Failed", 0);
    assert_eval_eq("Quiet[ContourPlot3D[5]]", "ContourPlot3D[5]", 0);
}

/* ------------------------------------------------------------------ */
/* Safeguards and API                                                   */
/* ------------------------------------------------------------------ */

void test_safeguards(void) {
    define_near();
    double r[6];
    /* a constant with its variables named: the default box */
    expect_box(C3 "[1, x, y, z]", "{{-10, 10}, {-10, 10}, {-10, 10}}");
    expect_box(C3 "[2 == 3, x, y, z]", "{{-10, 10}, {-10, 10}, {-10, 10}}");
    /* undefined everywhere, empty, beyond the magnitude cap: the default box */
    expect_box(C3 "[Sqrt[-1 - x^2 - y^2 - z^2] == 1]", "{{-10, 10}, {-10, 10}, {-10, 10}}");
    expect_box(C3 "[x^2 + y^2 + z^2 == -1]", "{{-10, 10}, {-10, 10}, {-10, 10}}");
    expect_box(R3 "[x^2 + y^2 + z^2 < -1]", "{{-10, 10}, {-10, 10}, {-10, 10}}");
    expect_box(C3 "[x^2 + y^2 + z^2 == 10^40]", "{{-10, 10}, {-10, 10}, {-10, 10}}");
    /* a tiny surface: sane (the shared per-axis selection has a unit floor) */
    est_box(C3 "[10^20 (x^2 + y^2 + z^2) == 1]", 3, r);
    est_box(C3 "[x^2 + y^2 + z^2 == 10^-8]", 3, r);
    if (!(r[1] < 1e-3 && r[0] > -1e-3)) failf("small sphere", "x^2 + y^2 + z^2 == 10^-8");
    /* steps, conditional definitions, special functions, oscillation: sane, in budget */
    est_box(C3 "[Floor[x] + y^2 + z^2 == 3]", 3, r);
    est_box(C3 "[Gamma[x] + y^2 + z^2 == 3]", 3, r);
    est_box(C3 "[x^2 + y^2 + z^2 + Sin[5 x y z] == 2]", 3, r);
    est_box(C3 "[Exp[x] + y^3 + z Sin[z] == 5]", 3, r);
    est_box(C3 "[1/x + 1/y + 1/z == 1]", 3, r);
    assert_eval_eq("prG3[x_ /; x < 3] := 1; prG3[x_] := 2; Null", "Null", 0);
    est_box(C3 "[prG3[x] + y^2 + z^2 == 4]", 3, r);
    est_box(R3 "[Sin[x] Sin[y] Sin[z] > 0.5]", 3, r);
    est_box(P3 "[{Sin[t^2], Cos[t], Gamma[t]}]", 1, r);
    est_box(P3 "[{1/t, t, t^2}]", 1, r);
    /* no message escapes a probe */
    assert_eval_eq("Head[Check[" C3 "[1/(x^2 + y^2 - z^2) == 1], $Failed]]", "List", 0);
    assert_eval_eq("Head[Check[" R3 "[Log[x] + Sqrt[y] + z < 1], $Failed]]", "List", 0);
    assert_eval_eq("Head[Check[" P3 "[{Log[t], Sqrt[t], 1/t}], $Failed]]", "List", 0);
}

void test_api_forms(void) {
    define_near();
    /* the free variables, as the plots read them */
    expect_true(C3 "[u^2 + v^2 + w^2 == 1] == " C3 "[u^2 + v^2 + w^2 == 1, u, v, w]");
    expect_true(R3 "[u^2 + v^2 + w^2 < 1] == " R3 "[u^2 + v^2 + w^2 < 1, u, v, w]");
    expect_true(P3 "[{Cos[s], Sin[s], s}] == " P3 "[{Cos[s], Sin[s], s}, s]");
    /* the variables keep their values */
    assert_eval_eq("x = 5; {near3[" C3 "[x^2 + y^2 + z^2 == 1, x, y, z], {{-1.2, 1.2}, {-1.2, 1.2}, {-1.2, 1.2}}], x}",
                   "{True, 5}", 0);
    assert_eval_eq("Clear[x]; Null", "Null", 0);
    /* bad calls stay unevaluated, with a message */
    assert_eval_eq("Quiet[" C3 "[x^2 + y^2 == 1]]", C3 "[x^2 + y^2 == 1]", 0);
    assert_eval_eq("Check[" C3 "[x^2 + y^2 + z^2 == 1, x, x, z], $Failed]", "$Failed", 0);
    assert_eval_eq("Quiet[" C3 "[x^2 + y^2 + z^2 == 1, x, y, 3]]", C3 "[x^2 + y^2 + z^2 == 1, x, y, 3]", 0);
    assert_eval_eq("Quiet[" C3 "`SingularPoints[x^2 == 1, {x, y}]]", C3 "`SingularPoints[x^2 == 1, {x, y}]", 0);
    assert_eval_eq("Quiet[" P3 "[{1, 2, 3}]]", P3 "[{1, 2, 3}]", 0);
    /* attributes */
    const char* heads[] = { C3, R3, P3, C3 "`SingularPoints", C3 "`SurfaceExtremes", C3 "`CriticalPoints",
                            C3 "`AsymptoticCone", R3 "`Bounded", P3 "`TranslationPeriod", P3 "`CoveringPeriods" };
    for (size_t i = 0; i < sizeof heads / sizeof heads[0]; i++) {
        char buf[256];
        snprintf(buf, sizeof buf, "Attributes[%s]", heads[i]);
        assert_eval_eq(buf, "{HoldAll, Protected}", 0);
    }
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_contour3d_bounded_surfaces);
    TEST(test_contour3d_unbounded_surfaces);
    TEST(test_contour3d_functions);
    TEST(test_contour3d_lists);
    TEST(test_region3d);
    TEST(test_parametric3d_curves);
    TEST(test_parametric3d_surfaces);
    TEST(test_routines);
    TEST(test_plotter_rewrite);
    TEST(test_safeguards);
    TEST(test_api_forms);

    printf("All plot_range_3d tests passed.\n");
    return 0;
}
