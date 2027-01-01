/* Tests for ComplexPlot`EstimatePlotRange / ComplexPlot3D`EstimatePlotRange,
 * the routines ComplexPlot`EstimatePlotRange`Zeros, `Poles, `BranchPoints,
 * `BranchCuts, `EssentialSingularities, `Period, and the iterator-less
 * ComplexPlot[f] / ComplexPlot3D[f] forms (src/graphics/plotrange_complex.c;
 * design in docs/design/plot_range_estimation.md §19).
 *
 * Every window is checked against the safeguards (finite, ordered, square,
 * capped, inside the time budget) and then against the features it must
 * show.  Headless: MATHILDA_NO_GRAPHICS_WINDOW keeps the plotters from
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

static void fail4(const char* what, const char* body, const double r[4]) {
    fprintf(stderr, "FAIL: %s for %s: window {%.17g, %.17g} x {%.17g, %.17g}\n", what, body, r[0], r[1], r[2], r[3]);
    abort();
}

/* Evaluate `s` to a machine real. */
static double eval_real(const char* s) {
    Expr* p = parse_expression(s);
    if (!p) { fprintf(stderr, "FAIL: does not parse: %s\n", s); abort(); }
    Expr* r = evaluate(p);
    expr_free(p);
    double v = NAN;
    if (r->type == EXPR_REAL) v = r->data.real;
    else if (r->type == EXPR_INTEGER) v = (double)r->data.integer;
    expr_free(r);
    return v;
}

/* head`EstimatePlotRange[body, z] (or [body] when var is NULL) as
 * r = {xmin, xmax, ymin, ymax}, with the safeguards and the budget checked. */
static void est_head(const char* head, const char* body, const char* var, double r[4]) {
    char buf[1024], q[1200];
    if (var) snprintf(buf, sizeof buf, "%s`EstimatePlotRange[%s, %s]", head, body, var);
    else snprintf(buf, sizeof buf, "%s`EstimatePlotRange[%s]", head, body);
    double t0 = mth_mono_seconds();
    Expr* p = parse_expression(buf);
    Expr* w = evaluate(p);
    double dt = mth_mono_seconds() - t0;
    expr_free(p);
    bool list2 = w->type == EXPR_FUNCTION && w->data.function.head->type == EXPR_SYMBOL
                 && strcmp(w->data.function.head->data.symbol.name, "List") == 0 && w->data.function.arg_count == 2;
    if (!list2) {
        char* s = expr_to_string(w);
        fprintf(stderr, "FAIL: %s returned %s\n", buf, s ? s : "?");
        abort();
    }
    expr_free(w);
    const char* part[4] = { "Re[w[[1]]]", "Re[w[[2]]]", "Im[w[[1]]]", "Im[w[[2]]]" };
    for (int a = 0; a < 4; a++) {
        snprintf(q, sizeof q, "Module[{w = %s}, N[%s]]", buf, part[a]);
        r[a] = eval_real(q);
    }
    for (int a = 0; a < 4; a++)
        if (!isfinite(r[a]) || fabs(r[a]) > 1e15) fail4("non-finite or huge bound", body, r);
    if (!(r[0] < r[1]) || !(r[2] < r[3])) fail4("empty or inverted window", body, r);
    double wx = r[1] - r[0], wy = r[3] - r[2];
    if (fabs(wx - wy) > 1e-9 * fmax(wx, wy)) fail4("window not square", body, r);
    if (dt > 4.0) fail4("over the time budget", body, r);
}

static void est(const char* body, double r[4]) { est_head("ComplexPlot", body, "z", r); }

/* The window contains every point {x, y} of pts[0 .. n). */
static void expect_contains(const char* body, const double (*pts)[2], int n) {
    double r[4];
    est(body, r);
    for (int i = 0; i < n; i++)
        if (!(r[0] <= pts[i][0] && pts[i][0] <= r[1] && r[2] <= pts[i][1] && pts[i][1] <= r[3])) {
            fprintf(stderr, "FAIL: window for %s misses the point %g + %g I\n", body, pts[i][0], pts[i][1]);
            fail4("missing feature", body, r);
        }
}

/* The window lies inside [-B, B]^2 about the point c. */
static void expect_within(const char* body, double cx, double cy, double B) {
    double r[4];
    est(body, r);
    if (!(r[0] >= cx - B && r[1] <= cx + B && r[2] >= cy - B && r[3] <= cy + B)) {
        fprintf(stderr, "FAIL: window for %s is not within %g about %g + %g I\n", body, B, cx, cy);
        fail4("window too wide", body, r);
    }
}

static void expect_window(const char* body, double x0, double x1, double y0, double y1, double tol) {
    double r[4];
    est(body, r);
    if (fabs(r[0] - x0) > tol || fabs(r[1] - x1) > tol || fabs(r[2] - y0) > tol || fabs(r[3] - y1) > tol) {
        fprintf(stderr, "FAIL: window for %s, expected {%g, %g} x {%g, %g}\n", body, x0, x1, y0, y1);
        fail4("wrong window", body, r);
    }
}

/* ---- the estimator ---- */

void test_zeros_and_poles(void) {
    static const double pm1[][2] = { { -1, 0 }, { 1, 0 } };
    static const double pmi[][2] = { { 0, -1 }, { 0, 1 } };
    static const double four[][2] = { { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } };
    static const double cube[][2] = { { 1, 0 }, { -0.5, 0.8660254 }, { -0.5, -0.8660254 } };
    expect_contains("z^2 - 1", pm1, 2);
    expect_within("z^2 - 1", 0, 0, 3);
    expect_contains("z^2 + 1", pmi, 2);
    expect_contains("1/(z^2 + 1)", pmi, 2);
    expect_within("1/(z^2 + 1)", 0, 0, 3);
    expect_contains("(z^2 + 1)/(z^2 - 1)", four, 4);
    expect_contains("z^3 - 1", cube, 3);
    expect_within("z^3 - 1", 0, 0, 3);
    /* the features' enclosing circle widened by half their spacing: the
     * roots of unity are centred on the origin */
    expect_window("z^2 - 1", -2, 2, -2, 2, 1e-9);
    static const double quint[][2] = { { -1.1673, 0 }, { 0.7648, 0.3524 }, { -0.1812, 1.0840 } };
    expect_contains("z^5 - z + 1", quint, 3);
    static const double dbl[][2] = { { 1, 0 }, { -1, 0 } };
    expect_contains("(z - 1)/(z + 1)^2", dbl, 2);
    /* features far from the origin: the window goes to them */
    static const double far[][2] = { { 100, 0 }, { 0, 0 } };
    expect_contains("z (z - 100)", far, 2);
}

void test_lone_feature_scale(void) {
    /* a lone zero or pole: the radius where |f| leaves [1/2, 2] */
    expect_window("z", -2, 2, -2, 2, 1e-9);
    expect_window("1/z", -2, 2, -2, 2, 1e-9);
    expect_window("z^2", -1.5, 1.5, -1.5, 1.5, 1e-9);
    expect_window("Sqrt[z]", -4, 4, -4, 4, 1e-9);
    expect_window("5 z", -0.4, 0.4, -0.4, 0.4, 1e-9);
    /* about the feature, wherever it is */
    expect_window("(z - 3 - 2 I)^2", 1.5, 4.5, 0.5, 3.5, 1e-9);
    /* no feature at all: twice the radius where f leaves the band */
    double r[4];
    est("Exp[z^2]", r);
    if (!(r[1] >= 1.5 && r[1] <= 3)) fail4("Exp[z^2] shows its four sectors", "Exp[z^2]", r);
}

void test_periodic(void) {
    /* two periods along the period's direction, exactly */
    expect_window("Sin[z]", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    expect_window("Cos[z]", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    expect_window("Tan[z]", -M_PI, M_PI, -M_PI, M_PI, 1e-12);
    expect_window("Exp[z]", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    expect_window("Exp[z] + 1", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    expect_window("Sin[z]^2", -M_PI, M_PI, -M_PI, M_PI, 1e-12);
    expect_window("Tan[2 z]", -M_PI / 2, M_PI / 2, -M_PI / 2, M_PI / 2, 1e-12);
    expect_window("Log[Sin[z]]", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    /* the poles Log[2] + 2 Pi k I lie well inside the strip: centred on 0 */
    expect_window("1/(Exp[z] - 2)", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    /* an oblique period Pi (1 - I): both axes span it twice */
    static const double obl[][2] = { { -M_PI, -M_PI }, { M_PI, M_PI } };
    expect_contains("Sin[(1 + I) z]", obl, 2);
}

void test_branch_points_and_cuts(void) {
    static const double o[][2] = { { 0, 0 }, { -1, 0 } };     /* the point and some of its cut */
    expect_contains("Sqrt[z]", o, 2);
    static const double lg[][2] = { { 0, 0 }, { 1, 0 }, { -0.4, 0 } };
    expect_contains("Log[z]", lg, 3);
    static const double s21[][2] = { { -1, 0 }, { 1, 0 } };
    expect_contains("Sqrt[z^2 - 1]", s21, 2);
    static const double at[][2] = { { 0, -1 }, { 0, 1 } };
    expect_contains("ArcTan[z]", at, 2);
    expect_within("ArcTan[z]", 0, 0, 3);
    static const double as[][2] = { { -1, 0 }, { 1, 0 } };
    expect_contains("ArcSin[z]", as, 2);
    static const double two[][2] = { { 0, 0 }, { 1, 0 } };
    expect_contains("Sqrt[z] + Sqrt[z - 1]", two, 2);
    static const double sh[][2] = { { 0, 1 } };
    expect_contains("Sqrt[z - I]", sh, 1);
    static const double l5[][2] = { { -5, 0 } };
    expect_contains("Log[z + 5]", l5, 1);
}

void test_essential_singularities(void) {
    static const double o[][2] = { { 0, 0 } };
    expect_contains("Exp[1/z]", o, 1);
    expect_within("Exp[1/z]", 0, 0, 3);
    /* the zeros 1/(Pi k) crowd 0: the window shows them */
    expect_contains("Sin[1/z]", o, 1);
    expect_within("Sin[1/z]", 0, 0, 1);
    expect_within("Tan[1/z]", 0, 0, 1.5);
    static const double two[][2] = { { 2, 0 } };
    expect_contains("Exp[1/(z - 2)]", two, 1);
}

void test_infinite_sets_without_period(void) {
    /* Gamma: the poles 0, -1, ..., -4 */
    static const double g[][2] = { { 0, 0 }, { -4, 0 } };
    expect_contains("Gamma[z]", g, 2);
    expect_within("Gamma[z]", -2, 0, 4);
    /* Sin[z]/z: the zeros Pi k, k != 0, symmetric */
    double r[4];
    est("Sin[z]/z", r);
    if (!(r[0] <= -3 * M_PI && r[1] >= 3 * M_PI && fabs(r[0] + r[1]) < 1e-9)) fail4("Sin[z]/z zeros", "Sin[z]/z", r);
}

/* ---- growth: the window keeps |f| displayable (§19.4) ---- */

/* The largest log10 |f| on a 41 x 41 grid over the window r of body f. */
static double max_log_modulus(const char* f, const double r[4]) {
    char buf[1400];
    snprintf(buf, sizeof buf,
             "N[Max[Select[Flatten[Quiet[Table[Log10[Abs[N[(%s) /. z -> x + I y]]], "
             "{x, %.17g, %.17g, %.17g}, {y, %.17g, %.17g, %.17g}]]], NumericQ]]]",
             f, r[0], r[1], (r[1] - r[0]) / 40, r[2], r[3], (r[3] - r[2]) / 40);
    return eval_real(buf);
}

/* The window of f keeps |f| within `decades` of 1 (the features' level of
 * these bodies is ~1; the bound is 3 decades, plus the outward rounding and
 * the corners, which the transects across the features do not read). */
static void expect_displayable(const char* f, double decades, double r[4]) {
    est(f, r);
    double m = max_log_modulus(f, r);
    if (!(m <= decades)) {
        fprintf(stderr, "FAIL: max log10|f| = %g over the window of %s (bound %g)\n", m, f, decades);
        fail4("undisplayable growth", f, r);
    }
}

static void expect_cost(const char* f, size_t max_evals, size_t max_interp, size_t max_wasted) {
    size_t ev = 0, in = 0, wa = 0;
    double r[4];
    est(f, r);
    plot_estimate_complex_cost(&ev, &in, &wa);
    if (ev == 0 || ev > max_evals || in > max_interp || wa > max_wasted) {
        fprintf(stderr, "FAIL: estimate of %s cost %zu values (%zu interpreted, %zu wasted); bounds %zu, %zu, %zu\n",
                f, ev, in, wa, max_evals, max_interp, max_wasted);
        abort();
    }
}

void test_growth_displayable(void) {
    double r[4];
    /* MathieuC grows double-exponentially in Im z (10^5201 at 10 + 10 I):
     * the window was +-10 +-10 I, a black speck of structure on white; it is
     * now the square where |f| stays within 1000-fold across the features,
     * with the real zeros +-1.207 inside */
    expect_displayable("MathieuC[3, 1, z]", 4.0, r);
    static const double mc[][2] = { { -1.20718, 0 }, { 1.20718, 0 } };
    expect_contains("MathieuC[3, 1, z]", mc, 2);
    if (!(r[1] - r[0] >= 3)) fail4("MathieuC window too small", "MathieuC[3, 1, z]", r);
    /* the features nearest the centre always stay and the square is never
     * far below their spacing: with a machine kernel accurate throughout the
     * growth (v0.7742) MathieuC's calm imaginary axis (|f| <= 1.13, 10^3 a
     * little off it) let the sides toward +-Re z be cut at +-0.07 --
     * {-0.2 - 0.02 I, 0.2 + 0.38 I}, MathieuS {-0.03 + 0.29 I, 0.03 + 0.35 I} */
    expect_displayable("MathieuS[2, 1, z]", 4.0, r);
    static const double ms[][2] = { { -1.92066, 0 }, { 0, 0 }, { 1.92066, 0 } };
    expect_contains("MathieuS[2, 1, z]", ms, 3);
    if (!(r[1] - r[0] >= 3)) fail4("MathieuS window too small", "MathieuS[2, 1, z]", r);
    /* AiryBi grows in the sectors |Arg z| < Pi/3, along neither axis: the
     * square's boundary reads it */
    expect_displayable("AiryBi[z]", 5.0, r);
    static const double ab[][2] = { { -1.17371, 0 }, { -3.27109, 0 } };
    expect_contains("AiryBi[z]", ab, 2);
    /* Exp[Exp[z]]: 10^232 at 2 Pi; the two periods along the imaginary axis
     * stay (exactly), the square moves left, away from the growth */
    expect_displayable("Exp[Exp[z]]", 4.0, r);
    if (fabs(r[2] + 2 * M_PI) > 1e-12 || fabs(r[3] - 2 * M_PI) > 1e-12) fail4("Exp[Exp[z]] keeps two periods", "Exp[Exp[z]]", r);
    if (!(r[0] < -M_PI && r[1] > 1 && r[1] < 3)) fail4("Exp[Exp[z]] moved off its growth", "Exp[Exp[z]]", r);
    /* Exp[z^2] (no feature: its four sectors) is displayable as it was */
    expect_displayable("Exp[z^2]", 2.0, r);
    /* the zeros of BesselJ[0, z] to +-5.5, |f| 10^6 at the old corners */
    expect_displayable("BesselJ[0, z]", 4.0, r);
    static const double bj[][2] = { { -5.5201, 0 }, { -2.4048, 0 }, { 2.4048, 0 }, { 5.5201, 0 } };
    expect_contains("BesselJ[0, z]", bj, 4);
    /* growth under the bound keeps its window: the periodic ones, a power */
    expect_window("Sin[z]", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    expect_window("Exp[z]", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    expect_window("Cosh[z]", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    expect_window("z^5 - 1", -1.6, 1.6, -1.6, 1.6, 1e-9);
    expect_window("Gamma[z]", -4.6, 0.6, -2.6, 2.6, 1e-9);
}

void test_estimator_cost(void) {
    /* MathieuC: where its value leaves the machine range the interpreter
     * used to compute it at arbitrary precision and throw it away; the
     * estimate ran out of budget before confirming a feature (the window
     * checks in test_growth_displayable catch that).  The counts hold with a
     * machine kernel that declines in the growth and with one that does not
     * (v0.7742): ~10 000 / ~25 000 values, 1 300 .. 1 700 interpreted. */
    expect_cost("MathieuC[3, 1, z]", 45000, 4000, 1500);
    expect_cost("MathieuS[2, 1, z]", 45000, 4000, 1500);
    /* typical bodies: compiled values only, a few thousand of them */
    expect_cost("Sin[z]", 20000, 0, 0);
    expect_cost("z^5 - 1", 20000, 0, 0);
    expect_cost("BesselJ[0, z]", 20000, 0, 0);
    /* the interpreter's Zeta (~0.5 ms a value) gets coarse grids: ~1000
     * values, not ~4700 */
    expect_cost("Zeta[z]", 2500, 2500, 50);
}

/* ---- the routines ---- */

static void expect_eval(const char* in, const char* out) { assert_eval_eq(in, out, 0); }

void test_routine_zeros_poles(void) {
    expect_eval("ComplexPlot`EstimatePlotRange`Zeros[z^2 - 1, z]", "{{-1.0, 1}, {1.0, 1}}");
    expect_eval("ComplexPlot`EstimatePlotRange`Zeros[(z^2 + 1)^3 (z - 2), z]",
                "{{0.0 - 1.0*I, 3}, {0.0 + 1.0*I, 3}, {2.0, 1}}");
    expect_eval("ComplexPlot`EstimatePlotRange`Poles[(z - 1)/(z + 1)^2, z]", "{{-1.0, 2}}");
    expect_eval("ComplexPlot`EstimatePlotRange`Poles[z^2 + 1, z]", "{}");
    /* a period of the set, representatives within two periods */
    expect_eval("Chop[ComplexPlot`EstimatePlotRange`Zeros[Sin[z], z][\"Period\"] - N[Pi]]", "0");
    expect_eval("Length[ComplexPlot`EstimatePlotRange`Zeros[Sin[z], z][\"Points\"]]", "5");
    expect_eval("Chop[ComplexPlot`EstimatePlotRange`Poles[Tan[z], z][\"Period\"] - N[Pi]]", "0");
    expect_eval("Chop[ComplexPlot`EstimatePlotRange`Zeros[Exp[z] + 1, z][\"Period\"] - N[2 Pi I]]", "0");
    /* accumulation */
    expect_eval("ComplexPlot`EstimatePlotRange`Zeros[Sin[1/z], z][\"AccumulatesAt\"]", "0.0");
    /* infinitely many, no period: Gamma; Tan[z] + 1/z^3 (the pole 0 of order 3 breaks it) */
    expect_eval("ComplexPlot`EstimatePlotRange`Poles[Gamma[z], z]",
                "<|\"Points\" -> {{-4.0, 1}, {-3.0, 1}, {-2.0, 1}, {-1.0, 1}, {0.0, 1}}, \"Infinite\" -> True|>");
    expect_eval("KeyExistsQ[ComplexPlot`EstimatePlotRange`Poles[Tan[z] + 1/z^3, z], \"Period\"]", "False");
    expect_eval("MemberQ[ComplexPlot`EstimatePlotRange`Poles[Tan[z] + 1/z^3, z][\"Points\"], {0.0, 3}]", "True");
    /* zeros found by the grid where Solve gives only one branch (E^z == z) */
    expect_eval("Length[ComplexPlot`EstimatePlotRange`Zeros[Exp[z] - z, z]] >= 3", "True");
    /* a list gives a list */
    expect_eval("ComplexPlot`EstimatePlotRange`Zeros[{z - 1, z^2}, z]", "{{{1.0, 1}}, {{0.0, 2}}}");
}

void test_routine_branch_points(void) {
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[Sqrt[z^2 - 1], z]", "{-1.0, 1.0}");
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[ArcTan[z], z]", "{0.0 - 1.0*I, 0.0 + 1.0*I}");
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[Sqrt[z (z - 1) (z - I)], z]", "{0.0, 0.0 + 1.0*I, 1.0}");
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[Log[1/z] + Sqrt[1/(z - 2)], z]", "{0.0, 2.0}");
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[z^(1/3), z]", "{0.0}");
    /* cut through 0 without branching there (order 2 times 1/2); Log[z^2] does branch */
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[Sqrt[z^2], z]", "{}");
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[Log[z^2], z]", "{0.0}");
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[z^2 + 1, z]", "{}");
    /* infinitely many: the zeros of Sin under a Log */
    expect_eval("ComplexPlot`EstimatePlotRange`BranchPoints[Log[Sin[z]], z][\"Infinite\"]", "True");
}

void test_routine_branch_cuts(void) {
    expect_eval("ComplexPlot`EstimatePlotRange`BranchCuts[Sqrt[z], z][[1, \"Cut\"]]", "Im[z] == 0 && Re[z] < 0");
    /* the traced line lies on the negative real axis */
    expect_eval("With[{p = ComplexPlot`EstimatePlotRange`BranchCuts[Sqrt[z], z][[1, \"Lines\", 1, 1]]}, "
                "{Max[Abs[p[[All, 2]]]], Max[p[[All, 1]]] <= 0, Min[p[[All, 1]]] < -3}]",
                "{0.0, True, True}");
    expect_eval("ComplexPlot`EstimatePlotRange`BranchCuts[ArcTan[z], z][[1, \"Cut\"]]", "Re[z] == 0 && Abs[Im[z]] >= 1");
    /* ArcTan's cuts leave +-I along the imaginary axis */
    expect_eval("With[{l = ComplexPlot`EstimatePlotRange`BranchCuts[ArcTan[z], z][[1, \"Lines\"]]}, "
                "{Length[l], Max[Abs[Flatten[l[[All, 1, All, 1]]]]], Min[Abs[Flatten[l[[All, 1, All, 2]]]]] >= 0.99}]",
                "{2, 0.0, True}");
    /* one entry per multivalued occurrence */
    expect_eval("Length[ComplexPlot`EstimatePlotRange`BranchCuts[Log[z] + ArcSin[z], z]]", "2");
    expect_eval("ComplexPlot`EstimatePlotRange`BranchCuts[z^2, z]", "{}");
}

void test_routine_essential_and_period(void) {
    expect_eval("ComplexPlot`EstimatePlotRange`EssentialSingularities[Exp[1/z], z]", "{0.0}");
    expect_eval("ComplexPlot`EstimatePlotRange`EssentialSingularities[Sin[1/(z - 2)] + Exp[1/(z + 1)], z]", "{-1.0, 2.0}");
    expect_eval("ComplexPlot`EstimatePlotRange`EssentialSingularities[Tan[1/z], z]", "{0.0}");
    expect_eval("ComplexPlot`EstimatePlotRange`EssentialSingularities[1/z^3, z]", "{}");
    expect_eval("ComplexPlot`EstimatePlotRange`EssentialSingularities[z^2, z]", "{}");
    expect_eval("Chop[ComplexPlot`EstimatePlotRange`Period[{Sin[z]^2, Exp[2 z], Sin[(1 + I) z], Tan[z/3]}, z] "
                "- N[{Pi, Pi I, Pi - Pi I, 3 Pi}]]", "{0, 0, 0, 0}");
    expect_eval("ComplexPlot`EstimatePlotRange`Period[{Sin[z] + Exp[z], Cos[Sqrt[2] z] + Cos[z], z^2, 3}, z]",
                "{None, None, None, None}");
}

/* ---- forms, the plotters, safeguards ---- */

void test_api_forms(void) {
    expect_eval("ComplexPlot`EstimatePlotRange[w^2 - 1] == ComplexPlot`EstimatePlotRange[w^2 - 1, w]", "True");
    expect_eval("ComplexPlot3D`EstimatePlotRange[Sin[z], z] == ComplexPlot`EstimatePlotRange[Sin[z], z]", "True");
    double r[4];
    est_head("ComplexPlot3D", "Exp[1/z]", NULL, r);
    /* a list: the hull, made square */
    est("{z^2 - 1, 1/(z - 5)}", r);
    if (!(r[0] <= -1 && r[1] >= 5)) fail4("list hull", "{z^2 - 1, 1/(z - 5)}", r);
    /* the variable keeps its value; the body is read with it unbound */
    expect_eval("z = 5; {ComplexPlot`EstimatePlotRange[z^2 - 1, z], z}", "{{-2.0 - 2.0*I, 2.0 + 2.0*I}, 5}");
    expect_eval("Clear[z]; Null", "Null");
    expect_eval("g1 = Sin[w]; Re[ComplexPlot`EstimatePlotRange[g1, w][[2]]] == N[2 Pi]", "True");
    /* bad calls stay unevaluated, with a message */
    expect_eval("Quiet[ComplexPlot`EstimatePlotRange[a z + b]]", "ComplexPlot`EstimatePlotRange[a z + b]");
    expect_eval("Quiet[ComplexPlot`EstimatePlotRange[z^2, 3]]", "ComplexPlot`EstimatePlotRange[z^2, 3]");
    expect_eval("Head[Check[ComplexPlot`EstimatePlotRange[a z + b], $Failed]]", "Symbol");
    expect_eval("Attributes[ComplexPlot`EstimatePlotRange]", "{HoldAll, Protected}");
    expect_eval("Attributes[ComplexPlot3D`EstimatePlotRange]", "{HoldAll, Protected}");
    expect_eval("Attributes[ComplexPlot`EstimatePlotRange`BranchCuts]", "{HoldAll, Protected}");
}

void test_plotters_without_iterator(void) {
    expect_eval("Head[ComplexPlot[z^2, PlotPoints -> 8]]", "Graphics");
    expect_eval("Options[ComplexPlot[z^2, PlotPoints -> 8], PlotRange]", "{PlotRange -> {{-1.5, 1.5}, {-1.5, 1.5}}}");
    expect_eval("Options[ComplexPlot[w^2 - 1, w, PlotPoints -> 8], PlotRange]", "{PlotRange -> {{-2.0, 2.0}, {-2.0, 2.0}}}");
    expect_eval("Options[ComplexPlot[z, {PlotPoints -> 8}], PlotRange]", "{PlotRange -> {{-2.0, 2.0}, {-2.0, 2.0}}}");
    expect_eval("Head[ComplexPlot3D[Sin[z], PlotPoints -> 6]]", "Graphics3D");
    expect_eval("Head[ComplexPlot3D[{z, 1/z}, PlotPoints -> 6]]", "Graphics3D");
    /* explicit iterators are untouched */
    expect_eval("Options[ComplexPlot[z^2, {z, -1 - I, 3 + 2 I}, PlotPoints -> 8], PlotRange]",
                "{PlotRange -> {{-1.0, 3.0}, {-1.0, 2.0}}}");
    /* no unique free variable: ComplexPlot::novar, unevaluated */
    expect_eval("Quiet[ComplexPlot[a z + b]]", "ComplexPlot[a z + b]");
    expect_eval("Quiet[ComplexPlot3D[a z + b, PlotPoints -> 4]]", "ComplexPlot3D[a z + b, PlotPoints -> 4]");
    expect_eval("Head[Check[ComplexPlot[a z + b], $Failed]]", "Symbol");
}

void test_safeguards(void) {
    double r[4];
    /* constant, undefined everywhere: the fallback */
    expect_window("5", -10, 10, -10, 10, 0);
    expect_window("Indeterminate + z", -10, 10, -10, 10, 0);
    expect_window("If[Abs[z] < 10^-3, z, Indeterminate]", -10, 10, -10, 10, 0);
    /* huge and tiny scales stay finite, square and non-degenerate */
    est("10^20 z", r);
    est("10^-20 z", r);
    est("z - 10^20", r);
    est("Exp[10^6 z]", r);
    if (!(r[1] - r[0] > 1e-9)) fail4("a tiny period keeps a window", "Exp[10^6 z]", r);
    static const double big[][2] = { { 1e8, 0 } };
    expect_contains("z - 10^8", big, 1);
    est("Exp[Exp[z]]", r);
    est("Sin[z^2] + Gamma[1/z]", r);
    /* every probe is quiet */
    expect_eval("Head[Check[ComplexPlot`EstimatePlotRange[Gamma[z] + Log[z], z], $Failed]]", "List");
    expect_eval("Head[Check[ComplexPlot`EstimatePlotRange[Sqrt[z^2 - 1] + Exp[1/z], z], $Failed]]", "List");
    expect_eval("Head[Check[ComplexPlot`EstimatePlotRange`BranchCuts[Log[z] + ArcCos[z], z], $Failed]]", "List");
}

void test_generality(void) {
    /* shifted, scaled and rotated variants see the same features */
    static const double sh[][2] = { { 1 + M_PI, 0 }, { 1, 0 } };
    expect_contains("Sin[z - 1]", sh, 2);
    static const double rot[][2] = { { 0, 1 }, { 0, -1 } };
    expect_contains("I (z - I) (z + I)", rot, 2);
    static const double tri[][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 } };
    expect_contains("1/((z - 1) (z + 1) (z - I))", tri, 3);
    static const double ach[][2] = { { 1, 0 }, { -1, 0 } };
    expect_contains("ArcCosh[z]", ach, 2);
    static const double pl[][2] = { { -0.36787944, 0 } };
    expect_contains("ProductLog[z]", pl, 1);
    expect_window("Cosh[z]", -2 * M_PI, 2 * M_PI, -2 * M_PI, 2 * M_PI, 1e-12);
    expect_window("Tanh[z]", -M_PI, M_PI, -M_PI, M_PI, 1e-12);
    expect_window("2^z", -2 * M_PI / log(2.0), 2 * M_PI / log(2.0), -2 * M_PI / log(2.0), 2 * M_PI / log(2.0), 1e-9);
}

/* ComplexPlot3D's vertical range, box and legend (the plot of |f| over an
 * explicit rectangle).  The range is Plot3D's automatic one
 * (plot3d_height_band): the whole extent of a smooth surface, however steep,
 * and a band trimmed only at a spike that runs away; past a trimmed band the
 * surface is held just above the box (the renderer clips it there), never
 * flattened into a plateau inside it. */

/* g = ComplexPlot3D[f, {z, lo, hi}, opts] is evaluated into the session
 * symbol cp3g; the readers below query it. */
static void cp3_plot(const char* f, const char* lo, const char* hi, const char* opts) {
    char buf[1024];
    snprintf(buf, sizeof buf, "cp3g = ComplexPlot3D[%s, {z, %s, %s}%s%s]; Head[cp3g]",
             f, lo, hi, opts[0] ? ", " : "", opts);
    assert_eval_eq(buf, "Graphics3D", 0);
}
static double cp3_zmax(void) { return eval_real("N[(PlotRange /. Options[cp3g, PlotRange])[[3, 2]]]"); }
static double cp3_zmin(void) { return eval_real("N[(PlotRange /. Options[cp3g, PlotRange])[[3, 1]]]"); }
static double cp3_polymax(void) { return eval_real("N[Max[Cases[cp3g, Polygon[p_] :> p[[All, 3]], Infinity]]]"); }
/* The largest |f| on a 41 x 41 grid of the rectangle (the plot's own grid
 * includes these corners and edges). */
static double cp3_truemax(const char* f, const char* lo, const char* hi) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Module[{a = N[%s], b = N[%s]}, N[Max[Select[Flatten[Quiet[Table[Abs[N[(%s) /. z -> Re[a] + i (Re[b] - Re[a])/40 "
             "+ I (Im[a] + j (Im[b] - Im[a])/40)]], {i, 0, 40}, {j, 0, 40}]]], NumericQ]]]]",
             lo, hi, f);
    return eval_real(buf);
}

static void cp3_fail(const char* what, const char* f, double a, double b) {
    fprintf(stderr, "FAIL: ComplexPlot3D %s for %s: %.17g vs %.17g\n", what, f, a, b);
    abort();
}

/* A smooth surface: the range covers its whole extent and no polygon stands
 * above it (no percentile clamp, no plateau). */
static void cp3_smooth(const char* f, const char* lo, const char* hi) {
    cp3_plot(f, lo, hi, "PlotPoints -> 60");
    double zmax = cp3_zmax(), pmax = cp3_polymax(), tmax = cp3_truemax(f, lo, hi);
    if (!(pmax <= zmax * (1 + 1e-12))) cp3_fail("polygon above the range", f, pmax, zmax);
    if (!(zmax >= 0.95 * tmax)) cp3_fail("range short of the true max", f, zmax, tmax);
    if (!(zmax <= 1.05 * tmax)) cp3_fail("range far past the true max", f, zmax, tmax);
}

/* A surface with singular points: a finite band well below the spike, the
 * finite surface visible (most cells below the top), and the spike held
 * just above the band rather than flattened at or below its top. */
static void cp3_spiky(const char* f, const char* lo, const char* hi, double zcap) {
    cp3_plot(f, lo, hi, "PlotPoints -> 60");
    double zmax = cp3_zmax(), pmax = cp3_polymax(), zmin = cp3_zmin();
    if (!isfinite(zmax) || !(zmax > zmin) || !(zmax < zcap)) cp3_fail("pole not clipped", f, zmax, zcap);
    if (!(pmax > zmax)) cp3_fail("spike flattened into the box", f, pmax, zmax);
    if (!(pmax <= zmax + 0.051 * (zmax - zmin) + 1e-12)) cp3_fail("spike not held at the box", f, pmax, zmax);
    double frac = eval_real("With[{t = (PlotRange /. Options[cp3g, PlotRange])[[3, 2]]}, "
                            "N[Count[Cases[cp3g, Polygon[p_] :> Max[p[[All, 3]]], Infinity], h_ /; h <= t] / "
                            "Length[Cases[cp3g, _Polygon, Infinity]]]]");
    if (!(frac > 0.5)) cp3_fail("finite surface not visible", f, frac, 0.5);
}

void test_complexplot3d_vertical_range(void) {
    /* smooth growth keeps its full extent: MathieuC reaches ~418 at the
     * corners (the 95th-percentile clamp cut it at 95.65, in plateaus) */
    cp3_smooth("MathieuC[3, 1, z]", "-2 - 2 I", "2 + 2 I");
    cp3_smooth("Sin[z]", "-2 - 2 I", "2 + 2 I");
    cp3_smooth("Exp[z]", "-2 - 2 I", "2 + 2 I");
    cp3_smooth("z^2", "-2 - 2 I", "2 + 2 I");
    cp3_smooth("Exp[z^2]", "-2 - 2 I", "2 + 2 I");
    /* poles and an essential singularity are clipped, the rest is shown */
    cp3_spiky("1/z", "-2 - 2 I", "2 + 2 I", 10);
    cp3_spiky("1/(z^2 + 1)", "-2 - 2 I", "2 + 2 I", 10);
    cp3_spiky("Tan[z]", "-2 - 2 I", "2 + 2 I", 10);
    cp3_spiky("Gamma[z]", "-4 - 4 I", "4 + 4 I", 20);
    cp3_spiky("Exp[1/z]", "-1 - I", "1 + I", 100);
    /* a constant: a box around the level */
    cp3_plot("3", "-2 - 2 I", "2 + 2 I", "PlotPoints -> 10");
    if (!(cp3_zmin() < 3 && cp3_zmax() > 3)) cp3_fail("constant outside its box", "3", cp3_zmin(), cp3_zmax());
    /* an explicit PlotRange is the user's: true heights (audit ComplexPlot3D#1) */
    cp3_plot("1/z", "-2 - 2 I", "2 + 2 I", "PlotPoints -> 20, PlotRange -> All");
    expect_eval("PlotRange /. Options[cp3g, PlotRange]", "All");
    if (fabs(cp3_polymax() - 5.0) > 1e-9) cp3_fail("PlotRange -> All heights", "1/z", cp3_polymax(), 5.0);
    cp3_plot("1/z", "-2 - 2 I", "2 + 2 I", "PlotPoints -> 20, PlotRange -> {0, 2}");
    expect_eval("PlotRange /. Options[cp3g, PlotRange]", "{0, 2}");
    /* PlotRange -> Automatic is the default */
    expect_eval("ComplexPlot3D[1/z, {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 20, PlotRange -> Automatic] === "
                "ComplexPlot3D[1/z, {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 20]", "True");
}

void test_complexplot3d_zeta_range(void) {
    /* the pole of Zeta at 1 (interpreted, so a coarse grid) */
    cp3_spiky("Zeta[z]", "-1 - 2 I", "3 + 2 I", 20);
}

void test_complexplot3d_box_and_legend(void) {
    /* BoxRatios 1:1:0.4 as Plot3D, unless given */
    expect_eval("BoxRatios /. Options[ComplexPlot3D[MathieuC[3, 1, z], {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 4], BoxRatios]",
                "{1.0, 1.0, 0.4}");
    expect_eval("BoxRatios /. Options[ComplexPlot3D[z, {z, -1 - I, 1 + I}, PlotPoints -> 4, BoxRatios -> {1, 1, 1}], BoxRatios]",
                "{1, 1, 1}");
    expect_eval("Length[Cases[ComplexPlot3D[z, {z, -1 - I, 1 + I}, PlotPoints -> 4, BoxRatios -> Automatic], HoldPattern[BoxRatios -> _], Infinity]]",
                "1");
    /* AspectRatio shapes the image, not the box: both are kept */
    expect_eval("Options[ComplexPlot3D[z, {z, -1 - I, 1 + I}, PlotPoints -> 4, AspectRatio -> 1], {AspectRatio, BoxRatios}]",
                "{AspectRatio -> 1, BoxRatios -> {1.0, 1.0, 0.4}}");
    /* PlotLegends -> Automatic: the phase bar, in the surface's own ramp */
    expect_eval("Cases[ComplexPlot3D[MathieuC[3, 1, z], {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 4, PlotLegends -> Automatic], "
                "$StreamColorBar[a_, b_, c_] :> {a == -Pi, b == Pi, c}, Infinity]",
                "{{True, True, \"Cyclic\"}}");
    expect_eval("Cases[ComplexPlot3D[z, {z, -1 - I, 1 + I}, PlotPoints -> 4], _$StreamColorBar, Infinity]", "{}");
    expect_eval("Cases[ComplexPlot3D[z, {z, -1 - I, 1 + I}, PlotPoints -> 4, PlotLegends -> Automatic, ColorFunction -> \"Rainbow\"], "
                "$StreamColorBar[a_, b_, c_] :> {a == -Pi, b == Pi, c}, Infinity]",
                "{{True, True, \"Rainbow\"}}");
    /* the default surface colour is that ramp at the phase (it was the
     * thermal ramp, which the "Cyclic" bar did not describe): at |f| = 1
     * ComplexPlot's lightness leaves the hue unchanged, so the two agree */
    expect_eval("Union[Cases[ComplexPlot3D[#, {z, -1 - I, 1 + I}, PlotPoints -> 2], _RGBColor, Infinity]] === "
                "Union[Cases[ComplexPlot[#, {z, -1 - I, 1 + I}, PlotPoints -> 2], _RGBColor, Infinity]] & /@ {1, -1, I}",
                "{True, True, True}");
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_zeros_and_poles);
    TEST(test_lone_feature_scale);
    TEST(test_periodic);
    TEST(test_branch_points_and_cuts);
    TEST(test_essential_singularities);
    TEST(test_infinite_sets_without_period);
    TEST(test_growth_displayable);
    TEST(test_estimator_cost);
    TEST(test_routine_zeros_poles);
    TEST(test_routine_branch_points);
    TEST(test_routine_branch_cuts);
    TEST(test_routine_essential_and_period);
    TEST(test_api_forms);
    TEST(test_plotters_without_iterator);
    TEST(test_safeguards);
    TEST(test_generality);
    TEST(test_complexplot3d_vertical_range);
    TEST(test_complexplot3d_zeta_range);
    TEST(test_complexplot3d_box_and_legend);

    printf("All ComplexPlot range tests passed.\n");
    return 0;
}
