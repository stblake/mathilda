/* Tests for the field-plot range estimators and routines
 * (src/graphics/plotrange_fields.c; design in
 * docs/design/plot_range_estimation.md §18):
 *
 *   DensityPlot`EstimatePlotRange, VectorPlot`EstimatePlotRange,
 *   StreamPlot`EstimatePlotRange, VectorPlot`EstimatePlotRange`Equilibria /
 *   `Singularities / `Nullclines / `LimitCycles / `Separatrices, and the
 *   iterator-less DensityPlot[f] / VectorPlot[{vx, vy}] / StreamPlot[{vx, vy}].
 *
 * Every window is checked against the safeguards (finite, ordered, capped, a
 * minimum width, inside the time budget) and then against the phase-portrait
 * features it must show.  Headless: MATHILDA_NO_GRAPHICS_WINDOW keeps the
 * plotters from opening a window. */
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

static void fail_box(const char* what, const char* call, const double r[4]) {
    fprintf(stderr, "FAIL: %s for %s: window {{%.17g, %.17g}, {%.17g, %.17g}}\n", what, call, r[0], r[1],
            r[2], r[3]);
    abort();
}

static void check_axis(const char* call, const double r[4], int a) {
    double lo = r[2 * a], hi = r[2 * a + 1];
    if (!isfinite(lo) || !isfinite(hi)) fail_box("non-finite bound", call, r);
    if (!(lo < hi)) fail_box("empty or inverted window", call, r);
    if (fabs(lo) > 1e15 || fabs(hi) > 1e15) fail_box("bound beyond 1e15", call, r);
    double c = 0.5 * (lo + hi);
    if (hi - lo < fmax(1e-10, 1e-6 * fabs(c)) * 0.999) fail_box("window below the minimum width", call, r);
}

/* Evaluate a call answering {{xmin, xmax}, {ymin, ymax}}, with the
 * safeguards and the budget checked. */
static void est_call(const char* call, double r[4]) {
    Expr* p = parse_expression(call);
    if (!p) { fprintf(stderr, "FAIL: does not parse: %s\n", call); abort(); }
    double t0 = mth_mono_seconds();
    Expr* e = evaluate(p);
    double dt = mth_mono_seconds() - t0;
    expr_free(p);
    e = test_delist(e);
    bool ok = e->type == EXPR_FUNCTION && e->data.function.arg_count == 2;
    for (int a = 0; ok && a < 2; a++) {
        Expr* ax = e->data.function.args[a];
        ok = ax->type == EXPR_FUNCTION && ax->data.function.arg_count == 2
             && ax->data.function.args[0]->type == EXPR_REAL && ax->data.function.args[1]->type == EXPR_REAL;
        if (ok) {
            r[2 * a] = ax->data.function.args[0]->data.real;
            r[2 * a + 1] = ax->data.function.args[1]->data.real;
        }
    }
    if (!ok) {
        char* s = expr_to_string(e);
        fprintf(stderr, "FAIL: %s returned %s\n", call, s);
        abort();
    }
    expr_free(e);
    check_axis(call, r, 0);
    check_axis(call, r, 1);
    if (dt > 4.0) fail_box("over the time budget", call, r);
}

static void vest(const char* field, double r[4]) {
    char buf[1024];
    snprintf(buf, sizeof buf, "VectorPlot`EstimatePlotRange[%s]", field);
    est_call(buf, r);
}

/* The window of the field holds the box {{x0, x1}, {y0, y1}}. */
static void expect_contains(const char* field, double x0, double x1, double y0, double y1) {
    double r[4];
    vest(field, r);
    if (!(r[0] <= x0 && r[1] >= x1 && r[2] <= y0 && r[3] >= y1)) {
        fprintf(stderr, "FAIL: window for %s does not contain {{%g, %g}, {%g, %g}}\n", field, x0, x1, y0, y1);
        fail_box("missing feature", field, r);
    }
}

/* The window of the field lies within the box. */
static void expect_within(const char* field, double x0, double x1, double y0, double y1) {
    double r[4];
    vest(field, r);
    if (!(r[0] >= x0 && r[1] <= x1 && r[2] >= y0 && r[3] <= y1)) {
        fprintf(stderr, "FAIL: window for %s is not within {{%g, %g}, {%g, %g}}\n", field, x0, x1, y0, y1);
        fail_box("window too wide", field, r);
    }
}

static void expect_window(const char* field, double x0, double x1, double y0, double y1, double tol) {
    double r[4];
    vest(field, r);
    if (fabs(r[0] - x0) > tol || fabs(r[1] - x1) > tol || fabs(r[2] - y0) > tol || fabs(r[3] - y1) > tol) {
        fprintf(stderr, "FAIL: window for %s, expected {{%g, %g}, {%g, %g}}\n", field, x0, x1, y0, y1);
        fail_box("wrong window", field, r);
    }
}

static void expect_true(const char* e) { assert_eval_eq(e, "True", 0); }

#define VR "VectorPlot`EstimatePlotRange`"

/* Helpers in the language: the types of the equilibria in order, a point
 * list compared to 1e-6, a box that contains another. */
static void define_helpers(void) {
    assert_eval_eq("vfTypes[l_List] := #[\"Type\"] & /@ l; "
                   "vfPts[l_List] := #[\"Point\"] & /@ l; "
                   "vfNear[a_List, b_List] := Length[a] == Length[b] && "
                   "(Length[a] == 0 || Max[Abs[N[Flatten[a] - Flatten[b]]]] < 10^-6); "
                   "vfNear[___] := False; "
                   "vfBoxNear[a_, b_, tol_] := Max[Abs[N[Flatten[a] - Flatten[b]]]] < tol; "
                   "vfEnd[a_] := If[KeyExistsQ[a, \"To\"], a[\"To\"], a[\"From\"]]; Null",
                   "Null", 0);
}

/* ---- DensityPlot`EstimatePlotRange: the surface window ---- */

void test_density_estimator(void) {
    static const char* fs[] = { "Sin[x] Cos[y]", "Exp[-(x^2 + y^2)] Sin[3 x]", "x^2 - y^2",
                                "1/(x^2 + y^2 - 1)", "Sqrt[1 - x^2 - y^2]", "x y Exp[-x^2 - y^2]" };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[512], call[256];
        snprintf(buf, sizeof buf, "DensityPlot`EstimatePlotRange[%s, x, y] == Plot3D`EstimatePlotRange[%s, x, y]",
                 fs[i], fs[i]);
        expect_true(buf);
        double r[4];
        snprintf(call, sizeof call, "DensityPlot`EstimatePlotRange[%s]", fs[i]);
        est_call(call, r);
    }
    /* the two free variables in canonical order, and explicit ones */
    expect_true("DensityPlot`EstimatePlotRange[Sin[u] Cos[v]] == DensityPlot`EstimatePlotRange[Sin[u] Cos[v], u, v]");
    expect_true("DensityPlot`EstimatePlotRange[Sin[x] Cos[y]] == N[{{-2 Pi, 2 Pi}, {-2 Pi, 2 Pi}}]");
    /* the domain: Sqrt[1 - x^2 - y^2] exactly on the unit square */
    expect_true("DensityPlot`EstimatePlotRange[Sqrt[1 - x^2 - y^2]] == {{-1., 1.}, {-1., 1.}}");
    /* a list: the hull */
    double r[4];
    est_call("DensityPlot`EstimatePlotRange[{Exp[-x^2 - y^2], Exp[-(x - 6)^2 - y^2]}, x, y]", r);
    if (!(r[0] <= 0 && r[1] >= 6)) fail_box("list hull", "DensityPlot list", r);
    assert_eval_eq("Attributes[DensityPlot`EstimatePlotRange]", "{HoldAll, Protected}", 0);
}

/* ---- VectorPlot`EstimatePlotRange: phase portraits ---- */

void test_linear_fields(void) {
    /* a linear field is self-similar: the lone equilibrium gets +-3 */
    expect_window("{y, -x}", -3, 3, -3, 3, 1e-12);
    expect_window("{x, -y}", -3, 3, -3, 3, 1e-12);
    expect_window("{-x - y, x - y}", -3, 3, -3, 3, 1e-12);
    expect_window("{2 x + y, x + 3 y}", -3, 3, -3, 3, 1e-12);
    /* translated: about the equilibrium */
    expect_window("{x - 5, y - 5}", 2, 8, 2, 8, 1e-12);
    expect_window("{y - 3, -(x + 2)}", -5, 1, 0, 6, 1e-12);
    /* other variable names */
    double r[4];
    est_call("VectorPlot`EstimatePlotRange[{v, -u}]", r);
    if (!(r[0] == -3 && r[1] == 3)) fail_box("variables u, v", "{v, -u}", r);
    est_call("VectorPlot`EstimatePlotRange[{b, -a}, a, b]", r);
    if (!(r[0] == -3 && r[1] == 3)) fail_box("explicit variables", "{b, -a}", r);
}

void test_nonlinear_lone_equilibrium(void) {
    /* the direction field bends at the scale of the cubic term */
    expect_contains("{y, -x - x^3}", -1, 1, -1, 1);
    expect_within("{y, -x - x^3}", -8, 8, -8, 8);
    /* a singular point homogeneous of degree -1: scale-free, +-3 */
    expect_window("{-y, x}/(x^2 + y^2)", -3, 3, -3, 3, 1e-12);
    expect_window("{2 x y, y^2 - x^2}/(x^2 + y^2)^2", -3, 3, -3, 3, 1e-12);
}

void test_limit_cycles_in_window(void) {
    /* van der Pol: the cycle (|x| <= 2.01, |y| <= 2.68) with a margin */
    expect_contains("{y, (1 - x^2) y - x}", -2.1, 2.1, -2.75, 2.75);
    expect_within("{y, (1 - x^2) y - x}", -6, 6, -7, 7);
    /* the same picture scaled by 10 (x = 10 X): ten times the window */
    double a[4], b[4];
    vest("{y, (1 - x^2) y - x}", a);
    vest("{y, (1 - x^2/100) y - x}", b);
    for (int k = 0; k < 4; k++)
        if (fabs(b[k] - 10 * a[k]) > 0.2 * fabs(10 * a[k])) fail_box("scaled van der Pol", "x -> 10 x", b);
    /* the circle r = 1 about an unstable focus */
    expect_contains("{-y + x (1 - x^2 - y^2), x + y (1 - x^2 - y^2)}", -1.05, 1.05, -1.05, 1.05);
    expect_within("{-y + x (1 - x^2 - y^2), x + y (1 - x^2 - y^2)}", -3, 3, -3, 3);
    /* two cycles, r = 1 (stable) and r = 2 (unstable): both shown */
    expect_contains("{-y + x (x^2 + y^2 - 1) (x^2 + y^2 - 4), x + y (x^2 + y^2 - 1) (x^2 + y^2 - 4)}",
                    -2.05, 2.05, -2.05, 2.05);
}

void test_several_equilibria(void) {
    /* Lotka-Volterra: saddle (0, 0), centre (1, 1) with its orbits */
    expect_contains("{x (1 - y), y (x - 1)}", -0.2, 1.6, -0.2, 1.6);
    expect_within("{x (1 - y), y (x - 1)}", -1.5, 3, -1.5, 3);
    /* competing species: (0, 0), (3, 0), (0, 2), the saddle (1, 1) */
    expect_contains("{x (3 - x - 2 y), y (2 - x - y)}", -0.2, 3.2, -0.2, 2.2);
    expect_within("{x (3 - x - 2 y), y (2 - x - y)}", -3, 6, -3, 5);
    /* the Duffing oscillator: both homoclinic loops (|x| <= Sqrt[2]) */
    expect_contains("{y, x - x^3}", -1.45, 1.45, -0.75, 0.75);
    expect_within("{y, x - x^3}", -4, 4, -3, 3);
    /* a node and a saddle off the axes: both */
    expect_contains("{-x + y^2, -2 y + 3 x^2}", -0.1, 0.8, -0.1, 0.9);
    /* far apart equilibria are all shown */
    expect_contains("{x (x - 20), y}", -0.5, 20.5, -1, 1);
}

void test_periodic_fields(void) {
    /* the pendulum: two periods in x, the separatrices (|y| <= 2) */
    double r[4];
    vest("{y, -Sin[x]}", r);
    if (fabs(r[0] + 2 * M_PI) > 1e-12 || fabs(r[1] - 2 * M_PI) > 1e-12) fail_box("pendulum x", "{y, -Sin[x]}", r);
    if (!(r[2] <= -2 && r[3] >= 2 && r[2] >= -5 && r[3] <= 5)) fail_box("pendulum y", "{y, -Sin[x]}", r);
    /* damped: the separatrices spiral into the foci */
    vest("{y, -Sin[x] - y/5}", r);
    if (fabs(r[1] - 2 * M_PI) > 1e-12) fail_box("damped pendulum x", "{y, -Sin[x] - y/5}", r);
    if (!(r[3] >= 1.5 && r[3] <= 5)) fail_box("damped pendulum y", "{y, -Sin[x] - y/5}", r);
    /* periodic in y */
    vest("{-Sin[y], x}", r);
    if (fabs(r[3] - 2 * M_PI) > 1e-12 || !(r[1] >= 2)) fail_box("periodic in y", "{-Sin[y], x}", r);
    /* infinitely many equilibria, not periodic: a finite square holding several */
    vest("{Sin[x y], Cos[x + y]}", r);
    if (!(r[1] >= 2 && r[1] <= 20 && r[3] >= 2 && r[3] <= 20)) fail_box("Sin[x y] lattice", "{Sin[x y], Cos[x + y]}", r);
}

void test_singular_fields(void) {
    /* the singular circle and the equilibrium at the centre */
    expect_contains("{x, y}/(x^2 + y^2 - 1)", -1.1, 1.1, -1.1, 1.1);
    expect_within("{x, y}/(x^2 + y^2 - 1)", -4, 4, -4, 4);
    /* no point feature: the components' surface windows (finite, sane) */
    double r[4];
    vest("{1/(x - 1), y}", r);
    vest("{1, x^2}, x, y", r);
    /* a field through the domain of Sqrt: the left edge is x = 0 */
    vest("{Sqrt[x], y - 1}", r);
    if (r[0] != 0 || !(r[2] < 1 && r[3] > 1)) fail_box("domain of Sqrt", "{Sqrt[x], y - 1}", r);
}

void test_lists_and_stream(void) {
    double r[4], q[4];
    /* a list of fields: the hull */
    vest("{{y, -x}, {x - 4, y}}", r);
    if (!(r[0] <= -3 && r[1] >= 7)) fail_box("list of fields", "{{y, -x}, {x - 4, y}}", r);
    /* StreamPlot's estimator is VectorPlot's */
    static const char* fs[] = { "{y, -x}", "{y, (1 - x^2) y - x}", "{x (1 - y), y (x - 1)}", "{y, -Sin[x]}",
                                "{{y, -x}, {x - 4, y}}" };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[512];
        vest(fs[i], r);
        snprintf(buf, sizeof buf, "StreamPlot`EstimatePlotRange[%s]", fs[i]);
        est_call(buf, q);
        for (int k = 0; k < 4; k++)
            if (r[k] != q[k]) fail_box("StreamPlot differs from VectorPlot", fs[i], q);
    }
    assert_eval_eq("Attributes[VectorPlot`EstimatePlotRange]", "{HoldAll, Protected}", 0);
    assert_eval_eq("Attributes[StreamPlot`EstimatePlotRange]", "{HoldAll, Protected}", 0);
}

/* ---- safeguards ---- */

void test_safeguards(void) {
    double r[4];
    /* no free variable, or one: ::novar, unevaluated */
    assert_eval_eq("Quiet[VectorPlot`EstimatePlotRange[{1, 2}]]", "VectorPlot`EstimatePlotRange[{1, 2}]", 0);
    assert_eval_eq("Quiet[VectorPlot`EstimatePlotRange[{y, 1}]]", "VectorPlot`EstimatePlotRange[{y, 1}]", 0);
    assert_eval_eq("Quiet[DensityPlot`EstimatePlotRange[x^2]]", "DensityPlot`EstimatePlotRange[x^2]", 0);
    assert_eval_eq("Check[VectorPlot`EstimatePlotRange[{1, 2}], novar, VectorPlot`EstimatePlotRange::novar]",
                   "novar", 0);
    /* a constant field with explicit variables: the default */
    est_call("VectorPlot`EstimatePlotRange[{1, 2}, x, y]", r);
    if (!(r[0] == -10 && r[1] == 10 && r[2] == -10 && r[3] == 10)) fail_box("constant field", "{1, 2}", r);
    /* undefined everywhere: the default */
    vest("{Sqrt[-1 - x^2], y}", r);
    if (!(r[0] == -10 && r[1] == 10)) fail_box("undefined everywhere", "{Sqrt[-1 - x^2], y}", r);
    /* huge constants: finite, capped; a far equilibrium is centred */
    vest("{x - 10^20, y}", r);
    vest("{x - 10^6, y}", r);
    if (!(r[0] < 1e6 && r[1] > 1e6)) fail_box("far equilibrium", "{x - 10^6, y}", r);
    vest("{10^12 y, -10^12 x}", r);
    if (!(r[0] == -3 && r[1] == 3)) fail_box("huge coefficients", "{10^12 y, -10^12 x}", r);
    vest("{10^-12 (x - 1), 10^-12 y}", r);
    /* a variable with a value: the body is read with it unbound */
    assert_eval_eq("x = 5; {VectorPlot`EstimatePlotRange[{y, -x}, x, y], x}", "{{{-3.0, 3.0}, {-3.0, 3.0}}, 5}", 0);
    assert_eval_eq("Clear[x]; Null", "Null", 0);
    /* not a field: the routines say so */
    assert_eval_eq("Quiet[" VR "Equilibria[x^2 + y^2]]", VR "Equilibria[x^2 + y^2]", 0);
    assert_eval_eq("Quiet[" VR "Equilibria[{y, -x}, {x, x}]]", VR "Equilibria[{y, -x}, {x, x}]", 0);
    /* nothing leaks out of the probes */
    assert_eval_eq("Head[Check[VectorPlot`EstimatePlotRange[{-y, x}/(x^2 + y^2)], $Failed]]", "List", 0);
    assert_eval_eq("Head[Check[VectorPlot`EstimatePlotRange[{y, -Sin[x] - y/5}], $Failed]]", "List", 0);
    assert_eval_eq("Head[Check[VectorPlot`EstimatePlotRange[{Log[x], 1/y}], $Failed]]", "List", 0);
    assert_eval_eq("Head[Check[" VR "Singularities[{x, y}/(x^2 + y^2)], $Failed]]", "Association", 0);
}

/* ---- routines ---- */

void test_routine_equilibria(void) {
    define_helpers();
    expect_true("vfTypes[" VR "Equilibria[{x, -y}]] == {\"Saddle\"}");
    expect_true(VR "Equilibria[{x, -y}][[1, \"Eigenvalues\"]] == {-1., 1.}");
    expect_true(VR "Equilibria[{x, -y}][[1, \"Index\"]] == -1");
    expect_true("vfTypes[" VR "Equilibria[{-x, -2 y}]] == {\"StableNode\"}");
    expect_true("vfTypes[" VR "Equilibria[{x + y, 2 y}]] == {\"UnstableNode\"}");
    expect_true("vfTypes[" VR "Equilibria[{-x - y, x - y}]] == {\"StableFocus\"}");
    expect_true("vfTypes[" VR "Equilibria[{x - y, x + y}]] == {\"UnstableFocus\"}");
    expect_true("vfTypes[" VR "Equilibria[{y, -x}]] == {\"Center\"}");
    /* degenerate: the index from the winding number ({x^2 - y^2, 2 x y} = z^2) */
    expect_true("vfTypes[" VR "Equilibria[{x^2 - y^2, 2 x y}]] == {\"Degenerate\"}");
    expect_true(VR "Equilibria[{x^2 - y^2, 2 x y}][[1, \"Index\"]] == 2");
    expect_true(VR "Equilibria[{x^2 - y^2, -2 x y}][[1, \"Index\"]] == -2");
    /* a linear centre: a nonlinear centre when the orbits close (Lotka-
     * Volterra), otherwise the weak focus it is */
    expect_true("vfTypes[" VR "Equilibria[{x (1 - y), y (x - 1)}]] == {\"Saddle\", \"Center\"}");
    expect_true("vfPts[" VR "Equilibria[{x (1 - y), y (x - 1)}]] == {{0., 0.}, {1., 1.}}");
    expect_true("vfTypes[" VR "Equilibria[{y, -x - x^2 y}]] == {\"StableFocus\"}");
    expect_true("vfTypes[" VR "Equilibria[{y, -x + x^2 y}]] == {\"UnstableFocus\"}");
    expect_true("vfTypes[" VR "Equilibria[{y, -x - x^3}]] == {\"Center\"}");
    /* several, sorted */
    expect_true("vfTypes[" VR "Equilibria[{x (3 - x - 2 y), y (2 - x - y)}]] == "
                "{\"UnstableNode\", \"StableNode\", \"Saddle\", \"StableNode\"}");
    expect_true("vfNear[vfPts[" VR "Equilibria[{x (3 - x - 2 y), y (2 - x - y)}]], {{0, 0}, {0, 2}, {1, 1}, {3, 0}}]");
    expect_true("vfTypes[" VR "Equilibria[{y, x - x^3}]] == {\"Center\", \"Saddle\", \"Center\"}");
    /* found numerically where Solve declines */
    expect_true("vfNear[vfPts[" VR "Equilibria[{Cos[x] - y, y - x}]], {{0.7390851332151607, 0.7390851332151607}}]");
    /* none */
    expect_true(VR "Equilibria[{1, x}, {x, y}] == {}");
    expect_true(VR "Equilibria[{x^2 + 1, y}] == {}");
    /* a pole is not an equilibrium */
    expect_true(VR "Equilibria[{x, y}/(x^2 + y^2)] == {}");
    /* infinitely many: the pendulum's in the window, with the period */
    expect_true(VR "Equilibria[{y, -Sin[x]}][\"Infinite\"]");
    expect_true(VR "Equilibria[{y, -Sin[x]}][\"Period\"] == {N[2 Pi], None}");
    expect_true("vfTypes[" VR "Equilibria[{y, -Sin[x]}][\"Points\"]] == "
                "{\"Center\", \"Saddle\", \"Center\", \"Saddle\", \"Center\"}");
    /* the [field] form, and a list of fields */
    expect_true(VR "Equilibria[{v, -u}] == " VR "Equilibria[{v, -u}, {u, v}]");
    expect_true("Length[" VR "Equilibria[{{y, -x}, {x - 4, y}}]] == 2");
}

void test_routine_singularities(void) {
    define_helpers();
    expect_true(VR "Singularities[{-y, x}/(x^2 + y^2)][\"Points\"][[1, \"Type\"]] == \"Vortex\"");
    expect_true(VR "Singularities[{-y, x}/(x^2 + y^2)][\"Points\"][[1, \"Index\"]] == 1");
    expect_true(VR "Singularities[{x, y}/(x^2 + y^2)][\"Points\"][[1, \"Type\"]] == \"Source\"");
    expect_true(VR "Singularities[{-x, -y}/(x^2 + y^2)][\"Points\"][[1, \"Type\"]] == \"Sink\"");
    expect_true(VR "Singularities[{x - y, x + y}/(x^2 + y^2)][\"Points\"][[1, \"Type\"]] == \"SpiralSource\"");
    expect_true(VR "Singularities[{x, -y}/(x^2 + y^2)][\"Points\"][[1, \"Index\"]] == -1");
    expect_true("vfPts[" VR "Singularities[{x - 1, y}/((x - 1)^2 + y^2)][\"Points\"]] == {{1., 0.}}");
    /* a singular circle: its bounding points, no isolated point */
    expect_true(VR "Singularities[{x, y}/(x^2 + y^2 - 1)][\"Points\"] == {}");
    expect_true("vfNear[" VR "Singularities[{x, y}/(x^2 + y^2 - 1)][\"Curves\"], {{-1, 0}, {0, -1}, {0, 1}, {1, 0}}]");
    /* an unbounded singular line */
    expect_true(VR "Singularities[{1/(x - 1), y}][\"Curves\"][\"Infinite\"]");
    /* none */
    expect_true(VR "Singularities[{y, -x}] == <|\"Points\" -> {}, \"Curves\" -> {}|>");
}

void test_routine_nullclines(void) {
    define_helpers();
    /* vx == 0 is the parabola y == x^2 (its vertex), vy == 0 the line x == 2 */
    expect_true(VR "Nullclines[{y - x^2, x - 2}] == <|\"XNullcline\" -> <|\"Points\" -> {{0., 0.}}, "
                "\"Infinite\" -> True|>, \"YNullcline\" -> <|\"Points\" -> {}, \"Infinite\" -> True|>|>");
    /* a bounded nullcline: the circle's four extremes */
    expect_true("vfNear[" VR "Nullclines[{x^2 + y^2 - 1, y}][\"XNullcline\"], {{-1, 0}, {0, -1}, {0, 1}, {1, 0}}]");
    expect_true(VR "Nullclines[{x^2 + y^2 - 1, y}][\"YNullcline\"][\"Infinite\"]");
    /* rational components: the numerator's curve */
    expect_true("vfNear[" VR "Nullclines[{(x^2 + 4 y^2 - 4)/(x^2 + 1), x}][\"XNullcline\"], "
                "{{-2, 0}, {0, -1}, {0, 1}, {2, 0}}]");
}

void test_routine_limit_cycles(void) {
    define_helpers();
    /* van der Pol: one stable cycle, amplitude 2.0086 */
    expect_true("Length[" VR "LimitCycles[{y, (1 - x^2) y - x}]] == 1");
    expect_true(VR "LimitCycles[{y, (1 - x^2) y - x}][[1, \"Stability\"]] == \"Stable\"");
    expect_true("vfBoxNear[" VR "LimitCycles[{y, (1 - x^2) y - x}][[1, \"Extent\"]], "
                "{{-2.0086, 2.0086}, {-2.6783, 2.6783}}, 2*^-3]");
    /* the circle r = 1 */
    expect_true("vfBoxNear[" VR "LimitCycles[{-y + x (1 - x^2 - y^2), x + y (1 - x^2 - y^2)}][[1, \"Extent\"]], "
                "{{-1, 1}, {-1, 1}}, 1*^-3]");
    expect_true(VR "LimitCycles[{-y + x (1 - x^2 - y^2), x + y (1 - x^2 - y^2)}][[1, \"Around\"]] == {0., 0.}");
    /* reversed time: the same circle, unstable */
    expect_true(VR "LimitCycles[{y - x (1 - x^2 - y^2), -x - y (1 - x^2 - y^2)}][[1, \"Stability\"]] == \"Unstable\"");
    /* two nested cycles, stable r = 1 and unstable r = 2 */
    expect_true("#[\"Stability\"] & /@ " VR "LimitCycles[{-y + x (x^2 + y^2 - 1) (x^2 + y^2 - 4), "
                "x + y (x^2 + y^2 - 1) (x^2 + y^2 - 4)}] == {\"Stable\", \"Unstable\"}");
    expect_true("vfBoxNear[" VR "LimitCycles[{-y + x (x^2 + y^2 - 1) (x^2 + y^2 - 4), "
                "x + y (x^2 + y^2 - 1) (x^2 + y^2 - 4)}][[2, \"Extent\"]], {{-2, 2}, {-2, 2}}, 1*^-3]");
    /* a centre's closed orbits are not limit cycles; a sink has none */
    expect_true(VR "LimitCycles[{x (1 - y), y (x - 1)}] == {}");
    expect_true(VR "LimitCycles[{y, -x}] == {}");
    expect_true(VR "LimitCycles[{y, -Sin[x]}] == {}");
    expect_true(VR "LimitCycles[{-x - y, x - y}] == {}");
    /* about a vortex singular point */
    expect_true("vfBoxNear[" VR "LimitCycles[{-y + x (1 - x^2 - y^2) (x^2 + y^2), x + y (1 - x^2 - y^2) (x^2 + y^2)}/"
                "(x^2 + y^2)][[1, \"Extent\"]], {{-1, 1}, {-1, 1}}, 1*^-3]");
}

void test_routine_separatrices(void) {
    define_helpers();
    /* Duffing: all four branches are the two homoclinic loops */
    expect_true("Union[vfEnd /@ " VR "Separatrices[{y, x - x^3}]] == {{0., 0.}}");
    expect_true("vfBoxNear[" VR "Separatrices[{y, x - x^3}][[2, \"Extent\"]], {{0, Sqrt[2]}, {-1/Sqrt[2], 1/Sqrt[2]}}, 1*^-3]");
    /* competing species: the unstable branches of the saddle end at the two
     * stable nodes; one stable branch comes from the source */
    expect_true("Sort[Cases[" VR "Separatrices[{x (3 - x - 2 y), y (2 - x - y)}], "
                "a_ /; a[\"Manifold\"] == \"Unstable\" :> a[\"To\"]]] == {{0., 2.}, {3., 0.}}");
    expect_true("Count[" VR "Separatrices[{x (3 - x - 2 y), y (2 - x - y)}], "
                "a_ /; a[\"Manifold\"] == \"Stable\" && a[\"From\"] == {0., 0.}] == 1");
    /* a linear saddle: every branch goes to infinity */
    expect_true("Union[vfEnd /@ " VR "Separatrices[{x, -y}]] === {Infinity}");
    expect_true("Length[" VR "Separatrices[{x, -y}]] == 4");
    /* the pendulum's heteroclinic connections between neighbouring saddles */
    expect_true("AllTrue[" VR "Separatrices[{y, -Sin[x]}], "
                "Abs[Abs[First[vfEnd[#]] - #[\"Saddle\"][[1]]] - 2 Pi] < 10^-6 &]");
    /* no saddle, no separatrix */
    expect_true(VR "Separatrices[{y, -x}] == {}");
}

/* ---- the plotters ---- */

void test_plotters_without_iterators(void) {
    expect_true("(PlotRange /. Options[VectorPlot[{y, -x}], PlotRange]) == {{-3., 3.}, {-3., 3.}}");
    expect_true("(PlotRange /. Options[StreamPlot[{y, -x}, StreamPoints -> 10], PlotRange]) == {{-3., 3.}, {-3., 3.}}");
    expect_true("(PlotRange /. Options[VectorPlot[{b, -a}, a, b], PlotRange]) == {{-3., 3.}, {-3., 3.}}");
    expect_true("Head[DensityPlot[Sin[x] Cos[y], PlotPoints -> 10]] === Graphics");
    expect_true("Head[DensityPlot[Sin[u] Cos[v], u, v, PlotPoints -> 10]] === Graphics");
    expect_true("Head[StreamPlot[{{y, -x}, {x, y}}]] === Graphics");
    /* a field held in a symbol */
    expect_true("fld = {y, (1 - x^2) y - x}; Head[StreamPlot[fld]] === Graphics");
    /* explicit iterators untouched */
    expect_true("(PlotRange /. Options[VectorPlot[{y, -x}, {x, 0, 1}, {y, 0, 2}], PlotRange]) == {{0, 1}, {0, 2}}");
    /* no suitable free variables: ::novar, unevaluated */
    assert_eval_eq("Quiet[VectorPlot[{1, 2}]]", "VectorPlot[{1, 2}]", 0);
    assert_eval_eq("Quiet[StreamPlot[{x, 1}]]", "StreamPlot[{x, 1}]", 0);
    assert_eval_eq("Quiet[DensityPlot[x]]", "DensityPlot[x]", 0);
    assert_eval_eq("Check[StreamPlot[{x, 1}], novar, StreamPlot::novar]", "novar", 0);
    assert_eval_eq("Check[DensityPlot[x], novar, DensityPlot::novar]", "novar", 0);
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_density_estimator);
    TEST(test_linear_fields);
    TEST(test_nonlinear_lone_equilibrium);
    TEST(test_limit_cycles_in_window);
    TEST(test_several_equilibria);
    TEST(test_periodic_fields);
    TEST(test_singular_fields);
    TEST(test_lists_and_stream);
    TEST(test_safeguards);
    TEST(test_routine_equilibria);
    TEST(test_routine_singularities);
    TEST(test_routine_nullclines);
    TEST(test_routine_limit_cycles);
    TEST(test_routine_separatrices);
    TEST(test_plotters_without_iterators);

    printf("All plot range field tests passed.\n");
    return 0;
}
