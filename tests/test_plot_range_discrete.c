/* Tests for DiscretePlot`EstimatePlotRange, RevolutionPlot3D`EstimatePlotRange,
 * SphericalPlot3D`EstimatePlotRange, their feature routines and the
 * iterator-less DiscretePlot / RevolutionPlot3D / SphericalPlot3D forms
 * (src/graphics/plotrange_discrete.c; design in
 * docs/design/plot_range_estimation.md §21).
 *
 * Every window is checked against the safeguards (finite, ordered, capped,
 * inside the time budget; integers for DiscretePlot) and then against the
 * features it must show.  Headless: MATHILDA_NO_GRAPHICS_WINDOW keeps the
 * plotters from opening a window. */
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "core.h"
#include "message.h"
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

#define BUDGET 6.0   /* seconds per estimate, generous against CI load */

static void fail(const char* what, const char* body, double lo, double hi) {
    fprintf(stderr, "FAIL: %s for %s: window {%.17g, %.17g}\n", what, body, lo, hi);
    abort();
}

/* Evaluate a call that gives {lo, hi} (integers or reals), timed. */
static void eval_pair(const char* call, double* lo, double* hi, bool integers) {
    Expr* p = parse_expression(call);
    if (!p) { fprintf(stderr, "FAIL: does not parse: %s\n", call); abort(); }
    double t0 = mth_mono_seconds();
    Expr* r = evaluate(p);
    double dt = mth_mono_seconds() - t0;
    expr_free(p);
    r = test_delist(r);
    bool ok = r->type == EXPR_FUNCTION && r->data.function.arg_count == 2;
    for (int i = 0; ok && i < 2; i++) {
        Expr* a = r->data.function.args[i];
        if (integers ? a->type != EXPR_INTEGER : a->type != EXPR_REAL) ok = false;
    }
    if (!ok) {
        char* s = expr_to_string(r);
        fprintf(stderr, "FAIL: %s returned %s\n", call, s);
        abort();
    }
    Expr* a = r->data.function.args[0];
    Expr* b = r->data.function.args[1];
    *lo = integers ? (double)a->data.integer : a->data.real;
    *hi = integers ? (double)b->data.integer : b->data.real;
    expr_free(r);
    if (!isfinite(*lo) || !isfinite(*hi) || !(*lo < *hi)) fail("empty, inverted or non-finite window", call, *lo, *hi);
    if (fabs(*lo) > 1e15 || fabs(*hi) > 1e15) fail("bound beyond 1e15", call, *lo, *hi);
    if (dt > BUDGET) fail("over the time budget", call, dt, 0);
}

/* DiscretePlot`EstimatePlotRange[body, n]. */
static void dest(const char* body, double* lo, double* hi) {
    char buf[1024];
    snprintf(buf, sizeof buf, "DiscretePlot`EstimatePlotRange[%s, n]", body);
    eval_pair(buf, lo, hi, true);
}

static void expect_dwindow(const char* body, double lo_exp, double hi_exp) {
    double lo, hi;
    dest(body, &lo, &hi);
    if (lo != lo_exp || hi != hi_exp) {
        fprintf(stderr, "FAIL: DiscretePlot window of %s: got {%g, %g}, expected {%g, %g}\n", body, lo, hi,
                lo_exp, hi_exp);
        abort();
    }
}

static void expect_dcontains(const char* body, double a, double b) {
    double lo, hi;
    dest(body, &lo, &hi);
    if (lo > a || hi < b) {
        fprintf(stderr, "FAIL: DiscretePlot window of %s {%g, %g} does not contain {%g, %g}\n", body, lo, hi, a, b);
        abort();
    }
}

static void expect_dwithin(const char* body, double a, double b) {
    double lo, hi;
    dest(body, &lo, &hi);
    if (lo < a || hi > b) {
        fprintf(stderr, "FAIL: DiscretePlot window of %s {%g, %g} is not within {%g, %g}\n", body, lo, hi, a, b);
        abort();
    }
}

/* RevolutionPlot3D`EstimatePlotRange[body, t]. */
static void rest(const char* body, double* lo, double* hi) {
    char buf[1024];
    snprintf(buf, sizeof buf, "RevolutionPlot3D`EstimatePlotRange[%s, t]", body);
    eval_pair(buf, lo, hi, false);
}

static void expect_rwindow(const char* body, double lo_exp, double hi_exp, double tol) {
    double lo, hi;
    rest(body, &lo, &hi);
    if (fabs(lo - lo_exp) > tol || fabs(hi - hi_exp) > tol) {
        fprintf(stderr, "FAIL: RevolutionPlot3D window of %s: got {%.12g, %.12g}, expected {%.12g, %.12g}\n",
                body, lo, hi, lo_exp, hi_exp);
        abort();
    }
}

static void expect_rcontains(const char* body, double a, double b) {
    double lo, hi;
    rest(body, &lo, &hi);
    if (lo > a || hi < b) {
        fprintf(stderr, "FAIL: RevolutionPlot3D window of %s {%g, %g} does not contain {%g, %g}\n", body, lo, hi,
                a, b);
        abort();
    }
}

static void expect_true(const char* e) { assert_eval_eq(e, "True", 0); }

/* The iterator-less plot call evaluates to a plot (the rewrite reads the same
 * estimator the tests above check). */
static void expect_plots(const char* call, const char* head) {
    char buf[1200];
    snprintf(buf, sizeof buf, "Head[%s] === %s", call, head);
    expect_true(buf);
}

/* A call left unevaluated with a <Head>::novar message. */
static void expect_novar(const char* call, const char* head) {
    char buf[1200];
    snprintf(buf, sizeof buf, "Check[%s; \"nomsg\", \"msg\", %s::novar]", call, head);
    assert_eval_eq(buf, "\"msg\"", 0);
}

/* ------------------------------------------------------------------ */
/* DiscretePlot                                                        */
/* ------------------------------------------------------------------ */

static void test_discrete_domain(void) {
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[Prime[n], n]", "{{1, Infinity}}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[n!, n]", "{{0, Infinity}}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[1/n, n]", "{{-Infinity, -1}, {1, Infinity}}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[Sqrt[n - 3], n]", "{{3, Infinity}}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[Log[100 - n], n]", "{{-Infinity, 99}}", 0);
    /* a domain end far beyond the dense probes, bisected to the integer */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[Sqrt[n - 1000], n]", "{{1000, Infinity}}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[Sqrt[5000 - n], n]", "{{-Infinity, 5000}}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[n^2, n]", "{{-Infinity, Infinity}}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Domain[Sqrt[-n^2], n]", "{{0, 0}}", 0);
}

static void test_discrete_domain_windows(void) {
    /* Prime[n] and n! start at their domain */
    double lo, hi;
    dest("Prime[n]", &lo, &hi);
    if (lo != 1) fail("Prime[n] starts at 1", "Prime[n]", lo, hi);
    dest("n!", &lo, &hi);
    if (lo != 0) fail("n! starts at 0", "n!", lo, hi);
    dest("Sqrt[n - 1000]", &lo, &hi);
    if (lo != 1000) fail("starts at the domain end", "Sqrt[n - 1000]", lo, hi);
    /* 1/n skips 0 and shows both sides approaching 0 */
    expect_dcontains("1/n", -10, 10);
    dest("Binomial[10, n]", &lo, &hi);
    if (lo > 0 || hi < 10 || lo < -3 || hi > 13) fail("the support of Binomial[10, n], small margin", "Binomial[10, n]", lo, hi);
}

static void test_discrete_sign_changes(void) {
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[n^2 - 10, n]", "{-7/2, 7/2}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[n^2 - 9, n]", "{-3, 3}", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[(n - 3)^2, n]", "{3}", 0);
    /* read at the integers only: Sin[Pi n] is 0 everywhere, no change */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[Sin[Pi n] + 1, n]", "{}", 0);
    /* beyond the dense probes, between ladder points */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[n - 700.5, n]", "{1401/2}", 0);
    /* two changes between ladder points, found by the continuous extension */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[(n - 1500) (n - 1600), n]", "{1500, 1600}", 0);
    /* unending, periodic */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[(-1)^n, n][\"Infinite\"]", "True", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[(-1)^n, n][\"Period\"]", "2", 0);
    /* the tail of zeros of Binomial is not a sign change */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`SignChanges[Binomial[10, n], n]", "{-1, 11}", 0);
}

static void test_discrete_extrema(void) {
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Extrema[(n - 3)^2, n]", "<|\"Maxima\" -> {}, \"Minima\" -> {3}|>", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Extrema[n^3 - 30 n, n]",
                   "<|\"Maxima\" -> {-3}, \"Minima\" -> {3}|>", 0);
    /* a plateau at both its ends */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Extrema[Abs[2 n - 1], n]",
                   "<|\"Maxima\" -> {}, \"Minima\" -> {0, 1}|>", 0);
    /* far: the slope changes sign between ladder points */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Extrema[(n - 1000)^2 + 5, n]",
                   "<|\"Maxima\" -> {}, \"Minima\" -> {1000}|>", 0);
    /* the continuous extension's extrema at non-integers are not the
     * sequence's: n + Sin[Pi n] is n at the integers */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Extrema[n + Sin[Pi n], n]",
                   "<|\"Maxima\" -> {}, \"Minima\" -> {}|>", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Extrema[Mod[n, 3], n][\"Infinite\"]", "True", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Extrema[Mod[n, 3], n][\"Period\"]", "3", 0);
}

static void test_discrete_period(void) {
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[Mod[n, 3], n]", "3", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[(-1)^n, n]", "2", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[Sin[Pi n/6], n]", "12", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[Cos[2 Pi n/5] + Mod[n, 2], n]", "10", 0);
    /* longer than a third of the dense range: from the structural period */
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[Sin[Pi n/50], n]", "100", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[Sin[Pi n], n]", "1", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[7, n]", "1", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[Sin[n], n][[1]]", "\"QuasiPeriodic\"", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Period[n^2, n]", "None", 0);
}

static void test_discrete_periodic_windows(void) {
    expect_dwindow("Mod[n, 3]", -3, 3);
    expect_dwindow("(-1)^n", -2, 2);
    expect_dwindow("Sin[Pi n/6]", -12, 12);
    expect_dwindow("Cos[2 Pi n/5] + Mod[n, 2]", -10, 10);
    expect_dwindow("Mod[n, 4]", -4, 4);
    /* Sqrt[n] breaks the period: not periodic, a window from the domain */
    double lo, hi;
    dest("Mod[n, 4] + Sqrt[n]", &lo, &hi);
    if (lo != 0) fail("starts at the domain end", "Mod[n, 4] + Sqrt[n]", lo, hi);
}

static void test_discrete_growth(void) {
    expect_true("With[{g = DiscretePlot`EstimatePlotRange`Growth[n^3, n][\"Infinity\"]}, "
                "g[\"Kind\"] === \"Polynomial\" && g[\"Degree\"] == 3]");
    expect_true("With[{g = DiscretePlot`EstimatePlotRange`Growth[1/n^2, n][\"Infinity\"]}, "
                "g[\"Kind\"] === \"Polynomial\" && g[\"Degree\"] == -2]");
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Growth[2^n, n][\"Infinity\"][\"Kind\"]", "\"Exponential\"", 0);
    expect_true("Abs[DiscretePlot`EstimatePlotRange`Growth[2^n, n][\"Infinity\"][\"Base\"] - 2] < 10^-6");
    expect_true("Abs[DiscretePlot`EstimatePlotRange`Growth[2^n, n][\"-Infinity\"][\"Base\"] - 1/2] < 10^-6");
    expect_true("With[{g = DiscretePlot`EstimatePlotRange`Growth[n!, n][\"Infinity\"]}, "
                "g[\"Kind\"] === \"Factorial\" && g[\"Order\"] == 1]");
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Growth[n!, n][\"-Infinity\"]", "<|\"Kind\" -> \"Undefined\"|>", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Growth[n^n, n][\"Infinity\"][\"Kind\"]", "\"Factorial\"", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Growth[Sin[n], n][\"Infinity\"]", "<|\"Kind\" -> \"Bounded\"|>", 0);
    expect_true("With[{g = DiscretePlot`EstimatePlotRange`Growth[(-1)^n n^2, n][\"Infinity\"]}, "
                "g[\"Kind\"] === \"Polynomial\" && g[\"Degree\"] == 2]");
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Growth[Prime[n], n][\"Infinity\"][\"Kind\"]", "\"Polynomial\"", 0);
}

static void test_discrete_growth_windows(void) {
    double lo, hi;
    /* the growth shows, the values before it stay readable: |f| grows by
     * about 1000 across the window's growing side */
    dest("2^n", &lo, &hi);
    if (hi < 9 || hi > 11) fail("2^n ends where it has grown ~1000-fold", "2^n", lo, hi);
    dest("E^n", &lo, &hi);
    if (hi < 6 || hi > 8) fail("E^n ends where it has grown ~1000-fold", "E^n", lo, hi);
    dest("n!", &lo, &hi);
    if (lo != 0 || hi < 6 || hi > 8) fail("n! on {0, ~7}", "n!", lo, hi);
    dest("2^(-n)", &lo, &hi);
    if (lo < -11 || lo > -9) fail("2^-n mirrors 2^n", "2^(-n)", lo, hi);
    /* a polynomial keeps the Plot-like window */
    expect_dcontains("n^2 - 10", -4, 4);
}

static void test_discrete_limit(void) {
    expect_true("Values[DiscretePlot`EstimatePlotRange`Limit[1/n, n]] == {0, 0}");
    expect_true("Abs[DiscretePlot`EstimatePlotRange`Limit[(1 + 1/n)^n, n][\"Infinity\"] - E] < 10^-6");
    expect_true("Abs[DiscretePlot`EstimatePlotRange`Limit[(n + 1)/(2 n + 3), n][\"Infinity\"] - 1/2] < 10^-9");
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Limit[n^2, n][\"Infinity\"]", "Missing[\"Unbounded\"]", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Limit[(-1)^n, n][\"Infinity\"]", "Missing[\"NotConvergent\"]", 0);
    assert_eval_eq("DiscretePlot`EstimatePlotRange`Limit[n!, n][\"-Infinity\"]", "Missing[\"Undefined\"]", 0);
    /* a sequence with no continuous extension, settling at the integers */
    expect_true("Abs[DiscretePlot`EstimatePlotRange`Limit[(-1)^n/n, n][\"Infinity\"]] < 10^-6");
}

static void test_discrete_limit_windows(void) {
    /* the approach shows */
    double lo, hi;
    dest("(n + 1)/(2 n + 3)", &lo, &hi);
    if (hi - lo < 20) fail("the approach to 1/2 shows", "(n + 1)/(2 n + 3)", lo, hi);
    dest("(1 + 1/n)^n", &lo, &hi);
    if (hi < 15) fail("the approach to E shows", "(1 + 1/n)^n", lo, hi);
    dest("(-1)^n/n", &lo, &hi);
    if (hi < 10 || lo > -10) fail("the damped alternation shows", "(-1)^n/n", lo, hi);
}

static void test_discrete_quasi_and_infinite(void) {
    double lo, hi;
    /* Sin[n] at the integers: not periodic; at least one period of the wave */
    dest("Sin[n]", &lo, &hi);
    if (hi - lo < 2 * M_PI) fail("a period of the wave", "Sin[n]", lo, hi);
    dest("n (-1)^n", &lo, &hi);
    if (hi - lo < 10) fail("at least ten steps", "n (-1)^n", lo, hi);
    /* Sin[Pi n] is 0 at every integer: a constant, the default window */
    expect_dwindow("Sin[Pi n]", -10, 10);
}

static void test_discrete_far_features(void) {
    expect_dcontains("(n - 1000)^2 + 5", 1000, 1000);
    expect_dcontains("(n - 1500) (n - 1600)", 1500, 1600);
    expect_dcontains("Prime[n] - 1000", 168, 169);
}

static void test_discrete_safeguards(void) {
    /* constant, undefined everywhere, huge constants, huge values */
    expect_dwindow("5 + 0 n", -10, 10);
    expect_dwindow("Sqrt[-1 - n^2]", -10, 10);
    double lo, hi;
    dest("10^300 n", &lo, &hi);
    dest("10^-300 (n - 3) (n + 4)", &lo, &hi);
    if (lo > -4 || hi < 3) fail("zeros of a tiny polynomial", "10^-300 (n-3)(n+4)", lo, hi);
    dest("(n!)!", &lo, &hi);      /* explosive: per-evaluation budget */
    dest("10^(10^n)", &lo, &hi);
    /* no free variable: novar, unevaluated */
    expect_novar("DiscretePlot`EstimatePlotRange[5]", "DiscretePlot`EstimatePlotRange");
    expect_novar("DiscretePlot[5]", "DiscretePlot");
    expect_novar("DiscretePlot[a n]", "DiscretePlot");
    assert_eval_eq("Quiet[DiscretePlot[a n]]", "DiscretePlot[a n]", 0);
}

static void test_discrete_api(void) {
    double lo, hi;
    eval_pair("DiscretePlot`EstimatePlotRange[n^2 - 10]", &lo, &hi, true);
    eval_pair("DiscretePlot`EstimatePlotRange[k^2 - 10, k]", &lo, &hi, true);
    /* a list: the hull */
    eval_pair("DiscretePlot`EstimatePlotRange[{Prime[n], Mod[n, 3]}, n]", &lo, &hi, true);
    if (lo > -3 || hi < 10) fail("the hull of two windows", "{Prime[n], Mod[n, 3]}", lo, hi);
    expect_true("ListQ[DiscretePlot`EstimatePlotRange`Period[{Mod[n, 3], n}, n]]");
    /* the plotter: iterator-less forms */
    expect_plots("DiscretePlot[n^2 - 10]", "Graphics");
    expect_plots("DiscretePlot[Prime[n], n]", "Graphics");
    expect_plots("DiscretePlot[Mod[n, 3], n, Joined -> True]", "Graphics");
    expect_plots("DiscretePlot[{n, n^2}, PlotRange -> All]", "Graphics");
    /* explicit iterators untouched */
    expect_plots("DiscretePlot[n^2, {n, 1, 5}]", "Graphics");
    /* a held variable value does not leak into the estimate */
    assert_eval_eq("n = 5; r = DiscretePlot`EstimatePlotRange[Mod[n, 3], n]; Clear[n]; r", "{-3, 3}", 0);
}

/* ------------------------------------------------------------------ */
/* RevolutionPlot3D                                                    */
/* ------------------------------------------------------------------ */

static void test_revolution_height(void) {
    double lo, hi;
    /* t is the radius: never negative when f is real at positive t */
    rest("t^2", &lo, &hi);
    if (lo != 0) fail("the radius starts at the axis", "t^2", lo, hi);
    rest("t^3 - 3 t", &lo, &hi);
    if (lo != 0 || hi < 1.5) fail("the extremum at t = 1 shows", "t^3 - 3 t", lo, hi);
    /* a domain end: Sqrt[t - 1] starts at 1 */
    rest("Sqrt[t - 1]", &lo, &hi);
    if (fabs(lo - 1) > 1e-9) fail("the domain end", "Sqrt[t - 1]", lo, hi);
    /* periodic: R = the period */
    expect_rwindow("Cos[t]", 0, 2 * M_PI, 1e-9);
    expect_rwindow("Sin[t]", 0, 2 * M_PI, 1e-9);
    /* real only at negative t: the plotter revolves |t| */
    rest("Sqrt[-t]", &lo, &hi);
    if (hi != 0 || lo >= 0) fail("negative radius when f lives there only", "Sqrt[-t]", lo, hi);
    /* a bump */
    expect_rcontains("Exp[-t^2]", 0, 2);
    /* a pole on the axis' far side: 1/(t - 2) shows the pole at 2 */
    expect_rcontains("1/(t - 2)", 0, 2.5);
}

static void test_revolution_profile(void) {
    /* the sphere: half the circle, at positive radius */
    expect_rwindow("{Cos[t], Sin[t]}", -M_PI / 2, M_PI / 2, 1e-6);
    /* the torus: the whole circle (it never meets the axis) */
    expect_rwindow("{2 + Cos[t], Sin[t]}", 0, 2 * M_PI, 1e-6);
    /* a parabola through the axis as a curve {t, t^2}: the half t >= 0 */
    double lo, hi;
    rest("{t, t^2}", &lo, &hi);
    if (fabs(lo) > 1e-9 || hi <= 0) fail("the half at positive radius", "{t, t^2}", lo, hi);
    /* not mirror-symmetric: {t, t^3} keeps both halves (z = r^3 and -r^3) */
    rest("{t, t^3}", &lo, &hi);
    if (lo >= 0 || hi <= 0) fail("both halves", "{t, t^3}", lo, hi);
    /* an ellipse (a spheroid): half */
    expect_rwindow("{2 Cos[t], Sin[t]}", -M_PI / 2, M_PI / 2, 1e-6);
}

static void test_revolution_mirror(void) {
    expect_true("Norm[RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry[{Cos[t], Sin[t]}, t] - {Pi/2, 3 Pi/2}] < 10^-6");
    assert_eval_eq("RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry[{2 + Cos[t], Sin[t]}, t]", "{}", 0);
    assert_eval_eq("RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry[{t, t^3}, t]", "{}", 0);
    expect_true("RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry[{t, t^2}, t] == {0}");
    expect_true("RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry[Cos[t], t] == {0}");
    assert_eval_eq("RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry[t^3, t]", "{}", 0);
}

static void test_revolution_safeguards_and_api(void) {
    double lo, hi;
    rest("5", &lo, &hi);
    rest("Sqrt[-1 - t^2]", &lo, &hi);
    rest("10^300 t^2", &lo, &hi);
    eval_pair("RevolutionPlot3D`EstimatePlotRange[Exp[-s^2]]", &lo, &hi, false);
    /* several profiles: the hull */
    eval_pair("RevolutionPlot3D`EstimatePlotRange[{{Cos[t]}, {Sin[t]}}, t]", &lo, &hi, false);
    expect_novar("RevolutionPlot3D`EstimatePlotRange[5]", "RevolutionPlot3D`EstimatePlotRange");
    expect_novar("RevolutionPlot3D[5]", "RevolutionPlot3D");
    expect_novar("RevolutionPlot3D[a t]", "RevolutionPlot3D");
    expect_plots("RevolutionPlot3D[t^2]", "Graphics3D");
    expect_plots("RevolutionPlot3D[{Cos[t], Sin[t]}, t]", "Graphics3D");
    expect_plots("RevolutionPlot3D[Sin[t], PlotPoints -> 10]", "Graphics3D");
    expect_plots("RevolutionPlot3D[t^2, {t, 0, 1}]", "Graphics3D");
}

/* ------------------------------------------------------------------ */
/* SphericalPlot3D                                                     */
/* ------------------------------------------------------------------ */

static void test_spherical(void) {
    const char* canon = " == {{0, Pi}, {0, 2 Pi}}";
    const char* bodies[] = { "1 + Cos[t]^2, t, p", "1 + Sin[3 p] Sin[t]", "Sqrt[Cos[t]]", "2", "10^300",
                             "Sqrt[-1 - t^2 - p^2]", "{1, 2 + Cos[t]}" };
    for (size_t i = 0; i < sizeof bodies / sizeof bodies[0]; i++) {
        char buf[256];
        snprintf(buf, sizeof buf, "SphericalPlot3D`EstimatePlotRange[%s]%s", bodies[i], canon);
        expect_true(buf);
    }
    expect_true("MatrixQ[SphericalPlot3D`EstimatePlotRange[1 + Cos[t]^2, t, p], Head[#] === Real &]");
    expect_novar("SphericalPlot3D`EstimatePlotRange[a + b + c]", "SphericalPlot3D`EstimatePlotRange");
    expect_novar("SphericalPlot3D[a + b + c]", "SphericalPlot3D");
    expect_plots("SphericalPlot3D[1 + Cos[t]^2]", "Graphics3D");
    expect_plots("SphericalPlot3D[1, PlotPoints -> 8]", "Graphics3D");
    expect_plots("SphericalPlot3D[1 + Sin[3 p] Sin[t]/3, t, p]", "Graphics3D");
    expect_plots("SphericalPlot3D[1 + Cos[t]/2, t]", "Graphics3D");
    expect_plots("SphericalPlot3D[1, {t, 0, Pi}, {p, 0, Pi}]", "Graphics3D");
}

static void test_no_leaks(void) {
    assert_eval_leak_free("DiscretePlot`EstimatePlotRange[n^2 - 10, n]");
    assert_eval_leak_free("DiscretePlot`EstimatePlotRange`Growth[2^n, n]");
    assert_eval_leak_free("RevolutionPlot3D`EstimatePlotRange[{Cos[t], Sin[t]}, t]");
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_discrete_domain);
    TEST(test_discrete_domain_windows);
    TEST(test_discrete_sign_changes);
    TEST(test_discrete_extrema);
    TEST(test_discrete_period);
    TEST(test_discrete_periodic_windows);
    TEST(test_discrete_growth);
    TEST(test_discrete_growth_windows);
    TEST(test_discrete_limit);
    TEST(test_discrete_limit_windows);
    TEST(test_discrete_quasi_and_infinite);
    TEST(test_discrete_far_features);
    TEST(test_discrete_safeguards);
    TEST(test_discrete_api);
    TEST(test_revolution_height);
    TEST(test_revolution_profile);
    TEST(test_revolution_mirror);
    TEST(test_revolution_safeguards_and_api);
    TEST(test_spherical);
    TEST(test_no_leaks);

    printf("All discrete / revolution / spherical plot range tests passed!\n");
    symtab_clear();
    return 0;
}
