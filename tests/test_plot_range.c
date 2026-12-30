/* Tests for Plot`EstimatePlotRange / Plot3D`EstimatePlotRange and the
 * iterator-less Plot[f] / Plot3D[f] forms (src/graphics/plotrange.c; design in
 * docs/design/plot_range_estimation.md).
 *
 * Every estimate is checked against the safeguards (finite, ordered, capped,
 * a minimum width, at least 20% of the window defined, inside the time
 * budget) and then against the features the window must show.  Headless:
 * MATHILDA_NO_GRAPHICS_WINDOW keeps Plot from opening a window. */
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

static void fail(const char* what, const char* body, double lo, double hi) {
    fprintf(stderr, "FAIL: %s for %s: window {%.17g, %.17g}\n", what, body, lo, hi);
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

/* Fraction of 201 uniform samples of body (in var) over [lo, hi] that are
 * reals (a packed complex Table holds its reals with a zero imaginary part). */
static double defined_fraction(const char* body, const char* var, double lo, double hi) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             "N[Count[Quiet[Table[(%s) /. %s -> t, {t, %.17g, %.17g, (%.17g - (%.17g))/200}]], _?(NumericQ[#] && Im[#] == 0 &)]/201]",
             body, var, lo, hi, hi, lo);
    return eval_real(buf);
}

/* The safeguards every window must satisfy. */
static void check_sane(const char* body, double lo, double hi) {
    if (!isfinite(lo) || !isfinite(hi)) fail("non-finite bound", body, lo, hi);
    if (!(lo < hi)) fail("empty or inverted window", body, lo, hi);
    if (fabs(lo) > 1e15 || fabs(hi) > 1e15) fail("bound beyond 1e15", body, lo, hi);
    double c = 0.5 * (lo + hi);
    if (hi - lo < fmax(1e-10, 1e-6 * fabs(c)) * 0.999) fail("window below the minimum width", body, lo, hi);
}

/* Plot`EstimatePlotRange[body, var] through the evaluator, with the
 * safeguards and the budget checked. */
static void est1(const char* body, double* lo, double* hi) {
    char buf[1024];
    snprintf(buf, sizeof buf, "Plot`EstimatePlotRange[%s, x]", body);
    Expr* p = parse_expression(buf);
    double t0 = mth_mono_seconds();
    Expr* r = evaluate(p);
    double dt = mth_mono_seconds() - t0;
    expr_free(p);
    r = test_delist(r);
    if (r->type != EXPR_FUNCTION || r->data.function.arg_count != 2
        || r->data.function.args[0]->type != EXPR_REAL || r->data.function.args[1]->type != EXPR_REAL) {
        char* s = expr_to_string(r);
        fprintf(stderr, "FAIL: %s returned %s\n", buf, s);
        abort();
    }
    *lo = r->data.function.args[0]->data.real;
    *hi = r->data.function.args[1]->data.real;
    expr_free(r);
    check_sane(body, *lo, *hi);
    if (dt > 4.0) fail("over the time budget", body, *lo, *hi);
}

static void expect_contains(const char* body, double a, double b) {
    double lo, hi;
    est1(body, &lo, &hi);
    if (!(lo <= a && hi >= b)) {
        fprintf(stderr, "FAIL: window for %s does not contain [%g, %g]\n", body, a, b);
        fail("missing feature", body, lo, hi);
    }
}

static void expect_within(const char* body, double a, double b) {
    double lo, hi;
    est1(body, &lo, &hi);
    if (!(lo >= a && hi <= b)) {
        fprintf(stderr, "FAIL: window for %s is not within [%g, %g]\n", body, a, b);
        fail("window too wide", body, lo, hi);
    }
}

static void expect_window(const char* body, double lo_exp, double hi_exp, double tol) {
    double lo, hi;
    est1(body, &lo, &hi);
    if (fabs(lo - lo_exp) > tol || fabs(hi - hi_exp) > tol) {
        fprintf(stderr, "FAIL: window for %s, expected {%g, %g}\n", body, lo_exp, hi_exp);
        fail("wrong window", body, lo, hi);
    }
}

static void expect_defined(const char* body, double min_fraction) {
    double lo, hi;
    est1(body, &lo, &hi);
    double fr = defined_fraction(body, "x", lo, hi);
    if (fr < min_fraction) {
        fprintf(stderr, "FAIL: only %.2f of the window is defined\n", fr);
        fail("mostly undefined window", body, lo, hi);
    }
}

/* ---- Plot`EstimatePlotRange: features ---- */

void test_polynomials(void) {
    expect_contains("x^2 - 4", -2.5, 2.5);
    expect_within("x^2 - 4", -10, 10);
    expect_contains("x^3 - 3 x", -1.8, 1.8);          /* zeros +-Sqrt[3], extrema +-1 */
    expect_contains("x^7 - 3 x^2 + 1", -0.6, 1.4);    /* three real roots */
    expect_contains("(x - 1) (x - 2) (x - 30)", 0.9, 30.1);
    expect_within("(x - 1) (x - 2) (x - 30)", -40, 70);
}

void test_rational_functions(void) {
    expect_contains("1/(x^2 - 1)", -1.2, 1.2);        /* poles +-1, extremum 0 */
    expect_within("1/(x^2 - 1)", -5, 5);
    expect_contains("1/x", -1, 1);
    expect_contains("(x^2 + 1)/(x - 1)", -0.5, 2.5);   /* pole 1, extrema 1 -+ Sqrt[2] */
    expect_contains("1/(x - 1) + 1/(x + 3)", -3.2, 1.2);
}

void test_periodic(void) {
    double tp = 2 * M_PI;
    expect_window("Sin[x]", -tp, tp, 1e-12);
    expect_window("Tan[x]", -M_PI, M_PI, 1e-12);
    expect_window("Sin[x] + Cos[2 x/3]", -3 * tp, 3 * tp, 1e-9);   /* LCM 6 Pi */
    expect_window("Sin[10^6 x]", -tp * 1e-6, tp * 1e-6, 1e-15);
    expect_window("Sin[x]^2 Exp[Cos[x]]", -tp, tp, 1e-12);
    expect_window("Cos[3 x + 1]", -tp / 3, tp / 3, 1e-12);
    expect_window("SawtoothWave[x/2]", -2, 2, 1e-12);
    /* quasi-periodic: not periodic, a bounded window of features instead */
    expect_within("Sin[x] + Sin[Sqrt[2] x]", -20, 20);
}

void test_cusps(void) {
    expect_contains("Abs[x - 3]", 2.5, 3.5);
    double lo, hi;
    est1("x^(2/3)", &lo, &hi);                      /* real only for x >= 0 */
    if (lo != 0) fail("x^(2/3) should start at its domain endpoint 0", "x^(2/3)", lo, hi);
    expect_contains("Surd[x, 3]", -1, 1);
    expect_contains("Abs[x^2 - 4]", -2.2, 2.2);
    expect_contains("Max[x - 1, 0]", 0.5, 1.5);
}

void test_exponentials(void) {
    expect_window("Exp[x]", -10, 10, 1e-12);          /* featureless: the default */
    expect_contains("Exp[-x^2]", -0.71, 0.71);         /* inflections +-1/Sqrt[2] */
    expect_within("Exp[-x^2]", -5, 5);
    expect_contains("x Exp[-x]", 0, 2);                /* zero 0, max 1, inflection 2 */
    expect_within("x Exp[-x]", -5, 6);
    expect_contains("1/(1 + Exp[-x])", -0.1, 0.1);     /* inflection 0 */
    expect_within("1/(1 + Exp[-x])", -20, 20);
}

void test_domains(void) {
    double lo, hi;
    est1("Log[x]", &lo, &hi);
    if (lo != 0 || hi < 1) fail("Log[x] should start at 0 and show its zero at 1", "Log[x]", lo, hi);
    est1("Sqrt[x]", &lo, &hi);
    if (lo != 0 || hi < 1) fail("Sqrt[x] should start at 0", "Sqrt[x]", lo, hi);
    est1("Sqrt[-x]", &lo, &hi);
    if (hi != 0 || lo > -1) fail("Sqrt[-x] should end at 0", "Sqrt[-x]", lo, hi);
    expect_window("Sqrt[1 - x^2]", -1, 1, 1e-6);
    expect_window("ArcSin[x/5]", -5, 5, 1e-6);
    est1("Log[x - 2]", &lo, &hi);
    if (fabs(lo - 2) > 1e-6 || hi < 3) fail("Log[x - 2] should start at 2 and contain 3", "Log[x - 2]", lo, hi);
    expect_defined("Log[x] Sqrt[x]", 0.9);
    expect_defined("Sqrt[x^2 - 4]", 0.5);
}

void test_jumps(void) {
    expect_contains("UnitStep[x - 2]", 1.5, 2.5);
    expect_contains("Sign[x + 1]", -1.5, -0.5);
    expect_within("Floor[x]", -30, 30);
    expect_contains("Floor[x]", -1, 1);
}

void test_infinitely_many_features(void) {
    expect_within("Sin[1/x]", -3, 3);                  /* features accumulate at 0 */
    expect_contains("Sin[1/x]", -0.6, 0.6);            /* the last extremum 2/Pi */
    expect_within("x Sin[x]", -20, 20);
    expect_contains("x Sin[x]", -3.2, 3.2);
    expect_within("Sin[x]/x", -20, 20);
    expect_within("Gamma[x]", -10, 10);                /* poles at every -n */
    expect_contains("Gamma[x]", -2, 1.5);
    expect_within("Cos[x] - x", -20, 20);
}

/* ---- Plot`EstimatePlotRange: the safeguards ---- */

void test_safeguard_constants_and_undefined(void) {
    expect_window("3", -10, 10, 0);
    expect_window("Pi", -10, 10, 0);
    expect_window("Sqrt[-x^2 - 1]", -10, 10, 0);       /* never real */
    expect_window("Log[-Abs[x] - 1]", -10, 10, 0);
    expect_window("Sqrt[-x^2]", -10, 10, 0);           /* real at one point only */
    expect_window("ArcSin[x^2 + 2]", -10, 10, 0);
    expect_window("I x", -10, 10, 0);
    expect_window("f[x]", -10, 10, 0);                 /* undefined function */
}

void test_safeguard_scales(void) {
    expect_window("10^-9 x", -10, 10, 1e-12);
    expect_window("Exp[x^2]", -10, 10, 1e-12);         /* overflow is not a domain end */
    expect_window("Exp[-x^2] 10^-200", -1.5, 1.5, 0.6);
    expect_contains("Sin[10^6 x]", -1e-6, 1e-6);
    expect_within("Sin[10^6 x]", -1e-4, 1e-4);
    expect_contains("10^12 (x^2 - 1)", -1, 1);
    expect_within("10^12 (x^2 - 1)", -5, 5);
}

void test_safeguard_far_features(void) {
    /* a zero at 10^8 must not squash the cluster at the origin */
    expect_contains("(x - 10^8) (x^2 - 1)", -1, 1);
    expect_within("(x - 10^8) (x^2 - 1)", -10, 10);
    /* features only at large x */
    expect_contains("x - 10^8", 1e8 - 1, 1e8 + 1);
    expect_contains("Exp[-(x - 1000)^2]", 999.3, 1000.7);
    expect_within("Exp[-(x - 1000)^2]", 990, 1010);
    expect_contains("(x - 10^6)^2 - 1", 1e6 - 1, 1e6 + 1);
    expect_within("(x - 10^6)^2 - 1", 1e6 - 100, 1e6 + 100);
    expect_contains("x - 10^30", 0, 0);                /* beyond the cap: falls back */
}

void test_safeguard_single_point(void) {
    /* a window centred on one feature gets a sensible width */
    double lo, hi;
    est1("x^2", &lo, &hi);
    if (hi - lo < 2) fail("single-feature window too narrow", "x^2", lo, hi);
    est1("(x - 7)^3", &lo, &hi);
    if (!(lo < 7 && hi > 7) || hi - lo < 2) fail("single-feature window", "(x - 7)^3", lo, hi);
}

void test_safeguard_defined_fraction(void) {
    expect_defined("Sqrt[x]", 0.95);
    expect_defined("Log[x]", 0.95);
    expect_defined("Sqrt[Sin[x]]", 0.4);
    expect_defined("x^x", 0.9);
    expect_defined("1/x", 0.95);
    expect_defined("Tan[x]", 0.95);
}

void test_no_messages_leak(void) {
    /* every probe runs quietly: Check sees no message */
    assert_eval_eq("Head[Check[Plot`EstimatePlotRange[1/(1 + Exp[-x]), x], $Failed]]", "List", 0);
    assert_eval_eq("Head[Check[Plot`EstimatePlotRange[Floor[x] + 1/x, x], $Failed]]", "List", 0);
    assert_eval_eq("Head[Check[Plot`EstimatePlotRange[Exp[x^2], x], $Failed]]", "List", 0);
}

void test_api_forms(void) {
    /* the single free variable */
    assert_eval_eq("Plot`EstimatePlotRange[t^2 - 4] == Plot`EstimatePlotRange[t^2 - 4, t]", "True", 0);
    /* a list: the hull */
    double lo, hi;
    lo = eval_real("Plot`EstimatePlotRange[{Exp[-x^2], (x - 5)^2}, x][[1]]");
    hi = eval_real("Plot`EstimatePlotRange[{Exp[-x^2], (x - 5)^2}, x][[2]]");
    if (!(lo <= -0.7 && hi >= 5)) fail("list hull", "{Exp[-x^2], (x - 5)^2}", lo, hi);
    /* the variable keeps its value; the body is evaluated with it unbound */
    assert_eval_eq("x = 5; {Plot`EstimatePlotRange[x^2 - 4, x], x}", "{{-4.0, 4.0}, 5}", 0);
    assert_eval_eq("Clear[x]; Null", "Null", 0);
    assert_eval_eq("g1 = Sin[w]; Plot`EstimatePlotRange[g1, w] == {-2 Pi, 2 Pi} // N", "True", 0);
    /* bad calls stay unevaluated */
    assert_eval_eq("Quiet[Plot`EstimatePlotRange[a x + b]]", "Plot`EstimatePlotRange[a x + b]", 0);
    assert_eval_eq("Quiet[Plot`EstimatePlotRange[x^2, 3]]", "Plot`EstimatePlotRange[x^2, 3]", 0);
    assert_eval_eq("Attributes[Plot`EstimatePlotRange]", "{HoldAll, Protected}", 0);
}

/* ---- Plot integration ---- */

static void plot_xrange(const char* call, double* lo, double* hi) {
    char buf[1024];
    snprintf(buf, sizeof buf, "MinMax[Flatten[Cases[%s, Line[p_] :> p[[All, 1]], Infinity]]][[1]]", call);
    *lo = eval_real(buf);
    snprintf(buf, sizeof buf, "MinMax[Flatten[Cases[%s, Line[p_] :> p[[All, 1]], Infinity]]][[2]]", call);
    *hi = eval_real(buf);
}

void test_plot_without_iterator(void) {
    double lo, hi;
    plot_xrange("Plot[x^2 - 4]", &lo, &hi);
    if (fabs(lo + 4) > 1e-9 || fabs(hi - 4) > 1e-9) fail("Plot[f]", "x^2 - 4", lo, hi);
    plot_xrange("Plot[x^2 - 4, x]", &lo, &hi);
    if (fabs(lo + 4) > 1e-9 || fabs(hi - 4) > 1e-9) fail("Plot[f, x]", "x^2 - 4", lo, hi);
    plot_xrange("Plot[Sin[t], t, PlotStyle -> Red]", &lo, &hi);
    if (fabs(lo + 2 * M_PI) > 1e-6 || fabs(hi - 2 * M_PI) > 1e-6) fail("Plot[f, x, opts]", "Sin[t]", lo, hi);
    plot_xrange("Plot[Log[x], PlotPoints -> 20]", &lo, &hi);
    if (lo < 0 || hi < 1) fail("Plot[f, opts]", "Log[x]", lo, hi);
    plot_xrange("Plot[{Sin[x], x^2 - 4}, x]", &lo, &hi);
    if (fabs(lo + 2 * M_PI) > 1e-6) fail("Plot[{f, g}, x]", "{Sin[x], x^2 - 4}", lo, hi);
    assert_eval_eq("Head[Plot[x^2 - 4]]", "Graphics", 0);
    /* two free variables: Plot::novar, unevaluated */
    assert_eval_eq("Quiet[Plot[x + y]]", "Plot[x + y]", 0);
    assert_eval_eq("Check[Plot[x + y], $Failed]", "$Failed", 0);
    /* the explicit form is unchanged */
    plot_xrange("Plot[x^2, {x, 0, 3}]", &lo, &hi);
    if (lo != 0 || hi != 3) fail("explicit Plot range", "x^2", lo, hi);
}

/* ---- Plot3D`EstimatePlotRange ---- */

static void est2(const char* body, double r[4]) {
    char buf[1024];
    snprintf(buf, sizeof buf, "Flatten[Plot3D`EstimatePlotRange[%s, x, y]]", body);
    Expr* p = parse_expression(buf);
    double t0 = mth_mono_seconds();
    Expr* e = test_delist(evaluate(p));
    double dt = mth_mono_seconds() - t0;
    expr_free(p);
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count != 4) {
        char* s = expr_to_string(e);
        fprintf(stderr, "FAIL: %s returned %s\n", buf, s);
        abort();
    }
    for (int i = 0; i < 4; i++) {
        Expr* a = e->data.function.args[i];
        r[i] = a->type == EXPR_REAL ? a->data.real : NAN;
    }
    expr_free(e);
    check_sane(body, r[0], r[1]);
    check_sane(body, r[2], r[3]);
    if (dt > 6.0) fail("over the 2-D time budget", body, r[0], r[1]);
}

static void expect2_contains(const char* body, double x0, double x1, double y0, double y1) {
    double r[4];
    est2(body, r);
    if (!(r[0] <= x0 && r[1] >= x1 && r[2] <= y0 && r[3] >= y1)) {
        fprintf(stderr, "FAIL: %s: {{%g, %g}, {%g, %g}} does not contain {{%g, %g}, {%g, %g}}\n",
                body, r[0], r[1], r[2], r[3], x0, x1, y0, y1);
        abort();
    }
}

static void expect2_within(const char* body, double x0, double x1, double y0, double y1) {
    double r[4];
    est2(body, r);
    if (!(r[0] >= x0 && r[1] <= x1 && r[2] >= y0 && r[3] <= y1)) {
        fprintf(stderr, "FAIL: %s: {{%g, %g}, {%g, %g}} is not within {{%g, %g}, {%g, %g}}\n",
                body, r[0], r[1], r[2], r[3], x0, x1, y0, y1);
        abort();
    }
}

void test_plot3d_critical_points(void) {
    expect2_contains("x^4 + y^4 - 4 x y", -1.2, 1.2, -1.2, 1.2);   /* (+-1, +-1) and a saddle */
    expect2_within("x^4 + y^4 - 4 x y", -6, 6, -6, 6);
    expect2_contains("x^3 - 3 x + y^2", -1.8, 1.8, -0.5, 0.5);     /* critical x = +-1 */
    expect2_within("x^3 - 3 x + y^2", -6, 6, -6, 6);
    expect2_contains("x^2 - y^2", -1, 1, -1, 1);                    /* saddle */
    expect2_contains("Exp[-x^2 - y^2]", -0.71, 0.71, -0.71, 0.71);  /* inflection ring */
    expect2_within("Exp[-x^2 - y^2]", -3, 3, -3, 3);
    expect2_contains("x Exp[-x^2 - y^2]", -1.22, 1.22, -0.7, 0.7);
    expect2_within("x Exp[-x^2 - y^2]", -4, 4, -4, 4);
}

void test_plot3d_curves_and_domains(void) {
    expect2_contains("1/(x^2 + y^2 - 1)", -1.1, 1.1, -1.1, 1.1);   /* singular circle */
    expect2_within("1/(x^2 + y^2 - 1)", -4, 4, -4, 4);
    double r[4];
    est2("Sqrt[1 - x^2 - y^2]", r);                                  /* domain: the unit disk */
    for (int i = 0; i < 4; i++)
        if (fabs(fabs(r[i]) - 1) > 1e-6) fail("unit-disk domain", "Sqrt[1 - x^2 - y^2]", r[0], r[1]);
    expect2_contains("Log[x^2 + y^2]", -1, 1, -1, 1);
    expect2_within("Log[x^2 + y^2]", -4, 4, -4, 4);
    expect2_contains("Abs[x] + Abs[y - 2]", -1, 1, 1, 3);
}

void test_plot3d_periodic_and_anisotropic(void) {
    double tp = 2 * M_PI, r[4];
    est2("Sin[x] Cos[y]", r);
    if (fabs(r[0] + tp) > 1e-9 || fabs(r[1] - tp) > 1e-9 || fabs(r[2] + tp) > 1e-9 || fabs(r[3] - tp) > 1e-9)
        fail("doubly periodic", "Sin[x] Cos[y]", r[0], r[1]);
    est2("Sin[x] + y^2", r);
    if (fabs(r[1] - tp) > 1e-9) fail("periodic in x only", "Sin[x] + y^2", r[0], r[1]);
    est2("Sin[100 x] + y^2", r);                                     /* anisotropic */
    if (!(r[1] - r[0] < 0.2 && r[3] - r[2] > 1)) fail("anisotropic axes", "Sin[100 x] + y^2", r[0], r[1]);
    expect2_contains("Exp[-(x^2 + 100 y^2)]", -0.7, 0.7, -0.07, 0.07);
    expect2_within("Exp[-(x^2 + 100 y^2)]", -3, 3, -0.3, 0.3);
    est2("Sin[x + y]", r);
    if (fabs(r[1] - tp) > 1e-9 || fabs(r[3] - tp) > 1e-9) fail("periodic along both axes", "Sin[x + y]", r[0], r[1]);
}

void test_plot3d_safeguards(void) {
    double r[4];
    est2("3", r);
    if (r[0] != -10 || r[1] != 10 || r[2] != -10 || r[3] != 10) fail("constant: default", "3", r[0], r[1]);
    est2("Sqrt[-x^2 - y^2 - 1]", r);
    if (r[0] != -10 || r[1] != 10) fail("never real: default", "Sqrt[-x^2 - y^2 - 1]", r[0], r[1]);
    est2("x^2", r);                                                  /* a valley along y */
    if (!(r[3] - r[2] >= 1)) fail("featureless axis takes a width", "x^2", r[2], r[3]);
    expect2_contains("(x - 10^6)^2 + y^2", 1e6 - 1, 1e6 + 1, -1, 1);
    expect2_within("Sin[x y]", -20, 20, -20, 20);
    expect2_within("Sin[x y] + Gamma[x + y]", -20, 20, -20, 20);   /* coarse-grid aliasing ignored */
    assert_eval_eq("Head[Check[Plot3D`EstimatePlotRange[1/(x^2 + y^2 - 1), x, y], $Failed]]", "List", 0);
}

void test_plot3d_api_and_integration(void) {
    assert_eval_eq("Plot3D`EstimatePlotRange[Exp[-u^2 - v^2]] == Plot3D`EstimatePlotRange[Exp[-u^2 - v^2], u, v]",
                   "True", 0);
    assert_eval_eq("Quiet[Plot3D`EstimatePlotRange[Sin[x]]]", "Plot3D`EstimatePlotRange[Sin[x]]", 0);
    assert_eval_eq("Quiet[Plot3D`EstimatePlotRange[x y, x, x]]", "Plot3D`EstimatePlotRange[x y, x, x]", 0);
    assert_eval_eq("Attributes[Plot3D`EstimatePlotRange]", "{HoldAll, Protected}", 0);
    assert_eval_eq("Head[Plot3D[Exp[-x^2 - y^2], PlotPoints -> 6, MaxRecursion -> 0]]", "Graphics3D", 0);
    assert_eval_eq("Head[Plot3D[Exp[-u^2 - v^2], u, v, PlotPoints -> 6, MaxRecursion -> 0]]", "Graphics3D", 0);
    double lo = eval_real("Min[Cases[Plot3D[Exp[-u^2 - v^2], u, v, PlotPoints -> 6, MaxRecursion -> 0], "
                          "{a_?NumericQ, b_?NumericQ, c_?NumericQ} :> a, Infinity]]");
    if (fabs(lo + 1.5) > 1e-9) fail("Plot3D[f, x, y] range", "Exp[-u^2 - v^2]", lo, lo);
    assert_eval_eq("Quiet[Plot3D[Sin[x]]]", "Plot3D[Sin[x]]", 0);
}

void test_budget(void) {
    /* a slow body is cut off by the budget, not sampled to completion */
    assert_eval_eq("slowf[x_?NumericQ] := (Pause[0.002]; x^2 - 1); Null", "Null", 0);
    double t0 = mth_mono_seconds();
    double lo = eval_real("Plot`EstimatePlotRange[slowf[x], x][[1]]");
    double dt = mth_mono_seconds() - t0;
    printf("  slow body: %.2f s\n", dt);
    if (!(isfinite(lo) && dt < 8.0)) fail("slow body over budget", "slowf[x]", lo, dt);
    /* an enclosing TimeConstrained still aborts it */
    assert_eval_eq("TimeConstrained[Plot`EstimatePlotRange[slowf[x], x], 0.2]", "$Aborted", 0);
}

void test_no_leaks(void) {
    assert_eval_leak_free("Plot`EstimatePlotRange[x^2 - 4, x]");
    assert_eval_leak_free("Plot`EstimatePlotRange[Log[x], x]");
    assert_eval_leak_free("Plot`EstimatePlotRange[Sin[x] + Cos[2 x/3], x]");
    assert_eval_leak_free("Plot3D`EstimatePlotRange[Exp[-x^2 - y^2], x, y]");
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_polynomials);
    TEST(test_rational_functions);
    TEST(test_periodic);
    TEST(test_cusps);
    TEST(test_exponentials);
    TEST(test_domains);
    TEST(test_jumps);
    TEST(test_infinitely_many_features);
    TEST(test_safeguard_constants_and_undefined);
    TEST(test_safeguard_scales);
    TEST(test_safeguard_far_features);
    TEST(test_safeguard_single_point);
    TEST(test_safeguard_defined_fraction);
    TEST(test_no_messages_leak);
    TEST(test_api_forms);
    TEST(test_plot_without_iterator);
    TEST(test_plot3d_critical_points);
    TEST(test_plot3d_curves_and_domains);
    TEST(test_plot3d_periodic_and_anisotropic);
    TEST(test_plot3d_safeguards);
    TEST(test_plot3d_api_and_integration);
    TEST(test_budget);
    TEST(test_no_leaks);

    printf("All plot range tests passed!\n");
    symtab_clear();
    return 0;
}
