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

/* Issue #343: a quotient with a pole and a finite limit collapsed onto the
 * pole ({2.999995, 3.000023} for x/(x - 3)): the sign change of f'' across
 * the pole, sampled in its expanded form 6/(-27 + 27 x - 9 x^2 + x^3), was
 * placed where the cubic is rounding noise (3.000009) and counted as a second
 * feature, outvoting the zero.  The window must hold the zero and the pole,
 * with room on both sides. */
void test_pole_with_finite_limit(void) {
    static const struct { const char* f; double zero, pole; } c[] = {
        { "x/(x - 3)", 0, 3 }, { "(x + 1)/(x - 3)", -1, 3 }, { "1 + 4/(x - 3)", -1, 3 },
        { "(x + 1)/(x - 2)", -1, 2 }, { "(x - 1)/(x + 2)", 1, -2 }, { "(3 x - 1)/(x + 4)", 1.0 / 3, -4 },
        { "(x + 1)/(x - 1/2)", -1, 0.5 }, { "(2 x + 1)/(x - 4)", -0.5, 4 },
        /* fine before, and must stay fine */
        { "(x + 1)/(x - 1)", -1, 1 }, { "x/(x - 1)", 0, 1 }, { "x/(x + 1)", 0, -1 },
        { "x/(x - 10)", 0, 10 },
    };
    for (size_t i = 0; i < sizeof c / sizeof c[0]; i++) {
        double a = fmin(c[i].zero, c[i].pole), b = fmax(c[i].zero, c[i].pole), lo, hi;
        est1(c[i].f, &lo, &hi);
        if (!(lo < a - 0.2 * (b - a) && hi > b + 0.2 * (b - a)))
            fail("the zero and the pole, with room, should be in the window", c[i].f, lo, hi);
        if (!(hi - lo < 12 * (b - a) + 10)) fail("window too wide", c[i].f, lo, hi);
    }
    /* no zero: the pole at -5 Log[2] with room for both branches */
    expect_contains("10/(1 - E^(-x/5)/2)", -8, 2);
    expect_contains("1/(x - 3)", -1, 7);
    expect_contains("x^2/(x^2 - 4)", -3, 3);
    expect_contains("(x^2 - 1)/(x^2 - 9)", -4, 4);
    expect_contains("(x^2 + 1)/(x - 3)", -0.5, 6.5);
    /* issue #350: a decimal inside the exponential; the 40-digit placement
     * now raises the body's machine numbers too (was {-0.6931525, -0.693138}) */
    expect_contains("E^x/(E^x - 0.5)", -3, 2);
    expect_within("E^x/(E^x - 0.5)", -30, 30);
    expect_contains("1/(1 - 0.5 E^(-x))", -3, 2);
    expect_contains("(10 E^(0.2 x))/(E^(0.2 x) - 0.5)", -8, 2);
    expect_within("(10 E^(0.2 x))/(E^(0.2 x) - 0.5)", -50, 50);
}

/* issue #351: a Floor-type step of wide steps is seen at the width of a step
 * (the steps nearest the origin are features); was a window of 10^-10. */
void test_wide_steps(void) {
    expect_contains("Floor[x/100]", -99, 99);
    expect_within("Floor[x/100]", -1000, 1000);
    expect_contains("Ceiling[x/400]", -399, 399);
    expect_within("Ceiling[x/400]", -4000, 4000);
    expect_contains("Round[x/50]", -75, 75);           /* unchanged */
    expect_within("Floor[x]", -3, 3);                   /* unchanged */
    expect_within("Floor[10 x]", -1, 1);                /* unchanged */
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
    /* quasi-periodic: two periods of the slower wave */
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

/* ---- Issues #337, #338, #341: machine artefacts and the scale of a curve ---- */

void test_rounding_noise_is_not_a_feature(void) {
    /* #337: removable singularities (f'' cancels to rounding noise) */
    expect_contains("(x^2 - 1)/(x + 1)", -1, 1);           /* the hole at -1, the zero at 1 */
    expect_within("(x^2 - 1)/(x + 1)", -5, 5);
    expect_contains("(x^2 - 1)/(x - 1)", -1, 1);
    expect_contains("(x^2 - 4)/(x - 2)", -2, 2);
    expect_within("(x^2 - 9)/(x - 3)", -12, 12);
    /* f'' tends to 0 far out, where its sampled sign is noise */
    expect_contains("(x^3 + 1)/(x^2 + 1)", -1, 3.7);
    expect_within("(x^3 + 1)/(x^2 + 1)", -20, 20);
    expect_contains("(x^4 + 1)/(x^3 + 2)", -1.3, 1.3);      /* the pole at -2^(1/3) */
    expect_within("(x^4 + 1)/(x^3 + 2)", -20, 20);
    expect_within("(x^7 + x^2 + 1)/(x^6 + x^2 + 1)", -10, 10);
    expect_within("x Sin[1/x]", -3, 3);                     /* an exact 0 of f' at 10^8 */
    expect_contains("x Sin[1/x]", -0.3, 0.3);
    /* ... and its rise toward the limit 1, which ended mid-way at +/-0.65: the
     * accumulating features no longer stop the widening when the curve at the
     * window end is farther from the limit than their amplitude */
    expect_contains("x Sin[1/x]", -1.2, 1.2);
    expect_within("x Sin[1/x]", -2, 2);                     /* the oscillation stays readable */
    expect_within("Sin[1/x]", -3, 3);                       /* its tail is no larger: unchanged */
    expect_within("Log[1 + E^(2 x)]", -20, 20);
}

void test_overflow_is_not_a_domain_end(void) {
    /* #338: an intermediate overflows or underflows, the value does not */
    expect_contains("7 (3/7)^x", -1, 1);
    expect_within("7 (3/7)^x", -50, 50);
    expect_contains("5 (2/5)^x", -1, 1);
    expect_within("5 (2/5)^x", -50, 50);
    expect_contains("Log[E^x]", -1, 1);
    expect_within("Log[E^x]", -50, 50);
    expect_within("Log[Cosh[x]]", -50, 50);
    expect_contains("Log[5 E^(0.02 x)]", -80.5, -80.4);     /* its only zero */
    expect_within("Log[5 E^(0.02 x)]", -200, 50);
    expect_window("E^(100 x)", -10, 10, 1e-12);            /* not trimmed at 7.1 */
    expect_contains("E^(1/x)", -0.5, 0.1);                  /* inflection -1/2, essential 0 */
    expect_within("E^(1/x)", -5, 5);
}

void test_scale_beyond_the_features(void) {
    /* #341: growth and decay toward a limit, from no feature or one */
    double lo, hi;
    est1("1000 1.05^x", &lo, &hi);
    if (!(lo <= -40 && hi >= 5 && lo >= -200)) fail("growth toward its limit 0", "1000 1.05^x", lo, hi);
    est1("20 + 70 E^(-0.05 x)", &lo, &hi);
    if (!(hi >= 50 && hi <= 200 && lo <= 0)) fail("cooling toward 20", "20 + 70 E^(-0.05 x)", lo, hi);
    est1("100 (1/2)^(x/5730)", &lo, &hi);
    if (!(hi >= 15000 && hi <= 100000)) fail("half-life decay", "100 (1/2)^(x/5730)", lo, hi);
    expect_contains("500/(1 + 49 E^(-0.03 x))", 40, 220);  /* both bends of the S */
    expect_within("500/(1 + 49 E^(-0.03 x))", -100, 400);
    expect_contains("100/(1 + 50 E^(-0.2 x))", 5, 35);
    expect_contains("1000/(1 + 9 E^(-0.5 x))", -5, 12);
    expect_contains("ArcTan[x/1000]", -3000, 3000);
    expect_within("ArcTan[x/1000]", -1e5, 1e5);
    expect_contains("Exp[-x^2]", -1.9, 1.9);                /* down to 2% of its top */
    /* the origin beside a narrow cluster */
    expect_contains("Sum[x^k/k!, {k, 0, 5}]", -2.2, 0);
    /* a half-line: more than the features next to the domain end */
    est1("x^x", &lo, &hi);
    if (!(lo == 0 && hi >= 0.99 && hi <= 3)) fail("x^x should reach x = 1", "x^x", lo, hi);
    est1("Log[x]", &lo, &hi);
    if (!(lo == 0 && hi >= 2.5 && hi <= 10)) fail("Log[x] beyond its zero", "Log[x]", lo, hi);
    /* the switching point of a Piecewise is a feature */
    expect_contains("Piecewise[{{0, x < 100}, {x - 100, x >= 100}}]", 99, 101);
    expect_within("Piecewise[{{0, x < 100}, {x - 100, x >= 100}}]", 50, 150);
    expect_contains("If[x < 3, x, 3]", 2.5, 3.5);
    /* quasi-periodic: two periods of the slower wave; an oscillation without
     * a period: at least two periods of its slowest wave */
    expect_window("Sin[x] + Sin[Sqrt[2] x]", -2 * M_PI, 2 * M_PI, 1e-9);
    expect_contains("x Sin[x]", -6.2, 6.2);
    /* a decaying envelope is followed; a steady or growing one is not */
    expect_contains("Exp[-x^2] Sin[10 x]", -1.2, 1.2);
    expect_within("Exp[-x^2] Sin[10 x]", -3, 3);
    expect_within("x + Sin[x]", -12, 12);
    expect_contains("E^(x/10) Sin[x]", -10, 6);
    /* an accumulating Solve family is not an unbounded one */
    expect_contains("Sin[1/x^2]", -0.8, 0.8);
    expect_within("Sin[1/x^2]", -3, 3);
    expect_contains("Clip[x, {-1, 1}]", -1.2, 1.2);
    expect_within("Clip[x, {-1, 1}]", -5, 5);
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

void test_several_curves_and_variables(void) {
    /* #342: where curves meet is a feature */
    double lo, hi;
    lo = eval_real("Plot`EstimatePlotRange[{x^2, 100 x}, x][[1]]");
    hi = eval_real("Plot`EstimatePlotRange[{x^2, 100 x}, x][[2]]");
    if (!(lo <= 0 && hi >= 100 && hi <= 300)) fail("intersections at 0 and 100", "{x^2, 100 x}", lo, hi);
    lo = eval_real("Plot`EstimatePlotRange[{2^x, 1000 x}][[1]]");
    hi = eval_real("Plot`EstimatePlotRange[{2^x, 1000 x}][[2]]");
    if (!(lo <= 0 && hi >= 13.8 && hi <= 50)) fail("intersections near 0 and 13.7", "{2^x, 1000 x}", lo, hi);
    /* two waves meet infinitely often: their own windows stand */
    assert_eval_eq("Plot`EstimatePlotRange[{Sin[x], Cos[x]}, x] == {-2 Pi, 2 Pi} // N", "True", 0);
    /* iterator variables are bound, not free */
    assert_eval_eq("Head[Plot`EstimatePlotRange[NSum[x^k/k!, {k, 0, 20}]]]", "List", 0);
    assert_eval_eq("Head[Plot`EstimatePlotRange[NIntegrate[E^(-s^2), {s, 0, x}]]]", "List", 0);
    assert_eval_eq("Head[Plot`EstimatePlotRange[Sum[x^k, {k, 0, 3}] + Module[{u = 2}, u x]]]", "List", 0);
    assert_eval_eq("Head[Quiet[Plot[NIntegrate[E^(-s^2), {s, 0, x}], PlotPoints -> 10, MaxRecursion -> 0]]]",
                   "Graphics", 0);
    /* a variable with a value is still the plot variable, as in Plot[f, {x, a, b}] */
    assert_eval_eq("x = 3; {Plot`EstimatePlotRange[x^2 - 4], x}", "{{-4.0, 4.0}, 3}", 0);
    assert_eval_eq("x = 3; Head[Plot[x^2 - 4]]", "Graphics", 0);
    assert_eval_eq("Clear[x]; Null", "Null", 0);
    /* a symbol whose value carries the variable is not it */
    assert_eval_eq("gg = Sin[w]; Plot`EstimatePlotRange[gg] == {-2 Pi, 2 Pi} // N", "True", 0);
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

void test_plot3d_oscillation_without_period(void) {
    /* #339 */
    expect2_within("Sin[x^2 + y^2]", -6, 6, -6, 6);
    expect2_contains("Sin[x^2 + y^2]", -2, 2, -2, 2);
    expect2_within("Cos[x^2 + y^2]", -6, 6, -6, 6);
    expect2_within("Cos[Sqrt[x^2 + y^2]]", -20, 20, -20, 20);
    expect2_contains("Cos[Sqrt[x^2 + y^2]]", -4, 4, -4, 4);
    expect2_within("Sin[Sqrt[x^2 + y^2]]/Sqrt[x^2 + y^2]", -20, 20, -20, 20);
    expect2_contains("Sin[Sqrt[x^2 + y^2]]/Sqrt[x^2 + y^2]", -4, 4, -4, 4);
    double tp = 2 * M_PI;
    expect2_within("Sin[Sqrt[2] x] Cos[x - y]", -tp - 1e-9, tp + 1e-9, -tp - 1e-9, tp + 1e-9);
    expect2_contains("Sin[Sqrt[2] x] Cos[x - y]", -4.4, 4.4, -tp + 1e-9, tp - 1e-9);
    expect2_within("Cos[x] + Cos[y] + Cos[Sqrt[2] (x + y)]", -7, 7, -7, 7);
    expect2_contains("Cos[x] + Cos[y] + Cos[Sqrt[2] (x + y)]", -4.4, 4.4, -4.4, 4.4);
    expect2_within("Sin[x] Cos[3 x - y] E^(-x^2/20)", -10, 10, -7, 7);
    expect2_contains("Sin[x] Cos[3 x - y] E^(-x^2/20)", -6, 6, -6, 6);
}

void test_plot3d_singular_point(void) {
    /* #340: a single singular point is a feature as in 1-D, and an even or
     * odd variable gets a symmetric window */
    static const char* bodies[] = { "x^2/(x^2 + y^2)", "y^2/(x^2 + y^2)", "(x^2 - y^2)/(x^2 + y^2)",
                                    "x y (x^2 - y^2)/(x^2 + y^2)", "1/(x^2 + y^2)", "x y/(x^2 + y^2)" };
    for (size_t i = 0; i < sizeof bodies / sizeof bodies[0]; i++) {
        double r[4];
        est2(bodies[i], r);
        if (!(r[1] - r[0] >= 2 && r[3] - r[2] >= 2)) fail("window at a singular point too small", bodies[i], r[0], r[1]);
        if (fabs(r[0] + r[1]) > 1e-9 || fabs(r[2] + r[3]) > 1e-9)
            fail("even/odd variable not symmetric", bodies[i], r[0], r[1]);
        if (!(r[1] - r[0] <= 40 && r[3] - r[2] <= 40)) fail("window at a singular point too wide", bodies[i], r[0], r[1]);
    }
}

void test_plot3d_degenerate_sections_and_scales(void) {
    /* the section through the origin vanishes: one through 1 instead */
    expect2_within("Sin[x] E^(-y^2)", -7, 7, -3, 3);
    expect2_contains("Sin[x] E^(-y^2)", -6, 6, -0.7, 0.7);
    /* a single feature borrows the other axis's scale */
    double r[4];
    est2("x^3 - 3 x y^2", r);
    if (!(fabs((r[1] - r[0]) - (r[3] - r[2])) < 1e-9 && r[1] - r[0] <= 10))
        fail("monkey saddle on a square", "x^3 - 3 x y^2", r[0], r[1]);
    expect2_within("y/(1 + x^2)", -3, 3, -3, 3);
    expect2_contains("y/(1 + x^2)", -0.6, 0.6, -0.6, 0.6);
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
    /* the 40-digit probes, the scale step, intersections, 3-D sections */
    assert_eval_leak_free("Plot`EstimatePlotRange[(x^2 - 1)/(x + 1), x]");
    assert_eval_leak_free("Plot`EstimatePlotRange[7 (3/7)^x, x]");
    assert_eval_leak_free("Plot`EstimatePlotRange[500/(1 + 49 E^(-0.03 x)), x]");
    assert_eval_leak_free("Plot`EstimatePlotRange[Exp[-x^2] Sin[10 x], x]");
    assert_eval_leak_free("Plot`EstimatePlotRange[{x^2, 100 x}, x]");
    assert_eval_leak_free("Plot3D`EstimatePlotRange[x^2/(x^2 + y^2), x, y]");
    assert_eval_leak_free("Plot3D`EstimatePlotRange[Sin[x^2 + y^2], x, y]");
}

/* ------------------------------------------------------------------ */
/* The feature routines (plotrange_features.c, plotrange_features2d.c) */
/* ------------------------------------------------------------------ */

#define PR "Plot`EstimatePlotRange`"
#define PR3 "Plot3D`EstimatePlotRange`"

static void expect_true(const char* e) { assert_eval_eq(e, "True", 0); }

/* near[r, v]: the routine's list r equals v to 1e-6 (both sorted) */
static void define_near(void) {
    assert_eval_eq("prNear[a_List, b_List] := Length[a] == Length[b] && "
                   "(Length[a] == 0 || Max[Abs[N[Flatten[a] - Flatten[b]]]] < 10^-6); "
                   "prNear[___] := False; Null", "Null", 0);
}

void test_routine_zeros(void) {
    define_near();
    expect_true("prNear[" PR "Zeros[x^2 - 2, x], {-Sqrt[2], Sqrt[2]}]");
    expect_true("prNear[" PR "Zeros[x^2 + 1, x], {}]");
    expect_true("prNear[" PR "Zeros[x^3 - 6 x^2 + 11 x - 6], {1, 2, 3}]");
    /* the hole at -1 is not a zero */
    expect_true("prNear[" PR "Zeros[(x^2 - 1)/(x + 1), x], {1}]");
    /* a list: the union */
    expect_true("prNear[" PR "Zeros[{x^2 - 1, x - 3}, x], {-1, 1, 3}]");
    /* infinite: a periodic family, and one accumulating at 0 */
    expect_true("With[{r = " PR "Zeros[Sin[x], x]}, r[\"Infinite\"] && Abs[r[\"Period\"] - Pi] < 10^-9 "
                "&& prNear[r[\"Points\"], {-2 Pi, -Pi, 0, Pi, 2 Pi}]]");
    expect_true("With[{r = " PR "Zeros[Sin[1/x], x]}, r[\"Infinite\"] && r[\"AccumulatesAt\"] == 0 "
                "&& Length[r[\"Points\"]] > 3]");
    /* a function free of x has none */
    expect_true("prNear[" PR "Zeros[3, x], {}]");
}

void test_routine_extrema(void) {
    define_near();
    expect_true("prNear[" PR "Extrema[x^3 - 3 x, x], {-1, 1}]");
    expect_true("prNear[" PR "Extrema[Abs[x - 1], x], {1}]");      /* a corner */
    expect_true("prNear[" PR "Extrema[x^3, x], {}]");               /* stationary, not an extremum */
    expect_true("prNear[" PR "Extrema[x^(2/3), x], {0}]");          /* the real-root reading */
    expect_true("prNear[" PR "Extrema[Exp[x], x], {}]");
    expect_true("With[{r = " PR "Extrema[Cos[x], x]}, r[\"Infinite\"] && Abs[r[\"Period\"] - Pi] < 10^-9]");
}

void test_routine_inflections(void) {
    define_near();
    expect_true("prNear[" PR "InflectionPoints[x^3, x], {0}]");
    expect_true("prNear[" PR "InflectionPoints[x^4, x], {}]");       /* f'' = 0 without a sign change */
    expect_true("prNear[" PR "InflectionPoints[x^3 - 3 x^2, x], {1}]");
    expect_true("prNear[" PR "InflectionPoints[1/x, x], {}]");       /* the change is across a pole */
    expect_true("With[{r = " PR "InflectionPoints[Sin[x], x]}, r[\"Infinite\"] && Abs[r[\"Period\"] - Pi] < 10^-9]");
}

void test_routine_cusps(void) {
    define_near();
    expect_true("prNear[" PR "Cusps[Abs[x - 1], x], {1}]");
    expect_true("prNear[" PR "Cusps[x^(2/3), x], {0}]");
    expect_true("prNear[" PR "Cusps[Max[x - 1, 0], x], {1}]");
    expect_true("prNear[" PR "Cusps[Sqrt[x], x], {}]");      /* a domain end, not a cusp */
    expect_true("prNear[" PR "Cusps[x^(1/3), x], {}]");      /* a vertical tangent, same slope sign */
    expect_true("prNear[" PR "Cusps[x^2, x], {}]");
    expect_true("prNear[" PR "Cusps[Abs[x^2 - 4], x], {-2, 2}]");
}

void test_routine_jumps(void) {
    define_near();
    expect_true("prNear[" PR "Jumps[UnitStep[x - 2], x], {2}]");
    expect_true("prNear[" PR "Jumps[Piecewise[{{x, x < 1}, {x + 2, x >= 1}}], x], {1}]");
    expect_true("prNear[" PR "Jumps[Tanh[100 x], x], {}]");    /* steep, but continuous */
    expect_true("prNear[" PR "Jumps[1/x, x], {}]");            /* a pole is not a jump */
    expect_true("With[{r = " PR "Jumps[Floor[x], x]}, r[\"Infinite\"] && Abs[r[\"Period\"] - 1] < 10^-9 "
                "&& prNear[r[\"Points\"], {-2, -1, 0, 1, 2}]]");
}

/* Functions defined by rules with conditions: with a symbolic x the
 * unconditional rule fires (prCj[x] is the constant 2), so the estimator
 * holds the call and reads the conditions from the rules. */
void test_conditional_definitions(void) {
    define_near();
    eval_real("prCj[x_ /; x < 370] := 1; prCj[x_] := 2; 0");
    eval_real("prCr[x_] := 1 /; x > 50; prCr[x_] := 0; 0");
    eval_real("prCl[x_] /; x < -30 := -1; prCl[x_] := 1; 0");
    eval_real("prCc[x_ /; 10 < x < 20] := 1; prCc[x_] := 0; 0");
    eval_real("prCk[x_ /; x^2 < 2] := 1 - x^2; prCk[x_] := -1; 0");
    expect_contains("prCj[x]", 360, 380);                /* the jump at 370, as Piecewise */
    expect_within("prCj[x]", 300, 450);
    expect_true("prNear[" PR "Jumps[prCj[x], x], {370}]");
    expect_true("prNear[" PR "Jumps[prCj[x - 100], x], {470}]");    /* the call's argument */
    expect_true("prNear[" PR "Jumps[prCr[x], x], {50}]");          /* f[x_] := r /; c */
    expect_true("prNear[" PR "Jumps[prCl[x], x], {-30}]");         /* f[x_] /; c := r */
    expect_true("prNear[" PR "Jumps[prCc[x], x], {10, 20}]");      /* a chained condition */
    expect_true("prNear[" PR "Jumps[prCk[x], x], {}]");            /* continuous at +-Sqrt[2] */
    expect_contains("prCk[x]", -1.5, 1.5);
    /* intersections: prCj[x] - x must not collapse to 2 - x (a false 2) */
    expect_true("prNear[" PR "Intersections[{prCj[x], x}, x], {1}]");
    /* 2-D: the same features as the UnitStep spelling, through the sections too */
    expect_true(PR3 "Jumps[prCj[x^2 + y^2], {x, y}] === " PR3 "Jumps[UnitStep[x^2 + y^2 - 370], {x, y}]");
    expect_true("Plot3D`EstimatePlotRange[prCj[x + y], x, y] === "
                "Plot3D`EstimatePlotRange[UnitStep[x + y - 370], x, y]");
}

void test_routine_domain_boundaries(void) {
    define_near();
    expect_true("prNear[" PR "DomainBoundaries[Sqrt[x - 1], x], {1}]");
    expect_true("prNear[" PR "DomainBoundaries[ArcSin[x], x], {-1, 1}]");
    expect_true("prNear[" PR "DomainBoundaries[Log[x], x], {0}]");
    expect_true("prNear[" PR "DomainBoundaries[Sqrt[x^2 - 4], x], {-2, 2}]");
    expect_true("prNear[" PR "DomainBoundaries[Log[x^2], x], {}]");   /* real on both sides */
    expect_true("prNear[" PR "DomainBoundaries[1/x, x], {}]");
}

void test_routine_vertical_asymptotes(void) {
    define_near();
    expect_true("prNear[" PR "VerticalAsymptotes[1/(x - 3), x], {3}]");
    expect_true("prNear[" PR "VerticalAsymptotes[Log[x], x], {0}]");
    expect_true("prNear[" PR "VerticalAsymptotes[E^(1/x), x], {0}]");
    expect_true("prNear[" PR "VerticalAsymptotes[(x^2 - 1)/(x + 1), x], {}]");   /* a hole */
    expect_true("prNear[" PR "VerticalAsymptotes[1/(x^2 - 1), x], {-1, 1}]");
    expect_true("With[{r = " PR "VerticalAsymptotes[Tan[x], x]}, r[\"Infinite\"] && Abs[r[\"Period\"] - Pi] < 10^-9 "
                "&& prNear[r[\"Points\"], {-3 Pi/2, -Pi/2, Pi/2, 3 Pi/2}]]");
    expect_true("TrueQ[" PR "VerticalAsymptotes[Gamma[x], x][\"Infinite\"]]");
}

void test_routine_holes(void) {
    define_near();
    expect_true("prNear[" PR "Holes[(x^2 - 1)/(x + 1), x], {-1}]");
    expect_true("prNear[" PR "Holes[Sin[x]/x, x], {0}]");
    expect_true("prNear[" PR "Holes[1/x, x], {}]");
    expect_true("prNear[" PR "Holes[x^2, x], {}]");
}

void test_routine_several_kinds(void) {
    /* one function with a hole, a pole, a domain end that is also its only zero
     * ((x - 1) + 1/(x - 2) has none) */
    define_near();
    const char* f = "((x^2 - 1)/(x + 1) + 1/(x - 2)) Sqrt[x + 5]";
    char buf[512];
    snprintf(buf, sizeof buf, "prNear[" PR "Holes[%s, x], {-1}]", f); expect_true(buf);
    snprintf(buf, sizeof buf, "prNear[" PR "VerticalAsymptotes[%s, x], {2}]", f); expect_true(buf);
    snprintf(buf, sizeof buf, "prNear[" PR "DomainBoundaries[%s, x], {-5}]", f); expect_true(buf);
    snprintf(buf, sizeof buf, "prNear[" PR "Zeros[%s, x], {-5}]", f);
    expect_true(buf);
}

void test_routine_horizontal_asymptotes_and_period(void) {
    define_near();
    expect_true("prNear[" PR "HorizontalAsymptotes[ArcTan[x], x], {-Pi/2, Pi/2}]");
    assert_eval_eq(PR "HorizontalAsymptotes[Exp[x], x]", "{0.0, Missing[\"Unbounded\"]}", 0);
    assert_eval_eq(PR "HorizontalAsymptotes[Sin[x], x]", "{Missing[\"Oscillating\"], Missing[\"Oscillating\"]}", 0);
    assert_eval_eq(PR "HorizontalAsymptotes[Log[x], x]", "{Missing[\"Undefined\"], Missing[\"Unbounded\"]}", 0);
    assert_eval_eq(PR "HorizontalAsymptotes[1/(1 + Exp[-x])]", "{0.0, 1.0}", 0);
    expect_true("Abs[" PR "Period[Sin[2 x], x] - Pi] < 10^-12");
    expect_true("MatchQ[" PR "Period[Sin[x] + Sin[Sqrt[2] x], x], Missing[\"QuasiPeriodic\", _Real]]");
    assert_eval_eq(PR "Period[x^2, x]", "None", 0);
    assert_eval_eq("Length[" PR "Period[{Sin[x], x}, x]]", "2", 0);
}

/* Plot`EstimatePlotRange`AsymptoticBehavior (plotrange_asymptotic.c):
 * prAB[f, side] is the side's {Kind, Leading, Asymptote, Oscillates}. */
#define PAB "Plot`EstimatePlotRange`AsymptoticBehavior"

static void ab_side(const char* f, const char* side, const char* expect) {
    char in[768];
    snprintf(in, sizeof in, "Values[" PAB "[%s, x][\"%s\"]] === %s", f, side, expect);
    assert_eval_eq(in, "True", 0);
}

void test_routine_asymptotic_behavior(void) {
    /* an oblique asymptote; the 1/x part is not the leading term */
    ab_side("x + 1/x", "Infinity", "{\"Linear\", x, x, False}");
    ab_side("x + 1/x", "-Infinity", "{\"Linear\", x, x, False}");
    ab_side("(x^2 + 1)/(x - 1)", "Infinity", "{\"Linear\", x, 1. + x, False}");
    ab_side("(x^2 + 1)/(x - 1)", "-Infinity", "{\"Linear\", x, 1. + x, False}");
    /* a finite limit, exact as the leading term, real as the asymptote */
    ab_side("(2 x^2 + 1)/x^2", "Infinity", "{\"Constant\", 2, 2., False}");
    ab_side("ArcTan[x]", "Infinity", "{\"Constant\", Pi/2, N[Pi/2], False}");
    ab_side("ArcTan[x]", "-Infinity", "{\"Constant\", -Pi/2, -N[Pi/2], False}");
    /* polynomial growth: the leading power */
    ab_side("x^3 - x", "Infinity", "{\"Polynomial\", x^3, None, False}");
    ab_side("x^3 - x", "-Infinity", "{\"Polynomial\", x^3, None, False}");
    ab_side("Sqrt[x]", "Infinity", "{\"Polynomial\", Sqrt[x], None, False}");
    /* exponential: the dominant summand */
    ab_side("E^x", "Infinity", "{\"Exponential\", E^x, None, False}");
    ab_side("E^x", "-Infinity", "{\"Constant\", 0, 0., False}");
    ab_side("E^x + x", "Infinity", "{\"Exponential\", E^x, None, False}");
    ab_side("E^x + x", "-Infinity", "{\"Linear\", x, x, False}");
    /* logarithmic, and a domain that ends before -Infinity */
    ab_side("Log[x]", "Infinity", "{\"Logarithmic\", Log[x], None, False}");
    ab_side("Log[x]", "-Infinity", "{\"Undefined\", Missing[\"Unknown\"], None, Missing[\"NotApplicable\"]}");
    ab_side("Sqrt[1 - x^2]", "Infinity", "{\"Undefined\", Missing[\"Unknown\"], None, Missing[\"NotApplicable\"]}");
    ab_side("Sqrt[1 - x^2]", "-Infinity", "{\"Undefined\", Missing[\"Unknown\"], None, Missing[\"NotApplicable\"]}");
    /* oscillation: bounded, decaying to a limit, growing */
    ab_side("Sin[x]", "Infinity", "{\"Oscillatory\", Missing[\"Unknown\"], None, True}");
    ab_side("Sin[x]", "-Infinity", "{\"Oscillatory\", Missing[\"Unknown\"], None, True}");
    /* (a damped or growing oscillation adds its envelope; a growing one's
     * leading term is the envelope) */
    ab_side("Sin[x]/x", "Infinity", "{\"Constant\", 0, 0., True, 1/x}");
    ab_side("Sin[x]/x", "-Infinity", "{\"Constant\", 0, 0., True, 1/x}");
    ab_side("x Sin[x]", "Infinity", "{\"OscillatoryUnbounded\", x, None, True, x}");
    ab_side("E^-x Sin[x]", "-Infinity", "{\"OscillatoryUnbounded\", E^-x, None, True, E^-x}");
    ab_side("E^(-x/10) Sin[x]", "-Infinity", "{\"OscillatoryUnbounded\", E^(-x/10), None, True, E^(-x/10)}");
    ab_side("E^(-x/10) Sin[x]", "Infinity", "{\"Constant\", 0, 0., True, E^(-x/10)}");
    ab_side("x + Sin[x]", "Infinity", "{\"Linear\", x, None, True}");
    /* the numeric route: a held conditional definition is never sent to Limit */
    assert_eval_eq("abG[x_ /; x > 0] := x + 1/x; abG[x_] := x - 1/x; Null", "Null", 0);
    expect_true("With[{r = " PAB "[abG[x], x]}, {r[\"Infinity\", \"Kind\"], r[\"-Infinity\", \"Kind\"]}] === "
                "{\"Linear\", \"Linear\"}");
    assert_eval_eq("Abs[Coefficient[" PAB "[abG[x], x][\"Infinity\", \"Asymptote\"], x] - 1] < 10^-6", "True", 0);
    /* forms: [f] uses the free variable, a list gives a list */
    assert_eval_eq(PAB "[x + 1/x] === " PAB "[x + 1/x, x]", "True", 0);
    assert_eval_eq("Length[" PAB "[{Sin[x], x}, x]]", "2", 0);
    expect_true("Keys[" PAB "[x^2, x][\"Infinity\"]] === {\"Kind\", \"Leading\", \"Asymptote\", \"Oscillates\"}");
    /* HorizontalAsymptotes reads the same answer */
    assert_eval_eq("With[{f = {ArcTan[x], (2 x^2 + 1)/x^2, Sin[x]/x, E^x}}, "
                   "Table[Plot`EstimatePlotRange`HorizontalAsymptotes[g, x][[2]] === "
                   "If[" PAB "[g, x][\"Infinity\", \"Kind\"] == \"Constant\", "
                   PAB "[g, x][\"Infinity\", \"Asymptote\"], Missing[\"Unbounded\"]], {g, f}]]",
                   "{True, True, True, True}", 0);
    expect_true("Plot`EstimatePlotRange`HorizontalAsymptotes[x Sin[x], x] === "
                "{Missing[\"Oscillating\"], Missing[\"Oscillating\"]}");
    assert_eval_leak_free(PAB "[(x^2 + 1)/(x - 1), x]");
    assert_eval_leak_free(PAB "[E^x + x, x]");
    assert_eval_leak_free(PAB "[x Sin[x], x]");
}

/* Plot`EstimatePlotRange`DampedOscillation and the damped-oscillation
 * window rule (plotrange_asymptotic.c, design §16). */
#define PDO "Plot`EstimatePlotRange`DampedOscillation"

/* pdo[f, side] = {PseudoPeriod, Envelope, Kind, Rate, Direction} with the
 * reals compared to 1e-6. */
static void do_side(const char* f, const char* side, const char* expect) {
    char in[1024];
    snprintf(in, sizeof in,
             "With[{d = " PDO "[%s, x][\"%s\"], e = %s}, AssociationQ[d] && "
             "Abs[d[\"PseudoPeriod\"] - e[[1]]] < 10^-6 && d[\"Envelope\"] === e[[2]] && "
             "d[\"Kind\"] === e[[3]] && Abs[d[\"Rate\"] - e[[4]]] < 10^-6 && d[\"Direction\"] === e[[5]]]",
             f, side, expect);
    assert_eval_eq(in, "True", 0);
}

void test_routine_damped_oscillation(void) {
    do_side("E^(-x/10) Sin[x]", "Infinity", "{2 Pi, E^(-x/10), \"Exponential\", 1/10, \"Decay\"}");
    do_side("E^(-x/10) Sin[x]", "-Infinity", "{2 Pi, E^(-x/10), \"Exponential\", 1/10, \"Growth\"}");
    do_side("E^(-x) Cos[5 x]", "Infinity", "{2 Pi/5, E^(-x), \"Exponential\", 1, \"Decay\"}");
    do_side("E^(-x) Cos[5 x]", "-Infinity", "{2 Pi/5, E^(-x), \"Exponential\", 1, \"Growth\"}");
    do_side("E^(-x^2) Cos[10 x]", "Infinity", "{Pi/5, E^(-x^2), \"Gaussian\", 1, \"Decay\"}");
    do_side("E^(-x^2) Cos[10 x]", "-Infinity", "{Pi/5, E^(-x^2), \"Gaussian\", 1, \"Decay\"}");
    do_side("E^(x/5) Sin[3 x]", "Infinity", "{2 Pi/3, E^(x/5), \"Exponential\", 1/5, \"Growth\"}");
    do_side("E^(x/5) Sin[3 x]", "-Infinity", "{2 Pi/3, E^(x/5), \"Exponential\", 1/5, \"Decay\"}");
    do_side("Sin[x]/x", "Infinity", "{2 Pi, 1/x, \"Algebraic\", 1, \"Decay\"}");
    do_side("E^(-Abs[x]) Sin[2 x]", "-Infinity", "{Pi, E^(-Abs[x]), \"Exponential\", 1, \"Decay\"}");
    do_side("E^(-x) (Sin[x] + Sin[2 x])", "Infinity", "{2 Pi, E^(-x), \"Exponential\", 1, \"Decay\"}");
    do_side("E^(-x/3) Cos[2 x] + 1", "Infinity", "{Pi, E^(-x/3), \"Exponential\", 1/3, \"Decay\"}");
    /* not an oscillation, not damped, not periodic */
    expect_true(PDO "[E^(-x), x] === <|\"-Infinity\" -> None, \"Infinity\" -> None|>");
    expect_true(PDO "[Sin[x], x] === <|\"-Infinity\" -> None, \"Infinity\" -> None|>");
    expect_true(PDO "[Sin[x^2], x] === <|\"-Infinity\" -> None, \"Infinity\" -> None|>");
    /* the numeric route: a sum of two damped waves, the slower decay wins */
    expect_true("With[{d = " PDO "[Exp[-x/10] Sin[x] + 0.1 E^(-x) Cos[x], x][\"Infinity\"]}, "
                "d[\"Envelope\"] === Missing[\"Unknown\"] && d[\"Kind\"] === \"Exponential\" && "
                "Abs[d[\"Rate\"] - 0.1] < 10^-3 && Abs[d[\"PseudoPeriod\"] - 2 Pi] < 10^-3]");
    /* forms */
    assert_eval_eq("Length[" PDO "[{Sin[x]/x, E^-x Sin[x]}, x]]", "2", 0);
    assert_eval_eq(PDO "[Sin[x]/x] === " PDO "[Sin[x]/x, x]", "True", 0);
    /* Gaussian damping: an infinite family spaced by half the pseudo-period,
     * not a list running into the underflow */
    expect_true("With[{e = Plot`EstimatePlotRange`Extrema[E^(-x^2) Cos[10 x], x]}, "
                "AssociationQ[e] && e[\"Infinite\"] && Abs[e[\"Period\"] - Pi/10] < 10^-9 && "
                "Max[Abs[e[\"Points\"]]] < 1]");
    /* the window rule */
    expect_window("E^(-x/10) Sin[x]", -6, 30, 1.01);
    expect_window("E^(-x) Cos[5 x]", -0.6, 3, 0.11);
    expect_window("E^(-x^2) Cos[10 x]", -1.8, 1.8, 0.11);
    expect_window("E^(x/5) Sin[3 x]", -15, 3, 0.6);
    expect_window("E^(-Abs[x]) Sin[2 x]", -3, 3, 0.6);
    expect_window("Sin[x]/x", -6.5, 6.5, 0.01);              /* algebraic: kept */
    expect_window("E^(-x)", -10, 10, 0.01);                  /* no oscillation */
    assert_eval_leak_free(PDO "[E^(-x/10) Sin[x], x]");
    assert_eval_leak_free(PDO "[Exp[-x/10] Sin[x] + 0.1 E^(-x) Cos[x], x]");
    assert_eval_leak_free("Plot`EstimatePlotRange[E^(-x^2) Cos[10 x], x]");
}

/* The windows that read the asymptotic behaviour: an oblique asymptote in
 * Plot, a parametric branch along its asymptote, the exact asymptotes of an
 * explicit graph in ContourPlot. */
void test_asymptote_windows(void) {
    define_near();
    /* Plot: the branches of Sqrt[x^2 - 4] shown until within 5% of y = +-x
     * (the window from the domain ends alone was {-4, 4}) */
    expect_true("prNear[Plot`EstimatePlotRange[Sqrt[x^2 - 4], x], {-6.5, 6.5}]");
    /* a rational function whose window already shows its oblique asymptote is unchanged */
    expect_true("prNear[Plot`EstimatePlotRange[(x^2 + 1)/(x - 1), x], {-2, 4}]");
    /* ParametricPlot: {1/t, t} is the curve x y == 1, given the same reach as ContourPlot */
    expect_true("prNear[ParametricPlot`EstimatePlotRange[{1/t, t}, t], {-4, 4}]");
    expect_true("prNear[ContourPlot`EstimatePlotRange[x y == 1, x, y], {{-4, 4}, {-4, 4}}]");
    /* ContourPlot: an asymptote too slow for the scan to settle by 10^8 */
    expect_true("ContourPlot`EstimatePlotRange`Asymptotes[y == x + 1/Log[x^2 + 2], {x, y}] === {y == 1. x}");
    expect_true("ContourPlot`EstimatePlotRange`Asymptotes[y == (x^2 + 1)/(x - 1), {x, y}] === {y == 1. + 1. x, x == 1.}");
    assert_eval_leak_free("ParametricPlot`EstimatePlotRange[{1/t, t}, t]");
    assert_eval_leak_free("Plot`EstimatePlotRange[Sqrt[x^2 - 4], x]");
}

void test_routine_intersections(void) {
    define_near();
    expect_true("prNear[" PR "Intersections[{x^2, 100 x}, x], {0, 100}]");
    expect_true("prNear[" PR "Intersections[{x, x + 1}, x], {}]");
    expect_true("prNear[" PR "Intersections[{x^2, 1, 4}], {-2, -1, 1, 2}]");
    expect_true("With[{r = " PR "Intersections[{Sin[x], Cos[x]}, x]}, r[\"Infinite\"] && Abs[r[\"Period\"] - Pi] < 10^-9]");
    /* issue #344: curves that stay close cancel to rounding noise in f - g
     * far out; the difference is read exact (Rationalize, Together) and every
     * crossing confirmed at 40 digits */
    expect_true("prNear[" PR "Intersections[{2 x, ((x + 0.1)^2 - x^2)/0.1}, x], {}]");
    expect_true("prNear[" PR "Intersections[{2 x, ((x + 1/10)^2 - x^2)/(1/10)}, x], {}]");
    expect_true("prNear[" PR "Intersections[{3 x^2, ((x + 0.1)^3 - x^3)/0.1}, x], {-1/30}]");
    expect_true("prNear[" PR "Intersections[{x, (x^3 + 1)/(x^2 + 1)}, x], {1}]");
    expect_true("prNear[" PR "Intersections[{x, x^2}, x], {0, 1}]");
}

/* Issue #352: curves that approach each other while they grow ({Cosh[x],
 * E^(-x)/2}, apart by E^x/2) cancel in g - h to machine 0s and noise sign
 * changes far out; 40 digits only move the noise, so a value is confirmed at
 * 20 more digits, and one cancelled at 150 digits too is no zero.  The window
 * was {-1100, 400}; real crossings of the family still count. */
void test_growing_close_curves(void) {
    define_near();
    expect_true("prNear[" PR "Intersections[{Cosh[x], E^(-x)/2}, x], {}]");
    expect_true("prNear[" PR "Intersections[{Sinh[x], -E^(-x)/2}, x], {}]");
    expect_true("prNear[" PR "Intersections[{Cosh[2 x], E^(-2 x)/2}, x], {}]");
    expect_true("prNear[" PR "Intersections[{Cosh[x] + 1, E^(-x)/2}, x], {}]");
    expect_true("prNear[" PR "Intersections[{3 Cosh[x], 3 E^(-x)/2 + 1}, x], {Log[2/3]}]");
    expect_true("prNear[" PR "Zeros[Cosh[x] - E^(-x)/2, x], {}]");
    expect_true("prNear[" PR "Zeros[Cosh[x] - E^(-x)/2 - 1, x], {Log[2]}]");
    static const char* const c[] = {
        "{Cosh[x], E^(-x)/2}", "{Sinh[x], -E^(-x)/2}", "{E^x/2, -E^(-x)/2, Sinh[x]}",
        "{Cosh[x], E^x/2}", "{E^x/2, Sinh[x]}",
    };
    for (size_t i = 0; i < sizeof c / sizeof c[0]; i++) {
        double lo, hi;
        est1(c[i], &lo, &hi);
        if (!(lo >= -20 && hi <= 20)) fail("window set by cancellation noise", c[i], lo, hi);
    }
    expect_contains("{3 Cosh[x], 3 E^(-x)/2 + 1}", -0.5, 0);   /* the crossing at Log[2/3] */
}

/* Issue #344: the window of curves that stay close is not set by rounding
 * noise in their difference (it was 10^8); real crossings still count. */
void test_close_curves_window(void) {
    static const char* const c[] = {
        "{2 x, ((x + 0.1)^2 - x^2)/0.1}", "{2 x, ((x + 1/10)^2 - x^2)/(1/10)}",
        "{3 x^2, ((x + 0.1)^3 - x^3)/0.1}", "{3 x^2 - 1, (((x + 0.1)^3 - (x + 0.1)) - (x^3 - x))/0.1}",
        "{x, (x^3 + 1)/(x^2 + 1)}", "{2 x, (2 x^7 + 5 x^2 + 4 x + 1)/(x^6 + 6 x^2 + 1)}",
    };
    for (size_t i = 0; i < sizeof c / sizeof c[0]; i++) {
        double lo, hi;
        est1(c[i], &lo, &hi);
        if (!(lo >= -100 && hi <= 100)) fail("window set by rounding noise", c[i], lo, hi);
    }
    expect_contains("{x, (x^3 + 1)/(x^2 + 1)}", 0.5, 1.5);   /* the crossing at 1 */
    expect_contains("{Sin[x], Cos[x]}", -6, 6);
    expect_contains("{x, x^2}", -0.5, 1.5);
}

void test_routine_curvature_regions(void) {
    define_near();
    /* the knee of 1 - Exp[-x] as drawn: one peak, inside the one high region */
    expect_true("With[{r = " PR "CurvatureRegions[1 - Exp[-x], x]}, Length[r[\"Peaks\"]] == 1 && "
                "Length[r[\"High\"]] == 1 && r[\"High\"][[1, 1]] <= r[\"Peaks\"][[1]] <= r[\"High\"][[1, 2]]]");
    /* Tanh[10 x]: the two bends, symmetric about 0 */
    expect_true("With[{p = " PR "CurvatureRegions[Tanh[10 x], x][\"Peaks\"]}, Length[p] == 2 && "
                "Abs[p[[1]] + p[[2]]] < 10^-6 && 0.05 < p[[2]] < 0.5]");
    /* a line: no high region, one low region covering the window */
    expect_true("With[{r = " PR "CurvatureRegions[2 x + 1, x]}, r[\"High\"] == {} && r[\"Peaks\"] == {} && "
                "prNear[r[\"Low\"], {Plot`EstimatePlotRange[2 x + 1, x]}]]");
    expect_true("prNear[" PR "CurvatureRegions[Sqrt[x^2 + 0.01], x][\"Peaks\"], {0}]");
    /* periodic: representatives in two periods */
    expect_true("With[{r = " PR "CurvatureRegions[Sin[x], x]}, r[\"Infinite\"] && Abs[r[\"Period\"] - 2 Pi] < 10^-9 "
                "&& prNear[r[\"Peaks\"], {-3 Pi/2, -Pi/2, Pi/2, 3 Pi/2}]]");
    /* the logistic curve, framed by its bends ({-6, 6}, the curvature source),
     * bends evenly: nothing stands three times above the median */
    assert_eval_eq(PR "CurvatureRegions[1/(1 + Exp[-x])][\"High\"]", "{}", 0);
    /* the curvature source: a bounded transition is framed by its bends */
    expect_true("prNear[Plot`EstimatePlotRange[Tanh[10 x], x], {-0.6, 0.6}]");
    expect_true("prNear[Plot`EstimatePlotRange[Erf[x], x], {-3.5, 3.5}]");
    /* and an exponential, whose bend is where the window cuts it, is not */
    expect_true("prNear[Plot`EstimatePlotRange[Exp[x], x], {-10, 10}]");
    expect_true("prNear[Plot`EstimatePlotRange[Sqrt[x], x], {0, 10}]");
}

void test_routine_2d(void) {
    define_near();
    assert_eval_eq(PR3 "CriticalPoints[x^2 - y^2, {x, y}]",
                   "<|\"Maxima\" -> {}, \"Minima\" -> {}, \"Saddles\" -> {{0.0, 0.0}}|>", 0);
    expect_true("With[{r = " PR3 "CriticalPoints[x^4 + y^4 - 4 x y]}, prNear[r[\"Minima\"], {{-1, -1}, {1, 1}}] "
                "&& prNear[r[\"Saddles\"], {{0, 0}}] && r[\"Maxima\"] == {}]");
    expect_true("With[{r = " PR3 "CriticalPoints[x^3 - 3 x + y^2, {x, y}]}, prNear[r[\"Minima\"], {{1, 0}}] "
                "&& prNear[r[\"Saddles\"], {{-1, 0}}]]");
    expect_true("TrueQ[" PR3 "CriticalPoints[Sin[x] Cos[2 y], {x, y}][\"Infinite\"]]");
    assert_eval_eq(PR3 "CriticalPoints[x + y, {x, y}]",
                   "<|\"Maxima\" -> {}, \"Minima\" -> {}, \"Saddles\" -> {}|>", 0);
    expect_true("prNear[" PR3 "SingularCurves[1/(x^2 + y^2 - 1), {x, y}], {{-1, 0}, {0, -1}, {0, 1}, {1, 0}}]");
    expect_true("prNear[" PR3 "SingularCurves[Log[x^2 + y^2], {x, y}], {{0, 0}}]");
    expect_true("prNear[" PR3 "ZeroCurves[x^2 + y^2 - 4, {x, y}], {{-2, 0}, {0, -2}, {0, 2}, {2, 0}}]");
    expect_true("TrueQ[" PR3 "ZeroCurves[x - y, {x, y}][\"Infinite\"]]");
    expect_true("prNear[" PR3 "DomainBoundaries[Sqrt[1 - x^2 - y^2], {x, y}], {{-1, 0}, {0, -1}, {0, 1}, {1, 0}}]");
    expect_true("prNear[" PR3 "Jumps[UnitStep[x^2 + y^2 - 1], {x, y}], {{-1, 0}, {0, -1}, {0, 1}, {1, 0}}]");
    expect_true(PR3 "Period[Sin[x] Cos[2 y], {x, y}] == {2 Pi, Pi} // N");
    assert_eval_eq(PR3 "Period[x^2 + y]", "{None, None}", 0);
    assert_eval_eq(PR3 "Symmetries[x^2/(x^2 + y^2)]", "{\"EvenX\", \"EvenY\"}", 0);
    assert_eval_eq(PR3 "Symmetries[x y]", "{\"OddX\", \"OddY\", \"Swap\"}", 0);
    expect_true("prNear[" PR3 "CurvatureRegions[Exp[-x^2 - y^2], {x, y}][\"Peaks\"], {{0, 0}}]");
    expect_true("With[{r = " PR3 "CurvatureRegions[x + 2 y, {x, y}]}, r[\"High\"] == {} && Length[r[\"Low\"]] == 1]");
    /* the call forms */
    assert_eval_eq("Quiet[" PR3 "ZeroCurves[x y, {x, x}]]", PR3 "ZeroCurves[x y, {x, x}]", 0);
    assert_eval_eq("Quiet[" PR "Zeros[a x + b]]", PR "Zeros[a x + b]", 0);
}

void test_routine_estimator_composition(void) {
    /* the estimator reads the routines' candidates: its windows still hold */
    assert_eval_eq("Plot`EstimatePlotRange[x^2 - 4, x]", "{-4.0, 4.0}", 0);
    assert_eval_leak_free(PR "Zeros[Sin[1/x], x]");
    assert_eval_leak_free(PR "Holes[(x^2 - 1)/(x + 1), x]");
    assert_eval_leak_free(PR "CurvatureRegions[Tanh[10 x], x]");
    assert_eval_leak_free(PR "Intersections[{x^2, 100 x}, x]");
    assert_eval_leak_free(PR3 "CriticalPoints[x^4 + y^4 - 4 x y, {x, y}]");
    assert_eval_leak_free(PR3 "CurvatureRegions[Exp[-x^2 - y^2], {x, y}]");
}

/* ------------------------------------------------------------------ */
/* ContourPlot, RegionPlot, ParametricPlot, PolarPlot (plotrange_curves.c) */
/* ------------------------------------------------------------------ */

#define PRC "ContourPlot`EstimatePlotRange"

void test_contour_function_form(void) {
    /* the level sets of a surface: the 2-D estimator outright */
    expect_true(PRC "[Sin[x] Sin[y], x, y] === Plot3D`EstimatePlotRange[Sin[x] Sin[y], x, y]");
    expect_true(PRC "[x^4 + y^4 - 4 x y, x, y] === Plot3D`EstimatePlotRange[x^4 + y^4 - 4 x y, x, y]");
    expect_true(PRC "[Exp[-x^2 - y^2]] === Plot3D`EstimatePlotRange[Exp[-x^2 - y^2], x, y]");
    expect_true(PRC "[Sin[u] + v^2] === Plot3D`EstimatePlotRange[Sin[u] + v^2, u, v]");
    /* the iterator-less forms plot over the estimate */
    expect_true("ContourPlot[Sin[x] Sin[y]] === With[{r = " PRC "[Sin[x] Sin[y], x, y]}, "
                "ContourPlot[Sin[x] Sin[y], {x, r[[1, 1]], r[[1, 2]]}, {y, r[[2, 1]], r[[2, 2]]}]]");
    expect_true("ContourPlot[x^2 - y^2, x, y, PlotPoints -> 15] === With[{r = " PRC "[x^2 - y^2, x, y]}, "
                "ContourPlot[x^2 - y^2, {x, r[[1, 1]], r[[1, 2]]}, {y, r[[2, 1]], r[[2, 2]]}, PlotPoints -> 15]]");
    assert_eval_eq("Quiet[ContourPlot[a x + b y]]", "ContourPlot[a x + b y]", 0);
    assert_eval_eq("Check[ContourPlot[a x + b y], $Failed]", "$Failed", 0);
    assert_eval_leak_free(PRC "[Sin[x] Sin[y], x, y]");
}

/* the window r (Flatten'ed {{x0, x1}, {y0, y1}}) contains / lies within the box */
static void expect_box(const char* call, double x0, double x1, double y0, double y1, bool contains) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "With[{r = Flatten[%s]}, Length[r] == 4 && %s]", call,
             contains ? "r[[1]] <= %.17g && r[[2]] >= %.17g && r[[3]] <= %.17g && r[[4]] >= %.17g"
                      : "r[[1]] >= %.17g && r[[2]] <= %.17g && r[[3]] >= %.17g && r[[4]] <= %.17g");
    char full[1400];
    snprintf(full, sizeof full, buf, x0, x1, y0, y1);
    double t0 = mth_mono_seconds();
    expect_true(full);
    if (mth_mono_seconds() - t0 > 4.0) { fprintf(stderr, "FAIL: %s over the time budget\n", call); abort(); }
}

void test_contour_implicit_curves(void) {
    define_near();
    /* a bounded curve: its extent with a 10% margin */
    expect_true("prNear[" PRC "[x^2 + y^2 == 1, x, y], {{-1.2, 1.2}, {-1.2, 1.2}}]");
    expect_true("prNear[" PRC "[x^2/9 + y^2 == 1, x, y], {{-4, 4}, {-1.2, 1.2}}]");
    expect_true("prNear[" PRC "[(x^2 + y^2)^2 == 2 (x^2 - y^2), x, y], {{-1.8, 1.8}, {-0.6, 0.6}}]");
    expect_true("prNear[" PRC "[(x - 100)^2 + y^2 == 1, x, y], {{98.5, 101.5}, {-1.5, 1.5}}]");
    expect_box(PRC "[x^2 + y^2 == 10^6, x, y]", -1000, 1000, -1000, 1000, true);
    expect_box(PRC "[x^2 + y^2 == 10^-6, x, y]", -0.01, 0.01, -0.01, 0.01, false);
    /* unbounded branches: shown until they come close to their asymptotes */
    expect_box(PRC "[x y == 1, x, y]", -3, 3, -3, 3, true);
    expect_box(PRC "[x y == 1, x, y]", -6, 6, -6, 6, false);
    /* the oval and the branch of an elliptic curve */
    expect_box(PRC "[y^2 == x^3 - x, x, y]", -1.05, 1.2, -0.65, 0.65, true);
    expect_box(PRC "[y^2 == x^3 - x, x, y]", -3, 3, -3, 3, false);
    /* periodic in x: two periods; y held by the strip */
    expect_true("prNear[" PRC "[y == Sin[x], x, y][[1]], {-2 Pi, 2 Pi}]");
    expect_box(PRC "[y == Sin[x], x, y]", -6, 6, -1, 1, true);
    expect_box(PRC "[y == Sin[x], x, y]", -7, 7, -2, 2, false);
    /* several curves: their intersections inside */
    expect_box(PRC "[{x^2 + y^2 == 4, y == x^2}, x, y]", -2, 2, -2, 2, true);
    expect_box(PRC "[x^3 + y^3 == 3 x y, x, y]", 0, 1.6, 0, 1.6, true);      /* the folium's loop */
    expect_box(PRC "[y == x^2]", -2, 2, 0, 4, true);                          /* the vertex's curvature */
    /* no real point: the default */
    expect_true("prNear[" PRC "[x^2 + y^2 == -1, x, y], {{-10, 10}, {-10, 10}}]");
    /* the iterator-less form plots over the estimate */
    expect_true("ContourPlot[x^2 + y^2 == 1] === With[{r = " PRC "[x^2 + y^2 == 1, x, y]}, "
                "ContourPlot[x^2 + y^2 == 1, {x, r[[1, 1]], r[[1, 2]]}, {y, r[[2, 1]], r[[2, 2]]}]]");
    expect_true("Head[ContourPlot[{x^2 + y^2 == 4, y == x^2}, ContourStyle -> Red]] === Graphics");
    assert_eval_leak_free(PRC "[x y == 1, x, y]");
    assert_eval_leak_free(PRC "[{x^2 + y^2 == 4, y == x^2}, x, y]");
}

/* ContourPlot does not draw a sign change across a pole as a curve
 * (contourplot.c: contour_pole_edges). */
static const char* CP_NEAR0 =
    "cpNear0[g_] := Count[Cases[g, Line[{{x1_, _}, {x2_, _}}] :> {x1, x2}, Infinity], "
    "{a_, b_} /; Abs[a] < 0.2 && Abs[b] < 0.2]; Null";

void test_contour_pole_crossings(void) {
    assert_eval_eq(CP_NEAR0, "Null", 0);
    assert_eval_eq("cpNear0[ContourPlot[y == x + 1/x, {x, -4, 4}, {y, -4, 4}]]", "0", 0);
    assert_eval_eq("cpNear0[ContourPlot[{y == x + 1/x, y == 5}, {x, -4, 4}, {y, -4, 4}]]", "0", 0);
    /* Tan's poles: the three branches only (each crossing x = +-Pi/2 used to draw a line) */
    expect_true("Max[Cases[ContourPlot[y == Tan[x], {x, -3, 3}, {y, -3, 3}], "
                "Line[{{x1_, _}, {x2_, _}}] /; Abs[Abs[x1] - Pi/2] < 0.05 && Abs[Abs[x2] - Pi/2] < 0.05 :> 1, "
                "Infinity], 0] == 0");
    /* a genuine curve keeps every segment; the branches beside the pole are drawn */
    expect_true("Length[Cases[ContourPlot[x^2 + y^2 == 1, {x, -2, 2}, {y, -2, 2}], Line[_], Infinity]] > 100");
    expect_true("Count[Cases[ContourPlot[y == x + 1/x, {x, -4, 4}, {y, -4, 4}], Line[{{x1_, y1_}, _}] :> y1, "
                "Infinity], v_ /; v > 3.5] > 0");
    assert_eval_leak_free("ContourPlot[y == x + 1/x, {x, -4, 4}, {y, -4, 4}]");
    assert_eval_leak_free("ContourPlot[1/x + y, {x, -3, 3}, {y, -3, 3}]");
}

void test_routine_contour(void) {
    define_near();
    expect_true("prNear[" PRC "`SingularPoints[(x^2 + y^2)^2 == 2 (x^2 - y^2), {x, y}], {{0, 0}}]");
    expect_true("prNear[" PRC "`SingularPoints[y^2 == x^3], {{0, 0}}]");               /* a cusp */
    expect_true("prNear[" PRC "`SingularPoints[x^2 + y^2 == 1, {x, y}], {}]");
    expect_true("With[{r = " PRC "`CurveExtremes[x^2 + y^2 == 1, {x, y}]}, prNear[r[\"XMin\"], {{-1, 0}}] && "
                "prNear[r[\"XMax\"], {{1, 0}}] && prNear[r[\"YMin\"], {{0, -1}}] && prNear[r[\"YMax\"], {{0, 1}}]]");
    expect_true("With[{r = " PRC "`CurveExtremes[y^2 == x^3 - x, {x, y}]}, prNear[r[\"XMin\"], {{-1, 0}, {1, 0}}] && "
                "prNear[r[\"XMax\"], {{0, 0}}] && prNear[r[\"YMax\"], {{-1/Sqrt[3], Sqrt[2/(3 Sqrt[3])]}}]]");
    expect_true("Sort[" PRC "`Asymptotes[x y == 1, {x, y}]] === Sort[{y == 0., x == 0.}]");
    expect_true("With[{a = " PRC "`Asymptotes[x^2 - y^2 == 1, {x, y}]}, Length[a] == 2 && "
                "Sort[Coefficient[a[[All, 2]], x]] == {-1., 1.}]");
    expect_true("With[{a = " PRC "`Asymptotes[y == (2 x^2 + 1)/(x - 1), {x, y}]}, "
                "MemberQ[a, x == 1.] && MemberQ[a, y == 2. + 2. x]]");           /* a branch beside a pole */
    expect_true("With[{a = " PRC "`Asymptotes[x^3 + y^3 == 3 x y, {x, y}]}, a === {y == -1. - 1. x}]");
    assert_eval_eq(PRC "`Asymptotes[y == x^2, {x, y}]", "{}", 0);                  /* a parabola: none */
    assert_eval_eq(PRC "`Asymptotes[x^2 + y^2 == 1, {x, y}]", "{}", 0);
    expect_true("prNear[" PRC "`Intersections[{x^2 + y^2 == 4, y == x^2}, {x, y}], "
                "{{-Sqrt[(Sqrt[17] - 1)/2], (Sqrt[17] - 1)/2}, {Sqrt[(Sqrt[17] - 1)/2], (Sqrt[17] - 1)/2}}]");
    expect_true("prNear[" PRC "`Intersections[{x + y == 1, x - y == 1}], {{1, 0}}]");
    assert_eval_leak_free(PRC "`Asymptotes[x^2 - y^2 == 1, {x, y}]");
    assert_eval_leak_free(PRC "`CurveExtremes[y^2 == x^3 - x, {x, y}]");
}

#define PRR "RegionPlot`EstimatePlotRange"

void test_region(void) {
    define_near();
    expect_true("prNear[" PRR "[x^2 + y^2 < 4, x, y], {{-2.4, 2.4}, {-2.4, 2.4}}]");
    expect_true("prNear[" PRR "[y > x^2 && y < 5, x, y], {{-2.8, 2.8}, {-0.6, 5.6}}]");
    expect_true("prNear[" PRR "[x > 0 && y > 0 && x + y < 1, x, y], {{-0.1, 1.1}, {-0.1, 1.1}}]");
    expect_true("prNear[" PRR "[(x - 50)^2 + (y - 50)^2 < 4, x, y], {{47.6, 52.4}, {47.6, 52.4}}]");
    expect_box(PRR "[{x^2 + y^2 < 1, (x - 3)^2 + y^2 < 1}, x, y]", -1, 4, -1, 1, true);
    /* unbounded regions: a finite window */
    expect_box(PRR "[x y > 1, x, y]", -3, 3, -3, 3, true);
    expect_box(PRR "[x y > 1, x, y]", -6, 6, -6, 6, false);
    expect_box(PRR "[x^2 + y^2 > 1, x, y]", -1.2, 1.2, -1.2, 1.2, true);
    expect_box(PRR "[x^2 < 1, x, y]", -1, 1, -1, 1, true);
    expect_true("prNear[" PRR "[x^2 + y^2 < -1, x, y], {{-10, 10}, {-10, 10}}]");   /* empty */
    assert_eval_eq(PRR "`Bounded[x^2 + y^2 < 4, {x, y}]", "True", 0);
    assert_eval_eq(PRR "`Bounded[x y > 1]", "False", 0);
    assert_eval_eq(PRR "`Bounded[x^2 < 1 && y == y, {x, y}]", "False", 0);
    assert_eval_eq(PRR "`Bounded[x^2 + y^2 < -1, {x, y}]", "True", 0);
    expect_true("RegionPlot[x^2 + y^2 < 4] === With[{r = " PRR "[x^2 + y^2 < 4, x, y]}, "
                "RegionPlot[x^2 + y^2 < 4, {x, r[[1, 1]], r[[1, 2]]}, {y, r[[2, 1]], r[[2, 2]]}]]");
    expect_true("Head[RegionPlot[x y > 1, x, y, PlotPoints -> 20]] === Graphics");
    assert_eval_eq("Quiet[RegionPlot[x + y + z > 0]]", "RegionPlot[x + y + z > 0]", 0);
    /* issue #353: a bounded region is shown whole -- no outlier dropped (the
     * bottom y = 0 of 0 < y < Sqrt[x] && x < 4 was cut, {1.905, 2.01}), and a
     * sharp corner on its boundary is kept (the 12.5-degree corner {2, 4} of
     * x^2 < y < 2 x fell between the 16 directions of the boundary test) */
    expect_box(PRR "[0 < y < Sqrt[x] && x < 4, x, y]", 0, 4, 0, 2, true);
    expect_box(PRR "[0 < y < Sqrt[x] && x < 4, x, y]", -1, 5, -1, 3, false);
    expect_box(PRR "[x^2 < y < 2 x, x, y]", 0, 2, 0, 4, true);
    expect_box(PRR "[x^2 < y < 2 x, x, y]", -1, 3, -1, 5, false);
    expect_box(PRR "[x^2 < y && y < 2 x, x, y]", 0, 2, 0, 4, true);
    expect_true("Check[RegionPlot[0 < y < Sqrt[x] && x < 4]; True, False]");   /* no Less::nord */
    assert_eval_leak_free(PRR "[y > x^2 && y < 5, x, y]");
    assert_eval_leak_free(PRR "`Bounded[x y > 1, {x, y}]");
}

#define PRP "ParametricPlot`EstimatePlotRange"

void test_parametric(void) {
    define_near();
    /* a closed curve: exactly one closing period */
    expect_true("prNear[" PRP "[{Cos[t], Sin[t]}, t], {0, 2 Pi}]");
    expect_true("prNear[" PRP "[{Cos[3 t], Sin[2 t]}, t], {0, 2 Pi}]");           /* the Lissajous closes */
    expect_true("prNear[" PRP "[{Cos[2 t], Sin[2 t]}, t], {0, Pi}]");
    expect_true("prNear[" PRP "[{Cos[t]^3, Sin[t]^3}], {0, 2 Pi}]");
    /* quasi-periodic: two periods of the slowest component */
    expect_true("prNear[" PRP "[{Cos[t], Sin[Sqrt[2] t]}, t], {0, 4 Pi}]");
    /* a lone feature: the curve's own scale about it */
    expect_true("With[{r = " PRP "[{t^2, t^3}, t]}, r[[1]] < 0 < r[[2]] && 1 <= r[[2]] <= 2 && r[[1]] == -r[[2]]]");
    expect_true("With[{r = " PRP "[{Sinh[t], Cosh[t]}, t]}, 1.5 <= r[[2]] <= 3 && r[[1]] == -r[[2]]]");
    /* the vertices (nearest points t = +-1) and the pole at 0 of {1/t, t} */
    expect_true("With[{r = " PRP "[{1/t, t}, t]}, r[[1]] <= -1 && r[[2]] >= 1 && r[[2]] <= 5]");
    /* infinitely many features: a few arches of the cycloid */
    expect_true("With[{r = " PRP "[{t - Sin[t], 1 - Cos[t]}, t]}, r[[1]] <= -2 Pi && r[[2]] >= 2 Pi && r[[2]] <= 20]");
    /* a spiral converging to the origin is followed inward */
    expect_true("With[{r = " PRP "[{Cos[t], Sin[t]} Exp[-t/10], t]}, r[[2]] >= 30 && r[[1]] >= -20]");
    /* a parameter domain end stops the interval */
    expect_true("" PRP "[{Sqrt[t], t}, t][[1]] == 0");
    /* a region: the 2-D window of each component, unioned */
    expect_true(PRP "[{r Cos[t], r Sin[t]}, r, t] === " PRP "[{r Cos[t], r Sin[t]}]");
    /* each point covered once: one closing period of the angle, and the radius
     * (whose sign change is the half-turn) restricted to r >= 0 */
    expect_true("prNear[" PRP "[{r Cos[t], r Sin[t]}, r, t], {{0, 10}, {0, 2 Pi}}]");
    expect_true("prNear[" PRP "[{r Cos[t], r Sin[t]}, t, r], {{0, 2 Pi}, {0, 10}}]");
    expect_true("prNear[" PRP "[{r Cos[2 t], r Sin[2 t]}, r, t], {{0, 10}, {0, Pi}}]");
    expect_true("prNear[" PRP "[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u]}, u, v], {{0, 2 Pi}, {0, 2 Pi}}]");
    /* a parameter whose negation is not the half-turn keeps its range */
    expect_true("prNear[" PRP "[{(1 + r) Cos[t], (1 + r) Sin[t]}, r, t], {{-11, 9}, {0, 2 Pi}}]");
    expect_true("prNear[" PRP "[{u, v}, u, v], {{-10, 10}, {-10, 10}}]");
    /* several curves: the hull */
    expect_true("prNear[" PRP "[{{Cos[t], Sin[t]}, {2 Cos[t], Sin[t]}}, t], {0, 2 Pi}]");
    /* the iterator-less forms plot over the estimate */
    expect_true("ParametricPlot[{Cos[3 t], Sin[2 t]}] === ParametricPlot[{Cos[3 t], Sin[2 t]}, {t, 0, 2 Pi}]");
    expect_true("ParametricPlot[{t^2, t^3}, t, PlotStyle -> Red] === With[{r = " PRP "[{t^2, t^3}, t]}, "
                "ParametricPlot[{t^2, t^3}, {t, r[[1]], r[[2]]}, PlotStyle -> Red]]");
    expect_true("Head[ParametricPlot[{r Cos[t], r Sin[t]}, r, t]] === Graphics");
    assert_eval_eq("Quiet[ParametricPlot[{a, b + c}]]", "ParametricPlot[{a, b + c}]", 0);
    assert_eval_leak_free(PRP "[{t - Sin[t], 1 - Cos[t]}, t]");
    assert_eval_leak_free(PRP "[{Sqrt[t], t}, t]");
    assert_eval_leak_free(PRP "[{r Cos[t], r Sin[t]}, r, t]");
}

/* ParametricPlot breaks a curve at the poles of its components and trims
 * their runaway tails from the band it shows, as Plot trims its y-band
 * (parametricplot.c: plot_pole_exclusions, plot_band_trim). */
void test_parametric_pole_clipping(void) {
    define_near();
    expect_true("With[{r = First[Cases[ParametricPlot[{1/t, t}], (PlotRange -> v_) :> v, Infinity]]}, "
                "r[[2]] == {-4., 4.} && 2 < r[[1, 2]] < 4 && r[[1, 1]] == -r[[1, 2]]]");
    /* the pole is a gap: two Lines, not one stroke across the picture */
    expect_true("Count[ParametricPlot[{1/t, t}, {t, -2, 2}], _Line, Infinity] == 2");
    /* the y side is the curve's full extent; the x side is clipped */
    expect_true("With[{r = First[Cases[ParametricPlot[{1/t, t}, {t, -2, 2}], (PlotRange -> v_) :> v, Infinity]]}, "
                "r[[2]] == {-2., 2.} && 2 < r[[1, 2]] < 10]");
    /* an explicit PlotRange, or a curve without poles, is left alone */
    expect_true("Cases[ParametricPlot[{1/t, t}, {t, -2, 2}, PlotRange -> All], (PlotRange -> v_) :> v, Infinity] === {All}");
    expect_true("Cases[ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}], (PlotRange -> _), Infinity] === {}");
    /* PolarPlot delegates: the asymptotic directions of Tan are clipped */
    expect_true("With[{r = First[Cases[PolarPlot[Tan[t], {t, 0, 2 Pi}], (PlotRange -> v_) :> v, Infinity]]}, "
                "Max[Abs[r[[1]]]] <= 1.01 && Max[Abs[r[[2]]]] < 20]");
    assert_eval_leak_free("ParametricPlot[{1/t, t}, {t, -2, 2}]");
    assert_eval_leak_free("PolarPlot[Tan[t], {t, 0, 2 Pi}]");
}

void test_routine_parametric(void) {
    define_near();
    expect_true("Abs[" PRP "`ClosingPeriod[{Cos[3 t], Sin[2 t]}, t] - 2 Pi] < 10^-12");
    expect_true("Abs[" PRP "`ClosingPeriod[{Cos[2 t], Sin[2 t]}] - Pi] < 10^-12");
    expect_true("MatchQ[" PRP "`ClosingPeriod[{Cos[t], Sin[Sqrt[2] t]}, t], Missing[\"QuasiPeriodic\", _Real]]");
    assert_eval_eq(PRP "`ClosingPeriod[{t, t^2}, t]", "None", 0);
    expect_true("prNear[" PRP "`Cusps[{t^2, t^3}, t], {0}]");
    expect_true("prNear[" PRP "`Cusps[{Cos[t]^3, Sin[t]^3}, t], {0, Pi/2, Pi, 3 Pi/2}]");   /* one period */
    expect_true("With[{r = " PRP "`Cusps[{t - Sin[t], 1 - Cos[t]}, t]}, r[\"Infinite\"] && "
                "Abs[r[\"Period\"] - 2 Pi] < 10^-9 && MemberQ[Round[r[\"Points\"], 10^-9], 0]]");
    expect_true("prNear[" PRP "`Cusps[{Cos[t], Sin[t]}, t], {}]");
    expect_true("prNear[" PRP "`SelfIntersections[{t^2 - 1, t^3 - t}, t], {{-1, 1}}]");   /* the node */
    expect_true("prNear[" PRP "`SelfIntersections[{Cos[t], Sin[t]}, t], {}]");
    expect_true("With[{p = " PRP "`SelfIntersections[{Cos[3 t], Sin[2 t]}, t]}, Length[p] == 7 && "
                "Max[Abs[(Cos[3 #[[1]]] - Cos[3 #[[2]]]) & /@ p]] < 10^-9 && "
                "Max[Abs[(Sin[2 #[[1]]] - Sin[2 #[[2]]]) & /@ p]] < 10^-9 && And @@ (0 <= #[[1]] < #[[2]] < 2 Pi & /@ p)]");
    assert_eval_leak_free(PRP "`SelfIntersections[{Cos[3 t], Sin[2 t]}, t]");
    assert_eval_leak_free(PRP "`Cusps[{t - Sin[t], 1 - Cos[t]}, t]");
}

#define PRQ "PolarPlot`EstimatePlotRange"

void test_polar(void) {
    define_near();
    /* a closed curve: exactly one closing angle */
    expect_true("prNear[" PRQ "[1 + Cos[t], t], {0, 2 Pi}]");
    expect_true("prNear[" PRQ "[Cos[3 t], t], {0, Pi}]");
    expect_true("prNear[" PRQ "[Cos[2 t], t], {0, 2 Pi}]");
    expect_true("prNear[" PRQ "[Cos[5 t/3], t], {0, 3 Pi}]");      /* p q odd: q Pi */
    expect_true("prNear[" PRQ "[Sqrt[Cos[2 t]], t], {0, 2 Pi}]");  /* domain ends inside */
    expect_true("prNear[" PRQ "[2, t], {0, 2 Pi}]");               /* a circle */
    /* issue #353: an iterator-less constant radius is a circle, one turn
     * (was PolarPlot::novar) */
    expect_true("With[{b = PlotRange[PolarPlot[2]]}, Abs[b[[1, 1]] + 2] < 0.01 && Abs[b[[1, 2]] - 2] < 0.01 "
                "&& Abs[b[[2, 1]] + 2] < 0.01 && Abs[b[[2, 2]] - 2] < 0.01]");
    expect_true("Head[PolarPlot[{1, 2}]] === Graphics");
    /* one asymptotic direction: moved to the ends and cut there */
    expect_true("With[{r = " PRQ "[1/Cos[t], t]}, -Pi/2 < r[[1]] < -1.2 && r[[2]] == -r[[1]]]");
    expect_true("With[{r = " PRQ "[2/(1 - Cos[t]), t]}, 0 < r[[1]] < 1 && 2 Pi - 1 < r[[2]] < 2 Pi]");
    /* several asymptotic directions per closing angle: the first pole at the
     * ends, cut there; the others inside, broken and clipped by the plotter */
    expect_true("With[{r = " PRQ "[Tan[t], t]}, r[[1]] > -3 Pi/2 && r[[2]] < Pi/2 && "
                "Abs[r[[2]] - r[[1]] - 2 Pi] < 0.5 && Abs[Tan[r[[1]]]] < 6 && Abs[Tan[r[[2]]]] < 6]");
    expect_true("With[{r = " PRQ "[1/(1 + 2 Cos[t]), t]}, Abs[r[[2]] - r[[1]] - 2 Pi] < 1 && "
                "Abs[1/(1 + 2 Cos[r[[1]]])] < 10 && Abs[1/(1 + 2 Cos[r[[2]]])] < 10]");
    expect_true("With[{r = " PRQ "[1/Sin[2 t], t]}, 0 < r[[1]] < 0.2 && 2 Pi - 0.2 < r[[2]] < 2 Pi]");
    expect_true("With[{b = First[Cases[PolarPlot[Tan[t]], (PlotRange -> v_) :> v, Infinity]]}, "
                "Max[Abs[b[[1]]]] <= 1.01 && Max[Abs[b[[2]]]] < 10]");
    /* not periodic: three turns from the lone feature */
    expect_true("prNear[" PRQ "[t, t], {0, 6 Pi}]");
    /* never closing: two turns of the slowest wave */
    expect_true("prNear[" PRQ "[Cos[Sqrt[2] t], t], {0, 4 Pi}]");
    /* several radii: the hull */
    expect_true("prNear[" PRQ "[{1, Cos[3 t]}, t], {0, 2 Pi}]");
    /* the iterator-less forms */
    expect_true("PolarPlot[Cos[3 t]] === PolarPlot[Cos[3 t], {t, 0, Pi}]");
    expect_true("PolarPlot[1 + Cos[u], u, PlotStyle -> Red] === PolarPlot[1 + Cos[u], {u, 0, 2 Pi}, PlotStyle -> Red]");
    assert_eval_eq("Quiet[PolarPlot[a + b]]", "PolarPlot[a + b]", 0);
    assert_eval_leak_free(PRQ "[1/Cos[t], t]");
    assert_eval_leak_free(PRQ "[Cos[5 t/3], t]");
    assert_eval_leak_free(PRQ "[Tan[t], t]");
}

void test_routine_polar(void) {
    define_near();
    expect_true("prNear[" PRQ "`ClosingAngle[{Cos[3 t], Cos[2 t], Cos[5 t/3], 1 + Cos[t], 1/Cos[t], Sin[t]}, t], "
                "{Pi, 2 Pi, 3 Pi, 2 Pi, Pi, Pi}]");
    assert_eval_eq(PRQ "`ClosingAngle[t, t]", "None", 0);
    expect_true("MatchQ[" PRQ "`ClosingAngle[Cos[Sqrt[2] t], t], Missing[\"QuasiPeriodic\", _Real]]");
    expect_true("prNear[" PRQ "`OriginPassages[1 + Cos[t], t], {Pi}]");
    expect_true("prNear[" PRQ "`OriginPassages[Cos[3 t]], {Pi/6, Pi/2, 5 Pi/6}]");
    expect_true("prNear[" PRQ "`OriginPassages[t, t], {0}]");
    expect_true("prNear[" PRQ "`OriginPassages[2, t], {}]");
    expect_true("With[{r = " PRQ "`OriginPassages[t Sin[t], t]}, r[\"Infinite\"] && Abs[r[\"Period\"] - Pi] < 10^-9]");
    assert_eval_leak_free(PRQ "`OriginPassages[Cos[3 t], t]");
}

/* Issue #345: an expression that applies an InterpolatingFunction to the
 * variable (an NDSolve solution, an Interpolation) is shown on its domain,
 * read from the object; an affine argument maps it back, several domains
 * intersect (their hull when disjoint), a non-affine argument is skipped. */
void test_interpolating_domain(void) {
    define_near();
    assert_eval_eq("prS1 = NDSolve[{y'[x] == -y[x], y[0] == 1}, y, {x, 0, 10}]; "
                   "prS2 = NDSolve[{y'[x] == y[x] (1 - y[x]), y[0] == 1/10}, y, {x, 0, 10}]; "
                   "prS3 = NDSolve[{y''[x] == -y[x], y[0] == 1, y'[0] == 0}, y, {x, 0, 12}]; "
                   "prS4 = NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, {x, y}, {t, 0, 7}]; "
                   "prF2 = Interpolation[Flatten[Table[{{i, j}, i + j^2}, {i, 0, 4}, {j, -1, 3}], 1]]; Null",
                   "Null", 0);
    expect_true("prNear[Plot`EstimatePlotRange[y[x] /. prS1[[1]], x], {0, 10}]");
    expect_true("prNear[Plot`EstimatePlotRange[y[x] /. prS2[[1]], x], {0, 10}]");
    expect_true("prNear[Plot`EstimatePlotRange[y[x] /. prS3[[1]], x], {0, 12}]");
    expect_true("prNear[Plot`EstimatePlotRange[Interpolation[Table[{k, k^2}, {k, 2, 10}]][x], x], {2, 10}]");
    expect_true("prNear[Plot`EstimatePlotRange[(y[x]^2 + 1) /. prS1[[1]], x], {0, 10}]");
    expect_true("prNear[Plot`EstimatePlotRange[y'[x] /. prS3[[1]], x], {0, 12}]");
    expect_true("prNear[Plot`EstimatePlotRange[{y[x] /. prS1[[1]], y[x] /. prS3[[1]]}, x], {0, 10}]");
    expect_true("prNear[Plot`EstimatePlotRange[y[2 x] /. prS1[[1]], x], {0, 5}]");
    expect_true("prNear[Plot`EstimatePlotRange[y[x - 3] /. prS3[[1]], x], {3, 15}]");
    expect_true("prNear[Plot`EstimatePlotRange[(y[x] /. prS1[[1]]) + (y[x - 20] /. prS1[[1]]), x], {0, 30}]");
    expect_true("prNear[ParametricPlot`EstimatePlotRange[{x[t], y[t]} /. prS4[[1]], t], {0, 7}]");
    expect_true("prNear[Plot3D`EstimatePlotRange[prF2[x, y], x, y], {{0, 4}, {-1, 3}}]");
    expect_true("prNear[ContourPlot`EstimatePlotRange[prF2[x, y], x, y], {{0, 4}, {-1, 3}}]");
    /* y[x^2]: not affine, the usual estimate (sane, not the domain) */
    double lo, hi;
    est1("y[x^2] /. prS1[[1]]", &lo, &hi);
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_polynomials);
    TEST(test_rational_functions);
    TEST(test_pole_with_finite_limit);
    TEST(test_periodic);
    TEST(test_cusps);
    TEST(test_exponentials);
    TEST(test_domains);
    TEST(test_jumps);
    TEST(test_infinitely_many_features);
    TEST(test_rounding_noise_is_not_a_feature);
    TEST(test_overflow_is_not_a_domain_end);
    TEST(test_scale_beyond_the_features);
    TEST(test_safeguard_constants_and_undefined);
    TEST(test_safeguard_scales);
    TEST(test_safeguard_far_features);
    TEST(test_safeguard_single_point);
    TEST(test_safeguard_defined_fraction);
    TEST(test_no_messages_leak);
    TEST(test_api_forms);
    TEST(test_several_curves_and_variables);
    TEST(test_plot_without_iterator);
    TEST(test_plot3d_critical_points);
    TEST(test_plot3d_curves_and_domains);
    TEST(test_plot3d_periodic_and_anisotropic);
    TEST(test_plot3d_oscillation_without_period);
    TEST(test_plot3d_singular_point);
    TEST(test_plot3d_degenerate_sections_and_scales);
    TEST(test_plot3d_safeguards);
    TEST(test_plot3d_api_and_integration);
    TEST(test_budget);
    TEST(test_no_leaks);
    TEST(test_routine_zeros);
    TEST(test_routine_extrema);
    TEST(test_routine_inflections);
    TEST(test_routine_cusps);
    TEST(test_routine_jumps);
    TEST(test_wide_steps);
    TEST(test_conditional_definitions);
    TEST(test_routine_domain_boundaries);
    TEST(test_routine_vertical_asymptotes);
    TEST(test_routine_holes);
    TEST(test_routine_several_kinds);
    TEST(test_routine_horizontal_asymptotes_and_period);
    TEST(test_routine_asymptotic_behavior);
    TEST(test_routine_damped_oscillation);
    TEST(test_asymptote_windows);
    TEST(test_routine_intersections);
    TEST(test_close_curves_window);
    TEST(test_growing_close_curves);
    TEST(test_routine_curvature_regions);
    TEST(test_routine_2d);
    TEST(test_routine_estimator_composition);
    TEST(test_contour_function_form);
    TEST(test_contour_implicit_curves);
    TEST(test_routine_contour);
    TEST(test_contour_pole_crossings);
    TEST(test_region);
    TEST(test_parametric);
    TEST(test_parametric_pole_clipping);
    TEST(test_routine_parametric);
    TEST(test_polar);
    TEST(test_routine_polar);
    TEST(test_interpolating_domain);

    printf("All plot range tests passed!\n");
    symtab_clear();
    return 0;
}
