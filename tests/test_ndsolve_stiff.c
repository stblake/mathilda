/* NDSolve stiff and multistep solvers (src/numerical_calculus/ndsolve_stiff*.c,
 * ndsolve_irk*.c, ndsolve_bdf.c, ndsolve_adams.c, ndsolve_linimp.c).
 *
 * Oracles are literals: the Hairer/Mazzia IVP test-set reference values
 * (Robertson, HIRES, Oregonator), scipy Radau at rtol = atol = 1e-13 checked
 * against 1e-12 (Van der Pol), closed forms, and the reference's exact
 * implicit Runge-Kutta tableaux.  Checks are on accuracy and on work counts
 * (Internal`NDSolveStatistics[]), never on wall time.
 *
 * Run: ./ndsolve_stiff_tests  (exit status = number of failed checks) */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "test_utils.h"
#include "parse.h"
#include "print.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

static int failures = 0;

static bool eval_double(const char* input, double* out) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    bool ok = false;
    if (r) {
        if (r->type == EXPR_REAL)         { *out = r->data.real; ok = true; }
        else if (r->type == EXPR_INTEGER) { *out = (double)r->data.integer; ok = true; }
#ifdef USE_MPFR
        else if (r->type == EXPR_MPFR)    { *out = mpfr_get_d(r->data.mpfr, MPFR_RNDN); ok = true; }
#endif
    }
    expr_free(e); expr_free(r);
    return ok;
}

static void run(const char* input) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    expr_free(e); expr_free(r);
}

static bool eval_true(const char* input) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    expr_free(e); expr_free(r);
    return ok;
}

/* |value - expected| <= tol */
static void check_close(const char* label, const char* input, double expected, double tol) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric [%s]\n", label, input); failures++; return; }
    if (!(fabs(v - expected) <= tol)) {
        printf("FAIL: %s -> %.12g (expected %.12g, |err| = %.2e, tol %.1e)\n", label, v, expected, fabs(v - expected), tol);
        failures++;
    } else printf("ok:   %-58s %.10g (|err| %.1e)\n", label, v, fabs(v - expected));
}

/* |value / expected - 1| <= rtol */
static void check_rel(const char* label, const char* input, double expected, double rtol) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric [%s]\n", label, input); failures++; return; }
    double r = fabs(v / expected - 1.0);
    if (!(r <= rtol)) {
        printf("FAIL: %s -> %.12g (expected %.12g, rel err %.2e, tol %.1e)\n", label, v, expected, r, rtol);
        failures++;
    } else printf("ok:   %-58s %.10g (rel %.1e)\n", label, v, r);
}

static void check_range(const char* label, const char* input, double lo, double hi) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric [%s]\n", label, input); failures++; return; }
    if (!(v >= lo && v <= hi)) { printf("FAIL: %s -> %.6g (expected in [%.6g, %.6g])\n", label, v, lo, hi); failures++; }
    else printf("ok:   %-58s %.6g in [%.3g, %.3g]\n", label, v, lo, hi);
}

static void check_true(const char* label, const char* input) {
    if (eval_true(input)) printf("ok:   %s\n", label);
    else { printf("FAIL: %s [%s]\n", label, input); failures++; }
}

#define ROBER "{y1'[t] == -0.04 y1[t] + 10^4 y2[t] y3[t], " \
              "y2'[t] == 0.04 y1[t] - 10^4 y2[t] y3[t] - 3*10^7 y2[t]^2, " \
              "y3'[t] == 3*10^7 y2[t]^2, y1[0] == 1, y2[0] == 0, y3[0] == 0}"
#define VDP6 "{x1'[t] == x2[t], x2'[t] == ((1 - x1[t]^2) x2[t] - x1[t])/10^-6, x1[0] == 2, x2[0] == -0.66}"
#define HIRES "{h1'[t] == -1.71 h1[t] + 0.43 h2[t] + 8.32 h3[t] + 0.0007, h2'[t] == 1.71 h1[t] - 8.75 h2[t], " \
    "h3'[t] == -10.03 h3[t] + 0.43 h4[t] + 0.035 h5[t], h4'[t] == 8.32 h2[t] + 1.71 h3[t] - 1.12 h4[t], " \
    "h5'[t] == -1.745 h5[t] + 0.43 h6[t] + 0.43 h7[t], " \
    "h6'[t] == -280 h6[t] h8[t] + 0.69 h4[t] + 1.71 h5[t] - 0.43 h6[t] + 0.69 h7[t], " \
    "h7'[t] == 280 h6[t] h8[t] - 1.81 h7[t], h8'[t] == -280 h6[t] h8[t] + 1.81 h7[t], " \
    "h1[0] == 1, h2[0] == 0, h3[0] == 0, h4[0] == 0, h5[0] == 0, h6[0] == 0, h7[0] == 0, h8[0] == 0.0057}"
#define OREGO "{o1'[t] == 77.27 (o2[t] + o1[t] (1 - 8.375*^-6 o1[t] - o2[t])), " \
    "o2'[t] == (o3[t] - (1 + o1[t]) o2[t])/77.27, o3'[t] == 0.161 (o1[t] - o3[t]), o1[0] == 1, o2[0] == 2, o3[0] == 3}"

/* Robertson to 10^11 (literature reference values): every stiff method, the
 * dense output at the end point (it was garbage when the Taylor node
 * derivatives of a stiff solution were used), positivity of y2 along the
 * solution, and work counts near scipy's (Radau 163 steps / 1329 f at
 * rtol 1e-4; BDF 413 / 1126). */
static void test_robertson(void) {
    static const char* methods[] = {
        "\"Radau\"", "\"BDF\"", "\"NDF\"", "\"LSODA\"", "\"VODE\"", "Automatic", "\"StiffnessSwitching\"",
        "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}",
        "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaRadauIIACoefficients\", \"DifferenceOrder\" -> 9}",
        "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaLobattoIIICCoefficients\", \"DifferenceOrder\" -> 6}",
    };
    char buf[2048], lab[256];
    for (size_t k = 0; k < sizeof(methods) / sizeof(methods[0]); k++) {
        snprintf(buf, sizeof(buf), "rs = NDSolve[" ROBER ", {y1, y2, y3}, {t, 0, 10^11}, Method -> %s, "
                 "PrecisionGoal -> 6, AccuracyGoal -> 12]; rf = {y1, y2, y3} /. First[rs];", methods[k]);
        run(buf);
        snprintf(lab, sizeof(lab), "Robertson %s y1(1e11)", methods[k]);
        check_rel(lab, "rf[[1]][10^11]", 0.2083340149701255e-07, 5e-4);
        snprintf(lab, sizeof(lab), "Robertson %s y2(1e11)", methods[k]);
        check_rel(lab, "rf[[2]][10^11]", 0.8333360770334713e-13, 5e-4);
        snprintf(lab, sizeof(lab), "Robertson %s y3(1e11)", methods[k]);
        check_close(lab, "rf[[3]][10^11]", 0.9999999791665050, 1e-9);
        snprintf(lab, sizeof(lab), "Robertson %s min y2 >= -atol on a log grid", methods[k]);
        check_range(lab, "Min[rf[[2]] /@ (10.^Range[-6, 11, 0.25])]", -1e-12, 1.0);   /* >= -atol */
        snprintf(lab, sizeof(lab), "Robertson %s y1+y2+y3 == 1 at 1e5", methods[k]);
        check_close(lab, "rf[[1]][10^5] + rf[[2]][10^5] + rf[[3]][10^5]", 1.0, 1e-6);
    }
    /* work near scipy's at rtol = 1e-4, atol = 1e-10 */
    run("NDSolve[" ROBER ", {y1, y2, y3}, {t, 0, 10^11}, Method -> \"Radau\", PrecisionGoal -> 4, AccuracyGoal -> 10];"
        "st = Internal`NDSolveStatistics[];");
    check_range("Robertson Radau rtol 1e-4 steps (scipy 163)", "st[\"Steps\"]", 120, 200);
    check_range("Robertson Radau rtol 1e-4 f evals (scipy 1329)", "st[\"FunctionEvaluations\"]", 900, 1700);
    check_range("Robertson Radau rtol 1e-4 LU <= 2 per step", "N[st[\"LUDecompositions\"] / st[\"Steps\"]]", 0, 2.0);
    check_true("Robertson Radau uses the analytic Jacobian", "st[\"Jacobian\"] === \"Analytic\"");
    run("NDSolve[" ROBER ", {y1, y2, y3}, {t, 0, 10^11}, Method -> \"BDF\", PrecisionGoal -> 4, AccuracyGoal -> 10];"
        "st = Internal`NDSolveStatistics[];");
    check_range("Robertson BDF rtol 1e-4 steps (scipy 413)", "st[\"Steps\"]", 300, 520);
    check_range("Robertson BDF LU << steps", "N[st[\"LUDecompositions\"] / st[\"Steps\"]]", 0, 0.4);
    check_range("Robertson BDF Jacobians reused", "st[\"JacobianEvaluations\"]", 1, 40);
    run("NDSolve[" ROBER ", {y1, y2, y3}, {t, 0, 10^11}, Method -> \"LSODA\", PrecisionGoal -> 4, AccuracyGoal -> 10];"
        "st = Internal`NDSolveStatistics[];");
    check_range("Robertson LSODA steps (scipy 449)", "st[\"Steps\"]", 300, 800);
    check_true("Robertson LSODA switched to BDF", "st[\"StiffnessDetected\"]");
}

/* Automatic detects stiffness early and leaves non-stiff problems alone. */
static void test_automatic(void) {
    run("NDSolve[" ROBER ", {y1, y2, y3}, {t, 0, 10^11}]; st = Internal`NDSolveStatistics[];");
    check_true("Automatic: Robertson found stiff", "st[\"StiffnessDetected\"]");
    check_range("Automatic: Robertson total steps", "st[\"Steps\"]", 50, 2000);
    run("rs = NDSolve[" VDP6 ", {x1, x2}, {t, 0, 2}]; st = Internal`NDSolveStatistics[];");
    check_true("Automatic: Van der Pol mu = 1e6 found stiff", "st[\"StiffnessDetected\"]");
    check_close("Automatic: VdP 1e6 x1(2)", "First[x1[2] /. rs]", 1.7061674375432325, 1e-5);
    /* non-stiff problems: no switch */
    run("NDSolve[{x''[t] == -x[t], x[0] == 1, x'[0] == 0}, x, {t, 0, 100}]; st = Internal`NDSolveStatistics[];");
    check_true("Automatic: harmonic oscillator not stiff", "!st[\"StiffnessDetected\"]");
    run("NDSolve[{x'[t] == 10 (y[t] - x[t]), y'[t] == x[t] (28 - z[t]) - y[t], z'[t] == x[t] y[t] - 8/3 z[t], "
        "x[0] == 1, y[0] == 1, z[0] == 1}, {x, y, z}, {t, 0, 20}, PrecisionGoal -> 3, AccuracyGoal -> 3];"
        "st = Internal`NDSolveStatistics[];");
    check_true("Automatic: Lorenz (loose tolerance) not stiff", "!st[\"StiffnessDetected\"]");
    run("NDSolve[{x''[t] == -100 x[t], x[0] == 1, x'[0] == 0}, x, {t, 0, 10}, PrecisionGoal -> 3, AccuracyGoal -> 3];"
        "st = Internal`NDSolveStatistics[];");
    check_true("Automatic: fast oscillator not stiff", "!st[\"StiffnessDetected\"]");
}

/* Van der Pol mu = 1e6 (scaled, eps = 1e-6), HIRES and Oregonator. */
static void test_classic_stiff(void) {
    static const char* methods[] = { "\"Radau\"", "\"BDF\"", "\"LSODA\"", "\"StiffnessSwitching\"",
                                     "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}" };
    char buf[2048], lab[256];
    for (size_t k = 0; k < sizeof(methods) / sizeof(methods[0]); k++) {
        snprintf(buf, sizeof(buf), "rs = NDSolve[" VDP6 ", {x1, x2}, {t, 0, 2}, Method -> %s, PrecisionGoal -> 8, AccuracyGoal -> 8];", methods[k]);
        run(buf);
        snprintf(lab, sizeof(lab), "VdP 1e6 %s x1(2)", methods[k]);
        check_close(lab, "First[x1[2] /. rs]", 1.7061674375432325, 2e-6);
        snprintf(lab, sizeof(lab), "VdP 1e6 %s x2(2)", methods[k]);
        check_close(lab, "First[x2[2] /. rs]", -0.8928100165510596, 2e-6);
        snprintf(buf, sizeof(buf), "rs = NDSolve[" HIRES ", {h1, h2, h3, h4, h5, h6, h7, h8}, {t, 0, 321.8122}, Method -> %s, "
                 "PrecisionGoal -> 8, AccuracyGoal -> 12];", methods[k]);
        run(buf);
        snprintf(lab, sizeof(lab), "HIRES %s h6(321.8122)", methods[k]);
        check_rel(lab, "First[h6[321.8122] /. rs]", 0.6238968252742796e-2, 2e-5);
        snprintf(lab, sizeof(lab), "HIRES %s h8(321.8122)", methods[k]);
        check_rel(lab, "First[h8[321.8122] /. rs]", 0.2850001604814231e-2, 2e-5);
        snprintf(buf, sizeof(buf), "rs = NDSolve[" OREGO ", {o1, o2, o3}, {t, 0, 360}, Method -> %s, "
                 "PrecisionGoal -> 8, AccuracyGoal -> 8];", methods[k]);
        run(buf);
        snprintf(lab, sizeof(lab), "Oregonator %s o2(360)", methods[k]);
        check_rel(lab, "First[o2[360] /. rs]", 0.1228178521549917e4, 1e-4);
    }
    run("NDSolve[" VDP6 ", {x1, x2}, {t, 0, 2}, Method -> \"Radau\", PrecisionGoal -> 4, AccuracyGoal -> 4];"
        "st = Internal`NDSolveStatistics[];");
    check_range("VdP 1e6 Radau rtol 1e-4 steps (scipy 293)", "st[\"Steps\"]", 200, 380);
}

/* Prothero-Robinson y' = -1e4 (y - cos t) - sin t (exact cos t): every
 * implicit Runge-Kutta family at several orders. */
static void test_irk_families(void) {
    static const char* fams[] = {
        "ImplicitRungeKuttaGaussCoefficients", "ImplicitRungeKuttaRadauIACoefficients",
        "ImplicitRungeKuttaRadauIIACoefficients", "ImplicitRungeKuttaLobattoIIIACoefficients",
        "ImplicitRungeKuttaLobattoIIIBCoefficients", "ImplicitRungeKuttaLobattoIIICCoefficients" };
    static const int orders[] = { 3, 4, 5, 6, 8, 10 };
    char buf[1024], lab[256];
    for (size_t f = 0; f < 6; f++)
        for (size_t o = 0; o < sizeof(orders) / sizeof(orders[0]); o++) {
            snprintf(buf, sizeof(buf),
                     "rs = NDSolve[{y'[t] == -10^4 (y[t] - Cos[t]) - Sin[t], y[0] == 1}, y, {t, 0, 2}, "
                     "Method -> {\"ImplicitRungeKutta\", \"Coefficients\" -> \"%s\", \"DifferenceOrder\" -> %d}, "
                     "PrecisionGoal -> 8, AccuracyGoal -> 10];", fams[f], orders[o]);
            run(buf);
            snprintf(lab, sizeof(lab), "PR %s p=%d", fams[f] + 18, orders[o]);
            check_close(lab, "First[y[2] /. rs]", cos(2.0), 1e-6);
        }
    /* one-stage and two-stage members */
    run("rs = NDSolve[{y'[t] == -y[t] + Cos[t], y[0] == 1}, y, {t, 0, 2}, Method -> \"BackwardEuler\", PrecisionGoal -> 5];");
    check_close("BackwardEuler", "First[y[2] /. rs]", exp(-2.0) / 2 + (cos(2.0) + sin(2.0)) / 2, 1e-3);
    run("rs = NDSolve[{y'[t] == -y[t] + Cos[t], y[0] == 1}, y, {t, 0, 2}, Method -> \"ImplicitMidpoint\"];");
    check_close("ImplicitMidpoint", "First[y[2] /. rs]", exp(-2.0) / 2 + (cos(2.0) + sin(2.0)) / 2, 1e-7);
    run("rs = NDSolve[{y'[t] == -y[t] + Cos[t], y[0] == 1}, y, {t, 0, 2}, Method -> \"ImplicitTrapezoid\"];");
    check_close("ImplicitTrapezoid", "First[y[2] /. rs]", exp(-2.0) / 2 + (cos(2.0) + sin(2.0)) / 2, 1e-7);
    run("rs = NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> {\"ImplicitRungeKutta\", \"ImplicitSolver\" -> \"FixedPoint\"}];");
    check_close("ImplicitRungeKutta FixedPoint", "First[y[1] /. rs]", exp(-1.0), 1e-9);
    run("rs = NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> \"ImplicitRungeKutta\"]; st = Internal`NDSolveStatistics[];");
    check_close("ImplicitRungeKutta default (Gauss, order 10)", "First[y[1] /. rs]", exp(-1.0), 1e-12);
    check_range("ImplicitRungeKutta default steps", "st[\"Steps\"]", 3, 30);
}

/* The exact coefficient tables (the reference's output) and the numeric ones. */
static void test_coefficients(void) {
    check_true("Gauss[4, Infinity]",
        "NDSolve`ImplicitRungeKuttaGaussCoefficients[4, Infinity] - {{{1/4, (3 - 2*Sqrt[3])/12}, {(3 + 2*Sqrt[3])/12, 1/4}}, "
        "{1/2, 1/2}, {(3 - Sqrt[3])/6, (3 + Sqrt[3])/6}} // Flatten // Simplify // Union // # === {0} &");
    check_true("RadauIIA[5, Infinity]",
        "NDSolve`ImplicitRungeKuttaRadauIIACoefficients[5, Infinity] - {{{(88 - 7*Sqrt[6])/360, (296 - 169*Sqrt[6])/1800, "
        "(-2 + 3*Sqrt[6])/225}, {(296 + 169*Sqrt[6])/1800, (88 + 7*Sqrt[6])/360, (-2 - 3*Sqrt[6])/225}, "
        "{(16 - Sqrt[6])/36, (16 + Sqrt[6])/36, 1/9}}, {(16 - Sqrt[6])/36, (16 + Sqrt[6])/36, 1/9}, "
        "{(4 - Sqrt[6])/10, (4 + Sqrt[6])/10, 1}} // Flatten // Simplify // Union // # === {0} &");
    check_true("LobattoIIIA[4, Infinity]",
        "NDSolve`ImplicitRungeKuttaLobattoIIIACoefficients[4, Infinity] === "
        "{{{0, 0, 0}, {5/24, 1/3, -1/24}, {1/6, 2/3, 1/6}}, {1/6, 2/3, 1/6}, {0, 1/2, 1}}");
    check_true("LobattoIIIB[4, Infinity]",
        "NDSolve`ImplicitRungeKuttaLobattoIIIBCoefficients[4, Infinity] === "
        "{{{1/6, -1/6, 0}, {1/6, 1/3, 0}, {1/6, 5/6, 0}}, {1/6, 2/3, 1/6}, {0, 1/2, 1}}");
    check_true("LobattoIIIC[4, Infinity]",
        "NDSolve`ImplicitRungeKuttaLobattoIIICCoefficients[4, Infinity] === "
        "{{{1/6, -1/3, 1/6}, {1/6, 5/12, -1/12}, {1/6, 2/3, 1/6}}, {1/6, 2/3, 1/6}, {0, 1/2, 1}}");
    check_true("RadauIA[3, Infinity]",
        "NDSolve`ImplicitRungeKuttaRadauIACoefficients[3, Infinity] === {{{1/4, -1/4}, {1/4, 5/12}}, {1/4, 3/4}, {0, 2/3}}");
    check_true("RadauIIA[1, Infinity] (backward Euler)",
        "NDSolve`ImplicitRungeKuttaRadauIIACoefficients[1, Infinity] === {{{1}}, {1}, {1}}");
    check_true("LobattoIIIA[5, Infinity] row 2",
        "Simplify[NDSolve`ImplicitRungeKuttaLobattoIIIACoefficients[5, Infinity][[1, 2]] - "
        "{(11 + Sqrt[5])/120, (25 - Sqrt[5])/120, (25 - 13*Sqrt[5])/120, (-1 + Sqrt[5])/120}] === {0, 0, 0, 0}");
    check_close("Gauss[6, 20] a12", "NDSolve`ImplicitRungeKuttaGaussCoefficients[6, 20][[1, 1, 2]]",
                -0.0359766675249389034563954710966044185, 1e-15);
    check_true("Gauss[6, 20] carries 20 digits", "Precision[NDSolve`ImplicitRungeKuttaGaussCoefficients[6, 20][[3, 1]]] >= 19");
    check_close("Gauss[4, MachinePrecision] c1", "NDSolve`ImplicitRungeKuttaGaussCoefficients[4, MachinePrecision][[3, 1]]",
                0.21132486540518713, 1e-15);
    /* order conditions B(2s) for an 8-stage Gauss tableau at 50 digits */
    check_range("Gauss[16, 50] quadrature order 16",
        "With[{t = NDSolve`ImplicitRungeKuttaGaussCoefficients[16, 50]}, "
        "Max[Table[Abs[t[[2]] . (t[[3]]^(k - 1)) - 1/k], {k, 16}]]]", 0, 1e-45);
}

/* Linearly implicit methods and their extrapolation. */
static void test_linearly_implicit(void) {
    const char* pr = "{y'[t] == -y[t] + Cos[t], y[0] == 1}";
    double ex = exp(-2.0) / 2 + (cos(2.0) + sin(2.0)) / 2;
    char buf[512];
    snprintf(buf, sizeof(buf), "rs = NDSolve[%s, y, {t, 0, 2}, Method -> {\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}];"
             "st = Internal`NDSolveStatistics[];", pr);
    run(buf);
    check_close("SEULEX (Extrapolation of LinearlyImplicitEuler)", "First[y[2] /. rs]", ex, 1e-7);
    check_range("SEULEX steps", "st[\"Steps\"]", 5, 60);
    snprintf(buf, sizeof(buf), "rs = NDSolve[%s, y, {t, 0, 2}, Method -> {\"Extrapolation\", Method -> \"LinearlyImplicitMidpoint\"}];", pr);
    run(buf);
    check_close("Extrapolation of LinearlyImplicitMidpoint", "First[y[2] /. rs]", ex, 1e-7);
    snprintf(buf, sizeof(buf), "rs = NDSolve[%s, y, {t, 0, 2}, Method -> {\"Extrapolation\", Method -> \"LinearlyImplicitModifiedMidpoint\"}];", pr);
    run(buf);
    check_close("Extrapolation of LinearlyImplicitModifiedMidpoint (SODEX)", "First[y[2] /. rs]", ex, 1e-7);
    snprintf(buf, sizeof(buf), "rs = NDSolve[%s, y, {t, 0, 2}, Method -> \"LinearlyImplicitMidpoint\", PrecisionGoal -> 6];", pr);
    run(buf);
    check_close("LinearlyImplicitMidpoint alone", "First[y[2] /. rs]", ex, 1e-4);
    snprintf(buf, sizeof(buf), "rs = NDSolve[%s, y, {t, 0, 2}, Method -> \"LinearlyImplicitEuler\", PrecisionGoal -> 4, AccuracyGoal -> 4];", pr);
    run(buf);
    check_close("LinearlyImplicitEuler alone (order 1)", "First[y[2] /. rs]", ex, 5e-3);
}

/* Multistep: Adams (non-stiff, no Jacobian), VODE, ZVODE on a complex
 * stiff system, two-sided and backward integration. */
static void test_multistep(void) {
    run("rs = NDSolve[{x''[t] == -x[t], x[0] == 1, x'[0] == 0}, x, {t, 0, 20}, Method -> \"Adams\", PrecisionGoal -> 10, AccuracyGoal -> 10];"
        "st = Internal`NDSolveStatistics[];");
    check_close("Adams harmonic x(20)", "First[x[20] /. rs]", cos(20.0), 1e-7);
    check_range("Adams uses no Jacobian", "st[\"JacobianEvaluations\"]", 0, 0);
    check_range("Adams reaches high order (few steps)", "st[\"Steps\"]", 50, 600);
    run("rs = NDSolve[{x''[t] == -x[t], x[0] == 1, x'[0] == 0}, x, {t, 0, 20}, Method -> {\"VODE\", \"Method\" -> \"Adams\"}];");
    check_close("VODE Adams harmonic x(20)", "First[x[20] /. rs]", cos(20.0), 1e-5);
    run("rs = NDSolve[" ROBER ", {y1, y2, y3}, {t, 0, 40}, Method -> \"VODE\", PrecisionGoal -> 8, AccuracyGoal -> 14];");
    check_rel("VODE BDF Robertson y1(40)", "First[y1[40] /. rs]", 0.715827068719408, 1e-6);
    run("rs = NDSolve[{z'[t] == (-100 + 10 I) z[t] + Exp[I t], z[0] == 1}, z, {t, 0, 3}, Method -> \"ZVODE\"];");
    check_close("ZVODE complex stiff Re z(3)",
        "Re[First[z[3] /. rs] - (Exp[3 I]/(100 - 9 I) + (1 - 1/(100 - 9 I)) Exp[(-100 + 10 I) 3])]", 0.0, 1e-8);
    check_close("ZVODE complex stiff Im z(3)",
        "Im[First[z[3] /. rs] - (Exp[3 I]/(100 - 9 I) + (1 - 1/(100 - 9 I)) Exp[(-100 + 10 I) 3])]", 0.0, 1e-8);
    run("rs = NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, -1, 1}, Method -> \"BDF\", PrecisionGoal -> 10, AccuracyGoal -> 10];");
    check_close("BDF two-sided y(-1)", "First[y[-1] /. rs]", exp(1.0), 1e-6);
    check_close("BDF two-sided y(1)", "First[y[1] /. rs]", exp(-1.0), 1e-8);
    run("rs = NDSolve[{y'[t] == -y[t], y[1] == Exp[-1]}, y, {t, 0, 1}, Method -> \"Radau\"];");
    check_close("Radau backward y(0)", "First[y[0] /. rs]", 1.0, 1e-8);
    run("rs = NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> {\"BDF\", \"MaxDifferenceOrder\" -> 2}];");
    check_close("BDF MaxDifferenceOrder -> 2", "First[y[1] /. rs]", exp(-1.0), 1e-6);
}

/* WhenEvent through each engine's own dense output. */
static void test_events(void) {
    static const char* methods[] = { "\"BDF\"", "\"Radau\"", "\"LSODA\"", "\"Adams\"", "\"ImplicitRungeKutta\"",
                                     "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}", "\"StiffnessSwitching\"" };
    char buf[1024], lab[256];
    for (size_t k = 0; k < sizeof(methods) / sizeof(methods[0]); k++) {
        snprintf(buf, sizeof(buf), "ev = Reap[NDSolve[{y''[t] == -9.81, y[0] == 1, y'[0] == 0, "
                 "WhenEvent[y[t] == 0, {Sow[t], y'[t] -> -0.9 y'[t]}]}, y, {t, 0, 2}, Method -> %s]][[2, 1]];", methods[k]);
        run(buf);
        snprintf(lab, sizeof(lab), "bouncing ball %s first impact", methods[k]);
        check_close(lab, "ev[[1]]", sqrt(2.0 / 9.81), 1e-6);
        snprintf(lab, sizeof(lab), "bouncing ball %s second impact", methods[k]);
        check_close(lab, "ev[[2]]", sqrt(2.0 / 9.81) * 2.8, 1e-6);
    }
}

/* Method of lines: banded analytic Jacobian, LU reuse (scipy BDF on N = 100:
 * 195 steps, 516 f, 2 J, 37 LU). */
static void test_mol_banded(void) {
    run("bruss[nn_] := Module[{a = 1/50 (nn + 1)^2, u, v, eqs, ics, x},"
        " u = Table[Symbol[\"bu\" <> ToString[i]], {i, nn}]; v = Table[Symbol[\"bv\" <> ToString[i]], {i, nn}];"
        " x = Table[i/(nn + 1), {i, nn}];"
        " eqs = Flatten[Table[{u[[i]]'[t] == 1 + u[[i]][t]^2 v[[i]][t] - 4 u[[i]][t] + a (If[i == 1, 1, u[[i - 1]][t]] - 2 u[[i]][t] + If[i == nn, 1, u[[i + 1]][t]]),"
        "   v[[i]]'[t] == 3 u[[i]][t] - u[[i]][t]^2 v[[i]][t] + a (If[i == 1, 3, v[[i - 1]][t]] - 2 v[[i]][t] + If[i == nn, 3, v[[i + 1]][t]])}, {i, nn}]];"
        " ics = Flatten[Table[{u[[i]][0] == 1 + Sin[2 Pi x[[i]]], v[[i]][0] == 3}, {i, nn}]];"
        " {Join[eqs, ics], Riffle[u, v], u, v}];");
    run("bs = bruss[100]; rs = NDSolve[bs[[1]], bs[[2]], {t, 0, 10}, Method -> \"BDF\", PrecisionGoal -> 6, AccuracyGoal -> 6];"
        "st = Internal`NDSolveStatistics[];");
    check_close("Bruss N=100 BDF u1(10)", "First[bs[[3, 1]][10] /. rs]", 0.9743402310956497, 2e-5);
    check_close("Bruss N=100 BDF v100(10)", "First[bs[[4, -1]][10] /. rs]", 3.032982249380687, 2e-5);
    check_range("Bruss N=100 BDF steps (scipy 195)", "st[\"Steps\"]", 150, 260);
    check_range("Bruss N=100 BDF LU (scipy 37)", "st[\"LUDecompositions\"]", 20, 60);
    check_true("Bruss N=100 analytic Jacobian", "st[\"Jacobian\"] === \"Analytic\"");
    run("rs = NDSolve[bs[[1]], bs[[2]], {t, 0, 10}, Method -> \"Radau\", PrecisionGoal -> 6, AccuracyGoal -> 6];"
        "st = Internal`NDSolveStatistics[];");
    check_close("Bruss N=100 Radau u1(10)", "First[bs[[3, 1]][10] /. rs]", 0.9743403965366909, 2e-5);
    check_range("Bruss N=100 Radau steps (scipy 124)", "st[\"Steps\"]", 90, 170);
}

/* ---- the watchdog on an oscillatory stiff spectrum ---- *
 * u'' + 10^6 u = Cos[t] from the slow particular solution: the fast mode
 * (+-1000 i) is never excited, yet it holds an explicit step at the
 * imaginary-axis boundary (h rho ~ 0.4).  The watchdog's two-step
 * eigenvalue fit sees |lambda| = 1000, Re lambda = 0 (the Rayleigh quotient
 * of this non-normal J does not), far faster than the solution moves:
 * Radau.  A plain oscillator, rho ~ |f| / |y|, is never flagged.  Before:
 * 247,923 explicit steps; scipy Radau 12,097 at the same tolerances. */
static void test_watchdog_oscillatory(void) {
    run("so = NDSolveValue[{u''[t] + 10^6 u[t] == Cos[t], u[0] == 1/(10^6 - 1), u'[0] == 0}, u, {t, 0, 100}, "
        "AccuracyGoal -> 14]; sost = Internal`NDSolveStatistics[];");
    check_close("stiff oscillator: u(100)", "so[100.]", cos(100.0) / (1e6 - 1.0), 1e-14);
    check_true("stiff oscillator: the watchdog chose Radau", "sost[\"Method\"] === \"Automatic/Radau\"");
    check_range("stiff oscillator: steps", "sost[\"Steps\"]", 1000, 12000);
    run("ho = NDSolveValue[{u''[t] + u[t] == 0, u[0] == 1, u'[0] == 0}, u, {t, 0, 1000}]; "
        "host = Internal`NDSolveStatistics[];");
    check_close("harmonic oscillator: u(1000)", "ho[1000.]", cos(1000.0), 1e-5);
    check_true("harmonic oscillator: not stiff", "host[\"StiffnessDetected\"] === False");
}

int main(void) {
    test_mute_messages();
    symtab_init();
    core_init();
    TEST(test_watchdog_oscillatory);
    TEST(test_coefficients);
    TEST(test_robertson);
    TEST(test_automatic);
    TEST(test_classic_stiff);
    TEST(test_irk_families);
    TEST(test_linearly_implicit);
    TEST(test_multistep);
    TEST(test_events);
    TEST(test_mol_banded);
    if (failures == 0) printf("\nAll stiff NDSolve tests passed.\n");
    else printf("\n%d stiff NDSolve checks FAILED.\n", failures);
    return failures != 0;
}
