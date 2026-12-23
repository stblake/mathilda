/* Unit tests for NDSolve's front end and shared machinery (src/numerical_calculus/
 * ndsolve.c, ndsolve_common.c, ndsolve_dae.c, ndsolve_events.c, ndsolve_bvp.c,
 * ndsolve_delay.c, src/internal/NDSolveParametric.m):
 *
 *   - StepMonitor / EvaluationMonitor see t and u[t]; a Throw or Abort[] from a
 *     monitor, the right-hand side or an event action unwinds the call;
 *   - ParametricNDSolve / ParametricNDSolveValue and parameter sensitivities;
 *   - differential-algebraic equations (Method "IDA"): semi-explicit index 1,
 *     the Robertson DAE, inconsistent initial values (ivres), nonlinear
 *     constraints, fully implicit equations, the index-3 pendulum with
 *     IndexReduction, and a higher-index system without it (ndsdtc);
 *   - implicit ODEs solved for their branches (y'^2 + y^2 == 1);
 *   - Method-name table: bdmtd, EventLocator, ndnco, underdet;
 *   - WhenEvent options and events between nodes;
 *   - delay equations (method of steps) and boundary-value methods.
 *
 * Oracle values: closed forms, or scipy solve_ivp DOP853 / Radau at
 * rtol = atol = 1e-12..1e-13 recorded as literals (see
 * benchmarks/ndsolve/core/).  Assertions are on accuracy and counts, never on
 * wall time.  Run: ./ndsolve_core_tests */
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
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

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

static void check_close(const char* input, double expected, double tol) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric\n", input); failures++; return; }
    if (!(fabs(v - expected) <= tol)) {
        printf("FAIL: %s -> %.15g (expected %.15g, tol %.1e)\n", input, v, expected, tol);
        failures++;
    } else printf("ok:   %s = %.12g\n", input, v);
}

/* the result's InputForm equals `expected` */
static void check_str(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    char* s = expr_to_string(r);
    if (!s || strcmp(s, expected) != 0) {
        printf("FAIL: %s -> %s (expected %s)\n", input, s ? s : "(null)", expected);
        failures++;
    } else printf("ok:   %s -> %s\n", input, s);
    free(s); expr_free(e); expr_free(r);
}

#define TRUE_(x) check_str(x, "True")

/* ------------------------------------------------------------------ */
static void test_monitors_unwind(void) {
    /* a Throw from a StepMonitor is the value of the enclosing Catch (it was
     * swallowed: the compiled right-hand side bound no t, so the condition
     * never held, and the sentinel was dropped) */
    TRUE_("With[{v = Catch[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, "
          "StepMonitor :> If[t > 0.5, Throw[t]]]]}, NumberQ[v] && 0.5 < v < 0.8]");
    check_str("CheckAbort[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, "
              "StepMonitor :> If[t > 0.5, Abort[]]], \"aborted\"]", "\"aborted\"");
    TRUE_("With[{v = Catch[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, "
          "EvaluationMonitor :> If[t > 0.5, Throw[t]]]]}, NumberQ[v] && 0.5 < v < 0.8]");
    check_close("Catch[NDSolve[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, Throw[t]]}, y, {t, 0, 1}]]",
                log(2.0), 1e-7);
    /* the monitor sees u[t]: the last sown pair is the end point */
    check_close("Last[Reap[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, "
                "StepMonitor :> Sow[{t, y[t]}]]][[2, 1]]][[2]]", exp(1.0), 1e-6);
    /* after an unwind the next solve is unaffected */
    check_close("NDSolveValue[{y'[t] == y[t], y[0] == 1}, y[1], {t, 0, 1}]", exp(1.0), 1e-6);
}

static void test_parametric(void) {
    check_close("ParametricNDSolveValue[{y'[t] == a y[t], y[0] == 1}, y[1], {t, 0, 1}, {a}][2]",
                exp(2.0), 1e-6);
    /* a symbolic argument leaves the application unevaluated */
    TRUE_("MatchQ[ParametricNDSolveValue[{y'[t] == a y[t], y[0] == 1}, y[1], {t, 0, 1}, {a}][b], "
          "_ParametricFunction[b]]");
    check_close("((y /. ParametricNDSolve[{y''[t] == -k y[t], y[0] == 1, y'[0] == 0}, y, "
                "{t, 0, 5}, {k}])[4])[1]", cos(2.0), 1e-6);
    /* sensitivities from the variational equations: d/da e^a = e^a, and
     * d/db of e^(a) + b (e^a - 1)/a */
    check_close("Derivative[1][ParametricNDSolveValue[{y'[t] == a y[t], y[0] == 1}, y[1], "
                "{t, 0, 1}, {a}]][2]", exp(2.0), 1e-6);
    check_close("Derivative[0, 1][ParametricNDSolveValue[{y'[t] == a y[t] + b, y[0] == 1}, y[1], "
                "{t, 0, 1}, {{a, 0, 1}, {b, 0, 1}}]][0.5, 0.2]", (exp(0.5) - 1.0) / 0.5, 1e-7);
}

static void test_dae(void) {
    /* x' = -x + y, x + y = 1: x = (1 - e^(-2t))/2 */
    check_close("NDSolveValue[{x'[t] == -x[t] + y[t], x[t] + y[t] == 1, x[0] == 0, y[0] == 1}, "
                "x[1], {t, 0, 1}]", (1.0 - exp(-2.0)) / 2.0, 1e-7);
    /* inconsistent y[0]: recomputed (NDSolve::ivres), x = 1 - e^-t */
    check_close("Quiet[NDSolveValue[{x'[t] == y[t], x[t] + y[t] == 1, x[0] == 0, y[0] == 0}, "
                "x[1], {t, 0, 1}]]", 1.0 - exp(-1.0), 1e-7);
    check_str("Check[NDSolveValue[{x'[t] == y[t], x[t] + y[t] == 1, x[0] == 0, y[0] == 0}, "
              "x[1], {t, 0, 1}]; 0, \"msg\"]", "\"msg\"");
    /* nonlinear constraint y^3 + y == x + 1: x(1) by the reference and an
     * independent scipy solve 0.8203712 */
    check_close("NDSolveValue[{x'[t] == y[t], y[t]^3 + y[t] == x[t] + 1, x[0] == 0, "
                "y[0] == 0.6823278038280193}, x[1], {t, 0, 1}]", 0.82037120016, 2e-6);
    /* the Robertson DAE to t = 4e5 (scipy Radau rtol 1e-12) */
    check_close("Module[{s = NDSolveValue[{y1'[t] == -0.04 y1[t] + 10^4 y2[t] y3[t], "
                "y2'[t] == 0.04 y1[t] - 10^4 y2[t] y3[t] - 3 10^7 y2[t]^2, "
                "y1[t] + y2[t] + y3[t] == 1, y1[0] == 1, y2[0] == 0, y3[0] == 0}, "
                "y1[4 10^5], {t, 0, 4 10^5}, PrecisionGoal -> 8, AccuracyGoal -> 14]}, "
                "s/0.0049382745209800615 - 1]", 0.0, 5e-7);
    /* the index-3 pendulum, index-reduced and projected (scipy DOP853 on the
     * angle form, rtol 1e-13) */
    check_close("NDSolveValue[{x''[t] == -l[t] x[t], y''[t] == -l[t] y[t] - 1, x[t]^2 + y[t]^2 == 1, "
                "x[0] == 1, y[0] == 0, x'[0] == 0, y'[0] == 0}, x[10], {t, 0, 10}, "
                "Method -> {\"IndexReduction\" -> Automatic}]", -0.811586446191233, 2e-6);
    check_close("NDSolveValue[{x''[t] == -l[t] x[t], y''[t] == -l[t] y[t] - 1, x[t]^2 + y[t]^2 == 1, "
                "x[0] == 1, y[0] == 0, x'[0] == 0, y'[0] == 0}, x[10]^2 + y[10]^2 - 1, {t, 0, 10}, "
                "Method -> {\"IndexReduction\" -> Automatic}]", 0.0, 1e-12);
    /* without index reduction the pendulum is NDSolve::ndsdtc, unevaluated */
    check_str("Quiet[Head[NDSolveValue[{x''[t] == -l[t] x[t], y''[t] == -l[t] y[t] - 1, "
              "x[t]^2 + y[t]^2 == 1, x[0] == 1, y[0] == 0, x'[0] == 0, y'[0] == 0}, x[1], {t, 0, 1}]]]",
              "NDSolveValue");
    /* tolerance proportionality: PrecisionGoal 12 is 1000x better than 8 */
    check_close("NDSolveValue[{x''[t] == -l[t] x[t], y''[t] == -l[t] y[t] - 1, x[t]^2 + y[t]^2 == 1, "
                "x[0] == 1, y[0] == 0, x'[0] == 0, y'[0] == 0}, x[10], {t, 0, 10}, "
                "Method -> {\"IndexReduction\" -> Automatic}, PrecisionGoal -> 12, AccuracyGoal -> 12]",
                -0.811586446191233, 2e-9);
    /* Method -> "IDA" on an ODE */
    check_close("NDSolveValue[{y''[t] == -y[t], y[0] == 1, y'[0] == 0}, y[10], {t, 0, 10}, Method -> \"IDA\"]",
                cos(10.0), 1e-6);
    /* fully implicit, no closed form for y': the DAE solver (ntdvdae);
     * reference 1.6824864189850681 */
    check_close("Quiet[NDSolveValue[{y'[t] + Sin[y'[t]] == y[t], y[0] == 1}, y[1], {t, 0, 1}]]",
                1.6824864189850681, 1e-6);
}

static void test_implicit_branches(void) {
    /* y'^2 + y^2 == 1, y(0) = 0: two branches, y = -Sin and y = Sin */
    check_str("Length[NDSolve[{y'[t]^2 + y[t]^2 == 1, y[0] == 0}, y, {t, 0, 1}]]", "2");
    check_close("Quiet[NDSolveValue[{y'[t]^2 + y[t]^2 == 1, y[0] == 0}, y[1], {t, 0, 1}]]",
                -sin(1.0), 1e-6);
    check_str("Check[NDSolveValue[{y'[t]^2 + y[t]^2 == 1, y[0] == 0}, y[1], {t, 0, 1}]; 0, \"msg\"]",
              "\"msg\"");   /* NDSolveValue::ndsvb */
}

static void test_methods_and_messages(void) {
    check_str("Quiet[Head[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, Method -> \"Foo\"]]]",
              "NDSolve");   /* bdmtd, unevaluated (it ran the default method) */
    check_str("Check[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, Method -> \"Foo\"]; 0, \"msg\"]",
              "\"msg\"");
    check_str("Quiet[Head[NDSolve[{y'[t] == y[t], y[0] == 1, y[0] == 2}, y, {t, 0, 1}]]]", "NDSolve");
    check_str("Quiet[Head[NDSolve[{y'[t] == z[t], y[0] == 1}, y, {t, 0, 1}]]]", "NDSolve");
    /* option values the reference rejects: precg / ioppf, unevaluated */
    check_str("Quiet[Head[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, PrecisionGoal -> \"x\"]]]", "NDSolve");
    check_str("Quiet[Head[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, MaxSteps -> -3]]]", "NDSolve");
    check_str("Quiet[Head[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, MaxStepFraction -> 2]]]", "NDSolve");
    /* a non-numeric derivative at t0: NDSolveValue::ndnum, unevaluated */
    check_str("Check[NDSolveValue[{y'[t] == y[t] + b, y[0] == 1}, y[1], {t, 0, 1}], \"msg\"]", "\"msg\"");
    /* EventLocator is WhenEvent under another spelling */
    check_close("(y /. First[NDSolve[{y''[t] == -1, y[0] == 1, y'[0] == 0}, y, {t, 0, 5}, "
                "Method -> {\"EventLocator\", \"Event\" -> y[t]}]])[\"Domain\"][[1, 2]]", sqrt(2.0), 1e-8);
    check_close("Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0}, y, {t, 0, 10}, "
                "Method -> {\"EventLocator\", \"Event\" -> y[t], \"Direction\" -> 1, "
                "\"EventAction\" :> Sow[t], \"Method\" -> \"ExplicitRungeKutta\"}]][[2, 1, 1]]",
                1.5 * M_PI, 1e-7);
}

static void test_events_between_nodes(void) {
    /* Sin[50 y] == 0 with y = t: 15 zeros in (0, 1); both ends of a step can
     * have the same sign (5 were found, as by the reference; scipy 1) */
    check_str("Length[First[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Sin[50 y[t]] == 0, Sow[t]]}, "
              "y, {t, 0, 1}]][[2]]]]", "15");
    check_close("Max[Abs[First[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Sin[50 y[t]] == 0, Sow[t]]}, "
                "y, {t, 0, 1}]][[2]]] - Range[15] Pi/50]]", 0.0, 1e-10);
    /* "DetectionMethod" -> "Sign" checks the step ends only */
    TRUE_("Length[First[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Sin[50 y[t]] == 0, Sow[t], "
          "\"DetectionMethod\" -> \"Sign\"]}, y, {t, 0, 1}]][[2]]]] < 15");
    /* the bouncing ball with restitution 0.9 from y = 10 (closed form) */
    check_close("Max[Abs[Take[First[Reap[NDSolve[{y''[t] == -9.81, y[0] == 10, y'[0] == 0, "
                "WhenEvent[y[t] == 0, {Sow[t], y'[t] -> -0.9 y'[t]}]}, y, {t, 0, 10}, PrecisionGoal -> 12, "
                "AccuracyGoal -> 12]][[2]]], 4] - {1.4278431229270645, 3.9979607441957805, "
                "6.3110666033376255, 8.392861876565286}]]", 0.0, 1e-9);
    /* an event on the derivative */
    check_close("First[Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, WhenEvent[y'[t] == 0, Sow[t]]}, "
                "y, {t, 0, 4}]][[2, 1]]]", M_PI, 1e-7);
    /* "LocationMethod" -> "StepEnd": the event is at a node, past the root */
    TRUE_("With[{te = First[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[y[t] == 0.5, Sow[t], "
          "\"LocationMethod\" -> \"StepEnd\"]}, y, {t, 0, 1}]][[2, 1]]]}, te >= 0.5]");
    /* a discrete variable switched by an event */
    check_close("NDSolveValue[{y'[t] == a[t], a[0] == 1, y[0] == 0, WhenEvent[t == 1/2, a[t] -> -1]}, "
                "y[1], {t, 0, 1}, DiscreteVariables -> {a}]", 0.0, 1e-9);
}

static void test_delay(void) {
    /* y' = -y(t - 1), y = 1 for t <= 0: 1 - t, then 1 - t + (t - 1)^2/2, ... */
    check_close("NDSolveValue[{y'[t] == -y[t - 1], y[t /; t <= 0] == 1}, y[2], {t, 0, 3}]", -0.5, 1e-10);
    check_close("NDSolveValue[{y'[t] == -y[t - 1], y[t /; t <= 0] == 1}, y[3], {t, 0, 3}]", -1.0 / 6.0, 1e-10);
    /* a plain initial value is the constant history (NDSolve::ihist) */
    check_close("Quiet[NDSolveValue[{y'[t] == -y[t - 1], y[0] == 1}, y[3], {t, 0, 3}]]", -1.0 / 6.0, 1e-10);
    /* two delays and two unknowns: x' = -x(t-1) + y, y' = -y(t-2), x = 1, y = t
     * before 0 (piecewise polynomial; reference 2.2833333, 1.1666667) */
    check_close("NDSolveValue[{x'[t] == -x[t - 1] + y[t], y'[t] == -y[t - 2], x[t /; t <= 0] == 1, "
                "y[t /; t <= 0] == t}, y[3], {t, 0, 3}]", 7.0 / 6.0, 1e-8);
    /* neutral: y' = -y'(t - 1) - y with history Cos (reference 0.5121594088) */
    check_close("NDSolveValue[{y'[t] == -y'[t - 1] - y[t], y[t /; t <= 0] == Cos[t]}, y[2], {t, 0, 2}]",
                0.5121594088339236, 1e-6);
    /* Mackey-Glass (reference 1.05469862; scipy-free: tight-tolerance self check) */
    check_close("NDSolveValue[{y'[t] == 2 y[t - 2]/(1 + y[t - 2]^9.65) - y[t], y[t /; t <= 0] == 0.5}, "
                "y[20], {t, 0, 20}] - NDSolveValue[{y'[t] == 2 y[t - 2]/(1 + y[t - 2]^9.65) - y[t], "
                "y[t /; t <= 0] == 0.5}, y[20], {t, 0, 20}, PrecisionGoal -> 12, AccuracyGoal -> 12]", 0.0, 1e-6);
    /* a time-dependent delay: NDSolve::cdelay, unevaluated */
    check_str("Quiet[Head[NDSolveValue[{y'[t] == -y[t/2], y[0] == 1}, y[2], {t, 0, 2}]]]", "NDSolveValue");
}

static void test_bvp_methods(void) {
    const char* M[] = { "Automatic", "\"Shooting\"", "\"Chasing\"", "\"Collocation\"" };
    char buf[512];
    for (int i = 0; i < 4; i++) {
        snprintf(buf, sizeof(buf), "NDSolveValue[{y''[t] == -y[t], y[0] == 0, y[Pi/2] == 1}, y[1], "
                 "{t, 0, Pi/2}, Method -> %s]", M[i]);
        check_close(buf, sin(1.0), 1e-7);
    }
    /* y'' = 400 y on [0, 10]: shooting is ill-conditioned (NDSolve::bvill,
     * it used to return 6e27 silently); chasing and collocation solve it;
     * y(5) = Cosh[0]/Cosh[100] ~ 2.7e-44, y(9.9) = Cosh[98]/Cosh[100] */
    check_str("Quiet[Head[NDSolveValue[{y''[t] == 400 y[t], y[0] == 1, y[10] == 1}, y[5], {t, 0, 10}, "
              "Method -> \"Shooting\"]]]", "NDSolveValue");
    check_close("NDSolveValue[{y''[t] == 400 y[t], y[0] == 1, y[10] == 1}, y[5], {t, 0, 10}]", 0.0, 1e-12);
    check_close("NDSolveValue[{y''[t] == 400 y[t], y[0] == 1, y[10] == 1}, y[9.9], {t, 0, 10}, "
                "Method -> \"Chasing\"]", exp(-2.0), 1e-7);
    check_close("NDSolveValue[{y''[t] == 400 y[t], y[0] == 1, y[10] == 1}, y[9.9], {t, 0, 10}, "
                "Method -> \"Collocation\"]", exp(-2.0), 1e-7);
    /* Bratu, lower branch (reference 0.1405392062580666) */
    check_close("NDSolveValue[{y''[t] + Exp[y[t]] == 0, y[0] == 0, y[1] == 0}, y[0.5], {t, 0, 1}, "
                "Method -> \"Collocation\"]", 0.1405392062580666, 1e-8);
    /* periodic conditions (coupling both ends): y'' = y + Sin[2t] -> -Sin[2t]/5 */
    check_close("NDSolveValue[{y''[t] == y[t] + Sin[2 t], y[0] == y[2 Pi], y'[0] == y'[2 Pi]}, y[1], "
                "{t, 0, 2 Pi}, Method -> \"Collocation\"]", -sin(2.0) / 5.0, 1e-7);
    /* Shooting from "StartingInitialConditions": the Bratu upper branch
     * (reference 4.09146725625169) */
    check_close("NDSolveValue[{y''[t] + Exp[y[t]] == 0, y[0] == 0, y[1] == 0}, y[0.5], {t, 0, 1}, "
                "Method -> {\"Shooting\", \"StartingInitialConditions\" -> {y'[0] == 10}}]",
                4.09146725625169, 1e-6);
    /* Chasing on a nonlinear problem: NDSolve::bvlin, unevaluated */
    check_str("Quiet[Head[NDSolveValue[{y''[t] + Exp[y[t]] == 0, y[0] == 0, y[1] == 0}, y[0.5], {t, 0, 1}, "
              "Method -> \"Chasing\"]]]", "NDSolveValue");
}

static void test_compile_cliffs(void) {
    /* every one of these right-hand sides runs compiled (NDSolve`CompileStatistics):
     * integer-valued branches (If, Piecewise, Which, Sign) and numeric user
     * functions g[x_?NumericQ] used to fall back to the interpreter */
    const char* rhs[] = {
        "If[y[t] > 0.2, -1, 1]", "Piecewise[{{1, t < 0.5}}, -1]",
        "Which[t < 0.3, 1, t < 0.6, 0, True, -1]", "If[t > 0.3 && y[t] < 2 || t > 0.9, 1, -1]",
        "g[y[t]]", "Sign[t - 0.5] - y[t]", "UnitStep[t - 0.5] - y[t]" };
    char buf[512];
    for (size_t i = 0; i < sizeof(rhs) / sizeof(rhs[0]); i++) {
        snprintf(buf, sizeof(buf), "Module[{g}, g[x_?NumericQ] := x^2 - 1; NDSolve`CompileStatistics[\"Reset\"]; "
                 "NDSolve[{y'[t] == %s, y[0] == 0}, y, {t, 0, 1}]; NDSolve`CompileStatistics[]]", rhs[i]);
        check_str(buf, "{\"Compiled\" -> 1, \"Interpreted\" -> 0}");
    }
    /* a vector right-hand side Plus threaded too early: m.y[t] + {Sin[t], Cos[t]}
     * (scipy DOP853 rtol 1e-12: {0.33996754, 0.14451097}) */
    check_close("First[NDSolveValue[{y'[t] == -{{2, 1}, {1, 2}}.y[t] + {Sin[t], Cos[t]}, y[0] == {1, 0}}, "
                "y[1], {t, 0, 1}]]", 0.33996754, 1e-7);
    check_close("Last[NDSolveValue[{y'[t] == -{{2, 1}, {1, 2}}.y[t] + {Sin[t], Cos[t]}, y[0] == {1, 0}}, "
                "y[1], {t, 0, 1}]]", 0.14451097, 1e-7);
}

static void test_leaks(void) {
    assert_eval_leak_free("NDSolveValue[{x'[t] == -x[t] + y[t], x[t] + y[t] == 1, x[0] == 0, y[0] == 1}, x[1], {t, 0, 1}]");
    assert_eval_leak_free("NDSolveValue[{y'[t] == -y[t - 1], y[t /; t <= 0] == 1}, y[2], {t, 0, 2}]");
    assert_eval_leak_free("NDSolveValue[{y''[t] == -y[t], y[0] == 0, y[1] == 1}, y[0.5], {t, 0, 1}, Method -> \"Collocation\"]");
    assert_eval_leak_free("NDSolveValue[{y''[t] == -y[t], y[0] == 0, y[1] == 1}, y[0.5], {t, 0, 1}, Method -> \"Chasing\"]");
    assert_eval_leak_free("Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Sin[50 y[t]] == 0, Sow[t]]}, y, {t, 0, 1}]]");
    assert_eval_leak_free("ParametricNDSolveValue[{y'[t] == a y[t], y[0] == 1}, y[1], {t, 0, 1}, {a}][2]");
}

int main(void) {
    test_mute_messages();
    symtab_init();
    core_init();
    TEST(test_monitors_unwind);
    TEST(test_parametric);
    TEST(test_dae);
    TEST(test_implicit_branches);
    TEST(test_methods_and_messages);
    TEST(test_events_between_nodes);
    TEST(test_delay);
    TEST(test_bvp_methods);
    TEST(test_compile_cliffs);
    TEST(test_leaks);
    printf("\n%s: %d failure(s)\n", failures ? "FAILED" : "PASSED", failures);
    return failures ? 1 : 0;
}
