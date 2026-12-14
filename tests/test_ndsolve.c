/* Unit tests for NDSolve (src/numerical_calculus/ndsolve*.c).
 *
 * Coverage:
 *   - Scalar linear IVP y'=-y vs e^{-t}; exponential growth; logistic.
 *   - Higher-order y''+y=0 -> cos t (order reduction).
 *   - Systems x'=y, y'=-x -> {cos, -sin}.
 *   - Every method (ExplicitEuler/Midpoint/RK4/DOPRI5/BackwardEuler/
 *     ImplicitTrapezoid/BDF/Adams) on the reference problem.
 *   - Stiff problem solved by BackwardEuler/BDF.
 *   - Method equivalence: Method->"X" == NDSolve`X[...].
 *   - Error control: tighter PrecisionGoal reduces error.
 *   - InterpolatingFunction derivative: y'[t] == -y[t].
 *   - MPFR: WorkingPrecision -> 30 yields a high-precision node value.
 *   - Result shape and left-value handling (u vs u[x]).
 *   - Boundary-value problems (shooting, src/internal/NDSolveBVP.m):
 *     conditions at two points, Robin and periodic conditions, a nonlinear
 *     (Bratu) problem, WorkingPrecision, a count mismatch left unevaluated.
 *
 * Numeric tests are soft (print FAIL, keep going); run: ./ndsolve_tests */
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

static void mute_stderr_once(void) {
    static int done = 0;
    if (!done) { test_mute_messages(); done = 1; }
}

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
    if (fabs(v - expected) > tol) {
        printf("FAIL: %s -> %.12g (expected %.12g, tol %.1e)\n", input, v, expected, tol);
        failures++;
    } else {
        printf("ok:   %s = %.10g\n", input, v);
    }
}

/* Assert the value is >= lo (used for Precision / error-magnitude bounds). */
static void check_ge(const char* input, double lo) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric\n", input); failures++; return; }
    if (!(v >= lo)) { printf("FAIL: %s -> %.6g (expected >= %.6g)\n", input, v, lo); failures++; }
    else printf("ok:   %s = %.6g (>= %.6g)\n", input, v, lo);
}

static void check_head(const char* input, const char* expected_head) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    char* ff = expr_to_string_fullform(r);
    if (!ff || strncmp(ff, expected_head, strlen(expected_head)) != 0) {
        printf("FAIL: %s -> %s (expected head %s)\n", input, ff ? ff : "(null)", expected_head);
        failures++;
    } else printf("ok:   %s head %s\n", input, expected_head);
    free(ff); expr_free(e); expr_free(r);
}

/* ---- shared problem strings ---- */
#define P_DECAY "NDSolve[{y'[x] == -y[x], y[0] == 1}, y, {x, 0, 5}]"

static void test_scalar_linear(void) {
    check_close("First[y[1.0] /. " P_DECAY "]", exp(-1.0), 1e-6);
    check_close("First[y[3.0] /. " P_DECAY "]", exp(-3.0), 1e-6);
    check_close("First[y[4.5] /. " P_DECAY "]", exp(-4.5), 1e-6);
}

static void test_growth_and_logistic(void) {
    check_close("First[y[2.0] /. NDSolve[{y'[x] == y[x], y[0] == 1}, y, {x, 0, 3}]]", exp(2.0), 1e-5);
    check_close("First[y[2.0] /. NDSolve[{y'[x] == y[x] (1 - y[x]), y[0] == 1/2}, y, {x, 0, 4}]]",
                1.0 / (1.0 + exp(-2.0)), 1e-6);
}

static void test_higher_order(void) {
    /* y'' + y = 0, y(0)=1, y'(0)=0  ->  cos t */
    check_close("First[y[3.0] /. NDSolve[{y''[x] + y[x] == 0, y[0] == 1, y'[0] == 0}, y, {x, 0, 6}]]",
                cos(3.0), 1e-5);
    check_close("First[y[5.0] /. NDSolve[{y''[x] + y[x] == 0, y[0] == 1, y'[0] == 0}, y, {x, 0, 6}]]",
                cos(5.0), 1e-5);
}

static void test_system(void) {
    const char* S = "NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, {x, y}, {t, 0, 6}]";
    char buf[512];
    snprintf(buf, sizeof(buf), "First[x[3.0] /. %s]", S); check_close(buf, cos(3.0), 1e-5);
    snprintf(buf, sizeof(buf), "First[y[3.0] /. %s]", S); check_close(buf, -sin(3.0), 1e-5);
}

static void test_all_methods(void) {
    const char* methods[] = { "ExplicitEuler", "ExplicitMidpoint", "RK4", "DOPRI5",
                              "BackwardEuler", "ImplicitTrapezoid", "BDF", "Adams" };
    for (size_t i = 0; i < sizeof(methods)/sizeof(methods[0]); i++) {
        char buf[256];
        snprintf(buf, sizeof(buf),
            "First[y[1.0] /. NDSolve[{y'[x] == -y[x], y[0] == 1}, y, {x, 0, 5}, Method -> \"%s\"]]",
            methods[i]);
        check_close(buf, exp(-1.0), 2e-3);   /* ExplicitEuler is order 1: loose tol */
    }
}

static void test_stiff(void) {
    /* y' = -1000 (y - cos x) - sin x, y(0)=1  ->  cos x */
    check_close("First[y[2.0] /. NDSolve[{y'[x] == -1000 (y[x] - Cos[x]) - Sin[x], y[0] == 1}, "
                "y, {x, 0, 3}, Method -> \"BackwardEuler\"]]", cos(2.0), 1e-3);
    check_close("First[y[2.0] /. NDSolve[{y'[x] == -1000 (y[x] - Cos[x]) - Sin[x], y[0] == 1}, "
                "y, {x, 0, 3}, Method -> \"BDF\"]]", cos(2.0), 1e-3);
}

static void test_method_equivalence(void) {
    check_close(
        "First[y[3.0] /. NDSolve[{y'[x]==-y[x],y[0]==1}, y, {x,0,5}, Method->\"RK4\"]] - "
        "First[y[3.0] /. NDSolve`RK4[{y'[x]==-y[x],y[0]==1}, y, {x,0,5}]]", 0.0, 1e-14);
    check_close(
        "First[y[3.0] /. NDSolve[{y'[x]==-y[x],y[0]==1}, y, {x,0,5}, Method->\"ExplicitRungeKutta\"]] - "
        "First[y[3.0] /. NDSolve`ExplicitRungeKutta[{y'[x]==-y[x],y[0]==1}, y, {x,0,5}]]", 0.0, 1e-14);
}

static void test_error_control(void) {
    /* tighter PrecisionGoal -> smaller error at an interior point */
    check_ge("-Log[10, Abs[First[y[4.0] /. NDSolve[{y'[x]==-y[x],y[0]==1}, y, {x,0,5}, "
             "PrecisionGoal->10]] - Exp[-4.0]] + 0.0]", 7.0);   /* >= 1e-7 accurate */
}

static void test_if_derivative(void) {
    /* y'[t] via the InterpolatingFunction derivative == -y[t] */
    check_close("First[y'[2.0] /. " P_DECAY "]", -exp(-2.0), 1e-5);
}

static void test_mpfr(void) {
#ifdef USE_MPFR
    /* Integrated at 30-digit working precision (goal 22): the endpoint node
     * agrees with e^{-1} to >17 digits, well beyond machine precision (~15-16).
     * Query at an MPFR abscissa so the mpfr node value is returned. */
    check_ge("-Log[10, Abs[First[y[N[1,30]] /. NDSolve[{y'[x]==-y[x],y[0]==1}, y, {x,0,1}, "
             "WorkingPrecision->30, PrecisionGoal->22, AccuracyGoal->22, MaxSteps->200000]] "
             "- N[Exp[-1],30]] + 10^-40]", 17.0);
    /* querying at an MPFR abscissa yields a high-precision number */
    check_ge("Precision[First[y[N[1,30]] /. NDSolve[{y'[x]==-y[x],y[0]==1}, y, {x,0,5}, "
             "WorkingPrecision->30]]]", 20.0);
#endif
}

static void test_result_shape(void) {
    check_head(P_DECAY, "List[List[Rule[y, InterpolatingFunction");
    check_head("NDSolve[{y'[x] == -y[x], y[0] == 1}, y[x], {x, 0, 5}]",
               "List[List[Rule[y[x], InterpolatingFunction");
}

static void test_bvp(void) {
    /* -u'' = e^(2x), u(0) = 0, u'(1) = 0: u(1) = (1 + e^2)/4.  This was read
     * as an IVP at x = 1 (u(1) = 0) -- a silent wrong answer. */
    check_close("u[1] /. First[NDSolve[{-u''[x] == Exp[2 x], u[0] == 0, u'[1] == 0}, u, {x, 0, 1}]]",
                (1.0 + exp(2.0)) / 4.0, 1e-7);
    check_close("(u[x] /. First[NDSolve[{-u''[x] == Exp[2 x], u[0] == 0, u'[1] == 0}, u[x], {x, 0, 1}]]) /. x -> 1",
                (1.0 + exp(2.0)) / 4.0, 1e-7);
    /* Dirichlet: u = (1 - e^(2x))/4 + (e^2 - 1) x/4, u'(0) = (e^2 - 1)/2 - 1/2 */
    check_close("u'[0] /. First[NDSolve[{-u''[x] == Exp[2 x], u[0] == 0, u[1] == 0}, u, {x, 0, 1}]]",
                (exp(2.0) - 1.0) / 4.0 - 0.5, 1e-7);
    /* u'' + u = 0, u(0) = 0, u'(1) = 1: u = sin(x)/cos(1) */
    check_close("u[1] /. First[NDSolve[{u''[x] + u[x] == 0, u[0] == 0, u'[1] == 1}, u, {x, 0, 1}]]",
                tan(1.0), 1e-7);
    /* Robin at 0: u'' = u, u(0) + u'(0) = 1, u(1) = 0 */
    check_close("u[0] /. First[NDSolve[{u''[x] == u[x], u[0] + u'[0] == 1, u[1] == 0}, u, {x, 0, 1}]]",
                sinh(1.0) / (sinh(1.0) - cosh(1.0)), 1e-7);
    /* system with conditions at both ends: y' = z, z' = -y, y(0) = 0, y(1) = 1 */
    check_close("z[0] /. First[NDSolve[{y'[x] == z[x], z'[x] == -y[x], y[0] == 0, y[1] == 1}, {y, z}, {x, 0, 1}]]",
                1.0 / sin(1.0), 1e-7);
    /* nonlinear (Bratu, lower branch from the zero guess) */
    check_close("u'[0] /. First[NDSolve[{u''[x] + Exp[u[x]] == 0, u[0] == 0, u[1] == 0}, u, {x, 0, 1}]]",
                0.549352728775270819, 1e-7);
    /* start point given as the inexact 0. */
    check_close("u'[0] /. First[NDSolve[{u''[x] == u[x], u[0.] == 1, u[1] == 0}, u, {x, 0, 1}]]",
                -cosh(1.0) / sinh(1.0), 1e-7);
#ifdef USE_MPFR
    /* the shots run at the working precision (a machine difference step
     * once dropped them to 17 digits) */
    check_ge("-Log[10, Abs[(u[1] /. First[NDSolve[{-u''[x] == Exp[2 x], u[0] == 0, u'[1] == 0}, u, "
             "{x, 0, 1}, WorkingPrecision -> 50]]) - N[(1 + E^2)/4, 60]] + 10^-70]", 45.0);
#endif
    /* three conditions for a second-order equation: unevaluated (NDSolve::bvdim) */
    check_head("NDSolve[{u''[x] == u[x], u[0] == 1, u[1] == 0, u[1/2] == 3}, u, {x, 0, 1}]",
               "NDSolve[");
    /* plain IVP at the right end of the range is still an IVP */
    check_close("u[0] /. First[NDSolve[{u''[x] == -u[x], u[1] == 0, u'[1] == 1}, u, {x, 0, 1}]]",
                -sin(1.0), 1e-7);
}

/* WhenEvent: located event times, every integration loop, both directions,
 * state resets, side-effect actions.  Before WhenEvent existed NDSolve
 * silently ignored the item and integrated to the end of the range. */
#define EV_GROW "{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, \"StopIntegration\"]}"
#define EV_DOM(opts) "(y /. First[NDSolve[" EV_GROW ", y, {t, 0, 5}" opts "]])[\"Domain\"][[1, 2]]"
#define EV_BALL "{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, y'[t] -> -0.9 y'[t]]}"
static void test_events(void) {
    /* machine one-step (DOPRI5, RK4 step doubling), BDF, Adams */
    check_close(EV_DOM(", PrecisionGoal -> 12, AccuracyGoal -> 12"), log(2.0), 1e-12);
    check_close(EV_DOM(", Method -> \"RK4\""), log(2.0), 1e-7);
    check_close(EV_DOM(", Method -> \"BDF\""), log(2.0), 1e-5);
    check_close(EV_DOM(", Method -> \"Adams\""), log(2.0), 1e-5);
    /* the solution stops AT the event: y there is 2 */
    check_close("y[Log[2.]] /. First[NDSolve[" EV_GROW ", y, {t, 0, 5}]]", 2.0, 1e-6);
    /* backward integration */
    check_close("(y /. First[NDSolve[{y'[t] == -y[t], y[0] == 1, WhenEvent[y[t] == 2, "
                "\"StopIntegration\"]}, y, {t, 0, -5}]])[\"Domain\"][[1, 1]]", -log(2.0), 1e-7);
    /* an inequality fires when it becomes true; an event on a derivative */
    check_close("(y /. First[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[y[t] > 1/2, "
                "\"StopIntegration\"]}, y, {t, 0, 5}]])[\"Domain\"][[1, 2]]", 0.5, 1e-10);
    check_close("(y /. First[NDSolve[{y''[t] == -1, y[0] == 0, y'[0] == 2, WhenEvent[y'[t] == 0, "
                "\"StopIntegration\"]}, y, {t, 0, 5}]])[\"Domain\"][[1, 2]]", 2.0, 1e-8);
    /* side-effect actions: every zero of cos t on [0, 10], then RemoveEvent */
    check_close("Length[Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, "
                "WhenEvent[y[t] == 0, Sow[t]]}, y, {t, 0, 10}]][[2, 1]]]", 3.0, 0.0);
    check_close("Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, "
                "WhenEvent[y[t] == 0, Sow[t]]}, y, {t, 0, 10}, PrecisionGoal -> 12, "
                "AccuracyGoal -> 12]][[2, 1, 3]]", 2.5 * 3.14159265358979323846, 1e-10);
    check_close("Length[Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, "
                "WhenEvent[y[t] == 0, {Sow[t], \"RemoveEvent\"}]}, y, {t, 0, 10}]][[2, 1]]]", 1.0, 0.0);
    /* a state reset (bouncing ball): y(1) after one bounce at restitution 0.9 */
    {
        double t1 = sqrt(2.0 / 9.8), v = 0.9 * 9.8 * t1, u = 1.0 - t1;
        double y1 = v * u - 4.9 * u * u;
        check_close("y[1.] /. First[NDSolve[" EV_BALL ", y, {t, 0, 2}]]", y1, 1e-6);
        /* the whole range is still covered; the bounce stays above the floor */
        check_close("(y /. First[NDSolve[" EV_BALL ", y, {t, 0, 2}]])[\"Domain\"][[1, 2]]", 2.0, 0.0);
        check_ge("Min[Table[y[s], {s, 0, 2, 1/64}] /. First[NDSolve[" EV_BALL ", y, {t, 0, 2}]]]", -1e-6);
        /* the jump is a repeated abscissa: the velocity just before the bounce
         * is the falling one, just after it the reflected one */
        check_close("y'[Sqrt[2/9.8] - 10^-9] /. First[NDSolve[" EV_BALL ", y, {t, 0, 2}]]",
                    -9.8 * t1, 1e-6);
        check_close("y'[Sqrt[2/9.8] + 10^-9] /. First[NDSolve[" EV_BALL ", y, {t, 0, 2}]]",
                    v, 1e-6);
        check_close("y'[-Sqrt[2/9.8] - 10^-9] /. First[NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, "
                    "WhenEvent[y[t] == 0, y'[t] -> -0.9 y'[t]]}, y, {t, 0, -2}]]", -v, 1e-6);
    }
    check_head("Attributes[WhenEvent]", "List[HoldAll, Protected]");
#ifdef USE_MPFR
    /* arbitrary precision: Taylor (Automatic), explicit Runge-Kutta, BDF */
    check_ge("-Log[10, Abs[(y /. First[NDSolve[" EV_GROW ", y, {t, 0, 5}, WorkingPrecision -> 40, PrecisionGoal -> 35, AccuracyGoal -> 35]])"
             "[\"Domain\"][[1, 2]] - Log[2]]]", 30.0);
    check_ge("-Log[10, Abs[(y /. First[NDSolve[" EV_GROW ", y, {t, 0, 5}, WorkingPrecision -> 30, "
             "Method -> \"ExplicitRungeKutta\"]])[\"Domain\"][[1, 2]] - Log[2]]]", 13.0);
    check_ge("-Log[10, Abs[(y /. First[NDSolve[" EV_GROW ", y, {t, 0, 5}, WorkingPrecision -> 30, "
             "Method -> \"BDF\"]])[\"Domain\"][[1, 2]] - Log[2]]]", 6.0);
    check_ge("-Log[10, Abs[(y /. First[NDSolve[{y'[t] == -y[t], y[0] == 1, WhenEvent[y[t] == 2, "
             "\"StopIntegration\"]}, y, {t, 0, -5}, WorkingPrecision -> 40, PrecisionGoal -> 35, AccuracyGoal -> 35]])[\"Domain\"][[1, 1]] "
             "+ Log[2]]]", 30.0);
    {
        double t1 = sqrt(2.0 / 9.8), v = 0.9 * 9.8 * t1, u = 1.0 - t1;
        double y1 = v * u - 4.9 * u * u;
        check_close("y[1] /. First[NDSolve[{y''[t] == -98/10, y[0] == 1, y'[0] == 0, "
                    "WhenEvent[y[t] == 0, y'[t] -> -9/10 y'[t]]}, y, {t, 0, 2}, WorkingPrecision -> 30]]",
                    y1, 1e-12);
    }
#endif
}

/* Unknowns the equations differentiate but the call does not list are solved
 * for and not returned (they gave NDSolve::nrnum, or a BVP misreading). */
static void test_unlisted_unknowns(void) {
    check_close("x[1] /. First[NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, x, {t, 0, 1}]]",
                cos(1.0), 1e-7);
    check_close("Length[First[NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, x, {t, 0, 1}]]]",
                1.0, 0.0);
    check_close("x[1] /. First[NDSolve[{x'[t] == y[t] + z[t], y'[t] == -x[t], z'[t] == 0, x[0] == 1, "
                "y[0] == 0, z[0] == 0}, {x, z}, {t, 0, 1}]]", cos(1.0), 1e-7);
    /* conditions on an unlisted unknown are initial values, not boundary values */
    check_close("(x /. First[NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0, "
                "WhenEvent[x[t] == 0, \"StopIntegration\"]}, x, {t, 0, 5}]])[\"Domain\"][[1, 2]]",
                0.5 * 3.14159265358979323846, 1e-7);
    /* a boundary-value problem with an unlisted unknown */
    check_close("y[1] /. First[NDSolve[{y'[x] == z[x], z'[x] == -y[x], y[0] == 0, y[1] == 1}, y, {x, 0, 1}]]",
                1.0, 1e-7);
#ifdef USE_MPFR
    check_ge("-Log[10, Abs[(x[1] /. First[NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, "
             "x, {t, 0, 1}, WorkingPrecision -> 30]]) - Cos[1]] + 10^-40]", 13.0);
#endif
}

/* NDSolveValue: expr with the solution substituted (it did not exist). */
static void test_ndsolvevalue(void) {
    check_close("NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1], {x, 0, 1}]", exp(1.0), 1e-7);
    check_head("NDSolveValue[{y'[x] == y[x], y[0] == 1}, y, {x, 0, 1}]", "InterpolatingFunction[");
    check_close("Last[NDSolveValue[{y'[x] == y[x], y[0] == 1}, {y[1], y'[1]}, {x, 0, 1}]]", exp(1.0), 1e-6);
    check_close("NDSolveValue[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, "
                "x[Pi] + y[Pi/2], {t, 0, 4}]", -2.0, 1e-6);
    check_close("NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, \"StopIntegration\"]}, "
                "y[\"Domain\"][[1, 2]], {t, 0, 5}]", log(2.0), 1e-7);
    check_close("NDSolveValue[{D[u[t, x], t] == D[u[t, x], x, x], u[0, x] == Sin[Pi x], u[t, 0] == 0, "
                "u[t, 1] == 0}, u[0.05, 0.5], {t, 0, 0.05}, {x, 0, 1}]", exp(-9.8696044010893586 * 0.05), 1e-3);
    check_close("NDSolveValue[{-u''[x] == Exp[2 x], u[0] == 0, u'[1] == 0}, u[1], {x, 0, 1}]",
                (1.0 + exp(2.0)) / 4.0, 1e-7);
#ifdef USE_MPFR
    check_ge("-Log[10, Abs[NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1], {x, 0, 1}, "
             "WorkingPrecision -> 30] - E] + 10^-40]", 25.0);
#endif
    /* nothing differentiated: unevaluated (NDSolveValue::dvnf) */
    check_head("NDSolveValue[{y[x] == 1}, y[1], {x, 0, 1}]", "NDSolveValue[");
    check_head("Attributes[NDSolveValue]", "List[Protected]");
}

/* Issue #161: a solver reads an equation between lists as the equations
 * between their elements -- {a, b} == {c, d} is a == c && b == d, recursively,
 * a non-list member broadcast, lists of unequal length False.  Expected values
 * are the reference kernel's answers. */
static void test_list_equations_thread(void) {
    /* reference: x(1) = 0.8414709608359352, y(1) = 0.540302319628085 */
    check_close("x[1.] /. First[NDSolve[{{x'[t], y'[t]} == {y[t], -x[t]}, {x[0], y[0]} == {0, 1}}, "
                "{x, y}, {t, 0, 1}]]", 0.8414709848, 1e-6);
    check_close("y[1.] /. First[NDSolve[{{x'[t], y'[t]} == {y[t], -x[t]}, {x[0], y[0]} == {0, 1}}, "
                "{x, y}, {t, 0, 1}]]", 0.5403023059, 1e-6);
    /* a vector-valued unknown: x[0] == {0, 1} is one equation, never broadcast */
    check_close("(x[1.] /. First[NDSolve[{x'[t] == {{0, 1}, {-1, 0}} . x[t], x[0] == {0, 1}}, x, {t, 0, 1}]])[[1]]",
                0.8414709848, 1e-6);
}

int main(void) {
    mute_stderr_once();
    symtab_init();
    core_init();

    TEST(test_scalar_linear);
    TEST(test_growth_and_logistic);
    TEST(test_higher_order);
    TEST(test_system);
    TEST(test_all_methods);
    TEST(test_stiff);
    TEST(test_method_equivalence);
    TEST(test_error_control);
    TEST(test_if_derivative);
    TEST(test_mpfr);
    TEST(test_result_shape);
    TEST(test_bvp);
    TEST(test_events);
    TEST(test_ndsolvevalue);
    TEST(test_list_equations_thread);
    TEST(test_unlisted_unknowns);

    if (failures == 0) printf("\nAll NDSolve tests passed.\n");
    else printf("\n%d NDSolve checks FAILED.\n", failures);
    return 0;   /* soft-assert convention: harness greps 'FAIL:' */
}
