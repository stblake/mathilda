/* Unit tests for NDSolve's discontinuity processing (ndsolve_discont.c and
 * its event-layer hooks in ndsolve_events.c).
 *
 * A right-hand side with a switching function (Sign, UnitStep, If,
 * Piecewise, Which, Boole, comparisons; Floor, Ceiling, Round, Mod; Abs, Max,
 * Min, Clip, Ramp) is integrated with each switch frozen to its branch, the
 * surfaces are located as events, and a solution that meets a surface the
 * field points into from both sides slides along it (Filippov).  Before this,
 * y' == -Sign[y - 1/2] stopped with NDSolve::ndsz at t = 0.5 under every
 * method and its solution extrapolated to -9.9e24 at t = 2.
 *
 * Every expected value is a closed form (derived in the comments), or for the
 * bouncing ball with quadratic drag the value two independent 30-digit runs
 * agree on to 1e-13.  Load-independent: accuracy, the solution's domain, and
 * step counts as cliff detectors only.  Hard asserts: the process exits
 * non-zero on any failure. */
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

static Expr* run(const char* input) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

static bool eval_double(const char* input, double* out) {
    char buf[4096];
    snprintf(buf, sizeof buf, "N[%s]", input);
    Expr* r = run(buf);
    bool ok = false;
    if (r) {
        if (r->type == EXPR_REAL)         { *out = r->data.real; ok = true; }
        else if (r->type == EXPR_INTEGER) { *out = (double)r->data.integer; ok = true; }
    }
    expr_free(r);
    return ok;
}

/* |input - exact| <= tol */
static void check_near(const char* input, const char* exact, double tol) {
    char buf[4096];
    snprintf(buf, sizeof buf, "Abs[(%s) - (%s)]", input, exact);
    double v;
    if (!eval_double(buf, &v)) { printf("FAIL: %s -> not numeric\n", input); failures++; return; }
    if (!(v <= tol)) { printf("FAIL: %s -> error %.3g vs %s (want <= %.1g)\n", input, v, exact, tol); failures++; }
    else printf("ok:   %s  (error %.2g)\n", input, v);
}

static void check_le(const char* input, double bound) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric\n", input); failures++; return; }
    if (!(v <= bound)) { printf("FAIL: %s -> %.6g (want <= %.3g)\n", input, v, bound); failures++; }
    else printf("ok:   %s = %.6g\n", input, v);
}

static void check_true(const char* input) {
    Expr* r = run(input);
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    if (!ok) { char* s = r ? expr_to_string(r) : NULL; printf("FAIL: %s -> %s\n", input, s ? s : "NULL"); free(s); failures++; }
    else printf("ok:   %s\n", input);
    expr_free(r);
}

static void exec(const char* input) { expr_free(run(input)); }

/* Every method family: the self-driven explicit driver (Automatic and the
 * named pairs), the stiff loop (BDF, Radau, LSODA, IRK, StiffnessSwitching),
 * the multistep Adams, extrapolation and the classic one-step driver. */
static const char* METHODS[] = {
    "Automatic", "\"RK45\"", "\"DOP853\"", "\"BDF\"", "\"Radau\"", "\"LSODA\"",
    "\"ExplicitRungeKutta\"", "\"StiffnessSwitching\"", "\"Adams\"", "\"ImplicitRungeKutta\"",
    "\"RK23\"", "\"Extrapolation\"", "\"ImplicitTrapezoid\"", NULL
};

/* f = NDSolveValue[eqs, u, range, Method -> m]; f[at] against exact, and the
 * domain is the whole range (no ndsz / mxst cut it short). */
static void each_method(const char* eqs, const char* u, const char* range, const char* lo, const char* hi,
                        const char* at, const char* exact, double tol) {
    for (int i = 0; METHODS[i]; i++) {
        char buf[4096];
        snprintf(buf, sizeof buf, "f = NDSolveValue[%s, %s, %s, Method -> %s];", eqs, u, range, METHODS[i]);
        exec(buf);
        printf("      Method -> %s\n", METHODS[i]);
        snprintf(buf, sizeof buf, "f[\"Domain\"] == {{%s, %s}}", lo, hi);
        check_true(buf);
        snprintf(buf, sizeof buf, "f[%s]", at);
        check_near(buf, exact, tol);
    }
}

/* y' == -Sign[y - 1/2], y(0) = 1: y = 1 - t to t = 1/2, then the field points
 * into y = 1/2 from both sides and the solution slides there (Sign -> 0). */
static void test_sign_sliding(void) {
    const char* eq = "{y'[t] == -Sign[y[t] - 0.5], y[0] == 1}";
    each_method(eq, "y", "{t, 0, 2}", "0.", "2.", "2", "1/2", 1e-12);
    each_method(eq, "y", "{t, 0, 2}", "0.", "2.", "0.3", "0.7", 1e-9);
    /* the reported problem itself, and its cost: the reference takes 16
     * steps; unprocessed, Mathilda stopped at t = 0.5 after a BDF hand-off */
    check_near("NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[0] == 1}, y[2], {t, 0, 2}]", "0.5", 1e-14);
    exec("c = 0; NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[0] == 1}, y[2], {t, 0, 2}, StepMonitor :> c++];");
    check_le("c", 40);
    check_true("NDSolve`DiscontinuityStatistics[][\"SlidingModes\"] == 1");
    /* the stiffness watchdog does not mistake the surface for stiffness */
    check_true("Internal`NDSolveStatistics[][\"StiffnessDetected\"] === False");
    /* the slopes on both sides of the switch: a repeated abscissa */
    exec("f = NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[0] == 1}, y, {t, 0, 2}];");
    check_near("f'[0.4]", "-1", 1e-9);
    check_near("f'[0.6]", "0", 1e-12);
    /* backward from the surface, and from an interior initial point */
    check_near("NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[1] == 1}, y[0], {t, 0, 3}]", "2", 1e-9);
    check_near("NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[1] == 1}, y[3], {t, 0, 3}]", "1/2", 1e-12);
    /* on the surface at the initial point: repulsive (Sign[y]) leaves it on
     * the side the field points to, attractive (-Sign[y]) slides */
    check_near("NDSolveValue[{y'[t] == Sign[y[t]], y[0] == 0}, y[1], {t, 0, 1}]", "1", 1e-9);
    check_near("NDSolveValue[{y'[t] == -Sign[y[t]], y[0] == 0}, y[1], {t, 0, 1}]", "0", 1e-12);
}

/* Time switches: UnitStep[t - 1] forcing, Floor[t] steps, Piecewise in t. */
static void test_time_switches(void) {
    each_method("{y'[t] == UnitStep[t - 1], y[0] == 0}", "y", "{t, 0, 2}", "0.", "2.", "2", "1", 1e-11);
    each_method("{y'[t] == Floor[t], y[0] == 0}", "y", "{t, 0, 3.5}", "0.", "3.5", "3.5", "9/2", 1e-11);
    check_near("NDSolveValue[{y'[t] == UnitStep[t - 1], y[0] == 0}, y[0.5], {t, 0, 2}]", "0", 1e-14);
    check_near("NDSolveValue[{y'[t] == Floor[t], y[0] == 0}, y[1.5], {t, 0, 3.5}]", "1/2", 1e-12);
    /* the breakpoints are located to the rounding of t */
    exec("f = NDSolveValue[{y'[t] == Floor[t], y[0] == 0}, y, {t, 0, 3.5}];");
    check_le("Min[Abs[Flatten[f[\"Grid\"]] - 2]]", 1e-14);
    /* Piecewise in t: 1 to t = 1, -1 to t = 2, then 0 */
    const char* pw = "{y'[t] == Piecewise[{{1, t < 1}, {-1, t < 2}}, 0], y[0] == 0}";
    each_method(pw, "y", "{t, 0, 3}", "0.", "3.", "3", "0", 1e-11);
    check_near("NDSolveValue[{y'[t] == Piecewise[{{1, t < 1}, {-1, t < 2}}, 0], y[0] == 0}, y[1], {t, 0, 3}]", "1", 1e-11);
    /* Mod[t, 1] = t - Floor[t]: y(1.5) = 1/2 + 1/8, y(3) = 3/2 (a switch at the
     * end of the range adds no node there) */
    check_near("NDSolveValue[{y'[t] == Mod[t, 1], y[0] == 0}, y[1.5], {t, 0, 3}]", "5/8", 1e-11);
    check_near("NDSolveValue[{y'[t] == Mod[t, 1], y[0] == 0}, y[3], {t, 0, 3}]", "3/2", 1e-11);
    /* many crossings inside one frozen step: y' == Sign[Sin[50 t]] is a
     * triangle wave, y(3) = 48 Pi/50 - 3 (the step is 0.3, the half period
     * 0.063) */
    check_near("NDSolveValue[{y'[t] == Sign[Sin[50 t]], y[0] == 0}, y[3], {t, 0, 3}]", "48 Pi/50 - 3", 1e-11);
    check_near("NDSolveValue[{y'[t] == Sign[Sin[50 t]], y[0] == 0}, y[3], {t, 0, 3}, Method -> \"BDF\"]",
               "48 Pi/50 - 3", 1e-10);
    check_near("NDSolveValue[{y'[t] == UnitStep[Sin[50 t]], y[0] == 0}, y[3], {t, 0, 3}, Method -> \"DOP853\"]",
               "24 Pi/50", 1e-11);
}

/* If / Which / Boole / Clip / Round: state switches. */
static void test_state_switches(void) {
    /* If[y > 0, -1, 1]: y = 1 - t, then slides at 0 */
    each_method("{y'[t] == If[y[t] > 0, -1, 1], y[0] == 1}", "y", "{t, 0, 2}", "0.", "2.", "2", "0", 1e-12);
    /* Which: y = 2t to y = 1 (t = 1/2), y' = 1 to y = 2 (t = 3/2), slides at 2 */
    const char* wh = "{y'[t] == Which[y[t] < 1, 2, y[t] < 2, 1, True, -y[t]], y[0] == 0}";
    check_near("NDSolveValue[" "{y'[t] == Which[y[t] < 1, 2, y[t] < 2, 1, True, -y[t]], y[0] == 0}" ", y[1], {t, 0, 3}]", "3/2", 1e-11);
    each_method(wh, "y", "{t, 0, 3}", "0.", "3.", "3", "2", 1e-11);
    /* Boole[y < 1] - y/10: y = 10(1 - E^(-t/10)) until y = 1, then slides */
    check_near("NDSolveValue[{y'[t] == Boole[y[t] < 1] - y[t]/10, y[0] == 0}, y[1], {t, 0, 5}]",
               "10 (1 - Exp[-1/10])", 1e-8);
    check_near("NDSolveValue[{y'[t] == Boole[y[t] < 1] - y[t]/10, y[0] == 0}, y[5], {t, 0, 5}]", "1", 1e-12);
    /* Clip[y - 2, {-1, 1}], y(0) = 5/2: y - 2 = E^t/2 to t = Log[2], then y' = 1 */
    check_near("NDSolveValue[{y'[t] == Clip[y[t] - 2, {-1, 1}], y[0] == 2.5}, y[3], {t, 0, 3}]",
               "6 - Log[2]", 1e-7);
    check_near("NDSolveValue[{y'[t] == Clip[y[t] - 2, {-1, 1}], y[0] == 2.5}, y[3], {t, 0, 3}, Method -> \"DOP853\"]",
               "6 - Log[2]", 1e-9);
    /* 1 - Round[y]/2: y' = 1 to y = 1/2, 1/2 to y = 3/2 (t = 5/2), then 0 */
    check_near("NDSolveValue[{y'[t] == 1 - Round[y[t]]/2, y[0] == 0}, y[1], {t, 0, 3}]", "3/4", 1e-11);
    check_near("NDSolveValue[{y'[t] == 1 - Round[y[t]]/2, y[0] == 0}, y[3], {t, 0, 3}]", "3/2", 1e-10);
    /* a field nonlinear in the switch (the Filippov combination is not the
     * switch's equivalent value): Exp[Sign[1/2 - y]] - 3/2 slides at 1/2 */
    check_near("NDSolveValue[{y'[t] == Exp[Sign[0.5 - y[t]]] - 1.5, y[0] == 0}, y[3], {t, 0, 3}]", "1/2", 1e-12);
    /* a branch undefined beyond its surface (Sqrt of a negative): the choice
     * stays live; y = (1 - t/2)^2 to t = 2, then 0 (the reference: 0.25) */
    check_near("NDSolveValue[{y'[t] == If[y[t] > 0, -Sqrt[y[t]], 0], y[0] == 1}, y[1.5], {t, 0, 3}]",
               "1/16", 1e-7);
    check_le("Abs[NDSolveValue[{y'[t] == If[y[t] > 0, -Sqrt[y[t]], 0], y[0] == 1}, y[3], {t, 0, 3}]]", 1e-6);
    check_true("NDSolveValue[{y'[t] == If[y[t] > 0, -Sqrt[y[t]], 0], y[0] == 1}, y, {t, 0, 3}][\"Domain\"] == {{0., 3.}}");
}

/* Kinks (continuous, the derivative switches): Abs and Max. */
static void test_kinks(void) {
    /* y' == Abs[y] - 1/2, y(0) = 1 stays positive: y = 1/2 + E^t/2 */
    each_method("{y'[t] == Abs[y[t]] - 0.5, y[0] == 1}", "y", "{t, 0, 3}", "0.", "3.", "3",
                "1/2 + Exp[3]/2", 2e-5);
    /* Max[y, 1/2] - y^2, y(0) = 0: y = Tanh[t/Sqrt[2]]/Sqrt[2] to y = 1/2 at
     * t1 = Sqrt[2] ArcTanh[1/Sqrt[2]], then the logistic 1/(1 + E^(t1 - t)) */
    const char* mx = "{y'[t] == Max[y[t], 0.5] - y[t]^2, y[0] == 0}";
    each_method(mx, "y", "{t, 0, 3}", "0.", "3.", "1", "Tanh[1/Sqrt[2]]/Sqrt[2]", 5e-6);
    each_method(mx, "y", "{t, 0, 3}", "0.", "3.", "3", "1/(1 + Exp[Sqrt[2] ArcTanh[1/Sqrt[2]] - 3])", 5e-6);
    /* a crossing of Abs: y' == -Abs[y] - 1, y(0) = 1: y = 2 E^-t - 1 to
     * t = Log[2], then y' = y - 1, y = 1 - E^t/2 */
    check_near("NDSolveValue[{y'[t] == -Abs[y[t]] - 1, y[0] == 1}, y[2], {t, 0, 2}, Method -> \"DOP853\"]",
               "1 - Exp[2]/2", 1e-8);
    check_near("NDSolveValue[{y'[t] == -Abs[y[t]] - 1, y[0] == 1}, y[2], {t, 0, 2}]", "1 - Exp[2]/2", 1e-6);
}

/* Mechanical systems: Coulomb friction (stick-slip), a relay, a 2-D sliding
 * segment, a bouncing ball with quadratic drag. */
static void test_mechanics(void) {
    /* x'' == -x - Sign[x']/10, x(0) = 1: half swings about +-1/10 with
     * amplitudes 9/10, 7/10, 5/10, 3/10, 1/10; then stuck at x = 0 from 5 Pi.
     * x(5) = -1/10 - 7/10 Cos[5 - Pi] */
    const char* cf = "{x''[t] == -x[t] - 0.1 Sign[x'[t]], x[0] == 1, x'[0] == 0}";
    each_method(cf, "x", "{t, 0, 20}", "0.", "20.", "5", "-1/10 - 7/10 Cos[5 - Pi]", 2e-6);
    exec("f = NDSolveValue[{x''[t] == -x[t] - 0.1 Sign[x'[t]], x[0] == 1, x'[0] == 0}, x, {t, 0, 20}];");
    check_le("Abs[f[20]]", 1e-6);
    check_le("Abs[f'[20]]", 1e-9);
    check_true("NDSolve`DiscontinuityStatistics[][\"SlidingModes\"] >= 1");
    /* stick-slip: friction 1/2 from x = 2 sticks at x = 0 at t = 2 Pi */
    exec("f = NDSolveValue[{x''[t] == -x[t] - 0.5 Sign[x'[t]], x[0] == 2, x'[0] == 0}, x, {t, 0, 20}];");
    check_near("f[5]", "-1/2 - 1/2 Cos[5 - Pi]", 1e-7);
    check_le("Abs[f[10]] + Abs[f[20]]", 1e-6);
    /* the relay x'' == -Sign[x]: quarter period Sqrt[2], x(10) = 80 Sqrt[2] - 113 */
    each_method("{x'[t] == v[t], v'[t] == -Sign[x[t]], x[0] == 1, v[0] == 0}", "x", "{t, 0, 10}",
                "0.", "10.", "10", "80 Sqrt[2] - 113", 1e-7);
    /* x' == -Sign[x] + 1/2, z' == x - z: x reaches 0 at t = 2 and slides;
     * z = 3/2 - t/2 - 3/2 E^-t to t = 2, then decays: z(4) = (1/2 - 3/2 E^-2) E^-2 */
    each_method("{x'[t] == -Sign[x[t]] + 0.5, z'[t] == x[t] - z[t], x[0] == 1, z[0] == 0}", "z",
                "{t, 0, 4}", "0.", "4.", "4", "(1/2 - 3/2 Exp[-2]) Exp[-2]", 1e-7);
    /* a sliding value that varies along the surface: x' == -Sign[x] + y,
     * y = -9/10 + 3t/10; sliding while |y| < 1, x = 3/20 (t - 19/3)^2 after */
    exec("f = NDSolveValue[{x'[t] == -Sign[x[t]] + y[t], y'[t] == 0.3, x[0] == 1, y[0] == -0.9}, x, {t, 0, 10}];");
    check_le("Abs[f[5]]", 1e-9);
    check_near("f[10]", "3/20 (10 - 19/3)^2", 1e-8);
    /* the bouncing ball with quadratic drag: every reset flips the sign of
     * y' and with it the branch of Abs[y'] (reconciled after the reset).
     * Oracle: two 30-digit runs, processed and not, agree to 1e-13. */
    const char* ball = "{y''[t] == -9.8 - 0.1 y'[t] Abs[y'[t]], y[0] == 1, y'[0] == 0, "
                       "WhenEvent[y[t] == 0, y'[t] -> -0.9 y'[t]]}";
    char buf[1024];
    snprintf(buf, sizeof buf, "NDSolveValue[%s, y[1], {t, 0, 3}]", ball);
    check_near(buf, "0.5423294097533644", 1e-7);
    snprintf(buf, sizeof buf, "NDSolveValue[%s, y[3], {t, 0, 3}]", ball);
    check_near(buf, "0.1876270698259425", 1e-7);
    check_true("NDSolve`DiscontinuityStatistics[][\"Reconciliations\"] >= 4");
    /* a StopIntegration while sliding: the frozen field takes steps that end
     * an ulp short of the event, and the domain still ends at it */
    check_true("NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[0] == 1, WhenEvent[t == 1.5, \"StopIntegration\"]}, "
               "y, {t, 0, 2}][\"Domain\"] == {{0., 1.5}}");
    /* a WhenEvent at the same time as a switch */
    check_near("NDSolveValue[{y'[t] == UnitStep[t - 1], y[0] == 0, WhenEvent[t == 1, a = t]}, y[2], {t, 0, 2}]",
               "1", 1e-11);
}

/* A switch inside a stiff system. */
static void test_stiff(void) {
    /* y' == -1000 (y - UnitStep[t - 1]): y = 0, then relaxes to 1 */
    check_near("NDSolveValue[{y'[t] == -1000 (y[t] - UnitStep[t - 1]), y[0] == 0}, y[2], {t, 0, 2}, Method -> \"BDF\"]",
               "1", 1e-7);
    check_near("NDSolveValue[{y'[t] == -1000 (y[t] - UnitStep[t - 1]), y[0] == 0}, y[0.5], {t, 0, 2}, Method -> \"BDF\"]",
               "0", 1e-12);
    check_near("NDSolveValue[{y'[t] == -1000 (y[t] - UnitStep[t - 1]), y[0] == 0}, y[2], {t, 0, 2}]", "1", 1e-7);
    /* a sliding component coupled to a stiff one */
    check_near("NDSolveValue[{y'[t] == -1000 (y[t] - z[t]), z'[t] == -Sign[z[t] - 0.5], y[0] == 0, z[0] == 1}, "
               "y[2], {t, 0, 2}, Method -> \"BDF\"]", "1/2", 1e-7);
    check_near("NDSolveValue[{y'[t] == -1000 (y[t] - z[t]), z'[t] == -Sign[z[t] - 0.5], y[0] == 0, z[0] == 1}, "
               "y[2], {t, 0, 2}, Method -> \"Radau\"]", "1/2", 1e-7);
    /* a large linear system (the BLAS operator path) with a time switch */
    exec("n = 40; A = Normal[SparseArray[{Band[{1, 1}] -> -2., Band[{1, 2}] -> 1., Band[{2, 1}] -> 1.}, {n, n}]];");
    exec("u1 = NDSolveValue[{u'[t] == A.u[t] + UnitStep[t - 1] ConstantArray[1., n], u[0] == ConstantArray[0., n]}, "
         "u[3], {t, 0, 3}, PrecisionGoal -> 10, AccuracyGoal -> 10];");
    exec("u2 = NDSolveValue[{u'[t] == A.u[t], u[0] == ConstantArray[0., n]}, u[1], {t, 0, 1}];");
    exec("u3 = NDSolveValue[{u'[t] == A.u[t] + ConstantArray[1., n], u[1] == u2}, u[3], {t, 1, 3}, "
         "PrecisionGoal -> 10, AccuracyGoal -> 10];");
    check_le("Max[Abs[u1 - u3]]", 1e-7);
}

/* WorkingPrecision -> 30, every MPFR driver. */
static void test_mpfr(void) {
    static const char* M[] = { "Automatic", "\"ExplicitRungeKutta\"", "\"BDF\"", "\"Radau\"", "\"Adams\"",
                               "\"Extrapolation\"", "\"ImplicitRungeKutta\"", "\"Taylor\"", NULL };
    static const double TOLS[] = { 1e-16, 1e-13, 1e-10, 1e-11, 1e-14, 1e-16, 1e-11, 1e-16 };
    char buf[2048];
    for (int i = 0; M[i]; i++) {
        printf("      WorkingPrecision -> 30, Method -> %s\n", M[i]);
        snprintf(buf, sizeof buf, "NDSolveValue[{y'[t] == -Sign[y[t] - 1/2], y[0] == 1}, y[2], {t, 0, 2}, "
                 "WorkingPrecision -> 30, Method -> %s]", M[i]);
        check_near(buf, "1/2", 1e-25);
        snprintf(buf, sizeof buf, "NDSolveValue[{x''[t] == -x[t] - 1/10 Sign[x'[t]], x[0] == 1, x'[0] == 0}, x[5], "
                 "{t, 0, 20}, WorkingPrecision -> 30, Method -> %s]", M[i]);
        check_near(buf, "-1/10 - 7/10 Cos[5 - Pi]", TOLS[i]);
        snprintf(buf, sizeof buf, "NDSolveValue[{y'[t] == Floor[t], y[0] == 0}, y[7/2], {t, 0, 7/2}, "
                 "WorkingPrecision -> 30, Method -> %s]", M[i]);
        check_near(buf, "9/2", 1e-25);
        snprintf(buf, sizeof buf, "NDSolveValue[{x'[t] == v[t], v'[t] == -Sign[x[t]], x[0] == 1, v[0] == 0}, x[10], "
                 "{t, 0, 10}, WorkingPrecision -> 30, Method -> %s]", M[i]);
        check_near(buf, "80 Sqrt[2] - 113", TOLS[i]);
    }
    check_near("NDSolveValue[{y'[t] == Abs[y[t]] - 1/2, y[0] == 1}, y[3], {t, 0, 3}, WorkingPrecision -> 30]",
               "1/2 + Exp[3]/2", 1e-25);
    /* many crossings per (large) Taylor step */
    check_near("NDSolveValue[{y'[t] == Sign[Sin[50 t]], y[0] == 0}, y[3], {t, 0, 3}, WorkingPrecision -> 30]",
               "48 Pi/50 - 3", 1e-25);
    check_near("NDSolveValue[{y'[t] == Sign[Sin[50 t]], y[0] == 0}, y[3], {t, 0, 3}, WorkingPrecision -> 30, "
               "Method -> \"BDF\"]", "48 Pi/50 - 3", 1e-25);
}

/* The option, the statistics, and problems without a switch. */
static void test_option_and_smooth(void) {
    /* off: the surface is not processed, the call still runs (no moptx) */
    exec("r = Quiet[NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[0] == 1}, y[0.3], {t, 0, 2}, "
         "Method -> {Automatic, \"DiscontinuityProcessing\" -> False}]];");
    check_true("NumberQ[r]");
    check_true("NDSolve`DiscontinuityStatistics[][\"Switches\"] == 0");
    exec("r = Quiet[NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[0] == 1}, y[0.3], {t, 0, 2}, "
         "Method -> {\"RK45\", \"DiscontinuityProcessing\" -> False}]];");
    check_true("NumberQ[r]");
    exec("r = NDSolveValue[{y'[t] == -Sign[y[t] - 0.5], y[0] == 1}, y[2], {t, 0, 2}, "
         "Method -> {\"BDF\", \"DiscontinuityProcessing\" -> True}];");
    check_near("r", "1/2", 1e-12);
    check_true("NDSolve`DiscontinuityStatistics[][\"Switches\"] == 1");
    /* a problem without a switching function is left exactly as it was: the
     * same steps with processing on and off */
    exec("c1 = 0; NDSolveValue[{y''[t] == -y[t] + Cos[t]/10, y[0] == 1, y'[0] == 0}, y[10], {t, 0, 10}, "
         "StepMonitor :> c1++];");
    check_true("NDSolve`DiscontinuityStatistics[][\"Switches\"] == 0");
    exec("c2 = 0; NDSolveValue[{y''[t] == -y[t] + Cos[t]/10, y[0] == 1, y'[0] == 0}, y[10], {t, 0, 10}, "
         "StepMonitor :> c2++, Method -> {\"DiscontinuityProcessing\" -> False}];");
    check_true("c1 == c2 && c1 > 0");
    /* ... also with the method named: {Automatic, "DiscontinuityProcessing" -> False}
     * left {Automatic}, read as a configured ExplicitRungeKutta (29 steps, not 31) */
    exec("c3 = 0; NDSolveValue[{y''[t] == -y[t] + Cos[t]/10, y[0] == 1, y'[0] == 0}, y[10], {t, 0, 10}, "
         "StepMonitor :> c3++, Method -> {Automatic, \"DiscontinuityProcessing\" -> False}];");
    check_true("c1 == c3");
    /* a switch under a function not defined for every real argument stays
     * live: Max[p, 0]^(3/2) frozen to p^(3/2) is complex just past p = 0 */
    check_true("(NDSolveValue[{p''[x] == Max[p[x], 0]^(3/2), p[0] == 1, p'[0] == -2}, p[3], {x, 0, 3}]; "
               "NDSolve`DiscontinuityStatistics[][\"Switches\"] == 0)");
    check_near("NDSolveValue[{p''[x] == Max[p[x], 0]^(3/2), p[0] == 1, p'[0] == -2}, p[3], {x, 0, 3}, "
               "WorkingPrecision -> 30, PrecisionGoal -> 20, AccuracyGoal -> 20]", "-439886346180787251864/10^20", 1e-17);
    check_true("NDSolveValue[{y'[t] == Sqrt[Abs[y[t]]] - 1, y[0] == 0.5}, y, {t, 0, 3}][\"Domain\"] == {{0., 3.}}");
    /* a constant switching function is no switch */
    check_true("(NDSolveValue[{y'[t] == Sign[Pi - 3] y[t], y[0] == 1}, y[1], {t, 0, 1}]; "
               "NDSolve`DiscontinuityStatistics[][\"Switches\"] == 0)");
    /* the solution is returned for the requested unknowns only */
    check_true("Length[First[NDSolve[{x'[t] == v[t], v'[t] == -Sign[x[t]], x[0] == 1, v[0] == 0}, x, {t, 0, 1}]]] == 1");
    /* vector unknowns thread into components, each with its own surface */
    check_le("Max[Abs[NDSolveValue[{y'[t] == -Sign[y[t] - {0.5, 0.2}], y[0] == {1, 1}}, y[2], {t, 0, 2}] - {0.5, 0.2}]]",
             1e-12);
    /* ParametricNDSolveValue */
    check_near("ParametricNDSolveValue[{y'[t] == -Sign[y[t] - pa], y[0] == 1}, y[2], {t, 0, 2}, {pa}][0.2]", "0.2", 1e-12);
}

int main(void) {
    test_mute_messages();
    symtab_init();
    core_init();

    TEST(test_sign_sliding);
    TEST(test_time_switches);
    TEST(test_state_switches);
    TEST(test_kinks);
    TEST(test_mechanics);
    TEST(test_stiff);
    TEST(test_mpfr);
    TEST(test_option_and_smooth);

    if (failures == 0) printf("\nAll NDSolve discontinuity-processing tests passed.\n");
    else printf("\n%d checks FAILED.\n", failures);
    return failures == 0 ? 0 : 1;
}
