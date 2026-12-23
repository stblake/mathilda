/* Unit tests for NDSolve at WorkingPrecision > MachinePrecision: every
 * method family at 30-100 digits (exact tableaux, extrapolation, implicit
 * Runge-Kutta of every coefficient family, BDF), the accuracy each delivers
 * against its goals, dense output between steps, events, and the methods
 * that are declined.
 *
 * Reference values: closed forms (Exp, Cos, the Kepler orbit's return to its
 * initial state after one period 2 Pi), mpmath.odefun at 70 digits (Van der
 * Pol, mu = 10 and 100, at t = 2), and for Robertson at t = 1000 two
 * independent 60/70-digit runs (Radau IIA and linearly implicit Euler
 * extrapolation) that agree to 55 digits and agree with scipy's Radau at
 * rtol = 1e-13 to its tolerance.
 *
 * Step counts are asserted as ceilings (efficiency is part of the contract:
 * a double-valued tableau or a machine-precision controller shows up as a
 * step count ten to a thousand times too large), never wall time.
 *
 * Hard asserts: the process exits non-zero on the first failure. */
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
    Expr* r = run(input);
    bool ok = false;
    if (r) {
        if (r->type == EXPR_REAL)         { *out = r->data.real; ok = true; }
        else if (r->type == EXPR_INTEGER) { *out = (double)r->data.integer; ok = true; }
#ifdef USE_MPFR
        else if (r->type == EXPR_MPFR)    { *out = mpfr_get_d(r->data.mpfr, MPFR_RNDN); ok = true; }
#endif
    }
    expr_free(r);
    return ok;
}

/* value >= lo (digits of agreement) */
static void check_ge(const char* what, const char* input, double lo) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s: %s -> not numeric\n", what, input); failures++; return; }
    if (!(v >= lo)) { printf("FAIL: %s: %.6g (expected >= %.6g)\n   %s\n", what, v, lo, input); failures++; }
    else printf("ok:   %s = %.4g (>= %.4g)\n", what, v, lo);
}
/* value <= hi (a step count) */
static void check_le(const char* what, const char* input, double hi) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s: %s -> not numeric\n", what, input); failures++; return; }
    if (!(v <= hi)) { printf("FAIL: %s: %.6g (expected <= %.6g)\n   %s\n", what, v, hi, input); failures++; }
    else printf("ok:   %s = %.6g (<= %.6g)\n", what, v, hi);
}
static void check_eq(const char* what, const char* input, const char* expected) {
    Expr* r = run(input);
    char* got = expr_to_string_fullform(r);
    if (!got || strcmp(got, expected) != 0) {
        printf("FAIL: %s: %s\n  expected: %s\n  got:      %s\n", what, input, expected, got ? got : "(null)");
        failures++;
    } else printf("ok:   %s\n", what);
    free(got);
    expr_free(r);
}

/* digits of agreement: -Log10 |a - b|, floored at 10^-400 */
#define DIG(a, b) "-Log[10, Abs[(" a ") - (" b ")] + 10^-400]"

/* The Kepler problem, e = 0.9, one period: q(2 Pi) = q(0), q'(2 Pi) = q'(0). */
static const char* KEPLER =
    "kep = {q1''[t] == -q1[t]/(q1[t]^2 + q2[t]^2)^(3/2), q2''[t] == -q2[t]/(q1[t]^2 + q2[t]^2)^(3/2),"
    " q1[0] == 1/10, q1'[0] == 0, q2[0] == 0, q2'[0] == Sqrt[19]};"
    "kepErr[m_, wp_] := Module[{s = NDSolve[kep, {q1, q2}, {t, 0, 2 Pi}, WorkingPrecision -> wp, Method -> m,"
    "   StepMonitor :> kepN++]}, Max[Abs[(q1[2 Pi] /. s[[1]]) - 1/10], Abs[(q2'[2 Pi] /. s[[1]]) - Sqrt[19]],"
    "   Abs[q2[2 Pi] /. s[[1]]], Abs[q1'[2 Pi] /. s[[1]]]]];"
    "kepDig[m_, wp_] := (kepN = 0; -Log[10, kepErr[m, wp] + 10^-400])";

/* ------------------------------------------------------------------ */
/* 1. Exact tableaux: no 1e-17 floor at 50 digits                       */
/* ------------------------------------------------------------------ */
static void test_exact_tableaux(void) {
    /* y' = y on [0, 1], every explicit pair at WP 50 with a 30-digit goal:
     * a pair typed in doubles floors at ~1e-17 */
    const char* pairs[] = { "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 4}",
                            "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 5}",
                            "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 7}",
                            "\"ExplicitRungeKutta\"", "\"DOP853\"", "\"RK45\"", NULL };
    char buf[512];
    for (int i = 0; pairs[i]; i++) {
        snprintf(buf, sizeof buf, DIG("y[1] /. First[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, "
                 "WorkingPrecision -> 50, PrecisionGoal -> 30, AccuracyGoal -> 30, Method -> %s, MaxSteps -> 10^6]]", "E"),
                 pairs[i]);
        char what[128]; snprintf(what, sizeof what, "exp WP50 goal 30, %s", pairs[i]);
        check_ge(what, buf, i == 0 ? 23.5 : 26.0);   /* RK4 (doubling) accumulates more */
    }
}

/* ------------------------------------------------------------------ */
/* 2. Every method family on the Kepler orbit, WP 30 (goal 15)          */
/* ------------------------------------------------------------------ */
/* The e = 0.9 orbit amplifies the local errors made at pericenter by two to
 * three orders of magnitude, so a 15-digit local goal gives 11-14 digits
 * after one period for every local-error-controlled method.  The reference
 * on this same metric (max over q, q' of the error at 2 Pi): Adams 10.3,
 * ExplicitRungeKutta 12.7 (206 steps), Extrapolation 11.2 (37), Gauss
 * ImplicitRungeKutta 15.2 (176), linearly implicit Euler 10.7 (78), BDF 8.5
 * (6225).  The bounds below are this implementation's digits less ~0.7, so
 * they catch a regression; the step ceilings catch a controller that has
 * fallen to machine-precision behaviour. */
static void test_kepler_methods(void) {
    run(KEPLER);
    struct { const char* m; double dig; double steps; } T[] = {
        { "Automatic",                                   13.3,   120 },
        { "\"Taylor\"",                                  13.3,   120 },
        { "\"ExplicitRungeKutta\"",                      10.0,   400 },
        { "\"Extrapolation\"",                           12.2,    60 },
        { "{\"Extrapolation\", Method -> \"ExplicitEuler\"}",         11.5,    90 },
        { "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}", 11.7,    90 },
        { "{\"Extrapolation\", Method -> \"LinearlyImplicitMidpoint\"}", 14.0, 60 },
        { "\"ImplicitRungeKutta\"",                      12.0,    50 },
        { "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaRadauIIACoefficients\"}", 11.1, 60 },
        { "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaRadauIACoefficients\"}", 11.4, 60 },
        { "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaLobattoIIIACoefficients\"}", 12.9, 80 },
        { "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaLobattoIIIBCoefficients\"}", 11.3, 80 },
        { "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaLobattoIIICCoefficients\"}", 12.0, 80 },
        { "\"StiffnessSwitching\"",                      11.7,    90 },
        { "\"BDF\"",                                      8.6, 12000 },
        { "\"Adams\"",                                   12.0,   900 },
        { NULL, 0, 0 }
    };
    char buf[512], what[256];
    for (int i = 0; T[i].m; i++) {
        snprintf(buf, sizeof buf, "kepDig[%s, 30]", T[i].m);
        snprintf(what, sizeof what, "Kepler WP30 digits, %s", T[i].m);
        check_ge(what, buf, T[i].dig);
        snprintf(what, sizeof what, "Kepler WP30 steps, %s", T[i].m);
        check_le(what, "kepN", T[i].steps);
    }
    /* Method -> Automatic is the same as no Method (it used to switch the
     * Taylor integrator off, and the solve fell to DOPRI5: 2779 steps) */
    run("kepN = 0; NDSolve[kep, {q1, q2}, {t, 0, 2 Pi}, WorkingPrecision -> 30, StepMonitor :> kepN++]; kepA = kepN");
    run("kepDig[Automatic, 30]");
    check_eq("Method -> Automatic == no Method (Taylor)", "kepN == kepA", "True");
}

/* ------------------------------------------------------------------ */
/* 3. Higher precision: 50 and 100 digits                               */
/* ------------------------------------------------------------------ */
static void test_high_precision(void) {
    run(KEPLER);
    check_ge("Kepler WP50 Extrapolation", "kepDig[\"Extrapolation\", 50]", 21.5);
    check_le("Kepler WP50 Extrapolation steps", "kepN", 80);
    check_ge("Kepler WP50 ERK8", "kepDig[\"ExplicitRungeKutta\", 50]", 20.0);
    check_le("Kepler WP50 ERK8 steps", "kepN", 5000);
    check_ge("Kepler WP50 Gauss", "kepDig[\"ImplicitRungeKutta\", 50]", 22.7);
    check_le("Kepler WP50 Gauss steps", "kepN", 80);
    check_ge("Kepler WP100 Extrapolation", "kepDig[\"Extrapolation\", 100]", 47.4);
    check_le("Kepler WP100 Extrapolation steps", "kepN", 150);
    check_ge("Kepler WP100 Taylor", "kepDig[Automatic, 100]", 48.5);
    /* x'' = -x to t = 10 at WP 60, goal 40, through extrapolation */
    check_ge("cos WP60 goal 40, Extrapolation",
             DIG("x[10] /. First[NDSolve[{x''[t] == -x[t], x[0] == 1, x'[0] == 0}, x, {t, 0, 10}, "
                 "WorkingPrecision -> 60, PrecisionGoal -> 40, AccuracyGoal -> 40, Method -> \"Extrapolation\"]]",
                 "Cos[10]"), 38.5);
    /* Automatic (Taylor) past the double range: the order is ln(1/tol)/2, not
     * capped at the 31 a node pair holds, and the tolerance is a logarithm
     * (it used to underflow to the 1e-300 floor: 300 digits on a 375 goal) */
    check_ge("exp WP750 Automatic (goal 375)",
             DIG("y[1] /. First[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, WorkingPrecision -> 750]]", "E"),
             372.0);
    /* interior nodes from the series keep the dense output at the goal when
     * the order exceeds the node pair's 31 */
    check_ge("dense output WP100 Automatic (goal 50)",
             "Module[{s = x /. First[NDSolve[{x''[t] == -x[t], x[0] == 1, x'[0] == 0}, x, {t, 0, 7}, "
             "WorkingPrecision -> 100]]}, -Log[10, Max[Table[Abs[s[k 7/101] - Cos[k 7/101]], {k, 1, 100}]]]]", 49.0);
    /* goals below the double range: 10^-320 is not a double */
    check_ge("exp WP400 goal 320, Extrapolation",
             DIG("y[1] /. First[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, "
                 "WorkingPrecision -> 400, PrecisionGoal -> 320, AccuracyGoal -> 320, Method -> \"Extrapolation\"]]",
                 "E"), 318.0);
}

/* ------------------------------------------------------------------ */
/* 4. Mildly stiff: Van der Pol mu = 10, 100 and Robertson              */
/* ------------------------------------------------------------------ */
static void test_stiff(void) {
    /* BDF at WP 50: its step-size floor was the machine 1e-14, above the
     * first step a 25-digit goal asks for -- NDSolve::ndsz at t = 0 */
    check_ge("VdP mu=10 WP50 BDF",
             "-Log[10, Abs[(u[2] /. First[NDSolve[{u'[t] == v[t], v'[t] == 10 (1 - u[t]^2) v[t] - u[t],"
             " u[0] == 2, v[0] == 0}, {u, v}, {t, 0, 2}, WorkingPrecision -> 50, Method -> \"BDF\", MaxSteps -> 10^6]])"
             " - 1.861068724852424083914766483867629364911698772167917671253160447216401`70]]", 21.0);
    run("vdpU[mu_, m_, wp_] := u[2] /. First[NDSolve[{u'[t] == v[t], v'[t] == mu (1 - u[t]^2) v[t] - u[t],"
        " u[0] == 2, v[0] == 0}, {u, v}, {t, 0, 2}, WorkingPrecision -> wp, Method -> m, MaxSteps -> 10^6]]");
    const char* U10 = "1.861068724852424083914766483867629364911698772167917671253160447216401";
    const char* U100 = "1.986614417731929427067169111696177580494258356777977036508685211446265";
    const char* M[] = { "Automatic", "\"Extrapolation\"",
                        "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}",
                        "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaRadauIIACoefficients\"}",
                        "\"Radau\"", "\"BDF\"", NULL };
    char buf[512], what[256], e1[96], e2[96];
    snprintf(e1, sizeof e1, "%s`70", U10);
    snprintf(e2, sizeof e2, "%s`70", U100);
    for (int i = 0; M[i]; i++) {
        double need = strstr(M[i], "BDF") || strstr(M[i], "\"Radau\"") ? 11.0 : 13.5;
        snprintf(buf, sizeof buf, "-Log[10, Abs[vdpU[10, %s, 30] - %s]]", M[i], e1);
        snprintf(what, sizeof what, "VdP mu=10 WP30, %s", M[i]);
        check_ge(what, buf, need);
        snprintf(buf, sizeof buf, "-Log[10, Abs[vdpU[100, %s, 30] - %s]]", M[i], e2);
        snprintf(what, sizeof what, "VdP mu=100 WP30, %s", M[i]);
        check_ge(what, buf, need);
    }
    /* Robertson to t = 1000 */
    run("robC[m_, wp_] := (robN = 0; c[1000] /. First[NDSolve[{a'[t] == -4/100 a[t] + 10^4 b[t] c[t],"
        " b'[t] == 4/100 a[t] - 10^4 b[t] c[t] - 3 10^7 b[t]^2, c'[t] == 3 10^7 b[t]^2,"
        " a[0] == 1, b[0] == 0, c[0] == 0}, {a, b, c}, {t, 0, 1000}, WorkingPrecision -> wp, Method -> m,"
        " MaxSteps -> 10^6, StepMonitor :> robN++]])");
    run("robRef = 0.6631234556369748301868979173714962280635336505160126002321414672114`60");
    /* Automatic: the Taylor series detects that its step is stability-
     * limited and hands over to Radau IIA (it took 669049 series steps) */
    const char* R[] = { "Automatic",
                        "{\"ImplicitRungeKutta\", \"Coefficients\" -> \"ImplicitRungeKuttaRadauIIACoefficients\"}",
                        "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}", "\"StiffnessSwitching\"", NULL };
    for (int i = 0; R[i]; i++) {
        snprintf(buf, sizeof buf, "-Log[10, Abs[robC[%s, 30] - robRef]]", R[i]);
        snprintf(what, sizeof what, "Robertson WP30, %s", R[i]);
        check_ge(what, buf, 13.0);
        snprintf(what, sizeof what, "Robertson WP30 steps, %s", R[i]);
        check_le(what, "robN", 800);
    }
}

/* ------------------------------------------------------------------ */
/* 5. Dense output between steps at the working precision               */
/* ------------------------------------------------------------------ */
static void test_dense_output(void) {
    const char* M[] = { "\"ExplicitRungeKutta\"", "\"Extrapolation\"", "\"ImplicitRungeKutta\"",
                        "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}", "\"BDF\"", "\"Adams\"", NULL };
    char buf[512], what[256];
    for (int i = 0; M[i]; i++) {
        /* the largest error at 101 interior points of x'' = -x on [0, 7] */
        snprintf(buf, sizeof buf,
                 "Module[{s = x /. First[NDSolve[{x''[t] == -x[t], x[0] == 1, x'[0] == 0}, x, {t, 0, 7}, "
                 "WorkingPrecision -> 40, Method -> %s, MaxSteps -> 10^6]]}, "
                 "-Log[10, Max[Table[Abs[s[k 7/101] - Cos[k 7/101]], {k, 1, 100}]]]]", M[i]);
        snprintf(what, sizeof what, "dense output WP40 (goal 20), %s", M[i]);
        check_ge(what, buf, strstr(M[i], "BDF") ? 14.0 : strstr(M[i], "Adams") ? 17.5 : 18.5);
    }
}

/* ------------------------------------------------------------------ */
/* 6. Events at the working precision                                   */
/* ------------------------------------------------------------------ */
static void test_step_monitor(void) {
    /* the StepMonitor sees the accepted node: t is bound to its time (with
     * the tape and compiled right-hand sides nothing else binds it) */
    check_eq("StepMonitor sees numeric t (Taylor)",
             "Module[{ts = {}}, NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, WorkingPrecision -> 30,"
             " StepMonitor :> AppendTo[ts, t]]; And @@ (NumericQ /@ ts) && Last[ts] == 1]", "True");
    check_eq("StepMonitor sees numeric t (Extrapolation)",
             "Module[{ts = {}}, NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, WorkingPrecision -> 30,"
             " Method -> \"Extrapolation\", StepMonitor :> AppendTo[ts, t]]; And @@ (NumericQ /@ ts) && Last[ts] == 1]",
             "True");
}

static void test_events(void) {
    const char* M[] = { "\"ExplicitRungeKutta\"", "\"Extrapolation\"", "\"ImplicitRungeKutta\"",
                        "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}", "\"Adams\"", "\"BDF\"", NULL };
    char buf[600], what[256];
    for (int i = 0; M[i]; i++) {
        /* x'' = -x stopped where x = 0: t = Pi/2 */
        snprintf(buf, sizeof buf,
                 "-Log[10, Abs[Last[First[(x /. First[NDSolve[{x''[t] == -x[t], x[0] == 1, x'[0] == 0, "
                 "WhenEvent[x[t] == 0, \"StopIntegration\"]}, x, {t, 0, 5}, WorkingPrecision -> 40, "
                 "Method -> %s]])[\"Domain\"]]] - Pi/2]]", M[i]);
        snprintf(what, sizeof what, "event time WP40, %s", M[i]);
        check_ge(what, buf, strstr(M[i], "BDF") ? 14.0 : 18.5);
        /* a bouncing ball: y'' = -1, y(0) = 1, velocity reversed at y = 0 */
        snprintf(buf, sizeof buf,
                 "-Log[10, Abs[(y[3] /. First[NDSolve[{y''[t] == -1, y[0] == 1, y'[0] == 0, "
                 "WhenEvent[y[t] == 0, y'[t] -> -y'[t]]}, y, {t, 0, 3}, WorkingPrecision -> 40, "
                 "Method -> %s]]) - (1 - (3 - 2 Sqrt[2])^2/2)]]", M[i]);
        snprintf(what, sizeof what, "bouncing ball WP40, %s", M[i]);
        check_ge(what, buf, strstr(M[i], "BDF") ? 14.0 : 18.0);
    }
}

/* ------------------------------------------------------------------ */
/* 7. Symplectic partitioned Runge-Kutta at the working precision        */
/* ------------------------------------------------------------------ */
static void test_sprk(void) {
    /* Kepler e = 0.5: the energy is conserved to the working precision (the
     * composition coefficients 1/(2 - 2^(1/(2k+1))) are computed in MPFR), the
     * orbit closes to the fixed step's accuracy */
    run("kep5 = {q1''[t] == -q1[t]/(q1[t]^2 + q2[t]^2)^(3/2), q2''[t] == -q2[t]/(q1[t]^2 + q2[t]^2)^(3/2),"
        " q1[0] == 1/2, q1'[0] == 0, q2[0] == 0, q2'[0] == Sqrt[3]}");
    const char* O[] = { "4", "6", "8", NULL };
    char buf[700], what[128];
    for (int i = 0; O[i]; i++) {
        snprintf(buf, sizeof buf,
                 "Module[{s = NDSolve[kep5, {q1, q2}, {t, 0, 2 Pi}, WorkingPrecision -> 30, MaxSteps -> 10^6,"
                 " Method -> {\"SymplecticPartitionedRungeKutta\", \"DifferenceOrder\" -> %s}]},"
                 " -Log[10, Abs[((q1'[t]^2 + q2'[t]^2)/2 - 1/Sqrt[q1[t]^2 + q2[t]^2] /. s[[1]] /. t -> 2 Pi) + 1/2] + 10^-60]]",
                 O[i]);
        snprintf(what, sizeof what, "SPRK order %s energy WP30", O[i]);
        check_ge(what, buf, 28.0);
        snprintf(buf, sizeof buf,
                 "Module[{s = NDSolve[kep5, {q1, q2}, {t, 0, 2 Pi}, WorkingPrecision -> 30, MaxSteps -> 10^6,"
                 " Method -> {\"SymplecticPartitionedRungeKutta\", \"DifferenceOrder\" -> %s}]},"
                 " -Log[10, Abs[(q1[2 Pi] /. s[[1]]) - 1/2] + Abs[q2[2 Pi] /. s[[1]]]]]", O[i]);
        snprintf(what, sizeof what, "SPRK order %s orbit closes WP30", O[i]);
        check_ge(what, buf, 9.5);
    }
    /* a first-order pendulum with the positions named */
    check_ge("SPRK pendulum energy, PositionVariables",
             "-Log[10, Abs[(p[10]^2/2 - Cos[x[10]] /. First[NDSolve[{x'[t] == p[t], p'[t] == -Sin[x[t]],"
             " x[0] == 1, p[0] == 0}, {x, p}, {t, 0, 10}, WorkingPrecision -> 30,"
             " Method -> {\"SymplecticPartitionedRungeKutta\", \"DifferenceOrder\" -> 8,"
             " \"PositionVariables\" -> {x[t]}}]]) + Cos[1]]]", 18.0);
    /* not separable: declined, unevaluated, with NDSolve::mpsprk */
    check_eq("SPRK on a non-separable system is declined",
             "Check[Head[NDSolve[{x'[t] == p[t] x[t], p'[t] == -x[t], x[0] == 1, p[0] == 0}, {x, p}, {t, 0, 1},"
             " WorkingPrecision -> 30, Method -> {\"SymplecticPartitionedRungeKutta\","
             " \"PositionVariables\" -> {x[t]}}]], 1, NDSolve::mpsprk]", "1");
}

/* ------------------------------------------------------------------ */
/* 8. A right-hand side outside the Taylor tape                         */
/* ------------------------------------------------------------------ */
static void test_nontape_rhs(void) {
    /* y' = BesselJ[0, t] y: compiled MPFR programs evaluate the RHS and the
     * Jacobian; y(1) = Exp[Integrate[BesselJ[0, t], {t, 0, 1}]] (mpmath, 40
     * digits).  The Jacobian D[f, y] used to be taken while y was bound to a
     * number by the interpreter path (D::ivar, and a finite-difference
     * fallback). */
    const char* M[] = { "\"Extrapolation\"", "\"BDF\"", "\"ImplicitRungeKutta\"", "\"Adams\"",
                        "{\"Extrapolation\", Method -> \"LinearlyImplicitEuler\"}", NULL };
    char buf[600], what[128];
    for (int i = 0; M[i]; i++) {
        snprintf(buf, sizeof buf,
                 "Check[-Log[10, Abs[(y[1] /. First[NDSolve[{y'[t] == BesselJ[0, t] y[t], y[0] == 1}, y, {t, -1, 1},"
                 " WorkingPrecision -> 30, Method -> %s]]) - 2.508614001743121979041671426886019515607`40]], -1]", M[i]);
        snprintf(what, sizeof what, "BesselJ RHS WP30 (no message), %s", M[i]);
        check_ge(what, buf, strstr(M[i], "BDF") ? 11.0 : 14.0);
    }
}

/* ------------------------------------------------------------------ */
/* 9. Declined methods stay unevaluated                                  */
/* ------------------------------------------------------------------ */
static void test_declined(void) {
    check_eq("OrthogonalProjection at WP30 is declined",
             "Head[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, WorkingPrecision -> 30, "
             "Method -> \"OrthogonalProjection\"]]", "NDSolve");
    check_eq("a declined method says so (NDSolve::mpmeth)",
             "Check[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, WorkingPrecision -> 30, "
             "Method -> \"Projection\"]; 0, 1, NDSolve::mpmeth]", "1");
    /* a named high-precision method is not reported unknown */
    check_eq("Extrapolation at WP30 is known (no NDSolve::method)",
             "Check[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, WorkingPrecision -> 30, "
             "Method -> \"Extrapolation\"]; 0, 1]", "0");
}

int main(void) {
    test_mute_messages();
    symtab_init();
    core_init();

    TEST(test_exact_tableaux);
    TEST(test_kepler_methods);
    TEST(test_high_precision);
    TEST(test_stiff);
    TEST(test_dense_output);
    TEST(test_step_monitor);
    TEST(test_events);
    TEST(test_sprk);
    TEST(test_nontape_rhs);
    TEST(test_declined);

    if (failures == 0) printf("\nAll NDSolve WorkingPrecision tests passed.\n");
    else printf("\n%d checks FAILED.\n", failures);
    return failures == 0 ? 0 : 1;
}
