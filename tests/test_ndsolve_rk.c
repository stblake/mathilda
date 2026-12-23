/* Unit tests for NDSolve's explicit one-step family (ndsolve_rk*.c,
 * ndsolve_euler.c): the ExplicitRungeKutta pairs of orders 1-9 and their
 * sub-options, the scipy names RK23 / RK45 / DOP853 / Dopri5 / Dop853,
 * ExplicitEuler / ExplicitMidpoint / ExplicitModifiedMidpoint, Extrapolation,
 * DoubleStep, Projection, OrthogonalProjection,
 * SymplecticPartitionedRungeKutta, Composition, Splitting and LocallyExact.
 *
 * Load-independent: every assertion is on accuracy or on step / evaluation
 * counts (NDSolve`ExplicitStatistics[]).  Expected values are closed forms,
 * scipy's solve_ivp step counts for the same pair at the same tolerance
 * (rtol = atol = 1e-8: RK23 1136, RK45 94, DOP853 17 steps on the harmonic
 * oscillator over [0, 10]), or -- for the fixed-step geometric methods,
 * which are deterministic maps -- the end-point error of the same map as
 * computed independently (the reference's values agree to all digits shown).
 *
 * Hard asserts: the process exits non-zero on any failure. */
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
    }
    expr_free(r);
    return ok;
}

static void check_le(const char* input, double bound) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric\n", input); failures++; return; }
    if (!(v <= bound)) { printf("FAIL: %s -> %.6g (want <= %.3g)\n", input, v, bound); failures++; }
    else printf("ok:   %s = %.6g\n", input, v);
}

static void check_range(const char* input, double lo, double hi) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric\n", input); failures++; return; }
    if (!(v >= lo && v <= hi)) { printf("FAIL: %s -> %.10g (want [%g, %g])\n", input, v, lo, hi); failures++; }
    else printf("ok:   %s = %.10g\n", input, v);
}

static void check_rel(const char* input, double expected, double rtol) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric\n", input); failures++; return; }
    if (!(fabs(v - expected) <= rtol * fabs(expected))) {
        printf("FAIL: %s -> %.15g (expected %.15g, rel %.1e)\n", input, v, expected, rtol); failures++;
    } else printf("ok:   %s = %.12g\n", input, v);
}

static void check_true(const char* input) {
    Expr* r = run(input);
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    if (!ok) { char* s = r ? expr_to_string(r) : NULL; printf("FAIL: %s -> %s\n", input, s ? s : "NULL"); free(s); failures++; }
    else printf("ok:   %s\n", input);
    expr_free(r);
}

#define HO "{y''[t] == -y[t], y[0] == 1, y'[0] == 0}"
#define G8 "AccuracyGoal -> 8, PrecisionGoal -> 8"
#define STEPS "(\"Steps\" /. NDSolve`ExplicitStatistics[])"
#define FEVS "(\"FunctionEvaluations\" /. NDSolve`ExplicitStatistics[])"

static void erk_ho(const char* method, const char* goals) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "sol = NDSolve[" HO ", y, {t, 0, 10}, Method -> %s, %s]; "
             "err = Abs[(y[10] /. sol[[1]]) - Cos[10]];", method, goals);
    expr_free(run(buf));
}

/* scipy parity: the same pair at the same tolerance takes the same steps. */
static void test_scipy_parity(void) {
    erk_ho("\"RK23\"", G8);
    check_range(STEPS, 1130, 1142);
    check_le("err", 4e-7);
    erk_ho("\"RK45\"", G8);
    check_range(STEPS, 92, 96);
    check_range(FEVS, 550, 580);
    check_le("err", 6e-8);
    erk_ho("\"DOP853\"", G8);
    check_range(STEPS, 16, 20);
    check_le("err", 1e-8);
    /* the same pairs under their reference spelling and the ode-class names */
    erk_ho("{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 8}", G8);
    check_range(STEPS, 16, 20);
    erk_ho("\"Dopri5\"", G8);
    check_range(STEPS, 92, 96);
    erk_ho("\"Dop853\"", G8);
    check_range(STEPS, 16, 20);
    /* Arenstorf orbit, one period, DOP853 at 1e-8: scipy takes 106 steps and
     * returns to the start within 8.4e-5 */
    expr_free(run("mu = 0.012277471; mup = 1 - mu; "
        "D1[x_, y_] := ((x + mu)^2 + y^2)^(3/2); D2[x_, y_] := ((x - mup)^2 + y^2)^(3/2); "
        "are = {x1'[t] == v1[t], x2'[t] == v2[t], "
        "v1'[t] == x1[t] + 2 v2[t] - mup (x1[t] + mu)/D1[x1[t], x2[t]] - mu (x1[t] - mup)/D2[x1[t], x2[t]], "
        "v2'[t] == x2[t] - 2 v1[t] - mup x2[t]/D1[x1[t], x2[t]] - mu x2[t]/D2[x1[t], x2[t]], "
        "x1[0] == 0.994, x2[0] == 0, v1[0] == 0, v2[0] == -2.00158510637908252240537862224}; "
        "Tar = 17.0652165601579625588917206249;"));
    expr_free(run("sa = NDSolve[are, {x1, x2, v1, v2}, {t, 0, Tar}, Method -> \"DOP853\", " G8 "];"));
    check_range(STEPS, 103, 109);
    /* no interpreter cliff: the right-hand side ran as compiled programs */
    check_true("(\"RightHandSide\" /. NDSolve`ExplicitStatistics[]) === \"Compiled\"");
    check_le("Max[Abs[Through[({x1, x2, v1, v2} /. sa[[1]])[Tar]] - {0.994, 0, 0, -2.00158510637908252240537862224}]]", 2e-4);
}

/* Every DifferenceOrder 1..9 runs, and the global error tracks the tolerance. */
static void test_orders(void) {
    for (int p = 1; p <= 9; p++) {
        char m[96];
        snprintf(m, sizeof(m), "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> %d}", p);
        erk_ho(m, p <= 2 ? "AccuracyGoal -> 5, PrecisionGoal -> 5" : G8);
        check_le("err", p == 1 ? 5e-2 : p == 2 ? 1e-4 : 5e-7);
    }
    /* order 9 (the Automatic order at the default goals, as in the reference):
     * the reference takes 22 steps here */
    erk_ho("\"ExplicitRungeKutta\"", G8);
    check_range(STEPS, 15, 26);
    /* tolerance proportionality on y' = y Cos[t] (exact Exp[Sin[t]]) */
    expr_free(run("e8 = Abs[(y[20] /. First[NDSolve[{y'[t] == y[t] Cos[t], y[0] == 1}, y, {t, 0, 20}, "
                  "Method -> \"DOP853\", AccuracyGoal -> 8, PrecisionGoal -> 8]]) - Exp[Sin[20.]]]; "
                  "e12 = Abs[(y[20] /. First[NDSolve[{y'[t] == y[t] Cos[t], y[0] == 1}, y, {t, 0, 20}, "
                  "Method -> \"DOP853\", AccuracyGoal -> 12, PrecisionGoal -> 12]]) - Exp[Sin[20.]]];"));
    check_le("e8", 1e-6);
    check_le("e12", 1e-10);
    check_le("e12/e8", 1e-2);
    /* DOP853 on a stiff-ish scalar keeps its order across goals */
    check_le("Abs[(y[1] /. First[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> "
             "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 9}, AccuracyGoal -> 13, PrecisionGoal -> 13]]) - Exp[-1]]", 1e-12);
}

static void test_suboptions(void) {
    /* unknown sub-option: NDSolve::moptx, unevaluated */
    check_true("Head[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> {\"ExplicitRungeKutta\", \"Foo\" -> 3}]] === NDSolve");
    /* DifferenceOrder 10: no such pair (NDSolve::cstruct), unevaluated */
    check_true("Head[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> {\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 10}]] === NDSolve");
    /* a PI controller and ratio bounds are accepted and still meet the goal */
    erk_ho("{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 5, \"StepSizeControlParameters\" -> {0.7, 0.4}, "
           "\"StepSizeRatioBounds\" -> {1/5, 10}}", G8);
    check_le("err", 1e-7);
    /* exact coefficients: the Bogacki-Shampine pair, and Verner 9(8)'s radical nodes */
    check_true("NDSolve`EmbeddedExplicitRungeKuttaCoefficients[3, Infinity] === {{{1/2}, {0, 3/4}, {2/9, 1/3, 4/9}}, "
               "{2/9, 1/3, 4/9, 0}, {1/2, 3/4, 1}, {-5/72, 1/12, 1/9, -1/8}}");
    check_true("NDSolve`EmbeddedExplicitRungeKuttaCoefficients[9, Infinity][[3, 2]] === 48/335 - (32*Sqrt[6])/1675");
    /* the order conditions hold exactly: b.c^k = 1/(k+1) for the Verner 7(6) pair,
     * and b.A.c^k = 1/((k+1)(k+2)) */
    check_true("Module[{c = NDSolve`EmbeddedExplicitRungeKuttaCoefficients[7, Infinity], cc, A, s}, "
               "cc = Prepend[c[[3]], 0]; s = Length[cc]; "
               "A = Table[If[j < i, c[[1, i - 1, j]], 0], {i, s}, {j, s}]; "
               "Total[c[[2]]] === 1 && Table[c[[2]] . cc^k, {k, 1, 6}] === Table[1/(k + 1), {k, 1, 6}] && "
               "Table[c[[2]] . A . cc^k, {k, 1, 5}] === Table[1/((k + 1) (k + 2)), {k, 1, 5}]]");
    /* user Coefficients -> f[p, prec] in the reference layout (Heun-Euler) */
    expr_free(run("hc[p_, prec_] := {{{1}}, {1/2, 1/2}, {1}, {1/2, -1/2}};"));
    check_le("Abs[(y[1] /. First[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> "
             "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 2, \"Coefficients\" -> hc}]]) - Exp[-1]]", 1e-7);
    /* StiffnessTest -> True stops a stiff Van der Pol early (NDSolve::ndstf) */
    expr_free(run("sv = NDSolve[{x'[t] == w[t], w'[t] == 1000 ((1 - x[t]^2) w[t] - x[t]), x[0] == 2, w[0] == 0}, "
                  "{x, w}, {t, 0, 3000}, Method -> {\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 5, "
                  "\"StiffnessTest\" -> True}, AccuracyGoal -> 6, PrecisionGoal -> 6];"));
    check_le("(x /. sv[[1]])[\"Domain\"][[1, 2]]", 1.0);
}

/* StepMonitor sees t and the solution; events use the pair's dense output;
 * backward integration; MaxSteps. */
static void test_driver(void) {
    check_true("Module[{r = Reap[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> \"RK45\", "
               "StepMonitor :> Sow[{t, y[t]}]]][[2, 1]]}, Abs[r[[-1, 1]] - 1] < 1e-12 && Abs[r[[-1, 2]] - Exp[-1]] < 1e-6]");
    expr_free(run("sb = NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, \"StopIntegration\"]}, "
                  "y, {t, 0, 2}, Method -> \"DOP853\"];"));
    check_le("Abs[(y /. sb[[1]])[\"Domain\"][[1, 2]] - Sqrt[2/9.8]]", 1e-12);
    expr_free(run("sb = NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, y'[t] -> -0.9 y'[t]]}, "
                  "y, {t, 0, 2}, Method -> \"ExplicitRungeKutta\"];"));
    /* y(1.5) after two bounces, from the closed form of the parabolas */
    expr_free(run("t1 = Sqrt[2/9.8]; v1 = 0.9*9.8*t1; t2 = t1 + 2 v1/9.8; v2 = 0.9 v1; "
                  "yb = v2 (1.5 - t2) - 4.9 (1.5 - t2)^2;"));
    check_le("Abs[(y[1.5] /. sb[[1]]) - yb]", 1e-8);
    check_le("Module[{s = NDSolve[{y'[t] == -y[t], y[1] == 1}, y, {t, 0, 2}, Method -> \"DOP853\"]}, "
             "Max[Abs[(y[0] /. s[[1]]) - E], Abs[(y[2] /. s[[1]]) - 1/E]]]", 1e-10);
    check_le("(y /. First[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 100}, Method -> \"DOP853\", "
             "MaxSteps -> 5]])[\"Domain\"][[1, 2]]", 10.0);
    /* InterpolationOrder -> All: the pair's own continuous extension */
    expr_free(run("sd = NDSolve[" HO ", y, {t, 0, 10}, Method -> \"RK45\", InterpolationOrder -> All];"));
    check_le("Max[Table[Abs[(y[s] /. sd[[1]]) - Cos[s]], {s, 0, 10, 0.0137}]]", 5e-8);
    /* a right-hand side outside the Taylor tape (Piecewise): the dense output
     * still gives interior accuracy near the nodes' */
    expr_free(run("sp = NDSolve[{y'[t] == Piecewise[{{-y[t], t < 100}}, 0], y[0] == 1}, y, {t, 0, 10}, "
                  "Method -> \"DOP853\", " G8 "];"));
    check_le("Max[Table[Abs[(y[s] /. sp[[1]]) - Exp[-s]], {s, 0, 10, 0.0137}]]", 2e-6);   /* cubic: 1.7e-4 */
    expr_free(run("sp = NDSolve[{y'[t] == Piecewise[{{-y[t], t < 100}}, 0], y[0] == 1}, y, {t, 0, 10}, "
                  "Method -> \"RK45\", " G8 "];"));
    check_le("Max[Table[Abs[(y[s] /. sp[[1]]) - Exp[-s]], {s, 0, 10, 0.0137}]]", 5e-8);   /* cubic: 2.9e-7 */
}

static void test_fixed_and_extrapolation(void) {
    /* fixed steps with StartingStepSize: exactly 1000 steps of 1/100 */
    erk_ho("\"ExplicitEuler\"", "StartingStepSize -> 1/100");
    check_range(STEPS, 1000, 1000);
    check_rel("err", 0.04320848912759, 1e-6);
    erk_ho("\"ExplicitMidpoint\"", "StartingStepSize -> 1/100");
    check_range(FEVS, 2001, 2001);
    erk_ho("\"ExplicitModifiedMidpoint\"", "StartingStepSize -> 1/100");
    check_range(FEVS, 3001, 3001);
    check_le("err", 3e-5);
    /* without one, step doubling meets the goal */
    erk_ho("\"ExplicitEuler\"", "AccuracyGoal -> 5, PrecisionGoal -> 5");
    check_le("err", 1e-3);
    erk_ho("{\"DoubleStep\", Method -> \"ExplicitMidpoint\"}", G8);
    check_le("err", 1e-6);
    check_true("Head[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> \"DoubleStep\"]] === NDSolve");
    /* Extrapolation (GBS): few large steps at high order */
    erk_ho("\"Extrapolation\"", G8);
    check_le("err", 1e-8);
    check_le(STEPS, 30);
    erk_ho("\"Extrapolation\"", "AccuracyGoal -> 13, PrecisionGoal -> 13");
    check_le("err", 1e-11);
    check_le(STEPS, 60);
    erk_ho("{\"Extrapolation\", Method -> \"ExplicitEuler\"}", G8);
    check_le("err", 1e-7);
    erk_ho("{\"Extrapolation\", \"ExtrapolationSequence\" -> {2, 4, 6, 8, 10, 12, 14, 16}}", G8);
    check_le("err", 1e-8);
    erk_ho("{\"Extrapolation\", \"ExtrapolationSequence\" -> \"Bulirsch\"}", G8);
    check_le("err", 1e-8);
    /* odd substeps for the modified midpoint rule: NDSolve::exseq */
    check_true("Head[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> {\"Extrapolation\", "
               "\"ExtrapolationSequence\" -> {2, 3}}]] === NDSolve");
}

static void test_geometric(void) {
    /* SymplecticPartitionedRungeKutta at h = 1/10 on y'' = -y over [0, 10]:
     * deterministic maps, end-point errors of the reference's coefficients */
    static const struct { int p; double err; } sp[] = {
        { 1, 0.02968670794324 }, { 2, 0.002276601966064 }, { 3, 6.581640070724e-6 },
        { 4, 5.053542675437e-7 }, { 6, 1.75923720036e-10 } };
    for (size_t i = 0; i < sizeof(sp) / sizeof(sp[0]); i++) {
        char m[160];
        snprintf(m, sizeof(m), "{\"SymplecticPartitionedRungeKutta\", \"DifferenceOrder\" -> %d, "
                 "\"PositionVariables\" -> {y[t]}}", sp[i].p);
        erk_ho(m, "StartingStepSize -> 1/10");
        check_range(STEPS, 100, 100);
        check_rel("err", sp[i].err, 1e-3);   /* round-off level at order 6 */
    }
    erk_ho("{\"SymplecticPartitionedRungeKutta\", \"DifferenceOrder\" -> 8}", "StartingStepSize -> 1/10");
    check_le("err", 1e-13);
    /* energy of a nonlinear pendulum is conserved to round-off-level drift */
    expr_free(run("spd = NDSolve[{q''[t] == -Sin[q[t]], q[0] == 1, q'[0] == 0}, q, {t, 0, 200}, Method -> "
                  "{\"SymplecticPartitionedRungeKutta\", \"DifferenceOrder\" -> 4}, StartingStepSize -> 1/10]; "
                  "en[s_] := (q'[s]^2/2 - Cos[q[s]]) /. spd[[1]];"));
    check_le("Abs[en[200] - en[0]]", 1e-5);
    /* Composition of Stormer-Verlet to order 4 = the order-4 SPRK */
    erk_ho("{\"Composition\", Method -> {{\"SymplecticPartitionedRungeKutta\", \"DifferenceOrder\" -> 2}}, "
           "\"DifferenceOrder\" -> 4}", "StartingStepSize -> 1/10");
    check_rel("err", 5.053542675437e-7, 1e-5);
    check_true("Head[NDSolve[" HO ", y, {t, 0, 1}, Method -> {\"Composition\", Method -> \"ExplicitEuler\"}]] === NDSolve");
    /* Splitting: Strang (A B A) of the two halves of x' = y, y' = -x, each
     * advanced exactly by Euler: the Stormer-Verlet map */
    expr_free(run("sys = {x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}; "
                  "eqA = {x'[t] == y[t], y'[t] == 0}; eqB = {x'[t] == 0, y'[t] == -x[t]};"));
    check_rel("Abs[(x[10] /. First[NDSolve[sys, {x, y}, {t, 0, 10}, Method -> {\"Splitting\", \"DifferenceOrder\" -> 2, "
              "\"Equations\" -> {eqA, eqB, eqA}, Method -> {\"ExplicitEuler\", \"ExplicitEuler\", \"ExplicitEuler\"}}, "
              "StartingStepSize -> 1/10]]) - Cos[10]]", 0.002276601966064, 1e-5);
    check_rel("Abs[(x[10] /. First[NDSolve[sys, {x, y}, {t, 0, 10}, Method -> {\"Splitting\", \"DifferenceOrder\" -> 4, "
              "\"Equations\" -> {eqA, eqB, eqA}, Method -> {\"LocallyExact\", \"LocallyExact\", \"LocallyExact\"}}, "
              "StartingStepSize -> 1/10]]) - Cos[10]]", 5.053542675437e-7, 1e-5);
    /* LocallyExact is exact on a linear system */
    check_le("Abs[(x[10] /. First[NDSolve[sys, {x, y}, {t, 0, 10}, Method -> \"LocallyExact\"]]) - Cos[10]]", 1e-13);
    /* Projection keeps the invariant exactly; Euler alone loses it */
    expr_free(run("spj = NDSolve[" HO ", y, {t, 0, 10}, Method -> {\"Projection\", Method -> \"ExplicitEuler\", "
                  "\"Invariants\" -> {y[t]^2 + y'[t]^2}}, StartingStepSize -> 1/100];"));
    check_le("Abs[((y[10]^2 + y'[10]^2) /. spj[[1]]) - 1]", 1e-12);
    check_rel("Abs[(y[10] /. spj[[1]]) - Cos[10]]", 1.8128287785512e-4, 1e-4);
    erk_ho("{\"Projection\", Method -> \"ExplicitRungeKutta\", \"Invariants\" -> {y[t]^2 + y'[t]^2}}", G8);
    check_le("err", 1e-9);
    check_true("Head[NDSolve[" HO ", y, {t, 0, 1}, Method -> \"Projection\"]] === NDSolve");
    /* OrthogonalProjection keeps a rotation matrix orthogonal */
    expr_free(run("mrot = {{0, 1}, {-1, 0}}; sop = NDSolve[{Y'[t] == mrot . Y[t], Y[0] == IdentityMatrix[2]}, Y, {t, 0, 10}, "
                  "Method -> {\"OrthogonalProjection\", \"Dimensions\" -> {2, 2}, Method -> \"ExplicitEuler\"}, "
                  "StartingStepSize -> 1/100]; Y10 = Y[10] /. sop[[1]];"));
    check_le("Max[Abs[Flatten[Y10 . Transpose[Y10] - IdentityMatrix[2]]]]", 1e-12);
    check_rel("Y10[[1, 1]]", -0.839252811954, 1e-9);
}

/* A 400-dimensional linear system with a closed form: the compiled RHS and the
 * hashed front-end substitution keep it cheap; the answer is exact. */
static void test_large_system(void) {
    expr_free(run("nl = 200; lxs = Table[Symbol[\"lx\" <> ToString[k]], {k, nl}]; "
                  "lvs = Table[Symbol[\"lv\" <> ToString[k]], {k, nl}]; "
                  "leq = Join[Table[lxs[[k]]'[t] == -(k/(10 nl)) lxs[[k]][t] + (1 + k/nl) lvs[[k]][t], {k, nl}], "
                  "Table[lvs[[k]]'[t] == -(1 + k/nl) lxs[[k]][t] - (k/(10 nl)) lvs[[k]][t], {k, nl}], "
                  "Table[lxs[[k]][0] == 1, {k, nl}], Table[lvs[[k]][0] == 0, {k, nl}]]; "
                  "slin = NDSolve[leq, Join[lxs, lvs], {t, 0, 10}, Method -> \"DOP853\", " G8 "];"));
    check_le(STEPS, 40);
    check_true("(\"RightHandSide\" /. NDSolve`ExplicitStatistics[]) === \"LinearOperator\"");
    check_le("Max[Table[Abs[(lxs[[k]][10] /. slin[[1]]) - Exp[-k/(10 nl) 10] Cos[(1 + k/nl) 10]], {k, 1, nl, 7}]]", 1e-7);
}

/* The services every one-step driver gives a problem hold in this driver too
 * (shared with the classic driver, ndsolve_common.c): between-node event
 * detection, StepMonitor / event Throws unwinding the call, a delay
 * equation's step cap and breakpoints, MaxStepSize, the cooperative
 * TimeConstrained poll; and the matrix-valued unknowns and the
 * StiffnessSwitching explicit phase that run on this family's pairs. */
static void test_driver_services(void) {
    static const char* const ms[] = { "\"RK45\"", "\"DOP853\"", "\"RK23\"", "\"Extrapolation\"",
                                      "\"ExplicitRungeKutta\"", "\"ExplicitEuler\"" };
    char buf[512];
    for (size_t i = 0; i < sizeof(ms) / sizeof(ms[0]); i++) {
        /* Sin[50 y] with y = t: 15 zeros in (0, 1), most of them between nodes */
        snprintf(buf, sizeof(buf), "Length[First[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Sin[50 y[t]] == 0, "
                 "Sow[t]]}, y, {t, 0, 1}, Method -> %s, " G8 "]][[2]]]]", ms[i]);
        check_range(buf, 15, 15);
    }
    check_le("Max[Abs[First[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Sin[50 y[t]] == 0, Sow[t]]}, y, {t, 0, 1}, "
             "Method -> \"DOP853\", " G8 "]][[2]]] - Range[15] Pi/50]]", 1e-12);
    check_true("v = Catch[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, Method -> \"DOP853\", "
               "StepMonitor :> If[t > 0.5, Throw[t]]]]; NumberQ[v] && 0.5 < v < 0.8");
    check_le("Abs[Catch[NDSolve[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, Throw[t]]}, y, {t, 0, 1}, "
             "Method -> \"RK45\"]] - Log[2.]]", 1e-7);
    /* y' = -y(t - 1), y = 1 for t <= 0: y(3) = -1/6 (piecewise polynomial,
     * exact once the steps land on the breakpoints 1, 2) */
    static const char* const dm[] = { "\"DOP853\"", "\"RK45\"", "\"Extrapolation\"", "\"ExplicitRungeKutta\"" };
    for (size_t i = 0; i < sizeof(dm) / sizeof(dm[0]); i++) {
        snprintf(buf, sizeof(buf), "Abs[NDSolveValue[{y'[t] == -y[t - 1], y[t /; t <= 0] == 1}, y[3], {t, 0, 3}, "
                 "Method -> %s] + 1/6]", dm[i]);
        check_le(buf, 1e-12);
    }
    expr_free(run("NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 3}, MaxStepSize -> 1/10, Method -> \"RK45\"];"));
    check_range(STEPS, 30, 40);
    /* the compiled right-hand side never enters the evaluator: the driver polls */
    check_true("TimeConstrained[NDSolve[{y'[t] == Cos[t] y[t], y[0] == 1}, y, {t, 0, 10^7}, MaxSteps -> Infinity, "
               "Method -> \"DOP853\"], 0.5, \"late\"] === \"late\"");
    /* a matrix-valued unknown: Y is the reshaped component array */
    expr_free(run("mrot = {{0, 1}, {-1, 0}}; smat = NDSolve[{Y'[t] == mrot . Y[t], Y[0] == IdentityMatrix[2]}, Y, "
                  "{t, 0, 10}, " G8 "];"));
    check_true("Dimensions[Y[3] /. smat[[1]]] === {2, 2}");
    check_le("Max[Abs[(Y[10] /. smat[[1]]) - {{Cos[10], Sin[10]}, {-Sin[10], Cos[10]}}]]", 1e-6);
    /* StiffnessSwitching's explicit phase is the Dormand-Prince pair with its
     * error control (it took unchecked steps of a stub stepper), both ways */
    expr_free(run("sss = NDSolve[" HO ", y, {t, -10, 10}, Method -> \"StiffnessSwitching\", " G8 "];"
                  "sst = Internal`NDSolveStatistics[];"));
    check_le("Max[Abs[(y[10] /. sss[[1]]) - Cos[10]], Abs[(y[-10] /. sss[[1]]) - Cos[10]]]", 1e-6);
    check_true("!sst[\"StiffnessDetected\"]");
}

/* Method -> Automatic at machine precision: ExplicitRungeKutta with the pair
 * the precision goal calls for (ndsolve_rk.c, nd_osm_auto_new).  Verner 6(5)
 * below PrecisionGoal 4 and Verner 9(8) from 4 on, the result's nodes then
 * carrying five Taylor derivatives; with InterpolationOrder -> All the pairs
 * with a continuous extension (Dormand-Prince 5(4) below 6, DOP853 from 6);
 * without Taylor node derivatives (a delay equation, a complex system)
 * Dormand-Prince 5(4).  Step counts are this implementation's at these goals
 * (+-15%); the accuracy is against the closed form, at the end and on a fine
 * grid between the nodes. */
#define ORDER "(\"DifferenceOrder\" /. NDSolve`ExplicitStatistics[])"
#define SCAL "{y'[t] == y[t] Cos[t], y[0] == 1}"
static void test_automatic(void) {
    static const struct { int k; int order; int slo, shi; double tol_end, tol_max; } G[] = {
        /* goal, order, steps range, |y(20) - e^sin 20| bound, max over [0, 20] bound */
        {  3, 6,  15,  21, 5e-3,  5e-3  },
        {  6, 9,  20,  28, 1e-6,  1e-6  },
        {  8, 9,  34,  46, 2e-8,  2e-8  },
        { 10, 9,  54,  73, 2e-10, 2e-10 },
        { 13, 9, 108, 146, 5e-13, 5e-13 },
    };
    char buf[1024];
    expr_free(run("gsc = N[Range[0, 20, 1/200]];"));
    for (size_t i = 0; i < sizeof(G) / sizeof(G[0]); i++) {
        snprintf(buf, sizeof(buf), "sa = NDSolve[" SCAL ", y, {t, 0, 20}, PrecisionGoal -> %d, AccuracyGoal -> %d];",
                 G[i].k, G[i].k);
        expr_free(run(buf));
        check_range(ORDER, G[i].order, G[i].order);
        check_range(STEPS, G[i].slo, G[i].shi);
        check_le("Abs[(y[20] /. sa[[1]]) - Exp[Sin[20.]]]", G[i].tol_end);
        check_le("Max[Abs[(y /. sa[[1]]) /@ gsc - Exp[Sin[gsc]]]]", G[i].tol_max);
    }
    /* the default goals (PrecisionGoal 8, AccuracyGoal MachinePrecision) */
    expr_free(run("sa = NDSolve[" SCAL ", y, {t, 0, 20}];"));
    check_range(ORDER, 9, 9);
    check_range(STEPS, 36, 48);
    check_le("Max[Abs[(y /. sa[[1]]) /@ gsc - Exp[Sin[gsc]]]]", 1e-8);
    /* Arenstorf orbit, one period (the gap this closes: Dormand-Prince took
     * 794 steps and 4777 evaluations at goal 10, and 3165 steps at 13) */
    expr_free(run("mu = 0.012277471; mup = 1 - mu; "
        "D1[x_, y_] := ((x + mu)^2 + y^2)^(3/2); D2[x_, y_] := ((x - mup)^2 + y^2)^(3/2); "
        "arA = {ax1'[t] == av1[t], ax2'[t] == av2[t], "
        "av1'[t] == ax1[t] + 2 av2[t] - mup (ax1[t] + mu)/D1[ax1[t], ax2[t]] - mu (ax1[t] - mup)/D2[ax1[t], ax2[t]], "
        "av2'[t] == ax2[t] - 2 av1[t] - mup ax2[t]/D1[ax1[t], ax2[t]] - mu ax2[t]/D2[ax1[t], ax2[t]], "
        "ax1[0] == 0.994, ax2[0] == 0, av1[0] == 0, av2[0] == -2.00158510637908252240537862224}; "
        "Tar = 17.0652165601579625588917206249; are0 = {0.994, 0, 0, -2.00158510637908252240537862224};"));
    static const struct { int k; int slo, shi, fhi; double err; } A[] = {
        {  3,  30,  41,  410, 3.0 },      /* a loose goal: the orbit is not closed, the run is */
        {  6,  56,  76, 1480, 1e-3 },
        {  8,  82, 111, 2080, 1e-5 },
        { 10, 129, 175, 3150, 3e-7 },
        { 13, 261, 353, 5700, 5e-10 },
    };
    for (size_t i = 0; i < sizeof(A) / sizeof(A[0]); i++) {
        snprintf(buf, sizeof(buf), "sa = NDSolve[arA, {ax1, ax2, av1, av2}, {t, 0, Tar}, PrecisionGoal -> %d, AccuracyGoal -> %d];",
                 A[i].k, A[i].k);
        expr_free(run(buf));
        check_range(STEPS, A[i].slo, A[i].shi);
        check_le(FEVS, A[i].fhi);
        check_le("Max[Abs[Through[({ax1, ax2, av1, av2} /. sa[[1]])[Tar]] - are0]]", A[i].err);
    }
    /* PrecisionGoal 3 with the default (machine) AccuracyGoal: two components
     * start at 0, and Hairer's starting-step estimate fell below the rounding
     * floor of t (NDSolve::ndsz at t == 0, with every pair) */
    check_true("Head[sa = NDSolve[arA, {ax1, ax2, av1, av2}, {t, 0, Tar}, PrecisionGoal -> 3]] === List && "
               "(ax1 /. sa[[1]])[[1, 1, 2]] == Tar");
    check_true("Head[NDSolve[arA, {ax1, ax2, av1, av2}, {t, 0, Tar}, PrecisionGoal -> 3, Method -> \"DOPRI5\"]] === List");
    /* InterpolationOrder -> All: the pairs with a continuous extension */
    expr_free(run("sa = NDSolve[" SCAL ", y, {t, 0, 20}, PrecisionGoal -> 4, AccuracyGoal -> 4, InterpolationOrder -> All];"));
    check_range(ORDER, 5, 5);
    check_le("Max[Abs[(y /. sa[[1]]) /@ gsc - Exp[Sin[gsc]]]]", 2e-3);
    expr_free(run("sa = NDSolve[" SCAL ", y, {t, 0, 20}, PrecisionGoal -> 8, AccuracyGoal -> 8, InterpolationOrder -> All];"));
    check_range(ORDER, 8, 8);
    check_le("Max[Abs[(y /. sa[[1]]) /@ gsc - Exp[Sin[gsc]]]]", 5e-7);
    /* no Taylor node derivatives: Dormand-Prince with its interior nodes */
    expr_free(run("sa = NDSolve[{w'[t] == I w[t], w[0] == 1}, w, {t, 0, 10}, PrecisionGoal -> 10];"));
    check_range(ORDER, 5, 5);
    check_le("Max[Abs[(w /. sa[[1]]) /@ N[Range[0, 10, 1/400]] - Exp[I N[Range[0, 10, 1/400]]]]]", 2e-9);
    check_le("Abs[NDSolveValue[{y'[t] == -y[t - 1], y[t /; t <= 0] == 1}, y[3], {t, 0, 3}, PrecisionGoal -> 10] + 1/6]", 1e-12);
    check_range(ORDER, 5, 5);
    /* events on every pair Automatic chooses: 15 zeros of Sin[50 y], y = t,
     * most of them between nodes, each located to rounding; and the bouncing
     * ball's second bounce */
    static const char* const ev[] = {
        "PrecisionGoal -> 3", "PrecisionGoal -> 8", "PrecisionGoal -> 13",
        "PrecisionGoal -> 4, InterpolationOrder -> All", "PrecisionGoal -> 8, InterpolationOrder -> All" };
    static const int evo[] = { 6, 9, 9, 5, 8 };
    for (size_t i = 0; i < sizeof(ev) / sizeof(ev[0]); i++) {
        snprintf(buf, sizeof(buf), "zs = Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Sin[50 y[t]] == 0, Sow[t]]}, "
                 "y, {t, 0, 1}, %s]][[2]]; Length[First[zs]]", ev[i]);
        check_range(buf, 15, 15);
        check_range(ORDER, evo[i], evo[i]);
        check_le("Max[Abs[First[zs] - Range[15] Pi/50]]", 1e-13);
        snprintf(buf, sizeof(buf), "tb = Sqrt[2/9.81]; Abs[NDSolveValue[{x''[t] == -9.81, x[0] == 1, x'[0] == 0, "
                 "WhenEvent[x[t] == 0, x'[t] -> -x'[t]]}, x[1.5], {t, 0, 1.5}, %s] - "
                 "(9.81 tb (1.5 - 3 tb) - 9.81/2 (1.5 - 3 tb)^2)]", ev[i]);
        check_le(buf, 1e-11);
    }
    /* StepMonitor sees every accepted step */
    check_true("tsm = {}; NDSolve[{y'[t] == Cos[t] y[t], y[0] == 1}, y, {t, 0, 10}, StepMonitor :> AppendTo[tsm, t]]; "
               "Length[Union[tsm]] == (\"Steps\" /. NDSolve`ExplicitStatistics[]) && Max[tsm] == 10");
    /* the stiffness watchdog still hands stiff problems to BDF, whatever pair
     * the goal chose, and leaves non-stiff ones alone */
    static const char* const goals[] = { "PrecisionGoal -> 3", "PrecisionGoal -> Automatic", "PrecisionGoal -> 10" };
    for (size_t i = 0; i < 3; i++) {
        snprintf(buf, sizeof(buf), "NDSolve[{y1'[t] == -0.04 y1[t] + 10^4 y2[t] y3[t], "
                 "y2'[t] == 0.04 y1[t] - 10^4 y2[t] y3[t] - 3*10^7 y2[t]^2, y3'[t] == 3*10^7 y2[t]^2, "
                 "y1[0] == 1, y2[0] == 0, y3[0] == 0}, {y1, y2, y3}, {t, 0, 10^11}, %s]; "
                 "Internal`NDSolveStatistics[][\"StiffnessDetected\"]", goals[i]);
        check_true(buf);
        snprintf(buf, sizeof(buf), "NDSolve[{x1'[t] == x2[t], x2'[t] == ((1 - x1[t]^2) x2[t] - x1[t])/10^-6, "
                 "x1[0] == 2, x2[0] == -0.66}, {x1, x2}, {t, 0, 2}, %s]; "
                 "Internal`NDSolveStatistics[][\"StiffnessDetected\"] && (\"Steps\" /. NDSolve`ExplicitStatistics[]) < 100", goals[i]);
        check_true(buf);
        snprintf(buf, sizeof(buf), "NDSolve[arA, {ax1, ax2, av1, av2}, {t, 0, Tar}, %s]; "
                 "!Internal`NDSolveStatistics[][\"StiffnessDetected\"]", goals[i]);
        check_true(buf);
    }
    /* the Dormand-Prince pair of the old default is still there by name */
    expr_free(run("NDSolve[" SCAL ", y, {t, 0, 20}, Method -> \"DOPRI5\", PrecisionGoal -> 10, AccuracyGoal -> 10];"));
    check_range(STEPS, 340, 360);
    check_range(ORDER, 5, 5);
}

/* A named pair of order >= 6 gets the degree-11 node pieces too: between its
 * nodes the solution is as accurate as at them. */
static void test_high_order_dense(void) {
    static const char* const ms[] = { "\"DOP853\"", "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 9}",
                                      "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 7}",
                                      "{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 6}" };
    char buf[1024];
    expr_free(run("gsc = N[Range[0, 20, 1/200]];"));
    for (size_t i = 0; i < sizeof(ms) / sizeof(ms[0]); i++) {
        snprintf(buf, sizeof(buf), "sa = NDSolve[" SCAL ", y, {t, 0, 20}, Method -> %s, PrecisionGoal -> 10, "
                 "AccuracyGoal -> 10]; Max[Abs[(y /. sa[[1]]) /@ gsc - Exp[Sin[gsc]]]]", ms[i]);
        check_le(buf, 2e-9);
        check_true("Dimensions[(y /. sa[[1]])[[2]]][[2]] == 7");
    }
}

int main(void) {
    test_mute_messages();
    symtab_init();
    core_init();

    TEST(test_scipy_parity);
    TEST(test_orders);
    TEST(test_suboptions);
    TEST(test_driver);
    TEST(test_fixed_and_extrapolation);
    TEST(test_geometric);
    TEST(test_large_system);
    TEST(test_driver_services);
    TEST(test_automatic);
    TEST(test_high_order_dense);

    if (failures == 0) printf("\nAll NDSolve explicit one-step method tests passed.\n");
    else printf("\n%d checks FAILED.\n", failures);
    return failures == 0 ? 0 : 1;
}
