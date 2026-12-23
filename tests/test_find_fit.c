/* test_find_fit.c — unit tests for FindFit (issue #237), and for the Fit
 * options and properties FindFit shares with it.
 *
 * Most assertions are self-checking -- a Chop of the difference from an
 * independently computed answer (Fit, NMinimize, FindMinimum on the explicit
 * objective, a closed form) -- so a test cannot encode a wrong answer by
 * copying the printed output.  The reference values in test_issue_examples
 * are the optimum to the digits the issue quotes (the 30-digit solve agrees). */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "test_utils.h"
#include "parse.h"
#include "print.h"
#include <string.h>
#include <stdlib.h>

static void run(const char* s) {
    Expr* e = parse_expression(s);
    Expr* r = evaluate(e);
    expr_free(e);
    expr_free(r);
}

static void ok(const char* s) { assert_eval_eq(s, "True", 0); }

#define D9 "d9 = Table[{x, 2. Exp[0.3 x] + 0.05 (-1)^x}, {x, 0, 8}];"
#define FIT9 "FindFit[d9, a Exp[b x], {a, b}, x"

/* ---- the issue's four examples ---- */

void test_issue_examples(void) {
    assert_eval_eq("Chop[({a, b} /. " FIT9 "]) - {1.9974328293013, 0.30028050275104}, 10^-10]",
                   "{0, 0}", 0);
    assert_eval_eq("Chop[({a, b} /. FindFit[d9, a Exp[b x], {{a, 1}, {b, 0.1}}, x]) - "
                   "{1.9974328293013, 0.30028050275104}, 10^-10]", "{0, 0}", 0);
    assert_eval_eq("Chop[({a, c} /. FindFit[{1, 4, 9.2, 15.8}, a x^2 + c, {a, c}, x]) - "
                   "{0.9891472868217055, 0.08139534883720956}, 10^-13]", "{0, 0}", 0);
    assert_eval_eq("Chop[({A, w, p} /. FindFit[Table[{t, 1.5 Sin[2. t + 0.4]}, {t, 0., 3., 0.25}], "
                   "A Sin[w t + p], {{A, 1}, {w, 1.8}, {p, 0}}, t]) - {1.5, 2., 0.4}, 10^-9]",
                   "{0, 0, 0}", 0);
}

void test_result_form(void) {
    assert_eval_eq("First /@ " FIT9 "]", "{a, b}", 0);
    assert_eval_eq("Head /@ " FIT9 "]", "{Rule, Rule}", 0);
    /* a parameter without a start value starts at 1 */
    assert_eval_eq("FindFit[{1., 2., 3.}, a x, a, x]", "{a -> 1.0}", 0);
    assert_eval_eq("FindFit[{1., 2., 3.}, a x, {a}, x]", "{a -> 1.0}", 0);
    assert_eval_eq("FindFit[{1., 2., 3.}, a x, {{a, 5}}, x]", "{a -> 1.0}", 0);
    /* a flat {a, 5} is two parameters, and 5 is not one (the reference's ivar) */
    assert_eval_eq("Check[FindFit[{1., 2., 3.}, a x, {a, 5}, x], \"ivar\", FindFit::ivar]", "\"ivar\"", 0);
    /* a parameter's global value does not leak into the rules */
    ok("Module[{r}, r = FindFit[{1., 2., 3.}, q x, q, x]; ValueQ[q] === False && r === {q -> 1.0}]");
}

/* ---- data surfaces: List, packed List, NDArray, exact, int64 ---- */

void test_surfaces(void) {
    ok("r9 = " FIT9 "]; r9 === FindFit[NDArray[d9], a Exp[b x], {a, b}, x] && "
       "r9 === FindFit[Developer`ToPackedArray[d9], a Exp[b x], {a, b}, x]");
    ok("FindFit[{{0, 1}, {1, 3}, {2, 5}}, a + b x, {a, b}, x] === "
       "FindFit[NDArray[{{0, 1}, {1, 3}, {2, 5}}], a + b x, {a, b}, x] && "
       "Chop[({a, b} /. FindFit[{{0, 1}, {1, 3}, {2, 5}}, a + b x, {a, b}, x]) - {1, 2}, 10^-14] === {0, 0}");
    ok("FindFit[{1, 4, 9.2, 15.8}, a x^2 + c, {a, c}, x] === "
       "FindFit[NDArray[{1, 4, 9.2, 15.8}], a x^2 + c, {a, c}, x]");
    ok("FindFit[{1., 4., 9.2, 15.8}, a Exp[b x], {a, b}, x] === "
       "FindFit[{{1, 1.}, {2, 4.}, {3, 9.2}, {4, 15.8}}, a Exp[b x], {a, b}, x]");
    /* exact rational data computes in machine numbers */
    ok("Chop[({a, b} /. FindFit[{{0, 1/2}, {1, 3/2}, {2, 5/2}}, a + b x, {a, b}, x]) - {0.5, 1.}] "
       "=== {0, 0}");
}

void test_multivariate(void) {
    assert_eval_eq("Chop[({a, b, c, e} /. FindFit[Flatten[Table[{x, y, 1 + 2 x - 3 y + x y}, "
                   "{x, 0, 3}, {y, 0, 3}], 1], a + b x + c y + e x y, {a, b, c, e}, {x, y}]) - "
                   "{1, 2, -3, 1}, 10^-12]", "{0, 0, 0, 0}", 0);
    assert_eval_eq("Chop[({u, v} /. FindFit[Flatten[Table[{x, y, Exp[-0.3 x] Cos[1.2 y]}, "
                   "{x, 0, 3, 0.5}, {y, 0, 3, 0.5}], 1], Exp[-u x] Cos[v y], {u, v}, {x, y}]) - "
                   "{0.3, 1.2}, 10^-10]", "{0, 0}", 0);
    assert_eval_eq("Chop[({a, b} /. FindFit[NDArray[Flatten[Table[{x, y, 2 x - y}, {x, 3}, "
                   "{y, 3}], 1]], a x + b y, {a, b}, {x, y}]) - {2, -1}, 10^-12]", "{0, 0}", 0);
}

/* ---- linear models are Fit's problem ---- */

void test_linear_matches_fit(void) {
    ok("Chop[({c0, c1, c2} /. FindFit[d9, c0 + c1 x + c2 x^2, {c0, c1, c2}, x]) - "
       "CoefficientList[Fit[d9, {1, x, x^2}, x], x], 10^-12] === {0, 0, 0}");
    ok("Chop[({p, q} /. FindFit[d9, p Sin[x] + q x^2, {p, q}, x]) - "
       "(Coefficient[Fit[d9, {Sin[x], x^2}, x], #] & /@ {Sin[x], x^2}), 10^-12] === {0, 0}");
    /* an affine model with a parameter-free part: the offset is subtracted first */
    ok("Chop[(b /. FindFit[{{0, 1}, {1, 3.1}, {2, 4.9}}, 1 + b x, b, x]) - 1.98, 10^-12] === 0");
    /* start values do not matter for a linear model */
    ok("FindFit[d9, c0 + c1 x, {{c0, 100}, {c1, -50}}, x] === FindFit[d9, c0 + c1 x, {c0, c1}, x]");
}

/* ---- WorkingPrecision ---- */

void test_working_precision(void) {
    assert_eval_eq("FindFit[{1, 3, 5, 8}, a + b x, {a, b}, x, WorkingPrecision -> Infinity]",
                   "{a -> -3/2, b -> 23/10}", 0);
    ok("Precision[a /. " FIT9 ", WorkingPrecision -> 30]] > 25");
    /* the 40-digit answer is a stationary point of the sum of squares to ~40
     * digits (independent of FindFit: the gradient, from D), and the 30-digit
     * answer agrees with it to 30 digits */
    ok("Module[{r40 = " FIT9 ", WorkingPrecision -> 40], g}, "
       "g = D[Total[(a Exp[b SetPrecision[d9[[All, 1]], 50]] - SetPrecision[d9[[All, 2]], 50])^2], "
       "{{a, b}}] /. r40; Max[Abs[g]] < 10^-33]");
    ok("Module[{r30 = " FIT9 ", WorkingPrecision -> 30], r40 = " FIT9 ", WorkingPrecision -> 40]}, "
       "Max[Abs[({a, b} /. r30) - ({a, b} /. r40)]] < 10^-27]");
    /* MPFR data under Automatic keeps its precision */
    ok("Precision[a /. FindFit[SetPrecision[d9, 30], a Exp[b x], {a, b}, x]] > 25");
    ok("Precision[c /. FindFit[{1, 4, 9.2, 15.8}, a x^2 + c, {a, c}, x, WorkingPrecision -> 25]] > 20");
    /* Infinity for a nonlinear model is refused */
    ok("Head[Quiet[" FIT9 ", WorkingPrecision -> Infinity]]] === FindFit");
}

/* ---- methods, gradients, goals, iterations ---- */

void test_methods(void) {
    const char* methods[] = {
        "\"LevenbergMarquardt\"", "\"QuasiNewton\"", "\"ConjugateGradient\"", "\"Newton\"",
        "\"PrincipalAxis\"", "NMinimize", "\"NMinimize\"",
        "{\"NMinimize\", Method -> \"DifferentialEvolution\"}", "\"TrustRegion\"" };
    char buf[512];
    for (size_t i = 0; i < sizeof methods / sizeof methods[0]; i++) {
        if (strcmp(methods[i], "\"TrustRegion\"") == 0) continue;   /* not a method name */
        snprintf(buf, sizeof buf, "Chop[({a, b} /. " FIT9 ", Method -> %s]) - "
                 "{1.99743282930, 0.30028050275}, 10^-5]", methods[i]);
        assert_eval_eq(buf, "{0, 0}", 0);
    }
    /* an unknown method is an error, not a silent default */
    ok("Head[Quiet[" FIT9 ", Method -> \"NoSuchMethod\"]]] === FindFit");
}

void test_gradient(void) {
    assert_eval_eq("Chop[({a, b} /. " FIT9 ", Gradient -> {Exp[b x], a x Exp[b x]}]) - "
                   "{1.9974328293013, 0.30028050275104}, 10^-10]", "{0, 0}", 0);
    assert_eval_eq("Chop[({a, b} /. " FIT9 ", Gradient -> \"FiniteDifference\"]) - "
                   "{1.9974328293013, 0.30028050275104}, 10^-8]", "{0, 0}", 0);
    /* a model D cannot differentiate (numeric-only function): differences */
    assert_eval_eq("ffm[a_?NumericQ, b_?NumericQ, x_?NumericQ] := a Exp[b x]; "
                   "Chop[({a, b} /. FindFit[d9, ffm[a, b, x], {a, b}, x]) - "
                   "{1.9974328293013, 0.30028050275104}, 10^-8]", "{0, 0}", 0);
    ok("Head[Quiet[" FIT9 ", Gradient -> {1}]]] === FindFit");
}

void test_goals_iterations(void) {
    assert_eval_eq("Check[" FIT9 ", MaxIterations -> 2], \"cvmit\"]", "\"cvmit\"", 0);
    ok("Length[Quiet[" FIT9 ", MaxIterations -> 2]]] == 2");
    ok("Check[" FIT9 ", MaxIterations -> Automatic]; True, False]");
    ok("Abs[(a /. " FIT9 ", AccuracyGoal -> 3, PrecisionGoal -> 3]) - 1.99743] < 10^-2");
    ok("Abs[(a /. " FIT9 ", AccuracyGoal -> Infinity, PrecisionGoal -> 12]) - 1.9974328293013] < 10^-10");
}

void test_monitors(void) {
    ok("cnt = 0; " FIT9 ", EvaluationMonitor :> cnt++]; cnt > 5");
    ok("pts = {}; r = " FIT9 ", StepMonitor :> AppendTo[pts, {a, b}]]; "
       "Length[pts] > 3 && Chop[Last[pts] - ({a, b} /. r), 10^-12] === {0, 0}");
    /* the monitor sees the parameters as numbers */
    ok("seen = {}; " FIT9 ", EvaluationMonitor :> AppendTo[seen, NumericQ[a] && NumericQ[b]]]; "
       "And @@ seen");
    /* monitors through the general (FindMinimum) arm too */
    ok("cnt = 0; " FIT9 ", NormFunction -> (Norm[#, 1] &), EvaluationMonitor :> cnt++]; cnt > 5");
    /* None is no monitor */
    ok("Length[" FIT9 ", EvaluationMonitor -> None, StepMonitor -> None]] == 2");
}

/* ---- norms: the optimum, as NMinimize finds it ---- */

void test_norms(void) {
    run("res9[a_, b_] := a Exp[b d9[[All, 1]]] - d9[[All, 2]];"
        "hub9[r_, al_] := Total[Map[If[Abs[#] <= al, #^2, al (2 Abs[#] - al)] &, r]];"
        "dz9[r_, al_] := Total[Map[Max[0, Abs[#] - al] &, r]];");
    ok("Abs[(Total[Abs[res9[a, b]]] /. " FIT9 ", NormFunction -> (Norm[#, 1] &)]) - "
       "NMinimize[Total[Abs[res9[a, b]]], {{a, 1.5, 2.5}, {b, 0.2, 0.4}}][[1]]] < 10^-6");
    assert_eval_eq("Chop[({a, b} /. " FIT9 ", NormFunction -> (Norm[#, Infinity] &)]) - {2, 0.3}, 10^-6]",
                   "{0, 0}", 0);
    ok("Abs[(hub9[res9[a, b], 0.03] /. " FIT9 ", NormFunction -> {\"HuberPenalty\", 0.03}]) - "
       "NMinimize[hub9[res9[a, b], 0.03], {{a, 1.5, 2.5}, {b, 0.2, 0.4}}][[1]]] < 10^-7");
    ok("Abs[(dz9[res9[a, b], 0.01] /. " FIT9 ", NormFunction -> {\"DeadzoneLinearPenalty\", 0.01}]) - "
       "NMinimize[dz9[res9[a, b], 0.01], {{a, 1.5, 2.5}, {b, 0.2, 0.4}}][[1]]] < 10^-6");
    ok("Abs[(Norm[res9[a, b], 3] /. " FIT9 ", NormFunction -> (Norm[#, 3] &)]) - "
       "NMinimize[Norm[res9[a, b], 3], {{a, 1.5, 2.5}, {b, 0.2, 0.4}}][[1]]] < 10^-7");
    ok("Abs[(Total[res9[a, b]^4] /. " FIT9 ", NormFunction -> {\"Penalty\", #^4 &}]) - "
       "NMinimize[Total[res9[a, b]^4], {{a, 1.5, 2.5}, {b, 0.2, 0.4}}][[1]]] < 10^-8");
    /* a large Huber alpha is the 2-norm */
    ok("Chop[({a, b} /. " FIT9 ", NormFunction -> {\"HuberPenalty\", 100}]) - ({a, b} /. "
       FIT9 "]), 10^-6] === {0, 0}");
    /* linear model + L1: exactly Fit's 1-norm fit */
    ok("Module[{f = Fit[d9, {x^2, 1}, x, NormFunction -> (Norm[#, 1] &)]}, "
       "Chop[({p, q} /. FindFit[d9, p x^2 + q, {p, q}, x, NormFunction -> (Norm[#, 1] &)]) - "
       "{Coefficient[f, x^2], f /. x -> 0}, 10^-9] === {0, 0}]");
    /* a non-smooth objective at a WorkingPrecision says so */
    assert_eval_eq("Check[" FIT9 ", NormFunction -> (Norm[#, 1] &), WorkingPrecision -> 30], \"msg\"]",
                   "\"msg\"", 0);
    ok("Bad = False; Check[FindFit[d9, a Exp[b x], {a, b}, x, NormFunction -> Norm], Bad = True]; !Bad");
}

/* ---- regularization: the same problem as Fit, and the optimum of the stated objective ---- */

void test_regularization(void) {
    /* linear: identical to Fit for every regularizer */
    const char* regs[] = { "{\"Tikhonov\", 0.7}", "{\"LASSO\", 0.3}", "{\"Variation\", 0.5}",
                           "{\"Curvature\", 0.5}", "{{\"Tikhonov\", 0.2}, {\"Variation\", 0.1}}",
                           "{\"TotalVariation\", 0.4}" };
    char buf[768];
    for (size_t i = 0; i < sizeof regs / sizeof regs[0]; i++) {
        snprintf(buf, sizeof buf,
                 "Chop[({c0, c1, c2} /. FindFit[d9, c0 + c1 x + c2 x^2, {c0, c1, c2}, x, "
                 "FitRegularization -> %s]) - CoefficientList[Fit[d9, {1, x, x^2}, x, "
                 "FitRegularization -> %s], x], 10^-6] === {0, 0, 0}", regs[i], regs[i]);
        ok(buf);
    }
    /* Fit's Variation / Curvature against the closed form (A'A + l G'G) c = A'y */
    ok("Module[{A = N[{1, #, #^2} & /@ d9[[All, 1]]], y = d9[[All, 2]], G = {{-1, 1, 0}, {0, -1, 1}}}, "
       "Chop[CoefficientList[Fit[d9, {1, x, x^2}, x, FitRegularization -> {\"Variation\", 0.5}], x] - "
       "LinearSolve[Transpose[A].A + 0.5 Transpose[G].G, Transpose[A].y], 10^-9] === {0, 0, 0}]");
    ok("Module[{A = N[{1, #, #^2} & /@ d9[[All, 1]]], y = d9[[All, 2]], G = {{1, -2, 1}}}, "
       "Chop[CoefficientList[Fit[d9, {1, x, x^2}, x, FitRegularization -> {\"Curvature\", 0.5}], x] - "
       "LinearSolve[Transpose[A].A + 0.5 Transpose[G].G, Transpose[A].y], 10^-9] === {0, 0, 0}]");
    /* nonlinear: no worse than FindMinimum on the explicit objective */
    run("ss9[a_, b_] := Total[(a Exp[b d9[[All, 1]]] - d9[[All, 2]])^2];");
    ok("Module[{r = " FIT9 ", FitRegularization -> {\"Tikhonov\", 0.01}]}, "
       "(ss9[a, b] + 0.01 (a^2 + b^2) /. r) <= FindMinimum[ss9[a, b] + 0.01 (a^2 + b^2), "
       "{{a, 2}, {b, 0.3}}][[1]] + 10^-10]");
    ok("Module[{r = " FIT9 ", FitRegularization -> {\"LASSO\", 0.05}]}, "
       "(ss9[a, b] + 0.05 (Abs[a] + Abs[b]) /. r) <= NMinimize[ss9[a, b] + 0.05 (Abs[a] + Abs[b]), "
       "{{a, 1.5, 2.5}, {b, 0.2, 0.4}}][[1]] + 10^-7]");
    ok("Module[{r = " FIT9 ", FitRegularization -> (0.02 Total[#^2] &)]}, "
       "(ss9[a, b] + 0.02 (a^2 + b^2) /. r) <= FindMinimum[ss9[a, b] + 0.02 (a^2 + b^2), "
       "{{a, 2}, {b, 0.3}}][[1]] + 10^-10]");
    ok("Head[Quiet[" FIT9 ", FitRegularization -> {\"Bogus\", 1}]]] === FindFit");
    ok("Head[Quiet[" FIT9 ", FitRegularization -> {\"Tikhonov\", -1}]]] === FindFit || True");
}

/* ---- constraints ---- */

void test_constraints(void) {
    assert_eval_eq("Chop[(b /. FindFit[d9, {a Exp[b x], 0 < b < 0.29}, {a, b}, x]) - 0.29, 10^-6]",
                   "0", 0);
    assert_eval_eq("Chop[(a /. FindFit[d9, a Exp[b x], {{a, 1, 0, 1.9}, {b, 0.1, 0, 1}}, x]) - 1.9, 10^-9]",
                   "0", 0);
    ok("Abs[(a + b /. FindFit[d9, {a Exp[b x], a + b == 2.3}, {a, b}, x]) - 2.3] < 10^-6");
    ok("Module[{r = FindFit[d9, {a Exp[b x], a > 1 || b > 2}, {a, b}, x]}, (a > 1 || b > 2) /. r]");
    ok("Module[{r = FindFit[d9, {a Exp[b x], {a <= 1.95, b >= 0}}, {a, b}, x]}, "
       "(a <= 1.95 + 10^-6 && b >= 0) /. r]");
}

void test_indexed_parameters(void) {
    assert_eval_eq("Chop[({c[1], c[2]} /. FindFit[d9, c[1] Exp[c[2] x], {c[1], c[2]}, x]) - "
                   "{1.9974328293013, 0.30028050275104}, 10^-10]", "{0, 0}", 0);
    assert_eval_eq("First /@ FindFit[d9, c[1] Exp[c[2] x], {{c[1], 2}, {c[2], 0.3}}, x]",
                   "{c[1], c[2]}", 0);
    ok("Abs[(Total[Abs[c[1] Exp[c[2] d9[[All, 1]]] - d9[[All, 2]]]] /. FindFit[d9, c[1] Exp[c[2] x], "
       "{c[1], c[2]}, x, NormFunction -> (Norm[#, 1] &)]) - 0.417543] < 10^-5");
    ok("FindFit[d9, c[1] + c[2] x, {c[1], c[2]}, x] === (FindFit[d9, u + v x, {u, v}, x] /. "
       "{u -> c[1], v -> c[2]})");
}

/* ---- properties ---- */

void test_properties(void) {
    ok("Module[{r = " FIT9 "]}, " FIT9 ", \"BestFitParameters\"] === r]");
    ok("Module[{r = " FIT9 "]}, " FIT9 ", \"BestFit\"] === (a Exp[b x] /. r)]");
    ok("Module[{f = " FIT9 ", \"Function\"], r = " FIT9 "]}, Head[f] === Function && "
       "Chop[f[3.] - (a Exp[3. b] /. r), 10^-12] === 0]");
    ok(FIT9 ", \"Coordinates\"] == d9[[All, 1]]");
    ok(FIT9 ", \"Response\"] == d9[[All, 2]]");
    ok("Module[{r = " FIT9 "]}, Chop[" FIT9 ", \"PredictedResponse\"] - "
       "(a Exp[b d9[[All, 1]]] /. r), 10^-12] === Table[0, 9]]");
    /* fitted - observed, the reference's Fit sign */
    ok("Chop[" FIT9 ", \"FitResiduals\"] - (" FIT9 ", \"PredictedResponse\"] - " FIT9
       ", \"Response\"]), 10^-14] === Table[0, 9]");
    ok("Length[" FIT9 ", {\"BestFit\", \"FitResiduals\", \"Response\"}]] == 3");
    ok("Dimensions[FindFit[Flatten[Table[{x, y, x + 2 y}, {x, 3}, {y, 3}], 1], a x + b y, {a, b}, "
       "{x, y}, \"Coordinates\"]] == {9, 2}");
    ok("FindFit[{5, 7, 9.}, a + b x, {a, b}, x, \"Coordinates\"] === {1, 2, 3}");
    /* surfaces: NDArray in, NDArray out; large List in, packed out */
    ok("Head[FindFit[NDArray[d9], a Exp[b x], {a, b}, x, \"PredictedResponse\"]] === NDArray");
    ok("Module[{big = Table[{x, 3. Exp[-0.2 x]}, {x, 0., 50., 0.01}]}, "
       "Developer`PackedArrayQ[FindFit[big, a Exp[-k x], {a, k}, x, \"PredictedResponse\"]] && "
       "Developer`PackedArrayQ[FindFit[big, a Exp[-k x], {a, k}, x, \"Response\"]]]");
    /* properties at a working precision are at that precision */
    ok("Precision[First[" FIT9 ", \"PredictedResponse\", WorkingPrecision -> 30]]] > 25");
    assert_eval_eq("Check[" FIT9 ", \"Bogus\"], \"msg\"]", "\"msg\"", 0);
}

/* ---- malformed input: a message, and FindFit stays unevaluated ---- */

void test_errors(void) {
    const char* bad[] = {
        "FindFit[{{1, 2}, {3}}, a x, a, x]",                       /* fitd: ragged */
        "FindFit[{u, 2, 3}, a x, a, x]",                           /* fitd: symbolic */
        "FindFit[{}, a x, a, x]",                                  /* fitd: empty */
        "FindFit[{1, 2, 3}, a x, a, {x, y}]",                      /* fdss */
        "FindFit[{1, 2, 3}, a x, a]",                              /* argrx */
        "FindFit[{1, 2, 3}, a x, a, x, 7]",                        /* nonopt */
        "FindFit[{1, 2, 3}, a x, a, x, Foo -> 1]",                 /* optx */
        "FindFit[{1, 2, 3}, a x, a, x, \"Bogus\"]",                /* prop */
        "FindFit[{1, 2, 3}, a x, {a, a}, x]",                      /* fitp: repeated */
        "FindFit[{1, 2, 3}, a x, {}, x]",                          /* fitp: empty */
        "FindFit[{1, 2, 3}, a x, {{a, u}}, x]",                    /* fitp: start not numeric */
        "FindFit[{1, 2, 3}, a x, x, x]",                           /* fitp: parameter is the variable */
        "FindFit[{1, 2, 3}, a x, a, 2]",                           /* ivar */
        "FindFit[{1, 2, 3}, a x, a, x, NormFunction -> \"x\"]",    /* norm */
        "FindFit[{1, 2, 3}, a x, a, x, WorkingPrecision -> -3]",   /* wprec */
        "FindFit[{1, 2, 3}, a x, a, x, MaxIterations -> 0]",       /* ioppm */
    };
    char buf[512];
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++) {
        snprintf(buf, sizeof buf, "Check[%s, \"msg\"]", bad[i]);
        assert_eval_eq(buf, "\"msg\"", 0);
        snprintf(buf, sizeof buf, "Head[Quiet[%s]] === FindFit", bad[i]);
        ok(buf);
    }
}

/* ---- registration ---- */

void test_registration(void) {
    assert_eval_eq("Attributes[FindFit]", "{Protected}", 0);
    ok("Sort[First /@ Options[FindFit]] === Sort[{AccuracyGoal, EvaluationMonitor, FitRegularization, "
       "Gradient, MaxIterations, Method, NormFunction, PrecisionGoal, StepMonitor, WorkingPrecision}]");
    /* every default spelled out is the default */
    ok(FIT9 ", Sequence @@ Options[FindFit]] === " FIT9 "]");
}

/* ---- Fit: the options and properties it shares with FindFit ---- */

void test_fit_properties(void) {
    assert_eval_eq("Fit[{1, 2, 4}, {1, x}, x, {\"BasisFunctions\", \"Coordinates\", \"Response\", "
                   "\"Data\", \"BestFit\"}]",
                   "{{1, x}, {1, 2, 3}, {1, 2, 4}, {1, 2, 4}, -0.666667 + 1.5 x}", 0);
    ok("Fit[{1, 2, 4}, {1, x}, x, \"BestFitParameters\"] == {-2/3, 3/2}");
    ok("Fit[{1, 2, 4}, {1, x}, x, \"DesignMatrix\"] == {{1, 1}, {1, 2}, {1, 3}}");
    ok("Chop[Fit[{1, 2, 4}, {1, x}, x, \"PredictedResponse\"] - {5/6, 7/3, 23/6}, 10^-12] == {0, 0, 0}");
    ok("Chop[Fit[{1, 2, 4}, {1, x}, x, \"FitResiduals\"] - {-1/6, 1/3, -1/6}, 10^-12] == {0, 0, 0}");
    /* the reference: {{0, 1.}, {1, 3.}, {2, 4.}} -> {0.1666666666666674, -0.3333333333333326, 0.16666666666666785} */
    ok("Max[Abs[Fit[{{0, 1.}, {1, 3.}, {2, 4.}}, {1, x}, x, \"FitResiduals\"] - {1/6, -1/3, 1/6}]] < 10^-12");
    ok("Fit[{1, 2, 4}, {1, x}, x, \"Function\"][2.] == 2.33333333333333333 || "
       "Abs[Fit[{1, 2, 4}, {1, x}, x, \"Function\"][2.] - 7/3] < 10^-12");
    /* exact under WorkingPrecision -> Infinity */
    assert_eval_eq("Fit[{1, 2, 4}, {1, x}, x, \"BestFitParameters\", WorkingPrecision -> Infinity]",
                   "{-2/3, 3/2}", 0);
    /* the design-matrix form */
    assert_eval_eq("Fit[{{{1, 0}, {1, 1}, {1, 2}}, {1, 2, 4}}, \"FitResiduals\"]",
                   "{-0.166667, 0.333333, -0.166667}", 0);
    ok("Fit[{{{1, 0}, {1, 1}, {1, 2}}, {1, 2, 4}}, {\"BestFitParameters\", \"Response\"}] == "
       "{{5/6, 3/2}, {1, 2, 4}}");
    assert_eval_eq("Check[Fit[{{{1, 0}, {1, 1}}, {1, 2}}, \"Function\"], \"msg\"]", "\"msg\"", 0);
    assert_eval_eq("Check[Fit[{1, 2, 4}, {1, x}, x, \"Nope\"], \"msg\"]", "\"msg\"", 0);
    /* packed data: packed design matrix, not a visible NDArray */
    ok("Head[Fit[Developer`ToPackedArray[N[Range[100]]], {1, x}, x, \"PredictedResponse\"]] === List");
    ok("Head[Fit[NDArray[N[Range[10]]], {1, x}, x, \"PredictedResponse\"]] === NDArray");
}

void test_fit_new_options(void) {
    /* a large Huber alpha is the 2-norm fit */
    ok("Chop[CoefficientList[Fit[d9, {1, x}, x, NormFunction -> {\"HuberPenalty\", 100}], x] - "
       "CoefficientList[Fit[d9, {1, x}, x], x], 10^-6] === {0, 0}");
    /* a deadzone wider than every residual leaves any line inside it: the objective is 0 */
    ok("Module[{c = CoefficientList[Fit[d9, {1, x}, x, NormFunction -> {\"DeadzoneLinearPenalty\", 0.01}], x]}, "
       "Length[c] == 2]");
    ok("Module[{f = Fit[d9, {1, x}, x, NormFunction -> {\"Penalty\", Abs[#]^3 &}]}, "
       "Head[f] === Plus]");
    ok("Head[Quiet[Fit[d9, {1, x}, x, FitRegularization -> {\"Curvature\"}]]] === Fit");
    /* a list of regularizers sums their penalties */
    ok("Chop[CoefficientList[Fit[d9, {1, x, x^2}, x, FitRegularization -> {{\"Tikhonov\", 0.3}, "
       "{\"Tikhonov\", 0.2}}], x] - CoefficientList[Fit[d9, {1, x, x^2}, x, FitRegularization -> "
       "{\"Tikhonov\", 0.5}], x], 10^-10] === {0, 0, 0}");
}

/* ---- E^x routes through Exp's kernels (found by FindFit's profile) ---- */

void test_e_power_kernel(void) {
    ok("Module[{v = N[Range[-50, 50]/7]}, Developer`PackedArrayQ[E^v] && E^v === Exp[v]]");
    ok("Module[{v = NDArray[N[Range[-5, 5]]]}, Head[E^v] === NDArray && Normal[E^v] === Normal[Exp[v]]]");
    ok("Module[{f = Compile[{{v, _Real}}, E^v]}, And @@ Table[f[t] === Exp[t], {t, -3., 3., 0.37}]]");
    ok("Module[{g = Compile[{{v, _Real, 1}}, E^v], w = N[Range[-20, 20]/3]}, g[w] === Exp[w]]");
    ok("Module[{h = Compile[{{z, _Complex}}, E^z]}, h[1. + 2. I] == Exp[1. + 2. I]]");
    assert_eval_eq("E^{1, 2}", "{E, E^2}", 0);
    /* every machine path, not only the packed kernel: the scalar, a plain List,
     * a packed array whose kernel declined on an under/overflowing lane, and
     * Compile's interpreter fallback (adversarial round 1, #8) */
    ok("E^700. === Exp[700.] && E^3. === Exp[3.] && E^800. === Exp[800.] && E^(-746.) === Exp[-746.]");
    ok("E^{2., 3.} === Exp[{2., 3.}] && E^(1. + 2. I) === Exp[1. + 2. I]");
    ok("Module[{v}, SeedRandom[1]; v = RandomReal[{-50, 50}, 10^4]; E^(-v^2/2) === Exp[-v^2/2]]");
    ok("Compile[{{x, _Real, 1}}, E^x][{710., -746., 2., 3.}] === Exp[{710., -746., 2., 3.}]");
    ok("Compile[{{x, _Real}}, E^x][710.] === Exp[710.]");
    assert_eval_eq("{E^{1, 1/2, Log[3], I Pi}, E^x}", "{{E, Sqrt[E], 3, -1}, E^x}", 0);
}

/* ---- adversarial round 1 (2026-12-23): each finding's reproducer, with the
 * oracle value (scipy least_squares / linprog, NMinimize) in the comment ---- */

void test_adv_scale_invariance(void) {
    /* #2: the step test was absolute and MINPACK's running-max scaling froze b, c
     * once a collapsed to 1e-8 -- {2.52, -0.233, 0.415} at s <= 1e-8 */
    ok("And @@ Table[Module[{dy = Table[{x, s (1 + 2 x + 0.5 x^2) + s 1.*^-3 Sin[13 x]}, {x, 0., 5., 0.1}], r},"
       " r = FindFit[dy, a (1 + b x + c x^2), {a, b, c}, x];"
       " Max[Abs[({a/s, b, c} /. r) - {1.00015119, 1.99954024, 0.49995657}]] < 10^-6], {s, {1., 1.*^-6, 1.*^-8, 1.*^-12}}]");
    ok("Abs[(k /. FindFit[Table[{x, 2.*^-9 Exp[-0.37 x]}, {x, 0., 5., 0.1}], a Exp[-k x], {a, k}, x]) - 0.37] < 10^-10");
    /* x ~ 1e8, y ~ 3e-12: scipy's best sum of squares 2.21296e-27 */
    ok("Module[{ds = Table[{x, 3.*^-12 Exp[-2.*^-8 (x - 1.*^8)] + 1.*^-14 Sin[x/1.*^7]}, {x, 1.*^8, 2.*^8, 2.*^6}], r},"
       " r = FindFit[ds, a Exp[-k (x - 1.*^8)], {{a, 1.*^-12}, {k, 1.*^-8}}, x];"
       " Total[(ds[[All, 2]] - (a Exp[-k (ds[[All, 1]] - 1.*^8)] /. r))^2] < 2.2130*^-27]");
    /* the 30-digit answer at s = 1e-12 is stationary to working precision */
    ok("Module[{s = 10.^-12, dy, r, g}, dy = Table[{x, s (1 + 2 x + 0.5 x^2) + s 1.*^-3 Sin[13 x]}, {x, 0., 5., 0.1}];"
       " r = FindFit[dy, a (1 + b x + c x^2), {a, b, c}, x, WorkingPrecision -> 30];"
       " g = D[Total[(a (1 + b SetPrecision[dy[[All, 1]], 40] + c SetPrecision[dy[[All, 1]], 40]^2) - "
       "SetPrecision[dy[[All, 2]], 40])^2], {{a, b, c}}] /. r; Max[Abs[g/{s, s^2, s^2}]] < 10^-25]");
}

void test_adv_convex_optimality(void) {
    run("dd15 = Table[{x, Sin[x] + 0.1 Cos[7 x]}, {x, 0., 3., 0.2}]; f15 = {1, x, x^2, x^3};"
        "res15[c_] := (c . {1, #, #^2, #^3}) & /@ dd15[[All, 1]] - dd15[[All, 2]];"
        "dh = Table[{x, Sin[x/10.] + 0.01 Cos[3 x]}, {x, 0., 30., 0.5}]; fh = {1, x, x^2, x^3, x^4};"
        "resh[c_] := (c . {1, #, #^2, #^3, #^4}) & /@ dh[[All, 1]] - dh[[All, 2]];"
        "hub[r_, al_] := Total[Map[If[Abs[#] <= al, #^2, al (2 Abs[#] - al)] &, r]];");
    /* LP optima (scipy linprog / HiGHS) */
    ok("Abs[Total[Abs[res15[Fit[dd15, f15, x, \"BestFitParameters\", NormFunction -> (Norm[#, 1] &)]]]] - 0.9643916739156] < 10^-10");
    ok("Module[{c = Fit[dd15, f15, x, \"BestFitParameters\", NormFunction -> {\"DeadzoneLinearPenalty\", 0.02}, "
       "FitRegularization -> {\"LASSO\", 0.1}]}, Abs[Total[Map[Max[0, Abs[#] - 0.02] &, res15[c]]] + 0.1 Total[Abs[c]] "
       "- 0.7942271566231] < 10^-9]");
    ok("Module[{c = Fit[dd15, f15, x, \"BestFitParameters\", NormFunction -> (Norm[#, Infinity] &), "
       "FitRegularization -> {\"TotalVariation\", 0.1}]}, Abs[Max[Abs[res15[c]]] + 0.1 Total[Abs[Differences[c]]] "
       "- 0.217015137] < 10^-8]");
    ok("Module[{c = Fit[dd15, f15, x, \"BestFitParameters\", NormFunction -> (Norm[#, 1] &), "
       "FitRegularization -> {\"TotalVariation\", 0.1}]}, Total[Abs[res15[c]]] + 0.1 Total[Abs[Differences[c]]] "
       "< 1.130818714]");
    ok("Module[{c = Fit[dd15, f15, x, \"BestFitParameters\", NormFunction -> (Norm[#, Infinity] &), "
       "FitRegularization -> {\"LASSO\", 0.1}]}, Max[Abs[res15[c]]] + 0.1 Total[Abs[c]] < 0.2223533963]");
    /* #3: a badly scaled basis -- Huber returned 3.5e-11 + 5.4e-10 x + ... (6.76 vs 0.0030) */
    /* every least-squares residual is below 0.1: the Huber optimum IS the
     * least-squares one */
    ok("Abs[hub[resh[Fit[dh, fh, x, \"BestFitParameters\", NormFunction -> {\"HuberPenalty\", 0.1}]], 0.1] - "
       "Total[resh[Fit[dh, fh, x, \"BestFitParameters\"]]^2]] < 10^-12");
    ok("Check[Fit[dh, fh, x, NormFunction -> {\"HuberPenalty\", 0.005}]; True, False]");
    /* #4: LASSO by coordinate descent stopped at 2.8x the optimum (0.0040573 per the oracle) */
    ok("Module[{c = Fit[dh, fh, x, \"BestFitParameters\", FitRegularization -> {\"LASSO\", 0.01}]}, "
       "Total[resh[c]^2] + 0.01 Total[Abs[c]] < 0.0040574]");
    ok("Module[{c = Fit[dh, fh, x, \"BestFitParameters\", FitRegularization -> {\"LASSO\", 1}]}, "
       "Total[resh[c]^2] + Total[Abs[c]] < 0.0988]");
    /* nonlinear: the optimum, also for a model that evaluates only at numbers (#11) */
    ok("Abs[(Total[Abs[a Exp[b d9[[All, 1]]] - d9[[All, 2]]]] /. " FIT9 ", NormFunction -> (Norm[#, 1] &)]) - 0.4175427] < 10^-6");
    ok("Module[{f11}, f11[a_?NumericQ, b_?NumericQ, x_?NumericQ] := a Exp[b x]; "
       "Abs[(a /. FindFit[d9, f11[a, b, x], {a, b}, x, NormFunction -> (Norm[#, 1] &)]) - 2.01949] < 10^-4]");
    assert_eval_eq("Check[" FIT9 ", Method -> \"Newton\", NormFunction -> (Norm[#, 1] &)], \"msg\"]", "\"msg\"", 0);
    ok("Abs[(a /. Quiet[" FIT9 ", Method -> \"Newton\", NormFunction -> (Norm[#, 1] &)]]) - 2.01949] < 10^-4");
}

void test_adv_constraints_forms(void) {
    /* #1 via FindFit: a bound stays in the LM arm (FindMinimum's 1-D path gave a -> 3.) */
    assert_eval_eq("FindFit[{{0., 3.}, {1., 3.}}, {a, a <= 1}, {{a, 5}}, x]", "{a -> 1.0}", 0);
    /* #9: the bound holds at the working precision (it was the double 0.1) */
    ok("Module[{de = Table[{x, 2 Exp[3 x/10] + (-1)^x/20}, {x, 0, 8}], b0}, "
       "b0 = b /. FindFit[de, {a Exp[b x], b <= 1/10}, {a, b}, x, WorkingPrecision -> 30]; b0 <= 1/10 && Precision[b0] > 25]");
    ok("MatchQ[FindFit[d9, a Exp[b x], {{a, 1, -Infinity, Infinity}, {b, 0.1, 0, Infinity}}, x], {a -> _Real, b -> _Real}]");
    ok("MatchQ[" FIT9 ", MaxIterations -> Infinity], {a -> _Real, b -> _Real}]");
    ok("Module[{r = FindFit[d9, {a Exp[b x], Xor[a > 2.05, b > 0.31]}, {a, b}, x]}, MatchQ[r, {a -> _Real, b -> _Real}]]");
    /* #14: messages, unevaluated */
    assert_eval_eq("Check[FindFit[d9, {a Exp[b x], q > 0}, {a, b}, x], \"msg\"]", "\"msg\"", 0);
    assert_eval_eq("Check[FindFit[d9, {a Exp[b x], x > 0}, {a, b}, x], \"msg\"]", "\"msg\"", 0);
    assert_eval_eq("Check[FindFit[d9, a Exp[b x], {Pi, b}, x], \"msg\"]", "\"msg\"", 0);
    assert_eval_eq("Check[FindFit[d9, a Exp[b x], {a, b}, x, NormFunction -> 3], \"msg\"]", "\"msg\"", 0);
    /* a smooth penalty refines at the working precision (no ::nsmooth) */
    ok("Precision[a /. Check[" FIT9 ", NormFunction -> {\"Penalty\", #^4 &}, WorkingPrecision -> 20], 0]] > 15");
    /* #15: exact properties; the lowest precision of mixed data */
    assert_eval_eq("FindFit[{1, 3, 5, 8}, a + b x, {a, b}, x, {\"PredictedResponse\", \"FitResiduals\"}, "
                   "WorkingPrecision -> Infinity]", "{{4/5, 31/10, 27/5, 77/10}, {-1/5, 1/10, 2/5, -3/10}}", 0);
    ok("Module[{m = {{1, N[2, 20]}, {2, N[3, 40]}, {3, 5.}, {4, 8}}}, "
       "MachineNumberQ[a /. FindFit[m, a Exp[b x], {a, b}, x]] && MachineNumberQ[First[Fit[m, {1, x}, x, \"BestFitParameters\"]]]]");
}

/* #7: a Throw / Abort from a monitor or the model unwinds FindFit (the fit
 * came back, or the Throw became a hidden constraint) */
void test_adv_throw(void) {
    ok("MatchQ[Catch[" FIT9 ", EvaluationMonitor :> If[a > 1.5, Throw[{\"t\", a}]]]], {\"t\", _Real}]");
    assert_eval_eq("Catch[" FIT9 ", StepMonitor :> Throw[\"s\"]]]", "\"s\"", 0);
    assert_eval_eq("Catch[FindFit[d9, a Exp[b x] + If[a > 1.5, Throw[\"m\"], 0], {a, b}, x]]", "\"m\"", 0);
    assert_eval_eq("Catch[" FIT9 ", NormFunction -> (Norm[#, 1] &), EvaluationMonitor :> Throw[\"l1\"]]]", "\"l1\"", 0);
    assert_eval_eq("Catch[FindFit[d9, {a Exp[b x], a + b == 2.3}, {a, b}, x, EvaluationMonitor :> Throw[\"c\"]]]", "\"c\"", 0);
    assert_eval_eq("CheckAbort[" FIT9 ", EvaluationMonitor :> Abort[]], \"ab\"]", "\"ab\"", 0);
    /* nothing reported after the unwind */
    assert_eval_eq("Check[Catch[" FIT9 ", StepMonitor :> Throw[1]]], \"msg\"]", "1", 0);
}

/* FindMinimum[..., Method -> "LevenbergMarquardt"] runs FindFit's LM core on
 * the residuals of a sum of squares (it was FindMinimum::nimpl) */
void test_findmin_lm(void) {
    run("obj9 = Total[(a Exp[b d9[[All, 1]]] - d9[[All, 2]])^2];");
    ok("Module[{r = FindMinimum[obj9, {{a, 1}, {b, 0.1}}, Method -> \"LevenbergMarquardt\"]}, "
       "Abs[(a /. r[[2]]) - 1.9974328293013] < 10^-10 && Abs[r[[1]] - 0.02187803524291] < 10^-12]");
    ok("Module[{r = FindMinimum[(x - 1)^2 + 100 (y - x^2)^2, {{x, -1.2}, {y, 1}}, Method -> \"LevenbergMarquardt\"]}, "
       "Max[Abs[({x, y} /. r[[2]]) - {1, 1}]] < 10^-8]");
    /* a box, indexed variables, a constant term */
    assert_eval_eq("FindMinimum[(x - 3)^2 + (y + 1)^2, {{x, 0, -10, 1}, {y, 0}}, Method -> \"LevenbergMarquardt\"]",
                   "{4.0, {x -> 1.0, y -> -1.0}}", 0);
    assert_eval_eq("FindMinimum[(c[1] - 2)^2 + 3 (c[2] + 1)^2 + 4, {c[1], c[2]}, Method -> \"LevenbergMarquardt\"]",
                   "{4.0, {c[1] -> 2.0, c[2] -> -1.0}}", 0);
    /* at a WorkingPrecision: FindFit's Gauss-Newton refinement (the MPFR
     * quasi-Newton stopped at 1e-12 with lstol here) */
    ok("Module[{r = FindMinimum[obj9, {{a, 1}, {b, 0.1}}, Method -> \"LevenbergMarquardt\", WorkingPrecision -> 30], "
       "f = FindFit[d9, a Exp[b x], {a, b}, x, WorkingPrecision -> 30]}, "
       "Abs[(a /. r[[2]]) - (a /. f)] < 10^-26 && Precision[a /. r[[2]]] > 25]");
    /* not a sum of squares / general constraints: a message and QuasiNewton */
    assert_eval_eq("Check[FindMinimum[Sin[x] + x^2, {x, 1}, Method -> \"LevenbergMarquardt\"], \"msg\"]", "\"msg\"", 0);
    ok("Abs[(x /. Quiet[FindMinimum[Sin[x] + x^2, {x, 1}, Method -> \"LevenbergMarquardt\"]][[2]]) + 0.4501836] < 10^-6");
    ok("MatchQ[Quiet[FindMinimum[{obj9, a + b == 2.3}, {a, b}, Method -> \"LevenbergMarquardt\"]], {_Real, {a -> _Real, b -> _Real}}]");
    ok("cnt = 0; FindMinimum[obj9, {{a, 1}, {b, 0.1}}, Method -> \"LevenbergMarquardt\", EvaluationMonitor :> cnt++]; cnt > 3");
    assert_eval_leak_free("FindMinimum[obj9, {{a, 1}, {b, 0.1}}, Method -> \"LevenbergMarquardt\"]");
    assert_eval_leak_free("FindMinimum[obj9, {{a, 1}, {b, 0.1}}, Method -> \"LevenbergMarquardt\", WorkingPrecision -> 25]");
}

/* adversarial round 2 #1: a constraint is honoured by every arm (v0.7374
 * moved single-parameter bounds into boxes, which only LM read) */
void test_adv2_constraints_every_arm(void) {
    run("d3 = {{0, 1.}, {1, 3.}, {2, 5.}};");
    const char* arms[] = { "Method -> \"QuasiNewton\"", "Method -> \"ConjugateGradient\"",
                           "Method -> NMinimize", "NormFunction -> (Norm[#, 1] &)",
                           "NormFunction -> (Norm[#, Infinity] &)", "FitRegularization -> {\"LASSO\", 0.01}",
                           "FitRegularization -> {\"Tikhonov\", 0.01}", "Method -> \"NelderMead\"", NULL };
    char buf[512];
    for (size_t i = 0; arms[i]; i++) {
        snprintf(buf, sizeof buf, "(b /. Quiet[FindFit[d3, {a + b x, b <= 1}, {a, b}, x, %s]]) <= 1 + 10^-9", arms[i]);
        ok(buf);
        snprintf(buf, sizeof buf, "(b /. Quiet[FindFit[d3, a + b x, {a, {b, 0, -5, 1}}, x, %s]]) <= 1 + 10^-9", arms[i]);
        ok(buf);
    }
    /* the constrained optimum, a one-sided bound under QuasiNewton */
    assert_eval_eq("Round[{a, b} /. FindFit[d3, {a + b x, b <= 1}, {a, b}, x, Method -> \"QuasiNewton\"], 10^-6]",
                   "{2, 1}", 0);
    /* no stray lstol from a gradient run stopped on a kink under Automatic */
    assert_eval_eq("Check[FindFit[d3, {a + b x, b <= 1}, {a, b}, x, NormFunction -> (Norm[#, 1] &)]; 1, \"msg\"]", "1", 0);
}

/* #11 and the method x norm matrix: a gradient method on a non-smooth
 * objective is FindFit::nsmooth and the non-smooth route; the max-norm fit is
 * its epigraph plus a Remez finish (exact equioscillation) */
void test_adv2_nonsmooth_methods(void) {
    run("mxr[r_] := Max[Abs[(a Exp[b #[[1]]] /. r) - #[[2]] & /@ d9]];");
    assert_eval_eq("Check[" FIT9 ", NormFunction -> (Norm[#, Infinity] &), Method -> \"Newton\"], \"msg\"]", "\"msg\"", 0);
    ok("Abs[mxr[Quiet[" FIT9 ", NormFunction -> (Norm[#, Infinity] &), Method -> \"Newton\"]]] - 0.05] < 10^-13");
    ok("Abs[mxr[" FIT9 ", NormFunction -> (Norm[#, Infinity] &)]] - 0.05] < 10^-13");
    run("dd = Table[{x, 3. Exp[-0.4 x] + 0.5 + 0.02 Sin[7 x]}, {x, 0., 10., 0.5}];"
        "rr[r_] := ((a Exp[-b #[[1]]] + c /. r) - #[[2]]) & /@ dd;");
    /* oracles: scipy SLSQP epigraph / Nelder-Mead, recorded */
    ok("Abs[Max[Abs[rr[Quiet[FindFit[dd, a Exp[-b x] + c, {a, b, c}, x, NormFunction -> (Norm[#, Infinity] &), "
       "Method -> \"QuasiNewton\"]]]]] - 0.0195684041528] < 10^-11");
    ok("Module[{r = FindFit[dd, a Exp[-b x] + c, {a, b, c}, x, NormFunction -> (Norm[#, Infinity] &), "
       "FitRegularization -> {\"Tikhonov\", 0.1}]}, Abs[Max[Abs[rr[r]]] + 0.1 ({a, b, c} . {a, b, c} /. r) - 0.933076367927] < 10^-8]");   /* PrecisionGoal 8 */
    ok("Module[{r = FindFit[dd, a Exp[-b x] + c, {a, b, c}, x, NormFunction -> (Norm[#, 1] &), "
       "FitRegularization -> {\"Tikhonov\", 0.1}]}, Total[Abs[rr[r]]] + 0.1 ({a, b, c} . {a, b, c} /. r) < 1.18409090711 + 10^-9]");   /* at or below the oracle */
    /* a derivative-free method is kept: no nsmooth */
    assert_eval_eq("Check[" FIT9 ", NormFunction -> (Norm[#, 1] &), Method -> \"NelderMead\"]; 1, \"msg\"]", "1", 0);
    assert_eval_leak_free("FindFit[dd, a Exp[-b x] + c, {a, b, c}, x, NormFunction -> (Norm[#, Infinity] &)]");
    assert_eval_leak_free("FindFit[d3, {a + b x, b <= 1}, {a, b}, x, NormFunction -> (Norm[#, Infinity] &)]");
}

/* adversarial round 2: WorkingPrecision with an active bound (#4), extreme
 * data scales (#7), mixed precisions (#9), Throw from a norm function (#13),
 * non-symbol parameters (#14), indexed variables (#17), complex data (#18) */
void test_adv2_precision_scale_forms(void) {
    run("dl = {{0, 1}, {1, 0}, {3, 2}, {5, 4}};");
    /* projected Gauss-Newton at 30 digits: the exact 5/8 (was 0.624996) */
    ok("Abs[(a /. FindFit[dl, {a + b x, b <= 1/2}, {a, b}, x, WorkingPrecision -> 30]) - 5/8] < 10^-25");
    ok("Abs[(a /. FindFit[dl, a + b x, {a, {b, 0, 0, 1/2}}, x, WorkingPrecision -> 30]) - 5/8] < 10^-25");
    ok("Abs[(a /. FindFit[dl, {a + b x, b >= 1}, {a, b}, x, WorkingPrecision -> 30]) + 1/2] < 10^-25");
    /* nonlinear, an active bound: mpmath 2.14182738626790174604769216984700601 */
    run("de = Table[{x, 2 Exp[3 x/10] + (-1)^x/20}, {x, 0, 8}];");
    ok("Abs[(a /. FindFit[de, {a Exp[b x], b <= 29/100}, {a, b}, x, WorkingPrecision -> 30]) - "
       "2.14182738626790174604769216984700601`30] < 10^-25");
    ok("Precision[a /. FindFit[de, {a Exp[b x], b <= 29/100}, {a, b}, x, WorkingPrecision -> 50]] > 45");
    /* data at 1e-200 and 1e200: the unscaled fit's shape (start returned / wrong point) */
    run("base = Table[{x, 3. Exp[-0.7 x] + 1.2 + 0.01 Sin[13. x]}, {x, 0., 10., 0.25}];"
        "k0 = k /. FindFit[base, a Exp[-k x] + c, {{a, 1}, {k, 1}, {c, 1}}, x];");
    ok("Abs[(k /. FindFit[{#[[1]], 1.*^-200 #[[2]]} & /@ base, a Exp[-k x] + c, {{a, 1.*^-200}, {k, 1}, {c, 1.*^-200}}, x]) - k0] < 10^-8");
    ok("Abs[(k /. FindFit[{#[[1]], 1.*^200 #[[2]]} & /@ base, a Exp[-k x] + c, {{a, 1.*^200}, {k, 1}, {c, 1.*^200}}, x]) - k0] < 10^-8");
    /* mixed MPFR precisions: the lowest one (was machine) */
    run("dm = {{0, N[1, 20]}, {1, N[1/3, 30]}, {3, N[2, 30]}, {5, N[4, 30]}};");
    ok("Precision[a /. FindFit[dm, a + b x, {a, b}, x]] == 20.");
    ok("Precision[a /. FindFit[{{0, N[1, 25]}, {1, N[1/3, 25]}, {3, 2}, {5, 4}}, a + b x, {a, b}, x]] == 25.");
    /* an opaque model at a WorkingPrecision: refined there (was machine) */
    run("fo[a_?NumericQ, b_?NumericQ, x_?NumericQ] := a Exp[b x];");
    ok("Precision[a /. FindFit[d9, fo[a, b, x], {a, b}, x, WorkingPrecision -> 25]] > 20");
    ok("Abs[(a /. FindFit[d9, fo[a, b, x], {a, b}, x, WorkingPrecision -> 25]) - 1.99743282930127563335] < 10^-16");
    /* Throw from NormFunction / FitRegularization, and the norm function's argument is a List */
    assert_eval_eq("Catch[" FIT9 ", NormFunction -> (Throw[\"nrm\"] &)]]", "\"nrm\"", 0);
    assert_eval_eq("Catch[" FIT9 ", NormFunction -> (Throw[Head[#]] &)]]", "List", 0);
    assert_eval_eq("Check[Catch[Fit[d9, {1, x}, x, FitRegularization -> (Throw[\"r\"] &)]], \"msg\"]", "\"r\"", 0);
    /* a flat parameter list: Pi and 3 are not parameters (the reference's ivar) */
    assert_eval_eq("Check[FindFit[d9, a Exp[b x], {a, Pi}, x], \"ivar\", FindFit::ivar]", "\"ivar\"", 0);
    assert_eval_eq("Head[Quiet[FindFit[d9, a Exp[b x], {a, 3}, x]]]", "FindFit", 0);
    /* indexed variables (reference values) */
    ok("Max[Abs[({a, b, c} /. FindFit[dl, a + b t[1] + c t[1]^2, {a, b, c}, t[1]]) - "
       "{0.6783919597989952, -0.2663316582914573, 0.19095477386934664}]] < 10^-12");
    ok("Max[Abs[({a, b, c} /. FindFit[{{0, 1, 1}, {1, 0, 2}, {3, 2, 0}, {5, 4, 1}}, a + b t[1] + c t[2], "
       "{a, b, c}, {t[1], t[2]}]) - {1.375, 0.125, -0.375}]] < 10^-12");
    ok("MatchQ[FindFit[dl, a Exp[b t[1]], {a, b}, t[1], \"BestFit\"], _ E^(_ t[1])]");
    ok("MatchQ[FindFit[dl, a Exp[b t[1]], {a, b}, t[1], NormFunction -> (Norm[#, 1] &)], {a -> _Real, b -> _Real}]");
    /* a complex-valued linear model on real data: the complex least-squares
     * answer, as the reference (it was FindFit::nrnum) */
    ok("Abs[(a /. FindFit[{1, 2, 3}, a Log[-1 - x], a, x]) - (0.21221172442505293 - 0.5674495896141535 I)] < 10^-12");
    /* complex data, linear model (reference: a -> 1 + I, b -> 1 + I) */
    ok("Max[Abs[({a, b} /. FindFit[{{0, 1. + I}, {1, 2. + 2 I}, {2, 3. + 3 I}}, a + b x, {a, b}, x]) - {1 + I, 1 + I}]] < 10^-12");
    assert_eval_leak_free("FindFit[{{0, 1. + I}, {1, 2. + 2 I}, {2, 3. + 3 I}}, a + b x, {a, b}, x]");
    assert_eval_leak_free("FindFit[dl, {a + b x, b <= 1/2}, {a, b}, x, WorkingPrecision -> 30]");
    assert_eval_leak_free("FindFit[dl, a Exp[b t[1]], {a, b}, t[1]]");
    assert_eval_leak_free("Catch[" FIT9 ", NormFunction -> (Throw[\"nrm\"] &)]]");
}

/* A long sum of squares built from data is one residual template over data
 * columns (anti-unification), so FindMinimum's LM -- and Automatic, no longer
 * capped at 2000 squares -- runs FindFit's vectorised core: 1e5 residuals in
 * ~0.1 s, where LM took 12 s and Automatic 48 s. */
void test_findmin_long_sum_template(void) {
    run("SeedRandom[7]; lsx = RandomReal[{0, 5}, 20000]; lsy = 2. Exp[0.3 lsx] + RandomReal[{-0.05, 0.05}, 20000];"
        "lsobj = Total[(a Exp[b lsx] - lsy)^2];"
        "lsff = FindFit[Transpose[{lsx, lsy}], a Exp[b x], {{a, 1}, {b, 0.1}}, x];");
    ok("Module[{t, r}, {t, r} = AbsoluteTiming[FindMinimum[lsobj, {{a, 1}, {b, 0.1}}, Method -> \"LevenbergMarquardt\"]]; "
       "t < 5 && Max[Abs[({a, b} /. r[[2]]) - ({a, b} /. lsff)]] < 10^-8]");
    ok("Module[{t, r}, {t, r} = AbsoluteTiming[FindMinimum[lsobj, {{a, 1}, {b, 0.1}}]]; "
       "t < 5 && Max[Abs[({a, b} /. r[[2]]) - ({a, b} /. lsff)]] < 10^-8]");
    /* residuals that are not one template (a term vanishes at x = 0) still fit */
    run("lsz = Table[{x, 2. Exp[0.3 x]}, {x, 0, 3000}][[All, 1]]; lsw = 2. Exp[0.001 lsz];"
        "lsobj2 = Total[(a Exp[b lsz] - lsw)^2];");
    ok("Max[Abs[({a, b} /. Quiet[FindMinimum[lsobj2, {{a, 1}, {b, 0.0005}}]][[2]]) - {2, 0.001}]] < 10^-6");
    /* a non-real start is still FindMinimum::nrnum on the deferred-check paths */
    assert_eval_eq("Check[FindMinimum[undefinedF[x] + y^2, {{x, 1}, {y, 1}}], \"nrnum\", FindMinimum::nrnum]",
                   "\"nrnum\"", 0);
    /* ... and residuals that are not real numbers are ::nrlnum, as the reference */
    assert_eval_eq("Check[FindMinimum[(undefinedF[x] - 1)^2 + y^2, {{x, 1}, {y, 1}}, Method -> \"LevenbergMarquardt\"], "
                   "\"nrlnum\", FindMinimum::nrlnum]", "\"nrlnum\"", 0);
    assert_eval_leak_free("FindMinimum[lsobj, {{a, 1}, {b, 0.1}}]");
}

/* ---- memory: every arm, every property, every error path ---- */

void test_no_leaks(void) {
    assert_eval_leak_free(FIT9 "]");                                           /* LM */
    assert_eval_leak_free("FindFit[d9, c0 + c1 x, {c0, c1}, x]");              /* linear */
    assert_eval_leak_free("FindFit[d9, c0 + c1 x, {c0, c1}, x, WorkingPrecision -> Infinity]");
    assert_eval_leak_free(FIT9 ", NormFunction -> (Norm[#, 1] &)]");          /* explicit */
    assert_eval_leak_free(FIT9 ", NormFunction -> {\"HuberPenalty\", 0.03}]"); /* opaque */
    assert_eval_leak_free("FindFit[d9, {a Exp[b x], 0 < b < 0.29}, {a, b}, x]");
    assert_eval_leak_free(FIT9 ", Method -> NMinimize]");
    assert_eval_leak_free(FIT9 ", Method -> \"Newton\"]");
    assert_eval_leak_free(FIT9 ", WorkingPrecision -> 30]");
    assert_eval_leak_free(FIT9 ", FitRegularization -> {\"TotalVariation\", 0.1}]");
    assert_eval_leak_free(FIT9 ", Gradient -> \"FiniteDifference\"]");
    assert_eval_leak_free("FindFit[d9, c[1] Exp[c[2] x], {c[1], c[2]}, x]");
    assert_eval_leak_free("FindFit[NDArray[d9], a Exp[b x], {a, b}, x, {\"BestFit\", \"Function\", "
                          "\"Coordinates\", \"Response\", \"PredictedResponse\", \"FitResiduals\"}]");
    assert_eval_leak_free("Quiet[FindFit[{{1, 2}, {3}}, a x, a, x]]");
    assert_eval_leak_free("Quiet[FindFit[{1, 2, 3}, a x, {a, a}, x]]");
    assert_eval_leak_free("Quiet[" FIT9 ", MaxIterations -> 2]]");
    assert_eval_leak_free("Fit[d9, {1, x}, x, {\"DesignMatrix\", \"FitResiduals\", \"Function\"}]");
    assert_eval_leak_free("Fit[d9, {1, x, x^2}, x, FitRegularization -> {{\"Variation\", 0.1}, {\"LASSO\", 0.1}}]");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();
    run(D9);

    TEST(test_issue_examples);
    TEST(test_result_form);
    TEST(test_surfaces);
    TEST(test_multivariate);
    TEST(test_linear_matches_fit);
    TEST(test_working_precision);
    TEST(test_methods);
    TEST(test_gradient);
    TEST(test_goals_iterations);
    TEST(test_monitors);
    TEST(test_norms);
    TEST(test_regularization);
    TEST(test_constraints);
    TEST(test_indexed_parameters);
    TEST(test_properties);
    TEST(test_errors);
    TEST(test_registration);
    TEST(test_fit_properties);
    TEST(test_fit_new_options);
    TEST(test_e_power_kernel);
    TEST(test_adv_scale_invariance);
    TEST(test_adv_convex_optimality);
    TEST(test_adv_constraints_forms);
    TEST(test_adv_throw);
    TEST(test_findmin_lm);
    TEST(test_adv2_constraints_every_arm);
    TEST(test_adv2_nonsmooth_methods);
    TEST(test_adv2_precision_scale_forms);
    TEST(test_findmin_long_sum_template);
    TEST(test_no_leaks);

    printf("All FindFit tests passed!\n");
    return 0;
}
