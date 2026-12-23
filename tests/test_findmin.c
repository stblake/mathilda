/* Unit tests for FindMinimum / FindMaximum (src/findmin.c).
 *
 * Coverage:
 *   - 1D Brent (default), bracket form, two-start.
 *   - Multivariate QuasiNewton/BFGS (default for n>=2).
 *   - Method dispatch (Brent, QuasiNewton, ConjugateGradient, Newton).
 *   - User-supplied Gradient option.
 *   - Box constraints (4-elt var spec, and parsed `a <= x && x <= b`).
 *   - Penalty path for a general inequality from a feasible start.
 *   - FindMaximum wrapper.
 *   - Monitors (EvaluationMonitor / StepMonitor).
 *   - MaxIterations exits and still returns a result.
 *   - HoldAll locality: the search variable does not leak.
 *   - Symbolic constants (Pi) collapse via numericalize.
 *   - Stress: Rosenbrock from (0,0) and (-1,1).
 *   - Diagnostics: argt, ivar, badmeth, badopt, nimpl.
 *   - Memory hygiene smoke test (loop of calls).
 *
 * Run binary directly: ./findmin_tests  (per MEMORY.md note). */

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

static void mute_stderr_once(void) {
    static int done = 0;
    if (!done) {
        test_mute_messages();
        done = 1;
    }
}

/* Parse, evaluate, FullForm-compare. */
static void check_eq(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    if (strcmp(got, expected) != 0) {
        fprintf(stdout, "FAIL: %s\n  expected: %s\n  got:      %s\n",
                input, expected, got);
        ASSERT_STR_EQ(got, expected);
    }
    free(got);
    expr_free(e);
    expr_free(res);
}

static void check_true(const char* input) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    if (strcmp(got, "True") != 0) {
        fprintf(stdout, "FAIL: %s\n  expected: True\n  got:      %s\n",
                input, got);
        ASSERT_STR_EQ(got, "True");
    }
    free(got);
    expr_free(e);
    expr_free(res);
}

/* ------------------------------------------------------------------ */
/* 16. Second optimiser audit (2026-12-23)                             */
/* ------------------------------------------------------------------ */

/* #10: the quasi-Newton is scale-invariant (strong-Wolfe search that expands,
 * H0 = (s.y / y.y) I).  At data scale 1e3 it stopped at a -> 1499 with
 * cvmit, at 1e5 at a -> 100499.  Truth: a = 2 s, b = 0.3 exactly (the data
 * are noise-free). */
static void test_qn_scale_invariant(void) {
    check_true("With[{xs = Range[0., 8.]}, AllTrue[{1., 1.*^3, 1.*^5}, "
               "Function[s, With[{r = Quiet[FindMinimum[Total[(a Exp[b xs] - s 2. Exp[0.3 xs])^2], "
               "{{a, s}, {b, 0.2}}, Method -> \"QuasiNewton\"]]}, "
               "Abs[(a /. Last[r])/(2 s) - 1] < 1.*^-10 && Abs[(b /. Last[r]) - 0.3] < 1.*^-10]]]]");
    /* Automatic on a sum of squares is Levenberg-Marquardt, as in the
     * reference: at 1e8 (Hessian condition ~1e18) the quasi-Newton cannot
     * converge -- the reference's own QuasiNewton stops with lstol, and so
     * does ours, no longer silently -- while Automatic does. */
    check_true("With[{xs = Range[0., 8.]}, With[{r = Check[FindMinimum[Total[(a Exp[b xs] - "
               "1.*^8 2. Exp[0.3 xs])^2], {{a, 1.*^8}, {b, 0.2}}], $Failed]}, "
               "Abs[(a /. Last[r])/2.*^8 - 1] < 1.*^-12 && Abs[(b /. Last[r]) - 0.3] < 1.*^-12]]");
    check_eq("With[{xs = Range[0., 8.]}, Check[FindMinimum[Total[(a Exp[b xs] - "
             "1.*^8 2. Exp[0.3 xs])^2], {{a, 1.*^8}, {b, 0.2}}, Method -> \"QuasiNewton\"]; "
             "\"silent\", \"warned\"]]", "\"warned\"");
    /* Rosenbrock and Beale: the gradient polish after LM gives every digit */
    check_eq("FindMinimum[100 (y - x^2)^2 + (1 - x)^2, {{x, -1.2}, {y, 1}}]",
             "List[0.0, List[Rule[x, 1.0], Rule[y, 1.0]]]");
}

/* #12: correct answers carry no message (Check took the failure branch). */
static void test_no_spurious_messages(void) {
    check_true("Check[FindMinimum[(x - 1.*^6)^2 + (y - 1)^2, {{x, 0}, {y, 0}}], $Failed] === "
               "{0., {x -> 1.*^6, y -> 1.}}");
    check_true("Check[FindMinimum[(x - 1.*^6)^2 + (1.*^6 y - 1)^2, {{x, 0}, {y, 0}}], $Failed] === "
               "{0., {x -> 1.*^6, y -> 1.*^-6}}");
    check_true("Check[FindMinimum[1.*^20 ((x - 3)^2 + (y - 4)^2), {{x, 0}, {y, 0}}], $Failed] === "
               "{0., {x -> 3., y -> 4.}}");
    /* the same through the quasi-Newton itself (Automatic is LM here) */
    check_true("Check[FindMinimum[(x - 1.*^6)^2 + (1.*^6 y - 1)^2, {{x, 0}, {y, 0}}, "
               "Method -> \"QuasiNewton\"], $Failed] === {0., {x -> 1.*^6, y -> 1.*^-6}}");
    check_true("Check[FindMinimum[1.*^20 ((x - 3)^2 + (y - 4)^2), {{x, 0}, {y, 0}}, "
               "Method -> \"QuasiNewton\"], $Failed] === {0., {x -> 3., y -> 4.}}");
    check_true("Check[Abs[(x /. Last[FindMinimum[(x - 1.*^6)^2 + Exp[y] + Exp[-y], {{x, 0}, "
               "{y, 1}}, Method -> \"QuasiNewton\"]]) - 1.*^6] < 1.*^-6, False]");
    /* far minima reached in a few iterations (the step was capped at 1) */
    check_eq("FindMinimum[Log[1 + (x - 1.*^4)^2] + y^2, {{x, 0}, {y, 1}}, Method -> \"QuasiNewton\"]",
             "List[0.0, List[Rule[x, 10000.0], Rule[y, 0.0]]]");
}

/* #8: the two-start / principal-axis form converges to the last digits
 * (a value test |phi| < 1e-8 stopped each line search at y = -0.99997899). */
static void test_two_start_full_accuracy(void) {
    check_true("With[{r = FindMinimum[(x - 3)^2 + (y + 1)^2, {{x, 0, 1}, {y, 0, 1}}]}, "
               "Abs[(x /. Last[r]) - 3] < 1.*^-12 && Abs[(y /. Last[r]) + 1] < 1.*^-12]");
    check_true("With[{r = FindMinimum[100 (y - x^2)^2 + (1 - x)^2, {{x, -1.2, -1.1}, {y, 1, 1.1}}, "
               "Method -> \"PrincipalAxis\"]}, Abs[(x /. Last[r]) - 1] < 1.*^-6 && "
               "Abs[(y /. Last[r]) - 1] < 1.*^-6]");
}

/* #18: forms the reference evaluates. */
static void test_reference_forms_2(void) {
    /* Xor: the better branch, a <= 2.5 && b > 0.35 (oracle: a = 2, b = 0.35) */
    check_true("With[{r = FindMinimum[{(a - 2)^2 + (b - 0.3)^2, Xor[a > 2.5, b > 0.35]}, {a, b}]}, "
               "Abs[First[r] - 0.0025] < 1.*^-8 && Abs[(a /. Last[r]) - 2] < 1.*^-6 && "
               "Abs[(b /. Last[r]) - 0.35] < 1.*^-6]");
    check_true("With[{r = FindMinimum[{(a - 2)^2 + (b - 0.3)^2, a > 2.5 || b > 0.35}, {a, b}]}, "
               "Abs[First[r] - 0.0025] < 1.*^-8]");
    check_true("With[{r = FindMinimum[{(c[1] - 2)^2 + (c[2] - 0.3)^2, Xor[c[1] > 2.5, c[2] > 0.35]}, "
               "{c[1], c[2]}]}, Abs[(c[2] /. Last[r]) - 0.35] < 1.*^-6]");
    /* Method sub-options: honoured (oracle (x - 1)^2 + (y + 2)^2 at (1, -2)) */
    check_true("With[{r = FindMinimum[(x - 1)^2 + 3 (y + 2)^2, {{x, 0}, {y, 0}}, "
               "Method -> {\"QuasiNewton\", \"StepMemory\" -> 3}]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-7 && Abs[(y /. Last[r]) + 2] < 1.*^-7]");
    check_true("With[{r = FindMinimum[(x - 1)^4 + (y + 2)^2, {{x, 0}, {y, 0}}, "
               "Method -> {\"Newton\", \"Hessian\" -> {{12 (x - 1)^2, 0}, {0, 2}}}]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-3 && Abs[(y /. Last[r]) + 2] < 1.*^-8]");
    check_true("With[{r = FindMinimum[(x - 1)^4 + (y + 2)^2, {{x, 0}, {y, 0}}, "
               "Method -> {\"Newton\", \"StepControl\" -> \"TrustRegion\"}]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-3 && Abs[(y /. Last[r]) + 2] < 1.*^-8]");
    /* an unknown sub-option or an incompatible StepControl: a message and
     * the call unevaluated, as in the reference */
    check_eq("Check[FindMinimum[x^2, {x, 1}, Method -> {\"QuasiNewton\", \"Bogus\" -> 3}], "
             "\"m\", FindMinimum::moptx]", "\"m\"");
    check_eq("Head[Quiet[FindMinimum[x^2 + y^2, {{x, 1}, {y, 1}}, "
             "Method -> {\"ConjugateGradient\", \"StepControl\" -> \"TrustRegion\"}]]]", "FindMinimum");
    /* InteriorPoint runs SQP; {f} is the objective with no constraints */
    check_true("Abs[(x /. Last[FindMinimum[(x^2 - 2)^2, {x, 1}, Method -> \"InteriorPoint\"]]) "
               "- Sqrt[2.]] < 1.*^-8");
    check_true("With[{r = FindMinimum[{(x - 1)^2 + y^2, x + y >= 3}, {x, y}, Method -> \"InteriorPoint\"]}, "
               "Abs[(x /. Last[r]) - 2] < 1.*^-6 && Abs[(y /. Last[r]) - 1] < 1.*^-6]");
    check_eq("FindMinimum[{(x - 1)^2}, {x, 0}]", "List[0.0, List[Rule[x, 1.0]]]");
    check_eq("FindMaximum[{-(x - 1)^2}, {x, 0}]", "List[0.0, List[Rule[x, 1.0]]]");
    /* #19: the reference's tags */
    check_eq("Check[FindMinimum[x^2, {x, 1}, Method -> \"Bogus\"], \"m\", FindMinimum::bdmtd]", "\"m\"");
    check_eq("Check[FindMinimum[x^2, {x, 1}, 3], \"m\", FindMinimum::ivar]", "\"m\"");
    assert_eval_leak_free("FindMinimum[{(a - 2)^2 + (b - 0.3)^2, Xor[a > 2.5, b > 0.35]}, {a, b}]");
    assert_eval_leak_free("FindMinimum[(x - 1)^4 + (y + 2)^2, {{x, 0}, {y, 0}}, "
                          "Method -> {\"Newton\", \"Hessian\" -> {{12 (x - 1)^2, 0}, {0, 2}}}]");
    assert_eval_leak_free("FindMinimum[100 (y - x^2)^2 + (1 - x)^2, {{x, -1.2}, {y, 1}}]");
    assert_eval_leak_free("Quiet[FindMinimum[x^2, {x, 1}, Method -> {\"QuasiNewton\", \"Bogus\" -> 3}]]");
}

/* #7: an opaque objective at a WorkingPrecision is evaluated there (25
 * digits); Newton keeps its documented fall-back to the MPFR quasi-Newton
 * and the answer has every digit (oracle Sqrt[2] to 30). */
static void test_working_precision_opaque(void) {
    check_true("Module[{f, r}, f[a_?NumericQ, b_?NumericQ] := (a - 1/3)^2 + (b - 1/7)^2; "
               "r = FindMinimum[f[a, b], {{a, 0}, {b, 1}}, WorkingPrecision -> 25]; "
               "Precision[r] == 25 && Abs[(a /. Last[r]) - 1/3] < 10^-20 && Abs[(b /. Last[r]) - 1/7] < 10^-20]");
    check_true("With[{r = Quiet[FindMinimum[(x^2 - 2)^2, {x, 1}, WorkingPrecision -> 30, "
               "Method -> \"Newton\"]]}, Abs[(x /. Last[r]) - Sqrt[2]] < 10^-28]");
}

/* ------------------------------------------------------------------ */
/* 1. Golden 1D paths                                                  */
/* ------------------------------------------------------------------ */

static void test_min_parabola(void) {
    /* x^2 → minimum at 0. */
    check_true("Abs[(x /. Last[FindMinimum[x^2, {x, 1}]])] < 1.*^-6");
    check_true("Abs[First[FindMinimum[x^2, {x, 1}]]] < 1.*^-6");
}

/* Newton, ConjugateGradient and PrincipalAxis at a WorkingPrecision run the
 * named method in MPFR (fm_run_newton_mpfr / fm_run_cg_mpfr /
 * fm_run_powell_mpfr) -- no FindMinimum::nimpl, no fallback to the
 * quasi-Newton method, no cvmit/lstol -- and resolve the minimiser to the
 * working precision.  Oracles: the exact minimisers (1, Sqrt[2], Log[2], the
 * box minimum (1, Log[2]) of (x-2)^2 + Exp[y] - 3y + x y on x <= 1) and, for
 * the five-variable problem, a 60-digit mpmath Newton solve of grad f = 0. */
static const char* WP_METHODS[] = { "Newton", "ConjugateGradient", "PrincipalAxis" };
static const char* WP_PROBLEMS[][3] = {
    { "(1-x)^2 + 100 (y-x^2)^2", "{{x, -6/5}, {y, 1}}", "{x -> 1, y -> 1}" },
    { "(x^2-2)^2", "{{x, 1}}", "{x -> Sqrt[2]}" },
    { "Exp[x] - 2 x", "{{x, 0}}", "{x -> Log[2]}" },
    { "{(x-2)^2 + Exp[y] - 3 y + x y, x <= 1}", "{{x, 0}, {y, 0}}", "{x -> 1, y -> Log[2]}" },
    { "Exp[a] - 2 a + (b-a)^2 + (c-b/2)^2 (1+c^2) + (d-1)^4 + (d-1)^2 + (e+c)^2 + Exp[e] - e",
      "{{a, 0}, {b, 0}, {c, 0}, {d, 0}, {e, 0}}",
      "{a -> 0.65446608813997280204457887633702015971935358837886157`60, "
      "b -> 0.6165235557887891216382502741678455132915357775855365`60, "
      "c -> 0.23639286213615629283354780115411146690953062381532562`60, d -> 1, "
      "e -> -0.1617287999104707540380862092116071768643194829306924`60}" },
};
static void test_working_precision_named_methods(void) {
    char buf[2048];
    for (size_t m = 0; m < sizeof WP_METHODS / sizeof WP_METHODS[0]; m++)
        for (int wp = 30; wp <= 50; wp += 20)
            for (size_t k = 0; k < sizeof WP_PROBLEMS / sizeof WP_PROBLEMS[0]; k++) {
                /* every variable to wp - 2 digits, the result at wp, no message */
                snprintf(buf, sizeof buf,
                         "With[{r = Check[FindMinimum[%s, %s, Method -> \"%s\", "
                         "WorkingPrecision -> %d], $Failed], ex = %s}, r =!= $Failed && "
                         "Precision[r[[2, 1, 2]]] == %d && "
                         "Max[Table[Abs[SetPrecision[v /. r[[2]], 80] - N[v /. ex, 80]], "
                         "{v, ex[[All, 1]]}]] < 10^-%d]",
                         WP_PROBLEMS[k][0], WP_PROBLEMS[k][1], WP_METHODS[m], wp,
                         WP_PROBLEMS[k][2], wp, wp - 2);
                check_true(buf);
            }
    /* FindMaximum, each method */
    for (size_t m = 0; m < sizeof WP_METHODS / sizeof WP_METHODS[0]; m++) {
        snprintf(buf, sizeof buf,
                 "With[{r = Check[FindMaximum[2 x - Exp[x] - (y - x)^2, {{x, 0}, {y, 0}}, "
                 "Method -> \"%s\", WorkingPrecision -> 40], $Failed]}, r =!= $Failed && "
                 "Abs[(x /. r[[2]]) - Log[2]] < 10^-38 && Abs[(y /. r[[2]]) - Log[2]] < 10^-38 && "
                 "Abs[r[[1]] - (2 Log[2] - 2)] < 10^-38]", WP_METHODS[m]);
        check_true(buf);
    }
    /* the derivative-free two-start forms: Method -> "PrincipalAxis", and
     * Automatic when every variable has two starts (the principal-axis method,
     * as at machine precision); one variable is Brent's line search */
    check_true("With[{r = Check[FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, -6/5, -1}, {y, 1, 11/10}}, "
               "Method -> \"PrincipalAxis\", WorkingPrecision -> 30], $Failed]}, r =!= $Failed && "
               "Abs[(x /. r[[2]]) - 1] < 10^-28 && Abs[(y /. r[[2]]) - 1] < 10^-28]");
    check_true("With[{r = Check[FindMinimum[(x - 1/3)^2 + Cosh[y - x], {{x, 0, 1}, {y, 0, 1}}, "
               "WorkingPrecision -> 50], $Failed]}, r =!= $Failed && "
               "Abs[(x /. r[[2]]) - 1/3] < 10^-48 && Abs[(y /. r[[2]]) - 1/3] < 10^-48]");
    check_true("With[{r = Check[FindMinimum[Exp[x] - 2 x, {x, 0, 1}, Method -> \"PrincipalAxis\", "
               "WorkingPrecision -> 50], $Failed]}, r =!= $Failed && "
               "Abs[(x /. r[[2]]) - Log[2]] < 10^-48]");
    /* Newton with a user Hessian, and from a start where the Hessian is not
     * positive definite (the Levenberg shift) */
    check_true("With[{r = Check[FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, -6/5}, {y, 1}}, "
               "Method -> {\"Newton\", \"Hessian\" -> {{1200 x^2 - 400 y + 2, -400 x}, {-400 x, 200}}}, "
               "WorkingPrecision -> 40], $Failed]}, r =!= $Failed && "
               "Abs[(x /. r[[2]]) - 1] < 10^-38 && Abs[(y /. r[[2]]) - 1] < 10^-38]");
    check_true("With[{r = Check[FindMinimum[x^4 - 3 x^2 + y^2 + x, {{x, 1/10}, {y, 1}}, "
               "Method -> \"Newton\", WorkingPrecision -> 40], $Failed], "
               "x0 = x /. FindRoot[4 x^3 - 6 x + 1, {x, -13/10}, WorkingPrecision -> 60]}, "
               "r =!= $Failed && Abs[(x /. r[[2]]) - x0] < 10^-38 && Abs[y /. r[[2]]] < 10^-38]");
    /* an opaque objective: difference gradient and Hessian */
    check_true("f$wp[a_?NumericQ, b_?NumericQ] := (a - 1)^2 + Exp[b] - 2 b + a b/10; "
               "s$wp = {a, b} /. FindRoot[{2 (a - 1) + b/10, Exp[b] - 2 + a/10}, {{a, 1}, {b, 6/10}}, "
               "WorkingPrecision -> 50]; "
               "And @@ Table[With[{r = Check[FindMinimum[f$wp[a, b], {{a, 0}, {b, 1}}, Method -> m, "
               "WorkingPrecision -> 25], $Failed]}, r =!= $Failed && "
               "Max[Abs[({a, b} /. r[[2]]) - s$wp]] < 10^-23], "
               "{m, {\"Newton\", \"ConjugateGradient\", \"PrincipalAxis\"}}]");
    /* MaxIterations: the named method stops there and says so */
    for (size_t m = 0; m < sizeof WP_METHODS / sizeof WP_METHODS[0]; m++) {
        snprintf(buf, sizeof buf,
                 "Check[FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, -6/5}, {y, 1}}, "
                 "Method -> \"%s\", WorkingPrecision -> 30, MaxIterations -> 3]; \"none\", "
                 "\"cvmit\", FindMinimum::cvmit]", WP_METHODS[m]);
        check_eq(buf, "\"cvmit\"");
    }
    for (size_t m = 0; m < sizeof WP_METHODS / sizeof WP_METHODS[0]; m++) {
        snprintf(buf, sizeof buf,
                 "FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, -6/5}, {y, 1}}, Method -> \"%s\", "
                 "WorkingPrecision -> 30]", WP_METHODS[m]);
        assert_eval_leak_free(buf);
        snprintf(buf, sizeof buf,
                 "FindMinimum[{(x-2)^2 + Exp[y] - 3 y + x y, x <= 1}, {{x, 0}, {y, 0}}, "
                 "Method -> \"%s\", WorkingPrecision -> 50]", WP_METHODS[m]);
        assert_eval_leak_free(buf);
        snprintf(buf, sizeof buf,
                 "Catch[FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, -6/5}, {y, 1}}, Method -> \"%s\", "
                 "WorkingPrecision -> 30, EvaluationMonitor :> If[x > 0, Throw[1]]]]", WP_METHODS[m]);
        assert_eval_leak_free(buf);
    }
    assert_eval_leak_free("FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, -6/5, -1}, {y, 1, 11/10}}, "
                          "WorkingPrecision -> 30]");
    assert_eval_leak_free("FindMinimum[Exp[x] - 2 x, {x, 0, 1}, Method -> \"PrincipalAxis\", "
                          "WorkingPrecision -> 30]");
    assert_eval_leak_free("FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, -6/5}, {y, 1}}, "
                          "Method -> {\"Newton\", \"Hessian\" -> {{1200 x^2 - 400 y + 2, -400 x}, "
                          "{-400 x, 200}}}, WorkingPrecision -> 30]");
}

static void test_min_shifted_parabola(void) {
    /* (x-3)^2 + 1 → minimum at x=3, value=1. */
    check_true("Abs[(x /. Last[FindMinimum[(x-3)^2 + 1, {x, 0}]]) - 3.0] < 1.*^-5");
    check_true("Abs[First[FindMinimum[(x-3)^2 + 1, {x, 0}]] - 1.0] < 1.*^-5");
}

static void test_min_x_cos_x_near_3(void) {
    /* x Cos[x] near x=2 finds local min at ≈ 3.4256, value ≈ -3.2884. */
    check_true("Abs[(x /. Last[FindMinimum[x Cos[x], {x, 2}]]) - 3.4256184593] < 1.*^-4");
    check_true("Abs[First[FindMinimum[x Cos[x], {x, 2}]] - (-3.2883712792)] < 1.*^-4");
}

static void test_min_x_cos_x_near_9(void) {
    /* x Cos[x] near x=7 → different local min at ≈ 9.5293. */
    check_true("Abs[(x /. Last[FindMinimum[x Cos[x], {x, 7}]]) - 9.5293446429] < 1.*^-4");
}

static void test_min_returns_pair(void) {
    /* Result must be {value, {var -> val}}. */
    check_eq("Head[FindMinimum[x^2, {x, 1}]]", "List");
    check_eq("Length[FindMinimum[x^2, {x, 1}]]", "2");
    check_eq("Head[Last[FindMinimum[x^2, {x, 1}]]]", "List");
    check_eq("Head[First[Last[FindMinimum[x^2, {x, 1}]]]]", "Rule");
}

/* ------------------------------------------------------------------ */
/* 2. Bracket / two-start forms                                        */
/* ------------------------------------------------------------------ */

static void test_min_bracket_4arg(void) {
    /* {x, xstart, xmin, xmax} routes through bracket Brent. */
    check_true("Abs[(x /. Last[FindMinimum[x Cos[x], {x, 7, 1, 15}]]) - 9.5293446429] < 1.*^-4");
}

static void test_min_two_start(void) {
    /* {x, x0, x1} → derivative-free Brent. */
    check_true("Abs[(x /. Last[FindMinimum[x Cos[x], {x, 8, 11}]]) - 9.5293446429] < 1.*^-4");
}

/* ------------------------------------------------------------------ */
/* 3. Multivariate (default QuasiNewton/BFGS)                          */
/* ------------------------------------------------------------------ */

static void test_min_2d_simple(void) {
    /* (x-1)^2 + (y-2)^2 → min at (1, 2), f=0. */
    check_true("With[{r = Last[FindMinimum[(x-1)^2 + (y-2)^2, {{x,0},{y,0}}]]}, "
               "Abs[(x /. r) - 1.0] + Abs[(y /. r) - 2.0] < 1.*^-4]");
}

static void test_min_2d_sin_sin(void) {
    /* Sin[x] Sin[2 y] from (2, 2) → min f=-1 at (π/2, 3π/4). */
    check_true("With[{r = Last[FindMinimum[Sin[x] Sin[2 y], {{x, 2}, {y, 2}}]]}, "
               "Abs[(x /. r) - 1.5707963268] + Abs[(y /. r) - 2.3561944902] < 1.*^-4]");
    check_true("Abs[First[FindMinimum[Sin[x] Sin[2 y], {{x, 2}, {y, 2}}]] - (-1.0)] < 1.*^-5");
}

static void test_min_3d(void) {
    /* x^2 + y^2 + z^2 starting at (1,2,3) → (0,0,0). */
    check_true("With[{r = Last[FindMinimum[x^2 + y^2 + z^2, "
               "{{x, 1}, {y, 2}, {z, 3}}]]}, "
               "Abs[(x /. r)] + Abs[(y /. r)] + Abs[(z /. r)] < 1.*^-4]");
}

static void test_min_auto_start_multivar(void) {
    /* {x, y} auto-start at 1 (MMA-compatible default). x^2 + y^2 has
     * unique minimum at the origin regardless of start; verify the
     * solver lands there. */
    check_true("First[FindMinimum[x^2 + y^2, {x, y}]] < 1.*^-6");
}

static void test_min_auto_start_avoids_origin_saddle(void) {
    /* Sin[x] Sin[2 y] has a saddle at the origin where ∇f = 0, so the
     * old auto-start of {0, 0} declared trivial convergence at f = 0.
     * The MMA-compatible default of {1, 1} keeps the gradient non-zero
     * and lets the solver descend to a local minimum with f = -1. */
    check_true("Abs[First[FindMinimum[Sin[x] Sin[2 y], {x, y}]] - (-1.0)] < 1.*^-4");
    check_true("Abs[First[FindMinimum[Cos[x^2 - 3 y] + Sin[x^2 + y^2], "
               "{x, y}, Method -> \"Newton\"]] - (-2.0)] < 1.*^-4");
}

static void test_penalty_schedule_active_constraint(void) {
    /* Linear program: min x + y s.t. 3x + 2y >= 7, x >= 0, y >= 0.
     * Optimum at the corner (7/3, 0) with f = 7/3 ≈ 2.3333.
     *
     * The previous penalty driver bailed out of the μ-schedule on the
     * first feasible iterate, which for this problem could be ~2.45.
     * Continuing the ramp until the iterate stabilises drives the
     * solution onto the active boundary. */
    check_true("With[{r = FindMinimum[{x + y, "
               "3 x + 2 y >= 7 && x >= 0 && y >= 0}, {x, y}]}, "
               "Abs[First[r] - 7/3] < 1.*^-3]");
}

/* ------------------------------------------------------------------ */
/* 4. Method dispatch                                                  */
/* ------------------------------------------------------------------ */

static void test_method_brent_explicit(void) {
    check_true("Abs[(x /. Last[FindMinimum[(x-3)^2, {x, 0, -5, 5}, Method -> \"Brent\"]]) - 3.0] < 1.*^-5");
}

static void test_method_quasinewton(void) {
    check_true("With[{r = Last[FindMinimum[(x-1)^2 + (y-2)^2, "
               "{{x, 0}, {y, 0}}, Method -> \"QuasiNewton\"]]}, "
               "Abs[(x /. r) - 1.0] + Abs[(y /. r) - 2.0] < 1.*^-4]");
}

static void test_method_conjugate_gradient(void) {
    check_true("With[{r = Last[FindMinimum[(x-1)^2 + (y-2)^2, "
               "{{x, 5}, {y, 5}}, Method -> \"ConjugateGradient\"]]}, "
               "Abs[(x /. r) - 1.0] + Abs[(y /. r) - 2.0] < 1.*^-4]");
}

static void test_method_newton(void) {
    check_true("With[{r = Last[FindMinimum[Sin[x] Sin[2 y], "
               "{{x, 2}, {y, 2}}, Method -> \"Newton\"]]}, "
               "Abs[(x /. r) - 1.5707963268] + Abs[(y /. r) - 2.3561944902] < 1.*^-3]");
}

/* ------------------------------------------------------------------ */
/* 5. User-supplied Gradient                                           */
/* ------------------------------------------------------------------ */

static void test_user_gradient(void) {
    /* Gradient -> {dfdx, dfdy} for Sin[x] Sin[2 y]. */
    check_true("With[{r = Last[FindMinimum[Sin[x] Sin[2 y], "
               "{{x, 2}, {y, 2}}, "
               "Gradient -> {Cos[x] Sin[2 y], 2 Cos[2 y] Sin[x]}]]}, "
               "Abs[(x /. r) - 1.5707963268] + Abs[(y /. r) - 2.3561944902] < 1.*^-4]");
}

/* ------------------------------------------------------------------ */
/* 6. Constraints                                                      */
/* ------------------------------------------------------------------ */

static void test_box_4arg_spec(void) {
    /* Bracket spec {x, 7, 1, 15} restricts x ∈ [1,15]. */
    check_true("Abs[(x /. Last[FindMinimum[x Cos[x], {x, 7, 1, 15}]]) - 9.5293446429] < 1.*^-4");
}

static void test_box_from_and(void) {
    /* 1 <= x && x <= 15 → box constraint. */
    check_true("Abs[(x /. Last[FindMinimum[{x Cos[x], 1 <= x && x <= 15}, "
               "{x, 7}]]) - 9.5293446429] < 1.*^-4");
}

static void test_box_from_chained_le(void) {
    /* `1 <= x <= 15` parses as LessEqual[1, x, 15], which
     * fm_collect_constraints reads as the Inequality it abbreviates and walks
     * the triples, registering each as a box bound — Brent and the n-D
     * methods both see the same boxes. */
    check_true("Abs[(x /. Last[FindMinimum[{x Cos[x], 1 <= x <= 15}, "
               "{x, 7}]]) - 9.5293446429] < 1.*^-4");
    check_true("Abs[(x /. Last[FindMaximum[{x Cos[x], 1 <= x <= 15}, "
               "{x, 7}]]) - 6.4372981791] < 1.*^-4");
}

static void test_box_from_chained_strict(void) {
    /* Strict chain `-3 < x < 3` and one-sided forms must also decompose. */
    check_true("Abs[(x /. Last[FindMinimum[{Sin[x], -3 < x < 3}, "
               "{x, 1}, Method -> \"Brent\"]]) + 1.5707963268] < 1.*^-4");
    check_true("Abs[(x /. Last[FindMinimum[{x^2, 2 <= x}, {x, 5}]]) - 2.0] < 1.*^-4");
    check_true("Abs[(x /. Last[FindMinimum[{x^2, x <= -3}, {x, -5}]]) + 3.0] < 1.*^-4");
}

static void test_penalty_inequality_feasible_start(void) {
    /* Sin[x] Sin[2 y] subject to disk x^2+y^2 <= 3, start (0.5, 1.5)
     * is feasible. Result should be in the disk and f < 0. */
    /* The quadratic-penalty path keeps the iterate near (not strictly
     * inside) the constraint set; we accept a small relaxation. */
    check_true("First[FindMinimum[{Sin[x] Sin[2 y], x^2 + y^2 <= 3}, "
               "{{x, 0.5}, {y, 1.5}}]] < 0");
}

static void test_penalty_linear_inequality(void) {
    /* min (x-3)^2 + (y-4)^2 s.t. x + y <= 1.
     * Analytical KKT: x=0, y=1, f=18. Start from infeasible (0, 0). */
    check_true("Abs[First[FindMinimum[{(x-3)^2 + (y-4)^2, x + y <= 1}, "
               "{{x, 0}, {y, 0}}]] - 18.0] < 1.*^-3");
    check_true("Abs[(y /. Last[FindMinimum[{(x-3)^2 + (y-4)^2, x + y <= 1}, "
               "{{x, 0}, {y, 0}}]]) - 1.0] < 1.*^-3");
}

static void test_penalty_quadratic_inequality(void) {
    /* min x^2 + y^2 s.t. x^2 + y^2 >= 1. Boundary, f = 1.
     * Symmetric start: BFGS picks (1/sqrt(2), 1/sqrt(2)). */
    check_true("Abs[First[FindMinimum[{x^2 + y^2, x^2 + y^2 >= 1}, "
               "{{x, 2.0}, {y, 2.0}}]] - 1.0] < 1.*^-3");
}

static void test_penalty_equality_constraint(void) {
    /* min x^2 + y^2 + z^2 s.t. x + y + z == 3 → (1, 1, 1), f = 3. */
    check_true("Abs[First[FindMinimum[{x^2 + y^2 + z^2, x + y + z == 3}, "
               "{{x, 0}, {y, 0}, {z, 0}}]] - 3.0] < 1.*^-3");
    check_true("Abs[(x /. Last[FindMinimum[{x^2 + y^2 + z^2, x + y + z == 3}, "
               "{{x, 0}, {y, 0}, {z, 0}}]]) - 1.0] < 1.*^-3");
}

static void test_penalty_projection_to_disk(void) {
    /* Closest point in the closed unit disk to (1, 2). Analytical:
     * project onto unit circle → (1, 2) / sqrt(5). f = (sqrt(5) - 1)^2. */
    check_true("Abs[First[FindMinimum[{(x-1)^2 + (y-2)^2, x^2 + y^2 <= 1}, "
               "{{x, 0.5}, {y, 0.5}}]] - (Sqrt[5] - 1)^2] < 1.*^-3");
}

static void test_penalty_constrained_max_xy(void) {
    /* Equivalent of max x*y s.t. x + y <= 4, x >= 0, y >= 0.
     * KKT: x = y = 2, x*y = 4. We minimise -x*y, so first[result] = -4. */
    check_true("Abs[First[FindMinimum[{-(x*y), "
               "x + y <= 4 && x >= 0 && y >= 0}, "
               "{{x, 0.1}, {y, 0.1}}]] + 4.0] < 1.*^-3");
}

/* ------------------------------------------------------------------ */
/* 7. FindMaximum                                                      */
/* ------------------------------------------------------------------ */

static void test_max_cos(void) {
    /* Cos[x] near 0 → max f=1 at x=0. */
    check_true("Abs[First[FindMaximum[Cos[x], {x, 0}]] - 1.0] < 1.*^-5");
    check_true("Abs[(x /. Last[FindMaximum[Cos[x], {x, 0}]])] < 1.*^-4");
}

static void test_max_inverted_parabola(void) {
    /* -(x-2)^2 + 7 → max f=7 at x=2. */
    check_true("Abs[First[FindMaximum[-(x-2)^2 + 7, {x, 0}]] - 7.0] < 1.*^-5");
    check_true("Abs[(x /. Last[FindMaximum[-(x-2)^2 + 7, {x, 0}]]) - 2.0] < 1.*^-4");
}

static void test_max_with_box(void) {
    /* FindMaximum[x Cos[x], {x, 7, 1, 15}] → finds local max in box. */
    check_true("First[FindMaximum[x Cos[x], {x, 7, 1, 15}]] > 0"); /* some positive local max */
}

/* ------------------------------------------------------------------ */
/* 8. Monitors                                                          */
/* ------------------------------------------------------------------ */

static void test_evaluation_monitor_fires(void) {
    Expr* setup = parse_expression("fmEvals = 0");
    Expr* t = evaluate(setup); expr_free(setup); expr_free(t);
    Expr* call = parse_expression(
        "FindMinimum[(x-3)^2, {x, 0}, "
        "EvaluationMonitor :> (fmEvals = fmEvals + 1)]");
    Expr* tr = evaluate(call); expr_free(call); expr_free(tr);
    check_true("fmEvals > 0");
}

static void test_step_monitor_fires(void) {
    Expr* setup = parse_expression("fmSteps = 0");
    Expr* t = evaluate(setup); expr_free(setup); expr_free(t);
    Expr* call = parse_expression(
        "FindMinimum[(x-3)^2, {x, 0}, "
        "StepMonitor :> (fmSteps = fmSteps + 1)]");
    Expr* tr = evaluate(call); expr_free(call); expr_free(tr);
    check_true("fmSteps > 0");
}

/* ------------------------------------------------------------------ */
/* 9. Options behaviour                                                */
/* ------------------------------------------------------------------ */

static void test_max_iterations_returns_iterate(void) {
    /* Tight iteration cap still returns a list result. */
    mute_stderr_once();
    check_eq("Head[FindMinimum[(1-x)^2 + 100 (y-x^2)^2, "
             "{{x, 0}, {y, 0}}, MaxIterations -> 3]]",
             "List");
}

static void test_working_precision_accepted(void) {
    /* WorkingPrecision -> 30 must be accepted (the iteration runs in MPFR
     * at the requested precision; see test_working_precision_brent_mpfr
     * and test_working_precision_bfgs_mpfr below for the digit-level checks). */
    check_eq("Head[FindMinimum[(x-Pi)^2, {x, 0}, WorkingPrecision -> 30]]", "List");
}

static void test_working_precision_brent_mpfr(void) {
    /* 1D Brent at WP=50: the minimum of (x-Pi)^2 is x=Pi, so the result
     * must be Pi to ~50 digits — well below the machine-precision
     * 16-digit horizon, proving the iteration ran in MPFR. */
    check_true("Abs[(x /. Last[FindMinimum[(x - Pi)^2, {x, 0}, "
               "WorkingPrecision -> 50]]) - Pi] < 1.*^-30");
}

static void test_working_precision_bfgs_mpfr(void) {
    /* n-D BFGS at WP=30: solve a quadratic and require ~25-digit accuracy
     * on each component. The double-precision optimizer can't beat ~1e-15. */
    check_true("Abs[(x /. (Last[FindMinimum[(x - 3)^2 + (y - 4)^2, "
               "{{x, 0}, {y, 0}}, WorkingPrecision -> 30]][[1]])) - 3] < 1.*^-20");
    check_true("Abs[(y /. (Last[FindMinimum[(x - 3)^2 + (y - 4)^2, "
               "{{x, 0}, {y, 0}}, WorkingPrecision -> 30]][[2]])) - 4] < 1.*^-20");
}

static void test_working_precision_findmax_mpfr(void) {
    /* FindMaximum delegates to FindMinimum after negation; the MPFR head
     * must survive the negation step (regression for an early version
     * that collapsed back to EXPR_REAL on the result-list head). */
    check_true("Abs[First[FindMaximum[-(x - Pi)^2, {x, 0}, "
               "WorkingPrecision -> 50]]] < 1.*^-30");
}

static void test_symbolic_pi(void) {
    /* The bound objective uses Pi — must numericalize. */
    check_true("Abs[(x /. Last[FindMinimum[(x-Pi)^2, {x, 0}]]) - 3.141592653589793] < 1.*^-5");
}

/* ------------------------------------------------------------------ */
/* 10. HoldAll + Block locality                                        */
/* ------------------------------------------------------------------ */

static void test_holdall_locality(void) {
    /* After FindMinimum, the search variable must remain free. */
    Expr* clr = parse_expression("Clear[fmVarLocality]");
    Expr* tmp = evaluate(clr); expr_free(clr); expr_free(tmp);
    check_eq("FindMinimum[fmVarLocality^2, {fmVarLocality, 1}]; fmVarLocality",
             "fmVarLocality");
}

/* ------------------------------------------------------------------ */
/* 11. Diagnostics / error paths                                       */
/* ------------------------------------------------------------------ */

static void test_diag_argt_zero(void) {
    mute_stderr_once();
    check_eq("Head[FindMinimum[]]", "FindMinimum");
}

static void test_diag_argt_one(void) {
    mute_stderr_once();
    check_eq("Head[FindMinimum[x^2]]", "FindMinimum");
}

static void test_diag_ivar(void) {
    mute_stderr_once();
    check_eq("Head[FindMinimum[x^2, {2, 1}]]", "FindMinimum");
}

static void test_diag_badmeth(void) {
    mute_stderr_once();
    check_eq("Head[FindMinimum[x^2, {x, 1}, Method -> \"Bogus\"]]", "FindMinimum");
}

static void test_diag_badopt(void) {
    mute_stderr_once();
    check_eq("Head[FindMinimum[x^2, {x, 1}, NotAnOpt -> 5]]", "FindMinimum");
}

static void test_diag_nimpl_method(void) {
    mute_stderr_once();
    check_eq("Head[FindMinimum[x^2, {x, 1}, Method -> \"LinearProgramming\"]]",
             "FindMinimum");
}

static void test_diag_findmax_argt(void) {
    mute_stderr_once();
    check_eq("Head[FindMaximum[]]", "FindMaximum");
}

/* ------------------------------------------------------------------ */
/* 12. Stress / hard problems                                          */
/* ------------------------------------------------------------------ */

static void test_stress_rosenbrock_origin(void) {
    /* Rosenbrock (1-x)^2 + 100 (y-x^2)^2 from (0, 0) → (1, 1). */
    check_true("With[{r = Last[FindMinimum[(1-x)^2 + 100 (y-x^2)^2, "
               "{{x, 0}, {y, 0}}]]}, "
               "Abs[(x /. r) - 1.0] + Abs[(y /. r) - 1.0] < 1.*^-3]");
}

static void test_stress_rosenbrock_negative(void) {
    /* Rosenbrock from (-1, 1) — classic difficult start. */
    check_true("With[{r = Last[FindMinimum[(1-x)^2 + 100 (y-x^2)^2, "
               "{{x, -1}, {y, 1}}]]}, "
               "Abs[(x /. r) - 1.0] + Abs[(y /. r) - 1.0] < 1.*^-2]");
}

static void test_stress_beale(void) {
    /* Beale's function: (1.5-x+x y)^2+(2.25-x+x y^2)^2+(2.625-x+x y^3)^2.
     * Global minimum at (3, 0.5) with f=0. Start near solution. */
    check_true("With[{r = Last[FindMinimum["
               "(1.5 - x + x y)^2 + (2.25 - x + x y^2)^2 + (2.625 - x + x y^3)^2, "
               "{{x, 1}, {y, 1}}]]}, "
               "Abs[(x /. r) - 3.0] + Abs[(y /. r) - 0.5] < 1.*^-2]");
}

/* ------------------------------------------------------------------ */
/* 13. Memory smoke test                                               */
/* ------------------------------------------------------------------ */

static void test_no_leak_many_calls(void) {
    for (int i = 0; i < 30; i++) {
        Expr* e1 = parse_expression("FindMinimum[(x-3)^2 + 1, {x, 0}]");
        Expr* r1 = evaluate(e1); expr_free(e1); expr_free(r1);
        Expr* e2 = parse_expression("FindMinimum[Sin[x] Sin[2 y], {{x, 2}, {y, 2}}]");
        Expr* r2 = evaluate(e2); expr_free(e2); expr_free(r2);
        Expr* e3 = parse_expression("FindMaximum[Cos[x], {x, 0}]");
        Expr* r3 = evaluate(e3); expr_free(e3); expr_free(r3);
    }
    check_true("True");
}

/* ------------------------------------------------------------------ */
/* 14. Regressions (2026-09-28 optimization fixes)                     */
/* ------------------------------------------------------------------ */

static void test_two_start_searches(void) {
    /* {x, x0, x1} are two starting values, not bounds: the search leaves
     * [5, 8] and reaches the minimum at 9.5293 (it used to hand back x0 = 5,
     * the minimum of the clamped interval). */
    check_true("With[{r = FindMinimum[x Cos[x], {x, 5, 8}]}, "
               "Abs[(x /. Last[r]) - 9.5293344054] < 1.*^-4 && "
               "Abs[First[r] - (-9.4772942595)] < 1.*^-6]");
    /* The order of the two starts does not matter. */
    check_true("Abs[(x /. Last[FindMinimum[x Cos[x], {x, 8, 5}]]) - 9.5293344054] < 1.*^-4");
    /* MPFR two-start path. */
    check_true("Abs[(x /. Last[FindMinimum[x Cos[x], {x, 5, 8}, WorkingPrecision -> 30]]) "
               "- 9.5293344054] < 1.*^-8");
    /* FindMaximum shares the spec parser. */
    check_true("Abs[(x /. Last[FindMaximum[-x Cos[x], {x, 5, 8}]]) - 9.5293344054] < 1.*^-4");
}

static void test_arbprec_start_and_assigned_vars(void) {
    /* {x, N[1, 30]}: the start is a value, not a second (indexed) variable. */
    check_true("Length[Last[FindMinimum[(x - 3/2)^2 + 1, {x, N[1, 30]}]]] == 1");
    check_true("Length[Last[FindMaximum[1 - (x - 3/2)^2, {x, N[1, 30]}]]] == 1");
    check_true("Length[Last[FindMinimum[(x - 3/2)^2 + 1, {x, 1}, WorkingPrecision -> 30]]] == 1");
    check_true("Last[FindMinimum[(x - 3/2)^2 + 1, {x, N[1]}]][[1, 1]] === x");
    /* A global value on the variable must not leak into the answer rules. */
    check_true("Block[{x = 5}, FindRoot[x^2 - 2, {x, 1}]][[1, 1]] === x");
    check_true("Block[{x = 5}, FindMinimum[(x - 1)^2 + 3, {x, 0}]][[2, 1, 1]] === x");
    check_true("Block[{x = 5}, FindMaximum[3 - (x - 1)^2, {x, 0}]][[2, 1, 1]] === x");
    check_true("Block[{x = 5, y = 7}, FindRoot[{x^2 + y^2 - 2, x - y}, {{x, 1}, {y, 1}}]][[All, 1]] === {x, y}");
    /* NSolve with an assigned variable: ::ivar, stays unevaluated (not {}). */
    check_true("Block[{x = 5}, Head[NSolve[x^2 == 2, x]]] === NSolve");
    /* $IterationLimit reads back the evaluator's limit. */
    check_true("$IterationLimit === 4096");
}

static void test_start_values_evaluated(void) {
    /* HoldAll keeps the variable, but the starting value must evaluate: in a
     * Table the held spec is {x, s} with s bound by the iterator, which used
     * to be read as the two variables x and s (rules like 2 -> 1.0). */
    check_true("With[{r = Table[FindMinimum[x Cos[x], {x, s}], {s, {2, 7}}]}, "
               "Abs[(x /. r[[1, 2]]) - 3.4256184595] < 1.*^-4 && "
               "Abs[(x /. r[[2, 2]]) - 9.5293344054] < 1.*^-4 && "
               "r[[1, 2, All, 1]] === {x}]");
    check_true("Abs[(x /. Last[Module[{s0 = 7}, FindMinimum[x Cos[x], {x, s0}]]]) "
               "- 9.5293344054] < 1.*^-4");
    /* Bounds of the 4-element spec and entries of the multivariate spec too. */
    check_true("With[{r = Block[{lo = 0, hi = 1}, FindMinimum[(x - 3)^2, {x, 0.5, lo, hi}]]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-6]");
    check_true("With[{r = Table[FindMinimum[(x - a)^2 + (y + a)^2, {{x, a}, {y, 0}}], "
               "{a, {1, 2}}]}, Abs[(x /. r[[2, 2]]) - 2] + Abs[(y /. r[[2, 2]]) + 2] < 1.*^-6]");
    /* A numeric constant is a start value, never a second variable. */
    check_true("Abs[First[FindMinimum[Sin[x], {x, Pi}]] + 1] < 1.*^-8");
    /* A symbol naming a whole variable spec is resolved. */
    check_true("Block[{vspec = {{x, 1}, {y, 2}}}, "
               "With[{r = FindMinimum[(x - 3)^2 + (y + 1)^2, vspec]}, "
               "Abs[(x /. Last[r]) - 3] + Abs[(y /. Last[r]) + 1] < 1.*^-6]]");
    /* FindMaximum and FindRoot (separate parser) in a Table. */
    check_true("Abs[(x /. Last[Table[FindMaximum[-(x - s)^2, {x, 0}], {s, {4}}][[1]]]) - 4] < 1.*^-6");
    check_true("With[{r = Table[FindRoot[Cos[x] == x, {x, s}], {s, {0, 1}}]}, "
               "Max[Abs[(x /. r) - 0.7390851332]] < 1.*^-8]");
}

static void test_option_values_evaluated(void) {
    /* Option values are evaluated (FindMinimum is HoldAll): a symbol-valued
     * MaxIterations / Method used to be rejected as badopt/badmeth. */
    check_true("Module[{m = 50}, Head[FindMinimum[(x - 1)^2, {x, 0}, MaxIterations -> m]] === List]");
    check_true("With[{r = Table[FindMinimum[(x - 1)^2 + (y - 2)^2, {{x, 0}, {y, 0}}, Method -> m], "
               "{m, {\"QuasiNewton\", \"Powell\", \"ConjugateGradient\"}}]}, "
               "Max[Abs[First /@ r]] < 1.*^-8]");
}

static void test_constraint_list_form(void) {
    /* {f, c1, c2, ...}: every trailing element is a constraint (And-ed). */
    check_true("Abs[First[FindMinimum[{x + y, x >= 1, y >= 2}, {{x, 3}, {y, 3}}]] - 3] < 1.*^-5");
    check_true("Abs[First[FindMaximum[{x + y, x^2 + y^2 <= 1, x >= 0}, {{x, 0.5}, {y, 0.5}}]] "
               "- Sqrt[2.]] < 1.*^-5");
}

static void test_separate_var_specs(void) {
    /* Issue #216: FindMinimum[f, {x, x0}, {y, y0}, ...] reads the separate
     * specifications as the list form {{x, x0}, {y, y0}, ...}, as FindRoot
     * does; the result is stored and read back by Part (not only printed). */
    check_true("With[{r = FindMinimum[(x - 1)^2 + (y - 2)^2, {x, 0}, {y, 0}]}, "
               "Abs[First[r]] < 1.*^-10 && Abs[(x /. r[[2]]) - 1] < 1.*^-5 && "
               "Abs[(y /. r[[2]]) - 2] < 1.*^-5]");
    check_true("With[{r = FindMaximum[4 - (x - 1)^2 - (y - 2)^2, {x, 0}, {y, 0}]}, "
               "Abs[First[r] - 4] < 1.*^-10 && Abs[(x /. r[[2]]) - 1] < 1.*^-5 && "
               "Abs[(y /. r[[2]]) - 2] < 1.*^-5]");
    check_true("With[{r = FindMinimum[(x - 1)^2 + (y - 2)^2, {x, 0}, {y, 0}, AccuracyGoal -> 6]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-5 && Abs[(y /. Last[r]) - 2] < 1.*^-5]");
    check_true("With[{r = FindMinimum[(x - 1)^2 + (y - 2)^2 + (z + 1)^2, {x, 0}, {y, 0}, {z, 3}]}, "
               "Norm[({x, y, z} /. Last[r]) - {1, 2, -1}] < 1.*^-5]");
    /* Same answer as the list form. */
    check_true("FindMinimum[(x - 1)^2 + (y - 2)^2, {x, 0}, {y, 0}] === "
               "FindMinimum[(x - 1)^2 + (y - 2)^2, {{x, 0}, {y, 0}}]");
    /* A bare symbol among the positional arguments is not a spec: still argt. */
    mute_stderr_once();
    check_eq("Head[FindMinimum[(x - 1)^2 + (y - 2)^2, {x, 0}, y]]", "FindMinimum");
}

static void test_mpfr_bracket_domain_edge(void) {
    /* The downhill bracket expansion from x = 3 steps past x = 0, where
     * Log[x] is complex; it now backs off instead of failing ("MPFR
     * bracket-finding failed"). Minimum f = 1 at x = 1. */
    check_true("With[{r = FindMinimum[x^2 - 2 Log[x], {x, 3}, WorkingPrecision -> 30]}, "
               "Abs[First[r] - 1] < 1.*^-25 && Abs[(x /. Last[r]) - 1] < 1.*^-12 && "
               "Precision[First[r]] > 25]");
    check_true("Abs[(x /. Last[FindMinimum[x^2 - 2 Log[x], {x, 3}]]) - 1] < 1.*^-6");
}

static void test_cvmit_warning(void) {
    /* Hitting MaxIterations is reported (FindMinimum::cvmit) instead of
     * returning an unconverged iterate silently; a converged solve is quiet. */
    mute_stderr_once();
    check_true("Check[FindMinimum[(1 - x)^2 + 100 (y - x^2)^2, {{x, -1.2}, {y, 1}}, "
               "Method -> \"ConjugateGradient\", MaxIterations -> 5], \"warned\"] === \"warned\"");
    check_true("Check[FindMinimum[(1 - x)^2 + 100 (y - x^2)^2, {{x, -1.2}, {y, 1}}, "
               "MaxIterations -> 5], \"warned\"] === \"warned\"");
    check_true("Check[FindMinimum[(x - 1)^2 + (y - 2)^2, {{x, 0}, {y, 0}}, "
               "Method -> \"ConjugateGradient\"], \"warned\"] =!= \"warned\"");
}

static void test_cg_rosenbrock_converges(void) {
    /* Strong-Wolfe line search: CG now converges on Rosenbrock (it stopped at
     * f = 6e-4 after 500 iterations with the Armijo backtracking search). */
    check_true("Check[First[FindMinimum[(1 - x)^2 + 100 (y - x^2)^2, {{x, -1.2}, {y, 1}}, "
               "Method -> \"ConjugateGradient\"]] < 1.*^-12, False]");
}

/* An Abs term under a general constraint: the solver's gradient takes
 * d/du Abs[u] = Sign[u] over the reals (D itself keeps Abs' symbolic, a number
 * at no point, which sent every such gradient to finite differences), and the
 * constraint and its gradient run compiled (fm_progs_register). The optimum
 * 1/9 at {1/3, 5/3}: on x + y = 2, f = t + (t - 1/3)^2 for x = 1/3 - t, whose
 * slope 1 + 2 (t - 1/3) is positive for t >= 0, so t = 0. */
static void test_abs_objective_with_constraint(void) {
    check_true("Module[{r = FindMinimum[{Abs[x - 1/3] + (y - 2)^2, x + y <= 2}, {{x, 0}, {y, 0}}]},"
               " Abs[First[r] - 1/9] < 1*^-4 && Abs[(x /. Last[r]) - 1/3] < 1*^-4 &&"
               " Abs[(y /. Last[r]) - 5/3] < 1*^-3]");
    check_true("Module[{r = NMinimize[{Abs[x - 1/3] + (y - 2)^2, x + y <= 2}, {x, y}]},"
               " Abs[First[r] - 1/9] < 1*^-4]");
}

static void test_hs071_default_method(void) {
    /* Hock-Schittkowski 71: the default QuasiNewton penalty path stalled at
     * 19.84 because the projected BFGS had no active set on the bound x1 = 1.
     * Published optimum 17.0140173. */
    check_true("Abs[First[FindMinimum[{a d (a + b + c) + c, a b c d >= 25 && "
               "a^2 + b^2 + c^2 + d^2 == 40 && 1 <= a <= 5 && 1 <= b <= 5 && 1 <= c <= 5 && "
               "1 <= d <= 5}, {{a, 1}, {b, 5}, {c, 5}, {d, 1}}]] - 17.0140173] < 1.*^-4");
    /* Plain box-bounded BFGS reaching a corner. */
    check_true("With[{r = FindMinimum[{(x - 2)^2 + (y + 1)^2, 0 <= x <= 1 && 0 <= y <= 1}, "
               "{{x, 0.5}, {y, 0.5}}]}, Abs[First[r] - 2] < 1.*^-8 && "
               "Abs[(x /. Last[r]) - 1] + Abs[y /. Last[r]] < 1.*^-6]");
}

/* WorkingPrecision -> 60 converges to (nearly) the working precision in the
 * ARGMIN, not to the ~WorkingPrecision/2 digits an f-based line search can
 * resolve: the final gradient polish (fm_bfgs_polish_mpfr).  Symbolic
 * gradient, black-box objective (order-8 difference gradient), a smooth
 * 12-variable energy, and NMinimize's MPFR refinement. */
static void test_mpfr_argmin_full_precision(void) {
    mute_stderr_once();
    check_true("With[{r = FindMinimum[Cosh[x - 1/3] + (y - x^2)^2, {{x, 0}, {y, 0}}, "
               "WorkingPrecision -> 60]}, Abs[(x /. Last[r]) - 1/3] < 10^-50 && "
               "Abs[(y /. Last[r]) - 1/9] < 10^-50 && Abs[First[r] - 1] < 10^-58]");
    check_true("Module[{g, a0, r}, g[a_?NumericQ] := Sin[a] + a^2/10; "
               "a0 = a /. FindRoot[Cos[a] + a/5, {a, -1.3}, WorkingPrecision -> 80]; "
               "r = FindMinimum[g[a], {a, -1}, WorkingPrecision -> 60]; "
               "Abs[(a /. Last[r]) - a0] < 10^-45]");
    /* Thomson's problem for 5 points, energy 6.4746914946881624399325... */
    check_true("Module[{pt, e, r, ph1 = Pi (3 - Sqrt[5])}, pt[0] = {0, 0, 1}; "
               "pt[1] = {Sin[t[1]] Cos[ph1], Sin[t[1]] Sin[ph1], Cos[t[1]]}; "
               "pt[k_] := {Sin[t[k]] Cos[p[k]], Sin[t[k]] Sin[p[k]], Cos[t[k]]}; "
               "e = Sum[1/Sqrt[(pt[j] - pt[k]).(pt[j] - pt[k])], {j, 0, 3}, {k, j + 1, 4}]; "
               "r = FindMinimum[e, Join[Table[{t[k], N[ArcCos[1 - 2 k/5], 60]}, {k, 4}], "
               "Table[{p[k], N[k ph1, 60]}, {k, 2, 4}]], WorkingPrecision -> 60]; "
               "Abs[First[r] - 6474691494688162439932512514134966602651820879941224847586/10^57] < 10^-55]");
    check_true("With[{r = NMinimize[{Cosh[x - 1/3] + (y - 1/2)^2, -1 <= x <= 1, -1 <= y <= 1}, "
               "{x, y}, WorkingPrecision -> 40]}, Abs[(x /. Last[r]) - 1/3] < 10^-35]");
    /* FindMaximum takes the same path (it minimises -f) */
    check_true("With[{r = FindMaximum[-Cosh[x - 1/3], {x, 0}, WorkingPrecision -> 60]}, "
               "Abs[(x /. Last[r]) - 1/3] < 10^-50]");
}

/* The argmin to ~eps^(4/5) at machine precision and to nearly the working
 * precision of a black box (no symbolic gradient): fm_polish_min's Newton
 * steps on the order-4 difference gradient (machine), the order-8 difference
 * with a measured step (WorkingPrecision).  The machine solvers stopped on
 * value tests, ~1e-8 from the minimiser; the WorkingPrecision -> 60 argmax of
 * (2 + Sin[3a])/(2 (1/4 + a^2)), whose poles at +-i/2 spoil the unit-scale
 * difference step, came back with 49 digits. */
static void test_blackbox_argmin_polish(void) {
    check_true("Module[{g, r, a0}, g[a_?NumericQ] := Exp[-a] + Sin[a]/3 + a^2/7; "
               "a0 = a /. FindRoot[-Exp[-a] + Cos[a]/3 + 2 a/7, {a, 1}, WorkingPrecision -> 40]; "
               "r = FindMinimum[g[a], {a, 1}]; Abs[(a /. Last[r]) - a0] < 10^-12]");
    check_true("Module[{g, r}, g[a_?NumericQ] := (2 + Sin[3 a]) (1/2)/(1/4 + a^2); "
               "r = FindMaximum[g[a], {a, 15/100}, WorkingPrecision -> 60]; "
               "Abs[(a /. Last[r]) - "
               "0.150946644582212834220774161538559775728332909677100837197972980021`70] < 10^-54]");
}

/* A small-scale objective (|grad f| ~ 1e-6) under an equality constraint,
 * from a feasible start: the penalty used to dominate from the first round,
 * the inner solve barely moved, and the loop stopped at the start point
 * (0.0002 instead of 0.000188883).  Optimum x_i ~ Sqrt[w_i]; also as an opaque
 * NumericQ-guarded black box (finite-difference gradient). */
static void test_small_scale_objective_with_equality(void) {
    check_true("Module[{w = {1, 2, 3, 4}, xs, r}, xs = 200 Sqrt[w]/Total[Sqrt[w]]; "
               "r = FindMinimum[{10^-3 Total[w/{a, b, c, d}], 1 <= a <= 100 && 1 <= b <= 100 && "
               "1 <= c <= 100 && 1 <= d <= 100 && a + b + c + d == 200}, "
               "{{a, 50}, {b, 50}, {c, 50}, {d, 50}}]; "
               "Abs[First[r] - 10^-3 Total[w/xs]] < 10^-12 && "
               "Max[Abs[({a, b, c, d} /. Last[r]) - xs]] < 10^-3]");
    check_true("Module[{w = {1, 2, 3, 4}, g, xs, r}, xs = 200 Sqrt[w]/Total[Sqrt[w]]; "
               "g[v_ /; VectorQ[v, NumericQ]] := 10^-3 Total[w/v]; "
               "r = FindMinimum[{g[{a, b, c, d}], 1 <= a <= 100 && 1 <= b <= 100 && "
               "1 <= c <= 100 && 1 <= d <= 100 && a + b + c + d == 200}, "
               "{{a, 50}, {b, 50}, {c, 50}, {d, 50}}]; "
               "Abs[First[r] - 10^-3 Total[w/xs]] < 10^-11]");
}

/* The minimum VALUE to machine precision.  The Armijo line search took the
 * plain "decrease by 1e-12 |f|" test of a box-clipped step for every step
 * (the driver allocates an all-unbounded box array for every problem), so a
 * BFGS run stopped with FindMinimum::lstol once the remaining decrease was
 * below 1e-12 |f| -- 12 of 15 digits of a minimum value (point energies).
 * Closed forms: a regular heptagon's Coulomb energy
 * Sum 1/(2 Sin[Pi (k - j)/7]); 5 at {1, -1/2}.  Check[] also proves silence. */
static void test_minimum_value_full_precision(void) {
    check_true("Abs[Check[First[FindMinimum[Sum[1/Sqrt[(Cos[a[j]] - Cos[a[k]])^2 + "
               "(Sin[a[j]] - Sin[a[k]])^2], {j, 0, 5}, {k, j + 1, 6}] /. a[0] -> 0, "
               "Table[{a[k], 0.9 k}, {k, 6}]]], 0]/Sum[1/(2 Sin[Pi (k - j)/7]), "
               "{j, 0, 5}, {k, j + 1, 6}] - 1] < 10^-14");
    check_true("Abs[Check[First[FindMinimum[3 + Cosh[x - 1] + Cosh[2 y + 1] + "
               "(x - 1)^2 (y + 1/2)^2, {{x, 4}, {y, -3}}]], 0] - 5] < 10^-14");
}

/* ------------------------------------------------------------------ */
/* main                                                                */
/* ------------------------------------------------------------------ */

/* WorkingPrecision FindMinimum serves the objective and its symbolic gradient
 * from arbitrary-precision programs (fm_mpfr_progs_register), including past
 * 16 coordinates (21 here, the 12-point Thomson problem in spherical angles,
 * with exact constants Cos[Pi (3 - Sqrt[5])] in the body). The minimum must be
 * the same 50 digits; with an EvaluationMonitor the interpreter runs (the
 * monitor fires per interpreted evaluation) and gives the same value. True
 * value: the 60-digit reference of benchmarks/208 (hd3.2). */
static void test_working_precision_compiled_objective(void) {
    const char* defs =
        "fmPh1 = Pi (3 - Sqrt[5]); fmPt[0] = {0, 0, 1}; "
        "fmPt[1] = {Sin[fmTh[1]] Cos[fmPh1], Sin[fmTh[1]] Sin[fmPh1], Cos[fmTh[1]]}; "
        "fmPt[k_Integer] := {Sin[fmTh[k]] Cos[fmPh[k]], Sin[fmTh[k]] Sin[fmPh[k]], Cos[fmTh[k]]}; "
        "fmEn = Sum[1/Sqrt[(fmPt[j] - fmPt[k]).(fmPt[j] - fmPt[k])], {j, 0, 10}, {k, j + 1, 11}]; "
        "fmSt = Join[Table[{fmTh[k], N[ArcCos[1 - 2 k/12], 60]}, {k, 1, 11}], "
        "Table[{fmPh[k], N[k fmPh1, 60]}, {k, 2, 11}]];";
    char buf[2048];
    snprintf(buf, sizeof buf, "%s Abs[First[FindMinimum[fmEn, fmSt, WorkingPrecision -> 60]] - "
             "49.1652530576288010385543586405536473601005321530668864055873437`70] < 10^-48", defs);
    check_true(buf);
    snprintf(buf, sizeof buf, "%s fmCnt = 0; Abs[First[FindMinimum[fmEn, fmSt, WorkingPrecision -> 60, "
             "EvaluationMonitor :> fmCnt++]] - "
             "49.1652530576288010385543586405536473601005321530668864055873437`70] < 10^-48 && fmCnt > 0", defs);
    check_true(buf);
}

/* ------------------------------------------------------------------ */
/* 15. Campaign 2026-12-23 (optimisers): constraints, WP, unwinds       */
/* ------------------------------------------------------------------ */

/* B1: a one-variable constrained FindMinimum honours its constraints.
 * Oracle (closed form): min (x-3)^2 over x <= 1 is 4 at x = 1; min Exp[x]
 * over x >= 1 is E at x = 1.  Before: x -> 3. (Brent ignored the one-sided
 * box it started outside), 1.125 + cvmit, 0.75, and `2 x <= 2` / `x^2 <= 1`
 * refused as nimpl. */
static void test_1d_constrained_honours_bounds(void) {
    check_true("With[{r = FindMinimum[{(x-3)^2, x <= 1}, {x, 5}]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-8 && Abs[First[r] - 4] < 1.*^-7]");
    check_true("Abs[(x /. Last[FindMinimum[{(x-3)^2, x <= 1}, {x, 1.5}]]) - 1] < 1.*^-8");
    check_true("With[{r = FindMinimum[{Exp[x], x >= 1}, {x, 0}]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-8 && Abs[First[r] - E] < 1.*^-7]");
    check_true("Abs[(x /. Last[FindMinimum[{(x-3)^2, 2 x <= 2}, {x, 0}]]) - 1] < 1.*^-6");
    check_true("Abs[(x /. Last[FindMinimum[{(x-3)^2, x^2 <= 1}, {x, 0}]]) - 1] < 1.*^-6");
    /* explicit Brent with a one-sided box starts inside it */
    check_true("Abs[(x /. Last[FindMinimum[{(x-3)^2, x <= 1}, {x, 5}, Method -> \"Brent\"]]) - 1] < 1.*^-8");
    check_true("Abs[(x /. Last[FindMinimum[(x-3)^2, {x, 0.5, 0, 1}]]) - 1] < 1.*^-8");
    /* no convergence complaint on the way */
    check_true("Check[FindMinimum[{(x-3)^2, x <= 1}, {x, 1.5}]; True, False]");
}

/* B1 at WorkingPrecision: the box holds at every digit.  Oracle: x = 1
 * exactly, f = 4 (before: x -> 3.000... at 30 and 20 digits). */
static void test_1d_constrained_working_precision(void) {
    check_true("With[{r = FindMinimum[{(x-3)^2, 0 <= x <= 1}, {x, 0.5}, WorkingPrecision -> 30]}, "
               "(x /. Last[r]) <= 1 && Abs[(x /. Last[r]) - 1] < 10^-28 && Precision[First[r]] >= 29]");
    check_true("With[{r = FindMinimum[(x-3)^2, {x, 0.5, 0, 1}, WorkingPrecision -> 20]}, "
               "(x /. Last[r]) <= 1 && Abs[(x /. Last[r]) - 1] < 10^-18]");
    check_true("With[{r = FindMinimum[{(x-3)^2, x <= 1}, {x, 5}, WorkingPrecision -> 30]}, "
               "Abs[(x /. Last[r]) - 1] < 10^-28]");
    check_true("With[{r = FindMinimum[{Exp[x], x >= 1}, {x, 0}, WorkingPrecision -> 25]}, "
               "Abs[(x /. Last[r]) - 1] < 10^-23 && Abs[First[r] - E] < 10^-22]");
    /* #10: a box bound active in two variables -- before, FindMinimum::lstol
     * (the full gradient never vanishes on the bound).  Oracle: (1, 1), f = 4. */
    check_true("Check[With[{r = FindMinimum[{(x-3)^2 + (y-1)^2, x <= 1}, {x, y}, "
               "WorkingPrecision -> 30]}, Abs[(x /. Last[r]) - 1] < 10^-28 && "
               "Abs[(y /. Last[r]) - 1] < 10^-25 && Abs[First[r] - 4] < 10^-27], False]");
}

/* #9: an exact bound holds at the working precision.  The double 0.1 is
 * 0.1000000000000000055 > 1/10; the clamp now uses 1/10 itself, rounded into
 * the box.  Oracle: b = 1/10, (b - 3)^2 = 8.41. */
static void test_exact_bound_at_working_precision(void) {
    check_true("With[{r = FindMinimum[{(b-3)^2, b <= 1/10}, {b, 0}, WorkingPrecision -> 30]}, "
               "(b /. Last[r]) <= 1/10 && Abs[(b /. Last[r]) - 1/10] < 10^-29 && "
               "Abs[First[r] - 841/100] < 10^-27]");
    check_true("With[{r = FindMinimum[{(b+3)^2, b >= 1/10}, {b, 1}, WorkingPrecision -> 40]}, "
               "(b /. Last[r]) >= 1/10 && Abs[(b /. Last[r]) - 1/10] < 10^-39]");
    check_true("With[{r = FindMinimum[(b-3)^2, {b, 0, 0, 1/10}, WorkingPrecision -> 30]}, "
               "(b /. Last[r]) <= 1/10]");
    check_true("With[{r = FindMinimum[{(b-3)^2 + (a-1)^2, b <= 1/10}, {{a, 0}, {b, 0}}, "
               "WorkingPrecision -> 30]}, (b /. Last[r]) <= 1/10 && Abs[(a /. Last[r]) - 1] < 10^-25]");
    check_true("With[{r = FindMinimum[{(b-3)^2 + c^2, b <= 1/10, b + c >= 1}, {b, c}, "
               "WorkingPrecision -> 30]}, (b /. Last[r]) <= 1/10 && Abs[(c /. Last[r]) - 9/10] < 10^-25]");
}

/* B4: Method -> "Gradient" (steepest descent), MaxIterations -> Infinity and
 * the system two-start form.  Oracles: (x-1)^2 + 3 (y+2)^2 at (1, -2);
 * x^4 - 3 x at (3/4)^(1/3) = 0.9085602964. */
static void test_reference_forms(void) {
    check_true("With[{r = FindMinimum[(x-1)^2 + 3 (y+2)^2, {{x, 0}, {y, 0}}, Method -> \"Gradient\"]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-6 && Abs[(y /. Last[r]) + 2] < 1.*^-6]");
    check_true("With[{r = FindMinimum[{(x-1)^2 + 3 (y+2)^2, x >= 2}, {{x, 3}, {y, 0}}, "
               "Method -> \"Gradient\"]}, Abs[(x /. Last[r]) - 2] < 1.*^-6 && Abs[(y /. Last[r]) + 2] < 1.*^-6]");
    check_true("Abs[(x /. Last[FindMinimum[x^4 - 3 x, {x, 1}, MaxIterations -> Infinity]]) "
               "- (3/4)^(1/3)] < 1.*^-6");
    check_true("Abs[(x /. Last[FindMaximum[-x^4 + 3 x, {x, 1}, MaxIterations -> Infinity]]) "
               "- (3/4)^(1/3)] < 1.*^-6");
    check_true("With[{r = FindMinimum[(x-1)^2 + 3 (y+2)^2, {{x, 0, 1}, {y, 0, 1}}]}, "
               "Abs[(x /. Last[r]) - 1] < 1.*^-6 && Abs[(y /. Last[r]) + 2] < 1.*^-6]");
    /* LevenbergMarquardt on an objective that is not a sum of squares:
     * FindMinimum::lmnsq and the QuasiNewton answer (sums of squares are
     * FindFit's LM core; see tests/test_find_fit.c test_findmin_lm) */
    check_eq("Head[Quiet[FindMinimum[x^4 - 3 x, {x, 1}, Method -> \"LevenbergMarquardt\"]]]",
             "List");
}

/* B5: a Throw / Abort[] from a monitor or from the objective unwinds
 * FindMinimum, as in the reference (Catch[...] is the thrown value).  Before,
 * the minimum came back. */
static void test_throw_abort_unwinds(void) {
    check_eq("Catch[FindMinimum[x^2, {x, 1}, EvaluationMonitor :> Throw[\"t\"]]]", "\"t\"");
    check_eq("Catch[FindMinimum[x^2, {x, 1}, StepMonitor :> Throw[\"s\"]]]", "\"s\"");
    check_eq("Catch[FindMinimum[(x-1)^2 + y^2, {{x, 0}, {y, 1}}, StepMonitor :> Throw[\"s2\"]]]",
             "\"s2\"");
    check_eq("Catch[FindMinimum[x^2, {x, 1}, WorkingPrecision -> 30, "
             "EvaluationMonitor :> Throw[\"wp\"]]]", "\"wp\"");
    check_eq("Catch[FindMaximum[-x^2, {x, 1}, EvaluationMonitor :> Throw[\"max\"]]]", "\"max\"");
    check_eq("Catch[FindMinimum[If[x < 0.5, Throw[\"obj\"], (x - 0.2)^2], {x, 1}]]", "\"obj\"");
    check_eq("CheckAbort[FindMinimum[x^2, {x, 1}, EvaluationMonitor :> Abort[]], \"aborted\"]",
             "\"aborted\"");
    /* the first Throw wins, and no further monitor runs after it */
    check_eq("Module[{k = 0}, {Catch[FindMinimum[x^2, {x, 1}, "
             "EvaluationMonitor :> (k++; Throw[k])]], k}]", "List[1, 1]");
    /* nothing reported about the search the Throw stopped */
    check_true("Check[Catch[FindMinimum[x^2, {x, 1}, StepMonitor :> Throw[1]]]; True, False]");
    assert_eval_leak_free("Catch[FindMinimum[x^2, {x, 1}, EvaluationMonitor :> Throw[\"t\"]]]");
}


/* ------------------------------------------------------------------ */
/* 18. Third optimiser audit (2026-12-23)                              */
/* ------------------------------------------------------------------ */

int  mth_msg_suppress_depth_save(void);
void mth_msg_suppress_depth_load(int d);

/* The bytes the messages of `input` print (Quiet and the test mute lifted). */
static long message_bytes(const char* input) {
    const char* path = "findmin_msg_capture.txt";
    int depth = mth_msg_suppress_depth_save();
    mth_msg_suppress_depth_load(0);
    int saved = test_stderr_redirect(path);
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    expr_free(e); expr_free(r);
    test_stderr_restore(saved);
    mth_msg_suppress_depth_load(depth);
    FILE* fp = fopen(path, "rb");
    long n = -1;
    if (fp) { fseek(fp, 0, SEEK_END); n = ftell(fp); fclose(fp); }
    remove(path);
    return n;
}

/* #3: at a WorkingPrecision, machine numbers reached through a symbol's value
 * ran the search at machine precision while the answer was tagged 30 digits
 * (wrong from the 9th).  Now ::precw and the numbers extended to 30 digits,
 * as the reference.  Oracle (mpmath, 50 digits, the binary 0.1 and 1.3):
 * x* = -0.35552398692611197890341209322767429790,
 * f* = 1.1185500765172846110489303871348386955. */
static void test_wp_machine_numbers_lifted(void) {
    mute_stderr_once();
    check_true("c = 0.1; d = 1.3; True");
    check_eq("Check[FindMinimum[(x - c)^2 + d Exp[x], {x, 0}, WorkingPrecision -> 30]; "
             "\"silent\", \"precw\", FindMinimum::precw]", "\"precw\"");
    check_true("With[{r = Quiet[FindMinimum[(x - c)^2 + d Exp[x], {x, 0}, WorkingPrecision -> 30]]}, "
               "Abs[(x /. Last[r]) + 0.35552398692611197890341209322767429790`40] < 10^-26 && "
               "Abs[First[r] - 1.1185500765172846110489303871348386955`40] < 10^-27 && "
               "Precision[First[r]] == 30.]");
    check_true("With[{r = Quiet[FindMaximum[-(x - c)^2 - d Exp[x], {x, 0}, WorkingPrecision -> 30]]}, "
               "Abs[(x /. Last[r]) + 0.35552398692611197890341209322767429790`40] < 10^-26]");
    /* a literal machine number is the same thing, and so is a constraint */
    check_eq("Check[FindMinimum[(x - 0.1)^2 + 1.3 Exp[x], {x, 0}, WorkingPrecision -> 30]; "
             "\"silent\", \"precw\", FindMinimum::precw]", "\"precw\"");
    check_eq("Check[FindMinimum[{(x - c)^2, x >= d}, {x, 0}, WorkingPrecision -> 30]; "
             "\"silent\", \"precw\", FindMinimum::precw]", "\"precw\"");
    /* exact data: no message */
    check_eq("Check[FindMinimum[(x - 1/3)^2, {x, 0}, WorkingPrecision -> 30]; \"silent\", "
             "\"warned\"]", "\"silent\"");
    /* machine lists held in a symbol, every method (oracle mpmath on the
     * exported data: a = 1.99800451464983999872074071692229,
     * b = 0.30012827000324468780768914014656) */
    check_true("xs = N[Range[0, 9]/9 10]; ys = 2 Exp[0.3 xs] + 0.05 Sin[7 xs]; "
               "And @@ Table[With[{r = Quiet[FindMinimum[Total[(a Exp[b xs] - ys)^2], "
               "{{a, 1}, {b, 1/10}}, WorkingPrecision -> 30, Method -> m]]}, "
               "Abs[(a /. Last[r]) - 1.99800451464983999872074071692229`35] < 10^-24 && "
               "Abs[(b /. Last[r]) - 0.30012827000324468780768914014656`35] < 10^-24], "
               "{m, {Automatic, \"ConjugateGradient\", \"PrincipalAxis\", \"QuasiNewton\", \"Newton\"}}]");
    check_true("ClearAll[c, d, xs, ys]; True");
}

/* #6: an objective past the machine range at the start was read as IEEE inf
 * ({inf, {x -> 7.4e8}}, unparseable) and walked the wrong way.  Now the
 * arbitrary-precision value at the start and ::fmgz, as the reference. */
static void test_overflow_objective(void) {
    mute_stderr_once();
    check_eq("Check[FindMinimum[Exp[x], {x, 1000}]; \"silent\", \"fmgz\", FindMinimum::fmgz]",
             "\"fmgz\"");
    check_true("With[{r = Quiet[FindMinimum[Exp[x], {x, 1000}]]}, NumberQ[First[r]] && "
               "First[r] > 10^434 && (x /. Last[r]) == 1000]");
    check_true("With[{r = Quiet[FindMinimum[(Exp[b 800.] - 1.)^2, {{b, 1}}]]}, NumberQ[First[r]] && "
               "First[r] > 10^694 && (b /. Last[r]) == 1]");
    check_true("With[{r = Quiet[FindMinimum[Cosh[x], {x, 800}]]}, NumberQ[First[r]] && "
               "StringFreeQ[ToString[FullForm[r]], \"inf\"]]");
    check_true("With[{r = Quiet[FindMinimum[Cosh[x] + y^2, {{x, 800}, {y, 1}}]]}, "
               "NumberQ[First[r]] && First[r] > 10^347]");
    check_true("With[{r = Quiet[FindMaximum[-Exp[x], {x, 1000}]]}, First[r] < -10^434]");
    /* below the overflow, a gradient of 5e303 no longer stops the search at
     * its start with lstol: it moves downhill */
    check_true("With[{r = Quiet[FindMinimum[Cosh[x] + y^2, {{x, 700}, {y, 1}}]]}, "
               "First[r] < 10^300 && Abs[y /. Last[r]] < 10^-6]");
}

/* #8: a complex-valued objective came back unevaluated with no message. */
static void test_complex_objective_messages(void) {
    mute_stderr_once();
    check_true("xs5 = N[Range[0, 4]/4]; ys5 = 2 Exp[0.3 xs5]; True");
    /* complex residuals of a sum of squares: ::nrlnum, as the reference */
    check_eq("Check[FindMinimum[Total[(a Exp[b xs5] - (ys5 + 0.1 I))^2], {{a, 1}, {b, 0.1}}]; "
             "\"silent\", \"nrlnum\", FindMinimum::nrlnum]", "\"nrlnum\"");
    check_true("Head[Quiet[FindMinimum[Total[(a Exp[b xs5] - (ys5 + 0.1 I))^2], "
               "{{a, 1}, {b, 0.1}}]]] === FindMinimum");
    /* a complex weight, and a complex value at the start: ::nrnum */
    check_eq("Check[FindMinimum[Total[{1, I, 1, 1, 1} (a Exp[b xs5] - ys5)^2], {{a, 1}, {b, 0.1}}]; "
             "\"silent\", \"nrnum\", FindMinimum::nrnum]", "\"nrnum\"");
    check_eq("Check[FindMinimum[Sqrt[x] + (x - 2)^2, {x, -1}]; \"silent\", \"nrnum\", "
             "FindMinimum::nrnum]", "\"nrnum\"");
    check_true("Head[Quiet[FindMinimum[Sqrt[x] + (x - 2)^2, {x, -1}]]] === FindMinimum");
    check_true("ClearAll[xs5, ys5]; True");
}

/* #9: correct minima of long sums not written as Total[..] reported lstol
 * (the line search failed with the quasi-Newton step already inside the
 * goals).  Oracle scipy least_squares: a = 2.00077898, b = 0.29994651. */
static void test_long_sum_no_lstol(void) {
    mute_stderr_once();
    check_true("n3 = 3000; xs3 = N[Range[0, n3 - 1]/(n3 - 1) 10]; "
               "ys3 = 2 Exp[0.3 xs3] + 0.05 Sin[7 xs3]; True");
    const char* forms[] = {
        "Sum[(a Exp[b xs3[[i]]] - ys3[[i]])^2, {i, n3}]",
        "(a Exp[b xs3] - ys3) . (a Exp[b xs3] - ys3)",
        "Total[(a Exp[b xs3] - ys3)^2] + 5",
        "Log[Total[(a Exp[b xs3] - ys3)^2]]",
    };
    for (size_t i = 0; i < sizeof forms / sizeof forms[0]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf, "With[{r = Check[FindMinimum[%s, {{a, 1}, {b, 0.1}}], $Failed]}, "
                 "r =!= $Failed && Abs[(a /. Last[r]) - 2.00077898] < 1.*^-7 && "
                 "Abs[(b /. Last[r]) - 0.29994651] < 1.*^-7]", forms[i]);
        check_true(buf);
    }
    check_true("ClearAll[n3, xs3, ys3]; True");
}

/* #11: Method -> "Gradient" stopped with cvmit at a = 1.353 (exact line
 * searches zigzag); the spectral (Barzilai-Borwein) steps converge.  Oracle
 * scipy least_squares: a = 1.99743283, b = 0.30028050, SSE 0.0218780352429. */
static void test_gradient_method_converges(void) {
    mute_stderr_once();
    check_true("dg = Table[{x, 2. Exp[0.3 x] + 0.05 (-1)^x}, {x, 0, 8}]; True");
    check_true("With[{r = Check[FindMinimum[Total[(a Exp[b dg[[All, 1]]] - dg[[All, 2]])^2], "
               "{{a, 1}, {b, 1}}, Method -> \"Gradient\"], $Failed]}, r =!= $Failed && "
               "Abs[(a /. Last[r]) - 1.99743283] < 1.*^-7 && Abs[(b /. Last[r]) - 0.30028050] < 1.*^-7 && "
               "Abs[First[r] - 0.0218780352429] < 1.*^-11]");
    check_true("With[{r = Check[FindFit[dg, a Exp[b x], {a, b}, x, Method -> \"Gradient\"], $Failed]}, "
               "r =!= $Failed && Abs[(a /. r) - 1.99743283] < 1.*^-7]");
    /* Rosenbrock, a box, and a general constraint */
    check_true("With[{r = FindMinimum[(x - 1)^2 + 100 (y - x^2)^2, {{x, -1.2}, {y, 1}}, "
               "Method -> \"Gradient\"]}, Abs[(x /. Last[r]) - 1] < 1.*^-6]");
    check_eq("FindMinimum[(x - 1)^2 + 10 (y - 2)^2, {{x, 0, -1, 0.5}, {y, 0, -5, 5}}, "
             "Method -> \"Gradient\"]", "List[0.25, List[Rule[x, 0.5], Rule[y, 2.0]]]");
    check_true("ClearAll[dg]; True");
}

/* #10, #13: option forms the reference accepts, region constraints, and the
 * reference's messages. */
static void test_reference_forms_3(void) {
    mute_stderr_once();
    const char* f = "(x - 1)^4 + (y + 2)^2 + x y, {{x, 0}, {y, 0}}";
    const char* opts[] = { "WorkingPrecision -> Automatic", "AccuracyGoal -> {10, 8}",
                           "Method -> \"Automatic\"", "Compiled -> False", "Compiled -> True",
                           "PerformanceGoal -> \"Quality\"" };
    for (size_t i = 0; i < sizeof opts / sizeof opts[0]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf, "With[{r = Check[FindMinimum[%s, %s], $Failed]}, r =!= $Failed && "
                 "Abs[First[r] + 4.0464625102539085] < 1.*^-10 && Abs[(x /. Last[r]) - 1.90367182] < 1.*^-6]",
                 f, opts[i]);
        check_true(buf);
    }
    check_true("Options[FindMinimum, MaxIterations] === {MaxIterations -> Automatic}");
    check_true("MemberQ[Options[FindMinimum], Compiled -> Automatic] && "
               "MemberQ[Options[FindMaximum], PerformanceGoal :> $PerformanceGoal]");
    /* PrincipalAxis takes no general constraint: ::ucmtd, unevaluated */
    check_eq("Check[FindMinimum[{(x - 2)^2 + (y - 1)^2, x + y <= 1}, {{x, 0}, {y, 0}}, "
             "Method -> \"PrincipalAxis\"]; \"silent\", \"ucmtd\", FindMinimum::ucmtd]", "\"ucmtd\"");
    check_true("Head[Quiet[FindMinimum[{(x - 2)^2 + (y - 1)^2, x + y <= 1}, {{x, 0}, {y, 0}}, "
               "Method -> \"PrincipalAxis\"]]] === FindMinimum");
    /* a region constraint */
    check_true("With[{r = FindMinimum[{x + y, Element[{x, y}, Disk[]]}, {{x, 0}, {y, 0}}]}, "
               "Abs[First[r] + Sqrt[2]] < 1.*^-7]");
    /* ::nrnum shows a 3000-term value as a skeleton, not whole */
    long nb = message_bytes("FindMinimum[Total[(a Exp[b Range[3000.]/300] - cc)^2], {{a, 1}, {b, 0.1}}]");
    if (!(nb > 0 && nb < 1500)) {
        printf("FAIL: the nrnum message of a 3000-term objective printed %ld bytes\n", nb);
        ASSERT(nb > 0 && nb < 1500);
    }
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_mpfr_argmin_full_precision);
    TEST(test_blackbox_argmin_polish);
    TEST(test_working_precision_compiled_objective);
    TEST(test_small_scale_objective_with_equality);
    TEST(test_minimum_value_full_precision);

    /* 1. Golden 1D */
    TEST(test_min_parabola);
    TEST(test_min_shifted_parabola);
    TEST(test_min_x_cos_x_near_3);
    TEST(test_min_x_cos_x_near_9);
    TEST(test_min_returns_pair);

    /* 2. Bracket / two-start */
    TEST(test_min_bracket_4arg);
    TEST(test_min_two_start);

    /* 3. Multivariate */
    TEST(test_min_2d_simple);
    TEST(test_min_2d_sin_sin);
    TEST(test_min_3d);
    TEST(test_min_auto_start_multivar);
    TEST(test_min_auto_start_avoids_origin_saddle);

    /* 4. Methods */
    TEST(test_method_brent_explicit);
    TEST(test_method_quasinewton);
    TEST(test_method_conjugate_gradient);
    TEST(test_method_newton);

    /* 5. User gradient */
    TEST(test_user_gradient);

    /* 6. Constraints */
    TEST(test_box_4arg_spec);
    TEST(test_box_from_and);
    TEST(test_box_from_chained_le);
    TEST(test_box_from_chained_strict);
    TEST(test_penalty_inequality_feasible_start);
    TEST(test_penalty_linear_inequality);
    TEST(test_penalty_quadratic_inequality);
    TEST(test_penalty_equality_constraint);
    TEST(test_penalty_projection_to_disk);
    TEST(test_penalty_constrained_max_xy);
    TEST(test_penalty_schedule_active_constraint);

    /* 7. FindMaximum */
    TEST(test_max_cos);
    TEST(test_max_inverted_parabola);
    TEST(test_max_with_box);

    /* 8. Monitors */
    TEST(test_evaluation_monitor_fires);
    TEST(test_step_monitor_fires);

    /* 9. Options */
    TEST(test_max_iterations_returns_iterate);
    TEST(test_working_precision_accepted);
    TEST(test_working_precision_brent_mpfr);
    TEST(test_working_precision_bfgs_mpfr);
    TEST(test_working_precision_findmax_mpfr);
    TEST(test_symbolic_pi);

    /* 10. Locality */
    TEST(test_holdall_locality);

    /* 11. Diagnostics */
    TEST(test_diag_argt_zero);
    TEST(test_diag_argt_one);
    TEST(test_diag_ivar);
    TEST(test_diag_badmeth);
    TEST(test_diag_badopt);
    TEST(test_diag_nimpl_method);
    TEST(test_diag_findmax_argt);

    /* 12. Stress */
    TEST(test_stress_rosenbrock_origin);
    TEST(test_stress_rosenbrock_negative);

    /* 14. Regressions (2026-09-28) */
    TEST(test_two_start_searches);
    TEST(test_start_values_evaluated);
    TEST(test_arbprec_start_and_assigned_vars);
    TEST(test_option_values_evaluated);
    TEST(test_constraint_list_form);
    TEST(test_separate_var_specs);
    TEST(test_mpfr_bracket_domain_edge);
    TEST(test_cvmit_warning);
    TEST(test_cg_rosenbrock_converges);
    TEST(test_hs071_default_method);
    TEST(test_abs_objective_with_constraint);
    TEST(test_stress_beale);

    /* 15. Campaign 2026-12-23 */
    TEST(test_1d_constrained_honours_bounds);
    TEST(test_1d_constrained_working_precision);
    TEST(test_exact_bound_at_working_precision);
    TEST(test_reference_forms);
    TEST(test_throw_abort_unwinds);

    /* 16. Second audit 2026-12-23 */
    TEST(test_qn_scale_invariant);
    TEST(test_no_spurious_messages);
    TEST(test_two_start_full_accuracy);
    TEST(test_reference_forms_2);
    TEST(test_working_precision_opaque);

    /* 17. Newton / ConjugateGradient / PrincipalAxis at a WorkingPrecision */
    TEST(test_working_precision_named_methods);

    /* 18. Third audit 2026-12-23 */
    TEST(test_wp_machine_numbers_lifted);
    TEST(test_overflow_objective);
    TEST(test_complex_objective_messages);
    TEST(test_long_sum_no_lstol);
    TEST(test_gradient_method_converges);
    TEST(test_reference_forms_3);

    /* 13. Memory */
    TEST(test_no_leak_many_calls);

    printf("All FindMinimum/FindMaximum tests passed!\n");
    return 0;
}
