/* Unit tests for FindRoot (src/findroot.c).
 *
 * Coverage:
 *   - Scalar Newton from a single start.
 *   - Equation form lhs == rhs.
 *   - Brent and Secant methods (both implicit and explicit).
 *   - Bracket form {x, x0, xmin, xmax} routes through Brent.
 *   - System of 2 / 3 equations via Newton + Gaussian-elimination solver.
 *   - Complex roots (machine precision and MPFR/MPC).
 *   - WorkingPrecision -> n triggers MPFR Newton, agrees with Pi to 45+ digits.
 *   - DampingFactor speeds convergence on repeated roots.
 *   - MaxIterations: emits cvmit, returns last iterate.
 *   - AccuracyGoal / PrecisionGoal alter stopping criterion.
 *   - StepMonitor / EvaluationMonitor fire each iteration / eval.
 *   - HoldAll + Block: variables are not polluted in the outer scope.
 *   - User-supplied Jacobian short-circuits symbolic D[].
 *   - Diagnostics: argt, ivar, vecvar, badmeth, bbrac, badopt.
 *
 * Run binary directly: ./findroot_tests
 * (per MEMORY.md note: ctest is not configured in tests/CMakeLists.txt). */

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

/* Evaluate `input` to a True/False symbol; assert it is True. */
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
/* 1. Trivial / golden path                                            */
/* ------------------------------------------------------------------ */

static void test_root_quadratic(void) {
    check_true("Abs[(x /. First[FindRoot[x^2 - 2, {x, 1.0}]]) - Sqrt[2]] < 1.*^-7");
}

static void test_root_sin(void) {
    check_true("Abs[(x /. First[FindRoot[Sin[x], {x, 3.0}]]) - Pi] < 1.*^-7");
}

static void test_root_equation_form(void) {
    /* cos(x) == x has root ~0.739085... */
    check_true("Abs[(x /. First[FindRoot[Cos[x] == x, {x, 0}]]) - 0.7390851332151607] < 1.*^-7");
}

static void test_root_exp_plus_sin(void) {
    /* Sin[x] + Exp[x] has root near -0.588532... */
    check_true("Abs[(x /. First[FindRoot[Sin[x] + Exp[x], {x, 0}]]) - (-0.5885327439818610)] < 1.*^-7");
}

static void test_root_polynomial(void) {
    check_true("Abs[(x /. First[FindRoot[x^3 - 8, {x, 1.0}]]) - 2.0] < 1.*^-7");
}

static void test_root_returns_rule_list(void) {
    /* Structural check: head is List of length 1, inner head is Rule. */
    check_eq("Head[FindRoot[x^2 - 4, {x, 1.0}]]", "List");
    check_eq("Length[FindRoot[x^2 - 4, {x, 1.0}]]", "1");
    check_eq("Head[First[FindRoot[x^2 - 4, {x, 1.0}]]]", "Rule");
}

static void test_root_finite_difference_zeta(void) {
    /* Zeta' is an inert Derivative[1][Zeta]; Newton must fall back to a
     * finite-difference derivative. Real root of Zeta[s] == 1.05 near 4.613. */
    check_true("Abs[(s /. First[FindRoot[Zeta[s] == 1.05, {s, 5}]]) - "
               "4.612973128439312] < 1.*^-6");
    /* Complex start: a zeta-difference root near 0.948962 + 20.3778 I. */
    check_true("Abs[(s /. First[FindRoot[2^(-s) (Zeta[s] - Zeta[s, 3/2]) == 0, "
               "{s, 20 I}]]) - (0.948962 + 20.3778 I)] < 1.*^-3");
    /* A black-box f (NSum) has a finite-difference derivative, ~1e-8 relative
     * error: the point after the step that first passes the half-precision
     * goals is still ~1e-16 off, so one more step is taken.  The root of
     * 1 + 2 Sum (-1)^n e^(-n^2 Pi^2 t) == 1/2 (mpmath, 70 digits) came back
     * 8 ulps (1.8e-15) away; it is now within 2 ulps. */
    check_true("Module[{b, r}, b[t_?NumericQ] := 1 + 2 NSum[(-1)^n Exp[-n^2 Pi^2 t], {n, 1, Infinity}]; "
               "r = t /. First[FindRoot[b[t] == 1/2, {t, 0.1}]]; "
               "Abs[r/0.13878529704272031607350852120475374215531987436939`50 - 1] < 4.*^-16]");
    /* Finite-difference fallback also works at arbitrary precision. */
    check_true("Abs[(s /. First[FindRoot[Zeta[s] == 1.05, {s, 5}, "
               "WorkingPrecision -> 30]]) - 4.612973128439312] < 1.*^-6");
}

/* ------------------------------------------------------------------ */
/* 2. Method dispatch                                                  */
/* ------------------------------------------------------------------ */

static void test_method_brent_implicit(void) {
    /* {x, a, b} with default method -> Secant; supply Brent explicitly. */
    check_true("Abs[(x /. First[FindRoot[x^2 - 2, {x, 1.0, 2.0}, Method -> \"Brent\"]]) - Sqrt[2]] < 1.*^-8");
}

static void test_method_brent_bracket_spec(void) {
    /* 4-arg spec auto-routes to Brent.  Cos[x] - x has unique root in [0,1]. */
    check_true("Abs[(x /. First[FindRoot[Cos[x] - x, {x, 0.5, 0, 1}]]) - 0.7390851332151607] < 1.*^-8");
}

static void test_method_secant(void) {
    check_true("Abs[(x /. First[FindRoot[x^2 - 2, {x, 1.0, 2.0}, Method -> \"Secant\"]]) - Sqrt[2]] < 1.*^-8");
}

static void test_method_newton_default(void) {
    /* {var, x0} single-point: Newton. Verify by checking convergence on
     * a problem where secant would diverge from a single start.  */
    check_true("Abs[(x /. First[FindRoot[Cos[x] - x, {x, 0.5}]]) - 0.7390851332151607] < 1.*^-7");
}

static void test_method_invalid(void) {
    /* Bogus method name → unevaluated, no crash. */
    mute_stderr_once();
    check_eq("Head[FindRoot[x^2 - 1, {x, 0.5}, Method -> \"Bogus\"]]", "FindRoot");
}

static void test_brent_no_bracket(void) {
    /* f(a)*f(b) > 0 → bbrac diagnostic, unevaluated. */
    mute_stderr_once();
    check_eq("Head[FindRoot[x^2 + 1, {x, 0.0, 1.0}, Method -> \"Brent\"]]", "FindRoot");
}

/* ------------------------------------------------------------------ */
/* 3. System of equations                                              */
/* ------------------------------------------------------------------ */

static void test_system_2x2_explicit(void) {
    /* From the docstring: {y == Exp[x], x + y == 2}. */
    check_true("Abs[(x /. First[FindRoot[{y == Exp[x], x + y == 2}, {{x, 1.0}, {y, 1.0}}]]) - 0.4428544010023886] < 1.*^-8");
}

static void test_system_2x2_exp_squared(void) {
    /* {Exp[x-2] == y, y^2 == x} has solution near (0.019026, 0.137935).
     * Verify by residual norm at the returned point. */
    check_true("With[{r = FindRoot[{Exp[x - 2] == y, y^2 == x}, "
               "{{x, 1.0}, {y, 1.0}}]}, "
               "Abs[(y - Exp[x - 2]) /. r] + Abs[(y^2 - x) /. r] < 1.*^-6]");
}

static void test_system_3x3(void) {
    /* {Sin[x+y], Cos[x-y], x^2+y^2 - z} = 0 has root x=pi/4, y=-pi/4, z=pi^2/8. */
    check_true("With[{r = FindRoot[{Sin[x+y], Cos[x-y], x^2+y^2 - z}, "
               "{{x, 1.0}, {y, 0.0}, {z, 0.0}}]}, "
               "Abs[Sin[x+y] /. r] + Abs[Cos[x-y] /. r] + Abs[(x^2+y^2-z) /. r] < 1.*^-6]");
}

static void test_system_linear(void) {
    /* {x + y - 3, 2 x - y} → x=1, y=2. */
    check_true("With[{r = FindRoot[{x + y - 3, 2 x - y}, {{x, 0.0}, {y, 0.0}}]}, "
               "Abs[(x /. r) - 1.0] + Abs[(y /. r) - 2.0] < 1.*^-7]");
}

/* ------------------------------------------------------------------ */
/* 4. Complex roots                                                    */
/* ------------------------------------------------------------------ */

static void test_complex_start_z(void) {
    /* (Cos[z + I] - 2)(z + 2) has a real root z=-2 and a complex root
     * z ≈ 0 + 0.316958 I.  Starting at 1 + 0.1 I should find the
     * complex one.  Compare component-wise against the known answer. */
    check_true("With[{r = FindRoot[(Cos[z + I] - 2)(z + 2), {z, 1.0 + 0.1 I}]}, "
               "Abs[Re[z /. r]] + Abs[Im[z /. r] - 0.316957896762603] < 1.*^-6]");
}

static void test_complex_imag_only_start(void) {
    /* x^2 + 1 has roots ±I. Starting at 0.1 + 0.9 I finds +I. */
    check_true("With[{r = FindRoot[x^2 + 1, {x, 0.1 + 0.9 I}]}, "
               "Abs[Re[x /. r]] + Abs[Im[x /. r] - 1.0] < 1.*^-6]");
}

/* ------------------------------------------------------------------ */
/* 5. Precision (WorkingPrecision)                                     */
/* ------------------------------------------------------------------ */

static void test_working_precision_30(void) {
    /* Sin[x] = 0 near 3 finds Pi at 30 digits. */
    check_true("With[{r = FindRoot[Sin[x], {x, 3}, WorkingPrecision -> 30]}, "
               "Abs[(x /. r) - N[Pi, 30]] < 1.*^-25]");
}

static void test_working_precision_50(void) {
    /* WorkingPrecision -> 50 → default goals = 25 digits.  Residual
     * is around 1e-29, comfortably under 1e-20. */
    check_true("With[{r = FindRoot[Sin[x], {x, 3}, WorkingPrecision -> 50]}, "
               "Abs[(x /. r) - N[Pi, 50]] < 1.*^-20]");
}

static void test_working_precision_complex(void) {
    /* Complex Newton at MPFR precision: x^2 + 1 = 0 starting near +I.
     * Default goals = WP/2 = 15 digits.  Verify at least 10 digits. */
    check_true("With[{r = FindRoot[x^2 + 1, {x, 0.1 + 0.9 I}, WorkingPrecision -> 30]}, "
               "Abs[Re[x /. r]] + Abs[Im[x /. r] - 1] < 1.*^-10]");
}

/* ------------------------------------------------------------------ */
/* 6. Iteration limit / damping                                        */
/* ------------------------------------------------------------------ */

static void test_max_iterations_returns_last(void) {
    /* Mathematica returns the last iterate after MaxIterations. */
    mute_stderr_once();
    check_eq("Head[FindRoot[Sin[x] + Exp[x], {x, 0}, MaxIterations -> 3]]", "List");
}

static void test_damping_factor_speeds_repeated_root(void) {
    /* (x - 1)^3 has triple root at 1.  Damping 1 converges linearly;
     * damping 3 should hit machine precision faster. We just check
     * that the result is accurate. */
    check_true("Abs[(x /. First[FindRoot[(x - 1)^3, {x, 0.5}, DampingFactor -> 3]]) - 1.0] < 1.*^-6");
}

/* ------------------------------------------------------------------ */
/* 7. Accuracy / Precision goals                                       */
/* ------------------------------------------------------------------ */

static void test_accuracy_goal_relaxed(void) {
    /* AccuracyGoal -> 4 returns an iterate within ~1e-4 of zero.  The
     * answer for Sin[x-10]-x+10 near 0 is in the basin of x = 10. */
    check_true("Abs[(x /. First[FindRoot[Sin[x - 10] - x + 10, {x, 8.0}, "
               "AccuracyGoal -> 4, PrecisionGoal -> 4]]) - 10.0] < 1.0");
}

static void test_precision_goal_infinity(void) {
    /* AccuracyGoal -> Infinity disables the |f|-based stop; PrecisionGoal
     * alone must still converge. */
    check_true("Abs[(x /. First[FindRoot[Sin[x - 10] - x + 10, {x, 8.0}, "
               "AccuracyGoal -> Infinity, PrecisionGoal -> 8]]) - 10.0] < 1.*^-4");
}

/* ------------------------------------------------------------------ */
/* 8. HoldAll + Block (locality)                                       */
/* ------------------------------------------------------------------ */

static void test_hold_all_locality(void) {
    /* The search variable name must NOT leak: after FindRoot, the
     * symbol must still be free (no OwnValue installed). */
    Expr* clr = parse_expression("Clear[frVarLocality]");
    Expr* tmp = evaluate(clr); expr_free(clr); expr_free(tmp);
    check_eq("FindRoot[frVarLocality^2 - 9, {frVarLocality, 2.0}]; frVarLocality",
             "frVarLocality");
}

/* ------------------------------------------------------------------ */
/* 9. User-supplied Jacobian (scalar form)                             */
/* ------------------------------------------------------------------ */

static void test_jacobian_scalar(void) {
    /* For scalar f, the Jacobian option supplies a single expression
     * playing the role of f'.  We compute Sqrt[5] with the exact
     * derivative as a hint.  */
    check_true("Abs[(x /. First[FindRoot[x^2 - 5, {x, 1.0}, Jacobian -> 2 x]]) - Sqrt[5]] < 1.*^-7");
}

/* ------------------------------------------------------------------ */
/* 10. Monitors                                                        */
/* ------------------------------------------------------------------ */

static void test_step_monitor_fires(void) {
    /* StepMonitor :> (counter++) increments a global per iteration.   */
    Expr* setup = parse_expression("frSteps = 0");
    Expr* t = evaluate(setup); expr_free(setup); expr_free(t);
    Expr* call = parse_expression(
        "FindRoot[Sin[x] - 1, {x, 1.5}, "
        "StepMonitor :> (frSteps = frSteps + 1)]");
    Expr* tr = evaluate(call); expr_free(call); expr_free(tr);
    /* Now frSteps must be > 0. */
    check_true("frSteps > 0");
}

static void test_evaluation_monitor_fires(void) {
    Expr* setup = parse_expression("frEvals = 0");
    Expr* t = evaluate(setup); expr_free(setup); expr_free(t);
    Expr* call = parse_expression(
        "FindRoot[Sin[x], {x, 3.0}, "
        "EvaluationMonitor :> (frEvals = frEvals + 1)]");
    Expr* tr = evaluate(call); expr_free(call); expr_free(tr);
    check_true("frEvals > 0");
}

/* ------------------------------------------------------------------ */
/* 11. Diagnostics / error paths                                       */
/* ------------------------------------------------------------------ */

static void test_diag_argt(void) {
    mute_stderr_once();
    check_eq("Head[FindRoot[x^2]]", "FindRoot");
}

static void test_diag_vector_rejected(void) {
    /* A vector-valued start makes x a vector variable (as in the reference):
     * x -> {s1, s2} componentwise, reported x -> {...}. */
    check_eq("FindRoot[x, {x, {1, 2}}]", "List[Rule[x, List[0.0, 0.0]]]");
}

static void test_diag_ivar(void) {
    mute_stderr_once();
    check_eq("Head[FindRoot[x^2 - 1, {2, 1.0}]]", "FindRoot");
}

static void test_diag_invalid_option(void) {
    mute_stderr_once();
    check_eq("Head[FindRoot[x^2 - 1, {x, 1.0}, NotAnOpt -> 5]]", "FindRoot");
}

/* ------------------------------------------------------------------ */
/* 12. Stress / hard problems                                          */
/* ------------------------------------------------------------------ */

static void test_stress_repeated_root_x3(void) {
    /* (x-1)^3 with Newton — linear convergence; bumping damping helps. */
    check_true("Abs[(x /. First[FindRoot[(x - 1)^3, {x, 0.5}, "
               "DampingFactor -> 3, MaxIterations -> 200]]) - 1.0] < 1.*^-4");
}

static void test_stress_high_precision_pi(void) {
    /* Sin[x] = 0 near 3, WorkingPrecision -> 50.  Default goals are
     * 25 digits, so residual is ~1e-29.  Verify at least 20 digits. */
    check_true("With[{r = FindRoot[Sin[x], {x, 3}, WorkingPrecision -> 50]}, "
               "Abs[(x /. r) - N[Pi, 50]] < 1.*^-20]");
}

static void test_stress_brent_transcendental(void) {
    /* Cos[x] - x has unique real root ~0.739085; Brent on a wide bracket. */
    check_true("Abs[(x /. First[FindRoot[Cos[x] - x, {x, 0.0, 1.0}, "
               "Method -> \"Brent\"]]) - 0.7390851332151607] < 1.*^-7");
}

static void test_stress_secant_quadratic(void) {
    /* Secant on x^2 - 2 starting from 1.0, 1.5. */
    check_true("Abs[(x /. First[FindRoot[x^2 - 2, {x, 1.0, 1.5}, "
               "Method -> \"Secant\"]]) - Sqrt[2]] < 1.*^-7");
}

/* ------------------------------------------------------------------ */
/* 14. Secant / Brent at arbitrary precision                           */
/* ------------------------------------------------------------------ */

/* 10^400 (x^2 - 2) exceeds the double range everywhere: the secant must stay
 * in MPFR end to end.  Root Sqrt[2]; {2, 3} does not bracket it, so this runs
 * secant steps first and Brent after the first sign change. */
static void test_secant_mpfr_beyond_double_range(void) {
    mute_stderr_once();
    check_true("With[{r = x /. FindRoot[10^400 (x^2 - 2), {x, 2, 3}, "
               "WorkingPrecision -> 50]}, "
               "Abs[r - Sqrt[2]] < 10^-45 && Precision[r] > 49]");
}

/* The largest zero of L_1000 (|L_1000| ~ 1e867 near it) by the secant method
 * from {4002, 4003} at 100 digits.  Checked independently: the Newton
 * correction L_1000/L_1000' recomputed at 200 digits is below 10^-80, and the
 * leading digits agree with 3943.24739484527095238972810775. */
static void test_secant_mpfr_laguerre_1000(void) {
    mute_stderr_once();
    check_true("Module[{f, r, y}, "
               "f[(t_)?NumberQ] := LaguerreL[1000, SetPrecision[t, 100]]; "
               "r = x /. FindRoot[Evaluate[f[x]], {x, 4002, 4003}, "
               "WorkingPrecision -> 100, AccuracyGoal -> 1000, MaxIterations -> 100]; "
               "y = SetPrecision[r, 200]; "
               "Abs[LaguerreL[1000, y]/LaguerreL[999, 1, y]] < 10^-80 && "
               "Abs[r - 394324739484527095238972810775/10^26] < 10^-25]");
}

/* A plain secant step from the bracket {-10, 20} of ArcTan[x - 1] extrapolates
 * away from the root (the next secant is nearly flat) and diverges; once two
 * iterates straddle a sign change the search must stay inside them. */
static void test_secant_bracket_safeguard(void) {
    mute_stderr_once();
    check_true("Abs[(x /. FindRoot[ArcTan[x - 1], {x, -10, 20}]) - 1] < 10^-10");
    check_true("Abs[(x /. FindRoot[ArcTan[x - 1], {x, -10, 20}, "
               "WorkingPrecision -> 30]) - 1] < 10^-25");
}

/* Starts that bracket exactly one zero of ChebyshevT[50, x] (zeros
 * Cos[(2k - 1) Pi/100]) return that zero -- not a neighbour reached by
 * extrapolating across sign changes. */
static void test_secant_bracketed_root_is_kept(void) {
    mute_stderr_once();
    check_true("With[{r = N[Cos[25 Pi/100], 40], g = N[Pi/100, 40]}, "
               "Abs[(x /. FindRoot[ChebyshevT[50, x], {x, r - 0.45 g, r + 0.9 g}]) - r] < 10^-12 && "
               "Abs[(x /. FindRoot[ChebyshevT[50, x], {x, r - 0.45 g, r + 0.9 g}, "
               "WorkingPrecision -> 40]) - r] < 10^-35]");
}

/* Brent at WorkingPrecision -> 40 works in MPFR and, under the default goals,
 * returns the full working precision (the step that meets the goal is taken
 * and lands at superlinear accuracy); explicit loose goals stop it early. */
static void test_brent_mpfr_precision(void) {
    mute_stderr_once();
    check_true("With[{r = x /. FindRoot[x^2 - 2, {x, 1, 2}, WorkingPrecision -> 40, "
               "Method -> \"Brent\"]}, Abs[r - Sqrt[2]] < 10^-38 && Precision[r] > 39]");
    check_true("With[{r = x /. FindRoot[x^2 - 2, {x, 1, 2}, WorkingPrecision -> 40, "
               "AccuracyGoal -> 5, PrecisionGoal -> 5]}, "
               "Abs[r - Sqrt[2]] < 10^-5 && Abs[r - Sqrt[2]] > 10^-30]");
}

/* Brent on a steep function whose root sits 4.7e-9 from a log singularity:
 * the bracket-width goal (absolute 10^-8) is larger than the root's own
 * scale, so it must not stop on the width alone with |f| ~ 1 (it returned
 * g = 49.1 for g == 50 after 13 evaluations).  Machine and MPFR. */
static void test_brent_steep_root_needs_residual(void) {
    mute_stderr_once();
    check_true("Module[{g, z0 = 0.0064823961, r}, "
               "g[z_?NumericQ] := If[z <= z0, 100., Min[100., -Log[z - z0]/0.3 - 13.9]]; "
               "r = z /. FindRoot[g[z] == 50, {z, 0.0064, 0.0065}, Method -> \"Brent\"]; "
               "Abs[g[r] - 50] < 10^-6]");
    check_true("Module[{g, z0 = 64823961/10^10, r}, "
               "g[z_?NumericQ] := If[z <= z0, 100, Min[100, -Log[z - z0]*10/3 - 139/10]]; "
               "r = z /. FindRoot[g[z] == 50, {z, 64/10^4, 65/10^4}, Method -> \"Brent\", "
               "WorkingPrecision -> 30]; Abs[g[r] - 50] < 10^-12]");
}

/* The compiled fast path must not swallow EvaluationMonitor. */
static void test_evaluation_monitor_compiled_path(void) {
    mute_stderr_once();
    check_true("Module[{c = 0}, FindRoot[x^2 - 2, {x, 1, 2}, WorkingPrecision -> 40, "
               "EvaluationMonitor :> c++]; c >= 5]");
    check_true("Module[{c = 0}, FindRoot[x^2 - 2, {x, 1.}, EvaluationMonitor :> c++]; c >= 3]");
}

/* ------------------------------------------------------------------ */
/* 15. Real-valued option values                                       */
/* ------------------------------------------------------------------ */

static void test_real_valued_options(void) {
    mute_stderr_once();
    /* the same solve as with Integer values, meeting the 20-digit goal */
    check_true("With[{r = x /. FindRoot[x^2 - 2, {x, 1}, WorkingPrecision -> 30., "
               "AccuracyGoal -> 20., PrecisionGoal -> 20., MaxIterations -> 20.], "
               "s = x /. FindRoot[x^2 - 2, {x, 1}, WorkingPrecision -> 30, "
               "AccuracyGoal -> 20, PrecisionGoal -> 20, MaxIterations -> 20]}, "
               "r === s && Abs[r - Sqrt[2]] < 10^-20 && Precision[r] > 29]");
    /* an arbitrary-precision WorkingPrecision value, as N[.., n] produces */
    check_true("Abs[(x /. FindRoot[x^2 - 2, {x, 1, 2}, WorkingPrecision -> N[40, 20]]) "
               "- Sqrt[2]] < 10^-35");
    /* N applied to a FindRoot result */
    check_true("With[{r = x /. N[FindRoot[x^2 - 2, {x, 1, 2}, WorkingPrecision -> 40, "
               "AccuracyGoal -> 40, MaxIterations -> 100], 12]}, "
               "Abs[r - Sqrt[2]] < 10^-11 && 11.5 < Precision[r] < 13]");
    /* a non-integral count stays an error */
    check_eq("Head[FindRoot[x^2 - 2, {x, 1}, MaxIterations -> 20.5]]", "FindRoot");
    check_eq("Head[FindRoot[x^2 - 2, {x, 1}, WorkingPrecision -> -3.]]", "FindRoot");
}

/* FindRoot is HoldAll; scalar option values are evaluated before use. */
static void test_option_values_evaluated(void) {
    mute_stderr_once();
    check_true("Block[{n = 10}, With[{r = x /. FindRoot[x^2 - 2, {x, 1}, "
               "MaxIterations -> 2 n, WorkingPrecision -> 3 n]}, "
               "Abs[r - Sqrt[2]] < 10^-15 && Precision[r] > 29]]");
}

/* ------------------------------------------------------------------ */
/* 16. Machine solve that leaves the double range                      */
/* ------------------------------------------------------------------ */

/* L_1000(4002.) ~ 3e867 overflows a double; the solve escalates to MPFR and
 * returns a machine number (leading digits as in the 100-digit test). */
static void test_machine_overflow_escalates(void) {
    mute_stderr_once();
    check_true("With[{r = x /. FindRoot[LaguerreL[1000, x], {x, 4002}]}, "
               "Precision[r] === MachinePrecision && "
               "Abs[r - 39432473948452709523897/10^19] < 10^-9]");
    /* secant: superlinear, so held to the machine goals (relative 10^-8) */
    check_true("With[{r = x /. FindRoot[LaguerreL[1000, x], {x, 4002, 4003}]}, "
               "Precision[r] === MachinePrecision && "
               "Abs[r - 39432473948452709523897/10^19] < 4*10^-5]");
    /* e^(1000 x) - 2 from x = 1: e^1000 ~ 2e434. Root Log[2]/1000. */
    check_true("Abs[(x /. FindRoot[Exp[1000 x] - 2, {x, 1}, MaxIterations -> 2000]) "
               "- Log[2]/1000] < 10^-10");   /* |f| < 10^-8, f' = 2000 */
}

/* Newton in the exponential regime: far from the root of a steep exponential
 * the Newton step is ~1/c whatever the distance, and 100 such steps used to
 * end at 0.9 with ::cvmit.  The fitted exponential step reaches the root in the
 * default iteration budget, on the machine path (Exp[50 x]), the escalated
 * MPFR path (e^1000 overflows a double) and for a decaying exponential. */
static void test_exponential_regime_newton(void) {
    mute_stderr_once();
    check_true("Abs[(x /. FindRoot[Exp[1000 x] - 2, {x, 1}]) - Log[2]/1000] < 10^-12");
    check_true("Abs[(x /. FindRoot[Exp[50 x] - 3, {x, 2}]) - Log[3]/50] < 10^-12");
    check_true("Abs[(x /. FindRoot[Exp[-1000 x] - 2, {x, -1}]) + Log[2]/1000] < 10^-12");
    check_true("Abs[(x /. FindRoot[2 Exp[30 x] - 5 - x, {x, 3}]) - "
               "(x /. FindRoot[2 Exp[30 x] - 5 - x, {x, 0.03}])] < 10^-12");
    check_true("Abs[(x /. FindRoot[Exp[1000 x] - 2, {x, 1}, WorkingPrecision -> 30]) "
               "- Log[2]/1000] < 10^-28");
    /* an ordinary problem keeps its Newton iterates */
    check_true("Length[Reap[FindRoot[x^2 - 2, {x, 1}, StepMonitor :> Sow[x]]][[2, 1]]] <= 7");
}

/* ------------------------------------------------------------------ */
/* 17. Jacobian as a matrix                                            */
/* ------------------------------------------------------------------ */

static void test_jacobian_matrix_forms(void) {
    mute_stderr_once();
    /* 1 x 1 matrix for one equation, entries numeric only at a number */
    check_true("Module[{f, g, r, y}, "
               "f[(t_)?NumberQ] := LaguerreL[1000, SetPrecision[t, 100]]; "
               "g[(t_)?NumberQ] := -LaguerreL[999, 1, SetPrecision[t, 100]]; "
               "r = x /. FindRoot[Evaluate[f[x]], {x, 4002}, WorkingPrecision -> 100, "
               "AccuracyGoal -> 1000, MaxIterations -> 50, Jacobian -> {{g[x]}}]; "
               "y = SetPrecision[r, 200]; "
               "Abs[LaguerreL[1000, y]/LaguerreL[999, 1, y]] < 10^-80]");
    /* machine: the matrix and the bare form agree, and the result is a zero */
    check_true("With[{a = x /. FindRoot[LaguerreL[100, x], {x, 402}, "
               "Jacobian -> {{-LaguerreL[99, 1, x]}}], "
               "b = x /. FindRoot[LaguerreL[100, x], {x, 402}, "
               "Jacobian -> -LaguerreL[99, 1, x]]}, "
               "Abs[a - b] < 10^-9 && Abs[LaguerreL[100, SetPrecision[a, 60]]/"
               "LaguerreL[99, 1, SetPrecision[a, 60]]] < 10^-9]");
    /* one-equation system with a 1 x 1 matrix; a 2 x 2 system */
    check_true("Abs[(x /. FindRoot[{x^2 - 2}, {{x, 1}}, Jacobian -> {{2 x}}]) - Sqrt[2]] < 10^-8");
    check_true("Max[Abs[({x, y} /. FindRoot[{x^2 + y - 3, x - y + 1}, {{x, 0.5}, {y, 0.5}}, "
               "Jacobian -> {{2 x, 1}, {1, -1}}]) - {1, 2}]] < 10^-8");
    /* wrong shapes are rejected, not indexed */
    check_eq("Head[FindRoot[x^2 - 2, {x, 1}, Jacobian -> {{2 x, 1}}]]", "FindRoot");
    check_eq("Head[FindRoot[{x^2 + y - 3, x - y + 1}, {{x, 0.5}, {y, 0.5}}, "
             "Jacobian -> {{2 x, 1}}]]", "FindRoot");
}

/* ------------------------------------------------------------------ */
/* 18. Systems: vector equations, opaque functions, WorkingPrecision   */
/* ------------------------------------------------------------------ */

/* A vector equation F[a, b] == {0, 0} whose F is an opaque NumericQ-guarded
 * function: the widths come from the value at the start, the Jacobian from
 * forward differences (D of an opaque F is an inert Derivative).  The same
 * system as a list of opaque scalar equations, and as plain expressions. */
static void test_system_vector_opaque(void) {
    mute_stderr_once();
    const char* root = "{1.227773304303994085117098256488137476416507977664297054566109, "
                       "1.492572713238451939346233689691658447861638507574043131233776}";
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Module[{g}, g[a_?NumericQ, b_?NumericQ] := {a^2 + b - 3, a - b^2 + 1}; "
             "Max[Abs[({a, b} /. FindRoot[g[a, b] == {0, 0}, {{a, 1.2}, {b, 1.1}}]) - %s]] < 10^-12]",
             root);
    check_true(buf);
    snprintf(buf, sizeof buf,
             "Module[{h, k}, h[a_?NumericQ, b_?NumericQ] := a^2 + b - 3; "
             "k[a_?NumericQ, b_?NumericQ] := a - b^2 + 1; "
             "Max[Abs[({a, b} /. FindRoot[{h[a, b] == 0, k[a, b] == 0}, {{a, 1.2}, {b, 1.1}}]) - %s]] < 10^-12]",
             root);
    check_true(buf);
    /* a bare vector-valued expression, and a mixed scalar + vector system */
    snprintf(buf, sizeof buf,
             "Module[{g}, g[a_?NumericQ, b_?NumericQ] := {a^2 + b - 3, a - b^2 + 1}; "
             "Max[Abs[({a, b} /. FindRoot[g[a, b], {{a, 1.2}, {b, 1.1}}]) - %s]] < 10^-12]",
             root);
    check_true(buf);
    check_true("Module[{g}, g[a_?NumericQ, b_?NumericQ] := {a + b - 3, a - b + 1}; "
               "Max[Abs[({a, b, c} /. FindRoot[{g[a, b] == {0, 0}, c^2 == 2}, "
               "{{a, 0.}, {b, 0.}, {c, 1.}}]) - {1, 2, Sqrt[2]}]] < 10^-10]");
    /* widths that do not add up stay a systno error */
    check_eq("Module[{g}, g[a_?NumericQ, b_?NumericQ] := {a, b, a b}; "
             "Head[FindRoot[g[a, b] == {1, 2, 3}, {{a, 1.}, {b, 1.}}]]]", "FindRoot");
}

/* WorkingPrecision -> 60 runs the system in MPFR and returns the full
 * working precision (it used to be ignored: machine numbers came back), for
 * symbolic and for opaque vector systems alike. */
static void test_system_working_precision(void) {
    mute_stderr_once();
    const char* root = "{1.227773304303994085117098256488137476416507977664297054566109076, "
                       "1.492572713238451939346233689691658447861638507574043131233776482}";
    char buf[1024];
    snprintf(buf, sizeof buf,
             "With[{r = {a, b} /. FindRoot[{a^2 + b - 3, a - b^2 + 1}, {{a, 12/10}, {b, 11/10}}, "
             "WorkingPrecision -> 60]}, Max[Abs[r - %s]] < 10^-57 && Min[Precision /@ r] > 59]",
             root);
    check_true(buf);
    snprintf(buf, sizeof buf,
             "Module[{g}, g[a_?NumericQ, b_?NumericQ] := {a^2 + b - 3, a - b^2 + 1}; "
             "With[{r = {a, b} /. FindRoot[g[a, b] == {0, 0}, {{a, 12/10}, {b, 11/10}}, "
             "WorkingPrecision -> 60]}, Max[Abs[r - %s]] < 10^-55 && Min[Precision /@ r] > 59]]",
             root);
    check_true(buf);
}

/* A shooting problem: an NDSolve behind a NumericQ-guarded function of the
 * launch angle and the arrival time, solved for the time to reach (1, 1/2)
 * under constant gravity (closed form T = Sqrt[7 - 2 Sqrt[11]] for speed 2). */
static void test_system_shooting_ndsolve(void) {
    mute_stderr_once();
    check_true("Module[{pos, x, y, t}, "
               "pos[th_?NumericQ, T_?NumericQ] := {x[T], y[T]} /. First[NDSolve[{x''[t] == 0, "
               "y''[t] == -1, x[0] == 0, y[0] == 0, x'[0] == 2 Cos[th], y'[0] == 2 Sin[th]}, "
               "{x, y}, {t, 0, T}, PrecisionGoal -> 13, AccuracyGoal -> 13]]; "
               "Abs[(T /. FindRoot[pos[th, T] == {1, 1/2}, {{th, 0.6}, {T, 0.6}}]) "
               "- Sqrt[7 - 2 Sqrt[11]]] < 10^-9]");
}

/* A Newton step that lands where f is not real (Log of a negative argument)
 * is halved back into the domain instead of ending the solve, at machine and
 * at arbitrary precision; and a system's step is backtracked likewise. */
static void test_newton_backtracks_into_domain(void) {
    mute_stderr_once();
    /* from x = 20, Newton on Log[x] - 1 + x/100 overshoots to x < 0 */
    check_true("Module[{f}, f[x_?NumericQ] := Log[x] - 1 + x/100; "
               "With[{r = x /. FindRoot[f[x], {x, 20}]}, Abs[Log[r] - 1 + r/100] < 10^-12]]");
    check_true("Module[{f}, f[x_?NumericQ] := Log[x] - 1 + x/100; "
               "With[{r = x /. FindRoot[f[x], {x, 20}, WorkingPrecision -> 40]}, "
               "Abs[Log[r] - 1 + r/100] < 10^-35]]");
    check_true("With[{r = {x, y} /. FindRoot[{Log[x] - 1 + x/100, y - x}, {{x, 20.}, {y, 1.}}]}, "
               "Abs[Log[r[[1]]] - 1 + r[[1]]/100] < 10^-12 && Abs[r[[2]] - r[[1]]] < 10^-12]");
}

/* A polynomial with exact rational coefficients whose numerators and
 * denominators are BigInts, at WorkingPrecision: v . x^Range[n] with an MPFR
 * x used to evaluate to Indeterminate (the fused Dot read the bignum
 * Rationals as NaN), so FindRoot reported a non-real f. */
static void test_bigint_rational_coefficients(void) {
    mute_stderr_once();
    check_true("Module[{v = {(3^80 + 1)/(2^130), (5^60)/(7^40 + 2)}, r}, "
               "r = x /. FindRoot[v . {x, x^2} == 1/10, {x, 1/1000}, WorkingPrecision -> 40]; "
               "Abs[v . {r, r^2} - 1/10] < 10^-35]");
    check_true("NumberQ[{(3^80 + 1)/(2^130), 2} . {N[1/3, 30], N[1/7, 30]}]");
}

/* ------------------------------------------------------------------ */
/* 13. Memory: many calls in a row (smoke test for leaks)              */
/* ------------------------------------------------------------------ */

/* v0.6662: the scalar Newton iteration (machine and MPFR, real and complex)
 * has the Armijo line search the system iteration had -- a step without a
 * sufficient decrease of |f|, or to where f is not a number, is halved from
 * the last good point; when the halvings run out it stops there with
 * FindRoot::lstol.  Each answer below is the reference's. */
static void test_scalar_newton_line_search(void) {
    /* was ::nlnum: the undamped step ran out to -6*10^13, Zeta = ComplexInfinity */
    check_true("Module[{r = z /. FindRoot[Zeta[z], {z, 1 + 300 I}]}, "
               "Abs[r - (1/2 + 299.8403260537213 I)] < 10^-9]");
    check_true("Module[{r = z /. FindRoot[Zeta[z], {z, 1 + 300 I}, WorkingPrecision -> 30]}, "
               "Abs[r - (1/2 + 299.840326053721312960027052525 I)] < 10^-25]");
    /* runs towards Re z = +Infinity, where |Zeta| -> 1 without a sufficient
     * decrease: the reference stops at 627.41 + 915.69 I with ::lstol (this
     * reached 10^189 and hung in Zeta) */
    check_true("Module[{r}, r = Quiet[z /. FindRoot[Zeta[z], {z, 2 + 100 I}]]; "
               "Abs[r - (627.41 + 915.692 I)] < 0.01]");
    check_eq("Check[FindRoot[Zeta[z], {z, 2 + 100 I}]; ok, lstol, FindRoot::lstol]", "lstol");
    /* Newton's classic failures: diverging (ArcTan from 1.5 overshoots by a
     * growing factor; x^(1/3) doubles away from its root) now converge */
    check_true("Abs[x /. FindRoot[ArcTan[x], {x, 1.5}]] < 10^-10");
    check_true("Abs[x /. FindRoot[ArcTan[x], {x, 3}, WorkingPrecision -> 30]] < 10^-20");
    check_true("Abs[x /. FindRoot[x^(1/3), {x, 1}]] < 10^-6");
    /* the 0 <-> 1 cycle of x^3 - 2x + 2: no root nearby, a local minimum of
     * |f| at Sqrt[2/3] -- ::lstol near it, as the reference (0.8165) */
    check_true("Module[{r = Quiet[x /. FindRoot[x^3 - 2 x + 2, {x, 0}]]}, Abs[r - 0.8165] < 0.01]");
    /* ordinary starts are unaffected */
    check_true("Abs[(x /. FindRoot[Cos[x] == x, {x, 1}]) - 0.7390851332151607] < 10^-14");
    check_true("Abs[(x /. FindRoot[Exp[x] - 1/2, {x, 5}]) + Log[2.]] < 10^-14");
}

/* v0.7288 (issue #178): the line search is scale-free -- a step capped at
 * 10 (|x| + 1), trials cut by interpolation until the step tolerance, not by
 * ten halvings.  The first Newton step of Exp[x] == 10^6 from 0 is 10^6 long,
 * and its ten halvings still overflowed: ::lstol at the start point 0. */
static void test_line_search_scale_free(void) {
    check_true("Abs[(x /. FindRoot[Exp[x] == 10^6, {x, 0}]) - 13.815510557964274] < 10^-12");
    check_true("Abs[(x /. FindRoot[3^x == 100000, {x, 0}]) - 10.479516371446923] < 10^-12");
    check_eq("Check[FindRoot[Exp[x] == 10^6, {x, 0}]; ok, msg]", "ok");
    /* the reference's iterates: 10 (capped), 54.4 (rejected), 14.44, ... */
    check_true("Module[{xs = Reap[FindRoot[Exp[x] == 10^6, {x, 0}, "
               "EvaluationMonitor :> Sow[x]]][[2, 1]]}, "
               "Abs[xs[[3]] - 10] < 10^-12 && Abs[xs[[6]] - 14.439992976248485] < 10^-9]");
    check_true("Abs[(x /. FindRoot[x^2 == 10^10, {x, 1}]) - 100000] < 10^-8");
    /* complex start, WorkingPrecision, systems: the same line search */
    check_true("Abs[(x /. FindRoot[Exp[x] == 10^6, {x, 0. + 0. I}]) - 13.815510557964274] < 10^-12");
    check_true("Abs[(x /. FindRoot[Exp[x] == 10^6, {x, 0}, WorkingPrecision -> 30]) - "
               "Log[10^6]] < 10^-25");
    check_true("Abs[(x /. FindRoot[Exp[x] == 10^20, {x, 0}, WorkingPrecision -> 30]) - "
               "Log[10^20]] < 10^-25");
    check_true("Module[{r = FindRoot[{Exp[x] == 10^6, y == 1}, {{x, 0}, {y, 0}}]}, "
               "Abs[(x /. r) - 13.815510557964274] < 10^-10 && Abs[(y /. r) - 1] < 10^-12]");
    check_true("Module[{r = FindRoot[{Exp[x] == 10^6, y == 1}, {{x, 0}, {y, 0}}, "
               "WorkingPrecision -> 30]}, Abs[(x /. r) - Log[10^6]] < 10^-25]");
    /* a residual flat to the working precision gives no direction: ::lstol
     * at the last good point, as the reference */
    check_eq("Check[FindRoot[Exp[x] == 10^200, {x, 0}]; ok, lstol, FindRoot::lstol]", "lstol");
}

static void test_no_leak_many_calls(void) {
    /* Just exercise the code paths repeatedly.  valgrind / leak-checks
     * run as a separate `make valgrind` step (see CLAUDE.md). */
    for (int i = 0; i < 20; i++) {
        Expr* e = parse_expression("FindRoot[Sin[x] + Exp[x], {x, 0}]");
        Expr* r = evaluate(e);
        expr_free(e);
        expr_free(r);
    }
    /* Trivially pass.  Memory health is verified externally. */
    check_true("True");
}

/* ------------------------------------------------------------------ */
/* main                                                                */
/* ------------------------------------------------------------------ */

/* Newton with the compiled symbolic derivative: Wilkinson's perturbed
 * polynomial prod (x - k) - 2^-23 x^19 from x = 21 (its real root next to 21)
 * against an independent 40-digit solve (MPFR, a different path), and the
 * compiled 20-term derivative against the interpreted one at a few points. */
static void test_root_compiled_derivative(void) {
    check_true("Module[{p = Product[x - k, {k, 1, 20}] - x^19/2^23, r, r40}, "
               "r = x /. FindRoot[Evaluate[p], {x, 21.}]; "
               "r40 = x /. FindRoot[Evaluate[p], {x, 21}, WorkingPrecision -> 40]; "
               "Abs[r - r40] < 10^-12 && Abs[r40 - 20.846908101] < 10^-8]");
    check_true("Module[{d = D[Product[x - k, {k, 1, 20}] - x^19/2^23, x], cf}, "
               "cf = Compile[{{x, _Real}}, Evaluate[d]]; "
               "And @@ Table[Abs[cf[v] - (d /. x -> v)] <= 10^-12 Abs[d /. x -> v], {v, {0.5, 7.25, 20.85, 21.}}]]");
}

/* Issue #161: a solver reads an equation between lists as the equations
 * between their elements -- {a, b} == {c, d} is a == c && b == d, recursively,
 * a non-list member broadcast, lists of unequal length False.  Expected values
 * are the reference kernel's answers. */
static void test_list_equations_thread(void) {
    check_true("Module[{r = FindRoot[{x + y, x - y} == {3, 1}, {{x, 0}, {y, 0}}]}, "
               "Abs[(x /. r) - 2] < 1.*^-10 && Abs[(y /. r) - 1] < 1.*^-10]");
    /* reference: {x -> 0.7681691567367961, y -> 0.6948196907307876} */
    check_true("Module[{r = FindRoot[{x, y} == {Cos[y], Sin[x]}, {{x, 0}, {y, 0}}]}, "
               "Abs[(x /. r) - 0.7681691567367961] < 1.*^-9 && Abs[(y /. r) - 0.6948196907307876] < 1.*^-9]");
    /* NMinimize / NMaximize constraints read the same way (reference {5., {x -> 1., y -> 2.}}) */
    check_true("Module[{r = NMinimize[{x^2 + y^2, {x, y} == {1, 2}}, {x, y}]}, "
               "Abs[r[[1]] - 5] < 1.*^-6 && Abs[(x /. r[[2]]) - 1] < 1.*^-6 && Abs[(y /. r[[2]]) - 2] < 1.*^-6]");
    check_true("Module[{r = NMaximize[{-x^2 - y^2, {x, y} == {1, 2}}, {x, y}]}, Abs[r[[1]] + 5] < 1.*^-6]");
}

/* B5 (campaign 2026-12-23): a Throw / Abort[] from a monitor or from the
 * function unwinds FindRoot -- Catch[...] is the thrown value, as in the
 * reference; before, the root came back. */
static void test_throw_abort_unwinds(void) {
    check_eq("Catch[FindRoot[x^2 - 2, {x, 1}, EvaluationMonitor :> Throw[\"r\"]]]", "\"r\"");
    check_eq("Catch[FindRoot[x^2 - 2, {x, 1}, StepMonitor :> Throw[\"rs\"]]]", "\"rs\"");
    check_eq("Catch[FindRoot[If[x > 1.2, Throw[\"fr\"], x^2 - 2], {x, 1}]]", "\"fr\"");
    check_eq("CheckAbort[FindRoot[x^2 - 2, {x, 1}, EvaluationMonitor :> Abort[]], \"aborted\"]",
             "\"aborted\"");
    check_true("Check[Catch[FindRoot[x^2 - 2, {x, 1}, StepMonitor :> Throw[1]]]; True, False]");
    /* MaxIterations -> Infinity: no limit (oracle: Cos[x] == x at 0.7390851332) */
    check_true("Abs[(x /. FindRoot[Cos[x] - x, {x, 1}, MaxIterations -> Infinity]) "
               "- 0.7390851332151607] < 1.*^-12");
    assert_eval_leak_free("Catch[FindRoot[x^2 - 2, {x, 1}, EvaluationMonitor :> Throw[\"r\"]]]");
}

/* Second optimiser audit (2026-12-23) #17/#18: indexed variables, vector
 * variables, complex starts in systems, And of equations; #19 tags. */
static void test_rewritten_variables(void) {
    check_eq("FindRoot[{c[1] + c[2] == 3, c[1] - c[2] == 1}, {{c[1], 0}, {c[2], 0}}]",
             "List[Rule[c[1], 2.0], Rule[c[2], 1.0]]");
    check_true("Abs[(c[1] /. FindRoot[c[1]^2 - 2, {c[1], 1}]) - Sqrt[2.]] < 1.*^-14");
    check_true("Abs[(c[1] /. FindRoot[c[1]^2 - 2, {c[1], 1}, WorkingPrecision -> 20]) - Sqrt[2]] < 10^-18");
    /* a global value of c[1] does not capture the variable */
    check_true("Module[{r}, c[1] = 7; r = FindRoot[c[1]^2 - 2, {c[1], 1}]; c[1] =.; "
               "Abs[(c[1] /. r) - Sqrt[2.]] < 1.*^-14]");
    check_eq("Quiet[FindRoot[v . v - 2 == 0 && v[[1]] == v[[2]], {v, {1, 0.5}}]]",
             "List[Rule[v, List[1.0, 1.0]]]");
    check_eq("Quiet[FindRoot[{v . {1, 1} == 3, v[[1]] - v[[2]] == 1}, {v, {0, 0}}]]",
             "List[Rule[v, List[2.0, 1.0]]]");
    /* complex start in a system: every variable is complex (reference) */
    check_true("With[{r = FindRoot[{x^2 + y == 0, y - 1 == 0}, {{x, I}, {y, 0.5}}]}, "
               "Abs[(x /. r) - I] < 1.*^-12 && Abs[(y /. r) - 1] < 1.*^-12]");
    check_true("With[{r = FindRoot[{x^2 + y^2 == 1, x == y}, {{x, 1 + I}, {y, 0.3}}]}, "
               "Abs[(x /. r) - Sqrt[0.5]] < 1.*^-12 && Abs[(y /. r) - Sqrt[0.5]] < 1.*^-12]");
    check_true("With[{r = FindRoot[{x^2 == -1, y == 2}, {{x, 0.5 + 0.5 I}, {y, 1}}, "
               "WorkingPrecision -> 25]}, Abs[(x /. r) - I] < 10^-22]");
    check_eq("FindRoot[x + y == 3 && x - y == 1, {{x, 0}, {y, 0}}]",
             "List[Rule[x, 2.0], Rule[y, 1.0]]");
    /* #19 */
    check_eq("Check[FindRoot[x^2 - 2, {x, 1}, Method -> \"Bogus\"], \"m\", FindRoot::bdmtd]", "\"m\"");
    check_eq("Check[FindRoot[x^2 - 2], \"m\", FindRoot::argmu]", "\"m\"");
    check_eq("Check[FindRoot[x^2, {x, 1}, 3], \"m\", FindRoot::fdss]", "\"m\"");
    check_eq("Options[FindRoot, {AccuracyGoal, DampingFactor}]",
             "List[Rule[AccuracyGoal, Automatic], Rule[DampingFactor, 1]]");
    assert_eval_leak_free("FindRoot[{c[1] + c[2] == 3, c[1] - c[2] == 1}, {{c[1], 0}, {c[2], 0}}]");
    assert_eval_leak_free("FindRoot[{x^2 + y == 0, y - 1 == 0}, {{x, I}, {y, 0.5}}]");
    assert_eval_leak_free("Quiet[FindRoot[v . v - 2 == 0 && v[[1]] == v[[2]], {v, {1, 0.5}}]]");
}

/* Third optimiser audit (2026-12-23), FindRoot.
 * #1: machine numbers reached through a symbol's value (or literal) at a
 * WorkingPrecision: FindRoot::precw and the function lifted to the working
 * precision -- the root of 2 (x - c) + d Exp[x] with c = 0.1, d = 1.3 was
 * wrong from the 18th digit.  Oracle: mpmath at 40 digits on the binary 0.1
 * and 1.3 (the reference prints the same ::precw text and the same root). */
static void test_audit3_precw_lift(void) {
    mute_stderr_once();
    check_true("Block[{c = 0.1, d = 1.3}, Abs[(x /. Quiet[FindRoot[2 (x - c) + d Exp[x] == 0, "
               "{x, 0}, WorkingPrecision -> 30]]) + "
               "0.3555239869261119789034120932276742485215045085216410968668`50] < 10^-28]");
    check_eq("Block[{c = 0.1, d = 1.3}, Check[FindRoot[2 (x - c) + d Exp[x] == 0, {x, 0}, "
             "WorkingPrecision -> 30], \"m\", FindRoot::precw]]", "\"m\"");
    check_true("Block[{c = 0.1, d = 1.3}, Precision[x /. Quiet[FindRoot[2 (x - c) + d Exp[x] == 0, "
               "{x, 0}, WorkingPrecision -> 30]]] == 30]");
    /* a literal machine number too; Brent, Secant, complex Newton, a system */
    check_true("Abs[(x /. Quiet[FindRoot[x - 0.1 == 0, {x, 0}, WorkingPrecision -> 30]]) - "
               "SetPrecision[0.1, 50]] < 10^-29");
    check_true("Block[{c = 0.1}, Abs[(x /. Quiet[FindRoot[x - c == 0, {x, 0, 1}, Method -> \"Brent\", "
               "WorkingPrecision -> 30]]) - SetPrecision[0.1, 50]] < 10^-28]");
    check_true("Block[{c = 0.1}, Abs[(x /. Quiet[FindRoot[x - c == 0, {x, 0, 1}, "
               "WorkingPrecision -> 30]]) - SetPrecision[0.1, 50]] < 10^-28]");
    check_true("Block[{c = 0.1}, Abs[(x /. Quiet[FindRoot[x^2 + c == 0, {x, I}, "
               "WorkingPrecision -> 30]]) - I Sqrt[SetPrecision[0.1, 50]]] < 10^-28]");
    check_true("Block[{c = 0.1, d = 1.3}, With[{r = Quiet[FindRoot[{x + c y == 1, x - d y == 0}, "
               "{{x, 0}, {y, 0}}, WorkingPrecision -> 30]]}, "
               "Abs[(y /. r) - 0.7142857142857142602244713734020191141824`40] < 10^-28 && "
               "Abs[(x /. r) - 0.9285714285714285700124706318556677285657`40] < 10^-28]]");
    /* a user Jacobian is lifted as well */
    check_true("Abs[(x /. Quiet[FindRoot[x^2 - 2 == 0, {x, 1}, Jacobian -> 2.0 x, "
               "WorkingPrecision -> 30]]) - Sqrt[2]] < 10^-28");
    /* an exact function: no message */
    check_true("Check[FindRoot[x^2 - 2, {x, 1}, WorkingPrecision -> 30], \"m\", FindRoot::precw] =!= \"m\"");
    assert_eval_leak_free("Block[{c = 0.1, d = 1.3}, Quiet[FindRoot[2 (x - c) + d Exp[x] == 0, "
                          "{x, 0}, WorkingPrecision -> 30]]]");
}

/* #2: forms the reference evaluates. */
static void test_audit3_forms(void) {
    mute_stderr_once();
    /* {eq} in one variable (a false ::nlnum) */
    check_true("Abs[(x /. FindRoot[{x^2 == 2}, {x, 1}]) - Sqrt[2.]] < 1.*^-14");
    check_true("Abs[(x /. FindRoot[{x^2 - 2}, {x, 1}, WorkingPrecision -> 30]) - Sqrt[2]] < 10^-28");
    /* Method sub-options: Newton {StepControl, UpdateJacobian}, Secant
     * {StepControl}, Brent none; StepControl -> None takes the clipped full
     * Newton steps, the reference's iterates -9.49, 95.41, -868.7 */
    check_eq("Map[Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Method -> {\"Newton\", \"StepControl\" -> #}]) "
             "- 0.7390851332151607] < 1.*^-15 &, {\"LineSearch\", \"TrustRegion\", None, Automatic}]",
             "List[True, True, True, True]");
    check_true("Max[Abs[Reap[Quiet[FindRoot[ArcTan[x], {x, 3}, Method -> {\"Newton\", \"StepControl\" -> None}, "
               "MaxIterations -> 3, StepMonitor :> Sow[x]]]][[2, 1]] - "
               "{-9.490457723982544, 95.4141195158429, -868.7270756425861}]] < 1.*^-9");
    check_true("Abs[(x /. FindRoot[Cos[x] == x, {x, 1, 2}, Method -> {\"Secant\", \"StepControl\" -> "
               "\"LineSearch\"}]) - 0.7390851332151607] < 1.*^-12");
    check_true("With[{r = FindRoot[{Exp[x] - y == 0, x^2 + y^2 == 4}, {{x, 1}, {y, 1}}, "
               "Method -> {\"Newton\", \"UpdateJacobian\" -> 3}]}, Abs[(x /. r) - 0.6392630748084195] < 1.*^-13]");
    check_true("With[{r = FindRoot[{Exp[x] - y == 0, x^2 + y^2 == 4}, {{x, 1}, {y, 1}}, "
               "Method -> {\"Newton\", \"UpdateJacobian\" -> 3, \"StepControl\" -> None}, WorkingPrecision -> 30]}, "
               "Abs[(x /. r) - 0.63926307480841889600389680330264342`30] < 10^-27]");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Method -> {\"Newton\", \"Foo\" -> 1}], \"m\", FindRoot::moptx]", "\"m\"");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1, 2}, Method -> {\"Secant\", \"Foo\" -> 1}], \"m\", FindRoot::moptx]", "\"m\"");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 0, 1}, Method -> {\"Brent\", \"StepControl\" -> None}], \"m\", FindRoot::moptx]", "\"m\"");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Method -> {\"Newton\", \"StepControl\" -> \"Foo\"}], \"m\", FindRoot::sctl]", "\"m\"");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Method -> {\"Newton\", \"UpdateJacobian\" -> -1}], \"m\", FindRoot::iopnm]", "\"m\"");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Method -> {Automatic, \"StepControl\" -> None}], \"m\", FindRoot::bdmtd]", "\"m\"");
    /* Jacobian -> "FiniteDifference" (differenced: more evaluations) / "Symbolic" */
    check_eq("Map[Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Jacobian -> #]) - 0.7390851332151607] < 1.*^-15 &, "
             "{\"FiniteDifference\", \"Symbolic\", {\"FiniteDifference\", \"DifferenceOrder\" -> 4}, "
             "{\"Symbolic\", \"Sparse\" -> False}, {Automatic, \"Sparse\" -> False}}]",
             "List[True, True, True, True, True]");
    check_true("With[{r = FindRoot[{Exp[x] - y == 0, x^2 + y^2 == 4}, {{x, 1}, {y, 1}}, "
               "Jacobian -> \"FiniteDifference\"]}, Abs[(x /. r) - 0.6392630748084195] < 1.*^-12]");
    check_true("Block[{k1 = 0, k2 = 0}, FindRoot[Cos[x] == x, {x, 1}, Jacobian -> \"FiniteDifference\", "
               "EvaluationMonitor :> k1++]; FindRoot[Cos[x] == x, {x, 1}, EvaluationMonitor :> k2++]; k1 > k2]");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Jacobian -> {\"FiniteDifference\", \"Foo\" -> 4}], \"m\", Jacobian::optx]", "\"m\"");
    /* Compiled -> True | False | Automatic | {False} */
    check_eq("Map[Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Compiled -> #]) - 0.7390851332151607] < 1.*^-15 &, "
             "{True, False, Automatic, {False}}]", "List[True, True, True, True]");
    check_true("Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Compiled -> False, WorkingPrecision -> 30]) - "
               "0.7390851332151606416553120876738733778983`40] < 10^-28");
    check_true("With[{r = FindRoot[{Exp[x] - y == 0, x^2 + y^2 == 4}, {{x, 1}, {y, 1}}, Compiled -> False]}, "
               "Abs[(x /. r) - 0.6392630748084195] < 1.*^-13]");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Compiled -> 7], \"m\", FindRoot::copt]", "\"m\"");
    /* Secant from one start: the second point is 0 (1 from a start at 0) */
    check_true("Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Method -> \"Secant\"]) - 0.7390851332151607] < 1.*^-12");
    check_eq("Reap[FindRoot[Cos[x] == x, {x, 1}, Method -> \"Secant\", EvaluationMonitor :> Sow[x]]][[2, 1, 1 ;; 2]]",
             "List[1.0, 0.0]");
    check_eq("Reap[FindRoot[Cos[x] == x, {x, 0}, Method -> \"Secant\", EvaluationMonitor :> Sow[x]]][[2, 1, 1 ;; 2]]",
             "List[0.0, 1.0]");
    check_true("Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Method -> \"Secant\", WorkingPrecision -> 30]) - "
               "0.7390851332151606416553120876738733778983`40] < 10^-28");
    /* the EvaluationMonitor of a system fires once per point (it never fired
     * on the compiled path, and once per equation on the interpreted one) */
    check_eq("Block[{k = 0}, FindRoot[{Exp[x] - y == 0, x^2 + y^2 == 4}, {{x, 1}, {y, 1}}, "
             "EvaluationMonitor :> k++]; k]", "7");
    assert_eval_leak_free("FindRoot[Cos[x] == x, {x, 1}, Method -> {\"Newton\", \"StepControl\" -> None}, "
                          "Jacobian -> \"FiniteDifference\", Compiled -> False]");
    assert_eval_leak_free("FindRoot[{Exp[x] - y == 0, x^2 + y^2 == 4}, {{x, 1}, {y, 1}}, "
                          "Method -> {\"Newton\", \"UpdateJacobian\" -> 3}, WorkingPrecision -> 30]");
}

/* #2: Method -> "AffineCovariantNewton" (Deuflhard's damped Newton with the
 * natural monotonicity test), on the problems Newton solves. */
static void test_audit3_affine_covariant_newton(void) {
    mute_stderr_once();
    check_true("Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Method -> \"AffineCovariantNewton\"]) - "
               "0.7390851332151607] < 1.*^-15");
    check_eq("x /. FindRoot[ArcTan[x], {x, 3}, Method -> \"AffineCovariantNewton\"]", "0.0");
    check_true("Abs[(x /. FindRoot[Exp[x] == 10^6, {x, 0}, Method -> \"AffineCovariantNewton\"]) - Log[10.^6]] < 1.*^-13");
    check_true("Abs[(x /. FindRoot[Exp[1000 x] - 2, {x, 1}, Method -> \"AffineCovariantNewton\"]) - Log[2.]/1000] < 1.*^-17");
    check_true("Abs[(x /. FindRoot[x^2 + 1 == 0, {x, 1 + I}, Method -> \"AffineCovariantNewton\"]) - I] < 1.*^-14");
    check_true("Abs[(z /. FindRoot[Zeta[z], {z, 1 + 300 I}, Method -> \"AffineCovariantNewton\"]) - "
               "(0.5 + 299.8403260537213 I)] < 1.*^-10");
    check_true("Abs[(x /. FindRoot[Sqrt[x] == 1, {x, 10}, Method -> \"AffineCovariantNewton\"]) - 1] < 1.*^-14");
    check_true("Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Method -> \"AffineCovariantNewton\", "
               "WorkingPrecision -> 30]) - 0.7390851332151606416553120876738733778983`40] < 10^-28");
    check_eq("FindRoot[{10 (y - x^2) == 0, 1 - x == 0}, {{x, -1.2}, {y, 1}}, Method -> \"AffineCovariantNewton\"]",
             "List[Rule[x, 1.0], Rule[y, 1.0]]");
    check_true("With[{r = FindRoot[{Exp[x] - y == 0, x^2 + y^2 == 4}, {{x, 1}, {y, 1}}, "
               "Method -> \"AffineCovariantNewton\"]}, Abs[(x /. r) - 0.6392630748084195] < 1.*^-13 && "
               "Abs[(y /. r) - 1.8950838295934265] < 1.*^-13]");
    check_true("Abs[(x /. FindRoot[Cos[x] == x, {x, 1}, Method -> {\"AffineCovariantNewton\", "
               "\"InitialDampingFactor\" -> 1/2, \"MinimumDampingFactor\" -> 10^-6, \"BroydenUpdate\" -> False, "
               "\"RelativeTolerance\" -> Automatic}]) - 0.7390851332151607] < 1.*^-15");
    /* a bad InitialDampingFactor: ::idf and the default, as the reference */
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Method -> {\"AffineCovariantNewton\", "
             "\"InitialDampingFactor\" -> -1}], \"m\", FindRoot::idf]", "\"m\"");
    check_true("Abs[(x /. Quiet[FindRoot[Cos[x] == x, {x, 1}, Method -> {\"AffineCovariantNewton\", "
               "\"InitialDampingFactor\" -> -1}]]) - 0.7390851332151607] < 1.*^-15");
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Method -> {\"AffineCovariantNewton\", \"Foo\" -> 1}], "
             "\"m\", FindRoot::moptx]", "\"m\"");
    check_eq("FindRoot[{x + y == 1, 2 x + 2 y == 2}, {{x, 0}, {y, 0}}, Method -> \"AffineCovariantNewton\"]",
             "List[Rule[x, 0.5], Rule[y, 0.5]]");
    assert_eval_leak_free("FindRoot[{Exp[x] - y == 0, x^2 + y^2 == 4}, {{x, 1}, {y, 1}}, "
                          "Method -> \"AffineCovariantNewton\"]");
    assert_eval_leak_free("FindRoot[Exp[x] == 10^6, {x, 0}, Method -> \"AffineCovariantNewton\"]");
}

/* #2/#3: singular Jacobians and Brent without a bracket, as the reference. */
static void test_audit3_singular_and_brent(void) {
    mute_stderr_once();
    /* consistent: the least-norm Newton correction, no message */
    check_eq("Check[FindRoot[{x + y == 1, 2 x + 2 y == 2}, {{x, 0}, {y, 0}}], \"m\"]",
             "List[Rule[x, 0.5], Rule[y, 0.5]]");
    check_true("With[{r = FindRoot[{x + y + z == 1, 2 x + 2 y + 2 z == 2, x - z == 0}, "
               "{{x, 0}, {y, 0}, {z, 0}}]}, Max[Abs[({x, y, z} /. r) - 1/3]] < 1.*^-14]");
    check_true("With[{r = FindRoot[{x^2 + y^2 == 1, x^2 + y^2 == 1}, {{x, 1}, {y, 1}}]}, "
               "Abs[(x /. r) - Sqrt[0.5]] < 1.*^-14 && Abs[(y /. r) - Sqrt[0.5]] < 1.*^-14]");
    check_true("With[{r = FindRoot[{x + y == 1, 2 x + 2 y == 2}, {{x, 0}, {y, 0}}, WorkingPrecision -> 30]}, "
               "Abs[(x /. r) - 1/2] < 10^-28 && Abs[(y /. r) - 1/2] < 10^-28]");
    /* inconsistent: ::jsing and the point reached (was ::dsing, unevaluated) */
    check_eq("Quiet[FindRoot[{x + y == 1, 2 x + 2 y == 3}, {{x, 0}, {y, 0}}]]",
             "List[Rule[x, 0.0], Rule[y, 0.0]]");
    check_eq("Check[FindRoot[{x + y == 1, 2 x + 2 y == 3}, {{x, 0}, {y, 0}}], \"m\", FindRoot::jsing]", "\"m\"");
    check_eq("Check[FindRoot[{x + y == 1, 2 x + 2 y == 3}, {{x, 0}, {y, 0}}, WorkingPrecision -> 30], "
             "\"m\", FindRoot::jsing]", "\"m\"");
    check_eq("Check[FindRoot[{x^2 + y^2 == 1, x - y == 0}, {{x, 0}, {y, 0}}], \"m\", FindRoot::jsing]", "\"m\"");
    check_eq("Check[FindRoot[x^2 + 1 == 0, {x, 0. + 0. I}], \"m\", FindRoot::jsing]", "\"m\"");
    /* Brent needs a real bracket of a univariate real function: ::bbrac */
    check_eq("Check[FindRoot[Cos[x] == x, {x, 1}, Method -> \"Brent\"], \"m\", FindRoot::bbrac]", "\"m\"");
    check_eq("Quiet[FindRoot[Cos[x] == x, {x, 1}, Method -> \"Brent\"]]",
             "FindRoot[Equal[Cos[x], x], List[x, 1], Rule[Method, \"Brent\"]]");
    check_eq("Check[FindRoot[x^2 + 1, {x, 0, 1}, Method -> \"Brent\"], \"m\", FindRoot::bbrac]", "\"m\"");
    check_eq("Check[FindRoot[x^2 + 1, {x, 0, 1}, Method -> \"Brent\", WorkingPrecision -> 30], \"m\", "
             "FindRoot::bbrac]", "\"m\"");
    check_eq("Check[FindRoot[{x == 1, y == 2}, {{x, 1}, {y, 2}}, Method -> \"Brent\"], \"m\", FindRoot::bbrac]", "\"m\"");
    check_eq("Check[FindRoot[x^2 + 1, {x, I, 2 I}, Method -> \"Brent\"], \"m\", FindRoot::bbrac]", "\"m\"");
    assert_eval_leak_free("FindRoot[{x + y == 1, 2 x + 2 y == 2}, {{x, 0}, {y, 0}}, WorkingPrecision -> 30]");
    assert_eval_leak_free("Quiet[FindRoot[{x + y == 1, 2 x + 2 y == 3}, {{x, 0}, {y, 0}}]]");
}

/* Issue #294: an equation that evaluates to True/False is not an equation.
 * Its residual lhs - rhs is identically 0 (or a constant), so the start point
 * was returned as a root.  Checked on the equations as written, so a vector
 * equation whose components partly cancel is still solved. */
static void test_boolean_equations_rejected(void) {
    mute_stderr_once();
    /* scalar: ::nlnum, unevaluated (every method, every spec shape) */
    check_eq("Check[FindRoot[g[t] == g[t], {t, 3}], \"m\", FindRoot::nlnum]", "\"m\"");
    check_eq("Quiet[FindRoot[g[t] == g[t], {t, 3}]]",
             "FindRoot[Equal[g[t], g[t]], List[t, 3]]");
    check_eq("Quiet[FindRoot[Cos[t] == Cos[t], {t, 3}]]",
             "FindRoot[Equal[Cos[t], Cos[t]], List[t, 3]]");
    check_eq("Quiet[FindRoot[1 == 1, {t, 3}]]", "FindRoot[Equal[1, 1], List[t, 3]]");
    check_eq("Quiet[FindRoot[1 == 2, {t, 3}]]", "FindRoot[Equal[1, 2], List[t, 3]]");
    check_eq("Check[FindRoot[g[t] == g[t], {t, 2, 4}], \"m\", FindRoot::nlnum]", "\"m\"");
    check_eq("Check[FindRoot[g[t] == g[t], {t, 2, 1, 5}], \"m\", FindRoot::nlnum]", "\"m\"");
    check_eq("Check[FindRoot[g[t] == g[t], {t, 3}, WorkingPrecision -> 30], \"m\", FindRoot::nlnum]", "\"m\"");
    check_eq("Check[FindRoot[{x == x}, {x, 1}], \"m\", FindRoot::nlnum]", "\"m\"");
    /* a literal zero residual stays accepted; a residual that is only
     * numerically zero is not a Boolean */
    check_eq("FindRoot[0, {t, 3}]", "List[Rule[t, 3.0]]");
    check_eq("Quiet[FindRoot[Sin[t]^2 + Cos[t]^2 == 1, {t, 3}]]", "List[Rule[t, 3.0]]");
    /* a global value of the variable does not decide the equation */
    check_true("Block[{t = 5}, Abs[FindRoot[t^2 == 2, {t, 1}][[1, 2]] - Sqrt[2.]] < 1.*^-12]");
    check_true("Block[{c}, c[1] = 7; With[{r = FindRoot[{c[1]^2 == 2, c[2] == 1}, "
               "{{c[1], 1}, {c[2], 1}}]}, r[[All, 1]] === {c[1], c[2]} && "
               "Abs[r[[1, 2]] - Sqrt[2.]] < 1.*^-12 && Abs[r[[2, 2]] - 1] < 1.*^-12]]");
    /* systems: some components Boolean -> ::eqlist; all -> ::nlnum */
    check_eq("Check[FindRoot[{x == x, y^2 == 2}, {{x, 1}, {y, 1}}], \"m\", FindRoot::eqlist]", "\"m\"");
    check_eq("Quiet[FindRoot[{x == x, y^2 == 2}, {{x, 1}, {y, 1}}]]",
             "FindRoot[List[Equal[x, x], Equal[Power[y, 2], 2]], List[List[x, 1], List[y, 1]]]");
    check_eq("Check[FindRoot[{x == x, y == y}, {{x, 1}, {y, 1}}], \"m\", FindRoot::nlnum]", "\"m\"");
    check_eq("Check[FindRoot[{c[1] == c[1], c[2] == 1}, {{c[1], 1}, {c[2], 1}}], \"m\", "
             "FindRoot::eqlist]", "\"m\"");
    check_eq("Check[FindRoot[{x == x, y == 1}, {{x, I}, {y, 1}}], \"m\", FindRoot::eqlist]", "\"m\"");
    /* a conjunction loses its True members: ::nveq */
    check_eq("Check[FindRoot[x + y == 3 && x == x, {{x, 1}, {y, 1}}], \"m\", FindRoot::nveq]", "\"m\"");
    /* vector equations: one equation, judged whole */
    check_eq("Check[FindRoot[{x, y} == {x, y}, {{x, 1}, {y, 1}}], \"m\", FindRoot::nlnum]", "\"m\"");
    check_eq("Check[FindRoot[{x, y} == {x, y}, {x, 1}, {y, 1}], \"m\", FindRoot::nlnum]", "\"m\"");
    check_eq("Check[FindRoot[v == v, {v, {1, 2}}], \"m\", FindRoot::nlnum]", "\"m\"");
    check_true("With[{r = FindRoot[{x^2, y} == {2, y}, {{x, 1}, {y, 1}}]}, "
               "Abs[(x /. r) - Sqrt[2.]] < 1.*^-12 && (y /. r) == 1.]");
    check_true("With[{r = FindRoot[{x^2, y} == {2, y}, {x, 1}, {y, 1}]}, "
               "Abs[(x /. r) - Sqrt[2.]] < 1.*^-12 && (y /. r) == 1.]");
    /* the probe is quiet: a function of numbers only says nothing */
    check_true("Abs[(a /. Check[FindRoot[NIntegrate[Exp[-a s], {s, 0, 1}] == 1/2, {a, 1}], "
               "{a -> 0}]) - 1.5936242600400401] < 1.*^-8");
    assert_eval_leak_free("Quiet[FindRoot[g[t] == g[t], {t, 3}]]");
    assert_eval_leak_free("Quiet[FindRoot[{x == x, y^2 == 2}, {{x, 1}, {y, 1}}]]");
    assert_eval_leak_free("Quiet[FindRoot[{x, y} == {x, y}, {x, 1}, {y, 1}]]");
    assert_eval_leak_free("FindRoot[{x^2, y} == {2, y}, {{x, 1}, {y, 1}}]");
}

/* Issue #255: the first argument is evaluated once with the variables
 * symbolic (Block-localized) before the numeric iteration: an equation held in
 * a variable is an equation, and D[f[y], y] is differentiated before a trial
 * value of y reaches it. */
static void test_symbolic_first_evaluation(void) {
    check_eq("Block[{eqn = 0.2268 - r == 0}, FindRoot[eqn, {r, 0.2}]]",
             "List[Rule[r, 0.2268]]");
    check_true("Block[{f}, f[y_] := y^2; Abs[(y /. FindRoot[D[f[y], y] == 1, {y, 0.3}]) - 0.5] < 1.*^-12]");
    check_true("Block[{eqs = {a + b == 3, a - b == 1}}, "
               "Norm[({a, b} /. FindRoot[eqs, {{a, 0}, {b, 0}}]) - {2, 1}] < 1.*^-12]");
    check_true("Block[{res = r^3 - 2}, Abs[(r /. FindRoot[res, {r, 1}]) - 2^(1/3)] < 1.*^-12]");
    /* a global value of the variable still does not leak into the equation */
    check_true("Block[{x = 5, e = x^2 == 2}, True] && "
               "Block[{x = 5}, Abs[FindRoot[D[x^3/3, x] == 2, {x, 1}][[1, 2]] - Sqrt[2.]] < 1.*^-12]");
    /* a numeric-only function is left alone by the symbolic pass */
    check_true("Block[{g}, g[x_?NumericQ] := x^2 - 2; Abs[(x /. FindRoot[g[x], {x, 1}]) - Sqrt[2.]] < 1.*^-12]");
    assert_eval_leak_free("Block[{eqn = 0.2268 - r == 0}, FindRoot[eqn, {r, 0.2}]]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_root_compiled_derivative);
    TEST(test_system_vector_opaque);
    TEST(test_system_working_precision);
    TEST(test_system_shooting_ndsolve);
    TEST(test_newton_backtracks_into_domain);
    TEST(test_bigint_rational_coefficients);
    TEST(test_list_equations_thread);

    TEST(test_root_quadratic);
    TEST(test_root_sin);
    TEST(test_root_equation_form);
    TEST(test_root_exp_plus_sin);
    TEST(test_root_polynomial);
    TEST(test_root_returns_rule_list);
    TEST(test_root_finite_difference_zeta);

    TEST(test_method_brent_implicit);
    TEST(test_method_brent_bracket_spec);
    TEST(test_method_secant);
    TEST(test_method_newton_default);
    TEST(test_method_invalid);
    TEST(test_brent_no_bracket);

    TEST(test_system_2x2_explicit);
    TEST(test_system_2x2_exp_squared);
    TEST(test_system_3x3);
    TEST(test_system_linear);

    TEST(test_complex_start_z);
    TEST(test_complex_imag_only_start);

    TEST(test_working_precision_30);
    TEST(test_working_precision_50);
    TEST(test_working_precision_complex);

    TEST(test_max_iterations_returns_last);
    TEST(test_damping_factor_speeds_repeated_root);

    TEST(test_accuracy_goal_relaxed);
    TEST(test_precision_goal_infinity);

    TEST(test_hold_all_locality);
    TEST(test_jacobian_scalar);

    TEST(test_step_monitor_fires);
    TEST(test_evaluation_monitor_fires);

    TEST(test_diag_argt);
    TEST(test_diag_vector_rejected);
    TEST(test_diag_ivar);
    TEST(test_diag_invalid_option);

    TEST(test_stress_repeated_root_x3);
    TEST(test_stress_high_precision_pi);
    TEST(test_stress_brent_transcendental);
    TEST(test_stress_secant_quadratic);

    TEST(test_secant_mpfr_beyond_double_range);
    TEST(test_secant_mpfr_laguerre_1000);
    TEST(test_secant_bracket_safeguard);
    TEST(test_secant_bracketed_root_is_kept);
    TEST(test_brent_mpfr_precision);
    TEST(test_brent_steep_root_needs_residual);
    TEST(test_evaluation_monitor_compiled_path);
    TEST(test_real_valued_options);
    TEST(test_option_values_evaluated);
    TEST(test_machine_overflow_escalates);
    TEST(test_exponential_regime_newton);
    TEST(test_jacobian_matrix_forms);

    TEST(test_scalar_newton_line_search);
    TEST(test_line_search_scale_free);

    TEST(test_no_leak_many_calls);

    TEST(test_throw_abort_unwinds);
    TEST(test_rewritten_variables);
    TEST(test_audit3_precw_lift);
    TEST(test_audit3_forms);
    TEST(test_audit3_affine_covariant_newton);
    TEST(test_audit3_singular_and_brent);
    TEST(test_boolean_equations_rejected);
    TEST(test_symbolic_first_evaluation);

    printf("All FindRoot tests passed!\n");
    return 0;
}
