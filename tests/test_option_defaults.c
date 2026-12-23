/* test_option_defaults.c -- every registered option default reads as the
 * default.
 *
 * Options[f] promises that each value in it is what f does with no option.
 * Since SetOptions on a builtin reaches the builtin (central dispatch appends a
 * stored, modified option to every user-level call; src/eval.c and
 * src/options_builtin.c), a parser that rejects one of its own registered
 * defaults breaks the function for anyone who stores it.  The audit
 * tools/check_option_defaults.py (make check-option-defaults) found these;
 * each test below pins one, in all four spellings of "the default":
 *
 *     f[args, opt -> v]          f[args, opt :> v]
 *     SetOptions[f, opt -> v]    SetOptions[f, opt :> v]     then f[args]
 *
 * against f[args] itself, which must also have the expected value.  Check[]
 * wraps every call, so a default that draws a message (ND::accgl,
 * LinearSolve::method) fails as surely as one that changes the answer. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

static void ok(const char* input, const char* expected) {
    assert_eval_eq(input, expected, 0);
    printf("PASS: %s -> %s\n", input, expected);
}

/* `call` with ", opt" inserted before its final bracket. */
static void with_opt(char* out, size_t cap, const char* call, const char* opt) {
    const char* close = strrchr(call, ']');
    size_t head = (size_t)(close - call);
    const char* sep = (head > 0 && call[head - 1] == '[') ? "" : ", ";
    snprintf(out, cap, "%.*s%s%s%s", (int)head, call, sep, opt, close);
}

/* `rule` (name -> value) written name :> value. */
static void delayed(char* out, size_t cap, const char* rule) {
    const char* arrow = strstr(rule, "->");
    snprintf(out, cap, "%.*s:>%s", (int)(arrow - rule), rule, arrow + 2);
}

/* The head of `call`: the text before its first bracket. */
static void head_of(char* out, size_t cap, const char* call) {
    const char* br = strchr(call, '[');
    snprintf(out, cap, "%.*s", (int)(br - call), call);
}

/* call == expected, and the four spellings of `rule` (a default of call's
 * head) give the same value with no message.  `outer` wraps every call
 * (e.g. "N[#, 6] &" to compare a numeric answer at a fixed width); NULL for
 * none. */
static void defaults_agree_wrapped(const char* call, const char* rule, const char* expected,
                                   const char* outer) {
    char h[64], d[256], c1[1024], c2[1024], buf[8192];
    head_of(h, sizeof h, call);
    delayed(d, sizeof d, rule);
    with_opt(c1, sizeof c1, call, rule);
    with_opt(c2, sizeof c2, call, d);
    const char* w = outer ? outer : "Identity";

    snprintf(buf, sizeof buf, "(%s)[%s]", w, call);
    ok(buf, expected);
    snprintf(buf, sizeof buf,
             "Module[{r0 = Check[(%s)[%s], $chk], r1, r2, r3, r4},"
             " r1 = Check[(%s)[%s], $chk];"
             " r2 = Check[(%s)[%s], $chk];"
             " SetOptions[%s, %s]; r3 = Check[(%s)[%s], $chk];"
             " SetOptions[%s, %s]; r4 = Check[(%s)[%s], $chk];"
             " SetOptions[%s, %s];"
             " {r0 =!= $chk, r1 === r0, r2 === r0, r3 === r0, r4 === r0}]",
             w, call, w, c1, w, c2, h, rule, w, call, h, d, w, call, h, rule);
    ok(buf, "{True, True, True, True, True}");
}

static void defaults_agree(const char* call, const char* rule, const char* expected) {
    defaults_agree_wrapped(call, rule, expected, NULL);
}

/* Modulus -> 0 and Extension -> None in the polynomial division / GCD family:
 * Modulus -> 0 declined, and Modulus :> 0 reached PolynomialGCD as a third
 * polynomial (the answer was 1). */
static void test_polynomial_family(void) {
    defaults_agree("PolynomialGCD[x^2 - 1, x^2 + 2 x + 1]", "Modulus -> 0", "1 + x");
    defaults_agree("PolynomialGCD[x^2 - 1, x^2 + 2 x + 1]", "Extension -> None", "1 + x");
    defaults_agree("PolynomialLCM[x^2 - 1, x + 1]", "Modulus -> 0", "-1 + x^2");
    defaults_agree("PolynomialLCM[x^2 - 1, x + 1]", "Extension -> None", "-1 + x^2");
    defaults_agree("PolynomialQuotient[x^3 + 2, x - 1, x]", "Modulus -> 0", "1 + x + x^2");
    defaults_agree("PolynomialRemainder[x^3 + 2, x - 1, x]", "Modulus -> 0", "3");
    defaults_agree("PolynomialQuotientRemainder[x^3 + 2, x - 1, x]", "Modulus -> 0",
                   "{1 + x + x^2, 3}");
    defaults_agree("PolynomialExtendedGCD[x^2 - 1, x^2 + 3 x + 2, x]", "Modulus -> 0",
                   "{1 + x, {-1/3, 1/3}}");
    defaults_agree("Resultant[x^2 - 2, x^3 - 3, x]", "Modulus -> 0", "1");
    defaults_agree("Resultant[x^2 - 2, x^3 - 3, x]", "Method -> Automatic", "1");
    /* a non-default value is still honoured, and :> is read as -> */
    ok("PolynomialGCD[x^2 + 1, x + 2, Modulus :> 5]", "2 + x");
    ok("PolynomialRemainder[x^3 + 2, x - 1, x, Modulus :> 2]", "1");
}

/* Together / Cancel / Apart: Together[e, Extension -> None] lost the factored
 * denominator; Modulus :> 0 and Trig :> False stayed unevaluated. */
static void test_rational_family(void) {
    defaults_agree("Together[1/x + 1/(x + 1)]", "Extension -> None", "(1 + 2 x)/(x (1 + x))");
    defaults_agree("Together[1/x + 1/(x + 1)]", "Modulus -> 0", "(1 + 2 x)/(x (1 + x))");
    defaults_agree("Together[1/x + 1/(x + 1)]", "Trig -> False", "(1 + 2 x)/(x (1 + x))");
    defaults_agree("Cancel[(x^2 - 1)/(x - 1)]", "Modulus -> 0", "1 + x");
    defaults_agree("Apart[(x + 2)/(x^2 - 1), x]", "Modulus -> 0", "3/(2 (-1 + x)) - 1/(2 (1 + x))");
    defaults_agree("Apart[(x + 2)/(x^2 - 1), x]", "Trig -> False", "3/(2 (-1 + x)) - 1/(2 (1 + x))");
    /* a positional rule is never read as an option */
    ok("Together[a -> 1/x + 1/y]", "a -> (x + y)/(x y)");
}

static void test_solve_minpoly(void) {
    /* Modulus -> 0 reached the modular solver, which declined. */
    defaults_agree("Solve[x^2 - 3 x + 2 == 0, x]", "Modulus -> 0", "{{x -> 1}, {x -> 2}}");
    defaults_agree("Solve[{x + y == 3, x - y == 1}, {x, y}]", "Modulus -> 0", "{{x -> 2, y -> 1}}");
    ok("Solve[x^2 == 2, x, Modulus -> 7]", "{{x -> 3}, {x -> 4}}");
    /* Extension -> None was not read as no extension. */
    defaults_agree("MinimalPolynomial[Sqrt[2] + Sqrt[3], x]", "Extension -> None",
                   "1 - 10 x^2 + x^4");
}

static void test_fixedpoint(void) {
    /* SameTest -> Automatic was applied as a function: Automatic[a, b]. */
    defaults_agree("FixedPoint[Floor[#/2] &, 100]", "SameTest -> Automatic", "0");
    defaults_agree("FixedPointList[Floor[#/2] &, 100]", "SameTest -> Automatic",
                   "{100, 50, 25, 12, 6, 3, 1, 0, 0}");
    defaults_agree("FixedPoint[(# + 2/#)/2 &, 1.]", "SameTest -> Automatic", "1.41421");
    ok("FixedPoint[# + 1 &, 1, SameTest -> (#2 > 5 &)]", "6");
}

static void test_numeric_heads(void) {
    /* NRoots listed a WorkingPrecision its parser never knew. */
    ok("Options[NRoots]",
       "{Method -> Automatic, MaxIterations -> Automatic, AccuracyGoal -> MachinePrecision, "
       "PrecisionGoal -> Automatic, StepMonitor -> None}");
    defaults_agree("NRoots[x^2 - 2 == 0, x]", "StepMonitor -> None",
                   "x == -1.41421 || x == 1.41421");
    defaults_agree("NRoots[x^2 - 2 == 0, x]", "AccuracyGoal -> MachinePrecision",
                   "x == -1.41421 || x == 1.41421");
    /* ND: Scale -> Automatic was ND::badscl; the goals spelled out drew
     * ND::accgl on every call. */
    ok("Options[ND, Scale]", "{Scale -> 1}");
    defaults_agree("ND[Sin[x], x, 1]", "Scale -> 1", "0.540302");
    defaults_agree("ND[Sin[x], x, 1]", "Scale -> Automatic", "0.540302");
    defaults_agree("ND[Sin[x], x, 1]", "AccuracyGoal -> MachinePrecision", "0.540302");
    defaults_agree("ND[Sin[x], x, 1]", "PrecisionGoal -> Automatic", "0.540302");
    defaults_agree("ND[Exp[x], {x, 2}, 0]", "Method -> EulerSum", "1.0");
    /* NLimit: Scale -> Automatic left the call unevaluated; Method's default
     * is the best-of extrapolation that runs with no Method given. */
    ok("Options[NLimit, {Method, Scale}]", "{Method -> Automatic, Scale -> Automatic}");
    defaults_agree("NLimit[Sin[x]/x, x -> 0]", "Scale -> Automatic", "1.0");
    defaults_agree("NLimit[Sin[x]/x, x -> 0]", "Method -> Automatic", "1.0");
    defaults_agree("NLimit[(1 + 1/n)^n, n -> Infinity]", "Scale -> Automatic", "2.71828");
    defaults_agree("NLimit[(1 + 1/n)^n, n -> Infinity]", "Method -> Automatic", "2.71828");
    /* RandomReal / RandomComplex read WorkingPrecision :> v as a range. */
    defaults_agree_wrapped("RandomReal[]", "WorkingPrecision -> MachinePrecision",
                           "MachinePrecision", "Precision");
    defaults_agree_wrapped("RandomComplex[]", "WorkingPrecision -> MachinePrecision",
                           "MachinePrecision", "Precision");
    ok("SeedRandom[3]; Precision[RandomReal[1, WorkingPrecision :> 20]]", "20.0");
}

static void test_linear_algebra(void) {
    /* ZeroTest -> Automatic reached the Method parser: LinearSolve::method. */
    defaults_agree("LinearSolve[{{1, 2}, {3, 4}}, {5, 6}]", "ZeroTest -> Automatic", "{-4, 9/2}");
    defaults_agree("LinearSolve[{{1, 2}, {3, 4}}, {5, 6}]", "Modulus -> 0", "{-4, 9/2}");
    defaults_agree("LinearSolve[{{1, 2}, {3, 4}}, {5, 6}]", "Method -> Automatic", "{-4, 9/2}");
    defaults_agree("LinearSolve[{{a, 1}, {1, a}}, {1, 0}]", "ZeroTest -> Automatic",
                   "{a/(-1 + a^2), -1/(-1 + a^2)}");
    /* Det[m, Modulus -> 0] answered by handing Det[m] back for re-evaluation,
     * which a stored Modulus :> 0 turned into a fixed point. */
    defaults_agree("Det[{{1, 2}, {3, 4}}]", "Modulus -> 0", "-2");
    defaults_agree("Det[{{a, b}, {c, d}}]", "Modulus -> 0", "-b c + a d");
    /* HessenbergDecomposition's Pivoting / TargetStructure */
    defaults_agree_wrapped("HessenbergDecomposition[{{1., 2., 3.}, {4., 5., 6.}, {7., 8., 10.}}]",
                           "Pivoting -> False", "{{1.0, -3.59701, -0.248069}, {-8.06226, 14.8, 2.4}, "
                           "{0, 0.4, 0.2}}", "Chop[N[Last[#], 6]] &");
    defaults_agree_wrapped("HessenbergDecomposition[{{1., 2., 3.}, {4., 5., 6.}, {7., 8., 10.}}]",
                           "TargetStructure -> Automatic", "{{1.0, -3.59701, -0.248069}, "
                           "{-8.06226, 14.8, 2.4}, {0, 0.4, 0.2}}", "Chop[N[Last[#], 6]] &");
}

static void test_nd_eigen(void) {
    const char* call = "NDEigenvalues[{-Laplacian[u[x, y], {x, y}], "
                       "DirichletCondition[u[x, y] == 0, True]}, u[x, y], "
                       "Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]], 2]";
    defaults_agree_wrapped(call, "Method -> Automatic", "{2.0, 5.0}", "Round[#, 0.01] &");
    defaults_agree_wrapped(call, "DependentVariables -> Automatic", "{2.0, 5.0}", "Round[#, 0.01] &");
    const char* sys = "NDEigensystem[{-Laplacian[u[x, y], {x, y}], "
                      "DirichletCondition[u[x, y] == 0, True]}, u[x, y], "
                      "Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]], 2]";
    defaults_agree_wrapped(sys, "Method -> Automatic", "{2.0, 5.0}", "Round[First[#], 0.01] &");
    defaults_agree_wrapped(sys, "DependentVariables -> Automatic", "{2.0, 5.0}",
                           "Round[First[#], 0.01] &");
}

static void test_delayed_options(void) {
    /* PrimePowerQ answered False for every argument under GaussianIntegers :> v,
     * so a stored GaussianIntegers :> Automatic broke it for everyone. */
    defaults_agree("PrimePowerQ[8]", "GaussianIntegers -> Automatic", "True");
    ok("PrimePowerQ[{4, 5}, GaussianIntegers :> True]", "{True, False}");
    /* Series took Assumptions :> a for one more expansion spec. */
    defaults_agree("Series[Exp[x], {x, 0, 3}]", "Assumptions -> Automatic",
                   "1 + x + 1/2 x^2 + 1/6 x^3 + O[x]^4");
    ok("Normal[Series[Sqrt[x^2], {x, 0, 1}, Assumptions :> x > 0]]", "x");
    /* RandomGraph read DirectedEdges :> v as a second positional argument. */
    defaults_agree_wrapped("RandomGraph[{5, 4}]", "DirectedEdges -> False", "4",
                           "EdgeCount");
    /* Dt's option is Constants (NonConstants is D's), as in the reference. */
    ok("Options[Dt]", "{Constants -> {}}");
    defaults_agree("Dt[x^2 y, x]", "Constants -> {}", "2 x y + x^2 Dt[y, x]");
    ok("Dt[x^2 y, x, Constants :> {y}]", "2 x y");
    /* ToNDArray: DataType -> Automatic was ToNDArray::dtype. */
    defaults_agree_wrapped("ToNDArray[{1, 2, 3}]", "DataType -> Automatic", "{1, 2, 3}", "Normal");
    ok("DataType[ToNDArray[{1, 2, 3}, DataType -> Automatic, DataType -> \"float64\"]]", "\"int64\"");
}

static void test_leaks(void) {
    assert_eval_leak_free("PolynomialGCD[x^2 - 1, x^2 + 2 x + 1, Modulus :> 0, Extension -> None]");
    assert_eval_leak_free("Together[1/x + 1/(x + 1), Extension :> None]");
    assert_eval_leak_free("LinearSolve[{{1, 2}, {3, 4}}, {5, 6}, ZeroTest :> Automatic]");
    assert_eval_leak_free("SetOptions[Det, Modulus :> 0]; Det[{{1, 2}, {3, 4}}]; "
                          "SetOptions[Det, Modulus -> 0]");
    assert_eval_leak_free("Series[Exp[x], {x, 0, 2}, Assumptions :> Automatic]");
    printf("PASS: leak-free\n");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    test_mute_messages();
    test_polynomial_family();
    test_rational_family();
    test_solve_minpoly();
    test_fixedpoint();
    test_numeric_heads();
    test_linear_algebra();
    test_nd_eigen();
    test_delayed_options();
    test_leaks();
    printf("All option-default tests passed.\n");
    return 0;
}
