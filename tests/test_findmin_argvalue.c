/* Unit tests for FindArgMin, FindMinValue, FindArgMax, FindMaxValue, NArgMin,
 * NMinValue, NArgMax, NMaxValue (src/numerical_calculus/findmin_argvalue.c):
 * thin wrappers over FindMinimum / FindMaximum / NMinimize / NMaximize that
 * return the position or the value part of the result.
 *
 * Coverage:
 *   - the eight heads on one problem each (result forms: FindArgMin always a
 *     list; NArgMin a scalar for a single variable, a list for a list);
 *   - several variables, constraints ({f, cons} and the three-argument
 *     NArgMin[f, cons, vars]), an Integers domain;
 *   - messages under the wrapper's own head (argm, argmu, argt, argtu,
 *     nonopt, optx, bdmtd, ubnd, nsol, and the engine's line-search
 *     diagnostic) and an unevaluated call on failure;
 *   - WorkingPrecision (FindMinValue, FindMaxValue, NArgMin, NMaxValue),
 *     options passed through (Method, MaxIterations, monitors), SetOptions;
 *   - Attributes and Options;
 *   - a no-leak loop.
 *
 * Run binary directly: ./findmin_argvalue_tests */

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
    check_eq(input, "True");
}

/* ------------------------------------------------------------------ */
/* 1. The eight heads                                                  */
/* ------------------------------------------------------------------ */

static void test_eight_heads(void) {
    check_eq("{FindArgMin[(x - 2)^2, {x, 0}], FindMinValue[(x - 2)^2 + 1, {x, 0}], "
             "FindArgMax[-(x - 2)^2, {x, 0}], FindMaxValue[-(x - 2)^2, {x, 0}], "
             "NArgMin[(x - 2)^2, x], NMinValue[(x - 2)^2 + 1, x], "
             "NArgMax[-(x - 2)^2, x], NMaxValue[-(x - 2)^2 + 1, x]}",
             "List[List[2.0], 1.0, List[2.0], 0.0, 2.0, 1.0, 2.0, 1.0]");
}

/* FindArgMin is always a list; NArgMin follows the shape of its variables. */
static void test_result_shapes(void) {
    check_eq("NArgMin[(x - 2)^2, {x}]", "List[2.0]");
    check_eq("FindArgMin[(x - 2)^2, {x}]", "List[2.0]");
    check_eq("FindArgMin[(x - 2)^2, x]", "List[2.0]");
    check_eq("NArgMin[(x - 2)^2, Element[x, Integers]]", "2");
}

/* ------------------------------------------------------------------ */
/* 2. Several variables, constraints, domains                          */
/* ------------------------------------------------------------------ */

static void test_multivariate(void) {
    check_eq("FindArgMin[(x - 2)^2 + (y - 1)^2, {{x, 0}, {y, 0}}]", "List[2.0, 1.0]");
    check_eq("FindArgMin[(x - 2)^2 + (y - 1)^2, {x, y}]", "List[2.0, 1.0]");
    check_eq("FindArgMax[-(x - 2)^2 - (y + 1)^2, {{x, 0}, {y, 0}}]", "List[2.0, -1.0]");
    check_true("With[{r = NArgMax[{x + y, x^2 + y^2 <= 2}, {x, y}]}, "
               "Length[r] == 2 && Max[Abs[r - {1, 1}]] < 1.*^-6]");
}

static void test_constraints(void) {
    check_true("With[{r = FindArgMin[{(x - 2)^2, x <= 1}, {x, 0}]}, "
               "ListQ[r] && Length[r] == 1 && Abs[First[r] - 1] < 1.*^-6]");
    check_true("With[{r = NArgMin[{(x - 2)^2 + (y - 1)^2, x + y <= 1}, {x, y}]}, "
               "Length[r] == 2 && Max[Abs[r - {1, 0}]] < 1.*^-6]");
    /* NArgMin[f, cons, vars] is NMinimize[{f, cons}, vars] */
    check_true("With[{r = NArgMin[(x - 2)^2, x <= 1, x]}, NumberQ[r] && Abs[r - 1] < 1.*^-6]");
    check_true("With[{r = NMinValue[(x - 2)^2, x <= 1, x]}, NumberQ[r] && Abs[r - 1] < 1.*^-6]");
    check_true("With[{r = NArgMin[(x - 2)^2, {x <= 1, x >= -3}, x]}, Abs[r - 1] < 1.*^-6]");
    /* a list equation in the constraint argument is threaded */
    check_true("With[{r = NArgMin[x^2 + y^2, {x, y} == {1, 2}, {x, y}]}, "
               "Max[Abs[r - {1, 2}]] < 1.*^-6]");
}

static void test_integer_domain(void) {
    check_eq("NArgMin[(x - 2.3)^2, Element[x, Integers], x]", "2");
    check_eq("NArgMin[{(x - 2.3)^2, Element[x, Integers]}, x]", "2");
    check_eq("NArgMax[-(x - 2.3)^2, Element[x, Integers], x]", "2");
    check_true("Abs[NMaxValue[-(x - 2.3)^2 + 1, Element[x, Integers], x] - 0.91] < 1.*^-12");
    check_eq("NArgMin[(x - 2.3)^2 + (y - 1.6)^2, Element[x | y, Integers], {x, y}]",
             "List[2, 2]");
}

/* ------------------------------------------------------------------ */
/* 3. Messages and failures                                            */
/* ------------------------------------------------------------------ */

static void test_arity_messages(void) {
    test_mute_messages();
    check_eq("Check[FindArgMin[(x - 2)^2], \"caught\", FindArgMin::argmu]", "\"caught\"");
    check_eq("FindArgMin[(x - 2)^2]",
             "FindArgMin[Power[Plus[x, -2], 2]]");
    check_eq("Check[FindArgMin[], \"caught\", FindArgMin::argm]", "\"caught\"");
    check_eq("Check[FindMaxValue[], \"caught\", FindMaxValue::argm]", "\"caught\"");
    check_eq("Check[NArgMin[(x - 2)^2], \"caught\", NArgMin::argtu]", "\"caught\"");
    check_eq("NArgMin[(x - 2)^2]", "NArgMin[Power[Plus[-2, x], 2]]");
    check_eq("Check[NArgMin[], \"caught\", NArgMin::argt]", "\"caught\"");
    check_eq("Check[NMinValue[(x - 2)^2 + 1, x, Reals, Integers], \"caught\", NMinValue::nonopt]",
             "\"caught\"");
    /* {f, cons} with a third positional argument */
    check_eq("Check[NArgMax[{-(x - 2.3)^2, 0 <= x <= 5}, x, Integers], \"caught\", NArgMax::nonopt]",
             "\"caught\"");
}

static void test_option_messages(void) {
    test_mute_messages();
    check_eq("Check[FindArgMin[(x - 2)^2 + 1, {x, 0}, Foo -> 1], \"caught\", FindArgMin::optx]",
             "\"caught\"");
    check_eq("Check[NArgMin[(x - 2)^2 + 1, x, Foo -> 1], \"caught\", NArgMin::optx]",
             "\"caught\"");
    /* the global heads take no Compiled option */
    check_eq("Check[NArgMin[(x - 2)^2 + 1, x, Compiled -> True], \"caught\", NArgMin::optx]",
             "\"caught\"");
    check_eq("Check[FindArgMin[(x - 2)^2 + 1, {x, 0}, Method -> \"Foo\"], \"caught\", FindArgMin::bdmtd]",
             "\"caught\"");
    check_eq("FindArgMin[(x - 2)^2 + 1, {x, 0}, Method -> \"Foo\"]",
             "FindArgMin[Plus[Power[Plus[x, -2], 2], 1], List[x, 0], Rule[Method, \"Foo\"]]");
    check_eq("Check[NArgMin[(x - 2)^2 + 1, x, Method -> \"Foo\"], \"caught\", NArgMin::bdmtd]",
             "\"caught\"");
}

/* An unbounded or infeasible problem: the rule value (Indeterminate) and the
 * optimum (+-Infinity), with the message under the wrapper's head. */
static void test_unbounded_infeasible(void) {
    test_mute_messages();
    check_eq("NArgMin[x, x]", "Indeterminate");
    check_true("NMinValue[x, x] === -Infinity");
    check_eq("NArgMax[x, x]", "Indeterminate");
    check_true("NMaxValue[x, x] === Infinity");
    check_eq("Check[NArgMin[x, x], \"caught\", NArgMin::ubnd]", "\"caught\"");
    check_eq("Check[NMinValue[x, x], \"caught\", NMinValue::ubnd]", "\"caught\"");
    check_true("NMinValue[{x, x^2 <= -1}, x] === Infinity");
    check_eq("NArgMin[{x, x^2 <= -1}, x]", "Indeterminate");
    check_eq("Check[NArgMin[{x, x^2 <= -1}, x], \"caught\", NArgMin::nsol]", "\"caught\"");
}

/* FindArgMin[x, {x, 0}] has no minimum: the local engine's diagnostic carries
 * FindArgMin (never FindMinimum) and the last point is still returned. */
static void test_find_unbounded(void) {
    test_mute_messages();
    check_true("With[{r = FindArgMin[x, {x, 0}]}, ListQ[r] && Length[r] == 1 && First[r] < -1.*^10]");
    check_eq("Check[FindArgMin[x, {x, 0}], \"caught\", {FindArgMin::lstol, FindArgMin::cvmit}]",
             "\"caught\"");
    check_true("ListQ[Check[FindArgMin[x, {x, 0}], \"caught\", {FindMinimum::lstol, FindMinimum::cvmit}]]");
    check_true("With[{r = FindMinValue[x, {x, 0}]}, NumberQ[r] && r < -1.*^10]");
}

/* ------------------------------------------------------------------ */
/* 4. Precision and options                                            */
/* ------------------------------------------------------------------ */

static void test_working_precision(void) {
    check_eq("FindMinValue[(x - 2)^2 + 1, {x, 0}, WorkingPrecision -> 20] === 1.`20.", "True");
    check_eq("Precision[FindMinValue[(x - 2)^2 + 1, {x, 0}, WorkingPrecision -> 20]]", "20.0");
    check_eq("FindMaxValue[-(x - 2)^2 + 1, {x, 0}, WorkingPrecision -> 20] === 1.`20.", "True");
    check_eq("Precision[FindMaxValue[-(x - 2)^2 + 1, {x, 0}, WorkingPrecision -> 20]]", "20.0");
    check_eq("FindArgMin[(x - 2)^2 + 1, {x, 0}, WorkingPrecision -> 20] === {2.`20.}", "True");
    check_eq("NArgMin[(x - 2)^2 + 1, x, WorkingPrecision -> 20] === 2.`20.", "True");
    check_eq("NMaxValue[-(x - 2)^2 + 1, x, WorkingPrecision -> 20] === 1.`20.", "True");
    /* constrained, at 30 digits */
    check_eq("FindMaxValue[{-x^2, x >= 1}, {x, 3}, WorkingPrecision -> 30] === -1.`30.", "True");
}

static void test_options_pass_through(void) {
    check_eq("FindArgMin[(x - 2)^2, {x, 0}, Method -> \"Newton\", MaxIterations -> 50]",
             "List[2.0]");
    check_eq("FindArgMin[(x - 2)^2, {x, 0}, {Method -> \"Newton\"}]", "List[2.0]");
    check_eq("FindArgMin[(x - 2)^2, {x, 0}, MaxIterations -> Automatic]", "List[2.0]");
    check_eq("FindArgMax[-(x - 2)^2, {x, 0}, Gradient -> {-2 (x - 2)}]", "List[2.0]");
    check_eq("NArgMin[(x - 2)^2 + (y - 1)^2, {x, y}, Method -> \"NelderMead\"]", "List[2.0, 1.0]");
    check_eq("NArgMin[(x - 2)^2, x, Method -> \"DifferentialEvolution\"]", "2.0");
    check_true("Module[{c = 0}, FindArgMin[(x - 2)^2 + (y - 1)^2, {{x, 0}, {y, 0}}, "
               "EvaluationMonitor :> c++]; c > 0]");
    check_true("Module[{c = 0}, NMinValue[(x - 2)^2, x, StepMonitor :> c++]; c > 0]");
    /* SetOptions on the wrapper reaches the engine */
    check_eq("SetOptions[FindArgMin, WorkingPrecision -> 25]; "
             "With[{r = FindArgMin[(x - 2)^2, {x, 0}]}, "
             "SetOptions[FindArgMin, WorkingPrecision -> MachinePrecision]; Precision[r]]",
             "25.0");
    check_eq("FindArgMin[(x - 2)^2, {x, 0}]", "List[2.0]");
}

/* HoldAll locality: a global value of the variable does not leak in. */
static void test_hold_locality(void) {
    check_eq("Block[{x = 5}, FindArgMin[(x - 2)^2, {x, 0}]]", "List[2.0]");
    check_eq("Block[{x = 5}, FindMinValue[(x - 2)^2 + 1, {x, 0}]]", "1.0");
}

static void test_attributes_options(void) {
    check_eq("Attributes /@ {FindArgMin, FindMinValue, FindArgMax, FindMaxValue}",
             "List[List[HoldAll, Protected], List[HoldAll, Protected], "
             "List[HoldAll, Protected], List[HoldAll, Protected]]");
    check_eq("Attributes /@ {NArgMin, NMinValue, NArgMax, NMaxValue}",
             "List[List[Protected], List[Protected], List[Protected], List[Protected]]");
    check_eq("Options[FindArgMin]",
             "List[Rule[AccuracyGoal, Automatic], Rule[Compiled, Automatic], "
             "Rule[EvaluationMonitor, None], Rule[Gradient, Automatic], "
             "Rule[MaxIterations, Automatic], Rule[Method, Automatic], "
             "RuleDelayed[PerformanceGoal, $PerformanceGoal], Rule[PrecisionGoal, Automatic], "
             "Rule[StepMonitor, None], Rule[WorkingPrecision, MachinePrecision]]");
    check_true("Options[FindArgMin] === Options[FindMinValue] === Options[FindArgMax] === "
               "Options[FindMaxValue]");
    check_eq("Options[NArgMin]",
             "List[Rule[AccuracyGoal, Automatic], Rule[EvaluationMonitor, None], "
             "Rule[MaxIterations, Automatic], Rule[Method, Automatic], "
             "Rule[PrecisionGoal, Automatic], Rule[StepMonitor, None], "
             "Rule[WorkingPrecision, MachinePrecision]]");
    check_true("Options[NArgMin] === Options[NMinValue] === Options[NArgMax] === "
               "Options[NMaxValue]");
}

/* ------------------------------------------------------------------ */
/* 5. Memory                                                           */
/* ------------------------------------------------------------------ */

static void test_no_leak(void) {
    test_mute_messages();
    assert_eval_leak_free("FindArgMin[(x - 2)^2 + (y - 1)^2, {{x, 0}, {y, 0}}]");
    assert_eval_leak_free("FindMaxValue[-(x - 2)^2, {x, 0}]");
    assert_eval_leak_free("NArgMin[{(x - 2)^2 + (y - 1)^2, x + y <= 1}, {x, y}]");
    assert_eval_leak_free("NMaxValue[-(x - 2.3)^2, Element[x, Integers], x]");
    assert_eval_leak_free("NArgMin[x, x]");
    assert_eval_leak_free("FindArgMin[(x - 2)^2 + 1, {x, 0}, Method -> \"Foo\"]");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();   /* the production environment of the REPL / -file */

    TEST(test_eight_heads);
    TEST(test_result_shapes);
    TEST(test_multivariate);
    TEST(test_constraints);
    TEST(test_integer_domain);
    TEST(test_working_precision);
    TEST(test_options_pass_through);
    TEST(test_hold_locality);
    TEST(test_attributes_options);
    TEST(test_arity_messages);
    TEST(test_option_messages);
    TEST(test_unbounded_infeasible);
    TEST(test_find_unbounded);
    TEST(test_no_leak);

    printf("All findmin_argvalue tests passed.\n");
    return 0;
}
