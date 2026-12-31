/* test_setoptions_dispatch.c -- SetOptions on a builtin reaches the builtin.
 *
 * A builtin written in C parses only the options in its call, so
 * SetOptions[FindMinimum, MaxIterations -> 3] used to change Options[...] and
 * nothing else.  The evaluator now appends a head's SetOptions-modified
 * options to a user-level call that does not name them (src/eval.c step 5,
 * src/options_builtin.c "SetOptions on a builtin").  These tests check that
 * the stored settings are honoured, that explicit options win, that resetting
 * restores the plain path, that an injected option never shows in an
 * unevaluated result, that operator forms and internal calls are left alone,
 * and that none of it leaks. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "options.h"
#include "test_utils.h"

static void ok(const char* input, const char* expected) {
    assert_eval_eq(input, expected, 0);
    printf("PASS: %s -> %s\n", input, expected);
}

static void run(const char* input) {
    struct Expr* p = parse_expression(input);
    if (!p) { fprintf(stderr, "FAIL: does not parse: %s\n", input); abort(); }
    expr_free(evaluate(p));
    expr_free(p);
}

static void expect(int cond, const char* what) {
    if (!cond) { fprintf(stderr, "FAIL: %s\n", what); abort(); }
    printf("PASS: %s\n", what);
}

/* A head with no modified option takes the plain path: no call is copied. */
static void test_plain_path(void) {
    unsigned long n0 = options_inject_count();
    run("Expand[(1 + x)^2]; FindRoot[Cos[x] - x, {x, 1}]; NIntegrate[x, {x, 0, 1}]");
    expect(options_inject_count() == n0, "no SetOptions: no call given stored options");
    /* SetOptions to the default value is no modification either. */
    run("SetOptions[Expand, Modulus -> 0]");
    run("Expand[(1 + x)^3]");
    expect(options_inject_count() == n0, "SetOptions to the default: plain path");
}

static void test_expand(void) {
    ok("SetOptions[Expand, Modulus -> 2]", "{Modulus -> 2, Trig -> False}");
    ok("Options[Expand]", "{Modulus -> 2, Trig -> False}");
    unsigned long n0 = options_inject_count();
    ok("Expand[(1 + x)^2]", "1 + x^2");
    expect(options_inject_count() == n0 + 1, "a modified head's call is given its options");
    /* An explicit option wins over the stored one. */
    ok("Expand[(1 + x)^2, Modulus -> 0]", "1 + 2 x + x^2");
    /* User-level calls inside user definitions and transparent builtins. */
    run("gExp[a_] := Expand[(1 + a)^2]");
    ok("{gExp[x], Table[Expand[(1 + x)^2], {1}]}", "{1 + x^2, {1 + x^2}}");
    /* A builtin's own Expand keeps its defaults: Integrate is not computed mod 2. */
    ok("Integrate[(1 + x)^2, x]", "x + x^2 + 1/3 x^3");
    ok("SetOptions[Expand, Modulus -> 0]", "{Modulus -> 0, Trig -> False}");
    n0 = options_inject_count();
    ok("Expand[(1 + x)^2]", "1 + 2 x + x^2");
    expect(options_inject_count() == n0, "reset to the default: plain path again");
    /* Trig -> True: Expand's own recursive Expand calls are not given it
     * (they recursed to $RecursionLimit). */
    run("SetOptions[Expand, Trig -> True]");
    ok("Expand[Sin[x + y]^2]",
       "Cos[y]^2 Sin[x]^2 + 2 Cos[x] Cos[y] Sin[x] Sin[y] + Cos[x]^2 Sin[y]^2");
    run("SetOptions[Expand, Trig -> False]");
}

static void test_findminimum(void) {
    const char* f = "((x - 1)^4 + Cos[x]^2 + x^6)";
    char buf[512];
    run("SetOptions[FindMinimum, MaxIterations -> 3]");
    snprintf(buf, sizeof buf, "Check[FindMinimum[%s, {x, 5}]; ok, failed]", f);
    ok(buf, "failed");                                  /* FindMinimum::cvmit */
    snprintf(buf, sizeof buf, "Check[FindMinimum[%s, {x, 5}, MaxIterations -> 100]; ok, failed]", f);
    ok(buf, "ok");                                      /* explicit wins */
    /* An unevaluated call shows the call as written, never the injected option. */
    run("SetOptions[FindMinimum, MaxIterations -> 7]");
    ok("Quiet[FindMinimum[fUndef, x]]", "FindMinimum[fUndef, x]");
    ok("Quiet[Hold[Evaluate[FindMinimum[fUndef, x]]]]", "Hold[FindMinimum[fUndef, x]]");
    /* Automatic, the reference's default, is accepted and restores the default. */
    run("SetOptions[FindMinimum, MaxIterations -> Automatic]");
    snprintf(buf, sizeof buf, "Check[FindMinimum[%s, {x, 5}]; ok, failed]", f);
    ok(buf, "ok");
    run("SetOptions[FindMinimum, MaxIterations -> 500]");
    /* A list of heads. */
    run("SetOptions[{FindMinimum, FindMaximum}, MaxIterations -> 3]");
    snprintf(buf, sizeof buf, "Check[FindMaximum[-%s, {x, 5}]; ok, failed]", f);
    ok(buf, "failed");
    run("SetOptions[{FindMinimum, FindMaximum}, MaxIterations -> 500]");
    ok(buf, "ok");
    ok("Options[FindMinimum, MaxIterations]", "{MaxIterations -> 500}");
}

static void test_fitting(void) {
    run("dat = {{0, 1.}, {1, 3.1}, {2, 4.9}, {3, 7.2}, {4, 30.}}");
    /* FindFit: an L1 norm ignores the outlier. */
    run("r0 = FindFit[dat, a x + b, {a, b}, x]");
    run("SetOptions[FindFit, NormFunction -> (Norm[#, 1] &)]");
    run("r1 = FindFit[dat, a x + b, {a, b}, x]");
    run("SetOptions[FindFit, NormFunction -> Norm]");
    run("r2 = FindFit[dat, a x + b, {a, b}, x, NormFunction -> (Norm[#, 1] &)]");
    ok("{r1 === r2, r1 =!= r0, FindFit[dat, a x + b, {a, b}, x] === r0}", "{True, True, True}");
    /* Fit */
    run("f0 = Fit[dat, {1, x}, x]");
    run("SetOptions[Fit, NormFunction -> (Norm[#, 1] &)]");
    run("f1 = Fit[dat, {1, x}, x]");
    run("SetOptions[Fit, NormFunction -> Automatic]");
    run("f2 = Fit[dat, {1, x}, x, NormFunction -> (Norm[#, 1] &)]");
    ok("{f1 === f2, f1 =!= f0, Fit[dat, {1, x}, x] === f0}", "{True, True, True}");
    /* LeastSquares: Method -> "Direct" keeps an exact system exact */
    run("SetOptions[LeastSquares, Method -> \"Direct\"]");
    ok("LeastSquares[{{1, 1}, {1, 2}, {1, 3}}, {1, 2, 2}]", "{2/3, 1/2}");
    run("SetOptions[LeastSquares, Method -> Automatic]");
}

static void test_numeric(void) {
    run("SetOptions[NIntegrate, WorkingPrecision -> 30]");
    ok("Precision[NIntegrate[Exp[-x^2], {x, 0, 1}]] == 30", "True");
    ok("Precision[NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> MachinePrecision]]",
       "MachinePrecision");
    run("SetOptions[NIntegrate, WorkingPrecision -> MachinePrecision]");
    ok("Precision[NIntegrate[Exp[-x^2], {x, 0, 1}]]", "MachinePrecision");

    run("SetOptions[NMinimize, WorkingPrecision -> 20]");
    ok("Precision[First[NMinimize[(x - 1)^2 + 3, x]]] == 20", "True");
    run("SetOptions[NMinimize, WorkingPrecision -> MachinePrecision]");
    ok("Precision[First[NMinimize[(x - 1)^2 + 3, x]]]", "MachinePrecision");

    run("SetOptions[FindRoot, MaxIterations -> 2]");
    ok("Check[FindRoot[Cos[x] - x, {x, 1}]; ok, failed]", "failed");
    run("SetOptions[FindRoot, MaxIterations -> Automatic]");    /* accepted: the default */
    ok("Check[FindRoot[Cos[x] - x, {x, 1}]; ok, failed]", "ok");
    run("SetOptions[FindRoot, MaxIterations -> 100, Jacobian -> Automatic]");
    ok("Check[FindRoot[Cos[x] - x, {x, 1}]; ok, failed]", "ok");
    ok("Check[FindRoot[Cos[x] - x, {x, 1}, Jacobian -> Automatic]; ok, failed]", "ok");

    run("SetOptions[NSum, WorkingPrecision -> 30]");
    ok("Precision[NSum[1/n^2, {n, 1, Infinity}]] == 30", "True");
    run("SetOptions[NSum, WorkingPrecision -> MachinePrecision]");
    /* NSumExtraTerms -> Automatic, the registered default, is accepted */
    ok("Check[NSum[1/n^2, {n, 1, Infinity}, NSumExtraTerms -> Automatic] == "
       "NSum[1/n^2, {n, 1, Infinity}], failed]", "True");

    run("SetOptions[NDSolve, MaxSteps -> 3]");
    ok("Check[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}]; ok, failed]", "failed");
    run("SetOptions[NDSolve, MaxSteps -> Automatic]");
    ok("Check[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}]; ok, failed]", "ok");
    /* AccuracyGoal -> Automatic, the registered default, is the default goal */
    ok("(y[1] /. First[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}]]) === "
       "(y[1] /. First[NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, AccuracyGoal -> Automatic]])",
       "True");
}

static void test_symbolic(void) {
    ok("SetOptions[Integrate, GenerateConditions -> False]",
       "{Assumptions :> $Assumptions, GenerateConditions -> False, GeneratedParameters -> None, "
        "PrincipalValue -> False, Method -> Automatic, TimeConstraint -> 3}");
    ok("Integrate[1/x, {x, a, b}]", "-Log[a] + Log[b]");
    run("SetOptions[Integrate, GenerateConditions -> Automatic]");
    ok("Integrate[1/x, {x, a, b}]",
       "ConditionalExpression[-Log[a] + Log[b], a < 0 && b < 0 || a > 0 && b > 0]");
}

/* A call no longer than an operator form of its head gets no option. */
static void test_operator_forms(void) {
    run("SetOptions[Cases, Heads -> True]");
    ok("Cases[f[a, b], _Symbol]", "{f, a, b}");
    ok("Cases[_Symbol][f[a, b]]", "{f, a, b}");
    ok("Cases[_Symbol]", "Cases[#1, _Symbol] &");
    run("SetOptions[Cases, Heads -> False]");
    ok("Cases[f[a, b], _Symbol]", "{a, b}");
    /* A head that reads Options[head] itself keeps doing so. */
    run("SetOptions[ReplaceRepeated, MaxIterations -> 5]");
    ok("Quiet[ReplaceRepeated[x, x -> x + 1]]", "5 + x");
    run("SetOptions[ReplaceRepeated, MaxIterations -> 65536]");
}

/* SetOptions refuses an option the head does not have. */
static void test_unknown_option(void) {
    ok("Quiet[SetOptions[FindFit, Foo -> 1]]", "SetOptions[FindFit, Foo -> 1]");
}

/* A silent decline of the call with options appended is retried as written. */
static void test_retry(void) {
    run("SetOptions[Sum, Method -> \"NoSuchMethod\"]");
    unsigned long r0 = options_inject_retry_count();
    ok("Sum[1/n^2, {n, 1, Infinity}]", "1/6 Pi^2");
    expect(options_inject_retry_count() == r0 + 1, "silent decline retried without the options");
    run("SetOptions[Sum, Method -> Automatic]");
}

static void test_leaks(void) {
    run("SetOptions[Expand, Modulus -> 2]");
    assert_eval_leak_free("Expand[(1 + x)^5]");
    run("SetOptions[Expand, Modulus -> 0]");
    run("SetOptions[FindMinimum, MaxIterations -> 7]");
    assert_eval_leak_free("Quiet[FindMinimum[fUndef, x]]");
    assert_eval_leak_free("FindMinimum[(x - 1)^2, {x, 3}]");
    run("SetOptions[FindMinimum, MaxIterations -> 500]");
    run("SetOptions[Cases, Heads -> True]");
    assert_eval_leak_free("{Cases[f[a, b], _Symbol], Cases[_Symbol]}");
    run("SetOptions[Cases, Heads -> False]");
    run("SetOptions[Sum, Method -> \"NoSuchMethod\"]");
    assert_eval_leak_free("Sum[1/n^2, {n, 1, Infinity}]");
    run("SetOptions[Sum, Method -> Automatic]");
    assert_eval_leak_free("SetOptions[NIntegrate, WorkingPrecision -> 20]; "
                          "SetOptions[NIntegrate, WorkingPrecision -> MachinePrecision]");
    printf("PASS: leak-free\n");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    test_mute_messages();
    test_plain_path();
    test_expand();
    test_findminimum();
    test_fitting();
    test_numeric();
    test_symbolic();
    test_operator_forms();
    test_unknown_option();
    test_retry();
    test_leaks();
    printf("All SetOptions dispatch tests passed.\n");
    return 0;
}
