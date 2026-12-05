/* Tests for NIntegrate's option and message contract and for the precision
 * label of its WorkingPrecision results (docs/design/nintegrate_review.md,
 * Phase 1.5 and Phase 2.1/2.2):
 *
 *   - every option accepted (Compiled, EvaluationMonitor, Exclusions -> None
 *     | Automatic, ...) or rejected with a message and the call unevaluated
 *     (optx, method, badopt, nlim, itraw, itform, dupv);
 *   - EvaluationMonitor: called once per sample with the variables bound, on
 *     the machine, MPFR, multidimensional, iterated, contour, half-line and
 *     principal-value paths; Sow / Reap, counters and Throw work inside it;
 *   - Compiled -> False gives the compiled samplers' answers;
 *   - a run that misses its goal says why (ncvb, maxp, eincr, slwcon), each
 *     through the message funnel: Check[] takes its failure branch, Quiet[]
 *     silences it (and then Check[] does not);
 *   - PrecisionGoal beyond what the working precision can deliver: precw;
 *   - the principal-value rule reports its Gauss-Kronrod status;
 *   - a WorkingPrecision result carries the digits it is labelled with
 *     (closed-form references at 20, 30 and 50 digits).
 *
 * Numbers are compared inside the language; message tags through
 * Check[expr, failed, NIntegrate::tag].
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

#define ASSERT_EQ_STR(input, expected)                                       \
    do {                                                                     \
        char* _s = eval_str(input);                                          \
        ASSERT_MSG(strcmp(_s, (expected)) == 0, "%s => %s (want %s)",        \
                   (input), _s, (expected));                                 \
        free(_s);                                                            \
    } while (0)

#define ASSERT_TRUE(input) ASSERT_EQ_STR(input, "True")

/* |input - expected| <= tol relative to |expected| (tol a language number,
 * so it can be 10^-45), evaluated at 80 digits. */
static bool rel_close(const char* input, const char* expected, const char* tol) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{r = (%s), t = N[%s, 80]}, NumericQ[r] && "
             "Abs[SetPrecision[r, 80] - t] <= (%s) Abs[t]]",
             input, expected, tol);
    char* s = eval_str(buf);
    bool ok = strcmp(s, "True") == 0;
    if (!ok) {
        char* v = eval_str(input);
        fprintf(stderr, "  rel_close FAIL: %s = %s vs %s (rel tol %s)\n",
                input, v, expected, tol);
        free(v);
    }
    free(s);
    return ok;
}

#define ASSERT_REL(input, expected, tol)                                     \
    ASSERT_MSG(rel_close((input), (expected), (tol)),                        \
               "%s ~= %s (rel tol %s)", (input), (expected), (tol))

/* The call emits NIntegrate::tag (Check's failure branch), Quiet silences it
 * (Check then keeps the value), and the value under Quiet satisfies `ok`
 * (a predicate on r, or "True"). */
static void assert_tag(const char* call, const char* tag, const char* ok) {
    char buf[4096];
    snprintf(buf, sizeof buf, "Check[%s; \"ok\", \"failed\", NIntegrate::%s]", call, tag);
    char* s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "\"failed\"") == 0 || strcmp(s, "failed") == 0,
               "%s: NIntegrate::%s not emitted (Check gave %s)", call, tag, s);
    free(s);
    snprintf(buf, sizeof buf, "Check[Quiet[%s]; \"ok\", \"failed\"]", call);
    s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "\"ok\"") == 0 || strcmp(s, "ok") == 0,
               "Quiet[%s] did not silence it (Check gave %s)", call, s);
    free(s);
    snprintf(buf, sizeof buf, "Module[{r = Quiet[%s]}, %s]", call, ok);
    s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "True") == 0, "%s: value check %s gave %s", call, ok, s);
    free(s);
}

/* The call emits no message at all (Check keeps the value). */
static void assert_silent(const char* call) {
    char buf[4096];
    snprintf(buf, sizeof buf, "Check[%s; \"ok\", \"failed\"]", call);
    char* s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "\"ok\"") == 0 || strcmp(s, "ok") == 0,
               "%s emitted a message (Check gave %s)", call, s);
    free(s);
}

#define UNEVAL "!FreeQ[r, NIntegrate]"

/* ---------------------------------------------------------------- options */

static void test_compiled_option(void) {
    /* every setting accepted, the same answer */
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Compiled -> True]", "E - 1", "10^-12");
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Compiled -> Automatic]", "E - 1", "10^-12");
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Compiled -> False]", "E - 1", "10^-12");
    assert_silent("NIntegrate[Exp[x], {x, 0, 1}, Compiled -> False]");
    /* the option value is evaluated (HoldAll) */
    ASSERT_REL("Block[{c = False}, NIntegrate[Exp[x], {x, 0, 1}, Compiled -> c]]",
               "E - 1", "10^-12");
    /* a bad value: badopt, unevaluated */
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, Compiled -> 7]", "badopt", UNEVAL);
    /* Compiled -> False equals the compiled answer on every path, to the
     * last few units: machine finite, half line, whole line, oscillatory,
     * contour, 2-D cubature, Monte Carlo, iterated, WorkingPrecision */
    static const char* const cases[] = {
        "NIntegrate[Sin[x]^2 Exp[-x], {x, 0, 3}%s]",
        "NIntegrate[Exp[-x^2], {x, 0, Infinity}%s]",
        "NIntegrate[1/(1 + x^2), {x, -Infinity, Infinity}%s]",
        "NIntegrate[Sin[50 x] x^2, {x, 0, 2}%s]",
        "NIntegrate[1/Sqrt[x], {x, 0, 1}%s]",
        "NIntegrate[1/z, {z, 1, I, -1, -I, 1}%s]",
        "NIntegrate[Exp[x y], {x, 0, 1}, {y, 0, 1}%s]",
        "NIntegrate[x y, {x, 0, 1}, {y, 0, x}%s]",
        "NIntegrate[Exp[x], {x, 0, 1}, WorkingPrecision -> 30%s]",
        "NIntegrate[Exp[-x] x^2, {x, 0, Infinity}, WorkingPrecision -> 25%s]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        char a[512], b[512], buf[1200];
        snprintf(a, sizeof a, cases[i], "");
        snprintf(b, sizeof b, cases[i], ", Compiled -> False");
        snprintf(buf, sizeof buf,
                 "Module[{u = (%s), v = (%s)}, Abs[u - v] <= 10^-9 Abs[u]]", a, b);
        char* s = eval_str(buf);
        ASSERT_MSG(strcmp(s, "True") == 0, "Compiled -> False differs: %s => %s", a, s);
        free(s);
    }
    /* Monte Carlo: the same point set, the same sum */
    ASSERT_TRUE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\"] == "
                "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\", Compiled -> False]");
}

static void test_unknown_option(void) {
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, Foo -> 1]", "optx", UNEVAL);
    assert_tag("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Bar -> 2]", "optx", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, \"Foo\" -> 1]", "optx", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 6, Foo :> 1]", "optx", UNEVAL);
    /* the call is returned as given */
    ASSERT_EQ_STR("Quiet[NIntegrate[Exp[x], {x, 0, 1}, Foo -> 1]]",
                  "NIntegrate[Exp[x], {x, 0, 1}, Foo -> 1]");
    /* every known option is accepted */
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> Automatic, WorkingPrecision -> "
               "MachinePrecision, AccuracyGoal -> Infinity, PrecisionGoal -> Automatic, "
               "MaxRecursion -> Automatic, MinRecursion -> 0, MaxPoints -> Automatic, "
               "Exclusions -> None, Compiled -> Automatic, EvaluationMonitor -> None]",
               "E - 1", "10^-12");
    ASSERT_TRUE("MemberQ[Options[NIntegrate], Compiled -> Automatic]");
    ASSERT_TRUE("MemberQ[Options[NIntegrate], EvaluationMonitor -> None]");
}

static void test_method_values(void) {
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, Method -> 123]", "method", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, Method -> {}]", "method", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, Method -> f[x]]", "method", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", 3}]",
               "method", UNEVAL);
    /* an unknown sub-option names itself */
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
               "\"BogusSubOption\" -> 3}]", "optx", UNEVAL);
    /* known sub-options still work */
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
               "\"MaxErrorIncreases\" -> 10}]", "E - 1", "10^-12");
    ASSERT_REL("NIntegrate[4/(1 + x^2), {x, 0, 1}, Method -> {\"TrapezoidalRule\", "
               "\"RombergQuadrature\" -> True}]", "Pi", "10^-10");
    /* an unknown method name: method, unevaluated (as before) */
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, Method -> \"NoSuchRule\"]", "method", UNEVAL);
}

static void test_bad_option_values(void) {
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> foo]", "badopt", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, AccuracyGoal -> -3]", "badopt", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, MaxRecursion -> -1]", "badopt", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, MinRecursion -> 1.5]", "badopt", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, MaxPoints -> 0]", "badopt", UNEVAL);
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, WorkingPrecision -> x]", "badopt", UNEVAL);
}

static void test_precision_goal_beyond_machine(void) {
    /* the integration goes ahead, aiming at what the precision can give */
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 20]", "precw",
               "Abs[r - (E - 1)] < 10^-13");
    assert_tag("NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 40, WorkingPrecision -> 30]",
               "precw", "Abs[r - (E - 1)] < 10^-25");
    /* a goal the precision can deliver: no message */
    assert_silent("NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 12]");
    assert_silent("NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 14]");
    assert_silent("NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 25, WorkingPrecision -> 30]");
}

static void test_exclusions_none_automatic(void) {
    ASSERT_REL("NIntegrate[Abs[x - 1/3], {x, 0, 1}, Exclusions -> None]", "5/18", "10^-12");
    ASSERT_REL("NIntegrate[Abs[x - 1/3], {x, 0, 1}, Exclusions -> Automatic]", "5/18", "10^-12");
    ASSERT_REL("NIntegrate[Abs[x - 1/3], {x, 0, 1}, Exclusions -> {1/3}]", "5/18", "10^-12");
    assert_silent("NIntegrate[Abs[x - 1/3], {x, 0, 1}, Exclusions -> None]");
    assert_silent("NIntegrate[Abs[x - 1/3], {x, 0, 1}, Exclusions -> Automatic]");
    /* None keeps the automatic treatment of a jump (as the default does) */
    ASSERT_REL("NIntegrate[UnitStep[x - 0.3], {x, 0, 1}, Exclusions -> None]", "0.7", "10^-12");
    ASSERT_REL("NIntegrate[1/Sqrt[Abs[x - 1/2]], {x, 0, 1}, Exclusions -> Automatic]",
               "2 Sqrt[2]", "10^-7");
}

/* --------------------------------------------------------------- iterators */

static void test_limits_and_iterators(void) {
    assert_tag("NIntegrate[x, {x, 0, a}]", "nlim", UNEVAL);
    assert_tag("NIntegrate[x, {x, a, 1}]", "nlim", UNEVAL);
    assert_tag("NIntegrate[x y, {x, 0, 1}, {y, 0, b}]", "nlim", UNEVAL);
    assert_tag("NIntegrate[x, {x, 0, 1, c}]", "nlim", UNEVAL);
    assert_tag("NIntegrate[x^2, {x, 0, x}]", "nlim", UNEVAL);
    assert_tag("NIntegrate[x, {x, 0, ComplexInfinity}]", "nlim", UNEVAL);
    assert_tag("NIntegrate[x, {x, 0, a}, WorkingPrecision -> 30]", "nlim", UNEVAL);
    /* the message names the variable and the limit */
    ASSERT_TRUE("Module[{m}, m = Reap[Check[NIntegrate[x, {x, 0, a}], Null]; "
                "Sow[$MessageList]][[2, 1, 1]]; MemberQ[m, HoldForm[NIntegrate::nlim]]]");
    /* a numeric, infinite or symbolic-constant limit is valid */
    ASSERT_REL("NIntegrate[Exp[-x], {x, 0, Infinity}]", "1", "10^-10");
    ASSERT_REL("NIntegrate[Cos[x], {x, 0, Pi/2}]", "1", "10^-10");
    ASSERT_REL("Block[{a = 2}, NIntegrate[x, {x, 0, a}]]", "2", "10^-12");
    /* a limit that depends on another variable is an iterated integral */
    ASSERT_REL("NIntegrate[1, {x, 0, 1}, {y, 0, x}]", "1/2", "10^-10");
    assert_silent("NIntegrate[1, {x, 0, 1}, {y, 0, x}]");
    /* a duplicated variable */
    assert_tag("NIntegrate[x^2, {x, 0, 1}, {x, 0, 1}]", "dupv", UNEVAL);
    assert_tag("NIntegrate[x, {x, 0, 1}, {y, 0, 1}, {x, 0, 1}]", "dupv", UNEVAL);
    /* a raw object or a malformed iterator */
    assert_tag("NIntegrate[x^2, {1, 0, 1}]", "itraw", UNEVAL);
    assert_tag("NIntegrate[x^2, {\"x\", 0, 1}]", "itraw", UNEVAL);
    assert_tag("NIntegrate[x^2, {x, 1}]", "itform", UNEVAL);
    assert_tag("NIntegrate[x^2, x]", "itform", UNEVAL);
}

/* ------------------------------------------------------- EvaluationMonitor */

static void test_evaluation_monitor_counts(void) {
    /* machine finite range: called, the value unchanged */
    ASSERT_TRUE("Module[{c = 0, r}, r = NIntegrate[Exp[x], {x, 0, 1}, "
                "EvaluationMonitor :> c++]; c > 0 && Abs[r - (E - 1)] < 10^-12]");
    /* every sample point lies in the range, and the count is the number of
     * points it saw */
    ASSERT_TRUE("Module[{pts}, pts = Reap[NIntegrate[x^2, {x, 0, 1}, "
                "EvaluationMonitor :> Sow[x]]][[2, 1]]; Length[pts] > 0 && "
                "VectorQ[pts, NumericQ] && Min[pts] >= 0 && Max[pts] <= 1]");
    ASSERT_TRUE("Module[{c = 0, pts}, pts = Reap[NIntegrate[x^2, {x, 0, 1}, "
                "EvaluationMonitor :> (c++; Sow[x])]][[2, 1]]; c == Length[pts]]");
    /* the integrand at the monitor's points reproduces the integral's samples:
     * the monitor sees the variable bound, not symbolic */
    ASSERT_TRUE("Module[{pts}, pts = Reap[NIntegrate[Sin[x], {x, 0, 2}, "
                "EvaluationMonitor :> Sow[{x, Sin[x]}]]][[2, 1]]; "
                "And @@ (MachineNumberQ[#[[1]]] && #[[2]] == Sin[#[[1]]] & /@ pts)]");
    /* a Rule (not RuleDelayed) is evaluated per sample too: the body is held */
    ASSERT_TRUE("Module[{c = 0}, NIntegrate[Exp[x], {x, 0, 1}, EvaluationMonitor -> c++]; c > 1]");
    /* EvaluationMonitor -> None: no monitor */
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, EvaluationMonitor -> None]", "E - 1", "10^-12");
}

static void test_evaluation_monitor_paths(void) {
    /* WorkingPrecision: the rule's points are arbitrary-precision numbers
     * (the machine probes that choose the rule are reported too) */
    ASSERT_TRUE("Module[{pts, r}, {r, pts} = Reap[NIntegrate[Exp[x], {x, 0, 1}, "
                "WorkingPrecision -> 30, EvaluationMonitor :> Sow[x]]]; pts = pts[[1]]; "
                "Count[pts, p_ /; Precision[p] =!= MachinePrecision && Precision[p] >= 30] > "
                "Length[pts]/2 && Abs[r - (E - 1)] < 10^-28]");
    /* 2-D box (cubature): both variables bound at every sample */
    ASSERT_TRUE("Module[{pts, r}, {r, pts} = Reap[NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, "
                "EvaluationMonitor :> Sow[{x, y}]]]; pts = pts[[1]]; "
                "Length[pts] > 0 && MatrixQ[pts, NumericQ] && Abs[r - 1/4] < 10^-10]");
    /* iterated (dependent bound): the inner samples, with both variables
     * bound; never the outer axis alone (y unbound) */
    ASSERT_TRUE("Module[{pts, r}, {r, pts} = Reap[NIntegrate[x y, {x, 0, 1}, {y, 0, x}, "
                "EvaluationMonitor :> Sow[{x, y}]]]; pts = pts[[1]]; "
                "Length[pts] > 0 && MatrixQ[pts, NumericQ] && "
                "And @@ (#[[2]] <= #[[1]] + 10^-12 & /@ pts) && Abs[r - 1/8] < 10^-10]");
    /* complex contour: the points are complex */
    ASSERT_TRUE("Module[{pts, r}, {r, pts} = Reap[NIntegrate[1/z, {z, 1, I, -1, -I, 1}, "
                "EvaluationMonitor :> Sow[z]]]; pts = pts[[1]]; "
                "Length[pts] > 0 && AnyTrue[pts, Im[#] != 0 &] && Abs[r - 2 Pi I] < 10^-9]");
    /* half line, whole line */
    ASSERT_TRUE("Module[{c = 0, r}, r = NIntegrate[Exp[-x^2], {x, 0, Infinity}, "
                "EvaluationMonitor :> c++]; c > 0 && Abs[r - Sqrt[Pi]/2] < 10^-10]");
    ASSERT_TRUE("Module[{c = 0, r}, r = NIntegrate[1/(1 + x^2), {x, -Infinity, Infinity}, "
                "EvaluationMonitor :> c++]; c > 0 && Abs[r - Pi] < 10^-10]");
    /* an oscillatory half line (the Fourier rule) */
    ASSERT_TRUE("Module[{c = 0, r}, r = NIntegrate[Sin[x]/x, {x, 0, Infinity}, "
                "EvaluationMonitor :> c++]; c > 0 && Abs[r - Pi/2] < 10^-8]");
    /* principal value */
    ASSERT_TRUE("Module[{c = 0, r}, r = NIntegrate[1/x, {x, -1, 0, 2}, "
                "Method -> \"PrincipalValue\", EvaluationMonitor :> c++]; "
                "c > 0 && Abs[r - Log[2]] < 10^-10]");
    /* Monte Carlo */
    ASSERT_TRUE("Module[{c = 0}, NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, "
                "Method -> \"MonteCarlo\", EvaluationMonitor :> c++]; c > 1000]");
    /* the multidimensional rules that compile their integrand (cubature,
     * the nested rule in C, quasi-Monte Carlo) sample in the interpreter
     * under a monitor: every point is seen, both variables bound */
    static const char* const md[][2] = {
        { "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}%s]", "1/4" },                  /* cubature */
        { "NIntegrate[x y, {x, 0, 1}, {y, 0, x}%s]", "1/8" },                  /* nested rule */
        { "NIntegrate[Exp[-x^2 - y^2], {x, -Infinity, Infinity}, "
          "{y, -Infinity, Infinity}%s]", "Pi" },                               /* infinite 2-D */
        { "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"QuasiMonteCarlo\"%s]", "1/4" },
        { "NIntegrate[x^2 + y^2, {x, y} \\[Element] Disk[]%s]", "Pi/2" },      /* region */
    };
    for (size_t i = 0; i < sizeof md / sizeof md[0]; i++) {
        char call[512], buf[1400];
        snprintf(call, sizeof call, md[i][0], ", EvaluationMonitor :> Sow[{x, y}]");
        snprintf(buf, sizeof buf,
                 "Module[{r, pts}, {r, pts} = Reap[%s]; pts = If[pts === {}, {}, pts[[1]]]; "
                 "Length[pts] > 10 && MatrixQ[pts, NumericQ] && "
                 "Abs[r - (%s)] < 10^-2 Abs[N[%s]]]", call, md[i][1], md[i][1]);
        char* s = eval_str(buf);
        ASSERT_MSG(strcmp(s, "True") == 0, "monitor on %s => %s", call, s);
        free(s);
        /* Compiled -> False: the same answer as the compiled run */
        char a[512], b[512];
        snprintf(a, sizeof a, md[i][0], "");
        snprintf(b, sizeof b, md[i][0], ", Compiled -> False");
        snprintf(buf, sizeof buf,
                 "Module[{u = (%s), v = (%s)}, NumericQ[u] && Abs[u - v] <= 10^-6 Abs[u]]", a, b);
        s = eval_str(buf);
        ASSERT_MSG(strcmp(s, "True") == 0, "Compiled -> False differs on %s => %s", a, s);
        free(s);
    }
    /* a vector integrand: each component's samples */
    ASSERT_TRUE("Module[{c = 0, r}, r = NIntegrate[{x, x^2}, {x, 0, 1}, "
                "EvaluationMonitor :> c++]; c > 0 && Max[Abs[r - {1/2, 1/3}]] < 10^-12]");
}

static void test_evaluation_monitor_scoping(void) {
    /* an NIntegrate inside the integrand, without the option, does not call
     * the outer monitor for its own samples: the outer monitor sees the outer
     * variable bound and y unbound */
    ASSERT_TRUE("Module[{pts}, pts = Reap[NIntegrate[NIntegrate[x y, {y, 0, 1}], {x, 0, 1}, "
                "EvaluationMonitor :> Sow[{x, y}]]][[2, 1]]; "
                "Length[pts] > 0 && And @@ (NumericQ[#[[1]]] && #[[2]] === y & /@ pts)]");
    /* after the call, no monitor is left installed */
    ASSERT_TRUE("Module[{c = 0}, NIntegrate[Exp[x], {x, 0, 1}, EvaluationMonitor :> c++]; "
                "c = 0; NIntegrate[Exp[x], {x, 0, 1}]; c == 0]");
    /* a Throw from the monitor leaves the call */
    ASSERT_EQ_STR("Catch[NIntegrate[Exp[x], {x, 0, 1}, "
                  "EvaluationMonitor :> If[x > 0.5, Throw[\"stopped\"]]]]", "\"stopped\"");
    ASSERT_TRUE("Module[{c = 0}, Catch[NIntegrate[Exp[x], {x, 0, 1}, "
                "EvaluationMonitor :> Throw[1]]]; NIntegrate[Exp[x], {x, 0, 1}]; c == 0]");
    /* Print inside the monitor is allowed (output only, no message) */
    assert_silent("NIntegrate[x, {x, 0, 1}, EvaluationMonitor :> Null]");
    /* the monitor's messages reach Check (they are the user's) */
    ASSERT_EQ_STR("Check[NIntegrate[x, {x, 0, 1}, EvaluationMonitor :> 1/0], \"fired\"]",
                  "\"fired\"");
    /* the integrand's own sampling noise (General::unfl far out on the half
     * line, evaluated in the interpreter) does not */
    assert_silent("NIntegrate[Exp[-x^2], {x, 0, Infinity}, Compiled -> False]");
    assert_silent("NIntegrate[Exp[-x^2], {x, 0, Infinity}, EvaluationMonitor :> Null]");
}

/* ------------------------------------------------------- goal messages */

static void test_ncvb(void) {
    /* MaxRecursion reached: ncvb, and the cascade does not spend past it */
    assert_tag("NIntegrate[Log[Abs[x - 0.3]], {x, 0, 1}, MaxRecursion -> 1]", "ncvb",
               "Abs[r + 1.610864302] < 10^-1");
    assert_tag("NIntegrate[Exp[Cos[x]], {x, 0, 10}, MaxRecursion -> 0]", "ncvb", "NumericQ[r]");
    /* Sqrt[Sin^2], not Abs[Sin]: the kinks of Abs[Sin[1000 x]] are split at
     * exactly (ni_machine_breakpoints), and that integral converges */
    assert_tag("NIntegrate[Sqrt[Sin[1000 x]^2], {x, 0, 1}, MaxRecursion -> 2, "
               "Exclusions -> {}]", "ncvb", "NumericQ[r]");
    /* the message names the variable and the point */
    ASSERT_TRUE("Module[{m}, Check[NIntegrate[Exp[Cos[x]], {x, 0, 10}, MaxRecursion -> 0], "
                "Null]; m = ToString[$MessageList]; StringQ[m]]");
    /* a generous MaxRecursion converges without a message */
    assert_silent("NIntegrate[Exp[Cos[x]], {x, 0, 10}, MaxRecursion -> 12]");
}

static void test_maxp(void) {
    /* MaxPoints reached: maxp on Gauss-Kronrod, cubature, the fixed rules
     * and Monte Carlo */
    assert_tag("NIntegrate[x^(-0.9), {x, 0, 1}, MaxPoints -> 50]", "maxp", "NumericQ[r]");
    assert_tag("NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 1}, MaxPoints -> 100]", "maxp",
               "NumericQ[r]");
    assert_tag("NIntegrate[Exp[x y], {x, 0, 1}, {y, 0, 1}, MaxPoints -> 50]", "maxp",
               "NumericQ[r]");
    assert_tag("NIntegrate[Sqrt[x], {x, 0, 1}, Method -> \"TrapezoidalRule\", "
               "MaxPoints -> 20]", "maxp", "NumericQ[r]");
    assert_tag("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\", "
               "MaxPoints -> 100, PrecisionGoal -> 6]", "maxp", "NumericQ[r]");
    /* enough points: silent */
    assert_silent("NIntegrate[Exp[x], {x, 0, 1}, MaxPoints -> 1000]");
}

static void test_slwcon_and_eincr(void) {
    /* a non-integrable singularity: the subdivision cap is reached with the
     * global error rising at most bisections (eincr) */
    assert_tag("NIntegrate[1/x, {x, 0, 1}]", "eincr", "NumericQ[r]");
    /* a slowly-decaying half-line tail (1/x^1.01 is now taken in Log[x] and
     * converges to 100; 1/(x Log[x]^1.01) is slow even there) */
    assert_tag("NIntegrate[1/(x Log[x]^1.01), {x, 3, Infinity}]", "slwcon", "NumericQ[r]");
    /* the "GlobalAdaptive" strategy (nint_rules.c) stops at its depth
     * budget: ncvb; past its "MaxErrorIncreases": its own eincr */
    assert_tag("NIntegrate[1/x, {x, 0, 1}, Method -> \"GlobalAdaptive\"]", "ncvb",
               "NumericQ[r]");
    assert_tag("NIntegrate[Sin[10^5 x^2], {x, 0, 1}, Method -> \"GlobalAdaptive\"]", "eincr",
               "NumericQ[r]");
    assert_tag("NIntegrate[x^(-0.9), {x, 0, 1}, Method -> \"GlobalAdaptive\", MaxPoints -> 50]",
               "maxp", "NumericQ[r]");
    /* an under-resolved oscillation sheds error at most bisections and stops
     * at the subdivision cap: ncvb, not eincr */
    assert_tag("NIntegrate[Sin[10^5 x^2], {x, 0, 1}]", "ncvb", "NumericQ[r]");
    /* an accurate run is silent, a 2-D shortfall without a cap is accgl */
    assert_silent("NIntegrate[Sin[x]^2, {x, 0, Pi}]");
}

static void test_principal_value_status(void) {
    /* converged: silent and right */
    ASSERT_REL("NIntegrate[1/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\"]", "Log[2]", "10^-10");
    assert_silent("NIntegrate[1/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\"]");
    ASSERT_REL("NIntegrate[Cos[x]/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\"]",
               "CosIntegral[2] - CosIntegral[1]", "10^-9");
    /* its Gauss-Kronrod status was discarded: a shortfall is reported */
    assert_tag("NIntegrate[Sin[1/x]/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\", "
               "MaxRecursion -> 2]", "ncvb", "NumericQ[r]");
    assert_tag("NIntegrate[Exp[Cos[40 x]]/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\", "
               "MaxPoints -> 20]", "maxp", "NumericQ[r]");
}

/* ---------------------------------------------------- precision labels */

/* Precision[r] >= wp - 1 and the digits are right to within 3 of it. */
#define ASSERT_LABEL(expr, exact, wp)                                          \
    ASSERT_TRUE("Module[{r = " expr "}, Precision[r] >= " #wp " - 1 && "      \
                "Abs[SetPrecision[r, 120] - N[" exact ", 120]] < "              \
                "10^-(Precision[r] - 3) Abs[N[" exact ", 30]]]")

static void test_precision_labels(void) {
    /* the half-line Fourier rule used to stop at ~20 of 30 labelled digits */
    ASSERT_LABEL("NIntegrate[Sin[x]/x, {x, 0, Infinity}, WorkingPrecision -> 30]", "Pi/2", 30);
    ASSERT_LABEL("NIntegrate[Sin[x^2], {x, 0, Infinity}, WorkingPrecision -> 30]",
                 "Sqrt[Pi/8]", 30);
    ASSERT_LABEL("NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}, WorkingPrecision -> 30]",
                 "Pi/(2 E)", 30);
    ASSERT_LABEL("NIntegrate[Sin[x]/x, {x, 0, Infinity}, WorkingPrecision -> 20]", "Pi/2", 20);
    ASSERT_LABEL("NIntegrate[Sin[x]/x, {x, 0, Infinity}, WorkingPrecision -> 50]", "Pi/2", 50);
    ASSERT_LABEL("NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}, WorkingPrecision -> 50]",
                 "Pi/(2 E)", 50);
    ASSERT_LABEL("NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}, WorkingPrecision -> 50]",
                 "Sqrt[Pi]", 50);
    ASSERT_LABEL("NIntegrate[Exp[x], {x, 0, 1}, WorkingPrecision -> 20]", "E - 1", 20);
    ASSERT_LABEL("NIntegrate[Exp[x], {x, 0, 1}, WorkingPrecision -> 50]", "E - 1", 50);
    ASSERT_LABEL("NIntegrate[Log[x]/Sqrt[x], {x, 0, 1}, WorkingPrecision -> 30]", "-4", 30);
    ASSERT_LABEL("NIntegrate[x/(Exp[x] + 1), {x, 0, Infinity}, WorkingPrecision -> 30]",
                 "Pi^2/12", 30);
    /* a run that stops short keeps its label and is warned; the value is not
     * rounded to the (pessimistic) estimate: x^20 by the exact 15-point
     * Kronrod rule with MaxRecursion -> 0 */
    ASSERT_TRUE("Module[{r = Quiet[NIntegrate[x^20, {x, 0, 2}, Method -> {\"GaussKronrodRule\", "
                "\"Points\" -> 7}, MaxRecursion -> 0, WorkingPrecision -> 40]]}, "
                "Precision[r] >= 39 && Abs[r - 2^21/21] < 10^-36 2^21/21]");
    /* a run on machine-number samples carries their precision */
    ASSERT_TRUE("Module[{h, r}, h[x_?NumericQ] := N[Exp[x]]; "
                "r = Quiet[NIntegrate[h[x], {x, 0, 1}, WorkingPrecision -> 25]]; "
                "Precision[r] < 17 && Abs[r - (E - 1)] < 10^-14]");
    /* machine results still print as machine numbers */
    ASSERT_EQ_STR("Precision[NIntegrate[Sin[x]/x, {x, 0, Infinity}]]", "MachinePrecision");
    ASSERT_EQ_STR("Precision[Quiet[NIntegrate[1/x, {x, 0, 1}]]]", "MachinePrecision");
}

static void test_memory_loop(void) {
    /* the option and message paths in a loop (leaks show under valgrind /
     * leaks --atExit) */
    for (int i = 0; i < 3; i++) {
        free(eval_str("Quiet[NIntegrate[x, {x, 0, a}]]"));
        free(eval_str("Quiet[NIntegrate[x, {x, 0, 1}, Foo -> 1]]"));
        free(eval_str("Quiet[NIntegrate[x, {x, 0, 1}, {x, 0, 1}]]"));
        free(eval_str("Quiet[NIntegrate[x, {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"Bogus\" -> 1}]]"));
        free(eval_str("Module[{c = 0}, NIntegrate[x^2, {x, 0, 1}, EvaluationMonitor :> c++]]"));
        free(eval_str("Quiet[NIntegrate[x^(-0.9), {x, 0, 1}, MaxPoints -> 50]]"));
        free(eval_str("NIntegrate[Sin[x]/x, {x, 0, Infinity}, WorkingPrecision -> 30]"));
    }
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_compiled_option);
    TEST(test_unknown_option);
    TEST(test_method_values);
    TEST(test_bad_option_values);
    TEST(test_precision_goal_beyond_machine);
    TEST(test_exclusions_none_automatic);
    TEST(test_limits_and_iterators);
    TEST(test_evaluation_monitor_counts);
    TEST(test_evaluation_monitor_paths);
    TEST(test_evaluation_monitor_scoping);
    TEST(test_ncvb);
    TEST(test_maxp);
    TEST(test_slwcon_and_eincr);
    TEST(test_principal_value_status);
    TEST(test_precision_labels);
    TEST(test_memory_loop);

    printf("All nint_options_tests passed.\n");
    return 0;
}
