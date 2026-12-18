/*
 * test_rootapproximant.c — RootApproximant: recognising an approximate number
 * as an algebraic number (src/poly/rootapproximant.c).
 *
 * Every recognised value is checked from first principles, never against a
 * recorded oracle: the answer r must agree with the input x to the input's
 * precision,
 *     |N[r, 120] - SetPrecision[x, 120]| <= 10^-(Precision[x] - 3) |x|,
 * and where the input was built from a known algebraic number, the answer must
 * be that number (r === RootReduce[exact]), and its degree is read off
 * MinimalPolynomial.  Exact printed forms are pinned only where the canonical
 * form is unambiguous (rationals, quadratic radicals, a Root of a stated
 * minimal polynomial).
 */

#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "parse.h"
#include "print.h"
#include "flint_bridge.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static Expr* eval_str(const char* src) {
    Expr* parsed = parse_expression(src);
    ASSERT(parsed != NULL);
    Expr* e = evaluate(parsed);
    expr_free(parsed);
    return e;
}

/* eval(input) prints as `expected`. */
static void check(const char* input, const char* expected) {
    Expr* e = eval_str(input);
    char* s = expr_to_string(e);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, s);
        exit(1);
    }
    free(s);
    expr_free(e);
}

static void check_true(const char* input) { check(input, "True"); }

/* RootApproximant[x (, extra)] agrees with x to x's precision. */
static void check_agrees(const char* x, const char* extra) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             "With[{xx = %s}, With[{r = RootApproximant[xx%s%s]}, "
             "Abs[N[r, 120] - SetPrecision[xx, 120]] <= "
             "10^(-(N[Precision[xx]] - 3)) Abs[xx]]]",
             x, extra ? ", " : "", extra ? extra : "");
    check_true(buf);
}

/* RootApproximant[N[exact, digits]] recovers exactly RootReduce[exact]. */
static void check_recovers(const char* exact, const char* digits) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             "RootApproximant[N[%s%s%s]] === RootReduce[%s]",
             exact, digits ? ", " : "", digits ? digits : "", exact);
    check_true(buf);
}

/* The degree of RootApproximant's answer. */
static void check_degree(const char* call, const char* deg) {
    char buf[2048];
    snprintf(buf, sizeof buf, "Exponent[MinimalPolynomial[%s, tt], tt]", call);
    check(buf, deg);
}

static void test_machine_basics(void) {
    check("RootApproximant[1.4142135623730951]", "Sqrt[2]");
    check("RootApproximant[1.7320508075688772]", "Sqrt[3]");
    check("RootApproximant[N[GoldenRatio]]", "1/2 (1 + Sqrt[5])");
    check("RootApproximant[0.333333333333333]", "1/3");
    check("RootApproximant[0.142857142857143]", "1/7");
    check("RootApproximant[0.1234]", "617/5000");
    check("RootApproximant[-0.7071067811865476]", "-1/Sqrt[2]");
    check("RootApproximant[-2.5]", "-5/2");
    check("RootApproximant[-3.]", "-3");
    check_recovers("Sqrt[3] + Sqrt[7]", NULL);
    check("RootApproximant[N[Sqrt[3] + Sqrt[7]]]", "Root[16 - 20 #1^2 + #1^4 &, 4]");
    check_recovers("Root[#^5 - # - 1 &, 1]", NULL);
    check_recovers("2^(1/5)", NULL);
    check_recovers("Exp[2 Pi I/7]", NULL);
    check_recovers("1 - 5^(1/3)", NULL);
    printf("  machine basics OK\n");
}

static void test_arbitrary_precision(void) {
    check("RootApproximant[N[2^(1/3) + 1, 50]]", "Root[-3 + 3 #1 - 3 #1^2 + #1^3 &, 1]");
    check("RootApproximant[N[1 + 3^(1/3), 40]]", "Root[-4 + 3 #1 - 3 #1^2 + #1^3 &, 1]");
    check("RootApproximant[1.41421356237309504880168872421`30]", "Sqrt[2]");
    check_recovers("7^(1/6) - 1", "60");

    /* degree 8: out of reach at machine precision, recovered at 30 digits */
    check("RootApproximant[N[Sqrt[2] + Sqrt[3] + Sqrt[7]]] === RootReduce[Sqrt[2] + Sqrt[3] + Sqrt[7]]",
          "False");
    check_agrees("N[Sqrt[2] + Sqrt[3] + Sqrt[7]]", NULL);
    check_recovers("Sqrt[2] + Sqrt[3] + Sqrt[7]", "30");
    check_recovers("Sqrt[2] + Sqrt[3] + Sqrt[7]", "100");

    /* degree 12: out of reach at machine precision, recovered at 100 digits */
    check("RootApproximant[N[2^(1/4) + 3^(1/3)]] === RootReduce[2^(1/4) + 3^(1/3)]", "False");
    check_agrees("N[2^(1/4) + 3^(1/3)]", NULL);
    check_recovers("2^(1/4) + 3^(1/3)", "100");
    check_degree("RootApproximant[N[2^(1/4) + 3^(1/3), 100]]", "12");
    printf("  arbitrary precision OK\n");
}

static void test_complex(void) {
    check("RootApproximant[N[1 + I Sqrt[3]]]", "1 + I Sqrt[3]");
    check("RootApproximant[N[(1 - I Sqrt[7])/2]]", "1/2 (1 - I Sqrt[7])");
    check("RootApproximant[0.5 I]", "1/2*I");
    check("RootApproximant[1.25 + 0.5 I]", "5/4 + 1/2*I");
    check_recovers("(1 + 2 I)/3 + Sqrt[2] I", "40");
    check_degree("RootApproximant[N[(1 + 2 I)/3 + Sqrt[2] I, 40]]", "4");
    check_recovers("2^(1/3) (-1 + I Sqrt[3])/2", NULL);
    check_agrees("N[Exp[I]]", NULL);
    printf("  complex OK\n");
}

static void test_degree_bound(void) {
    /* n = 1 is a rational; n = 2 at most a quadratic; both still agree */
    check("Head[RootApproximant[N[Sqrt[3] + Sqrt[7]], 1]]", "Rational");
    check_agrees("N[Sqrt[3] + Sqrt[7]]", "1");
    check_agrees("N[Sqrt[3] + Sqrt[7]]", "2");
    check("Exponent[MinimalPolynomial[RootApproximant[N[Sqrt[3] + Sqrt[7]], 2], tt], tt] <= 2",
          "True");
    check("RootApproximant[N[Sqrt[3] + Sqrt[7]], 4]", "Root[16 - 20 #1^2 + #1^4 &, 4]");
    check("RootApproximant[N[Sqrt[3] + Sqrt[7]], 3] === RootReduce[Sqrt[3] + Sqrt[7]]", "False");
    check("RootApproximant[N[Sqrt[11]], 1000]", "Sqrt[11]");
    /* a per-degree cost lowers the degree of a non-algebraic answer */
    check("Exponent[MinimalPolynomial[RootApproximant[N[E, 20], Method -> {\"DegreeCost\" -> 40}], tt], tt] <= "
          "Exponent[MinimalPolynomial[RootApproximant[N[E, 20]], tt], tt]", "True");
    check("RootApproximant[N[Sqrt[5], 30], Method -> {\"DegreeCost\" -> 5}]", "Sqrt[5]");
    printf("  degree bound OK\n");
}

static void test_edge_cases(void) {
    check("RootApproximant[0]", "0");
    check("RootApproximant[0.]", "0");
    check("RootApproximant[1.]", "1");
    check("RootApproximant[1.*^20]", "100000000000000000000");
    check("IntegerQ[RootApproximant[1.*^300]]", "True");
    check_agrees("1.*^300", NULL);
    check_agrees("1.*^-300", NULL);
    check_agrees("-7.25*^-200", NULL);
    check("RootApproximant[1.*^-6]", "1/1000000");
    printf("  edge cases OK\n");
}

static void test_exact_input(void) {
    check("RootApproximant[3]", "3");
    check("RootApproximant[-2/7]", "-2/7");
    check("RootApproximant[123456789012345678901234567890]", "123456789012345678901234567890");
    check("RootApproximant[1/2 + I/3]", "1/2 + 1/3*I");
    /* other exact numbers go through a machine approximation */
    check("RootApproximant[Sqrt[6]]", "Sqrt[6]");
    check("RootApproximant[Root[#^5 - # - 1 &, 1]]", "Root[-1 - #1 + #1^5 &, 1]");
    check("RootApproximant[AlgebraicNumber[Sqrt[3], {2, 1}]]", "2 + Sqrt[3]");
    check("RootApproximant[GoldenRatio]", "1/2 (1 + Sqrt[5])");
    check_agrees("N[Catalan]", NULL);
    printf("  exact input OK\n");
}

static void test_unevaluated_and_messages(void) {
    check("RootApproximant[y]", "RootApproximant[y]");
    check("RootApproximant[y + 1.5]", "RootApproximant[1.5 + y]");
    check("RootApproximant[\"s\"]", "RootApproximant[\"s\"]");
    check("Check[RootApproximant[1.5, 0], \"msg\"]", "\"msg\"");
    check("Check[RootApproximant[1.5, -3], \"msg\"]", "\"msg\"");
    check("Check[RootApproximant[1.5, 2.5], \"msg\"]", "\"msg\"");
    check("Check[RootApproximant[1.5, n], \"msg\"]", "\"msg\"");
    check("Quiet[RootApproximant[1.5, 0]]", "RootApproximant[1.5, 0]");
    check("Check[RootApproximant[], \"msg\"]", "\"msg\"");
    check("Check[RootApproximant[1.5, 2, 3], \"msg\"]", "\"msg\"");
    check("Attributes[RootApproximant]", "{Listable, Protected}");
    printf("  unevaluated / messages OK\n");
}

static void test_lists(void) {
    check("RootApproximant[{1.5, 0.25, -0.75}]", "{3/2, 1/4, -3/4}");
    check("RootApproximant[{N[Sqrt[2]], N[Sqrt[3]]}]", "{Sqrt[2], Sqrt[3]}");
    check("Developer`PackedArrayQ[N[Range[8]/4]]", "True");
    check("RootApproximant[N[Range[8]/4]]", "{1/4, 1/2, 3/4, 1, 5/4, 3/2, 7/4, 2}");
    check("RootApproximant[N[Sqrt[Range[4]]]]", "{1, Sqrt[2], Sqrt[3], 2}");
    check("RootApproximant[{1.5, N[Sqrt[2]]}, 2]", "{3/2, Sqrt[2]}");
    printf("  lists OK\n");
}

/* Transcendental input still answers, agrees, and is fast. */
static void test_transcendental_and_timing(void) {
    check_agrees("N[Pi]", NULL);
    check_agrees("N[E]", NULL);
    check_agrees("N[Pi, 30]", NULL);
    check_agrees("N[Log[2], 50]", NULL);
    check("NumericQ[RootApproximant[N[Pi]]]", "True");
    check("Exponent[MinimalPolynomial[RootApproximant[N[E]], tt], tt] <= 8", "True");

    const char* inputs[] = {
        "RootApproximant[N[Pi]]", "RootApproximant[N[E]]",
        "RootApproximant[N[EulerGamma]]", "RootApproximant[N[Sqrt[2] + Sqrt[3] + Sqrt[7]]]",
        "RootApproximant[N[Exp[I]]]", "RootApproximant[N[Sqrt[3] + Sqrt[7]]]",
        "RootApproximant[N[Pi], 8]", "RootApproximant[1.*^300]",
    };
    for (size_t i = 0; i < sizeof inputs / sizeof inputs[0]; i++) {
        const int reps = 20;
        clock_t t0 = clock();
        for (int k = 0; k < reps; k++) {
            Expr* e = eval_str(inputs[i]);
            expr_free(e);
        }
        double ms = 1000.0 * (double)(clock() - t0) / CLOCKS_PER_SEC / reps;
        printf("    %-55s %.3f ms\n", inputs[i], ms);
        ASSERT_MSG(ms < 100.0, "%s took %.1f ms (limit 100)", inputs[i], ms);
    }
    printf("  transcendental / timing OK\n");
}

static void test_no_leaks(void) {
    assert_eval_leak_free("RootApproximant[N[Sqrt[3] + Sqrt[7]]]");
    assert_eval_leak_free("RootApproximant[N[Pi]]");
    assert_eval_leak_free("RootApproximant[N[1 + I Sqrt[3], 30]]");
    assert_eval_leak_free("RootApproximant[{0.5, 1.*^-300}]");
    printf("  leak-free OK\n");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();

    if (!flint_bridge_available()) {
        printf("FLINT not compiled in (USE_FLINT off); skipping RootApproximant tests.\n");
        return 0;
    }

    test_machine_basics();
    test_arbitrary_precision();
    test_complex();
    test_degree_bound();
    test_edge_cases();
    test_exact_input();
    test_unevaluated_and_messages();
    test_lists();
    test_transcendental_and_timing();
    test_no_leaks();

    printf("All RootApproximant tests passed.\n");
    return 0;
}
