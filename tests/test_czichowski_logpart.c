/* test_czichowski_logpart.c — Czichowski's log part (Bronstein, Symbolic
 * Integration I, Theorem 2.6.1) as public data, and the pinned
 * Method -> {"BronsteinRational", "LogPart" -> "Czichowski"} route.
 *
 * Coverage:
 *   * Integrate`CzichowskiLogPart[A, D, x(, t)]: the reduced lex (x > t)
 *     Groebner basis, the {Q_i, S_i} pairs, the RootSum log part and its
 *     derivative check, on
 *       - SI I Example 2.6.1 (one pair, Q = 4 t^2 + 1);
 *       - Czichowski 1995 Example 3.2, corrected: the third basis element has
 *         28 t (the paper prints 68 t), and the rational log is
 *         Log[x^3 + 2 x + 1] (the paper prints x^3 + 2 x + 49/9);
 *       - Czichowski 1995 Example 3.3 (three pairs, repeated residues);
 *       - an algebraic residue: 1/(x^3 + x + 1), Q = 31 t^3 - 3 t - 1;
 *       - the basis agrees with GroebnerBasis[{D, A - t D'}, {x, t}];
 *       - invalid input stays unevaluated with a message.
 *   * Every log part is verified independently here by differentiation
 *     (PossibleZeroQ[D[LogPart, x] - A/D]), not only by the "Verified" key.
 *   * "RealForm" -> None keeps a quadratic residue factor as a RootSum and
 *     folds no Log pair into an ArcTanh.
 *   * A pinned Czichowski that cannot apply (a coefficient outside Q) leaves
 *     the integral unevaluated with Integrate::czdec -- no silent fallback to
 *     Lazard-Rioboo-Trager -- and the message is seen by Check[] and muted by
 *     Quiet[].
 */

#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void run_eq(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, expected) != 0)
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
    ASSERT_STR_EQ(got, expected);
    free(got);
    expr_free(e);
    expr_free(res);
}

/* "LogPart" of CzichowskiLogPart[A, D, x] differentiates back to A/D, and the
 * function's own "Verified" agrees. */
static void assert_logpart_verifies(const char* A, const char* D) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "With[{c = Integrate`CzichowskiLogPart[%s, %s, x]}, "
             "{PossibleZeroQ[D[c[\"LogPart\"], x] - (%s)/(%s)], c[\"Verified\"]}]",
             A, D, A, D);
    run_eq(buf, "{True, True}");
}

/* SI I Example 2.6.1: B = {4 t^2 + 1, x^3 + 2 t x^2 - 3 x - 4 t}. */
static void test_si1_example_2_6_1(void) {
    const char* A = "x^4 - 3 x^2 + 6";
    const char* D = "x^6 - 5 x^4 + 5 x^2 + 4";
    run_eq("Integrate`CzichowskiLogPart[x^4 - 3 x^2 + 6, x^6 - 5 x^4 + 5 x^2 + 4, x][\"Basis\"]",
           "{1 + 4 t^2, -4 t - 3 x + 2 t x^2 + x^3}");
    run_eq("Integrate`CzichowskiLogPart[x^4 - 3 x^2 + 6, x^6 - 5 x^4 + 5 x^2 + 4, x][\"Pairs\"]",
           "{{1 + 4 t^2, -4 t - 3 x + 2 t x^2 + x^3}}");
    run_eq("Integrate`CzichowskiLogPart[x^4 - 3 x^2 + 6, x^6 - 5 x^4 + 5 x^2 + 4, x][\"LogPart\"]",
           "RootSum[1 + 4 #1^2 &, Log[-3 x + x^3 - 4 #1 + 2 x^2 #1] #1 &]");
    assert_logpart_verifies(A, D);
}

/* Czichowski 1995, Example 3.2, with the corrected basis and first log. */
static void test_czichowski_example_3_2(void) {
    const char* A = "3 x^5 + 6 x^3 + 3 x^2 + 4 x + 3";
    const char* D = "x^6 + 3 x^4 + 2 x^3 + 2 x^2 + 3 x + 1";
    char buf[1024];
    snprintf(buf, sizeof(buf), "Integrate`CzichowskiLogPart[%s, %s, x][\"Basis\"]", A, D);
    run_eq(buf, "{1 + 2 t - 3 t^2 - 31 t^3 + 31 t^4, -4 - 27 t + 93 t^2 - 62 t^3 - 9 x + 9 t x, "
                "12 + 28 t - 62 t^2 + 31 t^3 + 18 x + 9 x^3}");
    /* the basis factors as Theorem 2.6.1 says: P_1 = (t - 1)(31 t^3 - 3 t - 1),
     * P_2 = (t - 1)(9 x - 62 t^2 + 31 t + 4) */
    snprintf(buf, sizeof(buf), "Factor /@ Take[Integrate`CzichowskiLogPart[%s, %s, x][\"Basis\"], 2]", A, D);
    run_eq(buf, "{(-1 + t) (-1 - 3 t + 31 t^3), -(-1 + t) (-4 - 31 t + 62 t^2 - 9 x)}");
    snprintf(buf, sizeof(buf), "Integrate`CzichowskiLogPart[%s, %s, x][\"Pairs\"][[All, 1]]", A, D);
    run_eq(buf, "{-1 - 3 t + 31 t^3, -1 + t}");
    snprintf(buf, sizeof(buf), "Integrate`CzichowskiLogPart[%s, %s, x][\"LogPart\"]", A, D);
    run_eq(buf, "Log[1 + 2 x + x^3] + RootSum[-1 - 3 #1 + 31 #1^3 &, Log[4/9 + x + 31/9 #1 - 62/9 #1^2] #1 &]");
    assert_logpart_verifies(A, D);
}

/* Czichowski 1995, Example 3.3: 3 log(x^3 - 9 x) + 2 log(x^2 - 4) + log(x + 1). */
static void test_czichowski_example_3_3(void) {
    const char* A = "14 x^5 + 13 x^4 - 112 x^3 - 99 x^2 + 144 x + 108";
    const char* D = "x^6 + x^5 - 13 x^4 - 13 x^3 + 36 x^2 + 36 x";
    char buf[1024];
    snprintf(buf, sizeof(buf), "Length[Integrate`CzichowskiLogPart[%s, %s, x][\"Basis\"]]", A, D);
    run_eq(buf, "4");
    snprintf(buf, sizeof(buf), "Integrate`CzichowskiLogPart[%s, %s, x][\"LogPart\"]", A, D);
    run_eq(buf, "Log[1 + x] + 2 Log[-4 + x^2] + 3 Log[-9 x + x^3]");
    assert_logpart_verifies(A, D);
}

/* An algebraic residue: 1/(x^3 + x + 1), D irreducible, so m = 2 and
 * R_1 = 31 t^3 - 3 t - 1 is irreducible (Czichowski's Theorem 1.1 (iv)). */
static void test_algebraic_residue(void) {
    run_eq("Integrate`CzichowskiLogPart[1, x^3 + x + 1, x][\"Basis\"]",
           "{-1 - 3 t + 31 t^3, 4 + 31 t - 62 t^2 + 9 x}");
    run_eq("Integrate`CzichowskiLogPart[1, x^3 + x + 1, x, z][\"Pairs\"]",
           "{{-1 - 3 z + 31 z^3, 4/9 + x + 31/9 z - 62/9 z^2}}");
    assert_logpart_verifies("1", "x^3 + x + 1");
    /* Kauers' Example 1 and SI I's degree-14 example */
    assert_logpart_verifies("x^3 + 9 x^2 - 18 x + 9", "x^4 - 17 x^2 - 18");
    assert_logpart_verifies("7 x^13 + 10 x^8 + 4 x^7 - 7 x^6 - 4 x^3 - 4 x^2 + 3 x + 3",
                            "x^14 - 2 x^8 - 2 x^7 - 2 x^4 - 4 x^3 - x^2 + 2 x + 1");
    /* the basis is GroebnerBasis's own */
    run_eq("With[{A = x^3 + 9 x^2 - 18 x + 9, D0 = x^4 - 17 x^2 - 18}, "
           "Integrate`CzichowskiLogPart[A, D0, x][\"Basis\"] === GroebnerBasis[{D0, A - t D[D0, x]}, {x, t}]]",
           "True");
    /* a common factor of A and D cancels first */
    run_eq("Integrate`CzichowskiLogPart[x + 1, x^2 - 1, x][\"LogPart\"]", "Log[-1 + x]");
}

/* Invalid input: unevaluated, with Integrate`CzichowskiLogPart::args. */
static void test_invalid_input(void) {
    run_eq("Quiet[Integrate`CzichowskiLogPart[1, x^2 + a, x]]",
           "Integrate`CzichowskiLogPart[1, a + x^2, x]");
    run_eq("Check[Integrate`CzichowskiLogPart[1, (x - 1)^2, x], $Failed]", "$Failed");
    run_eq("Check[Integrate`CzichowskiLogPart[x^3, x^2 + 1, x], $Failed]", "$Failed");
    run_eq("Check[Integrate`CzichowskiLogPart[1, x^2 + 1, x, x], $Failed]", "$Failed");
}

/* RealForm -> None: a quadratic residue factor stays a RootSum (no ArcTanh, no
 * Sqrt), and two rational-residue logs are not folded into an ArcTanh. */
static void test_realform_none(void) {
    const char* m = "Method -> {\"BronsteinRational\", \"LogPart\" -> \"Czichowski\", \"RealForm\" -> None}";
    char buf[1024];
    snprintf(buf, sizeof(buf), "Integrate[1/(x^2 - 2), x, %s]", m);
    run_eq(buf, "RootSum[-1 + 8 #1^2 &, Log[x - 4 #1] #1 &]");
    snprintf(buf, sizeof(buf),
             "With[{f = (x^3 + 9 x^2 - 18 x + 9)/(x^4 - 17 x^2 - 18)}, With[{F = Integrate[f, x, %s]}, "
             "{PossibleZeroQ[D[F, x] - f], FreeQ[F, ArcTanh | ArcTan | Sqrt[_] | Power[_, 1/2]], FreeQ[F, RootSum]}]]", m);
    run_eq(buf, "{True, True, False}");
    snprintf(buf, sizeof(buf),
             "With[{f = (7 x^13 + 10 x^8 + 4 x^7 - 7 x^6 - 4 x^3 - 4 x^2 + 3 x + 3)/"
             "(x^14 - 2 x^8 - 2 x^7 - 2 x^4 - 4 x^3 - x^2 + 2 x + 1)}, With[{F = Integrate[f, x, %s]}, "
             "{PossibleZeroQ[D[F, x] - f], FreeQ[F, ArcTanh | Power[_, 1/2]], FreeQ[F, RootSum]}]]", m);
    run_eq(buf, "{True, True, False}");
    /* the default log part too: Log pairs stay Logs */
    run_eq("Integrate[1/(x^2 - 1), x, Method -> {\"BronsteinRational\", \"RealForm\" -> None}]",
           "1/2 Log[-1 + x] - 1/2 Log[1 + x]");
    /* and without RealForm -> None the real form is unchanged */
    run_eq("Integrate[1/(x^2 - 2), x, Method -> {\"BronsteinRational\", \"LogPart\" -> \"Czichowski\"}]",
           "-ArcTanh[x/Sqrt[2]]/Sqrt[2]");
}

/* A pinned Czichowski that does not apply: unevaluated with Integrate::czdec. */
static void test_pinned_decline(void) {
    const char* m = "Method -> {\"BronsteinRational\", \"LogPart\" -> \"Czichowski\"}";
    char buf[1024];
    snprintf(buf, sizeof(buf), "Quiet[Integrate[1/(x^2 + a), x, %s]]", m);
    run_eq(buf, "Integrate[1/(a + x^2), x, Method -> {\"BronsteinRational\", \"LogPart\" -> \"Czichowski\"}]");
    snprintf(buf, sizeof(buf), "Check[Integrate[1/(x^2 + Sqrt[2]), x, %s], $Failed]", m);
    run_eq(buf, "$Failed");
    snprintf(buf, sizeof(buf), "Check[Integrate[1/(x^2 + Sqrt[2]), x, %s], $Failed, Integrate::czdec]", m);
    run_eq(buf, "$Failed");
    snprintf(buf, sizeof(buf), "Check[Quiet[Integrate[x/(x^3 + I), x, %s]], $Failed]", m);
    run_eq(buf, "Integrate[x/(I + x^3), x, Method -> {\"BronsteinRational\", \"LogPart\" -> \"Czichowski\"}]");
    snprintf(buf, sizeof(buf), "Check[Integrate`BronsteinRational[1/(x^2 + a), x, \"LogPart\" -> \"Czichowski\"], $Failed]");
    run_eq(buf, "$Failed");
    /* over Q it closes, without a message */
    snprintf(buf, sizeof(buf), "With[{f = 1/(x^3 + x + 1)}, Check[PossibleZeroQ[D[Integrate[f, x, %s], x] - f], $Failed]]", m);
    run_eq(buf, "True");
    /* the other log parts still serve parameters */
    run_eq("Integrate[1/(x^2 + a), x, Method -> {\"BronsteinRational\", \"LogPart\" -> \"RothsteinTrager\"}]",
           "ArcTan[x/Sqrt[a]]/Sqrt[a]");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();   /* the declines below are expected; Check[] still sees them */

    TEST(test_si1_example_2_6_1);
    TEST(test_czichowski_example_3_2);
    TEST(test_czichowski_example_3_3);
    TEST(test_algebraic_residue);
    TEST(test_invalid_input);
    TEST(test_realform_none);
    TEST(test_pinned_decline);

    printf("All Czichowski log-part tests passed.\n");
    return 0;
}
