/* test_rootsum_numberfield.c -- RootSum's Lagrange closed form when the
 * constants are nested radicals.
 *
 * D of the RootSum part of a Trager / GeneralisedGoursat answer is
 * Sum c(r)/(h - r) over the roots r of a polynomial with nested-radical
 * coefficients, h a radical of x.  The Lagrange engine (src/root.c) used to
 * assemble K A(rho)/d(rho) and Together it: a combine over the free ring
 * before any relation of the constants or of h was applied, 12-15 s of the
 * 15 s D of the klein-022 answer (benchmark 265, G-s11-sqrt-klein-022).  It now
 * takes the canonical form over the constant field K, built exactly as a tower
 * (simp_constfield): in the radical function field K(x)[h]/(h^2 - R) when a
 * radical of x is present, over K(x, ...) otherwise.  The answer is one
 * fraction in the caller's radicals; klein-022's nested constants all cancel.
 *
 * Usage: rootsum_numberfield_tests [data-dir]
 */
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

static char data_dir[1024] = "data/rootsum_numberfield";
static int n_checks = 0;

static char* eval_str(const char* input) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* s = expr_to_string_inputform_display(res);
    expr_free(res);
    expr_free(e);
    return s;
}

static void run_test_at(const char* input, const char* expected, int line) {
    char* s = eval_str(input);
    n_checks++;
    if (strcmp(s, expected) != 0)
        printf("FAIL (line %d): %s\n  expected: %s\n  got:      %s\n", line, input, expected, s);
    ASSERT_MSG(strcmp(s, expected) == 0, "line %d: %s: expected %s, got %s", line, input, expected, s);
    free(s);
}
#define RUN(in, ex) run_test_at((in), (ex), __LINE__)
#define TRUE_(in) run_test_at((in), "True", __LINE__)

/* a and b agree to 30 digits at three points (x complex, x real) */
static void num_equal_at(const char* a, const char* b, int line) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{na, nb}, And @@ Table[na = N[(%s) /. x -> p, 50]; nb = N[(%s) /. x -> p, 50];"
             " NumericQ[na] && NumericQ[nb] && Abs[na - nb] < 10^-30 (1 + Abs[nb]),"
             " {p, {7/3 + I/5, -11/4 + 3 I/7, 19/2}}]]", a, b);
    run_test_at(buf, "True", line);
}
#define NUM_EQUAL(a, b) num_equal_at((a), (b), __LINE__)

/* ---- the reported case: klein-022 ---- */
static void test_klein022(void) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             "(kF = Get[\"%s/klein022_antiderivative.m\"]; kf = Get[\"%s/klein022_integrand.m\"];"
             " kd0 = Get[\"%s/klein022_rootsum_derivative.m\"]; LeafCount[kF])",
             data_dir, data_dir, data_dir);
    RUN(buf, "1402");
    TRUE_("(krs = First[Cases[kF, _RootSum, {0, Infinity}]]; Exponent[krs[[1, 1]] /. Slot[1] -> t, t] == 32)");
    /* the closed form: every nested constant cancels, one fraction */
    TRUE_("(kd = D[krs, x]; FreeQ[kd, RootSum] && FreeQ[kd, Sqrt[7]] && LeafCount[kd] <= 120)");
    TRUE_("kd === kd0");
    NUM_EQUAL("kd", "kd0");
    /* the whole verification, D[F, x] - f, is fast and decided */
    TRUE_("PossibleZeroQ[D[kF, x] - kf]");
    TRUE_("First[AbsoluteTiming[D[krs, x]]] < 5");
}

/* ---- cbrt-second-level-011: an exact algebraic residual whose 200-bit
 * value is short of the rung by its own cancellation (terms ~2^243, powers up
 * to x^32 after D of the RootSum): PossibleZeroQ climbs instead of reading
 * the pinned plateau as a value (v0.6921). ---- */
static void test_cbrt011(void) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             "(cF = Get[\"%s/cbrt011_antiderivative.m\"]; cf = Get[\"%s/cbrt011_integrand.m\"];"
             " LeafCount[cF])", data_dir, data_dir);
    RUN(buf, "3492");
    TRUE_("PossibleZeroQ[D[cF, x] - cf]");
    /* genuine differences of the same shape stay False */
    RUN("PossibleZeroQ[D[cF, x] - cf + 1/10^20]", "False");
    RUN("PossibleZeroQ[D[cF, x] - cf + x/10^30]", "False");
}

/* ---- small cases with a closed form by the Lagrange identity ---- */
static void test_constant_field_only(void) {
    /* Sum 1/(x - r) = p'(x)/p(x): no radical of x, a rational function over K */
    TRUE_("With[{c = Sqrt[1 + Sqrt[2]]}, Together[D[RootSum[#^2 + # - c &, Log[x - #] &], x]"
          " - (2 x + 1)/(x^2 + x - c)] === 0]");
    TRUE_("FreeQ[D[RootSum[#^2 + # - Sqrt[1 + Sqrt[2]] &, Log[x - #] &], x], RootSum]");
}

static void test_radical_of_x(void) {
    /* Sum (h'/(h - r)) = h' p'(h)/p(h), h = Sqrt[1 + x^2] */
    TRUE_("PossibleZeroQ[D[RootSum[#^2 - Sqrt[1 + Sqrt[2]] &, Log[Sqrt[1 + x^2] - #] &], x]"
          " - 2 x/(1 + x^2 - Sqrt[1 + Sqrt[2]])]");
    /* Sum r h'/((h - r) p'(r)) = h' h/p(h), a cubic over Q(Sqrt[2], Sqrt[1 + Sqrt[2]]) */
    TRUE_("With[{h = Sqrt[x^3 - 2], c = Sqrt[23 + 17 Sqrt[2]]},"
          " PossibleZeroQ[D[RootSum[#^3 - c # - 1 &, # Log[Sqrt[x^3 - 2] - #]/(3 #^2 - c) &], x]"
          " - 3 x^2/(2 (h^3 - c h - 1))]]");
    NUM_EQUAL("D[RootSum[#^3 - Sqrt[23 + 17 Sqrt[2]] # - 1 &, # Log[Sqrt[x^3 - 2] - #]/(3 #^2 - Sqrt[23 + 17 Sqrt[2]]) &], x]",
              "3 x^2/(2 (Sqrt[x^3 - 2]^3 - Sqrt[23 + 17 Sqrt[2]] Sqrt[x^3 - 2] - 1))");
}

/* ---- N of a RootSum: one eigenvalue solve for all d roots (v0.6922) ---- */
static void test_numeric_rootsum(void) {
    /* klein-022's degree-32 RootSum at a point: each Root[p, k] used to re-run
     * the 32 x 32 MPFR QR (7 s machine, 29 s at 15 digits) */
    TRUE_("With[{v = N[krs /. x -> 37/19], w = N[krs /. x -> 37/19, 30]},"
          " Abs[v - (-0.680174761588 - 0.0367617111960 I)] < 10^-10 && Abs[w - v] < 10^-12]");
    TRUE_("First[AbsoluteTiming[N[krs /. x -> 37/19, 30]]] < 10");
    /* the shared solve keeps every k distinct and ordered: the roots of a
     * quintic sum to minus the next-to-leading coefficient */
    TRUE_("Abs[N[RootSum[#^5 - 3 #^2 + 7 # - 1 &, # &], 40]] < 10^-35");
    TRUE_("Abs[Total[Table[N[Root[#^5 - 3 #^2 + 7 # - 1 &, k], 30], {k, 5}]]] < 10^-25");
    TRUE_("Length[Union[Table[N[Root[#^5 - 3 #^2 + 7 # - 1 &, k], 20], {k, 5}]]] == 5");
}

/* ---- algebraic constants that are NOT nested beside a radical of x take the
 * field path too (v0.6923): the cbrt-second-level answers of benchmark 265
 * (17^(1/3), Sqrt[3] beside (x^3 - 2)^(1/3)) spent 10 of a 13 s D in
 * Together's radical-kernel gcds ---- */
static void test_plain_algebraic_beside_radical(void) {
    TRUE_("With[{h = (x^3 - 2)^(1/3), c = 2^(1/3)}, Module[{d = D[RootSum[#^3 - c # - 1 &,"
          " # Log[(x^3 - 2)^(1/3) - #]/(3 #^2 - c) &], x]},"
          " FreeQ[d, RootSum] && LeafCount[d] <= 140 && PossibleZeroQ[d - D[h, x] h/(h^3 - c h - 1)]]]");
    TRUE_("PossibleZeroQ[D[RootSum[#^2 - Sqrt[3] # - 1 &, Log[Sqrt[x^2 + 1] - #] &], x]"
          " - (x/Sqrt[x^2 + 1]) (2 Sqrt[x^2 + 1] - Sqrt[3])/(x^2 - Sqrt[3] Sqrt[x^2 + 1])]");
    NUM_EQUAL("D[RootSum[#^2 - Sqrt[3] # - 1 &, Log[Sqrt[x^2 + 1] - #] &], x]",
              "(x/Sqrt[x^2 + 1]) (2 Sqrt[x^2 + 1] - Sqrt[3])/(x^2 - Sqrt[3] Sqrt[x^2 + 1])");
}

/* ---- constants that are not nested: the Together path, unchanged ---- */
static void test_plain_constants_unchanged(void) {
    RUN("D[RootSum[#^2 - 2 &, Log[x - #] &], x]", "(2*x)/(-2 + x^2)");
    RUN("D[RootSum[#^3 + # + 1 &, Log[x - #] # &], x]", "(-3 - 2*x)/(1 + x + x^3)");
}

/* RootSum is {Protected}, as in the reference: its arguments evaluate, so a
 * Function-valued symbol is its Function.  As HoldAll, D[RootSum[p, g], x]
 * with g = Function[t, c Log[x - t]] (c assigned outside) was 0. */
static void test_function_valued_symbols(void) {
    RUN("Attributes[RootSum]", "{Protected}");
    RUN("ClearAll[rsc, rsg]; rsg = Function[t, rsc Log[x - t]]; rsc = 4; "
        "D[RootSum[#^3 + # + 1 &, rsg], x]", "(4 + 12*x^2)/(1 + x + x^3)");
    RUN("rsg3 = (rsc Log[x - #]) &; D[RootSum[#^3 + # + 1 &, rsg3], x]", "(4 + 12*x^2)/(1 + x + x^3)");
    RUN("rsp = #^3 + # + 1 &; D[RootSum[rsp, Log[x - #] &], x]", "(1 + 3*x^2)/(1 + x + x^3)");
    RUN("ClearAll[rsc]; D[RootSum[#^3 + # + 1 &, rsg], x]", "(rsc + 3*rsc*x^2)/(1 + x + x^3)");
    RUN("Head[RootSum[#^3 + # + 1 &, rsg]]", "RootSum");
}

int main(int argc, char** argv) {
    setbuf(stdout, NULL);
    printf("Starting rootsum_numberfield_tests\n");
    if (argc > 1) snprintf(data_dir, sizeof data_dir, "%s", argv[1]);
    symtab_init();
    core_init();

    TEST(test_klein022);
    TEST(test_cbrt011);
    TEST(test_numeric_rootsum);
    TEST(test_constant_field_only);
    TEST(test_radical_of_x);
    TEST(test_plain_algebraic_beside_radical);
    TEST(test_plain_constants_unchanged);
    TEST(test_function_valued_symbols);

    printf("All rootsum_numberfield tests passed (%d checks)\n", n_checks);
    return 0;
}
