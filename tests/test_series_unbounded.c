/*
 * test_series_unbounded.c -- Series expands to any order it is asked for.
 *
 * There is no fixed ceiling on the order, the term count, or the number of
 * widening rounds: large orders through the FLINT arithmetic, every kernel
 * past its old table size (Taylor-via-D, the outer Taylor composition, the
 * MeijerG Slater sum), the symbolic series inverse past its old term caps,
 * deep cancellations whose needed internal order is derived rather than
 * doubled, and identically zero inputs settled by the zero test.  The only
 * stops are the user's: TimeConstrained, MemoryConstrained.
 *
 * Coefficients are checked against independent closed forms (1/n!,
 * Fibonacci, the Bernoulli form of Tan, binomials); symbolic results
 * numerically, f - Normal[s] at a point near the expansion point.
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "message.h"
#include "core.h"
#include "test_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static bool g_setup_done = false;
static void setup_full(void) {
    symtab_init();
    core_init();
    if (!g_setup_done) {
        const char* ups[] = { ".", "..", "../..", "../../..", "../../../..", NULL };
        for (int i = 0; ups[i]; i++) {
            char path[256];
            snprintf(path, sizeof(path), "%s/src/internal/init.m", ups[i]);
            if (access(path, F_OK) == 0) {
                (void)!chdir(ups[i]);
                break;
            }
        }
        g_setup_done = true;
    }
    Expr* c = parse_expression("Get[\"src/internal/init.m\"]");
    if (c) {
        Expr* r = evaluate(c);
        expr_free(c);
        if (r) expr_free(r);
    }
}

static void assert_fullform(const char* input, const char* expected) {
    assert_eval_eq(input, expected, 1);
}

static void assert_true(const char* input) {
    assert_eval_eq(input, "True", 1);
}

/* Large orders, each coefficient against an independent formula. */
static void test_large_orders(void) {
    assert_fullform("With[{s = Series[Exp[x], {x, 0, 2000}]}, "
                    "{s[[5]], SeriesCoefficient[s, 2000] == 1/2000!}]",
                    "List[2001, True]");
    assert_fullform("With[{s = Series[1/(1 - x - x^2), {x, 0, 3000}]}, "
                    "{s[[5]], SeriesCoefficient[s, 3000] == Fibonacci[3001]}]",
                    "List[3001, True]");
    assert_fullform("With[{s = Series[Tan[x], {x, 0, 301}]}, {s[[5]], SeriesCoefficient[s, 301] == "
                    "(-1)^150 2^302 (2^302 - 1) BernoulliB[302]/302!}]",
                    "List[302, True]");
    /* Puiseux and at Infinity */
    assert_fullform("With[{s = Series[Sqrt[x + x^2 + x^3], {x, 0, 300}]}, {s[[4]], s[[5]], s[[6]]}]",
                    "List[1, 601, 2]");
    assert_fullform("With[{s = Series[Sqrt[x^2 + 1] - x, {x, Infinity, 301}]}, "
                    "{s[[5]], SeriesCoefficient[s, 301] == Binomial[1/2, 151]}]",
                    "List[302, True]");
    /* a symbolic centre */
    assert_fullform("With[{s = Series[Exp[x], {x, a, 200}]}, {s[[5]], s[[3, 201]] === E^a/200!}]",
                    "List[201, True]");
    /* a very negative order needs no slots at all (it reported General::nomem) */
    assert_fullform("Series[1/x^100, {x, 0, -90}]",
                    "SeriesData[x, 0, List[1], -100, -89, 1]");
}

/* Kernels past their old term tables: Taylor-via-D stopped at 20 terms, the
 * outer Taylor composition likewise, and the MeijerG Slater sum at 40 (the
 * series then had wrong coefficients past x^40). */
static void test_kernels_past_old_tables(void) {
    assert_fullform("With[{s = Series[f[x], {x, 0, 30}]}, {s[[5]], s[[3, 31]] === Derivative[30][f][0]/30!}]",
                    "List[31, True]");
    assert_fullform("With[{s = Series[Erf[Sqrt[x]], {x, 0, 30}]}, {s[[5]], s[[6]]}]",
                    "List[61, 2]");
    assert_true("With[{f = 2 x^(1/2) BesselK[1, 2 Sqrt[x]]}, With[{s = Series[f, {x, 0, 45}]}, "
                "Abs[N[(Normal[s] - f) /. x -> 1/2, 300]] < 10^-120]]");
}

/* The symbolic series inverse computes the full order: it used to stop early
 * (an O-term below the request) once a numerator outgrew a size budget. */
static void test_symbolic_inverse(void) {
    assert_true("With[{s = Series[1/(1 + a x + b x^2 + Sin[x]), {x, 0, 60}]}, s[[5]] == 61 && "
                "Block[{$MaxExtraPrecision = 2000}, Abs[N[(Normal[s] - 1/(1 + a x + b x^2 + Sin[x])) /. "
                "{a -> 1/3, b -> 1/7, x -> 1/50}, 300]] < 10^-90]]");
    assert_true("With[{s = Series[1/(a + Sin[x]), {x, 0, 60}]}, s[[5]] == 61 && "
                "Block[{$MaxExtraPrecision = 2000}, Abs[N[(Normal[s] - 1/(a + Sin[x])) /. "
                "{a -> 2, x -> 1/10}, 300]] < 10^-70]]");
    /* a short expansion keeps its unexpanded spelling */
    assert_fullform("Series[1/(1 + (1 + a) x + b x^2), {x, 0, 2}]",
                    "SeriesData[x, 0, List[1, Plus[-1, Times[-1, a]], "
                    "Plus[Times[-1, Plus[-1, Times[-1, a]], Plus[1, a]], Times[-1, b]]], 0, 3, 1]");
}

/* Deep cancellation: the internal order is derived from the valuation of the
 * part that vanished, not doubled under a work budget. */
static void test_deep_cancellation(void) {
    assert_fullform("With[{s = Series[1/(Sin[x] - x)^3, {x, 0, 100}]}, {s[[4]], s[[5]]}]",
                    "List[-9, 101]");
    assert_fullform("Series[x^500/(1 - x), x -> 0]", "SeriesData[x, 0, List[1], 500, 501, 1]");
    assert_fullform("Series[(Sin[x] - x)^40, x -> 0][[4]]", "120");
    assert_fullform("Series[1/(Tan[Sin[x]] - Sin[Tan[x]]), {x, 0, 0}][[4]]", "-7");
    /* a denominator that vanishes to x^165, through a composition written out
     * as a sum: the common inner argument gives the valuation 11 * 15 */
    assert_true("Module[{f, g}, "
                "f[x_] = Tan[Tanh[Sin[x]]] + Tanh[Sin[Tan[x]]] + Sin[Tan[Tanh[x]]] - Tan[Sin[Tanh[x]]] - "
                "Sin[Tanh[Tan[x]]] - Tanh[Tan[Sin[x]]] - Tan[Sinh[Tanh[x]]] - Sinh[Tanh[Tan[x]]] - "
                "Tanh[Tan[Sinh[x]]] + Tan[Tanh[Sinh[x]]] + Tanh[Sinh[Tan[x]]] + Sinh[Tan[Tanh[x]]]; "
                "g[x_] = Sinh[Tanh[Sin[x]]] + Tanh[Sin[Sinh[x]]] + Sin[Sinh[Tanh[x]]] - Sinh[Sin[Tanh[x]]] - "
                "Sin[Tanh[Sinh[x]]] - Tanh[Sinh[Sin[x]]] - Tan[Sinh[Sin[x]]] - Sinh[Sin[Tan[x]]] - "
                "Sin[Tan[Sinh[x]]] + Tan[Sin[Sinh[x]]] + Sin[Sinh[Tan[x]]] + Sinh[Tan[Sin[x]]]; "
                "Normal[Series[f[g[x]]/g[f[x]], {x, 0, 0}]] === "
                "(7769/3274425) (4/63)^15/((4/63) (7769/3274425)^11)]");
    /* a power whose leading exponent passes int64 is zero to the order asked */
    assert_fullform("Series[(x^3 + a x^4)^40, {x, 0, 3}]", "SeriesData[x, 0, List[], 4, 4, 1]");
    /* SeriesCoefficient re-expands until the coefficient is determined */
    assert_true("SeriesCoefficient[Exp[x], {x, 0, 500}] == 1/500!");
    assert_fullform("SeriesCoefficient[1/(Sin[x] - x)^3, {x, 0, 40}] === "
                    "SeriesCoefficient[Series[1/(Sin[x] - x)^3, {x, 0, 41}], 40]", "True");
}

/* Identically zero inputs are settled by the zero test, quickly. */
static void test_identically_zero(void) {
    assert_fullform("Series[Sin[x]^2 + Cos[x]^2 - 1, {x, 0, 50}]", "SeriesData[x, 0, List[], 51, 51, 1]");
    /* the leading-term form of an identically zero input is its value */
    assert_fullform("Series[Sin[x]^2 + Cos[x]^2 - 1, x -> 0]", "0");
    /* a denominator that is identically zero declines (no endless widening) */
    assert_fullform("Head[Quiet[Series[1/(Sin[x]^2 + Cos[x]^2 - 1), {x, 0, 3}]]]", "Series");
    /* an essential singularity declines structurally */
    assert_fullform("Head[Series[Exp[-1/x^2], x -> 0]]", "Series");
}

/* The only stops are the user's constraints, and they stop promptly. */
static void test_constraints(void) {
    assert_true("With[{t = AbsoluteTiming[TimeConstrained[Series[Exp[x], {x, 0, 10^7}], 1]]}, "
                "t[[2]] === $Aborted && t[[1]] < 5]");
    assert_fullform("MemoryConstrained[Series[1/(1 - x - x^2), {x, 0, 10^6}], 10^7]", "$Aborted");
    assert_fullform("MemoryConstrained[Series[Exp[x], {x, 0, 10^8}], 10^8]", "$Aborted");
    /* and a fine Puiseux grid is expanded, not refused */
    assert_fullform("With[{s = Series[x^(1/1000) + x, {x, 0, 2}]}, {s[[5]], s[[6]]}]",
                    "List[2001, 1000]");
}

int main(void) {
    setup_full();
    TEST(test_large_orders);
    TEST(test_kernels_past_old_tables);
    TEST(test_symbolic_inverse);
    TEST(test_deep_cancellation);
    TEST(test_identically_zero);
    TEST(test_constraints);
    printf("All series unbounded tests passed.\n");
    return 0;
}
