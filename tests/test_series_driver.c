/*
 * test_series_driver.c -- regression tests for the top-level Series driver
 * and SeriesCoefficient:
 *
 *   - order widening at a symbolic expansion point (a short expansion is
 *     re-expanded instead of returned short);
 *   - the leading-term form x -> x0 when the leading term lies beyond the
 *     default internal order, and an expansion whose denominator vanishes to
 *     that order;
 *   - multivariate Series whose outer result is not a bare SeriesData;
 *   - complex-infinity expansion points;
 *   - SeriesCoefficient: indices past the computed O-term, nested specs,
 *     int64 index overflow, Infinity, SeriesData arguments, rational
 *     indices, the Assumptions option;
 *   - the printed base (x - x0) of a series about a complex point;
 *   - the message for an order too large to expand.
 *
 * Exact forms are compared as FullForm; where a form is not canonical the
 * test checks the residual numerically instead.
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

static void assert_outputform(const char* input, const char* expected) {
    assert_eval_eq(input, expected, 0);
}

/* A short expansion at a symbolic centre is re-expanded to the requested
 * O-term (it used to come back with nmax far below the request, or with
 * every term lost). */
static void test_symbolic_centre_widening(void) {
    assert_fullform("Series[(Sin[x] - Sin[a] - (x - a) Cos[a])/(x - a)^2, {x, a, 1}]",
                    "SeriesData[x, a, List[Times[Rational[-1, 2], Sin[a]], "
                    "Times[Rational[-1, 6], Cos[a]]], 0, 2, 1]");
    assert_fullform("Series[(Sin[x - a] - (x - a))/(x - a)^7, {x, a, 0}]",
                    "SeriesData[x, a, List[Rational[-1, 6], 0, Rational[1, 120], 0, "
                    "Rational[-1, 5040]], -4, 1, 1]");
    assert_fullform("With[{s = Series[1/(x - a)^14 Exp[x], {x, a, 0}]}, "
                    "{s[[4]], s[[5]], s[[3, -1]] === E^a/14!}]",
                    "List[-14, 1, True]");
    /* the Taylor-via-D kernel widens with the order (one term short before,
     * at a numeric centre too) */
    assert_fullform("Series[f[x]/x^3, {x, 0, 0}]",
                    "SeriesData[x, 0, List[f[0], Derivative[1][f][0], "
                    "Times[Rational[1, 2], Derivative[2][f][0]], "
                    "Times[Rational[1, 6], Derivative[3][f][0]]], -3, 1, 1]");
    assert_fullform("With[{s = Series[Gamma[x]/(x - a)^2, {x, a, 0}]}, {s[[4]], s[[5]]}]",
                    "List[-2, 1]");
    /* numeric residual at a = 3/7, along a real and a complex direction */
    assert_fullform("With[{f = (Sin[x - a] - (x - a))/(x - a)^7}, "
                    "With[{s = Normal[Series[f, {x, a, 0}]]}, "
                    "Abs[N[(f - s) /. {a -> 3/7, x -> 3/7 + 10^-4 Exp[2/5 I]}, 40]] < 10^-3]]",
                    "True");
}

/* The leading-term form finds a leading term beyond the default internal
 * order (it used to answer with an empty series, Normal 0). */
static void test_leading_term_high_order(void) {
    assert_fullform("Series[x^13/(1 - x), x -> 0]", "SeriesData[x, 0, List[1], 13, 14, 1]");
    assert_fullform("Series[x^20, x -> 0]", "SeriesData[x, 0, List[1], 20, 21, 1]");
    assert_fullform("Series[(Sin[x] - x)^5, x -> 0]",
                    "SeriesData[x, 0, List[Rational[-1, 7776]], 15, 17, 1]");
    assert_fullform("Series[1/x^20, x -> Infinity]",
                    "SeriesData[Power[x, -1], 0, List[1], 20, 21, 1]");
    assert_fullform("Series[x^12/(1 - x), x -> 0]", "SeriesData[x, 0, List[1], 12, 13, 1]");
    /* the O-term is placed in exponent units, not grid steps */
    assert_fullform("Series[Sqrt[x] + x, x -> 0]", "SeriesData[x, 0, List[1], 1, 2, 2]");
}

/* A denominator that vanishes to the default internal order is retried at
 * a wider one (the call used to stay unevaluated). */
static void test_vanishing_denominator_retry(void) {
    assert_fullform("Series[x^13/Sin[x^13], {x, 0, 0}]", "SeriesData[x, 0, List[1], 0, 1, 1]");
    assert_fullform("Series[1/(x^20 + x^21), {x, 0, 0}]",
                    "SeriesData[x, 0, List[1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, "
                    "1, -1, 1, -1, 1, -1, 1], -20, 1, 1]");
    assert_fullform("With[{s = Series[1/(1 - Cos[x^7]), {x, 0, 0}]}, "
                    "{s[[3, 1]], s[[3, -1]], s[[4]], s[[5]]}]",
                    "List[2, Rational[1, 6], -14, 1]");
}

/* Multivariate Series applies the inner specs whatever shape the outer
 * expansion has (they used to be skipped unless it was a bare SeriesData). */
static void test_multivariate_shapes(void) {
    assert_fullform("Series[Exp[y], {x, 0, 2}, {y, 0, 2}]",
                    "SeriesData[y, 0, List[1, 1, Rational[1, 2]], 0, 3, 1]");
    assert_fullform("Series[x^a Exp[x + y], {x, 0, 1}, {y, 0, 1}]",
                    "Times[Power[x, a], SeriesData[x, 0, List[SeriesData[y, 0, List[1, 1], 0, 2, 1], "
                    "SeriesData[y, 0, List[1, 1], 0, 2, 1]], 0, 2, 1]]");
    assert_fullform("Series[Exp[x] Exp[y] + Exp[y], {x, 0, 1}, {y, 0, 1}]",
                    "SeriesData[x, 0, List[SeriesData[y, 0, List[2, 2], 0, 2, 1], "
                    "SeriesData[y, 0, List[1, 1], 0, 2, 1]], 0, 2, 1]");
    assert_fullform("FreeQ[Normal[Series[x^a Exp[y], {x, 0, 1}, {y, 0, 1}]], Power[E, y]]", "True");
}

/* Complex infinities: a rational function has its Laurent series in 1/x;
 * anything else stays unevaluated (no Indeterminate coefficients, no empty
 * series). */
static void test_complex_infinity_point(void) {
    assert_fullform("Series[1/x, {x, DirectedInfinity[I], 2}]",
                    "SeriesData[Power[x, -1], 0, List[1], 1, 3, 1]");
    assert_fullform("Series[1/x, {x, ComplexInfinity, 2}]",
                    "SeriesData[Power[x, -1], 0, List[1], 1, 3, 1]");
    assert_fullform("Series[1/(1 + x^2), {x, DirectedInfinity[1 + I], 3}]",
                    "SeriesData[Power[x, -1], 0, List[1], 2, 4, 1]");
    assert_fullform("Head[Series[Exp[x], {x, ComplexInfinity, 2}]]", "Series");
    assert_fullform("Head[Series[Sqrt[x], {x, DirectedInfinity[I], 2}]]", "Series");
}

/* SeriesCoefficient past the O-term of the default expansion: the series is
 * re-expanded, never read as 0. */
static void test_seriescoefficient_beyond_order(void) {
    assert_fullform("SeriesCoefficient[1/(x - a)^14 Exp[x], {x, a, -1}] === E^a/13!", "True");
    assert_fullform("SeriesCoefficient[1/Sin[x - a]^6, {x, a, 0}]", "Rational[191, 945]");
    assert_fullform("SeriesCoefficient[1/(Sin[x - a] - (x - a)), {x, a, 1}]",
                    "Rational[-11, 1400]");
    assert_fullform("SeriesCoefficient[1/(x^20 + x^21), {x, 0, 0}]", "1");
}

static void test_seriescoefficient_edge_cases(void) {
    /* nested specs: a level that declines leaves the call unevaluated */
    assert_fullform("SeriesCoefficient[x^a Exp[x + y], {x, 0, 2}, {y, 0, 1}]",
                    "SeriesCoefficient[Times[Power[E, Plus[x, y]], Power[x, a]], "
                    "List[x, 0, 2], List[y, 0, 1]]");
    assert_fullform("SeriesCoefficient[Exp[x + y], {x, 0, 2}, {y, 0, 1}]", "Rational[1, 2]");
    /* an index near the int64 range does not wrap onto the grid */
    assert_fullform("SeriesCoefficient[x^(-1/2) + 1, {x, 0, -9223372036854775807 - 1}]", "0");
    /* at Infinity, the coefficient of (1/x)^k */
    assert_fullform("SeriesCoefficient[x/(1 + x), {x, Infinity, 1}]", "-1");
    assert_fullform("SeriesCoefficient[x/(1 + x), {x, Infinity, 0}]", "1");
    /* a SeriesData argument, in its own variable and point */
    assert_fullform("SeriesCoefficient[Series[Exp[x], {x, 0, 5}], {x, 0, 2}]", "Rational[1, 2]");
    assert_fullform("Head[SeriesCoefficient[Series[Exp[x], {x, 0, 5}], {x, 0, 7}]]",
                    "SeriesCoefficient");
    /* a rational index of a Puiseux series */
    assert_fullform("SeriesCoefficient[Sqrt[x] + x, {x, 0, 1/2}]", "1");
    assert_fullform("SeriesCoefficient[Sqrt[x] + x, {x, 0, 3/2}]", "0");
    assert_fullform("SeriesCoefficient[Sqrt[x] + x, {x, 0, 1/3}]", "0");
    /* the Assumptions option reaches the expansion */
    assert_fullform("SeriesCoefficient[Sqrt[x^2], {x, 0, 1}, Assumptions -> x > 0]", "1");
    assert_fullform("SeriesCoefficient[Sqrt[x^2], {x, 0, 1}, Assumptions -> x < 0]", "-1");
    /* the memory failure of an impossible order propagates */
    assert_fullform("Quiet[Catch[SeriesCoefficient[Exp[x], {x, 0, 9223372036854775807}], "
                    "_SystemException]]",
                    "SystemException[\"MemoryAllocationFailure\"]");
}

/* The base of a series about a complex point carries the centre's signs
 * (centre 1 + I printed as x - 1 + I, the conjugate's base). */
static void test_complex_centre_printing(void) {
    assert_outputform("Series[Exp[x], {x, 1 + I, 1}]",
                      "E^(1 + I) + E^(1 + I) (x - 1 - I) + O[x - 1 - I]^2");
    assert_outputform("Series[Exp[x], {x, -I, 1}]",
                      "E^(-I) + E^(-I) (x + I) + O[x + I]^2");
    assert_outputform("Series[Exp[x], {x, -1 + 2 I, 1}]",
                      "E^(-1 + 2*I) + E^(-1 + 2*I) (x + 1 - 2 I) + O[x + 1 - 2 I]^2");
}

/* An order too large to expand says so (it was reported as a fractional
 * exponent grid), through the message funnel. */
static void test_order_limit_message(void) {
    assert_fullform("Check[Series[Exp[x], {x, 0, 100000000}], \"msg\", Series::ordlim]",
                    "\"msg\"");
    assert_fullform("Quiet[Series[Exp[x], {x, 0, 100000000}]]",
                    "Series[Power[E, x], List[x, 0, 100000000]]");
}

int main(void) {
    setup_full();
    TEST(test_symbolic_centre_widening);
    TEST(test_leading_term_high_order);
    TEST(test_vanishing_denominator_retry);
    TEST(test_multivariate_shapes);
    TEST(test_complex_infinity_point);
    TEST(test_seriescoefficient_beyond_order);
    TEST(test_seriescoefficient_edge_cases);
    TEST(test_complex_centre_printing);
    TEST(test_order_limit_message);
    printf("All series driver tests passed.\n");
    return 0;
}
