/*
 * test_seriesdata_calculus.c -- calculus, functions and composition of
 * SeriesData objects: D and Integrate of a series (coefficients carrying
 * Log[x], series at Infinity, a moving expansion point), f[series] with the
 * O-term the argument actually determines, non-holomorphic heads left
 * unevaluated, ComposeSeries with x-dependent coefficients, and the
 * SeriesData arithmetic (operands at Infinity, branch-point operands,
 * high-order poles).
 *
 * Exact forms are compared as FullForm; where the form is not canonical, the
 * check is numeric: (f - Normal[s]) at a point near the expansion point must
 * be of the size the O-term promises.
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

/* D of a series whose coefficients carry Log[x]: the product rule acts on the
 * coefficient as well as on the power (d/dx Log[x] = 1/x lands one step
 * lower on the grid). */
static void test_d_log_coefficients(void) {
    assert_fullform("D[Series[x Log[x], {x, 0, 3}], x]",
                    "SeriesData[x, 0, List[Plus[1, Log[x]]], 0, 3, 1]");
    assert_fullform("D[Series[x^x, {x, 0, 2}], x]",
                    "SeriesData[x, 0, List[Plus[1, Log[x]], Plus[Log[x], Power[Log[x], 2]]], 0, 2, 1]");
    assert_fullform("D[Series[Sqrt[x] Log[x], {x, 0, 3}], x]",
                    "SeriesData[x, 0, List[Plus[1, Times[Rational[1, 2], Log[x]]]], -1, 5, 2]");
    /* second derivative, checked against the exact one: O(x^2), the O-term
     * carrying a Log[x] factor as the coefficients do */
    assert_true("With[{s = D[Series[x Log[x] Exp[x], {x, 0, 3}], {x, 2}], h = 10^-4}, "
                "Abs[N[(D[x Log[x] Exp[x], {x, 2}] - Normal[s]) /. x -> h, 40]] < 10 h^2 Abs[Log[h]]]");
}

/* Integrate of a series with Log[x] coefficients: repeated integration by
 * parts, x^e Log[x]^j -> x^(e+1) (sum of lower powers of Log[x]). */
static void test_integrate_log_coefficients(void) {
    assert_fullform("Integrate[Series[Log[x], {x, 0, 3}], x]",
                    "SeriesData[x, 0, List[Plus[-1, Log[x]]], 1, 5, 1]");
    assert_fullform("Integrate[Series[Log[x]^2, {x, 0, 2}], x]",
                    "SeriesData[x, 0, List[Plus[2, Times[-2, Log[x]], Power[Log[x], 2]]], 1, 4, 1]");
    /* the residue term still integrates to Log[x] */
    assert_fullform("Integrate[1/x + x + O[x]^4, x]",
                    "SeriesData[x, 0, List[Log[x], 0, Rational[1, 2]], 0, 5, 1]");
    /* D undoes Integrate */
    assert_true("With[{s = Series[Exp[x] Log[x]^2, {x, 0, 3}]}, "
                "Simplify[Normal[D[Integrate[s, x], x] - s]] === 0]");
    /* a coefficient depending on x in another way declines cleanly */
    assert_fullform("Integrate[SeriesData[x, 0, {Sin[x]}, 0, 3, 1], x]",
                    "Integrate[SeriesData[x, 0, List[Sin[x]], 0, 3, 1], x]");
    assert_fullform("Integrate[SeriesData[x, 0, {1/Log[x]}, 0, 3, 1], x]",
                    "Integrate[SeriesData[x, 0, List[Power[Log[x], -1]], 0, 3, 1], x]");
}

/* Series at Infinity: the variable is 1/x, so d/dx t^e = -e t^(e+1) and the
 * O-term moves up one power; integration moves it down and a 1/x term gives
 * Log[x]. */
static void test_calculus_at_infinity(void) {
    assert_fullform("D[Series[1/(1 + x), {x, Infinity, 3}], x]",
                    "SeriesData[Power[x, -1], 0, List[-1, 2, -3], 2, 5, 1]");
    assert_fullform("D[Series[ArcTan[x], {x, Infinity, 3}], x]",
                    "SeriesData[Power[x, -1], 0, List[1, 0, -1], 2, 5, 1]");
    assert_fullform("Integrate[Series[1/(1 + x), {x, Infinity, 3}], x]",
                    "SeriesData[Power[x, -1], 0, List[Log[x], 1, Rational[-1, 2]], 0, 3, 1]");
    assert_fullform("Integrate[Series[1/(1 + x)^2, {x, Infinity, 3}], x]",
                    "SeriesData[Power[x, -1], 0, List[-1, 1], 1, 3, 1]");
    assert_true("With[{s = D[Series[ArcTan[x], {x, Infinity, 6}], x], X = 10^4}, "
                "Abs[N[(1/(1 + x^2) - Normal[s]) /. x -> X, 40]] < 10 X^-8]");
}

/* A moving expansion point: d/da (x - a)^e = -e (x - a)^(e-1); the Taylor
 * series of a fixed function does not depend on a, so only the truncation
 * survives. */
static void test_d_moving_point(void) {
    assert_fullform("D[Series[Sin[x], {x, a, 2}], a]", "SeriesData[x, a, List[], 2, 2, 1]");
    assert_fullform("D[Series[Sin[x], {x, a^2, 2}], a]",
                    "SeriesData[x, Power[a, 2], List[], 2, 2, 1]");
    assert_fullform("D[Series[Log[x - a] (x - a), {x, a, 2}], a]",
                    "SeriesData[x, a, List[Plus[-1, Times[-1, Log[Plus[Times[-1, a], x]]]]], 0, 2, 1]");
    assert_fullform("D[Series[Sin[x], {x, a, 2}], x]",
                    "SeriesData[x, a, List[Cos[a], Times[-1, Sin[a]]], 0, 2, 1]");
    assert_fullform("D[Series[Sin[x y], {x, 0, 4}], y]",
                    "SeriesData[x, 0, List[1, 0, Times[Rational[-1, 2], Power[y, 2]]], 1, 5, 1]");
    /* declines stay inert, never Derivative[...][SeriesData] */
    assert_fullform("Integrate[Series[Sin[x], {x, a, 2}], a]",
                    "Integrate[SeriesData[x, a, List[Sin[a], Cos[a], Times[Rational[-1, 2], Sin[a]]], 0, 3, 1], a]");
    assert_fullform("D[SeriesData[x, 0, {Sin[x]}, 0, 3, 1], x]",
                    "D[SeriesData[x, 0, List[Sin[x]], 0, 3, 1], x]");
}

/* f[series]: the O-term is the one the argument's accuracy determines. */
static void test_unary_order(void) {
    assert_fullform("Zeta[x + O[x]^6]",
                    "SeriesData[x, 0, List[Rational[-1, 2], Derivative[1][Zeta][0], "
                    "Times[Rational[1, 2], Derivative[2][Zeta][0]], Times[Rational[1, 6], Derivative[3][Zeta][0]], "
                    "Times[Rational[1, 24], Derivative[4][Zeta][0]], Times[Rational[1, 120], Derivative[5][Zeta][0]]], 0, 6, 1]");
    assert_fullform("Part[Zeta[2 x + x^2 + O[x]^4], 5]", "4");
    assert_fullform("Log[x + x^2 + O[x]^4]",
                    "SeriesData[x, 0, List[Log[x], 1, Rational[-1, 2]], 0, 3, 1]");
    assert_fullform("Sqrt[x + x^2 + O[x]^4]",
                    "SeriesData[x, 0, List[1, 0, Rational[1, 2], 0, Rational[-1, 8]], 1, 7, 2]");
    assert_fullform("Log[1/x + 1 + O[x]^3]",
                    "SeriesData[x, 0, List[Log[Power[x, -1]], 1, Rational[-1, 2], Rational[1, 3]], 0, 4, 1]");
    assert_fullform("Log[Series[1/(1 + x), {x, Infinity, 4}]]",
                    "SeriesData[Power[x, -1], 0, List[Log[Power[x, -1]], -1, Rational[1, 2], Rational[-1, 3]], 0, 4, 1]");
    /* non-holomorphic heads stay unevaluated, silently */
    assert_fullform("Check[Re[I x + O[x]^3], $Failed]",
                    "Re[SeriesData[x, 0, List[Complex[0, 1]], 1, 3, 1]]");
    assert_fullform("Check[Im[I x + O[x]^3], $Failed]",
                    "Im[SeriesData[x, 0, List[Complex[0, 1]], 1, 3, 1]]");
    assert_fullform("Check[Conjugate[I x + O[x]^3], $Failed]",
                    "Conjugate[SeriesData[x, 0, List[Complex[0, 1]], 1, 3, 1]]");
    assert_fullform("Abs[1 + x + O[x]^3]", "Abs[SeriesData[x, 0, List[1, 1], 0, 3, 1]]");
    /* a pole of an unknown quantity is unbounded */
    assert_fullform("Gamma[O[x]^3]", "Gamma[SeriesData[x, 0, List[], 3, 3, 1]]");
    assert_fullform("Sin[O[x]^3]", "SeriesData[x, 0, List[], 3, 3, 1]");
}

/* ComposeSeries substitutes the inner series into coefficients that depend
 * on the outer variable too. */
static void test_compose_log_coefficients(void) {
    assert_fullform("ComposeSeries[Series[x Log[x], {x, 0, 3}], Series[t^2 + t^3, {t, 0, 4}]]",
                    "SeriesData[t, 0, List[Log[Power[t, 2]], Plus[1, Log[Power[t, 2]]], Rational[1, 2]], 2, 5, 1]");
    /* 4 t^2 Log[2 t], exactly (Log[2 t] - Log[2] - Log[t] vanishes for t > 0) */
    assert_true("With[{s = ComposeSeries[Series[x^2 Log[x], {x, 0, 3}], Series[2 t, {t, 0, 4}]]}, "
                "FreeQ[s, x] && Part[s, 5] == 4 && "
                "PossibleZeroQ[(4 t^2 Log[2 t] - Normal[s]) /. t -> 1/7919]]");
    assert_fullform("ComposeSeries[Series[Log[x]/x, {x, Infinity, 3}], Series[t + t^2, {t, 0, 4}]]",
                    "SeriesData[t, 0, List[Times[-1, Log[t]], Plus[-1, Times[-1, Log[t]]], Rational[-1, 2]], 1, 4, 1]");
    assert_fullform("Series[Log[x]/x, {x, Infinity, 3}] /. x -> Series[1/t + 1, {t, 0, 4}]",
                    "SeriesData[t, 0, List[Times[-1, Log[t]], Plus[1, Log[t]], Plus[Rational[-3, 2], Times[-1, Log[t]]]], 1, 4, 1]");
    /* Log of an unknown quantity: declines */
    assert_fullform("Head[ComposeSeries[Series[x Log[x], {x, 0, 3}], O[t]^2]]", "ComposeSeries");
}

/* SeriesData arithmetic. */
static void test_arithmetic(void) {
    /* a high-order pole no longer eats the other operand's O-term */
    assert_fullform("Part[(1 + O[x]^3) + 1/Sin[x]^20, 5]", "3");
    assert_true("With[{s = (1 + O[x]^3) + 1/Sin[x]^20, h = 10^-3}, "
                "Block[{$MaxExtraPrecision = 1000}, Abs[N[(1 + 1/Sin[x]^20 - Normal[s]) /. x -> h, 80]]] < 10 h^3]");
    /* an operand at infinity is expanded in 1/x */
    assert_fullform("O[x, Infinity]^5 + Log[1/x - 1/x^2]",
                    "SeriesData[Power[x, -1], 0, List[Log[Power[x, -1]], -1, Rational[-1, 2], "
                    "Rational[-1, 3], Rational[-1, 4]], 0, 5, 1]");
    /* a branch-point operand whose constant has no place in a SeriesData is
     * not silently dropped */
    assert_true("With[{r = O[x]^3 + ArcSin[1 - x]}, Head[r] =!= SeriesData || !FreeQ[r, Pi]]");
}

/* The product rule over any number of distinct log atoms (each Log[c x] has
 * kappa 1): five atoms, past the old fixed table of four. */
static void test_d_many_log_atoms(void) {
    setup_full();
    assert_true("Module[{f = x Log[x] Log[2 x] Log[3 x] Log[5 x] Log[7 x], d}, "
                "d = D[Series[f, {x, 0, 3}], x]; "
                "Head[d] === SeriesData && "
                "Abs[(D[f, x] - Normal[d]) /. x -> 0.001] < 10^-9]");
}

int main(void) {
    setup_full();
    TEST(test_d_log_coefficients);
    TEST(test_integrate_log_coefficients);
    TEST(test_calculus_at_infinity);
    TEST(test_d_moving_point);
    TEST(test_unary_order);
    TEST(test_compose_log_coefficients);
    TEST(test_arithmetic);
    TEST(test_d_many_log_atoms);
    printf("All seriesdata calculus tests passed.\n");
    return 0;
}
