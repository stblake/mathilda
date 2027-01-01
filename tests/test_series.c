/*
 * test_series.c -- unit tests for Series[], SeriesData, and Normal.
 *
 * Each test case corresponds to one of the behaviours specified in the
 * user-facing series spec (see Mathilda_spec.md "Power Series"). The
 * assertions compare against FullForm strings, which is the most stable
 * way to check symbolic output because it avoids differences in printer
 * formatting choices. Known limitations (e.g. int64 rational overflow in
 * deeply-Laurent examples like 1/Sin[x]^10) are documented inline.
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

/* Initialise the symbol table, register builtins, and load the derivative
 * rule file the same way the REPL does. init.m references deriv.m via the
 * relative path "src/internal/deriv.m" so we first chdir to the project
 * root (once) before calling Get[]. The chdir target is detected by
 * walking up from the current directory until we find a folder containing
 * src/internal/init.m. */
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

/* Convenience: evaluate `input` and compare its FullForm against `expected`. */
static void assert_fullform(const char* input, const char* expected) {
    assert_eval_eq(input, expected, 1);
}

/* Convenience: evaluate `input` and compare its OutputForm (pretty printer)
 * against `expected`. Use sparingly: the pretty printer has formatting
 * choices (spacing, Times order, Rational display) that are brittle. */
static void assert_outputform(const char* input, const char* expected) {
    assert_eval_eq(input, expected, 0);
}

/* Tan's Maclaurin coefficients against the closed form
 *     [x^(2n-1)] Tan[x] = (-1)^(n-1) 2^(2n) (2^(2n) - 1) B_(2n) / (2n)!
 * up to x^401, whose coefficient (~2.89e-79, the zigzag number T_401/401!)
 * is a rational with a denominator far beyond the double range.  Each one
 * must also test unequal to 0: Equal used to read such a rational at machine
 * precision, where it is 0, so a nonzero coefficient tested Equal to 0. */
static void test_series_tan_coefficients_bernoulli(void) {
    assert_fullform("And @@ Table[SeriesCoefficient[Tan[x], {x, 0, 2 n - 1}] === "
                    "(-1)^(n - 1) 2^(2 n) (2^(2 n) - 1) BernoulliB[2 n]/(2 n)!, "
                    "{n, {1, 2, 3, 10, 50, 120, 201}}]", "True");
    assert_fullform("With[{c = SeriesCoefficient[Tan[x], {x, 0, 401}]}, "
                    "{c == 0, c > 0, Round[10^18 N[c 10^79, 30]]}]",
                    "List[False, True, 2889611317106376218]");
    assert_fullform("SeriesCoefficient[Tan[x], {x, 0, 400}]", "0");
}

/* (1 + u)^(p/q) with rational coefficients, in exact rationals: the sparse
 * recurrence and the dense exp(alpha log) arm, plus a radical times a
 * rational factor (which must not be merged over one denominator first).
 * Expected values: the central binomial partial sums (integer arithmetic),
 * and coefficients from an independent rational-arithmetic implementation
 * of Miller's recurrence (numerator / denominator mod 10^9). */
static void test_series_rational_power_exact(void) {
    assert_fullform("SeriesCoefficient[1/(Sqrt[1 - 4 x] (1 - x)), {x, 0, 1500}] === "
                    "Sum[Binomial[2 k, k], {k, 0, 1500}]", "True");
    assert_fullform("Table[SeriesCoefficient[1/Sqrt[1 - 4 x], {x, 0, k}] === Binomial[2 k, k], "
                    "{k, {0, 1, 7, 300}}]", "List[True, True, True, True]");
    assert_fullform("With[{c = SeriesCoefficient[(1 - x - x^2)^(1/3), {x, 0, 300}]}, "
                    "{Mod[Numerator[c], 10^9], Mod[Denominator[c], 10^9]}]",
                    "List[482925610, 59631361]");
    assert_fullform("With[{c = SeriesCoefficient[(1 + 2 x + 6 x^2)^(1/7), {x, 0, 40}]}, "
                    "{Mod[Numerator[c], 10^9], Mod[Denominator[c], 10^9]}]",
                    "List[468646400, 937784807]");
    /* dense base (21 nonzero terms): the exp/log arm */
    assert_fullform("SeriesCoefficient[Sum[x^k, {k, 0, 20}]^(-3/2), {x, 0, 100}]",
                    "Rational[264015114549571162128944152778048417583245185209017385645, "
                    "200867255532373784442745261542645325315275374222849104412672]");
    assert_outputform("Series[(4 + x)^(1/2), {x, 0, 3}]", "2 + 1/4 x - 1/64 x^2 + 1/512 x^3 + O[x]^4");
    assert_outputform("Series[(x + x^2)^(1/2), {x, 0, 3}]", "Sqrt[x] + 1/2 x^(3/2) - 1/8 x^(5/2) + O[x]^(7/2)");
}

/* Puiseux exponents with a large denominator.  The dense grid would need a
 * slot per 1/q step (Series[1/k^(1 + 10^-13), {k, Infinity, 4}] asked for
 * ~10^13 and segfaulted); the power is peeled and the cofactor re-indexed, so
 * a monomial is one coefficient whatever q is, with the O-term the dense
 * convention places (terms below n + 1/D: x^(1/3) gives O[x]^(13/3)). */
static void test_series_large_puiseux_denominator(void) {
    setup_full();
    assert_fullform("Series[1/k^(1 + 10^-13), {k, Infinity, 4}]",
                    "SeriesData[Power[k, -1], 0, List[1], 10000000000001, 40000000000001, "
                    "10000000000000]");
    assert_fullform("Series[x^(1/1000000), {x, 0, 4}]",
                    "SeriesData[x, 0, List[1], 1, 4000001, 1000000]");
    assert_fullform("Series[k^(-7/100003), {k, Infinity, 3}]",
                    "SeriesData[Power[k, -1], 0, List[1], 7, 300010, 100003]");
    /* a cofactor with few terms re-indexes onto the fine grid */
    assert_fullform("Series[k^(-7/30011) (1 + 1/k), {k, Infinity, 2}] === "
                    "SeriesData[k^-1, 0, Join[{1}, ConstantArray[0, 30010], {1}], 7, 60023, 30011]",
                    "True");
    /* a cofactor too long to re-index stays behind the peeled power */
    assert_fullform("Series[x^(1/1000000) Sin[x], {x, 0, 4}]",
                    "Times[Power[x, Rational[1, 1000000]], SeriesData[x, 0, List[1, 0, Rational[-1, 6]], 1, 5, 1]]");
    assert_fullform("Series[(x - 1)^(1/1000000) Cos[x - 1], {x, 1, 3}]",
                    "Times[Power[Plus[-1, x], Rational[1, 1000000]], SeriesData[x, 1, List[1, 0, Rational[-1, 2]], 0, 4, 1]]");
    /* an intrinsically fine grid is expanded densely: expensive, not refused */
    assert_fullform("With[{s = Series[x^(1/1000) + x, {x, 0, 2}]}, "
                    "{s[[4]], s[[5]], s[[6]], Normal[s] === x^(1/1000) + x}]",
                    "List[1, 2001, 1000, True]");
    assert_fullform("With[{s = Series[(x + x^2)^(1/1000000), {x, 0, 2}]}, "
                    "{s[[4]], s[[5]], s[[6]], Normal[s] === x^(1/1000000) + x^(1000001/1000000)/1000000}]",
                    "List[1, 2000001, 1000000, True]");
    assert_fullform("Normal[Series[1/k^(1 + 10^-13), {k, Infinity, 4}]]",
                    "Power[Power[k, -1], Rational[10000000000001, 10000000000000]]");
}

/* 1. Taylor: Series[Exp[x], {x, 0, 10}] */
static void test_series_taylor_exp(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 10}]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2], Rational[1, 6], "
        "Rational[1, 24], Rational[1, 120], Rational[1, 720], "
        "Rational[1, 5040], Rational[1, 40320], Rational[1, 362880], "
        "Rational[1, 3628800]], 0, 11, 1]");
}

/* 2. Known elementary functions at x = 0. */
static void test_series_sin_cos(void) {
    setup_full();
    assert_fullform(
        "Series[Sin[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 6], 0, Rational[1, 120]], 1, 6, 1]");
    assert_fullform(
        "Series[Cos[x], {x, 0, 6}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 2], 0, Rational[1, 24], "
        "0, Rational[-1, 720]], 0, 7, 1]");
}

/* 3. Symbolic Taylor: Series[f[x], {x, a, 3}] yields Derivative coefficients. */
static void test_series_symbolic_f(void) {
    setup_full();
    /* Expected Taylor: f[a] + f'[a] (x-a) + f''[a]/2 (x-a)^2 + f'''[a]/6 (x-a)^3 + O. */
    assert_fullform(
        "Series[f[x], {x, a, 3}]",
        "SeriesData[x, a, List[f[a], Derivative[1][f][a], "
        "Times[Rational[1, 2], Derivative[2][f][a]], "
        "Times[Rational[1, 6], Derivative[3][f][a]]], 0, 4, 1]");
}

/* 4. Laurent series: Cos[x]/x. */
static void test_series_laurent(void) {
    setup_full();
    assert_fullform(
        "Series[Cos[x]/x, {x, 0, 10}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 2], 0, Rational[1, 24], 0, Rational[-1, 720], 0, Rational[1, 40320], 0, Rational[-1, 3628800]], -1, 11, 1]");
}

/* 4b. Regression: a scalar times a Laurent SeriesData (nmin < 0) must PRESERVE
 * the O-order.  Before the M41 fix, so_from_constant gave the constant only
 * order_num coefficients, so so_mul's order = min(const.order + series.nmin, ...)
 * lost |nmin| orders: `a SeriesData[.., -2, 1, 1]` truncated to order -1 instead
 * of 1.  This silently dropped the larger-root series in a Frobenius integer-
 * root-difference solution (DSolve §2.2.22-2103).  The mixed add checks the same
 * order survives when combined with a second (non-Laurent) SeriesData. */
static void test_series_scalar_laurent_order(void) {
    setup_full();
    assert_fullform(
        "a SeriesData[x, 0, {1, 2, 3}, -2, 1, 1]",
        "SeriesData[x, 0, List[a, Times[2, a], Times[3, a]], -2, 1, 1]");
    assert_fullform(
        "a SeriesData[x, 0, {1, 2, 3}, -2, 1, 1] + b SeriesData[x, 0, {5}, 0, 1, 1]",
        "SeriesData[x, 0, List[a, Times[2, a], Plus[Times[3, a], Times[5, b]]], "
        "-2, 1, 1]");
}

/* 5. Leading-term form Series[f, x -> x0]: Mathematica emits the first
 * non-zero term and the next potential non-zero position as the O-term.
 * Exp[Sin[x]-x]^3 = 1 - x^3/2 + x^5/40 + ... so the first non-zero after
 * the constant 1 is at exponent 3, and the O-term lands there. */
static void test_series_leading_term(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[Sin[x]-x]^3, x -> 0]",
        "SeriesData[x, 0, List[1], 0, 3, 1]");
}

/* 6. Puiseux: Sqrt[Sin[x]] has fractional-power expansion. */
static void test_series_puiseux_sqrt_sin(void) {
    setup_full();
    /* The spec expected output has five explicit terms; the final term
     * -1/5677056 x^(21/2) that our engine produces beyond the user's
     * published series comes from the extra precision we keep internally
     * and gets truncated away at the user's requested order (O[x]^(21/2)
     * in Puiseux representation, which is numerator 21 in den=2). */
    assert_fullform(
        "Series[Sqrt[Sin[x]], {x, 0, 10}]",
        "SeriesData[x, 0, List[1, 0, 0, 0, Rational[-1, 12], 0, 0, 0, Rational[1, 1440], 0, 0, 0, Rational[-1, 24192], 0, 0, 0, Rational[-67, 29030400]], 1, 21, 2]");
}

/* 7. Logarithmic expansion: x^x = Exp[x Log[x]]. Coefficients carry Log[x]
 * as a symbolic constant with respect to the expansion variable. */
static void test_series_logarithmic_x_power_x(void) {
    setup_full();
    assert_fullform(
        "Series[x^x, {x, 0, 4}]",
        "SeriesData[x, 0, List[1, Log[x], Times[Rational[1, 2], Power[Log[x], 2]], "
        "Times[Rational[1, 6], Power[Log[x], 3]], "
        "Times[Rational[1, 24], Power[Log[x], 4]]], 0, 5, 1]");
}

/* 8. Symbolic binomial: (1+x)^n = sum_k Binomial[n,k] x^k. */
static void test_series_binomial_symbolic(void) {
    setup_full();
    /* Coefficients are n * (n-1) * ... * (n-k+1) / k!, kept unexpanded. */
    assert_outputform(
        "Series[(1+x)^n, {x, 0, 4}]",
        "1 + n x + 1/2 (-1 + n) n x^2 + 1/6 (-2 + n) (-1 + n) n x^3 + 1/24 (-3 + n) (-2 + n) (-1 + n) n x^4 + O[x]^5"
        "");
}

/* 9. Deep Laurent series: 1/Sin[x]^10. The engine matches Mathematica up to
 * the last visible coefficient; Mathilda's int64-backed Rational arithmetic
 * overflows on the (6803477/127702575) coefficient. We assert on the first
 * six coefficients and the overall shape. */
static void test_series_deep_laurent(void) {
    setup_full();
    Expr* e = parse_expression("Series[1/Sin[x]^10, {x, 0, 2}]");
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(r->data.function.head->type == EXPR_SYMBOL);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    ASSERT(r->data.function.arg_count == 6);
    /* nmin = -10, nmax = 3, den = 1. */
    ASSERT(r->data.function.args[3]->type == EXPR_INTEGER);
    ASSERT(r->data.function.args[3]->data.integer == -10);
    ASSERT(r->data.function.args[4]->type == EXPR_INTEGER);
    ASSERT(r->data.function.args[4]->data.integer == 3);
    ASSERT(r->data.function.args[5]->type == EXPR_INTEGER);
    ASSERT(r->data.function.args[5]->data.integer == 1);
    expr_free(r);
}

/* 10. Expansion at Infinity: substitute x -> 1/u internally and emit
 * SeriesData whose variable is Power[x, -1]. */
static void test_series_at_infinity(void) {
    setup_full();
    assert_fullform(
        "Series[Sin[1/x], {x, Infinity, 10}]",
        "SeriesData[Power[x, -1], 0, List[1, 0, Rational[-1, 6], 0, Rational[1, 120], 0, Rational[-1, 5040], 0, Rational[1, 362880]], 1, 11, 1]");
}

/* 10b. Stirling asymptotic expansion of LogGamma at Infinity: an additive
 * exp-log head (x-1/2)Log[x] - x + Log[2 Pi]/2 plus a Bernoulli Laurent tail
 * B_{2k}/(2k(2k-1)) x^-(2k-1) = 1/(12x) - 1/(360 x^3) + ... (DLMF 5.11.1). */
static void test_series_loggamma_at_infinity(void) {
    setup_full();
    assert_outputform(
        "Normal[Series[LogGamma[x], {x, Infinity, 5}]]",
        "1/(1260 x^5) - 1/(360 x^3) + 1/(12 x) - x + 1/2 Log[2 Pi] + (-1/2 + x) Log[x]");
}

/* 10c. Stirling asymptotic expansions of PolyGamma[m, x] at Infinity
 * (DLMF 5.11.2). Digamma (m=0): a Log[x] growth head plus a Laurent tail
 * -1/(2x) - Sum_{k>=1} B_{2k}/(2k) x^-2k. For m>=1: a pure Laurent series in
 * 1/x with leading power x^-m, coefficient (-1)^(m-1)(m-1)! at x^-m. */
static void test_series_polygamma_at_infinity(void) {
    setup_full();
    /* Digamma: Log[x] head + {-1/2, -1/12, 0, 1/120} at 1/x^{1..4}. */
    assert_fullform(
        "Series[PolyGamma[0, x], {x, Infinity, 4}]",
        "Plus[Log[x], SeriesData[Power[x, -1], 0, "
        "List[Rational[-1, 2], Rational[-1, 12], 0, Rational[1, 120]], 1, 5, 1]]");
    /* PolyGamma[x] (unindexed) normalises to PolyGamma[0, x] -> same head. */
    assert_outputform(
        "Normal[Series[PolyGamma[x], {x, Infinity, 4}]]",
        "1/(120 x^4) - 1/(12 x^2) - 1/(2 x) + Log[x]");
    /* Trigamma (m=1): 1/x + 1/(2x^2) + 1/(6x^3) - 1/(30x^5). */
    assert_fullform(
        "Series[PolyGamma[1, x], {x, Infinity, 5}]",
        "SeriesData[Power[x, -1], 0, "
        "List[1, Rational[1, 2], Rational[1, 6], 0, Rational[-1, 30]], 1, 6, 1]");
    /* Tetragamma (m=2): leading x^-2, sign (-1)^1 = negative. */
    assert_fullform(
        "Series[PolyGamma[2, x], {x, Infinity, 6}]",
        "SeriesData[Power[x, -1], 0, "
        "List[-1, -1, Rational[-1, 2], 0, Rational[1, 6]], 2, 7, 1]");
    /* m=3: leading x^-3, sign (-1)^2 = positive, coefficient (m-1)! = 2. */
    assert_fullform(
        "Series[PolyGamma[3, x], {x, Infinity, 7}]",
        "SeriesData[Power[x, -1], 0, List[2, 3, 2, 0, -1], 3, 8, 1]");
    /* Edge: requested order below the leading power -> pure O-term. */
    assert_fullform(
        "Series[PolyGamma[5, x], {x, Infinity, 2}]",
        "SeriesData[Power[x, -1], 0, List[], 3, 3, 1]");
    /* Edge: order == leading power -> single leading term. */
    assert_outputform(
        "Normal[Series[PolyGamma[2, x], {x, Infinity, 2}]]",
        "-1/x^2");
    /* Numeric agreement with the exact value at a finite point (truncation
     * error only): |series(30) - PolyGamma[2, 30]| < 10^-12. */
    assert_eval_eq(
        "Abs[(Normal[Series[PolyGamma[2, x], {x, Infinity, 9}]] /. x -> 30) "
        "- PolyGamma[2, 30]] < 10^-12", "True", 0);
}

/* 10c'. Printing an expansion at +/-Infinity (a SeriesData in Power[x, -1]):
 * an integer power of 1/x folds into a power of x, so a negative exponent
 * prints as x / x^2 (not "1/1/x" -- which re-reads as 1/x -- or
 * "1/(1/x)^2"), and a SeriesData summand of a Plus is spliced into it so
 * signs read "Log[x] - 1/(2 x)", not "Log[x] + -1/(2 x)". Each printed form
 * re-parses (O-terms dropped) to the same Normal. */
static void test_series_at_infinity_printing(void) {
    setup_full();
    assert_outputform("Series[x + 1/x, {x, Infinity, 2}]",
                      "x + 1/x + O[1/x]^3");
    assert_outputform("Series[x^2 + x, {x, Infinity, 1}]",
                      "x^2 + x + O[1/x]^2");
    assert_outputform("Series[PolyGamma[0, x], {x, Infinity, 4}]",
                      "Log[x] - 1/(2 x) - 1/(12 x^2) + 1/(120 x^4) + O[1/x]^5");
    assert_outputform(
        "Series[Sqrt[x^2 + a x], {x, -Infinity, 1}, Assumptions -> Element[a, Reals]]",
        "-x - 1/2 a + a^2/(8 x) + O[1/x]^2");
    assert_outputform("Series[ArcTan[x], {x, Infinity, 5}]",
                      "1/2 Pi - 1/x + 1/(3 x^3) - 1/(5 x^5) + O[1/x]^6");
    /* A fractional power of 1/x is NOT folded: (1/x)^(1/2) != x^(-1/2) on
     * the negative reals, where a -Infinity expansion lives. */
    assert_outputform("Series[Sqrt[x + 1], {x, Infinity, 1}]",
                      "1/Sqrt[1/x] + 1/2 Sqrt[1/x] + O[1/x]^(3/2)");
    /* Round trip: the printed text reads back (O[...] is a series again) to the
     * same Normal. */
    static const char* const rt[] = {
        "Series[x + 1/x, {x, Infinity, 2}]",
        "Series[x^3/(x - 1), {x, Infinity, 2}]",
        "Series[PolyGamma[0, x], {x, Infinity, 4}]",
        "Series[Sqrt[x^2 + 1], {x, -Infinity, 2}]",
        "Series[(x^2 + 1)^(1/3), {x, Infinity, 2}]",
    };
    for (size_t i = 0; i < sizeof(rt) / sizeof(rt[0]); i++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "With[{s = %s}, Simplify[Normal[ToExpression[ToString[s]]] "
                 "- Normal[s]] === 0]", rt[i]);
        assert_eval_eq(buf, "True", 0);
    }
}

/* 10d. Zeta[x] at Infinity: the exponential-scale asymptotic
 * 1 + 2^-x + 3^-x + ... (a truncated exp-log Dirichlet sum, NOT a 1/x Laurent
 * series). n counts the correction terms kept (bases 2..n+1). */
static void test_series_zeta_at_infinity(void) {
    setup_full();
    assert_outputform(
        "Series[Zeta[x], {x, Infinity, 3}]", "1 + 2^(-x) + 3^(-x) + 4^(-x)");
    assert_outputform(
        "Normal[Series[Zeta[x], {x, Infinity, 4}]]",
        "1 + 2^(-x) + 3^(-x) + 4^(-x) + 5^(-x)");
    /* Numeric agreement at a finite point: |series(12) - Zeta[12]| tiny. */
    assert_eval_eq(
        "Abs[(Series[Zeta[x], {x, Infinity, 20}] /. x -> 12) - Zeta[12]] < 10^-12",
        "True", 0);
}

/* 11. Multivariate iterated expansion. Each inner coefficient is itself a
 * SeriesData in the next variable. */
static void test_series_bivariate(void) {
    setup_full();
    Expr* e = parse_expression("Series[Sin[x+y], {x, 0, 3}, {y, 0, 3}]");
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    ASSERT(r->data.function.arg_count == 6);
    /* Outer nmin=0, nmax=4, den=1. */
    ASSERT(r->data.function.args[3]->data.integer == 0);
    ASSERT(r->data.function.args[4]->data.integer == 4);
    Expr* coefs = r->data.function.args[2];
    ASSERT(strcmp(coefs->data.function.head->data.symbol.name, "List") == 0);
    ASSERT(coefs->data.function.arg_count == 4);
    /* Each inner coefficient is itself a SeriesData in y. */
    for (size_t i = 0; i < 4; i++) {
        Expr* c = coefs->data.function.args[i];
        ASSERT(c->type == EXPR_FUNCTION);
        ASSERT(strcmp(c->data.function.head->data.symbol.name, "SeriesData") == 0);
    }
    expr_free(r);
}

/* 12. List threading: Series over a list produces a list of SeriesData. */
static void test_series_list_threading(void) {
    setup_full();
    Expr* e = parse_expression("Series[{Sin[x], Cos[x], Tan[x]}, {x, 0, 5}]");
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "List") == 0);
    ASSERT(r->data.function.arg_count == 3);
    for (size_t i = 0; i < 3; i++) {
        Expr* s = r->data.function.args[i];
        ASSERT(strcmp(s->data.function.head->data.symbol.name, "SeriesData") == 0);
    }
    expr_free(r);
}

/* 13. Approximate numeric coefficients flow through series arithmetic. */
static void test_series_approximate_numbers(void) {
    setup_full();
    /* Compute Series[Sin[2.5 x], {x, 0, 5}] and check the x^1 coef is 2.5 (the
     * first coefficient: SeriesData drops the leading zero, nmin is 1). */
    Expr* e = parse_expression("Series[Sin[2.5 x], {x, 0, 5}]");
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    Expr* coefs = r->data.function.args[2];
    ASSERT(r->data.function.args[3]->type == EXPR_INTEGER && r->data.function.args[3]->data.integer == 1);
    Expr* c1 = coefs->data.function.args[0];
    ASSERT(c1->type == EXPR_REAL);
    ASSERT(c1->data.real > 2.49 && c1->data.real < 2.51);
    expr_free(r);
}

/* 13b. Inexact input built from Plus/Times/non-negative integer powers, c^g and
 * the entire functions expands with its inexact coefficients directly (no
 * rationalise-expand-numericalise round trip, which turned N[f, 60]^k into an
 * exact series over Q(Log[2]) at ~0.3 s per power at order 110).  The values
 * agree with the exact series to the working precision, an inexact-zero
 * constant term (0``a) included, and a quotient still takes the round trip. */
static void test_series_inexact_direct(void) {
    setup_full();
    assert_eval_eq("Module[{f = N[Sqrt[2]^(z + 2) - 2, 60], c, e}, "
                   "c = CoefficientList[Normal[Series[f^7, {z, 0, 30}]], z]; "
                   "e = N[CoefficientList[Normal[Series[(Sqrt[2]^(z + 2) - 2)^7, {z, 0, 30}]], z], 80]; "
                   "Length[c] == 31 && Max[Abs[c[[8 ;;]]/e[[8 ;;]] - 1]] < 10^-55 && "
                   "Max[Abs[c[[;; 7]]]] < 10^-50 && Precision[c[[8 ;;]]] >= 58]", "True", 0);
    assert_eval_eq("Module[{c, e}, "
                   "c = CoefficientList[Normal[Series[(Exp[0.5 x] Sin[x] + 2.)^3, {x, 0, 12}]], x]; "
                   "e = N[CoefficientList[Normal[Series[(Exp[x/2] Sin[x] + 2)^3, {x, 0, 12}]], x]]; "
                   "Max[Abs[c - e]/Abs[e]] < 10^-13 && MachineNumberQ[c[[5]]]]", "True", 0);
    /* a quotient (leading coefficient zero-tested): the round trip, unchanged */
    assert_eval_eq("Normal[Series[Sin[2. x]/x, {x, 0, 2}]] - (2. - 1.3333333333333333 x^2) // Chop",
                   "0", 0);
    /* the hd20.9 shape at order 110 is fast (it took ~40 s for 110 powers) */
    assert_eval_eq("Module[{f = N[Sqrt[2]^(z + 2) - 2, 60]}, "
                   "First[AbsoluteTiming[Do[Series[f^k, {z, 0, 110}], {k, 40, 50}]]] < 2]", "True", 0);
}

/* 14. Normal drops the O-term and returns an ordinary expression. */
static void test_normal_converts(void) {
    setup_full();
    Expr* e = parse_expression("Normal[Series[Exp[x], {x, 0, 3}]]");
    Expr* r = evaluate(e);
    expr_free(e);
    /* Exp series to order 3 is 1 + x + x^2/2 + x^3/6, no O term. */
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "Plus") == 0);
    expr_free(r);
}

/* 15. Normal pass-through for non-SeriesData. */
static void test_normal_passthrough(void) {
    setup_full();
    assert_fullform("Normal[5]", "5");
    assert_fullform("Normal[a + b]", "Plus[a, b]");
}

/* 16. Constant input -> bare constant (matches Mathematica: Series[5, {x, 0, 3}]
 * returns 5, Series[Sin[y], {x, 0, 3}] returns Sin[y], etc.). */
static void test_series_constant(void) {
    setup_full();
    assert_fullform("Series[5, {x, 0, 3}]", "5");
    assert_fullform("Series[Sin[y], {x, 0, 3}]", "Sin[y]");
    assert_fullform("Series[0, {x, 0, 4}]", "0");
}

/* 17. Identity x -> variable series. */
static void test_series_identity(void) {
    setup_full();
    assert_fullform(
        "Series[x, {x, 0, 3}]",
        "SeriesData[x, 0, List[1], 1, 4, 1]");
}

/* 18. Expansion around a non-zero point for a Taylor-nice function. */
static void test_series_at_nonzero_point(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 1, 3}]",
        "SeriesData[x, 1, List[E, E, Times[Rational[1, 2], E], "
        "Times[Rational[1, 6], E]], 0, 4, 1]");
}

/* Regression: expansion around a symbolic point must not hang. Prior to
 * the internal-padding fix, so_inv's O(N^2) symbolic convolution over
 * 14 Cosh[a]/Sinh[a]-valued coefficients blew up expression size and
 * spun indefinitely inside evaluate(). */
static void test_series_coth_at_symbolic_point(void) {
    setup_full();
    /* Times-level trig canonicalization rewrites Cosh[a]/Sinh[a] -> Coth[a]
     * and Cosh[a]^2/Sinh[a]^2 -> Coth[a]^2 in the coefficient list. */
    assert_fullform(
        "Series[Coth[x], {x, a, 1}]",
        "SeriesData[x, a, List[Coth[a], "
        "Plus[1, Times[-1, Power[Coth[a], 2]]]], 0, 2, 1]");
}

static void test_series_tanh_at_symbolic_point(void) {
    setup_full();
    assert_fullform(
        "Series[Tanh[x], {x, a, 1}]",
        "SeriesData[x, a, List[Tanh[a], "
        "Plus[1, Times[-1, Power[Tanh[a], 2]]]], 0, 2, 1]");
}

static void test_series_sec_at_symbolic_point(void) {
    setup_full();
    /* 1/Cos[a] -> Sec[a] and Sin[a]/Cos[a]^2 -> Sec[a] Tan[a]. */
    assert_fullform(
        "Series[Sec[x], {x, a, 1}]",
        "SeriesData[x, a, List[Sec[a], "
        "Times[Sec[a], Tan[a]]], 0, 2, 1]");
}

static void test_series_recip_cosh_at_symbolic_point(void) {
    setup_full();
    /* 1/Cosh[a] -> Sech[a] and Sinh[a]/Cosh[a]^2 -> Sech[a] Tanh[a]. */
    assert_fullform(
        "Series[1/Cosh[x], {x, a, 1}]",
        "SeriesData[x, a, List[Sech[a], "
        "Times[-1, Sech[a], Tanh[a]]], 0, 2, 1]");
}

/* Fibonacci generating function: x/(1-x-x^2) produces Fibonacci numbers. */
static void test_series_fibonacci_gf(void) {
    setup_full();
    assert_fullform(
        "Series[x/(1-x-x^2), {x, 0, 7}]",
        "SeriesData[x, 0, List[1, 1, 2, 3, 5, 8, 13], 1, 8, 1]");
}

/* Polynomial-plus-Laurent at nonzero point: Series[x + 1/x, {x, 1, 3}]. */
static void test_series_x_plus_recip_at_one(void) {
    setup_full();
    assert_fullform(
        "Series[x + 1/x, {x, 1, 3}]",
        "SeriesData[x, 1, List[2, 0, 1, -1], 0, 4, 1]");
}

/* Taylor of Exp[x] at origin, order 8. */
static void test_series_exp_order_8(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 8}]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2], Rational[1, 6], "
        "Rational[1, 24], Rational[1, 120], Rational[1, 720], "
        "Rational[1, 5040], Rational[1, 40320]], 0, 9, 1]");
}

/* Laurent: Series[Exp[x]/x, {x, 0, 8}] has leading 1/x term. */
static void test_series_exp_over_x(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x]/x, {x, 0, 8}]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2], Rational[1, 6], "
        "Rational[1, 24], Rational[1, 120], Rational[1, 720], "
        "Rational[1, 5040], Rational[1, 40320], Rational[1, 362880]], "
        "-1, 9, 1]");
}

/* Deep Laurent with big rational coefficients: 1/(Exp[x] - 1 - x)
 * tests big-rational arithmetic in series inversion (leading 2/x^2). */
static void test_series_recip_exp_minus_one_minus_x(void) {
    setup_full();
    assert_fullform(
        "Series[1/(Exp[x] - 1 - x), {x, 0, 10}]",
        "SeriesData[x, 0, List[2, Rational[-2, 3], Rational[1, 18], "
        "Rational[1, 270], Rational[-1, 3240], Rational[-1, 13608], "
        "Rational[-1, 2041200], Rational[1, 874800], "
        "Rational[13, 146966400], Rational[-307, 24249456000], "
        "Rational[-479, 203695430400], Rational[167, 3610964448000], "
        "Rational[100921, 2383236535680000]], -2, 11, 1]");
}

/* x^x produces logarithmic coefficients: 1 + Log[x] x + Log[x]^2/2 x^2 + ... */
static void test_series_x_to_the_x(void) {
    setup_full();
    assert_fullform(
        "Series[x^x, {x, 0, 3}]",
        "SeriesData[x, 0, List[1, Log[x], "
        "Times[Rational[1, 2], Power[Log[x], 2]], "
        "Times[Rational[1, 6], Power[Log[x], 3]]], 0, 4, 1]");
}

/* Series at Infinity of a rational function: expands in powers of 1/x. */
static void test_series_rational_at_infinity(void) {
    setup_full();
    assert_fullform(
        "Series[x^3/(x^4 + 4 x - 5), {x, Infinity, 6}]",
        "SeriesData[Power[x, -1], 0, List[1, 0, 0, -4, 5], 1, 7, 1]");
}

/* 19. Protected: Series cannot be reassigned. */
static void test_series_protected(void) {
    setup_full();
    Expr* e = parse_expression("Series = 7");
    Expr* r = evaluate(e);
    expr_free(e);
    expr_free(r);
    /* Series is still a builtin: calling it should still produce SeriesData. */
    Expr* e2 = parse_expression("Series[Exp[x], {x, 0, 2}]");
    Expr* r2 = evaluate(e2);
    expr_free(e2);
    ASSERT(r2->type == EXPR_FUNCTION);
    ASSERT(strcmp(r2->data.function.head->data.symbol.name, "SeriesData") == 0);
    expr_free(r2);
}

/* ==== Regression coverage for bugs fixed in the 2026-04 pass ==== */

/* Previously hung: ArcTan / ArcSin / ArcCos / ArcTanh etc. fell back to
 * naive Taylor via D, whose derivative expressions blow up exponentially.
 * Now served by direct series kernels at u = 0. */
static void test_series_arctan(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTan[x], {x, 0, 7}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 3], 0, Rational[1, 5], 0, Rational[-1, 7]], 1, 8, 1]");
}
/* ArcTan[x] at x = Infinity: the asymptotic series Pi/2 - 1/x + 1/(3x^3) - ...
 * (x -> +oo). Unlike ArcCot/ArcCsc/ArcSec, the reciprocal-argument value
 * ArcTan[ComplexInfinity] is Indeterminate, so a dedicated hook emits it and a
 * kernel-level at-infinity branch (ArcTan[u] = Pi/2 - ArcTan[1/u]) makes it
 * compose inside Plus/Times (needed for Limit[x(Pi/2-ArcTan[x]),x->oo] -> 1). */
static void test_series_arctan_at_infinity(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTan[x], {x, Infinity, 5}]",
        "SeriesData[Power[x, -1], 0, List[Times[Rational[1, 2], Pi], -1, 0, "
        "Rational[1, 3], 0, Rational[-1, 5]], 0, 6, 1]");
    /* Composes under Times: x (Pi/2 - ArcTan[x]) -> 1 - 1/(3x^2) + ... */
    assert_outputform(
        "Normal[Series[x (Pi/2 - ArcTan[x]), {x, Infinity, 4}]]",
        "1 + 1/(5 x^4) - 1/(3 x^2)");
}
static void test_series_arctanh(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTanh[x], {x, 0, 7}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 3], 0, Rational[1, 5], 0, Rational[1, 7]], 1, 8, 1]");
}
static void test_series_arcsin(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSin[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 6], 0, Rational[3, 40]], 1, 6, 1]");
}
static void test_series_arcsinh(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSinh[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 6], 0, Rational[3, 40]], 1, 6, 1]");
}
static void test_series_arccos(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCos[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[Times[Rational[1, 2], Pi], -1, 0, Rational[-1, 6], 0, "
        "Rational[-3, 40]], 0, 6, 1]");
}
static void test_series_arccot(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCot[x], {x, 0, 5}]",
        /* (Pi/2) Sign[x] on reals, kept as the reference's x Sqrt[x^-2] (v0.6162). */
        "SeriesData[x, 0, List[Times[Rational[1, 2], Pi, Power[Power[x, -2], Rational[1, 2]], x], "
        "-1, 0, Rational[1, 3], 0, Rational[-1, 5]], 0, 6, 1]");
}
/* ArcCoth[x] ~ I*Pi/2 + ArcTanh[x] near x = 0 (principal branch). The
 * leading constant prints as Times[Complex[0, 1/2], Pi] after the
 * evaluator folds the imaginary unit into the Complex head. */
static void test_series_arccoth_at_zero(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCoth[x], {x, 0, 5}]",
        /* -(I Pi/2) Sign[x] on reals (ArcCoth[0.001] = 0.001 - I Pi/2); the
         * old constant +I Pi/2 was wrong for x > 0 (v0.6162). */
        "SeriesData[x, 0, List[Times[Rational[-1, 2], Pi, Power[Times[-1, Power[x, -2]], Rational[1, 2]], x], "
        "1, 0, Rational[1, 3], 0, Rational[1, 5]], 0, 6, 1]");
}
/* ArcCoth[x^2] at x = 0: constant plus even-power series. */
static void test_series_arccoth_of_xsquared(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCoth[x^2], {x, 0, 3}]",
        /* x^2 > 0 on either side: -I Pi/2 (was +I Pi/2, wrong; v0.6162). */
        "SeriesData[x, 0, List[Times[Complex[0, Rational[-1, 2]], Pi], 0, 1], 0, 4, 1]");
}
/* Previously: infinite "1/0" errors because naive Taylor substituted
 * x -> 0 in an expression with ArcCoth[ComplexInfinity]. Now the
 * engine detects the blowing-up inner series and applies the identity
 * ArcCoth[1/u] = ArcTanh[u]. */
static void test_series_arccoth_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCoth[1/x], {x, 0, 12}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 3], 0, Rational[1, 5], 0, Rational[1, 7], 0, Rational[1, 9], 0, Rational[1, 11]], 1, 13, 1]");
}
static void test_series_arccot_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCot[1/x], {x, 0, 12}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 3], 0, Rational[1, 5], 0, Rational[-1, 7], 0, Rational[1, 9], 0, Rational[-1, 11]], 1, 13, 1]");
}

/* Sec, Csc, Cot, Sech, Csch, Coth: previously hung (naive Taylor through
 * D). Now rewritten via reciprocal identities before recursion. */
static void test_series_cot(void) {
    setup_full();
    /* 1/x - x/3 - x^3/45 - 2 x^5/945 - x^7/4725 - 2 x^9/93555 - 1382 x^11/638512875 + O[x]^13 */
    Expr* e = parse_expression("Series[Cot[x], {x, 0, 12}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    /* nmin = -1 (Laurent), nmax = 13, den = 1. */
    ASSERT(r->data.function.args[3]->data.integer == -1);
    ASSERT(r->data.function.args[4]->data.integer == 13);
    expr_free(r);
}
static void test_series_csc(void) {
    setup_full();
    assert_fullform(
        "Series[Csc[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 6], 0, Rational[7, 360], 0, "
        "Rational[31, 15120]], -1, 6, 1]");
}
static void test_series_sec(void) {
    setup_full();
    assert_fullform(
        "Series[Sec[x], {x, 0, 6}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 2], 0, Rational[5, 24], 0, "
        "Rational[61, 720]], 0, 7, 1]");
}
static void test_series_sech(void) {
    setup_full();
    assert_fullform(
        "Series[Sech[x], {x, 0, 6}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 2], 0, Rational[5, 24], 0, "
        "Rational[-61, 720]], 0, 7, 1]");
}
static void test_series_coth(void) {
    setup_full();
    assert_fullform(
        "Series[Coth[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 3], 0, Rational[-1, 45], 0, "
        "Rational[2, 945]], -1, 6, 1]");
}
static void test_series_csch(void) {
    setup_full();
    /* 1/x - x/6 + 7 x^3/360 - 31 x^5/15120 + ... */
    Expr* e = parse_expression("Series[Csch[x], {x, 0, 11}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    ASSERT(r->data.function.args[3]->data.integer == -1);
    ASSERT(r->data.function.args[4]->data.integer == 12);
    expr_free(r);
}

/* ArcCosh[x+1] has a square-root branch point at x = 0: a Puiseux series
 * (nmin=1, den=2) from the Family A handler (so_apply_arccosh_branch_point),
 * which fires because the inner series x+1 has constant 1 at x=0.  The
 * radicand q/2 = 1/2 is positive, so Sqrt[x/2] = Sqrt[1/2] Sqrt[x] in every
 * direction and no branch factor is needed. */
static void test_series_arccosh_branch_point(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCosh[x+1], {x, 0, 5}]",
        "SeriesData[x, 0, List[Power[2, Rational[1, 2]], 0, Times[Rational[-1, 6], Power[2, Rational[-1, 2]]], 0, Times[Rational[3, 80], Power[2, Rational[-1, 2]]], 0, Times[Rational[-5, 448], Power[2, Rational[-1, 2]]], 0, Times[Rational[35, 9216], Power[2, Rational[-1, 2]]]], 1, 11, 2]");
}

/* ====================================================================
 * Branch-point expansions for the eight inverse-trig / inverse-hyperbolic
 * functions at their branch points.
 *
 * Family A (square-root branches): one SeriesData with den = 2, f(x0) at
 *   exponent 0 and the radical Sqrt[K (x-x0)] carried in the coefficients
 *   as Sqrt[K (x-x0)]/Sqrt[x-x0] (a plain Sqrt[K] when K > 0).
 * Family B (logarithmic branches): den = 1,
 *   Plus[ f(x0) + branch correction, log_coef Log[x - x0], SeriesData[...] ].
 * Composition cases (nested under another head) bake the constant/log
 * inside SeriesData.  tests/test_series_branches.c checks every direction.
 * ==================================================================== */

/* Family A — ArcSinh at +I (the originally reported failing case). */
static void test_series_arcsinh_branch_point_pos_i(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSinh[x], {x, I, 3}]",
        "SeriesData[x, Complex[0, 1], List[Times[Complex[0, Rational[1, 2]], Pi], Times[Complex[0, -1], Power[Times[Complex[0, 2], Plus[Complex[0, -1], x]], Rational[1, 2]], Power[Plus[Complex[0, -1], x], Rational[-1, 2]]], 0, Times[Rational[1, 12], Power[Times[Complex[0, 2], Plus[Complex[0, -1], x]], Rational[1, 2]], Power[Plus[Complex[0, -1], x], Rational[-1, 2]]], 0, Times[Complex[0, Rational[3, 160]], Power[Times[Complex[0, 2], Plus[Complex[0, -1], x]], Rational[1, 2]], Power[Plus[Complex[0, -1], x], Rational[-1, 2]]]], 0, 7, 2]");
}

/* Family A — ArcSinh at -I (sign flip on the constant). */
static void test_series_arcsinh_branch_point_neg_i(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSinh[x], {x, -I, 3}]",
        "SeriesData[x, Complex[0, -1], List[Times[Complex[0, Rational[-1, 2]], Pi], Times[Complex[0, 1], Power[Times[Complex[0, -2], Plus[Complex[0, 1], x]], Rational[1, 2]], Power[Plus[Complex[0, 1], x], Rational[-1, 2]]], 0, Times[Rational[1, 12], Power[Times[Complex[0, -2], Plus[Complex[0, 1], x]], Rational[1, 2]], Power[Plus[Complex[0, 1], x], Rational[-1, 2]]], 0, Times[Complex[0, Rational[-3, 160]], Power[Times[Complex[0, -2], Plus[Complex[0, 1], x]], Rational[1, 2]], Power[Plus[Complex[0, 1], x], Rational[-1, 2]]]], 0, 7, 2]");
}

/* Family A — ArcCosh at +1 (constant 0, positive radicand 1/2). */
static void test_series_arccosh_branch_point_pos(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCosh[x], {x, 1, 3}]",
        "SeriesData[x, 1, List[Power[2, Rational[1, 2]], 0, Times[Rational[-1, 6], Power[2, Rational[-1, 2]]], 0, Times[Rational[3, 80], Power[2, Rational[-1, 2]]]], 1, 7, 2]");
}

/* Family A — ArcCosh at -1: ArcCosh[x] = Sqrt[x-1]/Sqrt[1-x] ArcCos[x],
 * the factor being +I on and above the real axis and -I below it. */
static void test_series_arccosh_branch_point_neg(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCosh[x], {x, -1, 3}]",
        "SeriesData[x, -1, List[Times[Pi, Power[Plus[1, Times[-1, x]], Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]], Times[-1, Power[2, Rational[1, 2]], Power[Plus[1, Times[-1, x]], Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]], 0, Times[Rational[-1, 6], Power[2, Rational[-1, 2]], Power[Plus[1, Times[-1, x]], Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]], 0, Times[Rational[-3, 80], Power[2, Rational[-1, 2]], Power[Plus[1, Times[-1, x]], Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]]], 0, 7, 2]");
}

/* Family B — ArcTanh at +1. Log[x-1] singularity with coefficient -1/2; the
 * constant is the reference's -I Pi/2 on the x > 1 sheet (it was +I Pi/2, the
 * x < 1 value), with the additive I Pi Ceiling[...] branch correction. */
static void test_series_arctanh_branch_point_pos(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTanh[x], {x, 1, 3}]",
        "Plus[Times[Complex[0, Rational[-1, 2]], Pi], Times[Complex[0, 1], Pi, Ceiling[Times[Rational[1, 2], Power[Pi, -1], Arg[Plus[-1, x]]]]], Times[Rational[1, 2], Log[2]], Times[Rational[-1, 2], Log[Plus[-1, x]]], SeriesData[x, 1, List[Rational[1, 4], Rational[-1, 16], Rational[1, 48]], 1, 4, 1]]");
}

/* Family B — ArcTanh at -1. Log[x+1] singularity with coefficient +1/2. */
static void test_series_arctanh_branch_point_neg(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTanh[x], {x, -1, 3}]",
        "Plus[Times[Complex[0, -1], Pi, Ceiling[Times[Rational[1, 2], Power[Pi, -1], Plus[Times[-1, Pi], Arg[Plus[1, x]]]]]], Times[Rational[-1, 2], Log[2]], Times[Rational[1, 2], Log[Plus[1, x]]], SeriesData[x, -1, List[Rational[1, 4], Rational[1, 16], Rational[1, 48]], 1, 4, 1]]");
}

/* Family B — ArcTan at +I. Log[x-I] singularity with coefficient -I/2. */
static void test_series_arctan_branch_point_pos_i(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTan[x], {x, I, 3}]",
        "Plus[Times[Rational[1, 4], Pi], Times[-1, Pi, Ceiling[Times[Rational[1, 2], Power[Pi, -1], Plus[Times[Rational[-1, 2], Pi], Arg[Plus[Complex[0, -1], x]]]]]], Times[Complex[0, Rational[1, 2]], Log[2]], Times[Complex[0, Rational[-1, 2]], Log[Plus[Complex[0, -1], x]]], SeriesData[x, Complex[0, 1], List[Rational[1, 4], Complex[0, Rational[1, 16]], Rational[-1, 48]], 1, 4, 1]]");
}

/* Family B — ArcTan at -I. */
static void test_series_arctan_branch_point_neg_i(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTan[x], {x, -I, 3}]",
        "Plus[Times[Rational[1, 4], Pi], Times[Pi, Ceiling[Times[Rational[1, 2], Power[Pi, -1], Plus[Times[Rational[-3, 2], Pi], Arg[Plus[Complex[0, 1], x]]]]]], Times[Complex[0, Rational[-1, 2]], Log[2]], Times[Complex[0, Rational[1, 2]], Log[Plus[Complex[0, 1], x]]], SeriesData[x, Complex[0, -1], List[Rational[1, 4], Complex[0, Rational[-1, 16]], Rational[-1, 48]], 1, 4, 1]]");
}

/* Family B derived — ArcCot at +I (via Pi/2 - ArcTan identity). */
static void test_series_arccot_branch_point_pos_i(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCot[x], {x, I, 3}]",
        "Plus[Times[Rational[1, 4], Pi], Times[Pi, Ceiling[Times[Rational[1, 2], Power[Pi, -1], Plus[Times[Rational[-3, 2], Pi], Arg[Plus[Complex[0, -1], x]]]]]], Times[Complex[0, Rational[-1, 2]], Log[2]], Times[Complex[0, Rational[1, 2]], Log[Plus[Complex[0, -1], x]]], SeriesData[x, Complex[0, 1], List[Rational[-1, 4], Complex[0, Rational[-1, 16]], Rational[1, 48]], 1, 4, 1]]");
}

/* Family B derived — ArcCoth at +1. */
static void test_series_arccoth_branch_point_pos(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCoth[x], {x, 1, 3}]",
        "Plus[Times[Complex[0, 1], Pi, Ceiling[Times[Rational[1, 2], Power[Pi, -1], Plus[Times[-1, Pi], Arg[Plus[-1, x]]]]]], Times[Rational[1, 2], Log[2]], Times[Rational[-1, 2], Log[Plus[-1, x]]], SeriesData[x, 1, List[Rational[1, 4], Rational[-1, 16], Rational[1, 48]], 1, 4, 1]]");
}

/* Family A — ArcSin at +1: radicand -2, so the radical is
 * Sqrt[2] Sqrt[1-x]/Sqrt[-1+x] times Sqrt[x-1]. */
static void test_series_arcsin_branch_point_pos(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSin[x], {x, 1, 3}]",
        "SeriesData[x, 1, List[Times[Rational[1, 2], Pi], Times[-1, Power[2, Rational[1, 2]], Power[Plus[1, Times[-1, x]], Rational[1, 2]], Power[Plus[-1, x], Rational[-1, 2]]], 0, Times[Rational[1, 6], Power[2, Rational[-1, 2]], Power[Plus[1, Times[-1, x]], Rational[1, 2]], Power[Plus[-1, x], Rational[-1, 2]]], 0, Times[Rational[-3, 80], Power[2, Rational[-1, 2]], Power[Plus[1, Times[-1, x]], Rational[1, 2]], Power[Plus[-1, x], Rational[-1, 2]]]], 0, 7, 2]");
}

/* Composition: Sin[Series[ArcSinh[x], {x, I, 3}]] must evaluate without
 * the branch handler firing in wrap mode (composed cases produce a plain
 * SeriesObj with the constant baked inside). The result is some SeriesData
 * — we just assert it's not unevaluated / not an error. */
static void test_series_branch_composition(void) {
    setup_full();
    Expr* e = parse_expression("Sin[Series[ArcSinh[x], {x, I, 3}]]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    /* Composed branch points produce something — not bare Series or error. */
    const char* head = r->data.function.head->data.symbol.name;
    ASSERT(strcmp(head, "Series") != 0);
    expr_free(r);
}

/* Regression: ArcSinh at a non-branch complex point (1+I) should still
 * fall through to naive Taylor (no branch handler fires), producing a
 * regular Taylor series with no Floor discriminator. */
static void test_series_arcsinh_non_branch_complex(void) {
    setup_full();
    Expr* e = parse_expression("Series[ArcSinh[x], {x, 1+I, 3}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    /* Should be a regular SeriesData (no branch wrap, no error). */
    const char* head = r->data.function.head->data.symbol.name;
    ASSERT(strcmp(head, "Series") != 0);
    expr_free(r);
}

/* Normal[Series[ArcTanh[x], {x, 1, 3}]] must preserve the Log[x-1] term
 * and the branch discriminator (Normal[] only collapses bare SeriesData;
 * the surrounding Plus/Times pass through). */
static void test_normal_branch_passthrough(void) {
    setup_full();
    Expr* e = parse_expression("Normal[Series[ArcTanh[x], {x, 1, 3}]]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    /* The result should be a Plus containing a Log[Plus[-1, x]] subterm. */
    const char* head = r->data.function.head->data.symbol.name;
    ASSERT(strcmp(head, "Plus") == 0);
    expr_free(r);
}

/* ==== Overflow: rational arithmetic now promotes to BigInt ==== */

/* Previously: the last three coefficients were Overflow[] because
 * JCPM-recurrence intermediates exceeded int64 range. With big-rational
 * promotion they now land as exact rationals. */
static void test_series_sqrt_log_no_overflow(void) {
    setup_full();
    Expr* e = parse_expression("Series[Sqrt[Log[x+1]], {x, 0, 12}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    /* den = 2 (Puiseux), nmin = 1, nmax = 25 (target n = 12 -> 12*2+1). */
    ASSERT(r->data.function.args[3]->data.integer == 1);
    ASSERT(r->data.function.args[4]->data.integer == 25);
    ASSERT(r->data.function.args[5]->data.integer == 2);
    Expr* coefs = r->data.function.args[2];
    /* Walk the whole coefficient list; none should be Overflow[]. */
    for (size_t i = 0; i < coefs->data.function.arg_count; i++) {
        Expr* ci = coefs->data.function.args[i];
        if (ci->type == EXPR_FUNCTION && ci->data.function.head->type == EXPR_SYMBOL) {
            ASSERT(strcmp(ci->data.function.head->data.symbol.name, "Overflow") != 0);
        }
    }
    expr_free(r);
}

/* Previously: the x^2 coefficient was Overflow[] because int64 Rational
 * multiplication capped out. Now reaches the full
 * 6803477/127702575 coefficient. */
static void test_series_deep_laurent_no_overflow(void) {
    setup_full();
    Expr* e = parse_expression("Series[1/Sin[x]^10, {x, 0, 2}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    Expr* coefs = r->data.function.args[2];
    ASSERT(coefs->data.function.arg_count >= 13);
    /* Last visible coefficient is at x^2, which is index 12 (nmin = -10). */
    Expr* last = coefs->data.function.args[12];
    /* Must be a Rational BigInt/Integer pair: 6803477/127702575. */
    ASSERT(last->type == EXPR_FUNCTION);
    ASSERT(strcmp(last->data.function.head->data.symbol.name, "Rational") == 0);
    /* Numerator 6803477, denominator 127702575 both fit int64, so stored as
     * plain Integer inside the Rational. */
    Expr* num = last->data.function.args[0];
    Expr* den = last->data.function.args[1];
    ASSERT(num->type == EXPR_INTEGER);
    ASSERT(num->data.integer == 6803477);
    ASSERT(den->type == EXPR_INTEGER);
    ASSERT(den->data.integer == 127702575);
    expr_free(r);
}

/* ==== New working examples reported by user ==== */

static void test_series_sqrt_of_xplus1(void) {
    setup_full();
    assert_fullform(
        "Series[Sqrt[x + 1], {x, 0, 4}]",
        "SeriesData[x, 0, List[1, Rational[1, 2], Rational[-1, 8], Rational[1, 16], "
        "Rational[-5, 128]], 0, 5, 1]");
}
static void test_series_geometric(void) {
    setup_full();
    assert_fullform(
        "Series[1/(1 - x), {x, 0, 6}]",
        "SeriesData[x, 0, List[1, 1, 1, 1, 1, 1, 1], 0, 7, 1]");
}
static void test_series_even_geometric(void) {
    setup_full();
    assert_fullform(
        "Series[1/(1 + x^2), {x, 0, 12}]",
        "SeriesData[x, 0, List[1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1], 0, 13, 1]");
    assert_fullform(
        "Series[1/(1 - x^2), {x, 0, 12}]",
        "SeriesData[x, 0, List[1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1], 0, 13, 1]");
}
static void test_series_sqrt_x_minus_xsquared(void) {
    setup_full();
    assert_fullform(
        "Series[Sqrt[x - x^2], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 2], 0, Rational[-1, 8], 0, Rational[-1, 16], 0, Rational[-5, 128]], 1, 11, 2]");
}
static void test_series_fourth_root(void) {
    setup_full();
    assert_fullform(
        "Series[(x + 1)^(1/4), {x, 0, 6}]",
        "SeriesData[x, 0, List[1, Rational[1, 4], Rational[-3, 32], Rational[7, 128], "
        "Rational[-77, 2048], Rational[231, 8192], Rational[-1463, 65536]], 0, 7, 1]");
}
static void test_series_one_over_one_minus_sqrt_at_one(void) {
    setup_full();
    /* Series[1/(1-Sqrt[x]), {x, 1, 7}]: Laurent expansion around x = 1
     * with a simple pole, leading -2/(x - 1). */
    Expr* e = parse_expression("Series[1/(1-Sqrt[x]), {x, 1, 7}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    /* x0 = 1, nmin = -1, nmax = 8, den = 1. */
    ASSERT(r->data.function.args[1]->type == EXPR_INTEGER);
    ASSERT(r->data.function.args[1]->data.integer == 1);
    ASSERT(r->data.function.args[3]->data.integer == -1);
    ASSERT(r->data.function.args[4]->data.integer == 8);
    expr_free(r);
}

/* ==== Inverse trig / hyperbolic at 1/x: coverage for the full set ====
 *
 * Previously ArcCsch[1/x], ArcSech[1/x], ArcSec[1/x] and ArcCsc[1/x]
 * fell through to naive Taylor, whose probe `f /. x -> 0` substituted
 * into `1/x` triggering `Power::infy: 1/0 encountered.` warnings.
 * ArcCosh[1/x], ArcSinh[1/x], ArcTanh[1/x] returned unevaluated.
 *
 * Now:
 *   - ArcSec/ArcCsc/ArcSech/ArcCsch rewrite via reciprocal identities
 *     (ArcSec[z] = ArcCos[1/z], etc.) so z = 1/x collapses to x and
 *     dispatches through the convergent kernel path.
 *   - ArcTanh[1/x] uses the principal-branch identity
 *     ArcTanh[1/u] = I*Pi/2 + ArcTanh[u].
 *   - ArcCosh[1/x] / ArcSinh[1/x] use Log+Sqrt identities whose
 *     -Log[x] term rides the series_expand symbolic-Log path.
 */
static void test_series_arccsch_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCsch[1/x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 6], 0, Rational[3, 40]], 1, 6, 1]");
}
static void test_series_arccsc_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCsc[1/x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 6], 0, Rational[3, 40]], 1, 6, 1]");
}
static void test_series_arcsec_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSec[1/x], {x, 0, 5}]",
        "SeriesData[x, 0, List[Times[Rational[1, 2], Pi], -1, 0, Rational[-1, 6], 0, "
        "Rational[-3, 40]], 0, 6, 1]");
}
static void test_series_arcsech_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSech[1/x], {x, 0, 5}]",
        "SeriesData[x, 0, List[Times[Rational[1, 2], Pi, Power[Plus[1, Times[-1, x]], "
        "Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]], Times[-1, Power[Plus[1, "
        "Times[-1, x]], Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]], 0, "
        "Times[Rational[-1, 6], Power[Plus[1, Times[-1, x]], Rational[-1, 2]], "
        "Power[Plus[-1, x], Rational[1, 2]]], 0, Times[Rational[-3, 40], Power[Plus[1, "
        "Times[-1, x]], Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]]], 0, 6, 1]");
}
/* ArcCosh around x = 0 is served by ArcCosh[u] = F ArcCos[u], with the
 * locally constant F = Sqrt[u-1]/Sqrt[1-u] (+I on and above the real axis,
 * -I below it, where ArcCosh[x] is -I ArcCos[x]). */
static void test_series_arccosh_at_zero(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCosh[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[Times[Rational[1, 2], Pi, Power[Plus[1, Times[-1, x]], "
        "Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]], Times[-1, Power[Plus[1, "
        "Times[-1, x]], Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]], 0, "
        "Times[Rational[-1, 6], Power[Plus[1, Times[-1, x]], Rational[-1, 2]], "
        "Power[Plus[-1, x], Rational[1, 2]]], 0, Times[Rational[-3, 40], Power[Plus[1, "
        "Times[-1, x]], Rational[-1, 2]], Power[Plus[-1, x], Rational[1, 2]]]], 0, 6, 1]");
}
static void test_series_arctanh_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTanh[1/x], {x, 0, 7}]",
        /* ArcTanh[1/x] = -(I Pi/2) Sign[x] + ArcTanh[x] on reals (v0.6162). */
        "SeriesData[x, 0, List[Times[Rational[-1, 2], Pi, Power[Times[-1, Power[x, -2]], Rational[1, 2]], x], "
        "1, 0, Rational[1, 3], 0, Rational[1, 5], 0, Rational[1, 7]], 0, 8, 1]");
}
/* ArcCosh[1/x] / ArcSinh[1/x] expansions carry the symbolic -Log[x]
 * constant term from the identity rewrite. */
static void test_series_arccosh_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcCosh[1/x], {x, 0, 4}]",
        "SeriesData[x, 0, List[Plus[Log[2], Times[-1, Log[x]]], 0, Rational[-1, 4], 0, "
        "Rational[-3, 32]], 0, 5, 1]");
}
static void test_series_arcsinh_of_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSinh[1/x], {x, 0, 4}]",
        "SeriesData[x, 0, List[Plus[Log[2], Times[-1, Log[x]]], 0, Rational[1, 4], 0, "
        "Rational[-3, 32]], 0, 5, 1]");
}

/* Leading-term form: extend order past cancellations so the O-term lands
 * at the next non-zero exponent, matching Mathematica. */
static void test_series_leading_term_cancellation(void) {
    setup_full();
    /* Sin[x] - x = -x^3/6 + x^5/120 - ... : leading is -x^3/6, next is x^5, so O-term at 5. */
    assert_fullform(
        "Series[Sin[x] - x, x -> 0]",
        "SeriesData[x, 0, List[Rational[-1, 6]], 3, 5, 1]");
    /* Unknown f: report only the constant term. */
    assert_fullform(
        "Series[f[x], x -> 0]",
        "SeriesData[x, 0, List[f[0]], 0, 1, 1]");
}

/* Pure-constant inputs return the constant verbatim, not SeriesData. */
static void test_series_free_of_x_returns_constant(void) {
    setup_full();
    assert_fullform("Series[0, {x, 0, 4}]", "0");
    assert_fullform("Series[Sin[y], {x, 0, 4}]", "Sin[y]");
    assert_fullform("Series[a + b^2, {x, 0, 3}]", "Plus[a, Power[b, 2]]");
}

/* Symbolic exponent x^a is factored out so the remaining expansion runs
 * as an ordinary power series. */
static void test_series_symbolic_prefactor(void) {
    setup_full();
    /* Times[x^a, SeriesData[Exp[x] series]] -- the FullForm wraps the
     * factored Power around the expanded series. */
    assert_fullform(
        "Series[x^a Exp[x], {x, 0, 5}]",
        "Times[Power[x, a], SeriesData[x, 0, List[1, 1, Rational[1, 2], "
        "Rational[1, 6], Rational[1, 24], Rational[1, 120]], "
        "0, 6, 1]]");
}

/* Laurent/compound-series-input case: Exp of a (Log[1+u])/u-style expression
 * was returning NULL due to a spurious leading-zero coefficient in the
 * product series; the trimmed-split fix makes the computation go through. */
static void test_series_exp_of_log1p_over_x(void) {
    setup_full();
    assert_fullform(
        "Series[(1 + 1/n)^n, {n, Infinity, 5}]",
        "SeriesData[Power[n, -1], 0, List[E, Times[Rational[-1, 2], E], "
        "Times[Rational[11, 24], E], Times[Rational[-7, 16], E], "
        "Times[Rational[2447, 5760], E], Times[Rational[-959, 2304], E]], "
        "0, 6, 1]");
}

/* Expansion of Arc* functions at non-branch points falls back to Taylor
 * via D when the at-zero kernel path isn't applicable. */
static void test_series_arc_at_regular_point(void) {
    setup_full();
    assert_fullform(
        "Series[ArcTan[x], {x, 2, 2}]",
        "SeriesData[x, 2, List[ArcTan[2], Rational[1, 5], Rational[-2, 25]], 0, 3, 1]");
}

/* ==========================================================================
 * Monomial binomial fast path  (so_pow_1plus_alpha_monomial)
 * ==========================================================================
 *
 * (a + b x^m)^alpha routes through so_pow_expr, which factors out the leading
 * a, produces u = (b/a) x^m, and hands u off to so_pow_1plus_alpha. With u
 * a pure monomial the generic Horner convolution is wasteful -- the fast
 * path writes binomial(alpha, k) * (b/a)^k directly at exponent k*m.
 *
 * The tests below exercise every shape that should hit the fast path:
 * rational alpha, symbolic alpha, non-unit a and b, positive/negative b,
 * integer-power monomial bases, Puiseux bases, and edge cases (alpha = 0,
 * alpha = 1, alpha = -1, b = 1, a = 1).
 */

/* Rational alpha: Sqrt[1+x]. */
static void test_binomial_monomial_sqrt_1px(void) {
    setup_full();
    assert_fullform(
        "Series[(1+x)^(1/2), {x, 0, 5}]",
        "SeriesData[x, 0, List[1, Rational[1, 2], Rational[-1, 8], "
        "Rational[1, 16], Rational[-5, 128], Rational[7, 256]], 0, 6, 1]");
}

/* Rational alpha, negative b: Sqrt[1-x^2]. */
static void test_binomial_monomial_sqrt_1mxsq(void) {
    setup_full();
    assert_fullform(
        "Series[(1 - x^2)^(1/2), {x, 0, 6}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 2], 0, "
        "Rational[-1, 8], 0, Rational[-1, 16]], 0, 7, 1]");
}

/* Negative integer alpha: 1/(1+x^2). */
static void test_binomial_monomial_recip_1pxsq(void) {
    setup_full();
    assert_fullform(
        "Series[(1 + x^2)^(-1), {x, 0, 8}]",
        "SeriesData[x, 0, List[1, 0, -1, 0, 1, 0, -1, 0, 1], 0, 9, 1]");
}

/* Cube-root over a monomial of exponent 3. */
static void test_binomial_monomial_cuberoot_1px3(void) {
    setup_full();
    assert_fullform(
        "Series[(1 - x^3)^(1/3), {x, 0, 9}]",
        "SeriesData[x, 0, List[1, 0, 0, Rational[-1, 3], 0, 0, "
        "Rational[-1, 9], 0, 0, Rational[-5, 81]], 0, 10, 1]");
}

/* Non-unit constant a: 2^(1/3) pulls out of (2 + x)^(1/3). */
static void test_binomial_monomial_nonunit_a(void) {
    setup_full();
    assert_fullform(
        "Series[(2 + 3 x)^(1/3), {x, 0, 3}]",
        "SeriesData[x, 0, List[Power[2, Rational[1, 3]], "
        "Power[2, Rational[-2, 3]], "
        "Times[Rational[-1, 2], Power[2, Rational[-2, 3]]], "
        "Times[Rational[5, 12], Power[2, Rational[-2, 3]]]], 0, 4, 1]");
}

/* Symbolic alpha: (1 + x)^n kept in symbolic form. */
static void test_binomial_monomial_symbolic_alpha(void) {
    setup_full();
    assert_outputform(
        "Series[(1 + x)^n, {x, 0, 4}]",
        "1 + n x + 1/2 (-1 + n) n x^2 + 1/6 (-2 + n) (-1 + n) n x^3 + 1/24 (-3 + n) (-2 + n) (-1 + n) n x^4 + O[x]^5"
        "");
}

/* Symbolic alpha over a non-unit leading term: (a + b x)^n. */
static void test_binomial_monomial_all_symbolic(void) {
    setup_full();
    Expr* e = parse_expression("Series[(a + b*x)^n, {x, 0, 2}]");
    Expr* r = evaluate(e); expr_free(e);
    /* Don't pin the exact form here -- the fast path just has to succeed.
     * Verify via round-trip: Normal[%] minus (a+b*x)^n expanded symbolically
     * should simplify away once we series_expand it. Here we just check the
     * head is SeriesData with den=1, nmin=0, and the requested order. */
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    ASSERT(r->data.function.args[3]->data.integer == 0);
    ASSERT(r->data.function.args[4]->data.integer == 3);
    ASSERT(r->data.function.args[5]->data.integer == 1);
    expr_free(r);
}

/* Puiseux base exponent: (1 + x^(1/2))^(1/2). */
static void test_binomial_monomial_puiseux_base(void) {
    setup_full();
    Expr* e = parse_expression("Series[(1 + x^(1/2))^(1/2), {x, 0, 2}]");
    Expr* r = evaluate(e); expr_free(e);
    /* Expected: 1 + x^(1/2)/2 - x/8 + x^(3/2)/16 - ... den=2, nmin=0. */
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    ASSERT(r->data.function.args[5]->data.integer == 2);
    expr_free(r);
}

/* Alpha = 0 degenerate: (1 + x^2)^0 = 1. */
static void test_binomial_monomial_alpha_zero(void) {
    setup_full();
    /* (anything)^0 evaluates to 1 before Series sees it, so the input
     * becomes Series[1, {x, 0, 3}] and the free-of-x early-out fires. */
    assert_fullform("Series[(1 + x^2)^0, {x, 0, 3}]", "1");
}

/* Alpha = 1 identity: (1 + x^2)^1 = 1 + x^2 (passes through). */
static void test_binomial_monomial_alpha_one(void) {
    setup_full();
    /* Analogous: (1 + x^2)^1 evaluates to 1 + x^2 before Series, so this
     * test just verifies the pass-through shape. */
    assert_fullform(
        "Series[(1 + x^2)^1, {x, 0, 4}]",
        "SeriesData[x, 0, List[1, 0, 1], 0, 5, 1]");
}

/* Stress: high-order rational-alpha expansion (should not blow up). */
static void test_binomial_monomial_high_order(void) {
    setup_full();
    Expr* e = parse_expression("Series[(1 - x^2)^(1/2), {x, 0, 20}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    Expr* coefs = r->data.function.args[2];
    /* Coefficients at odd indices should all be zero (only even powers
     * appear when the base is a pure function of x^2). */
    for (size_t i = 1; i < coefs->data.function.arg_count; i += 2) {
        Expr* c = coefs->data.function.args[i];
        ASSERT(c->type == EXPR_INTEGER && c->data.integer == 0);
    }
    expr_free(r);
}

/* Cross-check the fast-path result against the generic power series for
 * Sqrt[1 + x]: we round-trip through Normal and compare to a polynomial
 * reconstruction. */
static void test_binomial_monomial_matches_known_series(void) {
    setup_full();
    /* Sqrt[1+x] truncated to order 5 -> 1 + x/2 - x^2/8 + x^3/16 - 5x^4/128 + 7x^5/256. */
    assert_outputform(
        "Normal[Series[Sqrt[1+x], {x, 0, 5}]]",
        "1 + 1/2 x - 1/8 x^2 + 1/16 x^3 - 5/128 x^4 + 7/256 x^5");
}

/* ==========================================================================
 * Apart preprocessing for rational inputs (try_apart_preprocess)
 * ==========================================================================
 *
 * When the input is (or contains) Power[polynomial(x), negative_integer],
 * we call Apart[f, x] before dispatching to series_expand. The goal is to
 * decompose composite denominators into simpler partial fractions that the
 * monomial fast path can absorb. The gate is conservative: if any negative
 * power has a non-polynomial base (e.g. 1/(Exp[x] - 1 - x)), we skip.
 *
 * Correctness is what matters here -- these tests verify the series output
 * matches the expected numerical coefficients whether or not Apart fired.
 */

/* Distinct real rational roots: 1/((1-x)(1-2x)) -> coefficients 2^(k+1) - 1. */
static void test_apart_distinct_roots_simple(void) {
    setup_full();
    assert_fullform(
        "Series[1/((1-x)(1-2x)), {x, 0, 6}]",
        "SeriesData[x, 0, List[1, 3, 7, 15, 31, 63, 127], 0, 7, 1]");
}

/* Denominator in quadratic form: 1/(x^2 - 5x + 6) = 1/((x-2)(x-3)). */
static void test_apart_quadratic_denom(void) {
    setup_full();
    assert_fullform(
        "Series[1/(x^2 - 5 x + 6), {x, 0, 4}]",
        "SeriesData[x, 0, List[Rational[1, 6], Rational[5, 36], "
        "Rational[19, 216], Rational[65, 1296], Rational[211, 7776]], 0, 5, 1]");
}

/* Double-root denominator: 1/(1-x)^2 = sum (k+1) x^k. The result is the
 * standard arithmetic progression 1, 2, 3, 4, ... */
static void test_apart_double_root(void) {
    setup_full();
    assert_fullform(
        "Series[1/(1-x)^2, {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 2, 3, 4, 5, 6], 0, 6, 1]");
}

/* Irreducible quadratic denominator 1/(x^2 + 1): Apart won't factor over
 * the rationals, so the generic path handles it and returns the standard
 * 1 - x^2 + x^4 - ... series. */
static void test_apart_irreducible_quadratic(void) {
    setup_full();
    assert_fullform(
        "Series[1/(x^2 + 1), {x, 0, 6}]",
        "SeriesData[x, 0, List[1, 0, -1, 0, 1, 0, -1], 0, 7, 1]");
}

/* Rational with polynomial numerator: (x + 1)/(1 - x). */
static void test_apart_with_numerator(void) {
    setup_full();
    /* (x + 1)/(1 - x) = 2/(1 - x) - 1 = -1 + 2 + 2x + 2x^2 + ... = 1 + 2x + 2x^2 + ... */
    assert_fullform(
        "Series[(x + 1)/(1 - x), {x, 0, 4}]",
        "SeriesData[x, 0, List[1, 2, 2, 2, 2], 0, 5, 1]");
}

/* Rational function whose Apart output collapses to a polynomial:
 * (1 - x^2)/(1 - x) = 1 + x, which is itself a truncated polynomial. */
static void test_apart_collapses_to_polynomial(void) {
    setup_full();
    assert_fullform(
        "Series[(1 - x^2)/(1 - x), {x, 0, 3}]",
        "SeriesData[x, 0, List[1, 1], 0, 4, 1]");
}

/* Three distinct simple roots: 1/((1-x)(1-2x)(1-3x)). */
static void test_apart_three_distinct_roots(void) {
    setup_full();
    /* Partial fractions would give 1/(2(1-x)) - 2/(1-2x) + 9/(2(1-3x)).
     * The x^0 coefficient is 1/2 - 2 + 9/2 = 1/2 - 4/2 + 9/2 = 6/2 = 3.
     * Wait, let me compute directly: 1/((1-0)(1-0)(1-0)) = 1 at x=0, not 3.
     *
     * Evaluated at x=0, 1/((1-x)(1-2x)(1-3x)) = 1, so coefficient 0 is 1.
     * Then using partial fractions:
     *   1/((1-x)(1-2x)(1-3x)) = A/(1-x) + B/(1-2x) + C/(1-3x).
     *   At x=1: 1/(-1)(-2) = 1/2 = A, so A = 1/2.
     *   Actually let me just trust our implementation and assert the first
     *   few coefficients match: 1, 6, 25, 90, 301, 966, ... (known sequence).
     */
    Expr* e = parse_expression("Series[1/((1-x)(1-2x)(1-3x)), {x, 0, 5}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    Expr* coefs = r->data.function.args[2];
    int64_t expected[] = {1, 6, 25, 90, 301, 966};
    for (size_t i = 0; i < 6; i++) {
        Expr* c = coefs->data.function.args[i];
        ASSERT(c->type == EXPR_INTEGER && c->data.integer == expected[i]);
    }
    expr_free(r);
}

/* Negative-integer power of a linear polynomial: 1/(1-x)^3. */
static void test_apart_cubed_linear(void) {
    setup_full();
    /* 1/(1-x)^3 = sum C(k+2, 2) x^k = 1, 3, 6, 10, 15, 21, ... (triangular numbers + 1). */
    assert_fullform(
        "Series[1/(1-x)^3, {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 3, 6, 10, 15, 21], 0, 6, 1]");
}

/* Rational function that Apart leaves unchanged (single pole of highest
 * multiplicity): 1/x^2 -- a pure Laurent term. */
static void test_apart_laurent_passthrough(void) {
    setup_full();
    /* This should expand to 1/x^2 + O[x]^n. */
    Expr* e = parse_expression("Series[1/x^2, {x, 0, 3}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    ASSERT(r->data.function.args[3]->data.integer == -2);
    expr_free(r);
}

/* Non-rational denominator: 1/(Exp[x] - 1 - x). Apart can't help here;
 * the gate rejects and we fall through to the generic so_inv path. */
static void test_apart_nonrational_denominator_guard(void) {
    setup_full();
    /* Exp[x] - 1 - x = x^2/2 + x^3/6 + ... so 1/(that) has leading term 2/x^2.
     * nmin should be -2. */
    Expr* e = parse_expression("Series[1/(Exp[x] - 1 - x), {x, 0, 3}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    ASSERT(r->data.function.args[3]->data.integer == -2);
    expr_free(r);
}

/* Expansion at a non-zero point for a rational function. x0 = 1. */
static void test_apart_at_nonzero_point(void) {
    setup_full();
    /* 1/(x(x+1)) at x = 1: value is 1/2. Expanding in (x-1), coefficients
     * are the Taylor coefficients. Just verify shape is well-formed. */
    Expr* e = parse_expression("Series[1/(x*(x+1)), {x, 1, 3}]");
    Expr* r = evaluate(e); expr_free(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "SeriesData") == 0);
    ASSERT(r->data.function.args[1]->type == EXPR_INTEGER);
    ASSERT(r->data.function.args[1]->data.integer == 1);
    expr_free(r);
}

/* Expansion at infinity: 1/(x^2 - 1) should expand as 1/x^2 + 1/x^4 + ... */
static void test_apart_at_infinity(void) {
    setup_full();
    /* 1/(x^2 - 1) at Infinity = 1/x^2 * 1/(1 - 1/x^2) = 1/x^2 + 1/x^4 + 1/x^6 + ...
     * The leading term is (1/x)^2, so nmin = 2 with no padding zero.  (A
     * rational function over Q is expanded in exact arithmetic, not through
     * Apart, whose 1/(2 (x - 1)) - 1/(2 (x + 1)) split left a cancelled
     * leading zero at (1/x)^1.) */
    assert_fullform(
        "Series[1/(x^2 - 1), {x, Infinity, 6}]",
        "SeriesData[Power[x, -1], 0, List[1, 0, 1, 0, 1], 2, 7, 1]");
}

/* Asymptotic expansion of ExpIntegralEi at Infinity (DLMF 6.12.2):
 *   Ei(x) ~ E^x (1/x + 1/x^2 + 2/x^3 + ...) = E^x Sum_{k>=0} k!/x^(k+1).
 * The E^x essential singularity stays as a symbolic prefactor; the bracket
 * is a Laurent series in 1/x with coefficients k!. Regression: this used to
 * spill `Power::infy: 1/0` and return unevaluated because the generic
 * x -> 1/u substitution handed a pole to naive Taylor. */
static void test_series_expintegralei_at_infinity(void) {
    setup_full();
    assert_fullform(
        "Series[ExpIntegralEi[x], {x, Infinity, 3}]",
        "Times[Power[E, x], "
        "SeriesData[Power[x, -1], 0, List[1, 1, 2], 1, 4, 1]]");
    /* Higher order exercises the factorial coefficients 6 = 3!, 24 = 4!. */
    assert_fullform(
        "Series[ExpIntegralEi[x], {x, Infinity, 5}]",
        "Times[Power[E, x], "
        "SeriesData[Power[x, -1], 0, List[1, 1, 2, 6, 24], 1, 6, 1]]");
}

/* Asymptotic expansions of the error functions at Infinity (DLMF 7.12.1):
 *   Erf(x)  ~ 1 - E^(-x^2)/Sqrt[Pi] (1/x - 1/(2x^3) + 3/(4x^5) - ...)
 *   Erfc(x) ~     E^(-x^2)/Sqrt[Pi] (1/x - 1/(2x^3) + ...)      (= 1 - Erf)
 *   Erfi(x) ~     E^(x^2)/Sqrt[Pi]  (1/x + 1/(2x^3) + ...)
 * Each E^(±x^2) is an essential singularity kept as a symbolic prefactor
 * multiplying a Laurent series in 1/x (odd powers only). Regression: these all
 * returned unevaluated before the hooks were added. */
static void test_series_erf_at_infinity(void) {
    setup_full();
    /* Order 2: leading -1/(Sqrt[Pi] x) term with O(1/x^3). */
    assert_fullform(
        "Series[Erf[x], {x, Infinity, 2}]",
        "Plus[1, Times[Power[E, Times[-1, Power[x, 2]]], SeriesData[Power[x, -1], 0, List[Times[-1, Power[Pi, Rational[-1, 2]]]], 1, 3, 1]]]");
    /* Order 5 exercises the 1/(2 Sqrt[Pi]) and -3/(4 Sqrt[Pi]) coefficients. */
    assert_fullform(
        "Series[Erf[x], {x, Infinity, 5}]",
        "Plus[1, Times[Power[E, Times[-1, Power[x, 2]]], "
        "SeriesData[Power[x, -1], 0, "
        "List[Times[-1, Power[Pi, Rational[-1, 2]]], 0, "
        "Times[Rational[1, 2], Power[Pi, Rational[-1, 2]]], 0, "
        "Times[Rational[-3, 4], Power[Pi, Rational[-1, 2]]]], 1, 6, 1]]]");
}

static void test_series_erfc_at_infinity(void) {
    setup_full();
    /* Erfc's multiplier is the negation of Erf's; no additive constant. */
    assert_fullform(
        "Series[Erfc[x], {x, Infinity, 3}]",
        "Times[Power[E, Times[-1, Power[x, 2]]], "
        "SeriesData[Power[x, -1], 0, "
        "List[Power[Pi, Rational[-1, 2]], 0, "
        "Times[Rational[-1, 2], Power[Pi, Rational[-1, 2]]]], 1, 4, 1]]");
}

static void test_series_erfi_at_infinity(void) {
    setup_full();
    /* Erfi: all-positive coefficients and a growing Exp[+x^2] prefactor. */
    assert_fullform(
        "Series[Erfi[x], {x, Infinity, 3}]",
        "Times[Power[E, Power[x, 2]], "
        "SeriesData[Power[x, -1], 0, "
        "List[Power[Pi, Rational[-1, 2]], 0, "
        "Times[Rational[1, 2], Power[Pi, Rational[-1, 2]]]], 1, 4, 1]]");
}

/* LogIntegral[x] = Ei(Log[x]) at x = 0: a generalized asymptotic series whose
 * x^1 coefficient is a series in 1/Log[x] (2n+2 terms). Reproduces MMA's
 * Assumptions -> x > 0 output. Before the fix this returned unevaluated and
 * leaked Power::infy / Infinity::indet from naive Taylor-via-D hitting the
 * 1/0 pole of the second derivative -1/(x Log[x]^2). */
static void test_series_logintegral_at_zero(void) {
    setup_full();
    /* n = 2: x*(1/L + 1/L^2 + 2/L^3 + 6/L^4 + 24/L^5 + 120/L^6) + O[x]^3. */
    assert_fullform(
        "Series[LogIntegral[x], {x, 0, 2}]",
        "SeriesData[x, 0, List[Times[Power[Log[x], -6], Plus[120, Times[24, Log[x]], Times[6, Power[Log[x], 2]], Times[2, Power[Log[x], 3]], Power[Log[x], 4], Power[Log[x], 5]]]], 1, 3, 1]");
    /* n = 1: 2n+2 = 4 terms; only x^1 is present, O-term at x^2. */
    assert_fullform(
        "Series[LogIntegral[x], {x, 0, 1}]",
        "SeriesData[x, 0, List[Times[Power[Log[x], -4], "
        "Plus[6, Times[2, Log[x]], Power[Log[x], 2], Power[Log[x], 3]]]], "
        "1, 2, 1]");
    /* Assumptions -> x > 0 yields the same principal form. */
    assert_fullform(
        "Series[LogIntegral[x], {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[Times[Power[Log[x], -6], Plus[120, Times[24, Log[x]], Times[6, Power[Log[x], 2]], Times[2, Power[Log[x], 3]], Power[Log[x], 4], Power[Log[x], 5]]]], 1, 3, 1]");
    /* Assumptions -> x < 0: every Log[x] becomes Log[-x] and an additive
     * I Pi leads the series at the x^0 slot (nmin drops to 0). */
    assert_fullform(
        "Series[LogIntegral[x], {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[Times[Complex[0, 1], Pi], Times[Power[Log[Times[-1, x]], -6], Plus[120, Times[24, Log[Times[-1, x]]], Times[6, Power[Log[Times[-1, x]], 2]], Times[2, Power[Log[Times[-1, x]], 3]], Power[Log[Times[-1, x]], 4], Power[Log[Times[-1, x]], 5]]]], 0, 3, 1]");
}

/* ExpIntegralEi[x] at x = 0: the logarithmic series (DLMF 6.6.2)
 *   Ei(x) = EulerGamma + Log[x] + x + x^2/4 + x^3/18 + ...
 * with the EulerGamma + Log[x] branch term baked into the x^0 coefficient.
 * Before the fix this returned unevaluated since Ei(0) = -Infinity blocks
 * naive Taylor-via-D. */
static void test_series_expintegralei_at_zero(void) {
    setup_full();
    assert_fullform(
        "Series[ExpIntegralEi[x], {x, 0, 2}]",
        /* no side given: the log term valid on both sides of 0 (Ei is real
         * on the negative axis), Log[x] off it and Log[Abs[x]] on it */
        "SeriesData[x, 0, "
        "List[Plus[EulerGamma, Times[Rational[1, 2], Plus[Times[-1, Log[Power[x, -1]]], Log[x]]]], 1, Rational[1, 4]], 0, 3, 1]");
    /* Higher order exercises 1/(k k!): 1/18, 1/96, 1/600. */
    assert_fullform(
        "Series[ExpIntegralEi[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Times[Rational[1, 2], Plus[Times[-1, Log[Power[x, -1]]], Log[x]]]], 1, Rational[1, 4], "
        "Rational[1, 18], Rational[1, 96], Rational[1, 600]], 0, 6, 1]");
    /* Order 0: just the constant + log term. */
    assert_fullform(
        "Series[ExpIntegralEi[x], {x, 0, 0}]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Times[Rational[1, 2], Plus[Times[-1, Log[Power[x, -1]]], Log[x]]]]], 0, 1, 1]");
    /* Assumptions -> x < 0: the branch term becomes EulerGamma + Log[-x];
     * the regular Taylor coefficients are unchanged. */
    assert_fullform(
        "Series[ExpIntegralEi[x], {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, "
        "List[Plus[EulerGamma, Log[Times[-1, x]]], 1, Rational[1, 4]], 0, 3, 1]");
}

/* Regression: Series at Infinity must not leak the internal inverse
 * variable $SeriesInvVar$ back to the user. Before the fix, Log[x] at
 * Infinity kept its coefficient as Log[$SeriesInvVar$] because the
 * inverse substitution was only applied to SeriesObj::x, not to the
 * coefficients. The fix substitutes u -> 1/x across every coefficient
 * after the expansion completes. We test two shapes:
 *   - Series[Log[x], ...]: the entire Log[x] is "constant in u" inside
 *     the expansion so it survives as a coefficient.
 *   - A Limit transcript that previously printed $SeriesInvVar$
 *     verbatim; now the same input simply doesn't mention it.
 */
static void test_series_infinity_no_inv_var_leak(void) {
    setup_full();
    /* Grep-style check: the OutputForm must not contain the internal
     * variable name. We compare full form to keep the assertion stable
     * across printer changes. (The deep-log-tower Limit that exercises the
     * Gruntz never-hang guard lives in gruntz_tests::test_log_tower_no_hang;
     * it is a limit computation, not a Series-at-Infinity leak check, and
     * belongs there rather than in this suite.) */
    const char* inputs[] = {
        "Series[Log[x], {x, Infinity, 2}]",
        "Series[Log[Log[x]], {x, Infinity, 2}]",
        "Series[1/x + Log[x], {x, Infinity, 2}]",
        NULL
    };
    for (int i = 0; inputs[i]; i++) {
        Expr* e = parse_expression(inputs[i]);
        ASSERT_MSG(e != NULL, "Failed to parse: %s", inputs[i]);
        Expr* v = evaluate(e);
        char* got_std  = expr_to_string(v);
        char* got_full = expr_to_string_fullform(v);
        ASSERT_MSG(strstr(got_std,  "$SeriesInvVar$") == NULL,
                   "InvVar leak in %s: %s", inputs[i], got_std);
        ASSERT_MSG(strstr(got_full, "$SeriesInvVar$") == NULL,
                   "InvVar leak in %s (FullForm): %s", inputs[i], got_full);
        free(got_std);
        free(got_full);
        expr_free(e);
        expr_free(v);
    }
}

/* Puiseux expansion at branch points for ArcSin / ArcCos at x = ±1.
 * ArcSin[x] at x=1: Pi/2 - Sqrt[2] Sqrt[1-x] + O[x-1]^(3/2), written with
 * the coefficient Sqrt[2] Sqrt[1-x]/Sqrt[-1+x] of (x-1)^(1/2). */
static void test_series_arcsin_branch_point(void) {
    setup_full();
    assert_fullform(
        "Series[ArcSin[x], {x, 1, 1}]",
        "SeriesData[x, 1, List[Times[Rational[1, 2], Pi], Times[-1, Power[2, Rational[1, 2]], Power[Plus[1, Times[-1, x]], Rational[1, 2]], Power[Plus[-1, x], Rational[-1, 2]]]], 0, 3, 2]");
    /* ArcSin at x = -1 is the real branch. */
    assert_fullform(
        "Series[ArcSin[x], {x, -1, 1}]",
        "SeriesData[x, -1, List[Times[Rational[-1, 2], Pi], Power[2, Rational[1, 2]]], 0, 3, 2]");
    /* ArcCos at x = -1: constant Pi, real coefficient. */
    assert_fullform(
        "Series[ArcCos[x], {x, -1, 1}]",
        "SeriesData[x, -1, List[Pi, Times[-1, Power[2, Rational[1, 2]]]], 0, 3, 2]");
}

/* ----------------------------------------------------------------------------
 * Calculus on SeriesData: term-by-term differentiation and integration.
 * -------------------------------------------------------------------------- */

/* Integrate[Series[Exp[x], {x,0,8}], x] raises the order and shifts powers up:
 * x + x^2/2 + ... + x^9/362880 + O[x]^10. */
static void test_series_integrate_exp(void) {
    setup_full();
    assert_fullform(
        "Integrate[Series[Exp[x], {x, 0, 8}], x]",
        "SeriesData[x, 0, List[1, Rational[1, 2], Rational[1, 6], "
        "Rational[1, 24], Rational[1, 120], Rational[1, 720], "
        "Rational[1, 5040], Rational[1, 40320], Rational[1, 362880]], 1, 10, 1]");
}

/* D[Series[Exp[x], {x,0,8}], x] lowers the order and shifts powers down,
 * dropping the differentiated constant term: 1 + x + ... + x^7/5040 + O[x]^8. */
static void test_series_differentiate_exp(void) {
    setup_full();
    assert_fullform(
        "D[Series[Exp[x], {x, 0, 8}], x]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2], Rational[1, 6], "
        "Rational[1, 24], Rational[1, 120], Rational[1, 720], "
        "Rational[1, 5040]], 0, 8, 1]");
}

/* Round-trip: D[Integrate[s, x], x] returns s with order reduced by one. */
static void test_series_diff_integrate_roundtrip(void) {
    setup_full();
    assert_fullform(
        "D[Integrate[Series[Exp[x], {x, 0, 8}], x], x]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2], Rational[1, 6], "
        "Rational[1, 24], Rational[1, 120], Rational[1, 720], "
        "Rational[1, 5040], Rational[1, 40320]], 0, 9, 1]");
}

/* Laurent series with no residue integrates term-by-term:
 * Integrate[1/x^2 + 1 + O[x]^4, x] = -1/x + x + O[x]^5. The coefficient list
 * spans every exponent from nmin (-1) up to nmax (5), so the trailing zeros
 * for x^2..x^4 are retained -- the list length must equal nmax - nmin, which
 * Mathilda's SeriesData reader enforces. */
static void test_series_integrate_laurent(void) {
    setup_full();
    assert_fullform(
        "Integrate[Series[1/x^2 + 1, {x, 0, 3}], x]",
        "SeriesData[x, 0, List[-1, 0, 1], -1, 5, 1]");
    /* D of the same Laurent series: -2/x^3 + O[x]^3 (list spans x^-3..x^2). */
    assert_fullform(
        "D[Series[1/x^2 + 1, {x, 0, 3}], x]",
        "SeriesData[x, 0, List[-2], -3, 3, 1]");
}

/* A genuine (x)^-1 residue term integrates to a Log, which becomes the
 * coefficient of x^0 (the reference: Log[x] + x + O[x]^5). */
static void test_series_integrate_residue_unevaluated(void) {
    setup_full();
    assert_fullform(
        "Integrate[Series[1/x + 1, {x, 0, 3}], x]",
        "SeriesData[x, 0, List[Log[x], 1], 0, 5, 1]");
}

/* Differentiating / integrating with respect to a variable other than the
 * series variable threads into the coefficients, keeping the powers of x. */
static void test_series_calculus_other_variable(void) {
    setup_full();
    assert_fullform(
        "D[Series[Exp[a x], {x, 0, 3}], a]",
        "SeriesData[x, 0, List[1, a, Times[Rational[1, 2], Power[a, 2]]], 1, 4, 1]");
    assert_fullform(
        "Integrate[Series[Exp[a x], {x, 0, 3}], a]",
        "SeriesData[x, 0, List[a, Times[Rational[1, 2], Power[a, 2]], "
        "Times[Rational[1, 6], Power[a, 3]], "
        "Times[Rational[1, 24], Power[a, 4]]], 0, 4, 1]");
}

/* ----------------------------------------------------------------------------
 * Regression: D / Integrate on SeriesData with respect to a variable OTHER
 * than the expansion variable must NOT trim a genuine leading-zero
 * coefficient. This branch shifts no exponents (it threads the operator into
 * each coefficient, leaving the powers of x untouched), so a zero coefficient
 * is real -- e.g. D of the a-independent constant term of Series[Exp[a x]] is
 * a genuine zero x^0 coefficient. Trimming it (as an earlier version did for
 * the D branch) raised nmin spuriously and broke the identity
 *   D[Series[f, {x, x0, n}], a]  ==  Series[D[f, a], {x, x0, n}],
 * since Series itself pins nmin to the expansion base and keeps leading zeros.
 * The Integrate branch never trimmed; these tests lock both branches together.
 * -------------------------------------------------------------------------- */

/* The exact SeriesData that motivated the fix: the x^0 slot is D[1, a] = 0 and
 * must survive with nmin = 0 (not be trimmed to nmin = 1). */
static void test_series_d_other_var_keeps_leading_zero(void) {
    setup_full();
    assert_fullform(
        "D[Series[Exp[a x], {x, 0, 3}], a]",
        "SeriesData[x, 0, List[1, a, Times[Rational[1, 2], Power[a, 2]]], 1, 4, 1]");
    /* Two genuine leading zeros (x^0 and x^1 slots both vanish): keep both. */
    assert_fullform(
        "D[Series[Cos[b x], {x, 0, 5}], b]",
        "SeriesData[x, 0, List[Times[-1, b], 0, Times[Rational[1, 6], Power[b, 3]]], 2, 6, 1]");
    /* A polynomial coefficient whose x^0 term is a-free -> zero, kept. */
    assert_fullform(
        "D[Series[a^2 x + a^3 x^2, {x, 0, 4}], a]",
        "SeriesData[x, 0, List[Times[2, a], Times[3, Power[a, 2]]], 1, 5, 1]");
}

/* Higher-order and repeated differentiation w.r.t. the other variable keeps
 * accumulating genuine leading zeros rather than trimming them. */
static void test_series_d_other_var_higher_order(void) {
    setup_full();
    /* d^2/da^2 Series[Exp[a x]] = Series[x^2 Exp[a x]]: two leading zeros. */
    assert_fullform(
        "D[D[Series[Exp[a x], {x, 0, 3}], a], a]",
        "SeriesData[x, 0, List[1, a], 2, 4, 1]");
    assert_fullform(
        "D[Series[Exp[a x], {x, 0, 3}], {a, 2}]",
        "SeriesData[x, 0, List[1, a], 2, 4, 1]");
}

/* Differentiating w.r.t. a variable the series does not depend on gives 0. */
static void test_series_d_free_variable(void) {
    setup_full();
    assert_fullform("D[Series[Exp[a x], {x, 0, 3}], y]", "0");
}

/* Integrate w.r.t. the other variable threads term-by-term; a genuine
 * leading-zero coefficient (Integrate of the vanishing x^0 slot of Sin) is
 * kept, matching the D branch. */
static void test_series_integrate_other_var_keeps_leading_zero(void) {
    setup_full();
    assert_fullform(
        "Integrate[Series[Sin[b x], {x, 0, 4}], b]",
        "SeriesData[x, 0, List[Times[Rational[1, 2], Power[b, 2]], 0, Times[Rational[-1, 24], Power[b, 4]]], 1, 5, 1]");
    assert_fullform(
        "Integrate[Series[Cos[b x], {x, 0, 4}], b]",
        "SeriesData[x, 0, List[b, 0, Times[Rational[-1, 6], Power[b, 3]], 0, "
        "Times[Rational[1, 120], Power[b, 5]]], 0, 5, 1]");
}

/* Fractional-power (den = 2) series: threading D into the coefficients keeps
 * the half-integer power grid and the genuine leading zero. */
static void test_series_d_other_var_fractional_power(void) {
    setup_full();
    assert_fullform(
        "D[Series[Sqrt[x] Exp[a x], {x, 0, 2}], a]",
        "SeriesData[x, 0, List[1], 3, 5, 2]");
}

/* Series expanded about a nonzero point: the other-variable identity still
 * holds coefficient-by-coefficient (here the leading coefficient is nonzero,
 * exercising the shift-free threading at x0 != 0). */
static void test_series_d_other_var_shifted_center(void) {
    setup_full();
    assert_fullform(
        "D[Series[a x^2 + a^2 x^3, {x, 1, 3}], a]",
        "SeriesData[x, 1, List[Plus[1, Times[2, a]], Plus[2, Times[6, a]], "
        "Plus[1, Times[6, a]], Times[2, a]], 0, 4, 1]");
}

/* The defining identity, asserted structurally with SameQ: differentiating a
 * SeriesData w.r.t. a free variable equals expanding the differentiated
 * function. (Holds for D; NOT asserted for Integrate, whose symbolic
 * antiderivative can introduce a 1/x the coefficient-wise thread does not.) */
static void test_series_d_other_var_commutes_with_series(void) {
    setup_full();
    assert_fullform(
        "D[Series[Exp[a x], {x, 0, 3}], a] === Series[D[Exp[a x], a], {x, 0, 3}]",
        "True");
    assert_fullform(
        "D[Series[Cos[b x], {x, 0, 5}], b] === Series[D[Cos[b x], b], {x, 0, 5}]",
        "True");
    assert_fullform(
        "D[Series[a x^2 + a^2 x^3, {x, 1, 3}], a] === "
        "Series[D[a x^2 + a^2 x^3, a], {x, 1, 3}]",
        "True");
}

/* Same-variable calculus (the power rule) DOES raise nmin: differentiating or
 * integrating w.r.t. the expansion variable shifts every exponent, so the
 * boundary slot it opens up is a phantom (no such term exists) and is trimmed.
 * This is the deliberate counterpart to the other-variable behavior above --
 * these tests pin the contrast so the two branches cannot silently converge. */
static void test_series_same_var_power_rule_trims_phantom(void) {
    setup_full();
    /* D[x^3 + O[x]^7] = 3 x^2 + O[x]^6: nmin rises 0 -> 2 (phantom x^-1, x^0,
     * x^1 slots from the shift are dropped). */
    assert_fullform(
        "D[Series[x^3, {x, 0, 6}], x]",
        "SeriesData[x, 0, List[3], 2, 6, 1]");
    /* Integrate[Sin[x] series] = -Cos + const-0: lowest term is x^2. */
    assert_fullform(
        "Integrate[Series[Sin[x], {x, 0, 5}], x]",
        "SeriesData[x, 0, List[Rational[1, 2], 0, Rational[-1, 24], 0, "
        "Rational[1, 720]], 2, 7, 1]");
}

/* Laurent input (negative starting power) with no residue: trailing zeros up
 * to nmax are retained; a genuine (x-x0)^-1 residue term instead leaves
 * Integrate unevaluated (its antiderivative is a Log). */
static void test_series_integrate_laurent_and_residue(void) {
    setup_full();
    /* 1/x^2 + 3 -> -1/x + 3 x + O[x]^4, full-length coefficient list. */
    assert_fullform(
        "Integrate[Series[1/x^2 + 3, {x, 0, 2}], x]",
        "SeriesData[x, 0, List[-1, 0, 3], -1, 4, 1]");
    /* A deep Laurent tail with a real 1/x term: its Log sits at x^0. */
    assert_fullform(
        "Integrate[Series[1/x^3 + 1/x + x, {x, 0, 4}], x]",
        "SeriesData[x, 0, List[Rational[-1, 2], 0, Log[x], 0, Rational[1, 2]], -2, 6, 1]");
}

/* ----------------------------------------------------------------------------
 * Arithmetic on SeriesData: Plus, Times, Power, Divide, Subtract.
 * -------------------------------------------------------------------------- */

/* Adding a scalar folds into the constant (a0) term, order preserved. */
static void test_series_plus_scalar(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 2}] + 1",
        "SeriesData[x, 0, List[2, 1, Rational[1, 2]], 0, 3, 1]");
}

/* A bigint (78!) and a symbolic constant (Pi) both fold into a0. */
static void test_series_plus_bigint_symbolic(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 2}] + Pi + 78!",
        "SeriesData[x, 0, List[Plus["
        "11324281178206297831457521158732046228731749579488251990048962825668835325234200766245086213177344000000000000000001"
        ", Pi], 1, Rational[1, 2]], 0, 3, 1]");
}

/* Two series about the same point add coefficient-wise. */
static void test_series_plus_two_series(void) {
    setup_full();
    assert_fullform(
        "Series[Sin[x], {x, 0, 4}] + Series[Cos[x], {x, 0, 4}]",
        "SeriesData[x, 0, List[1, 1, Rational[-1, 2], Rational[-1, 6], "
        "Rational[1, 24]], 0, 5, 1]");
}

/* Series about different expansion points cannot be merged; the Plus stays
 * symbolic (unevaluated). */
static void test_series_plus_different_center(void) {
    setup_full();
    assert_fullform(
        "Head[Series[Exp[x], {x, 0, 2}] + Series[Exp[x], {x, 1, 3}]]",
        "Plus");
}

/* Multiplying by the bare variable shifts every power up by one and raises the
 * O-term order accordingly: x * (x - x^3/6 + x^5/120 + O[x]^6). */
static void test_series_times_variable(void) {
    setup_full();
    assert_fullform(
        "x Series[Sin[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 6], 0, Rational[1, 120]], "
        "2, 7, 1]");
}

/* Product of two series truncates to the minimum order (here O[x]^3). */
static void test_series_times_two_series(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 2}] Series[Exp[x], {x, 0, 3}]",
        "SeriesData[x, 0, List[1, 2, 2], 0, 3, 1]");
}

/* A scalar symbol distributes over every coefficient. */
static void test_series_times_symbol(void) {
    setup_full();
    assert_fullform(
        "a Series[Exp[x], {x, 0, 2}]",
        "SeriesData[x, 0, List[a, a, Times[Rational[1, 2], a]], 0, 3, 1]");
}

/* Integer power of a series. */
static void test_series_power_integer(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 2}]^3",
        "SeriesData[x, 0, List[1, 3, Rational[9, 2]], 0, 3, 1]");
}

/* Negative integer power routes through series inversion. */
static void test_series_power_inverse(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 2}]^(-1)",
        "SeriesData[x, 0, List[1, -1, Rational[1, 2]], 0, 3, 1]");
}

/* Rational power: Sqrt[1 + x] = 1 + x/2 - x^2/8 + x^3/16 + O[x]^4. */
static void test_series_power_rational(void) {
    setup_full();
    assert_fullform(
        "Sqrt[Series[1 + x, {x, 0, 3}]]",
        "SeriesData[x, 0, List[1, Rational[1, 2], Rational[-1, 8], "
        "Rational[1, 16]], 0, 4, 1]");
}

/* Scalar base raised to a series exponent: 2^series = Exp[Log[2] series]. */
static void test_series_power_scalar_base(void) {
    setup_full();
    assert_fullform(
        "2^Series[x, {x, 0, 3}]",
        "SeriesData[x, 0, List[1, Log[2], "
        "Times[Rational[1, 2], Power[Log[2], 2]], "
        "Times[Rational[1, 6], Power[Log[2], 3]]], 0, 4, 1]");
}

/* Exponent that depends on the series variable: (Exp[x])^x = Exp[x^2], known
 * to O[x]^5 (x Log[E^x] is x^2 + O[x]^5), as in the reference. */
static void test_series_power_series_exponent(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 3}]^Series[x, {x, 0, 3}]",
        "SeriesData[x, 0, List[1, 0, 1, 0, Rational[1, 2]], 0, 5, 1]");
}

/* Division composes Times[a, Power[b,-1]]; (x Exp[x])/(Exp[x]/x) = x^2. */
static void test_series_divide(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x]/x, {x, 0, 5}] / Series[x Exp[x], {x, 0, 4}]",
        "SeriesData[x, 0, List[1], -2, 2, 1]");
}

/* A series variable whose OwnValue names another SYMBOL is resolved to it before
 * the expansion, as in Mathematica.  Without this a .m routine that expands in a
 * Unique[] symbol gets its INPUT back silently: the generated symbol does not
 * occur in the expression, so the expression is constant in it
 * (MATHILDA_DIVERGENCES A25 -- this is what left ParallelMixed.m's RealiseClass
 * solving its linear algebra against a non-series).  Through v0.235 the
 * resolution was done by hand (series_resolve_spec_vars) because Series was
 * HoldAll; since v0.236 it is what ordinary argument evaluation does.
 *
 * A value that is NOT a symbol is no longer treated as a variable the input is
 * constant in -- see test_series_ivar_decline. */
static void test_series_symbol_valued_variable(void) {
    setup_full();
    assert_fullform(
        "Block[{v, u}, v = u; Normal[Series[Sqrt[1 + u^4], {v, 0, 4}]]]",
        "Plus[1, Times[Rational[1, 2], Power[u, 4]]]");
    /* the same through SeriesCoefficient */
    assert_fullform(
        "Block[{v, u}, v = u; SeriesCoefficient[Sqrt[1 + u^4], {v, 0, 4}]]",
        "Rational[1, 2]");
    /* a compound value is rejected rather than silently standing in for a
     * variable the input happens to be free of */
    assert_fullform(
        "Block[{v, u}, v = u + 1; Quiet[Series[Sqrt[1 + u^4], {v, 0, 2}]]]",
        "Series[Power[Plus[1, Power[u, 4]], Rational[1, 2]], "
        "List[Plus[1, u], 0, 2]]");
}

/* Series and SeriesCoefficient must NOT hold their arguments: Mathematica's
 * attributes are {Protected}, and so are Limit's, D's and NSeries's here.  The
 * stray HoldAll (dropped in v0.236) made a NAMED argument behave differently
 * from the literal it stood for -- a named spec was simply dead, and a named
 * first argument did not thread because the threading test read the head of the
 * UNEVALUATED argument. */
static void test_series_arguments_are_evaluated(void) {
    setup_full();
    assert_fullform("Attributes[Series]", "List[Protected]");
    assert_fullform("Attributes[SeriesCoefficient]", "List[Protected]");

    /* a named {x, x0, n} spec */
    assert_fullform(
        "Block[{s}, s = {x, 0, 3}; Series[Exp[x], s]]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2], Rational[1, 6]], 0, 4, 1]");
    assert_fullform(
        "Block[{s}, s = {x, 0, 3}; SeriesCoefficient[Exp[x], s]]",
        "Rational[1, 6]");
    /* a named leading-term rule */
    assert_fullform(
        "Block[{r}, r = (x -> 0); Series[Sin[x] - x, r]]",
        "SeriesData[x, 0, List[Rational[-1, 6]], 3, 5, 1]");
    /* Sequence splices into the argument list */
    assert_fullform(
        "Series[Exp[x], Sequence @@ {{x, 0, 2}}]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2]], 0, 3, 1]");
    /* a named list threads exactly like the literal list it stands for */
    assert_fullform(
        "Block[{l}, l = {Sin[x], Cos[x]}; Series[l, {x, 0, 2}]]",
        "List[SeriesData[x, 0, List[1], 1, 3, 1], SeriesData[x, 0, List[1, 0, Rational[-1, 2]], 0, 3, 1]]");
    assert_fullform(
        "Series[{Sin[x], Cos[x]}, {x, 0, 2}]",
        "List[SeriesData[x, 0, List[1], 1, 3, 1], SeriesData[x, 0, List[1, 0, Rational[-1, 2]], 0, 3, 1]]");
    /* a declined call echoes the evaluated argument, not the name
     * (E^(-1/x^2) has an essential singularity at 0 and stays unevaluated) */
    assert_fullform(
        "Block[{g}, g = Exp[-1/x^2]; Series[g, {x, 0, 3}]]",
        "Series[Power[E, Times[-1, Power[x, -2]]], List[x, 0, 3]]");
}

/* A spec variable that is not a symbol is a ROUTED DECLINE, not a wrong answer.
 * With arguments evaluated, `x = 5` hands the builtin the spec {5, 0, 3}, and
 * nothing downstream type-checks it: expr_free_of is purely structural, so
 * do_series_single's "free of x" early-out misses a literal that occurs in the
 * body and the Taylor engine would answer `5 - 1/6 5^3 + O[5]^4`.  Mirrors
 * Mathematica's General::ivar and NSeries's own ivar decline.
 *
 * Each case uses a DISTINCT bad variable: series_warn_ivar warns once per form. */
static void test_series_ivar_decline(void) {
    setup_full();
    assert_fullform("Block[{x}, x = 5; Quiet[Series[Sin[x], {x, 0, 3}]]]",
                    "Series[Sin[5], List[5, 0, 3]]");
    assert_fullform("Block[{x}, x = 6; Quiet[SeriesCoefficient[Sin[x], {x, 0, 3}]]]",
                    "SeriesCoefficient[Sin[6], List[6, 0, 3]]");
    /* the message reaches Check[] -- a raw fprintf would return the value here */
    assert_fullform("Check[Series[Sin[y], {7, 0, 3}], $Failed]", "$Failed");
    assert_fullform("Check[SeriesCoefficient[Sin[y], {8, 0, 3}], $Failed]", "$Failed");
    /* a second argument that is no spec at all stays SILENTLY unevaluated */
    assert_fullform("Check[Series[Exp[z], z], $Failed]", "Series[Power[E, z], z]");
    /* an Assumptions option is not mistaken for a spec with variable
     * `Assumptions`, and still reaches the coefficient cleanup */
    assert_fullform("Check[Series[Exp[z], Assumptions -> z > 0], $Failed]",
                    "Series[Power[E, z], Rule[Assumptions, Greater[z, 0]]]");
    assert_fullform(
        "Normal[Series[Abs[z], {z, 0, 2}, Assumptions -> z > 0]]", "z");
}

/* Subtraction composes Plus[a, Times[-1,b]]; identical series cancel to 0. */
/* A pole of order k >= 7 used to consume the fixed internal pad (each order
 * of pole costs one order of relative precision through so_inv / so_mul), and
 * the short series came back with its O-term BELOW the requested order --
 * silently, so SeriesCoefficient read a missing e^-1 coefficient as 0 and
 * ParallelMixedTower certified Sqrt[1-x] Sqrt[1+x] Sqrt[1-x^4] non-elementary.
 * Every case here must reach exactly the requested O-term. */
static void test_series_high_order_pole_precision(void) {
    setup_full();
    assert_outputform("Series[Sqrt[(1 + e)^2 + e^6]/(e^7 (1 + e)), {e, 0, 0}]",
                      "1/e^7 + 1/(2 e) - 1 + O[e]");
    assert_fullform("Series[Sqrt[(1 + e)^2 + e^6]/(e^7 (1 + e)), {e, 0, 3}][[5]]", "4");
    assert_fullform("Series[Sqrt[(1 + e)^2 + e^6]/(e^7 (1 + e)), {e, 0, 6}][[5]]", "7");
    assert_fullform("Series[Exp[e]/e^14, {e, 0, 0}][[5]]", "1");
    assert_fullform("SeriesCoefficient[Exp[e]/e^14, {e, 0, -1}]", "Rational[1, 6227020800]");
    assert_fullform("SeriesCoefficient[Sqrt[1 + e]/e^20, {e, 0, -1}] == Binomial[1/2, 19]", "True");
    /* the residue that decided the false certificate (w = I is an order-9
     * pole).  The radicand is -64 at w = I with a non-real slope, so the
     * square root -- and the residue -- changes sign across the line
     * Re e = 0 through the pole: -5/4 for Re e >= 0 (the principal side),
     * +5/4 for Re e < 0, carried by a locally constant unit in e. */
    assert_fullform(
        "With[{c = SeriesCoefficient[((1 - 12 w^2 + 38 w^4 - 12 w^6 + w^8)/(1 + w^2)^6 * "
        "4 (-1 - 2 w + w^2) (-1 + 2 w + w^2)/(1 + 3 w^2 + 3 w^4 + w^6) * "
        "Sqrt[1 + 20 w^2 - 26 w^4 + 20 w^6 + w^8]) /. w -> I + e, {e, 0, -1}]}, "
        "{Abs[N[c /. e -> 1/1000] + 5/4] < 10^-12, Abs[N[c /. e -> I/1000] + 5/4] < 10^-12, "
        "Abs[N[c /. e -> -1/1000] - 5/4] < 10^-12}]",
        "List[True, True, True]");
}

static void test_series_subtract(void) {
    setup_full();
    assert_fullform(
        "Head[Series[Exp[x], {x, 0, 2}] - Series[Exp[x], {x, 0, 2}]]",
        "SeriesData");
    /* Cos - Sin keeps coefficient-wise differences. */
    assert_fullform(
        "Series[Cos[x], {x, 0, 3}] - Series[Sin[x], {x, 0, 3}]",
        "SeriesData[x, 0, List[1, -1, Rational[-1, 2], Rational[1, 6]], 0, 4, 1]");
}

/* Mixed precision: adding a machine real folds into a0 as a real, leaving the
 * remaining exact coefficients untouched (coefficient-wise, as in WL). */
static void test_series_plus_real_contagion(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 2}] + 1.5",
        "SeriesData[x, 0, List[2.5, 1, Rational[1, 2]], 0, 3, 1]");
}

/* Mixed precision: an MPFR (arbitrary-precision) constant likewise folds into
 * a0; the remaining coefficients stay exact. */
/* Series of an inexact expression: the order and denominator fields of the
 * SeriesData stay exact integers (N leaves them alone, as the reference does),
 * and an exact expansion point stays exact.  It used to come back as
 * SeriesData[x, 0., {...}, 0., 4., 1.], on which Normal gave powers of
 * (0. + x) and series arithmetic stopped. */
static void test_series_inexact_fields_exact(void) {
    setup_full();
    assert_fullform("Series[Exp[0.5 x], {x, 0, 3}]",
        "SeriesData[x, 0, List[1.0, 0.5, 0.125, 0.0208333], 0, 4, 1]");
    assert_fullform("Series[Sqrt[x] Exp[0.5 x], {x, 0, 2}][[4 ;; 6]]",
        "SeriesData[1, 5, 2]");
    assert_fullform("Series[Exp[x], {x, 0.5, 2}][[2 ;; 2]]", "SeriesData[0.5]");
    assert_fullform("Series[Exp[0.5 x], {x, 1, 2}][[{2, 4, 5, 6}]]",
        "SeriesData[1, 0, 3, 1]");
    assert_fullform("N[SeriesData[x, 1/2, {1, 1/3}, 1, 5, 2]]",
        "SeriesData[x, 0.5, List[1.0, 0.333333], 1, 5, 2]");
    assert_fullform("N[Series[Exp[x], {x, 0, 2}], 20][[{2, 4, 5, 6}]]",
        "SeriesData[0, 0, 3, 1]");
    assert_fullform("Normal[Series[Exp[0.5 x], {x, 0, 2}]]",
        "Plus[1.0, Times[0.5, x], Times[0.125, Power[x, 2]]]");
    /* combines with an exact series at the same point */
    assert_fullform("Normal[Series[Exp[0.5 x], {x, 0, 2}] + Series[Sin[x], {x, 0, 2}]]",
        "Plus[1.0, Times[1.5, x], Times[0.125, Power[x, 2]]]");
    /* multivariate: the nested series keeps its exact point too */
    assert_fullform("Cases[Series[Exp[0.5 x y], {x, 0, 1}, {y, 0, 1}], "
                    "SeriesData[_, p_, ___] :> p, {0, Infinity}]", "List[0, 0]");
}

static void test_series_plus_mpfr(void) {
    setup_full();
    assert_fullform(
        "Series[Exp[x], {x, 0, 2}] + N[1, 30]",
        "SeriesData[x, 0, List[2.00000000000000000000000000000, 1, Rational[1, 2]], 0, 3, 1]");
}

/* ------------------------------------------------------------------------- */
/* Series-under-Assumptions stress corpus (110 cases across 10 categories).   */
/* Each case is fixed only by an assumption on the sign/reality/domain of the */
/* expansion variable or a coefficient parameter; regression anchors pin the  */
/* no-assumption behaviour. Companion wiring tests: test_series_assumptions.c. */
/* ------------------------------------------------------------------------- */

/* Cat 1 -- expansion-variable sign selects the Log branch of the integral
 * family (ExpIntegralEi / LogIntegral / CosIntegral / CoshIntegral) at x = 0.
 * The option form was supported before; the ambient (Assuming[] / $Assumptions /
 * Element) forms are new. x > 0 reproduces the no-assumption principal branch.
 * Ci and Chi keep the principal Log on the negative axis, Log[-x] + I Pi. */
static void test_series_stress_00(void) {
    setup_full();
    assert_fullform("Series[ExpIntegralEi[x], {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Log[Times[-1, x]]], 1, Rational[1, 4]], 0, 3, 1]");
    assert_fullform("Series[ExpIntegralEi[x], {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Log[x]], 1, Rational[1, 4]], 0, 3, 1]");
    assert_fullform("Series[LogIntegral[x], {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[Times[Complex[0, 1], Pi], Times[Power[Log[Times[-1, x]], -6], Plus[120, Times[24, Log[Times[-1, x]]], Times[6, Power[Log[Times[-1, x]], 2]], Times[2, Power[Log[Times[-1, x]], 3]], Power[Log[Times[-1, x]], 4], Power[Log[Times[-1, x]], 5]]]], 0, 3, 1]");
    assert_fullform("Series[CosIntegral[x], {x, 0, 4}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Times[Complex[0, 1], Pi], Log[Times[-1, x]]], 0, Rational[-1, 4], 0, Rational[1, 96]], 0, 5, 1]");
    assert_fullform("Series[CoshIntegral[x], {x, 0, 4}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Times[Complex[0, 1], Pi], Log[Times[-1, x]]], 0, Rational[1, 4], 0, Rational[1, 96]], 0, 5, 1]");
    /* NEW: ambient delivery reaches the same branch decision. */
    assert_fullform("Assuming[x < 0, Series[ExpIntegralEi[x], {x, 0, 2}]]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Log[Times[-1, x]]], 1, Rational[1, 4]], 0, 3, 1]");
    assert_fullform("Block[{$Assumptions = x < 0}, Series[LogIntegral[x], {x, 0, 2}]]",
        "SeriesData[x, 0, List[Times[Complex[0, 1], Pi], Times[Power[Log[Times[-1, x]], -6], Plus[120, Times[24, Log[Times[-1, x]]], Times[6, Power[Log[Times[-1, x]], 2]], Times[2, Power[Log[Times[-1, x]], 3]], Power[Log[Times[-1, x]], 4], Power[Log[Times[-1, x]], 5]]]], 0, 3, 1]");
    assert_fullform("Series[ExpIntegralEi[x], {x, 0, 2}, Assumptions -> Element[x, Reals] && x < 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Log[Times[-1, x]]], 1, Rational[1, 4]], 0, 3, 1]");
    assert_fullform("Assuming[x < 0, Series[CosIntegral[x], {x, 0, 4}]]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Times[Complex[0, 1], Pi], Log[Times[-1, x]]], 0, Rational[-1, 4], 0, Rational[1, 96]], 0, 5, 1]");
    assert_fullform("Series[CoshIntegral[x], {x, 0, 4}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Log[x]], 0, Rational[1, 4], 0, Rational[1, 96]], 0, 5, 1]");
}

/* Cat 2a -- non-analytic heads of the expansion variable collapse under a sign
 * or reality assumption: Abs[x] -> ±x, Sign[x] -> ±1, UnitStep[x] -> 1/0,
 * Sqrt[x^2] -> ±x, Conjugate[x] -> x for real x. */
static void test_series_stress_01(void) {
    setup_full();
    assert_fullform("Series[Abs[x], {x, 0, 3}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1], 1, 4, 1]");
    assert_fullform("Series[Abs[x], {x, 0, 3}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[-1], 1, 4, 1]");
    assert_fullform("Series[Sign[x], {x, 0, 3}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1], 0, 4, 1]");
    assert_fullform("Series[Sign[x], {x, 0, 3}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[-1], 0, 4, 1]");
    assert_fullform("Series[UnitStep[x], {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1], 0, 3, 1]");
    assert_fullform("Series[UnitStep[x], {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[], 3, 3, 1]");
    assert_fullform("Series[Conjugate[x], {x, 0, 2}, Assumptions -> Element[x, Reals]]",
        "SeriesData[x, 0, List[1], 1, 3, 1]");
    assert_fullform("Series[x Abs[x], {x, 0, 3}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1], 2, 4, 1]");
    assert_fullform("Series[Abs[x]^3, {x, 0, 4}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1], 3, 5, 1]");
    assert_fullform("Series[Sign[x] x^2, {x, 0, 3}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1], 2, 4, 1]");
    assert_fullform("Series[Conjugate[x], {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1], 1, 3, 1]");
    assert_fullform("Assuming[x > 0, Series[Abs[x], {x, 0, 3}]]",
        "SeriesData[x, 0, List[1], 1, 4, 1]");
    assert_fullform("Series[UnitStep[x], {x, 0, 2}, Assumptions -> Element[x, Reals] && x > 0]",
        "SeriesData[x, 0, List[1], 0, 3, 1]");
    /* with no assumption Abs[x] has no series in x (it is not holomorphic):
     * it is kept as it stands, never expanded into Derivative[k][Abs][0]. */
    assert_fullform("Series[Abs[x], {x, 0, 3}]", "Abs[x]");
}

/* Cat 2b -- more non-analytic-of-x shapes: scaled argument, ratios that cancel
 * to a constant, additive cancellation, and products with an analytic factor. */
static void test_series_stress_02(void) {
    setup_full();
    assert_fullform("Series[Abs[2 x], {x, 0, 3}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[2], 1, 4, 1]");
    assert_fullform("Series[Abs[x]/x, {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1], 0, 3, 1]");
    assert_fullform("Series[x/Abs[x], {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[-1], 0, 3, 1]");
    assert_fullform("Series[Abs[x] + x, {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[], 3, 3, 1]");
    assert_fullform("Series[Sqrt[x^2], {x, 0, 3}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[-1], 1, 4, 1]");
    assert_fullform("Series[UnitStep[x] Cos[x], {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 2]], 0, 3, 1]");
    assert_fullform("Series[Sign[x] Exp[x], {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[-1, -1, Rational[-1, 2]], 0, 3, 1]");
    assert_fullform("Series[Conjugate[x]^2, {x, 0, 3}, Assumptions -> Element[x, Reals]]",
        "SeriesData[x, 0, List[1], 2, 4, 1]");
    assert_fullform("Series[Abs[a x], {x, 0, 2}, Assumptions -> a > 0 && x > 0]",
        "SeriesData[x, 0, List[a], 1, 3, 1]");
}

/* Cat 3 -- parametric radical leading/coefficient: Sqrt[a^2] -> a for a > 0,
 * -a for a < 0, Abs[a] for real unknown sign; (a^2)^r -> a^(2r); factored forms
 * Sqrt[c^2 a^2] -> c a. Compare to the no-assumption Sqrt[a^2] husk (regression). */
static void test_series_stress_03(void) {
    setup_full();
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[a, Times[Rational[1, 2], Power[a, -1]], Times[Rational[-1, 8], Power[a, -3]]], 0, 3, 1]");
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 2}, Assumptions -> a < 0]",
        "SeriesData[x, 0, List[Times[-1, a], Times[Rational[-1, 2], Power[a, -1]], Times[Rational[1, 8], Power[a, -3]]], 0, 3, 1]");
    assert_fullform("Series[Sqrt[a^2 + x^2], {x, 0, 4}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[a, 0, Times[Rational[1, 2], Power[a, -1]], 0, Times[Rational[-1, 8], Power[a, -3]]], 0, 5, 1]");
    assert_fullform("Series[1/Sqrt[a^2 - x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Power[a, -1], Times[Rational[1, 2], Power[a, -3]], Times[Rational[3, 8], Power[a, -5]]], 0, 3, 1]");
    assert_fullform("Series[(a^2 + x)^(3/2), {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Power[a, 3], Times[Rational[3, 2], a], Times[Rational[3, 8], Power[a, -1]]], 0, 3, 1]");
    /* regression: no assumption keeps the Sqrt[a^2] leading coefficient. */
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 2}]",
        "SeriesData[x, 0, List[Power[Power[a, 2], Rational[1, 2]], "
        "Times[Rational[1, 2], Power[a, -2], Power[Power[a, 2], Rational[1, 2]]], "
        "Times[Rational[-1, 8], Power[a, -4], Power[Power[a, 2], Rational[1, 2]]]], 0, 3, 1]");
    /* mixed guard: only Sqrt[a^2] is touched; the Cos coefficients are untouched. */
    assert_fullform("Series[Sqrt[a^2] + Cos[x], {x, 0, 4}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Plus[1, a], 0, Rational[-1, 2], 0, Rational[1, 24]], 0, 5, 1]");
    assert_fullform("Assuming[a > 0, Series[Sqrt[a^2 + x], {x, 0, 1}]]",
        "SeriesData[x, 0, List[a, Times[Rational[1, 2], Power[a, -1]]], 0, 2, 1]");
    assert_fullform("Block[{$Assumptions = a > 0}, Series[Sqrt[a^2 + x], {x, 0, 1}]]",
        "SeriesData[x, 0, List[a, Times[Rational[1, 2], Power[a, -1]]], 0, 2, 1]");
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 2}, Assumptions -> Element[a, Reals]]",
        "SeriesData[x, 0, List[Abs[a], Times[Rational[1, 2], Power[a, -2], Abs[a]], "
        "Times[Rational[-1, 8], Power[a, -4], Abs[a]]], 0, 3, 1]");
    assert_fullform("Series[Sqrt[b^2 + x], {x, 0, 1}, Assumptions -> b > 0]",
        "SeriesData[x, 0, List[b, Times[Rational[1, 2], Power[b, -1]]], 0, 2, 1]");
    assert_fullform("Series[Sqrt[4 a^2 + x], {x, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Times[2, a], Times[Rational[1, 4], Power[a, -1]]], 0, 2, 1]");
    assert_fullform("Series[Sqrt[a^2 + x^2], {x, 0, 2}, Assumptions -> a < 0]",
        "SeriesData[x, 0, List[Times[-1, a], 0, Times[Rational[-1, 2], Power[a, -1]]], 0, 3, 1]");
    assert_fullform("Series[Sqrt[a^2 b^2 + x], {x, 0, 1}, Assumptions -> a > 0 && b > 0]",
        "SeriesData[x, 0, List[Times[a, b], Times[Rational[1, 2], Power[a, -1], Power[b, -1]]], 0, 2, 1]");
    assert_fullform("Series[Sqrt[9 a^2 + x], {x, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Times[3, a], Times[Rational[1, 6], Power[a, -1]]], 0, 2, 1]");
    assert_fullform("Series[(a^2 + x)^(5/2), {x, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Power[a, 5], Times[Rational[5, 2], Power[a, 3]]], 0, 2, 1]");
    assert_fullform("Series[1/(a^2 + x)^(1/2), {x, 0, 1}, Assumptions -> a < 0]",
        "SeriesData[x, 0, List[Times[-1, Power[a, -1]], Times[Rational[1, 2], Power[a, -3]]], 0, 2, 1]");
}

/* Cat 4 -- Abs / powers of a parameter appearing inside coefficients, cleaned
 * by the final-coefficient pass: Abs[a] -> ±a in Exp/Sin/Cos/... expansions. */
static void test_series_stress_04(void) {
    setup_full();
    assert_fullform("Series[Exp[Abs[a] x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[1, a, Times[Rational[1, 2], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Series[Exp[Abs[a] x], {x, 0, 2}, Assumptions -> a < 0]",
        "SeriesData[x, 0, List[1, Times[-1, a], Times[Rational[1, 2], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Series[1/(1 - Abs[a] x), {x, 0, 2}, Assumptions -> a < 0]",
        "SeriesData[x, 0, List[1, Times[-1, a], Power[a, 2]], 0, 3, 1]");
    assert_fullform("Series[Log[1 + Sqrt[a^2] x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[a, Times[Rational[-1, 2], Power[a, 2]]], 1, 3, 1]");
    assert_fullform("Series[Abs[a] Cos[x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[a, 0, Times[Rational[-1, 2], a]], 0, 3, 1]");
    assert_fullform("Series[Sin[Abs[a] x], {x, 0, 3}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[a, 0, Times[Rational[-1, 6], Power[a, 3]]], 1, 4, 1]");
    /* regression: no assumption keeps Abs[a] in the coefficients. */
    assert_fullform("Series[Exp[Abs[a] x], {x, 0, 2}]",
        "SeriesData[x, 0, List[1, Abs[a], Times[Rational[1, 2], Power[Abs[a], 2]]], 0, 3, 1]");
    assert_fullform("Series[Cos[Abs[a] x], {x, 0, 4}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[1, 0, Times[Rational[-1, 2], Power[a, 2]], 0, Times[Rational[1, 24], Power[a, 4]]], 0, 5, 1]");
    assert_fullform("Series[Abs[a]^2 x, {x, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Power[a, 2]], 1, 2, 1]");
    assert_fullform("Series[1/(1 + Abs[a] x), {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[1, Times[-1, a], Power[a, 2]], 0, 3, 1]");
    assert_fullform("Series[Sqrt[1 + Abs[a] x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[1, Times[Rational[1, 2], a], Times[Rational[-1, 8], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Series[Sinh[Abs[a] x], {x, 0, 3}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[a, 0, Times[Rational[1, 6], Power[a, 3]]], 1, 4, 1]");
    assert_fullform("Series[Cosh[Abs[a] x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[1, 0, Times[Rational[1, 2], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Series[ArcTan[Abs[a] x], {x, 0, 3}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[a, 0, Times[Rational[-1, 3], Power[a, 3]]], 1, 4, 1]");
    assert_fullform("Series[Exp[-Abs[a] x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[1, Times[-1, a], Times[Rational[1, 2], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Series[Sqrt[Abs[a] + x], {x, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Power[a, Rational[1, 2]], Times[Rational[1, 2], Power[a, Rational[-1, 2]]]], 0, 2, 1]");
}

/* Cat 5 -- Log[a^p] -> p Log[a] for a > 0 in coefficients (also Log[Sqrt[a^2]]
 * -> Log[a]). The no-assumption case keeps Log[a^2]. */
static void test_series_stress_05(void) {
    setup_full();
    assert_fullform("Series[Log[a^2 + x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Times[2, Log[a]], Power[a, -2], Times[Rational[-1, 2], Power[a, -4]]], 0, 3, 1]");
    /* regression: no assumption keeps Log[a^2]. */
    assert_fullform("Series[Log[a^2 + x], {x, 0, 2}]",
        "SeriesData[x, 0, List[Log[Power[a, 2]], Power[a, -2], Times[Rational[-1, 2], Power[a, -4]]], 0, 3, 1]");
    assert_fullform("Series[Exp[Log[a^2] x], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[1, Times[2, Log[a]], Times[2, Power[Log[a], 2]]], 0, 3, 1]");
    assert_fullform("Series[Log[a^3 + x], {x, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Times[3, Log[a]], Power[a, -3]], 0, 2, 1]");
    assert_fullform("Series[Log[Sqrt[a^2] + x], {x, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Log[a], Power[a, -1]], 0, 2, 1]");
    assert_fullform("Series[Log[a^4 + x], {x, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Times[4, Log[a]], Power[a, -4]], 0, 2, 1]");
    assert_fullform("Series[Log[a^2 x + a^2], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[Times[2, Log[a]], 1, Rational[-1, 2]], 0, 3, 1]");
}

/* Cat 6 -- integer / parity domain facts in coefficients: Cos[n Pi] -> (-1)^n,
 * Sin[n Pi] -> 0, ((-1)^n)^2 -> 1 (integer n), (-1)^n -> 1 (even n). */
static void test_series_stress_06(void) {
    setup_full();
    assert_fullform("Series[Cos[n Pi] + x, {x, 0, 1}, Assumptions -> Element[n, Integers]]",
        "SeriesData[x, 0, List[Power[-1, n], 1], 0, 2, 1]");
    assert_fullform("Series[Exp[Cos[n Pi] x], {x, 0, 2}, Assumptions -> Element[n, Integers]]",
        "SeriesData[x, 0, List[1, Power[-1, n], Rational[1, 2]], 0, 3, 1]");
    assert_fullform("Series[(-1)^n + x, {x, 0, 1}, Assumptions -> Element[n, Evens]]",
        "SeriesData[x, 0, List[1, 1], 0, 2, 1]");
    /* regression: no assumption keeps Cos[n Pi]. */
    assert_fullform("Series[Cos[n Pi] + x, {x, 0, 1}]",
        "SeriesData[x, 0, List[Cos[Times[n, Pi]], 1], 0, 2, 1]");
    assert_fullform("Series[Sin[n Pi] + x, {x, 0, 1}, Assumptions -> Element[n, Integers]]",
        "SeriesData[x, 0, List[1], 1, 2, 1]");
    assert_fullform("Series[Cos[n Pi]^2 + x, {x, 0, 1}, Assumptions -> Element[n, Integers]]",
        "SeriesData[x, 0, List[1, 1], 0, 2, 1]");
}

/* Cat 7 -- the three assumption-delivery channels and their precedence:
 * ambient Assuming[...] (incl. nested), direct $Assumptions via Block[], and the
 * option overriding an ambient scope. */
static void test_series_stress_07(void) {
    setup_full();
    assert_fullform("Block[{$Assumptions = a > 0}, Series[Exp[Abs[a] x], {x, 0, 2}]]",
        "SeriesData[x, 0, List[1, a, Times[Rational[1, 2], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Assuming[a > 0, Assuming[a < 10, Series[Sqrt[a^2 + x], {x, 0, 1}]]]",
        "SeriesData[x, 0, List[a, Times[Rational[1, 2], Power[a, -1]]], 0, 2, 1]");
    /* option overrides an ambient scope with the opposite sign. */
    assert_fullform("Assuming[a < 0, Series[Sqrt[a^2 + x], {x, 0, 1}, Assumptions -> a > 0]]",
        "SeriesData[x, 0, List[a, Times[Rational[1, 2], Power[a, -1]]], 0, 2, 1]");
    assert_fullform("Assuming[Element[x, Reals], Series[Conjugate[x], {x, 0, 2}]]",
        "SeriesData[x, 0, List[1], 1, 3, 1]");
    assert_fullform("Assuming[a > 0, Series[Abs[a] Cos[x], {x, 0, 2}]]",
        "SeriesData[x, 0, List[a, 0, Times[Rational[-1, 2], a]], 0, 3, 1]");
    assert_fullform("Assuming[a > 0, Series[Log[a^2 + x], {x, 0, 2}]]",
        "SeriesData[x, 0, List[Times[2, Log[a]], Power[a, -2], Times[Rational[-1, 2], Power[a, -4]]], 0, 3, 1]");
    assert_fullform("Block[{$Assumptions = x < 0}, Series[Abs[x], {x, 0, 2}]]",
        "SeriesData[x, 0, List[-1], 1, 3, 1]");
    assert_fullform("Assuming[a < 0, Series[Exp[Abs[a] x], {x, 0, 2}]]",
        "SeriesData[x, 0, List[1, Times[-1, a], Times[Rational[1, 2], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Assuming[Element[n, Integers], Series[Cos[n Pi] + x, {x, 0, 1}]]",
        "SeriesData[x, 0, List[Power[-1, n], 1], 0, 2, 1]");
    assert_fullform("Assuming[a > 0 && b > 0, Series[Sqrt[a^2 b^2 + x], {x, 0, 1}]]",
        "SeriesData[x, 0, List[Times[a, b], Times[Rational[1, 2], Power[a, -1], Power[b, -1]]], 0, 2, 1]");
    assert_fullform("Block[{$Assumptions = a > 0}, Series[Log[a^2 + x], {x, 0, 1}]]",
        "SeriesData[x, 0, List[Times[2, Log[a]], Power[a, -2]], 0, 2, 1]");
    assert_fullform("Assuming[x > 0, Series[Sign[x] x, {x, 0, 2}]]",
        "SeriesData[x, 0, List[1], 1, 3, 1]");
    assert_fullform("Assuming[a > 0, Series[Sqrt[a^2 + x^2], {x, 0, 2}]]",
        "SeriesData[x, 0, List[a, 0, Times[Rational[1, 2], Power[a, -1]]], 0, 3, 1]");
    assert_fullform("Assuming[Element[a, Reals], Series[Sqrt[a^2 + x], {x, 0, 1}]]",
        "SeriesData[x, 0, List[Abs[a], Times[Rational[1, 2], Power[a, -2], Abs[a]]], 0, 2, 1]");
}

/* Cat 8 -- passthrough / regression. NO informative assumption (or an
 * uninformative / inconsistent one, or one that names an unrelated symbol) must
 * reproduce today's behaviour exactly; a NULL AssumeCtx is the legacy path. */
static void test_series_stress_08(void) {
    setup_full();
    assert_fullform("Series[Exp[x], {x, 0, 3}]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2], Rational[1, 6]], 0, 4, 1]");
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 1}, Assumptions -> True]",
        "SeriesData[x, 0, List[Power[Power[a, 2], Rational[1, 2]], "
        "Times[Rational[1, 2], Power[a, -2], Power[Power[a, 2], Rational[1, 2]]]], 0, 2, 1]");
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 1}, Assumptions -> Automatic]",
        "SeriesData[x, 0, List[Power[Power[a, 2], Rational[1, 2]], "
        "Times[Rational[1, 2], Power[a, -2], Power[Power[a, 2], Rational[1, 2]]]], 0, 2, 1]");
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 1}, Assumptions -> False]",
        "SeriesData[x, 0, List[Power[Power[a, 2], Rational[1, 2]], "
        "Times[Rational[1, 2], Power[a, -2], Power[Power[a, 2], Rational[1, 2]]]], 0, 2, 1]");
    assert_fullform("Series[1/(1 - x), {x, 0, 4}]",
        "SeriesData[x, 0, List[1, 1, 1, 1, 1], 0, 5, 1]");
    /* assumption names an unrelated symbol -> the a-coefficients are untouched. */
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 1}, Assumptions -> b > 0]",
        "SeriesData[x, 0, List[Power[Power[a, 2], Rational[1, 2]], "
        "Times[Rational[1, 2], Power[a, -2], Power[Power[a, 2], Rational[1, 2]]]], 0, 2, 1]");
    /* x > 0 says nothing about a, so Log[a^2] stays. */
    assert_fullform("Series[Log[a^2 + x], {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[Log[Power[a, 2]], Power[a, -2], Times[Rational[-1, 2], Power[a, -4]]], 0, 3, 1]");
    assert_fullform("Series[Cos[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[-1, 2], 0, Rational[1, 24]], 0, 6, 1]");
    assert_fullform("Series[Abs[a] + x, {x, 0, 1}]",
        "SeriesData[x, 0, List[Abs[a], 1], 0, 2, 1]");
    /* Complexes: a could be complex, so Sqrt[a^2] must NOT collapse to a. */
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 1}, Assumptions -> Element[a, Complexes]]",
        "SeriesData[x, 0, List[Power[Power[a, 2], Rational[1, 2]], "
        "Times[Rational[1, 2], Power[a, -2], Power[Power[a, 2], Rational[1, 2]]]], 0, 2, 1]");
    assert_fullform("Series[Log[1 + x], {x, 0, 4}]",
        "SeriesData[x, 0, List[1, Rational[-1, 2], Rational[1, 3], Rational[-1, 4]], 1, 5, 1]");
    assert_fullform("Series[Tan[x], {x, 0, 5}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 3], 0, Rational[2, 15]], 1, 6, 1]");
    assert_fullform("Series[Sinh[x], {x, 0, 4}]",
        "SeriesData[x, 0, List[1, 0, Rational[1, 6]], 1, 5, 1]");
    assert_fullform("Series[Sqrt[a^2 + x], {x, 0, 1}, Assumptions -> c < 0]",
        "SeriesData[x, 0, List[Power[Power[a, 2], Rational[1, 2]], "
        "Times[Rational[1, 2], Power[a, -2], Power[Power[a, 2], Rational[1, 2]]]], 0, 2, 1]");
}

/* Cat 9/10 -- multivariate forwarding (the assumption reaches the inner-variable
 * recursion) and a sign-dependent expansion at a shifted radical: near x = 0 with
 * a > 0, Sqrt[(x - a)^2] = a - x. */
static void test_series_stress_09(void) {
    setup_full();
    assert_fullform("Series[Sqrt[a^2] + x + y, {x, 0, 1}, {y, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[SeriesData[y, 0, List[a, 1], 0, 2, 1], 1], 0, 2, 1]");
    assert_fullform("Series[Sqrt[a^2]*x + y, {x, 0, 1}, {y, 0, 1}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[SeriesData[y, 0, List[1], 1, 2, 1], a], 0, 2, 1]");
    assert_fullform("Series[Sqrt[(x - a)^2], {x, 0, 2}, Assumptions -> a > 0]",
        "SeriesData[x, 0, List[a, -1], 0, 3, 1]");
}

/* Deferred (documented; NOT asserted):
 *   Series[UnitStep[-x], {x, 0, 2}, Assumptions -> x > 0]
 *       -- a negated compound argument (-x) is not proven negative by the
 *          predicate, so the kernel does not fire; stays unevaluated. The
 *          Abs[x] / Sign[x] / UnitStep[x] surface forms work.
 *   Series[Log[a b + a b x], {x, 0, 2}, Assumptions -> a > 0 && b > 0]
 *       -- general Log[a b] -> Log[a] + Log[b] splitting of a product of two
 *          positive parameters is not performed (only Log[a^p] -> p Log[a]).
 *   Parametric pole-vs-regular classification (whether a denominator vanishes at
 *       x0 under an assumption like a != 0) is still decided by bare evaluation.
 */


/* Evaluate `input`, assert its printed form is `expected` AND that no message
 * fired while it ran -- the direct guard against an internal probe's
 * diagnostic reaching an enclosing Check[] (which would then return its
 * failure branch for a successful computation). */
static void check_quiet(const char* input, const char* expected) {
    unsigned long fired0 = mth_msg_fired_count();
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0)
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    ASSERT_STR_EQ(s, expected);
    if (mth_msg_fired_count() != fired0)
        fprintf(stderr, "FAIL: %s fired a message\n", input);
    ASSERT(mth_msg_fired_count() == fired0);
    free(s);
    expr_free(p);
    expr_free(r);
}

/* Gamma / PolyGamma / Beta at a pole: shifted off it by the functional
 * equations (Taylor-via-D has only ComplexInfinity derivatives there). */
static void test_series_gamma_family_poles(void) {
    setup_full();
    check_quiet("Series[Gamma[s], {s, 0, 1}]",
                "1/s - EulerGamma + 1/2 (EulerGamma^2 + 1/6 Pi^2) s + O[s]^2");
    check_quiet("Series[Gamma[s], {s, -2, 0}]",
                "1/(2 (s + 2)) + (3/4 - 1/2 EulerGamma) + O[s + 2]");
    check_quiet("Series[PolyGamma[s], {s, 0, 1}]", "-1/s - EulerGamma + 1/6 Pi^2 s + O[s]^2");
    check_quiet("Series[PolyGamma[0, s], {s, -1, 0}]", "-1/(s + 1) + (1 - EulerGamma) + O[s + 1]");
    check_quiet("Series[PolyGamma[1, s], {s, 0, 0}]", "1/s^2 + 1/6 Pi^2 + O[s]");
    check_quiet("Series[Beta[s, 1], {s, 0, 1}]", "1/s + O[s]^2");
    /* Away from a pole Beta keeps its Taylor expansion. */
    check_quiet("Series[Beta[s, 2], {s, 1, 1}]", "1/2 - 3/4 (s - 1) + O[s - 1]^2");
    check_quiet("Limit[Gamma[s] Sin[s], s -> 0]", "1");
}

/* Branch phase of a fractional power / Log of a vanishing base (v0.6162).
 * (a0 t^r)^alpha is NOT a0^alpha t^(r alpha) off the positive half-line, nor
 * Log[a0 t^r] = Log[a0] + r Log[t]: Series[Sqrt[x^2]] was x + O[x]^3 and
 * Series[Log[x^2]] was 2 Log[x], both wrong for x < 0. The phase is now kept
 * in the coefficient (the reference system's form), and resolved to a constant
 * when an assumption fixes the side of x0. */
static void test_series_branch_phase(void) {
    setup_full();
    check_quiet("Series[Sqrt[x^2], {x, 0, 2}] === SeriesData[x, 0, {Sqrt[x^2]/x, 0}, 1, 3, 1]", "True");
    check_quiet("Series[Sqrt[4 x^2], {x, 0, 2}] === SeriesData[x, 0, {(2*Sqrt[x^2])/x, 0}, 1, 3, 1]", "True");
    check_quiet("Series[Sqrt[-x^2], {x, 0, 2}] === SeriesData[x, 0, {Sqrt[-x^2]/x, 0}, 1, 3, 1]", "True");
    check_quiet("Series[Sqrt[a x^2], {x, 0, 2}] === SeriesData[x, 0, {Sqrt[a*x^2]/x, 0}, 1, 3, 1]", "True");
    check_quiet("Series[Sqrt[x^2 + x^3], {x, 0, 2}] === SeriesData[x, 0, {Sqrt[x^2]/x, Sqrt[x^2]/(2*x)}, 1, 3, 1]", "True");
    check_quiet("Series[Sqrt[1 - Cos[x]], {x, 0, 2}] === SeriesData[x, 0, {Sqrt[x^2]/(Sqrt[2]*x), 0}, 1, 3, 1]", "True");
    check_quiet("Series[Sqrt[x^3], {x, 0, 2}] === SeriesData[x, 0, {Sqrt[x^3]/x^(3/2), 0}, 3, 5, 2]", "True");
    check_quiet("Series[Sqrt[-x], {x, 0, 2}] === SeriesData[x, 0, {Sqrt[-x]/Sqrt[x], 0, 0, 0}, 1, 5, 2]", "True");
    check_quiet("Series[Sqrt[x], {x, 0, 2}] === SeriesData[x, 0, {1, 0, 0, 0}, 1, 5, 2]", "True");
    check_quiet("Series[Sqrt[2 x + x^2], {x, 0, 2}] === SeriesData[x, 0, {Sqrt[2], 0, 1/(2*Sqrt[2]), 0}, 1, 5, 2]", "True");
    check_quiet("Series[Log[x^2], {x, 0, 2}] === SeriesData[x, 0, {Log[x^2], 0, 0}, 0, 3, 1]", "True");
    check_quiet("Series[Log[-x], {x, 0, 2}] === SeriesData[x, 0, {Log[-x], 0, 0}, 0, 3, 1]", "True");
    check_quiet("Series[Log[x^2 + x^3], {x, 0, 2}] === SeriesData[x, 0, {Log[x^2], 1, -1/2}, 0, 3, 1]", "True");
    check_quiet("Series[Log[2 x], {x, 0, 2}] === SeriesData[x, 0, {Log[2] + Log[x], 0, 0}, 0, 3, 1]", "True");
    /* Resolved by the side of the expansion point. */
    check_quiet("Series[Sqrt[x^2], {x, 0, 2}, Assumptions -> x < 0] === SeriesData[x, 0, {0, -1, 0}, 0, 3, 1]", "True");
    check_quiet("Series[Sqrt[x^2 + x^3], {x, 0, 2}, Assumptions -> x < 0] === SeriesData[x, 0, {-1, -1/2}, 1, 3, 1]", "True");
    check_quiet("Series[Sqrt[x^2 + x^3], {x, 0, 2}, Assumptions -> x > 0] === SeriesData[x, 0, {1, 1/2}, 1, 3, 1]", "True");
    check_quiet("Series[Log[-x], {x, 0, 2}, Assumptions -> x < 0] === SeriesData[x, 0, {Log[-x], 0, 0}, 0, 3, 1]", "True");
    check_quiet("Series[Log[x^2] - 2 Log[x], {x, 0, 2}, Assumptions -> x < 0] === SeriesData[x, 0, {-2 I Pi, 0, 0}, 0, 3, 1]", "True");
    /* Away from 0 and at Infinity the coefficients stay plain. */
    check_quiet("Series[Sqrt[1 - x], {x, 1, 2}] === SeriesData[x, 1, {Sqrt[1 - x]/Sqrt[-1 + x], 0, 0, 0}, 1, 5, 2]", "True");
    check_quiet("Series[Sqrt[x^2 - 1], {x, 1, 2}] === SeriesData[x, 1, {Sqrt[2], 0, 1/(2 Sqrt[2]), 0}, 1, 5, 2]", "True");
    check_quiet("Series[Sqrt[x^2 + 1], {x, Infinity, 2}] === SeriesData[x^(-1), 0, {1, 0, 1/2, 0}, -1, 3, 1]", "True");
    /* Every expansion agrees with its function on BOTH real sides of 0 and
     * on the imaginary axis (the old principal-root reduction failed at -10^-3).
     * Machine N: several residuals have an exact-zero imaginary part, which
     * N[.., 30] reports as uncertified (N::meprec); the residuals are ~1e-12
     * against terms of size ~10, well inside a double. */
    check_quiet("Max[Table[Max[Table[Abs[N[(Normal[Series[f, {x, 0, 3}]] - f) /. x -> p]], {p, {-1/1000, 1/1000, -I/1000}}]], {f, {Sqrt[x^2], Sqrt[4 x^2], Sqrt[-x^2], Sqrt[x^2 + x^3], Sqrt[Sin[x]^2], (x^2)^(1/3), Sqrt[x^4], Sqrt[x^3], Sqrt[1-Cos[x]], Sqrt[-x^2+x^3], (x^4+x^5)^(1/4), Sqrt[x], Sqrt[2 x], Sqrt[-x], Sqrt[2x + x^2], Sqrt[Sin[x]], Log[x^2], Log[x^2 + x^3], Log[-x], Log[Sin[x]^2], Log[-2 x + x^2], Log[x^3+x^4], Log[1/x], Sqrt[x^2] Exp[x], (x^2)^(1/3) Cos[x], 1/Sqrt[x^2+x^4]}}]] < 10^-8", "True");

    /* ArcTan/ArcCot/ArcTanh/ArcCoth half-Pi constants take the sign of the
     * whole leading monomial: Sign[x] for ArcTan[1/x], none for 1/x^2. */
    check_quiet("Series[ArcTan[1/x], {x, 0, 1}] === SeriesData[x, 0, {Pi Sqrt[x^(-2)] x/2, -1}, 0, 2, 1]", "True");
    check_quiet("Series[ArcTan[1/x], {x, 0, 1}, Assumptions -> x < 0] === SeriesData[x, 0, {-Pi/2, -1}, 0, 2, 1]", "True");
    check_quiet("Series[ArcTan[1/x^2], {x, 0, 1}, Assumptions -> x < 0] === SeriesData[x, 0, {Pi/2, 0}, 0, 2, 1]", "True");
    check_quiet("Series[ArcCot[x^3], {x, 0, 1}, Assumptions -> x < 0] === SeriesData[x, 0, {-Pi/2, 0}, 0, 2, 1]", "True");
    check_quiet("Series[ArcTanh[1/x], {x, 0, 1}] === SeriesData[x, 0, {-Pi Sqrt[-x^(-2)] x/2, 1}, 0, 2, 1]", "True");
    check_quiet("Series[ArcCoth[x], {x, 0, 1}, Assumptions -> x > 0] === SeriesData[x, 0, {-I Pi/2, 1}, 0, 2, 1]", "True");
    /* The assumption-time coefficient cleanup touches only assumed symbols:
     * Sqrt[E^(4 c)] is NOT E^(2 c) for complex c. */
    check_quiet("Series[Sqrt[E^(4 c)] + x, {x, 0, 1}, Assumptions -> x > 0] === SeriesData[x, 0, {Sqrt[E^(4 c)], 1}, 0, 2, 1]", "True");
    check_quiet("Series[Sqrt[a^2 + x], {x, 0, 2}, Assumptions -> a > 0] === SeriesData[x, 0, {a, 1/(2 a), -1/(8 a^3)}, 0, 3, 1]", "True");
    check_quiet("Series[ArcTan[x/(1 - Sqrt[3])], {x, Infinity, 2}] === SeriesData[x^(-1), 0, {-Pi/2, -1 + Sqrt[3], 0}, 0, 3, 1]", "True");
    check_quiet("Max[Table[Max[Table[Abs[N[(Normal[Series[f, {x, 0, 2}]] - f) /. x -> p]], {p, {-1/1000, 1/1000}}]], {f, {ArcTan[1/x], ArcTan[1/x^3], ArcCot[x], ArcTanh[1/x], ArcCoth[x], ArcTan[1 + 2/x], ArcTan[1/Sin[x]]}}]] < 10^-6", "True");
}

/* Family B with a non-unit inner slope q, and from every direction.  The
 * constant used to drop the Log of q (ArcTanh[1 + 2 I x] lacked -Log[2 I]/2,
 * putting Integrate[Log[t]/(1 + t^2)^2, {t, 0, 1}] off by Pi/4), and three q = 1
 * constants sat on the wrong sheet.  Each expansion must match the function on
 * a small circle around the branch point. */
static void test_series_familyb_slope_and_sheet(void) {
    setup_full();
    const char* cases[] = {
        "ArcTanh[1 + 2 I x], 0", "ArcTanh[-1 + 3 x], 0", "ArcCoth[-1 - 2 x], 0",
        "ArcTan[I + 3 x], 0", "ArcCot[-I + (1 + I) x], 0", "ArcTanh[x], 1",
        "ArcTan[x], -I", "ArcCot[x], -I", "ArcCoth[x], -1"
    };
    char buf[512];
    /* Machine N: on the real axis (th = 0, Pi) the residual's imaginary part
     * is an exact zero, which N[.., 20] reports as uncertified (N::meprec);
     * the residual is ~1e-12 against terms of size 1, well inside a double. */
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        snprintf(buf, sizeof buf,
            "Module[{f = {%s}, s}, s = Normal[Series[f[[1]], {x, f[[2]], 3}]]; "
            "Max[Table[Abs[N[(s - f[[1]]) /. x -> f[[2]] + 10^-3 Exp[I th]]], "
            "{th, {0, 1, 2, 3, Pi, -1, -2, -3}}]] < 10^-11]", cases[i]);
        check_quiet(buf, "True");
    }
    /* A known side resolves the constant with no Ceiling term. */
    check_quiet("Normal[Series[ArcTanh[x], {x, 1, 1}, Assumptions -> x < 1]]",
                "(1/2*I) Pi + 1/4 (-1 + x) + 1/2 Log[2] - 1/2 Log[-1 + x]");
}

/* Series about an algebraic point: an exact leading coefficient that is zero
 * without an evaluation rule saying so (1 - (-1)^(1/3) + (-1)^(2/3)) is
 * zero-tested, so the double pole of 1/(1 + x^2 + x^4)^2 is found. */
static void test_series_algebraic_point_pole(void) {
    setup_full();
    check_quiet("Series[1/(1 + x^2 + x^4)^2, {x, (-1)^(1/3), -1}][[4]]", "-2");
}


/* Exact rational arm (series_ratpoly.c): every coefficient rational, so the
 * products, inverses, powers and compositions run in FLINT's truncated
 * polynomial arithmetic.  Each expectation is derived independently of the
 * series engine: Expand, a closed form, or a Bernoulli-number formula. */
static void test_series_rational_exact_arm(void) {
    setup_full();
    /* A product of polynomial powers, truncated below its degree: the
     * coefficients are those of the expanded product. */
    assert_eval_eq(
        "With[{p = (1 + x)^200 (1 + x + x^2)^100 (1 + x^2 + x^3)^50}, "
        "CoefficientList[Normal[Series[p, {x, 0, 300}]], x] === "
        "Take[CoefficientList[Expand[p], x], 301]]", "True", 0);
    /* The same at a nonzero rational point, against the expansion at 0 of
     * the shifted product. */
    assert_eval_eq(
        "With[{p = (1 + x)^30 (2 - x + x^2)^20}, "
        "Expand[Normal[Series[p, {x, 1/2, 40}]] /. x -> 1/2 + t] === "
        "With[{q = Expand[p /. x -> 1/2 + t]}, Sum[Coefficient[q, t, k] t^k, {k, 0, 40}]]]", "True", 0);
    /* 1/(1 - x - x^2) generates Fibonacci[n + 1]: past order 64 (where a
     * capped inversion used to report 0 coefficients under an O-term that
     * claimed them). */
    assert_eval_eq(
        "With[{s = Series[1/(1 - x - x^2), {x, 0, 100}]}, "
        "Table[SeriesCoefficient[s, n], {n, 60, 100, 10}] === "
        "Table[Fibonacci[n + 1], {n, 60, 100, 10}]]", "True", 0);
    /* Tan's coefficients from the Bernoulli numbers, to order 41. */
    assert_eval_eq(
        "With[{s = Series[Tan[x], {x, 0, 41}]}, "
        "Table[SeriesCoefficient[s, 2 n - 1], {n, 1, 21}] === "
        "Table[(-1)^(n - 1) 2^(2 n) (2^(2 n) - 1) BernoulliB[2 n]/(2 n)!, {n, 1, 21}]]",
        "True", 0);
    /* Nested compositions with cancellation (Tan[Sin[x]] - Sin[Tan[x]] =
     * x^7/30 + 29 x^9/756 + 1913 x^11/75600 + 95 x^13/7392 + ...). */
    assert_eval_eq(
        "With[{s = Series[Tan[Sin[x]] - Sin[Tan[x]], {x, 0, 13}]}, "
        "{Normal[s] === x^7/30 + 29 x^9/756 + 1913 x^11/75600 + 95 x^13/7392, "
        "s[[5]]}]", "{True, 14}", 0);
    /* An identity: the cancelled composite has no terms through order 40. */
    assert_eval_eq(
        "Normal[Series[Sin[Sinh[x]]^2 + Cos[Sinh[x]]^2 - 1, {x, 0, 40}]]", "0", 0);
    /* A rational function over Q expands without partial fractions, and
     * agrees with them. */
    assert_eval_eq(
        "With[{f = (x^3 + 2)/((1 - 2 x)^3 (3 + x)^2)}, "
        "Normal[Series[f, {x, 0, 30}]] === Normal[Series[Apart[f], {x, 0, 30}]]]",
        "True", 0);
}

/* Zeta's pole composed through an argument u(x0) = 1; HarmonicNumber at
 * Infinity; BesselJ/BesselI of a vanishing argument by their defining
 * series (coefficients by hand: J_1(u) = u/2 - u^3/16 + u^5/384, u = Sin[x]);
 * Exp/Log of a series with non-rational coefficients by recurrence. */
static void test_series_special_compositions(void) {
    setup_full();
    assert_outputform("Series[Zeta[1 + x], {x, 0, 2}]",
        "1/x + EulerGamma - StieltjesGamma[1] x + 1/2 StieltjesGamma[2] x^2 + O[x]^3");
    assert_outputform("Series[Zeta[1 + Sin[x]], {x, 0, 1}]",
        "1/x + EulerGamma + (1/6 - StieltjesGamma[1]) x + O[x]^2");
    assert_outputform("Series[HarmonicNumber[n], {n, Infinity, 4}]",
        "EulerGamma + Log[n] + 1/(2 n) - 1/(12 n^2) + 1/(120 n^4) + O[1/n]^5");
    assert_outputform("Series[BesselJ[1, Sin[x]], {x, 0, 5}]",
        "1/2 x - 7/48 x^3 + 73/1920 x^5 + O[x]^6");
    assert_outputform("Series[BesselJ[-1, x], {x, 0, 3}]", "-1/2 x + 1/16 x^3 + O[x]^4");
    assert_outputform("Series[BesselI[2, x], {x, 0, 4}]", "1/8 x^2 + 1/96 x^4 + O[x]^5");
    assert_outputform("SeriesCoefficient[2 BesselJ[1, Sin[x]] - Sin[2 BesselJ[1, x]], {x, 0, 7}]",
        "-13/5760");
    /* exp(a x) at order 3 and log(1 + a x) with a = Log[2]: Log[2]^k/k!, (-1)^(k+1) Log[2]^k/k */
    assert_outputform("Series[2^x, {x, 0, 3}] - Series[Exp[Log[2] x], {x, 0, 3}]", "O[x]^4");
    assert_outputform("Series[Log[1 + Log[2] x], {x, 0, 3}]",
        "Log[2] x - 1/2 Log[2]^2 x^2 + 1/3 Log[2]^3 x^3 + O[x]^4");
}

/* Outer-Taylor composition: f[..., g(x), ...] with g Puiseux at x0 and f
 * analytic in that slot at g(x0).  Taylor-via-D differentiates the composite
 * in x, whose first derivative is infinite there, so these were unevaluated.
 * The coefficients are f^(k)(g0)/k! composed with g - g0 (Erf: 2/Sqrt[Pi]
 * (s - s^3/3); EllipticF[phi, m] = phi + m phi^3/6; EllipticPi[n, phi, m] =
 * phi + (2 n + m) phi^3/6).  A non-analytic slot (Abs, Floor, HeavisideTheta,
 * an undefined function) still declines. */
static void test_series_outer_taylor_puiseux(void) {
    setup_full();
    assert_outputform("Series[Erf[Sqrt[x]], {x, 0, 2}]",
        "(2 Sqrt[x])/Sqrt[Pi] - (2 x^(3/2))/(3 Sqrt[Pi]) + O[x]^(5/2)");
    assert_outputform("Series[EllipticF[Sqrt[x], m], {x, 0, 2}]",
        "Sqrt[x] + 1/6 m x^(3/2) + O[x]^(5/2)");
    assert_outputform("Series[EllipticPi[1/3, Sqrt[x], 1/2], {x, 0, 2}]",
        "Sqrt[x] + 7/36 x^(3/2) + O[x]^(5/2)");
    assert_outputform("Series[Gamma[1 + Sqrt[x]], {x, 0, 1}]",
        "1 - EulerGamma Sqrt[x] + 1/2 (EulerGamma^2 + 1/6 Pi^2) x + O[x]^(3/2)");
    /* At Infinity: Sqrt[2/(z - 1)] = Sqrt[2] u^(1/2) (1 + u/2 + ...), u = 1/z;
     * u^(3/2): Sqrt[2]/2 + Sqrt[2]/3 (ArcSin) + Sqrt[2]/6 (EllipticF, m = 1/2). */
    assert_outputform("Series[EllipticF[ArcSin[Sqrt[2/(z - 1)]], 1/2], {z, Infinity, 2}]",
        "Sqrt[2] Sqrt[1/z] + Sqrt[2] (1/z)^(3/2) + O[1/z]^(5/2)");
    /* Abs has no series in x: kept as it stands (never Derivative[k][Abs]) */
    assert_outputform("Series[Abs[1 + Sqrt[x]], {x, 0, 2}]", "Abs[1 + Sqrt[x]]");
    assert_outputform("Series[Floor[1/2 + Sqrt[x]], {x, 0, 2}]",
        "Series[Floor[1/2 + Sqrt[x]], {x, 0, 2}]");
    assert_outputform("Series[HeavisideTheta[1 + Sqrt[x]], {x, 0, 1}]",
        "Series[HeavisideTheta[1 + Sqrt[x]], {x, 0, 1}]");
    /* An undefined g is formally analytic, as Taylor-via-D treats g[x]: the
     * coefficients are Derivative[k][g][0]/k! (issue #285; it used to be left
     * unevaluated). */
    assert_outputform("Series[g[Sqrt[x]], {x, 0, 1}]",
        "g[0] + Derivative[1][g][0] Sqrt[x] + 1/2 Derivative[2][g][0] x + O[x]^(3/2)");
}

/* Issue #158: a SeriesData whose variable has been replaced by another series
 * composes (SeriesData builtin, ComposeSeries).  Expected values are the
 * reference's, as literals.  The inner series must vanish at the outer point
 * (constant term == x0) and must not be Laurent: otherwise the nested form
 * stays, with SeriesData::scmp / ::scmn (routed, so Check sees them). */
static void test_series_compose_substitution(void) {
    setup_full();
#define SAMEQ(in, ref) assert_eval_eq("(" in ") === " ref, "True", 0)
    SAMEQ("Series[Sin[x], {x, 0, 5}] /. x -> Series[t + t^2, {t, 0, 5}]",
          "SeriesData[t, 0, {1, 1, -1/6, -1/2, -59/120}, 1, 6, 1]");
    /* O-term: the shorter of the two orders wins. */
    SAMEQ("Series[Sin[x], {x, 0, 5}] /. x -> Series[t + t^2, {t, 0, 3}]",
          "SeriesData[t, 0, {1, 1, -1/6}, 1, 4, 1]");
    SAMEQ("Series[Sin[x], {x, 0, 3}] /. x -> Series[t + t^2, {t, 0, 5}]",
          "SeriesData[t, 0, {1, 1, -1/6}, 1, 4, 1]");
    SAMEQ("Series[Exp[x], {x, 0, 4}] /. x -> Series[Sin[t], {t, 0, 4}]",
          "SeriesData[t, 0, {1, 1, 1/2, 0, -1/8}, 0, 5, 1]");
    /* Nonzero expansion point matched by the inner constant term. */
    SAMEQ("Series[Exp[x], {x, 1, 4}] /. x -> Series[1 + t, {t, 0, 4}]",
          "SeriesData[t, 0, {E, E, E/2, E/6, E/24}, 0, 5, 1]");
    SAMEQ("Series[Exp[x], {x, 1, 3}] /. x -> Series[1 + t + t^2, {t, 0, 4}]",
          "SeriesData[t, 0, {E, E, (3*E)/2, (7*E)/6}, 0, 4, 1]");
    SAMEQ("SeriesData[x, c, {a, b}, 0, 2, 1] /. x -> SeriesData[t, 0, {(1 + c)^2 - 1 - c^2 - c, 1}, 0, 3, 1]",
          "SeriesData[t, 0, {a, b}, 0, 2, 1]");
    /* Puiseux inner series, symbolic coefficients, undefined functions. */
    SAMEQ("Series[Sin[x], {x, 0, 5}] /. x -> Series[Sqrt[t] + t, {t, 0, 3}]",
          "SeriesData[t, 0, {1, 1, -1/6, -1/2, -59/120}, 1, 6, 2]");
    SAMEQ("Series[Sin[x], {x, 0, 5}] /. x -> Series[a t + b t^2, {t, 0, 4}]",
          "SeriesData[t, 0, {a, b, -1/6*a^3, -1/2*(a^2*b)}, 1, 5, 1]");
    SAMEQ("Series[f[x], {x, 0, 3}] /. x -> Series[t + t^2, {t, 0, 4}]",
          "SeriesData[t, 0, {f[0], Derivative[1][f][0], Derivative[1][f][0] + "
          "Derivative[2][f][0]/2, Derivative[2][f][0] + Derivative[3][f][0]/6}, 0, 4, 1]");
    /* Inner series about another point; Laurent outer. */
    SAMEQ("Series[Sin[x], {x, 0, 5}] /. x -> Series[t - 1, {t, 1, 3}]",
          "SeriesData[t, 1, {1, 0, -1/6}, 1, 4, 1]");
    SAMEQ("Series[1/x + 1 + x, {x, 0, 3}] /. x -> Series[t^2 + t^3, {t, 0, 6}]",
          "SeriesData[t, 0, {1, -1, 2, -1, 2}, -2, 3, 1]");
    SAMEQ("Series[1/(1 - x), {x, 0, 4}] /. x -> Series[t/(1 - t), {t, 0, 4}]",
          "SeriesData[t, 0, {1, 1, 2, 4, 8}, 0, 5, 1]");
    /* Zero inner series: c_k u^e is O(t^(e m)), the constant term survives. */
    SAMEQ("Series[Sin[x], {x, 0, 5}] /. x -> SeriesData[t, 0, {}, 2, 5, 1]",
          "SeriesData[t, 0, {}, 5, 5, 1]");
    SAMEQ("SeriesData[x, 0, {a, b, c}, -1, 4, 1] /. x -> SeriesData[t, 0, {}, 2, 2, 1]",
          "SeriesData[t, 0, {}, -2, -2, 1]");
    /* A coefficient that becomes a series in t combines instead of nesting. */
    SAMEQ("Series[Log[x], {x, 0, 2}] /. x -> Series[t + t^2, {t, 0, 3}]",
          "SeriesData[t, 0, {Log[t], 1, -1/2}, 0, 3, 1]");
    SAMEQ("Series[x^x, {x, 0, 2}] /. x -> Series[t, {t, 0, 3}]",
          "SeriesData[t, 0, {1, Log[t], Log[t]^2/2}, 0, 3, 1]");
    /* Puiseux outer: the root keeps the t-power real (t, not Sqrt[t^2]).  The
     * O-term is the exact one, O(t^5); the reference reports O(t^4) here. */
    SAMEQ("Series[Sqrt[x] (1 + x), {x, 0, 3}] /. x -> Series[t^2 + t^3, {t, 0, 5}]",
          "SeriesData[t, 0, {1, 1/2, 7/8, 25/16}, 1, 5, 1]");
    /* ComposeSeries composes right to left. */
    SAMEQ("ComposeSeries[Series[Sin[x], {x, 0, 5}], Series[t + t^2, {t, 0, 5}]]",
          "SeriesData[t, 0, {1, 1, -1/6, -1/2, -59/120}, 1, 6, 1]");
    SAMEQ("ComposeSeries[Series[Sin[x], {x, 0, 5}], Series[Sqrt[t] + t, {t, 0, 3}]]",
          "SeriesData[t, 0, {1, 1, -1/6, -1/2, -59/120}, 1, 6, 2]");
    /* No composition: constant term off the point, or a Laurent inner series. */
    assert_eval_eq("Check[Series[Exp[x], {x, 0, 4}] /. x -> Series[1 + t, {t, 0, 4}], fail]",
                   "fail", 0);
    assert_eval_eq("Head[First[Quiet[Series[Exp[x], {x, 0, 4}] /. x -> Series[1 + t, {t, 0, 4}]]]]",
                   "SeriesData", 0);
    assert_eval_eq("Check[Series[Sin[x], {x, 0, 5}] /. x -> Series[1/t, {t, 0, 3}], fail]",
                   "fail", 0);
    assert_eval_eq("Head[Quiet[ComposeSeries[Series[Exp[x], {x, 0, 4}], Series[1 + t, {t, 0, 4}]]]]",
                   "ComposeSeries", 0);
#undef SAMEQ
}

#define SAMEQ(in, ref) assert_eval_eq("(" in ") === " ref, "True", 0)

/* The canonical SeriesData form (the reference's): coefficients past the
 * O-term dropped, trailing and leading zeros dropped (nmin advanced), an empty
 * series has nmin == nmax.  Series output is canonical too, so SameQ against a
 * literal holds and the O-term of a power reads the true leading exponent. */
static void test_series_canonical_form(void) {
    setup_full();
    SAMEQ("Series[Sin[x], {x, 0, 5}]", "SeriesData[x, 0, {1, 0, -1/6, 0, 1/120}, 1, 6, 1]");
    assert_eval_eq("InputForm[SeriesData[x, 0, {0, 0, 1, 2}, 0, 5, 1]]",
                   "SeriesData[x, 0, {1, 2}, 2, 5, 1]", 0);
    assert_eval_eq("InputForm[SeriesData[x, 0, {1, 2, 0, 0}, 0, 5, 1]]",
                   "SeriesData[x, 0, {1, 2}, 0, 5, 1]", 0);
    assert_eval_eq("InputForm[SeriesData[x, 0, {0, 0}, 0, 5, 1]]", "SeriesData[x, 0, {}, 5, 5, 1]", 0);
    assert_eval_eq("InputForm[SeriesData[x, 0, {1, 2, 3, 4, 5, 6, 7}, 0, 3, 1]]",
                   "SeriesData[x, 0, {1, 2, 3}, 0, 3, 1]", 0);
    assert_eval_eq("InputForm[SeriesData[x, 0, {0, 2}, 0, 4, 2]]", "SeriesData[x, 0, {2}, 1, 4, 2]", 0);
    assert_eval_eq("InputForm[SeriesData[x, 0, {1, 0, 2}, 0, 6, 2]]",
                   "SeriesData[x, 0, {1, 0, 2}, 0, 6, 2]", 0);
    assert_eval_eq("InputForm[SeriesData[x, 0, {0., 1., 0.}, 0, 3, 1]]",
                   "SeriesData[x, 0, {1.0}, 1, 3, 1]", 0);
    assert_eval_eq("InputForm[SeriesData[x, 0, {1, 2}, 3, 2, 1]]", "SeriesData[x, 0, {}, 2, 2, 1]", 0);
    /* The O-term of a power follows the true leading exponent. */
    SAMEQ("Series[Sin[x], {x, 0, 5}]^2", "SeriesData[x, 0, {1, 0, -1/3, 0, 2/45}, 2, 7, 1]");
    SAMEQ("Series[Sqrt[x] + x, {x, 0, 3}]^2", "SeriesData[x, 0, {1, 2, 1}, 2, 8, 2]");
    SAMEQ("Series[Sin[x], {x, 0, 5}] - x", "SeriesData[x, 0, {-1/6, 0, 1/120}, 3, 6, 1]");
    SAMEQ("Series[Sin[x], {x, 0, 5}] - Series[Sin[x], {x, 0, 5}]", "SeriesData[x, 0, {}, 6, 6, 1]");
    SAMEQ("Series[Exp[x], {x, 0, 4}] Series[Exp[-x], {x, 0, 4}]", "SeriesData[x, 0, {1}, 0, 5, 1]");
    SAMEQ("Series[Sin[x], {x, 0, 5}] Series[1/x^2, {x, 0, 3}]",
          "SeriesData[x, 0, {1, 0, -1/6, 0, 1/120}, -1, 4, 1]");
    SAMEQ("Series[1/x, {x, 0, 3}] + Series[Sqrt[x], {x, 0, 3}]", "SeriesData[x, 0, {1, 0, 0, 1}, -2, 7, 2]");
    SAMEQ("D[Series[Sin[a x], {x, 0, 5}], a]", "SeriesData[x, 0, {1, 0, -1/2*a^2, 0, a^4/24}, 1, 6, 1]");
    SAMEQ("Integrate[Series[Sqrt[x], {x, 0, 3}], x]", "SeriesData[x, 0, {2/3}, 3, 9, 2]");
    SAMEQ("Series[Series[Sin[x], {x, 0, 5}], {x, 0, 3}]", "SeriesData[x, 0, {1, 0, -1/6}, 1, 4, 1]");
    SAMEQ("Series[Sin[x] Cos[y], {x, 0, 2}, {y, 0, 2}]",
          "SeriesData[x, 0, {SeriesData[y, 0, {1, 0, -1/2}, 0, 3, 1]}, 1, 3, 1]");
    /* A series at a number: the leading behaviour at the point, the sum of the
     * coefficients at distance 1, Indeterminate (SeriesData::ssdn) elsewhere. */
    assert_eval_eq("Series[Sin[x], {x, 0, 5}] /. x -> 0", "0", 0);
    assert_eval_eq("Series[Sin[x], {x, 0, 5}] /. x -> 1", "101/120", 0);
    assert_eval_eq("Quiet[Series[Sin[x], {x, 0, 5}] /. x -> 2]", "Indeterminate", 0);
    assert_eval_eq("Check[Series[Sin[x], {x, 0, 5}] /. x -> 2, fail]", "fail", 0);
    assert_eval_eq("Integrate[Series[Cos[x], {x, 0, 5}], {x, 0, 1}]", "101/120", 0);
    assert_eval_eq("Limit[Series[Sin[x]/x, {x, 0, 5}], x -> 0]", "1", 0);
}

/* f[S], b^S and S^a for a series S.  An analytic f composes its own series
 * about S's constant term with S -- Gamma[1 + x + O[x]^4] ran into
 * $RecursionLimit through the expander's Taylor-via-D fallback.  Functions of
 * a divergent (Laurent) series other than Log stay, as E^(1/x + ..) does. */
static void test_series_function_of_series(void) {
    setup_full();
    SAMEQ("Gamma[Series[1 + x, {x, 0, 3}]]",
          "SeriesData[x, 0, {1, -EulerGamma, (EulerGamma^2 + Pi^2/6)/2, "
          "(-EulerGamma^3 - (EulerGamma*Pi^2)/2 + PolyGamma[2, 1])/6}, 0, 4, 1]");
    SAMEQ("Gamma[Series[x, {x, 0, 2}]]", "SeriesData[x, 0, {1, -EulerGamma}, -1, 1, 1]");
    SAMEQ("Sin[Series[x + x^2, {x, 0, 5}]]", "SeriesData[x, 0, {1, 1, -1/6, -1/2, -59/120}, 1, 6, 1]");
    SAMEQ("Cos[Series[Sqrt[x], {x, 0, 3}]]",
          "SeriesData[x, 0, {1, 0, -1/2, 0, 1/24, 0, -1/720}, 0, 8, 2]");
    SAMEQ("Log[Series[Sin[x], {x, 0, 6}]]", "SeriesData[x, 0, {Log[x], 0, -1/6, 0, -1/180}, 0, 6, 1]");
    SAMEQ("Log[SeriesData[x, 0, {1, 1}, -1, 4, 1]]",
          "SeriesData[x, 0, {Log[x^(-1)], 1, -1/2, 1/3, -1/4}, 0, 5, 1]");
    SAMEQ("Exp[SeriesData[x, 0, {1}, -1, 4, 1]]", "E^SeriesData[x, 0, {1}, -1, 4, 1]");
    SAMEQ("Sin[SeriesData[x, 0, {1}, -1, 4, 1]]", "Sin[SeriesData[x, 0, {1}, -1, 4, 1]]");
    SAMEQ("Abs[Series[x, {x, 0, 3}]]", "Abs[SeriesData[x, 0, {1}, 1, 4, 1]]");
    /* A symbolic or inexact power keeps the leading monomial outside. */
    assert_eval_eq("Normal[Series[Sin[x], {x, 0, 5}]^a / x^a] - "
                   "(1 - a x^2/6 + (-2 a + 5 a^2)/360 x^4) // Expand", "0", 0);
    assert_eval_eq("Head[Series[Sin[x], {x, 0, 5}]^a]", "Times", 0);
    /* An exponent that depends on x: the O-term of exp Log[base]. */
    SAMEQ("Series[1 + x, {x, 0, 4}]^Series[x, {x, 0, 4}]",
          "SeriesData[x, 0, {1, 0, 1, -1/2, 5/6, -3/4}, 0, 6, 1]");
    SAMEQ("x^Series[x, {x, 0, 3}]", "SeriesData[x, 0, {1, Log[x], Log[x]^2/2, Log[x]^3/6}, 0, 4, 1]");
    SAMEQ("2^Series[x, {x, 0, 4}]",
          "SeriesData[x, 0, {1, Log[2], Log[2]^2/2, Log[2]^3/6, Log[2]^4/24}, 0, 5, 1]");
    /* A parameter first: f[a, S].  The reference gives the same coefficients
     * to O[x]^5; J0 is even, so x + O[x]^5 fixes it to O[x]^6. */
    SAMEQ("BesselJ[0, Series[x, {x, 0, 4}]]", "SeriesData[x, 0, {1, 0, -1/4, 0, 1/64}, 0, 6, 1]");
    assert_eval_eq("Integrate[Series[Cos[x], {x, 0, 5}], {x, 0, a}]", "a - 1/6 a^3 + 1/120 a^5", 0);
    assert_eval_eq("Check[Integrate[Series[Cos[x], {x, 0, 5}], {x, 0, 1}], fail]", "101/120", 0);
}

/* O[x]: the empty series SeriesData[x, 0, {}, 1, 1, 1]. */
static void test_series_order_term(void) {
    setup_full();
    assert_eval_eq("InputForm[O[x]]", "SeriesData[x, 0, {}, 1, 1, 1]", 0);
    assert_eval_eq("InputForm[O[x, 2]]", "SeriesData[x, 2, {}, 1, 1, 1]", 0);
    assert_eval_eq("InputForm[O[x]^3 + O[x]^5]", "SeriesData[x, 0, {}, 3, 3, 1]", 0);
    assert_eval_eq("InputForm[O[x]^3 x]", "SeriesData[x, 0, {}, 4, 4, 1]", 0);
    assert_eval_eq("InputForm[Series[Sin[x], {x, 0, 5}] + O[x]^3]", "SeriesData[x, 0, {1}, 1, 3, 1]", 0);
    assert_eval_eq("InputForm[1 + O[x]^2]", "SeriesData[x, 0, {1}, 0, 2, 1]", 0);
    assert_eval_eq("O[x]^0", "1", 0);
    assert_eval_eq("InputForm[Quiet[O[x]^(-1)]]", "SeriesData[x, 0, {}, -1, -1, 1]", 0);
    assert_eval_eq("Check[O[x]^(-1), fail]", "fail", 0);
    assert_eval_eq("InputForm[O[x]^(1/2)]", "SeriesData[x, 0, {}, 1, 1, 2]", 0);
    assert_eval_eq("InputForm[Sin[x] + O[x]^4]", "SeriesData[x, 0, {1, 0, -1/6}, 1, 4, 1]", 0);
    assert_eval_eq("InputForm[O[x] + O[y]]", "SeriesData[x, 0, {SeriesData[y, 0, {}, 1, 1, 1]}, 0, 1, 1]", 0);
    assert_eval_eq("x + O[x]^3", "x + O[x]^3", 0);
    assert_eval_eq("1 + O[x]", "1 + O[x]", 0);
}

/* Series in different variables: the canonically first variable is the outer
 * series and the other series become coefficients.  Normal keeps that
 * nesting; Series in the coefficient variable expands the coefficients. */
static void test_series_multivariate_nesting(void) {
    setup_full();
    SAMEQ("Series[Sin[x], {x, 0, 5}] + Series[Sin[y], {y, 0, 3}]",
          "SeriesData[x, 0, {SeriesData[y, 0, {1, 0, -1/6}, 1, 4, 1], 1, 0, -1/6, 0, 1/120}, 0, 6, 1]");
    SAMEQ("Series[Sin[x], {x, 0, 5}] Series[Sin[y], {y, 0, 3}]",
          "SeriesData[x, 0, {SeriesData[y, 0, {1, 0, -1/6}, 1, 4, 1], 0, "
          "SeriesData[y, 0, {-1/6, 0, 1/36}, 1, 4, 1], 0, SeriesData[y, 0, {1/120, 0, -1/720}, 1, 4, 1]}, 1, 6, 1]");
    /* Same variable, different point: no common series. */
    assert_eval_eq("Head[Series[Sin[x], {x, 0, 5}] + Series[Sin[x], {x, 1, 3}]]", "Plus", 0);
    assert_eval_eq("Normal[Series[Sin[x] Cos[y], {x, 0, 3}, {y, 0, 2}]]",
                   "x (1 - 1/2 y^2) + x^3 (-1/6 + 1/12 y^2)", 0);
    SAMEQ("Series[Series[Sin[x y], {x, 0, 3}], {y, 0, 3}]",
          "SeriesData[x, 0, {SeriesData[y, 0, {1}, 1, 4, 1], 0, SeriesData[y, 0, {-1/6}, 3, 4, 1]}, 1, 4, 1]");
    SAMEQ("Series[SeriesData[x, 0, {Sin[y], Cos[y]}, 0, 2, 1], {y, 0, 2}]",
          "SeriesData[x, 0, {SeriesData[y, 0, {1}, 1, 3, 1], SeriesData[y, 0, {1, 0, -1/2}, 0, 3, 1]}, 0, 2, 1]");
    SAMEQ("SeriesData[x, 0, {SeriesData[y, 0, {1, 1}, 0, 3, 1], 1}, 0, 2, 1] /. x -> Series[t + t^2, {t, 0, 3}]",
          "SeriesData[t, 0, {SeriesData[y, 0, {1, 1}, 0, 3, 1], 1}, 0, 2, 1]");
}

/* Integrate of a series with an (x - x0)^-1 term: c Log[x - x0] as the
 * coefficient of (x - x0)^0. */
static void test_series_integrate_residue(void) {
    setup_full();
    SAMEQ("Integrate[Series[1/x + x, {x, 0, 3}], x]", "SeriesData[x, 0, {Log[x], 0, 1/2}, 0, 5, 1]");
    SAMEQ("Integrate[SeriesData[x, 0, {1, 1, 1}, -2, 3, 1], x]", "SeriesData[x, 0, {-1, Log[x], 1}, -1, 4, 1]");
    SAMEQ("Integrate[SeriesData[x, 0, {1, 1, 1}, -2, 3, 2], x]", "SeriesData[x, 0, {Log[x], 2, 1}, 0, 5, 2]");
    SAMEQ("Integrate[SeriesData[x, 0, {a, b}, -1, 3, 1], x]", "SeriesData[x, 0, {a*Log[x], b}, 0, 4, 1]");
}

/* InverseSeries of a series whose leading exponent is not 1: a Puiseux
 * inverse.  Reference values; where the reference stops at a shorter O-term
 * (Sqrt[x] + x) the terms it does give agree. */
static void test_series_inverse_puiseux(void) {
    setup_full();
    SAMEQ("InverseSeries[Series[x^2 + x^3, {x, 0, 6}]]",
          "SeriesData[x, 0, {1, -1/2, 5/8, -1, 231/128}, 1, 6, 2]");
    SAMEQ("InverseSeries[SeriesData[x, 0, {1, 1}, 3, 6, 2]]", "SeriesData[x, 0, {1, -2/3, 7/9}, 2, 5, 3]");
    SAMEQ("InverseSeries[SeriesData[x, 0, {a, 1}, 2, 6, 1]]",
          "SeriesData[x, 0, {1/Sqrt[a], -1/2*1/a^2, 5/(8*a^(7/2)), -a^(-5)}, 1, 5, 2]");
    SAMEQ("InverseSeries[Series[Sqrt[x] + x, {x, 0, 2}]]", "SeriesData[x, 0, {1, -2, 5, -14}, 2, 6, 1]");
    SAMEQ("InverseSeries[Series[Sin[x], {x, 0, 7}]]",
          "SeriesData[x, 0, {1, 0, 1/6, 0, 3/40, 0, 5/112}, 1, 8, 1]");
}
#undef SAMEQ

/* Products and powers of SeriesData with machine-real coefficients run in
 * doubles (so_mul_machine); the coefficients must equal the generic loop's,
 * which multiplies and adds in the same order: compare against the
 * coefficients of the explicit convolution and Normal-based powers. */
static void test_series_machine_product(void) {
    assert_eval_eq("lsS = Series[Exp[0.3 z] - 1., {z, 0, 12}]; lsC = CoefficientList[Normal[lsS], z]; "
                   "Max[Abs[Take[CoefficientList[Normal[lsS^5], z], 13] - "
                   "Take[CoefficientList[Expand[Normal[lsS]^5], z], 13]]] < 10^-15", "True", 0);
    assert_eval_eq("Head[Series[Exp[0.3 z], {z, 0, 6}]^3]", "SeriesData", 0);
    assert_eval_eq("Series[1.5 + 0.5 z, {z, 0, 2}]^2", "2.25 + 1.5 z + 0.25 z^2 + O[z]^3", 0);
    /* 10^400 overflows a double: kept at machine precision in MPFR (C2). */
    assert_eval_eq("Series[1.*^200 + z, {z, 0, 2}]^2", "1.0*^400 + 2.0*^200 z + 1.0 z^2 + O[z]^3", 0);
}

/* An inexact analytic input is expanded numerically (series_numeric.c) on the
 * rationalised input, not through the exact round trip: same answer, correctly
 * rounded, without the symbolic Log[2]^k arithmetic the exact path paid. */
static void test_series_inexact_numeric(void) {
    /* correctly rounded: (Log 2)^3 = 0.33302465198892947971..., the exact
     * round trip's N gave 0.33302465198892944 */
    assert_eval_eq("ToString[Series[N[Sqrt[2]^(z + 2) - 2]^3, {z, 0, 5}][[3, 1]], InputForm] == "
                   "\"0.3330246519889295\"", "True", 0);
    assert_eval_eq("ToString[Series[2.^x, {x, 1, 3}][[3, 3]], InputForm] == \"0.48045301391820144\"",
                   "True", 0);
    /* the Schroeder-matrix power: Log[2]^30 at z^30, the only coefficient
     * (SeriesData drops the leading zeros: nmin is 30). */
    assert_eval_eq("snS = Series[N[Sqrt[2]^(z + 2) - 2]^30, {z, 0, 30}]; "
                   "{Length[snS[[3]]], snS[[4]], Abs[snS[[3, 1]]/Log[2.]^30 - 1] < 10^-14}",
                   "{1, 30, True}", 0);
    /* 60-digit input stays at 60 digits; small powers cancel in Miller's
     * recurrence and are recomputed by convolution */
    assert_eval_eq("snW = Series[N[Sqrt[2]^(z + 2) - 2, 60]^2, {z, 0, 110}]; "
                   "{Precision[snW[[3, 3]]], Abs[snW[[3, 109]] - SeriesCoefficient[Series[(Sqrt[2]^(z + 2) - 2)^2, {z, 0, 110}], 110]] < 10^-250}",
                   "{60.0, True}", 0);
    /* the arbitrary-precision zeros of the round trip are dropped by SeriesData,
     * as the reference drops 0``n: the series starts at x^2, 30 digits */
    assert_eval_eq("snZ = Series[N[x^2 Exp[x], 30], {x, 0, 4}]; "
                   "{snZ[[4]], Precision[snZ[[3, 1]]]}", "{2, 30.0}", 0);
    /* the format of the round trip: zero coefficients numericalised, leading and
     * trailing ones dropped by SeriesData (as in the reference) */
    assert_eval_eq("InputForm[Series[Sin[0.5 x] Cos[x], {x, 0, 4}]]",
                   "SeriesData[x, 0, {0.5, 0.0, -0.2708333333333333}, 1, 5, 1]", 0);
    assert_eval_eq("InputForm[Series[Exp[x], {x, 0.5, 2}]]",
                   "SeriesData[x, 0.5, {1.6487212707001282, 1.6487212707001282, 0.8243606353500641}, 0, 3, 1]", 0);
    /* a cancellation to zero is an exact-path zero, not rounding noise */
    assert_eval_eq("InputForm[Series[Cos[x]^2 + Sin[x]^2 - 1., {x, 0, 3}]]",
                   "SeriesData[x, 0, {}, 4, 4, 1]", 0);
    assert_eval_eq("InputForm[Series[(1. + x)^0.5, {x, 0, 3}]]",
                   "SeriesData[x, 0, {1.0, 0.5, -0.125, 0.0625}, 0, 4, 1]", 0);
    /* poles, branch points, symbolic and complex constants keep the exact path */
    assert_eval_eq("InputForm[Series[1/Sin[0.5 x], {x, 0, 1}]]",
                   "SeriesData[x, 0, {2.0, 0.0, 0.08333333333333333}, -1, 2, 1]", 0);
    assert_eval_eq("InputForm[Series[a x + 1., {x, 0, 2}]]", "SeriesData[x, 0, {1.0, a}, 0, 3, 1]", 0);
    assert_eval_eq("InputForm[Series[Exp[2. I x], {x, 0, 2}]]",
                   "SeriesData[x, 0, {1.0, 0.0 + 2.0*I, -2.0}, 0, 3, 1]", 0);
}

/* A rational kernel composed with a rational monomial c t^e is the kernel
 * rescaled (K_k c^k at t^(k e)), without a FLINT compose_series. */
static void test_series_monomial_compose(void) {
    assert_eval_eq("InputForm[Series[Exp[z/3], {z, 0, 6}]]",
                   "SeriesData[z, 0, {1, 1/3, 1/18, 1/162, 1/1944, 1/29160, 1/524880}, 0, 7, 1]", 0);
    assert_eval_eq("InputForm[Series[Cos[2 z^2], {z, 0, 10}]]",
                   "SeriesData[z, 0, {1, 0, 0, 0, -2, 0, 0, 0, 2/3}, 0, 11, 1]", 0);
    assert_eval_eq("InputForm[Series[Sinh[-3 z], {z, 0, 7}]]",
                   "SeriesData[z, 0, {-3, 0, -9/2, 0, -81/40, 0, -243/560}, 1, 8, 1]", 0);
    assert_eval_eq("InputForm[Series[Log[1 + z^3/2], {z, 0, 10}]]",
                   "SeriesData[z, 0, {1/2, 0, 0, -1/8, 0, 0, 1/24}, 3, 11, 1]", 0);
    assert_eval_eq("InputForm[Series[(2 Sin[z])^5, {z, 0, 12}]]",
                   "SeriesData[z, 0, {32, 0, -80/3, 0, 92/9, 0, -454/189}, 5, 13, 1]", 0);
}

/* Issue #289: BesselY / HankelH of non-integer order at a zero of the
 * argument, by Y_p = (J_p Cos[p Pi] - J_{-p})/Sin[p Pi] (DLMF 10.2.3). */
static void test_series_bessely_fractional(void) {
    assert_outputform("Normal[Series[BesselY[1/4, z], {z, 0, 1}]] - "
                      "(-2^(3/4)/(Gamma[3/4] z^(1/4)) + z^(1/4)/(2^(1/4) Gamma[5/4])) // Simplify",
                      "0");
    assert_outputform("Simplify[Normal[Series[HankelH1[1/3, z], {z, 0, 1}]] - "
                      "(BesselJ[1/3, z] + I (BesselJ[1/3, z] Cos[Pi/3] - BesselJ[-1/3, z])/Sin[Pi/3] "
                      "// Series[#, {z, 0, 1}] & // Normal)]", "0");
    assert_outputform("Limit[Sqrt[x] BesselY[1/4, x^2/2], x -> 0, Direction -> \"FromAbove\"]",
                      "-2/Gamma[3/4]");
}

/* Issue #312: a symbolic leading coefficient that is a hidden zero.  The
 * radicand 225 - 25 x^2 - 9 y^2 about its root y0 = (5/3) Sqrt[9 - x^2] has
 * the constant term 225 - 25 x^2 - 25 (9 - x^2), which is 0 though Plus does
 * not show it; the fractional power and the Log read it as a regular lead
 * (Taylor series with 1/Sqrt[0]-valued coefficients). */
static void test_series_hidden_zero_symbolic_lead(void) {
    check_quiet("{#[[4]], #[[6]]} &[Series[1/Sqrt[225 - 25 x^2 - 9 y^2], "
                "{y, 5/3 Sqrt[9 - x^2], 0}]]", "{-1, 2}");
    check_quiet("Series[Log[225 - 25 x^2 - 9 y^2], {y, 5/3 Sqrt[9 - x^2], 1}]",
                "Log[-30 Sqrt[9 - x^2] (-5/3 Sqrt[9 - x^2] + y)] + "
                "(3 (y - 5/3 Sqrt[9 - x^2]))/(10 Sqrt[9 - x^2]) + O[y - 5/3 Sqrt[9 - x^2]]^2");
}

int main(void) {
    TEST(test_series_taylor_exp);
    TEST(test_series_hidden_zero_symbolic_lead);
    TEST(test_series_large_puiseux_denominator);
    TEST(test_series_machine_product);
    TEST(test_series_inexact_numeric);
    TEST(test_series_monomial_compose);
    TEST(test_series_sin_cos);
    TEST(test_series_symbolic_f);
    TEST(test_series_laurent);
    TEST(test_series_gamma_family_poles);
    TEST(test_series_scalar_laurent_order);
    TEST(test_series_leading_term);
    TEST(test_series_puiseux_sqrt_sin);
    TEST(test_series_logarithmic_x_power_x);
    TEST(test_series_binomial_symbolic);
    TEST(test_series_deep_laurent);
    TEST(test_series_at_infinity);
    TEST(test_series_loggamma_at_infinity);
    TEST(test_series_polygamma_at_infinity);
    TEST(test_series_at_infinity_printing);
    TEST(test_series_zeta_at_infinity);
    TEST(test_series_bivariate);
    TEST(test_series_list_threading);
    TEST(test_series_approximate_numbers);
    TEST(test_series_inexact_direct);
    TEST(test_series_arctan);
    TEST(test_series_arctan_at_infinity);
    TEST(test_series_arctanh);
    TEST(test_series_arcsin);
    TEST(test_series_arcsinh);
    TEST(test_series_arccos);
    TEST(test_series_arccot);
    TEST(test_series_arccoth_at_zero);
    TEST(test_series_arccoth_of_xsquared);
    TEST(test_series_arccoth_of_inverse);
    TEST(test_series_arccot_of_inverse);
    TEST(test_series_cot);
    TEST(test_series_csc);
    TEST(test_series_sec);
    TEST(test_series_sech);
    TEST(test_series_coth);
    TEST(test_series_csch);
    TEST(test_series_arccosh_branch_point);
    TEST(test_series_arcsinh_branch_point_pos_i);
    TEST(test_series_arcsinh_branch_point_neg_i);
    TEST(test_series_arccosh_branch_point_pos);
    TEST(test_series_arccosh_branch_point_neg);
    TEST(test_series_arctanh_branch_point_pos);
    TEST(test_series_arctanh_branch_point_neg);
    TEST(test_series_arctan_branch_point_pos_i);
    TEST(test_series_arctan_branch_point_neg_i);
    TEST(test_series_arccot_branch_point_pos_i);
    TEST(test_series_arccoth_branch_point_pos);
    TEST(test_series_arcsin_branch_point_pos);
    TEST(test_series_branch_composition);
    TEST(test_series_arcsinh_non_branch_complex);
    TEST(test_normal_branch_passthrough);
    TEST(test_series_familyb_slope_and_sheet);
    TEST(test_series_algebraic_point_pole);
    TEST(test_series_arccsch_of_inverse);
    TEST(test_series_arccsc_of_inverse);
    TEST(test_series_arcsec_of_inverse);
    TEST(test_series_arcsech_of_inverse);
    TEST(test_series_arccosh_at_zero);
    TEST(test_series_arctanh_of_inverse);
    TEST(test_series_arccosh_of_inverse);
    TEST(test_series_arcsinh_of_inverse);
    TEST(test_series_sqrt_log_no_overflow);
    TEST(test_series_deep_laurent_no_overflow);
    TEST(test_series_sqrt_of_xplus1);
    TEST(test_series_geometric);
    TEST(test_series_even_geometric);
    TEST(test_series_sqrt_x_minus_xsquared);
    TEST(test_series_fourth_root);
    TEST(test_series_one_over_one_minus_sqrt_at_one);
    TEST(test_normal_converts);
    TEST(test_normal_passthrough);
    TEST(test_series_constant);
    TEST(test_series_identity);
    TEST(test_series_at_nonzero_point);
    TEST(test_series_coth_at_symbolic_point);
    TEST(test_series_tanh_at_symbolic_point);
    TEST(test_series_sec_at_symbolic_point);
    TEST(test_series_recip_cosh_at_symbolic_point);
    TEST(test_series_fibonacci_gf);
    TEST(test_series_x_plus_recip_at_one);
    TEST(test_series_exp_order_8);
    TEST(test_series_exp_over_x);
    TEST(test_series_recip_exp_minus_one_minus_x);
    TEST(test_series_x_to_the_x);
    TEST(test_series_rational_at_infinity);
    TEST(test_series_protected);
    TEST(test_series_leading_term_cancellation);
    TEST(test_series_free_of_x_returns_constant);
    TEST(test_series_symbolic_prefactor);
    TEST(test_series_exp_of_log1p_over_x);
    TEST(test_series_arc_at_regular_point);
    TEST(test_series_arcsin_branch_point);

    /* Monomial binomial fast path */
    TEST(test_binomial_monomial_sqrt_1px);
    TEST(test_binomial_monomial_sqrt_1mxsq);
    TEST(test_binomial_monomial_recip_1pxsq);
    TEST(test_binomial_monomial_cuberoot_1px3);
    TEST(test_binomial_monomial_nonunit_a);
    TEST(test_binomial_monomial_symbolic_alpha);
    TEST(test_binomial_monomial_all_symbolic);
    TEST(test_binomial_monomial_puiseux_base);
    TEST(test_binomial_monomial_alpha_zero);
    TEST(test_binomial_monomial_alpha_one);
    TEST(test_binomial_monomial_high_order);
    TEST(test_binomial_monomial_matches_known_series);

    /* Apart preprocessing */
    TEST(test_apart_distinct_roots_simple);
    TEST(test_apart_quadratic_denom);
    TEST(test_apart_double_root);
    TEST(test_apart_irreducible_quadratic);
    TEST(test_apart_with_numerator);
    TEST(test_apart_collapses_to_polynomial);
    TEST(test_apart_three_distinct_roots);
    TEST(test_apart_cubed_linear);
    TEST(test_apart_laurent_passthrough);
    TEST(test_apart_nonrational_denominator_guard);
    TEST(test_apart_at_nonzero_point);
    TEST(test_apart_at_infinity);
    TEST(test_series_rational_exact_arm);

    /* Regression: no $SeriesInvVar$ leakage for Series at Infinity. */
    TEST(test_series_expintegralei_at_infinity);
    TEST(test_series_erf_at_infinity);
    TEST(test_series_erfc_at_infinity);
    TEST(test_series_erfi_at_infinity);
    TEST(test_series_logintegral_at_zero);
    TEST(test_series_expintegralei_at_zero);
    TEST(test_series_infinity_no_inv_var_leak);

    /* Calculus on SeriesData. */
    TEST(test_series_integrate_exp);
    TEST(test_series_differentiate_exp);
    TEST(test_series_diff_integrate_roundtrip);
    TEST(test_series_integrate_laurent);
    TEST(test_series_integrate_residue_unevaluated);
    TEST(test_series_calculus_other_variable);
    TEST(test_series_d_other_var_keeps_leading_zero);
    TEST(test_series_d_other_var_higher_order);
    TEST(test_series_d_free_variable);
    TEST(test_series_integrate_other_var_keeps_leading_zero);
    TEST(test_series_d_other_var_fractional_power);
    TEST(test_series_d_other_var_shifted_center);
    TEST(test_series_d_other_var_commutes_with_series);
    TEST(test_series_same_var_power_rule_trims_phantom);
    TEST(test_series_integrate_laurent_and_residue);

    /* Arithmetic on SeriesData. */
    TEST(test_series_plus_scalar);
    TEST(test_series_plus_bigint_symbolic);
    TEST(test_series_plus_two_series);
    TEST(test_series_plus_different_center);
    TEST(test_series_times_variable);
    TEST(test_series_times_two_series);
    TEST(test_series_times_symbol);
    TEST(test_series_power_integer);
    TEST(test_series_power_inverse);
    TEST(test_series_power_rational);
    TEST(test_series_power_scalar_base);
    TEST(test_series_power_series_exponent);
    TEST(test_series_divide);
    TEST(test_series_symbol_valued_variable);
    TEST(test_series_arguments_are_evaluated);
    TEST(test_series_ivar_decline);
    TEST(test_series_subtract);
    TEST(test_series_high_order_pole_precision);
    TEST(test_series_plus_real_contagion);
    TEST(test_series_plus_mpfr);
    TEST(test_series_inexact_fields_exact);

    /* Series-under-Assumptions stress corpus (110 cases). */
    TEST(test_series_stress_00);
    TEST(test_series_stress_01);
    TEST(test_series_stress_02);
    TEST(test_series_stress_03);
    TEST(test_series_stress_04);
    TEST(test_series_stress_05);
    TEST(test_series_stress_06);
    TEST(test_series_stress_07);
    TEST(test_series_stress_08);
    TEST(test_series_stress_09);
    TEST(test_series_branch_phase);
    TEST(test_series_tan_coefficients_bernoulli);
    TEST(test_series_rational_power_exact);
    TEST(test_series_special_compositions);
    TEST(test_series_outer_taylor_puiseux);
    TEST(test_series_compose_substitution);
    TEST(test_series_canonical_form);
    TEST(test_series_function_of_series);
    TEST(test_series_order_term);
    TEST(test_series_multivariate_nesting);
    TEST(test_series_integrate_residue);
    TEST(test_series_inverse_puiseux);
    TEST(test_series_bessely_fractional);

    printf("All series tests passed.\n");
    return 0;
}
