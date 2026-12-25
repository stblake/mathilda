/*
 * test_series_asymptotic.c -- Series of special functions at 0 and at
 * +-Infinity: the hand-written asymptotic expansions, the BesselK / CosIntegral
 * branch choices at the origin, the -Infinity reflection and the scaled-argument
 * remap, saturating tails, and Stirling-type expansions of Gamma products.
 *
 * Exact forms are pinned with FullForm where the form itself is the point (the
 * series variable must be x^-1 with coefficients free of x; a Log coefficient
 * must carry the right branch).  Elsewhere the check is numeric: the residual
 * f - Normal[s] at a point near the expansion point, on BOTH sides of a branch
 * cut where one is involved, must be as small as the O-term promises.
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

/* |f - Normal[Series[f, {x, x0, n}]]| at x = pt (30 digits) below tol. */
static void assert_residual(const char* f, const char* x0, int n, const char* pt,
                            const char* tol) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
             "With[{s = Series[%s, {x, %s, %d}]}, "
             "Abs[N[(%s - Normal[s]) /. x -> %s, 30]] < %s]",
             f, x0, n, f, pt, tol);
    assert_fullform(buf, "True");
}

/* BesselK[nu, c x] at 0 off the positive real axis: the expansion is the
 * principal branch of K_nu (principal powers and Log of the argument), not the
 * Sqrt[Y^2] / Log[Y^2] form that was right only for Re Y > 0. */
static void test_besselk_branch_at_zero(void) {
    setup_full();
    /* leading coefficient 1/2, not x/(2 Sqrt[x^2]) */
    assert_fullform("Series[BesselK[1, 2 x], {x, 0, 1}][[3, 1]]", "Rational[1, 2]");
    assert_residual("BesselK[1, 2 x]", "0", 3, "-1/1000", "10^-8");
    assert_residual("BesselK[1, 2 x]", "0", 3, "1/1000 Exp[2/5 I]", "10^-8");
    assert_residual("BesselK[0, 2 x]", "0", 4, "-1/1000", "10^-10");
    assert_residual("BesselK[0, -I x]", "0", 4, "1/1000", "10^-10");
    assert_residual("BesselK[0, -I x]", "0", 4, "1/1000 Exp[3 I]", "10^-10");
    assert_residual("BesselK[0, -I x]", "0", 4, "1/1000 Exp[-3 I]", "10^-10");
    assert_residual("BesselK[1/3, 2 x]", "0", 3, "1/1000 Exp[3 I]", "10^-8");
    assert_residual("BesselK[1/3, 2 x]", "0", 3, "1/1000 Exp[-3 I]", "10^-8");
    /* the Log of the argument is kept whole for a non-positive scale */
    assert_fullform("FreeQ[Series[BesselK[0, -I x], {x, 0, 2}], Log[Times[-1, Power[x, 2]]]]",
                    "True");
}

/* The hand-written expansions need constant parameters: an order or parameter
 * that depends on x put x into the coefficients.  Such calls stay unevaluated. */
static void test_constant_parameters_required(void) {
    setup_full();
    assert_fullform("Head[Series[BesselJ[x, x], {x, Infinity, 2}]]", "Series");
    assert_fullform("Head[Series[BesselY[x, x], {x, Infinity, 2}]]", "Series");
    assert_fullform("Head[Series[BesselK[x, x], {x, Infinity, 2}]]", "Series");
    assert_fullform("Head[Series[BesselI[x, x], {x, Infinity, 2}]]", "Series");
    assert_fullform("Head[Series[HermiteH[x, x], {x, Infinity, 2}]]", "Series");
    assert_fullform("Head[Series[BesselJ[1/x, x], {x, Infinity, 2}]]", "Series");
    assert_fullform("Head[Series[LerchPhi[x, s, x], {x, 0, 2}]]", "Series");
    /* constant parameters still expand */
    assert_fullform("Series[LerchPhi[x, s, a], {x, 0, 1}]",
        "SeriesData[x, 0, List[Power[Power[a, 2], Times[Rational[-1, 2], s]], "
        "Power[Power[Plus[1, a], 2], Times[Rational[-1, 2], s]]], 0, 2, 1]");
}

/* CosIntegral / CoshIntegral at 0: the principal Log of the argument, with a
 * known sign of x used to split it -- never Log[c] + Log[x] blindly. */
static void test_cosintegral_branch_at_zero(void) {
    setup_full();
    assert_fullform("Series[CosIntegral[x], {x, 0, 4}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Times[Complex[0, 1], Pi], Log[Times[-1, x]]], "
        "0, Rational[-1, 4], 0, Rational[1, 96]], 0, 5, 1]");
    assert_fullform("Series[CosIntegral[-x], {x, 0, 4}]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Log[Times[-1, x]]], 0, Rational[-1, 4], 0, "
        "Rational[1, 96]], 0, 5, 1]");
    assert_fullform("Series[CosIntegral[a x], {x, 0, 2}]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Log[Times[a, x]]], 0, "
        "Times[Rational[-1, 4], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Series[CosIntegral[a x], {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Log[a], Log[x]], 0, "
        "Times[Rational[-1, 4], Power[a, 2]]], 0, 3, 1]");
    assert_fullform("Series[CoshIntegral[x], {x, 0, 2}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[Plus[EulerGamma, Times[Complex[0, 1], Pi], Log[Times[-1, x]]], "
        "0, Rational[1, 4]], 0, 3, 1]");
    assert_residual("CosIntegral[-x]", "0", 4, "-1/1000", "10^-15");
    assert_residual("CosIntegral[-x]", "0", 4, "1/1000 Exp[3 I]", "10^-15");
    assert_residual("CosIntegral[-x]", "0", 4, "1/1000 Exp[-3 I]", "10^-15");
    assert_residual("CosIntegral[(-1 + I/10) x]", "0", 4, "-1/1000", "10^-15");
    assert_residual("CosIntegral[(-1 + I/10) x]", "0", 4, "1/1000 Exp[2/5 I]", "10^-15");
    assert_residual("CoshIntegral[-x]", "0", 4, "-1/1000", "10^-15");
    assert_residual("CoshIntegral[2 x]", "0", 4, "1/1000 Exp[-3 I]", "10^-15");
    /* the finite limit of a difference survives */
    assert_fullform("Limit[CosIntegral[2 x] - CosIntegral[3 x], x -> 0]",
                    "Plus[Log[2], Times[-1, Log[3]]]");
}

/* BesselJ / BesselY at Infinity, order 1: the Q part carries no term but its
 * O(x^-3/2) truncation error must still be stated. */
static void test_bessel_infinity_truncation(void) {
    setup_full();
    assert_fullform("Series[BesselJ[1, x], {x, Infinity, 1}]",
        "Plus[Times[Cos[Plus[Times[Rational[3, 4], Pi], Times[-1, x]]], "
        "SeriesData[Power[x, -1], 0, List[Power[Times[2, Power[Pi, -1]], Rational[1, 2]]], 1, 5, 2]], "
        "Times[SeriesData[Power[x, -1], 0, List[], 3, 3, 2], "
        "Sin[Plus[Times[Rational[3, 4], Pi], Times[-1, x]]]]]");
    /* residual * x^(3/2) bounded */
    assert_fullform("With[{s = Normal[Series[BesselY[1, x], {x, Infinity, 1}]]}, "
                    "Abs[N[(BesselY[1, x] - s) x^(3/2) /. x -> 10^4, 30]] < 1]", "True");
    assert_fullform("With[{s = Normal[Series[BesselJ[0, x], {x, Infinity, 1}]]}, "
                    "Abs[N[(BesselJ[0, x] - s) x^(3/2) /. x -> 10^4, 30]] < 1]", "True");
}

/* The scaled-argument and -Infinity remaps keep the canonical variable x^-1,
 * coefficients free of x, and prefactors outside the SeriesData. */
static void test_infinity_remap_shape(void) {
    setup_full();
    assert_fullform("Series[ExpIntegralEi[2 x], {x, Infinity, 3}]",
        "Times[Power[E, Times[2, x]], SeriesData[Power[x, -1], 0, "
        "List[Rational[1, 2], Rational[1, 4], Rational[1, 4]], 1, 4, 1]]");
    assert_fullform("Series[BesselJ[0, x], {x, -Infinity, 2}]",
        "Plus[Times[Cos[Plus[Times[Rational[1, 4], Pi], x]], SeriesData[Power[x, -1], 0, "
        "List[Times[Complex[0, -1], Power[Times[2, Power[Pi, -1]], Rational[1, 2]]]], 1, 5, 2]], "
        "Times[SeriesData[Power[x, -1], 0, List[Times[Complex[0, Rational[-1, 8]], "
        "Power[Times[2, Power[Pi, -1]], Rational[1, 2]]]], 3, 7, 2], "
        "Sin[Plus[Times[Rational[1, 4], Pi], x]]]]");
    assert_residual("BesselJ[0, x]", "-Infinity", 4, "-10^4", "10^-17");
    assert_residual("BesselJ[1, x]", "-Infinity", 4, "-10^4", "10^-17");
    assert_residual("Sqrt[-x] + 1/x", "-Infinity", 3, "-10^4", "10^-10");
    assert_residual("ExpIntegralE[1, 2 x]", "Infinity", 3, "100", "10^-90");
}

/* Saturating heads keep their tails: Erf/Erfc with the E^(-x^2) factor on both
 * sides and for a scaled argument; Tanh as 1 + O[1/x]^(n+1). */
static void test_saturating_tails(void) {
    setup_full();
    assert_fullform("Series[Erfc[x], {x, -Infinity, 3}]",
        "Plus[2, Times[-1, Power[E, Times[-1, Power[x, 2]]], SeriesData[Power[x, -1], 0, "
        "List[Times[-1, Power[Pi, Rational[-1, 2]]], 0, Times[Rational[1, 2], "
        "Power[Pi, Rational[-1, 2]]]], 1, 4, 1]]]");
    assert_fullform("Series[Erf[x], {x, -Infinity, 3}]",
        "Plus[-1, Times[-1, Power[E, Times[-1, Power[x, 2]]], SeriesData[Power[x, -1], 0, "
        "List[Power[Pi, Rational[-1, 2]], 0, Times[Rational[-1, 2], Power[Pi, Rational[-1, 2]]]], "
        "1, 4, 1]]]");
    assert_fullform("Series[Tanh[x/2], {x, Infinity, 3}]",
                    "SeriesData[Power[x, -1], 0, List[1], 0, 4, 1]");
    assert_fullform("Series[Tanh[x], {x, -Infinity, 3}]",
                    "SeriesData[Power[x, -1], 0, List[-1], 0, 4, 1]");
    assert_residual("Erf[2 x]", "Infinity", 3, "3", "10^-6");
    assert_residual("Erfc[-x/2]", "Infinity", 3, "12", "10^-17");
    assert_residual("FresnelS[2 x]", "Infinity", 3, "100", "10^-9");
    assert_residual("FresnelC[-x]", "Infinity", 3, "100", "10^-7");
    assert_residual("1 - Erf[x]", "Infinity", 3, "5", "10^-13");
    assert_residual("2 ArcTan[x]", "Infinity", 3, "1000", "10^-11");
    /* the logistic function has no 1/x expansion here: left unevaluated */
    assert_fullform("Head[Series[E^x/(1 + E^x), {x, Infinity, 3}]]", "Series");
}

/* Leading-term form of PolyGamma[m, x] at Infinity for m >= 2. */
static void test_polygamma_leading_term(void) {
    setup_full();
    assert_fullform("Series[PolyGamma[2, x], x -> Infinity]",
                    "SeriesData[Power[x, -1], 0, List[-1], 2, 3, 1]");
    assert_fullform("Series[PolyGamma[3, x], x -> Infinity]",
                    "SeriesData[Power[x, -1], 0, List[2], 3, 4, 1]");
}

/* At -Infinity a Log[1/x] coefficient must reflect to Log[-1/x]. */
static void test_neg_infinity_log_coefficients(void) {
    setup_full();
    assert_fullform("Series[ArcSinh[x], {x, -Infinity, 4}]",
        "SeriesData[Power[x, -1], 0, List[Plus[Times[-1, Log[2]], Log[Times[-1, Power[x, -1]]]], "
        "0, Rational[-1, 4], 0, Rational[3, 32]], 0, 5, 1]");
    assert_fullform("Series[Log[-x], {x, -Infinity, 2}]",
        "SeriesData[Power[x, -1], 0, List[Times[-1, Log[Times[-1, Power[x, -1]]]]], 0, 3, 1]");
    assert_residual("Log[x + Sqrt[x^2 + 1]]", "-Infinity", 4, "-1000", "10^-15");
    assert_residual("Log[x^2 + 1]", "-Infinity", 4, "-1000", "10^-15");
    assert_residual("x Log[-x] + Exp[1/x]", "-Infinity", 3, "-1000", "10^-11");
}

/* Stirling-type expansions of Gamma products at Infinity. */
static void test_stirling_gamma_products(void) {
    setup_full();
    assert_fullform("Series[Gamma[x], {x, Infinity, 2}]",
        "Times[Power[E, Times[x, Plus[-1, Log[x]]]], SeriesData[Power[x, -1], 0, "
        "List[Power[Times[2, Pi], Rational[1, 2]], 0, Times[Rational[1, 12], "
        "Power[Times[2, Pi], Rational[1, 2]]]], 1, 5, 2]]");
    assert_fullform("Series[Gamma[x + 1/2]/Gamma[x], {x, Infinity, 4}]",
        "SeriesData[Power[x, -1], 0, List[1, 0, Rational[-1, 8], 0, Rational[1, 128], 0, "
        "Rational[5, 1024], 0, Rational[-21, 32768]], -1, 9, 2]");
    assert_fullform("Series[Binomial[2 x, x] 4^-x, {x, Infinity, 3}]",
        "SeriesData[Power[x, -1], 0, List[Power[Pi, Rational[-1, 2]], 0, "
        "Times[Rational[-1, 8], Power[Pi, Rational[-1, 2]]], 0, "
        "Times[Rational[1, 128], Power[Pi, Rational[-1, 2]]]], 1, 7, 2]");
    /* relative residuals, scaled by the order the O-term promises */
    assert_fullform("With[{f = Factorial[x]}, With[{s = Normal[Series[f, {x, Infinity, 2}]]}, "
                    "Abs[N[(f - s)/f x^3 /. x -> N[500, 60]]] < 1/100]]", "True");
    assert_fullform("With[{f = Pochhammer[3, x]}, With[{s = Normal[Series[f, {x, Infinity, 2}]]}, "
                    "Abs[N[(f - s)/f x^5 /. x -> N[500, 60]]] < 1/10]]", "True");
    assert_fullform("With[{f = Gamma[x + 1/3]/Gamma[x + 1/2]}, "
                    "With[{s = Normal[Series[f, {x, Infinity, 3}]]}, "
                    "Abs[N[(f - s)/f x^3 /. x -> N[500, 60]]] < 1/100]]", "True");
    assert_fullform("With[{f = Gamma[2 x + 1]/Gamma[x]^2}, "
                    "With[{s = Normal[Series[f, {x, Infinity, 2}]]}, "
                    "Abs[N[(f - s)/f x^4 /. x -> N[500, 60]]] < 1/100]]", "True");
    /* symbolic shift: the x^(a - b) power stays a prefactor */
    assert_fullform("With[{s = Series[Gamma[x + a]/Gamma[x + b], {x, Infinity, 1}]}, "
                    "{FreeQ[Cases[s, _SeriesData, Infinity][[1, 3]], x], "
                    "MemberQ[s, Power[x, Plus[a, Times[-1, b]]]]}]", "List[True, True]");
}

/* Non-analytic heads at Infinity: no Derivative[k][Abs][0] coefficients. */
static void test_nonanalytic_at_infinity(void) {
    setup_full();
    /* Abs is not holomorphic anywhere: it is kept as a factor outside the
     * series, never expanded into Derivative[k][Abs] coefficients. */
    assert_fullform("Series[Abs[x], {x, Infinity, 2}]", "Abs[x]");
    assert_fullform("Series[x/Abs[x], {x, Infinity, 2}]",
                    "Times[Power[Abs[x], -1], SeriesData[Power[x, -1], 0, List[1], -1, 3, 1]]");
}

int main(void) {
    TEST(test_besselk_branch_at_zero);
    TEST(test_constant_parameters_required);
    TEST(test_cosintegral_branch_at_zero);
    TEST(test_bessel_infinity_truncation);
    TEST(test_infinity_remap_shape);
    TEST(test_saturating_tails);
    TEST(test_polygamma_leading_term);
    TEST(test_neg_infinity_log_coefficients);
    TEST(test_stirling_gamma_products);
    TEST(test_nonanalytic_at_infinity);
    printf("All series asymptotic tests passed!\n");
    return 0;
}
