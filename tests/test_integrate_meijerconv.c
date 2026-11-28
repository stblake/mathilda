/* test_integrate_meijerconv.c
 *
 * The MeijerConvolution definite-integration stage
 * (src/internal/MeijerConvolution.m, wired in src/calculus/integrate.c):
 * C x^alpha K1(x) K2(x) on (0, Infinity) by the Meijer G convolution theorem,
 * kernels BesselJ / BesselY / BesselK, E^(-p x), E^(-p x^2), Cos, Sin,
 * (a^2 + x^2)^-r at arbitrary scales.  Reference values are Mathematica
 * NIntegrate at 30 digits (closed forms where Mathematica gives them).
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>
#include <string.h>

static void check_eq(const char* input, const char* expected) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n",
                input, expected, s);
    }
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(p);
    expr_free(r);
}

static void check_value(const char* integral, const char* ref) {
    char buf[1024];
    snprintf(buf, sizeof buf, "Chop[N[(%s) - (%s)], 10^-9]", integral, ref);
    check_eq(buf, "0");
}

/* Equal frequencies: the theorem's G sits at its singular point w = 1,
 * where the Weber-Schafheitlin discontinuity is (Integrate[Sin[a x] Cos[b
 * x]/x] is Pi/2, Pi/4, 0 for a >, =, < b).  The G was returned unreduced,
 * and numericalised to the inner side's 0 (Mathar M7910). */
static void test_equal_frequency_jump(void) {
    check_eq("Integrate[Cos[x] Sin[x]/x, {x, 0, Infinity}, Method -> \"MeijerConvolution\"]",
             "1/4 Pi");
    check_eq("Integrate[Cos[x] Sin[x]/x, {x, 0, Infinity}]", "1/4 Pi");
    check_eq("Integrate[Cos[3 x] Sin[3 x]/x, {x, 0, Infinity}]", "1/4 Pi");
    check_eq("Integrate[Cos[x] Sin[x]^3/x, {x, 0, Infinity}]", "1/16 Pi");
    check_value("Integrate[Cos[x] Sin[x]/x, {x, 0, Infinity}]",
                "NIntegrate[Sin[2 x]/(2 x), {x, 0, Infinity}, WorkingPrecision -> 30]");
}

static void test_two_kernels(void) {
    check_value("Integrate[x^(3/5) E^(-13/10 x) BesselJ[7/10, 9/10 x], {x, 0, Infinity}]",
                "0.2592479223723994");
    check_value("Integrate[x^2 BesselK[0, x] BesselK[1, 2 x], {x, 0, Infinity}]",
                "0.1413987469155312");
    /* different frequencies, amplitude ~1/x: conditionally convergent; = 0 */
    check_value("Integrate[BesselJ[1, x] BesselY[1, 3 x], {x, 0, Infinity}]", "0");
    /* x J1(x) Y1(3x) has a non-decaying amplitude: not convergent, must decline */
    check_eq("Head[Integrate[x BesselJ[1, x] BesselY[1, 3 x], {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\"]]", "Integrate");
    check_value("Integrate[x BesselJ[0, x] E^(-x^2/2), {x, 0, Infinity}]", "E^(-1/2)");
    check_value("Integrate[BesselJ[0, 2 x] Cos[x], {x, 0, Infinity}]", "1/Sqrt[3]");
    check_value("Integrate[x BesselJ[0, x]/(1 + x^2), {x, 0, Infinity}]", "BesselK[0, 1]");
}

static void test_symbolic(void) {
    /* Laplace transform of J_nu: a^nu/(Sqrt[a^2+p^2] (p + Sqrt[a^2+p^2])^nu) */
    check_eq("Chop[N[(Integrate[BesselJ[nu, a x] E^(-p x), {x, 0, Infinity}, "
             "Assumptions -> a > 0 && p > 0 && nu > 0] - a^nu/(Sqrt[a^2 + p^2] "
             "(p + Sqrt[a^2 + p^2])^nu)) /. {a -> 2/3, p -> 5/4, nu -> 3/7}], 10^-9]", "0");
}

static void test_declines(void) {
    /* divergent at 0: x^-2 J0 */
    check_eq("Head[Integrate[BesselJ[0, x] BesselJ[0, 2 x]/x^2, {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\"]]", "Integrate");
    /* equal-frequency product without enough decay */
    check_eq("Head[Integrate[BesselJ[0, x]^2, {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\"]]", "Integrate");
    /* (x^2 - b^2)^-1 has real poles: the (a + x^2)^-r kernel needs Re[a] > 0,
       and the refuted side condition must decline (it returned a wrong
       finite value for these principal-value integrals before) */
    check_eq("Head[Integrate[Sin[a x]/(x^2 - b^2), {x, 0, Infinity}, "
             "Assumptions -> a > 0 && b > 0, Method -> \"MeijerConvolution\"]]", "Integrate");
    check_eq("Head[Integrate[x Cos[a x]/(x^2 - b^2), {x, 0, Infinity}, "
             "Assumptions -> a > 0 && b > 0, Method -> \"MeijerConvolution\"]]", "Integrate");
    /* ... while Re[a] > 0 still closes */
    check_eq("Chop[N[(Integrate[Cos[a x]/(x^2 + b^2), {x, 0, Infinity}, "
             "Assumptions -> a > 0 && b > 0, Method -> \"MeijerConvolution\"] - "
             "Pi E^(-a b)/(2 b)) /. {a -> 2, b -> 3}, 20], 10^-12]", "0");
}

/* The stage answers in MeijerG; Integrate's final pass
 * (fe_reduce_definite_result) rewrites it to named functions. The targets are
 * the reference system's values; the 30-digit checks confirm the MeijerG the
 * stage produced really is that function (arb numerics on the left via an
 * MPFR argument, so no exact reduction is involved). */
static void test_named_results(void) {
    check_eq("Integrate[E^-x Sin[x]/x, {x, 0, Infinity}]", "1/4 Pi");
    check_eq("Integrate[x BesselJ[0, a x]/(x^2 + c^2), {x, 0, Infinity}, "
             "Assumptions -> a > 0 && c > 0]", "BesselK[0, a c]");
    check_eq("Integrate[BesselJ[0, a x] Sin[b x]/x, {x, 0, Infinity}, "
             "Assumptions -> b > a > 0]", "1/2 Pi");
    check_eq("Abs[N[1/2 MeijerG[{{1/2}, {1}}, {{0, 1/2}, {}}, N[1, 50]] - Pi/4, 40]] < 10^-30", "True");
    check_eq("Abs[N[(2 MeijerG[{{0, 0}, {}}, {{}, {}}, N[4/(a^2 c^2), 50]])/(a^2 c^2) - "
             "BesselK[0, a c] /. {a -> 3/2, c -> 5/7}, 40]] < 10^-30", "True");
    check_eq("Abs[N[1/2 Sqrt[Pi] MeijerG[{{1}, {1}}, {{1/2}, {0}}, N[b^2/a^2, 50]] - Pi/2 /. "
             "{a -> 2/3, b -> 5/4}, 40]] < 10^-30", "True");
    /* b < a is the other branch of the same Piecewise: ArcSin[b/a] */
    check_eq("Integrate[BesselJ[0, a x] Sin[b x]/x, {x, 0, Infinity}, "
             "Assumptions -> a > 0 && b > 0 && b < a]", "ArcSin[b/a]");
}


/* The sign / phase of a kernel scale.  A G-function of b^2 x^2/4 is even in
 * b, so an odd kernel carries (b/Sqrt[b^2])^nu: J_{1/2}(-x) = I J_{1/2}(x) on
 * the principal branch, and the Laplace transform at a = -1 is 0.45509 I, not
 * 0.45509.  A complex scale grows like E^(|Im a| x): the convergence condition
 * carries it (a = 2 I, p = 1 diverges and the ConditionalExpression is
 * Undefined there). */
static void test_scale_phase(void) {
    check_eq("Chop[N[(Integrate[BesselJ[nu, a x] E^(-p x), {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\"] /. {nu -> 1/2, a -> -1, p -> 1}) - "
             "0.4550898605622273 I], 10^-9]", "0");
    check_eq("Chop[N[(Integrate[BesselJ[nu, a x] E^(-p x), {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\"] /. {nu -> 1/3, a -> -2, p -> 3}) - "
             "(0.0931190715931929 + 0.1612869631530539 I)], 10^-9]", "0");
    check_eq("Integrate[BesselJ[nu, a x] E^(-p x), {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\"] /. {nu -> 1/2, a -> 2 I, p -> 1}", "Undefined");
    check_eq("Integrate[Sin[b x] E^(-p x), {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\"] /. {b -> -2, p -> 1}", "-2/5");
    /* BesselK of a scale with Re b <= 0 is not the G kernel: a side condition */
    check_eq("Integrate[BesselK[0, b x] E^(-x), {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\"] /. b -> -1", "Undefined");
}

/* A power of a kernel: K0^2 is two G kernels; J_nu^2 is one G^{1,1}_{1,3}
 * kernel, so it meets a second kernel (J0(x)^2 E^-x). */
static void test_kernel_powers(void) {
    check_eq("Integrate[BesselK[0, x]^2, {x, 0, Infinity}, Method -> \"MeijerConvolution\"]",
             "1/4 Pi^2");
    check_eq("Integrate[x^3 BesselK[0, x]^2, {x, 0, Infinity}, Method -> \"MeijerConvolution\"]",
             "1/3");
    check_value("Integrate[BesselJ[0, x]^2 E^(-x), {x, 0, Infinity}, "
                "Method -> \"MeijerConvolution\"]", "0.6426376817731244726376426577");
    check_value("Integrate[x BesselJ[1, 2 x]^2 E^(-x^2), {x, 0, Infinity}, "
                "Method -> \"MeijerConvolution\"]", "0.1076346446244688295792525718");
}

/* Each arm of the Weber-Schafheitlin Piecewise is reduced under its own side,
 * so neither stays as an unreduced MeijerG. */
static void test_arms_reduced(void) {
    check_eq("Integrate[BesselJ[0, a x] Sin[b x]/x, {x, 0, Infinity}, "
             "Method -> \"MeijerConvolution\", Assumptions -> a > 0 && b > 0]",
             "Piecewise[{{ArcSin[b/a], b^2/a^2 < 1}, {1/2 Pi, b^2/a^2 > 1}}, 1/2 Pi]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_equal_frequency_jump);
    TEST(test_two_kernels);
    TEST(test_symbolic);
    TEST(test_declines);
    TEST(test_named_results);
    TEST(test_scale_phase);
    TEST(test_kernel_powers);
    TEST(test_arms_reduced);

    printf("All Integrate MeijerConvolution tests passed!\n");
    return 0;
}
