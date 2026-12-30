/* test_integrate_symmetry.c
 *
 * Tests for definite integration by origin-symmetry reduction
 * (src/calculus/integrate_symmetry.c):
 *   Integrate[f, {x, -c, c}]                         (auto-dispatch, after residue)
 *   Integrate[f, {x, -c, c}, Method -> "Symmetry"]   (strict: no fallback)
 *   Integrate`Symmetry[f, {x, -c, c}]                (explicit entry point)
 *
 * Coverage: odd -> 0 (finite, symbolic-bound, and convergent infinite), even
 * -> 2*half (finite and infinite), the dispatch/regression guarantees that the
 * residue families keep their clean closed forms, and the negative controls
 * that MUST stay unevaluated (asymmetric interval, no definite parity, and --
 * critically -- an odd integrand whose half diverges, whose principal value is
 * 0 but whose integral does not converge).
 *
 * Closed forms that Mathilda leaves in an equivalent-but-unsimplified surface
 * form are pinned numerically via Chop[N[value - reference]] == 0.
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

/* -------------------------------------------------------------------------
 * Unit: the explicit Integrate`Symmetry entry point in isolation.
 * ---------------------------------------------------------------------- */
static void test_unit_odd(void) {
    /* Odd polynomials over a finite symmetric interval -> 0. */
    check_eq("Integrate`Symmetry[x^3, {x, -1, 1}]", "0");
    check_eq("Integrate`Symmetry[x^5 - 3 x^3 + x, {x, -2, 2}]", "0");
    /* Odd rational, symbolic bound -> 0 (half is finite in the bound). */
    check_eq("Integrate`Symmetry[x^3/(1+x^2), {x, -a, a}]", "0");
    check_eq("Integrate`Symmetry[x/(x^2 + 4), {x, -b, b}]", "0");
    /* Odd, convergent infinite interval -> 0. */
    check_eq("Integrate`Symmetry[x Exp[-x^2], {x, -Infinity, Infinity}]", "0");
    /* Odd trig over a full period -> 0 (half Integrate[Sin,{x,0,Pi}] = 2). */
    check_eq("Integrate`Symmetry[Sin[x], {x, -Pi, Pi}]", "0");
    /* Odd = even * odd: x Cos[x] (half computes by parts) -> 0. */
    check_eq("Integrate`Symmetry[x Cos[x], {x, -Pi, Pi}]", "0");
}

static void test_unit_even(void) {
    /* Even polynomial -> 2*half. */
    check_eq("Integrate`Symmetry[x^2, {x, -1, 1}]", "2/3");
    check_eq("Integrate`Symmetry[x^2, {x, -3, 3}]", "18");
    /* Even rational, finite interval -> 2 ArcTan[1] = Pi/2. */
    check_eq("Integrate`Symmetry[1/(1+x^2), {x, -1, 1}]", "1/2 Pi");
    /* Even rational, whole line: 2*half unlocks the half-line closed form. */
    check_eq("Integrate`Symmetry[1/(1+x^4), {x, -Infinity, Infinity}]", "Pi/Sqrt[2]");
    /* Cos is even: 2*Integrate[Cos, {x,0,Pi}] = 2 Sin[Pi] = 0. */
    check_eq("Integrate`Symmetry[Cos[x], {x, -Pi, Pi}]", "0");
}

/* -------------------------------------------------------------------------
 * Unit negative controls: MUST stay unevaluated (return NULL from the builtin).
 * ---------------------------------------------------------------------- */
static void test_unit_negative(void) {
    /* Asymmetric interval. */
    check_eq("Integrate`Symmetry[x^2, {x, 0, 1}]",
             "Integrate`Symmetry[x^2, {x, 0, 1}]");
    /* Neither odd nor even. */
    check_eq("Integrate`Symmetry[x^2 + x, {x, -1, 1}]",
             "Integrate`Symmetry[x + x^2, {x, -1, 1}]");
    /* Odd but the half diverges: PV is 0, the integral is not -- do NOT say 0. */
    check_eq("Integrate`Symmetry[1/x, {x, -1, 1}]",
             "Integrate`Symmetry[1/x, {x, -1, 1}]");
    check_eq("Integrate`Symmetry[x/(1+x^2), {x, -Infinity, Infinity}]",
             "Integrate`Symmetry[x/(1 + x^2), {x, -Infinity, Infinity}]");
}

/* -------------------------------------------------------------------------
 * Auto-dispatch regression: symmetry closes new cases while the residue
 * families keep their exact closed forms (symmetry runs after residue).
 * ---------------------------------------------------------------------- */
static void test_dispatch_regression(void) {
    /* New coverage via symmetry. */
    check_eq("Integrate[x^3/(1+x^2), {x, -a, a}]", "0");
    check_eq("Integrate[Sin[x]^3, {x, -Pi, Pi}]", "0");
    check_eq("Integrate[x^2, {x, -1, 1}]", "2/3");
    /* Even Gaussian on the whole line: symmetry -> 2*half unlocks Ramanujan. */
    check_eq("Chop[N[Integrate[x^2 Exp[-x^2], {x, -Infinity, Infinity}] "
             "- Sqrt[Pi]/2]]", "0");
    /* Residue families unchanged (must NOT regress to an uglier form). */
    check_eq("Integrate[1/(1+x^2), {x, -Infinity, Infinity}]", "Pi");
    check_eq("Integrate[1/(1+x^4), {x, -Infinity, Infinity}]", "Pi/Sqrt[2]");
    /* Divergent odd stays divergent (unevaluated), not 0. */
    check_eq("Integrate[x/(1+x^2), {x, -Infinity, Infinity}]",
             "Integrate[x/(1 + x^2), {x, -Infinity, Infinity}]");
}

/* -------------------------------------------------------------------------
 * Method -> "Symmetry" pins the mechanism (strict: no fallback).
 * ---------------------------------------------------------------------- */
static void test_method_option(void) {
    check_eq("Integrate[x^3, {x, -a, a}, Method -> \"Symmetry\"]", "0");
    check_eq("Integrate[x^5 - x, {x, -2, 2}, Method -> \"Symmetry\"]", "0");
    /* Strict: an asymmetric interval is not this mechanism's job -> unevaluated. */
    check_eq("Integrate[x^2, {x, 0, 1}, Method -> \"Symmetry\"]",
             "Integrate[x^2, {x, 0, 1}, Method -> \"Symmetry\"]");
}

/* -------------------------------------------------------------------------
 * Stress: high odd/even powers, mixed odd*even, symbolic parameters.
 * ---------------------------------------------------------------------- */
static void test_stress(void) {
    check_eq("Integrate`Symmetry[x^11 - 7 x^9 + 2 x^3 - x, {x, -3, 3}]", "0");
    check_eq("Integrate`Symmetry[x^2 Sin[x], {x, -Pi, Pi}]", "0"); /* even*odd = odd */
    check_eq("Integrate`Symmetry[x^4 + x^2 + 1, {x, -2, 2}]", "332/15");
    /* Odd, convergent infinite (rational, deg gap 3) -> 0. */
    check_eq("Integrate`Symmetry[x^3/(1+x^6), {x, -Infinity, Infinity}]", "0");
    /* Even Gaussian on the whole line -> 2*half via Ramanujan (numeric pin). */
    check_eq("Chop[N[Integrate`Symmetry[Exp[-x^2], {x, -Infinity, Infinity}] "
             "- Sqrt[Pi]]]", "0");
}

/* -------------------------------------------------------------------------
 * The odd value 0 from a convergence certificate, without the half integral
 * in closed form; the periodic shift to the centred period.
 * ---------------------------------------------------------------------- */
static void test_convergence_certificate(void) {
    /* the half of x^3 Cos[x]/(1 + x^4) has no closed form */
    check_eq("Integrate[x^3 Cos[x]/(1 + x^4), {x, -1, 1}]", "0");
    check_eq("Integrate[x^3 Cos[x]/(1 + x^4), {x, -1, 1}, Method -> \"Symmetry\"]", "0");
    check_eq("Integrate`Symmetry[x^3 Cos[x]/(1 + x^4), {x, -1, 1}]", "0");
    check_eq("Integrate[Sin[x] E^(x^2), {x, -2, 2}]", "0");
    /* integrable singularity at the centre (local exponent 1/2) */
    check_eq("Integrate[Sin[x]/Sqrt[Abs[x]], {x, -1, 1}]", "0");
    check_eq("Integrate[x Exp[-x^2] Cos[x^3], {x, -Infinity, Infinity}]", "0");
    /* negative controls: a non-integrable singularity is never certified */
    check_eq("Integrate`Symmetry[Tan[x], {x, -2, 2}]", "Integrate`Symmetry[Tan[x], {x, -2, 2}]");
    check_eq("Integrate`Symmetry[Sin[x]/x^2, {x, -1, 1}]",
             "Integrate`Symmetry[Sin[x]/x^2, {x, -1, 1}]");
}

static void test_periodic_shift(void) {
    check_eq("Integrate[Sin[x]^5, {x, Pi/3, Pi/3 + 2 Pi}, Method -> \"Symmetry\"]", "0");
    check_eq("Integrate`Symmetry[Sin[x]^5, {x, Pi/3, Pi/3 + 2 Pi}]", "0");
    check_eq("Integrate[Sin[3 x]/(2 + Cos[x]), {x, 2, 2 + 2 Pi}]", "0");
    check_eq("Integrate`Symmetry[Cos[x]^4, {x, 1, 1 + Pi}]", "3/8 Pi");
    /* not a period: unevaluated by this method */
    check_eq("Integrate`Symmetry[Sin[x]^5, {x, 1, 2}]", "Integrate`Symmetry[Sin[x]^5, {x, 1, 2}]");
}

/* -------------------------------------------------------------------------
 * King: the reflected sum need only be simpler, not constant; the x g(x)
 * form belongs to Method -> "King".
 * ---------------------------------------------------------------------- */
static void test_king_averaging(void) {
    check_eq("Integrate[Cos[x]/(1 + E^x), {x, -Pi/2, Pi/2}]", "1");
    check_eq("Integrate[Cos[x]/(1 + E^x), {x, -Pi/2, Pi/2}, Method -> \"King\"]", "1");
    check_eq("Integrate`King[Cos[x]/(1 + E^x), {x, -Pi/2, Pi/2}]", "1");
    check_eq("Integrate[x^2/(1 + E^x), {x, -1, 1}]", "1/3");
    check_eq("Integrate[Sin[x]^2/(1 + E^x), {x, -Pi, Pi}, Method -> \"King\"]", "1/2 Pi");
    check_eq("Integrate[x Sin[x]/(1 + Cos[x]^2), {x, 0, Pi}, Method -> \"King\"]", "1/4 Pi^2");
    check_eq("Integrate`King[x Sin[x]/(1 + Cos[x]^2), {x, 0, Pi}]", "1/4 Pi^2");
    check_eq("Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}, Method -> \"King\"]", "1/4 Pi");
}

/* -------------------------------------------------------------------------
 * Piecewise: nested branch heads solved piece by piece; the box / triangle /
 * clip family.
 * ---------------------------------------------------------------------- */
static void test_piecewise_nested_and_family(void) {
    check_eq("Integrate[Abs[Abs[x] - 1], {x, -2, 2}]", "2");
    check_eq("Integrate[Abs[Abs[x] - 1], {x, -2, 2}, Method -> \"Piecewise\"]", "2");
    check_eq("Integrate[Abs[Abs[Abs[x] - 1] - 1/2], {x, -2, 2}]", "1");
    check_eq("Integrate[Sign[Abs[x - 1] - 1] x, {x, -1, 3}]", "0");
    check_eq("Integrate[Max[Abs[x], 1/2], {x, -1, 1}]", "5/4");
    check_eq("Integrate[Abs[x^2 - Abs[x]], {x, -2, 2}]", "2");
    check_eq("Integrate[UnitBox[x], {x, -2, 2}, Method -> \"Piecewise\"]", "1");
    check_eq("Integrate[UnitTriangle[x], {x, -2, 2}, Method -> \"Piecewise\"]", "1");
    check_eq("Integrate[UnitTriangle[x] Cos[x], {x, -2, 2}]", "2 - 2 Cos[1]");
    check_eq("Integrate[HeavisideLambda[x/2], {x, -3, 3}]", "2");
    check_eq("Integrate[x^2 HeavisidePi[x/3], {x, -2, 2}]", "9/4");
    check_eq("Integrate[UnitBox[x, 2 x], {x, -1, 1}]", "1/2");
    check_eq("Integrate[Clip[x, {0, 1}], {x, -1, 2}]", "3/2");
    /* a piece on x <= 0 is reflected x -> -x; the -x it substituted leaked */
    assert_eval_leak_free("Integrate[Abs[Abs[x] - 1], {x, -2, 2}]");
    assert_eval_leak_free("Integrate[UnitTriangle[x] Cos[x], {x, -2, 2}]");
    assert_eval_leak_free("Integrate[x^2 HeavisidePi[x/3], {x, -2, 2}]");
}

/* King's averaging over the exponential field: h = f(x) + f(a+b-x) is
 * simpler when its kernels span less of the exponential lattice, however
 * Simplify writes it (Cos[x]^4 comes back with Cos[2 x] and Cos[4 x]). */
static void test_king_average_lattice(void) {
    check_eq("Integrate[Cos[x]^4/(1 + E^(3 x)), {x, -Pi/2, Pi/2}]", "3/16 Pi");
    check_eq("Integrate[Cos[x]^4/(1 + E^(3 x)), {x, -Pi/2, Pi/2}, Method -> \"King\"]", "3/16 Pi");
    check_eq("Integrate[Sin[x]^2/(1 + E^x), {x, -Pi, Pi}]", "1/2 Pi");
    check_eq("Integrate[x^2/(1 + 2^x), {x, -1, 1}]", "1/3");
    check_eq("Integrate[Cos[x]/(1 + E^x), {x, -Pi/2, Pi/2}]", "1");
    /* a rearrangement of the same kernels is not simpler: the cascade owns it */
    check_eq("Integrate[1/(5 - 4 Cos[x]), {x, 0, Pi}]", "1/3 Pi");
}

/* A pinned method that declines is silent, and an enclosing Check[] does not
 * take its failure branch.  King's numeric cross-check used to mute its
 * NIntegrate probe and then read the (unevaluated) result through N[] after
 * the mute was lifted -- re-running the quadrature unmuted, so a declined
 * Integrate[f[x] - f[1 - x], {x, 0, 1}, Method -> "King"] printed
 * NIntegrate::inumr.  The shared probe (integrate_nintegrate_probe) reads the
 * result without evaluation and never probes an undefined function of x.
 * The last case: the probe still certifies a genuine King value. */
static void test_pinned_method_silent(void) {
    check_eq("Check[Integrate[f[x] - f[1 - x], {x, 0, 1}, Method -> \"King\"], \"msg\"]",
             "Integrate[-f[1 - x] + f[x], {x, 0, 1}, Method -> \"King\"]");
    check_eq("Check[Integrate`King[f[x] - f[1 - x], {x, 0, 1}], \"msg\"]",
             "Integrate`King[-f[1 - x] + f[x], {x, 0, 1}]");
    check_eq("Check[Integrate[f[x] - f[-x], {x, -1, 1}, Method -> \"King\"], \"msg\"]",
             "Integrate[-f[-x] + f[x], {x, -1, 1}, Method -> \"King\"]");
    check_eq("Check[Integrate[f[x] + f[1 - x], {x, 0, 1}, Method -> \"King\"], \"msg\"]",
             "Integrate[f[1 - x] + f[x], {x, 0, 1}, Method -> \"King\"]");
    check_eq("Check[Integrate[Sin[x] f[x], {x, 0, 1}, Method -> \"NewtonLeibniz\"], \"msg\"]",
             "Integrate[f[x] Sin[x], {x, 0, 1}, Method -> \"NewtonLeibniz\"]");
    check_eq("Check[Integrate[f[x] g[x], {x, 0, Infinity}, Method -> \"DiffUnderInt\"], \"msg\"]",
             "Integrate[f[x] g[x], {x, 0, Infinity}, Method -> \"DiffUnderInt\"]");
    check_eq("Check[Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}, Method -> \"King\"], \"msg\"]",
             "1/4 Pi");
}

/* Issue #275: a reflection that maps an exponential kernel with a polynomial
 * exponent of degree >= 2 to an independent one (p(a+b-x) -+ p(x) not
 * constant) can neither average to something simpler nor leave g invariant;
 * both King forms decline before any Simplify, and Newton-Leibniz answers. */
static void test_king_independent_reflection(void) {
    check_eq("With[{t = AbsoluteTiming[Integrate[x Sin[Pi x^4/2], {x, 0, 4}]]}, {t[[1]] < 2, t[[2]]}]",
             "{True, 1/2 FresnelS[16]}");
    check_eq("With[{t = AbsoluteTiming[Integrate[x Sin[Pi x^4/2], {x, 0, 6}]]}, {t[[1]] < 2, t[[2]]}]",
             "{True, 1/2 FresnelS[36]}");
    check_eq("Head[Integrate`King[x Sin[Pi x^4/2], {x, 0, 4}]]", "Integrate`King");
    /* a symmetric phase keeps the reflection: (x - 2)^2 reflects to itself */
    check_eq("Integrate[x Sin[(x - 2)^2], {x, 0, 4}]",
             "2 Sqrt[2] Sqrt[Pi] FresnelS[(2 Sqrt[2])/Sqrt[Pi]]");
    check_eq("Integrate[x Sin[x]/(1 + Cos[x]^2), {x, 0, Pi}]", "1/4 Pi^2");
}

/* Review 2026-12-30 (C215): the even reduction doubled its half through
 * Simplify, which ground for over a minute on the nested radicals of
 * 1/(x^4 - 2 x^2 + 2) on [0, 5]; the half took a fifth of a second.  Now 2 is
 * distributed and nothing more. */
static void test_even_no_resimplify(void) {
    check_eq("Chop[N[Integrate[1/(x^4 - 2 x^2 + 2), {x, -5, 5}] - "
             "NIntegrate[1/(x^4 - 2 x^2 + 2), {x, -5, 5}]], 10^-10]", "0");
    check_eq("Chop[N[Integrate[1/(x^4 - 2 x^2 + 2), {x, -1, 1}, Method -> \"Symmetry\"] - "
             "NIntegrate[1/(x^4 - 2 x^2 + 2), {x, -1, 1}]], 10^-10]", "0");
    check_eq("Chop[N[Integrate[x^2/(x^4 - 2 x^2 + 2), {x, -3, 3}] - "
             "NIntegrate[x^2/(x^4 - 2 x^2 + 2), {x, -3, 3}]], 10^-10]", "0");
    check_eq("Integrate`Symmetry[x^2, {x, -1, 1}]", "2/3");
    check_eq("Integrate`Symmetry[Cos[x] + x^2, {x, -Pi, Pi}]", "2/3 Pi^3");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_convergence_certificate);
    TEST(test_periodic_shift);
    TEST(test_king_averaging);
    TEST(test_king_average_lattice);
    TEST(test_pinned_method_silent);
    TEST(test_king_independent_reflection);
    TEST(test_piecewise_nested_and_family);

    TEST(test_unit_odd);
    TEST(test_unit_even);
    TEST(test_unit_negative);
    TEST(test_dispatch_regression);
    TEST(test_method_option);
    TEST(test_stress);
    TEST(test_even_no_resimplify);

    printf("All integrate_symmetry tests passed.\n");
    return 0;
}
