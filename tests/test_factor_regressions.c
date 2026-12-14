/*
 * test_factor_regressions.c
 * -------------------------
 * Regressions from the Factor family review: inputs that hung, crashed,
 * came back unfactored or produced a wrong answer.  Each case is an
 * expression that must evaluate to True (property checks are robust to
 * harmless reorderings), or an exact FullForm where the output convention
 * itself is what is being pinned.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

static int failures = 0;

/* Evaluate `input` and compare its FullForm with `expected`. */
static void check(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    if (!e) {
        printf("FAIL (parse): %s\n", input);
        failures++;
        return;
    }
    Expr* r = evaluate(e);
    char* got = expr_to_string_fullform(r);
    if (strcmp(got, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
        failures++;
    } else {
        printf("PASS: %s\n", input);
    }
    free(got);
    expr_free(r);
    expr_free(e);
}

static void check_true(const char* input) { check(input, "True"); }

/* A univariate numerator or denominator of a rational function went to the
 * int64 Berlekamp-Zassenhaus path instead of FLINT: it hung on x^43 - 1,
 * crashed past degree 10000 and left wide-coefficient sides unfactored. */
static void test_rational_function_sides(void) {
    check_true("Length[FactorList[Denominator[Factor[1/(x^43 - 1)]]]] == 3");
    check_true("Length[FactorList[Denominator[Factor[(x + 1)/(x^43 - 1)]]]] == 3");
    check("Factor[Expand[(586 x - 137) (905 x + 872)]/(x + y)]",
          "Times[Plus[-137, Times[586, x]], Plus[872, Times[905, x]], "
          "Power[Plus[x, y], -1]]");
    check("Factor[(x - 1)/Expand[(7 x - 3 y) (4 + 3 y) (1 + x y)]]",
          "Times[Plus[-1, x], Power[Plus[Times[7, x], Times[-3, y]], -1], "
          "Power[Plus[4, Times[3, y]], -1], Power[Plus[1, Times[x, y]], -1]]");
    check_true("Length[FactorList[Numerator[Factor[(x^84 - 1)/(x + y)]]]] == 13");
    check_true("With[{p = Expand[Product[x^k + k, {k, 1, 12}]]}, "
               "Length[FactorList[Numerator[Factor[p/(x^5 + 7)]]]] == Length[FactorList[p]]]");
    check("Factor[(x^2 - 1)/(2 x + 2)]",
          "Times[Rational[1, 2], Plus[-1, x]]");
}

/* PolynomialGCD / PolynomialLCM took their integer content in int64: a
 * BigInt counted as 1 and a product of contents wrapped. */
static void test_polynomial_content_bigint(void) {
    check("PolynomialLCM[7*10^18 x, 13 y]",
          "Times[91000000000000000000, x, y]");
    check("PolynomialLCM[10^30 x, 3 x]",
          "Times[3000000000000000000000000000000, x]");
    check("PolynomialGCD[10^30 x, 4*10^25 x^2]",
          "Times[40000000000000000000000000, x]");
    check("PolynomialGCD[4, 4 + 4 x]", "4");
}

/* Inexact input goes through an exact round trip.  A coefficient below 1e-4
 * was rationalised to 0 (a wrong answer), and a real of magnitude >= 2^63
 * could not be made exact, which sent the round trip back into itself. */
static void test_inexact_round_trip(void) {
    check("Rationalize[0.000001]", "Rational[1, 1000000]");
    check("Rationalize[1.*^-8]", "Rational[1, 100000000]");
    check_true("Rationalize[1.*^-300] === 1.*^-300");
    check_true("Rationalize[1.*^-12] === 1.*^-12");
    check_true("Abs[(x /. Solve[Factor[x - 0.000001] == 0, x][[1]]) - 1.*^-6] < 1.*^-12");
    check_true("Head[Factor[x + 1.0*^19]] === Plus");
    check_true("Head[Factor[2.0*^19 x]] === Times");
}

/* FactorSquareFree runs through FLINT: monomial factors split out, factors
 * sign-normalised with the unit in front, rational functions decomposed. */
static void test_factorsquarefree_conventions(void) {
    check("FactorSquareFree[x + 7 x^2 + 12 x^3]",
          "Times[x, Plus[1, Times[7, x], Times[12, Power[x, 2]]]]");
    check("FactorSquareFree[Expand[2 (-2 - x)^3 (x^2 + 1)]]",
          "Times[-2, Power[Plus[2, x], 3], Plus[1, Power[x, 2]]]");
    check("FactorSquareFree[(x^2 - 1)^2/(x + 1)^3]",
          "Times[Power[Plus[-1, x], 2], Power[Plus[1, x], -1]]");
    check("FactorSquareFree[Expand[Pi (x + 1)^2]]",
          "Times[Pi, Power[Plus[1, x], 2]]");
    check("FactorSquareFree[Expand[(1 - x)^3 (1 + x)]]",
          "Times[-1, Power[Plus[-1, x], 3], Plus[1, x]]");
}

/* The fast entry: products and powers factor base by base (never
 * expanded), plain polynomials go straight to FLINT, x^n +- 1 splits into
 * cyclotomic polynomials, and a variable exponent of 2^20 or more is refused
 * (it used to be read through an int and lose terms). */
static void test_fast_entry(void) {
    check("Factor[(x + 1)^500 (x - 1)^500]",
          "Times[Power[Plus[-1, x], 500], Power[Plus[1, x], 500]]");
    check("Factor[(x^2 + 2 x + 1)^3]", "Power[Plus[1, x], 6]");
    check("Factor[(x^2 - 1)/(x + 1)]", "Plus[-1, x]");
    check("Factor[(1 - x^2)/(x - 1)]", "Plus[-1, Times[-1, x]]");
    check("Factor[(1/x + 1) (x + 1)]", "Times[Power[x, -1], Power[Plus[1, x], 2]]");
    check_true("Length[FactorList[x^2310 - 1]] == 33");
    check_true("Length[FactorList[x^1155 + 1]] == 17");
    check_true("Length[FactorList[3 x^12 - 3]] == 7");
    check("Factor[x^2/4 - 1/4]", "Times[Rational[1, 4], Plus[-1, x], Plus[1, x]]");
    check("Head[Quiet[Factor[x^(2^32 + 2) + x^2 - 1]]]", "Factor");
    check("Check[Factor[x^(2^31 + 1) - x], $Failed]", "$Failed");
    check("Factor[(x^2 - 1)^(2^31)]",
          "Times[Power[Plus[-1, x], 2147483648], Power[Plus[1, x], 2147483648]]");
}

/* Factor signs: each factor has a positive lexicographic leading term, the
 * variables taken in canonical order (a < A < aa < b < x < X < x1). */
static void test_sign_convention(void) {
    check("Factor[X^2 - a^2]",
          "Times[-1, Plus[a, Times[-1, X]], Plus[a, X]]");
    check("Factor[Expand[(x - y^2) (y - x^3 z)]]",
          "Times[-1, Plus[x, Times[-1, Power[y, 2]]], "
          "Plus[Times[-1, y], Times[Power[x, 3], z]]]");
    check("Factor[Expand[(a b - c) (c^2 - a)]]",
          "Times[-1, Plus[Times[a, b], Times[-1, c]], Plus[a, Times[-1, Power[c, 2]]]]");
    check("Factor[y - x^2]", "Plus[Times[-1, Power[x, 2]], y]");
    check("Factor[u^2 - 2 Sqrt[k] u + k]",
          "Power[Plus[Power[k, Rational[1, 2]], Times[-1, u]], 2]");
}

/* Kernels: a numeric base under a symbolic exponent (E^x, 2^x, (-1)^n) and
 * a positive fractional power (x^(1/3), Sqrt[2]) are generators of their
 * own; they were counted as numbers and the input came back unfactored. */
static void test_kernel_generators(void) {
    check("Factor[E^x y - E^x]", "Times[Power[E, x], Plus[-1, y]]");
    check("Factor[2^x x^2 - 2^x]",
          "Times[Power[2, x], Plus[-1, x], Plus[1, x]]");
    check("Factor[(-1)^n x - (-1)^n]", "Times[Power[-1, n], Plus[-1, x]]");
    check("Factor[x^n E^x - x^n]", "Times[Plus[-1, Power[E, x]], Power[x, n]]");
    check("Factor[x^(1/3) y - x^(1/3) y^2]",
          "Times[-1, Power[x, Rational[1, 3]], Plus[-1, y], y]");
    check("Factor[Expand[(x^2 - 1) (1 + x^2)^(1/4)]]",
          "Times[Plus[-1, x], Plus[1, x], Power[Plus[1, Power[x, 2]], Rational[1, 4]]]");
    check("Factor[(Sqrt[2] x^2 - Sqrt[2])/(x - 1)]",
          "Times[Power[2, Rational[1, 2]], Plus[1, x]]");
    check("Factor[1 + x/Sqrt[a]]",
          "Times[Power[a, Rational[-1, 2]], Plus[Power[a, Rational[1, 2]], x]]");
}

/* Cancel / Together over Q(I): a Gaussian fraction is reduced in the number
 * field, not with I as a free variable. */
static void test_gaussian_cancel(void) {
    check("Cancel[(x^2 + 1)/(x - I)]", "Plus[Complex[0, 1], x]");
    check("Together[(x^2 + 1)/(x - I)]", "Plus[Complex[0, 1], x]");
    check_true("With[{q = Expand[(x + 2 I)^3 (x^2 + I x + 3) (x^3 - 2 I + x)]}, "
               "Cancel[Expand[-I x q]/q] === -I x]");
    check("Cancel[Expand[(x + I y) (x - 1)]/Expand[(x + I y) (y + 2)]]",
          "Times[Plus[-1, x], Power[Plus[2, y], -1]]");
}

/* A radical whose index would be a huge generator degree is an opaque atom,
 * not a generator: k^(1 + 2^-21) became g^(2^21 + 1) in Factor's radical pass
 * (Factor::lrgexp, then a recursion on the refusal), and Simplify's radical
 * rationaliser divided by g^Q - B for minutes.  Each answer is the input
 * (exact), with no message (Check sees none), and fast. */
static void test_huge_radical_index(void) {
    check_true("Check[Factor[k^(1 + 2^-21)] === k^(1 + 2^-21), msg]");
    check_true("Check[Factor[k^(1 + 10^-13)] === k^(1 + 10^-13), msg]");
    check_true("Check[Factor[k^(1 + 10^-13) + 1] === 1 + k^(1 + 10^-13), msg]");
    check_true("Check[Factor[(1 + k)^(1 + 10^-13)] === (1 + k)^(1 + 10^-13), msg]");
    check_true("Check[Together[1/k^(1 + 2^-21) + 1/k] === "
               "(k + k^(1 + 2^-21))/k^(2 + 2^-21), msg]");
    check_true("Check[Simplify[k^(1 + 10^-13)/(1 + k)^(1 + 10^-13)] === "
               "k^(1 + 10^-13)/(1 + k)^(1 + 10^-13), msg]");
    check_true("First[AbsoluteTiming[Simplify[k^(1 + 2^-21)/(1 + k)^(1 + 2^-21)]]] < 2");
    /* a small index still is a generator: the radicals combine */
    check("Factor[k^(3/2) + k^(1/2)]", "Times[Power[k, Rational[1, 2]], Plus[1, k]]");
    /* the rationaliser's remainder by g^q - B is exponent arithmetic, linear in
     * q: Simplify at index 3000 took 15 s through the generic division */
    check_true("First[AbsoluteTiming[Simplify[k^(1 + 1/3000)/(1 + k)^(1 + 1/3000)]]] < 10");
}

/* A numerator with a term that is not polynomial in its one variable
 * (2 Sqrt[2 - a] Sqrt[a] in a) lost that term: the univariate reader
 * (expr_to_zupoly) skipped what get_coeff could not read, and
 * Factor[1/2 + (2 a - a^2)/(4 Sqrt[2 - a] Sqrt[a])] was
 * -(-2 + a) Sqrt[a]/(4 Sqrt[2 - a]), the 1/2 gone.  Simplify and Rubi's Simp
 * inherited it (a wrong EllipticF modulus in a Rubi antiderivative). */
static void test_nonpolynomial_term_kept(void) {
    check_true("Module[{e = 1/2 + (2 a - a^2)/(4 Sqrt[2 - a] Sqrt[a])}, "
               "PossibleZeroQ[Factor[e] - e] && PossibleZeroQ[Simplify[e] - e]]");
    check_true("Module[{e = 1/2 - (-1 - 2 a + a^2)/(4 Sqrt[2 - a] Sqrt[a])}, "
               "Abs[N[(Factor[e] - e) /. a -> 1/2]] < 10^-12 && "
               "Abs[N[(Simplify[e] - e) /. a -> 1/2]] < 10^-12]");
}

int main(void) {
    symtab_init();
    core_init();

    printf("Running factor regression tests...\n");
    test_rational_function_sides();
    test_polynomial_content_bigint();
    test_inexact_round_trip();
    test_factorsquarefree_conventions();
    test_fast_entry();
    test_sign_convention();
    test_kernel_generators();
    test_gaussian_cancel();
    test_huge_radical_index();
    test_nonpolynomial_term_kept();

    if (failures) {
        printf("%d factor regression test(s) FAILED\n", failures);
        return 1;
    }
    printf("All factor regression tests passed!\n");
    return 0;
}
