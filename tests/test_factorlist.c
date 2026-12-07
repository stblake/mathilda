#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "test_utils.h"
#include "parse.h"
#include "print.h"
#include <string.h>
#include <stdlib.h>

/* Shared driver: parse, evaluate, compare the printed form. */
static void check(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* res_str = expr_to_string(res);
    if (strcmp(res_str, expected) != 0) {
        printf("FactorList test failed: %s\n  expected: %s\n  got:      %s\n",
               input, expected, res_str);
        ASSERT(0);
    }
    free(res_str);
    expr_free(e);
    expr_free(res);
}

/* ---- Univariate polynomials: leading {1,1} numerical factor ---- */
void test_factorlist_univariate() {
    check("FactorList[x^2-1]", "{{1, 1}, {-1 + x, 1}, {1 + x, 1}}");
    check("FactorList[x^3-6x^2+11x-6]",
          "{{1, 1}, {-3 + x, 1}, {-2 + x, 1}, {-1 + x, 1}}");
    check("FactorList[x^2+1]", "{{1, 1}, {1 + x^2, 1}}");  /* irreducible over Q */
}

/* ---- The overall numerical factor ---- */
void test_factorlist_numeric_factor() {
    check("FactorList[2x^3+2x^2-2x-2]", "{{2, 1}, {-1 + x, 1}, {1 + x, 2}}");
    /* a rational numerical factor p/q is listed as {p, 1}, {q, -1} */
    check("FactorList[3/4 x^2 - 3/4]", "{{3, 1}, {4, -1}, {-1 + x, 1}, {1 + x, 1}}");
    check("FactorList[x^2/3 - 1/3]", "{{3, -1}, {-1 + x, 1}, {1 + x, 1}}");
    check("FactorList[-15/2]", "{{-15, 1}, {2, -1}}");
    check("FactorList[-x-1]", "{{-1, 1}, {1 + x, 1}}");   /* sign captured */
    /* Pure numbers: the whole expression is the numerical factor. */
    check("FactorList[6]", "{{6, 1}}");
    check("FactorList[7]", "{{7, 1}}");
}

/* ---- Multiplicities and multivariate factors ---- */
void test_factorlist_multivariate() {
    check("FactorList[x^3+2x^2 y+x y^2+x^2 z-y^2 z-x z^2-2y z^2-z^3]",
          "{{1, 1}, {x - z, 1}, {x + y + z, 2}}");
    /* Bare-symbol factors with multiplicity. */
    check("FactorList[x^2 y]", "{{1, 1}, {x, 2}, {y, 1}}");
}

/* ---- Rational functions: denominator factors carry negative exponents ---- */
void test_factorlist_rational() {
    check("FactorList[(x^3+2x^2)/(x^2-4y^2)-(x+2)/(x^2-4y^2)]",
          "{{1, 1}, {-1 + x, 1}, {1 + x, 1}, {2 + x, 1}, {x - 2 y, -1}, {x + 2 y, -1}}");
}

/* ---- Options are forwarded verbatim to Factor ---- */
void test_factorlist_options() {
    /* Extension -> I splits x^2 + 1 over the Gaussian integers. */
    check("FactorList[x^2+1, Extension->I]", "{{1, 1}, {-I + x, 1}, {I + x, 1}}");
    /* Extension -> Sqrt[2]: each factor's generator term positive, the
     * unit -1 in the constant (as the reference lists it). */
    check("FactorList[x^4-2, Extension->Sqrt[2]]",
          "{{-1, 1}, {Sqrt[2] - x^2, 1}, {Sqrt[2] + x^2, 1}}");
}

/* ---- Non-polynomial expressions (Factor treats kernels as generators) ---- */
void test_factorlist_nonpolynomial() {
    /* Sqrt[x] is a generator; Power[x,1/2] is itself an irreducible factor. */
    check("FactorList[x^2-Sqrt[x]]",
          "{{1, 1}, {-1 + Sqrt[x], 1}, {Sqrt[x], 1}, {1 + Sqrt[x] + x, 1}}");
}

/* ---- Powers with a symbolic exponent: the generator pass (expsplit) ----
 * Its reordering refactor once re-split the restored factors (E^x, E^(2 x))
 * and recursed to $RecursionLimit, returning Hold[Factor[...]] debris; that
 * hung Integrate[x/(E^(3 x) - 1)^(1/3), {x, 0, Infinity}] via Simplify. */
void test_factorlist_symbolic_exponent() {
    check("FactorList[-1 + E^(3 x)]",
          "{{1, 1}, {-1 + E^x, 1}, {1 + E^x + E^(2 x), 1}}");
    check("FactorList[E^(4 x) - 1]",
          "{{1, 1}, {-1 + E^x, 1}, {1 + E^x, 1}, {1 + E^(2 x), 1}}");
    check("FactorList[2^(3 n) - 8]",
          "{{1, 1}, {-2 + 2^n, 1}, {4 + 2^(2 n) + 2^(1 + n), 1}}");
    check("FactorList[(x + y)^(-3 + 3 e)]", "{{1, 1}, {(x + y)^e, 3}, {x + y, -3}}");
    check("Expand[(Times@@Power@@@FactorList[-1 + E^(3 x)]) - (-1 + E^(3 x))]", "0");
}

/* ---- Round-trip invariant: Times @@ Power @@@ FactorList[p] == p ----
 * Order- and normalization-independent, so it validates the pairing even where
 * Mathilda's Factor orders factors differently from Mathematica. */
void test_factorlist_roundtrip() {
    check("Expand[(Times@@Power@@@FactorList[x^2-1]) - (x^2-1)]", "0");
    check("Expand[(Times@@Power@@@FactorList[2x^3+2x^2-2x-2]) - (2x^3+2x^2-2x-2)]", "0");
    check("Expand[(Times@@Power@@@FactorList["
          "x^8+11x^7+43x^6+59x^5-35x^4-151x^3-63x^2+81x+54]) - ("
          "x^8+11x^7+43x^6+59x^5-35x^4-151x^3-63x^2+81x+54)]", "0");
    check("Expand[(Times@@Power@@@FactorList[2x^3 y-2a^2 x y-3a^2 x^2+3a^4]) - "
          "(2x^3 y-2a^2 x y-3a^2 x^2+3a^4)]", "0");
    check("Expand[(Times@@Power@@@FactorList[x^4-2, Extension->Sqrt[2]]) - (x^4-2)]", "0");
}

/* ---- Attributes ---- */
void test_factorlist_attributes() {
    /* not Listable: a list is one factor of itself */
    check("Attributes[FactorList]", "{Protected}");
    check("FactorList[{x^2 - 1, x}]", "{{1, 1}, {{-1 + x^2, x}, 1}}");
    check("FactorList[x^2 - 1 == 0]", "{{1, 1}, {-1 + x^2 == 0, 1}}");
    check("MemberQ[Attributes[FactorList], Protected]", "True");
}

/* ---- Argument errors: unevaluated + diagnostic ---- */
void test_factorlist_arity() {
    check("FactorList[]", "FactorList[]");                 /* argx */
    check("FactorList[1, 2, 3, 4]", "FactorList[1, 2, 3, 4]"); /* nonopt */
}

/* Modulus -> p means the factorisation in F_p[x], and it was being IGNORED:
 * Factor and FactorList stripped the option and answered over Q, so
 * Factor[x^2 + 1, Modulus -> 5] gave 1 + x^2 where over GF(5) it is
 * (x + 2)(x + 3), and Factor[x^4 + 1, Modulus -> 2] gave 1 + x^4 where it is
 * (1 + x)^4.  A silent wrong answer, not a decline, and FactorList inherited it
 * because it delegates to Factor.  Now routed through FLINT's nmod_poly_factor.
 *
 * The declines matter as much as the answers: where the fast path cannot go
 * (composite modulus, more than one variable) the head must stay UNEVALUATED
 * rather than quietly fall back to the factorisation over Q, which is exactly
 * the wrong answer this fixes. */
static void test_factorlist_modulus(void) {
    check("FactorList[x^2 + 1, Modulus -> 5]", "{{1, 1}, {2 + x, 1}, {3 + x, 1}}");
    check("FactorList[x^4 + 1, Modulus -> 2]", "{{1, 1}, {1 + x, 4}}");
    check("FactorList[x^3 - x, Modulus -> 7]",
          "{{1, 1}, {x, 1}, {1 + x, 1}, {6 + x, 1}}");
    /* the content is carried, not dropped */
    check("FactorList[2 x^2 + 2, Modulus -> 5]", "{{2, 1}, {2 + x, 1}, {3 + x, 1}}");
    /* irreducible over GF(2) stays whole */
    check("FactorList[x^2 + x + 1, Modulus -> 2]", "{{1, 1}, {1 + x + x^2, 1}}");

    check("Factor[x^2 + 1, Modulus -> 5]", "(2 + x) (3 + x)");
    check("Factor[x^4 + 1, Modulus -> 2]", "(1 + x)^4");
    check("Factor[x^2 - 2, Modulus -> 7]", "(3 + x) (4 + x)");

    /* a composite modulus declines (Factor::modp), NOT an answer over Q */
    check("Quiet[Factor[x^2 + 1, Modulus -> 4]]", "Factor[1 + x^2, Modulus -> 4]");
    /* multivariate over GF(p) */
    check("Factor[x y + 1, Modulus -> 5]", "1 + x y");
    check("Factor[x^2 y^2 - 1, Modulus -> 5]", "(1 + x y) (4 + x y)");

    /* PolynomialGCD had the same hole, and PolynomialExtendedGCD did not:
     * with the same option the extended form already answered {2 + x, {0, 1}}
     * while the plain one said 1. */
    check("PolynomialGCD[x^2 + 1, x + 2, Modulus -> 5]", "2 + x");
    check("PolynomialGCD[x^2 - 1, x - 1, Modulus -> 5]", "4 + x");
    check("PolynomialGCD[x^2 + 1, x + 1, Modulus -> 5]", "1");
    check("PolynomialGCD[x^3 - x, x^2 - x, x^2 + x, Modulus -> 5]", "x");
    /* several variables over GF(p) (nmod_mpoly): x y + 1 at x = -2 is 1 - 2 y,
     * so the two are coprime; the gcd is monic, its coefficients residues */
    check("PolynomialGCD[x y + 1, x + 2, Modulus -> 5]", "1");
    check("PolynomialGCD[x^2 + 2 x y + y^2, 3 x + 3 y, Modulus -> 7]", "x + y");
    check("PolynomialGCD[(x + y)^5 (z + 1), (x + y)^3 (z - 1), Modulus -> 7]",
          "x^3 + 3 x^2 y + 3 x y^2 + y^3");
    /* PolynomialLCM knows the option too; it multiplied the Rule in before */
    check("PolynomialLCM[x^2 - 1, x - 1, Modulus -> 5]", "4 + x^2");
    check("PolynomialLCM[x y + 1, x + 2, Modulus -> 5]", "(2 + x) (1 + x y)");

    /* and none of this may disturb the ordinary, no-Modulus answers */
    check("Factor[x^4 - 1]", "(-1 + x) (1 + x) (1 + x^2)");
    check("FactorList[x^4 - 1]", "{{1, 1}, {-1 + x, 1}, {1 + x, 1}, {1 + x^2, 1}}");
    check("PolynomialGCD[x^2 - 1, x - 1]", "-1 + x");
    check("PolynomialGCD[x^2 - y^2, x - y]", "x - y");
}

int main() {
    symtab_init();
    core_init();

    TEST(test_factorlist_univariate);
    TEST(test_factorlist_numeric_factor);
    TEST(test_factorlist_multivariate);
    TEST(test_factorlist_rational);
    TEST(test_factorlist_options);
    TEST(test_factorlist_modulus);
    TEST(test_factorlist_nonpolynomial);
    TEST(test_factorlist_symbolic_exponent);
    TEST(test_factorlist_roundtrip);
    TEST(test_factorlist_attributes);
    TEST(test_factorlist_arity);

    printf("All FactorList tests passed!\n");
    return 0;
}
