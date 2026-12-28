/* test_integrate_wallis.c
 *
 * The WallisSeries definite-integration stage (src/internal/WallisSeries.m,
 * wired in src/calculus/integrate.c; issue #283): a trigonometric polynomial
 * times E^, Cos, Sin, Cosh or Sinh of a Sin[x] + b Cos[x] over an interval
 * whose endpoints are integer multiples of Pi/2.  The kernel's power series
 * is integrated term by term (Wallis integrals), each parity half summed as a
 * 1F2 read off its term ratio, and the 1F2 reduced by FunctionExpand to
 * BesselI/J, StruveL/H or elementary functions.
 *
 * Every closed form is pinned structurally and checked against a 30-digit
 * NIntegrate of the integrand at two parameter points (one with a negative
 * parameter, where an odd-in-c Struve term changes sign), to 20 digits.
 * Expected values are the classical integral representations (DLMF 10.9.1,
 * 10.9.2, 10.32.1, 10.32.2, 11.5.1, 11.5.2) where one applies.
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
    if (strcmp(s, expected) != 0)
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(p);
    expr_free(r);
}

/* Integrate[f, {x, lo, hi}] is exactly `ref`, and `ref` agrees with a
 * 30-digit quadrature of f at two parameter points. */
static void check_wallis(const char* f, const char* lo, const char* hi, const char* ref) {
    char buf[4096];
    snprintf(buf, sizeof buf, "Integrate[%s, {x, %s, %s}] === (%s)", f, lo, hi, ref);
    check_eq(buf, "True");
    snprintf(buf, sizeof buf,
        "And @@ Table[Abs[N[(%s) /. p, 30] - NIntegrate[(%s) /. p, {x, %s, %s},"
        " WorkingPrecision -> 30]] < 10^-20,"
        " {p, {{z -> 7/10, a -> 1/3, b -> 5/4}, {z -> -13/10, a -> -2, b -> 3/7}}}]",
        ref, f, lo, hi);
    check_eq(buf, "True");
}

/* The issue: E^Sin[x] over [0, Pi], and its relatives over other quarter-
 * period intervals.  Over a whole period the Struve part cancels. */
static void test_issue_283(void) {
    check_eq("Integrate[Exp[Sin[x]], {x, 0, Pi}]", "Pi (BesselI[0, 1] + StruveL[0, 1])");
    check_wallis("Exp[Sin[x]]", "0", "Pi", "Pi (BesselI[0, 1] + StruveL[0, 1])");
    check_wallis("Exp[Sin[x]]", "0", "2 Pi", "2 Pi BesselI[0, 1]");
    check_wallis("Exp[Sin[x]]", "0", "Pi/2", "Pi (BesselI[0, 1] + StruveL[0, 1])/2");
    check_wallis("Exp[Sin[x]]", "-Pi/2", "Pi/2", "Pi BesselI[0, 1]");
    check_wallis("Exp[Sin[x]]", "Pi", "0", "-Pi (BesselI[0, 1] + StruveL[0, 1])");
    check_wallis("Exp[Cos[x]]", "0", "Pi", "Pi BesselI[0, 1]");
    check_wallis("Exp[Cos[x]]", "0", "2 Pi", "2 Pi BesselI[0, 1]");
    check_wallis("Exp[Cos[x]]", "0", "Pi/2", "Pi (BesselI[0, 1] + StruveL[0, 1])/2");
    check_wallis("Exp[Cos[x]]", "-Pi/2", "Pi/2", "Pi (BesselI[0, 1] + StruveL[0, 1])");
    check_wallis("Exp[2 Sin[x] + 3]", "0", "Pi", "E^3 Pi (BesselI[0, 2] + StruveL[0, 2])");
}

/* Symbolic coefficients: DLMF 10.32.1-2, 11.5.4 */
static void test_symbolic(void) {
    check_wallis("Exp[z Sin[x]]", "0", "Pi", "Pi (BesselI[0, z] + StruveL[0, z])");
    check_wallis("Exp[z Cos[x]]", "0", "Pi", "Pi BesselI[0, z]");
    check_wallis("Exp[z Sin[x]]", "0", "3 Pi/2", "Pi (3 BesselI[0, z] + StruveL[0, z])/2");
    check_wallis("Exp[-z Cos[x]]", "0", "Pi/2", "Pi (BesselI[0, z] - StruveL[0, z])/2");
    check_wallis("Cosh[z Sin[x]]", "0", "Pi", "Pi BesselI[0, z]");
    check_wallis("Sinh[z Sin[x]]", "0", "Pi", "Pi StruveL[0, z]");
    check_wallis("Sinh[z Cos[x]]", "0", "Pi/2", "Pi StruveL[0, z]/2");
}

/* Circular kernels: BesselJ and StruveH, from the 1F2 at -z^2/4
 * (DLMF 10.9.1, 11.5.2), and Bessel's integral 10.9.2 */
static void test_circular(void) {
    check_wallis("Cos[z Sin[x]]", "0", "Pi", "Pi BesselJ[0, z]");
    check_wallis("Sin[z Sin[x]]", "0", "Pi", "Pi StruveH[0, z]");
    check_wallis("Cos[z Sin[x]]", "0", "Pi/2", "Pi BesselJ[0, z]/2");
    check_wallis("Sin[z Cos[x]]", "0", "Pi/2", "Pi StruveH[0, z]/2");
    check_wallis("Exp[I z Sin[x]]", "0", "2 Pi", "2 Pi BesselJ[0, z]");
    check_wallis("Cos[2 x - z Sin[x]]", "0", "Pi", "Pi BesselJ[2, z]");
    check_wallis("Cos[3 x - z Sin[x]]", "0", "Pi", "Pi BesselJ[3, z]");
    check_wallis("Sin[x] Sin[z Sin[x]]", "0", "Pi", "Pi BesselJ[1, z]");
    check_wallis("Sin[z Sin[x]]^2", "0", "Pi", "-Pi (-1 + BesselJ[0, 2 z])/2");
}

/* A trigonometric polynomial factor: c-derivatives of the Bessel I and
 * Struve L forms, the Fourier moments Pi I_n(z) (DLMF 10.32.3) */
static void test_polynomial_factor(void) {
    check_wallis("Exp[z Cos[x]] Cos[2 x]", "0", "Pi", "Pi BesselI[2, z]");
    check_wallis("Exp[z Cos[x]] Cos[5 x]", "0", "Pi", "Pi BesselI[5, z]");
    check_wallis("Exp[z Cos[x]] Cos[x]", "0", "Pi", "Pi BesselI[1, z]");
    check_wallis("Exp[z Sin[x]] Sin[x]", "0", "Pi", "2 + Pi BesselI[1, z] + Pi StruveL[1, z]");
    check_wallis("Exp[z Sin[x]] Sin[x]^2", "0", "Pi",
                 "Pi (z BesselI[0, z] - BesselI[1, z] + z StruveL[0, z] - StruveL[1, z])/z");
    check_wallis("Exp[z Sin[x]] (1 + Cos[2 x])", "-Pi/2", "2 Pi",
                 "Pi (5 BesselI[1, z] - StruveL[1, z])/z");
    /* elementary: INT_0^1 E^s (1 - s^2) ds */
    check_wallis("Exp[Sin[x]] Cos[x]^3", "0", "Pi/2", "1");
    /* odd under x -> Pi - x */
    check_wallis("Exp[z Sin[x]] Sin[3 x]^2 Cos[x]", "0", "Pi", "0");
}

/* a Sin[x] + b Cos[x] with both non-zero: a reflection x = theta0 - t over
 * whole periods (DLMF 10.32.1 at Sqrt[a^2 + b^2]) */
static void test_phase(void) {
    check_wallis("Exp[a Sin[x] + b Cos[x]]", "0", "2 Pi", "2 Pi BesselI[0, Sqrt[a^2 + b^2]]");
    check_wallis("Exp[a Sin[x] + b Cos[x]] Sin[x]", "0", "2 Pi",
                 "2 a Pi BesselI[1, Sqrt[a^2 + b^2]]/Sqrt[a^2 + b^2]");
    check_wallis("Exp[a Sin[x] + b Cos[x]] Cos[x]^2", "-Pi", "3 Pi",
                 "4 Pi ((b^2 BesselI[0, Sqrt[a^2 + b^2]])/(a^2 + b^2) + "
                 "((a - b) (a + b) BesselI[1, Sqrt[a^2 + b^2]])/(a^2 + b^2)^(3/2))");
    check_wallis("Cos[a Sin[x] + b Cos[x]]", "0", "2 Pi", "2 Pi BesselJ[0, Sqrt[a^2 + b^2]]");
    /* a product of kernels: complex coefficients a +- I b */
    check_wallis("Exp[a Sin[x]] Cos[b Sin[x]]", "0", "Pi",
                 "Pi (BesselI[0, a - I b] + BesselI[0, a + I b] + StruveL[0, a - I b] + StruveL[0, a + I b])/2");
}

/* Outside the class: the stage declines, it never guesses. */
static void test_declines(void) {
    /* both a and b over part of a period */
    check_eq("WallisSeries`Run[Exp[Sin[x] + Cos[x]], x, 0, Pi]", "$Failed");
    /* an endpoint that is not a multiple of Pi/2 */
    check_eq("WallisSeries`Run[Exp[Sin[x]], x, 0, 1]", "$Failed");
    check_eq("WallisSeries`Run[Exp[Sin[x]], x, 0, Pi/3]", "$Failed");
    /* a non-polynomial trigonometric factor, or another x dependence */
    check_eq("WallisSeries`Run[Exp[Sin[x]] Tan[x], x, 0, Pi]", "$Failed");
    check_eq("WallisSeries`Run[Exp[Sin[x]]/x, x, 0, Pi]", "$Failed");
    check_eq("WallisSeries`Run[Exp[Sin[x]] Sec[x]^2, x, 0, Pi]", "$Failed");
    check_eq("WallisSeries`Run[Exp[x Sin[x]], x, 0, Pi]", "$Failed");
    /* a kernel argument not linear in Sin[x], Cos[x] */
    check_eq("WallisSeries`Run[Exp[Sin[x]^2], x, 0, Pi]", "$Failed");
    check_eq("WallisSeries`Run[Exp[Sin[2 x]], x, 0, Pi]", "$Failed");
    /* a frequency that is not an integer */
    check_eq("WallisSeries`Run[Cos[Sqrt[2] x - z Sin[x]], x, 0, Pi]", "$Failed");
    check_eq("WallisSeries`Run[Cos[x/2 - z Sin[x]], x, 0, Pi]", "$Failed");
    /* the pinned method leaves such integrals alone */
    check_eq("Integrate[Exp[Sin[x]], {x, 0, Pi/3}, Method -> \"WallisSeries\"]",
             "Integrate[E^Sin[x], {x, 0, 1/3 Pi}, Method -> \"WallisSeries\"]");
    check_eq("Integrate[Exp[Sin[x] + Cos[x]], {x, 0, Pi}, Method -> \"WallisSeries\"]",
             "Integrate[E^(Cos[x] + Sin[x]), {x, 0, Pi}, Method -> \"WallisSeries\"]");
}

/* The pinned method gives the same answer as the cascade. */
static void test_pinned(void) {
    check_eq("Integrate`WallisSeries[Exp[Cos[x]] Cos[3 x], {x, 0, 2 Pi}]", "2 Pi BesselI[3, 1]");
    check_eq("Head[Integrate`WallisSeries[Exp[Sin[x]], {x, 0, 1}]]", "Integrate`WallisSeries");
    check_eq("Integrate[Exp[Sin[x]], {x, 0, Pi}, Method -> \"WallisSeries\"]",
             "Pi (BesselI[0, 1] + StruveL[0, 1])");
    check_eq("Integrate[Cos[2 x - z Sin[x]], {x, 0, Pi}, Method -> \"WallisSeries\"]",
             "Pi BesselJ[2, z]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_issue_283);           /* loads the package through the stage */
    TEST(test_symbolic);
    TEST(test_circular);
    TEST(test_polynomial_factor);
    TEST(test_phase);
    TEST(test_declines);
    TEST(test_pinned);

    printf("All Integrate WallisSeries tests passed!\n");
    return 0;
}
