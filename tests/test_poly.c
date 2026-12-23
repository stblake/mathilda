#include "poly.h"
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

void run_test(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* s = expr_to_string_fullform(res);
    if (strcmp(s, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, s);
    }
    ASSERT_MSG(strcmp(s, expected) == 0, "%s: expected %s, got %s", input, expected, s);
    free(s);
    expr_free(res);
    expr_free(e);
}

void test_polynomialq_basic() {
    run_test("PolynomialQ[x, {x}]", "True");
    run_test("PolynomialQ[a + b, x]", "True");
    run_test("PolynomialQ[x^3 - 2x/y + 3x z, x]", "True");
    run_test("PolynomialQ[x^3 - 2x/y + 3x z, y]", "False");
    run_test("PolynomialQ[x^2 + a x y^2 - b Sin[c], {x, y}]", "True");
}

void test_polynomialq_advanced() {
    run_test("PolynomialQ[f[a] + f[a]^2, f[a]]", "True");
    run_test("PolynomialQ[x + 1/2, x]", "True");
    run_test("PolynomialQ[x + I, x]", "True");
    run_test("PolynomialQ[x^2.0, x]", "False");
    run_test("PolynomialQ[Sqrt[x], x]", "False");
    run_test("PolynomialQ[1/x, x]", "False");
    run_test("PolynomialQ[x, x^2]", "False");
}

void test_variables() {
    run_test("Variables[(x+y)^2+3z^2-y z+7]", "List[x, y, z]");
    run_test("Variables[{x^2-a y,y^2-b z,z^2-c x}]", "List[a, b, c, x, y, z]");
    run_test("Variables[(a-b)/(x+y)-2/z]", "List[a, b, x, y, z]");
    run_test("Variables[Sqrt[x+y-z^2]+(-2 t)^(2/3)]", "List[t, x, y, z]");
    run_test("Variables[Sin[x]+Cos[x]]", "List[Cos[x], Sin[x]]");
    run_test("Variables[E^x]", "List[]");
}

void test_level() {
    run_test("Level[a+f[x,y^n], {-1}]", "List[a, x, y, n]");
    run_test("Level[a+f[x,y^n], 2]", "List[a, x, Power[y, n], f[x, Power[y, n]]]");
    run_test("Level[a+f[x,y^n], {0, Infinity}]", "List[a, x, y, n, Power[y, n], f[x, Power[y, n]], Plus[a, f[x, Power[y, n]]]]");
    run_test("Level[{{{{a}}}}, 3]", "List[List[a], List[List[a]], List[List[List[a]]]]");
    run_test("Level[{{{{a}}}}, -2]", "List[List[a], List[List[a]], List[List[List[a]]]]");
    run_test("Level[h0[h1[h2[h3[a]]]], {0, -1}]", "List[a, h3[a], h2[h3[a]], h1[h2[h3[a]]], h0[h1[h2[h3[a]]]]]");
    run_test("Level[x^2+y^3, {1}, Heads->True]", "List[Plus, Power[x, 2], Power[y, 3]]");
    run_test("Level[x^2+y^3, 3, Heads->True]", "List[Plus, Power, x, 2, Power[x, 2], Power, y, 3, Power[y, 3]]");
}

/* A number is not a variable: Coefficient[expr, 1] is Coefficient::ivar and
 * stays unevaluated (the constant term is Coefficient[expr, x, 0]); symbolic
 * constants are forms; a number factor of a term never merges with a radical
 * of the same base.  Expected values are the reference's. */
void test_coefficient_numeric_form() {
    run_test("Quiet[Coefficient[2.05 + 0.29 x^2, 1]]", "Coefficient[Plus[2.05, Times[0.29, Power[x, 2]]], 1]");
    run_test("Quiet[Coefficient[(1 + x)^2, 1]]", "Coefficient[Power[Plus[1, x], 2], 1]");
    run_test("Quiet[Coefficient[3 + 2 x, 2]]", "Coefficient[Plus[3, Times[2, x]], 2]");
    run_test("Quiet[Coefficient[a + b x, 1/2]]", "Coefficient[Plus[a, Times[b, x]], Rational[1, 2]]");
    run_test("Quiet[Coefficient[a + b x, I]]", "Coefficient[Plus[a, Times[b, x]], Complex[0, 1]]");
    run_test("Quiet[Coefficient[3 + x, 1, 0]]", "Coefficient[Plus[3, x], 1, 0]");
    run_test("Check[Coefficient[a + b x, 2], \"msg\"]", "\"msg\"");
    run_test("Coefficient[2.05 + 0.29 x^2, x, 0]", "2.05");
    run_test("Coefficient[a + 3 Pi + Pi x, Pi]", "Plus[3, x]");
    run_test("Coefficient[a + b E, E]", "b");
    run_test("Coefficient[a + 2 Sqrt[2], Sqrt[2]]", "2");
    run_test("Coefficient[x + 2 Sqrt[2] x^2, Sqrt[2]]", "Times[2, Power[x, 2]]");
    run_test("Coefficient[a + 3 Sqrt[5] + Sqrt[5] x, Sqrt[5]]", "Plus[3, x]");
    run_test("Coefficient[6 x y + 2 x, x]", "Plus[2, Times[6, y]]");
    run_test("Coefficient[-3 x^2 + 1/2 x, x, 2]", "-3");
}

void test_expand_coeff() {
    run_test("Expand[(x+1)^3]", "Plus[1, Times[3, x], Times[3, Power[x, 2]], Power[x, 3]]");
    run_test("Coefficient[(x+1)^3, x, 2]", "3");
    run_test("Coefficient[a x + b y + c, x]", "a");
    run_test("Coefficient[a x^3 + b x^2 + c x + d, x, 2]", "b");
    run_test("Coefficient[(x+2)^2 + (x+3)^3, x, 0]", "31");
    run_test("Coefficient[x^s x, x^s]", "x");
    run_test("Coefficient[x^s x^t, x^s]", "Power[x, t]");
    run_test("Coefficient[(x+y)^4, x y^3]", "4");
    /* A symbolic exponent stays unevaluated (was silently n = 1; A15b). */
    run_test("Coefficient[t + 2 t^2, t, i]", "Coefficient[Plus[t, Times[2, Power[t, 2]]], t, i]");
    run_test("Sum[Coefficient[t + 2 t^2, t, i] t^i, {i, 0, 1}]", "t");
}

void test_polynomialgcd() {
    /* GCDs come back expanded (the FLINT fmpq_mpoly primitive, used unconditionally
     * — no degree gate), which is WL-faithful; integer content is preserved. */
    run_test("PolynomialGCD[(1+x)^2(2+x)(4+x), (1+x)(2+x)(3+x)]", "Plus[2, Times[3, x], Power[x, 2]]");
    run_test("PolynomialGCD[(x+y)^2(y+z), (x+y)(y+z)^3]", "Plus[Times[x, y], Power[y, 2], Times[x, z], Times[y, z]]");
    run_test("PolynomialGCD[x^2+4x+4, x^2+2x+1]", "1");
    run_test("PolynomialGCD[x^4-4, x^4+4 x^2+4]", "Plus[2, Power[x, 2]]");
    run_test("PolynomialGCD[x^2+2 x y+y^2, x^3+y^3]", "Plus[x, y]");
    run_test("PolynomialGCD[x^2-1, x^3-1, x^4-1, x^5-1, x^6-1, x^7-1]", "Plus[-1, x]");
    run_test("PolynomialGCD[x^2+1, x^3+3I x^2-3x-I]", "Plus[Complex[0, 1], x]");
    /* Rational-function coefficients (RISCH_AUDIT_A4.md): a polynomial in the GCD
     * variable whose coefficients are rational functions of the other variables —
     * produced by the recursive Risch tower field integrator.  A denominator is a
     * unit in the fraction field, so it does not change the polynomial GCD; these
     * formerly returned unevaluated. */
    run_test("PolynomialGCD[(2 t^2 - 1)/x, t]", "1");
    run_test("PolynomialGCD[t^2, 2 t/x]", "t");
    run_test("PolynomialGCD[(t^2 - 1)/x, (t - 1)/x^2]", "Plus[-1, t]");
    run_test("PolynomialGCD[(x + y)/z, (x^2 - y^2)/z^2]", "Plus[x, y]");
    run_test("PolynomialGCD[6, 4]", "2");             /* numeric denominators unaffected */
    /* One FLINT context over all the arguments (ratfun_gcd.inc): any arity,
     * the content gcd of rationals, zeros, and the generators Together uses --
     * E^(2x) and E^x share E^x, which the classical path could not see. */
    run_test("PolynomialGCD[x/2 + 1/2, x/3 + 1/3]", "Plus[Rational[1, 6], Times[Rational[1, 6], x]]");
    run_test("PolynomialGCD[6 x^2 y, 4 x y^3, 10 x^3 y^2]", "Times[2, x, y]");
    run_test("PolynomialGCD[E^(2 x) - 1, E^x - 1]", "Plus[-1, Power[E, x]]");
    run_test("PolynomialGCD[Log[x]^2 - 1, Log[x] + 1]", "Plus[1, Log[x]]");
    run_test("PolynomialGCD[x^2 + y^2, 0]", "Plus[Power[x, 2], Power[y, 2]]");
    run_test("PolynomialGCD[0, 0]", "0");
    run_test("PolynomialGCD[(x+1)^3 (y-2), (x+1)^2 (y-2)^2, Expand[(x+1) (y-2) (x+y)]]",
             "Plus[-2, Times[-2, x], y, Times[x, y]]");
}

void test_polynomiallcm() {
    run_test("PolynomialLCM[(1+x)^2(2+x)(4+x), (1+x)(2+x)(3+x)]", "Times[Power[Plus[1, x], 2], Plus[2, x], Plus[3, x], Plus[4, x]]");
    run_test("PolynomialLCM[(1+x)^2, (1+x)(2+x), (3+x)]", "Times[Power[Plus[1, x], 2], Plus[2, x], Plus[3, x]]");
    run_test("PolynomialLCM[(1+x)^2(2+y), (1+x)(2+y)(x+y)]", "Times[Power[Plus[1, x], 2], Plus[2, y], Plus[x, y]]");
    run_test("PolynomialLCM[x^4-4, x^4+4 x^2+4]", "Times[Plus[-2, Power[x, 2]], Plus[4, Times[4, Power[x, 2]], Power[x, 4]]]");
    run_test("PolynomialLCM[x^2+2 x y+y^2, x^3+y^3]", "Times[Plus[x, y], Plus[Power[x, 3], Power[y, 3]]]");
    run_test("PolynomialLCM[x^2-1, x^3-1, x^4-1, x^5-1, x^6-1, x^7-1]", "Times[Plus[1, x], Plus[1, Power[x, 2]], Plus[1, Times[-1, x], Power[x, 2]], Plus[-1, Power[x, 3]], Plus[1, x, Power[x, 2], Power[x, 3], Power[x, 4]], Plus[1, x, Power[x, 2], Power[x, 3], Power[x, 4], Power[x, 5], Power[x, 6]]]");
    run_test("PolynomialLCM[(x-1)(x-2)/(x-4), (x-1)/((x-4)(x-6))]", "Times[Power[Plus[-4, x], -1], Plus[-2, x], Plus[-1, x]]");
    /* the classical fold's shape (the quotient with fewer terms is shown), any
     * arity; an LCM with 0 is 0 (it was the other argument) */
    run_test("PolynomialLCM[2 x + 2, 4 x - 4]", "Times[Plus[1, x], Plus[-4, Times[4, x]]]");
    run_test("PolynomialLCM[6 x^2 y, 4 x y^3]", "Times[12, Power[x, 2], Power[y, 3]]");
    run_test("PolynomialLCM[x^2 - 1, 0]", "0");
    run_test("PolynomialLCM[E^(2 x) - 1, E^x + 1]", "Plus[-1, Power[E, Times[2, x]]]");
    /* coefficients rational in a parameter: LCM(numerators)/GCD(denominators)
     * after Together (they stayed unevaluated) */
    run_test("PolynomialLCM[1, b/a + x^3]", "Plus[b, Times[a, Power[x, 3]]]");
    run_test("PolynomialLCM[x, b/a + x]", "Times[x, Plus[b, Times[a, x]]]");
    run_test("PolynomialLCM[b/a + x, b/a + x]", "Plus[Times[Power[a, -1], b], x]");
    run_test("PolynomialLCM[x^2/a - 1/a, x/b - 1/b]", "Plus[-1, Power[x, 2]]");
    /* a radical of a parameter in a coefficient is an indeterminate of its own
     * (it stayed unevaluated: collect_variables read Sqrt[c] as c) */
    run_test("PolynomialLCM[-3 + 2 Sqrt[c] w, 1]", "Plus[-3, Times[2, Power[c, Rational[1, 2]], w]]");
    run_test("PolynomialLCM[-3 + 2 Sqrt[c] w, w]", "Times[w, Plus[-3, Times[2, Power[c, Rational[1, 2]], w]]]");
    run_test("PolynomialLCM[Sqrt[c] w + 1, (Sqrt[c] w + 1) w]", "Times[w, Plus[1, Times[Power[c, Rational[1, 2]], w]]]");
}

void test_polynomial_div_rem() {
    run_test("PolynomialQuotient[x^4+2x+1, x^2+1, x]", "Plus[-1, Power[x, 2]]");
    run_test("PolynomialQuotient[x^2, x+a, x]", "Plus[Times[-1, a], x]");
    run_test("PolynomialQuotient[x^2+2x+1, x^3, x]", "0");
    run_test("PolynomialQuotient[x^2+x+1, 2x+1, x]", "Plus[Rational[1, 4], Times[Rational[1, 2], x]]");
    run_test("PolynomialQuotient[x^2+ b x+1, a x+1, x]", "Plus[Times[-1, Power[a, -2]], Times[Power[a, -1], b], Times[Power[a, -1], x]]");
    
    run_test("PolynomialRemainder[x^4+2x+1, x^2+1, x]", "Plus[2, Times[2, x]]");
    run_test("PolynomialRemainder[x^2+2x+1, x+1, x]", "0");
    run_test("PolynomialRemainder[x^3, a x+b, x]", "Times[-1, Power[a, -3], Power[b, 3]]");
    run_test("PolynomialRemainder[x^2+x+1, 2x+1, x]", "Rational[3, 4]");
    run_test("PolynomialRemainder[x^2+ b x+1, a x+1, x]", "Plus[1, Power[a, -2], Times[-1, Power[a, -1], b]]");

    /* Radical (algebraic-number) coefficients: the symbolic-q_coeff branch
     * subtracts coefficient-wise so the leading term cancels via the field
     * relation Sqrt[2] Sqrt[3] = Sqrt[6]. The old whole-polynomial
     * Together/Cancel path is blind to such relations over a radical tower
     * and spins forever (the IntRationalLogPart hang). */
    run_test("PolynomialRemainder[x^2 - Sqrt[6], Sqrt[2] x - Sqrt[3], x]",
             "Plus[Rational[3, 2], Times[-1, Power[6, Rational[1, 2]]]]");
    run_test("PolynomialRemainder[x^2 - (Sqrt[2]+Sqrt[3]) x + Sqrt[6], x - Sqrt[2], x]", "0");
}

/* A rational leading coefficient over numeric coefficients (radicals, I,
 * Root objects, also in denominators): the coefficient-wise step combines like
 * terms and zero-tests each coefficient exactly in the number field of the
 * atoms.  It used to run Together + Cancel on every coefficient of every
 * step, multiplying the algebraic denominators out each time: the
 * Root-rational case below took > 20 s (a goursat PolynomialRemainder of
 * LeafCount 2724 did not finish in 60 s); it is now milliseconds.  Answers
 * verified by the defining identity p == Q q + R. */
void test_polynomial_div_rem_algebraic() {
    /* timing gate: 5 s, against > 20 s before */
    run_test("TimeConstrained[Module[{r = Root[-1 - 4 #1 + #1^3 &, 1], dd, nn, qr, v},"
             " dd = Sum[(k^2 + k r + r^2)/(16256 + 129032 r + 256032 r^2 + k) m^k, {k, 0, 12}];"
             " nn = m^6 + 3 m^4 - 2 m + 7;"
             " qr = PolynomialQuotientRemainder[dd, nn, m];"
             " v = N[r, 120];"
             " {Exponent[qr[[1]], m], Exponent[qr[[2]], m],"
             "  qr === {PolynomialQuotient[dd, nn, m], PolynomialRemainder[dd, nn, m]},"
             "  Abs[(dd - qr[[1]] nn - qr[[2]]) /. {m -> 3/7, r -> v}] < 10^-100}], 5, $timedout]",
             "List[6, 5, True, True]");
    /* exact small cases */
    run_test("Module[{p = y^4, q = y^2 - Sqrt[2] y + 1/(1 + Sqrt[3]), r},"
             " r = PolynomialRemainder[p, q, y];"
             " {Exponent[r, y], RootReduce[Expand[p - PolynomialQuotient[p, q, y] q - r]]}]",
             "List[1, 0]");
    run_test("PolynomialQuotientRemainder[y^3 + I, y - I, y]",
             "List[Plus[-1, Times[Complex[0, 1], y], Power[y, 2]], 0]");
    run_test("PolynomialQuotient[y^2 + 1, y - Sqrt[2], y]",
             "Plus[Power[2, Rational[1, 2]], y]");
    /* an exact multiple has remainder 0: a zero-equivalent coefficient is
     * recognised by the field test, not left behind by Expand */
    run_test("PolynomialRemainder[Expand[(y - Sqrt[2]) (y + 1/(1 + Sqrt[2]))], y - Sqrt[2], y]", "0");
    run_test("Module[{r = Root[#^3 - # - 1 &, 1]}, PolynomialRemainder["
             "Expand[(y^2 - r y + 2) (y^3 + 1/(r^2 + 1) y + r)], y^2 - r y + 2, y]]", "0");
    /* a free parameter or an inexact coefficient: Together + Cancel, as before */
    run_test("PolynomialRemainder[y^3 + a, y - Sqrt[2], y]",
             "Plus[Times[2, Power[2, Rational[1, 2]]], a]");
    run_test("PolynomialRemainder[y^2 + 1., y - Sqrt[2], y]", "3.0");
}

void test_collect() {
    run_test("Collect[b x^2+5x+7x^2+9a x+2, x]", "Plus[2, Times[Plus[5, Times[9, a]], x], Times[Plus[7, b], Power[x, 2]]]");
    run_test("Collect[a x+b y+c x+d y, x]", "Plus[Times[Plus[a, c], x], Times[b, y], Times[d, y]]");
    run_test("Collect[a x+b y+c x+d y, y]", "Plus[Times[a, x], Times[c, x], Times[Plus[b, d], y]]");
    run_test("Collect[(1+a+x)^3, x]", "Plus[1, Times[3, a], Times[3, Power[a, 2]], Power[a, 3], Times[Plus[3, Times[6, a], Times[3, Power[a, 2]]], x], Times[Plus[3, Times[3, a]], Power[x, 2]], Power[x, 3]]");
    run_test("Collect[a x^4+b x^4+2a^2 x-3b x+x-7, x]", "Plus[-7, Times[Plus[1, Times[2, Power[a, 2]], Times[-3, b]], x], Times[Plus[a, b], Power[x, 4]]]");
    run_test("Collect[a Sqrt[x]+Sqrt[x]+x^(2/3)-c x+3x-2b x^(2/3)+5, x]", "Plus[5, Times[Plus[1, a], Power[x, Rational[1, 2]]], Times[Plus[1, Times[-2, b]], Power[x, Rational[2, 3]]], Times[Plus[3, Times[-1, c]], x]]");
    run_test("Collect[(x y+x z+y z+x+y)^3, {x,y}]", "Plus[Times[Power[y, 3], Plus[1, Times[3, z], Times[3, Power[z, 2]], Power[z, 3]]], Times[Power[x, 3], Plus[1, Power[y, 3], Times[3, z], Times[3, Power[z, 2]], Power[z, 3], Times[Power[y, 2], Plus[3, Times[3, z]]], Times[y, Plus[3, Times[6, z], Times[3, Power[z, 2]]]]]], Times[Power[x, 2], Plus[Times[Power[y, 3], Plus[3, Times[3, z]]], Times[Power[y, 2], Plus[6, Times[12, z], Times[6, Power[z, 2]]]], Times[y, Plus[3, Times[9, z], Times[9, Power[z, 2]], Times[3, Power[z, 3]]]]]], Times[x, Plus[Times[Power[y, 3], Plus[3, Times[6, z], Times[3, Power[z, 2]]]], Times[Power[y, 2], Plus[3, Times[9, z], Times[9, Power[z, 2]], Times[3, Power[z, 3]]]]]]]");
    run_test("Collect[(1-x-(1+a)^2 x^2)^2, x]", "Plus[1, Times[-2, x], Times[Plus[1, Times[-2, Power[Plus[1, a], 2]]], Power[x, 2]], Times[2, Power[Plus[1, a], 2], Power[x, 3]], Times[Power[Plus[1, a], 4], Power[x, 4]]]");
}

void test_coefficientlist() {
    run_test("CoefficientList[1 + 6 x - x^4, x]", "List[1, 6, 0, 0, -1]");
    run_test("CoefficientList[(1 + x)^10, x]", "List[1, 10, 45, 120, 210, 252, 210, 120, 45, 10, 1]");
    run_test("CoefficientList[1 + a x^2 + b x y + c y^2, {x, y}]", "List[List[1, 0, c], List[0, b, 0], List[a, 0, 0]]");
    run_test("CoefficientList[(2 x + 3)^5, x]", "List[243, 810, 1080, 720, 240, 32]");
    run_test("CoefficientList[a x^4 + b x^3 + c x^2 + d x + e, x]", "List[e, d, c, b, a]");
    run_test("CoefficientList[(3 x + 4 y + 1)^3, {x, y}]", "List[List[1, 12, 48, 64], List[9, 72, 144, 0], List[27, 108, 0, 0], List[27, 0, 0, 0]]");
    run_test("CoefficientList[(x + y + z + 1) (2 x + 3 y^2 + 4 z^3 + 5), {x, y, z}]", "List[List[List[5, 5, 0, 4, 4], List[5, 0, 0, 4, 0], List[3, 3, 0, 0, 0], List[3, 0, 0, 0, 0]], List[List[7, 2, 0, 4, 0], List[2, 0, 0, 0, 0], List[3, 0, 0, 0, 0], List[0, 0, 0, 0, 0]], List[List[2, 0, 0, 0, 0], List[0, 0, 0, 0, 0], List[0, 0, 0, 0, 0], List[0, 0, 0, 0, 0]]]");
}

void test_decompose() {
    run_test("Decompose[x^2 + 1, x]", "List[Plus[1, Power[x, 2]]]");   /* no linear component (audit Decompose#1) */
    run_test("Decompose[x^4 + x^2, x]", "List[Plus[x, Power[x, 2]], Power[x, 2]]");
    run_test("Decompose[(x + x^2)^2, x]", "List[Power[x, 2], Plus[x, Power[x, 2]]]");
    run_test("Decompose[(x^2 + x)^4 + 1, x]", "List[Plus[1, Power[x, 2]], Power[x, 2], Plus[x, Power[x, 2]]]");   /* x^4 split (Decompose#2) */
    run_test("Decompose[(x^2 + 1)^4 + 3, x]", "List[Plus[4, Times[2, x], Power[x, 2]], Plus[Times[2, x], Power[x, 2]], Power[x, 2]]");
    run_test("Decompose[2 x + 1, x]", "List[Plus[1, Times[2, x]]]");
    run_test("Decompose[(a x^3 + 1)^2 + b, x]", "List[Plus[1, b, Times[2, a, x], Times[Power[a, 2], Power[x, 2]]], Power[x, 3]]");
}

void test_hornerform() {
    run_test("HornerForm[11 x^3 - 4 x^2 + 7 x + 2]", "Plus[2, Times[x, Plus[7, Times[x, Plus[-4, Times[11, x]]]]]]");
    run_test("HornerForm[a + b x + c x^2, x]", "Plus[a, Times[x, Plus[b, Times[c, x]]]]");
    run_test("HornerForm[(11 x^3 - 4 x^2 + 7 x + 2)/(x^2 - 3 x + 1)]", "Times[Power[Plus[1, Times[Plus[-3, x], x]], -1], Plus[2, Times[x, Plus[7, Times[x, Plus[-4, Times[11, x]]]]]]]");
    run_test("HornerForm[x y + 2 x^2 y + 2 x y^2 + 4 x^2 y^2, {x, y}]", "Times[x, Plus[Times[y, Plus[1, Times[2, y]]], Times[x, y, Plus[2, Times[4, y]]]]]");
    run_test("HornerForm[x y + 2 x^2 y + 2 x y^2 + 4 x^2 y^2, {y, x}]", "Times[y, Plus[Times[x, Plus[1, Times[2, x]]], Times[x, Plus[2, Times[4, x]], y]]]");
}

void test_resultant() {
    // run_test("Resultant[(x-a)(x-b),(x-c)(x-d)(x-e),x]", ...); 
    // The explicit Mathematica string given was: -(b-c) (-a+c) (b-d) (-a+d) (b-e) (-a+e).
    // Due to Expand/Sort we just test Resultant correctness on expanded output.
    
    // Let's use simple numeric tests to verify Resultant correctness exactly.
    run_test("Resultant[x^2 - 2 x + 7, x^3 - x + 5, x]", "265");
    run_test("Resultant[x^3 - 5 x^2 - 7 x + 3, x^3 - 8 x^2 + 9 x - 11, x]", "-10321");
    run_test("Resultant[x^3 - 5 x^2 - 7 x + 14, x^3 - 8 x^2 + 9 x + 58, x]", "0");
    run_test("Resultant[a x + b, c x + d, x]", "Plus[Times[-1, b, c], Times[a, d]]");
    run_test("Resultant[a, b, x]", "1");
    run_test("Resultant[a x + b, c, x]", "c");
    run_test("Resultant[a, b x + c, x]", "a");
}

void test_discriminant() {
    run_test("Discriminant[a x^2 + b x + c, x]", "Plus[Power[b, 2], Times[-4, a, c]]");
    run_test("Discriminant[5 x^4 - 3 x + 9, x]", "23273325");
    run_test("Discriminant[(x-1)(x-2)(x-3), x]", "4");
    run_test("Discriminant[(x-1)(x-2)(x-1), x]", "0");
    /* A7: discriminant of a linear (or constant) polynomial is 1, not 0. */
    run_test("Discriminant[z, z]", "1");
    run_test("Discriminant[2 z + 3, z]", "1");
    run_test("Discriminant[a x + b, x]", "1");
}

/* A2/A3: PolynomialQuotient/Remainder/QuotientRemainder and
 * PolynomialExtendedGCD over F_p via `Modulus -> p` (FLINT nmod_poly fast path,
 * classical fallback). Previously the div/rem heads returned unevaluated and
 * ExtendedGCD ignored the modulus for inputs coprime over Q. */
void test_polynomial_modulus() {
    run_test("PolynomialQuotient[x^3 + 2, x + 1, x, Modulus -> 7]",
             "Plus[1, Times[6, x], Power[x, 2]]");
    run_test("PolynomialRemainder[x^3 + 2, x + 1, x, Modulus -> 7]", "1");
    run_test("PolynomialQuotientRemainder[x^3 + 2, x + 1, x, Modulus -> 7]",
             "List[Plus[1, Times[6, x], Power[x, 2]], 1]");
    /* Non-monic divisor (leading coeff invertible mod 7). */
    run_test("PolynomialQuotient[x^2 + 1, 2 x + 1, x, Modulus -> 7]",
             "Plus[5, Times[4, x]]");
    /* A2: coprime over Q, but a common factor (x-1) mod 7 -> gcd x+6. */
    run_test("PolynomialExtendedGCD[x^2 + 5 x + 1, x^2 + 6 x, x, Modulus -> 7]",
             "List[Plus[6, x], List[6, 1]]");
    /* Monic case preserved. */
    run_test("PolynomialExtendedGCD[x^2 + x + 1, x + 1, x, Modulus -> 2]",
             "List[1, List[1, x]]");
}

void test_polynomialextendedgcd() {
    run_test("PolynomialExtendedGCD[2x^5-2x, (x^2-1)^2, x]", "List[Plus[-1, Power[x, 2]], List[Times[Rational[1, 4], x], Times[Rational[1, 2], Plus[-2, Times[-1, Power[x, 2]]]]]]");
    run_test("PolynomialExtendedGCD[a (x+b)^2, (x+a)(x+b), x]", "List[Plus[b, x], List[Times[-1, Power[Plus[Power[a, 2], Times[-1, a, b]], -1]], Power[Plus[a, Times[-1, b]], -1]]]");
    run_test("PolynomialExtendedGCD[(x-1)(x-2)^2, (x-1)(x^2-3), x]", "List[Plus[-1, x], List[Plus[7, Times[4, x]], Plus[9, Times[-4, x]]]]");
    run_test("PolynomialExtendedGCD[x^2+x+1, x+1, x, Modulus -> 2]", "List[1, List[1, x]]");
}

void test_power_simplification() {
    run_test("Power[Rational[1, 4], -1]", "4");
    run_test("Power[Rational[1, 4], -2]", "16");
    run_test("Power[Rational[2, 3], 2]", "Rational[4, 9]");
    run_test("Power[Rational[2, 3], -2]", "Rational[9, 4]");
}

void test_bigint_poly() {
    run_test("PolynomialGCD[104857600000000000000000000 (x^2 - 1), 104857600000000000000000000 (x^3 - 1)]", "Plus[-104857600000000000000000000, Times[104857600000000000000000000, x]]");
    run_test("PolynomialQuotient[104857600000000000000000000 x^2 - 104857600000000000000000000, 104857600000000000000000000 x - 104857600000000000000000000, x]", "Plus[1, x]");
    run_test("PolynomialRemainder[104857600000000000000000000 x^2 - 104857600000000000000000000, x - 1, x]", "0");
}

/* Compound variables (x[i], Pair[...]) are opaque generators for the GCD, as
 * symbols are; the classical fallback used to answer 1 on this size, and
 * Cancel/Together left the fraction uncancelled (FeynCalc's FCFeynmanPrepare
 * stalled on the bloated result). Expected values are the reference's. */
void test_polynomialgcd_compound_variables() {
    const char* p1 = "Expand[(x[3]+x[6]+x[8]+x[9]) (a x[1] x[2] x[3] + a x[1] x[3] x[4] + a x[2] x[3] x[4] + a x[1] x[3] x[5] + 2 x[2] x[3] x[5])]";
    char buf[1024];
    snprintf(buf, sizeof buf, "PolynomialGCD[%s, x[3]+x[6]+x[8]+x[9]]", p1);
    run_test(buf, "Plus[x[3], x[6], x[8], x[9]]");
    snprintf(buf, sizeof buf, "Cancel[%s/(x[3]+x[6]+x[8]+x[9])]", p1);
    run_test(buf, "Plus[Times[a, x[1], x[2], x[3]], Times[a, x[1], x[3], x[4]], Times[a, x[2], x[3], x[4]], "
                  "Times[a, x[1], x[3], x[5]], Times[2, x[2], x[3], x[5]]]");
    run_test("PolynomialGCD[Expand[(Pair[p, q] + m^2) (Pair[p, p] - 1)], Expand[(Pair[p, q] + m^2) (Pair[p, p] + 1)]]",
             "Plus[Power[m, 2], Pair[p, q]]");
}

/* `cofactor_is_unit`: g is a non-trivial gcd equal to `d` up to a nonzero
 * constant -- Exponent[g, x] is `deg` and d/g takes one value at two rational
 * points (checked to 30 digits), so g is d times a unit of K. */
static void check_gcd_is_unit_multiple(const char* setup, const char* gcd_call,
                                       const char* d, int deg) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{g}, %s; g = %s; "
             "Exponent[g, x] == %d && "
             "Abs[N[(%s)/g /. x -> 1/3, 40] - N[(%s)/g /. x -> 7/5, 40]] < 10^-30]",
             setup, gcd_call, deg, d, d);
    run_test(buf, "True");
}

/* Coefficients with RELATED algebraic atoms (tasks/polygcd_together_deficiencies
 * D1).  After Expand the operands mix q = Sqrt[3/4 - 1/Sqrt[2]], q^3, the
 * unexpanded (3/4 - 1/Sqrt[2])^2 and Sqrt[2] -- atoms tied by relations an
 * indeterminate model does not know (q denests to 1/Sqrt[2] - 1/2), so the
 * common factor was invisible and the gcd came back 1.  Now the dependent atoms
 * are mapped into one number field and the gcd is computed (and certified)
 * there.  Guards below pin that one-level radicals, a single nested atom and
 * rational inputs keep their existing answers. */
void test_polynomialgcd_dependent_algebraic_atoms() {
    const char* D1 = "q = Sqrt[3/4 - 1/Sqrt[2]]; d1 = 7 + 5 Sqrt[2] - 4 x q; "
                     "d2 = 3 - Sqrt[2] x + q^3";
    /* the documented case, default and Extension -> Automatic */
    check_gcd_is_unit_multiple(D1, "PolynomialGCD[Expand[d1 d2], Expand[d1^2]]", "d1", 1);
    check_gcd_is_unit_multiple(D1,
        "PolynomialGCD[Expand[d1 d2], Expand[d1^2], Extension -> Automatic]", "d1", 1);
    run_test("Module[{q = Sqrt[3/4 - 1/Sqrt[2]], d1, d2}, d1 = 7 + 5 Sqrt[2] - 4 x q; "
             "d2 = 3 - Sqrt[2] x + q^3; PolynomialGCD[Expand[d1 d2], Expand[d1^2]]]",
             "Plus[Rational[-17, 2], Times[-6, Power[2, Rational[1, 2]]], x]");
    /* powers q, q^3 of one radical, mixed */
    check_gcd_is_unit_multiple("q = Sqrt[3/4 - 1/Sqrt[2]]",
        "PolynomialGCD[Expand[(x - q^3) (x - q)], Expand[(x - q^3) (x + 1)]]", "x - q^3", 1);
    /* another denestable nested radical: Sqrt[3 + 2 Sqrt[2]] = 1 + Sqrt[2] */
    check_gcd_is_unit_multiple("r = Sqrt[3 + 2 Sqrt[2]]",
        "PolynomialGCD[Expand[(x - r^3 + Sqrt[2]) (x + r)], Expand[(x - r^3 + Sqrt[2])^2]]",
        "x - r^3 + Sqrt[2]", 1);
    /* a NON-denestable nested radical s = Sqrt[1 + Sqrt[2]] (degree 4) with a
     * planted common factor, the cofactors bringing in s^3 and Sqrt[2] */
    check_gcd_is_unit_multiple("s = Sqrt[1 + Sqrt[2]]",
        "PolynomialGCD[Expand[(x - s^3) (x - 3)], Expand[(x - s^3) (x + s)]]", "x - s^3", 1);
    check_gcd_is_unit_multiple("s = Sqrt[1 + Sqrt[2]]",
        "PolynomialGCD[Expand[(x^2 + s x + Sqrt[2]) (x - 3)], Expand[(x^2 + s x + Sqrt[2]) (x + s)]]",
        "x^2 + s x + Sqrt[2]", 2);
    /* coprime over the field: the certified answer is 1 */
    run_test("Module[{s = Sqrt[1 + Sqrt[2]]}, "
             "PolynomialGCD[Expand[(x - s^3) (x - 3)], Expand[(x + s^3) (x + s)]]]", "1");
    /* guards: unchanged answers */
    run_test("PolynomialGCD[Expand[(x - Sqrt[2]) (x + 3)], Expand[(x - Sqrt[2]) (x + 5)]]",
             "Plus[Times[-1, Power[2, Rational[1, 2]]], x]");
    run_test("PolynomialGCD[Expand[(x - Sqrt[3 - Sqrt[2]]) (x + 1)], Expand[(x - Sqrt[3 - Sqrt[2]]) (x + 2)]]",
             "Plus[Times[-1, Power[Plus[3, Times[-1, Power[2, Rational[1, 2]]]], Rational[1, 2]]], x]");
    run_test("PolynomialGCD[x^2 - 2^(2/3), x - 2^(1/3)]",
             "Plus[Times[-1, Power[2, Rational[1, 3]]], x]");
    run_test("PolynomialGCD[Expand[(x + 1)^3 (x - 2)], Expand[(x + 1)^2 (x + 5)]]",
             "Plus[1, Times[2, x], Power[x, 2]]");
    run_test("PolynomialGCD[x^2 - 1, x^3 - 1, x^4 - 1]", "Plus[-1, x]");
}

/* Powers with a symbolic exponent are polynomial generators: b^(n + k t) is
 * b^n (b^t)^k (expected values are the reference's). FeynCalc's FactorList2
 * reads FactorList's split. */
void test_exponent_generators() {
    run_test("Variables[x^(1+e) + x^(2+e)]", "List[x, Power[x, e]]");
    run_test("{Variables[x^(2 e)], Variables[x^(-e)], Variables[x^(a e)], Variables[x^(e+f)]}",
             "List[List[Power[x, e]], List[Power[x, e]], List[Power[x, Times[a, e]]], List[Power[x, e], Power[x, f]]]");
    run_test("{Variables[x^(1/2+e)], Variables[2^(1+x)], Variables[x^(1+e/2)]}",
             "List[List[x, Power[x, e]], List[], List[x, Power[x, Times[Rational[1, 2], e]]]]");
    run_test("FactorList[(x+y)^(-3+3e)]",
             "List[List[1, 1], List[Power[Plus[x, y], e], 3], List[Plus[x, y], -3]]");
    run_test("FactorList[(x+y)^(2e)]", "List[List[1, 1], List[Power[Plus[x, y], e], 2]]");
    run_test("FactorList[x^(2+e) - x^e]",
             "List[List[1, 1], List[Power[x, e], 1], List[Plus[-1, x], 1], List[Plus[1, x], 1]]");
    run_test("FactorList[x^(1+e) y^(2-e)]",
             "List[List[1, 1], List[Power[x, e], 1], List[Power[y, e], -1], List[x, 1], List[y, 2]]");
    run_test("FactorList[(x^2 y + x^2 z)^(1-2e)]",
             "List[List[1, 1], List[Power[Plus[Times[Power[x, 2], y], Times[Power[x, 2], z]], e], -2], "
             "List[x, 2], List[Plus[y, z], 1]]");
    run_test("FactorList[2^(1+e) + 2^(2+e) x]", "List[List[2, 1], List[Power[2, e], 1], List[Plus[1, Times[2, x]], 1]]");
    run_test("Factor[x^(2+e) - x^e]", "Times[Plus[-1, x], Power[x, e], Plus[1, x]]");
    run_test("Factor[x^(1+e) + x^(2+e)]", "Times[Power[x, Plus[1, e]], Plus[1, x]]");
    run_test("Factor[(a + b)^(1 + e) - (a + b)^e]", "Times[Plus[-1, a, b], Power[Plus[a, b], e]]");
    run_test("Factor[x^(1/2+e) + x^(3/2+e)]", "Times[Power[x, Plus[Rational[1, 2], e]], Plus[1, x]]");
    /* a single generator power is left as it is */
    run_test("{Factor[(x+y)^(-3+3e)], FactorList[(x+y)^(e/2)]}",
             "List[Power[Plus[x, y], Plus[-3, Times[3, e]]], List[List[1, 1], List[Power[Plus[x, y], Times[Rational[1, 2], e]], 1]]]");
}

/* Reading an integer into an mpz that already holds one leaked its limbs:
 * expr_to_mpz INITIALISES its target, and the rational-gcd loop (and the
 * Times/Plus/Complex arms of the content reader) re-read into the same mpz on
 * every argument.  The exact allocation ledger must not move. */
void test_number_content_leak_free() {
    run_test("PolynomialGCD[3/2, 9/4, 5/6, 7]", "Rational[1, 12]");
    run_test("PolynomialGCD[10^30/7, 3/2, 10^25]", "Rational[1, 14]");
    assert_eval_leak_free("PolynomialGCD[3/2, 9/4, 5/6, 7]");
    assert_eval_leak_free("PolynomialGCD[10^30/7, 3/2, 10^25, 2^70/3]");
    assert_eval_leak_free("PolynomialLCM[7*10^18 x, 13 y]");
    assert_eval_leak_free("PolynomialLCM[10^30 x, 3 x, 2^80 (1 + x)]");
    assert_eval_leak_free("PolynomialGCD[4 + 4 x + 10^30 y, 4]");
    assert_eval_leak_free("NRoots[x^3/3 - x/7 + 1/5 == 0, x]");
}

/* A power of zero with a symbolic exponent is one factor, never split over
 * its exponent (0^(1 - a) is not 0 0^(-a)): Collect[0^(1 - a) + c, c] was c. */
static void test_collect_zero_base_power(void) {
    assert_eval_eq("Collect[0^(1 - a) + c, c] === 0^(1 - a) + c", "True", 0);
    assert_eval_eq("Collect[0^(1 - a) x + c x + 0^(1 - a), x] === 0^(1 - a) + (0^(1 - a) + c) x", "True", 0);
    assert_eval_eq("Coefficient[0^(1 - a) + c, c, 0] === 0^(1 - a)", "True", 0);
    assert_eval_eq("Collect[0^(1 + p) x + x, x] === (1 + 0^(1 + p)) x", "True", 0);
}

/* v0.7001: dense univariate division over Q on FLINT fmpq_poly (degree >= 16).
 * Held to the definition, across the gate and for the negacyclic ring reduce
 * that took 1.1 s on the classical path. */
/* Issue #154: a RATIONAL dividend divides too, as in the reference
 * (wolframscript; every expected value below is its output): the remainder is
 * N Q^-1 mod d and the quotient (p - R)/d, so p == quot d + rem holds.  Rubi's
 * rule 1.2.1.7 divides (d + e x)^m Pq by a quadratic with m < 0 this way. */
/* Issue #153: a power variable x^k takes x^(q k) as its q-th power, in
 * PolynomialQ and CoefficientList, as in the reference (wolframscript; the
 * expected values below are its output).  Rubi's PolyQ[Pq, x^2] reads both;
 * when it was False for e + g x^2 + i x^4 + k x^6, Rubi's rule splitting Pq
 * into even and odd parts rewrote the integral to itself, without end. */
static void test_power_variable_polynomial(void) {
    assert_eval_eq("ClearAll[a, b, c, d, e, f, g, h, i, k, n, x, y]", "Null", 0);  /* earlier tests assign a */
    assert_eval_eq("{PolynomialQ[e + g x^2 + i x^4 + k x^6, x^2], PolynomialQ[x^4, x^2], PolynomialQ[x^3, x^2], "
                   "PolynomialQ[1 + x^2, x^2], PolynomialQ[x^2 + y^2 x^4, x^2], PolynomialQ[x^4 + Sqrt[x], x^2]}",
                   "{True, True, False, True, True, False}", 0);
    assert_eval_eq("{PolynomialQ[x^6 + 2 x^3, x^3], PolynomialQ[x^(2 n) + x^n, x^n], PolynomialQ[(1 + x^2)^2, x^2], "
                   "PolynomialQ[x, x^2], PolynomialQ[a, x^2]}", "{True, True, True, False, True}", 0);
    assert_eval_eq("{CoefficientList[e + g x^2 + i x^4 + k x^6, x^2], Exponent[e + g x^2 + i x^4 + k x^6, x^2], "
                   "Coefficient[e + g x^2 + i x^4 + k x^6, x^2, 2]}", "{{e, g, i, k}, 3, i}", 0);
    assert_eval_eq("CoefficientList[a + b x^n + c x^(2 n), x^n]", "{a, b, c}", 0);
    assert_eval_eq("CoefficientList[(1 + x^2)^2, x^2]", "{1, 2, 1}", 0);
}

static void test_rational_dividend_division(void) {
    assert_eval_eq("ClearAll[a, b, c, d, e, f, g, h, i, k, n, x, y]", "Null", 0);  /* earlier tests assign a */
    assert_eval_eq("{PolynomialQuotient[(x^5+1)/x, x^2+1, x], PolynomialRemainder[(x^5+1)/x, x^2+1, x]}",
                   "{(1 - x + x^3)/x, 1 - x}", 0);
    assert_eval_eq("PolynomialQuotientRemainder[(x^5+1)/(x+2), x^2+1, x]",
                   "{(-1/5 - x + x^3)/(2 + x), 3/5 + 1/5 x}", 0);
    assert_eval_eq("PolynomialQuotientRemainder[1/(x+2), x^2+1, x]", "{1/(5 (2 + x)), 2/5 - 1/5 x}", 0);
    assert_eval_eq("PolynomialQuotientRemainder[(x^2+3)/(x^2+2x+5), x+1, x]", "{-2/(5 + 2 x + x^2), 1}", 0);
    assert_eval_eq("PolynomialQuotientRemainder[1/x^3, x^2+1, x]", "{(1 - x^2)/x^3, x}", 0);
    assert_eval_eq("PolynomialQuotientRemainder[(8 a^3 + 40 a^3 x^2)/x^4, 1+x^2, x]",
                   "{(8 a^3 + 32 a^3 x^2)/x^4, -32 a^3}", 0);
    /* Symbolic and radical coefficients (the issue's input). */
    assert_eval_eq("PolynomialQuotientRemainder[(d+e x+f x^2)/(g+h x), a+b x+c x^2, x] === "
                   "{((f g^2)/(c g^2 - b g h + a h^2) - (e g h)/(c g^2 - b g h + a h^2) + (d h^2)/(c g^2 - b g h + a h^2))/(g + h x), "
                   "(c d g)/(c g^2 - b g h + a h^2) - (a f g)/(c g^2 - b g h + a h^2) - (b d h)/(c g^2 - b g h + a h^2) + "
                   "(a e h)/(c g^2 - b g h + a h^2) + ((c e g)/(c g^2 - b g h + a h^2) - (b f g)/(c g^2 - b g h + a h^2) - "
                   "(c d h)/(c g^2 - b g h + a h^2) + (a f h)/(c g^2 - b g h + a h^2)) x}", "True", 0);
    assert_eval_eq("PolynomialQuotientRemainder[(x+3)/(x+Sqrt[2]), x^2+1, x]",
                   "{(1 - 1/3 Sqrt[2])/(Sqrt[2] + x), 1/3 + Sqrt[2] + (-1 + 1/3 Sqrt[2]) x}", 0);
    assert_eval_eq("PolynomialQuotient[1/(x+2), Sqrt[3] x + 1, x]", "-1/((-1 + 2 Sqrt[3]) (2 + x))", 0);
    assert_eval_eq("PolynomialQuotientRemainder[1/x + x^2, x + 1, x]", "{(1 - x + x^2)/x, 0}", 0);
    assert_eval_eq("PolynomialQuotientRemainder[(x+3)/(x+1), a, x]", "{(3/a + x/a)/(1 + x), 0}", 0);
    /* Q and d sharing a factor g: reduce modulo d/g (values as the
     * reference's; its denominators are printed partly factored). */
    assert_eval_eq("PolynomialQuotientRemainder[1/x, x, x]", "{1/x^2, 0}", 0);
    assert_eval_eq("Module[{qr = PolynomialQuotientRemainder[1/(x(x+1)), x(x+2), x]}, "
                   "{Together[qr[[1]] - 1/(x (x + x^2))], qr[[2]]}]", "{0, -1/x}", 0);
    assert_eval_eq("Module[{qr = PolynomialQuotientRemainder[(x+3)/(x+y), x^2+x y, x]}, "
                   "{Together[qr[[1]] - (x + y)^-2], qr[[2]]}]", "{0, 3/(x + y)}", 0);
    /* Still ::poly: inexact coefficients, radicals of x, division by 0. */
    assert_eval_eq("Quiet[PolynomialQuotient[(x+3.)/(x+1), x^2+1, x]]",
                   "PolynomialQuotient[(3.0 + x)/(1 + x), 1 + x^2, x]", 0);
    assert_eval_eq("Quiet[Check[PolynomialQuotient[Sqrt[x] + x^2, x+1, x], fired]]", "fired", 0);
    assert_eval_eq("Quiet[PolynomialQuotient[(x+3)/(x+1), 0, x]]", "PolynomialQuotient[(3 + x)/(1 + x), 0, x]", 0);
}

static void test_dense_q_division(void) {
    assert_eval_eq("SeedRandom[8]; ok = True; Do[With[{p = RandomInteger[{-9, 9}, dp + 1] . x^Range[0, dp] / "
                   "RandomInteger[{1, 5}], d = RandomInteger[{-9, 9}, dq] . x^Range[0, dq - 1] + 3/2 x^dq}, "
                   "With[{qr = PolynomialQuotientRemainder[p, d, x]}, ok = ok && Expand[qr[[1]] d + qr[[2]] - p] === 0 && "
                   "Exponent[qr[[2]], x] < dq && qr === {PolynomialQuotient[p, d, x], PolynomialRemainder[p, d, x]}]], "
                   "{dp, {15, 16, 17, 60, 200}}, {dq, {1, 2, 15, 16, 40}}]; ok", "True", 0);
    assert_eval_eq("SeedRandom[9]; a = RandomInteger[7680, 128] . x^Range[0, 127]; b = RandomInteger[7680, 128] . x^Range[0, 127]; "
                   "r = PolynomialRemainder[Expand[a b], x^128 + 1, x]; "
                   "Exponent[r, x] < 128 && Expand[PolynomialQuotient[Expand[a b], x^128 + 1, x] (x^128 + 1) + r - Expand[a b]] === 0",
                   "True", 0);
    /* anything that is not c x^k with rational c keeps the classical path */
    assert_eval_eq("PolynomialRemainder[x^20 + y, x^3 + 1, x]", "x^2 + y", 0);
    assert_eval_eq("PolynomialRemainder[x^20 + Sqrt[2], x^3 + 1, x]", "Sqrt[2] + x^2", 0);
    assert_eval_eq("PolynomialQuotientRemainder[x^17, x^17, x]", "{1, 0}", 0);
}

/* Several variables, the divisor's leading coefficient in x rational: FLINT
 * multivariate division in lex order with x first (issue #204).  Same quotient
 * and remainder as the classical division, which is what a symbolic leading
 * coefficient still takes. */
static void test_multivariate_rational_lead_division(void) {
    assert_eval_eq("PolynomialQuotient[x^3 d^2 + d^3 y + d^5 g^7 h, d, d]", "d^4 g^7 h + d x^3 + d^2 y", 0);
    assert_eval_eq("PolynomialQuotientRemainder[x^3 d^2 + d^3 y + 7, 2 d^2 + x d + 1, d]",
                   "{1/2 x^3 + 1/2 d y - 1/4 x y, 7 - 1/2 x^3 - 1/2 d x^4 - 1/2 d y + 1/4 x y + 1/4 d x^2 y}", 0);
    assert_eval_eq("SeedRandom[5]; mdv = {mda, mdb, mdc, x, mdy}; "
                   "mdrp[n_] := Sum[RandomChoice[{1, -1, 2, -3, 1/2}] Times @@ (#^RandomInteger[{0, 3}] & /@ RandomSample[mdv, 3]), {n}]; "
                   "And @@ Table[With[{p = mdrp[5], q = 3 x^2 + x (mdrp[1] /. x -> 0) + (mdrp[2] /. x -> 0)}, "
                   "With[{qr = PolynomialQuotientRemainder[p, q, x]}, Expand[qr[[1]] q + qr[[2]] - p] === 0 && "
                   "Exponent[qr[[2]], x] < 2 && qr === {PolynomialQuotient[p, q, x], PolynomialRemainder[p, q, x]}]], {200}]", "True", 0);
    /* symbolic leading coefficient: the classical path */
    assert_eval_eq("PolynomialRemainder[mdb^2 mdc^2 - 2 mda mdb mdc d + mda^2 d^2, mdb mdc - mda d, mda]", "0", 0);
    assert_eval_eq("First[Timing[Do[PolynomialQuotient[x^3 d^2 + d^3 y + d^5 g^7 h + k, d, d], {k, 2000}]]] < 0.5", "True", 0);
}

int main() {
    setbuf(stdout, NULL);
    printf("Starting poly_tests\n");
    symtab_init();
    core_init();

    TEST(test_power_simplification);
    TEST(test_polynomialq_basic);
    TEST(test_polynomialq_advanced);
    TEST(test_variables);
    TEST(test_level);
    TEST(test_expand_coeff);
    TEST(test_polynomialgcd);
    TEST(test_polynomialgcd_compound_variables);
    TEST(test_polynomialgcd_dependent_algebraic_atoms);
    TEST(test_exponent_generators);
    TEST(test_polynomialextendedgcd);
    TEST(test_polynomiallcm);
    TEST(test_polynomial_div_rem);
    TEST(test_polynomial_div_rem_algebraic);
    TEST(test_collect);
    TEST(test_collect_zero_base_power);
    TEST(test_coefficientlist);
    TEST(test_coefficient_numeric_form);
    TEST(test_decompose);
    TEST(test_hornerform);
    TEST(test_resultant);
    TEST(test_bigint_poly);
    TEST(test_discriminant);
    TEST(test_polynomialextendedgcd);
    TEST(test_polynomial_modulus);
    TEST(test_number_content_leak_free);
    TEST(test_dense_q_division);
    TEST(test_multivariate_rational_lead_division);
    TEST(test_rational_dividend_division);
    TEST(test_power_variable_polynomial);

    printf("All polynomial tests passed!\n");
    return 0;
}
