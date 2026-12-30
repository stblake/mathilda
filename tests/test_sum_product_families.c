/*
 * test_sum_product_families.c -- new infinite Sum/Product closed-form families:
 *   Sum`Dirichlet, Sum`ZetaSeries, Sum`LogZeta (general s),
 *   Sum`EulerNonlinear, Product`QProduct (infinite), Product`BesselZero.
 *
 * check()  compares the InputForm string of the result to an expected string.
 * same()   cross-checks mathematical equality via Simplify[a - b] == 0 (robust
 *          to equivalent-but-differently-printed forms, e.g. Zeta[6] vs Pi^6).
 */

#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;
static int checks = 0;

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    if (!p) { fprintf(stderr, "PARSE FAIL: %s\n", input); exit(1); }
    Expr* v = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(v);
    expr_free(v);
    return s;
}

static void check(const char* input, const char* expected) {
    checks++;
    char* got = eval_str(input);
    if (strcmp(got, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  got:      %s\n",
                input, expected, got);
        failures++;
    }
    free(got);
}

static void same(const char* a, const char* b) {
    checks++;
    size_t n = strlen(a) + strlen(b) + 32;
    char* buf = malloc(n);
    snprintf(buf, n, "Simplify[(%s) - (%s)]", a, b);
    char* s = eval_str(buf);
    if (strcmp(s, "0") != 0) {
        fprintf(stderr, "FAIL (oracle): %s  vs  %s\n  Simplify[diff] = %s\n", a, b, s);
        failures++;
    }
    free(s); free(buf);
}

/* |a - b| < 1e-13 at 30 digits: for closed forms Simplify cannot equate. */
static void near(const char* a, const char* b) {
    checks++;
    size_t n = 2 * strlen(a) + 2 * strlen(b) + 64;
    char* buf = malloc(n);
    snprintf(buf, n, "Abs[N[%s, 30] - N[%s, 30]] < 10^-13", a, b);
    char* s = eval_str(buf);
    if (strcmp(s, "True") != 0) {
        fprintf(stderr, "FAIL (numeric): %s  vs  %s\n  => %s\n", a, b, s);
        failures++;
    }
    free(s); free(buf);
}

int main(void) {
    symtab_init();
    core_init();

    /* ---- Sum`Dirichlet: arithmetic-function Dirichlet series ---- */
    check("Sum[MoebiusMu[k]/k^3, {k, 1, Infinity}]", "1/Zeta[3]");
    check("Sum[MoebiusMu[k]/k^s, {k, 1, Infinity}]", "1/Zeta[s]");
    check("Sum[LiouvilleLambda[k]/k^2, {k, 1, Infinity}]", "1/15 Pi^2");
    check("Sum[DivisorSigma[0, k]/k^s, {k, 1, Infinity}]", "Zeta[s]^2");
    check("Sum[EulerPhi[k]/k^s, {k, 1, Infinity}]", "Zeta[-1 + s]/Zeta[s]");
    check("Sum[MoebiusMu[k]^2/k^s, {k, 1, Infinity}]", "Zeta[s]/Zeta[2 s]");
    same("Sum[DivisorSigma[0, k]^2/k^3, {k, 1, Infinity}]", "945 Zeta[3]^4/Pi^6");
    same("Sum[MangoldtLambda[k]/k^s, {k, 1, Infinity}]", "-Zeta'[s]/Zeta[s]");
    same("Sum[MangoldtLambda[k]/k^3, {k, 1, Infinity}]", "-Zeta'[3]/Zeta[3]");
    /* not a Dirichlet series: the plain p-series, closed by Sum`Hurwitz with
     * its convergence condition (it stayed unevaluated before) */
    check("Sum[1/k^s, {k, 1, Infinity}]", "ConditionalExpression[Zeta[s], Re[s] > 1]");

    /* ---- Sum`ZetaSeries: order-swap of Zeta[a k + b] series ---- */
    check("Sum[Zeta[k] - 1, {k, 2, Infinity}]", "1");
    check("Sum[(-1)^k (Zeta[k] - 1), {k, 2, Infinity}]", "1/2");
    check("Sum[Zeta[2 k] - 1, {k, 1, Infinity}]", "3/4");
    check("Product[Exp[Zeta[k] - 1], {k, 2, Infinity}]", "E");

    /* ---- Sum`LogZeta: general integer s -> -c Zeta'[s] ---- */
    check("Sum[Log[k]/k^3, {k, 1, Infinity}]", "-Derivative[1][Zeta][3]");
    check("Sum[2 Log[k]/k^4, {k, 1, Infinity}]", "-2 Derivative[1][Zeta][4]");
    check("Product[k^(1/k^3), {k, 1, Infinity}]", "E^(-Derivative[1][Zeta][3])");
    /* issue #325: under a memory cap (it exhausted memory from v0.7547), and
     * any lower bound: sum from 1, subtract the head terms (k = 1 factor is 1) */
    check("MemoryConstrained[Product[k^(1/k^3), {k, 1, Infinity}], 10^9, \"oom\"]",
          "E^(-Derivative[1][Zeta][3])");
    check("MemoryConstrained[Product[k^(1/k^3), {k, 2, Infinity}], 10^9, \"oom\"]",
          "E^(-Derivative[1][Zeta][3])");
    same("MemoryConstrained[Product[k^(1/k^3), {k, 3, Infinity}], 10^9, \"oom\"]",
         "E^(-Derivative[1][Zeta][3])/2^(1/8)");
    same("Product[k^(3/k^4), {k, 3, Infinity}]", "E^(-3 Derivative[1][Zeta][4])/2^(3/16)");
    /* -Zeta'[2] in its Glaisher form; the k = 1 factor is 1 */
    same("Product[k^(1/k^2), {k, 2, Infinity}]", "Product[k^(1/k^2), {k, 1, Infinity}]");
    check("Product[k^(1/k), {k, 2, Infinity}]", "Product[k^(1/k), {k, 2, Infinity}]");   /* divergent */

    /* ---- Sum`EulerNonlinear: nonlinear Euler sums (weight <= 7) ---- */
    check("Sum[PolyGamma[1, k]^2, {k, 1, Infinity}]", "3 Zeta[3]");
    same("Sum[HarmonicNumber[k] HarmonicNumber[k, 2]/k^3, {k, 1, Infinity}]",
         "-(101/48) Zeta[6] + (5/2) Zeta[3]^2");
    same("Sum[HarmonicNumber[k]^3/k^4, {k, 1, Infinity}]",
         "(231/16) Zeta[7] + 2 Zeta[2] Zeta[5] - (51/4) Zeta[3] Zeta[4]");
    /* regression: the narrow Sum`Euler cases are untouched */
    same("Sum[HarmonicNumber[k]^2/k^2, {k, 1, Infinity}]", "17/4 Zeta[4]");
    same("Sum[HarmonicNumber[k]/k^2, {k, 1, Infinity}]", "2 Zeta[3]");
    /* weight 8 is irreducible -> falls through (never a wrong value) */
    check("Sum[HarmonicNumber[k]^2/k^6, {k, 1, Infinity}]",
          "Sum[HarmonicNumber[k]^2/k^6, {k, 1, Infinity}]");

    /* ---- Product`QProduct: infinite q-products -> QPochhammer ---- */
    check("Product[1 - q^k, {k, 1, Infinity}]", "QPochhammer[q, q]");
    check("Product[1/(1 - x^k), {k, 1, Infinity}]", "1/QPochhammer[x, x]");
    check("Product[1 - q^(2 k), {k, 1, Infinity}]", "QPochhammer[q^2, q^2]");
    check("Product[1 - a q^k, {k, 0, Infinity}]", "QPochhammer[a, q]");
    /* finite form regression */
    check("Product[1 - q^k, {k, 1, n}]", "QPochhammer[q, q, n]");

    /* ---- Product`BesselZero: Bessel Hadamard product ---- */
    check("Product[1 - x^2/BesselJZero[0, k]^2, {k, 1, Infinity}]", "BesselJ[0, x]");
    same("Product[1 - x^2/BesselJZero[1, k]^2, {k, 1, Infinity}]", "2 BesselJ[1, x]/x");
    check("BesselJZero[0, 3]", "BesselJZero[0, 3]");

    /* ---- Sum`Periodic: a periodic coefficient, by residue class ----
     * Sum c(n) f(n) with c of period m = Sum_r Sum_j f(m j + r) c_r; a power
     * of a linear form per class is a Hurwitz zeta, the order-1 classes the
     * regularised digamma sum -(1/m) Sum_r c_r PolyGamma[0, r/m] when the
     * c_r sum to 0.  Values checked against direct sums to 6 10^6 terms
     * within their Dirichlet / absolute tail bounds. */
    same("Sum[(-1)^n Mod[n, 3]/n, {n, 1, Infinity}]", "(Sqrt[3] Pi - 9 Log[2])/9");
    near("Sum[(-1)^n Mod[n, 3]/n, {n, 1, Infinity}]",
         "-(1/6) Sum[(-1)^r Mod[r, 3] PolyGamma[0, r/6], {r, 1, 6}]");
    same("Sum[(Mod[n, 3] - 1)/n, {n, 1, Infinity}]", "Log[3]/2 - Pi/(6 Sqrt[3])");
    same("Sum[JacobiSymbol[n, 5]/n, {n, 1, Infinity}]", "2 (Log[1 + Sqrt[5]] - Log[2])/Sqrt[5]");
    near("Sum[JacobiSymbol[n, 7]/n, {n, 1, Infinity}]", "Pi/Sqrt[7]");
    near("Sum[KroneckerDelta[Mod[n, 3], 1]/n^2, {n, 1, Infinity}]", "PolyGamma[1, 1/3]/9");
    near("Sum[Mod[n^2, 5]/n^2, {n, 1, Infinity}]",
         "(Zeta[2, 1/5] + 4 Zeta[2, 2/5] + 4 Zeta[2, 3/5] + Zeta[2, 4/5])/25");
    near("Sum[DirichletCharacter[5, 2, n]/n, {n, 1, Infinity}]",
         "-(1/5) Sum[DirichletCharacter[5, 2, r] PolyGamma[0, r/5], {r, 1, 5}]");
    check("Sum[Mod[n, 3]/(n (n + 1)), {n, 1, Infinity}]", "Log[3]");
    same("Sum[Cos[Pi n/2]^2/n^2, {n, 1, Infinity}]", "Pi^2/24");
    check("Sum[Mod[3 n, 3]/n, {n, 1, Infinity}]", "0");
    /* a sign of polynomial phase: (-1)^(n (n + 1)/2) has period 4 */
    same("Sum[(-1)^(n (n + 1)/2)/n, {n, 1, Infinity}]", "-(Pi + 2 Log[2])/4");
    near("Sum[KroneckerDelta[Mod[n, 4], 1]/(n^2 + 1), {n, 1, Infinity}]",
         "(-I/8) (PolyGamma[0, 1/4 + I/4] - PolyGamma[0, 1/4 - I/4])");
    /* a symbolic order: the convergence half-plane is Re s > 1, or Re s > 0
     * when the coefficients sum to 0 over a period */
    check("Sum[Mod[n, 3]/n^s, {n, 1, Infinity}]",
          "ConditionalExpression[(Zeta[s, 1/3] + 2 Zeta[s, 2/3])/3^s, Re[s] > 1]");
    check("Sum[(Mod[n, 3] - 1)/n^s, {n, 1, Infinity}]",
          "ConditionalExpression[(-Zeta[s] + Zeta[s, 2/3])/3^s, Re[s] > 0]");
    /* divergent: held (Sum::div), never the regularised value */
    check("Quiet[Sum[Mod[n, 3]/n, {n, 1, Infinity}]]", "Sum[Mod[n, 3]/n, {n, 1, Infinity}]");
    check("Quiet[Check[Sum[Mod[n, 3]/n, {n, 1, Infinity}], div, Sum::div]]", "div");
    check("Quiet[Check[Sum[Mod[n, 3]/Sqrt[n], {n, 1, Infinity}], div, Sum::div]]", "div");
    check("Quiet[Check[Sum[(-1)^n Mod[n, 3], {n, 1, Infinity}], div, Sum::div]]", "div");

    if (failures) {
        fprintf(stderr, "\n%d/%d checks FAILED\n", failures, checks);
        return 1;
    }
    printf("All %d sum/product family checks passed.\n", checks);
    return 0;
}
