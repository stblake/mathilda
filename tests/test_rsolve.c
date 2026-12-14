/* test_rsolve.c -- RSolve and RSolveValue (issue #166; src/calculus/rsolve.c,
 * src/internal/RSolve.m).
 *
 * The expected strings are the reference's results for the same inputs
 * (benchmarks/274-rsolve/reference.jsonl), printed by Mathilda: these cases
 * agree term for term.  Where Mathilda's answer is a different but equivalent
 * form, the check is that the reference's closed form lies in Mathilda's
 * family: Mathilda's constants are solved for at the first points and the
 * difference must then vanish identically (PossibleZeroQ).  The tests run
 * Mathilda only. */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "parse.h"
#include "print.h"
#include "test_utils.h"

static int g_fail = 0;

static void check(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    if (!e) { printf("FAIL parse: %s\n", input); g_fail++; return; }
    Expr* r = evaluate(e);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, s);
        g_fail++;
    }
    free(s);
    expr_free(e);
    expr_free(r);
}

static void run(const char* input) {
    Expr* e = parse_expression(input);
    if (!e) return;
    Expr* r = evaluate(e);
    expr_free(e);
    expr_free(r);
}

/* the reference's value ref (constants c1, c2, ...) is a member of the family
 * RSolve returns for in (a single function head h): */
static void check_family(const char* in, const char* h, const char* ref) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{m = %s[n] /. First[%s], r = %s, cs, s},"
             " cs = Union[Cases[m, C[_Integer], Infinity]];"
             " s = Solve[Table[(m - r == 0) /. n -> k, {k, 1, Length[cs]}], cs];"
             " ListQ[s] && s =!= {} && PossibleZeroQ[(m - r) /. First[s]]]",
             h, in, ref);
    check(buf, "True");
}

/* Issue #166: the three inputs, the chained initial condition included. */
static void test_issue_166(void) {
    check("RSolve[{a[n] == 3 a[n - 1], a[0] == 2}, a[n], n]", "{{a[n] -> 2 3^n}}");
    check("RSolve[a[n] == a[n - 1] + 2 a[n - 2], a[n], n]", "{{a[n] -> (-1)^n C[1] + 2^n C[2]}}");
    check("RSolve[{a[n] == a[n - 1] + 2 a[n - 2], a[0] == a[1] == 1}, a[n], n]",
          "{{a[n] -> 1/3 ((-1)^n + 2^(1 + n))}}");
}

static void test_registration(void) {
    check("Attributes[RSolve]", "{Protected}");
    check("Attributes[RSolveValue]", "{Protected}");
    /* not a recurrence in the given variable: unevaluated, as the reference */
    check("RSolve[a[n + 1] == a[n] + n, a[n], m]", "RSolve[a[1 + n] == n + a[n], a[n], m]");
    /* q-difference equations stay unevaluated */
    check("Head[RSolve[a[q n] == 2 a[n], a[n], n]]", "RSolve");
    /* inconsistent initial conditions: no solution */
    check("RSolve[{a[n + 1] - a[n] == 0, a[0] == 1, a[0] == 2}, a[n], n]", "{}");
    check("RSolve[a[n + 2] == a[n + 1] + a[n], a[n], n, GeneratedParameters -> K]",
          "{{a[n] -> Fibonacci[n] K[1] + K[2] LucasL[n]}}");
}

/* (a) constant coefficients, homogeneous: characteristic roots with
 * multiplicity, complex roots, binomial x^d - c, x^2 - x - 1 (Fibonacci). */
static void test_constant_homogeneous(void) {
    check("RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 0, a[n], n]", "{{a[n] -> 2^n C[1] + 3^n C[2]}}");
    check("RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 0, a, n]",
          "{{a -> Function[{n}, 2^n C[1] + 3^n C[2]]}}");
    check("RSolve[a[n + 2] + a[n] == 0, a[n], n]", "{{a[n] -> I^n C[1] + (-I)^n C[2]}}");
    check("RSolve[a[n + 2] - 2 a[n + 1] + 2 a[n] == 0, a[n], n]", "{{a[n] -> (1 - I)^n C[1] + (1 + I)^n C[2]}}");
    check("RSolve[a[n + 2] - 4 a[n + 1] + 4 a[n] == 0, a[n], n]", "{{a[n] -> 2^n C[1] + 2^n n C[2]}}");
    check("RSolve[a[n + 3] - 3 a[n + 2] + 3 a[n + 1] - a[n] == 0, a[n], n]", "{{a[n] -> C[1] + n C[2] + n^2 C[3]}}");
    check("RSolve[a[n + 4] == a[n], a[n], n]", "{{a[n] -> C[1] + I^n C[2] + (-1)^n C[3] + (-I)^n C[4]}}");
    check("RSolve[a[n + 4] - 2 a[n + 2] + a[n] == 0, a[n], n]",
          "{{a[n] -> (-1)^n C[1] + (-1)^n n C[2] + C[3] + n C[4]}}");
    check("RSolve[a[n + 2] == x a[n + 1] - a[n], a[n], n]",
          "{{a[n] -> ((x - Sqrt[-4 + x^2])^n C[1])/2^n + ((x + Sqrt[-4 + x^2])^n C[2])/2^n}}");
    check("RSolve[a[n + 2] == 2 a[n + 1] + a[n], a[n], n]",
          "{{a[n] -> (1 - Sqrt[2])^n C[1] + (1 + Sqrt[2])^n C[2]}}");
    check("RSolve[a[n + 3] - a[n + 1] - a[n] == 0, a[n], n]",
          "{{a[n] -> C[1] Root[-1 - #1 + #1^3 &, 1]^n + C[2] Root[-1 - #1 + #1^3 &, 2]^n"
          " + C[3] Root[-1 - #1 + #1^3 &, 3]^n}}");
    check("RSolve[{a[n + 2] == a[n + 1] + 6 a[n], a[0] == a[1] == 1}, a[n], n]",
          "{{a[n] -> 1/5 ((-1)^n 2^(1 + n) + 3^(1 + n))}}");
    check("RSolve[{4 a[n + 2] - 4 a[n + 1] + a[n] == 0, a[0] == 1, a[1] == 1}, a[n], n]",
          "{{a[n] -> (1 + n)/2^n}}");
    check("RSolve[{f[n + 2] == f[n + 1] + f[n], f[0] == 0, f[1] == 1}, f[n], n]", "{{f[n] -> Fibonacci[n]}}");
    check("RSolve[{l[n + 2] == l[n + 1] + l[n], l[0] == 2, l[1] == 1}, l[n], n]", "{{l[n] -> LucasL[n]}}");
    check("RSolve[f[n + 2] == f[n + 1] + f[n], f, n]",
          "{{f -> Function[{n}, C[1] Fibonacci[n] + C[2] LucasL[n]]}}");
    check("RSolveValue[{f[n + 2] == f[n + 1] + f[n], f[0] == 0, f[1] == 1}, f[n], n]", "Fibonacci[n]");
}

/* (a) constant coefficients, inhomogeneous: undetermined coefficients; first
 * order through the product-sum formula (the reference's normalisation). */
static void test_constant_inhomogeneous(void) {
    check("RSolve[a[n + 1] == 2 a[n] + 1, a[n], n]", "{{a[n] -> -1 + 2^n + 2^(-1 + n) C[1]}}");
    check("RSolve[a[n + 1] - 2 a[n] == n, a[n], n]", "{{a[n] -> -1 + 2^n - n + 2^(-1 + n) C[1]}}");
    check("RSolve[{a[n + 1] - a[n] == 2 n + 1, a[0] == 0}, a[n], n]", "{{a[n] -> n^2}}");
    check("RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 4^n, a[n], n]",
          "{{a[n] -> 2^(-1 + 2 n) + 2^n C[1] + 3^n C[2]}}");
    check("RSolve[a[n + 2] - 2 a[n + 1] + a[n] == 1, a[n], n]", "{{a[n] -> 1/2 n^2 + C[1] + n C[2]}}");
    check("RSolve[{a[n + 2] - 3 a[n + 1] + 2 a[n] == 1, a[0] == 0, a[1] == 0}, a[n], n]",
          "{{a[n] -> -1 + 2^n - n}}");
    check("RSolve[a[n + 2] + a[n + 1] - 6 a[n] == 5, a[n], n]", "{{a[n] -> -5/4 + (-3)^n C[1] + 2^n C[2]}}");
    check("RSolve[{a[n + 1] == 3 a[n] - 2, a[0] == 5}, a[n], n]", "{{a[n] -> 1 + 4 3^n}}");
    check("RSolve[a[n + 2] - a[n + 1] - a[n] == 1, a[n], n]",
          "{{a[n] -> -1 + C[1] Fibonacci[n] + C[2] LucasL[n]}}");
    check("RSolve[{a[n + 1] == 2 a[n] + b, a[0] == 0}, a[n], n]", "{{a[n] -> (-1 + 2^n) b}}");
    /* Cos[Pi n] is (-1)^n, not two complex bases written back as Cos */
    check("RSolve[a[n + 1] - 2 a[n] == Cos[Pi n], a[n], n]",
          "{{a[n] -> 1/3 (-(-1)^n + 2^n) + 2^(-1 + n) C[1]}}");
    /* the Padovan-type initial value problem: each coefficient one Root
     * object (RootReduce), the reference's form */
    check("RSolve[{p[n + 3] == p[n + 1] + p[n], p[0] == p[1] == p[2] == 1}, p[n], n]",
          "{{p[n] -> Root[-1 - #1 + #1^3 &, 1]^n Root[-1 + 6 #1 - 23 #1^2 + 23 #1^3 &, 1]"
          " + Root[-1 - #1 + #1^3 &, 3]^n Root[-1 + 6 #1 - 23 #1^2 + 23 #1^3 &, 2]"
          " + Root[-1 - #1 + #1^3 &, 2]^n Root[-1 + 6 #1 - 23 #1^2 + 23 #1^3 &, 3]}}");
    check("RSolve[{p[n + 3] == p[n + 1] + p[n], p[0] == 3, p[1] == 0, p[2] == 2}, p[n], n]",
          "{{p[n] -> Root[-1 - #1 + #1^3 &, 1]^n + Root[-1 - #1 + #1^3 &, 2]^n + Root[-1 - #1 + #1^3 &, 3]^n}}");
    /* resonant exponential and trigonometric right sides: equivalent forms */
    check_family("RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 3^n, a[n], n]", "a",
                 "3^(-1 + n)*(-3 + n) + 2^n*c1 + 3^n*c2");
    check_family("RSolve[a[n + 2] + a[n] == Cos[n], a[n], n]", "a",
                 "I^n*c1 + (-I)^n*c2 + (Cos[n] + Sin[n]*Tan[1])/2");
    check_family("RSolve[a[n + 1] - a[n] == Sin[n], a[n], n]", "a",
                 "c1 + (Cot[1/2] - Cos[n]*Cot[1/2] - Sin[n])/2");
    check_family("RSolve[a[n + 2] - a[n + 1] - 2 a[n] == 2^n n, a[n], n]", "a",
                 "(2^(-2 + n)*(8*(-1)^n - 21*(-1)^n*n + 9*(-1)^n*n^2))/(27*(-1)^n) + (-1)^n*c1 + 2^n*c2");
}

/* (b) first order, variable coefficients: product and sum. */
static void test_first_order_variable(void) {
    check("RSolve[(n + 1) a[n + 1] == 2 (2 n + 1) a[n], a[n], n]",
          "{{a[n] -> (4^(-1 + n) C[1] Pochhammer[3/2, -1 + n])/Pochhammer[2, -1 + n]}}");
    check("RSolve[a[n + 1] == a[n] + 1/((n + 1) (n + 2)), a[n], n]", "{{a[n] -> n/(1 + n) + C[1]}}");
    check("RSolve[n a[n] == (n - 2) a[n - 1] + 2, a[n], n]", "{{a[n] -> 1 + (2 C[1])/((-1 + n) n)}}");
    check("RSolve[a[n + 1] == (2 n + 1) a[n], a[n], n]", "{{a[n] -> 2^(-1 + n) C[1] Pochhammer[3/2, -1 + n]}}");
    check("RSolve[a[n + 1] == 2^n a[n], a[n], n]", "{{a[n] -> 2^(1/2 (-1 + n) n) C[1]}}");
    /* derangements, and Sum 1/k!: incomplete Gamma */
    check("RSolve[{d[n] == n d[n - 1] + (-1)^n, d[0] == 1}, d[n], n]", "{{d[n] -> Gamma[1 + n, -1]/E}}");
    check("RSolve[{a[n + 1] == (n + 1) a[n] + 1, a[0] == 1}, a[n], n]", "{{a[n] -> E Gamma[1 + n, 1]}}");
    check_family("RSolve[a[n + 1] == a[n] + 1/(n + 1), a[n], n]", "a",
                 "EulerGamma + c1 + PolyGamma[0, 1 + n]");
    check_family("RSolve[a[n + 1] == n a[n], a[n], n]", "a", "c1*Pochhammer[1, -1 + n]");
}

/* (c) polynomial coefficients: Hyper, reduction of order, two-term. */
static void test_polynomial_coefficients(void) {
    check("RSolve[2 (n + 1) a[n + 1] - (n + 2) a[n + 2] == 0, a[n], n]", "{{a[n] -> (2^(-1 + n) C[1])/n}}");
    check("RSolve[(n + 2) a[n + 2] - (n + 1) a[n] == 0, a[n], n]",
          "{{a[n] -> (C[1] Gamma[1/2 (1 + n)])/(Sqrt[Pi] Gamma[1/2 (2 + n)])"
          " + ((-1)^n C[2] Gamma[1/2 (1 + n)])/(Sqrt[Pi] Gamma[1/2 (2 + n)])}}");
    check("RSolve[a[n + 2] == (n + 1) a[n], a[n], n]",
          "{{a[n] -> (2^(1/2 n) C[1] Gamma[1/2 (1 + n)])/Sqrt[Pi]"
          " + ((-1)^n 2^(1/2 n) C[2] Gamma[1/2 (1 + n)])/Sqrt[Pi]}}");
    check_family("RSolve[(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[n], n]", "a",
                 "c1 + c2*(EulerGamma + PolyGamma[0, 1 + n])");
    check_family("RSolve[a[n + 2] - (n + 1) (a[n + 1] + a[n]) == 0, a[n], n]", "a",
                 "c1*n! + (2*c2*n!*(-E + Gamma[1 + n, -1]/Gamma[1 + n]))/E");
    check_family("RSolve[(n + 1) (n + 2) a[n + 2] - 3 (n + 1) a[n + 1] + 2 a[n] == 0, a[n], n]", "a",
                 "(2*c1)/n! + (2^n*c2)/n!");
    check("RSolve[{(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[0] == 0, a[1] == 1}, a[n], n]",
          "{{a[n] -> HarmonicNumber[n]}}");
}

/* (d) systems with constant coefficients: constants are the initial values. */
static void test_systems(void) {
    check("RSolve[{a[n + 1] == 2 a[n] + b[n], b[n + 1] == a[n] + 2 b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]",
          "{{a[n] -> 1/2 (1 + 3^n), b[n] -> 1/2 (-1 + 3^n)}}");
    check("RSolve[{x[n + 1] == 3 x[n] - y[n], y[n + 1] == x[n] + y[n], x[0] == 1, y[0] == 1}, {x[n], y[n]}, n]",
          "{{x[n] -> 2^n, y[n] -> 2^n}}");
    check("RSolve[{a[n + 1] == a[n] + b[n] + 1, b[n + 1] == b[n], a[0] == 0, b[0] == 1}, {a[n], b[n]}, n]",
          "{{a[n] -> 2 n, b[n] -> 1}}");
    check("RSolve[{a[n + 1] == 3 a[n] + b[n], b[n + 1] == -a[n] + b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]",
          "{{a[n] -> 2^(-1 + n) (2 + n), b[n] -> -2^(-1 + n) n}}");
    check("RSolveValue[{a[n + 1] == 2 a[n] + b[n], b[n + 1] == a[n] + 2 b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]",
          "{1/2 (1 + 3^n), 1/2 (-1 + 3^n)}");
    /* the reference's answer, same constants (C[i] = x_i(0)) */
    run("rsS5 = RSolve[{a[n + 1] == 4 a[n] - 2 b[n], b[n + 1] == a[n] + b[n]}, {a[n], b[n]}, n]");
    check("PossibleZeroQ[(a[n] /. First[rsS5]) - ((-2^n + 2*3^n)*C[1] + 2*(2^n - 3^n)*C[2])]", "True");
    check("PossibleZeroQ[(b[n] /. First[rsS5]) - ((-2^n + 3^n)*C[1] + (2^(1 + n) - 3^n)*C[2])]", "True");
    check("RSolve[{a[n + 1] == 2 a[n] + n, b[n + 1] == a[n] - b[n], a[0] == 0, b[0] == 0}, {a[n], b[n]}, n] /. "
          "r_Rule :> (r[[1]] -> Expand[r[[2]]])",
          "{{a[n] -> -1 + 2^n - n, b[n] -> -1/4 - 1/12 (-1)^n + 1/3 2^n - 1/2 n}}");
}

/* (e) nonlinear first order. */
static void test_nonlinear(void) {
    check("RSolve[a[n + 1] == a[n]^2, a[n], n]", "{{a[n] -> E^(2^n C[1])}}");
    check("RSolve[a[n + 1] == 3 a[n]^2, a[n], n]", "{{a[n] -> 1/3 E^(2^n C[1])}}");
    check("RSolve[{a[n + 1] == a[n]^2, a[0] == 2}, a[n], n]", "{{a[n] -> 2^2^n}}");
    check("RSolve[a[n + 1] == a[n]/(1 + a[n]), a[n], n]", "{{a[n] -> 1/(n + C[1])}}");
    check("RSolve[{a[n + 1] == 2 a[n]/(1 + a[n]), a[0] == 1/3}, a[n], n]", "{{a[n] -> 2^n/(2 + 2^n)}}");
    check("RSolve[a[n + 1] == 2 a[n]^2 - 1, a[n], n]", "{{a[n] -> Cos[2^n C[1]]}}");
    check_family("RSolve[a[n + 1] == a[n]/(2 + a[n]), a[n], n]", "a", "2/(-2 + 2^(1 + n) + 2^n*c1)");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();
    TEST(test_issue_166);
    TEST(test_registration);
    TEST(test_constant_homogeneous);
    TEST(test_constant_inhomogeneous);
    TEST(test_first_order_variable);
    TEST(test_polynomial_coefficients);
    TEST(test_systems);
    TEST(test_nonlinear);
    if (g_fail) { printf("%d RSolve check(s) failed\n", g_fail); return 1; }
    printf("All RSolve tests passed.\n");
    return 0;
}
