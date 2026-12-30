/*
 * test_solve_inequations.c
 *
 * Inequations (lhs != rhs) in Solve, Reduce, NSolve and FindInstance:
 * issue #319 and the general case -- inequations beside equations with
 * symbolic or numeric coefficients, inequations alone, with domains, with
 * transcendental equations, Unequal chains, Not and Implies.
 *
 * Solve's rule (src/solve/solve.c, solve_with_inequations): the equations are
 * solved alone, and a solution is dropped only when an inequation fails
 * IDENTICALLY there; a periodic family is exact in its integer parameter.
 * Reduce's (src/solve/reduce_ineq.c): every branch of the equations' complete
 * answer, parameter cases included, with each inequation imposed.
 *
 * Each expected answer was derived by hand and checked independently: every
 * Solve answer by back-substitution at random parameter values (equations
 * vanish, inequations do not) and, for a finite answer, against Solve of the
 * system specialised at those values; every Reduce answer by evaluating the
 * statement and the answer at every point of a grid of values for all its
 * symbols (216 points for three symbols) and requiring the same truth value.
 * Answers are compared as InputForm strings.
 */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

/* Evaluate ToString[TimeConstrained[input, 60], InputForm] and compare. */
static void run_test(const char* input, const char* expected) {
    size_t n = strlen(input) + 64;
    char* wrapped = (char*)malloc(n);
    snprintf(wrapped, n, "ToString[TimeConstrained[%s, 60], InputForm]", input);
    Expr* e = parse_expression(wrapped);
    free(wrapped);
    if (!e) { printf("FAIL: parse: %s\n", input); ASSERT(0); return; }
    Expr* res = evaluate(e);
    const char* got = (res && res->type == EXPR_STRING) ? res->data.string : "<not a string>";
    if (strcmp(got, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
        expr_free(res); expr_free(e); ASSERT(0); return;
    }
    printf("PASS: %s\n", input);
    expr_free(res);
    expr_free(e);
}

/* Issue #319: an inequation beside equations with symbolic coefficients. */
static void test_issue_319(void) {
    run_test("Solve[{a x == b, x != 0}, x]",
             "{{x -> b/a}}");
    run_test("Solve[a x == b && x != 0, x]",
             "{{x -> b/a}}");
    run_test("Solve[{x^2 == a, x != 0}, x]",
             "{{x -> -Sqrt[a]}, {x -> Sqrt[a]}}");
    run_test("Solve[x^2 == a && x != 0, x]",
             "{{x -> -Sqrt[a]}, {x -> Sqrt[a]}}");
    run_test("Solve[{a x - b x y + r == 0, d x y - c y == 0, y != 0}, {x, y}]",
             "{{x -> c/d, y -> (a*c + d*r)/(b*c)}}");
    run_test("Solve[a x - b x y + r == 0 && d x y - c y == 0 && y != 0, {x, y}]",
             "{{x -> c/d, y -> (a*c + d*r)/(b*c)}}");
    run_test("Solve[{x y == y, x + y == 3, y != 0}, {x, y}]",
             "{{x -> 1, y -> 2}}");
    run_test("Solve[a x == b && a != 0, x]",
             "{{x -> b/a}}");
}

/* Messages: Solve::fulldim for a free variable, Solve::nsmet for inequations alone over the Integers, none leaking out of Reduce. */
static void test_solve_messages(void) {
    run_test("Check[Solve[x != 0, x], \"fulldim\"]",
             "\"fulldim\"");
    run_test("Check[Solve[x^2 == 9 && y != 0, {x, y}], \"fulldim\"]",
             "\"fulldim\"");
    run_test("Check[Solve[x != 2, x, Integers], \"nsmet\"]",
             "\"nsmet\"");
    run_test("Check[Reduce[x != 3, x, Integers], \"leak\"]",
             "x <= 2 || x >= 4");
    run_test("Check[Solve[x^2 == 9 && x != 3, x], \"msg\"]",
             "{{x -> -3}}");
}

/* Periodic families: exact in the integer parameter C[k]. */
static void test_solve_families(void) {
    run_test("Solve[Exp[x] == 2 && x != 0, x]",
             "{{x -> ConditionalExpression[(2*I)*Pi*C[1] + Log[2], Element[C[1], Integers]]}}");
    run_test("Solve[Exp[x] == 2 && x != Log[2], x]",
             "{{x -> ConditionalExpression[(2*I)*Pi*C[1] + Log[2], Element[C[1], Integers] && C[1] != 0]}}");
    run_test("Solve[Exp[x] == a && x != 0, x]",
             "{{x -> ConditionalExpression[(2*I)*Pi*C[1] + Log[a], Element[C[1], Integers]]}}");
    run_test("Solve[Log[x] == a && x != 1, x]",
             "{{x -> ConditionalExpression[E^a, -Pi < Im[a] <= Pi]}}");
    run_test("Solve[Log[x] == 1 && x != E, x]",
             "{}");
    run_test("Solve[Sin[x] == 0 && x != 0, x]",
             "{{x -> ConditionalExpression[Pi + 2*Pi*C[1], Element[C[1], Integers]]}, {x -> ConditionalExpression[2*Pi*C[1], Element[C[1], Integers] && C[1] != 0]}}");
    run_test("Solve[Sin[x] == 0 && x != Pi, x]",
             "{{x -> ConditionalExpression[Pi + 2*Pi*C[1], Element[C[1], Integers] && C[1] != 0]}, {x -> ConditionalExpression[2*Pi*C[1], Element[C[1], Integers]]}}");
    run_test("Solve[Cos[x] == 1 && x != 0, x]",
             "{{x -> ConditionalExpression[2*Pi*C[1], Element[C[1], Integers] && C[1] != 0]}}");
    run_test("Solve[Sin[x] == 1/2 && x != Pi/6, x]",
             "{{x -> ConditionalExpression[(5*Pi)/6 + 2*Pi*C[1], Element[C[1], Integers]]}, {x -> ConditionalExpression[Pi/6 + 2*Pi*C[1], Element[C[1], Integers] && C[1] != 0]}}");
    run_test("Solve[Sin[x] == 0 && x != 0, x, Reals]",
             "{{x -> ConditionalExpression[Pi + 2*Pi*C[1], Element[C[1], Integers]]}, {x -> ConditionalExpression[2*Pi*C[1], Element[C[1], Integers] && C[1] != 0]}}");
    run_test("Solve[Tan[x] == 1 && x != Pi/4, x]",
             "{{x -> ConditionalExpression[Pi/4 + Pi*C[1], Element[C[1], Integers] && C[1] != 0]}}");
    run_test("Solve[Sin[x] == 0 && Cos[x] != 1, x]",
             "{{x -> ConditionalExpression[Pi + 2*Pi*C[1], Element[C[1], Integers]]}}");
    run_test("Solve[Exp[x] == 1 && x != 0 && x != 2 Pi I, x]",
             "{{x -> ConditionalExpression[(2*I)*Pi*C[1], Element[C[1], Integers] && C[1] != 0 && C[1] != 1]}}");
}

/* Several variables: zero-dimensional, underdetermined and free variables. */
static void test_solve_multivariate(void) {
    run_test("Solve[{x != y, x + y == 2}, {x, y}]",
             "{{y -> 2 - x}}");
    run_test("Solve[{x + y == 2, x != 2 - y}, {x, y}]",
             "{}");
    run_test("Solve[x y == 1 && x != 1, {x, y}]",
             "{{x -> y^(-1)}}");
    run_test("Solve[x y == 0 && x != 0, {x, y}]",
             "{{y -> 0}}");
    run_test("Solve[x^2 == 1 && y != 0, {x, y}]",
             "{{x -> -1}, {x -> 1}}");
    run_test("Solve[x^2 + y^2 == 1 && x != y, {x, y}]",
             "{{x -> -Sqrt[1 - y^2]}, {x -> Sqrt[1 - y^2]}}");
    run_test("Solve[{x + y + z == 1, x != y}, {x, y, z}]",
             "{{z -> 1 - x - y}}");
    run_test("Solve[x + y == 1 && x - y == 3 && x != y, {x, y}]",
             "{{x -> 2, y -> -1}}");
    run_test("Solve[x + y == 1 && x - y == 3 && x != 2, {x, y}]",
             "{}");
    run_test("Solve[x^2 + y^2 == 2 && x == y && x != 1, {x, y}]",
             "{{x -> -1, y -> -1}}");
    run_test("Solve[x^2 + y^2 == 2 && x == y && x != y, {x, y}]",
             "{}");
    run_test("Solve[{x^2 == y, y == 4, x != 2}, {x, y}]",
             "{{x -> -2, y -> 4}}");
    run_test("Solve[{a x + y == 1, x - y == b, x != 0}, {x, y}]",
             "{{x -> (1 + b)/(1 + a), y -> (1 - a*b)/(1 + a)}}");
    run_test("Solve[{a x + y == 1, x - y == b, y != 0}, {x, y}]",
             "{{x -> (1 + b)/(1 + a), y -> (1 - a*b)/(1 + a)}}");
    run_test("Solve[{x y == a, x + y == b, x != y}, {x, y}]",
             "{{x -> (b - Sqrt[-4*a + b^2])/2, y -> (b + Sqrt[-4*a + b^2])/2}, {x -> (b + Sqrt[-4*a + b^2])/2, y -> (b - Sqrt[-4*a + b^2])/2}}");
    run_test("Solve[x^2 + y^2 == 25 && x != 0 && y != 0 && x > 0 && y > 0, {x, y}, Integers]",
             "{{x -> 3, y -> 4}, {x -> 4, y -> 3}}");
    run_test("Solve[x != y != z && x + y + z == 0 && x y z == 0 && x == 1, {x, y, z}]",
             "{{x -> 1, y -> -1, z -> 0}, {x -> 1, y -> 0, z -> -1}}");
    run_test("Solve[{x^2 == a, y == x, x != 0}, {x, y}]",
             "{{x -> -Sqrt[a], y -> -Sqrt[a]}, {x -> Sqrt[a], y -> Sqrt[a]}}");
    run_test("Solve[x == 1 && y != 0, {x, y}]",
             "{{x -> 1}}");
    run_test("Solve[x y == 1 && x != 0 && y != 0, {x, y}]",
             "{{x -> y^(-1)}}");
    run_test("Solve[x y == 0, {x, y}]",
             "{{x -> 0}, {y -> 0}}");
    run_test("Solve[x^2 y - x y == 0, {x, y}]",
             "{{x -> 0}, {x -> 1}, {y -> 0}}");
    run_test("Solve[(x - 1) (y - 2) == 0 && x != 1, {x, y}]",
             "{{y -> 2}}");
    run_test("Solve[{x + y == a, x - y == b, x != y}, {x, y}]",
             "{{x -> (a + b)/2, y -> (a - b)/2}}");
    run_test("Solve[{x + y == a, x - y == b, x + y != a}, {x, y}]",
             "{}");
}

/* Inequations alone, over the Reals and the Integers, and with Element conditions. */
static void test_solve_alone_and_domains(void) {
    run_test("Solve[x^3 == 1 && x != 1, x, Reals]",
             "{}");
    run_test("Solve[x^2 == 1 && x != 1, x, Reals]",
             "{{x -> -1}}");
    run_test("Solve[x^4 == 16 && x != 2, x, Reals]",
             "{{x -> -2}}");
    run_test("Solve[x != 0, x]",
             "{{}}");
    run_test("Solve[x != 0 && x != 1, x]",
             "{{}}");
    run_test("Solve[x != x, x]",
             "{}");
    run_test("Solve[x != 1, x, Integers]",
             "Solve[x != 1, x, Integers]");
    run_test("Solve[x^2 == 4 && x != 2, x, Integers]",
             "{{x -> -2}}");
    run_test("Solve[x^2 == 4 && x != 3, x, Integers]",
             "{{x -> -2}, {x -> 2}}");
    run_test("Solve[x != 1 != 2 && x^2 - 3 x + 2 == 0, x]",
             "{}");
    run_test("Solve[x^2 == 4 && x != 2 && Element[x, Integers], x]",
             "{{x -> -2}}");
    run_test("Solve[x^2 + 1 == 0 && x != I, x, Reals]",
             "{}");
}

/* One variable, symbolic coefficients: the generic rule (drop only an identically failing solution). */
static void test_solve_symbolic(void) {
    run_test("Solve[a x == b && b != 0, x]",
             "{{x -> b/a}}");
    run_test("Solve[a x == b && x != b/a, x]",
             "{}");
    run_test("Solve[x^2 == a^2 && x != a, x]",
             "{{x -> -a}}");
    run_test("Solve[x^2 == a^2 && x != -a, x]",
             "{{x -> a}}");
    run_test("Solve[{x^2 == a, x != Sqrt[a]}, x]",
             "{{x -> -Sqrt[a]}}");
    run_test("Solve[x^2 == 1 && x != a, x]",
             "{{x -> -1}, {x -> 1}}");
    run_test("Solve[x^2 - (a + b) x + a b == 0 && x != a, x]",
             "{{x -> b}}");
    run_test("Solve[x^3 == a^3 && x != a, x]",
             "{{x -> (-a - Sqrt[-3*a^2])/2}, {x -> (-a + Sqrt[-3*a^2])/2}}");
    run_test("Solve[a x^2 + b x + c == 0 && x != 0, x]",
             "{{x -> (-b - Sqrt[b^2 - 4*a*c])/(2*a)}, {x -> (-b + Sqrt[b^2 - 4*a*c])/(2*a)}}");
    run_test("Solve[x^2 + p x + q == 0 && x != 0, x]",
             "{{x -> (-p - Sqrt[p^2 - 4*q])/2}, {x -> (-p + Sqrt[p^2 - 4*q])/2}}");
    run_test("Solve[(x - a) (x - b) == 0 && x != a, x]",
             "{{x -> b}}");
    run_test("Solve[(x + a)/(x - b) == 2 && x != 0, x]",
             "{{x -> a + 2*b}}");
    run_test("Solve[Sqrt[x] == a && x != 0, x]",
             "{{x -> a^2}}");
    run_test("Solve[x^2 == a && x != b, x]",
             "{{x -> -Sqrt[a]}, {x -> Sqrt[a]}}");
    run_test("Solve[x^2 == a && a != 0, x]",
             "{{x -> -Sqrt[a]}, {x -> Sqrt[a]}}");
    run_test("Solve[x == a && x != a, x]",
             "{}");
    run_test("Solve[x == a && x != b, x]",
             "{{x -> a}}");
}

/* One variable, numeric coefficients: polynomial, rational, radical, inexact; removing some, none or all roots. */
static void test_solve_numeric(void) {
    run_test("Solve[x^2 == 1 && x != 1, x]",
             "{{x -> -1}}");
    run_test("Solve[x^2 == 1 && x != 2, x]",
             "{{x -> -1}, {x -> 1}}");
    run_test("Solve[x^2 == 4 && x != 2 && x != -2, x]",
             "{}");
    run_test("Solve[x^3 - 6 x^2 + 11 x - 6 == 0 && x != 2, x]",
             "{{x -> 1}, {x -> 3}}");
    run_test("Solve[x^3 == 1 && x != 1, x]",
             "{{x -> -(-1)^(1/3)}, {x -> (-1)^(2/3)}}");
    run_test("Solve[x^4 == 16 && x != 2, x]",
             "{{x -> -2}, {x -> -2*I}, {x -> 2*I}}");
    run_test("Solve[x^2 != 1 && x^2 == 1, x]",
             "{}");
    run_test("Solve[(x - 1) (x - 2) == 0 && x != 1, x]",
             "{{x -> 2}}");
    run_test("Solve[(x^2 - 1)/(x - 1) == 0 && x != -1, x]",
             "{}");
    run_test("Solve[1/x + 1/(x - 1) == 0 && x != 1/2, x]",
             "{}");
    run_test("Solve[Sqrt[x + 1] == 2 && x != 3, x]",
             "{}");
    run_test("Solve[Sqrt[x + 1] == 2 && x != 0, x]",
             "{{x -> 3}}");
    run_test("Solve[!(x == 1) && x^2 == 1, x]",
             "{{x -> -1}}");
    run_test("Solve[Not[x == 1 || x == -1] && x^4 == 1, x]",
             "{{x -> -I}, {x -> I}}");
    run_test("Solve[x^2 == 1 && Implies[x > 0, x != 1], x]",
             "{{x -> -1}}");
    run_test("Solve[x^2 == 1 && x != 1., x]",
             "{{x -> -1.0}}");
    run_test("Solve[x^2 == 2. && x != 0, x]",
             "{{x -> -1.4142135623730951}, {x -> 1.4142135623730951}}");
    run_test("Solve[{x^2 == 1, x != 1}, x]",
             "{{x -> -1}}");
    run_test("Solve[x^5 - x == 0 && x != 0, x]",
             "{{x -> -1}, {x -> 1}, {x -> -I}, {x -> I}}");
    run_test("Solve[2 x == 4 && x != 2, x]",
             "{}");
    run_test("Solve[f[1]^2 == 4 && f[1] != 2, f[1]]",
             "{{f[1] -> -2}}");
    run_test("Solve[x^2 == 4 && x != 2, x, VerifySolutions -> True]",
             "{{x -> -2}}");
    run_test("Solve[x^2 == 0.25 && x != 0.5, x]",
             "{{x -> -0.5}}");
    run_test("Solve[x^2 == 1 && x^3 != 1, x]",
             "{{x -> -1}}");
    run_test("Solve[x^3 == 8 && x != 2, x]",
             "{{x -> -2*(-1)^(1/3)}, {x -> 2*(-1)^(2/3)}}");
    run_test("Solve[x^2 == 2 x && x != 0, x]",
             "{{x -> 2}}");
    run_test("Solve[x^6 == 1 && x^2 != 1 && x^3 != 1, x]",
             "{{x -> (-1)^(1/3)}, {x -> -(-1)^(2/3)}}");
    run_test("Solve[Sqrt[x] + Sqrt[x + 5] == 5 && x != 4, x]",
             "{}");
}

/* Reduce: the exact set with parameter cases. */
static void test_reduce_parametric(void) {
    run_test("Reduce[{a x == b, x != 0}, x]",
             "a != 0 && x == b/a && b != 0 || a == 0 && b == 0 && x != 0");
    run_test("Reduce[a x == 0 && x != 1, x]",
             "a != 0 && x == 0 || a == 0 && -1 + x != 0");
    run_test("Reduce[a x == b && x != 1, x]",
             "a != 0 && x == b/a && a - b != 0 || a == 0 && b == 0 && -1 + x != 0");
    run_test("Reduce[{x^2 == a, x != 0}, x]",
             "x == -Sqrt[a] && a != 0 || x == Sqrt[a] && a != 0");
    run_test("Reduce[x^2 == 1 && x != a, x]",
             "x == -1 && 1 + a != 0 || x == 1 && -1 + a != 0");
    run_test("Reduce[{x^2 == a, x != Sqrt[a]}, x]",
             "x == -Sqrt[a] && a != 0");
    run_test("Reduce[x != a, x]",
             "a - x != 0");
    run_test("Reduce[x^2 == a^2 && x != a, x]",
             "x == -a && a != 0");
    /* 1 + Sqrt[a] never vanishes (Sqrt is principal); -1 + Sqrt[a] only at
     * a == 1: the conditions in solved form */
    run_test("Reduce[a x^2 == 1 && x != 1, x]",
             "a != 0 && x == -(1/Sqrt[a]) || a != 0 && x == 1/Sqrt[a] && -1 + a != 0");
    run_test("Reduce[x != 0 && x^2 == a && a != 0, x]",
             "x == -Sqrt[a] && a != 0 || x == Sqrt[a] && a != 0");
    run_test("Reduce[x^2 == a && x != 1, {x, a}]",
             "a == x^2 && -1 + x != 0");
    run_test("Reduce[x == 1/a && x != 1, x]",
             "a != 0 && x == a^(-1) && -1 + a != 0");
    run_test("Reduce[x^3 == a && x != 0, x]",
             "x == a^(1/3) && a != 0 || x == -((-1)^(1/3)*a^(1/3)) && a != 0 || x == (-1)^(2/3)*a^(1/3) && a != 0");
}

/* Reduce over the Complexes: multivariate inequations, Unequal chains, Not / Implies, families. */
static void test_reduce_complexes(void) {
    run_test("Reduce[x != y, {x, y}]",
             "x - y != 0");
    run_test("Reduce[x != y != z, {x, y, z}]",
             "(x - y)*(x - z)*(y - z) != 0");
    run_test("Reduce[!(x == 1), x]",
             "-1 + x != 0");
    run_test("Reduce[Not[x == 1 || x == 2], x]",
             "(-2 + x)*(-1 + x) != 0");
    run_test("Reduce[Implies[x == 1, y == 2], {x, y}]",
             "-1 + x != 0 || y == 2");
    run_test("Reduce[x != 1 && y != 2, {x, y}]",
             "-1 + x != 0 && -2 + y != 0");
    run_test("Reduce[Unequal[x, 1, 2], x]",
             "(-2 + x)*(-1 + x) != 0");
    run_test("Reduce[x^2 == 4 && x != 2, x]",
             "x == -2");
    run_test("Reduce[x != 2 && x^2 - 3 x + 2 == 0, x]",
             "x == 1");
    run_test("Reduce[x^2 != 1 && x^2 == 1, x]",
             "False");
    run_test("Reduce[x != I && x^2 == -1, x, Complexes]",
             "x == -I");
    run_test("Reduce[Sin[x] == 0 && x != 0, x]",
             "Element[C[1], Integers] && x == Pi + 2*Pi*C[1] || Element[C[1], Integers] && x == 2*Pi*C[1] && C[1] != 0");
    run_test("Reduce[{x + y == 2, x != y}, {x, y}]",
             "x == 2 - y && -1 + y != 0");
    run_test("Reduce[x y == 1 && x != 1, {x, y}]",
             "x != 0 && y == x^(-1) && -1 + x != 0");
    run_test("Reduce[x != 0 && x y == 1, {x, y}]",
             "x != 0 && y == x^(-1)");
    run_test("Reduce[Sin[x] != 0 && 0 < x < 10, x]",
             "0 < x < Pi || Pi < x < 2*Pi || 2*Pi < x < 3*Pi || 3*Pi < x < 10");
    run_test("Reduce[x != y && x + y == 1 && x - y == 3, {x, y}]",
             "x == 2 && y == -1");
    run_test("Reduce[x == 1 && x != 1, x]",
             "False");
    run_test("Reduce[x != 1 || x == 1, x]",
             "True");
    run_test("Reduce[(x - 1)/(x - 2) != 0 && x^2 == 4, x]",
             "x == -2");
    run_test("Reduce[1/x != 2, x]",
             "x*(-1 + 2*x) != 0");
    run_test("Reduce[x^2 == 1 && x^3 != 1, x]",
             "x == -1");
    run_test("Reduce[Sin[x] == 0 && x != 0 && x != Pi, x]",
             "Element[C[1], Integers] && x == Pi + 2*Pi*C[1] && C[1] != 0 || Element[C[1], Integers] && x == 2*Pi*C[1] && C[1] != 0");
    run_test("Reduce[x != y && x^2 == 1 && y^2 == 1, {x, y}]",
             "x == -1 && y == 1 || x == 1 && y == -1");
    run_test("Reduce[x != y && x y == 1, {x, y}]",
             "x != 0 && y == x^(-1) && (-1 + x)*(1 + x) != 0");
}

/* Reduce over the Reals and the Integers. */
static void test_reduce_reals_integers(void) {
    run_test("Reduce[x != 1 && x > 0, x, Reals]",
             "0 < x < 1 || x > 1");
    run_test("Reduce[x^2 != 1 && -2 < x < 2, x, Reals]",
             "-2 < x < -1 || -1 < x < 1 || 1 < x < 2");
    run_test("Reduce[Sin[x] != 0 && 0 < x < 10, x, Reals]",
             "0 < x < Pi || Pi < x < 2*Pi || 2*Pi < x < 3*Pi || 3*Pi < x < 10");
    run_test("Reduce[x != 0 && x^2 == 4, x, Reals]",
             "x == -2 || x == 2");
    run_test("Reduce[x != 1 && x^2 < 4, x, Reals]",
             "-2 < x < 1 || 1 < x < 2");
    run_test("Reduce[{x + y == 2, x != y}, {x, y}, Reals]",
             "x < 1 && y == 2 - x || x > 1 && y == 2 - x");
    run_test("Reduce[x^2 != 4 && x > 0, x, Reals]",
             "0 < x < 2 || x > 2");
    run_test("Reduce[Exp[x] != 1 && -1 < x < 1, x, Reals]",
             "-1 < x < 0 || 0 < x < 1");
    run_test("Reduce[x != 1 && x^2 < 10, x, Integers]",
             "x == -3 || x == -2 || x == -1 || x == 0 || x == 2 || x == 3");
    run_test("Reduce[x != 1 && x^2 == 1, x, Integers]",
             "x == -1");
    run_test("Reduce[x != 1 && 0 < x < 3, x, Integers]",
             "x == 2");
    run_test("Reduce[x != 0 && x^2 + y^2 == 25 && x > 0 && y > 0, {x, y}, Integers]",
             "x == 3 && y == 4 || x == 4 && y == 3");
    run_test("Reduce[x^2 == 4 && x != 2, x, Reals]",
             "x == -2");
    run_test("Reduce[x^2 == 4 && x != 2, x, Integers]",
             "x == -2");
}

/* NSolve and FindInstance agree with Solve. */
static void test_nsolve_findinstance(void) {
    run_test("NSolve[{x^2 == 2, x != Sqrt[2]}, x]",
             "{{x -> -1.4142135623730951}}");
    run_test("NSolve[x^3 - 6 x^2 + 11 x - 6 == 0 && x != 2, x]",
             "{{x -> 1.0}, {x -> 3.0}}");
    run_test("NSolve[{x y == y, x + y == 3, y != 0}, {x, y}]",
             "{{x -> 1.0, y -> 2.0}}");
    run_test("NSolve[x^2 == 1 && x != 1, x, Reals]",
             "{{x -> -1.0}}");
    run_test("NSolve[x^4 == 16 && x != 2, x]",
             "{{x -> -2.0}, {x -> 0.0 - 2.0*I}, {x -> 0.0 + 2.0*I}}");
    run_test("NSolve[Sin[x] == 0 && x != 0 && -4 < x < 4, x]",
             "{{x -> -3.141592653589793}, {x -> 3.141592653589793}}");
    run_test("FindInstance[x^2 == 1 && x != 1, x]",
             "{{x -> -1}}");
    run_test("FindInstance[{a x == b, x != 0}, {x, a, b}]",
             "{{x -> 1, a -> 0, b -> 0}}");
    run_test("FindInstance[x != 0 && x^2 == 4 && x > 0, x]",
             "{{x -> 2}}");
    run_test("NSolve[x^5 + x + 1 == 0 && x != 0, x] // Length",
             "5");
    run_test("NSolve[{x^2 + y^2 == 5, x y == 2, x != y}, {x, y}] // Length",
             "4");
    run_test("With[{s = FindInstance[x != y != z && x + y + z == 3, {x, y, z}]}, (x != y != z && x + y + z == 3) /. First[s]]",
             "True");
    run_test("With[{s = FindInstance[x^3 == 1 && x != 1, x]}, Simplify[(x^3 == 1 && x != 1) /. First[s]]]",
             "True");
}

/* Radical, Log and inverse-trig inequations.  Over the default domain an
 * equation or inequation is a statement about complex values: Sqrt[a] != 0
 * holds at a = -1 (Sqrt[-1] = I), so it is a != 0, not a > 0.  Only what
 * appears algebraically in an ordering inequality is real (Sqrt[a] != 0 &&
 * a < 5).  Over the Reals every value must be real, and a principal power
 * with a non-integer exponent is not real at a negative base (odd roots
 * included).  Checked on a grid of complex (default domain) and real points. */
static void test_reduce_radical_inequations(void) {
    run_test("Reduce[Sqrt[a] != 0, a]",
             "a != 0");
    run_test("Reduce[Sqrt[a] != 0, a, Reals]",
             "a > 0");
    run_test("Reduce[Sqrt[a] == 0, a]",
             "a == 0");
    run_test("Reduce[a^(1/3) != 0, a]",
             "a != 0");
    run_test("Reduce[a^(1/3) != 0, a, Reals]",
             "a > 0");
    run_test("Reduce[a^(1/3) > 0, a, Reals]",
             "a > 0");
    run_test("Reduce[a^(2/3) != 1, a, Reals]",
             "0 <= a < 1 || a > 1");
    run_test("Reduce[Log[a] != 0, a]",
             "-1 + a != 0");
    run_test("Reduce[Log[a] != 0, a, Reals]",
             "0 < a < 1 || a > 1");
    run_test("Reduce[Sqrt[a - 1] != 0, a]",
             "-1 + a != 0");
    run_test("Reduce[Sqrt[a^2 - 1] != 0, a]",
             "(-1 + a)*(1 + a) != 0");
    run_test("Reduce[Sqrt[a] != 1, a]",
             "-1 + a != 0");
    run_test("Reduce[Sqrt[a] != -1, a]",
             "True");
    run_test("Reduce[Sqrt[a] != 1, a, Reals]",
             "0 <= a < 1 || a > 1");
    run_test("Reduce[Log[x] != 1, x]",
             "-E + x != 0");
    run_test("Reduce[ArcSin[a] != 0, a]",
             "a != 0");
    run_test("Reduce[Sqrt[a] == I && a != 2, a]",
             "a == -1");
    run_test("Reduce[Sqrt[x] != 2 && x != 3, x]",
             "(-4 + x)*(-3 + x) != 0");
    run_test("Reduce[Sqrt[a] != 0 || a == 0, a]",
             "True");
    run_test("Reduce[Sqrt[a] != 0 && a < 5, a]",
             "a < 0 || 0 < a < 5");
    run_test("Reduce[Log[a] != 0 && a < 5, a]",
             "a < 1 || 1 < a < 5");
    run_test("Reduce[Sqrt[x] != y, {x, y}]",
             "Sqrt[x] - y != 0");
    run_test("Reduce[{x^2 == a, Sqrt[x] != 0}, x, Reals]",
             "a > 0 && x == Sqrt[a]");
}

/* One polynomial equation with real parameters over the Reals: the
 * leading-coefficient and discriminant case split, and a cylindrical
 * decomposition in one parameter for degree three and more; inequations and
 * inequalities imposed on every branch.  Each answer checked at every point
 * of a parameter grid against the parameter-free Reduce of the specialised
 * statement. */
static void test_reduce_real_parametric(void) {
    run_test("Reduce[a x == b, x, Reals]",
             "a != 0 && x == b/a || b == 0 && a == 0");
    run_test("Reduce[{a x == b, x != 0}, x, Reals]",
             "a != 0 && x == b/a && b != 0 || b == 0 && a == 0 && x != 0");
    run_test("Reduce[{a x == b, x > 0}, x, Reals]",
             "(a < 0 && b < 0 || a > 0 && b > 0) && x == b/a || b == 0 && a == 0 && x > 0");
    run_test("Reduce[x^2 + b x + c == 0, x, Reals]",
             "(c < 0 || c >= 0 && (b < -2*Sqrt[c] || b > 2*Sqrt[c])) && (x == (-b - Sqrt[b^2 - 4*c])/2 || x == (-b + Sqrt[b^2 - 4*c])/2) || c >= 0 && (b == -2*Sqrt[c] || b == 2*Sqrt[c]) && x == -1/2*b");
    run_test("Reduce[a x^2 + x + 1 == 0, x, Reals]",
             "(a < 0 || 0 < a < 1/4) && (x == (-1 - Sqrt[1 - 4*a])/(2*a) || x == (-1 + Sqrt[1 - 4*a])/(2*a)) || a == 1/4 && x == -2 || a == 0 && x == -1");
    run_test("Reduce[a x^3 + x + 1 == 0, x, Reals]",
             "a < -4/27 && x == Root[1 + #1 + a*#1^3 &, 1] || a == -4/27 && (x == -3/2 || x == 3) || -4/27 < a < 0 && (x == Root[1 + #1 + a*#1^3 &, 1] || x == Root[1 + #1 + a*#1^3 &, 2] || x == Root[1 + #1 + a*#1^3 &, 3]) || a == 0 && x == -1 || a > 0 && x == Root[1 + #1 + a*#1^3 &, 1]");
    run_test("Reduce[x^3 - 3 x + a == 0, x, Reals]",
             "a < -2 && x == Root[a - 3*#1 + #1^3 &, 1] || a == -2 && (x == -1 || x == 2) || -2 < a < 2 && (x == Root[a - 3*#1 + #1^3 &, 1] || x == Root[a - 3*#1 + #1^3 &, 2] || x == Root[a - 3*#1 + #1^3 &, 3]) || a == 2 && (x == -2 || x == 1) || a > 2 && x == Root[a - 3*#1 + #1^3 &, 1]");
    run_test("Reduce[x/a == 1, x, Reals]",
             "a != 0 && x == a");
    run_test("Reduce[a^2 x == a, x, Reals]",
             "a != 0 && x == a^(-1) || a == 0");
    run_test("Reduce[a (x - 1) (x - 2) == 0, x, Reals]",
             "a == 0 || x == 2 || x == 1");
    run_test("Reduce[{x^2 == a, x != b}, x, Reals]",
             "a > 0 && (b < -Sqrt[a] || b > -Sqrt[a]) && x == -Sqrt[a] || a > 0 && (b < Sqrt[a] || b > Sqrt[a]) && x == Sqrt[a] || a == 0 && x == 0 && b != 0");
    run_test("Reduce[{a x^2 == 1, x > 1/2}, x, Reals]",
             "0 < a < 4 && x == 1/Sqrt[a]");
}

/* Inequations under Modulus -> p: every solution is a residue tuple, so the
 * inequation is decided exactly mod p; a rational coefficient is read through
 * its modular inverse, and one whose denominator is not a unit mod p leaves
 * Solve unevaluated. */
static void test_modulus_inequations(void) {
    run_test("Solve[{x^2 == 1, x != 1}, x, Modulus -> 5]",
             "{{x -> 4}}");
    run_test("Reduce[{x^2 == 1, x != 1}, x, Modulus -> 5]",
             "x == 4");
    run_test("Solve[x != 1, x, Modulus -> 5]",
             "{{x -> 0}, {x -> 2}, {x -> 3}, {x -> 4}}");
    run_test("Reduce[{x + y == 1, x != y}, {x, y}, Modulus -> 3]",
             "x == 0 && y == 1 || x == 1 && y == 0");
    run_test("Solve[{x^2 + y^2 == 1, x != 0, y != 0}, {x, y}, Modulus -> 7]",
             "{{x -> 2, y -> 2}, {x -> 2, y -> 5}, {x -> 5, y -> 2}, {x -> 5, y -> 5}}");
    run_test("Solve[{x^2 == 1, x != 1/2}, x, Modulus -> 5]",
             "{{x -> 1}, {x -> 4}}");
    run_test("Solve[x == 1/2, x, Modulus -> 5]",
             "{{x -> 3}}");
    run_test("Solve[x^2 == 1/4, x, Modulus -> 5]",
             "{{x -> 2}, {x -> 3}}");
    run_test("Solve[{x^2 == 1, x != 1/5}, x, Modulus -> 5]",
             "Solve[{x^2 == 1, x != 1/5}, x, Modulus -> 5]");
    run_test("Solve[x^3 == x && x != 0, x, Modulus -> 6]",
             "{{x -> 1}, {x -> 2}, {x -> 3}, {x -> 4}, {x -> 5}}");
}

int main(void) {
    symtab_init();
    core_init();
    printf("Running inequation tests...\n");
    TEST(test_issue_319);
    TEST(test_solve_messages);
    TEST(test_solve_families);
    TEST(test_solve_multivariate);
    TEST(test_solve_alone_and_domains);
    TEST(test_solve_symbolic);
    TEST(test_solve_numeric);
    TEST(test_reduce_parametric);
    TEST(test_reduce_complexes);
    TEST(test_reduce_reals_integers);
    TEST(test_nsolve_findinstance);
    TEST(test_reduce_radical_inequations);
    TEST(test_reduce_real_parametric);
    TEST(test_modulus_inequations);
    printf("All inequation tests passed.\n");
    return 0;
}
