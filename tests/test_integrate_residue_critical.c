/* test_integrate_residue_critical.c
 *
 * Regression tests for the residue method on integrands with a symbolic
 * parameter whose enclosed poles change across the assumed region, and for the
 * two lower-layer faults found with it.
 *
 *   1. Expand left a sum created by a radical collapse undistributed:
 *      Expand[(1 + Sqrt[1 - 4 a])^4] carried a stray 4 (1 - 4 a), so a
 *      cancelling constant term was not recognised as 0.
 *   2. Residue at a DOUBLE pole whose location is a parametric radical read
 *      the shifted denominator's unrecognised-zero constant term as nonzero,
 *      took the point for an analytic one and returned 0;
 *      Integrate[1/(1 + (x - a/x)^2)^2, {x, -Infinity, Infinity}, ...] was 0.
 *   3. The residue stage classified the poles at one representative point
 *      (a = 1.32 for a > 0) and returned that closed form for the whole region;
 *      for 1/(1 + (x - a/x)^2) the upper-half-plane root labels change at
 *      a = 1/4, so the answer was -4.44 at a = 1/8 (true value Pi).  The stage
 *      now cuts each parameter's interval at the real zeros of the pole
 *      polynomial's discriminant (and leading coefficient), re-derives the
 *      value on every piece and answers with a Piecewise (or a
 *      ConditionalExpression where a piece diverges).
 *
 * Every closed form is checked against NIntegrate at several parameter values,
 * on both sides of each critical value and at the critical value itself.
 * Method -> "Residue" pins the stage (the Glasser stage ahead of it now
 * answers the first family itself).
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static Expr* run(const char* input) {
    Expr* p = parse_expression(input);
    if (!p) { fprintf(stderr, "FAIL (parse): %s\n", input); exit(1); }
    Expr* r = evaluate(p);
    expr_free(p);
    return r;
}

static void check_eq(const char* input, const char* expected) {
    Expr* r = run(input);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0)
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(r);
}

static void check_true(const char* input) { check_eq(input, "True"); }

static void define_helpers(void) {
    Expr* r = run(
        /* whole line, split at 0 (the removable point of the a/x forms) */
        "(rcLine[f_] := NIntegrate[f, {x, -Infinity, 0}] + NIntegrate[f, {x, 0, Infinity}];"
        /* the residue stage's value r for f, against NIntegrate at every value
         * of a in vals; r must have closed */
        " rcAgree[r_, f_, vals_, line_] := Head[r] =!= Integrate &&"
        "   And @@ Table[Abs[N[r /. a -> v] - If[line, rcLine[f /. a -> v],"
        "     NIntegrate[f /. a -> v, {x, 0, Infinity}]]] < 10^-6, {v, vals}];"
        " rcRes[f_] := Integrate[f, {x, -Infinity, Infinity}, Assumptions -> a > 0,"
        "   Method -> \"Residue\"]; Null)");
    expr_free(r);
}

/* ---- 1. Expand distributes a sum created by a radical collapse ---------- */
static void test_expand_radical_collapse(void) {
    check_true("Expand[(1 + Sqrt[1 - 4 a])^4] === "
               "Expand[8 + 8 Sqrt[1 - 4 a] - 32 a - 16 a Sqrt[1 - 4 a] + 16 a^2]");
    check_eq("Expand[((1 + Sqrt[1 - 4 a])/2)^2 - (1 + Sqrt[1 - 4 a])/2 + a]", "0");
    /* the radicand itself unexpanded, as Solve writes it */
    check_true("Expand[(w + Sqrt[(1 - 2 a)^2 - 4 a^2])^2] === "
               "Expand[w^2 + 2 w Sqrt[(1 - 2 a)^2 - 4 a^2] + 1 - 4 a]");
    check_eq("Expand[Sqrt[(1 - 2 a)^2 - 4 a^2]^2 - 1 + 4 a]", "0");
    /* unchanged elsewhere */
    check_eq("Expand[(1 + Sqrt[1 - 4 a])^2]", "2 + 2 Sqrt[1 - 4 a] - 4 a");
    check_eq("Expand[(a + b)^2 (1 + x), x]", "(a + b)^2 + (a + b)^2 x");
}

/* ---- 2. Residue at a double pole with a parametric radical location ----- */
static void test_double_pole_residue(void) {
    /* f = 1/((x - r1)^2 (x - r2)^2): Res at r1 is -2/(r1 - r2)^3 */
    check_true("Abs[N[(Residue[1/(x^2 - x + a)^2, {x, (1 + Sqrt[1 - 4 a])/2}] + "
               "2/Sqrt[1 - 4 a]^3) /. a -> 1/10]] < 10^-10");
    check_true("Residue[1/(x^2 - x + a)^2, {x, (1 + Sqrt[1 - 4 a])/2}] =!= 0");
    /* the nested-radical poles of 1/(1 + (x - a/x)^2)^2 */
    check_true("With[{r0 = Sqrt[(-1 + 2 a + Sqrt[(1 - 2 a)^2 - 4 a^2])/2]},"
               " Abs[N[Residue[1/(1 + (x - a/x)^2)^2, {x, r0}] /. a -> 13/10] - "
               "N[Residue[1/(1 + (x - 13/(10 x))^2)^2, {x, r0 /. a -> 13/10}]]] < 10^-10]");
}

/* ---- 3. critical values of the parameter ------------------------------- */
static void test_critical_split(void) {
    /* the reported family (rational form of 1/(1 + (x - a/x)^2)): Pi for all
     * a > 0, critical value a = 1/4 */
    check_true("rcAgree[rcRes[1/(1 + (x - a/x)^2)], 1/(1 + (x - a/x)^2),"
               " {1/8, 1/5, 1/4, 1/2, 2}, True]");
    check_true("rcAgree[rcRes[x^2/(x^4 + (1 - 2 a) x^2 + a^2)],"
               " x^2/(x^4 + (1 - 2 a) x^2 + a^2), {1/8, 1/5, 1/4, 1/2, 2}, True]");
    /* a value that genuinely depends on a, on both sides of a = 1/4 */
    check_true("rcAgree[rcRes[1/(x^4 + (1 - 2 a) x^2 + a^2)],"
               " 1/(x^4 + (1 - 2 a) x^2 + a^2), {1/8, 1/5, 1/4, 1/2, 2}, True]");
    /* the squared form (double poles; was 0 everywhere) */
    check_true("rcAgree[rcRes[1/(1 + (x - a/x)^2)^2], 1/(1 + (x - a/x)^2)^2,"
               " {1/8, 1/5, 1/4, 1/2, 2}, True]");
    /* a scaled shift: critical value a = 1/8 */
    check_true("rcAgree[rcRes[1/(1 + (2 x - a/x)^2)], 1/(1 + (2 x - a/x)^2),"
               " {1/16, 1/10, 1/8, 1/2, 2}, True]");
    /* the half-line */
    check_true("rcAgree[Integrate[x^2/(x^4 + (1 - 2 a) x^2 + a^2), {x, 0, Infinity},"
               " Assumptions -> a > 0], x^2/(x^4 + (1 - 2 a) x^2 + a^2),"
               " {1/8, 1/5, 1/4, 1/2, 2}, False]");
    /* the plain Integrate (Glasser) answer is unchanged */
    check_eq("Integrate[1/(1 + (x - a/x)^2), {x, -Infinity, Infinity}, Assumptions -> a > 0]",
             "Pi");
}

/* A piece on which the integral diverges is cut out of the answer's region. */
static void test_divergent_piece(void) {
    check_eq("Integrate[1/(x^2 + a - 1), {x, -Infinity, Infinity}, Assumptions -> a > 0,"
             " Method -> \"Residue\"]",
             "ConditionalExpression[(I Pi)/Sqrt[1 - a], a > 1]");
    check_true("Abs[N[(I Pi)/Sqrt[1 - a] /. a -> 3] - "
               "NIntegrate[1/(x^2 + 2), {x, -Infinity, Infinity}]] < 10^-8");
}

/* Two parameters: the critical values of each slice leave the value alone
 * when it is one analytic form over the region. */
static void test_two_parameters(void) {
    check_eq("Integrate[1/((x^2 + a^2) (x^2 + b^2)), {x, -Infinity, Infinity},"
             " Assumptions -> a > 0 && b > 0]",
             "Pi/(a^2 b + a b^2)");
}

int main(void) {
    symtab_init();
    core_init();
    define_helpers();

    TEST(test_expand_radical_collapse);
    TEST(test_double_pole_residue);
    TEST(test_critical_split);
    TEST(test_divergent_piece);
    TEST(test_two_parameters);

    printf("All integrate_residue_critical tests passed.\n");
    return 0;
}
