/* test_solve_radicals_reals.c
 *
 * Pinned-FullForm regression for Solve dropping EXTRANEOUS and NON-REAL
 * Root[] solutions.  Two fixes are exercised:
 *
 *   (A) src/solverad.c -- the radical-equation specialist now back-substitutes
 *       each Root[] candidate (N[] residual) instead of accepting it verbatim,
 *       so the branches of x^(1/lcm) that do not satisfy the original Sqrt /
 *       x^(p/q) are rejected in BOTH the Reals and the default Complexes domain.
 *
 *   (B) src/solve.c -- Solve's shared post-dispatch funnel drops any solution
 *       whose bound value is a provably non-real number when the domain is
 *       Reals / Integers / Rationals, covering irreducible polynomials and
 *       polynomial systems that emit complex Root[] objects/tuples.
 *
 * Regression origin: Solve[Sqrt[x] + 3 x^(1/3) == 5, x, Reals] returned three
 * Root[] objects (one real + two complex extraneous); Mathematica returns only
 * the single valid one.  Companion form-invariant coverage lives in the
 * "O-*" rows of tests/solve_corpus.m.
 */

#include <stdio.h>
#include <string.h>

#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

static void run_test(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    if (!e) {
        printf("FAIL: failed to parse: %s\n", input);
        ASSERT(0);
        return;
    }
    Expr* res = evaluate(e);
    char* res_str = expr_to_string_fullform(res);
    if (strcmp(res_str, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n",
               input, expected, res_str);
        free(res_str);
        expr_free(res);
        expr_free(e);
        ASSERT(0);
        return;
    }
    printf("PASS: %s -> %s\n", input, res_str);
    free(res_str);
    expr_free(res);
    expr_free(e);
}

/* The reported bug: the cleared resultant is the irreducible cubic
 * x^3 + 6 x^2 + 8625 x - 15625; only its real root (index 1) satisfies the
 * original equation.  Over Reals AND over the default domain, the two complex
 * roots must be gone. */
#define CUBIC_ROOT(k) \
    "Root[Function[Plus[-15625, Times[8625, Slot[1]], " \
    "Times[6, Power[Slot[1], 2]], Power[Slot[1], 3]]], " #k "]"

static void test_reported_cbrt_sqrt_reals(void) {
    run_test("Solve[Sqrt[x] + 3 x^(1/3) == 5, x, Reals]",
             "List[List[Rule[x, " CUBIC_ROOT(1) "]]]");
}

static void test_reported_cbrt_sqrt_default_domain(void) {
    /* Default (Complexes): the extraneous roots fail by NOT SATISFYING the
     * equation (residual O(1)), so Fix A alone must still trim to one. */
    run_test("Solve[Sqrt[x] + 3 x^(1/3) == 5, x]",
             "List[List[Rule[x, " CUBIC_ROOT(1) "]]]");
}

static void test_more_radical_cubics_reals(void) {
    run_test("Solve[Sqrt[x] + x^(1/3) == 3, x, Reals]",
             "List[List[Rule[x, Root[Function[Plus[-729, Times[297, Slot[1]], "
             "Times[-10, Power[Slot[1], 2]], Power[Slot[1], 3]]], 1]]]]");
    run_test("Solve[Sqrt[x] - x^(1/3) == 1, x, Reals]",
             "List[List[Rule[x, Root[Function[Plus[-1, Slot[1], "
             "Times[-10, Power[Slot[1], 2]], Power[Slot[1], 3]]], 1]]]]");
}

/* Irreducible polynomials over Reals: complex Root objects dropped (Fix B). */
static void test_poly_reals_single_real_root(void) {
    run_test("Solve[x^3 + 6 x^2 + 8625 x - 15625 == 0, x, Reals]",
             "List[List[Rule[x, " CUBIC_ROOT(1) "]]]");
    run_test("Solve[x^5 - x - 1 == 0, x, Reals]",
             "List[List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 1]]]]");
}

static void test_poly_reals_two_real_roots(void) {
    /* x^6 - x - 1 has exactly two real roots (indices 1 and 2). */
    run_test("Solve[x^6 - x - 1 == 0, x, Reals]",
             "List["
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 6]]], 1]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 6]]], 2]]]]");
}

/* No regression over the default (Complexes) domain: all roots retained. */
static void test_no_regression_complexes(void) {
    run_test("Solve[x^5 - x - 1 == 0, x]",
             "List["
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 1]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 2]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 3]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 4]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 5]]]]");
}

/* Reality filter is conservative: real radical values survive, symbolic /
 * parametric values (Sqrt[a], which is not provably non-real) survive, and a
 * genuinely-empty real set stays empty. */
static void test_reals_filter_conservative(void) {
    run_test("Solve[x^2 - 2 == 0, x, Reals]",
             "List[List[Rule[x, Times[-1, Power[2, Rational[1, 2]]]]], "
             "List[Rule[x, Power[2, Rational[1, 2]]]]]");
    run_test("Solve[x^2 == a, x, Reals]",
             "List[List[Rule[x, Times[-1, Power[a, Rational[1, 2]]]]], "
             "List[Rule[x, Power[a, Rational[1, 2]]]]]");
    run_test("Solve[x^2 + 1 == 0, x, Reals]", "List[]");
}

/* The explicit-number radical path (already correct before the fix) stays
 * correct: extraneous concrete root dropped. */
static void test_explicit_radical_extraneous(void) {
    run_test("Solve[Sqrt[x] == x - 2, x, Reals]", "List[List[Rule[x, 4]]]");
}

/* ------------------------------------------------------------------ *
 *  Rational powers of a negative base, and the real root Surd         *
 * ------------------------------------------------------------------ *
 * x^(p/q) is the PRINCIPAL power in every domain, as in the reference:
 * (-1)^(1/3) == 1/2 + Sqrt[3] I/2, so x^(1/3) == -1 has no solution even
 * over the Reals, whatever the parity of q.  The real root is Surd[x, q]:
 * Surd[x, 3] == -1 has x == -1, and the variables a Surd argument mentions
 * are real.  Expected values are the reference's. */

/* The principal reading of x^(p/q), odd and even q, Reals and default. */
static void test_principal_power_negative_base(void) {
    run_test("{(-1)^(1/3) == -1, Surd[-1, 3] == -1, (-8)^(1/3) == -2, Surd[-8, 3] == -2}",
             "List[False, True, False, True]");
    run_test("Solve[x^(1/3) == -1, x]", "List[]");
    run_test("Solve[x^(1/3) == -1, x, Reals]", "List[]");
    run_test("Solve[x^(1/5) == -2, x, Reals]", "List[]");
    run_test("Solve[(x - 1)^(1/3) == -2, x, Reals]", "List[]");
    run_test("Solve[x^(3/5) == -8, x, Reals]", "List[]");
    run_test("Solve[x^(3/5) == 8, x, Reals]", "List[List[Rule[x, 32]]]");
    run_test("Solve[x^(-1/3) == -2, x, Reals]", "List[]");
    run_test("Solve[x^(2/3) == 4, x, Reals]", "List[List[Rule[x, 8]]]");
    run_test("Solve[x^(1/3) + x == 0, x, Reals]", "List[List[Rule[x, 0]]]");
    run_test("Solve[x^(1/3) == x, x, Reals]", "List[List[Rule[x, 0]], List[Rule[x, 1]]]");
    /* even denominators */
    run_test("Solve[x^(1/2) == -1, x, Reals]", "List[]");
    run_test("Solve[x^(1/4) == 2, x, Reals]", "List[List[Rule[x, 16]]]");
    run_test("Solve[x^(3/4) == 8, x, Reals]", "List[List[Rule[x, 16]]]");
    /* NSolve reads them the same way; Surd is its real root */
    run_test("NSolve[x^(1/3) == -1, x, Reals]", "List[]");
    run_test("NSolve[x^(3/5) == -8, x, Reals]", "List[]");
    run_test("NSolve[Surd[x, 3] == -1, x, Reals]", "List[List[Rule[x, -1.0]]]");
}

/* Solve with Surd: every domain, nested, inverted, several Surds. */
static void test_surd_solve(void) {
    run_test("Solve[Surd[x, 3] == -1, x]", "List[List[Rule[x, -1]]]");
    run_test("Solve[Surd[x, 3] == -1, x, Reals]", "List[List[Rule[x, -1]]]");
    run_test("Solve[Surd[x, 3] == -1, x, Complexes]", "List[List[Rule[x, -1]]]");
    run_test("Solve[Surd[x, 5] == -2, x]", "List[List[Rule[x, -32]]]");
    run_test("Solve[Surd[x - 1, 3] == -2, x, Reals]", "List[List[Rule[x, -7]]]");
    run_test("Solve[Surd[x, 3] == x, x]",
             "List[List[Rule[x, -1]], List[Rule[x, 0]], List[Rule[x, 1]]]");
    run_test("Solve[Surd[x^2, 3] == 4, x]", "List[List[Rule[x, -8]], List[Rule[x, 8]]]");
    /* x = 8 I gives Surd[-64, 3] == -4, but a Surd argument's variable is real */
    run_test("Solve[Surd[x^2, 3] == -4, x]", "List[]");
    run_test("Solve[Surd[x, 3] == I, x]", "List[]");
    run_test("Solve[Surd[x, 3] == Sqrt[2], x]",
             "List[List[Rule[x, Times[2, Power[2, Rational[1, 2]]]]]]");
    run_test("Solve[Surd[x, -3] == -2, x]", "List[List[Rule[x, Rational[-1, 8]]]]");
    run_test("Solve[Surd[Surd[x, 3] + 1, 3] == -1, x]", "List[List[Rule[x, -8]]]");
    run_test("Solve[Surd[x, 3] + Surd[x, 5] == -2, x, Reals]", "List[List[Rule[x, -1]]]");
    /* a variable outside every Surd keeps the Complexes */
    run_test("Solve[Surd[x, 3] == -1 && y^2 == -1, {x, y}]",
             "List[List[Rule[x, -1], Rule[y, Complex[0, -1]]], "
             "List[Rule[x, -1], Rule[y, Complex[0, 1]]]]");
    run_test("Solve[Surd[x, 3] == -2, x, Integers]", "List[List[Rule[x, -8]]]");
    run_test("Solve[Surd[x, 3] == 3/2, x, Integers]", "List[]");
}

/* Even degree: the non-negative root, defined for a non-negative radicand. */
static void test_surd_even_degree(void) {
    run_test("Solve[Surd[x, 2] == -1, x]", "List[]");
    run_test("Solve[Surd[x, 4] == 2, x, Reals]", "List[List[Rule[x, 16]]]");
    run_test("Solve[Surd[x, 4] == -2, x]", "List[]");
    run_test("Solve[Surd[x, 2] == a, x, Reals]",
             "List[List[Rule[x, ConditionalExpression[Power[a, 2], GreaterEqual[a, 0]]]]]");
}

/* Every answer satisfies its equation under the real-root reading; an
 * undecidable parameter leaves the call unevaluated, never a guess. */
static void test_surd_substitution(void) {
    run_test("And @@ ((Surd[x, 3] == x) /. Solve[Surd[x, 3] == x, x])", "True");
    run_test("And @@ ((Surd[x^2, 3] == 4) /. Solve[Surd[x^2, 3] == 4, x])", "True");
    run_test("And @@ ((Surd[x - 1, 3] == -2) /. Solve[Surd[x - 1, 3] == -2, x, Reals])", "True");
    run_test("And @@ ((Surd[x, 3] + Surd[x, 5] == -2) /. "
             "Solve[Surd[x, 3] + Surd[x, 5] == -2, x, Reals])", "True");
    run_test("With[{s = Solve[Surd[x, 3] + x == 1, x, Reals]}, "
             "{Length[s], Abs[N[(Surd[x, 3] + x - 1) /. s[[1]]]] < 10^-12}]",
             "List[1, True]");
    run_test("Solve[Surd[x, 3] == y, x]", "Solve[Equal[Surd[x, 3], y], x]");
}

int main(void) {
    symtab_init();
    core_init();
    printf("Running solve radicals/reals tests...\n");
    TEST(test_reported_cbrt_sqrt_reals);
    TEST(test_reported_cbrt_sqrt_default_domain);
    TEST(test_more_radical_cubics_reals);
    TEST(test_poly_reals_single_real_root);
    TEST(test_poly_reals_two_real_roots);
    TEST(test_no_regression_complexes);
    TEST(test_reals_filter_conservative);
    TEST(test_explicit_radical_extraneous);
    TEST(test_principal_power_negative_base);
    TEST(test_surd_solve);
    TEST(test_surd_even_degree);
    TEST(test_surd_substitution);
    printf("All solve radicals/reals tests passed!\n");
    return 0;
}
