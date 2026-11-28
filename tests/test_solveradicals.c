/*
 * test_solveradicals.c
 *
 * Unit tests for the radicals specialist `Solve`SolveRadicalsEquality`
 * (src/solverad.c).  Covers:
 *   - single-base substitution (x^(p/q) for a single base in x)
 *   - rational input that needs Together-then-numerator preprocessing
 *   - multi-base elimination via Resultant chain (Sqrt[x+1] + Sqrt[x-1])
 *   - extraneous-root filtering (numerical verification at the tail)
 *   - empty-solution detection (Sqrt[...] == -1 in Reals)
 *   - parametric inputs (Solve::nongen)
 *
 * Each test pins down the FullForm of the surviving solution list, so
 * any regression -- in the substitution, the resultant elimination, or
 * the verifier -- will fail it.
 */

#include <stdio.h>
#include <assert.h>
#include <string.h>
#include <stdlib.h>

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

/* Sqrt[x] + 3 == 5  ->  x = 4.  Trivial: single Sqrt, no extraneous
 * roots.  Verifies the substitution u = Sqrt[x] -> Power[x, 1/2] is
 * detected and the resultant chain collapses to 4 - x. */
static void test_single_sqrt_constant_rhs(void) {
    run_test("Solve[Sqrt[x] + 3 == 5, x]",
             "List[List[Rule[x, 4]]]");
}

/* Sqrt[x] + 3 x == 5  ->  3 u^2 + u - 5 == 0 after u = Sqrt[x].
 * The negative-u branch back-substitutes to a spurious x; the verifier
 * must drop it.  Survivor: (31 - Sqrt[61]) / 18. */
static void test_sqrt_plus_linear_keeps_principal_branch(void) {
    run_test("Solve[Sqrt[x] + 3 x == 5, x]",
             "List[List[Rule[x, Times[Rational[1, 18], "
                  "Plus[31, Times[-1, Power[61, Rational[1, 2]]]]]]]]");
}

/* x - 8 Sqrt[x] + 15 == 0  ->  both u = 3 and u = 5 survive; x = 9
 * and x = 25 are both valid principal-branch roots. */
static void test_quadratic_in_sqrt(void) {
    run_test("Solve[x - 8 Sqrt[x] + 15 == 0, x]",
             "List[List[Rule[x, 9]], List[Rule[x, 25]]]");
}

/* Mixed exponents 1/2 and 1/4 of the same base x.  L = lcm(2, 4) = 4,
 * so u = x^(1/4).  Equation becomes u^2 + 3 u - 5 == 0.  One branch
 * survives verification: x = (311 - 57 Sqrt[29]) / 2. */
static void test_mixed_exponent_same_base(void) {
    run_test("Solve[Sqrt[x] + 3 x^(1/4) == 5, x]",
             "List[List[Rule[x, Times[Rational[1, 2], "
                  "Plus[311, Times[-57, Power[29, Rational[1, 2]]]]]]]]");
}

/* x^(2/3) - 3 x^(1/3) + 2 == 0.  Negative-q in the rational exponent;
 * u = x^(1/3) gives u^2 - 3 u + 2 == 0 -> u = 1 or 2 -> x = 1 or 8. */
static void test_cube_root_exponents(void) {
    run_test("Solve[x^(2/3) - 3 x^(1/3) + 2 == 0, x]",
             "List[List[Rule[x, 1]], List[Rule[x, 8]]]");
}

/* (x + Sqrt[x]) / Sqrt[x] + Sqrt[x] / (x + Sqrt[x]) == 4.  Rational
 * radical: Together-then-Numerator turns this into a polynomial in
 * x and u = Sqrt[x].  The resultant carries an extra x^2 factor;
 * verification drops x = 0 (denominator zero) and the conjugate
 * 4 - 2 Sqrt[3] root (residual ~2.31, not 0). */
static void test_rational_radical_extraneous_filter(void) {
    run_test("Solve[(x + Sqrt[x])/Sqrt[x] + Sqrt[x]/(x + Sqrt[x]) == 4, x]",
             "List[List[Rule[x, Plus[4, Times[2, Power[3, Rational[1, 2]]]]]]]");
}

/* x + Sqrt[x - 1] == 1.  Polynomial elimination yields x = 1 and x = 2;
 * only x = 1 survives back-substitution.  Confirms that the
 * verification step really runs against the *original* equation. */
static void test_extraneous_root_filter(void) {
    run_test("Solve[x + Sqrt[x - 1] == 1, x]",
             "List[List[Rule[x, 1]]]");
}

/* Two distinct radical bases.  The elimination chain processes one
 * Resultant per generator: first u_1 = Sqrt[x+1], then u_2 = Sqrt[x-1]. */
static void test_two_distinct_bases(void) {
    run_test("Solve[Sqrt[x + 1] + Sqrt[x - 1] == 3, x]",
             "List[List[Rule[x, Rational[85, 36]]]]");
}

/* A nested radical whose INNER generator is introduced first: x^(1/2) -> u_0,
 * then Sqrt[2 u_0^5 + 4 x^3] -> u_1 with side equation u_1^2 - 2 u_0^5 - 4 x^3.
 * The resultant chain must eliminate u_0 from that later side equation too, or
 * the internal $radu0$ placeholder leaks into a Root[] answer (and a spurious
 * Solve::nongen fires).  x = 1/3: both sides are 1/3 + 3^(-3/2). */
static void test_nested_inner_generator_first(void) {
    run_test("Solve[Sqrt[2 x^(5/2) + 4 x^3] == x + x^(3/2), x]",
             "List[List[Rule[x, 0]], List[Rule[x, Rational[1, 3]]]]");
}

/* Sqrt[x + 5] + Sqrt[x] == -1.  Both radicals are real-non-negative
 * on the real line, so the sum cannot equal -1.  Polynomial
 * elimination yields a candidate x = 4 (where Sqrt[9] + Sqrt[4] = 5);
 * verification drops it -- residual is +6, not 0.  Expected output:
 * the empty list. */
static void test_no_real_solution(void) {
    run_test("Solve[Sqrt[x + 5] + Sqrt[x] == -1, x]",
             "List[]");
}

/* Parametric input.  Solve cannot decide the sign of the residual
 * symbolically, so both branches survive and Solve::nongen is raised. */
static void test_parametric_nongen(void) {
    run_test("Solve[Sqrt[a x + c] + 3 x == 5, x]",
             "List["
             "List[Rule[x, Times[Rational[1, 18], "
                  "Plus[30, a, "
                       "Times[-1, Power[Plus[Power[Plus[-30, Times[-1, a]], 2], "
                                              "Times[-36, Plus[25, Times[-1, c]]]], "
                                        "Rational[1, 2]]]]]]], "
             "List[Rule[x, Times[Rational[1, 18], "
                  "Plus[30, a, "
                       "Power[Plus[Power[Plus[-30, Times[-1, a]], 2], "
                                  "Times[-36, Plus[25, Times[-1, c]]]], "
                             "Rational[1, 2]]]]]]]");
}

/* Regression: a rational-in-radical equation with a Power-valued, parametric
 * RHS used to HANG in verify_candidate -- N[] could not numericise the
 * free-parameter residual, and the Simplify fallback denested
 * Sqrt[q^4 x^2/(1+q^2)^2] unboundedly.  verify_candidate now returns
 * VERIFY_UNKNOWN (keep + Solve::nongen) for a free-parameter residual without
 * calling Simplify.  If this ever regresses it will hang, not misreport. */
static void test_hang_parametric_rational_radical(void) {
    /* the reference's form of the root, q^4 x^2/(1 + q^2)^2 (v0.6137) */
    run_test("Solve[Sqrt[t]/(x - Sqrt[t]) == q^2, t]",
             "List[List[Rule[t, Times[Power[q, 4], Power[Plus[1, Power[q, 2]], -2], "
             "Power[x, 2]]]]]");
}

/* Evaluate `input` and require the symbol True. */
static void run_true(const char* input) {
    run_test(input, "True");
}

/* Generic validity of a squared candidate.  Squaring p/Sqrt[1 + p^2] == u gives
 * p^2 (1 - u^2) == u^2, whose roots +-Sqrt[u^2 (1 - u^2)]/(1 - u^2) are each a
 * solution only where the sign of u agrees, so both used to be returned.  The
 * solution for generic (complex) u is u/Sqrt[1 - u^2]: p/Sqrt[1 + p^2] is then
 * u/(Sqrt[1 - u^2] Sqrt[1/(1 - u^2)]), which is u off the real rays |u| > 1,
 * while -u/Sqrt[1 - u^2] gives -u there and solves the equation only ON them.
 * The candidates are decided at sample points; the regional root is re-chosen
 * on its factors' branches (Sqrt[u^2 d] -> u Sqrt[d]) and kept if that form is
 * valid wherever the root was and further; a regional root covered by a wider
 * solution, and one valid at no point (after a further 48 confirmation points),
 * are dropped. */
static void test_generic_branch_selection(void) {
    run_test("Solve[p/Sqrt[1 + p^2] == u, p]",
             "List[List[Rule[p, Times[u, Power[Plus[1, Times[-1, Power[u, 2]]], "
             "Rational[-1, 2]]]]]]");
    run_test("Solve[x/Sqrt[1 - x^2] == u, x]",
             "List[List[Rule[x, Times[u, Power[Plus[1, Power[u, 2]], Rational[-1, 2]]]]]]");
    /* a solution on a region only (Re a > 0) is kept */
    run_test("Solve[Sqrt[x] == a, x]", "List[List[Rule[x, Power[a, 2]]]]");
    run_true("Length[Solve[Sqrt[x + a] - Sqrt[x] == 1, x]] == 1 && "
             "PossibleZeroQ[(x /. Solve[Sqrt[x + a] - Sqrt[x] == 1, x][[1]]) - (a - 1)^2/4]");
    /* both roots genuine for every parameter value: both kept */
    run_true("Sort[x /. Solve[Sqrt[x^2 + b] == Sqrt[a], x]] === Sort[{Sqrt[a - b], -Sqrt[a - b]}]");
    /* each root valid on its own region of (a, c), the + root only for Re a well
     * below 0 -- a region the base sample points miss and the confirmation
     * points (half of them near the real axis) find: both kept */
    run_true("Length[Solve[Sqrt[a x + c] + 3 x == 5, x]] == 2");
    /* the sampler, the rewrite and the redundancy pass hold no memory */
    assert_eval_leak_free("Quiet[Solve[p/Sqrt[1 + p^2] == u, p]]");
    assert_eval_leak_free("Quiet[Solve[Sqrt[a x + c] + 3 x == 5, x]]");
}

/* Isolation of the parameters: k p/Sqrt[1 + p^2] == w is solved as
 * p/Sqrt[1 + p^2] == t, t -> w/k.  Solving with k and w separately, the
 * quadratic formula fixes each radical's branch by k and w apart and yields
 * +-w/Sqrt[k^2 - w^2], each valid only on a region of (k, w); the solution's
 * branch follows the ratio w/k. */
static void test_isolated_parameters(void) {
    run_true("Module[{s = Solve[k p/Sqrt[1 + p^2] == w, p]}, Length[s] == 1 && "
             "PossibleZeroQ[(p /. s[[1]]) - (w/k)/Sqrt[1 - (w/k)^2]]]");
    /* the residual vanishes on both sides of k = 0 and off the real line */
    run_true("Module[{s = Solve[k p/Sqrt[1 + p^2] == w, p], r}, "
             "r = (k p/Sqrt[1 + p^2] - w) /. s[[1]]; "
             "AllTrue[{{k -> 2, w -> 1/3}, {k -> -2, w -> 1/3}, {k -> 3/2 + I, w -> -1/5 + 2 I}}, "
             "Abs[N[r /. #]] < 10^-12 &]]");
    assert_eval_leak_free("Quiet[Solve[k p/Sqrt[1 + p^2] == w, p]]");
    assert_symbols_stable("Quiet[Solve[k p/Sqrt[1 + p^2] == w, p]]", 3);
}

/* Isolation needs t = -b/a to move independently of F's own parameters.
 * 1/(2 a u) + Sqrt[1 + 4 a b u^2]/(2 a u) == y, cleared of u, is
 * Sqrt[1 + 4 a b u^2]/(2 a) - u y + 1/(2 a) == 0: t = -1/(2 a) shares a with
 * F, so the sampled (a, b, y, t) space is not reached by the parameters, and
 * the isolated route returned the branch-mixed pair
 * (4 a y +- 4 Sqrt[a^2 y^2])/(8 a (a y^2 - b)), the - one valid only where
 * Sqrt[a^2 y^2] == -a y (the PDE (a y^2 + b x^2) w_x + 2 b x y w_y == 0 got
 * an invariant that is 0 there).  Now: the single root y/(a y^2 - b). */
static void test_isolation_shared_parameter(void) {
    run_true("Module[{s = Quiet[Solve[y == 1/(2 a E^c) + Sqrt[1 + 4 a b E^(2 c)]/(2 a E^c), c]]}, "
             "Length[s] == 1 && FreeQ[s, Sqrt[a^2 y^2]] && "
             "PossibleZeroQ[Exp[Normal[c /. s[[1]]] /. C[1] -> 0] - y/(a y^2 - b)]]");
    run_true("Module[{s = Quiet[Solve[y == x (1/(2 a E^c x) + Sqrt[1 + 4 a b E^(2 c) x^2]/(2 a E^c x)), c]]}, "
             "Length[s] == 1 && "
             "PossibleZeroQ[Exp[Normal[c /. s[[1]]] /. C[1] -> 0] - y/(a y^2 - b x^2)]]");
    /* one parameter beside the isolated one: unchanged */
    run_true("Module[{s = Quiet[Solve[k p/Sqrt[1 + p^2] == w, p]]}, Length[s] == 1]");
    run_true("Module[{s = Quiet[DSolve[(a y^2 + b x^2) D[w[x, y], x] + 2 b x y D[w[x, y], y] == 0, "
             "w[x, y], {x, y}]], r}, Length[s] == 1 && "
             "(r = ((a y^2 + b x^2) D[w[x, y], x] + 2 b x y D[w[x, y], y]) /. "
             "w -> Function[{x, y}, Evaluate[(w[x, y] /. s[[1]]) /. C[1] -> (Sin[#] + #^2 &)]]; "
             "PossibleZeroQ[r])]");
}

/* A cleared denominator's zero is not a solution: the equation has no value
 * there.  w == (1 + Sqrt[1 + b t^2])/t squares to t (b t - w^2 t + 2 w) == 0,
 * and t -> 0 -- where the right-hand side is ComplexInfinity -- was returned
 * beside the genuine root, with a Power::infy message from the check. */
static void test_pole_candidate_rejected(void) {
    run_test("Solve[2 == (1 + Sqrt[1 + 3 t^2])/t, t]", "List[List[Rule[t, 4]]]");
    run_true("Check[Solve[2 == (1 + Sqrt[1 + 3 t^2])/t, t], $Failed] =!= $Failed");
    run_true("Module[{s = Quiet[Solve[w == (1 + Sqrt[1 + b t^2])/t, t]]}, "
             "Length[s] == 1 && PossibleZeroQ[(t /. s[[1]]) - 2 w/(w^2 - b)]]");
    run_true("Module[{s = Quiet[Solve[w == 1/(2 a u) + Sqrt[1 + 4 a b u^2]/(2 a u), u]]}, "
             "Length[s] == 1 && PossibleZeroQ[(u /. s[[1]]) - w/(a w^2 - b)]]");
    run_true("Solve[(x - 1)/(Sqrt[x] - 1) == 2, x] === {}");
    /* after the calls above have filled the solver's caches */
    assert_eval_leak_free("Quiet[Solve[w == 1/(2 a u) + Sqrt[1 + 4 a b u^2]/(2 a u), u]]");
}

/* The qualified builtin is directly callable: a quick smoke test
 * verifies the dispatch wiring registered the right entry. */
static void test_qualified_builtin(void) {
    run_test("Solve`SolveRadicalsEquality[Sqrt[x] + 3 == 5, x]",
             "List[List[Rule[x, 4]]]");
}

int main(void) {
    symtab_init();
    core_init();

    printf("Running solveradicals tests...\n");
    TEST(test_single_sqrt_constant_rhs);
    TEST(test_sqrt_plus_linear_keeps_principal_branch);
    TEST(test_quadratic_in_sqrt);
    TEST(test_mixed_exponent_same_base);
    TEST(test_cube_root_exponents);
    TEST(test_rational_radical_extraneous_filter);
    TEST(test_extraneous_root_filter);
    TEST(test_two_distinct_bases);
    TEST(test_no_real_solution);
    TEST(test_nested_inner_generator_first);
    TEST(test_parametric_nongen);
    TEST(test_hang_parametric_rational_radical);
    TEST(test_qualified_builtin);
    TEST(test_generic_branch_selection);
    TEST(test_isolated_parameters);
    TEST(test_isolation_shared_parameter);
    TEST(test_pole_candidate_rejected);

    printf("All solveradicals tests passed!\n");
    return 0;
}
