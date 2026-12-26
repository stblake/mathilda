/*
 * tests/test_matrank.c
 *
 * Unit tests for MatrixRank[m] (and the Method / Tolerance options).
 *
 * Verification strategies:
 *
 *   1. Exact comparison via run_test for cases where the rank is
 *      unambiguous (integer / rational / symbolic matrices).
 *
 *   2. Tolerance-aware numerical tests where the input matrix has
 *      machine-precision floats; we assert the rank value directly
 *      (it is an Integer in every case).
 *
 *   3. Methods (DivisionFreeRowReduction / OneStepRowReduction /
 *      Automatic) must all produce identical rank on the same input.
 *
 * Memory: every parse_expression / evaluate result is freed.  The
 * binary is intended to run under valgrind --leak-check=full with no
 * "definitely lost" bytes.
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

/* Compare FullForm representation. */
static void run_test(const char* input, const char* expected) {
    Expr* parsed = parse_expression(input);
    ASSERT(parsed != NULL);
    Expr* res = evaluate(parsed);
    char* res_str = expr_to_string_fullform(res);
    if (strcmp(res_str, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  got:      %s\n",
                input, expected, res_str);
        free(res_str);
        expr_free(res);
        expr_free(parsed);
        ASSERT(0);
    }
    printf("  PASS: %s -> %s\n", input, res_str);
    free(res_str);
    expr_free(res);
    expr_free(parsed);
}

/* Parse, evaluate, assert the result is the integer `expected`. */
static void assert_rank_eq(const char* src, int64_t expected) {
    Expr* parsed = parse_expression(src);
    ASSERT(parsed != NULL);
    Expr* res = evaluate(parsed);
    if (res->type != EXPR_INTEGER || res->data.integer != expected) {
        char* s = expr_to_string(res);
        fprintf(stderr, "FAIL: %s\n  expected: Integer %lld\n  got:      %s\n",
                src, (long long)expected, s);
        free(s);
        expr_free(res);
        expr_free(parsed);
        ASSERT(0);
    }
    printf("  PASS: %s -> %lld\n", src, (long long)expected);
    expr_free(res);
    expr_free(parsed);
}

/* ===================== Exact-form tests ===================== */

static void test_matrank_3x3_rank2(void) {
    /* Classic rank-2 matrix. */
    run_test("MatrixRank[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]", "2");
}

static void test_matrank_3x3_full(void) {
    run_test("MatrixRank[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]", "3");
}

static void test_matrank_symbolic_full(void) {
    /* Generic symbolic matrix: assumed full rank. */
    run_test("MatrixRank[{{a, b, c}, {d, e, f}, {g, h, i}}]", "3");
}

static void test_matrank_symbolic_2x2_dep(void) {
    /* {{a, b}, {2a, 2b}} -- row 2 = 2 * row 1. */
    run_test("MatrixRank[{{a, b}, {2 a, 2 b}}]", "1");
}

static void test_matrank_symbolic_2x2_indep(void) {
    /* {{a, b}, {c, d}} -- generic, no relation. */
    run_test("MatrixRank[{{a, b}, {c, d}}]", "2");
}

static void test_matrank_3x5_rect(void) {
    /* From the spec: {{0,5,2,4,4},{2,5,0,4,0},{5,1,5,4,5}} -> 3. */
    run_test("MatrixRank[{{0, 5, 2, 4, 4}, {2, 5, 0, 4, 0}, {5, 1, 5, 4, 5}}]",
             "3");
}

static void test_matrank_2x4_rect(void) {
    /* From the spec: {{2,2,3,4},{3,2,1,3}} -> 2. */
    run_test("MatrixRank[{{2, 2, 3, 4}, {3, 2, 1, 3}}]", "2");
}

static void test_matrank_zero_matrix(void) {
    run_test("MatrixRank[{{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}]", "0");
    run_test("MatrixRank[{{0, 0}, {0, 0}, {0, 0}}]", "0");
}

static void test_matrank_identity(void) {
    run_test("MatrixRank[IdentityMatrix[3]]", "3");
    run_test("MatrixRank[IdentityMatrix[5]]", "5");
    run_test("MatrixRank[IdentityMatrix[1]]", "1");
}

static void test_matrank_diag(void) {
    /* DiagonalMatrix{1,2,0,4} -> 3 (one zero on diagonal). */
    run_test("MatrixRank[DiagonalMatrix[{1, 2, 0, 4}]]", "3");
}

static void test_matrank_rational_full(void) {
    /* {{1, 1/2}, {1/3, 1/4}} -- det = 1/4 - 1/6 = 1/12 != 0 -> rank 2. */
    run_test("MatrixRank[{{1, 1/2}, {1/3, 1/4}}]", "2");
}

static void test_matrank_rational_dep(void) {
    /* {{1, 1/2, 1/3}, {2, 1, 2/3}} -- row 2 = 2 * row 1 -> rank 1. */
    run_test("MatrixRank[{{1, 1/2, 1/3}, {2, 1, 2/3}}]", "1");
}

static void test_matrank_4x4_rank3(void) {
    /* Standard {1..10..16} block with row sum dependency. */
    run_test("MatrixRank[{{1, 2, 3, 10}, {4, 5, 6, 11}, "
                       "{7, 8, 9, 12}, {13, 14, 15, 16}}]",
             "3");
}

static void test_matrank_bigint(void) {
    /* Two rows of large integers; second is 4 * first -> rank 1. */
    run_test("MatrixRank[{{100000000000000000001, 200000000000000000002}, "
             "{400000000000000000004, 800000000000000000008}}]",
             "1");
}

static void test_matrank_bigint_indep(void) {
    /* Two linearly independent rows of large integers -> rank 2. */
    run_test("MatrixRank[{{100000000000000000001, 200000000000000000002}, "
             "{300000000000000000005, 700000000000000000011}}]",
             "2");
}

static void test_matrank_1x3(void) {
    /* 1x3 non-zero row -> rank 1. */
    run_test("MatrixRank[{{1, 2, 3}}]", "1");
    /* 1x3 zero row -> rank 0. */
    run_test("MatrixRank[{{0, 0, 0}}]", "0");
}

static void test_matrank_3x1(void) {
    /* 3x1 non-zero -> rank 1. */
    run_test("MatrixRank[{{1}, {2}, {3}}]", "1");
    run_test("MatrixRank[{{0}, {0}, {0}}]", "0");
}

/* ===================== Method-option tests ===================== */

static void test_matrank_method_divfree(void) {
    run_test("MatrixRank[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, "
             "Method -> \"DivisionFreeRowReduction\"]",
             "2");
}

static void test_matrank_method_onestep(void) {
    run_test("MatrixRank[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, "
             "Method -> \"OneStepRowReduction\"]",
             "2");
}

static void test_matrank_method_cofactor(void) {
    /* Cofactor on a square non-singular matrix. */
    run_test("MatrixRank[{{1, 2}, {3, 4}}, Method -> \"CofactorExpansion\"]",
             "2");
    /* Cofactor on a singular matrix -- falls back to DivFree. */
    run_test("MatrixRank[{{1, 2}, {2, 4}}, Method -> \"CofactorExpansion\"]",
             "1");
}

static void test_matrank_method_automatic_symbol(void) {
    /* Bare Automatic symbol. */
    run_test("MatrixRank[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, "
             "Method -> Automatic]",
             "2");
}

static void test_matrank_method_automatic_string(void) {
    /* "Automatic" string. */
    run_test("MatrixRank[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, "
             "Method -> \"Automatic\"]",
             "2");
}

static void test_matrank_method_unknown(void) {
    /* Unknown method name: call left unevaluated. */
    run_test("MatrixRank[{{1, 2}}, Method -> \"NoSuchMethod\"]",
             "MatrixRank[List[List[1, 2]], Rule[Method, \"NoSuchMethod\"]]");
}

/* ===================== Tolerance-option tests ===================== */

static void test_matrank_real_full(void) {
    /* Generic real 3x3 with no near-collinearity -> rank 3. */
    assert_rank_eq("MatrixRank[{{1.25, 3.2, 3.2}, "
                              "{7.9, -1.4, 5.1}, "
                              "{1.1, 2.5, -1.5}}]", 3);
}

static void test_matrank_real_singular(void) {
    /* Row 3 = 2 * Row 1 + Row 2 -- rank 2 in exact arithmetic.  With
     * default machine tolerance on N[m] the third row vanishes. */
    assert_rank_eq("MatrixRank[{{1.5, 4.75, -3.2}, "
                              "{-1.7, 6.7, -9.3}, "
                              "{1.3, 16.2, -15.7}}]", 2);
}

static void test_matrank_inexact_symbolic_generic(void) {
    /* Machine reals beside free symbols: the generic rank, computed
     * numerically (the exact RowReduce path swelled for > 30 s on the 5 x 5). */
    assert_rank_eq("MatrixRank[{{a, 1.}, {1., a}}]", 2);
    assert_rank_eq("MatrixRank[{{a, 2. a}, {1., 2.}}]", 1);
    assert_rank_eq("MatrixRank[{{a, b}, {2. a, 2. b}}]", 1);
    assert_rank_eq("MatrixRank[{{0, 0, 0, 0, -4.636}, {4.167, 0, Sqrt[2], 0, 4.568}, "
                   "{0, -3.056, 2187240733513661918855063, 0, 0}, {-4.374, 0, 0, 0, 1 + a}, "
                   "{-7496072801268305484722308, -1.072, -1.87 - 1.67*I, 0, 0}}]", 4);
}

static void test_matrank_complex_dep(void) {
    /* {{1+I, 2, 3-2I}, {0, 4, 5I}, {1+I, 6, 3+3I}} - row 3 = row 1 + row 2,
     * so rank is 2. */
    assert_rank_eq("MatrixRank[{{1. + I, 2, 3 - 2 I}, "
                              "{0, 4, 5 I}, "
                              "{1. + I, 6, 3 + 3 I}}]", 2);
}

/* The spec's tolerance ladder: */
static void test_matrank_tolerance_spec(void) {
    /* Exact: full rank 3. */
    assert_rank_eq("MatrixRank[{{1, 1, 1}, {0, 10^-10, 0}, {0, 0, 10^-20}}]", 3);

    /* Machine-precision default: 10^-20 falls below default tolerance,
     * so the last row is treated as zero. */
    assert_rank_eq("MatrixRank[N[{{1, 1, 1}, "
                                "{0, 10^-10, 0}, "
                                "{0, 0, 10^-20}}]]", 2);

    /* Tolerance -> 0 with machine precision: all entries count. */
    assert_rank_eq("MatrixRank[N[{{1, 1, 1}, "
                                "{0, 10^-10, 0}, "
                                "{0, 0, 10^-20}}], Tolerance -> 0]", 3);

    /* Tolerance > 10^-10: only the first row survives. */
    assert_rank_eq("MatrixRank[N[{{1, 1, 1}, "
                                "{0, 10^-10, 0}, "
                                "{0, 0, 10^-20}}], Tolerance -> 10^-8]", 1);
}

/* Exact matrix with explicit Tolerance -> still works via numerical
 * path (since the integer-valued matrix is trivially convertible). */
static void test_matrank_exact_with_tolerance(void) {
    /* An exact matrix gets its exact rank: Tolerance does not apply to it
     * (reference: 1, 1, 2, 2).  It was an absolute pivot threshold, and
     * MatrixRank[{{1, 1}, {1, 1}}, Tolerance -> 2] was 0. */
    assert_rank_eq("MatrixRank[{{1, 1}, {1, 1}}, Tolerance -> 0]", 1);
    assert_rank_eq("MatrixRank[{{1, 1}, {1, 1}}, Tolerance -> 2]", 1);
    assert_rank_eq("MatrixRank[{{1, 0}, {0, 10^-20}}, Tolerance -> 10^-10]", 2);
    assert_rank_eq("MatrixRank[{{1/2, 0}, {0, 10^-30}}, Tolerance -> 1/10]", 2);
}

/* Issue #247: the rank of a machine matrix is the number of singular values
 * s_i > 0 with s_i >= tol s_1 (tol = 100 eps, or the Tolerance, relative to
 * s_1) -- the values SingularValueList keeps.  Reference values throughout. */
static void test_matrank_machine_singular_values(void) {
    /* the issue's two matrices */
    assert_rank_eq("MatrixRank[{{1., 1.}, {1., 1. + 1.*^-15}}]", 1);
    assert_rank_eq("Module[{s = {{1.7, -0.4, 0.3}, {0.2, 1.1, -0.9}, {-0.8, 0.5, 1.3}, "
                   "{0.6, -1.2, 0.7}, {1.4, 0.9, -0.1}}}, "
                   "MatrixRank[IdentityMatrix[5] - s . PseudoInverse[s]]]", 2);
    assert_rank_eq("Length[SingularValueList[{{1., 1.}, {1., 1. + 1.*^-15}}]]", 1);
    assert_rank_eq("MatrixRank[{{1., 1.}, {1., 1. + 1.*^-15}}, Tolerance -> 10^-10]", 1);
    /* the cut: 99.9 eps dropped, 100 eps kept, whatever the dimension */
    assert_rank_eq("MatrixRank[DiagonalMatrix[{1., 99.9 $MachineEpsilon}]]", 1);
    assert_rank_eq("MatrixRank[DiagonalMatrix[{1., 100 $MachineEpsilon}]]", 2);
    assert_rank_eq("MatrixRank[DiagonalMatrix[{3., 296 $MachineEpsilon}]]", 1);
    assert_rank_eq("MatrixRank[DiagonalMatrix[{3., 300 $MachineEpsilon}]]", 2);
    assert_rank_eq("MatrixRank[DiagonalMatrix[Join[ConstantArray[1., 99], {96 $MachineEpsilon}]]]", 99);
    assert_rank_eq("MatrixRank[DiagonalMatrix[Join[ConstantArray[1., 99], {104 $MachineEpsilon}]]]", 100);
    assert_rank_eq("Length[SingularValueList[DiagonalMatrix[{1., 50 $MachineEpsilon}]]]", 1);
    assert_rank_eq("MatrixRank[N[HilbertMatrix[12]]]", 10);
    assert_rank_eq("Length[SingularValueList[N[HilbertMatrix[12]]]]", 10);
    assert_rank_eq("MatrixRank[N[HilbertMatrix[14]]]", 11);
    /* an explicit Tolerance is relative to the largest singular value */
    assert_rank_eq("MatrixRank[DiagonalMatrix[{1000., 1.*^-10}], Tolerance -> 1.*^-12]", 1);
    assert_rank_eq("MatrixRank[DiagonalMatrix[{1.*^-3, 1.*^-10}], Tolerance -> 1.*^-8]", 2);
    assert_rank_eq("MatrixRank[{{1., 2.}, {3., 4.}}, Tolerance -> 0.07]", 1);
    assert_rank_eq("MatrixRank[{{1., 2.}, {3., 4.}}, Tolerance -> 2]", 0);
    assert_rank_eq("MatrixRank[{{1., 0.}, {0., 0.}}, Tolerance -> 0]", 1);
    assert_rank_eq("MatrixRank[{{0., 0.}, {0., 0.}}]", 0);
    /* exactly and numerically deficient, square and rectangular, complex */
    assert_rank_eq("MatrixRank[{{1., 2.}, {2., 4.}}]", 1);
    assert_rank_eq("MatrixRank[{{1., 2., 3.}, {4., 5., 6.}, {7., 8., 9.}}]", 2);
    assert_rank_eq("MatrixRank[{{1., 2.}, {3., 4.}, {5., 6.}}]", 2);
    assert_rank_eq("MatrixRank[{{1., 2., 3.}, {2., 4., 6.}}]", 1);
    assert_rank_eq("MatrixRank[{{1. + 2. I, 2.}, {2. + 4. I, 4.}}]", 1);
    assert_rank_eq("MatrixRank[{{1 + 2. I, 2.}, {2. + 4. I, 4. + 1.*^-15}}]", 1);
    assert_rank_eq("MatrixRank[{{1., Pi}, {2., 2 Pi + 1.*^-15}}]", 1);
    assert_rank_eq("MatrixRank[{{1.*^-200, 0.}, {0., 1.*^-200}}]", 2);
    assert_rank_eq("MatrixRank[{{1.*^300, 0.}, {0., 1.*^300}}]", 2);
    /* products of random factors: the rank of the product, at every size
     * (the elimination proof, the LAPACK path from 128, and the SVD) */
    assert_rank_eq("SeedRandom[5]; Table[MatrixRank[RandomReal[{-1, 1}, {n, n - 2}] . "
                   "RandomReal[{-1, 1}, {n - 2, n}]] - (n - 2), {n, {4, 10, 20, 60, 150, 300}}] "
                   "=== {0, 0, 0, 0, 0, 0} // Boole", 1);
    assert_rank_eq("SeedRandom[6]; Table[MatrixRank[RandomReal[{-1, 1}, {n, n}]] - n, "
                   "{n, {2, 7, 33, 90, 200}}] === {0, 0, 0, 0, 0} // Boole", 1);
    assert_rank_eq("SeedRandom[7]; Module[{m = RandomReal[{-1, 1}, {40, 7}] . RandomReal[{-1, 1}, {7, 90}]}, "
                   "{MatrixRank[m], MatrixRank[Transpose[m]], MatrixRank[m + 0. I], "
                   "Length[SingularValueList[m]]} === {7, 7, 7, 7} // Boole]", 1);
    /* NDArray and packed inputs agree with the List */
    assert_rank_eq("MatrixRank[NDArray[{{1., 1.}, {1., 1. + 1.*^-15}}]]", 1);
    assert_rank_eq("MatrixRank[Developer`ToPackedArray[N[HilbertMatrix[12]]]]", 10);
}

static void test_matrank_tolerance_rational(void) {
    /* Tolerance accepts rationals. */
    assert_rank_eq("MatrixRank[{{1, 1}, {1, 1}}, Tolerance -> 1/2]", 1);
}

static void test_matrank_tolerance_invalid(void) {
    /* Negative tolerance: call left unevaluated.  Symbolic tolerance
     * (e.g. Tolerance -> x) is also not accepted. */
    run_test("MatrixRank[{{1, 2}}, Tolerance -> -1]",
             "MatrixRank[List[List[1, 2]], Rule[Tolerance, -1]]");
    run_test("MatrixRank[{{1, 2}}, Tolerance -> y]",
             "MatrixRank[List[List[1, 2]], Rule[Tolerance, y]]");
}

static void test_matrank_method_and_tolerance(void) {
    /* Both options combined. */
    assert_rank_eq("MatrixRank[N[{{1, 1, 1}, {0, 10^-10, 0}, {0, 0, 10^-20}}], "
                  "Method -> Automatic, Tolerance -> 10^-8]", 1);
    /* Order independent. */
    assert_rank_eq("MatrixRank[N[{{1, 1, 1}, {0, 10^-10, 0}, {0, 0, 10^-20}}], "
                  "Tolerance -> 10^-8, Method -> Automatic]", 1);
}

/* ===================== Shape / arity errors ===================== */

static void test_matrank_arity(void) {
    run_test("MatrixRank[]", "MatrixRank[]");
}

static void test_matrank_non_matrix(void) {
    run_test("MatrixRank[x]", "MatrixRank[x]");
    run_test("MatrixRank[{}]", "MatrixRank[List[]]");
    run_test("MatrixRank[{1, 2, 3}]", "MatrixRank[List[1, 2, 3]]");
    /* 3-tensor (rank-3) input -- not a matrix. */
    run_test("MatrixRank[{{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}}]",
             "MatrixRank[List[List[List[1, 2], List[3, 4]], "
             "List[List[5, 6], List[7, 8]]]]");
}

/* ===================== Stress / docstring ===================== */

/* The same matrix returned by every method should give the same rank. */
static void test_matrank_method_agreement(void) {
    int64_t r_div, r_one, r_cof, r_auto;
    {
        Expr* p = parse_expression("MatrixRank[{{1, 2, 3}, {4, 5, 6}, "
                                  "{7, 8, 9}}, Method -> \"DivisionFreeRowReduction\"]");
        Expr* r = evaluate(p);
        ASSERT(r->type == EXPR_INTEGER);
        r_div = r->data.integer;
        expr_free(r);
        expr_free(p);
    }
    {
        Expr* p = parse_expression("MatrixRank[{{1, 2, 3}, {4, 5, 6}, "
                                  "{7, 8, 9}}, Method -> \"OneStepRowReduction\"]");
        Expr* r = evaluate(p);
        ASSERT(r->type == EXPR_INTEGER);
        r_one = r->data.integer;
        expr_free(r);
        expr_free(p);
    }
    {
        Expr* p = parse_expression("MatrixRank[{{1, 2, 3}, {4, 5, 6}, "
                                  "{7, 8, 9}}, Method -> \"CofactorExpansion\"]");
        Expr* r = evaluate(p);
        ASSERT(r->type == EXPR_INTEGER);
        r_cof = r->data.integer;
        expr_free(r);
        expr_free(p);
    }
    {
        Expr* p = parse_expression("MatrixRank[{{1, 2, 3}, {4, 5, 6}, "
                                  "{7, 8, 9}}]");
        Expr* r = evaluate(p);
        ASSERT(r->type == EXPR_INTEGER);
        r_auto = r->data.integer;
        expr_free(r);
        expr_free(p);
    }
    ASSERT(r_div == 2);
    ASSERT(r_one == 2);
    ASSERT(r_cof == 2);
    ASSERT(r_auto == 2);
    printf("  PASS: all four methods agree on rank=2\n");
}

/* Repeated calls -- exercise that no state accumulates and no leaks
 * occur over many invocations. */
static void test_matrank_repeated(void) {
    for (int i = 0; i < 25; i++) {
        Expr* p = parse_expression(
            "MatrixRank[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]");
        Expr* r = evaluate(p);
        ASSERT(r->type == EXPR_INTEGER);
        ASSERT(r->data.integer == 2);
        expr_free(r);
        expr_free(p);
    }
    printf("  PASS: 25 repeated MatrixRank calls\n");
}

/* Docstring registered via Information[MatrixRank]. */
static void test_matrank_docstring(void) {
    Expr* p = parse_expression("Information[MatrixRank]");
    Expr* r = evaluate(p);
    expr_free(r);
    expr_free(p);
    printf("  PASS: Information[MatrixRank] evaluated\n");
}

/* Radical entries over Q(a, b, c)(Sqrt[c]): the ansatz system of a
 * ParallelMixedTower integral over a parametric conic.  Bareiss elimination
 * divides c^2 by Sqrt[c]; exact_poly_div saw c, Sqrt[c] and c^(3/2) as three
 * independent generators, missed the quotient, and the unreduced fraction it
 * fell back to defeated the pivot zero tests (rank 7 and 8, NullSpace empty).
 * The true ranks are 6 and 6 (checked at random rational a, b, c). */
static const char* RADICAL_AUG = "{{-10 Sqrt[c], 3 b, 4 a Sqrt[c], 2 a b, 6 a^2 Sqrt[c], -5 a^2 b, 0, 1/4 a b^4 - 30 a^2 b^2 c - 40 a^3 c^2}, {4 b, 8 a Sqrt[c], 0, 4 a^2 Sqrt[c], -4 a^2 b, 0, 0, 17 a^2 b^3 Sqrt[c] + 28 a^3 b c^(3/2)}, {12 a Sqrt[c], -2 a b, 2 a^2 Sqrt[c], -3 a^2 b, 0, 0, 0, -9/4 a^2 b^4 - 6 a^3 b^2 c + 6 a^4 c^2}, {-4 a b, 0, -2 a^2 b, 0, 0, 0, 0, -3 a^3 b^3 Sqrt[c] + 2 a^4 b c^(3/2)}, {-2 a^2 Sqrt[c], -a^2 b, 0, 0, 0, 0, 0, 3/4 a^3 b^4 - 2 a^5 c^2}, {0, -8 Sqrt[c], 2 b, 0, 4 a b, 8 a^2 Sqrt[c], -6 a^2 b, -9 a b^3 Sqrt[c]}, {0, 0, -6 Sqrt[c], b, -4 a Sqrt[c], 6 a b, 10 a^2 Sqrt[c], 5/4 b^4 + 30 a b^2 c + 40 a^2 c^2}, {0, 0, 0, -4 Sqrt[c], 0, -8 a Sqrt[c], 8 a b, -5 b^3 Sqrt[c] - 28 a b c^(3/2)}, {0, 0, 0, 0, -2 Sqrt[c], -b, -12 a Sqrt[c], 6 b^2 c - 6 a c^2}, {0, 0, 0, 0, 0, 0, 2 Sqrt[c], 2 c^2}, {0, 0, 0, 0, 0, 0, -2 b, -2 b c^(3/2)}}";

static void test_matrank_symbolic_radicals(void) {
    char buf[8192];
    snprintf(buf, sizeof buf, "MatrixRank[%s]", RADICAL_AUG);
    assert_rank_eq(buf, 6);
    snprintf(buf, sizeof buf, "MatrixRank[%s[[All, 1 ;; 7]]]", RADICAL_AUG);
    assert_rank_eq(buf, 6);
    snprintf(buf, sizeof buf, "Length[NullSpace[%s]]", RADICAL_AUG);
    assert_rank_eq(buf, 2);
    snprintf(buf, sizeof buf, "Together[%s[[All, 1 ;; 7]] . LinearSolve[%s[[All, 1 ;; 7]], %s[[All, 8]]] - %s[[All, 8]]]",
             RADICAL_AUG, RADICAL_AUG, RADICAL_AUG, RADICAL_AUG);
    run_test(buf, "List[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]");
}

/* The native RREF over Q(t)(radicals) (flint_mpoly_mat_rref): a radical of a
 * symbol, and a radical of a compound base made free by eliminating a variable
 * it is linear in, agree with the classical elimination (forced by ZeroTest);
 * Sqrt[2] and Sqrt[a^2 + b^2] (no linear variable) stay on the classical path. */
static void test_rowreduce_native_radicals(void) {
    const char* ms[] = {
        "{{Sqrt[c], 1, a}, {c, b, 2}}",
        "{{Sqrt[a + b], 1, a}, {b, Sqrt[a + b] c, 2}}",
        "{{Sqrt[a x^2 + b], x, 1}, {1, Sqrt[a x^2 + b], a}}",
        "{{(a + b)^(1/3), 1, 0}, {1, (a + b)^(2/3), 1}}",
        "{{Sqrt[c], Sqrt[(a - 1) b^2 + c], 1}, {c, a, b}, {1, Sqrt[c], (a - 1) b^2 + c}}",
        "{{Sqrt[a^2 + b^2], 1}, {1, a}}",
        "{{Sqrt[2] x, 1, 3}, {1, x, Sqrt[2]}}",
    };
    char buf[1024];
    for (size_t i = 0; i < sizeof ms / sizeof ms[0]; i++) {
        snprintf(buf, sizeof buf,
                 "Union[Flatten[Together[RowReduce[%s] - RowReduce[%s, ZeroTest -> (Together[#] === 0 &)]]]]",
                 ms[i], ms[i]);
        run_test(buf, "List[0]");
    }
    run_test("RowReduce[{{Sqrt[c], c}, {c, c^(3/2)}}]", "List[List[1, Power[c, Rational[1, 2]]], List[0, 0]]");
}

int main(void) {
    symtab_init();
    core_init();

    printf("Running MatrixRank tests...\n");

    /* Exact-form. */
    TEST(test_matrank_3x3_rank2);
    TEST(test_matrank_3x3_full);
    TEST(test_matrank_symbolic_full);
    TEST(test_matrank_symbolic_2x2_dep);
    TEST(test_matrank_symbolic_2x2_indep);
    TEST(test_matrank_3x5_rect);
    TEST(test_matrank_2x4_rect);
    TEST(test_matrank_zero_matrix);
    TEST(test_matrank_identity);
    TEST(test_matrank_diag);
    TEST(test_matrank_rational_full);
    TEST(test_matrank_rational_dep);
    TEST(test_matrank_symbolic_radicals);
    TEST(test_rowreduce_native_radicals);
    TEST(test_matrank_4x4_rank3);
    TEST(test_matrank_bigint);
    TEST(test_matrank_bigint_indep);
    TEST(test_matrank_1x3);
    TEST(test_matrank_3x1);

    /* Method. */
    TEST(test_matrank_method_divfree);
    TEST(test_matrank_method_onestep);
    TEST(test_matrank_method_cofactor);
    TEST(test_matrank_method_automatic_symbol);
    TEST(test_matrank_method_automatic_string);
    TEST(test_matrank_method_unknown);

    /* Tolerance / numerical. */
    TEST(test_matrank_real_full);
    TEST(test_matrank_real_singular);
    TEST(test_matrank_complex_dep);
    TEST(test_matrank_tolerance_spec);
    TEST(test_matrank_exact_with_tolerance);
    TEST(test_matrank_machine_singular_values);
    TEST(test_matrank_inexact_symbolic_generic);
    TEST(test_matrank_tolerance_rational);
    TEST(test_matrank_tolerance_invalid);
    TEST(test_matrank_method_and_tolerance);

    /* Errors. */
    TEST(test_matrank_arity);
    TEST(test_matrank_non_matrix);

    /* Stress / docs. */
    TEST(test_matrank_method_agreement);
    TEST(test_matrank_repeated);
    TEST(test_matrank_docstring);

    printf("All MatrixRank tests passed!\n");
    symtab_clear();
    return 0;
}
