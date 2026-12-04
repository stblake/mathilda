/* test_latticereduce.c -- unit tests for LatticeReduce (LLL reduction).
 *
 * Coverage:
 *   - Exact reduced-basis output reproducing the documented examples.
 *   - Lattice invariants that hold regardless of the exact reduced basis:
 *       * Abs[Det] preserved (square lattices),
 *       * right null-space relations preserved (rectangular relation
 *         lattices, integer and Gaussian),
 *   - arbitrary-precision (10^20) integer-relation finding,
 *   - rational and Gaussian-rational entries,
 *   - single-vector / trivial cases,
 *   - argument and entry validation diagnostics (argx / matrix / latm).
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
    if (!e) { printf("Failed to parse: %s\n", input); ASSERT(0); }
    Expr* res = evaluate(e);
    char* res_str = expr_to_string_fullform(res);
    if (strcmp(res_str, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, res_str);
        ASSERT(0);
    } else {
        printf("PASS: %s -> %s\n", input, res_str);
    }
    free(res_str);
    expr_free(res);
    expr_free(e);
}

/* Exact reduced bases (these reproduce the documented Wolfram output). */
static void test_exact_bases(void) {
    run_test("LatticeReduce[{{1, 0, 0, 1345}, {0, 1, 0, 35}, {0, 0, 1, 154}}]",
             "List[List[0, 9, -2, 7], List[1, 1, -9, -6], List[1, -3, -8, 8]]");
    run_test("LatticeReduce[{{12, 2}, {13, 4}}]",
             "List[List[1, 2], List[9, -4]]");
    run_test("LatticeReduce[{{1, 0, 0, -1}, {0, 1, 0, -2}, {0, 0, 1, -3}}]",
             "List[List[1, 0, 0, -1], List[-1, 1, 0, -1], List[-1, -1, 1, 0]]");
    /* Single generator: already reduced. */
    run_test("LatticeReduce[{{3, 4}}]", "List[List[3, 4]]");
}

/* Abs[Det] (the lattice covolume) is preserved by reduction. */
static void test_determinant_invariant(void) {
    run_test("Abs[Det[{{12, 2}, {13, 4}}]] == "
             "Abs[Det[LatticeReduce[{{12, 2}, {13, 4}}]]]", "True");
    run_test("Abs[Det[{{8, 4, 7}, {8, 3, 6}, {7, 6, 5}}]] == "
             "Abs[Det[LatticeReduce[{{8, 4, 7}, {8, 3, 6}, {7, 6, 5}}]]]", "True");
    run_test("Abs[Det[{{1, 2, 3}, {4, 9, 5}, {7, 2, 11}}]] == "
             "Abs[Det[LatticeReduce[{{1, 2, 3}, {4, 9, 5}, {7, 2, 11}}]]]", "True");
    /* Rational lattice covolume preserved. */
    run_test("Abs[Det[{{1/2, 0}, {0, 1/3}}]] == "
             "Abs[Det[LatticeReduce[{{1/2, 0}, {0, 1/3}}]]]", "True");
}

/* Linear relations in the right null space survive reduction. */
static void test_relations_preserved(void) {
    /* a . {1,2,3,1} == {0,0,0};  the reduced basis must give the same. */
    run_test("Dot[LatticeReduce[{{1, 0, 0, -1}, {0, 1, 0, -2}, {0, 0, 1, -3}}], "
             "{1, 2, 3, 1}]", "List[0, 0, 0]");
    /* Gaussian relation lattice over Z[i]. */
    run_test("Dot[LatticeReduce[{{1, 0, Complex[-2, -3]}, {0, 1, Complex[-1, 1]}}], "
             "{Complex[2, 3], Complex[1, -1], 1}]", "List[0, 0]");
}

/* Arbitrary-precision (bignum) integer-relation finding: the leading
 * reduced vector recovers Pi/4 + ArcTan[1/239] - 4 ArcTan[1/5] == 0. */
static void test_bignum_relation(void) {
    run_test("First[LatticeReduce[{"
             "{1, 0, 0, 0, -100000000000000000000}, "
             "{0, 1, 0, 0, -78539816339744830962}, "
             "{0, 0, 1, 0, -19739555984988075837}, "
             "{0, 0, 0, 1, -418407600207472386}}]]",
             "List[0, 1, -4, 1, 0]");
}

/* Gaussian / rational structured output. */
static void test_gaussian_rational(void) {
    run_test("LatticeReduce[{{1/2, 0}, {0, 1/3}}]",
             "List[List[0, Rational[1, 3]], List[Rational[1, 2], 0]]");
}

/* Validation diagnostics: the call is left unevaluated. */
static void test_errors(void) {
    run_test("LatticeReduce[]", "LatticeReduce[]");
    run_test("LatticeReduce[{}]", "LatticeReduce[List[]]");
    run_test("LatticeReduce[{{1, 2}, {3, 4.5}}]",
             "LatticeReduce[List[List[1, 2], List[3, 4.5]]]");
    /* Non-rectangular (jagged). */
    run_test("LatticeReduce[{{1, 2}, {3}}]",
             "LatticeReduce[List[List[1, 2], List[3]]]");
    /* Symbolic entry. */
    run_test("LatticeReduce[{{1, x}, {0, 1}}]",
             "LatticeReduce[List[List[1, x], List[0, 1]]]");
    /* Linearly dependent generating set (two vectors in 1-D). */
    run_test("LatticeReduce[{{6}, {10}}]",
             "LatticeReduce[List[List[6], List[10]]]");
}

/* HermiteDecomposition[m] -> {u, r}: defining invariants (robust to the exact
 * HNF representative) -- u is unimodular and u . m == r, r has the HNF shape. */
static void test_hermite_decomposition(void) {
    /* Square: u . m == r and Abs[Det[u]] == 1. */
    run_test("With[{h = HermiteDecomposition[{{2, 3, 1}, {4, 1, 5}, {6, 2, 0}}]}, "
             "h[[1]] . {{2, 3, 1}, {4, 1, 5}, {6, 2, 0}} == h[[2]]]", "True");
    run_test("Abs[Det[HermiteDecomposition[{{2, 3, 1}, {4, 1, 5}, {6, 2, 0}}][[1]]]]",
             "1");
    /* Exact HNF (deterministic pivots): upper-triangular, positive pivots,
     * entries above each pivot reduced into [0, pivot). */
    run_test("HermiteDecomposition[{{2, 3, 1}, {4, 1, 5}, {6, 2, 0}}][[2]]",
             "List[List[2, 0, 10], List[0, 1, 21], List[0, 0, 36]]");
    /* Rectangular (m < n): still unimodular u with u . m == r. */
    run_test("With[{h = HermiteDecomposition[{{1, 2, 3}, {4, 5, 6}}]}, "
             "h[[1]] . {{1, 2, 3}, {4, 5, 6}} == h[[2]]]", "True");
    run_test("Abs[Det[HermiteDecomposition[{{1, 2, 3}, {4, 5, 6}}][[1]]]]", "1");
    /* Rectangular (m > n). */
    run_test("With[{h = HermiteDecomposition[{{2, 0}, {3, 5}, {1, 1}}]}, "
             "h[[1]] . {{2, 0}, {3, 5}, {1, 1}} == h[[2]]]", "True");
    /* Non-integer entry -> declines (unevaluated). */
    run_test("HermiteDecomposition[{{1, 2}, {3, 1/2}}]",
             "HermiteDecomposition[List[List[1, 2], List[3, Rational[1, 2]]]]");
}

/* Four rows and up on a real lattice: FLINT fmpz_lll, delta 0.99, eta 0.51.
 * Checked against definitions, not a pinned basis: the rows span the same
 * lattice (R = U M with U unimodular), and an exact Gram-Schmidt shows the
 * output is size-reduced (|mu| <= eta) and satisfies Lovasz at 0.99 -- so it
 * is also a delta = 3/4 basis. */
static void test_flint_route(void) {
    run_test("gso[b_] := Module[{bs = {}}, Do[AppendTo[bs, b[[i]] - Sum[(b[[i]] . bs[[j]])/(bs[[j]] . bs[[j]]) bs[[j]], "
             "{j, i - 1}]], {i, Length[b]}]; bs]; "
             "reducedQ[b_] := Module[{bs = gso[b], n = Length[b]}, "
             "And @@ Flatten[{Table[Abs[(b[[i]] . bs[[j]])/(bs[[j]] . bs[[j]])] <= 51/100, {i, n}, {j, i - 1}], "
             "Table[bs[[k]] . bs[[k]] >= (99/100 - ((b[[k]] . bs[[k - 1]])/(bs[[k - 1]] . bs[[k - 1]]))^2) "
             "bs[[k - 1]] . bs[[k - 1]] - 10^-6 bs[[k - 1]] . bs[[k - 1]], {k, 2, n}]}]]; True", "True");
    /* square lattices: unimodular change of basis, reduced */
    run_test("SeedRandom[11]; And @@ Table[With[{m = RandomInteger[{-10^6, 10^6}, {n, n}]}, "
             "With[{r = LatticeReduce[m]}, With[{u = r . Inverse[m]}, "
             "MatrixQ[u, IntegerQ] && Abs[Det[u]] == 1 && reducedQ[r]]]], {n, {4, 6, 10}}]", "True");
    /* a knapsack lattice: rows of [I | a], reduced and still in the lattice */
    run_test("SeedRandom[12]; With[{a = RandomInteger[2^60, 12]}, "
             "With[{m = Join[IdentityMatrix[12], Transpose[{a}], 2]}, With[{r = LatticeReduce[m]}, "
             "reducedQ[r] && MatrixQ[r[[All, ;; 12]] . Inverse[IdentityMatrix[12]], IntegerQ] && "
             "r[[All, 13]] === r[[All, ;; 12]] . a]]]", "True");
    /* rationals: scaling commutes with reduction */
    run_test("SeedRandom[13]; With[{m = RandomInteger[{-99, 99}, {5, 7}]}, LatticeReduce[m/7] === LatticeReduce[m]/7]",
             "True");
    run_test("With[{m = {{1/2, 1/3, 0, 0, 5}, {0, 1/5, 2/7, 0, 1}, {3, 0, 0, 1/11, 0}, {1, 1, 1, 1, 1/13}}}, "
             "With[{r = LatticeReduce[m]}, reducedQ[r] && Abs[Det[r[[All, ;; 4]] . Inverse[m[[All, ;; 4]]]]] == 1]]",
             "True");
    /* dependent rows and more rows than columns: LatticeReduce::dep, unevaluated */
    run_test("Quiet[Check[LatticeReduce[{{1, 2, 3, 4}, {2, 4, 6, 8}, {0, 1, 0, 0}, {0, 0, 1, 0}}], dep, "
             "LatticeReduce::dep]]", "dep");
    run_test("Quiet[Check[LatticeReduce[IdentityMatrix[5][[All, ;; 4]]], dep, LatticeReduce::dep]]", "dep");
}

int main(void) {
    symtab_init();
    core_init();

    test_exact_bases();
    test_determinant_invariant();
    test_relations_preserved();
    test_bignum_relation();
    test_gaussian_rational();
    test_errors();
    test_hermite_decomposition();
    test_flint_route();

    printf("\nAll LatticeReduce tests passed.\n");
    return 0;
}
