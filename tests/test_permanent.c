/* test_permanent.c - Permanent[m], Modulus, Method, every arithmetic family.
 *
 * The oracle throughout is the definition itself: the sum over all
 * permutations, brute[m] below, for n <= 6.  Every method must agree with it
 * in every arithmetic family (exact, Z/p, machine real/complex, MPFR,
 * symbolic, number field), and the machine surfaces (List, packed, NDArray,
 * Compile) must agree bit for bit.  Leak checks use the allocation ledger
 * (assert_eval_leak_free).
 */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <fcntl.h>
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

static void T(const char* in, const char* want) { assert_eval_eq(in, want, 0); }
static void TRUE_(const char* in) { assert_eval_eq(in, "True", 0); }

static void define_helpers(void) {
    T("brute[m_] := Total[Times @@ MapThread[Part, {m, #}] & /@ Permutations[Range[Length[m]]]]; Null", "Null");
    T("meths = {\"MemoizedExpansion\", \"MixedCoefficient\", \"Glynn\", \"Ryser\", Automatic}; Null", "Null");
    T("allm[m_, opts___] := (Permanent[m, Method -> #, opts] & /@ meths); Null", "Null");
}

static void test_reference_examples(void) {
    T("Permanent[{{a, b}, {c, d}}]", "b c + a d");
    T("Permanent[{{7, 3, 1}, {9, 51, 11}, {1, 38, 0}}]", "3352");
    TRUE_("Permanent[Table[Subscript[a, i, j], {i, 3}, {j, 3}]] === Expand[brute[Table[Subscript[a, i, j], {i, 3}, {j, 3}]]]");
    T("Length[Permanent[Table[Subscript[a, i, j], {i, 3}, {j, 3}]]]", "6");
    T("Permanent[HilbertMatrix[5]]", "32104903/470400000");
    TRUE_("Abs[Permanent[N[HilbertMatrix[5]]] - 0.0682502] < 10^-7 && MachineNumberQ[Permanent[N[HilbertMatrix[5]]]]");
    T("Permanent[N[HilbertMatrix[5], 40]]", "0.06825021896258503401360544217687074829932");
    T("Permanent[N[HilbertMatrix[10], 40]]", "0.001258656995104424682846147525760662111784");
    TRUE_("Equal @@ (Permanent[N[HilbertMatrix[10], 40], Method -> #] & /@ "
          "{\"MemoizedExpansion\", \"MixedCoefficient\", \"Glynn\", \"Ryser\"})");
    TRUE_("Table[Permanent[ConstantArray[1, {n, n}]], {n, 10}] === Table[n!, {n, 10}]");
    /* derangements: D(n) = Round[n!/E] (Subfactorial) */
    TRUE_("Table[Permanent[ConstantArray[1, {n, n}] - IdentityMatrix[n]], {n, 10}] === "
          "{0, 1, 2, 9, 44, 265, 1854, 14833, 133496, 1334961}");
    T("Permanent[Table[If[MemberQ[{{3, 5, 6, 7}, {3, 7}, {1, 2, 4, 5, 7}, {3}, {1, 3, 6}, {1, 5, 7}, "
      "{1, 2, 3, 6}}[[i]], j], 1, 0], {i, 7}, {j, 7}]]", "2");
    T("Table[Expand[Permanent[Array[\\[FormalX][#1 - #2, 1] \\[FormalX][#1 + #2, 2] &, {n, n}]]] /. "
      "{\\[FormalX][__]^_ :> 0, \\[FormalX][__] :> 1}, {n, 1, 7}]", "{1, 0, 0, 2, 10, 4, 40}");
}

static void test_graph_polynomials(void) {
    T("pp[g_, x_] := With[{n = VertexCount[g]}, Permanent[x IdentityMatrix[n] - AdjacencyMatrix[g]]]; Null", "Null");
    TRUE_("And @@ Table[Simplify[pp[PathGraph[Range[n]], x] == Fibonacci[n + 1, x]], {n, 2, 10}]");
    TRUE_("And @@ Table[Simplify[pp[CycleGraph[n], x] == Fibonacci[n + 1, x] + Fibonacci[n - 1, x] + 2 (-1)^n], {n, 3, 10}]");
}

static void test_fourier_number_field(void) {
    T("fmat[n_Integer] := Table[Exp[2 Pi I (j - 1) (k - 1)/n], {j, n}, {k, n}]; Null", "Null");
    T("Table[Simplify[Permanent[fmat[n]]], {n, 2, 10, 2}]", "{0, 0, 0, 0, 0}");
    T("Table[RootReduce[Permanent[fmat[n]]], {n, 3, 11, 2}]", "{-3, -5, -105, 81, 6765}");
    T("With[{p = 13}, Mod[{RootReduce[Permanent[fmat[p]]], p!}, p^3]]", "{2184, 2184}");
    TRUE_("And @@ (RootReduce[# - (-105)] === 0 & /@ allm[fmat[7]])");
    TRUE_("RootReduce[Permanent[{{Sqrt[2], 1}, {1, Sqrt[3]}}] - (1 + Sqrt[6])] === 0");
}

static void test_methods_vs_definition(void) {
    T("SeedRandom[42]; Null", "Null");
    /* exact integer, 0-1, rational, Gaussian, symbolic */
    TRUE_("And @@ Flatten[Table[With[{ms = {RandomInteger[{-9, 9}, {n, n}], RandomInteger[{0, 1}, {n, n}], "
          "RandomInteger[{-5, 5}, {n, n}]/RandomInteger[{1, 7}, {n, n}], "
          "RandomInteger[{-3, 3}, {n, n}] + I RandomInteger[{-3, 3}, {n, n}], Array[Subscript[z, #1, #2] &, {n, n}]}}, "
          "Table[With[{e = Expand[brute[m]]}, (Expand[#] === e) & /@ allm[m]], {m, ms}]], {n, 1, 6}]]");
    /* large integers: beyond int64 entries and answers */
    TRUE_("With[{m = RandomInteger[{-10^30, 10^30}, {6, 6}]}, And @@ ((# === brute[m]) & /@ allm[m])]");
    /* machine real, machine complex, MPFR */
    TRUE_("And @@ Flatten[Table[With[{m = RandomReal[{0, 1}, {n, n}]}, (Abs[# - brute[m]] < 10^-12 brute[m]) & /@ allm[m]], {n, 1, 7}]]");
    TRUE_("And @@ Flatten[Table[With[{m = RandomComplex[{-1 - I, 1 + I}, {n, n}]}, (Abs[# - brute[m]] < 10^-12) & /@ allm[m]], {n, 1, 7}]]");
    TRUE_("And @@ Flatten[Table[With[{m = N[RandomInteger[{-9, 9}, {n, n}]/7, 50]}, (Abs[# - brute[m]] < 10^-40 (1 + Abs[brute[m]])) & /@ allm[m]], {n, 1, 7}]]");
    TRUE_("Precision[Permanent[N[HilbertMatrix[6], 50]]] == 50");
    TRUE_("And @@ (Precision[#] == 30 & /@ allm[N[HilbertMatrix[5] + I HilbertMatrix[5], 30]])");
}

static void test_modulus(void) {
    T("SeedRandom[3]; Null", "Null");
    /* odd prime, even, composite, the word maximum, beyond a word */
    TRUE_("And @@ Flatten[Table[With[{m = RandomInteger[{-20, 20}, {n, n}]}, "
          "Table[(# === Mod[brute[m], p]) & /@ allm[m, Modulus -> p], {p, {2, 3, 4, 6, 13, 47, 2^31 - 1, 10^30}}]], {n, 1, 6}]]");
    TRUE_("With[{m = RandomInteger[46, {18, 18}]}, Permanent[m, Modulus -> 47] === Mod[Permanent[m], 47]]");
    T("Permanent[{{1/2, 1/3}, {1/5, 7}}, Modulus -> 11]", "1");
    T("Permanent[{{x, 1}, {1, y}}, Modulus -> 3]", "1 + x y");
    T("Permanent[{{1, 2}, {3, 4}}, Modulus -> 0]", "10");
}

static void test_machine_surfaces(void) {
    T("SeedRandom[7]; mr = RandomReal[{-1, 1}, {9, 9}]; Null", "Null");
    T("cf = Compile[{{x, _Real, 2}}, Permanent[x]]; Null", "Null");
    TRUE_("Permanent[mr] === Permanent[Developer`ToPackedArray[mr]] === Permanent[NDArray[mr]] === cf[mr]");
    TRUE_("Permanent[mr, Method -> \"Ryser\"] === Permanent[NDArray[mr], Method -> \"Ryser\"]");
    TRUE_("(\"Compiled\" /. CompileDiagnostics[{{v, _Real, 2}}, Permanent[v]]) === True");
    T("Permanent[NDArray[{{1, 2}, {3, 4}}, DataType -> \"int64\"]]", "10");
    T("Permanent[NDArray[{{10^9, 1}, {1, 10^9}}, DataType -> \"int64\"]]", "1000000000000000001");
    TRUE_("Permanent[{{1., 2.}, {3., 4.}}] === 10.");
    TRUE_("Permanent[{{1. + I, 2}, {3, 4 - 2 I}}] === 12. + 2. I");
    /* overflow: an MPFR answer, never inf */
    TRUE_("With[{r = Permanent[1. {{10^200, 1}, {1, 10^200}}]}, NumberQ[r] && r > 10^399]");
    /* a zero row or column */
    TRUE_("Permanent[{{0., 0.}, {1., 2.}}] === 0.");
    T("Permanent[{{1, 0}, {2, 0}}]", "0");
}

static void test_sparse(void) {
    T("Permanent[SparseArray[{{1, 1} -> 2, {2, 2} -> 3}]]", "6");
    /* a tridiagonal of ones: Fibonacci, for n well beyond the Gray-code range */
    TRUE_("With[{n = 80}, Permanent[SparseArray[{Band[{1, 1}] -> 1, Band[{1, 2}] -> 1, Band[{2, 1}] -> 1}, {n, n}]] === Fibonacci[n + 1]]");
    TRUE_("With[{n = 70}, Permanent[Normal[SparseArray[{Band[{1, 1}] -> x, Band[{1, 2}] -> 1, Band[{2, 1}] -> 1}, {n, n}]]] === Expand[Fibonacci[n + 1, x]]]");
}

/* Symbolic results built in canonical form by the FLINT polynomial path must be
 * SameQ to what the evaluator produces from the definition, term order
 * included; non-plain atoms (Sin, Sqrt, E^x) take the evaluated render. */
static void test_symbolic_canonical(void) {
    T("symt = {Array[Subscript[a, #1, #2] &, {5, 5}], Array[x[#1, #2] &, {5, 5}], "
      "{{x^2, 2 y, 3/2 z}, {f[w], -x y, z^3}, {1, b, -c/7}}, {{a + b, c^2, 2}, {d, e - a, f[g]}, {h, x[1], y}}, "
      "{{Sin[x], y}, {z, Cos[x]}}, {{Sqrt[y], 1}, {1, Sqrt[y]}}, {{E^x, 1}, {1, E^x}}, {{Pi x, 1}, {2, Pi}}, "
      "{{x, y z}, {1, w}}, {{x, y z, 1}, {1, w, a}, {b c d, 2, e}}, Table[If[i == j, t, 1], {i, 6}, {j, 6}]}; Null", "Null");
    TRUE_("And @@ Flatten[Table[(# === Expand[brute[sm]]) & /@ allm[sm], {sm, symt}]]");
    T("Length[Permanent[Array[Subscript[a, #1, #2] &, {8, 8}]]]", "40320");
    TRUE_("Permanent[{{Sqrt[y], 1}, {1, Sqrt[y]}}] === 1 + y");
    /* the permanental polynomial of a path: a univariate polynomial ring */
    TRUE_("Permanent[x IdentityMatrix[12] - AdjacencyMatrix[PathGraph[Range[12]]]] === Expand[Fibonacci[13, x]]");
}

/* Automatic's method choice on structured sparsity, and machine accuracy. */
static void test_cascade_and_accuracy(void) {
    T("pent[n_] := Normal[SparseArray[{Band[{1, 1}] -> 2, Band[{1, 2}] -> 1, Band[{2, 1}] -> 1, "
      "Band[{1, 3}] -> 1, Band[{3, 1}] -> 1}, {n, n}]]; Null", "Null");
    /* the reachable-set probe picks the DP: 52.9 s before the fix, ms now */
    TRUE_("First[AbsoluteTiming[Permanent[pent[30]]]] < 1.");
    TRUE_("Permanent[pent[30]] === Permanent[pent[30], Method -> \"MemoizedExpansion\"]");
    TRUE_("IntegerQ[Permanent[pent[120]]]");
    /* resynchronised, compensated Glynn: the error left is Glynn's own
     * cancellation (5.6e-13 at n = 22 on [0, 1) entries); the subtraction-free
     * MixedCoefficient is exact to rounding on a nonnegative matrix */
    T("SeedRandom[22]; mr26 = RandomReal[1, {22, 22}]; Null", "Null");
    TRUE_("Abs[Permanent[mr26]/Permanent[SetPrecision[mr26, 40]] - 1] < 10^-11");
    TRUE_("Abs[Permanent[mr26, Method -> \"MixedCoefficient\"]/Permanent[SetPrecision[mr26, 40]] - 1] < 10^-15");
    T("SeedRandom[24]; mc = RandomComplex[{-1 - I, 1 + I}, {18, 18}]; Null", "Null");
    TRUE_("Abs[Permanent[mc]/Permanent[SetPrecision[mc, 40]] - 1] < 10^-11");
    TRUE_("Permanent[mc] === Permanent[NDArray[mc]] === Permanent[Developer`ToPackedArray[mc]]");
}

static void test_messages(void) {
    TRUE_("Check[Permanent[{{1, 2}, {3, 4}, {7, 6}}], \"msg\"] === \"msg\"");
    TRUE_("Check[Permanent[{}], \"msg\"] === \"msg\"");
    TRUE_("Check[Permanent[{1, 2}], \"msg\"] === \"msg\"");
    TRUE_("Check[Permanent[{{1, 2}, {3}}], \"msg\"] === \"msg\"");
    TRUE_("Check[Permanent[], \"msg\"] === \"msg\"");
    TRUE_("Check[Permanent[{{1, 2}, {3, 4}}, Method -> \"Foo\"], \"msg\"] === \"msg\"");
    TRUE_("Check[Permanent[{{1, 2}, {3, 4}}, Modulus -> 1], \"msg\"] === \"msg\"");
    TRUE_("Check[Permanent[{{1, 2}, {3, 4}}, Foo -> 1], \"msg\"] === \"msg\"");
    T("Quiet[Permanent[{{1, 2}, {3, 4}, {7, 6}}]]", "Permanent[{{1, 2}, {3, 4}, {7, 6}}]");
    T("Attributes[Permanent]", "{Protected}");
    T("Options[Permanent]", "{Method -> Automatic, Modulus -> 0}");
}

static void test_timeout(void) {
    T("TimeConstrained[Permanent[RandomReal[1, {45, 45}]], 0.3]", "$Aborted");
    T("TimeConstrained[Permanent[RandomInteger[9, {40, 40}]], 0.3]", "$Aborted");
    T("TimeConstrained[Permanent[N[RandomInteger[9, {40, 40}], 30]], 0.3]", "$Aborted");
    T("TimeConstrained[Permanent[RandomInteger[9, {40, 40}], Modulus -> 7], 0.3]", "$Aborted");
    T("TimeConstrained[Permanent[Array[Subscript[w, #1, #2] &, {30, 30}]], 0.3]", "$Aborted");
}

static void test_leaks(void) {
    assert_eval_leak_free("Permanent[{{a, b}, {c, d}}]");
    assert_eval_leak_free("Permanent[{{7, 3, 1}, {9, 51, 11}, {1, 38, 0}}]");
    assert_eval_leak_free("Permanent[HilbertMatrix[6]]");
    assert_eval_leak_free("Permanent[N[HilbertMatrix[6]]]");
    assert_eval_leak_free("Permanent[N[HilbertMatrix[6], 40]]");
    assert_eval_leak_free("Permanent[N[HilbertMatrix[5] + I HilbertMatrix[5], 30]]");
    assert_eval_leak_free("Permanent[{{1. + I, 2}, {3, 4 - 2 I}}]");
    assert_eval_leak_free("Permanent[{{1, 2}, {3, 4}}, Modulus -> 7]");
    assert_eval_leak_free("Permanent[{{Sqrt[2], 1}, {1, Sqrt[3]}}]");
    assert_eval_leak_free("Permanent[1. {{10^200, 1}, {1, 10^200}}]");
    for (int k = 0; k < 5; k++) {
        static const char* const M[] = { "MemoizedExpansion", "MixedCoefficient", "Glynn", "Ryser", "Automatic" };
        char buf[256];
        snprintf(buf, sizeof buf, "Permanent[{{1, 2, 0, 1}, {3, 4, 5, 0}, {0, 1, 1, 1}, {2, 0, 1, 3}}, Method -> \"%s\"]", M[k]);
        assert_eval_leak_free(buf);
        snprintf(buf, sizeof buf, "Permanent[Array[Subscript[q, #1, #2] &, {4, 4}], Method -> \"%s\"]", M[k]);
        assert_eval_leak_free(buf);
        snprintf(buf, sizeof buf, "Permanent[N[HilbertMatrix[5], 30], Method -> \"%s\"]", M[k]);
        assert_eval_leak_free(buf);
        snprintf(buf, sizeof buf, "Permanent[{{x^2, 2 y, 3/2 z}, {f[w], -x y, z^3}, {1, b, -c/7}}, Method -> \"%s\"]", M[k]);
        assert_eval_leak_free(buf);
        snprintf(buf, sizeof buf, "Permanent[RandomComplex[{-1 - I, 1 + I}, {6, 6}], Method -> \"%s\"]", M[k]);
        assert_eval_leak_free(buf);
    }
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    test_mute_messages();
    printf("Running Permanent tests...\n");
    TEST(define_helpers);
    TEST(test_reference_examples);
    TEST(test_graph_polynomials);
    TEST(test_fourier_number_field);
    TEST(test_methods_vs_definition);
    TEST(test_modulus);
    TEST(test_machine_surfaces);
    TEST(test_sparse);
    TEST(test_symbolic_canonical);
    TEST(test_cascade_and_accuracy);
    TEST(test_messages);
    TEST(test_timeout);
    TEST(test_leaks);
    printf("All Permanent tests passed!\n");
    symtab_clear();
    return 0;
}
