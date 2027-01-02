/* One call over the five containers: List, Association, LinkedList, visible
 * NDArray and SparseArray (src/assoc_gate.c, src/nd_gate.c,
 * src/linkedlist_gate.c and the nested mode of src/sparse/sparse_gate.c).
 * Every expected value is a literal. */
#include "test_utils.h"
#include "symtab.h"
#include "core.h"
#include <stdio.h>

static void eq(const char* in, const char* out) { assert_eval_eq(in, out, 0); }

static void test_association_rows_and_nearest(void) {
    eq("Median[{<|\"a\" -> 5, \"b\" -> 1|>, <|\"a\" -> 7, \"b\" -> 3|>}]", "<|\"a\" -> 6, \"b\" -> 2|>");
    eq("MeanDeviation[{<|\"a\" -> 5, \"b\" -> 1|>, <|\"a\" -> 7, \"b\" -> 3|>}]", "<|\"a\" -> 1, \"b\" -> 1|>");
    eq("Quartiles[{<|\"a\" -> 5|>, <|\"a\" -> 7|>}]", "<|\"a\" -> {5, 6, 7}|>");
    eq("Nearest[<|\"a\" -> 5, \"b\" -> 1, \"c\" -> 2, \"d\" -> 1|>, 1]", "{\"b\", \"d\"}");
    eq("Options[<|\"a\" -> 1|>]", "{}");
}

static void test_lookup(void) {
    /* Lookup is HoldAll: the symbols in the list are judged by their values. */
    eq("a1 = <|1 -> x, 2 -> y|>; b1 = <|1 -> u, 2 -> v|>; Lookup[{a1, b1}, 1]", "{x, u}");
    eq("Lookup[{a1, b1}, {1, 2}]", "{{x, y}, {u, v}}");
    /* rows by association, columns by key, whatever holds them */
    eq("Map[Normal, Normal[Lookup[LinkedList[{a1, b1}], LinkedList[{1, 2}]]]]", "{{x, y}, {u, v}}");
    eq("Normal[Lookup[LinkedList[{1 -> p, 2 -> q}], LinkedList[{2, 3}], 0]]", "{q, 0}");
    eq("Lookup[a1, {Key[1], 7}, z]", "{x, z}");
    eq("Quiet[Lookup[{1, 2}, 1]]", "Lookup[{1, 2}, 1]");
}

static void test_linkedlist_as_list(void) {
    eq("l = LinkedList[{3, 1, 2, 2}]; {l == {3, 1, 2, 2}, {3, 1, 2, 2} == l, l == {3, 1, 2}, l != {1}}",
       "{True, True, False, True}");
    eq("LinkedList[{q}] == {r}", "LinkedList[<1>] == {r}");
    eq("l === {3, 1, 2, 2}", "False");
    eq("LinkedList[Range[300]] == Range[300]", "True");
    eq("Normal[ReplacePart[l, 7, 2]]", "{3, 7, 2, 2}");
    eq("Normal[ReplacePart[l, 7, {{1}, {-1}}]]", "{7, 1, 2, 7}");
    eq("Normal[Riffle[l, 0, 3]]", "{3, 1, 0, 2, 2}");
    eq("Normal[Permute[l, Cycles[{{1, 2}}]]]", "{1, 3, 2, 2}");
    eq("Normal[Convergents[l]]", "{3, 4, 11/3, 26/7}");
    eq("Indexed[l, 2]", "1");
    eq("{Normal[Downsample[l, 2]], Normal[Upsample[LinkedList[{1, 2}], 2]]}", "{{3, 2}, {1, 0, 2, 0}}");
    eq("Normal[Expand[LinkedList[{(1 + x)^2, 3}]]]", "{1 + 2 x + x^2, 3}");
    eq("Normal[CoefficientList[LinkedList[{1 + x, x^2}], x]]", "{{1, 1}, {0, 0, 1}}");
    eq("Map[Normal, Normal[SequenceCases[LinkedList[{1, 2, 3, 4}], {a_, b_} /; b == a + 1]]]", "{{1, 2}, {3, 4}}");
    eq("SequencePosition[{1, 2, 3, 1, 2}, LinkedList[{1, 2}]]", "{{1, 2}, {4, 5}}");
    eq("{GeometricMean[LinkedList[{2, 8}]], HarmonicMean[LinkedList[{1, 2}]]}", "{4, 4/3}");
}

/* A LinkedList is no specification of variables: the call stays as written,
 * where it used to answer for an unknown atom ({}, False). */
static void test_linkedlist_specifications(void) {
    eq("Head[Solve[x == 1 && y == 2, LinkedList[{x, y}]]]", "Solve");
    eq("Head[SatisfiableQ[a && b, LinkedList[{a, b}]]]", "SatisfiableQ");
    /* these two read the variables from the list */
    eq("{PolynomialQ[1 + x y, LinkedList[{x, y}]], PolynomialQ[Sin[x] y, LinkedList[{x, y}]]}", "{True, False}");
    eq("Normal[Grad[x^2 y, LinkedList[{x, y}]]]", "{2 x y, x^2}");
    eq("Head[SequenceCases[{1, 2}, LinkedList[{x_}]]]", "SequenceCases");
}

static void test_ndarray_as_list(void) {
    eq("Replace[NDArray[{1., 2., 3.}], 2. -> 5, {1}]", "{1.0, 5, 3.0}");
    eq("Head[NDArray[{1., 2.}] /. 7 -> 5]", "NDArray");
    eq("Apply[f, {NDArray[{1, 2}]}, {1}]", "{f[1.0, 2.0]}");
    eq("Median[{NDArray[{1., 2.}], NDArray[{3., 6.}]}]", "{2.0, 4.0}");
    eq("Transpose[{NDArray[{1., 2.}], NDArray[{3., 4.}]}]", "{{1.0, 3.0}, {2.0, 4.0}}");
    eq("HarmonicMean[NDArray[{0., 1.}]]", "0");
    eq("{EuclideanDistance[NDArray[{1., 2.}], NDArray[{4., 6.}]], ManhattanDistance[NDArray[{1., 2.}], {4, 6}]}", "{5.0, 7.0}");
    eq("OrderedQ[NDArray[{2., 1.}]]", "False");
    /* a head that builds an NDArray itself and declines must not loop */
    eq("Head[DerivativeFilter[{3., 1., 2., 2.}, {1}]]", "DerivativeFilter");
    eq("Riffle[N[Range[3]], {8., 9.}]", "{1.0, 8.0, 2.0, 9.0, 3.0}");
    eq("Riffle[Range[300], Range[7]] === Riffle[Table[i, {i, 300}], {1, 2, 3, 4, 5, 6, 7}]", "True");
}

static void test_sparse_nested(void) {
    eq("s = SparseArray[{1 -> 3, 3 -> 2}, 3]; Dimensions[{s, s}]", "{2, 3}");
    eq("MatrixQ[{s, s}]", "True");
    eq("Apply[f, {s}, {1}]", "{f[3, 0, 2]}");
}

static void test_signal_rows(void) {
    eq("r = LinkedList[{3, 1, 2, 2}]; Detrend[{r, r}] === Detrend[{{3, 1, 2, 2}, {3, 1, 2, 2}}]", "True");
    eq("BinCounts[LinkedList[{LinkedList[{1.5, 2}], LinkedList[{1/2, 3}]}], {0, 2, 1}, {0, 4, 2}]", "{{0, 1}, {0, 1}}");
    eq("d = N[Range[2000]]/7.; Map[Normal, Normal[SpectrogramArray[LinkedList[d]]]] === "
       "Map[Normal, SpectrogramArray[d]]", "True");
    eq("InverseShortTimeFourier[ShortTimeFourier[LinkedList[d]]] === "
       "InverseShortTimeFourier[ShortTimeFourier[d]]", "True");
    eq("Normal[ListConvolve[LinkedList[d], LinkedList[d]]] === ListConvolve[d, d]", "True");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_association_rows_and_nearest);
    TEST(test_lookup);
    TEST(test_linkedlist_as_list);
    TEST(test_linkedlist_specifications);
    TEST(test_ndarray_as_list);
    TEST(test_sparse_nested);
    TEST(test_signal_rows);
    printf("All container semantics tests passed!\n");
    return 0;
}
