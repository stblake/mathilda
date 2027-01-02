/* test_review2_builtins.c -- regression tests for the builtins added or
 * repaired from the review_2 bug report, section 7 ("missing or unimplemented
 * functions"): RightComposition (the slash-star operator), the combinatorial / number-theory
 * heads (IntegerSqrt, StirlingS1/S2, CatalanNumber, Subfactorial,
 * IntegerReverse, CarmichaelLambda, PerfectNumberQ, CompositeQ, DivisorSum),
 * the logic heads (Nand, Nor, Xnor, BooleanTable, TautologyQ, SatisfiableQ,
 * BooleanMinimize) and Minimize/Maximize of smooth transcendental and
 * periodic univariate objectives.
 *
 * Expected values are derived from the definitions (recurrences, closed
 * forms, truth tables) and cross-checked inside the tests against an
 * independent formula wherever one exists, never against an external oracle.
 * The StringTemplate, BinCounts and transform-table sections (follow-up work)
 * carry the reference's results for the same inputs as literals; the tests
 * themselves run Mathilda only. */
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

/* ---- RightComposition ---------------------------------------------------- */

static void test_right_composition(void) {
    check("(f /* g)[x]", "g[f[x]]");
    check("(f /* g /* h)[x, y]", "h[g[f[x, y]]]");
    /* slash-star binds one step looser than @* */
    check("(f @* g /* h)[x]", "h[f[g[x]]]");
    check("FullForm[Hold[f /* g /* h]]", "Hold[RightComposition[f, g, h]]");
    check("RightComposition[]", "Identity");
    check("RightComposition[f]", "f");
    check("RightComposition[f, Identity, g]", "RightComposition[f, g]");
    check("RightComposition[f, InverseFunction[f]]", "Identity");
    check("InverseFunction[f /* g]",
          "RightComposition[InverseFunction[g], InverseFunction[f]]");
    check("Attributes[RightComposition]", "{Flat, OneIdentity, Protected}");
    check("Compile[{{x, _Real}}, Map[Sin /* Cos, {x, x}]][1.0] == "
          "{Cos[Sin[1.0]], Cos[Sin[1.0]]}", "True");
    /* a division and a comment still lex as before */
    check("6/(* c *)3", "2");
    check("6/ 3", "2");
}

/* ---- combinatorial numbers ---------------------------------------------- */

static void test_stirling(void) {
    check("Table[StirlingS1[n, k], {n, 0, 5}, {k, 0, n}]",
          "{{1}, {0, 1}, {0, -1, 1}, {0, 2, -3, 1}, {0, -6, 11, -6, 1}, "
          "{0, 24, -50, 35, -10, 1}}");
    check("Table[StirlingS2[n, k], {n, 0, 5}, {k, 0, n}]",
          "{{1}, {0, 1}, {0, 1, 1}, {0, 1, 3, 1}, {0, 1, 7, 6, 1}, {0, 1, 15, 25, 10, 1}}");
    /* past int64: the GMP paths against independent formulas */
    check("StirlingS2[100, 50] == Sum[(-1)^j Binomial[50, j] (50 - j)^100, {j, 0, 50}]/50!",
          "True");
    check("StirlingS1[25, 3] == Coefficient[Expand[FactorialPower[x, 25]], x, 3]", "True");
    check("StirlingS1[40, 20] == Coefficient[Expand[Product[x - k, {k, 0, 39}]], x, 20]", "True");
    check("StirlingS2[3, 5]", "0");
    check("StirlingS2[-1, 2]", "StirlingS2[-1, 2]");
    check("StirlingS1[{5, 6}, 2]", "{-50, 274}");
}

static void test_catalan_subfactorial(void) {
    check("CatalanNumber[Range[0, 10]]",
          "{1, 1, 2, 5, 14, 42, 132, 429, 1430, 4862, 16796}");
    check("CatalanNumber[40] == Binomial[80, 40]/41", "True");
    check("CatalanNumber[35] == Binomial[70, 35]/36", "True");   /* int64 edge */
    check("CatalanNumber[36] == Binomial[72, 36]/37", "True");   /* first bignum */
    check("CatalanNumber[-1]", "-1/2");
    check("CatalanNumber[-3]", "0");
    check("CatalanNumber[1/2] == 8/(3 Pi)", "True");
    check("Abs[CatalanNumber[2.5] - 4^2.5 Gamma[3.] /(Sqrt[Pi] Gamma[4.5])] < 10^-12", "True");
    check("CatalanNumber[n]", "CatalanNumber[n]");
    check("Subfactorial[Range[0, 10]]",
          "{1, 0, 1, 2, 9, 44, 265, 1854, 14833, 133496, 1334961}");
    /* !n = round(n!/E) for n >= 1, an independent formula */
    check("Subfactorial[25] == Round[25!/E]", "True");
    check("Subfactorial[-1]", "Subfactorial[-1]");
    check("Attributes[CatalanNumber]", "{Listable, NumericFunction, Protected}");
}

static void test_integer_heads(void) {
    check("IntegerSqrt[{0, 1, 2, 3, 4, 15, 16, 17, 99/4, 10.5}]",
          "{0, 1, 1, 1, 2, 3, 4, 4, 4, 3}");
    check("IntegerSqrt[10^20]", "10000000000");
    check("With[{r = IntegerSqrt[2^127]}, r^2 <= 2^127 < (r + 1)^2]", "True");
    check("IntegerSqrt[9223372036854775807]", "3037000499");
    check("IntegerSqrt[-4]", "IntegerSqrt[-4]");
    check("IntegerReverse[{1234, -1234, 1200, 0}]", "{4321, -4321, 21, 0}");
    check("IntegerReverse[6, 2]", "3");
    check("IntegerReverse[12, 10, 4]", "2100");
    check("IntegerReverse[9223372036854775807]", "7085774586302733229");
    check("IntegerReverse[98765432109876543210]", "1234567890123456789");
    check("CarmichaelLambda[Range[1, 20]]",
          "{1, 1, 2, 2, 4, 2, 6, 2, 6, 4, 10, 2, 12, 6, 4, 4, 16, 6, 18, 4}");
    check("CarmichaelLambda[0]", "0");
    check("CarmichaelLambda[-15]", "4");
    check("CarmichaelLambda[2^70 + 1] == LCM @@ ((#[[1]]^(#[[2]] - 1) (#[[1]] - 1)) & /@ "
          "FactorInteger[2^70 + 1])", "True");
    check("Select[Range[10000], PerfectNumberQ]", "{6, 28, 496, 8128}");
    check("PerfectNumberQ[2^60 (2^61 - 1)]", "True");
    check("PerfectNumberQ[{x, 6., -6}]", "{False, False, False}");
    check("CompositeQ[{-4, -3, -1, 0, 1, 2, 4, 9, 2^61 - 1, 2^64, 3.}]",
          "{True, False, False, False, False, False, True, True, False, True, False}");
    check("DivisorSum[12, #^2 &]", "210");
    check("DivisorSum[20, # &, # < 10 &]", "12");
    check("DivisorSum[6, f]", "f[1] + f[2] + f[3] + f[6]");
    check("DivisorSum[1, f]", "f[1]");
    check("DivisorSum[0, f]", "DivisorSum[0, f]");
}

/* The buffer and Compile surfaces must agree with the scalar path element for
 * element, including where the int64 helper declines (bignum answers). */
static void test_integer_surfaces(void) {
    check("CatalanNumber[Developer`ToPackedArray[Range[0, 40]]] === "
          "Table[CatalanNumber[n], {n, 0, 40}]", "True");
    check("StirlingS2[Developer`ToPackedArray[Range[0, 30]], 4] === "
          "Table[StirlingS2[n, 4], {n, 0, 30}]", "True");
    check("CarmichaelLambda[NDArray[{8, 9, 10}, DataType -> \"int64\"]]", "NDArray[{2, 6, 4}]");
    check("Lookup[CompileDiagnostics[{{n, _Integer}}, CarmichaelLambda[n]], \"Compiled\"]", "True");
    check("Lookup[CompileDiagnostics[{{v, _Integer, 1}}, Subfactorial[v]], \"Compiled\"]", "True");
    check("Lookup[CompileDiagnostics[{{n, _Integer}}, StirlingS1[n, 3]], \"Compiled\"]", "True");
    check("Compile[{{n, _Integer}}, CatalanNumber[n]] /@ {5, 35, 36} === CatalanNumber[{5, 35, 36}]",
          "True");
    check("Compile[{{v, _Integer, 1}}, IntegerSqrt[v]][{1, 4, 10, 99}]", "{1, 2, 3, 9}");
}

/* ---- logic --------------------------------------------------------------- */

static void test_logic_connectives(void) {
    check("{Nand[True, True], Nand[True, False], Nand[], Nand[True, a], Nand[False, a]}",
          "{False, True, False, !a, True}");
    check("{Nor[False, False], Nor[True, a], Nor[], Nor[False, a]}",
          "{True, False, True, !a}");
    check("{Xnor[True, True], Xnor[True, False], Xnor[], Xnor[a], Xnor[True, a], Xnor[a, a]}",
          "{True, False, True, !a, a, True}");
    check("Nand[a, b]", "Nand[a, b]");
    check("Xnor[True, a, b]", "Xor[a, b]");
}

static void test_truth_tables(void) {
    check("BooleanTable[a && b, {a, b}]", "{True, False, False, False}");
    check("BooleanTable[Implies[a, b], {a, b}]", "{True, False, True, True}");
    check("BooleanTable[a || b]", "{True, True, True, False}");
    check("BooleanTable[If[a, 1, 0], {a}]", "{1, 0}");
    check("TautologyQ[a || !a]", "True");
    check("TautologyQ[a || b]", "False");
    check("TautologyQ[Implies[a && Implies[a, b], b]]", "True");
    check("TautologyQ[Equivalent[Nand[a, b], !a || !b]]", "True");
    check("TautologyQ[Xnor[a, b] == Equivalent[a, b]]", "False");   /* Equal is not a connective */
    check("SatisfiableQ[a && !a]", "False");
    check("{SatisfiableQ[5], SatisfiableQ[p && q], SatisfiableQ[p && ! p]}", "{False, True, False}");
    check("e1 = a && b; BooleanTable[e1]", "{True, False, False, False}");
    check("BooleanTable[a || b, {a}]", "{True, b}");
    check("SatisfiableQ[Xor[a, b, c] && Nor[a, b]]", "True");
    /* past one 64-row word: 10 variables, the parity function is satisfiable
     * and not a tautology; x1 || ... || x10 || !x1 is */
    check("SatisfiableQ[Xor @@ Array[q, 10]]", "True");
    check("TautologyQ[Or @@ Array[q, 10] || !q[1]]", "True");
    check("TautologyQ[Or @@ Array[q, 10]]", "False");
}

static void test_boolean_minimize(void) {
    check("BooleanMinimize[(a && b) || (a && !b)]", "a");
    check("BooleanMinimize[a || !a]", "True");
    check("BooleanMinimize[a && !a]", "False");
    check("BooleanMinimize[(a && b && c) || (a && b && !c) || (a && !b && c)]",
          "a && b || a && c");
    /* the result is equivalent to the input, and no longer */
    check("With[{e = Xor[a, b, c]}, TautologyQ[Equivalent[BooleanMinimize[e], e]]]", "True");
    check("With[{e = (a || b) && (!a || c)}, TautologyQ[Equivalent[BooleanMinimize[e], e]]]",
          "True");
}

/* ---- Roots ---------------------------------------------------------------- */

static void test_roots(void) {
    check("Roots[x^3 - 6 x^2 + 11 x - 6 == 0, x]", "x == 1 || x == 2 || x == 3");
    /* multiplicity is kept: Or must not merge the repeated root */
    check("Roots[(x - 1)^2 (x + 2) == 0, x]", "x == -2 || x == 1 || x == 1");
    check("Roots[x^2 == 2, x]", "x == -Sqrt[2] || x == Sqrt[2]");
    check("Roots[x == 3, x]", "x == 3");
    check("Roots[0 == 0, x]", "True");
    check("Roots[1 == 0, x]", "False");
    check("Roots[Sin[x] == 0, x]", "Roots[Sin[x] == 0, x]");
}

/* ---- functional and sequence utilities ------------------------------------ */

static void test_functional(void) {
    check("FoldPairList[{#1 + #2, #1 #2} &, 1, {1, 2, 3}]", "{2, 3, 5}");
    check("FoldPair[{#1 + #2, #1 #2} &, 1, {1, 2, 3}]", "5");
    check("FoldPairList[{#1, #1 + #2} &, 0, {1, 2, 3}, Last]", "{1, 3, 6}");
    check("FoldWhile[Plus, 0, {1, 2, 3, 4}, # < 5 &]", "6");
    check("FoldWhileList[Plus, 0, {1, 2, 3, 4}, # < 5 &]", "{0, 1, 3, 6}");
    check("FoldWhile[Plus, 0, {1, 2}, # < 100 &]", "3");
    check("BlockMap[Total, {1, 2, 3, 4, 5}, 2]", "{3, 7}");
    check("BlockMap[f, {1, 2, 3, 4}, 2, 1]", "{f[{1, 2}], f[{2, 3}], f[{3, 4}]}");
    check("SequenceCases[{1, 2, 3, 1, 2}, {1, 2}]", "{{1, 2}, {1, 2}}");
    /* a limit of 0 is a limit */
    check("{SequenceCases[{1, 2, 3}, {_}, 0], SequencePosition[{1, 2, 3}, {_}, 0], SequenceReplace[{1, 2, 3}, {x_} :> f[x], 0]}",
          "{{}, {}, {1, 2, 3}}");
    check("{SequenceCases[{1, 2, 3}, {_}, 2], SequenceReplace[{1, 2, 3}, {x_} :> f[x], 1]}", "{{{1}, {2}}, {f[1], 2, 3}}");
    check("SequenceCases[{1, 2, 3, 4, 5}, {x_, y_} /; y > x]", "{{1, 2}, {3, 4}}");
    check("SequenceCases[{1, 2, 3, 1, 2}, {1, x_} -> x]", "{2, 2}");
    check("SequenceCases[{1, 1, 1}, {1, 1}, Overlaps -> True]", "{{1, 1}, {1, 1}}");
    check("SequenceCases[{1, 2, 3}, {__}]", "{{1, 2, 3}}");
    check("SequenceReplace[{1, 2, 3, 1, 2}, {1, 2} -> x]", "{x, 3, x}");
    check("SequenceReplace[{a, b, c, a, b}, {a, b} -> z, 1]", "{z, c, a, b}");
    check("SequencePosition[{1, 2, 3, 1, 2}, {1, 2}]", "{{1, 2}, {4, 5}}");
    check("Assert[1 == 1]", "Null");
    check("Check[Assert[1 == 2], \"caught\"]", "\"caught\"");
    check("Attributes[Assert]", "{HoldAll, Protected}");
}

/* ---- strings, formatting, dates -------------------------------------------- */

static void test_strings_formatting(void) {
    check("StringTemplate[\"a `x` b `y`\"][<|\"x\" -> 1, \"y\" -> \"z\"|>]", "\"a 1 b z\"");
    check("StringTemplate[\"`1` and `2`\"][p, q]", "\"p and q\"");
    check("StringTemplate[\"`` then ``\"][1, 2]", "\"1 then 2\"");
    check("TemplateApply[StringTemplate[\"v=`v`\"], <|\"v\" -> 3|>]", "\"v=3\"");
    check("TemplateApply[\"`1`+`2`\", {a, b}]", "\"a+b\"");
    check("{PrintableASCIIQ[\"abc\"], PrintableASCIIQ[\"a\\tb\"], PrintableASCIIQ[1]}",
          "{True, False, False}");
    check("TextString[1/2] === \"1/2\"", "True");
    check("TextString[\"s\"] === \"s\"", "True");
    check("BaseForm[10, 2]", "2^^1010");
    check("BaseForm[255, 16]", "16^^ff");
    check("BaseForm[-5, 2]", "-2^^101");
    check("BaseForm[0.75, 2]", "2^^0.11");
    check("BaseForm[{1, 2/3}, 3]", "{3^^1, 3^^2/3^^10}");
    check("BaseForm[2^70, 16]", "16^^400000000000000000");
    check("DateString[{2020, 1, 2, 3, 4, 5}]", "\"Thu 02 Jan 2020 03:04:05\"");
    check("DateString[{2020, 1, 2, 3, 4, 5}, \"ISODate\"]", "\"2020-01-02\"");
    check("DateString[{2026, 12, 14}, {\"DayName\", \", \", \"MonthName\", \" \", \"DayShort\"}]",
          "\"Monday, December 14\"");
    check("DateString[{2026, 12, 14, 0, 0, 0}, \"ISODateTime\"]", "\"2026-12-14T00:00:00\"");
    /* rollover is DateList's: month 13 is January of the next year */
    check("DateString[{2026, 13, 1}, \"ISODate\"]", "\"2027-01-01\"");
    check("StringLength[DateString[]]", "24");
    /* milliseconds are not cut short by the rounding of 9.29 - 9 */
    check("DateString[{2024, 1, 1, 0, 0, #}, \"Millisecond\"] & /@ {0, 9.29, 1.001, 59.999, 7.5}",
          "{\"000\", \"290\", \"001\", \"999\", \"500\"}");
}

/* ---- statistics and vectors -------------------------------------------------- */

static void test_stats_vectors(void) {
    check("GeometricMean[{1, 2, 4}]", "2");
    check("HarmonicMean[{1, 2, 4}]", "12/7");
    check("GeometricMean[{a, b, c}]", "(a b c)^(1/3)");
    check("GeometricMean[{1., 2., 4.}]", "2.0");
    check("Abs[HarmonicMean[{1., 2., 4.}] - 12/7] < 10^-14", "True");
    check("GeometricMean[{{1, 4}, {4, 9}}]", "{2, 6}");
    check("Abs[GeometricMean[N[Range[1000]]] - Exp[Mean[Log[N[Range[1000]]]]]] < 10^-10", "True");
    check("BinCounts[{1, 2, 3, 4, 5}, {0, 6, 2}]", "{1, 2, 2}");
    check("BinCounts[{1, 2, 3, 4, 5}, {{0, 1, 3, 10}}]", "{0, 2, 3}");
    check("BinCounts[{0.1, 0.2, 1.5, 2.7}, 1]", "{2, 1, 1}");
    check("BinCounts[{1/2, 3/2, 2}, {0, 3, 1}]", "{1, 1, 1}");
    check("BinCounts[{x, 1, 7}, {0, 6, 2}]", "{1, 0, 0}");
    check("VectorAngle[{1, 0}, {0, 1}]", "1/2 Pi");
    check("VectorAngle[{1, 1}, {1, 0}]", "1/4 Pi");
    check("VectorAngle[{1., 2.}, {2., 4.}]", "0.0");
    check("Abs[VectorAngle[{1., 0.}, {-1., 0.}] - N[Pi]] < 10^-15", "True");
    check("VectorAngle[{0, 0}, {1, 0}]", "VectorAngle[{0, 0}, {1, 0}]");
}

/* ---- special functions -------------------------------------------------------
 * Machine values are checked against the same function's own 30-digit template
 * (an independent evaluation path) and against closed forms. */

static void test_special_functions(void) {
    check("{Haversine[Pi/3], Haversine[x], InverseHaversine[1/2]}", "{1/4, Haversine[x], 1/2 Pi}");
    check("Abs[Haversine[1.] - Sin[0.5]^2] < 10^-16", "True");
    check("Abs[Haversine[1. + I] - N[Haversine[1 + I], 30]] < 10^-15", "True");
    check("{Gudermannian[0], Gudermannian[Infinity], InverseGudermannian[0]}", "{0, 1/2 Pi, 0}");
    check("Abs[InverseGudermannian[Gudermannian[0.7]] - 0.7] < 10^-15", "True");
    check("Abs[Gudermannian[1.] - ArcTan[Sinh[1.]]] < 10^-15", "True");
    check("DawsonF[0]", "0");
    check("Abs[DawsonF[1.] - N[DawsonF[1], 30]]/DawsonF[1.] < 10^-15", "True");
    check("Abs[DawsonF[2.5] - N[DawsonF[5/2], 30]]/DawsonF[2.5] < 10^-14", "True");
    check("Abs[DawsonF[30.] - N[DawsonF[30], 40]]/DawsonF[30.] < 10^-15", "True");
    check("Abs[DawsonF[1. + 0.5 I] - N[DawsonF[1 + I/2], 30]] < 10^-14", "True");
    check("GammaRegularized[2, 1]", "2/E");
    /* the reference keeps an exact three-argument form with a >= 2 and a
     * symbolic Q(a, 0) (issue #222); a = 1 closes */
    check("GammaRegularized[2, 1, 2]", "GammaRegularized[2, 1, 2]");
    check("GammaRegularized[1, 1, 2]", "-1/E^2 + 1/E");
    check("GammaRegularized[a, 0]", "GammaRegularized[a, 0]");
    check("Abs[GammaRegularized[1/2, 2.] - Erfc[Sqrt[2.]]] < 10^-15", "True");
    check("Abs[Hypergeometric2F1Regularized[1, 2, 3, 0.5] - Hypergeometric2F1[1, 2, 3, 0.5]/2] < 10^-15",
          "True");
    /* the c = 0 limit: z 2F1(2, 2; 2; z) = z/(1 - z)^2 */
    check("Hypergeometric2F1Regularized[1, 1, 0, 0.5]", "2.0");
    check("Hypergeometric2F1Regularized[a, b, c, z]", "Hypergeometric2F1Regularized[a, b, c, z]");
    check("{EllipticNomeQ[0], EllipticNomeQ[1], EllipticNomeQ[1/2]}", "{0, 1, E^(-Pi)}");
    check("Abs[InverseEllipticNomeQ[EllipticNomeQ[0.3]] - 0.3] < 10^-14", "True");
    check("Abs[InverseEllipticNomeQ[N[Exp[-Pi], 30]] - 1/2] < 10^-28", "True");
    check("{KleinInvariantJ[I], Abs[KleinInvariantJ[2.0 I] - (11/2)^3] < 10^-10}", "{1, True}");
    check("Abs[KleinInvariantJ[N[Exp[2 Pi I/3]]]] < 10^-12", "True");
    check("DedekindEta[I]", "Gamma[1/4]/(2 Pi^(3/4))");
    check("Abs[DedekindEta[1.0 I] - N[Gamma[1/4]/(2 Pi^(3/4))]] < 10^-15", "True");
    check("Abs[DedekindEta[0.1 + 1.0 I] - N[DedekindEta[1/10 + I], 30]] < 10^-15", "True");
    check("ClebschGordan[{1/2, 1/2}, {1/2, -1/2}, {1, 0}]", "1/Sqrt[2]");
    check("ClebschGordan[{1, 1}, {1, -1}, {0, 0}]", "1/Sqrt[3]");
    check("ClebschGordan[{1, 0}, {1, 0}, {1, 0}]", "0");
    check("ClebschGordan[{1, 1}, {1, 1}, {1, 0}]", "0");
    check("SphericalHarmonicY[1, 0, t, p]", "Sqrt[3/(4 Pi)] Cos[t]");
    /* a stable recurrence at machine angles: the summed polynomial gave -4492 for -0.17 */
    check("Abs[SphericalHarmonicY[60, 0, 0.5, 0.] - N[SphericalHarmonicY[60, 0, 1/2, 0], 30]] < 10^-13", "True");
    check("Abs[SphericalHarmonicY[100, 3, 0.5, 0.] - N[SphericalHarmonicY[100, 3, 1/2, 0], 30]] < 10^-13", "True");
    check("Max[Table[Abs[SphericalHarmonicY[l, m, 0.7, 0.3] - N[SphericalHarmonicY[l, m, 7/10, 3/10], 20]], {l, 0, 6}, {m, -l, l}]] < 10^-14", "True");
    check("Abs[SphericalHarmonicY[60, 2, N[1/2, 20], 0] - N[SphericalHarmonicY[60, 2, 1/2, 0], 30]] < 10^-17", "True");
    check("FreeQ[SphericalHarmonicY[60, 1, 0.5, p], p]", "False");
    check("SphericalHarmonicY[2, 1, 0., 0.3] == 0", "True");
    /* outside the domain: unevaluated, not an internal formula */
    check("{Head[DedekindEta[-1. I]], Head[KleinInvariantJ[-1. I]], Head[InverseEllipticNomeQ[1.5]]}",
          "{DedekindEta, KleinInvariantJ, InverseEllipticNomeQ}");
    check("{DawsonF[-Infinity], Gudermannian[-Infinity], Gudermannian[Infinity]}", "{0, -1/2 Pi, 1/2 Pi}");
    /* a power or function of an impulse is not a distribution */
    check("Head[Integrate[DiracDelta[x]^2, {x, -1, 1}]]", "Integrate");
    check("Integrate[3 x^2 DiracDelta[x - 2], {x, 0, 5}]", "12");
    check("SphericalHarmonicY[1, 1, t, p]", "-E^(I p) Sqrt[3/(8 Pi)] Sin[t]");
    check("SphericalHarmonicY[2, 3, t, p]", "0");
    /* orthonormality of Y_2^1 */
    check("Integrate[Abs[SphericalHarmonicY[2, 1, t, p]]^2 Sin[t] /. Abs[z_]^2 :> z Conjugate[z] // "
          "ComplexExpand, {t, 0, Pi}, {p, 0, 2 Pi}]", "1");
    /* the buffer and Compile surfaces agree with the scalar */
    check("With[{v = Developer`ToPackedArray[{0.1, 0.5, 1.2}]}, "
          "{Haversine[v] == Haversine /@ Normal[v], DawsonF[v] == DawsonF /@ Normal[v]}]",
          "{True, True}");
    check("Lookup[CompileDiagnostics[{{x, _Real}}, DawsonF[x] + Haversine[x] + Gudermannian[x] + "
          "EllipticNomeQ[x]], \"Compiled\"]", "True");
    check("Lookup[CompileDiagnostics[{{a, _Real}, {x, _Real}}, GammaRegularized[a, x]], \"Compiled\"]",
          "True");
    check("Compile[{{x, _Real}}, DawsonF[x]][1.] == DawsonF[1.]", "True");
    check("Attributes[DawsonF]", "{Listable, NumericFunction, Protected}");
}

/* ---- transforms and series reversion ----------------------------------------- */

static void test_transforms(void) {
    check("InverseLaplaceTransform[1/(s + 1), s, t]", "E^(-t)");
    check("InverseLaplaceTransform[1/(s^2 + 1), s, t]", "Sin[t]");
    check("InverseLaplaceTransform[s/(s^2 + 2 s + 5), s, t]", "Cos[2 t]/E^t - Sin[2 t]/(2 E^t)");
    /* the forward transform of each answer is the input */
    check("Simplify[LaplaceTransform[InverseLaplaceTransform[s/(s^2 + 2 s + 5), s, t], t, s] - "
          "s/(s^2 + 2 s + 5)]", "0");
    check("Simplify[LaplaceTransform[InverseLaplaceTransform[1/(s (s + 1)^2), s, t], t, s] - "
          "1/(s (s + 1)^2)]", "0");
    check("InverseLaplaceTransform[Exp[-2 s]/s, s, t]", "HeavisideTheta[-2 + t]");
    check("InverseLaplaceTransform[Sqrt[s], s, t]", "InverseLaplaceTransform[Sqrt[s], s, t]");
    /* #173: inexact coefficients with complex-conjugate poles. The residues are built from
       the factored denominator (Cancel cannot remove an approximate root), and the result is
       a clean real expression agreeing with the exact-rational transform. */
    check("Chop[(InverseLaplaceTransform[(2.5 s + 1.0)/(s^2 + 3.0 s + 7.0), s, t] /. t -> 0.7) - "
          "N[InverseLaplaceTransform[(5 s + 2)/(2 (s^2 + 3 s + 7)), s, t] /. t -> 0.7], 10^-8]", "0");
    check("FreeQ[InverseLaplaceTransform[(2.5 s + 1.0)/(s^2 + 3.0 s + 7.0), s, t], Complex]", "True");
    check("Chop[(InverseLaplaceTransform[(s + 2.0)/((s + 1.0)^2 (s + 3.0)), s, t] /. t -> 0.7) - "
          "N[InverseLaplaceTransform[(s + 2)/((s + 1)^2 (s + 3)), s, t] /. t -> 0.7], 10^-8]", "0");
    check("Chop[(InverseLaplaceTransform[1.0/(s^2 + 2.0 s + 5.0)^2, s, t] /. t -> 1.9) - "
          "N[InverseLaplaceTransform[1/(s^2 + 2 s + 5)^2, s, t] /. t -> 1.9], 10^-8]", "0");
    check("FourierTransform[Exp[-x^2], x, w]", "1/(Sqrt[2] E^(1/4 w^2))");
    check("FourierTransform[Exp[-Abs[x]], x, w]", "Sqrt[2]/(Sqrt[Pi] (1 + w^2))");
    check("InverseFourierTransform[FourierTransform[Exp[-x^2], x, w], w, x]", "E^(-x^2)");
    check("InverseSeries[Series[Sin[x], {x, 0, 7}]] - Series[ArcSin[x], {x, 0, 7}]", "O[x]^8");
    check("InverseSeries[Series[Tan[x], {x, 0, 8}]] - Series[ArcTan[x], {x, 0, 8}]", "O[x]^9");
    check("InverseSeries[Series[x + x^2, {x, 0, 5}]] - Series[(-1 + Sqrt[1 + 4 x])/2, {x, 0, 5}]",
          "O[x]^6");
    check("Normal[InverseSeries[Series[Exp[x], {x, 0, 4}], y] - Series[Log[y], {y, 1, 4}]]", "0");
}

/* ---- StringTemplate: TemplateObject, <* *> expressions, options ----------
 * Expected strings are the reference's for the same inputs (TextString of a
 * non-string value aside: the reference's script-mode TextString prints
 * FullForm, Mathilda's the output form). */

static void test_string_templates(void) {
    check("StringTemplate[\"a `x` b `y`\"][<|\"x\" -> 1, \"y\" -> 2|>]",
          "\"a 1 b 2\"");
    check("StringTemplate[\"a `1` b `2`\"][{5, 6}]",
          "\"a {5, 6} b \"");
    check("StringTemplate[\"a <* #x + 1 *> b\"][<|\"x\" -> 1|>]",
          "\"a 2 b\"");
    check("StringTemplate[\"a <* #1^2 *> b `2`\"][3, 4]",
          "\"a 9 b 4\"");
    check("StringTemplate[\"a <* Range[#n] *> b\"][<|\"n\" -> 3|>]",
          "\"a {1, 2, 3} b\"");
    check("StringTemplate[\"v=<* #a *>\"][<|a -> 7|>]",
          "\"v=\"");
    check("StringTemplate[\"`a`\"][<|a -> 1|>]",
          "\"\"");
    check("TemplateApply[StringTemplate[\"a `1` b `2`\"], {1, 2}]",
          "\"a 1 b 2\"");
    check("TemplateApply[StringTemplate[\"`` and ``\"], {1, 2}]",
          "\"1 and 2\"");
    check("TemplateApply[StringTemplate[\"<*#2*>\"], {1, 2}]",
          "\"2\"");
    check("TemplateApply[StringTemplate[\"a `` b\"]]",
          "\"a  b\"");
    check("TemplateApply[StringTemplate[\"a `1` b\"], 5]",
          "\"a 5 b\"");
    check("TemplateApply[\"`a`-`b`\", <|\"a\" -> 1, \"b\" -> 2|>]",
          "\"1-2\"");
    check("StringTemplate[\"`a` and `b`\", InsertionFunction -> (ToUpperCase[ToString[#]] &)][<|\"a\" -> \"x\", \"b\" -> y|>]",
          "\"X and Y\"");
    check("StringTemplate[\"`a` and `b`\", CombinerFunction -> List][<|\"a\" -> \"x\", \"b\" -> \"y\"|>]",
          "{{\"x\", \" and \", \"y\"}}");
    check("StringTemplate[\"`a`!\", CombinerFunction -> g, InsertionFunction -> h][<|\"a\" -> 1, \"b\" -> 2|>]",
          "g[{h[1], \"!\"}]");
    check("StringTemplate[\"x=`2`\"][1]",
          "\"x=\"");
    check("StringTemplate[\"x=<*1+1*>\"][]",
          "\"x=2\"");
    check("StringTemplate[\"x=<*#*>\"][7]",
          "\"x=7\"");
    check("StringTemplate[\"x=`a`\"]",
          "TemplateObject[{\"x=\", TemplateSlot[\"a\"]}, CombinerFunction -> StringJoin, InsertionFunction -> TextString, MetaInformation -> <||>]");
    check("FullForm[StringTemplate[\"<*#*> <*#2*> <* #x *> `` `3`\"]]",
          "TemplateObject[List[TemplateExpression[TemplateSlot[1]], \" \", TemplateExpression[TemplateSlot[2]], \" \", TemplateExpression[TemplateSlot[\"x\"]], \" \", TemplateSlot[1], \" \", TemplateSlot[3]], Rule[CombinerFunction, StringJoin], Rule[InsertionFunction, TextString], Rule[MetaInformation, Association[]]]");
    check("TemplateObject[{\"x=\", TemplateSlot[\"a\"]}][<|\"a\" -> 3|>]",
          "{\"x=\", 3}");
    check("StringTemplate[\"<*If[#a > 0, \\\"pos\\\", \\\"neg\\\"]*>\"][<|\"a\" -> -1|>]",
          "\"neg\"");
    check("StringTemplate[\"`a`\"][<|\"a\" -> \"q\"|>, <|\"a\" -> 3|>]",
          "\"q\"");
    check("StringTemplate[\"`` ``\"][a, b, c]",
          "\"a b\"");
    check("StringTemplate[x]",
          "StringTemplate[x]");
    check("StringTemplate[\"`a\"][<|\"a\" -> 1|>]",
          "\"`a\"");
    check("StringTemplate[\"<* 1 + \"][<|\"a\" -> 1|>]",
          "\"<* 1 + \"");
    check("StringTemplate[\"<* Map[#^2 &, {1, 2}] *>-`1`\"][5]",
          "\"{1, 4}-5\"");
    check("Attributes[TemplateExpression]",
          "{HoldAll, Protected}");
}

/* ---- BinCounts: automatic unit bins, dx, {min, max[, dx]}, edges, k-D -----
 * Expected counts are the reference's for the same inputs: unit bins from
 * Ceiling[min] - 1 to Floor[max] + 1, the bin opened by a computed edge
 * (0.6 in [0.6, 0.9) for width 0.3), a SparseArray for >= 100 cells at most a
 * tenth nonzero.  The packed cases also run on the buffer. */

static void test_bincounts(void) {
    check("BinCounts[{1, 3, 2, 1, 4, 5, 6, 2}]",
          "{0, 2, 2, 1, 1, 1, 1}");
    check("BinCounts[{1., 3, 2, 1, 4, 5, 6, 2}]",
          "{0, 2, 2, 1, 1, 1, 1}");
    check("BinCounts[{0.5, 0.7, 1.2, 3.3}]",
          "{2, 1, 0, 1}");
    check("BinCounts[{-3, 10, 25, 7}]",
          "{0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1}");
    check("BinCounts[{-2.5, 1}]",
          "{1, 0, 0, 0, 1}");
    check("BinCounts[{5, 5, 5}]",
          "{0, 3}");
    check("BinCounts[{0.001, 0.002, 0.0035}]",
          "{3}");
    check("BinCounts[{1/2, 3/2, 7/3}]",
          "{1, 1, 1}");
    check("BinCounts[Range[1000]/7.] == Join[{6}, Table[7, 142]]",
          "True");
    check("BinCounts[{1, 3, 2, 1, 4, 5, 6, 2}, 2]",
          "{2, 3, 2, 1}");
    check("BinCounts[{1, 2, 3}, 1/2]",
          "{0, 1, 0, 1, 0, 1}");
    check("BinCounts[{1, 3, 2}, 2.5]",
          "{2, 1}");
    check("BinCounts[{-1.5, 2, 3}, 0.5]",
          "{0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1}");
    check("BinCounts[Range[10]^2, 10]",
          "{3, 1, 1, 1, 1, 0, 1, 0, 1, 0, 1}");
    check("BinCounts[{0.3, 0.6, 0.9}, 0.3]",
          "{0, 1, 1, 1}");
    check("BinCounts[{1/3, 2/3, 1}, 1/3]",
          "{0, 1, 1, 1}");
    check("BinCounts[{1, 3, 2, 1, 4, 5, 6, 2}, {0, 10, 3}]",
          "{4, 3, 1}");
    check("BinCounts[{1, 2, 3}, {0, 5}]",
          "{0, 1, 1, 1, 0}");
    check("BinCounts[{1, 2, 3}, {0, 3.5, 1}]",
          "{0, 1, 1}");
    check("BinCounts[{1, 2, 3}, {3, 0, 1}]",
          "{}");
    check("BinCounts[{1, 2, 3}, {0, 4, 1/2}]",
          "{0, 0, 1, 0, 1, 0, 1, 0}");
    check("BinCounts[{0.3, 0.6, 0.9}, {0, 1, 0.3}]",
          "{0, 1, 1}");
    check("BinCounts[{1, 3, 2, 1, 4, 5, 6, 2}, {{0, 2, 5, 10}}]",
          "{2, 4, 2}");
    check("BinCounts[{1, 2, 3}, {{-Infinity, 2, Infinity}}]",
          "{1, 2}");
    check("BinCounts[{a, 1, 2}, 1]",
          "{0, 1, 1}");
    check("BinCounts[{1 + I, 2}]",
          "{0, 1}");
    check("BinCounts[{{1, 2}, {3, 4}, {1, 1}, {5, 0.5}}]",
          "{{0, 0, 0, 0, 0}, {0, 1, 1, 0, 0}, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 1}, {0, 0, 0, 0, 0}, {1, 0, 0, 0, 0}}");
    check("BinCounts[{{1, 2}, {3, 4}, {1, 1}, {5, 0.5}}, {0, 6, 2}, {0, 6, 3}]",
          "{{2, 0}, {0, 1}, {1, 0}}");
    check("BinCounts[{{1, 2}, {3, 4}, {1, 1}, {5, 0.5}}, {{0, 2, 6}}, {{0, 3, 6}}]",
          "{{2, 0}, {1, 1}}");
    check("BinCounts[{{1, 2, 3}, {3, 4, 5}}, {0, 6, 2}, {0, 6, 2}, {0, 6, 3}]",
          "{{{0, 0}, {0, 1}, {0, 0}}, {{0, 0}, {0, 0}, {0, 1}}, {{0, 0}, {0, 0}, {0, 0}}}");
    check("BinCounts[{{1, a}, {2, 2}}, {0, 3, 1}, {0, 3, 1}]",
          "{{0, 0, 0}, {0, 0, 0}, {0, 0, 1}}");
    check("BinCounts[{{1, 2}, {2, 2}}, 1, 1]",
          "{{0, 0}, {0, 1}, {0, 1}}");
    check("BinCounts[{{1, 2}, {3, 4}}, 2]",
          "BinCounts[{{1, 2}, {3, 4}}, 2]");
    check("BinCounts[{1, 2}, x]",
          "BinCounts[{1, 2}, x]");
    check("BinCounts[{1, 2}, {0, 3, -1}]",
          "BinCounts[{1, 2}, {0, 3, -1}]");
    check("Head[BinCounts[{1, 2, 3, 10, 11, 12, 100}]]",
          "SparseArray");
    check("Normal[BinCounts[{1, 2, 3, 10, 11, 12, 100}]] == ReplacePart[Table[0, 101], {{2} -> 1, {3} -> 1, {4} -> 1, {11} -> 1, {12} -> 1, {13} -> 1, {101} -> 1}]",
          "True");
    check("{Head[BinCounts[{1, 98}]], Head[BinCounts[{1, 99}]], Head[BinCounts[Join[Range[19], {200}]]], Head[BinCounts[Join[Range[20], {200}]]]}",
          "{List, SparseArray, SparseArray, List}");
    check("Module[{d = N[Range[0, 99999]]/1000}, {NDArrayQ[d], BinCounts[d, {0, 100, 10}]}]",
          "{True, {10000, 10000, 10000, 10000, 10000, 10000, 10000, 10000, 10000, 10000}}");
    check("Module[{d = Range[0, 99999]}, {NDArrayQ[d], BinCounts[d, {0, 100000, 25000}]}]",
          "{True, {25000, 25000, 25000, 25000}}");
    check("Module[{d = N[Range[0, 99999]]/1000}, BinCounts[d, 25] == BinCounts[Developer`FromPackedArray[d], 25]]",
          "True");
    check("Module[{m = Table[{i/100., Mod[i, 7]/7.}, {i, 0, 999}]}, {NDArrayQ[m], Total[BinCounts[m, {0, 10, 5}, {0, 1, 1/2}], 2]}]",
          "{True, 1000}");
}

/* ---- #227: delays and periodic (geometric) transforms ----------------------
 * The delay rule used to replace the one exponential it found by 1, also in a
 * denominator: 1/(s (1 + E^-s)) became HeavisideTheta[t - 1]/2.  Exponential
 * shifts now factor exactly, F = Sum_j z^j c_j(s)/(D(z) Ds(s)), z = E^(-w s);
 * a geometric D gives a finite sum to Floor[t/T].  Every answer below was
 * checked numerically against the defining integral at s = 1.3 (piecewise
 * NIntegrate over [k/4, (k+1)/4], k < 240). */
static void test_ilt_periodic(void) {
    /* the issue's inputs */
    check("InverseLaplaceTransform[1/(s (1 + E^(-s))), s, t]", "1/2 (1 + (-1)^Floor[t])");
    check("InverseLaplaceTransform[1/(s^2 (1 + E^(-s))), s, t]",
          "1/4 (1 + 2 t - (-1)^Floor[t] (1 - 2 t + 2 Floor[t]))");
    check("InverseLaplaceTransform[1/(s (1 - E^(-s))), s, t]", "1 + Floor[t]");
    check("InverseLaplaceTransform[E^s/(E^s - 1), s, t]",
          "Sum[DiracDelta[t - K[1]], {K[1], 0, Infinity}]");
    check("InverseLaplaceTransform[1/(s (1 + E^(-s))), s, t] /. t -> {0.5, 1.5, 2.5, 3.7}",
          "{1, 0, 1, 0}");
    check("LaplaceTransform[InverseLaplaceTransform[1/(s (1 - E^(-s))), s, t], t, s]",
          "E^s/((-1 + E^s) s)");
    /* alternating / periodic families */
    check("InverseLaplaceTransform[1/(s (1 - E^(-s))^2), s, t]", "1/2 (1 + Floor[t]) (2 + Floor[t])");
    check("InverseLaplaceTransform[1/(s (2 - E^(-s))), s, t]", "1 - 2^(-1 - Floor[t])");
    check("InverseLaplaceTransform[E^(2 s)/(s (E^(3 s) - 1)), s, t]", "1 + Floor[1/3 (-1 + t)]");
    check("InverseLaplaceTransform[1/(s (1 - E^(-s)) (1 + E^(-2 s))), s, t]",
          "2 + Floor[1/4 (-1 + t)] + Floor[1/4 t]");
    check("InverseLaplaceTransform[1/((s^2 + 1) (1 - E^(-Pi s))), s, t]",
          "1/2 (Sin[t] + Sin[t - Pi Floor[t/Pi]])");
    check("InverseLaplaceTransform[Sech[s]/s, s, t]", "1 + (-1)^Floor[1/2 (-1 + t)]");
    check("InverseLaplaceTransform[1/(s (1 + E^(-a s))), s, t]", "1/2 (1 + (-1)^Floor[t/a])");
    check("InverseLaplaceTransform[1/(1 + E^(-s)), s, t]",
          "Sum[(-1)^K[1] DiracDelta[t - K[1]], {K[1], 0, Infinity}]");
    /* a shift that does not factor is a decline, never a dropped exponential */
    check("InverseLaplaceTransform[1/(s + E^(-s)), s, t]", "InverseLaplaceTransform[1/(E^(-s) + s), s, t]");
    check("InverseLaplaceTransform[Log[1 + E^(-s)], s, t]",
          "InverseLaplaceTransform[Log[1 + E^(-s)], s, t]");
    check("InverseLaplaceTransform[E^(2 s)/s, s, t]", "InverseLaplaceTransform[E^(2 s)/s, s, t]");
    /* delays: constant parts of the exponent, non-linear parts, DiracDelta */
    check("InverseLaplaceTransform[E^(-(s + 1))/(s + 1), s, t]", "HeavisideTheta[-1 + t]/E^t");
    check("InverseLaplaceTransform[E^(-s) E^(-Sqrt[s]), s, t]",
          "HeavisideTheta[-1 + t]/(2 E^(1/(4 (-1 + t))) Sqrt[Pi] (-1 + t)^(3/2))");
    check("InverseLaplaceTransform[E^(-a s - b s)/s, s, t]", "HeavisideTheta[-a - b + t]");
    check("InverseLaplaceTransform[E^(-s), s, t]", "DiracDelta[-1 + t]");
    check("InverseLaplaceTransform[(s + 1) E^(-2 s)/s, s, t]", "DiracDelta[-2 + t] + HeavisideTheta[-2 + t]");
    check("InverseLaplaceTransform[E^(-1.5 s)/s, s, t]", "HeavisideTheta[-1.5 + t]");
    /* audit: new table pairs and forms */
    check("InverseLaplaceTransform[1/(Sqrt[s] + 1), s, t]", "1/(Sqrt[Pi] Sqrt[t]) - E^t Erfc[Sqrt[t]]");
    check("InverseLaplaceTransform[Exp[-a/s]/s, s, t]", "BesselJ[0, 2 Sqrt[a t]]");
    check("InverseLaplaceTransform[Exp[2/s]/s, s, t]", "BesselI[0, 2 Sqrt[2 t]]");
    check("InverseLaplaceTransform[Exp[-1/s]/s^3, s, t]", "t BesselJ[2, 2 Sqrt[t]]");
    check("InverseLaplaceTransform[1/Sqrt[s (s + 1)], s, t]", "BesselI[0, 1/2 t]/E^(1/2 t)");
    check("InverseLaplaceTransform[Sqrt[s + 1] - Sqrt[s], s, t]", "(1 - E^(-t))/(2 Sqrt[Pi] t^(3/2))");
    check("InverseLaplaceTransform[1/(s^3 + 1), s, t]",
          "1/(3 E^t) - 1/3 E^(1/2 t) Cos[1/2 Sqrt[3] t] + (E^(1/2 t) Sin[1/2 Sqrt[3] t])/Sqrt[3]");
    /* lists, several variables, options */
    check("InverseLaplaceTransform[{1/s, 1/s^2}, s, t]", "{1, t}");
    check("InverseLaplaceTransform[1/((s1 + 1) (s2 + 2)), {s1, s2}, {t1, t2}]", "E^(-t1 - 2 t2)");
    check("InverseLaplaceTransform[Exp[-k Sqrt[s]], s, t, Assumptions -> k > 0]",
          "k/(2 E^(k^2/(4 t)) Sqrt[Pi] t^(3/2))");
}

/* ---- the transform tables -----------------------------------------------
 * Each pair is the reference's (forms may differ in arrangement); every
 * non-distributional pair was checked numerically against the defining
 * integral (NIntegrate of f E^(-s t) at s = 5/2 for the inverse Laplace
 * pairs, of f E^(I b w t) at w = 7/10 for the Fourier pairs). */

static void test_transform_tables(void) {
    check("InverseLaplaceTransform[1/Sqrt[s], s, t]",
          "1/(Sqrt[Pi] Sqrt[t])");
    check("InverseLaplaceTransform[s^(-nu), s, t]",
          "t^(-1 + nu)/Gamma[nu]");
    check("InverseLaplaceTransform[s^(-5/2), s, t]",
          "(4 t^(3/2))/(3 Sqrt[Pi])");
    check("InverseLaplaceTransform[1/Sqrt[s + a], s, t]",
          "1/(E^(a t) Sqrt[Pi] Sqrt[t])");
    check("InverseLaplaceTransform[1/(s - a)^nu, s, t]",
          "(E^(a t) t^(-1 + nu))/Gamma[nu]");
    check("InverseLaplaceTransform[1/Sqrt[2 s], s, t]",
          "1/(Sqrt[2] Sqrt[Pi] Sqrt[t])");
    check("InverseLaplaceTransform[Log[s]/s, s, t]",
          "-EulerGamma - Log[t]");
    check("InverseLaplaceTransform[Log[s + a]/(s + a), s, t]",
          "(-EulerGamma - Log[t])/E^(a t)");
    check("InverseLaplaceTransform[ArcTan[a/s], s, t]",
          "Sin[a t]/t");
    check("InverseLaplaceTransform[ArcCot[s], s, t]",
          "Sin[t]/t");
    check("InverseLaplaceTransform[Log[(s + a)/(s + b)], s, t]",
          "(-E^(-a t) + E^(-b t))/t");
    check("InverseLaplaceTransform[Log[1 + a^2/s^2], s, t]",
          "(2 - 2 Cos[a t])/t");
    check("InverseLaplaceTransform[Exp[-a Sqrt[s]], s, t]",
          "ConditionalExpression[a/(2 E^(a^2/(4 t)) Sqrt[Pi] t^(3/2)), a > 0]");
    check("InverseLaplaceTransform[Exp[-a Sqrt[s]]/s, s, t]",
          "ConditionalExpression[Erfc[a/(2 Sqrt[t])], a > 0]");
    check("InverseLaplaceTransform[Exp[-a Sqrt[s]]/Sqrt[s], s, t]",
          "ConditionalExpression[1/(E^(a^2/(4 t)) Sqrt[Pi] Sqrt[t]), a > 0]");
    check("InverseLaplaceTransform[Exp[-2 Sqrt[s]]/s, s, t]",
          "Erfc[1/Sqrt[t]]");
    check("InverseLaplaceTransform[Exp[-a Sqrt[s + b]], s, t]",
          "ConditionalExpression[(a E^(-a^2/(4 t) - b t))/(2 Sqrt[Pi] t^(3/2)), a > 0]");
    check("InverseLaplaceTransform[1/(s^2 + a^2)^2, s, t]",
          "-(t Cos[a t])/(2 a^2) + Sin[a t]/(2 a^3)");
    check("InverseLaplaceTransform[s/(s^2 + a^2)^2, s, t]",
          "(t Sin[a t])/(2 a)");
    check("InverseLaplaceTransform[1/(s^2 + 4)^2, s, t]",
          "-1/8 t Cos[2 t] + 1/16 Sin[2 t]");
    check("InverseLaplaceTransform[1/Sqrt[s^2 + a^2], s, t]",
          "BesselJ[0, a t]");
    check("InverseLaplaceTransform[1/Sqrt[s^2 - a^2], s, t]",
          "BesselI[0, a t]");
    check("InverseLaplaceTransform[1/Sqrt[s^2 + 2 s + 5], s, t]",
          "BesselJ[0, 2 t]/E^t");
    check("InverseLaplaceTransform[s/(s^2 + a^2)^(3/2), s, t]",
          "t BesselJ[0, a t]");
    check("InverseLaplaceTransform[1/(s^2 + a^2)^(3/2), s, t]",
          "(t BesselJ[1, a t])/a");
    check("InverseLaplaceTransform[1/(s^2 + a^2), s, t]",
          "Sin[a t]/a");
    check("InverseLaplaceTransform[s/(s^2 + a^2), s, t]",
          "Cos[a t]");
    check("InverseLaplaceTransform[1/(s (s^2 + a^2)), s, t]",
          "1/a^2 - Cos[a t]/a^2");
    check("InverseLaplaceTransform[Exp[-3 s]/Sqrt[s], s, t]",
          "HeavisideTheta[-3 + t]/(Sqrt[Pi] Sqrt[-3 + t])");
    check("InverseLaplaceTransform[a/s + b/Sqrt[s], s, t]",
          "a + b/(Sqrt[Pi] Sqrt[t])");
    check("InverseLaplaceTransform[1/(s Sqrt[s + 1]), s, t]",
          "Erf[Sqrt[t]]");
    check("InverseLaplaceTransform[1/(Sqrt[s] (s + 1)), s, t]",
          "(Sqrt[t] Erf[Sqrt[-t]])/(E^t Sqrt[-t])");
    check("InverseLaplaceTransform[Log[s]/s^2, s, t]",
          "t (1 - EulerGamma - Log[t])");
    check("InverseLaplaceTransform[1, s, t]",
          "DiracDelta[t]");
    check("InverseLaplaceTransform[s, s, t]",
          "Derivative[1][DiracDelta][t]");
    check("InverseLaplaceTransform[F'[s], s, t]",
          "-t InverseLaplaceTransform[F[s], s, t]");
    check("InverseLaplaceTransform[F[s - a], s, t]",
          "InverseLaplaceTransform[F[-a + s], s, t]");
    check("InverseLaplaceTransform[Sqrt[s], s, t]",
          "InverseLaplaceTransform[Sqrt[s], s, t]");
    check("FourierTransform[Exp[-a t^2], t, w]",
          "1/(Sqrt[2 a] E^(w^2/(4 a)))");
    check("FourierTransform[Exp[-t^2/2], t, w]",
          "E^(-1/2 w^2)");
    check("FourierTransform[Exp[-a Abs[t]], t, w]",
          "(Sqrt[2] a)/(Sqrt[Pi] (a^2 + w^2))");
    check("FourierTransform[1/(t^2 + 1), t, w]",
          "Sqrt[Pi]/(Sqrt[2] E^Abs[w])");
    check("FourierTransform[1/t, t, w]",
          "(I Sqrt[Pi] Sign[w])/Sqrt[2]");
    check("FourierTransform[t/(1 + t^2), t, w]",
          "(I Sqrt[Pi] Sign[w])/(Sqrt[2] E^Abs[w])");
    check("FourierTransform[1/(1 + t^2)^2, t, w]",
          "(Sqrt[Pi] (1 + Abs[w]))/(2 Sqrt[2] E^Abs[w])");
    check("FourierTransform[t^2/(1 + t^2), t, w]",
          "-Sqrt[Pi]/(Sqrt[2] E^Abs[w]) + Sqrt[2] Sqrt[Pi] DiracDelta[w]");
    check("FourierTransform[Sinc[t], t, w]",
          "(Sqrt[Pi] (Sign[1 - w] + Sign[1 + w]))/(2 Sqrt[2])");
    check("FourierTransform[Sinc[a t], t, w]",
          "(Sqrt[Pi] (Sign[a - w] + Sign[a + w]))/(2 Sqrt[2] a)");
    check("FourierTransform[UnitBox[t], t, w]",
          "Sinc[1/2 w]/(Sqrt[2] Sqrt[Pi])");
    check("FourierTransform[UnitTriangle[t], t, w]",
          "Sinc[1/2 w]^2/(Sqrt[2] Sqrt[Pi])");
    check("FourierTransform[UnitBox[t - 1], t, w]",
          "(E^(I w) Sinc[1/2 w])/(Sqrt[2] Sqrt[Pi])");
    check("FourierTransform[UnitBox[a t], t, w]",
          "Sinc[w/(2 a)]/(Sqrt[2] Sqrt[Pi] Abs[a])");
    check("FourierTransform[HeavisideTheta[t], t, w]",
          "I/(Sqrt[2] Sqrt[Pi] w) + (Sqrt[Pi] DiracDelta[w])/Sqrt[2]");
    check("FourierTransform[HeavisideTheta[t] Exp[-a t], t, w]",
          "1/(Sqrt[2] Sqrt[Pi] (a - I w))");
    check("FourierTransform[HeavisideTheta[t] t Exp[-t], t, w]",
          "-1/(Sqrt[2 Pi] (I + w)^2)");
    check("FourierTransform[DiracDelta[t], t, w]",
          "1/(Sqrt[2] Sqrt[Pi])");
    check("FourierTransform[DiracDelta[t - a], t, w]",
          "E^(I a w)/(Sqrt[2] Sqrt[Pi])");
    check("FourierTransform[DiracDelta'[t], t, w]",
          "-(I w)/(Sqrt[2] Sqrt[Pi])");
    check("FourierTransform[1, t, w]",
          "Sqrt[2] Sqrt[Pi] DiracDelta[w]");
    check("FourierTransform[t^2, t, w]",
          "-Sqrt[2] Sqrt[Pi] Derivative[2][DiracDelta][w]");
    check("FourierTransform[t Exp[-t^2], t, w]",
          "((1/2*I) w)/(Sqrt[2] E^(1/4 w^2))");
    check("FourierTransform[t^2 Exp[-t^2], t, w]",
          "(2 - w^2)/(4 Sqrt[2] E^(1/4 w^2))");
    check("FourierTransform[Sign[t], t, w]",
          "(I Sqrt[2])/(Sqrt[Pi] w)");
    check("FourierTransform[Sign[t] Exp[-Abs[t]], t, w]",
          "(I Sqrt[2] w)/(Sqrt[Pi] (1 + w^2))");
    check("FourierTransform[Abs[t], t, w]",
          "-Sqrt[2]/(Sqrt[Pi] w^2)");
    check("FourierTransform[Exp[-(t - 1)^2], t, w]",
          "E^(I w - 1/4 w^2)/Sqrt[2]");
    check("FourierTransform[Exp[-Abs[t]] Cos[t], t, w]",
          "(Sqrt[2/Pi] (2 + w^2))/(4 + w^4)");
    check("FourierTransform[Cos[t], t, w]",
          "(Sqrt[Pi] DiracDelta[-1 + w])/Sqrt[2] + (Sqrt[Pi] DiracDelta[1 + w])/Sqrt[2]");
    check("FourierTransform[Exp[I a t], t, w]",
          "Sqrt[2] Sqrt[Pi] DiracDelta[a + w]");
    check("FourierTransform[Exp[-t^2], t, w, FourierParameters -> {1, -1}]",
          "Sqrt[Pi]/E^(1/4 w^2)");
    check("FourierTransform[Exp[-t^2], t, w, FourierParameters -> {-1, 1}]",
          "1/(2 E^(1/4 w^2) Sqrt[Pi])");
    check("FourierTransform[Exp[-t^2], t, w, FourierParameters -> {0, -2 Pi}]",
          "Sqrt[Pi]/E^(Pi^2 w^2)");
    check("FourierTransform[UnitBox[t], t, w, FourierParameters -> {0, -2 Pi}]",
          "Sinc[Pi w]");
    check("FourierTransform[1/(t^2 + 1), t, w, FourierParameters -> {0, -2 Pi}]",
          "Pi/E^(2 Pi Abs[w])");
    check("FourierTransform[Exp[-a Abs[t]], t, w, FourierParameters -> {-1, 1}]",
          "a/(Pi (a^2 + w^2))");
    check("FourierTransform[f'[t], t, w]",
          "-I w FourierTransform[f[t], t, w]");
    check("FourierTransform[f''[t], t, w]",
          "-w^2 FourierTransform[f[t], t, w]");
    check("FourierTransform[f'[t], t, w, FourierParameters -> {1, -1}]",
          "I w FourierTransform[f[t], t, w, FourierParameters -> {1, -1}]");
    check("FourierTransform[f[t - 3], t, w]",
          "FourierTransform[f[-3 + t], t, w]");
    check("InverseFourierTransform[Sqrt[2/Pi]/(1 + w^2), w, t]",
          "E^(-Abs[t])");
    check("InverseFourierTransform[1, w, t]",
          "Sqrt[2] Sqrt[Pi] DiracDelta[t]");
    check("InverseFourierTransform[Exp[-w^2], w, t, FourierParameters -> {1, -1}]",
          "1/(2 E^(1/4 t^2) Sqrt[Pi])");
    check("InverseFourierTransform[F'[w], w, t]",
          "I t InverseFourierTransform[F[w], w, t]");
    check("FourierCosTransform[Exp[-t], t, w]",
          "Sqrt[2]/(Sqrt[Pi] (1 + w^2))");
    check("FourierSinTransform[Exp[-t], t, w]",
          "(Sqrt[2] w)/(Sqrt[Pi] (1 + w^2))");
    check("FourierCosTransform[Exp[-a t], t, w]",
          "(Sqrt[2] a)/(Sqrt[Pi] (a^2 + w^2))");
    check("FourierSinTransform[Exp[-a t], t, w]",
          "(Sqrt[2] w)/(Sqrt[Pi] (a^2 + w^2))");
    check("FourierCosTransform[Exp[-t^2], t, w]",
          "1/(Sqrt[2] E^(1/4 w^2))");
    check("FourierSinTransform[t Exp[-t^2], t, w]",
          "w/(2 Sqrt[2] E^(1/4 w^2))");
    check("FourierSinTransform[1/t, t, w]",
          "(Sqrt[Pi] Sign[w])/Sqrt[2]");
    check("FourierCosTransform[1/(1 + t^2), t, w]",
          "Sqrt[Pi]/(Sqrt[2] E^Abs[w])");
    check("FourierCosTransform[UnitBox[t], t, w]",
          "(Sqrt[2] Sin[1/2 w])/(Sqrt[Pi] w)");
    check("FourierCosTransform[Exp[-t], t, w, FourierParameters -> {1, -1}]",
          "2/(1 + w^2)");
    check("FourierSinTransform[Exp[-t], t, w, FourierParameters -> {-1, 1}]",
          "w/(Pi + Pi w^2)");
    check("InverseFourierSinTransform[Exp[-w], w, t]",
          "(Sqrt[2] t)/(Sqrt[Pi] (1 + t^2))");
    check("InverseFourierCosTransform[Exp[-w], w, t]",
          "Sqrt[2]/(Sqrt[Pi] (1 + t^2))");
}

/* ---- Minimize / Maximize: smooth transcendental and periodic ------------- */

static void test_minimize_transcendental(void) {
    check("Minimize[Exp[x] + Exp[-x], x]", "{2, {x -> 0}}");
    check("Maximize[Sin[x], x]", "{1, {x -> 1/2 Pi}}");
    check("Minimize[Sin[x], x]", "{-1, {x -> -1/2 Pi}}");
    check("Maximize[x Exp[-x^2], x]", "{1/(Sqrt[2] Sqrt[E]), {x -> 1/Sqrt[2]}}");
    check("Minimize[Exp[x] - 2 x, x]", "{2 - 2 Log[2], {x -> Log[2]}}");
    /* periodic with two critical families; the point comes back real */
    check("Minimize[Cos[x] + Cos[2 x], x]", "{-9/8, {x -> -Pi + ArcTan[Sqrt[15]]}}");
    check("Minimize[Cosh[x - 1], x]", "{1, {x -> 1}}");
    check("First[Maximize[Sin[x] + Cos[x], x]] == Sqrt[2]", "True");
    /* unbounded below: the minimum is not attained (natt) */
    check("Quiet[Minimize[x - Sinh[x], x]]", "{-Infinity, {x -> Indeterminate}}");
    /* an infimum that is never attained declines */
    check("Minimize[Exp[x], x]", "Minimize[E^x, x]");
    check("Minimize[ArcTan[x], x]", "Minimize[ArcTan[x], x]");
    /* x + Sin[x] has infinitely many non-periodic critical points */
    check("Minimize[x + 2 Sin[x], x]", "Minimize[x + 2 Sin[x], x]");
    check("{MinValue[x^2 - 2 x, x], ArgMin[x^2 - 2 x, x], MaxValue[Sin[x], x], ArgMax[Sin[x], x]}",
          "{-1, 1, 1, 1/2 Pi}");
    check("ArgMin[(x - 1)^2 + (y + 2)^2, {x, y}]", "{1, -2}");
    check("MinValue[Exp[x], x]", "MinValue[E^x, x]");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();

    TEST(test_right_composition);
    TEST(test_stirling);
    TEST(test_catalan_subfactorial);
    TEST(test_integer_heads);
    TEST(test_integer_surfaces);
    TEST(test_logic_connectives);
    TEST(test_truth_tables);
    TEST(test_boolean_minimize);
    TEST(test_roots);
    TEST(test_functional);
    TEST(test_strings_formatting);
    TEST(test_stats_vectors);
    TEST(test_special_functions);
    TEST(test_transforms);
    TEST(test_string_templates);
    TEST(test_bincounts);
    TEST(test_transform_tables);
    TEST(test_ilt_periodic);
    TEST(test_minimize_transcendental);

    if (g_fail) { printf("%d review2 builtin checks failed\n", g_fail); return 1; }
    printf("All review2 builtin tests passed!\n");
    return 0;
}
