/* Regression tests for DiscretePlot (src/graphics/listplot.c) and RegionPlot
 * (src/graphics/contourplot.c): the review findings of PR #242 and the
 * iterator / region semantics around them.  Everything is checked
 * structurally -- sample values, polygon areas, options, messages -- never
 * by pixels.  MATHILDA_NO_GRAPHICS_WINDOW keeps the suite headless. */
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "core.h"
#include "test_utils.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

/* `src` must evaluate to True. */
static void expect_true(const char* src) { assert_eval_eq(src, "True", 0); }

/* Helpers in the session: ys[g] the sample heights of a plot's Points,
 * xy[g] its points, area[g] the total area of its Polygons (shoelace). */
static void define_helpers(void) {
    assert_eval_eq("ys[g_] := Flatten[Cases[g, Point[p_] :> p[[All, 2]], Infinity]]; "
                   "xy[g_] := Flatten[Cases[g, Point[p_] :> p, Infinity], 1]; "
                   "shoe[p_] := Abs[Total[MapThread[#1[[1]] #2[[2]] - #2[[1]] #1[[2]] &, "
                   "{p, RotateLeft[p]}]]]/2; "
                   "area[g_] := Total[Cases[g, Polygon[p_] :> shoe[p], Infinity]]; "
                   "near[a_, b_, tol_] := Abs[N[a - b]] < tol; Null", "Null", 0);
}

/* ---- DiscretePlot ---- */

/* Finding 1: an exact iterator is sampled exactly, as Table is, then N'd;
 * a machine-real body (compiled) at exact n lost every digit past 2^53. */
static void test_discrete_exact_iterator(void) {
    expect_true("ys[DiscretePlot[Mod[3^n, 10], {n, 38, 41}]] == N[Table[Mod[3^n, 10], {n, 38, 41}]]");
    expect_true("ys[DiscretePlot[Mod[3^n, 10], {n, 38, 41}]] == {9., 7., 1., 3.}");
    expect_true("ys[DiscretePlot[Mod[n!, 1000], {n, 23, 23}]] == {0.}");
    expect_true("ys[DiscretePlot[Quotient[10^n + 7, 3] - Quotient[10^n, 3], {n, 17, 19}]] == {2., 2., 2.}");
    expect_true("ys[DiscretePlot[2^n + 1 - 2^n, {n, 60, 63}]] == {1., 1., 1., 1.}");
    expect_true("ys[DiscretePlot[Binomial[2 n, n], {n, 30, 33}]] == N[Table[Binomial[2 n, n], {n, 30, 33}]]");
    /* rational abscissae are exact too */
    expect_true("ys[DiscretePlot[Mod[10^20 n, 7], {n, 0, 1, 1/3}]] == "
                "N[Table[Mod[10^20 n, 7], {n, 0, 1, 1/3}]]");
    /* machine-real iterators keep the compiled path and agree with Table */
    expect_true("ys[DiscretePlot[Sin[n], {n, 0., 2., 0.5}]] == Table[Sin[n], {n, 0., 2., 0.5}]");
    expect_true("ys[DiscretePlot[Sin[n], {n, 0, 2, 1/2}]] == N[Table[Sin[n], {n, 0, 2, 1/2}]]");
}

/* Iterator forms, descending and rational steps, explicit lists, empty. */
static void test_discrete_iterator_forms(void) {
    expect_true("xy[DiscretePlot[m^2, {m, 3}]] == {{1., 1.}, {2., 4.}, {3., 9.}}");
    expect_true("xy[DiscretePlot[m^2, {m, 2, 4}]] == {{2., 4.}, {3., 9.}, {4., 16.}}");
    expect_true("xy[DiscretePlot[m, {m, 0, 1, 1/4}]] == N[Table[{m, m}, {m, 0, 1, 1/4}]]");
    expect_true("xy[DiscretePlot[m, {m, 3, 1, -1}]] == {{1., 1.}, {2., 2.}, {3., 3.}}");
    expect_true("xy[DiscretePlot[m, {m, 1, 0, -1/3}]] == N[Sort[Table[{m, m}, {m, 1, 0, -1/3}]]]");
    expect_true("xy[DiscretePlot[m^2, {m, {1, 5, 2}}]] == {{1., 1.}, {2., 4.}, {5., 25.}}");
    expect_true("xy[DiscretePlot[m, {m, 1, 2, 0.5}]] == {{1., 1.}, {1.5, 1.5}, {2., 2.}}");
    /* an empty iterator says so and stays unevaluated */
    assert_eval_eq("Quiet[Check[DiscretePlot[m, {m, 3, 1}], bad, DiscretePlot::eitr]]", "bad", 0);
    assert_eval_eq("Quiet[Check[DiscretePlot[m, {m, {}}], bad, DiscretePlot::eitr]]", "bad", 0);
    assert_eval_eq("Head[Quiet[DiscretePlot[m, {m, {}}]]]", "DiscretePlot", 0);
}

/* Finding 6: a malformed iterator is reported once (by Table), not twice. */
static void test_discrete_iterb_once(void) {
    assert_eval_eq("Quiet[Check[DiscretePlot[n, {n, x}], bad, Table::iterb]]", "bad", 0);
    assert_eval_eq("Quiet[Check[DiscretePlot[n, {n, x}], bad, DiscretePlot::iterb]]",
                   "DiscretePlot[n, {n, x}]", 0);
}

/* Finding 2: a series with no numeric sample keeps its index for the
 * palette, PlotStyle, Filling and legend label. */
static void test_discrete_series_index(void) {
    assert_eval_eq("Cases[DiscretePlot[{I n, n}, {n, 3}, PlotLegends -> {\"first\", \"second\"}], "
                   "_$PlotLegendData, Infinity]",
                   "{$PlotLegendData[{RGBColor[0.880722, 0.611041, 0.142051], \"second\"}]}", 0);
    expect_true("DeleteDuplicates[Cases[First[DiscretePlot[{I n, n}, {n, 3}]], _RGBColor, Infinity]] == "
                "{RGBColor[0.880722, 0.611041, 0.142051]}");
    expect_true("g = First[DiscretePlot[{I n, n}, {n, 3}, PlotStyle -> {Red, Blue}]]; "
                "MemberQ[g, RGBColor[0, 0, 1], Infinity] && FreeQ[g, RGBColor[1, 0, 0]]");
    /* Filling -> {2 -> Axis} still fills the second series */
    expect_true("Count[DiscretePlot[{I n, n}, {n, 3}, Filling -> {2 -> Axis}], _Line, Infinity] == 3");
    /* ListPlot: the same mechanism */
    assert_eval_eq("Cases[ListPlot[{{a, b, c}, {1, 2, 3}}, PlotLegends -> {\"first\", \"second\"}], "
                   "_$PlotLegendData, Infinity]",
                   "{$PlotLegendData[{RGBColor[0.880722, 0.611041, 0.142051], \"second\"}]}", 0);
    /* ... and normal input is unchanged */
    assert_eval_eq("InputForm[ListPlot[{{1, 2, 3}, {3, 2, 1}}, PlotLegends -> Automatic]]",
                   "Graphics[{RGBColor[0.368417, 0.506779, 0.709798], Point[{{1.0, 1.0}, {2.0, 2.0}, "
                   "{3.0, 3.0}}], RGBColor[0.880722, 0.611041, 0.142051], Point[{{1.0, 3.0}, {2.0, 2.0}, "
                   "{3.0, 1.0}}]}, Axes -> True, AspectRatio -> 0.6180339887498948, "
                   "PlotStyle -> RGBColor[0.2, 0.4, 0.8], $PlotLegendData[{RGBColor[0.368417, "
                   "0.506779, 0.709798], \"1\"}, {RGBColor[0.880722, 0.611041, 0.142051], \"2\"}]]", 0);
}

/* Non-numeric samples break a Joined run; the global value of n survives. */
static void test_discrete_gaps_and_scope(void) {
    assert_eval_eq("Cases[DiscretePlot[If[m == 3, missing, m], {m, 5}, Joined -> True, "
                   "Filling -> None], Line[p_] :> Length[p], Infinity]", "{2, 2}", 0);
    assert_eval_eq("Cases[DiscretePlot[If[m == 2, missing, m], {m, 4}, Joined -> True, "
                   "Filling -> None], Line[p_] :> Length[p], Infinity]", "{2}", 0);
    assert_eval_eq("n = 7; DiscretePlot[n^2, {n, 3}]; DiscretePlot[n, {n, 0., 1., 0.5}]; n", "7", 0);
    assert_eval_eq("Clear[n]; n", "n", 0);
}

/* Filling None / Automatic (the default, to the axis) / a numeric level. */
static void test_discrete_filling(void) {
    assert_eval_eq("Count[DiscretePlot[m^2, {m, 3}, Filling -> None], _Line, Infinity]", "0", 0);
    expect_true("Cases[DiscretePlot[m^2, {m, 3}, Filling -> Automatic], Line[p_] :> p, Infinity] == "
                "{{{1, 0}, {1, 1}}, {{2, 0}, {2, 4}}, {{3, 0}, {3, 9}}}");
    expect_true("Cases[DiscretePlot[m^2, {m, 3}], Line[p_] :> p[[1, 2]], Infinity] == {0, 0, 0}");
    expect_true("Cases[DiscretePlot[m^2, {m, 3}, Filling -> 2], Line[p_] :> p[[1, 2]], Infinity] == "
                "{2, 2, 2}");
}

/* ---- RegionPlot ---- */

/* Areas within the grid tolerance (75 cells, 4 bisections per crossing). */
static void test_region_areas(void) {
    expect_true("near[area[RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}]], Pi, 0.01]");
    expect_true("near[area[RegionPlot[1/4 < x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}]], 3 Pi/4, 0.01]");
    expect_true("near[area[RegionPlot[x < -1/2 || x > 1/2, {x, -1, 1}, {y, -1, 1}]], 2, 0.01]");
    expect_true("near[area[RegionPlot[!(x^2 + y^2 < 1), {x, -1, 1}, {y, -1, 1}]], 4 - Pi, 0.01]");
    expect_true("near[area[RegionPlot[Xor[x > 0, y > 0], {x, -1, 1}, {y, -1, 1}]], 2, 0.01]");
    expect_true("near[area[RegionPlot[-1/2 < x < 1/2, {x, -1, 1}, {y, -1, 1}]], 2, 0.01]");
    /* a predicate undefined on part of the domain (Log of a negative) */
    expect_true("near[area[RegionPlot[Log[x] < 0, {x, -1, 1}, {y, -1, 1}]], 2, 0.01]");
    /* refinement of crossings: MaxRecursion -> 4 is far closer than 0 */
    expect_true("e0 = Abs[area[RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 10, "
                "MaxRecursion -> 0]] - Pi]; e4 = Abs[area[RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, "
                "{y, -1, 1}, PlotPoints -> 10, MaxRecursion -> 4]] - Pi]; e4 < 0.05 && e4 < e0/5");
}

/* Fill faces and the outline share their crossing points. */
static void test_region_fill_matches_outline(void) {
    expect_true("g = RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 10]; "
                "SubsetQ[Union[Flatten[Cases[g, Polygon[p_] :> p, Infinity], 1]], "
                "Union[Flatten[Cases[g, Line[p_] :> p, Infinity], 1]]]");
    expect_true("g = RegionPlot[Xor[x > 0, y > 0], {x, -1, 1}, {y, -1, 1}, PlotPoints -> 9]; "
                "SubsetQ[Union[Flatten[Cases[g, Polygon[p_] :> p, Infinity], 1]], "
                "Union[Flatten[Cases[g, Line[p_] :> p, Infinity], 1]]]");
}

static void test_attributes(void) {
    assert_eval_eq("Attributes[DiscretePlot]", "{HoldAll, Protected}", 0);
    assert_eval_eq("Attributes[RegionPlot]", "{HoldAll, Protected}", 0);
}

/* Finding 3: RegionFunction restricts the region; unknown and ContourPlot-only
 * options are reported (RegionPlot::optx) and the call stays unevaluated. */
static void test_region_options(void) {
    expect_true("near[area[RegionPlot[True, {x, -1, 1}, {y, -1, 1}, "
                "RegionFunction -> Function[{x, y}, x > 0]]], 2, 0.01]");
    expect_true("near[area[RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, "
                "RegionFunction -> Function[{x, y}, y > 0]]], Pi/2, 0.01]");
    expect_true("near[area[RegionPlot[True, {x, -1, 1}, {y, -1, 1}, "
                "RegionFunction -> (#1 < 0 &)]], 2, 0.01]");
    expect_true("MemberQ[Options[RegionPlot], RegionFunction -> None]");
    assert_eval_eq("Quiet[Check[RegionPlot[True, {x, -1, 1}, {y, -1, 1}, Foo -> 1], bad, "
                   "RegionPlot::optx]]", "bad", 0);
    assert_eval_eq("Head[Quiet[RegionPlot[True, {x, -1, 1}, {y, -1, 1}, Foo -> 1]]]", "RegionPlot", 0);
    assert_eval_eq("Quiet[Check[RegionPlot[True, {x, -1, 1}, {y, -1, 1}, Contours -> 3], bad, "
                   "RegionPlot::optx]]", "bad", 0);
    assert_eval_eq("Quiet[Check[RegionPlot[True, {x, -1, 1}, {y, -1, 1}, ColorFunction -> Hue], bad, "
                   "RegionPlot::optx]]", "bad", 0);
    /* Graphics options are passed through, not reported */
    assert_eval_eq("Head[Check[RegionPlot[x > 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "ImageSize -> 300, PlotLabel -> \"r\", Axes -> True], bad]]", "Graphics", 0);
}

/* Finding 6: a style with no colour keeps the translucent default fill. */
static void test_region_style_opacity(void) {
    assert_eval_eq("Cases[RegionPlot[x > 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "PlotStyle -> Dashed], _Opacity, Infinity]", "{Opacity[0.3]}", 0);
    assert_eval_eq("Cases[RegionPlot[x > 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "PlotStyle -> Red], _Opacity, Infinity]", "{Opacity[1]}", 0);
    assert_eval_eq("Cases[RegionPlot[x > 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "PlotStyle -> Directive[Red, Dashed]], _Opacity, Infinity]", "{Opacity[1]}", 0);
    assert_eval_eq("Cases[RegionPlot[x > 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4], "
                   "_Opacity, Infinity]", "{Opacity[0.3]}", 0);
}

/* Finding 5: a Throw / Abort in the predicate (or RegionFunction, or a
 * DiscretePlot body) ends the plot at once and propagates. */
static void test_unwind_propagates(void) {
    assert_eval_eq("k = 0; {Catch[RegionPlot[(k++; Throw[\"t\"]), {x, -1, 1}, {y, -1, 1}, "
                   "PlotPoints -> 3]], k}", "{\"t\", 1}", 0);
    assert_eval_eq("k = 0; {Catch[RegionPlot[x > 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 3, "
                   "RegionFunction -> Function[{x, y}, k++; Throw[\"rf\"]]]], k}", "{\"rf\", 1}", 0);
    assert_eval_eq("k = 0; {Catch[RegionPlot[If[x > 0.5, k++; Throw[x], x > 0], {x, -1, 1}, "
                   "{y, -1, 1}, PlotPoints -> 4]], k}", "{1.0, 1}", 0);
    assert_eval_eq("CheckAbort[RegionPlot[Abort[], {x, -1, 1}, {y, -1, 1}], aborted]", "aborted", 0);
    assert_eval_eq("k = 0; {Catch[DiscretePlot[(k++; Throw[\"d\"]), {n, 1, 10}]], k}", "{\"d\", 1}", 0);
    assert_eval_eq("k = 0; {Catch[DiscretePlot[If[n > 3, k++; Throw[n], n], {n, 1, 10}]], k}",
                   "{4, 1}", 0);
    assert_eval_eq("k = 0; {Catch[ContourPlot[(k++; Throw[\"c\"]), {x, -1, 1}, {y, -1, 1}, "
                   "PlotPoints -> 3]], k}", "{\"c\", 1}", 0);
    assert_eval_eq("Clear[k]; Null", "Null", 0);
}

static void test_leaks(void) {
    assert_eval_leak_free("DiscretePlot[Mod[3^n, 10], {n, 38, 41}]");
    assert_eval_leak_free("DiscretePlot[{I n, n}, {n, 3}, PlotLegends -> {\"a\", \"b\"}]");
    assert_eval_leak_free("ListPlot[{{a, b}, {1, 2}}, PlotLegends -> Automatic]");
    assert_eval_leak_free("RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 6, "
                          "RegionFunction -> Function[{x, y}, x > 0], Mesh -> 2]");
    assert_eval_leak_free("Quiet[RegionPlot[True, {x, -1, 1}, {y, -1, 1}, Foo -> 1]]");
    assert_eval_leak_free("Catch[RegionPlot[Throw[1], {x, -1, 1}, {y, -1, 1}, PlotPoints -> 3]]");
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();
    define_helpers();

    TEST(test_discrete_exact_iterator);
    TEST(test_discrete_iterator_forms);
    TEST(test_discrete_iterb_once);
    TEST(test_discrete_series_index);
    TEST(test_discrete_gaps_and_scope);
    TEST(test_discrete_filling);
    TEST(test_region_areas);
    TEST(test_region_fill_matches_outline);
    TEST(test_attributes);
    TEST(test_region_options);
    TEST(test_region_style_opacity);
    TEST(test_unwind_propagates);
    TEST(test_leaks);

    printf("All DiscretePlot / RegionPlot tests passed.\n");
    return 0;
}
