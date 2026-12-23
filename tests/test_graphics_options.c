/* Regression tests for the shared graphics option layer
 * (src/graphics/graphics_options.c, docs/design/graphics_options.md) and the
 * option-handling issues it fixed.  Everything is checked structurally --
 * option values, InputForm of the result, the notebook's Plotly JSON --
 * never by pixels.  MATHILDA_NO_GRAPHICS_WINDOW keeps the suite headless. */
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "core.h"
#include "test_utils.h"
#include "graphics_json.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

/* The Plotly JSON of `src` (a Graphics3D), or exit. Caller frees. */
static char* json3d_of(const char* src) {
    Expr* g = evaluate(parse_expression(src));
    char* json = g ? graphics3d_to_plotly_json(g) : NULL;
    if (!json) { printf("FAIL: no Plotly JSON for %s\n", src); exit(1); }
    expr_free(g);
    return json;
}

/* The integers of the JSON array following `key` ("\"i\":"), into out[]. */
static size_t json_int_array(const char* json, const char* key, long* out, size_t max) {
    const char* p = strstr(json, key);
    size_t n = 0;
    if (!p) return 0;
    p = strchr(p, '[');
    if (!p) return 0;
    p++;
    while (*p && *p != ']' && n < max) {
        char* end;
        long v = strtol(p, &end, 10);
        if (end == p) break;
        out[n++] = v;
        p = end;
        while (*p == ',' || *p == ' ') p++;
    }
    return n;
}

/* The number of entries of the JSON array following `key`. */
static size_t json_array_len(const char* json, const char* key) {
    const char* p = strstr(json, key);
    if (!p || !(p = strchr(p, '['))) return 0;
    if (p[1] == ']') return 0;
    size_t n = 1;
    for (p++; *p && *p != ']'; p++) if (*p == ',') n++;
    return n;
}

static void expect(bool ok, const char* what) {
    if (!ok) { printf("FAIL: %s\n", what); exit(1); }
}

/* ---- #209: Plotly mesh indices for exact coordinates ---- */
void test_issue209_exact_coordinates_in_mesh3d(void) {
    const char* cases[] = {
        "Graphics3D[{Polygon[{{0, 0, 0}, {1, 0, 0}, {1/2, Sqrt[3]/2, 0}}]}]",
        "Graphics3D[{Polygon[{{0, 0, 0}, {1, 0, 0}, {N[1/2, 20], 1, 0}}]}]",
        "Graphics3D[{Polygon[{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}], Polygon[{{0, 0, 1}, {1, 0, 1}, {1/2, 1, 1}}]}]",
        "Graphics3D[{Polygon[{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {{0, 0, 1}, {1, 0, 1}, {0, 1, 1}}, {{0, 0, 2}, {1, 0, 2}, {0, 1, 2}}}]}]",
    };
    const size_t want_v[] = { 3, 3, 6, 9 };
    const size_t want_t[] = { 1, 1, 2, 3 };
    for (size_t c = 0; c < 4; c++) {
        char* json = json3d_of(cases[c]);
        size_t nv = json_array_len(json, "\"x\":");
        long idx[64];
        size_t ni = json_int_array(json, "\"i\":", idx, 64);
        size_t nj = json_int_array(json, "\"j\":", idx + 16, 16);
        size_t nk = json_int_array(json, "\"k\":", idx + 32, 16);
        expect(nv == want_v[c], "mesh3d keeps every vertex of an exact polygon");
        expect(ni == want_t[c] && nj == ni && nk == ni, "one triangle per polygon");
        for (size_t t = 0; t < ni; t++) {
            expect(idx[t] >= 0 && (size_t)idx[t] < nv, "i index in range");
            expect(idx[16 + t] >= 0 && (size_t)idx[16 + t] < nv, "j index in range");
            expect(idx[32 + t] >= 0 && (size_t)idx[32 + t] < nv, "k index in range");
            /* each triangle uses its own polygon's three vertices */
            expect((size_t)idx[t] == 3 * t && (size_t)idx[16 + t] == 3 * t + 1
                   && (size_t)idx[32 + t] == 3 * t + 2, "triangle indexes its own polygon");
        }
        free(json);
    }
    /* The vertex 1/2, Sqrt[3]/2 is written as a number. */
    char* json = json3d_of(cases[0]);
    expect(strstr(json, "0.8660254") != NULL, "exact coordinate is numericised");
    free(json);
    /* A List is a style scope: the red stays inside it. */
    json = json3d_of("Graphics3D[{{Red, Polygon[{{0,0,0},{1,0,0},{0,1,0}}]}, Polygon[{{0,0,1},{1,0,1},{0,1,1}}]}]");
    expect(strstr(json, "rgba(255,0,0") != NULL, "scoped colour is used");
    const char* fc = strstr(json, "\"facecolor\":");
    expect(fc && strstr(fc, "rgba(255,0,0") && strstr(strstr(fc, "rgba(255,0,0") + 5, "rgba(255,0,0") == NULL,
           "the colour ends with its scope");
    free(json);
}

/* ---- #196: a 3D plot's PlotStyle lives on its primitives ---- */
void test_issue196_plotstyle_on_3d_primitives(void) {
    assert_eval_eq("c = ParametricPlot3D[{t, t^2, t^3}, {t, 0, 1}, PlotStyle -> Red]; "
                   "p = Graphics3D[Point[{0, 0, 0}]]; Options[c, PlotStyle]", "{}", 0);
    assert_eval_eq("{FreeQ[c, RGBColor[1, 0, 0]], FreeQ[Show[p, c], RGBColor[1, 0, 0]], "
                   "FreeQ[Show[c, p], RGBColor[1, 0, 0]]}", "{False, False, False}", 0);
    /* the red stays in the curve's scope: the point's scope has none */
    assert_eval_eq("FreeQ[Show[c, p][[1, 2]], RGBColor[1, 0, 0]]", "True", 0);
    assert_eval_eq("Options[Show[c, p], PlotStyle]", "{}", 0);
    /* Plot3D and a ParametricPlot3D surface: the same rule */
    assert_eval_eq("s = Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotStyle -> Red, PlotPoints -> 3]; "
                   "{Options[s, PlotStyle], First[s[[1]]]}", "{{}, RGBColor[1, 0, 0]}", 0);
    assert_eval_eq("{FreeQ[Show[p, s], RGBColor[1, 0, 0]], FreeQ[Show[s, p][[1, 2]], RGBColor[1, 0, 0]]}",
                   "{False, True}", 0);
    assert_eval_eq("Options[ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, PlotStyle -> Green], PlotStyle]",
                   "{}", 0);
    /* a PlotStyle list styles the curves/surfaces in turn */
    assert_eval_eq("Cases[ParametricPlot3D[{{t, 0, 0}, {0, t, 0}}, {t, 0, 1}, PlotStyle -> {Red, Blue}][[1]], "
                   "_RGBColor]", "{RGBColor[1, 0, 0], RGBColor[0, 0, 1]}", 0);
    /* a hand-written Graphics3D with a PlotStyle option: Show bakes it into its scope */
    assert_eval_eq("Show[Graphics3D[Point[{0, 0, 0}], PlotStyle -> Red], Graphics3D[Point[{1, 1, 1}]]][[1]]",
                   "{{RGBColor[1, 0, 0], Point[{0, 0, 0}]}, {Point[{1, 1, 1}]}}", 0);
}

/* ---- #197: Show keeps the PlotRange of a 3D plot ---- */
void test_issue197_show_keeps_3d_plotrange(void) {
    assert_eval_eq("s = Plot3D[x^2 + y^2, {x, -1, 1}, {y, -1, 1}, PlotRange -> {0, 1}]; "
                   "p = Graphics3D[Point[{0, 0, 0}]]; Options[Show[s, p], PlotRange]",
                   "{PlotRange -> {{-1.0, 1.0}, {-1.0, 1.0}, {0.0, 1.0}}}", 0);
    assert_eval_eq("Options[Show[s, p, PlotRange -> {0, 1}], PlotRange]", "{PlotRange -> {0, 1}}", 0);
    /* a hand-written Graphics3D with a z band {min, max} */
    assert_eval_eq("Options[Show[Graphics3D[Point[{{0, 0, 0}, {1, 1, 5}}], PlotRange -> {0, 1}], p], PlotRange]",
                   "{PlotRange -> {{0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}}}", 0);
}

/* ---- #198: ParametricPlot3D accepts every Mesh form ---- */
void test_issue198_parametricplot3d_mesh_forms(void) {
    assert_eval_eq("Head /@ {ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, Mesh -> 3], "
                   "ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, Mesh -> Automatic], "
                   "ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, Mesh -> {2, 5}], "
                   "ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, Mesh -> None], "
                   "ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}], "
                   "ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, Mesh -> 3, PlotPoints -> {5, 7}]}",
                   "{Graphics3D, Graphics3D, Graphics3D, Graphics3D, Graphics3D, Graphics3D}", 0);
    assert_eval_eq("Options[ParametricPlot3D, Mesh]", "{Mesh -> Automatic}", 0);
    assert_eval_eq("Table[Count[ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, Mesh -> m], _Line, Infinity], "
                   "{m, {3, {2, 5}, Automatic, None, {{0.5}, {0.25, 0.75}}}}]",
                   "{6, 7, 30, 0, 3}", 0);
    /* MeshStyle is honoured */
    assert_eval_eq("MemberQ[ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, Mesh -> 2, MeshStyle -> Red][[1]], "
                   "RGBColor[1, 0, 0]]", "True", 0);
    /* a curve: Mesh -> n draws n points */
    assert_eval_eq("Cases[ParametricPlot3D[{t, t, t}, {t, 0, 1}, Mesh -> 3], Point[p_] :> Length[p], Infinity]",
                   "{3}", 0);
}

/* ---- #199: Plot3D draws Mesh -> n as n equally spaced lines ---- */
void test_issue199_plot3d_mesh_count(void) {
    assert_eval_eq("xl[g_] := Sort[Cases[g, Line[p_] /; Length[Union[p[[All, 1]]]] == 1 :> p[[1, 1]], Infinity]]; "
                   "yl[g_] := Sort[Cases[g, Line[p_] /; Length[Union[p[[All, 2]]]] == 1 :> p[[1, 2]], Infinity]]; "
                   "g3 = Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 10, Mesh -> 3]; "
                   "Max[Abs[xl[g3] - {0.25, 0.5, 0.75}]] < 10^-9 && Max[Abs[yl[g3] - {0.25, 0.5, 0.75}]] < 10^-9",
                   "True", 0);
    assert_eval_eq("g26 = Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 10, Mesh -> {2, 6}]; "
                   "{Max[Abs[xl[g26] - {1/3, 2/3}]] < 10^-9, Max[Abs[yl[g26] - Range[6]/7]] < 10^-9}",
                   "{True, True}", 0);
    assert_eval_eq("ga = Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 10]; "
                   "{Length[xl[ga]], Max[Abs[xl[ga] - Range[15]/16]] < 10^-9}", "{15, True}", 0);
    assert_eval_eq("Count[Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 10, Mesh -> None], _Line, Infinity]",
                   "0", 0);
    /* Mesh -> All: one line per interior sample row */
    assert_eval_eq("Length[xl[Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 10, MaxRecursion -> 0, Mesh -> All]]]",
                   "8", 0);
}

/* ---- #200: the style inside Filling -> {i -> {target, style}} ---- */
void test_issue200_filling_style_per_curve(void) {
    assert_eval_eq("MemberQ[Plot[x, {x, 0, 1}, Filling -> {1 -> {Axis, Red}}], RGBColor[1, 0, 0], Infinity]",
                   "True", 0);
    assert_eval_eq("MemberQ[Plot[x, {x, 0, 1}, Filling -> Axis, FillingStyle -> Red], RGBColor[1, 0, 0], Infinity]",
                   "True", 0);
    /* only the curves listed are filled */
    assert_eval_eq("Count[Plot[x, {x, 0, 1}, Filling -> {2 -> Axis}], _Polygon, Infinity]", "0", 0);
    assert_eval_eq("g = Plot[{x, x + 2}, {x, 0, 1}, PlotPoints -> 5, MaxRecursion -> 0, "
                   "Filling -> {2 -> {1, Red}}]; {Count[g, _Polygon, Infinity] > 0, "
                   "Min[Cases[g, Polygon[p_] :> Min[p[[All, 2]]], Infinity]]}", "{True, 1.0}", 0);
    assert_eval_eq("MemberQ[ListPlot[{1, 2, 3}, Filling -> {1 -> {Axis, Red}}], RGBColor[1, 0, 0], Infinity]",
                   "True", 0);
}

/* ---- #203: PlotRange[g] and AbsoluteOptions[g, PlotRange] ---- */
void test_discreteplot(void) {
    assert_eval_eq("g = DiscretePlot[n^2, {n, 3}]; {Head[g], Count[g, _Line, Infinity], "
                   "Cases[g, _Point, Infinity] === Cases[ListPlot[{1, 4, 9}], _Point, Infinity]}",
                   "{Graphics, 3, True}", 0);
    assert_eval_eq("Cases[DiscretePlot[n^2, {n, 3, 1, -1}], _Point, Infinity] === "
                   "Cases[g, _Point, Infinity]", "True", 0);
    assert_eval_eq("Cases[DiscretePlot[n^2, {n, {1, 3, 2}}], _Point, Infinity] === "
                   "Cases[g, _Point, Infinity]", "True", 0);
    assert_eval_eq("Cases[DiscretePlot[n^2, {n, 1, 2, 1/2}], _Point, Infinity] === "
                   "Cases[ListPlot[{{1, 1}, {1.5, 2.25}, {2, 4}}], _Point, Infinity]", "True", 0);
    assert_eval_eq("Count[DiscretePlot[{{n}, {n^2, n + 1}}, {n, 3}], _Point, Infinity]", "3", 0);
    assert_eval_eq("Count[DiscretePlot[{n}, {n, 3}], _Point, Infinity]", "1", 0);
    assert_eval_eq("Head[DiscretePlot[{}, {n, 3}]]", "Graphics", 0);
    assert_eval_eq("n = 42; {Cases[DiscretePlot[If[IntegerQ[n], n, -1], {n, 3}], _Point, Infinity] "
                   "=== Cases[ListPlot[{1, 2, 3}], _Point, Infinity], n}", "{True, 42}", 0);
    assert_eval_eq("Clear[n]; g = DiscretePlot[{n, -n}, {n, 2}, {Filling -> None, PlotStyle -> {Red, Blue}}]; "
                   "{Count[g, _Point, Infinity], Count[g, _Line, Infinity]}", "{2, 0}", 0);
    assert_eval_eq("Count[DiscretePlot[n^2, {n, 4}, Joined -> True, Filling -> None], _Line, Infinity]",
                   "1", 0);
    assert_eval_eq("Count[DiscretePlot[If[n == 3, missing, n], {n, 5}, Joined -> True, "
                   "Filling -> None], _Line, Infinity]", "2", 0);
    assert_eval_eq("Count[DiscretePlot[missing[n], {n, 5}], _Point, Infinity]", "0", 0);
    assert_eval_eq("Quiet[Check[DiscretePlot[n, {n, 3, 1}], bad]]", "bad", 0);
    assert_eval_eq("Clear[g]; Options[DiscretePlot, Filling]", "{Filling -> Automatic}", 0);
    assert_eval_leak_free("DiscretePlot[Sin[n], {n, 0, 6}, PlotStyle -> Red]");
}

void test_regionplot(void) {
    assert_eval_eq("g = RegionPlot[x < 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4]; "
                   "{Cases[g, _Opacity, Infinity], Count[g, AbsoluteThickness[2.], Infinity], "
                   "Length[DeleteDuplicates[Cases[g, _RGBColor, Infinity]]]}",
                   "{{Opacity[0.3]}, 2, 1}", 0);
    assert_eval_eq("r = RegionPlot[x < 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, PlotStyle -> Red]; "
                   "{Cases[r, _Opacity, Infinity], Count[r, RGBColor[1, 0, 0], Infinity], "
                   "Last[Cases[r, _RGBColor, Infinity]] === Last[Cases[g, _RGBColor, Infinity]]}",
                   "{{Opacity[1]}, 1, True}", 0);
    assert_eval_eq("r = RegionPlot[{x < 0, y < 0}, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "PlotStyle -> {Red, Blue}]; {Count[r, RGBColor[1, 0, 0], Infinity], Count[r, RGBColor[0, 0, 1], Infinity], "
                   "Count[r, Opacity[1], Infinity]}", "{1, 1, 2}", 0);
    assert_eval_eq("Cases[RegionPlot[x < 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "PlotStyle -> Directive[Red, Opacity[0.6]]], _Opacity, Infinity]", "{Opacity[0.6]}", 0);
    assert_eval_eq("r = RegionPlot[x < 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, PlotStyle -> None]; "
                   "{Count[r, _Polygon, Infinity], Count[r, _Line, Infinity] > 0}", "{0, True}", 0);
    assert_eval_eq("r = RegionPlot[x < 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "BoundaryStyle -> Black]; Count[r, Evaluate[Black], Infinity]", "1", 0);
    assert_eval_eq("RegionPlot[x < 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "BoundaryStyle -> Automatic] === g", "True", 0);
    assert_eval_eq("Clear[r]; Count[RegionPlot[x < 0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 4, "
                   "BoundaryStyle -> None], _Line, Infinity]", "0", 0);
    assert_eval_eq("g = RegionPlot[x^2 + y^2 < 1, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 8]; "
                   "{Head[g], Count[g, _Polygon, Infinity] > 0, Count[g, _Line, Infinity] > 0}",
                   "{Graphics, True, True}", 0);
    assert_eval_eq("Count[RegionPlot[False, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4], "
                   "_Polygon | _Line, Infinity]", "0", 0);
    assert_eval_eq("Count[RegionPlot[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4], "
                   "_Polygon, Infinity]", "0", 0);
    assert_eval_eq("g = RegionPlot[True, {x, 0, 1}, {y, 0, 1}, PlotPoints -> {4, 5}, "
                   "BoundaryStyle -> None]; {Count[g, _Polygon, Infinity], Count[g, _Line, Infinity]}",
                   "{5, 0}", 0);
    assert_eval_eq("Count[RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4, "
                   "BoundaryStyle -> None, Mesh -> All], _Line, Infinity] > 0", "True", 0);
    assert_eval_eq("Count[RegionPlot[{{True}, {True, True}}, {x, 0, 1}, {y, 0, 1}, "
                   "PlotPoints -> 4], _Polygon, Infinity]", "12", 0);
    assert_eval_eq("Head[RegionPlot[{}, {x, 0, 1}, {y, 0, 1}]]", "Graphics", 0);
    assert_eval_eq("x = 8; y = 9; g = RegionPlot[{x < y, x + y < 1}, {x, 0, 1}, {y, 0, 1}, "
                   "{PlotPoints -> 4, PlotStyle -> {Red, Blue}, PlotLegends -> Automatic}]; "
                   "{Head[g], Count[g, _Polygon, Infinity] > 0, x, y}", "{Graphics, True, 8, 9}", 0);
    assert_eval_eq("Clear[g, x, y]; Options[RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, "
                   "PlotPoints -> 4, Frame -> False], Frame]", "{Frame -> False}", 0);
    assert_eval_eq("Options[RegionPlot, BoundaryStyle]", "{BoundaryStyle -> Automatic}", 0);
    assert_eval_eq("Quiet[Check[RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 1], msg]]", "msg", 0);
    assert_eval_leak_free("RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4, "
                          "PlotStyle -> Green, BoundaryStyle -> Red, Mesh -> 2]");
}

void test_issue203_plotrange_of_graphics(void) {
    assert_eval_eq("PlotRange[Graphics[Line[{{0, 0}, {1, 2}}]]]", "{{0.0, 1.0}, {0.0, 2.0}}", 0);
    assert_eval_eq("PlotRange[Graphics[Line[{{0, 0}, {1, 2}}], PlotRange -> {{0, 5}, All}]]",
                   "{{0.0, 5.0}, {0.0, 2.0}}", 0);
    assert_eval_eq("PlotRange[Graphics[Line[{{0, 0}, {1, 2}}], PlotRange -> {0, 1}]]",
                   "{{0.0, 1.0}, {0.0, 1.0}}", 0);
    assert_eval_eq("PlotRange[Graphics3D[Point[{{0, 0, 0}, {1, 2, 3}}], PlotRange -> {0, 1}]]",
                   "{{0.0, 1.0}, {0.0, 2.0}, {0.0, 1.0}}", 0);
    assert_eval_eq("PlotRange[Plot[Sin[x], {x, 0, 3}, PlotRange -> 0.5]]", "{{0.0, 3.0}, {-0.5, 0.5}}", 0);
    assert_eval_eq("r = PlotRange[Plot[Sin[x], {x, 0, 3}]]; {r[[1]], Abs[r[[2, 2]] - 1] < 10^-3}",
                   "{{0.0, 3.0}, True}", 0);
    assert_eval_eq("Head[AbsoluteOptions[Plot[Sin[x], {x, 0, 3}], PlotRange]]", "List", 0);
    assert_eval_eq("AbsoluteOptions[Graphics[Line[{{0, 0}, {1, 2}}], Axes -> True]]",
                   "{Axes -> True, PlotRange -> {{0.0, 1.0}, {0.0, 2.0}}}", 0);
    assert_eval_eq("PlotRange[x]", "PlotRange[x]", 0);
}

/* ---- #206: a PlotPoints list shorter than the variables ---- */
void test_issue206_short_plotpoints_list(void) {
    assert_eval_eq("Head /@ {ParametricPlot3D[{q1, q2, q1 + q2}, {q1, 0, 1}, {q2, 0, 1}, PlotPoints -> {2}], "
                   "ParametricPlot3D[{q1, q2, q1 + q2}, {q1, 0, 1}, {q2, 0, 1}, PlotPoints -> {2, 2}], "
                   "ParametricPlot3D[{q1, q2, q1 + q2}, {q1, 0, 1}, {q2, 0, 1}, PlotPoints -> 2], "
                   "Plot[x, {x, 0, 1}, PlotPoints -> {10}], Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> {4}], "
                   "ContourPlot[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> {10}], "
                   "DensityPlot[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> {10, Automatic}]}",
                   "{Graphics3D, Graphics3D, Graphics3D, Graphics, Graphics3D, Graphics, Graphics}", 0);
    /* the missing count is the default (25 for ParametricPlot3D) */
    assert_eval_eq("Count[ParametricPlot3D[{q1, q2, q1 + q2}, {q1, 0, 1}, {q2, 0, 1}, PlotPoints -> {3}, Mesh -> None], "
                   "_Polygon, Infinity]", "48", 0);
    /* a count below 2 is still refused */
    assert_eval_eq("Head[Plot[x, {x, 0, 1}, PlotPoints -> {1}]]", "Plot", 0);
}

/* ---- #207: Show of GraphicsRow / GraphicsGrid / GraphicsArray ---- */
void test_issue207_show_of_layouts(void) {
    assert_eval_eq("g1 = Graphics[Circle[]]; g2 = Graphics[Disk[]]; "
                   "Head /@ {Show[GraphicsRow[{g1, g2}]], Show[GraphicsGrid[{{g1, g2}}]], "
                   "Quiet[Show[GraphicsArray[{g1, g2}]]], Show[GraphicsRow[{g1, g2}], Frame -> True], "
                   "GraphicsColumn[{g1, g2}]}",
                   "{Graphics, Graphics, Graphics, Graphics, Graphics}", 0);
    assert_eval_eq("Options[Show[GraphicsRow[{g1, g2}], Frame -> True], Frame]", "{Frame -> True}", 0);
    /* two unit cells side by side, 0.1 apart */
    assert_eval_eq("PlotRange[GraphicsRow[{g1, g2}]]", "{{0.0, 2.1}, {0.0, 1.0}}", 0);
    assert_eval_eq("PlotRange[GraphicsGrid[{{g1}, {g2}}]]", "{{0.0, 1.0}, {0.0, 2.1}}", 0);
    /* each cell's primitives are mapped into the cell: the disk is centred at x = 1.6 */
    assert_eval_eq("Cases[GraphicsRow[{g1, g2}], Disk[c_, r_] :> {c, r}, Infinity]",
                   "{{{1.6, 0.5}, {0.5, 0.5}}}", 0);
    /* a cell's style stays in its own scope */
    assert_eval_eq("FreeQ[GraphicsRow[{Plot[x, {x, 0, 1}, PlotStyle -> Red], g2}][[1, 2]], RGBColor[1, 0, 0]]",
                   "True", 0);
    assert_eval_eq("Check[GraphicsArray[{g1, g2}], fail] === fail", "True", 0);
}

/* ---- #208: a single-number PlotRange is stored resolved ---- */
void test_issue208_number_plotrange_resolved(void) {
    assert_eval_eq("p = Plot[Sin[x], {x, 0, 10}, PlotRange -> 0.5]; "
                   "{Options[p, PlotRange], Options[Show[p], PlotRange], Options[Show[p, Graphics[Point[{1, 0}]]], PlotRange]}",
                   "{{PlotRange -> {{0.0, 10.0}, {-0.5, 0.5}}}, {PlotRange -> {{0.0, 10.0}, {-0.5, 0.5}}}, "
                   "{PlotRange -> {{0.0, 10.0}, {-0.5, 0.5}}}}", 0);
    assert_eval_eq("l = ListPlot[{1, 2, 3, 4, 5, 6}, PlotRange -> 3]; "
                   "{Options[l, PlotRange], Options[Show[l, Graphics[Point[{0, 0}]]], PlotRange]}",
                   "{{PlotRange -> {{1.0, 6.0}, {-3.0, 3.0}}}, {PlotRange -> {{0.0, 6.0}, {-3.0, 3.0}}}}", 0);
    assert_eval_eq("s = Plot3D[x y, {x, -2, 2}, {y, -2, 2}, PlotRange -> 1]; "
                   "{Options[s, PlotRange], Options[Show[s, Graphics3D[Point[{0, 0, 0}]]], PlotRange]}",
                   "{{PlotRange -> {{-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}}}, "
                   "{PlotRange -> {{-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}}}}", 0);
    assert_eval_eq("Options[ParametricPlot[{2 Cos[t], Sin[t]}, {t, 0, 2 Pi}, PlotRange -> 1.5], PlotRange]",
                   "{PlotRange -> {{-1.5, 1.5}, {-1.5, 1.5}}}", 0);
    assert_eval_eq("Options[ParametricPlot3D[{Cos[t], Sin[t], u}, {t, 0, 2 Pi}, {u, 0, 3}, PlotRange -> 2], PlotRange]",
                   "{PlotRange -> {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}}}", 0);
    /* the {min, max} band and a per-axis spec are written out too; symbolic values stay */
    assert_eval_eq("Options[Plot[Sin[x], {x, 0, 10}, PlotRange -> {-0.5, 0.5}], PlotRange]",
                   "{PlotRange -> {{0.0, 10.0}, {-0.5, 0.5}}}", 0);
    assert_eval_eq("Options[Plot[Sin[x], {x, 0, 10}, PlotRange -> All], PlotRange]", "{PlotRange -> All}", 0);
    assert_eval_eq("Options[Plot[Sin[x], {x, 0, 10}], PlotRange]", "{}", 0);
}

/* ---- audit: ParametricPlot region + ColorFunction wrote past its array ---- */
void test_audit_param_region_colorfunction(void) {
    /* one colour and one polygon per cell: 2 * 19 * 19 primitives */
    assert_eval_eq("g = ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 3}, {r, 0, 1}, PlotPoints -> 20, "
                   "ColorFunction -> \"Rainbow\"]; {Count[g, _Polygon, Infinity], Count[g, _Hue, Infinity]}",
                   "{361, 361}", 0);
}

/* ---- audit: a global value of an iterator variable emptied a list-bodied plot ---- */
void test_audit_iterator_global_value(void) {
    assert_eval_eq("s = foo[1]; u = Graphics3D[{}]; "
                   "{Count[ParametricPlot3D[{s, u, s + u}, {s, 0, 1}, {u, 0, 1}, PlotPoints -> {3, 4}, Mesh -> None], "
                   "_Polygon, Infinity], Count[ParametricPlot[{s, s^2}, {s, 0, 1}], _Line, Infinity] > 0, "
                   "Count[ParametricPlot3D[{s, s, 1}, {s, 0, 1}], _Line, Infinity] > 0}",
                   "{6, True, True}", 0);
    assert_eval_eq("Clear[s, u]; s", "s", 0);
}

/* ---- audit: every back end reads PlotRange through the shared resolver ---- */
static char* json2d_of(const char* src) {
    Expr* g = evaluate(parse_expression(src));
    char* json = g ? graphics_to_plotly_json(g) : NULL;
    if (!json) { printf("FAIL: no Plotly JSON for %s\n", src); exit(1); }
    expr_free(g);
    return json;
}

void test_audit_backends_read_plotrange(void) {
    /* a bare number fixes both axes of a Graphics (it was ignored) */
    char* j = json2d_of("Graphics[Line[{{0, 0}, {1, 2}}], PlotRange -> 0.5]");
    const char* xa = strstr(j, "\"xaxis\"");
    const char* ya = strstr(j, "\"yaxis\"");
    expect(xa && strstr(xa, "\"range\":[-0.5,0.5]") && ya && strstr(ya, "\"range\":[-0.5,0.5]"),
           "PlotRange -> s fixes both notebook axes");
    free(j);
    /* {xspec, All}: x fixed, y automatic */
    j = json2d_of("Graphics[Line[{{0, 0}, {1, 2}}], PlotRange -> {{0, 5}, All}]");
    xa = strstr(j, "\"xaxis\"");
    ya = strstr(j, "\"yaxis\"");
    expect(xa && ya && strstr(xa, "\"range\":[0,5]") && strstr(xa, "\"range\":[0,5]") < ya
           && !strstr(ya, "\"range\""), "a per-axis spec fixes only its axis");
    free(j);
    /* 3D: the scene axes carry PlotRange; BoxRatios sets the aspect */
    char* k = json3d_of("Graphics3D[Point[{{0, 0, 0}, {1, 1, 5}}], PlotRange -> {0, 1}, BoxRatios -> {1, 1, 0.4}]");
    const char* za = strstr(k, "\"zaxis\"");
    expect(za && strstr(za, "\"range\":[0,1]"), "3D PlotRange {zmin, zmax} fixes the z axis");
    expect(strstr(k, "\"aspectmode\":\"manual\"") && strstr(k, "\"z\":0.4"), "BoxRatios sets the scene aspect");
    free(k);
}

/* ---- audit: Plot / ParametricPlot / PolarPlot read Mesh and MeshStyle through the shared grammar ---- */
void test_audit_curve_mesh_forms(void) {
    assert_eval_eq("Head /@ {Plot[Sin[x], {x, 0, 3}, Mesh -> 5], Plot[Sin[x], {x, 0, 3}, Mesh -> {5}], "
                   "Plot[Sin[x], {x, 0, 3}, Mesh -> Automatic], Plot[Sin[x], {x, 0, 3}, Mesh -> Full], "
                   "ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 3}, Mesh -> {3}], PolarPlot[1, {t, 0, 3}, Mesh -> Full], "
                   "Quiet[Plot[Sin[x], {x, 0, 3}, Mesh -> foo]]}",
                   "{Graphics, Graphics, Graphics, Graphics, Graphics, Graphics, Graphics}", 0);
    assert_eval_eq("Cases[Plot[Sin[x], {x, 0, 3}, Mesh -> 5], Point[p_] :> Length[p], Infinity]", "{5}", 0);
    assert_eval_eq("Cases[Plot[x, {x, 0, 3}, Mesh -> {1, 2}], Point[p_] :> p, Infinity]",
                   "{{{1.0, 1.0}, {2.0, 2.0}}}", 0);
    assert_eval_eq("Check[Plot[x, {x, 0, 1}, Mesh -> foo]; ok, msg]", "msg", 0);
    assert_eval_eq("MemberQ[Plot[x, {x, 0, 1}, Mesh -> 3, MeshStyle -> Red], RGBColor[1, 0, 0], Infinity]",
                   "True", 0);
    /* the region form draws n lines per direction */
    assert_eval_eq("Count[ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 3}, {r, 0, 1}, Mesh -> {2, 4}], _Line, Infinity]",
                   "6", 0);
    assert_eval_eq("Cases[PolarPlot[1, {t, 0, 3}, Mesh -> 4], Point[p_] :> Length[p], Infinity]", "{4}", 0);
}

/* ---- audit: MaxRecursion -> Automatic is the default everywhere ---- */
void test_audit_maxrecursion_automatic(void) {
    assert_eval_eq("Head /@ {Plot[Sin[x], {x, 0, 3}, MaxRecursion -> Automatic], "
                   "ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 3}, MaxRecursion -> Automatic], "
                   "PolarPlot[1, {t, 0, 3}, MaxRecursion -> Automatic], "
                   "ParametricPlot3D[{Cos[t], Sin[t], t}, {t, 0, 3}, MaxRecursion -> Automatic], "
                   "Plot3D[x y, {x, 0, 1}, {y, 0, 1}, MaxRecursion -> Automatic]}",
                   "{Graphics, Graphics, Graphics, Graphics3D, Graphics3D}", 0);
    assert_eval_eq("Plot[Sin[x], {x, 0, 3}, MaxRecursion -> Automatic][[1]] === Plot[Sin[x], {x, 0, 3}][[1]]",
                   "True", 0);
    assert_eval_eq("Head[Plot[Sin[x], {x, 0, 3}, MaxRecursion -> -1]]", "Plot", 0);
}

/* ---- audit: a bad PlotPoints says why (head::ppts) ---- */
void test_audit_plotpoints_message(void) {
    assert_eval_eq("{Check[Plot[x, {x, 0, 1}, PlotPoints -> -1], msg], "
                   "Check[Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> {2, 1}], msg], "
                   "Check[ContourPlot[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> x], msg]}",
                   "{msg, msg, msg}", 0);
    assert_eval_eq("Quiet[Head[Plot[x, {x, 0, 1}, PlotPoints -> -1]]]", "Plot", 0);
}

/* ---- audit: Options[head] lists what the plot honours ---- */
void test_audit_options_tables(void) {
    assert_eval_eq("Options[Plot, {PlotStyle, Filling, MeshStyle}]",
                   "{PlotStyle -> Automatic, Filling -> None, MeshStyle -> Automatic}", 0);
    assert_eval_eq("Options[ParametricPlot, {Mesh, PlotPoints, AspectRatio}]",
                   "{Mesh -> None, PlotPoints -> Automatic, AspectRatio -> Automatic}", 0);
    assert_eval_eq("Options[ContourPlot, {Contours, PlotPoints, Frame}]",
                   "{Contours -> 10, PlotPoints -> 75, Frame -> True}", 0);
    assert_eval_eq("Options[DensityPlot, {PlotPoints, AspectRatio}]", "{PlotPoints -> 50, AspectRatio -> 1}", 0);
    assert_eval_eq("Options[Plot3D, MeshStyle]", "{MeshStyle -> Automatic}", 0);
}

/* ---- audit: Show of 2D with 3D says why (Show::gcomb) ---- */
void test_audit_show_gcomb(void) {
    assert_eval_eq("Check[Show[Graphics[Point[{0, 0}]], Graphics3D[Point[{0, 0, 0}]]], msg]", "msg", 0);
    assert_eval_eq("Quiet[Head[Show[Graphics[Point[{0, 0}]], Graphics3D[Point[{0, 0, 0}]]]]]", "Show", 0);
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_issue209_exact_coordinates_in_mesh3d);
    TEST(test_issue196_plotstyle_on_3d_primitives);
    TEST(test_issue197_show_keeps_3d_plotrange);
    TEST(test_issue198_parametricplot3d_mesh_forms);
    TEST(test_issue199_plot3d_mesh_count);
    TEST(test_issue200_filling_style_per_curve);
    TEST(test_discreteplot);
    TEST(test_regionplot);
    TEST(test_issue203_plotrange_of_graphics);
    TEST(test_issue206_short_plotpoints_list);
    TEST(test_issue207_show_of_layouts);
    TEST(test_issue208_number_plotrange_resolved);
    TEST(test_audit_param_region_colorfunction);
    TEST(test_audit_iterator_global_value);
    TEST(test_audit_backends_read_plotrange);
    TEST(test_audit_curve_mesh_forms);
    TEST(test_audit_maxrecursion_automatic);
    TEST(test_audit_plotpoints_message);
    TEST(test_audit_options_tables);
    TEST(test_audit_show_gcomb);

    printf("All graphics option tests passed.\n");
    return 0;
}
