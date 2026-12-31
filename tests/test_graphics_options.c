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
                   "_RGBColor, Infinity]", "{RGBColor[1, 0, 0], RGBColor[0, 0, 1]}", 0);
    /* a hand-written Graphics3D with a PlotStyle option: Show bakes it into its scope */
    assert_eval_eq("Show[Graphics3D[Point[{0, 0, 0}], PlotStyle -> Red], Graphics3D[Point[{1, 1, 1}]]][[1]]",
                   "{{RGBColor[1, 0, 0], Point[{0, 0, 0}]}, {Point[{1, 1, 1}]}}", 0);
}

/* ---- #223: a flat PlotStyle list styles one 3D curve or surface together ---- */
void test_issue223_plotstyle_list_3d(void) {
    assert_eval_eq("ParametricPlot3D[{t, t^2, t^3}, {t, 0, 1}, "
                   "PlotStyle -> {AbsoluteThickness[3], Green}][[1, 1]]",
                   "Directive[AbsoluteThickness[3], RGBColor[0, 1, 0]]", 0);
    assert_eval_eq("ParametricPlot3D[{{t, t^2, t^3}}, {t, 0, 1}, "
                   "PlotStyle -> {Green, AbsoluteThickness[3]}][[1, 1]]",
                   "Directive[RGBColor[0, 1, 0], AbsoluteThickness[3]]", 0);
    assert_eval_eq("ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, PlotPoints -> 3, "
                   "PlotStyle -> {Opacity[0.5], Green}][[1, 1]]",
                   "Directive[Opacity[0.5], RGBColor[0, 1, 0]]", 0);
    /* Check the rendered style too: a bare List would end its scope before the polygons. */
    char* json = json3d_of("Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, "
                           "PlotStyle -> {Opacity[0.5], Green}]");
    expect(strstr(json, "rgba(0,255,0,") && strstr(json, "\"opacity\":0.5"), "green, half-opaque surface");
    free(json);
    /* Multiple bodies still cycle through the list. A nested list is one entry. */
    assert_eval_eq("Cases[ParametricPlot3D[{{t, 0, 0}, {0, t, 0}, {0, 0, t}}, {t, 0, 1}, "
                   "PlotStyle -> {AbsoluteThickness[3], Green}][[1]], _AbsoluteThickness | RGBColor[0, 1, 0], Infinity]",
                   "{AbsoluteThickness[3], RGBColor[0, 1, 0], AbsoluteThickness[3]}", 0);
    /* A thickness alone keeps the default colour, or the respective palette entries. */
    assert_eval_eq("ParametricPlot3D[{t, 0, 0}, {t, 0, 1}, PlotStyle -> {Thickness[0.02]}][[1, 1]]",
                   "Directive[RGBColor[0.4, 0.7, 1.0], Thickness[0.02]]", 0);
    /* The same without braces. */
    assert_eval_eq("ParametricPlot3D[{t, 0, 0}, {t, 0, 1}, PlotStyle -> Thickness[0.02]][[1, 1]]",
                   "Directive[RGBColor[0.4, 0.7, 1.0], Thickness[0.02]]", 0);
    assert_eval_eq("Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, PlotStyle -> Directive[Opacity[0.5]]][[1, 1, 1]]",
                   "Directive[RGBColor[0.4, 0.7, 1.0], Opacity[0.5]]", 0);
    assert_eval_eq("Cases[Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, "
                   "PlotStyle -> Opacity[0.5]][[1]], _RGBColor, Infinity] === "
                   "Cases[Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3][[1]], _RGBColor, Infinity]",
                   "True", 0);
    assert_eval_eq("Cases[Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, "
                   "PlotStyle -> {Opacity[0.5], Thick}][[1]], _RGBColor, Infinity] === "
                   "Cases[Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3][[1]], _RGBColor, Infinity]",
                   "True", 0);
    assert_eval_eq("Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, "
                   "PlotStyle -> {{Green, Opacity[0.5]}, {Red}}][[1, 1, 1]]",
                   "Directive[RGBColor[0, 1, 0], Opacity[0.5]]", 0);
    assert_eval_leak_free("ParametricPlot3D[{t, t^2, t^3}, {t, 0, 1}, "
                          "PlotStyle -> {AbsoluteThickness[3], Green}]");
    assert_eval_leak_free("Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, "
                          "PlotStyle -> {Opacity[0.5], Green}]");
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

void test_parametric_surface_outline(void) {
    /* A different pen for each patch. Faces and edges have sibling scopes. */
    assert_eval_eq("pen = {Red, Thickness[0.01]}; "
                   "a = ParametricPlot3D[{u,v,0}, {u,0,1}, {v,0,1}, PlotPoints -> {3,4},"
                   " PlotStyle -> {Green,Opacity[0.3]}, Mesh -> False, BoundaryStyle -> pen];"
                   "{Count[a, _Polygon, Infinity], Count[a, _Line, Infinity], Options[a,BoundaryStyle]}",
                   "{6, 10, {}}", 0);
    assert_eval_eq("a[[1,2,1]]", "Directive[RGBColor[1, 0, 0], Thickness[0.01]]", 0);
    assert_eval_eq("Count[a[[1,2]], _Opacity, Infinity]", "0", 0);
    assert_eval_eq("b = ParametricPlot3D[{u,1,v}, {u,0,1}, {v,0,1}, PlotPoints -> 2,"
                   " Mesh -> None, BoundaryStyle -> Blue];"
                   "g = Show[a,b]; {Count[g, _Line, Infinity], g[[1,2,2,1]]}",
                   "{14, RGBColor[0, 0, 1]}", 0);
    assert_eval_eq("Cases[b,Line[p_] :> p,Infinity] // Flatten // Union", "{0.0, 1.0}", 0);
    /* Omit edges with no incident face. Do not bridge a missing column. */
    assert_eval_eq("Count[ParametricPlot3D[{u,v,0}, {u,0,4}, {v,0,1}, PlotPoints -> {5,2},"
                   " RegionFunction -> Function[{x,y,z},x != 2], Mesh -> None,"
                   " BoundaryStyle -> Red], _Line, Infinity]", "6", 0);
    assert_eval_eq("Table[Count[ParametricPlot3D[{u,v,u+v}, {u,0,1}, {v,0,1}, PlotPoints -> 3,"
                   " Mesh -> None, BoundaryStyle -> s], _Line, Infinity], {s,{Automatic,None,{}}}]",
                   "{0, 0, 0}", 0);
    assert_eval_eq("n = 0; g = ParametricPlot3D[{{u,v,0},{u,v,1}}, {u,0,1}, {v,0,1},"
                   " PlotPoints -> 3, Mesh -> None, BoundaryStyle -> (n++; Red)];"
                   "{n, Count[g, _Line, Infinity]}", "{1, 16}", 0);
    assert_eval_leak_free("ParametricPlot3D[{u,v,u v},{u,0,1},{v,0,1},PlotPoints->3,"
                          " BoundaryStyle->{Red,Thick}]");
    /* The outline is in parameter space. Both sides of a periodic seam
     * are present, as are the two open circular ends. */
    assert_eval_eq("Count[ParametricPlot3D[{Cos[u],Sin[u],v},{u,0,2 Pi},{v,0,1},"
                   " PlotPoints->{5,3}, Mesh->None, BoundaryStyle->Red], _Line, Infinity]", "12", 0);
    assert_eval_eq("Count[ParametricPlot3D[{u,v,u+v},{u,0,1},{v,0,1},"
                   " PlotPoints->3, Mesh->1, BoundaryStyle->Red], _Line, Infinity] > 8", "True", 0);
    assert_eval_eq("Clear[a,b,g,n,pen]", "Null", 0);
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
void test_revolutionplot3d(void) {
    assert_eval_eq("Count[RevolutionPlot3D[x^2, {x, 0, 1}, PlotPoints -> {4, 5}, Mesh -> None], "
                   "_Polygon, Infinity]", "12", 0);
    assert_eval_eq("g = RevolutionPlot3D[t^2, {t, 1, 2}, {p, 0, Pi}, Mesh -> None, PlotPoints -> 3]; "
                   "Cases[g, _Polygon, Infinity] === Cases[ParametricPlot3D[{t Cos[p], t Sin[p], t^2}, "
                   "{t, 1, 2}, {p, 0, Pi}, Mesh -> None, PlotPoints -> 3], _Polygon, Infinity]", "True", 0);
    assert_eval_eq("g = RevolutionPlot3D[t^2, {t, 1, 2}, {p, 0, Pi}, RevolutionAxis -> \"X\", "
                   "PlotPoints -> 3, Mesh -> None]; Cases[g, _Polygon, Infinity] === "
                   "Cases[ParametricPlot3D[{t, -t^2 Sin[p], t^2 Cos[p]}, {t, 1, 2}, {p, 0, Pi}, "
                   "Mesh -> None, PlotPoints -> 3], _Polygon, Infinity]", "True", 0);
    /* {f} is the height f; {{f1}, {f2}} lists several heights. */
    assert_eval_eq("Cases[RevolutionPlot3D[{{t}, {t^2}}, {t, 1, 2}, PlotPoints -> 3, Mesh -> None], _Polygon, Infinity] === "
                   "Cases[RevolutionPlot3D[{{t, t}, {t, t^2}}, {t, 1, 2}, PlotPoints -> 3, Mesh -> None], _Polygon, Infinity]",
                   "True", 0);
    assert_eval_eq("Cases[RevolutionPlot3D[{t^2}, {t, 1, 2}, PlotPoints -> 3, Mesh -> None], _Polygon, Infinity] === "
                   "Cases[RevolutionPlot3D[t^2, {t, 1, 2}, PlotPoints -> 3, Mesh -> None], _Polygon, Infinity]",
                   "True", 0);
    assert_eval_eq("Count[RevolutionPlot3D[{2 + Cos[t], Sin[t]}, {t, 0, 2 Pi}, "
                   "RevolutionAxis -> {1, 1, 1}, PlotPoints -> 4], _Polygon, Infinity]", "9", 0);
    assert_eval_eq("Count[RevolutionPlot3D[{{t, t^2}, {t, 1 - t}}, {t, 0, 1}, "
                   "PlotPoints -> 4, PlotStyle -> {Red, Blue}], _Polygon, Infinity]", "18", 0);
    assert_eval_eq("t = 3; p = 9; {Count[RevolutionPlot3D[t + p, {t, 0, 1}, {p, 0, Pi}, "
                   "{PlotPoints -> 4, Mesh -> None}], _Polygon, Infinity], t, p}", "{9, 3, 9}", 0);
    assert_eval_eq("Clear[t, p, g]; Options[RevolutionPlot3D, RevolutionAxis]",
                   "{RevolutionAxis -> {0, 0, 1}}", 0);
    assert_eval_eq("Options[RevolutionPlot3D, Mesh] === Options[ParametricPlot3D, Mesh]", "True", 0);
    assert_eval_eq("Quiet[Check[RevolutionPlot3D[t, {t, 0, 1}, PlotPoints -> 1], msg]]", "msg", 0);
    assert_eval_leak_free("RevolutionPlot3D[t^2, {t, 0, 1}, PlotPoints -> 4, Mesh -> None]");
}


void test_sphericalplot3d(void) {
    assert_eval_eq("g = SphericalPlot3D[1 + Cos[t], {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> {4, 5}, Mesh -> None]; "
                   "{Head[g], Count[g, _Polygon, Infinity]}", "{Graphics3D, 12}", 0);
    assert_eval_eq("Cases[g, _Polygon, Infinity] === Cases[ParametricPlot3D["
                   "(1 + Cos[t]) {Sin[t] Cos[p], Sin[t] Sin[p], Cos[t]}, {t, 0, Pi}, {p, 0, 2 Pi}, "
                   "PlotPoints -> {4, 5}, Mesh -> None], _Polygon, Infinity]", "True", 0);
    assert_eval_eq("Count[SphericalPlot3D[{1, 2}, {t, 0, Pi}, {p, 0, 3 Pi/2}, PlotPoints -> 4, "
                   "Mesh -> None, PlotStyle -> {Red, Blue}], _Polygon, Infinity]", "18", 0);
    assert_eval_eq("radii = {1, 2}; t = 4; p = 7; {Count[SphericalPlot3D[radii, {t, 0, Pi}, "
                   "{p, 0, Pi}, {PlotPoints -> 3, Mesh -> None}], _Polygon, Infinity], t, p}",
                   "{8, 4, 7}", 0);
    assert_eval_eq("Clear[g, t, p, radii]; Options[SphericalPlot3D] === Options[ParametricPlot3D]", "True", 0);
    assert_eval_eq("Options[SphericalPlot3D[-2, {t, 0, Pi}, {p, 0, Pi}, Lighting -> None, "
                   "PlotPoints -> 4], Lighting]", "{Lighting -> None}", 0);
    assert_eval_leak_free("SphericalPlot3D[1 + Cos[t], {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> 4]");
}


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
void test_contourplot3d(void) {
    assert_eval_eq("g = ContourPlot3D[z == 0, {x, -4, 4}, {y, -2, 2}, {z, -1, 1}, "
                   "PlotPoints -> 5, Mesh -> {1, 1, 0}, BoundaryStyle -> None]; "
                   "{Options[g, PlotRange], Count[g, _Line, Infinity]}",
                   "{{PlotRange -> {{-4.0, 4.0}, {-2.0, 2.0}, {-1.0, 1.0}}}, 2}", 0);
    assert_eval_eq("Options[ContourPlot3D[z == 0, {x, -4, 4}, {y, -2, 2}, {z, -1, 1}, "
                   "PlotRange -> {{-1, 1}, {-2, 2}, {-3, 3}}, PlotPoints -> 3], PlotRange]",
                   "{PlotRange -> {{-1.0, 1.0}, {-2.0, 2.0}, {-3.0, 3.0}}}", 0);
    assert_eval_eq("g = ContourPlot3D[x^2 + y^2 + z^2 == 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 6, Mesh -> None]; {Head[g], Count[g, _Polygon, Infinity] > 0, "
                   "Count[g, _Line, Infinity]}", "{Graphics3D, True, 0}", 0);
    assert_eval_eq("Head[Show[g, Graphics3D[Point[{0, 0, 0}]]]]", "Graphics3D", 0);
    assert_eval_eq("g = ContourPlot3D[z == 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> {4, 5, 3}, Mesh -> None]; Count[g, _Polygon, Infinity]", "24", 0);
    assert_eval_eq("Count[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, Contours -> {-0.5, 0.5}, "
                   "Mesh -> None, PlotPoints -> {3, 3, 5}], _Polygon, Infinity]", "16", 0);
    assert_eval_eq("Count[ContourPlot3D[z == 4, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 3], "
                   "_Polygon, Infinity]", "0", 0);
    assert_eval_eq("Count[ContourPlot3D[z == 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 3, Mesh -> None, Contours -> {5}], _Polygon, Infinity]", "8", 0);
    assert_eval_eq("x = 4; y = 5; z = 6; g = ContourPlot3D[{{x == 0}, {y == 0}}, {x, -1, 1}, "
                   "{y, -1, 1}, {z, -1, 1}, {PlotPoints -> 3, Mesh -> {1, 1, 1}, "
                   "ContourStyle -> {Red, Blue}}]; {Count[g, _Polygon, Infinity], "
                   "Count[g, _Line, Infinity] > 0, x, y, z}", "{16, True, 4, 5, 6}", 0);
    assert_eval_eq("Clear[g, x, y, z]; Quiet[Check[ContourPlot3D[z == 1, {x, 0, 1}, "
                   "{y, 0, 1}, {z, 0, 2}, PlotPoints -> 1], bad]]", "bad", 0);
    assert_eval_eq("Options[ContourPlot3D, Lighting] === Options[Plot3D, Lighting]", "True", 0);
    assert_eval_eq("g = ContourPlot3D[z == 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 3, Mesh -> None, BoundaryStyle -> Red]; "
                   "{Count[g, _Line, Infinity], Count[g, RGBColor[1, 0, 0], Infinity]}", "{8, 1}", 0);
    assert_eval_eq("Clear[g]; Count[ContourPlot3D[z == 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 3, Mesh -> None, BoundaryStyle -> None], _Line, Infinity]", "0", 0);
    assert_eval_leak_free("ContourPlot3D[z == x, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
                          "PlotPoints -> 3, ContourStyle -> Red, Mesh -> None]");
}

void test_regionplot3d(void) {
    /* A sheet of zero samples without an interior is not a solid. */
    assert_eval_eq("Count[RegionPlot3D[x^2 < 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 3], _Polygon, Infinity]", "0", 0);
    assert_eval_eq("Count[RegionPlot3D[x <= x, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 2], _Polygon, Infinity]", "12", 0);
    assert_eval_eq("g = RegionPlot3D[x^2 + y^2 + z^2 < 0.64, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 5, Mesh -> None, MaxRecursion -> 0]; "
                   "Cases[g, _Polygon, Infinity] === Cases[ContourPlot3D[x^2 + y^2 + z^2 == 0.64, "
                   "{x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 5, Mesh -> None, "
                   "MaxRecursion -> 0], _Polygon, Infinity]", "True", 0);
    assert_eval_eq("g = RegionPlot3D[-0.7 < x <= 0.3 && y >= -0.4, {x, -1, 1}, {y, -1, 1}, "
                   "{z, -1, 1}, PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None]; "
                   "v = Cases[g, Polygon[p_] :> p, Infinity]; "
                   "Abs[Max[Flatten[v, 1][[All, 1]]] - 0.3] < 10^-9", "True", 0);
    assert_eval_eq("Clear[v]; Count[RegionPlot3D[!(x < -0.7 || x > 0.3), "
                   "{x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 5], "
                   "_Polygon, Infinity] > 0", "True", 0);
    assert_eval_eq("g = RegionPlot3D[True, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 2, Mesh -> None, BoundaryStyle -> None]; "
                   "{Head[g], Count[g, _Polygon, Infinity], Count[g, _Line, Infinity]}",
                   "{Graphics3D, 12, 0}", 0);
    assert_eval_eq("Count[RegionPlot3D[False, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
                   "PlotPoints -> 3], _Polygon, Infinity]", "0", 0);
    assert_eval_eq("Count[RegionPlot3D[{{True}, {True}}, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
                   "PlotPoints -> 2, PlotStyle -> {Red, Green}], _Polygon, Infinity]", "24", 0);
    assert_eval_eq("x = 7; g = RegionPlot3D[x^2 + y^2 + z^2 < 1 && z > 0, {x, -1, 1}, {y, -1, 1}, "
                   "{z, -1, 1}, {PlotPoints -> 5, Mesh -> None}]; "
                   "{Head[g], Count[g, _Polygon, Infinity] > 0, x}", "{Graphics3D, True, 7}", 0);
    assert_eval_eq("Clear[x, g]; Options[RegionPlot3D, Mesh]", "{Mesh -> Automatic}", 0);
    assert_eval_eq("Count[RegionPlot3D[x < 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "Mesh -> {1, 1, 1}, PlotPoints -> 4], _Line, Infinity] > 0", "True", 0);
    assert_eval_eq("Count[RegionPlot3D[True, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
                   "PlotPoints -> 2, Mesh -> None], _Line, Infinity]", "12", 0);
    assert_eval_leak_free("RegionPlot3D[x < y, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
                          "PlotStyle -> Green, PlotPoints -> 3, Mesh -> 1]");
}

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

void test_issue219_show_option_lists(void) {
    assert_eval_eq("g = Graphics[Point[{0, 0}], Axes -> False]; "
                   "opts = {PlotRange -> All, Axes -> True}; "
                   "Show[g, opts] === Show[g, PlotRange -> All, Axes -> True]", "True", 0);
    assert_eval_eq("Show[g, {PlotRange -> All}, Axes -> True] === Show[g, opts]", "True", 0);
    assert_eval_eq("Show[{g, {g}}, {{Axes -> True}, {PlotRange -> All}}] === "
                   "Show[g, g, Axes -> True, PlotRange -> All]", "True", 0);
    assert_eval_eq("Options[Show[Graphics3D[Point[{1, 1, 1}]], {Boxed -> False}], Boxed]",
                   "{Boxed -> False}", 0);
    assert_eval_eq("Head[Quiet[Show[g, {Axes -> True, g}]]]", "Show", 0);
    assert_eval_leak_free("Show[g, opts]");
    assert_eval_eq("Clear[g, opts]", "Null", 0);
}

void test_issue229_exact_plot_samples(void) {
    /* The call to a user function takes the interpreter path. Its
     * result can be exact even with a machine-real argument. */
    assert_eval_eq("f[u_] := Pi; Count[Plot[f[x], {x, 0, 1}], _Line, Infinity]", "1", 0);
    assert_eval_eq("Count[Plot3D[f[x], {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4], "
                   "_Polygon, Infinity] > 0", "True", 0);
    assert_eval_eq("f[u_] := Sqrt[2]; Count[Plot[f[x], {x, 0, 1}], _Line, Infinity]", "1", 0);
    assert_eval_eq("Count[ParametricPlot[{x, f[x]}, {x, 0, 1}], _Line, Infinity]", "1", 0);
    assert_eval_eq("Count[ParametricPlot3D[{x, x, f[x]}, {x, 0, 1}], _Line, Infinity]", "1", 0);
    assert_eval_eq("Count[VectorPlot[{f[x], 1}, {x, 0, 1}, {y, 0, 1}, VectorPoints -> 3], "
                   "_Arrow, Infinity] > 0", "True", 0);
    assert_eval_leak_free("Plot[f[x], {x, 0, 1}, PlotPoints -> 4, MaxRecursion -> 0]");
    assert_eval_eq("f[u_] := I; Count[Plot[f[x], {x, 0, 1}], _Line, Infinity]", "0", 0);
    assert_eval_eq("Clear[f]; Count[Plot[f[x], {x, 0, 1}], _Line, Infinity]", "0", 0);
}

void test_issue224_range_padding(void) {
    assert_eval_eq("Options[Plot[Sin[x]^2, {x, 0, 6}, PlotRange -> {0, 1}], PlotRangePadding]",
                   "{PlotRangePadding -> {{Scaled[0.02], Scaled[0.02]}, {0, 0}}}", 0);
    assert_eval_eq("Options[Plot[x, {x, 0, 6}, PlotRange -> {{0, 6}, {0, 1}}], PlotRangePadding]",
                   "{PlotRangePadding -> {{0, 0}, {0, 0}}}", 0);
    assert_eval_eq("Options[Plot[x, {x, 0, 1}, PlotRange -> {{Automatic, 1}, {0, Automatic}}], "
                   "PlotRangePadding]", "{PlotRangePadding -> {{Scaled[0.02], 0}, {0, Scaled[0.05]}}}", 0);
    assert_eval_eq("Options[Plot[x, {x, 0, 1}, PlotRange -> 2, PlotRangePadding -> None], "
                   "PlotRangePadding]", "{PlotRangePadding -> None}", 0);
    assert_eval_eq("Options[ListPlot[{1, 2, 3}, PlotRange -> 2], PlotRangePadding]",
                   "{PlotRangePadding -> {{Scaled[0.02], Scaled[0.02]}, {None, None}}}", 0);
    assert_eval_eq("Options[ParametricPlot[{t, t^2}, {t, 0, 1}, PlotRange -> {0, 1}], PlotRangePadding]",
                   "{PlotRangePadding -> {{Scaled[0.05], Scaled[0.05]}, {0, 0}}}", 0);
    assert_eval_eq("Options[PolarPlot[t, {t, 0, 1}, PlotRange -> {0, 1}], PlotRangePadding]",
                   "{PlotRangePadding -> {{Scaled[0.02], Scaled[0.02]}, {0, 0}}}", 0);
    assert_eval_eq("Options[Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotRange -> 1, PlotPoints -> 4], "
                   "PlotRangePadding]", "{PlotRangePadding -> {Scaled[0.02], Scaled[0.02], Automatic}}", 0);
    assert_eval_eq("Options[ParametricPlot3D[{t, t, t}, {t, 0, 1}, PlotRange -> 1], PlotRangePadding]",
                   "{PlotRangePadding -> {{0, 0}, {0, 0}, {0, 0}}}", 0);
    assert_eval_leak_free("Plot[x, {x, 0, 1}, PlotRange -> {0, 1}]");
}

void test_issue220_tables_of_curves(void) {
    assert_eval_eq("Count[ParametricPlot[Table[{{t, a}, {t, a + 1/2}}, {a, 0, 2}], "
                   "{t, 0, 1}], _Line, Infinity]", "6", 0);
    assert_eval_eq("Count[ParametricPlot[Table[{t, a, t, a}, {a, 0, 2}], "
                   "{t, 0, 1}], _Line, Infinity]", "6", 0);
    assert_eval_eq("Count[ParametricPlot[{{t, 1, t, 2}, {t, 3, t, 4}}, "
                   "{t, 0, 1}], _Line, Infinity]", "4", 0);
    assert_eval_eq("Count[ParametricPlot[Table[{t, a, t, a + 1}, {a, 1}], "
                   "{t, 0, 1}], _Line, Infinity]", "2", 0);
    assert_eval_eq("Count[ParametricPlot[{t, 1, t, 2}, {t, 0, 1}], _Line, Infinity]", "0", 0);
    assert_eval_eq("Count[ParametricPlot3D[Table[{{u, a, 0}, {u, a, 1}}, {a, 0, 2}], "
                   "{u, 0, 1}], _Line, Infinity]", "6", 0);
    assert_eval_eq("Count[ParametricPlot3D[Table[{u, a, 0, u, a, 1}, {a, 0, 2}], "
                   "{u, 0, 1}], _Line, Infinity]", "6", 0);
    assert_eval_leak_free("ParametricPlot[Table[{{t, a}, {t, a + 1}}, {a, 0, 1}], {t, 0, 1}]");
}

void test_automatic_pole_exclusions(void) {
    assert_eval_eq("Count[Plot[Tan[x], {x, 0, 6}], _Line, Infinity]", "3", 0);
    assert_eval_eq("Count[Plot[1/(x + 6), {x, -10, 0}], _Line, Infinity]", "2", 0);
    assert_eval_eq("Count[Plot[1/(x + 6), {x, -10, 0}, Exclusions -> {-6}], _Line, Infinity]", "2", 0);
    assert_eval_eq("Count[Plot[Tan[x], {x, 0, 6}, Exclusions -> None], _Line, Infinity]", "1", 0);
    assert_eval_eq("Count[Plot[1/(1 + x^2), {x, -1, 1}], _Line, Infinity]", "1", 0);
    assert_eval_leak_free("Plot[Tan[x], {x, 0, 6}]");
}

void test_roundoff_in_plot_samples(void) {
    assert_eval_eq("Count[Plot[x + 1.*^-17 I, {x, 0, 1}], _Line, Infinity]", "1", 0);
    assert_eval_eq("Count[Plot[x + 1.*^-12 I, {x, 0, 1}], _Line, Infinity]", "0", 0);
    assert_eval_eq("Count[Plot[1.*^-17 I, {x, 0, 1}], _Line, Infinity]", "0", 0);
    assert_eval_eq("Count[Plot[x + 1.*^-12 I, {x, 100000, 200000}], _Line, Infinity]", "1", 0);
    assert_eval_eq("f[u_] := u + 1.*^-17 I; Count[Plot[f[x], {x, 0, 1}], _Line, Infinity]", "1", 0);
    assert_eval_eq("Count[Plot3D[f[x], {x, 1, 2}, {y, 0, 1}, PlotPoints -> 4], "
                   "_Polygon, Infinity] > 0", "True", 0);
    assert_eval_leak_free("Plot[f[x], {x, 1, 2}, PlotPoints -> 4, MaxRecursion -> 0]");
    assert_eval_eq("Clear[f]", "Null", 0);
}

void test_histogram_heights(void) {
    /* The two outside values do not contribute to the denominator. */
    assert_eval_eq("d = {-1, 0, 1, 2, 3, 4}; "
                   "Cases[Histogram[d, {0, 4, 2}, \"Probability\"], Rectangle[_, {_, h_}] :> h, Infinity]",
                   "{0.5, 0.5}", 0);
    assert_eval_eq("Cases[Histogram[d, {0, 4, 2}, \"PDF\", ChartStyle -> Red], "
                   "Rectangle[_, {_, h_}] :> h, Infinity]", "{0.25, 0.25}", 0);
    assert_eval_eq("Histogram[d, {1}, \"Count\"] === Histogram[d, {1}]", "True", 0);
    assert_eval_eq("Head[Histogram[d, Automatic, \"PDF\"]]", "Graphics", 0);
    assert_eval_eq("Head[Histogram[d, {1}, \"unknown\"]]", "Histogram", 0);
    assert_eval_eq("Count[Histogram[d, {8, 10, 1}, \"Probability\"], _Rectangle, Infinity]", "0", 0);
    assert_eval_leak_free("Histogram[d, {1}, \"Probability\"]");
    assert_eval_eq("Clear[d]", "Null", 0);
}

void test_contour_height_range(void) {
    assert_eval_eq("g = ContourPlot[x, {x, -10, 90}, {y, -1, 1}, PlotPoints -> 10, "
                   "PlotRange -> {0, 50}, ContourLabels -> True]; Options[g, PlotRange]",
                   "{PlotRange -> {{-10.0, 90.0}, {-1.0, 1.0}}}", 0);
    assert_eval_eq("DeleteDuplicates[Cases[g, Text[h_, _] :> h, Infinity]]",
                   "{\"5\", \"10\", \"15\", \"20\", \"25\", \"30\", \"35\", \"40\", \"45\"}", 0);
    assert_eval_eq("g = ContourPlot[x, {x, 0, 8}, {y, 0, 1}, ContourLabels -> True, PlotPoints -> 9]; "
                   "DeleteDuplicates[Cases[g, Text[h_, _] :> h, Infinity]]",
                   "{\"1\", \"2\", \"3\", \"4\", \"5\", \"6\", \"7\"}", 0);
    assert_eval_eq("g = ContourPlot[x, {x, 0, 8}, {y, 0, 1}, Contours -> 4, "
                   "ContourLabels -> True, PlotPoints -> 9]; DeleteDuplicates[Cases[g, Text[h_, _] :> h, Infinity]]",
                   "{\"1.6\", \"3.2\", \"4.8\", \"6.4\"}", 0);
    assert_eval_eq("Clear[g]", "Null", 0);
    assert_eval_leak_free("ContourPlot[x, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5, PlotRange -> {0, 1}]");
}

/* ---- Review of #240: cases its own tests did not reach ---- */
void test_review240_show_option_lists(void) {
    assert_eval_eq("g = Plot[x, {x, 0, 1}]; Show[g, {}] === Show[g]", "True", 0);
    assert_eval_eq("Show[g, {PlotRange :> All}] === Show[g, PlotRange :> All]", "True", 0);
    assert_eval_eq("Show[g, {{Axes -> False}, Frame -> True}] === Show[g, Axes -> False, Frame -> True]",
                   "True", 0);
    assert_eval_eq("Clear[g]", "Null", 0);
}

void test_review240_exact_samples_other_heads(void) {
    assert_eval_eq("f[_] := Pi; Count[ContourPlot[f[x] + x, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], "
                   "_Line, Infinity] > 0", "True", 0);
    assert_eval_eq("Count[DensityPlot[f[x], {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], _Rectangle, Infinity] > 0",
                   "True", 0);
    assert_eval_eq("Clear[f]", "Null", 0);
}

void test_review240_padding_only_for_numeric_range(void) {
    assert_eval_eq("Cases[Plot[x, {x, 0, 1}, PlotRange -> All], (PlotRangePadding -> v_) :> v, Infinity]",
                   "{}", 0);
}

void test_review240_one_curve_per_table_row(void) {
    /* Each row wraps one tuple, so the count of curves equals the rows. */
    assert_eval_eq("Count[ParametricPlot[Table[{{t, a}}, {a, 0, 2}], {t, 0, 1}], _Line, Infinity]", "3", 0);
    assert_eval_eq("Count[ParametricPlot3D[Table[{{Cos[t], Sin[t], a}}, {a, 0, 2}], {t, 0, 1}], "
                   "_Line, Infinity]", "3", 0);
    assert_eval_eq("Count[ParametricPlot[{{t, t^2}}, {t, 0, 1}], _Line, Infinity]", "1", 0);
    assert_eval_leak_free("ParametricPlot[Table[{{t, a}}, {a, 0, 2}], {t, 0, 1}]");
}

void test_review240_pole_exclusions(void) {
    assert_eval_eq("Count[Plot[Cot[x], {x, 0.1, 6}], _Line, Infinity]", "2", 0);
    assert_eval_eq("Count[Plot[Sec[x], {x, 0, 6}], _Line, Infinity]", "3", 0);
    assert_eval_eq("Count[Plot[Csc[x], {x, 0.1, 6}], _Line, Infinity]", "2", 0);
    /* Poles have their own budget: seventeen reciprocals with no pole in
     * range must not crowd out Floor's two jumps. */
    assert_eval_eq("Count[Plot[Evaluate[Sum[1/(x + k), {k, 101, 117}]] + Floor[x], {x, 0, 3}], "
                   "_Line, Infinity]", "3", 0);
    /* Thousands of poles share the point budget instead of each piece
     * taking the full grid (694 050 points before; 2 256 with no split). */
    assert_eval_eq("p = Plot[Tan[1000 x], {x, 0, 10}]; "
                   "Length[Flatten[Cases[p, Line[q_] :> q, Infinity], 1]] < 200000", "True", 0);
    assert_eval_eq("Count[Plot[Tan[100 x], {x, 0, 10}], _Line, Infinity] > 300", "True", 0);
    assert_eval_eq("Clear[p]", "Null", 0);
}

void test_review240_contour_band_scalar_only(void) {
    /* An equation's level is the zero of lhs - rhs: a height band must not
     * hide it, and a list of bodies keeps PlotRange as a Graphics range. */
    assert_eval_eq("Count[ContourPlot[x^2 + y^2 == 4, {x, -3, 3}, {y, -3, 3}, PlotRange -> {1, 2}, "
                   "PlotPoints -> 20], _Line, Infinity] > 0", "True", 0);
    assert_eval_eq("Options[ContourPlot[{x == y, x == -y}, {x, -3, 3}, {y, -3, 3}, PlotRange -> {-1, 1}, "
                   "PlotPoints -> 10], PlotRange]", "{PlotRange -> {-1, 1}}", 0);
    assert_eval_eq("Count[ContourPlot[1, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], _Line, Infinity]", "0", 0);
    assert_eval_eq("Head[ContourPlot[Sqrt[-1 - x^2], {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5]]", "Graphics", 0);
}

void test_review240_histogram_pdf_area(void) {
    assert_eval_eq("Total[Cases[Histogram[{0.1, 0.2, 0.6, 1.1, 1.3, 1.9}, {0, 2, 0.5}, \"PDF\"], "
                   "Rectangle[{a_, _}, {b_, c_}] :> (b - a) c, Infinity]]", "1.0", 0);
}

/* ContourPlot and RegionPlot without iterators: the call rewritten with the
 * estimated ranges equals the explicit-iterator call over them. */
void test_contour_region_without_iterator(void) {
    assert_eval_eq("ContourPlot[x^2 + y^2 == 1] === ContourPlot[x^2 + y^2 == 1, {x, -1.2, 1.2}, {y, -1.2, 1.2}]",
                   "True", 0);
    assert_eval_eq("ContourPlot[Sin[x] Sin[y], x, y, Contours -> 5] === "
                   "ContourPlot[Sin[x] Sin[y], {x, -2 Pi, 2 Pi}, {y, -2 Pi, 2 Pi}, Contours -> 5] // N",
                   "True", 0);
    assert_eval_eq("RegionPlot[x^2 + y^2 < 4] === RegionPlot[x^2 + y^2 < 4, {x, -2.4, 2.4}, {y, -2.4, 2.4}]",
                   "True", 0);
    assert_eval_eq("Head[RegionPlot[y > x^2 && y < 5, PlotPoints -> 20]]", "Graphics", 0);
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_issue209_exact_coordinates_in_mesh3d);
    TEST(test_issue196_plotstyle_on_3d_primitives);
    TEST(test_issue223_plotstyle_list_3d);
    TEST(test_issue197_show_keeps_3d_plotrange);
    TEST(test_parametric_surface_outline);
    TEST(test_issue198_parametricplot3d_mesh_forms);
    TEST(test_revolutionplot3d);

    TEST(test_sphericalplot3d);

    TEST(test_issue199_plot3d_mesh_count);
    TEST(test_issue200_filling_style_per_curve);
    TEST(test_discreteplot);
    TEST(test_regionplot);
    TEST(test_issue203_plotrange_of_graphics);
    TEST(test_issue206_short_plotpoints_list);
    TEST(test_contourplot3d);
    TEST(test_regionplot3d);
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

    TEST(test_issue219_show_option_lists);

    TEST(test_issue229_exact_plot_samples);

    TEST(test_issue224_range_padding);

    TEST(test_issue220_tables_of_curves);

    TEST(test_automatic_pole_exclusions);

    TEST(test_roundoff_in_plot_samples);

    TEST(test_histogram_heights);

    TEST(test_contour_height_range);

    TEST(test_review240_show_option_lists);
    TEST(test_review240_exact_samples_other_heads);
    TEST(test_review240_padding_only_for_numeric_range);
    TEST(test_review240_one_curve_per_table_row);
    TEST(test_review240_pole_exclusions);
    TEST(test_review240_contour_band_scalar_only);
    TEST(test_review240_histogram_pdf_area);
    TEST(test_contour_region_without_iterator);

    printf("All graphics option tests passed.\n");
    return 0;
}
