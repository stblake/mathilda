/* PlotStyle selection for the 3D plots (plot3d_style in
 * src/graphics/plot_common.c, used by Plot3D and ParametricPlot3D) and the
 * coordinate wrappers RevolutionPlot3D / SphericalPlot3D
 * (src/graphics/parametricplot3d.c).
 *
 * Covered: each body's style and primitives form their own List scope when
 * there are several bodies (a directive of one body must not carry over to the
 * next); PlotStyle -> {} keeps the single-body default colour; legend swatches
 * are the colours the bodies are drawn in; "Expressions" legends of the
 * wrappers show the user's bodies, not the Cartesian coordinates; a malformed
 * iterator of a wrapper is reported (pllim) instead of declined silently.
 * Everything is checked structurally; MATHILDA_NO_GRAPHICS_WINDOW keeps the
 * suite headless. */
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

static void expect(bool ok, const char* what) {
    if (!ok) { printf("FAIL: %s\n", what); exit(1); }
}

/* The Plotly JSON of `src` (a Graphics3D), or exit. Caller frees. */
static char* json3d_of(const char* src) {
    Expr* g = evaluate(parse_expression(src));
    char* json = g ? graphics3d_to_plotly_json(g) : NULL;
    if (!json) { printf("FAIL: no Plotly JSON for %s\n", src); exit(1); }
    expr_free(g);
    return json;
}

#define PAL0 "RGBColor[0.368417, 0.506779, 0.709798]"
#define PAL1 "RGBColor[0.880722, 0.611041, 0.142051]"
#define DEF3 "RGBColor[0.4, 0.7, 1.0]"

/* ---- #239: one List scope per body ---- */
void test_styles_scoped_per_body(void) {
    /* Opacity of the first surface does not reach the second. */
    assert_eval_eq("g = Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, Mesh -> None, "
                   "PlotStyle -> {Opacity[0.5], Red}]; First /@ g[[1]]",
                   "{Directive[" PAL0 ", Opacity[0.5]], RGBColor[1, 0, 0]}", 0);
    assert_eval_eq("{Length[g[[1]]], FreeQ[g[[1, 2]], _Opacity], Count[g[[1, 2]], _Polygon]}",
                   "{2, True, 4}", 0);
    /* The same for ParametricPlot3D surfaces and curves. */
    assert_eval_eq("First /@ ParametricPlot3D[{{u, v, 0}, {u, v, 1}}, {u, 0, 1}, {v, 0, 1}, "
                   "PlotPoints -> 3, PlotStyle -> {Opacity[0.5], Red}][[1]]",
                   "{Directive[" PAL0 ", Opacity[0.5]], RGBColor[1, 0, 0]}", 0);
    assert_eval_eq("g = ParametricPlot3D[{{t, 0, 0}, {0, t, 0}}, {t, 0, 1}, "
                   "PlotStyle -> {AbsoluteThickness[3], Red}]; "
                   "{First /@ g[[1]], FreeQ[g[[1, 2]], _AbsoluteThickness]}",
                   "{{Directive[" PAL0 ", AbsoluteThickness[3]], RGBColor[1, 0, 0]}, True}", 0);
    /* Several surfaces with {Red, Green}: one colour per surface. */
    assert_eval_eq("g = ParametricPlot3D[{{u, v, 0}, {u, v, 1}}, {u, 0, 1}, {v, 0, 1}, PlotPoints -> 3, "
                   "PlotStyle -> {Red, Green}]; {First /@ g[[1]], Count[g[[1, 1]], _RGBColor, Infinity], "
                   "Count[g[[1, 2]], _RGBColor, Infinity]}",
                   "{{RGBColor[1, 0, 0], RGBColor[0, 1, 0]}, 1, 1}", 0);
    /* No PlotStyle: distinct palette colours. */
    assert_eval_eq("First /@ Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3][[1]]",
                   "{" PAL0 ", " PAL1 "}", 0);
    assert_eval_eq("First /@ ParametricPlot3D[{{t, 0, 0}, {0, t, 0}}, {t, 0, 1}][[1]]",
                   "{" PAL0 ", " PAL1 "}", 0);
    /* Inside the face scope, opacity alone keeps the default colour, or the palette colours. */
    assert_eval_eq("Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, PlotStyle -> Opacity[0.5]][[1, 1, 1]]",
                   "Directive[" DEF3 ", Opacity[0.5]]", 0);
    assert_eval_eq("First /@ (First /@ Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, "
                   "PlotStyle -> Opacity[0.5]][[1]])",
                   "{Directive[" PAL0 ", Opacity[0.5]], Directive[" PAL1 ", Opacity[0.5]]}", 0);
    /* A one-element list of bodies is one body: both directives apply. */
    assert_eval_eq("ParametricPlot3D[{{t, t^2, t^3}}, {t, 0, 1}, "
                   "PlotStyle -> {Green, AbsoluteThickness[3]}][[1, 1]]",
                   "Directive[RGBColor[0, 1, 0], AbsoluteThickness[3]]", 0);
    /* A short style list cycles. */
    assert_eval_eq("First /@ ParametricPlot3D[{{t, 0, 0}, {0, t, 0}, {0, 0, t}}, {t, 0, 1}, "
                   "PlotStyle -> {Red, Green}][[1]]",
                   "{RGBColor[1, 0, 0], RGBColor[0, 1, 0], RGBColor[1, 0, 0]}", 0);
    /* A nested style list is one entry per body. */
    assert_eval_eq("First /@ ParametricPlot3D[{{t, 0, 0}, {0, t, 0}}, {t, 0, 1}, "
                   "PlotStyle -> {{Red, Thick}, Blue}][[1]] === {Directive[Red, Thick], Blue}",
                   "True", 0);
    /* The Plotly back end reads the nested scopes: one red and one palette surface. */
    char* json = json3d_of("Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, Mesh -> None, "
                           "PlotStyle -> {Opacity[0.5], Red}]");
    expect(strstr(json, "rgba(255,0,0,") != NULL, "red surface in the JSON");
    expect(strstr(json, "rgba(94,129,181,") != NULL, "palette surface in the JSON");
    free(json);
    assert_eval_leak_free("Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, "
                          "PlotStyle -> {Opacity[0.5], Red}]");
    assert_eval_leak_free("ParametricPlot3D[{{t, 0, 0}, {0, t, 0}}, {t, 0, 1}, PlotStyle -> {Red, Green}]");
    assert_eval_leak_free("ParametricPlot3D[{{u, v, 0}, {u, v, 1}}, {u, 0, 1}, {v, 0, 1}, PlotPoints -> 3, "
                          "PlotStyle -> {Red, Green}]");
}

/* ---- #239: single-body defaults ---- */
void test_styles_single_body_default(void) {
    /* PlotStyle -> {} is the default colour of a single body, not the palette. */
    assert_eval_eq("ParametricPlot3D[{t, 0, 0}, {t, 0, 1}, PlotStyle -> {}][[1, 1]]", DEF3, 0);
    assert_eval_eq("ParametricPlot3D[{u, v, 0}, {u, 0, 1}, {v, 0, 1}, PlotPoints -> 3, PlotStyle -> {}][[1, 1]]",
                   DEF3, 0);
    assert_eval_eq("Plot3D[x, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, PlotStyle -> {}][[1, 1]]", DEF3, 0);
    /* None, Automatic and {None} are unstyled. */
    assert_eval_eq("Table[ParametricPlot3D[{t, 0, 0}, {t, 0, 1}, PlotStyle -> s][[1, 1]], "
                   "{s, {None, Automatic, {None}}}]",
                   "{" DEF3 ", " DEF3 ", " DEF3 "}", 0);
    /* A flat list on one curve styles it together, in order. */
    assert_eval_eq("ParametricPlot3D[{t, 0, 0}, {t, 0, 1}, PlotStyle -> {Red, Blue}][[1, 1]]",
                   "Directive[RGBColor[1, 0, 0], RGBColor[0, 0, 1]]", 0);
}

/* The swatch colours of a Graphics3D's $PlotLegendData. */
#define SWATCHES(g) "Cases[" g ", $PlotLegendData[e___] :> {e}[[All, 1]], Infinity]"

/* ---- #239: legend swatches are the drawn colours ---- */
void test_styles_legend_swatches(void) {
    assert_eval_eq(SWATCHES("ParametricPlot3D[{t, 0, 0}, {t, 0, 1}, PlotStyle -> {AbsoluteThickness[3], Green}, "
                            "PlotLegends -> {\"a\"}]"),
                   "{{RGBColor[0, 1, 0]}}", 0);
    assert_eval_eq(SWATCHES("ParametricPlot3D[{{t, 0, 0}, {0, t, 0}}, {t, 0, 1}, PlotStyle -> {Red, Green}, "
                            "PlotLegends -> {\"a\", \"b\"}]"),
                   "{{RGBColor[1, 0, 0], RGBColor[0, 1, 0]}}", 0);
    assert_eval_eq(SWATCHES("ParametricPlot3D[{{u, v, 0}, {u, v, 1}}, {u, 0, 1}, {v, 0, 1}, PlotPoints -> 3, "
                            "PlotStyle -> {Red, Green}, PlotLegends -> {\"a\", \"b\"}]"),
                   "{{RGBColor[1, 0, 0], RGBColor[0, 1, 0]}}", 0);
    /* unstyled: the palette / default colour, as drawn */
    assert_eval_eq(SWATCHES("ParametricPlot3D[{{t, 0, 0}, {0, t, 0}}, {t, 0, 1}, PlotLegends -> Automatic]"),
                   "{{" PAL0 ", " PAL1 "}}", 0);
    assert_eval_eq(SWATCHES("ParametricPlot3D[{t, 0, 0}, {t, 0, 1}, PlotLegends -> {\"a\"}]"),
                   "{{" DEF3 "}}", 0);
    assert_eval_leak_free("ParametricPlot3D[{{t, 0, 0}, {0, t, 0}}, {t, 0, 1}, PlotStyle -> {Red, Green}, "
                          "PlotLegends -> {\"a\", \"b\"}]");
}

/* Polygons of a plot, for comparisons. */
#define POLYS(g) "Cases[" g ", _Polygon, Infinity]"
#define CLOSE(a, b) "Max[Abs[Flatten[(" a ") - (" b ")]]] < 10^-12"

/* ---- #241: RevolutionPlot3D ---- */
void test_revolution_axes(void) {
    const char* z = "RevolutionPlot3D[t^2, {t, 1, 2}, {p, 0, Pi}, PlotPoints -> 3, Mesh -> None";
    char buf[2048];
    /* "Z" (the default), "X", "Y": the profile point {t, 0, f} rotated about the axis */
    snprintf(buf, sizeof buf, POLYS("%s]") " === " POLYS("%s, RevolutionAxis -> \"Z\"]"), z, z);
    assert_eval_eq(buf, "True", 0);
    snprintf(buf, sizeof buf, CLOSE(POLYS("%s]"),
             POLYS("ParametricPlot3D[{t Cos[p], t Sin[p], t^2}, {t, 1, 2}, {p, 0, Pi}, PlotPoints -> 3, Mesh -> None]")), z);
    assert_eval_eq(buf, "True", 0);
    snprintf(buf, sizeof buf, CLOSE(POLYS("%s, RevolutionAxis -> \"X\"]"),
             POLYS("ParametricPlot3D[{t, -t^2 Sin[p], t^2 Cos[p]}, {t, 1, 2}, {p, 0, Pi}, PlotPoints -> 3, Mesh -> None]")), z);
    assert_eval_eq(buf, "True", 0);
    snprintf(buf, sizeof buf, CLOSE(POLYS("%s, RevolutionAxis -> \"Y\"]"),
             POLYS("ParametricPlot3D[{t Cos[p] + t^2 Sin[p], 0, t^2 Cos[p] - t Sin[p]}, {t, 1, 2}, {p, 0, Pi}, "
                   "PlotPoints -> 3, Mesh -> None]")), z);
    assert_eval_eq(buf, "True", 0);
    /* a vector axis is normalised: {0, 0, 5} is "Z" */
    snprintf(buf, sizeof buf, POLYS("%s, RevolutionAxis -> {0, 0, 5}]") " === " POLYS("%s]"), z, z);
    assert_eval_eq(buf, "True", 0);
    /* an oblique axis: RotationMatrix[p, {1, 1, 1}] . {t, 0, t^2} */
    snprintf(buf, sizeof buf, CLOSE(POLYS("%s, RevolutionAxis -> {1, 1, 1}]"),
             POLYS("ParametricPlot3D[Evaluate[RotationMatrix[p, {1, 1, 1}] . {t, 0, t^2}], {t, 1, 2}, {p, 0, Pi}, "
                   "PlotPoints -> 3, Mesh -> None]")), z);
    assert_eval_eq(buf, "True", 0);
    /* a bad axis: RevolutionPlot3D::axis, then the z axis */
    const char* bad[] = { "{0, 0, 0}", "{1, 1}", "\"W\"" };
    for (size_t i = 0; i < 3; i++) {
        snprintf(buf, sizeof buf, "Quiet[Check[%s, RevolutionAxis -> %s], msg]]", z, bad[i]);
        assert_eval_eq(buf, "msg", 0);
        snprintf(buf, sizeof buf, POLYS("Quiet[%s, RevolutionAxis -> %s]]") " === " POLYS("%s]"), z, bad[i], z);
        assert_eval_eq(buf, "True", 0);
    }
    assert_eval_leak_free("Quiet[RevolutionPlot3D[t^2, {t, 1, 2}, PlotPoints -> 3, RevolutionAxis -> \"W\"]]");
    assert_eval_leak_free("RevolutionPlot3D[t^2, {t, 1, 2}, PlotPoints -> 3, RevolutionAxis -> {1, 1, 1}]");
}

void test_revolution_declines_and_bodies(void) {
    /* declines: unevaluated, with a message when an iterator or the call is malformed */
    assert_eval_eq("Head[Quiet[RevolutionPlot3D[{}, {t, 0, 1}]]]", "RevolutionPlot3D", 0);
    assert_eval_eq("Head[Quiet[RevolutionPlot3D[{1, 2, 3, 4}, {t, 0, 1}]]]", "RevolutionPlot3D", 0);
    assert_eval_eq("Quiet[Check[RevolutionPlot3D[t, {t, 0, a}], msg]]", "msg", 0);
    assert_eval_eq("Head[Quiet[RevolutionPlot3D[t, {t, 0, a}]]]", "RevolutionPlot3D", 0);
    /* RevolutionPlot3D[t] is the iterator-less form (the range estimated,
     * design §21); a body with no free variable is RevolutionPlot3D::novar */
    assert_eval_eq("Head[RevolutionPlot3D[t]]", "Graphics3D", 0);
    assert_eval_eq("Quiet[Check[RevolutionPlot3D[5], msg, RevolutionPlot3D::novar]]", "msg", 0);
    assert_eval_eq("Quiet[Check[RevolutionPlot3D[t, {t, 0, 1}, {p, 0}], msg]]", "msg", 0);
    assert_eval_eq("Head[Quiet[RevolutionPlot3D[t, {t, 0, 1}, {p, 0}]]]", "RevolutionPlot3D", 0);
    assert_eval_eq("Quiet[Check[RevolutionPlot3D[t, {t, 0}], msg]]", "msg", 0);
    assert_eval_eq("Quiet[Check[RevolutionPlot3D[t, {t, 0, 1}, {p, 0}], msg, RevolutionPlot3D::pllim]]",
                   "msg", 0);
    assert_eval_eq("Quiet[Check[SphericalPlot3D[1, {t, 0, Pi}, {p, 0}], msg, SphericalPlot3D::pllim]]",
                   "msg", 0);
    assert_eval_leak_free("Quiet[RevolutionPlot3D[t, {t, 0, 1}, {p, 0}]]");
    assert_eval_leak_free("Quiet[RevolutionPlot3D[t, {t, 0, a}]]");
    /* a symbol holding a profile */
    assert_eval_eq("prof = {t, t^2}; " POLYS("RevolutionPlot3D[prof, {t, 1, 2}, PlotPoints -> 3, Mesh -> None]")
                   " === " POLYS("RevolutionPlot3D[{t, t^2}, {t, 1, 2}, PlotPoints -> 3, Mesh -> None]"),
                   "True", 0);
    /* a black-box height */
    assert_eval_eq("Clear[prof]; bb[u_?NumericQ] := u^2; "
                   CLOSE(POLYS("RevolutionPlot3D[bb[t], {t, 1, 2}, PlotPoints -> 3, Mesh -> None]"),
                         POLYS("RevolutionPlot3D[t^2, {t, 1, 2}, PlotPoints -> 3, Mesh -> None]")),
                   "True", 0);
    /* a user angle named phi */
    assert_eval_eq(POLYS("RevolutionPlot3D[t^2, {t, 1, 2}, {phi, 0, Pi}, PlotPoints -> 3, Mesh -> None]")
                   " === " POLYS("RevolutionPlot3D[t^2, {t, 1, 2}, {p, 0, Pi}, PlotPoints -> 3, Mesh -> None]"),
                   "True", 0);
    /* a global value of the iterator survives */
    assert_eval_eq("t = 3; {Count[RevolutionPlot3D[t^2, {t, 1, 2}, PlotPoints -> 3, Mesh -> None], "
                   "_Polygon, Infinity], t}", "{4, 3}", 0);
    assert_eval_eq("Clear[t, bb]; t", "t", 0);
}

void test_revolution_options_attributes_legends(void) {
    assert_eval_eq("old = Options[RevolutionPlot3D, PlotPoints]; SetOptions[RevolutionPlot3D, PlotPoints -> 4]; "
                   "n = Count[RevolutionPlot3D[t^2, {t, 1, 2}, Mesh -> None, MaxRecursion -> 0], _Polygon, Infinity]; "
                   "SetOptions[RevolutionPlot3D, old]; n", "9", 0);
    assert_eval_eq("old = Options[SphericalPlot3D, PlotPoints]; SetOptions[SphericalPlot3D, PlotPoints -> 4]; "
                   "n = Count[SphericalPlot3D[1, {t, 0, Pi}, {p, 0, 2 Pi}, Mesh -> None, MaxRecursion -> 0], "
                   "_Polygon, Infinity]; SetOptions[SphericalPlot3D, old]; Clear[old]; n", "9", 0);
    assert_eval_eq("{SubsetQ[Attributes[RevolutionPlot3D], {HoldAll, Protected}], "
                   "SubsetQ[Attributes[SphericalPlot3D], {HoldAll, Protected}]}", "{True, True}", 0);
    /* "Expressions" legends name the user's bodies */
    assert_eval_eq("Cases[RevolutionPlot3D[t^2, {t, 0, 1}, PlotPoints -> 3, PlotLegends -> \"Expressions\"], "
                   "$PlotLegendData[e___] :> {e}, Infinity]",
                   "{{{" DEF3 ", \"t^2\"}}}", 0);
    assert_eval_eq("Cases[RevolutionPlot3D[{{t, t^2}, {t, 1 - t}}, {t, 0, 1}, PlotPoints -> 3, "
                   "PlotLegends -> \"Expressions\"], $PlotLegendData[e___] :> {e}[[All, 2]], Infinity]",
                   "{{\"{t, t^2}\", \"{t, 1 - t}\"}}", 0);
    assert_eval_eq("Cases[SphericalPlot3D[1, {th, 0, Pi}, {ph, 0, 2 Pi}, PlotPoints -> 3, "
                   "PlotLegends -> \"Expressions\"], $PlotLegendData[e___] :> {e}, Infinity]",
                   "{{{" DEF3 ", \"1\"}}}", 0);
    assert_eval_eq("Cases[SphericalPlot3D[{1, 2 + Cos[th]}, {th, 0, Pi}, {ph, 0, 2 Pi}, PlotPoints -> 3, "
                   "PlotStyle -> {Red, Green}, PlotLegends -> \"Expressions\"], $PlotLegendData[e___] :> {e}, Infinity]",
                   "{{{RGBColor[1, 0, 0], \"1\"}, {RGBColor[0, 1, 0], \"2 + Cos[th]\"}}}", 0);
    assert_eval_leak_free("RevolutionPlot3D[t^2, {t, 0, 1}, PlotPoints -> 3, PlotLegends -> \"Expressions\"]");
}

/* ---- #241: SphericalPlot3D ---- */
void test_spherical_coordinates(void) {
    /* r = 1 + Cos[th]/2 on a 3 x 3 grid: th in {0, Pi/2, Pi}, ph in {0, Pi, 2 Pi};
     * four distinct nodes (the two poles, and ph = 0 and 2 Pi coincide) */
    assert_eval_eq("g = SphericalPlot3D[1 + Cos[th]/2, {th, 0, Pi}, {ph, 0, 2 Pi}, PlotPoints -> 3, "
                   "MaxRecursion -> 0, Mesh -> None]; pts = Flatten[Cases[g, Polygon[q_] :> q, Infinity], 1]; "
                   "near[v_] := Min[Norm[# - v] & /@ pts] < 10^-12; "
                   "sph[th_, ph_] := (1 + Cos[th]/2) {Sin[th] Cos[ph], Sin[th] Sin[ph], Cos[th]}; "
                   "{near[N[sph[0, 0]]], near[N[sph[Pi/2, 0]]], near[N[sph[Pi/2, Pi]]], near[N[sph[Pi, 2 Pi]]], "
                   "Length[Union[Round[pts, 10^-9]]]}",
                   "{True, True, True, True, 4}", 0);
    /* every vertex lies on the surface r = 1 + z/(2 r) */
    assert_eval_eq("Max[Abs[(Norm[#] - (1 + #[[3]]/Norm[#]/2)) & /@ pts]] < 10^-12", "True", 0);
    /* malformed iterators are reported */
    assert_eval_eq("Clear[g, pts, near, sph]; Quiet[Check[SphericalPlot3D[1, {t, 0, Pi}, {p, 0}], msg]]", "msg", 0);
    assert_eval_eq("Quiet[Check[SphericalPlot3D[1, {t, 0}, {p, 0, 1}], msg]]", "msg", 0);
    assert_eval_eq("Head[Quiet[SphericalPlot3D[1, {t, 0, Pi}, {p, 0}]]]", "SphericalPlot3D", 0);
    assert_eval_leak_free("Quiet[SphericalPlot3D[1, {t, 0, Pi}, {p, 0}]]");
    assert_eval_leak_free("SphericalPlot3D[{1, 2}, {t, 0, Pi}, {p, 0, Pi}, PlotPoints -> 3, PlotLegends -> Automatic]");
}

/* #313: None removes the faces, independently of the mesh and rim. */
void test_wire_surfaces(void) {
#define SURF "Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3, MaxRecursion -> 0"
#define PATCH "ParametricPlot3D[{u, v, u v}, {u, 0, 1}, {v, 0, 1}, PlotPoints -> 3"
#define WIRE ", PlotStyle -> None"
#define RIM WIRE ", Mesh -> None"
#define CHECK_WIRE(P) \
    assert_eval_eq("g = " P WIRE "]; {FreeQ[g, _Polygon], FreeQ[g, _Line]}", "{True, False}", 0); \
    assert_eval_eq("g = " P RIM ", BoundaryStyle -> Red]; {FreeQ[g, _Polygon], Count[g, _Line, Infinity]}", "{True, 8}", 0); \
    assert_eval_eq(P RIM ", BoundaryStyle -> None][[1]]", "{}", 0); \
    assert_eval_eq("g = " P WIRE ", Mesh -> 1, BoundaryStyle -> None]; " \
                   "{FreeQ[g, _Polygon], FreeQ[g, _Line]}", "{True, False}", 0); \
    assert_eval_eq("FreeQ[" P WIRE ", ColorFunction -> \"Rainbow\"], _Polygon]", "True", 0); \
    assert_eval_eq("FreeQ[" P ", PlotStyle -> Automatic], _Polygon]", "False", 0); \
    assert_eval_leak_free(P RIM ", BoundaryStyle -> Red]")
    CHECK_WIRE(SURF);
    CHECK_WIRE(PATCH);
    /* The parameter rectangle has no rim by default. */
    assert_eval_eq(PATCH RIM "][[1]]", "{}", 0);
    assert_eval_eq("Count[" PATCH RIM ", BoundaryStyle -> Automatic], _Line, Infinity]", "8", 0);
    assert_eval_eq("Count[" SURF RIM "], _Line, Infinity]", "8", 0);
    assert_eval_eq("g = " SURF RIM ", RegionFunction -> Function[{x, y, z}, x < 0.6]]; "
                   "{FreeQ[g, _Polygon], FreeQ[g, _Line]}", "{True, False}", 0);
    assert_eval_eq("Length[Plot3D[{x, y}, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3" RIM
                   ", BoundaryStyle -> Thick][[1]]]", "2", 0);
#undef CHECK_WIRE
#undef RIM
#undef WIRE
#undef PATCH
#undef SURF
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_wire_surfaces);
    TEST(test_styles_scoped_per_body);
    TEST(test_styles_single_body_default);
    TEST(test_styles_legend_swatches);
    TEST(test_revolution_axes);
    TEST(test_revolution_declines_and_bodies);
    TEST(test_revolution_options_attributes_legends);
    TEST(test_spherical_coordinates);

    printf("All plot3d style tests passed.\n");
    return 0;
}
