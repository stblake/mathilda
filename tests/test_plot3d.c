/* Symbolic-construction tests for Plot3D[]/Graphics3D[]. These never call
 * graphics3d_show()'s real Raylib path -- MATHILDA_NO_GRAPHICS_WINDOW forces
 * the windowing call to no-op regardless of how USE_GRAPHICS resolved for
 * this build, so the suite stays headless everywhere (mirrors test_graphics.c). */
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

/* Bracket balance of a JSON string, ignoring brackets inside "quoted" strings.
 * A negative return means a premature close; nonzero at end means unbalanced —
 * either way the JSON is malformed. Catches the mesh3d "unclosed array" bug. */
static int json_brackets_balanced(const char* s) {
    int depth = 0, in_str = 0;
    for (; *s; s++) {
        if (in_str) {
            if (*s == '\\' && s[1]) { s++; continue; }
            if (*s == '"') in_str = 0;
            continue;
        }
        if (*s == '"') in_str = 1;
        else if (*s == '[' || *s == '{') depth++;
        else if (*s == ']' || *s == '}') { if (--depth < 0) return -1; }
    }
    return depth;
}

void test_plot3d_returns_graphics3d_head(void) {
    assert_eval_eq("Head[Plot3D[x + y, {x, -1, 1}, {y, -1, 1}]]", "Graphics3D", 0);
    assert_eval_eq("Head[Plot3D[x^2 + y^2, {x, -1, 1}, {y, -1, 1}]]", "Graphics3D", 0);
}

void test_plot3d_invalid_args_stay_unevaluated(void) {
    /* Symbolic (non-numeric) bounds: declines, exactly like Plot. */
    assert_eval_eq("Plot3D[Sin[x + y], {x, a, b}, {y, -1, 1}]",
                    "Plot3D[Sin[x + y], {x, a, b}, {y, -1, 1}]", 0);
    /* PlotPoints < 2 is rejected the same way split_options rejects it for Plot. */
    assert_eval_eq("Plot3D[Sin[x + y], {x, 0, 1}, {y, 0, 1}, PlotPoints -> 1]",
                    "Plot3D[Sin[x + y], {x, 0, 1}, {y, 0, 1}, PlotPoints -> 1]", 0);
    /* Plot3D[{}, ...] -- nothing to draw: an empty Graphics3D, as in the
     * reference (audit Plot3D#5). */
    assert_eval_eq("Plot3D[{}, {x, -1, 1}, {y, -1, 1}][[1]]", "{}", 0);
}

void test_plot3d_honors_plot_points_and_max_recursion(void) {
    /* PlotPoints sets the *initial* per-axis grid resolution; MaxRecursion
     * -> 0 disables all whole-grid refinement, so a PlotPoints -> 4 grid
     * has exactly (4-1)^2 = 9 quad cells -> 9 Polygon[] primitives. Each is
     * preceded by its cell's colour (the Viridis ColorFunction is the default
     * since d5f63022), so the primitive list is 9 colours + 9 polygons. */
    assert_eval_eq(
        "Length[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4,"
        " MaxRecursion -> 0, Mesh -> None][[1]]]",
        "18", 0);
    assert_eval_eq(
        "Length[Cases[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4,"
        " MaxRecursion -> 0, Mesh -> None][[1]], Polygon[___]]]",
        "9", 0);
}

void test_plot3d_mesh_default_and_toggle(void) {
    /* Mesh defaults to Automatic (unlike Plot's None): 15 equally spaced lines
     * in each direction, one Line each when the whole surface is valid
     * (issue #199), whatever the sampling grid:
     *   9 cell colours + 9 polygons + 1 GrayLevel directive + 30 Lines = 49. */
    assert_eval_eq(
        "Length[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4,"
        " MaxRecursion -> 0][[1]]]",
        "49", 0);
    assert_eval_eq(
        "Count[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4,"
        " MaxRecursion -> 0][[1]], _Line]",
        "30", 0);
    /* The mesh color directive sits right after all 9 coloured polygon fills. */
    assert_eval_eq(
        "Head[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4,"
        " MaxRecursion -> 0][[1]][[19]]]",
        "GrayLevel", 0);
    /* Mesh -> None removes both the directive and the wireframe lines. */
    assert_eval_eq(
        "Cases[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 4,"
        " MaxRecursion -> 0, Mesh -> None][[1]], Line[___]]",
        "{}", 0);
}

void test_plot3d_mesh_interior_only(void) {
    /* Mesh -> All: one line through every interior sample row and column,
     * never along the domain perimeter.  A 3x3 grid has one interior row and
     * one interior column: 2 Lines, each across the whole surface. */
    assert_eval_eq(
        "Length[Cases[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3,"
        " MaxRecursion -> 0, Mesh -> All][[1]], Line[___]]]",
        "2", 0);
    assert_eval_eq(
        "Cases[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 3,"
        " MaxRecursion -> 0, Mesh -> All][[1]], Line[p_] :> Length[p]]",
        "{3, 3}", 0);
}

void test_plot3d_color_function_rainbow(void) {
    /* Each cell is prefixed by ColorFunction's resolved color, exactly as
     * Plot's per-segment ColorFunction does. "Rainbow" resolves to Hue[...]. */
    assert_eval_eq(
        "Head[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, ColorFunction -> \"Rainbow\","
        " Mesh -> None, PlotPoints -> 2, MaxRecursion -> 0][[1]][[1]]]",
        "Hue", 0);
    /* One color directive per cell -> 2x as many primitives as cells. */
    assert_eval_eq(
        "Length[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, ColorFunction -> \"Rainbow\","
        " Mesh -> None, PlotPoints -> 2, MaxRecursion -> 0][[1]]]",
        "2", 0);
}

void test_plot3d_color_function_custom_3arg(void) {
    /* A 3-arg ColorFunction f[x,y,z] is tried first (Plot3D's own convention).
     * Here we pass Function[{x,y,z}, Hue[z]] which returns Hue[...]. */
    assert_eval_eq(
        "Head[First[Cases[Plot3D[x + y, {x, 0, 1}, {y, 0, 1},"
        " ColorFunction -> Function[{x, y, z}, Hue[z]],"
        " Mesh -> None, PlotPoints -> 2, MaxRecursion -> 0][[1]],"
        " Hue[___]]]]",
        "Hue", 0);
    /* ColorFunction -> GrayLevel colours by height (z). Produces GrayLevel[...]. */
    assert_eval_eq(
        "Head[First[Cases[Plot3D[x^2 + y^2, {x, 0, 1}, {y, 0, 1},"
        " ColorFunction -> GrayLevel,"
        " Mesh -> None, PlotPoints -> 2, MaxRecursion -> 0][[1]],"
        " GrayLevel[___]]]]",
        "GrayLevel", 0);
}

void test_plot3d_plot_style_and_axes_defaults(void) {
    /* PlotStyle is a style of the surface's primitives, not an option of the
     * picture (issue #196): no PlotStyle rule in the result, the colour heads
     * the surface's primitives. */
    assert_eval_eq(
        "Cases[Plot3D[x, {x, -1, 1}, {y, -1, 1}], (PlotStyle -> v_) -> v]",
        "{}", 0);
    assert_eval_eq(
        "First[Plot3D[x, {x, -1, 1}, {y, -1, 1}, PlotStyle -> Red][[1]]]",
        "RGBColor[1, 0, 0]", 0);
    assert_eval_eq(
        "First[Cases[Plot3D[x, {x, -1, 1}, {y, -1, 1}], (Axes -> v_) -> v]]",
        "True", 0);
}

void test_plot3d_plot_style_list(void) {
    /* PlotStyle -> {color1, color2} assigns one entry per surface, and each
     * surface's style and primitives form their own List scope (so a style
     * cannot carry over to the next surface). For two surfaces with
     * Mesh -> None, PlotPoints -> 2, MaxRecursion -> 0 the prim list is
     * {{color1, poly1}, {color2, poly2}}. */
    assert_eval_eq(
        "Length /@ Plot3D[{x + y, x - y}, {x, -1, 1}, {y, -1, 1},"
        " PlotStyle -> {RGBColor[1, 0, 0], RGBColor[0, 0, 1]},"
        " Mesh -> None, PlotPoints -> 2, MaxRecursion -> 0][[1]]",
        "{2, 2}", 0);
    /* The first surface's scope starts with the first explicit colour. */
    assert_eval_eq(
        "Plot3D[{x + y, x - y}, {x, -1, 1}, {y, -1, 1},"
        " PlotStyle -> {RGBColor[1, 0, 0], RGBColor[0, 0, 1]},"
        " Mesh -> None, PlotPoints -> 2, MaxRecursion -> 0][[1, 1, 1]]",
        "RGBColor[1, 0, 0]", 0);
    /* The second surface's scope starts with the second. */
    assert_eval_eq(
        "Plot3D[{x + y, x - y}, {x, -1, 1}, {y, -1, 1},"
        " PlotStyle -> {RGBColor[1, 0, 0], RGBColor[0, 0, 1]},"
        " Mesh -> None, PlotPoints -> 2, MaxRecursion -> 0][[1, 2, 1]]",
        "RGBColor[0, 0, 1]", 0);
}

void test_plot3d_region_function_filters_cells(void) {
    /* RegionFunction[x,y,z] (3-arg, Plot3D's own convention): a region
     * containing the whole sampled cell keeps it (no decline). */
    assert_eval_eq(
        "Head[Plot3D[x + y, {x, -0.5, 0.5}, {y, -0.5, 0.5},"
        " RegionFunction -> Function[{x, y, z}, x^2 + y^2 < 1],"
        " PlotPoints -> 2, MaxRecursion -> 0]]",
        "Graphics3D", 0);
    /* A region excluding every grid corner leaves no valid cells: an empty
     * surface, Graphics3D with no Polygon (audit Plot3D#5) -- as Plot's
     * RegionFunction-starves-every-point case is an empty Graphics. */
    assert_eval_eq(
        "Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " RegionFunction -> Function[{x, y, z}, x^2 + y^2 < 1],"
        " PlotPoints -> 2, MaxRecursion -> 0], _Polygon, Infinity]",
        "{}", 0);
    /* RegionFunction also accepts Plot's 2-arg f[x,y] form as a fallback. */
    assert_eval_eq(
        "Head[Plot3D[x + y, {x, 0.1, 1}, {y, -1, 1},"
        " RegionFunction -> Function[{x, y}, x > 0],"
        " PlotPoints -> 2, MaxRecursion -> 0]]",
        "Graphics3D", 0);
}

void test_plot3d_boundary_clipping_polygon_count(void) {
    /* Sutherland-Hodgman clipping: with a 5x5 grid on [-2,2]x[-2,2] and
     * RegionFunction x^2+y^2 < 4, the 3x3 inner block of grid vertices is
     * valid, giving 2x2 = 4 fully-valid cells AND 12 boundary cells (the
     * remaining 16 - 4 = 12 cells each have >= 1 valid corner).  All 12
     * boundary cells are clipped into partial polygons (nc >= 3), so the
     * total polygon count is 4 + 12 = 16. */
    assert_eval_eq(
        "Length[Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " RegionFunction -> Function[{x,y,z}, x^2 + y^2 < 4],"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " Polygon[___]]]",
        "16", 0);
    /* Without RegionFunction, all 16 cells are fully valid -- same count. */
    assert_eval_eq(
        "Length[Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " Polygon[___]]]",
        "16", 0);
}

void test_plot3d_boundary_clipping_triangle_cells(void) {
    /* The 4 corner boundary cells (e.g. (0,0) with only corner (-1,-1)
     * inside the circle) produce triangular (3-vertex) clipped polygons.
     * Min over all polygon vertex counts must be 3. */
    assert_eval_eq(
        "Min[Map[Length[#[[1]]] &,"
        " Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " RegionFunction -> Function[{x,y,z}, x^2 + y^2 < 4],"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " Polygon[___]]]]",
        "3", 0);
    /* Fully-valid interior cells produce 4-vertex quads; the max
     * vertex count over all polygons is 4. */
    assert_eval_eq(
        "Max[Map[Length[#[[1]]] &,"
        " Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " RegionFunction -> Function[{x,y,z}, x^2 + y^2 < 4],"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " Polygon[___]]]]",
        "4", 0);
}

void test_plot3d_exclusion_style_smooth_lines(void) {
    /* Each boundary cell contributes exactly one Line[] segment between the
     * two crossing points of its clipped polygon — these chord segments
     * trace the RegionFunction boundary smoothly.  For 12 boundary cells
     * this gives 12 ExclusionStyle Line[] primitives (and no staircase lines
     * from the fully-valid pass, because fn_ok=true everywhere for x+y). */
    assert_eval_eq(
        "Length[Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " RegionFunction -> Function[{x,y,z}, x^2 + y^2 < 4],"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " Line[___]]]",
        "12", 0);
    /* Without RegionFunction there is no ExclusionStyle pass at all. */
    assert_eval_eq(
        "Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " Line[___]]",
        "{}", 0);
}

void test_plot3d_exclusion_style_custom_color(void) {
    /* When ExclusionStyle is given, its color directive appears in the prim
     * list before the ExclusionStyle Line[] segments. */
    assert_eval_eq(
        "Length[Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " RegionFunction -> Function[{x,y,z}, x^2 + y^2 < 4],"
        " ExclusionStyle -> RGBColor[1, 0.5, 0],"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " RGBColor[1, 0.5, 0]]]",
        "1", 0);
    /* Without ExclusionStyle the boundary color defaults to GrayLevel[0.35]. */
    assert_eval_eq(
        "Length[Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " RegionFunction -> Function[{x,y,z}, x^2 + y^2 < 4],"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " GrayLevel[0.35`]]]",
        "1", 0);
}

void test_plot3d_multi_surface_palette(void) {
    /* Two surfaces, one cell each (PlotPoints -> 2, MaxRecursion -> 0,
     * Mesh -> None): each surface is its own List scope holding one palette
     * colour directive + one Polygon[], in that order. */
    assert_eval_eq(
        "Length /@ Plot3D[{x + y, x - y}, {x, -1, 1}, {y, -1, 1}, Mesh -> None,"
        " PlotPoints -> 2, MaxRecursion -> 0][[1]]",
        "{2, 2}", 0);
    assert_eval_eq(
        "Head[Plot3D[{x + y, x - y}, {x, -1, 1}, {y, -1, 1}, Mesh -> None,"
        " PlotPoints -> 2, MaxRecursion -> 0][[1, 1, 1]]]",
        "RGBColor", 0);
    assert_eval_eq(
        "Head[Plot3D[{x + y, x - y}, {x, -1, 1}, {y, -1, 1}, Mesh -> None,"
        " PlotPoints -> 2, MaxRecursion -> 0][[1, 2, 1]]]",
        "RGBColor", 0);
}

void test_plot3d_polygon_vertices_are_3d(void) {
    /* Every Polygon[] vertex is a {x,y,z} triple, not {x,y} -- the one
     * structural difference from Plot's 2D Polygon usage (Filling). */
    assert_eval_eq(
        "Length[First[Cases[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 2,"
        " MaxRecursion -> 0, Mesh -> None][[1]], _Polygon]][[1, 1]]]",
        "3", 0);
}

void test_plot3d_clipped_polygon_vertices_are_3d(void) {
    /* Clipped boundary cell polygons also use {x,y,z} triples (not {x,y}).
     * Check the first polygon (which, for this test, is a boundary cell). */
    assert_eval_eq(
        "Length[First[Cases[Plot3D[x + y, {x, -2, 2}, {y, -2, 2},"
        " RegionFunction -> Function[{x,y,z}, x^2 + y^2 < 4],"
        " PlotPoints -> 5, MaxRecursion -> 0, Mesh -> None][[1]],"
        " Polygon[___]]][[1]][[1]]]",
        "3", 0);
}

void test_plot3d_region_function_2arg_form(void) {
    /* Plot's 2-arg RegionFunction f[x,y] is accepted by Plot3D via the
     * eval_region3 fallback path. */
    assert_eval_eq(
        "Head[Plot3D[x + y, {x, 0, 2}, {y, 0, 2},"
        " RegionFunction -> Function[{x, y}, x + y < 3],"
        " PlotPoints -> 3, MaxRecursion -> 0, Mesh -> None]]",
        "Graphics3D", 0);
}

void test_plot3d_plot_range_stored_in_options(void) {
    /* PlotRange -> {zmin, zmax} is accepted and stored resolved over the x
     * and y domain (issues #197, #208). */
    assert_eval_eq(
        "First[Cases[Plot3D[x + y, {x, -1, 1}, {y, -1, 1},"
        " PlotRange -> {-1, 1}], (PlotRange -> v_) -> v]]",
        "{{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}}", 0);
}

void test_plot3d_plot_label_stored_in_options(void) {
    assert_eval_eq(
        "First[Cases[Plot3D[x + y, {x, -1, 1}, {y, -1, 1},"
        " PlotLabel -> \"My Surface\"], (PlotLabel -> v_) -> v]]",
        "\"My Surface\"", 0);
}

/* Count non-overlapping occurrences of `needle` in `hay`. */
static int count_substr(const char* hay, const char* needle) {
    int c = 0; size_t nl = strlen(needle);
    for (const char* p = strstr(hay, needle); p; p = strstr(p + nl, needle)) c++;
    return c;
}

/* Regression: the payload must be well-formed (balanced brackets) and carry a
 * mesh3d trace. AND it must stay COMPACT: the whole surface is one mesh3d trace
 * (per-quad colour via facecolor) and the whole wireframe is one scatter3d
 * trace (segments joined by null). Previously each shaded quad and each grid
 * segment was its own trace — ~1,700 traces / ~300 KB for one plot, enough
 * separate WebGL objects to hang the notebook front end. */
void test_plot3d_plotly_json_is_well_formed(void) {
    struct Expr* g = evaluate(parse_expression(
        "Plot3D[Sin[x] Cos[y], {x, 0, 3}, {y, 0, 3}]"));
    if (!g) { printf("FAIL: Plot3D did not evaluate\n"); exit(1); }
    char* json = graphics3d_to_plotly_json(g);
    if (!json) { printf("FAIL: graphics3d_to_plotly_json returned NULL\n"); expr_free(g); exit(1); }
    if (json_brackets_balanced(json) != 0) {
        printf("FAIL: mesh3d Plotly JSON has unbalanced brackets (malformed)\n");
        exit(1);
    }
    int n_mesh = count_substr(json, "\"type\":\"mesh3d\"");
    int n_scatter = count_substr(json, "\"type\":\"scatter3d\"");
    if (n_mesh != 1) {
        printf("FAIL: expected exactly 1 mesh3d trace, got %d\n", n_mesh);
        exit(1);
    }
    if (n_scatter > 1) {
        printf("FAIL: wireframe not combined — %d scatter3d traces (want <=1)\n", n_scatter);
        exit(1);
    }
    if (!strstr(json, "\"facecolor\":")) {
        printf("FAIL: mesh3d trace carries no facecolor (per-quad shading lost)\n");
        exit(1);
    }
    free(json);
    expr_free(g);
    printf("test_plot3d_plotly_json_is_well_formed passed\n");
}

void test_plot3d_real_boundary(void) {
    /* A sampled unit cap has a finite rim between the grid lines. */
    assert_eval_eq(
        "Min[Cases[Plot3D[Sqrt[1-x^2-y^2], {x,-1,1}, {y,-1,1},"
        " PlotPoints->8, MaxRecursion->0, Mesh->None][[1]],"
        " {a_Real,b_Real,c_Real}:>c,Infinity]] < 0.000001", "True", 0);
    /* One, two and three retained corners give a triangle, quad and pentagon. */
    assert_eval_eq(
        "Cases[Plot3D[Sqrt[1/2-x-y],{x,0,1},{y,0,1},PlotPoints->2,"
        " MaxRecursion->0,Mesh->None][[1]],Polygon[p_]:>Length[p]]","{3}",0);
    assert_eval_eq(
        "Cases[Plot3D[Sqrt[1/2-x],{x,0,1},{y,0,1},PlotPoints->2,"
        " MaxRecursion->0,Mesh->None][[1]],Polygon[p_]:>Length[p]]","{4}",0);
    assert_eval_eq(
        "Cases[Plot3D[Sqrt[3/2-x-y],{x,0,1},{y,0,1},PlotPoints->2,"
        " MaxRecursion->0,Mesh->None][[1]],Polygon[p_]:>Length[p]]","{5}",0);
    /* An isolated invalid sample at a pole must still break both cells. */
    assert_eval_eq(
        "Cases[Plot3D[1/x,{x,-1,1},{y,0,1},PlotPoints->3,"
        " MaxRecursion->0,Mesh->None][[1]],_Polygon]","{}",0);
}

void test_plot3d_real_boundary_scopes(void) {
    /* The cut and its style stay in the first body. RegionFunction -> None
     * leaves the finite domain intact and adds no perimeter to the plane. */
    assert_eval_eq(
        "g = Plot3D[{Sqrt[3/4-x], y}, {x,0,1}, {y,0,1},"
        " PlotPoints->3, MaxRecursion->0, Mesh->None, RegionFunction->None,"
        " PlotStyle->{Red,Blue}, BoundaryStyle->RGBColor[1,0.5,0]];"
        " {Length[g[[1]]], Count[g[[1,1]], _Line], Count[g[[1,2]], _Line],"
        " Count[g[[1,2]], _Polygon], FreeQ[g[[1,2]], RGBColor[1,0.5,0]]}",
        "{2, 2, 0, 4, True}", 0);
}

void test_plot3d_real_boundary_style_and_mesh(void) {
    /* Mesh -> All through y = 1/2 reaches x = 3/4, not the last complete row. */
    assert_eval_eq(
        "Max[Cases[Cases[Plot3D[Sqrt[3/4-x], {x,0,1}, {y,0,1},"
        " PlotPoints->3, MaxRecursion->0, Mesh->All, BoundaryStyle->None][[1]],"
        " _Line], {a_Real,b_Real,c_Real}:>a,Infinity]] > 0.74", "True", 0);
    /* One segment on each cut cell and no mesh lines. */
    assert_eval_eq(
        "Length[Cases[Plot3D[Sqrt[3/4-x], {x,0,1}, {y,0,1},"
        " PlotPoints->3, MaxRecursion->0, Mesh->None][[1]], _Line]]", "2", 0);
    assert_eval_eq(
        "Cases[Plot3D[Sqrt[3/4-x], {x,0,1}, {y,0,1},"
        " PlotPoints->3, MaxRecursion->0, Mesh->None, BoundaryStyle->None][[1]],"
        " _Line]", "{}", 0);
    assert_eval_eq(
        "Length[Cases[Plot3D[Sqrt[3/4-x], {x,0,1}, {y,0,1},"
        " PlotPoints->3, MaxRecursion->0, Mesh->None,"
        " BoundaryStyle->RGBColor[1,0.5,0]][[1]], _Line]]", "2", 0);
    assert_eval_eq(
        "Length[Cases[Plot3D[Sqrt[3/4-x], {x,0,1}, {y,0,1},"
        " PlotPoints->3, MaxRecursion->0, Mesh->None,"
        " BoundaryStyle->RGBColor[1,0.5,0]][[1]], RGBColor[1,0.5,0]]]", "1", 0);
    assert_eval_eq(
        "Cases[Plot3D[x+y, {x,0,1}, {y,0,1}, RegionFunction->Function[{x,y,z},x<0.7],"
        " PlotPoints->3, MaxRecursion->0, Mesh->None, BoundaryStyle->None][[1]],"
        " _Line]", "{}", 0);
    /* A divergent real branch next to an open interval is not a finite rim. */
    assert_eval_eq(
        "Cases[Plot3D[1/Sqrt[x],{x,-1,1},{y,0,1},PlotPoints->2,"
        " MaxRecursion->0,Mesh->None][[1]],_Polygon]","{}",0);
}

void test_plot3d_independent_line_styles(void) {
    /* A transparent region highlights just its rim. The face directive
     * must stop before the line, whose own opacity still applies. */
    assert_eval_eq(
        "g = Plot3D[x+y, {x,0,1}, {y,0,1}, PlotPoints->3, MaxRecursion->0,"
        " RegionFunction->Function[{x,y,z},x<0.7], Mesh->False,"
        " PlotStyle->{Red,Opacity[0]}, BoundaryStyle->Directive[Red,Thickness[0.025]]];"
        " {Length[g[[1]]], FreeQ[g[[1,1]],_Line], FreeQ[g[[1,1]],Opacity[0]],"
        " FreeQ[g[[1,2]],_Opacity], FreeQ[g[[1,2]],_Line],"
        " FreeQ[g[[1,2]],Thickness[0.025]]}", "{2, True, False, True, False, False}", 0);
    /* Three sibling scopes. A mesh's opacity must also stop at its end. */
    assert_eval_eq(
        "g = Plot3D[Sqrt[3/4-x], {x,0,1}, {y,0,1}, PlotPoints->3, MaxRecursion->0,"
        " PlotStyle->Opacity[0.5], Mesh->All, MeshStyle->Directive[Blue,Opacity[0]],"
        " BoundaryStyle->Directive[Red,Opacity[0.25]]];"
        " {Length[g[[1]]], Cases[g[[1]],_Opacity,Infinity],"
        " FreeQ[g[[1,1]],_Line], FreeQ[g[[1,2]],_Line], Count[g[[1,3]],_Line]}",
        "{3, {Opacity[0.5], Opacity[0], Opacity[0.25]}, True, False, 2}", 0);
    /* Default cut, with the second body still in its own outer list. */
    assert_eval_eq(
        "g = Plot3D[{Sqrt[3/4-x],y}, {x,0,1}, {y,0,1}, PlotPoints->3, MaxRecursion->0,"
        " PlotStyle->{Opacity[0],Blue}, Mesh->None];"
        " {Length[g[[1]]], Count[g[[1,1,2]],_Line], FreeQ[g[[1,1,2]],_Opacity],"
        " Count[g[[1,2]],_Polygon], FreeQ[g[[1,2]],_Opacity]}",
        "{2, 2, True, 4, True}", 0);
    /* With no explicit boundary, the region's ExclusionStyle is independent. */
    assert_eval_eq(
        "g = Plot3D[x+y, {x,0,1}, {y,0,1}, PlotPoints->3, MaxRecursion->0,"
        " RegionFunction->Function[{x,y,z},x<0.7], Mesh->All,"
        " PlotStyle->Opacity[0], ExclusionStyle->Red];"
        " {FreeQ[g[[1,2]],_Opacity], FreeQ[g[[1,2]],_Line],"
        " FreeQ[g[[1,3]],_Opacity], FreeQ[g[[1,3]],Red], FreeQ[g[[1,3]],_Line]}",
        "{True, False, True, False, False}", 0);
    /* A plain Hue keeps the flat form, while a colour with alpha needs a scope. */
    assert_eval_eq(
        "g = Plot3D[Sqrt[3/4-x], {x,0,1}, {y,0,1}, PlotPoints->3, MaxRecursion->0,"
        " PlotStyle->Hue[0.1], Mesh->None]; Count[g[[1]],_Line]", "2", 0);
    assert_eval_eq(
        "g = Plot3D[Sqrt[3/4-x], {x,0,1}, {y,0,1}, PlotPoints->3, MaxRecursion->0,"
        " PlotStyle->RGBColor[1,0,0,0], Mesh->None]; Count[g[[1,2]],_Line]", "2", 0);
    assert_eval_leak_free("Plot3D[x+y,{x,0,1},{y,0,1},PlotPoints->3,PlotStyle->Opacity[0],"
                          "RegionFunction->Function[{x,y,z},x<0.7],Mesh->All,ExclusionStyle->Red]");
}

void test_plot3d_cut_unwind(void) {
    /* First bisection point at x=1/4, never an initial grid sample.
     * An earlier surface has already emitted primitives. */
    assert_eval_eq(
        "Block[{x=31,y=37,hits=0},"
        " {Catch[Plot3D[{x+y,If[x==1/4,hits=hits+1;Throw[777],Sqrt[x-0.23]]},"
        " {x,-1,1},{y,-1,1},PlotPoints->5,MaxRecursion->0]],hits,x,y}]",
        "{777, 1, 31, 37}", 0);
    assert_eval_eq(
        "Catch[Plot3D[If[x==1/4,Throw[779,tag],Sqrt[x-0.23]],"
        " {x,-1,1},{y,-1,1},PlotPoints->5,MaxRecursion->0],tag]", "779", 0);
    assert_eval_eq(
        "Catch[Plot3D[Sqrt[x-0.23],{x,-1,1},{y,-1,1},PlotPoints->5,MaxRecursion->0,"
        " RegionFunction->Function[{u,v,w},If[u==1/4,Throw[778],True]]]]", "778", 0);
}

void test_plot3d_grid_rim(void) {
    /* Two points on a grid edge form a rim only beside a retained face. */
    assert_eval_eq(
        "Length[Cases[Plot3D[Sqrt[x],{x,-1,1},{y,-1,1},PlotPoints->5,"
        " MaxRecursion->0,Mesh->None,BoundaryStyle->Red][[1]],_Line]]", "4", 0);
    assert_eval_eq(
        "Length[Cases[Plot3D[Sqrt[-y],{x,-1,1},{y,-1,1},PlotPoints->5,"
        " MaxRecursion->0,Mesh->None,BoundaryStyle->Red][[1]],_Line]]", "4", 0);
    assert_eval_eq(
        "Plot3D[Sqrt[-x^2],{x,-1,1},{y,-1,1},PlotPoints->5,"
        " MaxRecursion->0,Mesh->None][[1]]", "{}", 0);
    /* Four segments per vertical side and two per horizontal side,
     * including the two short pieces from the cut to the next grid line. */
    assert_eval_eq(
        "Count[Plot3D[x+y,{x,-1,1},{y,-1,1},PlotPoints->5,MaxRecursion->0,"
        " RegionFunction->Function[{u,v,w},u>=0],Mesh->None][[1]],_Line]", "12", 0);
    assert_eval_eq(
        "Count[Plot3D[x+y,{x,-1,1},{y,-1,1},PlotPoints->5,MaxRecursion->0,"
        " RegionFunction->Function[{u,v,w},u>0.12],Mesh->None][[1]],_Line]", "12", 0);
}

void test_plot3d_corner_contact(void) {
    assert_eval_eq(
        "Plot3D[Sqrt[x+y-2],{x,-1,1},{y,-1,1},PlotPoints->5,"
        " MaxRecursion->0,Mesh->None,BoundaryStyle->Red][[1]]", "{}", 0);
    assert_eval_eq(
        "Count[Plot3D[Sqrt[x y],{x,-1,1},{y,-1,1},PlotPoints->5,"
        " MaxRecursion->0,Mesh->None][[1]],_Polygon]", "8", 0);
    assert_eval_eq(
        "Count[Plot3D[Sqrt[x+y],{x,-1,1},{y,-1,1},PlotPoints->5,"
        " MaxRecursion->0,Mesh->None][[1]],_Polygon]", "10", 0);
}

void test_plot3d_slow_root_and_noise_rims(void) {
    /* A root of any order p >= 0.1 is a finite rim: the height settles at
     * the cut, its differences shrinking by 2^(-10p) per probe. Exponents
     * 1/4 and 1/8 used to read as poles and lose the equator band. */
    for (int k = 0; k < 4; k++) {
        static const char* e[] = { "1/2", "1/3", "1/4", "1/8" };
        char buf[512];
        snprintf(buf, sizeof buf,
            "Count[Plot3D[(1-x^2-y^2)^(%s), {x,-1,1}, {y,-1,1}, PlotPoints->20,"
            " MaxRecursion->0, Mesh->None], _Polygon, Infinity]", e[k]);
        assert_eval_eq(buf, "313", 0);
    }
    /* A surface that is zero up to rounding noise keeps its region rim. */
    assert_eval_eq(
        "Count[Plot3D[Sin[x]^2+Cos[x]^2-1, {x,-1,1}, {y,-1,1},"
        " RegionFunction->Function[{x,y,z}, x^2+y^2<1], PlotPoints->20,"
        " MaxRecursion->0, Mesh->None], _Polygon, Infinity]", "313", 0);
    /* Logarithmic and power poles at the domain edge still stop short. */
    assert_eval_eq(
        "Max[Abs[Flatten[Cases[Plot3D[Log[1-x^2-y^2], {x,-1,1}, {y,-1,1},"
        " PlotPoints->20, MaxRecursion->0], Polygon[v_]:>v[[All,3]], Infinity]]]] < 4",
        "True", 0);
    assert_eval_eq(
        "Max[Abs[Flatten[Cases[Plot3D[1/Sqrt[1-x^2-y^2], {x,-1,1}, {y,-1,1},"
        " PlotPoints->20, MaxRecursion->0], Polygon[v_]:>v[[All,3]], Infinity]]]] < 5",
        "True", 0);
}

void test_plot3d_saddle_cell_splits(void) {
    /* The centre cell of Sqrt[x y] keeps two diagonal corners. The domain
     * does not join them, so the cell is two triangles, not a hexagon over
     * the quadrants where x y < 0; the rim does not cross them either. */
    assert_eval_eq(
        "g = Plot3D[Sqrt[x y], {x,-1,1}, {y,-1,1}, PlotPoints->4, MaxRecursion->0];"
        " {Max[Cases[g, Polygon[v_]:>Length[v], Infinity]],"
        "  Count[Mean /@ Cases[g, Polygon[v_]:>v[[All,;;2]], Infinity], {a_,b_} /; a b < 0],"
        "  Count[Mean /@ Cases[g, Line[v_] /; Length[v]==2 :> v[[All,;;2]], Infinity],"
        "        {a_,b_} /; a b < -10^-6]}", "{4, 0, 0}", 0);
    /* Domain joined across the middle, with disks cut out around (1,0)
     * and (0,1): one hexagon, not two triangles. */
    assert_eval_eq(
        "Cases[Plot3D[Sqrt[((x-1)^2+y^2-1/4)(x^2+(y-1)^2-1/4)], {x,0,1}, {y,0,1},"
        " PlotPoints->2, MaxRecursion->0, Mesh->None], Polygon[v_]:>Length[v], Infinity]",
        "{6}", 0);
}

void test_plot3d_automatic_range_trims_poles(void) {
    /* An automatic vertical range trims the spike of a pole, as Plot does:
     * x^2/(1 - x^2 - y^2) on {-2, 2}^2 was {-176.6, 9604} (the sample
     * nearest the circle), now the surface around it. */
    assert_eval_eq(
        "pr = First[Cases[Plot3D[x^2/(1 - x^2 - y^2), {x, -2, 2}, {y, -2, 2}],"
        " (PlotRange -> v_) -> v]]; {Length[pr], -20 < pr[[3, 1]] < -5, 5 < pr[[3, 2]] < 20}",
        "{3, True, True}", 0);
    assert_eval_eq(
        "pr = First[Cases[Plot3D[1/(x - y), {x, -10, 10}, {y, -10, 10}],"
        " (PlotRange -> v_) -> v]]; Max[Abs[pr[[3]]]] < 5", "True", 0);
    /* The cells across the pole are left out: no face joins the two sides. */
    assert_eval_eq(
        "g = Plot3D[1/(x - y), {x, -1, 1}, {y, -1, 1}, Mesh -> None];"
        " Count[Cases[g, Polygon[v_] :> v[[All, 3]], Infinity], z_ /; Min[z] < -1 && Max[z] > 1]",
        "0", 0);
    /* No pole: a surface that only rises, a narrow peak and a plain bowl keep
     * their full extent and store no range. */
    assert_eval_eq(
        "Cases[Plot3D[#, {x, -2, 2}, {y, -2, 2}], (PlotRange -> v_) -> v] & /@"
        " {E^(3 x) + 0 y, Exp[-100 (x^2 + y^2)], x^2 + y^2, 1/(1/10 + x^2 + y^2)}",
        "{{}, {}, {}, {}}", 0);
    /* An explicit range is the user's. */
    assert_eval_eq(
        "First[Cases[Plot3D[x^2/(1 - x^2 - y^2), {x, -2, 2}, {y, -2, 2}, PlotRange -> All],"
        " (PlotRange -> v_) -> v]]", "All", 0);
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_plot3d_cut_unwind);
    TEST(test_plot3d_slow_root_and_noise_rims);
    TEST(test_plot3d_saddle_cell_splits);
    TEST(test_plot3d_grid_rim);
    TEST(test_plot3d_corner_contact);
    TEST(test_plot3d_independent_line_styles);
    TEST(test_plot3d_real_boundary);
    TEST(test_plot3d_real_boundary_style_and_mesh);
    TEST(test_plot3d_real_boundary_scopes);
    TEST(test_plot3d_returns_graphics3d_head);
    TEST(test_plot3d_invalid_args_stay_unevaluated);
    TEST(test_plot3d_honors_plot_points_and_max_recursion);
    TEST(test_plot3d_mesh_default_and_toggle);
    TEST(test_plot3d_mesh_interior_only);
    TEST(test_plot3d_color_function_rainbow);
    TEST(test_plot3d_color_function_custom_3arg);
    TEST(test_plot3d_plot_style_and_axes_defaults);
    TEST(test_plot3d_plot_style_list);
    TEST(test_plot3d_region_function_filters_cells);
    TEST(test_plot3d_boundary_clipping_polygon_count);
    TEST(test_plot3d_boundary_clipping_triangle_cells);
    TEST(test_plot3d_exclusion_style_smooth_lines);
    TEST(test_plot3d_exclusion_style_custom_color);
    TEST(test_plot3d_multi_surface_palette);
    TEST(test_plot3d_polygon_vertices_are_3d);
    TEST(test_plot3d_clipped_polygon_vertices_are_3d);
    TEST(test_plot3d_region_function_2arg_form);
    TEST(test_plot3d_plot_range_stored_in_options);
    TEST(test_plot3d_plot_label_stored_in_options);
    TEST(test_plot3d_automatic_range_trims_poles);
    TEST(test_plot3d_plotly_json_is_well_formed);

    printf("All Plot3D tests passed!\n");
    symtab_clear();
    return 0;
}
