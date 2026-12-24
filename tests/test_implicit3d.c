/* Tests for ContourPlot3D[] and RegionPlot3D[] (src/graphics/implicit3d.c):
 * the level surfaces and solids they build, checked structurally -- polygon
 * and line counts, closedness and orientation of the surface, the volume it
 * encloses -- never by pixels. MATHILDA_NO_GRAPHICS_WINDOW keeps the suite
 * headless. */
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

static void define(const char* src) {
    Expr* e = parse_expression(src);
    if (!e) { fprintf(stderr, "FAIL: does not parse: %s\n", src); abort(); }
    expr_free(evaluate(e));
    expr_free(e);
}

/* Helpers in the language itself, defined once:
 *   polys[g]    the vertex lists of g's polygons;
 *   closedQ[g]  every directed edge occurs once and its reverse once, i.e.
 *               the faces close up and agree on their orientation;
 *   vol[g]      the volume enclosed by the faces (divergence theorem over a
 *               fan of each polygon): positive when every face is oriented
 *               toward the outside, the high side of the field;
 *   flat[g]     the number of polygons without area;
 *   rlines[g]   the number of boundary-outline lines. */
static void define_helpers(void) {
    define("polys[g_] := Cases[g, Polygon[p_] :> p, Infinity]");
    define("iedges[g_] := Flatten[Table[Table[{p[[i]], p[[Mod[i, Length[p]] + 1]]}, "
           "{i, Length[p]}], {p, polys[g]}], 1]");
    define("closedQ[g_] := Module[{e = iedges[g]}, Length[e] > 0 && DuplicateFreeQ[e] && "
           "Sort[e] === Sort[Reverse /@ e]]");
    define("vol[g_] := Total[Table[Sum[p[[1]] . Cross[p[[i]], p[[i + 1]]], "
           "{i, 2, Length[p] - 1}], {p, polys[g]}]]/6");
    define("newell[p_] := Total[Table[Cross[p[[i]], p[[Mod[i, Length[p]] + 1]]], {i, Length[p]}]]/2");
    define("flat[g_] := Count[polys[g], p_ /; Norm[newell[p]] < 10^-12]");
    define("npoly[g_] := Count[g, _Polygon, Infinity]");
}

/* 1. A body held in a symbol is classified by its value. */
void test_held_body(void) {
    define("eq = x^2 + y^2 + z^2 == 0.64; pr = x^2 + y^2 + z^2 < 0.64");
    assert_eval_eq("n0 = npoly[ContourPlot3D[Evaluate[eq], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 7, Mesh -> None]]; n0 > 0", "True", 0);
    assert_eval_eq("npoly[ContourPlot3D[eq, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 7, Mesh -> None]] == n0", "True", 0);
    assert_eval_eq("npoly[ContourPlot3D[{eq}, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 7, Mesh -> None]] == n0", "True", 0);
    assert_eval_eq("npoly[RegionPlot3D[pr, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 7, Mesh -> None]] == "
                   "npoly[RegionPlot3D[Evaluate[pr], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 7, Mesh -> None]]", "True", 0);
    /* A global value of an iterator does not leak into the held body. */
    assert_eval_eq("x = 3; r = npoly[ContourPlot3D[eq, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 7, Mesh -> None]] == n0; {r, x}", "{True, 3}", 0);
    define("Clear[x, eq, pr, n0, r]");
}

/* 2. And/Or keep their short-circuit where a term is not real, and the
 * internal Min/Max translation prints no message. */
void test_short_circuit(void) {
    assert_eval_eq("g = Check[RegionPlot3D[x <= 0 || Sqrt[x] < 0.5, {x, -1, 1}, {y, -1, 1}, "
                   "{z, -1, 1}, PlotPoints -> 5, Mesh -> None], bad]; "
                   "{Head[g], Abs[vol[g] - 5] < 10^-9, closedQ[g]}", "{Graphics3D, True, True}", 0);
    assert_eval_eq("g = Check[RegionPlot3D[x > 0 && Log[x] < 0, {x, -1, 1}, {y, -1, 1}, "
                   "{z, -1, 1}, PlotPoints -> 5, Mesh -> None], bad]; "
                   "{Head[g], Abs[vol[g] - 4] < 10^-9}", "{Graphics3D, True}", 0);
    define("Clear[g]");
}

/* 3. Infinite and overflowing values classify their node by sign. */
void test_infinite_values(void) {
    assert_eval_eq("Abs[vol[RegionPlot3D[x < Infinity, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 3, Mesh -> None]] - 8] < 10^-9", "True", 0);
    assert_eval_eq("Abs[vol[RegionPlot3D[-Infinity < x, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 3, Mesh -> None]] - 8] < 10^-9", "True", 0);
    assert_eval_eq("g = RegionPlot3D[Exp[1000 x] < 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 4, Mesh -> None]; {Abs[vol[g] - 4] < 10^-9, closedQ[g]}",
                   "{True, True}", 0);
    define("Clear[g]");
}

/* 4. The box outline does not depend on which wall the surface lies in. */
void test_boundary_wall_independent(void) {
    assert_eval_eq("Table[Count[ContourPlot3D[w, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 3, Mesh -> None, BoundaryStyle -> Red], _Line, Infinity], "
                   "{w, {x == -1, x == 1, y == -1, y == 1, z == -1, z == 1, z == 0}}]",
                   "{8, 8, 8, 8, 8, 8, 8}", 0);
    /* A plane on the high wall is drawn at all (the field is below the
     * level everywhere else). */
    assert_eval_eq("Table[npoly[ContourPlot3D[w, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 3, Mesh -> None]], {w, {x == -1, x == 1, -x == 1, 1 - x == 0}}]",
                   "{8, 8, 8, 8}", 0);
    /* A solid box: its twelve edges, each drawn once although two caps meet there. */
    assert_eval_eq("Count[RegionPlot3D[True, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 2, "
                   "Mesh -> None, BoundaryStyle -> Red], _Line, Infinity]", "12", 0);
}

/* 5. Sampling and extraction agree on the node coordinates. */
void test_last_node_exact(void) {
    assert_eval_eq("Table[Count[ContourPlot3D[Sqrt[0.3 - x] + z == 0.5, {x, 0, 0.3}, {y, 0, 1}, "
                   "{z, -1, 1}, PlotPoints -> {n, 3, 3}, Mesh -> None], "
                   "Polygon[p_] /; Max[p[[All, 1]]] > 0.29, Infinity], {n, {37, 38, 39}}]",
                   "{18, 18, 18}", 0);
}

/* 6. Faces are oriented toward the high side, none is degenerate, and the
 * surfaces close up. */
void test_orientation_and_closedness(void) {
    assert_eval_eq("g = RegionPlot3D[x^2 + y^2 + z^2 > 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 7, Mesh -> None]; {flat[g], closedQ[g], "
                   "Count[polys[g], p_ /; Max[Abs[Mean[p]]] < 0.999 && newell[p] . Mean[p] > 0]}",
                   "{0, True, 0}", 0);
    /* Sphere and ball: closed, outward, volume 4 Pi/3 0.8^3 to grid accuracy. */
    assert_eval_eq("g = ContourPlot3D[x^2 + y^2 + z^2 == 0.64, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 15, Mesh -> None]; {flat[g], closedQ[g], "
                   "Abs[vol[g]/(4 Pi/3 0.512) - 1] < 0.02}", "{0, True, True}", 0);
    assert_eval_eq("b = RegionPlot3D[x^2 + y^2 + z^2 < 0.64, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 15, Mesh -> None]; {closedQ[b], polys[b] === polys[g]}",
                   "{True, True}", 0);
    /* A ball clipped by the box is closed by its caps. */
    assert_eval_eq("g = RegionPlot3D[x^2 + y^2 + z^2 < 1.44, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 9, Mesh -> None]; {flat[g], closedQ[g], 6 < vol[g] < 8}",
                   "{0, True, True}", 0);
    /* Torus: 2 Pi^2 R r^2. */
    assert_eval_eq("g = RegionPlot3D[(Sqrt[x^2 + y^2] - 0.6)^2 + z^2 < 0.09, {x, -1, 1}, {y, -1, 1}, "
                   "{z, -0.5, 0.5}, PlotPoints -> 21, Mesh -> None]; {closedQ[g], "
                   "Abs[vol[g]/(2 Pi^2 0.6 0.09) - 1] < 0.03}", "{True, True}", 0);
    define("Clear[g, b]");
}

void test_predicates(void) {
    /* Inequality chains, two-sided and mixed. Where two bounds meet inside
     * the box (x = 0.5, y = -0.5 below) the tetrahedra chamfer the crease
     * by half a cell, as marching tetrahedra do: 2.75 of 3 at this grid. */
    assert_eval_eq("g = RegionPlot3D[-0.5 < x < 0.5, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 5, Mesh -> None]; {closedQ[g], Abs[vol[g] - 4] < 10^-9}",
                   "{True, True}", 0);
    assert_eval_eq("g = RegionPlot3D[-0.5 < x <= 0.5 < y + 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 5, Mesh -> None]; {closedQ[g], 2.7 < vol[g] <= 3}",
                   "{True, True}", 0);
    assert_eval_eq("g = RegionPlot3D[x < 0.5 && y >= -0.5 || z > 0.5, {x, -1, 1}, {y, -1, 1}, "
                   "{z, -1, 1}, PlotPoints -> 5, Mesh -> None]; {closedQ[g], 5 < vol[g] <= 5.375}",
                   "{True, True}", 0);
    /* Excluding a plane removes no volume, even where samples lie on it;
     * an equation bounds none. */
    assert_eval_eq("Table[Abs[vol[RegionPlot3D[x != 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> n, Mesh -> None]] - 8] < 10^-9, {n, {4, 5}}]", "{True, True}", 0);
    assert_eval_eq("Abs[vol[RegionPlot3D[!(x == 0), {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 5, Mesh -> None]] - 8] < 10^-9", "True", 0);
    assert_eval_eq("npoly[RegionPlot3D[x == 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 5]]",
                   "0", 0);
    assert_eval_eq("npoly[RegionPlot3D[x == 0 && y < 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 5]]", "0", 0);
    define("Clear[g]");
}

void test_scalar_fields(void) {
    /* Default: three levels, one styled group each. */
    assert_eval_eq("Length[Cases[ContourPlot3D[x^2 + y^2 + z^2, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 9, Mesh -> None], {___, _Polygon, ___}, Infinity]]", "3", 0);
    assert_eval_eq("Length[Cases[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                   "PlotPoints -> 5, Mesh -> None, Contours -> 5], {___, _Polygon, ___}, Infinity]]",
                   "5", 0);
    /* A constant field has no surface, and is no error. */
    assert_eval_eq("g = ContourPlot3D[3, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 4]; "
                   "{Head[g], npoly[g]}", "{Graphics3D, 0}", 0);
    assert_eval_eq("npoly[ContourPlot3D[0 == 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 4]]",
                   "0", 0);
    define("Clear[g]");
}

/* 7. Option values. */
void test_options(void) {
    assert_eval_eq("Quiet[Check[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 3, "
                   "Contours -> -2], bad, ContourPlot3D::ctrs]]", "bad", 0);
    assert_eval_eq("Quiet[Check[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 3, "
                   "Contours -> {a}], bad, ContourPlot3D::ctrs]]", "bad", 0);
    /* The valid levels of a list are still drawn; a bad value keeps the default. */
    assert_eval_eq("Quiet[npoly[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 3, "
                   "Mesh -> None, Contours -> {a, 0.5}]]] == npoly[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, "
                   "{z, -1, 1}, PlotPoints -> 3, Mesh -> None, Contours -> {0.5}]] > 0", "True", 0);
    assert_eval_eq("Quiet[npoly[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 5, "
                   "Mesh -> None, Contours -> -2]]] == npoly[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, "
                   "{z, -1, 1}, PlotPoints -> 5, Mesh -> None]] > 0", "True", 0);
    assert_eval_eq("Check[npoly[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 3, "
                   "Contours -> None]], bad]", "0", 0);
    /* RegionFunction -> None is no restriction, here and in Plot3D. */
    assert_eval_eq("npoly[ContourPlot3D[z == 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 3, "
                   "Mesh -> None, RegionFunction -> None]]", "8", 0);
    assert_eval_eq("npoly[RegionPlot3D[True, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 2, "
                   "RegionFunction -> None]]", "12", 0);
    assert_eval_eq("npoly[Plot3D[x y, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 3, MaxRecursion -> 0, "
                   "Mesh -> None, RegionFunction -> None]]", "4", 0);
    /* Attributes and malformed ranges. */
    assert_eval_eq("{Attributes[ContourPlot3D], Attributes[RegionPlot3D]}",
                   "{{HoldAll, Protected}, {HoldAll, Protected}}", 0);
    assert_eval_eq("Quiet[Check[ContourPlot3D[z == 0, {x, 0}, {y, 0, 1}, {z, 0, 1}], bad, "
                   "ContourPlot3D::pllim]]", "bad", 0);
    assert_eval_eq("Quiet[Check[RegionPlot3D[z < 0, {x, 0, 1}, {y, 0, 1}, z], bad, "
                   "RegionPlot3D::pllim]]", "bad", 0);
}

void test_show_composition(void) {
    assert_eval_eq("g = ContourPlot3D[z == 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 3]; "
                   "s = Show[g, Graphics3D[Arrow[{{0, 0, 0}, {1, 1, 1}}]]]; "
                   "{Head[s], Count[s, _Arrow, Infinity], npoly[s]}", "{Graphics3D, 1, 8}", 0);
    define("Clear[g, s]");
}

void test_leaks(void) {
    assert_eval_leak_free("RegionPlot3D[x <= 0 || Sqrt[x] < 0.5, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, "
                          "PlotPoints -> 4]");
    assert_eval_leak_free("Quiet[ContourPlot3D[z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 3, "
                          "Contours -> {a, 0.5}, BoundaryStyle -> Red]]");
    assert_eval_leak_free("Quiet[ContourPlot3D[z == 0, {x, 0}, {y, 0, 1}, {z, 0, 1}]]");
}

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();
    define_helpers();

    TEST(test_held_body);
    TEST(test_short_circuit);
    TEST(test_infinite_values);
    TEST(test_boundary_wall_independent);
    TEST(test_last_node_exact);
    TEST(test_orientation_and_closedness);
    TEST(test_predicates);
    TEST(test_scalar_fields);
    TEST(test_options);
    TEST(test_show_composition);
    TEST(test_leaks);

    printf("All ContourPlot3D/RegionPlot3D tests passed!\n");
    symtab_clear();
    return 0;
}
