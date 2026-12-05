/* Tests for NIntegrate over regions: NIntegrate[f, {x, y, ...} ∈ reg]
 * (src/numerical_calculus/nint_region.c).
 *
 * Every region family is integrated with a constant (the measure, checked
 * against the closed form and, where RegionMeasure knows the region, against
 * RegionMeasure), a polynomial (closed form) and a smooth transcendental
 * integrand (references from mpmath at 30 digits, or a closed form).  Also:
 * off-centre / scaled / rotated regions, WorkingPrecision 30, curve and
 * surface integrals, Boolean combinations, boundaries, mixed region and
 * ordinary iterators, the rejection paths and their messages.
 *
 * Numbers are compared inside the language (relative error), as in
 * test_nint.c.
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

/* |input - expected| <= tol max(|expected|, 1), evaluated at full precision. */
static bool rel_close(const char* input, const char* expected, double tol) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{r = (%s), e = (%s)}, NumericQ[r] && "
             "N[Abs[r - e], 40] <= %.17g Max[N[Abs[e], 40], 1]]",
             input, expected, tol);
    char* s = eval_str(buf);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) {
        char b2[8192];
        snprintf(b2, sizeof b2, "InputForm[%s]", input);
        char* v = eval_str(b2);
        fprintf(stderr, "  rel_close FAIL: %s = %s, want %s (tol %g)\n", input, v, expected, tol);
        free(v);
    }
    free(s);
    return ok;
}

#define ASSERT_REL(input, expected, tol)                                     \
    ASSERT_MSG(rel_close((input), (expected), (tol)),                        \
               "%s ~= %s (rel tol %g)", (input), (expected), (tol))

#define ASSERT_EQ_STR(input, expected)                                       \
    do {                                                                     \
        char* _s = eval_str(input);                                          \
        ASSERT_MSG(strcmp(_s, (expected)) == 0, "%s => %s (want %s)",        \
                   (input), _s, (expected));                                 \
        free(_s);                                                            \
    } while (0)

/* The call stays unevaluated and emits NIntegrate::tag (seen by Check). */
static void expect_message(const char* call, const char* tag) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{r}, {Check[r = %s; ok, failed, NIntegrate::%s], "
             "Head[Quiet[r]] === NIntegrate}]", call, tag);
    char* s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "{failed, True}") == 0, "%s: want NIntegrate::%s and unevaluated, got %s",
               call, tag, s);
    free(s);
}

/* ---------------------------------------------------------------------- */

/* The review battery's region cases (R01-R23, H11-H16, H24, H25). */
static void test_battery_cases(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[1, Element[{x, y}, Disk[]]]", "Pi", t);
    ASSERT_REL("NIntegrate[x^2, Element[{x, y}, Disk[]]]", "Pi/4", t);
    ASSERT_REL("NIntegrate[1, Element[{x, y, z}, Ball[]]]", "4 Pi/3", t);
    ASSERT_REL("NIntegrate[x, Element[{x, y}, Triangle[{{0, 0}, {1, 0}, {0, 1}}]]]", "1/6", t);
    ASSERT_REL("NIntegrate[1, Element[{x, y}, ImplicitRegion[x^2 + y^2 <= 1 && x >= 0, {x, y}]]]", "Pi/2", t);
    ASSERT_REL("NIntegrate[x y, Element[{x, y}, Rectangle[{0, 0}, {2, 3}]]]", "9", t);
    ASSERT_REL("NIntegrate[1, Element[{x, y}, Disk[{0, 0}, 2]]]", "4 Pi", t);
    ASSERT_REL("NIntegrate[x^2 + y^2, Element[{x, y}, Rectangle[]]]", "2/3", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Disk[{1, 1}, 1/2]]", "Pi/4", t);
    ASSERT_REL("NIntegrate[x^2 + y^2, {x, y} \\[Element] Disk[]]", "Pi/2", t);
    ASSERT_REL("NIntegrate[Exp[-x^2 - y^2], {x, y} \\[Element] Disk[]]", "Pi (1 - 1/E)", t);
    ASSERT_REL("NIntegrate[x^2, {x, y, z} \\[Element] Ball[]]", "4 Pi/15", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Ball[{0, 0, 0}, 2]]", "32 Pi/3", t);
    ASSERT_REL("NIntegrate[x y z, {x, y, z} \\[Element] Cuboid[{0, 0, 0}, {1, 2, 3}]]", "9/2", t);
    ASSERT_REL("NIntegrate[Exp[x + y + z], {x, y, z} \\[Element] Cuboid[]]", "(E - 1)^3", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Triangle[]]", "1/2", t);
    ASSERT_REL("NIntegrate[x y, {x, y} \\[Element] Triangle[{{0, 0}, {2, 0}, {0, 2}}]]", "2/3", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Simplex[{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}]]", "1/6", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 2}, {0, 1}}]]", "3", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] ImplicitRegion[x^2/4 + y^2 <= 1, {x, y}]]", "2 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] ImplicitRegion[1 <= x^2 + y^2 <= 4, {x, y}]]", "3 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Circle[]]", "2 Pi", t);
    ASSERT_REL("NIntegrate[x^2, {x, y} \\[Element] Circle[{0, 0}, 2]]", "8 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Sphere[]]", "4 Pi", t);
    ASSERT_REL("NIntegrate[z^2, {x, y, z} \\[Element] Sphere[]]", "4 Pi/3", t);
    ASSERT_REL("NIntegrate[x + y, {x, y} \\[Element] Line[{{0, 0}, {1, 1}}]]", "Sqrt[2]", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionUnion[Disk[{0, 0}], Disk[{3, 0}]]]", "2 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionIntersection[Disk[{0, 0}], Disk[{1, 0}]]]",
               "2 Pi/3 - Sqrt[3]/2", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] ParametricRegion[{r Cos[t], r Sin[t]}, {{r, 0, 1}, {t, 0, 2 Pi}}]]",
               "Pi", t);
    ASSERT_REL("NIntegrate[Exp[x + y], {x, y} \\[Element] Rectangle[{-1, -1}, {1, 1}]]", "(E - 1/E)^2", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Disk[{0, 0}, 1, {0, Pi}]]", "Pi/2", t);
}

static void test_disk_family(void) {
    const double t = 1e-9;
    /* off-centre, scaled: constant, polynomial, transcendental (mpmath) */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Disk[{1, 2}, 1/2]]", "Pi/4", t);
    ASSERT_REL("NIntegrate[(x - 1)^2, {x, y} \\[Element] Disk[{1, 2}, 1/2]]", "Pi/64", t);
    ASSERT_REL("NIntegrate[Exp[x] Cos[y], {x, y} \\[Element] Disk[{1, 2}, 1/2]]",
               "-0.888445845429743740511224974984", t);
    /* ellipse Disk[c, {a, b}]: area Pi a b, x^2 moment Pi a^3 b/4 */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Disk[{0, 0}, {2, 1}]]", "2 Pi", t);
    ASSERT_REL("NIntegrate[x^2, {x, y} \\[Element] Disk[{0, 0}, {2, 1}]]", "2 Pi", t);
    ASSERT_REL("NIntegrate[x^2, {x, y} \\[Element] Disk[{3, -1}, {2, 1}]]", "2 Pi + 9 2 Pi", t);
    /* sectors (circular and elliptical, the parametric angle), reversed and
     * over-wound angles */
    ASSERT_REL("NIntegrate[x y, {x, y} \\[Element] Disk[{0, 0}, 1, {0, Pi/2}]]", "1/8", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Disk[{0, 0}, 1, {Pi/2, 0}]]", "Pi/4", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Disk[{0, 0}, 1, {0, 7}]]", "Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Disk[{0, 0}, {2, 1}, {0, Pi}]]", "Pi", t);
    /* a centre singularity is a coordinate line of the polar map */
    ASSERT_REL("NIntegrate[1/Sqrt[x^2 + y^2], {x, y} \\[Element] Disk[]]", "2 Pi", t);
    /* Annulus: Annulus[] = Annulus[{0, 0}, {1/2, 1}] */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Annulus[]]", "3 Pi/4", t);
    ASSERT_REL("NIntegrate[x^2 + y^2, {x, y} \\[Element] Annulus[{0, 0}, {1, 2}]]", "15 Pi/2", t);
    ASSERT_REL("NIntegrate[Log[x^2 + y^2], {x, y} \\[Element] Annulus[{0, 0}, {1, 2}]]",
               "7.99591076165943732861758103606", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Annulus[{1, 1}, {1, 3}, {0, Pi/2}]]", "2 Pi", t);
}

static void test_ball_family(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[x^2 + y^2 + z^2, {x, y, z} \\[Element] Ball[]]", "4 Pi/5", t);
    ASSERT_REL("NIntegrate[Exp[-x^2 - y^2 - z^2], {x, y, z} \\[Element] Ball[]]",
               "2.38097971875233415207402945924", t);
    ASSERT_REL("NIntegrate[Cos[x] Exp[y], {x, y, z} \\[Element] Ball[{1, 0, 0}, 2]]",
               "18.105704051551713810038213472", t);
    ASSERT_REL("NIntegrate[z, {x, y, z} \\[Element] Ball[{1, 2, 3}, 1/2]]", "3 4 Pi/3 / 8", t);
    /* 1-D, 2-D and 4-D balls */
    ASSERT_REL("NIntegrate[1, x \\[Element] Ball[{0}, 1]]", "2", t);
    ASSERT_REL("NIntegrate[x^2, {x, y} \\[Element] Ball[{0, 0}, 1]]", "Pi/4", t);
    ASSERT_REL("NIntegrate[1, {a, b, c, d} \\[Element] Ball[{0, 0, 0, 0}, 1]]", "Pi^2/2", t);
    /* 4-D cubature of a non-constant integrand: ~9 digits (it warns accgl
     * at the default goal) */
    ASSERT_REL("Quiet[NIntegrate[a^2, {a, b, c, d} \\[Element] Ball[{0, 0, 0, 0}, 1]]]", "Pi^2/12", 1e-7);
    /* Ellipsoid with semi-axes {1, 2, 3}: volume 8 Pi, z^2 moment 4 Pi a b c c^2/15 */
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Ellipsoid[{0, 0, 0}, {1, 2, 3}]]", "8 Pi", t);
    ASSERT_REL("NIntegrate[z^2, {x, y, z} \\[Element] Ellipsoid[{0, 0, 0}, {1, 2, 3}]]",
               "45.23893421169302263386206", t);
}

static void test_boxes(void) {
    const double t = 1e-10;
    ASSERT_REL("NIntegrate[x + y, {x, y} \\[Element] Rectangle[{1, 2}]]", "4", t);
    ASSERT_REL("NIntegrate[x, {x, y} \\[Element] Rectangle[{2, 3}, {0, 0}]]", "6", t);
    ASSERT_REL("NIntegrate[Sin[x] Cos[y], {x, y} \\[Element] Rectangle[{0, 0}, {Pi, Pi/2}]]", "2", t);
    ASSERT_REL("NIntegrate[x y z, {x, y, z} \\[Element] Cuboid[{1, 1, 1}]]", "27/8", t);
    ASSERT_REL("NIntegrate[a b c d, {a, b, c, d} \\[Element] Cuboid[{0, 0, 0, 0}, {1, 1, 1, 2}]]", "1/4", t);
    ASSERT_REL("NIntegrate[x^2, x \\[Element] Interval[{0, 3}]]", "9", t);
    ASSERT_REL("NIntegrate[x^2, x \\[Element] Interval[{0, 1}, {2, 3}]]", "20/3", t);
    ASSERT_REL("NIntegrate[Exp[-x^2], x \\[Element] Interval[{0, Infinity}]]", "Sqrt[Pi]/2", t);
    ASSERT_REL("NIntegrate[1/(1 + x^2), x \\[Element] Interval[{-1, 1}]]", "Pi/2", t);
}

static void test_simplices(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Triangle[{{0, 0}, {2, 1}, {1, 3}}]]", "5/2", t);
    ASSERT_REL("NIntegrate[x^2 y, {x, y} \\[Element] Triangle[{{0, 0}, {2, 1}, {1, 3}}]]", "25/6", t);
    ASSERT_REL("NIntegrate[Sin[x + y], {x, y} \\[Element] Triangle[{{0, 0}, {2, 1}, {1, 3}}]]",
               "1.18120313256802235105037353949", t);
    /* clockwise vertices: same region */
    ASSERT_REL("NIntegrate[x^2 y, {x, y} \\[Element] Triangle[{{0, 0}, {1, 3}, {2, 1}}]]", "25/6", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Simplex[3]]", "1/6", t);
    ASSERT_REL("NIntegrate[1, {a, b, c, d} \\[Element] Simplex[4]]", "1/24", t);
    ASSERT_REL("NIntegrate[Exp[x + y + z], {x, y, z} \\[Element] "
               "Tetrahedron[{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}]]",
               "0.359140914229522617680143735676", t);
    ASSERT_REL("NIntegrate[x, {x, y, z} \\[Element] Tetrahedron[{{0, 0, 0}, {2, 0, 0}, {0, 2, 0}, {0, 0, 2}}]]",
               "2/3", t);
    /* lower-dimensional simplices: a triangle in 3-D (surface), a segment */
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Triangle[{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}]]",
               "Sqrt[3]/2", t);
    ASSERT_REL("NIntegrate[x, {x, y, z} \\[Element] Triangle[{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}]]",
               "Sqrt[3]/6", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Simplex[{{0, 0, 0}, {1, 2, 2}}]]", "3", t);
}

static void test_polygons(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[Exp[x y], {x, y} \\[Element] "
               "Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}]]",
               "6.04984086962642009185151299312", t);
    /* the non-convex L-shape clockwise */
    ASSERT_REL("NIntegrate[x, {x, y} \\[Element] "
               "Polygon[{{0, 2}, {1, 2}, {1, 1}, {2, 1}, {2, 0}, {0, 0}}]]", "2 + 1/2", t);
    /* a repeated closing vertex is ignored */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Polygon[{{0, 0}, {1, 0}, {1, 1}, {0, 1}, {0, 0}}]]", "1", t);
    /* a hole, and several polygons */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] "
               "Polygon[{{0, 0}, {4, 0}, {4, 4}, {0, 4}} -> {{{1, 1}, {2, 1}, {2, 2}, {1, 2}}}]]", "15", t);
    ASSERT_REL("NIntegrate[x, {x, y} \\[Element] "
               "Polygon[{{0, 0}, {4, 0}, {4, 4}, {0, 4}} -> {{{1, 1}, {2, 1}, {2, 2}, {1, 2}}}]]",
               "32 - 3/2", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] "
               "Polygon[{{{0, 0}, {1, 0}, {0, 1}}, {{2, 2}, {3, 2}, {3, 3}, {2, 3}}}]]", "3/2", t);
    /* a planar polygon in 3-D: a surface */
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Polygon[{{0, 0, 0}, {1, 0, 0}, {1, 1, 1}, {0, 1, 1}}]]",
               "Sqrt[2]", t);
    /* a star (strongly non-convex): area by the shoelace formula */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Polygon[{{0, 3}, {1, 1}, {3, 0}, {1, -1}, {0, -3}, "
               "{-1, -1}, {-3, 0}, {-1, 1}}]]", "12", t);
}

static void test_affine_trilinear(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[x, {x, y} \\[Element] Parallelogram[{0, 0}, {{2, 0}, {1, 1}}]]", "3", t);
    ASSERT_REL("NIntegrate[Exp[y], {x, y} \\[Element] Parallelogram[{0, 0}, {{2, 0}, {1, 1}}]]",
               "2 (E - 1)", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Parallelepiped[{0, 0, 0}, {{1, 0, 0}, {1, 1, 0}, {0, 0, 3}}]]",
               "3", t);
    ASSERT_REL("NIntegrate[z, {x, y, z} \\[Element] Parallelepiped[{0, 0, 0}, {{1, 0, 0}, {1, 1, 0}, {0, 0, 3}}]]",
               "9/2", t);
    /* a parallelogram in 3-D: a surface */
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Parallelogram[{0, 0, 0}, {{1, 0, 0}, {0, 1, 1}}]]",
               "Sqrt[2]", t);
    ASSERT_REL("NIntegrate[x y z, {x, y, z} \\[Element] Hexahedron[{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, "
               "{0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}]]", "1/8", t);
    /* a hexahedron that is a parallelepiped (sheared) */
    ASSERT_REL("NIntegrate[x, {x, y, z} \\[Element] Hexahedron[{{0, 0, 0}, {1, 0, 0}, {2, 1, 0}, "
               "{1, 1, 0}, {0, 0, 1}, {1, 0, 1}, {2, 1, 1}, {1, 1, 1}}]]",
               "NIntegrate[x, {x, y, z} \\[Element] Parallelepiped[{0, 0, 0}, {{1, 0, 0}, {1, 1, 0}, {0, 0, 1}}]]",
               t);
    /* a frustum-like hexahedron with planar faces: volume h/3 (A1 + A2 + Sqrt[A1 A2]) */
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Hexahedron[{{0, 0, 0}, {2, 0, 0}, {2, 2, 0}, "
               "{0, 2, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}]]", "7/3", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Prism[{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, "
               "{0, 0, 2}, {1, 0, 2}, {0, 1, 2}}]]", "1", t);
    ASSERT_REL("NIntegrate[z, {x, y, z} \\[Element] Prism[{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, "
               "{0, 0, 2}, {1, 0, 2}, {0, 1, 2}}]]", "1", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Pyramid[{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, "
               "{0, 1, 0}, {0, 0, 1}}]]", "1/3", t);
    ASSERT_REL("NIntegrate[z, {x, y, z} \\[Element] Pyramid[{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, "
               "{0, 1, 0}, {0, 0, 1}}]]", "1/12", t);
}

static void test_parametric(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[x^2 + y^2, {x, y} \\[Element] ParametricRegion[{r Cos[t], r Sin[t]}, "
               "{{r, 0, 1}, {t, 0, 2 Pi}}]]", "Pi/2", t);
    /* dependent parameter bounds */
    ASSERT_REL("NIntegrate[x, {x, y} \\[Element] ParametricRegion[{u, v}, {{u, 0, 1}, {v, 0, u}}]]", "1/3", t);
    /* a curve (helix): arc length 2 Pi Sqrt[2]; a single range spec */
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] ParametricRegion[{Cos[t], Sin[t], t}, {{t, 0, 2 Pi}}]]",
               "2 Pi Sqrt[2]", t);
    ASSERT_REL("NIntegrate[z, {x, y, z} \\[Element] ParametricRegion[{Cos[t], Sin[t], t}, {t, 0, 2 Pi}]]",
               "2 Pi^2 Sqrt[2]", t);
    /* surfaces: the unit sphere and a torus (area 4 Pi^2 R r) */
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] ParametricRegion[{Sin[u] Cos[v], Sin[u] Sin[v], Cos[u]}, "
               "{{u, 0, Pi}, {v, 0, 2 Pi}}]]", "4 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] ParametricRegion[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u], "
               "Sin[v]}, {{u, 0, 2 Pi}, {v, 0, 2 Pi}}]]", "8 Pi^2", t);
    /* a map whose Jacobian is negative (orientation reversed) */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] ParametricRegion[{v, u}, {{u, 0, 1}, {v, 0, 2}}]]", "2", t);
}

static void test_implicit_boolean(void) {
    const double t = 1e-8;
    ASSERT_REL("NIntegrate[x^2, {x, y} \\[Element] ImplicitRegion[x^2/4 + y^2 <= 1, {x, y}]]", "2 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] ImplicitRegion[x^2 + y^2 + z^2 <= 1 && z >= 0, {x, y, z}]]",
               "2 Pi/3", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] ImplicitRegion[x^2 + y^4 <= 1 && x + y >= 0, {x, y}]]",
               "1.748038369528079873643226", t);
    /* an unbounded implicit region with a decaying integrand */
    ASSERT_REL("NIntegrate[Exp[-x^2 - y^2], {x, y} \\[Element] ImplicitRegion[x > y, {x, y}]]", "Pi/2", t);
    /* the ImplicitRegion's own variable names are renamed to the iterator's */
    ASSERT_REL("NIntegrate[a, {a, b} \\[Element] ImplicitRegion[u^2 + v^2 <= 1 && u >= 0, {u, v}]]", "2/3", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionDifference[Disk[], Disk[{0, 0}, 1/2]]]", "3 Pi/4", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionUnion[Disk[{0, 0}], Disk[{1, 0}]]]",
               "2 Pi - (2 Pi/3 - Sqrt[3]/2)", t);
    ASSERT_REL("NIntegrate[x, {x, y} \\[Element] RegionIntersection[Disk[{0, 0}], Disk[{1, 0}]]]",
               "(2 Pi/3 - Sqrt[3]/2)/2", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionIntersection[Rectangle[{0, 0}, {2, 2}], "
               "Triangle[{{1, 1}, {3, 1}, {1, 3}}]]]", "1", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionUnion[Rectangle[], Rectangle[{5, 5}], Disk[{-5, 0}]]]",
               "2 + Pi", t);
    /* a union of a region with itself is the region */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionUnion[Disk[], Disk[]]]", "Pi", t);
    /* no CAD (transcendental condition): the Boole fallback over the given box
     * (its accuracy is the Boole engine's: loose tolerance here) */
    ASSERT_REL("Quiet[NIntegrate[1, {x, y} \\[Element] ImplicitRegion[Cos[x] >= y, {{x, -Pi/2, Pi/2}, {y, 0, 1}}]]]",
               "2", 1e-2);
}

static void test_lower_dimensional(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[x^2, {x, y} \\[Element] Circle[]]", "Pi", t);
    ASSERT_REL("NIntegrate[Exp[x], {x, y} \\[Element] Circle[]]", "7.95492652101284527451321966533", t);
    ASSERT_REL("NIntegrate[x, {x, y} \\[Element] Circle[{3, 4}, 2]]", "12 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Circle[{0, 0}, 1, {0, Pi/2}]]", "Pi/2", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Circle[{0, 0}, {2, 1}]]", "9.688448220547676198428503", t);
    ASSERT_REL("NIntegrate[Exp[x], {x, y} \\[Element] Line[{{0, 0}, {1, 0}, {1, 1}}]]",
               "4.43656365691809047072057494271", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] Line[{{0, 0, 0}, {1, 2, 2}, {1, 2, 3}}]]", "4", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Line[{{{0, 0}, {1, 0}}, {{0, 1}, {0, 3}}}]]", "3", t);
    ASSERT_REL("NIntegrate[Exp[z], {x, y, z} \\[Element] Sphere[]]", "4 Pi Sinh[1]", t);
    ASSERT_REL("NIntegrate[x, {x, y, z} \\[Element] Sphere[{1, 2, 3}, 2]]", "16 Pi", t);
    ASSERT_REL("NIntegrate[x^2 + y^2, {x, y, z} \\[Element] Sphere[{0, 0, 0}, 2]]", "128 Pi/3", t);
    ASSERT_REL("NIntegrate[1, {a, b, c, d} \\[Element] Sphere[{0, 0, 0, 0}, 1]]", "2 Pi^2", t);
    ASSERT_REL("NIntegrate[x^2, {x, y} \\[Element] Sphere[{0, 0}, 1]]", "Pi", t);
}

static void test_boundaries(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionBoundary[Disk[{0, 0}, 2]]]", "4 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionBoundary[Disk[{0, 0}, 1, {0, Pi/2}]]]", "Pi/2 + 2", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionBoundary[Annulus[{0, 0}, {1, 2}]]]", "6 Pi", t);
    ASSERT_REL("NIntegrate[x, {x, y} \\[Element] RegionBoundary[Rectangle[{0, 0}, {2, 1}]]]", "6", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionBoundary[Triangle[]]]", "2 + Sqrt[2]", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionBoundary["
               "Polygon[{{0, 0}, {4, 0}, {4, 4}, {0, 4}} -> {{{1, 1}, {2, 1}, {2, 2}, {1, 2}}}]]]", "20", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] RegionBoundary[Cuboid[]]]", "6", t);
    ASSERT_REL("NIntegrate[z, {x, y, z} \\[Element] RegionBoundary[Cuboid[{0, 0, 0}, {1, 2, 3}]]]",
               "33", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] RegionBoundary[Ball[]]]", "4 Pi", t);
    ASSERT_REL("NIntegrate[1, {x, y, z} \\[Element] RegionBoundary[Tetrahedron[{{0, 0, 0}, {1, 0, 0}, "
               "{0, 1, 0}, {0, 0, 1}}]]]", "3/2 + Sqrt[3]/2", t);
}

static void test_working_precision(void) {
    const char* cases[][2] = {
        { "NIntegrate[Exp[-x^2 - y^2], {x, y} \\[Element] Disk[], WorkingPrecision -> 30]", "Pi (1 - 1/E)" },
        { "NIntegrate[Sin[x + y], {x, y} \\[Element] Triangle[{{0, 0}, {2, 1}, {1, 3}}], WorkingPrecision -> 30]",
          "1.18120313256802235105037353949" },
        { "NIntegrate[Exp[-x^2 - y^2 - z^2], {x, y, z} \\[Element] Ball[], WorkingPrecision -> 30]",
          "2.38097971875233415207402945924" },
        { "NIntegrate[x^2, {x, y} \\[Element] Circle[], WorkingPrecision -> 30]", "Pi" },
        { "NIntegrate[1, {x, y} \\[Element] Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 2}, {0, 1}}], "
          "WorkingPrecision -> 30]", "3" },
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        ASSERT_REL(cases[i][0], cases[i][1], 1e-26);
        char buf[2048];
        snprintf(buf, sizeof buf, "Precision[%s] >= 25", cases[i][0]);
        ASSERT_EQ_STR(buf, "True");
    }
}

/* NIntegrate[1, x ∈ reg] agrees with RegionMeasure[reg]. */
static void test_region_measure_agreement(void) {
    const char* regs[] = {
        "Disk[]", "Disk[{1, -2}, 3]", "Disk[{0, 0}, {3, 1}]", "Disk[{0, 0}, 2, {Pi/3, Pi}]",
        "Annulus[]", "Annulus[{1, 1}, {1, 3}, {0, Pi/2}]",
        "Rectangle[{-1, 2}, {3, 5}]", "Triangle[{{0, 0}, {3, 1}, {1, 2}}]",
        "Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 2}, {0, 1}}]",
        "Polygon[{{0, 3}, {1, 1}, {3, 0}, {1, -1}, {0, -3}, {-1, -1}, {-3, 0}, {-1, 1}}]",
    };
    for (size_t i = 0; i < sizeof regs / sizeof regs[0]; i++) {
        char a[1024], b[1024];
        snprintf(a, sizeof a, "NIntegrate[1, {x, y} \\[Element] %s]", regs[i]);
        snprintf(b, sizeof b, "RegionMeasure[%s]", regs[i]);
        ASSERT_REL(a, b, 1e-10);
    }
    const char* curves[] = { "Circle[]", "Circle[{0, 0}, 3, {0, 2}]", "Line[{{0, 0}, {3, 4}, {3, 7}}]" };
    for (size_t i = 0; i < sizeof curves / sizeof curves[0]; i++) {
        char a[1024], b[1024];
        snprintf(a, sizeof a, "NIntegrate[1, {x, y} \\[Element] %s]", curves[i]);
        snprintf(b, sizeof b, "RegionMeasure[%s]", curves[i]);
        ASSERT_REL(a, b, 1e-10);
    }
}

static void test_mixed_specs_and_options(void) {
    const double t = 1e-9;
    ASSERT_REL("NIntegrate[z, {x, y} \\[Element] Disk[], {z, 0, 1}]", "Pi/2", t);
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] Disk[], {z, 0, x^2}]", "Pi/4", t);
    ASSERT_REL("NIntegrate[x, {z, 0, 2}, {x, y} \\[Element] Rectangle[{0, 0}, {1, 3}]]", "3", t);
    /* the region spec may be held in a variable */
    ASSERT_REL("Module[{reg = Disk[{0, 0}, 3]}, NIntegrate[1, {x, y} \\[Element] reg]]", "9 Pi", t);
    /* integration variables and region parameters with global values */
    ASSERT_REL("Block[{x = 5, y = 7}, NIntegrate[x^2, {x, y} \\[Element] Disk[]]]", "Pi/4", t);
    ASSERT_REL("Block[{x = 5, y = 7, r = 3, t = 1}, NIntegrate[x, {x, y} \\[Element] "
               "ParametricRegion[{r Cos[t], r Sin[t]}, {{r, 0, 1}, {t, 0, Pi/2}}]]]", "1/3", t);
    ASSERT_REL("Block[{u = 2}, NIntegrate[1, {x, y} \\[Element] ImplicitRegion[u^2 + y^2 <= 1, {u, y}]]]",
               "Pi", t);
    /* options pass through */
    ASSERT_REL("NIntegrate[Exp[-x^2 - y^2], {x, y} \\[Element] Disk[], PrecisionGoal -> 12]",
               "Pi (1 - 1/E)", 1e-12);
    ASSERT_REL("NIntegrate[x^2, {x, y} \\[Element] Disk[], Method -> \"GlobalAdaptive\"]", "Pi/4", t);
    /* an empty region integrates to 0 */
    ASSERT_REL("NIntegrate[1, {x, y} \\[Element] RegionIntersection[Disk[{0, 0}], Disk[{5, 0}]]]", "0", t);
}

static void test_rejections(void) {
    expect_message("NIntegrate[1, {x, y} \\[Element] Foo[1]]", "reg");
    expect_message("NIntegrate[1, {x, y} \\[Element] MeshRegion[{{0, 0}}, {}]]", "reg");
    expect_message("NIntegrate[1, {x, y} \\[Element] Disk[{0, 0}, -1]]", "reg");
    expect_message("NIntegrate[1, {x, y} \\[Element] Disk[{0, 0}, a]]", "reg");
    expect_message("NIntegrate[1, {x, y} \\[Element] Tetrahedron[]]", "reg");
    expect_message("NIntegrate[1, {x, y} \\[Element] Polygon[{{0, 0}, {1, 1}, {1, 0}, {0, 1}}]]", "reg");
    expect_message("NIntegrate[1, {x, y} \\[Element] ImplicitRegion[x^2 + y^2 == 1, {x, y}]]", "reg");
    expect_message("NIntegrate[1, {x, x} \\[Element] Disk[]]", "reg");
    expect_message("NIntegrate[1, {x, y} \\[Element] Disk[], {z, w} \\[Element] Disk[]]", "reg");
    expect_message("NIntegrate[1, {x, y} \\[Element] RegionUnion[Disk[], Foo[]]]", "reg");
    expect_message("NIntegrate[1, {x, y, z} \\[Element] Disk[]]", "regdim");
    expect_message("NIntegrate[1, {x, y} \\[Element] Ball[]]", "regdim");
    expect_message("NIntegrate[1, x \\[Element] Rectangle[]]", "regdim");
    expect_message("NIntegrate[1, {x, y} \\[Element] Rectangle[{0, 0}, {0, 1}]]", "regdeg");
    expect_message("NIntegrate[1, {x, y} \\[Element] Triangle[{{0, 0}, {1, 1}, {2, 2}}]]", "regdeg");
    expect_message("NIntegrate[1, {x, y, z} \\[Element] Hexahedron[{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, "
                   "{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}]]", "regdeg");
    /* A divergent unbounded region is integrated and warned as divergent
     * (the multidimensional infinite-range rule emits ncvb). */
    {
        char* s = eval_str("Check[NIntegrate[1, {x, y} \\[Element] ImplicitRegion[x > y, {x, y}]]; ok, "
                           "failed, NIntegrate::ncvb]");
        ASSERT_MSG(strcmp(s, "failed") == 0, "divergent ImplicitRegion[x > y]: want NIntegrate::ncvb, got %s", s);
        free(s);
    }
    expect_message("NIntegrate[1, {x, y} \\[Element] ImplicitRegion[Sin[x y] > 0, {x, y}]]", "regbd");
    /* Quiet silences them; the call stays unevaluated */
    ASSERT_EQ_STR("Quiet[NIntegrate[1, {x, y} \\[Element] Foo[1]]]",
                  "NIntegrate[1, Element[{x, y}, Foo[1]]]");
}

static void test_memory_loop(void) {
    for (int i = 0; i < 20; i++) {
        char* s = eval_str("NIntegrate[x^2, {x, y} \\[Element] Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 2}, {0, 1}}]] + "
                           "NIntegrate[1, {x, y} \\[Element] ImplicitRegion[1 <= x^2 + y^2 <= 4, {x, y}]] + "
                           "NIntegrate[z, {x, y, z} \\[Element] Sphere[]]");
        free(s);
    }
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_battery_cases);
    TEST(test_disk_family);
    TEST(test_ball_family);
    TEST(test_boxes);
    TEST(test_simplices);
    TEST(test_polygons);
    TEST(test_affine_trilinear);
    TEST(test_parametric);
    TEST(test_implicit_boolean);
    TEST(test_lower_dimensional);
    TEST(test_boundaries);
    TEST(test_working_precision);
    TEST(test_region_measure_agreement);
    TEST(test_mixed_specs_and_options);
    TEST(test_rejections);
    TEST(test_memory_loop);

    printf("All nint_region_tests passed.\n");
    return 0;
}
