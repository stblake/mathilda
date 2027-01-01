/* Tests for multidimensional NIntegrate (nint_multi.c, nint_nest.c, cubature.c,
 * mcint.c): Genz-Malik exactness in 2-12 dimensions, separable integrands,
 * Boole / UnitStep regions against closed forms, dependent bounds (including
 * reversed and degenerate ones), infinite ranges, randomised QMC error
 * honesty, the multidimensional Method names, WorkingPrecision, and loose
 * timing guards.
 *
 * Reference values are closed forms or exact rationals (sympy), never a
 * Mathilda result.  Numbers are compared inside the language
 * (N[Abs[result - expected]] < tol).
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"
#include "mcint.h"
#include "cubature.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

/* |input - expected| < tol (absolute). */
static bool close_to(const char* input, const char* expected, double tol) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "N[Abs[Re[(%s) - (%s)]] + Abs[Im[(%s) - (%s)]]] < %.17g",
             input, expected, input, expected, tol);
    char* s = eval_str(buf);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) {
        char b2[8192];
        snprintf(b2, sizeof b2, "N[(%s) - (%s), 20]", input, expected);
        char* d = eval_str(b2);
        fprintf(stderr, "  close_to FAIL: |%s - (%s)| < %g  =>  diff %s\n",
                input, expected, tol, d);
        free(d);
    }
    free(s);
    return ok;
}

/* |input/expected - 1| < rtol. */
static bool rel_close(const char* input, const char* expected, double rtol) {
    char buf[8192];
    snprintf(buf, sizeof buf, "N[Abs[(%s)/(%s) - 1]] < %.17g", input, expected, rtol);
    char* s = eval_str(buf);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) {
        char b2[8192];
        snprintf(b2, sizeof b2, "N[(%s)/(%s) - 1, 6]", input, expected);
        char* d = eval_str(b2);
        fprintf(stderr, "  rel_close FAIL: %s vs %s (rtol %g) => rel err %s\n",
                input, expected, rtol, d);
        free(d);
    }
    free(s);
    return ok;
}

#define ASSERT_CLOSE(input, expected, tol)                                   \
    ASSERT_MSG(close_to((input), (expected), (tol)),                         \
               "%s ~= %s (tol %g)", (input), (expected), (tol))
#define ASSERT_REL(input, expected, rtol)                                    \
    ASSERT_MSG(rel_close((input), (expected), (rtol)),                       \
               "%s ~= %s (rtol %g)", (input), (expected), (rtol))

#define ASSERT_EQ_STR(input, expected)                                       \
    do {                                                                     \
        char* _s = eval_str(input);                                          \
        ASSERT_MSG(strcmp(_s, (expected)) == 0, "%s => %s (want %s)",        \
                   (input), _s, (expected));                                 \
        free(_s);                                                            \
    } while (0)

/* No NIntegrate message fired while evaluating `input` (and it is a number). */
#define ASSERT_SILENT(input)                                                 \
    ASSERT_EQ_STR("Check[NumberQ[" input "], \"msg\"]", "True")

/* A message fired while evaluating `input`. */
#define ASSERT_WARNS(input)                                                  \
    ASSERT_EQ_STR("Check[" input "; \"none\", \"msg\"]", "\"msg\"")

/* Evaluate for effect. */
#define EVAL_DISCARD(input) do { char* _s = eval_str(input); free(_s); } while (0)

/* Evaluation of `input` took less than `secs` seconds. */
#define ASSERT_FASTER(input, secs)                                           \
    ASSERT_EQ_STR("First[AbsoluteTiming[" input "]] < " #secs, "True")

/* ---------------------------------------------------------------------- */

/* The Sobol' points are those of the usual generators (scipy.stats.qmc.Sobol,
 * unscrambled, 6 dimensions). */
static void test_sobol_points(void) {
    static const double want[8][6] = {
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.5, 0.5, 0.5, 0.5, 0.5, 0.5},
        {0.75, 0.25, 0.25, 0.25, 0.75, 0.75},
        {0.25, 0.75, 0.75, 0.75, 0.25, 0.25},
        {0.375, 0.375, 0.625, 0.875, 0.375, 0.125},
        {0.875, 0.875, 0.125, 0.375, 0.875, 0.625},
        {0.625, 0.125, 0.875, 0.625, 0.625, 0.875},
        {0.125, 0.625, 0.375, 0.125, 0.125, 0.375},
    };
    double got[48];
    ASSERT(mc_sobol_points(6, 8, got));
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 6; j++)
            ASSERT_MSG(got[i * 6 + j] == want[i][j], "sobol[%d][%d] = %g, want %g",
                       i, j, got[i * 6 + j], want[i][j]);
    ASSERT(!mc_sobol_points(0, 1, got));
    ASSERT(!mc_sobol_points(MC_MAX_DIM + 1, 1, got));
}

/* Genz-Malik is degree 7: a polynomial of degree <= 7 is integrated exactly
 * by one region in any dimension (the review's 6-D case gave 9.46 for 9.5). */
static void test_polynomial_exactness(void) {
    ASSERT_REL("NIntegrate[(a + b + c + d + f + g)^2, {a, 0, 1}, {b, 0, 1}, {c, 0, 1}, "
               "{d, 0, 1}, {f, 0, 1}, {g, 0, 1}]", "19/2", 1e-13);
    ASSERT_REL("NIntegrate[(x + y + z)^7, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "311/4", 1e-13);
    ASSERT_REL("NIntegrate[(x1 + x2 + x3 + x4 + x5 + x6)^3, {x1, 0, 1}, {x2, 0, 1}, "
               "{x3, 0, 1}, {x4, 0, 1}, {x5, 0, 1}, {x6, 0, 1}]", "63/2", 1e-13);
    ASSERT_REL("NIntegrate[(x1 + x2 + x3 + x4 + x5 + x6 + x7)^2, {x1, 0, 1}, {x2, 0, 1}, "
               "{x3, 0, 1}, {x4, 0, 1}, {x5, 0, 1}, {x6, 0, 1}, {x7, 0, 1}]", "77/6", 1e-13);
    ASSERT_REL("NIntegrate[(x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10)^2 + x1 x2 x3, "
               "{x1, 0, 1}, {x2, 0, 1}, {x3, 0, 1}, {x4, 0, 1}, {x5, 0, 1}, {x6, 0, 1}, "
               "{x7, 0, 1}, {x8, 0, 1}, {x9, 0, 1}, {x10, 0, 1}]", "623/24", 1e-12);
    ASSERT_REL("NIntegrate[x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10 + x11 + x12, "
               "{x1, 0, 1}, {x2, 0, 1}, {x3, 0, 1}, {x4, 0, 1}, {x5, 0, 1}, {x6, 0, 1}, "
               "{x7, 0, 1}, {x8, 0, 1}, {x9, 0, 1}, {x10, 0, 1}, {x11, 0, 1}, {x12, 0, 1}]",
               "6", 1e-12);
    /* degree 10, not exact in one region: converges */
    ASSERT_REL("NIntegrate[(x1 + 2 x2 - x3 x4)^5, {x1, 0, 1}, {x2, 0, 1}, {x3, 0, 1}, {x4, 0, 1}]",
               "2719/180", 1e-9);
    ASSERT_SILENT("NIntegrate[(x + y + z)^7, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]");
}

/* A product of factors in disjoint variables is the product of 1-D
 * integrals: 10-D Gaussians to full machine accuracy, at WorkingPrecision too. */
static void test_separable(void) {
    ASSERT_REL("NIntegrate[Exp[-(x1^2+x2^2+x3^2+x4^2+x5^2+x6^2+x7^2+x8^2+x9^2+x10^2)], "
               "{x1,0,1},{x2,0,1},{x3,0,1},{x4,0,1},{x5,0,1},{x6,0,1},{x7,0,1},{x8,0,1},"
               "{x9,0,1},{x10,0,1}]", "(Sqrt[Pi]/2 Erf[1])^10", 1e-12);
    ASSERT_REL("NIntegrate[Exp[-Total[{x1,x2,x3,x4,x5,x6,x7,x8,x9,x10}^2]], "
               "{x1,-Infinity,Infinity},{x2,-Infinity,Infinity},{x3,-Infinity,Infinity},"
               "{x4,-Infinity,Infinity},{x5,-Infinity,Infinity},{x6,-Infinity,Infinity},"
               "{x7,-Infinity,Infinity},{x8,-Infinity,Infinity},{x9,-Infinity,Infinity},"
               "{x10,-Infinity,Infinity}]", "Pi^5", 1e-12);
    /* groups of coupled variables: (x, y) and z */
    ASSERT_REL("NIntegrate[Exp[-z] Sin[x y], {x, 0, Pi}, {y, 0, 1}, {z, 0, 1}]",
               "1.6482776387045075487598384762 (1 - Exp[-1])", 1e-10);
    /* a constant factor rides with the first group */
    ASSERT_REL("NIntegrate[3 x y^2, {x, 0, 1}, {y, 0, 1}]", "1/2", 1e-13);
    ASSERT_EQ_STR("Precision[NIntegrate[Exp[x + y], {x, 0, 1}, {y, 0, 1}, "
                  "WorkingPrecision -> 30]] >= 25", "True");
    ASSERT_CLOSE("NIntegrate[Exp[x + y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]",
                 "(E - 1)^2", 1e-25);
}

/* Boole / UnitStep over a constant box: the nested rule with the jumps as
 * breakpoints (exact roots of polynomial boundaries, their projections at the
 * outer levels), not a quasi-Monte Carlo cell count. */
static void test_boole_regions(void) {
    ASSERT_CLOSE("NIntegrate[Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]", "Pi", 1e-10);
    ASSERT_CLOSE("NIntegrate[UnitStep[1 - x^2 - y^2], {x, -1, 1}, {y, -1, 1}]", "Pi", 1e-10);
    ASSERT_CLOSE("NIntegrate[Boole[x + y <= 1], {x, 0, 1}, {y, 0, 1}]", "1/2", 1e-12);
    ASSERT_CLOSE("NIntegrate[Boole[y < x^2], {x, 0, 1}, {y, 0, 1}]", "1/3", 1e-12);
    ASSERT_CLOSE("NIntegrate[Boole[x > y], {x, 0, 1}, {y, 0, 1}]", "1/2", 1e-12);
    ASSERT_CLOSE("NIntegrate[Boole[x y > 1/4], {x, 0, 1}, {y, 0, 1}]",
                 "3/4 - Log[4]/4", 1e-10);
    ASSERT_CLOSE("NIntegrate[x^2 + y^2 Boole[x < 0], {x, -1, 1}, {y, 0, 1}]", "1", 1e-12);
    ASSERT_CLOSE("NIntegrate[Exp[x] Boole[y <= x], {x, 0, 1}, {y, 0, 1}]", "1", 1e-12);
    ASSERT_CLOSE("NIntegrate[(x^2 + y^2) Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]",
                 "Pi/2", 1e-10);
    ASSERT_CLOSE("NIntegrate[Boole[x^2 + y^2 + z^2 <= 1], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}]",
                 "4 Pi/3", 1e-9);
    ASSERT_CLOSE("NIntegrate[Boole[a^2 + b^2 + c^2 + d^2 <= 1], {a, -1, 1}, {b, -1, 1}, "
                 "{c, -1, 1}, {d, -1, 1}]", "Pi^2/2", 1e-7);
    ASSERT_CLOSE("NIntegrate[Boole[x^2 + y^2 + z^2 <= 1]/Sqrt[x^2 + y^2 + z^2], "
                 "{x, -1, 1}, {y, -1, 1}, {z, -1, 1}]", "2 Pi", 1e-5);
    /* an interior disk: square-root kinks inside the outer range */
    ASSERT_CLOSE("NIntegrate[Boole[x^2 + y^2 <= 1/4], {x, -1, 1}, {y, -1, 1}]", "Pi/4", 1e-10);
    /* non-polynomial boundaries (scanned for sign changes) */
    ASSERT_CLOSE("NIntegrate[Boole[y < Sin[x]], {x, 0, Pi}, {y, 0, 1}]", "2", 1e-9);
    ASSERT_CLOSE("NIntegrate[Boole[y < Exp[-x]], {x, 0, 2}, {y, 0, 1}]", "1 - Exp[-2]", 1e-9);
    /* an empty region */
    ASSERT_CLOSE("NIntegrate[Boole[x^2 + y^2 < -1], {x, -1, 1}, {y, -1, 1}]", "0", 1e-14);
    ASSERT_SILENT("NIntegrate[Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]");
    /* five dimensions: randomised QMC, its error honest (a warning, since the
     * default goal is beyond it), and the value within that error */
    test_mute_messages();
    ASSERT_WARNS("NIntegrate[Boole[a^2 + b^2 + c^2 + d^2 + e^2 <= 1], {a, -1, 1}, {b, -1, 1}, "
                 "{c, -1, 1}, {d, -1, 1}, {e, -1, 1}]");
    ASSERT_CLOSE("Quiet[NIntegrate[Boole[a^2 + b^2 + c^2 + d^2 + e^2 <= 1], {a, -1, 1}, "
                 "{b, -1, 1}, {c, -1, 1}, {d, -1, 1}, {e, -1, 1}]]", "8 Pi^2/15", 1e-2);
}

/* Piecewise integrands other than Boole / UnitStep (issue #159): If,
 * Piecewise, Which, HeavisideTheta, Sign, Abs, Max, Min, Ramp, Clip and the
 * lattice heads, whose jumps and kinks the nested rule takes as breakpoints
 * (the Genz-Malik cubature gave the issue's input 2 digits and accgl).  Exact
 * values derived by hand (benchmarks/275-nintegrate-piecewise/cases.py). */
static void test_piecewise_integrands(void) {
    /* the issue: P(z < x + y) on the unit cube */
    ASSERT_CLOSE("NIntegrate[If[z < x + y, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "5/6", 1e-12);
    ASSERT_SILENT("NIntegrate[If[z < x + y, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]");
    ASSERT_CLOSE("NIntegrate[If[x^2 + y^2 < 1, 1, 0], {x, -1, 1}, {y, -1, 1}]", "Pi", 1e-10);
    ASSERT_CLOSE("NIntegrate[If[y < x, 1, 0], {x, 0, 1}, {y, 0, 1}]", "1/2", 1e-12);
    ASSERT_CLOSE("NIntegrate[If[x + y < 1, x y, 0], {x, 0, 1}, {y, 0, 1}]", "1/24", 1e-12);
    ASSERT_CLOSE("NIntegrate[If[(x - 1/2)^2 + (y - 1/2)^2 < 1/9, 1, 0], {x, 0, 1}, {y, 0, 1}]",
                 "Pi/9", 1e-10);
    ASSERT_CLOSE("NIntegrate[If[x > y && x + y < 1, 1, 0], {x, 0, 1}, {y, 0, 1}]", "1/4", 1e-12);
    ASSERT_CLOSE("NIntegrate[Piecewise[{{1, x < y^2}}, 0], {x, 0, 1}, {y, 0, 1}]", "1/3", 1e-12);
    ASSERT_CLOSE("NIntegrate[Piecewise[{{x, x > y + z}, {y, y > z}}, z], {x, 0, 1}, {y, 0, 1}, "
                 "{z, 0, 1}]", "35/48", 1e-12);
    ASSERT_CLOSE("NIntegrate[If[x + y + z < 1, x y z, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]",
                 "1/720", 1e-14);
    ASSERT_CLOSE("NIntegrate[If[w < x + y + z, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, {w, 0, 1}]",
                 "23/24", 1e-10);
    /* kinks */
    ASSERT_CLOSE("NIntegrate[Abs[x - y], {x, 0, 1}, {y, 0, 1}]", "1/3", 1e-12);
    ASSERT_CLOSE("NIntegrate[Max[x, y, z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "3/4", 1e-12);
    ASSERT_CLOSE("NIntegrate[Min[x, y, z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "1/4", 1e-12);
    ASSERT_CLOSE("NIntegrate[Abs[x + y - 2 z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "7/12", 1e-12);
    ASSERT_CLOSE("NIntegrate[Ramp[x - y], {x, 0, 1}, {y, 0, 1}]", "1/6", 1e-12);
    ASSERT_CLOSE("NIntegrate[Abs[x^2 + y^2 - 1], {x, 0, 1}, {y, 0, 1}]", "Pi/4 - 1/3", 1e-10);
    /* jumps of Sign, HeavisideTheta */
    ASSERT_CLOSE("NIntegrate[Sign[x - y] x, {x, 0, 1}, {y, 0, 1}]", "1/6", 1e-12);
    ASSERT_CLOSE("NIntegrate[Sign[x + y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "2/3", 1e-12);
    ASSERT_CLOSE("NIntegrate[HeavisideTheta[x - y], {x, 0, 1}, {y, 0, 1}]", "1/2", 1e-12);
    /* lattice heads: every level the argument reaches (interval enclosure) */
    ASSERT_CLOSE("NIntegrate[Floor[x + y], {x, 0, 1}, {y, 0, 1}]", "1/2", 1e-12);
    ASSERT_CLOSE("NIntegrate[Floor[4 x y], {x, 0, 1}, {y, 0, 1}]",
                 "Sum[1 - k/4 + k/4 Log[k/4], {k, 1, 3}]", 1e-10);
    ASSERT_CLOSE("NIntegrate[Floor[x + y + z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "1", 1e-12);
    ASSERT_CLOSE("NIntegrate[Round[3 x + y], {x, 0, 1}, {y, 0, 1}]", "2", 1e-12);
    /* non-polynomial conditions (scanned boundaries) */
    ASSERT_CLOSE("NIntegrate[Abs[Sin[x + y]], {x, 0, Pi}, {y, 0, Pi}]", "2 Pi", 1e-10);
    ASSERT_CLOSE("NIntegrate[Abs[Sin[30 x y]], {x, 0, 1}, {y, 0, 1}]",
                 "0.62363472959297793201", 1e-10);   /* mpmath; accgl from the cubature before */
    ASSERT_CLOSE("NIntegrate[Boole[Cos[x y] > 1/2], {x, 0, 2}, {y, 0, 2}]",
                 "Pi/3 (1 + Log[12/Pi])", 1e-10);
    /* dependent bounds */
    ASSERT_CLOSE("NIntegrate[If[y > x^2, 1, 0], {x, 0, 1}, {y, 0, x}]", "1/6", 1e-12);
    ASSERT_CLOSE("NIntegrate[Abs[x - 2 y], {x, 0, 1}, {y, 0, x}]", "1/6", 1e-12);
    /* infinite ranges: the indicator inside the mapped ranges */
    ASSERT_CLOSE("NIntegrate[Exp[-x - y] If[x + y > 1, 1, 0], {x, 0, Infinity}, {y, 0, Infinity}]",
                 "2/E", 1e-10);
    /* the sample budget spent at the default goal: the rerun at a looser
     * goal, its error stated (accgl), within it (4 digits from QMC before) */
    ASSERT_CLOSE("Quiet[NIntegrate[Boole[x y < z w], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, {w, 0, 1}]]",
                 "1/2", 1e-6);
    /* Method -> {"SymbolicPreprocessing", "SymbolicPiecewiseSubdivision" -> False}
     * leaves the cubature to it (the reference: 0.834, eincr) */
    test_mute_messages();
    ASSERT_WARNS("NIntegrate[If[z < x + y, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
                 "Method -> {\"SymbolicPreprocessing\", \"SymbolicPiecewiseSubdivision\" -> False}]");
}

/* Variable bounds: the nested rule in C (compiled bounds, compiled body). */
static void test_dependent_bounds(void) {
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1 - x}]", "1/24", 1e-14);
    ASSERT_CLOSE("NIntegrate[x, {x, 0, 1}, {y, 0, 1 - x}, {z, 0, 1 - x - y}]", "1/24", 1e-14);
    ASSERT_CLOSE("NIntegrate[1, {x, 0, 1}, {y, 0, 1 - x}, {z, 0, 1 - x - y}]", "1/6", 1e-14);
    ASSERT_CLOSE("NIntegrate[x^2, {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}]", "Pi/4", 1e-12);
    ASSERT_CLOSE("NIntegrate[1, {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}, "
                 "{z, -Sqrt[1 - x^2 - y^2], Sqrt[1 - x^2 - y^2]}]", "4 Pi/3", 1e-11);
    ASSERT_CLOSE("NIntegrate[Exp[x + y], {x, 0, 1}, {y, x, 1}]", "(E - 1)^2/2", 1e-13);
    ASSERT_CLOSE("NIntegrate[Exp[-y], {x, 0, 1}, {y, x, Infinity}]", "1 - Exp[-1]", 1e-13);
    ASSERT_CLOSE("NIntegrate[Sin[x y], {x, 0, 2}, {y, 0, x^2}]",
                 "0.8447411080164530771886374987293990360778", 1e-12);
    ASSERT_CLOSE("NIntegrate[x y z, {x, 0, 1}, {y, 0, x}, {z, 0, y}]", "1/48", 1e-14);
    ASSERT_CLOSE("NIntegrate[1, {x, 0, 1}, {y, x^2, Sqrt[x]}]", "1/3", 1e-13);
    ASSERT_CLOSE("NIntegrate[Exp[-x^2], {x, 0, Infinity}, {y, 0, x}]", "1/2", 1e-13);
    ASSERT_CLOSE("NIntegrate[x^2 y, {x, 0, 1}, {y, x^2, Sqrt[x]}]", "3/56", 1e-14);
    ASSERT_CLOSE("NIntegrate[1/Sqrt[1 - x^2 - y^2], {x, -1, 1}, {y, -Sqrt[1 - x^2], "
                 "Sqrt[1 - x^2]}]", "2 Pi", 1e-8);
    /* reversed and degenerate bounds */
    ASSERT_CLOSE("NIntegrate[1, {x, 0, 1}, {y, 1, 0}]", "-1", 1e-14);
    ASSERT_CLOSE("NIntegrate[x, {x, 0, 1}, {y, x, 0}]", "-1/3", 1e-14);
    ASSERT_CLOSE("NIntegrate[x, {x, 1, 0}, {y, 0, x}]", "-1/3", 1e-14);
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, x, x}]", "0", 1e-15);
    /* a dependent bound that is complex somewhere is no reason to give up */
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, x}, WorkingPrecision -> 30]", "1/8", 1e-25);
    ASSERT_SILENT("NIntegrate[x y, {x, 0, 1}, {y, 0, 1 - x}]");
    /* a region with a dependent bound */
    ASSERT_CLOSE("NIntegrate[Boole[y < 1/2], {x, 0, 1}, {y, 0, x}]", "3/8", 1e-12);
}

/* Infinite ranges: the nested rule over mapped half lines (whole lines split
 * at 0), the inner floors weighted by the outer Jacobians. */
static void test_infinite(void) {
    ASSERT_CLOSE("NIntegrate[1/(1 + x^2 + y^2)^2, {x, -Infinity, Infinity}, "
                 "{y, -Infinity, Infinity}]", "Pi", 1e-10);
    ASSERT_CLOSE("NIntegrate[1/(1 + x^2 + y^2)^(3/2), {x, -Infinity, Infinity}, "
                 "{y, -Infinity, Infinity}]", "2 Pi", 1e-9);
    ASSERT_CLOSE("NIntegrate[1/(1 + x^2 + y^2 + z^2)^2, {x, -Infinity, Infinity}, "
                 "{y, -Infinity, Infinity}, {z, -Infinity, Infinity}]", "Pi^2", 1e-8);
    ASSERT_CLOSE("NIntegrate[Exp[-x^2 - y^2] (x^2 + y^2), {x, -Infinity, Infinity}, "
                 "{y, -Infinity, Infinity}]", "Pi", 1e-10);
    ASSERT_CLOSE("NIntegrate[Exp[-(x + y)^2], {x, 0, Infinity}, {y, 0, Infinity}]", "1/2", 1e-10);
    ASSERT_CLOSE("NIntegrate[Exp[-x y], {x, 1, Infinity}, {y, 1, Infinity}]",
                 "0.2193839343955202736771637754601216490310", 1e-10);
    ASSERT_CLOSE("NIntegrate[Exp[-y] Sin[x]^2, {x, 0, Pi}, {y, 0, Infinity}]", "Pi/2", 1e-10);
    /* a reversed infinite range */
    ASSERT_CLOSE("NIntegrate[Exp[-x - y^2], {x, Infinity, 0}, {y, -Infinity, Infinity}]",
                 "-Sqrt[Pi]", 1e-10);
    ASSERT_SILENT("NIntegrate[1/(1 + x^2 + y^2)^2, {x, -Infinity, Infinity}, "
                  "{y, -Infinity, Infinity}]");
}

/* Six dimensions and more: the cubature with the decay-scaled estimate, and
 * randomised QMC beyond NI_CUB_MAX_DIM (and behind a cubature that does not
 * finish), whose error is honest. */
static void test_high_dimension(void) {
    ASSERT_CLOSE("NIntegrate[Cos[x1 + x2 + x3 + x4 + x5 + x6], {x1, 0, 1}, {x2, 0, 1}, "
                 "{x3, 0, 1}, {x4, 0, 1}, {x5, 0, 1}, {x6, 0, 1}]",
                 "-0.7693764095097647502206073298312584130731", 1e-8);
    ASSERT_REL("NIntegrate[(x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8)^2, {x1, 0, 1}, {x2, 0, 1}, "
               "{x3, 0, 1}, {x4, 0, 1}, {x5, 0, 1}, {x6, 0, 1}, {x7, 0, 1}, {x8, 0, 1}]",
               "50/3", 1e-12);
    /* 16 dimensions (above the cubature): randomised QMC, a warning, and a
     * value within its error */
    test_mute_messages();
    const char* e16 = "NIntegrate[(x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10 + x11 + "
                      "x12 + x13 + x14 + x15 + x16)^2, {x1, 0, 1}, {x2, 0, 1}, {x3, 0, 1}, "
                      "{x4, 0, 1}, {x5, 0, 1}, {x6, 0, 1}, {x7, 0, 1}, {x8, 0, 1}, {x9, 0, 1}, "
                      "{x10, 0, 1}, {x11, 0, 1}, {x12, 0, 1}, {x13, 0, 1}, {x14, 0, 1}, "
                      "{x15, 0, 1}, {x16, 0, 1}]";
    char buf[2048];
    snprintf(buf, sizeof buf, "Check[%s; \"none\", \"msg\"]", e16);
    ASSERT_EQ_STR(buf, "\"msg\"");
    snprintf(buf, sizeof buf, "Quiet[%s]", e16);
    ASSERT_REL(buf, "196/3", 1e-4);
}

/* C-level: the randomised rules' error estimates bracket the true value in
 * most seeds (three standard errors: about 99% each; at least 85% of 40
 * seeds is asked). */
static int g_calls;
static bool f_smooth(void* ctx, const double* x, size_t d, double _Complex* out) {
    (void)ctx; g_calls++;
    double p = 1.0;
    for (size_t j = 0; j < d; j++) p *= 1.0 + 0.5 * x[j] * x[j] - 0.25 * x[j];
    *out = p;
    return true;
}
static bool f_disk(void* ctx, const double* x, size_t d, double _Complex* out) {
    (void)ctx; (void)d; g_calls++;
    *out = (x[0] * x[0] + x[1] * x[1] <= 1.0) ? 1.0 : 0.0;
    return true;
}
static bool f_periodic(void* ctx, const double* x, size_t d, double _Complex* out) {
    (void)ctx; g_calls++;
    double s = 0.0;
    for (size_t j = 0; j < d; j++) s += cos(2.0 * M_PI * x[j]);
    *out = exp(s);
    return true;
}
static bool f_fail(void* ctx, const double* x, size_t d, double _Complex* out) {
    (void)ctx; (void)x; (void)d; (void)out; g_calls++;
    return false;
}

static void test_rqmc_honesty(void) {
    const double a4[4] = { 0, 0, 0, 0 }, b4[4] = { 1, 1, 1, 1 };
    const double am[2] = { -1, -1 }, bm[2] = { 1, 1 };
    /* prod_j (1 + x^2/2 - x/4) on [0,1]: (1 + 1/6 - 1/8)^d */
    double t4 = pow(1.0 + 1.0 / 6.0 - 0.125, 4);
    int in_q = 0, in_a = 0, in_aq = 0, in_d = 0, in_l = 0;
    const int seeds = 40;
    for (int s = 0; s < seeds; s++) {
        McResult R = mc_rqmc_machine(f_smooth, NULL, a4, b4, 4, MC_RQMC_SOBOL, 0,
                                     (uint64_t)s * 7919u + 1u, 0.0, 0.0, 4096);
        ASSERT(!R.nonnumeric && R.n_eval <= 4096 && R.abserr > 0.0);
        if (fabs(creal(R.value) - t4) <= R.abserr) in_q++;
        R = mc_adaptive_machine(f_smooth, NULL, a4, b4, 4, false, (uint64_t)s + 11u, 0.0, 0.0, 20000);
        if (fabs(creal(R.value) - t4) <= R.abserr) in_a++;
        R = mc_adaptive_machine(f_smooth, NULL, a4, b4, 4, true, (uint64_t)s + 11u, 0.0, 0.0, 20000);
        if (fabs(creal(R.value) - t4) <= R.abserr) in_aq++;
        R = mc_rqmc_machine(f_disk, NULL, am, bm, 2, MC_RQMC_SOBOL, 0,
                            (uint64_t)s * 104729u + 3u, 0.0, 0.0, 8192);
        if (fabs(creal(R.value) - M_PI) <= R.abserr) in_d++;
        R = mc_rqmc_machine(f_periodic, NULL, a4, b4, 3, MC_RQMC_LATTICE, 0,
                            (uint64_t)s + 5u, 0.0, 0.0, 4096);
        /* exp(cos) averaged over a period is I_0(1) per axis */
        if (fabs(creal(R.value) - pow(1.2660658777520083, 3)) <= R.abserr) in_l++;
    }
    ASSERT_MSG(in_q >= 34, "Sobol RQMC bracketed %d/%d", in_q, seeds);
    ASSERT_MSG(in_a >= 34, "adaptive MC bracketed %d/%d", in_a, seeds);
    ASSERT_MSG(in_aq >= 34, "adaptive QMC bracketed %d/%d", in_aq, seeds);
    ASSERT_MSG(in_d >= 34, "RQMC on a disk bracketed %d/%d", in_d, seeds);
    ASSERT_MSG(in_l >= 34, "lattice bracketed %d/%d", in_l, seeds);

    /* a goal met stops early; the budget is respected */
    McResult R = mc_rqmc_machine(f_smooth, NULL, a4, b4, 4, MC_RQMC_SOBOL, 0, 1, 0.0, 1e-3, 2000000);
    ASSERT(R.converged && R.n_eval < 2000000);
    ASSERT(fabs(creal(R.value) - t4) < 1e-3 * t4);
    /* a lattice on a periodic analytic integrand converges like a quadrature */
    R = mc_rqmc_machine(f_periodic, NULL, a4, b4, 3, MC_RQMC_LATTICE, 0, 1, 0.0, 1e-10, 2000000);
    ASSERT(R.converged);
    ASSERT(fabs(creal(R.value) - pow(1.2660658777520083, 3)) < 1e-9);
    /* an integrand that never samples ends (it used to spin forever) */
    g_calls = 0;
    double _Complex v; double e;
    ASSERT(!mc_integrate_machine(f_fail, NULL, a4, b4, 4, false, 0.0, 1e-2, 10000, &v, &e));
    ASSERT(g_calls <= 20000);
    R = mc_rqmc_machine(f_fail, NULL, a4, b4, 4, MC_RQMC_SOBOL, 0, 1, 0.0, 1e-2, 10000);
    ASSERT(R.nonnumeric);
    R = mc_adaptive_machine(f_fail, NULL, a4, b4, 4, false, 1, 0.0, 1e-2, 10000);
    ASSERT(R.nonnumeric);
}

/* The cubature's decay-scaled estimate (smooth high-dimensional boxes): it
 * meets a goal the plain |R7 - R5| estimate cannot reach in the budget, and
 * the value meets it too. */
static bool f_exp(void* ctx, const double* x, size_t d, double _Complex* out) {
    (void)ctx;
    double s = 0.0;
    for (size_t j = 0; j < d; j++) s += x[j] * (1.0 + 0.3 * x[(j + 1) % d]);
    *out = exp(-0.5 * s);
    return true;
}
static void test_cubature_smooth_estimate(void) {
    double a[6] = { 0, 0, 0, 0, 0, 0 }, b[6] = { 1, 1, 1, 1, 1, 1 };
    double _Complex v, v2; double e, e2;
    CubStatus st = cub_integrate_machine_smooth(f_exp, NULL, a, b, 6, 0.0, 1e-9, 2000000, &v, &e);
    CubStatus s2 = cub_integrate_machine(f_exp, NULL, a, b, 6, 0.0, 1e-9, 2000000, &v2, &e2);
    ASSERT(st == CUB_OK);
    ASSERT(s2 == CUB_NOCONV);                 /* the plain estimate cannot */
    ASSERT(e <= 1e-9 * cabs(v) && e < e2);
    /* the two values agree far inside the goal (the cubature itself is the
     * same; only the stopping differs) */
    ASSERT_MSG(cabs(v - v2) <= 1e-9 * cabs(v), "smooth %.17g plain %.17g", creal(v), creal(v2));
}

/* The multidimensional Method names. */
static void test_methods(void) {
    test_mute_messages();
    /* adaptive Monte Carlo is not the plain rule (it was an alias) */
    ASSERT_EQ_STR("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"AdaptiveMonteCarlo\"] =!= "
                  "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\"]", "True");
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"AdaptiveMonteCarlo\"]",
                 "1/4", 1e-2);
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"AdaptiveQuasiMonteCarlo\"]",
                 "1/4", 1e-2);
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"QuasiMonteCarlo\"]",
                 "1/4", 1e-2);
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\"]", "1/4", 1e-2);
    /* a tighter goal is honoured by the adaptive rule */
    ASSERT_CLOSE("NIntegrate[Exp[-x^2 - y^2], {x, 0, 1}, {y, 0, 1}, "
                 "Method -> \"AdaptiveMonteCarlo\", PrecisionGoal -> 3]",
                 "Pi/4 Erf[1]^2", 3e-3);
    /* infinite ranges map onto the unit box */
    ASSERT_CLOSE("NIntegrate[Exp[-x^2 - y^2], {x, -Infinity, Infinity}, {y, -Infinity, Infinity}, "
                 "Method -> \"QuasiMonteCarlo\"]", "Pi", 0.05);
    /* MultiPeriodic: a lattice rule, spectrally accurate on a periodic integrand */
    ASSERT_CLOSE("NIntegrate[Exp[Cos[2 Pi x] + Cos[2 Pi y] + Cos[2 Pi z]], {x, 0, 1}, {y, 0, 1}, "
                 "{z, 0, 1}, Method -> \"MultiPeriodic\"]", "BesselI[0, 1]^3", 1e-8);
    ASSERT_CLOSE("NIntegrate[Exp[Sin[2 Pi x] Sin[2 Pi y]], {x, 0, 1}, {y, 0, 1}, "
                 "Method -> \"MultiPeriodic\"]", "1.1309968798433274", 1e-8);
    /* DuffyCoordinates: a vertex point singularity, at either corner */
    ASSERT_CLOSE("NIntegrate[1/Sqrt[x^2 + y^2], {x, 0, 1}, {y, 0, 1}, "
                 "Method -> \"DuffyCoordinates\"]", "2 ArcSinh[1]", 1e-10);
    ASSERT_CLOSE("NIntegrate[1/Sqrt[(1 - x)^2 + (1 - y)^2], {x, 0, 1}, {y, 0, 1}, "
                 "Method -> \"DuffyCoordinates\"]", "2 ArcSinh[1]", 1e-10);
    ASSERT_CLOSE("NIntegrate[1/Sqrt[x^2 + y^2 + z^2], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
                 "Method -> \"DuffyCoordinates\"]",
                 "1.1900386819897766", 1e-8);
    /* the named box rules */
    ASSERT_CLOSE("NIntegrate[Exp[x y], {x, 0, 1}, {y, 0, 1}, Method -> \"MultidimensionalRule\"]",
                 "1.317902151454403894860008844249231837975", 1e-9);
    ASSERT_CLOSE("NIntegrate[Exp[x y], {x, 0, 1}, {y, 0, 1}, Method -> \"CartesianRule\"]",
                 "1.317902151454403894860008844249231837975", 1e-12);
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1 - x}, Method -> \"CartesianRule\"]",
                 "1/24", 1e-14);
    /* a missed Monte-Carlo goal warns */
    ASSERT_WARNS("NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\", "
                 "MaxPoints -> 100, PrecisionGoal -> 6]");
}

/* WorkingPrecision: the Monte-Carlo rules say they sample in machine
 * precision (precw) and never return a silent machine number; iterated MPFR
 * rules elsewhere. */
static void test_working_precision(void) {
    ASSERT_EQ_STR("Check[NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\", "
                  "WorkingPrecision -> 30]; \"none\", \"precw\", NIntegrate::precw]", "\"precw\"");
    ASSERT_EQ_STR("Check[NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"QuasiMonteCarlo\", "
                  "WorkingPrecision -> 30]; \"none\", \"precw\", NIntegrate::precw]", "\"precw\"");
    ASSERT_CLOSE("NIntegrate[1/(1 + x + y), {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]",
                 "3 Log[3] - 4 Log[2]", 1e-18);
    ASSERT_CLOSE("NIntegrate[Exp[-x - y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
                 "WorkingPrecision -> 30]", "(1 - Exp[-1])^3", 1e-25);
}

/* An axis that turns through less than a period is not reduced by the
 * two-dimensional Levin rule (2.6 s for Sin[x y] on the unit box). */
static void test_levin_gate(void) {
    ASSERT_CLOSE("NIntegrate[Sin[x y], {x, 0, Pi}, {y, 0, 1}]",
                 "1.648277638704507548759838476205311470820", 1e-9);
    ASSERT_FASTER("NIntegrate[Sin[x y], {x, 0, Pi}, {y, 0, 1}]", 0.5);
    /* a genuinely oscillating axis still takes it */
    ASSERT_CLOSE("NIntegrate[Sin[200 x y], {x, 1, 2}, {y, 1, 2}]",
                 "(2 CosIntegral[400] - CosIntegral[200] - CosIntegral[800])/200", 1e-12);
}

/* Loose timing guards (seconds, on a loaded machine): the nested rule and
 * the region rule must stay in the millisecond range. */
static void test_timing(void) {
    ASSERT_FASTER("Do[NIntegrate[1, {x, 0, 1}, {y, 0, 1 - x}, {z, 0, 1 - x - y}], {10}]", 1.0);
    ASSERT_FASTER("Do[NIntegrate[Exp[-x y], {x, 0, 1}, {y, 0, 1 - x}], {10}]", 1.0);
    ASSERT_FASTER("NIntegrate[1/(1 + x^2 + y^2 + z^2)^2, {x, -Infinity, Infinity}, "
                  "{y, -Infinity, Infinity}, {z, -Infinity, Infinity}]", 6.0);
    ASSERT_FASTER("NIntegrate[Boole[a^2 + b^2 + c^2 + d^2 <= 1], {a, -1, 1}, {b, -1, 1}, "
                  "{c, -1, 1}, {d, -1, 1}]", 6.0);
    ASSERT_FASTER("NIntegrate[Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]", 0.5);
}

/* Interpreted (uncompilable) integrands and bounds still work. */
static void test_interpreted(void) {
    EVAL_DISCARD("ClearAll[g]; g[x_?NumericQ, y_?NumericQ] := x y; Null");
    ASSERT_CLOSE("NIntegrate[g[x, y], {x, 0, 1}, {y, 0, 1 - x}]", "1/24", 1e-12);
    EVAL_DISCARD("ClearAll[h]; h[x_?NumericQ] := 1 - x; Null");
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, h[x]}]", "1/24", 1e-12);
}

/* Repeated calls: no crash, stable values (valgrind/leaks runs this too). */
static void test_memory_loop(void) {
    for (int i = 0; i < 3; i++) {
        ASSERT_CLOSE("NIntegrate[Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]", "Pi", 1e-10);
        ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1 - x}]", "1/24", 1e-14);
        ASSERT_CLOSE("NIntegrate[Exp[-x^2 - y^2], {x, -Infinity, Infinity}, "
                     "{y, -Infinity, Infinity}]", "Pi", 1e-10);
        ASSERT_CLOSE("Quiet[NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, "
                     "Method -> \"AdaptiveQuasiMonteCarlo\"]]", "1/4", 1e-2);
    }
}

/* Regressions reported against the multidimensional engines. */
static void test_reported(void) {
    /* a low-frequency oscillatory box: not the 2-D Levin rule (3.2 s) */
    ASSERT_CLOSE("NIntegrate[5 (1 - x) Sin[3 x + 4 (1 - x) y], {x, 0, 1}, {y, 0, 1}]",
                 "1.181203132568022351050374", 1e-8);
    ASSERT_FASTER("NIntegrate[5 (1 - x) Sin[3 x + 4 (1 - x) y], {x, 0, 1}, {y, 0, 1}]", 0.5);
    /* 1e-4 off silently before (mpmath reference) */
    ASSERT_CLOSE("NIntegrate[Exp[Sin[a] Sin[b]] Sin[a], {a, 0, Pi}, {b, 0, 2 Pi}]",
                 "14.76801374576529069510692", 1e-8);
    ASSERT_CLOSE("NIntegrate[Exp[Sin[a] Sin[b]] Sin[a], {a, 0, Pi}, {b, 0, 2 Pi}, "
                 "PrecisionGoal -> 12]", "14.76801374576529069510692", 1e-10);
    /* exact constant bounds are numericalised for the Monte-Carlo rules */
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 2 Pi}, Method -> \"MonteCarlo\"]",
                 "Pi^2", 0.3);
    /* a divergent infinite integral warns (ncvb), never silently */
    ASSERT_EQ_STR("Check[NIntegrate[1, {x, -Infinity, Infinity}, {y, -Infinity, x}]; \"none\", "
                  "\"ncvb\", NIntegrate::ncvb]", "\"ncvb\"");
    ASSERT_EQ_STR("Check[NIntegrate[1/(1 + x^2 + y^2), {x, -Infinity, Infinity}, "
                  "{y, -Infinity, Infinity}]; \"none\", \"ncvb\", NIntegrate::ncvb]", "\"ncvb\"");
    ASSERT_SILENT("NIntegrate[Exp[-x^2 - y^2], {x, -Infinity, Infinity}, {y, -Infinity, x}]");
    ASSERT_CLOSE("NIntegrate[Exp[-x^2 - y^2], {x, -Infinity, Infinity}, {y, -Infinity, x}]",
                 "Pi/2", 1e-10);
}

/* issue #271: a discontinuity at WorkingPrecision.  The MPFR rules were told
 * only the PrecisionGoal (AccuracyGoal -> 3 still ran to ten digits), and the
 * Automatic cascade had no subdivision rule for an interior jump or kink it
 * was not told of (an inner NIntegrate, a black box): tanh-sinh took 585 000
 * samples on Min[1, 1/(2 x)] and the 2-D integral did not finish in minutes. */
static void test_issue_271(void) {
#define Q271 "NIntegrate[If[x y < 1/2, 1, 0], {x, 0, 1}, {y, 0, 1}, " \
             "WorkingPrecision -> 20, AccuracyGoal -> 3]"
#define Q271_30 "NIntegrate[If[x y < 1/2, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]"
    ASSERT_CLOSE(Q271, "(1 + Log[2])/2", 1e-3);
    ASSERT_FASTER(Q271, 3.0);
    ASSERT_REL(Q271_30, "(1 + Log[2])/2", 1e-25);
    ASSERT_FASTER(Q271_30, 3.0);
#undef Q271
#undef Q271_30
    /* black boxes: the jump and the kink are found by bisection */
    char* d = eval_str("hj271[x_?NumericQ] := If[x < 1/Sqrt[2], 1, 0]; "
                       "hk271[x_?NumericQ] := (n271++; Min[1, 1/(2 x)]); Null");
    free(d);
    ASSERT_REL("NIntegrate[hj271[x], {x, 0, 1}, WorkingPrecision -> 30]", "1/Sqrt[2]", 1e-25);
    ASSERT_SILENT("NIntegrate[hj271[x], {x, 0, 1}, WorkingPrecision -> 30]");
    ASSERT_REL("NIntegrate[hk271[x], {x, 0, 1}, WorkingPrecision -> 30]", "(1 + Log[2])/2", 1e-25);
    /* AccuracyGoal reaches the MPFR rules: a three-digit goal costs few samples */
    ASSERT_EQ_STR("n271 = 0; v271 = NIntegrate[hk271[x], {x, 0, 1}, WorkingPrecision -> 20, "
                  "AccuracyGoal -> 3]; {n271 < 2000, Abs[v271 - (1 + Log[2])/2] < 10^-3}",
                  "{True, True}");
    ASSERT_REL("NIntegrate[Abs[Sin[10 x]], {x, 0, 3}, WorkingPrecision -> 30]",
               "Integrate[Abs[Sin[10 x]], {x, 0, 3}]", 1e-25);
    ASSERT_SILENT("NIntegrate[Abs[Sin[10 x]], {x, 0, 3}, WorkingPrecision -> 30]");
    /* the bisection stage never certifies a divergent end (its double-
     * exponential end handler would have returned 6.5*10^570, silently) */
    ASSERT_EQ_STR("Check[NIntegrate[x^(-3/2), {x, 0, 1}, WorkingPrecision -> 30]; \"none\", "
                  "\"msg\"]", "\"msg\"");
}

/* Issue #307: a piecewise integrand at WorkingPrecision.  The cubature
 * took it at a low goal and missed the jump across x + y = 2 (0.533692 for
 * 0.5325, no message); the iterated rules now split the outer axis at the
 * jump manifold's projection (x = 1, where it leaves the top of the y range)
 * and each inner range at the jump itself. */
static void test_issue_307(void) {
#define F307 "(9/10) x^2 y (3 - x - y)"
#define Q307(cond, opts) "NIntegrate[" F307 " " cond ", {x, 0, 2}, {y, 0, 1}, " opts "]"
    ASSERT_CLOSE(Q307("If[x + y <= 2, 1, 0]", "WorkingPrecision -> 20, AccuracyGoal -> 3"),
                 "213/400", 1e-3);
    ASSERT_SILENT(Q307("If[x + y <= 2, 1, 0]", "WorkingPrecision -> 20, AccuracyGoal -> 3"));
    ASSERT_FASTER(Q307("If[x + y <= 2, 1, 0]", "WorkingPrecision -> 20, AccuracyGoal -> 3"), 3.0);
    ASSERT_CLOSE(Q307("Piecewise[{{1, x + y <= 2}}]", "WorkingPrecision -> 20, AccuracyGoal -> 3"),
                 "213/400", 1e-3);
    /* the full working precision, fast (46 s before: the outer rule bisected
     * towards the kink at x = 1) */
    ASSERT_REL(Q307("If[x + y <= 2, 1, 0]", "WorkingPrecision -> 30, PrecisionGoal -> 25"),
               "213/400", 1e-24);
    ASSERT_FASTER(Q307("If[x + y <= 2, 1, 0]", "WorkingPrecision -> 20"), 3.0);
#undef Q307
#undef F307
    /* curved manifold: y = x^2 leaves the y range at x = 1 */
    ASSERT_REL("NIntegrate[If[y < x^2, x y, 0], {x, 0, 2}, {y, 0, 1}, WorkingPrecision -> 20]",
               "5/6", 1e-18);
    /* kinks: Abs and Max cross the diagonal */
    ASSERT_REL("NIntegrate[Max[x, y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "2/3", 1e-18);
    /* three dimensions: the projection recurses at each level */
    ASSERT_REL("NIntegrate[If[x + y + z <= 3/2, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, "
               "WorkingPrecision -> 20, PrecisionGoal -> 8]", "1/2", 1e-8);
    /* the exact split keeps a jump 1e-15 inside the range at WorkingPrecision
     * (the root screen and the interior test dropped it as an endpoint) */
    ASSERT_REL("NIntegrate[If[y <= 10^-15, 1, 0], {y, 0, 1}, WorkingPrecision -> 20]",
               "10^-15", 1e-15);
    ASSERT_REL("NIntegrate[If[y^2 <= 2 10^-30, 1, 0], {y, 0, 1}, WorkingPrecision -> 20]",
               "Sqrt[2] 10^-15", 1e-15);
    /* a piece worth nothing next to the others is run to the goal on the
     * whole: the jump of If[x + y > 2, 0, 1] is known only to the working
     * precision of y, and the piece past it holds a rounding sliver */
    ASSERT_FASTER("Block[{y = N[2^-34, 20]}, NIntegrate[If[x + y > 2, 0, 1], {x, 0, 2 - y, 2}, "
                  "WorkingPrecision -> 20]]", 1.0);
    ASSERT_REL("Block[{y = N[2^-34, 20]}, NIntegrate[If[x + y > 2, 0, 1], {x, 0, 2 - y, 2}, "
               "WorkingPrecision -> 20]]", "2 - 2^-34", 1e-17);
}

/* Issue #316: iterated and nested integrals at WorkingPrecision.
 *
 * (1) An integrand whose numbers carry less precision than the
 * WorkingPrecision -- a machine number in it, or bound to a parameter of it --
 * is integrated at that precision, with NIntegrate::precw, and the result
 * carries it (the machine split of If[x + 2.^-34 > 2, 0, 1] had sliver errors
 * of 2.9*10^-14 for a claimed 16 digits, and took 3.8 s).
 * (2) A machine-precision probe of a WorkingPrecision integrand (the outer
 * rule's detectors, scans and screens) runs an inner integral at machine
 * precision (g_ni_probe_depth): the issue's y-outer order took 11 s for 63
 * probes.  (3) An explicit NIntegrate in the integrand is folded into the
 * iterated integral, (4) a named rule gets the piecewise split, (5) a piece of
 * a split range is run to the floor of the whole, set by the L1 estimates of
 * every piece, as an absolute tolerance.
 *
 * The corpus: both variable orders, WorkingPrecision 20/30/50, If, UnitStep,
 * Piecewise, Abs, Floor, Boole, Min, Max, 2-D and 3-D, machine and
 * low-precision parameters, explicit nesting, named methods, dependent
 * bounds.  Every truth is exact.  The time bounds are ten times the measured
 * time (at least 3 s), against 10-60 s and more before. */
typedef struct {
    const char* label;
    const char* expr;
    const char* truth;
    double      tol;
    bool        absolute;
    double      secs;
} Ni316Case;

static const Ni316Case ni316_cases[] = {
    { "A1 issue yx WP20 AG3", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 20, AccuracyGoal -> 3]", "213/400", 1e-3, true, 3 },
    { "A2 issue xy WP20 AG3", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {x, 0, 2}, {y, 0, 1}, WorkingPrecision -> 20, AccuracyGoal -> 3]", "213/400", 1e-3, true, 3 },
    { "A3 issue yx WP30", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 30]", "213/400", 1e-26, false, 3 },
    { "A4 issue xy WP30", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {x, 0, 2}, {y, 0, 1}, WorkingPrecision -> 30]", "213/400", 1e-26, false, 3 },
    { "A5 issue yx WP50", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 50]", "213/400", 1e-45, false, 3 },
    { "A6 issue xy WP50", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {x, 0, 2}, {y, 0, 1}, WorkingPrecision -> 50]", "213/400", 1e-45, false, 3 },
    { "B1 UnitStep xy WP20", "NIntegrate[x y UnitStep[1 - x - y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "1/24", 1e-16, false, 3 },
    { "B2 UnitStep yx WP20", "NIntegrate[x y UnitStep[1 - x - y], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20]", "1/24", 1e-16, false, 3 },
    { "B3 UnitStep xy WP30", "NIntegrate[x^2 y UnitStep[1 - x - y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]", "1/60", 1e-26, false, 3 },
    { "B4 UnitStep yx WP30", "NIntegrate[x^2 y UnitStep[1 - x - y], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 30]", "1/60", 1e-26, false, 3 },
    { "C1 Piecewise xy WP20", "NIntegrate[Piecewise[{{x^2, x < y}}, y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "1/4", 1e-16, false, 3 },
    { "C2 Piecewise yx WP20", "NIntegrate[Piecewise[{{x^2, x < y}}, y], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20]", "1/4", 1e-16, false, 3 },
    { "C3 Piecewise xy WP30", "NIntegrate[Piecewise[{{x^2, x < y}}, y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]", "1/4", 1e-26, false, 3 },
    { "C4 Piecewise yx WP30", "NIntegrate[Piecewise[{{x^2, x < y}}, y], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 30]", "1/4", 1e-26, false, 3 },
    { "D1 Abs xy WP20", "NIntegrate[Abs[x - y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "1/3", 1e-16, false, 3 },
    { "D2 Abs yx WP20", "NIntegrate[Abs[x - y], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20]", "1/3", 1e-16, false, 3 },
    { "D3 Abs xy WP30", "NIntegrate[Abs[x - y^2], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]", "11/30", 1e-26, false, 3 },
    { "D4 Abs yx WP30", "NIntegrate[Abs[x - y^2], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 30]", "11/30", 1e-26, false, 3 },
    { "E1 Floor xy WP20", "NIntegrate[Floor[2 x + y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "1", 1e-16, false, 3 },
    { "E2 Floor yx WP20", "NIntegrate[Floor[2 x + y], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20]", "1", 1e-16, false, 3 },
    { "F1 Boole disk xy WP20", "NIntegrate[x Boole[x^2 + y^2 < 1], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "1/3", 1e-16, false, 3 },
    { "F2 Boole disk yx WP20", "NIntegrate[x Boole[x^2 + y^2 < 1], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20]", "1/3", 1e-16, false, 3 },
    { "G1 Min xy WP30", "NIntegrate[x Min[x, y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]", "5/24", 1e-26, false, 3 },
    { "G2 Min yx WP30", "NIntegrate[x Min[x, y], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 30]", "5/24", 1e-26, false, 3 },
    { "H1 3D If xyz WP20", "NIntegrate[If[x + y + z > 1, 0, 1], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, WorkingPrecision -> 20]", "1/6", 1e-16, false, 17 },
    { "H2 3D If zyx WP20", "NIntegrate[If[x + y + z > 1, 0, 1], {z, 0, 1}, {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20]", "1/6", 1e-16, false, 19 },
    { "I1 mach param xy WP20", "NIntegrate[x y If[x + y > 1.5, 0, 1], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "21/128", 1e-12, false, 3 },
    { "I2 mach param yx WP20", "NIntegrate[x y If[x + y > 1.5, 0, 1], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20]", "21/128", 1e-12, false, 3 },
    { "I3 mach exp xy WP30", "NIntegrate[Exp[0.25 x] UnitStep[y - x], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]", "16 (E^(1/4) - 1) - 4", 1e-12, false, 3 },
    { "I4 mach exp yx WP30", "NIntegrate[Exp[0.25 x] UnitStep[y - x], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 30]", "16 (E^(1/4) - 1) - 4", 1e-12, false, 3 },
    { "I5 mach 3D xyz WP20", "NIntegrate[If[x + y + z > 1.5, 0, 1], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, WorkingPrecision -> 20]", "1/2", 1e-12, false, 3 },
    { "J1 prec25 param xy WP40", "NIntegrate[x y If[x + y > N[3/2, 25], 0, 1], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 40]", "21/128", 1e-21, false, 3 },
    { "J2 prec25 param yx WP40", "NIntegrate[x y If[x + y > N[3/2, 25], 0, 1], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 40]", "21/128", 1e-21, false, 3 },
    { "K1 explicit nested yx", "NIntegrate[NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {x, 0, 2}, WorkingPrecision -> 20], {y, 0, 1}, WorkingPrecision -> 20]", "213/400", 1e-16, false, 3 },
    { "K2 explicit nested xy", "NIntegrate[NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, WorkingPrecision -> 20], {x, 0, 2}, WorkingPrecision -> 20]", "213/400", 1e-16, false, 3 },
    { "K4 explicit nested 3lev", "NIntegrate[NIntegrate[NIntegrate[If[x + y + z > 1, 0, 1], {x, 0, 1}, WorkingPrecision -> 20], {y, 0, 1}, WorkingPrecision -> 20], {z, 0, 1}, WorkingPrecision -> 20]", "1/6", 1e-16, false, 19 },
    { "L1 GK yx", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 20, Method -> \"GaussKronrodRule\"]", "213/400", 1e-16, false, 3 },
    { "L2 DE yx", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 20, Method -> \"DoubleExponential\"]", "213/400", 1e-16, false, 6 },
    { "L3 CC yx", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 20, Method -> \"ClenshawCurtisRule\"]", "213/400", 1e-16, false, 3 },
    { "L4 LocalAdaptive yx", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 20, Method -> \"LocalAdaptive\"]", "213/400", 1e-16, false, 3 },
    { "L5 GlobalAdaptive yx", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 20, Method -> \"GlobalAdaptive\"]", "213/400", 1e-16, false, 3 },
    { "M1 dep bound yx", "NIntegrate[x If[x > 1/2, 1, 0], {y, 0, 1}, {x, 0, 1 - y}, WorkingPrecision -> 20]", "1/12", 1e-16, false, 3 },
    { "M2 dep bound xy", "NIntegrate[y If[y > 1/2, 1, 0], {x, 0, 1}, {y, 0, 1 - x}, WorkingPrecision -> 20]", "1/12", 1e-16, false, 3 },
    { "N1 Abs xy WP50", "NIntegrate[Abs[x - y^2], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 50]", "11/30", 1e-44, false, 7 },
    { "N2 Abs yx WP50", "NIntegrate[Abs[x - y^2], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 50]", "11/30", 1e-45, false, 3 },
    { "P1 3D UnitStep xyz WP20", "NIntegrate[x UnitStep[1 - x - y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, WorkingPrecision -> 20]", "1/24", 1e-16, false, 3 },
    { "P2 3D UnitStep zyx WP20", "NIntegrate[x UnitStep[1 - x - y - z], {z, 0, 1}, {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20]", "1/24", 1e-16, false, 3 },
    { "Q1 curved xy WP20", "NIntegrate[If[y < x^2, x y, 0], {x, 0, 2}, {y, 0, 1}, WorkingPrecision -> 20]", "5/6", 1e-16, false, 3 },
    { "Q2 curved yx WP20", "NIntegrate[If[y < x^2, x y, 0], {y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 20]", "5/6", 1e-16, false, 3 },
    { "R1 Max xy WP30", "NIntegrate[Max[x, y^2], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]", "3/5", 1e-26, false, 4 },
    { "R2 Max yx WP30", "NIntegrate[Max[x, y^2], {y, 0, 1}, {x, 0, 1}, WorkingPrecision -> 30]", "3/5", 1e-26, false, 3 },
    { "S1 mach y outer probe", "Block[{y = 2.^-34}, NIntegrate[If[x + y > 2, 0, 1], {x, 0, 2}, WorkingPrecision -> 20]]", "2 - 2^-34", 1e-12, false, 3 },
    { "L1b GK xy", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {x, 0, 2}, {y, 0, 1}, WorkingPrecision -> 20, Method -> \"GaussKronrodRule\"]", "213/400", 1e-16, false, 3 },
    { "L3b CC xy", "NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {x, 0, 2}, {y, 0, 1}, WorkingPrecision -> 20, Method -> \"ClenshawCurtisRule\"]", "213/400", 1e-16, false, 3 },
    { "K5 explicit nested Abs xy", "NIntegrate[NIntegrate[Abs[x - y^2], {y, 0, 1}, WorkingPrecision -> 30], {x, 0, 1}, WorkingPrecision -> 30]", "11/30", 1e-26, false, 4 },
    { "K6 explicit nested Abs yx", "NIntegrate[NIntegrate[Abs[x - y^2], {x, 0, 1}, WorkingPrecision -> 30], {y, 0, 1}, WorkingPrecision -> 30]", "11/30", 1e-26, false, 3 },
    { "S2 mach param 3lev xyz", "NIntegrate[x y z If[x + y + z > 1.5, 0, 1], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, WorkingPrecision -> 30]", "23/1536", 1e-12, false, 3 },
};

static void test_issue_316(void) {
    char buf[4096];
    for (size_t i = 0; i < sizeof ni316_cases / sizeof ni316_cases[0]; i++) {
        const Ni316Case* c = &ni316_cases[i];
        snprintf(buf, sizeof buf, "{t316, r316} = AbsoluteTiming[Quiet[%s]]; "
                 "{t316 < %g, NumberQ[r316] && %s < %.17g}", c->expr, c->secs,
                 c->absolute ? "Abs[r316 - (TRUTH)]" : "Abs[r316/(TRUTH) - 1]", c->tol);
        /* the truth substituted textually */
        char q[4096];
        const char* p = strstr(buf, "TRUTH");
        snprintf(q, sizeof q, "%.*s%s%s", (int)(p - buf), buf, c->truth, p + 5);
        char* s = eval_str(q);
        if (strcmp(s, "{True, True}") != 0) {
            char* d = eval_str("{t316, r316}");
            fprintf(stderr, "  #316 %s: %s  (time, value) = %s\n", c->label, s, d);
            free(d);
        }
        ASSERT_MSG(strcmp(s, "{True, True}") == 0, "#316 case %s", c->label);
        free(s);
    }
    /* the semantics: a machine parameter at WorkingPrecision -> 20 */
    ASSERT_REL("Block[{y = 2.^-34}, Quiet[NIntegrate[If[x + y > 2, 0, 1], {x, 0, 2}, "
               "WorkingPrecision -> 20]]]", "2 - 2^-34", 1e-14);
    ASSERT_EQ_STR("Precision[Block[{y = 2.^-34}, Quiet[NIntegrate[If[x + y > 2, 0, 1], "
                  "{x, 0, 2}, WorkingPrecision -> 20]]]]", "MachinePrecision");
    ASSERT_WARNS("Block[{y = 2.^-34}, NIntegrate[If[x + y > 2, 0, 1], {x, 0, 2}, "
                 "WorkingPrecision -> 20]]");
    ASSERT_FASTER("Block[{y = 2.^-34}, Quiet[NIntegrate[If[x + y > 2, 0, 1], {x, 0, 2}, "
                  "WorkingPrecision -> 20]]]", 1.0);
    /* a literal machine number; an arbitrary-precision one of 25 digits at 40 */
    ASSERT_EQ_STR("Precision[Quiet[NIntegrate[Exp[0.3 x], {x, 0, 1}, WorkingPrecision -> 30]]]",
                  "MachinePrecision");
    ASSERT_WARNS("NIntegrate[Exp[0.3 x], {x, 0, 1}, WorkingPrecision -> 30]");
    ASSERT_EQ_STR("Round[Precision[Quiet[NIntegrate[Exp[N[1/3, 25] x], {x, 0, 1}, "
                  "WorkingPrecision -> 40]]]]", "25");
    ASSERT_REL("Quiet[NIntegrate[Exp[N[1/3, 25] x], {x, 0, 1}, WorkingPrecision -> 40]]",
               "3 (E^(1/3) - 1)", 1e-22);
    /* inexact limits are their binary values, as N takes them: no lowering */
    ASSERT_EQ_STR("Precision[NIntegrate[Exp[x], {x, 0, 1.5}, WorkingPrecision -> 30]]", "30.0");
    ASSERT_SILENT("NIntegrate[Exp[x], {x, 0, 1.5}, WorkingPrecision -> 30]");
    /* exact inputs: silent, at the WorkingPrecision */
    ASSERT_SILENT("NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], {y, 0, 1}, "
                  "{x, 0, 2}, WorkingPrecision -> 20, AccuracyGoal -> 3]");
    /* an inner integral through a _?NumericQ function: its probes are machine */
    EVAL_DISCARD("g316[y_?NumericQ] := NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1], "
                 "{x, 0, 2}, WorkingPrecision -> 20]");
    ASSERT_REL("NIntegrate[g316[y], {y, 0, 1}, WorkingPrecision -> 20]", "213/400", 1e-17);
    ASSERT_FASTER("NIntegrate[g316[y], {y, 0, 1}, WorkingPrecision -> 20]", 3.0);
    /* the fold: not across different options, not over a shared variable */
    ASSERT_REL("NIntegrate[NIntegrate[x y If[x + y > 1, 0, 1], {y, 0, 1}, WorkingPrecision -> 20], "
               "{x, 0, 1}]", "1/24", 1e-8);
    ASSERT_REL("NIntegrate[NIntegrate[x, {x, 0, 1}], {x, 0, 2}]", "1", 1e-12);
    ASSERT_REL("NIntegrate[x NIntegrate[y If[x + y > 1, 0, 1], {y, 0, 1}], {x, 0, 1}]",
               "1/24", 1e-8);
    /* a range of exact pieces, one worth nothing (8 s at WorkingPrecision -> 26) */
    ASSERT_FASTER("NIntegrate[(1/2 + 2^-40) y If[1/2 + 2^-40 + y > 3/2, 0, 1], {y, 0, 1}, "
                  "WorkingPrecision -> 26]", 1.0);
    ASSERT_REL("NIntegrate[(1/2 + 2^-40) y If[1/2 + 2^-40 + y > 3/2, 0, 1], {y, 0, 1}, "
               "WorkingPrecision -> 26]", "(1/2 + 2^-40) (1 - 2^-40)^2/2", 1e-23);
}

/* Issue #315: each inner integral of an iterated WorkingPrecision integral
 * is run to an absolute error floor, its share of the outer goal (the
 * outer relative tolerance times a machine L1 estimate of the outer
 * integral, over the outer range's length), not to relative digits of
 * itself.  The If-defined disk took ~300 s over [0, 1]^2 and over 15 min over
 * [-1, 1]^2: at outer tanh-sinh nodes near x = 1 the inner integral is ~1e-10
 * and its jump at y = Sqrt[1 - x^2] is known only to the digits the
 * cancellation in 1 - x^2 leaves.  The corpus: the issue's two integrals, other
 * curved regions, weights that vary by orders of magnitude along the outer
 * axis (the floor must resolve them to the scale of the whole), cancellation,
 * 3-D, WorkingPrecision 20 and 30.  Time bounds are ~10x the measured time
 * (at least 5 s); the truths are exact or 30-digit one-dimensional integrals. */
static const Ni316Case ni315_cases[] = {
    { "A1 issue quarter disk WP20", "NIntegrate[If[x^2 + y^2 <= 1, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "Pi/4", 1e-18, false, 10 },
    { "A2 issue disk WP20", "NIntegrate[If[x^2 + y^2 <= 1, 1, 0], {x, -1, 1}, {y, -1, 1}, WorkingPrecision -> 20]", "Pi", 1e-18, false, 30 },
    { "A3 issue disk WP30", "NIntegrate[If[x^2 + y^2 <= 1, 1, 0], {x, -1, 1}, {y, -1, 1}, WorkingPrecision -> 30]", "Pi", 1e-22, false, 80 },
    { "B1 disk r^2 = 3/4", "NIntegrate[If[x^2 + y^2 <= 3/4, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "3 Pi/16", 1e-18, false, 10 },
    { "B2 ellipse", "NIntegrate[If[x^2 + 4 y^2 <= 1, 1, 0], {x, -1, 1}, {y, -1, 1}, WorkingPrecision -> 20]", "Pi/2", 1e-18, false, 10 },
    { "B3 disk moment", "NIntegrate[If[x^2 + y^2 <= 1, x^2 y^2, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "Pi/96", 1e-18, false, 10 },
    { "B4 disk past the box", "NIntegrate[If[x^2 + y^2 <= 13/10, 1, 0], {x, -1, 1}, {y, -1, 1}, WorkingPrecision -> 20]", "Integrate[Boole[x^2 + y^2 <= 13/10], {x, -1, 1}, {y, -1, 1}]", 1e-18, false, 10 },
    { "B5 Piecewise disk", "NIntegrate[Piecewise[{{x + 2, x^2 + y^2 <= 1}}], {x, -1, 1}, {y, -1, 1}, WorkingPrecision -> 20]", "2 Pi", 1e-18, false, 30 },
    { "C1 decaying weight, triangle", "NIntegrate[Exp[-100 x] If[x + y <= 1, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "Integrate[Exp[-100 x] (1 - x), {x, 0, 1}]", 1e-18, false, 5 },
    { "C2 decaying weight, disk", "NIntegrate[Exp[-30 x] If[x^2 + y^2 <= 1, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "NIntegrate[Exp[-30 x] Sqrt[1 - x^2], {x, 0, 1}, WorkingPrecision -> 30]", 1e-17, false, 5 },
    { "C3 growing weight, disk", "NIntegrate[Exp[30 x] If[x^2 + y^2 <= 1, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "NIntegrate[Exp[30 x] Sqrt[1 - x^2], {x, 0, 1}, WorkingPrecision -> 30]", 1e-17, false, 10 },
    { "C4 smooth, inner varies 1e43", "NIntegrate[Exp[-100 x y], {x, 0, 1}, {y, 1, 2}, WorkingPrecision -> 20]", "Integrate[Exp[-100 x y], {x, 0, 1}, {y, 1, 2}]", 1e-18, false, 5 },
    { "C5 cancelling weight", "NIntegrate[(Cos[2 Pi x] + 10^-6) If[x + y <= 3/2, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "Integrate[(Cos[2 Pi x] + 10^-6) Min[1, 3/2 - x], {x, 0, 1}]", 1e-18, false, 5 },
    { "C6 smooth complex", "NIntegrate[Exp[I x y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]", "Integrate[Exp[I x y], {x, 0, 1}, {y, 0, 1}]", 1e-18, false, 5 },
    { "D1 3-D simplex", "NIntegrate[If[x + y + z > 1, 0, 1], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, WorkingPrecision -> 20]", "1/6", 1e-18, false, 20 },
};

static void test_issue_315(void) {
    char buf[4096];
    for (size_t i = 0; i < sizeof ni315_cases / sizeof ni315_cases[0]; i++) {
        const Ni316Case* c = &ni315_cases[i];
        snprintf(buf, sizeof buf, "{t315, r315} = AbsoluteTiming[Quiet[%s]]; "
                 "{t315 < %g, NumberQ[r315] && Abs[r315/(TRUTH) - 1] < %.17g}",
                 c->expr, c->secs, c->tol);
        char q[4096];
        const char* p = strstr(buf, "TRUTH");
        snprintf(q, sizeof q, "%.*s%s%s", (int)(p - buf), buf, c->truth, p + 5);
        char* s = eval_str(q);
        if (strcmp(s, "{True, True}") != 0) {
            char* d = eval_str("{t315, r315}");
            fprintf(stderr, "  #315 %s: %s  (time, value) = %s\n", c->label, s, d);
            free(d);
        }
        ASSERT_MSG(strcmp(s, "{True, True}") == 0, "#315 case %s", c->label);
        free(s);
    }
    /* the issue's integrals are silent */
    ASSERT_SILENT("NIntegrate[If[x^2 + y^2 <= 1, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 20]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_sobol_points);
    TEST(test_polynomial_exactness);
    TEST(test_separable);
    TEST(test_boole_regions);
    TEST(test_piecewise_integrands);
    TEST(test_dependent_bounds);
    TEST(test_infinite);
    TEST(test_high_dimension);
    TEST(test_rqmc_honesty);
    TEST(test_cubature_smooth_estimate);
    TEST(test_methods);
    TEST(test_working_precision);
    TEST(test_levin_gate);
    TEST(test_timing);
    TEST(test_interpreted);
    TEST(test_memory_loop);
    TEST(test_reported);
    TEST(test_issue_271);
    TEST(test_issue_307);
    TEST(test_issue_316);
    TEST(test_issue_315);

    printf("All tests passed!\n");
    return 0;
}
