/*
 * test_series_branches.c -- Series at and near the branch cuts of the
 * elementary functions, and the SeriesObj algebra underneath them.
 *
 * Every case is checked numerically: for s = Series[f, {x, x0, n}] the
 * residual f - Normal[s] at x0 + h d must be tiny for h = 10^-4 and every
 * direction d in DIRS -- along the real line on both sides of x0, along a
 * generic complex ray, just above and just below a cut on the negative real
 * side (Exp[+-3 I]), and along the imaginary axis.  A wrong sheet shows up
 * as an O(1) (or O(h^(1/2))) residual in some direction even when the
 * printed form looks plausible.  A few exact forms are pinned where the
 * shape itself is the point (no x left inside a coefficient, no 1/0).
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "message.h"
#include "core.h"
#include "test_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static bool g_setup_done = false;
static void setup_full(void) {
    symtab_init();
    core_init();
    if (!g_setup_done) {
        const char* ups[] = { ".", "..", "../..", "../../..", "../../../..", NULL };
        for (int i = 0; ups[i]; i++) {
            char path[256];
            snprintf(path, sizeof(path), "%s/src/internal/init.m", ups[i]);
            if (access(path, F_OK) == 0) {
                (void)!chdir(ups[i]);
                break;
            }
        }
        g_setup_done = true;
    }
    Expr* c = parse_expression("Get[\"src/internal/init.m\"]");
    if (c) {
        Expr* r = evaluate(c);
        expr_free(c);
        if (r) expr_free(r);
    }
}

static void assert_fullform(const char* input, const char* expected) {
    assert_eval_eq(input, expected, 1);
}

/* All seven directions: both real sides, a generic complex ray, just above
 * and below the negative real axis, and the imaginary axis both ways. */
#define DIRS_ALL  "{1, -1, Exp[2/5 I], Exp[3 I], Exp[-3 I], I, -I}"
/* Real line and a generic complex ray only (expansions about a point where
 * an even leading power is read on the real line, e.g. ArcCot[x^2]). */
#define DIRS_REAL "{1, -1, Exp[2/5 I]}"

/* Assert that Series[f, {x, x0, n}] matches f to 10^-7 at x0 + 10^-4 d for
 * every d in dirs. */
static void check_residual(const char* f, const char* x0, int n, const char* dirs) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
             "With[{s = Series[(%s), {x, %s, %d}], f0 = (%s)}, "
             "Head[s] =!= Series && "
             "(And @@ Table[Abs[N[(f0 - Normal[s]) /. x -> (%s) + 10^-4 d, 40]] < 10^-7, "
             "{d, %s}])]",
             f, x0, n, f, x0, dirs);
    assert_eval_eq(buf, "True", 1);
}

/* ---- A1: the square-root branch factor of ArcSin/ArcCos/ArcCosh/ArcSinh
 * at their branch points.  The radical is carried as Sqrt[K t]/Sqrt[t]
 * (t = x - x0), never as Sqrt[K] Sqrt[t] times a sign. */
static void test_family_a_top_level(void) {
    setup_full();
    check_residual("ArcSin[x]", "1", 2, DIRS_ALL);
    check_residual("ArcSin[x]", "-1", 2, DIRS_ALL);
    check_residual("ArcCos[x]", "1", 2, DIRS_ALL);
    check_residual("ArcCos[x]", "-1", 2, DIRS_ALL);
    check_residual("ArcCosh[x]", "1", 2, DIRS_ALL);
    check_residual("ArcSin[1 - x]", "0", 2, DIRS_ALL);
    check_residual("ArcSinh[x]", "I", 2, DIRS_ALL);
    check_residual("ArcSinh[x]", "-I", 2, DIRS_ALL);
    check_residual("ArcSin[1 + I x]", "0", 2, DIRS_ALL);
    check_residual("ArcCos[1 + (1 + I) x]", "0", 2, DIRS_ALL);
    check_residual("ArcSinh[I + 2 x]", "0", 2, DIRS_ALL);
    check_residual("ArcCosh[1 - I x]", "0", 2, DIRS_ALL);
    /* The shapes: the constant sits inside SeriesData, the radical in the
     * coefficients; a positive radicand needs no factor at all. */
    assert_fullform("Series[ArcSin[x], {x, 1, 1}]",
        "SeriesData[x, 1, List[Times[Rational[1, 2], Pi], "
        "Times[-1, Power[2, Rational[1, 2]], Power[Plus[1, Times[-1, x]], Rational[1, 2]], "
        "Power[Plus[-1, x], Rational[-1, 2]]]], 0, 3, 2]");
    assert_fullform("Series[ArcCosh[x], {x, 1, 2}]",
        "SeriesData[x, 1, List[Power[2, Rational[1, 2]], 0, "
        "Times[Rational[-1, 6], Power[2, Rational[-1, 2]]]], 1, 5, 2]");
    assert_fullform("Series[ArcSin[x], {x, -1, 1}]",
        "SeriesData[x, -1, List[Times[Rational[-1, 2], Pi], Power[2, Rational[1, 2]]], 0, 3, 2]");
    /* A known side of the expansion point reduces the radical to a constant. */
    assert_fullform("Series[ArcSin[x], {x, 1, 1}, Assumptions -> x < 1]",
        "SeriesData[x, 1, List[Times[Rational[1, 2], Pi], "
        "Times[Complex[0, 1], Power[2, Rational[1, 2]]]], 0, 3, 2]");
}

/* ---- A2: the same expansions composed under another head (inline mode)
 * carry the same radical. */
static void test_family_a_composed(void) {
    setup_full();
    check_residual("2 ArcSin[x]", "1", 2, DIRS_ALL);
    check_residual("2 ArcCosh[-x]", "1", 2, DIRS_ALL);
    check_residual("Sin[2 ArcSin[x]]", "1", 2, DIRS_ALL);
    check_residual("Exp[ArcSinh[x]]", "I", 2, DIRS_ALL);
    check_residual("Exp[ArcCosh[x]]", "-1", 2, DIRS_ALL);
}

/* ---- A3: ArcCosh is cut along the whole real axis through -1 and through
 * 0, so ArcCosh[-1 + u] and ArcCosh[s], s(x0) = 0, need the factor
 * Sqrt[z - 1]/Sqrt[1 - z] (+I above the axis, -I below). */
static void test_arccosh_real_axis_cut(void) {
    setup_full();
    check_residual("ArcCosh[x]", "-1", 2, DIRS_ALL);
    check_residual("ArcCosh[-1 + (2 - I) x]", "0", 2, DIRS_ALL);
    check_residual("ArcCosh[x]", "0", 3, DIRS_ALL);
    check_residual("ArcCosh[-I x]", "0", 3, DIRS_ALL);
    check_residual("ArcCosh[I x]", "0", 3, DIRS_ALL);
    check_residual("ArcCosh[x - I x^2]", "0", 3, DIRS_ALL);
    /* On a known real side the factor is the constant I. */
    assert_fullform("Series[ArcCosh[x], {x, 0, 2}, Assumptions -> x > 0]",
        "SeriesData[x, 0, List[Times[Complex[0, Rational[1, 2]], Pi], Complex[0, -1]], 0, 3, 1]");
    assert_fullform("Limit[ArcCosh[x], x -> 0]", "Times[Complex[0, Rational[1, 2]], Pi]");
}

/* ---- A4: the +-Pi/2 constant of ArcCot / ArcCoth (and ArcTan[1/s],
 * ArcTanh[1/s]) for a complex leading coefficient. */
static void test_half_pi_complex_lead(void) {
    setup_full();
    check_residual("ArcCot[(-1 + I) x^2 + x^3]", "0", 4, DIRS_REAL);
    check_residual("ArcCoth[-I x^2 + x^3]", "0", 4, DIRS_REAL);
    check_residual("ArcTan[1/((-1 + I) x^2 + x^3)]", "0", 4, DIRS_REAL);
    check_residual("ArcTanh[1/(-I x^2 + x^3)]", "0", 4, DIRS_REAL);
    assert_fullform("Series[ArcCot[(-1 + I) x^2 + x^3], {x, 0, 4}]",
        "SeriesData[x, 0, List[Times[Rational[-1, 2], Pi], 0, Complex[1, -1], -1], 0, 5, 1]");
    assert_fullform("Series[ArcCoth[-I x^2 + x^3], {x, 0, 4}]",
        "SeriesData[x, 0, List[Times[Complex[0, Rational[1, 2]], Pi], 0, Complex[0, -1], 1], 0, 5, 1]");
}

/* ---- A5: Log and fractional powers of c + w with c a negative real and a
 * non-real tail w: the side of the cut moves with x. */
static void test_negative_real_constant_cut(void) {
    setup_full();
    check_residual("Log[-1 + I x]", "0", 2, DIRS_ALL);
    check_residual("Sqrt[-1 + I x]", "0", 2, DIRS_ALL);
    check_residual("(-8 + I x)^(1/3)", "0", 2, DIRS_ALL);
    check_residual("Sqrt[-1 - I x]", "0", 2, DIRS_ALL);
    check_residual("Log[-1 + x - I x^2]", "0", 2, DIRS_ALL);
    check_residual("Log[-3 - (1 + I) x]", "0", 2, DIRS_ALL);
    check_residual("Sqrt[-2 + I x + x^2]", "0", 2, DIRS_ALL);
    check_residual("(-1 + x + I x^2)^(1/3)", "0", 2, DIRS_ALL);
    /* Real tails keep the principal constant, unchanged. */
    assert_fullform("Series[Log[-1 + x], {x, 0, 2}]",
        "SeriesData[x, 0, List[Times[Complex[0, 1], Pi], -1, Rational[-1, 2]], 0, 3, 1]");
    assert_fullform("Series[Sqrt[-1 + x], {x, 0, 2}]",
        "SeriesData[x, 0, List[Complex[0, 1], Complex[0, Rational[-1, 2]], "
        "Complex[0, Rational[-1, 8]]], 0, 3, 1]");
    /* A known real side gives a constant unit. */
    assert_fullform("Series[Sqrt[-1 + I x], {x, 0, 1}, Assumptions -> x < 0]",
        "SeriesData[x, 0, List[Complex[0, -1], Rational[-1, 2]], 0, 2, 1]");
}

/* ---- A6: Family B (logarithmic) branch points composed under another head
 * carry the same additive branch correction as the top level. */
static void test_family_b_composed(void) {
    setup_full();
    check_residual("2 ArcTanh[x]", "1", 2, DIRS_ALL);
    check_residual("Sin[ArcTanh[x]]", "1", 2, DIRS_ALL);
    check_residual("2 ArcCoth[x]", "1", 2, DIRS_ALL);
    check_residual("Cos[ArcCoth[x]]", "-1", 2, DIRS_ALL);
    check_residual("Exp[ArcTan[x]]", "I", 2, DIRS_ALL);
    check_residual("Exp[ArcCot[x]]", "-I", 2, DIRS_ALL);
}

/* ---- A7: Exp / Sinh / Cosh of a series whose constant carries
 * r Log[x - x0]: the Log part is a power of x - x0, not a coefficient. */
static void test_exp_of_log_constant(void) {
    setup_full();
    assert_fullform("Series[Exp[Log[x] + x], {x, 0, 3}]",
        "SeriesData[x, 0, List[1, 1, Rational[1, 2]], 1, 4, 1]");
    assert_fullform("Series[Exp[2 Log[x] + Sin[x]], {x, 0, 3}]",
        "SeriesData[x, 0, List[1, 1], 2, 4, 1]");
    assert_fullform("Series[Sinh[Log[x]], {x, 0, 2}]",
        "SeriesData[x, 0, List[Rational[-1, 2], 0, Rational[1, 2]], -1, 3, 1]");
    assert_fullform("FreeQ[Series[Exp[(Log[2] + Log[x])/2 + x], {x, 0, 2}][[3]], x]", "True");
    check_residual("Sinh[Log[x] + x]", "0", 3, DIRS_REAL);
    check_residual("Cosh[2 Log[x] + x]", "0", 3, DIRS_REAL);
    check_residual("Tanh[Log[x] + x]", "0", 3, DIRS_REAL);
    check_residual("Exp[Log[x - 1] + x]", "1", 3, DIRS_REAL);
    /* A Log that is not a rational multiple of Log[x] stays a coefficient. */
    assert_fullform("Series[Exp[Log[x]^2], {x, 0, 2}]",
        "SeriesData[x, 0, List[Power[E, Power[Log[x], 2]]], 0, 3, 1]");
}

/* ---- A8: an exponent past int64 in the series power declines instead of
 * wrapping into a garbage O-term. */
static void test_pow_int_overflow(void) {
    setup_full();
    assert_fullform("Head[Quiet[Series[1/(x^3 + x^4)^4000000000000000000, {x, 0, 3}]]]",
                    "Series");
    assert_fullform("Head[Quiet[Series[1/(x^3 + a x^4)^4000000000000000000, {x, 0, 3}]]]",
                    "Series");
    /* A huge positive power vanishes past the requested order: O[x]^4. */
    assert_fullform("Series[(x^3 + a x^4)^4000000000000000000, {x, 0, 3}]",
                    "SeriesData[x, 0, List[], 4, 4, 1]");
    /* Ordinary large powers are untouched. */
    assert_fullform("Series[(x + x^2)^100, {x, 0, 101}]",
                    "SeriesData[x, 0, List[1, 100], 100, 102, 1]");
}

/* ---- A9: a symbolic leading coefficient that is identically zero is not
 * inverted into 1/0 coefficients. */
static void test_inv_symbolic_zero_lead(void) {
    setup_full();
    assert_fullform("Series[1/((Sin[a]^2 + Cos[a]^2 - 1) + x), {x, 0, 2}]",
                    "SeriesData[x, 0, List[1], -1, 3, 1]");
    /* (1 + x)/x: the coefficients are 1 and 1 up to the unreduced identity. */
    assert_fullform("With[{s = Series[(1 + x)/((Sin[a]^2 + Cos[a]^2 - 1) + x), {x, 0, 2}]}, "
                    "{s[[4]], s[[5]], PossibleZeroQ /@ (s[[3]] - {1, 1})}]",
                    "List[-1, 3, List[True, True]]");
    assert_fullform("Series[1/(a + b + x), {x, 0, 1}]",
                    "SeriesData[x, 0, List[Power[Plus[a, b], -1], "
                    "Times[-1, Power[Plus[a, b], -2]]], 0, 2, 1]");
}

int main(void) {
    TEST(test_family_a_top_level);
    TEST(test_family_a_composed);
    TEST(test_arccosh_real_axis_cut);
    TEST(test_half_pi_complex_lead);
    TEST(test_negative_real_constant_cut);
    TEST(test_family_b_composed);
    TEST(test_exp_of_log_constant);
    TEST(test_pow_int_overflow);
    TEST(test_inv_symbolic_zero_lead);
    printf("All series branch tests passed.\n");
    return 0;
}
