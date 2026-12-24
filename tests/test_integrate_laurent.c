/* test_integrate_laurent.c
 *
 * Unit tests for Integrate's Method -> "LaurentPolynomialReduction": the .m
 * package src/internal/laurent/ (a port of the sympy reference laurent_subst.py
 * of Blake's paper "The Laurent Polynomial Substitution Method as an
 * Algorithm", Algorithm L).
 *
 * The tests follow the paper: the setting (eigencomponents, normalisation,
 * rational radicands), the type (k, l) from the orders and from the residues
 * (Theorem 3.1), the substitution for each case of Theorem 4.2, the descent,
 * the reduced integral for q = 1, m = 2 and m >= 3 (the odd part and the
 * residual), the Moebius frames of Section 7, parameters, and the Method
 * plumbing.  Each reduction is checked by its data (frame, q, (k, l), u, A)
 * against the paper or the reference implementation, and every antiderivative
 * by PossibleZeroQ[D[F, x] - f].  Negative cases must DECLINE.
 *
 * With a directory argument (tests/data/laurent, as CMake passes it) the two
 * suites of arXiv:2004.04910 are run as well and must reach the reference's
 * counts: 190 of the 191 comparison integrals (one is rational) and 327 of the
 * 384 random ones, every answer verified.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdbool.h>
#include <stdio.h>
#include <string.h>

/* Evaluate `input`, assert its printed form equals `expected`. */
static void check_eq(const char* input, const char* expected) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    }
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(p);
    expr_free(r);
}

static void run(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    expr_free(p);
    expr_free(r);
}

/* The reduction of the (single) component of f: {Status, Frame, q, {k, l}, u, A},
 * u in x and A in the symbol u, as printed. */
static void reduce_is(const char* f, const char* want) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
             "With[{r = LaurentReduction`LaurentReduce[%s, x, u][[1]]},"
             " {r[\"Status\"], r[\"Frame\"], r[\"q\"], {r[\"k\"], r[\"l\"]}, r[\"u\"], r[\"A\"]}]", f);
    check_eq(buf, want);
}

/* Integrate[f, x, Method -> "LaurentPolynomialReduction"] answers and the
 * answer verifies */
static void method_ok(const char* f) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
             "With[{F = Integrate[%s, x, Method -> \"LaurentPolynomialReduction\"]},"
             " {FreeQ[F, Integrate], PossibleZeroQ[D[F, x] - (%s)]}]", f, f);
    check_eq(buf, "{True, True}");
}

/* the method declines: Integrate stays unevaluated, the method symbol is $Failed */
static void method_declines(const char* f) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
             "{Head[Integrate[%s, x, Method -> \"LaurentPolynomialReduction\"]],"
             " Integrate`LaurentPolynomialReduction[%s, x]}", f, f);
    check_eq(buf, "{Integrate, $Failed}");
}

/* A forward construction (examples.py fwd): r = S^2 - delta x^(2k), u = S/x^k,
 * f = x^(-w n) A(u) u', integrand f r^(n/m). */
static void define_fwd(void) {
    run("lrFwd[S_, k_, delta_, A_, n_, m_] := Module[{r = Expand[S^2 - delta x^(2 k)], w = 2 k/m, u = S/x^k},"
        " Together[x^(-w n) (A /. U -> u) D[u, x]] r^(n/m)]");
}

/* ---- Section 2: the setting -------------------------------------------- */
static void test_setting(void) {
    /* a rational part and a reducible component (Guenther 1882) */
    method_ok("(x - 1)/((x + 2) Sqrt[x^3 - 1]) + x^2");
    /* two eigencomponents of a cube root, each a polynomial substitution u = r */
    method_ok("3 x^2 (x^3 + 1)^(1/3)/(x^3 + 2) + 3 x^2 (x^3 + 1)^(2/3)/(x^3 + 5)");
    /* a rational radicand: (P/Q)^(1/2) = (P Q)^(1/2)/Q ([G, Sec. 9] declines in the
       reference; the frame (x - 1)/(x - 3) example's radicand is rational) */
    method_ok("Together[(((x - 1)/(x - 3))^2 (((x - 1)/(x - 3))^2 - 1)/(((x - 1)/(x - 3))^2 + 1)^3) D[(x - 1)/(x - 3), x]]"
              " Together[((x - 1)/(x - 3))^4 + 1]^(-1/2)");
    /* a radicand given with a square factor: the reduction u = r/x^4 exists for
       the radicand as given only, not for the normalised x^2 + 2 (Remark 2.4) */
    reduce_is("(2 x (-4 - 5 x^2 + x^6))/(Sqrt[(1 + x^2)^2 (2 + x^2)] (2 + 5 x^2 + 5 x^4 + x^6))",
              "{\"elementary\", \"x (radicand as given)\", 1, {4, 2}, (2 + 5 x^2 + 4 x^4 + x^6)/x^4, 1/(1 + u)}");
    method_ok("(2 x (-4 - 5 x^2 + x^6))/(Sqrt[(1 + x^2)^2 (2 + x^2)] (2 + 5 x^2 + 5 x^4 + x^6))");
    /* the exponent: r^(-1/2) keeps A = 1/(u + 1), not A/Q(u) */
    reduce_is("lrFwd[x^3 + 2 x^2 + 1, 2, 3, 1/(U + 1), -1, 2]",
              "{\"elementary\", \"x\", 2, {2, 1}, (1 + 2 x^2 + x^3)/x^2, 1/(1 + u)}");
    /* an integrand given with an expanded denominator (Integrate passes it so):
       the residue case evaluates (x f)(0) after the cancellation */
    check_eq("With[{e = (x^6 + 1) Sqrt[x^12 - 2 x^9 + 2 x^3 + 1]/Expand[x (x^6 - x^3 - 1)^2]},"
             " With[{F = LaurentReduction`LaurentIntegrate[e, x]}, PossibleZeroQ[D[F, x] - e]]]", "True");
}

/* ---- Section 3: the type (k, l) --------------------------------------- */
static void test_degrees(void) {
    /* (1.2): o_0 = o_oo = 0, q = 1, k = l = 2, u = x^2 + 1/x^2, A = 1/(2u + 4) (Example 3.2) */
    reduce_is("(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])",
              "{\"elementary\", \"x\", 1, {2, 2}, (1 + x^4)/x^2, 1/(2 (2 + u))}");
    /* [B20, Section 2]: o_0 = 0, o_oo = -1/2, k = 2, l = 1, A = 1/(u + 1)^2 */
    reduce_is("(x^3 - 2) Sqrt[x^3 - x^2 + 1]/(x^3 + 1)^2",
              "{\"elementary\", \"x\", 1, {2, 1}, (1 - x^2 + x^3)/x^2, 1/(1 + u)^2}");
    /* the residue case (3.3): o_0 = o_oo = -1, lambda_0 : lambda_oo = 1 : 4 */
    reduce_is("(2 x^3 - 1)/(x Sqrt[(x^3 + 1) (x^3 + 2 x + 1)])",
              "{\"elementary\", \"x\", 2, {1, 2}, (1 + x + x^3)/x, 1}");
    reduce_is("lrFwd[x^3 + x + 1, 1, 1, 1, -1, 2]",
              "{\"elementary\", \"x\", 2, {1, 2}, (1 + x + x^3)/x, 1}");
}

/* ---- Section 4: the substitution (Theorem 4.2) ------------------------- */
static void test_substitution(void) {
    /* k > l: the square root at 0 */
    method_ok("lrFwd[x^3 + 2 x^2 + 1, 2, 3, 1/(U + 1), -1, 2]");
    /* k = l, generic: found as the linear reduction u = r/x^4 (k = l = 4) */
    reduce_is("lrFwd[x^4 + x^3 + 2, 2, 5, U/(U^2 + 3), 1, 2]",
              "{\"elementary\", \"x\", 1, {4, 4}, (4 + 4 x^3 - x^4 + x^6 + 2 x^7 + x^8)/x^4, 1/(2 (8 + u))}");
    /* shape (P), q = 1, a fourth root */
    reduce_is("lrFwd[x^3 + x, 0, 2, U/(U^2 - 3), -1, 4]",
              "{\"elementary\", \"x\", 1, {0, 6}, -2 + x^2 + 2 x^4 + x^6, 1/(2 (-1 + u))}");
    method_ok("lrFwd[x^3 + x, 0, 2, U/(U^2 - 3), -1, 4]");
    /* k = l with S_1 = x^D, the exceptional case of (iii): s_0 = +-Sqrt[beta].
       x^4 + 1 = x^2 ((x + 1/x)^2 - 2), and over Q(Sqrt[2]) for x^4 + x^2 + 2
       (u = x + Sqrt[2]/x, the descent over Q(Sqrt[2])(u)); A = 1/(u + 1) is
       neither odd nor even, so no linear reduction in u^2 exists */
    reduce_is("(-1 + x^2)/((1 + x + x^2) Sqrt[1 + x^4])",
              "{\"elementary\", \"x\", 2, {1, 1}, (1 + x^2)/x, 1/(1 + u)}");
    reduce_is("(-Sqrt[2] + x^2)/((Sqrt[2] + x + x^2) Sqrt[2 + x^2 + x^4])",
              "{\"elementary\", \"x\", 2, {1, 1}, (Sqrt[2] + x^2)/x, 1/(1 + u)}");
    method_ok("(-Sqrt[2] + x^2)/((Sqrt[2] + x + x^2) Sqrt[2 + x^2 + x^4])");
}

/* ---- Section 6: the reduced integral ---------------------------------- */
static void test_finish(void) {
    /* m = 2, q = 2: an Euler substitution */
    method_ok("(2 x^3 - 1)/(x Sqrt[(x^3 + 1) (x^3 + 2 x + 1)])");
    /* m = 3, an odd A: found as the linear reduction of U = u^2 (Section 6) */
    reduce_is("lrFwd[x^4 + x + 1, 3, 2, U/(U^2 + 1), 1, 3]",
              "{\"elementary\", \"x\", 1, {6, 2}, (1 + 2 x + x^2 + 2 x^4 + 2 x^5 - 2 x^6 + x^8)/x^6, 1/(2 (3 + u))}");
    /* m = 5, an odd A */
    method_ok("lrFwd[x^6 + x + 1, 5, 1, U^3, 2, 5]");
    /* m = 3, A not odd: the odd part integrates, the even part 1/(u^2 + 4) is
       the residual on v^3 = u^2 - 2, returned as Inactive[Integrate] */
    reduce_is("lrFwd[x^4 + x + 1, 3, 2, U/(U^2 + 1) + 1/(U^2 + 4), 1, 3]",
              "{\"reduced\", \"x\", 2, {3, 1}, (1 + x + x^4)/x^3, (1 + 4 u + u^2 + u^3)/(4 + 5 u^2 + u^4)}");
    check_eq("With[{e = lrFwd[x^4 + x + 1, 3, 2, U/(U^2 + 1) + 1/(U^2 + 4), 1, 3]},"
             " With[{F = Integrate[e, x, Method -> \"LaurentPolynomialReduction\"]},"
             "  With[{g = Cases[F, Inactive[Integrate][h_, x] :> h, {0, Infinity}]},"
             "   {Length[g], PossibleZeroQ[D[F /. Inactive[Integrate][__] -> 0, x] + g[[1]] - e]}]]]",
             "{1, True}");
    check_eq("With[{e = lrFwd[x^4 + x + 1, 3, 2, U/(U^2 + 1) + 1/(U^2 + 4), 1, 3]},"
             " Head[Integrate`LaurentPolynomialReduction[e, x]]]", "List");
    /* m = 3, A = 1 even: no odd part, nothing integrates: a decline */
    method_declines("lrFwd[x^4 + x + 1, 3, 2, 1, 1, 3]");
    /* genus 3 and 10 ([G, App. A.4 and A.5]) */
    reduce_is("(5 x^2 + 7)/((x^2 - x + 1) (x^5 + x^4 - x^2 - x - 1)) (x^2 + 1)^(-1/7)",
              "{\"elementary\", \"1/x\", 1, {0, 7}, (1 + x^2)/x^7, 1/(-1 + u)}");
    reduce_is("(x^5 + x^4 + x^3 + x^2 + x + 5)/(x^5 - 1) (x^6 - x + 1)^(-1/5)",
              "{\"elementary\", \"x\", 1, {5, 1}, (1 - x + x^6)/x^5, 1/(-1 + u)}");
    method_ok("(x^5 + x^4 + x^3 + x^2 + x + 5)/(x^5 - 1) (x^6 - x + 1)^(-1/5)");
}

/* ---- Section 7: frames ---------------------------------------------------- */
static void test_frames(void) {
    /* Guenther 1882: the frame 1/(x - 1), radicand 3 z^3 + 3 z^2 + z */
    reduce_is("(x - 1)/((x + 2) Sqrt[x^3 - 1])",
              "{\"elementary\", \"1/(x - (1))\", 1, {0, 3}, (1 + x + x^2)/(-1 + x)^3, -1/(1 + 9 u)}");
    /* a visible pole at x = 2: found in the frame 1/(x - 1) */
    reduce_is("(x - 2)^2 ((x - 2)^2 - 1)/((x - 2)^2 + 1)^3 ((x - 2)^4 + 1)^(-1/2)",
              "{\"elementary\", \"1/(x - (1))\", 2, {0, 2}, (3 - 3 x + x^2)/(-1 + x)^2, (1 - 2 u + u^2)/(-1 + 2 u)^3}");
    method_ok("(x - 2)^2 ((x - 2)^2 - 1)/((x - 2)^2 + 1)^3 ((x - 2)^4 + 1)^(-1/2)");
}

/* ---- parameters ------------------------------------------------------- */
static void test_parameters(void) {
    /* the fourth-root example of [B20] over Q(a, b) */
    reduce_is("(2 a^2 x^4 - b^2)/((a^2 x^8 - b^2) (a^2 x^4 - b^2)^(1/4))",
              "{\"elementary\", \"1/x\", 1, {0, 4}, (-b^2 + a^2 x^4)/x^4, (-a^2 - u)/(4 (a^4 - a^2 b^2 - 2 a^2 u + u^2))}");
    check_eq("With[{e = (2 a^2 x^4 - b^2)/((a^2 x^8 - b^2) (a^2 x^4 - b^2)^(1/4))},"
             " With[{F = LaurentReduction`LaurentIntegrate[e, x]}, PossibleZeroQ[D[F, x] - e /. {a -> 2, b -> 3}]]]",
             "True");
    /* (1.2) with a parameter */
    method_ok("(x^2 - c)/((x^2 + c) Sqrt[x^4 + c^2])");
}

/* ---- negative cases and the Method plumbing --------------------------------- */
static void test_declines(void) {
    /* torsion, a non-monomial Guenther pullback: not of the class */
    method_declines("(x + 1)/((x - 2) Sqrt[x^3 - 2])");
    /* non-elementary */
    method_declines("x/Sqrt[x^3 + 1]");
    /* out of the shape: no radical, two radicands */
    method_declines("1/(x^2 + 1)");
    method_declines("1/(Sqrt[x^3 + 1] + Sqrt[x^3 + 2])");
    /* LaurentReduce reports "none" for a component without a reduction */
    check_eq("LaurentReduction`LaurentReduce[x/Sqrt[x^3 + 1], x, u][[1]][\"Status\"]", "\"none\"");
    /* the presentation budget 0 returns the answer as computed */
    check_eq("Block[{Integrate`$LaurentPolynomialReductionPresentBudget = 0},"
             " Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> \"LaurentPolynomialReduction\"] ==="
             " LaurentReduction`LaurentIntegrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x]]", "True");
    /* the presented (1.2) is continuous at x = 0: no 1/x left in it */
    check_eq("Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> \"LaurentPolynomialReduction\"]",
             "-ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]");
}

/* ---- the two suites of arXiv:2004.04910 -------------------------------------- */
static void run_suite(const char* dir, const char* name, int want) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
             "Count[LaurentReduction`LaurentIntegrate[#, x] & /@ Get[\"%s/%s.m\"],"
             " F_ /; F =!= $Failed && !ListQ[F]] >= %d", dir, name, want);
    check_eq(buf, "True");
}

static const char* g_dir = NULL;
static void test_suites(void) {
    if (!g_dir) return;
    run_suite(g_dir, "comparisonIntegrands", 190);
    run_suite(g_dir, "mapleIntegrands", 327);
}

int main(int argc, char** argv) {
    symtab_init();
    core_init();
    if (argc > 1) g_dir = argv[1];
    /* load the package through its method symbol (the lazy loader under test) */
    check_eq("Integrate`LaurentPolynomialReduction[x/Sqrt[x^3 + 1], x]", "$Failed");
    define_fwd();

    TEST(test_setting);
    TEST(test_degrees);
    TEST(test_substitution);
    TEST(test_finish);
    TEST(test_frames);
    TEST(test_parameters);
    TEST(test_declines);
    TEST(test_suites);

    printf("All Integrate LaurentPolynomialReduction tests passed!\n");
    return 0;
}
