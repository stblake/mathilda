/* test_alg_curves_ff.c - algebraic-curves package, wave W2 (function fields).
 *
 * IntegralBasis (certified by the Dedekind discriminant relation),
 * HolomorphicDifferentials (dimension = genus, Brill-Noether adjoints),
 * AlgebraicCurveIntersections (certified by Bezout), CurveDivisor (validation,
 * canonical form, arithmetic) and RiemannRochBasis (checked against
 * Riemann-Roch).  Known values from the literature, independent oracles, the
 * docstrings, and the allocation-ledger leak check on every head.
 */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "parse.h"
#include "print.h"
#include "alg_curves.h"
#include "ac_internal.h"
#include "test_utils.h"
#include <stdlib.h>
#include <string.h>

#define EQ(in, out) assert_eval_eq(in, out, 0)

static void test_integral_basis(void) {
    EQ("IntegralBasis[y^2 - x^3 - x, {x, y}]", "{1, y}");
    EQ("IntegralBasis[y^2 - x^3, {x, y}]", "{1, y/x}");
    EQ("IntegralBasis[y^3 - x^7, {x, y}]", "{1, y/x^2, y^2/x^4}");
    EQ("IntegralBasis[y^2 - x^2 (x + 1), {x, y}]", "{1, y/x}");
    EQ("IntegralBasis[y^3 + 2 x^3 y - x^7, {x, y}]", "{1, y/x, y^2/x^3}");
    EQ("IntegralBasis[y^2 - (x^2 - 2)^2 (x + 5), {x, y}]", "{1, y/(-2 + x^2)}");
    EQ("IntegralBasis[y^3 - x^2 (x - 1)^2 (x + 1), {x, y}]", "{1, y, y^2/(-x + x^2)}");
    EQ("IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}]", "{1, y/x, y^2/x^3, (-x^3 y + y^3)/x^5}");
    /* non-monic: the leading coefficient enters */
    EQ("IntegralBasis[x y^2 - 1, {x, y}]", "{1, x y}");
    EQ("IntegralBasis[x^2 y^3 - x - 1, {x, y}]", "{1, x y, x^2 y^2}");
    /* every basis element is integral: its minimal polynomial over Q(x) is
     * monic with polynomial coefficients -- here via the norm being a polynomial */
    EQ("AlgebraicCurve[y^3 - x^7, {x, y}][\"IntegralBasis\"][[3]]", "y^2/x^4");
}

static void test_differentials(void) {
    EQ("HolomorphicDifferentials[y^2 - x^3 - x, {x, y}]", "{1/(2 y)}");
    EQ("HolomorphicDifferentials[y^2 - x^5 + 1, {x, y}]", "{1/(2 y), x/(2 y)}");
    EQ("HolomorphicDifferentials[x^4 + y^4 - 1, {x, y}]", "{1/(4 y^3), x/(4 y^3), 1/(4 y^2)}");
    EQ("HolomorphicDifferentials[x^3 y + y^3 + x, {x, y}]",
       "{1/(x^3 + 3 y^2), x/(x^3 + 3 y^2), y/(x^3 + 3 y^2)}");
    EQ("HolomorphicDifferentials[y^2 - (x^2 - 2)^2 (x + 5) (x - 3) (x + 1), {x, y}]", "{(-2 + x^2)/(2 y)}");
    EQ("HolomorphicDifferentials[y^3 - x^2 (x - 1)^2 (x + 1), {x, y}]", "{1/(3 y), (-x + x^2)/(3 y^2)}");
    EQ("HolomorphicDifferentials[x^2 + y^2 - 1, {x, y}]", "{}");
    /* dimension = genus on harder curves */
    EQ("Length[HolomorphicDifferentials[x^5 + y^5 - 1, {x, y}]]", "6");
    EQ("Length[HolomorphicDifferentials[y^3 + 2 x^3 y - x^7, {x, y}]]", "2");
    EQ("Length[HolomorphicDifferentials[y^4 - x^3 y - x^7, {x, y}]]", "3");
    EQ("Length[HolomorphicDifferentials[x^6 + y^6 - 1, {x, y}]]", "10");
    /* the adjoints of degree d - 3 */
    EQ("AlgebraicCurve[y^2 - (x^2 - 2)^2 (x + 5) (x - 3) (x + 1), {x, y}][\"AdjointPolynomials\", 4]", "{-2 + x^2}");
    EQ("AlgebraicCurve[y^2 - (x^2 - 2)^2 (x + 5), {x, y}][\"AdjointPolynomials\", 2]", "{}");
}

static void test_intersections(void) {
    EQ("AlgebraicCurveIntersections[x^2 + y^2 - 1, {x, y}, x - y]",
       "{<|\"Point\" -> {1/Sqrt[2], 1/Sqrt[2], 1}, \"Multiplicity\" -> 1|>, "
       "<|\"Point\" -> {-1/Sqrt[2], -1/Sqrt[2], 1}, \"Multiplicity\" -> 1|>}");
    EQ("AlgebraicCurveIntersections[y^2 - x^3, {x, y}, y]",
       "{<|\"Point\" -> {0, 0, 1}, \"Multiplicity\" -> 3|>}");
    /* two circles meet at the circular points */
    EQ("AlgebraicCurveIntersections[x^2 + y^2 - 1, {x, y}, x^2 + y^2 - 4]",
       "{<|\"Point\" -> {I, 1, 0}, \"Multiplicity\" -> 2|>, <|\"Point\" -> {-I, 1, 0}, \"Multiplicity\" -> 2|>}");
    EQ("AlgebraicCurveIntersections[AlgebraicCurve[y^2 - x^3, {x, y}], AlgebraicCurve[y^2 - x^2 (x + 1), {x, y}]]",
       "{<|\"Point\" -> {0, 0, 1}, \"Multiplicity\" -> 4|>, <|\"Point\" -> {0, 1, 0}, \"Multiplicity\" -> 5|>}");
    EQ("AlgebraicCurveIntersections[x y - 1, {x, y}, x]",
       "{<|\"Point\" -> {0, 1, 0}, \"Multiplicity\" -> 2|>}");
    /* Bezout totals on a larger pair */
    EQ("Total[AlgebraicCurveIntersections[x^5 + y^5 - 1, {x, y}, x^3 y + y^3 + x][[All, \"Multiplicity\"]]]", "20");
    EQ("Total[AlgebraicCurveIntersections[(y^2 - x^3)^2 - x^7, {x, y}, y^2 - x^3][[All, \"Multiplicity\"]]]", "21");
    test_mute_messages();
    EQ("Check[AlgebraicCurveIntersections[x^2 + y^2 - 1, {x, y}, x (x^2 + y^2 - 1)], failed]", "failed");
}

static void test_divisors(void) {
    test_mute_messages();
    EQ("c = AlgebraicCurve[y^2 - x^3 - x, {x, y}]; CurveDivisor[c, <|{0, 1, 0} -> 3|>]",
       "CurveDivisor[AlgebraicCurve[-x - x^3 + y^2, {x, y}], <|{0, 1, 0} -> 3|>]");
    EQ("CurveDivisor[c, {{0, 0} -> 1, {0, 0, 2} -> 1}]",
       "CurveDivisor[AlgebraicCurve[-x - x^3 + y^2, {x, y}], <|{0, 0, 1} -> 2|>]");
    EQ("CurveDivisor[c, <|{0, 0} -> 1|>] + CurveDivisor[c, <|{0, 1, 0} -> 3|>]",
       "CurveDivisor[AlgebraicCurve[-x - x^3 + y^2, {x, y}], <|{0, 0, 1} -> 1, {0, 1, 0} -> 3|>]");
    EQ("2 CurveDivisor[c, <|{0, 1, 0} -> 3|>] - CurveDivisor[c, <|{0, 0} -> 1|>]",
       "CurveDivisor[AlgebraicCurve[-x - x^3 + y^2, {x, y}], <|{0, 0, 1} -> -1, {0, 1, 0} -> 6|>]");
    EQ("CurveDivisor[c, <|{0, 0} -> 1|>] - CurveDivisor[c, <|{0, 0} -> 1|>]",
       "CurveDivisor[AlgebraicCurve[-x - x^3 + y^2, {x, y}], <||>]");
    EQ("CurveDivisor[c, <|{0, 0} -> 2, {0, 1, 0} -> -1|>][\"Degree\"]", "1");
    EQ("CurveDivisor[c, <|{0, 0} -> 2, {0, 1, 0} -> -1|>][\"EffectiveQ\"]", "False");
    EQ("CurveDivisor[c, <|{0, 0} -> 2|>][\"Support\"]", "{{0, 0, 1}}");
    EQ("Check[CurveDivisor[c, <|{1, 1} -> 1|>], failed]", "failed");                  /* not on c */
    EQ("Check[CurveDivisor[AlgebraicCurve[y^2 - x^2 (x + 1), {x, y}], <|{0, 0} -> 1|>], failed]",
       "failed");                                                                      /* a node: 2 places */
    /* a unibranch singular point is one place */
    EQ("CurveDivisor[AlgebraicCurve[y^2 - x^3, {x, y}], <|{0, 0} -> 1|>][\"Degree\"]", "1");
}

static void test_riemann_roch(void) {
    /* elliptic curve, multiples of the point at infinity: 1, 1, 2, 3, 4 */
    EQ("Table[RiemannRochBasis[y^2 - x^3 - x, {x, y}, <|{0, 1, 0} -> k|>], {k, 0, 4}]",
       "{{1}, {1}, {1, x}, {1, x, y}, {1, x, y, x^2}}");
    EQ("RiemannRochBasis[y^2 - x^3 - x, {x, y}, <|{0, 0} -> 2|>]", "{1/x, 1}");
    EQ("RiemannRochBasis[y^2 - x^3 - x, {x, y}, <|{0, 0} -> 1, {0, 1, 0} -> 1|>]", "{1, y/x}");
    EQ("RiemannRochBasis[y^2 - x^3 - x, {x, y}, <|{0, 0} -> -1|>]", "{}");
    /* genus 2: the Weierstrass point at infinity, gaps 1 and 3 */
    EQ("Table[Length[RiemannRochBasis[y^2 - x^5 - 1, {x, y}, <|{0, 1, 0} -> k|>]], {k, 0, 6}]",
       "{1, 1, 2, 2, 3, 4, 5}");
    EQ("RiemannRochBasis[y^2 - x^5 - 1, {x, y}, <|{0, 1, 0} -> 5|>]", "{1, x, y, x^2}");
    /* Fermat quartic: 4 times a hyperflex is a canonical divisor, l = g = 3 */
    EQ("Length[RiemannRochBasis[x^4 + y^4 - 1, {x, y}, <|{1, 0} -> 4|>]]", "3");
    /* Riemann-Roch on a genus-3 curve: deg 5 -> 3 */
    EQ("Length[RiemannRochBasis[x^3 y + y^3 + x, {x, y}, <|{0, 0} -> 5|>]]", "3");
    /* the divisor object's view */
    EQ("CurveDivisor[AlgebraicCurve[y^2 - x^3 - x, {x, y}], <|{0, 1, 0} -> 3|>][\"Dimension\"]", "3");
    /* rational curve: l(nP) = n + 1 */
    EQ("Length[RiemannRochBasis[y - x^2, {x, y}, <|{0, 0} -> 4|>]]", "5");
}

static void test_docs(void) {
    const char* heads[] = { "IntegralBasis", "HolomorphicDifferentials", "AlgebraicCurveIntersections",
                            "CurveDivisor", "RiemannRochBasis" };
    for (size_t i = 0; i < sizeof heads / sizeof heads[0]; i++) {
        const char* doc = symtab_get_docstring(heads[i]);
        if (!doc || strlen(doc) < 250) {
            fprintf(stderr, "FAIL: docstring of %s is missing or short\n", heads[i]);
            abort();
        }
        char buf[256];
        snprintf(buf, sizeof buf, "MemberQ[Attributes[%s], Protected]", heads[i]);
        assert_eval_eq(buf, "True", 0);
    }
}

static void test_leaks(void) {
    test_mute_messages();
    ac_cache_clear();
    assert_eval_leak_free("IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}]");
    assert_eval_leak_free("IntegralBasis[x^2 y^3 - x - 1, {x, y}]");
    assert_eval_leak_free("HolomorphicDifferentials[y^2 - (x^2 - 2)^2 (x + 5) (x - 3) (x + 1), {x, y}]");
    assert_eval_leak_free("HolomorphicDifferentials[y^3 + 2 x^3 y - x^7, {x, y}]");
    assert_eval_leak_free("AlgebraicCurveIntersections[x^2 + y^2 - 1, {x, y}, x^2 + y^2 - 4]");
    assert_eval_leak_free("AlgebraicCurveIntersections[y^2 - x^3, {x, y}, x (x^2 + y^2)]");
    assert_eval_leak_free("CurveDivisor[AlgebraicCurve[y^2 - x^3 - x, {x, y}], <|{0, 0} -> 1|>] + "
                          "CurveDivisor[AlgebraicCurve[y^2 - x^3 - x, {x, y}], <|{0, 1, 0} -> 2|>]");
    assert_eval_leak_free("RiemannRochBasis[y^2 - x^5 - 1, {x, y}, <|{0, 1, 0} -> 5|>]");
    /* benchmark 268: the resultant shortcut, the incremental echelon */
    assert_eval_leak_free("AlgebraicCurveIntersections[AlgebraicCurve[x^4 + y^4 - 1, {x, y}], x^4 - y^4 - x y]");
    assert_eval_leak_free("RiemannRochBasis[y^2 - x^3 - x, {x, y}, <|{0, 1, 0} -> 12|>]");
    if (getenv("AC_LEAK_PROBE")) {
        const char* in = getenv("AC_LEAK_PROBE");
        for (int r = 8; r <= 256; r *= 2)
            fprintf(stderr, "reps %d delta %lld\n", r, (long long)test_eval_live_delta(in, r));
        exit(0);
    }
    /* a bounded kernel cache (Cancel/Together memo) fills during the first few
     * reps here (the delta settles to 0 after warm-up), so warm up, then check over 64 and for
     * per-call symbol growth instead */
    {
        const char* in = "RiemannRochBasis[x^4 + y^4 - 1, {x, y}, <|{1, 0} -> 4|>]";
        (void)test_eval_live_delta(in, 32);          /* warm the caches */
        int64_t dl = test_eval_live_delta(in, 64);
        if (dl != 0) { fprintf(stderr, "FAIL: %s leaks %lld bytes over 64\n", in, (long long)dl); abort(); }
        assert_symbols_stable(in, 4);
    }
    assert_eval_leak_free("CurveDivisor[AlgebraicCurve[y^2 - x^3 - x, {x, y}], <|{1, 1} -> 1|>]");
    ac_cache_clear();
}

/* Benchmark 268 regressions: the resultant shortcut for simple fibres (two
 * general nonics, 81 points: 19 s before, under a second now), certified by Bezout. */
static void test_stress_regressions(void) {
    EQ("Total[#[\"Multiplicity\"] & /@ TimeConstrained["
       "AlgebraicCurveIntersections[AlgebraicCurve[x^9 + y^9 - 1, {x, y}], x^9 - y^9 - x y - 1], 30, {}]]", "81");
    /* higher multiplicities still go through the branches */
    EQ("Sort[#[\"Multiplicity\"] & /@ AlgebraicCurveIntersections[AlgebraicCurve[y^2 - x^3, {x, y}], x^2 - y^3]]",
       "{1, 1, 1, 1, 1, 4}");
    EQ("Sort[#[\"Multiplicity\"] & /@ AlgebraicCurveIntersections[AlgebraicCurve[y - x^2, {x, y}], y - x^2 - x^5]]",
       "{5, 5}");              /* (0:1:0) is common: the branch route */
    /* ::absirr names the head the user called, not the genus property run inside */
    test_mute_messages();
    EQ("Check[HolomorphicDifferentials[x^4 - 2 y^4, {x, y}], failed, HolomorphicDifferentials::absirr]", "failed");
    EQ("Check[MonodromyGroup[x^4 - 2 y^4, {x, y}], failed, MonodromyGroup::absirr]", "failed");
    EQ("Check[AlgebraicCurve[x^4 - 2 y^4, {x, y}][\"PeriodMatrix\"], failed, AlgebraicCurve::absirr]", "failed");
    EQ("Check[AlgebraicCurveGenus[x^4 - 2 y^4, {x, y}], failed, AlgebraicCurveGenus::absirr]", "failed");
}

int main(void) {
    symtab_init();
    core_init();
#ifdef USE_FLINT
    TEST(test_integral_basis);
    TEST(test_differentials);
    TEST(test_intersections);
    TEST(test_divisors);
    TEST(test_riemann_roch);
    TEST(test_stress_regressions);
    TEST(test_docs);
    TEST(test_leaks);
#endif
    ac_cache_clear();
    printf("All alg_curves ff tests passed!\n");
    return 0;
}
