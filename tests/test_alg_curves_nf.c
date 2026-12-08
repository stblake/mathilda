/* test_alg_curves_nf.c - IntegralBasis over number fields (Trager plan, P2b).
 *
 * IntegralBasis[f, {x, y}, Extension -> a] and
 * AlgebraicCurves`IntegralBasisData[F, {x, y}, {t, mu}] run van Hoeij's
 * algorithm over K = Q(t)/(mu) (src/alg_curves/ac_intbasis_nf.c), with the
 * fibres split into singular Puiseux classes and etale algebras
 * (ac_etale.c).  Checked here:
 *   - values derived by hand (singularities at conjugate points, Q(i), cube
 *     roots, a non-monic curve);
 *   - base change: a curve over Q keeps its Q basis over Q(a) (normalisation
 *     commutes with separable constant extension) -- including the deep
 *     degree-8 curve of Sqrt[x] Sqrt[1 + Sqrt[1 + x^3]], whose residue
 *     fields reach degree 24 over Q(Sqrt[2]);
 *   - an integrality oracle independent of the Puiseux engine: the
 *     characteristic polynomial of N/D, Res_y(f, D z - N), has its z^(n-j)
 *     coefficient divisible by D^n (D monic over K, so the division in x is
 *     exact with t a parameter, then reduced mod mu);
 *   - rejections (a coefficient outside the field, a non-squarefree curve);
 *   - leaks.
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

static void test_values(void) {
    EQ("IntegralBasis[y^2 - Sqrt[2] x^3 - 1, {x, y}, Extension -> Sqrt[2]]", "{1, y}");
    EQ("IntegralBasis[y^2 - (x - Sqrt[2])^3, {x, y}, Extension -> Sqrt[2]]", "{1, y/(-Sqrt[2] + x)}");
    EQ("IntegralBasis[y^2 - (x^2 - 2)^2 (x + 5), {x, y}, Extension -> Sqrt[2]]", "{1, y/(-2 + x^2)}");
    EQ("IntegralBasis[(y^2 - x^3)^2 - I x^7, {x, y}, Extension -> I]", "{1, y/x, y^2/x^3, (-x^3 y + y^3)/x^5}");
    EQ("IntegralBasis[y^3 - 2^(1/3) x^7, {x, y}, Extension -> 2^(1/3)]", "{1, y/x^2, y^2/x^4}");
    EQ("IntegralBasis[y^2 - (x - Sqrt[2])^2 (x - Sqrt[3]), {x, y}, Extension -> Sqrt[2] + Sqrt[3]]",
       "{1, y/(-Sqrt[2] + x)}");
    EQ("IntegralBasis[Sqrt[2] x y^2 - x^2 - 1, {x, y}, Extension -> Sqrt[2]]", "{1, Sqrt[2] x y}");
    /* a node at x = Sqrt[2] with tangents of slope +-(2 Sqrt[2] + 5)^(1/2): an
     * ordinary point whose slopes are not in K (the etale tangent-cone path) */
    EQ("IntegralBasis[y^2 - (x - Sqrt[2])^2 (x + 5), {x, y}, Extension -> Sqrt[2]]", "{1, y/(-Sqrt[2] + x)}");
    /* the data form, reduced mod mu */
    EQ("AlgebraicCurves`IntegralBasisData[(y^2 - x^3)^2 - t x^7, {x, y}, {t, t^2 - 2}]",
       "{{1, 1}, {y, x}, {y^2, x^3}, {-x^3 y + y^3, x^5}}");
    EQ("AlgebraicCurves`IntegralBasisData[y^2 - (x - t)^3, {x, y}, {t, t^2 - 2}]", "{{1, 1}, {y, -t + x}}");
}

static const char* DEFS =
    "nfIntQ[f_, nn_, dd_, t_, mu_] := Module[{n = Exponent[f, y], r},"
    "  r = PolynomialRemainder[Expand[Resultant[f, dd z - nn, y]], mu, t];"
    "  And @@ (PolynomialRemainder[Expand[PolynomialRemainder[#, Expand[dd^n], x]], mu, t] === 0 & /@ CoefficientList[r, z])];"
    "nfAllIntQ[f_, mu_] := And @@ (nfIntQ[f, #[[1]], #[[2]], t, mu] & /@ AlgebraicCurves`IntegralBasisData[f, {x, y}, {t, mu}]);"
    "dens[f_, a_] := Exponent[Denominator[Together[#]], x] & /@ IntegralBasis[f, {x, y}, Extension -> a];"
    "densQ[f_] := Exponent[Denominator[Together[#]], x] & /@ IntegralBasis[f, {x, y}];"
    "True";

static void test_oracle(void) {
    EQ(DEFS, "True");
    /* the oracle rejects a non-integral element */
    EQ("nfIntQ[y^2 - (x - t)^3, y, (x - t)^2, t, t^2 - 2]", "False");
    EQ("nfAllIntQ[y^2 - (x - t)^3, t^2 - 2]", "True");
    EQ("nfAllIntQ[(y^2 - x^3)^2 - t x^7, t^2 - 2]", "True");
    EQ("nfAllIntQ[y^3 - t x^2 (x - t)^2 (x + 1), t^2 - 3]", "True");
    EQ("nfAllIntQ[(y^2 - t x^3)^2 - x^7, t^3 - 2]", "True");
    EQ("nfAllIntQ[y^2 - (x^2 - t)^2 (x + t), t^2 + 1]", "True");
    EQ("nfAllIntQ[y^4 - t x^3 (x - 1)^3, t^2 - 2]", "True");
}

static void test_base_change(void) {
    EQ("dens[#, Sqrt[2]] === densQ[#] & /@ {(y^2 - x^3)^3 - x^10, (y^3 - x^4)^2 - x^9 y, y^6 - x^5 (x - 1)^7,"
       " (y^2 - x^5)^3 - x^16, y^3 - x^2 (x - 1)^2 (x + 1)}", "{True, True, True, True, True}");
    EQ("dens[(y^2 - x^3)^2 - x^7, I] === densQ[(y^2 - x^3)^2 - x^7]", "True");
    EQ("dens[y^3 + 2 x^3 y - x^7, 2^(1/3)] === densQ[y^3 + 2 x^3 y - x^7]", "True");
    /* the deep curve: residue fields of degree 24 over Q(Sqrt[2]) */
    EQ("Module[{F8 = Get[\"tests/data/alg_curves_F8.m\"]},"
       " (Exponent[Denominator[Together[#]], x] & /@ IntegralBasis[F8, {x, yq}, Extension -> Sqrt[2]]) ==="
       " (Exponent[Denominator[Together[#]], x] & /@ IntegralBasis[F8, {x, yq}])]", "True");
}

static void test_rejections(void) {
    test_mute_messages();
    EQ("Check[IntegralBasis[y^2 - Sqrt[3] x^3, {x, y}, Extension -> Sqrt[2]], bad, IntegralBasis::extn]", "bad");
    EQ("Check[AlgebraicCurves`IntegralBasisData[(y - t)^2, {x, y}, {t, t^2 - 2}], bad]", "bad");
    EQ("Head[Quiet[IntegralBasis[y^2 - Sqrt[3] x^3, {x, y}, Extension -> Sqrt[2]]]]", "IntegralBasis");
}

static void test_leaks(void) {
    assert_eval_leak_free("IntegralBasis[(y^2 - x^3)^2 - I x^7, {x, y}, Extension -> I]");
    assert_eval_leak_free("IntegralBasis[y^2 - (x - Sqrt[2])^2 (x + 5), {x, y}, Extension -> Sqrt[2]]");
    assert_eval_leak_free("Quiet[IntegralBasis[y^2 - Sqrt[3] x^3, {x, y}, Extension -> Sqrt[2]]]");
    assert_eval_leak_free("IntegralBasis[y^3 - x^2 (x - 1)^2 (x + 1), {x, y}]");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();          /* chdir to the repo root (Get of the data file) */
#ifdef USE_FLINT
    TEST(test_values);
    TEST(test_oracle);
    TEST(test_base_change);
    TEST(test_rejections);
    TEST(test_leaks);
#endif
    ac_cache_clear();
    printf("All alg_curves nf tests passed!\n");
    return 0;
}
