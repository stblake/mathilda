/* test_alg_curves_modp.c - IntegralBasis over GF(p) (Trager plan, P3).
 *
 * IntegralBasis[c, Modulus -> p] runs the van Hoeij loop over GF(p) with
 * Duval's Puiseux expansions in GF(p^k) residue fields (AC_NF_KIND_FQ).  Checked
 * here:
 *   - exact values on small curves, by hand;
 *   - rejected primes (::modp) and malformed options;
 *   - at good primes the denominators equal the Q basis's reduced mod p
 *     (curves whose Q denominators are monic, so reduction is exact);
 *   - at a bad prime (the singularities change mod p) the index grows;
 *   - a brute-force oracle independent of the Puiseux engine, on monic curves:
 *     every element is integral (Res_y(f, D z - N) has its z^(n-j) coefficient
 *     divisible by D^n), and, at every prime x - r of GF(p)[x], no
 *     (b_d + sum_(i<d) c_i b_i)/(x - r) with c_i in GF(p) is integral -- van
 *     Hoeij's maximality criterion, enumerated exhaustively;
 *   - extension residue fields GF(p^k), k > 1 (irreducible primes of degree 2,
 *     singular points with conjugate y-coordinates);
 *   - leak check.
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
    EQ("IntegralBasis[y^2 - x^3, {x, y}, Modulus -> 7]", "{1, y/x}");
    EQ("IntegralBasis[y^3 - y - x, {x, y}, Modulus -> 5]", "{1, y, y^2}");
    EQ("IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}, Modulus -> 11]",
       "{1, y/x, y^2/x^3, (10 x^3 y + y^3)/x^5}");
    EQ("AlgebraicCurve[(y^2 - x^3)^2 - x^7, {x, y}][\"IntegralBasisData\", Modulus -> 13]",
       "{{1, 1}, {y, x}, {y^2, x^3}, {12 x^3 y + y^3, x^5}}");
    EQ("IntegralBasis[y^3 + x y + x^3, {x, y}, Modulus -> 7]", "{1, y, y^2/x}");
    /* non-monic: w = a y, reduced */
    EQ("IntegralBasis[x y^2 - x^2 - 1, {x, y}, Modulus -> 5]", "{1, x y}");
    /* x^2 + 1 is prime mod 3 (a degree-2 residue field), splits mod 5 */
    EQ("IntegralBasis[y^2 - (x^2 + 1)^3 (x - 2), {x, y}, Modulus -> 3]", "{1, y/(1 + x^2)}");
    /* mod 5 also x - 2 = x + 3 is a factor of x^2 + 1: a bad prime */
    EQ("IntegralBasis[y^2 - (x^2 + 1)^3 (x - 2), {x, y}, Modulus -> 5]", "{1, y/(3 + x + 3 x^2 + x^3)}");
    /* Modulus -> 0 is the rational basis */
    EQ("IntegralBasis[y^2 - x^3, {x, y}, Modulus -> 0]", "{1, y/x}");
}

static void test_rejections(void) {
    test_mute_messages();
    EQ("Check[IntegralBasis[y^2 - x^3, {x, y}, Modulus -> 2], bad, IntegralBasis::modp]", "bad");
    EQ("Check[IntegralBasis[y^3 - x^7, {x, y}, Modulus -> 3], bad, IntegralBasis::modp]", "bad");
    EQ("Check[IntegralBasis[y^2 - x^3, {x, y}, Modulus -> 9], bad, IntegralBasis::modp]", "bad");
    EQ("Check[IntegralBasis[y^2 - x^3, {x, y}, Modulus -> -5], bad, IntegralBasis::modp]", "bad");
    EQ("Check[IntegralBasis[y^2 - x^3, {x, y}, Modulus -> a], bad, IntegralBasis::modp]", "bad");
    /* leading coefficient 5 x vanishes mod 5 */
    EQ("Check[IntegralBasis[5 x y^2 - x - 1, {x, y}, Modulus -> 5], bad, IntegralBasis::modp]", "bad");
    /* y^2 - x^3 - 7 x^2 ... ; y^2 - 7 (x^3 + 1) is 0 mod 7 in y: not squarefree */
    EQ("Check[IntegralBasis[y^2 - 49 x^3 - 7, {x, y}, Modulus -> 7], bad, IntegralBasis::modp]", "bad");
    EQ("Check[IntegralBasis[y^2 - x^3, {x, y}, Method -> foo, Foo -> 1], bad]", "bad");
    EQ("Check[IntegralBasis[y^2 - x^3, {x, y}, Foo -> 3], bad, IntegralBasis::optx]", "bad");
    /* unevaluated on rejection */
    EQ("Head[Quiet[IntegralBasis[y^2 - x^3, {x, y}, Modulus -> 2]]]", "IntegralBasis");
}

/* Denominators of the Q basis vs the GF(p) basis. */
static const char* DEFS =
    "agreeQ[f_, p_] := Module[{q = AlgebraicCurve[f, {x, y}][\"IntegralBasisData\"],"
    "    m = AlgebraicCurve[f, {x, y}][\"IntegralBasisData\", Modulus -> p]},"
    "  Length[q] == Length[m] && And @@ MapThread[PolynomialMod[#1[[2]] - #2[[2]], p] === 0 &, {q, m}]];"
    "indexDeg[f_, p_] := Total[Exponent[#[[2]], x] & /@ AlgebraicCurve[f, {x, y}][\"IntegralBasisData\", Modulus -> p]];"
    "indexDegQ[f_] := Total[Exponent[#[[2]], x] & /@ AlgebraicCurve[f, {x, y}][\"IntegralBasisData\"]];"
    /* N/D integral over GF(p)[x] for monic f of degree n in y */
    "intQ[f_, nn_, dd_, p_] := Module[{n = Exponent[f, y], r},"
    "  r = PolynomialMod[Resultant[f, dd z - nn, y], p];"
    "  And @@ (PolynomialRemainder[#, dd^n, x, Modulus -> p] === 0 & /@ CoefficientList[r, z])];"
    /* exhaustive maximality at the linear primes x - r */
    "maxQ[f_, p_] := maxBQ[f, p, AlgebraicCurve[f, {x, y}][\"IntegralBasisData\", Modulus -> p]];"
    "maxBQ[f_, p_, b_] := Module[{n, ok = True},"
    "  n = Length[b];"
    "  Do[Module[{dd = b[[d + 1, 2]], cs},"
    "     cs = Tuples[Range[0, p - 1], d];"
    "     Do[Module[{num = b[[d + 1, 1]] + Sum[c[[i + 1]] b[[i + 1, 1]] PolynomialQuotient[dd, b[[i + 1, 2]], x, Modulus -> p], {i, 0, d - 1}]},"
    "         If[intQ[f, PolynomialMod[num, p], PolynomialMod[dd (x - r), p], p], ok = False]],"
    "       {c, cs}, {r, 0, p - 1}]],"
    "    {d, 1, n - 1}];"
    "  ok];"
    "allIntQ[f_, p_] := And @@ (intQ[f, #[[1]], #[[2]], p] & /@ AlgebraicCurve[f, {x, y}][\"IntegralBasisData\", Modulus -> p]);";

static void test_good_primes(void) {
    EQ("ToExpression[\"" "\"]; True", "True");
    {
        char* buf = malloc(strlen(DEFS) + 16);
        strcpy(buf, DEFS);
        strcat(buf, " True");
        EQ(buf, "True");
        free(buf);
    }
    EQ("agreeQ[y^2 - x^3, #] & /@ {5, 7, 11, 13}", "{True, True, True, True}");
    EQ("agreeQ[y^3 - x^7, #] & /@ {5, 7, 11}", "{True, True, True}");
    EQ("agreeQ[(y^2 - x^3)^2 - x^7, #] & /@ {5, 7, 11}", "{True, True, True}");
    EQ("agreeQ[y^3 + 2 x^3 y - x^7, #] & /@ {7, 11, 13}", "{True, True, True}");
    /* ... but 5 is bad for it: disc = -x^9 (32 + 27 x^5) = -2 x^9 (1 + x)^5 mod 5,
     * a new singular point at x = -1 (delta 2) */
    EQ("{indexDegQ[y^3 + 2 x^3 y - x^7], indexDeg[y^3 + 2 x^3 y - x^7, 5]}", "{4, 6}");
    EQ("agreeQ[y^2 - (x^2 - 2)^2 (x + 5), #] & /@ {5, 11, 13}", "{True, True, True}");
    EQ("agreeQ[y^3 - x^2 (x - 1)^2 (x + 1), #] & /@ {5, 7, 11}", "{True, True, True}");
    EQ("agreeQ[x^4 + y^4 - 1, #] & /@ {5, 7}", "{True, True}");
    EQ("agreeQ[y^4 - x^3 y - x^7, #] & /@ {5, 7}", "{True, True}");
    /* bad primes: the singularities change, the index grows */
    EQ("{indexDegQ[y^2 - (x^2 + 1)^3 (x - 2)], indexDeg[y^2 - (x^2 + 1)^3 (x - 2), 5]}", "{2, 3}");
    EQ("{indexDegQ[y^2 - x (x - 3)^2], indexDeg[y^2 - x (x - 3)^2, 3]}", "{1, 1}");
    EQ("{indexDegQ[y^2 - x^2 (x - 5)], indexDeg[y^2 - x^2 (x - 5), 5]}", "{1, 1}");
    EQ("{indexDegQ[y^2 - (x^2 - 7) (x^3 + 1)], indexDeg[y^2 - (x^2 - 7) (x^3 + 1), 7]}", "{0, 1}");
}

static void test_brute_force(void) {
    EQ("allIntQ[y^2 - x^3, 5]", "True");
    EQ("maxQ[y^2 - x^3, 5]", "True");
    EQ("allIntQ[y^3 - x^7, 5]", "True");
    EQ("maxQ[y^3 - x^7, 5]", "True");
    EQ("allIntQ[y^3 - x^2 (x - 1)^2 (x + 1), 5]", "True");
    EQ("maxQ[y^3 - x^2 (x - 1)^2 (x + 1), 5]", "True");
    EQ("allIntQ[y^2 - (x^2 + 1)^3 (x - 2), 5]", "True");
    EQ("maxQ[y^2 - (x^2 + 1)^3 (x - 2), 5]", "True");
    EQ("allIntQ[y^3 + 2 x^3 y - x^7, 5]", "True");
    EQ("maxQ[y^3 + 2 x^3 y - x^7, 5]", "True");
    EQ("allIntQ[(y^2 - x^3)^2 - x^7, 7]", "True");
    EQ("allIntQ[y^2 - (x^2 - 7) (x^3 + 1), 7]", "True");
    EQ("maxQ[y^2 - (x^2 - 7) (x^3 + 1), 7]", "True");
    /* the brute force catches a non-maximal order: the power basis of the cusp */
    EQ("intQ[y^2 - x^3, y, x, 5]", "True");
    EQ("intQ[y^2 - x^3, y, x^2, 5]", "False");
    /* ... and maxBQ rejects a non-maximal order (the power basis {1, y}, or
     * {1, y/x} on y^2 - x^5 where y/x^2 is integral) */
    EQ("maxBQ[y^2 - x^3, 5, {{1, 1}, {y, 1}}]", "False");
    EQ("maxBQ[y^2 - x^5, 7, {{1, 1}, {y, x}}]", "False");
    EQ("maxBQ[y^2 - x^5, 7, {{1, 1}, {y, x^2}}]", "True");
}

static void test_extension_fields(void) {
    /* singular points over GF(p^2): x^2 + 1 prime mod 7 and mod 3, conjugate y */
    EQ("IntegralBasis[y^2 - (x^2 + 1)^2 (x - 3), {x, y}, Modulus -> 7]", "{1, y/(1 + x^2)}");
    EQ("IntegralBasis[y^3 - (x^2 + 1)^2, {x, y}, Modulus -> 7]", "{1, y, y^2/(1 + x^2)}");
    EQ("allIntQ[y^3 - (x^2 + 1)^2, 7]", "True");
    /* a node whose tangent directions are conjugate over GF(7): y^2 - 3 x^2 (3 not a square mod 7) */
    EQ("IntegralBasis[y^2 - 3 x^2 - x^3, {x, y}, Modulus -> 7]", "{1, y/x}");
    EQ("allIntQ[y^2 - 3 x^2 - x^3, 7]", "True");
    EQ("maxQ[y^2 - 3 x^2 - x^3, 7]", "True");
    /* singular point with y0 in GF(p^2): (y^2 - 3)^2 - x^3 mod 7 */
    EQ("agreeQ[(y^2 - 3)^2 - x^3, 7]", "True");
    EQ("allIntQ[(y^2 - 3)^2 - x^3, 7]", "True");
}

/* c["PlaceCounts", r, Modulus -> p]: degree-1 places over GF(p^k) */
static void test_place_counts(void) {
    /* #E(GF(5)) = 9, #E(GF(25)) = 27 (a_5 = -3) */
    EQ("AlgebraicCurve[y^2 - x^3 - x - 1, {x, y}][\"PlaceCounts\", 2, Modulus -> 5]", "{9, 27}");
    /* genus 0 -- smooth, nodal, cuspidal, singular at infinity -- is p^k + 1:
     * the bad fibres (and x = oo) go through the Puiseux branches */
    EQ("AlgebraicCurve[y^2 - x^2 - 1, {x, y}][\"PlaceCounts\", 3, Modulus -> 7]", "{8, 50, 344}");
    EQ("AlgebraicCurve[y^2 - x^3, {x, y}][\"PlaceCounts\", 2, Modulus -> 7]", "{8, 50}");
    EQ("AlgebraicCurve[y^2 - x^2 (x + 1), {x, y}][\"PlaceCounts\", 2, Modulus -> 5]", "{6, 26}");
    EQ("AlgebraicCurve[y^3 - x^7, {x, y}][\"PlaceCounts\", 2, Modulus -> 5]", "{6, 26}");
    EQ("AlgebraicCurve[y^3 - y - x, {x, y}][\"PlaceCounts\", 2, Modulus -> 5]", "{6, 26}");
    /* genus 1, non-monic: 6 affine points + one ramified place over x = 0 and
     * one over x = oo; a_7 = 0, so N_2 = 49 + 1 + 2*7 */
    EQ("AlgebraicCurve[x y^2 - x^2 - 1, {x, y}][\"PlaceCounts\", 2, Modulus -> 7]", "{8, 64}");
    /* genus 2 and 3 against brute force / by hand */
    EQ("Module[{f = y^2 - x^5 - 3 x - 1, p = 11}, AlgebraicCurve[f, {x, y}][\"PlaceCounts\", 1, Modulus -> p][[1]] =="
       " Count[Flatten[Table[Mod[f /. {x -> a, y -> b}, p], {a, 0, p - 1}, {b, 0, p - 1}]], 0] + 1]", "True");
    EQ("AlgebraicCurve[x^4 + y^4 - 1, {x, y}][\"PlaceCounts\", 1, Modulus -> 5]", "{8}");
    /* Hasse-Weil on the Fermat quartic over GF(125): |N - 126| <= 6 Sqrt[125] */
    EQ("Abs[AlgebraicCurve[x^4 + y^4 - 1, {x, y}][\"PlaceCounts\", 3, Modulus -> 5][[3]] - 126] <= 6 Sqrt[125]", "True");
    /* the closed-point count (one distinct-degree factorisation per Frobenius
     * orbit of x0, reused for every k; Zech-logarithm fields when small, and
     * fq_nmod fields, Method -> "ClosedPoints") against the reference
     * enumeration of every fibre over GF(p^k): smooth, singular, non-monic,
     * singular at infinity, genus 0..6 */
    EQ("And @@ Flatten[Table[Module[{r = 3, cc = AlgebraicCurve[c, {x, y}]},"
       "   While[p^r > 3*10^4, r--];"
       "   cc[\"PlaceCounts\", r, Modulus -> p] === cc[\"PlaceCounts\", r, Modulus -> p, Method -> \"ClosedPoints\"] ==="
       "   cc[\"PlaceCounts\", r, Modulus -> p, Method -> \"Enumerate\"]],"
       "  {c, {y^2 - x^3 - x - 1, y^2 - x^2 (x + 1), y^3 - x^7, x y^2 - x^2 - 1, x^4 + y^4 - 1,"
       "       y^3 + x y + x^3 + 1, y^4 - x^3 - x, y^3 + x^2 y - x^4 - 1, (x^2 + 1) y^3 - x^5 + 2,"
       "       y^4 - 2 x y^2 + x^2 - x^5 - 1, y^5 - x^3 + x, 3 y^4 + (x + 2) y^3 - x^6 + x - 5}},"
       "  {p, {7, 11, 13, 31}}]]", "True");
    test_mute_messages();
    EQ("Check[AlgebraicCurve[y^2 - x^3, {x, y}][\"PlaceCounts\", 1, Modulus -> 2], bad, AlgebraicCurve::modp]", "bad");
    EQ("Check[AlgebraicCurve[y^2 - x^3, {x, y}][\"PlaceCounts\", 1, Modulus -> 7, Method -> \"Nope\"], bad,"
       " AlgebraicCurve::method]", "bad");
}

static void test_leaks(void) {
    assert_eval_leak_free("IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}, Modulus -> 11]");
    assert_eval_leak_free("IntegralBasis[y^3 - (x^2 + 1)^2, {x, y}, Modulus -> 7]");
    assert_eval_leak_free("Quiet[IntegralBasis[y^2 - x^3, {x, y}, Modulus -> 9]]");
}

int main(void) {
    symtab_init();
    core_init();
#ifdef USE_FLINT
    TEST(test_values);
    TEST(test_rejections);
    TEST(test_good_primes);
    TEST(test_brute_force);
    TEST(test_extension_fields);
    TEST(test_place_counts);
    TEST(test_leaks);
#endif
    ac_cache_clear();
    printf("All alg_curves modp tests passed!\n");
    return 0;
}
