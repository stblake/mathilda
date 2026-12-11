/* test_alg_curves_tuitman.c
 *
 * The L-polynomial of a general plane curve by Tuitman's algorithm
 * (src/alg_curves/ac_tuitman.c, c["LPolynomial", Modulus -> p]):
 *   - against the place counts (c["PlaceCounts"], ac_zeta.c, by Newton's
 *     identities) on general curves of genus 1 to 6 at several primes;
 *   - against Kedlaya's algorithm (ac_kedlaya.c) on hyperelliptic curves
 *     written in non-hyperelliptic models (the roles of x and y swapped, so the
 *     model has degree deg F in the dependent variable), and on the curves of
 *     Kedlaya's scope forced through "Tuitman";
 *   - the declines: a bad prime, branch points that collide mod p, p <= n;
 *   - the Trager hook (src/internal/trager/TorsionGeneral.m, tuitmanCurveQ).
 */
#include "trager_test_utils.h"

/* lpc[f, p]: the L-polynomial from the place counts N_1..N_g (the reference) */
static void define_reference(void) {
    char* r = tr_eval(
        "tmLpc[f_, p_] := Module[{c = AlgebraicCurve[f, {x, y}], g, Nk, s, a},"
        "  g = c[\"Genus\"];"
        "  Nk = c[\"PlaceCounts\", g, Modulus -> p];"
        "  s = Table[Nk[[k]] - 1 - p^k, {k, g}];"
        "  a = ConstantArray[0, 2 g + 1]; a[[1]] = 1;"
        "  Do[a[[k + 1]] = Sum[s[[i]] a[[k - i + 1]], {i, 1, k}]/k, {k, 1, g}];"
        "  Do[a[[g + i + 1]] = p^i a[[g - i + 1]], {i, 1, g}];"
        "  a]; True");
    free(r);
}

/* general curves of genus 1..6 (degree 3 and 4 in y, a plane quartic, a curve
 * with a y^2 term), each at three primes */
static void test_place_counts(void) {
    TR_TRUE("With[{c = AlgebraicCurve[y^3 + x^3 + x y + 1, {x, y}]},"
            " c[\"Genus\"] == 1 && c[\"LPolynomial\", Modulus -> 5] === tmLpc[y^3 + x^3 + x y + 1, 5] &&"
            " c[\"LPolynomial\", Modulus -> 13] === tmLpc[y^3 + x^3 + x y + 1, 13]]");
    TR_TRUE("Module[{curves = {y^3 + x^2 y + x^4 + 2 x + 1, y^3 + x y + x^5 + 1, y^3 - x y^2 + x^6 + 3,"
            "   y^3 + x y + x^7 + 1, y^3 + (x^2 + 1) y + x^7 - x}, ok = True},"
            " Do[If[AlgebraicCurve[f, {x, y}][\"LPolynomial\", Modulus -> p] =!= tmLpc[f, p], ok = False],"
            "   {f, curves}, {p, {5, 7, 13}}]; ok]");
    TR_TRUE("Module[{f = y^4 + x y + x^5 + 1}, AlgebraicCurve[f, {x, y}][\"Genus\"] == 6 &&"
            " And @@ Table[AlgebraicCurve[f, {x, y}][\"LPolynomial\", Modulus -> p] === tmLpc[f, p], {p, {5, 7}}]]");
    TR_TRUE("Module[{f = x^4 + y^4 + x^2 y + 1 + x y^2}, AlgebraicCurve[f, {x, y}][\"Genus\"] == 3 &&"
            " AlgebraicCurve[f, {x, y}][\"LPolynomial\", Modulus -> 11] === tmLpc[f, 11]]");
    TR_TRUE("Module[{f = y^4 + x y^2 + x^3 + 1}, AlgebraicCurve[f, {x, y}][\"LPolynomial\", Modulus -> 7] === tmLpc[f, 7]]");
    /* a binomial with an exponent not prime to m (w^4 = f^2 g): Kedlaya's
     * kernels decline the model, Tuitman's algorithm takes the curve */
    TR_TRUE("Module[{f = y^4 - (x^2 + 1)^2 (x^3 + x + 1)}, AlgebraicCurve[f, {x, y}][\"Genus\"] == 5 &&"
            " And @@ Table[AlgebraicCurve[f, {x, y}][\"LPolynomial\", Modulus -> p] === tmLpc[f, p], {p, {5, 7, 13}}]]");
}

/* hyperelliptic curves in models of degree 5, 6, 7 in the dependent variable,
 * and the curves of Kedlaya's scope forced through Tuitman's algorithm */
static void test_kedlaya(void) {
    TR_TRUE("Module[{cases = {{x^5 + x + 1, 11}, {x^5 + 3 x^2 + 1, 13}, {x^6 + x + 2, 7}}},"
            " And @@ Map[Function[cs, With[{F = cs[[1]], p = cs[[2]]},"
            "   AlgebraicCurve[y^2 - F, {x, y}][\"LPolynomial\", Modulus -> p] ==="
            "   AlgebraicCurve[y^2 - F, {y, x}][\"LPolynomial\", Modulus -> p]]], cases]]");
    /* the swapped x^7 model at p = 11: eigenvalues 1/3, 2/3 over X = +-1 and
     * k/7 over the old infinity differ by 11/21; per factor of r they never
     * meet, so the prime is good */
    TR_TRUE("AlgebraicCurve[y^2 - (x^7 + x^3 + 1), {x, y}][\"LPolynomial\", Modulus -> 11] ==="
            " AlgebraicCurve[y^2 - (x^7 + x^3 + 1), {y, x}][\"LPolynomial\", Modulus -> 11]");
    TR_TRUE("And @@ Table[With[{c = AlgebraicCurve[y^2 - (x^5 + x + 1), {x, y}]},"
            " c[\"LPolynomial\", Modulus -> p] === c[\"LPolynomial\", Modulus -> p, \"Tuitman\"]], {p, {5, 11}}]");
    TR_TRUE("And @@ Table[With[{c = AlgebraicCurve[y^3 - (x^4 + x + 1), {x, y}]},"
            " c[\"LPolynomial\", Modulus -> p] === c[\"LPolynomial\", Modulus -> p, \"Tuitman\"]], {p, {5, 7, 13}}]");
}

/* the declines: no answer, never a wrong one */
static void test_declines(void) {
    /* 7 is bad for the cubic (the place counts give a_1 = 16 > 2 Sqrt[7]):
     * its removed points collide mod 7 */
    TR_TRUE("!ListQ[Quiet[AlgebraicCurve[y^3 + x^3 + x y + 1, {x, y}][\"LPolynomial\", Modulus -> 7]]]");
    /* x^5 + x + 1 = (x^2 + x + 1)(x^3 - x^2 + 1) has a double root mod 7: the
     * genus drops, Tuitman declines (Kedlaya answers for the genus-1 reduction) */
    TR_TRUE("!ListQ[Quiet[AlgebraicCurve[y^2 - (x^5 + x + 1), {x, y}][\"LPolynomial\", Modulus -> 7, \"Tuitman\"]]]");
    /* p <= n */
    TR_TRUE("!ListQ[Quiet[AlgebraicCurve[y^5 + x y + x^7 + 1, {x, y}][\"LPolynomial\", Modulus -> 5]]]");
    /* genus 13 at p = 11: 2g + 1 coefficients with the functional equation
     * (whether a smaller prime is accepted depends on the shift a tried: the
     * removed points of the model can collide mod p for one a and not another) */
    TR_TRUE("With[{a = AlgebraicCurve[y^3 + x y + x^14 + x + 1, {x, y}][\"LPolynomial\", Modulus -> 11]},"
            " Length[a] == 27 && a[[1]] == 1 && And @@ Table[a[[27 - i]] == 11^(13 - i) a[[i + 1]], {i, 0, 13}]]");
}

/* the hook: tuitmanCurveQ admits any plane curve with p > n, and
 * generalLPolynomial takes the kernel above the place-count range */
static void test_hook(void) {
    TR_TRUE("tuitmanCurveQ[y^3 + z y + z^14 + z + 1, y, 11] && !tuitmanCurveQ[y^3 + z y + z^14 + z + 1, y, 3]");
    TR_TRUE("Block[{}, tragerOption[\"KedlayaAbove\"] = 0;"
            " With[{a = generalLPolynomial[y^3 + z y + z^5 + 1, y, z, 7, 4]},"
            "   tragerOption[\"KedlayaAbove\"] = 4*10^7;"
            "   a === (AlgebraicCurve[y^3 + z y + z^5 + 1, {z, y}][\"PlaceCounts\", 4, Modulus -> 7] /."
            "     Nk_List :> Module[{s = Table[Nk[[k]] - 1 - 7^k, {k, 4}], b = ConstantArray[0, 9]}, b[[1]] = 1;"
            "       Do[b[[k + 1]] = Sum[s[[i]] b[[k - i + 1]], {i, 1, k}]/k, {k, 1, 4}];"
            "       Do[b[[4 + i + 1]] = 7^i b[[4 - i + 1]], {i, 1, 4}]; b])]]");
    TR_TRUE("Block[{}, tragerOption[\"TuitmanLPolynomial\"] = False;"
            " With[{q = tuitmanCurveQ[y^3 + z y + z^14 + z + 1, y, 11]}, tragerOption[\"TuitmanLPolynomial\"] = True; !q]]");
}

int main(void) {
    /* the shared alarm(120) of test_utils.h is too short: about 100 s of
     * L-polynomials alone (genus 13 at p = 11, the x^7 model at p = 11) */
    alarm(400);
    tr_init();
    define_reference();
    test_place_counts();
    test_kedlaya();
    test_declines();
    test_hook();
    printf("alg_curves_tuitman: %d assertions passed\n", tr_assertions);
    return 0;
}
