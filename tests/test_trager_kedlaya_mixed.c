/* test_trager_kedlaya_mixed.c
 *
 * The L-polynomial of a superelliptic curve with mixed multiplicities,
 * w^m = Prod f_i^e_i mod p (src/alg_curves/ac_kedlaya.c, kd_lpoly_mixed),
 * and the high-genus Trager verdicts it makes possible.
 */
#include "trager_test_utils.h"

/* Mixed multiplicities (unreleased: Trager Kedlaya mixed): w^m = Prod f_i^e_i
 * mod p with exponents e_i mod m not all 1, every e_i prime to m.  The R-pole
 * generalisation of Gaudry-Guerel (kd_lpoly_mixed) against the place counts,
 * the squarefree kernel against the R-pole kernel on squarefree models, and the
 * genus-14 witness, formerly "implementation incomplete"
 * (TorsionGeneral:no-good-primes). */
static void test_kedlaya_mixed(void) {
    TR_TRUE("Module[{curves = {{y^3 - (z^2 + 1)^2 (z^3 + z + 3), 4}, {y^3 - (z^2 + 1)^2 (z + 1) (z^2 + 3), 4},"
            "   {2 y^3 - (z + 1)^2 (z^4 + z + 1), 4}, {y^5 - (z^2 + 1)^3 (z + 2)^2 (z - 3), 6},"
            "   {y^3 - (z^2 + 1)^2 (z^2 + 2)^2, 3}, {y^3 - z^2 (z^4 + 5)^2 (z - 1), 5}},"
            "  ok = True, n = 0},"
            " Do[With[{g = c[[1]], gen = c[[2]]},"
            "   Do[If[p^gen <= 4*10^7,"
            "     With[{a = Block[{}, tragerOption[\"KedlayaLPolynomial\"] = False; Quiet[generalLPolynomial[g, y, z, p, gen]]],"
            "           b = Block[{}, tragerOption[\"KedlayaLPolynomial\"] = True; tragerOption[\"KedlayaAbove\"] = 0;"
            "                 Quiet[generalLPolynomial[g, y, z, p, gen]]]},"
            "       tragerOption[\"KedlayaAbove\"] = 4*10^7;"
            "       If[ListQ[a] && ListQ[b], n++; If[a =!= b, ok = False]]]], {p, {7, 11, 13}}]], {c, curves}];"
            " ok && n >= 12]");
    /* the R-pole kernel on squarefree models is the squarefree kernel */
    TR_TRUE("And @@ Table[With[{c = AlgebraicCurve[y^3 - (x^5 + x + 1), {x, y}]},"
            " c[\"LPolynomial\", Modulus -> p] === c[\"LPolynomial\", Modulus -> p, \"RPole\"]], {p, {5, 7, 11}}]");
    TR_TRUE("With[{c = AlgebraicCurve[y^5 - (x^3 + 2 x + 1), {x, y}]},"
            " c[\"LPolynomial\", Modulus -> 11] === c[\"LPolynomial\", Modulus -> 11, \"RPole\"]]");
    /* the former scope declines a mixed model */
    TR_TRUE("!ListQ[Quiet[AlgebraicCurve[y^3 - (x^2 + 1)^2 (x^3 + x + 3), {x, y}][\"LPolynomial\", Modulus -> 7, \"Squarefree\"]]]");
    /* genus 14 above the place-count range at every prime > 3 */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^3 - (x^2 + 1)^2 (x^13 + x + 1), y}, x][[1]] === \"not elementary\"");
}

int main(void) {
    tr_init();
    test_kedlaya_mixed();
    printf("trager_kedlaya_mixed: %d assertions passed\n", tr_assertions);
    return 0;
}
