/* test_trager_high_genus.c
 *
 * The general torsion at high genus (Trager completeness).  The class number
 * is needed only at the first prime of a pair, the record's own infinity
 * serves as a frame, and the radical engine's baby-step giant-step order search
 * hands over to the general engine past its budget.  The genus-13 and genus-7
 * witnesses were each over 300 s before; FriCAS takes 43 s on the first.
 */
#include "trager_test_utils.h"

/* High genus (Trager completeness: genus >= 13).  Only the first prime of a
 * pair needs its class number; the second reads none.  The record's own
 * infinity serves as a frame when no finite point does.  The radical engine's
 * baby-step giant-step order search hands over to the general engine past its
 * budget. */
static void test_high_genus(void) {
    /* the place counts beyond r = 12 (work bound p^r <= 4*10^7) */
    TR_TRUE("Length[AlgebraicCurve[y^2 - z^27 - z - 1, {z, y}][\"PlaceCounts\", 13, Modulus -> 3]] === 13");
    TR_TRUE("Module[{a = generalLPolynomial[y^2 - z^27 - z - 1, y, z, 3, 13]}, ListQ[a] && Length[a] === 27 && "
            "a[[27]] === 3^13 && (Sqrt[3] - 1)^26 <= Total[a] <= (Sqrt[3] + 1)^26]");
    /* genus 13 on the explicit curve: p = 3 over GF(9) on the infinity frame,
     * then q = 5 without a class number */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^27 + x + 1), y}, x] === "
            "{\"not elementary\", \"residue divisor of infinite order: its orders modulo 5 and 7 disagree\"}");
    /* (with the p-adic L-polynomial the first prime is 5, a degree-1 prime;
     * without it, 3 over GF(9) on the record's own infinity) */
    TR_TRUE("Block[{}, tragerOption[\"KedlayaLPolynomial\"] = False;"
            " With[{r = Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^27 + x + 1), y}, x]},"
            "  tragerOption[\"KedlayaLPolynomial\"] = True;"
            "  r === {\"not elementary\", \"residue divisor of infinite order: its orders modulo 3 and 5 disagree\"}]]");
    /* the same integrand as a radical (formerly over 300 s in the radical
     * engine's search, FriCAS 43 s): the general engine past the budget */
    TR_TRUE("Trager`TragerIntegrate[1/((x - 2) Sqrt[x^27 + x + 1]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`$LastEngine === \"General\"");
    /* genus 7 (formerly over 300 s in the radical search) */
    TR_TRUE("Trager`TragerIntegrate[1/((x - 2) Sqrt[x^15 + x + 1]), x][[1]] === \"not elementary\"");
    /* an elementary genus-13 integrand stays on the radical engine */
    TR_TRUE("Trager`TragerIntegrate[(27 x^26 + 1)/((x^27 + x + 1) Sqrt[x^27 + x + 1]), x] === -2/Sqrt[1 + x + x^27]");
    TR_TRUE("Trager`$LastEngine === \"Radical\"");
    /* the old routes: no unbounded second prime / no infinity frame */
    TR_TRUE("Block[{}, tragerOption[\"SecondPrimeUnbounded\"] = False; tragerOption[\"KedlayaLPolynomial\"] = False;"
            " With[{r = Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^27 + x + 1), y}, x]},"
            "  tragerOption[\"SecondPrimeUnbounded\"] = True; tragerOption[\"KedlayaLPolynomial\"] = True; r[[1]] === \"implementation incomplete\"]]");
    /* genus 14 (p = 3 is bad for the residues, 5^14 beyond the place
     * counts): the class number at the first prime by Kedlaya's algorithm on
     * the hyperelliptic record (tragerOption["KedlayaLPolynomial"]); False
     * restores the former gap */
    /* (the verdict itself, 120 s: test_trager_torsion_stress, nightly) */
    TR_TRUE("Block[{}, tragerOption[\"KedlayaLPolynomial\"] = False;"
            " With[{r = Trager`TragerIntegrate[x/((x^2 - 3) Sqrt[x^29 + 2 x + 3]), x]},"
            "  tragerOption[\"KedlayaLPolynomial\"] = True; r[[1]] === \"implementation incomplete\"]]");
}

/* Kedlaya's algorithm (c["LPolynomial", Modulus -> p], src/alg_curves/
 * ac_kedlaya.c) against the place counts, and the high-genus witnesses it
 * decides. */
static void test_kedlaya(void) {
    /* equal L-polynomials wherever both apply: odd and even degree, a leading
     * coefficient other than 1, a model with a y-term, p = 3 .. 101 */
    TR_TRUE("Module[{curves = {{y^2 - (z^3 + z + 1), 1}, {y^2 - (z^5 + 3 z + 1), 2}, {y^2 - (2 z^5 - z^2 + 7), 2},"
            "   {y^2 - (z^6 + z + 3), 2}, {y^2 - (3 z^6 + z^3 + 2 z + 5), 2}, {y^2 - (z^7 + z^2 + 1), 3},"
            "   {y^2 + z y - (z^5 + 1), 2}, {3 y^2 + (z^2 + 1) y - (z^7 + 2 z + 1), 3}, {y^2 - (z^9 + z + 1), 4}},"
            "  ok = True, n = 0},"
            " Do[With[{g = c[[1]], gen = c[[2]]},"
            "   Do[If[p^gen <= 4*10^7,"
            "     With[{a = Block[{}, tragerOption[\"KedlayaLPolynomial\"] = False; Quiet[generalLPolynomial[g, y, z, p, gen]]],"
            "           b = Block[{}, tragerOption[\"KedlayaLPolynomial\"] = True; tragerOption[\"KedlayaAbove\"] = 0;"
            "                 Quiet[generalLPolynomial[g, y, z, p, gen]]]},"
            "       tragerOption[\"KedlayaAbove\"] = 4*10^7;"
            "       (* a bad prime (the reduction drops genus): both decline or the counts' length is off *)"
            "       If[ListQ[a] && ListQ[b], n++; If[a =!= b, ok = False]]]], {p, {3, 5, 7, 11, 13, 101}}]], {c, curves}];"
            " ok && n >= 40]");
    TR_TRUE("AlgebraicCurve[y^2 - x^3 - x - 1, {x, y}][\"LPolynomial\", Modulus -> 5] === {1, 3, 5}");
    /* genus 14 at p = 5 and genus 20 at p = 3: Weil, the functional equation */
    TR_TRUE("Module[{a = AlgebraicCurve[y^2 - (x^29 + 2 x + 3), {x, y}][\"LPolynomial\", Modulus -> 5]},"
            " Length[a] === 29 && a[[29]] === 5^14 && AllTrue[Range[0, 13], a[[29 - #]] === 5^(14 - #) a[[# + 1]] &] &&"
            " (Sqrt[5] - 1)^28 <= Total[a] <= (Sqrt[5] + 1)^28]");
    /* (the genus-20 curve {y^2 - (x^41 + x + 1), y}: test_trager_completeness) */
    /* superelliptic (Gaudry-Guerel): y^3 = x^15 + x + 1, genus 13; the model's
     * degree 15 is divisible by 3, lowered at a root of F mod p, so a first
     * prime without one is passed over */
    TR_TRUE("Trager`TragerIntegrate[1/(x (x^15 + x + 1)^(1/3)), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^3 - (x^20 + x + 1), y}, x][[1]] === \"not elementary\"");
    TR_TRUE("Module[{a = AlgebraicCurve[2 y^3 - (x^7 + 3 x + 1), {x, y}][\"LPolynomial\", Modulus -> 7]},"
            " Length[a] === 13 && a === Block[{}, tragerOption[\"KedlayaLPolynomial\"] = False;"
            "   With[{b = generalLPolynomial[2 y^3 - (z^7 + 3 z + 1), y, z, 7, 6]}, tragerOption[\"KedlayaLPolynomial\"] = True; b]]]");
    /* a curve of degree 3 in y that is no binomial: LPolynomial by Tuitman's
     * algorithm (unreleased: Tuitman), equal to the place counts */
    TR_TRUE("Module[{a = AlgebraicCurve[y^3 - y - x^4 - 1, {x, y}][\"LPolynomial\", Modulus -> 5]},"
            " Length[a] === 7 && a === Block[{}, tragerOption[\"KedlayaLPolynomial\"] = False;"
            "   With[{b = generalLPolynomial[y^3 - y - z^4 - 1, y, z, 5, 3]}, tragerOption[\"KedlayaLPolynomial\"] = True; b]]]");
}

int main(void) {
    tr_init();
    test_high_genus();
    test_kedlaya();
    printf("trager_high_genus: %d assertions passed\n", tr_assertions);
    return 0;
}
