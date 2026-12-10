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
            "{\"not elementary\", \"residue divisor of infinite order: its orders modulo 3 and 5 disagree\"}");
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
    TR_TRUE("Block[{}, tragerOption[\"SecondPrimeUnbounded\"] = False;"
            " With[{r = Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^27 + x + 1), y}, x]},"
            "  tragerOption[\"SecondPrimeUnbounded\"] = True; r[[1]] === \"implementation incomplete\"]]");
    /* no first prime at all (genus 14: p = 3 is bad for the residues, 5^14 out
     * of range): the general engine's gap is what the user sees */
    TR_TRUE("Trager`TragerIntegrate[x/((x^2 - 3) Sqrt[x^29 + 2 x + 3]), x][[1]] === \"implementation incomplete\"");
}

int main(void) {
    tr_init();
    test_high_genus();
    printf("trager_high_genus: %d assertions passed\n", tr_assertions);
    return 0;
}
