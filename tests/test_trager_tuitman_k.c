/* test_trager_tuitman_k.c
 *
 * Tuitman's algorithm over a number field K at a degree-1 prime (TuitmanK.m,
 * c["TuitmanLPolynomialData"] in src/alg_curves/ac_tuitman.c; Theorem T' of
 * docs/notes/TRAGER_PLAN.md).  A curve whose equation carries algebraic
 * constants had only an integer lift of its reduction to give Tuitman's
 * kernel; when theta lowers the genus (a node at x = Sqrt[2]) every lift has
 * a larger genus and fails at every prime, and the integral was reported
 * "implementation incomplete" (864 s).  The record over K is now built exactly
 * and its images in Z/p^N handed to the kernel's p-adic half.
 */
#include "trager_test_utils.h"

/* The K-path agrees with the kernel over Q (a curve over Q, K = Q(Sqrt[2])
 * declared) and with the place counts of the reduction (curves whose genus
 * drops by theta); its bad set holds the primes where it declines. */
static void test_agreement(void) {
    /* over Q: the same L-polynomial as c["LPolynomial", Modulus -> p, "Tuitman"] */
    TR_TRUE("With[{g = y^3 - 3 z y + z^8 + 2 z + 1},"
            " Block[{tragerAlgConstants = {Sqrt[2]}}, tuitmanKLPolynomial[g, y, z, 17, 7]] ==="
            " AlgebraicCurve[g, {z, y}][\"LPolynomial\", Modulus -> 17, \"Tuitman\"]]");
    /* a node at z = Sqrt[2]: genus 3, place counts at p = 17 */
    TR_TRUE("With[{g = y^3 + y^2 + Expand[(z^2 - 2) (z - Sqrt[2]) (z^3 + 1)]},"
            " Block[{tragerAlgConstants = {Sqrt[2]}},"
            "  Module[{a = tuitmanKLPolynomial[g, y, z, 17, 3]}, ListQ[a] && a === generalLPolynomial[g, y, z, 17, 3]]]]");
    /* a cusp-like point (z^2 - 2)^2 (z - Sqrt[2]): genus 4, p = 17 and 23 */
    TR_TRUE("With[{g = y^3 + y^2 + Expand[(z^2 - 2)^2 (z - Sqrt[2]) (z^2 + 3)]},"
            " Block[{tragerAlgConstants = {Sqrt[2]}},"
            "  AllTrue[{17, 23}, Module[{a = tuitmanKLPolynomial[g, y, z, #, 4]}, ListQ[a] && a === generalLPolynomial[g, y, z, #, 4]] &]]]");
    /* genus 5 at p = 41 (above the place-count range): N_1..N_3 from the
     * L-polynomial equal the counts of the reduction */
    TR_TRUE("With[{g = y^3 + y^2 + Expand[(z^2 - 2) (z - Sqrt[2]) (z^4 + z + 1)], p = 41},"
            " Block[{tragerAlgConstants = {Sqrt[2]}},"
            "  Module[{a = tuitmanKLPolynomial[g, y, z, p, 5], s, Nk},"
            "   Nk = AlgebraicCurve[gfMod[g, p], {z, y}][\"PlaceCounts\", 3, Modulus -> p];"
            "   ListQ[a] && Length[a] === 11 &&"
            "   (s = Table[Nk[[k]] - 1 - p^k, {k, 3}];"
            "    a[[2]] === s[[1]] && a[[3]] === (s[[2]] + s[[1]] a[[2]])/2 &&"
            "    a[[4]] === (s[[3]] + s[[2]] a[[2]] + s[[1]] a[[3]])/3)]]]");
    /* the declines at 17 and 23 are bad primes of Theorem T' */
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}},"
            " With[{bn = tuitmanKBadNorms[y^3 + y^2 + Expand[(z^2 - 2) (z - Sqrt[2]) (z^4 + z + 1)], y, z]},"
            "  ListQ[bn] && AnyTrue[bn, Mod[#, 17] === 0 &] && AnyTrue[bn, Mod[#, 23] === 0 &] &&"
            "  !AnyTrue[bn, Mod[#, 41] === 0 &]]]");
}

/* The witness: genus 12, a node at x = Sqrt[2] that no integer lift keeps.
 * Formerly "implementation incomplete" after 864 s; now decided at the
 * primes 31 and 41 through the record over K. */
static void test_witness(void) {
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - 2) y),"
            " {y^3 + y^2 + Expand[(x^2 - 2) (x - Sqrt[2]) (x^12 + 1)], y}, x], {\"not elementary\", _}]");
}

int main(void) {
    tr_init();
    test_agreement();
    printf("  agreement ok\n");
    test_witness();
    printf("  witness ok\n");
    printf("trager_tuitman_k: %d assertions passed\n", tr_assertions);
    return 0;
}
