/* test_trager_logderivative.c
 *
 * The residue resultant over a constant field (Residues.m,
 * residueResultantConstants): adversarial finding C05 (an algebraic constant
 * next to a cube root cost 100-1000x).
 */
#include "trager_test_utils.h"

/* The constant-field resultant equals the literal one. */
static void test_residue_resultant_constants(void) {
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}}, Module[{W},"
            " With[{a = residueResultantConstants[1 + Sqrt[2] x, x^2 - Sqrt[2], 2, x^3 + 1, x^2 - Sqrt[2], x, W]},"
            "  Expand[a - Expand[Resultant[W D[x^2 - Sqrt[2], x]^2 - (1 + Sqrt[2] x)^2 (x^3 + 1), x^2 - Sqrt[2], x]]] === 0]]]");
    /* no constants: not this route */
    TR_TRUE("Module[{W}, residueResultantConstants[1 + x, x^2 - 2, 2, x^3 + 1, x^2 - 2, x, W] === None]");
    TR_ANTIDERIV("Together[D[Log[x + Sqrt[2] + (x^3 + 1)^(1/3)] + x (x^3 + 1)^(1/3), x]]", "Trager");
}

int main(void) {
    tr_init();
    test_residue_resultant_constants();
    printf("trager_logderivative_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
