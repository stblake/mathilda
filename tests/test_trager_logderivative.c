/* test_trager_logderivative.c
 *
 * The logarithmic-derivative screen of Trager's algorithm
 * (src/internal/trager/LogDerivative.m) and the residue resultant over a
 * constant field (Residues.m, residueResultantConstants): adversarial
 * findings C05 (an algebraic constant next to a cube root cost 100-1000x),
 * C07 (fifth to seventh roots slow, S2).
 *
 * Every antiderivative is checked by PossibleZeroQ[D[F, x] - f] and at three
 * complex points to 30 digits.  Times are bounded by generous TimeConstrained
 * limits only (the machine is shared); the assertions are on the answers and
 * their leaf counts.
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        "ldNum[F_, f_] := Max[Abs[Table[Quiet[N[(D[F, x] - f) /. x -> p, 30]],"
        "  {p, {3712/10000 + 2219/10000 I, -1137/1000 + 6631/10000 I, 2271/1000 - 4417/10000 I}}]]] < 10^-20; "
        "ldRun[f_, tl_] := Block[{}, tragerLogRoutes = {};"
        "  TimeConstrained[Integrate[f, x, Method -> \"Trager\"], tl, $Aborted]]; "
        "ldOK[f_, F_, leaf_] := FreeQ[F, Integrate | $Aborted] && LeafCount[F] <= leaf &&"
        "  TrueQ[PossibleZeroQ[D[F, x] - f]] && ldNum[F, f]; "
        "ldCheck[f_, leaf_] := With[{F = ldRun[f, 120]}, ldOK[f, F, leaf]]; True");
    free(r);
}

/* C05: the true antiderivative is a single Log (leaf 15-25); before, 1-140 s
 * and up to 18,483 leaves. */
static void test_c05_single_log(void) {
    TR_TRUE("ldCheck[Together[D[Log[x + (2 x^3 + 1)^(1/3)], x]], 20]");
    TR_TRUE("ldCheck[Together[D[Log[x + (Sqrt[2] x^3 + 1)^(1/3)], x]], 25]");
    TR_TRUE("ldCheck[Together[D[Log[x + (2^(1/3) x^3 + 1)^(1/3)], x]], 25]");
    TR_TRUE("ldCheck[Together[D[Log[x - 2^(1/3) + (x^3 + 1)^(1/3)], x]], 25]");
    TR_TRUE("ldCheck[Together[D[Log[x + Sqrt[2] + (x^3 + 1)^(1/3)], x]], 25]");
    TR_TRUE("With[{f = Together[D[Log[x + Sqrt[2] + (x^3 + 1)^(1/3)], x]]},"
            " ldRun[f, 120]; tragerLogRoutes === {\"LogDerivativeScreen\"}]");
}

/* C07: fifth to seventh roots (the S2 shape): one Log, no component split. */
static void test_c07_high_roots(void) {
    TR_TRUE("ldCheck[Together[D[Log[x + (x^5 + 1)^(1/5)], x]], 20]");
    TR_TRUE("ldCheck[Together[D[Log[x + (x^5 + x + 1)^(1/5)], x]], 20]");
    /* x + y has no finite zero here (it is a unit at the finite places): the
     * candidate is the polynomial part of a rational branch at infinity; the
     * former answer carried a piecewise-constant (-I/24) Pi term */
    TR_TRUE("With[{f = Together[D[Log[x + (x^6 + 1)^(1/6)], x]]}, With[{F = ldRun[f, 120]},"
            " ldOK[f, F, 20] && FreeQ[F, Pi | Complex]]]");
    TR_TRUE("ldCheck[Together[D[Log[x + (x^7 + 1)^(1/7)], x]], 20]");
    TR_TRUE("ldCheck[Together[D[Log[x - (1 + x^2)^(3/5)], x]], 20]");
}

/* An algebraic part beside the logarithm: the screen does not apply, the
 * algorithm runs, and its component-wise logarithms are recombined
 * (logDerivativeRecombine).  The residue resultant over Q(Sqrt[2]) is
 * computed in the generator of the constant field (31 s -> well under 1 s
 * for this stage). */
static void test_recombine_after_algorithm(void) {
    TR_TRUE("With[{f = Together[D[Log[x + Sqrt[2] + (x^3 + 1)^(1/3)] + x (x^3 + 1)^(1/3), x]]},"
            " With[{F = ldRun[f, 300]}, ldOK[f, F, 40] &&"
            " MemberQ[tragerLogRoutes, \"ResidueResultantConstants\"] && MemberQ[tragerLogRoutes, \"LogDerivativeRecombine\"]]]");
}

/* The constant-field resultant equals the literal one. */
static void test_residue_resultant_constants(void) {
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}}, Module[{W},"
            " With[{a = residueResultantConstants[1 + Sqrt[2] x, x^2 - Sqrt[2], 2, x^3 + 1, x^2 - Sqrt[2], x, W]},"
            "  Expand[a - Expand[Resultant[W D[x^2 - Sqrt[2], x]^2 - (1 + Sqrt[2] x)^2 (x^3 + 1), x^2 - Sqrt[2], x]]] === 0]]]");
    /* no constants: not this route */
    TR_TRUE("Module[{W}, residueResultantConstants[1 + x, x^2 - 2, 2, x^3 + 1, x^2 - 2, x, W] === None]");
}

/* The screen never decides: non-elementary integrands keep their verdicts,
 * and integrands it does not match go through the algorithm. */
static void test_verdicts_unchanged(void) {
    TR_FALSE("Trager`ElementaryIntegralQ[1/Sqrt[x^3 + 1], x]");
    TR_FALSE("Trager`ElementaryIntegralQ[x/((x^2 - 2) (x^3 + 1)^(1/3)), x]");
    TR_FALSE("Trager`ElementaryIntegralQ[1/((x - 2^(1/3)) Sqrt[x^3 + 1]), x]");
    TR_TRUE("logDerivativeScreenRun[1/Sqrt[x^3 + 1], x] === None");
    TR_TRUE("logDerivativeScreenRun[1/(x Sqrt[x^2 + 1]), x] === None");
    TR_ANTIDERIV("1/(x Sqrt[x^2 + 1])", "Trager");
    /* the screen off: the former route */
    TR_TRUE("Block[{}, tragerOption[\"LogDerivativeScreen\"] = False; tragerLogRoutes = {};"
            " With[{f = Together[D[Log[x + (2 x^3 + 1)^(1/3)], x]]}, With[{F = Integrate[f, x, Method -> \"Trager\"]},"
            "  tragerOption[\"LogDerivativeScreen\"] = True;"
            "  PossibleZeroQ[D[F, x] - f] && FreeQ[tragerLogRoutes, \"LogDerivativeScreen\"]]]]");
}

int main(void) {
    tr_init();
    define_helpers();
    test_c05_single_log();
    test_c07_high_roots();
    test_recombine_after_algorithm();
    test_residue_resultant_constants();
    test_verdicts_unchanged();
    printf("trager_logderivative_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
