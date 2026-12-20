/* test_trager_factored_logands.c
 *
 * Orbit logands kept as products of small factors, for answers that machine
 * arithmetic can evaluate (src/internal/trager/FactoredLogands.m).
 *
 * SI II, Chapter 15: the antiderivative of
 *     f = (4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4))
 * by the orbit construction is exactly right, but its single logand has a zero
 * of order 12 at the places over the real poles x0 = +-(4/3)^(1/4), and its
 * real form spells the small real residue by radicals that cancel: evaluated
 * in machine arithmetic it was wrong in the first or second digit within 0.3
 * of the poles (-0.989194 against -1.0714 at x = -1.084).  The answer is now
 * built from the factors of a doubling-and-adding generator (Miller) over the
 * frame at the root I of 1 + x^2, each factor normalised over Q(gamma) and
 * presented on its own; it agrees with the exact value to 1e-8 at the same
 * points.
 *
 * Checked: the answer verifies (PossibleZeroQ), is continuous on the real line
 * (RealJumps), its steps are certified (StepCertificate), and its machine
 * values at -1.084 and 1.2 match 30-digit evaluation within 1e-8.  The pieces:
 * the stable spelling of a cancelling constant, the integral scale of a root,
 * and the conditioning measure.
 */
#include "trager_test_utils.h"

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-28s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

static void test_si2_ch15(void) {
    TR_TRUE("flF = Integrate[(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4)), x, Method -> \"Trager\"];"
            " FreeQ[flF, Integrate | RootSum | Complex]");
    TR_TRUE("TrueQ[PossibleZeroQ[D[flF, x] - (4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4))]]");
    TR_TRUE("RootSumPresent`RealJumps[(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4)), flF, x] === {}");
    TR_TRUE("FreeQ[flF, UnitStep] || RootSumPresent`StepCertificate[flF, x]");
    /* machine arithmetic against 30 digits, next to the poles and away */
    TR_TRUE("AllTrue[{-1084/1000, 12/10, -108/100, 108/100, -12/10, -15/10, -1/2, 3/10, -2},"
            " Abs[N[flF /. x -> N[#]] - N[flF /. x -> #, 30]] < 10^-8 &]");
    /* the measure of the decision agrees */
    TR_TRUE("Trager`Private`answerDigitsLost[(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4)), flF, x] <= Trager`Private`tragerOption[\"FactoredLogandsDigits\"]");
}

/* The single logand, as before (tragerOption["FactoredLogands"] -> False):
 * still a verified answer, and the measure sees its loss. */
static void test_single_logand_measured(void) {
    TR_TRUE("flG = Trager`WithTragerOptions[{\"FactoredLogands\" -> False},"
            " Integrate[(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4)), x, Method -> \"Trager\"]];"
            " TrueQ[PossibleZeroQ[D[flG, x] - (4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4))]]");
    TR_TRUE("Trager`Private`answerDigitsLost[(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4)), flG, x] > Trager`Private`tragerOption[\"FactoredLogandsDigits\"]");
}

static void test_pieces(void) {
    /* a cancelling constant by the conjugate: the same number, no cancellation */
    TR_TRUE("With[{c = Trager`Private`stableConstants[ArcTanh[x (-249003 + 143762 Sqrt[3])], x]},"
            " c =!= ArcTanh[x (-249003 + 143762 Sqrt[3])] && Abs[Quiet[N[(c - ArcTanh[x (-249003 + 143762 Sqrt[3])]) /. x -> 1/3, 30]]] < 10^-25 &&"
            " Abs[N[c /. x -> 1.] - N[ArcTanh[-249003 + 143762 Sqrt[3]], 30]] < 10^-15]");
    /* a constant that does not cancel is left alone */
    TR_TRUE("Trager`Private`stableConstants[ArcTan[x (5 - Sqrt[3])], x] === ArcTan[x (5 - Sqrt[3])]");
    /* L gamma integral for the roots of the residue polynomial of the example */
    TR_TRUE("Trager`Private`integralRootScale[Z^8 + 27667/24576 Z^4 - 14641/65229815808, Z] === 48");
    /* the frame root: the quadratic factor 1 + x^2 of the radicand (multiplicity 3, prime to 4) */
    TR_TRUE("Trager`Private`factoredFrameRoot[Trager`Private`curveBasis[4, (1 + x^2)^3, x]] === 1 + x^2");
}

int main(void) {
    tr_init();
    TC_TIMED(test_pieces);
    TC_TIMED(test_si2_ch15);
    TC_TIMED(test_single_logand_measured);
    printf("trager_factored_logands: %d assertions passed\n", tr_assertions);
    return 0;
}
