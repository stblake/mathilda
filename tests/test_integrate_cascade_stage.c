/* test_integrate_cascade_stage.c -- Integrate`$LastCascadeStage: the stable
 * name of the stage that closed the last outermost Automatic Integrate (or
 * "<stage> (certificate)" when a stage proved the integrand non-elementary
 * and nothing answered; None when neither), set only by the outermost frame. */
#include "trager_test_utils.h"

int main(void) {
    tr_init();
    /* before any Automatic Integrate */
    TR_EQ("Integrate`$LastCascadeStage", "None");
    /* a rational function: the rational stage */
    TR_TRUE("(Integrate[1/(x^2 + 1), x]; StringQ[Integrate`$LastCascadeStage])");
    TR_EQ("Integrate`$LastCascadeStage", "\"BronsteinRational\"");
    /* a hyperelliptic integral: Bertrand (no internal sub-integral overwrites it) */
    TR_TRUE("With[{F = Integrate[(5 x^9 - 5 x^6 + 9 x^5 - 5 x^4 - x^2 + 1)/"
            "((x^5 - x^2 + x - 1) Sqrt[x^5 + x - 1]), x]}, FreeQ[F, Integrate]]");
    TR_EQ("Integrate`$LastCascadeStage", "\"Bertrand\"");
    /* a certificate: Bertrand proves it, nothing answers */
    TR_TRUE("MatchQ[Quiet[Integrate[1/((x^2 + 1) Sqrt[x^5 - x - 1]), x]], _Integrate]");
    TR_TRUE("StringQ[Integrate`$LastCascadeStage] && "
            "StringEndsQ[Integrate`$LastCascadeStage, \" (certificate)\"]");
    /* a pinned method leaves it unchanged */
    TR_TRUE("(Integrate[x^2, x, Method -> \"BronsteinRational\"]; "
            "StringEndsQ[Integrate`$LastCascadeStage, \" (certificate)\"])");
    /* Linearity closes a sum whose terms other stages integrate: the outermost
     * stage is reported */
    TR_TRUE("(Integrate[Sin[x] + Exp[x], x]; StringQ[Integrate`$LastCascadeStage] && "
            "Integrate`$LastCascadeStage =!= \"None\")");
    /* issue #288: two frequencies with an irrational ratio.  The structure
     * theorem decides the tower over Q(Pi), so RischTranscendental certifies
     * and the elementary-only ParallelMixedTower search (46 s before) is
     * skipped */
    TR_TRUE("MatchQ[Quiet[Integrate[Cos[Pi x]^2 Exp[-Sin[x]], x]], _Integrate]");
    TR_EQ("Integrate`$LastCascadeStage", "\"RischTranscendental (certificate)\"");
    /* nothing answers, nothing proved: None */
    TR_TRUE("(Quiet[Integrate[f[x], x]]; Integrate`$LastCascadeStage === None)");
    printf("integrate_cascade_stage_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
