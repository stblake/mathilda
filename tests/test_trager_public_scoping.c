/* test_trager_public_scoping.c
 *
 * The public scoping surface of the Trager package (src/internal/trager/
 * Trager.m), through which a session runs the library under changed internal
 * state without naming a Trager`Private` symbol:
 *   - Trager`WithTragerOptions[{"name" -> v, ...}, expr]: the internal settings
 *     (TragerOption) changed for expr and restored on every exit -- normal,
 *     Throw, Abort, TimeConstrained -- and an unknown name is a message;
 *   - Trager`WithConstants[{c, ...}, expr] / Trager`WithParameters[{a, ...},
 *     expr]: the constant field Q(c, ...) and the parameters declared for expr;
 *   - Trager`$GoodPrimeLog / Trager`$GoodPrimeRecord: the general engine's
 *     search for good primes, prime by prime with the reason of each
 *     rejection, matched against the wrapper on generalModPData that the
 *     suites used before (test_trager_prime_bound.c);
 *   - the public aliases never leak the package's internal Throw: an order
 *     function answers Infinity for a NonElementary certificate, any other
 *     alias returns the tragerFail[...] object (Section 9.5 of the
 *     Symbolic Integration II book, dx/((x - 5) Sqrt[x^3 + 4])).
 * Every call below goes through the public names only (the suite's context
 * path holds Trager`Private`, but the names are written in full).
 */
#include "trager_test_utils.h"
#include <unistd.h>

static void test_options(void) {
    TR_TRUE("Trager`TragerOption[\"LogDerivativeScreen\"] === True && Trager`TragerOption[\"ModularPrincipalTest\"] === True");
    TR_TRUE("Trager`WithTragerOptions[{\"LogDerivativeScreen\" -> False, \"ModularPrincipalTest\" -> False, \"CurveOwnLogand\" -> False},"
            " {Trager`TragerOption[\"LogDerivativeScreen\"], Trager`TragerOption[\"ModularPrincipalTest\"], Trager`TragerOption[\"CurveOwnLogand\"]}]"
            " === {False, False, False}");
    TR_TRUE("{Trager`TragerOption[\"LogDerivativeScreen\"], Trager`TragerOption[\"ModularPrincipalTest\"], Trager`TragerOption[\"CurveOwnLogand\"]}"
            " === {True, True, True}");
    /* nested: the inner change is undone, the outer one kept */
    TR_TRUE("Trager`WithTragerOptions[{\"KauersMaxPower\" -> 3},"
            " {Trager`WithTragerOptions[{\"KauersMaxPower\" -> 5}, Trager`TragerOption[\"KauersMaxPower\"]], Trager`TragerOption[\"KauersMaxPower\"]}]"
            " === {5, 3} && Trager`TragerOption[\"KauersMaxPower\"] === 16");
    /* restored on Throw, Abort and a TimeConstrained timeout */
    TR_TRUE("Catch[Trager`WithTragerOptions[{\"LogDerivativeScreen\" -> False}, Throw[Trager`TragerOption[\"LogDerivativeScreen\"], \"t\"]], \"t\"]"
            " === False && Trager`TragerOption[\"LogDerivativeScreen\"] === True");
    TR_TRUE("CheckAbort[Trager`WithTragerOptions[{\"LogDerivativeScreen\" -> False}, Abort[]], \"ab\"] === \"ab\""
            " && Trager`TragerOption[\"LogDerivativeScreen\"] === True");
    TR_TRUE("TimeConstrained[Trager`WithTragerOptions[{\"LogDerivativeScreen\" -> False}, While[True, Null]], 0.3, \"tc\"] === \"tc\""
            " && Trager`TragerOption[\"LogDerivativeScreen\"] === True");
    /* an unknown name or a malformed spec is a message, the body unevaluated */
    TR_TRUE("tsRan = False; Quiet[Trager`WithTragerOptions[{\"NoSuchSetting\" -> 1}, tsRan = True]] === $Failed && !tsRan");
    TR_TRUE("Check[Trager`WithTragerOptions[{\"NoSuchSetting\" -> 1}, 1], \"msg\", Trager`WithTragerOptions::unknown] === \"msg\"");
    TR_TRUE("Check[Trager`WithTragerOptions[{3}, 1], \"msg\", Trager`WithTragerOptions::spec] === \"msg\"");
    TR_TRUE("Quiet[Trager`WithTragerOptions[{\"NoSuchSetting\" -> 1}, 1]]; !MemberQ[Trager`TragerOptionNames[], \"NoSuchSetting\"]");
    TR_TRUE("SubsetQ[Trager`TragerOptionNames[], {\"LogDerivativeScreen\", \"CurveOwnLogand\", \"ModularPrincipalTest\", \"NativeGFq\"}]");
    /* a real run under a changed setting: the verdict does not depend on it */
    TR_TRUE("Trager`WithTragerOptions[{\"ModularPrincipalTest\" -> False}, Trager`TragerIntegrateCurve[1/((x - 3) y), {y^2 - x^3 - 1, y}, x]]"
            " === Trager`TragerIntegrateCurve[1/((x - 3) y), {y^2 - x^3 - 1, y}, x]");
    TR_TRUE("MemberQ[Attributes[Trager`WithTragerOptions], HoldRest] && MemberQ[Attributes[Trager`WithTragerOptions], Protected]");
}

static void test_constants_parameters(void) {
    TR_TRUE("Trager`WithConstants[{Sqrt[2]}, Trager`TragerExtension[]] === {Sqrt[2]} && Trager`TragerExtension[] === {}");
    TR_TRUE("Trager`WithConstants[{Sqrt[2]}, Length[Trager`TragerFactorList[z^2 - 2]]] === 3");
    TR_TRUE("Trager`WithConstants[{Sqrt[2]}, Trager`ConstantFieldNumberQ[1 + Sqrt[2]/3]] && !Trager`ConstantFieldNumberQ[1 + Sqrt[2]/3]");
    TR_TRUE("Trager`WithParameters[{a}, Trager`ConstantFieldNumberQ[a^2 + 1/2]] && !Trager`ConstantFieldNumberQ[a^2 + 1/2]");
    TR_TRUE("Catch[Trager`WithParameters[{a}, Throw[1, \"t\"]], \"t\"] === 1 && !Trager`ConstantFieldNumberQ[a]");
    TR_TRUE("Quiet[Trager`WithParameters[{1}, 0]] === $Failed && Quiet[Trager`WithConstants[x, 0]] === $Failed");
    TR_TRUE("Check[Trager`WithConstants[{y}, 0], \"msg\", Trager`WithConstants::spec] === \"msg\"");
    /* the Tuitman L-polynomial over Q(Sqrt[2]) (TuitmanK.m) needs the field declared */
    TR_TRUE("ListQ[Trager`WithConstants[{Sqrt[2]}, Trager`TuitmanKLPolynomial[y^2 - z^3 - Sqrt[2], y, z, 17, 1]]]");
}

static void test_good_prime_log(void) {
    TR_TRUE("Trager`$GoodPrimeLog === None && Trager`$GoodPrimeRecord === None");
    /* nothing is recorded by default */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 3) y), {y^2 - x^3 - 1, y}, x]; Trager`$GoodPrimeLog === None && Trager`$GoodPrimeRecord === None");
    TR_TRUE("Trager`$GoodPrimeLog = {}; Trager`TragerIntegrateCurve[1/((x - 3) y), {y^2 - x^3 - 1, y}, x];"
            " Trager`$GoodPrimeLog === {{3, \"genus\"}, {5, \"residue\"}, {7, \"B\"}, {11, \"residue\"}, {13, \"residue\"},"
            " {17, \"residue\"}, {19, \"good\"}, {23, \"residue\"}, {29, \"good\"}}");
    TR_TRUE("AssociationQ[Trager`$GoodPrimeRecord] && AssociationQ[Trager`$GoodPrimeRecord[\"B\"]] &&"
            " Trager`$GoodPrimeRecord[\"B\"][\"y\"] =!= Trager`$GoodPrimeRecord[\"B\"][\"x\"]");
    TR_TRUE("Trager`$GoodPrimeLog = {}; Trager`TragerIntegrateCurve[1/((x - 1) y), {y^2 - x (x - 15) (x - 30) (x + 15) (x - 45), y}, x];"
            " Trager`$GoodPrimeLog === {{3, \"genus\"}, {5, \"genus\"}, {7, \"B\"}, {11, \"B\"}, {13, \"residue\"}, {17, \"residue\"},"
            " {19, \"residue\"}, {23, \"residue\"}, {29, \"B\"}, {31, \"residue\"}, {37, \"good\"}, {41, \"residue\"}, {43, \"good\"}}");
    /* the same as the wrapper idiom records, prime for prime */
    TR_TRUE("gpLog = {}; gpCtx = None;"
            "generalModPData[ctx_Association, p_Integer] /; !TrueQ[gpIn] := Block[{gpIn = True},"
            "  With[{r = generalModPData[ctx, p]}, gpCtx = ctx;"
            "    AppendTo[gpLog, {p, If[r === None, generalModPWhy, \"good\"]}]; r]];"
            "Trager`$GoodPrimeLog = {};"
            "Trager`TragerIntegrateCurve[1/((x - 1) y), {y^2 - x (x - 15) (x - 30) (x + 15) (x - 45), y}, x];"
            "Trager`$GoodPrimeLog === gpLog && Trager`$GoodPrimeRecord === gpCtx && Length[gpLog] === 13");
    TR_TRUE("gpLog = {}; Trager`$GoodPrimeLog = {}; Trager`TragerIntegrateCurve[1/((x - 3) y), {y^2 - x^3 - 1, y}, x];"
            "Trager`$GoodPrimeLog === gpLog && Trager`$GoodPrimeRecord === gpCtx && Length[gpLog] === 9");
    TR_TRUE("Trager`$GoodPrimeLog = None; Trager`$GoodPrimeRecord = None; True");
}

/* A public alias catches the "TragerFail" throw of its implementation: the
 * order of the residue divisor of dx/((x - 5) Sqrt[x^3 + 4]) modulo 5 and
 * 13 disagree, and Trager`TorsionOrder answered Hold[Throw[...]]. */
static void test_public_failures(void) {
    char* r = tr_eval(
        "pfC5 = Join[Trager`ComponentResidues[1, (x - 5) (x^3 + 4), 2, x^3 + 4, x],"
        " <|\"B\" -> Trager`CurveBasis[2, x^3 + 4, x], \"genus\" -> 1, \"N\" -> 1, \"E\" -> (x - 5) (x^3 + 4),"
        " \"Ep\" -> D[(x - 5) (x^3 + 4), x]|>]; pfSpec = <|\"res\" -> pfC5[\"residues\"], \"b\" -> {1, -1}, \"ref\" -> None|>; True");
    free(r);
    TR_TRUE("Trager`TorsionOrder[pfC5, {1, -1}] === Infinity");
    TR_TRUE("Trager`TorsionOrderSpec[pfC5, pfSpec] === Infinity");
    TR_TRUE("Trager`TorsionScreen[pfC5, pfSpec, Infinity] === False");
    TR_TRUE("Trager`TorsionScreen[pfC5, pfSpec, Trager`TorsionOrder[pfC5, {1, -1}]] === False");
    /* with the frame at a finite fibre the two primes give 15, and a third refutes it */
    TR_TRUE("Trager`WithTragerOptions[{\"RadicalInfinityFrame\" -> False}, Trager`TorsionOrder[pfC5, {1, -1}]] === 15");
    TR_TRUE("Trager`WithTragerOptions[{\"RadicalInfinityFrame\" -> False}, Trager`TorsionScreen[pfC5, pfSpec, 15]] === False");
    /* any other failure: the tragerFail object, no Throw */
    TR_TRUE("MatchQ[Trager`ThrowDecline[\"z\"], _Trager`Private`tragerFail] && Trager`TragerFailQ[Trager`ThrowDecline[\"z\"]]");
    TR_TRUE("MatchQ[Catch[Trager`ThrowNonElementary[\"z\"], \"TragerFail\", pfCaught], _Trager`Private`tragerFail]");
    /* a user's own Throw through a held alias still reaches its Catch */
    TR_TRUE("Catch[Trager`CatchTrager[Throw[1, \"t\"]], \"t\"] === 1");
    TR_TRUE("StringContainsQ[MessageName[Trager`TorsionOrder, \"usage\"], \"returns Infinity\"] &&"
            " StringContainsQ[MessageName[Trager`Hnf, \"usage\"], \"never an uncaught Throw\"]");
    /* the package's own callers keep the Throw */
    TR_TRUE("MatchQ[Trager`CatchTrager[Trager`Private`torsionOrder[pfC5, {1, -1}]], Trager`Private`tragerFail[\"NonElementary\", _, _]]");
}

int main(void) {
    alarm(400);
    tr_init();
    test_options();
    test_constants_parameters();
    test_good_prime_log();
    test_public_failures();
    printf("trager_public_scoping: %d assertions passed\n", tr_assertions);
    return 0;
}
