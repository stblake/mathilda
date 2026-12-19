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

static void tr_no_private(const char* e, const char* file, int line) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{v = %s}, FreeQ[Cases[HoldComplete[v], s_Symbol :> Context[s], {0, Infinity}, Heads -> True],"
             " \"Trager`Private`\" | \"Unnest`Private`\" | \"KummerRadicals`Private`\"]]", e);
    tr_eq(buf, "True", file, line);
}
#define TR_NO_PRIVATE(e) tr_no_private((e), __FILE__, __LINE__)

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
            "Trager`$GoodPrimeLog === gpLog && KeyDrop[Trager`$GoodPrimeRecord, \"Back\"] === goodPrimePublicRecord[gpCtx, None] &&"
            " Length[gpLog] === 13");
    TR_TRUE("gpLog = {}; Trager`$GoodPrimeLog = {}; Trager`TragerIntegrateCurve[1/((x - 3) y), {y^2 - x^3 - 1, y}, x];"
            "Trager`$GoodPrimeLog === gpLog && KeyDrop[Trager`$GoodPrimeRecord, \"Back\"] === goodPrimePublicRecord[gpCtx, None] &&"
            " Length[gpLog] === 9");
    /* the public record (M9): no private symbol, the shifted model's
     * variables z and Y with the map back to the integrand's x and y, and the
     * Unique symbols of the residue field without their session counters */
    TR_NO_PRIVATE("Trager`$GoodPrimeRecord");
    TR_TRUE("Trager`$GoodPrimeRecord[\"B\"][\"x\"] === Trager`z && Trager`$GoodPrimeRecord[\"B\"][\"y\"] === Trager`Y &&"
            " Trager`$GoodPrimeRecord[\"Back\"] === {Trager`z -> 1/x, Trager`Y -> y/x^2} && Trager`$GoodPrimeRecord[\"Z\"] === Trager`Z &&"
            " Trager`$GoodPrimeRecord[\"K\"][\"t\"] === Trager`t");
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
    TR_TRUE("MatchQ[Trager`ThrowDecline[\"z\"], _Trager`TragerFailure] && Trager`TragerFailQ[Trager`ThrowDecline[\"z\"]]");
    TR_TRUE("MatchQ[Catch[Trager`ThrowNonElementary[\"z\"], \"TragerFail\", pfCaught], _Trager`TragerFailure]");
    /* a user's own Throw through a held alias still reaches its Catch */
    TR_TRUE("Catch[Trager`CatchTrager[Throw[1, \"t\"]], \"t\"] === 1");
    TR_TRUE("StringContainsQ[MessageName[Trager`TorsionOrder, \"usage\"], \"returns Infinity\"] &&"
            " StringContainsQ[MessageName[Trager`Hnf, \"usage\"], \"never an uncaught Throw\"]");
    /* the package's own callers keep the Throw */
    TR_TRUE("MatchQ[Trager`CatchTrager[Trager`Private`torsionOrder[pfC5, {1, -1}]], Trager`TragerFailure[\"NonElementary\", _, _]]");
    TR_TRUE("MatchQ[Catch[Trager`Private`torsionOrder[pfC5, {1, -1}], \"TragerFail\"], Trager`Private`tragerFail[\"NonElementary\", _, _]]");
}

/* No public value holds a Trager`Private` symbol (Common.m, tragerPublicForm):
 * the failure object is Trager`TragerFailure, generated variables and pattern
 * variables are public twins, a private function in a pure function its public
 * alias -- and the values still work when passed back (tragerPublicInbound). */

/* M9 (Trager over parameters, ch. 14 sessions): the public views name their
 * fresh symbols without session counters, the kappa of the unnesting is no
 * Global` symbol, GroebnerLex takes free symbols as parameters, and the
 * diagnostics have public twins. */
static void test_stable_names_and_twins(void) {
    /* ComponentResidues: Z and t, not Z8 and t9 */
    TR_TRUE("With[{c = Trager`WithParameters[{apar}, Trager`ComponentResidues[x^2 - 1, (x^2 + 1) (x^4 + apar), 2, x^4 + apar, x]]},"
            " c[\"Z\"] === Trager`Z && c[\"t\"] === Trager`t && c[\"R\"] === (1 + apar)^(-1) + Trager`Z^2]");
    TR_TRUE("Trager`WithParameters[{a}, Trager`ComponentResidues[x^2 - 1, (x^2 + 1) (x^4 + a), 2, x^4 + a, x]] ==="
            " Trager`WithParameters[{a}, Trager`ComponentResidues[x^2 - 1, (x^2 + 1) (x^4 + a), 2, x^4 + a, x]]");
    /* a counter-named symbol of the INPUT keeps its name */
    TR_TRUE("With[{c = Trager`WithParameters[{apar1}, Trager`ComponentResidues[x^2 - 1, (x^2 + 1) (x^4 + apar1), 2, x^4 + apar1, x]]},"
            " !FreeQ[c[\"R\"], apar1]]");
    /* UnnestRadicals: kappa in Trager`, the same name every call */
    TR_TRUE("With[{un = Trager`UnnestRadicals[Sqrt[1 - apar xx^2 + xx Sqrt[apar xx^2 - 1]], xx, uu]},"
            " !FreeQ[un[[1]], Trager`kappa] && FreeQ[un, s_Symbol /; Context[s] === \"Global`\" && StringStartsQ[SymbolName[s], \"kappa\"]]]");
    TR_NO_PRIVATE("Trager`UnnestRadicals[Sqrt[1 - apar xx^2 + xx Sqrt[apar xx^2 - 1]], xx, uu]");
    /* GroebnerLex: b a parameter (field Q(b)), coefficients in lowest terms */
    TR_TRUE("Trager`GroebnerLex[{(1 + bpar^2) zz^2 - 1, yy^2 - xx^2 - 1}, {xx, yy, zz}] === {1 + xx^2 - yy^2, -(1 + bpar^2)^(-1) + zz^2}");
    TR_TRUE("Trager`GroebnerLex[{(1 + bpar^2) zz^2 - 1, yy^2 - xx^2 - 1}, {xx, yy, zz}] ==="
            " Trager`WithParameters[{bpar}, Trager`GroebnerLex[{(1 + bpar^2) zz^2 - 1, yy^2 - xx^2 - 1}, {xx, yy, zz}]]");
    TR_TRUE("Trager`GroebnerLex[{xx^2 - 2, yy - xx}, {yy, xx}] === {-2 + xx^2, -xx + yy}");
    TR_TRUE("StringContainsQ[MessageName[Trager`GroebnerLex, \"usage\"], \"Trager`Private`groebnerLex\"]");
    /* the kappa image of TragerParamRadicals */
    TR_TRUE("Trager`ParamRadicalsImage[1/((xx - Sqrt[apar]) Sqrt[xx^2 + 1]), xx] ==="
            " <|\"Rules\" -> {apar -> Trager`kappa^2}, \"Back\" -> {Trager`kappa -> Sqrt[apar]}, \"Integrand\" -> 1/((xx - Trager`kappa) Sqrt[xx^2 + 1])|>");
    TR_TRUE("Trager`ParamRadicalsImage[1/Sqrt[xx^3 + 1], xx] === None");
    /* the log routes of the last integration */
    TR_TRUE("Trager`TragerIntegrate[1/Sqrt[x^2 + 1], x]; ListQ[Trager`LogRoutes[]]");
    TR_TRUE("Trager`TragerIntegrate[Together[D[Log[1 + Sqrt[x + Sqrt[x^3 + 1]]], x]], x]; Trager`LogRoutes[] === {\"GeneralQBasis\"}");
    TR_TRUE("Trager`TragerIntegrate[1/Sqrt[x^3 + 1], x]; Trager`LogRoutes[] === {}");
    /* the parameter-point log: None by default, a record of every candidate */
    TR_TRUE("Trager`$ParamPointLog === None");
    TR_TRUE("Trager`$ParamPointLog = {}; Trager`TragerIntegrate[1/((x - bpar) (x^5 + 1)^(1/4)), x];"
            " MatchQ[Trager`$ParamPointLog, {{\"trace certificate (paramTraceCertificate)\", {bpar -> _Rational | _Integer}, _String} ..}]");
    TR_TRUE("Trager`$ParamPointLog = None; True");
    TR_TRUE("StringQ[MessageName[Trager`$ParamPointLog, \"usage\"]] && StringQ[MessageName[Trager`LogRoutes, \"usage\"]] &&"
            " StringContainsQ[MessageName[Trager`ParamRadicalsImage, \"usage\"], \"Trager`Private`paramRadicalsImage\"]");
}

static void test_public_values(void) {
    /* D4: a curve with undeclared constants -- the failure object, no Throw */
    TR_TRUE("MatchQ[Trager`GeneralConstantField[y^4 - 3 Sqrt[2] (x^3 + 1)^2, y, x], Trager`TragerFailure[\"Decline\", \"integralBasis\", _]]");
    TR_NO_PRIVATE("Trager`GeneralConstantField[y^4 - 3 Sqrt[2] (x^3 + 1)^2, y, x]");
    TR_TRUE("Trager`TragerFailQ[Trager`GeneralConstantField[y^4 - 3 Sqrt[2] (x^3 + 1)^2, y, x]]");
    TR_TRUE("With[{cf = Trager`WithConstants[{Sqrt[2]}, Trager`GeneralConstantField[y^4 - 3 Sqrt[2] (x^3 + 1)^2, y, x]]},"
            " AssociationQ[cf] && KeyExistsQ[cf, \"F1\"]]");
    /* D5: the Kummer route's certificate */
    TR_NO_PRIVATE("Trager`WithParameters[{a}, Trager`TragerKummerRationalized[1/(Sqrt[x] + (x + a)^(1/3)), x, \"Trager\"]]");
    TR_TRUE("MatchQ[Trager`WithParameters[{a}, Trager`TragerKummerRationalized[1/(Sqrt[x] + (x + a)^(1/3)), x, \"Trager\"]],"
            " Trager`TragerFailure[\"NonElementary\", _String, _]]");
    /* D7: generated variables, pattern variables, pure functions */
    TR_NO_PRIVATE("Trager`ConstPrimitiveElement[{Sqrt[2], 2^(1/3)}]");
    TR_TRUE("With[{pe = Trager`ConstPrimitiveElement[{Sqrt[2], 2^(1/3)}]},"
            " Context @@ {pe[\"t\"]} === \"Trager`\" &&"
            " AllTrue[pe[\"reps\"], PossibleZeroQ[#[[1]] - (#[[2]] /. pe[\"t\"] -> pe[\"theta\"])] &]]");
    TR_NO_PRIVATE("Trager`TowerData[1/(1 + Sqrt[x + Sqrt[x]]), x]");
    TR_NO_PRIVATE("Trager`TowerReduce[1/(1 + Sqrt[x + Sqrt[x]]), Trager`TowerData[1/(1 + Sqrt[x + Sqrt[x]]), x]]");
    /* the public tower passed back reduces as the private one does */
    TR_TRUE("With[{td = Trager`TowerData[1/(1 + Sqrt[x + Sqrt[x]]), x]},"
            " Together[Trager`TowerReduce[1/(1 + Sqrt[x + Sqrt[x]]), td] - 1/(1 + td[[3, 2]])] =!= $Failed &&"
            " PossibleZeroQ[(Trager`TowerReduce[1/(1 + Sqrt[x + Sqrt[x]]), td] /. {td[[3, 2]] -> Sqrt[x + Sqrt[x]], td[[3, 1]] -> Sqrt[x]})"
            "   - 1/(1 + Sqrt[x + Sqrt[x]])]]");
    TR_NO_PRIVATE("Trager`CurveFromRadicals[1/(1 + Sqrt[x + 1] + Sqrt[x - 1]), x, y]");
    TR_TRUE("With[{c = Trager`CurveFromRadicals[1/(1 + Sqrt[x + 1] + Sqrt[x - 1]), x, y]}, c[\"toCurve\"][1/(1 + Sqrt[x + 1] + Sqrt[x - 1])] === c[\"f\"]]");
    /* a public failure passed back is the package's failure again */
    TR_TRUE("Trager`TragerFailQ[Trager`TragerFailure[\"Decline\", \"z\", <||>]]");
    TR_TRUE("StringQ[MessageName[Trager`TragerFailure, \"usage\"]]");
}

/* D6 and the public twins of the reductions: every function of Trager` has a
 * usage; Trager`KummerSplit (option "ReduceExponents") and
 * Trager`UnnestRadicals show the Kummer pieces and the Euler image. */
static void test_twins_and_usages(void) {
    TR_TRUE("StringQ[MessageName[Trager`ElementaryIntegralQ, \"usage\"]]");
    TR_TRUE("Select[Names[\"Trager`*\"], Function[n, With[{full = If[StringStartsQ[n, \"Trager`\"], n, \"Trager`\" <> n]},"
            " ToExpression[\"Length[DownValues[\" <> full <> \"]] > 0\"] &&"
            " !StringQ[ToExpression[\"MessageName[\" <> full <> \", \\\"usage\\\"]\"]]]]] === {}");
    TR_TRUE("Trager`KummerSplit[x^(3/2)/(x + 1) + Sqrt[x] + 1/((x - 2) (x^3 + 1)^(1/3)), x] ==="
            " {{1/(1 + x^3)^(1/3), 1/(-2 + x), True}, {Sqrt[x], 1, False}, {x^(3/2), 1/(1 + x), False}}");
    TR_TRUE("Trager`KummerSplit[x^(3/2)/(x + 1) + Sqrt[x] + 1/((x - 2) (x^3 + 1)^(1/3)), x, \"ReduceExponents\" -> True] ==="
            " {{(1 + x^3)^(2/3), 1/((-2 - x + x^2) (1 - x + x^2)), True}, {Sqrt[x], (1 + 2 x)/(1 + x), True}}");
    TR_TRUE("Quiet[Trager`KummerSplit[Sqrt[x], x, \"Foo\" -> 1]] === $Failed");
    TR_TRUE("Options[Trager`KummerSplit] === {\"ReduceExponents\" -> False}");
    /* the Euler image of 1/Sqrt[x + Sqrt[x^2 + 1]] in the user's variable u, mapped back */
    TR_NO_PRIVATE("Trager`UnnestRadicals[1/Sqrt[x + Sqrt[x^2 + 1]], x]");
    TR_TRUE("With[{r = Trager`UnnestRadicals[1/Sqrt[x + Sqrt[x^2 + 1]], x, u]},"
            " r[[2]] === u && FreeQ[r[[1]], x] && r[[5]] === True &&"
            " PossibleZeroQ[D[r[[3]][Integrate[r[[1]], u]], x] - 1/Sqrt[x + Sqrt[x^2 + 1]]]]");
    TR_TRUE("Trager`UnnestRadicals[Sqrt[x], x] === $Failed || ListQ[Trager`UnnestRadicals[Sqrt[x], x]]");
}

int main(void) {
    alarm(400);
    tr_init();
    test_options();
    test_constants_parameters();
    test_good_prime_log();
    test_public_failures();
    test_public_values();
    test_twins_and_usages();
    test_stable_names_and_twins();
    printf("trager_public_scoping: %d assertions passed\n", tr_assertions);
    return 0;
}
