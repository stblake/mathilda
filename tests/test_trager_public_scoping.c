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
            " Trager`$GoodPrimeRecord[\"Back\"] === {Trager`z -> 1/x, Trager`Y -> y/x^2} && StringMatchQ[ToString[Trager`$GoodPrimeRecord[\"Z\"], InputForm], RegularExpression[\"(Trager`)?Z[0-9]*\"]] &&"
            " StringMatchQ[ToString[Trager`$GoodPrimeRecord[\"K\"][\"t\"], InputForm], RegularExpression[\"(Trager`)?t[0-9]*\"]]");
    /* the radical engine writes the same log, with the reason of each prime */
    TR_TRUE("Trager`$GoodPrimeLog = {}; opG = x^4 - 3; opE = (x^2 - 1) (x^2 + 2) opG; opB = Trager`CurveBasis[2, opG, x];"
            " opR = Trager`ComponentResidues[x^2 + 1, opE, 2, opG, x]; opb = Flatten[opR[\"coeffs\"]];"
            " opC = Join[opR, <|\"B\" -> opB, \"genus\" -> 1, \"N\" -> x^2 + 1, \"E\" -> opE, \"Ep\" -> D[opE, x]|>];"
            " opP = Trager`GoodPrimes[opC, 2];"
            " Cases[Trager`$GoodPrimeLog, {p_, \"good\"} :> p] === {11, 59} &&"
            " MemberQ[Trager`$GoodPrimeLog, {17, \"frame\"}] && AllTrue[Trager`$GoodPrimeLog[[All, 2]], StringQ]");
    /* a coefficient vector of the wrong length or of nonzero degree */
    TR_TRUE("Trager`OrderModP[opC, opb, opP[[1]]] === 1");
    TR_TRUE("Quiet[Trager`OrderModP[opC, {1}, opP[[1]]]] === $Failed && Check[Trager`OrderModP[opC, {1}, opP[[1]]], \"msg\"] === \"msg\"");
    TR_TRUE("Quiet[Trager`OrderModP[opC, opb + UnitVector[Length[opb], 1], opP[[1]]]] === $Failed");
    TR_TRUE("Trager`$GoodPrimeLog = None; Trager`$GoodPrimeRecord = None; True");
}

/* The 4-argument TragerIntegrateCurve names the generator Trager`Y, not a
 * symbol of the session (Y16). */
static void test_curve_generator_name(void) {
    TR_TRUE("With[{r = Trager`TragerIntegrateCurve[1/((x^3 - 1) (x^3 + 2)), x, 3, (x^3 + 2)^2]},"
            " r[\"Y\"] === Trager`Y && !FreeQ[r[\"Logs\"], Trager`Y]]");
    /* the two halves of a Round 2 step, over Q and over Q(tpa) */
    TR_TRUE("Trager`TraceRadical[y^2 - x^3, {x, y}, x] === {x, y} && Trager`Idealizer[y^2 - x^3, {x, y}, x] === {1, y/x}");
    TR_TRUE("FixedPoint[Trager`Idealizer[y^3 - x^5, {x, y}, x, #] &, {1, y, y^2}] === {1, y/x, y^2/x^3}");
    TR_TRUE("Together[Last[Trager`Idealizer[y^2 - (x - tpa)^2 (x + 1), {x, y}, x - tpa]] - y/(x - tpa)] === 0");
    TR_TRUE("Trager`Idealizer[y^2 - x^3, {x, y}, x, {1}] === $Failed");
    TR_TRUE("Trager`ContinuityRepair[1/(1 + x^2), ArcTan[(x + 1)/(1 - x)], x] === {ArcTan[x], {}}");
    TR_TRUE("Module[{r}, LoadModule[\"gunther/GeneralisedGunther.m\"];"
            " r = GeneralisedGunther`GuntherReduce[x/(x^3 - 4), x^3 - 1, 2, 1, x];"
            " r[\"Fibres\"][[1]][\"OrdersModP\"] === {{5, 3}, {11, 3}, {17, 3}} && !FreeQ[r[\"Fibres\"], GeneralisedGunther`z] &&"
            " FreeQ[Cases[HoldComplete[r], s_Symbol :> Context[s], {0, Infinity}, Heads -> True], \"GeneralisedGunther`Private`\"]]");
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
    /* ComponentResidues: Z and t (Z1, t1, ... once those stand for the
     * symbols of an earlier call: the registry is a bijection), never the
     * session counters of Unique */
    TR_TRUE("With[{c = Trager`WithParameters[{apar}, Trager`ComponentResidues[x^2 - 1, (x^2 + 1) (x^4 + apar), 2, x^4 + apar, x]]},"
            " Context[Evaluate[c[\"Z\"]]] === \"Trager`\" && Context[Evaluate[c[\"t\"]]] === \"Trager`\" &&"
            " StringMatchQ[SymbolName[c[\"Z\"]], RegularExpression[\"Z[0-9]*\"]] && StringMatchQ[SymbolName[c[\"t\"]], RegularExpression[\"t[0-9]*\"]] &&"
            " c[\"R\"] === (1 + apar)^(-1) + c[\"Z\"]^2]");
    /* two calls make two different private symbols, so their public values
     * differ in the names only */
    TR_TRUE("With[{c1 = Trager`WithParameters[{a}, Trager`ComponentResidues[x^2 - 1, (x^2 + 1) (x^4 + a), 2, x^4 + a, x]],"
            " c2 = Trager`WithParameters[{a}, Trager`ComponentResidues[x^2 - 1, (x^2 + 1) (x^4 + a), 2, x^4 + a, x]]},"
            " c1[\"t\"] =!= c2[\"t\"] && c1[\"Z\"] =!= c2[\"Z\"] && (c1 /. {c1[\"t\"] -> c2[\"t\"], c1[\"Z\"] -> c2[\"Z\"]}) === c2]");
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
    /* its kappa is Trager`kappa, or kappa1, ... when Trager`kappa stands
     * already for another symbol (UnnestRadicals' kappa above) */
    TR_TRUE("With[{im = Trager`ParamRadicalsImage[1/((xx - Sqrt[apar]) Sqrt[xx^2 + 1]), xx]}, With[{k = im[\"Back\"][[1, 1]]},"
            " Context[k] === \"Trager`\" && StringMatchQ[SymbolName[k], RegularExpression[\"kappa[0-9]*\"]] && k =!= Trager`kappa &&"
            " im === <|\"Rules\" -> {apar -> k^2}, \"Back\" -> {k -> Sqrt[apar]}, \"Integrand\" -> 1/((xx - k) Sqrt[xx^2 + 1])|>]]");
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

/* v0.7328 regression: the public twins form a session-wide bijection
 * (Common.m, tragerPublicTwinName).  v0.7328 named every Unique symbol of a
 * public value by its letters alone, so the residue-field generator t of
 * Trager`ComponentResidues and the t that Trager`GoodPrimes made both became
 * Trager`t; passed back, both reached the implementation as the last one
 * registered, and every multiple of the residue divisor of
 * dx/((x - 5) Sqrt[x^3 + 4]) modulo 29 tested principal -- order 1 where it
 * is 15 (Symbolic Integration II, Section 9.5, examples/ch09/screen.m). */
static void test_twin_bijection(void) {
    char* r = tr_eval(
        "bjC5 = Join[Trager`ComponentResidues[1, (x - 5) (x^3 + 4), 2, x^3 + 4, x], <|\"B\" -> Trager`CurveBasis[2, x^3 + 4, x],"
        " \"genus\" -> 1, \"N\" -> 1, \"E\" -> (x - 5) (x^3 + 4), \"Ep\" -> D[(x - 5) (x^3 + 4), x]|>];"
        " bjG5 = Trager`WithTragerOptions[{\"RadicalInfinityFrame\" -> False}, Trager`GoodPrimes[bjC5, 4]];"
        " {bjFr, bjRed} = Trager`ModPFrame[bjC5, bjG5[[2]]]; bjF29 = Trager`FieldGF[29];"
        " bjCl = Trager`SpecFrameClass[bjF29, bjFr, <|\"res\" -> bjC5[\"residues\"], \"b\" -> {1, -1}, \"ref\" -> None|>, bjRed]; True");
    free(r);
    TR_TRUE("(Trager`JacZeroQ[Trager`JacMultiple[bjF29, bjFr[\"B\"], bjCl, #]] & /@ {15, 10, 30, 6, 30}) === {True, False, True, False, True}");
    TR_TRUE("bjG5[[2]][\"p\"] === 29 && Trager`OrderModP[bjC5, {1, -1}, bjG5[[2]]] === 15");
    /* no public name stands for two symbols: the twins t, t1, ..., Z, Z1, ... registered so far stand for distinct symbols */
    TR_TRUE("With[{bs = Trager`Private`tragerPublicBack[If[StringStartsQ[#, \"Trager`\"], #, \"Trager`\" <> #]] & /@"
            "   Select[Names[\"Trager`*\"], StringMatchQ[#, RegularExpression[\"(Trager`)?[tZ][0-9]*\"]] &]},"
            " Count[bs, HoldComplete[_]] >= 4 && DuplicateFreeQ[Cases[bs, HoldComplete[_]]]]");
    /* a chained computation over Q(params): (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + qpar])
     * (Section 14.4, examples/ch14/torsion.m), with the residues of a second
     * curve made in between (a second t and Z), specialised at a = 8/5 and
     * reduced modulo its good primes.  The public chain must answer exactly
     * as the private chain does: orders 3, 5, 6 modulo 11, 19, 23, and the
     * k-th multiple of the class principal exactly when the order divides k
     * (v0.7328: principal for every k). */
    r = tr_eval(
        "bpC = Trager`WithParameters[{qpar}, Trager`ComponentResidues[x^2 - 1, (x^2 + 1) (x^4 + qpar), 2, x^4 + qpar, x]];"
        " bpO = Trager`ComponentResidues[1, (x - 5) (x^3 + 4), 2, x^3 + 4, x];"
        " bpCtx = Join[bpC, <|\"B\" -> Trager`WithParameters[{qpar}, Trager`CurveBasis[2, x^4 + qpar, x]], \"genus\" -> 1, \"N\" -> x^2 - 1,"
        " \"E\" -> (x^2 + 1) (x^4 + qpar), \"Ep\" -> D[(x^2 + 1) (x^4 + qpar), x]|>];"
        " bpSpec = <|\"res\" -> bpC[\"residues\"], \"b\" -> {1, -1}, \"ref\" -> None|>;"
        " bpS8 = Trager`WithParameters[{qpar}, Trager`ParamGoodSpecialization[bpCtx, bpSpec, {qpar -> 8/5}]][[1]];"
        " bpG = Trager`WithTragerOptions[{\"RadicalInfinityFrame\" -> False}, Trager`GoodPrimes[bpS8, 3]];"
        " bpJac[g_] := Module[{fr, red, F = Trager`FieldGF[g[\"p\"]], cl}, {fr, red} = Trager`ModPFrame[bpS8, g];"
        "   cl = Trager`SpecFrameClass[F, fr, <|\"res\" -> bpS8[\"residues\"], \"b\" -> {1, -1}, \"ref\" -> None|>, red];"
        "   Trager`JacZeroQ[Trager`JacMultiple[F, fr[\"B\"], cl, #]] & /@ Range[6]]; True");
    free(r);
    TR_TRUE("bpC[\"t\"] =!= bpO[\"t\"] && bpC[\"Z\"] =!= bpO[\"Z\"]");
    TR_TRUE("({#[\"p\"], Trager`OrderModP[bpS8, {1, -1}, #]} & /@ bpG) === {{11, 3}, {19, 5}, {23, 6}}");
    TR_TRUE("bpJac /@ bpG === {{False, False, True, False, False, True}, {False, False, False, False, True, False},"
            " {False, False, False, False, False, True}}");
    /* the same chain through the private functions */
    r = tr_eval(
        "ppC = Trager`WithParameters[{qpar}, Trager`Private`componentResidues[x^2 - 1, (x^2 + 1) (x^4 + qpar), 2, x^4 + qpar, x]];"
        " ppCtx = Join[ppC, <|\"B\" -> Trager`WithParameters[{qpar}, Trager`Private`curveBasis[2, x^4 + qpar, x]], \"genus\" -> 1, \"N\" -> x^2 - 1,"
        " \"E\" -> (x^2 + 1) (x^4 + qpar), \"Ep\" -> D[(x^2 + 1) (x^4 + qpar), x]|>];"
        " ppSpec = <|\"res\" -> ppC[\"residues\"], \"b\" -> {1, -1}, \"ref\" -> None|>;"
        " ppS8 = Trager`WithParameters[{qpar}, Trager`Private`paramGoodSpecialization[ppCtx, ppSpec, {qpar -> 8/5}]][[1]]; True");
    free(r);
    TR_TRUE("(ppS8[\"R\"] /. ppC[\"Z\"] -> Z) === (bpS8[\"R\"] /. bpC[\"Z\"] -> Z) === 5 + 13 Z^2");
    TR_TRUE("Trager`WithParameters[{qpar}, Trager`ParamTorsionOrderSpec[bpCtx, bpSpec]] === Infinity &&"
            " MatchQ[Trager`WithParameters[{qpar}, Catch[Trager`Private`paramTorsionOrderSpec[ppCtx, ppSpec], \"TragerFail\"]],"
            " Trager`Private`tragerFail[\"NonElementary\", _, _]]");
}

/* SI II, Chapter 15 ("The Form of the Answer"): the presentation switches
 * and the public twins of the presentation diagnostics, so that a session
 * shows each step of the presentation without RootSumPresent` or a private
 * name.  Trager.m loads algebraic/RootSumPresent.m. */
static void test_presentation_switches(void) {
    TR_TRUE("MemberQ[$Packages, \"RootSumPresent`\"] || DownValues[RootSumPresent`RealJumps] =!= {}");
    TR_TRUE("SubsetQ[Trager`TragerOptionNames[], {\"RealForm\", \"ContinuityRepair\", \"EvenQuarticDenest\"}] &&"
            " {Trager`TragerOption[\"RealForm\"], Trager`TragerOption[\"ContinuityRepair\"], Trager`TragerOption[\"EvenQuarticDenest\"]} === {True, True, True}");
    TR_TRUE("AllTrue[{Trager`RealJumps, Trager`RootSumCandidates, Trager`StepCertificate, Trager`ExplicitRoots},"
            " StringQ[MessageName[#, \"usage\"]] &]");
    TR_TRUE("With[{u = MessageName[Trager`TragerOption, \"usage\"]}, StringQ[u] && AllTrue[{\"RealForm\", \"ContinuityRepair\", \"EvenQuarticDenest\"}, StringContainsQ[u, #] &]]");
    /* "RealForm" -> False: the complex logarithm of the construction */
    TR_TRUE("With[{f = (2 + x^2)/((x^2 - 2) Sqrt[x^4 - 5 x^2 + 4])},"
            " With[{r = Trager`WithTragerOptions[{\"RealForm\" -> False}, Integrate[f, x, Method -> \"Trager\"]]},"
            "  !FreeQ[r, Complex] && !FreeQ[r, Log] && FreeQ[r, ArcTan] && PossibleZeroQ[D[r, x] - f]] &&"
            " Integrate[f, x, Method -> \"Trager\"] === -ArcTan[x/Sqrt[4 - 5 x^2 + x^4]]]");
    TR_TRUE("With[{f = x/((x^2 - 3) Sqrt[x^3 + 3 x])},"
            " With[{r = Trager`WithTragerOptions[{\"RealForm\" -> False}, Integrate[f, x, Method -> \"Trager\"]]},"
            "  !FreeQ[r, RootSum] && PossibleZeroQ[D[r, x] - f]]]");
    /* "ContinuityRepair" -> False: the real form as built jumps by Pi Sqrt[3]/2 at 2.549;
     * the default is continuous (Trager`RealJumps) */
    TR_TRUE("With[{f = x^(1/3)/(1 + x)}, With[{r0 = Trager`WithTragerOptions[{\"ContinuityRepair\" -> False}, Integrate[f, x, Method -> \"Trager\"]],"
            "   r1 = Integrate[f, x, Method -> \"Trager\"]},"
            "  PossibleZeroQ[D[r0, x] - f] && FreeQ[r0, RootSum | Complex] && Length[Trager`RealJumps[f, r0, x]] === 1 &&"
            "  Abs[Trager`RealJumps[f, r0, x][[1, 2]]] > 2.7 && Trager`RealJumps[f, r1, x] === {}]]");
    /* "EvenQuarticDenest" -> False: the nested roots, a larger real form */
    TR_TRUE("With[{f = 1/((x^2 + x + a) Sqrt[x])}, With[{r0 = Trager`WithTragerOptions[{\"EvenQuarticDenest\" -> False}, Integrate[f, x, Method -> \"Trager\"]],"
            "   r1 = Integrate[f, x, Method -> \"Trager\"]},"
            "  PossibleZeroQ[D[r0, x] - f] && FreeQ[r0, RootSum] && LeafCount[r0] > LeafCount[r1]]]");
    /* the switches are restored */
    TR_TRUE("{Trager`TragerOption[\"RealForm\"], Trager`TragerOption[\"ContinuityRepair\"], Trager`TragerOption[\"EvenQuarticDenest\"]} === {True, True, True}"
            " && RootSumPresent`Private`$ContinuityRepair === True && RootSumPresent`Private`$ParamBiquadraticDenest === True");
    /* the public twins of the diagnostics */
    TR_TRUE("Trager`ExplicitRoots[z^4 - 1/1728, z] === RootSumPresent`ExplicitRoots[z^4 - 1/1728, z] && Length[Trager`ExplicitRoots[z^4 - 1/1728, z]] === 4");
    TR_TRUE("Trager`ExplicitRoots[z^3 - a, z, 7] === $Failed");
    TR_TRUE("Trager`StepCertificate[ArcTan[x], x] === True && Trager`RealJumps[1/(1 + x^2), ArcTan[x], x] === {}");
    TR_TRUE("With[{f = 1/(1 + x^2)}, Length[Trager`RealJumps[f, -ArcTan[1/x], x]] === 1]");
    TR_TRUE("With[{f = x/((x^2 - 3) Sqrt[x^3 + 3 x])},"
            " With[{cs = Trager`RootSumCandidates[f, Trager`WithTragerOptions[{\"LogPresentation\" -> False}, Integrate[f, x, Method -> \"Trager\"]], x]},"
            "  ListQ[cs] && cs =!= {} && FreeQ[First[cs], RootSum] && PossibleZeroQ[D[First[cs], x] - f]]]");
    TR_TRUE("Module[{v = Trager`RootSumCandidates[x^3 (qpb x^3 - qpa)^(2/3), Trager`WithTragerOptions[{\"LogPresentation\" -> False}, Integrate[x^3 (qpb x^3 - qpa)^(2/3), x, Method -> \"Trager\"]], x]},"
            " v =!= {} && FreeQ[Cases[HoldComplete[v], s_Symbol :> Context[s], {0, Infinity}, Heads -> True], \"Trager`Private`\" | \"RootSumPresent`Private`\"]]");
}

int main(void) {
    alarm(400);
    tr_init();
    test_options();
    test_constants_parameters();
    test_good_prime_log();
    test_curve_generator_name();
    test_public_failures();
    test_public_values();
    test_twins_and_usages();
    test_stable_names_and_twins();
    test_twin_bijection();
    test_presentation_switches();
    printf("trager_public_scoping: %d assertions passed\n", tr_assertions);
    return 0;
}
