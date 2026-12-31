/* test_bronstein_general_integrate.c -- Hermite reduction, residues,
 * logarithms (GeneralHermite.m, GeneralResidues.m, GeneralLogPart.m), the
 * decision (GeneralIntegrate.m) and its route in Method -> "Bronstein".
 * Notes G3, G5-G7.
 */
#include "bronstein_test_utils.h"

static void setup(void) {
    br_run("mk[f_] := (brGLevelMemo = <||>; brPlaceMemo = <||>; zT = brDFTower[f, x]; zK = zT[\"K\"]; zL = brGLevel[zK, {zT[\"f\"]}]; zc = brGIn[zL, zT[\"f\"]]);"
           " tr0[v_] := afMinus[zL[\"F\"], v, rc[zL[\"F\"], brGTraceVec[zL, v]/zL[\"n\"] #] & /@ brGOne[zL]]; zF0 = fieldFn[{x}]; True");
}

static void test_hermite_residues(void) {
    br_run("mk[D[Sqrt[Log[x] + Sqrt[Log[x]]]/(Log[x] - 3)^2, x]]; {zh, zr} = brGHermite[zL, zc]; True");
    BR_TRUE("AllTrue[afMinus[zL[\"F\"], afPlus[zL[\"F\"], brGD[zL, zh], zr], zc], # === 0 &]");
    BR_TRUE("AllTrue[brFieldSquareFree[zL[\"F\"], First[brGSplitSpecial[zL, First[brGDenominator[zL, zr]]]], zL[\"z\"]], #[[2]] === 1 &]");
    BR_EQ("brGResidueData[zL, zr][\"R\"]", "1");
    BR_TRUE("brGCharPoly[zF0, {{0, x}, {1, 0}}, Z] === Z^2 - x");
    /* Sqrt[L + Sqrt[L]]/(x (1 + L)): residues at L = -1, constants */
    br_run("mk[Sqrt[Log[x] + Sqrt[Log[x]]]/(x (1 + Log[x]))]; {zh, zr} = brGHermite[zL, zc]; zrd = brGResidueData[zL, zr]; True");
    BR_TRUE("Exponent[zrd[\"R\"], zrd[\"Z\"]] === 4 && brGResidueCriterion[zL, zrd[\"R\"], zrd[\"Z\"]]");
    /* [B90] p. 138: z^4 + 4x z^3 + 8x^2 z^2 + 8x^3 z + 5x^4 is not constant */
    BR_THROWS("brGResidueCriterion[<|\"low\" -> brDFNew[x]|>, Z^4 + 4 x Z^3 + 8 x^2 Z^2 + 8 x^3 Z + 5 x^4, Z]", "NonElementary",
              "a residue is not constant (Bronstein 1990, Prop. 2.9)");
}

static void test_log_part(void) {
    BR_TRUE("brGTraceVec[zL, brGOne[zL]] === zL[\"n\"] && brGTraceVec[zL, tr0[zc]] === 0");
    BR_TRUE("With[{z = zL[\"z\"]}, brGRadical[zL, Expand[z^2 (z - x)^3]] === z - x]");
    /* relative elements: Sqrt[x] over Q(x) */
    br_run("zE = brGConstantRoot[zL, zrd[\"R\"], zrd[\"Z\"]]; zf0 = tr0[zc]; zr0 = brGHermite[zL, zf0][[2]]; zrd0 = brGResidueData[zL, zr0]; zhP = brGSpecialResidues[zL, zf0, zr0, zrd0]; True");
    BR_TRUE("rc[zE[\"K\"][\"F\"], zrd[\"R\"] /. zrd[\"Z\"] -> zE[\"gen0\"]] === 0 && zE[\"n\"] === 4");
    BR_TRUE("brGRelTrace[zE, 1] === 4 && Length[brGRelMult[zE, zE[\"gen\"]]] === 4");
    BR_TRUE("kc[zL[\"F\"], brGRelMinPoly[zE, zE[\"gen0\"], zrd[\"Z\"]] - zrd[\"R\"]] === 0");
    BR_TRUE("rc[zE[\"K\"][\"F\"], brGRelElement[zE, {0, 1, 0, 0}] - zE[\"gen\"]] === 0");
    BR_TRUE("rc[zL[\"F\"], brGRelTraceZ[zE, zL[\"z\"]] - 4 zL[\"z\"]] === 0");
    BR_TRUE("Length[zhP] === Length[brPlaces[zL]] && AllTrue[zhP, brDFConstantQ[brPlaces[zL][[1, \"K\"]], #] &]");
    BR_TRUE("With[{f = zf0}, brGLogResidue[zL, First[brPlaces[zL]], f] === First[zhP]]");
    BR_TRUE("With[{v = brGSpecialValues[zL, \"Inf\", {2, 5}]}, (Lookup[brPlaceSeries[zL, #, v, 0], 0, 0] & /@ brPlaces[zL]) === {2, 5}]");
    /* the logarithmic part: its derivative has the residues of f0 */
    br_run("zlp = brGLogPart[zL, zrd0, zhP]; zrest = afMinus[zL[\"F\"], zr0, zlp[\"T\"]]; True");
    BR_EQ("brGResidueData[zL, brGHermite[zL, zrest][[2]]][\"R\"]", "1");
    BR_TRUE("AllTrue[zlp[\"groups\"], rc[zL[\"F\"], Total[brGLogDerivative[#[[1]], #[[2]], #[[3]]]]] =!= $Failed &]");
    BR_TRUE("AllTrue[Fold[afPlus[zL[\"F\"], #1, #2] &, -zlp[\"T\"], brGLogDerivative @@@ zlp[\"groups\"]], rc[zL[\"F\"], #] === 0 &]");
    BR_TRUE("MatchQ[Flatten[brGLogTerms[zL, #[[1]], #[[3]]] & /@ zlp[\"groups\"], 1], {({\"Log\" | \"Sum\", ___}) ..}]");
    BR_TRUE("ListQ[brGOrbitLogs[zL, zrd0[\"h\"], zrd0[\"Dn\"], zrd0[\"R\"], zrd0[\"Z\"], 1]] || brGOrbitLogs[zL, zrd0[\"h\"], zrd0[\"Dn\"], zrd0[\"R\"], zrd0[\"Z\"], 1] === None");
    /* splitting field, ideal, generator of the divisor of one residue */
    br_run("mk[D[Log[Log[x] + Sqrt[Log[x]^2 + x]], x]]; zf0 = tr0[zc]; zr0 = brGHermite[zL, zf0][[2]]; zrd0 = brGResidueData[zL, zr0]; zhP = brGSpecialResidues[zL, zf0, zr0, zrd0]; True");
    BR_TRUE("Sort[zhP] === {-1, 1}");
    br_run("zE = brGConstantSplitting[zL, (zZ - 1) (zZ + 1), zZ]; zBE = brGRecordOver[zL, zE]; zH = brGSpecialValues[zL, \"Inf\", zhP]; True");
    BR_TRUE("zE[\"n\"] === 1 && Sort[zE[\"roots\"]] === {-1, 1}");
    BR_EQ("idealNormDegree[zL[\"F\"], zBE, brGResidueIdeal[zE, zBE, zH, zL[\"z\"], 1, 1]]", "1");
    BR_TRUE("With[{d = <|\"H\" -> zH, \"Dn\" -> zL[\"z\"], \"R\" -> zZ^2 - 1, \"Z\" -> zZ, \"deltas\" -> (brGResidueIdeal[zE, zBE, zH, zL[\"z\"], #, 1] & /@ zE[\"roots\"])|>},"
            " With[{r = brGDivisorGenerator[zL, zE, zBE, d, zE[\"roots\"]]}, r[[1]] === 1 && AnyTrue[r[[2]], # =!= 0 &]]]");
    BR_TRUE("With[{d = <|\"H\" -> zH, \"Dn\" -> zL[\"z\"], \"R\" -> zZ^2 - 1, \"Z\" -> zZ, \"deltas\" -> (brGResidueIdeal[zE, zBE, zH, zL[\"z\"], #, 1] & /@ zE[\"roots\"])|>},"
            " With[{r = brGSplitGenerators[zL, zE, zBE, d, 5 zE[\"roots\"]]}, Length[r] === 1 && r[[1, 1]] === 5 &&"
            " r[[1, 2]] === brGDivisorGenerator[zL, zE, zBE, d, zE[\"roots\"]][[2]]]]");
    BR_THROWS("brGConstantSplitting[zL, zZ^5 - zZ - 1, zZ]", "Unimplemented", "the field of all residues is too large");
    /* an exponential whose exponent is a logarithm's multiple by a constant, [B90] pp. 155-157 */
    br_run("mk[D[Log[E^x + Sqrt[E^(2 x) + x]], x]]; zf0 = tr0[zc]; zr0 = brGHermite[zL, zf0][[2]]; zrd0 = brGResidueData[zL, zr0]; True");
    BR_TRUE("Length[brGExpDifferential[zL, zr0, zrd0]] === zL[\"n\"]");
    BR_TRUE("Length[brGSpecialResidues[zL, zf0, zr0, zrd0]] === Length[brPlaces[zL]]");
}

static void test_general_integrate(void) {
    br_run("chk[f_] := Module[{F = brCatch[brGeneralIntegrate[f, x]]}, If[brFailQ[F], F, TrueQ[PossibleZeroQ[D[F, x] - f]] || F]]; True");
    const char* gs[] = { "Log[x]/x", "1/(x^2 + 2)", "E^x/(E^(2 x) + 3)", "Log[1 + Sqrt[Log[x]]]/x", "Sqrt[1 + Sqrt[1 + E^x]]",
        "D[Sqrt[x + Sqrt[1 + x]] Log[x], x]", "D[E^Sqrt[x + Sqrt[x]] Sqrt[x], x]", "D[Log[Log[x] + Sqrt[Log[x]^2 + x]], x]",
        "D[I Log[E^x + Sqrt[E^(2 x) - 1]], x]", "D[x^Sqrt[2] Sqrt[1 + x^Sqrt[2]], x]" };
    const char* ns[] = { "Log[x]/(x + 1)", "E^(x^2)", "Sqrt[x + Log[x]]/x", "E^Sqrt[x + Sqrt[x]]", "x^x", "1/(x Sqrt[1 + Log[x]^3])", "E^x/Sqrt[1 + E^(3 x)]" };
    char b[256];
    for (size_t i = 0; i < sizeof gs / sizeof *gs; i++) { snprintf(b, sizeof b, "chk[%s]", gs[i]); BR_TRUE(b); }
    for (size_t i = 0; i < sizeof ns / sizeof *ns; i++) { snprintf(b, sizeof b, "First[brFailTag[chk[%s]]]", ns[i]); BR_EQ(b, "\"NonElementary\""); }
    /* the pieces */
    br_run("mk[Log[x]/x]; True");
    BR_TRUE("MatchQ[brGRun[brGInt[zK, zT[\"f\"]]], {{{\"Alg\", _} ..}, 0, True, 0}]");
    BR_TRUE("MatchQ[brGRun[brGIntRational[zL, zc]], {{{\"Alg\", _} ..}, 0, True, 0}]");
    BR_EQ("brGRationalField[zL][\"vars\"] === zK[\"vars\"]", "True");
    br_run("mk[D[Sqrt[1 + Sqrt[Log[x]]], x]]; True");
    BR_TRUE("MatchQ[brGRun[brGIntAlgebraic[zL, zc]], {{{\"Alg\", _} ..}, 0, True, 0}]");
    /* T is the derivative of the logarithmic part, and the flag its rationality */
    br_run("lgT[f_, g_] := brGRun[Module[{T = brDFTower[f, x], r}, r = brGInt[T[\"K\"], T[\"f\"]]; {PossibleZeroQ[brDFSurface[T[\"K\"], r[[2]]] - g], r[[3]]}]]; True");
    BR_EQ("lgT[2/x + 1, 2/x]", "{True, True}");
    BR_EQ("lgT[D[Log[Log[x] + Sqrt[Log[x]^2 + x]] + Sqrt[Log[x]^2 + x], x], D[Log[Log[x] + Sqrt[Log[x]^2 + x]], x]]", "{True, True}");
    BR_EQ("lgT[1/(x^2 - 2), 1/(x^2 - 2)]", "{True, False}");
    /* T1: the logarithms with the rational parts of their coefficients */
    br_run("lg1[f_] := brGRun[Module[{T = brDFTower[f, x]}, Together[brDFSurface[T[\"K\"], brGInt[T[\"K\"], T[\"f\"]][[4]]]]]]; True");
    BR_EQ("lg1 /@ {2/x + 1, 1/(x^2 - 2), Sqrt[2]/x, (3 + Sqrt[2])/x}", "{2/x, 0, 0, 3/x}");
    BR_EQ("brGRationalPart[fieldQ[], 2/3]", "2/3");
    BR_EQ("Block[{tragerParams = {zq}}, {brGRationalPart[brFnField[{x, zq}, None], 5], brGRationalPart[brFnField[{x, zq}, None], zq + 1] - brGRationalPart[brFnField[{x, zq}, None], zq]}]", "{5, 1}");
    BR_EQ("brGDropConstants[x^2 + 3 + a, x]", "x^2");
    BR_EQ("brGDropConstants[7, x]", "0");
    BR_EQ("brGExpression[{{\"Alg\", x + 1}, {\"Log\", 2, x + 3}}, x]", "x + 2 Log[3 + x]");
    BR_TRUE("LeafCount[brGPresent[1/x, Log[x], x]] <= LeafCount[Log[x]]");
}

/* Method -> "Bronstein" reaches the engine where the single-radical routes stop. */
static void test_route(void) {
    BR_ANTIDERIV("E^x/(4 Sqrt[1 + E^x] Sqrt[1 + Sqrt[1 + E^x]])", "Bronstein");
    BR_ANTIDERIV("Log[1 + Sqrt[Log[x]]]/x", "Bronstein");
    BR_ANTIDERIV("D[Sqrt[Log[x] + Sqrt[a + Log[x]]], x]", "Bronstein");
    BR_TRUE("MatchQ[brGeneralRoute[E^Sqrt[x + Sqrt[x]], x], {\"not elementary\", _}]");
    BR_TRUE("Block[{Bronstein`$GeneralCurves = False}, brGeneralRoute[E^Sqrt[x + Sqrt[x]], x] === None]");
    /* the Automatic cascade: its own stage, after the substitution stages */
    BR_EQ("Integrate[x Log[1 + Sqrt[Tan[x]]], x]; Integrate`$LastCascadeStage", "\"BronsteinGeneral (certificate)\"");
    BR_TRUE("With[{F = Integrate[E^Sqrt[x]/Sqrt[1 + E^Sqrt[x]], x]}, FreeQ[F, Integrate] && LeafCount[F] < 100]");
    BR_FALSE("Block[{Integrate`$BronsteinGeneralStage = False, Bronstein`$GeneralCurves = False}, brGeneralQ[]]");
    BR_TRUE("brGeneralQ[] && Block[{Bronstein`$GeneralCurves = True}, brGeneralQ[]]");
    /* constants with a relation: no certificate (review of Part G, finding 1) */
    BR_EQ("brGeneralRoute[(GoldenRatio^2 - GoldenRatio - 1) E^(x^2) + 1, x]", "x");
    BR_EQ("brGeneralRoute[(2 GoldenRatio - 1 - Sqrt[5]) E^(x^2)/x + 1/x, x]", "Log[x]");
    BR_EQ("brGeneralRoute[(Cosh[1]^2 - Sinh[1]^2 - 1) Sqrt[x^3 + 1], x]", "None");
    BR_EQ("brGeneralRoute[(Cos[1]^2 + Sin[1]^2 - 1) E^(x^2) + 1, x]", "None");
    /* parameters with the names of the engine's own variables */
    BR_TRUE("Block[{Bronstein`$GeneralCurves = True}, Integrate`Bronstein[D[Global`x E^(Global`a Global`x) Sqrt[Global`x + Global`a], Global`x], Global`x]] ==="
            " Global`x E^(Global`a Global`x) Sqrt[Global`x + Global`a]");
    BR_TRUE("Block[{Bronstein`$GeneralCurves = True}, Integrate`Bronstein[D[Sqrt[Global`t + Sqrt[E^Global`x + Global`z]], Global`x], Global`x]] ==="
            " Sqrt[Global`t + Sqrt[E^Global`x + Global`z]]");
    /* a certificate that depends on the sign of a parameter is withdrawn, an answer kept */
    BR_EQ("brGeneralRoute[(zb + Sqrt[zb^2]) E^(x^2) + 1, x]", "None");
    BR_EQ("brGeneralRoute[(zb - zd + Sqrt[zb^2 - 2 zb zd + zd^2]) E^(x^2), x]", "None");
    BR_EQ("Block[{brParamBranch = False, tragerParams = {zb}}, brDFTower[#, x]; brParamBranch] & /@ {Sqrt[zb^2] x, Sqrt[zb x] Sqrt[zb] Sqrt[x], Sqrt[zb + x], Sqrt[x^2] x}",
          "{True, True, False, False}");
    BR_EQ("First[brGeneralRoute[E^Sqrt[x^3 + zb], x]]", "\"not elementary\"");
    BR_EQ("{brGeneralRoute[zb^x, x], brGeneralRoute[(Log[zb x] - Log[x] - Log[zb]) E^(x^2), x]}", "{zb^x/Log[zb], None}");
    BR_EQ("brGeneralRoute[x^zb, x]", "x^(1 + zb)/(1 + zb)");
    /* false certificates of v0.7645 found by the review of the proofs (corpus V-1..V-3) */
    BR_TRUE("Module[{f = D[(1 + x) x^Sqrt[2] E^((1 - (Sqrt[2] Log[x] + Log[1 + x]) x^Sqrt[2])/x^Sqrt[2]), x], F}, F = brGeneralRoute[f, x]; F =!= None && Head[F] =!= List && Abs[N[(D[F, x] - f) /. x -> 23/10, 40]] < 10^-25]");
    BR_TRUE("Module[{f = D[(1 + x) x^zb E^((1 - (zb Log[x] + Log[1 + x]) x^zb)/x^zb), x] - Sqrt[1 + x]/x^2, F}, F = brGeneralRoute[f, x]; F =!= None && Head[F] =!= List && Abs[N[(D[F, x] - f) /. {x -> 23/10, zb -> 4/3}, 40]] < 10^-25]");
    BR_EQ("brGeneralRoute[(Log[zb^2 x^2] - 2 Log[zb x] + 2 Pi I) E^(x^2), x]", "None");
    /* false certificates of v0.7650 (corpus V-4..V-7): a branch chosen through an earlier radical */
    BR_EQ("brGeneralRoute[(Sqrt[x (1 + Log[x])^2] + (1 + Log[x]) Sqrt[zb x] Sqrt[1/zb]) E^(x^2), x]", "None");
    BR_EQ("BronsteinIntegrate[#, x][[1]] & /@ {(zb E^x + Sqrt[zb^2 E^(2 x)]) E^(x^2), (zb Log[x] + Sqrt[zb^2 Log[x]^2]) E^(x^2), E^x Sqrt[zb + x^2]}",
          "{\"implementation incomplete\", \"implementation incomplete\", \"not elementary\"}");
    BR_EQ("{brParameterBranchFreeQ[#, x], Bronstein`ParameterBranchFreeQ[#, x]} & /@ {zb x + Sqrt[zb^2 x^2], Log[zb^2 x^2] - 2 Log[zb x], Sqrt[x] + Sqrt[zb x], Sqrt[zb + x] + Log[x]}",
          "{{False, False}, {False, False}, {True, True}, {True, True}}");
    /* parameter-free factors, positive at the sample point, leave the radicals for every value of the parameter */
    BR_EQ("brPositiveContent[#, x] & /@ {Sqrt[x^4 + zb x], Sqrt[zb^2 x^2], Sqrt[(1 - x) (x + zb)], Sqrt[1 + zb Log[x]]}",
          "{Sqrt[x] Sqrt[x^3 + zb], x Sqrt[zb^2], Sqrt[-1 + x] Sqrt[-x - zb], Sqrt[1 + zb Log[x]]}");
    BR_EQ("brParameterBranchFreeQ[#, x] & /@ {1/(Sqrt[x] Sqrt[x^3 + zb]) + 1/Sqrt[x^4 + zb x], Sqrt[zb x] Sqrt[1/zb] + Sqrt[x], Sqrt[x + zb] Sqrt[x - zb] + Sqrt[x^2 - zb^2]}",
          "{True, False, False}");
    BR_EQ("brParamInKernelQ[#, x] & /@ {Sqrt[x^3 + Sqrt[2]]/(x - zb)^2 + zb, Sqrt[x + zb], x^zb, (x + Log[zb x])^2, zb}", "{False, True, True, True, False}");
    BR_EQ("brParameterBranchFreeQ[1/((x - zb) Sqrt[x] Sqrt[x^3 + Sqrt[2]]), x]", "True");
    /* dependent logarithms: Log[u] - s is locally constant, and the answer keeps it (corpus T-10, T-11, D-1, X-d7) */
    BR_EQ("Block[{brDependentLogs = {}, tragerParams = {}}, brDFTower[Log[x] Log[x^2], x]; brDependentLogs]", "{{Log[x^2], 2 Log[x]}}");
    BR_TRUE("Module[{f = D[Sqrt[1 + Log[-x]] Log[x], x], F}, F = brDependentLogRetry[f, x, {{Log[-x], Log[x]}}];"
            " F =!= None && AllTrue[{23/10, -23/10 + I/3, -5 - 2 I, 1/3 + I}, Function[p, Abs[N[(D[F, x] - f) /. x -> p, 40]] < 10^-25]]]");
    BR_EQ("brDependentLogRetry[E^(x^2) (Log[x^2] - 2 Log[x]) , x, {{Log[x^2], 2 Log[x]}}]", "None");
    BR_TRUE("Module[{f = D[Log[x + Sqrt[x^2 - 1]] Log[x - Sqrt[x^2 - 1]], x], F}, F = Integrate`Bronstein[f, x];"
            " Head[F] =!= List && AllTrue[{23/10, -23/10 + I/3, -5 - 2 I, 1/3 + I}, Function[p, Abs[N[(D[F, x] - f) /. x -> p, 40]] < 10^-25]]]");
    /* one budget for all retries of a call; none left: no retry */
    BR_EQ("brDependentLogBudget[]", "10");
    BR_EQ("Block[{brDependentLogLeft = 0}, brDependentLogTimed[1/x, x, {{Log[x^2], 2 Log[x]}}]]", "None");
    BR_TRUE("Block[{brDependentLogLeft = 5}, brDependentLogTimed[Log[x^2]/x, x, {{Log[x^2], 2 Log[x]}}]; brDependentLogLeft < 5]");
    /* constants that are rational in disguise (corpus H-6 .. H-17) */
    BR_EQ("brHiddenRationals[#, x] & /@ {x (Pi/2 - ArcSin[3/5] - ArcSin[4/5]) + 1, E^(x (Log[6] - Log[2] - Log[3])), Sqrt[2] x + Pi, E^(x^2 (Cos[1]^2 + Sin[1]^2)), x/3 + 1/2}",
          "{1, 1, Pi + Sqrt[2] x, E^x^2, 1/2 + 1/3 x}");
    BR_EQ("brHiddenRational /@ {Log[8]/Log[2], Pi, Log[2] + 3/2, 2/7}", "{3, Pi, 3/2 + Log[2], 2/7}");
    BR_EQ("brHiddenRationalRoute[E^(x^2) (Pi/2 - ArcSin[3/5] - ArcSin[4/5]) + 1/x, x]", "Log[x]");
    BR_EQ("{brHiddenRationalRoute[E^(x^2) Sqrt[2], x], brHiddenRationalRoute[E^(x^2) + Pi/2 - ArcSin[3/5] - ArcSin[4/5], x]}", "{None, None}");
    /* the integrand's own logands (corpus E-co-5: 3888 leaves through the tower) */
    BR_EQ("ownLogand[D[Log[Sqrt[Log[x]] + (1 + Log[x])^(1/3)], x], None, x]", "Log[Sqrt[Log[x]] + (1 + Log[x])^(1/3)]");
    BR_TRUE("With[{F = 2 Log[Sqrt[Log[x]] + (a + Log[x])^(1/3)] - Log[x + Sqrt[E^x + 1]]/3}, ownLogand[D[F, x], None, x] === F]");
    BR_EQ("{ownLogand[1/(x + Sqrt[Log[x]]), None, x], ownLogand[Sqrt[Log[x]], None, x]}", "{None, None}");
    BR_TRUE("LeafCount[Integrate`Bronstein[D[Log[Sqrt[Log[x]] + (1 + Log[x])^(1/3)], x], x]] < 20");
    /* two conjugate logands are one ArcTanh (corpus L-T4) */
    BR_TRUE("With[{F = Integrate`Bronstein[D[Log[1 + x Log[x] + Sqrt[Log[x]^5 + (1 + x Log[x])^2]] - Log[1 + x Log[x] - Sqrt[Log[x]^5 + (1 + x Log[x])^2]], x], x]}, Count[F, ArcTanh[_], {0, Infinity}] === 1 && FreeQ[F, Log[_Plus]]]");
    /* no kernel: Trager's algorithm */
    BR_EQ("brAlgebraicBase[E^x Sqrt[1 + Sqrt[x]], x]", "None");
    BR_EQ("Block[{Bronstein`$GeneralCurves = False}, brAlgebraicBase[Sqrt[1 + Sqrt[x]], x]]", "None");
    BR_EQ("First[brAlgebraicBase[(1 + Sqrt[x])^(1/3) x^(1/4), x]]", "\"not elementary\"");
    BR_TRUE("Module[{f = (1 + Sqrt[x])^(1/3) x^(1/3), F}, F = brAlgebraicBase[f, x]; Abs[N[(D[F, x] - f) /. x -> 23/10, 30]] < 10^-20]");
    /* independence of radicals by exponent vectors */
    BR_EQ("brKummerVector[x^3 (x + 1)/(x - 1), {x, x + 1, x - 1}, 2]", "{1, 1, 1}");
    BR_EQ("brKummerIndependentQ[#, {x}] & /@ {{{x, 2}, {x + 1, 2}}, {{x, 2}, {x + 1, 2}, {x (x + 1), 2}}, {{x, 2}, {4 x, 2}}, {{x, 2}, {x, 3}}, {{x^2, 6}}, {}}",
          "{True, False, False, True, False, True}");
    BR_EQ("Block[{tragerParams = {zb}, brParamBranch = False}, brParamKummerFreeQ[#, x]] & /@ {Sqrt[zb + x] + Sqrt[x] + Sqrt[1 + x^2] + E^x, Sqrt[x] + Sqrt[zb x], Sqrt[x] + Sqrt[zb x] Sqrt[1/zb], Sqrt[zb^2] Sqrt[x], Log[zb] Sqrt[x], Log[1 + Sqrt[zb + x]]}",
          "{True, True, False, False, False, False}");
    BR_EQ("Block[{tragerParamProved = {E^(x^2) Sqrt[zb^2 x^2]}}, brParameterBranchFreeQ[E^(x^2) Sqrt[zb^2 x^2], x]]", "True");
    /* x^a inside an exponent comes before the exponential */
    BR_TRUE("Last[brDFAtoms[E^(x^zb), x]] === {\"Exp\", x^zb}");
    BR_EQ("brGeneralRoute[zb E^x^zb x^(-1 + zb), x]", "E^x^zb");
    /* general powers (corpus P-1, P-7, P-8) */
    BR_EQ("brGeneralRoute[D[x^x (1 + x)^x, x], x]", "x^x (1 + x)^x");
    BR_EQ("brGeneralRoute[D[x^x Log[x]^x, x], x]", "x^x Log[x]^x");
    BR_EQ("brGeneralRoute[D[E^(x Log[x] + x) (1 + x)^x, x], x]", "E^x x^x (1 + x)^x");
    BR_EQ("First[brGeneralRoute[E^(x + x Log[x]), x]]", "\"not elementary\"");
    /* transcendental constants (note, G1): exactly one provable one acts as a parameter */
    BR_EQ("With[{h = brHideConstants[E^(x + 1/2) + E, x]}, {h[[1]] /. h[[2, 1, 1]] -> zq, h[[2, 1, 2]], h[[3]]}]", "{E^x Sqrt[zq] + zq, E, True}");
    BR_EQ("Last[brHideConstants[#, x]] & /@ {Pi x, 2^x, x^Pi, E^(x + Sqrt[2]), 6^x, Cosh[1] x, Pi + E, 2^x + Pi, 2^Sqrt[2] x}",
          "{True, True, True, True, False, False, False, False, False}");
    BR_EQ("With[{h = brHideConstants[Log[12 x], x]}, h[[1]] /. h[[2]]]", "2 Log[2] + Log[3] + Log[x]");
    BR_EQ("brGeneralRoute[2^x, x]", "2^x/Log[2]");
    BR_EQ("brGeneralRoute[D[x^Pi Sqrt[1 + x^Pi], x], x]", "x^Pi Sqrt[1 + x^Pi]");
    BR_EQ("brGeneralRoute[D[Sqrt[Log[x] + Sqrt[Pi + Log[x]]], x], x]", "Sqrt[Log[x] + Sqrt[Pi + Log[x]]]");
    BR_EQ("brGeneralRoute[D[E^(x + 1/2) Sqrt[1 + E^x], x], x]", "E^(1/2 + x) Sqrt[1 + E^x]");
    BR_EQ("First[brGeneralRoute[#, x]] & /@ {Pi E^Sqrt[x + Sqrt[x]], 2^x E^(x^2), Sqrt[Log[x] + Sqrt[Pi + Log[x]]]}",
          "{\"not elementary\", \"not elementary\", \"not elementary\"}");
    BR_EQ("brGeneralRoute[(Log[6] - Log[2] - Log[3]) E^(x^2) + 1, x]", "x");
    BR_EQ("brGeneralRoute[#, x] & /@ {(E - Pi) E^(x^2), (Cosh[1]^2 - Sinh[1]^2 - 1) Sqrt[x^3 + 1], (Log[zb^2] - 2 Log[zb]) E^(x^2)}", "{None, None, None}");
    BR_EQ("brFailTag[brGeneralTry[(E - Pi) E^(x^2), x, {}, True]]", "{\"Unimplemented\", \"a constant outside the algebraic numbers, or a Root object, in the integrand\"}");
    BR_EQ("Block[{tragerParams = {zq, zb}, tragerSampleValues = {zq -> Pi}}, surfaceParamSample[]]", "{zq -> Pi, zb -> 35/11}");
    /* small multiplicities: one logarithm for every place against a pivot on genus 0 */
    BR_EQ("brGSplitVectors[{80, -81, 1}, {1, 1, 1}, 0]", "{{80, {1, -1, 0}}, {1, {0, -1, 1}}}");
    BR_EQ("brGSplitVectors[{80, -81, 1}, {1, 1, 1}, 1]", "{{1, {80, -81, 1}}}");
    BR_EQ("brGSplitVectors[{3, -3, 7, -7}, {1, 1, 2, 2}, 1]", "{{3, {1, -1, 0, 0}}, {7, {0, 0, 1, -1}}}");
    BR_TRUE("Module[{c = {4, -3, 1}, d = {1, 2, 2}, v}, v = brGSplitVectors[c, d, 0]; Total[#[[1]] #[[2]] & /@ v] === c && AllTrue[v, #[[2]] . d === 0 &]]");
    BR_EQ("brGSplitVectors[{1, -1}, {1, 1}, 2]", "{{1, {1, -1}}}");
    BR_EQ("brGSplitVectors[{3, -1}, {1, 3}, 0]", "{{1, {3, -1}}}");
    BR_TRUE("With[{f = ((1 + E^x^2) (1 + E^x^2 + E^(2 x^2))^(3/2) x)/E^x^2}, With[{F = brGeneralIntegrate[f, x]}, LeafCount[F] < 400 && PossibleZeroQ[D[F, x] - f]]]");
    /* a radical of a linear base below the monomials is made the variable */
    BR_TRUE("brRadicalBase[Sqrt[x] Log[x], x] === {4 brRadicalVar^2 Log[brRadicalVar], brRadicalVar, 2, x}");
    BR_TRUE("brRadicalBase[(1 + x)^(1/3) E^Sqrt[1 + x], x] === {6 brRadicalVar^7 E^brRadicalVar^3, brRadicalVar, 6, 1 + x}");
    BR_EQ("brRadicalBase[#, x] & /@ {Sqrt[x] + x, Sqrt[x] Sqrt[1 + x] Log[x], Sqrt[Log[x]], Sqrt[1 + x^2] Log[x], Sqrt[zq x] Log[x], Log[x]}",
          "{None, None, None, None, None, None}");
    BR_EQ("brRationalInQ[#, x] & /@ {x^2/(1 + x), 3, zq x, Sqrt[x], Log[x], x^x}", "{True, True, True, False, False, False}");
    /* Log[x] = 2 Log[u] on the principal branch, on both sides of the cut */
    BR_TRUE("With[{h = Sqrt[x] Log[x] Sqrt[Log[x] + Sqrt[x]]}, AllTrue[{-2., 1.3 + I, -1. - 3 I}, Abs[(brRadicalBase[h, x][[1]] /. brRadicalVar -> Sqrt[#]) - 2 Sqrt[#] (h /. x -> #)] < 10^-12 &]]");
    BR_EQ("brRadicalBaseRoute[Sqrt[Log[x] + Sqrt[Log[x]]], x]", "None");
    BR_TRUE("With[{h = D[Log[(1 + x)^(1/3) + Sqrt[Log[1 + x]]], x]}, PossibleZeroQ[D[brRadicalBaseRoute[h, x], x] - h]]");
    BR_EQ("First[brRadicalBaseRoute[Sqrt[Sqrt[x] + Sqrt[Log[x]]], x]]", "\"not elementary\"");
    /* user report, 2026-12-31: over 100 s in Q(x)(Sqrt[x]) */
    BR_ANTIDERIV("(2 Sqrt[x] Sqrt[1 - Sqrt[Log[x]]] + x Sqrt[Log[x]] - Sqrt[1 - Sqrt[Log[x]]] Sqrt[Log[x]] - Sqrt[x] Log[x] - 2 x Log[x]"
                 " - Sqrt[x] Sqrt[1 - Sqrt[Log[x]]] Log[x] + 2 Sqrt[x] Log[x]^(3/2) + 2 x Log[x]^(3/2) - 2 Sqrt[x] Log[x]^2)"
                 "/(4 x Sqrt[1 - Sqrt[Log[x]]] (-Sqrt[x] + Sqrt[Log[x]]) Log[x])", "Bronstein");
    /* the engine alone agrees with the single-radical routes */
    BR_TRUE("Block[{Bronstein`$GeneralCurves = True}, MatchQ[Bronstein`BronsteinIntegrate[Sqrt[x + Log[x]]/x, x], {\"not elementary\", _}]]");
    BR_TRUE("Block[{Bronstein`$GeneralCurves = True}, With[{f = D[Log[x] Sqrt[x + Log[x]], x]}, PossibleZeroQ[D[Bronstein`BronsteinIntegrate[f, x], x] - f]]]");
}

int main(void) {
    br_init();
    setup();
    TEST(test_hermite_residues);
    TEST(test_log_part);
    TEST(test_general_integrate);
    TEST(test_route);
    BR_DONE("bronstein_general_integrate");
    return 0;
}
