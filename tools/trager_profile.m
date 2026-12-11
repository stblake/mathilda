(* ::Package:: *)

(* ========================================================================== *)
(* tools/trager_profile.m -- where does Integrate[f, x, Method -> "Trager"]    *)
(* spend its time?  A per-function timer over the Trager package's stages.     *)
(*                                                                            *)
(*   TRAGER_PROFILE_F='1/(x + 1) (x^3 - 2 x)^(1/4)' \                         *)
(*     ./Mathilda -file tools/trager_profile.m                                *)
(*                                                                            *)
(* Optional environment:                                                      *)
(*   TRAGER_PROFILE_TIME    TimeConstrained limit in seconds (default 300)     *)
(*   TRAGER_PROFILE_GENERAL "1" enables the general-curve engine (as a pinned  *)
(*                          Method -> "Trager" does)                          *)
(*   TRAGER_PROFILE_CURVE   F(x, y): profile TragerIntegrateCurve[f, {F, y}, x] *)
(*                          (the general engine; f may then contain y)        *)
(*   TRAGER_PROFILE_EXTRA   more function names to time, comma separated     *)
(*   TRAGER_PROFILE_PINNED  "1" profiles Integrate`Trager[f, x], the pinned    *)
(*                          entry of Method -> "Trager" (the audit's call)    *)
(*   TRAGER_PROFILE_OPTIONS {"Name" -> value, ...}: tragerOption settings     *)
(*   TRAGER_PROFILE_NATIVE  "0" runs with the FLINT` kernels switched off      *)
(*                          (tragerOption["NativeKernels"] = False): A/B      *)
(*                                                                            *)
(* Each listed function gets a DownValue wrapper that adds the wall time of   *)
(* its outermost active call (recursion counted once) to a total.  Totals are *)
(* INCLUSIVE: a stage's time contains the stages it calls, so the table reads *)
(* top-down.  The wrappers cost a few microseconds a call, which matters only *)
(* for the very frequent leaf functions (kc, gfMod).                          *)
(* ========================================================================== *)

trProfFunctions = {
  "integrateComponent", "hermiteReduce", "componentResidues", "residueField",
  "residueFieldTower", "factorOverField", "tragerLogPart", "tragerBasisLogPart",
  "tragerOrbitLogTerms", "tragerLogTerms", "torsionOrderSpec", "orderModPSpec",
  "torsionScreen", "traceCertificate", "traceDivisorTest", "specFrameClass", "paramLinearSplit", "factorIdeal", "generatorTerms", "principalGenerator", "logSumResidual",
  "jacAdd", "jacReduce", "jacMultiple", "reducedRows", "elementInverse",
  "idealTimes", "idealTimesGenerators", "nativeIdeal", "idealReduce",
  "divisorIdeal", "specIdealX", "hnf", "hnfModDet", "kGCD", "kExtGCD",
  "kDivRem", "afTimesPoly", "kc", "gfMod", "rc", "presentable", "spotCheck",
  (* the general-curve engine (GeneralPipeline.m, CurveGeneral.m, TorsionGeneral.m) *)
  "integrateGeneralCurve", "generalCurve", "generalCurveData", "elementFromExpr",
  "generalLogPart", "generalResidueNorm", "residueFromNorm", "residueSupport",
  "curveDiscriminant", "residueDivisorIdeal", "idealSum", "idealPower", "idealNormDegree",
  "qBasis", "tragerLogExpressions", "generalGoodPrimes", "generalTorsionOrder",
  "afMultMatrix", "afNorm", "afTimes", "afInverse", "generalOrbitLogPart", "generalBasisLogPart",
  "generalTraceToQ", "generalOrbitExpressions", "kauersFieldOfRoot", "rationalElementInverse",
  "afD", "afMinus", "afZeroQ", "tidyRootSum", "generalTraceCertificate", "generalTraceCertificateAt",
  "residueFactorIdeal", "residueFactorSupport", "generalModPData", "generalFrameModP", "generalClassNumber",
  "generalOrderModP", "generalClassModP", "residueRhoModP", "jacMultiple", "jacClass",
  "curveFromRadicals", "curveFromAtoms", "constantSplit", "normalizeAtInfinity", "polyAdjugate", "polyReduceY", "afFromPowerList", "kLCM", "kExactQuo", "fnInvertT", "fieldSubI", "generalBaseStage", "generalNFRecordBack", "generalRecordIn", "kMonic", "monicYCoefficients", "ordinaryAtInfinityQ", "rcNF", "hnf", "kDeg", "rcDeg", "rcZeroQ", "generalShiftPoint", "hermiteReduce", "tragerTogether", "constNF", "afDivide", "principalGenerator", "idealPower", "idealTimes"};

(* TRAGER_PROFILE_EXTRA: more function names, comma separated *)
If[StringQ[Environment["TRAGER_PROFILE_EXTRA"]],
  trProfFunctions = Join[trProfFunctions, StringTrim /@ StringSplit[Environment["TRAGER_PROFILE_EXTRA"], ","]]];

(* load the package (lazily loaded by the first Trager call) *)
Quiet[Integrate[Sqrt[x^3 + 1]/(x - 2), x, Method -> "Trager"]];

trProfTotal[_] = 0.;
trProfOpen = <||>;   (* outermost calls still running: name -> start time *)
trProfCount[_] = 0;
Do[
  With[{s = ToExpression["Trager`Private`" <> nm], nm = nm},
    If[DownValues[s] =!= {},
      PrependTo[DownValues[s],
        HoldPattern[s[args___]] /; !TrueQ[trProfInside[nm]] :>
          Block[{trProfInside}, trProfInside[nm] = True;
            Module[{t0, r},
              trProfOpen[nm] = AbsoluteTime[];
              {t0, r} = AbsoluteTiming[s[args]];
              trProfOpen = KeyDrop[trProfOpen, nm];
              trProfTotal[nm] = trProfTotal[nm] + t0;
              trProfCount[nm] = trProfCount[nm] + 1;
              r]]]]],
  {nm, trProfFunctions}];

trProfF = Environment["TRAGER_PROFILE_F"];
If[!StringQ[trProfF],
  Print["usage: TRAGER_PROFILE_F='<integrand in x>' Mathilda -file tools/trager_profile.m"],
  Module[{f = ToExpression[trProfF], lim, tt, rr, rows},
    lim = If[StringQ[Environment["TRAGER_PROFILE_TIME"]], ToExpression[Environment["TRAGER_PROFILE_TIME"]], 300];
    If[Environment["TRAGER_PROFILE_NATIVE"] === "0", Trager`Private`tragerOption["NativeKernels"] = False];
    (* TRAGER_PROFILE_OPTIONS: a list of rules name -> value for tragerOption *)
    If[StringQ[Environment["TRAGER_PROFILE_OPTIONS"]],
      Scan[(Trager`Private`tragerOption[#[[1]]] = #[[2]]) &, ToExpression[Environment["TRAGER_PROFILE_OPTIONS"]]]];
    If[Environment["TRAGER_PROFILE_GENERAL"] === "1", Trager`$GeneralCurves = True];
    {tt, rr} = AbsoluteTiming[TimeConstrained[
      If[StringQ[Environment["TRAGER_PROFILE_CURVE"]],
        Trager`TragerIntegrateCurve[f, {ToExpression[Environment["TRAGER_PROFILE_CURVE"]], y}, x],
        If[Environment["TRAGER_PROFILE_PINNED"] === "1", Integrate`Trager[f, x], Trager`TragerIntegrate[f, x]]], lim, $Aborted]];
    Print["integrand: ", InputForm[f],
      If[StringQ[Environment["TRAGER_PROFILE_CURVE"]], "  on  " <> Environment["TRAGER_PROFILE_CURVE"] <> " = 0", ""]];
    Print["result:    ", If[rr === $Aborted, "TIMEOUT after " <> ToString[lim] <> " s",
      If[ListQ[rr], rr, "antiderivative (LeafCount " <> ToString[LeafCount[rr]] <> ")"]]];
    Print["total:     ", tt, " s   (native kernels: ", Trager`Private`tragerOption["NativeKernels"], ")"];
    rows = Reverse[SortBy[Select[{#, trProfTotal[#], trProfCount[#]} & /@ trProfFunctions, #[[3]] > 0 &], #[[2]] &]];
    Print["function                     seconds     calls"];
    Do[Print[StringPadRight[r[[1]], 28], StringPadLeft[ToString[NumberForm[r[[2]], {8, 3}]], 10],
             StringPadLeft[ToString[r[[3]]], 10]], {r, rows}];
    (* on a timeout: the stages that never returned, longest first *)
    If[Length[trProfOpen] > 0,
      Print["still running at the end (seconds since entry):"];
      Do[Print["  ", StringPadRight[k, 26], StringPadLeft[ToString[NumberForm[AbsoluteTime[] - trProfOpen[k], {8, 1}]], 10]],
        {k, SortBy[Keys[trProfOpen], trProfOpen]}]]]];
