(* ::Package:: *)

(* ========================================================================== *)
(* tools/intbasis_bench.m -- a reproducible benchmark of the integral-basis   *)
(* engine (src/alg_curves, van Hoeij over Q, Q(theta) and GF(p)) and of the   *)
(* general-curve record built from it (src/internal/trager/CurveGeneral.m,    *)
(* generalCurve), the cost centre of Trager's algorithm on general curves.    *)
(*                                                                            *)
(*   ./Mathilda -file tools/intbasis_bench.m                                  *)
(*                                                                            *)
(* Optional environment:                                                      *)
(*   INTBASIS_BENCH_ONLY   a comma-separated list of group names to run       *)
(*                         (basisQ, basisNF, basisGF, recordQ, recordNF,       *)
(*                          recordGF, deep, hard, integrate); all but "deep"  *)
(*                         and "hard" when unset ("deep" is the z^48 point   *)
(*                         at infinity, "hard" the corpus TIMEOUTs).         *)
(*   INTBASIS_BENCH_HARD   k: run only the k-th "hard" case (with             *)
(*                         INTBASIS_BENCH_ONLY=none for nothing else).        *)
(*   INTBASIS_BENCH_TIME   TimeConstrained limit per case (default 600 s).    *)
(*                                                                            *)
(* Each line prints the group, the case, the wall time and a fingerprint of   *)
(* the result (a hash of the record or of the basis), so that a run before    *)
(* and after a change compares both the speed and the answer.  No external    *)
(* system is involved.                                                        *)
(* ========================================================================== *)

(* load the Trager package (lazily loaded by its first call) *)
Quiet[Integrate[Sqrt[x^3 + 1]/(x - 2), x, Method -> "Trager"]];
$ContextPath = Append[$ContextPath, "Trager`Private`"];

ibLim = If[StringQ[Environment["INTBASIS_BENCH_TIME"]], ToExpression[Environment["INTBASIS_BENCH_TIME"]], 600];
ibOnly = If[StringQ[Environment["INTBASIS_BENCH_ONLY"]],
  StringSplit[Environment["INTBASIS_BENCH_ONLY"], ","],
  {"basisQ", "basisNF", "basisGF", "recordQ", "recordNF", "recordGF", "integrate"}];
ibRun[grp_String] := MemberQ[ibOnly, grp];

(* a fingerprint of a record: its invariant keys (the basis itself is unique
   only up to a unimodular transform, but the engine is deterministic) *)
ibPrint[grp_, name_, t_, r_] := Print[StringPadRight[grp, 10], StringPadRight[name, 26],
  StringPadLeft[ToString[NumberForm[t, {8, 3}]], 11], " s   ",
  Which[r === $Aborted, "TIMEOUT",
        AssociationQ[r], "genus " <> ToString[r["genus"]] <> " delta " <> ToString[r["delta"]] <>
          " hash " <> ToString[Hash[{r["W"], r["Winv"], r["tensor"], r["E"], r["Md"]}]],
        ListQ[r], "n " <> ToString[Length[r]] <> " hash " <> ToString[Hash[r]],
        tragerFailQ[r], "FAIL " <> ToString[r[[2]]],
        True, ToString[InputForm[r]]]];
SetAttributes[ibTime, HoldRest];
ibTime[grp_, name_, e_] := Module[{t, r},
  {t, r} = AbsoluteTiming[TimeConstrained[catchTrager[e], ibLim, $Aborted]];
  ibPrint[grp, name, t, r]; r];

(* ---- the curves ----------------------------------------------------------- *)

(* the unit-test curves (tests/test_trager_general_curve.c, tCurves), shifted *)
ibCurves = {y^2 - x^3 - 1, y^2 - x^2 - 1, y^3 - y - x, y^3 + x y + x^3 + 1,
  y^3 - x^2 (x + 1), y^4 - x^3 - x, y^3 - 3 y - 2 x^2, y^2 - x^5 + x,
  y^4 + x^4 - 1, y^3 + x^3 y + x,
  (* corpus curves (tests/data/trager_general_corpus.m, curve-g2 / g3) *)
  y^3 - x^4 - 1, y^4 - x^4 - x, y^3 + x^4 + x y + 1};
ibShift[f_] := shiftedCurve[f, y, x, generalShiftPoint[f, y, x, 1], z];
ibShifted = ibShift /@ ibCurves;

(* the hot spot of 2026-12-09: a degree-6 curve over Q(Sqrt[3]), shifted to
   x = 1 + 1/z, y -> y/z^2 (generalBaseStage) *)
ibF0[s3_] := 19683 + 1458 s3 - 2190 x^3 - 108 s3 x^3 + 81 x^6 + 2 s3 x^6 - x^9 + 1458 y -
  54 x^3 y - 2187 y^2 + 162 s3 y^2 + 162 x^3 y^2 - 6 s3 x^3 y^2 - 3 x^6 y^2 + 18 y^3 + 81 y^4 -
  3 x^3 y^4 - y^6;
ibG[s3_] := Expand[Together[z^18 (ibF0[s3] /. {x -> 1 + 1/z, y -> y/z^2})]];
(* a curve over Q with the same shape: Sqrt[3] -> 5, z-content removed *)
ibGQ = Module[{g = ibG[5]}, Expand[g/z^Min[Exponent[#, z] & /@ (List @@ g)]]];
(* the pipeline's own model (generalBaseStage: z^(n k) with n = 6, k = 2) is
   z^12 (...): monic in y; the z^18 form of the 2026-12-09 profile is z^6
   times it (content z^6, not monic) and is kept for comparison *)
ibGm[s3_] := Expand[Together[z^12 (ibF0[s3] /. {x -> 1 + 1/z, y -> y/z^2})]];
ibK2 = fieldNF[t, t^2 - 3, Sqrt[3]];
ibG2 = kc[ibK2, ibG[t]];
ibG2m = kc[ibK2, ibGm[t]];
(* the same curve over the degree-6 field Q(3^(1/3), Sqrt[3]) = Q(3^(1/6)):
   once in the radical generator (Sqrt[3] = t^3), once in the primitive
   element 3^(1/3) + Sqrt[3] (whose minimal polynomial is not binomial) *)
ibK6 = fieldNF[t, t^6 - 3, 3^(1/6)];
ibG6 = kc[ibK6, ibG[t^3]];
ibG6m = kc[ibK6, ibGm[t^3]];
ibMu6p = Expand[MinimalPolynomial[3^(1/3) + Sqrt[3], t]];
ibK6p = fieldNF[t, ibMu6p, 3^(1/3) + Sqrt[3]];
ibS3p = algebraicToPoly[ToNumberField[Sqrt[3], 3^(1/3) + Sqrt[3]], 3^(1/3) + Sqrt[3], t];
ibG6p = kc[ibK6p, ibG[ibS3p]];
ibG6pm = kc[ibK6p, ibGm[ibS3p]];

(* ---- integral bases -------------------------------------------------------- *)

If[ibRun["basisQ"],
  Do[ibTime["basisQ", "tCurve " <> ToString[i],
      AlgebraicCurve[ibShifted[[i]], {z, y}]["IntegralBasisData"]], {i, Length[ibCurves]}];
  ibTime["basisQ", "F0 at Sqrt3 -> 5 (Q)", AlgebraicCurve[ibGQ, {z, y}]["IntegralBasisData"]]];

If[ibRun["basisNF"],
  ibTime["basisNF", "F0 / Q(Sqrt3)", AlgebraicCurves`IntegralBasisData[ibG2, {z, y}, {t, t^2 - 3}]];
  ibTime["basisNF", "F0m / Q(Sqrt3)", AlgebraicCurves`IntegralBasisData[ibG2m, {z, y}, {t, t^2 - 3}]];
  ibTime["basisNF", "F0m / Q(3^(1/6))", AlgebraicCurves`IntegralBasisData[ibG6m, {z, y}, {t, t^6 - 3}]];
  ibTime["basisNF", "F0m / Q(3^(1/3)+Sqrt3)", AlgebraicCurves`IntegralBasisData[ibG6pm, {z, y}, {t, ibMu6p}]];
  ibTime["basisNF", "F0 / Q(3^(1/6))", AlgebraicCurves`IntegralBasisData[ibG6, {z, y}, {t, t^6 - 3}]];
  ibTime["basisNF", "F0 / Q(3^(1/3)+Sqrt3)", AlgebraicCurves`IntegralBasisData[ibG6p, {z, y}, {t, ibMu6p}]];
  (* Q(theta) against Q on a curve over Q: same discriminant degree *)
  Do[ibTime["basisNF", "tCurve " <> ToString[i] <> " / Q(i)",
      AlgebraicCurves`IntegralBasisData[ibShifted[[i]], {z, y}, {t, t^2 + 1}]], {i, {1, 4, 6, 10, 13}}]];

If[ibRun["basisGF"],
  Do[ibTime["basisGF", "tCurve " <> ToString[i] <> " mod 31",
      AlgebraicCurve[ibShifted[[i]], {z, y}]["IntegralBasisData", Modulus -> 31]], {i, Length[ibCurves]}];
  ibTime["basisGF", "F0 at Sqrt3 -> 5 mod 101", AlgebraicCurve[ibGQ, {z, y}]["IntegralBasisData", Modulus -> 101]]];

(* ---- the general record ------------------------------------------------------ *)

If[ibRun["recordQ"],
  Do[ibTime["recordQ", "tCurve " <> ToString[i], generalCurve[ibShifted[[i]], y, z]], {i, Length[ibCurves]}];
  ibTime["recordQ", "F0 at Sqrt3 -> 5 (Q)", generalCurve[ibGQ, y, z, 2, fieldQ[]]]];

If[ibRun["recordNF"],
  ibTime["recordNF", "F0 / Q(Sqrt3)", generalCurve[ibG2, y, z, 2, ibK2]];
  ibTime["recordNF", "F0m / Q(Sqrt3)", generalCurve[ibG2m, y, z, 2, ibK2]];
  Do[ibTime["recordNF", "tCurve " <> ToString[i] <> " / Q(i)",
      generalCurve[ibShifted[[i]], y, z, 0, fieldNF[t, t^2 + 1, I]]], {i, {1, 4, 6, 10}}]];

If[ibRun["recordGF"],
  Do[ibTime["recordGF", "tCurve " <> ToString[i] <> " mod 31",
      generalCurve[gfMod[ibShifted[[i]], 31], y, z, 0, fieldGF[31]]], {i, Length[ibCurves]}];
  ibTime["recordGF", "F0 at Sqrt3 -> 5 mod 101", generalCurve[gfMod[ibGQ, 101], y, z, 2, fieldGF[101]]]];

(* ---- the deep point at infinity ------------------------------------------ *)

If[ibRun["deep"],
  ibTime["deep", "Sqrt[x] Sqrt[1+Sqrt[1+x^3]]/x",
    Block[{Trager`$GeneralCurves = True},
      Integrate[Sqrt[x] Sqrt[1 + Sqrt[1 + x^3]]/x, x, Method -> "Trager"]]]];

(* ---- end to end: the general-corpus TIMEOUTs of 2026-12-08 ------------------ *)
(* The 15 cases of tests/data/trager_general_report.md that Trager did not     *)
(* finish in 60 s, as the stress tool runs them (Integrate`Trager, or          *)
(* TragerIntegrateCurve on a curve).  INTBASIS_BENCH_HARD=k runs case k alone  *)
(* (one process per case: no memo carries over); the "hard" group runs all.    *)

ibHard = {
  {"classic-07", Sqrt[x]*Sqrt[1 + Sqrt[1 + x^3]]/x},
  {"nested-random-02", (3*x)/((-2*x^2 - 2*x - 3)*Sqrt[2*x^2 - 2*x + 3 + (3*x - 3)*Sqrt[x^3 - 3*x^2 - 3*x + 2]])},
  {"nested-cube-03", 2/(2*x + 3)*(3 + Sqrt[x^3 - 3*x^2 - x - 2])^(1/3)},
  {"nested-cube-04", 1/(x^2 - 2*x + 2)*(1 + Sqrt[2*x^3 - x^2 + 3*x])^(1/3)},
  {"nested-cube-05", (-2*x + 2)/(-x^2 + 2*x + 1)*Sqrt[x - 1 + (3*x^3 + 3*x^2 + 2*x - 1)^(1/3)]},
  {"compositum-random-01", (-3)/((2)*(Sqrt[-3*x^2 - 3*x - 3] + (2*x^2 + x + 2)^(1/3)))},
  {"curve10-rand2", (3*x - 1)/((2*x^2 - x + 3)*y), y^3 + x^2*y - x^4 - 1},
  {"curve12-rand2", (x - 3)/((-x^2 + 2*x + 2)*y), y^3 - x^4 - x},
  {"chebychev_2-i", (x^2-2*x-1)*(2*Sqrt[x-1]/Sqrt[x^2+1]-1)^(2/3)/((x^2+1)^2*(Sqrt[x-1]/Sqrt[x^2+1])^(2/3))},
  {"chebychev_2-ii", (x^3-x^2-x-1)*((Sqrt[x-1]/(Sqrt[x+1]*Sqrt[x^2+1]))-1)^(2/3)/(Sqrt[x-1]*(x+1)^(3/2)*(x^2+1)^(3/2)*(Sqrt[x-1]/(Sqrt[x+1]*Sqrt[x^2+1]))^(2/3))},
  {"inverse_function_2-iii", ((Sqrt[x^3+81*x^2]+9*x)^(2/3)-x)^(1/3)/(Sqrt[x^3+81*x^2]+9*x)^(1/9)},
  {"nested_17-ii-inst", (2*(5*x^2+7)^(3/2)+3*x^3)^(1/3)/(x^2*(5*x^2+7))},
  {"nested_17-iv-inst", (2*5*x^2+7)*(2*x^3*(5*x^2+7)^(3/2)+3)^(1/3)/(x*(5*x^2+7))},
  {"nested_19-vi", (1/x^3+Sqrt[1/x^6-4])^(1/3)},
  {"nested_19-viii", (1+1/x^3+Sqrt[2*x^3+1]/x^3)^(1/3)}};

ibHardRun[c_] := ibTime["hard", c[[1]],
  Block[{Trager`$GeneralCurves = True},
    With[{r = Quiet[If[Length[c] === 3,
        Trager`TragerIntegrateCurve[c[[2]], {c[[3]], y}, x], Integrate`Trager[c[[2]], x]]]},
      Which[ListQ[r] && Length[r] == 2 && StringQ[r[[1]]], "NONELEM: " <> StringTake[r[[1]], UpTo[60]],
            !FreeQ[r, Integrate`Trager | Trager`TragerIntegrateCurve], "unevaluated",
            True, "elem, LeafCount " <> ToString[LeafCount[r]]]]]];

If[StringQ[Environment["INTBASIS_BENCH_HARD"]],
  ibHardRun[ibHard[[ToExpression[Environment["INTBASIS_BENCH_HARD"]]]]]];
If[ibRun["hard"], Do[ibHardRun[c], {c, ibHard}]];

(* ---- end to end: a corpus sample ----------------------------------------- *)

If[ibRun["integrate"],
  Do[ibTime["integrate", c[[1]],
      Block[{Trager`$GeneralCurves = True},
        LeafCount[Trager`TragerIntegrateCurve[c[[2]], {c[[3]], y}, x]]]],
    {c, {
      {"g1 1/y on y^3-y-x", 1/y, y^3 - y - x},
      {"g1 x/y^2 on y^3+xy+x^3+1", x/y^2, y^3 + x y + x^3 + 1},
      {"g2 1/y^2 on y^4-x^3-x", 1/y^2, y^4 - x^3 - x},
      {"g3 (1+x)/y on y^3+x^3y+x", (1 + x)/y, y^3 + x^3 y + x},
      {"g3 x/y on y^4+x^4-1", x/y^2, y^4 + x^4 - 1}}}]];
