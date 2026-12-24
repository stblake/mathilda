(* tools/laurent/run_suites.m -- run Algorithm L (LaurentReduction) on the two
   public suites of arXiv:2004.04910 (tests/data/laurent/).

     LR_TIMEOUT=60 LR_MODE=package ./Mathilda -file tools/laurent/run_suites.m

   Writes tests/data/laurent/mathilda_<suite>.tsv, one row per integrand:

     id  status  core  full  verified  leaves

   "core" is the reduction and the reduced rational integral only (no check),
   which is what the sympy reference run_suites.py times; "full" is
   LaurentIntegrate, which adds the exact check PossibleZeroQ[D[F, x] - f].
   With LR_MODE=integrate, "full" is Integrate[f, x, Method ->
   "LaurentPolynomialReduction"] instead (check and presentation included).
   status: elementary | reduced | none | timeout.  Compare with the reference
   by tools/laurent/compare.py. *)

LoadModule["laurent/LaurentReduction.m"];

lrTimeout = ToExpression[Replace[Environment["LR_TIMEOUT"], $Failed -> "60"]];
lrMode = Replace[Environment["LR_MODE"], $Failed -> "package"];
lrDir = "tests/data/laurent/";

lrRow[e_] := Module[{tc, r, tf, F, st, ok, lv},
  {tc, r} = AbsoluteTiming[TimeConstrained[
     Catch[LaurentReduction`Private`integrate[e, x], "LaurentNo"], lrTimeout, "TIMEOUT"]];
  If[r === "TIMEOUT", Return[{"timeout", tc, tc, "False", 0}, Module]];
  st = If[MatchQ[r, _LaurentReduction`Private`lFail], "none", If[r[[2]] === 0, "elementary", "reduced"]];
  {tf, F} = AbsoluteTiming[TimeConstrained[
     If[lrMode === "integrate",
       Integrate[e, x, Method -> "LaurentPolynomialReduction"],
       LaurentReduction`LaurentIntegrate[e, x]], lrTimeout, "TIMEOUT"]];
  ok = Which[
    st === "none", "",
    F === "TIMEOUT" || F === $Failed, "False",
    lrMode === "integrate", ToString[FreeQ[F, Integrate] || st === "reduced"],
    True, "True"];
  lv = If[st === "none" || AtomQ[F], 0, LeafCount[F]];
  {st, tc, tf, ok, lv}];

Do[
  Module[{cases = Get[lrDir <> suite <> ".m"], out},
    out = OpenWrite[lrDir <> "mathilda_" <> suite <> ".tsv"];
    WriteString[out, "id\tstatus\tcore\tfull\tverified\tleaves\n"];
    Do[With[{row = lrRow[cases[[i]]]},
         WriteString[out, i - 1, "\t", row[[1]], "\t", ToString[NumberForm[row[[2]], {8, 4}]], "\t",
           ToString[NumberForm[row[[3]], {8, 4}]], "\t", row[[4]], "\t", row[[5]], "\n"]],
       {i, Length[cases]}];
    Close[out];
    Print[suite, ": ", Length[cases], " cases"]],
  {suite, {"comparisonIntegrands", "mapleIntegrands"}}];
