(* one case of corpus.m, in its own process: caseIdx and outFile are set by run.sh *)
Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"];
Get["benchmarks/276-lazy-hermite/corpus.m"];
{nm, fam, F} = If[TrueQ[useX], lazyCorpusX, lazyCorpus][[caseIdx]];
dv[g_, F_] := Together[D[g, x] - D[g, y] D[F, x]/D[F, y]];
f = dv[y/(x - 7), F];
irr = Quiet[Length[Select[FactorList[F, Extension -> Automatic], !FreeQ[#[[1]], y] &]] == 1];
Trager`$VerboseLevel = 1;
t0 = AbsoluteTime[]; r = TimeConstrained[Trager`TragerIntegrateCurve[f, {F, y}, x], 600, "TIMEOUT"]; tt = AbsoluteTime[] - t0;
Trager`$VerboseLevel = False;
ok = If[r === "TIMEOUT" || ListQ[r], ToString[If[ListQ[r], r[[1]], r]],
  ToString[PossibleZeroQ[Together[D[r, x] - D[r, y] D[F, x]/D[F, y] - f]]]];
Print["RESULT|", nm, "|", fam, "|", irr, "|", NumberForm[tt, {6, 3}], "|", ok, "|", LeafCount[r]];
