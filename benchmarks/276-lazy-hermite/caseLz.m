(* one case end to end, as case.m, with the general engine's algebraic part
   chosen by ap ("Trager" or "BronsteinLazy"); caseIdx, useX and ap are set by
   runLz.sh.  Prints the total time, the route taken and the verification. *)
Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"];
Get["benchmarks/276-lazy-hermite/corpus.m"];
{nm, fam, F} = If[TrueQ[useX], lazyCorpusX, lazyCorpus][[caseIdx]];
dv[g_, F_] := Together[D[g, x] - D[g, y] D[F, x]/D[F, y]];
f = dv[y/(x - 7), F];
t0 = AbsoluteTime[];
r = TimeConstrained[Trager`TragerIntegrateCurve[f, {F, y}, x, "Trager", "AlgebraicPart" -> ap], 600, "TIMEOUT"];
tt = AbsoluteTime[] - t0;
ok = If[r === "TIMEOUT" || ListQ[r], ToString[If[ListQ[r], r[[1]], r]],
  ToString[PossibleZeroQ[Together[D[r, x] - D[r, y] D[F, x]/D[F, y] - f]]]];
Print["RESULT|", nm, "|", fam, "|", ap, "|", NumberForm[tt, {6, 3}], "|", Trager`Private`tragerLastAlgebraicPart, "|", ok, "|", LeafCount[r]];
