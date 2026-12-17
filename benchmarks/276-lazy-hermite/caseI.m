(* one case: Bronstein's suitable basis (the I-basis, RR-3562 Sec 3) on the
   shifted curve the general pipeline builds, timed; with check = True the
   full record too, every I-basis element checked integral on it, and the
   incremental derivation checked against one rebuilt from the power basis.
   caseIdx, useX, check and outFile are set by runI.sh *)
Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"];
Get["benchmarks/276-lazy-hermite/corpus.m"];
{nm, fam, Fxy} = If[TrueQ[useX], lazyCorpusX, lazyCorpus][[caseIdx]];
Begin["Trager`Private`"];
tragerParams = Select[{a, b, c}, !FreeQ[Fxy, #] &];
F = baseField[];
n = Exponent[Fxy, y]; lc = Coefficient[Fxy, y, n];
Fm = kc[F, Together[lc^(n - 1) (Fxy /. y -> yh/lc)]];
k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[Fm, yh, j], x]/(n - j)], {j, 0, n - 1}]]];
a0 = generalShiftPoint[Fxy, y, x, x - 7];
g = kc[F, Together[z^(n k) (Fm /. {x -> a0 + 1/z, yh -> Yv/z^k})]];
t0 = AbsoluteTime[];
B0 = lazyPowerRecord[F, g, Yv, z];
t1 = AbsoluteTime[];
B1 = lazySuitableBasis[F, B0];
t2 = AbsoluteTime[];
sqE0 = Select[tragerSquareFreeList[B0["E"]], !FreeQ[#[[1]], z] &][[All, 2]];
integral = "unchecked"; fullT = "";
If[TrueQ[check],
  t3 = AbsoluteTime[]; Bf = generalCurve[g, Yv, z, k, F]; fullT = AbsoluteTime[] - t3;
  Bw = lazyWinv[F, B1];
  derivOK = Module[{em = lazyDerivation[F, Bw, Bw["R"], Bw["L"], Bw["Winv"]]},
    rcZeroQ[F, em[[1]] - B1["E"]] && AllTrue[Flatten[em[[2]] - B1["Md"]], rcZeroQ[F, #] &]];
  integral = derivOK && AllTrue[Flatten[Table[rc[F, Sum[B1["R"][[i, a]]/B1["L"] Bf["Winv"][[a, j]], {a, n}]], {i, n}, {j, n}]],
    PolynomialQ[Together[#], z] &]];
Print["RESULT|", nm, "|", fam, "|", NumberForm[t1 - t0, {6, 3}], "|", NumberForm[t2 - t1, {6, 3}], "|",
  B1["Steps"], "|", kDeg[F, B0["E"], z], "|", kDeg[F, B1["E"], z], "|", sqE0, "|", integral, "|", fullT];
End[];
