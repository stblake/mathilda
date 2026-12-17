(* one case: Bronstein's lazy Hermite reduction (RR-3562 Sec 4) of the corpus
   integrand d/dx(y/(x - 7)) on the shifted curve, timed, with the identity
   f = v' + r checked exactly on the final suitable basis.
   caseIdx and useX are set by runL.sh *)
Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"];
Get["benchmarks/276-lazy-hermite/corpus.m"];
{nm, fam, Fxy} = If[TrueQ[useX], lazyCorpusX, lazyCorpus][[caseIdx]];
dv[g_, F_] := Together[D[g, x] - D[g, y] D[F, x]/D[F, y]];
f = dv[y/(x - 7), Fxy];
Begin["Trager`Private`"];
tragerParams = Select[{a, b, c}, !FreeQ[Fxy, #] &];
F = baseField[];
n = Exponent[Fxy, y]; lc = Coefficient[Fxy, y, n];
Fm = kc[F, Together[lc^(n - 1) (Fxy /. y -> yh/lc)]];
fm = Together[f /. y -> yh/lc];
k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[Fm, yh, j], x]/(n - j)], {j, 0, n - 1}]]];
a0 = generalShiftPoint[Fxy, y, x, Denominator[Together[f]]];
g = kc[F, Together[z^(n k) (Fm /. {x -> a0 + 1/z, yh -> Yv/z^k})]];
t0 = AbsoluteTime[];
B0 = lazyPowerRecord[F, g, Yv, z];
fe = lazyPowerElement[F, B0, Together[-(fm /. {x -> a0 + 1/z, yh -> Yv/z^k})/z^2], Yv];
t1 = AbsoluteTime[];
lr = lazyHermiteReduce[F, B0, fe];
t2 = AbsoluteTime[];
Bf = lr["Basis"];
ident = AllTrue[MapThread[rcZeroQ[F, #1 - #2] &,
  {fe, lr["Algebraic"] // (lazyToPower[F, Bf, lazyD[F, Bf, lazyToW[F, Bf, #]]] &) // (# + lr["Remainder"] &)}], TrueQ];
zero = AllTrue[lr["Remainder"], rcZeroQ[F, #] &];
Print["RESULT|", nm, "|", fam, "|", NumberForm[t1 - t0, {6, 3}], "|", NumberForm[t2 - t1, {6, 3}], "|",
  Bf["Steps"], "|", lr["Extensions"], "|", zero, "|", ident];
End[];
