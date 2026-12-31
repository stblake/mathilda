(* validate.m -- checks the records of corpus.m against each other: D[F, x] = f
   numerically for every case with a known antiderivative, ids distinct, every
   integrand with a finite value at some point.
   Run from an engine directory: ./Mathilda -file <this file>               *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "corpus.m"}]];
zzbad = 0;
If[Length[Union[#["id"] & /@ bronsteinGeneralCorpus]] =!= Length[bronsteinGeneralCorpus], Print["duplicate ids"]; zzbad++];
gg = Function[t, t^3];
Do[Module[{f = ReleaseHold[r["f"]], d, v, w},
  w = Quiet[N[f /. aa -> 3 /. x -> #, 60]] & /@ {37/17, 43/20, 7/3, 5, 2 + I/3};
  If[Count[w, _?NumericQ] < 2, Print[r["id"], " integrand has no value: ", InputForm[w]]; zzbad++];
  If[r["F"] =!= None,
    d = D[ReleaseHold[r["F"]], x] /. aa -> 3;
    v = Quiet[N[(d /. x -> #), 60]] & /@ {37/17, 43/20, 7/3, 5, 2 + I/3};
    v = MapThread[If[NumericQ[#1] && NumericQ[#2], N[Abs[#1 - #2]/(1 + Abs[#1])] < 10^-18, None] &, {v, w}];
    (* the T- cases have singular or huge values at some points *)
    If[MemberQ[v, False] || Count[v, True] < 2, Print[r["id"], " D[F] != f ", v]; zzbad++]]],
  {r, bronsteinGeneralCorpus}];
Print[Length[bronsteinGeneralCorpus], " records, ", zzbad, " defects"];
