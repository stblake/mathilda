(* tools/gr/branchaudit.m -- the real-line derivative audit of the integral
   tables, driven by tools/gr/branchaudit.py (one chunk per process).

   Every antiderivative a table can serve is checked with the run-time check
   itself, IntegralTableCheck`RealLineQ (src/internal/IntegralTableCheck.m):
   D[F, x] == f at sample points over every real component of f's real
   domain -- both signs of x, several periods.  The earlier checks sampled
   0 < x < 2.6 only, which admitted formulas valid on one component (G&R
   2.621.1 on (0, Pi/2) but not (Pi, 3 Pi/2); CRC 181's ArcSec for x > 0 only).

   GR mode: each indefinite record of src/internal/GRTables/Indefinite.m, its
   book value (as the table stores it) against its integrand, at up to two
   parameter points that satisfy the record's conditions.
   CRC mode: each {f, x} of tests/CRCIntegralsCorpus.m through IntegrateTable
   directly (so the run-time check, which would turn a wrong rule into a
   decline, does not hide it).

   Output: @@B  id  verdict  ok-points  first-disagreement
     verdict PASS, FAIL, NODOMAIN (no sample in the real domain), NOINST (no
     parameter point satisfies the conditions), UNEVAL (CRC: no rule fired),
     TIMEOUT. *)

baVals = {31/97, 47/89, 53/71, 61/83, 7/5, 9/4, 3, 11/2, -1/4, -2/3, -3/2, -7/3};

baInsts[ps_List, conds_List, seed_Integer] := Module[{pts = {}, tries = 0, pt, ok, ord},
  If[ps === {}, Return[{{}}]];
  (* the parameters in the order the conditions name them (a >= u > b > c) *)
  ord = DeleteDuplicates[Join[Cases[conds, s_Symbol /; MemberQ[ps, s], {0, Infinity}], ps]];
  SeedRandom[seed];
  (* the table's own generics first: the run-time check uses them *)
  pt = Thread[ps -> Take[PadRight[IntegralTableCheck`Generics, Length[ps], IntegralTableCheck`Generics], Length[ps]]];
  If[Quiet[TimeConstrained[And @@ (TrueQ[Refine[#]] & /@ (conds /. pt)), 2, False]], AppendTo[pts, pt]];
  (* a chain of strict orders (a > b > c > d > u) is rarely hit at random:
     try the pool sorted, in both directions, first *)
  Do[If[Length[pts] < 2 && Length[ps] <= Length[baVals],
       pt = Thread[ord -> Take[sv, Length[ps]]];
       If[!MemberQ[pts, pt] &&
          Quiet[TimeConstrained[And @@ (TrueQ[Refine[#]] & /@ (conds /. pt)), 2, False]],
         AppendTo[pts, pt]]],
     {sv, {Reverse[Sort[baVals]], Sort[baVals], Reverse[Sort[Select[baVals, # > 0 &]]]}}];
  While[Length[pts] < 2 && tries < 200,
    tries++;
    pt = Thread[ps -> RandomChoice[baVals, Length[ps]]];
    If[MemberQ[pts, pt], Continue[]];
    ok = Quiet[TimeConstrained[And @@ (TrueQ[Refine[#]] & /@ (conds /. pt)), 2, False]];
    If[ok, AppendTo[pts, pt]]];
  pts];

baEmit[id_, v_, ok_, first_] := Print["@@B\t", id, "\t", v, "\t", ok, "\t", ToString[first, InputForm]];

baJudge[id_, F_, f_, x_, rep_] := Module[{r},
  r = Quiet[TimeConstrained[IntegralTableCheck`RealLineReport[F, f, x,
        Join[rep, IntegralTableCheck`Private`genericRules[{F, f} /. rep, x]]], 60, $Failed]];
  Which[
    r === $Failed, {"TIMEOUT", 0, ""},
    r[[2]] =!= {}, {"FAIL", r[[1]], {rep, First[r[[2]]]}},
    r[[1]] == 0, {"NODOMAIN", 0, ""},
    True, {"PASS", r[[1]], ""}]];

baGR[ids_List] := Do[
  Module[{f, x, lim, v, ps, conds, insts, res, bad},
    {f, x, lim, v, ps, conds} = GRTable`Private`rec[id];
    insts = baInsts[ps, ReleaseHold[conds], Mod[Total[ToCharacterCode[id]], 2^31]];
    If[insts === {}, baEmit[id, "NOINST", 0, ""]; Continue[]];
    res = baJudge[id, ReleaseHold[v] /. #, f /. #, x, {}] & /@ insts;
    bad = Select[res, #[[1]] =!= "PASS" &];
    If[bad === {}, baEmit[id, "PASS", Total[res[[All, 2]]], ""],
      baEmit[id, bad[[1, 1]], bad[[1, 2]], bad[[1, 3]]]]],
  {id, ids}];

baCRC[cases_List, is_List] := Do[
  Module[{f = cases[[i, 1]], x = cases[[i, 2]], F, r},
    F = Quiet[TimeConstrained[IntegrateTable[f, x], 10, $Failed]];
    Which[
      F === $Failed, baEmit["CRC" <> ToString[i], "TIMEOUT", 0, f],
      !FreeQ[F, IntegrateTable], baEmit["CRC" <> ToString[i], "UNEVAL", 0, f],
      True,
        r = baJudge[i, F, f, x, {}];
        baEmit["CRC" <> ToString[i], r[[1]], r[[2]], If[r[[1]] === "PASS", "", {f, F, r[[3]]}]]]],
  {i, is}];

(* GRDEF mode: a definite record whose interval has a bare-parameter end s
   (Int_0^u, Int_u^Infinity, ...) and whose integrand is free of s is an
   antiderivative in s: d/ds value = f(s) at an upper end, -f(s) at a lower
   end.  It is checked at every sample point of IntegralTableCheck`Points
   (and the audit's parameter values) that satisfies the record's conditions
   -- the declared domain of that end, both signs, several periods -- with
   the other parameters at points that satisfy the conditions. *)
baEndCheck[id_, f_, x_, v_, s_, sgn_, rest_List, conds_List] := Module[
  {insts, ok = 0, bad = {}, d, pts, fv, z, c2},
  (* the other parameters from full points of the conditions (s included), so
     that some s satisfies them *)
  insts = DeleteCases[#, s -> _] & /@ baInsts[Append[rest, s], conds, Mod[Total[ToCharacterCode[id]], 2^31]];
  d = Quiet[D[v, s]] - sgn (f /. x -> s);
  Do[
    c2 = conds /. inst;
    (* the fixed points, plus points between and beyond the other parameters'
       values, for an end confined between them (a > b > c > u) *)
    pts = Select[Union[IntegralTableCheck`Points, baVals,
                   Module[{vs = Sort[Select[inst[[All, 2]], Element[#, Reals] &]]},
                     If[vs === {}, {}, Join[Most[(vs + RotateLeft[vs])/2], {First[vs] - 1/3, Last[vs] + 1/3}]]]],
                 Quiet[TimeConstrained[And @@ (TrueQ[Refine[#]] & /@ (c2 /. s -> #1)), 2, False]] &];
    Do[fv = Quiet[N[((f /. inst) /. x -> p), 20]];
       If[!IntegralTableCheck`Private`realQ[fv], Continue[]];
       z = Quiet[N[((d /. inst) /. s -> p), 20]];
       If[!IntegralTableCheck`Private`finiteQ[z], Continue[]];
       If[Abs[z] <= 10^-6 Max[1, Abs[fv]], ok++, AppendTo[bad, {inst, p, z}]],
       {p, pts}],
    {inst, insts}];
  Which[bad =!= {}, {"FAIL", ok, First[bad]}, ok == 0, {"NODOMAIN", 0, ""}, True, {"PASS", ok, ""}]];

baGRDef[ids_List] := Do[
  Module[{f, x, lim, v, ps, conds, ends, r},
    {f, x, lim, v, ps, conds} = GRTable`Private`rec[id];
    (* an end s with the integrand and the other end free of s *)
    ends = Select[{{lim[[2]], 1, lim[[1]]}, {lim[[1]], -1, lim[[2]]}},
                  MemberQ[ps, #[[1]]] && FreeQ[{f, #[[3]]}, #[[1]]] &];
    If[ends === {}, baEmit[id, "SKIP", 0, ""]; Continue[]];
    r = Quiet[TimeConstrained[
      baEndCheck[id, f, x, ReleaseHold[v], ends[[1, 1]], ends[[1, 2]],
                 DeleteCases[ps, ends[[1, 1]]], ReleaseHold[conds]], 120, {"TIMEOUT", 0, ""}]];
    baEmit[id, r[[1]], r[[2]], r[[3]]]],
  {id, ids}];
