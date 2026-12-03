(* mathilda_prelude.m -- shared by every batch run.py hands to Mathilda (benchmark 268).

   run[id, test, expr] evaluates expr under a per-test TimeConstrained limit and prints one line
       @@R [id, test, status, seconds, value]
   in JSON, status OK | MSG (a message was issued; the value is that of a quiet re-evaluation) | TIMEOUT.
   Numbers become {"re": "...", "im": "..."} with the digits as Mathilda prints them (InputForm);
   anything else non-JSON becomes its InputForm string. *)

$lim = 60;

jesc[s_String] := StringReplace[s, {"\\" -> "\\\\", "\"" -> "\\\"", "\n" -> " "}];
jstr[s_] := "\"" <> jesc[s] <> "\"";
numS[r_] := ToString[InputForm[r]];

toJ[e_] := Which[
   ListQ[e], "[" <> StringRiffle[Map[toJ, e], ","] <> "]",
   AssociationQ[e], "{" <> StringRiffle[KeyValueMap[jstr[ToString[InputForm[#1]]] <> ":" <> toJ[#2] &, e], ","] <> "}",
   Head[e] === Rule, "[" <> toJ[e[[1]]] <> "," <> toJ[e[[2]]] <> "]",
   e === True, "true",
   e === False, "false",
   IntegerQ[e], ToString[e],
   StringQ[e], jstr[e],
   Head[e] === Real, "{\"re\":" <> jstr[numS[e]] <> ",\"im\":\"0\"}",
   Head[e] === Complex && !ExactNumberQ[e], "{\"re\":" <> jstr[numS[Re[e]]] <> ",\"im\":" <> jstr[numS[Im[e]]] <> "}",
   Head[e] === Cycles, "{\"cycles\":" <> toJ[e[[1]]] <> "}",
   True, jstr[ToString[InputForm[e]]]];

SetAttributes[run, HoldRest];
run[id_, t_, e_] := Module[{r, tm, st, v},
   {tm, r} = AbsoluteTiming[TimeConstrained[Check[e, $acMsgFail], $lim, $acTimeout]];
   st = Which[r === $acTimeout, "TIMEOUT", r === $acMsgFail, "MSG", True, "OK"];
   v = If[st === "MSG", Quiet[TimeConstrained[e, $lim, $acTimeout]], r];
   If[v === $acTimeout, v = Null];
   Print["@@R " <> toJ[{id, t, st, tm, v}]]];

(* monodromy as plain data: {Re b, Im b, cycle lengths, cycles} per finite branch point *)
monoData[m_] := Module[{mon = m["Monodromy"], n = Length[m["Sheets"]]},
   {n, Map[{N[Re[#[[1]]]], N[Im[#[[1]]]], Sort[Join[Length /@ #[[2, 1]],
          ConstantArray[1, n - Total[Length /@ #[[2, 1]]]]]], #[[2, 1]]} &, mon]}];

singData[s_List] := {Length[s], Total[Map[#["Delta"] &, s]],
   Map[{#["Multiplicity"], #["Delta"], #["Branches"], N[#["Point"], 20], #["Point"]} &, s]};

hformData[h_] := If[ListQ[h] && Length[h] >= 2, {ToString[InputForm[h[[1, 2]]]], ToString[InputForm[h[[2]]]]}, h];

weierData[w_] := If[ListQ[w] && Length[w] >= 1,
   Module[{rhs = w[[1, 2]]}, {Coefficient[rhs, u, 1], Coefficient[rhs, u, 0], ToString[InputForm[w]]}], w];

pts20[l_List] := Map[{N[#["Point"], 25], #["Multiplicity"], #["Point"]} &, l];
