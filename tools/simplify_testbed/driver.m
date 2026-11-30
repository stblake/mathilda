(* driver.m -- the per-case body of the Simplify testbed (tools/simplify_testbed/run.py).

   stRun[id, f, "F", T]: r = D[F, x] - f, then Simplify[r] under a CPU budget of T seconds
   and a 1.5 GB memory budget.  One line per case on stdout:

     @@S <TAB> id <TAB> status <TAB> cpu <TAB> dcpu <TAB> LeafCount[r] <TAB> LeafCount[s] <TAB> text <TAB> stats

   status   ZERO      Simplify[r] === 0
            NONZERO   anything else Simplify returned (text = its InputForm, capped)
            TIMEOUT   the budget T ran out          MEMOUT  the memory budget ran out
            PARSE     the answer text does not parse  DSLOW  D[F, x] - f itself took > 60 s
   cpu      Timing of the Simplify call alone (CPU seconds); dcpu that of D[F, x] - f
   stats    Internal`SimplifyStats[] after the call (an Association, per-stage counters and
            CPU), empty when the build has no stage stats. *)
stText[e_] := With[{s = ToString[InputForm[e]]},
  StringReplace[If[StringLength[s] > 2000, StringTake[s, 2000] <> "...", s], {"\t" -> " ", "\n" -> " "}]];

stRun[id_String, f_, s_String, T_] := Module[{F, r, dt, t, out, st, stats},
  F = Quiet[Check[ToExpression[s], $Failed]];
  If[F === $Failed,
    Print["@@S\t", id, "\tPARSE\t0\t0\t0\t0\t\t"]; Return[Null]];
  {dt, r} = Timing[TimeConstrained[Quiet[D[F, x] - f], 60, $TimedOut]];
  If[r === $TimedOut,
    Print["@@S\t", id, "\tDSLOW\t0\t", dt, "\t0\t0\t\t"]; Return[Null]];
  Quiet[Internal`SimplifyStatsReset[]];
  {t, out} = Timing[TimeConstrained[MemoryConstrained[Quiet[Simplify[r]], 15*10^8, $MemOut], T, $TimedOut]];
  stats = Quiet[Internal`SimplifyStats[]];
  st = Which[out === 0, "ZERO", out === $TimedOut, "TIMEOUT", out === $MemOut, "MEMOUT", True, "NONZERO"];
  Print["@@S\t", id, "\t", st, "\t", t, "\t", dt, "\t", LeafCount[r], "\t",
    If[st === "NONZERO", LeafCount[out], 0], "\t",
    If[st === "NONZERO", stText[out], ""], "\t",
    If[AssociationQ[stats], stText[stats], ""]]];
