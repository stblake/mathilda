(* pzq_driver.m -- per-case body of the PossibleZeroQ measurements in
   docs/notes/possiblezeroq_design.tex (run by pzq_run.py, one Mathilda process per chunk).

   pzRun[id, f, "F", T, mode]: r = D[F, x] - f, then one zero test under a CPU budget of
   T seconds and a 1.5 GB memory budget.  One line per case on stdout:

     @@P <TAB> id <TAB> mode <TAB> verdict <TAB> cpu <TAB> LeafCount[r] <TAB> dcpu

   mode     C   PossibleZeroQ[r]                         (x a generic complex number)
            R   PossibleZeroQ[r, Element[x, Reals]]       (the real line only)
            K3  PossibleZeroQ[3 r]                        (same question, another draw stream:
                                                           the sampler is seeded from the
                                                           structural hash of its input)
   verdict  T / F, TO (budget ran out), MO (memory budget), X (anything else),
            PARSE (F does not parse), DSLOW (D[F, x] - f took > 60 s)
   cpu      Timing of the zero test alone (CPU seconds); dcpu that of D[F, x] - f.

   A PossibleZeroQ["@@"] call precedes each test.  With MATHILDA_PZQ_PROFILE (and
   MATHILDA_PZQ_PROFILE_EXPR=1) set, its line is the marker pzq_run.py cuts the profile at,
   so each case's line (stage, internal verdict T/F/U, microseconds) can be read back. *)

pzMode["C", r_]  := PossibleZeroQ[r];
pzMode["R", r_]  := PossibleZeroQ[r, Element[x, Reals]];
pzMode["K3", r_] := PossibleZeroQ[3 r];

pzRun[id_String, f_, s_String, T_, mode_String] := Module[{F, r, dt, t, out, v},
  F = Quiet[Check[ToExpression[s], $Failed]];
  If[F === $Failed,
    Print["@@P\t", id, "\t", mode, "\tPARSE\t0\t0\t0"]; Return[Null]];
  {dt, r} = Timing[TimeConstrained[Quiet[D[F, x] - f], 60, $TimedOut]];
  If[r === $TimedOut,
    Print["@@P\t", id, "\t", mode, "\tDSLOW\t0\t0\t", dt]; Return[Null]];
  PossibleZeroQ["@@"];
  {t, out} = Timing[Internal`CPUTimeConstrained[
                MemoryConstrained[Quiet[pzMode[mode, r]], 15*10^8, $MemOut], T, $TimedOut]];
  v = Which[out === True, "T", out === False, "F", out === $TimedOut, "TO",
            out === $MemOut, "MO", True, "X"];
  Print["@@P\t", id, "\t", mode, "\t", v, "\t", t, "\t", LeafCount[r], "\t", dt]];
