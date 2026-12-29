(* tests/sum_convergence_stress/prelude.m

   Grader for the SumConvergence stress corpus (corpus_*.m).

   One record per line:

       {label, method, Hold[term], spec, opts, truth, applies, points}

     label    a stable string key (baseline.txt names records known not to
              PASS; a fix deletes the line, a regression fails the run)
     method   Automatic, a method name ("GaussTest") or {name, opt -> v, ...}
     term     the summand, held
     spec     the second argument of SumConvergence: n, {n}, {n, a, Infinity},
              {n, -Infinity, Infinity}, {n, m}, ...
     opts     a list of extra options (Assumptions -> ..., Direction -> -1),
              usually {}
     truth    the TRUE convergence condition, derived by hand (never read off
              Mathilda): True, False, a condition on the parameters, or Open
              (mathematically unknown or genuinely undecidable -- the answer
              must stay unevaluated)
     applies  for a named method: True when the test's preconditions hold and
              its statistic is conclusive for some parameter value (then,
              by the method semantics, the answer is the full condition --
              the engine completes the inconclusive region), False when the
              test does not apply or is conclusive nowhere (the answer must
              stay unevaluated).  For Automatic: True when an answer is
              expected, False when unevaluated is acceptable.
     points   parameter points ({x -> 1/2, p -> 3}, ...) at which a parametric
              answer is compared with the truth; include points on every
              boundary.  {} for numeric terms.

   Verdicts (sccCheck):
     "PASS"       a decided answer that equals the truth (at every point), or
                  an unevaluated answer where truth is Open or applies is False
     "WRONG"      a decided answer that contradicts the truth somewhere, or a
                  decision on an Open record -- a soundness bug
     "GAP"        unevaluated although the test applies and the truth is known
     "OVERREACH"  a correct decision although applies is False (the method
                  decided outside its own scope: a semantics bug, not a wrong
                  answer)
     "NOCHECK"    a parametric answer that could not be evaluated at a point
     "TIMEOUT"    more than sccTimeLimit seconds
*)

sccTimeLimit = 15;

sccHeldQ[r_] := !FreeQ[r, SumConvergence, {0, Infinity}, Heads -> True];

sccBoolQ[x_] := x === True || x === False;

(* Every local below carries an scc prefix and points are mapped with pure
   functions: the corpus uses a, b, c, p, q, r, x, ... as parameters, and a
   Module local or a Table iterator of the same name captures them (a truth
   containing c inside Module[{c}, ...] is renamed with it). *)

(* True / False / $Failed: the value of a closed condition. *)
sccTruthValue[sccX_] := Module[{sccT},
  Which[
    sccBoolQ[sccX], sccX,
    True,
      sccT = Quiet[TimeConstrained[FullSimplify[sccX], 5, $Failed]];
      Which[
        sccBoolQ[sccT], sccT,
        True,
          sccT = Quiet[TimeConstrained[Reduce[sccX], 5, $Failed]];
          If[sccBoolQ[sccT], sccT, $Failed]]]];

sccRun[sccM_, sccH_Hold, sccSpec_, sccOpts_List] :=
  Quiet[TimeConstrained[
    If[sccM === Automatic,
      SumConvergence[ReleaseHold[sccH], sccSpec, Sequence @@ sccOpts],
      SumConvergence[ReleaseHold[sccH], sccSpec, Method -> sccM, Sequence @@ sccOpts]],
    sccTimeLimit, $Aborted]];

(* Compare a decided answer with the truth: "PASS" / "WRONG" / "NOCHECK". *)
sccCompare[sccR_, sccTr_, sccPts_List] := Module[{sccVals, sccBad, sccUnk},
  Which[
    sccBoolQ[sccR] && sccBoolQ[sccTr], If[sccR === sccTr, "PASS", "WRONG"],
    sccPts === {}, If[sccR === sccTr, "PASS", "NOCHECK"],
    True,
      sccVals = Map[{sccTruthValue[sccR /. #], sccTruthValue[sccTr /. #]} &, sccPts];
      sccBad = Select[sccVals, sccBoolQ[#[[1]]] && sccBoolQ[#[[2]]] && #[[1]] =!= #[[2]] &];
      sccUnk = Select[sccVals, !(sccBoolQ[#[[1]]] && sccBoolQ[#[[2]]]) &];
      Which[sccBad =!= {}, "WRONG", sccUnk =!= {}, "NOCHECK", True, "PASS"]]];

sccCheck[sccLabel_, sccM_, sccH_Hold, sccSpec_, sccOpts_List, sccTr_, sccAp_, sccPts_List] :=
  Module[{sccR = sccRun[sccM, sccH, sccSpec, sccOpts], sccC},
    Which[
      sccR === $Aborted, "TIMEOUT",
      sccHeldQ[sccR], If[sccTr === Open || sccAp === False, "PASS", "GAP"],
      sccTr === Open, "WRONG",
      True,
        sccC = sccCompare[sccR, sccTr, sccPts];
        Which[
          sccC === "PASS" && sccAp === False, "OVERREACH",
          True, sccC]]];

(* The answer itself, for reports. *)
sccAnswer[sccLabel_, sccM_, sccH_Hold, sccSpec_, sccOpts_List, ___] := sccRun[sccM, sccH, sccSpec, sccOpts];
