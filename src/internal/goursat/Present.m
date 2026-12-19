(* ========================================================================== *)
(* Present.m -- the verified presentation of GeneralisedGoursat's answers.     *)
(*                                                                            *)
(* The reduction writes the logarithmic part of an answer as RootSums over the  *)
(* residue polynomials of its rational integrations, RootSum[q, c(#) Log[u - #]  *)
(* &], whatever the degree of q and whether or not its roots are real.  FriCAS  *)
(* and a hand calculation write the same family as real ArcTan, ArcTanh and Log *)
(* terms over the smallest field: with c = 12^(1/4) and u = Sqrt[x^3 + 3 x]/x,  *)
(*   RootSum[#^4 - 12 &, # Log[u - #]/24 &]                                    *)
(*     = c/24 (Log[u - c] - Log[u + c]) + I c/24 (Log[u - I c] - Log[u + I c])  *)
(*     = c/12 (ArcTan[c/u] - ArcTanh[c/u])  + const.                           *)
(*                                                                            *)
(* ggPresent does that in three steps, the last two being the presentation pass *)
(* of the radical engine (trager/LogToArcTan.m), called rather than duplicated:  *)
(*   1. ExplicitRootSum: a RootSum whose polynomial (or an irreducible factor    *)
(*      of it over Q) is a polynomial of degree <= 2 in #^k with numeric          *)
(*      coefficients -- linear and quadratic factors, binomials a #^n + b,       *)
(*      biquadratics, the trinomials a #^(2k) + b #^k + c -- is the explicit sum *)
(*      of its body over the roots, each root written rho^(1/k) (Cos[phi] +      *)
(*      I Sin[phi]) with rho > 0 and phi a rational multiple of Pi whose cosine  *)
(*      and sine evaluate to radicals.  Over Q(params) only binomials #^k - C  *)
(*      and quadratics expand, with one formal radical of C (or of the          *)
(*      discriminant): {C^(1/k) zeta^j} is the root set for every value of the  *)
(*      parameters, so no sign is assumed.  Any other factor stays a RootSum.   *)
(*      (Shared with the radical engine: algebraic/RootSumPresent.m.)           *)
(*   2. Trager`Private`realForm: every complex logarithm c Log[A + I B] as its   *)
(*      formal real part c1/2 Log[A^2 + B^2] - c2 ArcTan[B/A] (an antiderivative *)
(*      again, since the integrand is real: attempted only when it is free of  *)
(*      I).                                                                    *)
(*   3. Trager`Private`presentLogsRaw: logarithms with coefficients equal up to  *)
(*      sign combined, conjugate pairs Log[(A + r B)/(A - r B)] as ArcTanh,      *)
(*      half angles, arguments collected in the powers of the radical, ArcTanh  *)
(*      oriented to be real.                                                   *)
(* 4. CollectCoefficients and TidyConstants: an irrational coefficient shared   *)
(*    by a family written once, constants denested (Sqrt[17 - 12 Sqrt[2]] is     *)
(*    3 - 2 Sqrt[2]).                                                          *)
(* 5. Trager`Private`canonicalLogands on the selected, repaired candidate:    *)
(*    every logand one element Sum q_i y^i of the function field, its        *)
(*    rational factors split off and merged (Schultz's form; verified by the *)
(*    verifier below, no size test; the respelling keeps every value, so the *)
(*    repaired answer stays continuous).                                     *)
(* The combination pass only sees the summands free of RootSum and the explicit *)
(* sums: a RootSum left as it was can carry a residue polynomial of degree 24   *)
(* with hundred-digit coefficients, on which it would run for minutes.  Every    *)
(* candidate is checked again by the package's own verifier (derivZeroQ: the    *)
(* formal derivative on y^n = R, decided by PossibleZeroQ, no numeric           *)
(* acceptance), and the original answer is kept when none verifies.  A          *)
(* candidate must be better (RootSumPresent`BetterQ): fully real (no RootSum,  *)
(* no I) whatever its size, or with fewer RootSums and no new complex constant *)
(* at most twice as large, or else smaller; the fully real ones come first.    *)
(* The answer's ArcTans are then repaired where they jump on the real domain   *)
(* of the integrand (RootSumPresent`PresentContinuous, presentRepairTime[]     *)
(* within the stage's budget, verified again).                                 *)
(* Integrate's stage runs the pass after the reduction's budget, under a CPU    *)
(* budget of its own (GoursatPresent, called from gg_run in                    *)
(* src/calculus/integrate.c): it can cost time, never an answer.               *)
(* ========================================================================== *)

presentQ[] := True;          (* False returns every answer as the reduction wrote it *)
presentTime[] := 3;          (* CPU seconds for building one candidate *)
presentCandidatesTime[] := 2.5; (* CPU seconds for building the RootSum candidates *)
presentVerifyTime[] := 10;   (* CPU seconds for verifying one candidate *)
presentRepairTime[] := 4;    (* CPU seconds for the continuity repair (within the stage's 10 s) *)
presentMaxLeaves[] := 3000;  (* larger answers are returned as they are *)
presentRawMaxLeaves[] := 1200; (* the largest candidate given to the combination pass *)

(* Steps 1, 2 and 4 -- the explicit roots, the ranking, the collected          *)
(* coefficients -- are shared with the radical engine's presentation pass      *)
(* (algebraic/RootSumPresent.m, which also writes the binomials and quadratics *)
(* over Q(params) with one formal radical); this file adds the candidate that  *)
(* only combines the summands free of RootSum.                                 *)

(* The candidates, each built under its own time budget:                      *)
(*   A. the expandable RootSums expanded, the rest and the explicit sums put    *)
(*      in real form and combined, the other RootSums kept as they were         *)
(*      (RootSumPresent`RootSumCandidates, one per spelling of a parametric     *)
(*      root);                                                                 *)
(*   B. the rest combined, every RootSum kept.                                 *)
presentCandidates[f_, F_, x_Symbol] := Module[{gens, ts, rsT, plain, ex, cands},
  (* within the stage's own 4 s (gg_run): the candidates found keep on expiry *)
  cands = RootSumPresent`BoundedCandidates[f, F, x, presentCandidatesTime[]];
  gens = Trager`Private`radicalGenerators[f, x];
  ts = Trager`Private`presentTerms[F, x];
  rsT = Total[Select[ts, !FreeQ[#, RootSum] &]];
  plain = Total[Select[ts, FreeQ[#, RootSum] &]];
  If[!FreeQ[plain, Log | ArcTan | ArcTanh] && LeafCount[plain] <= presentRawMaxLeaves[],
    ex = Quiet[Internal`CPUTimeConstrained[
      Block[{Trager`Private`tragerParams = Trager`Private`tragerParamsOf[f, x]},
        RootSumPresent`TidyConstants[RootSumPresent`CollectCoefficients[Trager`Private`presentLogsRaw[plain, gens, x], x]]],
      presentTime[], $Failed]];
    If[ex =!= $Failed, AppendTo[cands, rsT + ex]]];
  DeleteDuplicates[DeleteCases[cands, F]]];

ggPresent::usage = "ggPresent[f, F, x, verify] is the verified antiderivative F of f presented as FriCAS and a hand calculation write it (see Present.m): small RootSums as explicit real ArcTan, ArcTanh and Log terms, logarithms combined, conjugate pairs as ArcTanh; verify[G] must be True for a candidate G to replace F. F itself when no candidate is better and verifies.";
ggPresent[f_, F_, x_Symbol, verify_] := Module[{cands},
  If[!TrueQ[presentQ[]] || !FreeQ[f, Complex] || FreeQ[F, Log | RootSum | ArcTan | ArcTanh] || LeafCount[F] > presentMaxLeaves[] ||
     !TrueQ[LoadModule["trager/Trager.m"]] || !TrueQ[LoadModule["algebraic/RootSumPresent.m"]] ||
     !TrueQ[Trager`Private`tragerOption["LogPresentation"]],
    Return[F]];
  cands = SortBy[Select[presentCandidates[f, F, x], RootSumPresent`BetterQ[#, F] &],
    {!FreeQ[#, RootSum | Complex], RootSumPresent`RootSumCount[#], LeafCount[#]} &];
  ggVerbose[1, "presentation (Present.m): candidates better than the answer (explicit RootSums, combined logarithms)",
    "answer leaves" -> LeafCount[F], "candidate leaves" -> (LeafCount /@ cands)];
  ggVerbose[2, "presentation candidates", "candidates" -> cands];
  (* the first that verifies, its ArcTans' jumps on the real line repaired *)
  (* (RootSumPresent`PresentContinuous, the repair verified again)         *)
  (* the selected candidate's logands written canonically (one element of
     the function field each, rational factors split off and merged:
     Trager`Private`canonicalLogands, verified by verify), outside BetterQ:
     the canonical form is wanted whatever its size.  After the continuity
     repair, as in the radical engine (presentLogs repairs, presentable then
     canonicalises): the respelling keeps every ArcTan's value, so the
     repaired answer stays continuous, while the repair itself reads the
     spelling -- on -(x^2 + 1)/((x^3 + 2) (x^3 + 1)^(1/3)) the rationalised
     argument N/(16 + 17 x^3) was repaired into a two-argument ArcTan (261
     leaves) where ArcTan[(Sqrt[3] x)/(x + 2 2^(1/3) y)] is turned to
     ArcTan[1/Sqrt[3] + 2^(2/3) x/(Sqrt[3] y)] (177) *)
  Do[If[ggVerboseCandidate[G, TrueQ[Quiet[Internal`CPUTimeConstrained[verify[G], presentVerifyTime[], False]]]],
       Return[ggCanonical[f, ggVerboseRepair[G, RootSumPresent`PresentContinuous[f, G, x, verify, presentRepairTime[]]], x, verify], Module]],
     {G, cands}];
  ggCanonical[f, ggVerboseRepair[F, RootSumPresent`PresentContinuous[f, F, x, verify, presentRepairTime[]]], x, verify]];

ggCanonical::usage = "ggCanonical[f, G, x, verify] is the verified answer G with its logands canonical (Trager`Private`canonicalLogands: one element Sum q_i y^i of the function field each, rational factors split off and merged), when that verifies (verify); else G.";
ggCanonical[f_, G_, x_Symbol, verify_] := With[{H = Quiet[Trager`Private`canonicalLogands[G, f, x, verify]]},
  ggVerbose[1, "presentation: canonical logands (Trager`Private`canonicalLogands)",
    If[H === G, "unchanged", "kept: " <> ToString[LeafCount[G]] <> " -> " <> ToString[LeafCount[H]] <> " leaves"]];
  If[!FreeQ[H, $Failed | $Aborted | Trager`Private`canonicalLogands], G, H]];

ggVerboseCandidate::usage = "ggVerboseCandidate[G, v] is v, the verdict of the verification of the presentation candidate G; with the trace on it is printed with G's leaf count.";
ggVerboseCandidate[G_, v_] := (ggVerbose[1, "presentation candidate", "leaves" -> LeafCount[G], "verified" -> v]; v);

ggVerboseRepair::usage = "ggVerboseRepair[G, H] is H, the continuity repair (RootSumPresent`PresentContinuous) of the form G; with the trace on it prints whether a repair was kept, with the leaf counts. HoldRest.";
SetAttributes[ggVerboseRepair, HoldRest];
ggVerboseRepair[G_, expr_] := If[!ggVerboseQ[1], expr,
  With[{H = expr},
    ggVerbose[1, "presentation: ArcTan continuity repair (RootSumPresent`PresentContinuous)",
      If[H === G, "unchanged (no jump on the real line, or no verified repair)",
        "kept: " <> ToString[LeafCount[G]] <> " -> " <> ToString[LeafCount[H]] <> " leaves"],
      If[ggVerboseQ[2] && H =!= G, "form" -> H, Sequence @@ {}]];
    H]];
