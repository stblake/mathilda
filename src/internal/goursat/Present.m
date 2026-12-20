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
(*      I) -- on the explicit sums and on the complex logarithms the reduction *)
(*      writes itself outside any RootSum (candidate C below).                 *)
(*   2b. ggMergeLogFamilies: each family of logarithms merged into one, the   *)
(*      product of its arguments formed in the function field (candidate D).  *)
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
(*   C. (the complex logarithms the reduction writes itself.)  An involution    *)
(*      or a uniformiser over an imaginary quadratic field -- Q(I Sqrt[2]) on  *)
(*      x/Sqrt[x^4 + 10 x^2 - 96 x - 71], Q(I Sqrt[3]) on the second level of  *)
(*      a cube root -- gives logarithms with complex logands outside any       *)
(*      RootSum, c Log[A + I B].  Candidates A and B never reached them: A      *)
(*      puts in real form only what it expands out of a RootSum, and B combines *)
(*      the summands free of RootSum without a real form, so such an answer   *)
(*      stayed complex whatever its size.  C is the real form of those         *)
(*      summands (Trager`Private`realForm, the radical engine's), then         *)
(*      combined as in B;                                                     *)
(*   D. the real (or real-form) summands with their logarithm families merged *)
(*      in the function field (ggMergeLogFamilies), then written canonically  *)
(*      (Trager`Private`canonicalLogands): the four ArcTanh of the involutions *)
(*      of x/Sqrt[x^4 + 10 x^2 - 96 x - 71], coefficients 1/2, 1/4, 1/8, 1/8,   *)
(*      are one logarithm of a unit, Log[P + Q y]/8, the answer of the other   *)
(*      methods (Trager's own combination pass merges ArcTanh terms only at   *)
(*      equal coefficients, and multiplies logands with the radical as a free *)
(*      symbol, so the product never reduces).  Kept only when it adds no jump *)
(*      of the imaginary part on the real domain of f (clImJumps): a product  *)
(*      of logands can change sign where its factors do.                       *)
presentCandidates[f_, F_, x_Symbol] := Module[{gens, ts, rsT, plain, ex, cands, re, raw, merged},
  (* within the stage's own 4 s (gg_run): the candidates found keep on expiry *)
  cands = RootSumPresent`BoundedCandidates[f, F, x, presentCandidatesTime[]];
  gens = Trager`Private`radicalGenerators[f, x];
  ts = Trager`Private`presentTerms[F, x];
  rsT = Total[Select[ts, !FreeQ[#, RootSum] &]];
  plain = Total[Select[ts, FreeQ[#, RootSum] &]];
  raw[e_] := Quiet[Internal`CPUTimeConstrained[
      Block[{Trager`Private`tragerParams = Trager`Private`tragerParamsOf[f, x]},
        RootSumPresent`TidyConstants[RootSumPresent`CollectCoefficients[Trager`Private`presentLogsRaw[e, gens, x], x]]],
      presentTime[], $Failed]];
  If[!FreeQ[plain, Log | ArcTan | ArcTanh] && LeafCount[plain] <= presentRawMaxLeaves[],
    ex = raw[plain];
    If[ex =!= $Failed, AppendTo[cands, rsT + ex]]];
  (* C and D whatever the size of the summands: the real form is linear in    *)
  (* them, and the merge is bounded by its time (the 1276 leaves of            *)
  (* x/Sqrt[x^4 + 10 x^2 - 96 x - 71] are above presentRawMaxLeaves[])       *)
  If[FreeQ[plain, Log | ArcTanh], Return[DeleteDuplicates[DeleteCases[cands, F]], Module]];
  (* C: the real form of the complex logarithms outside the RootSums *)
  re = If[FreeQ[plain, Complex], plain,
    Quiet[Internal`CPUTimeConstrained[
      Block[{Trager`Private`tragerParams = Trager`Private`tragerParamsOf[f, x]}, Trager`Private`realForm[plain, x]],
      presentTime[], $Failed]]];
  If[re === $Failed || !FreeQ[re, Complex], Return[DeleteDuplicates[DeleteCases[cands, F]], Module]];
  If[re =!= plain,
    AppendTo[cands, rsT + re];
    If[LeafCount[re] <= presentRawMaxLeaves[], ex = raw[re]; If[ex =!= $Failed, AppendTo[cands, rsT + ex]]]];
  (* D: the logarithm families merged in the function field *)
  merged = Quiet[Internal`CPUTimeConstrained[ggMergeLogFamilies[f, re, x], presentTime[], $Failed]];
  If[merged =!= $Failed && merged =!= re && FreeQ[merged, Complex | $Failed | $Aborted],
    With[{j0 = Trager`Private`clImJumps[f, plain, x], j1 = Trager`Private`clImJumps[f, merged, x]},
      ggVerbose[1, "presentation: logarithm families merged in the function field (ggMergeLogFamilies)",
        "leaves" -> {LeafCount[re], LeafCount[merged]}, "imaginary-part jumps" -> {j0, j1}];
      If[IntegerQ[j0] && IntegerQ[j1] && j1 <= j0, AppendTo[cands, rsT + merged]]]];
  DeleteDuplicates[DeleteCases[cands, F]]];

(* ---- D: logarithm families merged in the function field ------------------- *)
(* For one radical y = R^(1/n) of f (R a polynomial): every summand c Log[u],  *)
(* and c ArcTanh[t] = c/2 Log[(1 + t)/(1 - t)], with c a rational number times *)
(* one constant of its family (Trager`Private`ratioGroups) and u in            *)
(* Q(x)[y] (Trager`Private`towerReduce, rational coefficients), is            *)
(*   (k/L) Sum e_i Log[u_i] = (k/L) Log[Prod u_i^e_i]  + 2 Pi I m,              *)
(* e_i integers.  The product is formed in Q[x][y]/(y^n - R) one factor at a  *)
(* time, the polynomial content of each product (and every denominator) moved  *)
(* into a pool of rational logarithms as it appears, so the element stays as   *)
(* small as the answer it reduces to; a negative power of a + b y (n = 2) is   *)
(* its conjugate a - b y over the rational a^2 - b^2 R, for n > 2 the factors   *)
(* of negative exponent are a second product.  A family of one summand, or     *)
(* one whose exponents exceed mergeMaxExponent[], is kept as it was.  The     *)
(* result is put through Trager`Private`canonicalLogands (square factors       *)
(* r h^2 found on a square-root curve, rational factors merged): unverified   *)
(* here, verified by the caller like every candidate.                         *)
mergeMaxExponent[] := 16;   (* the largest |e_i| a family is merged with *)

ggMergeLogFamilies::usage = "ggMergeLogFamilies[f, G, x] is the antiderivative G with each family of its logarithms and ArcTanh (coefficients rational multiples of one another, arguments in Q(x)[y], y the single radical of f) written as one logarithm of the product of its arguments, formed in the function field with the rational content split off, then canonical (Trager`Private`canonicalLogands); G when nothing merges. Not verified: a presentation candidate (Present.m, candidate D).";
ggMergeLogFamilies[f_, G_, x_Symbol] := Module[{td, s, n, Rr, ts, lg, rest = 0, groups, out = 0, merged = False, H},
  td = Trager`Private`towerData[f, x];
  If[td === None || Length[td[[3]]] =!= 1 || !PolynomialQ[td[[1, 1]], x], Return[G, Module]];
  {s, n, Rr} = {td[[3, 1]], td[[2, 1]], Expand[td[[1, 1]]]};
  ts = Trager`Private`presentTerms[G, x];
  lg = {};
  Do[Module[{lt = mergeLogTerm[t, x], w},
      w = If[lt === None, None, mergeElement[lt[[2]], td, s, n, x]];
      If[w === None, rest += t, AppendTo[lg, {lt[[1]], w}]]],
    {t, ts}];
  groups = Trager`Private`ratioGroups[lg];
  Do[If[Length[grp] === 1, out += grp[[1, 1]] mergeBack[grp[[1, 2]], s, n, Rr],
       With[{m = mergeGroup[grp, s, n, Rr, x]},
         If[m === None, out += Total[#[[1]] mergeBack[#[[2]], s, n, Rr] & /@ grp], merged = True; out += m]]],
    {grp, groups}];
  If[!merged, Return[G, Module]];
  H = rest + out;
  Quiet[Trager`Private`canonicalLogands[H, f, x, True &]]];

(* {c, u} for c Log[u] or c ArcTanh[t] (u = (1 + t)/(1 - t), c/2), c a real    *)
(* constant; None otherwise *)
mergeLogTerm[t_, x_Symbol] := Which[
  MatchQ[t, c_. Log[u_] /; FreeQ[c, x] && !FreeQ[u, x]],
    With[{c = Together[t/First[Cases[{t}, Log[_], {1, 2}]]], u = First[Cases[{t}, Log[u_] :> u, {1, 2}]]},
      If[FreeQ[c, Complex] && NumericQ[c], {c, u}, None]],
  MatchQ[t, c_. ArcTanh[u_] /; FreeQ[c, x] && !FreeQ[u, x]],
    With[{c = Together[t/First[Cases[{t}, ArcTanh[_], {1, 2}]]], a = First[Cases[{t}, ArcTanh[u_] :> u, {1, 2}]]},
      If[FreeQ[c, Complex] && NumericQ[c], {c/2, (1 + a)/(1 - a)}, None]],
  True, None];

(* the logand u as {num, den}: num a polynomial in x and the tower symbol s   *)
(* (degree < n in s), den in Q[x], rational coefficients; None otherwise     *)
mergeElement[u_, td_, s_Symbol, n_Integer, x_Symbol] := Module[{r = Quiet[Trager`Private`towerReduce[u, td]], t, num, den},
  If[r === $Failed || !FreeQ[r, Complex | Power[_, _Rational] | Root], Return[None, Module]];
  t = Together[r]; num = Expand[Numerator[t]]; den = Expand[Denominator[t]];
  If[!PolynomialQ[num, {x, s}] || !PolynomialQ[den, x] || !FreeQ[den, s] || num === 0, Return[None, Module]];
  {num, den}];

mergeBack[{num_, den_}, s_Symbol, n_Integer, Rr_] := Log[(num /. s -> Rr^(1/n))/den];

(* one family {{c_i, {num_i, den_i}}}: (k/L) (Log[pos] - Log[neg] + pool) *)
mergeGroup[grp_List, s_Symbol, n_Integer, Rr_, x_Symbol] := Module[
  {k = grp[[1, 1]], rs, L, es, pool = <||>, addPool, prim, mul, pos = 1, neg = 1, rel = s^n - Rr},
  rs = Together[#[[1]]/k] & /@ grp;
  If[!AllTrue[rs, MatchQ[#, _Integer | _Rational] &], Return[None, Module]];
  L = LCM @@ (Denominator /@ rs);
  es = L rs;
  If[Max[Abs[es]] > mergeMaxExponent[], Return[None, Module]];
  addPool[p_, e_] := Do[If[!FreeQ[fe[[1]], x],
      With[{q = Trager`Private`logFactorNormal[fe[[1]]]}, pool[q] = Lookup[pool, q, 0] + e fe[[2]]]],
    {fe, FactorSquareFreeList[p]}];
  (* the polynomial content of an element moved into the pool *)
  prim[p_, e_] := With[{g = If[FreeQ[p, s], p, PolynomialGCD @@ DeleteCases[CoefficientList[p, s], 0]]},
    If[FreeQ[g, x], p, addPool[g, e]; Expand[Together[p/g]]]];
  mul[a_, b_, e_] := prim[Expand[PolynomialRemainder[Expand[a b], rel, s]], e];
  Do[Module[{num = grp[[i, 2, 1]], den = grp[[i, 2, 2]], e = es[[i]]},
      addPool[den, -e];
      num = prim[num, e];
      If[e < 0 && n === 2,
        (* 1/(a + b s) = (a - b s)/(a^2 - b^2 R) *)
        addPool[Expand[Coefficient[num, s, 0]^2 - Coefficient[num, s, 1]^2 Rr], e];
        num = Expand[num /. s -> -s]; e = -e];
      Do[If[e > 0, pos = mul[pos, num, 1], neg = mul[neg, num, -1]], {Abs[e]}]],
    {i, Length[grp]}];
  (k/L) (Log[pos /. s -> Rr^(1/n)] - Log[neg /. s -> Rr^(1/n)] + Total[KeyValueMap[#2 Log[#1] &, pool]])];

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
