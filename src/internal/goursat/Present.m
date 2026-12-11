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
(*   1. explicitRootSum: a RootSum whose polynomial (or an irreducible factor    *)
(*      of it over Q) is a polynomial of degree <= 2 in #^k with numeric          *)
(*      coefficients -- linear and quadratic factors, binomials a #^n + b,       *)
(*      biquadratics, the trinomials a #^(2k) + b #^k + c -- is the explicit sum *)
(*      of its body over the roots, each root written rho^(1/k) (Cos[phi] +      *)
(*      I Sin[phi]) with rho > 0 and phi a rational multiple of Pi whose cosine  *)
(*      and sine evaluate to radicals.  Any other factor stays a RootSum; a     *)
(*      polynomial with a symbolic parameter is never expanded, since the signs  *)
(*      its roots' real and imaginary parts depend on are not known.            *)
(*   2. Trager`Private`realForm: every complex logarithm c Log[A + I B] as its   *)
(*      formal real part c1/2 Log[A^2 + B^2] - c2 ArcTan[B/A] (an antiderivative *)
(*      again, since the integrand is real: attempted only when it is free of  *)
(*      I).                                                                    *)
(*   3. Trager`Private`presentLogsRaw: logarithms with coefficients equal up to  *)
(*      sign combined, conjugate pairs Log[(A + r B)/(A - r B)] as ArcTanh,      *)
(*      half angles, arguments collected in the powers of the radical, ArcTanh  *)
(*      oriented to be real.                                                   *)
(* 4. collectCoefficients and tidyConstants: an irrational coefficient shared   *)
(*    by a family written once, constants denested (Sqrt[17 - 12 Sqrt[2]] is     *)
(*    3 - 2 Sqrt[2]).                                                          *)
(* The combination pass only sees the summands free of RootSum and the explicit *)
(* sums: a RootSum left as it was can carry a residue polynomial of degree 24   *)
(* with hundred-digit coefficients, on which it would run for minutes.  Every    *)
(* candidate is checked again by the package's own verifier (derivZeroQ: the    *)
(* formal derivative on y^n = R, decided by PossibleZeroQ, no numeric           *)
(* acceptance), and the original answer is kept when none verifies.  A          *)
(* candidate must be better (betterQ): fully real (no RootSum, no I) at most     *)
(* presentRealGrowth[] times larger (LeafCount), or with fewer RootSums and no  *)
(* new complex constant at most presentGrowth[] times larger, or else smaller.  *)
(* Integrate's stage runs the pass after the reduction's budget, under a CPU    *)
(* budget of its own (GoursatPresent, called from gg_run in                    *)
(* src/calculus/integrate.c): it can cost time, never an answer.               *)
(* ========================================================================== *)

presentQ[] := True;          (* False returns every answer as the reduction wrote it *)
presentTime[] := 3;          (* CPU seconds for building one candidate *)
presentVerifyTime[] := 10;   (* CPU seconds for verifying one candidate *)
presentMaxLeaves[] := 3000;  (* larger answers are returned as they are *)
presentGrowth[] := 2;        (* a real form may be this much larger than a RootSum *)
presentRootSumMaxDegree[] := 12;
presentExplicitGrowth[] := 5; (* the explicit sum over the roots, before the real form *)
presentRealGrowth[] := 3;    (* ... and a fully real elementary form (no RootSum, no I) *)
presentRootMaxLeaves[] := 30; (* the largest explicit root (LeafCount) *)
presentRawMaxLeaves[] := 1200; (* the largest candidate given to the combination pass *)

(* ---- explicit roots -------------------------------------------------------- *)

(* Is the exact number c real and of known sign?  {s, |c|} with s = 1 or -1, or *)
(* None.  c is real when it is free of I (radicals of positive rationals and of *)
(* expressions free of I are taken real only when N agrees: a radical of a     *)
(* negative number is complex).                                                *)
realSign[c_] := Module[{v},
  If[!NumericQ[c] || !FreeQ[c, Complex], Return[None]];
  v = Quiet[N[c, 30]];
  If[!NumberQ[v] || Im[v] != 0 || v == 0, Return[None]];
  If[v > 0, {1, c}, {-1, -c}]];

(* w as rho Exp[I Pi theta], rho > 0 exact real and theta in {0, 1, 1/2, -1/2}, *)
(* or None.                                                                    *)
polarForm[w_] := Module[{rs, is},
  rs = realSign[w];
  If[rs =!= None, Return[{rs[[2]], If[rs[[1]] === 1, 0, 1]}]];
  is = realSign[Together[w/I]];
  If[is =!= None, Return[{is[[2]], If[is[[1]] === 1, 1/2, -1/2]}]];
  None];

(* Cos[Pi a] + I Sin[Pi a] in radicals, or None when the evaluator leaves a     *)
(* trigonometric function.                                                     *)
unitRoot[a_] := Module[{c = Cos[Pi a], s = Sin[Pi a]},
  If[!FreeQ[{c, s}, Cos | Sin], None, c + I s]];

(* An exact constant written smaller: the least LeafCount among c, Simplify[c]  *)
(* (which denests Sqrt[17 - 12 Sqrt[2]] to 3 - 2 Sqrt[2]), RootReduce[c] when it *)
(* is free of Root objects, and PowerExpand[c] when every base raised to a      *)
(* fractional power is a positive real number (where PowerExpand is an         *)
(* identity: (1/(3 Sqrt[3]))^(1/3) = 1/Sqrt[3]).  Each is bounded in time; the  *)
(* answer they end up in is verified again.                                    *)
constTime[] := 0.5;
tidyConst[c_] := Module[{cands = {c}, try},
  If[AtomQ[c] || LeafCount[c] <= 4, Return[c]];
  try[e_] := With[{v = Quiet[Internal`CPUTimeConstrained[e, constTime[], $Failed]]},
    If[v =!= $Failed && NumericQ[v] && FreeQ[v, Root], AppendTo[cands, v]]];
  try[Simplify[c]];
  try[RootReduce[c]];
  If[AllTrue[Cases[{c}, Power[b_, _Rational] :> b, {0, Infinity}], MatchQ[realSign[#], {1, _}] &],
    try[PowerExpand[c]]];
  First[SortBy[cands, LeafCount]]];

(* every maximal constant subexpression of e tidied *)
tidyConstants[e_] := e /. c_ /; NumericQ[c] && !AtomQ[c] :> tidyConst[c];

(* the k distinct k-th roots of rho Exp[I Pi theta] *)
kthRoots[{rho_, theta_}, k_Integer] := Module[{us},
  us = Table[unitRoot[(theta + 2 j)/k], {j, 0, k - 1}];
  If[MemberQ[us, None], None, (tidyConst[rho^(1/k)] #) & /@ us]];

(* The roots of an irreducible factor p(z), numeric coefficients, when p is of   *)
(* degree <= 2 in z^k and the roots in z^k are real or purely imaginary (or a   *)
(* real quadratic factor): a list, or None.                                    *)
explicitRoots[p_, z_Symbol] := Module[{e, k, w, cl, d, ws, rs},
  e = Exponent[p, z];
  If[e < 1, Return[None]];
  If[e === 1, Return[{-Coefficient[p, z, 0]/Coefficient[p, z, 1]}]];
  k = GCD @@ (First /@ Select[Transpose[{Range[0, e], CoefficientList[p, z]}], #[[2]] =!= 0 &]);
  If[e/k > 2, Return[None]];
  cl = CoefficientList[p, z][[1 ;; -1 ;; k]];   (* p as a polynomial in w = z^k *)
  ws = If[Length[cl] === 2, {-cl[[1]]/cl[[2]]},
    d = Together[cl[[2]]^2 - 4 cl[[1]] cl[[3]]];
    With[{sd = realSign[d]},
      Which[
        sd === None, Return[None],
        sd[[1]] === 1, {(-cl[[2]] + Sqrt[d])/(2 cl[[3]]), (-cl[[2]] - Sqrt[d])/(2 cl[[3]])},
        True, {(-cl[[2]] + I Sqrt[sd[[2]]])/(2 cl[[3]]), (-cl[[2]] - I Sqrt[sd[[2]]])/(2 cl[[3]])}]]];
  rs = If[k === 1, tidyConst /@ ws,
    If[MemberQ[polarForm /@ ws, None], Return[None]];
    Join @@ (kthRoots[polarForm[#], k] & /@ ws)];
  (* a root that stays a large nested radical (the roots in z^k of a           *)
  (* trinomial with large coefficients) makes every logand and coefficient of   *)
  (* the family large, and the combination pass slow: left as a RootSum         *)
  If[!FreeQ[rs, None] || Max[LeafCount /@ rs] > presentRootMaxLeaves[], None, rs]];
kthRoots[None, _] := None;

(* RootSum[q, body] with every expandable factor of q over Q expanded, the rest *)
(* left as RootSums; the RootSum itself when nothing expands.                   *)
explicitRootSum[rs : RootSum[q_, body_]] := Module[{z = Unique["z"], p, fl, done = 0, keep = 1, rts},
  p = q[z];
  If[!PolynomialQ[p, z] || !AllTrue[CoefficientList[p, z], NumericQ] ||
     Exponent[p, z] > presentRootSumMaxDegree[], Return[rs]];
  fl = If[FreeQ[p, Complex | Power[_, _Rational]],
         Select[FactorList[p], !FreeQ[#[[1]], z] &], {{p, 1}}];
  Do[rts = explicitRoots[fac[[1]], z];
     If[rts =!= None, rts = fac[[2]] Total[body /@ rts]];
     (* the family of this factor alone, kept when its explicit sum is many   *)
     (* times larger than the RootSum it replaces                              *)
     If[rts === None || LeafCount[rts] > presentExplicitGrowth[] LeafCount[RootSum[Function @@ {fac[[1]] /. z -> #1}, body]],
       keep = keep fac[[1]]^fac[[2]], done += rts],
     {fac, fl}];
  If[done === 0, rs,
    done + If[FreeQ[keep, z], 0, With[{kq = Function @@ {keep /. z -> #1}}, RootSum[kq, body]]]]];

(* ---- the pass ------------------------------------------------------------- *)

rootSumCount[e_] := Count[e, _RootSum, {0, Infinity}];

(* {number of RootSums, complex constants, LeafCount}: smaller is better, with  *)
(* the growth rule of the file header applied by betterQ.                       *)
betterQ[new_, old_] := Module[{rn = rootSumCount[new], ro = rootSumCount[old],
                               cn = !FreeQ[new, Complex], co = !FreeQ[old, Complex]},
  Which[
    cn && !co, False,
    rn === 0 && !cn && (ro > 0 || co), LeafCount[new] <= presentRealGrowth[] LeafCount[old],
    rn < ro || (co && !cn), LeafCount[new] <= presentGrowth[] LeafCount[old],
    rn > ro, False,
    True, LeafCount[new] < LeafCount[old]]];

(* The transcendental summands c_i h_i[a_i] (h = Log, ArcTan, ArcTanh; c_i free *)
(* of x) whose coefficients are rational multiples of one another, written     *)
(* c (r_1 h_1[a_1] + r_2 h_2[a_2] + ...): the irrational constant once (an     *)
(* explicit family repeats it in every member).  The same expression.          *)
collectCoefficients[e_, x_Symbol] := Module[{ts, groups = {}, rest = 0, pos, ha, c},
  ts = Trager`Private`presentTerms[e, x];
  Do[ha = Cases[{t}, (Log | ArcTan | ArcTanh)[a_] /; !FreeQ[a, x], {2}];
     If[Length[ha] =!= 1, rest += t; Continue[]];
     c = Together[t/ha[[1]]];
     If[!FreeQ[c, x], rest += t; Continue[]];
     pos = SelectFirst[Range[Length[groups]], MatchQ[Together[c/groups[[#, 1]]], _Integer | _Rational] &, 0];
     If[pos === 0, AppendTo[groups, {c, {{c, ha[[1]]}}}],
       groups[[pos, 2]] = Append[groups[[pos, 2]], {c, ha[[1]]}]],
     {t, ts}];
  rest + Total[Function[g, If[Length[g[[2]]] === 1 || MatchQ[g[[1]], _Integer | _Rational],
      Total[#[[1]] #[[2]] & /@ g[[2]]],
      g[[1]] Total[Together[#[[1]]/g[[1]]] #[[2]] & /@ g[[2]]]]] /@ groups]];

(* The candidates, each built under its own time budget.  The answer is split *)
(* into the summands with a RootSum and the rest; the combination pass only    *)
(* ever sees the rest and the explicit sums (never a RootSum left as it was,   *)
(* whose large residue polynomial would cost it minutes):                      *)
(*   A. the expandable RootSums expanded, the rest and the explicit sums put    *)
(*      in real form and combined, the other RootSums kept as they were;        *)
(*   B. the rest combined, every RootSum kept.                                 *)
presentCandidates[f_, F_, x_Symbol] := Module[{gens, ts, rsT, plain, ex, left, cands = {}, raw, real},
  gens = Trager`Private`radicalGenerators[f, x];
  raw[e_] := If[LeafCount[e] > presentRawMaxLeaves[], $Failed, Quiet[Internal`CPUTimeConstrained[
    Block[{Trager`Private`tragerParams = {}},
      tidyConstants[collectCoefficients[Trager`Private`presentLogsRaw[e, gens, x], x]]], presentTime[], $Failed]]];
  real[e_] := Quiet[Internal`CPUTimeConstrained[
    Block[{Trager`Private`tragerParams = {}}, Trager`Private`realForm[e, x]], presentTime[], $Failed]];
  ts = Trager`Private`presentTerms[F, x];
  rsT = Total[Select[ts, !FreeQ[#, RootSum] &]];
  plain = Total[Select[ts, FreeQ[#, RootSum] &]];
  If[rsT =!= 0,
    ex = Quiet[Internal`CPUTimeConstrained[rsT /. r_RootSum :> explicitRootSum[r], presentTime[], $Failed]];
    If[ex =!= $Failed && ex =!= rsT,
      ts = Trager`Private`presentTerms[ex, x];
      left = Total[Select[ts, !FreeQ[#, RootSum] &]];
      ex = real[plain + Total[Select[ts, FreeQ[#, RootSum] &]]];
      If[ex =!= $Failed, ex = raw[ex]];
      If[ex =!= $Failed, AppendTo[cands, left + ex]]]];
  If[!FreeQ[plain, Log | ArcTan | ArcTanh],
    ex = raw[plain];
    If[ex =!= $Failed, AppendTo[cands, rsT + ex]]];
  DeleteCases[cands, F]];

ggPresent::usage = "ggPresent[f, F, x, verify] is the verified antiderivative F of f presented as FriCAS and a hand calculation write it (see Present.m): small RootSums as explicit real ArcTan, ArcTanh and Log terms, logarithms combined, conjugate pairs as ArcTanh; verify[G] must be True for a candidate G to replace F. F itself when no candidate is better and verifies.";
ggPresent[f_, F_, x_Symbol, verify_] := Module[{cands},
  If[!TrueQ[presentQ[]] || !FreeQ[f, Complex] || FreeQ[F, Log | RootSum | ArcTan | ArcTanh] || LeafCount[F] > presentMaxLeaves[] ||
     !TrueQ[LoadModule["trager/Trager.m"]] || !TrueQ[Trager`Private`tragerOption["LogPresentation"]],
    Return[F]];
  cands = SortBy[Select[presentCandidates[f, F, x], betterQ[#, F] &], {rootSumCount[#], LeafCount[#]} &];
  Do[If[TrueQ[Quiet[Internal`CPUTimeConstrained[verify[G], presentVerifyTime[], False]]], Return[G, Module]],
     {G, cands}];
  F];
