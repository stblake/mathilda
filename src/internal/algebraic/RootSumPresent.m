(* ::Package:: *)

(* ========================================================================== *)
(* RootSumPresent.m -- small RootSums of a verified antiderivative written as  *)
(*                     explicit real ArcTan / ArcTanh / Log terms.            *)
(*                                                                            *)
(* Shared by GeneralisedGoursat's presentation pass (goursat/Present.m) and   *)
(* the radical engine's (trager/LogToArcTan.m, presentLogs).  Both integrators *)
(* write the logarithmic part as RootSums over residue polynomials,            *)
(* RootSum[q, c(#) Log[u - #] &], whatever the degree of q and whether or not  *)
(* its roots are real.  With c = 12^(1/4) and u = Sqrt[x^3 + 3 x]/x,           *)
(*   RootSum[#^4 - 12 &, # Log[u - #]/24 &]                                    *)
(*     = c/24 (Log[u - c] - Log[u + c]) + I c/24 (Log[u - I c] - Log[u + I c])  *)
(*     = c/12 (ArcTan[c/u] - ArcTanh[c/u])  + const.                           *)
(*                                                                            *)
(* PresentRootSums[f, F, x, verify] does that in four steps, the middle two    *)
(* being the radical engine's presentation pass, called rather than duplicated: *)
(*   1. explicitRootSum: a RootSum whose polynomial (or an irreducible factor    *)
(*      of it) is of degree <= 2 in #^k is the explicit sum of its body over    *)
(*      the roots.                                                             *)
(*        Numeric coefficients: linear and quadratic factors, binomials         *)
(*        a #^n + b, biquadratics, the trinomials a #^(2k) + b #^k + c; each    *)
(*        root written rho^(1/k) (Cos[phi] + I Sin[phi]) with rho > 0 and phi a *)
(*        rational multiple of Pi whose cosine and sine are radicals (half     *)
(*        angles: Cos[Pi/8] = Sqrt[2 + Sqrt[2]]/2).                            *)
(*        Symbolic parameters (Q(params) coefficients): only binomials          *)
(*        #^k - C and quadratics.  The k roots of #^k = C are c zeta^j for ANY  *)
(*        c with c^k = C, so {C^(1/k) zeta^j} is the root set for every value   *)
(*        of the parameters -- no sign of C is assumed and there is no case    *)
(*        split (for even k, (-C)^(1/k) times the k-th roots of -1 is a second  *)
(*        spelling).  A biquadratic or trinomial over Q(params) needs the sign *)
(*        of its discriminant and is left as it is.                            *)
(*      The radical rho^(1/k) (or C^(1/k)) is first a FORMAL symbol s, with     *)
(*      s^d = rho^(d/k) for the least such d with a rational right-hand side    *)
(*      ((1/16)^(1/8): s^2 = 1/2): the real form and the combination pass see   *)
(*      one real atom, every power of s is reduced, and the logands stay       *)
(*      polynomial in s rather than in nested radicals.  s is written back at   *)
(*      the end, as C^(1/k) or N^(1/k)/D^(1/k) for C = N/D (both are k-th roots  *)
(*      of C; the verifier decides), and the constants are tidied.  A radical  *)
(*      that denests (Sqrt[17 - 12 Sqrt[2]] = 3 - 2 Sqrt[2]) is written out at  *)
(*      once.  The v0.7061 pass (numeric radicals written out from the start)  *)
(*      runs first; the formal one only when it gives no fully real form.     *)
(*   2. Trager`Private`realForm: every complex logarithm c Log[A + I B] as its   *)
(*      formal real part c1/2 Log[A^2 + B^2] - c2 ArcTan[B/A], every radical   *)
(*      (C^(1/k) included) an independent real atom.  An antiderivative again: *)
(*      I -> -I is an automorphism of Q(i)(params, x, radicals) fixing the      *)
(*      integrand (attempted only when the integrand is free of I).           *)
(*   3. Trager`Private`presentLogsRaw: logarithms with coefficients equal up to  *)
(*      sign combined, conjugate pairs as ArcTanh, half angles, arguments       *)
(*      collected in the powers of the radical, ArcTanh oriented to be real.    *)
(*   4. CollectCoefficients and TidyConstants: a coefficient shared by a family *)
(*      written once (up to rational multiples, or up to rational functions of *)
(*      the parameters), equal functions merged, numeric constants denested   *)
(*      and the numeric factors of each product tidied as one constant.       *)
(* Every candidate is checked by the caller's verifier (verify[G]: the formal  *)
(* derivative minus the integrand, decided by PossibleZeroQ with the parameters *)
(* generic, no numeric acceptance), and F is kept when none verifies.  A       *)
(* candidate must also be better (BetterQ): fully real (no RootSum, no I) at    *)
(* most realGrowth[] times larger (LeafCount; d/2 + 1 times for a family of    *)
(* degree d >= 8), or with fewer RootSums and no new complex constant at most  *)
(* growth[] times larger, or else smaller.  The candidates are built under     *)
(* buildTime[] per step and totalTime[] in all, those found kept on expiry.    *)
(* The combination pass only sees the summands free of RootSum and the explicit *)
(* sums: a RootSum left as it was can carry a residue polynomial of degree 24   *)
(* with hundred-digit coefficients, on which it would run for minutes.         *)
(* ========================================================================== *)

BeginPackage["RootSumPresent`", {"Mathilda`"}];

PresentRootSums::usage = "PresentRootSums[f, F, x, verify] is the antiderivative F of f with its small RootSums (polynomials of degree <= 2 in #^k over Q; binomials #^k - C and quadratics over Q(params)) written as explicit real ArcTan, ArcTanh and Log terms (RootSumPresent.m), logarithms combined and conjugate pairs as ArcTanh: the best candidate (BetterQ) for which verify[G] is True, else F.";
RootSumCandidates::usage = "RootSumCandidates[f, F, x] is the list of the unverified candidates of PresentRootSums: the expandable RootSums of F expanded (each spelling of the parametric roots), the result in real form and combined; the other RootSums kept as they were.";
ExplicitRootSum::usage = "ExplicitRootSum[RootSum[q, body], v] is the explicit sum of body over the roots of every factor of q of degree <= 2 in #^k (numeric coefficients; binomials and quadratics over Q(params)), the other factors left as a RootSum; v (1, 2, ...) picks the spelling of a parametric root, $Failed when there is no such spelling.";
ExplicitRoots::usage = "ExplicitRoots[p, z, v] is the list of the roots of the polynomial p in z, written in radicals (see RootSumPresent.m), or None.  v picks among the equivalent spellings of the roots of a parametric binomial z^k = C (1: C^(1/k) times the k-th roots of 1; 2, k even: (-C)^(1/k) times the k-th roots of -1); $Failed when there is no spelling v.";
BetterQ::usage = "BetterQ[new, old] is True when the presentation new is preferred to old: fully real at most realGrowth[] times larger, or d/2 + 1 times for a RootSum of degree d >= 8 in old, fewer RootSums and no new complex constant at most growth[] times larger, or else smaller (LeafCount).";
CollectCoefficients::usage = "CollectCoefficients[e, x] writes the transcendental summands of e whose coefficients are rational multiples of one another with the common constant once.";
TidyConstants::usage = "TidyConstants[e] is e with every maximal numeric subexpression written as the smallest of itself, its Simplify, its RootReduce and (positive bases) its PowerExpand.";
BoundedCandidates::usage = "BoundedCandidates[f, F, x, t] is RootSumCandidates[f, F, x] under t CPU seconds and maxMemory[] bytes; on expiry, the candidates built so far.";
RootSumCount::usage = "RootSumCount[e] is the number of RootSums in e.";

Begin["`Private`"];

buildTime[] := 3;           (* CPU seconds for one step of building one candidate *)
totalTime[] := 5;           (* CPU seconds for building all the candidates *)
verifyTime[] := 10;         (* CPU seconds for verifying one candidate *)
maxDegree[] := 12;          (* RootSum polynomials above this degree are left alone *)
explicitGrowth[] := 5;      (* per root: the explicit sum over the roots, before the real form *)
growth[] := 2;
realGrowth[] := 3;
rootMaxLeaves[] := 30;      (* the largest explicit root (LeafCount) *)
rawMaxLeaves[] := 5000;     (* the largest candidate given to the combination pass (its symbols, the formal radicals, keep it polynomial) *)
spellings[] := 2;           (* the spellings of a parametric root tried *)
maxFormal[] := 4;           (* the most formal radicals in one candidate *)
maxMemory[] := 10^9;        (* bytes the candidates may allocate *)
(* Numeric radical roots written out (the v0.7061 pass), then as formal        *)
(* symbols (a real atom s, s^d = rho^(d/k), its powers reduced: the logands     *)
(* stay polynomial in s and small).  A parametric root is always formal.  (Pairing each  *)
(* root r with -r first -- c(r) Log[P(r)/P(-r)] as 2 c(r) ArcTanh of the odd    *)
(* over the even part of P -- was measured and dropped: on the binomials         *)
(* #^4 + 1 and #^8 + 1/16 and the parametric #^4 = (b - a)/b it gave answers     *)
(* 35-45% larger or none, the combination pass pairing the conjugates itself.)  *)
modes[] := {False, True};

(* ---- explicit roots -------------------------------------------------------- *)

(* Is the exact number c real and of known sign?  {s, |c|} with s = 1 or -1, or *)
(* None.  c is real when it is free of I and N agrees: a radical of a negative  *)
(* number is complex.                                                          *)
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

(* Cos[Pi a] + I Sin[Pi a] in radicals, or None.  Where the evaluator leaves a  *)
(* trigonometric function (a = 1/8, 3/16, ...), the half-angle formulas         *)
(* |cos t| = Sqrt[(1 + cos 2t)/2], |sin t| = Sqrt[(1 - cos 2t)/2] from cos 2t   *)
(* in radicals, the signs read off N (exact: a nonzero real number).            *)
unitRoot[a_] := Module[{c = cosPi[a], s = sinPi[a]},
  If[c === None || s === None, None, c + I s]];
cosPi[a_] := Module[{c = Cos[Pi a], c2},
  If[FreeQ[c, Cos | Sin], Return[c]];
  If[!EvenQ[Denominator[a]] || Denominator[a] > 32, Return[None]];
  c2 = cosPi[2 a];
  If[c2 === None, None, Sign[N[Cos[Pi a]]] Sqrt[(1 + c2)/2]]];
sinPi[a_] := Module[{s = Sin[Pi a], c2},
  If[FreeQ[s, Cos | Sin], Return[s]];
  If[!EvenQ[Denominator[a]] || Denominator[a] > 32, Return[None]];
  c2 = cosPi[2 a];
  If[c2 === None, None, Sign[N[Sin[Pi a]]] Sqrt[(1 - c2)/2]]];

(* An exact constant written smaller: the least LeafCount among c, Simplify[c]  *)
(* (which denests Sqrt[17 - 12 Sqrt[2]] to 3 - 2 Sqrt[2]), RootReduce[c] when it *)
(* is free of Root objects, and PowerExpand[c] when every base raised to a      *)
(* fractional power is a positive real number (where PowerExpand is an         *)
(* identity: (1/(3 Sqrt[3]))^(1/3) = 1/Sqrt[3]).  Each is bounded in time; the  *)
(* answer they end up in is verified again.  A constant with a symbolic        *)
(* parameter is returned as it is.                                             *)
constTime[] := 0.5;
(* memoised per TidyConstants call: a family repeats its constants *)
$tidyMemo = None;
tidyConst[c_] := Which[
  AtomQ[c] || LeafCount[c] <= 4 || !NumericQ[c], c,
  AssociationQ[$tidyMemo], With[{m = Lookup[$tidyMemo, Key[c], None]},
    If[m =!= None, m, With[{v = tidyConst1[c]}, $tidyMemo[c] = v; v]]],
  True, tidyConst1[c]];
tidyConst1[c_] := Module[{cands = {c}, try},
  try[e_] := With[{v = Quiet[Internal`CPUTimeConstrained[e, constTime[], $Failed]]},
    If[v =!= $Failed && NumericQ[v] && FreeQ[v, Root], AppendTo[cands, v]]];
  try[Simplify[c]];
  try[RootReduce[c]];
  If[AllTrue[Cases[{c}, Power[b_, _Rational] :> b, {0, Infinity}], MatchQ[realSign[#], {1, _}] &],
    try[PowerExpand[c]]];
  (* a real c of known sign as s Sqrt[c^2], c^2 simplified: Sqrt[2]/Sqrt[2 +   *)
  (* Sqrt[2]] is Sqrt[2 - Sqrt[2]] (the principal root of a positive number)  *)
  With[{rs = realSign[c]}, If[rs =!= None && !FreeQ[c, Power[_, _Rational]],
    With[{c2 = Quiet[Internal`CPUTimeConstrained[First[SortBy[{Simplify[c^2], RootReduce[c^2]}, LeafCount]], constTime[], $Failed]]},
      (* never deeper than c: Sqrt[1/(24 Sqrt[3])] is no tidier than 12^(1/4)/12 *)
      If[c2 =!= $Failed && FreeQ[c2, Root] && MatchQ[realSign[c2], {1, _}] && Depth[Sqrt[c2]] <= Depth[c],
        try[rs[[1]] Sqrt[c2]]]]]];
  (* ties to the shallower form: 1/(2 Sqrt[2] 3^(3/4)), not Sqrt[1/(24 Sqrt[3])] *)
  First[SortBy[cands, {LeafCount[#], Depth[#]} &]]];

TidyConstants[e_] := Block[{$tidyMemo = If[AssociationQ[$tidyMemo], $tidyMemo, <||>]},
  (* to a fixed point (at most three rounds): a tidied product can expose a    *)
  (* constant the round before could not see                                  *)
  FixedPoint[tidySubexpressions[tidyProducts[tidySubexpressions[#]]] &, e, 3]];
(* a RootSum is left alone: a delayed right-hand side stays unevaluated in its  *)
(* held body                                                                   *)
tidySubexpressions[e_] := e /. {r_RootSum :> r, c_ /; NumericQ[c] && !AtomQ[c] :> tidyConst[c]};

(* the numeric factors of every product (a coefficient, or a numerator over a  *)
(* denominator: Sqrt[2] x y/(Sqrt[2 - Sqrt[2]] w)) tidied as ONE constant, so   *)
(* that radicals spread over a quotient can cancel; RootSums left alone        *)
tidyProducts[r_RootSum] := r;
tidyProducts[e_Times] := Module[{args, num, rest},
  (* the factors of a denominator (Power[Times[...], -1]) are factors too *)
  args = tidyProducts /@ Flatten[(List @@ e) /. Power[t_Times, n_Integer] :> ((#^n) & /@ List @@ t)];
  num = Select[args, NumericQ]; rest = Select[args, !NumericQ[#] &];
  If[Length[num] < 2, Times @@ args,
    With[{p = Times @@ num, t = tidyConst[Times @@ num]},
      (* only a strictly smaller constant replaces the factors as written *)
      If[LeafCount[t] < LeafCount[p], t Times @@ rest, Times @@ args]]]];
(* a sum whose terms share a numeric factor up to rational multiples: the      *)
(* factor once (Sqrt[2 + Sqrt[2]] x^2 + Sqrt[2 + Sqrt[2]] w)                   *)
tidyProducts[e_Plus] := Module[{ts = tidyProducts /@ (List @@ e), k},
  k = numericPart[First[ts]];
  If[k === 1 || rationalQ[k] || !AllTrue[ts, rationalQ[Together[numericPart[#]/k]] &], Plus @@ ts,
    With[{old = Plus @@ ts, new = k (Plus @@ (Together[numericPart[#]/k] (#/numericPart[#]) & /@ ts))},
      If[LeafCount[new] < LeafCount[old], new, old]]]];
numericPart[t_] := If[NumericQ[t], t, If[Head[t] === Times, Times @@ Select[List @@ t, NumericQ], 1]];
tidyProducts[e_?AtomQ] := e;
tidyProducts[e_] := tidyProducts /@ e;

(* the k distinct k-th roots of rho Exp[I Pi theta] *)
kthRoots[{rho_, theta_}, k_Integer] := Module[{us},
  us = Table[unitRoot[(theta + 2 j)/k], {j, 0, k - 1}];
  If[MemberQ[us, None], None,
    With[{c = If[ListQ[$radicals] && TrueQ[$formal], formalRoot[rho, k], tidyConst[rho^(1/k)]]}, (c #) & /@ us]]];
(* rho^(1/k), rho > 0, as a formal radical of the least index: s^d = rho^(d/k)  *)
(* for the least d | k with rho^(d/k) rational ((1/16)^(1/8) is s, s^2 = 1/2)  *)
(* A radical that denests (Sqrt[17 - 12 Sqrt[2]] = 3 - 2 Sqrt[2]) is written   *)
(* out instead: the combination pass needs to see it.                          *)
formalRoot[rho_, k_Integer] := Module[{d = SelectFirst[Divisors[k], rationalQ[rho^(#/k)] &, k], t},
  t = tidyConst[rho^(1/k)];
  Which[d === 1, rho^(1/k),
        LeafCount[t] < LeafCount[rho^(1/k)], t,
        d === k, formalRadical[rho, k], True, formalRadical[rho^(d/k), d]]];
rationalQ[c_] := MatchQ[c, _Integer | _Rational];
kthRoots[None, _] := None;

(* the parameters' numerical stand-ins never enter: a coefficient is numeric or *)
(* a rational function of symbols other than z                                 *)
paramCoefficientQ[c_, z_] := FreeQ[c, z] && !NumericQ[c] && FreeQ[c, Power[_, _Rational] | Complex | Root];

(* The roots of the irreducible factor p(z) over Q(params): binomials z^k - C  *)
(* and quadratics, in ONE formal radical, spelling v (see ExplicitRoots).  The  *)
(* radical is a fresh symbol s, recorded in $radicals as {s, B, k} (s^k = B),   *)
(* so that the real form and the combination pass see one real atom, whose     *)
(* powers are reduced and which is written back as a radical at the end        *)
(* (backSubstitute).  Outside RootSumCandidates (no $radicals list) the radical *)
(* is written directly.                                                        *)
$radicals = None;
formalRadical[B_, k_Integer] := If[ListQ[$radicals],
  With[{s = Unique["RootSumPresent`Private`rs"]}, AppendTo[$radicals, {s, B, k}]; s],
  B^(1/k)];
paramRoots[p_, z_Symbol, v_Integer] := Module[{e, cl, nz, C, k, us, base, d},
  e = Exponent[p, z];
  cl = CoefficientList[p, z];
  nz = Flatten[Position[cl, c_ /; c =!= 0, {1}, Heads -> False]] - 1;
  Which[
    e === 1, If[v === 1, {Together[-cl[[1]]/cl[[2]]]}, $Failed],
    Length[nz] === 2 && nz[[1]] === 0,      (* binomial c_k z^k + c_0 *)
      k = e;
      C = Together[-cl[[1]]/cl[[k + 1]]];
      Which[
        v === 1, us = Table[unitRoot[2 j/k], {j, 0, k - 1}]; base = C,
        v === 2 && EvenQ[k], us = Table[unitRoot[(1 + 2 j)/k], {j, 0, k - 1}]; base = Together[-C],
        True, Return[$Failed, Module]];
      If[MemberQ[us, None], Return[None, Module]];
      With[{c = formalRadical[base, k]}, (c #) & /@ us],
    e === 2,                                  (* a quadratic: the discriminant *)
      If[v =!= 1, Return[$Failed, Module]];
      d = Together[cl[[2]]^2 - 4 cl[[1]] cl[[3]]];
      With[{sd = formalRadical[d, 2]}, {(-cl[[2]] + sd)/(2 cl[[3]]), (-cl[[2]] - sd)/(2 cl[[3]])}],
    True, None]];

(* The formal radicals s of e (s^k = B, $radicals) reduced to exponents         *)
(* 0 .. k-1, the coefficients of the transcendental terms collected over Q of   *)
(* the parameters, then s written back as a radical: B^(1/k), and              *)
(* N^(1/k)/D^(1/k) for B = N/D (both satisfy s^k = B, so both give the same    *)
(* root set; the verifier decides).  A list of spellings.                      *)
reduceRadicals[e_, {}] := e;
reduceRadicals[e_, rads_List] := Module[{red},
  red[ex_] := Fold[Function[{y, r},
    y //. r[[1]]^m_Integer /; m >= r[[3]] || m < 0 :> r[[1]]^Mod[m, r[[3]]] r[[2]]^Quotient[m, r[[3]]]], ex, rads];
  (* the arguments of the transcendental functions expanded first, so that  *)
  (* every power of a radical is visible                                     *)
  red[e /. {r_RootSum :> r, (h : Log | ArcTan | ArcTanh)[a_] :> h[Together[red[Expand[Numerator[Together[a]]]]/red[Expand[Denominator[Together[a]]]]]]}]];
backSubstitute[e_, rads_List] := Module[{one, two},
  one = e /. ({#[[1]] -> #[[2]]^(1/#[[3]])} & /@ rads // Flatten);
  two = e /. ({#[[1]] -> Numerator[#[[2]]]^(1/#[[3]])/Denominator[#[[2]]]^(1/#[[3]])} & /@ rads // Flatten);
  DeleteDuplicates[{one, two}]];

(* The roots of an irreducible factor p(z), numeric coefficients, when p is of   *)
(* degree <= 2 in z^k and the roots in z^k are real or purely imaginary (or a   *)
(* real quadratic factor): a list, or None.  With symbolic parameters see      *)
(* paramRoots.                                                                 *)
ExplicitRoots[p_, z_Symbol] := ExplicitRoots[p, z, 1];
ExplicitRoots[p_, z_Symbol, v_Integer] := Module[{e, k, cl, d, ws, rs},
  e = Exponent[p, z];
  If[e < 1, Return[None]];
  If[!AllTrue[CoefficientList[p, z], NumericQ], Return[paramRoots[p, z, v]]];
  If[v =!= 1, Return[$Failed]];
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
    With[{kr = kthRoots[polarForm[#], k] & /@ ws}, If[MemberQ[kr, None], Return[None], Join @@ kr]]];
  (* a root that stays a large nested radical (the roots in z^k of a           *)
  (* trinomial with large coefficients) makes every logand and coefficient of   *)
  (* the family large, and the combination pass slow: left as a RootSum         *)
  (* (with formal radicals, rootMaxLeaves[] bounds the constant beside them)   *)
  If[!FreeQ[rs, None] || Max[LeafCount /@ rs] > If[ListQ[$radicals], 2, 1] rootMaxLeaves[], None, rs]];

$formal = False;  (* set by RootSumCandidates: a numeric radical root as a formal symbol, or written out *)

(* RootSum[q, body] with every expandable factor of q expanded, the rest left   *)
(* as RootSums; the RootSum itself when nothing expands; $Failed when the      *)
(* spelling v does not exist for any factor.                                   *)
ExplicitRootSum[rs_RootSum] := ExplicitRootSum[rs, 1];
ExplicitRootSum[rs : RootSum[q_, body_], v_Integer] := Module[{z = Unique["z"], p, fl, done = 0, keep = 1, rts, param, seen = False},
  p = q[z];
  If[!PolynomialQ[p, z] || Exponent[p, z] > maxDegree[], Return[If[v === 1, rs, $Failed]]];
  param = !AllTrue[CoefficientList[p, z], NumericQ];
  If[param && !AllTrue[CoefficientList[p, z], NumericQ[#] || paramCoefficientQ[#, z] &], Return[If[v === 1, rs, $Failed]]];
  If[!param && v =!= 1, Return[$Failed]];
  fl = Which[
    param, Select[FactorList[Numerator[Together[p]]], !FreeQ[#[[1]], z] &],
    FreeQ[p, Complex | Power[_, _Rational]], Select[FactorList[p], !FreeQ[#[[1]], z] &],
    True, {{p, 1}}];
  Do[rts = ExplicitRoots[fac[[1]], z, v];
     (* a factor without spelling v takes its first spelling *)
     If[rts === $Failed, rts = If[v === 1, None, ExplicitRoots[fac[[1]], z, 1]], If[v > 1, seen = True]];
     rts = If[ListQ[rts], fac[[2]] Total[body /@ rts], None];
     (* the family of this factor alone, kept when its explicit sum is many   *)
     (* times larger than the RootSum it replaces                              *)
     If[rts === None ||
        LeafCount[rts] > explicitGrowth[] Exponent[fac[[1]], z] LeafCount[RootSum[Function @@ {fac[[1]] /. z -> #1}, body]],
       keep = keep fac[[1]]^fac[[2]], done += rts],
     {fac, fl}];
  Which[
    v =!= 1 && !seen, $Failed,
    done === 0, rs,
    True, done + If[FreeQ[keep, z], 0, With[{kq = Function @@ {keep /. z -> #1}}, RootSum[kq, body]]]]];

(* ---- ranking ---------------------------------------------------------------- *)

RootSumCount[e_] := Count[e, _RootSum, {0, Infinity}];

(* the largest degree of a RootSum polynomial of e: a fully real form of a     *)
(* family of degree d has about d/2 terms, each about the size of the body,    *)
(* with its constants beside them: d/2 + 1 times the RootSum for d >= 8        *)
(* (realGrowth[] below, where it is the larger)                               *)
realLimit[old_] := With[{d = rootSumDegree[old]}, If[d >= 8, d/2 + 1, realGrowth[]]];
rootSumDegree[e_] := Max[0, Cases[e, RootSum[q_, _] :> With[{z = Unique["dz"]}, Exponent[q[z], z]], {0, Infinity}]];

BetterQ[new_, old_] := Module[{rn = RootSumCount[new], ro = RootSumCount[old],
                               cn = !FreeQ[new, Complex], co = !FreeQ[old, Complex]},
  Which[
    cn && !co, False,
    rn === 0 && !cn && (ro > 0 || co), LeafCount[new] <= realLimit[old] LeafCount[old],
    rn < ro || (co && !cn), LeafCount[new] <= growth[] LeafCount[old],
    rn > ro, False,
    True, LeafCount[new] < LeafCount[old]]];

(* The transcendental summands c_i h_i[a_i] (h = Log, ArcTan, ArcTanh; c_i free *)
(* of x) whose coefficients are rational multiples of one another, written     *)
(* c (r_1 h_1[a_1] + r_2 h_2[a_2] + ...).  The same expression.               *)
CollectCoefficients[e_, x_Symbol] := Module[{ts, groups = {}, rest = 0, pos, ha, c},
  ts = Trager`Private`presentTerms[e, x];
  Do[ha = Cases[{t}, (Log | ArcTan | ArcTanh)[a_] /; !FreeQ[a, x], {2}];
     If[Length[ha] =!= 1, rest += t; Continue[]];
     c = Together[t/ha[[1]]];
     If[!FreeQ[c, x], rest += t; Continue[]];
     pos = SelectFirst[Range[Length[groups]], ratioQ[Together[c/groups[[#, 1]]]] &, 0];
     If[pos === 0, AppendTo[groups, {c, {{c, ha[[1]]}}}],
       groups[[pos, 2]] = Append[groups[[pos, 2]], {c, ha[[1]]}]],
     {t, ts}];
  (* equal functions within a family merged: their coefficients summed *)
  groups = {#[[1]], DeleteCases[{Together[Total[#[[All, 1]]]], #[[1, 2]]} & /@ GatherBy[#[[2]], Last], {0, _}]} & /@ groups;
  groups = DeleteCases[groups, {_, {}}];
  rest + Total[Function[g, If[Length[g[[2]]] === 1 || MatchQ[g[[1]], _Integer | _Rational],
      Total[#[[1]] #[[2]] & /@ g[[2]]],
      With[{k = commonFactor[g[[2, All, 1]]]}, k Total[Factor[Together[#[[1]]/k]] #[[2]] & /@ g[[2]]]]]] /@ groups]];

(* Two coefficients of one family: their ratio is rational, or a rational      *)
(* function of the parameters free of every radical and of I.                  *)
ratioQ[r_] := MatchQ[r, _Integer | _Rational] ||
  (!NumericQ[r] && FreeQ[r, Power[_, _Rational] | Complex | Root] && Trager`Private`tragerParams =!= {});

(* the factor taken out of a family's coefficients: the first, factored *)
commonFactor[cs_List] := Factor[cs[[1]]];

(* ---- the pass ---------------------------------------------------------------- *)

(* The candidates: the RootSums of F expanded (each spelling v of a parametric  *)
(* root, while one exists), the explicit sums and the summands free of RootSum  *)
(* put in real form and combined, the RootSums left as they were kept aside.    *)
RootSumCandidates[f_, F_, x_Symbol] := Block[{$leafLimit = 2 realLimit[F] LeafCount[F]}, rootSumCandidates[f, F, x]];
$leafLimit = Infinity;   (* a candidate larger than this before the tidy of its constants is dropped *)
rootSumCandidates[f_, F_, x_Symbol] := Module[{gens, ts, rsT, plain, cands = {}, params},
  ts = Trager`Private`presentTerms[F, x];
  rsT = Total[Select[ts, !FreeQ[#, RootSum] &]];
  If[rsT === 0, Return[{}]];
  plain = Total[Select[ts, FreeQ[#, RootSum] &]];
  gens = Trager`Private`radicalGenerators[f, x];
  params = Trager`Private`tragerParamsOf[f, x];
  (* each candidate kept in $found as soon as it is built, so that a caller's  *)
  (* budget expiring keeps what was found.  The formal numeric radicals only   *)
  (* when the written-out ones gave no fully real form, and when some RootSum  *)
  (* has numeric coefficients (a parametric root is formal either way)       *)
  Do[If[md && (AnyTrue[cands, FreeQ[#, RootSum | Complex] &] || !numericRootSumQ[rsT]), Break[]];
    Do[With[{c = Block[{$formal = md}, spellingCandidates[rsT, plain, gens, params, x, v]]},
         cands = Join[cands, c]; If[ListQ[$found], $found = Join[$found, c]]],
      {v, 1, spellings[]}],
    {md, modes[]}];
  DeleteDuplicates[DeleteCases[cands, F]]];
$found = None;
numericRootSumQ[e_] := AnyTrue[Cases[e, RootSum[q_, _] :> q, {0, Infinity}],
  With[{z = Unique["nz"]}, PolynomialQ[#[z], z] && AllTrue[CoefficientList[#[z], z], NumericQ]] &];

BoundedCandidates[f_, F_, x_Symbol, t_] := Block[{$found = {}},
  (* bounded in memory too: an expansion can exhaust the machine within the  *)
  (* CPU budget                                                              *)
  Quiet[MemoryConstrained[Internal`CPUTimeConstrained[RootSumCandidates[f, F, x], t, DeleteDuplicates[DeleteCases[$found, F]]],
    maxMemory[], DeleteDuplicates[DeleteCases[$found, F]]]]];

(* The candidates of spelling v: {} when no RootSum has one. *)
spellingCandidates[rsT_, plain_, gens_, params_, x_Symbol, v_Integer] := Block[{$radicals = {}},
  Module[{ex, ts, left, ps, raw, real},
    ex = Quiet[Internal`CPUTimeConstrained[
      Module[{bad = False, r},
        r = rsT /. rr_RootSum :> With[{e1 = ExplicitRootSum[rr, v]}, If[e1 === $Failed, bad = True; rr, e1]];
        If[bad, $Failed, r]], buildTime[], $Failed]];
    If[ex === $Failed || ex === rsT, Return[{}, Module]];
    (* more formal radicals than maxFormal[] make the real form's Together a     *)
    (* polynomial computation in too many symbols (a degree-12 family in #^3     *)
    (* over Q(Sqrt[29]) needs eight): left to the written-out pass               *)
    If[Length[$radicals] > maxFormal[], Return[{}, Module]];
    (* the formal radicals are parameters of the pass *)
    ps = Join[params, First /@ $radicals];
    raw[e_] := If[LeafCount[e] > rawMaxLeaves[], $Failed, Quiet[Internal`CPUTimeConstrained[
      Block[{Trager`Private`tragerParams = ps},
        CollectCoefficients[reduceRadicals[Trager`Private`presentLogsRaw[e, gens, x], $radicals], x]],
      buildTime[], $Failed]]];
    real[e_] := Quiet[Internal`CPUTimeConstrained[
      Block[{Trager`Private`tragerParams = ps}, Trager`Private`realForm[e, x]], buildTime[], $Failed]];
    ex = reduceRadicals[ex, $radicals];
    ts = Trager`Private`presentTerms[ex, x];
    left = Total[Select[ts, !FreeQ[#, RootSum] &]];
    ex = real[plain + Total[Select[ts, FreeQ[#, RootSum] &]]];
    If[ex =!= $Failed, ex = reduceRadicals[ex, $radicals]];
    (* a real form several times the size limit is not combined down to it *)
    If[ex =!= $Failed && LeafCount[ex] > 4 $leafLimit, Return[{}, Module]];
    If[ex =!= $Failed, ex = raw[ex]];
    If[ex === $Failed, Return[{}, Module]];
    (* ArcTanh oriented again once the formal radicals are numbers: the       *)
    (* orientation is read off sample points, where a symbol has no value     *)
    Map[Function[G, If[LeafCount[G] > $leafLimit, Nothing,
        Quiet[Internal`CPUTimeConstrained[TidyConstants[If[$radicals === {}, G, Trager`Private`arcTanhOrient[G, x]]], buildTime[], G]]]],
      backSubstitute[left + ex, $radicals]]]];

PresentRootSums[f_, F_, x_Symbol, verify_] := Module[{cands},
  If[FreeQ[F, RootSum] || !FreeQ[f, Complex], Return[F]];
  cands = BoundedCandidates[f, F, x, totalTime[]];
  cands = SortBy[Select[cands, BetterQ[#, F] &], {RootSumCount[#], LeafCount[#]} &];
  Do[If[TrueQ[Quiet[Internal`CPUTimeConstrained[verify[G], verifyTime[], False]]], Return[G, Module]],
     {G, cands}];
  F];

End[];
EndPackage[];
