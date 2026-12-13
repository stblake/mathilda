(* ::Package:: *)

(* ========================================================================== *)
(* LogDerivative.m -- the logarithmic-derivative screen: an integrand that is *)
(* visibly a sum of logarithmic derivatives, answered before the component    *)
(* split.                                                                     *)
(*                                                                            *)
(* Trager integrates f = Sum_i a_i(x) y^i one component a_i y^i at a time.    *)
(* For f = u'/u with u = x + y, y^n = g, every component has a logarithmic    *)
(* part, and each repeats the residue field, a trace certificate attempt, the *)
(* divisor of the rational residue 1/n and its principality test: about 5 s   *)
(* per component on D[Log[x - (1 + x^2)^(3/5)]], and the answer is the sum of *)
(* the components' logarithms (8,242 leaves) where Log[u] has 14.  Over a     *)
(* constant field (D[Log[x + Sqrt[2] + (x^3 + 1)^(1/3)]]) the residue          *)
(* resultant alone took 47 s per component.                                   *)
(*                                                                            *)
(* The screen.  Write f with every radical of x and every radical constant    *)
(* as a symbol (one per radicand, y_b = b^(1/n_b)), combine, and factor the   *)
(* denominator over Q in those symbols.  Each irreducible factor u that       *)
(* involves x or a radical is an element of the function field, so u'/u is a  *)
(* candidate logarithmic derivative.  A factor of the shape P(L), P in Q[Z]   *)
(* of degree k >= 2 (a functional decomposition, ldDecompose), gives the k    *)
(* candidates L' T_j(L), T_j(Z) = Sum_(P(rho) = 0) rho^j/(Z - rho), j < k --   *)
(* the derivatives of RootSum[P, #^j Log[L - #] &] -- so that a logarithmic   *)
(* part with residues in the field of P, irreducible of degree 5 or 7, comes   *)
(* out as ONE RootSum instead of an expansion over the splitting field.       *)
(*                                                                            *)
(* The constant coefficients c_j of f = Sum c_j h_j are read by linear least  *)
(* squares at complex sample points (60 digits; principal branches on both    *)
(* sides, so the same element of the function field), recognised as rational *)
(* numbers, and the answer Sum c_j H_j is returned ONLY when PossibleZeroQ    *)
(* confirms D[F, x] - f = 0 exactly (antiderivativeQ).  The screen is a        *)
(* search: it never certifies anything, and when it finds nothing (a         *)
(* rationalised denominator, an algebraic part, a residue outside Q) the     *)
(* algorithm runs as before.  tragerOption["LogDerivativeScreen"] -> False   *)
(* turns it off.                                                              *)
(* ========================================================================== *)

tragerOption["LogDerivativeScreen"] = True;
tragerOption["LogDerivativeScreenBudget"] = 4;
tragerOption["LogDerivativeMaxLeaves"] = 4000;
tragerOption["LogDerivativeMaxCandidates"] = 24;

logDerivativeScreen::usage = "logDerivativeScreen[f, x] is an antiderivative of the algebraic function f when f is a combination, with rational coefficients, of the logarithmic derivatives of the factors of its own denominator (written as a polynomial in x, its radicals and its radical constants) and of the RootSum derivatives of the factors that are a polynomial P(L) with P over Q -- verified exactly (antiderivativeQ) before it is returned. None otherwise, or past tragerOption[\"LogDerivativeScreenBudget\"] CPU seconds. A search, never a verdict.";
logDerivativeScreen[f_, x_Symbol] := Module[{F, ok},
  If[!TrueQ[tragerOption["LogDerivativeScreen"]], Return[None, Module]];
  (* the budget bounds the search; a candidate found is always verified *)
  F = Quiet[Internal`CPUTimeConstrained[logDerivativeScreenRun[f, x],
        tragerOption["LogDerivativeScreenBudget"], None]];
  If[F === None || F === $Aborted || !FreeQ[F, $Failed | $Aborted], Return[None, Module]];
  ok = antiderivativeQ[f, F, x];
  tragerVerbose[1, "logarithmic-derivative screen (LogDerivative.m)", "antiderivative" -> F, "verified" -> ok];
  If[!ok, Return[None, Module]];
  tragerNoteRoute["LogDerivativeScreen"];
  Trager`$LastEngine = "Radical";
  ldPresent[f, F, x]];

ldAlgebraicQ::usage = "ldAlgebraicQ[e, x] is True when e is built from x and exact numbers by Plus, Times and Power with integer or rational exponents only (an explicit algebraic function of x over an explicit number field).";
ldAlgebraicQ[e_, x_Symbol] := Which[
  e === x, True,
  NumberQ[e], FreeQ[e, _Real],
  Head[e] === Root, FreeQ[e, x],
  Head[e] === Plus || Head[e] === Times, AllTrue[List @@ e, ldAlgebraicQ[#, x] &],
  Head[e] === Power, MatchQ[e[[2]], _Integer | _Rational] && ldAlgebraicQ[e[[1]], x],
  True, False];

logDerivativeScreenRun::usage = "logDerivativeScreenRun[f, x, extra] is the search of logDerivativeScreen (candidates also from the denominators of the expressions in extra, by default none): the candidate antiderivative Sum c_j H_j whose derivative matches f to 30 digits at the sample points, NOT yet verified exactly; None when there is none.";
logDerivativeScreenRun[f_, x_Symbol, extra_List : {}] := Module[
  {src = Join[{f}, extra], rads, bases, rules = {}, intRules = {}, back = {}, vars = {}, ysyms = {}, consts, cbases,
   gs, dens, fl, cols = {}, terms = {}, pts, A, bvec, sel, coef, F,
   (* every iterator local: a Do iterator is otherwise a symbol of the private
      context, which a caller with that context on its path picks up *)
   a, b, c, i, j, u, p, key},
  If[!AllTrue[src, ldAlgebraicQ[#, x] &], Return[None, Module]];
  rads = radicalPowers[src, x];
  If[radicalPowers[f, x] === {}, Return[None, Module]];
  bases = DeleteDuplicates[First /@ rads];
  (* nested radicals: Unnest's route, not this screen *)
  If[!FreeQ[bases, Power[b_, _Rational] /; !FreeQ[b, x]], Return[None, Module]];
  Do[With[{nb = LCM @@ (Denominator[#[[2]]] & /@ Cases[rads, Power[b, _]]), y = Unique["Trager`Private`ldy"]},
      AppendTo[rules, Power[b, r_Rational] :> y^(r nb)];
      AppendTo[back, y -> b^(1/nb)]; AppendTo[ysyms, y]],
    {b, bases}];
  (* the constants: radicals of one rational base as powers of one symbol,
     every other algebraic atom (Root objects, radicals of irrational numbers,
     I) a symbol of its own -- a factorisation in more symbols is still a
     factorisation in the function field *)
  consts = DeleteDuplicates[Cases[src, Power[c_, _Rational] /; FreeQ[c, x], Infinity]];
  cbases = DeleteDuplicates[Select[First /@ consts, rationalNumberQ]];
  Do[With[{nb = LCM @@ (Denominator[#[[2]]] & /@ Cases[consts, Power[b, _]]), c = Unique["Trager`Private`ldc"]},
      AppendTo[rules, Power[b, r_Rational] :> c^(r nb)];
      AppendTo[back, c -> b^(1/nb)]; AppendTo[vars, c]],
    {b, cbases}];
  Do[With[{c = Unique["Trager`Private`ldc"]},
      AppendTo[rules, a -> c]; AppendTo[back, c -> a]; AppendTo[vars, c]],
    {a, Join[Select[consts, !rationalNumberQ[First[#]] &], DeleteDuplicates[Cases[src, _Root, Infinity]]]}];
  (* an integer power of a radicand that is a sum is a power of its radical
     (b^k = y^(n k), an identity): the evaluator reduces y^n to b, and writing
     it back restores factors such as P(x + y) the reduction hid.  A second
     pass, after the radicals are symbols: b also matches a sub-sum (1 + x^5
     in 1 + x^5 + x (1 + x^5)^(4/5)), which must not pre-empt the radical *)
  Do[With[{b = bases[[i]], y = ysyms[[i]], nb = LCM @@ (Denominator[#[[2]]] & /@ Cases[rads, Power[bases[[i]], _]])},
      If[Head[b] === Plus,
        AppendTo[intRules, Power[b, k_Integer?Positive] :> y^(nb k)];
        AppendTo[intRules, b -> y^nb]]],
    {i, Length[bases]}];
  gs = (# /. rules) /. intRules & /@ src;
  If[!FreeQ[gs, _Complex], With[{c = Unique["Trager`Private`ldi"]},
    gs = gs /. Complex[a_, b_] :> a + b c; AppendTo[back, c -> I]; AppendTo[vars, c]]];
  vars = Join[{x}, ysyms, vars];
  gs = Together /@ gs;
  If[!AllTrue[gs, PolynomialQ[Numerator[#], vars] && PolynomialQ[Denominator[#], vars] &], Return[None, Module]];
  dens = Denominator /@ gs;
  (* a large denominator is factored by the algorithm proper, not by a screen *)
  If[Max[LeafCount /@ dens] > tragerOption["LogDerivativeMaxLeaves"], Return[None, Module]];
  fl = Join @@ (First /@ Select[FactorList[#], !FreeQ[#[[1]], Alternatives @@ Join[{x}, ysyms]] &] & /@
         Join[dens, Join @@ (ldLiftedForms[#, ysyms, bases, rads, x] & /@ dens)]);
  (* units with every zero at infinity (x + (x^6 + 1)^(1/6)): y - h(x), h the
     polynomial part of a rational branch of y at infinity *)
  fl = DeleteDuplicates[Join[fl, ldInfinityUnits[ysyms, bases, rads, x]]];
  (* the smallest first: of dependent candidates (y^4 (x + y) and its reduced
     spelling 1 + x^5 + x y^4) the greedy selection keeps the first *)
  fl = SortBy[DeleteDuplicates[fl, Expand[#1 - #2] === 0 || Expand[#1 + #2] === 0 &], LeafCount];
  If[fl === {} || Length[fl] > tragerOption["LogDerivativeMaxCandidates"], Return[None, Module]];
  (* the candidate functions h_j, as expressions in x, and the terms H_j they
     integrate to (up to the coefficient) *)
  Do[With[{dec = ldDecompose[u, Join[ysyms, {x}]], ux = u /. back},
      If[dec === None,
        AppendTo[cols, Together[D[ux, x]]/ux]; AppendTo[terms, {"Log", ux}],
        With[{P = dec[[1]], Lx = dec[[2]] /. back, z = dec[[3]]},
          Do[With[{Tj = ldRootSumKernel[P, j, z]},
              AppendTo[cols, D[Lx, x] (Tj /. z -> Lx)];
              AppendTo[terms, {"RootSum", P, j, Lx, z}]],
            {j, 0, Exponent[P, z] - 1}]]]],
    {u, fl}];
  (* sample points: complex, away from the real axis (branch cuts of the
     principal radicals are crossed consistently on both sides anyway) *)
  pts = {37/101 + 29/113 I, -71/89 + 43/97 I, 113/61 - 17/53 I, -19/43 - 83/79 I, 7/5 + 11/7 I,
         -13/11 + 5/3 I, 3/19 - 31/23 I, 59/37 + 2/41 I, -47/29 - 61/67 I, 23/31 + 97/71 I,
         -101/103 + 13/17 I, 41/47 - 73/59 I};
  pts = Take[pts, Min[Length[pts], Length[cols] + 4]];
  If[Length[pts] < Length[cols] + 2, Return[None, Module]];
  A = Table[N[c /. x -> p, 60], {p, pts}, {c, cols}];
  bvec = Table[N[f /. x -> p, 60], {p, pts}];
  If[!AllTrue[Flatten[{A, bvec}], NumberQ], Return[None, Module]];
  sel = ldIndependentColumns[A];
  If[sel === {}, Return[None, Module]];
  coef = ldFit[A[[All, sel]], bvec];
  If[coef === None, Return[None, Module]];
  F = 0;
  Do[With[{c = coef[[i]], tm = terms[[sel[[i]]]]},
      If[c =!= 0 && tm[[1]] === "Log", F += c Log[tm[[2]]]]],
    {i, Length[sel]}];
  (* the RootSum terms of one factor P(L) gathered into one RootSum *)
  Do[With[{grp = Select[Range[Length[sel]], terms[[sel[[#]], 1]] === "RootSum" && terms[[sel[[#]], 2]] === key[[1]] &&
                  terms[[sel[[#]], 4]] === key[[2]] &]},
      With[{tm = terms[[sel[[grp[[1]]]]]]},
        With[{z = tm[[5]], P = tm[[2]], Lx = tm[[4]]},
          With[{cz = Sum[coef[[i]] z^terms[[sel[[i]], 3]], {i, grp}]},
            If[cz =!= 0, F += ldRootSum[P, cz, Lx, z]]]]]],
    {key, DeleteDuplicates[Cases[terms[[sel]], {"RootSum", P_, _, Lx_, _} :> {P, Lx}]]}];
  If[F === 0, None, F]];

logDerivativeRecombine::usage = "logDerivativeRecombine[f, F, x] is the verified antiderivative F of f with its transcendental part rewritten by the screen when that is smaller: F = A + T, A the terms free of Log, ArcTan, ArcTanh, ArcCot, ArcCoth and RootSum, and the screen run on f - D[A] (whose denominator carries the logands again); A + T' is returned when it verifies (antiderivativeQ) and has fewer leaves. F itself otherwise. Trager builds the logarithmic part one component a_i y^i at a time, and the sum of the components' logarithms is often far larger than the one logarithm it equals (D[Log[x + Sqrt[2] + (x^3 + 1)^(1/3)] + x (x^3 + 1)^(1/3), x]: 8,325 leaves for x (x^3 + 1)^(1/3) + Log[...]).";
logDerivativeRecombine[f_, F_, x_Symbol] := Module[{terms, A, T, g, T2, F2},
  If[!TrueQ[tragerOption["LogDerivativeScreen"]] || LeafCount[F] < tragerOption["LogDerivativeRecombineMinLeaves"] ||
     !FreeQ[F, Integrate | $Failed | $Aborted] || !ldAlgebraicQ[f, x], Return[F, Module]];
  terms = If[Head[F] === Plus, List @@ F, {F}];
  A = Total[Select[terms, FreeQ[#, Log | ArcTan | ArcTanh | ArcCot | ArcCoth | RootSum] &]];
  T = F - A;
  If[T === 0, Return[F, Module]];
  T2 = Quiet[Internal`CPUTimeConstrained[
    With[{h = If[A === 0, f, Together[f - D[A, x]]]}, If[h === 0, None, {h, logDerivativeScreenRun[h, x, {f}]}]],
    tragerOption["LogDerivativeScreenBudget"], None]];
  If[!ListQ[T2] || T2[[2]] === None || !FreeQ[T2, $Failed | $Aborted], Return[F, Module]];
  (* never a RootSum or a complex number where the answer had none: a real,
     continuity-repaired presentation is worth more than the leaves saved *)
  If[(!FreeQ[T2[[2]], RootSum] && FreeQ[F, RootSum]) || (!FreeQ[T2[[2]], Complex] && FreeQ[F, Complex]),
    Return[F, Module]];
  F2 = A + T2[[2]];
  If[LeafCount[F2] >= LeafCount[F] || !antiderivativeQ[f, F2, x], Return[F, Module]];
  tragerVerbose[1, "logarithmic part recombined (logDerivativeRecombine)", "leaves before -> after" -> {LeafCount[F], LeafCount[F2]}];
  tragerNoteRoute["LogDerivativeRecombine"];
  A + ldPresent[f - D[A, x], T2[[2]], x]];
tragerOption["LogDerivativeRecombineMinLeaves"] = 60;

ldPresent::usage ="ldPresent[f, F, x] is the screen's verified answer F as presented: an answer with a RootSum or complex numbers goes through the shared presentation (presentable: explicit roots, real form, ArcTan continuity), which writes a RootSum out where its roots have a radical or trigonometric form (quadratics, binomials, cubics) and leaves it otherwise. A presented form free of RootSum and of I is kept whatever its size (a real answer beats a RootSum); another one when it is not much larger (every presentation pass verifies its own result).";
ldPresent[f_, F_, x_Symbol] := Module[{G},
  If[FreeQ[F, Complex] && FreeQ[F, RootSum], Return[F, Module]];
  G = Quiet[Internal`CPUTimeConstrained[presentable[f, F, x], 2 tragerOption["RealFormTime"], F]];
  Which[
    G === F || !FreeQ[G, $Failed | $Aborted], F,
    (* the cubic residue fields of TRAGER_ADVERSARIAL_R3 D09: a real form, larger *)
    FreeQ[G, RootSum | Complex] && !FreeQ[F, RootSum | Complex], G,
    LeafCount[G] <= 4 LeafCount[F] + 40, G,
    True, F]];

ldQuadraticQ::usage = "ldQuadraticQ[q] is True when the pure function q is a polynomial of degree 2 in its argument.";
ldQuadraticQ[q_Function] := With[{s = Unique["Trager`Private`lds"]}, Exponent[q[s], s] === 2];

ldLiftedForms::usage = "ldLiftedForms[den, ys, bases, rads, x] is the list of the other spellings of the polynomial den in the radical symbols ys (one radicand b, polynomial over Q, y^n = b) that the evaluator's reduction y^n -> b may have produced: every coefficient of a power y^j divisible by b written as a multiple of y^(j + n), once. {} when there is not one radicand, or nothing to lift.";
ldLiftedForms[den_, ys_List, bases_List, rads_List, x_Symbol] := Module[{y, b, n, cl, lifted, changed = False, j},
  If[Length[ys] =!= 1, Return[{}, Module]];
  y = ys[[1]]; b = Together[bases[[1]]];
  If[!PolynomialQ[b, x] || Exponent[b, x] < 1, Return[{}, Module]];
  n = LCM @@ (Denominator[#[[2]]] & /@ rads);
  cl = CoefficientList[den, y];
  lifted = Sum[With[{c = cl[[j + 1]]},
      If[c =!= 0 && !FreeQ[c, x] && Expand[PolynomialRemainder[c, b, x]] === 0,
        changed = True; Expand[PolynomialQuotient[c, b, x]] y^(j + n), c y^j]],
    {j, 0, Length[cl] - 1}];
  If[changed, {Expand[lifted]}, {}]];

ldInfinityUnits::usage = "ldInfinityUnits[ys, bases, rads, x] is the list of the candidate units y - h(x) for one radicand b, polynomial over Q of degree d with n | d (y^n = b): h(x) = zeta c x^(d/n) times the truncation at order d/n of the series of (b/(lc x^d))^(1/n) at infinity, c = lc^(1/n), for zeta = 1 and, with n even, zeta = -1, whenever c is rational -- the polynomial part of a rational branch of y at infinity, so that y - h vanishes there to high order. {} otherwise.";
ldInfinityUnits[ys_List, bases_List, rads_List, x_Symbol] := Module[{y, b, n, d, lc, c, t = Unique["Trager`Private`ldt"], ser, h},
  If[Length[ys] =!= 1, Return[{}, Module]];
  y = ys[[1]]; b = Expand[Together[bases[[1]]]];
  If[!PolynomialQ[b, x] || !rationalPolyQ[b, x], Return[{}, Module]];
  n = LCM @@ (Denominator[#[[2]]] & /@ rads); d = Exponent[b, x];
  If[d < 1 || Mod[d, n] =!= 0, Return[{}, Module]];
  lc = Coefficient[b, x, d]; c = lc^(1/n);
  If[!rationalNumberQ[c], Return[{}, Module]];
  ser = Normal[Series[(Expand[(b /. x -> 1/t) t^d]/lc)^(1/n), {t, 0, d/n}]];
  If[!PolynomialQ[ser, t], Return[{}, Module]];
  h = Expand[c x^(d/n) (ser /. t -> 1/x)];
  h = Expand[Total[Select[If[Head[h] === Plus, List @@ h, {h}], PolynomialQ[#, x] &]]];
  Expand[y - # h] & /@ If[EvenQ[n], {1, -1}, {1}]];

ldRootSum::usage ="ldRootSum[P, c, L, z] is RootSum[P, c(#) Log[L - #] &], P and c polynomials in z (c of degree below deg P).";
ldRootSum[P_, c_, L_, z_Symbol] := With[{pf = P /. z -> Slot[1], bf = (c /. z -> Slot[1]) Log[L - Slot[1]]},
  RootSum[Function[pf], Function[bf]]];

ldRootSumKernel::usage = "ldRootSumKernel[P, j, z] is T_j(z) = Sum over the roots rho of P of rho^j/(z - rho), as the rational function z^j P'(z)/P(z) minus its polynomial part (Sum_rho (z^j - rho^j)/(z - rho), a polynomial over Q).";
ldRootSumKernel[P_, j_Integer, z_Symbol] := Module[{qr = PolynomialQuotientRemainder[Expand[z^j D[P, z]], P, z]},
  qr[[2]]/P];

ldDecompose::usage = "ldDecompose[u, vs] is {P, L, z} with u = P(L), P a polynomial over Q in the fresh symbol z of degree k >= 2 and L a polynomial in the variables of u, found as the k-th approximate root of u in one of the variables vs (whose leading coefficient in u is a rational number) followed by the L-adic expansion of u, every digit of which must be a rational number, and L must involve at least two of the variables (in one variable it is only a partial fraction decomposition); the largest such k. None when no variable gives one.";
ldDecompose[u_, vs_List] := Module[{z = Unique["Trager`Private`ldz"], d, lc, um, A, e, rem, qr, digits, okQ, i, k, v},
  Do[
    d = Exponent[u, v];
    If[d < 2, Continue[]];
    lc = Coefficient[u, v, d];
    If[!rationalNumberQ[lc], Continue[]];
    um = Expand[u/lc];
    Do[
      e = d/k;
      (* the approximate root: monic of degree e in v, agreeing with um^(1/k) in
         the e highest coefficients *)
      A = v^e;
      Do[A = A + Coefficient[Expand[um - A^k], v, d - i]/k v^(e - i), {i, 1, e}];
      rem = um; digits = {}; okQ = True;
      Do[qr = PolynomialQuotientRemainder[rem, A, v];
        If[!rationalNumberQ[Expand[qr[[2]]]], okQ = False; Break[]];
        AppendTo[digits, Expand[qr[[2]]]]; rem = Expand[qr[[1]]],
        {k}];
      (* L must involve two of the variables (x + y, not y alone or x alone):
         a factor P(y) is a polynomial in one radical, and its "RootSum" is
         only a partial fraction decomposition over Q-bar, which the
         algorithm's real form presents better (3/(x^(5/3) (1 + x^2)): RootSums
         over x^(1/3) for an ArcTan and a Log) *)
      If[okQ && rationalNumberQ[rem] && Count[vs, _?(!FreeQ[A, #] &)] >= 2,
        Return[{Expand[lc (digits . z^Range[0, k - 1] + rem z^k)], A, z}, Module]],
      {k, Reverse[Select[Divisors[d], # >= 2 &]]}],
    {v, vs}];
  None];

ldIndependentColumns::usage = "ldIndependentColumns[A] is the list of the indices of a maximal set of numerically independent columns of the complex matrix A (60-digit entries), chosen greedily from the left by Gram-Schmidt with relative tolerance 10^-30.";
ldIndependentColumns[A_] := Module[{Q = {}, idx = {}, v, w, nv, j, q},
  Do[
    v = A[[All, j]]; nv = Sqrt[Total[Abs[v]^2]];
    If[nv == 0, Continue[]];
    w = v - Sum[(Conjugate[q] . v) q, {q, Q}];
    If[Sqrt[Total[Abs[w]^2]] > 10^-30 nv,
      AppendTo[Q, w/Sqrt[Total[Abs[w]^2]]]; AppendTo[idx, j]],
    {j, Length[First[A]]}];
  idx];

ldFit::usage = "ldFit[A, b] is the vector of rational numbers c with A.c = b to 30 digits (A of full column rank, more rows than columns), by least squares at 60 digits and rational recognition; None when the residual or the recognition fails.";
ldFit[A_, b_] := Module[{AH = ConjugateTranspose[A], c, res, scale, rat},
  c = Quiet[LinearSolve[AH . A, AH . b]];
  If[!VectorQ[c, NumberQ], Return[None, Module]];
  scale = Max[1, Max[Abs[b]]];
  res = Max[Abs[A . c - b]];
  If[!(res < 10^-30 scale), Return[None, Module]];
  If[Max[Abs[Im[c]]] > 10^-30, Return[None, Module]];
  rat = Rationalize[Re[#], 10^-35] & /@ c;
  If[!VectorQ[rat, rationalNumberQ] || Max[Denominator /@ rat] > 10^6 ||
     Max[Abs[rat - c]] > 10^-30, Return[None, Module]];
  rat];
