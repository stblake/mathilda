(* ::Package:: *)

(* ========================================================================== *)
(* Unnest.m -- nested radicals to ONE level of radicals by exact changes of   *)
(*             variable (a pre-pass for the algebraic integrators).           *)
(*                                                                            *)
(* Shared by Trager (src/internal/trager/Pipeline.m, after the Kummer split)  *)
(* and meant for ParallelMixedTower's purely algebraic integrands: the        *)
(* algebraic half of ParallelMixed`BuildTower (Lemma 3.2 flattening, the      *)
(* Euler step on a conic, the conic-in-x^k substitution), with no             *)
(* transcendental tower and no sample-point sign choices.                     *)
(*                                                                            *)
(* UnnestRadicals[f, x] returns {g, u, back, own, sameFieldQ}:                *)
(*   g     the integrand in the new variable u, rational in u and FLAT        *)
(*         radicals of rational functions of u (no radical inside another);  *)
(*   back  a Function mapping an antiderivative G(u) of g to one of f in x;   *)
(*   own   {} -- kept for the shape of PMT's own-radical rules, which formal  *)
(*         generators make unnecessary (below);                              *)
(*   sameFieldQ  True: every generator is built from radicals that occur in   *)
(*         f, so the image field equals the integrand's field.               *)
(* or $Failed when no sequence of the steps below reaches flat radicals.      *)
(*                                                                            *)
(* Formal generators.  Every new variable is DEFINED as a literal expression  *)
(* in the radicals of the integrand, and the old variable is a rational       *)
(* function of it identically:                                                *)
(*   flattening (Lemma 3.2)  u := b^(1/n), b = (a v + c)/(d v + h) Moebius in *)
(*                           v, n the lcm of the degrees of b's roots in f;   *)
(*                           v = (h u^n - c)/(a - d u^n), b^(k/n) = u^k;      *)
(*   Euler (conic)           y := q^(1/2), q quadratic in v,                  *)
(*                           w := y + alpha v       (alpha^2 = lc(q)), or     *)
(*                           w := (y - y0)/(v - v0) ((v0, y0) on the conic);  *)
(*                           v and y are rational in w;                       *)
(*   conic in v^k            X = v^k, q quadratic in X: the Euler parameter w *)
(*                           of the conic y^2 = q(X), and v = t, t^k = X(w)   *)
(*                           a flat radical over Q(w).                        *)
(* The identities b^(k/n) = (b^(1/n))^k, v = phi(u) and y = y(w) hold for the *)
(* principal branches at EVERY complex point (b^(k/n) = Exp[k Log[b]/n]), so  *)
(* with g(u) = f(phi(u)) phi'(u) and u = psi(x) the literal generator,        *)
(* phi(psi(x)) = x and, for an antiderivative G of g,                         *)
(*   D[G(psi(x)), x] = g(psi(x)) psi'(x) = f(x) (phi o psi)'(x) = f(x)        *)
(* wherever G' = g holds -- no sign is chosen at a sample point and no        *)
(* radicand is split (Sqrt[a b] = Sqrt[a] Sqrt[b] holds only for a, b > 0),   *)
(* the two sources of PMT's one-region answers.  The one exception is the     *)
(* conic-in-v^k step, whose image spells t as X(w)^(1/k): the answer is read  *)
(* back through t -> v, which is exact when the answer is algebraic in t      *)
(* (D_w is a derivation of Q(w, t), t^k = X(w), and v -> (w(v), v)           *)
(* parametrises that curve); the caller verifies every mapped answer.        *)
(*                                                                            *)
(* Certificates.  A proof that Integral g du is not elementary is a proof for *)
(* f: if F were elementary with F' = f, then G = F o phi (phi rational) would *)
(* be elementary with G' = (f o phi) phi' = g.  With sameFieldQ the change of *)
(* variable is moreover an isomorphism of differential fields                 *)
(* K = Q(x, radicals of f) -> Q(u, radicals of g) (D_x <-> D_u/phi'(u)), so   *)
(* Liouville's form transfers in both directions.                            *)
(* ========================================================================== *)

BeginPackage["Unnest`", {"Mathilda`"}];

UnnestRadicals::usage = "UnnestRadicals[f, x] rewrites f, an algebraic function of x with nested radicals, by exact changes of variable x = phi(u) (Lemma 3.2 flattening of Moebius radicands, the Euler parametrisation of a conic, a conic in x^k) into g(u) = f(phi(u)) phi'(u), rational in u and flat radicals. It returns {g, u, back, own, sameFieldQ}: back maps an antiderivative of g in u to one of f in x through the literal generators (u is a radical of f), own is {} and sameFieldQ is True (the image field is the integrand's). $Failed when the steps do not reach flat radicals.";

$ParameterSquares::usage = "Unnest`$ParameterSquares (default True): when the Euler step needs a square root of a conic's leading coefficient c2 = r p S^2 that Q(params) does not hold (one parameter p of odd multiplicity), UnnestRadicals writes p = kappa^2/r and unnests over Q(kappa, ...); the answer is mapped back with kappa = Sqrt[r p] (paramSquareUnnest). False: such an integrand is not unnested, as before.";
$ParameterSquares = True;

ReplaceThroughRootSums::usage = "ReplaceThroughRootSums[e, rules] is e /. rules with every RootSum[p, f] of e rebuilt from its evaluated, replaced parts: RootSum holds its arguments, so a plain ReplaceAll leaves the bodies unevaluated (kappa -> Sqrt[a] gave (Sqrt[a])^2 in a RootSum polynomial).";

NestedRadicalQ::usage = "NestedRadicalQ[f, x] is True when f has a radical b^r (r a non-integer rational) whose base b holds another radical depending on x.";

Begin["`Private`"];

(* the radicals of e in v: Power[b, r], r a non-integer rational, b depending on v *)
radPows[e_, v_Symbol] := DeleteDuplicates[Cases[{e}, Power[b_, _Rational] /; ! FreeQ[b, v], {0, Infinity}]];

flatQ[b_, v_Symbol] := FreeQ[b, Power[c_, _Rational] /; ! FreeQ[c, v]];

NestedRadicalQ[f_, x_Symbol] := AnyTrue[radPows[f, x], ! flatQ[First[#], x] &];

(* built from v, numbers, parameters, + * and powers with integer or rational
   exponents only: the class the steps below rewrite *)
algebraicQ[e_, v_Symbol] := FreeQ[e, h_[___] /; ! MemberQ[{Plus, Times, Power, Rational, Complex}, h]] &&
  FreeQ[e, Power[_, p_] /; ! MatchQ[p, _Integer | _Rational]];

(* RationalSqrt[e]: an r rational in the parameters with r^2 = e, or None (any
   square root serves: the Euler parameter needs alpha^2 = a, not a sign) *)
rationalSqrt[e_] := If[MatchQ[e, _Integer | _Rational],
  If[e >= 0 && MatchQ[Sqrt[e], _Integer | _Rational], Sqrt[e], None],
  With[{r = PowerExpand[Sqrt[Factor[e]]]},
    If[FreeQ[r, Power[_, _Rational] | Complex] && Together[r^2 - e] === 0, r, None]]];

(* a rational point {v0, y0} on y^2 = q(v), searching small fractions *)
rationalPoint[q_, v_Symbol] := Module[{y0},
  Do[y0 = rationalSqrt[q /. v -> v0];
    If[y0 =!= None, Return[{v0, y0}, Module]],
    {v0, DeleteDuplicates[Flatten[Table[{num/den, -num/den}, {num, 0, 12}, {den, 1, 3}]]]}];
  None];

(* the bases of flat radicals of e that sit inside another radical's base,
   smallest first; with their lcm degree in e *)
innerBases[e_, v_Symbol] := Module[{outerBases, inner},
  outerBases = Select[First /@ radPows[e, v], ! flatQ[#, v] &];
  inner = DeleteDuplicates[Select[First /@ radPows[outerBases, v], flatQ[#, v] &], Together[#1 - #2] === 0 &];
  SortBy[inner, LeafCount]];

degreeOf[e_, b_, v_Symbol] := LCM @@ (Denominator /@ Cases[{e}, Power[bb_, r_Rational] /; Together[bb - b] === 0 :> r, {0, Infinity}]);

(* every root of b in e becomes the power of a symbol: b^r -> s^(r n) *)
replaceRoots[e_, b_, s_, n_] := e /. Power[bb_, r_Rational] /; ! FreeQ[bb, Alternatives @@ Variables[b]] && Together[bb - b] === 0 :> s^(r n);

(* ---------------------------------------------------------------- the steps *)
(* each returns {g, newVar, back} or None; back is a Function of the answer *)

(* Lemma 3.2: b = (a v + c)/(d v + h), u := b^(1/n) *)
flattenStep[e_, v_Symbol, b_] := Module[{t = Together[b], num, den, a, c, d, h, n, u, phi},
  {num, den} = {Numerator[t], Denominator[t]};
  If[! PolynomialQ[num, v] || ! PolynomialQ[den, v] || Exponent[num, v] > 1 || Exponent[den, v] > 1, Return[None]];
  {c, a} = PadRight[CoefficientList[num, v], 2]; {h, d} = PadRight[CoefficientList[den, v], 2];
  If[! FreeQ[{a, c, d, h}, v] || Together[a h - c d] === 0, Return[None]];
  n = degreeOf[e, b, v];
  u = Unique["u"];
  phi = Together[(h u^n - c)/(a - d u^n)];
  With[{lit = b^(1/n)},
    {(replaceRoots[e, b, u, n] /. v -> phi) D[phi, u], u, Function[G, G /. u -> lit]}]];

(* The Euler parametrisations of the conic y^2 = c0 + c1 X + c2 X^2, each
   {X(w), y(w), wlit} with wlit[y, X] the parameter as an expression in the
   conic's own y and X:
     w = y + alpha X       alpha^2 = c2   (Euler's first substitution);
     w = (y - y0)/(X - X0) (X0, y0) on the conic.
   alpha and y0 are rational, or a constant square root that the integrand
   already holds (Sqrt[2] in (Sqrt[2] x^3 - Sqrt[2 x^6 - 1])^(1/3): the
   rational point (1, 1) gives a Kummer compositum over Q(Sqrt[2]) on which
   Trager spends minutes, alpha = Sqrt[2] the single radical w^(-1/3)), so the
   generator stays inside the integrand's field.  Every candidate is
   returned; the caller keeps the one with the simplest image. *)
conicParams[c0_, c1_, c2_, X_Symbol, w_Symbol, e_] := Module[{crs, sq, alphas, pts = {}, out = {}, Q = c0 + c1 X + c2 X^2, y0, rp},
  crs = DeleteDuplicates[Cases[{e}, Power[c : (_Integer | _Rational), r_Rational] /; Denominator[r] == 2 :> Sqrt[c], {0, Infinity}]];
  sq[a_] := With[{r = rationalSqrt[a]}, Which[r =!= None, r, MemberQ[crs, Sqrt[a]], Sqrt[a], True, None]];
  alphas = DeleteCases[{sq[c2]}, None];
  rp = rationalPoint[Q, X];
  If[rp =!= None, AppendTo[pts, rp]];
  Do[y0 = sq[Q /. X -> X0];
    If[y0 =!= None && ! MatchQ[y0, _Integer | _Rational], AppendTo[pts, {X0, y0}]], {X0, {0, 1, -1}}];
  Do[With[{Xw = Together[(w^2 - c0)/(c1 + 2 a w)]},
      AppendTo[out, {Xw, Together[w - a Xw], With[{aa = a}, Function[{yl, Xl}, yl + aa Xl]]}]], {a, alphas}];
  Do[With[{Xw = Together[(2 pt[[2]] w - (c2 + w^2) pt[[1]] - c1)/(c2 - w^2)], X0 = pt[[1]], Y0 = pt[[2]]},
      AppendTo[out, {Xw, Together[Y0 + w (Xw - X0)], Function[{yl, Xl}, (yl - Y0)/(Xl - X0)]}]], {pt, DeleteDuplicates[pts]}];
  out];

(* bb = c X with c a positive rational: (c X)^r = c^r X^r for the principal
   branches everywhere (Log[c X] = Log[c] + Log[X] when c > 0).  The kernel
   writes Sqrt[(w^2 - 3)/(4 w)] as Sqrt[(w^2 - 3)/w]/2, and the image's radical
   t = X(w)^(1/k) reaches the answer in that spelling: read back through t -> v
   only by its exact multiple, never by sign or branch *)
posMultipleQ[bb_, X_] := With[{c = Together[bb/X]}, MatchQ[c, _Integer | _Rational] && c > 0];

(* the simplest of several images {g, w, back}: no nested radical, fewest
   radicands, fewest leaves *)
simplest[cands_List, w_Symbol] := First[SortBy[cands,
  {If[NestedRadicalQ[#[[1]], w], 1, 0], Length[DeleteDuplicates[Together[First[#]] & /@ radPows[#[[1]], w]]], LeafCount[#[[1]]]} &]];

(* Euler on the conic y^2 = q(v) *)
eulerStep[e_, v_Symbol, q_] := Module[{Y = Unique["Y"], w = Unique["w"], c0, c1, c2, ps, e1},
  If[degreeOf[e, q, v] =!= 2 || ! PolynomialQ[Together[q], v] || Exponent[Together[q], v] =!= 2, Return[None]];
  {c0, c1, c2} = PadRight[CoefficientList[Expand[Together[q]], v], 3];
  If[! FreeQ[{c0, c1, c2}, v], Return[None]];
  (* a degenerate conic, q = c2 (v - r)^2, is no curve to parametrise: its
     Euler parameter y/(v - r) is a constant, the change of variable v = v(w)
     collapses and the image is 0 (perfectPowerRadicals takes such a radical) *)
  If[Together[c1^2 - 4 c0 c2] === 0, Return[None]];
  ps = conicParams[c0, c1, c2, v, w, e];
  If[ps === {}, Return[None]];
  e1 = replaceRoots[e, q, Y, 2];
  simplest[Function[p, With[{lit = p[[3]][Sqrt[q], v]},
      {(e1 /. {Y -> p[[2]], v -> p[[1]]}) D[p[[1]], w], w, Function[G, G /. w -> lit]}]] /@ ps, w]];

(* the conic y^2 = Q(X) in X = v^k, k >= 2: X and y rational in the Euler
   parameter w, and v = t with t^k = X(w) a flat radical over Q(w) *)
conicPowerStep[e_, v_Symbol, q_] := Module[{p = Expand[Together[q]], k, X = Unique["X"], Q, c0, c1, c2, w = Unique["w"], Y = Unique["Y"], ps, e1, cands},
  If[degreeOf[e, q, v] =!= 2 || ! PolynomialQ[p, v], Return[None]];
  k = Exponent[p, v]/2;
  If[! IntegerQ[k] || k < 2 || ! AllTrue[Exponent[#, v] & /@ If[Head[p] === Plus, List @@ p, {p}], Divisible[#, k] &], Return[None]];
  Q = p /. v -> X^(1/k);
  If[! PolynomialQ[Q, X] || Exponent[Q, X] =!= 2, Return[None]];
  {c0, c1, c2} = PadRight[CoefficientList[Q, X], 3];
  If[Together[c1^2 - 4 c0 c2] === 0, Return[None]];
  ps = conicParams[c0, c1, c2, X, w, e];
  e1 = replaceRoots[e, q, Y, 2];
  cands = Function[pp, With[{tw = Power[pp[[1]], 1/k], lit = pp[[3]][Sqrt[q], v^k], xw = pp[[1]]},
      {((e1 /. Y -> pp[[2]]) /. v -> tw) D[tw, w], w,
       Function[G, (G /. Power[bb_, r_Rational] /; ! FreeQ[bb, w] && posMultipleQ[bb, xw] :> Together[bb/xw]^r v^(r k)) /. w -> lit]}]] /@ ps;
  (* the step pays only when every other radical becomes flat over Q(w) *)
  cands = Select[cands, ! NestedRadicalQ[#[[1]], w] &];
  If[cands === {}, None, simplest[cands, w]]];

pickStep[e_, v_Symbol] := Module[{inner = innerBases[e, v], s},
  Do[s = flattenStep[e, v, b]; If[s =!= None, Return[s, Module]], {b, inner}];
  Do[s = eulerStep[e, v, b]; If[s =!= None, Return[s, Module]], {b, inner}];
  Do[s = conicPowerStep[e, v, b]; If[s =!= None, Return[s, Module]], {b, inner}];
  None];

UnnestRadicals[f_, x_Symbol] := Module[{r},
  If[! NestedRadicalQ[f, x] || ! algebraicQ[f, x], Return[$Failed]];
  r = unnestCore[f, x];
  If[r =!= $Failed || ! TrueQ[$ParameterSquares], r, paramSquareUnnest[f, x]]];

(* Parameters whose square root the Euler step needs.  The conic
   y^2 = c0 + c1 v + c2 v^2 has the Euler parameter w = y + alpha v only when
   alpha^2 = c2 has a root in the constant field; with c2 = r p S^2 (r
   rational, p ONE symbolic parameter of odd multiplicity, S in Q(params)) and
   no rational point it has none over Q(params), and the step fails
   (Sqrt[b - a x^2 + c x Sqrt[a x^2 - b]]).  The parameter is then written
   p = kappa^2/r, kappa a new symbol: c2 = (kappa S)^2 and the Euler step runs
   over Q(kappa, ...).  This is the same function (f /. p -> kappa^2/r at
   kappa = Sqrt[r p] is f itself, every radical literally the same), over the
   constant field Q(params)(Sqrt[r p]), an algebraic extension of Q(params):
   an answer G(kappa) with D[G] = f(kappa^2/r) identically in kappa is one at
   kappa = Sqrt[r p] (back maps kappa -> Sqrt[r p], the caller verifies); and
   a certificate over the larger constant field is one over Q(params), since
   an elementary integral of f over Q(params)-bar is one over the extension
   (sameFieldQ stays True: the certificates transfer in the direction the
   caller relies on). *)
paramSquareCandidates[f_, x_Symbol] := Module[{out = {}},
  Do[With[{q = Expand[Together[b]]},
      If[PolynomialQ[q, x] && Exponent[q, x] === 2 && degreeOf[f, b, x] === 2,
        With[{c2 = Coefficient[q, x, 2]},
          If[FreeQ[c2, x] && ! NumberQ[c2],
            Module[{fl = FactorList[Together[c2]], r = 1, odd = {}},
              Do[Which[NumberQ[fe[[1]]], r = r fe[[1]]^fe[[2]],
                       OddQ[fe[[2]]], AppendTo[odd, fe[[1]]]], {fe, fl}];
              If[Length[odd] === 1 && Head[odd[[1]]] === Symbol && Denominator[Together[c2]] === 1,
                AppendTo[out, {odd[[1]], r}]]]]]]],
    {b, innerBases[f, x]}];
  DeleteDuplicates[out]];

paramSquareUnnest[f_, x_Symbol] := Module[{k, res},
  Do[
    (* a fixed name in this package's context, not Unique["kappa"] (a
       Global` symbol with a session counter): kappa, or kappa1, ... when
       f holds it already *)
    k = Module[{i = 0, s = Unnest`Private`kappa},
      While[!FreeQ[f, s], i++; s = Symbol["Unnest`Private`kappa" <> ToString[i]]]; s];
    res = unnestCore[f /. pr[[1]] -> k^2/pr[[2]], x];
    If[res =!= $Failed,
      (* through RootSums with their bodies evaluated: inside a RootSum's held
         Function a plain kappa -> Sqrt[r p] leaves (Sqrt[a])^2 unevaluated
         (nr-07 printed -c^4 + 16 c^2 (Sqrt[a])^2 - 64 (Sqrt[a])^4 + ...) *)
      With[{bk = res[[3]], kk = k, lit = Sqrt[pr[[2]] pr[[1]]]},
        Return[{res[[1]], res[[2]],
          Function[G, ReplaceThroughRootSums[bk[G], {kk -> lit}]], {}, True}, Module]]],
    {pr, paramSquareCandidates[f, x]}];
  $Failed];

ReplaceThroughRootSums[e_, rules_] :=
  (e /. RootSum[p : Function[_], fn : Function[_]] :> With[{pp = Function @@ {First[p] /. rules}, ff = Function @@ {First[fn] /. rules}},
      RootSum[pp, ff]]) /. rules;

unnestCore[f_, x_Symbol] := Module[{e = f, v = x, backs = {}, s, iter = 0},
  While[NestedRadicalQ[e, v],
    If[++iter > 8, Return[$Failed, Module]];
    s = pickStep[e, v];
    If[s === None, Return[$Failed, Module]];
    (* each radicand as one fraction: the same value, and the next step reads
       its degree in the new variable from it *)
    e = s[[1]] /. Power[b_, r_Rational] /; ! FreeQ[b, s[[2]]] :> Power[Together[b], r];
    v = s[[2]];
    PrependTo[backs, s[[3]]]];
  With[{bk = backs}, {e, v, Function[G, Fold[#2[#1] &, G, bk]], {}, True}]];

End[];
EndPackage[];
