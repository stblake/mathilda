(* ::Package:: *)

(* ========================================================================== *)
(* OnePointModel.m -- a one-point model of ANY radical curve Y^m = G(x) over  *)
(*                    Q: the ring O_P of the functions with poles only at a   *)
(*                    rational place P, presented by Groebner relations in    *)
(*                    Miura's (order-domain) form.                            *)
(*                                                                            *)
(* The weighted-order criterion of GroebnerLogPart.m (an ideal a of O is      *)
(* principal iff the least pole order in a equals dim O/a) needs a ring whose *)
(* elements have their poles at ONE rational place P, presented so that       *)
(* leading monomials give pole orders.  A C_ab curve is such a ring in x and  *)
(* Y.  Every curve has one, from Riemann-Roch spaces:                         *)
(*                                                                            *)
(*   1. P.  A rational place: at infinity (m | deg G, lc G an m-th power),  *)
(*      else an ordinary point (a, y0), G(a) = y0^m != 0, off the residue      *)
(*      places when one is found (gbRationalPlace), else a rational root a of  *)
(*      G of multiplicity r prime to m (one totally ramified place: x - a =   *)
(*      c t^m, Y = t^r W(t), W^m = c^r H(a + c t^m), c chosen so that W(0) is   *)
(*      rational), else an ordinary point among the residue places (the       *)
(*      criterion then decides the part of each divisor off P).  At an         *)
(*      ordinary place t = x - a is a local parameter and Y has a power-series *)
(*      expansion there (the Hensel lift of y0).                              *)
(*   2. L(K P), K = 3g + 1.  The fractional ideal of -K P at the finite       *)
(*      places is (x - a)^(-K) I, I = <(x - a)^K, H_K> the ideal of K times   *)
(*      the other places over a (H_K = (Y^m - Phi_K^m)/(Y - Phi_K), Phi_K the *)
(*      lift mod (x - a)^K: ord_Q H_K >= K at Q != P over a, H_K(P) =         *)
(*      m y0^(m-1) != 0).  A basis normal at infinity ([T] Ch 2 Sec 3) gives  *)
(*      the elements regular at infinity: x^j row_i/(x - a)^K, j <= k_i, a    *)
(*      basis of L(K P) (dimension K + 1 - g, asserted).                      *)
(*   3. The Weierstrass semigroup.  Row reduction of the pole parts of the    *)
(*      Laurent expansions at P puts the basis in echelon form by pole order: *)
(*      one element of each pole order s <= K that is a non-gap, leading     *)
(*      coefficient 1.  The minimal generators n_1 < ... < n_s of the         *)
(*      semigroup are all <= 3g (n_1 <= g + 1, conductor <= 2g), so K = 3g+1   *)
(*      sees them all; phi_i is the element of pole order n_i (constant term  *)
(*      0).  The g gaps are asserted.                                         *)
(*   4. Miura's presentation.  The order: weight w(phi_i) = n_i first, ties  *)
(*      broken by the exponent of phi_s, then phi_(s-1), ..., phi_2 (the     *)
(*      smaller wins).  For each non-gap s the STANDARD monomial is the       *)
(*      least monomial of weight s; the standard set is closed under division *)
(*      (if mu nu is least of its weight, so is mu), and the standard         *)
(*      monomials have distinct pole orders, so they are a K-basis of O_P.    *)
(*      Every minimal non-standard monomial mu has a relation                 *)
(*          mu = Sum_s c_s sigma_s + c_0,  sigma_s standard, s <= w(mu),       *)
(*      read off the Laurent expansions by triangular reduction (what is left *)
(*      after removing all poles lies in L(0) = Q, the value at P) and        *)
(*      verified exactly on the curve.  These relations are a Groebner basis  *)
(*      of the kernel of Q[phi] -> O_P with exactly the non-standard          *)
(*      monomials as leading terms: reduction modulo them spans Q[phi]/J by   *)
(*      the standard monomials, which are independent in O_P, so J is the     *)
(*      kernel.  This is asserted (the reduced basis is recomputed and its    *)
(*      leading monomials compared).                                          *)
(*                                                                            *)
(* Then the weighted order on O_P = Q[phi]/I is an order-domain order: the     *)
(* leading monomial of an element in normal form has weight -ord_P, and the   *)
(* criterion applies verbatim.  Residue ideals, built in Q[x, Y] as           *)
(* <A^e, Y - Phi_e>, are carried into O_P by elimination: in                  *)
(*     Q[u, x, Y, phi] / (Y^m - G, d_i phi_i - p_i, u D - 1)  =  S,            *)
(* S = Q[x, Y, 1/D]/(Y^m - G), D the common denominator of the phi_i =        *)
(* p_i/d_i, O_P is a subring of S and S is regular at the residue places (off *)
(* the branch points and off x = a), so the contraction of <A^e, Y - Phi_e> S *)
(* to Q[phi] is the ideal of the same divisor in O_P (gbOPContract).          *)
(*                                                                            *)
(* A curve with no rational ordinary point found (tragerOption                 *)
(* ["OnePointPlaceSearch"] points tried) is declined, "NoRationalPlace": the *)
(* construction over K(P), deg P > 1, would need the decision over a          *)
(* compositum of K(P) with the field of the residues.                         *)
(* ========================================================================== *)

tragerOption["OnePointPlaceSearch"] = 24;

gbModelVarSymbols::usage = "gbModelVarSymbols[s] is the list of the s working variables u1, ..., us of a one-point model's ring (fixed private symbols; public as Trager`u1, ...).";
gbModelVarSymbols[s_Integer] := Table[Symbol["Trager`Private`gbu" <> ToString[i]], {i, s}];

gbPublicModelRules::usage = "gbPublicModelRules[] is the list of rules taking the working variables of the one-point models to the public symbols Trager`u1, Trager`u2, ....";
gbPublicModelRules[] := Table[Symbol["Trager`Private`gbu" <> ToString[i]] -> Symbol["Trager`u" <> ToString[i]], {i, 12}];

(* -------------------------------------------------------------------------- *)
(* The place.                                                                 *)
(* -------------------------------------------------------------------------- *)

gbRationalRoot::usage = "gbRationalRoot[c, m] is a rational y with y^m = c (the positive one when m is even), or None.";
gbRationalRoot[c_, m_Integer] := Module[{p, q, s = 1},
  If[!rationalNumberQ[c] || c === 0, Return[None, Module]];
  If[c < 0, If[EvenQ[m], Return[None, Module], s = -1]];
  p = Abs[Numerator[c]]^(1/m); q = Denominator[c]^(1/m);
  If[IntegerQ[p] && IntegerQ[q], s p/q, None]];

gbRationalPlace::usage = "gbRationalPlace[m, G, x, avoid] is {a, y0}: the first a in 0, 1, -1, 2, -2, ... (tragerOption[\"OnePointPlaceSearch\"] values) with G(a) = y0^m != 0 for a rational y0 and avoid(a) != 0 -- a rational ordinary place (a, y0) of Y^m = G off the roots of avoid; None when there is none among them.";
gbRationalPlace[m_Integer, G_, x_Symbol, avoid_] := Module[{y0},
  Do[
    If[(avoid /. x -> a) =!= 0,
      y0 = gbRationalRoot[G /. x -> a, m];
      If[y0 =!= None, Return[{a, y0}, Module]]],
    {a, gbRationalCandidates[tragerOption["OnePointPlaceSearch"]]}];
  None];

gbRationalCandidates::usage = "gbRationalCandidates[h] is the list of the rational numbers p/q of height max(|p|, q) <= h, by increasing height (0, 1, -1, 2, -2, 1/2, -1/2, ...).";
gbRationalCandidates[h_Integer] := gbRationalCandidates[h] = DeleteDuplicates[Join[{0},
  Flatten[Table[Select[Flatten[{#, -#} & /@ Join[Table[H/q, {q, 1, H}], Table[p/H, {p, 1, H - 1}]]],
    Max[Abs[Numerator[#]], Denominator[#]] === H &], {H, 1, h}]]]];

(* -------------------------------------------------------------------------- *)
(* Laurent expansions at P.                                                   *)
(* -------------------------------------------------------------------------- *)

gbSerTimes::usage = "gbSerTimes[a, b, n] is the product of the truncated power series with coefficient lists a and b, to n coefficients.";
gbSerTimes[a_List, b_List, n_Integer] := Table[
  Sum[If[i <= Length[a] && k - i + 1 <= Length[b] && k - i + 1 >= 1, a[[i]] b[[k - i + 1]], 0], {i, 1, Min[k, Length[a]]}],
  {k, 1, n}];

gbSerInverse::usage = "gbSerInverse[u, n] is the inverse of the power series u (u[[1]] != 0) to n coefficients.";
gbSerInverse[u_List, n_Integer] := Module[{v = Table[0, {n}], uu = PadRight[u, n]},
  v[[1]] = 1/uu[[1]];
  Do[v[[k]] = -Sum[uu[[i]] v[[k - i + 1]], {i, 2, k}]/uu[[1]], {k, 2, n}];
  v];

gbSerOf::usage = "gbSerOf[p, t, n] is the coefficient list of the polynomial p(t), truncated or padded to n coefficients.";
gbSerOf[p_, t_Symbol, n_Integer] := PadRight[Take[CoefficientList[Expand[p], t], UpTo[n]], n];

gbJet::usage = "gbJet[e, x, Y, place, lo, hi] is the list of the Laurent coefficients of t^lo, ..., t^hi (t = x - a) of the function e (an expression in x and Y, with a denominator free of Y) at the place place = <|\"a\", \"Yser\" -> the expansion of Y as a coefficient list, \"m\", \"G\"|> (the Yser must have at least hi - lo + 1 coefficients more than the pole order of e). Exact rational arithmetic.";
gbJet[e_, x_Symbol, Y_Symbol, pl_Association, lo_Integer, hi_Integer] := Module[
  {t = Unique["gbt"], tg, num, den, denT, cl, v, u, n, Ys, numT, pw, res, xs},
  tg = Together[e];
  num = Numerator[tg]; den = Denominator[tg];
  If[!FreeQ[den, Y], throwInternal["OnePointJetDenominator", <|"e" -> e|>]];
  (* x in the local parameter: a + t at an ordinary place, a + c t^m at a
     totally ramified one *)
  xs = pl["a"] + Lookup[pl, "c", 1] t^Lookup[pl, "e", 1];
  denT = Expand[den /. x -> xs];
  cl = CoefficientList[denT, t];
  v = LengthWhile[cl, # === 0 &];
  u = Drop[cl, v];
  n = hi + v + 1;
  If[n <= 0, Return[Table[0, {hi - lo + 1}], Module]];
  Ys = PadRight[Take[pl["Yser"], UpTo[n]], n];
  If[Length[pl["Yser"]] < n, throwInternal["OnePointJetPrecision", <|"need" -> n, "have" -> Length[pl["Yser"]]|>]];
  numT = Table[0, {n}];
  pw = UnitVector[n, 1];
  Do[
    With[{c = Coefficient[Expand[num], Y, j]},
      If[c =!= 0, numT += gbSerTimes[gbSerOf[c /. x -> xs, t, n], pw, n]]];
    pw = gbSerTimes[pw, Ys, n],
    {j, 0, Exponent[num, Y]}];
  res = gbSerTimes[numT, gbSerInverse[u, n], n];
  Table[If[k + v < 0, 0, res[[k + v + 1]]], {k, lo, hi}]];

gbPlaceRecord::usage = "gbPlaceRecord[m, G, x, a, y0, n] is the place record of gbJet for the ordinary place (a, y0) of Y^m = G, with the expansion of Y at it to n coefficients (Hensel lift, henselRoot).";
gbPlaceRecord[m_Integer, G_, x_Symbol, a_, y0_, n_Integer] := Module[{t = Unique["gbt"], Phi},
  Phi = If[n <= 1, y0, henselRoot[fieldQ[], G, m, y0, x - a, n, x]];
  <|"a" -> a, "y0" -> y0, "m" -> m, "G" -> G, "Yser" -> gbSerOf[Phi /. x -> a + t, t, n]|>];
gbPlaceRecord[m_Integer, G_, x_Symbol, {"Branch", a_, r_Integer}, n_Integer] := Module[
  {t = Unique["gbt"], H, k, c, w0, Q, W},
  (* G = (x - a)^r H, gcd(r, m) = 1: the single place over a, totally ramified;
     x - a = c t^m, Y = t^r W(t), W^m = c^r H(a + c t^m), c = H(a)^k with
     k r = -1 mod m so that W(0) = H(a)^((k r + 1)/m) is rational *)
  H = Cancel[G/(x - a)^r];
  k = SelectFirst[Range[1, m], Mod[# r + 1, m] === 0 &];
  c = (H /. x -> a)^k;
  w0 = (H /. x -> a)^((k r + 1)/m);
  Q = gbSerOf[Expand[c^r (H /. x -> a + c t^m)], t, n];
  W = PadRight[{w0}, n];
  Do[W = W - gbSerTimes[gbSerTimes[gbSerTimes[Fold[gbSerTimes[#1, W, n] &, W, Range[m - 1]] - Q, {1}, n], {1}, n],
        gbSerInverse[m Fold[gbSerTimes[#1, W, n] &, UnitVector[n, 1], Range[m - 1]], n], n], {Ceiling[Log[2, n]] + 2}];
  <|"a" -> a, "c" -> c, "e" -> m, "r" -> r, "m" -> m, "G" -> G, "Yser" -> PadRight[Join[Table[0, {r}], W], n + r][[1 ;; n]]|>];

(* -------------------------------------------------------------------------- *)
(* L(K P) and the Weierstrass semigroup.                                      *)
(* -------------------------------------------------------------------------- *)

gbLSpace::usage = "gbLSpace[B, a, y0, K] is a Q-basis of the Riemann-Roch space L(K P), P the ordinary place (a, y0) of the curve of the radical record B: the elements x^j row_i/(x - a)^K (j <= k_i) of the fractional ideal (x - a)^(-K) <(x - a)^K, H_K>, normalised at infinity (normalizeAtInfinity), as expressions in x and the curve generator gbYSymbol.";
gbLSpace[B_Association, {"Branch", a_, r_}, K_Integer] := Module[{F = fieldQ[], x = B["x"], I, nrm, els = {}},
  If[K === 0, Return[{1}, Module]];
  I = placeIdealPower[F, B, a, -K];
  nrm = normalizeAtInfinity[F, B, I["M"], I["den"], x];
  Do[
    If[nrm["k"][[i]] >= 0,
      Do[AppendTo[els, Together[x^j afToY[B, nrm["rows"][[i]], gbYSymbol]/I["den"]]], {j, 0, nrm["k"][[i]]}]],
    {i, Length[nrm["rows"]]}];
  els];
gbLSpace[B_Association, a_, y0_, K_Integer] := Module[
  {F = fieldQ[], x = B["x"], m = B["m"], Phi, H, coords, I, den, nrm, els = {}},
  If[K === 0, Return[{1}, Module]];
  Phi = henselRoot[F, B["G"], m, y0, x - a, K, x];
  (* H_K = Sum_j Y^j Phi^(m-1-j) mod (x - a)^K, on the basis: Y^j = d_j w_j *)
  H = Table[kRem[F, kc[F, Phi^(m - 1 - j)], kc[F, (x - a)^K], x], {j, 0, m - 1}];
  coords = Table[kc[F, H[[j + 1]] B["d"][[j + 1]]], {j, 0, m - 1}];
  I = idealFromGenerators[F, B, {PadRight[{kc[F, (x - a)^K]}, m], coords}];
  den = Expand[(x - a)^K];
  nrm = normalizeAtInfinity[F, B, I["M"], den, x];
  Do[
    If[nrm["k"][[i]] >= 0,
      Do[AppendTo[els, Together[x^j afToY[B, nrm["rows"][[i]], gbYSymbol]/den]], {j, 0, nrm["k"][[i]]}]],
    {i, Length[nrm["rows"]]}];
  els];

gbSemigroupGenerators::usage = "gbSemigroupGenerators[nongaps] is the list of the minimal generators of the numerical semigroup whose positive elements up to the bound are nongaps (sorted): the elements that are not a sum of two smaller positive ones.";
gbSemigroupGenerators[nongaps_List] := Module[{gens = {}, reach},
  Do[
    reach = AnyTrue[Select[nongaps, 0 < # < s &], MemberQ[nongaps, s - #] &];
    If[!reach, AppendTo[gens, s]],
    {s, Select[nongaps, # > 0 &]}];
  gens];

(* -------------------------------------------------------------------------- *)
(* Monomials, the order and Miura's relations.                                *)
(* -------------------------------------------------------------------------- *)

gbOPWeightMatrix::usage = "gbOPWeightMatrix[ns, k] is the weight matrix of the order of a one-point model with weights ns = {n_1, ..., n_s} on {u_1, ..., u_s, t_1, ..., t_k}: the weight row, then the exponents of u_s, u_(s-1), ..., u_2 (ties: the smaller wins), then the t_i (a lower block). Nonsingular (determinant n_1).";
gbOPWeightMatrix[ns_List, k_Integer] := Module[{s = Length[ns], d},
  d = s + k;
  Join[{Join[ns, Table[0, {k}]]}, Table[UnitVector[d, i], {i, s, 2, -1}], Table[UnitVector[d, s + i], {i, k}]]];

gbMonomialsUpTo::usage = "gbMonomialsUpTo[ns, W] is the list of the exponent vectors alpha with ns . alpha <= W.";
gbMonomialsUpTo[ns_List, W_Integer] := Module[{rec},
  rec[i_, rest_] := If[i > Length[ns], {{}},
    Flatten[Table[Prepend[#, e] & /@ rec[i + 1, rest - e ns[[i]]], {e, 0, Quotient[rest, ns[[i]]]}], 1]];
  rec[1, W]];

gbOPKeyLess::usage = "gbOPKeyLess[a, b] is True when the exponent vector a is below b among monomials of the same weight in the one-point order: the exponent of u_s decides first, then u_(s-1), ..., u_2.";
gbOPKeyLess[a_List, b_List] := gbKeyGreater[Reverse[Rest[b]], Reverse[Rest[a]]];

gbOPStandard::usage = "gbOPStandard[ns, W] is <|weight -> the standard monomial of that weight|> for the weights <= W: the least monomial of each weight in the one-point order.";
gbOPStandard[ns_List, W_Integer] := Module[{mons = gbMonomialsUpTo[ns, W]},
  Association[KeyValueMap[#1 -> Fold[If[gbOPKeyLess[#2, #1], #2, #1] &, First[#2], Rest[#2]] &,
    GroupBy[mons, ns . # &]]]];

gbSerLaurentTimes::usage = "gbSerLaurentTimes[{va, a, pa}, {vb, b, pb}] multiplies two truncated Laurent series given as {lowest exponent, coefficient list, highest exponent known}: the product, known up to min(pa + vb, pb + va).";
gbSerLaurentTimes[{va_, a_List, pa_}, {vb_, b_List, pb_}] := Module[{v = va + vb, p = Min[pa + vb, pb + va], n},
  n = p - v + 1;
  {v, gbSerTimes[a, b, n], p}];

gbSerCoefficient::usage = "gbSerCoefficient[{v, c, p}, k] is the coefficient of t^k of the truncated Laurent series (an internal error past its precision).";
gbSerCoefficient[{v_, c_List, p_}, k_Integer] := Which[
  k > p, throwInternal["OnePointSeriesPrecision"],
  k < v, 0,
  k - v + 1 > Length[c], 0,
  True, c[[k - v + 1]]];

gbOnePointCore::usage = "gbOnePointCore[m, G, x, a, y0] computes the one-point model of Y^m = G at the ordinary rational place (a, y0): genus, the basis of L((3g+1) P), the semigroup, the functions phi_i, the standard monomials and Miura's relations (verified on the curve, and as a Groebner basis). An Association (see gbOnePointModel).";
gbOnePointCore[m_Integer, G_, x_Symbol, a_, y0_] := gbOnePointCore[m, G, x, a, y0, None];
gbOnePointCore[m_Integer, G_, x_Symbol, a_, y0_, branch_] := Module[
  {B = curveBasis[m, G, x], g, K, Lb, pl0, jets, V, R, nongaps = {}, elts = <||>, gens, gaps, cond, ns, s, us, phis,
   Wb, pl, phiSer, std, monSer, nonstd, minNon, rels = {}, W, gb, leads, Y = gbYSymbol, tries = 0, ok = False, out},
  g = curveGenus[m, G, x];
  K = 3 g + 1;
  Lb = If[branch === None, gbLSpace[B, a, y0, K], gbLSpace[B, branch, K]];
  If[Length[Lb] =!= K + 1 - g, throwInternal["OnePointLSpaceDimension", <|"dim" -> Length[Lb], "K" -> K, "g" -> g|>]];
  pl0 = If[branch === None, gbPlaceRecord[m, G, x, a, y0, 2 K + 2], gbPlaceRecord[m, G, x, branch, (m + 1) (2 K + 2)]];
  jets = gbJet[#, x, Y, pl0, -K, 0] & /@ Lb;
  (* echelon by pole order: columns t^-K .. t^-1, then the combination *)
  V = MapThread[Join, {jets[[All, 1 ;; K]], IdentityMatrix[Length[Lb]]}];
  R = RowReduce[V];
  Do[
    With[{piv = LengthWhile[R[[r, 1 ;; K]], # === 0 &]},
      If[piv < K,
        With[{sord = K - piv}, AppendTo[nongaps, sord];
          elts[sord] = Together[R[[r, K + 1 ;;]] . Lb]]]],
    {r, Length[R]}];
  nongaps = Sort[nongaps];
  gaps = Complement[Range[1, Max[2 g - 1, 0]], nongaps];
  If[Length[gaps] =!= g || Length[Select[Range[1, K], !MemberQ[nongaps, #] &]] =!= g,
    throwInternal["OnePointGaps", <|"nongaps" -> nongaps, "g" -> g|>]];
  cond = If[gaps === {}, 0, Max[gaps] + 1];
  ns = gbSemigroupGenerators[nongaps];
  s = Length[ns];
  us = gbModelVarSymbols[s];
  (* phi_i: the element of pole order n_i, constant term 0 *)
  phis = Table[With[{e = elts[ns[[i]]]}, Together[e - Last[gbJet[e, x, Y, pl0, 0, 0]]]], {i, s}];
  Wb = 2 (cond + Max[ns]);
  While[!ok,
    If[++tries > 3, throwInternal["OnePointRelations", <|"ns" -> ns|>]];
    pl = If[branch === None, gbPlaceRecord[m, G, x, a, y0, Wb + Max[ns] + 2],
      gbPlaceRecord[m, G, x, branch, (m + 1) (Wb + Max[ns] + 2)]];
    phiSer = Table[{-ns[[i]], gbJet[phis[[i]], x, Y, pl, -ns[[i]], Wb], Wb}, {i, s}];
    std = gbOPStandard[ns, Wb];
    If[Sort[Keys[std]] =!= Select[Range[0, Wb], # === 0 || MemberQ[nongaps, #] || # > K &],
      throwInternal["OnePointStandardWeights", <|"weights" -> Keys[std]|>]];
    (* the Laurent series of the monomials, by products of the phi_i *)
    monSer = <|Table[0, {s}] -> {0, {1}, Wb}|>;
    Module[{ser},
      ser[al_List] := ser[al] = If[Total[al] === 0, {0, {1}, Wb},
        With[{i = SelectFirst[Range[s], al[[#]] > 0 &]},
          gbSerLaurentTimes[ser[al - UnitVector[s, i]], phiSer[[i]]]]];
      nonstd = Select[gbMonomialsUpTo[ns, Wb], std[ns . #] =!= # &];
      minNon = Select[nonstd, Function[al, AllTrue[Select[Range[s], al[[#]] > 0 &], std[ns . (al - UnitVector[s, #])] === al - UnitVector[s, #] &]]];
      rels = Table[
        Module[{w = ns . mu, r = ser[mu], cs = <||>, c0},
          Do[
            With[{c = gbSerCoefficient[r, -k]},
              If[c =!= 0,
                If[!KeyExistsQ[std, k], throwInternal["OnePointGapCoefficient", <|"mu" -> mu, "k" -> k|>]];
                cs[k] = c;
                r = {r[[1]], r[[2]] - c PadRight[Join[Table[0, {ser[std[k]][[1]] - r[[1]]}], ser[std[k]][[2]]], Length[r[[2]]]],
                  Min[r[[3]], ser[std[k]][[3]]]}]],
            {k, w, 1, -1}];
          c0 = gbSerCoefficient[r, 0];
          Expand[Times @@ (us^mu) - Total[KeyValueMap[#2 Times @@ (us^std[#1]) &, cs]] - c0]],
        {mu, minNon}]];
    (* the relations hold on the curve (exact) *)
    Do[
      With[{num = Numerator[Together[rel /. Thread[us -> phis]]]},
        If[Expand[PolynomialRemainder[Expand[num], Y^m - G, Y]] =!= 0, throwInternal["OnePointRelationFalse", <|"rel" -> rel|>]]],
      {rel, rels}];
    W = gbOPWeightMatrix[ns, 0];
    gb = If[rels === {}, {}, gbBasis[rels, us, W]];
    leads = gbLeadExponent[#, us, W] & /@ gb;
    If[Sort[leads] === Sort[minNon], ok = True, Wb = 2 Wb]];
  (* each phi_i scaled to a primitive integral numerator over a primitive
     denominator (x + y, not (x + y)/2): the relations follow by u_i -> u_i/lambda_i *)
  Module[{lam = gbPrimitiveScale /@ phis},
    phis = Together[lam phis];
    If[gb =!= {}, gb = gbBasis[Expand[gb /. Thread[us -> us/lam]], us, W]];
    Do[
      With[{num = Numerator[Together[rel /. Thread[us -> phis]]]},
        If[Expand[PolynomialRemainder[Expand[num], Y^m - G, Y]] =!= 0, throwInternal["OnePointRelationFalse", <|"rel" -> rel|>]]],
      {rel, gb}]];
  out = <|"Type" -> "OnePoint", "m" -> m, "G" -> Expand[G], "x" -> x, "Place" -> {a, y0}, "Branch" -> branch, "PlaceDegree" -> 1, "Genus" -> g,
    "Semigroup" -> ns, "Gaps" -> gaps, "Conductor" -> cond, "Vars" -> us, "Weights" -> ns, "Relations" -> gb,
    "RelationLeads" -> leads, "Functions" -> phis,
    "Num" -> Map[Numerator, phis], "Den" -> Map[Denominator, phis],
    "DenAll" -> Fold[PolynomialLCM, 1, Map[Denominator, phis]]|>;
  out];

gbPrimitiveScale::usage = "gbPrimitiveScale[e] is the rational lambda > 0 for which lambda e = N/D with N and D polynomials of integer coefficients, each of content 1.";
gbPrimitiveScale[e_] := Module[{tg = Together[e], cont},
  cont[p_] := With[{cs = Select[Flatten[{CoefficientRules[Expand[p], Variables[p]][[All, 2]]}], # =!= 0 &]},
    If[cs === {}, 1, (GCD @@ Numerator[cs])/(LCM @@ Denominator[cs])]];
  Abs[cont[Denominator[tg]]/cont[Numerator[tg]]]];

gbOnePointModel::usage = "gbOnePointModel[m, G, x, avoid] is the one-point model of the curve Y^m = G(x) (radical record conventions: G a polynomial over Q, Y^m - G absolutely irreducible) at the first rational ordinary place (a, y0) off the roots of the polynomial avoid (gbRationalPlace): <|\"Type\" -> \"OnePoint\", \"Place\" -> {a, y0}, \"Genus\", \"Semigroup\" (the minimal generators n_i of the Weierstrass semigroup at P), \"Gaps\", \"Vars\" (the variables u_i), \"Weights\" (n_i), \"Functions\" (phi_i, expressions in x and the curve generator, ord_P phi_i = -n_i), \"Relations\" (the reduced Groebner basis of the relations in Miura's form), \"RelationLeads\", \"Num\", \"Den\", \"DenAll\"|>. A Decline \"NoRationalPlace\" when no place is found.";
gbOnePointModel[m_Integer, G_, x_Symbol, avoid_] := Module[{pl, key, n = Exponent[G, x], y0, z = Unique["gbz"], Gz, core, Y = gbYSymbol, k, fs},
  If[!AllTrue[CoefficientList[G, x], rationalNumberQ], throwDecline["Groebner: the curve is not over Q", <|"gbReason" -> "ConstantField"|>]];
  (* a rational place at infinity first (no residue lies there: the frame is
     regular at infinity): m | deg G and lc(G) an m-th power; in z = 1/x,
     Y1 = Y/x^k (k = deg G/m) it is the ordinary point (0, lc^(1/m)) of
     Y1^m = z^(deg G) G(1/z) *)
  If[Mod[n, m] === 0 && (y0 = gbRationalRoot[Coefficient[G, x, n], m]) =!= None,
    Return[gbOnePointAtInfinity[m, G, x, y0], Module]];
  pl = gbRationalPlace[m, G, x, avoid];
  (* else a rational branch point a of multiplicity r prime to m: one place,
     totally ramified (residues never lie at branch points) *)
  If[pl === None,
    With[{br = SelectFirst[Select[tragerFactorList[G], Exponent[#[[1]], x] === 1 && GCD[#[[2]], m] === 1 &], True &, None]},
      If[br =!= None,
        With[{a = -Coefficient[br[[1]], x, 0]/Coefficient[br[[1]], x, 1]},
          key = {m, Expand[G], x, {"Branch", a}};
          If[!KeyExistsQ[gbOnePointMemo, key], gbOnePointMemo[key] = gbOnePointCore[m, G, x, a, 0, {"Branch", a, br[[2]]}]];
          Return[gbOnePointMemo[key], Module]]]]];
  (* else a rational ordinary place among the residue places: the criterion
     works on the divisor off P, whatever its degree (gbDivisorIdealModel
     drops P's coefficient) *)
  If[pl === None && avoid =!= 1, pl = gbRationalPlace[m, G, x, 1]];
  If[pl === None,
    throwDecline["Groebner: no rational place found off the residue divisors (the construction over K(P), deg P > 1, is not implemented)",
      <|"gbReason" -> "NoRationalPlace"|>]];
  key = {m, Expand[G], x, pl};
  If[!KeyExistsQ[gbOnePointMemo, key], gbOnePointMemo[key] = gbOnePointCore[m, G, x, pl[[1]], pl[[2]]]];
  gbOnePointMemo[key]];
gbOnePointMemo = <||>;

gbOnePointAtInfinity::usage = "gbOnePointAtInfinity[m, G, x, y0] is the one-point model of Y^m = G (m | deg G, y0^m = lc G, y0 rational) at the place at infinity where Y/x^(deg G/m) -> y0: in z = 1/x, Y1 = Y/x^k (k = deg G/m) the ordinary point (0, y0) of Y1^m = z^(deg G) G(1/z), the functions taken back to x and Y.";
gbOnePointAtInfinity[m_Integer, G_, x_Symbol, y0_] := Module[{key = {m, Expand[G], x, {Infinity, y0}}, n = Exponent[G, x], k, z = Unique["gbz"], Gz, core, fs, Y = gbYSymbol},
  If[!KeyExistsQ[gbOnePointMemo, key],
    k = n/m;
    Gz = Expand[z^n (G /. x -> 1/z)];
    core = gbOnePointCore[m, Gz, z, 0, y0];
    (* the functions back in x: z -> 1/x, Y1 -> Y/x^k; integral over Q[x]
       (their only pole is at infinity), denominators from the basis *)
    fs = Together[gbPrimitiveScale[#] #] & /@ (Together[# /. {z -> 1/x, Y -> Y/x^k}] & /@ core["Functions"]);
    Module[{lam = Together[fs/(Together[# /. {z -> 1/x, Y -> Y/x^k}] & /@ core["Functions"])], W = gbOPWeightMatrix[core["Weights"], 0], us = core["Vars"]},
      gbOnePointMemo[key] = Join[core, <|"G" -> Expand[G], "x" -> x, "Place" -> {Infinity, y0}, "PlaceChart" -> {k, z, Gz},
        "Functions" -> fs, "Num" -> Map[Numerator, fs], "Den" -> Map[Denominator, fs],
        "Relations" -> If[core["Relations"] === {}, {}, gbBasis[Expand[core["Relations"] /. Thread[us -> us/lam]], us, W]],
        "DenAll" -> Fold[PolynomialLCM, 1, Map[Denominator, fs]]|>]]];
  gbOnePointMemo[key]];

(* -------------------------------------------------------------------------- *)
(* Ideals of O_P from ideals of Q[x, Y]: the contraction by elimination.      *)
(* -------------------------------------------------------------------------- *)

(* The ideal of a divisor D of O_P, supported off P and off the poles of the  *)
(* u_i, is the kernel of O_P -> O_P/I(D), and O_P/I(D) = S/J(D) is a finite   *)
(* algebra we can compute in: for D = Sum e_i Delta(alpha_i) with the A_i     *)
(* coprime it is F[x]/(M), M = Prod A_i^e_i, with Y -> Phi.  The kernel of a  *)
(* map from a polynomial ring onto a finite algebra has its reduced Groebner  *)
(* basis computed by linear algebra alone, monomials taken in increasing      *)
(* order (Buchberger-Moeller; Faugere-Gianni-Lazard-Mora): each new monomial  *)
(* is either independent of the images of the standard monomials found so far *)
(* (a new standard monomial) or the dependency is a basis element.  The same  *)
(* routine gives the ideal quotient (g a : b) as the kernel of f -> (f h_j    *)
(* mod g a)_j over the generators h_j of b.  An elimination Groebner basis    *)
(* over Q[s, x, Y, u] did the same job about a thousand times slower on the   *)
(* order-8 divisor of x/Sqrt[x^4 + 10 x^2 - 96 x - 71].                        *)

gbSparseReduce::usage = "gbSparseReduce[v, comb, rows] reduces the sparse vector v (an Association key -> coefficient over Q) and its combination comb by the echelon rows {pivot, row, rowcomb} (each row normalised at its pivot, zero at the pivots of the rows before it), in order: {v', comb'} with v' zero at every pivot.";
gbSparseReduce[v0_Association, comb0_Association, rows_List] := Module[{v = v0, comb = comb0, c},
  Do[
    c = Lookup[v, Key[rw[[1]]], 0];
    If[c =!= 0,
      v = Select[Merge[{v, -c rw[[2]]}, Total], # =!= 0 &];
      comb = Select[Merge[{comb, -c rw[[3]]}, Total], # =!= 0 &]],
    {rw, rows}];
  {v, comb}];

gbBMKernel::usage = "gbBMKernel[vars, W, one, mul, vec, maxStd] is the reduced Groebner basis (order W, a weight matrix on vars) of the kernel of a ring map from Q[vars] onto a finite-dimensional algebra (Buchberger-Moeller): one is the image of 1, mul[img, i] the image times the image of vars[[i]], vec[img] its coordinates as a sparse Association over Q. Monomials are taken in increasing order; a monomial whose image is a combination of the images of the standard monomials before it gives a basis element. {basis, number of standard monomials}; an internal error past maxStd standard monomials (not a finite algebra).";
gbBMKernel[vars_List, W_List, one_, mul_, vec_, maxStd_Integer] := Module[
  {n = Length[vars], cand, seen = <||>, imgs = <||>, rows = {}, G = {}, leads = {}, nstd = 0, mu, par, img, v, comb, p, c, key},
  key[e_] := W . e;
  cand = <|Table[0, {n}] -> None|>;
  While[Length[cand] > 0,
    mu = First[Keys[cand]];
    Do[If[gbKeyGreater[key[mu], key[k]], mu = k], {k, Keys[cand]}];
    par = cand[mu]; cand = KeyDrop[cand, {mu}];
    If[KeyExistsQ[seen, mu] || AnyTrue[leads, Function[l, And @@ Thread[mu >= l]]], Continue[]];
    seen[mu] = True;
    img = If[par === None, one, mul[imgs[mu - UnitVector[n, par]], par]];
    {v, comb} = gbSparseReduce[vec[img], <|mu -> 1|>, rows];
    If[Length[v] === 0,
      AppendTo[G, Expand[Total[KeyValueMap[#2 Times @@ (vars^#1) &, comb]]]];
      AppendTo[leads, mu],
      p = First[Keys[v]]; c = v[p];
      AppendTo[rows, {p, v/c, comb/c}];
      imgs[mu] = img;
      If[++nstd > maxStd, throwInternal["OnePointKernelNotFinite", <|"max" -> maxStd|>]];
      Do[With[{nx = mu + UnitVector[n, i]}, If[!KeyExistsQ[seen, nx] && !KeyExistsQ[cand, nx], cand[nx] = i]], {i, n}]]];
  {SortBy[G, key[gbLeadExponent[#, vars, W]] &], nstd}];

gbOPContract::usage = "gbOPContract[model, F, {M, Phi}] is the reduced basis (variables u_i and the field generator, weighted order) of the ideal of O_P of the divisor whose ideal in S = F[x, Y, 1/D]/(Y^m - G) is <M, Y - Phi> (M in F[x] prime to D, Phi in F[x]): the kernel of u_i -> phi_i(x, Phi) mod M (and t -> t) by gbBMKernel, over Q with the field generator as a variable. It is the ideal of that divisor of O_P (O_P/I(D) = S/J(D) = F[x]/(M)).";
gbOPContract[model_Association, F_Association, {M0_, Phi_}] := gbOPContract[model, F, {M0, Phi}, None];
gbOPContract[model_Association, F_Association, {M0_, Phi_}, local_] := Module[
  {x = model["x"], Y = gbYSymbol, us = model["Vars"], tv, M, d, vimg, vars, W, one, mul, vec, k, dm},
  M = kc[F, M0];
  tv = If[F["Type"] === "NF", {F["t"]}, {}];
  k = Length[tv];
  d = Exponent[M, x];
  dm = If[F["Type"] === "NF", Exponent[F["mu"], F["t"]], 1];
  vimg = If[local === None,
    MapThread[Function[{num, den},
      With[{inv = kInvMod[F, kRem[F, kc[F, den], M, x], M, x]},
        If[inv === None, throwInternal["OnePointPlaceAtPole", <|"M" -> M|>]];
        kRem[F, kc[F, kRem[F, kc[F, num /. Y -> Phi], M, x] inv], M, x]]],
      {model["Num"], model["Den"]}],
    (* places over a root of the denominators (the x of P): local = {Mx, PhiX,
       Dp}, Mx = M Dp, PhiX the lift of Y modulo Mx, Dp the part of the
       denominators at the roots of M.  phi_i = num_i/den_i is regular at
       these places, so num_i(x, PhiX) is divisible there by s_i = gcd(den_i,
       Dp) to the precision of Mx, and phi_i = (num_i(x, PhiX)/s_i) /
       (den_i/s_i) modulo M, the second factor a unit there *)
    MapThread[Function[{num, den},
      With[{sI = kGCD[F, kc[F, den], local[[3]], x]},
        With[{r = kRem[F, kc[F, num /. Y -> local[[2]]], local[[1]], x], dq = kExactQuo[F, kc[F, den], sI, x]},
          With[{qr = kDivRem[F, r, sI, x], inv = kInvMod[F, kRem[F, dq, M, x], M, x]},
            If[!kZeroQ[F, qr[[2]]], throwInternal["OnePointLocalImage", <|"M" -> M|>]];
            If[inv === None, throwInternal["OnePointPlaceAtPole", <|"M" -> M|>]];
            kRem[F, kc[F, kRem[F, qr[[1]], M, x] inv], M, x]]]]],
      {model["Num"], model["Den"]}]];
  vimg = Join[vimg, tv];
  vars = Join[us, tv];
  W = gbOPWeightMatrix[model["Weights"], k];
  one = 1;
  mul = Function[{p, i}, kRem[F, kc[F, p vimg[[i]]], M, x]];
  vec = Function[p, Association[Select[CoefficientRules[Expand[p], Join[{x}, tv]], #[[2]] =!= 0 &]]];
  First[gbBMKernel[vars, W, one, mul, vec, d dm]]];

gbOPColon::usage = "gbOPColon[ga, b, vars, W, maxStd] is the reduced basis of the ideal quotient ga : b in Q[vars] (order W), ga a Groebner basis of an ideal of finite codimension: the kernel of f -> (f h mod ga)_h, h over the generators of b, by gbBMKernel (normal forms by PolynomialReduce).";
gbOPColon[ga_List, b_List, vars_List, W_List, maxStd_Integer] := Module[{nf, hs = b, one, mul, vec},
  nf[p_] := Last[PolynomialReduce[Expand[p], ga, vars, MonomialOrder -> W]];
  one = nf /@ hs;
  mul = Function[{img, i}, nf[vars[[i]] #] & /@ img];
  vec = Function[img, Association[Flatten[MapIndexed[Function[{p, j}, ({First[j], #[[1]]} -> #[[2]]) & /@
      Select[CoefficientRules[Expand[p], vars], #[[2]] =!= 0 &]], img], 1]]];
  First[gbBMKernel[vars, W, one, mul, vec, maxStd]]];

gbCRTPlaceGenerators::usage = "gbCRTPlaceGenerators[F, ctx, alphas, es] is the list of generators (in x and the curve generator) of the ideal of Sum_i es_i Delta(alphas_i) (es_i >= 0) in F[x, Y]/(Y^m - G) localised off the branch points: <Prod A_i^e_i, Y - Phi> with Phi = Phi_(e_i) mod A_i^e_i by the Chinese remainder theorem when the A_i are pairwise coprime, else the products of the place generators; with its degree. {{}, 0} for the zero divisor.";
gbCRTPlaceGenerators[F_Association, ctx_Association, alphas_List, es_List] := Module[
  {Y = gbYSymbol, x = ctx["B"]["x"], pcs = {}, deg = 0, Ms, Ps, M, Phi, coprime},
  Do[If[es[[i]] > 0,
      With[{pg = gbPlaceGenerators[F, ctx, alphas[[i]], es[[i]], Y]},
        If[pg[[1]] =!= {}, AppendTo[pcs, pg[[1]]]; deg += pg[[2]]]]],
    {i, Length[alphas]}];
  If[pcs === {}, Return[{{}, 0}, Module]];
  If[Length[pcs] === 1, Return[{pcs[[1]], deg}, Module]];
  Ms = pcs[[All, 1]]; Ps = (Y - pcs[[All, 2]]);
  coprime = AllTrue[Subsets[Range[Length[Ms]], {2}], kDeg[F, kGCD[F, Ms[[#[[1]]]], Ms[[#[[2]]]], x], x] === 0 &];
  If[!coprime, Return[{Fold[Flatten[Outer[Times, #1, #2]] &, pcs], deg}, Module]];
  M = Ms[[1]]; Phi = Ps[[1]];
  Do[
    With[{eg = kExtGCD[F, M, Ms[[i]], x]},
      (* eg = {1, s, t}: s M + t Mi = 1, Phi' = Phi t Mi + Pi s M *)
      Phi = kRem[F, kc[F, Phi eg[[3]] Ms[[i]] + Ps[[i]] eg[[2]] M], kc[F, M Ms[[i]]], x];
      M = kc[F, M Ms[[i]]]],
    {i, 2, Length[Ms]}];
  {{M, Y - Phi}, deg}];

(* -------------------------------------------------------------------------- *)
(* The public record (Trager`OnePointModel).                                  *)
(* -------------------------------------------------------------------------- *)

gbOnePointModelPublic::usage = "gbOnePointModelPublic[eq, x, y] is the value of Trager`OnePointModel for the curve eq (y^m == G(x)): the C_ab model when the curve is of C_ab type (gbCabModel), else the one-point model at the first rational place (at infinity, else an ordinary point), as the record of gbModelRecord with the curve generator y; a Decline record otherwise.";
gbOnePointModelPublic[eq_, x_Symbol, y_Symbol] := gbOnePointModelPublic[eq, x, y, Automatic];
gbOnePointModelPublic[eq_, x_Symbol, y_Symbol, place_] := Module[{lhs, rhs, m, G, md, rec, fl},
  {lhs, rhs} = Which[
    MatchQ[eq, _Equal] && MatchQ[eq[[1]], y^_Integer], {eq[[1]], eq[[2]]},
    MatchQ[eq, _Equal] && MatchQ[eq[[2]], y^_Integer], {eq[[2]], eq[[1]]},
    True, {None, None}];
  If[lhs === None, Return[gbDeclineRecord["Curve", "the curve is not given as y^m == G(x)"], Module]];
  m = lhs[[2]]; G = Expand[rhs];
  If[m < 2 || !PolynomialQ[G, x] || !FreeQ[G, y] || !AllTrue[CoefficientList[G, x], rationalNumberQ] || Exponent[G, x] < 1,
    Return[gbDeclineRecord["Curve", "G is not a non-constant polynomial in x over Q"], Module]];
  fl = Select[tragerFactorList[G], !FreeQ[#[[1]], x] &];
  If[GCD @@ Append[fl[[All, 2]], m] =!= 1 || AnyTrue[fl[[All, 2]], # >= m &],
    Return[gbDeclineRecord["Curve", "y^m - G is reducible or not reduced (a factor of G with multiplicity >= m, or a common factor of the multiplicities and m)"], Module]];
  If[place =!= Automatic, Return[gbOnePointAtPlace[m, G, x, y, place], Module]];
  md = gbCabModel[m, G, x];
  rec = If[md =!= None, gbModelRecord[Join[md, <|"Frame" -> "Identity"|>]],
    md = catchTrager[gbOnePointModel[m, G, x, 1]];
    If[tragerFailQ[md], Return[gbDeclineRecord[Lookup[md[[3]], "gbReason", "Decline"], md[[2]]], Module]];
    Join[gbModelRecord[Join[md, <|"Frame" -> "Identity"|>]], <|"Conductor" -> md["Conductor"]|>]];
  rec /. Join[{gbYSymbol -> y}, gbPublicModelRules[]]];

gbOnePointAtPlace::usage = "gbOnePointAtPlace[m, G, x, y, place] is Trager`OnePointModel at the place given by the option \"Place\": Infinity or {Infinity, c} (the rational place at infinity with y/x^(deg G/m) -> c), {a, b} with G(a) = b^m != 0 (an ordinary point), or {a, 0} with a a root of G of multiplicity prime to m (the totally ramified place over a: the C_ab model of x = a + 1/z, y = Y/z^k when the shifted curve is C_ab, as Trager`GroebnerLogPart frames it, else the one-point model there). A Decline record for any other place.";
gbOnePointAtPlace[m_Integer, G_, x_Symbol, y_Symbol, place_] := Module[{n = Exponent[G, x], c, a, b, r, md, sh, z = gbShiftSymbol, rec},
  rec = Which[
    place === Infinity || MatchQ[place, {Infinity, _}],
      c = If[place === Infinity, gbRationalRoot[Coefficient[G, x, n], m], place[[2]]];
      If[Mod[n, m] =!= 0 || c === None || !rationalNumberQ[c] || c^m =!= Coefficient[G, x, n],
        Return[gbDeclineRecord["Place", "no rational place at infinity with y/x^(deg G/m) -> " <> ToString[c, InputForm]], Module]];
      md = gbOnePointAtInfinity[m, G, x, c];
      Join[gbModelRecord[Join[md, <|"Frame" -> "Identity"|>]], <|"Conductor" -> md["Conductor"]|>],
    MatchQ[place, {_?rationalNumberQ, _?rationalNumberQ}],
      {a, b} = place;
      If[(G /. x -> a) =!= b^m, Return[gbDeclineRecord["Place", "the point is not on the curve"], Module]];
      If[b =!= 0,
        md = gbOnePointCore[m, G, x, a, b];
        Join[gbModelRecord[Join[md, <|"Frame" -> "Identity"|>]], <|"Conductor" -> md["Conductor"]|>],
        r = Exponent[First[Select[tragerFactorList[G], Expand[#[[1]] /. x -> a] === 0 && Exponent[#[[1]], x] === 1 &]][[1]], x]
          First[Select[tragerFactorList[G], Expand[#[[1]] /. x -> a] === 0 && Exponent[#[[1]], x] === 1 &]][[2]];
        If[GCD[r, m] =!= 1, Return[gbDeclineRecord["Place", "the branch point is not a single rational place (gcd of its multiplicity and m > 1)"], Module]];
        sh = gbRootShift[0, m, G, x, z, a];
        md = gbCabModel[m, sh["G"], z];
        If[md =!= None,
          Join[gbModelRecord[Join[md, <|"Frame" -> {"Root", a}|>]],
            <|"Chart" -> {z -> 1/(x - a), gbYSymbol -> y/(x - a)^sh["k"]}, "Place" -> {x -> a, y -> 0}|>],
          md = gbOnePointCore[m, G, x, a, 0, {"Branch", a, r}];
          Join[gbModelRecord[Join[md, <|"Frame" -> "Identity"|>]], <|"Place" -> {x -> a, y -> 0}, "Conductor" -> md["Conductor"]|>]]],
    True, Return[gbDeclineRecord["Place", "\"Place\" is Automatic, Infinity, {Infinity, c} or {a, b}"], Module]];
  rec /. Join[{gbYSymbol -> If[KeyExistsQ[rec, "Chart"], Trager`Y, y], gbShiftSymbol -> Trager`z}, gbPublicModelRules[]]];
