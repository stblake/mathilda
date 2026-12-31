(* ::Package:: *)

(* ========================================================================== *)
(* GeneralRDE.m -- the parametric Risch differential equation                *)
(*                    D v + f v = Sum_i c_i g_i,   v in K, c in C0^m,         *)
(*                 over any field K of the tower ([B90] Theorem 2;            *)
(*                 docs/notes/bronstein_extensions.tex, G8).                  *)
(*                                                                            *)
(*   normal places    pole orders by Prop. 3.3; the exceptional residues of f *)
(*                    are read off the rational eigenvalues of                *)
(*                    u_c = (Dp/p)/(f + c Dp/p) on O/p O;                     *)
(*   special places   Props. 3.4, 3.5 on the expansions of f and the g_i;     *)
(*   solution         the coefficients of v at ONE special place, each an     *)
(*                    equation over the residue field, determine v in the     *)
(*                    finite-dimensional k-space of the bounds; the equation  *)
(*                    itself is imposed last, a linear system over C0.        *)
(* ========================================================================== *)

brPRDE::usage = "brPRDE[K, f, gs] is a basis over C0 of the pairs {c, v} with D v + f v = Sum c_i gs[[i]], v in the DField K (solutions with c = 0 included).";
brPRDE[K_Association, f0_, gs0_List] := Module[{F = K["F"], f, gs, m = Length[gs0], L, fv, gv, D0, pls, bd, P, st, res, sols, vs, rows, C2},
  f = rc[F, f0]; gs = rc[F, #] & /@ gs0;
  If[f === 0, Return[brPrimitives[K, gs], Module]];
  If[K["monos"] === {}, Return[Table[{UnitVector[m, i], rc[F, gs[[i]]/f]}, {i, m}], Module]];
  L = brGLevel[K, Prepend[gs, f]];
  fv = brGIn[L, f]; gv = brGIn[L, #] & /@ gs;
  D0 = brGRDEDenominator[L, fv, gv];
  pls = brPlaces[L];
  bd = brGRDESpecialBound[L, #, fv, gv] & /@ pls;
  res = brGRDESolve[L, fv, gv, D0, pls, bd];
  (* the equation itself *)
  If[res === {}, Return[{}, Module]];
  vs = afMinus[L["F"], afPlus[L["F"], brGD[L, #[[2]]], afTimes[L["F"], L["B"], fv, #[[2]]]], If[m === 0, afZero[L["B"]], brC0Combine[L["F"], #[[1]], gv]]] & /@ res;
  C2 = brGZeroConditions[L, vs];
  {If[m === 0, {}, Table[Together[Sum[#[[i]] res[[i, 1, j]], {i, Length[res]}]], {j, m}]],
   brGOut[L, brC0Combine[L["F"], #, Last /@ res]]} & /@ C2];

brGZeroConditions::usage = "brGZeroConditions[L, qs] is a basis over C0 of the c in C0^m with Sum c_i qs[[i]] = 0 (coordinate lists on the level record L).";
brGZeroConditions[L_Association, qs_List] := Module[{F = L["F"], z = L["z"], m = Length[qs], den, nums, rows},
  If[AllTrue[Flatten[qs], # === 0 &], Return[IdentityMatrix[m], Module]];
  den = kLCM[F, Denominator[rc[F, #]] & /@ Flatten[qs], z];
  nums = Map[kc[F, rc[F, # den]] &, qs, {2}];
  rows = Flatten[Table[Coefficient[nums[[j, i]], z, t], {i, L["B"]["m"]},
    {t, 0, Max[0, Table[If[nums[[j, i]] === 0, 0, Exponent[nums[[j, i]], z]], {j, m}]]}, {j, m}], 1];
  brC0Null[L["low"], rows, m]];

brGExceptionalResidue::usage = "brGExceptionalResidue[L, f, p] is the largest positive rational h = (f p/Dp)(P) over the places P over the prime p of k[z] at which ord_P f = -e_P, or 0 (bronstein_extensions.tex, Lemma on u_c in G8).";
brGExceptionalResidue[L_Association, f_List, p_] := Module[{F = L["F"], B = L["B"], z = L["z"], one = brGOne[L], q, u, c = 1, d = kDeg[L["F"], p, L["z"]], m, dn, num, inv, rows, cp, lam = Unique["Bronstein`Private`brlam"]},
  m = B["m"];
  q = rc[F, recordD[F, B, p]/p];
  While[True,
    If[c > 40, throwInternal["brGExceptionalResidue"]];
    u = afPlus[F, f, rc[F, c q #] & /@ one];
    If[!AllTrue[u, # === 0 &],
      u = rc[F, q #] & /@ rationalElementInverse[F, B, u];
      {dn, num} = brGDenominator[L, u];
      (* regular over p: c is generic *)
      If[kDeg[F, kGCD[F, dn, p, z], z] <= 0, Break[]]];
    c++];
  inv = kInvMod[F, kRem[F, dn, p, z], p, z];
  num = kRem[F, kc[F, kRem[F, #, p, z] inv], p, z] & /@ num;
  rows = Flatten[Table[
    Flatten[PadRight[If[# === 0, {}, CoefficientList[#, z]], d] & /@ (kRem[F, #, p, z] & /@ afTimesPoly[F, B, z^i afUnit[B, j], num])],
    {j, 0, m - 1}, {i, 0, d - 1}], 1];
  cp = brGCharPoly[F, Map[kc[F, #] &, rows, {2}], lam];
  Max[0, (1/# - c) & /@ Select[brGRationalRoots[L["low"], cp, lam], # =!= 0 &]]];

brGRationalRoots::usage = "brGRationalRoots[K, p, s] is the list of the rational roots of the polynomial p(s) over the DField K: the roots of the greatest common divisor over C0 of its components on the monomials of K.";
brGRationalRoots[K_Association, p_, s_Symbol] := Module[{cs = CoefficientList[p, s], fl, den, g, vars = K["vars"]},
  fl = Transpose[brGFlatCoords[K, #] & /@ cs];
  g = 0;
  Do[
    If[!AllTrue[v, # === 0 &],
      den = PolynomialLCM @@ (Denominator[Together[#]] & /@ v);
      With[{q = Expand[(Together[# den] & /@ v) . s^Range[0, Length[v] - 1]]},
        g = Fold[PolynomialGCD, g, If[Join[vars, tragerParams] === {}, {q}, Last /@ CoefficientRules[q, Join[vars, tragerParams]]]]]],
    {v, fl}];
  If[FreeQ[g, s], {},
    Cases[First /@ FactorList[g], l_ /; Exponent[l, s] === 1 && FreeQ[l, Alternatives @@ tragerParams] :> -Coefficient[l, s, 0]/Coefficient[l, s, 1]]]];

brGRDEDenominator::usage = "brGRDEDenominator[L, f, gs] is a normal polynomial D0 in k[z] with D0 v integral at every normal place over th != a for every solution v of D v + f v = Sum c_i g_i.";
brGRDEDenominator[L_Association, f_List, gs_List] := Module[{F = L["F"], z = L["z"], dg, df, ps, out = 1},
  dg = kLCM[F, Prepend[First[brGSplitSpecial[L, First[brGDenominator[L, #]]]] & /@ gs, 1], z];
  df = First[brGSplitSpecial[L, First[brGDenominator[L, f]]]];
  ps = Union[If[kDeg[F, dg, z] <= 0, {}, First /@ brFieldFactorList[F, dg, z]], If[kDeg[F, df, z] <= 0, {}, First /@ brFieldFactorList[F, df, z]]];
  Do[
    With[{s = If[kDeg[F, dg, z] <= 0, 0, paramQValuation[F, dg, p, z]],
          h = If[kDeg[F, df, z] > 0 && paramQValuation[F, df, p, z] > 0, brGExceptionalResidue[L, f, p], 0]},
      out = kc[F, out p^Max[0, s - 1, Ceiling[h]]]],
    {p, ps}];
  out];

brGRDESpecialBound::usage = "brGRDESpecialBound[L, P, f, gs] is a lower bound <= 0 of the order in tau of the solutions of D v + f v = Sum c_i g_i at the special place P.";
brGRDESpecialBound[L_Association, P_Association, f_List, gs_List] := Module[{F = P["K"]["F"], e = P["e"], b, g, exp = L["kind"] === "Exp", a, s, bs, lam},
  b = brPlaceOrder[L, P, f];
  g = Min[Infinity, brPlaceOrder[L, P, #] & /@ gs];
  If[b < 0, Return[Min[0, g - b], Module]];
  If[exp,
    a = If[b > 0, 0, Lookup[brPlaceSeries[L, P, f, 0], 0, 0]];
    Return[Min[0, g, If[a === 0, 0, brGLogDerivativeOrder[P, a]]], Module]];
  a = Lookup[brPlaceSeries[L, P, f, e], e, 0];
  If[a === 0, Return[Min[0, g - e], Module]];
  (* [f]_e - alpha/e eta in D(KP) *)
  bs = brConstBasis[P["K"]];
  s = SelectFirst[brPrimitives[P["K"], Prepend[rc[F, # P["eta"]] & /@ bs, a]], #[[1, 1]] =!= 0 &, None];
  lam = If[s === None, 0, rc[F, -e (Rest[s[[1]]] . bs)/s[[1, 1]]]];
  Min[0, g - e, If[IntegerQ[lam] && lam < 0, lam, 0]]];

brGLogDerivativeOrder::usage = "brGLogDerivativeOrder[P, a] is the negative integer m for which n (a + m eps) = -c'/c for some c in KP and n >= 1, or 0 when there is none: a superset of the exceptional orders of [B] Prop. 3.4, enough for a bound. a is integrated over KP; without an elementary integral there is none; else m is read off the structure theorem's linear system for a less the rational part of its logarithms (bronstein_extensions.tex, G8).";
brGLogDerivativeOrder[P_Association, a_] := Module[{K = P["K"], F = P["K"]["F"], eps = P["eps"], q, r, s},
  q = rc[F, -a/eps];
  If[rationalNumberQ[q], Return[If[IntegerQ[q] && q < 0, q, 0], Module]];
  If[K["monos"] === {}, Return[0, Module]];
  r = brCatch[brGInt[K, a]];
  If[brFailQ[r], If[First[brFailTag[r]] === "NonElementary", Return[0, Module], Throw[r, "TragerFail"]]];
  (* the rational part only: an irrational multiple of a logarithm in the exponent w
     gives a a non-rational coefficient although m exists *)
  s = brDFSpanOf[K, rc[F, a - r[[4]]], {eps}];
  Which[
    s === False, 0,
    s === $Failed, throwUnimplemented["GeneralRDE:pld", "the structure theorem's linear system of a parametric logarithmic derivative was not decided"],
    IntegerQ[s[[1]]] && s[[1]] > 0, -s[[1]],
    True, 0]];

brGRDESolve::usage = "brGRDESolve[L, f, gs, D0, pls, bd] is a list {c, v} spanning over C0 a space that contains all solutions of D v + f v = Sum c_i g_i with the denominator D0 at the normal places and the orders >= bd at the special places pls: the v matching the expansion of a solution at one special place through an order that determines them.";
brGRDESolve[L_Association, f_List, gs_List, D0_, pls_List, bd_List] := Module[{F = L["F"], B = L["B"], z = L["z"], m = Length[gs], exp = L["kind"] === "Exp",
    p = 0, q = 0, den, bas, nb, P, lo, ib, KP, FP, e, b, st, N1, N2, S, fs, gsr, A = {}, vs, ech, R, res, dg},
  Do[With[{o = Ceiling[-bd[[i]]/pls[[i]]["e"]]}, If[pls[[i]]["at"] === "Inf", p = Max[p, o], q = Max[q, o]]], {i, Length[pls]}];
  den = kc[F, D0 z^p If[exp, (z + 1/L["a"])^q, 1]]; dg = Max[0, kDeg[F, den, z]];
  bas = Flatten[Table[rc[F, z^t/den] UnitVector[B["m"], i], {i, B["m"]}, {t, 0, dg - B["delta"][[i]]}], 1];
  nb = Length[bas];
  ib = First[SortBy[Range[Length[pls]], {If[fieldExtQ[pls[[#]]["K"]["F"]], 1, 0], pls[[#]]["n"], pls[[#]]["e"], -bd[[#]]} &]];
  P = pls[[ib]]; lo = bd[[ib]]; KP = P["K"]; FP = KP["F"]; e = P["e"];
  b = Min[0, brPlaceOrder[L, P, f]];
  (* states: {c, <|order -> coefficient of v|>}; the equation at the orders below lo + b has no unknown *)
  st = Table[{UnitVector[m, j], <||>}, {j, m}];
  N1 = lo - 1; N2 = Max[lo + 2 e, 0];
  With[{g0 = Min[Infinity, brPlaceOrder[L, P, #] & /@ gs]},
    If[g0 < lo + b,
      gsr = brPlaceSeries[L, P, #, lo + b - 1] & /@ gs;
      st = {#, <||>} & /@ brC0Null[KP, Table[Lookup[s, j, 0], {j, g0, lo + b - 1}, {s, gsr}], m]]];
  While[True,
    fs = brPlaceSeries[L, P, f, N2 + b - lo];
    gsr = brPlaceSeries[L, P, #, N2 + b] & /@ gs;
    Do[st = brGRDEStep[KP, st, l, lo, b, e, exp, P["eps"], P["eta"], fs, gsr], {l, N1 + 1, N2}];
    S = brPlaceSeries[L, P, #, N2] & /@ bas;
    Do[
      With[{la = brGRelative[P, Lookup[#, l, 0]] & /@ S}, Do[AppendTo[A, If[nb === 0, {}, la[[All, u]]]], {u, P["n"]}]],
      {l, If[A === {}, -Max[p, q] e, N1 + 1], N2}];
    If[st === {}, Return[{}, Module]];
    If[nb === 0 || Length[kRowEchelon[F, A, False][[2]]] === nb, Break[]];
    N1 = N2; N2 = 2 N2 + e];
  vs = Flatten[Table[
      With[{r = brGRelative[P, Lookup[#[[2]], l, 0]] & /@ st}, Table[r[[All, u]], {u, P["n"]}]],
      {l, -Max[p, q] e, N2}], 1];
  res = brKParamSolve[L["low"], A, vs, nb, Length[st]];
  Table[
    {If[m === 0, {}, Table[Together[Sum[res[[1, i, k]] st[[k, 1, j]], {k, Length[st]}]], {j, m}]],
     If[nb === 0, afZero[B], brC0Combine[F, res[[2, i]], bas]]}, {i, Length[res[[1]]]}]];

brGRDEStep::usage = "brGRDEStep[KP, st, l, lo, b, e, exp, eps, eta, fs, gsr] extends the states st = {{c, v}, ...} by the coefficient v_l of the solution at a special place: from the equation at tau^(l + b), solved for v_l by division when b = ord f < 0 and as a Risch equation over KP when b = 0.";
brGRDEStep[KP_Association, st_List, l_Integer, lo_Integer, b_Integer, e_Integer, exp_, eps_, eta_, fs_, gsr_List] := Module[{F = KP["F"], j = l + b, rhs, sol, a, get, m = Length[gsr]},
  get[v_, i_] := Lookup[v, i, 0];
  rhs = Table[
    With[{v = s[[2]]},
      rc[F, Sum[If[s[[1, i]] === 0, 0, s[[1, i]] get[gsr[[i]], j]], {i, m}]
        - Sum[If[get[fs, j - i] === 0 || get[v, i] === 0, 0, get[fs, j - i] get[v, i]], {i, lo, l - 1}]
        + If[exp, 0, (j - e)/e eta get[v, j - e]]
        - If[b < 0 && get[v, j] =!= 0, brDFD[KP, get[v, j]] + If[exp, j eps get[v, j], 0], 0]]], {s, st}];
  If[b < 0,
    a = fs[b];
    Return[MapThread[{#1[[1]], Append[#1[[2]], l -> rc[F, #2/a]]} &, {st, rhs}], Module]];
  a = rc[F, get[fs, 0] + If[exp, l eps, 0]];
  sol = brPRDE[KP, a, rhs];
  Table[
    {Table[Together[Sum[d[[1, k]] st[[k, 1, i]], {k, Length[st]}]], {i, m}],
     Append[Association[Table[q -> rc[F, Sum[If[d[[1, k]] === 0, 0, d[[1, k]] st[[k, 2]][q]], {k, Length[st]}]], {q, lo, l - 1}]], l -> d[[2]]]},
    {d, sol}]];
