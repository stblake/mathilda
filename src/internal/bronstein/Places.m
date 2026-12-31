(* ::Package:: *)

(* ========================================================================== *)
(* Places.m -- the places of K = k(th)(y) over the special primes, by        *)
(*             Newton-Puiseux expansion over the DField k.                    *)
(*                                                                            *)
(* w is the local parameter of k(th): w = 1/th at th = infinity, w = th at    *)
(* th = 0.  A place P of ramification index e is a series                     *)
(*     Yt = Sum_(i >= 0) c_i tau^i,   tau^e = w exactly,                      *)
(* c_i in a finite extension KP of k (a DField); Yt = w^kap Y at infinity,   *)
(* Yt = Y at 0, a root of a polynomial over k[w] monic in Yt.  tau is an      *)
(* exact power of th, so                                                      *)
(*     D(c tau^i) = (D c + i eps c) tau^i,       eps = -/+ eta/e  (E^w),      *)
(*     D(c tau^i) = D c tau^i - (i/e) eta c tau^(i+e)             (Log, x).   *)
(*                                                                            *)
(* One place is returned per class of conjugates over k: at each edge of the *)
(* Newton polygon one root T of each irreducible factor of the edge          *)
(* polynomial is adjoined, then one p-th root c of T (the others are the same *)
(* place up to tau -> zeta tau, or conjugate).  "f" counts the places of the *)
(* class: Sum e f = n is checked.                                             *)
(* ========================================================================== *)

brPlaceMemo::usage = "brPlaceMemo holds the places of the level records of one integration (brGRun) and their computed series.";
brPlaceMemo = <||>;

brSerTimes::usage = "brSerTimes[F, a, b, m] is the product of the power series a and b (lists of coefficients from order 0) to m terms over F.";
brSerTimes[F_Association, a_List, b_List, m_Integer] := Table[
  With[{s = Sum[a[[i]] b[[k + 1 - i]], {i, Max[1, k + 1 - Length[b]], Min[k, Length[a]]}]}, If[s === 0, 0, rc[F, s]]], {k, m}];

brSerInverse::usage = "brSerInverse[F, a, m] is the inverse of the power series a (a[[1]] nonzero) to m terms over F.";
brSerInverse[F_Association, a_List, m_Integer] := Module[{i0 = kInv[F, a[[1]]], b},
  b = {i0};
  Do[AppendTo[b, rc[F, -i0 Sum[a[[j + 1]] b[[k - j + 1]], {j, 1, Min[k, Length[a] - 1]}]]], {k, 1, m - 1}];
  b];

brPuiseuxShape::usage = "brPuiseuxShape[P, t, u] is {coefs, ords}: the coefficients of P in u (constant term first) and their orders in t (Infinity for 0).";
brPuiseuxShape[P_, t_Symbol, u_Symbol] := Module[{cs = CoefficientList[P, u]},
  {cs, If[# === 0, Infinity, Exponent[#, t, Min]] & /@ cs}];

brPuiseuxEdges::usage = "brPuiseuxEdges[ords, r, first] is the list of the edges {i0, i1, v} of the Newton polygon of the points (i, ords[[i + 1]]), i = 0 .. r, with slope v > 0 (v >= 0 when first): v = (ord_i0 - ord_i1)/(i1 - i0), the order of the i1 - i0 roots of that edge.";
brPuiseuxEdges[ords_List, r_Integer, first_] := Module[{i = SelectFirst[Range[0, r], ords[[# + 1]] =!= Infinity &], out = {}, v, best, j},
  While[i < r,
    best = Table[If[ords[[j + 1]] === Infinity, -Infinity, (ords[[i + 1]] - ords[[j + 1]])/(j - i)], {j, i + 1, r}];
    v = Max[best];
    j = i + Last[Flatten[Position[best, v]]];
    If[v > 0 || (TrueQ[first] && v === 0), AppendTo[out, {i, j, v}]];
    i = j];
  out];

brPuiseuxRun::usage = "brPuiseuxRun[st, first] is the list of the places reached from the expansion state st: <|\"K\" (field so far), \"rule\" (the generator of k in it), \"e\", \"f\", \"A\" (rules exponent -> coefficient in tau), \"M\", \"P\", \"t\", \"u\"|>, meaning Yt = Sum A tau^i + tau^M u with P(tau, u) = 0. A state whose P has a simple root at (0, 0) is final.";
brPuiseuxRun[st_Association, first_] := Module[{F = st["K"]["F"], t = st["t"], u = st["u"], P = st["P"], cs, ords, r, edges, out = {}},
  {cs, ords} = brPuiseuxShape[P, t, u];
  If[!TrueQ[first] && Length[ords] >= 2 && ords[[2]] === 0 && ords[[1]] > 0, Return[{st}, Module]];
  r = If[TrueQ[first], Length[cs] - 1, First[Flatten[Position[ords, 0]]] - 1];
  (* u = 0 an exact root: a place of its own *)
  If[ords[[1]] === Infinity, AppendTo[out, Join[st, <|"P" -> u, "exact" -> True|>]]];
  edges = brPuiseuxEdges[ords, r, first];
  Do[
    Module[{i0, i1, v, m, p, T = Unique["Bronstein`Private`brT"], c = Unique["Bronstein`Private`brc"], phi},
      {i0, i1, v} = ed; m = Numerator[v]; p = Denominator[v];
      phi = Sum[If[ords[[i + 1]] === ords[[i0 + 1]] - v (i - i0), Coefficient[cs[[i + 1]], t, ords[[i + 1]]] T^((i - i0)/p), 0], {i, i0, i1, p}];
      Do[
        If[Coefficient[fac[[1]], T, 0] =!= 0 || Exponent[fac[[1]], T] > 1,
          AppendTo[out, brPuiseuxRun[brPuiseuxDescend[st, fac[[1]], T, c, m, p], False]]],
        {fac, brFieldFactorList[F, phi, T]}]],
    {ed, edges}];
  (* the roots of order 0 at the first step with residue 0 lie on edges of
     positive slope, already taken *)
  Flatten[out]];

brPuiseuxDescend::usage = "brPuiseuxDescend[st, q, T, c, m, p] is the state after the edge step u = tau1^m (c + u1), tau = tau1^p, with c^p = T0 and T0 a root of the irreducible q(T): T0, then c, adjoined to the field.";
brPuiseuxDescend[st_Association, q_, T_Symbol, c_Symbol, m_Integer, p_Integer] := Module[
  {ad, ad2, K1, F1, old, c0, t = st["t"], u = st["u"], P, A, rule, up, pw},
  ad = brDFAdjoin[st["K"], q, T, None];
  K1 = ad["K"]; old = ad["old"]; c0 = ad["root"];
  up = Function[e, If[old === {}, e, rc[K1["F"], e /. old]]];
  P = If[old === {}, st["P"], kc[K1["F"], st["P"] /. old]];
  A = (#[[1]] -> up[#[[2]]]) & /@ st["A"];
  rule = (#[[1]] -> up[#[[2]]]) & /@ st["rule"];
  If[!fieldExtQ[st["K0F"]], rule = {}];
  If[p > 1,
    ad2 = brDFAdjoin[K1, First[First[SortBy[brFieldFactorList[K1["F"], c^p - c0, c], Exponent[#[[1]], c] &]]], c, None];
    K1 = ad2["K"]; c0 = ad2["root"];
    If[ad2["old"] =!= {},
      P = kc[K1["F"], P /. ad2["old"]];
      A = (#[[1]] -> rc[K1["F"], #[[2]] /. ad2["old"]]) & /@ A;
      rule = (#[[1]] -> rc[K1["F"], #[[2]] /. ad2["old"]]) & /@ rule]];
  F1 = K1["F"];
  P = kc[F1, Expand[P /. {t -> t^p, u -> t^m (c0 + u)}]];
  pw = Exponent[P, t, Min];
  P = Expand[P/t^pw];
  Join[st, <|"K" -> K1, "rule" -> rule, "e" -> st["e"] p, "f" -> st["f"] Exponent[q, T],
    "A" -> Append[(p #[[1]] -> #[[2]]) & /@ A, st["M"] p + m -> c0], "M" -> st["M"] p + m, "P" -> P|>]];

brPlaces::usage = "brPlaces[L] is the list of the places of the level record L over its special primes, one per class of conjugates over k: Associations with \"at\" (\"Inf\" or \"Zero\"), \"e\" (ramification index), \"f\" (the number of places of the class), \"K\" (the DField of the coefficients), \"low\", \"rule\" (the generator of k in it), \"n\" and \"Pinv\" ([KP : k] and the matrix of brGRelative), \"eta\" and \"eps\" in KP. Memoised in brPlaceMemo.";
brPlaces[L_Association] := Module[{key = {"places", L["z"]}, out},
  If[KeyExistsQ[brPlaceMemo, key], Return[brPlaceMemo[key], Module]];
  out = Flatten[brPlacesAt[L, #] & /@ If[L["kind"] === "Exp", {"Inf", "Zero"}, {"Inf"}]];
  brPlaceMemo[key] = out;
  out];

brPlacesAt::usage = "brPlacesAt[L, at] is brPlaces[L] over th = infinity (\"Inf\") or th = 0 (\"Zero\").";
brPlacesAt[L_Association, at_String] := Module[{F = L["F"], n = L["n"], th = L["th"], kap = L["kap"], t = Unique["Bronstein`Private`brt"],
    u = Unique["Bronstein`Private`bru"], P, pl},
  P = u^n + Sum[If[at === "Inf",
      Sum[Coefficient[L["H"][[j + 1]], th, i] t^(kap (n - j) - i), {i, 0, kap (n - j)}],
      L["H"][[j + 1]] /. th -> t] u^j, {j, 0, n - 1}];
  P = kc[F, Expand[P]];
  pl = If[n === 1, {<|"K" -> L["low"], "e" -> 1, "f" -> 1, "A" -> {}, "M" -> 0, "P" -> P, "t" -> t, "u" -> u,
        "rule" -> If[fieldExtQ[F], {F["t"] -> F["t"]}, {}], "exact" -> True|>},
    brPuiseuxRun[<|"K" -> L["low"], "K0F" -> F, "e" -> 1, "f" -> 1, "A" -> {}, "M" -> 0, "P" -> P, "t" -> t, "u" -> u,
      "rule" -> If[fieldExtQ[F], {F["t"] -> F["t"]}, {}]|>, True]];
  If[Total[#["e"] #["f"] & /@ pl] =!= n, throwInternal["brPlacesDegree", <|"e" -> (#["e"] & /@ pl), "f" -> (#["f"] & /@ pl)|>]];
  Function[p, Module[{KP = p["K"], nP, pr, eta},
    nP = fieldDegree[KP["F"]]/fieldDegree[F];
    pr = brGPrimitive[KP, L["low"], p["rule"], nP, {If[nP === 1, 1, KP["F"]["t"]]}];
    If[pr === None, throwInternal["brPlacesPrimitive"]];
    eta = rc[KP["F"], L["eta"] /. p["rule"]];
    Join[p, <|"id" -> Unique["Bronstein`Private`brp"], "at" -> at, "low" -> L["low"], "n" -> nP, "Pinv" -> pr[[2]], "eta" -> eta,
      "eps" -> If[L["kind"] === "Exp", rc[KP["F"], If[at === "Inf", -1, 1] eta/p["e"]], 0]|>]]] /@ pl];

brPlaceY::usage = "brPlaceY[P, m] is the list of the first m coefficients of the series Yt of the place P in tau.";
brPlaceY[P_Association, m0_Integer] := Module[{F = P["K"]["F"], t = P["t"], u = P["u"], key = {"Y", P["id"]}, old, m, M = P["M"], us, cs, N1, d0, prec, val},
  old = Lookup[brPlaceMemo, Key[key], {}];
  If[Length[old] >= m0, Return[Take[old, m0], Module]];
  m = Max[m0, 2 Length[old], 4];
  val = ConstantArray[0, m];
  Do[If[a[[1]] < m, val[[a[[1]] + 1]] = a[[2]]], {a, P["A"]}];
  If[!TrueQ[P["exact"]] && m > M,
    (* Newton's iteration for the simple root u of P(tau, u), u(0) = 0 *)
    N1 = m - M;
    cs = Table[PadRight[If[# === 0, {}, CoefficientList[#, t]], N1][[;; N1]] &[c], {c, CoefficientList[P["P"], u]}];
    us = {0}; prec = 1;
    While[prec < N1,
      prec = Min[2 prec, N1];
      us = PadRight[us, prec];
      With[{pv = Fold[Function[{acc, c}, With[{q = brSerTimes[F, acc, us, prec]}, Table[rc[F, q[[i]] + c[[i]]], {i, prec}]]], ConstantArray[0, prec], Reverse[cs]],
            dv = Fold[Function[{acc, ck}, With[{q = brSerTimes[F, acc, us, prec]}, Table[rc[F, q[[i]] + ck[[2]] ck[[1, i]]], {i, prec}]]], ConstantArray[0, prec],
              Reverse[Transpose[{Rest[cs], Range[Length[cs] - 1]}]]]},
        d0 = brSerTimes[F, pv, brSerInverse[F, dv, prec], prec];
        us = Table[rc[F, us[[i]] - d0[[i]]], {i, prec}]]];
    Do[If[us[[i]] =!= 0, val[[M + i]] = rc[F, val[[M + i]] + us[[i]]]], {i, N1}]];
  brPlaceMemo[key] = val;
  Take[val, m0]];

brPlaceYPower::usage = "brPlaceYPower[P, j, m] is the series of Yt^j at the place P to m terms.";
brPlaceYPower[P_Association, j_Integer, m_Integer] := Module[{key = {"Yp", P["id"], j}, old, v, m1},
  If[j === 0, Return[UnitVector[m, 1], Module]];
  If[j === 1, Return[brPlaceY[P, m], Module]];
  old = Lookup[brPlaceMemo, Key[key], {}];
  If[Length[old] >= m, Return[Take[old, m], Module]];
  m1 = Max[m, 4];
  v = brSerTimes[P["K"]["F"], brPlaceYPower[P, j - 1, m1], brPlaceY[P, m1], m1];
  brPlaceMemo[key] = v;
  Take[v, m]];

brRatSeries::usage = "brRatSeries[F, c, th, at, N] is the expansion of the rational function c(th) over F at th = infinity (\"Inf\", in w = 1/th) or th = 0 (\"Zero\", w = th): {v, {a_v, ..., a_N}} (the orders v..N in w), or {Infinity, {}} for c = 0.";
brRatSeries[F_Association, c_, th_Symbol, at_String, N_Integer] := Module[{nd = rcNumDen[F, c], a, b, v, va, vb, m, q},
  If[nd[[1]] === 0, Return[{Infinity, {}}, Module]];
  a = CoefficientList[nd[[1]], th]; b = CoefficientList[nd[[2]], th];
  v = If[at === "Inf", Length[b] - Length[a], 0];
  If[at === "Inf", a = Reverse[a]; b = Reverse[b]];
  va = LengthWhile[a, # === 0 &]; vb = LengthWhile[b, # === 0 &];
  a = Drop[a, va]; b = Drop[b, vb]; v = v + va - vb;
  m = N - v + 1;
  If[m <= 0, Return[{v, {}}, Module]];
  {v, brSerTimes[F, a, brSerInverse[F, b, m], m]}];

brPlaceSeries::usage = "brPlaceSeries[L, P, v, N] is the expansion at the place P of the element v (coordinate list on the level record L) through the order tau^N: an Association order -> nonzero coefficient in KP.";
brPlaceSeries[L_Association, P_Association, v_List, N_Integer] := brPlaceSeriesTh[L, P, brGThetaCoords[L, v], N];

brGThetaCoords::usage = "brGThetaCoords[L, v] is the list of the coordinates in k(th) of the coordinate list v on 1, Y, ..., Y^(n-1).";
brGThetaCoords[L_Association, v_List] := Module[{F = L["F"], B = L["B"], z = L["z"]},
  Table[rc[F, (Sum[If[v[[i]] === 0, 0, v[[i]] B["W"][[i, j + 1]]], {i, B["m"]}] z^(L["kap"] j)) /. z -> 1/(L["th"] - L["a"])], {j, 0, L["n"] - 1}]];

brPlaceSeriesTh::usage = "brPlaceSeriesTh[L, P, cs, N] is brPlaceSeries for an element given by its coordinates cs on the powers of Y.";
brPlaceSeriesTh[L_Association, P_Association, cs_List, N_Integer] := Module[{F = L["F"], FP = P["K"]["F"], e = P["e"], out = <||>, kp, sr, lo, yp, up},
  up = Function[c, If[P["rule"] === {}, c, rc[FP, c /. P["rule"]]]];
  Do[
    If[cs[[j + 1]] =!= 0,
      (* Y^j = w^(-kap j) Yt^j at infinity *)
      kp = If[P["at"] === "Inf", L["kap"] j, 0];
      sr = brRatSeries[F, cs[[j + 1]], L["th"], P["at"], Floor[N/e] + kp];
      If[sr[[2]] =!= {},
        lo = e (sr[[1]] - kp);
        If[N - lo + 1 > 0,
          yp = brPlaceYPower[P, j, N - lo + 1];
          Do[
            If[sr[[2, a]] =!= 0,
              With[{ca = up[sr[[2, a]]]},
                Do[
                  With[{o = lo + e (a - 1) + b - 1},
                    If[o <= N && yp[[b]] =!= 0, out[o] = Lookup[out, o, 0] + ca yp[[b]]]],
                  {b, Length[yp]}]]],
            {a, Length[sr[[2]]]}]]]],
    {j, 0, L["n"] - 1}];
  DeleteCases[rc[FP, #] & /@ out, 0]];

brPlaceOrder::usage = "brPlaceOrder[L, P, v] is the order in tau at the place P of the nonzero element v (Infinity for 0).";
brPlaceOrder[L_Association, P_Association, v_List] := Module[{N = 0, s, cs = brGThetaCoords[L, v]},
  If[AllTrue[cs, # === 0 &], Return[Infinity, Module]];
  While[True,
    s = brPlaceSeriesTh[L, P, cs, N];
    If[s =!= <||>, Return[Min[Keys[s]], Module]];
    N = 2 N + 2]];
