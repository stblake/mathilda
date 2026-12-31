(* ::Package:: *)

(* ========================================================================== *)
(* Oracles.m -- the parametric problems solved in every field of the tower.  *)
(*                                                                            *)
(* For a DField K, f in K and g_1..g_m in K, an oracle returns a basis over   *)
(* C0 = Q(params) of the vector space of the pairs (c, z), c in C0^m, z in K, *)
(*                    D z + f z = Sum_i c_i g_i.                              *)
(* Everything is linear over C0: a problem with constants in a larger field  *)
(* C is posed with the g_i multiplied by a basis of C over C0, and the free   *)
(* constants of z come back as pairs with c = 0.                             *)
(*                                                                            *)
(*   brPrimitives   f = 0 (limited integration, [B] eq. (E0)), complete;      *)
(*   brPRDEMono     f with no nonzero solution of D z + f z = 0 (the          *)
(*                  coefficients at the special places of an exponential).    *)
(*                                                                            *)
(* brPrimitives recurses on the monomials: Hermite reduction and vanishing    *)
(* residues at the normal places (at a ramified one D z may have a pole of    *)
(* order < e although z is regular), the principal parts of z at the special *)
(* places (brGPrincipal; one problem over the residue field per coefficient), *)
(* and what is left must lie in k.  In the case th' = eta the coefficients of *)
(* D z at the orders 0 <= i < e of tau determine the constants v_(i-e) that   *)
(* the principal part of D z leaves free: z is then known up to k.  An empty  *)
(* answer is a proof; an undecided sub-problem throws.                        *)
(* ========================================================================== *)

brC0Field::usage = "brC0Field[] is the field C0 = Q(params) of the parametric problems.";
brC0Field[] := brFnField[brWithParams[{}], None];

brNullBasis::usage = "brNullBasis[F, M, m] is a basis of the vectors c of length m over F with M . c = 0.";
brNullBasis[F_Association, M_List, m_Integer] := Module[{ech, piv, free},
  If[m === 0, Return[{}, Module]];
  If[M === {}, Return[IdentityMatrix[m], Module]];
  ech = kRowEchelon[F, M, False]; piv = ech[[2]];
  free = Complement[Range[m], piv];
  Table[ReplacePart[UnitVector[m, j], Table[piv[[i]] -> kc[F, -ech[[1, i, j]]], {i, Length[piv]}]], {j, free}]];

brC0Null::usage = "brC0Null[K, rows, m] is a basis over C0 of the c in C0^m with Sum_i c_i row_i = 0 for every row (vectors of length m over the DField K).";
brC0Null[K_Association, rows_List, m_Integer] := Module[{mat = {}, vars = K["vars"], N0 = fieldDegree[K["F"]]},
  If[m === 0, Return[{}, Module]];
  Do[
    If[!AllTrue[row, # === 0 &],
      With[{fl = Transpose[brGFlatCoords[K, #] & /@ row]},
        Do[
          If[!AllTrue[v, # === 0 &],
            With[{den = PolynomialLCM @@ (Denominator[Together[#]] & /@ v)},
              With[{ps = Together[# den] & /@ v},
                If[vars === {}, AppendTo[mat, ps],
                  With[{rs = Association[CoefficientRules[#, vars]] & /@ ps},
                    Do[AppendTo[mat, Lookup[#, Key[ex], 0] & /@ rs], {ex, Union @@ (Keys /@ rs)}]]]]]],
          {v, fl}]]],
    {row, rows}];
  brNullBasis[brC0Field[], DeleteDuplicates[mat], m]];

brC0Combine::usage = "brC0Combine[F, c, vs] is Sum_i c_i vs[[i]] over F for coordinate lists or scalars vs (0 or a zero list for the empty sum is the caller's business: vs nonempty).";
brC0Combine[F_Association, c_List, vs_List] := If[ListQ[First[vs]],
  Table[rc[F, Sum[If[c[[i]] === 0, 0, c[[i]] vs[[i, j]]], {i, Length[c]}]], {j, Length[First[vs]]}],
  rc[F, Sum[If[c[[i]] === 0, 0, c[[i]] vs[[i]]], {i, Length[c]}]]];

brKParamSolve::usage = "brKParamSolve[K, A, R, n, m] solves A . a = R . c for a in K^n and c in C0^m (A, R lists of rows of lengths n and m): {cs, as}, cs a basis over C0 of the c for which a solution exists and as[[i]] the solution for cs[[i]] whose free coordinates are 0.";
brKParamSolve[K_Association, A_List, R_List, n_Integer, m_Integer] := Module[{F = K["F"], ech, piv, cs, r},
  If[A === {}, Return[{IdentityMatrix[m], ConstantArray[0, {m, n}]}, Module]];
  ech = kRowEchelon[F, MapThread[Join, {A, R}], False];
  piv = ech[[2]]; r = Count[piv, _?(# <= n &)];
  (* rows with a pivot beyond n: conditions on c (their multiples in the other rows vanish with them) *)
  cs = brC0Null[K, Take[#, -m] & /@ ech[[1, r + 1 ;; Length[piv]]], m];
  {cs, Function[c, Module[{a = ConstantArray[0, n]},
    Do[a[[piv[[i]]]] = rc[F, Sum[If[c[[j]] === 0, 0, c[[j]] ech[[1, i, n + j]]], {j, m}]], {i, r}];
    a]] /@ cs}];

brConstBasis::usage = "brConstBasis[K] is a basis over C0 of the field of constants of the DField K (in the algebraic closure of the field below its top monomial, which is transcendental over the constants). Memoised in brPlaceMemo.";
brConstBasis[K_Association] := Module[{F = K["F"], key, L, out},
  If[!fieldExtQ[F], Return[{1}, Module]];
  If[K["monos"] === {}, Return[Table[If[j === 0, 1, F["t"]^j], {j, 0, fieldDegree[F] - 1}], Module]];
  key = {"const", F, K["vars"]};
  If[KeyExistsQ[brPlaceMemo, key], Return[brPlaceMemo[key], Module]];
  L = brGLevel[K, {}];
  out = brGUp[L, #] & /@ brConstBasis[L["low"]];
  brPlaceMemo[key] = out;
  out];

brPRDEMono::usage = "brPRDEMono[K, f, gs] is a basis over C0 of the pairs {c, z} with D z + f z = Sum c_i gs[[i]], z in the DField K, for an f with no nonzero z in K with D z + f z = 0. Over a purely transcendental K one inhomogeneous parametric Risch equation per possible leading position of c (Risch`ParametricRischDE).";
brPRDEMono[K_Association, f_, gs_List] := Module[{F = K["F"], m = Length[gs], out = {}, r, S, x = K["x"], back},
  If[AllTrue[gs, # === 0 &], Return[Table[{UnitVector[m, i], 0}, {i, m}], Module]];
  If[K["monos"] === {}, Return[Table[{UnitVector[m, i], rc[F, gs[[i]]/f]}, {i, m}], Module]];
  If[fieldExtQ[F], Return[brPRDE[K, f, gs], Module]];
  S = brDFSurface[K, #] &;
  back = Reverse[K["surf"]];
  Do[
    r = Quiet[Risch`ParametricRischDE[S[f], S /@ Drop[gs, i - 1], x, Last /@ K["surf"], tragerParams]];
    Which[
      r === "NoSolution", Null,
      MatchQ[r, {_, _List}],
        With[{z = rc[F, brDFFromSurface[K, r[[1]]]], c = Join[ConstantArray[0, i - 1], {1}, r[[2]]]},
          If[rc[F, brDFD[K, z] + f z - Sum[c[[j]] gs[[j]], {j, m}]] =!= 0, throwInternal["brPRDEMonoCheck", <|"f" -> f, "g" -> gs|>]];
          AppendTo[out, {c, z}]],
      True, throwUnimplemented["Oracles:rde", "a Risch differential equation not decided", <|"f" -> f, "g" -> gs|>]],
    {i, m}];
  out];

brDFFromSurface::usage = "brDFFromSurface[K, e] is the expression e in the surface kernels of the purely transcendental DField K as an element of K. An exponential (E^w or b^w) is read by the structure theorem (brDFAddKernel): any product of powers of the monomials, as E^(x + x^2) or x^(2 + x). Exponentials that are not in K themselves may occur when they cancel (E^x x^x in the field of E^(x + x Log[x])); Internal otherwise.";
brDFFromSurface[K_Association, e_] := Module[{conv, logs, K1 = K, new, r},
  logs = Association[(#["kernel"] -> #["sym"]) & /@ Select[K["monos"], #["kind"] === "Log" &]];
  conv[l_Log] := Lookup[logs, Key[l], throwInternal["brDFFromSurface", <|"e" -> l|>]];
  conv[p_Power?brDFExponentialQ] := With[{ad = brDFAddKernel[K1, "Exp", rc[K1["F"], conv[brDFExponent[p]]], p]},
    If[ad["old"] =!= {}, throwInternal["brDFFromSurface", <|"e" -> p|>]];
    K1 = ad["K"]; ad["root"]];
  conv[a_?AtomQ] := a;
  conv[h_[args___]] := h @@ (conv /@ {args});
  r = conv[e];
  If[Length[K1["monos"]] === Length[K["monos"]], Return[r, Module]];
  (* E^x x^x where K has only E^(x + x Log[x]): the exponentials that are not in K cancel *)
  r = rc[K1["F"], r];
  new = #["sym"] & /@ Drop[K1["monos"], Length[K["monos"]]];
  If[!FreeQ[r, Alternatives @@ new], throwInternal["brDFFromSurface", <|"e" -> e|>]];
  r];

(* ------------------------------------------------------------------ special *)

brGPlaceParts::usage = "brGPlaceParts[L, P, sers, lo, hi] is a basis over C0 of the pairs {c, v}: v an Association i -> v_i (lo <= i <= hi) of the coefficients at the special place P of an element whose derivative agrees with Sum c_j g_j there through the order hi, sers the expansions of the g_j at P. In the exponential case v_i' + i eps v_i = c_i; otherwise v_i' = c_i + (i - e)/e eta v_(i-e).";
brGPlaceParts[L_Association, P_Association, sers_List, lo_Integer, hi_Integer] := Module[{KP = P["K"], F = P["K"]["F"], e = P["e"], exp = L["kind"] === "Exp",
    m = Length[sers], st, rhs, sol},
  st = Table[{UnitVector[m, j], <||>}, {j, m}];
  Do[
    If[st === {}, Break[]];
    rhs = Table[rc[F, Sum[If[s[[1, j]] === 0, 0, s[[1, j]] Lookup[sers[[j]], i, 0]], {j, m}] +
        If[exp, 0, (i - e)/e P["eta"] Lookup[s[[2]], i - e, 0]]], {s, st}];
    sol = If[exp, brPRDEMono[KP, rc[F, i P["eps"]], rhs], brPrimitives[KP, rhs]];
    st = Table[
      {Table[Together[Sum[d[[1, k]] st[[k, 1, j]], {k, Length[st]}]], {j, m}],
       Append[Association[Table[q -> rc[F, Sum[If[d[[1, k]] === 0, 0, d[[1, k]] st[[k, 2]][q]], {k, Length[st]}]], {q, lo, i - 1}]], i -> d[[2]]]},
      {d, sol}],
    {i, lo, hi}];
  st];

brGPolarAtInfinity::usage = "brGPolarAtInfinity[L, h] is an element V0 with h + V0 regular over z = infinity (th = a), a combination of the z^j w_i with j > -delta_i: poles only there (and over z = 0 when some delta_i >= 2).";
brGPolarAtInfinity[L_Association, h_List] := Module[{F = L["F"], B = L["B"], z = L["z"], w = Unique["Bronstein`Private`brw"]},
  Table[
    With[{d = B["delta"][[i]]},
      If[h[[i]] === 0 || rcDeg[F, h[[i]], z] <= -d, 0,
        With[{s = brRatSeries[F, h[[i]], z, "Inf", d - 1]},
          rc[F, -Sum[s[[2, j]] z^(-(s[[1]] + j - 1)), {j, Length[s[[2]]]}]]]]],
    {i, B["m"]}]];

brGPrincipal::usage = "brGPrincipal[L, rs, hs, full] is a basis {c, V}, one element per dimension of the space of the c in C0^m for which some V in K without normal poles over th != a satisfies: Sum c_j r_j - D V is regular at every special place, and Sum c_j h_j + V is regular over th = a (coordinate lists on the level record L). With full True the coefficients of D V at the orders 0 <= i < e are matched too when th is no exponential; V is then unique up to k, as it is for an exponential (otherwise up to an element with constant principal parts of order <= e; k + C th when n = 1).";
brGPrincipal[L_Association, rs_List, hs_List, full_] := Module[{F = L["F"], B = L["B"], z = L["z"], m = Length[rs], exp = L["kind"] === "Exp", pls, V0,
    data, p = 0, q = 0, den, bas, A = {}, R = {}, off, tot, res, zz, cs, Vs, ech},
  If[m === 0, Return[{}, Module]];
  V0 = brGPolarAtInfinity[L, #] & /@ hs;
  pls = brPlaces[L];
  data = Table[
    Module[{P = pl, e = pl["e"], sr, s0, lo, hi},
      hi = If[TrueQ[full] && !exp, e - 1, -1];
      sr = brPlaceSeries[L, P, #, hi] & /@ rs;
      s0 = brPlaceSeries[L, P, #, -1] & /@ V0;
      lo = Min[0, Min[Keys[#], 0] & /@ sr] - If[exp, 0, e];
      With[{pp = Ceiling[-Min[lo, Min[Keys[#], 0] & /@ s0]/e]}, If[P["at"] === "Inf", p = Max[p, pp], q = Max[q, pp]]];
      {P, lo, s0, sr, hi}],
    {pl, pls}];
  data = Function[d, Append[d, If[exp && d[[2]] === 0, Table[{UnitVector[m, j], <||>}, {j, m}],
      brGPlaceParts[L, d[[1]], d[[4]], d[[2]], d[[5]]]]]] /@ data;
  If[AnyTrue[data, #[[6]] === {} &], Return[{}, Module]];
  (* the space of the candidates over k *)
  den = kc[F, z^p If[exp, (z + 1/L["a"])^q, 1]];
  bas = Flatten[Table[rc[F, z^t/den] UnitVector[B["m"], i], {i, B["m"]}, {t, 0, p + q - B["delta"][[i]]}], 1];
  tot = Total[Length[#[[6]]] & /@ data];
  off = 0;
  Do[
    Module[{P = d[[1]], e = d[[1]]["e"], sb, sig = d[[6]], ns = Length[d[[6]]], pp},
      pp = If[P["at"] === "Inf", p, q];
      sb = brPlaceSeries[L, P, #, -1] & /@ bas;
      Do[
        With[{la = brGRelative[P, Lookup[#, i, 0]] & /@ sb,
              rv = brGRelative[P, Lookup[#[[2]], i, 0]] & /@ sig,
              r0 = brGRelative[P, Lookup[#, i, 0]] & /@ d[[3]]},
          Do[
            AppendTo[A, If[la === {}, {}, la[[All, u]]]];
            AppendTo[R, Table[
              If[off < s <= off + ns, rc[F, rv[[s - off, u]] - Sum[If[sig[[s - off, 1, j]] === 0, 0, sig[[s - off, 1, j]] r0[[j, u]]], {j, m}]], 0],
              {s, tot}]],
            {u, P["n"]}]],
        {i, -pp e, -1}];
      (* the same c at every place *)
      If[off > 0,
        Do[
          AppendTo[A, ConstantArray[0, Length[bas]]];
          AppendTo[R, Table[Which[s <= Length[data[[1, 6]]], data[[1, 6, s, 1, j]], off < s <= off + ns, -sig[[s - off, 1, j]], True, 0], {s, tot}]],
          {j, m}]];
      off += ns],
    {d, data}];
  res = brKParamSolve[L["low"], A, R, Length[bas], tot];
  If[res[[1]] === {}, Return[{}, Module]];
  zz = Table[Table[Together[Sum[s[[k]] data[[1, 6, k, 1, j]], {k, Length[data[[1, 6]]]}]], {j, m}], {s, res[[1]]}];
  Vs = Table[
    With[{v1 = If[bas === {}, afZero[B], brC0Combine[F, res[[2, i]], bas]]}, afPlus[F, v1, brC0Combine[F, zz[[i]], V0]]], {i, Length[zz]}];
  (* one element per dimension of the space of the c *)
  ech = kRowEchelon[brC0Field[], zz];
  Table[{ech[[1, i]], brC0Combine[F, ech[[3, i]], Vs]}, {i, Length[ech[[2]]]}]];

(* --------------------------------------------------------------- primitives *)

brGTraceForm::usage = "brGTraceForm[L] is the matrix Tr(w_i w_j) of the integral basis of the level record L (over k[z]). Memoised in brPlaceMemo.";
brGTraceForm[L_Association] := Module[{key = {"trace", L["z"]}, F = L["F"], B = L["B"], tr, T},
  If[KeyExistsQ[brPlaceMemo, key], Return[brPlaceMemo[key], Module]];
  tr = Table[kc[F, Total[Diagonal[afMultMatrix[F, B, afUnit[B, i]]]]], {i, 0, B["m"] - 1}];
  T = Table[kc[F, Sum[tr[[k[[1]] + 1]] k[[2]], {k, B["tensor"][[i, j]]}]], {i, B["m"]}, {j, B["m"]}];
  brPlaceMemo[key] = T;
  T];

brGNormalConditions::usage = "brGNormalConditions[L, rs] is a basis over C0 of the c in C0^m for which every residue of Sum c_i rs[[i]] at a normal place over th != a is zero (rs with squarefree normal denominators): h = G/(Ds Dn') (brGResidueData) lies in the radical of O/Dn O, the radical of its trace form.";
brGNormalConditions[L_Association, rs_List] := Module[{F = L["F"], z = L["z"], B = L["B"], m = Length[rs], dn, Dn, sp, T, inv, hs, rows},
  dn = kLCM[F, (First[brGDenominator[L, #]] & /@ rs), z];
  {Dn, sp} = brGSplitSpecial[L, dn];
  If[kDeg[F, Dn, z] <= 0, Return[IdentityMatrix[m], Module]];
  T = brGTraceForm[L];
  inv = kInvMod[F, kRem[F, kc[F, sp recordD[F, B, Dn]], Dn, z], Dn, z];
  If[inv === None, throwInternal["brGNormalConditionsNotNormal"]];
  hs = Table[kRem[F, kc[F, kRem[F, kc[F, rc[F, # dn]], Dn, z] inv], Dn, z] & /@ r, {r, rs}];
  hs = Table[kRem[F, kc[F, h . T[[j]]], Dn, z], {h, hs}, {j, B["m"]}];
  rows = Flatten[Table[Coefficient[hs[[j, i]], z, t], {i, B["m"]}, {t, 0, kDeg[F, Dn, z] - 1}, {j, m}], 1];
  brC0Null[L["low"], rows, m]];

brGBelowConditions::usage = "brGBelowConditions[L, qs] is a basis over C0 of the c in C0^m for which Sum c_i qs[[i]] lies in k (coordinate lists on the level record L).";
brGBelowConditions[L_Association, qs_List] := Module[{F = L["F"], z = L["z"], m = Length[qs], den, nums, rows = {}, d},
  If[AllTrue[qs, brGBelow[L, #] =!= None &], Return[IdentityMatrix[m], Module]];
  den = kLCM[F, Flatten[Denominator[rc[F, #]] & /@ # & /@ qs], z];
  den = If[kDeg[F, den, z] <= 0, 1, kMonic[F, den, z]]; d = Max[0, kDeg[F, den, z]];
  nums = Map[kc[F, rc[F, # den]] &, qs, {2}];
  (* the coordinate on w_0 = 1 must be a multiple s den of the denominator, s its coefficient at z^d *)
  nums = Table[ReplacePart[u, 1 -> kc[F, u[[1]] - Coefficient[u[[1]], z, d] den]], {u, nums}];
  rows = Flatten[Table[Coefficient[nums[[j, i]], z, t], {i, L["B"]["m"]},
    {t, 0, Max[0, Table[If[nums[[j, i]] === 0, 0, Exponent[nums[[j, i]], z]], {j, m}]]}, {j, m}], 1];
  brC0Null[L["low"], rows, m]];

brPrimitives::usage = "brPrimitives[K, gs] is a basis over C0 of the pairs {c, z} with D z = Sum c_i gs[[i]], z in the DField K (the constants of K with c = 0 included).";
brPrimitives[K_Association, gs0_List] := Module[{F = K["F"], gs, m = Length[gs0], L, hr, C0, C1, C2, r1, h1, V1, pr, q, kd, sub, cst, eta, nq},
  gs = rc[F, #] & /@ gs0;
  cst := Table[{ConstantArray[0, m], b}, {b, brConstBasis[K]}];
  If[AllTrue[gs, # === 0 &], Return[Join[Table[{UnitVector[m, i], 0}, {i, m}], cst], Module]];
  If[K["monos"] === {}, Return[Join[{#, 0} & /@ brC0Null[K, {gs}, m], cst], Module]];
  L = brGLevel[K, gs];
  hr = brGHermite[L, brGIn[L, #]] & /@ gs;
  C0 = brGNormalConditions[L, Last /@ hr];
  If[C0 === {}, Return[cst, Module]];
  h1 = brC0Combine[L["F"], #, First /@ hr] & /@ C0;
  r1 = brC0Combine[L["F"], #, Last /@ hr] & /@ C0;
  pr = brGPrincipal[L, r1, h1, True];
  If[pr === {}, Return[cst, Module]];
  q = afMinus[L["F"], brC0Combine[L["F"], #[[1]], r1], brGD[L, #[[2]]]] & /@ pr;
  C2 = brGBelowConditions[L, q];
  If[C2 === {}, Return[cst, Module]];
  q = brGBelow[L, brC0Combine[L["F"], #, q]] & /@ C2;
  V1 = brC0Combine[L["F"], #, Last /@ pr] & /@ C2;
  C1 = Map[Together, C2 . (First /@ pr), {2}];
  h1 = brC0Combine[L["F"], #, h1] & /@ C1;
  C1 = Map[Together, C1 . C0, {2}];
  nq = Length[q];
  (* what is left lies in k; a multiple of th = Int eta with a constant coefficient may absorb a part of it *)
  kd = L["low"]; eta = If[L["kind"] === "Exp", {}, rc[kd["F"], # L["eta"]] & /@ brConstBasis[kd]];
  sub = brPrimitives[kd, Join[q, eta]];
  hr = Table[brGOut[L, afPlus[L["F"], h1[[i]], V1[[i]]]], {i, nq}];
  Table[
    {Table[Together[Sum[s[[1, i]] C1[[i, j]], {i, nq}]], {j, m}],
     rc[F, Sum[If[s[[1, i]] === 0, 0, s[[1, i]] hr[[i]]], {i, nq}] + brGUp[L, s[[2]]] -
       If[eta === {}, 0, L["th"] Sum[s[[1, nq + j]] brGUp[L, brConstBasis[kd][[j]]], {j, Length[eta]}]]]},
    {s, sub}]];

brPrimitive::usage = "brPrimitive[K, g] is an element z of the DField K with D z = g, or None (a proof that there is none).";
brPrimitive[K_Association, g_] := Module[{s = brPrimitives[K, {g}], h},
  h = SelectFirst[s, #[[1, 1]] =!= 0 &, None];
  If[h === None, None, rc[K["F"], h[[2]]/h[[1, 1]]]]];
