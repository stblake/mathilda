(* ::Package:: *)

(* ========================================================================== *)
(* GeneralLogPart.m -- the residues at the special places and the             *)
(*                     logarithms on a general level ([B] Sec 2.4-2.6).      *)
(*                                                                            *)
(* f0 is a traceless element of K = k(th, y): Tr_(K/k(th)) f0 = 0 (the trace  *)
(* part is integrated in k(th), GeneralIntegrate.m).  If f0 = v' + Sum c_i    *)
(* u_i'/u_i, applying 1 - Tr/n gives such a formula with v and every          *)
(* logarithmic derivative traceless, so no element of k is left over.        *)
(*                                                                            *)
(* RESIDUES r_P = Sum c_i ord_P(u_i), written r_P = e_P h(P):                *)
(*   normal places   h = G/(Ds Dn') (GeneralResidues.m);                      *)
(*   th = infinity, th' = eta: the coefficient of f0 at tau^e is             *)
(*     (an element of D KP) - h(P) eta  ([B] Def. 2.10, Prop. 2.11);          *)
(*   th = e^w: the differential X dth/th = Sum c_i d_k(u_i)/u_i relative to   *)
(*     k (brGExpDifferential, [B] pp. 155-157) has the residues r_P at every  *)
(*     place, simple poles only, and is determined by its expansion at ONE    *)
(*     special place, one Risch equation over the residue field per          *)
(*     coefficient; no assumption on eta is needed.                          *)
(*                                                                            *)
(* DIVISORS.  A Q-basis b_j of the h(P) gives divisors D_j of degree 0 with   *)
(* Sum r_P P = Sum b_j D_j; f0 elementary implies that a multiple of every    *)
(* D_j is principal ([B] Props. 2.13, 2.24).  The class group is that of the  *)
(* curve over the constant field k: Trager's ideals, generator and torsion    *)
(* bound (TorsionGeneral.m) at a specialisation of x, t_1, ... and the        *)
(* parameters (Theorem T4).                                                   *)
(* ========================================================================== *)

brGTraceVec::usage = "brGTraceVec[L, v] is the trace Tr_(K/k(th)) of the coordinate list v on the level record L, a rational function of z over k.";
brGTraceVec[L_Association, v_List] := Module[{F = L["F"], T = brGTraceForm[L], one = brGOne[L]},
  (* Tr(w_i) = Sum_j one_j Tr(w_i w_j) *)
  rc[F, Sum[If[v[[i]] === 0 || one[[j]] === 0, 0, v[[i]] one[[j]] T[[i, j]]], {i, Length[v]}, {j, Length[v]}]]];

brGLogResidue::usage = "brGLogResidue[L, P, f0] is the constant h(P) = r_P/e_P of the traceless f0 at the place P over th = infinity for th' = eta: the lambda with [f0]_e + lambda eta in D(KP), [f0]_e the coefficient at tau^e. Throws NonElementary when there is none ([B] Prop. 2.11).";
brGLogResidue[L_Association, P_Association, f0_List] := Module[{KP = P["K"], F = P["K"]["F"], c, bs, s},
  c = Lookup[brPlaceSeries[L, P, f0, P["e"]], P["e"], 0];
  If[c === 0, Return[0, Module]];
  bs = brConstBasis[KP];
  s = SelectFirst[brPrimitives[KP, Prepend[rc[F, # P["eta"]] & /@ bs, c]], #[[1, 1]] =!= 0 &, None];
  If[s === None, throwNonElementary["no residue at a place over th = infinity (Bronstein 1990, Def. 2.10 and Prop. 2.11)"]];
  rc[F, Rest[s[[1]]] . bs/s[[1, 1]]]];

brGRadical::usage = "brGRadical[L, p] is the monic squarefree part of p in k[z] without the special primes.";
brGRadical[L_Association, p_] := Module[{F = L["F"], z = L["z"], pn = First[brGSplitSpecial[L, p]]},
  If[kDeg[F, pn, z] <= 0, 1, kc[F, Times @@ (First /@ brFieldSquareFree[F, pn, z])]]];

brGExpDifferential::usage = "brGExpDifferential[L, r1, rd] is the element X of K with X dth/th = Sum c_i d_k(u_i)/u_i for the logarithmic part of r1 (th = e^w; r1 regular at the special places, rd = brGResidueData of it), up to an additive element of k: ord_P X >= 1 - e_P or the residue e_P h(P) at the normal places, regular at the special ones, and at one special place X_l = (l eps/eta) U_l for l >= 1, D U_l + l eps U_l = [r1]_l. Throws NonElementary when no such X exists ([B] pp. 155-157).";
brGExpDifferential[L_Association, r1_List, rd_Association] := Module[{F = L["F"], B = L["B"], z = L["z"], T = brGTraceForm[L], Dn = rd["Dn"], M, M1, inv, H,
    zeta, bas, nb, A = {}, R = {}, P, KP, FP, sg, N1 = 0, N2, ech, S, sr, U, sol, nums, d, m = L["B"]["m"]},
  M = brGRadical[L, kc[F, Dn Det[T]]]; M = kMonic[F, M, z]; d = Max[0, kDeg[F, M, z]];
  M1 = kExactQuo[F, M, Dn, z];
  zeta = kc[F, -z (L["a"] z + 1)];
  bas = Flatten[Table[rc[F, z^t/M] UnitVector[m, i], {i, m}, {t, 0, d - B["delta"][[i]]}], 1];
  nb = Length[bas];
  If[d > 0,
    (* the values e_P^(-1) r_P: h over Dn, 0 over the rest of M *)
    H = If[kDeg[F, Dn, z] <= 0, afZero[B],
      With[{i1 = kInvMod[F, kRem[F, M1, Dn, z], Dn, z]}, kRem[F, kc[F, # M1 i1], M, z] & /@ rd["h"]]];
    inv = kInvMod[F, kRem[F, kc[F, zeta D[M, z]], M, z], M, z];
    nums = Table[kRem[F, kc[F, kc[F, rc[F, # M]] inv], M, z] & /@ b, {b, bas}];
    nums = Map[kRem[F, kc[F, #], M, z] &, Append[nums, H] . T, {2}];
    Do[
      AppendTo[A, Table[Coefficient[nums[[l, j]], z, t], {l, nb}]];
      AppendTo[R, {Coefficient[nums[[nb + 1, j]], z, t]}],
      {j, m}, {t, 0, d - 1}]];
  P = First[SortBy[brPlaces[L], {If[fieldExtQ[#["K"]["F"]], 1, 0], #["n"], #["e"]} &]];
  KP = P["K"]; FP = KP["F"]; sg = If[P["at"] === "Inf", -1, 1];
  N2 = 2 P["e"];
  While[True,
    S = brPlaceSeries[L, P, #, N2] & /@ bas;
    sr = brPlaceSeries[L, P, r1, N2];
    Do[
      U = brPRDEMono[KP, rc[FP, l P["eps"]], {Lookup[sr, l, 0]}];
      If[U === {}, throwNonElementary["the expansion of the logarithmic part at a special place does not exist (Bronstein 1990, p. 156, eq. (*))"]];
      With[{x = brGRelative[P, rc[FP, sg l/P["e"] U[[1, 2]]/U[[1, 1, 1]]]], la = brGRelative[P, Lookup[#, l, 0]] & /@ S},
        Do[AppendTo[A, la[[All, u]]]; AppendTo[R, {x[[u]]}], {u, P["n"]}]],
      {l, N1 + 1, N2}];
    ech = kRowEchelon[F, MapThread[Join, {A, R}], False];
    If[MemberQ[ech[[2]], nb + 1], throwNonElementary["no relative differential with the residues and the expansion of the logarithmic part (Bronstein 1990, p. 157, system (S))"]];
    (* only the constants k remain free *)
    If[Length[ech[[2]]] >= nb - 1, Break[]];
    N1 = N2; N2 = 2 N2];
  sol = ConstantArray[0, nb];
  Do[sol[[ech[[2, i]]]] = ech[[1, i, nb + 1]], {i, Length[ech[[2]]]}];
  brC0Combine[F, sol, bas]];

brGSpecialResidues::usage = "brGSpecialResidues[L, f0, r1, rd] is the list of the constants h(P) = r_P/e_P of the traceless f0 at the places of brPlaces[L] (r1 = f0 minus derivatives, regular at the special places, for an exponential; rd its normal residue data).";
brGSpecialResidues[L_Association, f0_List, r1_List, rd_Association] := Module[{pls = brPlaces[L], F = L["F"], X, x0, kap, vals},
  If[L["kind"] =!= "Exp", Return[brGLogResidue[L, #, f0] & /@ pls, Module]];
  If[rd["R"] === 1 && Length[pls] === 2 && AllTrue[pls, #["f"] === 1 &], Return[{0, 0}, Module]];
  X = brGExpDifferential[L, r1, rd];
  x0 = Lookup[brPlaceSeries[L, #, X, 0], 0, 0] & /@ pls;
  (* X is known up to k: the mean over the fibre th = infinity becomes 0, as for the
     residues of a traceless element, whose conjugates then keep opposite values *)
  kap = Sum[If[pls[[i]]["at"] === "Inf", pls[[i]]["e"] brGRelTrace[pls[[i]], x0[[i]]], 0], {i, Length[pls]}]/L["n"];
  vals = MapThread[Function[{P, v}, rc[P["K"]["F"], If[P["at"] === "Inf", -1, 1] (v - (kap /. P["rule"]))]], {pls, x0}];
  If[!And @@ MapThread[brDFConstantQ[#1["K"], #2] &, {pls, vals}],
    throwNonElementary["a residue at a special place is not constant (Bronstein 1990, Def. 2.21)"]];
  vals];

brGRelElement::usage = "brGRelElement[P, v] is the element Sum v_j g^j of the extension record P (\"K\" over \"low\", \"rule\", \"n\", generator g) for the list v over its base.";
brGRelElement[P_Association, v_List] := Module[{F = P["K"]["F"], g},
  g = Lookup[P, "gen", If[P["n"] === 1, 1, F["t"]]];
  rc[F, Sum[If[v[[j + 1]] === 0, 0, (v[[j + 1]] /. P["rule"]) If[j === 0, 1, g^j]], {j, 0, P["n"] - 1}]]];

brGRelMult::usage = "brGRelMult[P, e] is the matrix over the base of the extension record P of multiplication by e (row j the coordinates of e g^j).";
brGRelMult[P_Association, e_] := Table[brGRelative[P, rc[P["K"]["F"], e brGRelElement[P, UnitVector[P["n"], j]]]], {j, P["n"]}];

brGRelTrace::usage = "brGRelTrace[P, e] is the trace of e from the extension record P to its base.";
brGRelTrace[P_Association, e_] := rc[P["low"]["F"], Tr[brGRelMult[P, e]]];

brGRelMinPoly::usage = "brGRelMinPoly[P, e, s] is the monic minimal polynomial in s of e over the base of the extension record P.";
brGRelMinPoly[P_Association, e_, s_Symbol] := With[{M = brGRelMult[P, e], F = P["low"]["F"]},
  brGMinPoly[F, Function[v, rc[F, #] & /@ (v . M)], UnitVector[P["n"], 1], s]];

brGSpecialValues::usage = "brGSpecialValues[L, at, vals] is an element Sum a_i w_i (a_i in k) with the value vals[[i]] at the i-th place of brPlaces[L] over the special prime at (\"Inf\" or \"Zero\"; the entries of other places are ignored).";
brGSpecialValues[L_Association, at_String, vals_List] := Module[{pls = brPlaces[L], A = {}, b = {}, m = L["B"]["m"], r},
  Do[If[pls[[i]]["at"] === at,
      With[{P = pls[[i]]},
        A = Join[A, Transpose[Table[brGRelative[P, Lookup[brPlaceSeries[L, P, UnitVector[m, j], 0], 0, 0]], {j, m}]]];
        b = Join[b, List /@ brGRelative[P, vals[[i]]]]]], {i, Length[pls]}];
  r = brKParamSolve[L["low"], A, b, m, 1];
  If[r[[1]] === {}, throwInternal["brGSpecialValues"]];
  rc[L["F"], #/r[[1, 1, 1]]] & /@ r[[2, 1]]];

brGConstantSplitting::usage = "brGConstantSplitting[L, R, Z] is the extension record of k by the roots of the squarefree polynomial R(Z) with constant coefficients: <|\"K\", \"low\", \"rule\", \"n\", \"gen\", \"Pinv\", \"roots\", \"q\", \"Z\"|>, gen a constant generator with minimal polynomial q(Z) over k. Unimplemented above degree brOption[\"GeneralResidueDegree\"].";
brGConstantSplitting[L_Association, R_, Z_Symbol] := Module[{K = L["low"], F, rule, pl, fl, bad, ad, s, roots, n, E, pr, cands},
  F = K["F"]; rule = If[fieldExtQ[F], {F["t"] -> F["t"]}, {}]; pl = R;
  While[True,
    fl = First /@ brFieldFactorList[K["F"], pl, Z];
    bad = SelectFirst[SortBy[fl, Exponent[#, Z] &], Exponent[#, Z] > 1 &, None];
    If[bad === None, Break[]];
    If[fieldDegree[K["F"]]/fieldDegree[F] Exponent[bad, Z] > brOption["GeneralResidueDegree"],
      throwUnimplemented["GeneralLogPart:residue-field", "the field of all residues is too large", <|"R" -> R|>]];
    s = Unique["Bronstein`Private`brs"];
    ad = brDFAdjoin[K, bad /. Z -> s, s, None];
    K = ad["K"];
    If[ad["old"] =!= {}, pl = kc[K["F"], pl /. ad["old"]]; rule = (#[[1]] -> rc[K["F"], #[[2]] /. ad["old"]]) & /@ rule]];
  roots = kc[K["F"], -Coefficient[#, Z, 0]] & /@ fl;
  n = fieldDegree[K["F"]]/fieldDegree[F];
  cands = If[n === 1, {1}, Join[roots, Table[Sum[(j + k)^(j - 1) roots[[j]], {j, Length[roots]}], {k, 0, 12}]]];
  pr = brGPrimitive[K, L["low"], rule, n, cands];
  If[pr === None, throwInternal["brGConstantSplitting"]];
  E = <|"K" -> K, "low" -> L["low"], "rule" -> rule, "n" -> n, "gen" -> pr[[1]], "Pinv" -> pr[[2]], "roots" -> roots, "Z" -> Z|>;
  Append[E, "q" -> If[n === 1, Z, brGRelMinPoly[E, pr[[1]], Z]]]];
brOption["GeneralResidueDegree"] = 24;

brGRecordOver::usage = "brGRecordOver[L, E] is the curve record of L over the constant extension record E of k, with the tower derivation.";
brGRecordOver[L_Association, E_Association] := Module[{B = L["B"], F1 = E["K"]["F"], mp},
  mp = If[E["n"] === 1, Identity, Function[e, If[E["rule"] === {}, e, e /. E["rule"]]]];
  If[E["n"] === 1, B, Join[B, <|"g" -> kc[F1, mp[B["g"]]], "h" -> (rc[F1, mp[#]] & /@ B["h"]),
    "W" -> Map[rc[F1, mp[#]] &, B["W"], {2}], "Winv" -> Map[rc[F1, mp[#]] &, B["Winv"], {2}],
    "tensor" -> Map[{#[[1]], kc[F1, mp[#[[2]]]]} &, B["tensor"], {3}],
    "E" -> kc[F1, mp[B["E"]]], "Md" -> Map[kc[F1, mp[#]] &, B["Md"], {2}],
    "Der" -> Append[E["K"]["der"], L["z"] -> kc[F1, mp[L["z"] /. B["Der"]]]]|>]]];

brGDivisorGenerator::usage = "brGDivisorGenerator[L, E, BE, data, c] is {N, u}: u a generator over E of N times the divisor Sum_i c_i delta_i (delta_i the places over data[\"Dn\"] where data[\"H\"] has the value E[\"roots\"][[i]], with their ramification indices). Throws NonElementary when no multiple is principal.";
brGDivisorGenerator[L_Association, E_Association, BE_Association, data_Association, c_List] := Module[{F1 = E["K"]["F"], I1 = idealUnit[BE], u, vs, G, r, ctx, Pw},
  Do[If[c[[i]] =!= 0, I1 = idealTimes[F1, BE, I1, idealPower[F1, BE, data["deltas"][[i]], c[[i]]]]], {i, Length[c]}];
  u = principalGenerator[F1, BE, I1];
  If[u =!= None, Return[{1, u}, Module]];
  If[BE["genus"] === 0, throwInternal["brGDivisorGeneratorGenus0"]];
  vs = L["low"]["vars"];
  If[!fieldExtQ[L["F"]],
    (* Theorem T4 with x, t_1, ... in the role of parameters *)
    G = kRem[L["F"], kc[L["F"], # D[data["Dn"], L["z"]]], data["Dn"], L["z"]] & /@ data["H"];
    r = rc[L["F"], #/data["Dn"]] & /@ G;
    ctx = <|"B" -> KeyDrop[L["B"], "Der"], "r" -> r, "Dn" -> data["Dn"], "K" -> F1, "roots" -> E["roots"], "R" -> data["R"], "Z" -> data["Z"],
      "degs" -> (idealNormDegree[F1, BE, #] & /@ data["deltas"])|>;
    Return[Block[{tragerParams = brWithParams[vs], generalNoGaloisImages = True},
      If[tragerParams === {}, generalBasisTorsion[ctx, generalGoodPrimes[ctx, 2], c, F1, BE, I1],
        generalParamBasisTorsion[ctx, c, F1, BE, I1]]], Module]];
  (* k has an algebraic generator: small multiples only, no verdict *)
  Pw = I1;
  Do[
    Pw = idealTimes[F1, BE, Pw, I1];
    u = principalGenerator[F1, BE, Pw];
    If[u =!= None, Return[{nn, u}, Module]],
    {nn, 2, brOption["GeneralSmallMultiples"]}];
  throwUnimplemented["GeneralLogPart:torsion-algebraic", "the order of a divisor class over an algebraic extension of the tower"]];
brOption["GeneralSmallMultiples"] = 6;

brGSplitVectors::usage = "brGSplitVectors[c, degs, genus] is a list of {q, v}, v integer vectors of degree v . degs = 0, with Sum q v = c, chosen for small entries: one vector of entries 0, 1, -1 for every absolute value in c when each has degree 0; else, on genus 0 (where every divisor of degree 0 is principal), one vector for every place against the place of the smallest degree; else {{1, c}}.";
brGSplitVectors[c_List, degs_List, genus_Integer] := Module[{av = Union[Abs[DeleteCases[c, 0]]], vs, p, idx},
  If[Length[av] <= 1 && (av === {} || av === {1}), Return[If[av === {}, {}, {{1, c}}], Module]];
  vs = Function[a, {a, Which[# === a, 1, # === -a, -1, True, 0] & /@ c}] /@ av;
  If[AllTrue[vs, #[[2]] . degs === 0 &], Return[vs, Module]];
  If[genus =!= 0, Return[{{1, c}}, Module]];
  idx = Select[Range[Length[c]], c[[#]] =!= 0 &];
  p = First[SortBy[idx, {degs[[#]], -Abs[c[[#]]]} &]];
  (* q > 0: each piece keeps the orientation of c. A generator of the inverse divisor is
     the reciprocal, which can be far larger ({-3, 1} against {3, -1}) *)
  Function[i, With[{g = GCD[degs[[i]], degs[[p]]], s = Sign[c[[i]]]},
    {Abs[c[[i]]] g/degs[[p]], s ((degs[[p]]/g) UnitVector[Length[c], i] - (degs[[i]]/g) UnitVector[Length[c], p])}]] /@ DeleteCases[idx, p]];

brGSplitGenerators::usage = "brGSplitGenerators[L, E, BE, data, c] is a list of {q, u} with Sum q div(u) = Sum_i c_i delta_i: generators of the divisors of brGSplitVectors when each has a principal multiple, else the single generator of brGDivisorGenerator for the whole. Only the whole gives a verdict. The size of a generator grows with the multiplicities: residues in the ratio 80 : -81 : 1 need the 81st power of a function in one logarithm and none in two.";
brGSplitGenerators[L_Association, E_Association, BE_Association, data_Association, c_List] := Module[{F1 = E["K"]["F"], one, vs, r},
  one = Function[{q, v}, With[{Nu = brGDivisorGenerator[L, E, BE, data, v]}, {q/Nu[[1]], Nu[[2]]}]];
  vs = brGSplitVectors[c, idealNormDegree[F1, BE, #] & /@ data["deltas"], BE["genus"]];
  If[Length[vs] <= 1, Return[one @@@ vs, Module]];
  r = brCatch[one @@@ vs];
  If[brFailQ[r], {one[1, c]}, r]];

brGResidueIdeal::usage = "brGResidueIdeal[E, BE, H, Dn, al, e] is the ideal over the constant extension record E of the places over Dn at which the integral element H (over k) has the value al, each with its ramification index (e = 1 when the places over Dn are unramified, else n).";
brGResidueIdeal[E_Association, BE_Association, H_List, Dn_, al_, e_Integer] := Module[{F1 = E["K"]["F"], up, d1, J},
  up = Function[c, If[E["rule"] === {}, c, c /. E["rule"]]];
  d1 = kc[F1, up[Dn]];
  J = idealFromGenerators[F1, BE, {d1 afOne[BE], MapIndexed[kc[F1, up[#1] - If[First[#2] === 1, al, 0]] &, H]}, d1];
  If[e === 1, J, idealPowerPlusD[F1, BE, J, e, d1]]];

brGLogDerivative::usage = "brGLogDerivative[E, BE, logs] is Sum c_j D(u_j)/u_j over the pairs {c_j, u_j}, averaged over the conjugates of the constant extension record E: a coordinate list over k.";
brGLogDerivative[E_Association, BE_Association, logs_List] := Module[{F1 = E["K"]["F"], T},
  T = Fold[afPlus[F1, #1, #2] &, afZero[BE],
    (afScale[F1, #[[1]], afTimes[F1, BE, afD[F1, BE, #[[2]]], rationalElementInverse[F1, BE, #[[2]]]]]) & /@ logs];
  If[E["n"] === 1, T, rc[E["low"]["F"], brGRelTraceZ[E, #]/E["n"]] & /@ T]];

brGOrbitLogs::usage = "brGOrbitLogs[L, H, Dn, R, Z, e] is the orbit construction: for every irreducible factor q of R over k one function u over k(gamma), q(gamma) = 0, with div u = N delta_gamma - (N deg delta_gamma/n) (z)_0, the logarithms being Sum over the roots of gamma/N Log[u(gamma)]. The multiple of the fibre z = 0 is the divisor of a function of th, which the traceless part does not see (bronstein_extensions.tex, G7). A list of {E, BE, {{c, u}}}, or None when some class is not principal for the N <= n tried.";
brGOrbitLogs[L_Association, H_List, Dn_, R_, Z_Symbol, e_Integer] := Module[{n = L["n"], out},
  out = Catch[Function[q, Module[{E, BE, F1, J, kap, N1, u = None, I1},
      E = brGConstantRoot[L, q[[1]], Z]; F1 = E["K"]["F"]; BE = brGRecordOver[L, E];
      J = brGResidueIdeal[E, BE, H, Dn, E["gen0"], e];
      kap = idealNormDegree[F1, BE, J];
      N1 = n/GCD[n, kap];
      Do[
        If[Divisible[N0 kap, n],
          I1 = idealPower[F1, BE, J, N0];
          u = principalGenerator[F1, BE, <|"M" -> I1["M"], "den" -> kc[F1, I1["den"] L["z"]^(N0 kap/n)]|>];
          If[u =!= None, N1 = N0; Break[]]],
        {N0, N1, n, N1}];
      If[u === None, Throw[None, "brGOrbitLogs"]];
      {E, BE, {{rc[F1, E["n"] E["gen0"]/N1], u}}}]] /@ brFieldFactorList[L["F"], R, Z], "brGOrbitLogs"];
  out];

brGLogPart::usage = "brGLogPart[L, h, hP] is the logarithmic part with the residues e_P h(P): h = brGResidueData's Association for the normal places, hP the values at brPlaces[L]. None without residues, else <|\"groups\" -> {{E, BE, {{c_j, u_j}, ...}}, ...}, \"T\"|>: E a constant extension record of k, the logarithms the mean over its conjugates of Sum c_j Log[u_j], T the sum of their derivatives as a coordinate list over k. The orbit construction when a residue is not in k, else (or when it finds no function) a Q-basis over the field of all residues.";
brGLogPart[L_Association, rd_Association, hP_List] := Module[{F = L["F"], z = L["z"], B = L["B"], pls = brPlaces[L], Z = rd["Z"], R, E, BE, F1, H, Dn, parts, e, qb, groups = None, deltas, data},
  R = Times @@ Prepend[MapThread[If[#2 === 0, 1, brGRelMinPoly[#1, #2, Z]] &, {pls, hP}], rd["R"]];
  If[R === 1, Return[None, Module]];
  R = kc[F, Times @@ (First /@ brFieldSquareFree[F, kc[F, R], Z])];
  (* one integral element with the values h(P) at every place over Dn *)
  parts = Join[If[rd["R"] === 1, {}, {{rd["Dn"], rd["h"]}}],
    Table[With[{at = s[[1]]}, If[AnyTrue[Range[Length[pls]], pls[[#]]["at"] === at && hP[[#]] =!= 0 &], {s[[2]], brGSpecialValues[L, at, hP]}, Nothing]],
      {s, If[L["kind"] === "Exp", {{"Inf", z}, {"Zero", z + 1/L["a"]}}, {{"Inf", z}}]}]];
  Dn = kc[F, Times @@ (First /@ parts)];
  H = Table[kRem[F, kc[F, Sum[With[{o = kExactQuo[F, Dn, p[[1]], z]}, p[[2, i]] o kInvMod[F, kRem[F, o, p[[1]], z], p[[1]], z]], {p, parts}]], Dn, z], {i, B["m"]}];
  e = If[kDeg[F, kGCD[F, Dn, kc[F, Det[brGTraceForm[L]]], z], z] <= 0, 1, B["m"]];
  If[AnyTrue[brFieldFactorList[F, R, Z], Exponent[#[[1]], Z] > 1 &], groups = brGOrbitLogs[L, H, Dn, R, Z, e]];
  If[groups === None,
    E = brGConstantSplitting[L, R, Z]; F1 = E["K"]["F"];
    BE = brGRecordOver[L, E];
    deltas = brGResidueIdeal[E, BE, H, Dn, #, e] & /@ E["roots"];
    data = <|"H" -> H, "Dn" -> Dn, "R" -> R, "Z" -> Z, "deltas" -> deltas|>;
    (* independence over Q, the coordinates in Q(x, t_1, ..., params) read on monomials *)
    qb = Block[{tragerParams = brWithParams[L["low"]["vars"]]}, qBasis[F1, E["roots"]]];
    groups = {{E, BE, Join @@ Table[
      {rc[F1, qb["basis"][[j]] #[[1]]], #[[2]]} & /@ brGSplitGenerators[L, E, BE, data, qb["coeffs"][[All, j]]], {j, Length[qb["basis"]]}]}}];
  <|"groups" -> groups, "T" -> Fold[afPlus[F, #1, #2] &, afZero[B], brGLogDerivative @@@ groups]|>];

brGRelTraceZ::usage = "brGRelTraceZ[E, e] is the trace to k(z) of the rational function e of z over the constant extension record E of k.";
brGRelTraceZ[E_Association, e_] := Module[{c, tr, F = E["low"]["F"]},
  If[e === 0, Return[0, Module]];
  c = brGRelative[E, e];
  tr = Table[brGRelTrace[E, brGRelElement[E, UnitVector[E["n"], j]]], {j, E["n"]}];
  rc[F, c . tr]];
