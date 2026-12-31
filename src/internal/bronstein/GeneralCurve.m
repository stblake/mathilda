(* ::Package:: *)

(* ========================================================================== *)
(* GeneralCurve.m -- one level of the tower as a curve ([B] Sec 1-2).         *)
(*                                                                            *)
(* K = k(th)(y), th the top monomial of the DField K, k the field below it    *)
(* (a DField "low"), algebraically closed in K.  The level record puts K on   *)
(* the general curve engine of Trager's package (CurveGeneral.m):             *)
(*   - y is an element of K generating it over k(th), Y = d(th) y integral   *)
(*     over k[th];                                                           *)
(*   - z = 1/(th - a), a an integer over which the curve is unramified and   *)
(*     the integrand regular; Yv = z^kap Y.  z = infinity is then ordinary,  *)
(*     th = infinity is z = 0, and th = 0 is z = -1/a (a != 0 for an         *)
(*     exponential);                                                         *)
(*   - the derivation is D z = -z^2 D th: -eta z^2 (logarithm; x),           *)
(*     -eta (a z^2 + z) (exponential), so D maps k[z] to itself and its      *)
(*     special primes are z (both) and a z + 1 (exponential), exactly the    *)
(*     places over th = infinity and th = 0.                                 *)
(* The basis is integral over k[z] and normal at z = infinity, and           *)
(* E w_i' = Sum_j M_ij w_j for that derivation (recordD).                     *)
(*                                                                            *)
(* k is made algebraically closed in K: the elements of the basis without    *)
(* poles (delta_i = 0) span L(0), the algebraic closure of k in K; when it    *)
(* is larger than k its generator is adjoined to "low".                       *)
(* ========================================================================== *)

brGFlatCoords::usage = "brGFlatCoords[K, e] is the list of the coordinates in Q(vars) of the element e of the DField K on 1, al, ..., al^(N-1).";
brGFlatCoords[K_Association, e_] := Module[{F = K["F"], r, den},
  r = rc[F, e];
  If[!fieldExtQ[F], Return[{r}, Module]];
  den = Denominator[Together[r]];
  Together[#/den] & /@ PadRight[CoefficientList[Collect[Numerator[Together[r]], F["t"]], F["t"]], fieldDegree[F]]];

brGMatrixInverse::usage = "brGMatrixInverse[F, P] is the inverse of the square matrix P over the field F, or None when it is singular.";
brGMatrixInverse[F_Association, P_List] := Module[{n = Length[P], ech},
  ech = kRowEchelon[F, MapThread[Join, {P, IdentityMatrix[n]}], False];
  If[ech[[2]] =!= Range[n], None, ech[[1, All, n + 1 ;;]]]];

brGMinPoly::usage = "brGMinPoly[F, mult, one, s] is the monic minimal polynomial in s over F of the element e of a finite-dimensional F-algebra, mult the function v -> e v on coordinate lists and one the coordinates of 1.";
brGMinPoly[F_Association, mult_, one_List, s_Symbol] := Module[{ps = {one}, v = one, c},
  While[True,
    v = mult[v];
    c = kSolveVector[F, ps, v];
    If[c =!= None, Return[Collect[s^Length[ps] - c . s^Range[0, Length[ps] - 1], s, Together], Module]];
    AppendTo[ps, v]]];

brGPrimitive::usage = "brGPrimitive[K, low, rule, n, cands] is {c, Pinv}: c the first of the elements cands of the DField K generating it over k(th) (k the DField low, rule taking its algebraic generator into K, n = [K : k(th)]), Pinv the matrix taking coordinates on the powers of al to those on al_low^i c^j (ordered by j, then i). None when no candidate does.";
brGPrimitive[K_Association, low_Association, rule_List, n_Integer, cands_List] := Module[{F = K["F"], N0 = fieldDegree[low["F"]], a0, P, Pi},
  a0 = If[fieldExtQ[low["F"]], low["F"]["t"] /. rule, 1];
  Do[
    P = Flatten[Table[brGFlatCoords[K, a0^i c^j], {j, 0, n - 1}, {i, 0, N0 - 1}], 1];
    Pi = brGMatrixInverse[fieldBase[F], P];
    If[Pi =!= None, Return[{c, Pi}, Module]],
    {c, cands}];
  None];

brGRelative::usage = "brGRelative[L, e] is the list of the coordinates in k(th) of the element e of the flat DField of the level data L (\"K\", \"low\", \"n\", \"Pinv\") on 1, y, ..., y^(n-1).";
brGRelative[L_Association, e_] := Module[{N0 = fieldDegree[L["low"]["F"]], al, u},
  u = brGFlatCoords[L["K"], e] . L["Pinv"];
  al = If[N0 === 1, 1, L["low"]["F"]["t"]];
  Table[Sum[If[i === 0, 1, al^i] u[[j N0 + i + 1]], {i, 0, N0 - 1}], {j, 0, L["n"] - 1}]];

brGShift::usage = "brGShift[F, g, Y, th, den, exp] is the integer a of least absolute value (0, 1, -1, 2, ...; not 0 when exp is True) with disc_Y g(a, Y) and den(a) nonzero over F.";
brGShift[F_Association, g_, Y_Symbol, th_Symbol, den_, exp_] := Module[{k = If[TrueQ[exp], 1, 0], a},
  While[True,
    a = If[OddQ[k], (k + 1)/2, -k/2];
    If[kc[F, den /. th -> a] =!= 0 && kc[F, Discriminant[kc[F, g /. th -> a], Y]] =!= 0, Return[a, Module]];
    k++]];

brGLevelMemo::usage = "brGLevelMemo holds the level records built during one integration (brGRun), keyed by the field and its monomials.";
brGLevelMemo = <||>;

brGLevel::usage = "brGLevel[K, els, cands] is the level record of the DField K at its top monomial th, the integer a chosen so that the elements els of K are regular over th = a; cands the elements of K tried as y, the generator of K last. An Association with \"K\", \"low\" (the DField k, algebraically closed in K), \"rule\" (its algebraic generator in K), \"th\", \"kind\" (\"Var\", \"Log\", \"Exp\"), \"eta\" (in k), \"n\", \"y\", \"Pinv\", \"d\", \"a\", \"kap\", \"F\" (the field of k), \"z\", \"Y\", \"B\" (the general curve record with the tower derivation). Memoised in brGLevelMemo.";
brGLevel[K_Association, els_List, cands_List : {}] := Module[{key = {K["F"], K["vars"]}, old, L},
  old = Lookup[brGLevelMemo, Key[key], {}];
  L = SelectFirst[old, Function[l, AllTrue[els, brGRegularAtShiftQ[l, #] &]], None];
  If[L =!= None, Return[L, Module]];
  L = brGLevelBuild[K, els, cands, If[old === {}, None, First[old]]];
  brGLevelMemo[key] = Append[old, L];
  L];

brGRegularAtShiftQ::usage = "brGRegularAtShiftQ[L, e] is True when the coordinates of e on the powers of Y have no pole at th = a.";
brGRegularAtShiftQ[L_Association, e_] := AllTrue[brGRelative[L, e], kc[L["F"], Denominator[rc[L["F"], #]] /. L["th"] -> L["a"]] =!= 0 &];

brGLevelBuild::usage = "brGLevelBuild[K, els, cands, prev] is brGLevel without its memo; prev a level record of the same field with another integer a, or None.";
brGLevelBuild[K_Association, els_List, cands0_List, prev_] := Module[
  {low, rule, mono = Last[K["monos"]], th, eta, n, F, pr, L, h, d, H, kap, a, z = Unique["Bronstein`Private`brz"],
   Y = Unique["Bronstein`Private`brY"], g, B, der, cands, den, cst, it = 0},
  th = mono["sym"];
  {low, rule, eta} = Last[K["lower"]];
  If[prev =!= None, {low, rule, eta} = {prev["low"], prev["rule"], prev["eta"]}];
  cands = Join[If[prev === None, {}, {prev["y"]}], cands0, {If[fieldExtQ[K["F"]], K["F"]["t"], 1]}];
  While[True,
    If[++it > 2, throwInternal["brGLevelConstantClosure"]];
    F = low["F"]; n = fieldDegree[K["F"]]/fieldDegree[F];
    pr = brGPrimitive[K, low, rule, n, If[n === 1, {1}, cands]];
    If[pr === None, throwInternal["brGLevelPrimitive"]];
    L = <|"K" -> K, "low" -> low, "rule" -> rule, "th" -> th, "kind" -> mono["kind"], "eta" -> eta, "n" -> n, "y" -> pr[[1]],
      "Pinv" -> pr[[2]], "F" -> F, "z" -> z, "Y" -> Y|>;
    (* the monic relative polynomial of y, made integral over k[th] *)
    h = If[n === 1, {0}, rc[F, -#] & /@ brGRelative[L, pr[[1]]^n]];
    d = brGIntegralFactor[F, h, th];
    H = Table[kc[F, rc[F, h[[j + 1]] d^(n - j)]], {j, 0, n - 1}];
    kap = Max[0, Table[If[H[[j + 1]] === 0, 0, Ceiling[Exponent[H[[j + 1]], th]/(n - j)]], {j, 0, n - 1}]];
    g = Y^n + Sum[H[[j + 1]] Y^j, {j, 0, n - 1}];
    den = kc[F, kLCM[F, Prepend[Flatten[Table[Denominator[rc[F, #]] & /@ brGRelative[L, e], {e, els}]], 1], th] d];
    a = brGShift[F, g, Y, th, den, mono["kind"] === "Exp"];
    L = Join[L, <|"d" -> d, "H" -> H, "a" -> a, "kap" -> kap|>];
    g = kc[F, Together[z^(n kap) (g /. {th -> a + 1/z, Y -> Y/z^kap})]];
    der = Append[low["der"], z -> kc[F, If[mono["kind"] === "Exp", -eta (a z^2 + z), -eta z^2]]];
    B = Block[{tragerBaseOverride = F}, generalCurve[g, Y, z, kap, F, der]];
    L["B"] = B;
    If[B["dimL1"] === 1, Return[L, Module]];
    (* k is not algebraically closed in K: adjoin the generator of L(0) *)
    cst = brGClosureElement[L];
    With[{ad = brDFAdjoin[low, cst[[2]], cst[[3]], If[AnyTrue[Last /@ K["surf"], # === None &], None, brDFSurface[K, cst[[1]]]]]},
      With[{al = ad["K"]["F"]["t"]},
        eta = rc[ad["K"]["F"], eta /. ad["old"]];
        rule = {al -> rc[K["F"], cst[[1]] + If[fieldExtQ[F], brGGenShift[low, ad, cst[[3]]] (F["t"] /. rule), 0]]};
        low = ad["K"]]]]];

brGGenShift::usage = "brGGenShift[low, ad, s] is the integer c with generator(ad[\"K\"]) = root + c al, al the generator of low and ad the result of brDFAdjoin on it.";
brGGenShift[low_Association, ad_Association, s_Symbol] := Module[{F1 = ad["K"]["F"], g = ad["K"]["F"]["t"], a1 = low["F"]["t"] /. ad["old"], r},
  r = rc[F1, (g - ad["root"])/a1];
  If[!IntegerQ[r], throwInternal["brGGenShift"]];
  r];

brGIntegralFactor::usage = "brGIntegralFactor[F, h, th] is a monic d(th) over F with d^(n-j) h_j polynomial in th for the coefficients h = {h_0, ..., h_(n-1)} of a monic polynomial of degree n: the product of the squarefree factors p^e of their denominators to the least powers that serve.";
brGIntegralFactor[F_Association, h_List, th_Symbol] := Module[{n = Length[h], dens, D0, fl},
  dens = Table[Denominator[rc[F, h[[j]]]], {j, n}];
  D0 = kLCM[F, dens, th];
  If[kDeg[F, D0, th] <= 0, Return[1, Module]];
  fl = brFieldFactorList[fieldBase[F], D0, th];
  Collect[Times @@ Table[
    p[[1]]^Max[Table[Ceiling[paramQValuation[fieldBase[F], dens[[j]], p[[1]], th]/(n - j + 1)], {j, n}]], {p, fl}], th, Together]];

brGClosureElement::usage = "brGClosureElement[L] is {e, q, s}: e a generator over k (as an element of the flat field) of L(0), the algebraic closure of k in K, and q(s) its minimal polynomial over k.";
brGClosureElement[L_Association] := Module[{B = L["B"], F = L["F"], idx, m, s = Unique["Bronstein`Private`brs"], c, v, q, dim},
  m = B["m"]; dim = B["dimL1"];
  idx = Select[Range[m], B["delta"][[#]] <= 0 &];
  Do[
    v = Sum[If[k === 1, j, (j + k)^k] UnitVector[m, idx[[j]]], {j, dim}];
    q = brGMinPoly[F, Function[u, rc[F, #] & /@ afTimes[F, B, u, v]], brGOne[L], s];
    If[Exponent[q, s] === dim, Return[{brGOut[L, v], q, s}, Module]],
    {k, 0, 6}];
  throwInternal["brGClosureElement"]];

brGOne::usage = "brGOne[L] is the coordinate list of 1 on the basis of the level record L (w_0 when k is algebraically closed in K).";
brGOne[L_Association] := Module[{B = L["B"]}, rc[L["F"], #] & /@ afFromPowerList[L["F"], B, UnitVector[B["m"], 1]]];

brGIn::usage = "brGIn[L, e] is the element e of the flat DField as a coordinate list on the integral basis of the level record L.";
brGIn[L_Association, e_] := Module[{r = brGRelative[L, e], F = L["F"], z = L["z"], d},
  d = L["d"] /. L["th"] -> L["a"] + 1/z;
  (* y = Y/d = Yv z^(-kap)/d *)
  afFromPowerList[F, L["B"], Table[rc[F, (r[[j + 1]] /. L["th"] -> L["a"] + 1/z) (z^(-L["kap"])/d)^j], {j, 0, L["n"] - 1}]]];

brGOut::usage = "brGOut[L, v] is the coordinate list v on the integral basis of L as an element of the flat DField.";
brGOut[L_Association, v_List] := Module[{e = afToY[L["B"], v, L["Y"]], z = L["z"]},
  rc[L["K"]["F"], (e /. L["Y"] -> z^L["kap"] L["d"] L["y"] /. z -> 1/(L["th"] - L["a"])) /. L["rule"]]];

brGUp::usage = "brGUp[L, c] is the element c of k = L[\"low\"] as an element of the flat DField.";
brGUp[L_Association, c_] := rc[L["K"]["F"], c /. L["rule"]];

brGBelow::usage = "brGBelow[L, v] is the coordinate list v as an element of k when it is one, else None.";
brGBelow[L_Association, v_List] := Module[{F = L["F"], c = afCanon[L["F"], v]},
  If[AllTrue[Rest[c], # === 0 &] && FreeQ[First[c], L["z"]], First[c], None]];

brGSpecials::usage = "brGSpecials[L] is the list of the special primes of k[z] for the level record L: {z} (th = infinity) for a logarithm or x, {z, z + 1/a} (th = infinity, th = 0) for an exponential.";
brGSpecials[L_Association] := If[L["kind"] === "Exp", {L["z"], L["z"] + 1/L["a"]}, {L["z"]}];

brGD::usage = "brGD[L, v] is the derivative of the coordinate list v on the level record L.";
brGD[L_Association, v_List] := afD[L["F"], L["B"], v];

brGDenominator::usage = "brGDenominator[L, v] is {den, num}: the monic common denominator over k[z] of the coordinates of v, without common factor with them (over the algebraic extension too), and the polynomial coordinates num = den v.";
brGDenominator[L_Association, v_List] := Module[{F = L["F"], z = L["z"], den, num, g},
  den = kLCM[F, Denominator[rc[F, #]] & /@ v, z];
  den = If[kDeg[F, den, z] <= 0, 1, kMonic[F, den, z]];
  num = kc[F, rc[F, # den]] & /@ v;
  g = Fold[kGCD[F, #1, #2, z] &, den, Select[num, # =!= 0 &]];
  If[den =!= 1 && kDeg[F, g, z] > 0,
    den = kExactQuo[F, den, g, z]; num = kExactQuo[F, #, g, z] & /@ num];
  {den, num}];

brGSplitSpecial::usage = "brGSplitSpecial[L, p] is {pn, ps}: p = pn ps with ps the product of the special primes of k[z] in p (with multiplicity) and pn prime to them.";
brGSplitSpecial[L_Association, p_] := Module[{F = L["F"], z = L["z"], pn = p, ps = 1, v},
  Do[
    v = paramQValuation[F, pn, s, z];
    If[v > 0, pn = kExactQuo[F, pn, kc[F, s^v], z]; ps = kc[F, ps s^v]],
    {s, brGSpecials[L]}];
  {pn, ps}];
