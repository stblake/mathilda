(* ::Package:: *)

(* ========================================================================== *)
(* CurveGeneral.m -- the basis record of a GENERAL plane curve g(z, y) = 0,    *)
(*                   [T] Ch 2 Secs 3-4 and Ch 4 Sec 2.                        *)
(*                                                                            *)
(* The simple-radical record (Basis.m, curveBasis) is closed-form: a diagonal *)
(* derivation and a single-term multiplication table.  For an arbitrary       *)
(* irreducible g the record carries the full data instead:                    *)
(*                                                                            *)
(*   "W"      the basis on the power basis: w_i = Sum_j W[[i,j]] y^j,          *)
(*   "Winv"   the inverse:                  y^j = Sum_i Winv[[j,i]] w_i,       *)
(*   "tensor" structure constants: w_i w_j = Sum {k, c} c w_k (c in K[z],      *)
(*            since the w_i are integral), a sparse list per (i, j),          *)
(*   "E","Md" the derivation: E w_i' = Sum_j Md[[i,j]] w_j, E squarefree      *)
(*            ([T] p.45 Lemma 1, p.47),                                       *)
(*   "delta"  normality at infinity: x^(-delta_i) w_i is a local integral      *)
(*            basis at infinity ([T] Ch 2 Sec 3), the same convention as       *)
(*            Basis.m, so Normalize.m and PrincipalGen.m run unchanged,       *)
(*   "dimL1"  dim L(0) = d = [K0 : K], the number of functions with no poles *)
(*            ([T] Ch 3 p.33): 1 exactly when g is absolutely irreducible,     *)
(*   "genus"  (Sum delta_i - n)/d + 1, the genus of K(C) over its exact       *)
(*            constant field K0 (Sum delta_i - n + 1 when d = 1).              *)
(*                                                                            *)
(* The finite basis comes from the van Hoeij engine (src/alg_curves,          *)
(* c["IntegralBasisData"]).  Normality at infinity needs a local integral     *)
(* basis there; the pipeline always works on a SHIFTED curve, z = 1/(x - a)   *)
(* with x = a an ordinary point (Shift: lc_y and disc_y nonzero at a), where   *)
(* y is regular at every place over z = infinity and its power basis has a    *)
(* nonzero discriminant there -- so {y^j} IS a local integral basis at        *)
(* infinity, and [T] Ch 2 Sec 3 normalises against it with delta = 0.  The   *)
(* record checks that hypothesis (ordinaryAtInfinityQ) instead of assuming it. *)
(*                                                                            *)
(* GENUS.  With v_i = z^(-delta_i) w_i local integral at infinity,            *)
(* L(k (z)_inf) has the basis z^j w_i, 0 <= j <= k - delta_i, so for large k  *)
(* its dimension is n (k + 1) - Sum delta_i = deg + 1 - g with deg = n k:     *)
(* g = Sum delta_i - n + 1 (when the constant field is exact).  The functions *)
(* with no poles at all are z^j w_i with j <= -delta_i: dim L(0) =             *)
(* Sum_i max(0, 1 - delta_i).                                                 *)
(* ========================================================================== *)

generalCurveQ::usage = "generalCurveQ[B] is True when B is a general basis record (generalCurve), False for the simple-radical record of curveBasis.";
generalCurveQ[B_Association] := Lookup[B, "Kind", "Radical"] === "General";
generalCurveQ[_] := False;

polyReduceY::usage = "polyReduceY[F, cl, h] reduces the coefficient list cl = {c_0, c_1, ...} of a polynomial in y modulo the monic polynomial y^n + Sum_(j<n) h[[j+1]] y^j (h a list of n rational functions over F): the n coefficients of the remainder, canonical (rc).";
polyReduceY[F_Association, cl0_List, h_List] := Module[{cl = cl0, n = Length[h], top},
  Do[
    top = cl[[k + 1]];
    If[!rcZeroQ[F, top],
      Do[cl[[k - n + j + 1]] = rc[F, cl[[k - n + j + 1]] - top h[[j + 1]]], {j, 0, n - 1}]];
    cl[[k + 1]] = 0,
    {k, Length[cl] - 1, n, -1}];
  rc[F, #] & /@ PadRight[Take[cl, Min[n, Length[cl]]], n]];

polyPseudoReduceY::usage = "polyPseudoReduceY[F, cl, gl, x] is {r, e}: the pseudo-remainder of the polynomial with coefficient list cl = {c_0, c_1, ...} (polynomials over F) modulo the polynomial with coefficient list gl (degree n = Length[gl] - 1, leading coefficient lc): lc^e cl = Q g + r with r of degree < n given by its n coefficients, all polynomials in x over F (no division; e = 0 when lc is a constant of F, which is then divided out).";
polyPseudoReduceY[F_Association, cl0_List, gl_List, x_Symbol] := Module[{cl = cl0, n = Length[gl] - 1, lc = Last[gl], top, e = 0, unit},
  unit = FreeQ[lc, x];
  Do[
    top = cl[[k + 1]];
    If[top =!= 0,
      If[unit,
        (* lc a nonzero constant: divide instead of scaling *)
        With[{f = kc[F, top kInv[F, lc]]},
          Do[cl[[k - n + j + 1]] = kc[F, cl[[k - n + j + 1]] - f gl[[j + 1]]], {j, 0, n - 1}]],
        Do[cl[[a]] = kc[F, lc cl[[a]]], {a, k}];
        Do[cl[[k - n + j + 1]] = kc[F, cl[[k - n + j + 1]] - top gl[[j + 1]]], {j, 0, n - 1}];
        e++]];
    cl[[k + 1]] = 0,
    {k, Length[cl] - 1, n, -1}];
  {PadRight[Take[cl, Min[n, Length[cl]]], n], e}];

rowLeadAtInfinity::usage = "rowLeadAtInfinity[F, row, delta, x] is {key, N} for the polynomial row vector row with column shifts delta: key = max_j (deg row_j + delta_j) (-Infinity for the zero row), N the leading coefficients of the entries attaining it (0 elsewhere).";
rowLeadAtInfinity[F_Association, row_List, delta_List, x_Symbol] := Module[{keys, k},
  keys = Table[If[row[[j]] === 0, -Infinity, Exponent[row[[j]], x] + delta[[j]]], {j, Length[row]}];
  k = Max[keys];
  {k, Table[If[k =!= -Infinity && keys[[j]] === k, kLC[F, row[[j]], x], 0], {j, Length[row]}]}];

reducedCoordinates::usage = "reducedCoordinates[F, R, delta, x, vs] are the coordinates over F[x] of the polynomial row vectors vs on the rows of the square matrix R, when R is reduced at infinity for the column shifts delta (its leading vectors, rowLeadAtInfinity, are independent over F: the normal form of normalizeAtInfinity). By the predictable-degree property v = Sum p_i R_i has key max(deg p_i + key_i) and leading vector Sum lc(p_i) N_i over the rows attaining it, so the coordinates come from repeated division at infinity: c = N(v) N^(-1), v -= Sum c_i x^(key(v) - key_i) R_i, each step lowering key(v). None when R is not reduced or some v is not in the row module (a negative shift).";
reducedCoordinates[F_Association, R_List, delta_List, x_Symbol, vs_List] := Module[
  {n = Length[R], kl, keys, Nm, ech, Ninv, out, nat},
  (* the native kernel (flint_polymat.c), the same division at infinity *)
  If[nativeQ[F],
    nat = FLINT`PolynomialReducedCoordinates[R, delta, vs, x, Sequence @@ nativeOpts[F]];
    If[ListQ[nat], Return[nat, Module]]];
  kl = rowLeadAtInfinity[F, #, delta, x] & /@ R;
  keys = First /@ kl; Nm = Last /@ kl;
  If[MemberQ[keys, -Infinity], Return[None, Module]];
  ech = kRowEchelon[F, Nm];
  If[Length[ech[[2]]] =!= n, Return[None, Module]];
  Ninv = ech[[3]];                         (* T . Nm = I *)
  out = Table[
    Module[{v = kc[F, #] & /@ v0, p = Table[0, {n}], kv, Nv, c, s, prev = Infinity},
      While[!AllTrue[v, # === 0 &],
        {kv, Nv} = rowLeadAtInfinity[F, v, delta, x];
        If[!(kv < prev), Return[None, Module]];
        prev = kv;
        c = Table[kc[F, Sum[If[Nv[[a]] === 0, 0, Nv[[a]] Ninv[[a, i]]], {a, n}]], {i, n}];
        s = kv - keys;
        If[AnyTrue[Range[n], c[[#]] =!= 0 && s[[#]] < 0 &], Return[None, Module]];
        v = Table[kc[F, v[[j]] - Sum[If[c[[i]] === 0, 0, c[[i]] x^s[[i]] R[[i, j]]], {i, n}]], {j, n}];
        p = Table[If[c[[i]] === 0, p[[i]], kc[F, p[[i]] + c[[i]] x^s[[i]]]], {i, n}]];
      p],
    {v0, vs}];
  If[MemberQ[out, None], None, out]];

monicYCoefficients::usage = "monicYCoefficients[F, g, y] is {n, h}: the y-degree n of g and the coefficients h_j (j < n) of g / lc_y(g), so that y^n = -Sum h_j y^j in the function field.";
monicYCoefficients[F_Association, g_, y_Symbol] := Module[{cl = CoefficientList[Expand[g], y], n, lc},
  n = Length[cl] - 1;
  lc = cl[[-1]];
  {n, Table[rc[F, cl[[j + 1]]/lc], {j, 0, n - 1}]}];

ordinaryAtInfinityQ::usage = "ordinaryAtInfinityQ[F, g, y, z] is True when z = infinity is an ordinary point of the curve g(z, y) = 0 in the sense the record needs: y is regular at every place over z = infinity (each coefficient of g / lc_y(g) is bounded there) and the power basis {y^j} is a local integral basis there (disc_y has order 0 at infinity).";
ordinaryAtInfinityQ[F_Association, g0_, y_Symbol, z_Symbol] := Module[{g = Expand[Numerator[Together[g0]]], n, h, disc},
  {n, h} = monicYCoefficients[F, g, y];
  If[!AllTrue[h, rcDeg[F, #, z] <= 0 &], Return[False, Module]];
  disc = rc[F, Discriminant[Expand[g], y]/Coefficient[Expand[g], y, n]^(2 n - 2)];
  rcDeg[F, disc, z] === 0];

generalCurveData::usage = "generalCurveData[g, y, z, F] is the van Hoeij integral basis of the curve g(z, y) = 0 over the field F (Q when omitted; GF(p): the curve reduced mod p; a number field fieldNF[t, mu, ...]: g with coefficients polynomials in t) as {N, D}: N an n x n matrix of polynomials in z with N[[i, j]] the coefficient of y^(j-1) in the numerator of w_(i-1), D the list of denominators (c[\"IntegralBasisData\"] of src/alg_curves). Throws a decline when the engine leaves the call unevaluated.";
generalCurveData[g_, y_Symbol, z_Symbol] := generalCurveData[g, y, z, fieldQ[]];
generalCurveData[g_, y_Symbol, z_Symbol, F_Association] := Module[{data, n},
  (* the base field Q(constants) of the radical engine's convention (radical
     constants written as such, tragerAlgConstants): the curve in the
     primitive element of constNF[], the basis over that number field, and
     the entries read back to explicit constants *)
  If[F["Type"] === "Q" && tragerAlgConstants =!= {} && !FreeQ[g, (_Power | _Root)?tragerConstAtomQ],
    Return[With[{K0 = constNF[]},
      With[{nd = generalCurveData[kc[K0, g], y, z, K0]},
        {Map[Expand[constFieldReadback[K0, #]] &, nd[[1]], {2}],
         Expand[constFieldReadback[K0, #]] & /@ nd[[2]]}]], Module]];
  (* over GF(p) the basis of the curve reduced mod p (IntegralBasis Modulus -> p);
     over a number field Q(t)/(mu) the van Hoeij basis over it (P2b), the
     curve's coefficients being polynomials in F["t"] as everywhere here *)
  (* over Q(params) the integral closure by Round 2 (ParamBasis.m): exact,
     certified by construction, no specialisation *)
  If[F["Type"] === "Fn", Return[paramIntegralBasisData[g, y, z, F], Module]];
  data = Quiet[Switch[F["Type"],
    "GF", AlgebraicCurve[g, {z, y}]["IntegralBasisData", Modulus -> F["p"]],
    "NF", AlgebraicCurves`IntegralBasisData[g, {z, y}, {F["t"], F["mu"]}],
    _, AlgebraicCurve[g, {z, y}]["IntegralBasisData"]]];
  If[!MatchQ[data, {{_, _} ..}], throwDecline["integralBasis", <|"curve" -> g|>]];
  n = Length[data];
  {Table[Expand[Coefficient[Expand[data[[i, 1]]], y, j]], {i, n}, {j, 0, n - 1}],
   Expand /@ data[[All, 2]]}];

generalCurve::usage = "generalCurve[g, y, z, kinf, F] (F the base field, baseField[] when omitted; fieldGF[p] for the curve reduced mod p, P7b) is the general basis record of the curve g(z, y) = 0 (g a polynomial over Q, irreducible), where y z^(-kinf) is regular at every place over z = infinity and z = infinity is ordinary for it (ordinaryAtInfinityQ), so that z^(-kinf j) y^j is a local integral basis there (kinf = 0 when omitted): an Association with \"Kind\" -> \"General\", \"g\", \"y\", \"x\" (= z), \"m\" (= deg_y g), \"h\" (the monic coefficients), \"W\", \"Winv\", \"tensor\", \"E\", \"Md\", \"delta\", \"genus\" and \"dimL1\". The basis is integral, normal at infinity, and w_0 = 1 when g is absolutely irreducible (dimL1 = 1).";
generalCurve[g0_, y_Symbol, z_Symbol] := generalCurve[g0, y, z, 0];
generalCurve[g0_, y_Symbol, z_Symbol, kinf_Integer] := generalCurve[g0, y, z, kinf, baseField[]];
generalCurve[g0_, y_Symbol, z_Symbol, kinf_Integer, F_Association] := generalCurve[g0, y, z, kinf, F, None];
(* der: None for d/dz, or the rules {z -> Dz, v -> Dv, ...} of a derivation of
   F(z) (recordD): the curve over a differential field, Bronstein's towers *)
generalCurve[g0_, y_Symbol, z_Symbol, kinf_Integer, F_Association, der_] := Module[
  {g = If[F["Type"] === "GF", gfMod[Expand[g0], F["p"]], Expand[g0]], n, h, N0, D0, L, rows, binf, norm, ks, ord, R, W, Winv,
   tensor, B, E, Md, delta, w0},
  (* the hypothesis at infinity, on the curve of y = Y z^(-kinf) *)
  If[!ordinaryAtInfinityQ[F, Together[g /. y -> y z^kinf], y, z],
    throwInternal["generalCurveInfinityNotOrdinary", <|"g" -> g, "kinf" -> kinf|>]];
  {n, h} = monicYCoefficients[F, g, y];
  {N0, D0} = generalCurveData[g, y, z, F];
  (* one common denominator: D_0 | D_1 | ... | D_(n-1) *)
  L = D0[[-1]];
  rows = Table[kc[F, N0[[i, j]] kExactQuo[F, L, D0[[i]], z]], {i, n}, {j, n}];
  (* normalise at infinity against the local integral basis {y^j} (delta 0) *)
  (* local integral basis at infinity z^(-kinf j) y^j: delta_j = kinf j *)
  binf = <|"x" -> z, "m" -> n, "delta" -> Table[kinf j, {j, 0, n - 1}]|>;
  norm = normalizeAtInfinity[F, binf, rows, L, z];
  ks = norm["k"];
  ord = Ordering[-ks];                       (* delta = -k ascending *)
  R = norm["rows"][[ord]];
  delta = -ks[[ord]];
  W = Map[rc[F, #/L] &, R, {2}];
  (* w_0 is a constant when the constant field is exact: make it 1 *)
  w0 = First[W];
  If[delta[[1]] === 0 && AllTrue[Rest[w0], rcZeroQ[F, #] &] && FreeQ[First[w0], z] && First[w0] =!= 0,
    W[[1]] = rc[F, #/First[w0]] & /@ w0;
    (* rc, not a bare product: over GF(p) the denominator of W[[1]] divides L
       only mod p, and the rows must be polynomials *)
    R[[1]] = rc[F, # L] & /@ W[[1]]];
  (* W^(-1): row j holds the coordinates of y^(j-1) on the basis, i.e. of the
     vector L e_j on the rows R.  When y is integral (g monic in y, as on every
     curve the pipeline builds) they are polynomials of small degree, and since
     R is reduced at infinity (its leading vectors are independent) they come
     from division at infinity (reducedCoordinates), without the adjugate of R:
     on a 6 x 6 basis of degree 46 over Q(Sqrt[3]) det R has degree 246 and
     adj(R) cost 14 s, for a W^(-1) of degree 9.  Otherwise (y not integral:
     W^(-1) is not polynomial) the adjugate route below. *)
  Winv = reducedCoordinates[F, R, binf["delta"], z, Table[L UnitVector[n, j], {j, n}]];
  If[Winv =!= None,
    {Winv, tensor, E, Md} = generalCurveIntegralY[F, g, y, z, n, h, L, R, W, Map[rc[F, #] &, Winv, {2}], delta, der],
    {Winv, tensor, E, Md} = generalCurveAdjugate[F, g, y, z, n, h, L, R, W, delta, der]];
  B = <|"Kind" -> "General", "g" -> g, "y" -> y, "x" -> z, "m" -> n, "h" -> h,
        "W" -> W, "Winv" -> Winv, "delta" -> delta, "tensor" -> tensor|>;
  If[der =!= None, B["Der"] = der];
  If[kDeg[F, kGCD[F, E, D[E, z], z], z] > 0, throwInternal["generalCurveDerivationDenominatorNotSquarefree", <|"E" -> E|>]];
  (* l(0) = d = [K0 : K]; with K0 the exact constant field, Riemann-Roch over K0
     gives l_K(k Z) = n k + d (1 - g) for large k, against n (k + 1) - Sum delta from
     the shifts, so g = (Sum delta - n)/d + 1 (= Sum delta - n + 1 when d = 1). *)
  With[{d = Total[Max[0, 1 - #] & /@ delta]},
    Join[B, <|"E" -> E, "Md" -> Md,
      "genus" -> (Total[delta] - n)/d + 1, "kinf" -> kinf, "dimL1" -> d|>]]];

recordD::usage = "recordD[F, B, e] is the derivative of e, a rational function over F in B[\"x\"] (and possibly B[\"y\"], held constant), for the derivation of the record B: d/dx when B has no key \"Der\", else Sum_v (de/dv) Dv over the rules v -> Dv of B[\"Der\"] (the curve variable, the transcendental symbols of F and its algebraic generator).";
recordD[F_Association, B_Association, e_] := If[!KeyExistsQ[B, "Der"], D[e, B["x"]],
  With[{s = Sum[If[FreeQ[e, r[[1]]], 0, D[e, r[[1]]] r[[2]]], {r, B["Der"]}]},
    If[PolynomialQ[e, B["x"]] && FreeQ[Last /@ B["Der"], Power[b_, _?Negative] /; !FreeQ[b, B["x"]]], kc[F, s], rc[F, s]]]];

generalCurveDerivation::usage = "generalCurveDerivation[F, B, z, n, L, R, Ycoord, dmul] is {E, Md} for the record B (\"W\" = R/L, \"Winv\", \"tensor\" set): E w_i' = Sum_j Md[[i, j]] w_j with E squarefree. Ycoord[[a]] = (dmul/L) y^(a-1) on the basis, polynomial: Winv with dmul = L when y is integral, adj(R) with dmul = det R on the adjugate route.";
generalCurveDerivation[F_Association, B_Association, z_Symbol, n_Integer, L_, R_List, Ycoord_List, dmul_] := Module[
  {g = B["g"], y = B["y"], h = B["h"], gy, gz, yp, dy, Py, Lp = recordD[F, B, L], Tb, num, den, dens, E, Md},
  (* y' = -g_z(y) / g_y(y), in the w-coordinates *)
  yp = powerBasisYPrime[F, B, g, y, z, h];
  If[yp === None,
    gy = afFromPowerList[F, B, polyReduceY[F, CoefficientList[D[g, y], y], h]];
    gz = afFromPowerList[F, B, polyReduceY[F, CoefficientList[recordD[F, B, g], y], h]];
    yp = afScale[F, -1, afDivide[F, B, gz, gy]]];
  (* w_i' = Sum_a (W_ia' y^(a-1) + W_ia (a-1) y^(a-2) y'), formed with explicit
     denominators so that only POLYNOMIAL vectors are multiplied: W = R/L,
     y^(a-1) = Ycoord_a L / dmul, y' = Py/dy.  Then
       w_i' = (dy Sum_a (R_ia' L - R_ia L') Ycoord_a + L Sum_a (a-1) R_ia (Ycoord_(a-1) Py))
              / (L dmul dy).
     The rational-function products of the plain formula cost 35 s per frame
     over GF(31) on a degree-6 curve (every coordinate a large Together mod p)
     against 0.15 s over Q *)
  dy = kMonic[F, kLCM[F, Denominator[rc[F, #]] & /@ yp, z], z];
  Py = rc[F, # dy] & /@ yp;          (* rc: dy cancels only mod p over GF(p) *)
  Tb = Table[afTimesPoly[F, B, Ycoord[[b]], Py], {b, n - 1}];
  num = Table[
    kc[F, #] & /@ (dy Sum[kc[F, recordD[F, B, R[[i, a]]] L - R[[i, a]] Lp] Ycoord[[a]], {a, n}] +
                   L Sum[(a - 1) R[[i, a]] Tb[[a - 1]], {a, 2, n}]),
    {i, n}];
  den = kc[F, L dmul dy];
  (* reduced denominators den/gcd, E their lcm, Md = num E / den exactly *)
  dens = Map[If[# === 0, 1, kExactQuo[F, den, kGCD[F, #, den, z], z]] &, num, {2}];
  E = kMonic[F, kLCM[F, Flatten[dens], z], z];
  Md = Map[kc[F, kExactQuo[F, kc[F, # E], den, z]] &, num, {2}];
  {E, Md}];

powerQuotient::usage = "powerQuotient[F, B, nl, dl] is the quotient (Sum nl_k y^k)/(Sum dl_k y^k) on the basis of the general record B (\"Winv\" set, B[\"h\"] the monic coefficients of g), nl and dl coefficient lists in y of polynomials in z = B[\"x\"]: taken in the power basis 1, y, ..., y^(n-1) modulo g -- the matrix of multiplication by the denominator there, its adjugate and determinant (polyDetAdjugate) -- and carried to B by afFromPowerList. None when that matrix is not polynomial in z (g not monic up to a constant) or singular; the caller then divides on the basis (afDivide).";
(* The same element as afDivide on the basis, at a fraction of the cost: the
   multiplication matrix on the integral basis carries the basis
   denominators and its entries are large -- over Q(a), on the degree-6
   compositum of Sqrt[1 + x] and (a + x^3)^(1/3) (R6-D04a), 30924 leaves, its
   determinant and adjugate 50 s (two such quotients, y' in the record and
   the integrand in generalBaseStage, were 230 s of the 265 s), while on the
   power basis the entries are the coefficients of y^k g_y mod g: 1490
   leaves, 0.15 s *)
powerQuotient[F_Association, B_Association, nl_List, dl_List] := Module[
  {n = B["m"], z = B["x"], h = B["h"], np, Pw, det, adj},
  If[!ListQ[h] || !AllTrue[Flatten[{h, nl, dl}], PolynomialQ[Together[#], z] &], Return[None, Module]];
  np = polyReduceY[F, nl, h];
  Pw = Table[polyReduceY[F, Join[ConstantArray[0, k], dl], h], {k, 0, n - 1}];
  Pw = Map[kc[F, Together[#]] &, Pw, {2}];
  {det, adj} = polyDetAdjugate[F, Pw, z];
  If[det === 0, Return[None, Module]];
  (* c . Pw = np: c = np . adj / det, the power coordinates of the quotient *)
  afFromPowerList[F, B, Table[rc[F, Sum[np[[i]] adj[[i, k]], {i, n}]/det], {k, n}]]];

powerBasisYPrime::usage = "powerBasisYPrime[F, B, g, y, z, h] is y' = -g_z(y)/g_y(y) on the basis of the general record B (powerQuotient), or None.";
powerBasisYPrime[F_Association, B_Association, g_, y_Symbol, z_Symbol, h_List] :=
  powerQuotient[F, B, -CoefficientList[recordD[F, B, g], y], CoefficientList[D[g, y], y]];

generalCurveIntegralY::usage = "generalCurveIntegralY[F, g, y, z, n, h, L, R, W, Winv, delta] is {Winv, tensor, E, Md} of generalCurve when y is integral, so that Winv (the coordinates of the y^j) is polynomial: the structure constants and the derivation from polynomial vectors only (no adjugate, no rational-function normal forms).";
generalCurveIntegralY[F_Association, g_, y_Symbol, z_Symbol, n_Integer, h_List, L_, R_List, W_List, Winv_List, delta_List, der_ : None] := Module[
  {tensor = Table[Null, {n}, {n}], gl = kc[F, #] & /@ CoefficientList[g, y], lcg, pc, e, den2, c, qr, B, E, Md},
  (* structure constants: w_i w_j = R_i R_j / L^2, the power-basis product of
     two POLYNOMIAL rows, pseudo-reduced mod g (lc_y(g)^e R_i R_j = Q g + rem),
     then rem . Winv / (L^2 lc^e) -- an exact polynomial division, since the
     w_i are integral.  No rational-function normal form is taken (over
     Q(theta) each was a Together and a norm: 4 s of 25 s on the 6 x 6 basis
     of degree 46 over Q(Sqrt[3])). *)
  lcg = Last[gl];
  (* the native kernel (flint_polymat.c) for g monic up to a constant: the
     same products, reduction and exact division over K[z] in C *)
  If[nativeQ[F] && FreeQ[lcg, z] && lcg =!= 0,
    With[{nat = FLINT`PolynomialStructureConstants[R, Winv, gl, L, z, Sequence @@ nativeOpts[F]]},
      If[ListQ[nat],
        tensor = Table[Select[Table[{k - 1, rc[F, nat[[i, j, k]]]}, {k, n}], #[[2]] =!= 0 &], {i, n}, {j, n}]]]];
  If[!FreeQ[tensor, Null], Do[
    {pc, e} = polyPseudoReduceY[F, Table[kc[F, Sum[R[[i, a + 1]] R[[j, k - a + 1]], {a, Max[0, k - n + 1], Min[k, n - 1]}]], {k, 0, 2 n - 2}], gl, z];
    den2 = kc[F, L^2 lcg^e];
    c = Table[
      qr = kDivRem[F, kc[F, Sum[pc[[a]] Winv[[a, k]], {a, n}]], den2, z];
      If[qr[[2]] =!= 0, throwInternal["generalCurveTensorNotIntegral", <|"i" -> i, "j" -> j, "k" -> k|>]];
      rc[F, qr[[1]]], {k, n}];
    tensor[[i, j]] = Select[Table[{k - 1, c[[k]]}, {k, n}], #[[2]] =!= 0 &];
    tensor[[j, i]] = tensor[[i, j]],
    {i, n}, {j, i, n}]];
  B = <|"Kind" -> "General", "g" -> g, "y" -> y, "x" -> z, "m" -> n, "h" -> h,
        "W" -> W, "Winv" -> Winv, "delta" -> delta, "tensor" -> tensor|>;
  If[der =!= None, B["Der"] = der];
  {E, Md} = generalCurveDerivation[F, B, z, n, L, R, Winv, L];
  {Winv, tensor, E, Md}];

generalCurveAdjugate::usage = "generalCurveAdjugate[F, g, y, z, n, h, L, R, W, delta] is {Winv, tensor, E, Md} of generalCurve by the adjugate of R (W^(-1) = L adj(R)/det R): the route for a curve on which y is not integral (g not monic in y), where W^(-1) has denominators.";
generalCurveAdjugate[F_Association, g_, y_Symbol, z_Symbol, n_Integer, h_List, L_, R_List, W_List, delta_List, der_ : None] := Module[
  {det, adj, Winv, tensor = Table[Null, {n}, {n}], B, E, Md},
  {det, adj} = polyDetAdjugate[F, R, z];
  If[det === 0, throwInternal["generalCurveSingularBasis"]];
  Winv = Map[rc[F, # L/det] &, adj, {2}];
  B = <|"Kind" -> "General", "g" -> g, "y" -> y, "x" -> z, "m" -> n, "h" -> h,
        "W" -> W, "Winv" -> Winv, "delta" -> delta|>;
  If[der =!= None, B["Der"] = der];
  (* structure constants: power-basis product, reduced mod g, back to w *)
  Do[
    With[{pc = polyReduceY[F, Table[Sum[W[[i, a + 1]] W[[j, k - a + 1]], {a, Max[0, k - n + 1], Min[k, n - 1]}], {k, 0, 2 n - 2}], h]},
      With[{c = Table[rc[F, Sum[pc[[a]] Winv[[a, k]], {a, n}]], {k, n}]},
        If[!AllTrue[c, fieldScalarQ[F, Denominator[#]] &],
          throwInternal["generalCurveTensorNotIntegral", <|"i" -> i, "j" -> j, "c" -> c|>]];
        tensor[[i, j]] = Select[Table[{k - 1, c[[k]]}, {k, n}], #[[2]] =!= 0 &];
        tensor[[j, i]] = tensor[[i, j]]]],
    {i, n}, {j, i, n}];
  B["tensor"] = tensor;
  (* y^(a-1) = adj_a L/det *)
  {E, Md} = generalCurveDerivation[F, B, z, n, L, R, adj, det];
  {Winv, tensor, E, Md}];

afFromPowerList::usage = "afFromPowerList[F, B, p] is the element Sum_j p[[j+1]] y^j (p a list of n rational functions) on the basis of the general record B.";
afFromPowerList[F_Association, B_Association, p_List] :=
  Table[rc[F, Sum[p[[a]] B["Winv"][[a, k]], {a, B["m"]}]], {k, B["m"]}];

afDivide::usage = "afDivide[F, B, b, a] is b / a in the function field (a nonzero): the solution c of c . Mult(a) = b, with Mult(a) = P/L cleared of denominators and inverted by the adjugate of P over F[x] (polyDetAdjugate: one native call for both).";
afDivide[F_Association, B_Association, b_List, a_List] := Module[{x = B["x"], M, L, P, det, adj, bd, sol},
  M = afMultMatrix[F, B, a];
  L = kLCM[F, Denominator[rc[F, #]] & /@ Flatten[M], x];
  P = Map[kc[F, Together[# L]] &, M, {2}];
  (* c . P = L b, i.e. P^T c = (L / bd) bn with bn = bd b polynomial: one
     fraction-free solve (native, over Q and GF(p)) instead of the adjugate
     and the determinant of P -- 2 s for an 8 x 8 P whose determinant has
     degree 216, against a quotient of small degree *)
  If[nativeQ[F] && MemberQ[{"Q", "GF"}, F["Type"]] && AllTrue[Flatten[P], kRationalPolyQ[#, x] &],
    bd = kMonic[F, kLCM[F, Denominator[rc[F, #]] & /@ b, x], x];
    With[{bn = kc[F, rc[F, # bd]] & /@ b},
      If[AllTrue[bn, kRationalPolyQ[#, x] &],
        sol = FLINT`PolynomialLinearSolve[Transpose[P], List /@ bn, x, Sequence @@ nativeOpts[F]];
        If[ListQ[sol],
          Return[Table[rc[F, L sol[[1, k, 1]]/(bd sol[[2]])], {k, B["m"]}], Module]]]]];
  {det, adj} = polyDetAdjugate[F, P, x];
  If[det === 0, throwInternal["afDivideZeroDivisor"]];
  Table[rc[F, L Sum[b[[i]] adj[[i, k]], {i, B["m"]}]/det], {k, B["m"]}]];
