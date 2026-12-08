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
(*   "genus"  Sum delta_i - n + 1, and "dimL1" = dim L(0) (the number of     *)
(*            functions with no poles, [T] Ch 3 p.33): 1 exactly when g is     *)
(*            absolutely irreducible.                                         *)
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
generalCurve[g0_, y_Symbol, z_Symbol, kinf_Integer, F_Association] := Module[
  {g = If[F["Type"] === "GF", gfMod[Expand[g0], F["p"]], Expand[g0]], n, h, N0, D0, L, rows, binf, norm, ks, ord, R, W, adj, det, Winv,
   tensor, B, yp, gy, gz, Ycoord, E, Md, delta, w0},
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
  (* W^(-1) = L adj(R) / det R *)
  det = kc[F, Det[R]];
  If[det === 0, throwInternal["generalCurveSingularBasis"]];
  adj = polyAdjugate[F, R, z];
  Winv = Map[rc[F, # L/det] &, adj, {2}];
  B = <|"Kind" -> "General", "g" -> g, "y" -> y, "x" -> z, "m" -> n, "h" -> h,
        "W" -> W, "Winv" -> Winv, "delta" -> delta|>;
  (* structure constants: power-basis product, reduced mod g, back to w *)
  tensor = Table[Null, {n}, {n}];
  Do[
    With[{pc = polyReduceY[F, Table[Sum[W[[i, a + 1]] W[[j, k - a + 1]], {a, Max[0, k - n + 1], Min[k, n - 1]}], {k, 0, 2 n - 2}], h]},
      With[{c = Table[rc[F, Sum[pc[[a]] Winv[[a, k]], {a, n}]], {k, n}]},
        If[!AllTrue[c, fieldScalarQ[F, Denominator[#]] &],
          throwInternal["generalCurveTensorNotIntegral", <|"i" -> i, "j" -> j, "c" -> c|>]];
        tensor[[i, j]] = Select[Table[{k - 1, c[[k]]}, {k, n}], #[[2]] =!= 0 &];
        tensor[[j, i]] = tensor[[i, j]]]],
    {i, n}, {j, i, n}];
  B["tensor"] = tensor;
  (* y' = -g_z(y) / g_y(y), in the w-coordinates *)
  Ycoord = Table[Winv[[a]], {a, n}];             (* y^(a-1) on the basis *)
  gy = afFromPowerList[F, B, polyReduceY[F, CoefficientList[D[g, y], y], h]];
  gz = afFromPowerList[F, B, polyReduceY[F, CoefficientList[D[g, z], y], h]];
  yp = afScale[F, -1, afDivide[F, B, gz, gy]];
  (* w_i' = Sum_a (W_ia' y^(a-1) + W_ia (a-1) y^(a-2) y'), formed with explicit
     denominators so that only POLYNOMIAL vectors are multiplied: W = R/L,
     y^(a-1) = adj_a L/det (Winv), y' = Py/dy.  Then
       w_i' = (dy Sum_a (R_ia' L - R_ia L') adj_a + L Sum_a (a-1) R_ia (adj_(a-1) Py))
              / (L det dy).
     The rational-function products of the plain formula cost 35 s per frame
     over GF(31) on a degree-6 curve (every coordinate a large Together mod p)
     against 0.15 s over Q *)
  Module[{dy, Py, Lp = D[L, z], Tb, num, den, g0, dens},
    dy = kMonic[F, kLCM[F, Denominator[rc[F, #]] & /@ yp, z], z];
    Py = rc[F, # dy] & /@ yp;          (* rc: dy cancels only mod p over GF(p) *)
    Tb = Table[afTimesPoly[F, B, adj[[b]], Py], {b, n - 1}];
    num = Table[
      kc[F, #] & /@ (dy Sum[kc[F, D[R[[i, a]], z] L - R[[i, a]] Lp] adj[[a]], {a, n}] +
                     L Sum[(a - 1) R[[i, a]] Tb[[a - 1]], {a, 2, n}]),
      {i, n}];
    den = kc[F, L det dy];
    (* reduced denominators den/gcd, E their lcm, Md = num E / den exactly *)
    dens = Map[If[# === 0, 1, kExactQuo[F, den, kGCD[F, #, den, z], z]] &, num, {2}];
    E = kMonic[F, kLCM[F, Flatten[dens], z], z];
    Md = Map[kc[F, kExactQuo[F, kc[F, # E], den, z]] &, num, {2}]];
  If[kDeg[F, kGCD[F, E, D[E, z], z], z] > 0, throwInternal["generalCurveDerivationDenominatorNotSquarefree", <|"E" -> E|>]];
  Join[B, <|"E" -> E, "Md" -> Md,
    "genus" -> Total[delta] - n + 1,
    "dimL1" -> Total[Max[0, 1 - #] & /@ delta]|>]];

afFromPowerList::usage = "afFromPowerList[F, B, p] is the element Sum_j p[[j+1]] y^j (p a list of n rational functions) on the basis of the general record B.";
afFromPowerList[F_Association, B_Association, p_List] :=
  Table[rc[F, Sum[p[[a]] B["Winv"][[a, k]], {a, B["m"]}]], {k, B["m"]}];

afDivide::usage = "afDivide[F, B, b, a] is b / a in the function field (a nonzero): the solution c of c . Mult(a) = b, with Mult(a) = P/L cleared of denominators and inverted by the adjugate of P over F[x].";
afDivide[F_Association, B_Association, b_List, a_List] := Module[{x = B["x"], M, L, P, det, adj},
  M = afMultMatrix[F, B, a];
  L = kLCM[F, Denominator[rc[F, #]] & /@ Flatten[M], x];
  P = Map[kc[F, Together[# L]] &, M, {2}];
  det = kc[F, Det[P]];
  If[det === 0, throwInternal["afDivideZeroDivisor"]];
  adj = polyAdjugate[F, P, x];
  Table[rc[F, L Sum[b[[i]] adj[[i, k]], {i, B["m"]}]/det], {k, B["m"]}]];
