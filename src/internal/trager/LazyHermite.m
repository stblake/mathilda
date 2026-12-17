(* ::Package:: *)

(* ========================================================================== *)
(* LazyHermite.m -- Bronstein's lazy Hermite reduction (INRIA RR-3562, 1998):  *)
(*                  Hermite reduction on a SUITABLE basis instead of an        *)
(*                  integral basis, extending the module only where the       *)
(*                  reduction needs it.                                       *)
(*                                                                            *)
(* A basis (w_1, ..., w_n) of the function field over K(z) is SUITABLE         *)
(* ([RR] Sec 3) when every w_i is integral and the common denominator E of     *)
(* the derivation  E w_i' = Sum_j Md[[i, j]] w_j  is NORMAL.  Here the         *)
(* derivation is d/dz over the constants K, so every polynomial is normal or  *)
(* a constant and "normal" is "squarefree": a suitable basis is a basis of    *)
(* integral elements with E squarefree -- exactly the test generalCurve makes *)
(* (CurveGeneral.m) on an integral basis, which is always suitable.           *)
(*                                                                            *)
(* The construction (the "I-basis", [RR] Sec 3).  Start from the power basis *)
(* 1, Y, ..., Y^(n-1) of the monic curve (integral).  While E is not          *)
(* squarefree, take a row i whose own denominator F_i = E / gcd(E, Md[[i]])   *)
(* is not squarefree and its squarefree kernel F_i* = F_i / gcd(F_i, F_i');   *)
(* by [RR] Lemma 2 the element F_i* w_i' is integral, and it is not in the    *)
(* module (its coordinates keep the denominator F_i / F_i* != 1).  Adjoin it  *)
(* ([RR] Sec 2: Hermite row reduction of the (n+1) x n matrix) and repeat.    *)
(* Each step strictly enlarges a submodule of the integral closure, so the    *)
(* loop terminates; it works over K[z] only, never in a residue field.        *)
(*                                                                            *)
(* Representation.  W = R / L with R an upper-triangular polynomial matrix   *)
(* (the Hermite form) and L a polynomial; Winv[[a]] the coordinates of        *)
(* Y^(a-1) on W (polynomial, since the module contains the power basis).      *)
(* The derivatives of the power basis are computed ONCE (the initial record,  *)
(* generalCurveIntegralY with R = I); after that a basis change costs a      *)
(* Hermite form, a triangular inverse and the products below -- no function   *)
(* field division and no structure constants:                                 *)
(*     w_i' = Sum_a (R_ia / L)' Y^(a-1) + (R_ia / L) (Y^(a-1))'                *)
(* with (Y^(a-1))' = Md0[[a]] / E0 on the power basis, then times Winv.       *)
(* ========================================================================== *)

tragerOption["LazyDerivation"] = "Rebuild";   (* measured faster on X10-X12 (v0.7308): the update multiplies by E-degree matrices twice *)

lazyPowerRecord::usage = "lazyPowerRecord[F, g, Y, z] is the lazy record of the power basis 1, Y, ..., Y^(n-1) of the curve g(z, Y) = 0 (g monic in Y up to a constant of F): an Association with \"g\", \"y\", \"x\" (= z), \"m\", \"h\", \"R\" (= identity), \"L\" (= 1), \"Winv\", \"E0\", \"Md0\" (the derivation of the power basis, kept for every later basis), \"tensor0\" (its structure constants, for converting integrands), \"E\", \"Md\" and \"Steps\" -> 0.";
lazyPowerRecord[F_Association, g0_, Y_Symbol, z_Symbol] := Module[
  {g = kc[F, Expand[g0]], n, h, I0, res},
  (* the power basis is integral only when g is monic in Y: the pipeline's
     model (generalShiftedModel) always is *)
  If[!fieldScalarQ[F, Coefficient[g, Y, Exponent[g, Y]]] || !FreeQ[Coefficient[g, Y, Exponent[g, Y]], z],
    throwInternal["lazyPowerRecordNotMonic", <|"g" -> g|>]];
  {n, h} = monicYCoefficients[F, g, Y];
  I0 = IdentityMatrix[n];
  res = generalCurveIntegralY[F, g, Y, z, n, h, 1, I0, I0, I0, ConstantArray[0, n]];
  <|"Kind" -> "Lazy", "g" -> g, "y" -> Y, "x" -> z, "m" -> n, "h" -> h,
    "R" -> I0, "L" -> 1, "Winv" -> I0, "E0" -> res[[3]], "Md0" -> res[[4]], "tensor0" -> res[[2]],
    "E" -> res[[3]], "Md" -> res[[4]], "Steps" -> 0|>];

lazyTriangularInverse::usage = "lazyTriangularInverse[F, R, L, z] is the matrix whose row a is the coordinate vector p with p . R = L e_a, for R upper triangular over F[z] with nonzero diagonal: the coordinates of Y^(a-1) on the basis R/L. The divisions are exact when the module of R/L contains the power basis; a nonzero remainder is an internal error.";
lazyTriangularInverse[F_Association, R_List, L_, z_Symbol] := Module[{n = Length[R]},
  Table[
    Module[{p = ConstantArray[0, n], b},
      Do[
        b = kc[F, If[j === a, L, 0] - Sum[If[p[[i]] === 0 || R[[i, j]] === 0, 0, p[[i]] R[[i, j]]], {i, 1, j - 1}]];
        p[[j]] = If[b === 0, 0, kExactQuo[F, b, R[[j, j]], z]],
        {j, n}];
      p],
    {a, n}]];

lazyDerivation::usage = "lazyDerivation[F, B, R, L, Winv] is {E, Md} for the basis W = R/L of the lazy record B: E w_i' = Sum_j Md[[i, j]] w_j, from the power-basis derivation B[\"E0\"], B[\"Md0\"] kept in the record.";
lazyDerivation[F_Association, B_Association, R_List, L_, Winv_List] := Module[
  {z = B["x"], n = B["m"], E0 = B["E0"], Md0 = B["Md0"], Lp, pow, num, den, dens, E, Md},
  Lp = kc[F, D[L, z]];
  (* w_i' on the power basis over the denominator L^2 E0:
       Sum_a ((R_ia' L - R_ia L') E0 e_a + L R_ia Md0[[a]]) *)
  pow = Table[
    Table[kc[F, (kc[F, D[R[[i, a]], z]] L - R[[i, a]] Lp) E0 + L Sum[If[R[[i, b]] === 0, 0, R[[i, b]] Md0[[b, a]]], {b, n}]], {a, n}],
    {i, n}];
  (* then on W: times Winv (row a = Y^(a-1) on W) *)
  num = Table[kc[F, Sum[If[pow[[i, a]] === 0, 0, pow[[i, a]] Winv[[a, j]]], {a, n}]], {i, n}, {j, n}];
  den = kc[F, L^2 E0];
  lazyReduceDerivation[F, num, den, z]];

lazyReduceDerivation::usage = "lazyReduceDerivation[F, num, den, z] is {E, Md} with num / den = Md / E in lowest terms as a whole: lcm_ij (den / gcd(den, num_ij)) = den / G with G = gcd(den, every num_ij), so E = den / G (monic) and Md = num / G up to that normalisation -- one running gcd instead of n^2 gcds and an lcm.";
lazyReduceDerivation[F_Association, num_List, den_, z_Symbol] := Module[{G, E, s},
  G = Fold[If[#2 === 0, #1, kGCD[F, #1, #2, z]] &, den, Flatten[num]];
  E = kExactQuo[F, den, G, z];
  s = kInv[F, kLC[F, E, z]];
  {kc[F, s E], Map[If[# === 0, 0, kc[F, s kExactQuo[F, #, G, z]]] &, num, {2}]}];

lazySquarefreeQ::usage = "lazySquarefreeQ[F, p, z] is True when the polynomial p over F[z] is squarefree (gcd(p, p') a constant).";
lazySquarefreeQ[F_Association, p_, z_Symbol] := kDeg[F, kGCD[F, p, kc[F, D[p, z]], z], z] <= 0;

lazyExtendModule::usage = "lazyExtendModule[F, B, a, d] is the lazy record B with its module extended by the element (1/d) Sum_j a[[j]] w_j (a a polynomial vector on the CURRENT basis W of B, d a polynomial), [RR] Sec 2: the module generated by w_1, ..., w_n and that element is (1/d) times the row module of {d e_1, ..., d e_n, a}, whose Hermite form T (entries reduced modulo d^n, since the lattice contains d F[z]^n) gives the new basis T W / d. Then the content is removed, and Winv and the derivation of the new basis are rebuilt.";
lazyExtendModule[F_Association, B_Association, a0_List, d0_] := Module[
  {z = B["x"], n = B["m"], R = B["R"], L = B["L"], d, a, T, Rn, L2, c, Winv, E, Md},
  (* not a Module initialiser: those are evaluated before z is bound, and
     kMonic would read d0 in the caller's z (a constant there) *)
  d = kMonic[F, d0, z];
  (* a modulo d: adding multiples of d w_j = d e_j changes nothing *)
  a = kRem[F, kc[F, # kInv[F, kLC[F, d0, z]]], d, z] & /@ a0;
  (* the Hermite form of {d e_1, ..., d e_n, a}: entries stay of degree <
     deg d^n instead of the power-basis degrees (21.6 s against the step's
     other 1.1 s on X10 when formed over the power basis) *)
  T = hnfModDet[F, Append[d IdentityMatrix[n], a], z, kc[F, d^n]];
  tragerVerbose[3, "lazy module extension", "d" -> d, "a mod d" -> a, "T" -> T];
  (* new basis T W / d = (T R) / (d L) on the power basis *)
  Rn = Table[kc[F, Sum[If[T[[i, k]] === 0 || R[[k, j]] === 0, 0, T[[i, k]] R[[k, j]]], {k, n}]], {i, n}, {j, n}];
  L2 = kc[F, d L];
  (* the content of the module over L2 *)
  c = kGCD[F, L2, Fold[kGCD[F, #1, #2, z] &, 0, Select[Flatten[Rn], # =!= 0 &]], z];
  If[kDeg[F, c, z] > 0,
    Rn = Map[If[# === 0, 0, kExactQuo[F, #, c, z]] &, Rn, {2}];
    L2 = kExactQuo[F, L2, c, z]];
  L2 = kMonic[F, L2, z];
  (* the derivation of the new basis: updated through T (lazyDerivationUpdate),
     or rebuilt from the power basis through Winv (lazyDerivation);
     tragerOption["LazyDerivation"] picks, "Rebuild" by default *)
  If[tragerOption["LazyDerivation"] === "Rebuild",
    Winv = lazyTriangularInverse[F, Rn, L2, z];
    {E, Md} = lazyDerivation[F, B, Rn, L2, Winv],
    Winv = None;
    {E, Md} = lazyDerivationUpdate[F, B, T, d]];
  Join[B, <|"R" -> Rn, "L" -> L2, "Winv" -> Winv, "E" -> E, "Md" -> Md, "Steps" -> B["Steps"] + 1|>]];

lazyWinv::usage = "lazyWinv[F, B] is B with \"Winv\" set: row a the coordinates of Y^(a-1) on its basis (polynomial, by the triangular inverse of R).";
lazyWinv[F_Association, B_Association] := If[B["Winv"] =!= None, B,
  Join[B, <|"Winv" -> lazyTriangularInverse[F, B["R"], B["L"], B["x"]]|>]];

lazyDerivationUpdate::usage = "lazyDerivationUpdate[F, B, T, d] is {E2, Md2} for the basis W2 = T W / d (T upper triangular over F[z], W the basis of B with E w' = Md w): W2' = (d E T' - d' E T + d T Md) adj(T) / (d E det T) W2, adj(T) = det(T) T^(-1) by the exact triangular solve. Every product has one small factor (T and adj(T) have degree < deg d^n), so the step never returns to the power basis.";
lazyDerivationUpdate[F_Association, B_Association, T_List, d_] := Module[
  {z = B["x"], n = B["m"], E = B["E"], Md = B["Md"], dp, Del, adj, N, num, den, dens, E2, Md2},
  dp = kc[F, D[d, z]];
  Del = kc[F, Times @@ Diagonal[T]];
  adj = lazyTriangularInverse[F, T, Del, z];
  N = Table[
    kc[F, d E kc[F, D[T[[i, j]], z]] - dp E T[[i, j]] +
          d Sum[If[T[[i, k]] === 0 || Md[[k, j]] === 0, 0, T[[i, k]] Md[[k, j]]], {k, n}]],
    {i, n}, {j, n}];
  num = Table[kc[F, Sum[If[N[[i, k]] === 0 || adj[[k, j]] === 0, 0, N[[i, k]] adj[[k, j]]], {k, n}]], {i, n}, {j, n}];
  den = kc[F, d E Del];
  lazyReduceDerivation[F, num, den, z]];

lazySuitableBasis::usage = "lazySuitableBasis[F, B] is the lazy record B made SUITABLE ([RR] Sec 3, the I-basis): while its derivation denominator E is not squarefree, the element F_i* w_i' of a row i whose denominator F_i is not squarefree (F_i* its squarefree kernel) is adjoined (lazyExtendModule). Returns the new record; its \"Steps\" counts the extensions and \"Trace\" lists {deg E, deg L, index degree} after each.";
lazySuitableBasis[F_Association, B0_Association] := Module[
  {B = B0, z = B0["x"], n = B0["m"], E, Md, Fi, rows, i, Fs, coords, u, du, trace = {}},
  While[!lazySquarefreeQ[F, B["E"], z],
    E = B["E"]; Md = B["Md"];
    (* F_i = E / gcd(E, Md[[i]]): the denominator of row i of the derivation *)
    Fi = Table[kMonic[F, kExactQuo[F, E, Fold[kGCD[F, #1, #2, z] &, E, Select[Md[[r]], # =!= 0 &]], z], z], {r, n}];
    rows = Select[Range[n], !lazySquarefreeQ[F, Fi[[#]], z] &];
    If[rows === {}, throwInternal["lazySuitableNoRow", <|"E" -> E|>]];
    (* the row of least-degree F_i: its kernel element has the smallest
       denominator, which keeps the Hermite forms small *)
    i = First[SortBy[rows, kDeg[F, Fi[[#]], z] &]];
    Fs = kExactQuo[F, Fi[[i]], kGCD[F, Fi[[i]], kc[F, D[Fi[[i]], z]], z], z];
    (* F_i* w_i' = (F_i* / E) Sum_j Md[[i, j]] w_j = (1/d) Sum_j a_j w_j with
       d = F_i / F_i* (E / F_i divides every Md[[i, j]]) *)
    du = kExactQuo[F, Fi[[i]], Fs, z];
    tragerVerbose[3, "lazy suitable step", "row" -> i, "deg F_i" -> kDeg[F, Fi[[i]], z], "deg F_i*" -> kDeg[F, Fs, z],
      "deg d" -> kDeg[F, du, z]];
    u = Table[If[Md[[i, j]] === 0, 0, kExactQuo[F, Md[[i, j]], kExactQuo[F, E, Fi[[i]], z], z]], {j, n}];
    B = lazyExtendModule[F, B, u, du];
    AppendTo[trace, {kDeg[F, B["E"], z], kDeg[F, B["L"], z],
      Total[kDeg[F, #, z] & /@ Diagonal[B["R"]]] - n kDeg[F, B["L"], z]}]];
  Join[B, <|"Trace" -> trace|>]];

(* -------------------------------------------------------------------------- *)
(* The reduction ([RR] Sec 4).  f = Sum A_i w_i / D, D = U V^(m+1) with V the  *)
(* squarefree factor of largest multiplicity.  The system of [T] eq. (11) /    *)
(* [RR] eq. (2) has matrix  S = -m U V' I + (U V / E) Md  (row i: the          *)
(* coordinates of S_i = U V^(m+1) (w_i / V^m)'); E is squarefree, so the       *)
(* denominator of U V / E is prime to V.                                       *)
(*  - det S invertible mod V: solve B S == A (mod V) as Hermite reduction      *)
(*    does; by [RR] Thm 1 the step reduces the pole on a suitable basis too.  *)
(*  - otherwise G = gcd(det S mod V, V) is a nontrivial factor of V, and      *)
(*    elimination over F[z]/(G) (splitting G on a zero divisor) gives T, not  *)
(*    0 mod G, with T S == 0 (mod G).  Scaled by the part Q0 of E prime to V, *)
(*    (1/G) Sum T_i S_i has polynomial coordinates, so it is integral, and    *)
(*    [RR] Lemma 6 (A = U, B = V, C = G) puts                                 *)
(*        w = U (V/G) / G Sum T_i w_i                                         *)
(*    in the integral closure; it is not in the module (G is prime to U V/G   *)
(*    and does not divide every T_i).  This replaces the solve over F(z) of   *)
(*    [RR] Thms 2-3 by linear algebra modulo G.                               *)
(* The integrand and the algebraic part are kept on the POWER basis, so a      *)
(* basis change needs no transition matrix: W coordinates are c . Winv, and   *)
(* back c . R / L.                                                            *)
(* -------------------------------------------------------------------------- *)

lazyToW::usage = "lazyToW[F, B, c] is the coordinate vector on the lazy basis of B of the element with power-basis coordinates c.";
lazyToW[F_Association, B_Association, c_List] := Module[{n = B["m"], Wi = lazyWinv[F, B]["Winv"]},
  Table[rc[F, Sum[If[c[[a]] === 0 || Wi[[a, j]] === 0, 0, c[[a]] Wi[[a, j]]], {a, n}]], {j, n}]];

lazyToPower::usage = "lazyToPower[F, B, c] is the power-basis coordinate vector of the element with coordinates c on the lazy basis of B.";
lazyToPower[F_Association, B_Association, c_List] := Module[{n = B["m"], R = B["R"], L = B["L"]},
  Table[rc[F, Sum[If[c[[i]] === 0 || R[[i, a]] === 0, 0, c[[i]] R[[i, a]]], {i, n}]/L], {a, n}]];

lazyD::usage = "lazyD[F, B, c] is the derivative d/dz of the element with coordinates c on the lazy basis of B: c_j' + Sum_i c_i Md[[i, j]] / E.";
lazyD[F_Association, B_Association, c_List] := Module[{z = B["x"], n = B["m"]},
  Table[rc[F, D[c[[j]], z] + Sum[If[c[[i]] === 0, 0, c[[i]] B["Md"][[i, j]]], {i, n}]/B["E"]], {j, n}]];

lazyPowerElement::usage = "lazyPowerElement[F, B, e, Y] is the power-basis coordinate vector of the expression e, a rational function of B[\"x\"] and Y (Y may appear in the denominator), through the structure constants of the power basis kept in the record.";
lazyPowerElement[F_Association, B_Association, e_, Y_Symbol] := Module[{n = B["m"], I0},
  I0 = IdentityMatrix[n];
  elementFromExpr[F, <|"Kind" -> "General", "g" -> B["g"], "y" -> B["y"], "x" -> B["x"], "m" -> n, "h" -> B["h"],
    "W" -> I0, "Winv" -> I0, "tensor" -> B["tensor0"]|>, e, Y]];

lazyKernelMod::usage = "lazyKernelMod[F, S, G, z] is {G1, T}: G1 a nontrivial factor of G and T a vector of polynomials of degree < deg G1, not all zero modulo G1, with T . S == 0 (mod G1), found by elimination over F[z]/(G1); when a pivot is a zero divisor modulo G the elimination restarts on a factor of G. S is a square matrix of polynomials singular modulo G. None when S is invertible modulo G.";
lazyKernelMod[F_Association, S0_List, G0_, z_Symbol] := Module[{G = kMonic[F, G0, z], n = Length[S0], M, used, piv, eg, inv, row, restart},
  While[True,
    restart = None;
    (* [S | I] modulo G; a zero S-part row gives T in the I-part *)
    M = Table[Join[kRem[F, #, G, z] & /@ S0[[i]], If[# === i, 1, 0] & /@ Range[n]], {i, n}];
    used = {};
    Catch[
      Do[
        piv = SelectFirst[Complement[Range[n], used], M[[#, col]] =!= 0 &, None];
        If[piv =!= None,
          eg = kExtGCD[F, M[[piv, col]], G, z];
          If[kDeg[F, eg[[1]], z] > 0,
            (* a zero divisor: continue modulo a proper factor of G *)
            restart = If[kDeg[F, eg[[1]], z] < kDeg[F, G, z], eg[[1]], kExactQuo[F, G, eg[[1]], z]];
            Throw[Null, "lazyKernel"]];
          inv = kc[F, eg[[2]] kInv[F, eg[[1]]]];
          M[[piv]] = kRem[F, kc[F, # inv], G, z] & /@ M[[piv]];
          Do[If[r =!= piv && M[[r, col]] =!= 0,
              M[[r]] = MapThread[kRem[F, kc[F, #1 - M[[r, col]] #2], G, z] &, {M[[r]], M[[piv]]}]],
            {r, n}];
          AppendTo[used, piv]],
        {col, n}],
      "lazyKernel"];
    If[restart =!= None, G = kMonic[F, restart, z]; Continue[]];
    row = SelectFirst[Complement[Range[n], used], AllTrue[Take[M[[#]], n], # === 0 &] &, None];
    If[row === None, Return[None, Module]];
    Return[{G, Drop[M[[row]], n]}, Module]]];

lazySolveOrExtend::usage = "lazySolveOrExtend[F, B, A, U, V, m, z] is {\"Solved\", Bc} with Bc S == A (mod V) (the Hermite step of [T] eq. (11) on the lazy basis B), or {\"Extend\", a, G} when the system is singular modulo a factor G of V: the integral element (1/G) Sum a_j w_j not in the module ([RR] Lemma 6, see above).";
lazySolveOrExtend[F_Association, B_Association, A_List, U_, V_, m_Integer, z_Symbol] := Module[
  {n = B["m"], Vp = kc[F, D[V, z]], E = B["E"], UV, gUV, Q0, Tc, S, det, eg, inv, adj, kern, G, T, Gd},
  UV = kc[F, U V];
  gUV = kGCD[F, E, UV, z];
  Q0 = kExactQuo[F, E, gUV, z];                 (* the part of E prime to V *)
  Tc = kExactQuo[F, UV, gUV, z];                (* U V / E = Tc / Q0 *)
  (* Q0 S, polynomial: -m U V' Q0 I + Tc Md *)
  S = Table[kc[F, If[i === j, -m kc[F, U Vp] Q0, 0] + Tc B["Md"][[i, j]]], {i, n}, {j, n}];
  {det, adj} = polyDetAdjugate[F, Map[kRem[F, #, V, z] &, S, {2}], z];
  det = kRem[F, det, V, z];
  eg = kExtGCD[F, det, V, z];
  If[kDeg[F, eg[[1]], z] <= 0,
    (* B (Q0 S) == Q0 A (mod V) *)
    inv = kc[F, eg[[2]] kInv[F, eg[[1]]]];
    Return[{"Solved", Table[kRem[F, kc[F, inv Sum[If[A[[i]] === 0, 0, kc[F, Q0 A[[i]]] adj[[i, j]]], {i, n}]], V, z], {j, n}]}, Module]];
  kern = lazyKernelMod[F, S, eg[[1]], z];
  If[kern === None, throwInternal["lazyKernelNone", <|"V" -> V, "G" -> eg[[1]]|>]];
  {G, T} = kern;
  Gd = kExactQuo[F, V, G, z];
  (* T (Q0 S) == 0 (mod G): the combination with T' = Q0 T has polynomial
     coordinates over G, so w = U (V/G) / G Sum T_i w_i is integral *)
  {"Extend", kRem[F, kc[F, U Gd #], G, z] & /@ T, G}];

lazyHermiteReduce::usage = "lazyHermiteReduce[F, B, f] is Bronstein's lazy Hermite reduction ([RR] Sec 4) of the element f (POWER-basis coordinates, rational functions of z) on the lazy record B, which is made suitable first: the Hermite steps run on the suitable basis, and where a step's system is singular the module is extended by an integral element and made suitable again. Returns <|\"Algebraic\" -> v, \"Remainder\" -> r, \"Basis\" -> B', \"Extensions\" -> k|> with v and r on the power basis, f = v' + r, and r with a squarefree denominator on the final basis B'. A zero remainder proves that the integral is v; a nonzero one proves nothing (Chen, Du and Kauers 2021, Example 3).";
lazyHermiteReduce[F_Association, B0_Association, f0_List] := Module[
  {B = lazySuitableBasis[F, B0], z = B0["x"], fW, fP, vP = ConstantArray[0, B0["m"]], D0, sq, V, j, U, m, A, res, H, ext = 0, it = 0},
  tragerVerbose[3, "lazy suitable basis", "steps" -> B["Steps"], "E" -> B["E"]];
  fW = lazyToW[F, B, f0];
  tragerVerbose[3, "lazy integrand on the suitable basis", "denominator" -> commonDenominator[fW, z]];
  While[True,
    If[++it > 100000, throwInternal["lazyHermiteIterationBound"]];
    D0 = commonDenominator[fW, z];
    sq = Select[Rest[tragerSquareFreeList[D0]], !FreeQ[#[[1]], z] && #[[2]] >= 2 &];
    If[sq === {}, Break[]];
    {V, j} = Last[SortBy[sq, Last]];
    V = kMonic[F, V, z];
    U = rc[F, D0/V^j];
    m = j - 1;
    A = Expand[rc[F, # D0]] & /@ fW;
    tragerVerbose[3, "lazy Hermite system", "V" -> V, "multiplicity" -> j];
    res = lazySolveOrExtend[F, B, A, U, V, m, z];
    tragerVerbose[3, "lazy Hermite step", "V" -> V, "multiplicity" -> j, "action" -> First[res]];
    If[First[res] === "Solved",
      H = rc[F, #/V^m] & /@ res[[2]];
      vP = vP + lazyToPower[F, B, H];
      fW = MapThread[rc[F, #1 - #2] &, {fW, lazyD[F, B, H]}],
      (* a new integral element: extend, make suitable, carry f across *)
      ext++;
      fP = lazyToPower[F, B, fW];
      B = lazySuitableBasis[F, lazyExtendModule[F, B, res[[2]], res[[3]]]];
      fW = lazyToW[F, B, fP]]];
  <|"Algebraic" -> (rc[F, #] & /@ vP), "Remainder" -> lazyToPower[F, B, fW], "Basis" -> B, "Extensions" -> ext|>];
