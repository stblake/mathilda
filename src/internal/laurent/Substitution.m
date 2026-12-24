(* ========================================================================== *)
(* laurent/Substitution.m -- the substitution (paper Section 4).              *)
(*                                                                            *)
(* For a linear Q the substitution is u = r/z^(wm) (Proposition 4.1).  For a   *)
(* quadratic Q it is u = S/z^k with r_0 = c (S^2 - delta z^(2k)), and S is the *)
(* polynomial part of one square root: of r_0 at oo when k < l, of its         *)
(* reversal when k > l, and with the constant term found separately when       *)
(* k = l (Theorem 4.2).  The schoolbook recurrence of the square root costs    *)
(* D steps on the coefficient list.                                            *)
(* ========================================================================== *)

(* K-arithmetic normal form: exact zero tests on rational numbers, parameters *)
(* and the one algebraic constant of the exceptional case.                    *)
kc[e_] := Together[Expand[e]];
kZeroQ[e_] := kc[e] === 0;

(* the coefficient list of p in z, highest degree first *)
coeffsDesc[p_] := Reverse[CoefficientList[p, z]];

(* P monic of degree 2D: the monic S of degree D with deg(P - S^2) < D        *)
sqrtTop[P_] := Module[{D = Exponent[P, z]/2, c = coeffsDesc[P], s},
  s = Table[0, {D + 1}]; s[[1]] = 1;
  Do[s[[i + 1]] = kc[(c[[i + 1]] - Sum[s[[a + 1]] s[[i - a + 1]], {a, 1, i - 1}])/2], {i, 1, D}];
  Sum[s[[i + 1]] z^(D - i), {i, 0, D}]];

(* p == c z^d with c != 0: c, else None *)
monomialCoeff[p0_, d_Integer] := Module[{p = Expand[p0], cl},
  If[p === 0, Return[None, Module]];
  cl = CoefficientList[p, z];
  If[Length[cl] != d + 1, Return[None, Module]];
  If[!AllTrue[Most[cl], kZeroQ], Return[None, Module]];
  With[{c = kc[Last[cl]]}, If[c === 0, None, c]]];

(* the reversal z^deg p(1/z) of a polynomial *)
reverseZ[p_] := Module[{cl = CoefficientList[p, z]}, cl . (z^Range[Length[cl] - 1, 0, -1])];

(* Theorem 4.2: every {S, c, delta}, delta != 0, with r0 = c (S^2 - delta z^(2k)), *)
(* deg S = D, r0(0) != 0, deg r0 = 2D, 1 <= k <= D - 1.                          *)
quadFit[r0_, k_Integer, D_Integer] := Module[{l = D - k, a2, rho, S, d, c0, rev, Sh, S1, E, js, cands, out = {}},
  Which[
    k < l,
      a2 = Coefficient[r0, z, 2 D]; rho = Expand[r0/a2]; S = sqrtTop[rho];
      d = monomialCoeff[S^2 - rho, 2 k];
      If[d =!= None, AppendTo[out, {S, a2, d}]],
    k > l,
      c0 = Coefficient[r0, z, 0]; rev = Expand[reverseZ[r0]/c0];
      Sh = sqrtTop[rev]; d = monomialCoeff[Sh^2 - rev, 2 l];
      If[d =!= None, AppendTo[out, {Expand[reverseZ[Sh]], c0, d}]],   (* S = z^D Sh(1/z), S(0) = 1 *)
    True,
      a2 = Coefficient[r0, z, 2 D]; rho = Expand[r0/a2];
      S1 = sqrtTop[rho]; S1 = Expand[S1 - Coefficient[S1, z, 0]];
      E = Expand[rho - S1^2];
      js = Select[Range[1, D - 1], !kZeroQ[Coefficient[S1, z, #]] &];
      cands = If[js =!= {},
        {kc[Coefficient[E, z, js[[1]]]/(2 Coefficient[S1, z, js[[1]]])]},
        With[{b = Sqrt[Coefficient[rho, z, 0]]}, {b, -b}]];
      Do[If[!kZeroQ[s0],
           S = Expand[S1 + s0];
           d = monomialCoeff[S^2 - rho, D];
           If[d =!= None, AppendTo[out, {S, a2, d}]]],
         {s0, cands}]];
  out];
