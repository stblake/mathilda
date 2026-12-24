(* ========================================================================== *)
(* laurent/Descent.m -- the rational part (paper Section 5).                  *)
(*                                                                            *)
(* Once u = N/E is known, A with f = z^(-wn) A(u) u' exists iff               *)
(* g = z^(wn) f/u' lies in K(u).  Phi = N(X) - U E(X) is the minimal          *)
(* polynomial of z over K(U), so g = g1/g2 is in K(U) iff the remainders of    *)
(* g1 and g2 modulo Phi are proportional, and then A is their ratio            *)
(* (Proposition 5.1).  No degree bound for A is guessed.                       *)
(*                                                                            *)
(* When deg N > deg E (every substitution of shapes (P) and (L)), Phi has a   *)
(* constant leading coefficient in z, so the remainders stay polynomials in   *)
(* U: one division each, and the proportionality test is a cross-product     *)
(* of polynomials, not a rational-function zero test.                          *)
(* ========================================================================== *)

(* A(uu) with g = A(u), or None *)
descend[g0_, u0_] := Module[{g = Together[g0], u = Together[u0], gn, gd, un, ud, D, dg, Phi, c1, c2, j, A},
  If[g === 0, Return[None, Module]];
  gn = Expand[Numerator[g]]; gd = Expand[Denominator[g]];
  un = Expand[Numerator[u]]; ud = Expand[Denominator[u]];
  D = Max[Exponent[un, z], Exponent[ud, z]];
  dg = Max[Exponent[gn, z], Exponent[gd, z]];
  If[D < 1 || Mod[dg, D] != 0, Return[None, Module]];   (* deg A = deg g/D *)
  If[dg == 0, Return[g, Module]];
  Phi = un - uu ud;
  c1 = PadRight[CoefficientList[PolynomialRemainder[gn, Phi, z], z], D];
  c2 = PadRight[CoefficientList[PolynomialRemainder[gd, Phi, z], z], D];
  j = D;
  While[j >= 1 && kZeroQ[c2[[j]]], j--];
  If[j < 1, Return[None, Module]];
  If[!AllTrue[Range[D], kZeroQ[c1[[#]] c2[[j]] - c1[[j]] c2[[#]]] &], Return[None, Module]];
  A = Together[c1[[j]]/c2[[j]]];
  If[A === 0, None, A]];
