(* ::Package:: *)

(* ========================================================================== *)
(* GeneralResidues.m -- the residues at the normal places and the resultant   *)
(*                      criterion ([B] Sec 2.2, Prop. 2.9).                   *)
(*                                                                            *)
(* r = G/(Dn Ds) with Dn squarefree and normal.  At a place P over a root of  *)
(* Dn, u'/u with ord_P u = m has the value m/e_P for (u'/u) Dn/Dn' (e_P the   *)
(* ramification index), so the residue of r at P is e_P times the value of    *)
(*     h = G/(Ds Dn')           (Dn' the tower derivative, a unit mod Dn)    *)
(* there.  The values of h at the places over the roots of Dn are the         *)
(* eigenvalues of multiplication by h on the k-algebra O/Dn O of dimension    *)
(* n deg Dn, O the integral closure of k[z]: R(Z) is the squarefree part of   *)
(* its characteristic polynomial without the root 0.  This is the primitive   *)
(* part of [B]'s Res_th(N(Z Dn' - G), Dn), up to a factor in k.               *)
(*                                                                            *)
(* Prop. 2.9: if r (hence f) has an elementary integral over K, every root    *)
(* of R is constant; R monic, that says every coefficient has derivative 0.   *)
(* ========================================================================== *)

brGResidueData::usage = "brGResidueData[L, r] is <|\"Dn\", \"Ds\", \"h\", \"R\", \"Z\"|> for the Hermite remainder r on the level record L: the normal and special parts of its denominator, h = G/(Ds Dn') reduced modulo Dn (polynomial coordinates), and R(Z) the monic squarefree polynomial over k whose roots are the nonzero values of h at the places over Dn (1 when there are none).";
brGResidueData[L_Association, r_List] := Module[{F = L["F"], B = L["B"], z = L["z"], Z = Unique["Bronstein`Private`brZ"], dn, num, Dn, Ds, inv, h, d, m, rows, cp},
  {dn, num} = brGDenominator[L, r];
  {Dn, Ds} = brGSplitSpecial[L, dn];
  d = kDeg[F, Dn, z]; m = B["m"];
  If[d <= 0, Return[<|"Dn" -> 1, "Ds" -> Ds, "h" -> afZero[B], "R" -> 1, "Z" -> Z|>, Module]];
  inv = kInvMod[F, kRem[F, kc[F, Ds recordD[F, B, Dn]], Dn, z], Dn, z];
  If[inv === None, throwInternal["brGResidueDataNotNormal", <|"Dn" -> Dn|>]];
  h = kRem[F, kc[F, # inv], Dn, z] & /@ num;
  (* multiplication by h on z^i w_j, 0 <= i < d *)
  rows = Flatten[Table[
    With[{v = kRem[F, #, Dn, z] & /@ afTimesPoly[F, B, z^i afUnit[B, j], h]},
      Flatten[PadRight[If[# === 0, {}, CoefficientList[#, z]], d] & /@ v]],
    {j, 0, m - 1}, {i, 0, d - 1}], 1];
  cp = brGCharPoly[F, Map[kc[F, #] &, rows, {2}], Z];
  cp = Times @@ (First /@ brFieldSquareFree[F, cp, Z]);
  cp = kc[F, cp];
  If[Coefficient[cp, Z, 0] === 0, cp = kExactQuo[F, cp, Z, Z]];
  <|"Dn" -> Dn, "Ds" -> Ds, "h" -> h, "R" -> If[kDeg[F, cp, Z] <= 0, 1, kMonic[F, cp, Z]], "Z" -> Z|>];

brGCharPoly::usage = "brGCharPoly[F, M, Z] is the characteristic polynomial det(Z - M) of the square matrix M over the field F: the FLINT` kernel, else the Faddeev-LeVerrier recursion.";
brGCharPoly[F_Association, M_List, Z_Symbol] := Module[{n = Length[M], cp, u = Unique["Bronstein`Private`bru"], A, c, cs},
  cp = If[nativeQ[F], Quiet[FLINT`PolynomialCharacteristicPolynomial[M, u, Sequence @@ nativeOpts[F]]], None];
  If[ListQ[cp] && Length[cp] === n + 1, Return[Sum[kc[F, cp[[i + 1]]] Z^i, {i, 0, n}], Module]];
  A = IdentityMatrix[n]; cs = {1};
  Do[
    A = Map[kc[F, #] &, M . A, {2}];
    c = kc[F, -Tr[A]/k];
    AppendTo[cs, c];
    A = Map[kc[F, #] &, A + c IdentityMatrix[n], {2}],
    {k, n}];
  Sum[cs[[i + 1]] Z^(n - i), {i, 0, n}]];

brGResidueCriterion::usage = "brGResidueCriterion[L, R, Z] throws the certificate of [B] Prop. 2.9 when a coefficient of the monic residue polynomial R(Z) over k is not constant; True otherwise.";
brGResidueCriterion[L_Association, R_, Z_Symbol] := Module[{c = CoefficientList[R, Z]},
  If[AllTrue[c, brDFConstantQ[L["low"], #] &], True,
    throwNonElementary["a residue is not constant (Bronstein 1990, Prop. 2.9)", <|"R" -> R|>]]];
