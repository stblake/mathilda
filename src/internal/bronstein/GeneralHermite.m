(* ::Package:: *)

(* ========================================================================== *)
(* GeneralHermite.m -- Hermite reduction at the normal places of a level     *)
(*                     ([B] Sec 2.1-2.2, eq. (12); [T] Ch 4 Sec 2).          *)
(*                                                                            *)
(* f = Sum_i A_i w_i / D over k[z], D = Dn Ds with Ds a product of special    *)
(* primes.  While Dn has a squarefree factor V of multiplicity j >= 2, the    *)
(* coupled congruence of [T] eq. (11), with V' = D V the TOWER derivative     *)
(* (invertible modulo a normal V), gives h = Sum B_i w_i / V^(j-1) such that  *)
(* f - h' has V to multiplicity at most j - 1 (hermiteSolveGeneral).  The    *)
(* special part Ds is a unit modulo V and stays where it is.                  *)
(* ========================================================================== *)

brGHermite::usage = "brGHermite[L, f] is {h, r} with f = D h + r on the level record L, the normal part of the denominator of r squarefree (f, h, r coordinate lists).";
brGHermite[L_Association, f0_List] := Module[{F = L["F"], B = L["B"], z = L["z"], f = afCanon[L["F"], f0], h, dn, num, sf, V, j, U, Bc, H},
  h = afZero[B];
  While[True,
    {dn, num} = brGDenominator[L, f];
    sf = Select[brFieldSquareFree[F, First[brGSplitSpecial[L, dn]], z], #[[2]] >= 2 &];
    If[sf === {}, Break[]];
    {V, j} = Last[SortBy[sf, Last]];
    U = kExactQuo[F, dn, kc[F, V^j], z];
    Bc = Block[{tragerBaseOverride = F}, hermiteSolveGeneral[F, B, num, U, V, j - 1, z]];
    H = rc[F, #/V^(j - 1)] & /@ Bc;
    h = afPlus[F, h, H];
    f = afMinus[F, f, brGD[L, H]]];
  {h, f}];
