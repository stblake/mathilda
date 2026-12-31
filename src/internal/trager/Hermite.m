(* ::Package:: *)

(* ========================================================================== *)
(* Hermite.m -- algebraic Hermite reduction, [T] Ch 4 Sec 2 pp.44-48;          *)
(*              [B] Sec 2.1-2.2, eq. (12); [T] Appendix A cases 1-2.           *)
(*                                                                            *)
(* f = Sum_i A_i w_i / D.  While D has a squarefree factor V of multiplicity  *)
(* j >= 2 (D = U V^j, gcd(U, V) = 1), find B_i with deg B_i < deg V such that *)
(*     f - (Sum_i B_i w_i / V^(j-1))'                                         *)
(* has V to multiplicity at most j-1 in its denominator.  Because the basis   *)
(* is diagonal (w_i' = s_i w_i) the congruence of [T] eq. (11) decouples:     *)
(*     A_i == B_i U (V s_i - (j-1) V')   (mod V),        one per coordinate.  *)
(* The factor U (V s_i - (j-1) V') is a rational function whose denominator   *)
(* is prime to V, and it is invertible modulo V: at a root of V not dividing  *)
(* G this is (j-1) V' != 0; at a root of a factor p^e of G it is             *)
(* V/p p' (e/m - (j-1)) != 0 since 0 < e < m ([T] p.77, case 2).              *)
(* Termination: every step lowers the largest multiplicity.                   *)
(*                                                                            *)
(* On a GENERAL record (CurveGeneral.m) the derivation is not diagonal and the *)
(* congruence stays coupled, solved as one m x m system modulo V              *)
(* (hermiteSolveGeneral).                                                     *)
(* ========================================================================== *)

hermiteReduce::usage = "hermiteReduce[B, f] performs Hermite reduction over Q of the element f (coordinates on the basis B, rational functions of x). It returns <|\"Algebraic\" -> v, \"Remainder\" -> r|> with f = v' + r and r having a squarefree common denominator (both as coordinate lists).";
hermiteReduce[B_Association, f0_List] := Module[
  {F = baseField[], x = B["x"], m = B["m"], f = f0, v, D0, sq, V, j, U, k, Vp, Acoef, Bcoef, H, it = 0, maxit},
  v = afZero[B];
  (* every step lowers the multiplicity of one squarefree factor of the     *)
  (* initial denominator by one: Sum (e - 1) deg steps at most (an           *)
  (* invariant derived from the input, not a limit)                         *)
  maxit = 1 + Total[(#[[2]] - 1) Exponent[#[[1]], x] & /@
    Select[Rest[tragerSquareFreeList[commonDenominator[f0, x]]], !FreeQ[#[[1]], x] &]];
  While[True,
    If[++it > maxit, throwInternal["HermiteIterationBound"]];
    D0 = commonDenominator[f, x];
    sq = Select[Rest[tragerSquareFreeList[D0]], !FreeQ[#[[1]], x] && #[[2]] >= 2 &];
    If[sq === {}, Break[]];
    {V, j} = Last[SortBy[sq, Last]];
    U = rc[baseField[], D0/V^j];
    k = j - 1;
    Vp = recordD[F, B, V];
    Acoef = Expand[rc[baseField[], # D0]] & /@ f;
    Bcoef = If[generalCurveQ[B],
      hermiteSolveGeneral[F, B, Acoef, U, V, k, x],
      Table[
        hermiteSolve[Acoef[[i + 1]], rc[baseField[], U (V B["s"][[i + 1]] - k Vp)], V, x],
        {i, 0, m - 1}]];
    H = rc[baseField[], #/V^k] & /@ Bcoef;
    v = afPlus[F, v, H];
    f = afMinus[F, f, afD[F, B, H]]];
  <|"Algebraic" -> v, "Remainder" -> f|>];

commonDenominator::usage = "commonDenominator[f, x] is the least common multiple of the denominators of the coordinates of f.";
commonDenominator[f_List, x_Symbol] := Module[{F = baseField[], dens},
  dens = Denominator[rc[F, #]] & /@ f;
  (* over Q with algebraic constants the field is Q(constants): PolynomialLCM
     over Q takes a constant for an opaque coefficient and multiplies two
     denominators equal over Q(constants) but written differently -- the
     remainder on y^3 = Root[#^3 - # - 1 &, 1] x^3 + 1 got (z^3 + 1 + r)^2 for
     z^3 + 1 + r, and the residue resultant vanished (C02).  The lcm there is
     taken over the number field (kGCD, qConstViaNF) *)
  If[F["Type"] === "Q" && qConstDataQ[dens],
    Return[Fold[Function[{a, b}, kc[F, kExactQuo[F, kc[F, a b], kGCD[F, a, b, x], x]]], 1, kMonic[F, #, x] & /@ dens], Module]];
  (* over Q[t]/(mu) (the base stages over constNF[], tragerBaseOverride) the
     same: PolynomialLCM over Q[z, t] ignores mu (kLCM) *)
  If[fieldExtQ[F], Return[kLCM[F, dens, x], Module]];
  Expand[PolynomialLCM @@ Join[{1}, dens]]];

hermiteSolve::usage = "hermiteSolve[A, C, V, x] solves B C == A (mod V) for the polynomial B of degree < deg V, where C is a rational function whose denominator is prime to V and whose numerator is invertible modulo V. A non-invertible C is an internal error (it contradicts [T] Ch 4 Sec 2).";
hermiteSolve[A_, C_, V_, x_Symbol] := Module[{num = Numerator[C], den = Denominator[C], eg},
  If[tragerGCD[den, V] =!= 1 && Exponent[tragerGCD[den, V], x] > 0,
    throwInternal["HermiteDenominatorNotCoprime", <|"C" -> C, "V" -> V|>]];
  eg = PolynomialExtendedGCD[num, V, x];
  If[Exponent[eg[[1]], x] > 0,
    throwInternal["HermiteNonInvertibleCongruence", <|"C" -> C, "V" -> V|>]];
  Expand[PolynomialRemainder[Expand[A den eg[[2, 1]]/eg[[1]]], V, x]]];

hermiteSolveGeneral::usage = "hermiteSolveGeneral[F, B, A, U, V, k, x] solves the coupled congruence of [T] Ch 4 eq. (11) on a general basis record B (E w_i' = Sum_j Md[[i, j]] w_j):
    A_j == -k U V' B_j + T Sum_i B_i Md[[i, j]]   (mod V),   T = U V / E,
for the polynomials B_j of degree < deg V. T may keep a denominator, the part of E not dividing U V, which is prime to V; the system matrix S = -k U V' I + T Md is reduced modulo V and solved by its adjugate and the inverse of its determinant modulo V, which exists for k > 0 ([T] pp.46-47; a non-invertible determinant is an internal error).";
hermiteSolveGeneral[F_Association, B_Association, A_List, U_, V_, k_Integer, x_Symbol] := Module[
  {m = B["m"], Vp = recordD[F, B, V], T, S, det, eg, inv, adj, modV},
  modV[r_] := Module[{nd = rcNumDen[F, r], e},
    If[nd[[2]] === 1, kRem[F, nd[[1]], V, x],
      e = kExtGCD[F, kRem[F, nd[[2]], V, x], V, x];
      If[kDeg[F, e[[1]], x] > 0, throwInternal["HermiteDenominatorNotCoprime", <|"r" -> r, "V" -> V|>]];
      kRem[F, nd[[1]] e[[2]] kInv[F, e[[1]]], V, x]]];
  T = rc[F, U V/B["E"]];
  S = Table[modV[rc[F, If[i === j, -k U Vp, 0] + T B["Md"][[i, j]]]], {i, m}, {j, m}];
  {det, adj} = polyDetAdjugate[F, S, x];
  det = kRem[F, det, V, x];
  eg = kExtGCD[F, det, V, x];
  If[kDeg[F, eg[[1]], x] > 0, throwInternal["HermiteNonInvertibleCongruence", <|"V" -> V|>]];
  inv = kc[F, eg[[2]] kInv[F, eg[[1]]]];
  (* B S == A (mod V):  B = A adj(S) det^(-1) *)
  Table[kRem[F, kc[F, inv Sum[A[[i]] adj[[i, j]], {i, m}]], V, x], {j, m}]];

squarefreeDenominatorQ::usage = "squarefreeDenominatorQ[f, x] is True when the common denominator of the coordinates of f is squarefree.";
squarefreeDenominatorQ[f_List, x_Symbol] := Module[{D0 = commonDenominator[f, x]},
  Exponent[tragerGCD[D0, D[D0, x]], x] <= 0];
