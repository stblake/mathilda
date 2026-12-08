(* ::Package:: *)

(* ========================================================================== *)
(* GeneralPipeline.m -- Trager's algorithm on a GENERAL curve F(x, y) = 0,     *)
(*                      [T] Ch 2-6 (design: docs/notes/TRAGER_PLAN.md,        *)
(*                      "General curves").                                    *)
(*                                                                            *)
(* The simple-radical engine (Pipeline.m) stays the fast path; this one runs  *)
(* only when the radical, Kummer and Unnest routes decline, or on an explicit *)
(* curve.  For f(x, y) dx on F(x, y) = 0 (F over Q, irreducible, absolutely   *)
(* irreducible):                                                              *)
(*   1. shift x = a + 1/z, a an integer with lc_y F(a), disc_y F(a) and the   *)
(*      denominator of f nonzero ([T] p.44): z = infinity is x = a, an        *)
(*      ordinary point where f dx is regular; y is kept;                      *)
(*   2. the record of g(z, y) = z^(deg_x F) F(a + 1/z, y) (CurveGeneral.m):   *)
(*      integral basis normal at infinity, structure constants, derivation;   *)
(*   3. Hermite reduction on the coupled system ([T] eq. (11), Hermite.m);    *)
(*   4. a pole at infinity left in the remainder proves non-elementarity      *)
(*      ([T] Ch 4 Sec 3 Theorem 1);                                           *)
(*   5. residues: the remainder is G/D dz, G integral, D squarefree, and the  *)
(*      values (G/D')(P) at the places over the roots of D are the roots of   *)
(*          R(Z) = Res_z( Norm(Z D' - G), D )      ([T] eq. (7) p.58);        *)
(*   6. divisors: for a root alpha, J = <D, G - alpha D'> and                 *)
(*          delta_alpha = <D> + J^e    (e the largest ramification index      *)
(*      over the roots of D, 1 when they are unramified) has order r_P at     *)
(*      every place P with (G/D')(P) = alpha and 0 elsewhere, so the residue  *)
(*      divisor is Sum alpha delta_alpha (the derivation: TRAGER_PLAN.md);    *)
(*   7. one divisor per direction of a Q-basis of the residues ([T] Ch 5      *)
(*      Sec 1), a principal multiple of each ([T] Ch 6 Sec 1), the residual   *)
(*      checked exactly ([T] p.71): a nonzero holomorphic difference proves   *)
(*      non-elementarity;                                                     *)
(*   8. back to x (z = 1/(x - a)).                                            *)
(* Every answer is also checked by differentiation by the caller.             *)
(* ========================================================================== *)

generalShiftPoint::usage = "generalShiftPoint[Fxy, y, x, den] is the integer a of least absolute value (0, 1, -1, 2, ...) with lc_y F(a), disc_y F(a) and den(a) all nonzero (den a polynomial in x, or in x and y, when Res_y(den, F) is used): x = a is an ordinary point of the curve, not under a pole of the integrand.";
generalShiftPoint[Fxy_, y_Symbol, x_Symbol, den0_] := Module[{lc, disc, den, a = 0, k = 0},
  lc = Coefficient[Fxy, y, Exponent[Fxy, y]];
  disc = Discriminant[Fxy, y];
  (* the x-coordinates of the poles of the integrand: those of a denominator *)
  (* Q(x, y) are the roots of Res_y(Q, F)                                    *)
  den = If[FreeQ[den0, y], den0, Resultant[Expand[den0], Fxy, y]];
  While[True,
    a = If[OddQ[k], (k + 1)/2, -k/2];
    If[(lc /. x -> a) =!= 0 && (disc /. x -> a) =!= 0 && Together[den /. x -> a] =!= 0, Return[a, Module]];
    If[++k > 10000, throwInternal["generalShiftPoint"]]]];

shiftedCurve::usage = "shiftedCurve[Fxy, y, x, a, z] is g(z, y) = z^(deg_x F) F(a + 1/z, y), expanded: the curve in the coordinate z = 1/(x - a).";
shiftedCurve[Fxy_, y_Symbol, x_Symbol, a_, z_Symbol] :=
  Expand[Together[z^Exponent[Fxy, x] (Fxy /. x -> a + 1/z)]];

elementFromExpr::usage = "elementFromExpr[F, B, e, y] is the element of the function field of the general record B given by the expression e, a rational function of B[\"x\"] and y (y may appear in the denominator: the quotient is taken in the field, afDivide).";
elementFromExpr[F_Association, B_Association, e_, y_Symbol] := Module[{t = Together[e], num, den},
  num = Numerator[t]; den = Denominator[t];
  If[FreeQ[den, y], afFromY[F, B, e, y],
    afDivide[F, B, afFromY[F, B, num, y], afFromY[F, B, den, y]]]];

differentialRegularAtInfinityQ::usage = "differentialRegularAtInfinityQ[F, B, r] is True when the differential r dz (r a coordinate list on the general record B, whose basis is normal at infinity with z = infinity unramified) has no pole at infinity: z^(-delta_i) w_i is a local integral basis there and dz has order -2 at every place over z = infinity, so r dz is regular iff deg c_i + delta_i <= -2 for every nonzero coordinate c_i.";
differentialRegularAtInfinityQ[F_Association, B_Association, r_List] :=
  AllTrue[Range[B["m"]], rcZeroQ[F, r[[#]]] || rcDeg[F, r[[#]], B["x"]] + B["delta"][[#]] <= -2 &];

curveDiscriminant::usage = "curveDiscriminant[F, B] is the discriminant of the integral basis of the general record B: Det of the trace form Tr(w_i w_j), a polynomial in B[\"x\"] whose roots are exactly the finite branch points.";
curveDiscriminant[F_Association, B_Association] := Module[{m = B["m"], tr},
  tr = Table[kc[F, Total[Diagonal[afMultMatrix[F, B, afUnit[B, i]]]]], {i, 0, m - 1}];
  kc[F, Det[Table[
    kc[F, Sum[tr[[k[[1]] + 1]] k[[2]], {k, B["tensor"][[i, j]]}]], {i, m}, {j, m}]]]];

idealSum::usage = "idealSum[F, B, I, J] is the sum I + J of two fractional ideals (the divisor min(delta_I, delta_J)): the Hermite form of their stacked rows over a common denominator.";
idealSum[F_Association, B_Association, I_Association, J_Association] := Module[{x = B["x"], L, rows},
  L = PolynomialLCM[I["den"], J["den"]];
  rows = Join[Map[kc[F, # kExactQuo[F, L, I["den"], x]] &, I["M"], {2}],
              Map[kc[F, # kExactQuo[F, L, J["den"], x]] &, J["M"], {2}]];
  idealReduce[F, B, <|"M" -> hnf[F, rows, x], "den" -> L|>]];

residueDivisorIdeal::usage = "residueDivisorIdeal[K, B, G, Dn, Da, alpha, e] is the ideal of the divisor delta_alpha = <Da> + <Da, G - alpha Dn'>^e over the field K of alpha (Dn the squarefree denominator of the remainder G/Dn, Da a factor of Dn under all the places with value alpha -- residueSupport; Da = Dn when omitted): the places P with (G/Dn')(P) = alpha, each with multiplicity its ramification index (e >= every ramification index over the roots of Da; see TRAGER_PLAN.md).";
residueDivisorIdeal[K_Association, B_Association, G_List, Dn_, alpha_, e_Integer] :=
  residueDivisorIdeal[K, B, G, Dn, Dn, alpha, e];
residueDivisorIdeal[K_Association, B_Association, G_List, Dn_, Da_, alpha_, e_Integer] := Module[
  {x = B["x"], Dp, gen, J},
  (* the value G/Dn' uses the derivative of the FULL squarefree denominator *)
  Dp = D[Dn, x];
  gen = MapIndexed[kc[K, #1 - If[First[#2] === 1, alpha Dp, 0]] &, G];
  J = idealFromGenerators[K, B, {kc[K, Da] afOne[B], gen}];
  If[e === 1, J,
    idealSum[K, B, <|"M" -> kc[K, Da] IdentityMatrix[B["m"]], "den" -> 1|>, idealPower[K, B, J, e]]]];

generalResidueNorm::usage = "generalResidueNorm[F, B, G, Dn, Z] is Norm(Z Dn' - G) as a polynomial in Z and B[\"x\"] (the determinant of the multiplication matrix of Z Dn' - G, G a coordinate list): at a root x0 of Dn its roots in Z are the values (G/Dn')(P) at the places P over x0.";
generalResidueNorm[F_Association, B_Association, G_List, Dn_, Z_Symbol] := Module[{x = B["x"], Dp, el},
  Dp = D[Dn, x];
  el = MapIndexed[#1 + If[First[#2] === 1, Z Dp, 0] &, -G];          (* Z D' - G *)
  Expand[Det[Table[afTensorProduct[B, afUnit[B, i], el], {i, 0, B["m"] - 1}]]]];

generalResiduePolynomial::usage = "generalResiduePolynomial[F, B, G, Dn, Z] is the monic squarefree polynomial over Q whose roots are the distinct nonzero values (G/Dn')(P) at the places over the roots of Dn: the squarefree part of Res_z(Norm(Z Dn' - G), Dn) ([T] eq. (7) p.58), zero roots removed; 1 when there is none.";
generalResiduePolynomial[F_Association, B_Association, G_List, Dn_, Z_Symbol] :=
  residueFromNorm[B, generalResidueNorm[F, B, G, Dn, Z], Dn, Z];

residueFromNorm::usage = "residueFromNorm[B, nrm, Dn, Z] is the residue polynomial from the norm nrm = Norm(Z Dn' - G) (see generalResiduePolynomial).";
residueFromNorm[B_Association, nrm_, Dn_, Z_Symbol] := Module[{x = B["x"], S, k, sf},
  S = Expand[Resultant[nrm, Dn, x]];
  If[S === 0, throwInternal["generalResidueResultantZero"]];
  k = Exponent[S, Z, Min];
  S = Expand[tragerTogether[S/Z^k]];
  If[Exponent[S, Z] <= 0, Return[1, Module]];
  sf = Times @@ (First /@ Select[tragerFactorList[S], !FreeQ[#[[1]], Z] &]);
  tragerMonic[sf, Z]];

residueSupport::usage = "residueSupport[K, B, nrm, Dn, alpha, Z] is D_alpha = gcd(Dn, Norm(alpha Dn' - G)) over K: the factor of Dn under the places where (G/Dn')(P) = alpha. Building delta_alpha over D_alpha instead of Dn keeps branch points that carry other (zero) values out of it, so the ramification exponent e is 1 whenever the places of alpha are unramified.";
residueSupport[K_Association, B_Association, nrm_, Dn_, alpha_, Z_Symbol] :=
  kMonic[K, kGCD[K, kc[K, Dn], kc[K, nrm /. Z -> alpha], B["x"]], B["x"]];


generalLogPart::usage = "generalLogPart[B, r] is the logarithmic part of the Hermite remainder r on the general record B: {F, {{c_j, u_j}, ...}} with r = Sum c_j du_j/u_j checked exactly (F the field of the residues). Throws a NonElementary certificate when the remainder is a nonzero holomorphic differential or the residual of a complete construction is nonzero, and, in positive genus, decides torsion by reduction modulo two good primes (TorsionGeneral.m): a residue divisor of infinite order is a NonElementary certificate.";
generalLogPart[B_Association, r_List] := Module[
  {F0 = baseField[], x = B["x"], m = B["m"], Dn, G, Z = Unique["Z"], t = Unique["t"], R, rf, K, qb,
   nrm, deltas, logs = {}, Ij, Nj, u, disc, mds, ctx},
  Dn = commonDenominator[r, x];
  G = kc[F0, Together[# Dn]] & /@ r;
  nrm = generalResidueNorm[F0, B, G, Dn, Z];
  R = residueFromNorm[B, nrm, Dn, Z];
  If[R === 1, throwNonElementary["the Hermite remainder is a nonzero holomorphic differential (no residues)"]];
  rf = residueField[R, Z, t];
  K = rf["F"];
  qb = qBasis[K, rf["roots"]];
  (* each delta_alpha over D_alpha, the part of Dn under the places of value
     alpha; ramification over D_alpha only when it meets the discriminant *)
  disc = curveDiscriminant[F0, B];
  deltas = Table[
    With[{Da = residueSupport[K, B, nrm, Dn, al, Z]},
      residueDivisorIdeal[K, B, G, Dn, Da, al,
        If[kDeg[K, kGCD[K, Da, kc[K, disc], x], x] <= 0, 1, m]]],
    {al, rf["roots"]}];
  (* the reductions mod two good primes, computed once, on demand: most
     residue divisors are principal outright (genus 0, or a principal one) *)
  mds = None;
  ctx = <|"B" -> B, "r" -> r, "Dn" -> Dn, "K" -> K, "roots" -> rf["roots"], "R" -> R, "Z" -> Z,
          "degs" -> (idealNormDegree[K, B, #] & /@ deltas)|>;
  Do[
    Ij = idealUnit[B];
    Do[If[qb["coeffs"][[i, j]] =!= 0,
         Ij = idealTimes[K, B, Ij, idealPower[K, B, deltas[[i]], qb["coeffs"][[i, j]]]]],
       {i, Length[deltas]}];
    Nj = 1; u = principalGenerator[K, B, Ij];
    If[B["genus"] === 0 && u === None, throwInternal["generalGenus0DivisorNotPrincipal"]];
    (* positive genus, not principal: the only possible order N from two good
       primes ([T] Ch 6 Sec 3, TorsionGeneral.m), then one exact test of N delta *)
    If[u === None,
      If[mds === None, mds = generalGoodPrimes[ctx, 2]];
      Nj = generalTorsionOrder[ctx, mds, qb["coeffs"][[All, j]]];
      If[Nj > 1, u = principalGenerator[K, B, idealPower[K, B, Ij, Nj]]];
      If[u === None,
        throwNonElementary["residue divisor of infinite order: N delta is not principal for the only possible order N",
          <|"N" -> Nj, "Primes" -> (#["p"] & /@ mds)|>]]];
    AppendTo[logs, {kc[K, qb["basis"][[j]]/Nj], u}],
    {j, Length[qb["basis"]]}];
  If[!afZeroQ[K, logSumResidual[K, B, r, logs]],
    throwNonElementary["the remainder minus the logarithmic part is a nonzero holomorphic differential"]];
  {K, logs}];

integrateGeneralCurve::usage = "integrateGeneralCurve[f, Fxy, y, x, method] integrates f(x, y) dx on the curve Fxy(x, y) = 0 (Fxy over Q, irreducible, of degree n >= 2 in y; f a rational function of x and y) by Trager's algorithm on the general curve. method is \"Trager\". It returns <|\"Algebraic\" -> v, \"Logs\" -> {{coef, arg}, ...}|>, the integral v + Sum coef Log[arg] as expressions in x and y, or throws NonElementary / Decline / Unimplemented / Internal failures.";
integrateGeneralCurve[f_, Fxy0_, y_Symbol, x_Symbol, method_String] := Module[
  {F = baseField[], Fxy = Expand[Fxy0], n, lc, Fm, yh = Unique["yh"], fm, k, a, z = Unique["z"], Yv = Unique["Yv"],
   g, B, fe, her, v, r, lp, K, logs, back, Y = Unique["Y"]},
  If[method =!= "Trager", throwUnimplemented["TragerGeneral:method", "general curves: only Method -> \"Trager\" so far"]];
  n = Exponent[Fxy, y];
  If[n < 2, throwInternal["generalCurveDegree"]];
  (* monic in y ([T] Ch 2): yh = lc(x) y, Fm = lc^(n-1) F(x, yh/lc) *)
  lc = Coefficient[Fxy, y, n];
  Fm = Expand[Together[lc^(n - 1) (Fxy /. y -> yh/lc)]];
  fm = Together[f /. y -> yh/lc];
  (* yh grows at most like x^k at infinity: deg a_j <= k (n - j) *)
  k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[Fm, yh, j], x]/(n - j)], {j, 0, n - 1}]]];
  a = generalShiftPoint[Fxy, y, x, Denominator[Together[f]]];
  (* x = a + 1/z, yh = Yv / z^k: g(z, Yv) = z^(n k) Fm(a + 1/z, Yv/z^k) is   *)
  (* monic in Yv (no monic-model blow-up at z = 0), and yh = Yv z^(-k) is   *)
  (* regular over z = infinity (x = a), where z^(-k j) Yv^j is a local       *)
  (* integral basis                                                         *)
  g = Expand[Together[z^(n k) (Fm /. {x -> a + 1/z, yh -> Yv/z^k})]];
  B = generalCurve[g, Yv, z, k];
  If[B["dimL1"] =!= 1,
    throwUnimplemented["TragerGeneral:constantField",
      "general curve not absolutely irreducible (constant field extension, [T] Ch 3)", <|"dimL1" -> B["dimL1"]|>]];
  (* f(x, y) dx = -f(a + 1/z, y) / z^2 dz *)
  fe = elementFromExpr[F, B, Together[-(fm /. {x -> a + 1/z, yh -> Yv/z^k})/z^2], Yv];
  her = hermiteReduce[B, fe];
  v = her["Algebraic"]; r = her["Remainder"];
  If[!differentialRegularAtInfinityQ[F, B, r],
    throwNonElementary["the Hermite remainder has a pole at infinity"]];
  logs = {};
  If[!afZeroQ[F, r],
    lp = generalLogPart[B, r];
    K = lp[[1]];
    logs = tragerLogExpressions[K, B, lp[[2]], Y]];
  (* back: Yv = z^k yh = z^k lc(x) y, z = 1/(x - a) *)
  back = {Y -> (x - a)^(-k) lc y, z -> 1/(x - a)};
  <|"Algebraic" -> Together[afToY[B, v, Yv] /. Yv -> Y /. back],
    "Logs" -> ({#[[1]], Together[#[[2]] /. back]} & /@ logs)|>];

generalAntiderivative::usage = "generalAntiderivative[res] is the expression v + Sum coef Log[arg] of an integrateGeneralCurve result.";
generalAntiderivative[res_Association] := res["Algebraic"] + Total[#[[1]] Log[#[[2]]] & /@ res["Logs"]];
