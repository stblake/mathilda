(* ========================================================================== *)
(* gunther/Hermite.m -- the setting and the Hermite step (paper Sections 2, 3, *)
(* 7 and 8; gunther.py polynomial_radicand, normalise, twist, genus2m2,         *)
(* hermite).                                                                   *)
(*                                                                            *)
(* Every routine works over the base field K0 of the integrand (Field.m) and   *)
(* keeps track of the radical: y is not a symbol of the user's but the         *)
(* expression Y with Y^n = r, built from the user's own Power[base, 1/n], so    *)
(* each rewrite f r^(-m/n) = f' r'^(-m'/n) is an identity of functions on every *)
(* branch and the answer needs no branch bookkeeping at the end.               *)
(* ========================================================================== *)

(* (P/Q)^(1/n) = (P Q^(n-1))^(1/n)/Q (Proposition 8.1): {f', r', Y'} with      *)
(* r' a polynomial, f rho^(-m/n) = f' Y'^(-m), Y'^n = r'.                      *)
polynomialRadicand[K_, f_, rho_, n_, m_, Y_] := Module[{t = Together[rho], P, Q},
  P = Numerator[t]; Q = Denominator[t];
  If[pConstQ[Q], Return[{f, kc[K, rho], Y}]];
  {Together[f Q^m], kc[K, P Q^(n - 1)], Q Y}];

(* Lemma 2.2 (gunther.py twist, with f carried): y_j = y^j, r_j = r^j and      *)
(* y^(-m) = y_j^(-m j') r^(m (j j' - 1)/n), j j' = 1 mod n.                    *)
twist[K_, f_, r_, n_, m_, j_, Y_] := Module[{jp = PowerMod[j, -1, n]},
  {Together[f r^(m (j jp - 1)/n)], kc[K, r^j], m jp, Y^j}];

(* Section 2: r = h^n r2 with r2 n-th-power-free, 0 < m2 < n:                  *)
(* {f', r2, m2, Y/h} with f y^(-m) = f' (Y/h)^(-m2).                           *)
normalise[K_, f0_, r_, n_, m_, Y_] := Module[{c, fl, h = 1, r2, f = f0, k, m2},
  {c, fl} = pSqfList[K, r];
  r2 = c;
  Do[h = h fe[[1]]^Quotient[fe[[2]], n]; r2 = r2 fe[[1]]^Mod[fe[[2]], n], {fe, fl}];
  r2 = kc[K, r2]; h = kc[K, h];
  f = Together[f h^(-m)];
  k = Quotient[m, n]; m2 = m - k n;
  f = Together[f r2^(-k)];
  If[m2 == 0 || pConstQ[r2], gDecline["the integrand is rational"]];
  If[GCD[m2, n] != 1, gDecline["gcd(m, n) > 1: pass to the quotient curve first"]];
  {f, r2, m2, Y/h}];

(* 2 genus - 2 of y^n = r (Riemann-Hurwitz, equation (2.1)) *)
genus2m2[K_, r_, n_] := Module[{v = -2 n + (n - GCD[n, pDeg[r]])},
  Do[v += pDeg[fe[[1]]] (n - GCD[n, fe[[2]]]), {fe, pSqfList[K, r][[2]]}];
  v];

(* ---- the Hermite step (Section 3, Proposition 3.1; Proposition 7.1 for     *)
(* second -> True) ------------------------------------------------------------ *)
(* G with f y^-m dx - d(G y^-m) having only simple poles, none at the branch   *)
(* places: f1 = f - G' + (m/n) G r'/r has a squarefree denominator prime to r, *)
(* vanishes to order ceil(m e_i/n - 1 + gcd(n, e_i)/n) at the roots of r_i and  *)
(* has at most the allowed pole at infinity.  The conditions are linear in the  *)
(* coefficients of G = H/D and of the numerator P1 of f1 = rho P1/qs: one      *)
(* linear system, solved once.  Inconsistent: gNo (not Guenther-integrable of   *)
(* this type).  Returns {G, f1} (second: {G, f1, b}, f = ... + b x + f1).        *)
hermite[K_, f_, r_, n_, m_, second_ : False] := Module[
  {x = xVar[], t, p, q, R, qf, Dd = 1, qrad = 1, rf, radr = 1, rho = 1, o, qs, s, hb, g, Sinf, dP,
   Dc0, c1, c2, E0, Eh, Ec, Eb, cols, rhs, nv, sol, G, f1, Hp, P1, dD, dr, b2 = 0, len},
  t = Together[f];
  p = kc[K, Numerator[t]]; q = kc[K, Denominator[t]];
  R = pDeg[r];
  qf = pSqfList[K, q][[2]];
  Do[Dd = Dd fe[[1]]^(fe[[2]] - 1); qrad = qrad fe[[1]], {fe, qf}];
  Dd = kc[K, Dd]; qrad = kc[K, qrad];
  rf = pSqfList[K, r][[2]];
  Do[o = Ceiling[m fe[[2]]/n - 1 + GCD[n, fe[[2]]]/n];
     rho = rho fe[[1]]^o; radr = radr fe[[1]], {fe, rf}];
  rho = kc[K, rho]; radr = kc[K, radr];
  qs = pQuo[K, qrad, pGCD[K, qrad, radr]];
  s = pDeg[p] - pDeg[q];
  hb = pDeg[Dd] + Max[s + 1, Quotient[m R, n] + If[TrueQ[second], 1, 0], 0];
  g = GCD[n, R];
  Sinf = If[Mod[R, n] == 0, Quotient[m R, n] - 1, Floor[(m R - n - g)/n]];
  dP = Sinf + pDeg[qs] - pDeg[rho];
  Dc0 = pLCM[K, pLCM[K, q, kc[K, Dd^2]], kc[K, Dd r]];
  c1 = pQuo[K, Dc0, kc[K, Dd^2]];
  c2 = pQuo[K, Dc0, kc[K, Dd r]];
  dD = pDiff[K, Dd]; dr = pDiff[K, r];
  (* eq = (E0 + Sum h_k Eh_k - b Eb) qs - Dc0 rho Sum c_k x^k *)
  E0 = kc[K, p pQuo[K, Dc0, q] qs];
  Eh = Table[kc[K, (-(k x^(k - 1) Dd - x^k dD) c1 + (m/n) x^k dr c2) qs], {k, 0, hb}];
  Ec = If[dP >= 0, Table[kc[K, -Dc0 rho x^k], {k, 0, dP}], {}];
  Eb = If[TrueQ[second], {kc[K, -x Dc0 qs]}, {}];
  cols = Join[Eh, Ec, Eb];
  nv = Length[cols];
  len = 1 + Max[pDeg /@ Select[Append[cols, E0], # =!= 0 &]];
  If[len < 1, len = 1];
  sol = linearSolve[K, Transpose[coeffVec[#, len] & /@ cols], -coeffVec[E0, len]];
  If[sol === $Failed, gNo["Hermite obstruction: no G makes all poles simple"]];
  Hp = Sum[sol[[k + 1]] x^k, {k, 0, hb}];
  G = Together[Hp/Dd];
  P1 = If[dP >= 0, Sum[sol[[hb + 2 + k]] x^k, {k, 0, dP}], 0];
  f1 = If[dP >= 0, Together[rho P1/qs], 0];
  If[TrueQ[second], b2 = sol[[nv]]; {G, f1, b2}, {G, f1}]];

coeffVec[a_, len_] := Module[{c = If[a === 0, {}, CoefficientList[a, xVar[]]]},
  PadRight[c, len]];

(* ---- linear algebra over K0: one particular solution (free unknowns 0), or *)
(* $Failed when inconsistent.  Over Q and Q(params) the core's RowReduce;      *)
(* over a number field Gauss-Jordan with the field's normal form.              *)
linearSolve[K_, A_, b_] := Module[{M, rr, nc = Length[First[A]], piv, sol},
  If[A === {} || nc == 0, Return[If[AllTrue[b, # === 0 &], {}, $Failed]]];
  M = MapThread[Append, {A, b}];
  rr = If[kind[K] === "NF", rowReduceK[K, M], RowReduce[M]];
  If[kind[K] === "P", rr = Map[Together, rr, {2}]];
  sol = ConstantArray[0, nc];
  Do[piv = FirstPosition[row, e_ /; e =!= 0, None, {1}, Heads -> False];
     If[piv === None, Continue[]];
     piv = piv[[1]];
     If[piv == nc + 1, Return[$Failed, Module]];
     sol[[piv]] = row[[nc + 1]],
     {row, rr}];
  sol];

rowReduceK[K_, A0_] := Module[{A = Map[kc[K, #] &, A0, {2}], m, nc, row = 1, piv, inv, f},
  m = Length[A]; nc = Length[First[A]];
  Do[
    If[row > m, Break[]];
    piv = SelectFirst[Range[row, m], A[[#, col]] =!= 0 &, 0];
    If[piv =!= 0,
      If[piv =!= row, A[[{row, piv}]] = A[[{piv, row}]]];
      inv = kInv[K, A[[row, col]]];
      A[[row]] = kc[K, # inv] & /@ A[[row]];
      Do[If[i =!= row && A[[i, col]] =!= 0,
           f = A[[i, col]];
           A[[i]] = MapThread[kc[K, #1 - f #2] &, {A[[i]], A[[row]]}]], {i, m}];
      row++],
    {col, nc}];
  A];
