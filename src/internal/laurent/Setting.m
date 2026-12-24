(* ========================================================================== *)
(* laurent/Setting.m -- the setting of the Laurent method (paper Section 2):  *)
(* the integrand as a sum of eigencomponents c_j y^j, and each component       *)
(* normalised to f r^(n/m) with r an m-th-power-free polynomial.               *)
(*                                                                            *)
(* The radical is never a symbol of the user's: it is carried as an           *)
(* expression Y in the user's own Power[base, 1/k], with Y^m = r, so every     *)
(* rewrite f r^(n/m) = f' r'^(n'/m') is an identity of functions on every      *)
(* branch, and the antiderivative needs no branch bookkeeping at the end (the  *)
(* convention of gunther/Hermite.m).                                           *)
(* ========================================================================== *)

radicalsOf[e_, x_] := Union[Cases[{e}, Power[b_, q_Rational] /; !FreeQ[b, x], {0, Infinity}]];

ratFunQ[e_, vs_List] := FreeQ[e, Alternatives @@ vs] || MemberQ[vs, e] ||
  MatchQ[e, (Plus | Times)[__]] && AllTrue[List @@ e, ratFunQ[#, vs] &] ||
  MatchQ[e, Power[_, _Integer]] && ratFunQ[e[[1]], vs];

(* {k, base, {c_0, ..., c_(k-1)}}: f = Sum c_j Y^j, Y = base^(1/k), c_j in K(x). *)
(* The substitution Power[b, q] -> ys^(q k) is exact for the principal branch:  *)
(* b^(p/q) = (b^(1/k))^(p k/q) when q | k.                                     *)
splitIntegrand[f_, x_] := Module[{rads, k, b, E1, t, num, den, rho, e, cs},
  rads = radicalsOf[f, x];
  If[rads === {}, lDecline["no radical of the variable"]];
  k = LCM @@ (Denominator[#[[2]]] & /@ rads);
  b = rads[[1, 1]];
  If[!AllTrue[rads, Together[#[[1]] - b] === 0 &], lDecline["more than one radicand"]];
  rho = Together[b];
  If[!ratFunQ[rho, {x}], lDecline["the radicand is not a rational function"]];
  E1 = f /. Power[bb_, q_Rational] /; !FreeQ[bb, x] :> ys^(q k);
  If[!ratFunQ[E1, {x, ys}], lDecline["the integrand is not in K(x, R^(1/k))"]];
  t = Together[E1];
  num = Numerator[t]; den = Denominator[t];
  Which[
    FreeQ[den, ys], Null,
    PolynomialQ[den, ys] && Count[CoefficientList[den, ys], c_ /; c =!= 0] == 1,
      e = Exponent[den, ys];
      num = num ys^(k Ceiling[e/k] - e)/rho^Ceiling[e/k];
      den = Coefficient[den, ys, e],
    True,
      With[{g = PolynomialExtendedGCD[den, ys^k - rho, ys]},
        If[Together[g[[1]] - 1] =!= 0, lDecline["the denominator is not invertible"]];
        num = num g[[2, 1]]; den = 1]];
  cs = CoefficientList[PolynomialRemainder[Expand[Together[num]], ys^k - rho, ys], ys];
  cs = Together[#/den] & /@ PadRight[cs, k];
  {k, b, cs}];

(* ---- one eigencomponent c y^j, y = b^(1/k) ------------------------------- *)
(* Returns an Association                                                     *)
(*   "f", "r", "n", "m", "Y", "const"  -- c y^j = const f Y^n, Y^m = r,        *)
(*                                        r m-th-power free, gcd(n, m) = 1;   *)
(*   "given"                           -- None, or the same data for the       *)
(*                                        radicand as given (Remark 2.4).     *)
(* or Missing["rational"] when the component is a rational function.          *)
normaliseComponent[c_, j_Integer, k_Integer, b_, x_] := Module[
  {g = GCD[j, k], m, n, Y, t, P, Qd, f, r, Yr, sq, c0, h = 1, r2, mus, gg, d, s, al, be, kap = 1, given = None},
  m = k/g; n = j/g;
  Y = Power[b, 1/k]^g;                       (* Y^m = b *)
  If[m == 1, Return[Missing["rational"], Module]];
  t = Together[b]; P = Numerator[t]; Qd = Denominator[t];
  (* a rational radicand: (P/Q)^(1/m) = (P Q^(m-1))^(1/m)/Q (Section 2) *)
  If[FreeQ[Qd, x],
    f = c; r = Expand[t]; Yr = Y,
    f = Together[c/Qd^n]; r = Expand[P Qd^(m - 1)]; Yr = Qd Y];
  (* m-th powers of factors into f: r = c0 h^m r2 *)
  sq = FactorSquareFreeList[r];
  c0 = Times @@ (#[[1]]^#[[2]] & /@ Select[sq, FreeQ[#[[1]], x] &]);
  sq = Select[sq, !FreeQ[#[[1]], x] &];
  Do[h = h fe[[1]]^Quotient[fe[[2]], m], {fe, sq}];
  mus = Select[Mod[#[[2]], m] & /@ sq, # > 0 &];
  If[mus === {}, Return[Missing["rational"], Module]];
  r2 = c0 Times @@ (#[[1]]^Mod[#[[2]], m] & /@ sq);
  gg = GCD @@ mus;
  If[gg > 1,
    (* r2 = c0 s^gg: the curve y^m = r2 is a quotient one.  With gcd(gg, m) =   *)
    (* 1 and al gg + be m = 1, V = Y2^al s^be c0^(-al/m) has V^m = s and       *)
    (* Y2 = c0^(1/m) V^gg identically.  gcd(gg, m) > 1: reducible, decline.    *)
    d = GCD[gg, m];
    If[d > 1, lDecline["the curve y^m = r is reducible"]];
    s = Expand[Times @@ (#[[1]]^(Mod[#[[2]], m]/gg) & /@ sq)];
    {al, be} = ExtendedGCD[gg, m][[2]];
    With[{Y2 = Yr/h},
      Return[<|"f" -> Together[f h^n], "r" -> s, "n" -> n gg, "m" -> m,
               "Y" -> Y2^al s^be c0^(-al/m), "const" -> c0^(n/m), "given" -> None|>, Module]]];
  (* the exponent: n or n - m (f r^(n/m) = (f r) r^((n-m)/m)), whichever     *)
  (* gives the smaller f; the reduction is the same, only A changes by Q(u).   *)
  f = Together[f h^n]; r2 = Expand[r2];
  With[{f2 = Together[f r2]},
    If[degSum[f2, x] < degSum[f, x], f = f2; n = n - m]];
  If[!FreeQ[h, x], given = <|"f" -> Together[f/h^n], "r" -> r, "n" -> n, "m" -> m, "Y" -> Yr, "const" -> 1|>];
  <|"f" -> f, "r" -> r2, "n" -> n, "m" -> m, "Y" -> Together[Yr/h], "const" -> 1, "given" -> given|>];

degSum[f_, x_] := Exponent[Numerator[f], x] + Exponent[Denominator[f], x];
