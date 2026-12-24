(* ========================================================================== *)
(* laurent/Finish.m -- the reduced integral (paper Section 6).                *)
(*                                                                            *)
(* By Lemma 2.2 the integral is Integral A(u) v^n du on v^m = Q(u), with u and  *)
(* v = Y/z^w rational in x and the user's radical.  Proposition 6.1:           *)
(*   (a) Q = u:               u = v^m, a rational integral in v;               *)
(*   (b) m = 2, Q = c(u^2 - delta): one of the three Euler substitutions;      *)
(*   (c) m >= 3, Q = c(u^2 - delta): the odd part u B(u^2) of A integrates     *)
(*       through u^2 = delta + v^m/c; the even part is returned as the         *)
(*       residual integrand, the normal form (6.1), mapped back to x.           *)
(* The rational integrals are Bronstein's (no cascade).                        *)
(* ========================================================================== *)

(* an antiderivative in tt of a rational function of tt, or a Throw to the      *)
(* driver's "LaurentSkip" (the next reduction is tried, as in the reference)    *)
ratIntegrate[rho0_] := Module[{rho = Together[rho0], F},
  If[rho === 0, Return[0, Module]];
  F = Quiet[Integrate[rho, tt, Method -> "BronsteinRational"]];
  If[!FreeQ[F, Integrate | Inactive | $Failed], F = Quiet[Integrate[rho, tt]]];
  If[!FreeQ[F, Integrate | Inactive | $Failed],
    lVerbose[1, "rational integral failed", "integrand" -> rho];
    Throw[$Failed, "LaurentSkip"]];
  F];

(* an even polynomial p(uu) as the polynomial P(tt) with p(uu) = P(uu^2) *)
evenToT[p_] := Expand[p /. uu -> Sqrt[tt]];

(* {F, residual}: F an antiderivative in x of the part reduced to a rational   *)
(* integral, residual the integrand (in x) of the even part (0 when none).      *)
(* uX, vX are u and v as functions of x and the user's radical, vX = Y vr     *)
(* with vr rational: the residual is written as a rational function times Y^n. *)
finishRed[A_, Q_, q_, n_, m_, uX_, vX_, Y_, vr_, x_] := Module[
  {c2, delta, sc, rho, s, uT, vT, t, F, Aodd, Aev, num, den, B, res},
  If[q == 1,
    F = ratIntegrate[(A /. uu -> tt^m) tt^n m tt^(m - 1)];
    Return[{F /. tt -> vX, 0}, Module]];
  c2 = Coefficient[Q, uu, 2]; delta = kc[-Coefficient[Q, uu, 0]/c2];
  If[m == 2,
    sc = ratSqrt[c2];
    Which[
      sc === None && ratSqrt[delta] =!= None,
        (* t = v/(u - sqrt(delta)) *)
        rho = ratSqrt[delta];
        uT = rho (tt^2 + c2)/(tt^2 - c2); vT = 2 rho c2 tt/(tt^2 - c2); t = vX/(uX - rho);
        F = ratIntegrate[(A /. uu -> uT) vT^n D[uT, tt]],
      sc === None && ratSqrt[-c2 delta] =!= None,
        (* t = (v - sqrt(-c delta))/u *)
        s = ratSqrt[-c2 delta];
        uT = 2 tt s/(c2 - tt^2); vT = s (c2 + tt^2)/(c2 - tt^2); t = (vX - s)/uX;
        F = ratIntegrate[(A /. uu -> uT) vT^n D[uT, tt]],
      True,
        (* t = u + v/sqrt(c): the integrand is sqrt(c)^n times a rational function over K *)
        If[sc === None, sc = Sqrt[c2]];
        uT = (tt^2 + delta)/(2 tt); vT = (tt^2 - delta)/(2 tt); t = uX + vX/sc;
        F = sc^n ratIntegrate[(A /. uu -> uT) vT^n D[uT, tt]]];
    Return[{F /. tt -> Together[t], 0}, Module]];
  (* m >= 3: the target curve v^m = c(u^2 - delta) has genus floor((m-1)/2) *)
  Aodd = Together[(A - (A /. uu -> -uu))/2];
  Aev = Together[(A + (A /. uu -> -uu))/2];
  F = 0;
  If[Aodd =!= 0,
    (* Aodd = u B(u^2): numerator and denominator of Aodd/u are even in u *)
    num = Expand[Numerator[Together[Aodd/uu]]]; den = Expand[Denominator[Together[Aodd/uu]]];
    B = (evenToT[num]/evenToT[den]) /. tt -> tt^m/c2 + delta;
    F = ratIntegrate[B/2 tt^n m tt^(m - 1)/c2] /. tt -> vX];
  res = If[Aev === 0, 0, Together[(Aev /. uu -> uX) vr^n D[uX, x]] Y^n];
  {F, res}];
