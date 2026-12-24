(* ========================================================================== *)
(* laurent/Degrees.m -- the lower and upper degrees (paper Section 3).        *)
(*                                                                            *)
(* For a tight reduction of shape (L) and type (k, l), the orders o_0, o_oo   *)
(* of the integrand at 0 and oo satisfy (o_0 + 1) : (o_oo + 1) = k : l         *)
(* (Theorem 3.1), and when both are -1 the same ratio is given by two          *)
(* residues (equation (3.3)).  Everything here is integer and rational-number  *)
(* arithmetic on degrees and coefficients: no polynomial work is done before   *)
(* these cheap rejections.  All polynomials are in the frame variable z.       *)
(* ========================================================================== *)

(* lowest exponent of a non-zero polynomial in z *)
lowDeg[p_] := Module[{cl = CoefficientList[p, z], i = 1},
  While[i < Length[cl] && cl[[i]] === 0, i++];
  i - 1];

(* the data of an integrand f r^(n/m) dz that every shape needs, computed once *)
orders[f_, r_, n_, m_] := Module[{fn = Expand[Numerator[f]], fd = Expand[Denominator[f]], R, e0},
  R = Exponent[r, z]; e0 = lowDeg[r];
  <|"fn" -> fn, "fd" -> fd, "R" -> R, "e0" -> e0,
    "o0" -> lowDeg[fn] - lowDeg[fd] + n e0/m,                     (* equation (2.1) *)
    "oi" -> -(Exponent[fn, z] - Exponent[fd, z]) - n R/m - 2|>];

(* a positive rational square root of a rational number, or None *)
ratSqrt[e_] := Module[{s},
  If[!MatchQ[e, _Integer | _Rational] || e <= 0, Return[None, Module]];
  s = Sqrt[e];
  If[MatchQ[s, _Integer | _Rational], s, None]];

(* Theorem 3.1: the type (k, l), k, l >= 1, of a shape-(L) reduction with      *)
(* deg Q = q forced by the integrand, or None.                                 *)
degreesL[f_, r_, n_, m_, q_, o_] := Module[{R = o["R"], e0 = o["e0"], D, o0 = o["o0"], oi = o["oi"], tot, k, c0, ci, s},
  If[Mod[R - e0, q] != 0, Return[None, Module]];
  D = (R - e0)/q;
  If[D < 2, Return[None, Module]];
  tot = o0 + oi + 2;
  If[tot =!= 0,
    k = D (o0 + 1)/tot;
    (* deg_u A = theta - 1 - q n/m must be an integer, theta = -tot/D *)
    If[!IntegerQ[-tot/D - q n/m], Return[None, Module]],
    (* tot = 0: o_0 = o_oo = -1, m = q = 2, and (k/l)^2 = lambda_0/lambda_oo  *)
    If[o0 =!= -1 || m != 2 || q != 2, Return[None, Module]];
    c0 = Together[z f] /. z -> 0;      (* cancel z first: f may come with an expanded denominator *)
    ci = Coefficient[o["fn"], z, Exponent[o["fn"], z]]/Coefficient[o["fd"], z, Exponent[o["fd"], z]];
    s = ratSqrt[Together[c0^2 (r /. z -> 0)^n/(ci^2 Coefficient[r, z, R]^n)]];
    If[s === None, Return[None, Module]];
    k = D s/(1 + s)];
  If[!IntegerQ[k] || k < 1 || k > D - 1 || Mod[q k + e0, m] != 0, Return[None, Module]];
  {k, D - k}];

(* Lemma 2.3 / Algorithm L step 2(a): is a shape-(P) reduction (polynomial     *)
(* u, r = Q(u)) with deg Q = q allowed by the orders?  Theorem 3.1: o_oo + 1   *)
(* = -D theta, D = R/q, and deg_u A = theta - 1 - q n/m is an integer.         *)
shapePQ[n_, m_, q_, o_] := Module[{R = o["R"]},
  Mod[R, q] == 0 && R/q >= 2 && IntegerQ[-(o["oi"] + 1)/(R/q) - q n/m]];
