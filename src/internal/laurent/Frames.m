(* ========================================================================== *)
(* laurent/Frames.m -- Moebius frames (paper Section 7).                      *)
(*                                                                            *)
(* A Laurent reduction in the frame z = Z(x) is one of the integrand written   *)
(* in z: x = M(z) = (a z + b)/(c z + d), lambda = (c z + d)^ceil(R/m),         *)
(*   rhat = lambda^m r(M(z)),  fhat = lambda^(-n) f(M(z)) M'(z),                *)
(*   yhat = lambda y    (an identity of functions, so yhat is carried in x as   *)
(*                       lambda(Z(x)) Y with the user's radical Y).            *)
(* By Lemma 7.1 every visible pole of u lies in Sigma = {0, oo} and the        *)
(* rational roots of r, num f, den f; at most five finite centres are used,   *)
(* as in the reference implementation.                                         *)
(* ========================================================================== *)

$maxCentres = 5;

(* the roots in K of p: the linear factors of p over K *)
linearRoots[p_, x_] := If[FreeQ[p, x], {},
  Sort[Union[Together[-Coefficient[#[[1]], x, 0]/Coefficient[#[[1]], x, 1]] & /@
    Select[FactorList[p], !FreeQ[#[[1]], x] && Exponent[#[[1]], x] == 1 &]]]];

(* the finite centres: 0, then the roots of r, num f, den f, at most $maxCentres *)
centres[f_, r_, x_] := Module[{cs = {0}},
  Do[Do[If[!MemberQ[cs, c], AppendTo[cs, c]], {c, linearRoots[Expand[p], x]}],
     {p, {r, Numerator[Together[f]], Denominator[Together[f]]}}];
  Take[cs, Min[Length[cs], $maxCentres]]];

(* {label, {a, b, c, d}, shapes}: x = (a z + b)/(c z + d), shapes allowed in it *)
(* (P: the polynomial substitution in z; L: poles at z = 0 and z = oo).  Every  *)
(* tight reduction with poles in Sigma is in exactly one of these.              *)
frameList[f_, r_, x_] := Module[{cs = centres[f, r, x], fr},
  fr = {{"x", {1, 0, 0, 1}, "PL"}, {"1/x", {0, 1, 1, 0}, "P"}};
  Do[AppendTo[fr, {"x - (" <> ToString[c, InputForm] <> ")", {1, c, 0, 1}, "L"}];
     AppendTo[fr, {"1/(x - (" <> ToString[c, InputForm] <> "))", {c, 1, 1, 0}, "P"}], {c, Rest[cs]}];
  Do[AppendTo[fr, {"(x - (" <> ToString[cs[[i]], InputForm] <> "))/(x - (" <> ToString[cs[[j]], InputForm] <> "))",
                   {cs[[j]], -cs[[i]], 1, -1}, "L"}],
     {i, 1, Length[cs]}, {j, i + 1, Length[cs]}];
  fr];

(* {fhat, rhat, Z(x), lambda(Z(x))} for the frame x = (a z + b)/(c z + d) *)
transform[f_, r_, n_, m_, {a_, b_, c_, d_}, x_] := Module[{M, R = Exponent[r, x], lam, fh, rh, Zx},
  If[{a, b, c, d} === {1, 0, 0, 1},
    Return[{Together[f /. x -> z], Expand[r /. x -> z], x, 1}, Module]];
  M = (a z + b)/(c z + d);
  lam = If[c =!= 0, (c z + d)^Ceiling[R/m], 1];
  fh = Together[(f /. x -> M) D[M, z] lam^(-n)];
  rh = Expand[Together[(r /. x -> M) lam^m]];
  Zx = Together[(d x - b)/(-c x + a)];
  {fh, rh, Zx, Together[lam /. z -> Zx]}];
