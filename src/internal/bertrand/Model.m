(* ::Package:: *)

(* ========================================================================== *)
(* Model.m -- the integrand on an odd-degree hyperelliptic model.             *)
(*                                                                            *)
(* Trager's canonicalForm writes the integrand as a0 + a1 Y, Y = q Sqrt[b]    *)
(* (q the denominator of b), Y^2 = G in Q[x].  With G = s^2 f, f squarefree,  *)
(* w = Y/s is an element of the function field with w^2 = f, and              *)
(*     integrand = A + B w,   A = a0,  B = a1 s.                              *)
(* A is integrated as a rational function; B w dx is the hyperelliptic part,  *)
(* odd under the involution w -> -w (which preserves elementary integrals,    *)
(* so the two parts are integrated separately).                               *)
(*                                                                            *)
(* deg f = 2g + 1: one place at infinity, Bertrand's setting.                 *)
(* deg f = 2g + 2: a root a of f goes to infinity, x = a + 1/t:               *)
(*     f(a + 1/t) = F(t)/t^(2g+2),  deg F = 2g + 1  (f(a) = 0),               *)
(*     w = W/t^(g+1), W^2 = F(t),   dx = -dt/t^2,                             *)
(*     B(x) w dx = -B(a + 1/t) t^(-g-3) W dt.                                 *)
(* a is a rational root when f has one; otherwise theta, a root of the        *)
(* lowest-degree irreducible factor of f, and the curve is over Q(theta).     *)
(* Back substitution: t = 1/(x - a), W = w (x - a)^(-g-1)... W = w t^(g+1).   *)
(* ========================================================================== *)

btModel::usage = "btModel[f, x] reads the integrand f as A + B w on y^2 = f0: <|\"A\" -> A, \"B\" -> B, \"f\" -> f0 (squarefree, deg >= 3), \"w\" -> the expression of w in the integrand's radical, \"g\" -> genus|>. Declines outside one square root of a rational function over Q, and for genus 0.";
btModel[f0_, x_Symbol] := Module[{cf, G, sq, c, odd, s, f, wexpr},
  (* outside one radical over Q(x) Trager's front end throws Incomplete or
     Unimplemented: for Bertrand that is simply out of scope (a decline), the
     verdict belongs to Trager / Bronstein *)
  cf = catchTrager[canonicalForm[f0, x]];
  If[tragerFailQ[cf], throwDecline["outside one square root over Q(x): " <> cf[[2]]]];
  If[cf["n"] === 1, throwDecline["no radical: not a hyperelliptic integrand"]];
  If[cf["n"] =!= 2, throwDecline["the radical is not a square root"]];
  G = Expand[cf["g"]];
  sq = FactorSquareFreeList[G];
  c = Times @@ (#[[1]]^#[[2]] & /@ Select[sq, FreeQ[#[[1]], x] &]);
  odd = Times @@ (#[[1]] & /@ Select[sq, !FreeQ[#[[1]], x] && OddQ[#[[2]]] &]);
  s = Times @@ (#[[1]]^Quotient[#[[2]], 2] & /@ Select[sq, !FreeQ[#[[1]], x] &]);
  f = Expand[c odd];
  If[btDeg[f, x] < 3, throwDecline["genus 0: the squarefree part of the radicand has degree < 3"]];
  wexpr = radicalExpression[cf]/s;
  btVerbose[1, "hyperelliptic model (Model.m): f0 = A + B w, w^2 = f squarefree", "f" -> f, "genus" -> btGenus[f, x],
    "deg f" -> btDeg[f, x], "w" -> wexpr, "A (rational part)" -> Together[cf["coeffs"][[1]]], "B" -> Together[cf["coeffs"][[2]] s]];
  <|"A" -> Together[cf["coeffs"][[1]]], "B" -> Together[cf["coeffs"][[2]] s],
    "f" -> f, "w" -> wexpr, "g" -> btGenus[f, x]|>];

btEvenRoot::usage = "btEvenRoot[f, x] chooses the root moved to infinity for an even-degree f: <|\"a\" -> a, \"mu\" -> None|> for a rational root a (the smallest), else <|\"a\" -> theta, \"mu\" -> q|> with q the monic lowest-degree irreducible factor of f (smallest leaf count first) and theta an explicit root of it (a radical for degree 2, else Root[q, 1]).";
btEvenRoot[f_, x_Symbol] := Module[{facs, lin, q, theta},
  facs = Select[First /@ FactorList[f], !FreeQ[#, x] &];
  lin = Select[facs, Exponent[#, x] === 1 &];
  If[lin =!= {},
    btVerbose[1, "even degree: a rational Weierstrass point moved to infinity (x = a + 1/t)",
      "a" -> Min[(-Coefficient[#, x, 0]/Coefficient[#, x, 1]) & /@ lin]];
    Return[<|"a" -> Min[(-Coefficient[#, x, 0]/Coefficient[#, x, 1]) & /@ lin], "mu" -> None|>, Module]];
  q = First[SortBy[facs, {Exponent[#, x], LeafCount[#]} &]];
  q = Expand[q/Coefficient[q, x, Exponent[q, x]]];
  theta = If[Exponent[q, x] === 2,
    With[{b1 = Coefficient[q, x, 1], b0 = Coefficient[q, x, 0]}, -b1/2 + Sqrt[b1^2/4 - b0]],
    Root[Function[Evaluate[q /. x -> #]], 1]];
  btVerbose[1, "even degree, no rational Weierstrass point: a root theta of mu over Q(theta) moved to infinity", "mu" -> q, "theta" -> theta];
  <|"a" -> theta, "mu" -> q|>];

btOddModel::usage = "btOddModel[B, f, x, a, t] is the integrand B w dx, w^2 = f of even degree 2g + 2 with f(a) = 0, on the odd model W^2 = F(t), x = a + 1/t: <|\"B\" -> -B(a + 1/t) t^(-g-3), \"f\" -> F(t), \"g\" -> g|> (deg F = 2g + 1). a may be a symbol standing for an algebraic root.";
btOddModel[B_, f_, x_Symbol, a_, t_Symbol] := Module[{d = Exponent[f, x], g, F},
  g = (d - 2)/2;
  F = Expand[Together[t^d (f /. x -> a + 1/t)]];
  btVerbose[1, "odd model W^2 = F(t), x = a + 1/t", "F(t)" -> F, "genus" -> g];
  <|"B" -> Together[-(B /. x -> a + 1/t) t^(-g - 3)], "f" -> F, "g" -> g|>];
