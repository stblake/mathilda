(* ========================================================================== *)
(* GeneralisedGunther -- Guenther's method as an algorithm: Integral f r^(-m/n) *)
(* dx by pullback from the projective line.  Integrate's Method ->              *)
(* "GeneralisedGunther".                                                        *)
(*                                                                            *)
(* A port of the sympy reference implementation gunther.py that accompanies    *)
(* S. Blake, "Guenther's Method as an Algorithm: Integrating Superelliptic     *)
(* Differentials by Pullback from the Projective Line" (2026).  One file per    *)
(* section of the paper (docs/notes/GUNTHER_PLAN.md has the full map):          *)
(*                                                                            *)
(*   gunther/Field.m    polynomial arithmetic over Q, Q(params), Q[t]/(mu) and  *)
(*                      GF(p) through the FLINT kernels                         *)
(*   gunther/Hermite.m  Sections 2, 3, 8: rational radicands, normalisation,    *)
(*                      types, genus, the Hermite step                          *)
(*   gunther/Pade.m     Sections 4, 5: residues, fibre candidates, the Newton   *)
(*                      lift and the Pade (extended Euclid) reconstruction      *)
(*   gunther/Order.m    Section 6: the integer N (Riemann-Hurwitz for n >= 3,   *)
(*                      the order mod p for n = 2)                              *)
(*   gunther/Driver.m   Section 6 (Algorithm G) and Section 7 (genus one)       *)
(*   gunther/Answer.m   the antiderivative as RootSums, the Moebius step undone *)
(*   (this file)        the front end, verification, presentation, public API   *)
(*                                                                            *)
(* Design:                                                                     *)
(*   * no nonlinear system: the substitution u = A/(B y) is reconstructed by     *)
(*     a Newton lift and one extended Euclidean scheme (Theorem 5.1);           *)
(*   * the radical is carried as an expression in the user's own Power[base,   *)
(*     1/n] through every rewrite (rational radicand, type twist,               *)
(*     normalisation), so the answer is an identity on every branch;           *)
(*   * every answer is verified exactly, PossibleZeroQ[D[F, x] - f], before it  *)
(*     leaves the package; then presented by the shared pipeline of the         *)
(*     radical engine (Trager`Private`presentable -> RootSumPresent`), each     *)
(*     rewrite verified again;                                                 *)
(*   * failure to find a pullback is a decline ($Failed), never a claim of non-  *)
(*     elementarity: the paper decides Guenther-integrability (Definition 2.1),  *)
(*     a proper subclass of the elementary integrals.                          *)
(* ========================================================================== *)

BeginPackage["GeneralisedGunther`", {"Mathilda`"}];

GuntherIntegrate::usage = "GuntherIntegrate[f, x] integrates f in K(x, R^(1/n)) (one radicand R, a polynomial or rational function of x over Q, Q(params) or Q(theta)) as a reduced sum of Guenther pullbacks u = A/(B y^j), y^n = R, by Algorithm G of Blake's Guenther paper: Hermite step, residues, the Pade reconstruction of u and the integer N (Riemann-Hurwitz for n >= 3, the order modulo good primes for n = 2). It returns an antiderivative verified exactly (PossibleZeroQ[D[F, x] - f]) or $Failed when it declines (out of shape, not a reduced sum of pullbacks, or unverified). A decline never asserts non-elementarity.";

GuntherReduce::usage = "GuntherReduce[f, r, n, m, x] runs Algorithm G on f r^(-m/n) (r a polynomial or rational function, gcd(m, n) = 1) and returns an Association: \"Status\" (\"pullback\" or \"no\"), \"Reason\", \"G\" (the Hermite part, Integral = G y^-m + ...), \"Fibres\" (one Association per fibre: \"g\" = A/B, \"beta\", \"b\", \"N\", \"d\" = deg u, \"Z\", \"MinimalPolynomial\"), \"Mobius\", \"Certified\", \"j\", \"r\", \"m\" (the normalised radicand and exponent) and \"Antiderivative\" in the user's radical R^(1/n).";

GuntherElliptic::usage = "GuntherElliptic[f, r, x] integrates f/Sqrt[r], r a squarefree cubic over Q (genus one), by Section 7 of the Guenther paper: logarithms for the torsion fibres, Carlson's CarlsonRF for a first-kind part, and an Inactive[Integrate] term for the second- and third-kind parts (the core has no R_D or R_J). Every elementary integrand comes back with no special function. The result is verified (the derivative of the closed part plus the integrand of the inactive part equals f/Sqrt[r]); $Failed otherwise.";

GuntherPresent::usage = "GuntherPresent[f, F, x] is the verified antiderivative F of f presented by the radical engine's pipeline (Trager`Private`presentable: real form, collected logarithms, small RootSums as real ArcTan / ArcTanh / Log terms, ArcTan jumps repaired), each rewrite verified again; F when none is better.";

GuntherVerify::usage = "GuntherVerify[f, F, x] is True when PossibleZeroQ[D[F, x] - f] (x complex), the exact check every GeneralisedGunther answer passes before it is returned.";

$GuntherDebug::usage = "$GuntherDebug (default False) set to True makes GeneralisedGunther print its stages and their wall time to stderr.";

$GuntherDebug = False;

Begin["`Private`"];

LoadModule["gunther/Field.m"];
LoadModule["gunther/Hermite.m"];
LoadModule["gunther/Pade.m"];
LoadModule["gunther/Order.m"];
LoadModule["gunther/Driver.m"];
LoadModule["gunther/Answer.m"];

(* ---- failure protocol ---------------------------------------------------- *)
(* gNo: not a reduced sum of Guenther pullbacks of this type (a verdict of the *)
(* class only); gDecline: out of scope; gInternal: an invariant failed (a bug).  *)
gNo[reason_String] := Throw[gFail["No", reason], "GuntherNo"];
gDecline[reason_String] := Throw[gFail["Decline", reason], "GuntherNo"];
gInternal[reason_String] := Throw[gFail["Internal", reason], "GuntherNo"];

SetAttributes[memo, HoldRest];
memo[key_, e_] := If[KeyExistsQ[$gMemo, key], $gMemo[key], With[{v = e}, $gMemo[key] = v; v]];
$gMemo = <||>;

SetAttributes[stage, HoldRest];
stage[label_String, e_] := If[TrueQ[GeneralisedGunther`$GuntherDebug],
  Module[{tt, v},
    {tt, v} = AbsoluteTiming[e];
    WriteString["stderr", "GeneralisedGunther: ", label, " ", ToString[NumberForm[tt, {6, 3}]], " s\n"];
    v],
  e];

(* ---- the base field K0 of the integrand ----------------------------------- *)
(* {K0, rules into K0's generator, the generator's value}.  Parameters: Q(params). *)
(* Constants: a single radical of a rational (Q(c^(1/k))) or I (Q(i)), with no *)
(* parameters; anything else declines.                                          *)
paramsOf[e_, x_] := Sort[DeleteDuplicates[Cases[{e}, s_Symbol /; s =!= x && Context[s] =!= "System`" &&
    !StringStartsQ[Context[s], "GeneralisedGunther`"], {0, Infinity}]]];

baseField[e_, x_] := Module[{ps = paramsOf[e, x], rads, bs, k, mu},
  rads = Union[Cases[{e}, Power[b : (_Integer | _Rational), q_Rational] :> {b, Denominator[q]}, {0, Infinity}]];
  If[ps =!= {},
    If[rads =!= {} || !FreeQ[e, Complex], gDecline["parameters and algebraic constants together"]];
    Return[{fP[ps], {}, None}, Module]];
  If[rads === {} && FreeQ[e, Complex], Return[{fQ[], {}, None}, Module]];
  If[rads === {},
    Return[{fNF[gth, gth^2 + 1], {Complex[a_, b_] :> a + b gth}, I}, Module]];
  bs = Union[rads[[All, 1]]];
  If[Length[bs] > 1 || !FreeQ[e, Complex], gDecline["more than one algebraic constant"]];
  k = LCM @@ rads[[All, 2]];
  mu = gth^k - bs[[1]];
  If[Length[Select[FactorList[Numerator[Together[mu]]], !FreeQ[#, gth] &]] != 1 ||
     Select[FactorList[Numerator[Together[mu]]], !FreeQ[#, gth] &][[1, 2]] != 1,
    gDecline["a reducible radical constant"]];
  {fNF[gth, mu], {Power[bs[[1]], q_Rational] :> gth^(q k)}, bs[[1]]^(1/k)}];

(* ---- the front end: K(x, R^(1/n)) as a sum of eigencomponents ------------- *)
radicalsOf[e_, x_] := Union[Cases[{e}, Power[b_, q_Rational] /; !FreeQ[b, x], {0, Infinity}]];

ratFunQ[e_, vs_List] := FreeQ[e, Alternatives @@ vs] || MemberQ[vs, e] ||
  MatchQ[e, (Plus | Times)[__]] && AllTrue[List @@ e, ratFunQ[#, vs] &] ||
  MatchQ[e, Power[_, _Integer]] && ratFunQ[e[[1]], vs];

(* {n, base, {c_0, ..., c_(n-1)}}: f = Sum c_j Y^j, Y = base^(1/n) *)
splitIntegrand[f_, x_] := Module[{rads, n, b, E1, t, num, den, rho, k, cs},
  rads = radicalsOf[f, x];
  If[rads === {}, gDecline["no radical of the variable"]];
  n = LCM @@ (Denominator[#[[2]]] & /@ rads);
  b = rads[[1, 1]];
  If[!AllTrue[rads, Together[#[[1]] - b] === 0 &], gDecline["more than one radicand"]];
  rho = Together[b];
  If[!ratFunQ[rho, {x}], gDecline["the radicand is not a rational function"]];
  E1 = f /. Power[bb_, q_Rational] /; !FreeQ[bb, x] :> ys^(q n);
  If[!ratFunQ[E1, {x, ys}], gDecline["not in K(x, R^(1/n))"]];
  t = Together[E1];
  num = Numerator[t]; den = Denominator[t];
  Which[
    FreeQ[den, ys], Null,
    MatchQ[Factor[den], ys^_. c_. /; FreeQ[c, ys]] || PolynomialQ[den, ys] && Length[CoefficientList[den, ys]] > 0 &&
       Count[CoefficientList[den, ys], c_ /; c =!= 0] == 1,
      k = Exponent[den, ys];
      num = num ys^(n Ceiling[k/n] - k)/rho^Ceiling[k/n];
      den = Coefficient[den, ys, k],
    True,
      With[{g = PolynomialExtendedGCD[den, ys^n - rho, ys]},
        If[Together[g[[1]] - 1] =!= 0, gDecline["denominator not invertible"]];
        num = num g[[2, 1]]; den = 1]];
  cs = CoefficientList[PolynomialRemainder[Expand[Together[num]], ys^n - rho, ys], ys];
  cs = Together[#/den] & /@ PadRight[cs, n];
  {n, b, cs}];

(* ---- the integration ------------------------------------------------------ *)
(* the antiderivative of f (in x), or a gFail thrown *)
integrate[f_, x_] := Module[{n, b, cs, K0, rules, theta, Y, ans = 0, m0, g, comp, y, A, c0},
  {n, b, cs} = stage["split", splitIntegrand[f, x]];
  {K0, rules, theta} = baseField[{cs, b}, x];
  Y = b^(1/n);
  c0 = cs[[1]];
  If[c0 =!= 0,
    A = Integrate[c0, x];
    If[!FreeQ[A, Integrate], gDecline["the rational part"]];
    ans = ans + A];
  Do[If[cs[[j + 1]] =!= 0,
       m0 = n - j; g = GCD[m0, n];
       comp = stage["component", guntherComponent[K0, Together[(cs[[j + 1]] Together[b]) /. rules],
                                                  Together[b /. rules], n/g, m0/g, Y^g]];
       A = stage["answer", answerY[comp["out"], y]];
       If[theta =!= None, A = A /. gth -> theta];
       ans = ans + (A /. y -> comp["Y"])],
     {j, 1, n - 1}];
  ans];

verifyAnswer[f_, F_, x_] := TrueQ[Quiet[PossibleZeroQ[D[F, x] - f, Assumptions -> Element[x, Complexes]]]];

GuntherVerify[f_, F_, x_Symbol] := verifyAnswer[f, F, x];

GuntherIntegrate[f_, x_Symbol] := Block[{$gx = x, $gMemo = <||>}, Module[{F},
  F = Catch[integrate[f, x], "GuntherNo"];
  If[MatchQ[F, _gFail] || !FreeQ[F, gFail | $Failed], Return[$Failed, Module]];
  If[stage["verify", verifyAnswer[f, F, x]], F, $Failed]]];

(* ---- presentation (shared with the radical engine and GeneralisedGoursat) - *)
GuntherPresent[f_, F_, x_Symbol] := Module[{G},
  If[AtomQ[F] || !FreeQ[F, $Failed | Inactive], Return[F, Module]];
  If[!TrueQ[LoadModule["trager/Trager.m"]], Return[F, Module]];
  G = Quiet[Block[{Trager`Private`tragerParams = Trager`Private`tragerParamsOf[f, x]},
    Trager`Private`presentable[f, F, x]]];
  If[G === F || !FreeQ[G, $Failed | $Aborted | Trager`Private`presentable], F, G]];

(* ---- the algorithm as data ------------------------------------------------ *)
GuntherReduce[f_, r_, n_Integer, m_Integer, x_Symbol] := Block[{$gx = x, $gMemo = <||>},
  Module[{K0, rules, theta, comp, out, y, back},
    out = Catch[
      {K0, rules, theta} = baseField[{f, r}, x];
      back = If[theta === None, {}, {gth -> theta}];
      comp = guntherComponent[K0, Together[f /. rules], Together[r /. rules], n, m, r^(1/n)];
      out = comp["out"];
      <|"Status" -> "pullback", "Reason" -> None, "G" -> (out["G"] /. back),
        "Fibres" -> (fibreData[#] /. back & /@ out["fibres"]),
        "Mobius" -> out["mobius"], "Certified" -> out["certified"], "j" -> comp["j"],
        "r" -> (out["r"] /. back), "m" -> out["m"], "n" -> n,
        "Antiderivative" -> ((answerY[out, y] /. back) /. y -> comp["Y"])|>,
      "GuntherNo", <|"Status" -> "no", "Reason" -> #1[[2]], "Class" -> #1[[1]]|> &];
    out]];

fibreData[fb_] := With[{F = fb["F"]},
  <|"g" -> Together[F["A"]/F["B"]], "beta" -> F["beta"], "b" -> F["b"], "N" -> F["N"], "d" -> F["d"],
    "Z" -> F["Z"], "MinimalPolynomial" -> fb["minpoly"]|>];

(* ---- genus one ----------------------------------------------------------- *)
GuntherElliptic[f_, r0_, x_Symbol] := Block[{$gx = x, $gMemo = <||>}, Module[{P, K0 = fQ[], f1, r, Y, m, out, y},
  P = Catch[
    If[paramsOf[{f, r0}, x] =!= {} || !FreeQ[{f, r0}, Complex | Power[_?NumericQ, _Rational]],
      gDecline["elliptic output needs coefficients in Q"]];
    {f1, r, Y} = polynomialRadicand[K0, f, r0, 2, 1, Sqrt[r0]];
    {f1, r, m, Y} = normalise[K0, f1, r, 2, 1, Y];
    If[pDeg[r] != 3 || !pSquarefreeQ[K0, r], gDecline["elliptic output needs a squarefree cubic"]];
    out = type1[K0, f1, r, 2, m, None, True];
    ellipticAnswer[out, y, Y],
    "GuntherNo"];
  If[MatchQ[P, _gFail], Return[$Failed, Module]];
  (* exact verification.  D[-2/Sqrt[c] R_F(x - e1, x - e2, x - e3)] = 1/Yb     *)
  (* (DLMF 19.16.1 differentiated under the common shift; the core has no      *)
  (* derivative rule for CarlsonRF) and the ratio Y/Yb is locally constant,    *)
  (* so the first-kind term a (Y/Yb) R_F has derivative a Y/Yb^2 = a/Y:        *)
  (*   D[elementary part] + a/Y + (inactive integrand) = f/Sqrt[r0],          *)
  (*   D[Y/Yb] = 0.                                                           *)
  If[zeroQx[D[P[[2]], x] + P[[3]]/Y + P[[5]] - f/Sqrt[r0]] && (P[[3]] === 0 || zeroQx[D[P[[4]], x]]),
    P[[1]], $Failed]]];

zeroQx[e_] := TrueQ[Quiet[PossibleZeroQ[e, Assumptions -> Element[xVar[], Complexes]]]];

End[];
EndPackage[];
