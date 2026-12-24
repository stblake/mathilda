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

LoadModule["algebraic/MethodVerbose.m"];   (* the stage trace shared with the other integration methods *)
BeginPackage["GeneralisedGunther`", {"Mathilda`"}];

GuntherIntegrate::usage = "GuntherIntegrate[f, x] integrates f in K(x, R^(1/n)) (one radicand R, a polynomial or rational function of x over Q, Q(params) or Q(theta)) as a reduced sum of Guenther pullbacks u = A/(B y^j), y^n = R, by Algorithm G of Blake's Guenther paper: Hermite step, residues, the Pade reconstruction of u and the integer N (Riemann-Hurwitz for n >= 3, the order modulo good primes for n = 2). It returns an antiderivative verified exactly (PossibleZeroQ[D[F, x] - f]) or $Failed when it declines (out of shape, not a reduced sum of pullbacks, or unverified). A decline never asserts non-elementarity.";

GuntherReduce::usage = "GuntherReduce[f, r, n, m, x] runs Algorithm G on f r^(-m/n) (r a polynomial or rational function, gcd(m, n) = 1) and returns an Association: \"Status\" (\"pullback\" or \"no\"), \"Reason\", \"G\" (the Hermite part, Integral = G y^-m + ...), \"Fibres\" (one Association per fibre: \"g\" = A/B, \"beta\", \"b\", \"N\", \"d\" = deg u, \"Z\", \"MinimalPolynomial\" in the residue-field generator GeneralisedGunther`z, \"OrdersModP\" -> {{p, N_p}, ...}: the good primes used for n = 2 with the least N realised modulo p, None when none is found up to the search cap; {} for n >= 3, where N is bounded by the Riemann-Hurwitz formula), \"Mobius\", \"Certified\", \"j\", \"r\", \"m\" (the normalised radicand and exponent) and \"Antiderivative\" in the user's radical R^(1/n).";

GuntherElliptic::usage = "GuntherElliptic[f, r, x] integrates f/Sqrt[r], r a squarefree cubic over Q (genus one), by Section 7 of the Guenther paper: logarithms for the torsion fibres, Carlson's CarlsonRF for a first-kind part, and an Inactive[Integrate] term for the second- and third-kind parts (the core has no R_D or R_J). Every elementary integrand comes back with no special function. The result is verified (the derivative of the closed part plus the integrand of the inactive part equals f/Sqrt[r]); $Failed otherwise.";

GuntherPresent::usage = "GuntherPresent[f, F, x] is the verified antiderivative F of f presented by the radical engine's pipeline (Trager`Private`presentable: real form, collected logarithms, small RootSums as real ArcTan / ArcTanh / Log terms, ArcTan jumps repaired), each rewrite verified again; F when none is better. GuntherPresent[f, F, x, t, jumping] spends at most t CPU seconds and, when they run out, keeps the best verified continuous real form found so far (RootSumPresent`PresentProgress: one found continuous, the repair's progress once verified, a built candidate that verifies and is continuous, or -- jumping True -- a jumping real form that one more repair makes continuous), else returns GeneralisedGunther`Private`$PresentExpired.";

GuntherVerify::usage = "GuntherVerify[f, F, x] is True when PossibleZeroQ[D[F, x] - f] (x complex), the exact check every GeneralisedGunther answer passes before it is returned.";

$GuntherDebug::usage = "$GuntherDebug (default False) set to True makes GeneralisedGunther print its stages and their wall time to stderr.";

$GuntherDebug = False;

$VerboseLevel::usage = "GeneralisedGunther`$VerboseLevel traces Algorithm G as Integrate[f, x, Method -> \"GeneralisedGunther\"] or the Automatic cascade's GeneralisedGunther stage runs it. False or 0 (the default): no output. True or 1: each stage with its key results and CPU seconds -- the field (the radical R^(1/n), the base field Q, Q(params) or Q(theta), the eigencomponents and their twist), the Hermite step, the residues (the residue polynomial's factors, their degree), the integer N per fibre (the Riemann-Hurwitz bound for n >= 3; for n = 2 the orders modulo good primes and the valuation test of Corollary 6.6), the Pade reconstruction of u = A/(B y^j), the remainder, the answer, the verification and the presentation (Trager's pipeline, its passes indented below) -- indented by depth, long values cut to a leaf-count summary. 2: also the intermediate objects (each good prime and its order, each internal stage with its value, every value in full). A decline prints its reason and the stage it came after. Output by Print; the answer is the same at every level.";
If[!ValueQ[$VerboseLevel], $VerboseLevel = False];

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
gNo[reason_String] := (gVerboseFail["No (not a reduced sum of pullbacks)", reason]; Throw[gFail["No", reason], "GuntherNo"]);
gDecline[reason_String] := (gVerboseFail["Decline", reason]; Throw[gFail["Decline", reason], "GuntherNo"]);
gInternal[reason_String] := (gVerboseFail["Internal", reason]; Throw[gFail["Internal", reason], "GuntherNo"]);

(* ---- the verbose trace, GeneralisedGunther`$VerboseLevel ------------------ *)
(* The shared trace of the integration methods (algebraic/MethodVerbose.m)     *)
(* under the name GeneralisedGunther.  Every wrapper holds its arguments, so a  *)
(* trace site costs two comparisons while the trace is off.                    *)
gVerboseQ::usage = "gVerboseQ[level] is True when GeneralisedGunther`$VerboseLevel (or an enclosing traced run) reaches level.";
gVerboseQ[level_Integer] := MethodVerbose`TraceOnQ[GeneralisedGunther`$VerboseLevel, level];

gVerbose::usage = "gVerbose[level, stage, items...] prints a stage of the GeneralisedGunther trace with its items (\"label\" -> value or a string) when the trace reaches level. HoldRest.";
SetAttributes[gVerbose, HoldRest];
gVerbose[level_Integer, stage_, items___] := If[gVerboseQ[level],
  MethodVerbose`TraceEmit["GeneralisedGunther", MethodVerbose`TraceLevel[GeneralisedGunther`$VerboseLevel], stage, {items}]];

gVerboseNest::usage = "gVerboseNest[label, body] is body one trace level deeper (MethodVerbose`TraceNest under the name GeneralisedGunther); with the trace on it ends with label's returned value, and at the outermost level the total CPU time. HoldRest.";
SetAttributes[gVerboseNest, HoldRest];
gVerboseNest[label_, body_] := MethodVerbose`TraceNest["GeneralisedGunther", GeneralisedGunther`$VerboseLevel, label, body];

gVerboseFail::usage = "gVerboseFail[class, reason] prints a failure of the GeneralisedGunther trace where it is thrown, with the stage it came after.";
gVerboseFail[cls_String, reason_] := MethodVerbose`TraceFail["GeneralisedGunther", GeneralisedGunther`$VerboseLevel, cls, reason, None];

SetAttributes[memo, HoldRest];
memo[key_, e_] := If[KeyExistsQ[$gMemo, key], $gMemo[key], With[{v = e}, $gMemo[key] = v; v]];
$gMemo = <||>;

SetAttributes[stage, HoldRest];
stage[label_String, e_] := Which[
  TrueQ[GeneralisedGunther`$GuntherDebug],
  Module[{tt, v},
    {tt, v} = AbsoluteTiming[e];
    WriteString["stderr", "GeneralisedGunther: ", label, " ", ToString[NumberForm[tt, {6, 3}]], " s\n"];
    v],
  (* at trace level 2 every internal stage prints its value *)
  gVerboseQ[2], MethodVerbose`TraceValue["GeneralisedGunther", GeneralisedGunther`$VerboseLevel, 2, label, e],
  True, e];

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
  gVerbose[1, "field (Field.m): K(x, R^(1/n))", "n" -> n, "R" -> b,
    "base field K" -> Switch[kind[K0], "Q", "Q", "P", "Q" <> ToString[K0["params"]], "NF", "Q(theta), theta = " <> ToString[theta, InputForm], _, kind[K0]],
    "eigencomponents y^j with nonzero coefficient" -> Select[Range[0, n - 1], cs[[# + 1]] =!= 0 &]];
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
       gVerbose[1, "answer construction (Answer.m): G y^-m + Sum over the fibres of the traces of (1/N) Log of the pullbacks",
         "component" -> j, "fibres" -> Length[comp["out"]["fibres"]], "certified" -> comp["out"]["certified"], "answer" -> (A /. y -> comp["Y"])];
       If[theta =!= None, A = A /. gth -> theta];
       ans = ans + (A /. y -> comp["Y"])],
     {j, 1, n - 1}];
  ans];

verifyAnswer[f_, F_, x_] := TrueQ[Quiet[PossibleZeroQ[D[F, x] - f, Assumptions -> Element[x, Complexes]]]];

GuntherVerify[f_, F_, x_Symbol] := verifyAnswer[f, F, x];

GuntherIntegrate[f_, x_Symbol] := gVerboseNest["GuntherIntegrate", Block[{$gx = x, $gMemo = <||>}, Module[{F, ok},
  F = Catch[integrate[f, x], "GuntherNo"];
  If[MatchQ[F, _gFail] || !FreeQ[F, gFail | $Failed],
    gVerbose[1, "declined", "reason" -> If[MatchQ[F, _gFail], F[[1]] <> ": " <> F[[2]], "a component failed"]];
    Return[$Failed, Module]];
  ok = stage["verify", verifyAnswer[f, F, x]];
  gVerbose[1, "verification: PossibleZeroQ[D[F, x] - f] (x complex)", "verified" -> ok, "leaves of F" -> LeafCount[F]];
  If[ok, F, $Failed]]]];

(* ---- presentation (shared with the radical engine and GeneralisedGoursat) - *)
GuntherPresent[f_, F_, x_Symbol] := gVerboseNest["GuntherPresent", guntherPresentBody[f, F, x]];
guntherPresentBody::usage = "guntherPresentBody[f, F, x] is the body of GuntherPresent[f, F, x]; with the trace on the passes of Trager's presentation pipeline are printed under it.";
guntherPresentBody[f_, F_, x_Symbol] := Module[{G},
  If[AtomQ[F] || !FreeQ[F, $Failed | Inactive], Return[F, Module]];
  If[!TrueQ[LoadModule["trager/Trager.m"]], Return[F, Module]];
  G = Quiet[Block[{Trager`Private`tragerParams = Trager`Private`tragerParamsOf[f, x]},
    Trager`Private`presentable[f, F, x]]];
  G = If[G === F || !FreeQ[G, $Failed | $Aborted | Trager`Private`presentable], F, G];
  gVerbose[1, "presentation (Trager's pipeline: real form, collected logarithms, explicit RootSums, ArcTan repair)",
    If[G === F, "unchanged", "kept: " <> ToString[LeafCount[F]] <> " -> " <> ToString[LeafCount[G]] <> " leaves"]];
  G];

(* Under a budget: anytime.  The pass used to be all or nothing under the C   *)
(* caller's 6 CPU s, so a real form already found and verified was lost when   *)
(* the repair or a second candidate ran past it (Gunther corpus ids 52 and     *)
(* 165 under load); now the best verified continuous real form reached is   *)
(* kept, checked within presentVerifyTime[] beyond t; with jumping, a real    *)
(* form that still jumps gets one more repair (RootSumPresent`PresentProgress) *)
(* and is kept only when that makes it continuous.                            *)
presentVerifyTime[] := 1.5;
GuntherPresent[f_, F_, x_Symbol, t_?NumericQ, jumping_] := Module[{G, P},
  If[AtomQ[F] || !FreeQ[F, $Failed | Inactive], Return[F, Module]];
  If[!TrueQ[LoadModule["algebraic/RootSumPresent.m"]], Return[GuntherPresent[f, F, x], Module]];
  RootSumPresent`ResetPresentProgress[];
  G = Internal`CPUTimeConstrained[GuntherPresent[f, F, x], t, $PresentExpired];
  If[G =!= $PresentExpired, Return[G, Module]];
  P = Quiet[RootSumPresent`PresentProgress[f, Function[H, TrueQ[Trager`Private`antiderivativeQ[f, H, x]]],
    presentVerifyTime[], jumping]];
  RootSumPresent`ResetPresentProgress[];
  If[P === None || !FreeQ[P, $Failed | $Aborted], $PresentExpired, P]];

(* ---- the algorithm as data ------------------------------------------------ *)
(* The residue-field generator gz is private: the value carries the public      *)
(* symbol GeneralisedGunther`z instead.                                        *)
GuntherReduce[f_, r_, n_Integer, m_Integer, x_Symbol] := guntherReduce[f, r, n, m, x] /. gz -> GeneralisedGunther`z;
guntherReduce[f_, r_, n_Integer, m_Integer, x_Symbol] := Block[{$gx = x, $gMemo = <||>},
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
    "Z" -> F["Z"], "MinimalPolynomial" -> fb["minpoly"],
    "OrdersModP" -> fb["orders"]|>];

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
