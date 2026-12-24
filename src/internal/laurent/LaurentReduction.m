(* ========================================================================== *)
(* LaurentReduction -- the Laurent polynomial substitution method as an       *)
(* algorithm: Integral f r^(n/m) dx reduced to Integral A(u) Q(u)^(n/m) du by  *)
(* a Laurent-polynomial substitution u = S(z)/z^k in a Moebius frame z, with  *)
(* deg Q in {1, 2}.  Integrate's Method -> "LaurentPolynomialReduction".      *)
(*                                                                            *)
(* A port of the sympy reference laurent_subst.py of S. Blake, "The Laurent   *)
(* Polynomial Substitution Method as an Algorithm" (Algorithm L).  One file   *)
(* per section of the paper:                                                   *)
(*                                                                            *)
(*   laurent/Setting.m       Section 2: eigencomponents, normalisation         *)
(*   laurent/Degrees.m       Section 3: the orders o_0, o_oo and the type (k, l) *)
(*   laurent/Substitution.m  Section 4: u = r/z^(wm), or the square root S      *)
(*   laurent/Descent.m       Section 5: A by two remainders                    *)
(*   laurent/Finish.m        Section 6: the reduced (rational) integral         *)
(*   laurent/Frames.m        Section 7: the Moebius frames over Sigma           *)
(*   (this file)             Algorithm L, verification, presentation, API       *)
(*                                                                            *)
(* Nothing is searched for: the type comes from the orders (or two residues)   *)
(* of the integrand, the substitution from one square root, and A from a      *)
(* linear descent.  A decline is a proof that no tight Laurent reduction       *)
(* exists in the frames tried, never a claim of non-elementarity.  Every       *)
(* answer is verified exactly, PossibleZeroQ[D[F, x] - f], before it leaves    *)
(* the package.                                                                *)
(* ========================================================================== *)

LoadModule["algebraic/MethodVerbose.m"];
BeginPackage["LaurentReduction`", {"Mathilda`"}];

LaurentIntegrate::usage = "LaurentIntegrate[f, x] integrates f in K(x, R^(1/k)) (one radicand R, a polynomial or rational function of x over Q, Q(params) or with algebraic constants) by Algorithm L of Blake's Laurent paper: each eigencomponent c y^j is normalised to f r^(n/m) and reduced, in a Moebius frame z with poles among 0, oo and the rational zeros and poles of the integrand, to Integral A(u) Q(u)^(n/m) du with u a Laurent polynomial in z and deg Q in {1, 2}; the reduced integral is rational unless m >= 3 and deg Q = 2. It returns an antiderivative verified exactly (PossibleZeroQ[D[F, x] - f]); {\"reduced\", F, g} when only the odd part of A integrates (m >= 3, quadratic Q), f = D[F, x] + g with g the even part, verified the same way; or $Failed when there is no tight Laurent reduction in the frames tried (or the answer did not verify).";

LaurentReduce::usage = "LaurentReduce[f, x, u] gives, for each eigencomponent of f, the Laurent reduction Algorithm L uses as an Association: \"Status\" (\"elementary\", \"reduced\" or \"none\"), \"Frame\" (the Moebius coordinate z as a string), \"q\" (deg Q), \"k\", \"l\" (the pole orders of u at z = 0 and z = oo), \"w\", \"m\", \"n\" (the normalised exponent n/m), \"u\" and \"v\" (the substitution and v = yhat/z^w as functions of x and the radical, v^m = Q(u)), \"Q\" and \"A\" (polynomials and rational functions of the symbol u), and \"Residual\" (the even-part integrand in x, or 0).";

LaurentPresent::usage = "LaurentPresent[f, F, x] is the verified antiderivative F of f presented by the radical engine's pipeline (Trager`Private`presentable: real form, collected logarithms, small RootSums as real ArcTan / ArcTanh / Log terms), each rewrite verified again; F when none is better.";

$VerboseLevel::usage = "LaurentReduction`$VerboseLevel traces Algorithm L as Integrate[f, x, Method -> \"LaurentPolynomialReduction\"] runs it. False or 0 (the default): no output. True or 1: the eigencomponents and their normalisation, every frame with the candidate reductions (shape, q, (k, l), u), the descent, the reduced integral, the verification and the presentation, with CPU seconds. 2: also every intermediate value in full. Output by Print; the answer is the same at every level.";
If[!ValueQ[$VerboseLevel], $VerboseLevel = False];

Begin["`Private`"];

(* ---- the trace (shared with the other integration methods) --------------- *)
lVerboseQ[level_Integer] := MethodVerbose`TraceOnQ[LaurentReduction`$VerboseLevel, level];
SetAttributes[lVerbose, HoldRest];
lVerbose[level_Integer, stage_, items___] := If[lVerboseQ[level],
  MethodVerbose`TraceEmit["LaurentReduction", MethodVerbose`TraceLevel[LaurentReduction`$VerboseLevel], stage, {items}]];
SetAttributes[lVerboseNest, HoldRest];
lVerboseNest[label_, body_] := MethodVerbose`TraceNest["LaurentReduction", LaurentReduction`$VerboseLevel, label, body];
lVerboseFail[cls_String, reason_] := MethodVerbose`TraceFail["LaurentReduction", LaurentReduction`$VerboseLevel, cls, reason, None];

(* ---- failure protocol ---------------------------------------------------- *)
(* lDecline: out of scope (not one radical, a reducible curve, ...);           *)
(* lNo: no tight Laurent reduction in the frames tried.                        *)
lDecline[reason_String] := (lVerboseFail["Decline", reason]; Throw[lFail["Decline", reason], "LaurentNo"]);
lNo[reason_String] := (lVerboseFail["No", reason]; Throw[lFail["No", reason], "LaurentNo"]);

LoadModule["laurent/Setting.m"];
LoadModule["laurent/Degrees.m"];
LoadModule["laurent/Substitution.m"];
LoadModule["laurent/Descent.m"];
LoadModule["laurent/Finish.m"];
LoadModule["laurent/Frames.m"];

(* ---- Algorithm L, step 2: the candidates of one frame ------------------ *)
(* Every tight reduction of f r^(n/m) dz (f, r in z) with poles in {0, oo},   *)
(* before the descent: <|"q", "k", "l", "w", "u", "Q"|>, K-rational u first.   *)
candidates[f_, r_, n_, m_, shapes_String] := Module[{o, R, e0, out = {}, lc, rho, S, d, kl, k, l, w, r0, rat},
  o = orders[f, r, n, m]; R = o["R"]; e0 = o["e0"];
  Do[
    (* shape (P): polynomial u, r = Q(u) *)
    If[StringContainsQ[shapes, "P"] && shapePQ[n, m, q, o],
      If[q == 1,
        AppendTo[out, <|"q" -> 1, "k" -> 0, "l" -> R, "w" -> 0, "u" -> r, "Q" -> uu|>],
        lc = Coefficient[r, z, R]; rho = Expand[r/lc]; S = sqrtTop[rho];
        d = monomialCoeff[S^2 - rho, 0];
        If[d =!= None, AppendTo[out, <|"q" -> 2, "k" -> 0, "l" -> R/2, "w" -> 0, "u" -> S, "Q" -> lc (uu^2 - d)|>]]]];
    (* shape (L): poles at 0 and oo, type forced by Theorem 3.1 *)
    If[StringContainsQ[shapes, "L"],
      kl = degreesL[f, r, n, m, q, o];
      If[kl =!= None,
        {k, l} = kl; w = (q k + e0)/m;
        If[q == 1,
          AppendTo[out, <|"q" -> 1, "k" -> k, "l" -> l, "w" -> w, "u" -> Together[r/z^(w m)], "Q" -> uu|>],
          r0 = Expand[Together[r/z^e0]];
          Do[AppendTo[out, <|"q" -> 2, "k" -> k, "l" -> l, "w" -> w, "u" -> Together[fit[[1]]/z^k],
                             "Q" -> fit[[2]] (uu^2 - fit[[3]])|>],
             {fit, quadFit[r0, k, k + l]}]]]],
    {q, {1, 2}}];
  rat = FreeQ[#["u"], Power[_?NumberQ, _Rational] | Complex] &;
  Join[Select[out, rat], Select[out, !rat[#] &]]];

(* ---- Algorithm L for one normalised component --------------------------- *)
(* Tries the frames in order; the first reduction whose reduced integral is     *)
(* elementary ends the search.  Returns <|"Status", "F", "Residual", ...|>.     *)
tryFrame[comp_, {label_, abcd_, shapes_}, x_] := Module[
  {f = comp["f"], r = comp["r"], n = comp["n"], m = comp["m"], fh, rh, Zx, lamX, cands, A, uX, vX, vr, fr, red},
  {fh, rh, Zx, lamX} = transform[f, r, n, m, abcd, x];
  If[FreeQ[rh, z] || !PolynomialQ[rh, z], Return[Null, Module]];
  cands = candidates[fh, rh, n, m, shapes];
  lVerbose[1, "frame z = " <> label, "radicand" -> rh,
    "candidates (q, (k, l), u)" -> ({#["q"], {#["k"], #["l"]}, #["u"]} & /@ cands)];
  Do[
    A = descend[z^(c["w"] n) fh/D[c["u"], z], c["u"]];
    lVerbose[1, "descent (Proposition 5.1)", "u" -> c["u"], "A" -> A];
    If[A =!= None,
      uX = Together[c["u"] /. z -> Zx];
      vr = Together[lamX/Zx^c["w"]]; vX = comp["Y"] vr;
      fr = Catch[finishRed[A, c["Q"], c["q"], n, m, uX, vX, comp["Y"], vr, x], "LaurentSkip"];
      If[fr =!= $Failed,
        red = <|"Status" -> If[fr[[2]] === 0, "elementary", "reduced"], "Frame" -> label,
                "q" -> c["q"], "k" -> c["k"], "l" -> c["l"], "w" -> c["w"], "m" -> m, "n" -> n,
                "u" -> uX, "v" -> vX, "Q" -> c["Q"], "A" -> A,
                "F" -> comp["const"] fr[[1]], "Residual" -> comp["const"] fr[[2]]|>;
        lVerbose[1, "reduced integral (Proposition 6.1)", "status" -> red["Status"], "F" -> red["F"]];
        If[fr[[2]] === 0, Throw[red, "LaurentDone"]];
        If[$lBest === None, $lBest = red]]],
    {c, cands}]];

(* $lBest: the first reduction with a residual (m >= 3, quadratic Q), kept *)
(* while the search goes on for an elementary one.                         *)
integrateComponent[comp_, x_] := Block[{$lBest = None}, Module[{res},
  res = Catch[
    If[comp["given"] =!= None,
      tryFrame[Append[comp["given"], "given" -> None], {"x (radicand as given)", {1, 0, 0, 1}, "PL"}, x]];
    Do[tryFrame[comp, fr, x], {fr, frameList[comp["f"], comp["r"], x]}];
    None, "LaurentDone"];
  If[res =!= None, res,
    If[$lBest =!= None, $lBest,
      <|"Status" -> "none", "F" -> 0, "Residual" -> None|>]]]];

(* ---- the integrand: {rational part, components} ----------------------- *)
(* {F, residual, reductions}: F + Integral residual is the integral of f.     *)
integrate[f_, x_] := Module[{k, b, cs, F = 0, res = 0, reds = {}, comp, red},
  {k, b, cs} = splitIntegrand[f, x];
  lVerbose[1, "eigencomponents", "radical" -> b^(1/k), "nonzero y^j" -> Select[Range[0, k - 1], cs[[# + 1]] =!= 0 &]];
  If[cs[[1]] =!= 0, F = Block[{tt = x}, ratIntegrate[cs[[1]]]]];
  Do[If[cs[[j + 1]] =!= 0,
       comp = normaliseComponent[cs[[j + 1]], j, k, b, x];
       If[MissingQ[comp], lDecline["a component is a rational function times a constant radical"]];
       lVerbose[1, "normalised component (Section 2)", "f" -> comp["f"], "r" -> comp["r"],
         "n/m" -> comp["n"]/comp["m"], "Y" -> comp["Y"]];
       red = integrateComponent[comp, x];
       AppendTo[reds, red];
       If[red["Status"] === "none" && $lStrict, lNo["no tight Laurent reduction in the frames tried"]];
       F = F + red["F"];
       If[red["Residual"] =!= 0, res = res + red["Residual"]]],
     {j, 1, k - 1}];
  {F, res, reds}];

verifyAnswer[f_, F_, x_] := TrueQ[Quiet[PossibleZeroQ[D[F, x] - f, Assumptions -> Element[x, Complexes]]]];

LaurentIntegrate[f_, x_Symbol] := lVerboseNest["LaurentIntegrate", Module[{r, F, res, ok},
  r = Catch[integrate[f, x], "LaurentNo"];
  If[MatchQ[r, _lFail], Return[$Failed, Module]];
  {F, res} = r[[{1, 2}]];
  If[res === 0,
    ok = verifyAnswer[f, F, x];
    lVerbose[1, "verification: PossibleZeroQ[D[F, x] - f]", "verified" -> ok];
    Return[If[ok, F, $Failed], Module]];
  If[TrueQ[F === 0], Return[$Failed, Module]];
  ok = verifyAnswer[f - res, F, x];
  lVerbose[1, "verification: PossibleZeroQ[D[F, x] + g - f]", "verified" -> ok];
  If[ok, {"reduced", F, res}, $Failed]]];

(* $lStrict: a component with no reduction ends the integration (lNo); off  *)
(* for LaurentReduce, which reports it as "Status" -> "none".              *)
$lStrict = True;

LaurentReduce[f_, x_Symbol, u_Symbol] := Block[{$lStrict = False}, Module[{r},
  r = Catch[integrate[f, x], "LaurentNo"];
  If[MatchQ[r, _lFail], Return[$Failed, Module]];
  (KeyDrop[#, "F"] /. uu -> u) & /@ r[[3]]]];

(* ---- presentation (the radical engine's shared pipeline) ---------------- *)
LaurentPresent[f_, F_, x_Symbol] := lVerboseNest["LaurentPresent", Module[{G},
  If[AtomQ[F] || !FreeQ[F, $Failed | Inactive], Return[F, Module]];
  If[!TrueQ[LoadModule["trager/Trager.m"]], Return[F, Module]];
  G = Quiet[Block[{Trager`Private`tragerParams = Trager`Private`tragerParamsOf[f, x]},
    Trager`Private`presentable[f, F, x]]];
  G = If[G === F || !FreeQ[G, $Failed | $Aborted | Trager`Private`presentable], F, G];
  lVerbose[1, "presentation (Trager's pipeline)",
    If[G === F, "unchanged", "kept: " <> ToString[LeafCount[F]] <> " -> " <> ToString[LeafCount[G]] <> " leaves"]];
  G]];

End[];
EndPackage[];
