(* ========================================================================== *)
(* GeneralisedGoursat -- symmetry reduction of Integral F(t)/R(t)^p dt,         *)
(* p in {1/2, 1/3, 2/3, 1/4, 3/4}: Integrate's Method -> "GeneralisedGoursat".   *)
(*                                                                            *)
(* A faithful port of the sympy reference implementation goursat.py that       *)
(* accompanies "A Generalisation of Goursat's Algorithm for Integration in     *)
(* Finite Terms" (cube-root paper, 2026-11-26).  Function names follow         *)
(* goursat.py, camelCased, one file per section:                               *)
(*                                                                            *)
(*   goursat/Common.m      K, polyrem, descend, coords, normalize, tidy        *)
(*   goursat/RatInt.m      rat_int, _rat_int_alg                               *)
(*   goursat/Hermite.m     hermite, classify_reduced                           *)
(*   goursat/Sqrt.m        p = 1/2: involutions, F0 trace, conics, order 3,     *)
(*                         second level                                        *)
(*   goursat/CubicField.m  p = 1/2 over an irreducible resolvent cubic          *)
(*   goursat/Cbrt.m        p = 1/3, 2/3: covariants, eigen-decomposition,       *)
(*                         second level                                        *)
(*   goursat/Qrt.m         p = 1/4, 3/4: binomial quartic radicands             *)
(*   goursat/Verify.m      exact verification by formal differentiation        *)
(*   goursat/Present.m     verified presentation: RootSums as real ArcTan /    *)
(*                         ArcTanh / Log terms                                 *)
(*   (this file)           driver goursat_integrate, front end                  *)
(*                         integrate_algebraic, verification, Integrate entry   *)
(*                                                                            *)
(* Design (from the reference):                                                *)
(*   * the roots of R are never computed -- only rational covariants of R; for  *)
(*     p = 1/2 the roots of the resolvent cubic, for p = 1/3, 2/3 the two roots *)
(*     of the Hessian;                                                         *)
(*   * eigen-projections are replaced by descent: linear algebra over Q(x), x a  *)
(*     rational generator of the invariant field, with polynomial remainders;  *)
(*   * the answer is written in t and the single radical y = R^(1/n), so it is  *)
(*     verified by formal differentiation (y' = R'/(n y^(n-1))) with no branch   *)
(*     ambiguity;                                                              *)
(*   * an honest three-valued verdict: the residual is Hermite-reduced and       *)
(*     classified -- zero: elementary; non-zero of the second kind: certified    *)
(*     non-elementary; third kind: undecided.  Failure of the symmetry          *)
(*     criterion alone is never reported as non-elementarity.                   *)
(* ========================================================================== *)

LoadModule["algebraic/MethodVerbose.m"];   (* the stage trace shared with the other integration methods *)
BeginPackage["GeneralisedGoursat`", {"Mathilda`"}];

GoursatIntegrate::usage = "GoursatIntegrate[f, x] is Integrate's Method -> \"GeneralisedGoursat\" stage. f must lie in Q(x, R^(1/n)) for a single squarefree polynomial radicand R with n in {2, 3, 4} (genus 1: deg R in {3, 4} for n = 2, {2, 3} for n = 3, a binomial quartic a(x - e)^4 + b for n = 4). It returns an antiderivative (verified by formal differentiation before it is returned), {\"not elementary\", partial, residual} when the remaining integral of residual is certified non-elementary (f = D[partial, x] + residual), or $Failed when it declines or cannot decide.";

GoursatReduce::usage = "GoursatReduce[F, R, t, p] reduces Integral F(t)/R(t)^p dt, p in {1/2, 1/3, 2/3, 1/4, 3/4}, F rational over Q(algebraic numbers), R squarefree. It returns an Association with keys \"Status\" (\"elementary\", \"non-elementary\" or \"undecided\"), \"Antiderivative\" (in t and the symbol \"y\" -> y, y^n = R), \"Residual\" (the reduced F~ with Integral F dt/y^k = Antiderivative + Integral F~ dt/y^k), \"Kind\", \"n\", \"k\", \"R\", \"y\" and \"Log\" (one record per reduction: a symmetry piece has the uniformiser and its reduced rational integrand \"rho\", written in the public symbol GeneralisedGoursat`m (conic), `u or `w). When the second level ran (the residual taken to an isomorphic curve and reduced again) there is also \"Level2\" -> <|\"X\" -> X(t, y), \"Y\" -> Y(t, y), \"R2\" -> R2, \"Variables\" -> {X1, Y1}, \"Integrand\" -> F2, \"Reduction\" -> the GoursatReduce-style result for Integral F2 dX1/Y1 on Y1^2 = R2(X1)|>: for a square root X = H/R, Y = T/(R y) with H, T the Hessian and sextic covariant of R (public symbols GeneralisedGoursat`X1, `Y1; `X2, `Y2 at the next depth), for a cube root w = H y/R, Y = G/R on Y^2 = 4 w^3 - 27 disc(R) (GeneralisedGoursat`W, `V).";

GoursatIntegrateAlgebraic::usage = "GoursatIntegrateAlgebraic[f, t] integrates f in Q(t, R^(1/n)), n in {2, 3, 4}, by splitting it into eigencomponents G0 + Sum_j Gj y^j under y -> zeta y and reducing each. Returns <|\"Status\", \"Antiderivative\", \"Residual\", \"Parts\"|> with Antiderivative and Residual in t and R^(1/n) (f = D[Antiderivative, t] + Residual).";

GoursatVerify::usage = "GoursatVerify[res, F, t] checks a GoursatReduce result exactly: D[Antiderivative] + Residual/y^k - F/y^k reduces to 0 in Q(t)[y]/(y^n - R), differentiating with y' = R'/(n y^(n-1)). Returns True or False.";

GoursatVerifyExpr::usage = "GoursatVerifyExpr[res, f, t] checks a GoursatIntegrateAlgebraic result: D[Antiderivative, t] + Residual - f is zero (formally in y, else by PossibleZeroQ). Returns True or False.";

GoursatHermite::usage = "GoursatHermite[F, R, t, n, k] is Hermite reduction on y^n = R: {A, P, N, Ds} with F = A' R + (1 - k/n) A R' + P + N/Ds, deg P <= deg R - 2, Ds squarefree and coprime to R, deg N < deg Ds.";
GoursatClassify::usage = "GoursatClassify[P, N, R, t, n, k] is the kind (\"zero\", \"second-kind\", \"third-kind\") of the reduced differential (P + N/Ds) dt/y^k.";
GoursatF0::usage = "GoursatF0[F, R, t] is the Klein-four-group average (F + Sum F o S_theta)/4 for y^2 = R, computed as a trace over the resolvent cubic without its roots.";
GoursatInvolutions::usage = "GoursatInvolutions[R, t] lists the involutions {L, N, M}, S(t) = (N t - M)/(L t - N), pairing the branch points of y^2 = R (resolvent cubic with rational or quadratic roots).";
GoursatCubicCovariants::usage = "GoursatCubicCovariants[R, t] is {H, G}, the Hessian and Jacobian covariants of R as a binary cubic.";
GoursatQuarticCovariants::usage = "GoursatQuarticCovariants[R, t] is {H, T}, the Hessian and sextic covariant T = R' H - R H' of R as a binary quartic.";
GoursatDescend::usage = "GoursatDescend[g, X, t, x] is G with G(X(t)) = g(t), for g known to be a rational function of X.";
GoursatCoords::usage = "GoursatCoords[F, basis, X, t, x] are the coordinates of F in a basis of Q(t) over Q(X(t)).";
GoursatNormalize::usage = "GoursatNormalize[E, R, t, y, n] writes a rational expression in (t, y), y^n = R, as Sum_j c_j(t) y^j.";
$GoursatDebug::usage = "$GoursatDebug (default False) set to True makes every GeneralisedGoursat stage print its name and wall time (to stderr), indented by recursion depth.";

GoursatPresent::usage = "GoursatPresent[f, r, x] is the result r of GoursatIntegrate[f, x] (an antiderivative or {\"not elementary\", partial, residual}) with its antiderivative presented as FriCAS and a hand calculation write it (Present.m): RootSums over binomials, biquadratics and quadratics in #^k as explicit real ArcTan, ArcTanh and Log terms, logarithms combined, conjugate pairs as ArcTanh. A rewrite is kept only when it verifies again (formal derivative on y^n = R, PossibleZeroQ); otherwise r itself.";

GoursatRationalIntegrate::usage = "GoursatRationalIntegrate[rho, m] is the verified antiderivative of a rational function over Q(algebraic numbers) used by every reduction.";

$GoursatDebug = False;

$VerboseLevel::usage = "GeneralisedGoursat`$VerboseLevel traces the generalised Goursat reduction as Integrate[f, x, Method -> \"GeneralisedGoursat\"] or the Automatic cascade's GeneralisedGoursat stage runs it. False or 0 (the default): no output. True or 1: each stage with its key results and CPU seconds -- the classification of the integrand (Sqrt / Cbrt / Qrt, the radicand, the eigencomponents), each component's Hermite reduction, the symmetry reduction found (Goursat's involutions S(t) as Moebius maps with the conic descent X(t) and the reduced rational integrand, the order-3 substitution, the Hessian-root uniformisers of the cube root, the binomial uniformisers of the fourth root), the residual and its kind, the second level, the verdict, the rational integrals (RatInt.m) and the map back, the verification (Verify.m), the presentation candidates and continuity repair (Present.m) with their leaf counts, the answer -- indented by depth, long values cut to a leaf-count summary. 2: also the intermediate objects (every internal stage with its value, every value in full). A decline prints its reason and the stage it came after. Output by Print; the answer is the same at every level.";
If[!ValueQ[$VerboseLevel], $VerboseLevel = False];

Begin["`Private`"];

LoadModule["goursat/Common.m"];
LoadModule["goursat/RatInt.m"];
LoadModule["goursat/Hermite.m"];
LoadModule["goursat/Sqrt.m"];
LoadModule["goursat/CubicField.m"];
LoadModule["goursat/Cbrt.m"];
LoadModule["goursat/Qrt.m"];
LoadModule["goursat/Verify.m"];
LoadModule["goursat/Present.m"];

maxDepth[] := 2;            (* recursion bound of the p = 1/2 second level *)
secondLevelQ[] := True;     (* False stops after the first-level reductions *)

nk[p_] := Switch[p, 1/2, {2, 1}, 1/3, {3, 1}, 2/3, {3, 2}, 1/4, {4, 1}, 3/4, {4, 3},
                 _, ggDecline["unsupported exponent"]];

mkResult[status_, anti_, res_, kind_, n_, k_, R_, y_, log_, extra_Association : <||>] :=
  Join[<|"Status" -> status, "Antiderivative" -> anti, "Residual" -> res, "Kind" -> kind,
    "n" -> n, "k" -> k, "R" -> R, "y" -> y, "Log" -> log|>, extra];

(* ---- driver: goursat_integrate ------------------------------------------- *)
goursatIntegrate[F0_, R0_, t_, p_, y_, depth_] := Module[
  {n, k, F, R, d, A, P, Nn, Ds, anti, Fred, log, j0, pre, part0, Fin, lg0, part, Fres,
   lg, o3, A2, P2, N2, Ds2, kind, res, sub, back, lvl2, status},
  {n, k} = nk[p];
  F = gK[F0]; R = Expand[R0];
  d = Exponent[R, t];
  If[!PolynomialQ[R, t] || Exponent[PolynomialGCD[R, D[R, t]], t] != 0,
    ggDecline["R must be a squarefree polynomial"]];
  If[!((n == 2 && MemberQ[{3, 4}, d]) || (n == 3 && MemberQ[{2, 3}, d]) ||
       (n == 4 && quarticBinomial[R, t] =!= None)),
    ggDecline["unsupported radicand"]];
  ggVerbose[1, "reduction of Integral F dt/y^" <> ToString[k] <> " on y^" <> ToString[n] <> " = R" <>
      If[depth > 0, " (second level, depth " <> ToString[depth] <> ")", ""],
    "kind" -> Switch[n, 2, "Sqrt (genus 1: deg R = " <> ToString[d] <> ")", 3, "Cbrt (deg R = " <> ToString[d] <> ")", _, "Qrt (binomial quartic)"],
    "R" -> R, "F" -> F];

  {A, P, Nn, Ds} = stage["hermite", hermite[F, R, t, n, k]];
  anti = A y^(n - k);
  Fred = gK[P + Nn/Ds];
  ggVerbose[1, "Hermite reduction (Hermite.m): F dt/y^k = d(A y^(n-k)) + (P + N/Ds) dt/y^k",
    "A" -> A, "reduced P + N/Ds" -> Fred];
  log = {<|"hermiteAlgebraicPart" -> A, "hermiteReduced" -> Fred|>};
  If[Fred === 0, Return[mkResult["elementary", anti, 0, "zero", n, k, R, y, log], Module]];

  Which[
    n == 2,
      (* j = 0: Goursat's order-3 substitutions.  The eigencomponent is peeled off *)
      (* before the Klein-group step (simplest output) and again from the          *)
      (* V4-invariant residual (where one order-3 element stands for all).         *)
      j0 = isZero[quarticI[R, t]];
      pre = If[j0, order3Reduce[Fred, R, t, y], None];
      {part0, Fin, lg0} = If[pre === None, {0, Fred, {}}, pre];
      {part, Fres, lg} = If[Fin =!= 0, stage["sqrtReduce", sqrtReduce[Fin, R, t, y]], {0, Fin, {}}];
      part = part0 + part; lg = Join[lg0, lg];
      Which[
        j0 && pre === None,
          AppendTo[lg, <|"note" -> "j = 0 but no rational branch point: order-3 reduction not attempted"|>],
        j0 && Fres =!= 0,
          o3 = order3Reduce[Fres, R, t, y];
          part = part + o3[[1]]; Fres = o3[[2]]; lg = Join[lg, o3[[3]]]],
    n == 3,
      {part, Fres, lg} = stage["cbrtReduce", cbrtReduce[Fred, R, t, y, k]],
    True,
      {part, Fres, lg} = stage["qrtReduce", qrtReduce[Fred, R, t, y, k]]];
  anti = anti + part;
  log = Join[log, lg];
  ggVerbose[1, "symmetry reduction done", "pieces" -> Length[lg], "residual F~ (invariant part)" -> Fres];

  {A2, P2, N2, Ds2} = stage["hermite (residual)", hermite[Fres, R, t, n, k]];
  kind = classifyReduced[P2, N2, R, t, n, k];
  res = gK[P2 + N2/Ds2];
  ggVerbose[1, "Hermite reduction of the residual and its kind", "A" -> A2, "reduced residual" -> res,
    "kind" -> kind <> Switch[kind, "zero", " (elementary)", "second-kind", " (not exact, no residues: a certificate of non-elementarity)",
                                   _, " (residues: a torsion question)"]];

  (* second level: the residual is again a Goursat (square-root) integral *)
  If[secondLevelQ[] && kind === "third-kind" &&
     ((n == 2 && depth < maxDepth[]) || n == 3) && !specialisedUndecidedQ[Fres, R, t, y, n, k, depth],
    {sub, back, lvl2} = If[n == 2, sqrtSecondLevel[Fres, R, t, y, depth],
                                   cbrtSecondLevel[Fres, R, t, y, k]];
    AppendTo[log, <|"secondLevel" -> sub["Status"], "PhiResidual" -> lvl2["Reduction"]["Residual"]|>];
    ggVerbose[1, "second level: the residual as a new Goursat integral", "status" -> sub["Status"], "residual" -> sub["Residual"]];
    If[sub["Status"] =!= "undecided",
      anti = stage["tidy (second level)",
        tidy[anti, R, t, y, n] + tidyArgs[sub["Antiderivative"] /. back, R, t, y, n]];
      If[sub["Status"] === "elementary",
        Return[mkResult["elementary", anti, 0, "zero", n, k, R, y, log, <|"Level2" -> lvl2|>], Module]];
      Return[mkResult["non-elementary", anti, gK[Fres], sub["Kind"], n, k, R, y, log, <|"Level2" -> lvl2|>], Module]]];

  anti = stage["tidy", tidy[anti + A2 y^(n - k), R, t, y, n]];
  status = Switch[kind, "zero", "elementary", "second-kind", "non-elementary", _, "undecided"];
  ggVerbose[1, "verdict of the reduction", "status" -> status];
  mkResult[status, anti, res, kind, n, k, R, y, log, If[AssociationQ[lvl2], <|"Level2" -> lvl2|>, <||>]]];

(* ---- parameters at the second level ----------------------------------------- *)
(* Over Q(params) the second level is a chain of multiplication-by-2 descents   *)
(* whose integrands grow at every step: (2 - (k + 1) t)/((1 - (k + 1) t)        *)
(* (t (1 - t)(1 - k t))^(2/3)) reached a 7000-leaf residual at depth 2 and ran   *)
(* the stage's 30 s budget out, to end undecided.  The verdict of the generic   *)
(* problem is that of almost every specialisation: if the residue divisor is    *)
(* torsion over Q(params), it stays torsion (of an order dividing) at every     *)
(* parameter value where the curve and the poles stay distinct.  So the second  *)
(* level is first run at two parameter values; when both end undecided the     *)
(* parametric one is not attempted and the reduction ends undecided -- a        *)
(* decline, never an answer or a certificate.  A specialisation that degenerates *)
(* (R no longer squarefree, a pole on the branch locus) or fails is no evidence, *)
(* and the parametric second level runs as before.                             *)
specialisationValues[] := {{7/11, 13/5, -5/3, 11/7, 3/13}, {-9/7, 17/19, 5/2, -2/11, 23/9}};

specialisedUndecidedQ[Fres_, R_, t_, y_, n_, k_, depth_] := Module[{ps, verdicts},
  ps = Complement[Cases[Variables[{Fres, R}], _Symbol], {t, y}];
  If[ps === {} || Length[ps] > 5, Return[False, Module]];
  verdicts = Table[
    With[{rules = Thread[ps -> Take[vals, Length[ps]]]},
      Module[{Fs = gK[Fres /. rules], Rs = Expand[R /. rules], r},
        r = If[!PolynomialQ[Rs, t] || Exponent[Rs, t] != Exponent[R, t] ||
               Exponent[PolynomialGCD[Rs, D[Rs, t]], t] != 0 || Fs === 0,
          "degenerate",
          Quiet[Internal`CPUTimeConstrained[Catch[
            (If[n == 2, sqrtSecondLevel[Fs, Rs, t, y, depth], cbrtSecondLevel[Fs, Rs, t, y, k]][[1]])["Status"],
            "GoursatFail"], 10, "timeout"]]];
        r]],
    {vals, specialisationValues[]}];
  AllTrue[verdicts, # === "undecided" &]];

(* ---- front end: integrate_algebraic ---------------------------------------- *)
radicalsOf[e_, t_] := Union[Cases[e, Power[b_, q_Rational] /; !FreeQ[b, t], {0, Infinity}]];

integrateAlgebraic[expr_, t_] := Module[
  {rads, n, bases, R, y, y2, E1, cs, anti, resid = 0, parts = {}, stat = {}, r, rad, status},
  rads = radicalsOf[expr, t];
  (* the domain Q(t)(R^(1/n)): no call of t other than the radicals *)
  If[rads === {} && !ratFunQ[expr, {t}],
    ggDecline["not a rational function of the variable"]];
  If[rads === {},
    ggVerbose[1, "classification", "a rational function of " <> ToString[t] <> ": rational integration only"];
    Return[<|"Status" -> "elementary", "Antiderivative" -> ratInt[gK[expr], t],
             "Residual" -> 0, "Parts" -> {}|>, Module]];
  n = LCM @@ (Denominator[#[[2]]] & /@ rads);
  If[!MemberQ[{2, 3, 4}, n], ggDecline["only square, cube and fourth roots"]];
  bases = Union[Expand[#[[1]]] & /@ rads];
  If[Length[bases] != 1 || !PolynomialQ[First[bases], t],
    ggDecline["need a single polynomial radicand"]];
  R = First[bases];
  E1 = expr /. Power[b_, q_Rational] /; !FreeQ[b, t] :> y^(q n);
  If[radicalsOf[E1, t] =!= {},
    ggDecline["radical left after substitution"]];
  If[!ratFunQ[E1, {t, y}],
    ggDecline["not in Q(x, R^(1/n)): a non-algebraic function of the variable"]];
  cs = CoefficientList[stage["normalize", normalizeAlgebraic[E1, R, t, y, n]], y];
  cs = Join[cs, ConstantArray[0, n - Length[cs]]];
  ggVerbose[1, "classification (Q(x, R^(1/n)))",
    "type" -> Switch[n, 2, "Sqrt", 3, "Cbrt", _, "Qrt"], "n" -> n, "R" -> R, "deg R" -> Exponent[R, t],
    "eigencomponents y^j with nonzero coefficient" -> Select[Range[0, n - 1], cs[[# + 1]] =!= 0 &]];
  anti = ratInt[gK[cs[[1]]], t];
  Do[If[cs[[j + 1]] =!= 0,
       If[n == 4 && j == 2,
         (* y^2 = sqrt(R): a square-root integral *)
         r = goursatIntegrate[gK[cs[[j + 1]] R], R, t, 1/2, y2, 0];
         anti += r["Antiderivative"] /. y2 -> y^2;
         resid += r["Residual"]/y^2,
         r = goursatIntegrate[gK[cs[[j + 1]] R], R, t, (n - j)/n, y, 0];
         anti += r["Antiderivative"];
         resid += r["Residual"]/y^(n - j)];
       AppendTo[parts, r]; AppendTo[stat, r["Status"]]],
     {j, 1, n - 1}];
  status = Which[MemberQ[stat, "non-elementary"], "non-elementary",
                 MemberQ[stat, "undecided"], "undecided",
                 True, "elementary"];
  ggVerbose[1, "verdict of the integrand", "status" -> status, "residual" -> resid];
  rad = R^(1/n);
  <|"Status" -> status, "Antiderivative" -> (anti /. y -> rad),
    "Residual" -> (resid /. y -> rad), "Parts" -> parts, "R" -> R, "n" -> n, "y" -> y, "t" -> t,
    "AntiderivativeY" -> anti, "ResidualY" -> resid|>];

(* ---- public API ------------------------------------------------------------ *)
catchG[e_] := Catch[e, "GoursatFail"];
SetAttributes[catchG, HoldAll];

GoursatReduce[F_, R_, t_Symbol, p_] := Module[{y, r},
  r = catchG[goursatIntegrate[F, R, t, p, Symbol["GeneralisedGoursat`y"], 0]];
  If[MatchQ[r, _ggFail], $Failed, r]];

GoursatIntegrateAlgebraic[f_, t_Symbol] := Module[{r},
  r = catchG[integrateAlgebraic[f, t]];
  If[MatchQ[r, _ggFail], $Failed, r]];

GoursatVerify[res_Association, F_, t_Symbol] := verifyResult[res, F, t];
GoursatVerifyExpr[res_Association, f_, t_Symbol] := verifyExprResult[res, f, t];

GoursatHermite[F_, R_, t_Symbol, n_Integer, k_Integer] := catchG[hermite[F, R, t, n, k]];
GoursatClassify[P_, Nn_, R_, t_Symbol, n_Integer, k_Integer] := classifyReduced[P, Nn, R, t, n, k];
GoursatF0[F_, R_, t_Symbol] := catchG[goursatF0[F, R, t]];
GoursatInvolutions[R_, t_Symbol] := catchG[involutions[R, t]];
GoursatCubicCovariants[R_, t_Symbol] := cubicCovariants[R, t];
GoursatQuarticCovariants[R_, t_Symbol] := quarticCovariants[R, t];
GoursatDescend[g_, X_, t_Symbol, x_Symbol] := catchG[descend[g, X, t, x]];
GoursatCoords[F_, basis_List, X_, t_Symbol, x_Symbol] := catchG[coords[F, basis, X, t, x]];
GoursatNormalize[E_, R_, t_Symbol, y_Symbol, n_Integer] := catchG[normalizeAlgebraic[E, R, t, y, n]];
GoursatRationalIntegrate[rho_, m_Symbol] := catchG[ratInt[rho, m]];

(* The Integrate stage.  A verified antiderivative, a certified partial answer, *)
(* or $Failed (decline: out of shape, undecided, unverified).                   *)
GoursatIntegrate[f_, x_Symbol] := ggVerboseNest["GoursatIntegrate", Block[{$ggDefer = True, $ggDeferred = {}}, Module[{r, vd = False},
  r = stage["integrateAlgebraic", catchG[integrateAlgebraic[f, x]]];
  If[!AssociationQ[r], ggVerbose[1, "declined", "reason" -> If[MatchQ[r, _ggFail], r[[2]], r]]; Return[$Failed, Module]];
  (* The verdict is in.  An undecided reduction ends here, without integrating *)
  (* its pieces (RatInt.m, deferred integration).  Otherwise the answer is      *)
  (* verified before its pieces are integrated, by the chain rule (Verify.m,     *)
  (* verifyDeferred: an algebraic identity, where the closed form would put      *)
  (* logarithms and RootSums of the pieces to PossibleZeroQ), and the deferred   *)
  (* integrals are computed; the closed form is verified only if that failed.   *)
  If[MemberQ[{"elementary", "non-elementary"}, r["Status"]],
    vd = stage["verify (deferred)", verifyDeferred[r, f, x]];
    ggVerbose[1, "verification (Verify.m): chain rule on the deferred answer", "verified" -> vd,
      "deferred rational integrals" -> Length[$ggDeferred]];
    r = stage["integrate pieces", catchG[resolveAnswer[r]]];
    If[!AssociationQ[r], ggVerbose[1, "declined", "reason" -> "a deferred rational integral failed"]; Return[$Failed, Module]];
    ggVerbose[1, "map back: the rational integrals in the uniformisers, read in x", "antiderivative" -> r["Antiderivative"],
      "leaves" -> LeafCount[r["Antiderivative"]]]];
  Switch[r["Status"],
    "elementary",
      If[vd || ggVerboseCheck[stage["verify", verifyExprResult[r, f, x]]],
        publicBinders[r["Antiderivative"]], ggVerbose[1, "declined", "reason" -> "the answer does not verify"]; $Failed],
    "non-elementary",
      If[vd || ggVerboseCheck[stage["verify", verifyExprResult[r, f, x]]],
        {"not elementary", publicBinders[r["Antiderivative"]], r["Residual"]}, ggVerbose[1, "declined", "reason" -> "the partial answer does not verify"]; $Failed],
    _, ggVerbose[1, "declined", "reason" -> "undecided: a third-kind residual (a torsion question the reduction does not settle)",
        "residual" -> r["Residual"]]; $Failed]]]];

ggVerboseCheck::usage = "ggVerboseCheck[v] is v, the verdict of the formal-derivative verification of the closed form (Verify.m, verifyExprResult); with the trace on it is printed.";
ggVerboseCheck[v_] := (ggVerbose[1, "verification (Verify.m): formal derivative of the closed form on y^n = R", "verified" -> TrueQ[v]]; v);

(* The verified answer of GoursatIntegrate as presented (Present.m).  Called  *)
(* by Integrate's stage after the reduction's budget, under a budget of its     *)
(* own (src/calculus/integrate.c, gg_run), so that the presentation never costs *)
(* an answer.  Every candidate is checked again by the formal derivative on     *)
(* y^n = R (derivZeroQ), the residual of a partial answer included.            *)
GoursatPresent[f_, r_, x_Symbol] := ggVerboseNest["GoursatPresent", ggPresentBody[f, r, x]];
ggPresentBody::usage = "ggPresentBody[f, r, x] is the body of GoursatPresent[f, r, x].";
ggPresentBody[f_, r_, x_Symbol] := Module[{rads, n, R, y = Symbol["GeneralisedGoursat`y"], F, res, fy, toY, G},
  {F, res} = Which[MatchQ[r, {"not elementary", _, _}], {r[[2]], r[[3]]},
                   AtomQ[r] || ListQ[r] || !FreeQ[r, $Failed | Integrate], Return[r, Module],
                   True, {r, 0}];
  rads = radicalsOf[f, x];
  If[rads === {}, Return[r, Module]];
  n = LCM @@ (Denominator[#[[2]]] & /@ rads);
  R = Union[Expand[#[[1]]] & /@ rads];
  If[!MemberQ[{2, 3, 4}, n] || Length[R] =!= 1, Return[r, Module]];
  R = First[R];
  toY = Power[b_, q_Rational] /; !FreeQ[b, x] && Expand[b] === R :> y^(q n);
  fy = (f - res) /. toY;
  G = stage["present", ggPresent[f - res, F, x, Function[H, derivZeroQ[H /. toY, -fy, x, y, R, n]]]];
  ggVerbose[1, "presentation result", If[G === F, "unchanged", "kept: " <> ToString[LeafCount[F]] <> " -> " <> ToString[LeafCount[G]] <> " leaves"]];
  If[G === F, r, If[res === 0, G, {"not elementary", G, res}]]];

(* A bound variable the package made is renamed before the answer leaves it.   *)
(* The outer RootSum over a cubic field's conjugates (CubicField.m) is a       *)
(* Function[{v}, body] whose body holds an inner slot RootSum, so its parameter *)
(* cannot be a slot; v is a Module local, GeneralisedGoursat`Private`v$nnn, and *)
(* printed that way in the user's answer.  Each such parameter is renamed to a *)
(* fresh symbol in the user's context: the first of v, w, u, s, v1, v2, ...    *)
(* whose name occurs nowhere in the answer (so a parameter of the integrand is *)
(* never captured) and which carries no value.  An alpha-renaming: the answer  *)
(* it acts on has already been verified.                                       *)
publicBinders[e_] := Module[{ps, taken, rules = {}, ctx, cand},
  ps = Select[Union[Flatten[Cases[e, Function[{p__Symbol}, _] :> {p}, {0, Infinity}, Heads -> True]]],
              StringContainsQ[Context[#], "Private`"] &];
  If[ps === {}, Return[e, Module]];
  ctx = If[StringContainsQ[$Context, "Private`"], "Global`", $Context];
  taken = Union[SymbolName /@ Cases[e, _Symbol, {0, Infinity}, Heads -> True]];
  Do[
    cand = SelectFirst[Join[{"v", "w", "u", "s"}, Table["v" <> ToString[k], {k, 1, 64}]],
      !MemberQ[taken, #] && !(ValueQ @@ ToExpression[ctx <> #, InputForm, Hold]) &, None];
    If[cand === None, Return[e, Module]];
    AppendTo[taken, cand];
    AppendTo[rules, p -> Symbol[ctx <> cand]],
    {p, ps}];
  e /. rules];

(* Is there anything for tidy to do: algebraic terms to combine (the rational   *)
(* pieces of a resolved answer can cancel to 0), or a logarithm argument with y *)
(* in a denominator (a second-level back-substitution)?  A first-level answer   *)
(* has neither, and its tidy only re-evaluated it (0.1 s over Q(k)(I Sqrt[3])). *)
needsTidyQ[ay_, y_] := Module[{terms = If[Head[ay] === Plus, List @@ ay, {ay}]},
  Count[terms, tm_ /; !transcendentalQ[tm]] > 1 ||
  !FreeQ[Cases[ay, (Log | ArcTan | ArcTanh | ArcCot | ArcCoth)[a_] :> a, {0, Infinity}],
         Power[b_, e_?Negative] /; !FreeQ[b, y]]];

(* An integrateAlgebraic result with its deferred integrals computed, the     *)
(* logarithm arguments brought to normal form (the tidy step the reduction     *)
(* applied to the pieces before they were deferred).                          *)
resolveAnswer[r_] := Module[{ay, n = r["n"], R = r["R"], y = r["y"]},
  If[!KeyExistsQ[r, "AntiderivativeY"],
    Return[Append[r, "Antiderivative" -> resolveDeferred[r["Antiderivative"]]], Module]];
  ay = resolveDeferred[r["AntiderivativeY"]];
  If[ay =!= r["AntiderivativeY"] && needsTidyQ[ay, y],
    ay = stage["tidy (resolved)", tidy[ay, R, r["t"], y, n]]];
  Join[r, <|"AntiderivativeY" -> ay, "Antiderivative" -> (ay /. y -> R^(1/n))|>]];

(* -------------------------------------------------------------------------- *)
(* GeneralisedGoursat`ElementaryIntegralQ[f, x] -- the decision predicate of  *)
(* the method, as Risch`ElementaryIntegralQ is of the transcendental Risch    *)
(* algorithm.  True: Integrate`GeneralisedGoursat (Method ->                  *)
(* "GeneralisedGoursat") returned an antiderivative, verified exactly by      *)
(* formal differentiation.  False: it returned {"not elementary", partial,    *)
(* residual} -- f = D[partial, x] + residual with the residual a non-zero     *)
(* Hermite-reduced differential of the second kind, verified the same way, so *)
(* the integral of f is not elementary either.  $Failed (a decline, an        *)
(* undecided third-kind residual, a failed verification, or the expiry of     *)
(* Integrate`$GeneralisedGoursatBudget) is no verdict: an                     *)
(* ElementaryIntegralQ::undec message, and the call stays unevaluated.  The   *)
(* usage and the Protected attribute are set in C (src/calculus/integrate.c), *)
(* where a builtin loads this package on the first call, so                   *)
(* ?GeneralisedGoursat`ElementaryIntegralQ works before it is loaded.  Every  *)
(* name is written in full: a bare ElementaryIntegralQ read here could resolve *)
(* to another method's predicate.                                             *)
(* -------------------------------------------------------------------------- *)
Unprotect[GeneralisedGoursat`ElementaryIntegralQ];
GeneralisedGoursat`ElementaryIntegralQ::undec =
  "Cannot decide elementary integrability of `1` with respect to `2` by the generalised Goursat reduction: `3`.";
ggEIQVerdict::usage = "ggEIQVerdict[f, x] is True (Integrate`GeneralisedGoursat[f, x] returned an antiderivative), False (it returned a non-elementarity certificate) or None after an ElementaryIntegralQ::undec message (no verdict).";
ggEIQVerdict[f_, x_Symbol] := Module[{r = Quiet[Integrate`GeneralisedGoursat[f, x]]},
  Which[
    MatchQ[r, {"not elementary", _, _}], False,
    (* any atom is a decline, as for the Method stage (gg_answer): $Failed *)
    (* may come back context-qualified                                     *)
    !ListQ[r] && !AtomQ[r] &&
      FreeQ[r, Integrate`GeneralisedGoursat | GeneralisedGoursat`GoursatIntegrate | Integrate | $Failed | $Aborted], True,
    True,
      Message[GeneralisedGoursat`ElementaryIntegralQ::undec, f, x,
        "declined, undecided (a residual of the third kind) or out of budget"];
      None]];
GeneralisedGoursat`ElementaryIntegralQ[f_, x_Symbol] := With[{v = ggEIQVerdict[f, x]}, v /; BooleanQ[v]];
Protect[GeneralisedGoursat`ElementaryIntegralQ];

End[];
EndPackage[];
