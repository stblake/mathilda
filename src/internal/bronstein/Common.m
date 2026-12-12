(* ::Package:: *)

(* ========================================================================== *)
(* Common.m -- the failure protocol and the package options.                  *)
(*                                                                            *)
(* Bronstein uses Trager's protocol unchanged (trager/Common.m): a stage that  *)
(* cannot continue throws tragerFail[class, reason, info] with tag            *)
(* "TragerFail" via throwNonElementary / throwDecline / throwInternal, and the *)
(* entry point catches it with catchTrager and maps it with failToList.  The  *)
(* rule that keeps certificates sound: throwNonElementary only where a        *)
(* theorem of [B] or [T] proves non-elementarity AND every sub-decision it     *)
(* rests on was itself certified (a Risch DE "NoSolution" from                *)
(* Risch`RischDECertified, never a $Failed).                                  *)
(* ========================================================================== *)

brOption::usage = "brOption[name] is the default value of an internal setting of the Bronstein package. \"SpecializationTries\": number of candidate specializations per round of the growing-height search; \"SpecializationHeight\": bound on the numerators of the first round of rationals substituted for x and the lower monomials (it doubles every round); \"SpecializationRounds\": rounds of the growing-height search before an Internal error; \"PresentationTime\": seconds for the real-form presentation and its re-verification (past it the exactly verified form is returned); \"ArcTanFormTime\": seconds ParallelMixedTower may take on the real ArcTan form of a transcendental part (brIntegrateArcTanForm).";
brOption["SpecializationTries"] = 12;
brOption["SpecializationHeight"] = 97;
brOption["SpecializationRounds"] = 8;
brOption["PresentationTime"] = 5;
brOption["SupportSplitLeaves"] = 20000;
brOption["SupportMergeTime"] = 4;
brOption["KernelSubstitutionTime"] = 3;   (* brKernelSubstitution: the algebraic integral in u = theta, theta a logarithm *)
brOption["KernelSubstitutionExpTime"] = 0.6;   (* ... theta an exponential: every 257 cM success closes in <= 0.31 s; cM-4-306, which Trager in u needs 2.5 s for, falls to the 1.8 s tower sooner *)
brOption["ArcTanFormTime"] = 20;

brCatch::usage = "brCatch[expr] evaluates expr and returns its value, or the tragerFail[...] object thrown by any stage inside it (Trager's catchTrager).";
SetAttributes[brCatch, HoldFirst];
brCatch[expr_] := catchTrager[expr];

brFailQ::usage = "brFailQ[e] is True when e is a tragerFail[...] object.";
brFailQ[e_] := tragerFailQ[e];

brFailTag::usage = "brFailTag[e] is {class, reason} of the tragerFail object e (class \"NonElementary\", \"Decline\" or \"Internal\"), or None when e is not one. Used by the unit suites to assert the exact failure.";
brFailTag[tragerFail[class_, reason_, _]] := {class, reason};
brFailTag[_] := None;

brWithParams::usage = "brWithParams[vars] is vars followed by the symbolic parameters tragerParams not already in it: the transcendental symbols of a coefficient field over the constant field Q(params) (Phase 4.4).";
brWithParams[vars_List] := Join[vars, Complement[tragerParams, vars]];

brFn::usage = "brFn[vars] is fieldFn over the symbols vars and the symbolic parameters (brWithParams). brFn[vars, t, mu] adjoins a root t of the monic mu(t): its embedding theta is the first Root of mu when mu is free of the parameters, else None (an element is then rendered over the orbit, never by its numeric value; Phase 4.4).";
brFn[vars_List] := fieldFn[brWithParams[vars]];
brFn[vars_List, t_Symbol, mu_] := fieldFn[brWithParams[vars],
  If[tragerParams === {} || FreeQ[mu, Alternatives @@ tragerParams],
    {t, mu, Root[Function[Evaluate[mu /. t -> #]], 1]},
    With[{mm = Collect[Together[mu/Coefficient[mu, t, Exponent[mu, t]]], t, Together]}, {t, mm, brParamRoot[mm, t]}]]];

brParamRoot::usage = "brParamRoot[mu, t] is an explicit root of the monic irreducible mu(t) over Q(params), in radicals, for the presentation of an element of Q(params)[t]/(mu) (any root will do: the identities of the field hold at every root, and the answer is verified): the root of a linear mu, c^(1/n) for a binomial t^n - c, the root (-b + Sqrt[b^2 - 4 c])/2 of a quadratic t^2 + b t + c; None otherwise (Phase 4.4).";
brParamRoot[mu_, t_Symbol] := Module[{n = Exponent[mu, t], cl = CoefficientList[mu, t]},
  Which[
    n === 1, Together[-cl[[1]]],
    n >= 2 && AllTrue[cl[[2 ;; n]], Together[#] === 0 &], Together[-cl[[1]]]^(1/n),
    n === 2, (-cl[[2]] + Sqrt[Together[cl[[2]]^2 - 4 cl[[1]]]])/2,
    True, None]];

(* -------------------------------------------------------------------------- *)
(* The verbose trace (Bronstein`$VerboseLevel, Bronstein.m): the stage trace  *)
(* shared by the integration methods (src/internal/algebraic/MethodVerbose.m) *)
(* under the name "Bronstein" -- the same levels, format, elision, CPU times   *)
(* and failure lines as Trager's.  Nesting is the shared rule: brVerboseNest   *)
(* is a MethodVerbose`TraceNest, so every method Bronstein calls (Trager's    *)
(* torsion search and presentation passes, a nested TragerIntegrate, the C    *)
(* Risch integrator and Risch DE, which read MethodVerbose`$TraceActive too)   *)
(* inherits its level and prints once, indented beneath it, under its own     *)
(* name; no other flag is raised.  Off (False or 0, the default) a site costs *)
(* two comparisons: brVerbose holds its arguments, brVerboseNest is its body. *)
(* No site changes a value the algorithm computes.                           *)
(* -------------------------------------------------------------------------- *)

brVerboseLevel::usage = "brVerboseLevel[] is the effective trace level of Bronstein`$VerboseLevel (MethodVerbose`TraceLevel: its own value or the level inherited from an enclosing traced run).";
brVerboseLevel[] := MethodVerbose`TraceLevel[Bronstein`$VerboseLevel];

brVerboseQ::usage = "brVerboseQ[level] is True when Bronstein`$VerboseLevel (or an enclosing traced run) reaches level (MethodVerbose`TraceOnQ).";
brVerboseQ[level_Integer] := MethodVerbose`TraceOnQ[Bronstein`$VerboseLevel, level];

brVerbose::usage = "brVerbose[level, stage, items...] prints a stage of the Bronstein trace with its items (\"label\" -> value, or a string) when the trace reaches level. HoldRest: nothing after level is evaluated while the trace is off. Returns Null.";
SetAttributes[brVerbose, HoldRest];
brVerbose[level_Integer, stage_, items___] := If[brVerboseQ[level], brVerbosePrint[stage, {items}]];

brVerbosePrint::usage = "brVerbosePrint[stage, items] prints one Bronstein trace stage: MethodVerbose`TraceEmit under the name Bronstein.";
brVerbosePrint[stage_, items_List] := MethodVerbose`TraceEmit["Bronstein", brVerboseLevel[], stage, items];

brVerboseNest::usage = "brVerboseNest[label, body] is body one trace level deeper (MethodVerbose`TraceNest under the name Bronstein): the methods body calls inherit the level and print beneath; with the trace on it ends with label's return value and, outermost, the total CPU time. With the trace off it is body. HoldRest.";
SetAttributes[brVerboseNest, HoldRest];
brVerboseNest[label_, body_] := MethodVerbose`TraceNest["Bronstein", Bronstein`$VerboseLevel, label, body];

brVerboseValue::usage = "brVerboseValue[level, stage, expr] evaluates expr, prints its value and leaf count under the stage at that trace level and returns it; with the trace off it is expr. HoldRest.";
SetAttributes[brVerboseValue, HoldRest];
brVerboseValue[level_Integer, stage_, expr_] := MethodVerbose`TraceValue["Bronstein", Bronstein`$VerboseLevel, level, stage, expr];

brVerboseTrager::usage = "brVerboseTrager[label, body] is body, a call into Trager's machinery (torsion orders, principal generators, the presentation passes); with a trace on, its lines are grouped one level deeper under the name Trager, ending with \"Trager: label returns\" (MethodVerbose`TraceNest). HoldRest.";
SetAttributes[brVerboseTrager, HoldRest];
brVerboseTrager[label_, body_] := MethodVerbose`TraceNest["Trager", Trager`$VerboseLevel, label, body];

brVerboseCheck::usage = "brVerboseCheck[f, F, x, what] is antiderivativeQ[f, F, x]; with the trace on it prints the verdict of that check of what (a string naming the answer checked).";
brVerboseCheck[f_, F_, x_Symbol, what_String] := If[!brVerboseQ[1], antiderivativeQ[f, F, x],
  With[{v = antiderivativeQ[f, F, x]},
    brVerbose[1, "verification of " <> what, "PossibleZeroQ[D[F, x] - f]" -> v, "leaves of F" -> LeafCount[F]]; v]];

brVerboseTower::usage = "brVerboseTower[T] prints the tower record T (brTower) at trace level 1: every monomial with its kind, kernel and derivation, the radical y^n = b, the shape and, for Shape A, theta; T itself is returned.";
brVerboseTower[T_] := (If[brVerboseQ[1] && AssociationQ[T],
  brVerbose[1, "tower (Tower.m, [B] Sec 1): k = Q(x)(t_1..t_r), theta, y^n = b",
    Sequence @@ MapThread[(MethodVerbose`TraceForm[#1, 1] <> " = " <> MethodVerbose`TraceForm[#2, 1] <> "   (" <> ToString[#3] <> ")") &,
      {T["syms"], T["kernels"], T["kinds"]}],
    "derivation" -> T["rules"],
    "radical {b, n}" -> If[AssociationQ[T["radical"]], {T["radical"]["b"], T["radical"]["n"]}, None],
    "shape" -> T["shape"], "theta" -> T["theta"]]]; T);

brVerboseRoute::usage = "brVerboseRoute[stage, expr] is expr, a route of the front end that returns None when it does not apply; with the trace on it prints the route and its value at level 1 when it answered (a value other than None), at level 2 when it declined. HoldRest.";
SetAttributes[brVerboseRoute, HoldRest];
brVerboseRoute[stage_, expr_] := If[!brVerboseQ[1], expr,
  With[{r = expr}, If[r === None, brVerbose[2, stage, "does not apply (None)"], brVerbose[1, stage, "value" -> r]]; r]];
