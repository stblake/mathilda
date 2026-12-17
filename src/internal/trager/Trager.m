(* ::Package:: *)

(* ========================================================================== *)
(* Trager.m -- Trager's algorithm for integrating algebraic functions over a  *)
(*             simple radical extension, with Kauers' heuristic as an          *)
(*             alternative engine for the logarithmic part.                   *)
(*                                                                            *)
(* Integrate[f, x, Method -> "Trager"]        (complete algorithm)            *)
(* Integrate[f, x, Method -> "TragerKauers"]  (Kauers 2008 log-part heuristic)*)
(*                                                                            *)
(* Scope.  f is a rational function of x and ONE radical r(x)^(1/n), r in     *)
(* Q(x), with rational coefficients (several powers of the same radicand are  *)
(* allowed: Sqrt[x] and x^(1/3) are both powers of x^(1/6)).                  *)
(*                                                                            *)
(* References.                                                                *)
(*   [T]  B. M. Trager, "Integration of Algebraic Functions", Ph.D. thesis,   *)
(*        MIT, 1984.  Section and page numbers below are the PRINTED ones.    *)
(*   [B]  M. Bronstein, "Symbolic Integration Tutorial", ISSAC'98.            *)
(*   [K]  M. Kauers, "Integration of algebraic functions: a simple heuristic  *)
(*        for finding the logarithmic part", ISSAC 2008.                      *)
(*                                                                            *)
(* Architecture (one file per stage; every function carries a ::usage         *)
(* docstring).                                                                *)
(*                                                                            *)
(*   Common.m      failure protocol, small predicates                         *)
(*   Field.m       coefficient fields Q, Q(theta), GF(p) and polynomial       *)
(*                 arithmetic over them (division, extended gcd, linear       *)
(*                 algebra)                                                   *)
(*   Constants.m   a general number field of constants (nested radicals,   *)
(*                 Root, AlgebraicNumber): generators, tower basis           *)
(*   Validate.m    radical detection, the canonical form f = Sum a_i(x) y^i   *)
(*   Reduce.m      absolute irreducibility of Y^m - G     [T] Ch 3 Sec 3 p.39 *)
(*   Genus.m       Riemann-Hurwitz genus                  [T] Ch 2 Sec 4 p.29 *)
(*   Basis.m       integral basis w_i = Y^i/d_i           [T] Ch 2 Sec 5 p.30 *)
(*   Arithmetic.m  arithmetic in K(x)[Y]/(Y^m - G) on that basis              *)
(*   Shift.m       move infinity to a finite point        [T] Ch 4 Sec 1 p.44 *)
(*   Hermite.m     algebraic Hermite reduction            [T] Ch 4 Sec 2 p.44 *)
(*   Residues.m    residues, their Q-basis, residue field [T] Ch 5 Sec 2 p.56 *)
(*   Normalize.m   Hermite normal form over K[x] and normalisation at         *)
(*                 infinity                               [T] Ch 2 Sec 3 p.27 *)
(*   Ideal.m       fractional ideals = divisors           [T] Ch 5 Sec 3 p.59 *)
(*   PrincipalGen.m principality test                     [T] Ch 6 Sec 1 p.64 *)
(*   Jacobian.m    reduced divisor classes: constant-size class arithmetic   *)
(*                 at a single rational place at infinity                    *)
(*   TorsionModP.m order of a divisor class by reduction  [T] Ch 6 Sec 2-3    *)
(*                 modulo two primes                          pp.66-70        *)
(*   TragerLogTerms.m  logarithmic part, Trager's construction                *)
(*   KauersLogTerms.m  logarithmic part, Kauers' Groebner heuristic           *)
(*   LogToArcTan.m conjugate logarithm pairs -> ArcTan                        *)
(*   Pipeline.m    the per-component driver and the public entry point        *)
(*   LogDerivative.m  f = Sum c u'/u read off the denominator, before the    *)
(*                 component split                                            *)
(*                                                                            *)
(* Design: the y^i components are integrated separately.  For a simple       *)
(* radical, f = Sum_i a_i(x) y^i is elementary iff every a_i y^i dx is, and   *)
(* the algebraic part of the integral of a_i y^i is v_i(x) y^i ([T] Appendix  *)
(* A, p.74).  Each component a_i y^i is a rational function times the single  *)
(* generator Y = y^i/s(x) of the subfield Q(x, y^i), with Y^m = G(x),         *)
(* G squarefree-ish (every exponent < m) and absolutely irreducible.  Working  *)
(* there, every pole of the Hermite remainder at a branch place has residue   *)
(* zero ([T] Ch 5 Sec 4, pp.62-63), so every residue divisor is supported on  *)
(* unramified places and is the ideal (N Y - alpha E', B) of the integral     *)
(* closure, exactly.                                                          *)
(* ========================================================================== *)

LoadModule["mixed/KummerRadicals.m"];   (* KummerSplit, KummerIntegrate: products of flat radicals *)
LoadModule["algebraic/Unnest.m"];      (* UnnestRadicals: nested radicals to flat ones by changes of variable *)
LoadModule["algebraic/MethodVerbose.m"]; (* the stage trace shared with the other integration methods (Trager`$VerboseLevel) *)
BeginPackage["Trager`", {"Mathilda`", "KummerRadicals`"}];

TragerIntegrate::usage = "TragerIntegrate[f, x, method] integrates f, an algebraic function of x over Qbar, by Trager's algorithm: one radical r(x)^(1/n), r in Q(x), by the radical engine (Trager's simple radical extensions); several radicals (Kummer split, else a compositum curve), nested radicals (Unnest, then a plane curve) and real roots Surd[u, n] (as the principal radical, mapped back) by the same reductions and the general plane-curve engine; algebraic-number constants and symbolic parameters in the constant field. method is \"Trager\" (the complete algorithm: divisors, principal generators, torsion orders by reduction modulo primes) or \"Kauers\" (Kauers' Groebner-basis heuristic for the logarithmic part). It returns
  an antiderivative                    -- verified exactly before it is returned;
  {\"not elementary\", reason}         -- a certificate that the integral is not elementary;
  {\"implementation incomplete\", reason} -- a site not implemented yet (docs/spec/builtins/calculus.md, \"Scope: Trager's algorithm over Qbar(x)\");
  {\"failed\", reason}                 -- no verdict (outside the class of algebraic functions, or an incomplete heuristic). A trailing rule \"AlgebraicPart\" -> \"BronsteinLazy\" finds an algebraic integral on the general-curve engine by Bronstein's lazy Hermite reduction (RR-3562), without the integral basis; \"Trager\" (the default) builds the integral basis.";

TragerIntegrateCurve::usage = "TragerIntegrateCurve[f, {F, y}, x, method] integrates f(x, y) dx on the plane curve F(x, y) = 0 by the general engine: F irreducible, with rational or algebraic-number coefficients (declared as the constant field); a curve over Q that is irreducible but not absolutely irreducible is integrated over its constant field K0, and a curve reducible over Q declines (integralBasis), returning the antiderivative in x and y (checked by differentiation on the curve) or a failure list. TragerIntegrateCurve[a, x, m, G, method] integrates the single component a(x) Y dx on the curve Y^m = G(x), where G is a polynomial over Q whose irreducible factors all have multiplicity < m and Y^m - G is absolutely irreducible. It returns <|\"Algebraic\" -> v, \"Logs\" -> {{c, u}, ...}|> with the integral v + Sum c Log[u] (in x and the symbol Y), or a list {\"not elementary\", reason} / {\"failed\", reason} as TragerIntegrate does. A trailing rule \"AlgebraicPart\" -> \"BronsteinLazy\" finds an algebraic integral on the general-curve engine by Bronstein's lazy Hermite reduction (RR-3562), without the integral basis; \"Trager\" (the default) builds the integral basis.";

$GeneralCurves::usage = "Trager`$GeneralCurves controls the general-curve engine (Trager's algorithm on an arbitrary plane curve, src/internal/trager/GeneralPipeline.m), which runs only after the simple-radical, Kummer and Unnest routes decline: True or False force it on or off; Automatic (the default) enables it under a pinned Method -> \"Trager\" and at the Automatic cascade's nested-radical stage (inside its CPU budget $TragerCascadeBudget, never resumed).";
$LastEngine::usage = "Trager`$LastEngine is \"Radical\" or \"General\": the engine of the last TragerIntegrate / TragerIntegrateCurve call that reached one (a diagnostic for tests).";
If[!ValueQ[$GeneralCurves], $GeneralCurves = Automatic];
$VerboseLevel::usage = "Trager`$VerboseLevel traces Trager's algorithm as Integrate[f, x, Method -> \"Trager\"], \"TragerKauers\" or the Automatic cascade's Trager stages run it. False or 0 (the default): no output. True or 1: each stage with its key results (route, image, canonical form, genus, shift, Hermite reduction, residue polynomial, construction of the log part, torsion orders and certificates, verification, back-substitution, presentation, answer), indented by the descent depth, with the CPU seconds of each stage; long values cut to a leaf-count summary. 2: also the intermediate objects (integral bases, ideals, the torsion search per prime, presentation attempts with leaf counts), every value in full. A failure prints its class, its reason (a NonElementary certificate) and the stage that threw it. Output by Print; the answer is the same at every level.";
If[!ValueQ[$VerboseLevel], $VerboseLevel = False];
$LastOutcome::usage = "Trager`$LastOutcome is the record of the last failure list a Trager call returned: <|\"Class\" -> \"NonElementary\" | \"Incomplete\" | \"Unimplemented\" | \"Decline\" | \"Internal\" | ..., \"Outside\" -> \"Bronstein\" | \"plain\" | None|> (None before any failure).";
If[!ValueQ[$LastOutcome], $LastOutcome = None];
TragerOutsideClass::usage = "TragerOutsideClass[] is \"Bronstein\" when the last Trager failure was a transcendental integrand (outside the class of algebraic functions; Method -> \"Bronstein\" takes Log/Exp towers), \"plain\" when the integrand is not an algebraic function at all (x^Sqrt[2], an unknown function of x, a denominator vanishing on a component), None otherwise. Read by Integrate`Trager for its Integrate::tragerclass warning.";
TragerOutsideClass[] := If[AssociationQ[$LastOutcome], $LastOutcome["Outside"], None];

GenericConditions::usage = "GenericConditions[f, F, x] is the list {c_1, ..., c_m} of polynomials in the parameters of f (the symbols other than x) such that F is an antiderivative of f at every parameter value where no c_i vanishes, F being one at the generic value: the poles of F's coefficients, the zeros of its radical of a parameter, and the parameter values where an atom of f or F (a radicand, a denominator, a logarithm's argument, a RootSum polynomial and the atoms of its summand) vanishes identically in x or changes its roots (Theorem C, src/internal/trager/Conditions.m). {} without parameters; None outside the scope of the theorem (a nested radical, more than one radical of the parameters): the generic convention stands.";

Begin["`Private`"];

(* Siblings are read INTO this private context, so their short function names *)
(* resolve to each other (a short private function name does not resolve      *)
(* through $ContextPath).  Order matters only for top-level side effects;      *)
(* none of these files has any.  No file assigns a top-level variable: a       *)
(* top-level variable in a LoadModule'd file lands in Global` (functions do    *)
(* not), so configuration values are zero-argument functions instead.          *)
LoadModule["trager/Common.m"];
LoadModule["trager/Field.m"];
LoadModule["trager/Constants.m"];
LoadModule["trager/Validate.m"];
LoadModule["trager/Reduce.m"];
LoadModule["trager/Genus.m"];
LoadModule["trager/Basis.m"];
LoadModule["trager/CurveGeneral.m"];
LoadModule["trager/ParamBasis.m"];      (* integral bases of general curves over Q(params), Round 2 *)
LoadModule["trager/Arithmetic.m"];
LoadModule["trager/Shift.m"];
LoadModule["trager/Hermite.m"];
LoadModule["trager/Residues.m"];
LoadModule["trager/Normalize.m"];
LoadModule["trager/LazyHermite.m"];    (* Bronstein's lazy Hermite reduction: suitable bases (RR-3562) *)
LoadModule["trager/Ideal.m"];
LoadModule["trager/PrincipalGen.m"];
LoadModule["trager/Jacobian.m"];
LoadModule["trager/TorsionModP.m"];
LoadModule["trager/TragerLogTerms.m"];
LoadModule["trager/KauersLogTerms.m"];
LoadModule["trager/LogToArcTan.m"];
LoadModule["trager/Pipeline.m"];
LoadModule["trager/ConstPoint.m"];     (* Theorem GC: certificates with algebraic constants beside parameters *)
LoadModule["trager/LogDerivative.m"];   (* the logarithmic-derivative screen before the component split *)
LoadModule["trager/GeneralPipeline.m"];
LoadModule["trager/TorsionGeneral.m"];   (* P7b: torsion on general curves by reduction mod p *)
LoadModule["trager/TuitmanK.m"];        (* Tuitman over a number field: the class number at a first prime (Theorem T') *)
LoadModule["trager/Surface.m"];
LoadModule["trager/Conditions.m"];   (* GenericConditions: the exceptional parameter locus of an answer *)

(* -------------------------------------------------------------------------- *)
(* Trager`ElementaryIntegralQ[f, x] -- the decision predicate of the method,  *)
(* as Risch`ElementaryIntegralQ is of the transcendental Risch algorithm.     *)
(* True: Integrate`Trager (Method -> "Trager") returned an antiderivative,    *)
(* verified exactly before it is returned.  False: it returned {"not          *)
(* elementary", reason}, a certificate.  Anything else -- "implementation     *)
(* incomplete", "failed", an unevaluated method call (a nested heavy method)  *)
(* -- is no verdict: an ElementaryIntegralQ::undec message, and the call      *)
(* stays unevaluated.  The usage and the Protected attribute are set in C     *)
(* (src/calculus/integrate.c), where a builtin loads this package on the     *)
(* first call, so ?Trager`ElementaryIntegralQ works before it is loaded.      *)
(* Every name is written in full: a bare ElementaryIntegralQ read here could   *)
(* resolve to another method's predicate.                                     *)
(* -------------------------------------------------------------------------- *)
Unprotect[Trager`ElementaryIntegralQ];
Trager`ElementaryIntegralQ::undec =
  "Cannot decide elementary integrability of `1` with respect to `2` by Trager's algorithm: `3`.";
tragerEIQVerdict::usage = "tragerEIQVerdict[f, x] is True (Integrate`Trager[f, x] returned an antiderivative), False (it returned a non-elementarity certificate) or None after an ElementaryIntegralQ::undec message (no verdict).";
tragerEIQVerdict[f_, x_Symbol] := Module[{r = Quiet[Integrate`Trager[f, x]]},
  Which[
    MatchQ[r, {"not elementary", __}], False,
    !ListQ[r] && FreeQ[r, Integrate`Trager | Trager`TragerIntegrate | Integrate | $Failed | $Aborted], True,
    True,
      Message[Trager`ElementaryIntegralQ::undec, f, x,
        If[MatchQ[r, {_String, _String, ___}], r[[1]] <> " (" <> r[[2]] <> ")", "no verdict"]];
      None]];
Trager`ElementaryIntegralQ[f_, x_Symbol] := With[{v = tragerEIQVerdict[f, x]}, v /; BooleanQ[v]];
Protect[Trager`ElementaryIntegralQ];


(* the whole library in the public context (Trager`Private`tragerExportLibrary, Common.m) *)
Trager`Private`tragerExportLibrary["Trager`", "Trager`Private`"];

End[];
EndPackage[];
