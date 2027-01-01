(* ::Package:: *)

(* ========================================================================== *)
(* Bronstein.m -- Bronstein's algorithm for integrating mixed algebraic and   *)
(*                transcendental functions, restricted to ONE simple radical  *)
(*                over a Log/Exp tower.                                       *)
(*                                                                            *)
(* Integrate[f, x, Method -> "Bronstein"]   /   Integrate`Bronstein[f, x]     *)
(*                                                                            *)
(* Scope (BRONSTEIN_PLAN.md, "Scope").  Shape A: K = k(theta)(y), k = Q(x)    *)
(* (t_1..t_r) a transcendental Log/Exp tower, theta the top monomial, y^n =   *)
(* P(theta) with P depending on theta.  Shape B (radical at the bottom) is a  *)
(* later phase.  Everything else declines.                                    *)
(*                                                                            *)
(* References.                                                                *)
(*   [B]  M. Bronstein, "Integration of elementary functions", J. Symbolic    *)
(*        Computation 9 (1990) 117-173.  Page numbers are the JOURNAL ones    *)
(*        (the PDF page is the journal page - 116).                           *)
(*   [T]  B. M. Trager, "Integration of Algebraic Functions", Ph.D. thesis,   *)
(*        MIT, 1984, Appendix A (printed page numbers).                       *)
(*                                                                            *)
(* Architecture: one file per stage, every function br-prefixed (no clash     *)
(* with Trager's names) and carrying a ::usage docstring.  The Trager package *)
(* is loaded first and Trager`Private` is put on $ContextPath while the       *)
(* siblings are read, so its field / ideal / torsion routines (kc, hnf,       *)
(* principalGenerator, ...) are called by their short names.  No file assigns *)
(* a top-level variable (it would land in Global`): configuration values are  *)
(* zero-argument functions (brOption).                                        *)
(*                                                                            *)
(*   Common.m      failure protocol (Trager's), options                       *)
(*   RDE.m         tri-state Risch DE over the tower (Risch`RischDECertified) *)
(*   Tower.m       surface kernels -> monomials, radical, shape, flattening   *)
(*   Poly.m        k[theta]: content, normal/special split, derivation        *)
(*   Curve.m       canonical form over k(theta), component curves Y^m = G     *)
(*   LimitedIntegrate.m  integration in k: parametric / limited integration *)
(*   Hermite.m     Hermite reduction at the normal places                     *)
(*   AlgebraicPart.m  D b + s b = c over k(theta) (certified)                 *)
(*   Puiseux.m     expansions at theta = 0 and infinity (binomial series)     *)
(*   Special.m     reduction at the special places (exponential theta)        *)
(*   Residues.m    R(z) and the resultant criterion; special-place residues   *)
(*   Divisors.m    residue divisors over k(t), principal generators           *)
(*   Specialize.m  torsion order by specialization of k                       *)
(*   LogPart.m     log part, weight-1 projection, remainder                   *)
(*   Pipeline.m    components, reassembly, verification, BronsteinIntegrate  *)
(*                                                                            *)
(*   K0.m          Shape B: arithmetic in k0 = k(Y) and k0[theta]             *)
(*   BaseAlgebraic.m  Shape B, the component method (radical below the tower) *)
(*   RDEAlgebraic.m   the Risch DE over Q(x)(Y) ([B] Part 3)                  *)
(*   BaseCurve.m      Shape B, a kernel whose argument contains the radical   *)
(*   BaseTower.m      Shape B, two monomials over the curve (Phase 5 M1)      *)
(*   Hypertangent.m   Tan/Tanh as hypertangent monomials (before TrigToExp)   *)
(*                                                                            *)
(*   DField.m         algebraic functions at any level: the coefficient field *)
(*   GeneralCurve.m   one level K = k(th)(y) on the general curve engine      *)
(*   GeneralHermite.m Hermite reduction at the normal places                  *)
(*   GeneralResidues.m  R(z) and the resultant criterion (Prop. 2.9)          *)
(*   Places.m         Puiseux expansions over k at the special places         *)
(*   Oracles.m        parametric primitives and Risch equations in every field *)
(*   GeneralRDE.m     Theorem 2: the Risch equation on a general curve        *)
(*   GeneralLogPart.m  residues at the special places, logarithms, torsion    *)
(*   GeneralIntegrate.m  Theorem 1: the recursion over the tower              *)
(* ========================================================================== *)

LoadModule["trager/Trager.m"];
BeginPackage["Bronstein`", {"Mathilda`"}];

BronsteinIntegrate::usage = "BronsteinIntegrate[f, x] integrates f, an elementary function of x built from rational operations, logarithms, exponentials and algebraic functions at any level: one simple radical by its own routes, nested radicals, several radicals and radicals inside a logarithm or an exponential by the general engine (Bronstein 1990, Theorems 1 and 2; Bronstein`$GeneralCurves). It returns an antiderivative (verified), {\"not elementary\", reason} (a certificate), {\"implementation incomplete\", reason} (no verdict: a transcendental constant, or a branch not implemented yet), or {\"failed\", reason} (a non-elementary input, a resource bound, or an internal error).";

BronsteinScope::usage = "BronsteinScope[f, x] classifies the integrand f without integrating it: {\"implementation incomplete\", reason} when f is algebraic over an elementary tower but outside one simple radical extension (nested radicals, a non-cyclic radical compositum, a general algebraic function), or when the front end does not yet take an in-scope construct; \"InScope\" when the tower front end accepts f; \"NotApplicable\" when f has a non-elementary function, an approximate number, or no radical at all. The general engine may still decide an integrand classified as incomplete. The Automatic Integrate cascade asks it when every stage declined, to report Integrate::incomplete.";

Bronstein`$VerboseLevel::usage = "Bronstein`$VerboseLevel traces Bronstein's algorithm as Integrate[f, x, Method -> \"Bronstein\"], Integrate`Bronstein and the Automatic cascade's Bronstein stage run it. False or 0 (the default): no output. True or 1: each stage with its key results -- the front end (trigonometric rewrite, splits along radicals or reducible logarithms, kernel substitution), the tower (each monomial with its kind and derivation, the radical and the shape), the canonical form over k(theta) and each component's curve Y^m = G with its integral basis, Hermite reduction, the reduction at the special places, the residue polynomial and the resultant criterion, the log part (divisors, principality and torsion through Trager's machinery, indented beneath), the algebraic part and each Risch differential equation (its degree bound and case, printed by the Risch algorithm's trace), the parametric problems, verification, presentation and the answer -- indented by depth, with the CPU seconds of each stage; long values cut to a leaf-count summary. 2: also the intermediate objects, every value in full. A failure prints its class, its reason (a NonElementary certificate) and the stage that threw it. While it is on, every method Bronstein calls inherits its level (the shared trace, MethodVerbose.m): Trager's and the Risch algorithm's sub-stages print indented beneath Bronstein's, under their own names, each line once, without their own flags being set. Output by Print; the answer is the same at every level.";
If[!ValueQ[Bronstein`$VerboseLevel], Bronstein`$VerboseLevel = False];

Begin["`Private`"];

(* Short names of Trager's public and private routines resolve while the     *)
(* siblings are read.  Every Bronstein definition is br-prefixed, so no Trager *)
(* symbol is (re)defined from here.  A public name of another package that is *)
(* NOT on this path would silently become a new, undefined Bronstein`Private` *)
(* symbol (an unevaluated call): qualify such names (Risch`..., Integrate`...) *)
(* -- the suites assert that no capitalised symbol lands in this context.    *)
$ContextPath = Join[$ContextPath, {"Trager`", "Trager`Private`"}];

LoadModule["bronstein/Common.m"];
LoadModule["bronstein/RDE.m"];
LoadModule["bronstein/Tower.m"];
LoadModule["bronstein/Poly.m"];
LoadModule["bronstein/Curve.m"];
LoadModule["bronstein/LimitedIntegrate.m"];
LoadModule["bronstein/Hermite.m"];
LoadModule["bronstein/AlgebraicPart.m"];
LoadModule["bronstein/Puiseux.m"];
LoadModule["bronstein/Special.m"];
LoadModule["bronstein/Residues.m"];
LoadModule["bronstein/Divisors.m"];
LoadModule["bronstein/Specialize.m"];
LoadModule["bronstein/LogPart.m"];
LoadModule["bronstein/K0.m"];
LoadModule["bronstein/RDEAlgebraic.m"];
LoadModule["bronstein/BaseAlgebraic.m"];
LoadModule["bronstein/BaseCurve.m"];
LoadModule["bronstein/BaseTower.m"];
LoadModule["bronstein/Hypertangent.m"];
LoadModule["bronstein/DField.m"];
LoadModule["bronstein/GeneralCurve.m"];
LoadModule["bronstein/GeneralHermite.m"];
LoadModule["bronstein/GeneralResidues.m"];
LoadModule["bronstein/Places.m"];
LoadModule["bronstein/Oracles.m"];
LoadModule["bronstein/GeneralRDE.m"];
LoadModule["bronstein/GeneralLogPart.m"];
LoadModule["bronstein/GeneralIntegrate.m"];
LoadModule["bronstein/Pipeline.m"];

(* -------------------------------------------------------------------------- *)
(* Bronstein`ElementaryIntegralQ[f, x] -- the decision predicate of the method,  *)
(* as Risch`ElementaryIntegralQ is of the transcendental Risch algorithm.     *)
(* True: Integrate`Bronstein (Method -> "Bronstein") returned an            *)
(* antiderivative, verified before it is returned.  False: it returned {"not *)
(* elementary", reason}, a certificate.  Anything else -- "implementation     *)
(* incomplete", "failed", an unevaluated method call (a nested heavy method)  *)
(* -- is no verdict: an ElementaryIntegralQ::undec message, and the call      *)
(* stays unevaluated.  The usage and the Protected attribute are set in C     *)
(* (src/calculus/integrate.c), where a builtin loads this package on the     *)
(* first call, so ?Bronstein`ElementaryIntegralQ works before it is loaded.      *)
(* Every name is written in full: a bare ElementaryIntegralQ read here could   *)
(* resolve to Trager`ElementaryIntegralQ (Trager` is on this path), and the    *)
(* helper is br-prefixed for the same reason.                                 *)
(* -------------------------------------------------------------------------- *)
Unprotect[Bronstein`ElementaryIntegralQ];
Bronstein`ElementaryIntegralQ::usage = "Bronstein`ElementaryIntegralQ[f, x] decides whether f has an antiderivative elementary in x by Bronstein's algorithm (Method -> \"Bronstein\"): True when the method exhibits an elementary closed form (verified), False when it proves that none exists (residue and Risch-DE certificates on the tower of logarithms, exponentials and algebraic functions), and unevaluated, with an ElementaryIntegralQ::undec message, when the method has no verdict. Other symbols than x are parameters: the verdict is generic over Q(parameters).";
Bronstein`ElementaryIntegralQ::undec =
  "Cannot decide elementary integrability of `1` with respect to `2` by Bronstein's algorithm: `3`.";
brEIQVerdict::usage = "brEIQVerdict[f, x] is True (Integrate`Bronstein[f, x] returned an antiderivative), False (it returned a non-elementarity certificate) or None after an ElementaryIntegralQ::undec message (no verdict).";
brEIQVerdict[f_, x_Symbol] := Module[{r = Quiet[Integrate`Bronstein[f, x]]},
  Which[
    MatchQ[r, {"not elementary", __}], False,
    !ListQ[r] && FreeQ[r, Integrate`Bronstein | Bronstein`BronsteinIntegrate | Integrate | $Failed | $Aborted], True,
    True,
      Message[Bronstein`ElementaryIntegralQ::undec, f, x,
        If[MatchQ[r, {_String, _String, ___}], r[[1]] <> " (" <> r[[2]] <> ")", "no verdict"]];
      None]];
Bronstein`ElementaryIntegralQ[f_, x_Symbol] := With[{v = brEIQVerdict[f, x]}, v /; BooleanQ[v]];
Protect[Bronstein`ElementaryIntegralQ];


(* Bronstein`CheckCertificate -- replay a certificate's witness (Witness.m).  *)
Unprotect[Bronstein`CheckCertificate];
Bronstein`CheckCertificate::usage = "Bronstein`CheckCertificate[w] replays the proof witness w of a \"not elementary\" certificate (the \"Witness\" of Trager`$LastCertificate) with the independent checker of src/internal/trager/Witness.m: \"accepted\", {\"rejected\", why} or {\"undecided\", why}. Bronstein`CheckCertificate[] replays the witness of the last certificate; \"unwitnessed\" when that certificate came from a site without a witness yet, None when there was none. Integrate runs the same check before it reports a certificate: a rejected one is reported as an internal error, an undecided one as implementation incomplete.";
Bronstein`CheckCertificate[] := Which[
  !AssociationQ[Trager`$LastCertificate], None,
  Trager`$LastCertificate["Witness"] === None, "unwitnessed",
  True, Trager`Private`certificateCheck[Trager`$LastCertificate["Witness"]]];
Bronstein`CheckCertificate[w_Association] := Trager`Private`certificateCheck[w];
Protect[Bronstein`CheckCertificate];

(* the whole library in the public context (Trager`Private`tragerExportLibrary, Common.m) *)
Trager`Private`tragerExportLibrary["Bronstein`", "Bronstein`Private`"];

End[];
EndPackage[];
