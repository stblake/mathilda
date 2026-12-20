(* ::Package:: *)

(* ========================================================================== *)
(* Bertrand.m -- Bertrand's algorithm for hyperelliptic integrals: Risch-     *)
(*               Trager integration on y^2 = f(x) with the divisor           *)
(*               arithmetic of Cantor (Mumford representations [a, b]).       *)
(*                                                                            *)
(* Integrate[f, x, Method -> "Bertrand"]   /   Integrate`Bertrand[f, x]       *)
(*                                                                            *)
(* Scope.  f a rational function of x and ONE square root Sqrt[b(x)], b in     *)
(* Q(x), whose curve has genus g >= 1 (deg of the squarefree part >= 3).      *)
(* An odd-degree model y^2 = f, deg f = 2g + 1, has one place at infinity;    *)
(* an even-degree f is moved to one by x = a + 1/t, a a rational root of f    *)
(* or, failing one, a root theta of its lowest-degree irreducible factor      *)
(* (the curve and everything after it is then over Q(theta)).  Symbolic      *)
(* parameters and algebraic constants in the integrand decline (Trager's      *)
(* package takes them).  Nested radicals go first through Trager's          *)
(* unnesting pre-pass (algebraic/Unnest.m, btUnnested in Pipeline.m): an     *)
(* image that is one square root of genus >= 1 is integrated here and the    *)
(* answer mapped back and verified.                                          *)
(*                                                                            *)
(* References.                                                                *)
(*   [Be] L. Bertrand, "On the implementation of a new algorithm for the      *)
(*        computation of hyperelliptic integrals", ISSAC '94, pp. 211-215.    *)
(*   [C]  D. G. Cantor, "Computing in the Jacobian of a hyperelliptic         *)
(*        curve", Math. Comp. 48 (1987) 95-101.                               *)
(*   [T]  B. M. Trager, "Integration of Algebraic Functions", Ph.D. thesis,   *)
(*        MIT, 1984 (printed page numbers).                                   *)
(*                                                                            *)
(* The algorithm ([Be] Sec 2.2, HypInt), with three departures:               *)
(*   1. Hermite reduction is the hyperelliptic specialisation (one extended   *)
(*      gcd per multiplicity, branch places included) and the reduction at   *)
(*      infinity by d(x^k y); a second-kind remainder at infinity is a       *)
(*      certificate ([Be] assumes deg P - deg Q < g after it).                *)
(*   2. The residues come in pairs +-r (the hyperelliptic involution), and   *)
(*      the divisor of -r is the conjugate [a, -b] of the divisor [a, b] of   *)
(*      r.  Each basis divisor D_i = E_i - sigma(E_i), E_i effective and      *)
(*      semi-reduced, built by Hensel lifting and CRT -- no reduction in      *)
(*      characteristic 0 at all.                                              *)
(*   3. "n E_i is principal" ([Be] step 4, NTimesDivi tracking the function) *)
(*      is ONE extended Euclidean algorithm on (A^n, B_n), B_n the Hensel     *)
(*      lift of B to A^n: its remainder of degree <= n deg A / 2 and cofactor *)
(*      give u + v y with u^2 - f v^2 = c A^n, or prove that none exists.     *)
(*      The log term is beta/n Log[(u + v y)/(u - v y)].                      *)
(* The torsion order is found by reduction modulo two good primes, with      *)
(* Cantor's composition and reduction over GF(p) and baby-step giant-step     *)
(* over the Weil bound.                                                      *)
(*                                                                            *)
(* Architecture: one file per stage, every function bt-prefixed and carrying  *)
(* a ::usage docstring.  The Trager package is loaded first and              *)
(* Trager`Private` is put on $ContextPath while the siblings are read, so its *)
(* field layer (kc, kExtGCD, kGCD, rc), residue field and Q-basis (residue-  *)
(* Field, qBasis), failure protocol (throwNonElementary, catchTrager,        *)
(* failToList) and presentation (realForm, tidyLog) are called by their short *)
(* names.  No file assigns a top-level variable (it would land in Global`):   *)
(* configuration values are zero-argument functions (btOption).               *)
(*                                                                            *)
(*   Common.m      options, small helpers                                    *)
(*   Mumford.m     Cantor's arithmetic over GF(p); Hensel lift, CRT and the   *)
(*                 principal generator over a number field                    *)
(*   Model.m       the integrand on an odd-degree model y^2 = f              *)
(*   Hermite.m     Hermite reduction (finite places and infinity)            *)
(*   Residues.m    residues, their Q-basis, the divisors E_i                 *)
(*   Torsion.m     good primes, orders mod p, the two-prime rule             *)
(*   LogPart.m     generators, log terms, the exact residual check           *)
(*   Orbit.m       the per-orbit log part for a large residue field          *)
(*   Pipeline.m    BertrandIntegrate                                         *)
(*   Data.m        BertrandData: the intermediate objects, for inspection     *)
(* ========================================================================== *)

LoadModule["trager/Trager.m"];
LoadModule["algebraic/MethodVerbose.m"];   (* the stage trace shared with the other integration methods *)
BeginPackage["Bertrand`", {"Mathilda`"}];

BertrandIntegrate::usage = "BertrandIntegrate[f, x] (or BertrandIntegrate[f, x, \"Cascade\"], the Automatic cascade's call, which declines a curve that needs a model over a number field so that Trager takes it) integrates f, a rational function of x and one square root Sqrt[b(x)] whose curve has genus >= 1, by Bertrand's algorithm (Risch-Trager with Cantor's divisor arithmetic on the hyperelliptic curve). It returns an antiderivative (verified), {\"not elementary\", reason} (a certificate), {\"implementation incomplete\", reason} (outside the hyperelliptic class), or {\"failed\", reason} (out of scope, or an internal error).";

$VerboseLevel::usage = "Bertrand`$VerboseLevel traces Bertrand's algorithm as Integrate[f, x, Method -> \"Bertrand\"] or the Automatic cascade's Bertrand stage runs it. False or 0 (the default): no output. True or 1: each stage with its key results and CPU seconds -- the hyperelliptic model (radicand, genus, the odd model and the Weierstrass point moved to infinity), Hermite reduction, the residues (residue polynomial, residue field, Q-basis, the basis divisors in Mumford representation), the log part (per-orbit construction, or the Q-basis construction, and the trace certificate), torsion by Cantor arithmetic (good primes, the order at each, the candidate order and its screen), the generators, the residual check, the candidates and their verification, the presentation (real form, continuity repair) -- indented by depth, long values cut to a leaf-count summary; Trager's shared machinery (canonical form, real form) prints under it. 2: also the intermediate objects (each good prime's reduced divisors, every value in full). A decline or a certificate prints its reason and the stage it came after. Trager`$VerboseLevel no longer traces Bertrand. Output by Print; the answer is the same at every level.";
If[!ValueQ[$VerboseLevel], $VerboseLevel = False];

(* Bertrand`BertrandData: the usage and Protected attribute are set in C (the
   symbol loads this package on its first call); the definition is in Data.m. *)

Begin["`Private`"];

(* Short names of Trager's routines resolve while the siblings are read.     *)
(* Every Bertrand definition is bt-prefixed, so no Trager symbol is           *)
(* (re)defined from here.                                                     *)
$ContextPath = Join[$ContextPath, {"Trager`", "Trager`Private`"}];

LoadModule["bertrand/Common.m"];
LoadModule["bertrand/Mumford.m"];
LoadModule["bertrand/Model.m"];
LoadModule["bertrand/Hermite.m"];
LoadModule["bertrand/Residues.m"];
LoadModule["bertrand/Torsion.m"];
LoadModule["bertrand/LogPart.m"];
LoadModule["bertrand/Orbit.m"];
LoadModule["bertrand/Pipeline.m"];
LoadModule["bertrand/Data.m"];

(* -------------------------------------------------------------------------- *)
(* Bertrand`ElementaryIntegralQ[f, x] -- the decision predicate of the method. *)
(* True: Integrate`Bertrand returned an antiderivative (verified).  False: it  *)
(* returned {"not elementary", reason}, a certificate.  Anything else is no    *)
(* verdict: an ElementaryIntegralQ::undec message, and the call stays         *)
(* unevaluated.  The usage and Protected attribute are set in C.              *)
(* -------------------------------------------------------------------------- *)
Unprotect[Bertrand`ElementaryIntegralQ];
Bertrand`ElementaryIntegralQ::undec =
  "Cannot decide elementary integrability of `1` with respect to `2` by Bertrand's algorithm: `3`.";
btEIQVerdict::usage = "btEIQVerdict[f, x] is True (Integrate`Bertrand[f, x] returned an antiderivative), False (it returned a non-elementarity certificate) or None after an ElementaryIntegralQ::undec message (no verdict).";
btEIQVerdict[f_, x_Symbol] := Module[{r = Quiet[Integrate`Bertrand[f, x]]},
  Which[
    MatchQ[r, {"not elementary", __}], False,
    !ListQ[r] && FreeQ[r, Integrate`Bertrand | Bertrand`BertrandIntegrate | Integrate | $Failed | $Aborted], True,
    True,
      Message[Bertrand`ElementaryIntegralQ::undec, f, x,
        If[MatchQ[r, {_String, _String, ___}], r[[1]] <> " (" <> r[[2]] <> ")", "no verdict"]];
      None]];
Bertrand`ElementaryIntegralQ[f_, x_Symbol] := With[{v = btEIQVerdict[f, x]}, v /; BooleanQ[v]];
Protect[Bertrand`ElementaryIntegralQ];

End[];
EndPackage[];
