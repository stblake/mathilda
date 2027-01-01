(* ::Package:: *)

(* ========================================================================== *)
(* Trager.m -- Trager's algorithm for integrating algebraic functions over a  *)
(*             simple radical extension, with Kauers' heuristic as an          *)
(*             alternative engine for the logarithmic part.                   *)
(*                                                                            *)
(* Integrate[f, x, Method -> "Trager"]        (complete algorithm)            *)
(* Integrate[f, x, Method -> "TragerKauers"]  (Kauers 2008 log-part heuristic)*)
(* Integrate[f, x, Method -> "Groebner"]      (the Groebner decision core)    *)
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
(*   GroebnerLogPart.m logarithmic part, the Groebner decision procedure on a *)
(*                 one-point model (Method -> "Groebner"; TragerKauers first) *)
(*   TraceIntegrals.m  logarithmic part from the trace integrals (Combot)     *)
(*   FactoredLogands.m orbit logands as products of small factors (Miller's  *)
(*                 doubling and adding) when the single logand is badly      *)
(*                 conditioned in machine arithmetic                          *)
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
LoadModule["algebraic/RootSumPresent.m"]; (* the real form, the continuity repair and their diagnostics (Trager`RealJumps, ...) *)
BeginPackage["Trager`", {"Mathilda`", "KummerRadicals`"}];

TragerIntegrate::usage = "TragerIntegrate[f, x, method] integrates f, an algebraic function of x over Qbar, by Trager's algorithm: one radical r(x)^(1/n), r in Q(x), by the radical engine (Trager's simple radical extensions); several radicals (Kummer split, else a compositum curve), nested radicals (Unnest, then a plane curve) and real roots Surd[u, n] (as the principal radical, mapped back) by the same reductions and the general plane-curve engine; algebraic-number constants and symbolic parameters in the constant field. method is \"Trager\" (the complete algorithm: divisors, principal generators, torsion orders by reduction modulo primes) or \"Kauers\" (Kauers' Groebner-basis heuristic for the logarithmic part). It returns
  an antiderivative                    -- verified exactly before it is returned;
  {\"not elementary\", reason}         -- a certificate that the integral is not elementary;
  {\"implementation incomplete\", reason} -- a site not implemented yet (docs/spec/builtins/calculus.md, \"Scope: Trager's algorithm over Qbar(x)\");
  {\"failed\", reason}                 -- no verdict (outside the class of algebraic functions, or an incomplete heuristic). A trailing rule \"AlgebraicPart\" -> \"BronsteinLazy\" finds an algebraic integral on the general-curve engine by Bronstein's lazy Hermite reduction (RR-3562), without the integral basis; \"Trager\" (the default) builds the integral basis.";

TragerIntegrateCurve::usage = "TragerIntegrateCurve[f, {F, y}, x, method] integrates f(x, y) dx on the plane curve F(x, y) = 0 by the general engine: F irreducible, with rational or algebraic-number coefficients (declared as the constant field); a curve over Q that is irreducible but not absolutely irreducible is integrated over its constant field K0, and a curve reducible over Q declines (integralBasis), returning the antiderivative in x and y (checked by differentiation on the curve) or a failure list. TragerIntegrateCurve[a, x, m, G, method] integrates the single component a(x) Y dx on the curve Y^m = G(x), where G is a polynomial over Q whose irreducible factors all have multiplicity < m and Y^m - G is absolutely irreducible. It returns <|\"Algebraic\" -> v, \"Logs\" -> {{c, u}, ...}|> with the integral v + Sum c Log[u] (in x and the symbol Trager`Y, the value of the key \"Y\"), or a list {\"not elementary\", reason} / {\"failed\", reason} as TragerIntegrate does. A trailing rule \"AlgebraicPart\" -> \"BronsteinLazy\" finds an algebraic integral on the general-curve engine by Bronstein's lazy Hermite reduction (RR-3562), without the integral basis; \"Trager\" (the default) builds the integral basis.";

$GeneralCurves::usage = "Trager`$GeneralCurves controls the general-curve engine (Trager's algorithm on an arbitrary plane curve, src/internal/trager/GeneralPipeline.m), which runs only after the simple-radical, Kummer and Unnest routes decline: True or False force it on or off; Automatic (the default) enables it under a pinned Method -> \"Trager\", for TragerIntegrate and TragerIntegrateCurve called outside every Integrate (a pinned request of the method, Integrate`InsideQ[] False), and at the Automatic cascade's nested-radical stage (inside its CPU budget $TragerCascadeBudget, never resumed); the cascade's early Trager stage leaves it to that stage.";
$LastEngine::usage = "Trager`$LastEngine is \"Radical\" or \"General\": the engine of the last TragerIntegrate / TragerIntegrateCurve call that reached one (a diagnostic for tests).";
If[!ValueQ[$GeneralCurves], $GeneralCurves = Automatic];
$VerboseLevel::usage = "Trager`$VerboseLevel traces Trager's algorithm as Integrate[f, x, Method -> \"Trager\"], \"TragerKauers\" or the Automatic cascade's Trager stages run it. False or 0 (the default): no output. True or 1: each stage with its key results (route, image, canonical form, genus, shift, Hermite reduction, residue polynomial, construction of the log part, torsion orders and certificates, verification, back-substitution, presentation, answer), indented by the descent depth, with the CPU seconds of each stage; long values cut to a leaf-count summary. 2: also the intermediate objects (integral bases, ideals, the torsion search per prime, presentation attempts with leaf counts), every value in full. A failure prints its class, its reason (a NonElementary certificate) and the stage that threw it. Output by Print; the answer is the same at every level.";
If[!ValueQ[$VerboseLevel], $VerboseLevel = False];
$LastOutcome::usage = "Trager`$LastOutcome is the record of the last failure list a Trager call returned: <|\"Class\" -> \"NonElementary\" | \"Incomplete\" | \"Unimplemented\" | \"Decline\" | \"Internal\" | ..., \"Outside\" -> \"Bronstein\" | \"plain\" | None|> (None before any failure).";
If[!ValueQ[$LastOutcome], $LastOutcome = None];
$LastCertificate::usage = "Trager`$LastCertificate is the record of the last \"not elementary\" certificate a Trager or Bronstein call let out (or stopped): <|\"Reason\" -> the certificate's reason, \"Witness\" -> its replayable witness (None for a site that has none yet), \"Check\" -> \"accepted\", \"unwitnessed\", {\"rejected\", why} or {\"undecided\", why}|>. A rejected certificate was reported as an internal error and an undecided one as implementation incomplete, never as \"not elementary\". Bronstein`CheckCertificate replays a witness again. None before the first certificate.";
If[!ValueQ[$LastCertificate], $LastCertificate = None];
TragerOutsideClass::usage = "TragerOutsideClass[] is \"Bronstein\" when the last Trager failure was a transcendental integrand (outside the class of algebraic functions; Method -> \"Bronstein\" takes Log/Exp towers), \"plain\" when the integrand is not an algebraic function at all (x^Sqrt[2], an unknown function of x, a denominator vanishing on a component), None otherwise. Read by Integrate`Trager for its Integrate::tragerclass warning.";
TragerOutsideClass[] := If[AssociationQ[$LastOutcome], $LastOutcome["Outside"], None];

GenericConditions::usage = "GenericConditions[f, F, x] is the list {c_1, ..., c_m} of polynomials in the parameters of f (the symbols other than x) such that F is an antiderivative of f at every parameter value where no c_i vanishes, F being one at the generic value: the poles of F's coefficients, the zeros of its radical of a parameter, and the parameter values where an atom of f or F (a radicand, a denominator, a logarithm's argument, a RootSum polynomial and the atoms of its summand) vanishes identically in x or changes its roots (Theorem C, src/internal/trager/Conditions.m). {} without parameters; None outside the scope of the theorem (a nested radical, more than one radical of the parameters): the generic convention stands.";

(* -------------------------------------------------------------------------- *)
(* Scoped settings and the good-prime log: the public way to run a library    *)
(* function under a changed internal setting, constant field or parameter     *)
(* list, and to watch the general engine's search for good primes, without   *)
(* naming a Trager`Private` symbol.  Defined after the library is loaded      *)
(* (below), each undone on every exit: normal, Abort, Throw, TimeConstrained. *)
(* -------------------------------------------------------------------------- *)
(* a reload (LoadModule again) redefines them *)
Unprotect[WithTragerOptions, WithConstants, WithParameters];
WithTragerOptions::usage = "WithTragerOptions[{\"name\" -> value, ...}, expr] evaluates expr with the internal settings TragerOption[\"name\"] set to the given values, and restores every setting on exit -- also when expr is left by Abort, Throw or a TimeConstrained timeout. The names are those TragerOption reads (\"LogDerivativeScreen\", \"CurveOwnLogand\", \"ModularPrincipalTest\", ...; Trager`TragerOptionNames[] lists them); an unknown name is a WithTragerOptions::unknown message and the result $Failed, expr unevaluated.";
WithTragerOptions::unknown = "`1` is not an internal setting of the Trager package (TragerOption).";
WithTragerOptions::spec = "`1` is not a list of rules \"name\" -> value.";
WithConstants::usage = "WithConstants[{c1, ...}, expr] evaluates expr with the algebraic constants c1, ... -- radicals of rational numbers such as Sqrt[2], 2^(1/3), other than I -- declared as the constant field Q(c1, ...) of the library functions, as TragerIntegrate declares the constants of an integrand while it integrates it: factorisations are over the field they generate, residue fields contain them, and reduction modulo p goes through one prime of degree 1 of that field (GfConstRoot) -- as TuitmanKLPolynomial, TragerFactorList, GfMod, ... read them. The declaration is undone on exit. WithConstants[{}, expr] is the default, the field Q.";
WithConstants::spec = "`1` is not a list of algebraic constants.";
WithParameters::usage = "WithParameters[{a, ...}, expr] evaluates expr with the symbols a, ... declared as the symbolic parameters of the library functions -- transcendental constants (D a = 0), so that the constant field is Q(a, ...) -- as TragerIntegrate declares the parameters of an integrand while it integrates it (ResidueMinimalPolynomial, the integral bases over Q(params), ...). The declaration is undone on exit. WithParameters[{}, expr] is the default, no parameters.";
WithParameters::spec = "`1` is not a list of symbols.";
$GoodPrimeLog::usage = "Trager`$GoodPrimeLog records the searches for good primes, of the radical engine and of the general-curve engine (the torsion of the residue divisors by reduction modulo primes, Theorem S). None (the default): no record, no cost. Set it to {} and every prime the search tries appends {p, reason}: reason is \"good\" when p is a good prime, otherwise why it is not -- \"bound\" (p <= n), \"constant\" or \"residue\" (a density condition), \"B\" (a finite condition), \"frame\", \"genus\", \"split\", \"degrees\" (derived conditions) or \"range\". \"frame\" does not say that p is inadmissible: the radical engine computes classes at a place over a root of G mod p of multiplicity prime to m (or over infinity when gcd(deg G, m) = 1), and passes over a prime without one. Trager`$GoodPrimeRecord is then the residue-divisor record of the last prime tried.";
If[!ValueQ[$GoodPrimeLog], $GoodPrimeLog = None];
$GoodPrimeRecord::usage = "Trager`$GoodPrimeRecord is the residue-divisor record (an Association: \"B\" the curve record with B[\"x\"], B[\"y\"] its variables, \"R\" the residue polynomial in \"Z\", \"roots\", \"degs\", \"coeffs\", ...) that the general engine's good-prime search reduced last while Trager`$GoodPrimeLog was a list; None otherwise. It is the public view of the record (goodPrimePublicRecord): the curve is the shifted model x = a + 1/z in the variables B[\"x\"] = Trager`z and B[\"y\"] = Trager`Y, the key \"Back\" maps them to the integrand's x and y, and its Unique symbols carry no session counter (Z, t).";
If[!ValueQ[$GoodPrimeRecord], $GoodPrimeRecord = None];

(* Public twins of the two reductions TragerIntegrate uses on several and on
   nested radicals, so that a session can show the pieces without another
   package's context.  Every name in full: KummerRadicals` is on the context
   path here, so a bare KummerSplit would be that package's symbol. *)
Unprotect[Trager`KummerSplit, Trager`KummerRationalize, Trager`UnnestRadicals];
Trager`KummerSplit::usage = "Trager`KummerSplit[f, x] writes f, rational in x and flat radicals b^e (b rational in x, free of radicals), as {{M, g, single}, ...} with f = Sum g M, g rational in x, M a radical monomial (1 for the rational part); single is True when M is the only monomial of its Kummer class, so that g M can be integrated through one radical. None when f has fewer than two radicands, a nested radical, or a radical sum in the denominator (Trager`KummerRationalize clears that first). Option \"ReduceExponents\" -> True reduces every radical exponent to [0, 1), the integer part going into the rational cofactor, so that monomials differing by a rational factor are one piece -- as TragerIntegrate does over Q(parameters); default False. The public twin of KummerRadicals`KummerSplit.";
Options[Trager`KummerSplit] = {"ReduceExponents" -> False};
Trager`KummerRationalize::usage = "Trager`KummerRationalize[f, x] writes f, rational in x and flat radicals, with a denominator free of radicals, f = N/d (d in Q(x), N a polynomial in the radicals s_b = b^(1/q_b) of degree < q_b in each), the denominator inverted in the Kummer ring one radical at a time: an identity of functions for principal values. f itself when its denominator has no radical; None when f has fewer than two radicands, a nested radical, or a denominator that is a zero divisor in the ring. The public twin of KummerRadicals`KummerRationalize.";
Trager`UnnestRadicals::usage = "Trager`UnnestRadicals[f, x] rewrites f, an algebraic function of x with nested radicals, by exact changes of variable x = phi(u) (flattening of Moebius radicands, the Euler parametrisation of a conic, a conic in x^k) into g(u) = f(phi(u)) phi'(u), rational in u and flat radicals: {g, u, back, own, sameFieldQ}, where back maps an antiderivative of g in u to one of f in x (u is a radical expression in x: the Euler parameter), own is {} and sameFieldQ True (the image field is the integrand's, so g dx is elementary iff f dx is). Trager`UnnestRadicals[f, x, u] uses the symbol u for the new variable. $Failed when the steps do not reach flat radicals. The public twin of Unnest`UnnestRadicals, as TragerIntegrate uses it on nested radicals.";

(* Public twins of the diagnostics of the shared presentation package
   (algebraic/RootSumPresent.m, loaded above), so that a session reads the
   jumps and candidates of a Trager answer in this context.  Every name in
   full: RootSumPresent` is on the context path once loaded. *)
Unprotect[Trager`TraceRadical, Trager`Idealizer, Trager`ContinuityRepair, Trager`RealJumps, Trager`RootSumCandidates, Trager`StepCertificate, Trager`ExplicitRoots, Trager`RealArcTanhForm];
Trager`RealArcTanhForm::usage = "Trager`RealArcTanhForm[f, F, x] is the antiderivative F of f with every ArcTanh[t] (t in x) written so that it is real on every interval of the real line where t and f are real: ArcTanh[1/t] when |t| > 1 on all of them, ArcTanh[2 t/(1 + t^2)]/2 when |t| < 1 on some and |t| > 1 on others (no single spelling is real on all), t itself otherwise; the intervals are cut at the exact critical points of t. Kept only when it verifies as an antiderivative of f, else F. The last presentation pass of TragerIntegrate, which the Automatic Integrate also applies to the answer of every other stage for an algebraic integrand: Integrate[1/(x Sqrt[x^5 + 1]), x] is -ArcTanh[2 Sqrt[1 + x^5]/(2 + x^5)]/5, real on (-1, 0) and on (0, Infinity).";
Trager`TraceRadical::usage = "Trager`TraceRadical[g, {x, y}, q, basis] is a basis over k[x] of the q-trace radical {v in O : Tr(v u) = 0 mod q for all u in O} of the order O spanned by basis (default 1, y, ..., y^(n-1)) on the curve g(x, y) = 0, g monic of degree n in y up to a constant, q an irreducible polynomial in x. Other symbols are parameters. $Failed when the arguments are not of this form.";
Trager`Idealizer::usage = "Trager`Idealizer[g, {x, y}, q, basis] is a basis over k[x] of the idealizer {v : v J in J} of the q-trace radical J of the order O spanned by basis (Trager`TraceRadical): one step of Round 2. It is O itself exactly when O is q-maximal, so FixedPoint of it gives the integral closure at q. $Failed when the arguments are not of this form.";
Trager`ContinuityRepair::usage = "Trager`ContinuityRepair[f, F, x] is {G, jumps}: the antiderivative F of f with each ArcTan summand that jumps on the real domain of f replaced by the form with the same derivative and the fewest jumps of the sum (rotations, half angles, Rioboo's sums, the two-argument ArcTan, two summands merged), and the jumps G still has (Trager`RealJumps; $Failed when f has symbolic parameters). No time limit, and G is not verified: check PossibleZeroQ[D[G, x] - f].";
Trager`RealJumps::usage = "Trager`RealJumps[f, F, x] is the list {{x0, J}, ...} of the jumps J of the antiderivative F of f at the points x0 of the real domain of f (where f is real and finite): an ArcTan summand whose argument passes through infinity there, or a summand c Log[a], c not real, whose argument crosses the negative real axis; {} when F is continuous there. The points are found on a sample of the real line refined at the critical points of each argument (the real roots of the norms of its numerator, denominator and radicands, bracketed exactly), each jump measured and coincident jumps added. A numeric diagnostic, not a proof; $Failed with symbolic parameters. The public twin of RootSumPresent`RealJumps.";
Trager`RootSumCandidates::usage = "Trager`RootSumCandidates[f, F, x] is the list of the real forms the presentation considers for the antiderivative F of f: each small RootSum of F written out (every spelling of the roots of a parametric binomial or even quartic), the result in real form and its logarithms combined; other RootSums are kept. The candidates are not verified and not repaired: First[Trager`RootSumCandidates[f, F, x]], with F the answer under Trager`WithTragerOptions[{\"LogPresentation\" -> False}, ...], is a real form before the continuity repair. The public twin of RootSumPresent`RootSumCandidates.";
Trager`StepCertificate::usage = "Trager`StepCertificate[F, x] is True when every step c UnitStep[a x + b] of the antiderivative F (a pinned cut of the continuity repair) is proved exact: at its point q = -b/a the jumps of the summands of F -- 2 Pi s for a two-argument ArcTan[u, v] on its cut, Sign[a] for the step, 0 for every other atom, each proved continuous -- times their coefficients add up to exactly 0. False when any of this cannot be proved; True for F without steps. The proof is local to the step points: that no cut is crossed elsewhere is the numeric Trager`RealJumps. The public twin of RootSumPresent`StepCertificate.";
Trager`ExplicitRoots::usage = "Trager`ExplicitRoots[p, z] is the list of the roots of the polynomial p in z in radicals, as the presentation writes them out of a RootSum (degree <= 2 in z^k over Q, complex roots of z^k by half angles for k a power of two, quartics in z^k (k <= 2) split over a real quadratic field, binomials z^k - C and quadratics and even quartics over Q(params)), or None. Trager`ExplicitRoots[p, z, v] picks the spelling v of the roots of a parametric binomial z^k = C (1: C^(1/k) times the k-th roots of 1; 2, k even: (-C)^(1/k) times the k-th roots of -1) or even quartic (2: the denested roots), $Failed when there is no spelling v. The public twin of RootSumPresent`ExplicitRoots.";

Begin["`Private`"];

(* Siblings are read INTO this private context, so their short function names *)
(* resolve to each other (a short private function name does not resolve      *)
(* through $ContextPath).  Order matters only for top-level side effects;      *)
(* none of these files has any.  No file assigns a top-level variable: a       *)
(* top-level variable in a LoadModule'd file lands in Global` (functions do    *)
(* not), so configuration values are zero-argument functions instead.          *)
LoadModule["trager/Common.m"];
LoadModule["trager/Witness.m"];    (* replayable proof witnesses of certificates, checked by failToList *)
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
LoadModule["trager/GroebnerLogPart.m"];   (* the Groebner decision procedure for the log part (SI II ch. 18) *)
LoadModule["trager/OnePointModel.m"];     (* one-point models of any radical curve: Weierstrass semigroup, Miura relations *)
LoadModule["trager/TraceIntegrals.m"];   (* the log part from the trace integrals (Combot 2021, Thm 1) *)
LoadModule["trager/FactoredLogands.m"];  (* orbit logands as products of small factors (Miller), for machine evaluation *)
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
Trager`ElementaryIntegralQ::usage = "Trager`ElementaryIntegralQ[f, x] decides whether f, an algebraic function of x, has an antiderivative elementary in x by Trager's algorithm (Method -> \"Trager\"): True when the method exhibits an elementary closed form (verified exactly), False when it proves that none exists (a certificate: a pole at infinity or a nonzero holomorphic part of the Hermite remainder, a residue divisor of infinite order), and unevaluated, with an ElementaryIntegralQ::undec message, when f is not an algebraic function of x, reaches a site not implemented yet, or the method has no verdict.";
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

(* the public twins (usages above) *)
Trager`KummerSplit[f_, x_Symbol, opts___Rule] := Module[{bad = Complement[First /@ {opts}, {"ReduceExponents"}]},
  If[bad =!= {}, Message[Trager`KummerSplit::optx, First[bad]]; Return[$Failed, Module]];
  Block[{KummerRadicals`$ReduceExponents = TrueQ[Lookup[{opts}, "ReduceExponents", False]]},
    KummerRadicals`KummerSplit[f, x]]];
Trager`KummerSplit::optx = "Unknown option `1`; the option is \"ReduceExponents\".";
Trager`KummerRationalize[f_, x_Symbol] := KummerRadicals`KummerRationalize[f, x];
(* the variables of the pure function back, private to Unnest`, become public
   twins (tragerPublicForm); the new variable u is the package's own symbol *)
Trager`UnnestRadicals[f_, x_Symbol] := tragerPublicForm["Trager`", "Unnest`Private`", Unnest`UnnestRadicals[f, x]];
Trager`UnnestRadicals[f_, x_Symbol, u_Symbol] := With[{r = Trager`UnnestRadicals[f, x]},
  If[ListQ[r] && Length[r] >= 2 && MatchQ[r[[2]], _Symbol], r /. r[[2]] -> u, r]];
Protect[Trager`KummerSplit, Trager`KummerRationalize, Trager`UnnestRadicals];

(* the presentation diagnostics (usages above); a value of the shared package
   holds no private symbol (tragerPublicForm) *)
Trager`RealJumps[f_, F_, x_Symbol] := RootSumPresent`RealJumps[f, F, x];
Trager`TraceRadical[g_, {x_Symbol, y_Symbol}, q_] := Trager`TraceRadical[g, {x, y}, q, y^Range[0, Exponent[g, y] - 1]];
Trager`TraceRadical[g_, {x_Symbol, y_Symbol}, q_, basis_List] := tragerPublicForm["Trager`", "Trager`Private`", round2Run["Radical", g, x, y, q, basis], HoldComplete[g, x, y, q]];
Trager`Idealizer[g_, {x_Symbol, y_Symbol}, q_] := Trager`Idealizer[g, {x, y}, q, y^Range[0, Exponent[g, y] - 1]];
Trager`Idealizer[g_, {x_Symbol, y_Symbol}, q_, basis_List] := tragerPublicForm["Trager`", "Trager`Private`", round2Run["Idealizer", g, x, y, q, basis], HoldComplete[g, x, y, q]];
Trager`ContinuityRepair[f_, F_, x_Symbol] := tragerPublicForm["Trager`", "RootSumPresent`Private`", RootSumPresent`ContinuityRepair[f, F, x], HoldComplete[f, F, x]];
Trager`RootSumCandidates[f_, F_, x_Symbol] := tragerPublicForm["Trager`", "RootSumPresent`Private`", RootSumPresent`RootSumCandidates[f, F, x], HoldComplete[f, F, x]];
Trager`StepCertificate[F_, x_Symbol] := RootSumPresent`StepCertificate[F, x];
Trager`RealArcTanhForm[f_, F_, x_Symbol] := realArcTanhForm[f, F, x];
Trager`ExplicitRoots[p_, z_Symbol] := Trager`ExplicitRoots[p, z, 1];
Trager`ExplicitRoots[p_, z_Symbol, v_Integer] := tragerPublicForm["Trager`", "RootSumPresent`Private`", RootSumPresent`ExplicitRoots[p, z, v], HoldComplete[p, z]];
Protect[Trager`TraceRadical, Trager`Idealizer, Trager`ContinuityRepair, Trager`RealJumps, Trager`RootSumCandidates, Trager`StepCertificate, Trager`ExplicitRoots, Trager`RealArcTanhForm];

(* -------------------------------------------------------------------------- *)
(* The scoping constructs (usages above).  Internal`InheritedBlock keeps the  *)
(* other settings of tragerOption and undoes the changed ones on every exit;  *)
(* Block does the same for the two dynamic variables.  Every name in full.    *)
(* -------------------------------------------------------------------------- *)
tragerOptionNames::usage = "tragerOptionNames[] is the list of the names of the internal settings (the keys of tragerOption's definitions), as WithTragerOptions accepts them.";
tragerOptionNames[] := Cases[DownValues[Trager`Private`tragerOption],
  (_[Trager`Private`tragerOption[s_String]] :> _) :> s];

SetAttributes[Trager`WithTragerOptions, HoldRest];
Trager`WithTragerOptions[opts_, expr_] := Module[{o = opts, known, bad},
  If[!MatchQ[o, {(_String -> _) ...}],
    Message[Trager`WithTragerOptions::spec, o]; Return[$Failed, Module]];
  known = Trager`Private`tragerOptionNames[];
  bad = Select[o[[All, 1]], !MemberQ[known, #] &];
  If[bad =!= {}, Message[Trager`WithTragerOptions::unknown, First[bad]]; Return[$Failed, Module]];
  Internal`InheritedBlock[{Trager`Private`tragerOption},
    Scan[(Trager`Private`tragerOption[#[[1]]] = #[[2]]) &, o];
    expr]];

SetAttributes[Trager`WithConstants, HoldRest];
Trager`WithConstants[cs_, expr_] := With[{c = cs},
  If[!ListQ[c] || !AllTrue[c, NumericQ],
    Message[Trager`WithConstants::spec, c]; $Failed,
    Block[{Trager`Private`tragerAlgConstants = c}, expr]]];

SetAttributes[Trager`WithParameters, HoldRest];
Trager`WithParameters[ps_, expr_] := With[{a = ps},
  If[!MatchQ[a, {___Symbol}],
    Message[Trager`WithParameters::spec, a]; $Failed,
    Block[{Trager`Private`tragerParams = a}, expr]]];

Protect[Trager`WithTragerOptions, Trager`WithConstants, Trager`WithParameters];


(* GroebnerLex: the public twin takes the symbols of the polynomials that are
   not among vars as parameters (the field Q(params)) when no parameters are
   declared, so that its monic normalisation divides by units only: over
   Q[b] a leading coefficient 1 + b^2 is no unit, and the generic alias gave
   Z^2/(1 + b^2) + b^2 Z^2/(1 + b^2) - 1/(1 + b^2) *)
Unprotect[Trager`GroebnerLex];
Trager`GroebnerLex::usage = "Trager`GroebnerLex[polys, vars] is the reduced lexicographic Groebner basis of polys (vars ordered from highest) over the field Q(params), each element monic with its coefficients in lowest terms, sorted canonically so that bases can be compared with ===. The parameters are those declared by Trager`WithParameters; when none are declared, every symbol of polys outside vars (other than a numeric constant such as Pi) is one. (Implementation: Trager`Private`groebnerLex.)";
Trager`GroebnerLex[polys_List, vars_List] := Module[{ps = Trager`Private`tragerParams},
  If[ps === {}, ps = Select[Complement[Cases[polys, _Symbol, {0, Infinity}], vars], !NumericQ[#] &]];
  Block[{Trager`Private`tragerParams = ps},
    Trager`Private`tragerPublicForm["Trager`", "Trager`Private`",
      Catch[Trager`Private`groebnerLex[polys, vars], "TragerFail"], HoldComplete[polys, vars]]]];
Protect[Trager`GroebnerLex];

(* the public twins of the parameter diagnostics: the parameter-point log *)
Trager`$ParamPointLog::usage = "Trager`$ParamPointLog records the candidate points of the parameters that the specialisation searches over Q(params) try: the torsion order of a residue divisor (paramSpecialization, generalParamBasisTorsion), the trace certificates (paramTraceCertificate, generalParamTraceCertificate) and the constant point of Theorems GC and GC' (constPointSearch). None (the default): no record, no cost. Set it to {} and every candidate appends {site, point, reason}: site names the search, point the rules for the parameters, reason \"good\" (\"good: certificate\", \"good: no verdict\", ...) or why the point was rejected (\"(G1) the genus or the constant field changes\", \"a value has a pole at the point\", ...). (Implementation: Trager`Private`paramPointNote.)";
If[!ValueQ[Trager`$ParamPointLog], Trager`$ParamPointLog = None];

(* -------------------------------------------------------------------------- *)
(* The Groebner decision procedure for the logarithmic part (GroebnerLogPart.m, *)
(* SI II ch. 18): the driver and the four routines under their book names.    *)
(* Every value carries the fixed public symbols Trager`Y, Trager`z, Trager`t,  *)
(* Trager`Z (no session counter, no private symbol).  The usages are also set *)
(* in C (src/calculus/integrate.c), where an autoload stub loads the package  *)
(* on the first call from a cold session.                                     *)
(* -------------------------------------------------------------------------- *)
Unprotect[Trager`GroebnerLogPart, Trager`ResidueDivisorIdeals, Trager`WeightedOrder, Trager`GroebnerTorsionOrder, Trager`OnePointModel];
Trager`GroebnerLogPart::usage = "Trager`GroebnerLogPart[f, x] decides whether the integral of f, a rational function of x times one radical power (a curve Y^m = G(x)) plus a rational part, is elementary by the Groebner decision procedure for the logarithmic part, on a one-point model of the curve: the C_ab model (Y^m = G with G squarefree and gcd(m, deg G) = 1, possibly after moving a rational branch point to infinity), else the ring of the functions with poles only at a rational place off the residue divisors (Trager`OnePointModel). Several components are decided one at a time (\"Components\"), nested radicals and several radicands through Unnest and the Kummer split (\"Reduction\"). It returns an Association: \"Curve\", \"Model\" (variables, relation, pole-order weights, weight matrix, frame), \"Residues\", \"QBasis\" (beta_j), \"Divisors\" ({A_j, B_j}, delta_j = A_j - B_j as lists {residue, multiplicity}), \"Ideals\" (the ideals of N_j A_j and N_j B_j), \"Orders\" (N_j, by reduction at two good primes), \"Bases\" (the reduced basis of the tested ideal under the weighted order), \"Weights\" (the least pole order in it), \"Degrees\" (its degree), \"Generators\" (u_j = f_j/g_j), \"LogPart\" (Sum_j (beta_j/N_j) Log[u_j]), \"AlgebraicPart\", \"Remainder\", \"Antiderivative\", \"Verdict\" (\"Elementary\", \"NotElementary\" or \"Decline\"), \"Certificate\" ({\"Principal\", ...}, {\"NonTorsion\", <|primes, orders|>}, {\"NotPrincipal\", ...}, {\"NonzeroRemainder\", ...}, {\"PoleAtInfinity\", ...}), \"Engine\", \"Stage\" (\"PerFactor\": one factor of the residue polynomial at a time over Q(gamma); \"QBasis\": Trager's Q-basis divisors, complete) and \"Reason\" of a Decline (\"ConstantField\", \"Compositum\", \"NestedRadicals\", \"ResidueFieldTooLarge\", ...). A curve with no rational place found is decided on its twist Y = theta Y1 (\"Model\" -> \"Twist\"); algebraic constants by Galois descent to integrands over Q (\"Reduction\" -> {\"ConstantField\", ...}); a rational integrand by Czichowski's Groebner basis (\"Engine\" -> \"Czichowski\"). Option \"Stages\" -> {\"PerFactor\", \"QBasis\"} (the default) or {\"QBasis\"}.";
Trager`ResidueDivisorIdeals::usage = "Trager`ResidueDivisorIdeals[f, x] (or [f, x, k]) is the first step of Trager`GroebnerLogPart: the residues of the Hermite remainder of f, a Q-basis beta_j of their span with integer coordinates, the divisors delta_j = A_j - B_j and the pairs of ideals {I(k A_j), I(k B_j)} of the one-point model's ring (reduced bases under the weighted order; k = 1 by default), the ideal of e Delta(alpha) being <A^e, Y - Phi_e>. An Association with \"Curve\", \"Model\", \"Residues\", \"QBasis\", \"Divisors\", \"Ideals\", \"Degrees\".";
Trager`WeightedOrder::usage = "Trager`WeightedOrder[m, G, x] is the one-point model of the curve Y^m = G(x) with its weighted order when the curve is of C_ab type (G squarefree over Q, gcd(m, deg G) = 1): <|\"Type\" -> \"Cab\", \"Variables\" -> {x, Y}, \"Relation\" -> Y^m - G, \"Weights\" -> {m, deg G} (the pole orders of x and Y at the single place at infinity), \"WeightMatrix\"|>; None otherwise. On the monomials x^a Y^b, b < m, the weights m a + deg(G) b are distinct, so the order is a monomial order whose leading monomial gives the pole order.";
Trager`GroebnerTorsionOrder::usage = "Trager`GroebnerTorsionOrder[f, x] is the list of the only possible orders of the Q-basis residue divisors delta_j of f on its one-point model: <|\"Basis\" -> beta_j, \"Order\" -> N_j, \"Certificate\" -> None|> from the reductions of delta_j modulo two good primes ([T] Ch 6), or \"Order\" -> Infinity with \"Certificate\" -> {\"NonTorsion\", <|\"Primes\" -> {p, q}, ...|>} when their prime-to-pq parts differ. One principality test at k = N_j then decides.";
Options[Trager`GroebnerLogPart] = {"Stages" -> Automatic};
Trager`GroebnerLogPart::stages = "`1` is not a list of stages from {\"PerFactor\", \"QBasis\"}.";
Trager`GroebnerLogPart[f_, x_Symbol, opts___Rule] := Module[{st = Lookup[{opts}, "Stages", Automatic]},
  If[st === Automatic, st = {"PerFactor", "QBasis"}];
  If[!MatchQ[st, {("PerFactor" | "QBasis") ..}], Message[Trager`GroebnerLogPart::stages, st]; Return[$Failed, Module]];
  Trager`Private`gbPublicCall[Trager`Private`gbLogPartData[f, x, st]]];
Trager`ResidueDivisorIdeals[f_, x_Symbol] := Trager`ResidueDivisorIdeals[f, x, 1];
Trager`ResidueDivisorIdeals[f_, x_Symbol, k_Integer?Positive] := Trager`Private`gbPublicCall[Trager`Private`gbResidueDivisorIdeals[f, x, k]];
Trager`WeightedOrder[m_Integer, G_, x_Symbol] := With[{md = Trager`Private`gbCabModel[m, G, x]},
  If[md === None, None, Trager`Private`gbPublicSymbols[Trager`Private`gbModelRecord[Join[md, <|"Frame" -> "Identity"|>]], {}]]];
Trager`GroebnerTorsionOrder[f_, x_Symbol] := Trager`Private`gbPublicCall[Trager`Private`gbTorsionOrders[f, x]];
Trager`OnePointModel::usage = "Trager`OnePointModel[y^m == G, {x, y}] is a one-point model of the curve y^m = G(x) (G a polynomial over Q, y^m - G absolutely irreducible): the ring O_P of the functions with poles only at a rational place P, presented by Groebner relations in which leading monomials give pole orders at P. A C_ab curve (G squarefree, gcd(m, deg G) = 1) is its own model (\"Type\" -> \"Cab\", P at infinity). Any other curve: P is a rational place at infinity when there is one, else the first rational ordinary point, else a totally ramified rational branch point; the Riemann-Roch spaces L(k P) come from the integral basis normalised at infinity, and the record is <|\"Type\" -> \"OnePoint\", \"Curve\", \"Place\", \"PlaceDegree\" (1), \"Genus\", \"Semigroup\" (the minimal generators n_i of the Weierstrass semigroup at P), \"Gaps\", \"Conductor\", \"Variables\" (u_1, ..., u_s), \"Functions\" (u_i -> phi_i, ord_P phi_i = -n_i, Laurent leading coefficient 1 and constant term 0 at P), \"Weights\" (n_i), \"Relations\" (the reduced Groebner basis of the relations among the phi_i, in Miura's form: one per minimal non-standard monomial), \"WeightMatrix\" (the order: weight, then the exponent of u_s, ..., u_2), \"StandardMonomials\" (one per non-gap up to the conductor plus n_s, of pole order its weight)|>. A curve with no rational place found is a Decline record (\"NoRationalPlace\"). Option \"Place\" -> Infinity, {Infinity, c} (y/x^(deg G/m) -> c), {a, b} (an ordinary point) or {a, 0} (a rational branch point of multiplicity prime to m: the C_ab model of x = a + 1/z, y = Y/z^k when that curve is C_ab, with \"Chart\" giving z and Y in x and y) chooses the place. The model of Trager`GroebnerLogPart on curves that are not C_ab, where the place also avoids the residue divisors.";
Options[Trager`OnePointModel] = {"Place" -> Automatic};
Trager`OnePointModel[eq_, {x_Symbol, y_Symbol}, opts___Rule] :=
  Trager`Private`gbPublicCall[Trager`Private`gbOnePointModelPublic[eq, x, y, Lookup[{opts}, "Place", Automatic]]];
Protect[Trager`GroebnerLogPart, Trager`ResidueDivisorIdeals, Trager`WeightedOrder, Trager`GroebnerTorsionOrder, Trager`OnePointModel];

Trager`$LogPartEngineLog::usage = "Trager`$LogPartEngineLog records which engine produced the logarithmic part of each component that Method -> \"Groebner\" or \"TragerKauers\" integrates. None (the default): no record. Set it to {} and each component appends <|\"Curve\" -> {m, G, x}, \"Engine\" -> e, ...|>: e is \"GroebnerPerFactor\" (Kauers' per-factor ideals, one weighted test each), \"GroebnerQBasis\" (the complete Q-basis decision), \"Hermite\" (no log part, or a certificate from the Hermite stage), \"KauersLex\" (Kauers' lexicographic heuristic, on a curve without a one-point model) or \"Trager\" (Trager's construction).";
If[!ValueQ[Trager`$LogPartEngineLog], Trager`$LogPartEngineLog = None];

gbPublicCall::usage = "gbPublicCall[expr] evaluates expr (a GroebnerLogPart routine) as one descent of the package, a thrown failure returned as a Decline record, and the value made public (tragerPublicForm: no private symbol).";
SetAttributes[gbPublicCall, HoldAll];
gbPublicCall[expr_] := tragerPublicForm["Trager`", "Trager`Private`",
  With[{r = tragerDescent[catchTrager[expr]]},
    If[tragerFailQ[r], <|"Verdict" -> If[r[[1]] === "NonElementary", "NotElementary", "Decline"], "Certificate" -> {r[[1]], r[[2]]},
      "Engine" -> None, "Reason" -> r[[1]]|>, r]]];

(* the whole library in the public context (Trager`Private`tragerExportLibrary, Common.m) *)
Trager`Private`tragerExportLibrary["Trager`", "Trager`Private`"];

(* PrincipalGenerator under its book name for the Groebner test (the alias of
   principalGenerator[F, B, I], Hermite forms, stays as it is): the newest
   DownValue is tried first, and its argument pattern {gens, model} never
   matches the three Associations of the alias *)
Unprotect[Trager`PrincipalGenerator];
Trager`PrincipalGenerator[gens_List, model_Association] := Trager`Private`gbPublicCall[Trager`Private`gbPrincipalPublic[gens, model]];
Trager`PrincipalGenerator::usage = Trager`PrincipalGenerator::usage <> " Trager`PrincipalGenerator[gens, model] is the Groebner principality test of the one-point model model (the \"Model\" of Trager`GroebnerLogPart, or Trager`WeightedOrder): for the ideal generated by gens (polynomials in the model's variables and residue-field generators t, whose minimal polynomials are among gens), f the least element of its reduced basis under the weighted order, <|\"Basis\", \"Generator\" -> f, \"Weight\" -> -ord_P(f), \"Degree\" -> dim O/a, \"Principal\" -> (Weight == Degree)|>: the ideal is principal iff the least pole order equals its degree, and then f generates it.";
Protect[Trager`PrincipalGenerator];

End[];
EndPackage[];
