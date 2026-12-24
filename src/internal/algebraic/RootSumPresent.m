(* ::Package:: *)

(* ========================================================================== *)
(* RootSumPresent.m -- small RootSums of a verified antiderivative written as  *)
(*                     explicit real ArcTan / ArcTanh / Log terms.            *)
(*                                                                            *)
(* Shared by GeneralisedGoursat's presentation pass (goursat/Present.m) and   *)
(* the radical engine's (trager/LogToArcTan.m, presentLogs).  Both integrators *)
(* write the logarithmic part as RootSums over residue polynomials,            *)
(* RootSum[q, c(#) Log[u - #] &], whatever the degree of q and whether or not  *)
(* its roots are real.  With c = 12^(1/4) and u = Sqrt[x^3 + 3 x]/x,           *)
(*   RootSum[#^4 - 12 &, # Log[u - #]/24 &]                                    *)
(*     = c/24 (Log[u - c] - Log[u + c]) + I c/24 (Log[u - I c] - Log[u + I c])  *)
(*     = c/12 (ArcTan[c/u] - ArcTanh[c/u])  + const.                           *)
(*                                                                            *)
(* PresentRootSums[f, F, x, verify] does that in four steps, the middle two    *)
(* being the radical engine's presentation pass, called rather than duplicated: *)
(*   1. explicitRootSum: a RootSum whose polynomial (or an irreducible factor    *)
(*      of it) is of degree <= 2 in #^k is the explicit sum of its body over    *)
(*      the roots.                                                             *)
(*        Numeric coefficients: linear and quadratic factors, binomials         *)
(*        a #^n + b, biquadratics, the trinomials a #^(2k) + b #^k + c; each    *)
(*        root written rho^(1/k) (Cos[phi] + I Sin[phi]) with rho > 0 and phi a *)
(*        rational multiple of Pi whose cosine and sine are radicals (half     *)
(*        angles: Cos[Pi/8] = Sqrt[2 + Sqrt[2]]/2).  Roots in #^k that are     *)
(*        complex off the axes (w = A + I B), for k a power of two, by half    *)
(*        angles: Sqrt[w] = +-(P + I B/(2 P)), P = Sqrt[(|w| + A)/2]           *)
(*        (complexKthRoots; 1 + 16 #^2 + 80 #^4, adversarial C06).  A cube    *)
(*        root of such a w has no real radical form (casus irreducibilis):    *)
(*        that RootSum is kept.                                               *)
(*        Symbolic parameters (Q(params) coefficients): only binomials          *)
(*        #^k - C and quadratics.  The k roots of #^k = C are c zeta^j for ANY  *)
(*        c with c^k = C, so {C^(1/k) zeta^j} is the root set for every value   *)
(*        of the parameters -- no sign of C is assumed and there is no case    *)
(*        split (for even k, (-C)^(1/k) times the k-th roots of -1 is a second  *)
(*        spelling).  A biquadratic or trinomial over Q(params) needs the sign *)
(*        of its discriminant and is left as it is.                            *)
(*      The radical rho^(1/k) (or C^(1/k)) is first a FORMAL symbol s, with     *)
(*      s^d = rho^(d/k) for the least such d with a rational right-hand side    *)
(*      ((1/16)^(1/8): s^2 = 1/2): the real form and the combination pass see   *)
(*      one real atom, every power of s is reduced, and the logands stay       *)
(*      polynomial in s rather than in nested radicals.  s is written back at   *)
(*      the end, as C^(1/k) or N^(1/k)/D^(1/k) for C = N/D (both are k-th roots  *)
(*      of C; the verifier decides), and the constants are tidied.  A radical  *)
(*      that denests (Sqrt[17 - 12 Sqrt[2]] = 3 - 2 Sqrt[2]) is written out at  *)
(*      once.  The v0.7061 pass (numeric radicals written out from the start)  *)
(*      runs first; the formal one only when it gives no fully real form.     *)
(*   2. Trager`Private`realForm: every complex logarithm c Log[A + I B] as its   *)
(*      formal real part c1/2 Log[A^2 + B^2] - c2 ArcTan[B/A], every radical   *)
(*      (C^(1/k) included) an independent real atom.  An antiderivative again: *)
(*      I -> -I is an automorphism of Q(i)(params, x, radicals) fixing the      *)
(*      integrand (attempted only when the integrand is free of I).           *)
(*   3. Trager`Private`presentLogsRaw: logarithms with coefficients equal up to  *)
(*      sign combined, conjugate pairs as ArcTanh, half angles, arguments       *)
(*      collected in the powers of the radical, ArcTanh oriented to be real.    *)
(*   4. CollectCoefficients and TidyConstants: a coefficient shared by a family *)
(*      written once (up to rational multiples, or up to rational functions of *)
(*      the parameters), equal functions merged, numeric constants denested   *)
(*      and the numeric factors of each product tidied as one constant.       *)
(* Every candidate is checked by the caller's verifier (verify[G]: the formal  *)
(* derivative minus the integrand, decided by PossibleZeroQ with the parameters *)
(* generic, no numeric acceptance), and F is kept when none verifies.  A       *)
(* candidate must also be better (BetterQ): fully real (no RootSum, no I)      *)
(* whatever its size -- the user's rule (2026-12-11): a larger result is fine  *)
(* if it avoids a root sum and is real and continuous -- or with fewer         *)
(* RootSums and no new complex constant at most growth[] times larger, or else *)
(* smaller.  Only time (buildTime[] per step, totalTime[] in all, those found  *)
(* kept on expiry) and memory (maxMemory[]) bound the candidates; a real form  *)
(* the combination pass cannot shrink in time is a candidate as it stands.    *)
(* Roots also come from abelianRoots: a quartic in #^k (k <= 2) that splits    *)
(* over a real quadratic field (z^8 + 3852 z^6 + ... over Q(Sqrt[2])).  A root  *)
(* rho^(1/k) of an irrational rho (a trinomial: #^4 = 36 (-3 +- 2 Sqrt[3])) is  *)
(* its rational content times a formal radical of rho/c, and such families try *)
(* the formal radicals first; the arguments are collected again once the      *)
(* formal radicals are reduced, and the constants tidied while they are still  *)
(* symbols.                                                                    *)
(*   5. Continuity (ContinuityRepair, RealJumps): ArcTan[P/Q] jumps by Pi where *)
(*      Q changes sign and P does not, which a smooth integrand never does.    *)
(*      The jumps on the real domain of f (where f is real and finite) are     *)
(*      located on a sample of the real line refined at the exact critical    *)
(*      points of each argument, where Re of the argument changes sign, and   *)
(*      measured (a numeric diagnostic that never accepts anything; see       *)
(*      termJumps), and each ArcTan summand that jumps is replaced by         *)
(*      the form of the same derivative with the fewest jumps of the sum:      *)
(*      rotations ArcTan[(P - k Q)/(Q + k P)] (k = Infinity the reciprocal),   *)
(*      Rioboo's sum of ArcTans of polynomials (in x, or in a radical, the     *)
(*      radicals and constants independent symbols: each step is the addition *)
(*      formula), its pieces repaired one level down, half angles              *)
(*      2 ArcTan[P/(r + Q)] with r^2 = P^2 + Q^2 in the radical tower, and two *)
(*      summands +-c ArcTan merged by the addition formula.  First of all      *)
(*      (fix C04), on a uniformising parameter t of the argument's curve       *)
(*      (t = b^(1/n), b linear; t = x/b^(1/n), b = c x^n + d) the argument is  *)
(*      rational in t and Rioboo's algorithm for real rational functions       *)
(*      gives ArcTans of polynomials in t, continuous where t is real; last,   *)
(*      the two-argument ArcTan[q, p], which jumps only where p changes sign   *)
(*      with q < 0.  A jump left is reported by the Trager trace.  The repair  *)
(*      is verified again by the caller's verifier; among the verified real    *)
(*      candidates the smallest continuous one is taken, else the one with the *)
(*      fewest jumps.  Bounded by repairTime[] (the progress kept on expiry).  *)
(* The combination pass only sees the summands free of RootSum and the explicit *)
(* sums: a RootSum left as it was can carry a residue polynomial of degree 24   *)
(* with hundred-digit coefficients, on which it would run for minutes.         *)
(* ========================================================================== *)

BeginPackage["RootSumPresent`", {"Mathilda`"}];

PresentRootSums::usage = "PresentRootSums[f, F, x, verify] is the antiderivative F of f with its small RootSums (polynomials of degree <= 2 in #^k over Q -- complex roots in #^k by half angles for k a power of two --, quartics in #^k (k <= 2) split over a real quadratic field; binomials #^k - C and quadratics over Q(params)) written as explicit real ArcTan, ArcTanh and Log terms (RootSumPresent.m), logarithms combined and conjugate pairs as ArcTanh, and the jumps of its ArcTans on the real domain of f repaired (ContinuityRepair): the smallest verified fully real candidate without jumps (else with the fewest), else the best candidate (BetterQ) for which verify[G] is True, else F; the jumps of the ArcTans of the answer returned are repaired whether or not it keeps a RootSum.";
RootSumCandidates::usage = "RootSumCandidates[f, F, x] is the list of the unverified candidates of PresentRootSums: the expandable RootSums of F expanded (each spelling of the parametric roots), the result in real form and combined; the other RootSums kept as they were.";
ExplicitRootSum::usage = "ExplicitRootSum[RootSum[q, body], v] is the explicit sum of body over the roots of every factor of q of degree <= 2 in #^k (numeric coefficients; binomials and quadratics over Q(params)), the other factors left as a RootSum; v (1, 2, ...) picks the spelling of a parametric root, $Failed when there is no such spelling.";
ExplicitRoots::usage = "ExplicitRoots[p, z, v] is the list of the roots of the polynomial p in z, written in radicals (see RootSumPresent.m), or None.  v picks among the equivalent spellings of the roots of a parametric binomial z^k = C (1: C^(1/k) times the k-th roots of 1; 2, k even: (-C)^(1/k) times the k-th roots of -1); $Failed when there is no spelling v.";
BetterQ::usage = "BetterQ[new, old] is True when the presentation new is preferred to old: fully real (no RootSum, no I) when old is not, whatever its size; else fewer RootSums and no new complex constant at most growth[] times larger, or else smaller (LeafCount).";
CollectCoefficients::usage = "CollectCoefficients[e, x] writes the transcendental summands of e whose coefficients are rational multiples of one another with the common constant once.";
TidyConstants::usage = "TidyConstants[e] is e with every maximal numeric subexpression written as the smallest of itself, its Simplify, its RootReduce and (positive bases) its PowerExpand.";
BoundedCandidates::usage = "BoundedCandidates[f, F, x, t] is RootSumCandidates[f, F, x] under t CPU seconds and maxMemory[] bytes; on expiry, the candidates built so far.";
RootSumCount::usage = "RootSumCount[e] is the number of RootSums in e.";
RealJumps::usage = "RealJumps[f, F, x] is the list {{x0, J}, ...} of the jumps J of the antiderivative F at the points x0 of the real domain of f (where f is real and finite): the ArcTan summands whose argument crosses the branch cut of ArcTan there (a real argument through infinity), and the summands c Log[a] with c not real whose argument crosses the negative real axis, located on a sample of the real line refined at the argument's critical points (the real roots of the norms of its numerator and denominator and of its radicands, bracketed exactly), each jump measured, coincident jumps added. A numeric diagnostic, never a certificate; $Failed with symbolic parameters.";
StepCertificate::usage = "StepCertificate[F, x] is True when every step c UnitStep[a x + b] of the antiderivative F (a pinned cut) is proved exact: at its point q = -b/a (rational) the jumps of the summands of F -- 2 Pi s for an ArcTan[u, v] on its cut (u(q) < 0, v(q) = 0, s the sign of the first odd-order derivative of v at q), Sign[a] for the step, 0 for every other atom, each proved continuous -- times their x-free coefficients add up to exactly 0 (Internal`CertifiedSign). At an end q of the real domain (a radicand with a simple zero at q, the domain on the side where it is positive) the value at q minus the limit from inside is used instead: 2 Pi for an ArcTan[u, v] on its cut whose v tends to 0 from below inside (the sign of the leading Puiseux coefficient of v), 1 for a step that is 0 inside. False when anything cannot be proved; True for F without steps. Local to the step points: that a cut is crossed nowhere else stays the numeric RealJumps.";
EndpointJumps::usage = "EndpointJumps[f, F, x] is the list {{x0, d}, ...} of the finite ends x0 of the real domain of f (rational real roots of its radicands where f is real on one side only) at which the value of the antiderivative F differs from its one-sided limit from inside the domain, d the value minus the limit (Indeterminate when F has no value there). Both are evaluated to 30 digits, the limit at a distance of 10^-40. A numeric diagnostic; RealJumps measures the jumps inside the domain.";
ContinuityRepair::usage = "ContinuityRepair[f, F, x] is {G, jumps}: F with each ArcTan summand that jumps on the real domain of f replaced, one at a time, by the form with the same derivative and the fewest jumps of the sum (Rioboo's sum of ArcTans of polynomials and the half angle on a uniformising parameter t of the argument's curve, rotations ArcTan[(P - k Q)/(Q + k P)], Rioboo's sum in x or in a radical, half angles over the radical tower, the two-argument ArcTan[q, p], two summands merged by the addition formula; the cheap forms for every summand first, then all of them), and the jumps RealJumps of G. Unverified.";
PresentProgress::usage = "PresentProgress[f, verify, t, jumping] is the best verified real presentation of an antiderivative of f that the last PresentRootSums on f reached before its caller's budget expired: a continuous one (no jumps measured on the real domain of f); else the continuity repair's progress when it has fewer jumps and verify accepts it within t CPU seconds; else the last candidate built (recorded before its constants are tidied) that verifies, when it is continuous; else, when jumping is True, the verified real form with the fewest jumps once one more repair of it (repairTime[]) makes it continuous; else None.  Only continuous forms are returned. ResetPresentProgress[] forgets it.";
ResetPresentProgress::usage = "ResetPresentProgress[] forgets the progress of PresentRootSums (see PresentProgress).";
PresentContinuous::usage = "PresentContinuous[f, F, x, verify] is the verified antiderivative F with its jumps on the real domain of f repaired (ContinuityRepair) when the repaired form verifies (verify), else F. PresentContinuous[f, F, x, verify, t] spends at most t CPU seconds on the repair (default 3), keeping its progress on expiry.";

Begin["`Private`"];

buildTime[] := 3;           (* CPU seconds for one step of building one candidate *)
totalTime[] := 8;           (* CPU seconds for building all the candidates *)
rawTime[] := 5;             (* CPU seconds for the combination pass on one candidate (2.3 s on the trinomial #^8 + 216 #^4 - 3888) *)
verifyTime[] := 10;         (* CPU seconds for verifying one candidate *)
maxDegree[] := 12;          (* RootSum polynomials above this degree are left alone *)
growth[] := 2;
rootMaxLeaves[] := 30;      (* the largest explicit root (LeafCount) *)
(* the largest candidate given to the combination pass; past it the real form *)
(* is a candidate as it stands.  Not a size veto but a time guard: on numbers *)
(* written out as nested radicals the pass runs inside calls the CPU budget  *)
(* cannot interrupt (G-s2026-cbrt-mixed-013 of benchmark 265: 5089 leaves,   *)
(* 40 s against a 2.5 s budget); over formal radicals (polynomials in        *)
(* symbols) it stays interruptible (Integrate[(4 x^2 - 5)/((3 x^4 - 4)        *)
(* (x^2 + 1)^(1/4)), x]: 5133 leaves, combined in 0.3 s)                     *)
rawMaxLeaves[] := If[$radicals === {} || $radicals === None, 5000, 20000];
spellings[] := 2;           (* the spellings of a parametric root tried *)
maxFormal[] := 4;           (* the most formal radicals in one candidate *)
maxMemory[] := 10^9;        (* bytes the candidates may allocate *)
(* Numeric radical roots written out (the v0.7061 pass), then as formal        *)
(* symbols (a real atom s, s^d = rho^(d/k), its powers reduced: the logands     *)
(* stay polynomial in s and small).  A parametric root is always formal.  (Pairing each  *)
(* root r with -r first -- c(r) Log[P(r)/P(-r)] as 2 c(r) ArcTanh of the odd    *)
(* over the even part of P -- was measured and dropped: on the binomials         *)
(* #^4 + 1 and #^8 + 1/16 and the parametric #^4 = (b - a)/b it gave answers     *)
(* 35-45% larger or none, the combination pass pairing the conjugates itself.)  *)
modes[] := {False, True};

(* ---- explicit roots -------------------------------------------------------- *)

(* Is the exact number c real and of known sign?  {s, |c|} with s = 1 or -1, or *)
(* None.  c is real when it is free of I and N agrees: a radical of a negative  *)
(* number is complex.                                                          *)
realSign[c_] := Module[{v},
  If[!NumericQ[c] || !FreeQ[c, Complex], Return[None]];
  v = Quiet[N[c, 30]];
  If[!NumberQ[v] || Im[v] != 0 || v == 0, Return[None]];
  If[v > 0, {1, c}, {-1, -c}]];

(* w as rho Exp[I Pi theta], rho > 0 exact real and theta in {0, 1, 1/2, -1/2}, *)
(* or None.                                                                    *)
polarForm[w_] := Module[{rs, is},
  rs = realSign[w];
  If[rs =!= None, Return[{rs[[2]], If[rs[[1]] === 1, 0, 1]}]];
  is = realSign[Together[w/I]];
  If[is =!= None, Return[{is[[2]], If[is[[1]] === 1, 1/2, -1/2]}]];
  None];

(* Cos[Pi a] + I Sin[Pi a] in radicals, or None.  Where the evaluator leaves a  *)
(* trigonometric function (a = 1/8, 3/16, ...), the half-angle formulas         *)
(* |cos t| = Sqrt[(1 + cos 2t)/2], |sin t| = Sqrt[(1 - cos 2t)/2] from cos 2t   *)
(* in radicals, the signs read off N (exact: a nonzero real number).            *)
(* When neither is a radical (a = 2/7: Cos[2 Pi/7] is a root of the cubic     *)
(* 8 c^3 + 4 c^2 - 4 c - 1, three real roots, no real radical form), the real  *)
(* algebraic number itself, a Root object (rootConst): the explicit sum and   *)
(* its real form exist all the same, and a RootSum over #^7 - C, which jumps  *)
(* on the real line wherever a logand crosses its cut, becomes real ArcTan and *)
(* Log terms the continuity repair can work on (adversarial S1: 5 of the 13   *)
(* RootSum answers left on the Gunther corpus sample are #^7 - C).            *)
unitRoot[a_] := Module[{c = cosPi[a], s = sinPi[a]},
  If[c === None || s === None, None, c + I s]];
cosPi[a_] := Module[{c = Cos[Pi a], c2},
  If[FreeQ[c, Cos | Sin], Return[c]];
  If[!EvenQ[Denominator[a]] || Denominator[a] > 32, Return[rootConst[c]]];
  c2 = cosPi[2 a];
  If[c2 === None, None, Sign[N[Cos[Pi a]]] Sqrt[(1 + c2)/2]]];
sinPi[a_] := Module[{s = Sin[Pi a], c2},
  If[FreeQ[s, Cos | Sin], Return[s]];
  If[!EvenQ[Denominator[a]] || Denominator[a] > 32, Return[rootConst[s]]];
  c2 = cosPi[2 a];
  If[c2 === None, None, Sign[N[Sin[Pi a]]] Sqrt[(1 - c2)/2]]];
(* a real trigonometric constant as a Root object of degree <= 6, else None *)
rootConst[c_] := With[{r = Quiet[Internal`CPUTimeConstrained[RootReduce[c], constTime[], $Failed]]},
  If[MatchQ[r, Root[f_, _] /; With[{z = Unique["rz"]}, Exponent[f[z], z] <= 6]], r, None]];

(* An exact constant written smaller: the least LeafCount among c, Simplify[c]  *)
(* (which denests Sqrt[17 - 12 Sqrt[2]] to 3 - 2 Sqrt[2]), RootReduce[c] when it *)
(* is free of Root objects, and PowerExpand[c] when every base raised to a      *)
(* fractional power is a positive real number (where PowerExpand is an         *)
(* identity: (1/(3 Sqrt[3]))^(1/3) = 1/Sqrt[3]).  Each is bounded in time; the  *)
(* answer they end up in is verified again.  A constant with a symbolic        *)
(* parameter is returned as it is.                                             *)
constTime[] := 0.5;
(* memoised per TidyConstants call: a family repeats its constants *)
$tidyMemo = None;
tidyConst[c_] := Which[
  AtomQ[c] || LeafCount[c] <= 4 || !NumericQ[c], c,
  (* the angles of trigKthRoots: Cos[t] of the casus irreducibilis has no     *)
  (* smaller spelling, and RootReduce/Simplify on it spent 3 s of a 6.6 s     *)
  (* presentation (1/((x^2 + 1) (x + 2)^(1/3)))                              *)
  !FreeQ[c, Cos | Sin], c,
  AssociationQ[$tidyMemo], With[{m = Lookup[$tidyMemo, Key[c], None]},
    (* a tidied constant is its own tidy form: the next round of TidyConstants  *)
    (* meets it again as a product and would simplify it afresh (1.3 s of the   *)
    (* 1.8 s tidy of Gunther id 187's candidate, for no change)                 *)
    If[m =!= None, m, With[{v = tidyConst1[c]}, $tidyMemo[c] = v; $tidyMemo[v] = v; v]]],
  True, tidyConst1[c]];
tidyConst1[c_] := Module[{cands = {c}, try},
  try[e_] := With[{v = Quiet[Internal`CPUTimeConstrained[e, constTime[], $Failed]]},
    If[v =!= $Failed && NumericQ[v] && FreeQ[v, Root], AppendTo[cands, v]]];
  try[Simplify[c]];
  try[RootReduce[c]];
  If[AllTrue[Cases[{c}, Power[b_, _Rational] :> b, {0, Infinity}], MatchQ[realSign[#], {1, _}] &],
    try[PowerExpand[c]]];
  (* a real c of known sign as s Sqrt[c^2], c^2 simplified: Sqrt[2]/Sqrt[2 +   *)
  (* Sqrt[2]] is Sqrt[2 - Sqrt[2]] (the principal root of a positive number)  *)
  With[{rs = realSign[c]}, If[rs =!= None && !FreeQ[c, Power[_, _Rational]],
    With[{c2 = Quiet[Internal`CPUTimeConstrained[First[SortBy[{Simplify[c^2], RootReduce[c^2]}, LeafCount]], constTime[], $Failed]]},
      (* never deeper than c: Sqrt[1/(24 Sqrt[3])] is no tidier than 12^(1/4)/12 *)
      If[c2 =!= $Failed && FreeQ[c2, Root] && MatchQ[realSign[c2], {1, _}] && Depth[Sqrt[c2]] <= Depth[c],
        try[rs[[1]] Sqrt[c2]]]]]];
  (* ties to the shallower form: 1/(2 Sqrt[2] 3^(3/4)), not Sqrt[1/(24 Sqrt[3])] *)
  First[SortBy[cands, {LeafCount[#], Depth[#]} &]]];

TidyConstants[e_] := Block[{$tidyMemo = If[AssociationQ[$tidyMemo], $tidyMemo, <||>]},
  (* to a fixed point (at most three rounds): a tidied product can expose a    *)
  (* constant the round before could not see                                  *)
  FixedPoint[tidySubexpressions[tidyProducts[tidySubexpressions[#]]] &, e, 3]];
(* a RootSum is left alone: a delayed right-hand side stays unevaluated in its  *)
(* held body                                                                   *)
tidySubexpressions[e_] := e /. {r_RootSum :> r, c_ /; NumericQ[c] && !AtomQ[c] :> tidyConst[c]};

(* the numeric factors of every product (a coefficient, or a numerator over a  *)
(* denominator: Sqrt[2] x y/(Sqrt[2 - Sqrt[2]] w)) tidied as ONE constant, so   *)
(* that radicals spread over a quotient can cancel; RootSums left alone        *)
tidyProducts[r_RootSum] := r;
(* a Root object is one constant, never walked: mapping into it rewrote its    *)
(* pure function as Root[tidyProducts[#^3 - # - 1] &, 1], malformed (and read  *)
(* as zero by PossibleZeroQ) -- a Root constant in a radicand, fix C02         *)
tidyProducts[r_Root] := r;
tidyProducts[f_Function] := f;
tidyProducts[e_Times] := Module[{args, num, rest},
  (* the factors of a denominator (Power[Times[...], -1]) are factors too *)
  args = tidyProducts /@ Flatten[(List @@ e) /. Power[t_Times, n_Integer] :> ((#^n) & /@ List @@ t)];
  num = Select[args, NumericQ]; rest = Select[args, !NumericQ[#] &];
  (* a product with at most one irrational factor is that factor times a     *)
  (* rational, the factor tidied on its own (tidySubexpressions): 83 of the   *)
  (* 87 products of Gunther id 187's candidate, 0.24 s of its tidy per round  *)
  If[Count[num, k_ /; !rationalQ[k]] < 2, Times @@ args,
    With[{p = Times @@ num, t = tidyConst[Times @@ num]},
      (* only a strictly smaller constant replaces the factors as written *)
      If[LeafCount[t] < LeafCount[p], t Times @@ rest, Times @@ args]]]];
(* a sum whose terms share a numeric factor up to rational multiples: the      *)
(* factor once (Sqrt[2 + Sqrt[2]] x^2 + Sqrt[2 + Sqrt[2]] w)                   *)
tidyProducts[e_Plus] := Module[{ts = tidyProducts /@ (List @@ e), k},
  k = numericPart[First[ts]];
  If[k === 1 || rationalQ[k] || !AllTrue[ts, rationalQ[Together[numericPart[#]/k]] &], Plus @@ ts,
    With[{old = Plus @@ ts, new = k (Plus @@ (Together[numericPart[#]/k] (#/numericPart[#]) & /@ ts))},
      If[LeafCount[new] < LeafCount[old], new, old]]]];
numericPart[t_] := If[NumericQ[t], t, If[Head[t] === Times, Times @@ Select[List @@ t, NumericQ], 1]];
tidyProducts[e_?AtomQ] := e;
tidyProducts[e_] := tidyProducts /@ e;

(* the k distinct k-th roots of rho Exp[I Pi theta] *)
kthRoots[{rho_, theta_}, k_Integer] := Module[{us},
  us = Table[unitRoot[(theta + 2 j)/k], {j, 0, k - 1}];
  If[MemberQ[us, None], None,
    With[{c = If[ListQ[$radicals] && TrueQ[$formal], formalRoot[rho, k], tidyConst[rho^(1/k)]]}, (c #) & /@ us]]];
(* rho^(1/k), rho > 0, as a formal radical of the least index: s^d = rho^(d/k)  *)
(* for the least d | k with rho^(d/k) rational ((1/16)^(1/8) is s, s^2 = 1/2)  *)
(* A radical that denests (Sqrt[17 - 12 Sqrt[2]] = 3 - 2 Sqrt[2]) is written   *)
(* out instead: the combination pass needs to see it.                          *)
formalRoot[rho_, k_Integer] := Module[{d = SelectFirst[Divisors[k], rationalQ[rho^(#/k)] &, k], t, c},
  t = tidyConst[rho^(1/k)];
  Which[d === 1, rho^(1/k),
        (* an irrational radical that denests is written out *)
        !rationalQ[rho] && LeafCount[t] < LeafCount[rho^(1/k)] && FreeQ[t, Power[b_, _Rational] /; !rationalQ[b]], t,
        (* a rational rho = U^k W (1250 = 5^4 2): U times a formal radical of W  *)
        rationalQ[rho], With[{u = kthPowerPart[rho, k]}, With[{w = rho/u^k},
          With[{dw = SelectFirst[Divisors[k], rationalQ[w^(#/k)] &, k]},
            u If[dw === k, formalRadical[w, k], formalRadical[w^(dw/k), dw]]]]],
        (* an irrational rho (the roots in #^k of a trinomial: rho = 36 (2 Sqrt[3] - 3)) *)
        (* as its rational content c times a formal radical of rho/c                  *)
        True, c = rationalContent[rho]; tidyConst[c^(1/k)] formalRadical[Expand[rho/c], k]]];
(* powerContent[C, k]: {U, W} with C = U^k W for the rational function C over  *)
(* Q(params): every factor of numerator and denominator (and every prime of     *)
(* their integer contents, below 10^30) with exponent e goes to U with          *)
(* Round[e/k] and to W with the rest, of absolute value <= k/2: the radical of  *)
(* W is the least.  1/(b^3 (b - a)) with k = 4: U = 1/b, W = b/(b - a).  W is    *)
(* kept as a product (Together would expand (a + 2 b)^3).                       *)
powerContent[C_, k_Integer] := Module[{fs = {}, add, t = Together[C], u = 1, w = 1},
  If[MatchQ[t, _Integer | _Rational] || !FreeQ[C, Power[_, _Rational] | Complex | Root], Return[{1, C}]];
  add[p_, sg_] := Do[With[{b = fc[[1]], m = sg fc[[2]]},
      Which[
        b === 1, Null,
        IntegerQ[b] && Abs[b] <= 10^30,
          If[b < 0, w = w (-1)^m];
          Do[AppendTo[fs, {q[[1]], m q[[2]]}], {q, FactorInteger[Abs[b]]}],
        True, AppendTo[fs, {b, m}]]],
    {fc, FactorList[p]}];
  add[Numerator[t], 1]; add[Denominator[t], -1];
  Do[With[{q = Round[f[[2]]/k]}, u = u f[[1]]^q; w = w f[[1]]^(f[[2]] - k q)], {f, fs}];
  {u, w}];
(* the positive rational content of a number polynomial in radicals of rationals *)
rationalContent[r_] := Module[{at = DeleteDuplicates[Cases[{r}, Power[_Integer | _Rational, _Rational], {0, Infinity}]], ys, cs},
  ys = Table[Unique["rc"], {Length[at]}];
  cs = If[at === {}, {r}, Last /@ CoefficientRules[Expand[r /. Thread[at -> ys]], ys]];
  If[!AllTrue[cs, rationalQ], 1, (GCD @@ (Numerator /@ cs))/(LCM @@ (Denominator /@ cs))]];
collectArgs[e_, gens_List, x_Symbol] := e /. {r_RootSum :> r,
  Log[a_] /; !FreeQ[a, x] :> Log[Trager`Private`tidyLog[collectArg1[a, gens, x], x]],
  (h : ArcTan | ArcTanh)[a_] /; !FreeQ[a, x] :> h[collectArg1[a, gens, x]]};
(* collectRadicalArg without the Simplify of collectArg: the smaller of a and   *)
(* its collected form                                                          *)
collectArg1[a_, gens_List, x_Symbol] := collectArg1[a, gens, x, 1];
(* the collected form taken up to r times the size of a *)
collectArg1[a_, gens_List, x_Symbol, r_] := With[{gs = Select[gens, !FreeQ[a, Power[#[[1]], _Rational]] &]},
  If[gs === {}, a, With[{c = Trager`Private`collectRadicalArg[a, gs, x]},
    (* a radical of the argument not written over a generator's own radicand  *)
    (* (Sqrt[1/(2 x^2 + Sqrt[3 + 4 x^4])] beside Sqrt[Sqrt[3 + 4 x^4] - 2 x^2]) *)
    (* leaves the pass's symbol for the generator behind: a kept as it is     *)
    If[LeafCount[c] <= r LeafCount[a] && SubsetQ[symbolsOf[a], symbolsOf[c]], c, a]]]];
symbolsOf[e_] := Union[Cases[e, s_Symbol /; Context[s] =!= "System`", {0, Infinity}, Heads -> True]];
SetAttributes[dbgTime, HoldRest];
dbgTime[l_, e_] := If[TrueQ[$rspDebug], With[{t0 = TimeUsed[]}, With[{v = e}, Print["  ", l, " ", TimeUsed[] - t0]; v]], e];
dbg[a___] := If[TrueQ[$rspDebug], Print[a]];
(* the largest rational u > 0 with u^k | rho (numerator and denominator) *)
kthPowerPart[rho_, k_Integer] := Module[{f},
  f[n_] := If[n > 10^30, 1, Times @@ (#[[1]]^Quotient[#[[2]], k] & /@ FactorInteger[n])];
  f[Abs[Numerator[rho]]]/f[Denominator[rho]]];
rationalQ[c_] := MatchQ[c, _Integer | _Rational];
kthRoots[None, _] := None;

(* the parameters' numerical stand-ins never enter: a coefficient is numeric or *)
(* a rational function of symbols other than z                                 *)
paramCoefficientQ[c_, z_] := FreeQ[c, z] && !NumericQ[c] && FreeQ[c, Power[_, _Rational] | Complex | Root];

(* The roots of the irreducible factor p(z) over Q(params): binomials z^k - C  *)
(* and quadratics, in ONE formal radical, spelling v (see ExplicitRoots).  The  *)
(* radical is a fresh symbol s, recorded in $radicals as {s, B, k} (s^k = B),   *)
(* so that the real form and the combination pass see one real atom, whose     *)
(* powers are reduced and which is written back as a radical at the end        *)
(* (backSubstitute).  Outside RootSumCandidates (no $radicals list) the radical *)
(* is written directly.                                                        *)
$radicals = None;
formalRadical[B_, k_Integer] := If[ListQ[$radicals],
  (* one symbol per radical: the roots of a family share their constants *)
  With[{old = SelectFirst[$radicals, #[[2]] === B && #[[3]] === k &, None]},
    If[old =!= None, old[[1]],
      With[{s = Unique["RootSumPresent`Private`rs"]}, AppendTo[$radicals, {s, B, k}]; s]]],
  B^(1/k)];
paramRoots[p_, z_Symbol, v_Integer] := Module[{e, cl, nz, C, k, us, base, d},
  e = Exponent[p, z];
  cl = CoefficientList[p, z];
  nz = Flatten[Position[cl, c_ /; c =!= 0, {1}, Heads -> False]] - 1;
  Which[
    e === 1, If[v === 1, {Together[-cl[[1]]/cl[[2]]]}, $Failed],
    Length[nz] === 2 && nz[[1]] === 0,      (* binomial c_k z^k + c_0 *)
      k = e;
      C = Together[-cl[[1]]/cl[[k + 1]]];
      Which[
        v === 1, us = Table[unitRoot[2 j/k], {j, 0, k - 1}]; base = C,
        v === 2 && EvenQ[k], us = Table[unitRoot[(1 + 2 j)/k], {j, 0, k - 1}]; base = Together[-C],
        True, Return[$Failed, Module]];
      If[MemberQ[us, None], Return[None, Module]];
      (* C = U^k W: the perfect k-th powers taken out of the parametric constant *)
      (* (powerContent), the formal radical of W alone: x^6/((b + x^4)          *)
      (* (2 x^4 - a)^(3/4)) over ((a + 2 b)/b)^(1/4), leaf 337, where the        *)
      (* radical of C = b^3/(256 (a + 2 b)^3) gives 569                          *)
      With[{uw = powerContent[base, k]}, With[{c = uw[[1]] formalRadical[uw[[2]], k]}, (c #) & /@ us]],
    e === 2,                                  (* a quadratic: the discriminant *)
      If[v =!= 1, Return[$Failed, Module]];
      d = Together[cl[[2]]^2 - 4 cl[[1]] cl[[3]]];
      With[{sd = formalRadical[d, 2]}, {(-cl[[2]] + sd)/(2 cl[[3]]), (-cl[[2]] - sd)/(2 cl[[3]])}],
    (* an even quartic c4 z^4 + c2 z^2 + c0 (a biquadratic): z^2 = w is a
       root of c4 w^2 + c2 w + c0, w_(+-) = (-c2 +- s)/(2 c4) with s^2 = d,
       and the four roots are +-r_+ and +-r_- with r_(+-)^2 = w_(+-).  Any
       choice of the square roots gives the same root set -- s and -s swap
       w_+ and w_-, r and -r are both listed -- so, as for a binomial, no sign
       of the parameters is assumed (the user's rule, 2026-12-11: a verified
       real form beats the RootSum whatever its size).  The radicals are
       formal; r_(+-) is a radical of an expression in s, written back after
       s (backSubstitute substitutes until no formal symbol is left).
       tragerOption-free: RootSumPresent`$ParamBiquadratic -> False skips it *)
    e === 4 && cl[[2]] === 0 && cl[[4]] === 0 && TrueQ[$ParamBiquadratic],
      If[v =!= 1 && !(v === 2 && TrueQ[$ParamBiquadraticDenest]), Return[$Failed, Module]];
      (* spelling 2, denested (TRAGER_PARAMETERS section 24, Lemma B): with q^2 = c0/c4,
         A^2 = -c2/c4 + 2 q and B^2 = -c2/c4 - 2 q, the four roots are
         +-(A + B)/2 and +-(A - B)/2 for every choice of q, A and B.  The
         radicands of A and B are linear in q, where those of r_(+-) carry
         the square root s of the discriminant; when c0/c4 is a square in
         Q(params) q is rational and A, B are flat.  Spelling 1 is the former
         form; both are candidates, and the smaller real one is kept *)
      If[v === 2,
        With[{h = Together[-cl[[3]]/cl[[5]]],
              qq = With[{uw = powerContent[Together[cl[[1]]/cl[[5]]], 2]},
                (* q = U Sqrt[W], W = N/D written Sqrt[N D]/D: a radical of a
                   polynomial, as Sqrt[a]/a for W = 1/a *)
                Which[uw[[2]] === 1, uw[[1]],
                  Denominator[uw[[2]]] === 1, uw[[1]] formalRadical[uw[[2]], 2],
                  True, uw[[1]]/Denominator[uw[[2]]] formalRadical[Expand[Numerator[uw[[2]]] Denominator[uw[[2]]]], 2]]]},
          With[{A = formalRadical[biquadraticRadicand[h, 2 qq, cl[[1]]/cl[[5]]], 2],
                B = formalRadical[biquadraticRadicand[h, -2 qq, cl[[1]]/cl[[5]]], 2]},
            {(A + B)/2, -(A + B)/2, (A - B)/2, -(A - B)/2}]],
        d = Together[cl[[3]]^2 - 4 cl[[1]] cl[[5]]];
        With[{sd = With[{uw = powerContent[d, 2]}, uw[[1]] formalRadical[uw[[2]], 2]]},
          With[{rp = formalRadical[Together[(-cl[[3]] + sd)/(2 cl[[5]])], 2],
                rm = formalRadical[Together[(-cl[[3]] - sd)/(2 cl[[5]])], 2]},
            {rp, -rp, rm, -rm}]]],
    True, None]];
$ParamBiquadratic = True;
$ParamBiquadraticDenest = True;
(* The radicand h + c of the denested biquadratic, c = +-2 q with q^2 = Q in   *)
(* Q(params): the smaller of h + c and (h^2 - 4 Q)/(h - c), equal because      *)
(* (h + c)(h - c) = h^2 - c^2 = h^2 - 4 Q.  The second form cancels a common   *)
(* factor of h^2 - 4 Q and the denominator over Q(params) that the formal q    *)
(* hides: -1/(a (1 - 4 a)) + 2/((1 - 4 a) Sqrt[a]) = -1/(a (1 + 2 Sqrt[a])).   *)
biquadraticRadicand[h_, c_, Q_] := Module[{r1 = Together[h + c], r2},
  r2 = Together[Together[h^2 - 4 Q]/Together[h - c]];
  If[LeafCount[r2] < LeafCount[r1], r2, r1]];

(* The formal radicals s of e (s^k = B, $radicals) reduced to exponents         *)
(* 0 .. k-1, the coefficients of the transcendental terms collected over Q of   *)
(* the parameters, then s written back as a radical: B^(1/k), and              *)
(* N^(1/k)/D^(1/k) for B = N/D (both satisfy s^k = B, so both give the same    *)
(* root set; the verifier decides).  A list of spellings.                      *)
reduceRadicals[e_, {}] := e;
reduceRadicals[e_, rads_List] := Module[{red},
  (* in the order of the list, repeated to a fixed point: a radical of an
     expression in an earlier one (the parametric biquadratic) brings that one
     back when it is reduced; independent radicals need one pass, as before *)
  red[ex_] := FixedPoint[Fold[Function[{y, r},
    y //. r[[1]]^m_Integer /; m >= r[[3]] || m < 0 :> r[[1]]^Mod[m, r[[3]]] r[[2]]^Quotient[m, r[[3]]]], #, rads] &, ex, 4];
  (* the arguments of the transcendental functions expanded first, so that  *)
  (* every power of a radical is visible                                     *)
  red[e /. {r_RootSum :> r, (h : Log | ArcTan | ArcTanh)[a_] :> h[Together[red[Expand[Numerator[Together[a]]]]/red[Expand[Denominator[Together[a]]]]]]}]];
backSubstitute[e_, rads_List] := Module[{one, two},
  one = e //. ({#[[1]] -> #[[2]]^(1/#[[3]])} & /@ rads // Flatten);
  two = e //. ({#[[1]] -> Numerator[#[[2]]]^(1/#[[3]])/Denominator[#[[2]]]^(1/#[[3]])} & /@ rads // Flatten);
  DeleteDuplicates[{one, two}]];

(* The roots of an irreducible factor p(z), numeric coefficients, when p is of   *)
(* degree <= 2 in z^k and the roots in z^k are real or purely imaginary (or a   *)
(* real quadratic factor): a list, or None.  With symbolic parameters see      *)
(* paramRoots.                                                                 *)
ExplicitRoots[p_, z_Symbol] := ExplicitRoots[p, z, 1];
ExplicitRoots[p_, z_Symbol, v_Integer] := Module[{e, k, cl, d, ws, rs},
  e = Exponent[p, z];
  If[e < 1, Return[None]];
  If[!AllTrue[CoefficientList[p, z], NumericQ], Return[paramRoots[p, z, v]]];
  If[v =!= 1, Return[$Failed]];
  If[e === 1, Return[{-Coefficient[p, z, 0]/Coefficient[p, z, 1]}]];
  k = GCD @@ (First /@ Select[Transpose[{Range[0, e], CoefficientList[p, z]}], #[[2]] =!= 0 &]);
  If[e === 3 && AllTrue[CoefficientList[p, z], rationalQ] && k === 1, Return[cubicRoots[p, z]]];
  If[e/k > 2, Return[If[e/k <= 4 && k <= 2 && AllTrue[CoefficientList[p, z], rationalQ], abelianRoots[p, z, k], None]]];
  cl = CoefficientList[p, z][[1 ;; -1 ;; k]];   (* p as a polynomial in w = z^k *)
  ws = If[Length[cl] === 2, {-cl[[1]]/cl[[2]]},
    d = Together[cl[[2]]^2 - 4 cl[[1]] cl[[3]]];
    With[{sd = realSign[d]},
      Which[
        sd === None, Return[None],
        sd[[1]] === 1, {(-cl[[2]] + Sqrt[d])/(2 cl[[3]]), (-cl[[2]] - Sqrt[d])/(2 cl[[3]])},
        True, {(-cl[[2]] + I Sqrt[sd[[2]]])/(2 cl[[3]]), (-cl[[2]] - I Sqrt[sd[[2]]])/(2 cl[[3]])}]]];
  rs = If[k === 1, tidyConst /@ ws,
    With[{kr = Function[w, With[{pf = polarForm[w]},
          Which[pf =!= None, kthRoots[pf, k],
                (* a complex w = A + I B off the axes (the biquadratic         *)
                (* 1 + 16 #^2 + 80 #^4: w = -1/10 +- I/20): by half angles when *)
                (* k is a power of two, |w| = Sqrt[c0/c2] for the quadratic   *)
                (* c2 w^2 + c1 w + c0 in w.  Rational coefficients only: over  *)
                (* Q(Sqrt[2]) the half angles nest three deep and the real     *)
                (* form ran to 1026 leaves in 8 s (1/(Sqrt[1 + x] (Sqrt[2] +   *)
                (* x^2)), bronstein_nf_tests)                                  *)
                Length[cl] === 3 && IntegerQ[Log[2, k]] && AllTrue[cl, rationalQ],
                  complexKthRoots[tidyConst[-cl[[2]]/(2 cl[[3]])], tidyConst[Together[(w + cl[[2]]/(2 cl[[3]]))/I]],
                    tidyConst[Sqrt[cl[[1]]/cl[[3]]]], k],
                (* k odd: the casus irreducibilis, by the angle (trigKthRoots) *)
                Length[cl] === 3 && OddQ[k] && AllTrue[cl, rationalQ],
                  trigKthRoots[-cl[[2]]/(2 cl[[3]]), Together[(w + cl[[2]]/(2 cl[[3]]))/I], cl[[1]]/cl[[3]], k],
                True, None]]] /@ ws},
      If[MemberQ[kr, None], Return[None], Join @@ kr]]];
  (* a work guard, not a size veto: a root that stays a large nested radical   *)
  (* (the roots in z^k of a trinomial with large coefficients) puts constants  *)
  (* into every logand on which Together and the combination pass run inside  *)
  (* calls the CPU budget cannot interrupt; left as a RootSum (with formal     *)
  (* radicals, rootMaxLeaves[] bounds the constant beside them).  A trigRoot  *)
  (* counts by its modulus: its angle is one atom of each Cos and Sin         *)
  (* (#^k - C, C rational: the roots are one real radical times the k-th roots *)
  (* of +-1, whose half-angle forms have 35 to 39 leaves at #^8 + c and         *)
  (* #^12 + 1; under the single bound they stayed RootSums that jump, while     *)
  (* #^8 - 3 was written out)                                                  *)
  If[!FreeQ[rs, None] || Max[LeafCount /@ (rs /. trigRoot[r_, __] :> r)] > If[ListQ[$radicals] || Length[cl] === 2 && AllTrue[cl, rationalQ], 2, 1] rootMaxLeaves[],
    None, rs]];

(* ---- the roots of an irreducible cubic over Q (TRAGER_ADVERSARIAL_R3 D09) - *)
(* p = a z^3 + b z^2 + c z + d, z = t - b/(3 a): t^3 + P t + Q = 0, and its     *)
(* discriminant's sign decides.  D = (Q/2)^2 + (P/3)^3 > 0: one real root,     *)
(* Cardano's u + v with u^3 = -Q/2 + Sqrt[D] taken real (the real cube root,    *)
(* written Sign[w] Abs[w]^(1/3): a principal cube root of a negative number is  *)
(* complex) and v = -P/(3 u), the complex pair -(u + v)/2 +- I Sqrt[3] (u - v)/2.*)
(* D < 0, the casus irreducibilis: three real roots and no real radical form;   *)
(* t_j = 2 Sqrt[-P/3] Cos[(phi - 2 Pi j)/3], phi = ArcCos[(3 Q/(2 P)) Sqrt[-3/P]] *)
(* (Viete), real constants the real form keeps as atoms.  The RootSum over     *)
(* c^3 - c - 1 (one real root) and c^3 - 3 c - 1 (three) are then sums of        *)
(* explicit logarithms, verified as every candidate is.  None when the root    *)
(* signs cannot be read.                                                       *)
cubicRoots[p_, z_Symbol] := Module[{cl = CoefficientList[p, z], a, b, c, d, P, Q, D0, w, sw, u, v, sh, ph, rr, sD},
  {d, c, b, a} = cl;
  P = Together[(3 a c - b^2)/(3 a^2)]; Q = Together[(2 b^3 - 9 a b c + 27 a^2 d)/(27 a^3)];
  sh = -b/(3 a);
  D0 = Together[(Q/2)^2 + (P/3)^3];
  Which[
    D0 > 0,
      (* Sqrt[D] and the real cube root are formal symbols when the candidate
         is built formally (the expansion over Cardano's nested radicals ran
         past two minutes); v = -P/(3 u) = 9 u^2 (-Q/2 - Sqrt[D])/P^2, from
         w (-Q/2 - Sqrt[D]) = -P^3/27, polynomial in the formal symbols *)
      sw = realSign[-Q/2 + Sqrt[D0]];
      If[sw === None || sw[[1]] === 0, Return[None, Module]];
      sD = sqrtConst[D0];
      w = Expand[sw[[1]] (-Q/2 + sD)];
      u = sw[[1]] If[ListQ[$radicals] && TrueQ[$formal] && !rationalQ[w], formalRadical[w, 3], tidyConst[w^(1/3)]];
      v = If[P === 0, 0, Expand[9 u^2 (-Q/2 - sD)/P^2]];
      With[{s3 = sqrtConst[3]},
        {Expand[u + v + sh], Expand[-(u + v)/2 + sh + I s3 (u - v)/2], Expand[-(u + v)/2 + sh - I s3 (u - v)/2]}],
    D0 < 0 && P < 0,
      ph = ArcCos[Together[(3 Q/(2 P)) Sqrt[-3/P]]];
      rr = tidyConst[2 Sqrt[-P/3]];
      Table[rr Cos[(ph - 2 Pi j)/3] + sh, {j, 0, 2}],
    True, None]];

(* ---- the casus irreducibilis: k-th roots of a complex number, k odd ------ *)
(* A root w = A + I B (A, B rational, B != 0) of c2 w^2 + c1 w + c0 in w = z^k, *)
(* k odd, has k-th roots whose real and imaginary parts are roots of           *)
(* irreducible polynomials with only real roots (for k = 3, the cubic          *)
(* 4 c^3 - 3 c = cos(phi)): no real radical form exists, and a form with Root  *)
(* objects ran to 6531 leaves (C06).  By the angle phi = Arg[w] instead:       *)
(*   z_j = rho (Cos[t_j] + I Sin[t_j]),  t_j = (phi + 2 Pi j)/k,  rho^(2k) = c0/c2 *)
(* (|w|^2 = w w-bar = c0/c2), an identity.  The root is returned as the inert  *)
(* trigRoot[rho, t_j, w, k] and written out by expandTrigRoots once the body  *)
(* of the RootSum is applied: z^n = w^Quotient[n, k] z^Mod[n, k], and          *)
(* z^m = rho^m (Cos[m t_j] + I Sin[m t_j]) for 0 <= m < k (de Moivre).  So the *)
(* logand is linear in Cos and Sin of multiples of t_j, real atoms for the    *)
(* real form (complexSplit), and no power of Cos is ever expanded (writing     *)
(* z^5 out as (rho (Cos + I Sin))^5 gave 4322 leaves on                        *)
(* 1/((x^2 + 1) (x + 2)^(1/3)), the reduced form 10x fewer).  The conjugate    *)
(* root w-bar has the conjugate angles.  The answer is verified as usual.     *)
(* The angle is kept as {s, phi0, j}: t_j = s (phi0 + 2 Pi j)/k with          *)
(* phi0 = Arg[A + I |B|] in (0, Pi) and s = Sign[B], so the roots of w-bar are  *)
(* the conjugates of those of w term by term (Cos[-a] = Cos[a]) and the real   *)
(* form meets each conjugate pair in the same spelling; m t_j is written       *)
(* s (m phi0/k + 2 Pi Mod[m j, k]/k), reduced modulo 2 Pi.                    *)
trigKthRoots[A_, B_, m2_, k_Integer] := Module[{phi0, rho, s = realSign[B]},
  If[!rationalQ[A] || s === None || !rationalQ[m2] || m2 <= 0, Return[None]];
  phi0 = ArcTan[A, s[[2]]];
  If[!FreeQ[phi0, ArcTan[_, _]], Return[None]];
  rho = If[ListQ[$radicals] && TrueQ[$formal], formalRoot[m2, 2 k], tidyConst[m2^(1/(2 k))]];
  Table[inertRoot[trigRoot[rho, {s[[1]], phi0, j}, A + I B, k]], {j, 0, k - 1}]];
expandTrigRoots[e_] := If[FreeQ[e, trigRoot], e,
  e /. {Power[trigRoot[r_, t_, w_, k_], n_Integer] :> trigPower[r, t, w, k, n],
        trigRoot[r_, t_, w_, k_] :> trigPower[r, t, w, k, 1]}];
trigPower[r_, {s_, phi0_, j_}, w_, k_, n_Integer] := With[{q = Floor[n/k], m = Mod[n, k]},
  Expand[w^q] r^m If[m === 0, 1,
    With[{a = m phi0/k + 2 Pi Mod[m j, k]/k}, Cos[a] + I s Sin[a]]]];

(* The k distinct k-th roots of the complex number w = A + I B (A, B real,      *)
(* B != 0, m = |w| > 0), k a power of two, by repeated half angles: a square   *)
(* root of A + I B is +-(P + I Q) with P = Sqrt[(m + A)/2] and Q = B/(2 P)     *)
(* (= Sign[B] Sqrt[(m - A)/2], the principal one), |P + I Q| = Sqrt[m];        *)
(* the other k-th roots are r0 times the k-th roots of unity (radicals for k a  *)
(* power of two).  Real constants and I, which the real form separates.  None  *)
(* when a sign cannot be read off.  The quartic in #^2 1 + 16 #^2 + 80 #^4 of   *)
(* 1/((1 + x^2) Sqrt[x + 2]) (adversarial C06): w = -1/10 +- I/20.            *)
complexKthRoots[A0_, B0_, m0_, k_Integer] := Module[{A = A0, B = B0, m = m0, P, Q, j = k, us},
  While[j > 1,
    If[realSign[B] === None || realSign[m] === None, Return[None, Module]];
    P = sqrtConst[tidyConst[(m + A)/2]];
    (* Q = B/(2 P) (P Q = B/2, P > 0 as B != 0): ONE new radical per pair of *)
    (* conjugate roots, not two -- Sqrt[(m - A)/2] is P times a number of     *)
    (* Q(m, A, B), and as a second atom the real form cannot combine them     *)
    Q = With[{q = Together[B/(2 P)]}, If[NumericQ[q], tidyConst[q], q]];
    {A, B, m} = {P, Q, tidyConst[Sqrt[m]]};
    j = j/2];
  us = Table[unitRoot[2 i/k], {i, 0, k - 1}];
  If[MemberQ[us, None], None, $halfAngle = True; Expand[(A + I B) #] & /@ us]];
$halfAngle = False;  (* set when complexKthRoots wrote roots of the candidate being built *)

(* The roots of p(z), of degree 3 or 4 in w = z^k (k = 1, 2) over Q, when p   *)
(* in w splits into factors of degree <= 2 over a real quadratic field Q(g)    *)
(* (g = Sqrt[d], d among 2, 3, 5, 6 and the squarefree part of the            *)
(* discriminant and its primes): z^8 + 3852 z^6 + ... over Q(Sqrt[2]), whose  *)
(* roots in w are two conjugate pairs A +- I B.  A square root of A + I B is   *)
(* +-(P + I Q), P = Sqrt[(|w| + A)/2], Q = Sqrt[(|w| - A)/2] (Q of the sign   *)
(* of B), |w| = Sqrt[c/a] for the factor a w^2 + b w + c: real constants and  *)
(* I, which the real form separates.  None when no field splits p.            *)
abelianTime[] := 0.5;       (* CPU seconds for factoring over one field *)
abelianRoots[p_, z_Symbol, k_Integer] := Module[{w = Unique["aw"], pw, d, sqf, gs, fl = None, ws = {}, cl, pq},
  cl = CoefficientList[p, z][[1 ;; -1 ;; k]];
  pw = cl . (w^Range[0, Length[cl] - 1]);
  d = Discriminant[pw, w];
  If[d === 0, Return[None]];
  (* the primes below 50 of odd multiplicity in the discriminant, by trial    *)
  (* division (a full factorisation of a large discriminant can take          *)
  (* minutes, and one GMP call is not interruptible), and their product       *)
  sqf = Module[{n = Abs[Numerator[d] Denominator[d]], ps = {}},
    Do[Module[{m = 0}, While[Mod[n, p] === 0, n = Quotient[n, p]; m++]; If[OddQ[m], AppendTo[ps, p]]],
       {p, Prime[Range[15]]}];
    ps];
  gs = DeleteDuplicates[Select[Join[{Times @@ sqf}, sqf, {2, 3, 5, 6}], # > 1 &]];
  Do[With[{fac = Quiet[Internal`CPUTimeConstrained[Factor[pw, Extension -> {Sqrt[g]}], abelianTime[], $Failed]]},
       If[fac =!= $Failed,
         With[{fs = Select[FactorList[fac], !FreeQ[#[[1]], w] &]},
           If[AllTrue[fs, Exponent[#[[1]], w] <= 2 &] && Length[fs] > 1, fl = fs; Break[]]]]],
     {g, gs}];
  If[fl === None, Return[None]];
  Do[With[{q = fac[[1]]},
      With[{a2 = Coefficient[q, w, 2], a1 = Coefficient[q, w, 1], a0 = Coefficient[q, w, 0]},
        If[Exponent[q, w] === 1, AppendTo[ws, {tidyConst[-a0/a1], 0}],
          With[{dd = tidyConst[a1^2 - 4 a2 a0], A = tidyConst[-a1/(2 a2)]},
            With[{sd = realSign[dd]},
              Which[sd === None, Return[None, Module],
                    sd[[1]] === 1, ws = Join[ws, {{tidyConst[A + Sqrt[dd]/(2 a2)], 0}, {tidyConst[A - Sqrt[dd]/(2 a2)], 0}}],
                    True, With[{B = tidyConst[Sqrt[sd[[2]]]/(2 Abs[a2])], m = tidyConst[Sqrt[a0/a2]]},
                      ws = Join[ws, {{A, B, m}, {A, -B, m}}]]]]]]]],
    {fac, fl}];
  (* w real: {w, 0, q}; complex: {A, B, |w|, q} *)
  ws = MapThread[Append, {ws, Join @@ (Table[#[[1]], {Exponent[#[[1]], w]}] & /@ fl)}];
  (* these nested radicals are not tidied (tidyConst): Simplify on one takes  *)
  (* 0.1-0.3 s whatever its CPU limit, and the answer's constants are tidied  *)
  (* again at the end (TidyConstants)                                        *)
  pq[c_] := pq[c] = With[{c1 = Together[c]},
    If[ListQ[$radicals] && TrueQ[$formal],
      With[{rc = rationalContent[c1]}, tidyConst[Sqrt[rc]] formalRadical[Expand[c1/rc], 2]],
      Sqrt[c1]]];
  Join @@ (Function[wr, Which[
      k === 1 && Length[wr] === 3, {wr[[1]]},
      k === 1, {inertRoot[algRoot[wr[[1]] + I wr[[2]], wr[[1]] + I wr[[2]], wr[[4]], w, 1]]},
      Length[wr] === 3, With[{rs = realSign[wr[[1]]]}, If[rs === None, Return[None, Module],
        With[{r = sqrtConst[rs[[2]]]}, If[rs[[1]] === 1, {r, -r}, {I r, -I r}]]]],
      (* P and Q once per conjugate pair (sqrtConst of a nested radical is    *)
      (* ~0.5 s: four of them were most of the 3.7 s spent here on           *)
      (* 1/((x^4 + 1) Sqrt[x + 3]), past buildTime[])                         *)
      True, With[{P = pq[(wr[[3]] + wr[[1]])/2], Q = Sign[N[wr[[2]]]] pq[(wr[[3]] - wr[[1]])/2]},
        (* the body is reduced modulo z^2 = w and q(w) = 0 before the nested  *)
        (* radicals are substituted (expandInertRoots)                         *)
        inertRoot[algRoot[#, wr[[1]] + I wr[[2]], wr[[4]], w, 2]] & /@ {P + I Q, -P - I Q}]]] /@ ws)];

(* ---- the body of a RootSum at an inert root ------------------------------- *)
(* algRoot[z, w, q, W, k]: the root z of the factor q(W) (degree <= 2 over a   *)
(* quadratic field, abelianRoots) of the residue polynomial in W = z^k, k = 1  *)
(* or 2, with z and w = z^k written in nested real radicals.  Substituted into *)
(* a body of degree 7 in z (the logand of 1/((x^4 + 1) Sqrt[x + 3])), the      *)
(* powers of the nested radicals were expanded before anything reduced them,  *)
(* and the explicit sum did not finish within buildTime[].  So the body is     *)
(* first reduced as a polynomial in Z: modulo Z^k - W, then each coefficient  *)
(* modulo q(W) -- exact at the root, where both vanish -- leaving a + b Z with  *)
(* a, b linear in W; only then are W and Z written out.                       *)
(* trigRoot (trigKthRoots) by de Moivre, as above.                            *)
expandInertRoots[e_] := expandAlgRoots[expandTrigRoots[e]];
(* The wrappers are seen by ExplicitRootSum alone ($inertRoots); a caller of  *)
(* ExplicitRoots gets the roots written out.                                  *)
$inertRoots = False;
inertRoot[r_] := Which[TrueQ[$inertRoots], r, Head[r] === algRoot, r[[1]], True, expandInertRoots[r]];
expandAlgRoots[e_] := If[FreeQ[e, algRoot], e,
  Fold[Function[{ex, r}, Module[{Z = Unique["az"], W = r[[4]], red, logs, tmps, e1},
      red[p_] := With[{t = Together[p]}, redPoly[Numerator[t]]/redPoly[Denominator[t]]];
      redPoly[p_] := Module[{a = If[r[[5]] === 2, PolynomialRemainder[Expand[p], Z^2 - W, Z], Expand[p] /. Z -> W]},
        a = Collect[Expand[a], Z];
        Expand[Total[Function[i, Expand[PolynomialRemainder[Coefficient[a, Z, i], r[[3]], W]] Z^i] /@ {0, 1}]]];
      e1 = ex /. r -> Z;
      e1 = e1 /. Log[u_] /; !FreeQ[u, Z] :> Log[red[u]];
      logs = DeleteDuplicates[Cases[e1, Log[_], {0, Infinity}]];
      tmps = Table[Unique["al"], {Length[logs]}];
      e1 = (red[e1 /. Thread[logs -> tmps]] /. Thread[tmps -> logs]);
      e1 /. {Z -> r[[1]], W -> r[[2]]}]],
    e, DeleteDuplicates[Cases[e, _algRoot, {0, Infinity}]]]];
(* the square root of a positive real constant: a formal radical inside the    *)
(* pass (formal mode), else written out and tidied                            *)
sqrtConst[c_] := If[rationalQ[c] || !ListQ[$radicals] || !TrueQ[$formal], tidyConst[Sqrt[c]],
  With[{t = tidyConst[Sqrt[c]]}, If[FreeQ[t, Power[b_, _Rational] /; !rationalQ[b]], t,
    tidyConst[Sqrt[rationalContent[c]]] formalRadical[Expand[c/rationalContent[c]], 2]]]];

$formal = False;  (* set by RootSumCandidates: a numeric radical root as a formal symbol, or written out *)

(* RootSum[q, body] with every expandable factor of q expanded, the rest left   *)
(* as RootSums; the RootSum itself when nothing expands; $Failed when the      *)
(* spelling v does not exist for any factor.                                   *)
ExplicitRootSum[rs_RootSum] := ExplicitRootSum[rs, 1];
ExplicitRootSum[rs : RootSum[q_, body_], v_Integer] := Module[{z = Unique["z"], p, fl, done = 0, keep = 1, rts, param, seen = False},
  p = q[z];
  If[!PolynomialQ[p, z] || Exponent[p, z] > maxDegree[], Return[If[v === 1, rs, $Failed]]];
  param = !AllTrue[CoefficientList[p, z], NumericQ];
  If[param && !AllTrue[CoefficientList[p, z], NumericQ[#] || paramCoefficientQ[#, z] &], Return[If[v === 1, rs, $Failed]]];
  If[!param && v =!= 1, Return[$Failed]];
  fl = Which[
    param, Select[FactorList[Numerator[Together[p]]], !FreeQ[#[[1]], z] &],
    FreeQ[p, Complex | Power[_, _Rational]], Select[FactorList[p], !FreeQ[#[[1]], z] &],
    True, {{p, 1}}];
  Do[rts = Block[{$inertRoots = True}, ExplicitRoots[fac[[1]], z, v]];
     (* a factor without spelling v takes its first spelling *)
     If[rts === $Failed, rts = If[v === 1, None, Block[{$inertRoots = True}, ExplicitRoots[fac[[1]], z, 1]]], If[v > 1, seen = True]];
     rts = If[ListQ[rts], fac[[2]] Total[expandInertRoots[body[#]] & /@ rts], None];
     (* every factor with explicit roots is written out, whatever the size of *)
     (* its explicit sum (no size veto: a real form beats a RootSum)          *)
     If[rts === None, keep = keep fac[[1]]^fac[[2]], done += rts],
     {fac, fl}];
  Which[
    v =!= 1 && !seen, $Failed,
    done === 0, rs,
    True, done + If[FreeQ[keep, z], 0, With[{kq = Function @@ {keep /. z -> #1}}, RootSum[kq, body]]]]];

(* ---- ranking ---------------------------------------------------------------- *)

RootSumCount[e_] := Count[e, _RootSum, {0, Infinity}];

BetterQ[new_, old_] := Module[{rn = RootSumCount[new], ro = RootSumCount[old],
                               cn = !FreeQ[new, Complex], co = !FreeQ[old, Complex]},
  Which[
    cn && !co, False,
    (* a fully real form replaces a RootSum or a complex constant whatever its *)
    (* size (the user's rule, 2026-12-11: a larger result is fine if it avoids *)
    (* a root sum and is real and continuous)                                   *)
    rn === 0 && !cn && (ro > 0 || co), True,
    rn < ro || (co && !cn), LeafCount[new] <= growth[] LeafCount[old],
    rn > ro, False,
    True, LeafCount[new] < LeafCount[old]]];

(* The transcendental summands c_i h_i[a_i] (h = Log, ArcTan, ArcTanh; c_i free *)
(* of x) whose coefficients are rational multiples of one another, written     *)
(* c (r_1 h_1[a_1] + r_2 h_2[a_2] + ...).  The same expression.               *)
CollectCoefficients[e_, x_Symbol] := Module[{ts, groups = {}, rest = 0, pos, ha, c},
  ts = Trager`Private`presentTerms[e, x];
  Do[ha = Cases[{t}, (Log | ArcTan | ArcTanh)[a_] /; !FreeQ[a, x], {2}];
     If[Length[ha] =!= 1, rest += t; Continue[]];
     c = Together[t/ha[[1]]];
     If[!FreeQ[c, x], rest += t; Continue[]];
     pos = SelectFirst[Range[Length[groups]], ratioQ[Together[c/groups[[#, 1]]]] &, 0];
     If[pos === 0, AppendTo[groups, {c, {{c, ha[[1]]}}}],
       groups[[pos, 2]] = Append[groups[[pos, 2]], {c, ha[[1]]}]],
     {t, ts}];
  (* equal functions within a family merged: their coefficients summed *)
  groups = {#[[1]], DeleteCases[{Together[Total[#[[All, 1]]]], #[[1, 2]]} & /@ GatherBy[#[[2]], Last], {0, _}]} & /@ groups;
  groups = DeleteCases[groups, {_, {}}];
  rest + Total[Function[g, If[Length[g[[2]]] === 1 || MatchQ[g[[1]], _Integer | _Rational],
      Total[#[[1]] #[[2]] & /@ g[[2]]],
      With[{k = commonFactor[g[[2, All, 1]]]}, k Total[Factor[Together[#[[1]]/k]] #[[2]] & /@ g[[2]]]]]] /@ groups]];

(* Two coefficients of one family: their ratio is rational, or a rational      *)
(* function of the parameters free of every radical and of I.                  *)
ratioQ[r_] := MatchQ[r, _Integer | _Rational] ||
  (!NumericQ[r] && FreeQ[r, Power[_, _Rational] | Complex | Root] && Trager`Private`tragerParams =!= {});

(* the factor taken out of a family's coefficients: the first, factored *)
commonFactor[cs_List] := Factor[cs[[1]]];

(* ---- the pass ---------------------------------------------------------------- *)

(* The candidates: the RootSums of F expanded (each spelling v of a parametric  *)
(* root, while one exists), the explicit sums and the summands free of RootSum  *)
(* put in real form and combined, the RootSums left as they were kept aside.    *)
RootSumCandidates[f_, F_, x_Symbol] := rootSumCandidates[f, F, x];
rootSumCandidates[f_, F_, x_Symbol] := Module[{gens, ts, rsT, plain, cands = {}, params, order},
  ts = Trager`Private`presentTerms[F, x];
  rsT = Total[Select[ts, !FreeQ[#, RootSum] &]];
  If[rsT === 0, Return[{}]];
  plain = Total[Select[ts, FreeQ[#, RootSum] &]];
  gens = Trager`Private`radicalGenerators[f, x];
  params = Trager`Private`tragerParamsOf[f, x];
  order = If[irrationalRootsQ[rsT], Reverse[modes[]], modes[]];
  (* each candidate kept in $found as soon as it is built, so that a caller's  *)
  (* budget expiring keeps what was found.  The second mode only when the      *)
  (* first gave no combined fully real form (the real form itself, kept when  *)
  (* the combination pass declines, does not count), and only when some       *)
  (* RootSum has numeric coefficients (a parametric root is formal either      *)
  (* way).  The formal radicals first for a family whose roots in #^k are     *)
  (* irrational (a trinomial: #^4 = 36 (-3 +- 2 Sqrt[3])): written out, every  *)
  (* power of the radical of an irrational number is a separate constant and  *)
  (* the real form is three times larger, too large to combine in time.  The  *)
  (* formal radicals also follow written-out ones whose real forms all jump    *)
  (* on the real line (1/((x^4 + 2)^2 (x^4 + 1)^(1/4)): 1250^(1/4) as 5 s,     *)
  (* s^4 = 2), but not the other way round.                                   *)
  Block[{$combined = False, $explicitDone = {}},
    Do[If[md =!= First[order] && (($combined && (First[order] || continuousCandidateQ[cands, f, x])) || !numericRootSumQ[rsT]), Break[]];
      Do[With[{c = Block[{$formal = md}, spellingCandidates[rsT, plain, gens, params, x, v]]},
           cands = Join[cands, c]; If[ListQ[$found], $found = Join[$found, c]]; noteCandidates[c]],
        {v, 1, spellings[]}],
      {md, order}]];
  DeleteDuplicates[DeleteCases[cands, F]]];
$found = None;
$explicitDone = {};  (* the explicit sums {v, ex} already built with no formal radical (rootSumCandidates) *)
(* some fully real candidate is continuous on the real line (or not measured) *)
continuousCandidateQ[cands_List, f_, x_Symbol] := AnyTrue[Select[cands, FreeQ[#, RootSum | Complex] &],
  With[{j = Quiet[Internal`CPUTimeConstrained[RealJumps[f, #, x], 1, $Failed]]}, !ListQ[j] || j === {}] &];
$combined = False;  (* set by spellingCandidates when the combination pass gave a real form *)
(* a RootSum over a polynomial of degree 2 in #^k, k >= 2, numeric, whose roots *)
(* in #^k are irrational *)
irrationalRootsQ[e_] := AnyTrue[Cases[e, RootSum[q_, _] :> q, {0, Infinity}],
  With[{z = Unique["iz"]}, Module[{p = #[z], cl, k},
    If[!PolynomialQ[p, z] || !AllTrue[CoefficientList[p, z], rationalQ], Return[False, Module]];
    cl = CoefficientList[p, z];
    k = GCD @@ (Flatten[Position[cl, c_ /; c =!= 0, {1}, Heads -> False]] - 1);
    (* a binomial whose roots of +-1 need half angles (#^8 + c, c > 0): written *)
    (* out, the real form had 17389 leaves and used up totalTime[] before the   *)
    (* formal radicals gave 1662 ((1 - x^4)/((x^4 + x^2 + 1) (x^5 - x^3)^(1/4))) *)
    If[k > 2 && Exponent[p, z] === k,
      Return[With[{rs = ExplicitRoots[p, z]}, ListQ[rs] && FreeQ[rs, trigRoot] &&
        Max[LeafCount /@ rs] > rootMaxLeaves[]], Module]];
    (* the quartics in #^k (k <= 2) of abelianRoots too *)
    If[k <= 2 && MemberQ[{3, 4}, Exponent[p, z]/k], Return[True, Module]];
    If[k < 2 || Exponent[p, z] =!= 2 k, Return[False, Module]];
    (* complex roots in #^k (d < 0) for k a power of two: the half angles of  *)
    (* complexKthRoots write each root with a nested radical P, which as a    *)
    (* formal symbol keeps the logands polynomial in P                        *)
    With[{d = cl[[k + 1]]^2 - 4 cl[[1]] cl[[2 k + 1]]}, (d > 0 && !rationalQ[Sqrt[d]]) || (d < 0 && IntegerQ[Log[2, k]])]]] &];
numericRootSumQ[e_] := AnyTrue[Cases[e, RootSum[q_, _] :> q, {0, Infinity}],
  With[{z = Unique["nz"]}, PolynomialQ[#[z], z] && AllTrue[CoefficientList[#[z], z], NumericQ]] &];

BoundedCandidates[f_, F_, x_Symbol, t_] := Block[{$found = {}},
  $candProgress = {f, x, {}, !FreeQ[F, Root]};
  (* bounded in memory too: an expansion can exhaust the machine within the  *)
  (* CPU budget                                                              *)
  Quiet[MemoryConstrained[Internal`CPUTimeConstrained[RootSumCandidates[f, F, x], t, DeleteDuplicates[DeleteCases[$found, F]]],
    maxMemory[], DeleteDuplicates[DeleteCases[$found, F]]]]];

(* The candidates of spelling v: {} when no RootSum has one. *)
spellingCandidates[rsT_, plain_, gens_, params_, x_Symbol, v_Integer] := Block[{$radicals = {}, $halfAngle = False},
  Module[{ex, ts, left, ps, raw, real},
    ex = Quiet[Internal`CPUTimeConstrained[
      Module[{bad = False, r},
        r = rsT /. rr_RootSum :> With[{e1 = ExplicitRootSum[rr, v]}, If[e1 === $Failed, bad = True; rr, e1]];
        If[bad, $Failed, r]], buildTime[], $Failed]];
    dbg["  [v=", v, " formal=", $formal, "] explicit ", TimeUsed[], " leaf ", LeafCount[ex], " rads ", Length[$radicals]];
    If[ex === $Failed || ex === rsT, Return[{}, Module]];
    (* a mode that wrote no formal radical repeats the other mode's work on  *)
    (* the same explicit sum: skipped (Gunther corpus id 52: 2.4 s of a 6 s  *)
    (* presentation budget spent rebuilding the one candidate already found) *)
    If[$radicals === {},
      If[MemberQ[$explicitDone, {v, ex}], Return[{}, Module]];
      AppendTo[$explicitDone, {v, ex}]];
    (* more formal radicals than maxFormal[] make the real form's Together a     *)
    (* polynomial computation in too many symbols (a degree-12 family in #^3     *)
    (* over Q(Sqrt[29]) needs eight): left to the written-out pass               *)
    If[Length[$radicals] > maxFormal[], Return[{}, Module]];
    (* the formal radicals are parameters of the pass *)
    ps = Join[params, First /@ $radicals];
    raw[e_] := If[LeafCount[e] > rawMaxLeaves[], $Failed, Quiet[Internal`CPUTimeConstrained[
      Block[{Trager`Private`tragerParams = ps},
        CollectCoefficients[reduceRadicals[Trager`Private`presentLogsRaw[e, gens, x], $radicals], x]],
      rawTime[], $Failed]]];
    real[e_] := Quiet[Internal`CPUTimeConstrained[
      Block[{Trager`Private`tragerParams = ps}, Trager`Private`realForm[e, x]], buildTime[], $Failed]];
    ex = reduceRadicals[ex, $radicals];
    ts = Trager`Private`presentTerms[ex, x];
    left = Total[Select[ts, !FreeQ[#, RootSum] &]];
    ex = real[plain + Total[Select[ts, FreeQ[#, RootSum] &]]];
    dbg["  real ", TimeUsed[], " leaf ", LeafCount[ex]];
    If[ex =!= $Failed, ex = reduceRadicals[ex, $radicals]];
    dbg["  reduce ", TimeUsed[], " leaf ", LeafCount[ex]];
    If[ex === $Failed, Return[{}, Module]];
    (* the combination pass on the real form; the real form itself when it is  *)
    (* too large for that pass or its budget expires: an antiderivative        *)
    (* either way, and fully real                                              *)
    ex = With[{c = raw[ex]}, dbg["  raw ", TimeUsed[], " ", If[c === $Failed, "FAILED", LeafCount[c]]];
      If[c === $Failed, ex, If[FreeQ[left, RootSum] && FreeQ[c, Complex], $combined = True]; c]];
    (* ArcTanh oriented again once the formal radicals are numbers: the       *)
    (* orientation is read off sample points, where a symbol has no value     *)
    (* the constants tidied with the formal radicals still symbols (a radical  *)
    (* of 2 Sqrt[3] - 3 is not merged with the numbers beside it), then each    *)
    (* written back and ArcTanh oriented again: the orientation is read off      *)
    (* sample points, where a symbol has no value                               *)
    (* the arguments collected again in the powers of the radicals (the        *)
    (* reduction of the formal radicals expanded them), their content taken    *)
    (* out, the constant content of a logarithm dropped                        *)
    ex = Quiet[Internal`CPUTimeConstrained[collectArgs[ex, gens, x], buildTime[], ex]];
    dbg["  collect ", TimeUsed[], " ", LeafCount[ex]];
    (* a candidate already (no formal radical to write back): recorded before *)
    (* its constants are tidied, for a caller whose budget expires            *)
    If[$radicals === {}, noteCandidates[{left + ex}]];
    ex = Quiet[Internal`CPUTimeConstrained[TidyConstants[left + ex], buildTime[], left + ex]];
    dbg["  tidy ", TimeUsed[], " ", LeafCount[ex], "\n", InputForm[ex], "\n", $radicals];
    (* once written back, the constants of half angles tidied again: a product *)
    (* of two radicals of one field (Sqrt[9/10 + 2/Sqrt[5]] Sqrt[-2 + Sqrt[5]]) *)
    (* was a symbol times a number before.  Only after complexKthRoots: on the *)
    (* other formal families it costs a third of the presentation time for a  *)
    (* few leaves ((a x^2 + b)/((3 x^4 - 4) (x^2 + 1)^(1/4)), fast_ideals)     *)
    Map[Function[G, If[$radicals === {}, G,
        Quiet[Internal`CPUTimeConstrained[Trager`Private`arcTanhOrient[
          If[TrueQ[$halfAngle], Quiet[Internal`CPUTimeConstrained[TidyConstants[G], buildTime[], G]], G], x], buildTime[], G]]]],
      backSubstitute[ex, $radicals]]]];

(* ---- continuity on the real line ------------------------------------------- *)

jumpGrid[] := 241;          (* sample points of the real line, x = tan(theta) *)
repairTime[] := 3;          (* CPU seconds for the continuity repair of one answer (anytime: the progress is kept) *)

(* the summands c ArcTan[a] of e (c free of x): {{c, a}, ...}.  A constant   *)
(* times a sum is distributed whatever the constant's own shape: presentTerms *)
(* distributes only over a product with one sum, so c (ArcTan[u] - ArcTan[v]) *)
(* with c = (2^(1/6) + 2^(2/3))/(2 2^(5/6) Sqrt[3]) was skipped and its jump  *)
(* never measured (GeneralisedGunther on corpus id 127, x = 3.31).            *)
summandsX[t_, x_Symbol] := If[Head[t] === Times,
  With[{dep = Select[List @@ t, !FreeQ[#, x] &]},
    If[Length[dep] === 1 && Head[dep[[1]]] === Plus,
      With[{c = Times @@ Select[List @@ t, FreeQ[#, x] &]}, (c #) & /@ Join @@ (summandsX[#, x] & /@ List @@ dep[[1]])],
      {t}]],
  If[Head[t] === Plus, Join @@ (summandsX[#, x] & /@ List @@ t), {t}]];
arcTanTerms[e_, x_Symbol] := Module[{ts = Join @@ (summandsX[#, x] & /@ Trager`Private`presentTerms[e, x])},
  Join @@ (Function[t, With[{as = Cases[{t}, ArcTan[a_] /; !FreeQ[a, x], {0, Infinity}]},
     If[Length[as] === 1 && FreeQ[Together[t/as[[1]]], x], {{Together[t/as[[1]]], as[[1, 1]]}}, {}]]] /@ ts)];

(* the summands c ArcTan[q, p] (the two-argument ArcTan, Arg[q + I p]) of e,  *)
(* c free of x: {{c, q, p}, ...} (the last resort of the repair, atan2Forms)  *)
atan2Terms[e_, x_Symbol] := Module[{ts = Join @@ (summandsX[#, x] & /@ Trager`Private`presentTerms[e, x])},
  Join @@ (Function[t, With[{as = Cases[{t}, ArcTan[q_, p_] /; !FreeQ[{q, p}, x], {0, Infinity}]},
     If[Length[as] === 1 && FreeQ[Together[t/as[[1]]], x], {{Together[t/as[[1]]], as[[1, 1]], as[[1, 2]]}}, {}]]] /@ ts)];

realNum[v_] := If[NumberQ[v] && Abs[Im[v]] <= 10^-9 (1 + Abs[v]), Re[v], None];
numAt[e_, x_Symbol, x0_] := realNum[Quiet[N[e /. x -> x0]]];

jumpPoints[] := jumpPoints[] = Table[N[Tan[Pi (i/(jumpGrid[] + 1) - 1/2)] + 1/1009], {i, jumpGrid[]}];

(* The points where an ArcTan argument a can jump, located exactly (v0.7079,  *)
(* adversarial fix B02): a fixed sample misses a pole and a zero of a that   *)
(* fall between two neighbouring sample points (ArcTan[(1 - 10^4 x^2)/(x      *)
(* Sqrt[1 + x^4])]: the pole 0 and the zeros +-1/100 between -0.012 and       *)
(* 0.001), because their sign changes cancel.  a = N/D with N, D polynomials  *)
(* in x and the radicals y^n = b of a (presentAtoms: the radicals of x and of *)
(* rational constants as symbols); the norms of N and D (resultants with      *)
(* y^n - b, one radical at a time) vanish at every zero and pole of a on any   *)
(* branch, and the radicands' numerators and denominators at its branch       *)
(* points.  Their real roots (NRoots of the squarefree part, each root       *)
(* certified to machine precision) are the critical points; each is bracketed by sample      *)
(* points a quarter of its distance to the nearest other one away, so every   *)
(* pole of a sits alone between two samples and its sign change is seen.  The *)
(* grid stays as the fallback (a norm over critTime[] CPU seconds or of       *)
(* degree over critMaxDegree[]).                                              *)
critTime[] := 1;            (* CPU seconds for the critical points of one argument *)
critMaxDegree[] := 400;     (* the largest norm whose real roots are computed *)
critMemoSize[] := 4000;     (* arguments remembered (the memo is emptied beyond) *)
(* The critical points of an argument depend on it alone, and the same        *)
(* arguments come back across the passes of one presentation (the candidates' *)
(* RealJumps, the repair, its forms and their pieces), so they are kept for   *)
(* one presentation (a computation cut off by critTime[] as the grid alone). *)
(* Not across presentations: a warm memo lets RealJumps finish inside the    *)
(* 1 s budget of the candidate ranking where a cold one does not, so the     *)
(* same integrand got a different answer depending on what ran before it   *)
(* (1/((3 x^4 - 4) (x^2 + 1)^(1/4)): 1912 leaves first, 2741 after the       *)
(* x^2 member of its family).  Every public entry of the presentation is     *)
(* critScoped: a fresh memo at the outermost one, shared below it.          *)
$critMemo = <||>;
$critScoped = False;
SetAttributes[critScoped, HoldAll];
critScoped[e_] := If[TrueQ[$critScoped], e, Block[{$critMemo = <||>, $critScoped = True}, e]];

realRootsOf[p_, x_Symbol] := Module[{sq, rs},
  (* the squarefree part when the coefficients are rational (exact); with   *)
  (* algebraic constants the polynomial itself, whose double roots come    *)
  (* back with imaginary parts ~ Sqrt[eps]: kept by the tolerance (an extra *)
  (* sample point is harmless, a missing one is not)                       *)
  sq = If[AllTrue[CoefficientList[p, x], rationalQ],
    Times @@ (First /@ Select[FactorSquareFreeList[p], !FreeQ[#[[1]], x] &]), Expand[p]];
  If[!PolynomialQ[sq, x] || Exponent[sq, x] < 1 || Exponent[sq, x] > critMaxDegree[] ||
     !AllTrue[CoefficientList[sq, x], NumericQ], Return[{}]];
  (* NRoots certifies each root to machine precision; noise components are *)
  (* chopped relative to the root scale *)
  rs = Quiet[NRoots[sq == 0, x]];
  rs = Cases[{rs}, Equal[x, v_] :> v, {0, Infinity}];
  Re /@ Select[rs, NumberQ[#] && Abs[Im[#]] <= 10^-6 (1 + Abs[#]) &]];

(* The norms are taken over the radicals of x only: a radical of a constant *)
(* (Sqrt[3]) has its one real value, so its conjugates would only add       *)
(* degree (and resultant time) for points the argument never reaches.       *)
criticalPoints[a_, x_Symbol] := Module[{gens, at, rel, back, t, ys, xrel, norms, rads, polys, pts},
  gens = Trager`Private`radicalGenerators[a, x];
  {at, rel, back} = Trager`Private`presentAtoms[a, gens, x];
  xrel = Select[rel, !FreeQ[#[[3]], x] &];
  back = Select[back, FreeQ[#[[2]], x] &];
  t = Together[at];
  ys = First /@ xrel;
  norms = Function[p, Fold[Function[{q, r},
      If[FreeQ[q, r[[1]]], q, Resultant[q, Numerator[Together[r[[1]]^r[[2]] - r[[3]]]], r[[1]]]]],
      p, Reverse[xrel]] /. back] /@ {Numerator[t], Denominator[t]};
  rads = Join @@ ({Numerator[Together[#[[3]]]], Denominator[Together[#[[3]]]]} & /@ xrel);
  polys = Select[Join[norms, rads], !FreeQ[#, x] && FreeQ[#, Alternatives @@ ys] && PolynomialQ[#, x] &];
  pts = Sort[N[Join @@ (realRootsOf[#, x] & /@ polys)]];
  (* equal up to rounding: one point *)
  Fold[If[#1 =!= {} && Abs[#2 - Last[#1]] <= 10^-12 (1 + Abs[#2]), #1, Append[#1, #2]] &, {}, pts]];

(* the sample points bracketing the critical points of a (see above) *)
criticalSample[a_, x_Symbol] := Module[{cp, n, d, key = {a, x}},
  If[KeyExistsQ[$critMemo, key], Return[$critMemo[key]]];
  If[Length[$critMemo] >= critMemoSize[], $critMemo = <||>];
  (* An argument over a Root object (Bertrand's residues in a field of degree *)
  (* 16) has norms whose exact coefficients swell past critTime[] every time *)
  (* (1 s per argument, per call): the grid alone, decided once.  So is an   *)
  (* argument whose computation ran out of time.                              *)
  If[!FreeQ[a, Root], Return[$critMemo[key] = {}]];
  cp = Quiet[Internal`CPUTimeConstrained[criticalPoints[a, x], critTime[], $Failed]];
  If[!ListQ[cp] || !VectorQ[cp, NumberQ], Return[$critMemo[key] = {}]];
  n = Length[cp];
  $critMemo[key] = Join @@ Table[
    d = Min[10^-3 (1 + Abs[cp[[i]]]),
            If[i > 1, (cp[[i]] - cp[[i - 1]])/4, Infinity], If[i < n, (cp[[i + 1]] - cp[[i]])/4, Infinity]];
    {cp[[i]] - d, cp[[i]] + d}, {i, n}]];

(* dom with the sample points bracketing the critical points of a added *)
withCritical[dom_List, a_, f_, x_Symbol] := With[{ex = criticalSample[a, x]},
  If[ex === {}, dom,
    Transpose[SortBy[Join[Transpose[dom], {#, fAt[f, x, #]} & /@ ex], First]]]];

(* f at a sample point, remembered within one RealJumps or ContinuityRepair   *)
(* call (one f; the arguments of one answer share most critical points)      *)
$fAt = None;
fAt[f_, x_Symbol, p_] := If[AssociationQ[$fAt],
  If[KeyExistsQ[$fAt, p], $fAt[p], $fAt[p] = numAt[f, x, p]], numAt[f, x, p]];

(* the value of an argument at x0: a finite (possibly complex) number, or None *)
cnumAt[e_, x_Symbol, x0_] := With[{v = Quiet[N[e /. x -> x0]]}, If[NumberQ[v], v, None]];

(* f is finite across the bracket [lo, hi] of a jump (hi - lo <= 10^-11      *)
(* (1 + |lo|), from the bisection): real there, and no larger than 100        *)
(* bracket widths away (a pole or an integrable singularity |x - x0|^-p of f  *)
(* grows by 100^p between the two distances, a smooth f does not change).  A  *)
(* fixed bound on |f| was used before, and dropped the real jump of           *)
(* ArcTan[x Sqrt[1 + x^4]/(10^6 x^2 - 1)] at x = 10^-3, where f = -2 10^6 on  *)
(* a peak of width ~10^-6.                                                    *)
smoothAtQ[f_, x_Symbol, lo_, hi_] := With[{h = 100 (hi - lo)},
  With[{fl = numAt[f, x, lo], fh = numAt[f, x, hi], gl = numAt[f, x, lo - h], gh = numAt[f, x, hi + h]},
    !MemberQ[{fl, fh, gl, gh}, None] && Max[Abs[fl], Abs[fh]] <= 1.25 Max[Abs[gl], Abs[gh]] + 1]];

(* The jumps of c ArcTan[a] on the real domain of f: {{x0, J}, ...}, J the     *)
(* jump at x0 from left to right.  Principal ArcTan is discontinuous only     *)
(* where a crosses its branch cut, the imaginary axis outside (-I, I) (a real *)
(* a crossing it through infinity), so only where Re[a] changes sign: the      *)
(* sign changes of Re[a] between neighbouring sample points where f is real    *)
(* are bisected to the crossing, and the jump measured there,                 *)
(* J = Re[c (ArcTan[a(x0+)] - ArcTan[a(x0-)])], a multiple of c Pi (0 for a   *)
(* zero of a, or a crossing inside (-I, I)).  The complex case is that of an   *)
(* answer real where f is while its ArcTan argument is not (B11: principal    *)
(* cube roots of negatives, 1/(x^(1/3) (1 + x)^(2/3)) on x < -1).  An interval *)
(* that leaves the domain or where f is singular is dropped.  A diagnostic,   *)
(* never a certificate: the answer is verified symbolically.                  *)
(* dom = {pts, fv}: the sample points and f's real values there (None off    *)
(* the domain); the critical points of a are added (criticalSample).          *)
termJumps[{c_, a_}, f_, x_Symbol, dom0_List] := Module[{cv = realNum[N[c]], dom, pts, av, an, out = {}, lo, hi, alo, ahi, am, ok, J},
  If[cv === None, Return[$Failed]];
  dom = withCritical[dom0, a, f, x];
  pts = dom[[1]];
  (* the constants as machine numbers once: the argument at ~241 points *)
  an = Quiet[N[a]];
  av = MapThread[If[#2 === None, None, cnumAt[an, x, #1]] &, dom];
  Do[If[av[[i]] =!= None && av[[i + 1]] =!= None && Re[av[[i]]] != 0 && Re[av[[i + 1]]] != 0 &&
        Sign[Re[av[[i]]]] =!= Sign[Re[av[[i + 1]]]],
       lo = pts[[i]]; hi = pts[[i + 1]]; alo = av[[i]]; ahi = av[[i + 1]]; ok = True;
       Do[Module[{m = None, v},
            (* the midpoint, or beside it when it hits the pole itself (the *)
            (* critical points are bracketed symmetrically)                 *)
            Do[If[numAt[f, x, p] =!= None && (v = cnumAt[an, x, p]) =!= None && Re[v] != 0, m = p; Break[]],
               {p, {(lo + hi)/2, lo + 0.499 (hi - lo)}}];
            If[m === None, ok = False; Break[]];
            If[Sign[Re[v]] === Sign[Re[alo]], lo = m; alo = v, hi = m; ahi = v];
            (* no jump: once the bracket is small, a zero of a (or a crossing *)
            (* inside (-I, I)) leaves c ArcTan[a] varying by almost nothing  *)
            (* across it, while a jump keeps |c| Pi (a pole is alone in its  *)
            (* bracket once the critical points are bracketed).  A jump is   *)
            (* bisected on, for smoothAtQ.                                   *)
            If[k >= 12 && Abs[Re[cv (ArcTan[ahi] - ArcTan[alo])]] < 10^-3 Abs[cv], Break[]];
            If[hi - lo < 10^-11 (1 + Abs[lo]), Break[]]], {k, 60}];
       If[ok,
         J = Re[cv (ArcTan[ahi] - ArcTan[alo])];
         If[Abs[J] > Abs[cv] N[Pi]/2,
           If[smoothAtQ[f, x, lo, hi],
             AppendTo[out, {(lo + hi)/2, Round[J/(cv N[Pi])] cv N[Pi]}]]]]],
     {i, Length[pts] - 1}];
  out];

(* the jumps of a sum: coincident jumps added, those that cancel dropped *)
sumJumps[js_List] := Module[{s = SortBy[js, First], cl = {}},
  Do[If[cl =!= {} && Abs[j[[1]] - cl[[-1, 1]]] < 10^-6 (1 + Abs[j[[1]]]),
       cl[[-1, 2]] += j[[2]], AppendTo[cl, j]], {j, s}];
  Select[cl, Abs[#[[2]]] > 10^-6 &]];

domainSample[f_, x_Symbol] := With[{pts = jumpPoints[]}, {pts, numAt[f, x, #] & /@ pts}];

RealJumps[f_, F_, x_Symbol] := Block[{$fAt = <||>}, realJumps[f, F, x]];
realJumps[f_, F_, x_Symbol] := Module[{ts = arcTanTerms[F, x], ls = logTerms[F, x], t2 = atan2Terms[F, x], js, dom},
  If[ts === {} && ls === {} && t2 === {}, Return[{}]];
  If[Trager`Private`tragerParamsOf[f, x] =!= {}, Return[$Failed]];
  dom = domainSample[f, x];
  js = Join[termJumps[#, f, x, dom] & /@ ts, logTermJumps[#, f, x, dom] & /@ ls, atan2Jumps[#, f, x, dom] & /@ t2,
            {stepJumps[F, x, First /@ domainEnds[f, x]]}];
  If[MemberQ[js, $Failed], $Failed, sumJumps[Join @@ js]]];

(* The jumps of the step terms c UnitStep[s (x - q)] (s = +-1, q exact, c free *)
(* of x) of a pinned cut (pinnedCuts): +c at q for s = 1, -c for s = -1.       *)
(* A step at an end of the real domain (endpointSteps; ends, the list of     *)
(* those points) is not a jump inside it: EndpointJumps measures it.          *)
stepJumps[e_, x_Symbol] := stepJumps[e, x, {}];
stepJumps[e_, x_Symbol, ends_List] := Join @@ (Function[t, With[{us = Cases[{t}, UnitStep[a_] /; !FreeQ[a, x], {0, Infinity}]},
     If[Length[us] === 1 && FreeQ[Together[t/us[[1]]], x] && PolynomialQ[us[[1, 1]], x] && Exponent[us[[1, 1]], x] === 1,
       With[{al = Coefficient[us[[1, 1]], x, 1], be = Coefficient[us[[1, 1]], x, 0], c = realNum[N[Together[t/us[[1]]]]]},
         If[c === None || !NumericQ[al] || !NumericQ[be] || MemberQ[ends, Together[-be/al]], {}, {{N[-be/al], Sign[N[al]] c}}]], {}]]] /@
   Join @@ (summandsX[#, x] & /@ Trager`Private`presentTerms[e, x]));

(* ---- the value at an end of the real domain (SI II ch15, E1) ------------ *)
(* A two-argument ArcTan[q, p] is Pi on its cut (q < 0, p = 0).  At a finite  *)
(* end e of the real domain of f -- a branch point, f real on one side only  *)
(* -- p can vanish with q < 0 while it tends to 0 from below inside: the       *)
(* summand tends to -c Pi there and its value is c Pi.  Nothing inside the     *)
(* domain jumps, so RealJumps never sees it, and the antiderivative is wrong   *)
(* at the end itself: E1's answer was -0.0123 at x = -1 against a one-sided    *)
(* limit of -0.1299 (2 Pi c, c = (2 Sqrt[3] - 3)^(1/4)/(18 Sqrt[6]); right at  *)
(* x = +1, approached from above).  No rotation of that summand helps: its     *)
(* argument covers every direction on the domain, the levels near +-Pi only    *)
(* in windows of width 10^-3 beside the ends.  The value at e is corrected by  *)
(* a step that is 1 at e and outside the domain, 0 inside:                    *)
(*   - J UnitStep[x - e] (domain on the left of e) or - J UnitStep[e - x]     *)
(*     (on the right), J = 2 Pi c k the value minus the limit;                *)
(*   - + J UnitStep[x - m] (or UnitStep[m - x]) at the next end m beyond the  *)
(*     gap, where the domain resumes, so the next component is unchanged.     *)
(* The steps have derivative 0 off e and m, both outside the open domain, and *)
(* StepCertificate proves each exact (the value at e minus the limit from     *)
(* inside, by the sign of the leading Puiseux coefficient of p at e).         *)
(* The ends are the rational real roots of the radicands of f (numerators    *)
(* and denominators) where f is real on exactly one side; an irrational end  *)
(* is not treated (a step point is rational).                                 *)
domainEnds[f_, x_Symbol] := Module[{gens, polys, rs},
  gens = Trager`Private`radicalGenerators[f, x];
  polys = DeleteDuplicates[Join @@ ({Numerator[Together[#[[1]]]], Denominator[Together[#[[1]]]]} & /@ gens)];
  rs = DeleteDuplicates[Join @@ (Function[p, If[!PolynomialQ[p, x] || FreeQ[p, x] || !AllTrue[CoefficientList[p, x], rationalQ], {},
      Cases[FactorList[p], {l_, _} /; PolynomialQ[l, x] && Exponent[l, x] === 1 :>
        -Coefficient[l, x, 0]/Coefficient[l, x, 1]]]] /@ polys)];
  Sort[Join @@ (Function[q, With[{h = 10^-6 (1 + Abs[q])},
      With[{lo = numAt[f, x, N[q - h]] =!= None, hi = numAt[f, x, N[q + h]] =!= None},
        If[lo =!= hi, {{q, If[lo, -1, 1]}}, {}]]]] /@ rs)]];

(* the summand c ArcTan[u, v] at the ends {q, s} (s = -1: the domain on the  *)
(* left of q): {{q, k}} where its value minus its limit from inside is        *)
(* 2 Pi c k, k a nonzero integer                                               *)
endpointTermJumps[{c_, u_, v_}, ends_List, x_Symbol] := Module[{cv = realNum[N[c]]},
  If[cv === None || cv == 0, Return[{}]];
  Join @@ (Function[e, Module[{q = e[[1]], s = e[[2]], val, lim, k},
      val = Quiet[N[ArcTan[u /. x -> q, v /. x -> q]]];
      lim = With[{xe = N[q + s 10^-12 (1 + Abs[q])]}, Quiet[N[ArcTan[u /. x -> xe, v /. x -> xe]]]];
      If[NumberQ[val] && NumberQ[lim] && Abs[Im[val]] + Abs[Im[lim]] < 10^-6 &&
         (k = Round[Re[val - lim]/(2 N[Pi])]) =!= 0 && Abs[Re[val - lim] - 2 N[Pi] k] < 0.1,
        {{q, k}}, {}]]] /@ ends)];

(* G with the steps above added (G when no summand needs one) *)
endpointSteps[f_, G_, x_Symbol] := Module[{ends, t2, js = <||>, add = 0},
  If[FreeQ[G, ArcTan[_, _]] || !FreeQ[f, Complex], Return[G]];
  ends = domainEnds[f, x];
  If[ends === {}, Return[G]];
  t2 = atan2Terms[G, x];
  Do[Do[js[j[[1]]] = Lookup[js, j[[1]], 0] + 2 Pi t[[1]] j[[2]], {j, endpointTermJumps[t, ends, x]}], {t, t2}];
  KeyValueMap[Function[{q, J}, With[{s = Last[SelectFirst[ends, #[[1]] === q &]]},
      With[{m = If[s === -1, SelectFirst[ends, #[[1]] > q &, None], SelectFirst[Reverse[ends], #[[1]] < q &, None]]},
        add = add - J If[s === -1, UnitStep[x - q], UnitStep[q - x]];
        (* the next end beyond the gap, where the domain resumes *)
        If[m =!= None && m[[2]] === -s, add = add + J If[s === -1, UnitStep[x - m[[1]]], UnitStep[m[[1]] - x]]]]]],
    Select[js, !TrueQ[PossibleZeroQ[#]] &]];
  If[add === 0, G, G + add]];

EndpointJumps[f_, F_, x_Symbol] := Module[{ends = Quiet[domainEnds[f, x]]},
  Join @@ (Function[e, With[{q = e[[1]], s = e[[2]]},
      With[{v0 = Quiet[N[F /. x -> q, 30]], v1 = Quiet[N[F /. x -> q + s 10^-40, 30]]},
        Which[
          !NumberQ[v1], {},
          !NumberQ[v0], {{N[q], Indeterminate}},
          Abs[v0 - v1] > 10^-8 (1 + Abs[v1]), {{N[q], N[v0 - v1]}},
          True, {}]]]] /@ ends)];

(* The summands c Log[a] of e whose coefficient is not real: {{c, a}, ...}.   *)
(* Re[c Log[a]] = Re[c] Log[Abs[a]] - Im[c] Arg[a] jumps by 2 Pi Im[c] where a *)
(* crosses the negative real axis, where f may well be smooth.  Bertrand's     *)
(* answer for the adversarial integrand B06 has c = I 0.0167 (a complex Root   *)
(* of degree 16 in it, so no Complex head) and a = N/conj(N) of modulus one,   *)
(* which passes through -1 near x = -0.0525: a jump of 0.10495.  With c real  *)
(* only the imaginary part jumps (Log of a negative real), which the           *)
(* principal-branch convention allows.                                         *)
logTerms[e_, x_Symbol] := Join @@ (Function[t, With[{ls = Cases[{t}, Log[a_] /; !FreeQ[a, x], {0, Infinity}]},
     If[Length[ls] === 1 && FreeQ[Together[t/ls[[1]]], x],
       With[{c = Together[t/ls[[1]]]}, With[{cv = Quiet[N[c]]},
         If[NumberQ[cv] && Abs[Im[cv]] > 10^-12 (1 + Abs[cv]), {{c, ls[[1, 1]]}}, {}]]], {}]]] /@
   Join @@ (summandsX[#, x] & /@ Trager`Private`presentTerms[e, x]));

(* The jumps of Re[c Log[a]] (c not real) on the real domain of f: where Im[a] *)
(* changes sign with Re[a] < 0 between neighbouring sample points (the         *)
(* critical points of a added), bisected and measured as                      *)
(* Re[c (Log[a(x0+)] - Log[a(x0-)])], kept when it is a jump (about           *)
(* 2 Pi |Im c|) and f is smooth there.                                         *)
logTermJumps[{c_, a_}, f_, x_Symbol, dom0_List] := logTermJumps[{c, a}, f, x, dom0, a];
logTermJumps[{c_, a_}, f_, x_Symbol, dom0_List, crit_] := Module[{cv = Quiet[N[c]], dom, pts, av, an, out = {}, lo, hi, alo, ahi, ok, J},
  If[!NumberQ[cv], Return[$Failed]];
  dom = withCritical[dom0, crit, f, x];
  pts = dom[[1]];
  an = Quiet[N[a]];
  av = MapThread[If[#2 === None, None, cnumAt[an, x, #1]] &, dom];
  Do[If[av[[i]] =!= None && av[[i + 1]] =!= None && Im[av[[i]]] != 0 && Im[av[[i + 1]]] != 0 &&
        Sign[Im[av[[i]]]] =!= Sign[Im[av[[i + 1]]]] && (Re[av[[i]]] < 0 || Re[av[[i + 1]]] < 0),
       lo = pts[[i]]; hi = pts[[i + 1]]; alo = av[[i]]; ahi = av[[i + 1]]; ok = True;
       Do[Module[{m = None, v},
            Do[If[numAt[f, x, p] =!= None && (v = cnumAt[an, x, p]) =!= None && Im[v] != 0, m = p; Break[]],
               {p, {(lo + hi)/2, lo + 0.499 (hi - lo)}}];
            If[m === None, ok = False; Break[]];
            If[Sign[Im[v]] === Sign[Im[alo]], lo = m; alo = v, hi = m; ahi = v];
            (* crossing the positive real axis: no jump *)
            If[k >= 12 && Abs[Re[cv (Log[ahi] - Log[alo])]] < 10^-3 Abs[cv], Break[]];
            If[hi - lo < 10^-11 (1 + Abs[lo]), Break[]]], {k, 60}];
       If[ok,
         J = Re[cv (Log[ahi] - Log[alo])];
         If[Abs[J] > Abs[Im[cv]] N[Pi] && smoothAtQ[f, x, lo, hi],
           AppendTo[out, {(lo + hi)/2, J}]]]],
     {i, Length[pts] - 1}];
  out];

(* The jumps of c ArcTan[q, p] = Re[-I c Log[q + I p]] (c real): 2 Pi c where  *)
(* p changes sign with q < 0 (logTermJumps), the sample refined at the        *)
(* critical points of p/q (its zeros and poles: those of q + I p are complex). *)
atan2Jumps[{c_, q_, p_}, f_, x_Symbol, dom_List] := logTermJumps[{-I c, q + I p}, f, x, dom, Together[p/q]];

(* The two-argument forms of ArcTan[a], a = P/Q: ArcTan[s (Q + k P), s (P - k Q)] *)
(* = ArcTan[P/Q] - ArcTan[k] (mod Pi), the same derivative, s = +-1, k = 0, 1, *)
(* -1 and Infinity (ArcTan[s P, -s Q]).  The last resort of the repair (fix   *)
(* C04): ArcTan[q, p] jumps only where p changes sign with q < 0, so a summand *)
(* whose closed forms all keep a jump, because Q + I P never vanishes there    *)
(* but crosses every axis (no rational parameter: (x^2 - 1)^(1/4), whose        *)
(* arguments lie in no subfield Q(x^i y^j)), still has a direction its curve   *)
(* q + I p never crosses on the real domain, unless it winds around 0.         *)
atan2Forms[a_, x_Symbol] := Module[{sym, sback, P, Q},
  {sym, sback} = atomize[a, x];
  sym = Together[sym]; P = Numerator[sym]; Q = Denominator[sym];
  Join @@ Table[With[{qk = If[k === Infinity, P, Expand[Q + k P]], pk = If[k === Infinity, -Q, Expand[P - k Q]]},
      ArcTan[s qk, s pk] /. sback], {k, {0, Infinity, 1, -1}}, {s, {1, -1}}]];

(* Rioboo: a sum of ArcTans of polynomials in g with the derivative of         *)
(* I Log[(A + I B)/(A - I B)] = -2 ArcTan[B/A]' (RiobooAtan of               *)
(* mixed/logrewrite.m, over Together instead of that package's field         *)
(* canonical form)                                                            *)
rioboo[A0_, B0_, g_, d_: 0] := Module[{A = Expand[A0], B = Expand[B0], gg, dd, cc},
  If[d > 12 || B === 0, Return[$Failed]];
  If[Expand[Together[PolynomialRemainder[A, B, g]]] === 0, Return[2 ArcTan[Together[A/B]]]];
  If[Exponent[A, g] < Exponent[B, g], Return[rioboo[-B, A, g, d + 1]]];
  {gg, {dd, cc}} = PolynomialExtendedGCD[B, -A, g];
  With[{r = rioboo[Together[dd], Together[cc], g, d + 1]}, If[r === $Failed, $Failed,
    2 ArcTan[Together[(A dd + B cc)/gg]] + r]]];

(* a square root of a + b s in Q(x)(s), s^2 = R: (alpha + beta s)^2 with      *)
(* alpha^2 = (a +- Sqrt[a^2 - b^2 R])/2, beta = b/(2 alpha); None            *)
towerSqrt[S_, s_Symbol, R_] := Module[{a = Together[Coefficient[S, s, 0]], b = Together[Coefficient[S, s, 1]], d, al},
  If[!PolynomialQ[S, s] || Exponent[S, s] > 1, Return[None]];
  If[b === 0, Return[Trager`Private`squareRootPoly[a]]];
  d = Trager`Private`squareRootPoly[Together[a^2 - b^2 R]];
  If[d === None, Return[None]];
  Do[al = Trager`Private`squareRootPoly[Together[(a + sg d)/2]];
     If[al =!= None && al =!= 0, Return[Together[al + b/(2 al) s], Module]], {sg, {1, -1}}];
  None];

rotations[] := {Infinity, 1, -1, 2, -2, 1/2, -1/2, 3, -3, 1/3, -1/3};
(* ArcTan[a] rotated: ArcTan[(P - k Q)/(Q + k P)] = ArcTan[P/Q] - ArcTan[k]    *)
(* (mod Pi), k = Infinity the reciprocal -ArcTan[Q/P]                         *)
rotate[a_, k_] := With[{t = Together[a]}, With[{P = Numerator[t], Q = Denominator[t]},
  If[k === Infinity, -ArcTan[Together[Q/P]], ArcTan[Together[(P - k Q)/(Q + k P)]]]]];

(* The forms of ArcTan[a] (the same derivative, other jumps): rotations,      *)
(* Rioboo in x (a radical-free quotient) and in each radical generator,       *)
(* half angles 2 ArcTan[P/(r + Q)], r^2 = P^2 + Q^2 in the radical tower.     *)
formTime[] := 0.5;          (* CPU seconds for building one form of an ArcTan *)
(* e with every radical of x and every maximal numeric radical replaced by a   *)
(* fresh symbol: {e', back}.  The rotations and Rioboo's steps are addition    *)
(* formulas of ArcTan, identities whatever the symbols' values, so they are    *)
(* computed over Q of the symbols and written back.                            *)
atomize[e_, x_Symbol] := Module[{cs, rx, syms, rules},
  rx = DeleteDuplicates[Cases[e, Power[b_, _Rational] /; !FreeQ[b, x], {0, Infinity}]];
  cs = DeleteDuplicates[Cases[e /. Thread[rx -> 0], c_ /; NumericQ[c] && !AtomQ[c] && !rationalQ[c] && !MatchQ[c, Complex[_, _]], {0, Infinity}]];
  (* maximal numeric subexpressions only *)
  cs = Select[cs, Function[c, !AnyTrue[cs, # =!= c && !FreeQ[#, c] &]]];
  rules = Join[rx, cs];
  syms = Table[Unique["at"], {Length[rules]}];
  {e /. Thread[rules -> syms], Thread[syms -> rules]}];

(* ---- Rioboo on a uniformising parameter (fix C04) -------------------------- *)
(* atomize makes x^(1/3) and x^(2/3) two independent symbols and keeps x      *)
(* beside them, so Rioboo "in a radical" ran over Q(x, x^(2/3))[x^(1/3)]: its  *)
(* gcd steps divided by polynomials in the other symbols, and every piece kept *)
(* a pole (ArcTan[(2 - 8 x^(1/3) + 2 x^(2/3))/(2 Sqrt[3] (x^(2/3) - 1))] for   *)
(* x^(1/3)/(1 + x), jumping at x = 1).  The half angle needed P^2 + Q^2 to be  *)
(* a square, which it is in Q[t] (4 (t^2 - t + 1)^2, t = x^(1/3)) but not after *)
(* t^3 was reduced to x.  On a curve with a rational parameter t the argument  *)
(* is a rational function of t alone, and Rioboo's algorithm for real rational *)
(* functions applies as it stands: a sum of ArcTans of polynomials in t, which *)
(* cannot jump where t is real and finite (Rioboo 1991; Bronstein, Symbolic    *)
(* Integration I, section 2.8), and the half angle 2 ArcTan[P/(Q -+ r)],       *)
(* r^2 = P^2 + Q^2 in Q[t], likewise.  The parameters found here:             *)
(*   - one radical b^(1/n) with b = alpha x + beta: t = b^(1/n),               *)
(*     x = (t^n - beta)/alpha;                                                 *)
(*   - one radical b^(1/n) with b = c x^n + d: t = x/b^(1/n) and t = b^(1/n)/x *)
(*     (x^n = d t^n/(1 - c t^n), resp. d/(t^n - c)), when the argument lies in *)
(*     their field: every power of x in numerator and denominator in one class *)
(*     mod n once b^(1/n) is written x/t (x t^-1 ...), as for (x^3 + 1)^(1/3)/x^2. *)
(* The numeric constants are independent symbols (atomize), so each step is an *)
(* identity whatever their values; the forms are verified by the caller.       *)
(* {A(t), t, back}: A a rational function of the parameter t and of constant  *)
(* symbols, back the rules writing t and the constants back.                  *)
uniformizations[a_, x_Symbol] := Module[{rx, bs, b, n, out = {}, cs, csyms, crules, e, t = Unique["ut"], sub},
  rx = DeleteDuplicates[Cases[{a}, Power[bb_, _Rational] /; !FreeQ[bb, x], {0, Infinity}]];
  bs = DeleteDuplicates[Expand[First[#]] & /@ rx];
  If[Length[bs] =!= 1 || !PolynomialQ[bs[[1]], x], Return[{}]];
  b = bs[[1]];
  If[!FreeQ[b, Power[_, _Rational]] || !AllTrue[CoefficientList[b, x], rationalQ], Return[{}]];
  n = LCM @@ (Denominator[Last[#]] & /@ rx);
  (* every power of the radical as a power of a symbol y (y^n = b) *)
  e = a /. Power[bb_, r_Rational] /; Expand[bb] === b :> sub^(r n);
  If[!FreeQ[e, Power[bb_, _Rational] /; !FreeQ[bb, x]], Return[{}]];
  (* the numeric constants as symbols *)
  cs = DeleteDuplicates[Cases[{e}, c_ /; NumericQ[c] && !AtomQ[c] && !rationalQ[c] && !MatchQ[c, Complex[_, _]], {0, Infinity}]];
  cs = Select[cs, Function[c, !AnyTrue[cs, # =!= c && !FreeQ[#, c] &]]];
  If[!FreeQ[e, Complex], Return[{}]];
  csyms = Table[Unique["uc"], {Length[cs]}];
  crules = Thread[csyms -> cs];
  e = e /. Thread[cs -> csyms];
  With[{cl = CoefficientList[b, x]},
    Which[
      Length[cl] === 2,
        (* b = alpha x + beta *)
        AppendTo[out, {Together[e /. sub -> t /. x -> (t^n - cl[[1]])/cl[[2]]], t, Join[{t -> b^(1/n)}, crules]}],
      Length[cl] === n + 1 && Count[cl, 0] === n - 1 && cl[[1]] =!= 0,
        (* b = c x^n + d, d = cl[[1]], c = cl[[n + 1]] *)
        Module[{c = cl[[n + 1]], d = cl[[1]], try, inXn},
          (* a polynomial in x whose exponents are multiples of n, as a polynomial in xn = x^n *)
          inXn[p_, xn_] := With[{cl = CoefficientList[p, x]}, Sum[cl[[k + 1]] xn^(k/n), {k, 0, Length[cl] - 1, n}]];
          try[ysub_, xn_, back_] := Module[{w = Together[e /. sub -> ysub], N0, D0, eN, eD, r},
            N0 = Expand[Numerator[w]]; D0 = Expand[Denominator[w]];
            If[!PolynomialQ[N0, x] || !PolynomialQ[D0, x], Return[Null, Module]];
            eN = Exponent[N0, x, List]; eD = Exponent[D0, x, List];
            If[Length[DeleteDuplicates[Mod[Join[eN, eD], n]]] =!= 1, Return[Null, Module]];
            r = Min[Join[eN, eD]];
            AppendTo[out, {Together[inXn[Expand[N0/x^r], xn]/inXn[Expand[D0/x^r], xn]], t, Join[{t -> back}, crules]}]];
          (* x^k with k = n j: x^n = xn, so x -> xn^(1/n) is exact on these monomials *)
          try[x/t, d t^n/(1 - c t^n), x/b^(1/n)];
          try[t x, d/(t^n - c), b^(1/n)/x]]]];
  Select[out, Function[u, FreeQ[u[[1]], x] && FreeQ[u[[1]], Power[bb_, _Rational] /; !FreeQ[bb, t]]]]];

(* Rioboo's ArcTan arguments, polynomials in t, with each coefficient written *)
(* over its constants (back without its first rule) as one fraction, radicals *)
(* atoms: ((3 - Sqrt[3])^(2/3)/(3 (3 - Sqrt[3])^(2/3) + Sqrt[3] (3 - Sqrt[3])^(2/3)) *)
(* is 1/(3 + Sqrt[3])); the sum in t is kept (the parameter written back later) *)
tidyUniform[r_, t_Symbol, back_List] := r /. ArcTan[z_] :> With[{e = Together[z]},
  If[!PolynomialQ[Numerator[e], t] || !FreeQ[Denominator[e], t], ArcTan[z],
    ArcTan[With[{cl = CoefficientList[Numerator[e], t]},
      Sum[Trager`Private`togetherAtoms[(cl[[k + 1]]/Denominator[e]) /. Rest[back]] t^k, {k, 0, Length[cl] - 1}]]]]];

(* The forms of ArcTan[A(t)] on a uniformising parameter: Rioboo's sum of     *)
(* ArcTans of polynomials in t, and the half angles 2 ArcTan[P/(Q -+ r)] with *)
(* r^2 = P^2 + Q^2 a square in Q[t] (the constants written back first: the    *)
(* square needs Sqrt[3]^2 = 3), each written back in x.                       *)
uniformForms[a_, x_Symbol] := Module[{out = {}},
  Do[Module[{A = u[[1]], t = u[[2]], back = u[[3]], P, Q, r, S, P1, Q1},
      P = Numerator[A]; Q = Denominator[A];
      If[PolynomialQ[P, t] && PolynomialQ[Q, t],
        r = rioboo[Q, P, t];
        (* Rioboo's constant ArcTans (2 ArcTan[1/c]) are constants of integration *)
        If[r =!= $Failed, AppendTo[out, With[{g = Expand[-(tidyUniform[r, t, back] /. back)/2]},
          If[Head[g] === Plus, Select[g, !FreeQ[#, x] &], g]]]]];
      (* the half angle over the constants written back *)
      {P1, Q1} = Together[{P, Q} /. Rest[back]];
      S = Expand[P1^2 + Q1^2];
      If[PolynomialQ[S, t] && AllTrue[CoefficientList[S, t], rationalQ],
        r = Trager`Private`squareRootPoly[Factor[S]];
        If[r =!= None,
          out = Join[out, {2 ArcTan[Together[P1/(Q1 - r)]], 2 ArcTan[Together[P1/(Q1 + r)]]} /. First[back]]]]],
    {u, uniformizations[a, x]}];
  out];

(* The forms of ArcTan[a] (the same derivative, other jumps): rotations,      *)
(* Rioboo in x and in each radical generator (the radicals and the numeric    *)
(* constants independent symbols), half angles 2 ArcTan[P/(r + Q)],           *)
(* r^2 = P^2 + Q^2 in the radical tower.  Each under formTime[].             *)
arcTanForms[a_, gens_List, x_Symbol] := Quiet[Module[{t = a, out = {}, at, rel, back, n0, d0, sym, sback, P, Q, add, early = False, n1 = 0},
  (* HoldAll: the form is built under formTime[] (evaluated as the argument, *)
  (* Rioboo in x over the radicals ran unbounded, 4 s of a 3 s repair, fix C04) *)
  SetAttributes[add, HoldAll];
  add[e_] := With[{v = Internal`CPUTimeConstrained[e, formTime[], $Failed]},
    If[v =!= $Failed && FreeQ[v, Complex | $Failed], AppendTo[out, v]]];
  {sym, sback} = atomize[t, x];
  sym = Together[sym]; P = Numerator[sym]; Q = Denominator[sym];
  (* the rotations: rotationForms, tried first by bestForm *)
  Do[If[!FreeQ[{P, Q}, g] && PolynomialQ[P, g] && PolynomialQ[Q, g],
       add[With[{r = rioboo[Q, P, g]}, If[r === $Failed, $Failed, Expand[-(r /. sback)/2]]]]],
     {g, Join[{x}, Select[First /@ sback, !FreeQ[# /. sback, x] &]]}];
  (* the half angle over the generator y of index n, s = y^(n/2) *)
  add[Module[{hs = {}},
    n1 = Length[Flatten[out]];
    {at, rel, back} = Trager`Private`presentAtoms[t, Select[gens, !FreeQ[t, #[[1]]] &], x];
    at = Together[at];
    n0 = Trager`Private`presentReduce[Numerator[at], rel]; d0 = Trager`Private`presentReduce[Denominator[at], rel];
    With[{S = Together[Trager`Private`presentReduce[Expand[n0^2 + d0^2], rel]]},
      Do[With[{y = rr[[1]], n = rr[[2]]},
          Module[{s = Unique["hs"], Ss, r},
            Ss = If[EvenQ[n], S /. y^k_. :> If[EvenQ[k], s^(k/2), Indeterminate], S];
            r = Which[FreeQ[S, Alternatives @@ (First /@ rel)], Trager`Private`squareRootPoly[S],
                      FreeQ[S, Alternatives @@ (First /@ Select[rel, !FreeQ[#[[3]], x] &])], constRadicalSqrt[S, rel, x],
                      EvenQ[n] && FreeQ[Ss, Indeterminate] && FreeQ[Ss, Alternatives @@ (First /@ rel)],
                        With[{z = towerSqrt[Expand[Ss], s, rr[[3]]]}, If[z === None, None, z /. s -> y^(n/2)]],
                      True, None];
            If[r =!= None, hs = Join[hs, {2 ArcTan[Together[n0/(r + d0)] /. back], 2 ArcTan[Together[n0/(d0 - r)] /. back]}];
              (* over constant radicals also those of the reciprocal,        *)
              (* ArcTan[P/Q] = +-Pi/2 - ArcTan[Q/P]: for P/Q = (D^2 - N^2)/   *)
              (* (2 N D) they are ArcTan[N/D], the first two ArcTan[(D - N)/ *)
              (* (D + N)], twice the size.  These are tried before Rioboo's   *)
              (* sums, the smallest first (the search ends at the first      *)
              (* single continuous ArcTan).  Not without constant radicals:   *)
              (* 4 x/(w (1 + x^2 + w^2)), 0 at x = 0, came out inverted       *)
              If[!FreeQ[S, Alternatives @@ (First /@ rel)] && FreeQ[S, Alternatives @@ (First /@ Select[rel, !FreeQ[#[[3]], x] &])],
                early = True;
                hs = SortBy[Join[hs, (-2 ArcTan[Together[d0/#] /. back]) & /@
                  DeleteCases[{Expand[r + n0], Expand[n0 - r]}, 0]], LeafCount]]]]],
        {rr, Select[rel, !FreeQ[#[[3]], x] &]}]];
    hs]];
  out = Flatten[out];
  If[early, out = RotateLeft[out, n1]];
  DeleteDuplicates[DeleteCases[out, ArcTan[a]]]]];

(* The square root in Q(c)[x] of the rational function S in x whose             *)
(* coefficients are polynomials in constant radicals c, c^n = b (the relations   *)
(* rel of presentAtoms): numerator and denominator apart, or None.  The leading *)
(* coefficient must be a rational square; the others follow from the top, each  *)
(* one linear in the one looked for, and the square is compared exactly.        *)
(* squareRootPoly factors over Q and sees no square in (x^6 + 6 c x^5 + ...)^2. *)
constRadicalSqrt[S_, rel_List, x_Symbol] := With[
  {n = polySqrt[Numerator[S], rel, x], d = polySqrt[Denominator[S], rel, x]},
  If[n === None || d === None, None, n/d]];
polySqrt[p0_, rel_List, x_Symbol] := Module[{red, p, cl, m, l, q, j},
  red[e_] := Expand[Trager`Private`presentReduce[Expand[e], rel]];
  p = red[p0]; cl = CoefficientList[p, x];
  If[!OddQ[Length[cl]], Return[None]];
  m = (Length[cl] - 1)/2; l = Last[cl];
  If[!rationalQ[l] || l <= 0 || !rationalQ[Sqrt[l]], Return[None]];
  l = Sqrt[l];
  q = ConstantArray[0, m + 1]; q[[m + 1]] = l;     (* q[[i + 1]]: the coefficient of x^i *)
  Do[q[[j + 1]] = red[(cl[[m + j + 1]] - Sum[q[[i + 1]] q[[m + j - i + 1]], {i, j + 1, m - 1}])/(2 l)],
    {j, m - 1, 0, -1}];
  q = q . x^Range[0, m];
  If[red[q^2 - p] === 0, q, None]];

(* the rotations ArcTan[(P - k Q)/(Q + k P)] of ArcTan[a] (rotate), cheap *)
rotationForms[a_, x_Symbol] := Module[{sym, sback},
  {sym, sback} = atomize[a, x];
  sym = Together[sym];
  DeleteDuplicates[DeleteCases[Select[(rotate[sym, #] /. sback) & /@ rotations[], FreeQ[#, Complex] &], ArcTan[a]]]];

(* The best form of one summand c ArcTan[a] given the jumps of the others     *)
(* (rest): each form, and each ArcTan of a multi-term form (Rioboo) rotated   *)
(* in turn; {form, its jumps, total} with the fewest jumps of the sum, ties    *)
(* to the smaller form.                                                       *)
maxDepth[] := 2;
bestForm[{c_, a_}, rest_List, f_, x_Symbol, dom_List, gens_List, depth_: 1] := Module[{best, cur, try, recurse = False, multi = {}, forms},
  cur = termJumps[{c, a}, f, x, dom];
  best = {ArcTan[a], cur, sumJumps[Join[rest, cur]]};
  try[form_] := Module[{pcs = arcTanTerms[c form, x], pj, g = form, p2},
    pj = termJumps[#, f, x, dom] & /@ pcs;
    (* a two-argument form (atan2Forms) measured as a whole *)
    p2 = atan2Jumps[#, f, x, dom] & /@ atan2Terms[c form, x];
    If[MemberQ[pj, $Failed] || MemberQ[p2, $Failed] || !FreeQ[form, Complex], Return[Null, Module]];
    If[p2 =!= {}, pj = Join[pj, p2]; pcs = {}];
    (* the pieces of a sum (Rioboo) that still jump given their best forms in   *)
    (* turn, one level down                                                    *)
    If[Length[pcs] > 1 && depth < maxDepth[] && !recurse, AppendTo[multi, form]];
    If[Length[pcs] > 1 && depth < maxDepth[] && recurse,
      Do[If[pj[[i]] =!= {},
           With[{sb = bestForm[pcs[[i]], Join[rest, Join @@ Drop[pj, {i}]], f, x, dom, gens, depth + 1]},
             If[sb[[1]] =!= ArcTan[pcs[[i, 2]]] && scoreLess[sb[[3]], sumJumps[Join[rest, Join @@ pj]]],
               g = g /. ArcTan[pcs[[i, 2]]] -> sb[[1]]; pj[[i]] = sb[[2]]]]],
         {i, Length[pcs]}]];
    With[{tj = sumJumps[Join[rest, Join @@ pj]]},
      If[scoreLess[tj, best[[3]]] || (!scoreLess[best[[3]], tj] && best[[1]] =!= ArcTan[a] && LeafCount[g] < LeafCount[best[[1]]]),
        best = {g, Join @@ pj, tj}]]];
  (* first Rioboo and the half angle on a uniformising parameter (fix C04):   *)
  (* cheap, and continuous wherever the parameter is real; the other forms    *)
  (* can spend all of 8 formTime[] on heavy constants ((1 - 3 x)^(1/3)/        *)
  (* (-3 + 2 x + 3 x^2) at x = 0.2849), so they wait for the second pass      *)
  Do[With[{t0 = TimeUsed[]}, Quiet[Internal`CPUTimeConstrained[try[form], 4 formTime[], Null]];
       dbg[StringRepeat["  ", depth], "uniform form ", LeafCount[form], " ", TimeUsed[] - t0, " -> ", Length[best[[3]]]]],
     {form, dbgTime["uniform forms", Quiet[Internal`CPUTimeConstrained[
        Select[uniformForms[a, x], FreeQ[#, Complex] &], 2 formTime[], {}]]]}];
  (* then the rotations, cheap too: the smaller one when both are continuous *)
  Do[If[best[[3]] === {} && best[[1]] =!= ArcTan[a] && Length[arcTanTerms[best[[1]], x]] === 1, Break[]];
     With[{t0 = TimeUsed[]}, Quiet[Internal`CPUTimeConstrained[try[form], 4 formTime[], Null]];
       dbg[StringRepeat["  ", depth], "rotation ", LeafCount[form], " ", TimeUsed[] - t0, " -> ", Length[best[[3]]]]],
     {form, Quiet[Internal`CPUTimeConstrained[rotationForms[a, x], 2 formTime[], {}]]}];
  (* the quick pass of the repair stops here (continuityRepair, pass 1) *)
  If[TrueQ[$quickForms], Return[best, Module]];
  (* the other forms, each measured as it stands (the pieces of a sum are    *)
  (* repaired one level down only in the last pass: 2 s each on a curve with *)
  (* heavy constants, where the whole repair has repairTime[] = 3 s)         *)
  forms = dbgTime["forms", Quiet[Internal`CPUTimeConstrained[arcTanForms[a, gens, x], 8 formTime[], {}]]];
  Do[If[best[[3]] === {} && best[[1]] =!= ArcTan[a] && Length[arcTanTerms[best[[1]], x]] === 1, Break[]];
     With[{t0 = TimeUsed[]}, Quiet[Internal`CPUTimeConstrained[try[form], 4 formTime[], Null]];
       dbg[StringRepeat["  ", depth], "form ", LeafCount[form], " ", TimeUsed[] - t0, " -> ", Length[best[[3]]]]],
     {form, forms}];
  (* while this summand still jumps: the two-argument ArcTan, closed and     *)
  (* continuous wherever its curve q + I p avoids the cut (atan2Forms)       *)
  If[best[[2]] =!= {} && depth === 1,
    Do[If[best[[2]] === {}, Break[]];
       With[{t0 = TimeUsed[]}, Quiet[Internal`CPUTimeConstrained[try[form], 4 formTime[], Null]];
         dbg[StringRepeat["  ", depth], "atan2 form ", LeafCount[form], " ", TimeUsed[] - t0, " -> ", Length[best[[3]]]]],
       {form, Quiet[Internal`CPUTimeConstrained[atan2Forms[a, x], 2 formTime[], {}]]}]];
  (* last, the sums (Rioboo) with their pieces repaired one level down *)
  If[best[[2]] =!= {} && multi =!= {},
    recurse = True;
    Do[If[best[[2]] === {}, Break[]];
       With[{t0 = TimeUsed[]}, Quiet[Internal`CPUTimeConstrained[try[form], 4 formTime[], Null]];
         dbg[StringRepeat["  ", depth], "sum form ", LeafCount[form], " ", TimeUsed[] - t0, " -> ", Length[best[[3]]]]],
       {form, multi}]];
  best];

(* ContinuityRepair[f, F, x]: {G, jumps}, G the antiderivative F with each of  *)
(* its ArcTan summands that jumps on the real domain of f replaced, one at a   *)
(* time, by the form with the fewest jumps of the sum; jumps those of G       *)
(* ($Failed when they cannot be measured: symbolic parameters).  Unverified.   *)
ContinuityRepair[f_, F_, x_Symbol] := Block[{$fAt = <||>}, continuityRepair[f, F, x]];
continuityRepair[f_, F_, x_Symbol] := Module[{ts, gens, js, cur, dom, G = F, b, j2},
  ts = arcTanTerms[F, x];
  If[ts === {}, Return[{F, wholeJumps[f, F, x, domainSample[f, x]]}]];
  If[Trager`Private`tragerParamsOf[f, x] =!= {}, Return[{F, $Failed}]];
  gens = Trager`Private`radicalGenerators[f, x];
  dom = domainSample[f, x];
  js = termJumps[#, f, x, dom] & /@ ts;
  (* the two-argument ArcTans of an earlier repair, left as they are *)
  j2 = atan2Jumps[#, f, x, dom] & /@ atan2Terms[F, x];
  If[MemberQ[js, $Failed] || MemberQ[j2, $Failed], Return[{F, $Failed}]];
  If[j2 =!= {}, js = Join[js, j2]; ts = Join[ts, Table[{0, Null}, {Length[j2]}]]];
  cur = sumJumps[Join @@ js];
  $repairState = {F, cur, Length[cur]};
  (* Two passes over the summands that jump.  The first tries only the cheap  *)
  (* forms (a uniformising parameter, the rotations: bestForm under           *)
  (* $quickForms), so a summand whose repair is kept before the budget can   *)
  (* run out in the others' expensive forms; the second tries every form of  *)
  (* each summand that jumped, and takes it when it has fewer jumps, or as    *)
  (* many and fewer leaves than the first pass's (the half angle, 60 leaves,  *)
  (* where the parameter's Rioboo sum had 201: (-2 x)^(1/3)/(1 + x - x^2 - x^3)). *)
  Module[{jumped = Map[# =!= {} &, js], rep = Table[None, {Length[ts]}], cand, apply},
    apply[i_, b_] := (rep[[i]] = b[[1]];
      G = F /. Dispatch[Join @@ Table[If[rep[[k]] === None, {}, {ArcTan[ts[[k, 2]]] -> rep[[k]]}], {k, Length[ts]}]];
      js[[i]] = b[[2]]; cur = b[[3]];
      (* the progress kept for a caller whose budget expires *)
      If[Length[cur] < $repairState[[3]], $repairState = {G, cur, Length[cur]}; noteRepair[f, G, cur]]);
    Do[If[cur === {}, Break[]];
       If[js[[i]] === {} || ts[[i, 2]] === Null, Continue[]];
       b = Block[{$quickForms = True}, bestForm[ts[[i]], Join @@ Drop[js, {i}], f, x, dom, gens]];
       If[scoreLess[b[[3]], cur], apply[i, b]],
       {i, Length[ts]}];
    Do[If[!jumped[[i]] || ts[[i, 2]] === Null, Continue[]];
       b = bestForm[ts[[i]], Join @@ Drop[js, {i}], f, x, dom, gens];
       cand = If[rep[[i]] === None, ArcTan[ts[[i, 2]]], rep[[i]]];
       If[b[[1]] =!= cand && (scoreLess[b[[3]], cur] || (!scoreLess[cur, b[[3]]] && LeafCount[b[[1]]] < LeafCount[cand])),
         apply[i, b]],
       {i, Length[ts]}]];
  (* two summands c ArcTan[u] +- c ArcTan[v] that still jump, as one,         *)
  (* c ArcTan[(u +- v)/(1 -+ u v)] (the addition formula), in its best form   *)
  (* A two-argument ArcTan[q, p] of the repair (atan2Forms) takes part as the *)
  (* ArcTan[p/q] it differs from by a constant: c ArcTan[u] - c ArcTan[v],     *)
  (* each jumping by c Pi at the same point once repaired alone, merges into  *)
  (* one continuous term ((x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4) at x = +-3.36).   *)
  If[cur =!= {}, Module[{ts2, js2, done = False},
    ts2 = Join[Append[#, ArcTan[#[[2]]]] & /@ arcTanTerms[G, x],
               {#[[1]], Together[#[[3]]/#[[2]]], ArcTan[#[[2]], #[[3]]]} & /@ atan2Terms[G, x]];
    js2 = If[Length[#] === 3 && MatchQ[#[[3]], ArcTan[_, _]], atan2Jumps[{#[[1]], #[[3, 1]], #[[3, 2]]}, f, x, dom],
             termJumps[Most[#], f, x, dom]] & /@ ts2;
    Do[If[done || cur === {}, Break[]];
       If[i < j && ListQ[js2[[i]]] && ListQ[js2[[j]]] && js2[[i]] =!= {} && js2[[j]] =!= {} &&
          MemberQ[{1, -1}, Together[ts2[[j, 1]]/ts2[[i, 1]]]],
         Module[{sg = Together[ts2[[j, 1]]/ts2[[i, 1]]], u = ts2[[i, 2]], v = ts2[[j, 2]], w, sb},
           w = With[{av = atomize[{u, v}, x]}, Together[(av[[1, 1]] + sg av[[1, 2]])/(1 - sg av[[1, 1]] av[[1, 2]])] /. av[[2]]];
           sb = bestForm[{ts2[[i, 1]], w}, Join @@ Delete[js2, {{i}, {j}}], f, x, dom, gens];
           If[scoreLess[sb[[3]], cur],
             G = G /. {ts2[[i, 3]] -> sb[[1]], ts2[[j, 3]] -> 0}; cur = sb[[3]]; done = True;
             If[Length[cur] < $repairState[[3]], $repairState = {G, cur, Length[cur]}; noteRepair[f, G, cur]]]]],
       {i, Length[ts2]}, {j, Length[ts2]}]]];
  (* the new arguments collected in the powers of the radicals, as the       *)
  (* presentation pass writes them (an identity in each argument)            *)
  (* the result measured again as a whole, collected and not (the jumps of  *)
  (* its pieces were added up term by term; a collected argument is the same *)
  (* function, but the sample sees it afresh): the repair is kept only when  *)
  (* the whole has fewer jumps than F                                        *)
  Module[{j0 = wholeJumps[f, F, x, dom], gc, jg, jc},
    If[G === F, Return[{F, j0}, Module]];
    gc = With[{old = Cases[F, ArcTan[a_] :> a, {0, Infinity}]},
      G /. ArcTan[a_] /; !FreeQ[a, x] && !MemberQ[old, a] :> ArcTan[collectArg1[a, gens, x, 5/4]]];
    jc = wholeJumps[f, gc, x, dom];
    jg = wholeJumps[f, G, x, dom];
    (* the one with fewer jumps (then the smaller), whatever its size: a      *)
    (* verified continuous form beats a discontinuous one (the user, 2026-12-11) *)
    (* (a repair that lost the function of x -- a merge gone wrong -- is no repair) *)
    With[{ok = Select[{{gc, jc}, {G, jg}}, ListQ[#[[2]]] && Length[#[[2]]] < Length[j0] && !FreeQ[#[[1]], x] &&
                 Count[#[[1]], ArcTan | ArcTanh | Log, {0, Infinity}, Heads -> True] > 0 &]},
      If[ok === {}, {F, j0}, First[SortBy[ok, {Length[#[[2]]], LeafCount[#[[1]]]} &]]]]]];
wholeJumps[f_, G_, x_Symbol, dom_List] := With[{js = Join[termJumps[#, f, x, dom] & /@ arcTanTerms[G, x],
                                                            atan2Jumps[#, f, x, dom] & /@ atan2Terms[G, x], {stepJumps[G, x]}]},
  If[MemberQ[js, $Failed], $Failed, sumJumps[Join @@ js]]];

(* ---- pinned cuts: the last resort for an ArcTan that winds (E1) ----------- *)
(* An ArcTan summand c ArcTan[P/Q] is c times a branch of theta = Arg[h],      *)
(* h = Q + I P.  The forms above (rotations, Rioboo, half angles, atan2) move  *)
(* or split the cut of theta; none can help when the continuous theta of the   *)
(* antiderivative itself covers more than a full turn on the real domain:     *)
(* every direction is then crossed, whatever the rotation.  That is intrinsic *)
(* to the logand h, not to its spelling: h is fixed up to a constant factor,   *)
(* and (Integrate[(x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4), x], SI2_EXAMPLES E1) its  *)
(* norms to the genus-0 subfields Q(x, (x^2 - 1)^(1/2)) and Q(y) are invariant *)
(* where h is anti-invariant (h(x, -y) = 1/h up to a constant), so no         *)
(* parameter-Rioboo can reach it.  A closed form continuous on the real line  *)
(* then needs a piecewise-constant correction (Jeffrey and Rich, "The         *)
(* evaluation of trigonometric integrals avoiding spurious discontinuities",  *)
(* 1994).  Its usual form puts UnitStep terms at the algebraic crossing points *)
(* (Root objects of the norms, degree ~100 over Q here).  Instead the cut is   *)
(* placed where we choose:                                                    *)
(*   - theta is unwrapped on the sample of the real domain (domainSample plus *)
(*     the critical points of P/Q: between two neighbouring points neither P  *)
(*     nor Q changes sign, so h stays in one open quadrant and the unwrapping  *)
(*     is determined), in pieces broken where f is not real or h passes        *)
(*     through 0 (a logarithmic singularity of f, where a jump is allowed);   *)
(*   - a direction theta never takes (mod 2 Pi): the rotation rho = A + I B,   *)
(*     A, B rational, with Arg[rho] = Pi - that direction, and the summand    *)
(*     becomes c ArcTan[Re[rho h], Im[rho h]] (two-argument), continuous;     *)
(*   - else a rational point q whose level theta(q) is taken exactly once on   *)
(*     the domain (mod 2 Pi): rho = -Conjugate[h(q)] (exact), so rho h is     *)
(*     negative real at x = q alone, the cut is crossed there once, and the    *)
(*     summand becomes c ArcTan[Re[rho h], Im[rho h]] - 2 Pi c UnitStep[q - x] *)
(*     (theta increasing at q) or - 2 Pi c UnitStep[x - q] (decreasing).  The  *)
(*     value at q itself is that of the side the two-argument ArcTan takes    *)
(*     there (ArcTan[-1, 0] = Pi), so the sum is continuous at q too.         *)
(* Each rewrite has the same derivative as the summand wherever both are      *)
(* smooth (Arg[rho h] - Arg[h] is constant on each piece; D[UnitStep] is 0     *)
(* off q), the whole is verified again (the caller's verifier, PossibleZeroQ), *)
(* and kept only when RealJumps finds no jump left.  A summand whose theta    *)
(* takes every level at least twice is left as it is.                        *)
pinTime[] := 8;             (* CPU seconds for the pinned cuts of one answer *)
pinMaxRotation[] := 10^4;   (* the largest numerator and denominator of the rational rotation *)
(* theta = Arg[Q + I P] unwrapped on the real domain: a list of pieces, each  *)
(* {{x1, th1}, {x2, th2}, ...}; $Failed when it cannot be measured.           *)
unwrapArg[Q_, P_, f_, x_Symbol, dom0_List, crit_] := Module[{dom, nq = Quiet[N[Q]], np = Quiet[N[P]], vals, pieces = {}, cur = {}, prev = None},
  dom = withCritical[dom0, crit, f, x];
  vals = MapThread[If[#2 === None, None,
      With[{q = realNum[cnumAt[nq, x, #1]], p = realNum[cnumAt[np, x, #1]]},
        If[q === None || p === None || (q == 0 && p == 0), None, {#1, Arg[q + I p]}]]] &, dom];
  Do[If[v === None,
       If[cur =!= {}, AppendTo[pieces, cur]]; cur = {}; prev = None,
       If[prev === None, cur = {v}; prev = v[[2]],
         With[{d = Mod[v[[2]] - Mod[prev, 2 N[Pi], -N[Pi]] + N[Pi], 2 N[Pi]] - N[Pi]},
           (* h through 0 between the two points: a new piece *)
           If[Abs[d] > 0.97 N[Pi],
             AppendTo[pieces, cur]; cur = {v}; prev = v[[2]],
             prev = prev + d; AppendTo[cur, {v[[1]], prev}]]]]],
     {v, vals}];
  If[cur =!= {}, AppendTo[pieces, cur]];
  Select[pieces, Length[#] >= 2 &]];
(* how often theta takes the level lev (mod 2 Pi) on the pieces *)
levelCount[pieces_List, lev_] := Total[Function[pc,
    Total[Function[pr, With[{a = Min[pr[[1, 2]], pr[[2, 2]]], b = Max[pr[[1, 2]], pr[[2, 2]]]},
        (* the k with a <= lev + 2 Pi k < b *)
        Max[0, Ceiling[(b - lev)/(2 N[Pi])] - Ceiling[(a - lev)/(2 N[Pi])]]]] /@ Partition[pc, 2, 1]]] /@ pieces];
(* levelCount for many levels: the coverage of the circle as a sorted table  *)
(* {{v1, n1}, {v2, n2}, ...}, theta taking each level in [v_i, v_(i+1)) n_i  *)
(* times (full turns of a step counted on every level, the rest of the step  *)
(* an arc), read by coverageAt                                              *)
coverageTable[pieces_List] := Module[{tp = 2 N[Pi], base = 0, ev = {}, cur, out = {}},
  Do[With[{a = Min[pr[[1, 2]], pr[[2, 2]]], b = Max[pr[[1, 2]], pr[[2, 2]]]},
      With[{m = Floor[(b - a)/tp]}, base += m;
        With[{a0 = Mod[a, tp, -N[Pi]], r = (b - a) - m tp},
          If[r > 0, If[a0 + r <= N[Pi], ev = Join[ev, {{a0, 1}, {a0 + r, -1}}],
            base += 1; ev = Join[ev, {{a0 + r - tp, -1}, {a0, 1}}]]]]]],
    {pr, Join @@ (Partition[#, 2, 1] & /@ pieces)}];
  (* a step [a0, a0 + r) crossing Pi counts on [-Pi, a0 + r - 2 Pi) and [a0, Pi) *)
  cur = base;
  out = {{-N[Pi], base}};
  Do[cur += e[[2]]; AppendTo[out, {e[[1]], cur}], {e, SortBy[ev, {First, Last}]}];
  out];
coverageAt[tab_List, lev_] := With[{v = Mod[lev, 2 N[Pi], -N[Pi]]},
  Last[Last[Select[tab, #[[1]] <= v &]]]];
(* a direction (in (-Pi, Pi]) theta never takes, with the width of its gap, or None *)
argGap[pieces_List] := Module[{arcs, cov, gaps},
  arcs = Join @@ (Function[pr, With[{a = Min[pr[[1, 2]], pr[[2, 2]]], b = Max[pr[[1, 2]], pr[[2, 2]]]},
      If[b - a >= 2 N[Pi], {{-N[Pi], N[Pi]}},
        With[{a0 = Mod[a, 2 N[Pi], -N[Pi]]}, With[{b0 = a0 + (b - a)},
          If[b0 <= N[Pi], {{a0, b0}}, {{a0, N[Pi]}, {-N[Pi], b0 - 2 N[Pi]}}]]]]]] /@ Join @@ (Partition[#, 2, 1] & /@ pieces));
  cov = Fold[If[#1 =!= {} && #2[[1]] <= #1[[-1, 2]], ReplacePart[#1, -1 -> {#1[[-1, 1]], Max[#1[[-1, 2]], #2[[2]]]}], Append[#1, #2]] &,
    {}, SortBy[arcs, First]];
  If[cov === {}, Return[None]];
  gaps = Join[Table[{cov[[i, 2]], cov[[i + 1, 1]]}, {i, Length[cov] - 1}], {{cov[[-1, 2]], cov[[1, 1]] + 2 N[Pi]}}];
  gaps = Select[gaps, #[[2]] - #[[1]] > 10^-3 &];
  If[gaps === {}, None, With[{g = First[SortBy[gaps, -(#[[2]] - #[[1]]) &]]}, {(g[[1]] + g[[2]])/2, g[[2]] - g[[1]]}]]];
(* a rational point near x0 between lo and hi *)
nearRational[x0_, lo_, hi_] := Module[{r = None},
  Do[With[{c = Rationalize[x0, tol (1 + Abs[x0])]}, If[lo < c < hi, r = c; Break[]]], {tol, {0.1, 0.03, 0.01, 0.001, 10^-4}}];
  If[r === None, Rationalize[x0, 0], r]];
(* the summand c Arg[Q + I P] with a continuous cut (and its step), or None *)
pinnedTerm[c_, Q_, P_, f_, x_Symbol, dom_List, crit_] := Module[{pieces, gap, cv = realNum[N[c]]},
  If[cv === None, Return[None]];
  pieces = unwrapArg[Q, P, f, x, dom, crit];
  If[pieces === {}, Return[None]];
  gap = argGap[pieces];
  If[gap =!= None,
    (* rotate the cut into the gap: Arg[rho] = Pi - direction *)
    Return[Module[{phi = N[Pi] - gap[[1]], k = 10, A, B},
      While[k <= pinMaxRotation[],
        A = Round[k Cos[phi]]; B = Round[k Sin[phi]];
        If[{A, B} =!= {0, 0} && Abs[Mod[Arg[A + I B] - phi, 2 N[Pi], -N[Pi]]] < gap[[2]]/4, Break[]];
        k = 10 k];
      If[k > pinMaxRotation[], None, c ArcTan[A Q - B P, B Q + A P]]], Module]];
  (* the rational points whose level is taken once; the simplest one *)
  Module[{cands = {}, best, nh = Quiet[N[Q + I P]], tab = coverageTable[pieces], qs = {}},
    (* the sample points whose level is taken once, as nearby rationals *)
    Do[Do[If[coverageAt[tab, pc[[i, 2]]] === 1,
        AppendTo[qs, {nearRational[pc[[i, 1]], pc[[i - 1, 1]], pc[[i + 1, 1]]], pc, i}]],
        {i, 2, Length[pc] - 1}], {pc, pieces}];
    (* the simplest first, each checked at its own level *)
    Do[If[Length[cands] >= pinMaxPoints[], Break[]];
       With[{q = cq[[1]], pc = cq[[2]], i = cq[[3]]}, Module[{th},
         th = With[{v = cnumAt[nh, x, N[q]]}, If[NumberQ[v] && v != 0, Arg[v], None]];
         If[th =!= None,
           (* unwrapped beside its neighbours *)
           th = th + 2 N[Pi] Round[(pc[[i, 2]] - th)/(2 N[Pi])];
           If[levelCount[pieces, th] === 1 && !MemberQ[First /@ cands, q],
             AppendTo[cands, {q, pc[[i + 1, 2]] > pc[[i - 1, 2]]}]]]]],
       {cq, SortBy[DeleteDuplicatesBy[qs, First], {Denominator[#[[1]]], Abs[Numerator[#[[1]]]]} &]}];
    If[cands === {}, Return[None, Module]];
    (* rho = -Conjugate[h(q)] divided by |Q(q)| (a positive factor, which    *)
    (* Arg ignores): -s + I tau, s = Sign[Q(q)], tau = s P(q)/Q(q) one        *)
    (* constant; I Sign[P(q)] when Q(q) = 0.  The rotation of the simplest    *)
    (* constant among the pinMaxPoints[] simplest points (q = 0 on            *)
    (* (x^2 + 1)^(1/4), where the radical is 1)                              *)
    best = First[SortBy[Function[cq, With[{q = cq[[1]]}, Module[{Qq = Q /. x -> q, Pq = P /. x -> q, s},
        {cq, If[Abs[N[Qq, 30]] < 10^-20 && TrueQ[PossibleZeroQ[Qq]], {0, Sign[N[Pq]]}, s = Sign[N[Qq]]; {-s, Together[s Pq/Qq]}]}]]] /@
      Take[SortBy[DeleteDuplicates[cands], {Denominator[#[[1]]], Abs[Numerator[#[[1]]]]} &], UpTo[pinMaxPoints[]]],
      {LeafCount[#[[2]]], Denominator[#[[1, 1]]]} &]];
    With[{q = best[[1, 1]], inc = best[[1, 2]], A = best[[2, 1]], B = best[[2, 2]]},
      (* rho h = (A + I B)(Q + I P) *)
      c ArcTan[A Q - B P, B Q + A P] - 2 Pi c If[inc, UnitStep[q - x], UnitStep[x - q]]]]];
pinMaxPoints[] := 6;        (* candidate points whose rotation constants are compared *)
(* pinnedCuts[f, G, x]: G with each summand that jumps rewritten by pinnedTerm *)
pinnedCuts[f_, G_, x_Symbol] := Module[{dom = domainSample[f, x], H = G, t1, t2},
  t1 = arcTanTerms[G, x]; t2 = atan2Terms[G, x];
  Do[If[termJumps[t, f, x, dom] =!= {},
       With[{a = t[[2]]}, With[{nt = pinnedTerm[t[[1]], Denominator[a], Numerator[a], f, x, dom, t[[2]]]},
         If[nt =!= None, H = H /. ArcTan[t[[2]]] -> nt/t[[1]]]]]],
     {t, t1}];
  Do[If[atan2Jumps[t, f, x, dom] =!= {},
       With[{nt = pinnedTerm[t[[1]], t[[2]], t[[3]], f, x, dom, Together[t[[3]]/t[[2]]]]},
         If[nt =!= None, H = H /. ArcTan[t[[2]], t[[3]]] -> nt/t[[1]]]]],
     {t, t2}];
  H];

(* ---- the step certificate (TRAGER_ADVERSARIAL_R3 D03) ---------------------- *)
(* PossibleZeroQ[D[F, x] - f] cannot see a step: D[UnitStep[x - q]] is 0 off  *)
(* q, so every coefficient and either side of every step passes it.  A step  *)
(* is therefore proved on its own.  F is affine in its transcendental atoms   *)
(* (ArcTan, ArcTanh, Log, UnitStep) with x-free coefficients; at each step    *)
(* point q (rational) the jump, right limit minus left limit, of every atom   *)
(* is computed exactly:                                                       *)
(*   UnitStep[a x + b]   Sign[a] at its own point, else 0;                    *)
(*   ArcTan[u, v]        0 off its cut; on it (u(q) < 0, v(q) = 0, both       *)
(*                       proved), 2 Pi s, s the sign of the first nonzero     *)
(*                       derivative of v at q, of odd order (v crosses 0;    *)
(*                       an even order is a point discontinuity: refused);    *)
(*   ArcTan[g], ArcTanh[g], Log[g]   0, g finite and real near q (ArcTanh:   *)
(*                       |g(q)| != 1; Log: g(q) != 0), proved;                *)
(* and the sum of the jumps times their coefficients must be exactly 0       *)
(* (Internal`CertifiedSign: ball arithmetic, an algebraic zero by its minimal *)
(* polynomial).  Anything that cannot be proved (an atom of another kind, an *)
(* irrational step point, a coefficient depending on x, a radicand not       *)
(* positive at q) refuses the certificate.  It is local: that the cut is     *)
(* crossed nowhere else on the real domain stays the numeric RealJumps.      *)
StepCertificate[F_, x_Symbol] := stepCertificate[F, x];
stepCertificate[F_, x_Symbol] := Module[{qs},
  If[FreeQ[F, UnitStep], Return[True]];
  If[!FreeQ[F, RootSum], Return[False]];
  qs = Cases[F, UnitStep[a_] /; !FreeQ[a, x] :> stepPointOf[a, x], {0, Infinity}];
  If[qs === {} || MemberQ[qs, $Failed], Return[False]];
  TrueQ[Quiet[AllTrue[DeleteDuplicates[qs], stepCertifiedAt[F, x, #] &]]]];
stepPointOf[a_, x_Symbol] := If[PolynomialQ[a, x] && Exponent[a, x] === 1,
  With[{q = Together[-Coefficient[a, x, 0]/Coefficient[a, x, 1]]}, If[MatchQ[q, _Integer | _Rational], q, $Failed]], $Failed];
certSign[e_] := Internal`CertifiedSign[e];
(* g real for real x near q: no I, every radicand of a fractional power positive at q *)
realNearQ[g_, x_Symbol, q_] := FreeQ[g, Complex] &&
  AllTrue[Cases[g, Power[b_, r_] /; !FreeQ[b, x] && !IntegerQ[r] :> b, {0, Infinity}], certSign[b0At[#, x, q]] === 1 &];
b0At[b_, x_Symbol, q_] := Quiet[b /. x -> q];
(* g finite and real near q, its value's sign proved *)
finiteRealAt[g_, x_Symbol, q_] := realNearQ[g, x, q] && MemberQ[{-1, 0, 1}, certSign[b0At[g, x, q]]];
atomJump[UnitStep[a_], x_Symbol, q_] := With[{a0 = Together[b0At[a, x, q]]},
  Which[a0 === 0, Sign[Coefficient[a, x, 1]], MemberQ[{-1, 1}, certSign[a0]], 0, True, $Failed]];
atomJump[ArcTan[u_, v_], x_Symbol, q_] := Module[{su, sv},
  If[!finiteRealAt[u, x, q] || !finiteRealAt[v, x, q], Return[$Failed, Module]];
  su = certSign[b0At[u, x, q]]; sv = certSign[b0At[v, x, q]];
  Which[
    sv =!= 0 || su === 1, 0,
    su === 0, $Failed,
    True, Module[{d = v, k = 0, s = 0},
      While[s === 0 && k < 6, d = D[d, x]; k++; s = certSign[b0At[d, x, q]]];
      If[MemberQ[{-1, 1}, s] && OddQ[k], 2 Pi s, $Failed]]]];
atomJump[ArcTan[g_], x_Symbol, q_] := If[finiteRealAt[g, x, q], 0, $Failed];
atomJump[(ArcTanh | ArcCoth)[g_], x_Symbol, q_] := If[finiteRealAt[g, x, q] && MemberQ[{-1, 1}, certSign[1 - b0At[g, x, q]^2]], 0, $Failed];
atomJump[Log[g_], x_Symbol, q_] := If[finiteRealAt[g, x, q] && MemberQ[{-1, 1}, certSign[b0At[g, x, q]]], 0, $Failed];
atomJump[_, _, _] := $Failed;
stepCertifiedAt[F_, x_Symbol, q_] := Module[{atoms, syms, Fs, coefs, js, alg, end},
  atoms = DeleteDuplicates[Cases[F, (ArcTan | ArcTanh | ArcCoth | Log | UnitStep)[__] ? (!FreeQ[#, x] &), {0, Infinity}]];
  end = endOfDomain[F, x, q];
  If[end === $Failed, Return[False, Module]];
  If[end =!= None, Return[endStepCertifiedAt[F, x, q, atoms, end], Module]];
  (* an atom inside another atom's argument is not affine *)
  If[AnyTrue[atoms, !FreeQ[List @@ #, ArcTan | ArcTanh | ArcCoth | Log | UnitStep] &], Return[False, Module]];
  syms = Table[Unique["stepAtom"], {Length[atoms]}];
  Fs = F /. Thread[atoms -> syms];
  coefs = D[Fs, #] & /@ syms;
  If[!FreeQ[coefs, x] || !And @@ (FreeQ[coefs, #] & /@ syms), Return[False, Module]];
  alg = Fs /. Thread[syms -> 0];
  If[!finiteRealAt[alg, x, q], Return[False, Module]];
  js = atomJump[#, x, q] & /@ atoms;
  If[MemberQ[js, $Failed], Return[False, Module]];
  certSign[Together[Expand[coefs . js]/Pi]] === 0];

(* q an end of the real domain of F: a radicand b (of a fractional power) is 0 *)
(* at q, a simple zero, every other radicand positive at q.  {b, n, s}: n the  *)
(* least common denominator of b's exponents, s = Sign[b'(q)] the side of the  *)
(* domain.  None when no radicand vanishes at q; $Failed when the case is not   *)
(* handled (two radicands, a multiple zero).                                   *)
endOfDomain[F_, x_Symbol, q_] := Module[{pw, bs, zs, b, d},
  pw = Cases[F, Power[bb_, r_] /; !FreeQ[bb, x] && !IntegerQ[r] && Head[r] === Rational :> {Together[bb], r}, {0, Infinity}];
  bs = DeleteDuplicates[First /@ pw];
  zs = Select[bs, certSign[b0At[#, x, q]] === 0 &];
  If[zs === {}, Return[None]];
  If[Length[zs] > 1 || !AllTrue[Complement[bs, zs], certSign[b0At[#, x, q]] === 1 &], Return[$Failed]];
  b = zs[[1]];
  d = certSign[Together[D[b, x]] /. x -> q];
  If[!MemberQ[{-1, 1}, d], Return[$Failed]];
  {b, LCM @@ (Denominator /@ Cases[pw, {b, r_} :> r]), d}];
(* the sign of g, a polynomial in x and the radical Y = b^(1/n), as x tends to *)
(* the end q from inside (x = q + s t^n, t > 0): Y = (s b'(q))^(1/n) t (1 +    *)
(* O(t^n)), so the term (x - q)^i Y^j (j < n) is of order n i + j, one term    *)
(* per order, and the sign is that of the first nonzero coefficient times      *)
(* s^i.  A quotient: the signs of numerator and denominator.  $Failed when g  *)
(* holds another radical of x or the sign cannot be certified.                 *)
endSign[g_, x_Symbol, q_, {b_, n_Integer, s_}] := Module[{Y = Unique["endY"], z = Unique["endZ"], gg, t, sg},
  gg = g /. Power[bb_, r_Rational] /; !FreeQ[bb, x] && Together[bb - b] === 0 && IntegerQ[r n] :> Y^(r n);
  If[!FreeQ[gg, Power[bb_, _Rational] /; !FreeQ[bb, x]], Return[$Failed]];
  t = Together[gg];
  sg[p_] := Module[{pz = Expand[p /. x -> q + z], bz = Expand[b /. x -> q + z], cl, best = None},
    (* Y^n = b(q + z): the degree in Y below n *)
    pz = Expand[PolynomialRemainder[pz, Y^n - bz, Y]];
    cl = CoefficientRules[pz, {z, Y}];
    If[cl === {}, Return[$Failed, Module]];
    best = First[SortBy[cl, n #[[1, 1]] + #[[1, 2]] &]];
    With[{c = certSign[best[[2]]]}, If[MemberQ[{-1, 1}, c], c s^best[[1, 1]], $Failed]]];
  With[{sn = sg[Numerator[t]], sd = sg[Denominator[t]]}, If[IntegerQ[sn] && IntegerQ[sd], sn sd, $Failed]]];
(* finite at the end q: the value with its sign certified (the radical is 0) *)
finiteAtEnd[g_, x_Symbol, q_] := FreeQ[g, Complex] && MemberQ[{-1, 0, 1}, certSign[b0At[g, x, q]]];
(* the value at the end q minus the limit from inside, per atom *)
endAtomJump[UnitStep[a_], x_Symbol, q_, {_, _, s_}] := With[{a0 = Together[b0At[a, x, q]]},
  Which[a0 === 0, If[Coefficient[a, x, 1] s > 0, 0, 1], MemberQ[{-1, 1}, certSign[a0]], 0, True, $Failed]];
endAtomJump[ArcTan[u_, v_], x_Symbol, q_, end_List] := Module[{su, sv, sl},
  If[!finiteAtEnd[u, x, q] || !finiteAtEnd[v, x, q], Return[$Failed, Module]];
  su = certSign[b0At[u, x, q]]; sv = certSign[b0At[v, x, q]];
  Which[
    sv =!= 0 || su === 1, 0,
    su === 0, $Failed,
    True, sl = endSign[v, x, q, end]; Which[sl === 1, 0, sl === -1, 2 Pi, True, $Failed]]];
endAtomJump[ArcTan[g_], x_Symbol, q_, _List] := If[finiteAtEnd[g, x, q], 0, $Failed];
endAtomJump[(ArcTanh | ArcCoth)[g_], x_Symbol, q_, _List] := If[finiteAtEnd[g, x, q] && MemberQ[{-1, 1}, certSign[1 - b0At[g, x, q]^2]], 0, $Failed];
endAtomJump[Log[g_], x_Symbol, q_, _List] := If[finiteAtEnd[g, x, q] && MemberQ[{-1, 1}, certSign[b0At[g, x, q]]], 0, $Failed];
endAtomJump[_, _, _, _] := $Failed;
endStepCertifiedAt[F_, x_Symbol, q_, atoms_List, end_List] := Module[{syms, Fs, coefs, alg, js},
  If[AnyTrue[atoms, !FreeQ[List @@ #, ArcTan | ArcTanh | ArcCoth | Log | UnitStep] &], Return[False, Module]];
  syms = Table[Unique["stepAtom"], {Length[atoms]}];
  Fs = F /. Thread[atoms -> syms];
  coefs = D[Fs, #] & /@ syms;
  If[!FreeQ[coefs, x] || !And @@ (FreeQ[coefs, #] & /@ syms), Return[False, Module]];
  alg = Fs /. Thread[syms -> 0];
  If[!finiteAtEnd[alg, x, q], Return[False, Module]];
  js = endAtomJump[#, x, q, end] & /@ atoms;
  If[MemberQ[js, $Failed], Return[False, Module]];
  certSign[Together[Expand[coefs . js]/Pi]] === 0];

(* the jumps of a sum compared: fewer, else smaller in total *)
jumpScore[j_List] := {Length[j], Total[Abs[j[[All, 2]]]]};
scoreLess[j1_List, j2_List] := With[{s1 = jumpScore[j1], s2 = jumpScore[j2]},
  s1[[1]] < s2[[1]] || (s1[[1]] === s2[[1]] && s1[[2]] < s2[[2]] - 10^-6)];

(* The repaired form of a verified antiderivative G: {G', jumps}, G' = G when   *)
(* nothing is repaired or the repair does not verify (ok[G'], the caller's     *)
(* verifier under its time limit), jumps those of G' on the real domain of f   *)
(* ($Failed: not measured, symbolic parameters).  Under repairTime[] and       *)
(* maxMemory[]; on expiry G with its jumps.                                    *)
$repairState = {None, {}, Infinity};
$quickForms = False;        (* bestForm: the cheap forms only (continuityRepair's first pass) *)
continuousForm[f_, G_, x_Symbol, ok_] := continuousForm[f, G, x, ok, repairTime[]];
continuousForm[f_, G_, x_Symbol, ok_, t_] := Module[{r},
  If[FreeQ[G, ArcTan], Return[{G, {}}]];
  If[!TrueQ[$ContinuityRepair], Return[{G, $Failed}]];   (* the switch, below: G as built *)
  r = Block[{$repairState = {G, $Failed, Infinity}},
    With[{v = Quiet[MemoryConstrained[Internal`CPUTimeConstrained[ContinuityRepair[f, G, x], t, $Failed], maxMemory[], $Failed]]},
      (* on expiry, the repair so far *)
      If[v === $Failed && $repairState[[1]] =!= G, Take[$repairState, 2], v]]];
  r = Which[
    r === $Failed, {G, Quiet[Internal`CPUTimeConstrained[RealJumps[f, G, x], repairTime[], $Failed]]},
    r[[1]] === G || ok[r[[1]]], r,
    True, {G, Quiet[Internal`CPUTimeConstrained[RealJumps[f, G, x], repairTime[], $Failed]]}];
  (* jumps left: the pinned cuts, kept when continuous and verified *)
  (* on the repaired form and on G as it came (the repair's forms of a        *)
  (* winding summand are larger and wind all the same), the smaller kept     *)
  If[ListQ[r[[2]]] && r[[2]] =!= {} && TrueQ[$PinnedCuts],
    Module[{found = {}},
      Do[With[{H = dbgTime["pinned cuts", Quiet[MemoryConstrained[Internal`CPUTimeConstrained[Block[{$fAt = <||>}, pinnedCuts[f, K, x]], pinTime[], $Failed], maxMemory[], $Failed]]]},
          dbg["pinned: ", If[H === $Failed, "FAILED", {LeafCount[H], Cases[H, _UnitStep, Infinity]}]];
          If[H =!= $Failed && H =!= K &&
             dbgTime["pinned jumps", Quiet[Internal`CPUTimeConstrained[RealJumps[f, H, x], 2 pinTime[], $Failed]]] === {} && ok[H] &&
             dbgTime["step certificate", TrueQ[Quiet[Internal`CPUTimeConstrained[stepCertificate[H, x], pinTime[], False]]]],
            AppendTo[found, H]]],
        {K, DeleteDuplicates[{G, r[[1]]}]}];
      If[found =!= {}, r = {First[SortBy[found, LeafCount]], {}}]]];
  (* the ends of the domain: the value there made the one-sided limit *)
  If[ListQ[r] && !FreeQ[r[[1]], ArcTan[_, _]],
    With[{H = Quiet[MemoryConstrained[Internal`CPUTimeConstrained[endpointSteps[f, r[[1]], x], pinTime[], $Failed], maxMemory[], $Failed]]},
      If[H =!= $Failed && H =!= r[[1]] &&
         TrueQ[Quiet[Internal`CPUTimeConstrained[stepCertificate[H, x], pinTime[], False]]] && ok[H],
        r = {H, r[[2]]}]]];
  r];
$PinnedCuts = True;   (* RootSumPresent`Private`$PinnedCuts = False: no pinned cuts *)
(* RootSumPresent`Private`$ContinuityRepair = False: no repair and no pinned cuts; *)
(* a candidate is taken as built, its jumps not measured (Trager's switch        *)
(* tragerOption["ContinuityRepair"], scoped by tragerVerboseRootSums)          *)
$ContinuityRepair = True;

PresentContinuous[f_, F_, x_Symbol, verify_] := PresentContinuous[f, F, x, verify, repairTime[]];
PresentContinuous[f_, F_, x_Symbol, verify_, t_] := critScoped[presentContinuous[f, F, x, verify, t]];
presentContinuous[f_, F_, x_Symbol, verify_, t_] := If[!FreeQ[f, Complex] || FreeQ[F, ArcTan], F,
  First[continuousForm[f, F, x, TrueQ[Quiet[Internal`CPUTimeConstrained[verify[#], verifyTime[], False]]] &, t]]];

(* ---- progress kept across a caller's budget (anytime presentation) --------- *)
(* A caller that bounds the whole presentation (GeneralisedGunther: 6 CPU s, all *)
(* or nothing before) lost a real form it had already found and verified when  *)
(* the budget ran out later, in the repair or a second candidate: Gunther       *)
(* corpus ids 52 and 165 fell back to their RootSum under load.  These globals *)
(* are plain assignments, so they survive the abort that ends the caller's      *)
(* budget; PresentProgress reads them for the same f.                          *)
(* The candidates are recorded as soon as they exist (the written-out one     *)
(* before its constants are tidied: Gunther id 187 built it at 3.3 s and its  *)
(* tidy ran to 6.4 s), unverified; PresentProgress verifies them when nothing  *)
(* verified was reached.                                                       *)
$realProgress = None;       (* {f, G, jumps}: the verified real form with the fewest jumps *)
$repairProgress = None;     (* {f, G, jumps}: the continuity repair so far (unverified) *)
$candProgress = None;       (* {f, x, {G, ...}, F has Root}: the candidates built so far (unverified), in order *)
ResetPresentProgress[] := ($realProgress = None; $repairProgress = None; $candProgress = None;);
jumpLen[j_] := If[ListQ[j], Length[j], Infinity];
noteReal[f_, G_, j_] := If[FreeQ[G, RootSum | Complex] &&
    ($realProgress === None || $realProgress[[1]] =!= f || jumpLen[j] < jumpLen[$realProgress[[3]]]),
  $realProgress = {f, G, j}];
noteRepair[f_, G_, j_] := ($repairProgress = {f, G, j});
noteCandidates[cs_List] := If[ListQ[$candProgress],
  $candProgress[[3]] = Join[$candProgress[[3]], Select[cs, FreeQ[#, RootSum | Complex | $Failed] &]]];
(* Within t CPU seconds: a continuous verified form; the repair's progress    *)
(* once verified and continuous; else the last candidate built that verifies,   *)
(* kept when it is continuous.  Then, with jumping only, the verified real form *)
(* with the fewest jumps, given one repair of repairTime[] more and kept only   *)
(* when that makes it continuous.                                               *)
PresentProgress[f_, verify_, t_, jumping_] := critScoped[presentProgress[f, verify, t, jumping]];
presentProgress[f_, verify_, t_, jumping_] := Module[{p = $realProgress, r = $repairProgress,
    c = $candProgress, t0 = TimeUsed[], left, ok},
  left[] := t - (TimeUsed[] - t0);
  ok[G_] := left[] > 0 && TrueQ[Quiet[Internal`CPUTimeConstrained[verify[G], left[], False]]];
  If[p =!= None && p[[1]] =!= f, p = None];
  If[r =!= None && r[[1]] =!= f, r = None];
  If[p =!= None && p[[3]] === {}, Return[p[[2]]]];
  If[p =!= None && r =!= None && FreeQ[r[[2]], RootSum | Complex] && r[[3]] === {} && ok[r[[2]]],
    Return[r[[2]]]];
  If[p === None && ListQ[c] && c[[1]] === f,
    (* a candidate with Root constants F does not have only when continuous *)
    (* (see PresentRootSums)                                                 *)
    Do[If[ok[G],
         With[{j = If[left[] > 0, Quiet[Internal`CPUTimeConstrained[RealJumps[f, G, c[[2]]], left[], $Failed]], $Failed]},
           If[j === {} || FreeQ[G, Root] || c[[4]], p = {f, G, j}; Break[]]]],
       {G, Reverse[DeleteDuplicates[c[[3]]]]}];
    If[p =!= None && p[[3]] === {}, Return[p[[2]]]]];
  If[!TrueQ[jumping] || p === None || !ListQ[c] || c[[1]] =!= f, Return[None]];
  (* a verified real form that jumps, its repair cut off by the budget: one   *)
  (* repair of it within repairTime[], kept only when it is continuous and   *)
  (* verifies.  A jumping real form must not replace a RootSum that may be    *)
  (* continuous (Gunther id 214: a continuous RootSum, a real form jumping   *)
  (* twice before its repair, which under load did not finish).             *)
  With[{r = continuousForm[f, p[[2]], c[[2]], TrueQ[Quiet[Internal`CPUTimeConstrained[verify[#], verifyTime[], False]]] &, repairTime[]]},
    If[r[[2]] === {} && r[[1]] =!= p[[2]], r[[1]], None]]];

maxRealTried[] := 2;        (* verified real candidates tried for one without jumps *)
PresentRootSums[f_, F_, x_Symbol, verify_] := critScoped[presentRootSums[f, F, x, verify]];
presentRootSums[f_, F_, x_Symbol, verify_] := Module[{cands, real, other, ok, best = None, n = 0, r, jm = <||>, jumps, rootQ},
  If[!FreeQ[f, Complex], Return[F]];
  If[FreeQ[F, RootSum], Return[PresentContinuous[f, F, x, verify]]];
  ok = TrueQ[Quiet[Internal`CPUTimeConstrained[verify[#], verifyTime[], False]]] &;
  cands = Select[BoundedCandidates[f, F, x, totalTime[]], BetterQ[#, F] &];
  (* the continuous ones first (RealJumps, a numeric diagnostic: it orders,   *)
  (* the verifier decides), each by size: a small candidate repaired into a    *)
  (* larger form is taken only after the continuous ones                       *)
  jumps[c_] := If[KeyExistsQ[jm, c], jm[c], jm[c] = Quiet[Internal`CPUTimeConstrained[RealJumps[f, c, x], 1, $Failed]]];
  real = SortBy[Select[cands, FreeQ[#, RootSum | Complex] &],
    {With[{j = jumps[#]}, If[ListQ[j], Length[j], 0]] &, LeafCount}];
  other = SortBy[Select[cands, !FreeQ[#, RootSum | Complex] &], {RootSumCount[#], LeafCount[#]} &];
  (* the smallest fully real candidate that verifies and is continuous on the  *)
  (* real domain of f once its jumps are repaired; else the one with the       *)
  (* fewest jumps                                                              *)
  (* A candidate written with Root constants F does not have (the roots of    *)
  (* unity of #^7 - C: cos(2 Pi/7) has no real radical form) is taken only    *)
  (* when it is continuous: such forms run to 10^4 leaves with hundreds of    *)
  (* Root objects, and the repair rarely removes their jumps (3 of 4 on the   *)
  (* Gunther corpus sample), where the RootSum they replace jumps as well.    *)
  rootQ[G_] := !FreeQ[G, Root] && FreeQ[F, Root];
  Do[If[n >= maxRealTried[], Break[]];
     If[!ok[G], Continue[]];
     n++;
     If[!rootQ[G] || jumps[G] === {}, noteReal[f, G, jumps[G]]];
     r = continuousForm[f, G, x, ok];
     If[r[[2]] === {} || (!ListQ[r[[2]]] && !rootQ[r[[1]]]), noteReal[f, r[[1]], r[[2]]]; Return[r[[1]], Module]];
     If[rootQ[r[[1]]], Continue[]];
     noteReal[f, r[[1]], r[[2]]];
     If[best === None || Length[r[[2]]] < Length[best[[2]]], best = r],
     {G, real}];
  If[best =!= None, Return[best[[1]], Module]];
  (* an answer that keeps a RootSum: its ArcTan summands are repaired all the *)
  (* same (continuousForm, the repair verified again).  Skipping it left an   *)
  (* ArcTan beside a RootSum jumping by Pi/(8 Sqrt[14]) where f is smooth    *)
  (* (the Automatic cascade's GeneralisedGunther answer, adversarial B06)    *)
  Do[If[ok[G], Return[First[continuousForm[f, G, x, ok]], Module]], {G, other}];
  First[continuousForm[f, F, x, ok]]];

End[];
EndPackage[];
