(* ::Package:: *)

(* ========================================================================== *)
(* Pipeline.m -- the per-component driver and the public entry points.        *)
(*                                                                            *)
(* TragerIntegrate[f, x, method]                                              *)
(*   1. canonicalForm: f = Sum_i a_i(x) yh^i, yh^n = g in Q[x] (Validate.m).  *)
(*   2. a_0 is a rational function: integrated by Integrate (exact).          *)
(*   3. each a_i yh^i, i >= 1, lives on its own curve Y^m = G (Reduce.m) and   *)
(*      is integrated there by integrateComponent:                            *)
(*        a. move infinity to a finite point if the differential has a pole   *)
(*           there (Shift.m);                                                 *)
(*        b. Hermite reduction (Hermite.m);                                   *)
(*        c. a pole at infinity left in the remainder proves the integral is  *)
(*           not elementary ([T] Ch 4 Sec 3 Theorem 1; [B] p.17 step 5);      *)
(*        d. residues (Residues.m); none while the remainder is nonzero       *)
(*           proves it is not elementary (a nonzero holomorphic differential);*)
(*        e. logarithmic part (TragerLogTerms.m or KauersLogTerms.m);         *)
(*        f. EXACT verification r = Sum c du/u in K(x)(Y); for Trager's        *)
(*           construction a nonzero difference is a holomorphic differential  *)
(*           and proves non-elementarity ([T] p.71), for Kauers' heuristic it  *)
(*           is a decline;                                                    *)
(*        g. back to x (inverse shift) and to the user's radical.             *)
(*   4. a final PossibleZeroQ[D[result] - f] guards the reassembly;  *)
(*      a failure there is an internal error (decline), never an answer.      *)
(* ========================================================================== *)

integrateComponent::usage = "integrateComponent[c, x, m, G, method] integrates c(x) Y dx on the curve Y^m = G(x) (reduced and absolutely irreducible; see reducedCurveQ). method is \"Trager\" or \"Kauers\". It returns <|\"Algebraic\" -> v, \"Logs\" -> {{coef, arg}, ..., {coef, rootsum, \"RootSum\"}, ...}, \"Y\" -> Y|>, the integral being v + Sum coef Log[arg] + Sum coef rootsum as expressions in x and the symbol Y (algebraic numbers explicit). Throws NonElementary / Decline / Internal failures.";
integrateComponent[c_, x_Symbol, m_Integer, G_, method_String] := Module[
  {F = baseField[], B0, f, sh = None, z, w, B, her, v, r, cr, num, den, genus, res, ctx, Y, vExpr, logExprs},
  If[!reducedCurveQ[m, G, x], throwInternal["CurveNotReduced", <|"m" -> m, "G" -> G|>]];
  (* Method -> "Groebner": the Groebner decision on a one-point model, no
     fallback (GroebnerLogPart.m).  TragerKauers: the same decision first
     (Kauers' per-factor ideals under the weighted order, then the complete
     Q-basis core), and the former route -- Kauers' lexicographic heuristic,
     then Trager's construction -- only when it declines *)
  If[method === "Groebner", Return[KeyDrop[groebnerIntegrateComponent[c, x, m, G], "Engine"], Module]];
  If[method === "Kauers",
    With[{kg = kauersGroebnerComponent[c, x, m, G]},
      If[AssociationQ[kg], Return[KeyDrop[kg, "Engine"], Module]]]];
  Y = Unique["Y"];
  genus = curveGenus[m, G, x];
  B0 = curveBasis[m, G, x];
  tragerVerbose[1, "curve Y^m = G (Reduce.m, Genus.m, Basis.m)", "m" -> m, "G" -> G, "c(x), the integrand c Y dx" -> c, "genus" -> genus,
    "curveBasis {d, s, delta}" -> {B0["d"], B0["s"], B0["delta"]}, If[tragerVerboseQ[2], "factors of G" -> B0["factors"], Sequence @@ {}]];
  f = PadRight[{0, tragerTogether[c]}, m];
  If[regularAtInfinityQ[F, B0, f],
    w = x; B = B0,
    z = Unique["z"];
    sh = shiftCurve[c, m, G, x, z];
    w = z; B = curveBasis[m, sh["G"], z];
    f = PadRight[{0, sh["c"]}, m]];
  tragerVerbose[1, "regularAtInfinityQ " <> If[sh === None, "True: no shift", "False -> shiftCurve: x = a + 1/z, Y = Y1 z^(-k)"],
    If[sh === None, Sequence @@ {}, Sequence @@ {"a" -> sh["a"], "k" -> sh["k"], "G(z)" -> sh["G"], "c(z)" -> sh["c"]}]];
  her = hermiteReduce[B, f];
  v = her["Algebraic"]; r = her["Remainder"];
  tragerVerbose[1, "hermiteReduce (Hermite.m)", "algebraic part v" -> afToY[B, v, Y], "remainder r (coefficient of w_1)" -> r[[2]]];
  If[!AllTrue[Delete[r, 2], # === 0 &] || !AllTrue[Delete[v, 2], # === 0 &],
    throwInternal["ComponentLeftCoordinateOne"]];
  (* constants taken as parameters (tragerConstantsAsParameters): a
     certificate that holds at s = theta, read at a good point (p0, theta)
     over the number field Q(theta) (Theorem GC, ConstPoint.m) *)
  If[tragerConstPoint =!= None && MemberQ[tragerConstPointG, tragerBodyIntegrand] && genus > 0 &&
     TrueQ[tragerOption["ConstPointCertificate"]] && tragerTogether[r[[2]]] =!= 0,
    With[{cr1 = tragerTogether[r[[2]]]},
      constPointCertificate[<|"m" -> m, "B" -> B, "r" -> r, "genus" -> genus, "w" -> w,
        "N" -> Numerator[cr1], "E" -> Denominator[cr1],
        "res" -> If[regularAtInfinityQ[F, B, r], componentResiduePolynomial[Numerator[cr1], Denominator[cr1], m, B["G"], w], None]|>]]];
  If[!regularAtInfinityQ[F, B, r],
    throwNonElementary["the Hermite remainder has a pole at infinity"]];
  cr = tragerTogether[r[[2]]];
  logExprs = {};
  If[cr =!= 0,
    num = Numerator[cr]; den = Denominator[cr];
    res = componentResiduePolynomial[num, den, m, B["G"], w];
    tragerVerbose[1, "componentResiduePolynomial (Residues.m)", "R(Z)" -> res["R"], "factored" -> tragerFactorList[res["R"]],
      "branch-free denominator Bp" -> res["Bp"]];
    If[res["R"] === 1,
      assertHolomorphic[F, B, r, "componentNoResidues"];
      throwNonElementary["the Hermite remainder is a nonzero holomorphic differential (no residues)"]];
    ctx = Join[res, <|"B" -> B, "genus" -> genus, "N" -> num, "E" -> den,
                      "Ep" -> Expand[D[den, w]], "Ysym" -> Unique["Yk"]|>];
    logExprs = Switch[method,
      "Trager", tragerLogPart[ctx, r, Y],
      "Kauers", kauersOrTragerLogPart[ctx, r, Y],
      _, throwInternal["UnknownMethod"]]];
  tragerVerbose[1, "log part", If[logExprs === {}, "none (the remainder is zero)", "terms {coef, logand}" -> logExprs]];
  vExpr = afToY[B, v, Y];
  If[sh =!= None,
    vExpr = unshift[vExpr, sh, x, z, Y];
    logExprs = ReplacePart[#, 2 -> unshift[#[[2]], sh, x, z, Y]] & /@ logExprs];
  tragerVerbose[1, "back to x" <> If[sh === None, "", " (unshift: z = 1/(x - a))"], "algebraic part" -> vExpr, "log terms" -> logExprs];
  <|"Algebraic" -> Together[vExpr], "Logs" -> logExprs, "Y" -> Y|>];

tragerLogPart::usage = "tragerLogPart[ctx, r, Y] is the logarithmic part of the remainder r by Trager's construction, verified exactly, as log-term expressions in x and Y (Pipeline format). When the field of all residues is larger than the field of one residue, the per-orbit construction over K(gamma) runs first (tragerOption[\"MinimalFieldLogPart\"]: plain, symmetrised and scaled orbit divisors); an orbit divisor not shown torsion is no verdict; the trace integrals follow (TraceIntegrals.m, tragerOption[\"TraceIntegralLogPart\"]: the trace divisors over K(gamma) combined by a linear system, an answer only with a zero exact residual), and then the former order. Former order: when the field of all residues is small (product of factorials of the factor degrees of R at most 8) the Q-basis construction runs first; otherwise, or when it declines, the per-orbit construction (TragerLogTerms.m); the Q-basis construction over the splitting field is the complete fallback when an orbit divisor is not torsion. A nonzero holomorphic difference proves non-elementarity ([T] p.71).";
tragerLogPart[ctx_Association, r_List, Y_Symbol] := Module[{Z = ctx["Z"], degs, crude, basisFirst, attempt, orbitsTried = False, traceTried = False},
  degs = Exponent[#[[1]], Z] & /@ Select[tragerFactorList[ctx["R"]], !FreeQ[#[[1]], Z] &];
  crude = Times @@ (Factorial /@ degs);
  (* Genus 0: every orbit divisor is principal, so one orbit at a time over  *)
  (* Q[Z]/(q) always succeeds -- use the Q-basis construction first only for *)
  (* a small multiquadratic residue field (simplest logands).  Positive      *)
  (* genus: a single orbit divisor need not be torsion when the residues     *)
  (* satisfy Q-linear relations (gamma, omega gamma, omega^2 gamma), so the  *)
  (* complete Q-basis construction comes first unless the splitting field is *)
  (* hopeless; the orbit construction is then the fallback.                  *)
  basisFirst = If[ctx["genus"] === 0, Max[degs] <= 2 && crude <= 8, crude <= 5040];
  (* over Q(parameters) the Q-basis construction is taken only when every
     residue lies in Q(a) (its splitting field has no numeric theta to
     present); otherwise the orbit construction, with RootSum terms *)
  If[tragerParams =!= {} && Max[degs] > 1, basisFirst = False];
  (* over a general constant field K0 (Constants.m) the field of ALL the
     residues has absolute degree [K0 : Q] times the splitting degree (16 on
     the nested-radical example, where the Q-basis construction took 240 s
     against 1.5 s for the orbits); the orbits come first, and the Q-basis
     construction stays the complete fallback below *)
  If[TrueQ[tragerGeneralConstants] && Max[degs] > 1, basisFirst = False];
  tragerVerbose[1, "log part: choice of construction", "factor degrees of R" -> degs, "Prod deg! (field of all residues)" -> crude,
    "genus" -> ctx["genus"], "Q-basis construction first" -> basisFirst];
  (* A certificate first when the field of all residues may be larger than   *)
  (* that of one residue: trace functionals live over Q(gamma) (it throws a  *)
  (* NonElementary certificate, or returns without a verdict).               *)
  (* S2: skipped when a rational residue's divisor has order 1 by reduction
     modulo two good primes -- one torsion computation instead of one per
     trace functional (five, ~3 s, per component of D[Log[x + (x^5 + 1)^(1/5)]
     + ...]).  The certificate is an early exit only: skipping it is always
     sound (the construction below is complete and certifies by itself), and
     a principal residue divisor is the sign of an elementary integral, where
     the attempt is wasted.  tragerOption["TraceSkipPrincipalResidue"] -> False
     restores it *)
  If[ctx["genus"] =!= 0 && crude > Max[degs] && !rationalResiduePrincipalQ[ctx], traceCertificate[ctx]];
  (* the minimal field first, after the trace certificate (which needs only
     the field of one residue and decides most non-elementary integrands, so
     the orbits are not paid for there): when the field of all residues is
     larger than that of one residue (crude > Max[degs]), the log part is
     built one Galois orbit at a time over K(gamma), deg gamma = deg q,
     before any construction over the splitting field (degree up to
     Prod deg!).  A success is complete and verified; a nonzero residual with
     every orbit divisor torsion is a certificate, as in the Q-basis route.
     An orbit divisor that is not shown torsion is NOT a certificate (the
     residues may satisfy Q-linear relations beyond those the orbit divisor
     absorbs), and neither is a decline of the orbit attempt (the general
     torsion without good primes in range): the former route follows.
     Over a constant field other than Q (I, radical or Root constants) the
     former order stays: the orbit fields are then absolute fields over K0,
     and on 1/((1 + I Sqrt[3] + x) (8 + x^3)^(1/3)) the orbit attempt took
     over 150 s where the Q-basis takes 22 s; with general constants the
     orbits already come first below.
     tragerOption["MinimalFieldLogPart"] -> False restores the former order *)
  If[TrueQ[tragerOption["MinimalFieldLogPart"]] && tragerParams === {} &&
     (TrueQ[tragerOption["MinimalFieldConstants"]] || (tragerAlgConstants === {} && !TrueQ[tragerConstantI])) &&
     !TrueQ[tragerGeneralConstants] && Max[degs] > 1 && crude > Max[degs],
    orbitsTried = True;
    tragerVerbose[1, "log part: the minimal field first", "one Galois orbit of residues at a time over K(gamma), before any construction over the splitting field"];
    (* over I or radical constants the orbit fields are built absolute over
       K0 (tragerAbsoluteFields): the relative Q[t]/(q) with literal I and
       radicals beside it keeps every product out of the FLINT kernels (a
       single kDivRem ran past 90 s on 1/((1 + I Sqrt[3] + x) (8 + x^3)^(1/3))) *)
    (* Over I or radical constants (tragerOption["MinimalFieldConstants"])
       only the ANSWER of the orbit attempt is taken: it is verified exactly
       (logSumResidual here, differentiation in Integrate).  Any throw,
       a certificate included, and a run past the CPU budget
       tragerOption["MinimalFieldConstantsBudget"] hand back to the former
       complete route, which alone certifies -- an orbit attempt over K0 met
       a non-canonical zero of the constant field (internal kExactQuoRemainder
       on (x - 1 - I Sqrt[3])/((x + 1 + I Sqrt[3]) (8 + x^3)^(1/3))), so its
       verdicts are not relied on *)
    attempt = If[tragerAlgConstants === {} && !TrueQ[tragerConstantI],
      catchTrager[tragerOrbitLogPart[ctx, r, Y]],
      With[{a1 = Quiet[Internal`CPUTimeConstrained[
          Block[{tragerAbsoluteFields = True}, catchTrager[tragerOrbitLogPart[ctx, r, Y]]],
          tragerOption["MinimalFieldConstantsBudget"], $Failed]]},
        (* a decline leaves the former route intact, its own orbit fallback included *)
        If[tragerFailQ[a1] || a1 === $Failed, tragerNoteRoute["OrbitConstantsDeclined"]; orbitsTried = False; $Failed, a1]]];
    If[tragerFailQ[attempt] && MemberQ[{"NonElementary", "Internal"}, attempt[[1]]], Throw[attempt, "TragerFail"]];
    If[!tragerFailQ[attempt] && attempt =!= $Failed, Return[attempt, Module]];
    tragerNoteRoute["OrbitFailed"]];
  (* the trace integrals (TraceIntegrals.m; Combot 2021, Theorem 1): after the
     orbits, before any construction over the splitting field.  The trace
     divisors over Q(gamma) are already correctly compensated; their
     generators, weighted by polynomials in gamma found by a rational linear
     system, give the log part when the residue polynomial is generic.  An
     answer only after an exact zero residual; anything else ($Failed) is no
     verdict and the former route follows unchanged.
     tragerOption["TraceIntegralLogPart"] -> False restores it *)
  If[orbitsTried && ctx["genus"] =!= 0,
    traceTried = True;
    With[{ti = traceIntegralLogPart[ctx, r, Y]}, If[ti =!= $Failed, Return[ti, Module]]]];
  (* over a constant field other than Q (radical constants, I) the radical
     trace certificate gives no verdict (traceCertificate) and the Q-basis
     construction over the splitting field over K0 can be out of reach
     (1/((x^3 - x - Sqrt[2]) Sqrt[x^3 + 1]): no answer in 120 s).  After the
     minimal-field orbit attempt (which over constants only gives answers),
     before the Q-basis construction: the
     component's remainder goes to the general engine on the same curve,
     which is constant-aware throughout (its absolute-field trace
     certificate, orbits and Q-basis over constNF; R4-C01).  A certificate
     there is one for the component; an answer is verified on the curve and
     taken whole; anything else falls through to the former route *)
  (* (a general constant field -- nested radicals, Root objects -- takes its
     orbits first below, which answer there; the general engine over such a
     field ran past 60 s on the elliptic example of test_trager_numberfield) *)
  If[ctx["genus"] =!= 0 && crude > Max[degs] && tragerParams === {} && !TrueQ[tragerGeneralConstants] &&
     (TrueQ[tragerConstantI] || tragerAlgConstants =!= {}) && TrueQ[tragerOption["ConstantGeneralLogPart"]],
    With[{g = constantGeneralLogPart[ctx, r, Y]}, If[g =!= None, Return[g, Module]]]];
  attempt = If[basisFirst,
    catchTrager[tragerBasisLogPart[ctx, r, Y]],
    tragerFail["Decline", "skipped", <||>]];
  If[!tragerFailQ[attempt], Return[attempt]];
  If[!tragerRetryableQ[attempt], Throw[attempt, "TragerFail"]];
  (* the radical torsion past its budget hands the integrand to the general
     engine (generalTorsionFallback): that decline is passed on, not turned
     into Trager:logpart below (1/(x Sqrt[x^29 + 2 x + 1]), rational residues,
     genus 14); tragerOption["LogPartPassFallback"] -> False restores it *)
  If[TrueQ[tragerOption["LogPartPassFallback"]] &&
     MatchQ[attempt, tragerFail["Decline", _, a_Association /; TrueQ[Lookup[a, "generalFallback", False]]]],
    Throw[attempt, "TragerFail"]];
  If[Max[degs] > 1 && !orbitsTried,
    attempt = tragerOrbitLogPart[ctx, r, Y];
    If[attempt =!= $Failed, Return[attempt]]];
  (* the trace integrals after these orbits too (see above), once *)
  If[!traceTried && Max[degs] > 1 && ctx["genus"] =!= 0 && crude > Max[degs],
    traceTried = True;
    With[{ti = traceIntegralLogPart[ctx, r, Y]}, If[ti =!= $Failed, Return[ti, Module]]]];
  (* residues +-gamma over a general constant field (one even quadratic
     factor q of R over K0): the field of all residues IS the orbit field
     K0(gamma) the orbit attempt has just built (kauersFieldOfRoot, memoised),
     and the residues span Q gamma.  The Q-basis construction runs over it
     directly, instead of rebuilding the splitting field by the K0 tower
     (residueFieldTowerK0), which did not finish in 240 s on a degree-35 K0
     (1/((x - c) Sqrt[x^3 + 1]), c = Root[#^5 - # - 1 &, 1] Root[#^7 - # - 3 &, 1]).
     tragerOption["QuadraticOrbitBasis"] -> False restores the former route *)
  If[TrueQ[tragerGeneralConstants] && TrueQ[tragerOption["QuadraticOrbitBasis"]] && tragerParams === {},
    With[{qb = quadraticOrbitBasisLogPart[ctx, r, Y]}, If[qb =!= None, Return[qb]]]];
  (* the Q-basis construction is complete: what stops it is a stop of its
     own (an Unimplemented or Incomplete site, passed on with its own id, or
     the general-engine fallback, above) -- formerly every such stop was
     relabelled Trager:logpart here, masking it; any other decline is an
     invariant failure *)
  If[basisFirst,
    If[MatchQ[attempt, tragerFail["Unimplemented" | "Incomplete", __]], Throw[attempt, "TragerFail"]];
    throwInternal["LogPartNoConstruction", <|"attempt" -> attempt|>]];
  (* over Q(parameters) the Q-basis construction over the splitting field was
     not taken first (Max[degs] > 1); as the fallback after the orbits it is
     taken only while that field is small (crude <= 24): beyond, a splitting
     field of degree up to Prod deg! over Q(a) is out of any stage budget
     (benchmark 258: 1/((1 + a + x^2) (1 + x^3)^(1/4)), degree 8, took the
     whole Trager budget), so the stage declines *)
  If[tragerParams =!= {} && Max[degs] > 1 && crude > 24,
    throwUnimplemented["Trager:logpart", "logarithmic part over Q(parameters): an orbit divisor not shown torsion, and no Q-basis construction over the splitting field"]];
  tragerBasisLogPart[ctx, r, Y]];

holomorphicDifferentialQ::usage = "holomorphicDifferentialQ[F, B, a] is True when the differential a dx (a a coordinate list over F on the integral basis of the record B, radical or general) has no pole at any place: with Dn the least common denominator of the coordinates and G = Dn a (integral), a dx is holomorphic at the finite places exactly when Dn is squarefree and G vanishes at every place over a root of Dn (ord_P(a dx) = ord_P(G) - e_P + (e_P - 1)); the latter is tested as G^n in Dn O (n = deg_y >= every ramification index), coordinatewise modulo Dn. At infinity: regularAtInfinityQ (radical record) or differentialRegularAtInfinityQ (general record, z = infinity unramified). Exact; used to make every \"nonzero holomorphic differential\" certificate self-checking.";
holomorphicDifferentialQ[F_Association, B_Association, a_List] := Module[{x = B["x"], dens, Dn, G, P},
  If[AllTrue[a, rcZeroQ[F, #] &], Return[True, Module]];
  dens = Denominator[rc[F, #]] & /@ a;
  Dn = Fold[Function[{u, v}, kc[F, kExactQuo[F, kc[F, u v], kGCD[F, u, v, x], x]]], 1, kMonic[F, #, x] & /@ dens];
  (* a square in the least denominator is a pole of order >= 2 somewhere *)
  If[kDeg[F, kGCD[F, Dn, D[Dn, x], x], x] > 0, Return[False, Module]];
  If[kDeg[F, Dn, x] > 0,
    G = kc[F, rc[F, # Dn]] & /@ a;
    If[!AllTrue[G, PolynomialQ[#, x] &], Return[False, Module]];
    P = G;
    Do[P = kRem[F, #, Dn, x] & /@ afTimes[F, B, P, G], {B["m"] - 1}];
    If[!AllTrue[P, kZeroQ[F, kRem[F, #, Dn, x]] &], Return[False, Module]]];
  If[generalCurveQ[B], differentialRegularAtInfinityQ[F, B, a], regularAtInfinityQ[F, B, a]]];

assertHolomorphic::usage = "assertHolomorphic[F, B, a, site] returns Null when the differential a dx is holomorphic (holomorphicDifferentialQ) and throws an internal failure otherwise: called before every NonElementary certificate that rests on \"a nonzero holomorphic differential\", so that a wrong principal generator or residues that fail to cancel become an internal error, never a false verdict (R4 hardening item 1).";
assertHolomorphic[F_Association, B_Association, a_List, site_String] :=
  If[!TrueQ[holomorphicDifferentialQ[F, B, a]],
    throwInternal["CertificateResidualNotHolomorphic", <|"site" -> site|>]];

tragerOption["ConstantGeneralLogPart"] = True;
constantGeneralLogPart::usage = "constantGeneralLogPart[ctx, r, Y] integrates the remainder r[[2]] w_1 dw of the component ctx (radical curve Y^m = G(w), constants in the data) by the general engine on the same curve (TragerIntegrateCurve, which declares the constant field of its data): a NonElementary certificate is thrown on; an antiderivative (verified on the curve by the engine) is returned as one log-part term {1, F, \"RootSum\"} in w and Y; None otherwise (decline, incomplete or internal: the radical route follows).";
constantGeneralLogPart[ctx_Association, r_List, Y_Symbol] := Module[{B = ctx["B"], w, Yc = Unique["Trager`Private`Yc"], rem, res},
  w = B["x"];
  rem = tragerTogether[r[[2]]/B["d"][[2]]] Yc;
  tragerVerbose[1, "log part: the general engine on the same curve (constants in the data)", "curve" -> Yc^B["m"] - B["G"], "remainder" -> rem];
  res = Quiet[Block[{tragerAlgConstants = {}, tragerConstantI = False, tragerGeneralConstants = False,
      tragerCurveConstantsDeclared = False, tragerCurveShapeChecked = False},
    TragerIntegrateCurve[rem, {Expand[Yc^B["m"] - B["G"]], Yc}, w]]];
  tragerVerbose[1, "the general engine returned (constantGeneralLogPart)", "value" -> res];
  Which[
    MatchQ[res, {"not elementary", _String}], throwNonElementary["general engine over the constant field: " <> res[[2]], certificateRelayInfo[res]],
    ListQ[res] || !FreeQ[res, Integrate | $Failed | $Aborted], tragerNoteRoute["ConstantGeneralDeclined"]; None,
    True, tragerNoteRoute["ConstantGeneral"]; {{1, res /. Yc -> Y, "RootSum"}}]];

quadraticOrbitBasisLogPart::usage = "quadraticOrbitBasisLogPart[ctx, r, Y] is the Q-basis construction (tragerBasisLogPart) for a residue polynomial R with ONE irreducible factor q over the constant field, of degree 2 and even (q(-Z) = q(Z) up to the leading coefficient): the residues are +-gamma, their Q-span is Q gamma (basis {gamma}, coordinates {1, -1}), and the field of all residues is the orbit field K0(gamma) of kauersFieldOfRoot. The log part is verified exactly as there (logSumResidual); a nonzero holomorphic difference proves non-elementarity. None when R has another shape.";
quadraticOrbitBasisLogPart[ctx_Association, r_List, Y_Symbol] := Module[
  {Z = ctx["Z"], B = ctx["B"], facs, q, fr, F, g, full, logs},
  facs = First /@ Select[tragerFactorList[ctx["R"]], !FreeQ[#[[1]], Z] &];
  If[Length[facs] =!= 1, Return[None, Module]];
  q = tragerMonic[First[facs], Z];
  If[Exponent[q, Z] =!= 2 || tragerTogether[Coefficient[q, Z, 1]] =!= 0, Return[None, Module]];
  fr = kauersFieldOfRoot[q, Z];
  F = fr["F"]; g = fr["gamma"];
  If[kc[F, (q /. Z -> g)] =!= 0 || kc[F, (q /. Z -> -g)] =!= 0, throwInternal["QuadraticOrbitRoots", <|"q" -> q|>]];
  tragerNoteRoute["QuadraticOrbitBasis"];
  full = Join[ctx, <|"F" -> F, "residues" -> {g, kc[F, -g]}, "basis" -> {g}, "coeffs" -> {{1}, {-1}}|>];
  logs = tragerLogTerms[full];
  With[{res = logSumResidual[F, B, r, logs]},
    If[!afZeroQ[F, res],
      assertHolomorphic[F, B, res, "quadraticOrbitBasis"];
      throwNonElementary["the remainder minus the logarithmic part is a nonzero holomorphic differential"]]];
  tragerLogExpressions[F, B, logs, Y]];

traceCertificate::usage = "traceCertificate[ctx] looks for a proof of non-elementarity that needs only the field Q(gamma) of ONE residue gamma, not the field of all of them. If the integral is elementary, r = Sum c_j du_j/u_j, and for every Q-linear lambda on the span of the residues Sum_i lambda(alpha_i) Delta(alpha_i) = Sum_j lambda(c_j) div(u_j) is a torsion divisor. lambda_gamma(alpha) = Tr(alpha gamma) is Q-linear and constant on the roots of each irreducible factor f_k of R over Q(gamma), so its divisor Sum_k lambda_k Delta(f_k) is defined over Q(gamma), of degree deg q instead of that of the splitting field. A residue gamma is taken from each irreducible factor q of R in turn; when its divisor is shown of infinite order (orders modulo two primes disagree, or the only possible order N fails torsionScreen) a NonElementary certificate is thrown. Otherwise (all lambda_gamma torsion, or zero) it returns Null without a verdict and the full construction follows.";
traceCertificate[ctx_Association] := Module[{Z = ctx["Z"], qs},
  tragerVerbose[1, "trace certificate (traceCertificate)", "looking for a proof of non-elementarity over the field of one residue"];
  (* over Q(i) the trace kTrace is a trace down to Q(i), not Q: the functional
     is not Q-valued and the "divisor" tested is not one -- a false
     certificate (adversarial review 2026-11-14: Int x^2 (1 + I x^4)^(1/4),
     elementary by Chebyshev, was certified NOT elementary).  This shortcut
     gives no verdict over Q(i); the complete construction follows. *)
  If[TrueQ[tragerConstantI], Return[Null]];
  (* the same over a number field of radical constants (Phase 4.3b): the
     functional below divides traces by the RELATIVE degree, justified only
     over Q; no verdict here, the complete construction decides *)
  If[tragerAlgConstants =!= {}, Return[Null]];
  (* over Q(parameters) the trace is Q(a)-valued, not Q-valued: the
     functional is taken at a good specialisation instead
     (paramTraceCertificate) *)
  If[tragerParams =!= {},
    If[TrueQ[tragerOption["ParamTraceCertificate"]], paramTraceCertificate[ctx]];
    Return[Null]];
  qs = SortBy[tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[ctx["R"]], !FreeQ[#[[1]], Z] &]),
    Exponent[#, Z] &];
  Do[traceCertificateAt[ctx, q, qs], {q, qs}]];

rationalResiduePrincipalQ::usage = "rationalResiduePrincipalQ[ctx] is True when the residue polynomial R of the context has a rational root alpha whose divisor Delta(alpha) has order 1 by reduction modulo two good primes (torsionOrderSpec over Q; a mismatch or a decline is False). Over Q only (no parameters, Q(i) or radical constants, where traceCertificate gives no verdict anyway). A heuristic for skipping the trace certificate, never a verdict.";
tragerOption["TraceSkipPrincipalResidue"] = True;
rationalResiduePrincipalQ[ctx0_Association] := Module[{Z = ctx0["Z"], qs, lin, r},
  If[!TrueQ[tragerOption["TraceSkipPrincipalResidue"]] || tragerParams =!= {} || tragerAlgConstants =!= {} ||
     TrueQ[tragerConstantI] || TrueQ[tragerGeneralConstants], Return[False, Module]];
  qs = SortBy[tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[ctx0["R"]], !FreeQ[#[[1]], Z] &]), Exponent[#, Z] &];
  lin = Select[qs, Exponent[#, Z] === 1 &];
  If[lin === {} || Length[qs] < 2, Return[False, Module]];
  (* the divisor of the residue alpha completed to degree 0 as the orbit
     construction completes it (tragerOrbitLogTerms: the place over the frame
     root, or m (x - c)_0) *)
  r = catchTrager[Module[{ctx = withFrameAlpha[ctx0], B = ctx0["B"], K = baseField[], al = -Coefficient[lin[[1]], Z, 0],
       c, kap, spec},
    c = referencePoint[ctx];
    kap = idealDegree[K, B, residueIdeal[K, B, al, ctx["N"], ctx["Ep"], ctx["Bp"]]];
    spec = If[ctx["alpha"] =!= None, <|"res" -> {al}, "b" -> {1}, "ref" -> {"Pinf", -kap}|>,
      <|"res" -> {al}, "b" -> {B["m"]}, "ref" -> {"R0", c, -kap}|>];
    torsionOrderSpec[Join[ctx, <|"F" -> K, "residues" -> {al}, "refc" -> If[ctx["alpha"] === None, c, None]|>], spec]]];
  tragerVerbose[1, "trace certificate skipped? (rationalResiduePrincipalQ)", "rational residue" -> -Coefficient[lin[[1]], Z, 0],
    "order of its divisor by reduction" -> If[tragerFailQ[r], r[[1 ;; 2]], r]];
  r === 1];

paramTraceCertificate::usage ="paramTraceCertificate[ctx] is traceCertificate over Q(parameters). The context is specialised at the first good point a0 (paramGoodSpecialization: the same curve degree, squarefree profile and genus, the branch-free denominator and E of the same degree, the residue polynomial R(a0, Z) squarefree of the same degree with no zero root) and traceCertificate runs on the specialisation over Q. Its certificate holds over C = Q(a)-bar. A Q-linear functional lambda0 on the span V0 of the specialised residues gives lambda = lambda0 o s on the span V of the residues, s: V -> V0 the specialisation of the residues (a well-defined Q-linear map: R(a0, Z) squarefree of full degree, so s is a bijection of the roots, and every Q-linear relation among them specialises). The divisor D = Sum lambda(alpha_i) P_i specialises to D0 = Sum lambda0(alpha_i0) P_i0, and specialisation of the smooth model is injective on torsion (Lemma E4.4). So D0 of infinite order makes D of infinite order, and the integral is not elementary. No good point among the candidates gives no verdict.";
(* The cost of the certificate at a good point depends on the point: the good
   primes of the specialised curve (1/((x - b) (x^5 + 1)^(1/4)): 15 s at
   b = 8/5, primes 53 and 59; 0.35 s at b = 3, primes 3 and 19).  Every good
   point gives a proof, so up to tragerOption["TraceSpecializationPoints"]
   good points are first tried under a CPU budget each
   (tragerOption["TraceSpecializationBudget"]); when every one runs out, the
   first is run without one, as before.  A run that ends without a verdict
   ends the certificate (no verdict), as before. *)
tragerOption["TraceSpecializationPoints"] = 4;
tragerOption["TraceSpecializationBudget"] = 1.5;

paramTraceCertificate[ctx_Association] := Module[
  {c = Join[ctx, <|"F" -> baseField[], "residues" -> {}|>], spec = <|"res" -> {}, "ref" -> None|>, s, g = $Failed, r,
   goods = {}, run},
  Do[
    s = paramSpecializationPoint[tragerParams, try];
    g = paramGoodSpecialization[c, spec, s];
    paramPointNote["trace certificate (paramTraceCertificate)", s, If[g === $Failed, paramGoodWhy, "good"]];
    If[g =!= $Failed, AppendTo[goods, {s, g}];
      If[Length[goods] >= Max[1, tragerOption["TraceSpecializationPoints"]], Break[]]],
    {try, 1, tragerOption["SpecializationTries"]}];
  If[goods === {}, Return[Null]];
  run[gg_] := catchTrager[Block[{tragerParams = {}}, traceCertificate[KeyDrop[gg[[1]], {"residues"}]]]];
  r = $Aborted;
  If[Length[goods] > 1,
    Do[
      r = Quiet[Internal`CPUTimeConstrained[run[sg[[2]]], tragerOption["TraceSpecializationBudget"], $Aborted]];
      If[r =!= $Aborted, s = sg[[1]]; Break[]],
      {sg, goods}]];
  If[r === $Aborted, s = goods[[1, 1]]; r = run[goods[[1, 2]]]];
  Which[
    tragerFailQ[r] && r[[1]] === "NonElementary",
      throwNonElementary["at the good specialisation " <> ToString[s, InputForm] <> " of the parameters: " <> r[[2]], certificateRelayInfo[r, r[[3]]]],
    tragerFailQ[r] && r[[1]] === "Internal", Throw[r, "TragerFail"],
    True, Null]];

traceCertificateAt::usage = "traceCertificateAt[ctx, q, qs] is one step of traceCertificate: gamma a root of q (rational, or the generator of Q[t]/(q)), and the factors f_k of every q' in qs over Q(gamma). For each g = gamma^j (j = 0 .. deg q - 1) the functional lambda_g(alpha) = Tr(alpha g) is constant on the roots of f_k, lambda_k = Tr_{Q(gamma)/Q}(g s_k)/(deg q deg f_k) (s_k the root sum of f_k: the mean of the conjugates of alpha g, Tr_{K/Q} up to a common factor); g ranges over a basis of Q(gamma) because one power can vanish identically (power sums of R that are zero). Each nonzero lambda, up to proportionality, is scaled to integers and its divisor Sum_k lambda_k Delta(f_k) tested for torsion over Q(gamma).";
traceCertificateAt[ctx_Association, q_, qs_List] := Module[
  {Z = ctx["Z"], t = Unique["tg"], K, gamma, n, facs, lams, octx},
  n = Exponent[q, Z];
  If[n === 1,
    K = fieldQ[]; gamma = -Coefficient[q, Z, 0]; facs = qs,
    K = fieldNF[t, q /. Z -> t, None]; gamma = t;
    (* the factors over Q(gamma) by their predicted pattern, each certified *)
    (* irreducible (traceFactorsOverField, Residues.m)                       *)
    facs = traceFactorsOverField[K, gamma, qs, Z, residueSymmetry[ctx["R"], Z]]];
  lams = Table[
    Table[With[{d = Exponent[f, Z]}, kTrace[K, gamma^j (-Coefficient[f, Z, d - 1])]/(n d)], {f, facs}],
    {j, 0, n - 1}];
  (* integral primitive representatives, zero and proportional ones dropped *)
  lams = DeleteDuplicates[Select[
    (With[{v = # LCM @@ (Denominator /@ #)}, v/(GCD @@ v) Sign[First[Select[v, # =!= 0 &]]]] &) /@
      Select[lams, !AllTrue[#, # === 0 &] &], True &]];
  octx = Join[ctx, <|"F" -> K, "residues" -> {}, "refc" -> None, "facs" -> facs|>];
  Do[traceDivisorTest[octx, <|"facs" -> facs, "Z" -> Z, "b" -> b, "ref" -> None|>, n], {b, lams}]];

traceDivisorTest::usage = "traceDivisorTest[octx, spec, n] tests the divisor spec of a trace functional for torsion over the field octx[\"F\"] (degree n): a NonElementary certificate when its orders modulo two good primes disagree (torsionOrderSpec) or its only possible order N is refuted at a further good prime (torsionScreen); Null without a verdict otherwise. An internal error is passed on.";
traceDivisorTest[octx_Association, spec_Association, n_Integer] := Module[{r},
  r = catchTrager[Module[{Nn = torsionOrderSpec[octx, spec]}, {Nn, torsionScreen[octx, spec, Nn]}]];
  Which[
    tragerFailQ[r] && r[[1]] === "NonElementary",
      throwNonElementary["a trace functional of the residues gives a divisor of infinite order over Q(gamma), deg " <>
        ToString[n] <> " (" <> r[[2]] <> ")", r[[3]]],
    tragerFailQ[r] && r[[1]] === "Internal", Throw[r, "TragerFail"],
    tragerFailQ[r], Null,                 (* a decline: no verdict, carry on *)
    r[[2]] === False,
      throwNonElementary["a trace functional of the residues gives a divisor of infinite order over Q(gamma), deg " <>
        ToString[n] <> ": its only possible order " <> ToString[r[[1]]] <> " is refuted at a further good prime"],
    True, Null]];

tragerBasisLogPart::usage = "tragerBasisLogPart[ctx, r, Y] is the Q-basis construction (TragerLogTerms.m, tragerLogTerms) over the field of all residues, verified exactly; a nonzero holomorphic difference proves non-elementarity.";
tragerBasisLogPart[ctx_Association, r_List, Y_Symbol] := Module[{B = ctx["B"], full, logs},
  tragerNoteRoute["QBasis"];
  full = Join[ctx, componentResidues[ctx["N"], ctx["E"], B["m"], B["G"], B["x"]]];
  tragerVerbose[1, "Q-basis construction over the field of all residues", "field" -> {full["F"]["Type"], Lookup[full["F"], "theta", None]},
    "residues" -> full["residues"], "Q-basis" -> full["basis"], "coordinates" -> full["coeffs"]];
  logs = tragerLogTerms[full];
  With[{res = logSumResidual[full["F"], B, r, logs]},
    If[!afZeroQ[full["F"], res],
      assertHolomorphic[full["F"], B, res, "QBasis"];
      throwNonElementary["the remainder minus the logarithmic part is a nonzero holomorphic differential"]]];
  tragerVerbose[1, "verification: r - Sum c du/u = 0 exactly (logSumResidual)", "log terms" -> Length[logs]];
  tragerLogExpressions[full["F"], B, logs, Y]];

tragerOrbitLogPart::usage = "tragerOrbitLogPart[ctx, r, Y] is the per-orbit construction (tragerOrbitLogTerms), verified exactly, or $Failed when an orbit divisor is not torsion (not a certificate).";
tragerOrbitLogPart[ctx_Association, r_List, Y_Symbol] := Module[{orb = (tragerOrbitLogTerms[ctx]), res, msym, orbSym = False},
  (* the plain orbit divisor Delta(gamma) - kappa P absorbs the residue
     relations of a prime symmetry (msym = p: its symmetrisation is p times it
     up to a principal divisor, since Sum_zeta Delta(zeta gamma) is a sum of
     whole fibres); for a composite msym (Y^4 = G: residues gamma, I gamma,
     -gamma, -I gamma) the symmetrised divisor is tried as well *)
  If[orb === $Failed && TrueQ[tragerOption["SymmetrisedOrbits"]] && tragerParams === {},
    msym = residueSymmetry[ctx["R"], ctx["Z"]];
    If[msym > 1 && !PrimeQ[msym], orb = tragerOrbitLogTerms[ctx, True]; orbSym = True]];
  If[orb === $Failed, Return[$Failed]];
  tragerNoteRoute[If[TrueQ[msym > 1] && !PrimeQ[msym] && orbSym, "SymmetrisedOrbit", "Orbit"]];
  (* over Q(parameters) the exact residual is rational-function arithmetic in
     the parameters (25 of 34 s on 1/((x^4 + b)^2 (x^4 + a)^(1/4))).  A zero
     residual is first read at two specialisations (paramResidualZeroQ): the
     logarithmic part is then taken, and the ANSWER is proved by the final
     exact check (antiderivativeQ); if that check fails, TragerIntegrate runs
     again with the exact residual (tragerSpecResidualOff).  A nonzero or
     undecided specialised residual takes the exact route, so every
     certificate is the exact residual's, as before
     (tragerOption["SpecializedResidual"]) *)
  If[tragerParams =!= {} && TrueQ[tragerOption["SpecializedResidual"]] && !TrueQ[tragerSpecResidualOff] &&
     paramResidualZeroQ[ctx, r, orb],
    tragerSpecResidualUsed = True;
    tragerNoteRoute["SpecializedResidual"];
    Return[kauersLogExpressions[ctx, orb, Y], Module]];
  res = kauersResidual[ctx, r, orb];
  (* over Q with a Root object among the constants, rc (Together over the
     extension) does not reduce the Root's powers by its minimal polynomial: a
     zero residual can read as nonzero.  The exact zero test in the number
     field constNF[] decides then (rc there reduces modulo mu and rationalises
     the denominator: zero, and only zero, maps to 0) *)
  If[!afZeroQ[baseField[], res] && baseField[]["Type"] === "Q" && qConstDataQ[res] && !FreeQ[res, _Root] &&
     afZeroQ[constNF[], res],
    res = afZero[ctx["B"]]];
  If[!afZeroQ[baseField[], res],
    (* a nonzero residual certifies only when its zero test is exact over K0:
       every algebraic constant a power of ONE rational base (1, b^(1/n), ...
       are then linearly independent over Q(x) and rc's normal form decides),
       no Root object.  A Root next to the radical it equals (Root[-16 + #^3 &,
       1] beside 2^(1/3)) read as nonzero and gave a FALSE "not elementary"
       for G-perf-4; otherwise no certificate ($Failed: the Q-basis route) *)
    If[!residualCanonicalQ[res], Return[$Failed, Module]];
    assertHolomorphic[baseField[], ctx["B"], res, "orbit"];
    throwNonElementary["the remainder minus the logarithmic part is a nonzero holomorphic differential"]];
  tragerVerbose[1, "verification: r - Sum (orbit log terms) = 0 exactly (kauersResidual)", "orbits" -> Length[orb]];
  kauersLogExpressions[ctx, orb, Y]];

paramResidualZeroQ::usage = "paramResidualZeroQ[ctx, r, logs] is True when the residual r - Sum (log terms) (kauersResidual) vanishes at two specialisations of the parameters where the data stay good: the curve keeps its degree and squarefree decomposition, every residue factor keeps its degree and stays irreducible and squarefree over Q, and no denominator vanishes. A zero residual over Q(params) specialises to zero; a nonzero one vanishes only on a proper subvariety, so two points are a probabilistic zero test -- used only to take an answer, which the final exact check then proves (tragerOrbitLogPart). False otherwise (the exact residual decides).";
paramResidualZeroQ[ctx_Association, r_List, logs_List] := Module[{hits = 0, v},
  Do[
    v = paramResidualAt[ctx, r, logs, paramSpecializationPoint[tragerParams, 17 try + 5]];
    If[v === False, Return[False, Module]];
    If[v === True, hits++];
    If[hits >= 2, Return[True, Module]],
    {try, 1, 16}];
  False];

paramResidualAt::usage = "paramResidualAt[ctx, r, logs, sigma] is True or False as the residual of the log terms logs vanishes at the specialisation sigma of the parameters, or None when sigma is not good for the data (see paramResidualZeroQ).";
paramResidualAt[ctx_Association, r_List, logs_List, sigma_List] := Module[
  {B = ctx["B"], Z = ctx["Z"], x, c0, r0, l0, G0, v},
  x = B["x"];
  c0 = ctx /. sigma; r0 = Together /@ (r /. sigma); l0 = logs /. sigma;
  If[!FreeQ[{c0["B"], r0, l0}, ComplexInfinity | Indeterminate | DirectedInfinity], Return[None, Module]];
  G0 = Together[c0["B"]["G"]];
  If[Exponent[G0, x] =!= Exponent[B["G"], x] ||
     paramSquarefreeProfile[Numerator[G0], x] =!= paramSquarefreeProfile[Numerator[Together[B["G"]]], x], Return[None, Module]];
  Do[With[{q = Together[l0[[i, 1]]], q1 = logs[[i, 1]]},
      If[Exponent[Numerator[q], Z] =!= Exponent[Numerator[Together[q1]], Z] ||
         Length[Select[FactorList[Numerator[q]], !FreeQ[#[[1]], Z] &]] =!= 1 ||
         Select[FactorList[Numerator[q]], !FreeQ[#[[1]], Z] &][[1, 2]] =!= 1 ||
         Together[l0[[i, 2]]] === 0, Return[None, Module]]],
    {i, Length[l0]}];
  v = Quiet[Check[catchTrager[Block[{tragerParams = {}}, afZeroQ[baseField[], kauersResidual[c0, r0, l0]]]], $Failed]];
  Which[v === True, True, v === False, False, True, None]];

tragerSpecResidualUsed::usage = "tragerSpecResidualUsed is True once tragerOrbitLogPart has taken a logarithmic part on the specialised residual (paramResidualZeroQ) during the current TragerIntegrate; tragerSpecResidualOff (True) makes it take the exact residual (the rerun after a failed final check).";
tragerSpecResidualUsed = False;
tragerSpecResidualOff = False;
tragerOption["SpecializedResidual"] = True;

residualCanonicalQ::usage = "residualCanonicalQ[e] is True when e is built only from field elements whose zero test by rc over the base field is exact -- a WHITELIST (theory note E4.4e): heads List, Plus, Times, Power, Rational, Complex; no System` symbol but I (so no Pi, E, Log, Abs, Root, AlgebraicNumber); every exponent rational; every radical (non-integer exponent) of a rational base, and of only ONE such base (1, b^(1/n), ... are then linearly independent over Q(params)(x)). Anything else -- Sqrt[a^2 + 1], Log[a], E^a, a Root beside the radical it equals -- blocks the certificate.";
residualCanonicalQ[e_] :=
  FreeQ[e, h_[___] /; !MemberQ[{List, Plus, Times, Power, Rational, Complex}, h]] &&
  FreeQ[e, s_Symbol /; Context[s] === "System`" &&
    !MemberQ[{List, Plus, Times, Power, Rational, Complex, I}, s]] &&
  FreeQ[e, Power[_, p_] /; !(IntegerQ[p] || Head[p] === Rational)] &&
  FreeQ[e, Power[b_, _Rational] /; !rationalNumberQ[b]] &&
  Length[DeleteDuplicates[Cases[e, Power[b_, _Rational] /; rationalNumberQ[b] :> b, {0, Infinity}]]] <= 1;

kauersLogPart::usage = "kauersLogPart[ctx, r, Y] is the logarithmic part of the remainder r by Kauers' heuristic, verified exactly, as log-term expressions in x and Y; a Decline when the heuristic does not close.";
kauersLogPart[ctx_Association, r_List, Y_Symbol] := Module[{logs = kauersLogTerms[ctx], res, c = ctx, out = {}, round = 1},
  tragerVerbose[1, "verification of Kauers' candidate (kauersResidual)"];
  res = kauersResidual[c, r, logs];
  out = kauersLogExpressions[c, logs, Y];
  (* Kauers' remedy ([K] Example 9): the heuristic run again on the residual,
     a remainder of the same shape (N2/E2) Y dx with squarefree E2 and regular
     at infinity, up to tragerOption["KauersRounds"] rounds *)
  While[!afZeroQ[baseField[], res] && round < tragerOption["KauersRounds"],
    round++;
    Module[{B = c["B"], cr2, w = c["B"]["x"], rp, logs2},
      If[!AllTrue[Delete[res, 2], afZeroQ[baseField[], {#}] &] || !regularAtInfinityQ[baseField[], B, res],
        throwDecline["Kauers' heuristic: logarithmic part incomplete"]];
      cr2 = tragerTogether[res[[2]]];
      If[Exponent[PolynomialGCD[Denominator[cr2], D[Denominator[cr2], w]], w] > 0,
        throwDecline["Kauers' heuristic: logarithmic part incomplete"]];
      rp = componentResiduePolynomial[Numerator[cr2], Denominator[cr2], B["m"], B["G"], w];
      If[rp["R"] === 1, throwDecline["Kauers' heuristic: logarithmic part incomplete"]];
      c = Join[c, rp, <|"N" -> Numerator[cr2], "E" -> Denominator[cr2], "Ep" -> Expand[D[Denominator[cr2], w]]|>];
      logs2 = kauersLogTerms[c];
      res = kauersResidual[c, res, logs2];
      out = Join[out, kauersLogExpressions[c, logs2, Y]]]];
  If[!afZeroQ[baseField[], res],
    throwDecline["Kauers' heuristic: logarithmic part incomplete"]];
  out];
tragerOption["KauersRounds"] = 2;

kauersOrTragerLogPart::usage = "kauersOrTragerLogPart[ctx, r, Y] is the logarithmic part of the remainder r for Method -> \"TragerKauers\": Kauers' heuristic (kauersLogPart) within tragerOption[\"KauersBudget\"] CPU seconds, and Trager's construction (tragerLogPart: the torsion order N of each residue divisor and a generator of N delta) for the component when the heuristic declines or runs out of time.  Both are verified exactly, so the method answers every elementary integral Trager answers.";
(* Adversarial S3: the heuristic declined all 27 torsion-order 4..9 cases of  *)
(* the review (no power of its affine residue ideal was found principal), and *)
(* ran past 40 s on random genus-1/2 cases Trager answers in 0.4 s (lex        *)
(* Groebner bases of J^k, the products of all pairs of generators at each k). *)
(* Trager's construction multiplies the divisor by its torsion order N, read  *)
(* modulo two good primes, and tests N delta directly.                        *)
tragerOption["KauersBudget"] = 4;
kauersOrTragerLogPart[ctx_Association, r_List, Y_Symbol] := Module[{k},
  k = catchTrager[Internal`CPUTimeConstrained[kauersLogPart[ctx, r, Y], tragerOption["KauersBudget"],
        tragerFail["Decline", "Kauers' heuristic: past tragerOption[\"KauersBudget\"]", <||>]]];
  If[!tragerRetryableQ[k],
    If[!tragerFailQ[k], gbNoteEngine[{ctx["B"]["m"], ctx["B"]["G"], ctx["B"]["x"]}, "KauersLex"]];
    Return[If[tragerFailQ[k], Throw[k, "TragerFail"], k], Module]];
  tragerVerbose[1, "Kauers' heuristic gave no answer: Trager's construction for the component", "reason" -> k[[2]]];
  gbNoteEngine[{ctx["B"]["m"], ctx["B"]["G"], ctx["B"]["x"]}, "Trager"];
  tragerLogPart[ctx, r, Y]];

fieldValue::usage = "fieldValue[F, a] is the explicit algebraic number of the element a of F (the generator t replaced by the embedding theta).";
fieldValue[F_Association, a_] := If[F["Type"] === "NF", kc[F, a] /. F["t"] -> F["theta"], a];

tragerLogExpressions::usage = "tragerLogExpressions[F, B, logs, Y] converts the log terms {{c_j, u_j}} (c_j in F, u_j coordinate lists) to {{coef, arg}} with explicit algebraic numbers and arg an expression in x and Y.";
tragerLogExpressions[F_Association, B_Association, logs_List, Y_Symbol] :=
  {fieldValue[F, #[[1]]], Together[fieldValue[F, afToY[B, #[[2]], Y]]]} & /@ logs;

integrateCurve::usage = "integrateCurve[c, x, m, G, method] is integrateComponent extended to the degenerate curve m = 1 (G = 1, a rational component, integrated directly). Returns the same Association.";
integrateCurve[c_, x_Symbol, 1, G_, method_String] :=
  <|"Algebraic" -> rationalIntegral[c G, x], "Logs" -> {}, "Y" -> Unique["Y"]|>;
integrateCurve[c_, x_Symbol, m_Integer, G_, method_String] := integrateComponent[c, x, m, G, method];

rationalIntegral::usage = "rationalIntegral[r, x] is the integral of the rational function r over Q (Integrate, which is exact on rational functions). Under a pinned Method (Integrate`PinnedMethodQ[]) it is Bronstein's rational algorithm alone (Method -> \"BronsteinRational\": Hermite reduction and Lazard-Rioboo-Trager), never the Automatic cascade.";
rationalIntegral[r_, x_Symbol] := Module[{res},
  If[Together[r] === 0, Return[0]];
  res = If[TrueQ[Integrate`PinnedMethodQ[]],
    Integrate[r, x, Method -> "BronsteinRational"],
    Integrate[r, x]];
  If[!FreeQ[res, Integrate], throwInternal["RationalIntegralUnevaluated", <|"r" -> r|>]];
  res];

componentExpression::usage = "componentExpression[res, sub] assembles the integral of one component from its Association: the curve generator res[\"Y\"] is replaced by sub (an expression in the radical symbol), and every logand and the algebraic part are passed through tidy.";
componentExpression[res_Association, sub_, tidy_] := Module[{Y = res["Y"]},
  tidy[res["Algebraic"] /. Y -> sub] +
    Total[If[Length[#] === 3,
        #[[1]] tidyRootSum[#[[2]] /. Y -> sub, tidy],
        #[[1]] Log[tidy[#[[2]] /. Y -> sub]]] & /@ res["Logs"]]];

tidyRootSum::usage = "tidyRootSum[RootSum[q, Function[body]], tidy] applies tidy to every logand inside the (held) body of the RootSum: the slot is replaced by a fresh symbol, the logands are tidied, and the slot is put back.";
tidyRootSum[RootSum[q_, Function[body_]], tidy_] := Module[{s = Unique["s"], nb},
  nb = slotSubstitute[body, s] /. Log[a_] :> Log[tidy[a]];
  With[{b2 = nb /. s -> Slot[1]}, RootSum[q, Function[b2]]]];
tidyRootSum[e_, tidy_] := e;

reduceRadicalPowers::usage = "reduceRadicalPowers[e, yh, n, g] rewrites the rational function e of x and the symbol yh, where yh^n = g, with numerator and denominator reduced modulo yh^n - g (every power of yh below n).";
reduceRadicalPowers[e_, yh_Symbol, n_Integer, g_] := Module[{roots, syms, t, r},
  (* a Root of the residue field is opaque to this rewrite: Together over 217
     copies of a degree-8 Root with 40-digit coefficients took minutes
     ((1 + (1 + I) x^4)^(3/4), G-adv-t3); as a symbol it is a plain rational
     simplification, an identity, and the Root is put back after *)
  roots = DeleteDuplicates[Cases[e, _Root, {0, Infinity}]];
  syms = Table[Unique["Trager`Private`rt"], {Length[roots]}];
  t = Together[e /. Thread[roots -> syms]];
  r = Together[reduceYDegree[Numerator[t], yh, n, g]/reduceYDegree[Denominator[t], yh, n, g]];
  r /. Thread[syms -> roots]];

(* tragerDescent[body]: body, with the memos that only ever hit inside one
   integration (kauersFieldMemo, $goodPrimeInvariants) scoped to the outermost
   entry.  Their keys carry the integration's own scratch symbols (the residue
   variable Z, the field generator t), so no later integration can hit them:
   kept for the session, each grew by an entry per call up to its size cap
   (32, 64) and was then emptied, holding dead fields and their symbols in
   between (~1.6 KB per Integrate[1/(x^4 + 1)^(1/4), x] that never came back).
   A nested entry (Bronstein calling in, a sub-curve) shares the scope; Block
   restores, and so frees, them on every exit path. *)
tragerDescent::usage = "tragerDescent[body] evaluates body as one top-level descent of the package (TragerIntegrate, TragerIntegrateCurve): the memos that only hit inside one descent are cleared when the outermost descent ends; nested calls evaluate body directly.";
SetAttributes[tragerDescent, HoldAll];
tragerDescent[body_] := If[TrueQ[tragerInDescent], tragerVerboseNest["descent", body],
  tragerRouteScope[Block[{tragerInDescent = True, kauersFieldMemo = <||>, $goodPrimeInvariants = <||>, generalBaseMemo = <||>,
    residuePolynomialMemo = <||>, residueDataMemo = <||>}, tragerVerboseNest["descent", body]]]];

(* "AlgebraicPart" -> ap: the setting tragerAlgebraicPart for this call *)
TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String, "AlgebraicPart" -> ap_] :=
  If[MemberQ[{"Trager", "BronsteinLazy"}, ap],
    Block[{tragerAlgebraicPart = ap}, TragerIntegrateCurve[f, {Fxy, y}, x, method]],
    {"failed", "AlgebraicPart must be \"Trager\" or \"BronsteinLazy\", not " <> ToString[ap, InputForm]}];

TragerIntegrateCurve[a_, x_Symbol, m_Integer, G_, method_String : "Trager"] := tragerDescent @ Module[{r},
  tragerVerbose[1, "TragerIntegrateCurve", "{c(x), m, G}: c Y dx on Y^m = G" -> {a, m, G}, "method" -> method];
  r = catchTrager[integrateComponent[a, x, m, G, method]];
  (* the curve generator, a symbol of this session (Y16), as the fixed public
     symbol Trager`Y *)
  Which[tragerFailQ[r], failToList[r],
    AssociationQ[r] && MatchQ[Lookup[r, "Y", None], _Symbol?(# =!= None &)], r /. r["Y"] -> Trager`Y,
    True, r]];

(* The integrand's own logarithms (R6-B05, R6-B06).  A logarithmic          *)
(* integrand on a curve is often Sum c_i dlog(g_i) for factors g_i of its own *)
(* numerator and denominator: dlog(u) = (u_x F_y - u_y F_x)/(u F_y) has u in    *)
(* its denominator.  The engine finds the same answer from the residue        *)
(* divisors, but through generators of the basis divisors -- 147.8 s and 5038 *)
(* leaves for 5/4 dlog(x + y) - dlog(y) on y^4 + y^3 + (x - Sqrt[2])^2 (x^3 + 1), *)
(* 283 leaves for dlog(y), whose answer is Log[y].  curveOwnLogand first       *)
(* solves f = Sum c_i dlog(g_i) for constants c_i, g_i the irreducible       *)
(* factors (over the constants of f and F) of the numerator and denominator   *)
(* of f, y, and the factors of F's coefficients in y.  The support is found  *)
(* numerically (least squares at the points of the curve over four x0, all   *)
(* branches; a residual not zero ends the attempt in milliseconds), then the *)
(* numerator of Sum c_i dlog(g_i) - f, linear in the c_i, reduced modulo F,   *)
(* has every coefficient zero -- a linear system, exact.  Its solution is verified *)
(* (curveAntiderivativeQ) and presented as the engine's answers are; None     *)
(* (no solution, a factor beyond the bound) leaves f to the engine as before.  *)
tragerOption["CurveOwnLogand"] = True;

curveOwnLogandTried::usage = "curveOwnLogandTried is True below the outermost TragerIntegrateCurve on a plane curve, where curveOwnLogand has been tried (Block-scoped).";
curveOwnLogandTried = False;

TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    TrueQ[tragerOption["CurveOwnLogand"]] && !TrueQ[curveOwnLogandTried] && tragerParams === {} &&
    PolynomialQ[Fxy, {x, y}] :=
  Block[{curveOwnLogandTried = True},
    With[{r = Quiet[Internal`CPUTimeConstrained[curveOwnLogand[f, Fxy, y, x], 3 tragerOption["RealFormTime"], None]]},
      If[r === None || !FreeQ[r, $Aborted], TragerIntegrateCurve[f, {Fxy, y}, x, method],
        tragerVerbose[1, "curve: the integrand's own logarithms (curveOwnLogand)", "answer" -> r];
        r]]];

curveOwnLogand::usage = "curveOwnLogand[f, Fxy, y, x] is Sum c_i Log[g_i], an antiderivative of f on the curve Fxy = 0 verified exactly (curveAntiderivativeQ), with constants c_i and g_i the irreducible factors (over the constants of f and Fxy) of the numerator and denominator of f, y, and the factors of the coefficients of Fxy in y, when the linear system for the c_i has a solution (its support chosen numerically: least squares at the points of the curve, candidates dropped while the residual stays zero); None otherwise (an integrand that is not rational on the curve, a reducible curve, more than 16 candidates, a nonzero residual, no exact solution).";
curveOwnLogand[f_, Fxy_, y_Symbol, x_Symbol] := Catch[Module[
  {ext, fl, ft, gs, fgs, cs, dl, Fx, Fy, num, rem, eqs, sol, ans},
  If[!curveRationalFunctionQ[f, x, y] || Exponent[Fxy, y] < 2 || FreeQ[f, x | y], Throw[None, "col"]];
  With[{cf = curveFactorsOverConstants[Fxy, y]}, If[Length[cf] =!= 1 || cf[[1, 2]] =!= 1, Throw[None, "col"]]];
  ext = DeleteDuplicates[Join[If[FreeQ[{f, Fxy}, _Complex], {}, {I}],
    Cases[{f, Fxy}, (Power[b_, _Rational] /; NumericQ[b]) | _Root | _AlgebraicNumber, Infinity]]];
  fl[p_] := Quiet[If[ext === {}, FactorList[p], FactorList[p, Extension -> ext]]];
  ft = Together[f];
  fgs = Expand /@ Join[First /@ fl[Numerator[ft]], First /@ fl[Denominator[ft]]];
  gs = Join[fgs, {y},
    Join @@ (First /@ fl[#] & /@ CoefficientList[Expand[Fxy], y])];
  gs = DeleteDuplicates[Select[Expand /@ gs, !FreeQ[#, x | y] &], Together[#1/#2] === -1 || #1 === #2 &];
  (* a factor that vanishes on the curve has no logarithm there *)
  gs = Select[gs, Together[PolynomialRemainder[#, Fxy, y]] =!= 0 &];
  If[gs === {} || Length[gs] > 16, Throw[None, "col"]];
  Fx = D[Fxy, x]; Fy = D[Fxy, y];
  dl = Together[(D[#, x] Fy - D[#, y] Fx)/(# Fy)] & /@ gs;
  (* the support, numerically: f and the dlog(g_i) at every point (x0, y0) of
     the curve over a few x0 (all branches), least squares; a residual that is
     not zero ends here, before any exact algebra.  Candidates are then dropped
     one at a time while the residual stays zero -- the relations of the curve
     (y^2 = (x - I)^2 (x^3 + 1) relates dlog(y) to the factors of x) leave a
     choice: those that are not factors of f first, then the largest *)
  Module[{pts, M, b, res, keep, order},
    pts = Join @@ Table[{x0, #} & /@ (y /. Quiet[NSolve[(Fxy /. x -> x0) == 0, y]]),
      {x0, {7/11 + I/5, -13/17 + 2 I/3, 9/5 - I/7, -2/9 - 5 I/4}}];
    M = Quiet[N[Table[(# /. {x -> pt[[1]], y -> pt[[2]]}) & /@ dl, {pt, pts}]]];
    b = Quiet[N[Table[ft /. {x -> pt[[1]], y -> pt[[2]]}, {pt, pts}]]];
    If[!MatrixQ[M, NumericQ] || !VectorQ[b, NumericQ] || Length[pts] < Length[gs] + 2, Throw[None, "col"]];
    res[k_] := With[{c = Quiet[LeastSquares[M[[All, k]], b]]},
      If[VectorQ[c, NumericQ] && Norm[M[[All, k]].c - b] <= 10^-8 (1 + Norm[b]), c, None]];
    keep = Range[Length[gs]];
    If[res[keep] === None, Throw[None, "col"]];
    order = SortBy[keep, {If[MemberQ[fgs, gs[[#]]], 1, 0], -LeafCount[gs[[#]]]} &];
    Do[If[Length[keep] > 1 && res[DeleteCases[keep, i]] =!= None, keep = DeleteCases[keep, i]], {i, order}];
    gs = gs[[keep]]; dl = dl[[keep]]];
  cs = Table[Unique["Trager`Private`colc"], {Length[gs]}];
  num = Expand[Numerator[Together[cs.dl - ft]]];
  rem = Together[PolynomialRemainder[num, Fxy, y]];
  eqs = DeleteCases[Flatten[{CoefficientList[Expand[Numerator[rem]], {x, y}]}], 0];
  If[eqs === {}, Throw[None, "col"]];
  sol = Quiet[Solve[Thread[eqs == 0], cs]];
  If[!MatchQ[sol, {{__Rule}, ___}], Throw[None, "col"]];
  ans = (cs /. First[sol]) /. Thread[cs -> 0];
  If[!FreeQ[ans, x | y], Throw[None, "col"]];
  (* each coefficient in its smallest exact form *)
  ans = Function[c, If[c === 0, 0, First[SortBy[DeleteDuplicates[Join[{Together[c]},
      If[NumericQ[c] && !AtomQ[c] && !rationalNumberQ[c], {rootConstantRadical[c]}, {}]]], LeafCount]]]] /@ ans;
  ans = Total[MapThread[If[#1 === 0, 0, #1 Log[#2]] &, {ans, gs}]];
  If[ans === 0 || !TrueQ[curveAntiderivativeQ[f, ans, Fxy, y, x]], Throw[None, "col"]];
  presentCurveAnswer[f, ans, Fxy, y, x]], "col"];

(* The curve-level entry for an arbitrary plane curve F(x, y) = 0: the       *)
(* general engine (GeneralPipeline.m) on F itself.  Returns the antiderivative *)
(* in x and y, checked by differentiation on the curve, or a failure list.    *)
(* Gaussian constants in the integrand of a curve over Q: f = fr + I fi with
   fr, fi over Q(x, y).  Complex conjugation is an automorphism of
   Q(i)(x, y)/(F) over the curve (F has rational coefficients), so if f is
   elementary so is its conjugate fr - I fi, hence fr and fi: f is elementary
   exactly when both parts are, and a certificate for either part is one for
   f (the argument of constantSplit, Surface.m) *)
TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    !FreeQ[f, _Complex] && FreeQ[Fxy, _Complex] && FreeQ[f, _Real] && FreeQ[f, Complex[_Real, _] | Complex[_, _Real]] &&
    (* conjugation fixes the curve only when its coefficients are real: a
       curve over Q (a curve with (-2)^(1/3) has no Complex head and is not) *)
    curveOverQQ[Fxy, x, y] :=
  tragerDescent @ Module[{parts, rs},
    parts = gaussianParts[f];
    (* the split itself is the one fact the verdicts and the answer rest on:
       f = fr + I fi as rational functions of x and y, checked exactly *)
    If[Together[parts[[1]] + I parts[[2]] - f] =!= 0, Return[{"failed", "internal: gaussianSplit"}, Module]];
    rs = Table[If[pc === 0, 0, TragerIntegrateCurve[pc, {Fxy, y}, x, method]], {pc, parts}];
    (* each part's answer is verified, or proved by its own route
       (curveAnswerProved), by the call that returns it: d/dx rs_1 = fr and
       d/dx rs_2 = fi on the curve, so d/dx (rs_1 + I rs_2) = f by linearity.
       No second check: curveAntiderivativeQ cannot read every proved answer
       (one carrying Sqrt[y^2/(1 + x^2)], a square root of a function constant
       on y^4 + (x^2 + 1)^2, failed it: internal gaussianSplitVerification,
       R6-B03) *)
    Which[
      MemberQ[rs, {"not elementary", _}],
        With[{k = If[MatchQ[rs[[1]], {"not elementary", _}], 1, 2]},
          {"not elementary", If[k === 1, "real", "imaginary"] <> " part over Q: " <> rs[[k, 2]]}],
      AnyTrue[rs, ListQ], First[Select[rs, ListQ]],
      True, rs[[1]] + I rs[[2]]]];

curveRationalFunctionQ::usage = "curveRationalFunctionQ[f, x, y] is True when f is a rational function of x and y over the constants (radicals, I, Root objects: not yet declared as a constant field), the shape check of TragerIntegrateCurve: every subexpression involving x or y is built by Plus, Times and integer powers.";
curveRationalFunctionQ[f_, x_Symbol, y_Symbol] := FreeQ[f,
  (Power[b_, e_] /; !FreeQ[b, x | y] && !IntegerQ[e]) |
  (h_[args___] /; !MemberQ[{Plus, Times, Power}, h] && !FreeQ[{args}, x | y])];

gaussianParts::usage = "gaussianParts[f] is {fr, fi}: the rational function f with Gaussian-rational coefficients written as fr + I fi, fr and fi with rational coefficients (numerator and denominator reduced modulo i^2 + 1, the denominator made real by its conjugate).";
gaussianParts[f_] := Module[{ii = Unique["ii"], g, num, den, n0, n1, d0, d1, nr, dr},
  g = Together[f /. Complex[a_, b_] :> a + b ii];
  num = PolynomialRemainder[Expand[Numerator[g]], ii^2 + 1, ii];
  den = PolynomialRemainder[Expand[Denominator[g]], ii^2 + 1, ii];
  {n0, n1} = {Coefficient[num, ii, 0], Coefficient[num, ii, 1]};
  {d0, d1} = {Coefficient[den, ii, 0], Coefficient[den, ii, 1]};
  dr = Expand[d0^2 + d1^2];
  {Together[Expand[n0 d0 + n1 d1]/dr], Together[Expand[n1 d0 - n0 d1]/dr]}];

curveOverQQ::usage = "curveOverQQ[Fxy, x, y] is True when the polynomial Fxy has rational coefficients in x and y.";
curveOverQQ[Fxy_, x_Symbol, y_Symbol] := PolynomialQ[Fxy, {x, y}] &&
  AllTrue[Flatten[{CoefficientList[Expand[Fxy], {x, y}]}], rationalNumberQ];

(* the shape of the curve, checked once at the outermost entry (C16).  F of
   degree 1 in y is no algebraic curve: y = -F_0/F_1 is a rational function of
   x and the integrand is rational, integrated as such (rationalIntegral) and
   verified on the curve.  A reducible F (over Q, or over the field of the
   constants of F) is no curve the method takes: its function "field" is a
   product of fields and an integrand is a function on each component apart --
   said so plainly instead of the integral basis declining ("integralBasis").
   A curve irreducible over Q that splits over a larger field is not this
   case: the constant-field route takes it ([T] Ch 3) *)
curveLinearIntegrate::usage = "curveLinearIntegrate[f, Fxy, y, x] integrates f(x, y) dx on a curve Fxy of degree 1 in y (no algebraic curve: y = -F_0/F_1 is a rational function of x over the constants): the rational integral of f(x, -F_0/F_1), verified on the curve by curveAntiderivativeQ; a failure list otherwise.";
curveLinearIntegrate[f_, Fxy_, y_Symbol, x_Symbol] :=
  Module[{ry = Together[-Coefficient[Fxy, y, 0]/Coefficient[Fxy, y, 1]], g, r},
    g = Together[f /. y -> ry];
    r = catchTrager[If[!FreeQ[g, y], throwDecline["outside Trager's class: the integrand is not a function of x and " <> ToString[y], <|"outside" -> "plain"|>]];
      rationalIntegral[g, x]];
    Which[
      tragerFailQ[r], failToList[r],
      curveAntiderivativeQ[f, r, Fxy, y, x], r,
      True, failToList[tragerFail["Internal", "linearCurveVerification", <||>]]]];

tragerCurveShapeChecked::usage = "tragerCurveShapeChecked is True while TragerIntegrateCurve runs below its outermost entry, where the shape of the curve (degree in y, reducibility) has been checked.";
tragerCurveShapeChecked = False;

curveFactorsOverConstants::usage = "curveFactorsOverConstants[Fxy, y] is the list {{F_k, e_k}, ...} of the factors of Fxy that involve y, over Q when Fxy has rational coefficients, over Q(constants of Fxy) otherwise (FactorList with Extension -> its radical, Root and AlgebraicNumber constants and I).";
curveFactorsOverConstants[Fxy_, y_Symbol] := Module[{ext},
  ext = DeleteDuplicates[Join[If[FreeQ[Fxy, _Complex], {}, {I}],
    Cases[{Fxy}, (Power[b_, _Rational] /; NumericQ[b]) | _Root | _AlgebraicNumber, Infinity]]];
  Select[Quiet[If[ext === {}, FactorList[Fxy], FactorList[Fxy, Extension -> ext]]], !FreeQ[#[[1]], y] &]];

TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    !TrueQ[tragerCurveShapeChecked] && PolynomialQ[Fxy, {x, y}] := Module[{n = Exponent[Fxy, y], facs},
  Which[
    (* the integrand must be a function on the curve: rational in x and y over
       the constants.  A radical of x beside y ((1 + x^3)^(3/2) on
       y^2 = x^3 + 1) reached the engine as an opaque coefficient and gave a
       FALSE "not elementary" (found by the holomorphy assertion of R4
       hardening item 1) *)
    (* an approximate number: the engine's exact arithmetic on it fails
       (generalResidueResultantZero) or never terminates -- a double pole with
       an inexact coefficient never cancels in lazy Hermite reduction (R6-A01);
       TragerIntegrate declines it the same way (Validate.m) *)
    !FreeQ[{f, Fxy}, _Real | Complex[_Real, _] | Complex[_, _Real]],
      failToList[tragerFail["Decline", "approximate number in the integrand or the curve", <|"outside" -> "plain"|>]],
    !curveRationalFunctionQ[f, x, y],
      failToList[tragerFail["Decline", "outside Trager's class: the integrand is not a rational function of " <>
        ToString[x] <> " and " <> ToString[y] <> " (write every radical of " <> ToString[x] <> " in " <> ToString[y] <> ")",
        <|"outside" -> "plain"|>]],
    n === 0,
      failToList[tragerFail["Decline", "outside Trager's class: the curve equation does not involve " <> ToString[y], <|"outside" -> "plain"|>]],
    n === 1, curveLinearIntegrate[f, Fxy, y, x],
    facs = curveFactorsOverConstants[Expand[Fxy], y];
    Length[facs] > 1 || (Length[facs] === 1 && facs[[1, 2]] > 1),
      failToList[tragerFail["Decline", "outside Trager's class: the curve " <> ToString[Fxy, InputForm] <>
        " = 0 is reducible, " <> ToString[Times @@ (Power @@@ facs), InputForm] <>
        " up to a constant; an integrand on one of its components is integrated on that factor", <|"outside" -> "plain"|>]],
    True,
      Block[{tragerCurveShapeChecked = True}, TragerIntegrateCurve[f, {Fxy, y}, x, method]]]];

(* algebraic constants in the curve itself (y^2 - x^3 + Sqrt[2], y^3 - I x^3 - 1),
   or in the integrand (1/((x - Sqrt[2]) y) on y^3 = x^3 + 2): the constant field is
   declared as TragerIntegrate declares it -- radicals of rationals
   (tragerAlgConstants) and I (tragerConstantI) -- so the general engine runs
   over constNF[] (integrateGeneralCurve); without it the curve reached the
   integral basis over Q with constants in it (decline integralBasis).
   tragerOption["CurveConstants"] -> False restores the decline.  Root objects
   and nested radicals in the curve stay outside (TragerIntegrate takes them
   in the integrand, the curve being a radical) *)
TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    TrueQ[tragerOption["CurveConstants"]] && !TrueQ[tragerCurveConstantsDeclared] &&
    tragerAlgConstants === {} && !TrueQ[tragerConstantI] && tragerParams === {} &&
    FreeQ[{f, Fxy}, _Real | Complex[_Real, _] | Complex[_, _Real]] &&
    PolynomialQ[Fxy, {x, y}] && (tragerConstantsOf[{f, Fxy}] =!= {} || !FreeQ[Fxy, _Complex]) &&
    (* the Gaussian split takes I over a curve over Q first *)
    !(!FreeQ[f, _Complex] && FreeQ[Fxy, _Complex] && curveOverQQ[Fxy, x, y]) &&
    FreeQ[{f, Fxy} /. {Power[_?rationalNumberQ, _Rational] -> 1, _Complex -> 1}, Power[_, _Rational] | _Root | _AlgebraicNumber] &&
    AllTrue[Flatten[{CoefficientList[Expand[Fxy], {x, y}]}], NumericQ] :=
  (* a constant factor the curve does not carry first (R5-A04: 18^(1/4) would
     otherwise join the constant field and split the curve over it) *)
  With[{cg = If[TrueQ[tragerOption["CurveConstantFactor"]], curveConstantFactor[f, x, y, Fxy], {1, f}]},
    If[cg[[1]] =!= 1,
      With[{r = TragerIntegrateCurve[cg[[2]], {Fxy, y}, x, method]}, If[ListQ[r], r, cg[[1]] r]],
      Block[{tragerCurveConstantsDeclared = True,
             tragerAlgConstants = tragerConstantsOf[{f, Fxy}], tragerConstantI = !FreeQ[{f, Fxy}, _Complex]},
        TragerIntegrateCurve[f, {Fxy, y}, x, method]]]];

(* Root objects, nested radicals, AlgebraicNumber in the integrand or the curve:
   the general constant field of TragerIntegrate (prepareConstantField: the
   generators, every constant rewritten in them), then the rule above's
   general-constant analogue *)
TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    TrueQ[tragerOption["CurveConstants"]] && !TrueQ[tragerCurveConstantsDeclared] &&
    tragerAlgConstants === {} && !TrueQ[tragerConstantI] && !TrueQ[tragerGeneralConstants] && tragerParams === {} &&
    FreeQ[{f, Fxy}, _Real | Complex[_Real, _] | Complex[_, _Real]] && PolynomialQ[Fxy, {x, y}] &&
    !FreeQ[{f, Fxy} /. {Power[_?rationalNumberQ, _Rational] -> 1, _Complex -> 1}, Power[_, _Rational] | _Root | _AlgebraicNumber] &&
    AllTrue[Flatten[{CoefficientList[Expand[Fxy], {x, y}]}], algebraicNumberQ[#] || Head[#] === AlgebraicNumber &] :=
  Module[{crr, pc},
    crr = complexRadicalRoots[{f, Fxy}, x];
    pc = catchTrager[prepareConstantField[crr[[1]], x]];
    If[tragerFailQ[pc], Return[failToList[pc], Module]];
    If[!AssociationQ[pc] || pc["gens"] === {},
      Return[Block[{tragerCurveConstantsDeclared = True}, TragerIntegrateCurve[f, {Fxy, y}, x, method]], Module]];
    With[{r = Block[{tragerCurveConstantsDeclared = True, tragerGeneralConstants = True, tragerAlgConstants = pc["gens"],
                     tragerConstantI = !FreeQ[pc["f"], _Complex]},
        TragerIntegrateCurve[pc["f"][[1]], {pc["f"][[2]], y}, x, method]]},
      If[ListQ[r], r, r /. crr[[2]]]]];

(* one parameter beside algebraic constants on a plane curve: the answer lifted
   from the constant points (tragerCurveParamConstantsLift, as
   tragerParamConstantsLift for a radical; TRAGER_ADVERSARIAL_R3 D05 case 9,
   the order-5 Kubert function on X = x - Sqrt[2] y with t = a, which declined
   for want of an integral basis over Q(Sqrt[2])(a)) *)
tragerCurveParamConstantsLift::usage = "tragerCurveParamConstantsLift[f, Fxy, y, x, method] is the antiderivative of f on the curve Fxy = 0, one symbolic parameter beside algebraic constants (radicals of rationals, I), lifted from the points of the parameter over Q(theta) (TragerIntegrateCurve there; logands and algebraic part reduced modulo the curve, normalised, every coordinate reconstructed) and proved by curveAntiderivativeQ; None otherwise.";
tragerCurveParamConstantsLift[f_, Fxy_, y_Symbol, x_Symbol, method_String] := Module[
  {ps = DeleteCases[tragerParamsOf[{f, Fxy}, x], y], p, atoms, n, lcy, atPoint, assemble, verify},
  If[!TrueQ[tragerOption["ParamConstantsLift"]] || Length[ps] =!= 1, Return[None, Module]];
  p = First[ps];
  atoms = DeleteDuplicates[Join[tragerConstantsOf[{f, Fxy}], If[FreeQ[{f, Fxy}, Complex], {}, {I}]]];
  If[atoms === {} || !AllTrue[DeleteCases[atoms, I], radicalOfRationalQ], Return[None, Module]];
  n = Exponent[Fxy, y]; lcy = Coefficient[Fxy, y, n];
  (* the reduction modulo the curve needs a leading coefficient free of x *)
  If[n < 2 || !FreeQ[lcy, x], Return[None, Module]];
  atPoint[v_] := Module[{Fv = Expand[Fxy /. p -> v], fv = f /. p -> v, res, red, terms, logs, alg, groups, data = {}, hit = True},
    If[Exponent[Fv, y] =!= n || Exponent[Fv, x] =!= Exponent[Fxy, x] || (lcy /. p -> v) === 0, Return[None, Module]];
    res = Quiet[Internal`CPUTimeConstrained[Block[{tragerParams = {}, tragerAlgConstants = {}, tragerConstantI = False,
        tragerGeneralConstants = False, tragerCurveConstantsDeclared = False},
        (* logands as the construction writes them (no ArcTanh): the lift reads Logs *)
        Trager`WithTragerOptions[{"CanonicalLogands" -> False}, TragerIntegrateCurve[fv, {Fv, y}, x, method]]], 6, $Aborted]];
    If[ListQ[res] || res === $Aborted || !FreeQ[res, ArcTan | ArcTanh | RootSum | Integrate], Return[None, Module]];
    red = Function[e, With[{t = Together[e]},
      PolynomialRemainder[Expand[Numerator[t]], Fv, y]/PolynomialRemainder[Expand[Denominator[t]], Fv, y]]];
    terms = If[Head[res] === Plus, List @@ res, {res}];
    logs = Cases[terms, c_. Log[u_] /; FreeQ[c, x] && FreeQ[c, y] :> {c, u}];
    alg = Total[Select[terms, FreeQ[#, Log] &]];
    If[Length[logs] + Length[Select[terms, FreeQ[#, Log] &]] =!= Length[terms], Return[None, Module]];
    groups = GroupBy[logs, First -> Last];
    KeyValueMap[Function[{c, us},
      With[{nf = liftNormalForm[red[Times @@ us], {y, x}, atoms, "Log"]},
        If[nf === $Failed, hit = False,
          data = Join[data, ({{"L", c}, #[[1, 1]], #[[1, 2]], #[[1, 3]]} -> #[[2]]) & /@ nf]]]], groups];
    If[!hit, Return[None, Module]];
    If[alg =!= 0,
      With[{nf = liftNormalForm[red[alg], {y, x}, atoms, "D"]},
        If[nf === $Failed, Return[None, Module]];
        data = Join[data, ({"A", #[[1, 1]], #[[1, 2]], #[[1, 3]]} -> #[[2]]) & /@ nf]]];
    Association[data]];
  assemble[rec_] := Module[{tags = DeleteDuplicates[First /@ Keys[rec]], F = 0},
    Do[With[{pc = liftAssemblePiece[rec, tg, {y, x}, atoms]},
        If[pc === $Failed, Return[$Failed, Module]];
        F += If[tg === "A", pc, tg[[2]] Log[pc]]],
      {tg, tags}];
    F];
  verify[F_] := TrueQ[Quiet[Internal`CPUTimeConstrained[curveAntiderivativeQ[f, F, Fxy, y, x], 4 tragerOption["ParamRadicalsCheckBudget"], False]]];
  Quiet[Internal`CPUTimeConstrained[paramLiftAnswer[p, atPoint, assemble, verify], tragerOption["ParamConstantsLiftBudget"], None]]];
TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    TrueQ[tragerOption["ParamConstantsLift"]] && tragerParams === {} && !TrueQ[tragerCurveConstantsDeclared] &&
    PolynomialQ[Fxy, {x, y}] && Length[DeleteCases[tragerParamsOf[{f, Fxy}, x], y]] === 1 &&
    (tragerConstantsOf[{f, Fxy}] =!= {} || !FreeQ[{f, Fxy}, Complex]) &&
    FreeQ[{f, Fxy}, _Real | _Root | _AlgebraicNumber] :=
  With[{r = tragerCurveParamConstantsLift[f, Fxy, y, x, method]},
    If[r =!= None, r,
      failToList[tragerFail["Unimplemented", "symbolic parameters together with radical constants or I on a general curve: no answer lifted from the constant points",
        <|"site" -> "Trager:curve-parameters-with-constants"|>]]]];

(* a factor of the integrand free of x and y (a parameter b in b f) takes no
   part in the function field: the integral is that factor times the integral
   of the rest, which has one parameter fewer.  The order-5 Kubert function on
   a plane cubic over Q(a) times b ran past 200 s over Q(a, b), where over
   Q(a) it takes seconds (TRAGER_ADVERSARIAL_R3 D06, case 7).  A verdict for
   the rest is one for f (the same differential up to a nonzero constant).
   tragerOption["CurveConstantFactor"] -> False skips it *)
tragerOption["CurveConstantFactor"] = True;
curveConstantFactor::usage = "curveConstantFactor[f, x, y] is {c, g} with f = c g, c the product of the factors of f (a product) that are free of x and y and not numbers, g the rest; {1, f} when there is none.";
curveConstantFactor[f_, x_Symbol, y_Symbol] := curveConstantFactor[f, x, y, None];
(* with the curve: a numeric algebraic factor whose constants the curve does
   not carry is pulled out too -- 18^(1/4) x^2/y on y^4 - 3 Sqrt[2] (x^3 + 1)^2:
   18^(1/4) splits the curve over the integrand's field, and the record over
   it failed (internal GeneralConstantFieldNotFound, R5-A04) *)
curveConstantFactor[f_, x_Symbol, y_Symbol, Fxy_] := If[Head[f] =!= Times, {1, f},
  Module[{fs = List @@ f, sym, num, pullNum},
    sym = Select[fs, FreeQ[#, x] && FreeQ[#, y] && !NumericQ[#] &];
    (* numeric algebraic factors whose constants the curve does not carry,
       pulled out (f = c g: the integral is c times that of g, a verdict for g
       is one for f) when together they split the curve over the field they
       join (18^(1/4) = 2^(1/4) Sqrt[3] on y^4 - 3 Sqrt[2] (x^3 + 1)^2: neither
       alone splits it), or when that leaves g free of constants the curve
       does not carry: then g is integrated over the curve's own constants,
       where Sqrt[2] x/y on y^3 - y (x^2 + 1)^2 - (x^2 + 1)^3 kept in the
       constant field took 28 s against 0.03 s (R6-B01).  Otherwise they keep
       their place: with constants of the integrand left in g the field is
       not smaller, and the residues came back in a primitive element of it
       (1/Sqrt[2] beside 2^(1/4) Sqrt[3] on a component of the curve above:
       a degree-8 Root coefficient for what is Log[6 x - 2^(3/4) Sqrt[3] y]);
       R4-D01's second field, 2^(1/4) beside Sqrt[2] *)
    num = If[Fxy === None, {}, Select[fs, Function[c, FreeQ[c, x] && FreeQ[c, y] && NumericQ[c] && !rationalNumberQ[c] &&
        FreeQ[c, Complex[_, _]] && Cases[{c}, (_Power | _Root)?tragerConstAtomQ, {0, Infinity}] =!= {} &&
        AllTrue[Cases[{c}, (_Power | _Root)?tragerConstAtomQ, {0, Infinity}], FreeQ[Fxy, #] &]]]];
    pullNum = num =!= {} && (
      AllTrue[Cases[{Select[fs, !MemberQ[num, #] &]}, (_Power | _Root)?tragerConstAtomQ, {0, Infinity}], !FreeQ[Fxy, #] &] &&
        FreeQ[Select[fs, !MemberQ[num, #] &], Complex[_, _]] ||
      With[{fl = Quiet[FactorList[Fxy, Extension -> Join[tragerConstantsOf[{Fxy}], tragerConstantsOf[num]]]]},
        ListQ[fl] && Count[fl, {fac_, _} /; !FreeQ[fac, y]] > 1]);
    With[{cs = Join[sym, If[pullNum, num, {}]]},
      If[cs === {}, {1, f}, {Times @@ cs, Times @@ Select[fs, !MemberQ[cs, #] &]}]]]];
TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    TrueQ[tragerOption["CurveConstantFactor"]] && tragerParams === {} && PolynomialQ[Fxy, {x, y}] &&
    curveConstantFactor[f, x, y, Fxy][[1]] =!= 1 :=
  With[{cg = curveConstantFactor[f, x, y, Fxy]},
    With[{r = TragerIntegrateCurve[cg[[2]], {Fxy, y}, x, method]}, If[ListQ[r], r, cg[[1]] r]]];

(* Constants of the integrand that split the curve (R5-A04 variant).  F is
   irreducible over its own constants, but over K = Q(F's constants, f's
   constants) it factors as F_1 ... F_r (dlog(y - 18^(1/4) x) on
   y^4 - 3 Sqrt[2] (x^3 + 1)^2: 18^(1/4)^2 = 3 Sqrt[2]).  Then the function
   field over K is the product of the components' function fields, and with
   e_k the idempotents (e_k = 1 on F_k, 0 on F_j, j != k: e_k = u_k P_k,
   P_k = prod_{j != k} F_j and u_k P_k = 1 mod F_k from the extended gcd over
   K(x)) and G_k an antiderivative of f on F_k,
     G = Sum_k e_k G_k
   is one on F: the e_k are locally constant on the curve, so
   dG = Sum_k e_k dG_k = Sum_k e_k f dx = f dx.  f is elementary iff every
   restriction is, so a verdict on one component is one for f.  Each G_k
   comes from the engine with F_k's constants, which include f's, so the rule
   does not fire again.  tragerOption["IntegrandSplitsCurve"] -> False skips it *)
tragerOption["IntegrandSplitsCurve"] = True;
curveIntegrandSplit::usage = "curveIntegrandSplit[f, Fxy, x, y] is the list of the factors of Fxy (containing y) over the field of Fxy's and f's constants when f carries algebraic constants that Fxy does not and they split Fxy into two or more components; None otherwise (R5-A04 variant).";
curveIntegrandSplit[f_, Fxy_, x_Symbol, y_Symbol] := Module[{own, ic, fl},
  own = DeleteDuplicates[Join[Cases[{Fxy}, (_Power | _Root)?tragerConstAtomQ, {0, Infinity}], If[FreeQ[Fxy, _Complex], {}, {I}]]];
  ic = DeleteDuplicates[Join[Select[Cases[{f}, (_Power | _Root)?tragerConstAtomQ, {0, Infinity}], !MemberQ[own, #] &],
    If[!FreeQ[f, _Complex] && FreeQ[Fxy, _Complex], {I}, {}]]];
  If[ic === {}, Return[None, Module]];
  fl = Quiet[FactorList[Fxy, Extension -> Join[own, ic]]];
  If[!ListQ[fl], Return[None, Module]];
  fl = First /@ Select[fl, !FreeQ[#[[1]], y] &];
  If[Length[fl] < 2, None, fl]];
curveSplitIntegrate::usage = "curveSplitIntegrate[f, Fxy, comps, x, y, method] integrates f on the curve Fxy = 0 whose components over the integrand's constants are comps (curveIntegrandSplit): Sum_k e_k G_k with G_k the integral on comps[[k]] and e_k the idempotent of that component; the first component's verdict or failure when one is not elementary or fails.";
curveSplitIntegrate[f_, Fxy_, comps_List, x_Symbol, y_Symbol, method_String] := Module[{Gs, es, ans},
  tragerVerbose[1, "integrand constants split the curve (curveSplitIntegrate)", "components" -> comps];
  Gs = {};
  (* a component of degree 1 in y is a line y = r(x) over K, no algebraic
     curve: its rational integral (curveLinearIntegrate), as at the outermost
     entry -- the components are below that entry's shape check, so the
     general engine received them and threw generalCurveDegree (R6-B02:
     1/y + Sqrt[2] x on y^2 - 2 (x^2 + 1)^2) *)
  Do[With[{G = If[Exponent[Fk, y] === 1, curveLinearIntegrate[f, Fk, y, x], TragerIntegrateCurve[f, {Fk, y}, x, method]]},
      If[ListQ[G], Return[G, Module]]; AppendTo[Gs, G]], {Fk, comps}];
  es = Table[With[{Pk = Times @@ Delete[comps, k]},
      With[{eg = PolynomialExtendedGCD[Pk, comps[[k]], y]},
        If[!ListQ[eg] || !FreeQ[eg[[1]], y], Return[{"failed", "internal: curveSplitIdempotent"}, Module]];
        Together[eg[[2, 1]] Pk/eg[[1]]]]], {k, Length[comps]}];
  (* a summand T common to the G_k of the components S has the coefficient
     Sum_{k in S} e_k, which is 1 when S is every component (the idempotents
     sum to 1): (e_1 + e_2) Log[L] is Log[L] (R6-B06) *)
  ans = Module[{tl = If[Head[#] === Plus, List @@ #, {#}] & /@ Gs, ts},
    ts = DeleteDuplicates[Join @@ tl];
    Total[Function[T, With[{S = Select[Range[Length[comps]], MemberQ[tl[[#]], T] &]},
        If[Length[S] === Length[comps], T, Together[Total[es[[S]]]] T]]] /@ ts]];
  (* the identity is exact; a numeric check on every branch guards the
     idempotents (an extended gcd over K(x) with radicals) *)
  With[{d = D[ans, x] - D[ans, y] D[Fxy, x]/D[Fxy, y] - f},
    If[!TrueQ[Quiet[AllTrue[{2/7, -5/3 + I/5}, Function[x0,
         AllTrue[y /. NSolve[(Fxy /. x -> x0) == 0, y, WorkingPrecision -> 50],
           Function[y0, With[{v = N[d /. {x -> x0, y -> y0}, 40]}, !NumericQ[v] || Abs[v] < 10^-15]]]]]]],
      Return[{"failed", "internal: curveSplitCheck"}, Module]]];
  ans];
TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    TrueQ[tragerOption["IntegrandSplitsCurve"]] && tragerParams === {} && PolynomialQ[Fxy, {x, y}] &&
    curveIntegrandSplit[f, Fxy, x, y] =!= None :=
  curveSplitIntegrate[f, Fxy, curveIntegrandSplit[f, Fxy, x, y], x, y, method];

(* symbolic parameters in the curve or the integrand (adversarial review C09:
   D[Log[y + a x], x] on y^3 + a x y + x^3 + 1 = 0 declined integralBasis):
   declared as TragerIntegrate declares them, so the general engine runs over
   Q(params) -- Round 2's basis (ParamBasis.m) instead of van Hoeij's over Q,
   which leaves a curve with a symbol in it unevaluated.  Constants beside
   parameters keep the former route *)
TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] /;
    tragerParams === {} && tragerAlgConstants === {} && !TrueQ[tragerConstantI] && !TrueQ[tragerGeneralConstants] &&
    FreeQ[{f, Fxy}, _Real | _Complex | Power[_?NumericQ, _Rational] | _Root | _AlgebraicNumber] &&
    PolynomialQ[Fxy, {x, y}] && DeleteCases[tragerParamsOf[{f, Fxy}, x], y] =!= {} :=
  Block[{tragerParams = DeleteCases[tragerParamsOf[{f, Fxy}, x], y]},
    TragerIntegrateCurve[f, {Fxy, y}, x, method]];

TragerIntegrateCurve[f_, {Fxy_, y_Symbol}, x_Symbol, method_String : "Trager"] := tragerDescent @ Block[{curveAnswerProved = None}, Module[{r},
  r = catchTrager[
    Trager`$LastEngine = "General";
    With[{ad = Module[{r1 = catchTrager[generalAntiderivative[integrateGeneralCurve[f, Fxy, y, x, method]]]},
                 (* not absolutely irreducible: over its constant field K0 ([T] Ch 3) *)
                 If[MatchQ[r1, tragerFail["ConstantField", __]],
                   r1 = integrateGeneralCurveK0[f, Fxy, y, x, method]];
                 If[tragerFailQ[r1], Throw[r1, "TragerFail"]];
                 r1]},
      (* an answer proved exactly by its route (linearComponentsOnce: radicals
         of gamma(x, y), which curveZeroQ cannot read) is not re-checked *)
      If[ad =!= curveAnswerProved && !curveAntiderivativeQ[f, ad, Fxy, y, x], throwInternal["generalCurveVerification"]];
      If[ad === curveAnswerProved, ad, presentCurveAnswer[f, ad, Fxy, y, x]]]];
  If[tragerFailQ[r], failToList[r], r]]];
curveAnswerProved::usage = "curveAnswerProved is the antiderivative a route of the curve entry proved exactly by its own argument (linearComponentsOnce), or None: TragerIntegrateCurve does not re-check it (Block-scoped per call).";
curveAnswerProved = None;

presentCurveAnswer::usage = "presentCurveAnswer[f, F, Fxy, y, x] is the verified antiderivative F of f on the curve Fxy = 0 rewritten by the presentation pass of the radical engine (presentLogsRaw: logarithms combined, logarithms of powers reduced, ArcTanh pairs, half angles), y a plain symbol; kept only when no larger and verified again modulo the curve (curveAntiderivativeQ). tragerOption[\"CurvePresentation\"] -> False returns F as computed.";
presentCurveAnswer[f_, F_, Fxy_, y_Symbol, x_Symbol] := Module[{G},
  If[!TrueQ[tragerOption["CurvePresentation"]] || !TrueQ[tragerOption["LogPresentation"]] ||
     LeafCount[F] > 3 tragerOption["RealFormMaxLeaves"], Return[F, Module]];
  (* inside the whole-curve route (wholeCurveIntegral) an answer with a RootSum
     is presented once, after the map back to the radical (presentable): its
     pass here (logands of a RootSum, the point test modulo the curve) took
     4.5 of 10 s on the quartic trace witness and left the same 704 leaves *)
  If[TrueQ[wholeCurvePresentOnce] && !FreeQ[F, RootSum], Return[F, Module]];
  G = Quiet[Internal`CPUTimeConstrained[presentLogsRaw[F, {}, x], tragerOption["RealFormTime"], F]];
  G = If[G =!= F && LeafCount[G] < LeafCount[F] &&
     TrueQ[Quiet[Internal`CPUTimeConstrained[curveAntiderivativeQ[f, G, Fxy, y, x], 4 tragerOption["RealFormTime"], False]]],
    G, F];
  (* I k Log[u] with |u| constant on the curve as -k ArcTan[B/A] (fix C13;
     unitLogArcTan, LogToArcTan.m), decided and verified modulo the curve *)
  unitLogArcTan[f, G, x, curveZeroQ[Together[D[#, x] - D[#, y] D[Fxy, x]/D[Fxy, y]], Fxy, y] &,
    TrueQ[Quiet[Internal`CPUTimeConstrained[curveAntiderivativeQ[f, #, Fxy, y, x], 4 tragerOption["RealFormTime"], False]]] &]];

curveAntiderivativeQ::usage = "curveAntiderivativeQ[f, F, Fxy, y, x] is True when d/dx F = f on the curve Fxy(x, y) = 0 (y' = -Fxy_x/Fxy_y): exactly, the numerator of the difference reduced modulo Fxy in y, when the derivative is a rational function of x and y, every RootSum of degree at most 6 whose summand is rational in its root first replaced by its exact trace (rootSumTrace, within 2 CPU seconds); a RootSum that is not so replaced, at every point (x0, y0) of the curve over six rational x0, to 60 digits.";
curveAntiderivativeQ[f_, ad_, Fxy_, y_Symbol, x_Symbol] := Module[{d},
  (* the derivative along the curve (curveDerivative): y a plain symbol, y'
     applied afterwards; a RootSum differentiated through yy[x] keeps yy'[x]
     in its summand and can never become rational *)
  d = curveDerivative[ad, Fxy, y, x] - f;
  (* a RootSum whose summand is rational in its root is the trace of that
     summand: replaced by the trace, exactly (rootSumTrace), the difference is
     a rational function of x and y and the zero test modulo the curve is a
     proof (R4 hardening item 2: the point test was the only non-exact
     verifier on an answer path) *)
  (* bounded: the extended gcd over Q(x, y) of a degree-8 summand did not
     finish in 60 s, where the point test below takes a second; past
     degree 6 or 2 CPU seconds the point test decides, as before *)
  If[!FreeQ[d, RootSum], d = d /. RootSum[q_, fn_] :> With[{t = If[rootSumDegree[q] <= 6,
      Quiet[Internal`CPUTimeConstrained[rootSumTrace[q, fn], 2, $Failed]], $Failed]}, t /; t =!= $Failed]];
  d = Together[d];
  If[FreeQ[d, RootSum],
    curveZeroQ[d, Fxy, y],
    (* a summand that is not rational in its root (it never is for a
       derivative of the engine's own log terms): the change of variables
       and the presentation checked at points, to 60 digits, at six x0 *)
    curveAntiderivativeAtPointsQ[d, Fxy, y, x]]];

curveDerivative::usage = "curveDerivative[F, Fxy, y, x] is dF/dx on the curve Fxy(x, y) = 0, the derivation d = D_x + y' D_y with y' = -Fxy_x/Fxy_y. A RootSum[P, g] in F is differentiated as one function of x and y: d of the sum is Sum_t (dg - g_t dP/P_t) over the roots t of P, the second term (the moving roots) dropped when every coefficient of dP vanishes on the curve (curveZeroQ). Its parts D_x and D_y apart carry g_t P_x/P_t and g_t P_y/P_t, which cancel only modulo the curve, and are not rational when g is a logarithm: for P with coefficients constant on the curve, such as Z^2 - (1 + x)/y^2 on y^4 = 2 (x + 1)^2, the derivative along the curve is.";
curveDerivative[F_, Fxy_, y_Symbol, x_Symbol] := Module[{yp = -D[Fxy, x]/D[Fxy, y], rs, hs, G, dG, rules},
  rs = DeleteDuplicates[Cases[F, _RootSum, {0, Infinity}]];
  If[rs === {}, Return[D[F, x] + yp D[F, y], Module]];
  hs = Table[Unique["Trager`Private`curveRS"], {Length[rs]}];
  G = F /. Thread[rs -> (#[x, y] & /@ hs)];
  dG = D[G, x] + yp D[G, y];
  rules = Flatten[Table[With[{h = hs[[k]], dr = curveRootSumD[rs[[k]], yp, Fxy, y, x]},
      {Derivative[1, 0][h][x, y] -> dr, Derivative[0, 1][h][x, y] -> 0, h[x, y] -> rs[[k]]}], {k, Length[rs]}]];
  dG /. rules];

curveRootSumD::usage = "curveRootSumD[RootSum[q, fn], yp, Fxy, y, x] is the derivative of the RootSum along the curve, y' = yp (curveDerivative).";
curveRootSumD[RootSum[q_, fn_], yp_, Fxy_, y_Symbol, x_Symbol] := Module[{Z = Unique["Trager`Private`rsZ"], P, g, dP, dg, cs, moving},
  (* monic in Z: the roots are those of the monic polynomial, whose
     coefficients are the functions the roots depend on *)
  P = Numerator[Together[q[Z]]];
  P = If[PolynomialQ[P, Z] && Exponent[P, Z] >= 1, Expand[Together[P/Coefficient[P, Z, Exponent[P, Z]]]], P];
  g = fn[Z];
  dg = D[g, x] + yp D[g, y];
  dP = Together[D[P, x] + yp D[P, y]];
  cs = If[PolynomialQ[Numerator[dP], Z], CoefficientList[Numerator[dP], Z], {Numerator[dP]}];
  moving = !AllTrue[cs, TrueQ[curveZeroQ[Together[#], Fxy, y]] &];
  RootSum[q, Evaluate[(If[moving, dg - D[g, Z] dP/D[P, Z], dg]) /. Z -> #1] &]];

rootSumDegree::usage = "rootSumDegree[q] is the degree of the polynomial of the RootSum function q (Infinity when it is not one).";
rootSumDegree[q_] := Module[{Z = Unique["Trager`Private`rsD"], p}, p = Quiet[Expand[Numerator[Together[q[Z]]]]];
  If[PolynomialQ[p, Z], Exponent[p, Z], Infinity]];

rootSumTrace::usage = "rootSumTrace[q, fn] is RootSum[q, fn] as a rational function of the other symbols when fn's body is a rational function of its argument Z: with b(Z) = N(Z)/D(Z), D invertible modulo the squarefree polynomial q (exact gcd 1), b = c(Z) mod q with c = N D^(-1) mod q, and Sum_rho rho^j are the power sums of q (Newton's identities). $Failed when the body is not rational in Z or D shares a root with q.";
rootSumTrace[q_, fn_] := Module[{Z = Unique["Trager`Private`rsZ"], qq, n, lc, b, num, den, eg, c, p, e},
  qq = Expand[Numerator[Together[q[Z]]]];
  If[!PolynomialQ[qq, Z] || (n = Exponent[qq, Z]) < 1, Return[$Failed, Module]];
  lc = Coefficient[qq, Z, n];
  qq = Expand[qq/lc];
  b = Together[fn[Z]];
  num = Numerator[b]; den = Denominator[b];
  If[!PolynomialQ[num, Z] || !PolynomialQ[den, Z] || !FreeQ[{num, den}, RootSum | Log | ArcTan | ArcTanh], Return[$Failed, Module]];
  eg = Quiet[PolynomialExtendedGCD[den, qq, Z]];
  If[!MatchQ[eg, {_, {_, _}}] || Exponent[Together[eg[[1]]], Z] =!= 0 || Together[eg[[1]]] === 0, Return[$Failed, Module]];
  c = PolynomialRemainder[Expand[Together[num eg[[2, 1]]/eg[[1]]]], qq, Z];
  c = Together /@ CoefficientList[c, Z];
  (* power sums p_0 = n, p_k = -(k e_k + Sum_{i<k} e_i' p_{k-i}) with qq = Z^n + a_(n-1) Z^(n-1) + ... *)
  e = Table[Coefficient[qq, Z, n - i], {i, 0, n}];
  p = Table[0, {n}]; p[[1]] = n;
  Do[p[[k + 1]] = Together[-(k e[[k + 1]] + Sum[e[[i + 1]] p[[k - i + 1]], {i, 1, k - 1}])], {k, 1, n - 1}];
  Together[Sum[c[[j]] p[[j]], {j, Length[c]}]]];

curveZeroQ::usage = "curveZeroQ[d, Fxy, y] is True when the rational function d of x, y (with algebraic constants: radicals of rationals, I, Root objects) is proved to vanish on the curve Fxy(x, y) = 0 over Q: the numerator reduced modulo Fxy in y and, with constants, every constant atom replaced by a symbol with its own univariate relation over Q (s^q = r^p for r^(p/q), the Root's polynomial, i^2 = -1) and the remainder reduced by each relation in turn. A zero remainder holds at every point of that variety, the actual constants among them, so True is a proof; False only means not proved (the relations may not generate all relations among the constants). Together alone leaves such a zero unsimplified (the conjugate-component answers of integrateGeneralCurveConjugates).";
curveZeroQ[d_, Fxy_, y_Symbol] := Module[{num, r, atoms, syms, rels, rg, k},
  num = Expand[Numerator[Together[d]]];
  r = PolynomialRemainder[num, Expand[Fxy], y];
  If[r === 0, Return[True, Module]];
  atoms = DeleteDuplicates[Cases[{r}, (Power[_?rationalNumberQ, _Rational] | _Root), Infinity]];
  If[atoms === {} && FreeQ[r, _Complex], Return[False, Module]];
  (* the Root atoms first, each by its minimal polynomial over the field of the
     radical atoms: the factor of its polynomial over that field that vanishes
     at it, exactly (RootReduce); then the radicals and I.  Every relation
     holds at the actual constants, so a zero remainder is a proof *)
  atoms = Join[Select[atoms, Head[#] === Root &], Select[atoms, Head[#] =!= Root &]];
  syms = Table[Unique["Trager`Private`cz"], {Length[atoms]}];
  k = Unique["Trager`Private`ci"];
  With[{rad = Select[atoms, Head[#] =!= Root &], toS = Thread[Select[atoms, Head[#] =!= Root &] -> syms[[Count[atoms, _Root] + 1 ;;]]]},
    rels = MapThread[Function[{c, sy}, Which[
        Head[c] === Root,
          Module[{q = Expand[Numerator[Together[c[[1]][sy]]]], fl, ok},
            fl = If[rad === {} && FreeQ[r, _Complex], {q},
              First /@ Select[Quiet[FactorList[q, Extension -> Join[rad, If[FreeQ[r, _Complex], {}, {I}]]]], !FreeQ[#[[1]], sy] &]];
            (* exactly one factor vanishes at c (they are coprime and their
               product does): it is the only one not bounded away from 0,
               the others valued at 50 digits *)
            ok = With[{vals = Quiet[Abs[N[# /. sy -> c, 50]]] & /@ fl},
              If[Count[vals, v_ /; NumericQ[v] && v < 10^-30] === 1 &&
                 Count[vals, v_ /; NumericQ[v] && v > 10^-10] === Length[fl] - 1,
                fl[[First[FirstPosition[vals, v_ /; NumericQ[v] && v < 10^-30, {1}, {1}]]]], None]];
            If[ok === None, $Failed, Expand[Numerator[Together[(ok /. Complex[a_, b_] :> a + b k) /. toS]]]]],
        True, With[{e = c[[2]]}, Expand[sy^Denominator[e] - c[[1]]^Numerator[e]]]]], {atoms, syms}]];
  If[MemberQ[rels, $Failed], Return[False, Module]];
  rg = Together[(r /. Complex[a_, b_] :> a + b k) /. Thread[atoms -> syms]];
  If[!FreeQ[rg, Alternatives @@ atoms] || !FreeQ[rg, _Complex], Return[False, Module]];
  rg = Expand[Numerator[rg]];
  Do[
    rg = Together[PolynomialRemainder[rg, rels[[i]], syms[[i]]]];
    (* a division by the leading coefficient of a Root's relation: nonzero at
       the constants (it is a factor's leading coefficient in the radicals) *)
    rg = Expand[Numerator[rg]],
    {i, Length[syms]}];
  rg = Expand[PolynomialRemainder[rg, k^2 + 1, k]];
  If[rg === 0, Return[True, Module]];
  (* the relations above need not generate every relation among the atoms
     (Sqrt[2] beside 2^(1/4): z1^2 - 2 and z2^4 - 2, not z2^2 = z1), so a
     nonzero rg is not yet a disproof.  r is a polynomial in x and y whose
     coefficients are algebraic numbers; it vanishes on the curve iff every
     coefficient is 0, which RootReduce decides exactly (canonical form of an
     algebraic number).  This makes the test complete for algebraic constants
     (tragerOption["CompleteCurveZero"]; False: the reduction above only) *)
  If[!TrueQ[tragerOption["CompleteCurveZero"]], Return[False, Module]];
  With[{vars = DeleteDuplicates[Cases[{r}, s_Symbol /; !NumericQ[s] && Context[s] =!= "System`", Infinity]]},
    If[vars === {}, Return[TrueQ[Quiet[RootReduce[r]] === 0], Module]];
    AllTrue[CoefficientRules[r, vars][[All, 2]], TrueQ[Quiet[RootReduce[#]] === 0] &]]];

curveAntiderivativeAtPointsQ::usage = "curveAntiderivativeAtPointsQ[d, Fxy, y, x] is True when the expression d vanishes, at 60 digits below 10^-40, at every point (x0, y0) of Fxy = 0 over the first six rationals x0 of 2/7, 5/3, -3/4, ... at which d is defined, Fxy(x0, y) keeps its degree and is squarefree.";
curveAntiderivativeAtPointsQ[d_, Fxy_, y_Symbol, x_Symbol] := Module[{n = Exponent[Fxy, y], used = 0, ok = True},
  Do[
    If[used < 6 && ok,
      With[{Fp = Expand[Fxy /. x -> x0]},
        If[Exponent[Fp, y] === n && Discriminant[Fp, y] =!= 0,
          Module[{vals = Table[Quiet[N[d /. {x -> x0, y -> Root[Function[Evaluate[Fp /. y -> Slot[1]]], k]}, 60]], {k, n}]},
            If[AllTrue[vals, NumberQ],
              used++;
              If[!AllTrue[vals, Abs[#] < 10^-40 &], ok = False]]]]]],
    {x0, {2/7, 5/3, -3/4, 7/5, -5/2, 3/11, 11/4, -9/7, 13/6, -17/5, 19/13, -23/9}}];
  ok && used === 6];

tragerConstantFactor::usage = "tragerConstantFactor[f, x] is {c, g} with f = c g, c the product of the x-free factors of f (an exact nonzero constant other than 1: a radical, Pi, a parameter's radical, ...) and g carrying x, when c is not a rational number; None otherwise (nothing to take out, or f is not a product).";
tragerConstantFactor[f_, x_Symbol] := Module[{fs, c, g},
  If[Head[f] =!= Times, Return[None, Module]];
  fs = List @@ f;
  c = Times @@ Select[fs, FreeQ[#, x] &];
  g = Times @@ Select[fs, !FreeQ[#, x] &];
  If[rationalNumberQ[c] || FreeQ[g, x] || !FreeQ[c, _Real | Complex[_Real, _] | Complex[_, _Real]], None, {c, g}]];

tragerTranscendentalParameter::usage = "tragerTranscendentalParameter[f, x, method] integrates f when it holds exactly one transcendental constant, Pi or E (E not in an exponential of x), and no symbolic parameter: the constant becomes a fresh parameter a, TragerIntegrate runs over Q(a) (Phase 4.4), and a is read back. Sound since Pi and E are transcendental: Q(Pi) = Q(a) as fields, and elementarity over the algebraic closure is a property of the field. Pi and E together are not attempted (their algebraic independence is not known). Returns the result, or None when it does not apply.";
tragerTranscendentalParameter[f_, x_Symbol, method_String] := Module[{cs, c, a, fa, r},
  If[!FreeQ[f, Power[E, e_] /; !FreeQ[e, x]] || tragerParamsOf[f, x] =!= {}, Return[None, Module]];
  cs = Select[{Pi, E}, !FreeQ[f, #] &];
  If[Length[cs] =!= 1, Return[None, Module]];
  c = First[cs];
  a = Unique["Trager`Private`tc"];
  fa = f /. c -> a;
  If[!FreeQ[fa, c], Return[None, Module]];
  tragerVerbose[1, "route: a transcendental constant as a parameter", "constant" -> c, "parameter" -> a];
  r = TragerIntegrate[fa, x, method];
  r /. a -> c];

kappaSymbol::usage = "kappaSymbol[ctx, e, taken] is the first of the symbols kappa, kappa1, kappa2, ... of the context ctx that occurs neither in the expression e nor in the list taken: a fresh parameter with a name that does not depend on the session (a Unique counter did).";
kappaSymbol[ctx_String, e_, taken_List] := Module[{i = 0, k},
  k = Symbol[ctx <> "kappa"];
  While[!FreeQ[e, k] || MemberQ[taken, k], i++; k = Symbol[ctx <> "kappa" <> ToString[i]]];
  k];

paramRadicalsImage::usage = "paramRadicalsImage[f, x] is the change of parameters of tragerParamRadicals (the kappa image): <|\"Rules\" -> {p -> kappa^n, ...}, \"Back\" -> {kappa -> p^(1/n), ...}, \"Integrand\" -> f(kappa)|>, one kappa (kappaSymbol: kappa, kappa1, ... in order of the parameters) for every parameter p whose radicals in f have exponents of least common denominator n, f(kappa) being f with p^(k/n) -> kappa^k and p -> kappa^n (no algebraic constant left); None when no parameter of f has a radical, f holds an approximate number, or a radical of a parameter survives the substitution.";
paramRadicalsImage[f_, x_Symbol] := Module[{ps, back = {}, rules = {}, fk = f},
  ps = tragerParamsOf[f, x];
  If[ps === {} || !FreeQ[f, _Real | Complex[_Real, _] | Complex[_, _Real]], Return[None, Module]];
  Do[
    With[{ns = Cases[{f}, Power[p, e_Rational] :> Denominator[e], {0, Infinity}]},
      If[ns =!= {},
        With[{n = LCM @@ ns, k = kappaSymbol["Trager`Private`", f, First /@ back]},
          fk = fk /. Power[p, e_Rational] :> k^(e n) /. p -> k^n;
          AppendTo[rules, p -> k^n];
          AppendTo[back, k -> p^(1/n)]]]],
    {p, ps}];
  If[back === {} || !FreeQ[fk, Alternatives @@ (#[[2, 1]] & /@ back)], Return[None, Module]];
  <|"Rules" -> rules, "Back" -> back, "Integrand" -> fk|>];

tragerParamRadicals::usage = "tragerParamRadicals[f, x, method] integrates f when it holds radicals of symbolic parameters (Sqrt[a], a^(1/3), as constants or inside a radicand: 1/((x - Sqrt[a]) Sqrt[x^3 + 1]), 1/Sqrt[x^3 + Sqrt[a]]). Each such parameter p, whose radicals have exponents of least common denominator n, becomes p = kappa^n with kappa a fresh parameter: p^(k/n) -> kappa^k. The constant field Q(params)(p^(1/n)) of f is then Q(kappa, ...), a field of rational functions, and f(kappa) is an integrand over it with no algebraic constant. TragerIntegrate runs over Q(kappa, ...) (Phase 4.4); an answer is mapped back with kappa = p^(1/n) and verified (antiderivativeQ): (p^(1/n))^k = p^(k/n) for the principal branches, so it is f itself. A certificate over Q(kappa, ...)-bar is one for f, the constant field being the same. Returns the result, or None when no parameter has a radical or the substitution does not apply (tragerOption[\"ParamRadicals\"]).";
tragerParamRadicals[f_, x_Symbol, method_String] := Module[{img, back, fk, r, F},
  img = paramRadicalsImage[f, x];
  If[img === None, Return[None, Module]];
  {fk, back} = img /@ {"Integrand", "Back"};
  tragerNoteRoute["ParamRadicals"];
  tragerVerbose[1, "route: radicals of parameters (kappa^n = p)", "kappa -> p^(1/n)" -> back, "integrand over Q(kappa)" -> fk];
  r = constPointImage[f, fk, x, TragerIntegrate[fk, x, method]];
  (* a verdict: its reason may name kappa at a specialisation, written as p^(1/n) *)
  If[ListQ[r], Return[r /. str_String :> StringReplace[str,
      Flatten[{ToString[#[[1]], InputForm] -> ToString[#[[2]], InputForm], ToString[#[[1]]] -> ToString[#[[2]], InputForm]} & /@ back]], Module]];
  F = Unnest`ReplaceThroughRootSums[r, back];
  (* r was checked exactly over Q(kappa): D_x r(x, kappa) = f(x, kappa) as a
     function of (x, kappa).  The map kappa -> p^(1/n) sends the generic p to
     a kappa in an open sector, where the identity holds by continuity, and
     f(x, p^(1/n)) is f itself (principal powers).  So F is an antiderivative
     of f; the check below only guards the map.  It runs under a CPU budget
     (tragerOption["ParamRadicalsCheckBudget"]): on the native field kernels
     the answer to (x + a^(1/3))/((x^3 + a) Sqrt[x^2 + 1]) comes in a form
     whose PossibleZeroQ took 35 s after the map, against 0.4 s for the whole
     integration.  An expired budget keeps the answer on the exact check over
     Q(kappa); a False is a failure, as before *)
  With[{ok = Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, F, x],
                tragerOption["ParamRadicalsCheckBudget"], $Aborted]]},
    Which[TrueQ[ok], F,
      ok === $Aborted, tragerNoteRoute["ParamRadicalsCheckedOverKappa"]; F,
      True, {"failed", "radicals of parameters: the answer over Q(kappa) did not verify after kappa -> p^(1/n)"}]]];
tragerOption["ParamRadicals"] = True;

(* -------------------------------------------------------------------------- *)
(* Radical constants (Sqrt[2], 3^(1/3)) or I together with symbolic           *)
(* parameters (TRAGER_PARAMETERS section 25).  The engine runs over Q(params) *)
(* or over a number field Q(theta), not over Q(theta)(params).  Each constant *)
(* atom theta = c^(1/q) (c rational; I) is replaced by a fresh parameter s,   *)
(* f(x; p, theta) = g(x; p, s)|_(s = theta), and g is integrated over         *)
(* Q(p, s).  An antiderivative G with G' = g in Q(p, s)(x, y) specialises: at *)
(* s = theta, where its coefficients are defined, D_x G(theta) = f -- and it  *)
(* is checked exactly by antiderivativeQ, as every answer.  A certificate for  *)
(* generic s is NOT one at s = theta (theta may lie in the special locus of   *)
(* Theorem C, a countable union of proper subvarieties over Q-bar), so a      *)
(* NonElementary verdict on g is a decline for f.                             *)
(* -------------------------------------------------------------------------- *)
tragerOption["ConstantsAsParameters"] = True;
tragerOption["ConstantsAsParametersGeneral"] = True;

(* -------------------------------------------------------------------------- *)
(* Parameters that occur only through a product or a quotient.  When         *)
(* f(x; a, b, ...) = g(x; c, b, ...) with c = a b (or c = a/b) and g free of  *)
(* a -- f /. a -> c/b (or c b) is free of b -- then g has one parameter       *)
(* fewer.  Q(a, b) = Q(c, b), and g does not involve b, so an antiderivative  *)
(* of g over Q(c) is one of f, and a certificate over Q(c) is one over        *)
(* Q(c, b): an elementary antiderivative over Q(c, b) specialised at a value *)
(* b0 of b where its data are defined is one over Q(c).  The reduction       *)
(* matters where a construction needs a radical of a parameter: Unnest's     *)
(* Euler step takes one parameter as kappa^2, never a product of two.        *)
(* -------------------------------------------------------------------------- *)
tragerOption["ParamMonomial"] = True;

tragerParamMonomial::usage = "tragerParamMonomial[f, x, method] is the integral of f through one parameter c = a b or c = a/b when f depends on the parameters a and b only through it (see above): the answer with c written back, a verdict list, or None when there is no such pair.";
tragerParamMonomial[f_, x_Symbol, method_String] := Module[{ps = tragerParamsOf[f, x], c, found = None, r},
  If[Length[ps] < 2, Return[None, Module]];
  c = Unique["Trager`Private`pc"];
  (* the substitution as written (Times cancels b in (c/b) b x^2), not after
     Together, which can merge radicals across branches *)
  Do[
    If[found === None && i =!= j,
      Do[With[{gg = f /. ps[[i]] -> sub},
          If[FreeQ[gg, ps[[j]]] && !FreeQ[gg, c], found = {gg, ps[[i]] -> If[sub === c/ps[[j]], ps[[i]] ps[[j]], ps[[i]]/ps[[j]]]}]],
        {sub, {c/ps[[j]], c ps[[j]]}}]],
    {i, Length[ps]}, {j, Length[ps]}];
  If[found === None, Return[None, Module]];
  tragerNoteRoute["ParamMonomial"];
  (* Lemma M holds over Q(theta)(params) as well: the image is a valid
     integrand for the certificate at s = theta (ConstPoint.m) *)
  r = constPointImage[f, found[[1]], x, TragerIntegrate[found[[1]], x, method]];
  If[ListQ[r], Return[r /. str_String :> StringReplace[str,
      ToString[c, InputForm] -> "(" <> ToString[found[[2, 2]], InputForm] <> ")"], Module]];
  With[{F = Unnest`ReplaceThroughRootSums[r, {c -> found[[2, 2]]}]},
    If[TrueQ[antiderivativeQ[f, F, x]], F,
      {"failed", "parameters through one product: the answer did not verify after the product was written back"}]]];

tragerConstantsAsParameters::usage = "tragerConstantsAsParameters[f, x, method] integrates f, with symbolic parameters and radical constants or I, by taking each constant as a further parameter (see above): the verified antiderivative, a decline list when the generic integral is not elementary or the answer does not specialise, or None when f has no such constant.";
(* -------------------------------------------------------------------------- *)
(* The constants in canonical form first (TRAGER_PARAMETERS section 33.4).    *)
(* Taking theta as a parameter s is only as good as the spelling of the      *)
(* integrand: (1/(Sqrt[2] - 1) - 1 - Sqrt[2]) x^2 is 0 x^2, but with s for    *)
(* Sqrt[2] it is (2 - s^2)/(s - 1) x^2, and s = theta lies on the special     *)
(* locus of the generic integral (section 27.5: elementary at theta, not for  *)
(* generic s).  Written in the canonical form over Q(theta) -- every          *)
(* coefficient of the numerator and denominator of every radicand and of the  *)
(* integrand, as polynomials in x, the parameters and the radicals, reduced   *)
(* to the basis of Q(theta) (kcConstQ) -- the coefficient is 0 and the        *)
(* integral b/(x Sqrt[x^3 + b^2]) is answered.  The form is the same function *)
(* (each radicand keeps its value, so every branch is kept).  It is taken     *)
(* only when it has fewer constant atoms; tragerOption["ConstantsCanonical"]. *)
(* -------------------------------------------------------------------------- *)

tragerOption["ConstantsCanonical"] = True;

constCanonicalForm::usage = "constCanonicalForm[f, x] is f with its radical constants and I in canonical form over Q(constants) (see above): the numerator and denominator of f and of every radicand depending on x collected in x, the parameters and the inner radicals, each coefficient put through kcConstQ. f itself when it has no such constant, carries Root objects or algebraic numbers, or the form is not smaller.";
constCanonicalForm[f_, x_Symbol] := Module[{ps, consts, g, nAtoms},
  If[!TrueQ[tragerOption["ConstantsCanonical"]] || FreeQ[f, Power[_?rationalNumberQ, _Rational] | Complex] ||
     !FreeQ[f, Root | AlgebraicNumber], Return[f, Module]];
  ps = tragerParamsOf[f, x];
  consts = Select[tragerConstantsOf[f], # =!= I &];
  If[!AllTrue[consts, radicalOfRationalQ], Return[f, Module]];
  nAtoms = Count[{#}, Power[_?rationalNumberQ, _Rational] | _Complex, Infinity] &;
  g = Block[{tragerAlgConstants = consts, tragerConstantI = !FreeQ[f, Complex], tragerGeneralConstants = False},
    Quiet[catchTrager[constCanonicalExpr[f, x, ps]]]];
  If[tragerFailQ[g] || !FreeQ[g, $Failed | ComplexInfinity | Indeterminate] || Together[Denominator[Together[g]]] === 0 ||
     nAtoms[g] >= nAtoms[f], f, g]];

constCanonicalExpr::usage = "constCanonicalExpr[e, x, ps] is the canonical form of constCanonicalForm for the expression e over the constant field in use (tragerAlgConstants, tragerConstantI): its outermost radicals of x replaced by symbols, each radicand in canonical form itself (innermost first, through the recursion), the numerator and denominator collected in x, the parameters ps and those symbols with each coefficient put through kcConstQ, and the radicals put back.";
constCanonicalExpr[e_, x_Symbol, ps_List] := Module[{rules = {}, e1, t, vars},
  e1 = e /. Power[b_, r_Rational] /; !FreeQ[b, x] :>
    With[{s = Unique["ccr"]}, AppendTo[rules, s -> Power[constCanonicalExpr[b, x, ps], r]]; s];
  vars = Join[{x}, ps, First /@ rules];
  t = Together[e1];
  (Collect[Expand[Numerator[t]], vars, kcConstQ]/Collect[Expand[Denominator[t]], vars, kcConstQ]) /. rules];

tragerConstantsAsParameters[f_, x_Symbol, method_String] := Module[{atoms, back = {}, g, r, F, ok, fc},
  If[tragerParamsOf[f, x] === {}, Return[None, Module]];
  (* the constants in canonical form (see above); without any constant left
     the integrand is one over Q(params), integrated as such (the same
     function: the answer is checked against f, a certificate holds for f) *)
  fc = constCanonicalForm[f, x];
  If[fc =!= f,
    tragerVerbose[1, "constants in canonical form (constCanonicalForm)", "integrand" -> fc];
    If[FreeQ[fc, Power[_?rationalNumberQ, _Rational] | Complex],
      tragerNoteRoute["ConstantsCanonical"];
      r = TragerIntegrate[fc, x, method];
      Return[If[ListQ[r] || TrueQ[antiderivativeQ[f, r, x]], r,
        {"failed", "constants in canonical form: the answer was not verified against the integrand"}], Module]]];
  g = fc;
  (* Root objects and radicals of algebraic numbers (Sqrt[1 + Sqrt[2]]): one
     parameter per atom, outermost first and before the radicals of rationals
     inside them (ConstPoint.m declares them as a general constant field at
     s = theta) *)
  If[TrueQ[tragerOption["ConstantsAsParametersGeneral"]],
    With[{gen = DeleteDuplicates[Cases[{g}, e : (Root[__] | Power[c_ /; !rationalNumberQ[c] && algebraicNumberQ[c] && FreeQ[c, Complex], _Rational]) :> e, {0, Infinity}]]},
      Do[With[{s = Unique["Trager`Private`cr"]},
          If[!FreeQ[g, at], g = g /. at -> s; AppendTo[back, s -> at]]],
        {at, SortBy[gen, -LeafCount[#] &]}]]];
  atoms = DeleteDuplicates[Cases[{g}, Power[c_, e_Rational] /; rationalNumberQ[c] && c > 0 :> {c, Denominator[e]}, {0, Infinity}]];
  atoms = {#, LCM @@ Cases[atoms, {#, q_} :> q]} & /@ DeleteDuplicates[First /@ atoms];
  Do[With[{c = at[[1]], q = at[[2]], s = Unique["Trager`Private`cs"]},
      g = g /. Power[c, e_Rational] :> s^(e q);
      AppendTo[back, s -> c^(1/q)]],
    {at, atoms}];
  If[!FreeQ[g, Complex],
    With[{s = Unique["Trager`Private`ci"]},
      g = g /. Complex[u_, v_] :> u + v s;
      AppendTo[back, s -> I]]];
  If[back === {} || !FreeQ[g, Power[_?NumericQ, _Rational] | Complex], Return[None, Module]];
  tragerNoteRoute["ConstantsAsParameters"];
  r = TragerIntegrate[g, x, method];
  (* not elementary for generic s: once more, with the certificate at
     s = theta (Theorem GC, ConstPoint.m) taken at the top descent of g; only
     that certificate is a verdict for f *)
  If[MatchQ[r, {"not elementary", _}] && TrueQ[tragerOption["ConstPointCertificate"]],
    With[{r2 = Block[{tragerConstPoint = back, tragerConstPointG = DeleteDuplicates[{g, tragerExtractRadicalContent[g, x]}], tragerConstPointHit = None},
                 {TragerIntegrate[g, x, method], tragerConstPointHit}]},
      (* the reason may have been rewritten on the way out (Lemma M writes c
         back as a b): the hit is the record that the certificate fired *)
      If[MatchQ[r2[[1]], {"not elementary", _String}] && StringQ[r2[[2]]] && StringContainsQ[r2[[1, 2]], "(Theorem GC)" | "(Theorem GC')"],
        tragerNoteRoute["ConstPointCertificate"];
        Return[{"not elementary", "with the constants at their values, " <>
          StringReplace[r2[[1, 2]], (ToString[#[[1]], InputForm] -> ToString[#[[2]], InputForm]) & /@ back]}, Module]]]];
  If[ListQ[r],
    With[{lift = tragerParamConstantsLift[f, x, method]},
      If[lift =!= None, tragerNoteRoute["ParamConstantsLift"]; Return[lift, Module]]];
    Return[{"implementation incomplete", "symbolic parameters together with radical constants or I: " <>
      If[r[[1]] === "not elementary",
        "not elementary when the constants are taken as parameters, which proves nothing at their values",
        r[[2]]]}, Module]];
  F = Unnest`ReplaceThroughRootSums[r, back];
  If[!FreeQ[F, Alternatives @@ (First /@ back)] || !FreeQ[F, ComplexInfinity | Indeterminate],
    Return[{"failed", "symbolic parameters together with radical constants or I: the answer does not specialise"}, Module]];
  ok = Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, F, x], 4 tragerOption["ParamRadicalsCheckBudget"], $Aborted]];
  If[TrueQ[ok], F,
    {"failed", "symbolic parameters together with radical constants or I: the specialised answer was not verified"}]];
tragerOption["ParamRadicalsCheckBudget"] = 5;

(* -------------------------------------------------------------------------- *)
(* One parameter beside algebraic constants: the answer lifted from the       *)
(* constant points (TRAGER_ADVERSARIAL_R3 D07).  Over Q(theta)(a) the engine   *)
(* takes the constants as parameters too, and an integrand whose constants    *)
(* have been expanded (the normal form a user or Simplify writes) lands on    *)
(* the special locus of that family: elementary at s = theta, not for generic *)
(* s.  At a point a = v the integrand is one over Q(theta), which the number-  *)
(* field engine decides (its torsion tests land in Q(theta)), in well under a *)
(* second.  An elementary integral over Q(theta)(a) is A + Sum_c c Log[U_c],   *)
(* the c the distinct coefficients (constants), U_c the product of the        *)
(* logands of c -- unique up to a constant factor -- and A unique up to an    *)
(* additive constant; specialised at a good point they are the answer at the  *)
(* point.  Each piece is normalised (U_c: the numerator's leading coefficient *)
(* 1, lexicographic in the radical, then x; A: its denominator's leading      *)
(* coefficient 1), every coefficient written on the basis of Q(theta)         *)
(* (kcConstQ: the canonical form, its coordinates in the constant atoms and  *)
(* I), and each coordinate reconstructed as a rational function of a          *)
(* (paramRatRecon).  The candidate is returned only when antiderivativeQ      *)
(* proves it; nothing here is a certificate, and a point that is not          *)
(* elementary, or an answer of another shape, is skipped.                     *)
(* tragerOption["ParamConstantsLift"] -> False skips it.                      *)
(* -------------------------------------------------------------------------- *)
tragerOption["ParamConstantsLift"] = True;
tragerOption["ParamConstantsLiftBudget"] = 60;

paramLiftAnswer::usage = "paramLiftAnswer[p, atPoint, assemble, verify] is the answer lifted from the points p -> v (see above): atPoint[v] the normalised data of the answer at v (an association key -> rational number) or None, assemble[rec] the candidate from the reconstructed coordinates (key -> rational function of p), verify[F] its proof. The points are doubled (from 6, to 48) until a reconstruction verifies; None when none does.";
paramLiftAnswer[p_Symbol, atPoint_, assemble_, verify_] := Module[{pts = {}, vals = {}, k = 0, target = 6, tries = 0, sig, keep, rec, F},
  While[target <= 48,
    While[Length[pts] < target + 2 && tries < 3 (target + 2) + 12,
      tries++; k++;
      With[{v = (-1)^(k + 1) (2 + k)},
        With[{e = atPoint[v]}, If[AssociationQ[e], AppendTo[pts, v]; AppendTo[vals, e]]]]];
    If[Length[pts] < 3, Return[None, Module]];
    (* the shape of most points: a bad point loses or gains terms *)
    sig = Commonest[Sort[Keys[#]] & /@ vals, 1][[1]];
    keep = Flatten[Position[Sort[Keys[#]] & /@ vals, sig, {1}, Heads -> False]];
    If[Length[keep] >= 3,
      rec = Catch[Association[Table[key -> With[{r = paramRatRecon[pts[[keep]], Lookup[vals[[#]], Key[key]] & /@ keep, p]},
          If[r === $Failed, Throw[$Failed, "plift"], r]], {key, sig}]], "plift"];
      If[AssociationQ[rec],
        F = Quiet[Check[assemble[rec], $Failed]];
        If[F =!= $Failed && FreeQ[F, ComplexInfinity | Indeterminate] && TrueQ[verify[F]], Return[F, Module]]]];
    target *= 2];
  None];

constCoordinates::usage = "constCoordinates[c, atoms] is the list {{j} -> q_j, ...} of the coordinates of the exact constant c on the power basis of the primitive element of Q(atoms) (constNF[]: radicals of rationals, and I when atoms contains I); $Failed when c is not in it.";
constCoordinates[c_, atoms_List] := Module[{pr, cr},
  pr = Block[{tragerAlgConstants = DeleteCases[atoms, I], tragerConstantI = MemberQ[atoms, I]},
    With[{F = constNF[]}, {F["t"], Expand[rc[F, c]]}]];
  cr = CoefficientRules[pr[[2]], {pr[[1]]}];
  If[!AllTrue[cr[[All, 2]], rationalNumberQ], $Failed, cr]];

liftNormalForm::usage = "liftNormalForm[e, vars, atoms, scale] is the rational function e of vars (the radical symbol first, then x) as {{\"N\" | \"D\", exponents, const exponents} -> rational, ...}: numerator and denominator expanded, divided by the leading coefficient in lexicographic order of the numerator (scale = \"N\"), of the denominator (\"D\"), or each by its own (\"Log\": a logand, up to a constant factor), each coefficient by its coordinates over Q(atoms). $Failed when a coefficient is not a constant of Q(atoms).";
liftNormalForm[e_, vars_List, atoms_List, scale_String] := Catch[Module[{t = Together[e], num, den, crn, crd, lc, out = {}},
  num = Expand[Numerator[t]]; den = Expand[Denominator[t]];
  crn = CoefficientRules[num, vars, "Lexicographic"]; crd = CoefficientRules[den, vars, "Lexicographic"];
  If[crn === {} || crd === {}, Throw[$Failed, "lnf"]];
  (* "Log": numerator and denominator each over its own leading coefficient
     (a constant factor of a logand is no part of it) *)
  lc = Switch[scale, "N", {crn[[1, 2]], crn[[1, 2]]}, "D", {crd[[1, 2]], crd[[1, 2]]}, _, {crn[[1, 2]], crd[[1, 2]]}];
  Do[Do[With[{cc = constCoordinates[rule[[2]]/If[part[[1]] === "N", lc[[1]], lc[[2]]], atoms]},
          If[cc === $Failed, Throw[$Failed, "lnf"]];
          Do[AppendTo[out, {part[[1]], rule[[1]], q[[1]]} -> q[[2]]], {q, cc}]],
       {rule, part[[2]]}],
     {part, {{"N", crn}, {"D", crd}}}];
  out], "lnf"];

liftAssemblePiece::usage = "liftAssemblePiece[rec, tag, vars, atoms] is the rational function of vars whose normal form liftNormalForm the reconstructed coordinates rec carry under the key prefix tag.";
liftAssemblePiece[rec_Association, tag_, vars_List, atoms_List] := Module[{num = 0, den = 0, F, back},
  {F, back} = Block[{tragerAlgConstants = DeleteCases[atoms, I], tragerConstantI = MemberQ[atoms, I]},
    With[{K0 = constNF[]}, {K0, Function[j, constFieldReadback[K0, K0["t"]^j]]}]];
  KeyValueMap[Function[{key, val},
    If[MatchQ[key, {tag, _, _, _}],
      With[{term = val (Times @@ (vars^key[[3]])) back[key[[4, 1]]]},
        If[key[[2]] === "N", num += term, den += term]]]], rec];
  If[den === 0, $Failed, num/den]];

tragerParamConstantsLift::usage = "tragerParamConstantsLift[f, x, method] is the antiderivative of f, one symbolic parameter beside algebraic constants (radicals of rationals, I) and one radical B^(1/n) of x, lifted from its points over Q(theta) (see above) and proved by antiderivativeQ; None otherwise.";
tragerParamConstantsLift[f_, x_Symbol, method_String] := Module[
  {ps = tragerParamsOf[f, x], p, rads, B, n, Y = Unique["Trager`Private`ly"], atoms, atPoint, assemble, verify},
  If[!TrueQ[tragerOption["ParamConstantsLift"]] || Length[ps] =!= 1, Return[None, Module]];
  p = First[ps];
  rads = DeleteDuplicates[Cases[{f}, Power[b_, r_Rational] /; !FreeQ[b, x] :> {Together[b], Denominator[r]}, {0, Infinity}]];
  If[Length[DeleteDuplicates[First /@ rads]] =!= 1, Return[None, Module]];
  B = rads[[1, 1]]; n = LCM @@ (Last /@ rads);
  If[!PolynomialQ[B, x], Return[None, Module]];
  atoms = DeleteDuplicates[Join[tragerConstantsOf[f], If[FreeQ[f, Complex], {}, {I}]]];
  If[atoms === {} || !AllTrue[DeleteCases[atoms, I], radicalOfRationalQ], Return[None, Module]];
  atPoint[v_] := Module[{fv, Bv = Together[B /. p -> v], res, E, terms, logs, alg, groups, data = {}, hit},
    If[Exponent[Bv, x] =!= Exponent[B, x] || Bv === 0, Return[None, Module]];
    fv = f /. p -> v;
    res = Quiet[Internal`CPUTimeConstrained[Block[{tragerParams = {}, tragerAlgConstants = {}, tragerConstantI = False,
        tragerGeneralConstants = False},
        (* logands as the construction writes them (no ArcTanh from the
           canonical pass, canonicalLogands): the lift reads Logs only *)
        Trager`WithTragerOptions[{"CanonicalLogands" -> False}, TragerIntegrate[fv, x, method]]], 4, $Aborted]];
    If[ListQ[res] || res === $Aborted || !FreeQ[res, ArcTan | ArcTanh | RootSum | Integrate], Return[None, Module]];
    (* the answer's radical is lambda Bv up to a constant lambda (its content
       taken out: Sqrt[4 Bv] for Sqrt[Bv]): (lambda Bv)^r = lambda^r Y^(r n) *)
    E = res /. Power[b_, r_Rational] /; !FreeQ[b, x] :>
      With[{lam = Block[{tragerAlgConstants = DeleteCases[atoms, I], tragerConstantI = MemberQ[atoms, I]}, tragerTogether[b/Bv]]},
        If[FreeQ[lam, x], lam^r Y^(r n), Power[b, r]]];
    If[!FreeQ[E /. Y -> 1, Power[b_, _Rational] /; !FreeQ[b, x]], Return[None, Module]];
    terms = If[Head[E] === Plus, List @@ E, {E}];
    logs = Cases[terms, c_. Log[u_] /; FreeQ[c, x] && FreeQ[c, Y] :> {c, u}];
    alg = Total[Select[terms, FreeQ[#, Log] &]];
    If[Length[logs] + Length[Select[terms, FreeQ[#, Log] &]] =!= Length[terms], Return[None, Module]];
    groups = GroupBy[logs, First -> Last];
    hit = True;
    KeyValueMap[Function[{c, us},
      With[{U = PolynomialRemainder[Expand[Numerator[Together[Times @@ us]]], Y^n - Bv, Y]/
                 PolynomialRemainder[Expand[Denominator[Together[Times @@ us]]], Y^n - Bv, Y]},
        With[{nf = liftNormalForm[U, {Y, x}, atoms, "Log"]},
          If[nf === $Failed, hit = False,
            data = Join[data, ({{"L", c}, #[[1, 1]], #[[1, 2]], #[[1, 3]]} -> #[[2]]) & /@ nf]]]]], groups];
    If[!hit, Return[None, Module]];
    If[alg =!= 0,
      With[{nf = liftNormalForm[alg, {Y, x}, atoms, "D"]},
        If[nf === $Failed, Return[None, Module]];
        data = Join[data, ({"A", #[[1, 1]], #[[1, 2]], #[[1, 3]]} -> #[[2]]) & /@ nf]]];
    Association[data]];
  assemble[rec_] := Module[{tags = DeleteDuplicates[First /@ Keys[rec]], F = 0, rad = B^(1/n)},
    Do[With[{pc = liftAssemblePiece[rec, tg, {Y, x}, atoms]},
        If[pc === $Failed, Return[$Failed, Module]];
        F += If[tg === "A", pc, tg[[2]] Log[pc]]],
      {tg, tags}];
    F /. Y -> rad];
  verify[F_] := TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, F, x], 4 tragerOption["ParamRadicalsCheckBudget"], False]]];
  Quiet[Internal`CPUTimeConstrained[paramLiftAnswer[p, atPoint, assemble, verify], tragerOption["ParamConstantsLiftBudget"], None]]];

generalTorsionFallback::usage = "generalTorsionFallback[f, x, method] integrates f, a rational function of x and one radical b^(1/n) over Q, by the general engine on the curve q Y^n - p = 0 (b = p/q): the route TragerIntegrate takes when the radical torsion's baby-step giant-step search is beyond its budget (tragerOption[\"RadicalTorsionBudget\"]). The general torsion reduces at the first prime with its class number from the L-polynomial (and primes of degree f of the residue field, the curve's own infinity), the second prime without one. Returns the antiderivative in x (Y mapped back to the radical, checked by antiderivativeQ), {\"not elementary\", reason}, or None (another failure: the radical engine's decline stands).";
generalTorsionFallback[f_, x_Symbol, method_String] := Module[{rad, b, n, p, q, Y = Unique["Y"], fy, r, F},
  (* the radical is read with the integrand's constant field declared (as
     TragerIntegrate declares it), else detectRadical stops at the first
     algebraic constant *)
  rad = If[tragerAlgConstants === {} && !TrueQ[tragerConstantI] && (tragerConstantsOf[f] =!= {} || !FreeQ[f, _Complex]),
    Block[{tragerAlgConstants = tragerConstantsOf[f], tragerConstantI = !FreeQ[f, _Complex]}, catchTrager[detectRadical[f, x]]],
    catchTrager[detectRadical[f, x]]];
  If[!AssociationQ[rad] || tragerParams =!= {}, Return[None, Module]];
  b = Together[rad["b"]]; n = rad["n"];
  p = Numerator[b]; q = Denominator[b];
  fy = substituteRadical[f, x, b, n, Y];
  If[!FreeQ[fy, Power[c_, _Rational] /; !FreeQ[c, x]], Return[None, Module]];
  Trager`$LastEngine = "General";
  (* algebraic constants (R4-C02): the curve entry declares the constant
     field of {fy, curve} itself and runs the general engine over it
     (constant-aware torsion), verifying on the curve; a certificate there is
     one for f.  Formerly None, so the radical search's budget decline stood *)
  If[!FreeQ[{fy, b}, _Complex] || tragerConstantsOf[{fy, b}] =!= {} || tragerAlgConstants =!= {} || TrueQ[tragerConstantI],
    r = Block[{tragerAlgConstants = {}, tragerConstantI = False, tragerCurveConstantsDeclared = False, tragerCurveShapeChecked = False},
      TragerIntegrateCurve[fy, {Expand[q Y^n - p], Y}, x, method]];
    tragerVerbose[1, "the general engine on q Y^n - p with constants returned (generalTorsionFallback)", "curve" -> Expand[q Y^n - p], "value" -> r];
    Return[Which[
      MatchQ[r, {"not elementary" | "implementation incomplete", _String}], r,
      ListQ[r], None,
      True, With[{F1 = r /. Y -> b^(1/n)}, If[antiderivativeQ[f, F1, x], F1, None]]], Module]];
  r = catchTrager[generalAntiderivative[integrateGeneralCurve[fy, Expand[q Y^n - p], Y, x, method]]];
  tragerVerbose[1, "the general engine on q Y^n - p returned (generalTorsionFallback)", "curve" -> Expand[q Y^n - p], "value" -> r];
  Which[
    MatchQ[r, tragerFail["NonElementary", __]], failToList[r],
    (* the general engine's own gap (no good primes at high genus) is the
       honest report, not the radical search's budget *)
    MatchQ[r, tragerFail["Unimplemented", __]], failToList[r],
    (* the same for the bounded search of a restricted mode (the former-scope
       options): its report, not the radical search's budget *)
    MatchQ[r, tragerFail["Incomplete", _, KeyValuePattern["site" -> "TorsionGeneral:restricted-scan"]]], failToList[r],
    tragerFailQ[r], None,
    True,
      F = r /. Y -> b^(1/n);
      If[antiderivativeQ[f, F, x], F, None]]];

constantLinearSplit::usage = "constantLinearSplit[f0, f, x, method] integrates f (= f0, its radical content extracted) by linearity over the field of its constants: K = Q(gamma) generated by the radicals of rationals and I in f, every radical in x over Q (or Q(params)), and the denominator of f free of the constants once they are written in gamma -- or, beside symbolic parameters, made free of them by the cofactor of its norm over Q(params)(gamma). Then f = Sum_j gamma^j f_j with f_j over Q, and each f_j is integrated over Q. An embedding sigma of K (over Q, or over Q(params)) into the algebraic closure extends to an automorphism of the constants, which commutes with d/dx and maps elementary integrals to elementary ones; the matrix (sigma(gamma^j)) is invertible, so f is elementary exactly when every f_j is. Returns Sum_j gamma^j F_j (checked by differentiation), {\"not elementary\", reason} when a coordinate is not elementary, or None (no split applies, or a coordinate gave no verdict: the usual route runs).";
constantLinearSplit[f0_, f_, x_Symbol, method_String] := Module[
  {gens, cf, g, mu, d, fg, tt, num, den, pieces, rs, k, F, params, A, cof},
  If[!FreeQ[f, _Real | Complex[_Real, _] | Complex[_, _Real]], Return[None, Module]];
  (* with symbolic parameters the constants make Q(params)(constants), which
     the usual route does not take (Trager:parameters-with-constants): split
     there too, the denominator rationalised below *)
  params = tragerParamsOf[f, x];
  gens = DeleteDuplicates[Join[If[FreeQ[f, _Complex], {}, {I}], tragerConstantsOf[f]]];
  If[gens === {}, Return[None, Module]];
  (* the curve over Q: no constant inside a radical of x *)
  If[!AllTrue[Cases[{f}, Power[b_, _Rational] /; !FreeQ[b, x] :> b, Infinity],
       FreeQ[#, _Complex] && FreeQ[#, (_Power | _Root)?tragerConstAtomQ] &], Return[None, Module]];
  cf = catchTrager[gfConstField[gens]];
  If[tragerFailQ[cf] || !AssociationQ[cf], Return[None, Module]];
  g = cf["g"]; mu = cf["mu"]; d = Exponent[mu, g];
  If[d <= 1, Return[None, Module]];
  (* every constant atom in g: the generators by their representations, any
     other atom (2^(2/3) beside the canonical generator 2^(1/3),
     canonicalRadicalGenerators) by constToPoly; an atom left over would make
     a coordinate carry it, and the split recurse on itself *)
  fg = (f /. Complex[a_, b_] :> a + b (I /. cf["reps"])) /. cf["reps"];
  fg = Quiet[catchTrager[fg /. c : (_Power | _Root)?tragerConstAtomQ :> constToPoly[c, cf["theta"], g]]];
  If[tragerFailQ[fg] || !FreeQ[fg, Alternatives @@ gens] || !FreeQ[fg, _Complex] ||
     !FreeQ[fg, (_Power | _Root)?tragerConstAtomQ], Return[None, Module]];
  tt = Together[fg];
  den = Denominator[tt]; num = Numerator[tt];
  If[!FreeQ[den, g],
    (* constants in a denominator: only beside parameters (without them the
       residue fields over Q(constants) take it, and their answers stay as
       they are).  den c = Norm(den) with c from the adjugate of the matrix
       of multiplication by den on 1, g, ..., g^(d-1) (det = the norm) *)
    If[params === {} || d > 8, Return[None, Module]];
    A = Table[PadRight[CoefficientList[PolynomialRemainder[Expand[den g^j], mu, g], g], d], {j, 0, d - 1}];
    (* rows: den g^j in the basis; c with c . A = det e_1 is the first row of
       the adjugate's transpose action: c_i = cofactor (i, 1) *)
    cof = Table[(-1)^(i + 1) Det[Drop[Transpose[Drop[Transpose[A], {1}]], {i}]], {i, d}];
    cof = Expand[Together[cof . g^Range[0, d - 1]]];
    den = Expand[Together[Det[A]]];
    If[den === 0 || !FreeQ[den, g] ||
       Expand[PolynomialRemainder[Expand[cof (Denominator[tt])], mu, g] - den] =!= 0, Return[None, Module]];
    num = num cof];
  num = Expand[PolynomialRemainder[Expand[num], mu, g]];
  pieces = Table[Together[Coefficient[num, g, j]/den], {j, 0, d - 1}];
  tragerVerbose[1, "route: linear split over Q(constants) (constantLinearSplit)", "constants" -> gens, "primitive element" -> cf["theta"],
    "coordinates" -> pieces];
  (* beside parameters the coordinates go to the parametric engine (Phase
     4.4), whose torsion over Q(params) can take long where the former route
     declined at once: a budget, after which the former route runs *)
  rs = If[params === {},
    Table[If[pieces[[j]] === 0, 0, TragerIntegrate[pieces[[j]], x, method]], {j, d}],
    TimeConstrained[Table[If[pieces[[j]] === 0, 0, TragerIntegrate[pieces[[j]], x, method]], {j, d}],
      tragerOption["ConstantSplitParamBudget"], $Aborted]];
  If[rs === $Aborted, Return[None, Module]];
  k = SelectFirst[Range[d], MatchQ[rs[[#]], {"not elementary", _}] &, None];
  If[k =!= None,
    Return[{"not elementary", "the coordinate of " <> ToString[cf["theta"]^(k - 1), InputForm] <>
      " over Q(constants): " <> rs[[k, 2]]}, Module]];
  If[AnyTrue[rs, ListQ], Return[None, Module]];
  F = Sum[cf["theta"]^(j - 1) rs[[j]], {j, d}];
  If[antiderivativeQ[f0, F, x], F, None]];

paramLinearSplit::usage = "paramLinearSplit[f0, f, x, method] integrates f (= f0, its radical content extracted) by linearity in its symbolic parameters, when they occur only in the numerator of f and polynomially: f = Sum_m p^m f_m over the monomials p^m in the parameters, every f_m free of them (and of radical constants and I), at least two of them nonzero; then Int f = Sum_m p^m Int f_m, each f_m integrated over Q. Returns that sum when every coordinate is elementary and the sum checks by differentiation (antiderivativeQ), else None and the usual route over Q(params) runs: only answers are taken from the split, never a verdict (tragerOption[\"ParamLinearSplit\"]).";
paramLinearSplit[f0_, f_, x_Symbol, method_String] := Module[{params, tt, num, den, rules, rs, F},
  params = tragerParamsOf[f, x];
  If[params === {} || !FreeQ[f, _Complex | _Real] || tragerConstantsOf[f] =!= {}, Return[None, Module]];
  tt = Together[f]; num = Numerator[tt]; den = Denominator[tt];
  If[!FreeQ[den, Alternatives @@ params] || !PolynomialQ[num, params], Return[None, Module]];
  rules = Select[CoefficientRules[Expand[num], params], #[[2]] =!= 0 &];
  (* the coordinates must be free of the parameters (a parameter inside a
     radical of x is not a multiplier) *)
  If[Length[rules] < 2 || !AllTrue[rules, FreeQ[#[[2]], Alternatives @@ params] &], Return[None, Module]];
  tragerVerbose[1, "route: linear split in the parameters (paramLinearSplit)", "parameters" -> params,
    "monomials" -> (Times @@ (params^#[[1]]) & /@ rules)];
  rs = Table[TragerIntegrate[Together[ru[[2]]/den], x, method], {ru, rules}];
  If[AnyTrue[rs, ListQ], Return[None, Module]];
  F = Sum[(Times @@ (params^rules[[k, 1]])) rs[[k]], {k, Length[rules]}];
  If[antiderivativeQ[f0, F, x], F, None]];

generalCurvesQ::usage = "generalCurvesQ[] is True when the general-curve engine may run after the radical routes decline: Trager`$GeneralCurves when it is True or False, else (Automatic) under a pinned Method -> \"Trager\" (Integrate`PinnedMethodQ[]), at the Automatic cascade's nested-radical stage 16a (Integrate`$TragerNestedStage, set by the cascade around that call only: inside its CPU budget, never resumed), and for TragerIntegrate or TragerIntegrateCurve called outside every Integrate (Integrate`InsideQ[] False): a direct call is a pinned request of the method, as Integrate`Trager[f, x] at the prompt is, so it gets the same engines.";
(* The direct entry outside Integrate (R4-C05).  The Automatic cascade's early
   Trager stage reaches TragerIntegrate through Integrate`Trager INSIDE an
   Integrate frame, where InsideQ is True and PinnedMethodQ False: it keeps
   the general engine out, for stage 16a and its budget, as before. *)
generalCurvesQ[] := Switch[Trager`$GeneralCurves, True, True, False, False,
  _, TrueQ[Integrate`PinnedMethodQ[]] || TrueQ[Integrate`$TragerNestedStage] || !TrueQ[Integrate`InsideQ[]]];

generalCurvesWhy::usage = "generalCurvesWhy[] is the clause of a decline reason that says why the general-curve engine gave no answer for an integrand it would take (several radicands, nested radicals): it was off (Trager`$GeneralCurves False, or Automatic at the cascade's early Trager stage, which leaves it to the nested-radical stage), or it has no integral basis over Q(params); \"\" when it was on (it ran and declined, or was not reached).";
generalCurvesWhy[] := Which[
  !generalCurvesQ[],
    "the general-curve engine is off here (Trager`$GeneralCurves is " <> ToString[Trager`$GeneralCurves] <>
      If[Trager`$GeneralCurves === False, "", "; it runs under a pinned Method -> \"Trager\", outside Integrate, and at the cascade's nested-radical stage"] <> ")",
  tragerParams =!= {} && !TrueQ[tragerOption["ParamIntegralBasis"]],
    "the general-curve engine does not take symbolic parameters without its integral basis over Q(params) (tragerOption[\"ParamIntegralBasis\"] is False)",
  True, ""];

(* the logarithmic-derivative screen (LogDerivative.m), once per outermost
   call: an integrand that is visibly Sum c u'/u (+ RootSums of P(L)) is
   answered before the component split, verified exactly; otherwise the
   algorithm runs unchanged (tragerLDScreened keeps nested calls out) *)
(* Root[p(x, #), k], an algebraic function given by its polynomial (R4-C06):
   the integrand is a function on the curve p(x, y) = 0 (y = the Root), so
   the curve entry integrates it there and y goes back to the Root.  The curve
   entry's answer is checked on the curve (an identity at every point of it),
   so it is an antiderivative wherever Root[p(x, #), k] is analytic: the root
   index is a locally constant choice of branch between the zeros of the
   discriminant.  One such Root (with its powers), integrand rational in x and
   it; a certificate on the curve is one for f (the same function field) *)
(* "AlgebraicPart" -> ap: the setting tragerAlgebraicPart for this call
   (Integrate's Method -> {"Trager", "AlgebraicPart" -> ap}) *)
TragerIntegrate[f0_, x_Symbol, method_String, "AlgebraicPart" -> ap_] :=
  If[MemberQ[{"Trager", "BronsteinLazy"}, ap],
    Block[{tragerAlgebraicPart = ap}, TragerIntegrate[f0, x, method]],
    {"failed", "AlgebraicPart must be \"Trager\" or \"BronsteinLazy\", not " <> ToString[ap, InputForm]}];

(* a certificate over Q(params) must not depend on the sign of a parameter *)
TragerIntegrate[f0_, x_Symbol, method_String : "Trager"] /; !TrueQ[tragerParamGuardOpen] && tragerParamsOf[f0, x] =!= {} :=
  tragerParamGuard[TragerIntegrate[f0, x, method], f0, x];

TragerIntegrate[f0_, x_Symbol, method_String : "Trager"] /; TrueQ[tragerOption["RootCurve"]] &&
    !FreeQ[f0, Root[fn_, _Integer] /; !FreeQ[fn, x]] && Length[DeleteDuplicates[Cases[f0, Root[fn_, _Integer] /; !FreeQ[fn, x], {0, Infinity}]]] === 1 :=
  Module[{rt = First[Cases[f0, Root[fn_, _Integer] /; !FreeQ[fn, x], {0, Infinity}]], Yr = rootCurveY, P, fy, r},
    P = Expand[Numerator[Together[rt[[1]][Yr]]]];
    fy = f0 /. rt -> Yr;
    If[!PolynomialQ[P, {x, Yr}] || !FreeQ[fy, Root[fn_, _Integer] /; !FreeQ[fn, x]] || !curveRationalFunctionQ[fy, x, Yr],
      Return[{"failed", "outside Trager's class: a Root object of x that is not a root of a polynomial in x and its slot"}, Module]];
    r = TragerIntegrateCurve[Together[fy], {P, Yr}, x, method];
    Which[
      MatchQ[r, {"not elementary", _String}], {"not elementary", "on the curve of the Root object: " <> r[[2]]},
      ListQ[r], r,
      True, tragerNoteRoute["RootCurve"]; r /. Yr -> rt]];
tragerOption["RootCurve"] = True;
rootCurveY::usage = "rootCurveY is the curve variable of the Root-object route of TragerIntegrate (one fixed symbol).";

TragerIntegrate[f0_, x_Symbol, method_String : "Trager"] /; !TrueQ[tragerLDScreened] := tragerRouteScope[
  Block[{tragerLDScreened = True},
    (* the answer's coefficients in their smallest form, once, at the
       outermost entry: the wrappers (an x-free factor taken out, radical
       content, constants written back) multiply after the presentation *)
    tidyAnswer[f0, x,
    With[{ld = If[MemberQ[{"Trager", "Kauers"}, method] && tragerParams === {} && tragerAlgConstants === {} &&
                   !TrueQ[tragerGeneralConstants],
                 tragerDescent[logDerivativeScreen[f0, x]], None]},
      If[ld =!= None, ld,
        With[{r = TragerIntegrate[f0, x, method]},
          (* a verified answer whose logarithmic part, built component by
             component, is one combination of logarithms in disguise *)
          If[ListQ[r] || !MemberQ[{"Trager", "Kauers", "Groebner"}, method] || tragerParams =!= {} || tragerAlgConstants =!= {} ||
             TrueQ[tragerGeneralConstants], r,
            tragerDescent[logDerivativeRecombine[f0, r, x]]]]]]]]];
tidyAnswer::usage = "tidyAnswer[f, x, r] is r when it is a failure list, else tidyCoefficients[f, r, x] (under tragerDescent).";
tidyAnswer[f_, x_Symbol, r_] := If[ListQ[r] || !FreeQ[r, $Failed | $Aborted], r, tragerDescent[tidyCoefficients[f, r, x]]];
TragerIntegrate[f0_, x_Symbol, method_String : "Trager"] := tragerDescent @ Module[{r, f = tragerExtractRadicalContent[f0, x], pc = None, ls},
  Trager`$LastEngine = "Radical";
  tragerVerbose[1, "TragerIntegrate", "integrand" -> f0, "x" -> x, "method" -> method];
  (* real roots Surd[u, n] of x: the principal radical u^(1/n) is the same
     element of the function field, so the integral is taken on it and mapped
     back to Surd, verified exactly and on the real line (surdIntegrate,
     Validate.m; fix C12) *)
  If[!FreeQ[f0, Surd],
    With[{sr = surdIntegrate[f0, x, TragerIntegrate[#, x, method] &]},
      If[sr =!= None, Return[sr, Module]]]];
  (* complex radical constants ((-3)^(1/4), (1 + I)^(1/3)) as powers of Root
     objects, which the evaluator never splits into atoms outside their field
     (complexRadicalRoots); the answer is mapped back exactly (the same
     numbers).  Only at the outermost entry *)
  If[tragerAlgConstants === {} && !TrueQ[tragerGeneralConstants],
    With[{crr = complexRadicalRoots[f0, x]},
      If[crr[[2]] =!= {},
        tragerVerbose[1, "route: complex radical constants as Root objects (complexRadicalRoots)", "rules back" -> crr[[2]]];
        Return[With[{r1 = TragerIntegrate[crr[[1]], x, method]}, If[ListQ[r1], r1, r1 /. crr[[2]]]], Module]]]];
  (* a radical whose radicand has a perfect-power factor (((x + 1)^3)^(1/3),
     Sqrt[x^3]): the exact algebraic function b^(1/q)/H as the generator
     (perfectPowerRadicals); only at the outermost entry *)
  If[tragerParams === {} && tragerAlgConstants === {} && !TrueQ[tragerGeneralConstants] &&
     TrueQ[tragerOption["PerfectPowerRadicals"]],
    With[{pp = perfectPowerRadicals[f0, x, method]},
      If[pp =!= None, Return[pp, Module]]]];
  (* an x-free factor c of f (Sqrt[Pi], Sqrt[2] beside a parameter, ...):
     Int c g = c Int g, and c g is elementary exactly when g is (c != 0) *)
  With[{cg = tragerConstantFactor[f0, x]},
    If[cg =!= None,
      tragerVerbose[1, "route: an x-free factor taken out (tragerConstantFactor)", "factor" -> cg[[1]]];
      Return[With[{r1 = constPointImage[f0, cg[[2]], x, TragerIntegrate[cg[[2]], x, method]]},
        If[ListQ[r1], r1, cg[[1]] r1]], Module]]];
  (* one transcendental constant (Pi or E) as a parameter of the integrand:
     Q(Pi) and Q(E) are isomorphic to Q(a) as fields, and elementary
     integrability is algebraic over the constant field, so the verdict over
     Q(a) is the verdict over Q(Pi) (tragerTranscendentalParameter) *)
  With[{tp = tragerTranscendentalParameter[f0, x, method]},
    If[tp =!= None, Return[tp, Module]]];
  (* radicals of symbolic parameters (Sqrt[a]): the parameter as a power of a
     fresh one, so the constant field is again a field of rational functions
     (tragerParamRadicals); only at the outermost entry *)
  If[tragerParams === {} && tragerAlgConstants === {} && TrueQ[tragerOption["ParamRadicals"]],
    With[{pr = tragerParamRadicals[f0, x, method]},
      If[pr =!= None, Return[pr, Module]]]];
  (* parameters that occur only through one product or quotient (a b in
     Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]]): one parameter c for it
     (tragerParamMonomial, section 25) *)
  If[tragerParams === {} && tragerAlgConstants === {} && TrueQ[tragerOption["ParamMonomial"]],
    With[{pm = tragerParamMonomial[f0, x, method]},
      If[pm =!= None, Return[pm, Module]]]];
  (* constants that only multiply (radicals of rationals, I), over a curve
     over Q: by linearity over Q(constants), one integration over Q per
     coordinate (constantLinearSplit) instead of the residue fields over
     Q(constants), whose splitting fields can be out of reach *)
  If[tragerAlgConstants === {} && !TrueQ[tragerGeneralConstants] && !TrueQ[tragerConstantI] &&
     TrueQ[tragerOption["ConstantLinearSplit"]],
    ls = constantLinearSplit[f0, f, x, method];
    If[ls =!= None, Return[ls, Module]]];
  (* symbolic parameters that only multiply (a x^2 + b): one integration over
     Q per monomial in the parameters (paramLinearSplit), instead of the
     residue fields over Q(params) *)
  If[tragerParams === {} && TrueQ[tragerOption["ParamLinearSplit"]],
    ls = paramLinearSplit[f0, f, x, method];
    If[ls =!= None, Return[ls, Module]]];
  (* radicals equal over a larger constant field (Sqrt[2 x] = Sqrt[2] Sqrt[x])
     become one radical: tragerExtractRadicalContent, an identity (Phase 4.3b C7) *)
  (* a general number field of constants (nested radicals, Root objects,
     AlgebraicNumber): its generators, the integrand rewritten in them
     (Constants.m).  Only at the outermost entry: a caller with the constant
     field already declared (Bronstein) keeps its own *)
  If[tragerAlgConstants === {} && !TrueQ[tragerGeneralConstants],
    pc = catchTrager[prepareConstantField[f, x]];
    If[tragerFailQ[pc], Return[failToList[pc], Module]];
    If[AssociationQ[pc], f = pc["f"]];
  If[AssociationQ[pc], tragerVerbose[1, "constant field (prepareConstantField)", "generators" -> pc["gens"], "integrand" -> pc["f"],
    If[KeyExistsQ[pc, "back"], "atoms from the primitive element" -> pc["back"], Sequence @@ {}]]];
    (* the atoms written in Trager's primitive element (constPrimitiveElement):
       integrate f over Q(theta), then theta back in the atoms *)
    If[AssociationQ[pc] && KeyExistsQ[pc, "back"],
      Return[With[{r1 = TragerIntegrate[pc["f"], x, method]}, If[ListQ[r1], r1, r1 /. pc["back"]]], Module]]];
  (* constant field Q(i) for Gaussian-rational constants (keeps an outer
     setting: Bronstein calls in with the flag already on) *)
  r = Block[{tragerConstantI = TrueQ[tragerConstantI] || !FreeQ[f, _Complex], tragerFactorableSeen = False,
             tragerGeneralConstants = TrueQ[tragerGeneralConstants] || AssociationQ[pc],
             tragerAlgConstants = If[tragerAlgConstants =!= {}, tragerAlgConstants,
               If[AssociationQ[pc], pc["gens"], tragerConstantsOf[f]]],
             tragerParams = If[tragerParams =!= {}, tragerParams, tragerParamsOf[f, x]]},
    Module[{r0},
      tragerVerbose[1, "constant field and parameters", "Q(i)" -> tragerConstantI, "algebraic constants" -> tragerAlgConstants,
        "parameters" -> tragerParams];
      r0 = Block[{tragerSpecResidualUsed = False}, {catchTrager[
        (* Phase 4.4: parameters over Q; with Q(i) or radical constants as well,
           not yet *)
        If[tragerParams =!= {} && (TrueQ[tragerConstantI] || tragerAlgConstants =!= {}),
          throwUnimplemented["Trager:parameters-with-constants", "symbolic parameters together with Q(i) or radical constants"]];
        tragerIntegrateBody[f, x, method]], tragerSpecResidualUsed}];
      (* a log part taken on the specialised residual that the final check
         did not confirm: once more with the exact residual *)
      (* a badly conditioned orbit answer: once more with factored logands
         (FactoredLogands.m, factoredAlternative) *)
      factoredAlternative[f, x, method,
        If[TrueQ[r0[[2]]] && tragerFailQ[r0[[1]]] && r0[[1, 1]] =!= "NonElementary",
          Block[{tragerSpecResidualOff = True}, catchTrager[tragerIntegrateBody[f, x, method]]],
          r0[[1]]]]]];
  (* the radical torsion past its budget: the same integrand on the curve
     q Y^n = p (Y = (p/q)^(1/n)) by the general engine, mapped back and
     verified; a certificate there is one for f (the same function field) *)
  If[MatchQ[r, tragerFail["Decline", _, a_Association /; TrueQ[Lookup[a, "generalFallback", False]]]],
    With[{g = generalTorsionFallback[f, x, method]}, If[g =!= None, Return[g, Module]]];
    (* neither engine decided an integrand inside the class: an in-scope
       incomplete site, counted by the completeness ratchet
       (tools/check_bronstein_completeness.py), not a silent budget decline
       (R4-C02: such declines were invisible to it) *)
    r = catchTrager[throwUnimplemented["TorsionModP:radical-budget",
      r[[2]] <> ", and the general engine gave no verdict"]]];
  (* symbolic parameters together with radical constants or I: the constants
     as further parameters (tragerConstantsAsParameters, section 25) *)
  If[MatchQ[r, tragerFail["Unimplemented", _, a_Association /; Lookup[a, "site", None] === "Trager:parameters-with-constants"]] &&
     TrueQ[tragerOption["ConstantsAsParameters"]],
    With[{g = tragerConstantsAsParameters[f0, x, method]}, If[g =!= None, Return[g, Module]]]];
  (* radicands that share irreducible factors (Sqrt[-x] beside Sqrt[x],
     Sqrt[1/x] beside Sqrt[x], Sqrt[x^2 - x] beside Sqrt[x] Sqrt[x - 1]):
     every radical rewritten over the irreducible factors with a locally
     constant unit (radicalBasisReduce, R4-B01/B02) *)
  If[tragerFailQ[r] && r[[1]] =!= "NonElementary" && TrueQ[tragerOption["RadicalBasis"]] &&
     tragerParams === {} && tragerAlgConstants === {} && !TrueQ[tragerConstantI],
    With[{rb = radicalBasisReduce[f0, x, method]}, If[rb =!= None, Return[rb, Module]]]];
  If[tragerFailQ[r], Return[failToList[r], Module]];
  (* over a general constant field: the radicals of constants the log part
     wrote (the residues' square roots) with their rational content taken
     out, kept only when the result verifies again (presentation) *)
  If[AssociationQ[pc],
    With[{t = Block[{tragerGeneralConstants = True, tragerAlgConstants = pc["gens"]}, constRadicalTidy[r, x]]},
      If[t =!= r && antiderivativeQ[f, t, x], r = t]]];
  r];

(* -------------------------------------------------------------------------- *)
(* The Kummer pieces' logarithms as one logarithm (TRAGER_PARAMETERS section   *)
(* 31).  The answer of a compositum split by Kummer classes is the sum of the  *)
(* pieces' answers.  For f = c L'/L with L = x + Sqrt[x - a] + Sqrt[x - b],    *)
(* the piece of the class M is c/[K:k] times the logarithmic derivative of    *)
(* the partial norm of L over the fixed field of the automorphisms that fix  *)
(* M, so the sum is  Sum_M (c/4) Log[N_M(L)] - (c/2) Log[N(L)]  (kc-03: 222   *)
(* leaves), equal to c Log[L] up to a constant.  The integrand itself names L *)
(* (the denominator of its usual form), and c is a constant when f is a      *)
(* logarithmic derivative.  Each candidate is screened numerically (f/(L'/L) *)
(* at two points of x, the parameters fixed, constant and a small rational)  *)
(* and kept only when antiderivativeQ proves it.  A presentation step: it    *)
(* never decides anything, and a candidate that fails leaves the answer of   *)
(* the pieces.  tragerOption["KummerOwnLogand"].                             *)
(* -------------------------------------------------------------------------- *)
tragerOption["KummerOwnLogand"] = True;

kummerOwnLogand::usage = "kummerOwnLogand[f, F, x] is ownLogand[f, F, x] over Q(params) with the option KummerOwnLogand on, else None.";
kummerOwnLogand[f_, Fx_, x_Symbol] := If[!TrueQ[tragerOption["KummerOwnLogand"]] || tragerParams === {}, None, ownLogand[f, Fx, x]];

ownLogand::usage = "ownLogand[f, F, x] is c Log[L], an antiderivative of f smaller than F (F = None: before any answer), when a radical factor L of a denominator of f has f = c L'/L with c a rational constant (screened at two numeric points, proved by antiderivativeQ); None otherwise.";
ownLogand[f_, Fx_, x_Symbol] := Module[{cands, ps = tragerParamsOf[f, x], pt, pts, cv, c, G},
  If[Fx =!= None && FreeQ[Fx, Log], Return[None, Module]];
  cands = DeleteDuplicates[Cases[{f}, Power[b_Plus, k_Integer?Negative] /;
      !FreeQ[b, Power[u_, _Rational] /; !FreeQ[u, x]] :> b, {0, Infinity}]];
  pt = Thread[ps -> (N[(17 + 3 #)/(11 + #)] & /@ Range[Length[ps]])];
  pts = {Append[pt, x -> 0.6180339887 + 0.3141592654 I], Append[pt, x -> 1.7320508 - 0.7071067 I]};
  Do[
    cv = Quiet[Check[(f/(D[L, x]/L)) /. #, $Failed] & /@ pts];
    If[!MemberQ[cv, $Failed] && AllTrue[cv, NumericQ] && Abs[cv[[1]]] > 10^-8 &&
       Abs[cv[[1]] - cv[[2]]] < 10^-8 Abs[cv[[1]]] && Abs[Im[cv[[1]]]] < 10^-8 Abs[cv[[1]]],
      c = Rationalize[Re[cv[[1]]], 10^-9];
      If[Head[c] === Integer || (Head[c] === Rational && Denominator[c] <= 64),
        G = c Log[L];
        If[(Fx === None || LeafCount[G] < LeafCount[Fx]) && antiderivativeQ[f, G, x],
          tragerVerbose[1, "presentation: the Kummer pieces' logarithms as one logarithm of the integrand (kummerOwnLogand)",
            "leaves" -> {LeafCount[Fx], LeafCount[G]}];
          Return[G, Module]]]],
    {L, cands}];
  (* a rational combination Sum_i c_i L_i'/L_i of two to four of them
     (TRAGER_PARAMETERS 33.5): 2 D[Log[x + y]] + D[Log[y - x^2]] with
     y = Sqrt[a + Sqrt[x^3 + 1]] ran past 300 s in the general engine over
     Q(a) (the residue polynomial by specialisation and the residue divisor
     ideals over Q(a)[z]) *)
  If[2 <= Length[cands] <= 4, Return[kummerOwnLogandCombination[f, Fx, x, cands, pt], Module]];
  None];

kummerOwnLogandCombination::usage = "kummerOwnLogandCombination[f, F, x, cands, pt] is Sum_i c_i Log[L_i], L_i in cands (two to four radical denominators of f), when f = Sum_i c_i L_i'/L_i with rational c_i: solved at numeric points (the parameters at pt), proved by antiderivativeQ, and smaller than F (F = None: before any answer); None otherwise.";
kummerOwnLogandCombination[f_, Fx_, x_Symbol, cands_List, pt_List] :=
    Module[{k = Length[cands], ptsk, A, bv, cs, G},
      ptsk = Table[Append[pt, x -> (0.6180339887 + 0.37 j) + (0.3141592654 - 0.23 j) I], {j, k + 2}];
      A = Quiet[Check[Table[(D[L, x]/L) /. p, {p, ptsk}, {L, cands}], $Failed]];
      bv = Quiet[Check[(f /. #) & /@ ptsk, $Failed]];
      If[A === $Failed || bv === $Failed || !MatrixQ[A, NumericQ] || !VectorQ[bv, NumericQ], Return[None, Module]];
      cs = Quiet[Check[LinearSolve[Take[A, k], Take[bv, k]], $Failed]];
      If[!VectorQ[cs, NumericQ] || Norm[A . cs - bv] > 10^-8 (1 + Norm[bv]) ||
         Max[Abs[Im[cs]]] > 10^-8 (1 + Max[Abs[cs]]), Return[None, Module]];
      cs = Rationalize[Chop[Re[#], 10^-9], 10^-9] & /@ cs;
      If[!AllTrue[cs, Head[#] === Integer || (Head[#] === Rational && Denominator[#] <= 64) &] || AllTrue[cs, # === 0 &],
        Return[None, Module]];
      G = Total[MapThread[#1 Log[#2] &, {cs, cands}]];
      If[(Fx === None || LeafCount[G] < LeafCount[Fx]) && antiderivativeQ[f, G, x],
        tragerVerbose[1, "presentation: a rational combination of the logarithms of the integrand's own denominators (kummerOwnLogand)",
          "coefficients" -> cs, "leaves" -> {LeafCount[Fx], LeafCount[G]}];
        G, None]];

(* -------------------------------------------------------------------------- *)
(* The constant of a locally constant unit (R4-B03; SI II section 13.4,        *)
(* Proposition ch13:prop:units).                                              *)
(*                                                                            *)
(* A product of principal radicals is the radical of the product only up to a *)
(* locally constant unit: Sqrt[(u - 1)^2] = eps (u - 1), Sqrt[(1 - x)/(1 + x)] *)
(* = eps Sqrt[1 - x^2]/(1 + x), ((x + 1)^3)^(1/3) = eps (x + 1), eps^q = c.   *)
(* The routes that take such a unit out (a component's rho, a Kummer piece's  *)
(* kappa, the parameters of perfectPowerRadicals and radicalBasisReduce)      *)
(* integrate with eps a constant: on each interval of the real line where the *)
(* unit keeps the value of the principal branch, the answer G(x, eps) is an   *)
(* antiderivative, but G's constant of integration is the same on every       *)
(* interval, so where eps changes value G jumps -- by an amount that is not a  *)
(* jump of the integrand's own antiderivative when the integrand is real and  *)
(* integrable on both sides (Integrate[Sqrt[x - 2 Sqrt[x - 1]], x] jumped by  *)
(* -2/3 at x = 2).  The repair picks the constants per unit: F + Sum c_k eps_k *)
(* (eps_k' = 0, so it is again an antiderivative), with                       *)
(*     J(x0) + Sum_k c_k (eps_k(x0+) - eps_k(x0-)) = 0                        *)
(* at every point x0 of the real line where a unit changes value and the      *)
(* integrand is real and finite on both sides, J(x0) the jump of F there (the *)
(* one-sided limits, exact) and the units' values on each side exact (they    *)
(* are constant on each interval between the real zeros and poles of the     *)
(* radicands, read at a rational point of it).  A unit that changes value     *)
(* only where the integrand is not real (x = -1 for ((x + 1)^3)^(1/3)) gives  *)
(* no equation.  When the system has no solution the answer is left as it is *)
(* (a unit taking one value on two intervals separated by a jump it cannot    *)
(* absorb; explicit steps would be the remaining repair).                     *)
(* -------------------------------------------------------------------------- *)
tragerOption["UnitContinuity"] = True;
tragerOption["UnitContinuityTime"] = 5;

unitRealPoints::usage = "unitRealPoints[exprs, x] is the sorted list of the exact real zeros and poles of the radicands rational in x of the radicals of exprs (Root objects or rationals; at most 16 points, factors over Q of degree at most 8), where a locally constant unit built from those radicals can change value on the real line; {} when there are none or too many.";
unitRealPoints[exprs_, x_Symbol] := Module[{bs, ps, pts = {}},
  bs = DeleteDuplicates[Cases[exprs, Power[b_, _Rational] /; !FreeQ[b, x] :> Together[b], {0, Infinity}]];
  bs = Select[bs, rationalFunctionQ[#, x] &];
  ps = DeleteDuplicates[Select[Flatten[{Numerator[#], Denominator[#]} & /@ bs], !FreeQ[#, x] &]];
  Do[Do[With[{fc = fl[[1]]},
        If[!FreeQ[fc, x] && PolynomialQ[fc, x],
          If[Exponent[fc, x] > 8 || !AllTrue[CoefficientList[fc, x], rationalNumberQ], Return[{}, Module]];
          pts = Join[pts, Table[Root[Function[Evaluate[fc /. x -> #1]], k], {k, CountRoots[fc, x]}]]]],
      {fl, FactorList[p]}],
    {p, ps}];
  pts = DeleteDuplicates[pts];
  If[Length[pts] > 16, Return[{}, Module]];
  SortBy[pts, N]];

unitSidePoint::usage = "unitSidePoint[pts, k, side] is a rational point strictly between the k-th point of the sorted list pts and its neighbour on side (-1 left, +1 right), close to the k-th point.";
unitSidePoint[pts_List, k_Integer, side_Integer] := Module[{x0 = N[pts[[k]], 30], nb, d},
  nb = If[side < 0, If[k > 1, N[pts[[k - 1]], 30], x0 - 2], If[k < Length[pts], N[pts[[k + 1]], 30], x0 + 2]];
  d = Min[Abs[nb - x0]/4, 1/2];
  Rationalize[x0 + side d, d/100]];

unitRealValueQ::usage = "unitRealValueQ[f, x, x1] is True when f is finite and real (30 digits) at the rational point x1.";
unitRealValueQ[f_, x_Symbol, x1_] := With[{v = Quiet[N[f /. x -> x1, 30]]},
  NumberQ[v] && Abs[Im[v]] < 10^-20 (1 + Abs[v])];

unitConstants::usage = "unitConstants[f, F, units, x] is the list of constants c_k making F + Sum c_k units[[k]] continuous at every point of the real line where a unit changes value and f is real and finite on both sides (see the section comment): None when no unit changes value there or F has no jump to repair, $Failed when the jumps cannot be measured exactly or the linear system has no solution.";
unitConstants[f_, F_, units_List, x_Symbol] := Module[{pts, cs, eqs = {}, xl, xr, du, lim, jl, jr, sol, any = False},
  pts = unitRealPoints[{f, units}, x];
  If[pts === {}, Return[None, Module]];
  cs = Table[Unique["Trager`Private`uc"], {Length[units]}];
  Do[
    xl = unitSidePoint[pts, k, -1]; xr = unitSidePoint[pts, k, 1];
    If[unitRealValueQ[f, x, xl] && unitRealValueQ[f, x, xr] &&
       (* a unit that keeps its value here, seen numerically first (cheap) *)
       AnyTrue[units, With[{d = Quiet[N[(# /. x -> xr) - (# /. x -> xl), 30]]}, !NumberQ[d] || Abs[d] > 10^-20] &],
      du = Quiet[RootReduce[(# /. x -> xr) - (# /. x -> xl)]] & /@ units;
      If[!AllTrue[du, NumericQ], Return[$Failed, Module]];
      If[!AllTrue[du, PossibleZeroQ],
        lim[dir_] := Quiet[Internal`CPUTimeConstrained[Limit[F, x -> pts[[k]], Direction -> dir], tragerOption["UnitContinuityTime"], $Failed]];
        jr = lim["FromAbove"]; jl = lim["FromBelow"];
        If[!NumericQ[jr] || !NumericQ[jl] || !FreeQ[{jl, jr}, DirectedInfinity | Indeterminate | ComplexInfinity],
          (* a singular point of the antiderivative: no equation there *)
          Continue[]];
        (* the limits checked numerically against F beside the point *)
        If[AnyTrue[{{jr, 1}, {jl, -1}}, Function[p, With[{v = Quiet[N[F /. x -> pts[[k]] + p[[2]] 10^-24, 50]]},
             !NumberQ[v] || Abs[v - N[p[[1]], 50]] > 10^-6]]], Return[$Failed, Module]];
        any = any || !PossibleZeroQ[jr - jl];
        AppendTo[eqs, (jr - jl) + du . cs == 0]]],
    {k, Length[pts]}];
  If[eqs === {} || !any, Return[None, Module]];
  sol = Quiet[Solve[eqs, cs]];
  If[!MatchQ[sol, {{__Rule}, ___}], Return[$Failed, Module]];
  (cs /. First[sol]) /. (# -> 0 & /@ cs)];

unitRealKeptQ::usage = "unitRealKeptQ[f, F, G, x] is True when G, F with constants of its units added, is real wherever F is, at the rational points beside the points where the units can change value (unitRealPoints, unitSidePoint) at which f is real: a constant must not move a real answer off the real line (a Limit of a logarithm read on another branch would).";
unitRealKeptQ[f_, F_, G_, x_Symbol] := Module[{pts = unitRealPoints[{f, F, G}, x]},
  AllTrue[Flatten[Table[unitSidePoint[pts, k, sd], {k, Length[pts]}, {sd, {-1, 1}}]],
    Function[x1, !unitRealValueQ[f, x, x1] || !unitRealValueQ[F, x, x1] || unitRealValueQ[G, x, x1]]]];

unitContinuity::usage = "unitContinuity[f, F, units, x] is the antiderivative F of f with the constants of its locally constant units chosen to match the principal branch on each real interval (unitConstants): F + Sum c_k units[[k]] when it verifies (antiderivativeQ), else F.  tragerOption[\"UnitContinuity\"] -> False leaves F as it is.";
unitContinuity[f_, F_, units_List, x_Symbol] := Module[{us, cs, G},
  us = DeleteDuplicates[Select[units, !FreeQ[#, x] &]];
  If[!TrueQ[tragerOption["UnitContinuity"]] || us === {} || tragerParams =!= {} || !FreeQ[F, RootSum | UnitStep | Integrate],
    Return[F, Module]];
  cs = unitConstants[f, F, us, x];
  If[!ListQ[cs] || AllTrue[cs, PossibleZeroQ], Return[F, Module]];
  G = F + cs . us;
  If[!unitRealKeptQ[f, F, G, x] || !antiderivativeQ[f, G, x], Return[F, Module]];
  tragerVerbose[1, "presentation: the constants of the locally constant units (unitContinuity, R4-B03)",
    "units" -> us, "constants" -> cs];
  G];

kummerUnits::usage = "kummerUnits[pieces, x] are the locally constant units M/P of the Kummer pieces {M, g, single} (KummerSplit): P the power-free root of M^L (KummerRadicals`PowerFreeRoot), L the least integer with M^L rational, which is what the piece was integrated with.";
kummerUnits[pieces_List, x_Symbol] := Module[{M, L, R},
  DeleteCases[Function[pc, M = pc[[1]];
      L = LCM @@ Append[Denominator /@ Cases[{M}, Power[_, e_Rational] :> e, {0, Infinity}], 1];
      R = Together[M^L];
      If[L === 1 || !FreeQ[R, Power[_?(!FreeQ[#, x] &), _Rational]], None,
        With[{u = M/KummerRadicals`PowerFreeRoot[R, L][[1]]}, If[FreeQ[u, x], None, u]]]] /@ pieces, None]];

perfectPowerRadicals::usage = "perfectPowerRadicals[f, x, method] integrates f when the radicand b of one of its radicals b^(m/q) (q the least common denominator of the exponents b carries in f) has a perfect q-th power factor, b = H^q R with H in Q(x) not constant: s = b^(1/q)/H is an exact algebraic function with s^q = R and s' = R' s/(q R) on every branch (b^(m/q) = (H s)^m, principal branches), so f is integrated with s written R^(1/q) and s put back in the answer; when R is free of x or R^(1/q) is itself a radical of f, s is a parameter u of the integration instead (u' = 0: s is then a locally constant multiple of R^(1/q)) and u is put back. The answer is verified (antiderivativeQ) against f as given. None when f has no such radical, the integration fails, or the answer carries a radical of R that is not a power of R^(1/q).";
(* Adversarial C15: ((x + 1)^3)^(1/3) is x + 1 only for x > -1 on the principal *)
(* branch, and the curve Y^3 = (x + 1)^3 is reducible: Trager's answer for      *)
(* 1/(x ((x + 1)^3)^(1/3) + 1) ran to 2135 leaves of Sqrt[21] constants (the    *)
(* conjugate components).  With u = ((x + 1)^3)^(1/3)/(x + 1) (u^3 = 1, u' = 0) *)
(* it is the rational 1/(u x^2 + u x + 1); likewise Sqrt[x^3] = x s with         *)
(* s = Sqrt[x^3]/x, s^2 = x: 2 x/(Sqrt[x^3] + 1) is 2 x/(x s + 1) (317 leaves). *)
perfectPowerRadicals[f_, x_Symbol, method_String] := Module[
  {pows, bases, data, rules = {}, back = {}, params = {}, ureduce = {}, f1, F1, F1r, F, rads, split, ok = True, cands},
  pows = radicalPowers[f, x];
  If[pows === {} || !FreeQ[f, _Complex | _Real] || tragerParamsOf[f, x] =!= {}, Return[None, Module]];
  bases = DeleteDuplicates[Together[First[#]] & /@ pows];
  (* only flat radicands are split; a nested radical is Unnest's, but a flat
     radical INSIDE one is split here: Sqrt[2 (x - 1)^2] in
     (2 + 3 Sqrt[2 (x - 1)^2])^(-1/3) is (x - 1) u with u^2 = 2 locally
     constant, and the image (2 + 3 u (x - 1))^(-1/3) is flat over Q(u) --
     Unnest would read y^2 = 2 (x - 1)^2 as a conic, which it is not (the
     curve is reducible over Q(Sqrt[2]), its Euler parameter y/(x - 1) a
     constant) *)
  bases = Select[bases, rationalFunctionQ[#, x] &];
  If[bases === {}, Return[None, Module]];
  (* b = H^q R: every factor of numerator and denominator whose multiplicity
     is at least q goes to H with Quotient[e, q] (the content stays in R).  A
     denominator of lower multiplicity stays: Sqrt[(1 + x)/(x - 1)] is
     already Trager's q^(n-1) p form, not a perfect power *)
  split[b_, q_] := Module[{h = 1, fl},
    fl = Join[FactorList[Numerator[b]], {#[[1]], -#[[2]]} & /@ FactorList[Denominator[b]]];
    Do[If[!FreeQ[fc[[1]], x], h = h fc[[1]]^(Sign[fc[[2]]] Quotient[Abs[fc[[2]]], q])], {fc, fl}];
    {h, Together[b/h^q]}];
  data = Function[b, With[{q = LCM @@ (Denominator[#[[2]]] & /@ Select[pows, Together[First[#]] === b &])},
    Append[split[b, q], q]]] /@ bases;
  (* {b, H, R, q} with a perfect power taken out *)
  data = Select[MapThread[Prepend[#2, #1] &, {bases, data}], !FreeQ[#[[2]], x] &];
  If[data === {} || !AllTrue[data, rationalFunctionQ[#[[3]], x] &], Return[None, Module]];
  Do[With[{b = d[[1]], H = d[[2]], R = d[[3]], q = d[[4]],
           (* the radicand as f writes it ((1 + x)^3, not its expansion) *)
           b0 = SelectFirst[pows, Together[First[#]] === d[[1]] &][[1]]},
      If[FreeQ[R, x] || MemberQ[bases, r_ /; rationalNumberQ[Together[r/R]]] ||
         MemberQ[DeleteCases[data, d][[All, 3]], r_ /; rationalNumberQ[Together[r/R]]],
        (* s a parameter: R^(1/q) free of x, or already a radical of f *)
        With[{u = Unique["Trager`Private`ppu"]},
          AppendTo[params, u];
          (* u^q = R exactly on every branch when R is free of x *)
          If[FreeQ[R, x], AppendTo[ureduce, {u, q, R}]];
          AppendTo[rules, Power[bb_, e_Rational] /; Together[bb] === b :> (H u If[FreeQ[R, x], 1, R^(1/q)])^(e q)];
          AppendTo[back, u -> b0^(1/q)/(H If[FreeQ[R, x], 1, R^(1/q)])]],
        AppendTo[rules, Power[bb_, e_Rational] /; Together[bb] === b :> (H R^(1/q))^(e q)];
        AppendTo[back, {R, q, b0^(1/q)/H}]]],
    {d, data}];
  (* with no parameter (every R non-constant and not already a radical of f)
     the generator s = b^(1/q)/H is what Trager's own canonical form and
     integral basis reach from b^(1/q): 2 x/(1 + Sqrt[x^3]) has 145 leaves
     directly and 155 through this route.  The route pays where the curve
     is reducible (R constant) or two radicands share R *)
  If[params === {}, Return[None, Module]];
  f1 = Together[f /. rules];
  tragerVerbose[1, "route: radicals of perfect powers (perfectPowerRadicals)", "integrand" -> f1,
    "back" -> back];
  F1 = If[params === {}, TragerIntegrate[f1, x, method],
    Block[{tragerParams = Sort[params]}, TragerIntegrate[f1, x, method]]];
  If[ListQ[F1] || !FreeQ[F1, TragerIntegrate | Integrate | $Failed], Return[None, Module]];
  (* the radicals of R written back as powers of s: B^t with B = kappa R,
     kappa > 0 rational, t q an integer, is kappa^t s^(t q) *)
  (* over the parameters each one written back is a radical expression:   *)
  (* their polynomials factored first (Sqrt[16 u - 4 u^2] is 2 Sqrt[u (4 - u)]) *)
  (* Candidates, compared after the units are written back (a form smaller
     in u can be larger in x): F1 as it is; its parameter polynomials
     factored; and its radicals of the parameters with their positive
     rational content taken out (Sqrt[16 u - 4 u^2] = 2 Sqrt[4 u - u^2], an
     identity for the principal branch) and the arguments of its logarithms
     and inverse tangents factored -- for 1/(x ((x + 1)^3)^(1/3) + 1),
     2 ArcTan[u (1 + 2 x)/Sqrt[4 u - u^2]]/Sqrt[4 u - u^2]: 129 -> 97 leaves
     in x (R4-B03).  The unit cannot be dropped: it is 1 on the real domain
     x > -1, but Exp[-2 Pi I/3] on x < -1, where the integrand is complex *)
  (* a unit with u^q = R, R free of x, is reduced modulo u^q - R: u^k ->
     R^Quotient[k, q] u^Mod[k, q] (exact; the answer's rational part then
     needs no Sqrt[2 (x - 1)^2]^2/(x - 1)^2 written back).  An extra
     candidate, beside F1 and its tidied forms (R4-B03's 97 leaves come from
     F1 unreduced) *)
  F1r = If[ureduce === {}, F1,
    Fold[Function[{G, ur}, With[{u = ur[[1]], q = ur[[2]], R = ur[[3]]},
        With[{red = {r_RootSum :> r, Power[u, k_Integer] /; k >= q || k < 0 :> R^Quotient[k, q] u^Mod[k, q]}},
          Quiet[Internal`CPUTimeConstrained[(Together /@ (G /. red)) /. red, tragerOption["RealFormTime"], G]]]]], F1, ureduce]];
  cands = {F1};
  If[params =!= {},
    With[{F2 = Quiet[Internal`CPUTimeConstrained[F1 /. {r_RootSum :> r,
          c_ /; FreeQ[c, x] && !FreeQ[c, Alternatives @@ params] && !AtomQ[c] && MatchQ[c, _Plus] :> Factor[c],
          (h : Log | ArcTan | ArcTanh)[a_] :> h[Factor[a]]}, tragerOption["RealFormTime"], F1]],
          F3 = Quiet[Internal`CPUTimeConstrained[(F1 /. {r_RootSum :> r,
            Power[b_, r_Rational] /; FreeQ[b, x] && !FreeQ[b, Alternatives @@ params] :>
              With[{c = Abs[FactorTermsList[Numerator[Together[b]]][[1]]/FactorTermsList[Denominator[Together[b]]][[1]]]},
                If[rationalNumberQ[c] && c > 0, c^r (Together[b/c])^r, Power[b, r]]]}) /.
            {r_RootSum :> r, (h : Log | ArcTan | ArcTanh)[a_] :> h[Factor[Together[a]]]}, tragerOption["RealFormTime"], F1]]},
      cands = DeleteDuplicates[{F1, F2, F3}]]];
  cands = DeleteDuplicates[Append[cands, F1r]];
  cands = Function[F0, Module[{Fc = F0 /. Cases[back, _Rule], okc = True},
      Do[With[{R = bk[[1]], q = bk[[2]], s = bk[[3]]},
          Fc = Fc /. Power[B_, t_Rational] /; !FreeQ[B, x] && FreeQ[B, Power[_, _Rational]] :>
            With[{k = Together[B/R]}, If[rationalNumberQ[k] && k > 0 && IntegerQ[t q], k^t s^(t q), okc = False; Power[B, t]]]],
        {bk, Cases[back, _List]}];
      If[okc, Fc, None]]] /@ cands;
  (* each also with its radicands and log/arctan arguments in lowest terms:
     u -> b^(1/q)/H written back into a radicand leaves (x - 1) u spelt
     -S/(x - 1) + x S/(x - 1), which Together cancels to S (the radicand is
     the same function, so the principal branch is too) *)
  cands = DeleteCases[cands, None];
  cands = DeleteDuplicates[Join[cands, Quiet[Internal`CPUTimeConstrained[
      # /. {r_RootSum :> r, Power[b_, e_Rational] /; !FreeQ[b, x] :> Power[Together[b], e],
           (h : Log | ArcTan | ArcTanh)[a_] /; !FreeQ[a, x] :> h[Together[a]]}, tragerOption["RealFormTime"], #]] & /@ cands]];
  F = SelectFirst[SortBy[cands, LeafCount], TrueQ[antiderivativeQ[f, #, x]] &, None];
  If[F === None, Return[None, Module]];
  tragerNoteRoute["PerfectPowerRadicals"];
  (* the units u, locally constant: their constants matched to the principal
     branch on each real interval (unitContinuity, R4-B03) *)
  unitContinuity[f, F, Cases[back, Rule[_, e_] :> e], x]];

tragerOption["RadicalBasis"] = True;
radicalBasisReduce::usage = "radicalBasisReduce[f, x, method] integrates f whose radicands share irreducible factors over Q (R4-B01/B02): every radicand b = c Prod p_i^(e_i) (c rational, p_i irreducible) with q the least common denominator of its exponents in f is written b^(1/q) = u Prod p_i^(e_i/q), u = b^(1/q)/Prod p_i^(e_i/q) a LOCALLY CONSTANT unit (u^q = c: which root depends on the region, not on a formula), taken as a parameter of the integration over Q(u) (u' = 0).  The answer has u put back as that quotient and is verified against f as given (antiderivativeQ).  When the integration over Q(u) gives no answer, u = one root of u^q = c (an algebraic constant) is tried for a certificate only: f equals f1(x, u_k) on each region and the u_k are conjugate over Q, so a certificate for one is one for every region.  None otherwise (the decline stands).  Formerly Sqrt[1/x] was identified with 1/Sqrt[x] (false for x < 0: internal AntiderivativeCheckFailed) and Sqrt[-x] beside Sqrt[x] was a compositum decline.";
radicalBasisReduce[f_, x_Symbol, method_String] := Module[
  {pows, bases, fl, facs, shared, rules = {}, back = {}, params = {}, consts = {}, qs = {}, f1, F1, F, rcs},
  pows = radicalPowers[f, x];
  If[pows === {} || !FreeQ[f, _Complex | _Real] || tragerParamsOf[f, x] =!= {}, Return[None, Module]];
  bases = DeleteDuplicates[Together[First[#]] & /@ pows];
  If[Length[bases] < 2 || !AllTrue[bases, rationalFunctionQ[#, x] &], Return[None, Module]];
  (* b = c Prod p^e over Q, p monic irreducible in x *)
  fl[b_] := Module[{l = Join[FactorList[Numerator[b]], {#[[1]], -#[[2]]} & /@ FactorList[Denominator[b]]], c = 1, pe = {}},
    Do[If[FreeQ[t[[1]], x], c = c t[[1]]^t[[2]],
        With[{lc = Coefficient[t[[1]], x, Exponent[t[[1]], x]]},
          c = c lc^t[[2]]; AppendTo[pe, {Expand[t[[1]]/lc], t[[2]]}]]], {t, l}];
    {c, pe}];
  facs = fl /@ bases;
  shared = Length[Flatten[facs[[All, 2]][[All, All, 1]]]] > Length[DeleteDuplicates[Flatten[facs[[All, 2]][[All, All, 1]]]]];
  If[!shared, Return[None, Module]];
  Do[With[{b = bases[[j]], c = facs[[j, 1]], pe = facs[[j, 2]],
           q = LCM @@ (Denominator[#[[2]]] & /@ Select[pows, Together[First[#]] === bases[[j]] &]),
           b0 = SelectFirst[pows, Together[First[#]] === bases[[j]] &][[1]], u = Unique["Trager`Private`rbu"]},
      With[{mono = Times @@ (Power[#[[1]], #[[2]]/q] & /@ pe)},
        (* a monic irreducible radicand is its own basis element: u = 1 *)
        If[c === 1 && Length[pe] === 1 && pe[[1, 2]] === 1,
          AppendTo[rules, Power[bb_, e_Rational] /; Together[bb] === b :> mono^(e q)],
          AppendTo[params, u]; AppendTo[consts, u -> c^(1/q)]; AppendTo[qs, q];
          AppendTo[rules, Power[bb_, e_Rational] /; Together[bb] === b :> (u mono)^(e q)];
          AppendTo[back, u -> b0^(1/q)/mono]]]],
    {j, Length[bases]}];
  If[params === {}, Return[None, Module]];
  f1 = Together[f /. rules];
  tragerVerbose[1, "route: radicands over their irreducible factors, units as parameters (radicalBasisReduce)", "integrand" -> f1, "back" -> back];
  F1 = Quiet[Block[{tragerParams = Sort[params]}, TragerIntegrate[f1, x, method]]];
  If[!ListQ[F1] && FreeQ[F1, TragerIntegrate | Integrate | $Failed],
    F = F1 /. back;
    If[TrueQ[antiderivativeQ[f, F, x]], tragerNoteRoute["RadicalBasis"];
      Return[unitContinuity[f, F, back[[All, 2]], x], Module]]];
  (* the generic answer may be singular at the units' actual values (on
     x < 0, Sqrt[x^3] = -x^(3/2) and 1/(1 + x^(3/2) + Sqrt[x^3]) is 1): f1 at
     EVERY tuple of unit values (u_j a root of u^q = c_j), joined by Lagrange
     interpolation in the units -- which are locally constant, so the join is
     F_t on the region where the units take the values t *)
  With[{li = radicalBasisInterpolate[f, f1, back, consts, qs, x, method]}, If[li =!= None, Return[li, Module]]];
  (* a certificate for f1 at the units' values near a generic point x0: f
     equals f1(x, u(x0)) on a neighbourhood of x0, and an elementary
     antiderivative of f would restrict to one there.  Each u(x0) is the root
     zeta^k c^(1/q) of u^q = c its 50-digit value singles out *)
  consts = Table[Module[{u = back[[j, 1]], ex = back[[j, 2]], c0 = consts[[j, 2]], q = qs[[j]], v, w, k},
      v = Quiet[N[ex /. x -> 37/17 + 3 I/11, 50]];
      w = If[NumberQ[v] && N[c0] != 0, v/N[c0, 50], None];
      k = If[w === None, None, Mod[Round[q Arg[w]/(2 Pi)], q]];
      u -> If[k === None || Abs[N[w - Exp[2 Pi I k/q], 40]] > 10^-30, $Failed, c0 (-1)^(2 k/q)]], {j, Length[back]}];
  If[!FreeQ[consts, $Failed], Return[None, Module]];
  rcs = Quiet[TragerIntegrate[f1 /. consts, x, method]];
  If[MatchQ[rcs, {"not elementary", _String}], tragerNoteRoute["RadicalBasis"];
    throwNonElementary["radicands over their irreducible factors (units u^q = c fixed at one root): " <> rcs[[2]], certificateRelayInfo[rcs]]];
  None];

radicalBasisInterpolate::usage = "radicalBasisInterpolate[f, f1, back, consts, qs, x, method] is radicalBasisReduce's join over the unit values: for every tuple t of roots (u_j^q_j = c_j, at most 16 tuples) f1(x, t) is integrated (constants), and F = Sum_t F_t Prod_j L_(j, t_j)(u_j) with L the Lagrange basis over the roots of u^q_j = c_j and u_j its locally constant expression; verified against f (antiderivativeQ). None when a tuple's integral is not an antiderivative or the check fails.";
radicalBasisInterpolate[f_, f1_, back_List, consts_List, qs_List, x_Symbol, method_String] := Module[
  {roots, tuples, Fs, lag, F},
  roots = MapThread[Function[{cr, q}, Table[cr[[2]] (-1)^(2 k/q), {k, 0, q - 1}]], {consts, qs}];
  tuples = Tuples[roots];
  If[Length[tuples] > 16, Return[None, Module]];
  Fs = Table[Quiet[TragerIntegrate[Together[f1 /. Thread[consts[[All, 1]] -> t]], x, method]], {t, tuples}];
  If[AnyTrue[Fs, ListQ[#] || !FreeQ[#, TragerIntegrate | Integrate | $Failed] &], Return[None, Module]];
  lag[j_, r_] := Product[If[rr === r, 1, (back[[j, 2]] - rr)/(r - rr)], {rr, roots[[j]]}];
  F = Sum[Fs[[i]] Product[lag[j, tuples[[i, j]]], {j, Length[qs]}], {i, Length[tuples]}];
  If[!TrueQ[antiderivativeQ[f, F, x]], Return[None, Module]];
  tragerNoteRoute["RadicalBasisInterpolate"];
  unitContinuity[f, F, back[[All, 2]], x]];

linearRadicandRational::usage = "linearRadicandRational[f, x] is an antiderivative of f when every radical of f is a power of one radicand a x + b (at least two different radicals): with t = (a x + b)^(1/N), N the least common denominator of the exponents, x = (t^N - b)/a makes f dx a rational g(t) dt; its integral is substituted back and verified (antiderivativeQ). None otherwise.";
linearRadicandRational[f_, x_Symbol] := Module[{pows, bases, b0, nn, a, b, t = Unique["Trager`Private`lrt"], g, G, F},
  pows = radicalPowers[f, x];
  If[Length[pows] < 2, Return[None, Module]];
  bases = DeleteDuplicates[Together[First[#]] & /@ pows];
  If[Length[bases] =!= 1, Return[None, Module]];
  b0 = Expand[First[bases]];
  If[!PolynomialQ[b0, x] || Exponent[b0, x] =!= 1, Return[None, Module]];
  a = Coefficient[b0, x, 1]; b = Coefficient[b0, x, 0];
  If[!rationalNumberQ[a] || !rationalNumberQ[b], Return[None, Module]];
  nn = LCM @@ (Denominator[Last[#]] & /@ pows);
  If[nn < 2 || nn > 60, Return[None, Module]];
  g = Together[(f /. Power[bb_, r_Rational] /; !FreeQ[bb, x] && Together[bb] === First[bases] :> t^(r nn))
        /. x -> (t^nn - b)/a] nn t^(nn - 1)/a;
  g = Together[g];
  If[!FreeQ[g, x] || !FreeQ[g, Power[_, _Rational]], Return[None, Module]];
  G = Quiet[Integrate[g, t]];
  If[!FreeQ[G, Integrate] || !FreeQ[G, x], Return[None, Module]];
  F = G /. t -> b0^(1/nn);
  If[TrueQ[antiderivativeQ[f, F, x]], tragerNoteRoute["LinearRadicandRational"]; F, None]];

(* -------------------------------------------------------------------------- *)
(* One radical of a radicand linear in x: the RootSum over the poles in t     *)
(* (R4-C03 follow-up).  With b = a x + b0 and t = b^(1/N) the curve is        *)
(* rational, x = (t^N - b0)/a, and f dx = g(t) dt with g = P/Q rational.      *)
(* When Q is squarefree the logarithmic part of the integral of g is          *)
(*     Sum_{Q(gamma) = 0} c(gamma) Log[t - gamma],  c = R/Q' mod Q            *)
(* (R the remainder of P by Q), one RootSum whose logands t - gamma are       *)
(* degree 1 in the radical: the smallest logands there are.  This is what the *)
(* u = x^k route reaches for 1/(x (x^24 + 1)^(1/24)): u = x^24, y^24 = u + 1, *)
(* dx/(x y) = y^22 dy/(y^24 - 1), and the answer is                           *)
(*     RootSum[#^24 - 1 &, Log[y - #]/# &]/24                                 *)
(* where the radical engine's Galois orbits over the cyclotomic factors gave  *)
(* the conjugate generators Sum_i gamma^(N-1-i) y^i / u, whose canonical      *)
(* logands (canonicalLogands) are degree N - 1 in y: 1503 leaves.  The route  *)
(* is built only when Q is a binomial t^m - c0 (the residues are the m-th    *)
(* roots of unity up to a constant factor: the family of c dx/(x y) and      *)
(* c y dx/x on y^m = G(x^k), deg G = 1 after u = x^k) with an irreducible     *)
(* factor of degree >= 3 over Q (with factors of degree <= 2, Sqrt[x + 1]/x,  *)
(* (x^4 + 1)^(1/4), the radical engine's real form is small).  Other poles    *)
(* (1/((1 + x^2) (x + 2)^(1/3))) keep the real form whatever its size.  The   *)
(* candidate is taken (rootSumOverRealForm, in                                *)
(* tragerIntegrateBody) only when the usual route's answer has a RootSum of   *)
(* its own or a real form of more than tragerOption["RootSumOverRealForm"]    *)
(* (256) leaves: x^(1/3)/(1 + x^2) keeps its 63-leaf real form, (x + 1)^(1/12)/x *)
(* (296 leaves of ArcTan and Log) and the u-image of 1/(x (x^24 + 1)^(1/24))  *)
(* (1238) become RootSums of 35 and 30 leaves.  Continuity on                 *)
(* the real line: for a real t, t - gamma with gamma non-real has an          *)
(* imaginary part of constant sign, so its Log never crosses the cut, and a   *)
(* real gamma has a real coefficient c(gamma) (R and Q' are rational), whose  *)
(* Log[t - gamma] changes only where t = gamma, a pole of g, so of f.  The    *)
(* answer is verified (antiderivativeQ); on any failure the usual route runs. *)
(* -------------------------------------------------------------------------- *)
linearRadicandRootSum::usage = "linearRadicandRootSum[f, x] is an antiderivative of f, Integrate[q(t), t] + RootSum[Q, c(#) Log[t - #] &] with t = (a x + b)^(1/N), when every radical of f is a power of ONE radicand a x + b (rational a, b; N the common denominator of the exponents) and f dx = (q + R/Q) dt with Q a squarefree binomial t^m - c0 (after the roots with c = 0 are dropped) with an irreducible factor of degree >= 3 over Q; c = R/Q' modulo Q (or 1/(Q'/R mod Q), whichever is smaller), the roots with c = 0 dropped. Verified (antiderivativeQ). None otherwise (tragerOption[\"LinearRadicandRootSum\"] -> False: always None). tragerIntegrateBody takes it over the usual route's answer by rootSumOverRealForm.";
tragerOption["LinearRadicandRootSum"] = True;
linearRadicandRootSum[f_, x_Symbol] := Module[
  {pows, bases, b0, nn, a, b, t = Unique["Trager`Private`lrt"], Z = Unique["Trager`Private`lrz"], g, P, Q, qq, R, h, inv, c, c1, cs, F, poly},
  If[!TrueQ[tragerOption["LinearRadicandRootSum"]] || tragerParams =!= {}, Return[None, Module]];
  pows = radicalPowers[f, x];
  If[pows === {}, Return[None, Module]];
  bases = DeleteDuplicates[Together[First[#]] & /@ pows];
  If[Length[bases] =!= 1, Return[None, Module]];
  b0 = Expand[First[bases]];
  If[!PolynomialQ[b0, x] || Exponent[b0, x] =!= 1, Return[None, Module]];
  a = Coefficient[b0, x, 1]; b = Coefficient[b0, x, 0];
  If[!rationalNumberQ[a] || !rationalNumberQ[b], Return[None, Module]];
  nn = LCM @@ (Denominator[Last[#]] & /@ pows);
  If[nn < 2, Return[None, Module]];
  g = Together[((f /. Power[bb_, r_Rational] /; !FreeQ[bb, x] && Together[bb] === First[bases] :> t^(r nn))
        /. x -> (t^nn - b)/a) nn t^(nn - 1)/a];
  If[!FreeQ[g, x] || !FreeQ[g, Power[_, _Rational]] || !FreeQ[g, I], Return[None, Module]];
  P = Expand[Numerator[g]]; Q = Expand[Denominator[g]];
  If[!PolynomialQ[P, t] || !PolynomialQ[Q, t] || Exponent[Q, t] < 3 ||
     !AllTrue[Flatten[{CoefficientList[P, t], CoefficientList[Q, t]}], rationalNumberQ], Return[None, Module]];
  (* simple poles only, and a factor of degree >= 3 *)
  If[Exponent[PolynomialGCD[Q, D[Q, t]], t] > 0, Return[None, Module]];
  If[Max[Exponent[First[#], t] & /@ FactorList[Q]] < 3, Return[None, Module]];
  {qq, R} = PolynomialQuotientRemainder[P, Q, t];
  If[R === 0, Return[None, Module]];
  (* the roots with residue 0 dropped *)
  h = PolynomialGCD[Q, R];
  If[Exponent[h, t] > 0, Q = Cancel[Q/h]; R = PolynomialRemainder[R, Q, t]];
  Q = Expand[Q/Coefficient[Q, t, Exponent[Q, t]]];
  (* the poles are the roots of a binomial t^m - c0 (the residues are the
     m-th roots of unity up to a factor): elsewhere the real form is kept *)
  If[Head[Q] =!= Plus || Length[Q] =!= 2 || Coefficient[Q, t, 0] === 0, Return[None, Module]];
  {Q, R} = {Q, R} /. t -> Z;
  (* c = R/Q' mod Q, through the inverse of Q' modulo Q *)
  inv = PolynomialExtendedGCD[D[Q, Z], Q, Z];
  If[Exponent[inv[[1]], Z] > 0, Return[None, Module]];
  c = Expand[PolynomialRemainder[Expand[R inv[[2, 1]]/inv[[1]]], Q, Z]];
  (* or 1/(Q'/R mod Q): Log[y - gamma]/gamma rather than gamma^23 Log[y - gamma] *)
  c1 = With[{iv = PolynomialExtendedGCD[R, Q, Z]},
    If[Exponent[iv[[1]], Z] === 0, 1/Factor[PolynomialRemainder[Expand[D[Q, Z] iv[[2, 1]]/iv[[1]]], Q, Z]], c]];
  cs = First[SortBy[{Factor[c], c, c1}, LeafCount]];
  poly = Integrate[qq, t];
  F = (poly + RootSum[Function[Evaluate[Q /. Z -> Slot[1]]], Function[Evaluate[(cs Log[t - Z]) /. Z -> Slot[1]]]]) /. t -> b0^(1/nn);
  tragerVerbose[1, "route: one radical of a linear radicand, RootSum over the poles in t (linearRadicandRootSum)", "antiderivative" -> F];
  If[TrueQ[antiderivativeQ[f, F, x]], F, None]];

xPowerReduce::usage = "xPowerReduce[f, x] is {k, g, u} when f = x^(k-1) g(x^k) syntactically for some k in 6..2 (f/x^(k-1) mentions x only through powers x^(j k)), so that Integrate[f, x] = G(x^k)/k with G' = g: an exact identity, valid for all complex x since u = x^k is entire. None otherwise.";
xPowerReduce[f_, x_Symbol] := Catch[
  Module[{u = Unique["u"], e, rule},
    Do[
      rule = Power[x, p_Integer /; Mod[p, k] == 0] :> u^(p/k);
      e = f/x^(k - 1);
      (* only an integrand with a radical in x: a rational one (1/x -> 1/u
         -> 1/v ...) would reduce forever, and gains nothing.  With a radical
         each step divides the radicand's exponents by k, so it terminates *)
      If[!FreeQ[e, x] && !FreeQ[e, Power[b_, _Rational] /; !FreeQ[b, x]] &&
         FreeQ[e /. rule, x], Throw[{k, e /. rule, u}, "xpow"]],
      {k, xPowerCandidates[f, x]}];
    None], "xpow"];

xPowerCandidates::usage = "xPowerCandidates[f, x] is the list of the k >= 2 for which f may be x^(k-1) g(x^k), largest first: the divisors of the gcd of the exponents of x in x f (every occurrence of x is then a power x^p with k | p); {} when x occurs to a power with gcd 1. Formerly k ran over 6, ..., 2 only, so 1/(x (x^7 + 1)^(1/11)) (k = 7) was not reduced and took the general route at genus 30 (R4-C03).";
xPowerCandidates[f_, x_Symbol] := Module[{h = ExpandAll[Together[x f]], pw, ex, k0},
  h = h /. Power[x, p_Integer] :> pw[p];
  If[!FreeQ[h, x], Return[{}, Module]];
  ex = DeleteDuplicates[Cases[h, pw[p_] :> Abs[p], {0, Infinity}, Heads -> True]];
  If[ex === {}, Return[{}, Module]];
  k0 = GCD @@ ex;
  If[k0 < 2, {}, Reverse[Rest[Divisors[k0]]]]];

shiftedPowerReduce::usage = "shiftedPowerReduce[f, x] is {k, g, u, c} when f(x) = (x + c)^(k-1) g((x + c)^k) (xPowerReduce after the shift x -> x - c), so that Integrate[f, x] = G((x + c)^k)/k with G' = g: c = 0 is xPowerReduce itself; otherwise c is read from the first radicand R of degree n >= 2 (the shift removing its x^(n-1) term, c = R_(n-1)/(n R_n), the only shift under which R can become a polynomial in x^k), and is taken only when R(x - c) is a polynomial in x^k for some k >= 2. None otherwise. An exact identity for all complex x (x -> x + c and u = (x + c)^k are entire).";
shiftedPowerReduce[f_, x_Symbol] := Module[{red = xPowerReduce[f, x], R, n, c, Rs, ks},
  If[red =!= None, Return[Append[red, 0], Module]];
  R = SelectFirst[Numerator[Together[First[#]]] & /@ radicalPowers[f, x], PolynomialQ[#, x] && Exponent[#, x] >= 2 &, None];
  If[R === None, Return[None, Module]];
  R = Expand[R]; n = Exponent[R, x];
  c = Coefficient[R, x, n - 1]/(n Coefficient[R, x, n]);
  If[c === 0 || !FreeQ[c, x], Return[None, Module]];
  Rs = Expand[R /. x -> x - c];
  ks = Flatten[Position[CoefficientList[Rs, x], e_ /; e =!= 0, {1}, Heads -> False]] - 1;
  If[GCD @@ ks < 2, Return[None, Module]];
  red = xPowerReduce[ExpandAll[f /. x -> x - c], x];
  If[red === None, None, Append[red, c]]];

tragerIntegrateBody::usage = "tragerIntegrateBody[f, x, method] is the body of TragerIntegrate: it throws instead of returning failure lists.";
tragerOption["WholeCurveLogPart"] = True;
wholeCurveGateQ::usage = "wholeCurveGateQ[coeffs, n, g, x] is True when at least two components a_i y^i (i >= 1) of f = Sum a_i y^i on y^n = g have a residue that is not rational over the constant field: the residue polynomial of its Hermite remainder (componentCurve, the shift to infinity, hermiteReduce, componentResiduePolynomial) has an irreducible factor of degree >= 2. Those are the integrands whose per-component log parts live over Q(zeta_m, residues) and are never recombined (R4-E01).";
wholeCurveGateQ[coeffs_List, n_Integer, g_, x_Symbol] := Module[{comps = Select[Range[n - 1], coeffs[[# + 1]] =!= 0 &]},
  (* one component: its log part already is the whole log part (beside the
     rational a_0), and the radical route's minimal-field orbits and
     presentation are tuned for it; the defect is in recombining several *)
  If[Length[comps] < 2, Return[False, Module]];
  Count[comps, i_ /; Module[{cc = componentCurve[n, g, i, x], degs},
    degs = Quiet[catchTrager[componentResidueDegrees[Together[coeffs[[i + 1]] cc["s"]], x, cc["m"], cc["G"]]]];
    ListQ[degs] && AnyTrue[degs, # >= 2 &]]] >= 2];

wholeCurveGate2Q::usage = "wholeCurveGate2Q[coeffs, g, x] is True for a square root (n = 2, f = a_0 + a_1 y) whose two residue families would recombine (R4-E02): a_0 and the component a_1 y both have a residue that is not rational -- the Rothstein-Trager resultant of a_0 (squarefree denominator) and the residue polynomial of a_1 y (componentResidueDegrees) each have an irreducible factor of degree >= 2, on a curve of positive genus. The component route integrates a_0 apart and its RootSum families are never merged: f = 6 y'/(2 - y^3) on y^2 = x^3 + x + 1 gave 6,832 leaves where the whole curve gives one family over Z^3 + 2.";
wholeCurveGate2Q[coeffs_List, g_, x_Symbol] := Module[{a0 = Together[coeffs[[1]]], num, den, Z = Unique["Trager`Private`wz"], R, cc, degs},
  If[Length[coeffs] =!= 2 || coeffs[[1]] === 0 || coeffs[[2]] === 0, Return[False, Module]];
  num = Numerator[a0]; den = Denominator[a0];
  If[!PolynomialQ[den, x] || Exponent[den, x] < 2 || Exponent[PolynomialGCD[den, D[den, x]], x] > 0, Return[False, Module]];
  num = PolynomialRemainder[num, den, x];
  R = Quiet[Resultant[den, num - Z D[den, x], x]];
  If[!PolynomialQ[R, Z] || !AnyTrue[Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &], Exponent[#[[1]], Z] >= 2 &],
    Return[False, Module]];
  cc = componentCurve[2, g, 1, x];
  (* positive genus only: on a rational curve (Sqrt[x^3] is Y^2 = x) the
     component route's orbits are principal one by one and its answer the
     smaller (Sqrt[x] Sqrt[4 x]/(Sqrt[x^3] + 1): 145 leaves against 200) *)
  If[cc["m"] =!= 2 || !TrueQ[Quiet[catchTrager[curveGenus[cc["m"], cc["G"], x]]] >= 1], Return[False, Module]];
  degs = Quiet[catchTrager[componentResidueDegrees[Together[coeffs[[2]] cc["s"]], x, cc["m"], cc["G"]]]];
  ListQ[degs] && AnyTrue[degs, # >= 2 &]];

componentResidueDegrees::usage = "componentResidueDegrees[c, x, m, G] is the list of the degrees of the irreducible factors of the residue polynomial of c(x) Y dx on Y^m = G (the first steps of integrateComponent: the shift when infinity is not regular, Hermite reduction, componentResiduePolynomial), {} when there is no log part.";
componentResidueDegrees[c_, x_Symbol, m_Integer, G_] := Module[{F = baseField[], B0, B, f, z, sh, w, her, cr, res, Z},
  If[m < 2 || !reducedCurveQ[m, G, x], Return[{}, Module]];
  B0 = curveBasis[m, G, x];
  f = PadRight[{0, tragerTogether[c]}, m];
  If[regularAtInfinityQ[F, B0, f], w = x; B = B0,
    z = Unique["z"]; sh = shiftCurve[c, m, G, x, z]; w = z; B = curveBasis[m, sh["G"], z]; f = PadRight[{0, sh["c"]}, m]];
  her = hermiteReduce[B, f];
  cr = tragerTogether[her["Remainder"][[2]]];
  If[cr === 0, Return[{}, Module]];
  res = componentResiduePolynomial[Numerator[cr], Denominator[cr], m, B["G"], w];
  If[res["R"] === 1, Return[{}, Module]];
  Z = res["Z"];
  Exponent[#[[1]], Z] & /@ Select[tragerFactorList[res["R"]], !FreeQ[#[[1]], Z] &]];

stripLogConstants::usage = "stripLogConstants[F, x] removes the x-free factors from every logand c u of F (Log[c u] -> Log[u], a constant change), and writes a remaining sum whose terms are mostly negative as its negative.";
stripLogConstants[F_, x_Symbol] := F /. Log[t_Times] :> Module[{v = Times @@ Select[List @@ t, !FreeQ[#, x] &], e},
    e = Expand[v];
    Log[If[Head[e] === Plus && 2 Count[List @@ e, w_ /; Internal`SyntacticNegativeQ[w]] > Length[e], Expand[-e], v]]] /;
  AnyTrue[List @@ t, FreeQ[#, x] &];

wholeCurvePresentOnce::usage = "wholeCurvePresentOnce is True (Block) during the general engine's run inside wholeCurveIntegral: presentCurveAnswer then leaves an answer with a RootSum as computed, since wholeCurveIntegral presents the answer after the map back to the radical (presentable).";
wholeCurveY::usage = "wholeCurveY is the curve variable of wholeCurveIntegral (one fixed symbol: no symbol interned per call).";
wholeCurveIntegral::usage = "wholeCurveIntegral[f, coeffs, n, g, yexpr, x, method] integrates f = Sum a_i y^i (y = yexpr, y^n = g) by the general engine on the whole curve Y^n - g (TragerIntegrateCurve, which declares its own constant field): the answer with Y -> yexpr, verified (antiderivativeQ) and presented (presentable); a certificate thrown on; None otherwise (the component route follows).";
wholeCurveIntegral[f_, coeffs_List, n_Integer, g_, yexpr_, x_Symbol, method_String] := Module[{Yw = wholeCurveY, gn, gd, fy, r, F},
  gn = Numerator[Together[g]]; gd = Denominator[Together[g]];
  (* y^n = gn/gd: with V = gd y, V^n = gn gd^(n-1), a polynomial curve *)
  fy = Together[Sum[coeffs[[i + 1]] (Yw/gd)^i, {i, 0, n - 1}]];
  r = Quiet[Block[{tragerAlgConstants = {}, tragerConstantI = False, tragerGeneralConstants = False,
      tragerCurveConstantsDeclared = False, tragerCurveShapeChecked = False, wholeCurvePresentOnce = True},
    TragerIntegrateCurve[fy, {Expand[Yw^n - gn gd^(n - 1)], Yw}, x, method]]];
  tragerVerbose[1, "route: the general engine on the whole curve (wholeCurveIntegral)", "value" -> r];
  Which[
    MatchQ[r, {"not elementary", _String}], tragerNoteRoute["WholeCurve"];
      throwNonElementary["on the whole curve: " <> r[[2]], certificateRelayInfo[r]],
    ListQ[r] || !FreeQ[r, Integrate | $Failed | $Aborted], tragerNoteRoute["WholeCurveDeclined"]; None,
    True,
      F = r /. Yw -> gd yexpr;
      If[!antiderivativeQ[f, F, x], tragerNoteRoute["WholeCurveUnverified"]; Return[None, Module]];
      tragerNoteRoute["WholeCurve"];
      (* the logarithms recombined into the few they equal, as the component
         route does before presentation (verified there) *)
      F = logDerivativeRecombine[f, F, x];
      (* x-free factors out of the logands (the curve engine writes its
         generator up to a constant: Log[(-22 + 25/Sqrt[2]) (-Sqrt[2] - x - y)]),
         a sign with them; kept when it verifies again *)
      With[{F2 = stripLogConstants[F, x]},
        If[F2 =!= F && LeafCount[F2] < LeafCount[F] && TrueQ[antiderivativeQ[f, F2, x]], F = F2]];
      With[{pres = presentable[f, F, x]}, If[pres =!= F && antiderivativeQ[f, pres, x], pres, F]]]];

tragerIntegrateBody[f_, x_Symbol, method_String] := Block[{tragerBodyIntegrand = f},
  tragerVerboseNest["integrand",
    tragerVerbose[1, "integrand", "f" -> f, "x" -> x];
    (* one radical of a radicand linear in x whose poles in t = radical have a
       factor of degree >= 3 (also the image of the u = x^k route): the
       RootSum of logands t - gamma (linearRadicandRootSum) replaces the
       engine's answer when that has a RootSum of its own or a real form
       beyond tragerOption["RootSumOverRealForm"] leaves *)
    With[{cand = linearRadicandRootSum[f, x]},
      If[cand === None, tragerIntegrateBodyRun[f, x, method],
        rootSumOverRealForm[cand, catchTrager[tragerIntegrateBodyRun[f, x, method]]]]]]];

tragerOption["RootSumOverRealForm"] = 256;
rootSumOverRealForm::usage = "rootSumOverRealForm[cand, r] is the answer of tragerIntegrateBody when linearRadicandRootSum gave the verified candidate cand and the usual route gave r (a value or a tragerFail object): cand when r failed, contains a RootSum, or is larger than tragerOption[\"RootSumOverRealForm\"] (256) leaves and than cand; r otherwise (the real form is kept where it is of moderate size: x^(1/3)/(1 + x^2), 63 leaves, against a 28-leaf RootSum). A presentation choice between two verified antiderivatives.";
rootSumOverRealForm[cand_, r_] := Which[
  tragerFailQ[r] || !FreeQ[r, RootSum] ||
    (LeafCount[r] > tragerOption["RootSumOverRealForm"] && LeafCount[r] > LeafCount[cand]),
    tragerNoteRoute["LinearRadicandRootSum"]; cand,
  True, r];
tragerIntegrateBodyRun::usage = "tragerIntegrateBodyRun[f, x, method] is tragerIntegrateBody[f, x, method] without its own trace level (tragerVerboseNest).";
tragerIntegrateBodyRun[f_, x_Symbol, method_String] := Module[
  {cf, n, g, yh, yexpr, coeffs, total, cc, res, Yexpr, rho, part, rat, comps = {}, units = {}, ucs},
  If[!MemberQ[{"Trager", "Kauers", "Groebner"}, method], throwDecline["unknown method " <> method]];
  (* u = x^k: integrate g(u) and substitute back, when f = x^(k-1) g(x^k); the
     reduced integrand has a radical of lower degree, or one radical where f
     looked like several.  On failure the normal path runs. *)
  (* u = (x + c)^k when the radicands are polynomials in (x + c)^k
     (shiftedPowerReduce): ((x + 1)^2 + 1)^(1/k)/(x + 1) is (u + 1)^(1/k)/(2 u)
     with u = (x + 1)^2, a rational curve, where Y^k = (x + 1)^2 + 1 has genus
     about k/2 (C03: k = 10 took 143 s with a 4068-leaf answer, k = 13 and 20
     no answer) *)
  With[{red = shiftedPowerReduce[f, x]},
    If[red =!= None,
      tragerVerbose[1, "route: u = (x + c)^k (xPowerReduce)", "k" -> red[[1]], "c" -> red[[4]], "integrand in u" -> red[[2]]];
      With[{r = Block[{$realArcTanhHold = True}, catchTrager[tragerIntegrateBody[red[[2]], red[[3]], method]]]},
        If[!tragerFailQ[r],
          (* no Together: it can merge radicals across branches.  After a
             shift the radicands are expanded back, the integrand's own
             spelling (Sqrt[x^2 + 2 x + 2], not Sqrt[1 + (1 + x)^2]) *)
          (* (the rules carry the expanded radicands as values: a RootSum's
             Function body is held, where an Expand on the right of :> would
             stay unevaluated) *)
          With[{F = If[red[[4]] === 0, #, # /. ((# -> Expand[#]) & /@ DeleteDuplicates[
                      Cases[#, Power[b_, _Rational] /; !FreeQ[b, x] && PolynomialQ[b, x] :> b, {0, Infinity}]])] &[
                      (r /. red[[3]] -> (x + red[[4]])^red[[1]])/red[[1]]]},
            (* the logands canonical in x: a rational factor u^k = (x + c)^(n k)
               of the image's logands split into its own logarithm *)
            (* the ArcTanh oriented on the user's real line (held in u) *)
            If[antiderivativeQ[f, F, x], Return[realArcTanhForm[f, canonicalLogands[F, f, x], x], Module]]]]]]];
  (* every radical a power of ONE radicand linear in x, with at least two
     different radicals ((x - 2)^(1/2) and (x - 2)^(1/3)): the curve
     t^N = a x + b is rational, x = (t^N - b)/a, and f dx = g(t) dt with g
     rational.  Its integral, with t = (a x + b)^(1/N), is the antiderivative
     in the radicals of the integrand (FriCAS's form, M6).  Verified, else the
     usual route (tragerOption["LinearRadicandRational"]) *)
  If[TrueQ[tragerOption["LinearRadicandRational"]],
    With[{lr = linearRadicandRational[f, x]}, If[lr =!= None,
      tragerVerbose[1, "route: rational curve t^N = a x + b (linearRadicandRational)", "antiderivative" -> lr]; Return[lr, Module]]]];
  (* several flat radicands (a compositum, which canonicalForm declines): the
     Kummer split writes f = Sum g M and each piece goes through one radical
     (src/internal/mixed/KummerRadicals.m); a piece alone in its class and
     proven non-elementary certifies f *)
  (* over Q(params): a compositum integrand that is c L'/L for a radical
     factor L of its own denominator is answered by c Log[L] before the
     Kummer pieces are integrated (kummerOwnLogand, verified) *)
  If[tragerParams =!= {} && Length[DeleteDuplicates[Together[First[#]] & /@ radicalPowers[f, x]]] >= 2,
    With[{own = kummerOwnLogand[f, None, x]}, If[own =!= None, Return[own, Module]]]];
  With[{ks = If[Length[DeleteDuplicates[Together[First[#]] & /@ radicalPowers[f, x]]] >= 2,
               (* over Q(params) the exponents reduced (KummerRadicals`$ReduceExponents):
                  two monomials with a rational quotient are one piece through one
                  radical, not a compositum for the general engine over Q(params)
                  (D[Sqrt[x + a] (x + 2)^(1/3), x]: 30 s -> see TRAGER_PARAMETERS
                  section 22) *)
               With[{k0 = Block[{KummerRadicals`$ReduceExponents = tragerParams =!= {} && TrueQ[tragerOption["KummerReduceExponents"]]},
                       KummerRadicals`KummerSplit[f, x]]},
                 If[k0 === None, tragerKummerRationalized[f, x, method], k0]], None]},
    If[ks =!= None,
      tragerVerbose[1, "route: KummerSplit (f = Sum g M)", "Kummer classes" -> Length[ks], "{M, g, alone in its class}" -> ks];
      With[{kr = KummerIntegrate[ks, f, x,
                   {Function[h, With[{r = catchTrager[tragerVerbose[1, "Kummer piece", "g M" -> h];
                                   (* a one-class split is an identity (h = f as functions), so a
                                      certificate at s = theta on h is one for f (ConstPoint.m) *)
                                   If[Length[ks] === 1, constPointImage[f, h, x, tragerIntegrateBody[h, x, method]],
                                     tragerIntegrateBody[h, x, method]]]},
                                   If[tragerFailQ[r], failToList[r], r]]]}]},
        Switch[kr,
          {"not elementary", __}, throwNonElementary["Kummer piece: " <> kr[[2]], certificateRelayInfo[kr]],
          {"failed" | "implementation incomplete", __}, Null,
          _, tragerVerbose[1, "Kummer back: the pieces' answers summed", "antiderivative" -> kr];
             (* the pieces' logarithms may be one logarithm of a factor of
                the integrand (kummerOwnLogand): kept when verified *)
             With[{own = kummerOwnLogand[f, kr, x]}, If[own =!= None, Return[own, Module]]];
             (* each piece g M was integrated as g P, M = kappa P with kappa a
                locally constant unit: its constant chosen to match the
                principal branch on each real interval (unitContinuity, R4-B03:
                Sqrt[(1 - x)/(1 + x)] + 1/Sqrt[(1 + x)/(1 - x)] jumped by 2 Pi
                at x = 1) *)
             Return[unitContinuity[f, presentLogs[f, tragerParamPresent[f, kr, x], x], kummerUnits[ks, x], x], Module]]]]];
  (* nested radicals, which canonicalForm rejects: exact changes of variable
     down to flat radicals (src/internal/algebraic/Unnest.m), the image
     integrated here, the answer mapped back and verified *)
  If[Unnest`NestedRadicalQ[f, x],
    With[{un = Unnest`UnnestRadicals[f, x]},
      If[ListQ[un], Return[tragerIntegrateUnnested[f, x, un, method], Module]]]];
  (* the general engine, last: several radicands the Kummer split could not
     separate, or nested radicals Unnest could not flatten -- one plane curve
     by a primitive element (Surface.m).  Only after those routes DECLINED;
     its own decline falls through to canonicalForm's diagnosis *)
  If[generalCurvesQ[] &&
     (Length[DeleteDuplicates[Together[First[#]] & /@ radicalPowers[f, x]]] >= 2 || Unnest`NestedRadicalQ[f, x]),
    With[{gr = catchTrager[tragerIntegrateGeneralSurface[f, x, method]]},
      If[!tragerFailQ[gr], Return[gr, Module]];
      If[gr[[1]] === "NonElementary", Throw[gr, "TragerFail"]]]];
  cf = canonicalForm[f, x];
  n = cf["n"]; coeffs = cf["coeffs"];
  tragerVerbose[1, "canonical form (Validate.m): f = Sum a_i(x) y^i, y^n = g", "y" -> If[n === 1, None, radicalExpression[cf]], "n" -> n,
    "g" -> cf["g"], "{a_0, ..., a_(n-1)}" -> coeffs];
  (* no radical: a rational function over Q or a number field -- the rational
     integrator's answer, verified like every other one *)
  If[n === 1,
    total = rationalIntegral[coeffs[[1]], x];
    spotCheck[f, total, x];
    Return[total]];
  g = cf["g"]; yh = cf["y"]; yexpr = radicalExpression[cf];
  (* the log part on the whole curve (R4-E01, W4): a radical of index n >= 3
     whose components have irrational residues goes to the general engine on
     y^n = g, which computes ONE residue polynomial and ONE log part for the
     whole integrand and runs its trace certificate after the constructive
     attempt.  Per component a_i y^i the residues lie in Q(zeta_n, ...), each
     component paid the trace certificate first and the log parts were never
     recombined: (x^2 + 3)^(1/5) took 100 s and 35,100 leaves where the curve
     engine takes 0.3 s and 88 leaves.  A certificate there is one for f (the
     same function field); a decline falls through to the components *)
  (* a square root whose a_0 and a_1 y families recombine (R4-E02,
     wholeCurveGate2Q) goes there as well *)
  If[TrueQ[tragerOption["WholeCurveLogPart"]] && tragerParams === {} &&
     If[n >= 3, wholeCurveGateQ[coeffs, n, g, x], n === 2 && wholeCurveGate2Q[coeffs, g, x]],
    With[{wc = wholeCurveIntegral[f, coeffs, n, g, yexpr, x, method]}, If[wc =!= None, Return[wc, Module]]]];
  rat = rationalIntegral[coeffs[[1]], x];
  Do[
    If[coeffs[[i + 1]] =!= 0,
      cc = componentCurve[n, g, i, x];
      tragerVerbose[1, "component a_" <> ToString[i] <> " y^" <> ToString[i], "curve {m, G}: Y^m = G" -> {cc["m"], cc["G"]},
        "Y = y^i/s, s" -> cc["s"], "exact" -> cc["exact"]];
      res = integrateCurve[Together[coeffs[[i + 1]] cc["s"]], x, cc["m"], cc["G"], method];
      (* The generator in terms of the user's radical.  On an exact curve Y = *)
      (* yh^i/s is expressed in the symbol yh and every power of yh reduced    *)
      (* modulo yh^n = g before yh is replaced by the radical, which keeps the *)
      (* logands in the lowest powers of the user's radical.                 *)
      If[cc["exact"],
        rho = 1;
        part = componentExpression[res, yh^i/cc["s"], reduceRadicalPowers[#, yh, n, g] &] /. yh -> yexpr,
        Yexpr = If[cc["m"] === 1, 1, cc["G"]^(1/cc["m"])];
        rho = (yexpr^i/cc["s"])/Yexpr;
        part = componentExpression[res, Yexpr, Together]];
      (* the component's locally constant unit (R4-B03): rho itself, or, on
         an exact curve whose generator yh^i/s has s depending on x, the
         generator over the principal radical of G *)
      AppendTo[comps, {rho, part}];
      AppendTo[units, Which[!FreeQ[rho, x], rho,
        !FreeQ[cc["s"], x], (yexpr^i/cc["s"])/If[cc["m"] === 1, 1, cc["G"]^(1/cc["m"])],
        True, None]]],
    {i, 1, n - 1}];
  total = rat + Total[Times @@@ comps];
  (* the constants of the units, chosen to match the principal branch on
     each real interval (unitConstants), here for an algebraic answer (a
     logarithm's constant read by Limit before the presentation can sit on
     another branch; those answers are repaired after it, unitContinuity): a
     component rho part becomes rho (part + c), its polynomial part factored
     (Sqrt[x - 2 Sqrt[x - 1]]: (u - 1)^2 (2 u + 1)/3 times Sqrt[(u - 1)^2]/(u - 1),
     continuous at u = 1).  An exact component's unit (its generator over
     the principal radical of G) is left to unitContinuity after the
     presentation, as a summand c times the unit, so the presented form of
     the rest is kept *)
  If[MemberQ[MapThread[#1 === #2[[1]] &, {units, comps}], True] && tragerParams === {} &&
     TrueQ[tragerOption["UnitContinuity"]] && FreeQ[total, RootSum | Log | ArcTan | ArcTanh],
    With[{rhos = DeleteDuplicates[Select[comps[[All, 1]], !FreeQ[#, x] &]]},
      ucs = unitConstants[f, total, rhos, x];
      If[ListQ[ucs] && !AllTrue[ucs, PossibleZeroQ],
        With[{cl = MapThread[Rule, {rhos, ucs}]},
          With[{G = rat + Total[Function[cp, If[FreeQ[cp[[1]], x], Times @@ cp,
                cp[[1]] Factor[Together[cp[[2]] + (cp[[1]] /. cl)]]]] /@ comps]},
            If[unitRealKeptQ[f, total, G, x] && antiderivativeQ[f, G, x],
              tragerVerbose[1, "the constants of the locally constant units (unitConstants, R4-B03)", "units" -> cl, "antiderivative" -> G];
              total = G]]]]]];
  (* the units in the integrand's own spelling of its radical (Sqrt[x^2 (x + 2)],
     not the expanded Sqrt[2 x^2 + x^3] of the canonical form) *)
  units = With[{bs = radicalPowers[f, x][[All, 1]]},
    DeleteCases[units, None] /. Power[B_, r_Rational] /; !FreeQ[B, x] :>
      Power[SelectFirst[bs, Together[# - B] === 0 &, B], r]];
  total = evaluateRootSumBodies[total];
  tragerVerbose[1, "the components reassembled", "antiderivative" -> total];
  (* the components' logarithms recombined into the few they equal, before
     the presentation passes spend seconds on the long form (LogDerivative.m;
     verified there).  The recombined form then goes through the same
     presentation as any other answer -- the real form and the continuity
     repair included (returning it directly skipped them: RootSums over
     x^(1/3) for the C04 reproducer 3/(x^(5/3) (1 + x^2))) *)
  If[tragerParams === {} && n > 2, total = logDerivativeRecombine[f, total, x]];
  (* the exact check on the PRESENTED answer, which is what is returned and
     is usually much smaller (G-s11-sqrt-klein-022: 0.6 s against 20 s on the
     raw sum of degree-12 logands); when PossibleZeroQ cannot confirm the
     presented form, the raw answer is checked and returned instead
     (tragerOption["CheckPresented"]; False: the raw answer first, as before) *)
  (* the presentation can move a constant between intervals: the units'
     constants are checked again on what is returned (unitContinuity) *)
  If[TrueQ[tragerOption["CheckPresented"]],
    With[{pres = presentable[f, total, x]},
      If[pres =!= total && tragerVerboseCheck[f, pres, x, "the presented answer"], Return[unitContinuity[f, pres, units, x], Module]];
      spotCheck[f, total, x];
      Return[unitContinuity[f, total, units, x], Module]]];
  spotCheck[f, total, x];
  unitContinuity[f, presentable[f, total, x], units, x]];

(* -------------------------------------------------------------------------- *)
(* A compositum over Q(params) with a radical sum in the denominator.          *)
(*                                                                            *)
(* The general-curve engine does not run over Q(params) (its integral basis   *)
(* is the van Hoeij kernel over Q or a number field), so a compositum of flat *)
(* radicals with parameters is reduced to simple radicals instead: the        *)
(* denominator is cleared in the Kummer ring (KummerRationalize, an identity  *)
(* of functions), the Kummer split writes f = Sum g M, and each piece g M     *)
(* goes through one radical over Q(params) (KummerIntegrate).                 *)
(*                                                                            *)
(* Soundness.  Let K = C(x)(s_1, ..., s_k), s_i^q_i = b_i, and G its Kummer   *)
(* group, acting by s_i -> zeta_i s_i.  It commutes with d/dx.  The pieces    *)
(* g M with M alone in its class are the components of f in distinct          *)
(* characters chi of G.  If f = v' + Sum c_j u_j'/u_j with v, u_j in K        *)
(* (Liouville), the projection pi_chi = |G|^-1 Sum chi(sigma)^-1 sigma gives  *)
(* g M = (pi_chi v)' + |G|^-1 Sum_sigma Sum_j chi(sigma)^-1 c_j               *)
(* sigma(u_j)'/sigma(u_j): elementary over K.  By Liouville's theorem again   *)
(* (g M lies in the subfield C(x)(M), K an algebraic extension of it) it is   *)
(* then elementary over C(x)(M).  So a certificate for one such piece is a    *)
(* certificate for f.  An answer is the sum of the verified piece answers.    *)
(*                                                                            *)
(* Order.  A certificate needs only one piece, which is often the cheapest:   *)
(* on 1/(Sqrt[x] + (x + a)^(1/3)) the non-elementary piece x^(3/2)            *)
(* (x + a)^(2/3)/(a^2 + 2 a x + x^2 - x^3) is certified in 0.03 s, while the  *)
(* pieces before it take seconds each.  So every piece alone in its class is  *)
(* first screened under a CPU budget (tragerOption["KummerScreenBudget"]),    *)
(* and a certificate there ends the integral.  The screen never answers: an   *)
(* expired budget or an elementary piece only hands on to KummerIntegrate,    *)
(* which runs every piece without a budget.                                   *)
(* -------------------------------------------------------------------------- *)

tragerOption["KummerRationalize"] = True;
tragerOption["KummerReduceExponents"] = True;
tragerOption["KummerScreenBudget"] = 3;

tragerKummerRationalized::usage = "tragerKummerRationalized[f, x, method] is the Kummer split (KummerSplit) of f with its radical denominator cleared (KummerRationalize), over Q(parameters) only (tragerOption[\"KummerRationalize\"]; False: None, the former decline). Each piece alone in its Kummer class is first screened under a CPU budget of tragerOption[\"KummerScreenBudget\"] seconds, and a NonElementary certificate of one of them is thrown as the certificate for f (the character projection commutes with D). None when the split does not apply.";
tragerKummerRationalized[f_, x_Symbol, method_String] := Module[{fr, ks, h, r},
  If[tragerParams === {} || !TrueQ[tragerOption["KummerRationalize"]], Return[None, Module]];
  fr = KummerRadicals`KummerRationalize[f, x];
  If[fr === None || fr === f, Return[None, Module]];
  ks = Block[{KummerRadicals`$ReduceExponents = TrueQ[tragerOption["KummerReduceExponents"]]}, KummerRadicals`KummerSplit[fr, x]];
  If[ks === None, Return[None, Module]];
  tragerNoteRoute["KummerRationalize"];
  Do[If[TrueQ[piece[[3]]] && piece[[1]] =!= 1,
      h = piece[[2]] piece[[1]];
      r = Quiet[Internal`CPUTimeConstrained[catchTrager[tragerIntegrateBody[h, x, method]],
            tragerOption["KummerScreenBudget"], $Failed]];
      If[tragerFailQ[r] && r[[1]] === "NonElementary",
        throwNonElementary["Kummer piece of the rationalised compositum: " <> r[[2]], certificateRelayInfo[r]]]],
    {piece, SortBy[ks, LeafCount]}];
  ks];

tragerIntegrateUnnested::usage ="tragerIntegrateUnnested[f, x, un, method] integrates the nested-radical integrand f through its image un = {g, u, back, own, sameFieldQ} from Unnest`UnnestRadicals: g (flat radicals in u) goes through tragerIntegrateBody, an antiderivative comes back through back and is returned only when antiderivativeQ confirms it over complex x; a certificate for g is a certificate for f (see below); anything else is thrown on as it came.";
tragerIntegrateUnnested[f_, x_Symbol, un_List, method_String] := Module[{g, u, back, sameQ, r, F},
  {g, u, back} = un[[1 ;; 3]]; sameQ = TrueQ[un[[5]]];
  tragerVerbose[1, "route: Unnest (UnnestRadicals: Moebius flattening, Euler parametrisation of a conic)", "image g(u)" -> g,
    "u" -> u, "back" -> back, "same field" -> sameQ];
  (* the image's own parameters: Unnest may write a parameter p as kappa^2/r
     (a square root of it the Euler step needs; Unnest`paramSquareUnnest), so
     the image is over Q(kappa, ...) and p no longer occurs in it *)
  r = Block[{tragerParams = If[tragerParams === {}, {}, tragerParamsOf[g, u]]},
    catchTrager[tragerIntegrateBody[g, u, method]]];
  If[tragerFailQ[r],
    (* A proof for the image is a proof for f.  x = phi(u) is rational and
       g = (f o phi) phi' identically, so an elementary F with F' = f would
       give the elementary G = F o phi with G' = g.  With sameFieldQ every
       generator of the image is a radical of f (u = b^(1/n), the Euler
       parameter y + alpha v), and the change of variable is an isomorphism
       of differential fields Q(x, radicals of f) -> Q(u, radicals of g),
       D_x <-> D_u/phi'(u): Liouville's form transfers both ways.  A step that
       enlarged the field instead (L >= K) would still be sound in this
       direction, since non-elementary over L implies non-elementary over K;
       Unnest makes no such step, and the flag is kept for the one that does. *)
    If[r[[1]] === "NonElementary" && !sameQ,
      throwDecline["unnested image not elementary, over a field the change of variable did not preserve"]];
    Throw[If[r[[1]] === "NonElementary",
      tragerFail["NonElementary", "after unnesting the radicals: " <> r[[2]], r[[3]]], r], "TragerFail"]];
  F = back[r];
  tragerVerbose[1, "back-substitution (Unnest back)", "antiderivative in x" -> F];
  (* the back-substitution is literal (each generator is a radical of f), so
     the answer holds wherever the image's does.  The PRESENTED answer is
     confirmed over complex x and returned; the literal one is checked and
     presented only when that fails (tragerOption["CheckPresented"]: each
     check is ~15 s on x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])) *)
  If[TrueQ[tragerOption["CheckPresented"]] && TrueQ[tragerOption["LogPresentation"]],
    With[{G = Module[{G1 = presentLogsPre[f, F, x], G2},
          G2 = Quiet[Internal`CPUTimeConstrained[presentLogsRaw[G1, radicalGenerators[f, x], x], tragerOption["RealFormTime"], G1]];
          If[LeafCount[G2] <= LeafCount[G1], G2, G1]]},
      tragerVerbose[1, "presentation of the back-substituted answer (presentLogsPre, presentLogsRaw)", "leaves before -> after" -> {LeafCount[F], LeafCount[G]}];
      If[G =!= F && LeafCount[G] < LeafCount[F] && tragerVerboseCheck[f, G, x, "the presented answer in x"], Return[G, Module]]]];
  If[!tragerVerboseCheck[f, F, x, "the literal answer in x"], throwDecline["unnested answer not verified"]];
  (* the image's answer was presented in the image's radicals; the literal
     back-substitution is presented again in f's (presentLogs verifies) *)
  presentLogs[f, F, x]];

evaluateRootSumBodies::usage ="evaluateRootSumBodies[e] evaluates the (held) body of every RootSum in e, so that substitutions made into it -- the user's radical for the curve generator -- are simplified like the rest of the answer.";
evaluateRootSumBodies[e_] := e /. RootSum[q_, Function[b_]] :> Module[{s = Unique["s"], b1},
  b1 = slotSubstitute[b, s];
  With[{b2 = b1 /. s -> Slot[1]}, RootSum[q, Function[b2]]]];

presentable::usage = "presentable[f, F, x] is the verified antiderivative F as presented: its real form (presentReal) between two parameter tidies (tragerParamPresent), then its Log and ArcTan arguments simplified and collected in the powers of the integrand's radicals (collectLogArgs, LogToArcTan.m), then the logarithmic part rewritten as FriCAS and Goursat present it (presentLogs: RootSum content, combined logarithms, ArcTanh, half angles), then every logand written as one element Sum q_i y^i of the function field with its rational factors split off and merged (canonicalLogands, LogToArcTan.m), then Root constants (rootConstantsRadical: the constants written over the integrand's own field, constFieldPresent, with the real roots of the answer's RootSum polynomials of degree >= 3 offered as generators), real logands, the complex stretches of an odd root (complexStretchForm, which may split logands again where that removes jumps) and the coefficients tidied, each step kept only when it verifies again.";
(* the real roots of the answer's RootSum polynomials of degree >= 3 are offered
   to constFieldPresent as generators, so a real form names such a root once (a
   Root object) instead of repeating its Cardano radicals (R4-E03) *)
presentable[f_, Fx0_, x_Symbol] := Block[{constFieldExtraAtoms = DeleteDuplicates[Join[constFieldExtraAtoms, constFieldRealRoots[Fx0, x]]]}, presentable0[f, Fx0, x]];
presentable0::usage = "presentable0[f, F, x] is presentable without the binding of constFieldExtraAtoms: the passes themselves.";
presentable0[f_, Fx0_, x_Symbol] := Which[TrueQ[tragerFactoredMode], factoredPresentable[f, Fx0, x],
  !tragerVerboseQ[1],
  removableForm[f, realArcTanhForm[f, tidyCoefficients[f, complexStretchForm[f, realLogands[f, rootConstantsRadical[f, canonicalLogands[presentLogs[f, collectLogArgs[f, tragerParamPresent[f, presentReal[f, tragerParamPresent[f, constFieldPresent[f, Fx0, x], x], x], x], x], x], f, x], x], x], x], x], x], x],
  (* the pipeline shared with other methods (GeneralisedGunther) is traced only inside a Trager descent *)
  tragerVerboseDepthNow[] === 0, Block[{Trager`$VerboseLevel = False}, presentable0[f, Fx0, x]],
  True, Fold[tragerVerbosePass, Fx0, {{"constFieldPresent", constFieldPresent[f, #, x] &}, {"tragerParamPresent", tragerParamPresent[f, #, x] &}, {"realForm (presentReal)", presentReal[f, #, x] &},
    {"tragerParamPresent", tragerParamPresent[f, #, x] &}, {"collectLogArgs", collectLogArgs[f, #, x] &}, {"presentLogs", presentLogs[f, #, x] &},
    {"canonicalLogands", canonicalLogands[#, f, x] &}, {"rootConstantsRadical", rootConstantsRadical[f, #, x] &}, {"realLogands", realLogands[f, #, x] &},
    {"complexStretchForm", complexStretchForm[f, #, x] &}, {"tidyCoefficients", tidyCoefficients[f, #, x] &},
    {"realArcTanhForm", realArcTanhForm[f, #, x] &}, {"removableForm", removableForm[f, #, x] &}}]];

(* -------------------------------------------------------------------------- *)
(* Continuity where the integrand is complex but continuous                   *)
(* (TRAGER_ADVERSARIAL_R3 D08).  The continuity repair (RootSumPresent.m)      *)
(* works on the real domain of f.  An odd root of a negative radicand is a     *)
(* complex number that varies continuously with x (1/(x (1 + x^3)^(1/3)) on    *)
(* x < -1), and the answer's logarithms and ArcTans of complex arguments can  *)
(* cross their cuts there: the Trager form of that integral jumped by          *)
(* Pi/(2 Sqrt[3]) - I Pi/3 near x = -2^(1/3), where its logand ((y - 1)/x)^3   *)
(* (y the radical) passes the negative axis though y - 1 does not, and its     *)
(* ArcTan argument crosses the cut.  For a radicand alpha x^k + beta and an    *)
(* answer in x^k and y, the arguments are written in y alone (x^k = (y^n -     *)
(* beta)/alpha, radicalOnlyArg, whatever the size), each logand split into its *)
(* irreducible factors in y (c Log[Prod g^e] -> c Sum e Log[g]: the arguments *)
(* of the factors vary less), each ArcTan argument reduced by half angles and  *)
(* a Moebius argument (alpha y + beta)/(gamma y + delta) rotated to a linear   *)
(* one (ArcTan[P/Q] - ArcTan[k] = ArcTan[(P - k Q)/(Q + k P)], k = -gamma/alpha). *)
(* Kept when it verifies (antiderivativeQ) and has fewer jumps on the complex *)
(* stretches (complexStretchJumps, a numeric diagnostic: F's increments       *)
(* against Gauss-Legendre integrals of f on a sample).                         *)
(* -------------------------------------------------------------------------- *)
complexStretchForm::usage = "complexStretchForm[f, F, x] is the verified antiderivative F rewritten in the radical alone with its logands split into factors and its ArcTan arguments reduced (see above), when f has an odd root of a radicand alpha x^k + beta that is negative on part of the real line, F jumps there (complexStretchJumps) and the rewrite verifies with fewer jumps; else F.";
complexStretchForm[f_, F_, x_Symbol] := Module[{gens, oddNeg, j0, G, j1},
  gens = radicalGenerators[f, x];
  If[Length[gens] =!= 1 || EvenQ[gens[[1, 2]]] || FreeQ[F, Log | ArcTan], Return[F]];
  oddNeg = AnyTrue[{-10, -3, -2, -3/2, -1/2, 1/2, 2, 3, 10}, With[{v = gens[[1, 1]] /. x -> #}, NumericQ[v] && v < 0] &];
  If[!oddNeg, Return[F]];
  (* the jump count samples F numerically at up to ~190 points: on a large
     answer that alone took minutes (227 s on a cube root of x^2 (x - 1) with
     six logarithms, an integral itself found in seconds), so each count runs
     under the real form's budget, and an expired count keeps F *)
  j0 = Quiet[Internal`CPUTimeConstrained[complexStretchJumps[f, F, x, gens[[1, 1]]], 4 tragerOption["RealFormTime"], $Failed]];
  If[j0 === 0 || !IntegerQ[j0], Return[F]];
  G = Quiet[Internal`CPUTimeConstrained[complexStretchRewrite[F, gens, x], tragerOption["RealFormTime"], F]];
  If[G === F, Return[F]];
  j1 = Quiet[Internal`CPUTimeConstrained[complexStretchJumps[f, G, x, gens[[1, 1]]], 4 tragerOption["RealFormTime"], $Failed]];
  If[IntegerQ[j1] && j1 < j0 && TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], 4 tragerOption["RealFormTime"], False]]],
    G, F]];
complexStretchRewrite::usage = "complexStretchRewrite[F, gens, x] is F with its Log and ArcTan arguments in the radical alone, logands split into factors, ArcTan arguments reduced (complexStretchForm).";
complexStretchRewrite[F_, gens_List, x_Symbol] := Module[{b = gens[[1, 1]], n = gens[[1, 2]], y = Unique["Trager`Private`csy"], yr, toY, G},
  yr = b^(1/n);
  toY[a_] := With[{r = radicalOnlyArgForced[a, gens, x, y]}, r];
  G = F /. {c_. Log[u_] /; FreeQ[c, x] && !FreeQ[u, x] :> With[{v = toY[u]},
              If[v === $Failed, c Log[u], c logFactorSplit[v, y] /. y -> yr]],
            ArcTan[a_] /; !FreeQ[a, x] :> With[{v = toY[a]},
              If[v === $Failed, ArcTan[a], arcTanLinear[v, y] /. y -> yr]]};
  G];
radicalOnlyArgForced::usage = "radicalOnlyArgForced[a, gens, x, y] is the argument a as a rational function of the symbol y alone (y^n = b, b = alpha x^k + beta), or $Failed when a involves x otherwise than through x^k.";
radicalOnlyArgForced[a_, gens_List, x_Symbol, y_Symbol] := Module[{b, n, k, cl, al, be, at, rel, back, yy, X, num, den, sub, t},
  {b, n} = gens[[1]];
  If[!PolynomialQ[b, x], Return[$Failed]];
  cl = CoefficientRules[Expand[b], {x}];
  If[Length[cl] =!= 2, Return[$Failed]];
  k = Max[cl[[All, 1, 1]]];
  If[Min[cl[[All, 1, 1]]] =!= 0 || k < 1, Return[$Failed]];
  al = Coefficient[Expand[b], x, k]; be = Coefficient[Expand[b], x, 0];
  {at, rel, back} = presentAtoms[a, gens, x];
  (* the radical of x; radicals of constants (Sqrt[3]) stay atoms *)
  yy = SelectFirst[rel, !FreeQ[#[[3]], x] &, None];
  If[yy === None || Count[rel, r_ /; !FreeQ[r[[3]], x]] =!= 1, Return[$Failed]];
  yy = yy[[1]];
  at = Together[at]; num = Expand[Numerator[at]]; den = Expand[Denominator[at]];
  If[!AllTrue[Join[CoefficientRules[num, {x}], CoefficientRules[den, {x}]][[All, 1, 1]], Mod[#, k] === 0 &], Return[$Failed]];
  X = (yy^n - be)/al;
  sub = Function[p, Expand[Total[(#[[2]] X^(#[[1, 1]]/k)) & /@ CoefficientRules[p, {x}]]]];
  t = Together[sub[num]/sub[den]];
  If[!FreeQ[t, x], Return[$Failed]];
  (t /. yy -> y) /. DeleteCases[back, yy -> _]];
logFactorSplit::usage = "logFactorSplit[u, y] is Sum e Log[g] over the factors g^e of the numerator (e > 0) and denominator (e < 0) of the rational function u of y, numeric factors dropped (constants of integration).";
logFactorSplit[u_, y_Symbol] := Module[{t = Together[u], fl},
  fl = Join[FactorList[Numerator[t]], {#[[1]], -#[[2]]} & /@ FactorList[Denominator[t]]];
  Total[(#[[2]] Log[#[[1]]]) & /@ Select[fl, !FreeQ[#[[1]], y] &]]];
arcTanLinear::usage = "arcTanLinear[a, y] is ArcTan[a] for the rational function a of y, up to a constant: a Moebius argument (alpha y + beta)/(gamma y + delta) rotated to a linear one, ArcTan[P/Q] - ArcTan[k] = ArcTan[(P - k Q)/(Q + k P)] with k = -gamma/alpha; a higher degree first halved, ArcTan[P/Q] = 2 ArcTan[(h - Q)/P] (mod Pi) when P^2 + Q^2 = h^2 in Q(constants)[y]; else ArcTan[a].";
arcTanLinear[a_, y_Symbol] := arcTanLinear[a, y, 3];
arcTanLinear[a_, y_Symbol, depth_Integer] := Module[{t = Together[a], P, Q, al, ga, k, h},
  P = Expand[Numerator[t]]; Q = Expand[Denominator[t]];
  If[!PolynomialQ[P, y] || !PolynomialQ[Q, y], Return[ArcTan[a]]];
  (* already a polynomial in y: its constant coefficients tidied *)
  If[FreeQ[Q, y], Return[ArcTan[Sum[arcTanConst[Coefficient[P, y, j]/Q] y^j, {j, 0, Exponent[P, y]}]]]];
  If[Exponent[P, y] <= 1 && Exponent[Q, y] === 1,
    al = Coefficient[P, y, 1]; ga = Coefficient[Q, y, 1];
    If[al === 0, Return[ArcTan[a]]];
    k = -ga/al;
    If[!(NumericQ[k] && Im[N[k]] == 0), Return[ArcTan[a]]];
    Return[With[{num = Expand[P - k Q], den = Expand[Q + k P]},
      (* den is a constant: the argument as a polynomial in y, each constant
         coefficient in its smallest radical form ((14 - 8 Sqrt[3])/(12 - 7 Sqrt[3])
         is 2/Sqrt[3]) *)
      If[FreeQ[den, y],
        ArcTan[Sum[arcTanConst[Coefficient[num, y, j]/den] y^j, {j, 0, Exponent[num, y]}]],
        ArcTan[Together[num/den]]]]]];
  If[depth <= 0 || Exponent[P, y] + Exponent[Q, y] < 2, Return[ArcTan[a]]];
  h = squareRootPoly[Together[Expand[P^2 + Q^2]]];
  If[h === None, Return[ArcTan[a]]];
  (* both signs of h: the one whose halved argument is smaller *)
  First[SortBy[{2 arcTanLinear[Together[(h - Q)/P], y, depth - 1], 2 arcTanLinear[Together[(-h - Q)/P], y, depth - 1]},
    {Count[#, _ArcTan[r_] /; Exponent[Numerator[Together[r]], y] > 1, Infinity], LeafCount[#]} &]]];
arcTanConst::usage = "arcTanConst[c] is the exact constant c in its smallest form among c, Together[c] and the radicals of its RootReduce (ToRadicals).";
arcTanConst[c_] := If[!NumericQ[c] || AtomQ[c], c,
  First[SortBy[DeleteDuplicates[Select[{c, Together[c],
      Quiet[Internal`CPUTimeConstrained[With[{r = RootReduce[c]}, If[Head[r] === Root, ToRadicals[r], r]], 1, c]]},
    FreeQ[#, Root] &]], LeafCount]]];
complexStretchJumps::usage = "complexStretchJumps[f, F, x, b] is the number of jumps of F on the real stretches where the radicand b is negative (f complex there): F's increment on each step of a sample against the 10-point Gauss-Legendre integral of f, a jump where they differ by more than 10^-6 (1 + |increment|); $Failed when it cannot be measured.  A numeric diagnostic.";
complexStretchJumps[f_, F_, x_Symbol, b_] := Module[{pts, gl, nodes, wts, cnt = 0},
  pts = Select[Range[-12, 12, 1/8] + 1/1009, With[{v = N[b /. x -> #]}, NumericQ[v] && v < 0] &];
  If[Length[pts] < 2, Return[0]];
  {nodes, wts} = {{-0.9739065285171717, -0.8650633666889845, -0.6794095682990244, -0.4333953941292472, -0.1488743389816312,
     0.1488743389816312, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717},
    {0.0666713443086881, 0.1494513491505806, 0.2190863625159820, 0.2692667193099963, 0.2955242247147529,
     0.2955242247147529, 0.2692667193099963, 0.2190863625159820, 0.1494513491505806, 0.0666713443086881}};
  Catch[Do[If[pts[[i + 1]] - pts[[i]] < 1/7,
      Module[{a0 = pts[[i]], b0 = pts[[i + 1]], dF, I0},
        dF = Quiet[N[(F /. x -> b0) - (F /. x -> a0), 20]];
        I0 = (b0 - a0)/2 Total[wts Quiet[N[f /. x -> ((b0 - a0)/2 nodes + (b0 + a0)/2), 20]]];
        If[!NumberQ[dF] || !NumberQ[I0], Throw[$Failed, "csj"]];
        If[Abs[dF - I0] > 10^-6 (1 + Abs[dF]), cnt++]]],
    {i, Length[pts] - 1}]; cnt, "csj"]];


tidyCoefficients::usage = "tidyCoefficients[f, F, x] is the verified antiderivative F written as its algebraic part plus Sum c_i h_i, h_i its transcendental atoms (Log, ArcTan, ArcTanh, RootSum, UnitStep), each x-free coefficient c_i in its smallest exact form (Together, Together with the radicals as atoms, Expand, rootConstantRadical) and a common rational factor of coefficients in a rational ratio taken out (tidyCommonFactor), when that is smaller and verifies again (antiderivativeQ); else F. A coefficient that cancels, ((Sqrt[2] + a) (Log[u]/(Sqrt[2] + a)))/3, or a product of conjugates, (-1 + Sqrt[2]) (1 + Sqrt[2]), is written as the number it is (TRAGER_ADVERSARIAL_R3 D12).";
tidyCoefficients[f_, F_, x_Symbol] := Module[{Fu, G},
  (* one spelling per radical of a constant sum: (3/32 + Sqrt[3]/32)^(1/4) in
     an ArcTan beside ((3 + Sqrt[3])/32)^(1/4) in its coefficient (R6-D03) *)
  Fu = F /. Power[c_Plus, p_Rational] /; NumericQ[c] && FreeQ[c, Root] :>
    With[{t = Together[c]}, Power[t, p] /; LeafCount[t] < LeafCount[c]];
  If[Fu === F, Return[tidyCoefficientsOne[f, F, x]]];
  G = tidyCoefficientsOne[f, Fu, x];
  If[LeafCount[G] < LeafCount[F] &&
     TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], 4 tragerOption["RealFormTime"], False]]],
    G, tidyCoefficientsOne[f, F, x]]];

tidyCoefficientsOne::usage = "tidyCoefficientsOne[f, F, x] is tidyCoefficients without the common spelling of the radicals of constant sums.";
tidyCoefficientsOne[f_, F_, x_Symbol] := Module[{atoms, syms, Fs, coefs, alg, G, small},
  atoms = DeleteDuplicates[Cases[F, (Log | ArcTan | ArcTanh | RootSum | UnitStep)[__] ? (!FreeQ[#, x] &), {0, Infinity}]];
  If[atoms === {} || AnyTrue[atoms, !FreeQ[List @@ #, Log | ArcTan | ArcTanh | RootSum | UnitStep] &], Return[F]];
  syms = Table[Unique["Trager`Private`tca"], {Length[atoms]}];
  Fs = F /. Thread[atoms -> syms];
  coefs = D[Fs, #] & /@ syms;
  If[!FreeQ[coefs, x] || !And @@ (FreeQ[coefs, #] & /@ syms), Return[F]];
  (* togetherAtoms: Together with the radicals as atoms, which cancels the
     common factor of (-A - B) (A - B)/(A + B) when A and B are radicals of
     expressions in a parameter radical (the even quartic over Q(a)) *)
  small[c_] := First[SortBy[DeleteDuplicates[Join[{c, Together[c], togetherAtoms[c], Expand[c]},
      If[NumericQ[c] && !AtomQ[c], {rootConstantRadical[c], Quiet[Internal`CPUTimeConstrained[RootReduce[c], 1, c]]}, {}]]],
    {LeafCount[#], If[FreeQ[#, Root], 0, 1]} &]];
  alg = Fs /. Thread[syms -> 0];
  G = alg + Total[tidyCommonFactor[#, small] & /@ ratioGroups[MapThread[{small[#1], #2} &, {coefs, atoms}]]];
  If[LeafCount[G] < LeafCount[F] && FreeQ[G, Root] === FreeQ[F, Root] &&
     TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], 4 tragerOption["RealFormTime"], False]]],
    G, F]];

tidyCommonFactor::usage = "tidyCommonFactor[g, small] is the sum Sum c_i h_i of a ratio group g = {{c_i, h_i}, ...} (ratioGroups: every c_i/c_1 rational) in its smallest form (LeafCount), the terms whose coefficients are equal up to sign taken together: term by term, or with the common factor k = +-c_i taken out, small[k] Sum (c_i/k) h_i -- (2 ArcTan[y] - 2 ArcTanh[1/y])/4 is (ArcTan[y] - ArcTanh[1/y])/2. Coefficients of different size stay apart (1/4 ArcTan[u] + 1/2 ArcTanh[v], not (ArcTan[u] + 2 ArcTanh[v])/4). An identity.";
tidyCommonFactor[g_List, small_] := Module[{rs},
  rs = Together[#[[1]]/g[[1, 1]]] & /@ g;
  If[Length[g] < 2 || !AllTrue[rs, MatchQ[#, _Integer | _Rational] &], Return[Total[#[[1]] #[[2]] & /@ g]]];
  (* one class per |c_i| *)
  Total[Function[cl, Module[{k = cl[[1, 1]], cs},
      cs = {Total[#[[1]] #[[2]] & /@ cl], small[k] Total[(Together[#[[1]]/k] #[[2]]) & /@ cl], small[-k] Total[(-Together[#[[1]]/k] #[[2]]) & /@ cl]};
      (* the first smallest: term by term on a tie *)
      If[Length[cl] < 2, cs[[1]], cs[[First[Ordering[LeafCount /@ cs]]]]]]] /@
    GatherBy[g, Abs[Together[#[[1]]/g[[1, 1]]]] &]]];

rootConstantsRadical::usage = "rootConstantsRadical[f, F, x] is the verified antiderivative F with its constants (outside RootSums) written over the integrand's own constant field first (constFieldPresent, Constants.m: Root objects and nested radicals denested), then every maximal numeric subexpression that still carries a Root object written in its simplest form (rootConstantRadical), each step kept when no larger and verified again (antiderivativeQ); else F.";
(* Adversarial C14: a residue in the field of all residues is a polynomial in  *)
(* its primitive element, and the coefficient of 1/Sqrt[I x^2 + 1] stayed       *)
(* -5/3 + r + r^2/3 + 2 r^3/3 with r = Root[2 - 4 # + 2 #^2 + #^4 &, 4]: the    *)
(* number (-1)^(3/4), a fourth root of -1.                                     *)
rootConstantsRadical[f_, F_, x_Symbol] := Module[{F1, G},
  If[!constFieldPresentQ[F, x], Return[F]];
  (* the constant field denested first (constFieldPresent, Constants.m): the
     later passes can bring a primitive element's Root object back; what Root
     objects it leaves (a generator outside the integrand's field) go one by
     one to rootConstantRadical *)
  F1 = constFieldPresent[f, F, x];
  If[FreeQ[F1 /. _RootSum -> 0, Root], Return[F1]];
  G = Quiet[Internal`CPUTimeConstrained[
    F1 /. {r_RootSum :> r, c_ /; NumericQ[c] && !AtomQ[c] && !FreeQ[c, Root] :> rootConstantRadical[c]},
    tragerOption["RealFormTime"], F1]];
  If[G =!= F1 && LeafCount[G] <= LeafCount[F1] &&
     TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], 4 tragerOption["RealFormTime"], False]]],
    G, F1]];

rootConstantRadical::usage = "rootConstantRadical[c] is the exact algebraic number c (with Root objects) as the smallest (LeafCount; a form free of Root wins a tie) of c and the forms of it free of Root: its RootReduce, the ToRadicals of that, and, when its minimal polynomial is a binomial a z^n + b, the radical (-b/a)^(1/n) times the n-th root of unity (-1)^(2 j/n) that gives c ((-1)^(3/4) for the root of z^4 + 1 in the second quadrant). Each step is bounded in time.";
rootConstantRadical[c_] := Module[{r, cands = {c}, z = Unique["rcz"], p, n, cl, b, j, add},
  (* only forms free of Root replace c: a new Root object (the RootReduce of
     r^2/2 with r = Root[3 + #^4 &, 4]) is not simpler, and a caller that maps
     its own Root generators back to radicals (complexRadicalRoots) would no
     longer recognise it *)
  add[e_] := If[e =!= $Failed && NumericQ[e] && FreeQ[e, Root], AppendTo[cands, e]];
  r = Quiet[Internal`CPUTimeConstrained[RootReduce[c], 1, $Failed]];
  add[r];
  If[Head[r] === Root,
    add[Quiet[Internal`CPUTimeConstrained[With[{t = ToRadicals[r]}, If[FreeQ[t, Root], t, $Failed]], 1, $Failed]]];
    p = Expand[r[[1]][z]]; n = Exponent[p, z]; cl = CoefficientList[p, z];
    If[n >= 2 && Count[cl, 0] === n - 1 && cl[[1]] =!= 0,
      b = -cl[[1]]/cl[[-1]];
      (* r = b^(1/n) (-1)^(2 j/n) for the j that matches numerically *)
      j = SelectFirst[Range[0, n - 1], Abs[N[b^(1/n) (-1)^(2 #/n)] - N[r]] < 10^-10 (1 + Abs[N[r]]) &, None];
      If[j =!= None, add[b^(1/n) (-1)^(2 j/n)]]]];
  First[SortBy[DeleteDuplicates[cands], {LeafCount[#], If[FreeQ[#, Root], 0, 1]} &]]];

realLogands::usage = "realLogands[f, F, x] is F with every logand g that is real and negative at every sample point of the real line where f is real written -g (Log[-g] has the derivative of Log[g]): an answer that takes the value Log[g] = Log[-g] + I Pi on the whole real domain of f is written real there.  A logand of changing sign is left as it is (Log, not Log[Abs]: the antiderivative stays valid as a complex function).  F unchanged with parameters or complex constants in f.";
(* Adversarial S4: 62 of 116 Trager answers of the review's random families    *)
(* took complex values on the real line; in 31 the whole imaginary part came  *)
(* from a logand negative on the entire real domain of f (Log[-1 - x^2 ...]).  *)
realLogandPoints::usage = "realLogandPoints[] is the sample of the real line realLogands reads the sign of a logand on (61 points x = tan(theta)).";
realLogandPoints[] := realLogandPoints[] = Table[N[Tan[Pi (i/62 - 1/2)] + 1/997], {i, 61}];
realLogands[f_, F_, x_Symbol] := If[!FreeQ[f, Complex] || tragerParams =!= {} || FreeQ[F, Log], F,
  Module[{realQ, num, dom, gs, neg},
    realQ[v_] := NumberQ[v] && Abs[Im[v]] <= 10^-9 (1 + Abs[v]);
    num[e_, p_] := Quiet[N[e /. x -> p]];
    dom = Select[realLogandPoints[], realQ[num[f, #]] &];
    If[Length[dom] < 3, Return[F, Module]];
    (* a RootSum's held body is left alone *)
    gs = DeleteDuplicates[Cases[F /. _RootSum -> 0, Log[g_] /; !FreeQ[g, x] :> g, {0, Infinity}]];
    neg = Select[gs, Function[g, AllTrue[dom, With[{v = num[g, #]}, realQ[v] && Re[v] < 0] &]]];
    If[neg === {}, F,
      F /. Dispatch[(Log[#] -> Log[First[SortBy[{-#, Expand[-#]}, LeafCount]]]) & /@ neg]]]];

tragerParamPresent::usage = "tragerParamPresent[f, F, x] is, over Q(params), the tidied answer tragerParamTidy[F, x] when it is smaller and verifies again, else F; with no parameters F itself.  presentable applies it before the real form (which then sees the explicit quadratic RootSums) and after it (which re-expands the coefficients of the logarithms and arctangents it writes).";
tragerParamPresent[f_, Fx_, x_Symbol] := Module[{tidy},
  (* over Q(a) the verified answer carries its constants uncollected; the
     tidied form is presentation only and must verify again (Phase 4.4 step 6) *)
  If[tragerParams === {} || LeafCount[Fx] > tragerOption["RealFormMaxLeaves"], Return[Fx]];
  tidy = Internal`CPUTimeConstrained[Quiet[tragerParamTidy[Fx, x]], tragerOption["RealFormTime"], Fx];
  (* measured against what the user would see: a quadratic RootSum
     evaluates to its two roots with the raw discriminant *)
  If[tidy =!= Fx && LeafCount[tidy] < LeafCount[Fx /. RootSum[q_, Function[b_]] /; tragerQuadraticQ[q] :> tragerRootSum2[q, b, False]] &&
     antiderivativeQ[f, tidy, x], tidy, Fx]];

presentReal::usage = "presentReal[f, F, x] is the real form of the verified antiderivative F (LogToArcTan.m) when that passes antiderivativeQ, else F itself (F under tragerOption[\"RealForm\"] -> False). The real form is not attempted on answers above tragerOption[\"RealFormMaxLeaves\"] leaves and is given tragerOption[\"RealFormTime\"] seconds.";
presentReal[f_, Fx_, x_Symbol] := Module[{real},
  (* an integrand with complex constants (Q(i)) has a genuinely complex
     antiderivative: its "real form" is not the same function *)
  If[!FreeQ[f, _Complex] || !TrueQ[tragerOption["RealForm"]], Return[Fx]];
  (* The real form is presentation only (Fx is already verified): skip it on *)
  (* large answers and bound its time, rather than spend minutes in Together *)
  (* over nested radicals.                                                   *)
  (* the real form rewrites logarithms; returned only when it is verified again
     (Bronstein campaign 2026-11-12: an unverified presentation rewrote a log
     inside a radical -- latent here, closed for the same reason) *)
  If[FreeQ[Fx, Complex] && FreeQ[Fx, RootSum],
    Return[With[{rf = Quiet[realForm[Fx, x]]}, If[rf === Fx || antiderivativeQ[f, rf, x], rf, Fx]]]];
  If[LeafCount[Fx] > tragerOption["RealFormMaxLeaves"], Return[Fx]];
  real = Internal`CPUTimeConstrained[Quiet[realForm[Fx, x]], tragerOption["RealFormTime"], Fx];
  If[real =!= Fx && antiderivativeQ[f, real, x], real, Fx]];

tragerParamTidy::usage = "tragerParamTidy[F, x] is the answer F over Q(params) with its constants collected: every parameter radical b^(m/n) (b free of x) has the n-th-power factors of b over Q[params] taken out -- a change of generator of the residue field, the root of t^n = b being any root -- and every logand and the remaining terms are collected in x and its radicals with factored coefficients. Presentation only: presentable keeps it when it verifies and is smaller.";
tragerParamTidy[F_, x_Symbol] := Module[{rads, e, terms, logT, rest},
  (* a RootSum over a quadratic is the sum over its two roots, written with the
     square-split discriminant (the explicit form it evaluates to anyway) *)
  e = F /. RootSum[q_, Function[b_]] /; tragerQuadraticQ[q] :> tragerRootSum2[q, b, True];
  rads = DeleteDuplicates[Cases[e, Power[b_, q_Rational] /; FreeQ[b, x] && !FreeQ[b, Alternatives @@ tragerParams], {0, Infinity}]];
  e = e /. Dispatch[(# -> tragerParamRadSplit @@ #) & /@ rads];
  (* a logand counts up to a constant factor (Log[c u] - Log[u] is constant):
     numerator and denominator are each made monic in x and its radicals.  The
     body of a RootSum left (degree >= 3) is a held Function in #1: it is kept
     as it is -- the first rule stops the walk there *)
  e = e /. {RootSum[q_Function, b_Function] :> tragerRootSumTidy[q, b, x], r_RootSum :> r,
            Log[u_] :> Log[tragerParamMonicRatio[Together[u], x]]};
  e = tragerLogCombine[e, x];
  terms = If[Head[e] === Plus, List @@ e, {e}];
  logT = Select[terms, !FreeQ[#, Log | ArcTan | RootSum] &];
  rest = Plus @@ Complement[terms, logT];
  Collect[rest, tragerParamAtoms[rest, x], Factor] + Total[logT]];

tragerLogCombine::usage = "tragerLogCombine[e, x] gathers the terms c Log[u] and c ArcTan[z] of the sum e (c free of x) by their argument: a Log[n/d] whose denominator d is free of radicals is split into Log[n] minus the Log of each factor of d (equal up to a constant), the coefficients of equal arguments are added (Together), and arguments whose coefficient adds up to zero drop out.  The remaining terms of e are kept as they are.";
tragerLogCombine[e_, x_Symbol] := Module[{terms, keys = {}, cs = {}, rest = 0, add, split},
  add[k_, c_] := With[{p = Position[keys, k, {1}, 1, Heads -> False]},
    If[p === {}, AppendTo[keys, k]; AppendTo[cs, c], cs[[p[[1, 1]]]] += c]];
  split[t_] := Module[{fs = Select[List @@ t, MatchQ[#, _Log | _ArcTan] &]},
    If[Head[t] === Times && Length[fs] === 1 && FreeQ[t/fs[[1]], x], {t/fs[[1]], fs[[1]]},
      If[MatchQ[t, _Log | _ArcTan], {1, t}, None]]];
  terms = tragerLogTerms[e, x];
  Do[With[{cl = split[t]},
      Which[cl === None, rest += t,
        MatchQ[cl[[2]], Log[_]] && With[{u = Together[cl[[2, 1]]]},
            !FreeQ[Denominator[u], x] && FreeQ[Denominator[u], Power[_, _Rational]]],
          With[{u = Together[cl[[2, 1]]]},
            add[Log[Numerator[u]], cl[[1]]];
            Scan[If[!FreeQ[#[[1]], x], add[Log[#[[1]]], -#[[2]] cl[[1]]]] &, FactorList[Denominator[u]]]],
        True, add[cl[[2]], cl[[1]]]]], {t, terms}];
  rest + Total[MapThread[With[{c = Factor[Together[#2]]}, If[c === 0, 0, c #1]] &, {keys, cs}]]];

tragerRootSumTidy::usage = "tragerRootSumTidy[q, b, x] is RootSum[q, b] (degree >= 3, over Q(params)) presented: the polynomial cleared of denominators and made primitive over Q[params] (the same roots), and a body c(z) Log[n/d] whose d is free of the root z split into RootSum[q, c(z) Log[n']] - Log[d] Tr(c), with n' made monic in x and its radicals (a factor free of x changes the sum by a constant) and Tr(c) the trace of the polynomial c(z) over the roots (tragerRootTrace). Anything else is left as it was.";
tragerRootSumTidy[q_Function, b_Function, x_Symbol] := Module[{P, B, num, cl, c, u, extra = 0},
  P = Together[q[tragerRootZ]];
  P = Numerator[P];
  If[!PolynomialQ[P, tragerRootZ] || Exponent[P, tragerRootZ] < 3, Return[RootSum[q, b]]];
  P = Together[P/PolynomialGCD @@ DeleteCases[CoefficientList[P, tragerRootZ], 0]];
  B = b[tragerRootZ];
  cl = If[Head[B] === Times, Select[List @@ B, MatchQ[#, _Log] &], If[MatchQ[B, _Log], {B}, {}]];
  If[Length[cl] === 1,
    c = Together[B/cl[[1]]]; u = Together[cl[[1, 1]]];
    If[FreeQ[c, x] && PolynomialQ[c, tragerRootZ] && FreeQ[Denominator[u], tragerRootZ],
      extra = -Log[Denominator[u]] tragerRootTrace[P, c, tragerRootZ];
      B = c Log[tragerParamMonicRatio[Numerator[u], x]]]];
  (* RootSum holds its arguments: the bodies are injected, not built by Apply *)
  With[{pp = P /. tragerRootZ -> Slot[1], bb = B /. tragerRootZ -> Slot[1]}, RootSum[Function[pp], Function[bb]]] + extra];

tragerRootTrace::usage = "tragerRootTrace[P, c, z] is the sum of the polynomial c(z) over the roots of P(z) (with multiplicity): Sum c_k s_k with the power sums s_k from Newton's identities.";
tragerRootTrace[P_, c_, z_Symbol] := Module[{n = Exponent[P, z], q, cs, s, m},
  q = CoefficientList[P, z]/Coefficient[P, z, n];          (* q[[k + 1]] = q_k, monic *)
  cs = CoefficientList[c, z];
  s = Table[0, {Max[Length[cs], 1]}];
  Do[s[[m + 1]] = If[m === 0, n,
       Together[-(If[m <= n, m q[[n - m + 1]], 0] + Sum[q[[n - i + 1]] s[[m - i + 1]], {i, 1, Min[m - 1, n]}])]],
     {m, 0, Length[cs] - 1}];
  Together[cs . s]];

tragerLogTerms::usage = "tragerLogTerms[e, x] is the list of the terms of the sum e, with a constant multiple c (s1 + s2 + ...) of a sum holding logarithms or arctangents (c free of x) distributed into c s1, c s2, ...";
tragerLogTerms[e_, x_Symbol] := Which[
  Head[e] === Plus, Join @@ (tragerLogTerms[#, x] &) /@ List @@ e,
  Head[e] === Times, With[{p = Select[List @@ e, Head[#] === Plus && !FreeQ[#, Log | ArcTan] &]},
    If[Length[p] === 1 && FreeQ[e/p[[1]], x], (e/p[[1]] #) & /@ tragerLogTerms[p[[1]], x], {e}]],
  True, {e}];

tragerParamAtoms::usage = "tragerParamAtoms[u, x] is {x} joined with the radicals of u that depend on x: the atoms a presented expression is collected in.";
tragerParamAtoms[u_, x_Symbol] := Join[{x}, DeleteDuplicates[Cases[u, Power[b_, _Rational] /; !FreeQ[b, x], {0, Infinity}]]];

tragerParamMonicRatio::usage = "tragerParamMonicRatio[t, x] is the rational expression t with numerator and denominator each made monic (tragerParamMonic) in x and its radicals: t up to a constant factor.";
tragerParamMonicRatio[t_, x_Symbol] := With[{xs = tragerParamAtoms[t, x]},
  tragerParamMonic[Numerator[t], xs]/tragerParamMonic[Denominator[t], xs]];

tragerQuadraticQ::usage = "tragerQuadraticQ[q] is True when the pure function q (the polynomial of a RootSum) has degree 2.";
tragerQuadraticQ[q_] := With[{s = Unique["s"]}, Exponent[q[s], s] === 2];

tragerRootSum2::usage = "tragerRootSum2[q, body, split] is RootSum[q, Function[body]] for q of degree 2: body at the two roots (-b +- d)/(2 c) of q = c s^2 + b s + e, d the square root of the discriminant -- with its square factors taken out (tragerParamRadSplit) when split is True -- the same sum, the two roots in either order.";
tragerRootSum2[q_, body_, split_] := Module[{s = Unique["s"], cl, d, disc},
  cl = CoefficientList[q[s], s];     (* {e, b, c} *)
  disc = Together[cl[[2]]^2 - 4 cl[[1]] cl[[3]]];
  d = If[TrueQ[split], tragerParamRadSplit[disc, 1/2], Sqrt[disc]];
  Total[slotSubstitute[body, #] & /@ {(-cl[[2]] + d)/(2 cl[[3]]), (-cl[[2]] - d)/(2 cl[[3]])}]];

tragerParamMonic::usage = "tragerParamMonic[p, xs] is p, a polynomial in the atoms xs (x and its radicals) with coefficients in Q(params) and their radicals, divided by its leading coefficient and collected in xs with factored coefficients; a p free of xs is 1.";
tragerParamMonic[p_, xs_List] := Module[{cr = CoefficientRules[Expand[p], xs], lc},
  If[cr === {} || (Length[cr] === 1 && Max[cr[[1, 1]]] === 0), Return[1]];
  lc = cr[[1, 2]];
  Collect[Total[(Factor[Together[#[[2]]/lc]] Times @@ (xs^#[[1]])) & /@ cr], xs, Factor]];

tragerParamRadSplit::usage = "tragerParamRadSplit[b, q] is b^q with the n-th-power factors (n the denominator of q) of the polynomial or rational function b over Q[params] taken out of the radical.";
tragerParamRadSplit[b_, q_Rational] := Module[{n = Denominator[q], fl, out = 1, in = 1},
  fl = Join[FactorList[Numerator[Together[b]]], {#[[1]], -#[[2]]} & /@ FactorList[Denominator[Together[b]]]];
  Do[If[NumberQ[fe[[1]]], in = in fe[[1]]^fe[[2]],
      out = out fe[[1]]^(Quotient[fe[[2]], n] Numerator[q]); in = in fe[[1]]^Mod[fe[[2]], n]], {fe, fl}];
  out in^q];

spotCheck::usage = "spotCheck[f, F, x] confirms that D[F, x] = f by PossibleZeroQ[D[F, x] - f] alone -- no numeric fallback: a correct answer PossibleZeroQ cannot confirm is a PossibleZeroQ bug, fixed there (v0.6091). The per-component results were already verified exactly in K(x)(Y), so this guards the reassembly into the user's radical; a failure is an internal error (decline), never an answer.";
spotCheck[f_, Fx_, x_Symbol] := If[tragerVerboseCheck[f, Fx, x, "spotCheck"], True,
  throwInternal["AntiderivativeCheckFailed", <|"f" -> f, "F" -> Fx|>]];

antiderivativeQ::usage = "antiderivativeQ[f, F, x] is True when PossibleZeroQ[D[F, x] - f, Assumptions -> Element[x, Complexes]] is True: F must be an antiderivative for all complex x, so x is sampled at complex points too.  A step of F (UnitStep, the pinned cuts of the presentation) is invisible to that test -- its derivative is 0 off its point -- so F with steps must also carry their exact certificate (RootSumPresent`StepCertificate).";
antiderivativeQ[f_, Fx_, x_Symbol] := antiderivativeQ0[f, Fx, x] && (FreeQ[Fx, UnitStep] || TrueQ[Quiet[RootSumPresent`StepCertificate[Fx, x]]]);
antiderivativeQ0::usage = "antiderivativeQ0[f, F, x] is the PossibleZeroQ half of antiderivativeQ.";
antiderivativeQ0[f_, Fx_, x_Symbol] := If[!tragerVerboseQ[2], TrueQ[Quiet[PossibleZeroQ[D[Fx, x] - f, Assumptions -> Element[x, Complexes]]]],
  With[{v = TrueQ[Quiet[PossibleZeroQ[D[Fx, x] - f, Assumptions -> Element[x, Complexes]]]]},
    tragerVerbose[2, "verification: PossibleZeroQ[D[F, x] - f]", "F leaves" -> LeafCount[Fx], "verified" -> v]; v]];
