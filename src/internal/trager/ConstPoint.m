(* ::Package:: *)

(* ========================================================================== *)
(* ConstPoint.m -- certificates over Q(theta)(params): algebraic constants    *)
(*                 together with symbolic parameters (TRAGER_PARAMETERS        *)
(*                 section 27, Theorem GC).                                   *)
(*                                                                            *)
(* tragerConstantsAsParameters (Pipeline.m) integrates f(x; p, theta) as      *)
(* g(x; p, s) over Q(p, s), s a fresh parameter for each constant atom        *)
(* (theta = c^(1/q), I, a Root object), f = g|_(s = theta).  An answer        *)
(* specialises (Proposition CP).  A certificate for generic s does not: the   *)
(* point s = theta may lie on the special locus.  This file gives the         *)
(* certificate at s = theta.                                                  *)
(*                                                                            *)
(* Three points of the parameter space Spec Q[p, s] are involved:            *)
(*   eta  the generic point, field Q(p, s): where the engine computes;        *)
(*   xi   the generic point of the subvariety Z = {s = theta}, field          *)
(*        Q(theta)(p): the integral we are asked about;                       *)
(*   P0   a closed point (p0, theta), p0 rational, field K = Q(theta): where   *)
(*        the number-field engine runs.                                       *)
(* eta specialises to xi, and xi to P0.                                       *)
(*                                                                            *)
(* Theorem GC.  Let c Y dz on Y^m = G be a component of g over Q(p, s), of    *)
(* positive genus, with the shifted record B, Hermite remainder r = (N/E) w1  *)
(* dz, residue polynomial R(Z) and branch-free denominator Bp.  Call P0 GOOD  *)
(* when, over K:                                                              *)
(*   (C1) every denominator of G, N, E is nonzero at P0; G(P0) has the        *)
(*        degree and the squarefree profile of G (so the same genus and the   *)
(*        record curveBasis(G(P0)) is the specialised record), and the genus  *)
(*        computed over K is that of B;                                       *)
(*   (C2) E(P0) has the degree of E; r(P0) is not zero;                       *)
(*   (C3) when R != 1: R(P0) has the degree of R, is squarefree and has no    *)
(*        zero root; Bp(P0) has the degree of Bp, is squarefree, prime to     *)
(*        G(P0) and to E'(P0); the residue polynomial computed at P0 is       *)
(*        R(P0) up to a unit.  When R = 1: it is 1 at P0 as well.             *)
(* If, at a good P0, the remainder r(P0) dz on the record over K              *)
(*   (i)   has a pole at infinity, and so has r over Q(p, s); or             *)
(*   (ii)  has no residues; or                                               *)
(*   (iii) has a residue divisor D_lambda0 of infinite order, lambda0 a        *)
(*         Q-linear functional on the Q-span V0 of its residues (a Q-basis    *)
(*         coordinate of the number-field construction: the orders modulo two *)
(*         primes of K disagree, or N0 D_lambda0 is not principal),           *)
(* then the integral of f is not elementary over the algebraic closure of     *)
(* Q(theta)(p).                                                               *)
(*                                                                            *)
(* Proof.  Every condition of (C1)-(C3) is the non-vanishing at P0 of an      *)
(* element of Q[p, s] (a leading coefficient, a discriminant, a resultant)    *)
(* or the equality of two numbers that can only drop under specialisation    *)
(* (a degree, the multiplicities of a squarefree decomposition).  A function  *)
(* nonzero at P0 is nonzero at xi, since xi specialises to P0; a degree that  *)
(* is the same at eta and at P0 is the same at xi, which lies between.  So    *)
(* (C1)-(C3) hold at xi as well, the remainder r(xi) = r|_(s = theta) is the  *)
(* Hermite remainder of the component of f on the specialised record (the     *)
(* identity f = dA + r specialises, its denominators being nonzero at xi),    *)
(* and its residues are the roots of R(xi), which specialise bijectively to   *)
(* the roots of R(P0).                                                        *)
(* By (C1) the curves over the closure of xi near P0 have one genus and one   *)
(* degree over the z-line; as in Theorem G (section 16.6) their smooth models *)
(* form a smooth proper family C -> U over a neighbourhood U of P0 in Z, and  *)
(* xi lies in U (U is open and xi specialises to P0).  The local ring of Z at *)
(* P0 is regular (Z is an affine space over K), so the argument of Theorem G  *)
(* applies with xi in place of the generic point:                            *)
(*   (iii) lambda = lambda0 o s is Q-linear on the span V of the residues at  *)
(*   xi (every Q-linear relation among them specialises).  The places of       *)
(*   D_lambda lie over the roots of Bp(xi), which stay distinct, and distinct  *)
(*   residues stay distinct, so the closure of D_lambda has special fibre     *)
(*   D_lambda0.  If N D_lambda were principal, the line bundle O(N D_lambda)   *)
(*   would be trivial on the generic fibre of C over Spec O_(Z, P0), hence on  *)
(*   the special one: N D_lambda0 principal, against the certificate.  By     *)
(*   Trager's residue criterion (for every Q-linear functional the residue    *)
(*   divisor of an elementary integral is torsion) the integral at xi is not  *)
(*   elementary.                                                              *)
(*   (ii) R = 1 at eta (the degree of R is 0 at P0 and at eta) so r(xi) has no *)
(*   residues, and r(xi) is nonzero because it specialises to r(P0) != 0.  A   *)
(*   Hermite remainder without residues is holomorphic, and a nonzero         *)
(*   holomorphic differential has no elementary integral ([T] p.71).          *)
(*   (i) The places at infinity correspond (G keeps its degree), and the      *)
(*   order of r at a place can only rise under specialisation, so the pole of  *)
(*   r(P0) at infinity is a pole of r(xi): [T] Ch 4 Sec 3 Theorem 1.  QED.     *)
(*                                                                            *)
(* A residual certificate at P0 (every divisor torsion, the remainder minus   *)
(* the logarithmic part a nonzero holomorphic differential) is NOT taken: its *)
(* transfer to xi would need the log terms to specialise.  Such a point gives  *)
(* no verdict, and the integral declines as before.                           *)
(*                                                                            *)
(* The certificate is taken only on the integrand g itself, or on an image   *)
(* that is valid at s = theta as well (tragerConstPointG, constPointImage):   *)
(* Lemma M's c = a b, a parameter written kappa^n, an x-free factor.  A Kummer *)
(* piece, an                                                                  *)
(* unnested image or a coordinate of paramLinearSplit is a decomposition over *)
(* Q(p, s) that need not be one over Q(theta)(p) (classes may merge, powers   *)
(* of s collapse), so a certificate there is not taken.                       *)
(* -------------------------------------------------------------------------- *)

tragerConstPoint::usage = "tragerConstPoint is None, or the rules {s -> theta, ...} of tragerConstantsAsParameters while its integrand g(x; p, s) is integrated again for a certificate at s = theta (Theorem GC, ConstPoint.m).";
tragerConstPoint = None;
tragerConstPointG::usage = "tragerConstPointG is the list of integrands on which the certificate of Theorem GC is taken (tragerBodyIntegrand among them): g of tragerConstantsAsParameters, its radical content extracted, and Lemma M images of these.";
tragerConstPointG = {};
tragerConstPointHit::usage = "tragerConstPointHit is the reason of the last certificate of Theorem GC thrown in the current tragerConstantsAsParameters, or None.";
tragerConstPointHit = None;
tragerBodyIntegrand::usage = "tragerBodyIntegrand is the integrand of the innermost tragerIntegrateBody call in progress (None outside any).";
tragerBodyIntegrand = None;

tragerOption["ConstPointCertificate"] = True;
tragerOption["ConstPointTries"] = 24;
tragerOption["ConstPointBudget"] = 20;

constPointImage::usage = "constPointImage[f, h, x, body] evaluates body (the integration of h, an image of f) with h added to tragerConstPointG when f is in it: for images whose certificate holds at s = theta as well -- Lemma M (one parameter c = a b), a parameter written as a power kappa^n (Q(theta)(a) is a subfield of Q(theta)(kappa), and elementarity does not depend on an algebraic extension of the constants), an x-free factor taken out. HoldAll.";
SetAttributes[constPointImage, HoldAll];
constPointImage[f_, h_, x_, body_] :=
  If[tragerConstPoint =!= None && (MemberQ[tragerConstPointG, f] || MemberQ[tragerConstPointG, tragerExtractRadicalContent[f, x]]),
    Block[{tragerConstPointG = DeleteDuplicates[Join[tragerConstPointG, {h, tragerExtractRadicalContent[h, x]}]]}, body],
    body];

constPointZeroQ::usage = "constPointZeroQ[e] is True when the exact algebraic number e (no variable) is zero: Together, then RootReduce. A test that does not finish is not a zero (the point is then rejected by the caller, never certified).";
constPointZeroQ[e_] := Module[{t = Together[e]},
  Which[t === 0, True,
    !NumericQ[t], False,
    True, TrueQ[Quiet[RootReduce[t]] === 0]]];

constPointSpec::usage = "constPointSpec[e, sigma] is e at the point sigma (parameter rules and s -> theta), over a common denominator, or $Failed when its denominator vanishes there (exact test).";
constPointSpec[e_List, sigma_List] := With[{v = constPointSpec[#, sigma] & /@ e}, If[MemberQ[v, $Failed], $Failed, v]];
constPointSpec[e_, sigma_List] := Module[{t = Together[e], d, vars},
  d = Together[Denominator[t] /. sigma];
  vars = Variables[d];
  If[vars === {} && constPointZeroQ[d], Return[$Failed]];
  If[vars =!= {} && AllTrue[CoefficientList[Expand[d], vars], constPointZeroQ, 2], Return[$Failed]];
  Together[(Numerator[t] /. sigma)/d]];

constPointDeg::usage = "constPointDeg[p, x] is the degree in x of the polynomial p with algebraic-number coefficients, each coefficient tested exactly (constPointZeroQ); -Infinity for 0.";
constPointDeg[p_, x_Symbol] := Module[{cl = CoefficientList[Expand[Numerator[Together[p]]], x], k},
  For[k = Length[cl], k >= 1, k--, If[!constPointZeroQ[cl[[k]]], Return[k - 1, Module]]];
  -Infinity];

constPointBlock::usage = "constPointBlock[body] evaluates body over the constant field K = Q(theta) of the point: no parameters, the constants of tragerConstPoint declared (tragerAlgConstants, tragerConstantI, tragerGeneralConstants for Root objects). HoldAll.";
SetAttributes[constPointBlock, HoldAll];
constPointBlock[body_] := With[{vals = Last /@ tragerConstPoint},
  Block[{tragerParams = {}, tragerConstPoint = None,
         tragerConstantI = MemberQ[vals, I],
         tragerAlgConstants = DeleteCases[vals, I],
         tragerGeneralConstants = !AllTrue[vals, # === I || (Head[#] === Power && rationalNumberQ[#[[1]]]) &]}, body]];

constPointCertificate::usage = "constPointCertificate[data] is the certificate of Theorem GC for one component (data: \"m\", \"B\" the shifted record, \"r\" the remainder, \"genus\", \"w\", \"N\", \"E\", \"res\" its residue data or None): it throws a NonElementary that holds at s = theta, or returns Null (no good point, or no certificate of the kinds (i)-(iii) at the first good point).";
constPointCertificate[data_Association] := Module[{ps, sigma, v, consts = First /@ tragerConstPoint},
  ps = Complement[tragerParams, consts];
  Do[
    sigma = Join[If[ps === {}, {}, paramSpecializationPoint[ps, 7 try + 3]], tragerConstPoint];
    v = Quiet[Internal`CPUTimeConstrained[catchTrager[constPointAt[data, sigma]],
          tragerOption["ConstPointBudget"], $Aborted]];
    tragerVerbose[If[v === $Failed, 2, 1], "constant point (Theorem GC, ConstPoint.m)", "point" -> sigma,
      "outcome" -> Which[v === $Failed, "not good", v === $Aborted, "past its budget", tragerFailQ[v], v[[1]] <> ": " <> v[[2]], True, "good: no certificate of kinds (i)-(iii)"]];
    Which[
      v === $Failed || (tragerFailQ[v] && v[[1]] === "Internal"), Null,
      tragerFailQ[v] && v[[1]] === "NonElementary",
        tragerConstPointHit = "at the point " <> ToString[Select[sigma, !MemberQ[consts, First[#]] &], InputForm] <>
          " of the parameters over Q(" <> StringRiffle[ToString[#, InputForm] & /@ (Last /@ tragerConstPoint), ", "] <>
          ") (Theorem GC): " <> v[[2]];
        throwNonElementary[tragerConstPointHit],
      (* a good point without a certificate, a decline there or its budget
         spent: no verdict (a further point would see the same structure) *)
      True, Return[Null, Module]],
    {try, 1, If[ps === {}, 1, tragerOption["ConstPointTries"]]}];
  Null];

constPointAt::usage = "constPointAt[data, sigma] is one point of constPointCertificate: $Failed when sigma is not good (C1)-(C3); a thrown NonElementary of kind (i), (ii) or (iii); Null otherwise.";
constPointAt[data_Association, sigma_List] := Module[
  {m = data["m"], B = data["B"], r = data["r"], w = data["w"], res = data["res"], G = data["B"]["G"],
   Gs, Ns, Es, rs, Bs, cr0, R0, Bp0, Ep0, res0, Z, ctx0, full, lt, genericRegular, genericProfile},
  genericRegular = regularAtInfinityQ[baseField[], B, r];
  genericProfile = paramSquarefreeProfile[Expand[Numerator[Together[G]]], w];
  {Gs, Ns, Es} = constPointSpec[#, sigma] & /@ {G, data["N"], data["E"]};
  rs = constPointSpec[r, sigma];
  If[MemberQ[{Gs, Ns, Es, rs}, $Failed], Return[$Failed, Module]];
  constPointBlock[
    Gs = Expand[Gs];
    (* (C1) the curve *)
    If[constPointDeg[Gs, w] =!= Exponent[Expand[Numerator[Together[G]]], w] ||
       paramSquarefreeProfile[Gs, w] =!= genericProfile,
      Return[$Failed, Module]];
    If[curveGenus[m, Gs, w] =!= data["genus"], Return[$Failed, Module]];
    Bs = curveBasis[m, Gs, w];
    (* (C2) the remainder *)
    If[constPointDeg[Es, w] =!= Exponent[Numerator[Together[data["E"]]], w], Return[$Failed, Module]];
    cr0 = Together[rs[[2]]];
    If[constPointDeg[Numerator[cr0], w] === -Infinity, Return[$Failed, Module]];
    (* (i) a pole at infinity, here and over Q(p, s) *)
    If[!regularAtInfinityQ[fieldQ[], Bs, rs],
      If[genericRegular, Return[$Failed, Module]];
      throwNonElementary["the Hermite remainder has a pole at infinity"]];
    If[!genericRegular, Return[$Failed, Module]];
    res0 = componentResiduePolynomial[Numerator[cr0], Denominator[cr0], m, Gs, w];
    (* (ii) no residues, here and over Q(p, s) *)
    If[res === None || res["R"] === 1,
      If[res0["R"] =!= 1, Return[$Failed, Module]];
      throwNonElementary["the Hermite remainder is a nonzero holomorphic differential (no residues)"]];
    If[res0["R"] === 1, Return[$Failed, Module]];
    (* (C3) the residues and their places *)
    Z = res["Z"];
    R0 = constPointSpec[res["R"], sigma];
    Bp0 = constPointSpec[res["Bp"], sigma];
    If[R0 === $Failed || Bp0 === $Failed, Return[$Failed, Module]];
    R0 = Expand[Numerator[Together[R0]]]; Bp0 = Expand[Numerator[Together[Bp0]]];
    If[constPointDeg[R0, Z] =!= Exponent[Numerator[Together[res["R"]]], Z] ||
       constPointZeroQ[Discriminant[R0, Z]] || constPointZeroQ[R0 /. Z -> 0], Return[$Failed, Module]];
    If[constPointDeg[Bp0, w] =!= Exponent[Numerator[Together[res["Bp"]]], w], Return[$Failed, Module]];
    Ep0 = Expand[D[Numerator[Together[Es]], w]];
    If[Exponent[Bp0, w] > 0 && (constPointZeroQ[Discriminant[Bp0, w]] || constPointZeroQ[Resultant[Bp0, Gs, w]] ||
         constPointZeroQ[Resultant[Bp0, Ep0, w]]), Return[$Failed, Module]];
    (* the residue polynomial computed at P0 is R(P0) up to a unit *)
    With[{R1 = Expand[Numerator[Together[res0["R"] /. res0["Z"] -> Z]]]},
      If[constPointDeg[R1, Z] =!= Exponent[R0, Z] ||
         !AllTrue[CoefficientList[Expand[R1 Coefficient[R0, Z, Exponent[R0, Z]] - R0 Coefficient[R1, Z, Exponent[R1, Z]]], Z], constPointZeroQ],
        Return[$Failed, Module]]];
    (* (iii) the number-field construction at P0, its divisor certificates
       only: every NonElementary thrown inside tragerLogTerms is a residue
       divisor of a Q-basis coordinate shown of infinite order *)
    ctx0 = Join[res0, <|"B" -> Bs, "genus" -> data["genus"], "N" -> Numerator[cr0], "E" -> Denominator[cr0],
                        "Ep" -> Expand[D[Denominator[cr0], w]], "Ysym" -> Unique["Yk"]|>];
    full = Join[ctx0, componentResidues[Numerator[cr0], Denominator[cr0], m, Gs, w]];
    lt = catchTrager[tragerLogTerms[full]];
    If[tragerFailQ[lt] && lt[[1]] === "NonElementary", Throw[lt, "TragerFail"]];
    If[tragerFailQ[lt] && lt[[1]] === "Internal", Return[$Failed, Module]];
    Null]];
