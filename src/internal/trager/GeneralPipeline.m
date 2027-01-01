(* ::Package:: *)

(* ========================================================================== *)
(* GeneralPipeline.m -- Trager's algorithm on a GENERAL curve F(x, y) = 0,     *)
(*                      [T] Ch 2-6 (design: docs/notes/TRAGER_PLAN.md,        *)
(*                      "General curves").                                    *)
(*                                                                            *)
(* The simple-radical engine (Pipeline.m) stays the fast path; this one runs  *)
(* only when the radical, Kummer and Unnest routes decline, or on an explicit *)
(* curve.  For f(x, y) dx on F(x, y) = 0 (F over Q, irreducible, absolutely   *)
(* irreducible):                                                              *)
(*   1. shift x = a + 1/z, a an integer with lc_y F(a), disc_y F(a) and the   *)
(*      denominator of f nonzero ([T] p.44): z = infinity is x = a, an        *)
(*      ordinary point where f dx is regular; y is kept;                      *)
(*   2. the record of g(z, y) = z^(deg_x F) F(a + 1/z, y) (CurveGeneral.m):   *)
(*      integral basis normal at infinity, structure constants, derivation;   *)
(*   3. Hermite reduction on the coupled system ([T] eq. (11), Hermite.m);    *)
(*   4. a pole at infinity left in the remainder proves non-elementarity      *)
(*      ([T] Ch 4 Sec 3 Theorem 1);                                           *)
(*   5. residues: the remainder is G/D dz, G integral, D squarefree, and the  *)
(*      values (G/D')(P) at the places over the roots of D are the roots of   *)
(*          R(Z) = Res_z( Norm(Z D' - G), D )      ([T] eq. (7) p.58);        *)
(*   6. divisors: for a root alpha, J = <D, G - alpha D'> and                 *)
(*          delta_alpha = <D> + J^e    (e the largest ramification index      *)
(*      over the roots of D, 1 when they are unramified) has order r_P at     *)
(*      every place P with (G/D')(P) = alpha and 0 elsewhere, so the residue  *)
(*      divisor is Sum alpha delta_alpha (the derivation: TRAGER_PLAN.md);    *)
(*   7. one divisor per direction of a Q-basis of the residues ([T] Ch 5      *)
(*      Sec 1), a principal multiple of each ([T] Ch 6 Sec 1), the residual   *)
(*      checked exactly ([T] p.71): a nonzero holomorphic difference proves   *)
(*      non-elementarity;                                                     *)
(*   8. back to x (z = 1/(x - a)).                                            *)
(* Every answer is also checked by differentiation by the caller.             *)
(* ========================================================================== *)

generalShiftPoint::usage = "generalShiftPoint[Fxy, y, x, den] is the integer a of least absolute value (0, 1, -1, 2, ...) with lc_y F(a), disc_y F(a) and den(a) all nonzero (den a polynomial in x, or in x and y, when Res_y(den, F) is used): x = a is an ordinary point of the curve, not under a pole of the integrand.";
generalShiftPoint[Fxy_, y_Symbol, x_Symbol, den0_] := Module[{F = baseField[], n = Exponent[Fxy, y], ok, a = 0, k = 0},
  (* each candidate tested on univariate data at x = a, in canonical form over
     the constant field (kc): the bivariate disc_y F and Res_y(den, F) over
     Q(constants) took 56 s on a degree-6 curve over Q(Sqrt[3]).  With
     lc_y F(a) != 0, Res_y(den(a, y), F(a, y)) != 0 says exactly that no pole
     of the integrand lies over x = a *)
  ok[a0_] := Module[{Fa = kc[F, Fxy /. x -> a0], da = kc[F, Together[den0 /. x -> a0]]},
    Exponent[Fa, y] === n &&
      !rcZeroQ[F, kc[F, If[F["Type"] === "Q" && tragerAlgConstants =!= {},
        With[{K0 = constNF[]}, constFieldReadback[K0, kc[K0, Discriminant[kc[K0, Fa], y]]]],
        Discriminant[Fa, y]]]] &&
      da =!= 0 && (FreeQ[da, y] ||
        !rcZeroQ[F, kc[F, If[F["Type"] === "Q" && tragerAlgConstants =!= {},
          With[{K0 = constNF[]}, constFieldReadback[K0, kc[K0, Resultant[kc[K0, da], kc[K0, Fa], y]]]],
          Resultant[da, Fa, y]]]])];
  While[True,
    a = If[OddQ[k], (k + 1)/2, -k/2];
    If[TrueQ[Quiet[ok[a]]], Return[a, Module]];
    If[++k > 10000, throwInternal["generalShiftPoint"]]]];

shiftedCurve::usage = "shiftedCurve[Fxy, y, x, a, z] is g(z, y) = z^(deg_x F) F(a + 1/z, y), expanded: the curve in the coordinate z = 1/(x - a).";
shiftedCurve[Fxy_, y_Symbol, x_Symbol, a_, z_Symbol] :=
  Expand[Together[z^Exponent[Fxy, x] (Fxy /. x -> a + 1/z)]];

elementFromExpr::usage = "elementFromExpr[F, B, e, y] is the element of the function field of the general record B given by the expression e, a rational function of B[\"x\"] and y (y may appear in the denominator: the quotient is taken in the field, afDivide).";
elementFromExpr[F_Association, B_Association, e_, y_Symbol] := Module[{t = Together[e], num, den},
  num = Numerator[t]; den = Denominator[t];
  If[FreeQ[den, y], afFromY[F, B, e, y],
    (* in the power basis first (powerQuotient: 77 s -> < 1 s over Q(a) on
       R6-D04a's degree-6 compositum), on the basis otherwise *)
    With[{pq = If[generalCurveQ[B], powerQuotient[F, B, CoefficientList[Expand[num], y], CoefficientList[Expand[den], y]], None]},
      If[pq =!= None, pq, afDivide[F, B, afFromY[F, B, num, y], afFromY[F, B, den, y]]]]]];

differentialRegularAtInfinityQ::usage = "differentialRegularAtInfinityQ[F, B, r] is True when the differential r dz (r a coordinate list on the general record B, whose basis is normal at infinity with z = infinity unramified) has no pole at infinity: z^(-delta_i) w_i is a local integral basis there and dz has order -2 at every place over z = infinity, so r dz is regular iff deg c_i + delta_i <= -2 for every nonzero coordinate c_i.";
differentialRegularAtInfinityQ[F_Association, B_Association, r_List] :=
  AllTrue[Range[B["m"]], rcZeroQ[F, r[[#]]] || rcDeg[F, r[[#]], B["x"]] + B["delta"][[#]] <= -2 &];

curveDiscriminant::usage = "curveDiscriminant[F, B] is the discriminant of the integral basis of the general record B: Det of the trace form Tr(w_i w_j), a polynomial in B[\"x\"] whose roots are exactly the finite branch points.";
curveDiscriminant[F_Association, B_Association] := Module[{m = B["m"], tr},
  tr = Table[kc[F, Total[Diagonal[afMultMatrix[F, B, afUnit[B, i]]]]], {i, 0, m - 1}];
  kc[F, Det[Table[
    kc[F, Sum[tr[[k[[1]] + 1]] k[[2]], {k, B["tensor"][[i, j]]}]], {i, m}, {j, m}]]]];

generalCurveDiscriminant::usage = "generalCurveDiscriminant[F, B] is curveDiscriminant[F, B], computed in the number field when B carries one (generalNFBase) and read back.";
generalCurveDiscriminant[F_Association, B_Association] := If[KeyExistsQ[B, "NF"],
  generalNFBack[B, generalNFRun[B, Function[{K0, Bn}, curveDiscriminant[K0, Bn]]]],
  curveDiscriminant[F, B]];

(* -------------------------------------------------------------------------- *)
(* Q(constants) as a number field.  The radical engine writes a constant     *)
(* field Q(c_1, ...) as Q with the constants left as radicals (kc through    *)
(* constNF[] on every call).  On a general curve the base stages are matrix *)
(* computations -- the record's determinants, adjugates and Hermite forms,   *)
(* the coupled Hermite system, the norm and its resultant -- and over radical *)
(* expressions they did not finish in 150 s on a degree-6 curve over          *)
(* Q(Sqrt[3]).  So they run over K0 = constNF[] itself, a number field whose  *)
(* kc is a remainder modulo mu (baseField[] returns K0 while                 *)
(* tragerBaseOverride is set), and the results are read back to explicit     *)
(* constants for the logarithmic part, whose residue fields carry the         *)
(* constants already (residueField, kauersFieldOfRoot).  The number-field    *)
(* record rides along in the read-back one as "NF" -> {K0, B}.               *)
(* -------------------------------------------------------------------------- *)

generalNFRun::usage = "generalNFRun[B, fn] evaluates fn[K0, Bn] with the number-field record {K0, Bn} = B[\"NF\"] and baseField[] = K0.";
generalNFRun[B_Association, fn_] := With[{nf = B["NF"]},
  Block[{tragerBaseOverride = nf[[1]]}, fn[nf[[1]], nf[[2]]]]];

generalNFBack::usage = "generalNFBack[B, e] reads the expression e over the number field of B[\"NF\"] (polynomials or rational functions in its generator) back to explicit constants.";
generalNFBack[B_Association, e_] := generalNFBackK[B["NF"][[1]], e];
generalNFBackK::usage = "generalNFBackK[K0, e] reads the expression e over the number field K0 (polynomials or rational functions in its generator) back to explicit constants: generalNFBack with the field given directly.";
generalNFBackK[K0_Association, e_] := With[{t = Together[e]},
  Expand[constFieldReadback[K0, Numerator[t]]]/Expand[constFieldReadback[K0, Denominator[t]]]];

generalRecordIn::usage = "generalRecordIn[K, B] is the general record B with its entries in the canonical form of the field K (kc, rc) when B is over Q(constants) (it carries \"NF\") and K is a number field that knows the constants (\"consts\"): the ideal arithmetic over K then multiplies polynomials in K's generator (and the native Products kernel applies) instead of rewriting the radicals of every entry on every product. B itself otherwise.";
generalRecordIn[K_Association, B_Association] := If[!KeyExistsQ[B, "NF"] || !KeyExistsQ[K, "consts"], B,
  Join[B, <|"g" -> kc[K, B["g"]], "h" -> (rc[K, #] & /@ B["h"]),
    "W" -> Map[rc[K, #] &, B["W"], {2}], "Winv" -> Map[rc[K, #] &, B["Winv"], {2}],
    "tensor" -> Map[{#[[1]], kc[K, #[[2]]]} &, B["tensor"], {3}],
    "E" -> kc[K, B["E"]], "Md" -> Map[kc[K, #] &, B["Md"], {2}]|>]];

generalNFRecordBack::usage = "generalNFRecordBack[K0, Bn] is the general record Bn over the number field K0 with every entry read back to explicit constants, carrying \"NF\" -> {K0, Bn}.";
generalNFRecordBack[K0_Association, Bn_Association] := Module[{rb = generalNFBackK[K0, #] &},
  Join[Bn, <|"g" -> rb[Bn["g"]], "h" -> (rb /@ Bn["h"]),
    "W" -> Map[rb, Bn["W"], {2}], "Winv" -> Map[rb, Bn["Winv"], {2}],
    "tensor" -> Map[{#[[1]], rb[#[[2]]]} &, Bn["tensor"], {3}],
    "E" -> rb[Bn["E"]], "Md" -> Map[rb, Bn["Md"], {2}], "NF" -> {K0, Bn}|>]];

idealSum::usage = "idealSum[F, B, I, J] is the sum I + J of two fractional ideals (the divisor min(delta_I, delta_J)): the Hermite form of their stacked rows over a common denominator.";
idealSum[F_Association, B_Association, I_Association, J_Association] := Module[{x = B["x"], L, rows},
  L = kLCM[F, {I["den"], J["den"]}, x];
  rows = Join[Map[kc[F, # kExactQuo[F, L, I["den"], x]] &, I["M"], {2}],
              Map[kc[F, # kExactQuo[F, L, J["den"], x]] &, J["M"], {2}]];
  idealReduce[F, B, <|"M" -> hnf[F, rows, x], "den" -> L|>]];

residueDivisorIdeal::usage = "residueDivisorIdeal[K, B, G, Dn, Da, alpha, e] is the ideal of the divisor delta_alpha = <Da> + <Da, G - alpha Dn'>^e over the field K of alpha (Dn the squarefree denominator of the remainder G/Dn, Da a factor of Dn under all the places with value alpha -- residueSupport; Da = Dn when omitted): the places P with (G/Dn')(P) = alpha, each with multiplicity its ramification index (e >= every ramification index over the roots of Da; see TRAGER_PLAN.md).";
residueDivisorIdeal[K_Association, B_Association, G_List, Dn_, alpha_, e_Integer] :=
  residueDivisorIdeal[K, B, G, Dn, Dn, alpha, e];
residueDivisorIdeal[K_Association, B_Association, G_List, Dn_, Da_, alpha_, e_Integer] := Module[
  {x = B["x"], Dp, gen, J},
  (* the value G/Dn' uses the derivative of the FULL squarefree denominator *)
  Dp = D[Dn, x];
  gen = MapIndexed[kc[K, #1 - If[First[#2] === 1, alpha Dp, 0]] &, G];
  J = idealFromGenerators[K, B, {kc[K, Da] afOne[B], gen}, Da];
  If[e === 1, J, idealPowerPlusD[K, B, J, e, Da]]];

idealPowerPlusD::usage = "idealPowerPlusD[K, B, J, e, Da] is J^e + <Da> for an integral ideal J containing Da, formed as P -> P J + <Da> (e - 1 times): every intermediate ideal contains Da O, so its Hermite form stays reduced modulo Da instead of growing with e (J^6 in full over a residue field took 50 s a divisor on a degree-6 curve).";
idealPowerPlusD[K_Association, B_Association, J_Association, e_Integer, Da_] := Module[
  {DaO = <|"M" -> kc[K, Da] IdentityMatrix[B["m"]], "den" -> 1|>, P = J, x = B["x"], nat},
  (* P J + Da O in one Hermite form modulo Da: the products of the rows of P
     and J with the rows Da e_k adjoined (what hnfModDet and the native kernel's
     DeterminantMultiple do) -- no product modulo det(P) det(J), whose degree
     grows with the power, and no second form for the sum.  The form is the
     same (P and J are integral, so the sum has denominator 1). *)
  If[TrueQ[tragerOption["ModularIdeals"]] && kDeg[K, kc[K, Da], x] > 0 && J["den"] === 1,
    Do[
      nat = nativeIdeal[K, B, P["M"], J["M"], kc[K, Da], 1];
      P = If[nat =!= None, nat,
        <|"M" -> hnfModDet[K, Flatten[Table[afTimesPoly[K, B, r, s], {r, P["M"]}, {s, J["M"]}], 1], x, kc[K, Da]],
          "den" -> 1|>],
      {e - 1}];
    Return[P, Module]];
  Do[P = idealSum[K, B, DaO, idealTimes[K, B, P, J]], {e - 1}];
  P];

residueFactorIdeal::usage = "residueFactorIdeal[K, B, G, Dn, Df, f, Z, e] is the residue divisor of a whole monic factor f(Z) over K: the places over the roots of Df (residueFactorSupport) where the value G/Dn' is a root of f, each with multiplicity its ramification index -- the ideal <Df, Dn'^d f(G/Dn')> (d = deg f; the element is formed by Horner's rule in G with polynomial coordinates), and, when Df meets the discriminant (e = m), <Df> + J^e as for one residue. For f = Z - alpha it is residueDivisorIdeal: Delta(f) is the sum of delta_alpha over the roots alpha of f, without the field of those roots.";
residueFactorIdeal[K_Association, B_Association, G_List, Dn_, Df_, f_, Z_Symbol, e_Integer] := Module[
  {x = B["x"], Dp, d, cs, H, J},
  d = Exponent[f, Z];
  cs = kc[K, #] & /@ CoefficientList[f, Z];
  If[d === 1, Return[residueDivisorIdeal[K, B, G, Dn, Df, -kc[K, cs[[1]] kInv[K, cs[[2]]]], e], Module]];
  Dp = D[Dn, x];
  (* H_d = c_d, H_i = H_(i+1) G + c_i Dn'^(d - i); coordinates kept mod Df *)
  H = afScale[K, cs[[d + 1]], afOne[B]];
  Do[
    H = afPlus[K, afTimes[K, B, H, G], afScale[K, kc[K, cs[[i + 1]] Dp^(d - i)], afOne[B]]];
    H = kRem[K, #, kc[K, Df], x] & /@ H,
    {i, d - 1, 0, -1}];
  J = idealFromGenerators[K, B, {kc[K, Df] afOne[B], H}, Df];
  If[e === 1, J, idealPowerPlusD[K, B, J, e, Df]]];

residueFactorSupport::usage = "residueFactorSupport[K, B, nrm, Dn, f, Z] is D_f = gcd(Dn, Res_Z(nrm, f)) over K: the factor of Dn under the places whose value G/Dn' is a root of the monic f (residueSupport for a linear f).";
residueFactorSupport[K_Association, B_Association, nrm_, Dn_, f_, Z_Symbol] := If[Exponent[f, Z] === 1,
  residueSupport[K, B, nrm, Dn, -kc[K, Coefficient[f, Z, 0] kInv[K, Coefficient[f, Z, 1]]], Z],
  kMonic[K, kGCD[K, kc[K, Dn], residueResultantModD[K, B, nrm, Dn, f, Z], B["x"]], B["x"]]];

residueResultantModD::usage = "residueResultantModD[K, B, nrm, D, f, Z] is Res_Z(nrm, f) modulo D over K (nrm in K[x][Z] with leading coefficient prime to D, f monic in Z over K): the Z-coefficients of nrm are reduced modulo D first, so the resultant is formed from polynomials of degree < deg D in x instead of the full norm. gcd(D, Res) = gcd(D, Res mod D), so residueFactorSupport is unchanged. With tragerOption[\"ModularIdeals\"] False, the full resultant.";
residueResultantModD[K_Association, B_Association, nrm_, D_, f_, Z_Symbol] := Module[{x = B["x"], Dk = kc[K, D], cs, d, nr},
  If[!TrueQ[tragerOption["ModularIdeals"]] || kDeg[K, Dk, x] <= 0, Return[kc[K, Resultant[nrm, f, Z]], Module]];
  cs = CoefficientList[nrm, Z];
  d = Length[cs] - 1;
  (* the leading coefficient must stay a unit mod D: the Sylvester matrix of the
     reduced pair is then the reduction of the original one *)
  If[d < 1 || kDeg[K, kGCD[K, Dk, kc[K, cs[[-1]]], x], x] > 0, Return[kc[K, Resultant[nrm, f, Z]], Module]];
  nr = Sum[kRem[K, kc[K, cs[[i + 1]]], Dk, x] Z^i, {i, 0, d}];
  kRem[K, kc[K, Resultant[nr, f, Z]], Dk, x]];

generalTraceCertificate::usage = "generalTraceCertificate[B, r, Dn, G, nrm, R, Z] looks for a non-elementarity certificate over the field Q(gamma) of ONE residue, as traceCertificate does on radical curves: if r = Sum c_j du_j/u_j then for every Q-linear lambda on the residues' span Sum lambda(alpha) delta_alpha is torsion.  lambda_j(alpha) = Tr(alpha gamma^j) is constant on the roots of each irreducible factor f_k of R over Q(gamma), so its divisor Sum_k lambda_k Delta(f_k) (residueFactorIdeal) is defined over Q(gamma), of degree deg q instead of that of the splitting field. Each is tested by two good primes (generalTorsionOrder: orders that disagree are a certificate) and, when it is not principal, by one exact test of its only possible multiple N; a certificate is thrown, otherwise Null (no verdict). Not over Q(i) or parameters. Over Q(constants) (generalConstantsQ, the record over the number field K0 carried as B[\"NF\"]) the field of one residue is built absolute (fieldOfRoot under tragerAbsoluteFields), so that its trace is Q-valued: lambda_j(alpha) = Tr_(L/Q)(alpha gamma^j), L the splitting field, is still a Q-linear functional on the residues' span, constant on the roots of each factor of R over K0(gamma) (TRAGER_PARAMETERS section 33.3; tragerOption[\"GeneralTraceConstants\"]).";
tragerOption["GeneralTraceConstants"] = True;
generalTraceConstantsQ::usage = "generalTraceConstantsQ[B] is True when generalTraceCertificate runs over the constant field K0 = Q(constants) (radical, Root or Gaussian constants, no parameters) of the record B over the number field K0 (B[\"NF\"]): tragerOption[\"GeneralTraceConstants\"].";
generalTraceConstantsQ[B_Association] := TrueQ[tragerOption["GeneralTraceConstants"]] && tragerParams === {} &&
  tragerBaseOverride === None && KeyExistsQ[B, "NF"] && (tragerAlgConstants =!= {} || TrueQ[tragerConstantI]);
generalTraceCertificate[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol] := Module[{qs, disc, consts},
  consts = generalTraceConstantsQ[B];
  If[!consts && (TrueQ[tragerConstantI] || tragerParams =!= {} || tragerAlgConstants =!= {}), Return[Null, Module]];
  If[baseField[]["Type"] =!= "Q", Return[Null, Module]];
  qs = SortBy[tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &]), Exponent[#, Z] &];
  disc = generalCurveDiscriminant[baseField[], B];
  (* over Q(constants) a failure inside (a field or a reduction the layer
     does not take) is no verdict, never an error: only a certificate leaves *)
  Do[If[!consts,
      generalTraceCertificateAt[B, r, Dn, G, nrm, R, Z, q, qs, disc],
      With[{res = catchTrager[Quiet[generalTraceCertificateAt[B, r, Dn, G, nrm, R, Z, q, qs, disc]]]},
        If[tragerFailQ[res] && res[[1]] === "NonElementary", Throw[res, "TragerFail"]]]],
    {q, qs}]];

(* -------------------------------------------------------------------------- *)
(* The trace certificate over Q(params) on a general curve (TRAGER_PARAMETERS *)
(* section 16, Theorem G).  The record B over Q(params) is exact (Round 2,    *)
(* ParamBasis.m).  At a specialisation p0 the shifted curve g(p0), the       *)
(* remainder r dz (written in the power basis, specialised and read on the   *)
(* record over Q) and the residue data are rebuilt over Q, and              *)
(* generalTraceCertificate runs there.  The point is good when               *)
(*   (G1) the record over Q at p0 has the generic genus and is absolutely    *)
(*        irreducible (dimL1 = 1): with the curve degree n kept, the family *)
(*        of smooth models is smooth over a neighbourhood of p0;             *)
(*   (G2) Dn keeps its degree and stays squarefree;                          *)
(*   (G3) the residue polynomial of the specialised remainder is R(p0), of   *)
(*        the full degree and squarefree, with the same factor degrees over *)
(*        Q as R over Q(params) (each factor stays irreducible).            *)
(* Then a certificate at p0 is one over Q(params): see Theorem G.           *)
(* tragerOption["ParamGeneralTraceCertificate"] -> False skips it.          *)
(* -------------------------------------------------------------------------- *)

tragerOption["ParamGeneralTraceCertificate"] = True;

generalParamTraceCertificate::usage = "generalParamTraceCertificate[B, r, Dn, R, Z] (over Q(params), B a general record of positive genus, r the Hermite remainder with squarefree denominator Dn and residue polynomial R) runs generalTraceCertificate at the first good specialisation of the parameters (see above) and throws its NonElementary certificate as one over Q(params); Null otherwise (no verdict).";
generalParamTraceCertificate[B_Association, r_List, Dn_, R_, Z_Symbol] := Module[{res, budget = tragerOption["TraceSpecializationBudget"]},
  (* the first good points under a CPU budget each, then as before (see
     paramTraceCertificate, Pipeline.m) *)
  If[tragerOption["TraceSpecializationPoints"] > 1,
    res = Quiet[Internal`CPUTimeConstrained[
      generalParamTraceCertificateRun[B, r, Dn, R, Z, tragerOption["TraceSpecializationPoints"], budget],
      tragerOption["TraceSpecializationPoints"] (budget + 1), $Aborted]];
    If[res =!= $Aborted && res =!= "expired", Return[res, Module]]];
  generalParamTraceCertificateRun[B, r, Dn, R, Z, Infinity, None]];

generalPointWhy::usage = "generalPointWhy is the reason the last candidate point of the parameters was not good for a specialisation search of the general engine (generalParamTraceCertificateRun, generalParamPointCtx), for Trager`$ParamPointLog.";
generalPointWhy = None;
gpNone::usage = "gpNone[why] records why in generalPointWhy and is None (a point that is not good).";
gpNone[why_String] := (generalPointWhy = why; None);

generalParamTraceCertificateRun::usage = "generalParamTraceCertificateRun[B, r, Dn, R, Z, kmax, budget] is generalParamTraceCertificate over at most kmax good points, the certificate at each under the CPU budget (None: unbounded, the first good point decides): throws the certificate, Null for no verdict, \"expired\" when every budget ran out.";
generalParamTraceCertificateRun[B_Association, r_List, Dn_, R_, Z_Symbol, kmax_, budget_] := Module[
  {z = B["x"], Yv = B["y"], Yexpr, degsR, try = 0, s, g0, B0, rExpr, r0, Dn0, G0, nrm0, R0, Rs, res, goods = 0},
  Yexpr = Together[afToY[B, r, Yv]];
  degsR = Sort[Exponent[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &])];
  While[try < tragerOption["SpecializationTries"] && goods < kmax,
    try++;
    s = paramSpecializationPoint[tragerParams, 53 try + 17];
    res = catchTrager[Catch[Block[{tragerParams = {}, generalBaseMemo = <||>},
      g0 = paramSpecializeValue[B["g"], s];
      rExpr = paramSpecializeValue[Yexpr, s];
      Rs = paramSpecializeValue[R, s];
      Dn0 = paramSpecializeValue[Dn, s];
      If[MemberQ[{g0, rExpr, Rs, Dn0}, $Failed], Throw[gpNone["a value has a pole at the point"], "gpt"]];
      If[Exponent[Dn0, z] =!= Exponent[Dn, z] || Exponent[PolynomialGCD[Dn0, D[Dn0, z]], z] > 0, Throw[gpNone["(G2) the denominator Dn changes degree or is not squarefree"], "gpt"]];
      B0 = generalCurve[Expand[Numerator[Together[g0]]], Yv, z, B["kinf"], fieldQ[]];
      (* (G1) *)
      If[B0["genus"] =!= B["genus"] || B0["dimL1"] =!= 1, Throw[gpNone["(G1) the genus or the constant field changes"], "gpt"]];
      r0 = elementFromExpr[fieldQ[], B0, rExpr, Yv];
      Dn0 = commonDenominator[r0, z];
      If[Exponent[Dn0, z] =!= Exponent[Dn, z], Throw[gpNone["(G2) the remainder's denominator changes degree"], "gpt"]];
      G0 = Expand[Together[# Dn0]] & /@ r0;
      nrm0 = generalResidueNorm[fieldQ[], B0, G0, Dn0, Z];
      R0 = residueFromNorm[B0, nrm0, Dn0, Z];
      (* (G3) *)
      If[R0 === 1 || Expand[R0 - tragerMonic[Together[Rs], Z]] =!= 0 ||
         Sort[Exponent[#, Z] & /@ (First /@ Select[FactorList[R0], !FreeQ[#[[1]], Z] &])] =!= degsR,
        Throw[gpNone["(G3) the residue polynomial changes"], "gpt"]];
      goods++;
      If[budget === None,
        generalTraceCertificateAt0[B0, r0, Dn0, G0, nrm0, R0, Z]; "noverdict",
        If[Quiet[Internal`CPUTimeConstrained[generalTraceCertificateAt0[B0, r0, Dn0, G0, nrm0, R0, Z]; True, budget, $Aborted]] === $Aborted,
          "expired", "noverdict"]]], "gpt"]];
    paramPointNote["trace certificate (generalParamTraceCertificate)", s,
      Which[res === None, generalPointWhy, tragerFailQ[res] && res[[1]] === "NonElementary", "good: certificate",
        res === "noverdict", "good: no verdict", res === "expired", "good: past its budget",
        tragerFailQ[res], "unusable: " <> res[[2]], True, "unusable"]];
    Which[
      tragerFailQ[res] && res[[1]] === "NonElementary",
        throwNonElementary["at the good specialisation " <> ToString[s, InputForm] <> " of the parameters: " <> res[[2]], certificateRelayInfo[res, res[[3]]]],
      (* any other failure on the specialised data (a degenerate point the
         checks above did not see) only makes the point unusable *)
      res === "noverdict", Return[Null, Module],
      True, Null]];
  If[budget === None, Null, "expired"]];

generalTraceCertificateAt0::usage = "generalTraceCertificateAt0[B, r, Dn, G, nrm, R, Z] is generalTraceCertificate over Q on the specialised data (throws a certificate or returns).";
generalTraceCertificateAt0[B_, r_, Dn_, G_, nrm_, R_, Z_] := (generalTraceCertificate[B, r, Dn, G, nrm, R, Z]; Null);

generalTraceCertificateAt::usage ="generalTraceCertificateAt[B, r, Dn, G, nrm, R, Z, q, qs, disc] is one step of generalTraceCertificate: gamma a root of q, the factors f_k of every q' in qs over Q(gamma), and the trace functionals lambda_j, j < deg q (traceCertificateAt).";
generalTraceCertificateAt[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol, q_, qs_List, disc_] := Module[
  {x = B["x"], m = B["m"], n = Exponent[q, Z], t = Unique["tg"], K, gamma, facs, lams, deltas, degs, ctx, mds, BK,
   consts = generalTraceConstantsQ[B]},
  Which[
    (* over Q(constants): K0 itself for a residue in K0, else the absolute
       field K0(gamma) (Q-valued traces); the factors of R over K0(gamma) *)
    consts && n === 1,
      K = constNF[]; gamma = kc[K, -Coefficient[q, Z, 0]]; facs = kMonic[K, kc[K, #], Z] & /@ qs,
    consts,
      With[{fr = Block[{tragerAbsoluteFields = True}, kauersFieldOfRoot[q, Z]]}, K = fr["F"]; gamma = fr["gamma"]];
      facs = kMonic[K, #, Z] & /@ (Join @@ (factorOverField[K, kc[K, #], Z] & /@ qs)),
    n === 1,
      K = fieldQ[]; gamma = -Coefficient[q, Z, 0]; facs = qs,
    True,
      K = fieldNF[t, q /. Z -> t, None]; gamma = t;
      (* certified pattern factorisation (traceFactorsOverField, Residues.m) *)
      facs = kMonic[K, #, Z] & /@ traceFactorsOverField[K, gamma, qs, Z, residueSymmetry[R, Z]]];
  (* a factor that is no polynomial in Z (a 1/0 from a constant the field
     layer does not map: R5-B04, D03 leaked Power::infy and Do::iterb from
     residueFactorIdeal) gives no verdict, as every failure here does *)
  If[!AllTrue[facs, PolynomialQ[#, Z] && FreeQ[#, ComplexInfinity | Indeterminate | DirectedInfinity] &], Return[Null, Module]];
  BK = generalRecordIn[K, B];
  lams = Table[
    Table[With[{d = Exponent[f, Z]}, kTrace[K, gamma^j (-Coefficient[f, Z, d - 1])]/(n d)], {f, facs}],
    {j, 0, n - 1}];
  lams = DeleteDuplicates[
    (With[{v = # LCM @@ (Denominator /@ #)}, v/(GCD @@ v) Sign[First[Select[v, # =!= 0 &]]]] &) /@
      Select[lams, !AllTrue[#, # === 0 &] &]];
  If[lams === {}, Return[Null, Module]];
  (* short functionals first (small reductions; with the optional exact
     pre-check, generalTraceDivisorPrincipalQ, the affordable ones) *)
  lams = SortBy[lams, Norm];
  deltas = Table[
    With[{Df = residueFactorSupport[K, BK, nrm, Dn, f, Z]},
      residueFactorIdeal[K, BK, G, Dn, Df, f, Z, If[kDeg[K, kGCD[K, Df, kc[K, disc], x], x] <= 0, 1, m]]],
    {f, facs}];
  degs = idealNormDegree[K, BK, #] & /@ deltas;
  ctx = <|"B" -> B, "r" -> r, "Dn" -> Dn, "K" -> K, "polys" -> facs, "R" -> R, "Z" -> Z, "degs" -> degs|>;
  mds = None;
  Do[
    Module[{Nb},
      If[b . degs =!= 0, throwInternal["generalTraceDivisorDegree", <|"b" -> b, "degs" -> degs|>]];
      (* a principal divisor proves nothing, and neither does any divisor whose
         only possible order is 1: the verdict is the same with or without an
         exact principality test first.  That test (ideal powers over Q(gamma))
         cost 110 s of a degree-6 case, where the reductions find the order 1
         of a principal divisor at once; tragerOption["TracePrincipalPrecheck"]
         restores it (small b only) *)
      If[!(TrueQ[tragerOption["TracePrincipalPrecheck"]] && Max[Abs[b]] <= 6 &&
           generalTraceDivisorPrincipalQ[K, BK, deltas, b]),
      If[mds === None,
        mds = catchTrager[generalGoodPrimes[ctx, 2]];
        If[tragerFailQ[mds], If[consts || tragerRetryableQ[mds], Return[Null, Module], Throw[mds, "TragerFail"]]]];
      (* orders mod two primes that disagree, or the only possible order
         refuted at a third: a certificate; otherwise no verdict for b (the
         divisor itself, delta^b over Q(gamma), is never formed: with b like
         {917, ...} its ideal power did not finish) *)
      Nb = catchTrager[Module[{n0 = generalTorsionOrder[ctx, mds, b]}, generalTorsionScreen[ctx, mds, b, n0]; n0]];
      If[tragerFailQ[Nb],
        If[Nb[[1]] === "NonElementary",
          throwNonElementary["a trace functional of the residues gives a divisor of infinite order over Q(gamma), deg " <>
            ToString[n] <> " (" <> Nb[[2]] <> ")", Nb[[3]]],
          If[consts, Return[Null, Module], Throw[Nb, "TragerFail"]]]]]],
    {b, lams}]];

generalTraceDivisorPrincipalQ::usage = "generalTraceDivisorPrincipalQ[K, B, deltas, b] is True when Sum_k b_k Delta_k (the ideals deltas over K) is principal.";
generalTraceDivisorPrincipalQ[K_Association, B_Association, deltas_List, b_List] := Module[{Ib = idealUnit[B]},
  Do[If[b[[k]] =!= 0, Ib = idealTimes[K, B, Ib, idealPower[K, B, deltas[[k]], b[[k]]]]], {k, Length[b]}];
  principalGenerator[K, B, Ib] =!= None];

generalResidueNorm::usage = "generalResidueNorm[F, B, G, Dn, Z] is Norm(Z Dn' - G) as a polynomial in Z and B[\"x\"] (the determinant of the multiplication matrix of Z Dn' - G, G a coordinate list): at a root x0 of Dn its roots in Z are the values (G/Dn')(P) at the places P over x0.";
generalResidueNorm[F_Association, B_Association, G_List, Dn_, Z_Symbol] := Module[{x = B["x"], Dp, el, m = B["m"], MG, cp},
  Dp = D[Dn, x];
  (* With w_0 = 1, Mult(Z D' - G) = Z D' Id - Mult(G), and its determinant is
     chi(Z D') for chi(T) = det(T Id - Mult(G)) over K[x] -- a univariate
     characteristic polynomial (native, Berkowitz) instead of a bivariate
     determinant (6 s of 13 s on an 8 x 8 record).  Over Q, GF(p) and Q(theta),
     entries polynomial with rational coefficients (in x, and t over Q(theta):
     the result is then reduced mod mu, which every Q(theta) caller does with
     kc anyway); otherwise the determinant below. *)
  (* over Q(params) (no extension) the same characteristic polynomial, in the
     ffield kernel over Q(params)[x] (tragerOption["ParamResidueNorm"]): the
     symbolic 4 x 4 determinant in Z, x and a passed 75 s on
     D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x] *)
  If[nativeQ[F] && F["Type"] === "Fn" && !fieldExtQ[F] && TrueQ[tragerOption["ParamResidueNorm"]] &&
     Table[afTensorProduct[B, afUnit[B, i], afUnit[B, 0]], {i, 0, m - 1}] === IdentityMatrix[m],
    MG = Table[kc[F, #] & /@ afTensorProduct[B, afUnit[B, i], G], {i, 0, m - 1}];
    If[AllTrue[Flatten[MG], PolynomialQ[#, x] &],
      cp = FLINT`PolynomialCharacteristicPolynomial[MG, x, Sequence @@ nativeOpts[F]];
      If[ListQ[cp], Return[Expand[Fold[#1 Z Dp + #2 &, 0, Reverse[cp]]], Module]]]];
  If[nativeQ[F] && MemberQ[{"Q", "GF", "NF"}, F["Type"]] &&
     Table[afTensorProduct[B, afUnit[B, i], afUnit[B, 0]], {i, 0, m - 1}] === IdentityMatrix[m],
    MG = Table[kc[F, #] & /@ afTensorProduct[B, afUnit[B, i], G], {i, 0, m - 1}];
    If[AllTrue[Flatten[MG], If[F["Type"] === "NF",
         PolynomialQ[#, {x, F["t"]}] && VectorQ[Flatten[{CoefficientList[#, {x, F["t"]}]}], rationalNumberQ],
         kRationalPolyQ[#, x]] &],
      cp = FLINT`PolynomialCharacteristicPolynomial[MG, x, Sequence @@ nativeOpts[F]];
      (* Horner: a constant Dn has D' = 0, and (Z D')^0 would be 0^0 *)
      If[ListQ[cp], Return[Expand[Fold[#1 Z Dp + #2 &, 0, Reverse[cp]]], Module]]]];
  el = MapIndexed[#1 + If[First[#2] === 1, Z Dp, 0] &, -G];          (* Z D' - G *)
  Expand[Det[Table[afTensorProduct[B, afUnit[B, i], el], {i, 0, B["m"] - 1}]]]];

generalResiduePolynomial::usage = "generalResiduePolynomial[F, B, G, Dn, Z] is the monic squarefree polynomial over Q whose roots are the distinct nonzero values (G/Dn')(P) at the places over the roots of Dn: the squarefree part of Res_z(Norm(Z Dn' - G), Dn) ([T] eq. (7) p.58), zero roots removed; 1 when there is none.";
generalResiduePolynomial[F_Association, B_Association, G_List, Dn_, Z_Symbol] :=
  residueFromNorm[B, generalResidueNorm[F, B, G, Dn, Z], Dn, Z];

residueFromNorm::usage = "residueFromNorm[B, nrm, Dn, Z] is the residue polynomial from the norm nrm = Norm(Z Dn' - G) (see generalResiduePolynomial).";
(* Over Q(params) the resultant is taken factor by factor (Lemma F): Dn is
   squarefree, so Res_x(nrm, Dn) = c Prod_i Res_x(nrm, D_i) over the
   irreducible factors D_i of Dn in Q[params][x] (c in Q(params)), and the
   squarefree part of a product is the lcm of the squarefree parts of its
   factors.  Each D_i is small (a linear factor gives nrm at its root), where
   the subresultant chain of the whole product swelled in the parameters:
   1/((x - c) Sqrt[a + Sqrt[x^3 + b]]), deg nrm = 16, deg Dn = 5: over 160 s
   for the joint resultant, 0.5 s factor by factor
   (tragerOption["ResidueNormByFactors"]; TRAGER_PARAMETERS section 28) *)
tragerOption["ResidueNormByFactors"] = True;
residueFromNorm[B_Association, nrm_, Dn_, Z_Symbol] /; tragerParams =!= {} && !KeyExistsQ[B, "NF"] &&
    TrueQ[tragerOption["ResidueNormByFactors"]] := Module[{x = B["x"], fl, sq, sf, k},
  fl = Select[FactorList[Numerator[Together[Dn]]], !FreeQ[#[[1]], x] &];
  If[fl === {}, throwInternal["generalResidueResultantZero"]];
  sq = Table[
    With[{Si = Expand[Resultant[nrm, f[[1]], x]]},
      If[Si === 0, throwInternal["generalResidueResultantZero"]];
      Times @@ (First /@ Select[FactorSquareFreeList[Si], !FreeQ[#[[1]], Z] &])],
    {f, fl}];
  sf = Expand[Fold[PolynomialLCM, 1, sq]];
  If[Exponent[sf, Z] <= 0, Return[1, Module]];
  k = Exponent[sf, Z, Min];
  sf = Expand[sf/Z^k];
  If[Exponent[sf, Z] <= 0, Return[1, Module]];
  tragerMonic[sf, Z]];
tragerOption["ResidueByInterpolation"] = True;
residueResultantInterpolate::usage = "residueResultantInterpolate[K, nrm, Dn, x, Z] is Res_x(nrm, Dn) over the number field K = Q[t]/(mu) (nrm in K[x, Z], Dn in K[x], written in t), by evaluation at Z = z0 and interpolation: S(Z) has degree at most deg_Z(nrm) deg_x(Dn), so that many points plus one where nrm keeps its x-degree (the resultant then specialises) give S, interpolated coefficientwise in the power basis of t over Q. One trivariate resultant in x, Z and t, reduced mod mu only afterwards, took 29 s on a Q(i) record whose 49 univariate-in-x resultants take 4.5 s (R5-B05).";
residueResultantInterpolate::usage = "residueResultantInterpolate[K, nrm, Dn, x, Z] is Res_x(nrm, Dn) over the number field K, as a polynomial in Z, by interpolation: its Z-degree is at most deg_Z(nrm) deg_x(Dn), so it is read at that many plus one integers z0 (where the x-leading coefficient of nrm does not vanish), each value a resultant over K of polynomials in x alone, and interpolated coordinatewise in the generator t. The bivariate resultant over Q(Sqrt[2]) cost 29.5 s on R5-B05, the interpolation 5.4 s.";
residueResultantInterpolate[K_Association, nrm_, Dn_, x_Symbol, Z_Symbol] := Module[
  {t = K["t"], dmu = Exponent[K["mu"], K["t"]], D = Exponent[nrm, Z] Exponent[Dn, x], dx = Exponent[nrm, x], lcx, nodes = {}, z0 = 0, vals, cols},
  lcx = Coefficient[nrm, x, dx];
  While[Length[nodes] < D + 1,
    If[kc[K, lcx /. Z -> z0] =!= 0, AppendTo[nodes, z0]];
    z0 = If[z0 <= 0, 1 - z0, -z0]];
  vals = kResultant[K, nrm /. Z -> #, Dn, x] & /@ nodes;
  (* coefficientwise in t: each coordinate is a rational polynomial in Z *)
  cols = Table[InterpolatingPolynomial[Transpose[{nodes, Coefficient[#, t, j] & /@ vals}], Z], {j, 0, dmu - 1}];
  kc[K, Expand[Sum[cols[[j + 1]] t^j, {j, 0, dmu - 1}]]]];

residueFromNorm[B_Association, nrm_, Dn_, Z_Symbol] := Module[{x = B["x"], S, k, sf},
  (* over Q(constants) the resultant in the number field (generalNFBase), by
     interpolation in Z: each value a resultant over K of polynomials in x
     alone (29.5 s -> 5.4 s on R5-B05) *)
  S = If[KeyExistsQ[B, "NF"],
    generalNFBack[B, generalNFRun[B, Function[{K0, Bn},
      If[TrueQ[tragerOption["ResidueByInterpolation"]],
        residueResultantInterpolate[K0, kc[K0, nrm], kc[K0, Dn], x, Z],
        kResultant[K0, nrm, Dn, x]]]]],
    Expand[Resultant[nrm, Dn, x]]];
  If[S === 0, throwInternal["generalResidueResultantZero"]];
  k = Exponent[S, Z, Min];
  S = Expand[tragerTogether[S/Z^k]];
  If[Exponent[S, Z] <= 0, Return[1, Module]];
  sf = Times @@ (First /@ Select[tragerFactorList[S], !FreeQ[#[[1]], Z] &]);
  tragerMonic[sf, Z]];

(* -------------------------------------------------------------------------- *)
(* The residue polynomial over Q(params) without the resultant.              *)
(* S(Z) = Res_x(Norm(Z Dn' - G), Dn) is, up to a nonzero factor of Q(params), *)
(* the characteristic polynomial chi of multiplication by h = G/Dn' on the   *)
(* Q(params)-algebra O/Dn O (O the integral closure, dimension m deg Dn): its *)
(* roots are the values of h at the places over the roots of Dn.  Its       *)
(* content in the parameters is most of its size, as for radical curves     *)
(* (Residues.m, residueMinimalPolynomial): 42.5 s of the 52 s of             *)
(* D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x].                                    *)
(*                                                                            *)
(* Lemma R'.  Let p0 be a specialisation at which Dn keeps its degree and     *)
(* stays squarefree and the coefficients of nrm and Dn are defined, and let   *)
(* c be the monic squarefree part of S(p0)(Z) = Res_x(nrm(p0), Dn(p0)).  If c *)
(* has rational coefficients and c(h)^m = 0 in O/Dn O, then c is the         *)
(* squarefree part of S.                                                     *)
(* Proof.  c(h) nilpotent means c vanishes at every eigenvalue of h, so      *)
(* sqf(chi) | c.  S(p0) is the specialisation of S up to a nonzero factor    *)
(* (a resultant specialises when the leading coefficient of Dn does not       *)
(* vanish), and specialising can only merge roots: deg sqf(S(p0)) <=         *)
(* deg sqf(S).  So deg c <= deg sqf(chi) <= deg c, and both are monic.  The  *)
(* nilpotency index on a fibre is at most its dimension m, so c(h)^m = 0 is  *)
(* the test.  QED.  Computed with the coordinates of h = G (Dn')^(-1) mod Dn  *)
(* (polynomial; Dn' is a unit modulo the squarefree Dn) and every product     *)
(* reduced modulo Dn coordinatewise -- the basis is integral, so the         *)
(* structure constants are polynomials and O/Dn O is the quotient            *)
(* coordinatewise.                                                            *)
(* -------------------------------------------------------------------------- *)

generalResidueParam::usage = "generalResidueParam[F, B, nrm, Dn, G, Z] is, over Q(params), the residue polynomial of residueFromNorm (the monic squarefree part of Res_x(nrm, Dn) without its zero root) read at two specialisations and proved by Lemma R' (see above); None when the specialisations disagree, carry the parameters, or the proof fails (the caller computes the resultant).";
generalResidueParam[F_Association, B_Association, nrm_, Dn_, G_List, Z_Symbol] := Module[
  {x = B["x"], m = B["m"], cands = {}, try = 0, s, nr0, Dn0, S0, c, Dm, hinv, h, acc, k},
  While[Length[cands] < 2 && try < 12,
    try++;
    s = paramSpecializationPoint[tragerParams, 37 try + 11];
    Dn0 = paramSpecializeValue[Dn, s]; nr0 = paramSpecializeValue[nrm, s];
    If[Dn0 === $Failed || nr0 === $Failed || !PolynomialQ[Dn0, x] || Exponent[Dn0, x] =!= Exponent[Dn, x], Continue[]];
    If[Exponent[PolynomialGCD[Dn0, D[Dn0, x]], x] > 0, Continue[]];
    S0 = Expand[Resultant[nr0, Dn0, x]];
    If[S0 === 0 || FreeQ[S0, Z], Continue[]];
    c = Expand[Times @@ (First /@ Select[FactorSquareFreeList[S0], !FreeQ[#[[1]], Z] &])];
    AppendTo[cands, Expand[c/Coefficient[c, Z, Exponent[c, Z]]]]];
  If[Length[cands] < 2 || cands[[1]] =!= cands[[2]] || !AllTrue[CoefficientList[cands[[1]], Z], rationalNumberQ],
    Return[None, Module]];
  c = cands[[1]];
  If[Exponent[c, Z] > tragerOption["ResidueBySpecializationMaxDegree"], Return[None, Module]];
  (* the proof: c(h)^m = 0 in O/Dn O *)
  Dm = kMonic[F, kc[F, Dn], x];
  hinv = kInvMod[F, kc[F, D[Dn, x]], Dm, x];
  If[hinv === None, Return[None, Module]];
  h = kRem[F, kc[F, # hinv], Dm, x] & /@ G;
  If[!AllTrue[h, PolynomialQ[#, x] &], Return[None, Module]];
  With[{red = Function[v, kRem[F, kc[F, #], Dm, x] & /@ v]},
    acc = afScale[F, Coefficient[c, Z, Exponent[c, Z]], afOne[B]];
    Do[acc = red[afPlus[F, afTimes[F, B, acc, h], afScale[F, Coefficient[c, Z, j], afOne[B]]]], {j, Exponent[c, Z] - 1, 0, -1}];
    k = acc;
    Do[k = red[afTimes[F, B, k, acc]], {m - 1}]];
  If[!AllTrue[k, # === 0 &], Return[None, Module]];
  (* as residueFromNorm: the zero root removed, monic *)
  c = Expand[c/Z^Exponent[c, Z, Min]];
  If[Exponent[c, Z] <= 0, 1, tragerMonic[c, Z]]];

residueSupport::usage ="residueSupport[K, B, nrm, Dn, alpha, Z] is D_alpha = gcd(Dn, Norm(alpha Dn' - G)) over K: the factor of Dn under the places where (G/Dn')(P) = alpha. Building delta_alpha over D_alpha instead of Dn keeps branch points that carry other (zero) values out of it, so the ramification exponent e is 1 whenever the places of alpha are unramified.";
residueSupport[K_Association, B_Association, nrm_, Dn_, alpha_, Z_Symbol] :=
  kMonic[K, kGCD[K, kc[K, Dn], kc[K, nrm /. Z -> alpha], B["x"]], B["x"]];


(* -------------------------------------------------------------------------- *)
(* The logarithmic part: two constructions, as for radical curves            *)
(* (Pipeline.m, tragerComponentLogPart).                                      *)
(*                                                                            *)
(* Q-BASIS (generalBasisLogPart): over the field of ALL residues -- the       *)
(* splitting field of R(Z) -- the residue divisor Sum_alpha alpha delta_alpha *)
(* is split along a Q-basis of the residues' span; complete (a divisor of     *)
(* infinite order there is a certificate), but the splitting field of an      *)
(* irreducible factor of degree d may have degree d!: 720 for the genus-0     *)
(* y^3 - y = x and (3x - 1)/((2x^2 + 2x + 2) y), which FriCAS does in 0.2 s.  *)
(*                                                                            *)
(* ORBIT (generalOrbitLogPart): one Galois orbit of residues at a time.  For  *)
(* each irreducible factor q of R over Q, over K = Q(gamma) = Q[Z]/(q) only,  *)
(* delta_gamma (residueDivisorIdeal) has degree kappa and                      *)
(*     n delta_gamma - kappa (z - c)_0              (degree 0)                *)
(* with c an integer off the poles of the remainder.  If it is principal,     *)
(* div(u_gamma), the term (1/n) RootSum[q, # Log[u(#)] &] has residue gamma   *)
(* r_p at every place p of delta_gamma (ord_p u = n r_p), and at a place over *)
(* z = c (ramification e_p) the residue -(e_p/n) Sum_gamma gamma kappa_gamma  *)
(* = 0: the residues of the remainder sum to zero.  So when every orbit       *)
(* divisor is principal the construction is complete, and a nonzero          *)
(* remainder minus it is a nonzero holomorphic differential: a certificate.   *)
(* Genus 0: every degree-0 divisor is principal, the orbits always close.     *)
(* Positive genus: an orbit divisor may have infinite order while the Q-basis *)
(* combinations are torsion (residues with Q-linear relations), so a         *)
(* non-principal orbit is NOT a certificate: the Q-basis construction runs.   *)
(* -------------------------------------------------------------------------- *)

generalLogPart::usage = "generalLogPart[B, r, Y] is the logarithmic part of the Hermite remainder r on the general record B, as expressions in B[\"x\"] and Y: {{coef, arg}, ...} (coef Log[arg]) and {{coef, RootSum[q, Function[# Log[arg]]], \"RootSum\"}, ...}, the sum checked exactly against r. Chooses between the orbit construction (generalOrbitLogPart, over Q(gamma) one factor of R at a time) and the Q-basis one (generalBasisLogPart, over the splitting field) as the radical path does; in positive genus the trace integrals (generalTraceIntegralLogPart, TraceIntegrals.m) come after the orbits and before any construction over the splitting field, an answer only with a zero exact residual. Throws a NonElementary certificate when the remainder is a nonzero holomorphic differential, the residual of a complete construction is nonzero, or (positive genus) a residue divisor has infinite order.";
generalLogPart[B_Association, r_List, Y_Symbol] := Module[
  {F0 = baseField[], x = B["x"], Dn, G, Z = Unique["Z"], R, nrm, degs, crude, basisFirst, attempt, orb, orbitFirst, traceTried = False},
  Dn = commonDenominator[r, x];
  G = kc[F0, Together[# Dn]] & /@ r;
  nrm = If[KeyExistsQ[B, "NF"],
    generalNFBack[B, generalNFRun[B, Function[{K0, Bn},
      kc[K0, generalResidueNorm[K0, Bn, kc[K0, #] & /@ G, kc[K0, Dn], Z]]]]],
    generalResidueNorm[F0, B, G, Dn, Z]];
  R = If[tragerParams =!= {} && TrueQ[tragerOption["ResidueBySpecialization"]] && !KeyExistsQ[B, "NF"],
    generalResidueParam[F0, B, nrm, Dn, G, Z], None];
  If[R === None, R = residueFromNorm[B, nrm, Dn, Z], tragerNoteRoute["ResidueBySpecialization"]];
  tragerVerbose[1, "residues (general record)", "denominator Dn" -> Dn, "residue norm" -> nrm, "R(Z)" -> R,
    "factored" -> If[R === 1, {}, tragerFactorList[R]]];
  If[R === 1,
    assertHolomorphic[F0, B, r, "generalNoResidues"];
    throwNonElementary["the Hermite remainder is a nonzero holomorphic differential (no residues)"]];
  degs = Exponent[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &]);
  crude = Times @@ (Factorial /@ degs);
  (* the same policy as tragerComponentLogPart: genus 0 takes the orbits      *)
  (* unless the splitting field is tiny (simplest logands); positive genus    *)
  (* takes the complete Q-basis construction unless it is hopeless           *)
  basisFirst = Max[degs] === 1 || If[B["genus"] === 0, Max[degs] <= 2 && crude <= 8, crude <= 5040];
  (* over Q(constants) the splitting field is [K0 : Q] times larger again: the
     orbits first (a degree-3 residue over Q(Sqrt[3]) on a genus-1 curve: 66 s
     by its orbit, over 200 s by the Q-basis over the splitting field) *)
  If[generalConstantsQ[], basisFirst = Max[degs] === 1];
  (* positive genus, the field of all residues larger than that of one: the
     orbits are tried first when every orbit divisor is principal outright
     (no torsion search), over Q(gamma) instead of the splitting field.  A
     success is complete (and a nonzero residual then a certificate, as
     always); otherwise the certificate and the Q-basis construction below run
     as before.  nested_19-vi: one principal orbit over Q(2^(1/3)), where the
     Q-basis needed an order-6 multiple over a degree-6 field (110 s per basis
     divisor).  tragerOption["GeneralOrbitsFirst"] -> False restores the order *)
  orbitFirst = TrueQ[tragerOption["GeneralOrbitsFirst"]] && B["genus"] =!= 0 && basisFirst &&
    crude > Max[degs];
  tragerVerbose[1, "log part: choice of construction (general)", "factor degrees of R" -> degs, "Prod deg!" -> crude,
    "genus" -> B["genus"], "Q-basis first" -> basisFirst, "orbits first" -> orbitFirst];
  (* over Q(params), positive genus: the trace functionals at a good
     specialisation (Theorem G below), before any construction (the orbit ideals over Q(params)[t]/(q) are
     the slow part: 58 s in one ideal power on 1/((x - 2) Sqrt[a + Sqrt[x^3 + 1]])) -- the
     torsion orders of the complete construction come from reductions mod p,
     which the parameters do not allow *)
  If[tragerParams =!= {} && B["genus"] =!= 0 && TrueQ[tragerOption["ParamGeneralTraceCertificate"]],
    generalParamTraceCertificate[B, r, Dn, R, Z]];
  If[orbitFirst,
    orb = generalOrbitLogPart[B, r, Dn, G, nrm, R, Z];
    If[orb =!= $Failed, Return[generalOrbitExpressions[B, orb, Z, Y], Module]]];
  (* the trace integrals after the orbits, before the certificate and any
     construction over the splitting field (TraceIntegrals.m, as tragerLogPart
     does on the radical engine): the trace divisors over Q(gamma), an answer
     only with a zero exact residual, never a verdict.  The whole-curve route
     of a square root (wholeCurveGate2Q) reached the splitting field of degree
     24 here: 537 s and 28,103 leaves on the quartic trace witness *)
  If[orbitFirst,
    traceTried = True;
    With[{ti = generalTraceIntegralLogPart[B, r, Dn, G, nrm, R, Z, Y]}, If[ti =!= $Failed, Return[ti, Module]]]];
  (* a certificate first when the field of all residues may be larger than
     that of one: trace functionals over Q(gamma) (throws, or no verdict) *)
  If[B["genus"] =!= 0 && crude > Max[degs], generalTraceCertificate[B, r, Dn, G, nrm, R, Z]];
  If[basisFirst,
    tragerNoteRoute["GeneralQBasis"];
    attempt = catchTrager[generalBasisLogPart[B, r, Dn, G, nrm, R, Z]];
    If[!tragerFailQ[attempt], Return[generalBasisExpressions[attempt[[1]], B, attempt[[2]], Y], Module]];
    If[!tragerRetryableQ[attempt] || Max[degs] === 1, Throw[attempt, "TragerFail"]]];
  orb = If[orbitFirst, $Failed, generalOrbitLogPart[B, r, Dn, G, nrm, R, Z]];
  If[orb =!= $Failed, Return[generalOrbitExpressions[B, orb, Z, Y], Module]];
  If[!traceTried && B["genus"] =!= 0 && crude > Max[degs],
    traceTried = True;
    With[{ti = generalTraceIntegralLogPart[B, r, Dn, G, nrm, R, Z, Y]}, If[ti =!= $Failed, Return[ti, Module]]]];
  If[B["genus"] === 0, throwInternal["generalGenus0DivisorNotPrincipal"]];
  If[basisFirst, Throw[attempt, "TragerFail"]];
  tragerNoteRoute["GeneralQBasis"];
  attempt = generalBasisLogPart[B, r, Dn, G, nrm, R, Z];
  generalBasisExpressions[attempt[[1]], B, attempt[[2]], Y]];

generalBasisExpressions::usage = "generalBasisExpressions[K, B, logs, Y] presents the Q-basis terms {{c_j, u_j}} of generalBasisLogPart over the residue field K. Over Q(theta) (and Q) it is tragerLogExpressions: the generator replaced by its embedding theta. Over Q(params)[t]/(mu) there is no explicit theta (residueFieldTower): the terms are averaged over the d = deg mu embeddings of K, {{1/d, RootSum[mu, Function[Sum_j c_j(#) Log[u_j(#)]]], \"RootSum\"}}. Each embedding sigma of K over Q(params) maps the identity r = Sum_j c_j du_j/u_j (r over Q(params)) to r = Sum_j sigma(c_j) d sigma(u_j)/sigma(u_j), so the mean over all of them is an antiderivative too (mu is irreducible over Q(params): K is a field).";
generalBasisExpressions[K_Association, B_Association, logs_List, Y_Symbol] := Module[{t, mu, d, terms},
  If[!(tragerParams =!= {} && K["Type"] === "Fn" && fieldExtQ[K] && K["theta"] === None &&
       !FreeQ[logs, K["t"]]),
    Return[tragerLogExpressions[K, B, logs, Y], Module]];
  t = K["t"]; mu = K["mu"]; d = Exponent[mu, t];
  (* the generator escaped the answer before this (R4-D02 probe:
     TragerIntegrateCurve[1/(x y), {y^2 - s (x^3 + 1), y}, x] read back
     t21/3 Log[...], t21^2 = 1/s, and failed generalCurveVerification) *)
  terms = Total[(#[[1]] Log[Together[afToY[B, #[[2]], Y]]]) & /@ logs];
  {{1/d, RootSum[Function[Evaluate[mu /. t -> Slot[1]]], Function[Evaluate[terms /. t -> Slot[1]]]], "RootSum"}}];

generalConstantsQ::usage = "generalConstantsQ[] is True when the general engine runs over Q(constants) in the radical engine's convention: radical (or general) constants declared, not Q(i), no parameters.";
generalConstantsQ[] := tragerAlgConstants =!= {} && !TrueQ[tragerConstantI] && tragerParams === {} && tragerBaseOverride === None;

generalOrbitLogPart::usage = "generalOrbitLogPart[B, r, Dn, G, nrm, R, Z] is the orbit construction (see the comment above): {{q, K, gamma, u}, ...}, one entry per monic irreducible factor q of R over Q, with K = Q(gamma) = Q[Z]/(q) and div(u) = n delta_gamma - kappa (z - c)_0, the term being (1/n) Sum_{q(gamma) = 0} gamma Log[u(gamma)]; checked exactly against r by traces (a nonzero residual is a NonElementary certificate: the construction is complete). $Failed when some orbit divisor is not principal.";
generalOrbitLogPart[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol] := Module[
  {F0 = baseField[], x = B["x"], m = B["m"], disc, c, facs, out, acc},
  disc = generalCurveDiscriminant[F0, B];
  c = firstOrdinaryInteger[{Dn}, x];
  facs = tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &]);
  out = Catch[
    Map[Function[q, Module[{K, gamma, Da, delta, kappa, Ik, u, BK},
      If[Exponent[q, Z] === 1,
        (* a rational residue: over Q(constants) the number field constNF[]
           (kc a remainder mod mu) rather than Q with radicals *)
        If[generalConstantsQ[], K = constNF[]; gamma = kc[K, -Coefficient[q, Z, 0]],
          K = F0; gamma = -Coefficient[q, Z, 0]],
        With[{fr = Block[{tragerAbsoluteFields = True}, kauersFieldOfRoot[q, Z]]}, K = fr["F"]; gamma = fr["gamma"]]];
      BK = generalRecordIn[K, B];
      Da = residueSupport[K, BK, nrm, Dn, gamma, Z];
      delta = residueDivisorIdeal[K, BK, G, Dn, Da, gamma,
        If[kDeg[K, kGCD[K, Da, kc[K, disc], x], x] <= 0, 1, m]];
      kappa = idealNormDegree[K, BK, delta];
      Ik = idealPower[K, BK, delta, m];
      Ik = <|"M" -> Ik["M"], "den" -> kc[K, Ik["den"] (x - c)^kappa]|>;
      u = principalGenerator[K, BK, Ik];
      tragerVerbose[1, "orbit divisor of " <> ToString[q, InputForm] <> " (general, generalOrbitLogPart)", "gamma" -> gamma, "degree kappa" -> kappa,
        "generator of m Delta(gamma) - kappa (fibre)" -> If[u === None, "none: not principal (the orbit route gives up, no certificate)", u],
        If[tragerVerboseQ[2], "ideal Delta(gamma)" -> delta, Sequence @@ {}]];
      If[u === None, Throw[$Failed, "generalOrbit"]];
      {q, K, gamma, u}]], facs],
    "generalOrbit"];
  If[out === $Failed, Return[$Failed, Module]];
  (* r - Sum_q (1/n) Tr_{K/Q}(gamma u'/u) *)
  acc = r;
  Do[
    With[{K = o[[2]], L = afScale[o[[2]], o[[3]]/m, afTimes[o[[2]], B, afD[o[[2]], B, o[[4]]],
                                    rationalElementInverse[o[[2]], B, o[[4]]]]]},
      (* the trace down to the base field: over Q(constants) from the
         absolute field K = K0(gamma) by its relative structure (relTrace);
         K0[t]/(q) with the constants literal (q free of them, fieldOfRoot)
         is already relative, and its trace is generalTraceToQ's *)
      acc = afMinus[F0, acc, Which[
        Exponent[o[[1]], Z] === 1, If[KeyExistsQ[K, "consts"], generalNFBackK[K, #] & /@ L, L],
        KeyExistsQ[K, "rel"], relTrace[K, #] & /@ L,
        True, generalTraceToQ[K, L]]]],
    {o, out}];
  If[!afZeroQ[F0, acc],
    assertHolomorphic[F0, B, acc, "generalOrbit"];
    throwNonElementary["the remainder minus the logarithmic part is a nonzero holomorphic differential"]];
  out];

generalTraceToQ::usage = "generalTraceToQ[K, L] is the coordinatewise trace from K = Q[t]/(mu) down to Q of the element L (coordinates rational functions over K): Sum_j c_j Tr(t^j), the power sums by the companion matrix.";
generalTraceToQ[K_Association, L_List] := Module[{t = K["t"], d, tr},
  d = Exponent[K["mu"], t];
  tr = With[{comp = companionMatrix[K["mu"], t]}, Table[Tr[MatrixPower[comp, j]], {j, 0, d - 1}]];
  Table[With[{nd = rcNumDen[K, L[[i]]]},
      Together[(PadRight[CoefficientList[nd[[1]], t], d] . tr)/nd[[2]]]],
    {i, Length[L]}]];

generalOrbitExpressions::usage = "generalOrbitExpressions[B, orb, Z, Y] presents the orbit terms of generalOrbitLogPart in B[\"x\"] and Y: {gamma/n, u} for a rational residue, {1/n, RootSum[q, Function[# Log[u(#)]]], \"RootSum\"} otherwise.";
generalOrbitExpressions[B_Association, orb_List, Z_Symbol, Y_Symbol] := Map[
  Function[o, With[{q = o[[1]], K = o[[2]], m = B["m"]},
    If[Exponent[q, Z] === 1,
      If[KeyExistsQ[K, "consts"],
        {generalNFBackK[K, o[[3]]]/m, generalNFBackK[K, afToY[B, o[[4]], Y]]},
        {o[[3]]/m, Together[afToY[B, o[[4]], Y]]}],
      With[{qf = q /. Z -> Slot[1],
            body = Slot[1] Log[If[KeyExistsQ[K, "rel"],
              relToZ[K, afToY[B, o[[4]], Y]] /. Z -> Slot[1],
              Together[afToY[B, o[[4]], Y]] /. K["t"] -> Slot[1]]]},
        {1/m, RootSum[Function[qf], Function[body]], "RootSum"}]]]],
  orb];

generalBasisLogPart::usage = "generalBasisLogPart[B, r, Dn, G, nrm, R, Z] is the Q-basis construction over the field of all residues: {F, {{c_j, u_j}, ...}} with r = Sum c_j du_j/u_j checked exactly (F the splitting field of R). Throws a NonElementary certificate when the residual of the complete construction is nonzero, and, in positive genus, decides torsion by reduction modulo two good primes (TorsionGeneral.m): a residue divisor of infinite order is a NonElementary certificate. A basis divisor that is the image of an earlier one under an automorphism of F takes the image of that one's generator (generalBasisAutomorphisms, generalBasisImage); a nonzero residual is then re-decided by the direct construction.";
generalBasisLogPart[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol] := Module[
  {F0 = baseField[], x = B["x"], m = B["m"], t = Unique["t"], rf, K, qb,
   deltas, logs = {}, Ij, Nj, u, disc, mds, mdsSplit = None, pw, ctx, BK, autos, done = {}, img, shortcut = False,
   das = {}, red = None, rr},
  rf = scaledResidueField[residueField[R, Z, t]];
  K = rf["F"];
  BK = generalRecordIn[K, B];
  qb = qBasis[K, rf["roots"]];
  (* each delta_alpha over D_alpha, the part of Dn under the places of value
     alpha; ramification over D_alpha only when it meets the discriminant *)
  disc = generalCurveDiscriminant[F0, B];
  deltas = Table[
    With[{Da = residueSupport[K, BK, nrm, Dn, al, Z]},
      With[{e = If[kDeg[K, kGCD[K, Da, kc[K, disc], x], x] <= 0, 1, m]},
        AppendTo[das, {Da, e}];
        residueDivisorIdeal[K, BK, G, Dn, Da, al, e]]],
    {al, rf["roots"]}];
  tragerVerbose[1, "Q-basis construction (general, generalBasisLogPart)", "residues" -> rf["roots"], "Q-basis" -> qb["basis"],
    "coordinates" -> qb["coeffs"], If[tragerVerboseQ[2], "residue divisor ideals" -> deltas, Sequence @@ {}]];
  (* the reductions mod two good primes, computed once, on demand: most
     residue divisors are principal outright (genus 0, or a principal one) *)
  mds = None;
  ctx = <|"B" -> B, "r" -> r, "Dn" -> Dn, "K" -> K, "roots" -> rf["roots"], "R" -> R, "Z" -> Z,
          "degs" -> (idealNormDegree[K, BK, #] & /@ deltas)|>;
  autos = If[Length[qb["basis"]] > 1 && !TrueQ[generalNoGaloisImages],
    generalBasisAutomorphisms[K, rf["roots"]], {}];
  Do[
    (* the image sigma(D_j0) of an earlier basis divisor D_j0: sigma(u_j0)
       generates sigma(I_j0^N) = I_j^N, with the same order N *)
    img = generalBasisImage[K, autos, done, qb["coeffs"][[All, j]]];
    If[img =!= None,
      shortcut = True;
      AppendTo[logs, {kc[K, qb["basis"][[j]]/img[[1]]], img[[2]]}];
      Continue[]];
    (* the divisor divided by the common factor its ramification carries
       (reducedResidueDivisors): 4 delta_1 - 5 delta_2 with delta_2 = 4 P is
       4 (delta_1 - 5 P), whose generator x + y is found where (x + y)^4 in
       canonical form cost 160 s (R5-B07).  A hit is a shortcut: a nonzero
       residual reruns the direct construction, which skips this *)
    If[TrueQ[tragerOption["ReducedResidueDivisors"]] && !TrueQ[generalNoGaloisImages],
      If[red === None, red = reducedResidueDivisors[K, BK, G, Dn, rf["roots"], das, deltas]];
      rr = reducedBasisGenerator[K, BK, red, qb["coeffs"][[All, j]]];
      If[rr =!= None,
        shortcut = True;
        tragerVerbose[1, "basis divisor " <> ToString[j] <> " (general, reduced by its ramification)",
          "coefficients" -> qb["coeffs"][[All, j]], "common factor g" -> rr[[1]], "generator of delta/g" -> rr[[2]]];
        AppendTo[logs, {kc[K, rr[[1]] qb["basis"][[j]]], rr[[2]]}];
        Continue[]]];
    Ij = idealUnit[BK];
    Do[If[qb["coeffs"][[i, j]] =!= 0,
         (* the accumulated product times a small factor: two generators of
            the factor (the same ideal, 12 products instead of 36) *)
         Ij = idealTimesTwoGenerator[K, BK, Ij, idealPower[K, BK, deltas[[i]], qb["coeffs"][[i, j]]]]],
       {i, Length[deltas]}];
    Nj = 1; u = principalGenerator[K, BK, Ij];
    If[B["genus"] === 0 && u === None, throwInternal["generalGenus0DivisorNotPrincipal"]];
    (* positive genus, not principal: the only possible order N from two good
       primes ([T] Ch 6 Sec 3, TorsionGeneral.m), then one exact test of N delta *)
    (* over Q(params): the order at a good specialisation (Theorem T4) *)
    If[u === None && tragerParams =!= {} && TrueQ[tragerOption["ParamGeneralTorsion"]],
      {Nj, u} = generalParamBasisTorsion[ctx, qb["coeffs"][[All, j]], K, BK, Ij];
      (* a generator lifted from specialisations is checked by the residual
         below, never read as a certificate (generalParamLifted) *)
      If[TrueQ[generalParamLifted], shortcut = True]];
    If[u === None,
      (* the primes with an inert frame first, as before the split frames:
         where there are none, the small multiples from images below were
         measured faster than the order mod p and the exact power N delta *)
      If[mds === None, mds = catchTrager[Block[{generalSplitFrameAllowed = False}, generalGoodPrimes[ctx, 2]]]];
      If[tragerFailQ[mds],
        (* no frame mod p: a curve whose monodromy has no n-cycle (the
           biquadratic sqrt(x^2 + sqrt(x^4 + 1))) never has an inert fibre.
           The small multiples are tried first (an antiderivative found so is
           verified); when they find nothing, the torsion order from split
           frames and residue fields over GF(p^f) (mdsSplit) decides *)
        If[!tragerRetryableQ[mds], Throw[mds, "TragerFail"]];
        Nj = None;
        (* the small multiples from images first (generalSmallMultipleModular):
           the least N and the generator of N delta without any ideal power
           over K.  Not a certificate: the residual below checks the result,
           and a nonzero residual reruns the construction without shortcuts.
           No N at two primes: on to the torsion order *)
        pw = If[TrueQ[generalNoGaloisImages], $Failed, generalSmallMultipleModular[K, BK, Ij, 12]];
        If[MatchQ[pw, {_Integer, _List}], Nj = pw[[1]]; u = pw[[2]]; shortcut = True];
        (* the powers Ij^N, N = 2..12, one product each (P <- P Ij) rather
           than each from scratch; the ideals, hence the generators, are the
           same (canonical Hermite form and denominator).  Skipped when the
           images showed no N <= 12 *)
        If[Nj === None && pw =!= None,
          Module[{Pw = Ij, uN, nn},
            Do[
              Pw = idealTimes[K, BK, Pw, Ij];
              uN = principalGenerator[K, BK, Pw];
              If[uN =!= None, Nj = nn; u = uN; Break[]],
              {nn, 2, 12}]]];
        If[Nj === None,
          If[mdsSplit === None,
            mdsSplit = catchTrager[Block[{generalExtensionFallback = True}, generalGoodPrimes[ctx, 2]]]];
          If[tragerFailQ[mdsSplit], Throw[mdsSplit, "TragerFail"]];
          {Nj, u} = generalBasisTorsion[ctx, mdsSplit, qb["coeffs"][[All, j]], K, BK, Ij]],
        {Nj, u} = generalBasisTorsion[ctx, mds, qb["coeffs"][[All, j]], K, BK, Ij]]];
    AppendTo[done, {qb["coeffs"][[All, j]], Nj, u}];
    tragerVerbose[1, "basis divisor " <> ToString[j] <> " (general)", "coefficients" -> qb["coeffs"][[All, j]], "order N" -> Nj, "generator of N delta" -> u];
    AppendTo[logs, {kc[K, qb["basis"][[j]]/Nj], u}],
    {j, Length[qb["basis"]]}];
  (* the residual as P (r - Sum c_j u_j'/u_j), P = Prod u_j: no element
     inverse over the residue field (15 s of 70 on a degree-6 field), and zero
     exactly when the residual is *)
  If[!afZeroQ[K, logPartResidual[K, BK, r, logs]],
    (* a certificate comes from the direct construction only *)
    If[shortcut,
      Return[Block[{generalNoGaloisImages = True}, generalBasisLogPart[B, r, Dn, G, nrm, R, Z]], Module]];
    (* the residual itself (logPartResidual is P times it): checked holomorphic *)
    assertHolomorphic[K, BK, logSumResidual[K, BK, r, logs], "generalQBasis"];
    throwNonElementary["the remainder minus the logarithmic part is a nonzero holomorphic differential"]];
  {K, logs}];

(* -------------------------------------------------------------------------- *)
(* Residue divisors reduced by their ramification (R5-B07).                   *)
(* delta_alpha = <Da> + J^e, J = <Da, G - alpha Dn'>, counts each place with   *)
(* its ramification index (the value G/Dn' there is the residue over e_P).    *)
(* If J^k = delta_alpha as ideals then div(delta_alpha) = k div(J) exactly.   *)
(* For a Q-basis divisor D = Sum_i c_i delta_i = Sum_i (c_i k_i) div(J_i),     *)
(* g = gcd_i(c_i k_i) and D' = Sum_i (c_i k_i / g) div(J_i): if u generates   *)
(* D' then u^g generates D, and b log(u^g) = (g b) log u.  D' not principal   *)
(* says nothing (D = g D' may be), so the caller's construction runs then.    *)
(* -------------------------------------------------------------------------- *)

tragerOption["ReducedResidueDivisors"] = True;

reducedResidueDivisors::usage = "reducedResidueDivisors[K, B, G, Dn, roots, das, deltas] is the list of {k_i, J_i}: J_i = <Da_i, G - alpha_i Dn'> (residueDivisorIdeal with e = 1) and k_i the k <= e_i with J_i^k equal to delta_i as ideals (the only candidate is deg delta_i / deg J_i, idealNormDegree), so that div(delta_i) = k_i div(J_i); {1, delta_i} when e_i = 1 or no such k (das the {Da_i, e_i} of the deltas).";
reducedResidueDivisors[K_Association, B_Association, G_List, Dn_, roots_List, das_List, deltas_List] :=
  Table[
    With[{Da = das[[i, 1]], e = das[[i, 2]]},
      If[e <= 1, {1, deltas[[i]]},
        Module[{J = residueDivisorIdeal[K, B, G, Dn, Da, roots[[i]], 1], k},
          (* J^k = delta forces k deg J = deg delta: the only candidate, one
             power and one comparison (every k from e down cost 53 s over a
             degree-9 residue field when none held, R5-B05) *)
          k = With[{dJ = idealNormDegree[K, B, J], dd = idealNormDegree[K, B, deltas[[i]]]},
            If[IntegerQ[dJ] && IntegerQ[dd] && dJ > 0 && Divisible[dd, dJ], dd/dJ, 1]];
          If[IntegerQ[k] && 1 < k <= e && idealEqualQ[K, B, idealPower[K, B, J, k], deltas[[i]]],
            {k, J}, {1, deltas[[i]]}]]]],
    {i, Length[deltas]}];

reducedBasisGenerator::usage = "reducedBasisGenerator[K, B, red, c] is {g, u} for the Q-basis divisor Sum_i c_i delta_i, red = reducedResidueDivisors: g = gcd_i(c_i k_i) > 1 and u a generator of Sum_i (c_i k_i / g) div(J_i), so that u^g generates the divisor; None when g = 1 or that divisor is not principal.";
reducedBasisGenerator[K_Association, B_Association, red_List, c_List] := Module[{w, g, I},
  w = Table[c[[i]] red[[i, 1]], {i, Length[c]}];
  If[!AllTrue[w, IntegerQ], Return[None, Module]];
  g = GCD @@ DeleteCases[w, 0];
  If[!IntegerQ[g] || g <= 1, Return[None, Module]];
  I = idealUnit[B];
  Do[If[w[[i]] =!= 0, I = idealTimesTwoGenerator[K, B, I, idealPower[K, B, red[[i, 2]], w[[i]]/g]]], {i, Length[w]}];
  With[{u = principalGenerator[K, B, I]}, If[u === None, None, {g, u}]]];

generalBasisTorsion::usage = "generalBasisTorsion[ctx, mds, c, K, BK, Ij] is {N, u} for the Q-basis divisor Sum_i c_i delta_i with ideal Ij over K: N its only possible order from the reductions mds ([T] Ch 6 Sec 3, generalTorsionOrder, screened at a further prime), u a generator of N delta. A NonElementary certificate when the orders disagree or N delta is not principal.";
generalBasisTorsion[ctx_Association, mds_List, c_List, K_Association, BK_Association, Ij_Association] := Module[{Nj, u},
  Nj = generalTorsionOrder[ctx, mds, c];
  generalTorsionScreen[ctx, mds, c, Nj];
  (* N = 1: Ij itself was found not principal by the caller *)
  u = If[Nj > 1, principalGenerator[K, BK, idealPower[K, BK, Ij, Nj]], None];
  If[u === None,
    throwNonElementary["residue divisor of infinite order: N delta is not principal for the only possible order N",
      <|"N" -> Nj, "Primes" -> (#["p"] & /@ mds)|>]];
  {Nj, u}];

(* -------------------------------------------------------------------------- *)
(* Torsion of a Q-basis divisor over Q(params) on a general curve            *)
(* (TRAGER_PARAMETERS section 21, Theorem T4).  The orders modulo primes of   *)
(* TorsionGeneral.m do not take parameters.  At a good specialisation p0 the  *)
(* record, the remainder, the residue field and the residues are rebuilt over *)
(* Q (or a number field), and the order N0 of the divisor there is read by    *)
(* the two-prime rule.  By Theorem G's conditions (G1)-(G3), the residue      *)
(* field condition (K's minimal polynomial stays irreducible of its degree)   *)
(* and distinct residues, the residue divisor D specialises to D0, and the    *)
(* specialisation of the smooth family is injective on torsion: D of order N  *)
(* gives D0 of order exactly N.  So                                           *)
(*   - D0 of infinite order (a NonElementary at p0) => D of infinite order;   *)
(*   - otherwise N0 is the only possible order of D, and N0 D is tested for   *)
(*     principality over Q(params) exactly: not principal => infinite order.  *)
(* tragerOption["ParamGeneralTorsion"] -> False restores the former Internal  *)
(* error (reduction modulo p of a parameter).                                 *)
(* -------------------------------------------------------------------------- *)

tragerOption["ParamGeneralTorsion"] = True;

generalParamBasisTorsion::usage = "generalParamBasisTorsion[ctx, c, K, BK, Ij] is {N, u} over Q(params) for the Q-basis divisor Sum_i c_i delta_i (ideal Ij over the residue field K over Q(params), ctx as in generalBasisLogPart): N0, its order at the first good specialisation of the parameters (Theorem T4, TRAGER_PARAMETERS section 21), then u a generator of N0 delta over Q(params). A NonElementary certificate when the order at the specialisation is infinite or N0 delta is not principal; a Decline when no specialisation is good.";
generalParamBasisTorsion[ctx_Association, c_List, K_Association, BK_Association, Ij_Association] := Module[
  {B = ctx["B"], Yv, Yexpr, R = ctx["R"], Z = ctx["Z"], degsR, try = 0, s, res, N0, u},
  Yv = B["y"];
  Yexpr = Together[afToY[B, ctx["r"], Yv]];
  degsR = Sort[Exponent[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &])];
  generalParamLifted = False;
  While[try < tragerOption["SpecializationTries"],
    generalPointWhy = "unusable: a failure on the specialised data";
    try++;
    s = paramSpecializationPoint[tragerParams, 71 try + 29];
    res = catchTrager[Catch[Block[{tragerParams = {}, generalBaseMemo = <||>},
      Module[{ctx0 = generalParamPointCtx[ctx, K, s, degsR, Yexpr], mds0, n0},
        If[ctx0 === None, Throw[None, "gpt4"]];
        mds0 = catchTrager[generalGoodPrimes[ctx0, 2]];
        If[tragerFailQ[mds0], generalPointWhy = "no good primes at the point"; Throw[None, "gpt4"]];
        n0 = generalTorsionOrder[ctx0, mds0, c];
        generalTorsionScreen[ctx0, mds0, c, n0];
        n0]], "gpt4"]];
    paramPointNote["torsion order (generalParamBasisTorsion)", s,
      Which[IntegerQ[res], "good: order " <> ToString[res], tragerFailQ[res] && res[[1]] === "NonElementary", "good: certificate",
        True, generalPointWhy]];
    Which[
      tragerFailQ[res] && res[[1]] === "NonElementary",
        throwNonElementary["at the good specialisation " <> ToString[s, InputForm] <> " of the parameters: " <> res[[2]], certificateRelayInfo[res, res[[3]]]],
      IntegerQ[res], N0 = res; Break[],
      (* a degenerate point the checks did not see only makes it unusable *)
      True, Null]];
  If[!IntegerQ[N0], throwDecline["no good specialisation of the parameters for the torsion order of a residue divisor"]];
  (* the generator of N0 delta lifted from the specialisations (one parameter):
     the caller verifies it exactly (the residual of the log part) and runs
     the exact route below when it fails (generalParamLifted) *)
  If[N0 > 1 && !TrueQ[generalNoGaloisImages] && TrueQ[tragerOption["ParamGeneratorLift"]],
    u = generalParamLiftGenerator[ctx, c, K, BK, N0, degsR, Yexpr];
    If[u =!= $Failed, generalParamLifted = True; Return[{N0, u}, Module]]];
  (* N0 = 1: Ij itself was found not principal by the caller *)
  u = If[N0 > 1, principalGenerator[K, BK, idealPower[K, BK, Ij, N0]], None];
  If[u === None,
    throwNonElementary["residue divisor of infinite order over Q(parameters): N delta is not principal for the only possible order N (read at a good specialisation)",
      <|"N" -> N0, "Specialization" -> s|>]];
  {N0, u}];

generalParamPointCtx::usage = "generalParamPointCtx[ctx, K, s, degsR, Yexpr] is the residue-divisor context ctx of generalBasisLogPart over Q(params) specialised at the point s (rules for the parameters), built from scratch over Q -- the record B0, the remainder r0, Dn0, G0, the residue norm nrm0 and polynomial R0, the residue field K0 = paramSpecializedField[K, s] and the residues -- when s is a good point: (G1) the record has the genus of B and dimL1 = 1, (G2) Dn keeps its degree and stays squarefree, (G3) R keeps its degree and factor degrees degsR, the residues stay distinct and nonzero. None otherwise. Called with tragerParams = {}.";
generalParamPointCtx[ctx_Association, K_Association, s_List, degsR_List, Yexpr_] := Catch[Module[
  {B = ctx["B"], z, Yv, R = ctx["R"], Z = ctx["Z"], Dn = ctx["Dn"], g0, B0, rExpr, r0, Dn0, Dns, G0, nrm0, R0, Rs, K0, roots0},
  z = B["x"]; Yv = B["y"];
  g0 = paramSpecializeValue[B["g"], s];
  rExpr = paramSpecializeValue[Yexpr, s];
  Rs = paramSpecializeValue[R, s];
  Dns = paramSpecializeValue[Dn, s];
  If[MemberQ[{g0, rExpr, Rs, Dns}, $Failed], Throw[gpNone["a value has a pole at the point"], "gppc"]];
  (* (G2) *)
  If[Exponent[Dns, z] =!= Exponent[Dn, z] || Exponent[PolynomialGCD[Dns, D[Dns, z]], z] > 0, Throw[gpNone["(G2) the denominator Dn changes degree or is not squarefree"], "gppc"]];
  (* the residue field and the residues: K's minimal polynomial stays
     irreducible of its degree, the residues stay distinct and nonzero *)
  K0 = paramSpecializedField[K, s];
  If[K0 === $Failed, Throw[gpNone["the residue field changes"], "gppc"]];
  roots0 = Module[{v = paramSpecializeValue[#, s]}, If[v === $Failed, Throw[gpNone["a residue has a pole at the point"], "gppc"], kc[K0, v]]] & /@ ctx["roots"];
  If[MemberQ[roots0, 0] || !DuplicateFreeQ[roots0], Throw[gpNone["two residues meet or one vanishes"], "gppc"]];
  B0 = generalCurve[Expand[Numerator[Together[g0]]], Yv, z, B["kinf"], fieldQ[]];
  (* (G1) *)
  If[B0["genus"] =!= B["genus"] || B0["dimL1"] =!= 1, Throw[gpNone["(G1) the genus or the constant field changes"], "gppc"]];
  r0 = elementFromExpr[fieldQ[], B0, rExpr, Yv];
  Dn0 = commonDenominator[r0, z];
  If[Exponent[Dn0, z] =!= Exponent[Dn, z], Throw[gpNone["(G2) the remainder's denominator changes degree"], "gppc"]];
  G0 = Expand[Together[# Dn0]] & /@ r0;
  nrm0 = generalResidueNorm[fieldQ[], B0, G0, Dn0, Z];
  R0 = residueFromNorm[B0, nrm0, Dn0, Z];
  (* (G3) *)
  If[R0 === 1 || Expand[R0 - tragerMonic[Together[Rs], Z]] =!= 0 ||
     Sort[Exponent[#, Z] & /@ (First /@ Select[FactorList[R0], !FreeQ[#[[1]], Z] &])] =!= degsR,
    Throw[gpNone["(G3) the residue polynomial changes"], "gppc"]];
  (* the reductions modulo primes also require each residue divisor to
     keep its generic degree (ctx["degs"], generalModPData) *)
  <|"B" -> B0, "r" -> r0, "Dn" -> Dn0, "K" -> K0, "roots" -> roots0, "R" -> R0, "Z" -> Z,
    "degs" -> ctx["degs"], "G" -> G0, "nrm" -> nrm0|>], "gppc"];

(* -------------------------------------------------------------------------- *)
(* The generator of N0 delta over Q(a) lifted from specialisations           *)
(* (TRAGER_ADVERSARIAL_R3 D06).  Over Q(params) the ideal I^N0 is formed by    *)
(* Hermite forms over Q(a)[z], whose entries grow in degree in a with N0      *)
(* (the order-5 Kubert divisor on a plane cubic, t = a: I^4 has entries of    *)
(* degree ~30 in a, and idealPower did not finish in 400 s), although the     *)
(* generator u it yields -- the Miller function -- is small.  Over Q each    *)
(* specialisation a = v is fast (native kernels), and u is unique up to a    *)
(* constant: normalised (the numerator of u as an expression in z and Y,    *)
(* leading coefficient 1 in the lexicographic order Y > z > t), u(v) is the *)
(* specialisation of the normalised generic u at every good point but        *)
(* finitely many.  Each coefficient is reconstructed as a rational function *)
(* of a (interpolation and the extended Euclidean algorithm, on the fewest   *)
(* points that reproduce all the others, two of them at least).  Nothing    *)
(* here is a certificate: the caller verifies the log part exactly (its     *)
(* residual) and reruns the exact construction when it fails.                *)
(* tragerOption["ParamGeneratorLift"] -> False skips it.                     *)
(* -------------------------------------------------------------------------- *)
tragerOption["ParamGeneratorLift"] = True;
generalParamLifted::usage = "generalParamLifted is True when generalParamBasisTorsion returned a generator lifted from specialisations (generalParamLiftGenerator), not one formed exactly: the caller must verify the log part and may not read a nonzero residual as a certificate.";
generalParamLifted = False;

generalParamLiftGenerator::usage = "generalParamLiftGenerator[ctx, c, K, BK, N0, degsR, Yexpr] is the generator of N0 delta (delta = Sum_i c_i delta_i, the residue divisors of ctx over K, one parameter) as coordinates on BK, its coefficients reconstructed from its normalised specialisations at good points (see above), or $Failed. Unverified.";
generalParamLiftGenerator[ctx_Association, c_List, K_Association, BK_Association, N0_Integer, degsR_List, Yexpr_] := Module[
  {p, Yv = ctx["B"]["y"], z = ctx["B"]["x"], Z = ctx["Z"], tsym, pts = {}, vals = {}, k = 0, target = 8, sig, keep, monos,
   rec, num, den, u, tries = 0},
  If[Length[tragerParams] =!= 1, Return[$Failed, Module]];
  p = First[tragerParams];
  tsym = If[fieldExtQ[K], K["t"], Unique["tlift"]];
  While[target <= 64,
    While[Length[pts] < target + 2 && tries < 4 (target + 2) + 16,
      tries++; k++;
      With[{v = (-1)^(k + 1) (6 + k)},
        With[{e = generalParamGeneratorAt[ctx, c, K, N0, {p -> v}, degsR, Yexpr, tsym]},
          If[AssociationQ[e], AppendTo[pts, v]; AppendTo[vals, e]]]]];
    If[Length[pts] < 4, Return[$Failed, Module]];
    (* the monomial support of the most frequent shape: a bad point loses terms *)
    sig = Commonest[Sort[Keys[#]] & /@ vals, 1][[1]];
    keep = Flatten[Position[Sort[Keys[#]] & /@ vals, sig, {1}, Heads -> False]];
    rec = Catch[Association[Table[mono -> With[{r = paramRatRecon[pts[[keep]], Lookup[vals[[#]], Key[mono]] & /@ keep, p]},
        If[r === $Failed, Throw[$Failed, "plift"], r]], {mono, sig}]], "plift"];
    If[AssociationQ[rec],
      num = Total[KeyValueMap[If[#1[[1]] === "N", #2 Times @@ ({Yv, z, tsym}^#1[[2]]), 0] &, rec]];
      den = Total[KeyValueMap[If[#1[[1]] === "D", #2 Times @@ ({Yv, z, tsym}^#1[[2]]), 0] &, rec]];
      If[den =!= 0,
        u = Quiet[Check[elementFromExpr[K, BK, Together[num/den] /. (If[fieldExtQ[K], {}, {tsym -> 1}]), Yv], $Failed]];
        If[ListQ[u] && FreeQ[u, $Failed | ComplexInfinity | Indeterminate], Return[u, Module]]]];
    target *= 2];
  $Failed];

generalParamGeneratorAt::usage = "generalParamGeneratorAt[ctx, c, K, N0, s, degsR, Yexpr, tsym] is the normalised generator of N0 delta at the good point s (an association {\"N\" | \"D\", exponents of {Y, z, t}} -> coefficient of the numerator and denominator of u as an expression), computed over Q(theta) with the native kernels, or None when s is not good or N0 delta is not principal there.";
generalParamGeneratorAt[ctx_Association, c_List, K_Association, N0_Integer, s_List, degsR_List, Yexpr_, tsym_Symbol] :=
  Quiet[catchTrager[Block[{tragerParams = {}, generalBaseMemo = <||>},
    Module[{ctx0 = generalParamPointCtx[ctx, K, s, degsR, Yexpr], K0, B0, BK0, Yv, z, Z, m, disc0, deltas0, Ij0, u0, e0, t0, num, den, cr, lc},
      If[ctx0 === None, Return[None, Module]];
      K0 = ctx0["K"]; B0 = ctx0["B"]; BK0 = generalRecordIn[K0, B0];
      Yv = B0["y"]; z = B0["x"]; Z = ctx0["Z"]; m = B0["m"];
      disc0 = generalCurveDiscriminant[fieldQ[], B0];
      deltas0 = Table[
        With[{Da = residueSupport[K0, BK0, ctx0["nrm"], ctx0["Dn"], al, Z]},
          residueDivisorIdeal[K0, BK0, ctx0["G"], ctx0["Dn"], Da, al,
            If[kDeg[K0, kGCD[K0, Da, kc[K0, disc0], z], z] <= 0, 1, m]]],
        {al, ctx0["roots"]}];
      If[(idealNormDegree[K0, BK0, #] & /@ deltas0) =!= ctx["degs"], Return[None, Module]];
      Ij0 = idealUnit[BK0];
      Do[If[c[[i]] =!= 0, Ij0 = idealTimesTwoGenerator[K0, BK0, Ij0, idealPower[K0, BK0, deltas0[[i]], c[[i]]]]], {i, Length[deltas0]}];
      u0 = principalGenerator[K0, BK0, idealPower[K0, BK0, Ij0, N0]];
      If[u0 === None, Return[None, Module]];
      e0 = afToY[BK0, u0, Yv];
      If[fieldExtQ[K0], e0 = e0 /. K0["t"] -> tsym];
      t0 = Together[e0];
      num = Expand[Numerator[t0]]; den = Expand[Denominator[t0]];
      cr = CoefficientRules[num, {Yv, z, tsym}, "Lexicographic"];
      If[cr === {}, Return[None, Module]];
      lc = cr[[1, 2]];
      Association[Join[
        ({"N", #[[1]]} -> #[[2]]/lc) & /@ cr,
        ({"D", #[[1]]} -> #[[2]]/lc) & /@ CoefficientRules[den, {Yv, z, tsym}, "Lexicographic"]]]]]]];

paramRatRecon::usage = "paramRatRecon[xs, ys, p] is a rational function R of p with R(xs_i) = ys_i at every point, of the least size found: interpolation on the first n points and the extended Euclidean algorithm (degrees ((n - 1)/2, n - 1 - (n - 1)/2)), n growing, accepted when it reproduces ALL the points (two beyond the n at least); $Failed when none does.";
paramRatRecon[xs_List, ys_List, p_Symbol] := Module[{n = Length[xs], nt = 1, r},
  If[n === 0, Return[$Failed, Module]];
  If[Equal @@ ys, Return[First[ys], Module]];
  While[nt <= n - 2,
    r = paramRatReconN[xs, ys, p, nt];
    If[r =!= $Failed, Return[r, Module]];
    nt = If[nt < 4, nt + 1, Min[nt + Quotient[nt, 2], If[nt === n - 2, n - 1, n - 2]]]];
  $Failed];
paramRatReconN::usage = "paramRatReconN[xs, ys, p, n] is the rational reconstruction of paramRatRecon on the first n points, checked at all of them, or $Failed.";
paramRatReconN[xs_List, ys_List, p_Symbol, nt_Integer] := Module[{V, M, k = Quotient[nt - 1, 2], r0, r1, w0, w1, q, rm, R},
  V = Expand[InterpolatingPolynomial[Transpose[{Take[xs, nt], Take[ys, nt]}], p]];
  M = Expand[Times @@ (p - Take[xs, nt])];
  r0 = M; r1 = V; w0 = 0; w1 = 1;
  While[r1 =!= 0 && Exponent[r1, p] > k,
    {q, rm} = PolynomialQuotientRemainder[r0, r1, p];
    {r0, r1} = {r1, Expand[rm]}; {w0, w1} = {w1, Expand[w0 - q w1]}];
  If[w1 === 0 || Exponent[w1, p] > nt - 1 - k, Return[$Failed, Module]];
  R = Together[r1/w1];
  If[AllTrue[Range[Length[xs]], With[{d = Denominator[R] /. p -> xs[[#]]}, d =!= 0 && (R /. p -> xs[[#]]) === ys[[#]]] &], R, $Failed]];

generalSmallMultipleModular::usage = "generalSmallMultipleModular[K, B, I, Nmax] is {N, u}: the least N in 2..Nmax for which the divisor of the ideal I (Hermite form, over the number field K or Q) times N is principal, and its generator u (coordinates), the row of the weak Popov form of the Hermite form of I^N that is regular at infinity -- all read from images modulo primes (FLINT`PolynomialPowerPrincipalRow), so that no ideal power over K is formed. NOT certified: the caller verifies what it builds from u. None when two primes show no such N; $Failed when the kernel declines or tragerOption[\"ModularSmallMultiples\"] is False. The element is the one the exact route (idealTimes, principalGenerator) finds when the primes are good: the chain ideal -> Hermite form -> weak Popov form -> row commutes with reduction at all but finitely many primes.";
generalSmallMultipleModular[K_Association, B_Association, I_Association, Nmax_Integer] := Module[{pr},
  If[!TrueQ[tragerOption["ModularSmallMultiples"]] || !nativeQ[K] || !MemberQ[{"Q", "NF"}, K["Type"]] ||
     !VectorQ[B["delta"], IntegerQ], Return[$Failed, Module]];
  pr = FLINT`PolynomialPowerPrincipalRow[I["M"], B["x"], {2, Nmax}, B["delta"], I["den"], productsTable[B],
    Sequence @@ nativeOpts[K]];
  Which[
    pr === None, None,
    MatchQ[pr, {_Integer, _List}],
      {pr[[1]], With[{dN = kc[K, I["den"]^pr[[1]]]}, rc[K, #/dN] & /@ pr[[2]]]},
    True, $Failed]];

generalBasisAutomorphisms::usage = "generalBasisAutomorphisms[K, roots] is {{s, perm}, ...}: for each automorphism sigma != id of the residue field K = Q(t) (sigma(t) = s, a root of K[\"mu\"] in K, from factorOverField) under which the residues are permuted, the permutation with sigma(roots[[i]]) = roots[[perm[[i]]]]. {} over a field other than a simple number field.";
generalBasisAutomorphisms[K_Association, roots_List] := Module[{t, z = Unique["z"], lins, out = {}},
  If[K["Type"] =!= "NF" || KeyExistsQ[K, "I"] || KeyExistsQ[K, "consts"] || KeyExistsQ[K, "rel"], Return[{}, Module]];
  t = K["t"];
  lins = Select[factorOverField[K, K["mu"] /. t -> z, z], Exponent[#, z] === 1 &];
  Do[
    With[{s = kc[K, -Coefficient[l, z, 0]/Coefficient[l, z, 1]]},
      If[s =!= t,
        With[{perm = Table[FirstPosition[roots, kc[K, rt /. t -> s], None, {1}], {rt, roots}]},
          If[FreeQ[perm, None], AppendTo[out, {s, First /@ perm}]]]]],
    {l, lins}];
  out];

generalBasisImage::usage = "generalBasisImage[K, autos, done, c] is {N, sigma(u)} when the basis divisor Sum_i c_i delta_i equals sigma(Sum_i c0_i delta_i) for an automorphism {s, perm} in autos and an entry {c0, N, u} of done (N the order of Sum_i c0_i delta_i and N Sum_i c0_i delta_i = div u): sigma(delta_alpha) = delta_sigma(alpha), the residue divisors being built from alpha by field operations, so the condition is c[[perm]] = c0, and sigma(u) (t -> s in u's coordinates) generates the image. None otherwise.";
generalBasisImage[K_Association, autos_List, done_List, c_List] := Module[{t = K["t"]},
  Do[
    Do[
      If[c[[a[[2]]]] === d[[1]],
        Return[{d[[2]], Map[rc[K, # /. t -> a[[1]]] &, d[[3]]]}, Module]],
      {a, autos}],
    {d, done}];
  None];

integrateGeneralCurve::usage = "integrateGeneralCurve[f, Fxy, y, x, method] integrates f(x, y) dx on the curve Fxy(x, y) = 0 (Fxy over Q, irreducible, of degree n >= 2 in y; f a rational function of x and y) by Trager's algorithm on the general curve. method is \"Trager\". It returns <|\"Algebraic\" -> v, \"Logs\" -> {{coef, arg}, ...}|>, the integral v + Sum coef Log[arg] as expressions in x and y, or throws NonElementary / Decline / Unimplemented / Internal failures.";
integrateGeneralCurve[f_, Fxy0_, y_Symbol, x_Symbol, method_String] := Module[
  {K0 = None, base, B, v, r, logs, back, Y = Unique["Y"], Yv, z, a, k, lc},
  If[method === "Groebner",
    throwDecline["Groebner: no one-point model (a general plane curve)", <|"gbReason" -> "NoOnePointModel"|>]];
  If[!MemberQ[{"Trager", "Kauers"}, method], throwDecline["unknown method " <> method]];
  (* a constant field Q(c_1, ...) of radical constants: the base stages over
     constNF[] as a number field (see generalNFRun) *)
  If[baseField[]["Type"] === "Q" && tragerAlgConstants =!= {} && !TrueQ[tragerConstantI] &&
     !FreeQ[{f, Fxy0}, (_Power | _Root)?tragerConstAtomQ],
    K0 = constNF[]];
  (* Q(i) (with radicals or not) as the base: the component of a curve over Q
     that splits over Q(i) or Q(Sqrt[-3]) (generalConstantField's "ci"); the
     field layer writes I in K0's generator through fieldSubI *)
  If[K0 === None && baseField[]["Type"] === "Q" && TrueQ[tragerConstantI] &&
     TrueQ[tragerOption["GaussianConstantField"]] &&
     (!FreeQ[Fxy0, _Complex] || !FreeQ[{f, Fxy0}, (_Power | _Root)?tragerConstAtomQ] && tragerAlgConstants =!= {}),
    K0 = constNF[]];
  base = If[K0 === None,
    generalBaseStage[f, Expand[Fxy0], y, x],
    With[{fk = Together[fieldSubI[K0, f]], Fk = kc[K0, Fxy0]},
      Block[{tragerBaseOverride = K0}, generalBaseStage[fk, Fk, y, x]]]];
  {B, v, r, a, k, lc, Yv, z} = base;
  If[K0 =!= None,
    B = generalNFRecordBack[K0, B];
    v = generalNFBackK[K0, #] & /@ v; r = generalNFBackK[K0, #] & /@ r;
    lc = generalNFBackK[K0, lc]];
  (* constants taken as parameters (tragerConstantsAsParameters' second run):
     the certificate at s = theta, read at a good point (p0, theta) over the
     number field Q(theta) (Theorem GC', ConstPoint.m), before the generic
     certificates, which prove nothing at s = theta *)
  If[K0 === None && generalConstPointActiveQ[B], generalConstPointCertificate[B, v, r]];
  logs = {};
  (* the record's variables back to the integrand's, for the good-prime
     record (goodPrimePublicRecord) *)
  Block[{generalRecordBack = {z -> 1/(x - a), Yv -> (x - a)^(-k) lc y}},
  If[!afZeroQ[baseField[], r], logs = If[method === "Kauers",
    (* the heuristic runs within tragerOption["KauersBudget"] CPU seconds and
       Trager's construction takes the component when it declines or runs out
       of time, as kauersOrTragerLogPart does on radical curves: its Groebner
       bases over Q(params) can be out of reach (the first basis of
       D[Log[x + y]] on (y^2 - a)^2 = x^3 + 1 did not finish in 100 s, where
       Trager's construction takes 2.9 s).  Over Q as well
       (tragerOption["GeneralKauersFallback"]): on the genus-3 curve of
       D[Log[x + Sqrt[x + 2 Sqrt[x^3 + 1]]]] (book SI II, E2) the heuristic
       found no principal power after 73 s and the method declined, where
       Trager's construction answers in 1 s (R6-C03).  Both are verified
       exactly *)
    If[If[tragerParams =!= {}, TrueQ[tragerOption["ParamGeneralKauersFallback"]],
                               TrueQ[tragerOption["GeneralKauersFallback"]]],
      With[{kl = catchTrager[Internal`CPUTimeConstrained[
                   generalKauersLogPart[B, r, Y, <|"F" -> Expand[Fxy0], "x" -> x, "y" -> y, "a" -> a, "k" -> k, "lc" -> lc|>],
                   tragerOption["KauersBudget"],
                   tragerFail["Decline", "Kauers' heuristic: past tragerOption[\"KauersBudget\"]", <||>]]]},
        Which[
          !tragerFailQ[kl], If[tragerParams =!= {}, tragerNoteRoute["ParamGeneralKauers"]]; kl,
          tragerRetryableQ[kl],
            tragerVerbose[1, "Kauers' heuristic gave no answer on the general curve: Trager's construction", "reason" -> kl[[2]]];
            generalLogPart[B, r, Y],
          True, Throw[kl, "TragerFail"]]],
      generalKauersLogPart[B, r, Y, <|"F" -> Expand[Fxy0], "x" -> x, "y" -> y, "a" -> a, "k" -> k, "lc" -> lc|>]],
    generalLogPart[B, r, Y]]]];
  tragerVerbose[1, "log part (general)", If[logs === {}, "none (the remainder is zero)", "terms" -> logs]];
  (* back: Yv = z^k yh = z^k lc(x) y, z = 1/(x - a) *)
  back = {Y -> (x - a)^(-k) lc y, z -> 1/(x - a)};
  <|"Algebraic" -> Together[afToY[B, v, Yv] /. Yv -> Y /. back],
    "Logs" -> (If[Length[#] === 3,
        {#[[1]], tidyRootSum[#[[2]] /. back, Together], "RootSum"},
        {#[[1]], Together[#[[2]] /. back]}] & /@ logs)|>];

generalBaseStage::usage = "generalBaseStage[f, Fxy, y, x] is the first half of integrateGeneralCurve over baseField[]: the monic model, the shift x = a + 1/z, the record, the integrand on it and its Hermite reduction. It returns {B, v, r, a, k, lc, Yv, z} (v the algebraic part, r the remainder, regular at infinity) or throws a NonElementary certificate (a pole at infinity) or an Unimplemented decline (not absolutely irreducible).";
(* -------------------------------------------------------------------------- *)
(* The constant field K0 of a curve that is not absolutely irreducible        *)
(* ([T] Ch 3).  F(x, y) irreducible over Q can split over a number field:    *)
(* y^4 - 2 (x^3 + 1)^2 = (y^2 - Sqrt[2](x^3 + 1)) (y^2 + Sqrt[2](x^3 + 1)).   *)
(* Its function field Q(x)[y]/(F) then contains constants beyond Q: L(0) has *)
(* dimension d = [K0 : Q] = dimL1 > 1 (the record's basis elements with        *)
(* delta_i = 0).  A non-rational one, gamma = w_1, is a primitive element of  *)
(* K0 when its minimal polynomial mu (the squarefree part of the characteristic *)
(* polynomial of multiplication by w_1, constant) has degree d.  Over K0 =    *)
(* Q(c), c the root of mu that gamma takes on a chosen branch, F has the      *)
(* factor F1 through that branch, absolutely irreducible, and the function    *)
(* field is K0(x)[y]/(F1): the engine runs on F1 with c a declared constant.  *)
(* An antiderivative A(x, y, c) holds on F1; substituting c -> gamma(x, y)    *)
(* gives one over Q, valid on every component (on sigma(F1) the function      *)
(* gamma takes the value sigma(c)), which the caller checks modulo F exactly. *)
(* A certificate on F1 is one for F: the same function field.                  *)
(* -------------------------------------------------------------------------- *)

generalConstantField::usage = "generalConstantField[Fxy, y, x] is <|\"c\" -> c, \"gens\" -> gens, \"general\" -> g, \"F1\" -> F1, \"gamma\" -> gamma(x, y)|> for a curve Fxy = 0 over Q that is irreducible but not absolutely irreducible ([T] Ch 3, see above): c an explicit algebraic number generating the constant field K0 (a radical when ToRadicals gives one, else the Root object), gens the constants to declare (tragerAlgConstants) with g the tragerGeneralConstants flag they need, F1 the factor of Fxy over K0 through the branch where the function gamma (a rational function of x and y) takes the value c. None when the construction does not apply (no non-rational constant of full degree, no matching factor).";
generalConstantField[Fxy_, y_Symbol, x_Symbol] := generalConstantField[Fxy, y, x, False];
generalConstantField[Fxy_, y_Symbol, x_Symbol, all_] := generalConstantField[Fxy, y, x, all, 0];
(* f: the integrand.  Its declared constants are part of the base field K as
   much as the curve's own: the record that raised the ConstantField signal
   (integrateGeneralCurve) ran over constNF[] when they are in f or the curve,
   and K0 must contain K -- built from the curve alone it lost them and the
   residue fields met Sqrt[2] outside (internal ConstantOutsideResidueField,
   R6-B01: Sqrt[2] x^2/y on y^4 + (x^3 + 1)^2, irreducible over Q(Sqrt[2]),
   split over Q(Sqrt[2], i)) *)
generalConstantField[Fxy_, y_Symbol, x_Symbol, all_, f_] := Module[
  {F = fieldQ[], n = Exponent[Fxy, y], lc, Fm, yh = Unique["yh"], k, a, z = Unique["z"], Yv = Unique["Yv"], g, B, d, T = Unique["T"],
   cands, gam, mu, muQQ, gexpr, x0, y0s, c, F1s, F1, cr, gens, gen, record, roots, recs, own, back},
  (* the curve's own constants (R4-D02: y^4 - 3 Sqrt[2] (x^3 + 1)^2 is
     irreducible over Q(Sqrt[2]) and splits over Q(Sqrt[3 Sqrt[2]])): the
     record over K = constNF[], the characteristic polynomials factored over
     K, the components' field K(c) with K's generators kept *)
  own = If[(tragerAlgConstants =!= {} || TrueQ[tragerConstantI]) &&
      (!FreeQ[{f, Fxy}, (_Power | _Root)?tragerConstAtomQ] || !FreeQ[{f, Fxy}, _Complex]), tragerExtension[], {}];
  If[own =!= {}, F = constNF[]];
  back[e_] := If[own === {}, e, constFieldReadback[F, e]];
  lc = Coefficient[Fxy, y, n];
  Fm = Expand[Together[lc^(n - 1) (Fxy /. y -> yh/lc)]];
  k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[Fm, yh, j], x]/(n - j)], {j, 0, n - 1}]]];
  a = generalShiftPoint[Fxy, y, x, 1];
  g = Expand[Together[z^(n k) (Fm /. {x -> a + 1/z, yh -> Yv/z^k})]];
  B = If[own === {}, generalCurve[g, Yv, z, k, F],
    Block[{tragerBaseOverride = F}, generalCurve[kc[F, fieldSubI[F, g]], Yv, z, k, F]]];
  d = B["dimL1"];
  If[d <= 1, Return[None, Module]];
  (* the constants: basis elements with delta = 0 (w_0 = 1 among them, or a
     constant multiple); a combination of degree d *)
  cands = Select[Range[0, B["m"] - 1], B["delta"][[# + 1]] === 0 &];
  (* a primitive element of K0 = L(0) among the basis elements, then the
     combinations theta_k = Sum_j k^j w_j (w_j the r non-unit elements with
     delta = 0): for two embeddings sigma != tau of K0, Sum_j k^j (sigma -
     tau)(w_j) is a nonzero polynomial in k of degree <= r vanishing at 0, so
     at most (r - 1) d (d - 1)/2 values k >= 1 are bad -- the search below is
     complete (formerly two candidates, then Unimplemented) *)
  gam = SelectFirst[
    Join[afUnit[B, #] & /@ Rest[cands],
      If[Length[cands] >= 3,
        Table[Sum[k^(j - 1) afUnit[B, Rest[cands][[j]]], {j, Length[cands] - 1}],
          {k, 1, (Length[cands] - 2) d (d - 1)/2 + 1}], {}]],
    Function[el, Module[{cp = Together[Det[T IdentityMatrix[B["m"]] - afMultMatrix[F, B, el]]], sf},
      If[!FreeQ[cp, z], False,
        (* over K: the characteristic polynomial read back in K's constants
           and factored over K *)
        sf = Select[If[own === {}, FactorList[Numerator[cp]],
            Quiet[FactorList[Numerator[Together[back[rc[F, cp]]]], Extension -> own]]], !FreeQ[#[[1]], T] &];
        Length[sf] === 1 && Exponent[sf[[1, 1]], T] === d && (mu = sf[[1, 1]]; True)]]], None];
  If[gam === None, Return[None, Module]];
  (* gamma as a function of x and y: Yv = z^k lc y, z = 1/(x - a) *)
  gexpr = Together[back[afToY[B, gam, Yv]] /. {Yv -> (x - a)^(-k) lc y} /. z -> 1/(x - a)];
  (* a branch: a rational x0 with lc, disc and gexpr's denominator nonzero *)
  (* a branch point: finitely many x0 are bad (roots of lc, of the
     discriminant and of the resultant with gexpr's denominator, all nonzero
     polynomials), so the search through 37/17, ... then the integers ends *)
  x0 = SelectFirst[Join[{37/17, 5/3, -7/4, 11/5, 2/9, 13/3}, Range[2, 2 + 4 (Exponent[Fxy, x] + 1) (n + 1)^2 + 4 Exponent[Denominator[gexpr], x] + 8]], Function[xx,
    (lc /. x -> xx) =!= 0 && Discriminant[Fxy /. x -> xx, y] =!= 0 &&
    Resultant[Expand[Denominator[gexpr] /. x -> xx], Expand[Fxy /. x -> xx], y] =!= 0], None];
  If[x0 === None, Return[None, Module]];
  y0s = If[own === {}, Table[Root[Function[Evaluate[Fxy /. {x -> x0, y -> Slot[1]}]], j], {j, n}],
    (* a polynomial over K: its points numerically, to 60 digits (only the
       choice of the component through each is read from them) *)
    Quiet[y /. NSolve[Expand[Fxy /. x -> x0] == 0, y, WorkingPrecision -> 60]]];
  (* mu over Q (always without constants of K; with them, when the constant
     of the curve is no element of K's span -- a cubic Root beside an
     integrand constant Sqrt[2], R6-B01): its roots as Root objects *)
  muQQ = own === {} || AllTrue[CoefficientList[mu, T], rationalNumberQ];
  roots = If[muQQ, Table[Root[Function[Evaluate[mu /. T -> Slot[1]]], j], {j, d}],
    (* the roots of mu over K explicitly (radicals), or no record *)
    Quiet[T /. Solve[mu == 0, T]]];
  (* roots in K's own constants (radicals of a Root constant of the curve,
     Sqrt[Root[#^3 - # - 1 &, 1]]) are explicit; any other Root, or T, is no
     record (R5-A03: every curve with a Root constant failed here) *)
  If[own =!= {} && (!ListQ[y0s] || Length[y0s] =!= n || !ListQ[roots] || Length[roots] =!= d ||
       !muQQ && !FreeQ[roots /. Thread[own -> 1], Root | T]),
    Return[None, Module]];
  (* the record of the component through the point (x0, y0): c = gamma(x0, y0)
     (a root of mu), F1 its factor over Q(c) through that point *)
  record[y0_] := Module[{c1, cr1, gen1, gens1, F1s1, F11},
    c1 = SelectFirst[roots, Abs[Quiet[N[(gexpr /. {x -> x0, y -> y0}) - #, 40]]] < 10^-25 &, None];
    If[c1 === None, Return[None, Module]];
    (* c as a radical of a rational when it is one: the radical constants of
       the radical engine; otherwise the Root object (a general constant field) *)
    cr1 = Quiet[ToRadicals[c1]];
    {gen1, gens1} = Which[
      MatchQ[cr1, Power[_?rationalNumberQ, _Rational]], {False, {cr1}},
      MatchQ[cr1, Times[_?rationalNumberQ, Power[_?rationalNumberQ, _Rational]]], {False, {cr1[[2]]}},
      (* a Gaussian constant, or I times radicals of rationals (Q(i), Q(Sqrt[-3])):
         a quadratic Root object is a radical expression again, so the atoms
         are the constants -- I through tragerConstantI ("ci"), the radicals as
         the radical engine's (a constant field containing Q(c));
         tragerOption["GaussianConstantField"] -> False restores the Root *)
      TrueQ[tragerOption["GaussianConstantField"]] && !FreeQ[cr1, _Complex] && algebraicNumberQ[cr1] &&
        FreeQ[cr1 /. Power[_?rationalNumberQ, _Rational] -> 1, Power[_, _Rational]],
        {False, DeleteDuplicates[Cases[{cr1}, Power[_?rationalNumberQ, _Rational], Infinity]]},
      True, {True, {c1}}];
    If[!gen1, c1 = cr1];
    (* K's own generators stay in the component's constant field; a
       generator of K(c) other than radicals of rationals and I is general *)
    If[own =!= {},
      gens1 = DeleteDuplicates[Join[DeleteCases[own, I], DeleteCases[gens1, I]]];
      gen1 = gen1 || !AllTrue[gens1, MatchQ[#, Power[_?rationalNumberQ, _Rational]] &]];
    (* a general K0 takes c as a Root object, as without constants of the
       curve's own: the radical spelling from Solve ((-1)^(2/3) 2^(1/6)) is a
       product of atoms that the evaluator splits again in every power of c
       (c^5 = (-1)^(1/3) 2^(5/6)), each atom outside K0 *)
    (* only a spelling the evaluator splits: a root of unity times a radical,
       (-1)^(2/3) 2^(1/6) or a complex radical; a real nested radical such as
       Sqrt[12 Sqrt[2]]/2 keeps its v0.7295 form (as a Root it took another
       route and met a reduction of the wrong degree at p = 47, R5-D01) *)
    If[gen1 && Head[c1] =!= Root && !FreeQ[c1, Power[_, _Rational]] &&
       (!FreeQ[c1, Power[-1, _Rational]] || !FreeQ[c1, _Complex]),
      With[{rt = Module[{mp = Quiet[MinimalPolynomial[c1, T]]},
          If[!PolynomialQ[mp, T], None,
            SelectFirst[Table[Root[Function[Evaluate[mp /. T -> Slot[1]]], kk], {kk, Exponent[mp, T]}],
              Abs[Quiet[N[# - c1, 40]]] < 10^-25 &, None]]]},
        If[rt =!= None, gens1 = gens1 /. c1 -> rt; c1 = rt]]];
    (* the component through (x0, y0) is first sought over the least field
       that can carry it, Q(the curve's own constants, c): a factor of degree
       n/d over any subfield of K(c) through the point is one absolutely
       irreducible component (each has degree n/d), so it is F1.  The field
       of the declared constants can be much larger -- constants of the
       integrand the curve does not carry, I and Sqrt[3] as two generators
       for Q(Sqrt[-3]): on a component of y^6 - 2 (x^2 + 1)^3 with
       2^(1/6) from the integrand, FactorList over Q(I, Sqrt[3], 2^(1/6))
       (degree 24) ran past 60 s against 0.05 s over Q(2^(1/3), c) (R6-B04).
       The declared field remains the fallback *)
    F11 = With[{ext = DeleteDuplicates[Join[Cases[{Fxy}, (_Power | _Root)?tragerConstAtomQ, {0, Infinity}],
                 If[FreeQ[Fxy, _Complex], {}, {I}], {c1}]]},
      SelectFirst[Select[First /@ Quiet[FactorList[Fxy, Extension -> ext]], !FreeQ[#, y] &],
        Exponent[#, y] === n/d && Abs[Quiet[N[# /. {x -> x0, y -> y0}, 40]]] < 10^-25 &, None]];
    If[F11 === None,
      F1s1 = Select[First /@ FactorList[Fxy, Extension -> If[(!gen1 && !FreeQ[cr1, _Complex]) || MemberQ[own, I], Prepend[gens1, I], gens1]], !FreeQ[#, y] &];
      F11 = SelectFirst[F1s1, Abs[Quiet[N[# /. {x -> x0, y -> y0}, 40]]] < 10^-25 &, None]];
    If[F11 === None || Exponent[F11, y] =!= n/d, Return[None, Module]];
    (* a general K0: the factor's coefficients written in the generator c.
       FactorList spells them with atoms of the larger field it worked in --
       2 + 2 x^3 + (2^(5/6) + (-1)^(2/3) 2^(5/6)) y^2 on a complex component of
       y^6 - Sqrt[2] (x^3 + 1)^3, where 2^(5/6) alone is not in K0 =
       Q((-1)^(2/3) 2^(1/6)) -- and the residue fields, built over K0, then
       met a constant outside them (internal ConstantOutsideResidueField) *)
    If[gen1, With[{cl = CoefficientList[Expand[F11], {x, y}]},
      With[{rw = Quiet[Map[Function[cf0, If[cf0 === 0 || rationalNumberQ[cf0], cf0,
            With[{an = ToNumberField[cf0, c1]},
              If[Head[an] === AlgebraicNumber, an[[2]] . (c1^Range[0, Length[an[[2]]] - 1]), $Failed]]]],
          cl, {2}]]},
        If[FreeQ[rw, $Failed],
          F11 = Expand[Sum[rw[[i, k]] x^(i - 1) y^(k - 1), {i, Length[rw]}, {k, Length[rw[[i]]]}]]]]]];
    <|"c" -> c1, "gens" -> gens1, "general" -> gen1, "ci" -> ((!gen1 && !FreeQ[cr1, _Complex]) || MemberQ[own, I]), "F1" -> Expand[F11], "gamma" -> gexpr|>];
  If[!TrueQ[all], Return[record[First[y0s]], Module]];
  (* all: one record per root of mu (per conjugate component), the first the
     one through the first point, as above *)
  recs = DeleteDuplicatesBy[Select[record /@ y0s, AssociationQ], N[#["c"], 30] &];
  If[Length[recs] =!= d, None, recs]];

integrateGeneralCurveK0::usage = "integrateGeneralCurveK0[f, Fxy, y, x, method] integrates f(x, y) dx on the curve Fxy = 0 over Q when it is not absolutely irreducible (generalConstantField): on the component F1 over K0 = Q(c), with c -> gamma(x, y) afterwards, so the antiderivative is over Q. Returns the antiderivative, or throws as integrateGeneralCurve; a decline when K0 cannot be found.";
integrateGeneralCurveK0[f_, Fxy_, y_Symbol, x_Symbol, method_String] := Module[{cf, ad, r1},
  cf = generalConstantField[Fxy, y, x, False, f];
  tragerVerbose[1, "constant field of the curve (generalConstantField, [T] Ch 3)", "c" -> If[cf === None, None, cf["c"]],
    "F1 (absolutely irreducible factor)" -> If[cf === None, None, cf["F1"]], "gamma(x, y)" -> If[cf === None, None, cf["gamma"]]];
  (* called on the ConstantField signal (dim L(0) > 1): the primitive element
     and the branch point are found by complete searches, so None is an
     invariant failure (formerly the Unimplemented site TragerGeneral:constantField) *)
  If[cf === None, throwInternal["GeneralConstantFieldNotFound", <|"curve" -> Fxy|>]];
  (* components of degree 1 in y (y = r(x) over K0): rational integrands, one
     per component, joined by the conjugate interpolation *)
  If[Exponent[cf["F1"], y] === 1,
    (* once over Q(c), then c -> gamma(x, y) (R4-A01): the integrand is
       rational on every component y = r(x, c_k), and one integration over
       Q(c) serves them all.  The per-component records of the interpolation
       below need gamma at a point of every component; where the integrand's
       pole is the point all the conjugate lines share, fewer than d were
       built (ConjugateComponentsLinear) or the rational integrals over the
       complex conjugates did not finish *)
    With[{lc = If[TrueQ[tragerOption["LinearComponentsOnce"]], linearComponentsOnce[f, Fxy, y, x, method, cf], None]},
      If[lc =!= None, Return[lc, Module]]];
    With[{cs = If[TrueQ[tragerOption["ConjugateComponents"]], integrateGeneralCurveConjugates[f, Fxy, y, x, method], None]},
      (* every component y = r_k(x) carries a rational integrand over Q(c_k),
         whose integral is elementary and is returned (a failure inside is
         rethrown by integrateGeneralCurveConjugates); the interpolation in
         gamma(x, y) is exact, and curveZeroQ is complete for algebraic
         constants: None is an invariant failure (formerly the Unimplemented
         site TragerGeneral:constantFieldAnswer) *)
      If[cs === None, If[TrueQ[tragerOption["ConjugateComponents"]],
        throwInternal["ConjugateComponentsLinear", <|"curve" -> Fxy|>],
        throwDecline["general curve over its constant field: components of degree 1 in y (tragerOption[\"ConjugateComponents\"] -> False)"]]];
      Return[cs, Module]]];
  (* components of degree >= 2: the direct route over K0 first (fast where it
     applies), caught; then once over Q(s) (genericComponentAnswer, R4-D02)
     under a CPU budget; then the conjugate interpolation.  The Q(s) route ran
     first on every curve with constants of its own (v0.7296) and, with no
     budget, hung on integrands the direct route answers in under a second
     (R5-A01) *)
  (* a curve with constants of its own, or a general K0: a short first try of
     the Q(s) route (the direct route there often spends long before its
     answer fails the check: y^6 - Sqrt[2] (x^3 + 1)^3, 17 s against 1 s) *)
  If[!FreeQ[Fxy, (_Power | _Root)?tragerConstAtomQ] || !FreeQ[Fxy, _Complex] || TrueQ[cf["general"]],
    With[{gc = Quiet[Internal`CPUTimeConstrained[genericComponentAnswer[f, Fxy, y, x, method, cf],
          tragerOption["GenericComponentsFirstBudget"], None]]},
      If[gc =!= None && !FreeQ[gc, x | y] && FreeQ[gc, $Aborted], Return[gc, Module]]]];
  r1 = catchTrager[Block[{tragerAlgConstants = cf["gens"], tragerGeneralConstants = cf["general"] || TrueQ[tragerGeneralConstants],
      tragerConstantI = TrueQ[Lookup[cf, "ci", False]] || TrueQ[tragerConstantI]},
    generalAntiderivative[integrateGeneralCurve[f, cf["F1"], y, x, method]]]];
  (* a certificate on F1 is one for Fxy: the same function field *)
  If[MatchQ[r1, tragerFail["NonElementary", __]], Throw[r1, "TragerFail"]];
  If[!tragerFailQ[r1],
    ad = r1;
    (* every power of the generator (1/Sqrt[2], 2^(3/2)) is a power of gamma *)
    (* (evaluated rules: a delayed right-hand side lands unevaluated inside the
       held body of a RootSum) *)
    ad = ad /. If[MatchQ[cf["c"], Power[_?rationalNumberQ, _Rational]],
      With[{b = cf["c"][[1]], q = Denominator[cf["c"][[2]]], gm = cf["gamma"]},
        (# -> Together[gm^(#[[2]] q)]) & /@
          DeleteDuplicates[Cases[{ad}, Power[b, r_Rational] /; IntegerQ[r q], {0, Infinity}, Heads -> True]]],
      {cf["c"] -> cf["gamma"]}];
    (* constants of the logarithmic part beyond K0 (a residue 2^(1/4) over
       Q(Sqrt[2])) do not follow gamma onto the conjugate components *)
    If[curveAntiderivativeQ[f, ad, Fxy, y, x], Return[ad, Module]]];
  With[{gc = Quiet[Internal`CPUTimeConstrained[genericComponentAnswer[f, Fxy, y, x, method, cf],
        tragerOption["GenericComponentsBudget"], None]]},
    If[gc =!= None && !FreeQ[gc, x | y] && FreeQ[gc, $Aborted], Return[gc, Module]]];
  (* the direct route failed outright (not a certificate) and the Q(s) route
     gave nothing: its failure stands *)
  If[tragerFailQ[r1] && !TrueQ[tragerOption["ConjugateComponents"]], Throw[r1, "TragerFail"]];
  If[TrueQ[tragerOption["ConjugateComponents"]],
    With[{cs = integrateGeneralCurveConjugates[f, Fxy, y, x, method]}, If[cs =!= None, Return[cs, Module]]]];
  If[tragerFailQ[r1], Throw[r1, "TragerFail"]];
  (* every conjugate component is integrated by the complete procedure
     (integrateGeneralCurve: a verified answer, or its own throw), the
     interpolation Sum_k F_k Prod_(j != k) (gamma - c_j)/(c_k - c_j) is
     F_k on the component gamma = c_k, and curveZeroQ proves it (complete
     for algebraic constants).  So None is an invariant failure (formerly
     the Unimplemented site TragerGeneral:constantFieldAnswer) *)
  If[TrueQ[tragerOption["ConjugateComponents"]],
    throwInternal["ConjugateComponentsAnswer", <|"curve" -> Fxy|>],
    throwDecline["general curve over its constant field: the antiderivative on one component is not defined over Q (tragerOption[\"ConjugateComponents\"] -> False)"]];
  ad];

tragerOption["LinearComponentsOnce"] = True;
linearComponentsOnce::usage = "linearComponentsOnce[f, Fxy, y, x, method, cf] integrates f(x, y) dx on a curve over Q whose absolutely irreducible components are lines y = r(x, c) over K0 = Q(c) (cf from generalConstantField): with c replaced by a symbol s, fr(x, s) = f(x, r(x, s)) is integrated once over Q(s)(x) (Bronstein's rational algorithm), A(x, s) with D_x A = fr checked as an identity in s; every RootSum over a polynomial in s is written out by its roots (degree <= 2, symmetric in the square root) and s becomes gamma(x, y). Proof on the curve: d/dx A(x, gamma) = A_x + A_s (gamma_x + gamma_y y'), the second factor 0 modulo the curve (curveZeroQ); A_x(x, s) = fr(x, s) holds for every s where A is defined, so at every conjugate c_k (no denominator of A in s vanishes there: checked against the minimal polynomial of c); and fr(x, gamma) = f(x, y) modulo the curve (y = r(x, gamma) there). Returns the antiderivative (recorded in curveAnswerProved), or None when a step does not apply or a check fails (the interpolation route follows).";
linearComponentsOnce[f_, Fxy_, y_Symbol, x_Symbol, method_String, cf_Association] := Module[
  {c = cf["c"], gm = cf["gamma"], cs = Unique["Trager`Private`lc"], sol, r, rs, fr, A, mu, dens, yp, toC},
  sol = Quiet[Solve[cf["F1"] == 0, y]];
  If[!MatchQ[sol, {{y -> _}}], Return[None, Module]];
  r = Together[y /. sol[[1]]];
  (* c as the symbol s: every power of a radical generator is a power of s *)
  toC[e_] := e /. If[MatchQ[c, Power[_?rationalNumberQ, _Rational]],
    With[{b = c[[1]], q = Denominator[c[[2]]]},
      (# -> cs^(#[[2]] q)) & /@ DeleteDuplicates[Cases[{e}, Power[b, rr_Rational] /; IntegerQ[rr q], {0, Infinity}, Heads -> True]]],
    {c -> cs}];
  rs = toC[r];
  (* r must be a rational function of x over Q(s): no other constant *)
  If[!FreeQ[rs, c] || !FreeQ[rs, _Complex | Power[_?rationalNumberQ, _Rational] | _Root | _AlgebraicNumber], Return[None, Module]];
  fr = Together[f /. y -> rs];
  If[!FreeQ[fr, y] || !FreeQ[fr, _Complex | Power[_?rationalNumberQ, _Rational] | _Root | _AlgebraicNumber], Return[None, Module]];
  A = Quiet[Integrate[fr, x, Method -> "BronsteinRational"]];
  If[!FreeQ[A, Integrate | $Failed], Return[None, Module]];
  A = A /. RootSum[q_, fn_] /; !FreeQ[q[Unique["rq"]], cs] :> explicitRootSumIn[q, fn, cs];
  If[!FreeQ[A, $Failed] || !FreeQ[A, _Complex | Power[_?rationalNumberQ, _Rational] | _Root | _AlgebraicNumber], Return[None, Module]];
  (* the identity in s, and A defined at every conjugate c_k: no denominator
     (in s) of A shares a root with the minimal polynomial of c *)
  If[!TrueQ[PossibleZeroQ[Together[D[A, x] - fr]]], Return[None, Module]];
  mu = Quiet[MinimalPolynomial[c, cs]];
  If[!PolynomialQ[mu, cs] || Exponent[mu, cs] < 1, Return[None, Module]];
  dens = DeleteDuplicates[Cases[{A, fr}, Power[b_, e_?Negative] /; !FreeQ[b, cs] :> b, Infinity]];
  (* b(x, s) nonzero modulo the irreducible mu: b(x, c) != 0 in Q(c)(x), so
     b(x, c_k) != 0 at every conjugate (Galois) *)
  If[!AllTrue[dens, PolynomialRemainder[Expand[Numerator[Together[#]]], mu, cs] =!= 0 &], Return[None, Module]];
  yp = -D[Fxy, x]/D[Fxy, y];
  (* gamma is constant on the curve, and y = r(x, gamma) on it *)
  If[!curveZeroQ[Together[D[gm, x] + D[gm, y] yp], Fxy, y] ||
     !curveZeroQ[Together[(rs /. cs -> gm) - y], Fxy, y], Return[None, Module]];
  tragerNoteRoute["LinearComponentsOnce"];
  (* the rational terms reduced modulo mu (a polynomial in s of degree
     < deg mu): equal at every conjugate c_k, so still an antiderivative on
     every component, and the form the radical spelling gives (x/s = x s/2
     over s^2 = 2, so x/y on y^2 = 2 x^2 is y/2, not x^2/y) *)
  A = If[Head[A] === Plus, Plus @@ (modMuReduce[#, mu, cs] & /@ List @@ A), modMuReduce[A, mu, cs]];
  (* proved above, exactly: the curve entry's own check cannot read radicals
     of gamma(x, y) (curveZeroQ takes constant atoms only) *)
  curveAnswerProved = A /. cs -> gm;
  curveAnswerProved];

(* -------------------------------------------------------------------------- *)
(* Components of any degree, once over Q(s) (R4-D02).  A curve over K that     *)
(* splits over K0 = K(c): y^4 - 3 Sqrt[2] (x^3 + 1)^2 has the components       *)
(* y^2 = c_k (x^3 + 1), c_k^2 = 3 Sqrt[2].  The answer on one component over   *)
(* K0 has residues in K0(Sqrt[c]), which do not follow gamma onto the          *)
(* conjugate components, and the conjugate interpolation over the compositum   *)
(* is slow and failed its check.  Instead (the R4 lesson: integrate            *)
(* generically, never substitute a constant into a presented answer):          *)
(*   theta, a primitive element of K0 over Q, is replaced by a symbol s; F1    *)
(*   and f become F1s, fs over Q(s) with F1s(theta) = F1, fs(theta) = f;        *)
(*   the general engine integrates fs on F1s over Q(s): A(x, y, s);             *)
(*   A has its constants in Q(s) and every denominator it, fs or a RootSum of   *)
(*   it needs is nonzero modulo mu, the minimal polynomial of theta: so the     *)
(*   identity D_x A = fs mod F1s holds at every root theta_k of mu (Galois),    *)
(*   i.e. A(theta_k) is an antiderivative on sigma_k(F1);                       *)
(*   thetaFn(x, y) = gamma(x, y) + j g (g the curve's own constants) is         *)
(*   constant on the curve, a root of mu there, and F1s(thetaFn) = 0 on it: on  *)
(*   each component thetaFn takes the theta_k of that component;               *)
(*   so A(x, y, thetaFn) is an antiderivative on every component (the s-part   *)
(*   of its derivative carries d thetaFn/dx = 0).                              *)
(* A generic NonElementary verdict proves nothing at s = theta (the special     *)
(* locus): the route then gives None and the other routes decide.              *)
(* -------------------------------------------------------------------------- *)

tragerOption["GenericComponents"] = True;
tragerOption["GenericComponentsBudget"] = 30;   (* CPU seconds for the Q(s) route (R5-A01) *)
tragerOption["GenericComponentsFirstBudget"] = 5;   (* its short first try on curves with constants *)
genericComponentAnswer::usage = "genericComponentAnswer[f, Fxy, y, x, method, cf] integrates f(x, y) dx on a curve Fxy over K (Q or Q(own constants)) that splits over K0 = K(c) into components of degree >= 2 in y (cf from generalConstantField), once over Q(s): a primitive element theta of K0 over Q becomes the parameter s, the general engine integrates on F1(x, y, s), and s -> thetaFn(x, y), a function constant on the curve with the value theta_k on the k-th component (see the comment above for the proof). Returns the antiderivative (recorded in curveAnswerProved), or None when a step does not apply: no primitive element found, a constant left over Q(s), no generic answer (a generic NonElementary is not a certificate here), a denominator vanishing at a conjugate, a RootSum of degree >= 3 in its root over Q(s), or a failed check.";
genericComponentAnswer[f_, Fxy_, y_Symbol, x_Symbol, method_String, cf_Association] := Module[
  {c = cf["c"], gm = cf["gamma"], F1 = cf["F1"], s = Unique["Trager`Private`gc"], own, dK, d, Dg, j, th, thFn, mu, atoms,
   reps, toS, toSc, atomS, F1m, F1s, fs, A, yp, dens, Zz = Unique["Trager`Private`gz"], rsq, ok, out, x0s, pts},
  If[!TrueQ[tragerOption["GenericComponents"]], Return[None, Module]];
  (* the curve's own constants (K) and the degrees: [K0 : Q] = d [K : Q] *)
  own = DeleteDuplicates[Join[Cases[{Fxy}, (_Power | _Root)?tragerConstAtomQ, Infinity],
    If[FreeQ[Fxy, _Complex], {}, {I}]]];
  d = Exponent[Fxy, y]/Exponent[F1, y];
  If[!IntegerQ[d] || d < 2, Return[None, Module]];
  (* [K : Q] from the generator of the field of all own constants, not from
     the first of them (Sqrt[2] + Sqrt[3]: 4, not 2 -- R5-A05) *)
  dK = If[own === {}, 1, With[{an = Quiet[First[ToNumberField[own]]]},
    If[Head[an] === AlgebraicNumber, Quiet[Exponent[MinimalPolynomial[an[[1]], s], s]], $Failed]]];
  If[!IntegerQ[dK], Return[None, Module]];
  Dg = d dK;
  (* theta = c + j g: finitely many j make the degree drop (two embeddings of
     K0 agreeing on c + j g for two values of j agree on g and c) *)
  th = None;
  Do[With[{cand = If[own === {}, c, c + jj (Plus @@ own)]},
      With[{mp = Quiet[MinimalPolynomial[cand, s]]},
        If[PolynomialQ[mp, s] && Exponent[mp, s] === Dg, th = cand; j = jj; mu = mp; Break[]]]],
    (* j = 0 first: c alone is often primitive over Q (c^2 = 3 Sqrt[2]), and
       theta = c keeps the answer free of Sqrt[2] + gamma (R5-A08) *)
    {jj, If[own === {}, {0}, Range[0, Dg^2 + 1]]}];
  If[th === None, tragerVerbose[1, "genericComponentAnswer: no primitive element of K0", "c" -> c]; Return[None, Module]];
  thFn = If[own === {}, gm, gm + j (Plus @@ own)];
  (* every constant atom of F1 and f as a polynomial in s (theta -> s) *)
  (* every algebraic number atom, nested ones too ((12 Sqrt[2])^(3/2) in F1):
     the replacement below is top-down, so the outermost atom is rewritten *)
  (* the atoms of the integrand (over K, so in Q(theta)); the component F1
     is mapped coefficient by coefficient after making it monic in y: its
     coefficients lie in K0 = Q(theta) though FactorList may spell them with
     atoms outside it (-3 I + 3^(3/4) y^2 for c = I 3^(1/4): neither I nor
     3^(3/4) is in Q(c), their ratio is -- R5-D02) *)
  atoms = DeleteDuplicates[Join[Cases[{f}, Power[_?NumericQ, _Rational] | _Root, Infinity],
    If[FreeQ[{f}, _Complex], {}, {I}]]];
  reps = Quiet[(# -> With[{an = ToNumberField[#, th]},
      If[Head[an] === AlgebraicNumber && Length[an[[2]]] === Dg, an[[2]] . (s^Range[0, Dg - 1]), $Failed]]) & /@ atoms];
  If[!FreeQ[reps, $Failed], Return[None, Module]];
  (* a coefficient atom by atom when each atom is in Q(theta) (Root[..]^(5/2)
     and Sqrt[Root[..]] map, their sum may not as one ToNumberField), else
     whole (-3 I / 3^(3/4): neither atom is in Q(theta), the ratio is) *)
  atomS = Function[a, With[{an = Quiet[ToNumberField[a, th]]},
    If[Head[an] === AlgebraicNumber && Length[an[[2]]] === Dg, an[[2]] . (s^Range[0, Dg - 1]), $Failed]]];
  toSc[cf0_] := Which[cf0 === 0, 0, rationalNumberQ[cf0], cf0,
    True, Module[{ats = DeleteDuplicates[Join[Cases[{cf0}, Power[_?NumericQ, _Rational] | _Root, Infinity],
        If[FreeQ[cf0, _Complex], {}, {I}]]], rp},
      rp = (# -> atomS[#]) & /@ ats;
      If[FreeQ[rp, $Failed],
        With[{iS = Lookup[rp, I, None]},
          Together[(cf0 /. rp) /. {Complex[a_, b_] :> If[iS === None, $Failed, a + b iS]}]],
        atomS[cf0]]]];
  F1m = With[{lc = Coefficient[F1, y, Exponent[F1, y]]}, Expand[F1/lc]];
  (* the atoms first ((4 I)^(3/2) whole), then a Gaussian number a + b I left
     outside them, written with I's polynomial in s *)
  toS[e_] := With[{iS = Lookup[reps, I, None]},
    Together[(e /. reps) /. {Complex[a_, b_] :> If[iS === None, $Failed, a + b iS]}]];
  F1s = With[{cl = CoefficientList[F1m, {x, y}]},
    Expand[Sum[toSc[cl[[i, k]]] x^(i - 1) y^(k - 1), {i, Length[cl]}, {k, Length[cl[[i]]]}]]];
  If[!FreeQ[F1s, $Failed], Return[None, Module]];
  F1s = Expand[Numerator[Together[PolynomialRemainder[F1s, mu, s]]]];
  fs = toS[f];
  fs = Together[PolynomialRemainder[Expand[Numerator[fs]], mu, s]/PolynomialRemainder[Expand[Denominator[fs]], mu, s]];
  If[!FreeQ[{F1s, fs}, $Failed | _Complex | Power[_, _Rational] | _Root | _AlgebraicNumber] ||
     !PolynomialQ[F1s, {x, y, s}] || Exponent[F1s, y] =!= Exponent[F1, y],
    Return[None, Module]];
  tragerVerbose[1, "genericComponentAnswer: the component over Q(s) (R4-D02)", "theta" -> th, "mu" -> mu, "F1(s)" -> F1s, "f(s)" -> fs];
  (* the general engine over Q(s): a clean constant state, s a parameter *)
  A = Block[{tragerAlgConstants = {}, tragerConstantI = False, tragerGeneralConstants = False, tragerParams = {},
      tragerCurveConstantsDeclared = False, curveAnswerProved = None},
    TragerIntegrateCurve[fs, {F1s, y}, x, method]];
  If[ListQ[A] || !FreeQ[A, Integrate],
    tragerVerbose[1, "genericComponentAnswer: no generic answer (proves nothing at s = theta)", "result" -> A];
    Return[None, Module]];
  If[!FreeQ[A, _Complex | Power[_?NumericQ, _Rational] | _Root | _AlgebraicNumber], Return[None, Module]];
  (* the Galois argument: every denominator in s nonzero modulo mu, and every
     RootSum over Q(s) of the same degree and squarefree at each theta_k *)
  rsq = Cases[{A}, RootSum[q_, _] :> Together[q[Zz]], Infinity];
  dens = Join[
    Cases[{A /. RootSum[q_, fn_] :> {q[Zz], fn[Zz]}, fs}, Power[b_, _?Negative] /; !FreeQ[b, s] :> b, Infinity],
    Cases[{A /. RootSum[q_, fn_] :> fn[Zz]}, Log[u_] :> u, Infinity],
    Join @@ ({Coefficient[Numerator[#], Zz, Exponent[Numerator[#], Zz]], Discriminant[Numerator[#], Zz]} & /@ rsq)];
  ok = AllTrue[dens, Function[b, With[{t = Together[b]},
    AllTrue[{Numerator[t], Denominator[t]}, FreeQ[#, s] || PolynomialRemainder[Expand[#], mu, s] =!= 0 &]]]];
  If[!ok, tragerVerbose[1, "genericComponentAnswer: a denominator vanishes at a conjugate of theta"]; Return[None, Module]];
  (* thetaFn constant on the curve, a root of mu there, and F1s(thetaFn) = 0 on it *)
  yp = -D[Fxy, x]/D[Fxy, y];
  If[!curveZeroQ[Together[D[thFn, x] + D[thFn, y] yp], Fxy, y] ||
     !curveZeroQ[Together[mu /. s -> thFn], Fxy, y] ||
     !curveZeroQ[Together[F1s /. s -> thFn], Fxy, y],
    tragerVerbose[1, "genericComponentAnswer: thetaFn is not the component's constant"]; Return[None, Module]];
  (* presentation: RootSums over Q(s) of degree <= 2 written out (symmetric in
     the square root, so the branch of a radical of thetaFn does not matter);
     higher degree is left to the other routes *)
  out = A /. RootSum[q_, fn_] /; !FreeQ[q[Zz], s] :> explicitRootSumIn[q, fn, s];
  If[!FreeQ[out, $Failed] || !FreeQ[Cases[{out}, RootSum[q_, _] :> q[Zz], Infinity], s],
    tragerVerbose[1, "genericComponentAnswer: a RootSum of degree >= 3 over Q(s) (left to the other routes)"]; Return[None, Module]];
  out = If[Head[out] === Plus, Plus @@ (modMuReduce[#, mu, s] & /@ List @@ out), modMuReduce[out, mu, s]];
  (* radicands in K(c) rather than Q(theta): s = c + j g, each radicand reduced
     modulo the minimal polynomial mc of c over K (exact at every c_k: the
     sigma_k fix K), then c -> gamma -- Sqrt[a + b gamma] with a, b in K in
     place of Sqrt of a cubic in Sqrt[2] + gamma *)
  out = Module[{cS = Unique["Trager`Private`gk"], mc, red, redTerm},
    mc = SelectFirst[First /@ If[own === {}, FactorList[mu /. s -> cS], Quiet[FactorList[MinimalPolynomial[c, cS], Extension -> own]]],
      !FreeQ[#, cS] && Quiet[Abs[N[# /. cS -> c, 40]]] < 10^-25 &, None];
    If[mc === None, out /. s -> thFn,
      red[a_] := With[{t = Together[a]},
        Together[PolynomialRemainder[Expand[Numerator[t]], mc, cS]/PolynomialRemainder[Expand[Denominator[t]], mc, cS]]];
      (* a rational term (constants of K allowed, no logarithm, no radical of
         a function): its numerator reduced modulo mc when the denominator is
         free of c -- the same value at every c_k *)
      redTerm[e_] := If[!FreeQ[e, cS] && FreeQ[e, Log | ArcTan | ArcTanh | RootSum] &&
          FreeQ[e, Power[a_, _Rational] /; !FreeQ[a, x | y | cS]],
        With[{t = Together[e]}, Which[
          FreeQ[Denominator[t], cS],
            Together[PolynomialRemainder[Expand[Numerator[t]], mc, cS]/Denominator[t]],
          (* a denominator in c: its inverse modulo mc by the extended gcd (an
             identity s d + u mc = g in c, valid whatever the other symbols
             and constants are, so at every c_k) *)
          True, With[{eg = Quiet[PolynomialExtendedGCD[Expand[Denominator[t]], mc, cS]]},
            If[MatchQ[eg, {_, {_, _}}] && FreeQ[eg[[1]], cS] && eg[[1]] =!= 0,
              Together[PolynomialRemainder[Expand[Numerator[t] eg[[2, 1]]], mc, cS]/eg[[1]]], e]]]], e];
      (* the rational terms too (modMuReduce leaves logarithms and radicals
         alone): y (Sqrt[2] + gamma)^3 ... becomes Sqrt[2] y^3/(x + 1) *)
      With[{o2 = (out /. s -> If[own === {}, cS, cS + j (Plus @@ own)]) /.
          {Power[a_, r_Rational] /; !FreeQ[a, cS] :> Power[red[a], r]}},
        (* every term: logands reduced modulo mc, and the coefficient of a
           logarithm reduced like a rational term (Log[1 + x^3] came out times
           a rational function of degree 9/3 in Sqrt[2] + gamma, R5-A08) *)
        With[{termRed = Function[tm, Module[{fs = If[Head[tm] === Times, List @@ tm, {tm}], lg, co},
              lg = Select[fs, !FreeQ[#, Log | ArcTan | ArcTanh | RootSum] &];
              co = Times @@ Select[fs, FreeQ[#, Log | ArcTan | ArcTanh | RootSum] &];
              If[lg === {}, redTerm[tm],
                redTerm[co] (Times @@ lg /. Log[a_] /; !FreeQ[a, cS] :> Log[red[a]])]]]},
          (If[Head[o2] === Plus, Plus @@ (termRed /@ List @@ o2), termRed[o2]]) /. cS -> gm]]]];
  (* a numeric guard on every component (the proof above is exact; this
     catches an implementation slip): three x0, every root y0, 40 digits *)
  (* the numeric coefficient of each term in canonical form over
     Q(constants) (a log coefficient (12 - 19 Sqrt[2])/(Sqrt[2] (19 - 6
     Sqrt[2])) is -1).  Only the coefficient at the top of a term: a constant
     inside a radical or a logand is left alone (rewriting one there, each
     piece equal, changed 1/y on y^4 - Sqrt[2] (x + 1)^2 from Sqrt[2] y^3/(1 + x)
     to 2^(1/4) y^3/(1 + x)); kept only when equal to 40 digits.  BEFORE the numeric guard below: a
     step after it would reach the user unchecked (curveAnswerProved) *)
  If[tragerAlgConstants =!= {},
    out = With[{canon = Function[tm, Module[{fs = If[Head[tm] === Times, List @@ tm, {tm}], cs, rest, c, k},
          cs = Select[fs, NumericQ]; rest = Select[fs, !NumericQ[#] &];
          c = Times @@ cs;
          If[rationalNumberQ[c] || FreeQ[c, Power] || !FreeQ[c, Complex], tm,
            k = Quiet[kcConstQ[c]];
            If[NumericQ[k] && LeafCount[k] < LeafCount[c] && TrueQ[Quiet[Abs[N[k - c, 40]]] < 10^-30],
              k (Times @@ rest), tm]]]]},
      If[Head[out] === Plus, Plus @@ (canon /@ List @@ out), canon[out]]]];
  (* three points where the integrand, y' and the curve are regular: fixed
     points could sit on a pole and fail a correct answer (R5-A02) *)
  x0s = Select[{37/17, -5/7, 11/3, 23/19, -13/11, 41/7, -29/13, 53/31, 7/43, -61/17},
      Function[x0, With[{ys = Quiet[y /. NSolve[(Fxy /. x -> x0) == 0, y, WorkingPrecision -> 60]]},
        ListQ[ys] && Length[ys] === Exponent[Fxy, y] &&
        AllTrue[ys, Function[y0, With[{v = Quiet[N[{f, yp} /. {x -> x0, y -> y0}, 30]]}, VectorQ[v, NumberQ]]]]]]];
  x0s = Take[x0s, Min[3, Length[x0s]]];
  pts = Flatten[Table[{x0, #} & /@ Quiet[y /. NSolve[(Fxy /. x -> x0) == 0, y, WorkingPrecision -> 60]], {x0, x0s}], 1];
  If[Length[x0s] < 3 || Length[pts] =!= 3 Exponent[Fxy, y] ||
     !AllTrue[pts, Function[p, With[{v = Quiet[N[(D[out, x] + D[out, y] yp - f) /. {x -> p[[1]], y -> p[[2]]}, 40]]},
       NumberQ[v] && Abs[v] < 10^-25]]],
    tragerVerbose[1, "genericComponentAnswer: the numeric guard failed (an implementation slip; the other routes decide)"];
    Return[None, Module]];
  tragerNoteRoute["GenericComponents"];
  curveAnswerProved = out;
  out];

modMuReduce::usage = "modMuReduce[e, mu, s] is the term e, when it is a rational function of the other symbols and s, written as a polynomial in s of degree below deg mu with the inverse of its denominator modulo the irreducible mu (extended gcd): the same value at every root of mu. Other terms (logarithms, radicals, RootSums) and a denominator sharing a root with mu are returned unchanged.";
modMuReduce[e_, mu_, s_Symbol] := Module[{t, num, den, eg},
  If[FreeQ[e, s] || !FreeQ[e, Log | ArcTan | ArcTanh | RootSum | Power[_, _Rational]], Return[e, Module]];
  t = Together[e]; num = Numerator[t]; den = Denominator[t];
  If[FreeQ[den, s], Return[Together[PolynomialRemainder[Expand[num], mu, s]/den], Module]];
  eg = Quiet[PolynomialExtendedGCD[den, mu, s]];
  If[!MatchQ[eg, {_, {_, _}}] || !FreeQ[eg[[1]], s], Return[e, Module]];
  Together[PolynomialRemainder[Expand[num Together[eg[[2, 1]]/eg[[1]]]], mu, s]]];

explicitRootSumIn::usage = "explicitRootSumIn[q, fn, c] is RootSum[q, fn] with q a polynomial in its root over Q(c) (c a symbol): the sum over the factors of q, each of degree 1 or 2 in the root written out by its roots (radicals of expressions in c), a factor free of c kept as a RootSum; $Failed when a factor of degree >= 3 involves c.";
explicitRootSumIn[q_, fn_, c_Symbol] := Module[{Z = Unique["Trager`Private`rz"], p, fl, out = 0, a2, a1, a0, dsc},
  p = Expand[Numerator[Together[q[Z]]]];
  fl = Select[FactorList[p], !FreeQ[#[[1]], Z] &];
  Do[With[{g = fac[[1]], e = fac[[2]]},
      If[e =!= 1, Return[$Failed, Module]];
      Switch[Exponent[g, Z],
        1, out += fn[Together[-Coefficient[g, Z, 0]/Coefficient[g, Z, 1]]],
        2, {a2, a1, a0} = {Coefficient[g, Z, 2], Coefficient[g, Z, 1], Coefficient[g, Z, 0]};
           dsc = Together[a1^2 - 4 a2 a0];
           out += fn[(-a1 + Sqrt[dsc])/(2 a2)] + fn[(-a1 - Sqrt[dsc])/(2 a2)],
        _, If[!FreeQ[g, c], Return[$Failed, Module]];
           out += RootSum[Function @@ {g /. Z -> Slot[1]}, fn]]],
    {fac, fl}];
  out];

integrateGeneralCurveConjugates::usage = "integrateGeneralCurveConjugates[f, Fxy, y, x, method] is an antiderivative of f(x, y) dx on a curve Fxy = 0 over Q that is not absolutely irreducible, when the antiderivative on one component has constants beyond the constant field K0 (they do not follow gamma onto the conjugate components). Every conjugate component F_k (gamma = c_k, the roots of the minimal polynomial of the constant c, generalConstantField[..., True]) is integrated on its own, giving ad_k, and the answer is Sum_k ad_k Prod_(j != k) (gamma - c_j)/(c_k - c_j), with gamma = gamma(x, y). On F_k the weights are 1 for k and 0 otherwise, and they are constant along the curve, so the derivative is f on every component: checked by curveAntiderivativeQ. None when a component gives no antiderivative (a certificate on one component is thrown: f is the same function there, so its integral is not elementary) or the check fails.";
integrateGeneralCurveConjugates[f_, Fxy_, y_Symbol, x_Symbol, method_String] := Module[{cfs, ads, cs, gm, F},
  cfs = generalConstantField[Fxy, y, x, True, f];
  If[!ListQ[cfs], Return[None, Module]];
  ads = Map[Function[cf, Block[{tragerAlgConstants = cf["gens"], tragerGeneralConstants = cf["general"] || TrueQ[tragerGeneralConstants],
      tragerConstantI = TrueQ[Lookup[cf, "ci", False]] || TrueQ[tragerConstantI]},
      If[Exponent[cf["F1"], y] === 1,
        (* y = r(x) on the component: a rational integrand over Q(c) *)
        With[{fr = Together[f /. y -> (y /. First[Solve[cf["F1"] == 0, y]])]},
          With[{r1 = TragerIntegrate[fr, x, method]},
            (* a rational function over a number field always has an
               elementary integral: any other result is an invariant failure *)
            If[ListQ[r1], throwInternal["ConjugateComponentRational", <|"integrand" -> fr, "result" -> r1|>], r1]]],
        generalAntiderivative[integrateGeneralCurve[f, cf["F1"], y, x, method]]]]], cfs];
  cs = #["c"] & /@ cfs; gm = cfs[[1]]["gamma"];
  F = Sum[ads[[k]] Product[If[j === k, 1, (gm - cs[[j]])/(cs[[k]] - cs[[j]])], {j, Length[cs]}], {k, Length[cs]}];
  (* the proof, component by component (tragerOption["ConjugateComponentCheck"]):
     on F_k, gamma(x, y) = c_k exactly (curveZeroQ over Q(c_k)), so F = ads_k
     there, and ads_k is an antiderivative on F_k (checked on F_k, a small
     curve and a small answer).  F_k runs over all the components, so F is
     one on Fxy.  The global check below differentiates the whole
     interpolation over the compositum of the c_k: 118 s of a 120 s budget on
     TragerIntegrateCurve[1/(x y), {y^6 - 2 (x^3 + 1)^3, y}, x] *)
  If[TrueQ[tragerOption["ConjugateComponentCheck"]] &&
     AllTrue[Range[Length[cs]], Function[k,
       curveZeroQ[Together[gm - cs[[k]]], cfs[[k]]["F1"], y] &&
       curveAntiderivativeQ[f, ads[[k]], cfs[[k]]["F1"], y, x]]],
    Return[F, Module]];
  If[curveAntiderivativeQ[f, F, Fxy, y, x], F, None]];

generalBaseMemo::usage = "generalBaseMemo holds the general records built during one Trager call (tragerDescent), keyed by the shifted curve and its field: the pieces of an integrand split by its constants (constantSplit) live on one curve and share the record.";
generalBaseMemo = <||>;

generalShiftedModel::usage = "generalShiftedModel[F, f, Fxy, y, x, z, Yv] is the curve and integrand the general engine works on: <|\"g\" -> g, \"fz\" -> fz, \"a\" -> a, \"k\" -> k, \"lc\" -> lc, \"Fm\" -> the monic model in x and lc y|> with the monic model yh = lc(x) y, the shift x = a + 1/z (a = generalShiftPoint) and yh = Yv / z^k, so that g(z, Yv) = z^(n k) Fm(a + 1/z, Yv/z^k) is monic in Yv, and fz = -f(a + 1/z, y) / z^2 (f dx = fz dz) written in z and Yv.";
generalShiftedModel[F_Association, f_, Fxy_, y_Symbol, x_Symbol, z_Symbol, Yv_Symbol] := Module[
  {n, lc, Fm, yh = Unique["yh"], fm, k, a, g},
  n = Exponent[Fxy, y];
  If[n < 2, throwInternal["generalCurveDegree"]];
  (* monic in y ([T] Ch 2): yh = lc(x) y, Fm = lc^(n-1) F(x, yh/lc) *)
  lc = Coefficient[Fxy, y, n];
  Fm = kc[F, Together[lc^(n - 1) (Fxy /. y -> yh/lc)]];
  fm = Together[f /. y -> yh/lc];
  (* yh grows at most like x^k at infinity: deg a_j <= k (n - j) *)
  k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[Fm, yh, j], x]/(n - j)], {j, 0, n - 1}]]];
  a = generalShiftPoint[Fxy, y, x, Denominator[Together[f]]];
  (* x = a + 1/z, yh = Yv / z^k: g(z, Yv) = z^(n k) Fm(a + 1/z, Yv/z^k) is   *)
  (* monic in Yv (no monic-model blow-up at z = 0), and yh = Yv z^(-k) is   *)
  (* regular over z = infinity (x = a), where z^(-k j) Yv^j is a local       *)
  (* integral basis                                                         *)
  g = kc[F, Together[z^(n k) (Fm /. {x -> a + 1/z, yh -> Yv/z^k})]];
  <|"g" -> g, "fz" -> Together[-(fm /. {x -> a + 1/z, yh -> Yv/z^k})/z^2], "a" -> a, "k" -> k, "lc" -> lc,
    "Fm" -> (Fm /. yh -> y lc)|>];

generalBaseStage[f_, Fxy_, y_Symbol, x_Symbol] := Module[
  {F = baseField[], lc, k, a, z = generalZ, Yv = generalYv, g, fz, sm, B, fe, her, r, key},
  sm = generalShiftedModel[F, f, Fxy, y, x, z, Yv];
  {g, fz, a, k, lc} = sm /@ {"g", "fz", "a", "k", "lc"};
  tragerLastAlgebraicPart = "Trager";
  (* Bronstein's lazy Hermite reduction (LazyHermite.m): over Q and Q(params),
     when the integral is algebraic, the integral basis is never built *)
  If[tragerAlgebraicPart === "BronsteinLazy" && tragerBaseOverride === None &&
     MemberQ[{"Q", "Fn"}, F["Type"]] && !fieldExtQ[F],
    With[{lz = generalLazyStage[F, g, Yv, z, fz]},
      If[lz =!= None, Return[Join[lz, {a, k, lc, Yv, z}], Module]]]];
  (* the record's variables are the fixed symbols generalZ, generalYv, so
     that the record of one curve is found again (generalBaseMemo) *)
  key = {g, k, F};
  B = If[KeyExistsQ[generalBaseMemo, key], generalBaseMemo[key],
    generalBaseMemo[key] = generalCurve[g, Yv, z, k, F]];
  If[B["dimL1"] =!= 1,
    (* not a gap but a signal: TragerIntegrateCurve catches it and integrates
       over the constant field K0 (integrateGeneralCurveK0, [T] Ch 3) *)
    Throw[tragerFail["ConstantField", "general curve not absolutely irreducible (constant field extension, [T] Ch 3)",
      <|"dimL1" -> B["dimL1"]|>], "TragerFail"]];
  (* f(x, y) dx = -f(a + 1/z, y) / z^2 dz *)
  fe = elementFromExpr[F, B, fz, Yv];
  tragerVerbose[1, "general record (CurveGeneral.m: integral basis at the shifted curve)", "monic model" -> sm["Fm"], "shift x = a + 1/z" -> a,
    "k (yh = Yv z^(-k))" -> k, "g(z, Yv)" -> g, "genus" -> B["genus"], "delta" -> B["delta"], "E" -> B["E"],
    If[tragerVerboseQ[2], Sequence @@ {"W (basis)" -> B["W"], "Md" -> B["Md"]}, Sequence @@ {}]];
  her = hermiteReduce[B, fe];
  r = her["Remainder"];
  tragerVerbose[1, "hermiteReduce (general record)", "algebraic part" -> her["Algebraic"], "remainder" -> r];
  If[!differentialRegularAtInfinityQ[F, B, r],
    (* constants taken as parameters: the certificate at s = theta first
       (Theorem GC', ConstPoint.m); the generic one proves nothing there *)
    If[generalConstPointActiveQ[B], generalConstPointCertificate[B, her["Algebraic"], r]];
    throwNonElementary["the Hermite remainder has a pole at infinity"]];
  {B, her["Algebraic"], r, a, k, lc, Yv, z}];

generalLazyStage::usage = "generalLazyStage[F, g, Yv, z, fz] is the lazy route of generalBaseStage (tragerAlgebraicPart -> \"BronsteinLazy\"): Bronstein's lazy Hermite reduction of the integrand fz (an expression in z and Yv) on the shifted curve g(z, Yv) = 0. When the remainder is zero the integral is algebraic: {B, v, r} with B the power-basis view of the curve (a general record with W = I, enough for afToY), v the algebraic part on it and r = 0 -- the integral basis is never built. None otherwise: a nonzero lazy remainder proves nothing (Chen, Du and Kauers 2021, Example 3), and the integral-basis route runs.";
generalLazyStage[F_Association, g_, Yv_Symbol, z_Symbol, fz_] := Module[{B0, fe, lr, n, I0},
  B0 = lazyPowerRecord[F, g, Yv, z];
  n = B0["m"];
  fe = lazyPowerElement[F, B0, fz, Yv];
  tragerVerbose[1, "lazy record (LazyHermite.m: power basis at the shifted curve)", "g(z, Yv)" -> g, "E" -> B0["E"]];
  lr = lazyHermiteReduce[F, B0, fe];
  tragerVerbose[1, "lazyHermiteReduce (suitable basis, RR-3562)", "suitable-basis steps" -> lr["Basis"]["Steps"],
    "module extensions" -> lr["Extensions"], "algebraic part" -> lr["Algebraic"], "remainder" -> lr["Remainder"]];
  If[!AllTrue[lr["Remainder"], rcZeroQ[F, #] &],
    tragerVerbose[1, "lazy remainder nonzero: the integral basis"];
    Return[None, Module]];
  tragerLastAlgebraicPart = "BronsteinLazy";
  I0 = IdentityMatrix[n];
  {<|"Kind" -> "General", "g" -> g, "y" -> Yv, "x" -> z, "m" -> n, "h" -> B0["h"],
     "W" -> I0, "Winv" -> I0, "tensor" -> B0["tensor0"], "delta" -> ConstantArray[0, n],
     "E" -> B0["E0"], "Md" -> B0["Md0"], "genus" -> None, "dimL1" -> 1, "Lazy" -> True|>,
   lr["Algebraic"], ConstantArray[0, n]}];

(* -------------------------------------------------------------------------- *)
(* Kauers' heuristic on a general curve ([K], KauersLogTerms.m for radical   *)
(* curves), in the ORIGINAL coordinates: in the shifted ones z = 1/(x - a)   *)
(* the places over x = infinity are affine (z = 0, where log terms have their *)
(* poles) and z = infinity has n places, so a polynomial in z and the curve   *)
(* generator with exactly the residue divisor rarely exists (1/y on          *)
(* y^3 - y = x: none, where Log[x + y] works in x).  The remainder r dz is    *)
(* written as H(x, y)/Dx(x) dx, Dx squarefree; the residue value at a place  *)
(* over a root of Dx is (H/Dx')(P), and for an irreducible factor q of the    *)
(* residue polynomial                                                         *)
(*     J_q = < F(x, y), Dx(x), H - Z Dx', q(Z) >   in Q[x, y, Z]               *)
(* (lex, x > y > Z).  The least k with J_q^k principal modulo <F, q>          *)
(* (kauersPrincipal) gives (1/k) RootSum[q, # Log[p(x, y, #)] &].  Nothing     *)
(* guarantees it closes (places at infinity are not looked at): it is checked *)
(* exactly in the record by traces and declines otherwise -- never a          *)
(* certificate.  Over Q only (no constants).                                   *)
(* -------------------------------------------------------------------------- *)

generalKauersLogPart::usage = "generalKauersLogPart[B, r, Y, orig] is the logarithmic part of the Hermite remainder r on the general record B by Kauers' heuristic (see above), orig = <|\"F\", \"x\", \"y\", \"a\", \"k\", \"lc\"|> the original curve and the shift; log-term expressions in the original x and y, checked exactly; a Decline when the heuristic does not close (or with constants or parameters).";
tragerOption["ParamGeneralKauers"] = True;
tragerOption["ParamGeneralKauersFallback"] = True;
(* over Q: the same budgeted heuristic with Trager's construction behind it
   (integrateGeneralCurve); False: the heuristic alone, the former route *)
tragerOption["GeneralKauersFallback"] = True;
generalKauersLogPart[B_Association, r_List, Y_Symbol, orig_Association] := Module[
  {F0 = baseField[], z = B["x"], Yv = B["y"], x = orig["x"], y = orig["y"], Fxy = orig["F"], a = orig["a"], k = orig["k"], lc = orig["lc"],
   toX, toZ, h, H, Dx, Z = Unique["Z"], R, facs, terms = {}, acc},
  (* over Q or Q(params) (TRAGER_PARAMETERS section 31): the Groebner bases
     are taken over the coefficient field (groebnerLex, CoefficientDomain ->
     RationalFunctions), the least principal power is read at a
     specialisation first (kauersSpecializedPower), and the candidate is
     verified exactly over Q(params) as over Q.  Constant fields other than
     these keep the decline *)
  If[!MemberQ[{"Q", "Fn"}, F0["Type"]] || fieldExtQ[F0] || tragerAlgConstants =!= {} || TrueQ[tragerConstantI] ||
     (F0["Type"] === "Fn" && !TrueQ[tragerOption["ParamGeneralKauers"]]),
    throwDecline["Kauers' heuristic on a general curve: over Q or Q(params) only"]];
  toX = {Yv -> (x - a)^(-k) lc y, z -> 1/(x - a)};
  toZ = {x -> a + 1/z, y -> Yv/(z^k (lc /. x -> a + 1/z))};
  (* r dz = h dx, dz/dx = -1/(x - a)^2 *)
  h = Together[-(afToY[B, r, Yv] /. toX)/(x - a)^2];
  H = Expand[Numerator[h]]; Dx = Expand[Denominator[h]];
  If[!FreeQ[Dx, y], throwDecline["Kauers' heuristic: the remainder in x has an algebraic denominator"]];
  If[Exponent[PolynomialGCD[Dx, D[Dx, x]], x] > 0, throwDecline["Kauers' heuristic: the remainder in x is not squarefree"]];
  (* the residues at the affine places of the x-plane: Res_x(Norm(Z Dx' - H), Dx) *)
  (* over Q(params) factor by factor in Dx (Lemma F, residueFromNorm): the
     squarefree part of the product is the lcm of the parts *)
  R = If[tragerParams =!= {} && TrueQ[tragerOption["ResidueNormByFactors"]],
    With[{nz = Expand[Resultant[Expand[Z D[Dx, x] - H], Fxy, y]]},
      Expand[Fold[PolynomialLCM, 1,
        Table[With[{Si = Expand[Resultant[nz, fc[[1]], x]]},
            If[Si === 0, 0, Times @@ (First /@ Select[FactorSquareFreeList[Si], !FreeQ[#[[1]], Z] &])]],
          {fc, Select[FactorList[Dx], !FreeQ[#[[1]], x] &]}]]]],
    Expand[Resultant[Resultant[Expand[Z D[Dx, x] - H], Fxy, y], Dx, x]]];
  If[R === 0, throwDecline["Kauers' heuristic: residue resultant vanishes"]];
  R = Expand[R/Z^Exponent[R, Z, Min]];
  facs = tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &]);
  If[facs === {}, throwDecline["Kauers' heuristic: no residues at affine places"]];
  Do[
    Module[{base = {Fxy, q}, J, Jk, kk = 1, p = None, k0 = 1},
      (* over Q(params): the least power at a specialisation first, as for
         radical curves (kauersLogTerms) -- none there is a decline at once *)
      If[tragerParams =!= {} && TrueQ[tragerOption["KauersSpecializedScreen"]],
        k0 = kauersSpecializedPower[{Fxy, Dx, H - Z D[Dx, x], q}, base, {x, y, Z}];
        If[k0 === None, throwDecline["Kauers' heuristic: no principal power of the residue ideal (at a specialisation of the parameters)"]];
        If[!IntegerQ[k0], k0 = 1]];
      J = groebnerLex[{Fxy, Dx, H - Z D[Dx, x], q}, {x, y, Z}];
      Jk = J;
      While[p === None && kk <= tragerOption["KauersMaxPower"],
        p = If[kk < k0, None, kauersPrincipal[Jk, base, {x, y, Z}]];
        If[p === None,
          kk++;
          Jk = groebnerLex[Join[Flatten[Outer[Times, Jk, J]], base], {x, y, Z}]]];
      If[p === None, throwDecline["Kauers' heuristic: no principal power of the residue ideal"]];
      AppendTo[terms, {q, kk, p}]],
    {q, facs}];
  (* r - Sum_q (1/k) Tr(gamma p'/p) in the record, exactly *)
  acc = r;
  Do[
    With[{q = tm[[1]], kk = tm[[2]], pz = Together[tm[[3]] /. toZ]},
      If[Exponent[q, Z] === 1,
        With[{gm = -Coefficient[q, Z, 0]},
          With[{pe = elementFromExpr[F0, B, pz /. Z -> gm, Yv]},
            acc = afMinus[F0, acc, afScale[F0, gm/kk, afTimes[F0, B, afD[F0, B, pe], rationalElementInverse[F0, B, pe]]]]]],
        With[{fr = kauersFieldOfRoot[q, Z]},
          With[{K = fr["F"], gm = fr["gamma"]},
            With[{pe = elementFromExpr[K, B, pz /. Z -> gm, Yv]},
              acc = afMinus[F0, acc, generalTraceToQ[K,
                afScale[K, gm/kk, afTimes[K, B, afD[K, B, pe], rationalElementInverse[K, B, pe]]]]]]]]]],
    {tm, terms}];
  If[!afZeroQ[F0, acc], throwDecline["Kauers' heuristic: logarithmic part incomplete"]];
  Map[Function[tm, With[{q = tm[[1]], kk = tm[[2]], p = tm[[3]]},
      If[Exponent[q, Z] === 1,
        {-Coefficient[q, Z, 0]/kk, Together[p /. Z -> -Coefficient[q, Z, 0]]},
        {1/kk, RootSum[Function[Evaluate[q /. Z -> Slot[1]]], Function[Evaluate[Slot[1] Log[p /. Z -> Slot[1]]]]], "RootSum"}]]],
    terms]];

generalAntiderivative::usage = "generalAntiderivative[res] is the expression v + Sum coef Log[arg] + Sum coef RootSum[...] of an integrateGeneralCurve result.";
generalAntiderivative[res_Association] := res["Algebraic"] +
  Total[If[Length[#] === 3, #[[1]] #[[2]], #[[1]] Log[#[[2]]]] & /@ res["Logs"]];
