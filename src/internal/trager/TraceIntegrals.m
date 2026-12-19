(* ::Package:: *)

(* ========================================================================== *)
(* TraceIntegrals.m -- the logarithmic part from the trace integrals,          *)
(*                     T. Combot, "Elementary Integration of Superelliptic     *)
(*                     Integrals", ISSAC '21 [C], Theorem 1 and               *)
(*                     ElementaryIntegrate (pp. 105-106).                     *)
(*                                                                            *)
(* Where it runs.  tragerLogPart (Pipeline.m), radical engine, positive genus, *)
(* constant field Q, after the per-orbit construction (tragerOrbitLogTerms)    *)
(* has failed and before the Q-basis construction over the splitting field   *)
(* (tragerBasisLogPart).  Option tragerOption["TraceIntegralLogPart"].        *)
(* The same step runs on the general engine (generalLogPart, GeneralPipeline.m;*)
(* generalTraceIntegralLogPart at the end of this file): its record is any    *)
(* plane curve, so the whole-curve route of a square root (wholeCurveIntegral, *)
(* Pipeline.m) has it too.  The linear system (traceIntegralSystem) and the    *)
(* expressions (traceIntegralExpressions) are shared; only the divisors and   *)
(* their generators come from each engine's own ideal arithmetic.             *)
(*                                                                            *)
(* The divisors.  For an irreducible factor q of the residue polynomial R      *)
(* (degree n, root gamma, K = Q(gamma)) and g = gamma^j, the functional        *)
(*     lambda_{q,j}(alpha) = Tr_{L/Q}(alpha gamma^j)/[L : Q]                   *)
(* (L the splitting field) is Q-linear on the span of the residues and         *)
(* constant on the roots of each irreducible factor f of R over K:            *)
(*     lambda_{q,j}(f) = Tr_{K/Q}(gamma^j s_f)/(n deg f),  s_f the root sum.   *)
(* Its divisor D_{q,j} = Sum_f lambda_{q,j}(f) Delta(f) is defined over K and  *)
(* has degree lambda(Sum of all residues) = 0, so it needs no reference place: *)
(* these are the trace divisors of the trace certificate (traceCertificateAt;  *)
(* the book's Prop 11.6.1), already correctly compensated.  If the integral is *)
(* elementary every one of them is torsion ([C] Prop 3).  With b = sigma       *)
(* lambda primitive integral, N b-divisor = div(Prod u^e) (torsionOrderSpec,   *)
(* generatorTerms), the differential                                          *)
(*     eta_{q,j}(gamma) = (1/(sigma N)) Sum e du/u                             *)
(* has residue lambda_{q,j}(res_P) at every place P and no other pole.         *)
(*                                                                            *)
(* The combination.  Look for polynomials c_{q,j}(Z) = Sum_s a_{q,j,s} Z^s,     *)
(* a rational, with                                                           *)
(*     Phi = Sum_{q,j} Sum_{q(gamma) = 0} c_{q,j}(gamma) eta_{q,j}(gamma)       *)
(* (a RootSum over q, defined over Q) having residue alpha at every place with *)
(* residue alpha ([C]'s "Ints", step 3: conjugate sums alpha^s T_{i,j}).  The  *)
(* condition E(alpha) = Res(Phi) - alpha = 0 is Galois-equivariant, so it      *)
(* holds at every root of a Q-factor q' of R iff Tr_{Q(alpha)/Q}(alpha^i       *)
(* E(alpha)) = 0 for i < deg q' (the trace form is nondegenerate).  Summed     *)
(* over the roots alpha' of q' and gamma of q this is                          *)
(*     Sum_{q,j,s} a_{q,j,s} Tr_{K/Q}(gamma^s Sum_{f | q'} lambda_{q,j}(f)      *)
(*         p_i(f)) = p_{i+1}(q'),                                             *)
(* p_i the i-th power sum of the roots: deg R rational equations, computed     *)
(* from the factors of R over each K -- no splitting field.  The basic         *)
(* solution of the row-reduced system (free unknowns zero) uses at most deg R  *)
(* unknowns; generators are computed only for the divisors it uses.           *)
(*                                                                            *)
(* Soundness.  The answer is returned only when the exact residual             *)
(* r - Phi (traceIntegralResidual: every log derivative over K, traced down to *)
(* Q coordinatewise) is zero; the caller's final antiderivative check follows. *)
(* Anything else -- no solution, a divisor without a principal multiple, an    *)
(* order that does not come out, a nonzero residual, any throw inside -- is    *)
(* $Failed, never a verdict: the former route (the Q-basis construction over   *)
(* the splitting field) runs unchanged.                                       *)
(*                                                                            *)
(* Completeness.  [C] Thm 1: when R is generic (each factor's Galois group the *)
(* full wreath product Z_k wr S_d, or any 2-transitive group) the residue      *)
(* vector lies in the span of the conjugate sums of the trace integrals, so    *)
(* the system is solvable; for an elementary integral every trace divisor is   *)
(* torsion and the residual is zero.  [C] proves it over K containing the k-th *)
(* roots of unity; over Q the trace functionals over Q(gamma) for every factor *)
(* q are what is used here.  Otherwise (a smaller, non-2-transitive group) it  *)
(* is a heuristic: it either answers, verified, or falls through.             *)
(*                                                                            *)
(* Scope.  Constant field Q.  Over Q(parameters) the step is not taken: the   *)
(* factor divisors need ideals over Q(a)(gamma), and on the witness            *)
(* D[RootSum[Z^3 + a Z + 1, # Log[y - 5 - #(x - 3)] &]], y^2 = x^3 - 2 (now    *)
(* Trager:logpart in 3.6 s), the ideal of one quadratic factor over            *)
(* Q(a)(gamma) took 16.8 s and that of the cubic factor over Q(a) over 60 s.   *)
(* Below degree tragerOption["TraceIntegralMinDegree"] (4) of every factor of  *)
(* R the Q-basis construction keeps the lead (measured; see the option).       *)
(*                                                                            *)
(* (Not used here: with the system solvable and every u exact, a nonzero       *)
(* residual is itself a holomorphic differential -- two solutions differ by a  *)
(* dlog combination with zero residues, which is zero -- so it would prove     *)
(* non-elementarity; this step leaves every verdict to the complete route.)    *)
(* ========================================================================== *)

tragerOption["TraceIntegralLogPart"] = True;
(* the trace integrals are taken when some factor of R has degree at least
   this: below it the splitting field is small (degree <= 6 per factor) and
   the Q-basis construction's answer was the faster END TO END -- 4.0, 12.1,
   5.3 s against 23.1, 21.6, 43.5 s on three cubic witnesses, where the trace
   construction itself took about 1 s and the rest went to presenting a cubic
   RootSum in radicals (RootSumPresent.m).  From degree 4 on the trace
   integrals win by 3x to over 70x (TRAGER_PLAN.md, "The log part from the
   trace integrals").  A choice of construction order, not a limit: the
   Q-basis construction is complete. *)
tragerOption["TraceIntegralMinDegree"] = 4;

traceIntegralLogPart::usage = "traceIntegralLogPart[ctx, r, Y] is the logarithmic part of the remainder r from the trace integrals ([C] Combot 2021, Theorem 1; see the header of TraceIntegrals.m): the trace divisors D_{q,j} over Q(gamma) of every irreducible factor q of R, their generators, and polynomial weights c_{q,j} found by a rational linear system so that Sum_{q,j} RootSum[q, c_{q,j}(#) eta_{q,j}(#)] has the residues of r. Returned (log-term expressions, Pipeline format) only when the exact residual is zero; $Failed otherwise -- never a verdict. Radical engine, positive genus, constant field Q (not over Q(parameters): see TRAGER_PLAN.md); tragerOption[\"TraceIntegralLogPart\"] -> False disables it.";
traceIntegralLogPart[ctx_Association, r_List, Y_Symbol] := Module[{res},
  If[!TrueQ[tragerOption["TraceIntegralLogPart"]] || ctx["genus"] === 0 || tragerParams =!= {} ||
     tragerAlgConstants =!= {} || TrueQ[tragerConstantI] || TrueQ[tragerGeneralConstants],
    Return[$Failed, Module]];
  If[Max[Exponent[#[[1]], ctx["Z"]] & /@ tragerFactorList[ctx["R"]]] < tragerOption["TraceIntegralMinDegree"],
    Return[$Failed, Module]];
  tragerVerbose[1, "log part from the trace integrals (traceIntegralLogPart, Combot 2021 Thm 1)",
    "the trace divisors over the field of one residue, combined by a rational linear system"];
  res = catchTrager[traceIntegralLogTerms[ctx, r, Y]];
  If[tragerFailQ[res] || res === $Failed,
    tragerVerbose[1, "trace integrals: no answer (the former route follows)", "reason" -> res];
    tragerNoteRoute["TraceIntegralFailed"];
    Return[$Failed, Module]];
  tragerNoteRoute["TraceIntegral"];
  res];

traceFieldData::usage = "traceFieldData[ctx, q, qs] is the data of one irreducible factor q of R for traceIntegralLogTerms: the field K = Q(gamma) (gamma = t, or the rational root), the factors f of every q' in qs over K (traceFactorsOverField), the index of the q' each f divides, its power sums p_0 .. p_(D-1) (D the largest degree in qs), and the trace functionals lambda_j (j < deg q) as vectors over the factors.";
traceFieldData[ctx_Association, q_, qs_List] := Module[
  {Z = ctx["Z"], t = Unique["Trager`Private`tq"], n, K, gamma, facs, owner, D, psums, lams},
  n = Exponent[q, Z];
  If[n === 1,
    K = baseField[]; gamma = -Coefficient[q, Z, 0]; facs = qs,
    K = fieldNF[t, q /. Z -> t, None]; gamma = t;
    facs = traceFactorsOverField[K, gamma, qs, Z, residueSymmetry[ctx["R"], Z]]];
  owner = Table[
    SelectFirst[Range[Length[qs]], kc[K, kRem[K, kc[K, qs[[#]]], f, Z]] === 0 &, 0],
    {f, facs}];
  If[MemberQ[owner, 0], throwInternal["TraceIntegralFactorOwner", <|"q" -> q|>]];
  D = Max[Exponent[#, Z] & /@ qs];
  psums = traceIntegralPowerSums[K, #, Z, D] & /@ facs;
  lams = Table[
    Table[With[{d = Exponent[f, Z]}, kTrace[K, kc[K, gamma^j (-Coefficient[f, Z, d - 1])]]/(n d)], {f, facs}],
    {j, 0, n - 1}];
  lams = Map[Together, lams, {2}];
  <|"q" -> q, "n" -> n, "K" -> K, "gamma" -> gamma, "facs" -> facs, "owner" -> owner, "psums" -> psums, "lams" -> lams,
    "divs" -> (traceDivisorVector /@ lams)|>];

traceDivisorVector::usage = "traceDivisorVector[lam] is {b, sigma} with b a primitive integral vector and lam = b/sigma (sigma a nonzero rational), the divisor Sum_f b_f Delta(f) of the trace functional lam; None when lam is zero.";
traceDivisorVector[lam_List] := Module[{k0, ratio, b},
  k0 = SelectFirst[Range[Length[lam]], lam[[#]] =!= 0 &, 0];
  If[k0 === 0, Return[None, Module]];
  ratio = Together[lam/lam[[k0]]];
  If[!AllTrue[ratio, rationalNumberQ], Return[None, Module]];
  b = ratio LCM @@ (Denominator /@ ratio);
  b = b/(GCD @@ b);
  {b, Together[b[[k0]]/lam[[k0]]]}];

traceIntegralPowerSums::usage = "traceIntegralPowerSums[K, f, Z, D] is {p_0, ..., p_D} for the monic f(Z) over K, p_i the i-th power sum of its roots (Newton's identities, each reduced in K).";
traceIntegralPowerSums[K_Association, f_, Z_Symbol, D_Integer] := Module[{d = Exponent[f, Z], c, p},
  c[k_] := If[k < 0, 0, kc[K, Coefficient[f, Z, k]]];
  p = {d};
  Do[AppendTo[p, kc[K, -i c[d - i] - Sum[c[d - m] p[[i - m + 1]], {m, 1, i - 1}]]], {i, 1, D}];
  p];

traceIntegralSystem::usage = "traceIntegralSystem[data, qs, Z] is the rational linear system of the trace integrals (see the header) for the factor data of traceFieldData, one per q in qs: {cols, sol}, cols the unknowns {iq, j, s} (factor, nonzero functional, power of gamma) and sol the basic solution of traceSolve; $Failed when there is no unknown or the system is inconsistent (the residues are not in the span: R not generic). Shared by the radical engine (traceIntegralLogTerms) and the general engine (generalTraceIntegralTerms): the system reads only the fields, the factors of R over them and the functionals.";
traceIntegralSystem[data_List, qs_List, Z_Symbol] := Module[{cols = {}, rows = {}, rhs = {}, sol},
  (* the unknowns a_{q,j,s}: one per factor q, nonzero functional j, power s *)
  Do[
    With[{dq = data[[iq]]},
      Do[If[dq["divs"][[j + 1]] =!= None,
           Do[AppendTo[cols, {iq, j, s}], {s, 0, dq["n"] - 1}]],
        {j, 0, dq["n"] - 1}]],
    {iq, Length[data]}];
  If[cols === {}, Return[$Failed, Module]];
  (* the equations: for each Q-factor q' of R and i < deg q' *)
  Do[
    With[{qq = qs[[ip]], dqq = Exponent[qs[[ip]], Z]},
      Do[
        AppendTo[rows, Table[
          With[{dq = data[[col[[1]]]], j = col[[2]], s = col[[3]]},
            kTrace[dq["K"], kc[dq["K"], dq["gamma"]^s Sum[
              If[dq["owner"][[k]] === ip, dq["lams"][[j + 1, k]] dq["psums"][[k, i + 1]], 0],
              {k, Length[dq["facs"]]}]]]],
          {col, cols}]];
        AppendTo[rhs, traceIntegralPowerSums[baseField[], qq, Z, dqq][[i + 2]]],
        {i, 0, dqq - 1}]],
    {ip, Length[qs]}];
  sol = traceSolve[rows, rhs];
  If[sol === $Failed,
    tragerVerbose[1, "trace integrals: the residues are not in the span (R not generic)", "unknowns" -> Length[cols], "equations" -> Length[rows]];
    Return[$Failed, Module]];
  tragerVerbose[1, "trace integrals: the linear system", "unknowns a_{q,j,s}" -> Length[cols], "equations" -> Length[rows],
    "nonzero in the basic solution" -> Count[sol, c_ /; c =!= 0]];
  {cols, sol}];

traceIntegralLogTerms::usage = "traceIntegralLogTerms[ctx, r, Y] does the work of traceIntegralLogPart; $Failed when it has no answer.";
traceIntegralLogTerms[ctx0_Association, r_List, Y_Symbol] := Module[
  {ctx = withFrameAlpha[ctx0], Z = ctx0["Z"], B = ctx0["B"], qs, data, cols, sol, sys,
   used, logs = {}, acc, exprs = {}},
  qs = SortBy[tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[ctx["R"]], !FreeQ[#[[1]], Z] &]), Exponent[#, Z] &];
  data = traceFieldData[ctx, #, qs] & /@ qs;
  sys = traceIntegralSystem[data, qs, Z];
  If[sys === $Failed, Return[$Failed, Module]];
  {cols, sol} = sys;
  (* the divisors used, each with its weight polynomial c_{q,j}(Z) *)
  used = GatherBy[Select[Transpose[{cols, sol}], #[[2]] =!= 0 &], {#[[1, 1]], #[[1, 2]]} &];
  Do[
    Module[{iq = grp[[1, 1, 1]], j = grp[[1, 1, 2]], dq, K, b, sigma, spec, octx, Nn, terms, cpoly},
      dq = data[[iq]]; K = dq["K"];
      {b, sigma} = dq["divs"][[j + 1]];
      spec = <|"facs" -> dq["facs"], "Z" -> Z, "b" -> b, "ref" -> None|>;
      octx = Join[ctx, <|"F" -> K, "residues" -> {}, "refc" -> None, "facs" -> dq["facs"]|>];
      Nn = torsionOrderSpec[octx, spec];
      terms = generatorTerms[octx, spec, Nn];
      tragerVerbose[1, "trace divisor D_{q,j} (traceIntegralLogTerms)", "q" -> dq["q"], "j" -> j, "b" -> b, "order N" -> Nn,
        "generator" -> If[terms === $Failed, "none: N D is not principal", Length[terms]]];
      If[terms === $Failed, throwDecline["trace integrals: a trace divisor has no principal multiple"]];
      cpoly = Sum[c[[2]] Z^c[[1, 3]], {c, grp}];
      logs = Join[logs, {iq, kc[K, (cpoly /. Z -> dq["gamma"]) #[[1]]/(sigma Nn)], #[[2]]} & /@ terms]],
    {grp, used}];
  If[logs === {}, Return[$Failed, Module]];
  (* the exact residual r - Phi *)
  acc = r;
  Do[acc = afMinus[baseField[], acc, traceIntegralTrace[data[[lg[[1]]]], B, lg[[2]], lg[[3]]]], {lg, logs}];
  If[!afZeroQ[baseField[], acc],
    tragerVerbose[1, "trace integrals: the residual is not zero (no answer here)", "terms" -> Length[logs]];
    Return[$Failed, Module]];
  tragerVerbose[1, "verification: r - Sum RootSum[q, c(#) eta(#)] = 0 exactly (traceIntegralTrace)", "log terms" -> Length[logs]];
  traceIntegralExpressions[data, logs, B, Z, Y]];

traceIntegralExpressions::usage = "traceIntegralExpressions[data, logs, B, Z, Y] presents the log terms {iq, c, u} of the trace integrals (c over the field of factor iq, u a function-field element on the record B) as log-term expressions in x and Y: {c, u} for a rational residue factor, one {1, RootSum[q, Function[Sum c(#) Log[u(#)]]], \"RootSum\"} per factor q of degree >= 2. Radical and general records alike (afToY).";
traceIntegralExpressions[data_List, logs_List, B_Association, Z_Symbol, Y_Symbol] := Module[{exprs = {}},
  Do[
    With[{dq = data[[iq]], mine = Select[logs, #[[1]] === iq &]},
      If[mine =!= {},
        If[dq["n"] === 1,
          exprs = Join[exprs, {#[[2]], Together[afToY[B, #[[3]], Y]]} & /@ mine],
          (* the slot is put in after the body is built: a Slot[1] written
             inside a pure function would be that function's own argument *)
          With[{t = dq["K"]["t"]},
            With[{qf = dq["q"] /. Z -> Slot[1],
                  body = Total[Function[lg, lg[[2]] Log[Together[afToY[B, lg[[3]], Y]]]] /@ mine] /. t -> Slot[1]},
              AppendTo[exprs, {1, RootSum[Function[qf], Function[body]], "RootSum"}]]]]]],
    {iq, Length[data]}];
  exprs];

traceSolve::usage = "traceSolve[A, b] is a solution of A a = b over the rationals (every entry put through Together, so the zero test is exact), the free unknowns zero -- at most Length[b] nonzero entries; $Failed when the system is inconsistent.";
traceSolve[A_List, b_List] := Module[{M, m, n, r = 1, piv = {}, p, tmp, sol},
  M = Map[Together, Join[A, List /@ b, 2], {2}];
  m = Length[M]; n = Length[First[M]] - 1;
  Do[
    If[r > m, Break[]];
    p = SelectFirst[Range[r, m], M[[#, c]] =!= 0 &, 0];
    If[p > 0,
      tmp = M[[r]]; M[[r]] = M[[p]]; M[[p]] = tmp;
      M[[r]] = Together /@ (M[[r]]/M[[r, c]]);
      Do[If[i =!= r && M[[i, c]] =!= 0, M[[i]] = Together /@ (M[[i]] - M[[i, c]] M[[r]])], {i, m}];
      AppendTo[piv, c]; r++],
    {c, n}];
  If[AnyTrue[Range[r, m], M[[#, n + 1]] =!= 0 &], Return[$Failed, Module]];
  sol = ConstantArray[0, n];
  Do[sol[[piv[[k]]]] = M[[k, n + 1]], {k, Length[piv]}];
  sol];

traceIntegralTrace::usage = "traceIntegralTrace[dq, B, c, u] is Sum_{q(gamma) = 0} c(gamma) u'(gamma)/u(gamma) as an element over the base field: c du/u formed over K = Q(gamma) (rationalElementInverse) and traced down coordinatewise (Tr_{K/Q} of the numerator over K, the denominator being over Q); for a linear q, c du/u itself.";
traceIntegralTrace[dq_Association, B_Association, c_, u_List] := Module[{K = dq["K"], L, t, mu, d, tr},
  L = afScale[K, c, afTimes[K, B, afD[K, B, u], rationalElementInverse[K, B, u]]];
  If[!fieldExtQ[K], Return[L, Module]];
  t = K["t"]; mu = K["mu"]; d = Exponent[mu, t];
  tr = Table[kTrace[K, t^j], {j, 0, d - 1}];
  Table[
    With[{nd = rcNumDen[K, L[[i]]]},
      If[!FreeQ[nd[[2]], t], throwInternal["TraceIntegralDenominatorOverK"]];
      Together[(PadRight[CoefficientList[nd[[1]], t], d] . tr)/nd[[2]]]],
    {i, B["m"]}]];

(* -------------------------------------------------------------------------- *)
(* The trace integrals on a general record (GeneralPipeline.m, generalLogPart).*)
(*                                                                            *)
(* The same construction on the general engine's record B (an integral basis  *)
(* of any plane curve over Q): the fields, the factors of R over them and the  *)
(* functionals are traceFieldData's, the system traceIntegralSystem's.  Only  *)
(* the divisors differ: D_{q,j} = Sum_f b_f Delta(f), Delta(f) the residue     *)
(* divisor of a whole factor f of R over K (residueFactorIdeal, as the general *)
(* trace certificate forms it), its only possible order N from two good primes *)
(* (generalTorsionOrder) and a generator of N D (principalGenerator).         *)
(* Before this the general engine went from a failed orbit attempt to the    *)
(* Q-basis construction over the splitting field: the whole-curve route of a  *)
(* square root (R4-E02, wholeCurveGate2Q) took 537 s and gave 28,103 leaves   *)
(* on D[RootSum[Z^4 + Z + 1, # Log[y - 5 - #(x - 3)] &]], y^2 = x^3 - 2, where *)
(* the component route, with the trace integrals, took 3.2 s.                *)
(* An answer only after a zero exact residual; anything else -- an infinite  *)
(* order included -- is $Failed and no verdict: the certificate and the       *)
(* Q-basis construction follow unchanged.                                    *)
(* -------------------------------------------------------------------------- *)

generalTraceIntegralLogPart::usage = "generalTraceIntegralLogPart[B, r, Dn, G, nrm, R, Z, Y] is the logarithmic part of the Hermite remainder r on the general record B (positive genus, constant field Q) from the trace integrals (Combot 2021, Thm 1; see TraceIntegrals.m): the trace divisors over Q(gamma) of every irreducible factor of R (residueFactorIdeal), their orders by two good primes and generators, combined by traceIntegralSystem. Log-term expressions in B[\"x\"] and Y (generalLogPart format) only when the exact residual is zero; $Failed otherwise -- never a verdict. tragerOption[\"TraceIntegralLogPart\"] -> False disables it; tragerOption[\"TraceIntegralMinDegree\"] applies as on the radical engine.";
generalTraceIntegralLogPart[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol, Y_Symbol] := Module[{res},
  If[!TrueQ[tragerOption["TraceIntegralLogPart"]] || B["genus"] === 0 || tragerParams =!= {} ||
     tragerAlgConstants =!= {} || TrueQ[tragerConstantI] || TrueQ[tragerGeneralConstants] ||
     KeyExistsQ[B, "NF"] || baseField[]["Type"] =!= "Q",
    Return[$Failed, Module]];
  If[Max[Exponent[#[[1]], Z] & /@ tragerFactorList[R]] < tragerOption["TraceIntegralMinDegree"],
    Return[$Failed, Module]];
  tragerVerbose[1, "log part from the trace integrals (general record, generalTraceIntegralLogPart)",
    "the trace divisors over the field of one residue, combined by a rational linear system"];
  res = catchTrager[generalTraceIntegralTerms[B, r, Dn, G, nrm, R, Z, Y]];
  If[tragerFailQ[res] || res === $Failed,
    tragerVerbose[1, "trace integrals (general): no answer (the former route follows)", "reason" -> res];
    tragerNoteRoute["TraceIntegralFailed"];
    Return[$Failed, Module]];
  tragerNoteRoute["TraceIntegral"];
  res];

generalTraceIntegralTerms::usage = "generalTraceIntegralTerms[B, r, Dn, G, nrm, R, Z, Y] does the work of generalTraceIntegralLogPart; $Failed when it has no answer (a NonElementary throw of the order search is caught by the caller and is no verdict there).";
generalTraceIntegralTerms[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol, Y_Symbol] := Module[
  {F0 = baseField[], x = B["x"], m = B["m"], qs, data, sys, cols, sol, disc, used, logs = {}, acc, ideals = <||>, mdss = <||>},
  qs = SortBy[tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &]), Exponent[#, Z] &];
  data = traceFieldData[<|"Z" -> Z, "R" -> R|>, #, qs] & /@ qs;
  sys = traceIntegralSystem[data, qs, Z];
  If[sys === $Failed, Return[$Failed, Module]];
  {cols, sol} = sys;
  disc = generalCurveDiscriminant[F0, B];
  used = GatherBy[Select[Transpose[{cols, sol}], #[[2]] =!= 0 &], {#[[1, 1]], #[[1, 2]]} &];
  Do[
    Module[{iq = grp[[1, 1, 1]], j = grp[[1, 1, 2]], dq, K, BK, b, sigma, deltas, degs, ctx, Ib, Nn = 1, u, cpoly},
      dq = data[[iq]]; K = dq["K"]; BK = generalRecordIn[K, B];
      {b, sigma} = dq["divs"][[j + 1]];
      (* the residue divisors of the factors over K, once per field *)
      If[!KeyExistsQ[ideals, iq],
        ideals[iq] = Table[
          With[{Df = residueFactorSupport[K, BK, nrm, Dn, kMonic[K, kc[K, f], Z], Z]},
            residueFactorIdeal[K, BK, G, Dn, Df, kMonic[K, kc[K, f], Z], Z,
              If[kDeg[K, kGCD[K, Df, kc[K, disc], x], x] <= 0, 1, m]]],
          {f, dq["facs"]}]];
      deltas = ideals[iq];
      degs = idealNormDegree[K, BK, #] & /@ deltas;
      If[b . degs =!= 0, throwInternal["generalTraceIntegralDegree", <|"b" -> b, "degs" -> degs|>]];
      Ib = idealUnit[BK];
      Do[If[b[[k]] =!= 0, Ib = idealTimes[K, BK, Ib, idealPower[K, BK, deltas[[k]], b[[k]]]]], {k, Length[b]}];
      u = principalGenerator[K, BK, Ib];
      If[u === None,
        ctx = <|"B" -> B, "r" -> r, "Dn" -> Dn, "K" -> K, "polys" -> (kMonic[K, kc[K, #], Z] & /@ dq["facs"]),
                "R" -> R, "Z" -> Z, "degs" -> degs|>;
        If[!KeyExistsQ[mdss, iq], mdss[iq] = generalGoodPrimes[ctx, 2]];
        Nn = generalTorsionOrder[ctx, mdss[iq], b];
        u = If[Nn > 1, principalGenerator[K, BK, idealPower[K, BK, Ib, Nn]], None]];
      tragerVerbose[1, "trace divisor D_{q,j} (general, generalTraceIntegralTerms)", "q" -> dq["q"], "j" -> j, "b" -> b,
        "order N" -> Nn, "generator" -> If[u === None, "none: N D is not principal", u]];
      If[u === None, throwDecline["trace integrals (general): a trace divisor has no principal multiple"]];
      cpoly = Sum[c[[2]] Z^c[[1, 3]], {c, grp}];
      AppendTo[logs, {iq, kc[K, (cpoly /. Z -> dq["gamma"])/(sigma Nn)], u}]],
    {grp, used}];
  If[logs === {}, Return[$Failed, Module]];
  (* the exact residual r - Phi *)
  acc = r;
  Do[acc = afMinus[F0, acc, traceIntegralTrace[data[[lg[[1]]]], B, lg[[2]], lg[[3]]]], {lg, logs}];
  If[!afZeroQ[F0, acc],
    tragerVerbose[1, "trace integrals (general): the residual is not zero (no answer here)", "terms" -> Length[logs]];
    Return[$Failed, Module]];
  tragerVerbose[1, "verification (general): r - Sum RootSum[q, c(#) eta(#)] = 0 exactly", "log terms" -> Length[logs]];
  traceIntegralExpressions[data, logs, B, Z, Y]];
