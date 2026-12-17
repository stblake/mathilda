(* ::Package:: *)

(* ========================================================================== *)
(* Pipeline.m -- BertrandIntegrate: model, Hermite reduction, residues,       *)
(*               torsion orders, log part, reassembly and verification        *)
(*               ([Be] Sec 2.2, HypInt).                                      *)
(*                                                                            *)
(* Each component is verified exactly before it is used (the norm identity   *)
(* of every generator, the residual of the log part in K(x)); the reassembled *)
(* antiderivative is checked once more with Trager's antiderivativeQ          *)
(* (PossibleZeroQ, no numeric fallback), and a failure there is an internal   *)
(* error -- a decline, never an answer.                                       *)
(* ========================================================================== *)

btCore::usage = "btCore[F0, B, f, x] integrates B(x) w dx on w^2 = f (squarefree, deg f = 2g + 1 >= 3) over the base field F0 (Q, or Q(theta) = fieldNF[s, mu, theta]): <|\"U\" -> u (over F0), \"Logs\" -> {{c, u_i, v_i}, ...}, \"F\" -> residue field L|> with the integral u w + Sum c Log[(u_i + v_i w)/(u_i - v_i w)] (c, u_i, v_i over L), or throws.";
btCore[F0_Association, B_, f_, x_Symbol] := Module[{her, P, Q, res, orders, logs, Z, R, orb},
  her = btHermite[F0, B, f, x];
  P = her["P"]; Q = her["Q"];
  If[P === 0, Return[<|"U" -> her["U"], "Logs" -> {}, "Orbits" -> {}, "F" -> F0, "F0" -> F0, "base" -> None|>, Module]];
  If[btDeg[Q, x] <= 0,
    throwNonElementary["the Hermite remainder is a nonzero holomorphic differential (first kind)", <|"P" -> P|>]];
  (* over Q with a large field of all residues (product of the factorials of
     the factor degrees of R above btOption["OrbitThreshold"]): the per-orbit
     construction first; the Q-basis construction is the complete fallback *)
  If[F0["Type"] === "Q",
    Z = Unique["Z"];
    R = btResiduePolynomial[P, Q, f, x, Z];
    If[R =!= 1 && Times @@ (Factorial[Exponent[#[[1]], Z]] & /@ Select[FactorList[R], !FreeQ[#[[1]], Z] &]) >
         btOption["OrbitThreshold"],
      btVerbose[1, "log part: per-orbit construction first (large residue field)", "R(Z)" -> R];
      orb = btOrbitLogPart[P, Q, f, x, R, Z];
      If[ListQ[orb],
        Return[<|"U" -> her["U"], "Logs" -> {}, "Orbits" -> orb, "F" -> F0, "F0" -> F0, "base" -> None|>, Module]];
      (* an orbit divisor of infinite order: a trace functional over the field
         of one residue may prove it (throws); else the complete construction *)
      btTraceCertificate[P, Q, f, x, R, Z]]];
  btVerbose[1, "log part: Q-basis construction (residues, torsion orders, generators)"];
  res = btResidues[F0, P, Q, kc[F0, f], x];
  orders = btTorsionOrders[res["F"], res["f"], res["E"], x];
  logs = btLogTerms[res["F"], res, orders, res["f"], x];
  btResidual[res["F"], res["P"], res["Q"], logs, res["f"], x];
  <|"U" -> her["U"], "Logs" -> logs, "Orbits" -> {}, "F" -> res["F"], "F0" -> F0, "base" -> Lookup[res, "base", None]|>];

btRender::usage = "btRender[F, e, x] is the polynomial e in x over F with every coefficient written as an explicit algebraic number: fieldValue, then RootReduce (and ToRadicals when that leaves a Root object), so a coefficient that is a radical or a Gaussian number prints as one.";
btRender[F_Association, e_, x_Symbol] := If[F["Type"] =!= "NF", e,
  Module[{cl = CoefficientList[kc[F, e], x]},
    Expand[Sum[btRenderNumber[fieldValue[F, cl[[k]]]] x^(k - 1), {k, Length[cl]}]]]];

btRenderNumber::usage = "btRenderNumber[c] is the explicit algebraic number c in its simplest exact form: RootReduce, then ToRadicals when RootReduce leaves a Root object and the radical form has no Root.";
btRenderNumber[c_] := Module[{r = RootReduce[c], t},
  If[FreeQ[r, Root], r,
    t = Quiet[ToRadicals[r]];
    (* the radical form only when it is no larger: a quartic's Cardano form is
       far longer than its Root object *)
    If[FreeQ[t, Root] && LeafCount[t] <= LeafCount[r], t, r]]];

btPullBack::usage = "btPullBack[F, u, v, t, a, g, x] maps the logand (u + v W)/(u - v W) of the odd model (t = 1/(x - a), W = w/(x - a)^(g + 1)) back to the x-plane as {U, V} over F with the same logand (U + V w)/(U - V w): U = Sum u_k (x - a)^(K - k), V = Sum v_k (x - a)^(K - k - g - 1), K = max(deg u, deg v + g + 1). a is an element of F.";
btPullBack[F_Association, u_, v_, t_Symbol, a_, g_Integer, x_Symbol] := Module[{cu, cv, K},
  cu = CoefficientList[kc[F, u], t]; cv = CoefficientList[kc[F, v], t];
  If[kc[F, v] === 0, cv = {}];
  K = Max[Length[cu] - 1, Length[cv] - 1 + g + 1];
  {kc[F, Sum[cu[[k + 1]] (x - a)^(K - k), {k, 0, Length[cu] - 1}]],
   kc[F, Sum[cv[[k + 1]] (x - a)^(K - k - g - 1), {k, 0, Length[cv] - 1}]]}];

btOrbitTerm::usage = "btOrbitTerm[term, w, x, tr] is the expression of one per-orbit log term (btOrbitLogPart): RootSum[q, alpha |-> c Log[(u + v w)/(u - v w)]] over Q(alpha), pulled back to x for an even-degree model (tr, a rational root), with u monic; written out over the roots (radicals) when q has degree <= 2.";
btOrbitTerm[tm_Association, w_, x_Symbol, tr_, absorb_ : False] := Module[{F = tm["F"], q = tm["q"], Z = tm["Z"], u = tm["u"], v = tm["v"], sc, body, al, lg},
  If[tr =!= None, {u, v} = btPullBack[F, u, v, tr["t"], tr["a"], tr["g"], x]];
  If[u =!= 0, sc = kInv[F, kLC[F, u, x]]; u = kc[F, u sc]; v = kc[F, v sc]];
  (* absorb: c Log[(u + v w)/(u - v w)] = 2 c Log[u + v w] - c Log[u^2 - f v^2],
     the norm's term left to cancel against the rational part (btIntegrate) *)
  lg = If[TrueQ[absorb], 2 Log[u + v w], Log[Together[(u + v w)/(u - v w)]]];
  If[F["Type"] === "Q", Return[tm["c"] lg, Module]];
  al = F["t"];
  If[Exponent[q, Z] <= 2,
    Total[Function[r, btRenderNumber[tm["c"] /. al -> r] (lg /. al -> r)] /@
      (ToRadicals /@ rootObjects[q, Z])],
    body = (tm["c"] lg) /. al -> Slot[1];
    With[{b = body, qq = q /. Z -> Slot[1]}, RootSum[Function[qq], Function[b]]]]];

btAssemble::usage = "btAssemble[core, w, f, x, tr] is the expression of the integral of a btCore result in the variable x: the algebraic part plus the log terms c Log[(u + v w)/(u - v w)] (u scaled to be monic, which leaves the logand unchanged; 2 c Log[u + v w] when the norm u^2 - f v^2 is constant; with split -> True every term is written 2 c Log[u + v w] - c Log[u^2 - f v^2] instead), w the expression of the curve's w. tr is None for an odd-degree curve, else <|\"t\" -> t, \"a\" -> a, \"g\" -> g|> for the odd model x = a + 1/t (a rational, or the generator s of the base field Q(theta)): the algebraic part is pulled back and normalised over the base field (where theta cancels from it: it is unique, so rational for a rational integrand), and every logand by btPullBack over the residue field. Field elements are written as explicit algebraic numbers (btRender).";
btAssemble[core_Association, w_, fx_, x_Symbol, tr_, split_ : False] := Module[{F = core["F"], F0 = core["F0"], var, logs, alg, aL, nd},
  var = If[tr === None, x, tr["t"]];
  aL = Which[tr === None, None,
    F0["Type"] === "Q", tr["a"],
    True, kc[F, F0["t"] /. core["base"]]];
  logs = Function[lg, Module[{c = lg[[1]], u = lg[[2]], v = lg[[3]], sc},
      If[tr =!= None, {u, v} = btPullBack[F, u, v, var, aL, tr["g"], x]];
      If[u =!= 0, sc = kInv[F, kLC[F, u, x]]; u = kc[F, u sc]; v = kc[F, v sc]];
      (* a constant norm u^2 - f v^2: (u + v w)/(u - v w) = (u + v w)^2/norm, so
         the term is 2 c Log[u + v w] up to a constant (Trager's compact form) *)
      If[btDeg[kc[F, u^2 - fx v^2], x] === 0,
        2 btRenderNumber[fieldValue[F, c]] Log[btRender[F, u, x] + btRender[F, v, x] w],
        Which[split === "Absorb", 2 btRenderNumber[fieldValue[F, c]] Log[btRender[F, u, x] + btRender[F, v, x] w],
          TrueQ[split],
          (* (u + v w)/(u - v w) = (u + v w)^2/(u^2 - f v^2) *)
          With[{cc = btRenderNumber[fieldValue[F, c]], nrm = btRender[F, kc[F, u^2 - fx v^2], x]},
            2 cc Log[btRender[F, u, x] + btRender[F, v, x] w] - cc Log[tidyLog[nrm, x]]],
          True, u = btRender[F, u, x]; v = btRender[F, v, x];
          btRenderNumber[fieldValue[F, c]] Log[Together[(u + v w)/(u - v w)]]]]]] /@ core["Logs"];
  logs = Join[logs, btOrbitTerm[#, w, x, tr, split === "Absorb"] & /@ core["Orbits"]];
  alg = If[tr === None, Together[core["U"]],
    nd = rcNumDen[F0, (core["U"] /. var -> 1/(x - tr["a"]))/(x - tr["a"])^(tr["g"] + 1)];
    Together[btRender[F0, nd[[1]], x]/btRender[F0, nd[[2]], x]]];
  alg w + Total[logs]];

btScopeCheck::usage = "btScopeCheck[f, x] declines (throwDecline) an integrand outside Bertrand's scope before any work: approximate numbers, symbolic parameters, algebraic or complex constants.";
btScopeCheck[f_, x_Symbol] := (
  If[!FreeQ[f, _Real], throwDecline["approximate number in the integrand"]];
  If[!FreeQ[f, _Complex], throwDecline["complex constants (Bertrand's algorithm is implemented over Q)"]];
  If[tragerParamsOf[f, x] =!= {}, throwDecline["symbolic parameters (Bertrand's algorithm is implemented over Q)"]];
  If[!FreeQ[f, Power[c_, _Rational] /; FreeQ[c, x]], throwDecline["algebraic constants (Bertrand's algorithm is implemented over Q)"]];
  True);

btIntegrate::usage = "btIntegrate[f, x] is the body of BertrandIntegrate: it throws instead of returning failure lists.";
btIntegrate[f0_, x_Symbol] := Module[{m, rat = 0, f, B, w, core, tr, cands, ans, root, t, s, F0, om},
  btScopeCheck[f0, x];
  (* nested radicals, which canonicalForm rejects: Trager's shared pre-pass
     (src/internal/algebraic/Unnest.m) changes variable down to flat radicals;
     the image goes through Bertrand when it is hyperelliptic *)
  If[Unnest`NestedRadicalQ[f0, x],
    With[{un = Unnest`UnnestRadicals[f0, x]},
      If[ListQ[un], Return[btContinuous[f0, btUnnested[f0, x, un], x], Module],
        throwDecline["nested radicals that the unnesting changes of variable do not flatten"]]]];
  m = btModel[f0, x];
  If[Together[m["A"]] =!= 0, rat = rationalIntegral[m["A"], x]];
  f = m["f"]; B = m["B"]; w = m["w"];
  If[Together[B] === 0, Return[rat, Module]];
  (* B w dx = P/w dx with P a nonzero polynomial of degree <= g - 1: a
     holomorphic differential (first kind) on either model -- no poles at all,
     so no exact or logarithmic part: the certificate needs no reduction *)
  With[{P = Together[B f]},
    If[PolynomialQ[P, x] && Exponent[P, x] <= m["g"] - 1,
      throwNonElementary["the integrand is a nonzero holomorphic differential (first kind)", <|"P" -> P|>]]];
  {core, tr} = If[OddQ[Exponent[f, x]],
    {btCore[fieldQ[], B, f, x], None},
    (* even degree: a root a of f moves to infinity, x = a + 1/t; a rational
       root when there is one, else a root theta over Q(theta) = Q[s]/(mu) *)
    root = btEvenRoot[f, x];
    t = Unique["t"];
    If[root["mu"] === None,
      om = btOddModel[B, f, x, root["a"], t];
      {btCore[fieldQ[], om["B"], om["f"], t], <|"t" -> t, "a" -> root["a"], "g" -> om["g"]|>},
      (* in the Automatic cascade a curve that needs Q(theta) is left to Trager:
         on benchmark 269 the Q(theta) model was slower than Trager on 55% of
         those cases (median 0.8x) and held all but two of Bertrand's timeouts,
         while odd-degree and rational-root models were 2.4-3.1x faster *)
      If[TrueQ[btCascade],
        throwDecline["cascade: no rational Weierstrass point (a model over Q(theta)); left to Trager"]];
      s = Unique["s"];
      F0 = fieldNF[s, root["mu"] /. x -> s, root["a"]];
      om = btOddModel[B, f, x, s, t];
      {btCore[F0, om["B"], kc[F0, om["f"]], t], <|"t" -> t, "a" -> s, "g" -> om["g"]|>}]];
  (* two presentations of the same log part; the smaller verified one is kept *)
  cands = btPresent[f0, rat + btAssemble[core, w, f, x, tr, #], x] & /@ {False, True};
  (* the rational part can be the norms' logarithms of the log part: then
     the integral is Sum 2 c Log[u + v w] alone, Trager's compact form -- the
     cubic family of R6-D05 was three RootSums (129 leaves) whose real form
     ran to 11130 leaves.  A candidate like the others: kept only when it
     verifies *)
  (* (spotCheck throws on a candidate that does not verify: this one is
     checked first, quietly) *)
  If[rat =!= 0 && (core["Logs"] =!= {} || core["Orbits"] =!= {}),
    With[{ab = btPresent[f0, btAssemble[core, w, f, x, tr, "Absorb"], x]},
      If[TrueQ[Quiet[antiderivativeQ[f0, ab, x]]], AppendTo[cands, ab]]]];
  cands = SortBy[DeleteDuplicates[cands], LeafCount];
  btVerbose[1, "candidates (btAssemble, two presentations of the log part; btPresent: real form)", "leaf counts" -> (LeafCount /@ cands)];
  ans = SelectFirst[cands, spotCheck[f0, #, x] &, $Failed];
  btVerbose[1, "verification of the candidates (spotCheck, smallest first)", "verified" -> (ans =!= $Failed), "answer" -> ans];
  If[ans === $Failed, throwInternal["AntiderivativeCheck", <|"F" -> First[cands]|>]];
  btVerboseContinuous[ans, btContinuous[f0, ans, x]]];

btUnnested::usage = "btUnnested[f, x, un] integrates the nested-radical integrand f through its image un = {g, u, back, own, sameFieldQ} from Unnest`UnnestRadicals (as Trager's tragerIntegrateUnnested does): g, flat radicals in u, goes through btIntegrate; an antiderivative is mapped back by back and returned only when antiderivativeQ confirms it; a certificate for g is one for f only when sameFieldQ (the change of variable is an isomorphism of differential fields), otherwise a decline; any other failure is thrown on with the image's reason.";
btUnnested[f_, x_Symbol, un_List] := Module[{g, u, back, sameQ, r, F},
  {g, u, back} = un[[1 ;; 3]]; sameQ = TrueQ[un[[5]]];
  r = catchTrager[btIntegrate[g, u]];
  If[tragerFailQ[r],
    (* x = phi(u) rational and g = (f o phi) phi': an elementary F for f gives
       F o phi for g, so a proof for g is a proof for f when the two fields
       are the same (sameFieldQ); see tragerIntegrateUnnested *)
    If[r[[1]] === "NonElementary" && !sameQ,
      throwDecline["unnested image not elementary, over a field the change of variable did not preserve"]];
    Throw[tragerFail[r[[1]], "after unnesting the radicals: " <> r[[2]], r[[3]]], "TragerFail"]];
  F = back[r];
  If[!antiderivativeQ[f, F, x], throwDecline["unnested answer not verified"]];
  F];

btPresent::usage = "btPresent[f, F, x] is the presentation of the antiderivative F of f: the real form (Trager's realForm) when F has complex numbers, kept only when it verifies again and within btOption[\"PresentationTime\"] CPU seconds; F otherwise.";
btPresent[f_, F_, x_Symbol] := If[FreeQ[F, _Complex], F,
  Module[{r = Internal`CPUTimeConstrained[realForm[F, x], btOption["PresentationTime"], F]},
    If[r =!= F && FreeQ[r, realForm] && antiderivativeQ[f, r, x], r, F]]];

btContinuous::usage = "btContinuous[f, F, x] is the verified antiderivative F presented by the pass Trager, GeneralisedGoursat and GeneralisedGunther share: the jumps of its ArcTans on the real domain of f repaired (RootSumPresent`PresentContinuous: rotations, Rioboo's sum of ArcTans of polynomials, half angles) within btOption[\"RepairTime\"] CPU seconds, and, when F keeps a RootSum, its small RootSums written as real ArcTan / ArcTanh / Log terms and repaired (RootSumPresent`PresentRootSums) within btOption[\"RootSumTime\"]; every new form kept only when antiderivativeQ verifies it again; F when it has neither ArcTan nor RootSum.";
(* The log part u + v w over a conjugate pair of residues comes out of realForm *)
(* as ArcTan[P/Q], which jumps by Pi where Q changes sign and P does not: the   *)
(* paper's construction is exact as a derivative but blind to continuity        *)
(* (ArcTan[x Sqrt[1 + x^3]/(x - 1)] jumps at x = 1, where the integrand is      *)
(* smooth).  An orbit term over a complex residue field stays a RootSum, which  *)
(* jumps where its logand has a pole (RootSum[#^4 + 1/256, ...] at x = 1.958 on *)
(* Gunther corpus id 319); its real form is continuous.  It runs on a found    *)
(* answer only, never on a decline.  In the Automatic cascade each pass gets    *)
(* at most what is left of the stage's budget ($BertrandCascadeBudget, at least *)
(* 1 CPU s): an expired budget is no lost answer (the cascade resumes the stage *)
(* unbudgeted after the others), but it repeats the work.                      *)
btContinuous[f_, F_, x_Symbol] := If[!TrueQ[LoadModule["algebraic/RootSumPresent.m"]], F,
  Module[{left, ok = Function[H, antiderivativeQ[f, H, x]], G = F, js},
    (* the budget as the user sets it, read at run time (the symbol is not in  *)
    (* the package's context)                                                  *)
    left[t0_] := With[{b = ToExpression["$BertrandCascadeBudget"]},
      If[TrueQ[btCascade] && NumberQ[b] && b > 0 && NumberQ[btStart],
        Max[1, Min[t0, b - (TimeUsed[] - btStart) - 1/2]], t0]];
    Which[
      !FreeQ[F, RootSum],
        (* a RootSum is replaced only by a form free of RootSum, Root and      *)
        (* Complex: a real form in name only (a complex Root inside) is no     *)
        (* better and may jump                                                 *)
        With[{H = Quiet[Internal`CPUTimeConstrained[RootSumPresent`PresentRootSums[f, F, x, ok], left[btOption["RootSumTime"]], F]]},
          If[FreeQ[H, $Failed | $Aborted | RootSum | Root | Complex] && !FreeQ[H, x], G = H]],
      !FreeQ[F, ArcTan],
        With[{H = Quiet[RootSumPresent`PresentContinuous[f, F, x, ok, left[btOption["RepairTime"]]]]},
          If[FreeQ[H, $Failed | $Aborted] && !FreeQ[H, x], G = H]]];
    (* In the Automatic cascade an answer still seen to jump on the real line  *)
    (* is declined, so the later stages (GeneralisedGunther, Trager) answer:   *)
    (* the adversarial integrand B06 got from Bertrand a Log of a modulus-one   *)
    (* argument over a complex Root of degree 16, c Log[N/conj(N)] with c       *)
    (* imaginary, which jumps by 0.105 where N/conj(N) passes through -1; on a  *)
    (* quiet machine Bertrand finished inside its budget and the jumping answer *)
    (* won.  Method -> "Bertrand" keeps it (correct up to a piecewise constant). *)
    If[TrueQ[btCascade] && !FreeQ[G, Log | ArcTan],
      js = Quiet[Internal`CPUTimeConstrained[RootSumPresent`RealJumps[f, G, x], btOption["JumpCheckTime"], $Failed]];
      If[ListQ[js] && js =!= {},
        throwDecline["cascade: the answer jumps on the real line where the integrand is smooth; left to the later stages",
          <|"Jumps" -> js|>]]];
    G]];

BertrandIntegrate[f0_, x_Symbol, mode_String : "Method"] := Block[
  {tragerConstantI = False, tragerAlgConstants = {}, tragerGeneralConstants = False, tragerParams = {},
   btCascade = (mode === "Cascade"), btStart = TimeUsed[]},
  btDescent @ Module[{r = catchTrager[btIntegrate[f0, x]]},
    If[tragerFailQ[r], failToList[r], r]]];
