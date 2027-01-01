(* ::Package:: *)

(* ========================================================================== *)
(* Pipeline.m -- the per-component driver and the public entry point          *)
(*               BronsteinIntegrate (BRONSTEIN_PLAN.md "Per-component         *)
(*               pipeline").                                                  *)
(*                                                                            *)
(* Shape A: f = Sum_i a_i yh^i over k(theta) (Curve.m).  Coordinate 0 is an    *)
(* element of k(theta), integrated by the transcendental Risch algorithm.     *)
(* Each component a_i yh^i is c Y on its curve Y^m = G ([T] App A Sec 1: f is *)
(* elementary iff every component is), and                                    *)
(*     Int c Y = b Y + L1,                                                    *)
(* b = Hermite part + special-place part + algebraic part, L1 the weight-1     *)
(* log part.  Every certificate on the way is a theorem of [B]/[T]: the        *)
(* resultant criterion, an undefined special residue, a residue divisor of    *)
(* infinite order, a missing reduction or algebraic part (proven by the       *)
(* certified Risch DE), a non-elementary coordinate 0.  Every antiderivative   *)
(* is checked by PossibleZeroQ[D[F, x] - f] before it is returned; a failure  *)
(* there is an internal error (a decline), never an answer.                   *)
(* ========================================================================== *)

BronsteinIntegrate::usage = "BronsteinIntegrate[f, x] integrates f, an elementary function of x built from rational operations, logarithms, exponentials and ONE radical (n-th root) whose radicand involves the top transcendental monomial (Bronstein 1990, the radical on top of a Log/Exp tower; a purely algebraic integrand goes to Trager's algorithm and a purely transcendental one to the transcendental Risch algorithm). It returns an antiderivative (verified), {\"not elementary\", reason} (a certificate), or {\"failed\", reason} (out of scope or undecided).";

brArcTanForm::usage = "brArcTanForm[f, x] undoes the trigonometric front end's ArcTan -> logarithms on f: every Log[1 + I w] with w free of complex constants (TrigToExp[ArcTan[w]] = I/2 (Log[1 - I w] - Log[1 + I w])) is rewritten as Log[1 + w^2]/2 + I ArcTan[w]. That is an identity where |Im w| < 1, an open set containing every real w, so an antiderivative or a non-elementarity certificate of the result is one of f. It returns <|\"g\" -> the rewritten, expanded f, \"ws\" -> the arguments w (one per +-w pair)|>, or None when f has no such logarithm.";
brArcTanForm[f_, x_Symbol] := Module[{logs, ws = {}, rules = {}, w},
  logs = DeleteDuplicates[Cases[{f}, Log[a_] /; !FreeQ[a, x], Infinity]];
  Do[w = Expand[-I (lg[[1]] - 1)];
    If[FreeQ[w, Complex] && !FreeQ[w, x],
      AppendTo[rules, lg -> Log[Expand[1 + w^2]]/2 + I ArcTan[w]];
      If[!MemberQ[ws, w | Expand[-w]], AppendTo[ws, w]]],
    {lg, logs}];
  If[rules === {}, None, <|"g" -> Expand[f /. rules], "ws" -> ws|>]];

brArcTanBack::usage = "brArcTanBack[F, ws] writes an antiderivative found on brArcTanForm's real form back in the front end's logarithms: ArcTan[w] -> I/2 (Log[1 - I w] - Log[1 + I w]) and Log[1 + w^2] -> Log[1 - I w] + Log[1 + I w], for each w in ws (both identities on the same open set), so it is checked against f in f's own differential field.";
brArcTanBack[F_, ws_List] := F /. Flatten[Function[w, With[{q = Expand[1 + w^2]},
    {ArcTan[w] -> I/2 (Log[1 - I w] - Log[1 + I w]), ArcTan[Expand[-w]] -> -I/2 (Log[1 - I w] - Log[1 + I w]),
     Log[e_] /; Together[e - q] === 0 :> Log[1 - I w] + Log[1 + I w]}]] /@ ws];

brIntegrateArcTanForm::usage = "brIntegrateArcTanForm[f, x] integrates the transcendental f on its real ArcTan form (brArcTanForm): Integrate`RischTranscendental first, and when it does not decide, Integrate`ParallelMixedTower, whose ArcTan monomials decide towers the two complex logarithms leave open (x^2 ArcTan[Sqrt[x]]^3, after x = u^2: 19 s and undecided on Log[1 +- I u], 0.05 s on ArcTan[u]). It returns the antiderivative written back by brArcTanBack and verified against f, None (no such form, undecided, or the check failed), or throws NonElementary on a certificate of the real form (Risch`ElementaryIntegralQ False, or ParallelMixedTower's {\"not elementary\", ...}, a rigorous exit of its Algorithm 4). ParallelMixedTower runs for at most brOption[\"ArcTanFormTime\"] seconds.";
brIntegrateArcTanForm[f_, x_Symbol] := Module[{r, g, F, P},
  r = brArcTanForm[f, x];
  If[r === None, Return[None]];
  g = r["g"];
  F = Quiet[Integrate`RischTranscendental[g, x]];
  If[Head[F] === Integrate`RischTranscendental || !FreeQ[F, brNonElementaryHeads[]],
    If[Quiet[Risch`ElementaryIntegralQ[g, x]] === False,
      throwNonElementary["transcendental part has no elementary integral (Risch, on the real ArcTan form)"]];
    (* the package entry, not the Integrate`ParallelMixedTower builtin: a
       Method -> "Bronstein" call already holds the heavy-method region
       (tc_async_region_active), in which the builtin declines as a re-entry.
       PMT reaches Trager the same way (Trager`TragerIntegrate). Loaded on
       first use only; LoadModule's memo is the one the C stage uses. *)
    LoadModule["mixed/ParallelMixed.m"];
    P = Quiet[Internal`CPUTimeConstrained[ParallelMixed`ParallelIntegrateMixed[g, x], brOption["ArcTanFormTime"], $Failed]];
    If[MatchQ[P, {"not elementary", ___}],
      throwNonElementary["transcendental part has no elementary integral (ParallelMixedTower, on the real ArcTan form" <>
        If[Length[P] > 1 && StringQ[P[[2]]], ": " <> P[[2]], ""] <> ")"]];
    If[P === $Failed || ListQ[P] || !FreeQ[P, brNonElementaryHeads[] | Integrate`ParallelMixedTower], Return[None]];
    F = P];
  F = brArcTanBack[F, r["ws"]];
  If[antiderivativeQ[f, F, x], F, None]];

brIntegrateTranscendental::usage = "brIntegrateTranscendental[f, x] is the integral of the transcendental (radical-free) f, verified: first on its real ArcTan form when the trigonometric front end left Log[1 +- I w] pairs (brIntegrateArcTanForm), then by Integrate`RischTranscendental; it throws NonElementary when either route proves there is none (Risch`ElementaryIntegralQ, or ParallelMixedTower on the real form) and Decline when undecided.";
brIntegrateTranscendental[f_, x_Symbol] := Module[{F, q},
  If[Together[f] === 0, Return[0]];
  F = brIntegrateArcTanForm[f, x];
  If[F =!= None, Return[F]];
  F = Quiet[Integrate`RischTranscendental[f, x]];
  If[Head[F] === Integrate`RischTranscendental || !FreeQ[F, brNonElementaryHeads[]],
    q = Quiet[Risch`ElementaryIntegralQ[f, x]];
    If[q === False, throwNonElementary["transcendental part has no elementary integral (Risch)"],
      throwUnimplemented["Pipeline:transcendental", "transcendental part not decided (Integrate`RischTranscendental)"]]];
  F];

brTermExpression::usage = "brTermExpression[F, e] is the expression e over the field F with the residue-field generator replaced by its algebraic number (Trager's fieldValue for a number field; the theta of a fieldFn extension).";
brTermExpression[F_, e_] := Which[F === None || !fieldExtQ[F], e,
  (* an extension of Q(params) has no numeric embedding (Phase 4.4): its
     elements are presented over the orbit (brOrbitLogExpression) only *)
  F["theta"] === None, throwUnimplemented["Pipeline:parameter-field-value", "log terms over an algebraic extension of Q(params) outside the per-orbit construction"],
  True, rc[F, e] /. F["t"] -> F["theta"]];

brSplitLogs::usage = "brSplitLogs[F, logs, Y, vars] rewrites the log terms {{c, u}, ...} of a component (u over the residue field F, its generator t a symbol) in fewer, smaller logarithms: an argument free of the curve generator Y (a norm term, an element of k(theta)(t)) is split into its irreducible factors over Q[vars, t], c Log[u] -> Sum e_i c Log[p_i], dropping the factors free of vars (x and the tower symbols: they change F only by a constant); then terms with the same argument are merged (coefficients added in F, zero sums dropped). Every step changes Sum c Log[u] by a constant at most, so its derivative -- what brComponentIdentityQ checks -- is unchanged.";
brSplitLogs[F_, logs_List, Y_Symbol, vars_List] := Module[{out = {}, fl, t, merged},
  Do[
    If[!FreeQ[lg[[2]], Y], AppendTo[out, lg]; Continue[]];
    t = Together[lg[[2]]];
    fl = Join[tragerFactorList[Numerator[t]], {#[[1]], -#[[2]]} & /@ tragerFactorList[Denominator[t]]];
    Do[If[brDependsQ[q[[1]], vars], AppendTo[out, {lg[[1]] q[[2]], q[[1]]}]], {q, fl}],
    {lg, logs}];
  merged = {#[[1, 2]], #} & /@ GatherBy[out, #[[2]] &];
  merged = {If[F === None, Together[Total[#[[2, All, 1]]]], kc[F, Together[Total[#[[2, All, 1]]]]]], #[[1]]} & /@ merged;
  Select[merged, Together[#[[1]]] =!= 0 &]];

brCollectLogTerms::usage = "brCollectLogTerms[e, x] merges the logarithms of an antiderivative written as a sum: the terms c Log[a] with c free of x are grouped by their argument a and their coefficients added (a zero sum drops the term). An identity.";
brCollectLogTerms[e_, x_Symbol] := Module[{terms = If[Head[e] === Plus, List @@ e, {e}], logs, rest, g},
  logs = Select[terms, MatchQ[#, (c_. Log[a_]) /; FreeQ[c, x] && !FreeQ[a, x]] &];
  rest = Complement[terms, logs];
  logs = Replace[#, c_. Log[a_] :> {c, a}] & /@ logs;
  g = GatherBy[logs, #[[2]] &];
  Total[rest] + Total[With[{c = Together[Total[#[[All, 1]]]]}, If[c === 0, 0, c Log[#[[1, 2]]]]] & /@ g]];

brIntegrateComponent::usage = "brIntegrateComponent[T, cv, c] integrates the component c Y on the curve cv (Y^m = G). It returns <|\"Algebraic\" -> b, \"Logs\" -> {{coef, arg}, ...}|> with Int c Y = b Y + Sum coef Log[arg], arg expressions in the tower symbols and the symbol Ysym of cv (\"Y\" -> Ysym); it throws the failures of its stages.";
brIntegrateComponent[T_Association, cv_Association, c_] := Module[{hr, sr, lp, ap, b, Ys = Unique["Bronstein`Private`brYc"], logs = {}, F, B, orbits},
  If[!brReducedCurveQ[T, cv["m"], cv["G"]], throwInternal["brCurveNotReduced", <|"m" -> cv["m"], "G" -> cv["G"]|>]];
  hr = brHermiteReduce[T, cv, c];
  brVerbose[1, "Hermite reduction at the normal places (Hermite.m, [B] Sec 2.2): c = D b + s b + r", "b" -> hr["Algebraic"], "r" -> hr["Remainder"]];
  sr = brSpecialReduce[T, cv, hr["Remainder"]];
  brVerbose[1, "reduction at the special places (Special.m, [B] Sec 2.4)", If[T["kind"] === "Exp", "b" -> sr["Algebraic"], "theta not an exponential: nothing to reduce"], "r" -> sr["Remainder"]];
  lp = brComponentLogPart[T, cv, sr["Remainder"]];
  brVerbose[1, "log part (LogPart.m, [B] Sec 2.3, 2.5)", "terms {c, u, Norm u}" -> lp["terms"], "orbits" -> Length[Lookup[lp, "orbits", {}]], "remainder (to the algebraic part)" -> lp["remainder"]];
  ap = brAlgebraicPart[T, cv, lp["remainder"]];
  brVerbose[1, "algebraic part (AlgebraicPart.m, [B] Prop 2.15/2.18): D b + s b = r", "s" -> cv["s"], "r" -> lp["remainder"], "result" -> ap];
  Switch[First[ap],
    "NoSolution", throwNonElementary["no algebraic part: the Risch DE D b + s b = c has no solution ([B] Prop 2.15/2.18)"],
    "Unknown", throwUnimplemented["AlgebraicPart:undecided", "algebraic part undecided: " <> ap[[2]]]];
  b = Together[hr["Algebraic"] + sr["Algebraic"] + ap[[2]]];
  F = lp["F"]; B = lp["B"];
  Do[
    logs = Join[logs, {
      {t[[1]], afToY[B, t[[2]], Ys]},
      {-t[[1]]/cv["m"], t[[3]]}}],
    {t, lp["terms"]}];
  logs = brSplitLogs[F, logs, Ys, Prepend[T["syms"], T["x"]]];
  (* per-orbit log terms (brOrbitLogPart): RootSums over the orbit
     polynomials, each over its own field; the exact check takes their
     traced derivative "OrbitD" instead of differentiating them *)
  orbits = brOrbitLogExpression[B, #, Ys] & /@ Lookup[lp, "orbits", {}];
  (* raw: coefficients and logands over F (the residue-field generator t still a
     symbol), as the exact verification needs them; "Logs" the presented ones *)
  <|"Algebraic" -> b, "RawLogs" -> logs, "Field" -> F,
    "OrbitD" -> Lookup[lp, "orbitD", None], "OrbitLogs" -> orbits,
    "Logs" -> Join[({brTermExpression[F, #[[1]]], brTermExpression[F, #[[2]]]} & /@ logs), orbits], "Y" -> Ys|>];

brAssembleComponent::usage = "brAssembleComponent[T, res, Yexpr, x] writes the component integral res (brIntegrateComponent) in the surface: the curve generator replaced by Yexpr (an expression in the tower symbols), the tower symbols by their kernels; logarithms of arguments free of x (constants of integration) are dropped.";
brAssembleComponent[T_Association, res_Association, Yexpr_, x_Symbol] := Module[{Y = res["Y"], alg, logs},
  alg = brToSurface[T, Together[res["Algebraic"] Y /. Y -> Yexpr]];
  logs = Total[If[FreeQ[brToSurface[T, #[[2]] /. Y -> Yexpr], x], 0,
      If[Length[#] === 3, #[[1]] brToSurface[T, #[[2]] /. Y -> Yexpr],
        #[[1]] Log[brToSurface[T, Together[#[[2]] /. Y -> Yexpr]]]]] & /@ res["Logs"]];
  alg + logs];

brComponentIdentityQ::usage = "brComponentIdentityQ[T, cv, c, res] verifies EXACTLY that res integrates the component c Y on its curve Y^m = G (cv): with the tower derivation extended by D Y = s Y, s = DG/(mG), the numerator of D(b Y + Sum c_j Log[u_j]) - c Y reduces to 0 modulo Y^m - G and the residue field's minimal polynomial mu(t). This is an algebraic identity in k(theta)(Y); writing Y as yh^i/s (or G^(1/m)) and the symbols as surface kernels preserves derivatives (every kernel's derivative is its rule), so it is the statement PossibleZeroQ[D[F, x] - f] tests, decided exactly.";
brComponentIdentityQ[T_Association, cv_Association, c_, res_Association] := Module[
  {Y = res["Y"], m = cv["m"], G = cv["G"], rules, Fi, R, num, F = res["Field"], ii, gauss = False},
  rules = Append[T["rules"], Y -> cv["s"] Y];
  Fi = res["Algebraic"] Y + Total[(#[[1]] Log[#[[2]]]) & /@ res["RawLogs"]];
  R = Risch`Derivation[Fi, rules] - c Y;
  (* per-orbit RootSum terms: their derivative, traced exactly from each
     orbit field (brOrbitLogPart), on the basis w_i = Y^i/d_i *)
  If[ListQ[res["OrbitD"]], R = R + afToY[cv["B"], res["OrbitD"], Y]];
  (* No Gaussian coefficient reaches Together: on the check of Tan[x]^(1/4)
     (G-perf-3) Together over Q(i) took 29.6 s (0.66 s since its two-stage
     route, v0.6571) against 0.07 s with I as a symbol -- there is no gcd over
     Q(i) to take here, only a zero test.  Over a residue field containing i the literal I is written in
     its generator (fieldSubI) -- a ring homomorphism, so the identity is
     unchanged -- in R and G alike; any I left is a fresh symbol ii, reduced
     modulo ii^2 + 1 at the end.  Y^m - G, ii^2 + 1 and mu(t) have pairwise
     coprime leading monomials (a Groebner basis), so the reduced numerator is
     the normal form and its vanishing is the identity. *)
  If[F =!= None && fieldExtQ[F], R = fieldSubI[F, R]; G = fieldSubI[F, G]];
  If[!FreeQ[{R, G}, Complex],
    gauss = True;
    {R, G} = {R, G} /. Complex[a_, b_] :> a + b ii];
  num = Expand[Numerator[Together[R]]];
  num = Expand[PolynomialRemainder[num, Y^m - G, Y]];
  If[gauss, num = Expand[PolynomialRemainder[num, ii^2 + 1, ii]]];
  If[F =!= None && fieldExtQ[F], num = Expand[PolynomialRemainder[num, F["mu"], F["t"]]]];
  Together[num] === 0];

brShapeA::usage = "brShapeA[T, f, x] integrates the Shape A integrand f (tower record T): coordinate 0 by the transcendental Risch algorithm, every component by brIntegrateComponent; it returns the (unverified) antiderivative.";
brShapeA[T_Association, f_, x_Symbol] := Module[{cf, n, g, yh, total, cc, cv, res, Yexpr, rho, a0, exact = True},
  cf = brCanonicalForm[T];
  n = cf["n"]; g = cf["g"]; yh = cf["y"];
  brVerbose[1, "canonical form over k(theta) (Curve.m): f = Sum_i a_i yh^i, yh^n = g", "n" -> n, "g" -> g, "yh" -> cf["yexpr"], "a_i" -> cf["coeffs"]];
  a0 = brToSurface[T, cf["coeffs"][[1]]];
  total = brVerboseValue[1, "coordinate 0: Int a_0 by the transcendental Risch algorithm", brIntegrateTranscendental[a0, x]];
  (* coordinate 0 is small: checked on its own *)
  If[!TrueQ[antiderivativeQ[a0, total, x]], throwInternal["brCoordinate0Check", <|"a0" -> a0|>]];
  Do[
    If[cf["coeffs"][[i + 1]] =!= 0,
      cc = brComponentCurve[T, n, g, i];
      brVerbose[1, "component " <> ToString[i] <> " (yh^" <> ToString[i] <> "): curve Y^m = G over k(theta)", "m" -> cc["m"], "G" -> cc["G"], "s (Y = yh^i/s)" -> cc["s"], "exact" -> cc["exact"]];
      If[cc["m"] === 1,
        (* the component is rational in theta times the locally constant rho *)
        rho = brToSurface[T, (cf["yexpr"]^i/cc["s"])/cc["G"]^(1/cc["m"])];
        exact = False;
        total = total + rho brIntegrateTranscendental[brToSurface[T, Together[cf["coeffs"][[i + 1]] cc["s"] cc["G"]]], x],
        cv = brCurve[T, cc["m"], cc["G"]];
        brVerbose[1, "curve record and integral basis (brCurve; Trager's curveBasis Y^i/d_i over k[theta])", "D Y = s Y, s" -> cv["s"], "content, primitive part of G" -> {cv["content"], cv["primitive"]}, "basis {d, s, delta}" -> Lookup[cv["B"], {"d", "s", "delta"}]];
        res = brVerboseNest["component " <> ToString[i], brIntegrateComponent[T, cv, Together[cf["coeffs"][[i + 1]] cc["s"]]]];
        If[!brComponentIdentityQ[T, cv, Together[cf["coeffs"][[i + 1]] cc["s"]], res],
          throwInternal["brComponentIdentity", <|"i" -> i|>]];
        brVerbose[1, "verification of component " <> ToString[i] <> " (exact: D(b Y + Sum c Log u) - c Y = 0 mod Y^m - G)", "identity" -> True];
        (* RootSum terms: the identity used their traced derivative, so the
           assembled answer is checked by PossibleZeroQ as well *)
        If[res["OrbitLogs"] =!= {}, exact = False];
        If[cc["exact"],
          rho = 1; Yexpr = Together[cf["yexpr"]^i/cc["s"]],
          Yexpr = cc["G"]^(1/cc["m"]);
          rho = brToSurface[T, (cf["yexpr"]^i/cc["s"])/Yexpr]];
        total = total + rho brAssembleComponent[T, res, Yexpr, x]]],
    {i, 1, n - 1}];
  <|"F" -> brCollectLogTerms[total, x], "verified" -> exact|>];

brIntegrateKappaSplit::usage = "brIntegrateKappaSplit[f, x, rl] integrates f split along its reducible logarithms (rl = brReducibleLogSplit[f, x]): f = Sum K^alpha g_alpha, K standing for kappa = Log[a] - L0, locally constant. Every g_alpha is integrated (brIntegrateBody); when all are elementary, Sum kappa^alpha G_alpha is the verified antiderivative. Certificates: a non-elementary g_0 certifies f on every region. With ONE reducible logarithm and kappa nonzero at a sample point, kappa is a nonzero constant kappa0 on that region, and kappa0 is transcendental (a logarithm of an algebraic number other than 1, Hermite-Lindemann), so f = Sum kappa0^j g_j there is elementary iff every g_j is (docs/notes/bronstein_extensions.tex, E6a); a non-elementary g_j is then a certificate (\"no elementary antiderivative on the whole domain\"). Otherwise a non-elementary g_alpha leaves the integral undecided (Tower:reducible-log).";
brIntegrateKappaSplit[f_, x_Symbol, rl_Association] := Module[{ks = rl["kappas"], terms = rl["terms"], res, F, kap},
  (* No "kappa identically 0" shortcut: kappa is locally constant, zero on
     one region and not on another (Log[E^x] - x is 0 on |Im x| < Pi and
     -2 Pi I for Im x in (Pi, 3 Pi]), so "zero" would hold on a region only;
     every coefficient is integrated instead. *)
  res = Block[{brInRegion = True}, Map[{#[[1]], brCatch[brIntegrateBody[#[[2]], x]]} &, terms]];
  If[AnyTrue[res, brFailQ[#[[2]]] &],
    With[{bad = SelectFirst[res, brFailQ[#[[2]]] &]},
      If[First[brFailTag[bad[[2]]]] =!= "NonElementary", Throw[bad[[2]], "TragerFail"]];
      (* a certificate needs one kappa, nonzero somewhere *)
      kap = ks[[1, 2]];
      Which[
        (* a certificate that holds on a region only cannot be lifted through
           another region-local split (its region is not intersected with the
           outer one: adversarial review of batch D, class A); and the
           transcendence argument needs algebraic constants in every
           coefficient (class B: Pi in a coefficient) *)
        TrueQ[brInRegion],
          throwUnimplemented["Tower:reducible-log", "reducible logarithm: a coefficient is not elementary and the branch difference was not decided (inside another region-local split)"],
        Length[ks] === 1 && AllTrue[terms, brAlgebraicConstantsOnlyQ[#[[2]], x] &] && brNonzeroSomewhereQ[kap, x],
          throwNonElementary["reducible logarithm: a coefficient of the locally constant branch difference is not elementary (" <> brFailTag[bad[[2]]][[2]] <> ")"],
        (kap = brKappaRegionCertificate[ks, terms, x]) =!= None,
          throwNonElementary["reducible logarithms: on the region where the branch differences are 2 Pi I " <> ToString[kap[[1]], InputForm] <>
            ", the coefficient of (2 Pi I)^" <> ToString[kap[[2]]] <> " is not elementary (E6a.3)"],
        True,
          throwUnimplemented["Tower:reducible-log", "reducible logarithm: a coefficient is not elementary and the branch difference was not decided"]]]];
  F = Total[(#[[1]] /. (Rule @@@ ks)) #[[2]] & /@ res];
  If[!antiderivativeQ[f, F, x], throwInternal["KappaCheckFailed", <|"f" -> f, "F" -> F|>]];
  F];

brInRegion::usage = "brInRegion is True while a region-local split (the sign split of E6d, the kappa split of E6a, the region coefficients of E6a.3) integrates its pieces. A certificate of such a split holds on a region only, so it may not be lifted through another one: inside, the region-local certificates are demoted to Unimplemented, and only the field certificates (which hold on every region by analytic continuation) pass through.";
brInRegion = False;

brAlgebraicConstantsOnlyQ::usage = "brAlgebraicConstantsOnlyQ[g, x] is True when the constants of g (its numeric subexpressions) are algebraic: no Pi, E as a constant, EulerGamma, Catalan, logarithm of a number or inexact number. The kappa certificates (Theorems E6a(3), E6a.3) need it: the transcendental constant kappa_0 or 2 Pi I must be transcendental over the constants of the coefficients.";
brAlgebraicConstantsOnlyQ[g_, x_Symbol] := FreeQ[g, Pi | EulerGamma | Catalan | Khinchin | Glaisher | Degree | _Real] &&
  FreeQ[g, Log[c_] /; NumericQ[c]] && FreeQ[g, Power[E, c_] /; NumericQ[c]] &&
  FreeQ[g /. Power[E, a_] :> brExpPh[a], E] &&
  FreeQ[g, (h_Symbol)[c__] /; NumericQ[{c}] && MemberQ[{Sin, Cos, Tan, Exp, ArcTan, Sinh, Cosh, Gamma, Zeta}, h]];

brKappaUnitOrder::usage = "brKappaUnitOrder[kappa] is a positive integer M with M kappa in 2 Pi I Z, proved exactly, or None. kappa = Sum c_i Log[w_i] + r (c_i rational, r free of Log) is a locally constant branch difference, so E^kappa = Prod w_i^c_i E^r is a constant u; with N the lcm of the denominators of the c_i, u^N = Prod w_i^(N c_i) E^(N r) is a rational expression, simplified by Together, and when it is a root of unity of order k <= 24 (RootReduce[u^(N k)] === 1) then E^(N k kappa) = 1: M = N k. A kappa with a non-root-of-unity u (Log[2 x] - Log[x] = Log[2] + 2 Pi I m) gives None.";
brKappaUnitOrder[kappa_] := Module[{e = Expand[kappa], ts, lg, rest, nn, u, k},
  ts = If[Head[e] === Plus, List @@ e, {e}];
  lg = Cases[ts, (c_. Log[w_]) /; rationalNumberQ[c] :> {c, w}];
  rest = Total[Select[ts, FreeQ[#, Log] &]];
  If[Length[lg] + Count[ts, _?(FreeQ[#, Log] &)] =!= Length[ts], Return[None]];
  nn = LCM @@ (Denominator /@ Append[First /@ lg, 1]);
  u = Together[(Times @@ (#[[2]]^(nn #[[1]]) & /@ lg)) E^(nn rest)];
  If[!NumericQ[u] || !FreeQ[u, Log | E], Return[None]];
  k = SelectFirst[Range[24], Quiet[RootReduce[u^#]] === 1 &, None];
  If[k === None, None, nn k]];

brKappaRegionCertificate::usage = "brKappaRegionCertificate[ks, terms, x] decides a non-elementary integrand f = Sum K^alpha g_alpha with one or several reducible logarithms (ks = {{K_j, kappa_j}}) when every kappa_j is a rational multiple of 2 Pi I (brKappaUnitOrder). On an open region (a complex sample point x0 where every kappa_j is stable under perturbations of 10^-6 in four directions) kappa_j = 2 Pi I q_j with q_j rational, so f = Sum_m (2 Pi I)^m G_m there, G_m = Sum_(|alpha| = m) q^alpha g_alpha (a constant Pi of a coefficient counted as (2 Pi I)/(2 I); every G_m must then have algebraic constants). Since 2 Pi I is transcendental (Lindemann) and the constants c for which Sum c_alpha g_alpha has an elementary integral form a vector space cut out by linear equations over the algebraic numbers (the parametric Risch problem, [B] Ch. 7), f is elementary on the region iff every G_m is (E6a, Theorem E6a.3). It returns {q, m} for the first region and degree with G_m non-elementary (proved by brIntegrateBody), or None.";
brKappaRegionCertificate[ks_List, terms_List, x_Symbol] := Module[{Ks = First /@ ks, kap = Last /@ ks, ord, val, stable, pts, qs, G, r, H, Gs, T},
  ord = brKappaUnitOrder /@ kap;
  If[MemberQ[ord, None], Return[None]];
  val[x0_] := Quiet[N[kap /. x -> x0, 30]];
  stable[x0_, ds_] := With[{v0 = val[x0]}, AllTrue[v0, NumericQ] &&
    AllTrue[ds, Function[d, With[{v1 = val[x0 + d]}, AllTrue[v1, NumericQ] && Max[Abs[v1 - v0]] < 10^-10]]]];
  (* complex points only: a real point can sit on a cut, and a value taken
     only on a cut never certifies (E6d-5, the convention of E6d) *)
  pts = Select[{-3 + I/7, -1/3 - 2 I, 5/2 + 3 I, -7 - I/2, 1/3 + 7 I, -2 - 11 I, 3/5 + 23 I, -1 + 2 I, -2 - I, 1 - 3 I},
    stable[#, {10^-6, -10^-6, 10^-6 I, -10^-6 I}] &];
  qs = DeleteDuplicates[Map[Function[x0, MapThread[
      With[{q = #1 #2/(2 Pi I)}, With[{qr = Round[q]}, If[Abs[q - qr] < 10^-10, qr/#2, $Failed]]] &, {val[x0], ord}]], pts]];
  qs = Select[qs, FreeQ[#, $Failed] &];
  (* on the region kappa_j = q_j T with T = 2 Pi I, and a constant Pi of a
     coefficient is T/(2 I): f is a polynomial in T whose coefficients G_m
     must have algebraic constants only (Theorem E6a.3; any other constant,
     Pi alone being absorbed, refuses the certificate) *)
  Do[
    H = Expand[Total[(#[[1]] /. Thread[Ks -> q T]) (#[[2]] /. Pi -> T/(2 I)) & /@ terms]];
    If[!PolynomialQ[H, T], Continue[]];
    Gs = CoefficientList[H, T];
    If[!AllTrue[Gs, brAlgebraicConstantsOnlyQ[#, x] &], Continue[]];
    Do[
      G = Together[Gs[[m + 1]]];
      If[G === 0, Continue[]];
      r = Block[{brInRegion = True}, brCatch[brIntegrateBody[G, x]]];
      If[brFailQ[r] && First[brFailTag[r]] === "NonElementary", Return[{q, m}, Module]],
      {m, 0, Length[Gs] - 1}],
    {q, qs}];
  None];

brNonzeroSomewhereQ::usage = "brNonzeroSomewhereQ[kappa, x] is True when the locally constant kappa (a branch difference of logarithms) is numerically far from 0 at one of a few fixed complex sample points (some with large imaginary parts, where Log[E^x] - x is no longer 0): |kappa(x0)| > 1/10 at 30 digits. Its values are logarithms of algebraic numbers, a discrete set, so a value that large is not a rounding artefact.";
brNonzeroSomewhereQ[kappa_, x_Symbol] := AnyTrue[{-3 + I/7, -1/3 - 2 I, 5/2 + 3 I, -7 - I/2, 1/3 + 7 I, -2 - 11 I, 3/5 + 23 I},
  Function[x0, With[{v = Quiet[N[kappa /. x -> x0, 30]]}, NumericQ[v] && Abs[v] > 1/10]]];

brIntegrateSignSplit::usage = "brIntegrateSignSplit[f, x, rw] integrates f whose radicals are one radical only up to the locally constant signs eps_j = +-1 of rw[\"signs\"] (brCompositumRewrite, E6d): for every sign pattern s, f_s = g /. E_j -> s_j lies in one simple radical extension and is integrated (brIntegrateBody); when every F_s is elementary, Sum_s Prod_j (1 + s_j eps_j)/2 F_s is an antiderivative of f on every region (the product is the indicator of the region where eps = s; its derivative vanishes). A non-elementary f_s is a certificate when a sample point shows the pattern s (f = f_s on that region): brSignPatternSeenQ. Otherwise Tower:cyclic-compositum.";
brIntegrateSignSplit[f_, x_Symbol, rw_Association] := Module[{syms = First /@ rw["signs"], epsE = Last /@ rw["signs"], pats, res, F},
  pats = Tuples[{1, -1}, Length[syms]];
  res = Block[{brInRegion = True}, Map[Function[sp, {sp, brCatch[brCompositumBack[rw, brIntegrateBody[Together[rw["g"] /. Thread[syms -> sp]], x]]]}], pats]];
  Do[
    If[brFailQ[r[[2]]],
      If[First[brFailTag[r[[2]]]] =!= "NonElementary", Throw[r[[2]], "TragerFail"]];
      If[!TrueQ[brInRegion] && brSignPatternSeenQ[epsE, r[[1]], x],
        throwNonElementary["radicals equal up to a locally constant sign: the integrand on the region of sign pattern " <>
          ToString[r[[1]]] <> " is not elementary (" <> brFailTag[r[[2]]][[2]] <> ")"],
        throwUnimplemented["Tower:cyclic-compositum", "radicals equal up to a sign: a non-elementary sign pattern not seen at a sample point"]]],
    {r, res}];
  F = Total[Function[r, (Times @@ MapThread[(1 + #1 #2)/2 &, {r[[1]], epsE}]) r[[2]]] /@ res];
  If[!antiderivativeQ[f, F, x], throwInternal["SignSplitCheckFailed", <|"f" -> f, "F" -> F|>]];
  brSignPresent[f, F, res, rw, x]];

brSignPresent::usage = "brSignPresent[f, F, res, rw, x] presents the verified sign-split antiderivative F = Sum_s Prod_j (1 + s_j eps_j)/2 F_s of f: when rw carries the merged radicals of brSignMerge (\"back\": Sqrt[P] = A on the region eps = 1), the candidates G and eps G, G = F_s with Sqrt[P] written back as the user's A, and eps the sign itself, are tried smallest first; the first one that antiderivativeQ confirms against f (bounded by brPresentationTime[]) replaces F (Int ArcCosh[x]/Sqrt[x^2 - 1] = eps ArcCosh[x]^2/2 with eps = Sqrt[x - 1] Sqrt[x + 1]/Sqrt[x^2 - 1]). Otherwise F.";
brSignPresent[f_, F_, res_List, rw_Association, x_Symbol] := Module[{bk = Lookup[rw, "back", {}], epsE = Last /@ rw["signs"], toA, cands},
  If[bk === {} || Length[epsE] =!= 1, Return[F]];
  toA[G_] := G /. Power[b_, r_Rational] /; Denominator[r] === 2 && MemberQ[bk[[All, 1]], _?(Together[# - b] === 0 &)] :>
    With[{A = SelectFirst[bk, Together[#[[1]] - b] === 0 &][[2]]}, b^(r - 1/2) A];
  cands = SortBy[DeleteDuplicates[Flatten[Function[r, With[{G = toA[r[[2]]]}, {G, epsE[[1]] G}]] /@ res]], LeafCount];
  cands = Select[cands, LeafCount[#] < LeafCount[F] &];
  SelectFirst[cands, TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, #, x], brPresentationTime[], False]]] &, F]];

brSignPatternSeenQ::usage = "brSignPatternSeenQ[eps, s, x] is True when the locally constant signs eps (expressions with values +-1) take the values s on an OPEN region: at one of a few fixed complex sample points x0 every radicand of eps is off its branch cut (-Infinity, 0] and the same values s are taken at four perturbations x0 +- 10^-6, x0 +- 10^-6 I (so x0 is off every cut, the tower's kernels' included). A point ON a cut does not count: there a product of principal radicals can take a value that no open region has (Sqrt[x + 1] Sqrt[1/(x + 1)] = -1 only for x < -1). Values at 30 digits; they are +-1 exactly, so a distance below 1/10 identifies them.";
brSignPatternSeenQ[eps_List, s_List, x_Symbol] := Module[{rads, at, offCut},
  If[Length[eps] =!= Length[s], Return[False]];
  rads = DeleteDuplicates[Cases[eps, Power[b_, _Rational] :> b, {0, Infinity}]];
  at[x0_] := With[{v = Quiet[N[eps /. x -> x0, 30]]}, TrueQ[AllTrue[v, NumericQ] && Max[Abs[v - s]] < 1/10]];
  offCut[x0_] := AllTrue[rads, Function[b, With[{bv = Quiet[N[b /. x -> x0, 30]]},
    NumericQ[bv] && (Abs[Im[bv]] > 10^-12 || Re[bv] > 10^-12)]]];
  AnyTrue[{1/3 + 2 I, -2 - 3 I, -7 + I/5, 5 - 11 I, -1/5 - I/9, 3 + I/2, -1/2 + 7 I, 2 - I/3},
    Function[x0, offCut[x0] && at[x0] &&
      AllTrue[{10^-6, -10^-6, 10^-6 I, -10^-6 I}, at[x0 + #] &]]]];

brIntegrateBody::usage = "brIntegrateBody[f, x] is the body of BronsteinIntegrate: it throws instead of returning failure lists.";
brIntegrateBody[f0_, x_Symbol] := Module[{f = f0 /. Exp[a_] :> E^a, T, F, r, fl, g0, rw, rl, u = Unique["Bronstein`Private`brUf"], verified = False},
  (* Shape B with a radical inside a kernel, on a genus-0 curve: a rational
     change of variable removes the radical, kernels and all, and the
     transcendental algorithm in u decides.  With radical-free kernels the
     component method (brShapeB) keeps the user's kernels instead. *)
  brCheckHeads[f, x];
  (* several radicals that are one simple radical in disguise: integrate the
     single-radical presentation and map the answer back (brCompositumRewrite) *)
  (* reducible logarithms: f = Sum K^alpha g_alpha with K = kappa locally constant *)
  rl = brReducibleLogSplit[f, x];
  If[rl =!= None, brVerbose[1, "reducible logarithms (E6a): f = Sum kappa^alpha g_alpha, kappa locally constant", "kappas" -> rl["kappas"]]];
  If[rl =!= None, Return[brPresentable[f, brIntegrateKappaSplit[f, x, rl], x], Module]];
  rw = brCompositumRewrite[f, x];
  If[rw =!= None, brVerbose[1, "compositum rewrite: several radicals as one simple radical" <> If[rw["signs"] =!= {}, " up to locally constant signs (sign split, E6d)", ""], "g" -> rw["g"], "signs" -> rw["signs"]]];
  If[rw =!= None && rw["signs"] =!= {},
    F = brIntegrateSignSplit[f, x, rw];
    Return[brPresentable[f, F, x], Module]];
  If[rw =!= None,
    F = brCompositumBack[rw, brIntegrateBody[rw["g"], x]];
    If[!antiderivativeQ[f, F, x], throwInternal["CompositumCheckFailed", <|"f" -> f, "F" -> F|>]];
    Return[brPresentable[f, F, x], Module]];
  (* a tangent kernel with a radical argument (only under brNativeTan, which
     admits it in brCheckHeads): the same parametrisation, Tan[u(t)] native in t *)
  g0 = If[FreeQ[f, (Log[a_] | Power[E, a_] | (Tan | Tanh | Cot | Coth)[a_]) /; brRadicalQ[a, {x}]], None, brGenus0Flatten[f, x, u]];
  If[g0 =!= None,
    (* a certificate of the parametrised integral is one for f (Q(x)(y) = Q(u));
       a decline falls through to the curve-monomial method below *)
    brVerbose[1, "genus-0 curve: rational parametrisation removes the radical (brGenus0Flatten)", "g(u)" -> g0["g"], "back" -> g0["back"]];
    r = brCatch[brCurveCanon[brIntegrateTranscendental[g0["g"], u] /. g0["back"], x, g0["b"], g0["n"]]];
    If[brFailQ[r] && !tragerRetryableQ[r], Throw[r, "TragerFail"]];
    If[!brFailQ[r],
      If[!antiderivativeQ[f, r, x], throwInternal["AntiderivativeCheckFailed", <|"f" -> f, "F" -> r|>]];
      Return[brPresentable[f, r, x], Module]]];
  T = brVerboseTower[brTower[f, x]];
  If[TrueQ[brNativeTan], brHTTowerCheck[T]];
  brVerbose[1, "integration by shape " <> T["shape"], Switch[T["shape"], "Rational" | "Transcendental", "no radical: the transcendental Risch algorithm (brIntegrateTranscendental)",
    "Algebraic", "no monomial: Trager's algorithm", "B", "radical below the tower: the component method (BaseAlgebraic.m, RDEAlgebraic.m)",
    "BCurve", "a kernel with a radical argument (BaseCurve.m)", "BTower", "two monomials over the curve (BaseTower.m)", _, "radical over theta: per-component pipeline"]];
  F = Switch[T["shape"],
    (* a tower over the curve whose radical kernels were all eliminated (A3:
       Log[1 + x^3] - 2 Log[Sqrt[1 + x^3]] -> 0) is integrated in its rewritten
       form; the answer is verified against f below *)
    "Rational" | "Transcendental",
      brIntegrateTranscendental[If[FreeQ[f, (Log[a_] | Power[E, a_]) /; brRadicalQ[a, {x}]], f, T["f"] /. T["back"]], x],
    "Algebraic",
      r = Trager`TragerIntegrate[f, x, "Trager"];
      Which[
        MatchQ[r, {"not elementary", _}], throwNonElementary["Trager: " <> r[[2]], certificateRelayInfo[r]],
        MatchQ[r, {"implementation incomplete", _}], throwIncomplete["Trager: " <> r[[2]]],
        MatchQ[r, {"failed", _}], throwUnimplemented["Trager", "Trager: " <> r[[2]]],
        True, r],
    "B", With[{sb = brShapeB[T, f, x]}, sb["F"]],
    "BCurve", With[{sb = brShapeBMono[T, f, x]}, sb["F"]],
    "BTower", With[{sb = brShapeBTower[T, f, x]}, sb["F"]],
    (* theta a hypertangent: its algebraic part natively (Hypertangent.m) *)
    "A", With[{sa = If[TrueQ[brNativeTan] && brHTKindQ[T["kind"]], brHTShapeA[T, f, x], brShapeA[T, f, x]]},
      If[sa["verified"], verified = True]; sa["F"]],
    _, throwInternal["brUnknownShape"]];
  brVerbose[1, "antiderivative (shape " <> T["shape"] <> ")", "F" -> F, "exact per-component identity (shape A)" -> verified];
  If[!verified && !brVerboseCheck[f, F, x, "the antiderivative"], throwInternal["AntiderivativeCheckFailed", <|"f" -> f, "F" -> F|>]];
  brPresentable[f, F, x]];

brPresentable::usage = "brPresentable[f, F, x] is Trager's real-form presentation of the verified antiderivative F (presentable, which returns the real form only when antiderivativeQ confirms it: the presentation may rewrite logarithms, and Log[2 + 2x] -> Log[1 + x] inside a radical changed the answer), else F itself. It is optional, so it is bounded by brPresentationTime[]: a presentation that overran an enclosing budget (the Automatic cascade's $BronsteinCascadeBudget) aborted the whole call and lost the verified answer -- lccontent-2-3 in the 2026-11-12 shootout, solved in 2.1 s, spent 5 s proving its ArcTan form and missed the 10 s budget under load.";
brPresentable[f_, F_, x_Symbol] := With[{G = Quiet[Internal`CPUTimeConstrained[brVerboseTrager["presentable", presentable[f, F, x]], brPresentationTime[], F]]},
  brVerbose[1, "presentation (Trager's presentable: real form, kept only when verified)",
    If[G === F, "unchanged", "kept: " <> ToString[LeafCount[F]] <> " -> " <> ToString[LeafCount[G]] <> " leaves"], If[brVerboseQ[2] && G =!= F, "form" -> G, Sequence @@ {}]];
  G];

brPresentationTime::usage = "brPresentationTime[] is the time the real-form presentation may take: brOption[\"PresentationTime\"], and at most a third of what is left of an enclosing TimeConstrained (Internal`TimeConstrainedRemaining[]).";
brPresentationTime[] := With[{left = Internal`TimeConstrainedRemaining[]},
  If[NumericQ[left], Min[brOption["PresentationTime"], Max[left/3, 0.01]], brOption["PresentationTime"]]];

BronsteinScope[f_, x_Symbol] := With[{g = With[{g0 = tragerExtractRadicalContent[brTrigFrontEnd[f], x]},
    With[{sm = brCatch[brSignMerge[g0, x]]},
      If[sm === None || brFailQ[sm], g0, sm["g"] /. ((#[[1]] -> 1) & /@ sm["signs"])]]]},
  Block[{tragerConstantI = brConstantField[g] === "QI", tragerAlgConstants = brAlgConstantsOf[g],
          tragerParams = tragerParamsOf[g, x]}, brScopeBody[g, x]]];

brTrigFrontEnd::usage = "brTrigFrontEnd[f] is f with its trigonometric and hyperbolic functions and their inverses rewritten by TrigToExp into exponentials and logarithms (ArcSin[x] -> -I Log[I x + Sqrt[1 - x^2]]: a logarithm plus the radical), an identity on every branch the CAS uses; f itself when it has none of them (Phase 4.2).";
brTrigFrontEnd[f_] := If[FreeQ[f, brElementaryUnimplementedHeads[]], f, TrigToExp[f]];

brTrigPresentation::usage = "brTrigPresentation[f, F, x] presents the antiderivative F of the trigonometric integrand f (found in exponential form) back in trigonometric form, ExpToTrig[F], when that form is still verified against f (antiderivativeQ, bounded in time); else F.";
brTrigPresentation[f_, F_, x_Symbol] := Module[{G},
  (* only for a circular integrand: ExpToTrig turns E^(-k x) into
     Cosh[k x] - Sinh[k x], exact but catastrophically cancelling at machine
     precision (review of E4.2: Int Sqrt[Tanh[x]] gave Indeterminate at x = 12) *)
  If[FreeQ[f, Sin | Cos | Tan | Cot | Sec | Csc | ArcSin | ArcCos | ArcTan | ArcCot | ArcSec | ArcCsc], Return[F]];
  G = Quiet[Internal`CPUTimeConstrained[ExpToTrig[F], brPresentationTime[], F]];
  If[G =!= F && FreeQ[G, Sinh | Cosh | Tanh | Coth | Sech | Csch] &&
     TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], brPresentationTime[], False]]], G, F]];
brScopeBody::usage = "brScopeBody[f, x] is the body of BronsteinScope (run with the constant field of f in effect).";
brScopeBody[f_, x_Symbol] := Module[{r},
  If[FreeQ[f, Power[b_, _Rational] /; !FreeQ[b, x]] && FreeQ[f, Root | RootSum], Return["NotApplicable"]];
  r = brCatch[With[{rw = brCompositumRewrite[f /. Exp[a_] :> E^a, x]},
    If[rw === None, brTower[f, x], brTower[rw["g"] /. ((#[[1]] -> 1) & /@ rw["signs"]), x]]]];
  Which[
    !brFailQ[r], "InScope",
    MemberQ[{"Incomplete", "Unimplemented"}, First[brFailTag[r]]], failToList[r],
    True, "NotApplicable"]];

(* one budget for the dependent-logarithm retries of the whole call (brDependentLogTimed) *)
BronsteinIntegrate[f_, x_Symbol] /; brDependentLogLeft === None :=
  Block[{brDependentLogLeft = brDependentLogBudget[]}, BronsteinIntegrate[f, x]];

(* a certificate over Q(params) must not depend on the sign of a parameter *)
BronsteinIntegrate[f_, x_Symbol] /; !TrueQ[tragerParamGuardOpen] && tragerParamsOf[f, x] =!= {} :=
  tragerParamGuard[BronsteinIntegrate[f, x], f, x];

BronsteinIntegrate[f_, x_Symbol] /; Head[f] === Times && AnyTrue[List @@ f, FreeQ[#, x] && ! NumberQ[#] &] &&
    brAlgebraicConstantQ[Select[f, FreeQ[#, x] &]] :=
  (* a constant factor by linearity: c Int g, so Sqrt[2] Sqrt[Log[x]] is decided
     over Q (with a real certificate), not over Q(Sqrt[2]) (Phase 4.3).  Only
     for an ALGEBRAIC c, decided exactly by RootReduce: an unsimplified zero
     ((1 + Sqrt[2])^2 - 3 - 2 Sqrt[2]) made a certificate for g one for 0 Int g
     (review of 4.3); its integral is 0.  A transcendental c (Log[4] - 2 Log[2])
     takes the normal path. *)
  Module[{c = Select[f, FreeQ[#, x] &], cr, r},
    cr = RootReduce[c];
    If[cr === 0, Return[0, Module]];
    If[! NumericQ[cr] || cr === ComplexInfinity, Return[BronsteinIntegrate[Together[f], x] /; False, Module]];
    r = BronsteinIntegrate[Together[f/c], x];
    If[ListQ[r], r, c r]];

brAlgebraicConstantQ::usage = "brAlgebraicConstantQ[c] is True when the constant c is an explicit algebraic number (rationals, I and radicals of rationals combined by arithmetic) whose value RootReduce decides: nonzero and finite, or exactly 0.";
brAlgebraicConstantQ[c_] := NumericQ[c] &&
  FreeQ[c, Pi | E | EulerGamma | Catalan | GoldenRatio | _Log | _Real | _Root | _AlgebraicNumber |
    (Sin | Cos | Tan | Cot | Sec | Csc | Exp | ArcTan | ArcSin | ArcCos | Sinh | Cosh | Tanh)[___]] &&
  FreeQ[c, Power[b_, e_] /; ! (rationalNumberQ[e] && (rationalNumberQ[b] || NumericQ[b]))] &&
  With[{cr = Quiet[RootReduce[c]]}, cr === 0 || (NumericQ[cr] && cr =!= ComplexInfinity && FreeQ[cr, Indeterminate])];

brParamFieldCheck::usage = "brParamFieldCheck[] declines (Unimplemented) symbolic parameters together with Q(i) or radical constants: the constant field Q(i, constants)(params) is not yet supported (Phase 4.4, as in Trager).";
brParamFieldCheck[] := If[tragerParams =!= {} && (TrueQ[tragerConstantI] || tragerAlgConstants =!= {}),
  throwUnimplemented["Bronstein:parameters-with-constants", "symbolic parameters together with Q(i) or radical constants"]];

BronsteinIntegrate[f_, x_Symbol] := brVerboseNest["BronsteinIntegrate", brVerbose[1, "BronsteinIntegrate", "integrand" -> f, "x" -> x]; Module[{r, gt, g, sm},
  (* tangents as hypertangent monomials first (Hypertangent.m); TrigToExp
     below only for what that route does not decide *)
  If[!FreeQ[f, brElementaryUnimplementedHeads[]] && !TrueQ[brNativeTan],
    With[{nt = brVerboseRoute["native tangent route (Hypertangent.m, before TrigToExp)", brNativeTrigIntegrate[f, x]]}, If[nt =!= None, Return[nt, Module]]]];
  gt = brTrigFrontEnd[f];
  If[gt =!= f, brVerbose[1, "trigonometric front end (TrigToExp; constant field of the rewrite)", "g" -> gt]];
  (* radicals equal over a larger constant field (Sqrt[2 x] = Sqrt[2] Sqrt[x]):
     positive rational contents pulled out, an identity (Phase 4.3b C7) *)
  g = tragerExtractRadicalContent[gt, x];
  (* the trigonometric front end (Phase 4.2): TrigToExp is an identity, so a
     certificate for g is one for f; the constant field is that of g (Q(i)
     when TrigToExp brought in I, Phase 4.1) *)
  (* square roots equal up to a locally constant sign (G-trig-1, G-nf-11):
     brSignMerge writes them over one radical with sign symbols, and the
     sign split integrates every pattern over the constant field of the
     rewritten integrand (Q(i) when Sqrt[-x] = eps I Sqrt[x] brought in I) *)
  (* several radicals that the support groups join transitively (terms over {y1, y2}
     beside terms over {y2}): the partition by the EXACT radical set first, each
     group on a smaller compositum, before the whole tower over all of them (260
     two-elem-6: 48 s for the one tower, 5.5 s for its exact groups).  Only a
     decided split is taken (every group elementary, or exactly one certified:
     linearity); anything else falls through to the tower. *)
  If[TrueQ[Bronstein`$GeneralCurves],
    With[{gr = brGeneralRoute[g, x]}, Return[If[gr === None, {"implementation incomplete", "general engine: not decided"}, gr], Module]]];
  (* f = Sum c_i L_i'/L_i for denominators L_i of f itself (D[Log[Sqrt[Log[x]] +
     (1 + Log[x])^(1/3)], x]: 14 leaves; the tower on the compositum of degree 6
     takes 16 s and writes 3888) *)
  With[{ol = brVerboseRoute["the integrand's own logands (ownLogand)", ownLogand[g, None, x]]}, If[ol =!= None,
    (* Log[A + Sqrt[G]] - Log[A - Sqrt[G]] is one ArcTanh *)
    Return[If[Head[ol] === Plus, brGPresent[g, ol, x], ol], Module]]];
  With[{ex = brVerboseRoute["split by exact radical sets (brExactSupportSplit)", brExactSupportSplit[g, x]]}, If[ex =!= None, Return[ex, Module]]];
  (* f = h(theta) D theta for ONE kernel theta, h algebraic: Trager in u = theta
     (257 cM: 1-4 s through the tower, FriCAS 0.08 s).  Answers only, verified. *)
  With[{ks = brVerboseRoute["kernel substitution u = theta: Trager in u (brKernelSubstitution)", brKernelSubstitution[g, x]]}, If[ks =!= None, Return[ks, Module]]];
  sm = brCatch[brSignMerge[g, x]];
  If[brFailQ[sm], sm = None];
  r = With[{g1 = If[sm === None, g, sm["g"] /. ((#[[1]] -> 1) & /@ sm["signs"])]},
    (* Phase 4.4: the symbolic parameters of g1 are transcendental constants,
       the constant field is Q(params) *)
    Block[{tragerConstantI = brConstantField[g1] === "QI", tragerAlgConstants = brAlgConstantsOf[g1],
           tragerParams = tragerParamsOf[g1, x]},
      brCatch[brParamFieldCheck[];If[sm === None, brIntegrateBody[g, x], brPresentable[g, brIntegrateSignSplit[g, x, sm], x]]]]];
  (* r is verified against g inside the pipeline, and g = TrigToExp[f] is an
     identity; a second numeric check against the trigonometric form only adds
     noise (Int Sqrt[Tan[x]]: the Root-laden answer is numerically unstable at
     complex points).  The trigonometric presentation is checked on its own. *)
  If[!brFailQ[r] && gt =!= f, r = brTrigPresentation[f, r, x]];
  (* several independent square roots: the Galois eigencomponents, each one
     radical (brKummerSplit; C3.2) *)
  If[brFailQ[r] && brFailTag[r] === {"Incomplete", "several radicals generating a non-cyclic Kummer extension (not one simple radical)"},
    With[{k = brVerboseRoute["Kummer split: Galois eigencomponents (brKummerSplitIntegrate)", Block[{Bronstein`$GeneralCurves = False}, brKummerSplitIntegrate[g, x]]]}, If[k =!= None && !ListQ[k], Return[k, Module]];
      If[MatchQ[k, {"not elementary", _}], Return[k, Module]]]];
  (* constants that are rational in disguise (Pi/2 - ArcSin[3/5] - ArcSin[4/5] = 0): an answer only *)
  If[brFailQ[r], With[{hr = brHiddenRationalRoute[f, x]}, If[hr =!= None, Return[hr, Module]]]];
  (* terms over different radicals: integrated group by group (D1) *)
  If[brFailQ[r] && MemberQ[{"Incomplete", "Unimplemented"}, First[brFailTag[r]]],
    With[{s = brVerboseRoute["support split: groups of terms by radical (brSupportSplitIntegrate)",
      (* the single-radical routes only: the general engine takes f as a whole below *)
      Block[{Bronstein`$GeneralCurves = False}, brSupportSplitIntegrate[g, x]]]},
      If[s =!= None && !MatchQ[s, {"implementation incomplete", _}], Return[s, Module]];
      (* a square root outside every kernel: its two Galois components (D2, E8) *)
      With[{fr = brVerboseRoute["free square root: its two Galois components (brFreeRadicalSplitIntegrate)", Block[{Bronstein`$GeneralCurves = False}, brFreeRadicalSplitIntegrate[g, x]]]}, If[fr =!= None, Return[fr, Module]]];
      (* no kernel at all: the base case of the recursion, which is Trager's algorithm *)
      With[{ar = brVerboseRoute["algebraic function of x: Trager's algorithm (brAlgebraicBase)", brAlgebraicBase[g, x]]}, If[ar =!= None, Return[If[gt =!= f && !ListQ[ar], brTrigPresentation[f, ar, x], ar], Module]]];
      (* algebraic functions at any level of the tower: [B] Theorems 1 and 2 *)
      With[{gr = brVerboseRoute["general engine: algebraic functions at any level (brGeneralRoute)", brGeneralRoute[g, x]]}, If[gr =!= None, Return[If[gt =!= f && !ListQ[gr], brTrigPresentation[f, gr, x], gr], Module]]];
      If[s =!= None, Return[s, Module]]]];
  (* an answer of the single-radical routes that failed its check (Log[x + Sqrt[x^2 - 1]] =
     -Log[x - Sqrt[x^2 - 1]] on one region only): the general engine, whose answer is checked again *)
  If[brFailQ[r] && First[brFailTag[r]] === "Internal",
    With[{gr = brGeneralRoute[g, x]}, If[gr =!= None, Return[If[gt =!= f && !ListQ[gr], brTrigPresentation[f, gr, x], gr], Module]]]];
  If[brFailQ[r], failToList[r], r]]];

brHiddenRationals::usage = "brHiddenRationals[f, x] is f with every maximal numeric subexpression free of x, not a rational number, whose value agrees to 60 digits with a rational number of denominator at most 1000 replaced by that number.";
brHiddenRationals[f_, x_Symbol] := Which[rationalNumberQ[f] || AtomQ[f], f,
  FreeQ[f, x] && NumericQ[f], brHiddenRational[f],
  (* the constant part of a sum or a product is one subexpression *)
  MemberQ[{Plus, Times}, Head[f]],
    With[{c = Select[List @@ f, FreeQ[#, x] && NumericQ[#] &], r = Select[List @@ f, !(FreeQ[#, x] && NumericQ[#]) &]},
      Head[f][brHiddenRational[Head[f] @@ c], Head[f] @@ (brHiddenRationals[#, x] & /@ r)]],
  True, brHiddenRationals[#, x] & /@ f];

brHiddenRational::usage = "brHiddenRational[c] is the rational number of denominator at most 1000 that the numeric constant c agrees with to 60 digits, or c when there is none.";
brHiddenRational[c_] := If[rationalNumberQ[c], c, With[{v = Quiet[N[c, 80]]},
  If[!NumericQ[v] || Abs[Im[v]] > 10^-60 || Abs[v] > 10^6, c,
    With[{q = Rationalize[Re[v], 10^-20]},
      If[rationalNumberQ[q] && Denominator[q] <= 1000 && Abs[Re[v] - q] < 10^-60, q, c]]]]];

brHiddenRationalRoute::usage = "brHiddenRationalRoute[f, x] integrates brHiddenRationals[f, x] when it differs from f: the antiderivative, verified against f, or None. The replacement is numerical, so a failure or a certificate for the changed integrand gives no verdict for f.";
brHiddenRationalRoute[f_, x_Symbol] := With[{g = brHiddenRationals[f, x]},
  If[g === f || !brGeneralQ[], None,
    With[{F = If[FreeQ[g, x], g x, BronsteinIntegrate[g, x]]},
      If[ListQ[F] || !FreeQ[F, BronsteinIntegrate] || !TrueQ[antiderivativeQ[f, F, x]], None, F]]]];

brAlgebraicBase::usage = "brAlgebraicBase[f, x] is TragerIntegrate[f, x] (an antiderivative or {\"not elementary\", reason}) for an f without logarithms and exponentials, when the general engine may run (brGeneralQ[]); None otherwise, and when Trager's algorithm does not decide.";
brAlgebraicBase[f_, x_Symbol] := If[!brGeneralQ[] || !FreeQ[f, Log[_] | Power[_, e_ /; !rationalNumberQ[e]]], None,
  With[{r = TragerIntegrate[f, x]}, If[MatchQ[r, {"implementation incomplete" | "failed", ___}] || !FreeQ[r, TragerIntegrate], None, r]]];

brSupportSplitIntegrate::usage = "brSupportSplitIntegrate[f, x] integrates f group by group, the groups being its terms (of Expand[f]) joined when they share a radical (a power b^(p/q) with b depending on x, at any depth: inside a logarithm or an exponential too), radical-free terms one group. Each group is integrated by BronsteinIntegrate. Every group elementary: the sum of the antiderivatives, verified against f. All groups but one elementary and that one certified: f is not elementary, since f minus the elementary groups is the certified group (elementary plus non-elementary is non-elementary; the certificate keeps its own strength, on the whole domain or on a region). Two or more non-elementary groups are merged in pairs while a merged pair integrates (its answer verified; each attempt bounded by brOption[\"SupportMergeTime\"] seconds), since two non-elementary groups can add up to an elementary one; two or more left: {\"implementation incomplete\", \"several non-elementary support groups\"} (D2). Any group undecided: None (the caller keeps its own reason). When that leaves a group undecided, the partition by kernels (brSupportGroups[..., True]) is tried: one certified group with the rest elementary is a certificate for every partition. None when f has fewer than two groups or Expand[f] exceeds brOption[\"SupportSplitLeaves\"] leaves (Campaign D1).";
brSupportSplitIntegrate[f_, x_Symbol] := Module[{e, r},
  e = Quiet[Internal`CPUTimeConstrained[Expand[f], 5, $Failed]];
  If[e === $Failed || Head[e] =!= Plus || LeafCount[e] > brOption["SupportSplitLeaves"], Return[None]];
  r = brSupportSplitBy[f, List @@ e, x, False];
  (* a group left undecided: the partition by kernels *)
  If[r === None || MatchQ[r, {"implementation incomplete", _}],
    With[{r2 = brSupportSplitBy[f, List @@ e, x, True]},
      If[r2 =!= None && (r === None || !MatchQ[r2, {"implementation incomplete", _}]), r = r2]]];
  r];
(* a group undecided: None, so the caller keeps the tower's own (more specific) reason *)

brKernelSubstitution::usage = "brKernelSubstitution[f, x] integrates f = h(theta) D theta, theta the ONE logarithm Log[a] or exponential E^w of f (all exponentials E^(r w) with rational r written as powers of E^(w/d)), h algebraic in u = theta and free of x: the purely algebraic integrand h(u) by Integrate in u (the cascade: Euler substitution, Trager, ...), under brOption[\"KernelSubstitutionTime\"] seconds. An answer G(u) gives F = G(theta), returned only when D[G, u] = h is verified in u (antiderivativeQ and PossibleZeroQ there) and f = h(theta) D theta is confirmed: the chain rule then makes F exact. Otherwise None: a certificate in u is NOT taken as one for f, so the caller's own path decides (D6: speed only).";
(* u is a fixed private symbol, not Unique[...]: Unique symbols are Temporary, and the
   cascade's stages reject an answer containing a Temporary symbol (an escaped Module
   local), so Integrate[h, u] fell past its 0.01 s Euler substitution to the budget *)
brKernelSubstitution[f_, x_Symbol] := Module[{logs, exps, e0, rs, d, w, th, u = Bronstein`Private`brKu, rules, h0, h, G},
  If[!FreeQ[f, Bronstein`Private`brKu], Return[None]];
  If[FreeQ[f, Power[_, _Rational]] || brOption["KernelSubstitutionTime"] <= 0, Return[None]];
  logs = Union[Cases[f, Log[a_] /; !FreeQ[a, x], {0, Infinity}, Heads -> True]];
  exps = Union[Cases[f, Power[E, e_] /; !FreeQ[e, x] :> e, {0, Infinity}, Heads -> True]];
  Which[
    Length[logs] === 1 && exps === {}, th = First[logs]; rules = {th -> u},
    logs === {} && exps =!= {},
      (* the base with the fewest negative powers: E^(-x^2) beside E^(x^2), E^(2 x^2)
         must not become u = E^(-x^2), whose radicand 1 + 1/u + 1/u^2 is far harder *)
      e0 = First[SortBy[exps, Function[c, Count[Together[#/c] & /@ exps, r_ /; NumericQ[r] && r < 0]]]];
      rs = Together[#/e0] & /@ exps;
      If[!AllTrue[rs, rationalNumberQ], Return[None]];
      d = LCM @@ (Denominator /@ rs); w = e0/d; th = E^w;
      rules = Thread[(E^# & /@ exps) -> (u^(d Together[#/e0]) & /@ exps)],
    True, Return[None]];
  h0 = (f /. rules)/(D[th, x] /. rules);
  h = Quiet[Together[h0]];
  If[!FreeQ[h, x] || !FreeQ[h, Log | Power[E, _]] || FreeQ[h, u], Return[None]];
  (* a radical inside a sum of the denominator (256 expcube: 1/(u (6 (1 + u)^(2/3) +
     3 (1 + u)))) makes Trager in u slower than the tower: left to the tower *)
  (* read on h before Together, which multiplies the denominator out *)
  If[!FreeQ[h0, Power[p_Plus /; !FreeQ[p, Power[_, _Rational]], n_ /; NumberQ[n] && n < 0]], Return[None]];
  (* an exponential's D theta = w' theta adds a pole at u = 0, and Trager in u is then
     sometimes slower than the tower: a shorter budget for it *)
  (* the whole cascade in u, not Trager alone: its Euler substitution closes a square
     root of a quadratic in 0.02 s where Trager took 26 s (257 cM-3-152); h has no
     kernel left, so this cannot come back here *)
  (* a pinned Method -> "Bronstein" never takes the shortcut through the
     Automatic cascade: it integrates h by this method in u instead *)
  G = Quiet[Internal`CPUTimeConstrained[
    If[TrueQ[Integrate`PinnedMethodQ[]], BronsteinIntegrate[h, u], Integrate[h, u]],
    (* pinned, the longer time for an exponential too: at 0.6 s the answer of
       1/(Sqrt[1 + E^x] (1 + E^(2 x))) had 124 or 1117 leaves by the load of the machine *)
    If[Head[th] === Log || TrueQ[Integrate`PinnedMethodQ[]], brOption["KernelSubstitutionTime"], brOption["KernelSubstitutionExpTime"]], $Failed]];
  If[G === $Failed || ListQ[G] || !FreeQ[G, Integrate | Inactive], Return[None]];
  (* the cascade may answer h with a special function (a binomial's 2F1); only
     an elementary G is a step of the elementary decision *)
  If[!brElementaryAnswerQ[G], Return[None]];
  (* verified in u, by the chain rule: f = h(theta) D theta holds by construction
     (every E^(r w) is theta^(r d), Log[a] is theta), so D[G, u] = h gives
     D[G(theta), x] = f.  The test in u is small and exact where the test in x is
     not: on 257 cM-3-152 PossibleZeroQ in x read the correct answer False (huge
     E^(x^2) cancellation, G-pzq-1) while in u it is True in 0.02 s.  Both the
     complex-domain and the real-line test must hold in u (a symbol is complex
     by default, so the real line is said explicitly). *)
  If[!(antiderivativeQ[h, G, u] &&
       TrueQ[Quiet[PossibleZeroQ[D[G, u] - h, Assumptions -> Element[u, Reals]]]]), Return[None]];
  (* the construction itself, checked exactly: f is h(theta) D theta *)
  If[!TrueQ[Quiet[PossibleZeroQ[f - (h /. u -> th) D[th, x]]]], Return[None]];
  G /. u -> th];

brExactSupportSplit::usage = "brExactSupportSplit[f, x] tries the partition of the terms of f by their exact set of radicals (brSupportGroups[..., \"Exact\"]) when f has two or more distinct radicals and the transitive support partition has a single group: an answer (verified) or {\"not elementary\", ...} when the split decides, None otherwise (fewer groups, a group undecided, or two or more non-elementary groups left after the merges).";
brExactSupportSplit[f_, x_Symbol] := Module[{e, ts, rads, r},
  rads = Union[Cases[f, Power[b_, _Rational] /; !FreeQ[b, x] :> b, {0, Infinity}, Heads -> True]];
  If[Length[rads] < 2, Return[None]];
  e = Quiet[Internal`CPUTimeConstrained[Expand[f], 5, $Failed]];
  If[e === $Failed || Head[e] =!= Plus || LeafCount[e] > brOption["SupportSplitLeaves"], Return[None]];
  ts = List @@ e;
  If[Length[brSupportGroups[ts, x, False]] =!= 1 || Length[brSupportGroups[ts, x, "Exact"]] < 2, Return[None]];
  r = brSupportSplitBy[f, ts, x, "Exact"];
  If[r === None || MatchQ[r, {"implementation incomplete", _}], None, r]];

brSupportSplitBy::usage = "brSupportSplitBy[f, terms, x, kernelsQ] is brSupportSplitIntegrate on the partition brSupportGroups[terms, x, kernelsQ] of the terms of f; None when it has fewer than two groups.";
brSupportSplitBy[f_, ts_List, x_Symbol, kq_] := Module[{groups, gs, rs, ne, pair, m, mr, F},
  groups = brSupportGroups[ts, x, kq];
  If[Length[groups] < 2, Return[None]];
  gs = Together[Plus @@ #] & /@ groups;
  rs = BronsteinIntegrate[#, x] & /@ gs;
  If[AnyTrue[rs, ListQ[#] && !MatchQ[#, {"not elementary", _}] &], Return[None]];
  (* two non-elementary groups may add up to an elementary one (an algebraic
     term and Log[x + y] of the derivative of x Log[x + y], split apart by the
     partition by kernels): merge pairs while one integrates; every merged
     answer is verified by BronsteinIntegrate, so the split stays exact *)
  (* a merge of the last two groups is f itself: nothing to gain *)
  While[Count[rs, {"not elementary", _}] >= 2 && Length[gs] > 2,
    ne = Flatten[Position[rs, {"not elementary", _}, {1}]];
    pair = SelectFirst[Subsets[ne, {2}],
      (mr = Quiet[Internal`CPUTimeConstrained[BronsteinIntegrate[Together[gs[[#[[1]]]] + gs[[#[[2]]]]], x],
              brOption["SupportMergeTime"], $Failed]];
       mr =!= $Failed && !ListQ[mr]) &, None];
    If[pair === None, Break[]];
    gs = Append[Delete[gs, List /@ pair], Together[gs[[pair[[1]]]] + gs[[pair[[2]]]]]];
    rs = Append[Delete[rs, List /@ pair], mr]];
  m = Count[rs, {"not elementary", _}];
  Which[
    m == 1, {"not elementary", "a support group (the others elementary): " <> SelectFirst[rs, ListQ][[2]]},
    m >= 2, {"implementation incomplete", "several non-elementary support groups"},
    True,
      F = Total[rs];
      If[antiderivativeQ[f, F, x], F, {"implementation incomplete", "support split: the sum of the groups' antiderivatives did not verify"}]]];

brSupportGroups::usage = "brSupportGroups[terms, x] partitions terms into groups: two terms are in one group when they share a radical (the base of a power b^(p/q), b depending on x, anywhere in the term), transitively; the radical-free terms form one group. brSupportGroups[terms, x, True] is the partition by kernels instead: two terms are in one group when they share a logarithm or exponential kernel (Log[a], E^a, a depending on x), the kernel-free terms one group. brSupportGroups[terms, x, \"Exact\"] groups terms by their exact set of radicals (no transitive merging). Any partition is sound for the split (linearity); a finer one only risks two non-elementary groups. Returns a list of lists of terms.";
brSupportGroups[ts_List, x_Symbol] := brSupportGroups[ts, x, False];
brSupportGroups[ts_List, x_Symbol, kq_] := Module[{rad, gs, merged, out, g, hit},
  rad[t_] := If[TrueQ[kq],
    Union[Cases[t, (k : (Log[a_] | Power[E, a_])) /; !FreeQ[a, x] :> k, {0, Infinity}, Heads -> True]],
    Union[Cases[t, Power[b_, _Rational] /; !FreeQ[b, x] :> b, {0, Infinity}, Heads -> True]]];
  (* groups {radicals, terms}; the radical-free terms carry the key None *)
  gs = {If[#1 === {}, {None}, #1], {#2}} & @@@ Transpose[{rad /@ ts, ts}];
  (* kq === "Exact": the partition by the exact SET of radicals, no transitive
     merging (terms over {y1, y2} apart from terms over {y2}) *)
  If[kq === "Exact",
    Return[Values[GroupBy[gs, First -> Last, Flatten]], Module]];
  merged = True;
  While[merged,
    merged = False; out = {};
    Do[
      hit = SelectFirst[Range[Length[out]], Intersection[out[[#, 1]], g[[1]]] =!= {} &, 0];
      If[hit === 0, AppendTo[out, g],
        out = ReplacePart[out, hit -> {Union[out[[hit, 1]], g[[1]]], Join[out[[hit, 2]], g[[2]]]}]; merged = True],
      {g, gs}];
    gs = out];
  gs[[All, 2]]];

brFreeRadicalSplitIntegrate::usage = "brFreeRadicalSplitIntegrate[f, x] splits f along a FREE square root y = Sqrt[b]: one that occurs in f only outside every logarithm, exponential and other radical, and whose Kummer class is independent of the other radicals of f (brKummerOrder of full order). Then E = the field generated by x, the other radicals and the kernels of f is a differential field not containing y, y^2 = b in E, and y -> -y is a differential automorphism of E(y) over E; by theorem note E8 (whose proof holds over any differential base field) f has an elementary integral iff both f0 = (f + sigma f)/2 (free of y) and f1 = (f - sigma f)/2 (y times an element of E) have one. Each is integrated by BronsteinIntegrate. A certificate for either is one for f; two answers add up, verified. Returns the answer, {\"not elementary\", ...}, or None (no free square root, an exponential whose exponent carries a logarithm -- E^(Log[u]/2) is algebraic, so the kernels might not be transcendental over the radicals --, or a component undecided). Campaign D2.";
brFreeRadicalSplitIntegrate[f_, x_Symbol] := Module[{rads, sq, kern, Y, cands, r},
  If[!FreeQ[f, Power[E, a_] /; !FreeQ[a, _Log]], Return[None]];
  (* every x-dependent exponent sits on E: (1 + x^2)^x would be a hidden kernel *)
  If[!FreeQ[f, Power[c_, e_] /; c =!= E && !FreeQ[e, x]], Return[None]];
  rads = Union[Cases[f, Power[b_, e_Rational] /; !FreeQ[b, x] :> {b, 1/Denominator[e]}, {0, Infinity}, Heads -> True]];
  If[Length[Union[First /@ rads]] < 2, Return[None]];
  If[Length[Union[First /@ rads]] =!= Length[rads], Return[None]];   (* one index per base *)
  If[brKummerOrder[rads, {x}] =!= Times @@ (1/Last /@ rads), Return[None]];
  kern = Cases[f, (Log[a_] | Power[E, a_]) :> a, {0, Infinity}, Heads -> True];
  sq = Select[rads, Last[#] === 1/2 &&
      FreeQ[kern, Power[#[[1]], _Rational]] &&
      FreeQ[Cases[rads, {b_, _} /; b =!= #[[1]] :> b], Power[#[[1]], _Rational]] &];
  cands = First /@ sq;
  Do[r = brFreeRadicalSplitOne[f, x, b]; If[r =!= None, Return[r, Module]], {b, cands}];
  None];

brTogetherRadicals::usage = "brTogetherRadicals[e] is Together[e] with every radical of e a symbol (b^(k/n) as w^k, one w per base b). Together may leave a sum uncombined when a radical divides a denominator (Together[g + (g /. Y -> -Y)], g = (1 + (1 + z/(2 Sqrt[1 + z])) Y)/(x + Y)).";
brTogetherRadicals[e_] := Module[{bs = DeleteDuplicates[Cases[{e}, Power[b_, r_Rational] :> b, Infinity]], rs, g},
  (* outer radicals first: a base inside another one is hidden with it *)
  bs = Reverse[SortBy[bs, LeafCount]];
  rs = Table[{b, LCM @@ Cases[{e}, Power[b, r_Rational] :> Denominator[r], Infinity], Unique["Bronstein`Private`brTw"]}, {b, bs}];
  g = e;
  Do[g = g /. With[{b = t[[1]], n = t[[2]], w = t[[3]]}, Power[b, r_Rational] :> w^(n r)], {t, rs}];
  Together[g] /. (#[[3]] -> #[[1]]^(1/#[[2]]) & /@ rs)];

brFreeRadicalSplitOne::usage = "brFreeRadicalSplitOne[f, x, b] is brFreeRadicalSplitIntegrate along the free square root Sqrt[b]: the components f0, f1 and their integrals, or None.";
brFreeRadicalSplitOne[f_, x_Symbol, b_] := Module[{Y, g, gs, f0, f1, r0, r1, F},
  Y = Unique["Bronstein`Private`brFreeY"];
  g = f /. Power[b, e_Rational] :> b^Floor[e] Y^(2 (e - Floor[e]));
  If[!FreeQ[g, Power[b, _Rational]], Return[None]];
  gs = g /. Y -> -Y;
  f0 = brTogetherRadicals[(g + gs)/2] /. Y -> Sqrt[b];
  f1 = brTogetherRadicals[(g - gs)/2] /. Y -> Sqrt[b];
  f0 = Together[f0]; f1 = Together[f1];
  If[!FreeQ[{f0, f1}, Y], Return[None]];
  If[f0 === 0 || f1 === 0, Return[None]];   (* f is one component: nothing split *)
  (* the parts must be separated, else the split of a part is f again, without end *)
  If[!FreeQ[f0, Power[b, _Rational]] || !FreeQ[Together[f1/Sqrt[b]], Power[b, _Rational]], Return[None]];
  r0 = BronsteinIntegrate[f0, x];
  If[MatchQ[r0, {"not elementary", _}], Return[{"not elementary", "a Galois component along Sqrt[" <> ToString[b, InputForm] <> "] (E8): " <> r0[[2]]}]];
  r1 = BronsteinIntegrate[f1, x];
  If[MatchQ[r1, {"not elementary", _}], Return[{"not elementary", "a Galois component along Sqrt[" <> ToString[b, InputForm] <> "] (E8): " <> r1[[2]]}]];
  If[ListQ[r0] || ListQ[r1], Return[None]];
  F = r0 + r1;
  If[antiderivativeQ[f, F, x], F, None]];

brKummerSplitIntegrate::usage = "brKummerSplitIntegrate[f, x] integrates f component by component (brKummerSplit): the sum of the components' antiderivatives when every one has one; {\"not elementary\", ...} as soon as one component is certified non-elementary (then so is f: the component is a combination of Galois conjugates of f); {\"implementation incomplete\", ...} when a component is undecided; None when f does not split.";
brKummerSplitIntegrate[f_, x_Symbol] := Module[{comps = brKummerSplit[f, x], rs, bad},
  If[comps === None, Return[None]];
  rs = BronsteinIntegrate[#, x] & /@ comps;
  bad = SelectFirst[rs, MatchQ[#, {"not elementary", _}] &, None];
  If[bad =!= None, Return[{"not elementary", "a Galois component (independent square roots): " <> bad[[2]]}]];
  bad = SelectFirst[rs, ListQ, None];
  If[bad =!= None, Return[{"implementation incomplete", "a Galois component (independent square roots): " <> ToString[bad[[2]]]}]];
  Total[rs]];
