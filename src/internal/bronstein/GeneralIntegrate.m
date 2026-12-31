(* ::Package:: *)

(* ========================================================================== *)
(* GeneralIntegrate.m -- [B90] Theorem 1 for a general algebraic extension   *)
(*                       of an elementary tower.                              *)
(*                                                                            *)
(* INT(K, f), K = k(th)(y) with n = [K : k(th)]:                              *)
(*   n > 1:  f = f0 + f1, f1 = Tr(f)/n.  The logarithms of the traceless f0   *)
(*           (GeneralLogPart.m); f0 minus the traceless part of their         *)
(*           derivative must be a derivative in K (brPrimitives); f1 minus    *)
(*           the trace part is integrated in k(th).                           *)
(*   n = 1:  Hermite reduction, the logarithms Sum a Log[gcd(Dn, h - a)], the *)
(*           principal parts at the special places, and INT(k, the rest).    *)
(* A certificate of either part is one for f: if f is elementary so are its   *)
(* trace and f minus it.                                                      *)
(*                                                                            *)
(* The answer is a list of terms on the surface: {"Alg", e}, {"Log", c, u}    *)
(* and {"Sum", d, q, Z, {{c, u}, ...}}, the last (1/d) Sum over the roots Z   *)
(* of q of Sum c Log[u].                                                      *)
(* ========================================================================== *)

brGRationalField::usage = "brGRationalField[L] is the DField k(th) of the level record L.";
brGRationalField[L_Association] := Module[{low = L["low"], m = Last[L["K"]["monos"]], F, th = L["th"]},
  F = brDFExtendVars[low["F"], Append[low["vars"], th]];
  Join[low, <|"vars" -> Append[low["vars"], th], "F" -> F,
    "der" -> Append[low["der"], th -> rc[F, If[L["kind"] === "Exp", th, 1] L["eta"]]],
    "monos" -> Append[low["monos"], Join[m, <|"eta" -> L["eta"], "arg" -> None|>]],
    "lower" -> Append[low["lower"], {low, If[fieldExtQ[F], {F["t"] -> F["t"]}, {}], L["eta"]}],
    "surf" -> Append[low["surf"], th -> m["kernel"]], "num" -> Append[low["num"], SelectFirst[L["K"]["num"], #[[1]] === th &]]|>]];

brGLogTerms::usage = "brGLogTerms[L, E, logs] is the list of the surface terms of the logarithms {c, u} (u coordinate lists on L over the constant extension record E of k): \"Log\" terms for n = 1, one \"Sum\" term over the conjugates of the generator of E otherwise.";
brGLogTerms[L_Association, E_Association, logs_List] := Module[{K = L["K"], Z = E["Z"], sp, n = E["n"]},
  If[n === 1, Return[{"Log", brDFSurface[L["low"], #[[1]]], brDFSurface[K, brGOut[L, #[[2]]]]} & /@ logs, Module]];
  (* coefficients on 1, Z, ..., Z^(n-1) over k *)
  sp[v_List] := With[{cs = Transpose[brGRelative[E, #] & /@ v]}, Sum[brDFSurface[K, brGOut[L, cs[[j + 1]]]] Z^j, {j, 0, n - 1}]];
  {{"Sum", n, brDFSurface[L["low"], E["q"]], Z,
    ({(brDFSurface[L["low"], #] & /@ brGRelative[E, #[[1]]]) . Table[If[j === 0, 1, Z^j], {j, 0, n - 1}], sp[#[[2]]]}) & /@ logs}}];

brGRationalPart::usage = "brGRationalPart[F, c] is the image in Q of the constant c of the field F under one fixed Q-linear map with 1 -> 1 that takes conjugates to the same value: the normalised trace down to Q(params), then the value at a fixed rational point. Unimplemented when that point is a pole.";
brGRationalPart[F_Association, c_] := Module[{t, pt, d},
  If[rationalNumberQ[c], Return[c, Module]];
  t = Together[kTrace[F, c]/fieldDegree[F]];
  pt = MapIndexed[#1 -> (101 + 38 First[#2])/(13 + 4 First[#2]) &, tragerParams];
  d = Denominator[t] /. pt;
  If[d === 0, throwUnimplemented["GeneralRDE:pld", "a residue has a pole at the point of the projection onto Q"]];
  t = (Numerator[t] /. pt)/d;
  If[!rationalNumberQ[t], throwInternal["brGRationalPart", <|"c" -> c|>]];
  t];

brGInt::usage = "brGInt[K, f] decides the elementary integral of the element f of the DField K: {terms, T, rat, T1}, the list of surface terms of an antiderivative, the sum T in K of the derivatives of its logarithms, True when all their coefficients are rational numbers, and T1 the sum T with every coefficient replaced by its rational part (brGRationalPart). Throws NonElementary (a certificate) or Unimplemented.";
brGInt[K_Association, f0_] := Module[{f = rc[K["F"], f0], L},
  If[f === 0, Return[{{}, 0, True, 0}, Module]];
  If[K["monos"] === {}, Return[{{{"Alg", K["x"] brDFSurface[K, f]}}, 0, True, 0}, Module]];
  L = brGLevel[K, {f}];
  If[L["n"] === 1, brGIntRational[L, brGIn[L, f]], brGIntAlgebraic[L, brGIn[L, f]]]];

brGIntAlgebraic::usage = "brGIntAlgebraic[L, f] is brGInt for the coordinate list f on a level record with n > 1.";
brGIntAlgebraic[L_Association, f_List] := Module[{F = L["F"], n = L["n"], K = L["K"], one = brGOne[L], tr, f0, hr, rd, pr, r1, hP, lp = None, T0, tT = 0, z0, K1, below},
  tr = rc[F, brGTraceVec[L, f]/n];
  f0 = afMinus[F, f, rc[F, tr #] & /@ one];
  hr = brGHermite[L, f0];
  rd = brGResidueData[L, hr[[2]]];
  brVerbose[2, "general level: Hermite reduction and residues", "th" -> brDFSurface[K, L["th"]], "n" -> n, "genus" -> L["B"]["genus"], "R" -> rd["R"]];
  brGResidueCriterion[L, rd["R"], rd["Z"]];
  r1 = hr[[2]];
  If[L["kind"] === "Exp",
    pr = SelectFirst[brGPrincipal[L, {r1}, {First[hr]}, False], True &, None];
    If[pr === None, throwNonElementary["a principal part at a special place is not a derivative (Bronstein 1990, Prop. 2.17)"]];
    r1 = afMinus[F, r1, rc[F, #/pr[[1, 1]]] & /@ brGD[L, pr[[2]]]]];
  hP = brGSpecialResidues[L, f0, r1, rd];
  lp = brGLogPart[L, rd, hP];
  If[lp =!= None,
    tT = rc[F, brGTraceVec[L, lp["T"]]/n];
    f0 = afMinus[F, f0, afMinus[F, lp["T"], rc[F, tT #] & /@ one]]];
  z0 = brPrimitive[K, brGOut[L, f0]];
  If[z0 === None, throwNonElementary["the integrand minus its logarithmic part is not a derivative in the field (Bronstein 1990, Props. 2.13-2.17)"]];
  If[rc[K["F"], brDFD[K, z0] - brGOut[L, f0]] =!= 0, throwInternal["brGIntAlgebraicCheck"]];
  K1 = brGRationalField[L];
  below = brGInt[K1, (tr - tT) /. L["z"] -> 1/(L["th"] - L["a"])];
  {Join[If[z0 === 0, {}, {{"Alg", brDFSurface[K, z0]}}],
     If[lp === None, {}, Flatten[brGLogTerms[L, #[[1]], #[[3]]] & /@ lp["groups"], 1]], below[[1]]],
   rc[K["F"], (below[[2]] /. L["rule"]) + If[lp === None, 0, brGOut[L, lp["T"]]]],
   below[[3]] && (lp === None || AllTrue[lp["groups"], #[[1]]["n"] === 1 && AllTrue[First /@ #[[3]], rationalNumberQ] &]),
   rc[K["F"], (below[[4]] /. L["rule"]) + If[lp === None, 0, brGOut[L, Fold[afPlus[F, #1, #2] &, afZero[L["B"]],
     Function[g, brGLogDerivative[g[[1]], g[[2]], {brGRationalPart[g[[1]]["K"]["F"], #[[1]]], #[[2]]} & /@ g[[3]]]] /@ lp["groups"]]]]]}];

brGIntRational::usage = "brGIntRational[L, f] is brGInt for the coordinate list f on a level record with n = 1.";
brGIntRational[L_Association, f_List] := Module[{F = L["F"], z = L["z"], K = L["K"], hr, rd, r1, Z, terms = {}, T = 0, pr, V, rem, zp, below, rat = True, T1 = 0},
  hr = brGHermite[L, f];
  rd = brGResidueData[L, hr[[2]]]; Z = rd["Z"];
  brGResidueCriterion[L, rd["R"], Z];
  Do[
    With[{E = brGConstantRoot[L, q[[1]], Z]},
      With[{F1 = E["K"]["F"], BE = brGRecordOver[L, E]},
        Module[{v, dv},
          v = kMonic[F1, kGCD[F1, kc[F1, rd["Dn"] /. E["rule"]], kc[F1, (rd["h"][[1]] /. E["rule"]) - E["gen0"]], z], z];
          (* a polynomial in th: divided by its power of z *)
          v = rc[F1, v/z^kDeg[F1, v, z]];
          v = rc[F1, v/kLC[F1, Numerator[Together[v /. z -> 1/(L["th"] - L["a"])]], L["th"]]];
          dv = rc[F1, recordD[F1, BE, v]/v];
          T1 += brGRationalPart[F1, E["gen0"]] If[E["n"] === 1, dv, brGRelTraceZ[E, dv]];
          dv = rc[F1, E["gen0"] dv];
          rat = rat && E["n"] === 1 && rationalNumberQ[E["gen0"]];
          T += If[E["n"] === 1, dv, brGRelTraceZ[E, dv]];
          terms = Join[terms, If[E["n"] === 1, brGLogTerms[L, E, {{E["gen0"], {v}}}],
            ReplacePart[#, 2 -> 1] & /@ brGLogTerms[L, E, {{E["gen0"], {v}}}]]]]]],
    {q, If[rd["R"] === 1, {}, brFieldFactorList[F, rd["R"], Z]]}];
  r1 = {rc[F, hr[[2, 1]] - T]};
  pr = SelectFirst[brGPrincipal[L, {r1}, {First[hr]}, False], True &, None];
  If[pr === None, throwNonElementary["a coefficient of the polynomial part has no integral in the field below (Bronstein 1990, Props. 2.14, 2.17)"]];
  V = rc[F, #/pr[[1, 1]]] & /@ pr[[2]];
  rem = brGBelow[L, afMinus[F, r1, brGD[L, V]]];
  If[rem === None, throwInternal["brGIntRationalNotBelow"]];
  zp = brGOut[L, afPlus[F, First[hr], V]];
  below = brGInt[L["low"], rem];
  {Join[If[zp === 0, {}, {{"Alg", brDFSurface[K, zp]}}], terms, below[[1]]],
   rc[K["F"], (below[[2]] /. L["rule"]) + brGOut[L, {rc[F, T]}]], rat && below[[3]],
   rc[K["F"], (below[[4]] /. L["rule"]) + brGOut[L, {rc[F, T1]}]]}];

brGConstantRoot::usage = "brGConstantRoot[L, q, Z] is the constant extension record of k by ONE root \"gen0\" of the irreducible q(Z) with constant coefficients (as brGConstantSplitting).";
brGConstantRoot[L_Association, q_, Z_Symbol] := Module[{s = Unique["Bronstein`Private`brs"], ad, F = L["F"], rule, n = Exponent[q, Z], pr, E},
  ad = brDFAdjoin[L["low"], q /. Z -> s, s, None];
  rule = If[fieldExtQ[F], {F["t"] -> rc[ad["K"]["F"], F["t"] /. ad["old"]]}, {}];
  pr = brGPrimitive[ad["K"], L["low"], rule, n, {If[n === 1, 1, ad["root"]]}];
  If[pr === None, throwInternal["brGConstantRoot"]];
  <|"K" -> ad["K"], "low" -> L["low"], "rule" -> rule, "n" -> n, "gen" -> pr[[1]], "gen0" -> ad["root"], "Pinv" -> pr[[2]], "Z" -> Z, "q" -> q|>];

brGDropConstants::usage = "brGDropConstants[e, x] is e without its additive terms free of x.";
brGDropConstants[e_, x_Symbol] := If[Head[e] === Plus, Select[e, !FreeQ[#, x] &], If[FreeQ[e, x], 0, e]];

brGExpression::usage = "brGExpression[terms, x] is the surface expression of the terms of brGInt: the smallest of the forms of the sum of the \"Alg\" terms without additive constants, then the logarithms.";
brGExpression[terms_List, x_Symbol] := Module[{alg = Total[Cases[terms, {"Alg", e_} :> e]]},
  alg = First[SortBy[brGDropConstants[#, x] & /@ {alg, Together[alg], Expand[alg], Expand[Together[alg]]}, LeafCount]];
  alg + Total[Function[t, Switch[t[[1]],
    "Log", t[[2]] Log[t[[3]]],
    "Sum", With[{q = t[[3]] /. t[[4]] -> Slot[1], body = Total[(#[[1]] Log[#[[2]]]) & /@ t[[5]]] /. t[[4]] -> Slot[1]},
      RootSum[Function[q], Function[body]]/t[[2]]]]] /@ Select[terms, First[#] =!= "Alg" &]]];

brGRun::usage = "brGRun[expr] evaluates expr with the memos of the general engine (level records, places, constants) local to it.";
SetAttributes[brGRun, HoldFirst];
brGRun[expr_] := Block[{brGLevelMemo = <||>, brPlaceMemo = <||>}, expr];

brGeneralIntegrate::usage = "brGeneralIntegrate[f, x] is an elementary antiderivative of f by the general algorithm of [B90] (algebraic functions at any level of the tower), unverified on the surface; throws NonElementary or Unimplemented.";
brGeneralIntegrate[f_, x_Symbol] := brGRun[Module[{T = brDFTower[f, x]}, brGExpression[First[brGInt[T["K"], T["f"]]], x]]];

Bronstein`$GeneralCurves::usage = "Bronstein`$GeneralCurves = True makes Method -> \"Bronstein\" decide every integrand by the general engine (algebraic functions at any level of the tower), for differential testing; by default (Automatic) that engine decides what the single-radical routes leave open (brGeneralQ[]), and False turns it off.";
Bronstein`$GeneralCurves = Automatic;

brGeneralQ::usage = "brGeneralQ[] is True when the general engine may run after the single-radical routes: Bronstein`$GeneralCurves when it is True or False, else (Automatic) with Method -> \"Bronstein\", at the cascade's own stage for it (Integrate`$BronsteinGeneralStage) and outside Integrate. The early cascade stage leaves such integrands to the stages after it, whose answers are often smaller.";
brGeneralQ[] := Switch[Bronstein`$GeneralCurves,
  True, True, False, False,
  _, TrueQ[Integrate`PinnedMethodQ[]] || TrueQ[Integrate`$BronsteinGeneralStage] || !TrueQ[Integrate`InsideQ[]]];

brGeneralTry::usage = "brGeneralTry[f, x, rules, cert, back] (back: rules when omitted) is the general engine on f, whose symbols in rules stand for constants: the antiderivative with the constants put back by the rules back, {\"not elementary\", reason} when cert and the certificate does not depend on the sign of a parameter (brParamBranch), or the tragerFail object.";
brGeneralTry[f_, x_Symbol, rules_List, cert_, back_ : Automatic] := Block[{brParamBranch = False, tragerSampleValues = rules, tragerConstantI = False, tragerAlgConstants = {}, tragerBaseOverride = None, tragerParams = tragerParamsOf[f, x]},
  With[{F = brCatch[brGeneralIntegrate[f, x]]},
    brVerbose[1, "general engine (GeneralIntegrate.m)", "result" -> F];
    Which[
      !brFailQ[F], F //. If[back === Automatic, rules, back],
      First[brFailTag[F]] === "NonElementary" && TrueQ[cert] && !brParamBranch, AppendTo[tragerParamProved, f /. rules]; failToList[F],
      True, F]]];

brOption["DependentLogRounds"] = 4;
brOption["DependentLogTime"] = 10;
brDependentLogRetry::usage = "brDependentLogRetry[f, x, deps] integrates f with every dependent logarithm Log[u] of deps = {{Log[u], s}, ...} written s + tau, tau a new constant with the value of Log[u] - s at the sample point, and tau -> Log[u] - s put back: Log[u] - s is locally constant, so the answer holds on every region, where one found with tau = 0 holds near the sample point only. A verified antiderivative, or None: never a certificate. New dependent logarithms are treated in further rounds (brOption[\"DependentLogRounds\"]). brDependentLogTimed bounds its time.";
brDependentLogRetry[f_, x_Symbol, deps0_List] := Module[{g = f, deps = deps0, sample = {}, back = {}, F, t, v},
  Do[
    If[deps === {}, Return[None, Module]];
    Do[
      t = Unique["Bronstein`Private`brKappa"];
      v = (d[[1]] - d[[2]]) /. sample /. x -> brDFSampleX[];
      AppendTo[sample, t -> v]; AppendTo[back, t -> d[[1]] - d[[2]]];
      g = g /. d[[1]] -> d[[2]] + t,
      {d, DeleteDuplicatesBy[deps, First]}];
    brDependentLogs = {};
    F = brGeneralTry[g, x, sample, False, back];
    If[!brFailQ[F] && !ListQ[F], Return[If[TrueQ[antiderivativeQ[f, F, x]], F, None], Module]];
    deps = brDependentLogs,
    {brOption["DependentLogRounds"]}];
  None];

brDependentLogBudget::usage = "brDependentLogBudget[] is the CPU time for all dependent-logarithm retries of one call: brOption[\"DependentLogTime\"] seconds when the method is pinned, 3/10 of that in the Automatic cascade.";
brDependentLogBudget[] := If[TrueQ[Integrate`InsideQ[]] && !TrueQ[Integrate`PinnedMethodQ[]], 3/10, 1] brOption["DependentLogTime"];

brDependentLogLeft::usage = "brDependentLogLeft is the CPU time left for the dependent-logarithm retries of the current outermost BronsteinIntegrate (brDependentLogBudget[] seconds in all), None outside one.";
brDependentLogLeft = None;
brDependentLogTimed::usage = "brDependentLogTimed[f, x, deps] is brDependentLogRetry[f, x, deps] within the time left (brDependentLogLeft), which it reduces; None when that is used up.";
brDependentLogTimed[f_, x_Symbol, deps_List] := Module[{left = If[brDependentLogLeft === None, brDependentLogBudget[], brDependentLogLeft], t0 = TimeUsed[], F},
  If[left < 1/10, Return[None, Module]];
  F = Quiet[Internal`CPUTimeConstrained[brDependentLogRetry[f, x, deps], left, None]];
  If[brDependentLogLeft =!= None, brDependentLogLeft = left - (TimeUsed[] - t0)];
  F];

brRadicalBase::usage = "brRadicalBase[f, x] is {g, u, n, l}: the integrand g(u) = f dx/du for l = u^n, when the radicals of f whose base is rational in x are all powers of ONE linear polynomial l of x (rational coefficients) and f is not algebraic; None otherwise. u = l^(1/n) generates the same field (Q(x)(Sqrt[x]) = Q(u)), so g is elementary iff f is, and the levels above it stand on a rational function field instead of an algebraic one. Log[l] = n Log[u] holds on the principal branch, since Arg[u] is in (-Pi/n, Pi/n].";
brRadicalBase[f_, x_Symbol] := Module[{rads, l, n, a, b, g, u = brRadicalVar},
  rads = DeleteDuplicates[Cases[f, Power[c_, r_Rational] /; !FreeQ[c, x] && brRationalInQ[c, x] :> {c, Denominator[r]}, {0, Infinity}]];
  If[rads === {} || Length[Union[rads[[All, 1]]]] =!= 1, Return[None, Module]];
  l = rads[[1, 1]]; n = LCM @@ rads[[All, 2]];
  If[!PolynomialQ[l, x] || Exponent[l, x] =!= 1, Return[None, Module]];
  {b, a} = CoefficientList[l, x];
  If[!rationalNumberQ[a] || !rationalNumberQ[b], Return[None, Module]];
  g = (f //. {Power[l, r_Rational] :> u^(n r), Log[l] -> n Log[u]}) /. x -> (u^n - b)/a;
  If[brRationalInQ[g, u], None, {n/a u^(n - 1) g, u, n, l}]];
brRadicalVar::usage = "brRadicalVar is the variable u of brRadicalBase (one fixed symbol).";

brRationalInQ::usage = "brRationalInQ[e, x] is True when x occurs in e only through sums, products and integer powers.";
brRationalInQ[e_, x_Symbol] := FreeQ[e, x] || e === x ||
  (MemberQ[{Plus, Times}, Head[e]] && AllTrue[List @@ e, brRationalInQ[#, x] &]) ||
  (Head[e] === Power && IntegerQ[e[[2]]] && brRationalInQ[e[[1]], x]);

brRadicalBaseRoute::usage = "brRadicalBaseRoute[f, x] is brGeneralRoute of the integrand in u = l^(1/n) (brRadicalBase), with u put back and the antiderivative verified for f; its certificate is one for f. None when the substitution does not apply or does not decide.";
brRadicalBaseRoute[f_, x_Symbol] := Module[{s = brRadicalBase[f, x], F, u, n, l},
  If[s === None, Return[None, Module]];
  {u, n, l} = Rest[s];
  brVerbose[1, "general engine: radical of a linear base, l = u^n", "l" -> l, "n" -> n];
  F = brGeneralRoute[First[s], u];
  If[F === None || ListQ[F], Return[F, Module]];
  F = F /. Log[u] -> Log[l]/n /. u -> l^(1/n);
  If[TrueQ[antiderivativeQ[f, F, x]], brGPresent[f, F, x], None]];

brGeneralRoute::usage = "brGeneralRoute[f, x] is the verified antiderivative of f by the general engine, {\"not elementary\", reason} for a certificate, or None when it does not decide. Constants are elements of the tower's field here, so the constant-field settings of the single-radical routes are switched off. Transcendental constants are hidden behind symbols in a second run (brHideConstants).";
brGeneralRoute[f_, x_Symbol] := Block[{brDependentLogs = {}}, Module[{F, h, deps},
  If[!brGeneralQ[], Return[None, Module]];
  F = brRadicalBaseRoute[f, x]; If[F =!= None, Return[F, Module]];
  F = brGeneralTry[f, x, {}, True];
  deps = brDependentLogs;
  If[MatchQ[F, tragerFail["Unimplemented", _, a_Association /; MemberQ[{"DField:constants", "DField:log-offset", "DField:exp-offset"}, a["site"]]]] ||
     (brFailQ[F] && First[brFailTag[F]] =!= "NonElementary" && !FreeQ[f /. Power[E, _] -> 0, E]),
    h = Block[{tragerParams = tragerParamsOf[f, x]}, brHideConstants[f, x]];
    If[h[[2]] =!= {}, F = brGeneralTry[h[[1]], x, h[[2]], h[[3]]]]];
  If[ListQ[F], Return[F, Module]];
  (* dependent logarithms: once more with their locally constant differences explicit *)
  If[deps =!= {} && (brFailQ[F] || !TrueQ[antiderivativeQ[f, F, x]]),
    F = brDependentLogTimed[f, x, deps]; Return[If[F === None, None, brGPresent[f, F, x]], Module]];
  If[brFailQ[F], Return[None, Module]];
  If[!TrueQ[antiderivativeQ[f, F, x]],
    brVerbose[1, "general engine: the antiderivative is not confirmed on the surface", "F" -> F]; Return[None, Module]];
  brGPresent[f, F, x]]];

brGPresent::usage = "brGPresent[f, F, x] is the real-form presentation of the verified antiderivative F of the general engine (brPresentable, bounded by brOption[\"GeneralPresentationTime\"] seconds, 4 times that when the method is pinned), kept when it is no larger than F or removes complex numbers; else F.";
brOption["GeneralPresentationTime"] = 2;
brGPresent[f_, F_, x_Symbol] := With[{G = Quiet[Internal`CPUTimeConstrained[brPresentable[f, F, x], Min[If[TrueQ[Integrate`PinnedMethodQ[]], 4, 1] brOption["GeneralPresentationTime"], brPresentationTime[]], F]]},
  If[LeafCount[G] <= LeafCount[F] || (!FreeQ[F, _Complex] && FreeQ[G, _Complex]), G, F]];
