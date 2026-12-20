(* ::Package:: *)

(* ========================================================================== *)
(* Data.m -- Bertrand`BertrandData[f, x]: the intermediate objects of         *)
(*           Bertrand's algorithm as an Association, for inspection.          *)
(*                                                                            *)
(* The same stages as btIntegrate / btCore (Model.m, Hermite.m, Residues.m,   *)
(* Torsion.m, LogPart.m), run with their results collected instead of        *)
(* printed by the Bertrand`$VerboseLevel trace.  Two differences from the    *)
(* integrator, both so that every object can be shown:                       *)
(*   - the log part is always the Q-basis construction (the integrator runs  *)
(*     the per-orbit construction first for a large residue field), so the  *)
(*     basis divisors E_i and their orders are always there;                 *)
(*   - the order of each E_i is computed at EVERY good prime (the integrator *)
(*     needs it at the first one only), and a divisor of infinite order is   *)
(*     reported in the data instead of ending the run at once.               *)
(* No antiderivative is assembled.  Field elements are written as explicit   *)
(* algebraic numbers (btRender).  Every symbol in the result is public: the  *)
(* model variable t and the residue variable Z are minted by Unique in the   *)
(* caller's context.                                                         *)
(* ========================================================================== *)

btDataTorsion::usage = "btDataTorsion[F, f, Es, x] is the torsion data of the basis divisors Es over F on w^2 = f: <|\"GoodPrimes\" -> {p, ...}, \"OrdersModP\" -> {<|p -> order of E_i mod p, ...|>, ...}, \"CandidateOrders\" -> {n_i, ...}|>, n_i the only possible order of E_i (btCandidateOrder from the first two good primes), Infinity when none exists or when n_i fails to kill E_i at a further good prime (the screen of btTorsionOrders).";
btDataTorsion[F_Association, f_, Es_List, x_Symbol] := Module[{g = btGenus[f, x], gps, ords, cands},
  If[Es === {}, Return[<|"GoodPrimes" -> {}, "OrdersModP" -> {}, "CandidateOrders" -> {}|>, Module]];
  gps = btGoodPrimes[F, f, Es, x, btOption["Primes"] + btOption["ScreenPrimes"]];
  ords = Table[
    Association[(#["p"] -> btOrderModP[#["E"][[i]], #["f"], g, x, #["p"]]) & /@ gps],
    {i, Length[Es]}];
  cands = Table[
    With[{n = btCandidateOrder[ords[[i]][gps[[1]]["p"]], gps[[1]]["p"], gps[[2]]["E"][[i]],
                               gps[[2]]["f"], g, x, gps[[2]]["p"]]},
      If[n =!= Infinity &&
           AnyTrue[Drop[gps, 2], !btCantorZeroQ[btCantorMultiple[#["E"][[i]], n, #["f"], g, x, #["p"]]] &],
        Infinity, n]],
    {i, Length[Es]}];
  <|"GoodPrimes" -> (#["p"] & /@ gps), "OrdersModP" -> ords, "CandidateOrders" -> cands|>];

btDataRun::usage = "btDataRun[f, x] is the body of Bertrand`BertrandData, run inside the integrator's scope (BertrandIntegrate's Block and btDescent).";
btDataRun[f0_, x_Symbol] := Module[
  {acc = <||>, put, run, m, f, B, g, root, t, s, om, F0, var, fm, Bm, her, res, F, tor, gens, logs},
  put[k_, v_] := (acc[k] = v);
  run = Catch[catchTrager[
    btScopeCheck[f0, x];
    If[Unnest`NestedRadicalQ[f0, x],
      throwDecline["nested radicals (BertrandData covers one square root of a rational function)"]];
    m = btModel[f0, x];
    f = m["f"]; B = m["B"]; g = m["g"];
    put["Genus", g]; put["Curve", f]; put["w", m["w"]];
    put["RationalPart", m["A"]]; put["B", B];
    If[Together[B] === 0, Throw["rational", "btData"]];
    With[{P = Together[B f]},
      If[PolynomialQ[P, x] && Exponent[P, x] <= g - 1,
        throwNonElementary["the integrand is a nonzero holomorphic differential (first kind)", <|"P" -> P|>]]];
    (* the model: odd degree as it is, even degree with a Weierstrass point moved to infinity *)
    If[OddQ[Exponent[f, x]],
      F0 = fieldQ[]; var = x; fm = f; Bm = B;
      put["OddModel", f]; put["ModelVariable", x]; put["WeierstrassPoint", Infinity];
      put["Transformation", None]; put["WeierstrassPolynomial", None],
      root = btEvenRoot[f, x];
      t = Unique["t"]; var = t;
      If[root["mu"] === None,
        F0 = fieldQ[]; om = btOddModel[B, f, x, root["a"], t],
        s = Unique["s"];
        F0 = fieldNF[s, root["mu"] /. x -> s, root["a"]];
        om = btOddModel[B, f, x, s, t]];
      fm = kc[F0, om["f"]]; Bm = om["B"];
      put["OddModel", btRender[F0, fm, t]]; put["ModelVariable", t];
      put["WeierstrassPoint", root["a"]];
      put["Transformation", x -> root["a"] + 1/t];
      put["WeierstrassPolynomial", root["mu"]]];
    (* Hermite reduction: B w dx = d(U w) + P/(Q w) dx on the model *)
    her = btHermite[F0, Bm, fm, var];
    put["Hermite", {btRenderRational[F0, her["U"], var], btRender[F0, her["P"], var], btRender[F0, her["Q"], var]}];
    If[her["P"] === 0, Throw["algebraic", "btData"]];
    If[btDeg[her["Q"], var] <= 0,
      throwNonElementary["the Hermite remainder is a nonzero holomorphic differential (first kind)", <|"P" -> her["P"]|>]];
    (* residues, their Q-basis, the basis divisors *)
    res = btResidues[F0, her["P"], her["Q"], kc[F0, fm], var];
    F = res["F"];
    put["ResiduePolynomial", btRenderPolynomialOver[F0, res["R"]]];
    put["ResidueField", If[F["Type"] === "Q", "Q", F["mu"]]];
    put["Residues", btRenderNumber[fieldValue[F, #]] & /@ res["roots"]];
    put["QBasis", btRenderNumber[fieldValue[F, #]] & /@ res["basis"]];
    put["Divisors", {btRender[F, #[[1]], var], btRender[F, #[[2]], var]} & /@ res["E"]];
    (* torsion: good primes, the order at each, the candidate orders *)
    tor = btDataTorsion[F, res["f"], res["E"], var];
    put["GoodPrimes", tor["GoodPrimes"]]; put["OrdersModP", tor["OrdersModP"]];
    put["CandidateOrders", tor["CandidateOrders"]];
    If[MemberQ[tor["CandidateOrders"], Infinity],
      throwNonElementary["a residue divisor has infinite order in the Jacobian", <|"orders" -> tor["CandidateOrders"]|>]];
    (* the generators u + v w of n_i E_i, and the residual check *)
    gens = MapThread[btGenerator[F, #1[[1]], #1[[2]], #2, res["f"], var] &, {res["E"], tor["CandidateOrders"]}];
    put["Generators", If[# === None, None, {btRender[F, #[[1]], var], btRender[F, #[[2]], var]}] & /@ gens];
    If[MemberQ[gens, None],
      throwNonElementary["a residue divisor is not torsion: n D is not principal for its only possible order n", <|"n" -> tor["CandidateOrders"]|>]];
    logs = MapThread[{kc[F, #1/#2], #3[[1]], #3[[2]]} &, {res["basis"], tor["CandidateOrders"], gens}];
    put["LogCoefficients", btRenderNumber[fieldValue[F, #[[1]]]] & /@ logs];
    btResidual[F, res["P"], res["Q"], logs, res["f"], var];
    "elementary"], "btData"];
  (* the run's end: a verdict, or a Throw tag "btData" when no log part is
     needed (no hyperelliptic part, or a Hermite remainder of zero) *)
  Which[
    tragerFailQ[run],
      put["Verdict", Switch[run[[1]], "NonElementary", "NonElementary", "Internal", "Failed", _, "Declined"]];
      put["Reason", run[[2]]],
    run === "rational", put["Verdict", "Elementary"]; put["Reason", "no hyperelliptic part: the integrand is rational"],
    run === "algebraic", put["Verdict", "Elementary"]; put["Reason", "the Hermite remainder is zero: the integral is algebraic"],
    True, put["Verdict", "Elementary"]];
  acc];

btRenderRational::usage = "btRenderRational[F, r, x] is the rational function r in x over F written with explicit algebraic numbers (btRender on its numerator and denominator).";
btRenderRational[F_Association, r_, x_Symbol] := If[F["Type"] =!= "NF", Together[r],
  With[{nd = rcNumDen[F, r]}, Together[btRender[F, nd[[1]], x]/btRender[F, nd[[2]], x]]]];

btRenderPolynomialOver::usage = "btRenderPolynomialOver[F0, R] is the residue polynomial R with the generator of the base field F0 (Q(theta)) written as theta.";
btRenderPolynomialOver[F0_Association, R_] := If[F0["Type"] =!= "NF", R,
  Expand[R /. F0["t"] -> F0["theta"]]];

Unprotect[Bertrand`BertrandData];
Bertrand`BertrandData[f_, x_Symbol] := Block[
  {tragerConstantI = False, tragerAlgConstants = {}, tragerGeneralConstants = False, tragerParams = {},
   btCascade = False, btStart = TimeUsed[]},
  btDescent @ btDataRun[f, x]];
Protect[Bertrand`BertrandData];
