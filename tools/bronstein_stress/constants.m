(* constants.m -- stress of the Schanuel route (campaign II Phase 3, Lemma
   T25.1): transcendental constants (Log of rationals, Pi, E, E^Sqrt[2]) beside
   logarithmic kernels.  FAM=E: D[F] with F elementary by construction -- a
   False is a FALSECERT.  FAM=X: Log-polynomial integrands with a dilogarithm
   or Ei obstruction, whose verdicts are counted (a True is checked by
   differentiating Integrate's answer).  Usage:
     SEED=1 N=40 FAM=E ./Mathilda -file tools/bronstein_stress/constants.m *)
SeedRandom[ToExpression[Environment["SEED"]]];
fam = Environment["FAM"]; nn = ToExpression[Environment["N"]];
cs = {Log[2], Log[3], Log[6], Log[3/2], Log[10], Pi, E, I Pi, Log[2] + Pi, Pi^2, Log[2]^2, Log[2] Log[3], E^Sqrt[2], 1/Log[2]};
ks = {Log[u], Log[1 + u], Log[2 u], Log[3 + u], Log[u^2 + 1], ArcTan[u], E^u, Log[6 u^2], Log[u/2], Log[-u]};
rr = {1, u, 1 + u, u^2, 1/u, 1/(1 + u)};
cnt = <|"True" -> 0, "False" -> 0, "undec" -> 0, "TO" -> 0|>;
Do[
  F = Sum[RandomChoice[cs] RandomChoice[rr] Product[RandomChoice[ks], {RandomInteger[{1, 2}]}], {RandomInteger[{1, 3}]}];
  f = If[fam === "E", Expand[D[F, u]], F RandomChoice[{1/(1 + u), 1/(2 + u), 1/u}]];
  r = TimeConstrained[Quiet[Risch`ElementaryIntegralQ[f, u]], 60, "TO"];
  k = Which[r === True, "True", r === False, "False", r === "TO", "TO", True, "undec"];
  cnt[k]++;
  Which[
    fam === "E" && k === "False", Print["FALSECERT ", InputForm[F]],
    fam === "X" && k === "True",
      g = TimeConstrained[Integrate[f, u], 60, $Failed];
      If[FreeQ[g, Integrate] && g =!= $Failed && PossibleZeroQ[D[g, u] - f], Null, Print["TRUE-UNVERIFIED ", InputForm[f]]]],
  {i, nn}];
Print["DONE ", cnt];
