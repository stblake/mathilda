(* multilog.m -- stress of the m-term new-logarithm fold (campaign II Phase 1,
   Lemma T24.1): F = Log[v] (a Log[p1^i p2^j / p3^k] + rest) with p_i base
   polynomials in E^u (or u), so the integrator meets several new logarithms
   Log[p_i] whose combination only is a tower level.  D[F] is elementary: a
   False is a FALSECERT.  Usage:
     SEED=1 N=40 ./Mathilda -file tools/bronstein_stress/multilog.m *)
SeedRandom[ToExpression[Environment["SEED"]]];
ps = {{1 + E^u, 1 + E^(2 u), 2 + E^u, E^u + u, 1 + E^u + E^(2 u)},
      {1 + u, 1 + u^2, 2 + u, u^2 + u + 1, 3 + u^2},
      {1 + Tanh[u], 2 + Tanh[u], 1 + Tanh[u]^2}};
vs = {Log[u], Log[1 + u], Log[u + E^u], Log[2 + u^2]};
cnt = <|"True" -> 0, "False" -> 0, "undec" -> 0, "TO" -> 0|>;
Do[
  pp = RandomChoice[ps]; {p1, p2, p3} = RandomSample[pp, 3];
  arg = p1^RandomInteger[{1, 2}] p2^RandomInteger[{-2, 2}] / p3^RandomInteger[{0, 1}];
  V = RandomChoice[vs];
  F = V^RandomInteger[{1, 2}] RandomChoice[{1, 2, -1, 1/2}] Log[arg] +
      RandomChoice[{0, 1, u, V}] RandomChoice[{Log[p1], Log[p2] Log[p3], p1/p2, 0}];
  f = D[F, u];
  r = TimeConstrained[Quiet[Risch`ElementaryIntegralQ[f, u]], 60, "TO"];
  k = Which[r === True, "True", r === False, "False", r === "TO", "TO", True, "undec"];
  cnt[k]++;
  If[k === "False", Print["FALSECERT ", InputForm[F]]];
  If[k === "undec", Print["UNDEC ", InputForm[F], " ", Risch`RischDECertifiedReason[]]],
  {i, ToExpression[Environment["N"]]}];
Print[cnt];
