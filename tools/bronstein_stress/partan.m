(* partan.m -- stress of the parametric Risch DE over towers with a hypertangent
   level (campaign II Phase 1 part 2, v0.7764): random y0 in K, random g_i and
   constants c_i, g0 = D y0 + f y0 - c.g (solvable) or a random g0; every
   answer is checked against its identity, a "NoSolution" on a solvable case is
   a FALSECERT.  Usage:
     SEED=1 N=50 ./Mathilda -file tools/bronstein_stress/partan.m
   Prints one line per failure and the tally; 0 falsecert / 0 wrong expected.
   COMPLEX=1 puts I into f, the coefficients and the c_i (complex data: the
   split of rde_par_realify must then complexify the caller's unknowns). *)
SeedRandom[ToExpression[Environment["SEED"]]];
cplx = Environment["COMPLEX"] === "1";
towers = {
  {{Tan[x]}, Tan[x], {0, 1/x, -2 Tan[x], -Tan[x] + 1/x, x Tan[x], -Tan[x], -3 Tan[x] + x, 2/(1+x)}},
  {{Log[x], Tan[x]}, Tan[x], {0, 1/x, -2 Tan[x], -Tan[x] + Log[x], 1/(x Log[x])}},
  {{Tan[x], E^x}, E^x, {0, 1, -Tan[x], 2 - Tan[x], 1/x}},
  {{Tan[x^2]}, Tan[x^2], {0, -4 x Tan[x^2], -2 x Tan[x^2] + 1/x, x}},
  {{E^x, Tan[x]}, Tan[x], {0, -2 Tan[x], -Tan[x] + E^x, 1}},
  {{Tan[x], Log[x]}, Log[x], {0, 1/x, Tan[x], -1/x}}};
cnt = <|"ok"->0, "nosol"->0, "fail"->0, "wrong"->0, "falsecert"->0, "to"->0|>;
Do[
  {ks, top, fs} = RandomChoice[towers]; low = DeleteCases[ks, top];
  rp := RandomChoice[Join[{1, x, 1+x, 1/x}, low, {1/(1+x)}, If[cplx, {I, 1 + I x}, {}]]];
  ry := Sum[RandomInteger[{-2, 2}] rp top^k, {k, 0, RandomInteger[{0, 2}]}];
  f = RandomChoice[fs] + If[cplx, RandomChoice[{0, I, I/x}], 0]; y0 = ry; m = RandomInteger[{1, 2}];
  gs = Table[ry, {m}]; cs = RandomInteger[{-3, 3}, m] + If[cplx, I RandomInteger[{-2, 2}, m], 0];
  solvable = RandomReal[] < 0.7;
  g0 = If[solvable, Together[D[y0, x] + f y0 - cs.gs], ry + top^2/(x^2+2)];
  t0 = AbsoluteTime[];
  r = TimeConstrained[Risch`ParametricRischDE[f, Join[{g0}, gs], x, ks], 30, "TO"];
  chk[e_] := Together[e /. {Sec[x] -> Sqrt[1 + Tan[x]^2], Sec[x^2] -> Sqrt[1 + Tan[x^2]^2]}] === 0;
  Which[
    r === "TO", cnt["to"]++; Print["TO ", InputForm[{ks, f, g0, gs}]],
    r === "NoSolution", If[solvable, cnt["falsecert"]++; Print["FALSECERT ", InputForm[{ks, f, y0, gs, cs}]], cnt["nosol"]++],
    ListQ[r], If[chk[D[r[[1]], x] + f r[[1]] - g0 - r[[2]].gs], cnt["ok"]++, cnt["wrong"]++; Print["WRONG ", InputForm[{ks, f, g0, gs, r}]]],
    True, cnt["fail"]++; Print["FAIL ", InputForm[{ks, f, g0, gs}], " ", Risch`RischDECertifiedReason[], " ", r]],
  {i, ToExpression[Environment["N"]]}];
Print[cnt];
