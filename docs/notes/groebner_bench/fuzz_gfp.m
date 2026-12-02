(* Differential fuzz: F5 and F4 against Buchberger, reduced bases must be identical. *)
SeedRandom[ToExpression[Environment["SEED"]]];
vars = {x, y, z, w};
rp[nv_, deg_, nt_, c_] := Total[Table[RandomInteger[{-c, c}] Times @@ (vars[[;; nv]]^RandomInteger[{0, deg}, nv]), {nt}]];
bad = 0; tot = 0;
Do[
  nv = RandomInteger[{2, 4}]; ng = RandomInteger[{1, 4}];
  sys = Table[rp[nv, RandomInteger[{1, 3}], RandomInteger[{1, 5}], 5], {ng}];
  o = RandomChoice[{Lexicographic, DegreeReverseLexicographic, DegreeLexicographic}];
  mod = RandomChoice[{{Modulus -> 7}, {Modulus -> 101}, {Modulus -> 32003}, {}}];
  ref = TimeConstrained[GroebnerBasis[sys, vars[[;; nv]], MonomialOrder -> o, Method -> "Buchberger", Sequence @@ mod], 20, $Aborted];
  If[ref =!= $Aborted,
    Do[
      g = Quiet[TimeConstrained[GroebnerBasis[sys, vars[[;; nv]], MonomialOrder -> o, Method -> m, Sequence @@ mod], 20, $Aborted]];
      tot++;
      If[g =!= $Aborted && g =!= ref, bad++; Print["MISMATCH ", m, " ", o, " ", mod, " ", InputForm[sys], "\n  ref ", InputForm[ref], "\n  got ", InputForm[g]]],
      {m, {"F5", "F4"}}]],
  {k, ToExpression[Environment["N"]]}];
Print["seed ", Environment["SEED"], ": ", tot, " comparisons, ", bad, " mismatches"];
