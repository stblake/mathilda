(* Print every result; run twice (FLINT engine / MATHILDA_GB_FLINT=off) and diff. *)
SeedRandom[ToExpression[Environment["SEED"]]];
vars = {x, y, z, w};
rp[nv_, deg_, nt_, c_, extra_] := Total[Table[RandomInteger[{-c, c}] RandomChoice[extra] Times @@ (vars[[;; nv]]^RandomInteger[{0, deg}, nv]), {nt}]];
out[k_, tag_, e_] := Print[k, " ", tag, " ", InputForm[e]];
Do[
  nv = RandomInteger[{2, 4}]; ng = RandomInteger[{1, 4}];
  sys = Table[rp[nv, RandomInteger[{1, 3}], RandomInteger[{1, 4}], 4, {1}], {ng}];
  o = RandomChoice[{Lexicographic, DegreeReverseLexicographic, DegreeLexicographic}];
  out[k, "Q " <> ToString[o], TimeConstrained[GroebnerBasis[sys, vars[[;; nv]], MonomialOrder -> o], 20, $Aborted]];
  out[k, "elim", TimeConstrained[GroebnerBasis[sys, vars[[;; nv - 1]], {vars[[nv]]}], 20, $Aborted]];
  out[k, "Eliminate", TimeConstrained[Eliminate[Thread[sys == 0], vars[[nv]]], 20, $Aborted]];
  out[k, "Z", TimeConstrained[GroebnerBasis[sys, vars[[;; nv]], CoefficientDomain -> Integers], 20, $Aborted]];
  psys = Table[rp[nv, RandomInteger[{1, 2}], RandomInteger[{1, 4}], 3, {1, a, a + 1}], {ng}];
  out[k, "RF", TimeConstrained[GroebnerBasis[psys, vars[[;; nv]], CoefficientDomain -> RationalFunctions], 20, $Aborted]];
  out[k, "Param", TimeConstrained[GroebnerBasis[psys, vars[[;; nv]]], 20, $Aborted]],
  {k, ToExpression[Environment["N"]]}];
