(* Dense random systems (more S-pairs, more syzygies): F5 against F4 mod p. *)
SeedRandom[ToExpression[Environment["SEED"]]];
vars = {x, y, z, w, u};
dense[nv_, d_] := Total[RandomInteger[{-9, 9}] # & /@ Select[Flatten[Outer[Times, Sequence @@ Table[vars[[i]]^Range[0, d], {i, nv}]]], Exponent[#, vars[[1]]] >= 0 && Total[Exponent[#, vars[[;; nv]]]] <= d &]];
bad = 0; tot = 0;
Do[
  nv = RandomInteger[{2, 4}]; ng = RandomInteger[{nv - 1, nv + 1}];
  sys = Table[dense[nv, RandomInteger[{1, 3}]] + RandomInteger[{-3, 3}] vars[[RandomInteger[{1, nv}]]]^RandomInteger[{2, 4}], {ng}];
  o = RandomChoice[{Lexicographic, DegreeReverseLexicographic, DegreeLexicographic}];
  p = RandomChoice[{7, 101, 32003, 2147483629}];
  ms = Quiet[Table[TimeConstrained[GroebnerBasis[sys, vars[[;; nv]], MonomialOrder -> o, Method -> m, Modulus -> p], 30, $Aborted], {m, {"F5", "F4"}}]];
  If[FreeQ[ms, $Aborted], tot++; If[ms[[1]] =!= ms[[2]], bad++; Print["MISMATCH ", o, " ", p, " ", InputForm[sys]]]],
  {k, ToExpression[Environment["N"]]}];
Print["dense seed ", Environment["SEED"], ": ", tot, " comparisons, ", bad, " mismatches"];
