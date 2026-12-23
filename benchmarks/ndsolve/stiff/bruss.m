(* Brusselator 1-D reaction-diffusion by the method of lines (Hairer & Wanner
   II, BRUSS): 2N equations, banded Jacobian (half-bandwidth 2 in the
   interleaved ordering u1, v1, u2, v2, ...). *)
brussSystem[nn_] := Module[{a = 1/50 (nn + 1)^2, u, v, eqs, ics, x},
  u = Table[Symbol["bu" <> ToString[i]], {i, nn}];
  v = Table[Symbol["bv" <> ToString[i]], {i, nn}];
  x = Table[i/(nn + 1), {i, nn}];
  eqs = Flatten[Table[{
      u[[i]]'[t] == 1 + u[[i]][t]^2 v[[i]][t] - 4 u[[i]][t] + a (If[i == 1, 1, u[[i - 1]][t]] - 2 u[[i]][t] + If[i == nn, 1, u[[i + 1]][t]]),
      v[[i]]'[t] == 3 u[[i]][t] - u[[i]][t]^2 v[[i]][t] + a (If[i == 1, 3, v[[i - 1]][t]] - 2 v[[i]][t] + If[i == nn, 3, v[[i + 1]][t]])},
     {i, nn}]];
  ics = Flatten[Table[{u[[i]][0] == 1 + Sin[2 Pi x[[i]]], v[[i]][0] == 3}, {i, nn}]];
  {Join[eqs, ics], Riffle[u, v], {t, 0, 10}}];
brussBench[nn_, meth_, rtol_] := Module[{sys = brussSystem[nn], s, tm, st},
  tm = First@AbsoluteTiming[s = NDSolve[sys[[1]], sys[[2]], sys[[3]], Method -> meth,
        PrecisionGoal -> -Log10[rtol], AccuracyGoal -> -Log10[rtol]]];
  st = Internal`NDSolveStatistics[];
  {nn, meth, N[rtol], st["Steps"], st["FunctionEvaluations"], st["JacobianEvaluations"], st["LUDecompositions"], st["Jacobian"], tm,
   Through[(sys[[2, {1, 2, -2, -1}]] /. s[[1]])[10]]}];
