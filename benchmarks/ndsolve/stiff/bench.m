(* Mathilda side of the stiff benchmark.  Run from the repository root:
     ./Mathilda -file benchmarks/ndsolve/stiff/bench.m
   Prints {problem, method, rtol, error, steps, rejected, f evals, J evals,
   LUs, seconds}; the error is max_i |y_i - yref_i| / (atol_scale + |yref_i|)
   at the end point, atol = rtol * atol_scale. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "problems.m"}]];
methods = {"Radau", "BDF", "NDF", "LSODA", "VODE", Automatic, "StiffnessSwitching",
   {"Extrapolation", Method -> "LinearlyImplicitEuler"},
   {"ImplicitRungeKutta", "Coefficients" -> "ImplicitRungeKuttaRadauIIACoefficients", "DifferenceOrder" -> 9}};
Do[Print[TimeConstrained[bench[nm, m, r, 3], 120, {nm, m, r, "TIMEOUT"}]],
  {nm, Keys[probs]}, {m, methods}, {r, {10^-4, 10^-6, 10^-8, 10^-10}}];
