(* The reference's NDSolve on the same problems (timing and accuracy only; it
   is not a ground truth).  Run: wolframscript -file bench_ref.wls *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "problems.m"}]];
benchRef[name_, meth_, rtol_] := Module[{p = probs[name], s, tm, n = 0, y, err, ag, pg, t1},
  t1 = p[[3, 3]];
  pg = -Log10[rtol]; ag = -Log10[rtol p[[5]]];
  tm = Min[Table[First@AbsoluteTiming[s = Quiet@NDSolve[p[[1]], p[[2]], p[[3]], Method -> meth,
        PrecisionGoal -> pg, AccuracyGoal -> ag, MaxSteps -> 10^6]], {3}]];
  Quiet@NDSolve[p[[1]], p[[2]], p[[3]], Method -> meth, PrecisionGoal -> pg, AccuracyGoal -> ag,
     MaxSteps -> 10^6, StepMonitor :> n++];
  If[Head[s] =!= List, Return[{name, meth, N[rtol], "FAIL", n, tm}]];
  y = Through[(p[[2]] /. s[[1]])[t1]];
  err = Max[Abs[y - p[[4]]]/(p[[5]] + Abs[p[[4]]])];
  {name, meth, N[rtol], err, n, tm}];
methods = {Automatic, "BDF", "StiffnessSwitching", "LSODA",
   {"ImplicitRungeKutta", "Coefficients" -> "ImplicitRungeKuttaRadauIIACoefficients", "DifferenceOrder" -> 5},
   {"Extrapolation", Method -> "LinearlyImplicitEuler"}};
Do[Print[TimeConstrained[benchRef[nm, m, r], 120, {nm, m, r, "TIMEOUT"}]],
  {nm, Keys[probs]}, {m, methods}, {r, {10^-4, 10^-6, 10^-8, 10^-10}}];
