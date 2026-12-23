(* Automatic's pair selection: the work-precision sweep behind it.
   ./Mathilda -file benchmarks/ndsolve/rk/bench_auto_pairs.m > results_auto_pairs.tsv
   Every pair Automatic could choose, on the problems of problems.m, at
   AccuracyGoal = PrecisionGoal = k for k = 2, 2.5, ..., 14.  TSV: problem,
   method, k, steps, function evaluations, end-point error.  analyse_auto.py
   reads it (and results_auto.tsv) and prints the envelope ratios. *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "problems.m"}]]; Get[FileNameJoin[{dir, "truth.m"}]];
If[!ValueQ[names], names = {"scalar", "lotka", "arenstorf", "twobody", "bruss", "lorenz", "pleiades"}];
meths = {{"m3", {"ExplicitRungeKutta", "DifferenceOrder" -> 3}}, {"m4", {"ExplicitRungeKutta", "DifferenceOrder" -> 4}},
  {"m5", {"ExplicitRungeKutta", "DifferenceOrder" -> 5}}, {"m6", {"ExplicitRungeKutta", "DifferenceOrder" -> 6}},
  {"m7", {"ExplicitRungeKutta", "DifferenceOrder" -> 7}}, {"m8", {"ExplicitRungeKutta", "DifferenceOrder" -> 8}},
  {"m9", {"ExplicitRungeKutta", "DifferenceOrder" -> 9}},
  {"m9s8", {"ExplicitRungeKutta", "DifferenceOrder" -> 9, "StepSizeSafetyFactors" -> {0.8, 0.8}}},
  {"DOP853", "DOP853"}, {"DOPRI5", "DOPRI5"}, {"Auto", Automatic}};
ks = Range[2, 14, 1/2];
Print["problem\tmethod\ttol\tsteps\tnfev\terr"];
Do[{eqs, us, rng} = prob[name];
  Do[If[mm[[1]] == "m3" && k > 10, Continue[]];
    sol = Quiet[NDSolve[eqs, us, rng, Method -> mm[[2]], AccuracyGoal -> N[k], PrecisionGoal -> N[k], MaxSteps -> 10^7]];
    st = NDSolve`ExplicitStatistics[];
    err = Max[Abs[Through[(us /. sol[[1]])[rng[[3]]]] - truth[name]]];
    Print[name, "\t", mm[[1]], "\t", N[k], "\t", "Steps" /. st, "\t", "FunctionEvaluations" /. st, "\t", CForm[N[err]]],
    {mm, meths}, {k, ks}], {name, names}];
