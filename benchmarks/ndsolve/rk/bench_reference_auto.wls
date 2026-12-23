dir = DirectoryName[$InputFileName]; Get[FileNameJoin[{dir, "problems.m"}]]; Get[FileNameJoin[{dir, "truth.m"}]];
Print["problem\tmethod\ttol\tsteps\tnfev\terr"];
Do[{eqs, us, rng} = prob[name];
  Do[ns = 0; ne = 0;
    sol = NDSolve[eqs, us, rng, AccuracyGoal -> k, PrecisionGoal -> k, MaxSteps -> 10^7,
                  StepMonitor :> ns++, EvaluationMonitor :> ne++];
    err = Max[Abs[Through[(us /. sol[[1]])[rng[[3]]]] - truth[name]]];
    Print[name, "\tAutomatic\t1e-", k, "\t", ns, "\t", ne, "\t", CForm[N[err]]], {k, 3, 13}],
  {name, {"scalar", "lotka", "arenstorf", "twobody", "bruss", "lorenz", "pleiades"}}];
