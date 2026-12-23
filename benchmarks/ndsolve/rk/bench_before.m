(* The "before" column: the same sweep run by a binary from before the explicit-method
   rework (ExplicitRungeKutta was DOPRI5 whatever the DifferenceOrder; no
   ExplicitStatistics, so steps are counted with StepMonitor).
   TSV: problem, method, tol, steps, err, time. *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "problems.m"}]];
Get[FileNameJoin[{dir, "truth.m"}]];
If[!ValueQ[names], names = {"scalar", "lotka", "arenstorf", "twobody", "bruss", "lorenz", "pleiades", "linear1000"}];
methods = {"ExplicitRungeKutta", {"ExplicitRungeKutta", "DifferenceOrder" -> 8}};
tols = {4, 8, 12};
Print["problem\tmethod\ttol\tsteps\terr\ttime"];
Do[
  {eqs, us, rng} = prob[name];
  Do[
    c = 0;
    sol = NDSolve[eqs, us, rng, Method -> m, AccuracyGoal -> k, PrecisionGoal -> k, MaxSteps -> 10^7, StepMonitor :> c++];
    best = Min[Table[First[AbsoluteTiming[NDSolve[eqs, us, rng, Method -> m, AccuracyGoal -> k, PrecisionGoal -> k, MaxSteps -> 10^7]]], {3}]];
    err = Max[Abs[Through[(us /. sol[[1]])[rng[[3]]]] - truth[name]]];
    Print[name, "\t", If[ListQ[m], "ERK8", m], "\t1e-", k, "\t", c, "\t", N[err], "\t", best],
    {m, methods}, {k, tols}],
  {name, names}];
