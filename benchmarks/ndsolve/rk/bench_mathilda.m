(* Mathilda side of the explicit-method work-precision sweep.
   ./Mathilda -file bench_mathilda.m  (problems via the global `names`, default all)
   TSV: problem, method, tol, steps, rejected, nfev, err, time (min of 3). *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "problems.m"}]];
Get[FileNameJoin[{dir, "truth.m"}]];
If[!ValueQ[names], names = {"scalar", "lotka", "arenstorf", "twobody", "bruss", "lorenz", "pleiades", "linear1000"}];
If[!ValueQ[methods], methods = {"RK23", "RK45", "DOP853", "ExplicitRungeKutta", "Extrapolation"}];
If[!ValueQ[tols], tols = Range[3, 12]];
Print["problem\tmethod\ttol\tsteps\trejected\tnfev\terr\ttime"];
Do[
  {eqs, us, rng} = prob[name];
  Do[
    (* the order-3 pair on the 1000-dimensional system beyond 1e-8: 10^4+ steps of
       10^3 components, skipped on every side *)
    If[name == "linear1000" && m == "RK23" && k > 8, Continue[]];
    best = Infinity; sol = $Failed;
    Do[{tm, sol} = AbsoluteTiming[NDSolve[eqs, us, rng, Method -> m, AccuracyGoal -> k, PrecisionGoal -> k,
                                           MaxSteps -> 10^7]];
       best = Min[best, tm], {3}];
    st = NDSolve`ExplicitStatistics[];
    vals = Through[(us /. sol[[1]])[rng[[3]]]];
    err = Max[Abs[vals - truth[name]]];
    Print[name, "\t", m, "\t", "1e-", k, "\t", "Steps" /. st, "\t", "RejectedSteps" /. st, "\t",
          "FunctionEvaluations" /. st, "\t", N[err], "\t", best],
    {m, methods}, {k, tols}],
  {name, names}];
