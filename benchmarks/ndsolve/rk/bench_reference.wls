(* Reference side of the explicit-method sweep (wolframscript -file bench_reference.wls [names]).
   TSV: problem, method, tol, steps, nfev, err, time (min of 3, no monitors). *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "problems.m"}]];
Get[FileNameJoin[{dir, "truth.m"}]];
names = If[Length[$ScriptCommandLine] > 1, Rest[$ScriptCommandLine],
  {"scalar", "lotka", "arenstorf", "twobody", "bruss", "lorenz", "pleiades", "linear1000"}];
tols = ToExpression /@ StringSplit[Environment["TOLS"] /. $Failed -> "3 4 5 6 7 8 9 10 11 12"];
methods = {{"ExplicitRungeKutta", "DifferenceOrder" -> 3}, {"ExplicitRungeKutta", "DifferenceOrder" -> 5},
  {"ExplicitRungeKutta", "DifferenceOrder" -> 8}, "ExplicitRungeKutta", "Extrapolation"};
mname[m_] := If[ListQ[m], "ERK" <> ToString[m[[2, 2]]], m];
Print["problem\tmethod\ttol\tsteps\tnfev\terr\ttime"];
Do[
  {eqs, us, rng} = prob[name];
  Do[
    If[name == "linear1000" && m === methods[[1]] && k > 8, Continue[]];
    ns = 0; ne = 0;
    sol = NDSolve[eqs, us, rng, Method -> m, AccuracyGoal -> k, PrecisionGoal -> k, MaxSteps -> 10^7,
                  StepMonitor :> ns++, EvaluationMonitor :> ne++];
    vals = Through[(us /. sol[[1]])[rng[[3]]]];
    err = Max[Abs[vals - truth[name]]];
    best = Min[Table[First[AbsoluteTiming[NDSolve[eqs, us, rng, Method -> m, AccuracyGoal -> k,
                 PrecisionGoal -> k, MaxSteps -> 10^7]]], {3}]];
    Print[name, "\t", mname[m], "\t1e-", k, "\t", ns, "\t", ne, "\t", CForm[N[err]], "\t", CForm[best]],
    {m, methods}, {k, tols}],
  {name, names}];
