(* NDSolve core-area benchmark (events, DAE, delay, BVP, InterpolatingFunction,
   parametric).  Run: wolframscript -file benchmarks/ndsolve/core/core.wls (the reference)
   Each row: label | value | error | extra | min-of-3 wall time. *)
tmin[expr_] := Module[{best = Infinity, r},
  Do[{tt, r} = AbsoluteTiming[ReleaseHold[expr]]; best = Min[best, tt], {3}]; {r, best}];
SetAttributes[tmin, HoldAll];
row[label_, value_, err_, extra_, t_] :=
  Print[StringPadRight[label, 30], " | ", StringPadLeft[ToString[value], 22], " | ",
        ToString[ScientificForm[N[err], 3], InputForm], " | ", StringPadLeft[ToString[extra], 14], " | ", Round[1000 t, 0.01], " ms"];
g = 9.81; exb = {1.4278431229270645, 3.9979607441957805, 6.3110666033376255, 8.392861876565286};

{r, t} = tmin[Reap[NDSolve[{y''[x] == -g, y[0] == 10, y'[0] == 0, WhenEvent[y[x] == 0, {Sow[x], y'[x] -> -0.9 y'[x]}]}, y, {x, 0, 10}]][[2, 1]]];
row["E1 bouncing ball (Automatic)", Length[r], Max[Abs[Take[r, 4] - exb]], "", t];
{r, t} = tmin[Reap[NDSolve[{y'[x] == 1, y[0] == 0, WhenEvent[Sin[50 y[x]] == 0, Sow[x]]}, y, {x, 0, 1}]][[2, 1]]];
row["E2 Sin[50 y] zeros", ToString[Length[r]] <> " of 15", Max[Abs[r - Range[15] Pi/50]], "", t];
{r, t} = tmin[First[Reap[NDSolve[{y''[x] == -y[x], y[0] == 1, y'[0] == 0, WhenEvent[y'[x] == 0, Sow[x]]}, y, {x, 0, 4}]][[2, 1]]]];
row["E3 event on y'", r, Abs[r - Pi], "", t];

rob = {y1'[x] == -0.04 y1[x] + 10^4 y2[x] y3[x], y2'[x] == 0.04 y1[x] - 10^4 y2[x] y3[x] - 3 10^7 y2[x]^2, y1[x] + y2[x] + y3[x] == 1, y1[0] == 1, y2[0] == 0, y3[0] == 0};
{r, t} = tmin[NDSolveValue[rob, y1[4 10^5], {x, 0, 4 10^5}, AccuracyGoal -> 14]];
row["D1 Robertson DAE (IDA)", r, Abs[r/0.0049382745209800615 - 1], "", t];
pend = {px''[x] == -l[x] px[x], py''[x] == -l[x] py[x] - 1, px[x]^2 + py[x]^2 == 1, px[0] == 1, py[0] == 0, px'[0] == 0, py'[0] == 0};
{r, t} = tmin[NDSolveValue[pend, px[10], {x, 0, 10}, Method -> {"IndexReduction" -> Automatic}]];
row["D2 pendulum (IndexReduction)", r, Abs[r + 0.811586446191233], "", t];
{r, t} = tmin[NDSolveValue[{y'[x] + Sin[y'[x]] == y[x], y[0] == 1}, y[1], {x, 0, 1}]];
row["D3 implicit y'+Sin[y']==y", r, Abs[r - 1.6824864189850681], "(ref value)", t];

{r, t} = tmin[NDSolveValue[{y'[x] == -y[x - 1], y[x /; x <= 0] == 1}, y[3], {x, 0, 3}]];
row["L1 y'=-y(t-1), y(3)", r, Abs[r + 1/6], "", t];
{r, t} = tmin[NDSolveValue[{y'[x] == -y'[x - 1] - y[x], y[x /; x <= 0] == Cos[x]}, y[2], {x, 0, 2}]];
row["L2 neutral DDE", r, Abs[r - 0.5121594088339236], "(ref value)", t];
{r, t} = tmin[NDSolveValue[{y'[x] == 2 y[x - 2]/(1 + y[x - 2]^9.65) - y[x], y[x /; x <= 0] == 0.5}, y[20], {x, 0, 20}]];
mg = NDSolveValue[{y'[x] == 2 y[x - 2]/(1 + y[x - 2]^9.65) - y[x], y[x /; x <= 0] == 0.5}, y[20], {x, 0, 20}, PrecisionGoal -> 13, AccuracyGoal -> 13];
row["L3 Mackey-Glass y(20)", r, Abs[r - mg], "(vs PG 13)", t];

Do[{r, t} = tmin[NDSolveValue[{y''[x] == -y[x], y[0] == 0, y[Pi/2] == 1}, y[1], {x, 0, Pi/2}, Method -> m]];
   row["B1 y''=-y " <> ToString[m], r, Abs[r - Sin[1.]], "", t], {m, {Automatic, "Shooting", "Chasing", "Collocation"}}];
Do[{r, t} = tmin[Quiet[NDSolveValue[{y''[x] == 400 y[x], y[0] == 1, y[10] == 1}, y[9.9], {x, 0, 10}, Method -> m]]];
   row["B2 y''=400y " <> ToString[m], If[NumberQ[r], r, "unevaluated"], If[NumberQ[r], Abs[r - Exp[-2.]], 0], "", t], {m, {Automatic, "Shooting", "Chasing", "Collocation"}}];
{r, t} = tmin[NDSolveValue[{y''[x] + Exp[y[x]] == 0, y[0] == 0, y[1] == 0}, y[0.5], {x, 0, 1}]];
row["B3 Bratu", r, Abs[r - 0.1405392062580666], "", t];
{r, t} = tmin[NDSolveValue[{y''[x] == y[x] + Sin[2 x], y[0] == y[2 Pi], y'[0] == y'[2 Pi]}, y[1], {x, 0, 2 Pi}]];
row["B4 periodic", r, Abs[r + Sin[2.]/5], "", t];

s = NDSolve[{y''[x] == -y[x], y[0] == 1, y'[0] == 0}, y, {x, 0, 10}]; f = y /. s[[1]];
xs = N[Range[0, 10, 10^-5]];
{r, t} = tmin[f[xs]];
row["I1 IF on 1e6 packed points", "n=" <> ToString[Length[f["Grid"]]], Max[Abs[r - Cos[xs]]], "", t];
{r, t} = tmin[f /@ xs];
row["I1b IF mapped on 1e6 points", "", Max[Abs[r - Cos[xs]]], "", t];
{r, t} = tmin[f'[xs]];
row["I2 IF' on 1e6 points", "", Max[Abs[r + Sin[xs]]], "", t];
pf = ParametricNDSolveValue[{y'[x] == a y[x], y[0] == 1}, y[1], {x, 0, 1}, {a}];
{r, t} = tmin[pf /@ Subdivide[0., 2., 19]];
row["P1 20-value parameter sweep", Last[r], Abs[Last[r] - E^2.], "", t];
{r, t} = tmin[pf'[2.]];
row["P2 sensitivity d/da", r, Abs[r - E^2.], "", t];
