(* Method-of-lines benchmark: the reference NDSolve on the PDE set of mol_scipy.py.
   Run: wolframscript -file mol_reference.wls [case ...]
   Each case prints label, N, error, accepted time steps, time (min of 3). *)

SetAttributes[tm, HoldAll];
tm[e_] := Module[{r, ts}, ts = Table[First[AbsoluteTiming[r = e;]], {3}]; {Min[ts], r}];
steps[s_, f_] := Length[First[(f["Coordinates"] /. First[s])]] - 1;
mol[n_, o_] := Method -> {"MethodOfLines", "SpatialDiscretization" ->
    {"TensorProductGrid", "MinPoints" -> n, "MaxPoints" -> n, "DifferenceOrder" -> o}};
out[lab_, n_, err_, st_, t_] := Print[StringJoin[lab, "  N=", ToString[n], "  err=",
    ToString[N[err], InputForm], "  steps=", ToString[st], "  time=",
    ToString[NumberForm[1000. t, {8, 2}]], " ms"]];
tol = Sequence[PrecisionGoal -> 8, AccuracyGoal -> 8];

heat1d[n_, o_] := Module[{t, s, xs, err},
  {t, s} = tm[NDSolve[{D[u[t, x], t] == D[u[t, x], x, x], u[0, x] == Sin[Pi x],
       u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 0.1}, {x, 0, 1}, mol[n, o], tol]];
  xs = Range[0., 1., 1/(n - 1)];
  err = Max[Abs[(u[0.1, #] /. First[s]) - Exp[-Pi^2 0.1] Sin[Pi #]] & /@ xs];
  out["heat1d o" <> ToString[o], n, err, steps[s, u], t]];

heat2d[n_, o_] := Module[{t, s, xs, err},
  {t, s} = tm[NDSolve[{D[u[t, x, y], t] == D[u[t, x, y], x, x] + D[u[t, x, y], y, y],
       u[0, x, y] == Sin[Pi x] Sin[Pi y], u[t, 0, y] == 0, u[t, 1, y] == 0,
       u[t, x, 0] == 0, u[t, x, 1] == 0}, u, {t, 0, 0.1}, {x, 0, 1}, {y, 0, 1}, mol[n, o], tol]];
  xs = Range[0., 1., 1/(n - 1)];
  err = Max[Flatten[Table[Abs[(u[0.1, a, b] /. First[s]) - Exp[-2 Pi^2 0.1] Sin[Pi a] Sin[Pi b]],
       {a, xs[[;; ;; 5]]}, {b, xs[[;; ;; 5]]}]]];
  out["heat2d o" <> ToString[o], n, err, steps[s, u], t]];

wave[n_, o_, m_] := Module[{t, s, xs, err},
  {t, s} = tm[NDSolve[{D[u[t, x], t, t] == D[u[t, x], x, x], u[0, x] == Sin[Pi x],
       Derivative[1, 0][u][0, x] == 0, u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 2}, {x, 0, 1},
       Method -> {"MethodOfLines", Method -> m, "SpatialDiscretization" -> {"TensorProductGrid", "MinPoints" -> n,
         "MaxPoints" -> n, "DifferenceOrder" -> o}}, tol]];
  xs = Range[0., 1., 1/(n - 1)];
  err = Max[Abs[(u[2., #] /. First[s]) - Cos[2 Pi] Sin[Pi #]] & /@ xs];
  out["wave o" <> ToString[o] <> " " <> ToString[m], n, err, steps[s, u], t]];

advection[n_, o_] := Module[{t, s, xs, err},
  {t, s} = tm[NDSolve[{D[u[t, x], t] + D[u[t, x], x] == 0, u[0, x] == Sin[2 Pi x],
       u[t, 0] == u[t, 1]}, u, {t, 0, 1}, {x, 0, 1}, mol[n, o], tol]];
  xs = Range[0., 1., 1/(n - 1)];
  err = Max[Abs[(u[1., #] /. First[s]) - Sin[2 Pi (# - 1)]] & /@ xs];
  out["advection o" <> ToString[o], n, err, steps[s, u], t]];

burgers[n_, o_] := Module[{t, s, xs, err, nu = 1/50, a = 11/10, ex},
  ex[tt_, xx_] := 2 nu Pi Exp[-nu Pi^2 tt] Sin[Pi xx]/(a + Exp[-nu Pi^2 tt] Cos[Pi xx]);
  {t, s} = tm[NDSolve[{D[u[t, x], t] + u[t, x] D[u[t, x], x] == nu D[u[t, x], x, x],
       u[0, x] == ex[0, x], u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 1}, {x, 0, 1}, mol[n, o], tol]];
  xs = Range[0., 1., 1/(n - 1)];
  err = Max[Abs[(u[1., #] /. First[s]) - N[ex[1, #]]] & /@ xs];
  out["burgers o" <> ToString[o], n, err, steps[s, u], t]];

bruss1d[n_, o_, pg_] := Module[{t, s},
  {t, s} = tm[NDSolve[{D[u[t, x], t] == 1 + u[t, x]^2 v[t, x] - 4 u[t, x] + 1/50 D[u[t, x], x, x],
       D[v[t, x], t] == 3 u[t, x] - u[t, x]^2 v[t, x] + 1/50 D[v[t, x], x, x],
       u[0, x] == 1 + Sin[2 Pi x], v[0, x] == 3, u[t, 0] == 1, u[t, 1] == 1,
       v[t, 0] == 3, v[t, 1] == 3}, {u, v}, {t, 0, 10}, {x, 0, 1}, mol[n, o],
       PrecisionGoal -> pg, AccuracyGoal -> pg]];
  out["bruss1d o" <> ToString[o] <> " pg" <> ToString[pg] <> " u(10,.5)=" <>
      ToString[NumberForm[u[10., 0.5] /. First[s], 12]], n, 0, steps[s, u], t]];

allencahn[n_, o_] := Module[{t, s},
  {t, s} = tm[NDSolve[{D[u[t, x], t] == 1/100 D[u[t, x], x, x] + u[t, x] - u[t, x]^3,
       u[0, x] == 53/100 x + 47/100 Sin[-3/2 Pi x], u[t, -1] == -1, u[t, 1] == 1},
       u, {t, 0, 70}, {x, -1, 1}, mol[n, o], tol]];
  out["allencahn o" <> ToString[o] <> " u(70,0.2)=" <>
      ToString[NumberForm[u[70., 0.2] /. First[s], 12]], n, 0, steps[s, u], t]];

kdv[n_, o_] := Module[{t, s, xs, err, ex},
  ex[tt_, xx_] := 3 Sech[(xx - tt)/2]^2;
  {t, s} = tm[NDSolve[{D[u[t, x], t] + u[t, x] D[u[t, x], x] + D[u[t, x], {x, 3}] == 0,
       u[0, x] == ex[0, x], u[t, -20] == u[t, 20]}, u, {t, 0, 5}, {x, -20, 20}, mol[n, o], tol]];
  xs = Range[-20., 20., 40/(n - 1)];
  err = Max[Abs[(u[5., #] /. First[s]) - ex[5., #]] & /@ xs];
  out["kdv o" <> ToString[o], n, err, steps[s, u], t]];

bruss2d[n_, o_] := Module[{t, s},
  {t, s} = tm[NDSolve[{D[u[t, x, y], t] == 1 + u[t, x, y]^2 v[t, x, y] - 44/10 u[t, x, y] +
         2/1000 (D[u[t, x, y], x, x] + D[u[t, x, y], y, y]),
       D[v[t, x, y], t] == 34/10 u[t, x, y] - u[t, x, y]^2 v[t, x, y] +
         2/1000 (D[v[t, x, y], x, x] + D[v[t, x, y], y, y]),
       u[0, x, y] == 1/2 + y, v[0, x, y] == 1 + 5 x,
       Derivative[0, 1, 0][u][t, 0, y] == 0, Derivative[0, 1, 0][u][t, 1, y] == 0,
       Derivative[0, 0, 1][u][t, x, 0] == 0, Derivative[0, 0, 1][u][t, x, 1] == 0,
       Derivative[0, 1, 0][v][t, 0, y] == 0, Derivative[0, 1, 0][v][t, 1, y] == 0,
       Derivative[0, 0, 1][v][t, x, 0] == 0, Derivative[0, 0, 1][v][t, x, 1] == 0},
       {u, v}, {t, 0, 1}, {x, 0, 1}, {y, 0, 1}, mol[n, o], tol]];
  out["bruss2d o" <> ToString[o] <> " u(1,.5,.5)=" <>
      ToString[NumberForm[u[1., 0.5, 0.5] /. First[s], 12]], n, 0, steps[s, u], t]];

cases = If[ListQ[molcases], molcases, If[Length[$ScriptCommandLine] > 1, Rest[$ScriptCommandLine], {"all"}]];
run[c_] := MemberQ[cases, c] || MemberQ[cases, "all"];
If[run["heat1d"], Do[heat1d[n, o], {o, {2, 4}}, {n, {101, 501, 2001}}]];
If[run["heat2d"], heat2d[51, 4]];
If[run["wave"], Do[wave[n, 4, m], {n, {101, 401}}, {m, {Automatic, "BDF"}}]];
If[run["advection"], Do[advection[n, 1], {n, {101, 401}}]];
If[run["burgers"], Do[burgers[n, 4], {n, {101, 401, 1001}}]];
If[run["bruss1d"], Do[bruss1d[n, 2, 8], {n, {101, 501, 1001, 2001}}];
                   Do[bruss1d[501, 4, pg], {pg, {3, 6, 9}}]];
If[run["allencahn"], Do[allencahn[n, 4], {n, {101, 401}}]];
If[run["kdv"], Do[kdv[n, 4], {n, {201, 401}}]];
If[run["bruss2d"], bruss2d[52, 2]];

(* finite elements: 1-D Poisson, 2-D heat (rectangle) and wave (disk) *)
fem1d[] := Module[{t, s},
  {t, s} = tm[NDSolveValue[{-u''[x] == Pi^2 Sin[Pi x], DirichletCondition[u[x] == 0, True]}, u, {x} \[Element] Line[{{0}, {1}}]]];
  out["fem1d poisson", 0, Max[Table[Abs[s[xx] - Sin[Pi xx]], {xx, 0, 1, 0.01}]], 0, t]];
femheat[] := Module[{t, s},
  {t, s} = tm[NDSolveValue[{D[u[t, x, y], t] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == Sin[Pi x] Sin[Pi y],
       DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 0.1}, {x, y} \[Element] Rectangle[], tol]];
  out["fem2d heat rectangle", 0, Max[Table[Abs[s[0.1, a, b] - Exp[-2 Pi^2 0.1] Sin[Pi a] Sin[Pi b]], {a, 0.1, 0.9, 0.2}, {b, 0.1, 0.9, 0.2}]], 0, t]];
femwave[] := Module[{t, s, j = 2.404825557695773},
  {t, s} = tm[NDSolveValue[{D[u[t, x, y], {t, 2}] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == BesselJ[0, j Sqrt[x^2 + y^2]],
       Derivative[1, 0, 0][u][0, x, y] == 0, DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 1}, {x, y} \[Element] Disk[], tol]];
  out["fem2d wave disk", 0, Abs[s[1., 0.1, 0.2] - Cos[j] BesselJ[0, j Sqrt[0.05]]], 0, t]];
If[run["fem"], fem1d[]; femheat[]; femwave[]];

(* the KdV soliton at default settings: u_t + 6 u u_x + u_xxx = 0, u(0, x) = 2 Sech[x]^2,
   periodic on [-15, 15]; exact 2 Sech[x - 4 t]^2.  The grid and the time integrator are
   NDSolve's own choice (no Method, no goals), then the method of lines with each implicit
   time integrator. *)
kdv6[m_, np_] := Module[{t, s, xs, err, f, n, mo, mm},
  (* "Radau" is not a method name here: the RadauIIA implicit Runge-Kutta of order 5 *)
  mm = If[m === "Radau", {"ImplicitRungeKutta", "Coefficients" -> "ImplicitRungeKuttaRadauIIACoefficients",
      "DifferenceOrder" -> 5}, m];
  mo = Which[m === Automatic && np === Automatic, {},
    np === Automatic, {Method -> {"MethodOfLines", Method -> mm}},
    True, {Method -> {"MethodOfLines", Method -> mm, "SpatialDiscretization" -> {"TensorProductGrid", "MinPoints" -> np, "MaxPoints" -> np}}}];
  {t, s} = tm[NDSolve[{D[u[t, x], t] + 6 u[t, x] D[u[t, x], x] + D[u[t, x], {x, 3}] == 0,
       u[0, x] == 2 Sech[x]^2, u[t, -15] == u[t, 15]}, u, {t, 0, 1}, {x, -15, 15}, Sequence @@ mo]];
  f = u /. First[s]; n = Length[f["Coordinates"][[2]]];
  xs = Range[-15., 15., 30/(n - 1)];
  err = Max[Abs[f[1., #] - 2 Sech[# - 4.]^2] & /@ xs];
  out["kdv6 " <> ToString[m] <> " u(1,2)=" <> ToString[NumberForm[f[1., 2.], 10]], n, err, steps[s, u], t]];
(* default settings; Radau on the default grid; the slow BDF / LSODA on the reference's 441 *)
If[run["kdv6"], kdv6[Automatic, Automatic]; kdv6["Radau", Automatic]; kdv6["Radau", 441]; kdv6["LSODA", 441]; kdv6["BDF", 441]];
femwaveimp[m_] := Module[{t, s, j = 2.404825557695773},
  {t, s} = tm[NDSolveValue[{D[u[t, x, y], {t, 2}] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == BesselJ[0, j Sqrt[x^2 + y^2]],
       Derivative[1, 0, 0][u][0, x, y] == 0, DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 1}, {x, y} \[Element] Disk[], tol, Method -> m]];
  out["fem2d wave disk " <> m, 0, Abs[s[1., 0.1, 0.2] - Cos[j] BesselJ[0, j Sqrt[0.05]]], 0, t]];
If[run["femimp"], femwaveimp["BDF"]];
