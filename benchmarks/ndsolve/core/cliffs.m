(* Interpreter-cliff probe: NDSolve`CompileStatistics[] after each right-hand side form.
   Run: ./Mathilda -file benchmarks/ndsolve/core/cliffs.m *)
cases = {
 {"scalar", Hold[NDSolve[{y'[t] == -y[t] + Sin[t], y[0]==1}, y, {t,0,1}]]},
 {"param", Hold[Block[{a = 2.5}, NDSolve[{y'[t] == -a y[t], y[0]==1}, y, {t,0,1}]]]},
 {"paramexact", Hold[Block[{a = 5/2}, NDSolve[{y'[t] == -a y[t], y[0]==1}, y, {t,0,1}]]]},
 {"vector", Hold[NDSolve[{y'[t] == {{0,1},{-1,0}}.y[t], y[0]=={1,0}}, y, {t,0,1}]]},
 {"piecewise", Hold[NDSolve[{y'[t] == Piecewise[{{1, t < 0.5}}, -1], y[0]==0}, y, {t,0,1}]]},
 {"if", Hold[NDSolve[{y'[t] == If[y[t] > 0.2, -1, 1], y[0]==0}, y, {t,0,1}]]},
 {"which", Hold[NDSolve[{y'[t] == Which[t < 0.3, 1, t < 0.6, 0, True, -1], y[0]==0}, y, {t,0,1}]]},
 {"unitstep", Hold[NDSolve[{y'[t] == UnitStep[t - 0.5] - y[t], y[0]==0}, y, {t,0,1}]]},
 {"abs", Hold[NDSolve[{y'[t] == -Abs[y[t]] + Max[t, 0.2] + Min[y[t], 1] + Sign[t-0.5] + Clip[t, {0, 0.5}], y[0]==1}, y, {t,0,1}]]},
 {"floormod", Hold[NDSolve[{y'[t] == Floor[3 t] + Mod[t, 0.25], y[0]==0}, y, {t,0,1}]]},
 {"special", Hold[NDSolve[{y'[t] == BesselJ[0, t] + Erf[t] + Gamma[t + 1] + ArcTan[y[t]], y[0]==0}, y, {t,0,1}]]},
 {"interp", Hold[Module[{f = Interpolation[Table[{x, Sin[x]}, {x, 0, 1, 0.1}]]}, NDSolve[{y'[t] == f[t] - y[t], y[0]==0}, y, {t,0,1}]]]},
 {"interpstate", Hold[Module[{f = Interpolation[Table[{x, Sin[x]}, {x, -2, 2, 0.1}]]}, NDSolve[{y'[t] == f[y[t]], y[0]==0.1}, y, {t,0,1}]]]},
 {"userfn", Hold[Module[{g}, g[x_] := x^2 - 1; NDSolve[{y'[t] == g[y[t]], y[0]==0}, y, {t,0,1}]]]},
 {"userfnNQ", Hold[Module[{g}, g[x_?NumericQ] := x^2 - 1; NDSolve[{y'[t] == g[y[t]], y[0]==0}, y, {t,0,1}]]]},
 {"complexcoef", Hold[NDSolve[{y'[t] == I y[t], y[0]==1}, y, {t,0,1}]]},
 {"system3", Hold[NDSolve[{x'[t] == 10 (y[t] - x[t]), y'[t] == x[t] (28 - z[t]) - y[t], z'[t] == x[t] y[t] - 8/3 z[t], x[0]==1, y[0]==1, z[0]==1}, {x,y,z}, {t,0,1}]]},
 {"power", Hold[NDSolve[{y'[t] == y[t]^1.5 + Sqrt[t] + t^y[t], y[0]==0.1}, y, {t,0,1}]]},
 {"exp", Hold[NDSolve[{y'[t] == Exp[-y[t]^2] Log[1 + t] Cosh[t] Tanh[y[t]], y[0]==0.1}, y, {t,0,1}]]},
 {"matrix", Hold[NDSolve[{y'[t] == -{{2,1},{1,2}}.y[t] + {Sin[t], Cos[t]}, y[0]=={1,0}}, y, {t,0,1}]]},
 {"norm", Hold[NDSolve[{y'[t] == -y[t]/Norm[y[t]], y[0]=={1,1}}, y, {t,0,0.5}]]},
 {"dot", Hold[NDSolve[{y'[t] == -y[t] (y[t].y[t]), y[0]=={1,1}}, y, {t,0,0.5}]]},
 {"delay", Hold[NDSolve[{y'[t] == -y[t-1], y[t/;t<=0]==1}, y, {t,0,2}]]},
 {"dae", Hold[NDSolve[{x'[t] == -x[t] + y[t], x[t] + y[t] == 1, x[0] == 0, y[0] == 1}, {x, y}, {t,0,1}]]},
 {"piecewise2", Hold[NDSolve[{y'[t] == Piecewise[{{-y[t], y[t] > 0.5}, {0.1, t < 0.2}}, t], y[0]==1}, y, {t,0,1}]]},
 {"booleans", Hold[NDSolve[{y'[t] == If[t > 0.3 && y[t] < 2 || t > 0.9, 1, -1], y[0]==0}, y, {t,0,1}]]}
};
Do[NDSolve`CompileStatistics["Reset"]; Quiet[ReleaseHold[c[[2]]]]; Print[c[[1]], ": ", NDSolve`CompileStatistics[]], {c, cases}];
