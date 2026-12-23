(* Stiff benchmark problems: {equations, unknowns, {t, t0, t1}, reference y(t1), atol-scale} *)
probs = <|
 "Robertson" -> {{y1'[t] == -0.04 y1[t] + 10^4 y2[t] y3[t], y2'[t] == 0.04 y1[t] - 10^4 y2[t] y3[t] - 3*10^7 y2[t]^2,
    y3'[t] == 3*10^7 y2[t]^2, y1[0] == 1, y2[0] == 0, y3[0] == 0}, {y1, y2, y3}, {t, 0, 10^11},
    {0.2083340149701255*^-07, 0.8333360770334713*^-13, 0.9999999791665050}, 10^-6},
 "VdP_1e3" -> {{y1'[t] == y2[t], y2'[t] == ((1 - y1[t]^2) y2[t] - y1[t])/10^-3, y1[0] == 2, y2[0] == -0.66}, {y1, y2}, {t, 0, 2},
    {1.7629587057965876, -0.8359430587964154}, 1},
 "VdP_1e6" -> {{y1'[t] == y2[t], y2'[t] == ((1 - y1[t]^2) y2[t] - y1[t])/10^-6, y1[0] == 2, y2[0] == -0.66}, {y1, y2}, {t, 0, 2},
    {1.7061674375432325, -0.8928100165510596}, 1},
 "HIRES" -> {{h1'[t] == -1.71 h1[t] + 0.43 h2[t] + 8.32 h3[t] + 0.0007, h2'[t] == 1.71 h1[t] - 8.75 h2[t],
    h3'[t] == -10.03 h3[t] + 0.43 h4[t] + 0.035 h5[t], h4'[t] == 8.32 h2[t] + 1.71 h3[t] - 1.12 h4[t],
    h5'[t] == -1.745 h5[t] + 0.43 h6[t] + 0.43 h7[t], h6'[t] == -280 h6[t] h8[t] + 0.69 h4[t] + 1.71 h5[t] - 0.43 h6[t] + 0.69 h7[t],
    h7'[t] == 280 h6[t] h8[t] - 1.81 h7[t], h8'[t] == -280 h6[t] h8[t] + 1.81 h7[t],
    h1[0] == 1, h2[0] == 0, h3[0] == 0, h4[0] == 0, h5[0] == 0, h6[0] == 0, h7[0] == 0, h8[0] == 0.0057},
    {h1, h2, h3, h4, h5, h6, h7, h8}, {t, 0, 321.8122},
    {0.7371312573325668*^-3, 0.1442485726316185*^-3, 0.5888729740967575*^-4, 0.1175651343283149*^-2,
     0.2386356198831331*^-2, 0.6238968252742796*^-2, 0.2849998395185769*^-2, 0.2850001604814231*^-2}, 10^-4},
 "Oregonator" -> {{o1'[t] == 77.27 (o2[t] + o1[t] (1 - 8.375*^-6 o1[t] - o2[t])), o2'[t] == (o3[t] - (1 + o1[t]) o2[t])/77.27,
    o3'[t] == 0.161 (o1[t] - o3[t]), o1[0] == 1, o2[0] == 2, o3[0] == 3}, {o1, o2, o3}, {t, 0, 360},
    {0.1000814870318523*^1, 0.1228178521549917*^4, 0.1320554942846706*^3}, 1},
 "E5" -> {{e1'[t] == -7.89*^-10 e1[t] - 1.1*^7 e1[t] e3[t], e2'[t] == 7.89*^-10 e1[t] - 1.13*^9 e2[t] e3[t],
    e3'[t] == 7.89*^-10 e1[t] - 1.1*^7 e1[t] e3[t] + 1.13*^3 e4[t] - 1.13*^9 e2[t] e3[t], e4'[t] == 1.1*^7 e1[t] e3[t] - 1.13*^3 e4[t],
    e1[0] == 1.76*^-3, e2[0] == 0, e3[0] == 0, e4[0] == 0}, {e1, e2, e3, e4}, {t, 0, 10^13},
    {0.1152903278711829*^-290, 0.8867655517642120*^-22, 0.8854814626268838*^-22, 0.}, 10^-20}
|>;

(* Run one (problem, method, rtol): end-point error (max over components of
   |y - yref| / (atolscale + |yref|)), accepted steps, wall time. *)
bench[name_, meth_, rtol_, reps_ : 1] := Module[{p = probs[name], s, tm, n = 0, y, err, ag, pg, t1, st},
  t1 = p[[3, 3]];
  pg = -Log10[rtol]; ag = -Log10[rtol p[[5]]];
  (* wall time: the minimum over reps runs (without the StepMonitor) *)
  tm = Min[Table[First@AbsoluteTiming[s = Quiet@NDSolve[p[[1]], p[[2]], p[[3]], Method -> meth,
        PrecisionGoal -> pg, AccuracyGoal -> ag, MaxSteps -> 10^6]], {reps}]];
  n = Internal`NDSolveStatistics[]["Steps"];
  If[Head[s] =!= List, Return[{name, meth, rtol, "FAIL", n, tm}]];
  y = Through[(p[[2]] /. s[[1]])[t1]];
  err = Max[Abs[y - p[[4]]]/(p[[5]] + Abs[p[[4]]])];
  st = Internal`NDSolveStatistics[];
  {name, meth, N[rtol], err, n, st["RejectedSteps"], st["FunctionEvaluations"], st["JacobianEvaluations"], st["LUDecompositions"], tm}];
