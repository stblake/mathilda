(* NDSolve discontinuity processing: the benchmark set (the reference kernel).
   wolframscript -file benchmarks/ndsolve/discont/discont.wls
   One line per case: name, |error| against the closed form, steps, the
   minimum of 5 wall times in ms. *)
cases = {
 {"sign-slide", {y'[t] == -Sign[y[t] - 0.5], y[0] == 1}, y[2], {t, 0, 2}, 1/2, {}},
 {"unitstep", {y'[t] == UnitStep[t - 1], y[0] == 0}, y[2], {t, 0, 2}, 1, {}},
 {"floor", {y'[t] == Floor[t], y[0] == 0}, y[3.5], {t, 0, 3.5}, 9/2, {}},
 {"if-slide", {y'[t] == If[y[t] > 0, -1, 1], y[0] == 1}, y[2], {t, 0, 2}, 0, {}},
 {"abs", {y'[t] == Abs[y[t]] - 0.5, y[0] == 1}, y[3], {t, 0, 3}, 1/2 + Exp[3]/2, {}},
 {"max", {y'[t] == Max[y[t], 0.5] - y[t]^2, y[0] == 0}, y[3], {t, 0, 3}, 1/(1 + Exp[Sqrt[2] ArcTanh[1/Sqrt[2]] - 3]), {}},
 {"coulomb x(5)", {x''[t] == -x[t] - 0.1 Sign[x'[t]], x[0] == 1, x'[0] == 0}, x[5], {t, 0, 20}, -1/10 - 7/10 Cos[5 - Pi], {}},
 {"coulomb x(20)", {x''[t] == -x[t] - 0.1 Sign[x'[t]], x[0] == 1, x'[0] == 0}, x[20], {t, 0, 20}, 0, {}},
 {"relay", {x'[t] == v[t], v'[t] == -Sign[x[t]], x[0] == 1, v[0] == 0}, x[10], {t, 0, 10}, 80 Sqrt[2] - 113, {}},
 {"2d-slide", {x'[t] == -Sign[x[t]] + 0.5, z'[t] == x[t] - z[t], x[0] == 1, z[0] == 0}, z[4], {t, 0, 4}, (1/2 - 3/2 Exp[-2]) Exp[-2], {}},
 {"sign-sin50", {y'[t] == Sign[Sin[50 t]], y[0] == 0}, y[3], {t, 0, 3}, 48 Pi/50 - 3, {}},
 {"stiff-step BDF", {y'[t] == -1000 (y[t] - UnitStep[t - 1]), y[0] == 0}, y[2], {t, 0, 2}, 1 - Exp[-1000], {Method -> "BDF"}},
 {"sign-slide WP30", {y'[t] == -Sign[y[t] - 1/2], y[0] == 1}, y[2], {t, 0, 2}, 1/2, {WorkingPrecision -> 30}},
 {"coulomb x(5) WP30", {x''[t] == -x[t] - 1/10 Sign[x'[t]], x[0] == 1, x'[0] == 0}, x[5], {t, 0, 20}, -1/10 - 7/10 Cos[5 - Pi], {WorkingPrecision -> 30}}
};
run[c_, extra_] := Module[{n = 0, r, ts},
  ClearSystemCache[]; r = Quiet[NDSolveValue[c[[2]], c[[3]], c[[4]], Sequence @@ c[[6]], Sequence @@ extra, StepMonitor :> n++]];
  ts = Table[ClearSystemCache[]; First[AbsoluteTiming[Quiet[NDSolveValue[c[[2]], c[[3]], c[[4]], Sequence @@ c[[6]], Sequence @@ extra]]]], {5}];
  {If[NumberQ[r], N[Abs[r - c[[5]]]], r], n, 1000 Min[ts]}];
Do[Module[{a = run[c, {}], b = run[c, {Method -> {"DiscontinuityProcessing" -> False}}]},
   Print[StringRiffle[{c[[1]], ToString[ScientificForm[a[[1]], 2], InputForm], ToString[a[[2]]], ToString[NumberForm[a[[3]], {5, 2}]],
     "| off:", ToString[ScientificForm[b[[1]], 2], InputForm], ToString[b[[2]]], ToString[NumberForm[b[[3]], {5, 2}]]}, "  "]]],
 {c, cases}];
