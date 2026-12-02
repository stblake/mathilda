(* hard_examples.m -- Appendix B of docs/notes/possiblezeroq_design.tex.
   MATHILDA_PZQ_PROFILE=/dev/stderr ./Mathilda -file docs/notes/possiblezeroq_data/hard_examples.m
   One line per example: label, verdict, median CPU ms of 5 runs; the profile line on
   stderr gives the deciding stage of the outermost decision. *)
SetAttributes[ex, HoldAll];
ex[label_, call_] := Module[{ts, v},
  ts = Table[First[Timing[v = call]], {5}];
  Print[label, "\t", v, "\t", NumberForm[1000. Median[ts], {6, 2}]]];
ex["B1 22/7-Pi",      PossibleZeroQ[22/7 - Pi]];
ex["B2 E^Pi-r",       PossibleZeroQ[E^Pi - 239432496618343/10346816338556]];
ex["B3 cosh30",       PossibleZeroQ[Cosh[14]^30 - (1 - Tanh[14]^2)^-15]];
ex["B3 cosh30+1",     PossibleZeroQ[Cosh[14]^30 - (1 - Tanh[14]^2)^-15 + 1]];
ex["B4 exp10^4",      PossibleZeroQ[Exp[10^4] (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1) + 1]];
ex["B5 sech-tanh",    PossibleZeroQ[Sech[x^2]^2 - 4 (1/2 - Tanh[x^2]/2) (1/2 + Tanh[x^2]/2)]];
ex["B6 half-period",  PossibleZeroQ[D[2 Sqrt[1 - Cos[x]], x] - Sqrt[1 + Cos[x]]]];
ex["B7 sqrt-exp",     PossibleZeroQ[Sqrt[E^(2 x)] - E^x]];
ex["B7 sqrt-exp-R",   PossibleZeroQ[Sqrt[E^(2 x)] - E^x, Element[x, Reals]]];
ex["B7 quartic",      PossibleZeroQ[(x^4)^(1/4) - Sqrt[x^2]]];
ex["B8 delta",        PossibleZeroQ[-DiracDelta[t - Pi] - 2 E^(Pi - t) Cos[t] DiracDelta[t - Pi] - E^(Pi - t) Sin[t] Derivative[1][DiracDelta][t - Pi]]];
ex["B9 opaque-value", PossibleZeroQ[f[2 (x + 1)] - f[2 x + 2]]];
ex["B9 rootsum",      PossibleZeroQ[RootSum[1 + #^2 &, f[#] &] - 3]];
ex["B10 max",         PossibleZeroQ[Max[x, y] - x, x > y]];
ex["B10 max-free",    PossibleZeroQ[Max[x, y] - x]];
ex["B10 exp-int",     PossibleZeroQ[Exp[2 Pi I k] - 1, Element[k, Integers]]];
