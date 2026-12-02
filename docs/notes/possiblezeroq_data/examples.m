(* examples.m -- the worked examples of docs/notes/possiblezeroq_design.tex.
   ./Mathilda -file docs/notes/possiblezeroq_data/examples.m
   One line per example: label, verdict, CPU milliseconds (median of 5 runs). *)
SetAttributes[ex, HoldAll];
ex[label_, call_] := Module[{ts, v},
  ts = Table[First[Timing[v = call]], {5}];
  Print[label, "\t", v, "\t", NumberForm[1000. Median[ts], {6, 2}]]];
ex["sqrt-x2",        PossibleZeroQ[Sqrt[x^2] - x]];
ex["sqrt-x2-pos",    PossibleZeroQ[Sqrt[x^2] - x, x > 0]];
ex["quartic-root",   PossibleZeroQ[(x^4)^(1/4) - Sqrt[x^2]]];
ex["quartic-root-R", PossibleZeroQ[(x^4)^(1/4) - Sqrt[x^2], Element[x, Reals]]];
ex["log-exp",        PossibleZeroQ[Log[E^x] - x]];
ex["log-exp-R",      PossibleZeroQ[Log[E^x] - x, Element[x, Reals]]];
ex["log-power",      PossibleZeroQ[Log[x^2] - 2 Log[x]]];
ex["gamma-rec",      PossibleZeroQ[Gamma[x + 1] - x Gamma[x]]];
ex["rational",       PossibleZeroQ[1/x + 1/y - (x + y)/(x y)]];
ex["trig-sec",       PossibleZeroQ[Sec[x]^3 - Sec[x] Tan[x]^2 - Sec[x]]];
ex["22/7-Pi",        PossibleZeroQ[22/7 - Pi]];
ex["E^Pi-r",         PossibleZeroQ[E^Pi - 239432496618343/10346816338556]];
ex["tiny-leaf",      PossibleZeroQ[I (Pi + 10^-400) - I Pi]];
ex["huge-scale-0",   PossibleZeroQ[Cosh[14]^30 - (1 - Tanh[14]^2)^-15]];
ex["huge-scale-1",   PossibleZeroQ[Cosh[14]^30 - (1 - Tanh[14]^2)^-15 + 1]];
ex["exp10^4",        PossibleZeroQ[Exp[10^4] (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1) + 1]];
ex["cardano",        PossibleZeroQ[(2 + Sqrt[5])^(1/3) + (2 - Sqrt[5])^(1/3) - 1]];
ex["cardano-real",   PossibleZeroQ[(2 + Sqrt[5])^(1/3) - (Sqrt[5] - 2)^(1/3) - 1]];
ex["decay",          PossibleZeroQ[-E^(-a x)]];
ex["two-exp",        PossibleZeroQ[E^(-10 t) + E^(-100 t)]];
ex["zero-power",     PossibleZeroQ[0^(1 - a)]];
ex["opaque",         PossibleZeroQ[f[a]]];
ex["opaque-same",    PossibleZeroQ[f[a] - f[a]]];
ex["opaque-value",   PossibleZeroQ[f[2 (x + 1)] - f[2 x + 2]]];
ex["opaque-C",       PossibleZeroQ[C[1] - 1]];
ex["rootsum",        PossibleZeroQ[RootSum[1 + #^2 &, f[#] &] - 3]];
ex["delta",          PossibleZeroQ[-DiracDelta[t - Pi] - 2 E^(Pi - t) Cos[t] DiracDelta[t - Pi] - E^(Pi - t) Sin[t] Derivative[1][DiracDelta][t - Pi]]];
ex["theta",          PossibleZeroQ[HeavisideTheta[t - 1] + HeavisideTheta[1 - t] - 1]];
ex["exp-int",        PossibleZeroQ[Exp[2 Pi I k] - 1]];
ex["exp-int-Z",      PossibleZeroQ[Exp[2 Pi I k] - 1, Element[k, Integers]]];
ex["max-coupled",    PossibleZeroQ[Max[x, y] - x, x > y]];
ex["coupled-eq",     PossibleZeroQ[a - b, a == b]];
ex["coupled-eq-bug", PossibleZeroQ[(a - b) 10^-30 + Sin[x]^2 + Cos[x]^2 - 1, a == b]];
i1 = Inactive[Integrate][Sin[K[1]]/K[1], {K[1], 1, x}];
i2 = Inactive[Integrate][Cos[K[1]]/K[1], {K[1], 1, x}];
ex["inert-linear",   PossibleZeroQ[i1 - i2 - Inactive[Integrate][(Sin[K[1]] - Cos[K[1]])/K[1], {K[1], 1, x}]]];
ex["inert-sin-add",  PossibleZeroQ[Sin[i1 + i2] - Sin[i1] Cos[i2] - Cos[i1] Sin[i2]]];
ex["inert-square",   PossibleZeroQ[(i1 + i2)^2 - i1^2 - 2 i1 i2 - i2^2]];
