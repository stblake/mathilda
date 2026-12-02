tri[id_, f_, s_] := Module[{F = ToExpression[s], r},
  r = D[F, x] - f;
  Do[With[{v = Quiet[N[r /. x -> p, 40]]}, If[!NumericQ[v] || Abs[v] > 10^-20, Print[N[p, 4], "  ", N[v, 5]]]], {p, -6, 6, 1/7}];
  Print["at 2 + 10^-9 I: ", N[r /. x -> 2 + 10^-9 I, 30], "  at 2 - 10^-9 I: ", N[r /. x -> 2 - 10^-9 I, 30]];
  Print["PZQ assumptions -1<x<3: ", PossibleZeroQ[r, -1 < x < 3], "  x>3: ", PossibleZeroQ[r, x > 3]]];
