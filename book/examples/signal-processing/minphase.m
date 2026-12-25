h = WindowedFilterKernel[{"Lowpass", 0.4 Pi}, 31];
hm = MinimumPhaseKernel[h];
Length[hm]
resp[k_, w_] := Abs[k . Exp[-I w Range[0, Length[k] - 1]]]
Round[Table[{resp[h, w], resp[hm, w]^2}, {w, {0., 0.5, 1.}}], 0.001]
Round[Take[hm, 4], 0.0001]
