fs = 1000.;
h1 = WindowedFilterKernel[{"Lowpass", 2 Pi 80./fs}, 61];
{Length[h1], h1 == Reverse[h1], Round[Total[h1], 0.0001]}
bands = {{{0, 2 Pi 70/fs}, {2 Pi 100/fs, Pi}}, {1, 0}};
h2 = LeastSquaresFilterKernel[bands, 61];
h3 = EquirippleFilterKernel[bands, 61];
resp[h_, w_] := Abs[h . Exp[-I w Range[0, Length[h] - 1]]]
pass = 2 Pi N[Range[0, 70, 2]]/fs; stop = 2 Pi N[Range[100, 500, 4]]/fs;
Round[{Max[Abs[resp[h3, #] - 1] & /@ pass], Max[resp[h3, #] & /@ stop]}, 0.0001]
Round[{Max[Abs[resp[h2, #] - 1] & /@ pass], Max[resp[h2, #] & /@ stop]}, 0.0001]
