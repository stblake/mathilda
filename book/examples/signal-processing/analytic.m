fs = 1000.; t = N[Range[0, 3999]]/fs;
am = (1 + 0.5 Cos[2 Pi 2 t]) Cos[2 Pi 100 t];
z = AnalyticSignal[am];
Max[Abs[Re[z] - am]] < 10^-12
Round[Abs[z][[{1001, 1126, 1251}]], 0.001]
chirp = ChirpSignal[Take[t, 1000], {10., 1., 200.}];
ph = PhaseUnwrap[Arg[AnalyticSignal[chirp]]];
Round[(ph[[501]] - ph[[500]]) fs/(2 Pi), 0.1]
