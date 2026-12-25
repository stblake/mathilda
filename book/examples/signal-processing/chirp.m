fs = 1000.; t = N[Range[0, 999]]/fs;
chirp = ChirpSignal[t, {10., 1., 200.}];
Round[Take[chirp, 5], 0.0001]
ChirpSignal[1/2, {10, 1, 200}]
Round[GaussianPulse[{-0.01, 0., 0.01}, 100., 0.5], 0.0001]
GaussianPulse[0.01, 100., 0.5, "Envelope"]
