fs = 1000.; t = N[Range[0, 3999]]/fs; x = Sin[2 Pi 50 t] + 0.5 Sin[2 Pi 120 t];
X = Fourier[x, FourierParameters -> {1, -1}];
(Ordering[Abs[Take[X, 2000]], -2] - 1) fs/Length[x]
Round[Abs[X[[{201, 481}]]], 0.1]
{Total[x^2], Total[Abs[X]^2]/Length[x]}
Chop[X[[201]] - Conjugate[X[[3801]]]]
