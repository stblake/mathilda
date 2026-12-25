Rationalize[SavitzkyGolayMatrix[{2}, 2]]
Round[SavitzkyGolayFilter[N[Range[10]^2], 2, 2], 0.0001]
spiky = {1., 1., 1., 9., 1., 1., 1., 1.};
MedianFilter[spiky, 1]
MeanFilter[spiky, 1]
noisy = Sin[N[Range[200]]/20] + 0.3 Sin[2.3 N[Range[200]]^2];
w = WienerFilter[noisy, 3];
Round[{Norm[noisy - Sin[N[Range[200]]/20]], Norm[w - Sin[N[Range[200]]/20]]}, 0.01]
