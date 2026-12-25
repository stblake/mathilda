fs = 1000.; t = N[Range[0, 3999]]/fs; x = Sin[2 Pi 50 t] + 0.5 Sin[2 Pi 120 t];
noise = Sin[1.7 N[Range[4000]]^2];
{f, p} = WelchSpectrum[x + noise, SegmentLength -> 256, SamplingFrequency -> fs];
{Length[f], f[[2]]}
f[[First[Ordering[p, -1]]]]
f[[26 + First[Ordering[Drop[p, 26], -1]]]]
p1 = PeriodogramArray[x + noise];
{Length[p1], Length[p]}
