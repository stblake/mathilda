SeedRandom[7]; ts = Sort[RandomReal[{0, 10}, 200]];
ys = Sin[2 Pi 1.3 ts];
freqs = 2 Pi N[Range[1, 300]]/100;
pg = LombScarglePeriodogram[ts, ys, freqs];
freqs[[First[Ordering[pg, -1]]]]/(2 Pi)
