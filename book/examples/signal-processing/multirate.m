Downsample[{1, 2, 3, 4, 5, 6, 7}, 3]
Upsample[{1, 2, 3}, 2]
h = {0.25, 0.5, 0.25}; v = N[Range[8]];
PolyphaseFilter[h, v, {2, 1}]
PolyphaseFilter[h, v, {2, 1}] == Take[ListConvolve[h, Upsample[v, 2], {1, -1}, 0], 17]
PolyphaseFilter[h, v, {2, 3}] == Downsample[PolyphaseFilter[h, v, {2, 1}], 3]
fs = 1000.; t = N[Range[0, 3999]]/fs; x = Sin[2 Pi 50 t] + 0.5 Sin[2 Pi 120 t];
Length /@ {Decimate[x, 4], RationalResample[x, {3, 2}], FourierResample[x, 1000]}
Round[Abs[Fourier[Decimate[x, 4], FourierParameters -> {1, -1}]][[{201, 481}]], 0.1]
