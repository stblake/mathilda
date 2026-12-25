fs = 1000.; t = N[Range[0, 999]]/fs; chirp = ChirpSignal[t, {10., 1., 200.}];
sg = Abs[SpectrogramArray[chirp, 256, 128]];
Dimensions[sg]
Table[(First[Ordering[Take[sg[[k]], 128], -1]] - 1) fs/256, {k, 1, 7}]
stft = ShortTimeFourier[chirp, 256, 64];
Dimensions[stft["Data"]]
back = InverseShortTimeFourier[stft];
Max[Abs[Take[back, {256, 744}] - 4 Take[chirp, {256, 744}]]] < 10^-12
