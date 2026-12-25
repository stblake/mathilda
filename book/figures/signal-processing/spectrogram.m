# Figure: the spectrogram of the 10 -> 200 Hz chirp: log magnitude of Hann-windowed 64-sample frames every
# 8 samples. Time (frame number) runs left to right and frequency (bin k is 1000 k/64 Hz) upward.
t = N[Range[0, 999]]/1000; chirp = ChirpSignal[t, {10., 1., 200.}];
sg = Abs[SpectrogramArray[chirp, 64, 8, HannWindow]];
fig = ArrayPlot[Reverse[Transpose[Log[0.05 + Take[sg, All, 17]]]], AspectRatio -> 1/2]
