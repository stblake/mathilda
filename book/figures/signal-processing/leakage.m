# Figure: the spectrum of a 52.3 Hz tone (between two bins) with no window, a Hann window and a
# Blackman-Harris window, in dB relative to each peak.
t = N[Range[0, 3999]]/1000; y = Sin[2 Pi 52.3 t];
db[s_] := Module[{a = Take[Abs[Fourier[s, FourierParameters -> {1, -1}]], 601]}, 20 Log10[a/Max[a] + 10^-9]];
curves = {db[y], db[y WindowSequence["Hann", 4000, "Periodic"]], db[y WindowSequence["BlackmanHarris", 4000, "Periodic"]]};
fig = ListPlot[curves, Joined -> True, DataRange -> {0, 150}, PlotRange -> {-160, 5}, PlotLegends -> {"none", "Hann", "Blackman-Harris"}]
