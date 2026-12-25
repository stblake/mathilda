# Figure: half a second of a linear chirp sweeping from 10 Hz at t = 0 to 200 Hz at t = 1, sampled at 1 kHz.
t = N[Range[0, 499]]/1000;
fig = ListPlot[ChirpSignal[t, {10., 1., 200.}], Joined -> True, DataRange -> {0, 0.499}, PlotRange -> {-1.1, 1.1}]
