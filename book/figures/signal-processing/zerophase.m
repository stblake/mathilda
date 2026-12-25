# Figure: a 50 Hz tone plus a 120 Hz tone, filtered by a fourth-order Butterworth lowpass at 80 Hz:
# one way (delayed by the filter's group delay) and forward-backward (no delay).
fs = 1000.; t = N[Range[0, 3999]]/fs; x = Sin[2 Pi 50 t] + 0.5 Sin[2 Pi 120 t];
sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 2 Pi 80.}, s], 1/fs, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 2 Pi 80.}]];
seg = {1001, 1100};
fig = ListPlot[{Take[x, seg], Take[RecurrenceFilter[sos, x], seg], Take[ZeroPhaseFilter[sos, x], seg]}, Joined -> True, DataRange -> {1., 1.099}, PlotLegends -> {"input", "one way", "zero phase"}]
