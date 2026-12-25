# Figure: magnitude responses of fifth-order analog lowpass designs with their -3 dB point at 1 rad/s:
# Butterworth (maximally flat), Chebyshev I (passband ripple), Chebyshev II (stopband ripple), elliptic (both).
w = N[Range[0, 300]]/100;
mag[m_] := Abs[FrequencyResponse[m, w]];
models = {ButterworthFilterModel[{5, 1}, s], Chebyshev1FilterModel[{5, 1}, s], Chebyshev2FilterModel[{5, 1}, s], EllipticFilterModel[{5, 1}, s]};
fig = ListPlot[mag /@ models, Joined -> True, DataRange -> {0, 3}, PlotRange -> {0, 1.1}, PlotLegends -> {"Butterworth", "Chebyshev I", "Chebyshev II", "elliptic"}]
