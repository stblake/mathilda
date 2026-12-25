fs = 1000.; t = N[Range[0, 3999]]/fs; x = Sin[2 Pi 50 t] + 0.5 Sin[2 Pi 120 t]; pure = Sin[2 Pi 50 t];
RecurrenceFilter[{{1}, {1/3, 1/3, 1/3}}, {3., 6., 9., 12., 15.}]
Round[RecurrenceFilter[{{1, -0.5}, {0.5}}, {1., 1., 1., 1., 1.}], 0.0001]
sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 2 Pi 80.}, s], 1/fs, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 2 Pi 80.}]];
lp = RecurrenceFilter[sos, x];
Round[fs GroupDelay[sos, 2 Pi {10., 50.}], 0.01]
zp = ZeroPhaseFilter[sos, x];
Round[{Max[Abs[Take[lp - pure, {500, 3500}]]], Max[Abs[Take[zp - pure, {500, 3500}]]]}, 0.001]
