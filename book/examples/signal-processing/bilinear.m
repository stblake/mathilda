fs = 1000.; t = N[Range[0, 3999]]/fs; x = Sin[2 Pi 50 t] + 0.5 Sin[2 Pi 120 t];
wc = 2 Pi 80.;
analog = ButterworthFilterModel[{4, wc}, s];
plain = ToDiscreteTimeModel[analog, 1/fs, z];
warped = ToDiscreteTimeModel[analog, 1/fs, z, Method -> {"BilinearTransform", "CriticalFrequency" -> wc}];
Round[{Abs[First[FrequencyResponse[plain, {wc}]]], Abs[First[FrequencyResponse[warped, {wc}]]]}, 0.0001]
sos = ToSecondOrderSections[warped];
Round[First[sos], 0.0001]
Round[Abs[FrequencyResponse[sos, 2 Pi {50., 80., 120.}]], 0.0001]
