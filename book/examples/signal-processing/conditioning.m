model = ToDiscreteTimeModel[ButterworthFilterModel[{12, 2 Pi 0.01}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 2 Pi 0.01}];
Exponent[Denominator[First[First[model[z]]]], z]
impulse = UnitVector[2000, 1] + 0.;
Max[Abs[RecurrenceFilter[model, impulse]]]
Max[Abs[RecurrenceFilter[ToSecondOrderSections[model], impulse]]]
