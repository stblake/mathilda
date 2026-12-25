tapers = SlepianSequences[64, 4, 3];
Dimensions[tapers]
Round[tapers . Transpose[tapers], 10.^-12]
fs = 1000.; t = N[Range[0, 1023]]/fs;
{f, s} = MultitaperSpectrum[Sin[2 Pi 125 t], 4, SamplingFrequency -> fs];
f[[First[Ordering[s, -1]]]]
