v = Sin[0.3 N[Range[512]]^1.5];
echo = v + 0.6 RotateRight[v, 40] UnitStep[Range[512] - 41];
c = CepstrumArray[echo];
First[Ordering[Take[c, {20, 200}], -1]] + 18
{cc, nd} = ComplexCepstrum[v];
Max[Abs[InverseComplexCepstrum[cc, nd] - v]] < 10^-10
