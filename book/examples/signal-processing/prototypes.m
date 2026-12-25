b3 = ButterworthFilterModel[{3, 1}, s]
TransferFunctionPoles[b3]
Abs[First[First[b3[I]]]]
Chop[Abs[First[First[b3[10 I]]]]^2 - 1/(1 + 10.^6)]
c3 = Chebyshev1FilterModel[{3, 1}, s];
Round[Abs[First[First[c3[I]]]], 0.0001]
Round[Abs[First[First[EllipticFilterModel[{3, 1}, s][I]]]], 0.0001]
