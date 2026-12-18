# Section 5.7: integral bases over Q(a, b) by the idealizer method.
LoadModule["trager/Trager.m"]
Fab = Trager`Private`fieldFn[{a, b}];
{M, d} = Trager`Private`paramIntegralBasisData[y^3 - (x - a)^2 (x - b), y, x, Fab];
M . y^Range[0, 2] / d
{M, d} = Trager`Private`paramIntegralBasisData[y^2 - x^3 - a x - b, y, x, Fab];
M . y^Range[0, 1] / d
{M, d} = Trager`Private`paramIntegralBasisData[(y^2 - a x^3)^2 - x^7, y, x, Trager`Private`fieldFn[{a}]];
Together[M . y^Range[0, 3] / d]
