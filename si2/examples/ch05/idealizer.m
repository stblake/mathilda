# Section 5.3: the idealizer method (Round 2) over Q, in Mathilda's storage form {rows, denominators}.
LoadModule["trager/Trager.m"]
Q0 = Trager`Private`fieldFn[{}];
Trager`Private`paramIntegralBasisData[y^2 - x^2 (x + 1), y, x, Q0]
Trager`Private`paramIntegralBasisData[y^2 - x^3, y, x, Q0]
# The quartic of Section 5.4: rows over x^5 on the power basis 1, y, y^2, y^3.
{M, d} = Trager`Private`paramIntegralBasisData[(y^2 - x^3)^2 - x^7, y, x, Q0];
M . y^Range[0, 3] / d
