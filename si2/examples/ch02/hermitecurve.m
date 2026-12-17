# Section 2.2: Hermite reduction on the curve y^2 = x^3 + 1.
LoadModule["trager/Trager.m"]
B = Trager`Private`curveBasis[2, x^3 + 1, x];
# The basis {1, y} and the logarithmic derivatives of its elements.
B["s"]
# f = y/(x^3 + 1)^2 = 1/(x^3 + 1)^(3/2), coordinates {0, 1/(x^3 + 1)^2}.
Trager`Private`hermiteReduce[B, {0, 1/(x^3 + 1)^2}]
Together[D[2 x/(3 Sqrt[x^3 + 1]), x] + 1/(3 Sqrt[x^3 + 1]) - 1/(x^3 + 1)^(3/2)]
Trager`TragerIntegrate[1/(x^3 + 1)^(3/2), x, "Trager"]
