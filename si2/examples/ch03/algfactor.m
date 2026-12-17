# Section 3.2: factoring x^4 + 1 over Q(Sqrt[2]) by Trager's norm.
Resultant[t^2 - 2, x^4 + 1, t]
r = Resultant[t^2 - 2, (x - t)^4 + 1, t]
SquareFreeQ[r]
FactorList[r]
PolynomialGCD[x^4 + 1, (x + Sqrt[2])^4 + 1, Extension -> Sqrt[2]]
PolynomialGCD[x^4 + 1, (x + Sqrt[2])^4 - 8 (x + Sqrt[2])^2 + 25, Extension -> Sqrt[2]]
Factor[x^4 + 1, Extension -> Sqrt[2]]
# A primitive element of Q(Sqrt[2], I): the norm of x^2 + 1 shifted by s = 1.
Resultant[t^2 - 2, (x - t)^2 + 1, t]
g = Root[#^4 - 2 #^2 + 9 &, 4];
PolynomialGCD[t^2 - 2, (g - t)^2 + 1, Extension -> g]
