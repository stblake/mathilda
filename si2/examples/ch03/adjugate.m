# Section 3.3: the inverse of 1 + t modulo t^3 - a, over Q(a), by the adjugate.
m = {{1, 0, a}, {1, 1, 0}, {0, 1, 1}};
Det[m]
Adjugate[m][[All, 1]]
PolynomialRemainder[Expand[(1 + t) (1 - t + t^2)], t^3 - a, t]
Resultant[t^3 - a, 1 + t, t]
LoadModule["trager/Trager.m"];
Trager`Private`fnAdjugateInverse[1 + t, t^3 - a, t]
