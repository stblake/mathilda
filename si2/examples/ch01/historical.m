# Chapter 1, sections 1.1-1.2: the classical antiderivatives, checked by differentiation.
# Chebyshev 1864 (JMPA (2) 9, p. 239): the three-logarithm form of his answer.
R = x^4 + x^2 + x + 1/4;
F = Log[(x^2 + Sqrt[R])/(x^2 - Sqrt[R])]/12 + Log[(x^2 - 1/2 + Sqrt[R])/(x^2 - 1/2 - Sqrt[R])]/6 + Log[(x^2 + 1/2 + Sqrt[R])/(x^2 + 1/2 - Sqrt[R])]/6;
Simplify[D[F, x] - (x + 1/6)/Sqrt[R]]
# Gunther 1882 (Bull. SMF 10, p. 93): the first of Clausen's three pieces.
S1 = ArcTan[(x - 1)^2/(3 Sqrt[x^3 - 1])]/3;
Simplify[D[S1, x] - (x - 1)/(2 (x + 2) Sqrt[x^3 - 1])]
# Gunther 1882 (p. 97): Clausen's formula for the whole integral, valid for x > 1.
f = x/((x^3 + 8) Sqrt[x^3 - 1]);
G = ArcTan[3 x (x - 1)/((4 - x) Sqrt[x^3 - 1])]/18 + Log[(Sqrt[x^2 + x + 1] + Sqrt[3 (x - 1)])/(Sqrt[x^2 + x + 1] - Sqrt[3 (x - 1)])]/(12 Sqrt[3]);
Simplify[D[G, x] - f, x > 1]
PossibleZeroQ[D[G, x] - f]
