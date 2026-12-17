# Chapter 1, section 1.5: one integral across the eras.
# Chebyshev 1857 (JMPA (2) 2, pp. 34-42); Davenport 1981 (LNCS 102, App. 2, Ex. 5).
d = Sqrt[x^4 + 4 x^3 + 2 x^2 + 1];
g = (2 x^6 + 4 x^5 + 7 x^4 - 3 x^3 - x^2 - 8 x - 8)/((2 x^2 - 1)^2 d);
# Chebyshev's answer (p. 42), with P and Q his two polynomials.
P = 2 x^5 + x^3 + 3 x^2 - x + 1; Q = 2 x^2 - x + 1;
u = (1 - 3 x) Sqrt[x + 1]; v = Sqrt[x^3 + 3 x^2 - x + 1];
H = (x + 1/2) d/(2 x^2 - 1) + Log[((u + v)/(u - v))^10 (P - Q d)/(P + Q d)]/4;
Simplify[D[H, x] - g, x > 0]
# Mathilda's answer.
A = Integrate[g, x]
Simplify[D[A, x] - g]
