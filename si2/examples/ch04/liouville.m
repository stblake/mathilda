# Section 4.6: the integral of dx/(x y) on y^2 = x^3 + 1, and the orders of its logand.
Integrate[1/(x Sqrt[x^3 + 1]), x]
v = (Sqrt[x^3 + 1] - 1)/(Sqrt[x^3 + 1] + 1);
Series[v, {x, 0, 4}]
Together[D[Log[v]/3, x] - 1/(x Sqrt[x^3 + 1])]
