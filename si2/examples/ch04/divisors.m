# Section 4.4: integral bases, divisors and Riemann-Roch spaces.
IntegralBasis[y^2 - x^3 - 1, {x, y}]
IntegralBasis[y^2 - x^2 (x + 1), {x, y}]
IntegralBasis[y^3 - x^7, {x, y}]
# D = 2 (-1, 0) - 2 Infinity on y^2 = x^3 + 1 is the divisor of 1/(x + 1) negated.
d = CurveDivisor[AlgebraicCurve[y^2 - x^3 - 1, {x, y}], <|{-1, 0} -> 2, {0, 1, 0} -> -2|>];
{d["Degree"], d["Dimension"], d["RiemannRochBasis"]}
# l(k P) for the place P at infinity of y^4 = x^3 + 1 (genus 3), k = 0, ..., 8.
Table[Length[RiemannRochBasis[y^4 - x^3 - 1, {x, y}, <|{1, 0, 0} -> k|>]], {k, 0, 8}]
RiemannRochBasis[y^4 - x^3 - 1, {x, y}, <|{1, 0, 0} -> 8|>]
