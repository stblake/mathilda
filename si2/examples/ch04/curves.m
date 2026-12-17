# Section 4.1: the curve y^2 = x^3 + 1, its projective closure, and the derivation.
c = AlgebraicCurve[y^2 - x^3 - 1, {x, y}]
{c["Degree"], c["AbsolutelyIrreducibleQ"]}
HomogenizeCurve[c, z]
# Irreducible over Q but not over Qbar: x/y is a square root of 2 on this curve.
AlgebraicCurve[x^2 - 2 y^2, {x, y}]["AbsolutelyIrreducibleQ"]
# y' = -F_x/F_y, and the same element written on the basis 1, y.
F = y^2 - x^3 - 1;
yp = Together[-D[F, x]/D[F, y]]
Together[(yp - 3 x^2 y/(2 (x^3 + 1))) /. y -> Sqrt[x^3 + 1]]
