# Section 2.6: three integrals on curves of positive genus.
LoadModule["trager/Trager.m"]
AlgebraicCurveGenus[y^2 - x^3 - 1, {x, y}]
Trager`TragerIntegrate[1/Sqrt[x^3 + 1], x, "Trager"]
Trager`TragerIntegrate[1/((x - 3) Sqrt[x^3 + 1]), x, "Trager"]
Trager`TragerIntegrate[1/((x - 2) Sqrt[x^3 + 1]), x, "Trager"]
# The Fermat quartic y^4 = x^4 + 1: genus 3, residue divisor of order 4.
AlgebraicCurveGenus[y^4 - x^4 - 1, {x, y}]
F = Integrate[1/(x^4 + 1)^(1/4), x, Method -> "Trager"]
Simplify[D[F, x] - 1/(x^4 + 1)^(1/4)]
Integrate[1/(x^4 + 1)^(1/4), x]
