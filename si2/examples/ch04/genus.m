# Section 4.3: the genus of y^4 = x^3 + 1, by Riemann-Hurwitz and by Pluecker.
c = AlgebraicCurve[y^4 - x^3 - 1, {x, y}];
AlgebraicCurveGenus[c]
c["GenusCertificate"]
AlgebraicCurveSingularities[c]
PuiseuxSeries[c, {x, Infinity, 2}, t]
# The cyclic-cover formula, as the Trager engine evaluates it.
LoadModule["trager/Trager.m"]
Trager`Private`curveGenus[4, x^3 + 1, x]
Trager`Private`curveGenus[6, (x - 1)^2 (x + 1)^3 x^4, x]
# A singular curve of degree 7 and genus 0.
AlgebraicCurveSingularities[(y^2 - x^3)^2 - x^7, {x, y}]
AlgebraicCurveGenus[(y^2 - x^3)^2 - x^7, {x, y}]
