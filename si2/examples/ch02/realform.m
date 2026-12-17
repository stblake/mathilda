# Section 2.5: Rioboo's real form, in one variable and on a curve.
A = x^3 - 3 x + 1; B = x^2 - 2;
f = Together[D[2 ArcTan[A/B], x]]
Integrate`LogToAtan[A, B, x]
Together[D[Integrate`LogToAtan[A, B, x], x] - f]
{2 ArcTan[A/B] /. x -> 1414/1000, 2 ArcTan[A/B] /. x -> 1415/1000} // N
Integrate[f, x]
# The genus-0 companion of E1: t = x^(1/3) is a rational parameter.
AlgebraicCurveGenus[y^3 - x, {x, y}]
Integrate[x^(1/3)/(1 + x), x, Method -> "Trager"]
Integrate[3 t^3/(1 + t^3), t]
# E1 itself: the curve y^4 = x^2 - 1 has genus 1, and no rational parameter.
AlgebraicCurveGenus[y^4 - x^2 + 1, {x, y}]
Timing[e1 = Integrate[(x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4), x, Method -> "Trager"]; {LeafCount[e1], Count[e1, _ArcTan, Infinity], Count[e1, _UnitStep, Infinity]}]
