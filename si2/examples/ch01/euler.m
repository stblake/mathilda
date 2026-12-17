# Chapter 1, section 1.1: Euler's integrals of 1776-77, integrated and checked by differentiation.
# E668: the integrand of the title.
f1 = Sqrt[1 + x^4]/(1 - x^4);
F1 = Integrate[f1, x]
PossibleZeroQ[D[F1, x] - f1]
# E688: the integrand of the title.
f2 = 1/((1 + x) (2 x^2 - 1)^(1/4));
F2 = Integrate[f2, x]
PossibleZeroQ[D[F2, x] - f2]
# E695: both signs of the title.
f3 = 1/((3 + x^2) (1 + 3 x^2)^(1/3));
f4 = 1/((3 - x^2) (1 - 3 x^2)^(1/3));
{F3, F4} = {Integrate[f3, x], Integrate[f4, x]};
PossibleZeroQ[{D[F3, x] - f3, D[F4, x] - f4}]
# E689: a genus-3 curve; the antiderivative is long, so only its size is shown.
f5 = (1 - x^2)^2/((1 + x^2) (1 + 6 x^2 + x^4)^(3/4));
F5 = Integrate[f5, x];
LeafCount[F5]
PossibleZeroQ[D[F5, x] - f5]
# The genus of each curve.
AlgebraicCurveGenus[#, {x, y}] & /@ {y^2 - (1 + x^4), y^4 - (2 x^2 - 1), y^3 - (1 + 3 x^2), y^4 - (1 + 6 x^2 + x^4)}
