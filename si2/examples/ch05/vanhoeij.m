# Section 5.4: a quartic with a singularity that is not of radical type.
f = (y^2 - x^3)^2 - x^7;
Factor[Discriminant[f, y]]
b = IntegralBasis[f, {x, y}]
# The fourth element is integral: its characteristic polynomial over Q(x).
charpoly[e_] := Module[{t = Together[e], r}, r = Resultant[Denominator[t] u - Numerator[t], f, y]; Factor[r/Coefficient[r, u, Exponent[r, u]]]]
charpoly[b[[4]]]
# The discriminant of the basis: disc(f) divided by the square of the index x^9.
tr[e_] := Module[{c = Expand[charpoly[e]]}, -Coefficient[c, u, Exponent[c, u] - 1]]
Factor[Det[Table[tr[b[[i]] b[[j]]], {i, 4}, {j, 4}]]]
# The same curve modulo 7, and a twin over Q(Sqrt[2]).
IntegralBasis[f, {x, y}, Modulus -> 7]
IntegralBasis[(y^2 - Sqrt[2] x^3)^2 - x^7, {x, y}, Extension -> Sqrt[2]]
