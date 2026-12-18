# Section 5.1: the integral closure of Q[x] on the nodal cubic y^2 = x^2 (x + 1).
f = y^2 - x^2 (x + 1);
Factor[Discriminant[f, y]]
b = IntegralBasis[f, {x, y}]
# The characteristic polynomial of an element over Q(x).
charpoly[e_] := Module[{t = Together[e], r}, r = Resultant[Denominator[t] u - Numerator[t], f, y]; Factor[r/Coefficient[r, u, Exponent[r, u]]]]
charpoly[y/x]
# The trace is minus the subleading coefficient; the discriminant of a basis is the determinant of its trace form.
tr[e_] := Module[{c = Expand[charpoly[e]]}, -Coefficient[c, u, Exponent[c, u] - 1]]
Factor[Det[Table[tr[b[[i]] b[[j]]], {i, 2}, {j, 2}]]]
