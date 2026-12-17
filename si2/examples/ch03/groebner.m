# Section 3.6: lex Groebner bases and elimination.
GroebnerBasis[{a^2 - 2, b^2 + 1, g - a - b}, {a, b, g}]
gb = GroebnerBasis[{u^2 - x, v^3 - x, y - u - v}, {u, v, y, x}];
First[gb]
Select[gb, FreeQ[#, u] && Exponent[#, v] == 1 &]
Eliminate[{u^2 == x, v^3 == x, y == u + v}, {u, v}]
