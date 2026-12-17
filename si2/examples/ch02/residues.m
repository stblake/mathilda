# Section 2.3: residues of dx/((x - 2) y) on y^2 = x^3 + 1.
LoadModule["trager/Trager.m"]
E0 = (x - 2) (x^3 + 1);
# N = 1, E = E0, m = 2, G = x^3 + 1: Res_x(W E'^2 - N^2 G, Bp) with W = Z^2.
Trager`Private`branchFreeDenominator[E0, x^3 + 1, x]
Trager`Private`residuePolynomial[1, E0, 2, x^3 + 1, x, Z]
# The residue ideal J_q for q = Z - 1/3, and for the whole factor 9 Z^2 - 1.
GroebnerBasis[{y^2 - x^3 - 1, x - 2, y - Z D[E0, x], 3 Z - 1}, {x, y, Z}]
GroebnerBasis[{y^2 - x^3 - 1, x - 2, y - Z D[E0, x], 9 Z^2 - 1}, {x, y, Z}]
# A genus-0 companion: dx/(x Sqrt[x^2 + 1]).
Trager`Private`residuePolynomial[1, x (x^2 + 1), 2, x^2 + 1, x, Z]
GroebnerBasis[{y^2 - x^2 - 1, x, y - Z D[x (x^2 + 1), x], Z - 1}, {x, y, Z}]
u = x/(1 + Sqrt[x^2 + 1]);
Together[D[Log[u], x] - 1/(x Sqrt[x^2 + 1])]
