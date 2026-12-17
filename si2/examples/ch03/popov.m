# Section 3.4: Hermite and weak Popov forms over Q[x].
h = {{1, 0, x^2 + x}, {0, 1, x^2 + 2}, {0, 0, x^3 - 2}};
w = FLINT`PolynomialWeakPopovForm[h, x, {0, 0, 0}]
Expand[Det[w]]
LoadModule["trager/Trager.m"];
Trager`Private`normalizeAtInfinity[Trager`Private`fieldQ[], <|"x" -> x, "delta" -> {0, 0, 0}|>, h, 1, x]
# The Hermite form of a matrix already in weak Popov form, and back again.
m = {{x^2 + 1, x, 1}, {x, x^2, x + 1}, {1, x + 1, x^3}};
hm = FLINT`PolynomialHermiteForm[m, x]
hm === Trager`Private`hnfModDet[Trager`Private`fieldQ[], m, x, Det[m]]
FLINT`PolynomialWeakPopovForm[hm, x, {0, 0, 0}]
