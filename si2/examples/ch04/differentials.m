# Section 4.5: holomorphic differentials, and the residues of dx/(x y) on y^2 = x^3 + 1.
HolomorphicDifferentials[y^4 - x^3 - 1, {x, y}]
HolomorphicDifferentials[y^2 - x^3 - 1, {x, y}]
# The places over x = 0, with x as uniformising parameter, and the residues there.
br = PuiseuxSeries[y^2 - x^3 - 1, {x, y}, {x, 0, 4}, t]
Table[Residue[Normal[(1/(x y)) /. b] D[x /. b, t], {t, 0}], {b, br}]
# The place at infinity: x = 1/t^2, and no residue.
bi = PuiseuxSeries[y^2 - x^3 - 1, {x, y}, {x, Infinity, 6}, t]
Table[Residue[Normal[(1/(x y)) /. b] D[x /. b, t], {t, 0}], {b, bi}]
