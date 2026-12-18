# Section 5.5: normality at infinity on y^3 = (x^2 + 1)^2 (x - 1).
LoadModule["trager/Trager.m"]
B = Trager`Private`curveBasis[3, (x^2 + 1)^2 (x - 1), x];
B["delta"]
Total[B["delta"]] - 3 + 1
AlgebraicCurveGenus[AlgebraicCurve[y^3 - (x^2 + 1)^2 (x - 1), {x, y}]]
# The basis w_0 + w_1, w_1, w_2 of the same module: order at infinity and leading vector of each row.
rows = {{1, 1, 0}, {0, 1, 0}, {0, 0, 1}};
Trager`Private`rowInfData[Trager`Private`fieldQ[], B, #, 1] & /@ rows
Trager`Private`normalizeAtInfinity[Trager`Private`fieldQ[], B, rows, 1, x]
