# Section 5.2: the simple radical curve y^3 = (x^2 + 1)^2 (x - 1).
LoadModule["trager/Trager.m"]
B = Trager`Private`curveBasis[3, (x^2 + 1)^2 (x - 1), x];
B["d"]
Table[y^i/B["d"][[i + 1]], {i, 0, 2}]
IntegralBasis[y^3 - (x^2 + 1)^2 (x - 1), {x, y}]
# The derivation is diagonal, w_i' = s_i w_i.
B["s"]
Together[(x - 1) (x^2 + 1) B["s"]]
# The multiplication table: w_2 w_2 = (x - 1) w_1.
B["mult"][[3, 3]]
