# Section 4.2: places of y^3 - y - x^2 = 0 over x = 0 and over x = Infinity.
NewtonPolygon[y^3 - y - x^2, {x, y}, {x, 0}]
PuiseuxSeries[y^3 - y - x^2, {x, y}, {x, 0, 5}]
NewtonPolygon[y^3 - y - x^2, {x, y}, {x, Infinity}]
PuiseuxSeries[y^3 - y - x^2, {x, y}, {x, Infinity, 6}, t]
# A place of degree 2: the two roots of y^2 = 2 are one place over Q.
PuiseuxSeries[y^2 - x - 2, {x, y}, {x, 0, 3}]
# A singular point with one place: y^3 = x^7, e = 3.
NewtonPolygon[y^3 - x^7, {x, y}, {x, 0}]
PuiseuxSeries[y^3 - x^7, {x, y}, {x, 0, 8}, t]
# Classical against rational expansions: Sqrt[-2] is not needed.
PuiseuxSeries[y^2 + 2 x^3, {x, y}, {x, 0, 3}]
PuiseuxSeries[y^2 + 2 x^3, {x, y}, {x, 0, 3}, t]
