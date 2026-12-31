# Symbolic Integration -- Bronstein's algorithm with algebraic functions at any level
Integrate[Sqrt[Log[x] + Sqrt[Log[x]]]/(x (1 + Log[x])), x, Method -> "Bronstein"]
Integrate[Log[1 + Sqrt[Log[x]]]/x, x, Method -> "Bronstein"]
Integrate[D[Sqrt[x + Sqrt[1 + x]] Log[x], x], x, Method -> "Bronstein"]
Check[Integrate[Sqrt[Log[x] + Sqrt[Log[x]]], x, Method -> "Bronstein"], Last[$MessageList]]
Check[Integrate[E^Sqrt[x + Sqrt[x]], x, Method -> "Bronstein"], Last[$MessageList]]
Integrate[E^(a x)/Sqrt[1 + Sqrt[1 + E^(a x)]], x, Method -> "Bronstein"]
Integrate[D[Sqrt[1 + Log[-x]] Log[x], x], x, Method -> "Bronstein"]
