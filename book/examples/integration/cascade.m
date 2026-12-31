# Symbolic Integration -- the cascade, its budgets, and what is still open
{$TragerCascadeBudget, $BronsteinCascadeBudget}
Check[Integrate[Log[x]/Sqrt[1 + x^3], x], Last[$MessageList]]
Integrate[1/x + (Pi/2 - ArcSin[3/5] - ArcSin[4/5]) E^x^2, x, Method -> "Bronstein"]
Check[Integrate[E^x^2 + Pi/2 - ArcSin[3/5] - ArcSin[4/5], x, Method -> "Bronstein"], Last[$MessageList]]
Integrate[Sqrt[Tan[x]], x, Method -> "Bronstein"]
