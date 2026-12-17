# Section 2.1: one rational integral through every stage of SI I's chapter 2.
f = Together[D[(x + 1)/(x^2 + 2), x] - 4 (x^2 + 1)/(x^4 - 4 x^2 + 1)]
FactorSquareFreeList[Denominator[f]]
# Hermite reduction (Mack's linear version): f = g' + h, h with squarefree denominator.
{g, h} = Integrate`HermiteReduce[f, x]
{A, Dn} = {Numerator[h], Denominator[h]}
# The Rothstein-Trager resultant and its squarefree factorisation.
R = Resultant[Dn, A - z D[Dn, x], x]
FactorSquareFreeList[R]
# Lazard-Rioboo-Trager: the subresultant of degree 2 is the log argument.
sr = SubresultantPolynomials[Dn, A - z D[Dn, x], x];
S2 = sr[[3]]
PolynomialGCD[Coefficient[S2, x, 2], z^2 - 2]
Factor[PolynomialRemainder[S2, z^2 - 2, z]]
Integrate`IntRationalLogPart[h, x, z]
# Czichowski: a lexicographic Groebner basis with x > z gives the same pair.
GroebnerBasis[{Dn, A - z D[Dn, x]}, {x, z}]
F = Integrate[f, x]
Together[D[F, x] - f]
Integrate[f, x, Method -> {"BronsteinRational", "Hermite" -> "HorowitzOstrogradsky", "RealForm" -> None}]
