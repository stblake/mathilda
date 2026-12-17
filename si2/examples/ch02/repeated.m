# Section 2.4: a residue resultant with a repeated factor, (Z^4 - 2)^3.
q = z^4 - 2; S = x^3 + z x + 1;
# h = sum over q(a) = 0 of a S'(a, x)/S(a, x), built with two resultants.
Dn = Resultant[q, S, z]
An = Coefficient[Resultant[q, S + e z D[S, x], z], e, 1]
R = Resultant[Dn, An - z D[Dn, x], x];
FactorSquareFreeList[R]
sr = SubresultantPolynomials[Dn, An - z D[Dn, x], x];
Exponent[sr[[4]], x]
PolynomialGCD[Coefficient[sr[[4]], x, 3], q]
s3 = PolynomialRemainder[sr[[4]], q, z];
PolynomialRemainder[Expand[s3 - Coefficient[s3, x, 3] S], q, z]
Timing[Integrate`IntRationalLogPart[An/Dn, x, z]]
Integrate[An/Dn, x, Method -> {"BronsteinRational", "RealForm" -> None}]
Timing[F = Integrate[An/Dn, x]]
Together[D[F, x] - An/Dn]
# The plan's example E3: R(Z) = (Z^4 - 1/5000)^6, built the same way.
q3 = z^4 - 1/5000; S3 = x^6 - x^5 + x^4 - x^3 + x - 1 + 20 z x (x^4 - x^3 + x^2 - x + 1) + 100 z^2 (1 - x)^2 (x^2 + 1);
D3 = Resultant[q3, S3, z]; A3 = Coefficient[Resultant[q3, S3 + e z D[S3, x], z], e, 1];
Exponent[{A3, D3}, x]
Timing[FactorSquareFreeList[Resultant[D3, A3 - z D[D3, x], x]]]
Timing[Integrate[A3/D3, x, Method -> {"BronsteinRational", "RealForm" -> None}]]
