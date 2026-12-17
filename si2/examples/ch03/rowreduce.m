# Section 3.5: reduced row echelon form over Q(a), and Lemma F.
m = {{a, 1, 1, a^2}, {1, a, 1, a}, {1, 1, a, 1}};
RowReduce[m] // Together
RowReduce[m /. a -> 1]
s1 = Resultant[Z x^2 - a, x - 1, x]
s2 = Resultant[Z x^2 - a, x + 1, x]
Resultant[Z x^2 - a, x^2 - 1, x]
PolynomialLCM[s1, s2]
RowReduce[m /. a -> -2]
