# Section 3.1: arithmetic in Q(Sqrt[2], I), and reduction modulo p.
{a, b} = ToNumberField[{Sqrt[2], I}]
a b
a^2 + b^2
1/(1 + a + b)
MinimalPolynomial[1 + Sqrt[2] + I, z]
# Q(i) modulo p: two primes of degree 1 over 5, one of degree 2 over 7.
Factor[t^2 + 1, Modulus -> 5]
Factor[t^2 + 1, Modulus -> 7]
# Pitfall 1: cancelling before the constant is mapped (t stands for I, mapped to 2 mod 5).
Together[(t^2 + 1)/(t - 2), Modulus -> 5]
# Pitfall 2: an lcm in Q[z, t] is not an lcm in Q(Sqrt[2])[z].
PolynomialLCM[z - t, z^2 - 2]
PolynomialLCM[z - Sqrt[2], z^2 - 2, Extension -> Sqrt[2]]
