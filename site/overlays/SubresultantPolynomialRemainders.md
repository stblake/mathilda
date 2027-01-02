### Worked examples

```mathematica
In[1]:= SubresultantPolynomialRemainders[x^3 - 2 x + 5, x^2 - 3, x]  (* The two inputs, then the successive remainders *)
In[2]:= Resultant[x^3 - 2 x + 5, x^2 - 3, x]  (* Here the last one is the resultant *)
```

```mathematica
In[1]:= SubresultantPolynomialRemainders[x^4 - 1, x^2 - 1, x]  (* The list stops when a division is exact *)
In[2]:= SubresultantPolynomialRemainders[(x - 1) (x - 2) (x - 3), (x - 1) (x - 2) (x + 5), x]
In[3]:= Factor[-16 + 24 x - 8 x^2]  (* With common roots, the last entry is a multiple of the greatest common divisor *)
```

```mathematica
In[1]:= SubresultantPolynomialRemainders[x^2 + b x + c, 2 x + b, x]  (* A polynomial and its derivative end in the discriminant, up to sign *)
In[2]:= SubresultantPolynomialRemainders[x^3 + p x + q, 3 x^2 + p, x]  (* The same for a cubic *)
In[3]:= SubresultantPolynomialRemainders[x^2 + y^2 - 1, x - y, x]  (* Eliminates x between a circle and a line *)
```

```mathematica
In[1]:= SubresultantPolynomialRemainders[x^2 - 3, x^3 - 2 x + 5, x]  (* The input of higher degree is put first *)
In[2]:= SubresultantPolynomialRemainders[x^3 - 2 x + 5, x^2 - 3, x, Modulus -> 7]  (* Coefficients modulo 7 *)
In[3]:= SubresultantPolynomials[x^3 - 2 x + 5, x^2 - 3, x]  (* The related list of subresultants *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Modulus` | `0` | `0`, or an integer `m > 1`: the inputs and the entries of the list are reduced modulo `m`. It is accepted although `Options[SubresultantPolynomialRemainders]` is empty. |

### Notes

- Every entry is a polynomial: no fractions appear, because each division is a pseudo-division.
- The entries are defined up to a factor free of `x`. They are pseudo-remainders and are not divided by the scaling factors of the subresultant theory, so the coefficients can grow fast. In general the last entry is a multiple of the resultant.
- An input that is not a polynomial in `x` gives `SubresultantPolynomialRemainders::npoly`.
- See also `SubresultantPolynomials`, `Resultant`, `Discriminant`, `PolynomialGCD`, `PolynomialRemainder`.
