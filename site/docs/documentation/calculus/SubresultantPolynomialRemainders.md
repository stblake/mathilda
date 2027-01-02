# SubresultantPolynomialRemainders

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SubresultantPolynomialRemainders[a, b, x]`**

gives the polynomial-remainder

<details>
<summary>Notes</summary>

chain {a, b, R\_2, R\_3, ...} obtained by iterating pseudo-remainder over K(coeffs)\[x\] until a constant or zero remainder is reached. Used by the Lazard-Rioboo-Trager rational integration pipeline; the chain is correct modulo content scaling, which downstream consumers strip with primitive\[\].

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= SubresultantPolynomialRemainders[x^4 + 1, 2 x^3, x]
Out[1]= {1 + x^4, 2 x^3, 2}
```

### Applications (11)

The two inputs, then the successive remainders

```mathematica
In[2]:= SubresultantPolynomialRemainders[x^3 - 2 x + 5, x^2 - 3, x]
Out[2]= {5 - 2 x + x^3, -3 + x^2, 5 + x, 22}
```

Here the last one is the resultant

```mathematica
In[3]:= Resultant[x^3 - 2 x + 5, x^2 - 3, x]
Out[3]= 22
```

The list stops when a division is exact

```mathematica
In[4]:= SubresultantPolynomialRemainders[x^4 - 1, x^2 - 1, x]
Out[4]= {-1 + x^4, -1 + x^2}
```

```mathematica
In[5]:= SubresultantPolynomialRemainders[(x - 1) (x - 2) (x - 3), (x - 1) (x - 2) (x + 5), x]
Out[5]= {-6 + 11 x - 6 x^2 + x^3, 10 - 13 x + 2 x^2 + x^3, -16 + 24 x - 8 x^2}
```

With common roots, the last entry is a multiple of the greatest common divisor

```mathematica
In[6]:= Factor[-16 + 24 x - 8 x^2]
Out[6]= -8 (-2 + x) (-1 + x)
```

A polynomial and its derivative end in the discriminant, up to sign

```mathematica
In[7]:= SubresultantPolynomialRemainders[x^2 + b x + c, 2 x + b, x]
Out[7]= {c + b x + x^2, b + 2 x, -b^2 + 4 c}
```

The same for a cubic

```mathematica
In[8]:= SubresultantPolynomialRemainders[x^3 + p x + q, 3 x^2 + p, x]
Out[8]= {q + p x + x^3, p + 3 x^2, 3 q + 2 p x, 4 p^3 + 27 q^2}
```

Eliminates x between a circle and a line

```mathematica
In[9]:= SubresultantPolynomialRemainders[x^2 + y^2 - 1, x - y, x]
Out[9]= {-1 + x^2 + y^2, x - y, -1 + 2 y^2}
```

The input of higher degree is put first

```mathematica
In[10]:= SubresultantPolynomialRemainders[x^2 - 3, x^3 - 2 x + 5, x]
Out[10]= {5 - 2 x + x^3, -3 + x^2, 5 + x, 22}
```

Coefficients modulo 7

```mathematica
In[11]:= SubresultantPolynomialRemainders[x^3 - 2 x + 5, x^2 - 3, x, Modulus -> 7]
Out[11]= {5 + 5 x + x^3, 4 + x^2, 5 + x, 1}
```

The related list of subresultants

```mathematica
In[12]:= SubresultantPolynomials[x^3 - 2 x + 5, x^2 - 3, x]
Out[12]= {22, 5 + x, -3 + x^2}
```

## Implementation notes

**Algorithm.** `builtin_subresultantpolynomialremainders` checks with `PolynomialQ` that both inputs are polynomials in the symbol `x`, expands them, and orders them by degree. It then appends `pseudo_rem(previous, current, x)` until the remainder is zero or free of `x`. This is the plain pseudo-remainder sequence. The scaling factors of the subresultant chain are not divided out, because its main user, the logarithmic part of rational integration, needs only the degree and the primitive part of each entry. With `Modulus`, `subres_modulus_apply` reduces the inputs, builds the list, and reduces every entry.

**Data structures.** A growing array of `Expr*` polynomials, returned as a `List`.

**Complexity / limits.** There are at most `deg(b) + 1` divisions, but the coefficients can grow exponentially in length along the list. A remainder whose degree does not fall ends the list. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Integrate](../../calculus/Integrate/)

- K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra* (Kluwer, 1992), chapter 7.
- W. S. Brown, J. F. Traub, On Euclid's Algorithm and the Theory of Subresultants, JACM 18 (1971).
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_intrat.c`](https://github.com/stblake/mathilda/blob/main/tests/test_intrat.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Modulus` | `0` | `0`, or an integer `m > 1`: the inputs and the entries of the list are reduced modulo `m`. It is accepted although `Options[SubresultantPolynomialRemainders]` is empty. |

### Notes

- Every entry is a polynomial: no fractions appear, because each division is a pseudo-division.
- The entries are defined up to a factor free of `x`. They are pseudo-remainders and are not divided by the scaling factors of the subresultant theory, so the coefficients can grow fast. In general the last entry is a multiple of the resultant.
- An input that is not a polynomial in `x` gives `SubresultantPolynomialRemainders::npoly`.
- See also `SubresultantPolynomials`, `Resultant`, `Discriminant`, `PolynomialGCD`, `PolynomialRemainder`.
