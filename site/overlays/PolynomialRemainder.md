---
status: Stable
references:
  - "von zur Gathen & Gerhard, \"Modern Computer Algebra\" (3rd ed.), Ch. 2 (division with remainder over a field)."
  - "Geddes, Czapor & Labahn, \"Algorithms for Computer Algebra\" (1992), Ch. 2."
---
### Worked examples

```mathematica
In[1]:= PolynomialRemainder[x^2 - 1, x - 1, x]
Out[1]= 0
```

```mathematica
In[1]:= PolynomialRemainder[x^3 + 2 x^2 + x + 1, x + 1, x]
Out[1]= 1
```

```mathematica
In[1]:= PolynomialRemainder[x^2 + 1, x, x]
Out[1]= 1
```

```mathematica
In[1]:= PolynomialRemainder[x^5 + x + 1, x^2 + 1, x]
Out[1]= 1 + 2 x
```

```mathematica
In[5]:= PolynomialRemainder[x^3 + 2 x + 1, 2 x + 1, x]  (* over the rationals: the value of the cubic at x = -1/2 *)
In[6]:= PolynomialRemainder[x^3 + 2 x + 1, 2 x + 1, x, Modulus -> 5]  (* over the integers modulo 5 *)
In[7]:= PolynomialRemainder[x^4 + 1, x^2 + x + 1, x, Modulus -> 2]  (* arithmetic in the field of 4 elements, built from polynomials modulo 2 *)
In[8]:= PolynomialRemainder[x^2 + 1, 2 x + 1, x, Modulus -> 4]  (* 2 has no inverse modulo 4, so the call stays unevaluated *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Modulus` | `0` | `0` divides over the field of the coefficients. An integer `m >= 2` divides over the integers modulo `m`; coefficients of the answer lie in `0 .. m-1`. The leading coefficient of the divisor must be invertible modulo `m`. Any other value leaves the call unevaluated. |
| `Extension` | `None` | `None` takes the coefficients as they are. An algebraic number `a`, such as `Sqrt[2]`, divides over `Q(a)`. `Automatic` looks for one algebraic generator in the two polynomials. |

### Notes

`PolynomialRemainder[p, q, x]` returns the remainder left after dividing `p`
by `q` in `x`; its degree is always strictly less than that of `q`. A zero
remainder, as for `x^2 - 1` divided by `x - 1`, certifies that `q` divides `p`
exactly. For a linear divisor the remainder is the value of `p` at the root of
the divisor: `x^3 + 2x^2 + x + 1` at `x = -1` is `1`. The companion
`PolynomialQuotient` returns the quotient; together they satisfy
`p = q*quotient + remainder`.
