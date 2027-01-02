---
status: Stable
references:
  - "von zur Gathen & Gerhard, \"Modern Computer Algebra\" (3rd ed.), Ch. 2 (division with remainder over a field)."
  - "Geddes, Czapor & Labahn, \"Algorithms for Computer Algebra\" (1992), Ch. 2."
---
### Worked examples

```mathematica
In[1]:= PolynomialQuotient[x^2 - 1, x - 1, x]
Out[1]= 1 + x
```

```mathematica
In[1]:= PolynomialQuotient[x^3 + 2 x^2 + x + 1, x + 1, x]
Out[1]= x + x^2
```

```mathematica
In[1]:= PolynomialQuotient[x^2 + 1, x, x]
Out[1]= x
```

```mathematica
In[1]:= PolynomialQuotient[x^4 - 2, x^2 - Sqrt[2], x, Extension -> Sqrt[2]]
Out[1]= Sqrt[2] + x^2
```

```mathematica
In[5]:= PolynomialQuotient[x^3 + 2 x + 1, 2 x + 1, x]  (* over the rationals the quotient has fractions *)
In[6]:= PolynomialQuotient[x^3 + 2 x + 1, 2 x + 1, x, Modulus -> 5]  (* the same division over the integers modulo 5 *)
In[7]:= PolynomialMod[(2 x + 1) (3 + x + 3 x^2) + 3, 5]  (* check: divisor times quotient plus the remainder 3 *)
In[8]:= PolynomialQuotient[x^3 + 2 x + 1, 3 x + 1, x, Modulus -> 4]  (* a composite modulus works when the leading coefficient, here 3, is invertible *)
In[9]:= PolynomialQuotient[x^2 + 1, 2 x + 1, x, Modulus -> 4]  (* 2 has no inverse modulo 4, so the call stays unevaluated *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Modulus` | `0` | `0` divides over the field of the coefficients. An integer `m >= 2` divides over the integers modulo `m`; coefficients of the answer lie in `0 .. m-1`. The leading coefficient of the divisor must be invertible modulo `m`, which is automatic for a prime `m` unless it reduces to 0. Any other value leaves the call unevaluated. |
| `Extension` | `None` | `None` takes the coefficients as they are. An algebraic number `a`, such as `Sqrt[2]`, divides over `Q(a)`. `Automatic` looks for one algebraic generator in the two polynomials. |

### Notes

`PolynomialQuotient[p, q, x]` performs long division of `p` by `q` in the
variable `x` and returns only the quotient, discarding the remainder. So
`(x^2 + 1) / x` yields `x` (dropping the remainder 1) and `x^2 - 1` divides
exactly by `x - 1` to give `1 + x`. Pair it with `PolynomialRemainder` to
recover the full relation `p = q*quotient + remainder`, or use
`PolynomialQuotientRemainder` to get both from one division.
