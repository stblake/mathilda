### Worked examples

```mathematica
In[1]:= PolynomialQuotientRemainder[x^5 + x + 1, x^2 + 1, x]  (* The list {quotient, remainder} *)
In[2]:= {q, r} = PolynomialQuotientRemainder[x^5 + x + 1, x^2 + 1, x];
In[3]:= Expand[q (x^2 + 1) + r]  (* Quotient times divisor plus remainder gives the dividend back *)
```

```mathematica
In[1]:= PolynomialQuotientRemainder[x^2 + 1, 2 x + 1, x]  (* Coefficients may become fractions *)
In[2]:= PolynomialQuotientRemainder[x + 1, x^2, x]  (* A dividend of lower degree is its own remainder *)
In[3]:= PolynomialQuotientRemainder[x^2 + a x + b, x - c, x]  (* Symbolic coefficients: the remainder is the value at x = c *)
In[4]:= PolynomialQuotientRemainder[x^2 + x y + y^2, x + y, y]  (* The third argument chooses the variable *)
```

```mathematica
In[1]:= PolynomialQuotientRemainder[x^3 + 2 x + 1, 2 x + 1, x, Modulus -> 5]  (* Coefficients modulo a prime *)
In[2]:= PolynomialQuotientRemainder[x^4 - 2, x^2 - Sqrt[2], x, Extension -> Sqrt[2]]  (* Exact division over the field with Sqrt[2] *)
```

```mathematica
In[1]:= PolynomialQuotientRemainder[(x^5 + 1)/x, x^2 + 1, x]  (* A rational dividend: the remainder is still a polynomial *)
In[2]:= PolynomialQuotientRemainder[x^5 - x, x^2 + 1, x] === {PolynomialQuotient[x^5 - x, x^2 + 1, x], PolynomialRemainder[x^5 - x, x^2 + 1, x]}  (* Both halves in one call *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Extension` | `None` | An algebraic number such as `Sqrt[2]`, or `Automatic`: the coefficients are treated as elements of the field it generates. `Automatic` finds the numbers in the input. `None` adds nothing. |
| `Modulus` | `0` | `0` for ordinary coefficients, or an integer `m > 1` for coefficients modulo `m`. For a composite `m` the leading coefficient of the divisor must be invertible modulo `m`. Otherwise the call stays unevaluated. |

### Notes

- The remainder has lower degree in `x` than the divisor.
- A zero divisor leaves the call unevaluated.
- See also `PolynomialQuotient`, `PolynomialRemainder`, `PolynomialReduce`, `PolynomialMod`, `QuotientRemainder`.
