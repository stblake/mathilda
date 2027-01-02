# PolynomialQuotientRemainder

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolynomialQuotientRemainder[p, q, x]`**

returns {Quotient, Remainder}

<details>
<summary>Notes</summary>

such that p == Quotient\*q + Remainder, with deg(Remainder) \< deg(q) in x. Single-pass companion to PolynomialQuotient/PolynomialRemainder. Accepts an optional Extension -\> alpha rule (default None) to perform the division over Q(alpha)\[x\] rather than the rational coefficient field.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= PolynomialQuotientRemainder[x^3 + x + 1, x^2 + 1, x]
Out[1]= {x, 1}
```

### Options (1)

```mathematica
In[2]:= PolynomialQuotientRemainder[x^2 - 2, x - Sqrt[2], x, Extension -> Sqrt[2]]
Out[2]= {Sqrt[2] + x, 0}
```

### Applications (11)

The list {quotient, remainder}

```mathematica
In[3]:= PolynomialQuotientRemainder[x^5 + x + 1, x^2 + 1, x]
Out[3]= {-x + x^3, 1 + 2 x}
```

```mathematica
In[4]:= {q, r} = PolynomialQuotientRemainder[x^5 + x + 1, x^2 + 1, x];
```

Quotient times divisor plus remainder gives the dividend back

```mathematica
In[5]:= Expand[q (x^2 + 1) + r]
Out[5]= 1 + x + x^5
```

Coefficients may become fractions

```mathematica
In[6]:= PolynomialQuotientRemainder[x^2 + 1, 2 x + 1, x]
Out[6]= {-1/4 + 1/2 x, 5/4}
```

A dividend of lower degree is its own remainder

```mathematica
In[7]:= PolynomialQuotientRemainder[x + 1, x^2, x]
Out[7]= {0, 1 + x}
```

Symbolic coefficients: the remainder is the value at x = c

```mathematica
In[8]:= PolynomialQuotientRemainder[x^2 + a x + b, x - c, x]
Out[8]= {a + c + x, b + a c + c^2}
```

The third argument chooses the variable

```mathematica
In[9]:= PolynomialQuotientRemainder[x^2 + x y + y^2, x + y, y]
Out[9]= {y, x^2}
```

Coefficients modulo a prime

```mathematica
In[10]:= PolynomialQuotientRemainder[x^3 + 2 x + 1, 2 x + 1, x, Modulus -> 5]
Out[10]= {3 + x + 3 x^2, 3}
```

Exact division over the field with Sqrt[2]

```mathematica
In[11]:= PolynomialQuotientRemainder[x^4 - 2, x^2 - Sqrt[2], x, Extension -> Sqrt[2]]
Out[11]= {Sqrt[2] + x^2, 0}
```

A rational dividend: the remainder is still a polynomial

```mathematica
In[12]:= PolynomialQuotientRemainder[(x^5 + 1)/x, x^2 + 1, x]
Out[12]= {(1 - x + x^3)/x, 1 - x}
```

Both halves in one call

```mathematica
In[13]:= PolynomialQuotientRemainder[x^5 - x, x^2 + 1, x] === {PolynomialQuotient[x^5 - x, x^2 + 1, x], PolynomialRemainder[x^5 - x, x^2 + 1, x]}
Out[13]= True
```

## Implementation notes

**Algorithm.** `builtin_polynomialquotientremainder` chooses among several division routines. A dividend that is a rational function goes to `polydiv_rational_dividend`: its denominator is inverted modulo the divisor with `PolynomialExtendedGCD`. With `Modulus`, `poly_divrem_modulus` uses FLINT for a word-size prime and a classical division followed by reduction otherwise. With `Extension`, `polynomialdivrem_with_extension` divides over an algebraic number field. Dense polynomials over the rationals use FLINT (`poly_dense_q_divrem`), and multivariate ones with a rational leading coefficient use `flint_multivariate_divrem_monic_lead`. Everything else uses the long division in `poly_div_rem`.

**Data structures.** `Expr*` polynomial trees, converted to FLINT dense or sparse polynomials on the fast paths. The field of an extension is a `QATower`.

**Complexity / limits.** Long division takes about `deg(p) deg(q)` coefficient operations. With symbolic leading coefficients the quotient has denominators in the parameters. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [PolynomialQuotient](../../algebra/PolynomialQuotient/), [PolynomialRemainder](../../algebra/PolynomialRemainder/), [None](../../expression-information/None/)

- K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra* (Kluwer, 1992), chapter 2.
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_extension_auto_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extension_auto_builtins.c)
- Tests: [`tests/test_ffield.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ffield.c)
- Tests: [`tests/test_flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/tests/test_flint_polymat.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Extension` | `None` | An algebraic number such as `Sqrt[2]`, or `Automatic`: the coefficients are treated as elements of the field it generates. `Automatic` finds the numbers in the input. `None` adds nothing. |
| `Modulus` | `0` | `0` for ordinary coefficients, or an integer `m > 1` for coefficients modulo `m`. For a composite `m` the leading coefficient of the divisor must be invertible modulo `m`. Otherwise the call stays unevaluated. |

### Notes

- The remainder has lower degree in `x` than the divisor.
- A zero divisor leaves the call unevaluated.
- See also `PolynomialQuotient`, `PolynomialRemainder`, `PolynomialReduce`, `PolynomialMod`, `QuotientRemainder`.
