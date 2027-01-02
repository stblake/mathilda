# PolynomialRemainder

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolynomialRemainder[p, q, x]`**

gives the remainder from dividing p by q, treated as polynomials in x.

<details>
<summary>Notes</summary>

Option: Extension -\> alpha (default None) computes the remainder over Q(alpha); see PolynomialQuotient for the recognised alpha forms.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= PolynomialRemainder[x^4+2x+1, x^2+1, x]
Out[1]= 2 + 2 x

In[2]:= PolynomialRemainder[x^3, a x+b, x]
Out[2]= -b^3/a^3
```

### Options (2)

```mathematica
In[3]:= PolynomialRemainder[x^2 - 2, x - Sqrt[2], x, Extension -> Sqrt[2]]
Out[3]= 0

In[4]:= PolynomialRemainder[x^2 - 3, x - Sqrt[2], x, Extension -> Sqrt[2]]
Out[4]= -1
```

### Applications (8)

```mathematica
In[5]:= PolynomialRemainder[x^2 - 1, x - 1, x]
Out[5]= 0

In[6]:= PolynomialRemainder[x^3 + 2 x^2 + x + 1, x + 1, x]
Out[6]= 1

In[7]:= PolynomialRemainder[x^2 + 1, x, x]
Out[7]= 1

In[8]:= PolynomialRemainder[x^5 + x + 1, x^2 + 1, x]
Out[8]= 1 + 2 x
```

Over the rationals: the value of the cubic at x = -1/2

```mathematica
In[9]:= PolynomialRemainder[x^3 + 2 x + 1, 2 x + 1, x]
Out[9]= -1/8
```

Over the integers modulo 5

```mathematica
In[10]:= PolynomialRemainder[x^3 + 2 x + 1, 2 x + 1, x, Modulus -> 5]
Out[10]= 3
```

Arithmetic in the field of 4 elements, built from polynomials modulo 2

```mathematica
In[11]:= PolynomialRemainder[x^4 + 1, x^2 + x + 1, x, Modulus -> 2]
Out[11]= 1 + x
```

2 has no inverse modulo 4, so the call stays unevaluated

```mathematica
In[12]:= PolynomialRemainder[x^2 + 1, 2 x + 1, x, Modulus -> 4]
Out[12]= PolynomialRemainder[1 + x^2, 1 + 2 x, x, Modulus -> 4]
```

## Implementation notes

**Algorithm.** `builtin_polynomialremainder` is the companion to `PolynomialQuotient`: after
stripping an optional `Extension -> α`/`Automatic` option (routing to
`polynomialdivrem_with_extension` over `Q(α)`), it calls the shared
`poly_div_rem(p, q, x, &Q, &R)` and returns the remainder `R`, discarding the quotient. The
division is field long division in `x` (see `PolynomialQuotient`): subtract
`(lc(R)/lc(q))·x^(deg R − deg q)·q` from the running remainder until `deg R < deg q`, with a
fast exact-integer-division path for pure integer/bigint leading coefficients. The
`PolynomialQuotientRemainder` builtin exposes both outputs `{Q, R}` from a single call.

**Data structures.** Expanded `Expr` polynomial trees; coefficients extracted via
`get_coeff_expanded`.

**Options.** `Modulus -> m` is read by `poly_modulus_option` and handled by `poly_divrem_modulus`, shared with `PolynomialQuotient`: a word-size prime goes to FLINT's `nmod_poly` division (`flint_nmod_poly_divrem`); any other `m >= 2` goes to `poly_divrem_mod_classical`, which requires the leading coefficient of the divisor to be coprime to `m` and reduces quotient and remainder with `PolynomialMod`.

- `Protected`.
- The degree of the result in $x$ is guaranteed to be smaller than the degree of $q$.
- If the dividend is a multiple of the divisor, then the remainder is zero.
- Option `Extension -> alpha`: see `PolynomialQuotient` for the recognised alpha forms and the fall-through rules.
- Algebraic-number coefficients over a rational leading coefficient (radicals, `I`, `Root` objects, also in denominators) skip the per-step `Together` / `Cancel` and are zero-tested exactly, as for `PolynomialQuotient`.
- **Dense route over Q** (v0.7001). When both polynomials are expanded, in
  the one symbol `x`, with Integer or Rational coefficients, and either has
  degree 16 or more, the division runs in FLINT `fmpq_poly_divrem`
  (`src/poly/poly_dense_q.c`). The same route serves `PolynomialQuotient` and
  `PolynomialQuotientRemainder`.
  - The quotient and remainder over Q[x] are unique, so only the speed changes.
    Results were byte-identical to the classical path on a 450-case corpus.
  - Reducing a degree-254 product mod `x^128 + 1` went from 1.13 s to 0.35 ms.
  - Anything else takes the classical path: another symbol, a radical or
    inexact coefficient, or a term that is not c·x^k.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [PolynomialQuotient](../../algebra/PolynomialQuotient/), [I](../../mathematical-constants/I/), [Root](../../solutions-of-equations/Root/), [Together](../../algebra/Together/), [Cancel](../../algebra/Cancel/), [PolynomialQuotientRemainder](../../calculus/PolynomialQuotientRemainder/)

- von zur Gathen & Gerhard, "Modern Computer Algebra" (3rd ed.), Ch. 2 (division with remainder over a field).
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), Ch. 2.
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_alg_curves_nf.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_nf.c)
- Tests: [`tests/test_bertrand_mumford.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bertrand_mumford.c)

## Notes & additional examples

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
