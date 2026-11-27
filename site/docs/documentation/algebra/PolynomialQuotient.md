# PolynomialQuotient

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolynomialQuotient[p, q, x]`**

gives the quotient of p and q, treated as polynomials in x, with any remainder dropped.

<details>
<summary>Notes</summary>

Option: Extension -\> alpha (default None) divides over Q(alpha) using the Q(alpha)\[x\] long-division substrate; Sqrt\[c\], c^(1/n), and I are recognised forms for alpha. Extension -\> None and Extension -\> Automatic are accepted and currently behave as the default (no extension).

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= PolynomialQuotient[x^4+2x+1, x^2+1, x]
Out[1]= -1 + x^2

In[2]:= PolynomialQuotient[x^2+2x+1, x^3, x]
Out[2]= 0

In[3]:= PolynomialQuotient[x^2+x+1, 2x+1, x]
Out[3]= 1/4 + 1/2 x
```

### Options (3)

```mathematica
In[4]:= PolynomialQuotient[x^2 - 2, x - Sqrt[2], x, Extension -> Sqrt[2]]
Out[4]= Sqrt[2] + x

In[5]:= PolynomialQuotient[x^3 - 2, x - 2^(1/3), x, Extension -> 2^(1/3)]
Out[5]= 2^(2/3) + 2^(1/3) x + x^2

In[6]:= PolynomialQuotient[x^2 + 1, x - I, x, Extension -> I]
Out[6]= I + x
```

### Applications (4)

```mathematica
In[7]:= PolynomialQuotient[x^2 - 1, x - 1, x]
Out[7]= 1 + x

In[8]:= PolynomialQuotient[x^3 + 2 x^2 + x + 1, x + 1, x]
Out[8]= x + x^2

In[9]:= PolynomialQuotient[x^2 + 1, x, x]
Out[9]= x

In[10]:= PolynomialQuotient[x^4 - 2, x^2 - Sqrt[2], x, Extension -> Sqrt[2]]
Out[10]= Sqrt[2] + x^2
```

## Implementation notes

**Algorithm.** `builtin_polynomialquotient` strips an optional `Extension -> α`/`Automatic`
(routing to `polynomialdivrem_with_extension` over `Q(α)` when applicable), then calls the
shared `poly_div_rem(p, q, x, &Q, &R)` and returns the expanded quotient `Q`, discarding `R`.
`poly_div_rem` is textbook **field long division** in `x`: it expands both operands, repeatedly
forms the next quotient term `(lc(R)/lc(q)) · x^(deg R − deg q)`, subtracts `term·q` from the
running remainder `R`, and stops when `deg R < deg q`. A fast path detects exact integer/bigint
leading-coefficient divisions (via `mpz_tdiv_qr`) so the subtraction step never needlessly
introduces rationals; otherwise quotient coefficients are formed symbolically. Coefficients are
extracted with `get_coeff_expanded` against the already-expanded divisor.

**Data structures.** `Expr` polynomial trees in expanded form; quotient and remainder are
returned through `out_Q`/`out_R` pointers.

- `Protected`.
- Default path uses polynomial long division over the field of rational functions in the coefficients.
- Option `Extension -> alpha` (default `None`) lifts $p, q$ into $\mathbb{Q}(\alpha)[x]$ and runs the Q($\alpha$)-aware long division (`qaupoly_divrem`). Recognised forms for $\alpha$: `Sqrt[c]`, `c^(1/n)`, and `I`. `Extension -> None` and `Extension -> Automatic` are accepted and currently behave as the default. The extension path requires univariate input (a single live polynomial variable other than the alpha generator); multivariate inputs fall through to the standard path.
- Threading Extension here keeps the polynomial arithmetic in the Q($\alpha$)[x] substrate and avoids the multivariate Q[$\alpha$, x] subresultant-PRS path that is exponentially slow on Sqrt[$\alpha$]-laden coefficients.
- **Algebraic-number coefficients over a rational leading coefficient.** When the divisor's leading coefficient is rational and every coefficient is a constant algebraic number (rationals, radicals, `I`, `Root` objects, also inside denominators -- no free parameter), each division step only combines like terms. Whether a coefficient is zero is decided exactly, in the number field the coefficients' atoms generate. The coefficients are no longer put over a common denominator with `Together` / `Cancel`: that cannot reduce a `Root` object by its minimal polynomial, and it multiplied the denominators out at every step. The answer keeps the input's form of each coefficient. The same applies to `PolynomialRemainder` and `PolynomialQuotientRemainder`. A degree-12 dividend with coefficients rational in `Root[-1 - 4 #1 + #1^3 &, 1]`, over a monic degree-6 divisor, took over 20 s and now takes about 20 ms. A free parameter keeps the `Together` / `Cancel` step.

**Attributes:** `Protected`.

## References

**See also:** [I](../../mathematical-constants/I/), [Root](../../solutions-of-equations/Root/), [Together](../../algebra/Together/), [Cancel](../../algebra/Cancel/), [PolynomialRemainder](../../algebra/PolynomialRemainder/), [PolynomialQuotientRemainder](../../calculus/PolynomialQuotientRemainder/)

- von zur Gathen & Gerhard, "Modern Computer Algebra" (3rd ed.), Ch. 2 (division with remainder over a field).
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), Ch. 2.
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_algebraicnumber.c`](https://github.com/stblake/mathilda/blob/main/tests/test_algebraicnumber.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_extension_auto_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extension_auto_builtins.c)
- Tests: [`tests/test_extension_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extension_options.c)

## Notes & additional examples

### Notes

`PolynomialQuotient[p, q, x]` performs long division of `p` by `q` in the
variable `x` and returns only the quotient, discarding the remainder. So
`(x^2 + 1) / x` yields `x` (dropping the `1` remainder) and `x^2 - 1` divides
exactly by `x - 1` to give `1 + x`. Pair it with `PolynomialRemainder` to
recover the full relation `p = q*quotient + remainder`. The `Extension -> alpha`
option divides over `Q(alpha)`; the default `None`/`Automatic` divides over
the rationals.
