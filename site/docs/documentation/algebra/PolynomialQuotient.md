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

## Examples (15)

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

### Applications (9)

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

Over the rationals the quotient has fractions

```mathematica
In[11]:= PolynomialQuotient[x^3 + 2 x + 1, 2 x + 1, x]
Out[11]= 9/8 - 1/4 x + 1/2 x^2
```

The same division over the integers modulo 5

```mathematica
In[12]:= PolynomialQuotient[x^3 + 2 x + 1, 2 x + 1, x, Modulus -> 5]
Out[12]= 3 + x + 3 x^2
```

Check: divisor times quotient plus the remainder 3

```mathematica
In[13]:= PolynomialMod[(2 x + 1) (3 + x + 3 x^2) + 3, 5]
Out[13]= 1 + 2 x + x^3
```

A composite modulus works when the leading coefficient, here 3, is invertible

```mathematica
In[14]:= PolynomialQuotient[x^3 + 2 x + 1, 3 x + 1, x, Modulus -> 4]
Out[14]= 1 + 3 x + 3 x^2
```

2 has no inverse modulo 4, so the call stays unevaluated

```mathematica
In[15]:= PolynomialQuotient[x^2 + 1, 2 x + 1, x, Modulus -> 4]
Out[15]= PolynomialQuotient[1 + x^2, 1 + 2 x, x, Modulus -> 4]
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

**Options.** `Modulus -> m` is read by `poly_modulus_option` and handled by `poly_divrem_modulus`: a word-size prime goes to FLINT's `nmod_poly` division (`flint_nmod_poly_divrem`); any other `m >= 2`, including one beyond 64 bits, goes to `poly_divrem_mod_classical`, which reduces both polynomials modulo `m`, requires the leading coefficient of the divisor to be coprime to `m`, divides, and reduces the result with `PolynomialMod`. Without options a dense univariate division over the rationals is done by `poly_dense_q_divrem`, and a dividend that is a rational function in `x` by `polydiv_rational_dividend`. A non-polynomial argument gives `PolynomialQuotient::poly`.

- `Protected`.
- Default path uses polynomial long division over the field of rational functions in the coefficients.
- Option `Extension -> alpha` (default `None`) lifts $p, q$ into $\mathbb{Q}(\alpha)[x]$ and runs the Q($\alpha$)-aware long division (`qaupoly_divrem`). Recognised forms for $\alpha$: `Sqrt[c]`, `c^(1/n)`, and `I`. `Extension -> None` and `Extension -> Automatic` are accepted and currently behave as the default. The extension path requires univariate input (a single live polynomial variable other than the alpha generator); multivariate inputs fall through to the standard path.
- Threading Extension here keeps the polynomial arithmetic in the Q($\alpha$)[x] substrate and avoids the multivariate Q[$\alpha$, x] subresultant-PRS path that is exponentially slow on Sqrt[$\alpha$]-laden coefficients.
- **Algebraic-number coefficients over a rational leading coefficient.** When the divisor's leading coefficient is rational and every coefficient is a constant algebraic number (rationals, radicals, `I`, `Root` objects, also inside denominators -- no free parameter), each division step only combines like terms. Whether a coefficient is zero is decided exactly, in the number field the coefficients' atoms generate. The coefficients are no longer put over a common denominator with `Together` / `Cancel`: that cannot reduce a `Root` object by its minimal polynomial, and it multiplied the denominators out at every step. The answer keeps the input's form of each coefficient. The same applies to `PolynomialRemainder` and `PolynomialQuotientRemainder`. A degree-12 dividend with coefficients rational in `Root[-1 - 4 #1 + #1^3 &, 1]`, over a monic degree-6 divisor, took over 20 s and now takes about 20 ms. A free parameter keeps the `Together` / `Cancel` step.

**Attributes:** `Protected`.

## References

**See also:** [PolynomialRemainder](../../algebra/PolynomialRemainder/), [PolynomialQuotientRemainder](../../calculus/PolynomialQuotientRemainder/), [Protected](../../expression-information/Protected/), [None](../../expression-information/None/), [I](../../mathematical-constants/I/), [Root](../../solutions-of-equations/Root/), [Together](../../algebra/Together/), [Cancel](../../algebra/Cancel/)

- von zur Gathen & Gerhard, "Modern Computer Algebra" (3rd ed.), Ch. 2 (division with remainder over a field).
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), Ch. 2.
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_algebraicnumber.c`](https://github.com/stblake/mathilda/blob/main/tests/test_algebraicnumber.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_extension_auto_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extension_auto_builtins.c)

## Notes & additional examples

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
