# PolynomialLCM

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolynomialLCM[poly1, poly2, ...]`**

gives the least common multiple of the polynomials.

<details>
<summary>Notes</summary>

Option Extension -\> alpha computes the LCM over Q(alpha) via lcm(a, b) = a\*b / PolynomialGCD\[a, b, Extension -\> alpha\]. Default Extension -\> None computes over the rationals. Modulus -\> p (p prime) computes the LCM over GF(p).

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= PolynomialLCM[(1+x)^2(2+x)(4+x), (1+x)(2+x)(3+x)]
Out[1]= (1 + x)^2 (2 + x) (3 + x) (4 + x)

In[2]:= PolynomialLCM[x^4-4, x^4+4 x^2+4]
Out[2]= (-2 + x^2) (4 + 4 x^2 + x^4)
```

### Options (1)

```mathematica
In[3]:= PolynomialLCM[x - Sqrt[2], x + Sqrt[2], Extension -> Sqrt[2]]
Out[3]= -2 + x^2
```

### Applications (3)

```mathematica
In[4]:= PolynomialLCM[x^2 - 1, x^2 + 2 x + 1]
Out[4]= (-1 + x) (1 + 2 x + x^2)

In[5]:= PolynomialLCM[x^6 - 1, x^4 - 1]
Out[5]= (1 + x^2) (-1 + x^6)

In[6]:= PolynomialLCM[x^2 - 2, x^2 - Sqrt[2], Extension -> Sqrt[2]]
Out[6]= 2 Sqrt[2] - 2 x^2 - Sqrt[2] x^2 + x^4
```

## Implementation notes

**Algorithm.** `builtin_polynomiallcm` mirrors `PolynomialGCD`: it strips an optional
`Extension -> α`/`Automatic` (routing to `polynomiallcm_with_extension` /
`qa_polynomiallcm_with_tower*` over `Q(α)`), force-rationalises and re-numericalises inexact
coefficients, and otherwise pre-decomposes each input with `decompose_to_bp` to handle numeric
content and shared non-numeric factors. The polynomial parts are combined pairwise via the
identity `lcm(a, b) = a·b / gcd(a, b)`, where the GCD comes from `poly_gcd_internal` (the
recursive multivariate subresultant PRS — see `PolynomialGCD`) and the exact division is done
by `exact_poly_div`/`Cancel`. Multiple arguments fold left-to-right, accumulating the running
LCM. When the exact quotient by the GCD can't be certified the code falls back to the plain
product `a·b`.

**Data structures.** `Expr` trees throughout; `BPList` for the base/power decomposition;
`QAUPoly`/`QATower` on the algebraic-extension path.

- `Protected`, `Listable`.
- Handles univariate and multivariate polynomials.
- **FLINT engine** (v0.6077), same context as `PolynomialGCD`. The shape is the classical fold's: L ← (L/g) aᵢ or L (aᵢ/g), whichever quotient has fewer terms (g including the rational content), kept as a product (`PolynomialLCM[2x + 2, 4x - 4]` is `(1 + x)(-4 + 4x)`). The running LCM is held as its shown factors and gcd(L, aᵢ) is taken factor by factor, so each gcd is the size of one argument rather than of the growing product.
- An argument `0` gives `0`.
- **Coefficients rational in a parameter** (v0.6101): when every other path declines and an argument has a symbolic denominator (`b/a + x^3`), the LCM is LCM(numerators)/GCD(denominators) after `Together` -- `PolynomialLCM[1, b/a + x^3]` is `b + a x^3`, `PolynomialLCM[x^2/a - 1/a, x/b - 1/b]` is `x^2 - 1`. Such calls stayed unevaluated before. A fractional power of a non-numeric base, or another opaque kernel, in a coefficient (v0.6106) is an indeterminate of its own, as in `PolynomialGCD` and `Factor`: each kernel is mapped to a fresh symbol, the LCM taken, and the kernel mapped back -- `PolynomialLCM[-3 + 2 Sqrt[c] w, w]` is `w (-3 + 2 Sqrt[c] w)`. `collect_variables` read `Sqrt[c]` as the variable `c`, and the call stayed unevaluated.
- **`Modulus -> p`** (p prime): the LCM over GF(p), each factor reduced to its residues. Before v0.6077 the option was multiplied into the answer as a factor.
- Treats algebraic numbers (like `I`) as independent variables or constants seamlessly during complex arithmetic evaluations.
- Preserves explicit factored forms where possible.
- **Option `Extension -> alpha`** computes the LCM over `Q(alpha)` via `lcm(a, b) = a*b / PolynomialGCD[a, b, Extension -> alpha]`, returning the monic, expanded form. Same scope and fallback as `PolynomialGCD`'s extension option.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [PolynomialGCD](../../algebra/PolynomialGCD/), [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [Together](../../algebra/Together/), [Factor](../../algebra/Factor/), [I](../../mathematical-constants/I/)

- G. E. Collins, "Subresultants and Reduced Polynomial Remainder Sequences", JACM 14(1), 1967.
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_div.c`](https://github.com/stblake/mathilda/blob/main/tests/test_div.c)
- Tests: [`tests/test_extension_auto_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extension_auto_builtins.c)
- Tests: [`tests/test_extension_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extension_options.c)

## Notes & additional examples

### Notes

`PolynomialLCM` returns the least common multiple of its polynomial arguments,
computed as `a b / gcd(a, b)`. For `x^2 - 1 = (x-1)(x+1)` and
`(x+1)^2` the shared factor `x+1` appears only once in the LCM, so the result
factors as `(x-1)(x+1)^2`. For `x^6-1` and `x^4-1` the common part is
`x^2-1`, leaving `(x^6-1)(x^2+1)`. The `Extension -> alpha` option computes
the LCM over `Q(alpha)`; with `alpha = Sqrt[2]` the inputs `x^2-2` and
`x^2-Sqrt[2]` are coprime there, so the LCM is their full product
`(x^2-2)(x^2-Sqrt[2])`.
