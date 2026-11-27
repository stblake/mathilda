# FLINT`PolynomialHermiteForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialHermiteForm\[m, x, opts\] gives the Hermite normal form of the module over K\[x\] spanned by the rows of the polynomial matrix m: upper triangular, monic pivots, entries above each pivot of lower degree, zero rows dropped (the module must have full column rank). K is Q, GF(p) with Modulus -\> p, or Q\[t\]/(mu) with Extension -\> {t, mu}; "DeterminantMultiple" -\> D (a multiple of the determinant of the module) reduces entries modulo D during the elimination; "Products" -\> {gens, table} takes the module spanned by the products of the rows with gens in the algebra with basis w\_0..w\_(m-1) and w\_i w\_j = f w\_k (table\[\[i+1, j+1\]\] = {k, f}); "Denominator" -\> den gives {H, den'} for the module m/den in lowest terms (factors of den, over the prime field, dividing every entry removed). Computed via FLINT gr\_poly. Returns unevaluated if out of scope.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= FLINT`PolynomialHermiteForm[{{x^2 + 1, x}, {x, 1 + x}}, x]
Out[1]= {{1, -x^2}, {0, 1 + x + x^3}}

In[2]:= FLINT`PolynomialHermiteForm[{{x (x - 1), 0}, {0, x (x + 1)}}, x, "Denominator" -> x^2]
Out[2]= {{{-1 + x, 0}, {0, 1 + x}}, x}

In[3]:= FLINT`PolynomialHermiteForm[{{x^2 - a, x + 1/a}, {x, a x}}, x, "Parameters" -> {a}]
Out[3]= {{1, -1/a^2 - x/a + x^2}, {0, ((-1 - a^3) x)/a^2 - x^2/a + x^3}}
```

### Options (1)

```mathematica
In[4]:= FLINT`PolynomialHermiteForm[{{x^2 + t, t x}, {x, 1 + t}}, x, Extension -> {t, t^2 - 2}]
Out[4]= {{1, -1/2 t x}, {0, 2 + t + x^2}}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
