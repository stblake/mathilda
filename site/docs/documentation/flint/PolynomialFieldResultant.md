# FLINT`PolynomialFieldResultant

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialFieldResultant\[a, b, x, opts\] gives the resultant of a and b in K\[x\], an element of K. K and opts as for FLINT\`PolynomialQuotientRemainder (Q, GF(p) with Modulus -\> p, Q\[t\]/(mu) with Extension -\> {t, mu}). 0 when a or b is 0. Computed via FLINT gr\_poly\_resultant. Returns unevaluated if out of scope.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Options (1)

```mathematica
In[1]:= FLINT`PolynomialFieldResultant[2 x + t, x^2 - t, x, Extension -> {t, t^2 - 2}]
Out[1]= 2 - 4 t
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
