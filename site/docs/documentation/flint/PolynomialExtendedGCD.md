# FLINT`PolynomialExtendedGCD

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialExtendedGCD\[a, b, x, opts\] gives {g, {s, t}} with g the monic greatest common divisor of a and b over K\[x\] and s a + t b == g. K and opts as for FLINT\`PolynomialQuotientRemainder. Computed via FLINT gr\_poly. Returns unevaluated if out of scope.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Options (1)

```mathematica
In[1]:= FLINT`PolynomialExtendedGCD[x^2 - 2, x - t, x, Extension -> {t, t^2 - 2}]
Out[1]= {-t + x, {0, 1}}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
