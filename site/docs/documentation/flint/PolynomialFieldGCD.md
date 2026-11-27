# FLINT`PolynomialFieldGCD

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialFieldGCD\[a, b, x, opts\] gives the monic greatest common divisor of a and b over K\[x\]. K and opts as for FLINT\`PolynomialQuotientRemainder; over Q\[t\]/(mu) the certified modular algorithm is used (no coefficient growth with the field degree). Computed via FLINT. Returns unevaluated if out of scope.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Options (1)

```mathematica
In[1]:= FLINT`PolynomialFieldGCD[x^2 - 2, x^2 - t x, x, Extension -> {t, t^2 - 2}]
Out[1]= -t + x
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
