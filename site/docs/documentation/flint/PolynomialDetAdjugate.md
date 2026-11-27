# FLINT`PolynomialDetAdjugate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialDetAdjugate\[m, x, opts\] gives {det, adj} for the square polynomial matrix m over K\[x\]: its determinant and its adjugate, with adj . m == det IdentityMatrix. K and the field opts as for FLINT\`PolynomialHermiteForm, and "Products" -\> {gens, table} as there (m replaced by the products of its rows with gens). Computed via FLINT gr\_mat. Returns unevaluated if out of scope.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= FLINT`PolynomialDetAdjugate[{{x^2 + 1, x}, {x, 1 + x}}, x]
Out[1]= {1 + x + x^3, {{1 + x, -x}, {-x, 1 + x^2}}}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
