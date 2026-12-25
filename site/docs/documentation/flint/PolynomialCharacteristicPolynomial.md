# FLINT`PolynomialCharacteristicPolynomial

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialCharacteristicPolynomial\[m, x, opts\] gives the coefficient list {c\_0, ..., c\_n} of det(T IdentityMatrix\[n\] - m) = Sum\_k c\_k T^k for the square polynomial matrix m over K\[x\], by Berkowitz's division-free algorithm. K and the field opts as for FLINT\`PolynomialHermiteForm. Returns unevaluated if out of scope.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= FLINT`PolynomialCharacteristicPolynomial[{{x, 1}, {2, x^2}}, x]
Out[1]= {-2 + x^3, -x - x^2, 1}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
