# FLINT`PolynomialStructureConstants

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialStructureConstants\[R, Winv, gl, L, x, opts\] gives the structure constants T of the basis w\_i = Sum\_j R\[\[i, j\]\] y^(j-1) / L of the curve Sum\_j gl\[\[j\]\] y^(j-1) = 0 (gl\[\[-1\]\] a nonzero constant), with Winv\[\[a\]\] the polynomial coordinates of y^(a-1) on the basis: w\_i w\_j = Sum\_k T\[\[i, j, k\]\] w\_k, the T polynomials in x. K and the field opts as for FLINT\`PolynomialHermiteForm. Computed via FLINT gr\_poly. Returns unevaluated if out of scope or not integral.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= FLINT`PolynomialStructureConstants[{{1, 0}, {0, 1}}, {{1, 0}, {0, 1}}, {-x^3 - 1, 0, 1}, 1, x]
Out[1]= {{{1, 0}, {0, 1}}, {{0, 1}, {1 + x^3, 0}}}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
