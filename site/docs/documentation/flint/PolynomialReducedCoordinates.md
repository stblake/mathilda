# FLINT`PolynomialReducedCoordinates

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialReducedCoordinates\[R, shifts, V, x, opts\] gives the coordinates over K\[x\] of the rows of V on the rows of the square polynomial matrix R, R reduced at infinity for the column shifts (the leading coefficient vectors of its rows, at the greatest deg + shift, independent over K), by division at infinity. K and the field opts as for FLINT\`PolynomialHermiteForm. Returns unevaluated if R is not reduced or a row of V is not in its row module.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= FLINT`PolynomialReducedCoordinates[{{x, 1}, {0, x}}, {0, 0}, {{x^2, 2 x}}, x]
Out[1]= {{x, 1}}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
