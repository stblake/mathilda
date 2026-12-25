# FLINT`PolynomialLinearSolve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialLinearSolve\[a, b, x, opts\] gives {X, d} with a . X == d b, X a polynomial matrix and d a nonzero polynomial, for the square nonsingular polynomial matrix a over K\[x\], K = Q or GF(p) (Modulus -\> p), by fraction-free solving. Returns unevaluated if a is singular or out of scope.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= FLINT`PolynomialLinearSolve[{{x, 1}, {1, x}}, {{1}, {0}}, x]
Out[1]= {{{x}, {-1}}, -1 + x^2}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
