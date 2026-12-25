# FLINT`PolynomialPrincipalRow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialPrincipalRow\[m, x, shifts, den, opts\] decides, for the square upper triangular m over K\[x\] (K = Q, or Q(theta) by Extension -\> {t, mu}), whether its row module has a nonzero v with deg v\_j + shifts\[\[j\]\] \<= deg den: None when a reduction modulo one prime of K proves there is none, {i, v} with v row i of FLINT\`PolynomialWeakPopovForm\[m, x, shifts\] (the first such row, reconstructed alone by the certified multi-modular kernel), unevaluated when neither applies.

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= FLINT`PolynomialPrincipalRow[{{x, 1}, {0, x}}, x, {0, 0}, x]
Out[1]= {1, {x, 1}}

In[2]:= FLINT`PolynomialPrincipalRow[{{x^2, 1}, {0, x^2}}, x, {0, 0}, x]
Out[2]= None
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
