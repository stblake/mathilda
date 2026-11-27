# FLINT`PolynomialWeakPopovForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialWeakPopovForm\[m, x, shifts, opts\] reduces the rows of the polynomial matrix m over K\[x\] (same module) until their leading columns are distinct: the leading column of a row maximises k deg(e\_j) + shifts\[\[j\]\], k given by "DegreeScale" -\> k (default 1), and two rows with the same leading column are reduced by cancelling the leading term of the one of greater key against x^s times the other. K and the field opts as for FLINT\`PolynomialHermiteForm. Computed via FLINT gr\_poly. Returns unevaluated if out of scope.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= FLINT`PolynomialWeakPopovForm[{{x, 1}, {1, x}}, x, {0, 5}, "DegreeScale" -> 2]
Out[1]= {{x, 1}, {1 - x^2, 0}}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
