# FLINT`PolynomialQuotientRemainder

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialQuotientRemainder\[a, b, x, opts\] gives {q, r} with a == q b + r and deg r \< deg b, over K\[x\]: K is Q, GF(p) with Modulus -\> p, or Q\[t\]/(mu) with Extension -\> {t, mu} (coefficients polynomials in t, reduced modulo mu). Computed via FLINT gr\_poly. Returns unevaluated if out of scope.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Options (1)

```mathematica
In[1]:= FLINT`PolynomialQuotientRemainder[t^2 x, 1, x, Extension -> {t, t^2 - 2}]
Out[1]= {2 x, 0}
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
