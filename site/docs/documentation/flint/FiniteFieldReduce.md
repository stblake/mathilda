# FLINT`FiniteFieldReduce

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`FiniteFieldReduce\[e, Modulus -\> p\] gives the polynomial expression e over GF(p): expanded, every coefficient in {0, ..., p-1} (rational coefficients map through the inverse of their denominators). With Extension -\> {t, mu} it also reduces modulo mu(t), giving the canonical form over GF(p)\[t\]/(mu) (t-degree \< deg mu). Every other symbol is a variable. Every leaf is mapped into GF(p) and products and powers are reduced (modulo mu too) as they are formed; "Direct" -\> False expands over Q first and reduces once (the same result). Returns unevaluated if e is not a polynomial over Q in symbols, a denominator is divisible by p, p is not a word-size prime, or mu is not a polynomial in t of positive degree.

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Options (2)

```mathematica
In[1]:= FLINT`FiniteFieldReduce[3/2 x^2 - 7 y + 1/3, Modulus -> 7]
Out[1]= 5 + 5 x^2

In[2]:= FLINT`FiniteFieldReduce[x + t^3, Modulus -> 5, Extension -> {t, 2 t^2 + 1}]
Out[2]= 2 t + x
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_ffreduce.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_ffreduce.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)
