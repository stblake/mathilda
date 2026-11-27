# IdentityMatrix

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IdentityMatrix[n]`**

gives the n x n identity matrix.

**`IdentityMatrix[{m, n}]`**

gives the m x n identity matrix.

**`IdentityMatrix[n, SparseArray]`**

or IdentityMatrix\[{m, n}, SparseArray\] gives it as a SparseArray.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= IdentityMatrix[3]
Out[1]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}

In[2]:= IdentityMatrix[{2, 3}]
Out[2]= {{1, 0, 0}, {0, 1, 0}}
```

### Applications (3)

```mathematica
In[3]:= IdentityMatrix[3]
Out[3]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}

In[4]:= IdentityMatrix[{2, 3}]
Out[4]= {{1, 0, 0}, {0, 1, 0}}

In[5]:= IdentityMatrix[4] . HilbertMatrix[4] == HilbertMatrix[4]
Out[5]= True
```

## Options & behaviour

- `IdentityMatrix[]` is `IdentityMatrix::argb` (between 1 and 2 arguments).

## Performance

Against other systems, from the benchmark suite (same input, results cross-checked for agreement):

| case | Mathilda | Wolfram | Python |
|---|---:|---:|---:|
| Eigenvalues 600x600 (general) | 270 s | 163 s | 79.2 s |
| SingularValueDecomposition 400x400 | 23.6 s | 45.7 s | 8.93 s |
| QRDecomposition 400x400 | 7.98 s | 18.6 s | 2.46 s |
| Inverse 600x600 | 2.38 s | 5.72 s | 2.85 s |
| LinearSolve 600x600 | 1.27 s | 2.66 s | 1.22 s |
| Det 600x600 | 1.12 s | 2.84 s | 1.17 s |

## Implementation notes

`builtin_identitymatrix` accepts either an integer `n` (square `n×n`) or a pair `{m, n}` of integers, and constructs a `List` of `List`s with `Integer` `1` on the main diagonal (`i == j`) and `0` elsewhere. Non-integer or malformed dimension specs are returned unevaluated (`expr_copy(res)`). The output is exact integer entries; no numeric or symbolic processing is involved.

- `Protected`.
- Generates exact integer outputs (`1` on main diagonal, `0` elsewhere).
- A number that is not a positive machine integer (`0`, `-1`, `2.5`, `5/2`,
  `2^70`, `1 + I`) emits `IdentityMatrix::dims` ("Dimension specification 0
  should be a positive machine integer or a pair of positive machine
  integers.") and stays unevaluated. A symbol, or a pair with a non-positive
  or non-integer entry (`{0, 3}`, `{2, -1}`), stays unevaluated silently.
- A size no machine can hold (`IdentityMatrix[{2^62 + 1, 4}]`, whose `m n` overflows) emits `General::nomem` and aborts (`$Aborted`) instead of building an undersized buffer (audit IdentityMatrix#1).

**Attributes:** `Protected`.

## References

- Source: [`src/linalg/construct.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/construct.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_blas.c`](https://github.com/stblake/mathilda/blob/main/tests/test_blas.c)
- Tests: [`tests/test_bronstein_field_fn.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_field_fn.c)
- Tests: [`tests/test_characteristicpolynomial.c`](https://github.com/stblake/mathilda/blob/main/tests/test_characteristicpolynomial.c)

## Notes & additional examples

### Notes

`IdentityMatrix[n]` gives the `n x n` identity; `IdentityMatrix[{m, n}]` gives the `m x n` rectangular identity. Use it as a seed for matrix algebra (e.g. `MatrixPower`, characteristic-matrix constructions) and as the neutral element of `Dot`.
