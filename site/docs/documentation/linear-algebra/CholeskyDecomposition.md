# CholeskyDecomposition

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CholeskyDecomposition[m]`**

gives the Cholesky decomposition of a Hermitian (or real symmetric) positive-definite matrix m: the upper-triangular c with ConjugateTranspose\[c\] . c == m.

<details>
<summary>Notes</summary>

Exact and symbolic m give an exact answer built with Sqrt and Conjugate; machine numbers (List, packed array or NDArray) use LAPACK potrf; arbitrary-precision numbers keep their precision. Messages: ::matsq (not a non-empty square matrix), ::herm (not Hermitian or real symmetric), ::npdef (exact, not positive definite), ::posdef (inexact, not sufficiently positive definite). Option: TargetStructure (any value gives a dense List).

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= CholeskyDecomposition[{{4, 2, 1}, {2, 3, 0}, {1, 0, 5}}]
Out[1]= {{2, 1, 1/2}, {0, Sqrt[2], -1/(2 Sqrt[2])}, {0, 0, 1/2 Sqrt[37/2]}}

In[2]:= CholeskyDecomposition[{{a, b}, {b, c}}]
Out[2]= {{Sqrt[a], b/Sqrt[a]}, {0, Sqrt[c - (b Conjugate[b/Sqrt[a]])/Sqrt[a]]}}
```

### Applications (7)

The upper-triangular factor of a positive-definite matrix

```mathematica
In[3]:= a = {{4, 2, 2}, {2, 5, 3}, {2, 3, 6}}; c = CholeskyDecomposition[a]
Out[3]= {{2, 1, 1}, {0, 2, 1}, {0, 0, 2}}
```

The factorization identity

```mathematica
In[4]:= ConjugateTranspose[c] . c == a
Out[4]= True
```

A Hermitian matrix: exact radicals with complex entries

```mathematica
In[5]:= CholeskyDecomposition[{{2, I}, {-I, 3}}]
Out[5]= {{Sqrt[2], I/Sqrt[2]}, {0, Sqrt[5/2]}}
```

Machine input runs LAPACK dpotrf

```mathematica
In[6]:= cn = CholeskyDecomposition[N[a]]; Norm[ConjugateTranspose[cn] . cn - a] < 10^-12
Out[6]= True
```

Entries below the diagonal are exact zeros

```mathematica
In[7]:= UpperTriangularMatrixQ[cn]
Out[7]= True
```

Arbitrary precision keeps the input precision

```mathematica
In[8]:= CholeskyDecomposition[N[a, 30]][[1, 1]]
Out[8]= 2.00000000000000000000000000000
```

An indefinite matrix stays unevaluated

```mathematica
In[9]:= CholeskyDecomposition[{{1, 2}, {2, 1}}]
Out[9]= CholeskyDecomposition[{{1, 2}, {2, 1}}]
```

## Options & behaviour

- An exact entry beside an arbitrary-precision one is a number at the matrix precision (contagion): `CholeskyDecomposition[{{4, 0}, {0, 9.`20}}]` has the pivot `2.`20`, not the exact `2`.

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

**Algorithm.** `builtin_choleskydecomposition` checks the options (`chol_check_options`: only `TargetStructure`) and the order (`chol_order`, `::matsq`). It then dispatches on the precision class from `la_prec_class`. A machine matrix goes to `chol_machine`, which runs `chol_is_hermitian` and then LAPACK `dpotrf` / `zpotrf` on the upper triangle. Without LAPACK, the in-house column Cholesky `chol_fallback` is used. MPFR and exact or symbolic matrices go to `chol_generic`, which checks symmetry (`chol_generic_hermitian`) and builds the upper factor entry by entry with the classical recurrence `c[i][i] = Sqrt[m[i][i] - Σ c[k][i] Conjugate[c[k][i]]]`, `c[i][j] = (m[i][j] - Σ Conjugate[c[k][i]] c[k][j]) / c[i][i]`. `chol_pivot_bad` rejects a numeric pivot that is not positive. `chol_report` emits `::herm`, `::npdef` (exact) or `::posdef` (inexact). A symbolic matrix whose numeric pivot is not positive is left unevaluated without a message.

**Data structures.** The machine kernel works on a column-major `double` buffer (interleaved for complex) and returns a packed float64/complex matrix whose entries below the diagonal are exact zero bits. The generic path fills an `Expr*` matrix. `la_cholesky_machine` and `ndla_choleskydecomposition` expose the one machine helper to the packed/`NDArray` surfaces and to `Compile[]`.

**Complexity / limits.** `n^3/3` flops at machine precision. The exact and symbolic recurrence is `O(n^3)` expression operations, and nested radicals grow quickly with `n`. Only Hermitian (real symmetric) positive-definite input succeeds. There is no pivoted or semidefinite variant.

- `Protected` (the reference also sets `ReadProtected`; Mathilda never does).
- Every precision class:
  - **exact and symbolic** entries give an exact answer built with `Sqrt` and
    `Conjugate`, in the reference's form:
    `c[[i, i]] = Sqrt[m[[i, i]] - Sum c[[k, i]] Conjugate[c[[k, i]]]]` and
    `c[[i, j]] = (m[[i, j]] - Sum Conjugate[c[[k, i]]] c[[k, j]]) / c[[i, i]]`;
  - **machine** reals and complexes (a `List`, a packed array or an `NDArray`)
    use LAPACK `dpotrf` / `zpotrf` on the upper triangle (an in-house column
    Cholesky when LAPACK is absent), and answer a packed matrix with exact-zero
    bits below the diagonal. A complex factor is a packed complex array too, as
    the reference returns it (every machine linear-algebra result goes through
    `na_finish`, which boxed complex results into `Complex[...]` nodes until
    v0.6221);
  - **arbitrary precision** keeps the input precision, with exact `0` below the
    diagonal, as the reference does.
- Hermitian test: exact/symbolic `m` must equal `ConjugateTranspose[m]`, or equal
  `Transpose[m]` with no explicit complex entry (so `{{a, b}, {b, c}}` is
  accepted and `{{2, I}, {I, 2}}` is not); inexact `m` passes a relative
  `1e-12` test.
- Messages (reference text): `::matsq` (not a non-empty square matrix),
  `::herm` (not Hermitian or real symmetric), `::npdef` (exact, not positive
  definite), `::posdef` (inexact, not sufficiently positive definite),
  `::optx` (an option other than `TargetStructure`). A symbolic matrix with a
  non-positive numeric pivot, a vector and an atom are left unevaluated
  silently, as in the reference.
- Option `TargetStructure -> Automatic | "Dense" | "Structured"`: all give a
  dense `List`.
- `SparseArray` input is densified by the transparency gate (answer: a `List`,
  as in the reference).
- **Compile**: lowers for `_Real` and `_Complex` rank-2 operands (an `ND_FNS`
  row calling the same machine kernel, so `List`, packed, `NDArray` and
  `Compile[]` agree bit for bit); a non-positive-definite operand degrades to
  the interpreter, which reports it once.

**Attributes:** `Protected`.

## References

**See also:** [Sqrt](../../arithmetic/Sqrt/), [Conjugate](../../arithmetic/Conjugate/), [List](../../other-advanced/List/), [NDArray](../../linear-algebra/NDArray/), [SparseArray](../../data-structures/SparseArray/)

- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed. (SIAM, 2002), ch. 10.
- Source: [`src/linalg/cholesky.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/cholesky.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_cholesky.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cholesky.c)
- Tests: [`tests/test_sparse_la_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_la_solve.c)

## Notes & additional examples

### Notes

- The result is the upper-triangular `c` with `ConjugateTranspose[c] . c == m`. The input must be Hermitian (or real symmetric) and positive definite.
- An indefinite or non-Hermitian matrix stays unevaluated (with `::npdef`, `::posdef` or `::herm`). A non-square one gives `::matsq`.
- Machine input uses LAPACK `potrf`, and entries below the diagonal are exact zeros. MPFR input keeps its precision, and exact input gives radicals.
- The machine path is shared by List, packed, `NDArray` and `Compile[]`. Attributes: `Protected`. See also: `LUDecomposition`, `PositiveDefiniteMatrixQ`.
