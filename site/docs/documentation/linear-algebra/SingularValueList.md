# SingularValueList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SingularValueList[m]`**

gives the nonzero singular values of the matrix m, in decreasing order.

**`SingularValueList[m, k]`**

gives the k largest singular values (k \< 0: the |k| smallest), zeros included; also {k}, {i, j}, {i, j, s} and UpTo\[k\].

**`SingularValueList[{m, a}]`**

gives the generalized singular values of m with respect to a (machine-precision matrices only).

<details>
<summary>Notes</summary>

Options: Tolerance (a value s is dropped when s \< tol \* s\_max; Automatic: max(rows, cols) \* $MachineEpsilon for machine numbers, exact zeros for exact input), Method (Automatic | "Arnoldi"), Cubics, Quartics (for exact input).  Machine numbers use LAPACK gesdd without vectors; arbitrary precision Householder bidiagonalisation and bidiagonal QR (complex: one-sided Jacobi) at the input precision; exact and symbolic input the Sqrt of the eigenvalues of the smaller Gram matrix.  An all-zero matrix keeps its zeros.  Messages: ::matrix, ::take, ::seqs, ::tol, ::emeth, ::gfargs.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= SingularValueList[{{1, 2}, {3, 4}}]
Out[1]= {Sqrt[15 + Sqrt[221]], Sqrt[15 - Sqrt[221]]}

In[2]:= SingularValueList[{{1, 2}, {2, 4}}, 2]
Out[2]= {5, 0}
```

### Options (1)

```mathematica
In[3]:= SingularValueList[{{1., 0.}, {0., 1.*^-3}}, Tolerance -> 0.01]
Out[3]= {1.0}
```

### Applications (7)

Singular values in decreasing order

```mathematica
In[4]:= SingularValueList[{{3, 0}, {0, 4}}]
Out[4]= {4, 3}
```

Exact input: square roots of the Gram-matrix eigenvalues

```mathematica
In[5]:= SingularValueList[{{1, 1}, {0, 1}}]
Out[5]= {Sqrt[1/2 (3 + Sqrt[5])], Sqrt[1/2 (3 - Sqrt[5])]}
```

Machine input: a values-only LAPACK SVD

```mathematica
In[6]:= SingularValueList[N[{{1, 1}, {0, 1}}]]
Out[6]= {1.61803, 0.618034}
```

A rank-one matrix: zero singular values are dropped

```mathematica
In[7]:= SingularValueList[{{1, 2}, {2, 4}}]
Out[7]= {5}
```

An explicit count includes the zeros

```mathematica
In[8]:= SingularValueList[{{1, 2}, {2, 4}}, 2]
Out[8]= {5, 0}
```

A rectangular matrix has min(rows, cols) values

```mathematica
In[9]:= SingularValueList[{{1, 2, 3}, {4, 5, 6}}]
Out[9]= {Sqrt[1/2 (91 + Sqrt[8065])], Sqrt[1/2 (91 - Sqrt[8065])]}
```

A numerically zero value falls below the default tolerance

```mathematica
In[10]:= Length[SingularValueList[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]]]
Out[10]= 2
```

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

**Algorithm.** `builtin_singularvaluelist` → `svl_run` parses the call with `svl_parse`. That covers the matrix (or a pair `{m, a}` for the generalised problem), an optional sequence spec (`k`, `-k`, `{k}`, `{i, j}`, `{i, j, s}`, `UpTo[k]`, handled by `svl_parse_seq`), and the options `Tolerance`, `Method`, `Cubics` and `Quartics`. The precision class picks the kernel. At machine precision, `svl_machine_values` calls LAPACK `gesdd` with `jobz = 'N'`, which gives values only and never forms `U` or `V`. Above 53 bits, `svd_mpfr_values` uses Householder bidiagonalisation plus bidiagonal QR for a real matrix and one-sided Jacobi for a complex one. For exact or symbolic input, `svl_exact` takes `Sqrt` of the `Eigenvalues` of the smaller Gram matrix (`ConjugateTranspose[m] . m` or `m . ConjugateTranspose[m]`), applies `Together` to each radical eigenvalue and sorts in decreasing order. Without a spec, `svl_nonzero` drops values below `tol * s_max`. The default `tol` is `max(rows, cols) ε` for a machine matrix and `0` for an exact one. An all-zero matrix keeps its zeros. With a spec, `svl_select` chooses from all `min(rows, cols)` values, zeros included. Asking for more than exist gives `::take`. The generalised pair (`svl_generalized`) is machine-only.

**Data structures.** A `SvlArgs` record holds the parsed call. The machine values are one `double` array of length `min(rows, cols)`, and the result is a packed vector. `la_singularvaluelist_machine` is the one helper behind List, packed, `NDArray` and `Compile[]`.

**Complexity / limits.** `O(mn·min(m, n))` for the values-only SVD. The exact path needs the eigenvalues of an `n × n` Gram matrix in closed form, so it is practical only for small `n`. Above degree 4 it gives `Root` objects unless `Cubics`/`Quartics` are set.

- `Protected`. Options `Tolerance -> Automatic`, `Method -> Automatic`
  (`"Arnoldi"` accepted; dense input runs the direct method), `Cubics`,
  `Quartics` (passed to `Eigenvalues` for exact input).
- Tolerance (reference semantics): a value `s` is dropped when
  `s < tol * s_max`. `Automatic` is `max(rows, cols) * $MachineEpsilon` for
  machine input, about `8 max(rows, cols) 2^-bits` at arbitrary precision, and
  exact zeros only for exact input. An all-zero matrix keeps its zeros
  (`{0, 0}`), as the reference does. With an explicit `k` every value is a
  candidate (`SingularValueList[{{1, 2}, {2, 4}}, 2]` is `{5, 0}`).
- Precision classes:
  - **machine** (List, packed, `NDArray`): LAPACK `gesdd` with `jobz = 'N'` —
    values only, no `U` or `V`; a packed real vector;
  - **arbitrary precision** (`svd_mpfr_values` in `svdecomp_mpfr.c`): a real
    matrix is reduced to upper bidiagonal form by Householder reflectors from
    both sides (fused `arb_approx_dot` inner products, rows / columns split
    over threads), and the bidiagonal's singular values come from the
    implicit-shift Golub-Kahan QR iteration.  The work runs at the input
    precision plus 32 guard bits; when the surviving values spread over more
    than 16 bits (sigma_max / sigma_min) the pass is repeated once with the
    spread added, so each value -- the smallest included -- carries the input
    precision in relative terms (the 1.2e-42 smallest value of the 50 x 50
    equispaced Vandermonde matrix at 100 digits: all 100).  A complex matrix
    (or a build without FLINT) uses one-sided Jacobi with `V` not accumulated;
  - **exact / symbolic**: `Sqrt` of the `Eigenvalues` of the smaller Gram
    matrix (`ConjugateTranspose[m] . m` or `m . ConjugateTranspose[m]`), each
    eigenvalue passed through `Together` when numeric, sorted decreasing.
- Generalized: LAPACK `ggsvd3` without vectors; the finite values
  `alpha / beta`, decreasing. Exact or MPFR pairs give `::gfargs`, as in the
  reference.
- Messages: `::matrix`, `::take` ("Cannot take singular values 1 through 3 out
  of the total of 2 singular values."), `::seqs`, `::tol`, `::emeth`,
  `::gfargs`, `::optx`.
- **Compile**: lowers for `_Real` and `_Complex` rank-2 operands (an `ND_FNS`
  row with the new `real_result` flag — a complex matrix's singular values are
  real), calling the interpreter's own `gesdd('N')` kernel, so all surfaces agree
  bit for bit. The option and `k` forms are not lowered.

**Attributes:** `Protected`.

## References

**See also:** [SparseArray](../../data-structures/SparseArray/), [Eigensystem](../../linear-algebra/Eigensystem/), [Cubics](../../solutions-of-equations/Cubics/), [Quartics](../../solutions-of-equations/Quartics/), [Eigenvalues](../../linear-algebra/Eigenvalues/), [NDArray](../../linear-algebra/NDArray/), [Sqrt](../../arithmetic/Sqrt/), [Together](../../algebra/Together/)

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins, 2013), §8.6.
- Source: [`src/linalg/singularvaluelist.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/singularvaluelist.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_singularvaluelist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_singularvaluelist.c)
- Tests: [`tests/test_sparse_la_eigen.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_la_eigen.c)

## Notes & additional examples

### Notes

- Without a count, only the nonzero singular values are returned, in decreasing order. Values below `max(rows, cols) $MachineEpsilon` times the largest are treated as zero for machine input.
- With a count (`k`, `-k`, `UpTo[k]`, `{i, j}`), every one of the `min(rows, cols)` values is a candidate, zeros included.
- Machine input uses a values-only LAPACK SVD. Exact input takes square roots of the eigenvalues of the smaller Gram matrix.
- `Tolerance -> t` changes the cut-off. Machine input compiles in `Compile[]`. Attributes: `Protected`.
