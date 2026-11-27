# Minors

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Minors[m]`**

gives the minors of order n - 1 of m, n = min(rows, cols).

**`Minors[m, k]`**

gives the k x k minors: entry (r, c) is the determinant of the rows of the r-th and the columns of the c-th k-subset, subsets in lexicographic order.  k = 0 gives {{1}}; k \< 0 or k \> n gives {}.

**`Minors[m, k, f]`**

applies f instead of Det to each k x k submatrix.

<details>
<summary>Notes</summary>

Machine matrices use one LU determinant per submatrix (packed result); exact, symbolic and arbitrary-precision matrices use Det.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Minors[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]
Out[1]= {{-3, -6, -3}, {-6, -11, -4}, {-3, -2, 2}}

In[2]:= Minors[{{a, b, c}, {d, e, f}}, 2]
Out[2]= {{-b d + a e, -c d + a f, -c e + b f}}
```

### Applications (7)

All 2×2 minors of a 3×3 matrix

```mathematica
In[3]:= m = {{1, 2, 0}, {3, 1, 4}, {0, 5, 2}}; Minors[m]
Out[3]= {{-5, 4, 8}, {5, 2, 4}, {15, 6, -18}}
```

Row and column subsets are taken in lexicographic order

```mathematica
In[4]:= Minors[{{a, b, c}, {d, e, f}, {g, h, i}}, 2][[1]]
Out[4]= {-b d + a e, -c d + a f, -c e + b f}
```

A rectangular matrix: one row subset, three column subsets

```mathematica
In[5]:= Minors[{{1, 2, 3}, {4, 5, 6}}, 2]
Out[5]= {{-3, -6, -3}}
```

The full-size minor is the determinant

```mathematica
In[6]:= Minors[m, 3]
Out[6]= {{-30}}
```

A third argument replaces Det with any function of the submatrix

```mathematica
In[7]:= Minors[m, 2, Tr]
Out[7]= {{2, 5, 6}, {6, 3, 4}, {8, 5, 3}}
```

Machine input runs one LU determinant per submatrix

```mathematica
In[8]:= Minors[N[m]]
Out[8]= {{-5.0, 4.0, 8.0}, {5.0, 2.0, 4.0}, {15.0, 6.0, -18.0}}
```

Order 0 gives {{1}}; an order past the matrix size gives {}

```mathematica
In[9]:= {Minors[m, 0], Minors[m, 4]}
Out[9]= {{{1}}, {}}
```

## Options & behaviour

### Minors: Det::luc
A machine minor whose infinity-norm rcond is below `10^6 eps` warns `Det::luc`,
as the reference's `Det` of each submatrix does.

- A BigInt `k` is out of range like `k > n`: `Minors[m, 10^30]` is `{}`.

## Algorithm

src/linalg/minors.c -- Minors and Adjugate.

```text
  Minors[m]          the (n-1) x (n-1) minors, n = min(rows, cols)
  Minors[m, k]       the k x k minors: a C(rows, k) x C(cols, k) matrix whose
                     (r, c) entry is Det of the rows in the r-th and the
                     columns in the c-th k-subset, subsets in LEXICOGRAPHIC
                     order -- the reference's convention (probed:
                     Minors[{{a,b,c},{d,e,f},{g,h,i}}][[1]] is
                     {a e - b d, a f - c d, b f - c e}).  k = 0 gives {{1}},
                     k < 0 or k > n gives {}.
  Minors[m, k, f]    f applied to each k x k submatrix instead of Det.
  Adjugate[m]        the classical adjoint: Adjugate[m] . m == Det[m] I,
                     defined for a singular m too.
```

Dispatch:

```text
  machine (List, packed, NDArray)  -> raw-double kernels (minors_machine:
      one partial-pivot LU determinant per submatrix; adjugate_machine: the
      SVD form adj(U S V^H) = det(U) det(V^H) V adj(S) U^H, stable for a
      singular matrix where Det[m] Inverse[m] is not).  These are the ONLY
      machine helpers, shared by List / packed / NDArray / Compile[].
  exact rational, nonsingular, n >= 4  -> Det[m] Inverse[m] (FLINT fmpq).
  everything else (exact, symbolic, MPFR) -> cofactors through Det, at the
      input precision.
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

**Algorithm.** `builtin_minors` → `minors_run` parses `Minors[m]` (`k = min(rows, cols) - 1`), `Minors[m, k]` or `Minors[m, k, f]`. `mn_subsets` enumerates the k-subsets of the row indices and of the column indices in lexicographic order, using a C(n, k) counter from `mn_binom`. Entry `(r, c)` of the result is `Det` (or `f`) of the submatrix built from the r-th row subset and the c-th column subset. Machine input without `f` goes to `minors_machine`, which runs one partial-pivot LU determinant (`mn_det`) per submatrix on raw doubles, real or complex. Exact, symbolic, MPFR input, or any call with `f`, goes to `minors_generic`. That function builds each submatrix with `mn_sub` and evaluates `Det[sub]` or `f[sub]`. `k = 0` gives `{{1}}`; `k < 0` or `k > min(rows, cols)` gives `{}`.

**Data structures.** Subsets are a flat `int` array of `count * k` indices. The machine path loads the matrix once into a row-major `double` buffer (`mn_load`), copies each `k x k` block into a scratch buffer and returns a packed `C(r,k) x C(c,k)` matrix. `la_minors_machine` is the one helper behind List, packed, `NDArray` and `Compile[]`.

**Complexity / limits.** `C(r,k) C(c,k)` determinants of cost `O(k^3)` each. The full `(n-1)`-minor matrix of an `n x n` matrix therefore costs `O(n^5)`. The output size grows combinatorially in `k`, so large mid-range `k` is limited by memory. The subset counter saturates instead of overflowing.

- `Protected`. `::matrix` for an argument that is not a non-empty rectangular
  matrix.
- Machine matrices (List, packed, `NDArray`): one partial-pivot LU
  determinant per submatrix, a packed answer. Exact, symbolic and
  arbitrary-precision matrices: `Det` of each submatrix (FLINT for rational
  entries), at the input precision.
- **Compile**: `Minors[m]` lowers for `_Real` / `_Complex` rank-2 operands
  (rank 2 → rank 2, the same kernel); `Minors[m, k]` and `Minors[m, k, f]` are
  not lowered (they run in the interpreter).

**Attributes:** `Protected`.

## References

**See also:** [Det](../../linear-algebra/Det/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/linalg/minors.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/minors.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_linalg_conformance.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg_conformance.c)
- Tests: [`tests/test_minors_adjugate.c`](https://github.com/stblake/mathilda/blob/main/tests/test_minors_adjugate.c)

## Notes & additional examples

### Notes

- `Minors[m, k]` is a `Binomial[rows, k] × Binomial[cols, k]` matrix. Entry `(r, c)` is the determinant of the r-th row subset and the c-th column subset, with subsets in lexicographic order.
- `Minors[m]` uses `k = min(rows, cols) - 1`. `k = 0` gives `{{1}}`, and `k` outside `0 … min(rows, cols)` gives `{}`.
- `Minors[m, k, f]` applies `f` to each submatrix instead of `Det`.
- Machine input (List, packed, `NDArray`) takes a raw-double LU determinant per submatrix and compiles in `Compile[]`. Exact and symbolic input uses `Det`. Attributes: `Protected`.
