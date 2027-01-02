# LowerTriangularMatrixQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LowerTriangularMatrixQ[m]`**

gives True if m is lower triangular (every entry above the main diagonal is zero), and False otherwise.

**`LowerTriangularMatrixQ[m, k]`**

gives True if every entry above the k-th diagonal is zero.

<details>
<summary>Notes</summary>

Option Tolerance -\> t counts an entry e as zero when Abs\[e\] \<= t.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Every entry above the diagonal is zero

```mathematica
In[1]:= LowerTriangularMatrixQ[{{1, 0}, {2, 3}}]
Out[1]= True
```

An upper-triangular matrix fails

```mathematica
In[2]:= LowerTriangularMatrixQ[{{1, 2}, {0, 3}}]
Out[2]= False
```

Rectangular matrices are allowed

```mathematica
In[3]:= LowerTriangularMatrixQ[{{1, 0, 0}, {2, 3, 0}}]
Out[3]= True
```

A second argument moves the boundary to the k-th diagonal

```mathematica
In[4]:= LowerTriangularMatrixQ[{{1, 5, 0}, {2, 3, 7}, {4, 6, 8}}, 1]
Out[4]= True
```

A tiny nonzero entry counts by default

```mathematica
In[5]:= LowerTriangularMatrixQ[{{1, 1.*^-12}, {2, 3}}]
Out[5]= False
```

A tolerance treats small entries as zero

```mathematica
In[6]:= LowerTriangularMatrixQ[{{1, 1.*^-12}, {2, 3}}, Tolerance -> 10^-10]
Out[6]= True
```

A vector is not a matrix

```mathematica
In[7]:= LowerTriangularMatrixQ[{1, 2}]
Out[7]= False
```

## Options & behaviour

### Matrix predicates of a SparseArray (v0.6189)
`SymmetricMatrixQ`, `HermitianMatrixQ`, `SquareMatrixQ`, `DiagonalMatrixQ`, `UpperTriangularMatrixQ`, `LowerTriangularMatrixQ` and `PositiveDefiniteMatrixQ` of a SparseArray are answered in O(nnz) from the pattern and the stored values (`src/sparse/sparse_la_pred.c`). They used to be densified: O(n^2), and refused past the 2^27-element cap.
- The answers are the dense builtins' answers on `Normal[s]`.
- `PositiveDefiniteMatrixQ` of a machine SparseArray above order 128 tests the Hermitian part with a Cholesky attempt (CHOLMOD when linked).
- Options, a diagonal offset, a nonzero background, or a boxed `HermitianMatrixQ` go through the dense gate.
- `Cross` of SparseArray vectors answers on the dense form.

## Implementation notes

**Algorithm.** `builtin_lower_triangular_matrix_q` first applies `ND_MATRIXQ_DELIST`: an `NDArray` argument is converted to a List and the call is evaluated again. It then calls `triangular_matrix_q(res, "LowerTriangularMatrixQ", true)`, shared with `UpperTriangularMatrixQ`. That routine parses the optional diagonal offset `k` (`::nmint` for a non-integer) and `Tolerance -> t` (`::nonopt` for a stray third positional argument). It requires a rectangular List of Lists whose entries are not themselves Lists. It then scans every entry with `j − i > k` and returns `False` at the first one that is not zero. Without a tolerance, `diag_entry_is_exact_zero` decides zero, which accepts `0` and a machine `0.`. With a tolerance, `diag_entry_under_tolerance` compares the magnitude with `t`.

**Data structures.** None beyond the input: a single pass over the rows of the boxed matrix with early exit.

**Complexity / limits.** `O(rows × cols)` worst case, and stops at the first nonzero entry above the band. A non-matrix (vector, ragged list, atom) gives `False`. Symbolic entries count as nonzero unless they are literally zero. A SparseArray is answered in `O(nnz)` by `src/sparse/sparse_la_pred.c`. As a predicate it returns a Boolean and is not lowered by `Compile[]`.

- `Protected`, with `Tolerance -> t` as for `UpperTriangularMatrixQ`, and rectangular matrices.
- Messages: `::nonopt` for a third positional argument, `::nmint` for a non-integer `k`. `UpperTriangularMatrixQ` now also says `::nmint` for a non-integer `k`, as the reference does; it used to say `::nonopt`.
- The two share one implementation (`triangular_matrix_q`, `src/list/matrixq.c`).

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [UpperTriangularMatrixQ](../../linear-algebra/UpperTriangularMatrixQ/), [SymmetricMatrixQ](../../linear-algebra/SymmetricMatrixQ/), [HermitianMatrixQ](../../linear-algebra/HermitianMatrixQ/), [SquareMatrixQ](../../linear-algebra/SquareMatrixQ/), [DiagonalMatrixQ](../../linear-algebra/DiagonalMatrixQ/), [PositiveDefiniteMatrixQ](../../linear-algebra/PositiveDefiniteMatrixQ/), [Cross](../../linear-algebra/Cross/)

- Source: [`src/list/matrixq.c`](https://github.com/stblake/mathilda/blob/main/src/list/matrixq.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_projection_tensorproduct.c`](https://github.com/stblake/mathilda/blob/main/tests/test_projection_tensorproduct.c)

## Notes & additional examples

### Notes

- Returns `True` when every entry above the main diagonal (or above the `k`-th diagonal for `LowerTriangularMatrixQ[m, k]`) is zero. Rectangular matrices are allowed.
- Without `Tolerance`, only an exact `0` or a machine `0.` counts as zero. With `Tolerance -> t`, entries of magnitude up to `t` count as zero.
- A non-matrix argument gives `False`. A non-integer `k` gives `LowerTriangularMatrixQ::nmint`.
- Attributes: `Protected`. See also: `UpperTriangularMatrixQ`, `LowerTriangularize`.
