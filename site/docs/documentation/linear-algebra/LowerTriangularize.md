# LowerTriangularize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LowerTriangularize[m]`**

gives m with every entry above the leading diagonal replaced by 0.

**`LowerTriangularize[m, k]`**

keeps the entries on and below the k-th diagonal (k \> 0 above,

<details>
<summary>Notes</summary>

k \< 0 below the leading one). m may be rectangular; a matrix holding machine numbers gets the zero 0.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= UpperTriangularize[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, 1]
Out[1]= {{0, 2, 3}, {0, 0, 6}, {0, 0, 0}}

In[2]:= LowerTriangularize[{{1, 2, 3, 4}, {5, 6, 7, 8}}]
Out[2]= {{1, 0, 0, 0}, {5, 6, 0, 0}}
```

### Applications (7)

Zero everything above the leading diagonal

```mathematica
In[3]:= m = Partition[Range[12], 4]; LowerTriangularize[m]
Out[3]= {{1, 0, 0, 0}, {5, 6, 0, 0}, {9, 10, 11, 0}}
```

Keep the entries strictly below the diagonal

```mathematica
In[4]:= LowerTriangularize[m, -1]
Out[4]= {{0, 0, 0, 0}, {5, 0, 0, 0}, {9, 10, 0, 0}}
```

Keep one superdiagonal as well

```mathematica
In[5]:= LowerTriangularize[m, 1]
Out[5]= {{1, 2, 0, 0}, {5, 6, 7, 0}, {9, 10, 11, 12}}
```

Symbolic entries

```mathematica
In[6]:= LowerTriangularize[{{a, b}, {c, d}}]
Out[6]= {{a, 0}, {c, d}}
```

A machine matrix gets the machine zero 0.

```mathematica
In[7]:= LowerTriangularize[N[{{1, 2}, {3, 4}}]]
Out[7]= {{1.0, 0.0}, {3.0, 4.0}}
```

The result passes the matching predicate

```mathematica
In[8]:= LowerTriangularMatrixQ[LowerTriangularize[m]]
Out[8]= True
```

A SparseArray stays sparse

```mathematica
In[9]:= Head[LowerTriangularize[SparseArray[{{1, 2}, {3, 4}}]]]
Out[9]= SparseArray
```

## Algorithm

UpperTriangularize[m] / UpperTriangularize[m, k] and the Lower forms, for dense matrices (List, packed List, NDArray).

UpperTriangularize keeps the entries on and above the k-th diagonal (column - row >= k) and LowerTriangularize those on and below it (column - row <= k); every other entry becomes zero. k defaults to 0, may be any machine integer, and the matrix may be rectangular.

THE ZERO. A matrix holding a machine number anywhere gets the machine zero 0. (so a Real matrix stays a Real matrix and keeps its buffer); any other matrix gets the exact 0 -- including an arbitrary-precision one.

A SparseArray argument is handled by the head's native sparse kernel (src/sparse/sparse_struct.c, triangularize) before this builtin is asked.

The buffer path writes a fresh buffer of the operand's dtype (presentation inherited), one row at a time: a memcpy of the kept run and a zero fill of the rest.

## Implementation notes

**Algorithm.** `builtin_lowertriangularize` calls `triangularize(res, false)`, the routine shared with `UpperTriangularize`. It validates the matrix (`::matrix`) and the optional machine-integer `k` (`::intm`), clamps `k` to `±(rows + cols + 1)`, and keeps the entries with `column − row ≤ k`, zeroing everything above. Buffers go through `tri_buffer` and boxed Lists through `tri_list`. A matrix containing any machine number gets the machine zero `0.`, and every other matrix gets exact `0`. A SparseArray is handled first by the native sparse kernel.

**Data structures.** Each output row is a `memcpy` of the kept prefix followed by a zero fill, into a fresh buffer of the input's dtype and presentation. Boxed matrices are rebuilt row by row.

**Complexity / limits.** `O(rows × cols)` copies. Rectangular input is allowed and rank ≥ 3 is left unevaluated. `LowerTriangularize[m, k] + UpperTriangularize[m, k + 1] == m` for every `k`. `Compile[]` lowers it for rank-2 machine operands.

- `Protected`. `m` may be rectangular; `k` any machine integer.
- **The zero.** A matrix holding a machine number anywhere gets the machine
  zero `0.` (`UpperTriangularize[{{1.5, I}, {2, 3}}]` is `{{1.5, I}, {0., 3}}`);
  any other matrix, an arbitrary-precision one included, gets the exact `0`.
- A packed / `NDArray` matrix is answered as a buffer of the same dtype
  (row runs copied, the rest zero); compiles (`Compile[{{m, _Real, 2}, {k,
  _Integer}}, UpperTriangularize[m, k]]`). A `SparseArray` is taken by the
  native sparse kernel.
- Messages: `::matrix` ("Argument ... at position 1 is not a non-empty
  rectangular matrix.") for a vector, a ragged matrix or a non-list; `::intm`
  for a `k` that is not a machine integer; `::nonopt` for a third non-option
  argument; `::argt` for no arguments. `{}` and an array of rank 3 or more stay
  unevaluated silently.

**Attributes:** `Protected`.

## References

**See also:** [UpperTriangularize](../../linear-algebra/UpperTriangularize/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [SparseArray](../../data-structures/SparseArray/)

- Source: [`src/linalg/triangularize.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/triangularize.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_cholesky.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cholesky.c)
- Tests: [`tests/test_dense_struct_fixes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dense_struct_fixes.c)
- Tests: [`tests/test_hessenberg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hessenberg.c)
- Tests: [`tests/test_linalg_conformance.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg_conformance.c)

## Notes & additional examples

### Notes

- `LowerTriangularize[m, k]` keeps the entries with `column - row ≤ k` and sets the rest to zero. `k` defaults to `0`, and `m` may be rectangular.
- The zero is the machine `0.` when `m` holds any machine number, otherwise exact `0`.
- Packed and `NDArray` input keep their buffer, a SparseArray stays sparse, and the machine case compiles in `Compile[]`. Attributes: `Protected`.
- See also: `UpperTriangularize`, `LowerTriangularMatrixQ`.
