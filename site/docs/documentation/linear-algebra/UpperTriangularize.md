# UpperTriangularize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`UpperTriangularize[m]`**

gives m with every entry below the leading diagonal replaced by 0.

**`UpperTriangularize[m, k]`**

keeps the entries on and above the k-th diagonal (k \> 0 above,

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

Zero everything below the leading diagonal; rectangular input is fine

```mathematica
In[3]:= m = Partition[Range[12], 4]; UpperTriangularize[m]
Out[3]= {{1, 2, 3, 4}, {0, 6, 7, 8}, {0, 0, 11, 12}}
```

Keep the entries strictly above the diagonal

```mathematica
In[4]:= UpperTriangularize[m, 1]
Out[4]= {{0, 2, 3, 4}, {0, 0, 7, 8}, {0, 0, 0, 12}}
```

Keep one subdiagonal as well

```mathematica
In[5]:= UpperTriangularize[m, -1]
Out[5]= {{1, 2, 3, 4}, {5, 6, 7, 8}, {0, 10, 11, 12}}
```

A machine matrix gets the machine zero 0.

```mathematica
In[6]:= UpperTriangularize[N[{{1, 2}, {3, 4}}]]
Out[6]= {{1.0, 2.0}, {0.0, 4.0}}
```

The two heads split a matrix

```mathematica
In[7]:= UpperTriangularize[m, -1] + LowerTriangularize[m, -2] == m
Out[7]= True
```

A packed input stays packed

```mathematica
In[8]:= Developer`PackedArrayQ[UpperTriangularize[Developer`ToPackedArray[N[m]]]]
Out[8]= True
```

A SparseArray stays sparse

```mathematica
In[9]:= Head[UpperTriangularize[SparseArray[{{1, 2}, {3, 4}}]]]
Out[9]= SparseArray
```

## Algorithm

UpperTriangularize[m] / UpperTriangularize[m, k] and the Lower forms, for dense matrices (List, packed List, NDArray).

UpperTriangularize keeps the entries on and above the k-th diagonal (column - row >= k) and LowerTriangularize those on and below it (column - row <= k); every other entry becomes zero. k defaults to 0, may be any machine integer, and the matrix may be rectangular.

THE ZERO. A matrix holding a machine number anywhere gets the machine zero 0. (so a Real matrix stays a Real matrix and keeps its buffer); any other matrix gets the exact 0 -- including an arbitrary-precision one.

A SparseArray argument is handled by the head's native sparse kernel (src/sparse/sparse_struct.c, triangularize) before this builtin is asked.

The buffer path writes a fresh buffer of the operand's dtype (presentation inherited), one row at a time: a memcpy of the kept run and a zero fill of the rest.

## Implementation notes

**Algorithm.** `builtin_uppertriangularize` calls the shared `triangularize(res, true)`. It checks that the argument is a matrix (`::matrix`) and that the optional `k` is a machine integer (`::intm`). It clamps `k` to `±(rows + cols + 1)` so that `r + k` cannot overflow, then keeps the entries with `column − row ≥ k` and zeroes the rest. A buffer operand goes to `tri_buffer`, a boxed List to `tri_list`. The zero is `0.` when the matrix holds any machine number (`has_machine`) and exact `0` otherwise, including for an arbitrary-precision matrix. A SparseArray is handled first by the native sparse kernel in `src/sparse/sparse_struct.c`.

**Data structures.** `tri_buffer` writes a fresh buffer of the operand's dtype one row at a time: a `memcpy` of the kept run and a zero fill of the rest, with the operand's presentation (packed List or visible `NDArray`). `tri_list` builds boxed rows.

**Complexity / limits.** `O(rows × cols)` with no arithmetic. Rectangular matrices are allowed. An array of rank 3 or more stays unevaluated. `Compile[]` lowers it for rank-2 machine operands.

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

**See also:** [LowerTriangularize](../../linear-algebra/LowerTriangularize/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [SparseArray](../../data-structures/SparseArray/)

- Source: [`src/linalg/triangularize.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/triangularize.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_dense_struct_fixes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dense_struct_fixes.c)
- Tests: [`tests/test_ludecomposition.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ludecomposition.c)
- Tests: [`tests/test_sparse_struct.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_struct.c)

## Notes & additional examples

### Notes

- `UpperTriangularize[m, k]` keeps the entries with `column - row ≥ k` and sets the rest to zero. `k` defaults to `0`, and `m` may be rectangular.
- The zero is the machine `0.` when `m` holds any machine number, otherwise exact `0`.
- Packed and `NDArray` input keep their buffer, a SparseArray stays sparse, and the machine case compiles in `Compile[]`. Attributes: `Protected`.
- See also: `LowerTriangularize`, `UpperTriangularMatrixQ`.
