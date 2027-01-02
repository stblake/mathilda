# KroneckerProduct

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KroneckerProduct[a, b, ...]`**

gives the Kronecker product of the arrays a, b, ...

<details>
<summary>Notes</summary>

For matrices it is the block matrix of a\[\[i, j\]\] b; for two vectors the outer product (a column times a row), and a vector after a matrix is a row. Arrays of any rank are accepted; with three or more arguments all but the last must have rank 1 or 2. Machine operands give a packed result; integer products stay exact.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= KroneckerProduct[{{1, 2}, {3, 4}}, {{0, 5}, {6, 7}}]
Out[1]= {{0, 5, 0, 10}, {6, 7, 12, 14}, {0, 15, 0, 20}, {18, 21, 24, 28}}

In[2]:= KroneckerProduct[{1, 2}, {3, 4}, {5, 6}]
Out[2]= {{15, 18, 20, 24}, {30, 36, 40, 48}}
```

### Applications (7)

The block matrix of a[[i, j]] b

```mathematica
In[3]:= KroneckerProduct[{{1, 2}, {3, 4}}, {{0, 1}, {1, 0}}]
Out[3]= {{0, 1, 0, 2}, {1, 0, 2, 0}, {0, 3, 0, 4}, {3, 0, 4, 0}}
```

Symbolic entries

```mathematica
In[4]:= KroneckerProduct[{{a, b}}, {{x}, {y}}]
Out[4]= {{a x, b x}, {a y, b y}}
```

Two vectors give the outer product

```mathematica
In[5]:= KroneckerProduct[{1, 2}, {3, 4, 5}]
Out[5]= {{3, 4, 5}, {6, 8, 10}}
```

A vector after a matrix acts as a row

```mathematica
In[6]:= KroneckerProduct[{{1, 2}}, {1, 2}]
Out[6]= {{1, 2, 2, 4}}
```

A machine operand gives a packed machine result

```mathematica
In[7]:= KroneckerProduct[IdentityMatrix[2], {{1., 2.}, {3., 4.}}]
Out[7]= {{1.0, 2.0, 0.0, 0.0}, {3.0, 4.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 2.0}, {0.0, 0.0, 3.0, 4.0}}
```

Integer products that overflow int64 stay exact

```mathematica
In[8]:= KroneckerProduct[{{10^10}}, {{10^10, 1}}]
Out[8]= {{100000000000000000000, 10000000000}}
```

A sparse operand gives a SparseArray

```mathematica
In[9]:= Head[KroneckerProduct[SparseArray[{{1, 0}, {0, 1}}], {{1, 2}, {3, 4}}]]
Out[9]= SparseArray
```

## Algorithm

KroneckerProduct[a, b, ...] for dense arrays (List, packed List, NDArray).

A SparseArray argument never reaches this builtin first: the head's native sparse kernel (src/sparse/sparse_struct.c, nat_kronecker) is dispatched by the evaluator before it, and only a call that kernel declines arrives here (densified by the sparse gate).

```text
SHAPE RULE.  For two arrays of ranks ra and rb (R = ra + rb) the product is a
```

re-grouping of their tensor product T (whose R indices are a's followed by b's):

```text
  - two vectors, or a vector beside an array of even rank >= 4: T itself
    (the outer product; a vector pair is a column times a row);
  - a matrix then a vector: the vector is a row, giving m x (n * len);
  - otherwise, with h = floor(R / 2): result axis j < h joins T-index j (the
    major part) with T-index h + j (the minor part), and when R is odd the
    last T-index is a final axis of its own.  For two matrices this is the
    usual block product (m p) x (n q); for equal ranks r it is the
    element-wise product of the dimensions.
```

Three or more arguments fold from the left; every argument but the last must then have rank <= 2 (otherwise the call stays unevaluated).

```text
VALUES.  Each entry is a_i * b_j.  When both operands consist of numbers and
```

either holds a machine number, the whole product is machine (an exact 2 next to a 1. comes out as 2.): computed straight into a float64 / complex buffer. Two exact-integer operands multiply in int64 (ci_mul_i64), abandoning to the

```text
exact boxed path on the first overflow so big products stay exact.  Anything
```

else (symbols, Rationals beside exact numbers, ...) is Times[a_i, b_j], evaluated.

The buffer result inherits the presentation of an array operand (packed List or visible NDArray), and is a fresh packed producer result for two plain

```text
Lists.  Rank and layout are computed once as a stride per T-index, so the
```

fill is one multiply and one store per entry, whatever the ranks.

## Implementation notes

**Algorithm.** `builtin_kroneckerproduct` requires at least two arguments (`::argm` / `::argmu`). It validates every operand with `kp_read` before computing anything. A symbolic operand leaves the call unevaluated silently, a ragged one gives `::rect`, and with three or more arguments every operand but the last must have rank ≤ 2. The product then folds from the left through `kp_pair`. `kp_layout` treats the result as a regrouping of the tensor product `T` and computes one stride per T-index. Two vectors give the outer product. A matrix followed by a vector treats the vector as a row. Otherwise result axis `j` joins T-index `j` with T-index `h + j`, `h = floor(R/2)`, which gives the `(m p) x (n q)` block matrix for two matrices. `kp_fill` writes each entry `a_i * b_j` as one multiply and store. Two exact-integer operands multiply in `int64` (`ci_mul_i64`) and fall back to the exact boxed path `kp_boxed` on overflow. A machine number on either side makes the whole result machine. Symbols or Rationals give evaluated `Times[a_i, b_j]`. A SparseArray argument is handled first by the native sparse kernel `nat_kronecker`.

**Data structures.** Leaves are classified into the bit set `KL_INT | KL_REAL | KL_CPLX_M | …` (`leaf_kind`, `nd_kind`). Index offsets per operand come from `kp_offsets`. A buffer result inherits the presentation of an array operand, and two plain Lists give a fresh packed result.

**Complexity / limits.** `Π size` entries, computed in one pass. The rank of each operand is limited to `KP_MAX_RANK = 64`. `Compile[]` lowers the machine case (`R2_KRON`).

- `Protected`.
- **Vectors.** Two vectors give their outer product (a column times a row):
  `KroneckerProduct[{1, 2}, {3, 4}]` is `{{3, 4}, {6, 8}}`. A leading vector
  beside a matrix is a column, a trailing one a row:
  `KroneckerProduct[{{1, 2}, {3, 4}}, {a, b}]` is
  `{{a, b, 2 a, 2 b}, {3 a, 3 b, 4 a, 4 b}}`.
- **Any rank.** For ranks `ra`, `rb` (`R = ra + rb`) the product regroups the
  tensor product's `R` indices: with `h = Floor[R/2]`, result axis `j <= h`
  joins index `j` (major) with index `h + j` (minor), and an odd `R` leaves the
  last index as a final axis. So equal ranks multiply dimension-wise
  (`{2,3,4} (x) {5,6,7}` is `{10, 18, 28}`), and `{2,3,4} (x) {5,6}` is
  `{8, 15, 6}`. A vector beside an array of even rank `>= 4` gives the outer
  product. With three or more arguments every argument but the last must have
  rank 1 or 2 (otherwise the call stays unevaluated).
- **Values.** Each entry is `a_i b_j`. If both operands consist of numbers and
  either holds a machine number the whole product is machine
  (`KroneckerProduct[{1/2, 2}, {3., 1}]` is `{{1.5, 0.5}, {6., 2.}}`); exact
  integers stay exact past 2^63; a symbolic operand gives `Times` products.
- **Buffers.** Packed / `NDArray` operands are read directly and the product is
  written into a fresh buffer (int64 for two integer operands, abandoning to the
  exact path on overflow; float64 or complex otherwise), inheriting the
  operand's presentation. Compiles: `Compile[{{m, _Real, 2}, {p, _Real, 2}},
  KroneckerProduct[m, p]]`.
- A `SparseArray` operand is taken by the native sparse kernel (see
  [data-structures.md](../data-structures/index.md)).
- Messages: `KroneckerProduct::argm` / `::argmu` for fewer than two arguments;
  `KroneckerProduct::rect` ("Nonrectangular array encountered.") for a number
  or a ragged array. A symbolic operand leaves the call unevaluated silently.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Times](../../arithmetic/Times/), [NDArray](../../linear-algebra/NDArray/), [SparseArray](../../data-structures/SparseArray/)

- Source: [`src/linalg/kronecker.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/kronecker.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_dense_struct_fixes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dense_struct_fixes.c)
- Tests: [`tests/test_sparse_la_eigen.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_la_eigen.c)
- Tests: [`tests/test_sparse_la_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_la_solve.c)
- Tests: [`tests/test_sparse_struct.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_struct.c)

## Notes & additional examples

### Notes

- For two matrices, the result is the `(m p) × (n q)` block matrix with blocks `a[[i, j]] b`. Two vectors give their outer product, and a vector after a matrix is treated as a row.
- Three or more arguments fold from the left. Every argument except the last must then have rank 1 or 2.
- A machine operand gives a packed machine result. Integer products stay exact past the `int64` range. A ragged operand gives `KroneckerProduct::rect`.
- A SparseArray operand gives a SparseArray. Machine operands compile in `Compile[]`. Attributes: `Protected`.
