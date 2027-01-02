# Band

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Band[{i, j, ...}]`**

represents the positions on a diagonal starting at {i, j, ...}.

**`Band[start, end]`**

and Band\[start, end, step\] bound the band and set its stride.

<details>
<summary>Notes</summary>

Used in SparseArray\[Band\[...\] -\> v, dims\].

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= Normal[SparseArray[{Band[{1, 1}] -> 2, Band[{1, 2}] -> -1, Band[{2, 1}] -> -1}, {4, 4}]]
Out[1]= {{2, -1, 0, 0}, {-1, 2, -1, 0}, {0, -1, 2, -1}, {0, 0, -1, 2}}

In[2]:= Normal[SparseArray[Band[{1, 1}] -> {1, 2, 3}]]
Out[2]= {{1, 0, 0}, {0, 2, 0}, {0, 0, 3}}

In[3]:= Normal[SparseArray[Band[{1, 3}, {3, 1}, {1, -1}] -> 1, {3, 3}]]
Out[3]= {{0, 0, 1}, {0, 1, 0}, {1, 0, 0}}

In[4]:= Normal[SparseArray[Band[{1, 1}] -> {{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}}, {4, 4}]]
Out[4]= {{1, 2, 0, 0}, {3, 4, 0, 0}, {0, 0, 5, 6}, {0, 0, 7, 8}}
```

### Applications (8)

A scalar fills the whole diagonal

```mathematica
In[5]:= Normal[SparseArray[Band[{1, 1}] -> 2, {4, 4}]]
Out[5]= {{2, 0, 0, 0}, {0, 2, 0, 0}, {0, 0, 2, 0}, {0, 0, 0, 2}}
```

A tridiagonal matrix from three bands

```mathematica
In[6]:= Normal[SparseArray[{Band[{1, 1}] -> 2, Band[{1, 2}] -> -1, Band[{2, 1}] -> -1}, {4, 4}]]
Out[6]= {{2, -1, 0, 0}, {-1, 2, -1, 0}, {0, -1, 2, -1}, {0, 0, -1, 2}}
```

A start of {2, 1} gives the first subdiagonal

```mathematica
In[7]:= Normal[SparseArray[Band[{2, 1}] -> x, {3, 3}]]
Out[7]= {{0, 0, 0}, {x, 0, 0}, {0, x, 0}}
```

A vector of values; the dimensions are inferred

```mathematica
In[8]:= Normal[SparseArray[Band[{1, 1}] -> {1, 2, 3}]]
Out[8]= {{1, 0, 0}, {0, 2, 0}, {0, 0, 3}}
```

An explicit end and step

```mathematica
In[9]:= Normal[SparseArray[Band[{1, 1}, {4, 4}, {2, 2}] -> 7, {4, 4}]]
Out[9]= {{7, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 7, 0}, {0, 0, 0, 0}}
```

A negative step walks the antidiagonal

```mathematica
In[10]:= Normal[SparseArray[Band[{1, 3}, {3, 1}, {1, -1}] -> 1, {3, 3}]]
Out[10]= {{0, 0, 1}, {0, 1, 0}, {1, 0, 0}}
```

A list of blocks goes down the diagonal

```mathematica
In[11]:= Normal[SparseArray[Band[{1, 1}] -> {{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}}, {4, 4}]]
Out[11]= {{1, 2, 0, 0}, {3, 4, 0, 0}, {0, 0, 5, 6}, {0, 0, 7, 8}}
```

On its own, Band is an inert specification

```mathematica
In[12]:= Band[{1, 1}]
Out[12]= Band[{1, 1}]
```

## Implementation notes

**Algorithm.** `Band` has no evaluation rule of its own. `sparse_init` only marks it `Protected`, so `Band[...]` is an inert specification that stays as written. `SparseArray` interprets it when it reads its rules. `put_band` in `src/sparse/sparse_build.c` handles `Band[start] -> v`, `Band[start, end] -> v` and `Band[start, end, step] -> v`. A negative start or end index counts from the end of that dimension. The step defaults to `1` in each dimension, and the end defaults to the far edge. The value depth (`value_depth`) chooses the mode. A scalar fills every position from `start` by `step` until it leaves the array or passes `end`. A vector places its elements in sequence. When it runs out of positions, `msg_bndtr` reports `SparseArray::bndtr` and drops the rest. A block of rank `r` (or a list of such blocks) is placed as a subblock at `start`, with successive blocks continuing down the diagonal. When `SparseArray` gets no dimensions, its dimension inference also counts the extent of the Bands.

**Data structures.** Positions go straight into the builder's coordinate list (`sp_coo_push_expr` / `push_value`), which `SparseArray` then compresses into its row-pointer pattern. Nothing is stored on the `Band` expression.

**Complexity / limits.** `O(number of positions written)`. Only integer start/end/step vectors of the array's rank are accepted. Anything else is a `::posd`-style specification error. `Automatic` is not accepted as an end. The separate string `"Band"` that a `LinearSolveFunction` may report as its factor backend is unrelated to this symbol.

- `Band[start] -> v` with a scalar `v` fills every position from `start` along the
  diagonal (step `{1, 1, …}`) until it leaves the array. With a vector `v`, the
  elements fill successive positions, and values that do not fit give
  `SparseArray::bndtr` and are dropped.
- `Band[start, end, step]` gives an explicit end and step in each dimension. A
  negative step walks backwards, for example along the antidiagonal.
- A negative start or end index counts from the end of that dimension.
- A block of the array's rank (or a list of blocks) is placed as a subblock at
  `start`, with successive blocks continuing down the diagonal.
- When `SparseArray` gets no dimensions, the bands contribute to the inferred size.

**Attributes:** `Protected`.

## References

**See also:** [SparseArray](../../data-structures/SparseArray/), [Protected](../../expression-information/Protected/)

- Source: [`src/sparse/sparse_build.c`](https://github.com/stblake/mathilda/blob/main/src/sparse/sparse_build.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_eigensystem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eigensystem.c)
- Tests: [`tests/test_ndsolve_discont.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve_discont.c)
- Tests: [`tests/test_permanent.c`](https://github.com/stblake/mathilda/blob/main/tests/test_permanent.c)
- Tests: [`tests/test_projection_tensorproduct.c`](https://github.com/stblake/mathilda/blob/main/tests/test_projection_tensorproduct.c)

## Notes & additional examples

### Notes

- `Band[start] -> v`, `Band[start, end] -> v` and `Band[start, end, step] -> v` are `SparseArray` rule specifications. `Band` itself is inert and only `Protected`.
- A scalar `v` fills every position along the band. A list fills positions in order, and extra values give `SparseArray::bndtr` and are dropped. Blocks of the array's rank are placed as subblocks down the diagonal.
- Negative start or end indices count from the end of the dimension. When `SparseArray` is given no dimensions, the bands set the size.
- See also: `SparseArray`, `DiagonalMatrix`, `ArrayRules`.
