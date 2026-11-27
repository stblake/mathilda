### Worked examples

```mathematica
In[1]:= Normal[SparseArray[Band[{1, 1}] -> 2, {4, 4}]]  (* a scalar fills the whole diagonal *)
```

```mathematica
In[1]:= Normal[SparseArray[{Band[{1, 1}] -> 2, Band[{1, 2}] -> -1, Band[{2, 1}] -> -1}, {4, 4}]]  (* a tridiagonal matrix from three bands *)
```

```mathematica
In[1]:= Normal[SparseArray[Band[{2, 1}] -> x, {3, 3}]]  (* a start of {2, 1} gives the first subdiagonal *)
```

```mathematica
In[1]:= Normal[SparseArray[Band[{1, 1}] -> {1, 2, 3}]]  (* a vector of values; the dimensions are inferred *)
```

```mathematica
In[1]:= Normal[SparseArray[Band[{1, 1}, {4, 4}, {2, 2}] -> 7, {4, 4}]]  (* an explicit end and step *)
```

```mathematica
In[1]:= Normal[SparseArray[Band[{1, 3}, {3, 1}, {1, -1}] -> 1, {3, 3}]]  (* a negative step walks the antidiagonal *)
```

```mathematica
In[1]:= Normal[SparseArray[Band[{1, 1}] -> {{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}}, {4, 4}]]  (* a list of blocks goes down the diagonal *)
```

```mathematica
In[1]:= Band[{1, 1}]  (* on its own, Band is an inert specification *)
```

### Notes

- `Band[start] -> v`, `Band[start, end] -> v` and `Band[start, end, step] -> v` are `SparseArray` rule specifications. `Band` itself is inert and only `Protected`.
- A scalar `v` fills every position along the band. A list fills positions in order, and extra values give `SparseArray::bndtr` and are dropped. Blocks of the array's rank are placed as subblocks down the diagonal.
- Negative start or end indices count from the end of the dimension. When `SparseArray` is given no dimensions, the bands set the size.
- See also: `SparseArray`, `DiagonalMatrix`, `ArrayRules`.
