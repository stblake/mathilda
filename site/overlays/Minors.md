### Worked examples

```mathematica
In[1]:= m = {{1, 2, 0}, {3, 1, 4}, {0, 5, 2}}; Minors[m]  (* all 2×2 minors of a 3×3 matrix *)
```

```mathematica
In[1]:= Minors[{{a, b, c}, {d, e, f}, {g, h, i}}, 2][[1]]  (* row and column subsets are taken in lexicographic order *)
```

```mathematica
In[1]:= Minors[{{1, 2, 3}, {4, 5, 6}}, 2]  (* a rectangular matrix: one row subset, three column subsets *)
```

```mathematica
In[1]:= Minors[m, 3]  (* the full-size minor is the determinant *)
```

```mathematica
In[1]:= Minors[m, 2, Tr]  (* a third argument replaces Det with any function of the submatrix *)
```

```mathematica
In[1]:= Minors[N[m]]  (* machine input runs one LU determinant per submatrix *)
```

```mathematica
In[1]:= {Minors[m, 0], Minors[m, 4]}  (* order 0 gives {{1}}; an order past the matrix size gives {} *)
```

### Notes

- `Minors[m, k]` is a `Binomial[rows, k] × Binomial[cols, k]` matrix. Entry `(r, c)` is the determinant of the r-th row subset and the c-th column subset, with subsets in lexicographic order.
- `Minors[m]` uses `k = min(rows, cols) - 1`. `k = 0` gives `{{1}}`, and `k` outside `0 … min(rows, cols)` gives `{}`.
- `Minors[m, k, f]` applies `f` to each submatrix instead of `Det`.
- Machine input (List, packed, `NDArray`) takes a raw-double LU determinant per submatrix and compiles in `Compile[]`. Exact and symbolic input uses `Det`. Attributes: `Protected`.
