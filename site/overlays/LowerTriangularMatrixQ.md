### Worked examples

```mathematica
In[1]:= LowerTriangularMatrixQ[{{1, 0}, {2, 3}}]  (* every entry above the diagonal is zero *)
```

```mathematica
In[1]:= LowerTriangularMatrixQ[{{1, 2}, {0, 3}}]  (* an upper-triangular matrix fails *)
```

```mathematica
In[1]:= LowerTriangularMatrixQ[{{1, 0, 0}, {2, 3, 0}}]  (* rectangular matrices are allowed *)
```

```mathematica
In[1]:= LowerTriangularMatrixQ[{{1, 5, 0}, {2, 3, 7}, {4, 6, 8}}, 1]  (* a second argument moves the boundary to the k-th diagonal *)
```

```mathematica
In[1]:= LowerTriangularMatrixQ[{{1, 1.*^-12}, {2, 3}}]  (* a tiny nonzero entry counts by default *)
```

```mathematica
In[1]:= LowerTriangularMatrixQ[{{1, 1.*^-12}, {2, 3}}, Tolerance -> 10^-10]  (* a tolerance treats small entries as zero *)
```

```mathematica
In[1]:= LowerTriangularMatrixQ[{1, 2}]  (* a vector is not a matrix *)
```

### Notes

- Returns `True` when every entry above the main diagonal (or above the `k`-th diagonal for `LowerTriangularMatrixQ[m, k]`) is zero. Rectangular matrices are allowed.
- Without `Tolerance`, only an exact `0` or a machine `0.` counts as zero. With `Tolerance -> t`, entries of magnitude up to `t` count as zero.
- A non-matrix argument gives `False`. A non-integer `k` gives `LowerTriangularMatrixQ::nmint`.
- Attributes: `Protected`. See also: `UpperTriangularMatrixQ`, `LowerTriangularize`.
