### Worked examples

```mathematica
In[1]:= SingularValueList[{{3, 0}, {0, 4}}]  (* singular values in decreasing order *)
```

```mathematica
In[1]:= SingularValueList[{{1, 1}, {0, 1}}]  (* exact input: square roots of the Gram-matrix eigenvalues *)
```

```mathematica
In[1]:= SingularValueList[N[{{1, 1}, {0, 1}}]]  (* machine input: a values-only LAPACK SVD *)
```

```mathematica
In[1]:= SingularValueList[{{1, 2}, {2, 4}}]  (* a rank-one matrix: zero singular values are dropped *)
```

```mathematica
In[1]:= SingularValueList[{{1, 2}, {2, 4}}, 2]  (* an explicit count includes the zeros *)
```

```mathematica
In[1]:= SingularValueList[{{1, 2, 3}, {4, 5, 6}}]  (* a rectangular matrix has min(rows, cols) values *)
```

```mathematica
In[1]:= Length[SingularValueList[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]]]  (* a numerically zero value falls below the default tolerance *)
```

### Notes

- Without a count, only the nonzero singular values are returned, in decreasing order. Values below `max(rows, cols) $MachineEpsilon` times the largest are treated as zero for machine input.
- With a count (`k`, `-k`, `UpTo[k]`, `{i, j}`), every one of the `min(rows, cols)` values is a candidate, zeros included.
- Machine input uses a values-only LAPACK SVD. Exact input takes square roots of the eigenvalues of the smaller Gram matrix.
- `Tolerance -> t` changes the cut-off. Machine input compiles in `Compile[]`. Attributes: `Protected`.
