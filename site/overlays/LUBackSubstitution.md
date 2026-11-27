### Worked examples

```mathematica
In[1]:= m = {{2, 1, 1}, {4, -6, 0}, {-2, 7, 2}}; lu = LUDecomposition[m]  (* the triple {lu, permutation, condition} *)
```

```mathematica
In[1]:= x = LUBackSubstitution[lu, {5, -2, 9}]  (* one forward and one back substitution *)
```

```mathematica
In[1]:= m . x  (* check the solution *)
```

```mathematica
In[1]:= LUBackSubstitution[lu, IdentityMatrix[3]] == Inverse[m]  (* a matrix right-hand side solves column by column *)
```

```mathematica
In[1]:= LUBackSubstitution[LUDecomposition[{{a, b}, {c, d}}], {1, 0}] // Simplify  (* symbolic factors stay exact *)
```

```mathematica
In[1]:= lun = LUDecomposition[N[m]]; Norm[N[m] . LUBackSubstitution[lun, {5., -2., 9.}] - {5, -2, 9}] < 10^-12  (* machine factors *)
```

```mathematica
In[1]:= LUBackSubstitution[LUDecomposition[N[m, 30]], {5, -2, 9}]  (* an arbitrary-precision factor keeps its precision *)
```

### Notes

- `LUBackSubstitution[{lu, p, c}, b]` solves `m . x == b` from the result of `LUDecomposition[m]`, in `O(n^2)` per right-hand side.
- `b` may be a vector or a matrix whose columns are separate right-hand sides.
- Machine, arbitrary-precision and exact/symbolic factors each keep their kind. A right-hand side of the wrong length stays unevaluated with `LUBackSubstitution::lslc`.
- Not lowered by `Compile[]`, because the factor triple is heterogeneous. Attributes: `Protected`. See also: `LUDecomposition`, `LinearSolve`.
