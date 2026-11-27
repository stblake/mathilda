### Worked examples

```mathematica
In[1]:= DirichletCondition[u[x, y] == 0, True]  (* inert on its own *)
```

```mathematica
In[1]:= s = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == 0, DirichletCondition[u[x, y] == x, True]}, u, {x, y} \[Element] Rectangle[]];  (* harmonic, with boundary values u = x *)
```

```mathematica
In[1]:= Round[s[0.3, 0.7], 0.0001]  (* the solution is u = x itself *)
```

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u[x, y], {x, y} \[Element] Rectangle[], 2], 0.001]  (* a predicate picks the side x == 0; the other sides stay natural *)
```

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Annulus[{0, 0}, {1/2, 1}], 1], 0.001]  (* clamped on both circles of an annulus *)
```

### Notes

- `DirichletCondition[u[x, y] == h, pred]` fixes `u = h` on the boundary where `pred` is
  `True`. `True` selects the whole boundary.
- The condition also fixes the end points of the selected boundary part, so a strict
  predicate still clamps the corners of its sides.
- Boundary parts with no `DirichletCondition` have the natural zero-flux condition. Use
  `NeumannValue` for a nonzero flux.
- Eigenvalue problems require homogeneous values. Attributes: `Protected`.
- See also: `NeumannValue`, `NDSolveValue`, `NDEigenvalues`.
