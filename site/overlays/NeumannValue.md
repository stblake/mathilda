### Worked examples

```mathematica
In[1]:= s = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == NeumannValue[1, x == 1], DirichletCondition[u[x, y] == 0, x == 0]}, u, {x, y} \[Element] Rectangle[]];  (* unit flux in at x = 1, clamped at x = 0 *)
```

```mathematica
In[1]:= Round[{s[1, 0.5], s[0.5, 0.5]}, 0.0001]  (* the solution is u = x *)
```

```mathematica
In[1]:= r = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == NeumannValue[2 - u[x, y], x == 1], DirichletCondition[u[x, y] == 0, x == 0]}, u, {x, y} \[Element] Rectangle[]];  (* a Robin condition: the flux depends on u *)
```

```mathematica
In[1]:= Round[r[1, 0.5], 0.0001]  (* the solution is a x with a = 2 - a, so its value at x = 1 is 1 *)
```

```mathematica
In[1]:= NeumannValue[1, x == 1]  (* inert on its own *)
```

### Notes

- `NeumannValue[g, pred]` imposes the outward flux `n·(c ∇u) = g` on the boundary edges
  whose midpoint satisfies `pred`. It is written as a source term on the right-hand side of
  the equation.
- `g` may be linear in `u`, which gives a Robin condition. Boundary parts with neither
  condition have zero flux.
- It is not accepted in `NDEigenvalues` or `NDEigensystem`, which then stay unevaluated.
- Attributes: `Protected`. See also: `DirichletCondition`, `NDSolveValue`.
