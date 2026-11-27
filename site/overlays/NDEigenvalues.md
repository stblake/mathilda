### Worked examples

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Rectangle[{0, 0}, {Pi, Pi}], 4], 0.001]  (* the Dirichlet square: m^2 + n^2 = 2, 5, 5, 8 *)
```

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Disk[], 3], 0.001]  (* the unit disk; the first value is BesselJZero[0, 1]^2 *)
```

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}]}, u[x, y], {x, y} \[Element] Rectangle[], 3], 0.001]  (* with no DirichletCondition the boundary is natural, giving the Neumann spectrum 0, Pi^2, Pi^2 *)
```

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u[x, y], {x, y} \[Element] Rectangle[], 2], 0.001]  (* clamped on one side only: (Pi/2)^2 and (Pi/2)^2 + Pi^2 *)
```

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}] + 10 u[x, y], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Rectangle[{0, 0}, {Pi, Pi}], 2], 0.001]  (* a potential term shifts the spectrum by 10 *)
```

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}], 1], 0.001]  (* the L-shaped membrane, with a graded mesh at the re-entrant corner *)
```

### Notes

- The operator is any linear second-order operator `-∇·(c ∇u) + b·∇u + d u` with constant
  `c`. The result is the `n` smallest eigenvalues, in increasing order.
- Boundary parts without a `DirichletCondition` have the natural zero-flux condition. An
  eigenvalue problem needs homogeneous values (`u[x, y] == 0`) and no `NeumannValue`.
- The eigenvalues are Richardson-extrapolated over three nested meshes. Use
  `Method -> {"FiniteElement", "Extrapolation" -> False}` for a single mesh.
- Machine precision only. Attributes: `Protected`. See also: `NDEigensystem`, `NDSolve`,
  `DirichletCondition`.
