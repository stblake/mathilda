### Worked examples

```mathematica
In[1]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]], 4]  (* A square membrane with a fixed edge: m^2 + n^2 *)
In[2]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Disk[]], 3]  (* A round drum *)
In[3]:= N[BesselJZero[0, 1]^2]  (* The exact first value for the drum *)
In[4]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u[x, y], Element[{x, y}, Rectangle[]], 2]  (* Fixed on one side only: Pi^2/4 and 5 Pi^2/4 *)
In[5]:= Chop[NDEigenvalues[{-Laplacian[u[x, y], {x, y}]}, u[x, y], Element[{x, y}, Rectangle[]], 3], 10^-6]  (* A free edge: 0, Pi^2, Pi^2 *)
```

```mathematica
In[1]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}] + 100 (x^2 + y^2) u[x, y], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Disk[{0, 0}, 2]], 3]  (* The energy levels of a quantum oscillator *)
In[2]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}]], 1]  (* An L-shaped region *)
In[3]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Rectangle[]], 2, Method -> {"FiniteElement", "Extrapolation" -> False, "MeshOptions" -> {"MaxCellMeasure" -> 0.01}}]  (* One coarse mesh: fast and less accurate *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `DependentVariables` | `Automatic` | Accepted. The unknown is taken from the second argument. |
| `Method` | `Automatic` | `Automatic` or `"FiniteElement"`, with the settings below. |

Quadratic finite elements are the only method. The settings of `Method -> {"FiniteElement", ...}` are:

| Setting | Meaning |
|---|---|
| `"MeshOptions" -> {"MaxCellMeasure" -> a}` | The largest area of a triangle. The default is the area of the region divided by 6000. |
| `"MeshOptions" -> {"MaxBoundaryCellMeasure" -> h}` | The longest edge on the boundary. |
| `"Extrapolation" -> False` | Uses a single mesh. By default the eigenvalues are extrapolated from three meshes, which is more accurate. |

### Notes

- The form is `NDEigenvalues[{operator, conditions}, u[x, y], Element[{x, y}, region], n]`. The `n` smallest eigenvalues are given in increasing order.
- The operator must be linear and of second order, with constant coefficients in the second derivatives. The other coefficients can depend on `x` and `y`.
- A part of the boundary without a `DirichletCondition` is free: no flux crosses it. The value in a condition must be `0`.
- Regions are planar: `Rectangle`, `Polygon`, `Triangle`, `Disk` and its sectors, `Annulus`. An interval is not accepted.
- Only machine precision is available.
- See also `NDEigensystem`, `NDSolveValue`, `DirichletCondition`, `Eigenvalues`.
