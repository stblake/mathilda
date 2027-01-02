### Worked examples

```mathematica
In[1]:= {vals, funs} = NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]], 2];
In[2]:= vals  (* Eigenvalues of a square membrane with a fixed edge *)
In[3]:= funs[[1]] /. {x -> 1.5, y -> 1.5}  (* The first eigenfunction at a point *)
In[4]:= 2/Pi Sin[1.5]^2  (* The exact value there *)
In[5]:= NIntegrate[funs[[1]]^2, Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]]]  (* Each function has norm 1 *)
In[6]:= Chop[NIntegrate[funs[[1]] funs[[2]], Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]]], 10^-6]  (* Different functions are orthogonal *)
```

```mathematica
In[1]:= {v, f} = NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u, Element[{x, y}, Disk[]], 1]  (* With u alone the result contains functions *)
In[2]:= {f[[1]][0, 0], f[[1]]["Domain"]}  (* The height in the center, and the domain *)
In[3]:= First[NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u, Element[{x, y}, Rectangle[]], 2, Method -> {"FiniteElement", "Extrapolation" -> False}]]  (* One mesh instead of three *)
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

- The result is `{{e1, ..., en}, {f1, ..., fn}}` with the `n` smallest eigenvalues. Each function is scaled to norm 1 with a positive mean.
- Ask for `u[x, y]` to get expressions in `x` and `y`, or for `u` to get functions.
- Functions that share an eigenvalue are one choice of many: any combination of them is also an eigenfunction.
- Operators, conditions and regions are those of `NDEigenvalues`. Only machine precision is available.
- See also `NDEigenvalues`, `NDSolveValue`, `DirichletCondition`, `Eigensystem`.
