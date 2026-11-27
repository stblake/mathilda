### Worked examples

```mathematica
In[1]:= {vals, funs} = NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Rectangle[{0, 0}, {Pi, Pi}], 2];  (* two eigenpairs of the Dirichlet square *)
```

```mathematica
In[1]:= Round[vals, 0.001]  (* the eigenvalues 2 and 5 *)
```

```mathematica
In[1]:= Round[funs[[1]] /. {x -> Pi/2, y -> Pi/2}, 0.001]  (* the ground state is (2/Pi) Sin[x] Sin[y], which is 2/Pi at the centre *)
```

```mathematica
In[1]:= Round[NIntegrate[funs[[1]]^2, {x, y} \[Element] Rectangle[{0, 0}, {Pi, Pi}]], 0.0001]  (* eigenfunctions have unit L2 norm *)
```

```mathematica
In[1]:= {v2, f2} = NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u, {x, y} \[Element] Disk[], 1];  (* the bare symbol u returns function objects *)
```

```mathematica
In[1]:= {Round[v2, 0.001], Round[f2[[1]][0, 0], 0.001], f2[[1]]["Domain"]}  (* the disk ground state, its value at the centre, and its domain *)
```

### Notes

- The result is `{{λ1, ..., λn}, {f1, ..., fn}}`. Each `fi` is an `InterpolatingFunction` over
  the finite-element mesh, normalised to unit `L²` norm with a positive mean.
- The options and boundary conditions are as for `NDEigenvalues`. The eigenvalues are
  extrapolated, and the eigenfunctions come from the finest mesh.
- `NIntegrate` over the same region integrates mesh functions element by element.
- Attributes: `Protected`. See also: `NDEigenvalues`, `NDSolveValue`, `DirichletCondition`.
