# NDEigensystem

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NDEigensystem[{op, DirichletCondition[...]}, u[x, y], {x, y} ∈ reg, n]`**

gives {{lambda1, ..., lambdan}, {f1, ..., fn}}: the n smallest eigenvalues of op on reg and their eigenfunctions (InterpolatingFunction\[...\]\[x, y\], normalized to unit L2 norm), by quadratic finite elements; options as for NDEigenvalues.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Two eigenpairs of the Dirichlet square

```mathematica
In[1]:= {vals, funs} = NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Rectangle[{0, 0}, {Pi, Pi}], 2];
```

The eigenvalues 2 and 5

```mathematica
In[2]:= Round[vals, 0.001]
Out[2]= {2.0, 5.0}
```

The ground state is (2/Pi) Sin[x] Sin[y], which is 2/Pi at the centre

```mathematica
In[3]:= Round[funs[[1]] /. {x -> Pi/2, y -> Pi/2}, 0.001]
Out[3]= 0.637
```

Eigenfunctions have unit L2 norm

```mathematica
In[4]:= Round[NIntegrate[funs[[1]]^2, {x, y} \[Element] Rectangle[{0, 0}, {Pi, Pi}]], 0.0001]
Out[4]= 1.0
```

The bare symbol u returns function objects

```mathematica
In[5]:= {v2, f2} = NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u, {x, y} \[Element] Disk[], 1];
```

The disk ground state, its value at the centre, and its domain

```mathematica
In[6]:= {Round[v2, 0.001], Round[f2[[1]][0, 0], 0.001], f2[[1]]["Domain"]}
Out[6]= {{5.783}, 1.087, {{-1.0, 1.0}, {-1.0, 1.0}}}
```

## Algorithm

Mathilda -- the finite element method for planar elliptic problems.

See fem.h for the user-level surface. The pipeline:

```text
  region      Rectangle / Polygon / Triangle / Disk (sector) / Annulus
              -> boundary loops with straight and circular edges (FemGeom)
  mesh        Delaunay refinement to the requested MaxCellMeasure
              (fem_mesh.c), then quadratic nodes; midside nodes of curved
              boundary edges sit on the arc (isoparametric elements)
  operator    the residual R = op u - f of the equation is read as
                -c11 u_xx - 2 c12 u_xy - c22 u_yy + bx u_x + by u_y + d u + r
              (coefficients from D[R, u_..]; c constant, b, d, r any
              functions of x and y), NeumannValue[g, pred] terms apart
  weak form   a(u, v) = Int c grad u . grad v + (b . grad u) v + d u v,
              plus s Int_edges g v for every NeumannValue term s NV[g, pred]
              on the boundary edges whose midpoint satisfies pred (g may be
              linear in u: Robin); every other boundary edge has the
              natural zero-flux condition
  quadrature  the degree-6 12-point Dunavant rule on each triangle, 5-point
              Gauss-Legendre on each boundary edge
  Dirichlet   DirichletCondition[u == h, pred] fixes every boundary node
              where pred holds (True: all of them); fixed values are moved
              to the right-hand side
  solve       K u = F by a sparse direct factorisation (CHOLMOD when K is
              symmetric positive definite, UMFPACK otherwise); the
              eigenproblem K x = lambda M x by shift-and-invert Krylov on
              (K - sigma M)^-1 M, every eigenvalue then refined as the
              Rayleigh quotient x.K.x / x.M.x
```

Accuracy: P2 elements converge as h^3 in the solution and h^4 in the eigenvalues on a smooth problem; a re-entrant corner of angle pi/alpha caps both at h^(2 alpha). The default NDSolve mesh (MaxCellMeasure -> area/1500, about 3000 quadratic nodes) gives about 7 digits for a smooth eigenvalue; NDEigenvalues extrapolates over three nested levels (fem_richardson, finest area/6000) to about 10.

Coefficient and source fields are evaluated at the quadrature points in one batch: compiled (autocompile) when they are in the compilable subset, else by the evaluator.

## Implementation notes

**Algorithm.** `builtin_ndeigensystem` calls `fem_eigen(res, true)`, the same pipeline as `NDEigenvalues`. It reads the operator and the `DirichletCondition` items, builds a Delaunay-refined P2 mesh, and solves `K x = λ M x` by shift-and-invert Krylov iteration with a Rayleigh-quotient refinement. The eigenvalues are Richardson-extrapolated over three nested meshes (`fem_richardson`). The eigenvectors are taken from the finest level. Each one is normalised to unit `L²` norm with a positive mean, and wrapped as `InterpolatingFunction[domain, NDSolve`FEM`MeshFunction[mesh, values]]`. Given the unknown as `u[x, y]`, the result holds `InterpolatingFunction[...][x, y]`. Given the bare symbol `u`, it holds the function objects.

**Data structures.** The mesh function stores the node coordinates, the P2 elements and the curved-edge flags, together with the nodal values. `fem_interp_apply` evaluates it by locating the point in its triangle with a bucket grid, inverting the isoparametric map by Newton's method on curved elements. It supports `Derivative[i, j]` up to total order 2, and the properties `"Domain"`, `"Coordinates"`, `"ValuesOnGrid"` and `"ElementMesh"`. `fem_nintegrate` integrates such functions over their own region element by element.

**Complexity / limits.** The cost is that of `NDEigenvalues` plus O(n) per eigenvector for normalisation. The computation is machine precision only, on planar regions, with homogeneous Dirichlet conditions. A point outside the mesh is extrapolated from the nearest element with `InterpolatingFunction::femdmval`.

**Attributes:** `Protected`.

## References

**See also:** [DirichletCondition](../../numerical-calculus/DirichletCondition/), [NDSolve](../../numerical-calculus/NDSolve/), [SparseArray](../../data-structures/SparseArray/), [NDEigenvalues](../../numerical-calculus/NDEigenvalues/), [InterpolatingFunction](../../functional-programming/InterpolatingFunction/), [NIntegrate](../../numerical-calculus/NIntegrate/), [NeumannValue](../../numerical-calculus/NeumannValue/)

- Source: [`src/numerical_calculus/fem.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/fem.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_option_defaults.c`](https://github.com/stblake/mathilda/blob/main/tests/test_option_defaults.c)

## Notes & additional examples

### Notes

- The result is `{{λ1, ..., λn}, {f1, ..., fn}}`. Each `fi` is an `InterpolatingFunction` over
  the finite-element mesh, normalised to unit `L²` norm with a positive mean.
- The options and boundary conditions are as for `NDEigenvalues`. The eigenvalues are
  extrapolated, and the eigenfunctions come from the finest mesh.
- `NIntegrate` over the same region integrates mesh functions element by element.
- Attributes: `Protected`. See also: `NDEigenvalues`, `NDSolveValue`, `DirichletCondition`.
