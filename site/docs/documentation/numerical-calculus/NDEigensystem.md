# NDEigensystem

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NDEigensystem[{op, DirichletCondition[...]}, u[x, y], {x, y} ∈ reg, n]`**

gives {{lambda1, ..., lambdan}, {f1, ..., fn}}: the n smallest eigenvalues of op on reg and their eigenfunctions (InterpolatingFunction\[...\]\[x, y\], normalized to unit L2 norm), by quadratic finite elements; options as for NDEigenvalues.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

```mathematica
In[1]:= {vals, funs} = NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]], 2];
```

Eigenvalues of a square membrane with a fixed edge

```mathematica
In[2]:= vals
Out[2]= {2.0, 5.0}
```

The first eigenfunction at a point

```mathematica
In[3]:= funs[[1]] /. {x -> 1.5, y -> 1.5}
Out[3]= 0.633434
```

The exact value there

```mathematica
In[4]:= 2/Pi Sin[1.5]^2
Out[4]= 0.633434
```

Each function has norm 1

```mathematica
In[5]:= NIntegrate[funs[[1]]^2, Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]]]
Out[5]= 1.0
```

Different functions are orthogonal

```mathematica
In[6]:= Chop[NIntegrate[funs[[1]] funs[[2]], Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]]], 10^-6]
Out[6]= 0
```

With u alone the result contains functions

```mathematica
In[7]:= {v, f} = NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u, Element[{x, y}, Disk[]], 1]
Out[7]= {{5.78319}, {InterpolatingFunction[{{-1.0, 1.0}, {-1.0, 1.0}}, <>]}}
```

The height in the center, and the domain

```mathematica
In[8]:= {f[[1]][0, 0], f[[1]]["Domain"]}
Out[8]= {1.08676, {{-1.0, 1.0}, {-1.0, 1.0}}}
```

One mesh instead of three

```mathematica
In[9]:= First[NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u, Element[{x, y}, Rectangle[]], 2, Method -> {"FiniteElement", "Extrapolation" -> False}]]
Out[9]= {2.4674, 12.337}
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

**Algorithm.** `builtin_ndeigensystem` calls `fem_eigen`, the code of `NDEigenvalues`. The region is triangulated by Delaunay refinement, and quadratic finite elements turn the operator into the matrix problem `K x = lambda M x`. Shift-and-invert Krylov iteration finds the smallest eigenvalues and their vectors. The eigenvalues are extrapolated from three nested meshes by `fem_richardson`. The functions come from the finest mesh. Each one is scaled to norm 1 with a positive mean and returned as an `InterpolatingFunction`.

**Data structures.** An eigenfunction stores the nodes, the six-node triangles and the values at the nodes. `fem_interp_apply` finds the triangle of a point with a grid of buckets and evaluates the quadratic there. Derivatives up to order 2 are available, and the properties `"Domain"`, `"Coordinates"`, `"ValuesOnGrid"` and `"ElementMesh"`.

**Complexity / limits.** The cost is that of `NDEigenvalues`, plus one pass over the nodes for each function. Only machine precision, planar regions and homogeneous conditions are supported. A point outside the region is extrapolated with `InterpolatingFunction::femdmval`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Rectangle](../../graphics/Rectangle/), [Polygon](../../graphics/Polygon/), [True](../../control-flow/True/), [DirichletCondition](../../numerical-calculus/DirichletCondition/), [NDSolve](../../numerical-calculus/NDSolve/), [SparseArray](../../data-structures/SparseArray/), [NDEigenvalues](../../numerical-calculus/NDEigenvalues/), [InterpolatingFunction](../../functional-programming/InterpolatingFunction/)

- Source: [`src/numerical_calculus/fem.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/fem.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_option_defaults.c`](https://github.com/stblake/mathilda/blob/main/tests/test_option_defaults.c)

## Notes & additional examples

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
