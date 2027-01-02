# NDEigenvalues

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NDEigenvalues[{op, DirichletCondition[u[x, y] == 0, pred], ...}, u[x, y], {x, y} ∈ reg, n]`**

gives the n smallest eigenvalues of the linear operator op (e.g. -Laplacian\[u\[x, y\], {x, y}\]) on the region reg (Rectangle, Polygon, Triangle, Disk or a sector, Annulus), by quadratic finite elements. Edges without a DirichletCondition have the natural (zero Neumann) condition. Method -\> {"PDEDiscretization" -\> {"FiniteElement", {"MeshOptions" -\> {"MaxCellMeasure" -\> a}}}} sets the largest triangle area. The eigenvalues are Richardson-extrapolated over the mesh and its two uniform coarsenings; the sub-option "Extrapolation" -\> False solves on the one mesh.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} ∈ Rectangle[{0, 0}, {Pi, Pi}], 4], 0.001]
Out[1]= {2.0, 5.0, 5.0, 8.0}

In[2]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}]}, u[x, y], {x, y} ∈ Rectangle[], 3], 0.001]
Out[2]= {0.0, 9.87, 9.87}

In[3]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} ∈ Disk[], 1], 0.001]
Out[3]= {5.783}
```

### Applications (8)

A square membrane with a fixed edge: m^2 + n^2

```mathematica
In[4]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]], 4]
Out[4]= {2.0, 5.0, 5.0, 8.0}
```

A round drum

```mathematica
In[5]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Disk[]], 3]
Out[5]= {5.78319, 14.682, 14.682}
```

The exact first value for the drum

```mathematica
In[6]:= N[BesselJZero[0, 1]^2]
Out[6]= 5.78319
```

Fixed on one side only: Pi^2/4 and 5 Pi^2/4

```mathematica
In[7]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u[x, y], Element[{x, y}, Rectangle[]], 2]
Out[7]= {2.4674, 12.337}
```

A free edge: 0, Pi^2, Pi^2

```mathematica
In[8]:= Chop[NDEigenvalues[{-Laplacian[u[x, y], {x, y}]}, u[x, y], Element[{x, y}, Rectangle[]], 3], 10^-6]
Out[8]= {0, 9.8696, 9.8696}
```

The energy levels of a quantum oscillator

```mathematica
In[9]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}] + 100 (x^2 + y^2) u[x, y], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Disk[{0, 0}, 2]], 3]
Out[9]= {20.0, 40.0, 40.0}
```

An L-shaped region

```mathematica
In[10]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}]], 1]
Out[10]= {9.63973}
```

One coarse mesh: fast and less accurate

```mathematica
In[11]:= NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], Element[{x, y}, Rectangle[]], 2, Method -> {"FiniteElement", "Extrapolation" -> False, "MeshOptions" -> {"MaxCellMeasure" -> 0.01}}]
Out[11]= {19.7412, 49.3847}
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

**Algorithm.** `builtin_ndeigenvalues` calls `fem_eigen`. `fem_read_operator` finds the coefficients of the operator by differentiating it with respect to `u` and its derivatives. The region is triangulated by Delaunay refinement, with smaller triangles near sharp inner corners. Quadratic elements, with curved edges on circles, give the matrix problem `K x = lambda M x`. `fem_eigen_solve` solves it by shift-and-invert Krylov iteration and improves each value as a Rayleigh quotient. By default this is done on three nested meshes, and `fem_richardson` extrapolates the values.

**Data structures.** A list of nodes with six-node triangles, and sparse matrices in compressed rows. The symmetric matrix is factored by a Cholesky method with nested dissection. An operator with first derivatives needs a sparse LU factorization.

**Complexity / limits.** The factorization costs about `n^1.5` for `n` nodes. The finest mesh has triangles of at most 1/6000 of the area. Without extrapolation the default is 1/1500. Only machine precision is available. Conditions must be homogeneous, and `NeumannValue` is not accepted. Failures give `NDEigenvalues::femfail` with a reason. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [NDEigensystem](../../numerical-calculus/NDEigensystem/), [Protected](../../expression-information/Protected/), [Method](../../expression-information/Method/), [DirichletCondition](../../numerical-calculus/DirichletCondition/), [NeumannValue](../../numerical-calculus/NeumannValue/)

- J. R. Shewchuk, Delaunay refinement algorithms for triangular mesh generation, Comput. Geom. 22 (2002) 21-74.
- D. A. Dunavant, High degree efficient symmetrical Gaussian quadrature rules for the triangle, Int. J. Numer. Meth. Eng. 21 (1985) 1129-1148.
- Source: [`src/numerical_calculus/fem.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/fem.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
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

- The form is `NDEigenvalues[{operator, conditions}, u[x, y], Element[{x, y}, region], n]`. The `n` smallest eigenvalues are given in increasing order.
- The operator must be linear and of second order, with constant coefficients in the second derivatives. The other coefficients can depend on `x` and `y`.
- A part of the boundary without a `DirichletCondition` is free: no flux crosses it. The value in a condition must be `0`.
- Regions are planar: `Rectangle`, `Polygon`, `Triangle`, `Disk` and its sectors, `Annulus`. An interval is not accepted.
- Only machine precision is available.
- See also `NDEigensystem`, `NDSolveValue`, `DirichletCondition`, `Eigenvalues`.
