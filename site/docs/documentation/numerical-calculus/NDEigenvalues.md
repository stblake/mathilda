# NDEigenvalues

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NDEigenvalues[{op, DirichletCondition[u[x, y] == 0, pred], ...}, u[x, y], {x, y} ∈ reg, n]`**

gives the n smallest eigenvalues of the linear operator op (e.g. -Laplacian\[u\[x, y\], {x, y}\]) on the region reg (Rectangle, Polygon, Triangle, Disk or a sector, Annulus), by quadratic finite elements. Edges without a DirichletCondition have the natural (zero Neumann) condition. Method -\> {"PDEDiscretization" -\> {"FiniteElement", {"MeshOptions" -\> {"MaxCellMeasure" -\> a}}}} sets the largest triangle area. The eigenvalues are Richardson-extrapolated over the mesh and its two uniform coarsenings; the sub-option "Extrapolation" -\> False solves on the one mesh.

## Examples (9)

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

### Applications (6)

The Dirichlet square: m^2 + n^2 = 2, 5, 5, 8

```mathematica
In[4]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Rectangle[{0, 0}, {Pi, Pi}], 4], 0.001]
Out[4]= {2.0, 5.0, 5.0, 8.0}
```

The unit disk; the first value is BesselJZero[0, 1]^2

```mathematica
In[5]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Disk[], 3], 0.001]
Out[5]= {5.783, 14.682, 14.682}
```

With no DirichletCondition the boundary is natural, giving the Neumann spectrum 0, Pi^2, Pi^2

```mathematica
In[6]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}]}, u[x, y], {x, y} \[Element] Rectangle[], 3], 0.001]
Out[6]= {0.0, 9.87, 9.87}
```

Clamped on one side only: (Pi/2)^2 and (Pi/2)^2 + Pi^2

```mathematica
In[7]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u[x, y], {x, y} \[Element] Rectangle[], 2], 0.001]
Out[7]= {2.467, 12.337}
```

A potential term shifts the spectrum by 10

```mathematica
In[8]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}] + 10 u[x, y], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Rectangle[{0, 0}, {Pi, Pi}], 2], 0.001]
Out[8]= {12.0, 15.0}
```

The L-shaped membrane, with a graded mesh at the re-entrant corner

```mathematica
In[9]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}], 1], 0.001]
Out[9]= {9.64}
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

**Algorithm.** `builtin_ndeigenvalues` calls `fem_eigen(res, false)`. `fem_read_spec` reads the unknown `u[x, y]` and the region `{x, y} ∈ reg`. Each item of the equation list is either a `DirichletCondition`, read by `fem_read_dirichlet`, or the single operator. `fem_read_operator` decomposes the operator as `-∇·(c ∇u) + b·∇u + d u` by differentiating the residual with respect to each derivative of `u`. `c` must be constant, while `b` and `d` may vary in space. An eigenvalue problem requires homogeneous Dirichlet values and no `NeumannValue`. Otherwise the call fails with `::femfail` and the reason.

The mesh is built by Delaunay refinement (Ruppert's algorithm in `fem_mesh.c`) on quadratic P2 triangles, with midside nodes placed on curved boundaries. Element integrals use the 12-point Dunavant rule. `fem_eigen_solve` solves `K x = λ M x` by shift-and-invert Krylov iteration on `(K - σM)^-1 M`, using ARPACK or the native Krylov–Schur, with the sparse Cholesky of `fem_chol.c`. Each eigenvalue is then refined as a Rayleigh quotient. By default, three nested meshes are solved (a coarse mesh and two uniform refinements from `fem_mesh_refine`), and `fem_richardson` Romberg-extrapolates every eigenvalue over the error exponents 4 and 5.

**Data structures.** A `FemSpec` holds the region and mesh options, and a `FemPde` holds the operator coefficients and the Dirichlet values and predicates. The mesh is a node array plus P2 connectivity. The stiffness and mass matrices are CSR sparse (`Csr`), and the factorisation uses nested-dissection ordering.

**Complexity / limits.** The factorisation costs about O(n^1.5) for n unknowns, with `nnz(L) = O(n log n)`. The default finest mesh is `area/6000`, set by `"MaxCellMeasure"` in `Method`. The computation is machine precision only. `WorkingPrecision` is not an option and triggers `::woptx`. Only planar regions are supported: `Rectangle`, `Polygon`, `Triangle`, `Disk` and its sectors, and `Annulus`. The eigenvalues are returned in increasing order.

**Attributes:** `Protected`.

## References

**See also:** [NDEigensystem](../../numerical-calculus/NDEigensystem/), [DirichletCondition](../../numerical-calculus/DirichletCondition/), [NeumannValue](../../numerical-calculus/NeumannValue/)

- J. R. Shewchuk, *Delaunay refinement algorithms for triangular mesh generation*, Comput. Geom. 22 (2002).
- D. A. Dunavant, *High degree efficient symmetrical Gaussian quadrature rules for the triangle*, Int. J. Numer. Meth. Eng. 21 (1985).
- Source: [`src/numerical_calculus/fem.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/fem.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_option_defaults.c`](https://github.com/stblake/mathilda/blob/main/tests/test_option_defaults.c)

## Notes & additional examples

### Notes

- The operator is any linear second-order operator `-∇·(c ∇u) + b·∇u + d u` with constant
  `c`. The result is the `n` smallest eigenvalues, in increasing order.
- Boundary parts without a `DirichletCondition` have the natural zero-flux condition. An
  eigenvalue problem needs homogeneous values (`u[x, y] == 0`) and no `NeumannValue`.
- The eigenvalues are Richardson-extrapolated over three nested meshes. Use
  `Method -> {"FiniteElement", "Extrapolation" -> False}` for a single mesh.
- Machine precision only. Attributes: `Protected`. See also: `NDEigensystem`, `NDSolve`,
  `DirichletCondition`.
