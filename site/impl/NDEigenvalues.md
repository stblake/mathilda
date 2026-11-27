---
source:
  - src/numerical_calculus/fem.c
  - src/numerical_calculus/fem_mesh.c
  - src/numerical_calculus/fem_chol.c
references:
  - "J. R. Shewchuk, *Delaunay refinement algorithms for triangular mesh generation*, Comput. Geom. 22 (2002)."
  - "D. A. Dunavant, *High degree efficient symmetrical Gaussian quadrature rules for the triangle*, Int. J. Numer. Meth. Eng. 21 (1985)."
---
**Algorithm.** `builtin_ndeigenvalues` calls `fem_eigen(res, false)`. `fem_read_spec` reads the unknown `u[x, y]` and the region `{x, y} ∈ reg`. Each item of the equation list is either a `DirichletCondition`, read by `fem_read_dirichlet`, or the single operator. `fem_read_operator` decomposes the operator as `-∇·(c ∇u) + b·∇u + d u` by differentiating the residual with respect to each derivative of `u`. `c` must be constant, while `b` and `d` may vary in space. An eigenvalue problem requires homogeneous Dirichlet values and no `NeumannValue`. Otherwise the call fails with `::femfail` and the reason.

The mesh is built by Delaunay refinement (Ruppert's algorithm in `fem_mesh.c`) on quadratic P2 triangles, with midside nodes placed on curved boundaries. Element integrals use the 12-point Dunavant rule. `fem_eigen_solve` solves `K x = λ M x` by shift-and-invert Krylov iteration on `(K - σM)^-1 M`, using ARPACK or the native Krylov–Schur, with the sparse Cholesky of `fem_chol.c`. Each eigenvalue is then refined as a Rayleigh quotient. By default, three nested meshes are solved (a coarse mesh and two uniform refinements from `fem_mesh_refine`), and `fem_richardson` Romberg-extrapolates every eigenvalue over the error exponents 4 and 5.

**Data structures.** A `FemSpec` holds the region and mesh options, and a `FemPde` holds the operator coefficients and the Dirichlet values and predicates. The mesh is a node array plus P2 connectivity. The stiffness and mass matrices are CSR sparse (`Csr`), and the factorisation uses nested-dissection ordering.

**Complexity / limits.** The factorisation costs about O(n^1.5) for n unknowns, with `nnz(L) = O(n log n)`. The default finest mesh is `area/6000`, set by `"MaxCellMeasure"` in `Method`. The computation is machine precision only. `WorkingPrecision` is not an option and triggers `::woptx`. Only planar regions are supported: `Rectangle`, `Polygon`, `Triangle`, `Disk` and its sectors, and `Annulus`. The eigenvalues are returned in increasing order.
