---
source: src/numerical_calculus/fem.c
references:
  - "J. R. Shewchuk, Delaunay refinement algorithms for triangular mesh generation, Comput. Geom. 22 (2002) 21-74."
  - "D. A. Dunavant, High degree efficient symmetrical Gaussian quadrature rules for the triangle, Int. J. Numer. Meth. Eng. 21 (1985) 1129-1148."
---
**Algorithm.** `builtin_ndeigenvalues` calls `fem_eigen`. `fem_read_operator` finds the coefficients of the operator by differentiating it with respect to `u` and its derivatives. The region is triangulated by Delaunay refinement, with smaller triangles near sharp inner corners. Quadratic elements, with curved edges on circles, give the matrix problem `K x = lambda M x`. `fem_eigen_solve` solves it by shift-and-invert Krylov iteration and improves each value as a Rayleigh quotient. By default this is done on three nested meshes, and `fem_richardson` extrapolates the values.

**Data structures.** A list of nodes with six-node triangles, and sparse matrices in compressed rows. The symmetric matrix is factored by a Cholesky method with nested dissection. An operator with first derivatives needs a sparse LU factorization.

**Complexity / limits.** The factorization costs about `n^1.5` for `n` nodes. The finest mesh has triangles of at most 1/6000 of the area. Without extrapolation the default is 1/1500. Only machine precision is available. Conditions must be homogeneous, and `NeumannValue` is not accepted. Failures give `NDEigenvalues::femfail` with a reason. The attribute is `Protected`.
