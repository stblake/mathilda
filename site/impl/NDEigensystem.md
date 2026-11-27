---
source:
  - src/numerical_calculus/fem.c
  - src/numerical_calculus/fem_mesh.c
---
**Algorithm.** `builtin_ndeigensystem` calls `fem_eigen(res, true)`, the same pipeline as `NDEigenvalues`. It reads the operator and the `DirichletCondition` items, builds a Delaunay-refined P2 mesh, and solves `K x = λ M x` by shift-and-invert Krylov iteration with a Rayleigh-quotient refinement. The eigenvalues are Richardson-extrapolated over three nested meshes (`fem_richardson`). The eigenvectors are taken from the finest level. Each one is normalised to unit `L²` norm with a positive mean, and wrapped as `InterpolatingFunction[domain, NDSolve`FEM`MeshFunction[mesh, values]]`. Given the unknown as `u[x, y]`, the result holds `InterpolatingFunction[...][x, y]`. Given the bare symbol `u`, it holds the function objects.

**Data structures.** The mesh function stores the node coordinates, the P2 elements and the curved-edge flags, together with the nodal values. `fem_interp_apply` evaluates it by locating the point in its triangle with a bucket grid, inverting the isoparametric map by Newton's method on curved elements. It supports `Derivative[i, j]` up to total order 2, and the properties `"Domain"`, `"Coordinates"`, `"ValuesOnGrid"` and `"ElementMesh"`. `fem_nintegrate` integrates such functions over their own region element by element.

**Complexity / limits.** The cost is that of `NDEigenvalues` plus O(n) per eigenvector for normalisation. The computation is machine precision only, on planar regions, with homogeneous Dirichlet conditions. A point outside the mesh is extrapolated from the nearest element with `InterpolatingFunction::femdmval`.
