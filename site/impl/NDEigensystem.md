---
source: src/numerical_calculus/fem.c
---
**Algorithm.** `builtin_ndeigensystem` calls `fem_eigen`, the code of `NDEigenvalues`. The region is triangulated by Delaunay refinement, and quadratic finite elements turn the operator into the matrix problem `K x = lambda M x`. Shift-and-invert Krylov iteration finds the smallest eigenvalues and their vectors. The eigenvalues are extrapolated from three nested meshes by `fem_richardson`. The functions come from the finest mesh. Each one is scaled to norm 1 with a positive mean and returned as an `InterpolatingFunction`.

**Data structures.** An eigenfunction stores the nodes, the six-node triangles and the values at the nodes. `fem_interp_apply` finds the triangle of a point with a grid of buckets and evaluates the quadratic there. Derivatives up to order 2 are available, and the properties `"Domain"`, `"Coordinates"`, `"ValuesOnGrid"` and `"ElementMesh"`.

**Complexity / limits.** The cost is that of `NDEigenvalues`, plus one pass over the nodes for each function. Only machine precision, planar regions and homogeneous conditions are supported. A point outside the region is extrapolated with `InterpolatingFunction::femdmval`. The attribute is `Protected`.
