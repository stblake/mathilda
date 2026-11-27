---
source: src/numerical_calculus/fem.c
---
**Algorithm.** `DirichletCondition[u[x, y] == h, pred]` is an inert, `Protected` head with no builtin. The finite-element solvers read it. `fem_read_dirichlet` checks the form: it must be an `Equal` with `u[x, y]` itself on one side and a value free of `u` on the other. It stores the value `h` and the predicate `pred`. At assembly, `u` is fixed to `h` at every boundary node where `pred` evaluates to `True`, and also at the end vertices of every boundary edge whose midside node satisfies `pred`. So the condition holds on the closure of that part of the boundary, and the corners of a side selected by a strict predicate are fixed as well. The fixed values are moved to the right-hand side. When several conditions are given, the first one that holds at a node wins.

**Data structures.** Parallel arrays `dc_val[]` and `dc_pred[]` in `FemPde`, up to `FEM_MAXCOND` conditions. The predicates are evaluated per boundary node with `x` and `y` bound.

**Complexity / limits.** One predicate evaluation per boundary node per condition. `NDEigenvalues` and `NDEigensystem` accept only homogeneous values (`u == 0`). A malformed condition fails the solve with a `::femfail` message naming the reason. It is used only by `NDSolve`, `NDSolveValue`, `NDEigenvalues` and `NDEigensystem` over a planar region.
