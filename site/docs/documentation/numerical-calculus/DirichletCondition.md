# DirichletCondition

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DirichletCondition[u[x, y] == h, pred]`**

represents the boundary condition u = h on the parts of the boundary where pred is True (and their end points), in NDSolve, NDEigenvalues and NDEigensystem over a region.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Round[NDSolveValue[{-Laplacian[u[x, y], {x, y}] == 0, DirichletCondition[u[x, y] == x, True]}, u, {x, y} ∈ Rectangle[]][0.3, 0.7], 0.0001]
Out[1]= 0.3

In[2]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u[x, y], {x, y} ∈ Rectangle[], 2], 0.001]
Out[2]= {2.467, 12.337}
```

### Applications (5)

Inert on its own

```mathematica
In[3]:= DirichletCondition[u[x, y] == 0, True]
Out[3]= DirichletCondition[u[x, y] == 0, True]
```

Harmonic, with boundary values u = x

```mathematica
In[4]:= s = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == 0, DirichletCondition[u[x, y] == x, True]}, u, {x, y} \[Element] Rectangle[]];
```

The solution is u = x itself

```mathematica
In[5]:= Round[s[0.3, 0.7], 0.0001]
Out[5]= 0.3
```

A predicate picks the side x == 0; the other sides stay natural

```mathematica
In[6]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u[x, y], {x, y} \[Element] Rectangle[], 2], 0.001]
Out[6]= {2.467, 12.337}
```

Clamped on both circles of an annulus

```mathematica
In[7]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} \[Element] Annulus[{0, 0}, {1/2, 1}], 1], 0.001]
Out[7]= {39.013}
```

## Implementation notes

**Algorithm.** `DirichletCondition[u[x, y] == h, pred]` is an inert, `Protected` head with no builtin. The finite-element solvers read it. `fem_read_dirichlet` checks the form: it must be an `Equal` with `u[x, y]` itself on one side and a value free of `u` on the other. It stores the value `h` and the predicate `pred`. At assembly, `u` is fixed to `h` at every boundary node where `pred` evaluates to `True`, and also at the end vertices of every boundary edge whose midside node satisfies `pred`. So the condition holds on the closure of that part of the boundary, and the corners of a side selected by a strict predicate are fixed as well. The fixed values are moved to the right-hand side. When several conditions are given, the first one that holds at a node wins.

**Data structures.** Parallel arrays `dc_val[]` and `dc_pred[]` in `FemPde`, up to `FEM_MAXCOND` conditions. The predicates are evaluated per boundary node with `x` and `y` bound.

**Complexity / limits.** One predicate evaluation per boundary node per condition. `NDEigenvalues` and `NDEigensystem` accept only homogeneous values (`u == 0`). A malformed condition fails the solve with a `::femfail` message naming the reason. It is used only by `NDSolve`, `NDSolveValue`, `NDEigenvalues` and `NDEigensystem` over a planar region.

**Attributes:** `Protected`.

## References

**See also:** [NDSolve](../../numerical-calculus/NDSolve/), [NDSolveValue](../../numerical-calculus/NDSolveValue/), [NDEigenvalues](../../numerical-calculus/NDEigenvalues/), [NDEigensystem](../../numerical-calculus/NDEigensystem/), [True](../../control-flow/True/), [Protected](../../expression-information/Protected/)

- Source: [`src/numerical_calculus/fem.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/fem.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_fem_evolution.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem_evolution.c)
- Tests: [`tests/test_nint_osc.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint_osc.c)

## Notes & additional examples

### Notes

- `DirichletCondition[u[x, y] == h, pred]` fixes `u = h` on the boundary where `pred` is
  `True`. `True` selects the whole boundary.
- The condition also fixes the end points of the selected boundary part, so a strict
  predicate still clamps the corners of its sides.
- Boundary parts with no `DirichletCondition` have the natural zero-flux condition. Use
  `NeumannValue` for a nonzero flux.
- Eigenvalue problems require homogeneous values. Attributes: `Protected`.
- See also: `NeumannValue`, `NDSolveValue`, `NDEigenvalues`.
