# NeumannValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NeumannValue[g, pred]`**

represents the flux n . (c grad u) = g on the parts of the boundary where pred is True: op u == f + NeumannValue\[g, pred\] in NDSolve over a region. g may be linear in u (a Robin condition). Boundaries with neither condition have zero flux.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= s = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == NeumannValue[1, x == 1], DirichletCondition[u[x, y] == 0, x == 0]}, u, {x, y} ∈ Rectangle[]]; Round[{s[1, 0.5], s[0.5, 0.5]}, 0.0001]
Out[1]= {1.0, 0.5}

In[2]:= r = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == NeumannValue[2 - u[x, y], x == 1], DirichletCondition[u[x, y] == 0, x == 0]}, u, {x, y} ∈ Rectangle[]]; Round[r[1, 0.5], 0.0001]
Out[2]= 1.0
```

### Applications (5)

Unit flux in at x = 1, clamped at x = 0

```mathematica
In[3]:= s = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == NeumannValue[1, x == 1], DirichletCondition[u[x, y] == 0, x == 0]}, u, {x, y} \[Element] Rectangle[]];
```

The solution is u = x

```mathematica
In[4]:= Round[{s[1, 0.5], s[0.5, 0.5]}, 0.0001]
Out[4]= {1.0, 0.5}
```

A Robin condition: the flux depends on u

```mathematica
In[5]:= r = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == NeumannValue[2 - u[x, y], x == 1], DirichletCondition[u[x, y] == 0, x == 0]}, u, {x, y} \[Element] Rectangle[]];
```

The solution is a x with a = 2 - a, so its value at x = 1 is 1

```mathematica
In[6]:= Round[r[1, 0.5], 0.0001]
Out[6]= 1.0
```

Inert on its own

```mathematica
In[7]:= NeumannValue[1, x == 1]
Out[7]= NeumannValue[1, x == 1]
```

## Implementation notes

**Algorithm.** `NeumannValue[g, pred]` is an inert, `Protected` head. It appears inside the equation of a finite-element `NDSolve` as `op u == f + NeumannValue[g, pred]`. `fem_read_operator` collects the distinct `NeumannValue` subexpressions of the residual, reads each one's constant multiplier from the coefficient expansion, and requires `g` to be linear in `u`. A `g` linear in `u` is a Robin condition. At assembly, every boundary edge whose midpoint satisfies `pred` contributes `s ∫ (g0 + g1 u) v` to the weak form, integrated by 5-point Gauss–Legendre along the edge. This imposes the flux `n·(c ∇u) = g` there. Every other boundary edge without a Dirichlet condition keeps the natural zero-flux condition.

**Data structures.** The terms are stored on `FemPde` as `g0` and `g1` field expressions with the predicate and the sign or factor `s`. They are evaluated at the edge quadrature points.

**Complexity / limits.** O(boundary edges × 5) evaluations. `g` must be linear in `u`, the factor in front of the term must be a numeric constant, and the predicate must evaluate to `True` or `False`. Otherwise the solve fails with `::femfail`. A `NeumannValue` is not allowed in an eigenvalue operator, and `NDEigenvalues` stays unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [NDSolve](../../numerical-calculus/NDSolve/), [DirichletCondition](../../numerical-calculus/DirichletCondition/), [Protected](../../expression-information/Protected/)

- Source: [`src/numerical_calculus/fem.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/fem.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_fem_evolution.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem_evolution.c)

## Notes & additional examples

### Notes

- `NeumannValue[g, pred]` imposes the outward flux `n·(c ∇u) = g` on the boundary edges
  whose midpoint satisfies `pred`. It is written as a source term on the right-hand side of
  the equation.
- `g` may be linear in `u`, which gives a Robin condition. Boundary parts with neither
  condition have zero flux.
- It is not accepted in `NDEigenvalues` or `NDEigensystem`, which then stay unevaluated.
- Attributes: `Protected`. See also: `DirichletCondition`, `NDSolveValue`.
