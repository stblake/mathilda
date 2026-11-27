---
source: src/core.c
---
**Algorithm.** `builtin_inverse_function` (`src/core.c`) applies only structural identities. `InverseFunction[Identity]` is `Identity`. `InverseFunction[InverseFunction[f]]` is `f`. `InverseFunction[Composition[f1, ..., fn]]` is `Composition[InverseFunction[fn], ..., InverseFunction[f1]]`. Anything else returns `NULL`, so the inverse stays symbolic. `builtin_composition` cancels an adjacent `f` / `InverseFunction[f]` pair to `Identity`. The `Solve` inverse-function machinery (`src/solve/solveinv.c`) builds on the inert form.

**Data structures.** Ordinary `Expr` trees. The composition rewrite allocates one temporary array of `n` wrapped inverses.

**Complexity / limits.** O(n) in the number of composed functions. There is no table of named inverses, so `InverseFunction[Sin]` does not become `ArcSin` and `InverseFunction[Exp][2]` stays unevaluated. `D` does not apply the inverse-function derivative rule.
