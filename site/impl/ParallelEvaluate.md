---
source: src/parallel.c
---
**Algorithm.** `ParallelEvaluate[expr]` evaluates `expr` on every parallel subkernel and gives the list of their results. Mathilda has none, so `builtin_parallelevaluate` returns the empty list `{}` for one or two arguments without ever evaluating `expr`: the head is `HoldFirst`, and the builtin never calls the evaluator on it. A second argument (a kernel list) is evaluated normally and ignored.

**Data structures.** None: the result is a fresh empty `List`.

**Complexity / limits.** O(1). Side effects in `expr` never happen, which is the faithful result for zero subkernels but differs from running `expr` once locally. More than two arguments is `ParallelEvaluate::argt` (from the arity table), and the call stays unevaluated. `HoldFirst`, `Protected`.
