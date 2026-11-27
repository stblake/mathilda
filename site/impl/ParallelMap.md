---
source: src/parallel.c
---
**Algorithm.** Mathilda runs a single kernel with no subkernels (`$KernelCount` is `0`), so `builtin_parallelmap` gives `ParallelMap` its serial meaning. `rebuild_without_options` copies the call into `Map[f, expr]` or `Map[f, expr, levelspec]`, dropping trailing `Rule`/`RuleDelayed` options after the first two positional arguments. The evaluator then evaluates the `Map`. The first two arguments are always positional, so `ParallelMap[f, a -> b]` maps over the rule.

**Data structures.** A fresh `Map` node built from copies of the arguments, so the evaluator can release the original call.

**Complexity / limits.** Exactly the cost of `Map`, plus one shallow copy of the arguments. Options such as `DistributedContexts` and `Method -> "CoarsestGrained"` only steer how work would be split among subkernels, so they are ignored. A call with fewer than two arguments stays unevaluated. `Protected`.
