---
source: src/parallel.c
---
**Algorithm.** `builtin_distributedefinitions` (`HoldAll`) would copy the definitions of its arguments to every subkernel. Mathilda has none, so it returns `{}` for any arguments without evaluating them. The definitions stay where they already are, in the only kernel, which is where `ParallelMap`, `ParallelTable` and the other parallel heads run.

**Data structures.** None: a fresh empty `List`.

**Complexity / limits.** O(1). Kept so that code written for a multi-kernel session runs unchanged. `HoldAll`, `Protected`.
