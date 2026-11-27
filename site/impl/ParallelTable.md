---
source: src/parallel.c
---
**Algorithm.** `builtin_paralleltable` (`HoldAll`, like `Table`) rebuilds the held call as `Table[body, iterators...]` with `rebuild_without_options`, dropping trailing option rules (`Method`, `DistributedContexts`, ...). The evaluator then evaluates the `Table`. The body and iterators reach `Table` still unevaluated, so iterator scoping, the auto-compiled and packed fast paths, and every other `Table` behaviour carry over unchanged.

**Data structures.** A new `Table` node holding copies of the held arguments.

**Complexity / limits.** The cost of the equivalent `Table`. Nothing runs in parallel, because Mathilda has no subkernels. A single positional argument is required; with none, the call stays unevaluated. `HoldAll`, `Protected`.
