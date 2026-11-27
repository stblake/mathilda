---
source: src/core.c
---
**Algorithm.** No computation. `system_constants_init` (`src/core.c`) binds `$KernelCount` once at startup through `register_system_constant`, as ``expr_new_integer(0)``. That helper stores an OwnValue and sets `Protected`. Mathilda is a single standalone kernel with no notebook front end, no cloud and no parallel subkernels, so this is the value such a kernel reports. Packages read it to choose a code path.

**Data structures.** A single OwnValue in the symbol's `SymbolDef`. Reading it is one OwnValue lookup.

**Complexity / limits.** O(1). The value never changes during a session. `Protected` blocks assignment, so `Set` emits `Set::wrsym` and the constant keeps its value. Parallel functions see a count of `0` and evaluate serially.
