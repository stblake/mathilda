---
source: src/list/setops.c
---
**Algorithm.** `builtin_intersectingq` reads an optional `SameTest` rule. Without a test, two int64 buffers (packed or typed LinkedList) go to `setop_packed`/`setop_ll_typed` and the answer is whether the intersection is non-empty. Otherwise both arguments are opened with `setops_open` (which also checks the heads agree, else `IntersectingQ::heads`); the default test fills an `LLIdxSet` hash set from `b` and probes each element of `a`, stopping at the first hit, and a custom test compares all pairs via `setops_test`.

**Data structures.** An `LLIdxSet` hash set over the second argument's elements; machine paths work on the raw buffers.

**Complexity / limits.** O(|a| + |b|) expected with the default test, O(|a| x |b|) test calls with a custom one.
