---
source: src/list/setops.c
---
**Algorithm.** `builtin_duplicatefreeq` with the default test: a packed int64 `NDArray` is deduplicated on its buffer (`setop_packed_delete_duplicates`) and compared by length; a typed LinkedList likewise via `dedup_ll_machine`; anything else is opened as a sequence (`llq_open`) and inserted into an `LLIdxSet` hash set, stopping at the first element already present. With a test it compares every pair with `same_test_equal`.

**Data structures.** An index hash set (`LLIdxSet`) over element positions, keyed by `expr_hash` of the peeked elements; machine buffers use the integer set operations.

**Complexity / limits.** O(n) expected with the default test, O(n^2) test calls with a custom one.
