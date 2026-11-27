---
source:
  - src/funcprog.c
  - src/ndreduce.c
---
**Algorithm.** `builtin_signature` sorts an index array with `qsort` using `sig_cmp` (canonical `expr_compare` order, ties broken by position; an int64 LinkedList is gathered to raw words first). If any adjacent pair compares equal the answer is `0`; otherwise it counts the cycles of the sorting permutation with a `seen` map, and the sign is `(-1)^(n - cycles)`. A packed or `NDArray` vector goes to `ndred_signature` in `ndreduce.c`, which computes the same thing on the buffer.

**Data structures.** A `size_t` permutation array and a byte `seen` array; comparisons read the elements in place.

**Complexity / limits.** O(n log n) comparisons. An atom gives `Signature::normal`; lists of length 0 or 1 give `1`.
