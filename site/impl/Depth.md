---
source: src/core.c
---
**Algorithm.** `builtin_depth` validates that every argument after the first is an option rule (else `Depth::nonopt`), reads `Heads -> True`, and calls `get_expr_depth_ex`. That function uses `depth_leaf` to settle atoms (depth 1, including `Rational` and `Complex`), typed LinkedList/payload sequences (via `ds_each`) and empty containers, then walks function nodes with an explicit stack of `DepthFrame {e, next, max_d, assoc}`, taking each frame's maximum child depth plus one as it pops. With `Heads -> True` the head is visited as an extra child; associations are walked through their values (`struct_part`).

**Data structures.** A heap-allocated `DepthFrame` stack that doubles on demand, so no C recursion is used.

**Complexity / limits.** O(size of the expression) time, O(depth) memory. Deeply nested input such as `Nest[List, 1, 200000]` is safe.
