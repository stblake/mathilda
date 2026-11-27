---
source:
  - src/sparse/sparse_builtins.c
  - src/core.c
---
**Algorithm.** `builtin_arrayq` accepts one to three arguments. `ArrayQ[e]` and `ArrayQ[e, patt]` require a full rectangular array: every leaf at the same depth and no List below it. For a plain nested List, `core_nest_dims` (uncapped depth) gives the rank and whether the nest is full. Other structures (`NDArray`, SparseArray, LinkedList, or a nest containing them) go through `array_shape`, which recurses with the `SP_MAX_RANK` cap. With `patt`, the rank must also satisfy `MatchQ[rank, patt]` (`depth_matches`). `ArrayQ[e, patt, test]` treats the parts at the chosen level as leaves, Lists included. An integer `patt` `n` requires `prefix_shape(e, n)`, and then `level_parts_pass` applies `test` to every level-`n` part. Any other `patt` is matched against `rect_depth(e)`, the deepest rectangular level, and the parts there must pass. A SparseArray hands its parts to `test` as Lists. A LinkedList is read element by element from an `ll_copy` snapshot (`ll_elem_view`), never converted to a List.

**Data structures.** Shapes are compared in fixed stack arrays of `int64_t` dimensions. `test` is called through the evaluator once per part, with early exit on the first failure.

**Complexity / limits.** `O(size)` for the shape check plus one `test` call per level part. `ArrayQ[{}]` is `True` (rank 1). An atom is `False`. The result is always `True` or `False`.
