---
source:
  - src/sparse/sparse_builtins.c
---
**Algorithm.** `builtin_arraydepth` takes exactly one argument. A SparseArray answers its stored rank and an `NDArray` its `ndarray.rank`, both in `O(1)`. For any other expression it evaluates `Dimensions[expr]`, which gives the prefix shape of a possibly ragged nest under any head (not only `List`), and returns its length. An atom gives `0`. There is one correction afterwards: if the part reached by descending `depth` levels is itself a SparseArray or `NDArray`, the depth is raised to `rect_depth(e)`. `rect_depth` walks `prefix_shape` one level at a time, so a List of equal-shape SparseArrays counts through them.

**Data structures.** No storage. The `Dimensions` result is read and freed, and `prefix_shape` checks shapes level by level into a stack array of at most `SP_MAX_RANK` dimensions.

**Complexity / limits.** `O(size)` for a boxed nest (one `Dimensions` walk) and `O(1)` for buffers and SparseArrays. A ragged nest reports the deepest level at which all parts agree: `{{1, 2}, {3}}` has depth 1. The head registers with `Protected` only.
