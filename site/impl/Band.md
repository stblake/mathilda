---
source:
  - src/sparse/sparse_build.c
  - src/sparse/sparse_builtins.c
---
**Algorithm.** `Band` has no evaluation rule of its own. `sparse_init` only marks it `Protected`, so `Band[...]` is an inert specification that stays as written. `SparseArray` interprets it when it reads its rules. `put_band` in `src/sparse/sparse_build.c` handles `Band[start] -> v`, `Band[start, end] -> v` and `Band[start, end, step] -> v`. A negative start or end index counts from the end of that dimension. The step defaults to `1` in each dimension, and the end defaults to the far edge. The value depth (`value_depth`) chooses the mode. A scalar fills every position from `start` by `step` until it leaves the array or passes `end`. A vector places its elements in sequence. When it runs out of positions, `msg_bndtr` reports `SparseArray::bndtr` and drops the rest. A block of rank `r` (or a list of such blocks) is placed as a subblock at `start`, with successive blocks continuing down the diagonal. When `SparseArray` gets no dimensions, its dimension inference also counts the extent of the Bands.

**Data structures.** Positions go straight into the builder's coordinate list (`sp_coo_push_expr` / `push_value`), which `SparseArray` then compresses into its row-pointer pattern. Nothing is stored on the `Band` expression.

**Complexity / limits.** `O(number of positions written)`. Only integer start/end/step vectors of the array's rank are accepted. Anything else is a `::posd`-style specification error. `Automatic` is not accepted as an end. The separate string `"Band"` that a `LinearSolveFunction` may report as its factor backend is unrelated to this symbol.
