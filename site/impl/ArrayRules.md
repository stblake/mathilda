---
source:
  - src/sparse/sparse_builtins.c
  - src/sparse/sparse_build.c
---
**Algorithm.** `builtin_arrayrules` turns its argument into a SparseArray and then lists the explicit entries. A SparseArray is used as is. `ArrayRules[s, val]` rebuilds it as `SparseArray[s, dims, val]` so that `val` becomes the background. A List, `NDArray` or LinkedList goes through `to_sparse`, which evaluates `SparseArray[list]` (or `SparseArray[list, dims, val]` for the two-argument form). The dense builder stores only the entries that differ from the background. `array_rules` then walks the compressed pattern row by row (`rowptr`). For each stored entry it emits `position -> value` (`entry_position`, `sp_value_expr`), and it ends with the background rule `{_, …, _} -> bg`, one `Blank[]` per dimension.

**Data structures.** The SparseArray's CSR-style `SparsePattern` (`nrows`, `rowptr`, column indices) plus its value store. The output is a plain List of `Rule`s.

**Complexity / limits.** `O(size)` to build the sparse form from a dense argument, then `O(nnz)` to list the rules. Rules come in row-major position order. An all-background array gives only the background rule. The output is a List of rules, so it carries no packed or `NDArray` fast path.
