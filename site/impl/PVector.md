---
source:
  - src/pvec_ops.c
  - src/pvec.c
  - src/ds_ops.c
references:
  - "P. Bagwell, Ideal hash trees, EPFL Technical Report (2001), and the persistent vector of Clojure (R. Hickey, 2007)."
---
**Algorithm.** `builtin_pvector` gives an empty vector for `PVector[]`. `PVector[v]` of a vector returns it unchanged, since a persistent vector is immutable. Otherwise it calls `pvec_make`, which builds a vector by `pv_push` from a List. A rank-1 `int64`/`float64` `NDArray` is copied into typed leaves (`pv_push_i64`, `pv_push_real`), and another packed List goes through its nested-List form. Any other argument stays unevaluated. Operations reach the vector in two ways. Native operations come through the `ROW_PVEC` registry row in `ds_ops.c` (`ds_native`): Part, Length, Append, Most, Rest, Part assignment and the rest, with no materialisation. Other heads go through `pvec_gate`. Structure-preserving heads in its table (`Map`, `Select`, `Take`, `Sort`, `Join`, …) and `Listable` arithmetic run on the List form and wrap the answer back into a `PVector` (`wrap_result`). Reductions and queries (`Total`, `Max`, `Count`, `Position`, …) answer as for the List.

**Data structures.** A 32-way trie (`PV_BITS = 5`, `PV_WIDTH = 32`): `PVec { count, shift, root, tail }`, with refcounted `PNode`s and the rightmost partial leaf kept outside the trie as `tail`, so an append touches one small array. Every slot is one 8-byte word (`int64_t`, `double`, `Expr*` or a child pointer). Storage stays unboxed (`PV_I64`, `PV_REAL`) while every element is a machine integer or real. Updates use path copying: a node with refcount 1 is edited in place, and a shared node is copied first. That makes an old version free to keep, and lets `AppendTo` on an unshared vector update in place.

**Complexity / limits.** `v[[i]]`, `Append[v, x]` and `v[[i]] = x` are `O(log32 n)`, effectively constant. `Map`, `Select`, `Sort` and similar heads pass through a List, so they are `O(n)`. It prints as `PVector[<n>]`. `Compile[]` lowers a `PVector` Module local or argument with `Length`, `Part`, `First`, `Last`, `Total`, `Normal`, `Append`, `AppendTo`, `Most` and `v[[i]] = x`.
