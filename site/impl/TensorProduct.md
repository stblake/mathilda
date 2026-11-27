---
source: src/linalg/tensorproduct.c
---
**Algorithm.** `builtin_tensorproduct` handles the trivial cases first: `TensorProduct[]` is `1` and `TensorProduct[t]` is `t`. It then classifies each factor. `is_array` accepts a List, `NDArray`, SparseArray or LinkedList. `is_number` accepts a number or an exact numeric quantity such as `Pi`. Any other factor, such as a bare symbol, leaves the call unevaluated as a formal product. When every factor is a number, the result is their `Times`. Otherwise the numeric factors are multiplied into one scalar, and the arrays are folded left to right with `outer2`, which evaluates `Outer[Times, acc, next]`. The scalar is then applied with `Times`. If any factor was a SparseArray, the result is converted with `SparseArray`.

**Data structures.** No storage of its own: the outer product is the buffer-aware, sparse-native `Outer`. A packed or SparseArray factor therefore never goes through boxed Lists here. `ndla_tensorproduct` is the two-array entry used by the `NDArray` surface and by `Compile[]` (`ND_FN2S`, rank rule `R2_OUTER`).

**Complexity / limits.** The output has `Π size(t_i)` entries, with one multiply per entry. The rank is the sum of the factor ranks. The head is `Flat` and `OneIdentity`, so nested products flatten before the builtin sees them.
