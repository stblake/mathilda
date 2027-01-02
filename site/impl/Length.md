---
source: src/core.c
---
**Algorithm.** `builtin_length` returns the number of arguments stored in a compound expression, whatever its head. `Rational` and `Complex` numbers count as atoms and give 0, as do all other numbers, strings and symbols. Data held in a special representation reports its own length through the `length` entry of its operation table (`ds_ops`): the size of the first dimension for an `NDArray`, a packed list or a `SparseArray`, and the element count for a `LinkedList`.

**Complexity / limits.** Constant time in every case: nothing is traversed or unpacked. The argument is evaluated first, so the length is that of the result: `Length[a + a]` is the length of `2 a`. A call with any other number of arguments stays unevaluated. Attribute: `Protected`. For the sizes of all levels of an array use `Dimensions`; for the number of leaves, `LeafCount`.
