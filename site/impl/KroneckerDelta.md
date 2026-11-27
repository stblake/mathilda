---
source: src/special_functions/kroneckerdelta.c
---
**Algorithm.** `builtin_kroneckerdelta` returns 1 with no arguments, and treats one argument as `KroneckerDelta[n, 0]`. With two or more arguments, it compares every pair with `kd_pair`. Structurally identical arguments (`expr_eq`) are equal. Otherwise a pair is decided only when both sides are numbers or numeric quantities (`expr_is_numeric_quantity`, so `Pi` and `Sqrt[2]` count). For those, `Equal` is evaluated, and the pair is equal on `True`, unequal on `False`, and undecided otherwise. Any provably unequal pair gives 0. If every pair is equal the result is 1, and otherwise the call stays unevaluated. A symbolic pair that is not identical is never guessed.

**Data structures.** None beyond the argument array. Each `Equal` probe is a freshly built and freed `Expr`.

**Complexity / limits.** `O(n^2)` pair tests, each as costly as `Equal`. The attributes are `NumericFunction`, `Orderless` and `Protected`, without `Listable`, so a list argument is not a number and the call stays unevaluated. `KroneckerDelta` has no packed or `Compile[]` kernel.
