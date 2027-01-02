---
source: src/arithmetic.c
---
**Algorithm.** `builtin_subtract` takes exactly two arguments and returns `Plus[a, Times[-1, b]]`. It does no arithmetic itself: the evaluator then evaluates the sum with `builtin_plus` and `builtin_times`, which fold numbers, collect like terms and sort. That is why no result contains the head `Subtract`, and why the operator form `a - b`, which the parser writes as the same sum, behaves identically.

**Complexity / limits.** Constant work before the sum is evaluated. A call with any other number of arguments stays unevaluated. Exact numbers stay exact, and one machine number makes the result a machine number. `Infinity - Infinity` is `Indeterminate`. Attributes: `Listable`, `NumericFunction`, `Protected`; packed arrays and `NDArray` arguments are subtracted on their buffers by the `Plus` and `Times` kernels.
