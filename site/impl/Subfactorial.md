---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_subfactorial` uses the recurrence `!n = n · !(n-1) + (-1)^n` with `!0 = 1`. For `n <= 20` the value fits in 64 bits and `ndint_subfactorial_i64` in `src/ndinteger.c` runs the loop in machine integers. For larger `n` the same loop runs on one GMP integer, multiplying by `k` and then adding or subtracting 1. The rounding formula `n!/E` is not used, so no approximate arithmetic is involved.

**Data structures.** One accumulator. The 64-bit helper is also registered as the element kernel, so packed arrays, `NDArray` arguments and `Compile[]` return the same integers as the scalar call; an element whose value needs more than 64 bits goes to the exact path.

**Complexity / limits.** `n` multiplications of a growing integer by a small one, so the time is roughly quadratic in `n` for large `n`. `n` above `2^30 - 1` is declined. Negative integers, rationals, reals and symbols are left unevaluated: there is no continuation to other numbers. Attributes: `Listable`, `NumericFunction`, `Protected`.
