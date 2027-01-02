---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_stirlings1` calls `stirling_builtin` with the first-kind flag. Both ranges of sizes use the triangle recurrence for the unsigned numbers, `|s(i, j)| = (i - 1) |s(i-1, j)| + |s(i-1, j-1)|`, and apply the sign `(-1)^(n-k)` at the end. Only the band of entries that `s(n, k)` depends on is computed: in row `i` the columns from `max(0, k - (n - i))` to `min(i, k)`.

`ndint_stirling1_i64` in `src/ndinteger.c` runs the recurrence in 64-bit integers with overflow checks. Every entry of the band is at most the answer in size, so an overflow on the way means that the answer itself does not fit. In that case, and when `n - k` is above 4096, `stirling_mpz` runs the same band in GMP integers.

**Data structures.** Two rows of `n - k + 1` integers, swapped after each step. The 64-bit helper is also the element kernel for packed arrays and `Compile[]`, so those give the same values as the scalar call.

**Complexity / limits.** About `n (n - k)` multiplications by small integers. `k > n` gives 0 and `k = n` gives 1 at once. The GMP path declines `n` above 1000000, and the call then stays unevaluated, as it does for negative or symbolic arguments. Attributes: `Listable`, `Protected`.
