---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_stirlings2` calls `stirling_builtin` with the second-kind flag. Small answers come from `ndint_stirling2_i64` in `src/ndinteger.c`, which runs the recurrence `S(i, j) = j S(i-1, j) + S(i-1, j-1)` in 64-bit integers, restricted to the band of columns that `S(n, k)` depends on. Each step is checked for overflow. No entry of the band exceeds the answer, so an overflow means that the answer needs more than 64 bits.

In that case, and when `n - k` is above 4096, `stirling_mpz` switches to the explicit sum `S(n, k) = (1/k!) Sum (-1)^j Binomial[k, j] (k - j)^n` over `j = 0..k`, in GMP integers. Each binomial comes from the one before by an exact division, and the final division by `k!` is exact too. The sum alternates, which does no harm in exact arithmetic.

**Data structures.** Two rows of `n - k + 1` 64-bit integers for the band; a handful of GMP integers for the sum. The 64-bit helper also serves packed arrays and `Compile[]`.

**Complexity / limits.** The band takes about `n (n - k)` steps. The sum takes `k + 1` powers with exponent `n`. `n` above 1000000 is declined when the 64-bit path does not apply, and the call stays unevaluated, as it does for negative or symbolic arguments. Attributes: `Listable`, `Protected`.
