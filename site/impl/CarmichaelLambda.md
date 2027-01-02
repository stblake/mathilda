---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_carmichaellambda` factors `|n|` and takes the least common multiple of the values at the prime powers. For an odd prime `p` the value at `p^k` is `p^(k-1) (p - 1)`. For 2, 4 and `2^k` with `k >= 3` it is 1, 2 and `2^(k-2)`, because the units modulo `2^k` are then not cyclic.

A 64-bit argument is handled by `ndint_carmichael_lambda_i64` in `src/ndinteger.c`, which factors in machine integers. When that declines, or the argument is larger, `df_factor_mpz` factors it with GMP integers and `mpz_lcm` combines the parts.

**Data structures.** Arrays of primes and exponents. The 64-bit helper is also the element kernel for packed arrays, `NDArray` arguments and `Compile[]`, so all of them agree with the scalar call.

**Complexity / limits.** The time is the time to factor `n`; everything after that is negligible. A number with two large prime factors is therefore slow. If the factorisation does not finish, the call stays unevaluated. `CarmichaelLambda[0]` is 0 and `CarmichaelLambda[1]` is 1. Attributes: `Listable`, `Protected`.
