---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_perfectnumberq` tests the definition `DivisorSigma[1, n] == 2 n`. For a 64-bit `n` the divisor sum comes from `ndint_divisor_sigma_i64` in `src/ndinteger.c`. If that overflows, or `n` is larger, the number is factored by `df_factor_mpz` and the sum is the product of `(p^(e+1) - 1)/(p - 1)` over the prime powers `p^e` of `n`, in GMP integers. The product is compared with `2 n`.

The known form of the even perfect numbers is not used as a shortcut. Odd and even numbers are decided by the same computation, so an answer never rests on the unproved statement that no odd perfect number exists.

**Data structures.** The list of primes and exponents, and two GMP integers.

**Complexity / limits.** The time is the time to factor `n`, so a large number with no small factors can be slow. Nonpositive integers, non-integers and symbols return `False` at once. If the factorisation does not finish, the call stays unevaluated. Attributes: `Listable`, `Protected`.
