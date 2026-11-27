---
source:
  - src/facint.c
  - src/ndinteger.c
---
**Algorithm.** `builtin_primepowerq` (`src/facint.c`) parses an optional `GaussianIntegers -> v` with `ppq_parse_option`, which emits `nonopt`, `optx` or `opttfa` for a malformed option. A packed or visible int64 buffer is answered in one pass by `ndint_prime_power_predicate` (`src/ndinteger.c`). An inexact number issues `PrimePowerQ::exact` and stays unevaluated. A machine integer goes straight to `mth_prime_power_base_u64` on `|n|`:

1. For even `n`, test for a single set bit.
2. Trial-divide by the odd primes below 64. A hit strips that prime and checks that `1` is left.
3. Run one deterministic Miller–Rabin test (`fi_u64_is_prime`).
4. If `n` is composite, try exact `k`-th roots for `k` in `{2, 3, 5, 7}` (`u64_iroot`) and go round again with the root.

Bignums use `mth_prime_power_base_mpz`:

1. Trial-divide by the primes below `2^10`.
2. Reduce to the primitive root with `ppq_primitive_root` (FLINT `fmpz_is_perfect_power`, or GMP `mpz_perfect_power_p` and `mpz_root`).
3. Run one primality test on that root.

Rationals and Gaussian rationals go through `ppq_exact`, which replaces a non-integral `z` by `1/z`. A Gaussian integer (or `GaussianIntegers -> True`) is tested by `gaussian_prime_power` on its norm and axis structure.

**Data structures.** GMP `mpz_t`/`mpq_t` for the exact path and `uint64_t` for the machine path. There is a static table of the primes below 1024 (`ppq_trial_primes`, filled once). `Compile[{{n, _Integer}}, PrimePowerQ[n]]` lowers to an opcode that calls the same u64 helper.

**Complexity / limits.** A machine integer costs at most 17 trial divisions, one Miller–Rabin test and four integer roots. A bignum needs no factorisation: one perfect-power reduction and one probable-prime test on the root. Any other exact expression gives `False`.
