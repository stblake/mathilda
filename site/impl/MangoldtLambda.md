---
source:
  - src/numbertheory/mangoldtlambda.c
  - src/facint.c
---
**Algorithm.** `builtin_mangoldtlambda` (`src/numbertheory/mangoldtlambda.c`) handles each kind of argument:

- **Machine integer `n`.** Below `2` the answer is `0`. Otherwise `mth_prime_power_base_u64` (`src/facint.c`, the same test `PrimePowerQ` uses) returns the base prime `p` of `n = p^k`. The answer is the exact `Log[p]`, built by `mangoldt_log_of`, or `0` when `n` is not a prime power.
- **Bignum.** `mth_prime_power_base_mpz` does the same, so `MangoldtLambda[(10^20 + 39)^3]` needs one perfect-power reduction and one primality test, not a factorisation.
- **Inexact number.** It emits `MangoldtLambda::exact` through `mth_message_gated(g_arith_warnings_muted, ...)` and stays unevaluated. The gate keeps `NSum`'s continuity probe at non-integer points silent and invisible to `Check`.
- **Any other argument** (a symbol, a rational, a Gaussian integer). It stays unevaluated without a message.

**Data structures.** One `uint64_t` or `mpz_t` for the base prime. The result is a symbolic `Log[p]`, so there is deliberately no packed, `NDArray` or `Compile[]` surface: no machine dtype holds `Log[2]`. This is recorded in the audit tools' `EXEMPT` lists.

**Complexity / limits.** It is as cheap as the prime-power test (see `PrimePowerQ`). `Listable` threads it over lists element by element, so `Total[MangoldtLambda[Range[n]]]` is the exact Chebyshev function `psi(n)` as a sum of logs. The Dirichlet series `Sum[MangoldtLambda[k]/k^s, {k, 1, Infinity}]` closes to `-Zeta'[s]/Zeta[s]` in the `Sum` engine.
