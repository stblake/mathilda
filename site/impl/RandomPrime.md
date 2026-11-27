---
source:
  - src/random.c
  - src/facint.c
---
**Algorithm.** `builtin_randomprime` (`src/random.c`) parses the range with `rp_parse_range` and the dimensions with `rp_parse_dims`, which emit `intp`, `prmrng` or `posdim` for bad input. `rp_sampler_init` then builds one sampler for the whole call and returns `false`, which leads to `RandomPrime::noprime`, when the interval is prime-free. Every draw picks uniformly from the candidate set `{2 if in range}` plus the odd numbers in range, and rejects composites using `PrimeQ`'s own test (`mth_is_prime_u64` / `mth_is_prime_mpz`, `src/facint.c`). Each prime owns exactly one candidate slot, so the accepted value is exactly uniform over the primes. The sampler has three shapes:

- **`RP_TABLE`.** A machine-width span of at most `RP_TABLE_SPAN` integers. Its primes are enumerated once, each draw is one `xs_below(count)`, and the `noprime` test is exact.
- **`RP_U64`.** A wider machine-width span, sampled by xoshiro rejection (`rp_draw_i64`). No existence scan is needed, because the largest prime gap below `2^64` is 1550.
- **`RP_MPZ`.** A bound past int64, sampled by `mpz_urandomm` rejection. It is preceded by an upward scan that proves a prime exists, since bignum gaps are unbounded.

**Data structures.** An `RpSampler` struct (the kind, the candidate count, the odd base and an optional prime table). For a list or array with `imax < 2^63` the primes are written straight into a packed int64 buffer opened with `ndbuild_open`. Otherwise they are nested by `rp_nest` and offered to `pack_offer`.

**Complexity / limits.** About `ln(N)/2` primality tests per draw. A table span costs one index per draw after setup. `SeedRandom` makes the sequence reproducible. There is no `NDArray` kernel and no `Compile[]` lowering, deliberately, because `RandomPrime` is a generator and its second argument is a shape, not data. Attributes: `Protected`.
