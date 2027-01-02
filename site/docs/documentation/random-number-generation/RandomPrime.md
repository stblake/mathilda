# RandomPrime

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RandomPrime[{imin, imax}]`**

gives a pseudorandom prime number in the range imin to imax.

**`RandomPrime[imax]`**

gives a pseudorandom prime number in the range 2 to imax.

**`RandomPrime[range, n]`**

gives a list of n pseudorandom primes.

**`RandomPrime[range, {n1, n2, ...}]`**

gives an n1 x n2 x ... array of pseudorandom primes.

<details>
<summary>Notes</summary>

Primes in the range are chosen with equal probability; primality is PrimeQ's test. If no prime exists in the range, a RandomPrime::noprime message is issued and the input is returned unevaluated.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= RandomPrime[100]
Out[1]= 41

In[2]:= RandomPrime[{10^9, 10^10}]
Out[2]= 9188312869

In[3]:= RandomPrime[10, {4, 5}]
Out[3]= {{5, 2, 2, 7, 5}, {7, 2, 2, 3, 5}, {7, 2, 3, 2, 3}, {2, 3, 5, 7, 3}}

In[4]:= {p, q} = RandomPrime[{2^639, 2^640}, 2]; IntegerLength[p, 2]
Out[4]= 640

In[5]:= RandomPrime[] RandomPrime::argt: RandomPrime called with 0 arguments; 1 or 2 arguments are expected.
```

### Applications (8)

A prime up to 100, reproducible after SeedRandom

```mathematica
In[6]:= SeedRandom[42]; RandomPrime[100]
Out[6]= 73
```

A prime in a range

```mathematica
In[7]:= SeedRandom[42]; RandomPrime[{10^9, 10^10}]
Out[7]= 9855047513
```

An array of primes

```mathematica
In[8]:= SeedRandom[1]; RandomPrime[10, {2, 5}]
Out[8]= {{7, 3, 2, 5, 2}, {3, 7, 3, 2, 5}}
```

Uniform over the primes 2, 3, 5, 7

```mathematica
In[9]:= SeedRandom[2]; Tally[RandomPrime[7, 4000]]
Out[9]= {{5, 992}, {2, 991}, {3, 1019}, {7, 998}}
```

A 512-bit prime

```mathematica
In[10]:= SeedRandom[3]; IntegerLength[RandomPrime[{2^511, 2^512}], 2]
Out[10]= 512
```

Machine-width output is a packed buffer

```mathematica
In[11]:= SeedRandom[5]; PackedArrayQ[RandomPrime[1000, 10^4]]
Out[11]= True
```

The only prime in the range

```mathematica
In[12]:= RandomPrime[{1, 2}]
Out[12]= 2
```

A prime-free range: RandomPrime::noprime, unevaluated

```mathematica
In[13]:= RandomPrime[{24, 28}]
Out[13]= RandomPrime[{24, 28}]
```

## Implementation notes

**Algorithm.** `builtin_randomprime` (`src/random.c`) parses the range with `rp_parse_range` and the dimensions with `rp_parse_dims`, which emit `intp`, `prmrng` or `posdim` for bad input. `rp_sampler_init` then builds one sampler for the whole call and returns `false`, which leads to `RandomPrime::noprime`, when the interval is prime-free. Every draw picks uniformly from the candidate set `{2 if in range}` plus the odd numbers in range, and rejects composites using `PrimeQ`'s own test (`mth_is_prime_u64` / `mth_is_prime_mpz`, `src/facint.c`). Each prime owns exactly one candidate slot, so the accepted value is exactly uniform over the primes. The sampler has three shapes:

- **`RP_TABLE`.** A machine-width span of at most `RP_TABLE_SPAN` integers. Its primes are enumerated once, each draw is one `xs_below(count)`, and the `noprime` test is exact.
- **`RP_U64`.** A wider machine-width span, sampled by xoshiro rejection (`rp_draw_i64`). No existence scan is needed, because the largest prime gap below `2^64` is 1550.
- **`RP_MPZ`.** A bound past int64, sampled by `mpz_urandomm` rejection. It is preceded by an upward scan that proves a prime exists, since bignum gaps are unbounded.

**Data structures.** An `RpSampler` struct (the kind, the candidate count, the odd base and an optional prime table). For a list or array with `imax < 2^63` the primes are written straight into a packed int64 buffer opened with `ndbuild_open`. Otherwise they are nested by `rp_nest` and offered to `pack_offer`.

**Complexity / limits.** About `ln(N)/2` primality tests per draw. A table span costs one index per draw after setup. `SeedRandom` makes the sequence reproducible. There is no `NDArray` kernel and no `Compile[]` lowering, deliberately, because `RandomPrime` is a generator and its second argument is a shape, not data. Attributes: `Protected`.

- `Protected`.
- **Uniform over primes.** Every prime in the range is chosen with equal probability. A draw takes a candidate uniformly from {2, if it is in range} ∪ {odd k in range} and rejects composites. Each prime has exactly one candidate slot, so the accepted value is exactly uniform. Skipping the even numbers halves the expected draws to about ln(N)/2.
- **PrimeQ's test.** Candidates go through `mth_is_prime_u64` / `mth_is_prime_mpz` (`src/facint.c`), the same helper `PrimeQ` calls. Below 2^64 that is deterministic Miller–Rabin in Montgomery form. Above it is `mpz_probab_prime_p(n, 25)`. RandomPrime can never return a number that PrimeQ rejects.
- **Three sampler shapes**, chosen once per call:
  - A machine-width span of at most 4096 integers enumerates its primes once, so each draw is a single index. This also decides `noprime` exactly.
  - A wider machine-width span uses xoshiro rejection. No existence scan is needed, because the largest prime gap below 2^64 is 1550.
  - A bound past int64 uses GMP rejection. An upward scan from imin first proves at least one prime exists, since a bignum gap can be any length.
- `imin` may be 1 (`RandomPrime[{1, 2}]` is `2`), and a reversed pair `{imax, imin}` is accepted, as in the reference.
- `RandomPrime[range, {}]` gives a one-element list, as in the reference.
- **Packed output.** When imax < 2^63, a list or array is written straight into a packed int64 buffer, like `RandomInteger`. It runs at about 8 ns per prime for `RandomPrime[100, 10^6]` and 4 µs per prime up to 10^18. The reference on the same machine takes 240 ns and 69 µs.
- **No NDArray kernel and no `Compile[]` lowering, deliberately.** RandomPrime is a generator, not an element-wise numeric map, and its dimension argument is a shape, not data. It is listed with the other `Random*` heads in `SKIP_DIMS` of `tools/nd_fastpath_sweep.py`.
- `SeedRandom[n]` makes the sequence reproducible.
- Messages, all through the message funnel, so `Quiet`/`Check` apply. The input is returned unevaluated in every case:
  - `RandomPrime::noprime`: There are no primes in the specified interval.
  - `RandomPrime::intp`: *e* is not a positive integer. Issued for a bound that is not an integer ≥ 1.
  - `RandomPrime::prmrng`: First argument *r* is not a positive integer or a list of two positive integers.
  - `RandomPrime::posdim`: The dimensions parameter *d* is expected to be a positive integer or a list of positive integers.
  - `RandomPrime::argt`: issued for zero or more than two arguments.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [PrimeQ](../../number-theory/PrimeQ/), [RandomInteger](../../random-number-generation/RandomInteger/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/)

- Source: [`src/random.c`](https://github.com/stblake/mathilda/blob/main/src/random.c)
- Specification: [`docs/spec/builtins/random-number-generation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/random-number-generation.md)
- Tests: [`tests/test_audit_random_number_generation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_random_number_generation.c)
- Tests: [`tests/test_eval_fused.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval_fused.c)
- Tests: [`tests/test_experimental_ec.c`](https://github.com/stblake/mathilda/blob/main/tests/test_experimental_ec.c)
- Tests: [`tests/test_factorinteger.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factorinteger.c)

## Notes & additional examples

### Notes

- `RandomPrime[imax]` is the same as `RandomPrime[{2, imax}]`. Every prime in the range is equally likely: candidates are drawn uniformly from 2 and the odd numbers in range, and composites are rejected with `PrimeQ`'s own test.
- `RandomPrime[range, n]` and `RandomPrime[range, {n1, n2, ...}]` give lists and arrays. Below `2^63` the result is a packed integer buffer.
- `SeedRandom` makes the sequence reproducible, as in the examples. Without it, every call differs.
- A prime-free range issues `RandomPrime::noprime`. Malformed ranges and dimensions issue `intp`, `prmrng` or `posdim`. In each case the call stays unevaluated.
- Attributes: `Protected`.
