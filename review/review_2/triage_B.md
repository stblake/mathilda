# Review 2 triage -- agent B (integer boundaries, size guards, hangs on huge sizes)

Scope: `review/review_2/Mathilda_Bug_Report.md` items C3-C10, W23, H1, H2, H4, H5, H6, H9,
F11 and section 5 items 13, 16, 19, 20. Re-run on v0.7138 (main 672db8ccf) before fixing,
each probe in its own process with a time and RSS cap.

Commit labels (changelog `docs/spec/changelog/2026-12-14.md`):

- `b-int64` -- integer-boundary arithmetic.
- `b-size` -- size requests checked up front; GMP exhaustion unwinds.
- `b-caps` -- exact results and expansions sized before computing.
- `b-algo` -- direct algorithms for huge orders.
- `b-algo-d0` -- correction to b-algo: high-order D stops on a literal 0 (an x-free iterate is not constant: `D[Indeterminate, x]`).
- `b-quot` -- follow-ups from fuzzing: exact Gaussian `Quotient`, `PartitionsP`/`PartitionsQ` cap.

| id | status | evidence / reason | commit |
|---|---|---|---|
| C3 `Range[2^63-1, -1, -1]`, `Range[0, -2^63, -1]` | FIXED | SIGFPE (136) on v0.7138: `span / s` was `INT64_MIN / -1`. Now the count is unsigned: `Range::toobig`, unevaluated. | ffa3db884 (b-int64) |
| C4 `(-12)^(3000000000001/3)` | FIXED | SIGFPE on v0.7138 (power_radcanon `mpz_pow_ui` with k = 10^12). Now `int_power_representable` (GMP limit + physical memory): `General::ovfl`, `Overflow[]`. | 077a421c4 (b-caps) |
| C5 `HarmonicNumber[x, -2^63]` | FIXED | segfault on v0.7138 (`-INT64_MIN`, then `malloc(2^63 terms)`). Both expansions capped at 10^5 terms; stays symbolic. | 077a421c4 (b-caps) |
| C6 `Tuples[{1,2}, 2^63-1]` | FIXED | segfault on v0.7138. Size `m^k (k+1)` checked: `General::nomem`, `$Aborted`. | 2775fd581 (b-size) |
| C7 `IntegerDigits[5, 2, 2^63-1]` | FIXED | segfault on v0.7138. Length checked up front: `General::nomem`; same for `IntegerString`. | 2775fd581 (b-size) |
| C8 `DivisorSigma[2^63-1, 12]` | FIXED | SIGFPE on v0.7138 (GMP). Answer size `|k| log2 n` checked: `Overflow[]`; BigInt k too (was `Indeterminate` / a read of Underflow as 1). | 077a421c4 (b-caps) |
| C9 `ToExpression["1`99999999999999"]`, `N[Pi, 99999999999999]` | FIXED | abort (134) "GMP memory exhausted" on v0.7138. `N` / `SetPrecision`: `General::nomem` up front; the literal is a syntax error (`$Failed`); and every GMP/MPFR/FLINT allocation failure now unwinds to the recovery point with `General::nomem` instead of `abort()` (verified with `SetPrecision[1, 10^15]` before its own check existed). | 2775fd581 (b-size) |
| C10 `Binomial[2^63-1, 2^62]` | FIXED | abort (134) on v0.7138. Size bounded by `(e N/j)^j`; past the exact-result cap (2^31 bits, Factorial's) stays symbolic. | 077a421c4 (b-caps) |
| W23 `Quotient[1.*^300+I, 1+I]` | FIXED | gave `-2^63 - 2^63 I` (UB cast) on v0.7138. Parts converted exactly through GMP. Fuzzing then showed exact Gaussian operands past 2^53 lost bits (`Quotient[2^63-1+I, 1+I]` was `2^62 - 2^62 I`): now divided exactly in mpq. | ffa3db884 (b-int64), e7cb7d831 (b-quot) |
| H1 `NextPrime[2, 10^18]`, `NextPrime[2, -10^18]` | FIXED | hung on v0.7138 (k steps). `|k| > 10^5` indexes the primes (`Prime[PrimePi[x] + k]` and signed analogues); past the counter's range (5*10^13, `Prime`'s own limit) the call stays unevaluated; the walk polls TimeConstrained. | 7ea08fec7 (b-algo) |
| H2 `WeberE[10^12, x]` | FIXED | hung on v0.7138. Polynomial expansion capped at order 2000 (LegendreP's cap); stays symbolic. | 077a421c4 (b-caps) |
| H4 `D[x, {x, 10^10}]` | FIXED | hung on v0.7138. zero iterate stops, period detection, `Derivative[k][g]` jump, Plus distribution; also `D[x^3 + Sin[x], {x, 10^10}]` = `Sin[x]`, `D[f[x], {x, 10^10}]` immediate. | 7ea08fec7 (b-algo), 7c0f2751b (b-algo-d0) |
| H5 `Tuples[{1,2}, 40]` | FIXED | ran until killed on v0.7138. `General::nomem`. | 2775fd581 (b-size) |
| H5 `Table[1, {10^12}]` | FIXED | ran until killed (doubling realloc). `General::nomem`. | 2775fd581 (b-size) |
| H5 `Range[10^8]` | INVALID | 800 MB packed list, 2.4 s on a loaded machine: legitimate memory use (limit is 2^28 elements, reported by `Range::toobig`). | -- |
| H5 `ConstantArray[0, 10^12]` | FIXED | ran until killed. Slots of every level checked (`mth_shape_cells`): `General::nomem`. | 2775fd581 (b-size) |
| H5 `Do[1, {10^12}]` | INVALID | a long loop with no result to size; `TimeConstrained[Do[1, {10^12}], 1]` returns `$Aborted` (already on v0.7138). | -- |
| H5 `IntegerDigits[5, 2, 10^10]` | FIXED | ran until killed. `General::nomem` (C7's check). | 2775fd581 (b-size) |
| H6 `Fibonacci[10^12]`, `LucasL[2^63-1]` | FIXED | hung on v0.7138. Past the exact-result cap they stay symbolic; polynomial forms capped too. | 077a421c4 (b-caps) |
| H6 `Factorial2[2^63-1]` | FIXED | hung (2^62 multiplications). `mpz_2fac_ui` under the exact-result cap; stays symbolic. | 077a421c4 (b-caps) |
| H6 `Power[10, 10^10]` | INVALID | a 4 GB exact integer within physical memory: legitimate GMP work (the reference computes it too). Interruptible: `TimeConstrained[10^(10^10);, 3]` -> `$Aborted` (about 12 s at load average ~100; the async backstop's grace inside `mpz_pow_ui`). Powers past physical memory now overflow at once (C4's check). | -- |
| H6 `StringPadLeft["abc", 2^63-1]` | FIXED | hung on v0.7138. `General::nomem` up front. | 2775fd581 (b-size) |
| H6 `PartitionsP[10^10]` | FIXED | > 40 s on v0.7138. FLINT `partitions_fmpz_ui`: ~4 s at load ~100 (sub-second unloaded). `PartitionsP[2^63-1]` (found by fuzzing) stays symbolic past the 2^31-bit cap. | 7ea08fec7 (b-algo), e7cb7d831 (b-quot) |
| H6 `Multinomial[10^10, 10^10]` | FIXED | hung (2.5 GB binomial). Delegates to Binomial, which is capped: `Binomial[20000000000, 10000000000]`. | 077a421c4 (b-caps) |
| H6 `NextPrime[2, -10^18]` | FIXED | see H1. | 7ea08fec7 (b-algo) |
| H9 `HypergeometricPFQ[{-10^8, a}, {b}, z]` | FIXED | hung on v0.7138. Terminating expansion capped (2000 symbolic / 10^5 numeric); `INT64_MIN` parameter no longer negated. | 077a421c4 (b-caps) |
| H9 `HypergeometricU[-10^9, b, z]` | FIXED | hung on v0.7138. Same caps. | 077a421c4 (b-caps) |
| F11 `Erfi[1.*^4]`, `Erfi[1.5*^9]` | FIXED | hung on v0.7138 (2 x^2 series terms). arb's asymptotic kernel for x^2 > 400: `8.74481*^43429443` at once; past exponent range `Overflow[]`. | 7ea08fec7 (b-algo) |
| F11 `StruveL[1, 1.*^15]` | FIXED | hung on v0.7138 (z/2 series terms, 1.45 z guard bits). `I_nu + M_nu` asymptotics (DLMF 11.6.2), shared with StruveH. | 7ea08fec7 (b-algo) |
| F11 Fibonacci/LucasL huge | FIXED | see H6. | 077a421c4 (b-caps) |
| F11 `PartitionsP[10^11]` | FIXED | hung on v0.7138; now ~11 s at load ~100 (FLINT). | 7ea08fec7 (b-algo) |
| F11 `Factorial2[10^6]` | FIXED | > 20 s on v0.7138; now milliseconds (`mpz_2fac_ui`). | 077a421c4 (b-caps) |
| 5.13 3-argument Mod fallback | FIXED | `m - n Floor[m/n]` replaced by `d + mth_mod_machine(m - d, n)`. | ffa3db884 (b-int64) |
| 5.16 `ci_powi_i64` negative exponent / INT64_MIN | FIXED | negative exponents report overflow (both families); table.c rejects `INT64_MIN` / `LONG_MIN` before negating. No user-visible wrong answer was reachable (every caller already rejected k < 0). | ffa3db884 (b-int64) |
| 5.19 int casts of exponents | FIXED | all eight sites decline or saturate past `INT_MAX` (`get_degree_poly` saturates). No visible wrong answer found. | ffa3db884 (b-int64) |
| 5.20 overflow UB (part.c, pad.c, partition.c, variance.c, solve_explog.c) | FIXED | part.c Span step clamped; pad.c already guarded (FIXED-ALREADY); partition.c span checked; variance.c `INT64_MIN` negation; solve_explog.c `mpz_get_ui` truncation replaced by an MPFR sign of `sum w log p` past 2 MB. | ffa3db884 (b-int64) |

## Fuzzing

Every builtin touched was probed with `INT64_MIN`, `INT64_MAX`, 0, -1, 2^31, 2^63 and
-2^63-1 in each integer slot (329 probes, one process each, 30 s / 3 GB caps). No crash or
abort. The only probes over the caps are legitimate sizes that the 3 GB probe cap cut off:
`IntegerDigits[5, 2, 2^31]` / `ConstantArray[1, 2^31]` / `Table[1, {2^31}]` (16 GB,
exactly physical memory here, which `mth_alloc_ok` admits), `IntegerString` /
`StringPadLeft` of length 2^31 (2 GB strings), `Fibonacci[2^31]` / `LucasL[2^31]`
(1.5*10^9 bits, inside the exact-result cap) and `DivisorSigma[2^31, 6]` (425 MB).

## Not fixed / left

- `mth_alloc_ok` admits a request equal to physical memory; whether the bound should
  be tighter is a shared policy, left as is.
- An allocation failure that reaches the GMP allocator unwinds the whole top-level
  evaluation (like a FLINT exception), so `CheckAbort` inside it does not see it; the
  up-front checks cover the ordinary cases.

## Verification

- `make check-c99`, `make check-messages` (assert-empty), `make check-tc-unwind` (112
  counters): pass.
- The full unit tier could not finish on this machine (load average 90-360, eight agents
  building): at `ctest -j2` it ran about one suite a minute, and every suite has a fixed
  120 s `alarm()` watchdog (`tests/test_utils.h`) that load alone trips. Run instead: the
  108 suites matching the touched areas (`audit_*`, deriv, power, partitions, prime, parse,
  numeric, precision, hypergeometric, struve, erfi, sum_euler, polynomialreduce, ...) at
  `-j2`. 103 passed. `deriv_tests` found a real regression (`D[Indeterminate, x]`), fixed in
  7c0f2751b. The other four -- `audit_special_functions_tests`, `sparse_la_solve_tests`
  (SIGALRM at 120 s), `trager_prime_bound_tests`, `integrate_gammapower_tests` (a `< 2 s`
  timing assertion, 3.6 s on both this branch and v0.7138) -- pass when rerun alone with
  the watchdog disabled. They are load flakes. So do `zero_test_tests` and
  `alg_curves_modp_tests`, which SIGALRM'd in the aborted full run.
