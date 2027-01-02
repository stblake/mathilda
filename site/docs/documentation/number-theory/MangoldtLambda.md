# MangoldtLambda

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MangoldtLambda[n]`**

The von Mangoldt function: Log\[p\] when n = p^k is a power of a prime p (k \>= 1), and 0 otherwise (including n = 1 and every n \<= 0). The result is exact (MangoldtLambda\[8\] = Log\[2\]); an inexact argument emits MangoldtLambda::exact and stays unevaluated. Listable.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Table[MangoldtLambda[n], {n, 1, 10}]
Out[1]= {0, Log[2], Log[3], Log[2], Log[5], 0, Log[7], Log[2], Log[3], 0}
```

### Applications (7)

The value Log[p] on prime powers, 0 elsewhere

```mathematica
In[2]:= Table[MangoldtLambda[n], {n, 1, 12}]
Out[2]= {0, Log[2], Log[3], Log[2], Log[5], 0, Log[7], Log[2], Log[3], 0, Log[11], 0}
```

The exact Log[3], numericalised

```mathematica
In[3]:= N[MangoldtLambda[3^7]]
Out[3]= 1.09861
```

A large prime power without factoring

```mathematica
In[4]:= MangoldtLambda[(10^20 + 39)^3]
Out[4]= Log[100000000000000000039]
```

The exponentiated sum is the LCM

```mathematica
In[5]:= Exp[Total[MangoldtLambda[Range[20]]]] == LCM @@ Range[20]
Out[5]= True
```

The Chebyshev function psi(100)

```mathematica
In[6]:= N[Total[MangoldtLambda[Range[100]]]]
Out[6]= 94.0453
```

The Dirichlet series

```mathematica
In[7]:= Sum[MangoldtLambda[k]/k^s, {k, 1, Infinity}]
Out[7]= -Derivative[1][Zeta][s]/Zeta[s]
```

Nonpositive integers give 0; a rational stays

```mathematica
In[8]:= {MangoldtLambda[-8], MangoldtLambda[9/2]}
Out[8]= {0, MangoldtLambda[9/2]}
```

## Algorithm

mangoldtlambda.c -- MangoldtLambda[n], the von Mangoldt function.

```text
  Lambda(n) = Log[p]   if n = p^k for a prime p and k >= 1,
            = 0        otherwise (n = 1, n composite with two distinct
                       primes, and every n <= 0).
```

The answer is EXACT (Log[p], not its value), as in the reference:

```text
MangoldtLambda[8] = Log[2]; N[MangoldtLambda[9]] = 1.0986...  The prime-
```

power test is the shared mth_prime_power_base_{u64,mpz} (src/facint.c), the same one PrimePowerQ uses, so a large n never needs a full factorisation: trial division, a perfect-power reduction, then one primality test.

Argument classes:

```text
  integer n (Integer / BigInt)  -> Log[p] or 0
  inexact number (2., 2.`30)    -> MangoldtLambda::exact, unevaluated
  anything else (x, 9/2, 2 I)   -> unevaluated, silently
```

No packed / NDArray / Compile surface, deliberately: the result is an exact symbolic Log[p] (an integer buffer maps to {Log[2], Log[3], Log[2], ...}), which no machine dtype holds, and an inexact argument is an error, not a

```text
value -- so there is no machine function to give a kernel.  Recorded with a
```

reason in the audit tools' EXEMPT lists.

Attributes: Listable, Protected (the reference's set, less ReadProtected).

## Implementation notes

**Algorithm.** `builtin_mangoldtlambda` (`src/numbertheory/mangoldtlambda.c`) handles each kind of argument:

- **Machine integer `n`.** Below `2` the answer is `0`. Otherwise `mth_prime_power_base_u64` (`src/facint.c`, the same test `PrimePowerQ` uses) returns the base prime `p` of `n = p^k`. The answer is the exact `Log[p]`, built by `mangoldt_log_of`, or `0` when `n` is not a prime power.
- **Bignum.** `mth_prime_power_base_mpz` does the same, so `MangoldtLambda[(10^20 + 39)^3]` needs one perfect-power reduction and one primality test, not a factorisation.
- **Inexact number.** It emits `MangoldtLambda::exact` through `mth_message_gated(g_arith_warnings_muted, ...)` and stays unevaluated. The gate keeps `NSum`'s continuity probe at non-integer points silent and invisible to `Check`.
- **Any other argument** (a symbol, a rational, a Gaussian integer). It stays unevaluated without a message.

**Data structures.** One `uint64_t` or `mpz_t` for the base prime. The result is a symbolic `Log[p]`, so there is deliberately no packed, `NDArray` or `Compile[]` surface: no machine dtype holds `Log[2]`. This is recorded in the audit tools' `EXEMPT` lists.

**Complexity / limits.** It is as cheap as the prime-power test (see `PrimePowerQ`). `Listable` threads it over lists element by element, so `Total[MangoldtLambda[Range[n]]]` is the exact Chebyshev function `psi(n)` as a sum of logs. The Dirichlet series `Sum[MangoldtLambda[k]/k^s, {k, 1, Infinity}]` closes to `-Zeta'[s]/Zeta[s]` in the `Sum` engine.

- `Listable`, `Protected`.
- The result is exact: `MangoldtLambda[8] = Log[2]`, `N[MangoldtLambda[9]] =
  1.09861`. `MangoldtLambda[1] = 0`, and every `n <= 0` gives `0`, as in the
  reference.
- The prime-power test is the shared `mth_prime_power_base_{u64,mpz}` (the one
  `PrimePowerQ` uses): no full factorisation, so `MangoldtLambda[(10^20+39)^3]`
  is immediate.
- An inexact argument emits `MangoldtLambda::exact` and stays unevaluated; the
  message is gated on the arithmetic-probe mute, so `NSum`'s continuity probe at
  non-integer points stays silent (and invisible to `Check`). Rationals,
  symbols and Gaussian integers stay unevaluated silently.
- No packed / `NDArray` / `Compile` surface, deliberately: the answer is an exact
  `Log[p]`, which no machine dtype holds, and an inexact argument is an error,
  not a value.
- Its Dirichlet series closes: `Sum[MangoldtLambda[k]/k^s, {k, 1, Infinity}]` is
  `-Zeta'[s]/Zeta[s]` (for `Re s > 1` at a numeric `s`; `s = 1` diverges and
  stays), and `NSum` takes the same closed form at the working precision, as it
  does for the other arithmetic functions: the terms `log p/p^s` live on prime
  powers only and the tail falls like `N^(1-s)`, so no direct or extrapolated
  sum got past ~1 digit at `s = 1.68`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [PrimePowerQ](../../number-theory/PrimePowerQ/), [NSum](../../numerical-calculus/NSum/), [Check](../../control-flow/Check/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/)

- Source: [`src/numbertheory/mangoldtlambda.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/mangoldtlambda.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_mangoldtlambda.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mangoldtlambda.c)
- Tests: [`tests/test_nsum.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nsum.c)
- Tests: [`tests/test_sum_product_families.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sum_product_families.c)

## Notes & additional examples

### Notes

- `MangoldtLambda[n]` is the von Mangoldt function: `Log[p]` when `n = p^k` for a prime `p` and `k >= 1`, and `0` otherwise, including `n = 1` and every `n <= 0`.
- The answer is exact (`Log[2]`, not `0.693...`). Apply `N` for a number.
- An inexact argument issues `MangoldtLambda::exact` and stays unevaluated. A rational, a symbol or a Gaussian integer stays unevaluated silently.
- There is deliberately no packed, `NDArray` or `Compile[]` surface: the values are symbolic logarithms, which no machine dtype holds.
- Attributes: `Listable`, `Protected`.
