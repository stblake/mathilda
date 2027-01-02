# PrimePowerQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PrimePowerQ[expr]`**

yields True if expr is a power of a prime number, and yields False otherwise.

**`PrimePowerQ[m + n I]`**

automatically works over the Gaussian integers: True iff the argument is a unit times a power of a single Gaussian prime (or the reciprocal of one).

**`PrimePowerQ[n, GaussianIntegers -> True]`**

tests whether n is a Gaussian prime power (PrimePowerQ\[5, GaussianIntegers -\> True\] is False, as 5 = (2 + I)(2 - I)). The default is GaussianIntegers -\> Automatic.

<details>
<summary>Notes</summary>

A prime power is a prime or a positive integer power of a prime, up to sign: PrimePowerQ\[-8\] is True; 0, 1 and -1 are not prime powers. A rational is a prime power when its reciprocal is one (PrimePowerQ\[1/25\] is True). Any other exact expression gives False; an inexact number gives PrimePowerQ::exact. Listable. Trial division by the primes below 2^10, reduction to the primitive root (FLINT fmpz\_is\_perfect\_power), then one PrimeQ test on that root.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= {PrimePowerQ[8], PrimePowerQ[6], PrimePowerQ[2 + I], PrimePowerQ[1/25]}
Out[1]= {True, False, True, True}

In[2]:= PrimePowerQ[10^300 + 3]
Out[2]= False

In[3]:= Select[Range[100], PrimePowerQ[#] && !PrimeQ[#] &]
Out[3]= {4, 8, 9, 16, 25, 27, 32, 49, 64, 81}
```

### Options (1)

```mathematica
In[4]:= PrimePowerQ[5, GaussianIntegers -> True]
Out[4]= False
```

### Applications (7)

Prime powers up to sign; 0 and 1 are not

```mathematica
In[5]:= {PrimePowerQ[8], PrimePowerQ[6], PrimePowerQ[-27], PrimePowerQ[1], PrimePowerQ[0]}
Out[5]= {True, False, True, False, False}
```

The prime powers up to 30

```mathematica
In[6]:= Select[Range[30], PrimePowerQ]
Out[6]= {2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29}
```

A bignum: one perfect-power reduction and one primality test

```mathematica
In[7]:= PrimePowerQ[(2^61 - 1)^5]
Out[7]= True
```

Rationals by their reciprocal; Gaussian integers automatically

```mathematica
In[8]:= PrimePowerQ[{1/25, 2/3, 3 + 4 I, 5 (2 + I)}]
Out[8]= {True, False, True, False}
```

5 = (2 + I)(2 - I) is not a Gaussian prime power

```mathematica
In[9]:= PrimePowerQ[{5, 3}, GaussianIntegers -> True]
Out[9]= {False, True}
```

An integer buffer answers with a packed boolean list

```mathematica
In[10]:= PackedArrayQ[PrimePowerQ[Range[100]]]
Out[10]= True
```

Any other exact expression is False

```mathematica
In[11]:= PrimePowerQ[x]
Out[11]= False
```

## Implementation notes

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

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [SetOptions](../../assignment-and-rules/SetOptions/), [Pi](../../mathematical-constants/Pi/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/)

- Source: [`src/facint.c`](https://github.com/stblake/mathilda/blob/main/src/facint.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_cyclotomic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cyclotomic.c)
- Tests: [`tests/test_option_defaults.c`](https://github.com/stblake/mathilda/blob/main/tests/test_option_defaults.c)
- Tests: [`tests/test_primepowerq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_primepowerq.c)

## Notes & additional examples

### Notes

- `PrimePowerQ[n]` is `True` when `n` is `p^k` (`k >= 1`) for a prime `p`, up to sign. `0` and `+-1` are not prime powers. A rational is tested by its reciprocal, and any other exact expression gives `False`.
- Gaussian integers are handled automatically. `GaussianIntegers -> True` tests every integer over `Z[I]`, so `5 = (2 + I)(2 - I)` gives `False` and `3` gives `True`.
- No factorisation is needed. A machine integer uses trial division, Miller–Rabin and small perfect-power roots. A bignum uses a perfect-power reduction and one primality test on the root.
- An inexact number issues `PrimePowerQ::exact` and stays unevaluated. Packed integer buffers and `Compile[]` use the same helper.
- Attributes: `Listable`, `Protected`.
