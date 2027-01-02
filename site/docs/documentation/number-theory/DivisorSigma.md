# DivisorSigma

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DivisorSigma[k, n]`**

The divisor function sigma\_k(n): the sum of d^k over the positive divisors d of n.

**`DivisorSigma[k, n, GaussianIntegers -> True]`**

Sums over the Gaussian-integer divisors of n (first-quadrant associates). Integer k gives an exact Integer (k \>= 0) or Rational (k \< 0); k = 0 counts the divisors. Machine-real k gives a Real; rational, symbolic or complex k gives the closed form Product over p^e || n of (p^((e+1) k) - 1)/(p^k - 1). n must be a nonzero integer (its sign is ignored); a Gaussian integer n switches to Z\[i\] automatically. Other n, and n = 0, stay unevaluated. Option: GaussianIntegers -\> False (default) | True. Listable.

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (9)

```mathematica
In[1]:= DivisorSigma[1, 20]
Out[1]= 42

In[2]:= DivisorSigma[2, 20]
Out[2]= 546

In[3]:= DivisorSigma[0, 12]
Out[3]= 6

In[4]:= DivisorSigma[-2, 10]
Out[4]= 13/10

In[5]:= DivisorSigma[1/2, 12]
Out[5]= (2 (-1 + 2 Sqrt[2]))/((-1 + Sqrt[2]) (-1 + Sqrt[3]))

In[6]:= DivisorSigma[k, {2, 3, 6}]
Out[6]= {(-1 + 2^(2 k))/(-1 + 2^k), (-1 + 3^(2 k))/(-1 + 3^k), ((-1 + 2^(2 k)) (-1 + 3^(2 k)))/((-1 + 2^k) (-1 + 3^k))}

In[7]:= DivisorSigma[2, {1, 2, 3, 4, 5}]
Out[7]= {1, 5, 10, 21, 26}

In[8]:= DivisorSigma[1, 3 + I]
Out[8]= 2 + 6*I

In[9]:= DivisorSigma[2., 6]
Out[9]= 50.0
```

### Options (1)

```mathematica
In[10]:= DivisorSigma[2, 6, GaussianIntegers -> True]
Out[10]= -30 + 20*I
```

### Applications (6)

The sum of divisors; 28 is perfect, so sigma_1 = 2 * 28

```mathematica
In[11]:= DivisorSigma[1, 28]
Out[11]= 56
```

With k = 0, sigma_0 is the number of divisors

```mathematica
In[12]:= DivisorSigma[0, 60]
Out[12]= 12
```

Sum of squared divisors: 1 + 4 + 25 + 100

```mathematica
In[13]:= DivisorSigma[2, 10]
Out[13]= 130
```

Symbolic k keeps the multiplicative product in closed form

```mathematica
In[14]:= DivisorSigma[k, 12]
Out[14]= ((-1 + 2^(3 k)) (-1 + 3^(2 k)))/((-1 + 2^k) (-1 + 3^k))
```

Threaded element-wise over a range by Listable

```mathematica
In[15]:= DivisorSigma[1, Range[6]]
Out[15]= {1, 3, 4, 7, 6, 12}
```

Summed over the Gaussian-integer divisors

```mathematica
In[16]:= DivisorSigma[1, 5, GaussianIntegers -> True]
Out[16]= 4 + 8*I
```

## Options & behaviour

> **Packed arrays, NDArray and Compile.** `DivisorSigma[k, list]` over an
> `int64` buffer never boxes its elements.
>
> - **Element kernel.** Each element is factored by trial division in `int64`,
>   with no GMP allocation.
> - **Sieve.** A large buffer instead builds one table of smallest prime factors
>   up to `max |n|`, at one byte per integer. That is always done below 4·10⁶,
>   is done up to 5·10⁷ once the buffer has at least `4 sqrt(max)` elements,
>   and is never done above 5·10⁷. Every element then factors in O(Ω(n)), so
>   `DivisorSigma[1, Range[10^7]]` scales linearly: 0.56 s, where it used to
>   take 18 s and the reference takes 30 s.
> - **No int64 answer.** If any element has none (`k < 0`, overflow, `n = 0`),
>   the buffer goes back to the List path, which is itself fast now.
> - **Compile.** `Compile` lowers the scalar form to `OP_DSIG_I` and the array
>   form to the kernel. Both bail to the interpreter where there is no machine
>   answer.
>
> All of these surfaces, plus the scalar builtin, call one helper
> (`ndint_divisor_sigma_i64`), so they agree bit for bit.

**Size limit (review 2, C8).** `sigma_k(n)` has about `|k| log2 n` bits; when no memory
can hold it the answer is `Overflow[]` with `General::ovfl` (as for the power `n^k`).
`DivisorSigma[2^63 - 1, 12]` died with SIGFPE inside GMP.

## Implementation notes

**Algorithm.** `builtin_divisorsigma` takes `k` and `n` (plus an optional
`GaussianIntegers` rule), factors `|n|` via `df_factor_mpz` (which delegates to
`FactorInteger`), and builds the multiplicative formula
`sigma_k(n) = prod_i (p_i^((e_i+1) k) - 1) / (p_i^k - 1)` as an `Expr` tree
(`ds_build_factor`) that it then evaluates. One path serves integer, rational, radical and
fully symbolic `k` — `DivisorSigma[k, 12]` returns the product in closed form in `k`. The
special case `k == 0` degenerates to the divisor count `prod_i (e_i + 1)`
(`ds_divisor_count`). With `GaussianIntegers -> True`, or a non-real Gaussian `n`, it
factors into Gaussian primes (`df_gaussian_prime_factor`), normalises each prime to its
first-quadrant associate, and runs the same product.

**Data structures.** Primes and exponents come back as parallel `mpz_t*` / `unsigned long*`
arrays; prime atoms become `Expr` (`Integer`/`BigInt`, or `Complex[u, v]` for a Gaussian
prime), and the multiplicative factors are assembled as `Power`/`Plus`/`Times` trees and
reduced through `eval_and_free`. An exact-integer ND kernel exists: `ndk_DivisorSigma_ii`
in `src/ndinteger.c` (registered with `symtab_set_ndarray_binary_kernel`, so `DivisorSigma`
sits on both the `AWARE` and `INT64_OK` lists in `src/pack.c`) evaluates
`prod_i (1 + p^k + ... + p^(e_i k))` entirely in `int64` for a packed or visible `int64`
array, declining `n == 0`, `k < 0` (sigma_-1 is a `Rational`, which no int64 buffer holds)
and any overflow back to the GMP List path. `Compile[]` lowers `DivisorSigma[k, v]` at a
rank-1 integer-array shape (`Compiled -> True`) but not at a scalar shape — the
integer-only kernel has no scalar opcode.

**Complexity / limits.** Dominated by factoring `|n|` (trial division + Pollard rho + ECM
through `FactorInteger`); `df_factor_mpz` confirms every base prime with 40 Miller–Rabin
rounds and declines — leaving the call unevaluated — rather than trust a composite cofactor
on a hard semiprime. Sign of `n` is ignored, `n == 0` is left unevaluated, and a wrong
argument count emits `DivisorSigma::argrx`.

- `Listable`, `NHoldAll`, `Protected` (as in the reference, so
  `N[DivisorSigma[2, n]]` keeps the exact `2`).
- Three evaluation paths, chosen by `k` (`n` an ordinary integer):
  - **Machine `Integer` `k`** — exact, straight from the prime factorisation:
    an `Integer` for `k >= 0` and, through `sigma_-k(n) = sigma_k(n)/n^k`, a
    `Rational` in lowest terms for `k < 0`. A machine answer for
    `|n| <= 2^20` comes from the same int64 helper as the packed kernel and
    `Compile` (`ndint_divisor_sigma_i64`); otherwise GMP, by a Horner sum per
    prime.
  - **Machine `Real` `k`** — in `double`, summing `1 + q + ... + q^e`
    (`q = p^k`) by Horner per prime. That is more accurate than the closed
    form: at most 5.8 ulp from a 40-digit reference over `n <= 3000`, against
    31 ulp for the closed form at `k = 3.7`. It also differs from the reference in
    one place: `DivisorSigma[0., n]` is the divisor count (`4.` for `n = 6`),
    where the reference's closed form evaluates `0/0` and gives `Indeterminate`.
    `n = 1` is the exact `1` (the empty product), as in the reference.
  - **Anything else** (rational, symbolic, complex or arbitrary-precision `k`)
    — the multiplicative formula
    `sigma_k(n) = Product_i (p_i^((e_i+1) k) - 1) / (p_i^k - 1)` for
    `n = Product_i p_i^e_i`, built as an expression and evaluated, giving
    radical and symbolic forms.
- The sign of `n` is ignored; machine integers and GMP bigints are handled
  uniformly.
- In Gaussian mode the product runs over the first-quadrant associates
  (`Re > 0`, `Im >= 0`) of the Gaussian prime factors of `n`. This is the
  multiplicative definition — note it differs from naively summing
  `d^k` over `Divisors[n, GaussianIntegers -> True]`.
- Non-integer or zero `n` is left unevaluated.
- Messages (all through the `Quiet`/`Check` funnel, call left unevaluated):
  - `argr` for one argument, `argrx` for none;
  - `nonopt` for a non-rule after the second argument;
  - `optx` for an unknown option name;
  - `opttf` for a `GaussianIntegers` value other than `True` or `False`
    (including `Automatic`).

**Attributes:** `Listable`, `NHoldAll`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [Rule](../../assignment-and-rules/Rule/), [RuleDelayed](../../assignment-and-rules/RuleDelayed/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [Integer](../../expression-information/Integer/), [Rational](../../arithmetic/Rational/), [Compile](../../control-flow/Compile/)

- T. M. Apostol, *Introduction to Analytic Number Theory*, Springer, 1976 — the divisor function sigma_k and its multiplicative formula (Chapter 2).
- T. M. Apostol, *Introduction to Analytic Number Theory*, Springer, 1976 — multiplicative functions and the divisor function sigma_k (Chapter 2).
- Source: [`src/numbertheory/divisorsigma.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/divisorsigma.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_divisorsigma.c`](https://github.com/stblake/mathilda/blob/main/tests/test_divisorsigma.c)
- Tests: [`tests/test_factor_bz_classical.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factor_bz_classical.c)
- Tests: [`tests/test_ndarray_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndarray_functions.c)

## Notes & additional examples

### Notes

`DivisorSigma[k, n]` is `sum_{d | n} d^k`. Mathilda evaluates it from the multiplicative
formula `sigma_k(n) = prod_i (p_i^((e_i+1) k) - 1)/(p_i^k - 1)` built directly from the prime
factorisation, so a single path serves an integer, rational, radical or fully symbolic `k`:
`DivisorSigma[k, 12]` returns the product unevaluated in `k`. The case `k = 0` is the divisor
count [`DivisorSigma`](DivisorSigma.md)`[0, n] ==` `Length[`[`Divisors`](Divisors.md)`[n]]`,
and `k = 1` is the sum of divisors used to test perfect numbers.

For a non-negative integer `k`, `DivisorSigma[k, list]` over a packed or `NDArray` `int64`
buffer factors each element on the buffer (the head lowers inside `Compile[]` at a rank-1
array shape too); a negative `k`, such as `sigma_-1`, yields rationals and takes the general
`Expr` path instead. A non-real Gaussian-integer `n`, or `GaussianIntegers -> True`, sums
over the first-quadrant Gaussian divisors. The sign of `n` is ignored, and `n = 0` is left
unevaluated.
