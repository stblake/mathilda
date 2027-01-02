# CarmichaelLambda

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CarmichaelLambda[n]`**

gives Carmichael's function lambda(n): the smallest m with a^m == 1 (mod n) for every a coprime to n. CarmichaelLambda\[-n\] = CarmichaelLambda\[n\]; CarmichaelLambda\[0\] is 0. Listable.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Smallest m with a^m equal to 1 mod 15 for every a coprime to 15

```mathematica
In[1]:= CarmichaelLambda[15]
Out[1]= 4
```

Checking that 4 works

```mathematica
In[2]:= Table[PowerMod[a, 4, 15], {a, {1, 2, 4, 7, 8, 11, 13, 14}}]
Out[2]= {1, 1, 1, 1, 1, 1, 1, 1}
```

Always a multiple of CarmichaelLambda

```mathematica
In[3]:= EulerPhi[15]
Out[3]= 8
```

Powers of 2 are special: half of EulerPhi from 8 on

```mathematica
In[4]:= Table[CarmichaelLambda[2^k], {k, 1, 7}]
Out[4]= {1, 2, 2, 4, 8, 16, 32}
```

Threads over lists

```mathematica
In[5]:= CarmichaelLambda[{7, 49, 561}]
Out[5]= {6, 42, 80}
```

Zero for a composite number: 561 is a Carmichael number

```mathematica
In[6]:= Mod[561 - 1, CarmichaelLambda[561]]
Out[6]= 0
```

All Carmichael numbers below 3000

```mathematica
In[7]:= Select[Range[2, 3000], CompositeQ[#] && Mod[# - 1, CarmichaelLambda[#]] == 0 &]
Out[7]= {561, 1105, 1729, 2465, 2821}
```

The largest order is reached

```mathematica
In[8]:= Max[Table[MultiplicativeOrder[a, 35], {a, Select[Range[34], CoprimeQ[#, 35] &]}]] == CarmichaelLambda[35]
Out[8]= True
```

```mathematica
In[9]:= CarmichaelLambda[10^30 + 57]
Out[9]= 1000000000000000000000000000056
```

A decryption exponent for RSA

```mathematica
In[10]:= With[{p = 61, q = 53, e = 17}, ModularInverse[e, CarmichaelLambda[p q]]]
Out[10]= 413
```

Edge cases

```mathematica
In[11]:= {CarmichaelLambda[1], CarmichaelLambda[0], CarmichaelLambda[-15]}
Out[11]= {1, 0, 4}
```

## Implementation notes

**Algorithm.** `builtin_carmichaellambda` factors `|n|` and takes the least common multiple of the values at the prime powers. For an odd prime `p` the value at `p^k` is `p^(k-1) (p - 1)`. For 2, 4 and `2^k` with `k >= 3` it is 1, 2 and `2^(k-2)`, because the units modulo `2^k` are then not cyclic.

A 64-bit argument is handled by `ndint_carmichael_lambda_i64` in `src/ndinteger.c`, which factors in machine integers. When that declines, or the argument is larger, `df_factor_mpz` factors it with GMP integers and `mpz_lcm` combines the parts.

**Data structures.** Arrays of primes and exponents. The 64-bit helper is also the element kernel for packed arrays, `NDArray` arguments and `Compile[]`, so all of them agree with the scalar call.

**Complexity / limits.** The time is the time to factor `n`; everything after that is negligible. A number with two large prime factors is therefore slow. If the factorisation does not finish, the call stays unevaluated. `CarmichaelLambda[0]` is 0 and `CarmichaelLambda[1]` is 1. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [LCM](../../number-theory/LCM/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [FactorInteger](../../number-theory/FactorInteger/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `CarmichaelLambda[n]` is the exponent of the group of units modulo `n`. It divides `EulerPhi[n]`, and the two are equal exactly when `n` has a primitive root.
- The sign of `n` is ignored, and `CarmichaelLambda[0]` is 0.
- A symbolic argument stays unevaluated.
- See also `EulerPhi`, `MultiplicativeOrder`, `PrimitiveRoot`, `PowerMod`.
