# PerfectNumberQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PerfectNumberQ[n]`**

gives True if n is a perfect number (a positive integer equal to the sum of its proper divisors, DivisorSigma\[1, n\] == 2 n), and False otherwise. Listable.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

1 + 2 + 4 + 7 + 14 is 28

```mathematica
In[1]:= PerfectNumberQ[28]
Out[1]= True
```

```mathematica
In[2]:= PerfectNumberQ[12]
Out[2]= False

In[3]:= Select[Range[10000], PerfectNumberQ]
Out[3]= {6, 28, 496, 8128}
```

The proper divisors of a perfect number

```mathematica
In[4]:= Most[Divisors[496]]
Out[4]= {1, 2, 4, 8, 16, 31, 62, 124, 248}
```

```mathematica
In[5]:= Total[Most[Divisors[496]]]
Out[5]= 496
```

Threads over lists

```mathematica
In[6]:= PerfectNumberQ[{5, 6, 7}]
Out[6]= {False, True, False}
```

Perfect when 2^p - 1 is prime, and 2^11 - 1 is not

```mathematica
In[7]:= Table[PerfectNumberQ[2^(p - 1) (2^p - 1)], {p, {2, 3, 5, 7, 11, 13}}]
Out[7]= {True, True, True, True, False, True}
```

```mathematica
In[8]:= PerfectNumberQ[2^60 (2^61 - 1)]
Out[8]= True
```

The definition

```mathematica
In[9]:= DivisorSigma[1, 8128] == 2 8128
Out[9]= True
```

False for anything that is not a positive integer

```mathematica
In[10]:= {PerfectNumberQ[-6], PerfectNumberQ[6.], PerfectNumberQ[x]}
Out[10]= {False, False, False}
```

## Implementation notes

**Algorithm.** `builtin_perfectnumberq` tests the definition `DivisorSigma[1, n] == 2 n`. For a 64-bit `n` the divisor sum comes from `ndint_divisor_sigma_i64` in `src/ndinteger.c`. If that overflows, or `n` is larger, the number is factored by `df_factor_mpz` and the sum is the product of `(p^(e+1) - 1)/(p - 1)` over the prime powers `p^e` of `n`, in GMP integers. The product is compared with `2 n`.

The known form of the even perfect numbers is not used as a shortcut. Odd and even numbers are decided by the same computation, so an answer never rests on the unproved statement that no odd perfect number exists.

**Data structures.** The list of primes and exponents, and two GMP integers.

**Complexity / limits.** The time is the time to factor `n`, so a large number with no small factors can be slow. Nonpositive integers, non-integers and symbols return `False` at once. If the factorisation does not finish, the call stays unevaluated. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- A perfect number is a positive integer equal to the sum of its proper divisors. The even ones are `2^(p-1) (2^p - 1)` with `2^p - 1` prime. No odd one is known.
- Symbols and real numbers give `False`, not an unevaluated call.
- See also `DivisorSigma`, `Divisors`, `DivisorSum`, `PrimeQ`.
