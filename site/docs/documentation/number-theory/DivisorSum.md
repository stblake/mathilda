# DivisorSum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DivisorSum[n, form]`**

gives the sum of form\[d\] over the positive divisors d of the positive integer n.

**`DivisorSum[n, form, cond]`**

includes only the divisors d for which cond\[d\] gives True.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

1 + 2 + 3 + 4 + 6 + 12

```mathematica
In[1]:= DivisorSum[12, # &]
Out[1]= 28
```

The function is applied to each divisor

```mathematica
In[2]:= DivisorSum[12, f]
Out[2]= f[1] + f[2] + f[3] + f[4] + f[6] + f[12]
```

```mathematica
In[3]:= DivisorSum[12, #^2 &] == DivisorSigma[2, 12]
Out[3]= True
```

The number of divisors

```mathematica
In[4]:= DivisorSum[12, 1 &]
Out[4]= 6
```

Only the divisors that pass a test

```mathematica
In[5]:= DivisorSum[12, # &, OddQ]
Out[5]= 4
```

The proper divisors of a perfect number add up to it

```mathematica
In[6]:= DivisorSum[28, # &, # < 28 &]
Out[6]= 28
```

Gauss: the sum of EulerPhi over the divisors is n

```mathematica
In[7]:= DivisorSum[360, EulerPhi]
Out[7]= 360
```

Zero except at n = 1

```mathematica
In[8]:= Table[DivisorSum[n, MoebiusMu], {n, 1, 8}]
Out[8]= {1, 0, 0, 0, 0, 0, 0, 0}
```

Moebius inversion

```mathematica
In[9]:= DivisorSum[30, MoebiusMu[#] 30/# &] == EulerPhi[30]
Out[9]= True
```

Necklaces of 6 beads in 2 colours with no symmetry

```mathematica
In[10]:= DivisorSum[6, MoebiusMu[6/#] 2^# &]/6
Out[10]= 9
```

```mathematica
In[11]:= DivisorSum[6, x^# &]
Out[11]= x + x^2 + x^3 + x^6
```

Needs an explicit positive integer, so this stays as it is

```mathematica
In[12]:= DivisorSum[n, f]
Out[12]= DivisorSum[n, f]
```

## Implementation notes

**Algorithm.** `builtin_divisorsum` converts `n` to a GMP integer and gets its positive divisors from `divisors_ordinary`, the routine behind `Divisors`. With a third argument it evaluates `cond[d]` for each divisor and drops those for which the result is not the symbol `True`. It then builds one `Plus` with the terms `form[d]` and hands that to the evaluator, which evaluates the terms and adds them. The sum is exact, approximate or symbolic according to what `form` returns.

**Data structures.** The divisors as a list, in increasing order, and an array of at most as many terms.

**Complexity / limits.** The time is the factorisation of `n`, plus one evaluation of `form` for each divisor, plus one of `cond` if it is given. A highly composite `n` has many divisors, but never more than `2 Sqrt[n]`. Zero, negative, rational and symbolic values of `n` leave the call unevaluated. Another number of arguments gives `DivisorSum::argt`. Attribute: `Protected`. It holds nothing, so `form` and `cond` are evaluated first; give them as functions, not as expressions in a variable.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [Protected](../../expression-information/Protected/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `DivisorSum[n, form]` is `Sum[form[d], {d, Divisors[n]}]`. `DivisorSum[n, form, cond]` keeps the divisors `d` for which `cond[d]` is exactly `True`; when none passes the result is 0.
- `n` must be a positive integer. It is not `Listable`; use `Table` or `Map` for several values of `n`.
- See also `Divisors`, `DivisorSigma`, `MoebiusMu`, `EulerPhi`.
