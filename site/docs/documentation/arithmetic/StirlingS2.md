# StirlingS2

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StirlingS2[n, k]`**

gives the Stirling number of the second kind: the number of partitions of a set of n elements into k nonempty subsets. Nonnegative integers n, k. Listable.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Ways to split 4 objects into 2 nonempty groups

```mathematica
In[1]:= StirlingS2[4, 2]
Out[1]= 7
```

```mathematica
In[2]:= Table[StirlingS2[n, k], {n, 0, 5}, {k, 0, 5}]
Out[2]= {{1, 0, 0, 0, 0, 0}, {0, 1, 0, 0, 0, 0}, {0, 1, 1, 0, 0, 0}, {0, 1, 3, 1, 0, 0}, {0, 1, 7, 6, 1, 0}, {0, 1, 15, 25, 10, 1}}
```

All partitions of a set of 5: a Bell number

```mathematica
In[3]:= Sum[StirlingS2[5, k], {k, 0, 5}]
Out[3]= 52
```

```mathematica
In[4]:= StirlingS2[10, 2] == 2^9 - 1
Out[4]= True
```

Powers written in falling factorials

```mathematica
In[5]:= Expand[Sum[StirlingS2[3, k] FactorialPower[x, k], {k, 0, 3}]]
Out[5]= x^3
```

The number of functions from a set of 5 onto a set of 3

```mathematica
In[6]:= 3! StirlingS2[5, 3]
Out[6]= 150
```

Exact beyond 64 bits

```mathematica
In[7]:= StirlingS2[50, 10]
Out[7]= 26154716515862881292012777396577993781727011
```

Threads over lists

```mathematica
In[8]:= StirlingS2[{4, 5, 6}, 3]
Out[8]= {6, 25, 90}
```

Edge cases

```mathematica
In[9]:= {StirlingS2[3, 5], StirlingS2[0, 0], StirlingS2[3, 0]}
Out[9]= {0, 1, 0}
```

A symbolic index stays as it is

```mathematica
In[10]:= StirlingS2[n, 2]
Out[10]= StirlingS2[n, 2]
```

## Implementation notes

**Algorithm.** `builtin_stirlings2` calls `stirling_builtin` with the second-kind flag. Small answers come from `ndint_stirling2_i64` in `src/ndinteger.c`, which runs the recurrence `S(i, j) = j S(i-1, j) + S(i-1, j-1)` in 64-bit integers, restricted to the band of columns that `S(n, k)` depends on. Each step is checked for overflow. No entry of the band exceeds the answer, so an overflow means that the answer needs more than 64 bits.

In that case, and when `n - k` is above 4096, `stirling_mpz` switches to the explicit sum `S(n, k) = (1/k!) Sum (-1)^j Binomial[k, j] (k - j)^n` over `j = 0..k`, in GMP integers. Each binomial comes from the one before by an exact division, and the final division by `k!` is exact too. The sum alternates, which does no harm in exact arithmetic.

**Data structures.** Two rows of `n - k + 1` 64-bit integers for the band; a handful of GMP integers for the sum. The 64-bit helper also serves packed arrays and `Compile[]`.

**Complexity / limits.** The band takes about `n (n - k)` steps. The sum takes `k + 1` powers with exponent `n`. `n` above 1000000 is declined when the 64-bit path does not apply, and the call stays unevaluated, as it does for negative or symbolic arguments. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [StirlingS1](../../arithmetic/StirlingS1/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_sum.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sum.c)

## Notes & additional examples

### Notes

- `StirlingS2[n, k]` counts the partitions of a set of `n` elements into `k` nonempty subsets. The order of the subsets does not matter; multiply by `k!` when it does.
- Both arguments must be nonnegative integers. Anything else stays unevaluated.
- See also `StirlingS1`, `Binomial`, `FactorialPower`.
