# StirlingS1

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StirlingS1[n, k]`**

gives the signed Stirling number of the first kind s(n, k): the coefficient of x^k in x (x - 1) ... (x - n + 1). Nonnegative integers n, k. Listable.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The sign is (-1)^(n - k)

```mathematica
In[1]:= StirlingS1[5, 2]
Out[1]= -50
```

The start of the triangle

```mathematica
In[2]:= Table[StirlingS1[n, k], {n, 0, 4}, {k, 0, 4}]
Out[2]= {{1, 0, 0, 0, 0}, {0, 1, 0, 0, 0}, {0, -1, 1, 0, 0}, {0, 2, -3, 1, 0}, {0, -6, 11, -6, 1}}
```

The coefficients of a falling factorial are the row n = 4

```mathematica
In[3]:= Expand[x (x - 1) (x - 2) (x - 3)]
Out[3]= -6 x + 11 x^2 - 6 x^3 + x^4
```

```mathematica
In[4]:= Sum[StirlingS1[4, k] x^k, {k, 0, 4}]
Out[4]= -6 x + 11 x^2 - 6 x^3 + x^4
```

Without signs they count permutations by number of cycles

```mathematica
In[5]:= Sum[Abs[StirlingS1[6, k]], {k, 0, 6}] == 6!
Out[5]= True
```

The permutations that are a single cycle

```mathematica
In[6]:= Abs[StirlingS1[10, 1]] == 9!
Out[6]= True
```

Exact beyond 64 bits

```mathematica
In[7]:= StirlingS1[30, 5]
Out[7]= -49361465831621147825759587123200
```

Threads over lists

```mathematica
In[8]:= StirlingS1[6, {1, 2, 3}]
Out[8]= {-120, 274, -225}
```

Edge cases

```mathematica
In[9]:= {StirlingS1[3, 5], StirlingS1[0, 0], StirlingS1[3, 0]}
Out[9]= {0, 1, 0}
```

The two kinds are inverse matrices

```mathematica
In[10]:= Table[StirlingS1[i, j], {i, 0, 4}, {j, 0, 4}] . Table[StirlingS2[i, j], {i, 0, 4}, {j, 0, 4}]
Out[10]= {{1, 0, 0, 0, 0}, {0, 1, 0, 0, 0}, {0, 0, 1, 0, 0}, {0, 0, 0, 1, 0}, {0, 0, 0, 0, 1}}
```

A symbolic index stays as it is

```mathematica
In[11]:= StirlingS1[n, 2]
Out[11]= StirlingS1[n, 2]
```

## Implementation notes

**Algorithm.** `builtin_stirlings1` calls `stirling_builtin` with the first-kind flag. Both ranges of sizes use the triangle recurrence for the unsigned numbers, `|s(i, j)| = (i - 1) |s(i-1, j)| + |s(i-1, j-1)|`, and apply the sign `(-1)^(n-k)` at the end. Only the band of entries that `s(n, k)` depends on is computed: in row `i` the columns from `max(0, k - (n - i))` to `min(i, k)`.

`ndint_stirling1_i64` in `src/ndinteger.c` runs the recurrence in 64-bit integers with overflow checks. Every entry of the band is at most the answer in size, so an overflow on the way means that the answer itself does not fit. In that case, and when `n - k` is above 4096, `stirling_mpz` runs the same band in GMP integers.

**Data structures.** Two rows of `n - k + 1` integers, swapped after each step. The 64-bit helper is also the element kernel for packed arrays and `Compile[]`, so those give the same values as the scalar call.

**Complexity / limits.** About `n (n - k)` multiplications by small integers. `k > n` gives 0 and `k = n` gives 1 at once. The GMP path declines `n` above 1000000, and the call then stays unevaluated, as it does for negative or symbolic arguments. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [StirlingS2](../../arithmetic/StirlingS2/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `StirlingS1[n, k]` is the coefficient of `x^k` in `x (x - 1) ... (x - n + 1)`. Its absolute value is the number of permutations of `n` objects that have exactly `k` cycles.
- Both arguments must be nonnegative integers. Anything else stays unevaluated.
- See also `StirlingS2`, `FactorialPower`, `Factorial`.
