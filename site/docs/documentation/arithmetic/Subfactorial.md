# Subfactorial

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Subfactorial[n]`**

gives the number of permutations of n objects that leave no object fixed, !n = n !(n - 1) + (-1)^n with !0 = 1, for a nonnegative integer n. Listable.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Permutations of 4 objects with none in its own place

```mathematica
In[1]:= Subfactorial[4]
Out[1]= 9
```

```mathematica
In[2]:= Table[Subfactorial[n], {n, 0, 8}]
Out[2]= {1, 0, 1, 2, 9, 44, 265, 1854, 14833}
```

The same count by listing them

```mathematica
In[3]:= Count[Permutations[{1, 2, 3, 4}], p_ /; And @@ MapThread[Unequal, {p, {1, 2, 3, 4}}]]
Out[3]= 9
```

The nearest integer to n!/E

```mathematica
In[4]:= Subfactorial[10] == Round[10!/E]
Out[4]= True
```

The chance that a shuffle moves every card tends to 1/E

```mathematica
In[5]:= N[Subfactorial[20]/20!, 15]
Out[5]= 0.367879441171442
```

Permutations of 6 objects with exactly k fixed points

```mathematica
In[6]:= Table[Binomial[6, k] Subfactorial[6 - k], {k, 0, 6}]
Out[6]= {265, 264, 135, 40, 15, 0, 1}
```

```mathematica
In[7]:= Total[Table[Binomial[6, k] Subfactorial[6 - k], {k, 0, 6}]] == 6!
Out[7]= True
```

Exact beyond 64 bits

```mathematica
In[8]:= Subfactorial[30]
Out[8]= 97581073836835777732377428235481
```

Threads over lists

```mathematica
In[9]:= Subfactorial[{5, 10}]
Out[9]= {44, 1334961}
```

Defined for nonnegative integers only, so this stays as it is

```mathematica
In[10]:= Subfactorial[-1]
Out[10]= Subfactorial[-1]
```

## Implementation notes

**Algorithm.** `builtin_subfactorial` uses the recurrence `!n = n · !(n-1) + (-1)^n` with `!0 = 1`. For `n <= 20` the value fits in 64 bits and `ndint_subfactorial_i64` in `src/ndinteger.c` runs the loop in machine integers. For larger `n` the same loop runs on one GMP integer, multiplying by `k` and then adding or subtracting 1. The rounding formula `n!/E` is not used, so no approximate arithmetic is involved.

**Data structures.** One accumulator. The 64-bit helper is also registered as the element kernel, so packed arrays, `NDArray` arguments and `Compile[]` return the same integers as the scalar call; an element whose value needs more than 64 bits goes to the exact path.

**Complexity / limits.** `n` multiplications of a growing integer by a small one, so the time is roughly quadratic in `n` for large `n`. `n` above `2^30 - 1` is declined. Negative integers, rationals, reals and symbols are left unevaluated: there is no continuation to other numbers. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_simp_sf_gamma.c`](https://github.com/stblake/mathilda/blob/main/tests/test_simp_sf_gamma.c)

## Notes & additional examples

### Notes

- `Subfactorial[n]` is the number of derangements of `n` objects: permutations that leave no object in its place. `Subfactorial[0]` is 1, because the empty permutation has no fixed point.
- A negative, non-integer or symbolic argument stays unevaluated.
- See also `Factorial`, `Permutations`, `CatalanNumber`.
