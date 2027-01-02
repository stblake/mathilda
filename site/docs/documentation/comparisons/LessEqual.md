# LessEqual

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

x \<= y or LessEqual\[x, y\] yields True if x is less than or equal to y on numeric inputs, False if strictly greater, otherwise unevaluated. Per IEEE 754, an Indeterminate argument gives False.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Equality is enough

```mathematica
In[1]:= {2 <= 2, 3 <= 2, 2 <= 3}
Out[1]= {True, False, True}
```

It stays as it is while x has no value

```mathematica
In[2]:= x <= 5
Out[2]= x <= 5
```

A chain holds if every neighbouring pair does

```mathematica
In[3]:= {1 <= 1 <= 2, 1 <= 3 <= 2}
Out[3]= {True, False}
```

The two sides are equal, which is proved exactly

```mathematica
In[4]:= Sqrt[2] + Sqrt[3] <= Sqrt[5 + 2 Sqrt[6]]
Out[4]= True
```

The sum is larger in its last bit, which the comparison ignores

```mathematica
In[5]:= 0.1 + 0.2 <= 0.3
Out[5]= True
```

A half-open interval mixes two operators

```mathematica
In[6]:= Inequality[0, LessEqual, x, Less, 1]
Out[6]= 0 <= x < 1
```

The left end belongs to it, the right end does not

```mathematica
In[7]:= 0 <= x < 1 /. {{x -> 0}, {x -> 1}}
Out[7]= {True, False}
```

```mathematica
In[8]:= TakeWhile[{1, 2, 3, 2, 1}, # <= 2 &]
Out[8]= {1, 2}
```

Cutting a list into runs that do not decrease

```mathematica
In[9]:= Split[{1, 1, 4, 2, 2, 5}, LessEqual]
Out[9]= {{1, 1, 4}, {2, 2, 5}}
```

The negation is rewritten

```mathematica
In[10]:= !(x <= 3)
Out[10]= x > 3
```

The area of a disk given by an inequality

```mathematica
In[11]:= Integrate[Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]
Out[11]= Pi
```

```mathematica
In[12]:= LessEqual @@ {1, 1, 2, 3}
Out[12]= True
```

## Implementation notes

**Algorithm.** `builtin_lessequal` calls `evaluate_inequality` with the accepted signs -1 and 0; this set of signs is its only difference from `Less`, `Greater` and `GreaterEqual`. Each neighbouring pair is ordered by `compare_numeric_ex`: integers and rationals exactly, infinities by sign, inexact numbers with a relative tolerance (2^-46 at machine precision), and exact constants from their machine values when these are clearly apart, else at increasing MPFR precision.

Two exact constants that no precision separates, such as `Sqrt[2] + Sqrt[3]` and `Sqrt[5 + 2 Sqrt[6]]`, are passed to the exact zero test `numeric_pair_zero_test`. If it proves that they are equal the pair holds; if not the pair stays undecided. Two intervals are decided when every point of one is at most every point of the other (`cmp_interval_all_le`).

A pair that certainly fails makes the chain `False`. Pairs that certainly hold are dropped from a chain that remains symbolic.

**Data structures.** One verdict per pair, on the stack for up to 16 pairs.

**Complexity / limits.** Linear in the number of arguments. The head is not `Listable`. `Compile` lowers the two-argument form. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/)

- Source: [`src/comparisons.c`](https://github.com/stblake/mathilda/blob/main/src/comparisons.c)
- Specification: [`docs/spec/builtins/comparisons.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/comparisons.md)
- Tests: [`tests/test_audit_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_comparisons.c)
- Tests: [`tests/test_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_comparisons.c)
- Tests: [`tests/test_findmin.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin.c)
- Tests: [`tests/test_nminimize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nminimize.c)

## Notes & additional examples

### Notes

- `a <= b` is `LessEqual[a, b]`. It gives `True` or `False` when both sides are real numbers or exact real constants, and stays unevaluated when the order is not known. `x <= x` stays too, because `x` might not be a real number.
- `a <= b <= c` is `LessEqual[a, b, c]` and holds if every neighbouring pair does.
- A number that is not real issues `LessEqual::nord`. Any comparison with `Indeterminate` is `False`.
- Attributes: `Protected`.
