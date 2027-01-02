# GreaterEqual

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

x \>= y or GreaterEqual\[x, y\] yields True if x is greater than or equal to y on numeric inputs, False if strictly less, otherwise unevaluated. Per IEEE 754, an Indeterminate argument gives False.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Equality is enough

```mathematica
In[1]:= {3 >= 2, 2 >= 2, 2 >= 5}
Out[1]= {True, True, False}
```

It stays as it is while x has no value

```mathematica
In[2]:= x >= 1
Out[2]= x >= 1
```

The chain with >= allows equal neighbours

```mathematica
In[3]:= {5, 5, 4} /. {a_, b_, c_} :> {a >= b >= c, a > b > c}
Out[3]= {True, False}
```

One false pair settles the chain, whatever x is

```mathematica
In[4]:= x >= 4 >= 5
Out[4]= False
```

The two sides are equal, which is proved exactly

```mathematica
In[5]:= Sqrt[5 + 2 Sqrt[6]] >= Sqrt[2] + Sqrt[3]
Out[5]= True
```

The sum is larger in its last bit, which the comparison ignores

```mathematica
In[6]:= 0.3 >= 0.1 + 0.2
Out[6]= True
```

Scores that reach a mark

```mathematica
In[7]:= Pick[{"ann", "bob", "cy"}, Thread[{71, 49, 50} >= 50]]
Out[7]= {"ann", "cy"}
```

```mathematica
In[8]:= Count[Range[10], n_ /; n >= 7]
Out[8]= 4
```

The negation is rewritten

```mathematica
In[9]:= !(x >= 3)
Out[9]= x < 3
```

```mathematica
In[10]:= Reduce[2 x + 1 >= 7, x]
Out[10]= x >= 3

In[11]:= Resolve[ForAll[x, x^2 >= 0], Reals]
Out[11]= True
```

Testing that a list does not increase

```mathematica
In[12]:= GreaterEqual @@ {9, 7, 7, 2}
Out[12]= True
```

## Implementation notes

**Algorithm.** `builtin_greaterequal` calls `evaluate_inequality` with the accepted signs +1 and 0; this set of signs is its only difference from `Greater`, `Less` and `LessEqual`. Each neighbouring pair is ordered by `compare_numeric_ex`: integers and rationals exactly, infinities by sign, inexact numbers with a relative tolerance (2^-46 at machine precision), and exact constants from their machine values when these are clearly apart, else at increasing MPFR precision.

Equality matters here. Two exact constants that no precision separates are passed to the exact zero test `numeric_pair_zero_test`; if it proves that they are equal the pair holds, and if not the pair stays undecided. Two intervals are decided when every point of one is at least every point of the other (`cmp_interval_all_le`).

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
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_rat.c`](https://github.com/stblake/mathilda/blob/main/tests/test_rat.c)

## Notes & additional examples

### Notes

- `a >= b` is `GreaterEqual[a, b]`. It gives `True` or `False` when both sides are real numbers or exact real constants, and stays unevaluated when the order is not known. `x >= x` stays too, because `x` might not be a real number.
- `a >= b >= c` is `GreaterEqual[a, b, c]` and holds if every neighbouring pair does.
- A number that is not real issues `GreaterEqual::nord`. Any comparison with `Indeterminate` is `False`.
- Attributes: `Protected`.
