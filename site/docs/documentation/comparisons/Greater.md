# Greater

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

x \> y or Greater\[x, y\] yields True if x is strictly greater than y on numeric inputs, False if strictly less or equal, otherwise unevaluated. Chained forms become Inequality. Per IEEE 754, an Indeterminate argument gives False.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (14)

```mathematica
In[1]:= {3 > 2, 5 > 5, 2 > 3}
Out[1]= {True, False, False}
```

It stays as it is while x has no value

```mathematica
In[2]:= x > 2
Out[2]= x > 2
```

```mathematica
In[3]:= x > 2 /. x -> 3
Out[3]= True
```

A chain holds if every neighbouring pair does

```mathematica
In[4]:= 4 > 3 > 1
Out[4]= True
```

Pairs that are certainly true are dropped, and one false pair settles the chain

```mathematica
In[5]:= {9 > 7 > x > 1, x > 1 > 2}
Out[5]= {7 > x > 1, False}
```

Exact constants are compared by value

```mathematica
In[6]:= Pi > 3.14
Out[6]= True
```

```mathematica
In[7]:= E^Pi > Pi^E
Out[7]= True
```

Reals that differ only in the last few bits count as equal

```mathematica
In[8]:= 0.1 + 0.2 > 0.3
Out[8]= False
```

```mathematica
In[9]:= Infinity > 10^100
Out[9]= True

In[10]:= Select[{5, 1, 8, 3}, # > 4 &]
Out[10]= {5, 8}
```

Lists are not compared element by element unless threaded

```mathematica
In[11]:= Thread[{1, 5} > {2, 3}]
Out[11]= {False, True}
```

As an ordering function: descending order

```mathematica
In[12]:= Sort[{3, 1, 2}, Greater]
Out[12]= {3, 2, 1}
```

The negation is rewritten

```mathematica
In[13]:= !(x > 3)
Out[13]= x <= 3
```

```mathematica
In[14]:= Reduce[x^2 > 4, x, Reals]
Out[14]= x < -2 || x > 2
```

## Implementation notes

**Algorithm.** `builtin_greater` calls `evaluate_inequality` with the accepted sign +1. Each neighbouring pair of arguments is ordered on its own by `compare_numeric_ex`, which chooses the method by the kind of the operands:

- integers and rationals: exactly, in machine integers or GMP;
- the real infinities: by sign;
- two inexact numbers, or an exact and an inexact one: with a relative tolerance, 2^-46 at machine precision, so that a difference in the last bits counts as equality;
- exact constants such as `E^Pi`: from their machine values if these are clearly apart (2^-40 relative and no sum that could cancel), otherwise at increasing MPFR precision. If even that cannot separate them, an exact zero test (`numeric_pair_zero_test`) may prove equality.

One pair that is certainly not greater makes the whole chain `False`, even next to symbolic pairs. Pairs that certainly hold are dropped from a chain that remains. If nothing is decided the call stays unevaluated.

**Data structures.** One verdict per pair, on the stack for up to 16 pairs.

**Complexity / limits.** Linear in the number of arguments. The head is not `Listable`. `Compile` lowers the two-argument form. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/)

- Source: [`src/comparisons.c`](https://github.com/stblake/mathilda/blob/main/src/comparisons.c)
- Specification: [`docs/spec/builtins/comparisons.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/comparisons.md)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_comparisons.c)
- Tests: [`tests/test_deriv.c`](https://github.com/stblake/mathilda/blob/main/tests/test_deriv.c)

## Notes & additional examples

### Notes

- `a > b` is `Greater[a, b]`. It gives `True` or `False` when both sides are real numbers or exact real constants, and stays unevaluated when the order is not known.
- `a > b > c` is `Greater[a, b, c]`. A chain with different operators, such as `a > b >= c`, is an `Inequality`.
- `Greater[]` and `Greater[x]` are `True`.
- A number that is not real issues `Greater::nord` and the comparison stays. Any comparison with `Indeterminate` is `False`.
- Attributes: `Protected`.
