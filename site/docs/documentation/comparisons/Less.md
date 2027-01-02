# Less

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

x \< y or Less\[x, y\] yields True if x is strictly less than y on numeric inputs, False if strictly greater or equal, otherwise unevaluated. Chained forms (x \< y \< z) become Inequality, decided pairwise. Per IEEE 754, an Indeterminate argument gives False.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (14)

```mathematica
In[1]:= {2 < 3, 5 < 5, 3 < 2}
Out[1]= {True, False, False}
```

It stays as it is while x has no value

```mathematica
In[2]:= x < 2
Out[2]= x < 2
```

A chain holds if every neighbouring pair does

```mathematica
In[3]:= {1 < 2 < 3, 1 < 3 < 2}
Out[3]= {True, False}
```

Pairs that are certainly true are dropped, and one false pair settles the chain

```mathematica
In[4]:= {1 < 2 < x < 3, 5 < 4 < x}
Out[4]= {2 < x < 3, False}
```

Equal operators make one Less, mixed ones an Inequality

```mathematica
In[5]:= {FullForm[Hold[a < b < c]], FullForm[Hold[a < b <= c]]}
Out[5]= {Hold[Less[a, b, c]], Hold[Inequality[a, Less, b, LessEqual, c]]}
```

Exact constants are compared by value

```mathematica
In[6]:= Pi < 22/7
Out[6]= True
```

Large integers are compared exactly

```mathematica
In[7]:= 10^30 < 10^30 + 1
Out[7]= True
```

```mathematica
In[8]:= -Infinity < 0 < Infinity
Out[8]= True
```

Testing that a list increases

```mathematica
In[9]:= Less @@ {1, 3, 7, 8}
Out[9]= True
```

Cutting a list into increasing runs

```mathematica
In[10]:= Split[{1, 2, 3, 1, 2, 5}, Less]
Out[10]= {{1, 2, 3}, {1, 2, 5}}
```

Complex numbers have no order: Less::nord

```mathematica
In[11]:= Quiet[Check[2 I < 3, "no order"]]
Out[11]= "no order"
```

```mathematica
In[12]:= Cases[{4, 1, 9, 2}, n_ /; n < 3]
Out[12]= {1, 2}

In[13]:= Reduce[x^2 < 4, x, Reals]
Out[13]= -2 < x < 2
```

The negation is rewritten

```mathematica
In[14]:= !(x < 3)
Out[14]= x >= 3
```

## Implementation notes

**Algorithm.** `builtin_less` calls `evaluate_inequality` with the accepted sign -1. If an argument is `Indeterminate` or a NaN the result is `False`. Otherwise each neighbouring pair is ordered on its own by `compare_numeric_ex`, which chooses the method by the kind of the operands:

- integers and rationals: exactly, in machine integers or GMP;
- the real infinities: by sign; an interval against a number: when the interval lies on one side;
- two inexact numbers, or an exact and an inexact one: with a relative tolerance, 2^-46 at machine precision;
- exact constants: from their machine values if these are clearly apart, otherwise at increasing MPFR precision (`cmp_exact_order`), with an exact zero test for equality.

A pair that certainly fails makes the chain `False`; pairs that certainly hold are dropped; if nothing is decided the call stays unevaluated. A complex number issues `Less::nord` once.

**Data structures.** One verdict per pair, on the stack for up to 16 pairs.

**Complexity / limits.** Linear in the number of arguments. The head is not `Listable`. `Compile` lowers the two-argument form. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [LessEqual](../../comparisons/LessEqual/), [Greater](../../comparisons/Greater/), [GreaterEqual](../../comparisons/GreaterEqual/), [Interval](../../arithmetic/Interval/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Infinity](../../mathematical-constants/Infinity/)

- Source: [`src/comparisons.c`](https://github.com/stblake/mathilda/blob/main/src/comparisons.c)
- Specification: [`docs/spec/builtins/comparisons.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/comparisons.md)
- Tests: [`tests/test_audit_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_comparisons.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_comparisons.c)

## Notes & additional examples

### Notes

- `a < b` is `Less[a, b]`. It gives `True` or `False` when both sides are real numbers or exact real constants, and stays unevaluated when the order is not known. Strings and lists have no `<` order; use `Order` or `Sort` for those.
- `Less[]` and `Less[x]` are `True`. Any comparison with `Indeterminate` is `False`.
- Machine reals that differ only in the last few bits count as equal, so neither is less than the other.
- Attributes: `Protected`.
