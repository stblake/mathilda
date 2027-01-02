# HarmonicMean

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HarmonicMean[list]`**

gives the harmonic mean n / Total\[1/list\] of the n elements of list. A matrix gives the column-wise means.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

2/(1/2 + 1/6)

```mathematica
In[1]:= HarmonicMean[{2, 6}]
Out[1]= 3
```

Exact data gives an exact result

```mathematica
In[2]:= HarmonicMean[{1, 2, 3, 4}]
Out[2]= 48/25
```

```mathematica
In[3]:= HarmonicMean[{1., 2., 3., 4.}]
Out[3]= 1.92
```

Symbolic elements

```mathematica
In[4]:= HarmonicMean[{a, b}]
Out[4]= 2/(1/a + 1/b)
```

A matrix gives the mean of each column

```mathematica
In[5]:= HarmonicMean[{{1, 2}, {3, 4}}]
Out[5]= {3/2, 8/3}
```

Application: a trip at 60 km/h and back at 40 km/h has this average speed

```mathematica
In[6]:= HarmonicMean[{60, 40}]
Out[6]= 48
```

It is the reciprocal of the mean of the reciprocals

```mathematica
In[7]:= 1/Mean[1/{60, 40}]
Out[7]= 48
```

The F1 score of a classifier with precision 9/10 and recall 3/5

```mathematica
In[8]:= HarmonicMean[{9/10, 3/5}]
Out[8]= 18/25
```

For two numbers the harmonic and arithmetic means multiply to the squared geometric mean

```mathematica
In[9]:= HarmonicMean[{2, 8}] Mean[{2, 8}] == GeometricMean[{2, 8}]^2
Out[9]= True
```

Undefined for an empty list, so this stays unevaluated

```mathematica
In[10]:= HarmonicMean[{}]
Out[10]= HarmonicMean[{}]
```

## Implementation notes

**Algorithm.** `builtin_harmonicmean` rewrites the call as `n Total[list^-1]^-1` and lets the evaluator compute it, so exact data gives an exact rational, symbolic data a formula, and approximate data a number at the precision of the input. A rectangular matrix (`mx_is_matrix`) is transposed and the function mapped over its columns (`mx_columnwise`).

**Data structures.** A rank-1 real packed array or `NDArray` is rewritten as `Mean[x^-1]^-1`, which stays on the numeric buffer. Arrays of other types or ranks are converted to a nested list first.

**Complexity / limits.** One pass for the reciprocals and one for the total. Exact data needs a common denominator, which grows with the number of different elements. An empty list, or an argument that is not a list, stays unevaluated. There is no weighted form and there are no options. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [GeometricMean](../../statistics/GeometricMean/), [Mean](../../data-structures/Mean/), [Protected](../../expression-information/Protected/), [Log](../../elementary-functions/Log/), [Power](../../arithmetic/Power/), [Total](../../arithmetic/Total/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/stats/means_extra.c`](https://github.com/stblake/mathilda/blob/main/src/stats/means_extra.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`HarmonicMean[list]` is `n/Total[1/list]`. Use it to average rates over equal distances or amounts. An exact zero in the data makes a reciprocal infinite.

Attribute: `Protected`. See also: `GeometricMean`, `Mean`.
