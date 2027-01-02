# GeometricMean

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GeometricMean[list]`**

gives the geometric mean (Times @@ list)^(1/n) of the n elements of list; inexact data uses Exp\[Mean\[Log\[list\]\]\]. A matrix gives the column-wise means.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The square root of 2*8

```mathematica
In[1]:= GeometricMean[{2, 8}]
Out[1]= 4
```

Exact data gives an exact result

```mathematica
In[2]:= GeometricMean[{1, 2, 3, 4}]
Out[2]= 2^(3/4) 3^(1/4)
```

```mathematica
In[3]:= GeometricMean[{1., 2., 3., 4.}]
Out[3]= 2.21336
```

Symbolic elements

```mathematica
In[4]:= GeometricMean[{a, b, c}]
Out[4]= (a b c)^(1/3)
```

A matrix gives the mean of each column

```mathematica
In[5]:= GeometricMean[{{1, 2}, {4, 8}, {16, 32}}]
Out[5]= {4, 8}
```

Logarithms are used for approximate data, so the product does not overflow

```mathematica
In[6]:= GeometricMean[{10.^200, 10.^250}]
Out[6]= 1.0*^225
```

Application: yearly growth factors; the constant factor with the same total growth

```mathematica
In[7]:= GeometricMean[{1.10, 0.95, 1.20}]
Out[7]= 1.07837
```

For positive data the three means are in this order

```mathematica
In[8]:= {HarmonicMean[{1., 4., 7.}], GeometricMean[{1., 4., 7.}], Mean[{1., 4., 7.}]}
Out[8]= {2.15385, 3.03659, 4.0}
```

A zero makes the mean zero

```mathematica
In[9]:= GeometricMean[{0, 3, 5}]
Out[9]= 0
```

There is no mean of an empty list, so this stays unevaluated

```mathematica
In[10]:= GeometricMean[{}]
Out[10]= GeometricMean[{}]
```

## Implementation notes

**Algorithm.** `builtin_geometricmean` rewrites the call in terms of other functions and leaves the rest to the evaluator. Exact or symbolic data becomes `(Times @@ list)^(1/n)`. If any leaf is an approximate number (`mx_has_inexact`), it becomes `Exp[Mean[Log[list]]]`, which cannot overflow or underflow in the product. A rectangular matrix (`mx_is_matrix`) is transposed and the function mapped over the columns.

The precision of an approximate result is that of `Log`, `Mean` and `Exp` on the input, so arbitrary-precision data keeps its precision.

**Data structures.** A rank-1 real packed array or `NDArray` stays on its buffer through `Log` and `Mean`. Any other numeric array is converted to a nested list first.

**Complexity / limits.** One pass over approximate data. For exact data the product is formed in full, so integers grow with the length of the list. An empty list, or an argument that is not a list, stays unevaluated. There are no options. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [HarmonicMean](../../statistics/HarmonicMean/), [Mean](../../data-structures/Mean/), [Protected](../../expression-information/Protected/), [Log](../../elementary-functions/Log/), [Power](../../arithmetic/Power/), [Total](../../arithmetic/Total/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/stats/means_extra.c`](https://github.com/stblake/mathilda/blob/main/src/stats/means_extra.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`GeometricMean[list]` is the `n`-th root of the product of the `n` elements. It is the right average for ratios and growth factors. It is meant for positive data; with an odd number of negative elements the root is usually complex.

Attribute: `Protected`. See also: `HarmonicMean`, `Mean`, `RootMeanSquare`.
