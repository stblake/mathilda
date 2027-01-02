# VectorAngle

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`VectorAngle[u, v]`**

gives the angle ArcCos\[u . v/(Norm\[u\] Norm\[v\])\] between the nonzero vectors u and v.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= VectorAngle[{1, 0}, {1, 1}]
Out[1]= 1/4 Pi
```

Perpendicular vectors

```mathematica
In[2]:= VectorAngle[{1, 0, 0}, {0, 1, 0}]
Out[2]= 1/2 Pi
```

Opposite directions

```mathematica
In[3]:= VectorAngle[{1, 2}, {-2, -4}]
Out[3]= Pi
```

```mathematica
In[4]:= VectorAngle[{1, 2, 3}, {4, 5, 6}]
Out[4]= ArcCos[16/7 Sqrt[2/11]]
```

In radians

```mathematica
In[5]:= VectorAngle[{1., 2., 3.}, {4., 5., 6.}]
Out[5]= 0.225726
```

Parallel vectors give zero, without a rounding error

```mathematica
In[6]:= VectorAngle[{1., 2.}, {2., 4.}]
Out[6]= 0.0
```

A general formula

```mathematica
In[7]:= VectorAngle[{1, 0}, {x, y}]
Out[7]= ArcCos[Conjugate[x]/Sqrt[Abs[x]^2 + Abs[y]^2]]
```

Between the diagonal and an edge of a cube, in degrees

```mathematica
In[8]:= N[VectorAngle[{1, 1, 1}, {1, 0, 0}]/Degree]
Out[8]= 54.7356
```

The bond angle of methane

```mathematica
In[9]:= VectorAngle[{1, 1, 1}, {-1, -1, 1}] == ArcCos[-1/3]
Out[9]= True
```

The angles of a 3-4-5 triangle

```mathematica
In[10]:= With[{a = {0, 0}, b = {4, 0}, c = {0, 3}}, N[{VectorAngle[b - a, c - a], VectorAngle[a - b, c - b], VectorAngle[a - c, b - c]}]]
Out[10]= {1.5708, 0.643501, 0.927295}
```

A zero vector has no direction, so this stays as it is

```mathematica
In[11]:= VectorAngle[{1, 0}, {0, 0}]
Out[11]= VectorAngle[{1, 0}, {0, 0}]
```

## Implementation notes

**Algorithm.** `builtin_vectorangle` evaluates the norms of both vectors first and declines if either is zero. Then there are two cases.

Exact or symbolic vectors use the definition `ArcCos[u . Conjugate[v]/(Norm[u] Norm[v])]`. The evaluator simplifies the argument and recognises the special values of `ArcCos`.

If any component is an inexact number, the formula is `2 ArcTan[|a + b|, |a - b|]`, where `a` and `b` are the vectors divided by their norms. The cosine is flat near 0 and `Pi`, so for nearly parallel vectors `ArcCos` of a rounded cosine would lose about half of the digits. The arctangent form keeps them, and its result can never be complex or outside the range from 0 to `Pi`.

**Data structures.** None of its own. The call is rewritten in terms of `Norm`, `Dot`, `Plus` and `ArcTan`, which work at the precision of the components.

**Complexity / limits.** Linear in the length of the vectors. Both arguments must be lists of equal, nonzero length. Attribute: `Protected`; the function is not `Listable`, since its arguments are lists.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/stats/means_extra.c`](https://github.com/stblake/mathilda/blob/main/src/stats/means_extra.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `VectorAngle[u, v]` is `ArcCos[u . v/(Norm[u] Norm[v])]`, between 0 and `Pi`. The order of the vectors does not matter and neither do their lengths.
- The two vectors must be lists of the same length. Otherwise, and for a zero vector, the call stays unevaluated.
- For a signed angle in the plane use `ArcTan[x, y]`.
- See also `Dot`, `Norm`, `ArcCos`, `Projection`.
