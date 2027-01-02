# ComposeSeries

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ComposeSeries[s1, s2, ...]`**

composes the power series s1, s2, ...: the variable of s1 is replaced by s2, whose variable is replaced by s3, and so on. Each inner series must vanish at, or tend to, the expansion point of the one it is substituted into.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= ComposeSeries[Series[Exp[x], {x, 0, 4}], Series[Sin[x], {x, 0, 4}]]
Out[1]= 1 + x + 1/2 x^2 - 1/8 x^4 + O[x]^5
```

The same expansion, made directly

```mathematica
In[2]:= Series[Exp[Sin[x]], {x, 0, 4}]
Out[2]= 1 + x + 1/2 x^2 - 1/8 x^4 + O[x]^5
```

The inner series starts at the point of the outer one

```mathematica
In[3]:= ComposeSeries[Series[Log[x], {x, 1, 3}], Series[Cos[t], {t, 0, 4}]]
Out[3]= -1/2 t^2 - 1/12 t^4 + O[t]^5
```

Three series, the last one innermost

```mathematica
In[4]:= ComposeSeries[Series[Exp[x], {x, 0, 3}], Series[x^2, {x, 0, 5}], Series[Sin[x], {x, 0, 4}]]
Out[4]= 1 + x^2 + 1/6 x^4 + O[x]^6
```

A function and its inverse

```mathematica
In[5]:= ComposeSeries[Series[Sin[x], {x, 0, 5}], Series[ArcSin[x], {x, 0, 5}]]
Out[5]= x + O[x]^6
```

Into another variable

```mathematica
In[6]:= ComposeSeries[Series[1/(1 - x), {x, 0, 3}], y + y^2 + O[y]^4]
Out[6]= 1 + y + 2 y^2 + 3 y^3 + O[y]^4
```

Symbolic coefficients

```mathematica
In[7]:= ComposeSeries[Series[f[x], {x, 0, 2}], Series[x + a x^2, {x, 0, 3}]]
Out[7]= f[0] + Derivative[1][f][0] x + (a Derivative[1][f][0] + 1/2 Derivative[2][f][0]) x^2 + O[x]^3
```

Fractional powers

```mathematica
In[8]:= ComposeSeries[Series[Sqrt[x], {x, 0, 2}], Series[Sin[x], {x, 0, 5}]]
Out[8]= Sqrt[x] + O[x]^(5/2)
```

Negative powers

```mathematica
In[9]:= ComposeSeries[Series[1/x, {x, 0, 3}], Series[Sin[x], {x, 0, 5}]]
Out[9]= 1/x + 1/6 x + 7/360 x^3 + O[x]^4
```

As a polynomial

```mathematica
In[10]:= Normal[ComposeSeries[Series[Exp[x], {x, 0, 4}], Series[Sin[x], {x, 0, 4}]]]
Out[10]= 1 + x + 1/2 x^2 - 1/8 x^4
```

## Implementation notes

**Algorithm.** `builtin_composeseries` needs at least two `SeriesData` arguments and combines them from the right, two at a time, with `series_compose`:

1. The constant term of the inner series is compared with the expansion point of the outer one. If they differ, the message `SeriesData::scmp` or `SeriesData::scmn` is given and the call stays as it is.
2. The difference `d = inner - point` is formed as a series.
3. The outer polynomial is evaluated at `d` by Horner's scheme. Each step is one multiplication and one addition of series, so the error order is carried along by the series arithmetic.
4. Negative and fractional powers of the outer series are handled by splitting off the lowest power and raising `d` to it.

**Data structures.** `SeriesData` expressions: a coefficient list, the exponent range, and a common denominator for fractional exponents. Coefficients can be any expressions.

**Complexity / limits.** For `n` terms, `n` series products of `O(n^2)` coefficient operations each. Symbolic coefficients can grow fast, because products are expanded. An argument that is not a series object leaves the call unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [SeriesData](../../power-series/SeriesData/), [Protected](../../expression-information/Protected/)

- Source: [`src/calculus/series.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/series.c)
- Specification: [`docs/spec/builtins/power-series.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/power-series.md)
- Tests: [`tests/test_series.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series.c)
- Tests: [`tests/test_seriesdata_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_seriesdata_calculus.c)

## Notes & additional examples

### Notes

`ComposeSeries[s1, s2, ...]` substitutes the series `s2` for the variable of `s1`, then `s3` for the variable of the result, and so on. The arguments are series objects, as made by `Series` or with `O`.

- The constant term of the inner series must equal the expansion point of the outer one. Otherwise the composition is not defined as a power series; the call gives a message and stays unevaluated.
- The result is in the variable of the last series. Its order is the highest that both inputs support.
- See also: `InverseSeries`, `Series`, `Normal`, `O`.
