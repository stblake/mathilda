# InverseSeries

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseSeries[s]`**

gives the series of the inverse function of the power series s (s = a0 + a1 (x - x0) + ..., a1 != 0), by series reversion, to the order of s.

**`InverseSeries[s, y]`**

writes the result in the variable y.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= InverseSeries[Series[Sin[x], {x, 0, 7}], y]
Out[1]= y + 1/6 y^3 + 3/40 y^5 + 5/112 y^7 + O[y]^8
```

The same expansion, made directly

```mathematica
In[2]:= Series[ArcSin[y], {y, 0, 7}]
Out[2]= y + 1/6 y^3 + 3/40 y^5 + 5/112 y^7 + O[y]^8
```

Without a second argument the variable is kept

```mathematica
In[3]:= InverseSeries[Series[Sin[x], {x, 0, 5}]]
Out[3]= x + 1/6 x^3 + 3/40 x^5 + O[x]^6
```

The general formula

```mathematica
In[4]:= InverseSeries[x + a x^2 + b x^3 + O[x]^4, y]
Out[4]= y - a y^2 + (2 a^2 - b) y^3 + O[y]^4
```

The series of ProductLog

```mathematica
In[5]:= InverseSeries[Series[x Exp[x], {x, 0, 5}], y]
Out[5]= y - y^2 + 3/2 y^3 - 8/3 y^4 + 125/24 y^5 + O[y]^6
```

About 1, the value at the expansion point

```mathematica
In[6]:= InverseSeries[Series[Exp[x], {x, 0, 4}], y]
Out[6]= (y - 1) - 1/2 (y - 1)^2 + 1/3 (y - 1)^3 - 1/4 (y - 1)^4 + O[y - 1]^5
```

A double zero gives fractional powers

```mathematica
In[7]:= InverseSeries[Series[x^2 + x^3, {x, 0, 5}], y]
Out[7]= Sqrt[y] - 1/2 y + 5/8 y^(3/2) - y^2 + O[y]^(5/2)
```

Composition gives the identity

```mathematica
In[8]:= ComposeSeries[Series[Tan[x], {x, 0, 5}], InverseSeries[Series[Tan[x], {x, 0, 5}]]]
Out[8]= x + O[x]^6
```

Kepler's equation m = x - e Sin[x] for small m

```mathematica
In[9]:= InverseSeries[Series[x - e Sin[x], {x, 0, 3}], m]
Out[9]= -m/(-1 + e) - (e m^3)/(6 - 24 e + 36 e^2 - 24 e^3 + 6 e^4) + O[m]^4
```

An approximate root of x + x^2 == 0.1

```mathematica
In[10]:= Normal[InverseSeries[Series[x + x^2, {x, 0, 4}], y]] /. y -> 0.1
Out[10]= 0.0915
```

```mathematica
In[11]:= (-1 + Sqrt[1.4])/2
Out[11]= 0.091608
```

## Implementation notes

**Algorithm.** `builtin_inverseseries` takes a `SeriesData` object for `f(x)` about `x0`. The constant term becomes the expansion point of the result.

- Leading power 1: the coefficients of the inverse are found one at a time. The unknown coefficient of each order enters the condition `f(g(y)) = y` linearly, divided by the linear coefficient of `f`, which must not be zero.
- Any other positive leading power: `series_inverse_puiseux` in `series.c` takes the root first. It writes `f = a x^p (1 + ...)`, solves `f = y` for the series in `t = (y/a)^(1/p)`, and returns a series with fractional exponents.

Anything else leaves the call unevaluated.

**Data structures.** `SeriesData` expressions: a coefficient list, the exponent range, and a common denominator for fractional exponents. Coefficients can be any expressions, so a general formula with letters can be made.

**Complexity / limits.** The work is polynomial in the number of terms for numeric coefficients. Symbolic coefficients grow quickly with the order. The result has as many correct terms as the input. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ArcSin](../../elementary-functions/ArcSin/), [Protected](../../expression-information/Protected/)

- Source: [`src/calculus/transforms_extra.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/transforms_extra.c)
- Specification: [`docs/spec/builtins/power-series.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/power-series.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_series.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series.c)

## Notes & additional examples

### Notes

`InverseSeries[s, y]` gives the series of the inverse function: if `s` is the series of `y = f(x)`, the result is the series of `x` in powers of `y - f(x0)`. `InverseSeries[s]` uses the variable of `s` for the result.

- If the series starts with the linear term, the inverse is an ordinary power series. If it starts with a power `p`, the inverse is a series in the `p`-th root, on the principal branch.
- A series with a pole, such as that of `1/x`, is not inverted and the call stays unevaluated.
- Apply `Normal` before you substitute a number for the variable.
- See also: `ComposeSeries`, `Series`, `InverseFunction`, `O`.
