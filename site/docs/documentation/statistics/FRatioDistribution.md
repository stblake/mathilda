# FRatioDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FRatioDistribution[n, m]`**

represents the F-ratio distribution with n, m \> 0 degrees of freedom: CDF BetaRegularized\[n x/(m + n x), n/2, m/2\], Quantile m (-1 + 1/InverseBetaRegularized\[1, -q, m/2, n/2\])/n.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

2 numerator and 4 denominator degrees of freedom

```mathematica
In[1]:= PDF[FRatioDistribution[2, 4], x]
Out[1]= Piecewise[{{64/(4 + 2 x)^3, x > 0}}, 0]
```

An exact probability

```mathematica
In[2]:= CDF[FRatioDistribution[2, 4], 1]
Out[2]= 5/9
```

The 5% critical value

```mathematica
In[3]:= Quantile[FRatioDistribution[3, 20], 0.95]
Out[3]= 3.09839
```

Quantile inverts CDF

```mathematica
In[4]:= CDF[FRatioDistribution[3, 20], Quantile[FRatioDistribution[3, 20], 0.95]]
Out[4]= 0.95
```

```mathematica
In[5]:= {Mean[FRatioDistribution[3, 20]], Variance[FRatioDistribution[3, 20]]}
Out[5]= {10/9, 175/162}
```

The mean exists only for m > 2

```mathematica
In[6]:= Mean[FRatioDistribution[n, m]]
Out[6]= Piecewise[{{m/(-2 + m), m > 2}}, Indeterminate]
```

The variance needs m > 4

```mathematica
In[7]:= Variance[FRatioDistribution[3, 4]]
Out[7]= Indeterminate
```

The square of a t variable with m degrees of freedom has the F distribution with 1 and m

```mathematica
In[8]:= CDF[FRatioDistribution[1, 7], 4.] - (2 CDF[StudentTDistribution[7], 2.] - 1)
Out[8]= 0.0
```

Application: do two samples have the same variance?

```mathematica
In[9]:= a = {20.1, 21.3, 19.8, 22.0}; b = {18.2, 24.9, 16.5, 26.1}; f = Variance[b]/Variance[a]
Out[9]= 21.5684
```

The one-sided p-value

```mathematica
In[10]:= 1 - CDF[FRatioDistribution[3, 3], f]
Out[10]= 0.0156221
```

Near the exact mean 10/9

```mathematica
In[11]:= SeedRandom[1]; Mean[RandomVariate[FRatioDistribution[3, 20], 20000]]
Out[11]= 1.11263
```

## Implementation notes

**Algorithm.** `FRatioDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_betagamma`, which applies the formulas in its row of the table `BG`. The density is `m^(m/2) n^(n/2) x^(n/2-1) (m+n x)^(-(m+n)/2)/Beta[n/2, m/2]` for `x > 0`. The CDF is `BetaRegularized[n x/(m+n x), n/2, m/2]`. The quantile is `m (-1 + 1/InverseBetaRegularized[1, -q, m/2, n/2])/n`, where the four-argument inverse is taken from the upper end.

The mean and variance are `Piecewise` conditions on `m`; they are `Indeterminate` for `m <= 2` and `m <= 4`. `RandomVariate` samples by inversion (`bg_randomvariate` in `dist.c`).

**Data structures.** Pure functions stored as text and parsed when used. A list of points is mapped element by element.

**Complexity / limits.** One incomplete beta evaluation or inversion per point. Exact input gives exact output, and approximate input keeps its precision. A nonpositive numeric parameter gives `FRatioDistribution::posprm`; a probability outside `[0, 1]` leaves `Quantile` unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist_betagamma.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_betagamma.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)

## Notes & additional examples

### Notes

`FRatioDistribution[n, m]` is the distribution of the ratio of two independent chi-square variables, each divided by its degrees of freedom: `n` for the numerator and `m` for the denominator. Both must be positive. The density is zero for `x <= 0`.

The mean is `m/(m-2)` for `m > 2` and the variance exists for `m > 4`; otherwise the property is `Indeterminate`.

See also: `ChiSquareDistribution`, `StudentTDistribution`, `BetaRegularized`.
