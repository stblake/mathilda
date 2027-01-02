# GammaDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GammaDistribution[a, b]`**

represents the gamma distribution with shape a \> 0 and scale b \> 0: PDF x^(a-1) E^(-x/b)/(b^a Gamma\[a\]) for x \> 0, CDF GammaRegularized\[a, 0, x/b\], Quantile b InverseGammaRegularized\[a, 0, q\], Mean a b, Variance a b^2. Supported by PDF, CDF, Quantile, InverseCDF, Mean, Median, Variance and RandomVariate.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Shape a, scale b

```mathematica
In[1]:= PDF[GammaDistribution[a, b], x]
Out[1]= Piecewise[{{x^(-1 + a)/(b^a E^(x/b) Gamma[a]), x > 0}}, 0]
```

A regularized incomplete gamma function

```mathematica
In[2]:= CDF[GammaDistribution[2, 3], x]
Out[2]= Piecewise[{{GammaRegularized[2, 0, 1/3 x], x > 0}}, 0]
```

The probability of a value below the mean

```mathematica
In[3]:= N[CDF[GammaDistribution[2, 3], 6]]
Out[3]= 0.593994
```

```mathematica
In[4]:= {Mean[GammaDistribution[a, b]], Variance[GammaDistribution[a, b]], StandardDeviation[GammaDistribution[2, 3]]}
Out[4]= {a b, a b^2, 3 Sqrt[2]}
```

An exact probability stays in terms of the inverse function

```mathematica
In[5]:= Quantile[GammaDistribution[2, 3], 1/2]
Out[5]= 3 InverseGammaRegularized[2, 0, 1/2]
```

An approximate one gives a number

```mathematica
In[6]:= Quantile[GammaDistribution[2, 3], 0.5]
Out[6]= 5.03504
```

Several probabilities at once

```mathematica
In[7]:= Quantile[GammaDistribution[2, 3], {0.1, 0.5, 0.9}]
Out[7]= {1.59543, 5.03504, 11.6692}
```

Shape 1 is the exponential distribution with rate 1/b

```mathematica
In[8]:= PDF[GammaDistribution[1, 1/3], 2] == PDF[ExponentialDistribution[3], 2]
Out[8]= True
```

Shape n/2 and scale 2 give chi-square with n degrees of freedom

```mathematica
In[9]:= PDF[GammaDistribution[5/2, 2], 3] == PDF[ChiSquareDistribution[5], 3]
Out[9]= True
```

Application: components fail every 10 hours on average; the chance that the third failure comes after 45 hours

```mathematica
In[10]:= 1 - CDF[GammaDistribution[3, 10.], 45]
Out[10]= 0.173578
```

Close to the exact mean 6

```mathematica
In[11]:= SeedRandom[1]; Mean[RandomVariate[GammaDistribution[2, 3], 10000]]
Out[11]= 6.02853
```

## Implementation notes

**Algorithm.** `GammaDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_betagamma`, which applies the formulas in its row of the table `BG`. The density is `x^(a-1)/(b^a E^(x/b) Gamma[a])` for `x > 0`, the CDF is `GammaRegularized[a, 0, x/b]`, the quantile is `b InverseGammaRegularized[a, 0, q]`, the mean is `a b`, the variance is `a b^2`, and the median is the quantile at 1/2.

A numeric point is substituted into the plain formula. A symbolic point gives a `Piecewise`, and a symbolic probability a `ConditionalExpression` valid on `0 <= q <= 1`. Exact probabilities stay as exact inverse functions. Approximate ones are evaluated by the inverse function's machine or arbitrary-precision kernel.

`RandomVariate` uses inversion: `bg_randomvariate` in `dist.c` draws uniforms from the stream set by `SeedRandom` and maps them through the quantile.

**Data structures.** The formulas are pure functions stored as text, parsed when used. A list of probabilities goes to the inverse in one call and stays a packed vector.

**Complexity / limits.** One incomplete gamma evaluation or inversion per point. Nonpositive numeric parameters give `GammaDistribution::posprm`. A probability outside `[0, 1]` leaves `Quantile` unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist_betagamma.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_betagamma.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)

## Notes & additional examples

### Notes

`GammaDistribution[a, b]` has **shape** `a` and **scale** `b`, so its mean is `a b`. Some texts use a rate in the second place; `ErlangDistribution[k, l]` does that here, for an integer shape. The density is zero for `x <= 0`.

Both parameters must be positive. The object stays as written and is read by `PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Median`, `Variance`, `StandardDeviation` and `RandomVariate`.

See also: `ErlangDistribution`, `ChiSquareDistribution`, `ExponentialDistribution`, `GammaRegularized`.
