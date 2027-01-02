# BetaDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BetaDistribution[a, b]`**

represents the beta distribution on \[0, 1\] with shape parameters a, b \> 0: PDF x^(a-1) (1-x)^(b-1)/Beta\[a, b\], CDF BetaRegularized\[x, a, b\], Quantile InverseBetaRegularized\[q, a, b\], Mean a/(a+b), Variance a b/((a+b)^2 (1+a+b)). Supported by PDF, CDF, Quantile, InverseCDF, Mean, Median, Variance and RandomVariate.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The density, zero outside the unit interval

```mathematica
In[1]:= PDF[BetaDistribution[2, 3], x]
Out[1]= Piecewise[{{12 (1 - x)^2 x, 0 < x < 1}}, 0]
```

An exact point gives an exact value

```mathematica
In[2]:= PDF[BetaDistribution[2, 3], 1/4]
Out[2]= 27/16
```

The probability of a value below 1/2

```mathematica
In[3]:= CDF[BetaDistribution[2, 3], 1/2]
Out[3]= 11/16
```

A list of points gives a list

```mathematica
In[4]:= CDF[BetaDistribution[2, 3], {0.25, 0.5, 0.75}]
Out[4]= {0.261719, 0.6875, 0.949219}
```

Moments for symbolic parameters

```mathematica
In[5]:= {Mean[BetaDistribution[a, b]], Variance[BetaDistribution[a, b]]}
Out[5]= {a/(a + b), (a b)/((a + b)^2 (1 + a + b))}
```

The mean from its definition, a/(a + b)

```mathematica
In[6]:= Integrate[x PDF[BetaDistribution[2, 3], x], {x, 0, 1}]
Out[6]= 2/5
```

The point with 95% of the probability below it

```mathematica
In[7]:= Quantile[BetaDistribution[2, 3], 0.95]
Out[7]= 0.751395
```

Quantile inverts CDF

```mathematica
In[8]:= CDF[BetaDistribution[2, 3], Quantile[BetaDistribution[2, 3], 0.95]]
Out[8]= 0.95
```

With both parameters 1 the distribution is uniform

```mathematica
In[9]:= PDF[BetaDistribution[1, 1], 1/3]
Out[9]= 1
```

Application: after 7 successes in 10 trials and a flat prior, a 95% interval for the success rate

```mathematica
In[10]:= Quantile[BetaDistribution[7 + 1, 3 + 1], {0.025, 0.975}]
Out[10]= {0.390257, 0.890737}
```

Close to the exact mean 2/5

```mathematica
In[11]:= SeedRandom[1]; Mean[RandomVariate[BetaDistribution[2, 3], 10000]]
Out[11]= 0.40158
```

## Implementation notes

**Algorithm.** `BetaDistribution` is an inert head. The property functions (`PDF`, `CDF`, `Quantile`, `Mean`, `Variance`, `Median`) call `ml_dist_closed_form` in `dist_formula.c`, which passes this head to `ml_dist_betagamma`. That function finds the head's row in the table `BG` and applies the formula stored there to the parameters and the point. The row holds the density `x^(a-1) (1-x)^(b-1)/Beta[a, b]`, the CDF `BetaRegularized[x, a, b]`, the quantile `InverseBetaRegularized[q, a, b]`, the mean `a/(a+b)` and the variance `a b/((a+b)^2 (1+a+b))`.

A numeric point takes the plain formula. A symbolic point takes a second version that returns a `Piecewise`, and a symbolic probability gives a `ConditionalExpression`. Precision follows from the special function called: machine input uses its machine kernel, higher precision its arbitrary-precision path.

`RandomVariate` samples by inversion (`bg_randomvariate` in `dist.c`): uniform draws are passed to the quantile.

**Data structures.** Each table row is a set of pure functions stored as text and parsed when used. A list of probabilities is sent to the inverse function in one call, as a packed vector when possible.

**Complexity / limits.** One evaluation of the incomplete beta function or its inverse per point. `bg_params_ok` rejects nonpositive numeric parameters with `BetaDistribution::posprm`. A probability outside `[0, 1]` leaves `Quantile` unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist_betagamma.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_betagamma.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)

## Notes & additional examples

### Notes

`BetaDistribution[a, b]` is the continuous distribution on `0 < x < 1` with density proportional to `x^(a-1) (1-x)^(b-1)`. Both shape parameters must be positive; a numeric parameter that is not gives the message `BetaDistribution::posprm` and the property stays unevaluated.

The object itself stays as written. It is read by `PDF`, `CDF`, `Quantile` (also `InverseCDF`), `Mean`, `Median`, `Variance`, `StandardDeviation` and `RandomVariate`. Exact input gives exact output, and approximate input gives a number.

See also: `GammaDistribution`, `BetaRegularized`, `InverseBetaRegularized`.
