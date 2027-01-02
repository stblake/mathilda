# StudentTDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StudentTDistribution[n]`**

represents Student's t distribution with n \> 0 degrees of freedom: PDF (n/(n + x^2))^((n+1)/2)/(Sqrt\[n\] Beta\[n/2, 1/2\]), CDF through BetaRegularized, Quantile Sqrt\[n\] Sqrt\[-1 + 1/InverseBetaRegularized\[2 (1-q), n/2, 1/2\]\] above 1/2.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The t distribution with n degrees of freedom

```mathematica
In[1]:= PDF[StudentTDistribution[n], x]
Out[1]= (n/(n + x^2))^(1/2 (1 + n))/(Sqrt[n] Beta[1/2 n, 1/2])
```

```mathematica
In[2]:= PDF[StudentTDistribution[3], 0]
Out[2]= 2/(Sqrt[3] Pi)
```

Symmetric about 0

```mathematica
In[3]:= CDF[StudentTDistribution[5], {-2., 0., 2.}]
Out[3]= {0.0509697, 0.5, 0.94903}
```

The critical value of a two-sided 5% test

```mathematica
In[4]:= Quantile[StudentTDistribution[10], 0.975]
Out[4]= 2.22814
```

```mathematica
In[5]:= {Mean[StudentTDistribution[5]], Variance[StudentTDistribution[5]]}
Out[5]= {0, 5/3}
```

The variance exists only for n > 2

```mathematica
In[6]:= Variance[StudentTDistribution[n]]
Out[6]= Piecewise[{{n/(-2 + n), n > 2}}, Indeterminate]
```

One degree of freedom has no mean

```mathematica
In[7]:= Mean[StudentTDistribution[1]]
Out[7]= Indeterminate
```

With many degrees of freedom it approaches the normal distribution

```mathematica
In[8]:= Quantile[StudentTDistribution[10^6], 0.975] - Quantile[NormalDistribution[], 0.975]
Out[8]= 2.37227*^-6
```

Application: does this sample have mean 5?

```mathematica
In[9]:= d = {5.1, 4.9, 5.6, 5.3, 5.2, 5.8}; t = (Mean[d] - 5)/(StandardDeviation[d]/Sqrt[6])
Out[9]= 2.34229
```

The two-sided p-value

```mathematica
In[10]:= 2 (1 - CDF[StudentTDistribution[5], t])
Out[10]= 0.0661914
```

Near the exact value 10/8

```mathematica
In[11]:= SeedRandom[1]; Variance[RandomVariate[StudentTDistribution[10], 20000]]
Out[11]= 1.24945
```

## Implementation notes

**Algorithm.** `StudentTDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_betagamma`, which applies the formulas in its row of the table `BG`. The density is `(n/(n+x^2))^((1+n)/2)/(Sqrt[n] Beta[n/2, 1/2])`.

The CDF uses a different incomplete beta function on each side: `BetaRegularized[n/(n+x^2), n/2, 1/2]/2` for `x <= 0`, and `(1 + BetaRegularized[x^2/(n+x^2), 1/2, n/2])/2` for `x > 0`. The quantile inverts the lower tail, `-Sqrt[n] Sqrt[-1 + 1/InverseBetaRegularized[2q, n/2, 1/2]]` for `q < 1/2`, and uses the symmetry for `q > 1/2`. The values at `q = 0`, `1/2` and `1` are `-Infinity`, `0` and `Infinity`. The mean and variance are `Piecewise` conditions on `n`.

`RandomVariate` samples by inversion (`bg_randomvariate` in `dist.c`).

**Data structures.** Pure functions stored as text and parsed when used. Lists of points are mapped element by element, because the quantile is a case distinction.

**Complexity / limits.** One incomplete beta evaluation or inversion per point, at the precision of the input. A nonpositive numeric `n` gives `StudentTDistribution::posprm`. `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist_betagamma.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_betagamma.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)

## Notes & additional examples

### Notes

`StudentTDistribution[n]` is the distribution of a sample mean's error divided by its estimated standard error, with `n` degrees of freedom. `n` must be positive and can be any real number. The tails are heavier than those of the normal distribution: the mean exists for `n > 1` and the variance for `n > 2`, and outside those ranges the property is `Indeterminate`.

Only the one-parameter form is supported; there is no location and scale form.

See also: `NormalDistribution`, `FRatioDistribution`, `ChiSquareDistribution`.
