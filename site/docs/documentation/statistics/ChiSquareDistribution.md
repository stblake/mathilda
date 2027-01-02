# ChiSquareDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ChiSquareDistribution[nu]`**

represents the chi-square distribution with nu \> 0 degrees of freedom: PDF x^(nu/2-1) E^(-x/2)/(2^(nu/2) Gamma\[nu/2\]) for x \> 0, CDF GammaRegularized\[nu/2, 0, x/2\], Mean nu, Variance 2 nu. Quantile and InverseCDF give 2 InverseGammaRegularized\[nu/2, 0, q\].

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The distribution of a sum of n squared standard normal variables

```mathematica
In[1]:= PDF[ChiSquareDistribution[n], x]
Out[1]= Piecewise[{{x^(-1 + 1/2 n)/(2^(1/2 n) E^(1/2 x) Gamma[1/2 n]), x > 0}}, 0]
```

```mathematica
In[2]:= PDF[ChiSquareDistribution[4], 2]
Out[2]= 1/(2 E)

In[3]:= CDF[ChiSquareDistribution[3], x]
Out[3]= Piecewise[{{GammaRegularized[3/2, 0, 1/2 x], x > 0}}, 0]

In[4]:= {Mean[ChiSquareDistribution[n]], Variance[ChiSquareDistribution[n]]}
Out[4]= {n, 2 n}
```

An exact probability stays exact

```mathematica
In[5]:= Quantile[ChiSquareDistribution[3], 1/2]
Out[5]= 2 InverseGammaRegularized[3/2, 0, 1/2]
```

The 5% critical value with 2 degrees of freedom

```mathematica
In[6]:= Quantile[ChiSquareDistribution[2], 0.95]
Out[6]= 5.99146
```

A 30-digit probability gives a 30-digit quantile

```mathematica
In[7]:= Quantile[ChiSquareDistribution[3], 0.95`30]
Out[7]= 7.81472790325117995526899487352
```

Application: 120 throws of a die, 20 expected per face

```mathematica
In[8]:= obs = {18, 22, 16, 25, 12, 27}; chi2 = Total[(obs - 20)^2/20]
Out[8]= 81/10
```

The p-value of the goodness-of-fit test with 6 - 1 degrees of freedom

```mathematica
In[9]:= 1 - CDF[ChiSquareDistribution[5], N[chi2]]
Out[9]= 0.15081
```

The square of a normal variable is below 4 when the variable is between -2 and 2

```mathematica
In[10]:= CDF[ChiSquareDistribution[1], 4.] - (CDF[NormalDistribution[], 2.] - CDF[NormalDistribution[], -2.])
Out[10]= 0.0
```

A parameter that is not positive gives a message and stays unevaluated

```mathematica
In[11]:= Mean[ChiSquareDistribution[-1]]
Out[11]= Mean[ChiSquareDistribution[-1]]
```

## Implementation notes

**Algorithm.** `ChiSquareDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_extra`, where `xread` checks the parameter and `chi_point` builds the formula. The density is `x^(nu/2-1) E^(-x/2)/(2^(nu/2) Gamma[nu/2])`, the CDF `GammaRegularized[nu/2, 0, x/2]` and the quantile `2 InverseGammaRegularized[nu/2, 0, q]`. The mean is `nu` and the variance `2 nu`.

A numeric point at or below zero gives 0. A symbolic point gives a `Piecewise`, and a symbolic probability a `ConditionalExpression`. The formula is built as an expression and evaluated, so exact input stays exact, and approximate input takes the machine or arbitrary-precision kernel of the incomplete gamma function. `inexact_contagion` rounds the result to the least precision of the inputs.

**Data structures.** Plain expressions. A list of points is handled one element at a time.

**Complexity / limits.** One incomplete gamma evaluation or inversion per point. A nonpositive parameter gives `ChiSquareDistribution::posprm` and a probability outside `[0, 1]` leaves `Quantile` unevaluated. The sampler in `dist.c` has no case for this head, so `RandomVariate` stays unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist_extra.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_extra.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)

## Notes & additional examples

### Notes

`ChiSquareDistribution[nu]` has `nu` degrees of freedom. `nu` must be positive and does not have to be an integer. The density is zero for `x <= 0`.

`PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Variance`, `Median` and `StandardDeviation` read it. `RandomVariate` does not support this head; draw from the equal distribution `GammaDistribution[nu/2, 2]` instead.

See also: `GammaDistribution`, `StudentTDistribution`, `FRatioDistribution`, `NormalDistribution`.
