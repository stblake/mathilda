# ErlangDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ErlangDistribution[k, l]`**

represents the Erlang distribution with integer shape k \> 0 and rate l \> 0 (GammaDistribution\[k, 1/l\]): CDF GammaRegularized\[k, 0, l x\], Quantile InverseGammaRegularized\[k, 0, q\]/l, Mean k/l, Variance k/l^2.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The waiting time for k events that arrive at rate r

```mathematica
In[1]:= PDF[ErlangDistribution[k, r], x]
Out[1]= Piecewise[{{(r^k x^(-1 + k))/(E^(r x) Gamma[k]), x > 0}}, 0]
```

```mathematica
In[2]:= PDF[ErlangDistribution[3, 2], 1]
Out[2]= 4/E^2
```

The chance that the third event comes before time 1

```mathematica
In[3]:= CDF[ErlangDistribution[3, 2], 1.]
Out[3]= 0.323324
```

```mathematica
In[4]:= {Mean[ErlangDistribution[k, r]], Variance[ErlangDistribution[k, r]]}
Out[4]= {k/r, k/r^2}
```

Quantiles for a list of probabilities

```mathematica
In[5]:= Quantile[ErlangDistribution[3, 2], {0.05, 0.5, 0.95}]
Out[5]= {0.408846, 1.33703, 3.1479}
```

The same as a gamma distribution whose scale is 1/rate

```mathematica
In[6]:= PDF[ErlangDistribution[3, 2], 1] == PDF[GammaDistribution[3, 1/2], 1]
Out[6]= True
```

The third event is late exactly when at most 2 events happen by time 1, so the two add to 1

```mathematica
In[7]:= CDF[ErlangDistribution[3, 2], 1.] + CDF[PoissonDistribution[2.], 2]
Out[7]= 1.0
```

The first parameter must be a positive integer, so this stays unevaluated with a message

```mathematica
In[8]:= Mean[ErlangDistribution[5/2, 1]]
Out[8]= Mean[ErlangDistribution[5/2, 1]]
```

Close to the exact mean 3/2

```mathematica
In[9]:= SeedRandom[1]; Mean[RandomVariate[ErlangDistribution[3, 2], 10000]]
Out[9]= 1.50609
```

Application: two calls arrive per minute; the chance that ten calls take more than 6 minutes

```mathematica
In[10]:= 1 - CDF[ErlangDistribution[10, 2.], 6]
Out[10]= 0.242392
```

## Implementation notes

**Algorithm.** `ErlangDistribution` is an inert head read by the distribution functions. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_betagamma`, which applies the formulas in its row of the table `BG`: density `l^k x^(k-1)/(E^(l x) Gamma[k])` for `x > 0`, CDF `GammaRegularized[k, 0, l x]`, quantile `InverseGammaRegularized[k, 0, q]/l`, mean `k/l` and variance `k/l^2`.

A numeric point takes the plain formula, a symbolic point a `Piecewise`, and a symbolic probability a `ConditionalExpression`. `RandomVariate` samples by inversion through the quantile (`bg_randomvariate` in `dist.c`).

**Data structures.** The row has the flag `int_first`, which makes `bg_params_ok` require that a numeric `k` is a positive integer. The formulas are pure functions stored as text. A list of probabilities is passed to the inverse gamma function in one call, packed when it can be.

**Complexity / limits.** One incomplete gamma evaluation or inversion per point. A `k` that is not a positive integer gives `ErlangDistribution::posint`, and a nonpositive rate `ErlangDistribution::posprm`; the call then stays unevaluated. Symbolic parameters are accepted without a check. `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist_betagamma.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_betagamma.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)

## Notes & additional examples

### Notes

`ErlangDistribution[k, l]` is the distribution of the sum of `k` independent exponential waiting times with rate `l`. The second parameter is a **rate**, unlike the scale in `GammaDistribution`; the mean is `k/l`.

`k` must be a positive integer (`ErlangDistribution::posint`) and `l` must be positive (`ErlangDistribution::posprm`). For a shape that is not an integer use `GammaDistribution[k, 1/l]`.

See also: `GammaDistribution`, `ExponentialDistribution`, `PoissonDistribution`.
