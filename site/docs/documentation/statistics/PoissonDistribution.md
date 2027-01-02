# PoissonDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PoissonDistribution[mu]`**

represents the Poisson distribution with mean mu \> 0: PDF E^-mu mu^k/k!, Mean and Variance mu. Supported by PDF, CDF (a step function), Quantile (least k with CDF \>= q) and InverseCDF.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The chance of 3 events when m are expected

```mathematica
In[1]:= PDF[PoissonDistribution[m], 3]
Out[1]= m^3/(6 E^m)
```

```mathematica
In[2]:= PDF[PoissonDistribution[2], {0, 1, 2, 3}]
Out[2]= {1/E^2, 2/E^2, 2/E^2, 4/(3 E^2)}
```

An exact sum of four terms

```mathematica
In[3]:= CDF[PoissonDistribution[2], 3]
Out[3]= 19/(3 E^2)
```

The same as a number

```mathematica
In[4]:= CDF[PoissonDistribution[2], 3.]
Out[4]= 0.857123
```

The least k whose CDF reaches the probability

```mathematica
In[5]:= Quantile[PoissonDistribution[4], {0.05, 0.5, 0.95}]
Out[5]= {1, 4, 8}
```

Mean and variance are equal

```mathematica
In[6]:= {Mean[PoissonDistribution[m]], Variance[PoissonDistribution[m]]}
Out[6]= {m, m}
```

A symbolic point gives a Piecewise

```mathematica
In[7]:= PDF[PoissonDistribution[m], k]
Out[7]= Piecewise[{{m^k/(E^m Factorial[k]), Element[k, Integers] && k >= 0}}, 0]
```

Large means do not overflow

```mathematica
In[8]:= PDF[PoissonDistribution[10.^8], 10^8]
Out[8]= 0.0000398942
```

The limit of many trials with a small success probability

```mathematica
In[9]:= PDF[PoissonDistribution[3.], 2] - PDF[BinomialDistribution[10^6, 3.*10^-6], 2]
Out[9]= -1.12021*^-7
```

The probabilities add to 1

```mathematica
In[10]:= N[Sum[PDF[PoissonDistribution[2], k], {k, 0, 20}]]
Out[10]= 1.0
```

Application: a server gets 4 requests per second on average; the chance of more than 8 in one second

```mathematica
In[11]:= 1 - CDF[PoissonDistribution[4.], 8]
Out[11]= 0.0213634
```

## Implementation notes

**Algorithm.** `PoissonDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_extra`, and `pois_point` answers one point at a time.

- `PDF`: exact input gives `E^-mu mu^k/k!`. Machine input calls `pois_pmf_d`, Loader's saddle-point form, which takes constant time for any `k` and does not overflow.
- `CDF`: the sum `E^-mu Sum[mu^j/j!]` up to `Floor[x]` when that is at most 200, otherwise `GammaRegularized[k+1, mu]`.
- `Quantile`: for exact input the partial sums are compared with `q E^mu` exactly. For machine input `disc_quantile` scans the probabilities in a window around the mean, from the lower end for `q <= 1/2` and from the upper end otherwise, so that a `q` very close to 1 keeps its digits. A relative tolerance of `1e-12` keeps ties from rounding up.

Mean and variance are both `mu`. A symbolic point gives a `Piecewise`.

**Data structures.** Expressions for exact work, `double` for the machine path. A list of points is mapped element by element.

**Complexity / limits.** The exact quantile search stops after 5000 terms and then leaves the call unevaluated. `RandomVariate` has no case for this head. A negative `mu` gives `PoissonDistribution::posprm`. `Protected`.

**Attributes:** `Protected`.

## References

- C. Loader, *Fast and Accurate Computation of Binomial Probabilities* (2000).
- Source: [`src/ml/dist_extra.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_extra.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)

## Notes & additional examples

### Notes

`PoissonDistribution[mu]` counts events that happen independently at a constant average rate, with `mu` expected. `mu` may be symbolic. A negative number gives `PoissonDistribution::posprm`; `mu = 0` is allowed and puts all probability at 0.

`PDF` is zero away from the nonnegative integers, and `CDF` is a step function. `RandomVariate` does not support this head.

See also: `BinomialDistribution`, `ExponentialDistribution`, `ErlangDistribution`, `GammaRegularized`.
