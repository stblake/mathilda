# BinomialDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BinomialDistribution[n, p]`**

represents the binomial distribution of the number of successes in n \>= 0 trials of probability p: PDF Binomial\[n, k\] p^k (1-p)^(n-k), Mean n p, Variance n p (1-p). Supported by PDF, CDF (a step function), Quantile (least k with CDF \>= q) and InverseCDF.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The chance of exactly 2 successes in 5 trials

```mathematica
In[1]:= PDF[BinomialDistribution[5, p], 2]
Out[1]= 10 (1 - p)^3 p^2
```

The whole distribution

```mathematica
In[2]:= PDF[BinomialDistribution[4, 1/2], {0, 1, 2, 3, 4}]
Out[2]= {1/16, 1/4, 3/8, 1/4, 1/16}
```

At most 3 heads in 10 tosses

```mathematica
In[3]:= CDF[BinomialDistribution[10, 1/2], 3]
Out[3]= 11/64
```

The CDF is a step function; an approximate point gives a number

```mathematica
In[4]:= CDF[BinomialDistribution[10, 1/2], 3.7]
Out[4]= 0.171875
```

The least k whose CDF reaches the probability

```mathematica
In[5]:= Quantile[BinomialDistribution[10, 1/2], {1/10, 1/2, 9/10}]
Out[5]= {3, 5, 7}
```

```mathematica
In[6]:= {Mean[BinomialDistribution[20, p]], Variance[BinomialDistribution[20, p]]}
Out[6]= {20 p, 20 (1 - p) p}
```

Zero away from the integers

```mathematica
In[7]:= PDF[BinomialDistribution[3, 1/3], 3/2]
Out[7]= 0
```

A symbolic point gives a Piecewise

```mathematica
In[8]:= PDF[BinomialDistribution[3, 1/3], x]
Out[8]= Piecewise[{{1/27 2^(3 - x) Binomial[3, x], Element[x, Integers] && 0 <= x <= 3}}, 0]
```

Large n is no problem for machine numbers

```mathematica
In[9]:= PDF[BinomialDistribution[10^9, 0.5], 5*10^8]
Out[9]= 0.0000252313
```

The same value from the normal approximation

```mathematica
In[10]:= 1/Sqrt[2. Pi 10^9/4]
Out[10]= 0.0000252313
```

Application: 3% of parts are defective; the chance of more than 5 bad parts in a box of 100

```mathematica
In[11]:= 1 - CDF[BinomialDistribution[100, 0.03], 5]
Out[11]= 0.0808371
```

## Implementation notes

**Algorithm.** `BinomialDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_extra`, and `bin_point` answers one point at a time.

- `PDF`: exact input gives `Binomial[n, k] p^k (1-p)^(n-k)`. Machine input calls `bin_pmf_d`, which uses the product directly for `n <= 40` and Loader's saddle-point form above that, in constant time for any `n`.
- `CDF`: the sum of the probabilities up to `Floor[x]` when that is at most 200, otherwise `BetaRegularized[1-p, n-k, k+1]`.
- `Quantile`: for exact input the partial sums are compared with `q` exactly. For machine input `disc_quantile` scans a window around the mean, from the lower end for `q <= 1/2` and from the upper end otherwise. A relative tolerance of `1e-12` keeps ties from rounding up.

The mean is `n p` and the variance `n p (1-p)`. A symbolic point gives a `Piecewise`.

**Data structures.** Expressions for exact work, `double` for the machine path. A list of points is mapped element by element.

**Complexity / limits.** The exact quantile search is used for `n` up to 5000; above that an exact call stays unevaluated. A symbolic `n` stays unevaluated. `RandomVariate` has no case for this head. Invalid parameters give `BinomialDistribution::intnm` or `BinomialDistribution::prbrng`. `Protected`.

**Attributes:** `Protected`.

## References

- C. Loader, *Fast and Accurate Computation of Binomial Probabilities* (2000).
- Source: [`src/ml/dist_extra.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_extra.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)

## Notes & additional examples

### Notes

`BinomialDistribution[n, p]` counts the successes in `n` independent trials with success probability `p`. `n` must be a nonnegative integer (`BinomialDistribution::intnm`) and `p` must be between 0 and 1 (`BinomialDistribution::prbrng`). `p` can be symbolic; with a symbolic `n` the properties stay unevaluated.

`PDF` is the probability of the value itself, since the distribution is discrete. `RandomVariate` does not support this head.

See also: `PoissonDistribution`, `NormalDistribution`, `Binomial`, `BetaRegularized`.
