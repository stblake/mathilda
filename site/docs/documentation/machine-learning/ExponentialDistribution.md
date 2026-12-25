# ExponentialDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ExponentialDistribution[lambda]`**

represents an exponential distribution with rate lambda \> 0: PDF lambda E^(-lambda x) for x \>= 0, Mean 1/lambda, Median Log\[2\]/lambda, Variance 1/lambda^2. Supported by PDF, CDF, Quantile, InverseCDF, Mean, Median, Variance and RandomVariate.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= PDF[ExponentialDistribution[3], x]
Out[1]= Piecewise[{{3/E^(3 x), x >= 0}}, 0]

In[2]:= CDF[ExponentialDistribution[2], {0, 1, -1}]
Out[2]= {0, 1 - 1/E^2, 0}

In[3]:= {Mean[ExponentialDistribution[2]], Median[ExponentialDistribution[2]], Variance[ExponentialDistribution[2]]}
Out[3]= {1/2, 1/2 Log[2], 1/4}

In[4]:= InverseCDF[ExponentialDistribution[l], 1/2]
Out[4]= Log[2]/l
```

### Applications (7)

The density, zero for negative x

```mathematica
In[5]:= PDF[ExponentialDistribution[3], x]
Out[5]= Piecewise[{{3/E^(3 x), x >= 0}}, 0]
```

The distribution function

```mathematica
In[6]:= CDF[ExponentialDistribution[2], x]
Out[6]= Piecewise[{{1 - E^(-2 x), x >= 0}}, 0]
```

Exact moments

```mathematica
In[7]:= {Mean[ExponentialDistribution[2]], Median[ExponentialDistribution[2]], Variance[ExponentialDistribution[2]], StandardDeviation[ExponentialDistribution[2]]}
Out[7]= {1/2, 1/2 Log[2], 1/4, 1/2}
```

The quantile function -Log[1 - q]/lambda

```mathematica
In[8]:= {Quantile[ExponentialDistribution[2], 1/2], InverseCDF[ExponentialDistribution[2], 0.9]}
Out[8]= {1/2 Log[2], 1.15129}
```

Machine rate and points

```mathematica
In[9]:= PDF[ExponentialDistribution[2.], {0., 0.5, 1.}]
Out[9]= {2.0, 0.735759, 0.270671}
```

The sample mean approaches 1/lambda

```mathematica
In[10]:= SeedRandom[1]; Mean[RandomVariate[ExponentialDistribution[2], 100000]]
Out[10]= 0.499977
```

A symbolic rate

```mathematica
In[11]:= Mean[ExponentialDistribution[l]]
Out[11]= 1/l
```

## Implementation notes

**Algorithm.** `ExponentialDistribution[lambda]` has no evaluator of its own. It is an inert parameter object that the distribution functions read. `fd_read` in `src/ml/dist_formula.c` accepts exactly one argument. A numeric rate that is not `Positive` raises `ExponentialDistribution::posprm` through `mth_message` and declines. `fd_point` builds the formulas:
- **PDF.** `Piecewise[{{lambda E^(-lambda x), x >= 0}}, 0]`.
- **CDF.** `Piecewise[{{1 - E^(-lambda x), x >= 0}}, 0]`.
- **Quantile and InverseCDF.** `-Log[1 - q]/lambda`.

`ml_dist_closed_form` returns `1/lambda`, `Log[2]/lambda` and `lambda^-2` for `Mean`, `Median` and `Variance`. For machine input, `ml_read_dist` in `src/ml/dist.c` reads the rate into `MlDist.a` (kind `ML_D_EXPONENTIAL`). `ml_pdf_at` evaluates `a exp(-a x)` for the machine density, and `ml_draw` samples by inversion as `-log1p(-u)/a` with `u` from `random_uniform_01`.

**Data structures.** The head with its single parameter. On the machine path it becomes an `MlDist` struct with `kind = ML_D_EXPONENTIAL` and `a = lambda`.

**Complexity / limits.** Every property is O(1). Sampling costs one uniform draw and one `log1p` per variate. The rate must be a positive real, and a symbolic rate is taken as given. Only the one-parameter rate form exists. There is no location or scale variant.

**Attributes:** `Protected`.

## References

**See also:** [PDF](../../machine-learning/PDF/), [CDF](../../machine-learning/CDF/), [Quantile](../../statistics/Quantile/), [InverseCDF](../../machine-learning/InverseCDF/), [Mean](../../data-structures/Mean/), [Median](../../data-structures/Median/), [Variance](../../data-structures/Variance/), [StandardDeviation](../../data-structures/StandardDeviation/)

- Source: [`src/ml/dist.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist.c)
- Specification: [`docs/spec/builtins/machine-learning.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/machine-learning.md)
- Tests: [`tests/test_audit_statistics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_statistics.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)

## Notes & additional examples

### Notes

- `ExponentialDistribution[lambda]` has rate `lambda > 0` and support `x >= 0`.
- `PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Median`, `Variance`,
  `StandardDeviation` and `RandomVariate` all accept it.
- A numeric rate that is not positive raises `ExponentialDistribution::posprm` from the
  function that reads it, which then stays unevaluated.
- Attributes: `Protected`. See also: `NormalDistribution`, `UniformDistribution`.
