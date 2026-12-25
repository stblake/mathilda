# CDF

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CDF[dist, x]`**

gives the cumulative distribution function of dist at x, and threads over a list of x. NormalDistribution\[m, s\] gives Erfc\[(m - x)/(Sqrt\[2\] s)\]/2 and UniformDistribution\[{a, b}\] the piecewise-linear ramp, exactly for exact input; a univariate SmoothKernelDistribution gives the mean of its kernel CDFs.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= SeedRandom[42]; RandomVariate[NormalDistribution[], 5]
Out[1]= {0.981398, -0.56572, 1.34033, 0.402313, -0.964221}

In[2]:= SeedRandom[1]; s = RandomVariate[NormalDistribution[5., 2.], 20000]; {Mean[s], StandardDeviation[s]}
Out[2]= {5.00479, 1.99627}

In[3]:= PDF[NormalDistribution[], {-1., 0., 1.}]
Out[3]= {0.241971, 0.398942, 0.241971}
```

### Applications (8)

Exact input gives an exact value

```mathematica
In[4]:= CDF[NormalDistribution[], 0]
Out[4]= 1/2
```

A symbolic point gives the formula

```mathematica
In[5]:= CDF[NormalDistribution[m, s], x]
Out[5]= 1/2 Erfc[(m - x)/(Sqrt[2] s)]
```

Threads over a list of machine points

```mathematica
In[6]:= CDF[NormalDistribution[], N[Range[-2, 2]]]
Out[6]= {0.0227501, 0.158655, 0.5, 0.841345, 0.97725}
```

The uniform ramp, clamped to 0 and 1

```mathematica
In[7]:= {CDF[UniformDistribution[{0, 4}], x], CDF[UniformDistribution[{0, 4}], {-1, 1, 2, 5}]}
Out[7]= {Piecewise[{{1/4 x, 0 <= x <= 4}, {1, x > 4}}, 0], {0, 1/4, 1/2, 1}}
```

Exact and machine rates

```mathematica
In[8]:= {CDF[ExponentialDistribution[2], 1], CDF[ExponentialDistribution[2.], 1]}
Out[8]= {1 - 1/E^2, 0.864665}
```

Arbitrary-precision input keeps its precision

```mathematica
In[9]:= CDF[NormalDistribution[], 1.96`30]
Out[9]= 0.975002104851779565863415730959
```

The operator form

```mathematica
In[10]:= CDF[NormalDistribution[]][0.5]
Out[10]= 0.691462
```

The uniform distribution on a box

```mathematica
In[11]:= CDF[UniformDistribution[{{0, 1}, {0, 2}}], {1/2, 1}]
Out[11]= 1/4
```

## Implementation notes

**Algorithm.** `builtin_cdf` takes exactly two arguments. It first asks `ml_dist_closed_form(ML_PROP_CDF, dist, x)` for a formula, and if there is none it falls back to `kde_cdf` for a one-dimensional `SmoothKernelDistribution`. `fd_read` recognises the specified families and checks their parameters. A numeric `s <= 0`, a decreasing bound or a non-positive rate raises `::posprm` or `::ordr` and declines. `fd_point` then builds the formula:
- **Normal.** `Erfc[(m - x)/(Sqrt[2] s)]/2`.
- **Uniform.** The ramp `Piecewise[{{(x - a)/(b - a), a <= x <= b}, {1, x > b}}, 0]`.
- **Exponential.** `Piecewise[{{1 - E^(-lambda x), x >= 0}}, 0]`.
- **Uniform on a box.** `fd_box` returns the product of the per-coordinate ramps.

The formula is then evaluated, so exact input gives exact values, machine input gives machine numbers, arbitrary-precision input keeps its precision, and a symbolic `x` gives the formula itself. A list of points threads element by element. The kernel estimate `kde1_cdf_at` is the mean of `erfc(-(x - x_i)/(h Sqrt[2]))/2` over the sample. `opform_register("CDF", ...)` adds the operator form `CDF[dist][x]`.

**Data structures.** The closed forms are built as `Expr` trees with the `mk1`/`mk2`/`mk3` helpers and evaluated once. The kernel path reads the `LearnedDistribution` payload into a borrowed `MlDist` view of the sample and bandwidth arrays.

**Complexity / limits.** Closed forms cost O(1) per point plus one evaluation. The kernel CDF is O(n) per point for a sample of size n. Only `NormalDistribution`, `UniformDistribution` (interval or box), `ExponentialDistribution` and a univariate `SmoothKernelDistribution` are supported. Other distributions stay unevaluated. `CDF` has no packed or `Compile[]` kernel of its own. It is a distribution query, not an element-wise numeric head.

**Attributes:** `Protected`.

## References

**See also:** [Mean](../../data-structures/Mean/), [Variance](../../data-structures/Variance/), [Median](../../data-structures/Median/), [StandardDeviation](../../data-structures/StandardDeviation/), [SmoothKernelDistribution](../../machine-learning/SmoothKernelDistribution/)

- Source: [`src/ml/dist.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist.c)
- Specification: [`docs/spec/builtins/machine-learning.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/machine-learning.md)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_audit_statistics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_statistics.c)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)

## Notes & additional examples

### Notes

- Supported: `NormalDistribution`, `UniformDistribution` (an interval or a box),
  `ExponentialDistribution`, and a univariate `SmoothKernelDistribution` (machine numbers).
- Invalid numeric parameters, such as a non-positive standard deviation or rate, raise
  `::posprm` and leave the call unevaluated.
- `InverseCDF` inverts it: `CDF[d, InverseCDF[d, q]]` gives back `q`.
- Attributes: `Protected`. See also: `PDF`, `InverseCDF`, `Quantile`.
