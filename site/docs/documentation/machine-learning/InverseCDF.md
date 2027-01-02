# InverseCDF

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseCDF[dist, q]`**

gives the inverse of the CDF of dist at the probability q: for the continuous univariate distributions here, Quantile\[dist, q\] (NormalDistribution, UniformDistribution, ExponentialDistribution, ChiSquareDistribution, BetaDistribution, GammaDistribution, ErlangDistribution, StudentTDistribution, FRatioDistribution and a univariate SmoothKernel LearnedDistribution); for BinomialDistribution and PoissonDistribution the least integer k with CDF\[k\] \>= q.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= InverseCDF[NormalDistribution[], 0.975]
Out[1]= 1.95996

In[2]:= InverseCDF[UniformDistribution[{2, 6}], {0, 1/2, 1}]
Out[2]= {2, 4, 6}

In[3]:= InverseCDF[ExponentialDistribution[1], 1]
Out[3]= Infinity

In[4]:= CDF[NormalDistribution[], InverseCDF[NormalDistribution[], 0.3]]
Out[4]= 0.3
```

### Applications (8)

The two-sided 95% critical value

```mathematica
In[5]:= InverseCDF[NormalDistribution[], 0.975]
Out[5]= 1.95996
```

Arbitrary precision is kept

```mathematica
In[6]:= InverseCDF[NormalDistribution[], 0.975`25]
Out[6]= 1.959963984540054235524594
```

Symbolic parameters, numeric probability

```mathematica
In[7]:= InverseCDF[NormalDistribution[m, s], 0.3]
Out[7]= m - 0.524401 s
```

Threads over a list of probabilities

```mathematica
In[8]:= InverseCDF[UniformDistribution[{2, 6}], {0, 1/2, 1}]
Out[8]= {2, 4, 6}
```

The exponential median, and Infinity at q = 1

```mathematica
In[9]:= {InverseCDF[ExponentialDistribution[l], 1/2], InverseCDF[ExponentialDistribution[1], 1]}
Out[9]= {Log[2]/l, Infinity}
```

A round trip through CDF

```mathematica
In[10]:= CDF[NormalDistribution[], InverseCDF[NormalDistribution[], 0.3]]
Out[10]= 0.3
```

A kernel density estimate

```mathematica
In[11]:= k = SmoothKernelDistribution[{1., 2., 2.5, 4.}];
```

The kernel quantile is found by bisection

```mathematica
In[12]:= Round[CDF[k, InverseCDF[k, 0.25]], 0.0001]
Out[12]= 0.25
```

## Implementation notes

**Algorithm.** `builtin_inverse_cdf` takes exactly two arguments and returns `ml_dist_property(ML_PROP_QUANTILE, dist, q)`. For the continuous univariate distributions supported here, the inverse CDF is the quantile function. `ml_dist_closed_form` handles the specified families. `fd_prob_ok` requires `q` to be a number in `[0, 1]`, and a list of probabilities threads. `fd_point` returns:
- **Normal.** `m - Sqrt[2] s InverseErfc[2 q]`.
- **Uniform.** `a + (b - a) q`.
- **Exponential.** `-Log[1 - q]/lambda`.

The result is evaluated, so exact `q` gives exact values (`InverseErfc[1]` is `0`) and arbitrary-precision `q` keeps its precision. For a one-dimensional `SmoothKernelDistribution`, `kde_property` bisects `kde1_cdf_at(x) = q` on `[min x_i - 40h, max x_i + 40h]`. It stops after 200 steps or when the bracket shrinks to a few ulps.

**Data structures.** `Expr` closed forms. The kernel path reads the sample and bandwidth through a borrowed `MlDist` view.

**Complexity / limits.** Closed forms are O(1) per probability. The kernel inverse is O(n log(1/ε)) for a sample of size n. A symbolic `q`, or a numeric `q` outside `[0, 1]`, leaves the call unevaluated. Unsupported distributions also stay unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [SmoothKernelDistribution](../../machine-learning/SmoothKernelDistribution/)

- Source: [`src/ml/dist.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist.c)
- Specification: [`docs/spec/builtins/machine-learning.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/machine-learning.md)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)

## Notes & additional examples

### Notes

- For these continuous univariate distributions `InverseCDF[d, q]` equals `Quantile[d, q]`.
- The probability `q` must be a number in `[0, 1]`. A symbolic `q`, or one outside that
  range such as `1.5`, leaves the call unevaluated.
- Supported: `NormalDistribution`, `UniformDistribution[{a, b}]`,
  `ExponentialDistribution`, and a univariate `SmoothKernelDistribution`.
- Attributes: `Protected`. See also: `CDF`, `Quantile`, `InverseErfc`.
