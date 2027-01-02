# NormalDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NormalDistribution[mu, sigma]`**

represents a normal distribution; NormalDistribution\[\] is the standard normal. Unlike a fitted model it prints its parameters in full, because they are what the user specified rather than an implementation detail.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

The density for mean m and standard deviation s

```mathematica
In[1]:= PDF[NormalDistribution[m, s], x]
Out[1]= 1/(E^((-m + x)^2/(2 s^2)) Sqrt[2 Pi] s)
```

No parameters means the standard normal; exact input gives an exact value

```mathematica
In[2]:= PDF[NormalDistribution[], 0]
Out[2]= 1/Sqrt[2 Pi]
```

A list of points gives a list of densities

```mathematica
In[3]:= PDF[NormalDistribution[0, 1], {-1., 0., 1.}]
Out[3]= {0.241971, 0.398942, 0.241971}
```

About 95% lies within 1.96 standard deviations

```mathematica
In[4]:= CDF[NormalDistribution[], 1.96] - CDF[NormalDistribution[], -1.96]
Out[4]= 0.950004
```

The CDF in terms of Erfc

```mathematica
In[5]:= CDF[NormalDistribution[m, s], x]
Out[5]= 1/2 Erfc[(m - x)/(Sqrt[2] s)]
```

The critical value of a two-sided 5% test

```mathematica
In[6]:= Quantile[NormalDistribution[], 0.975]
Out[6]= 1.95996
```

The score exceeded by 1% of a population

```mathematica
In[7]:= Quantile[NormalDistribution[100, 15], 0.99]
Out[7]= 134.895
```

Any precision

```mathematica
In[8]:= N[PDF[NormalDistribution[0, 1], 1], 30]
Out[8]= 0.241970724519143349797830192936
```

```mathematica
In[9]:= {Mean[NormalDistribution[m, s]], Variance[NormalDistribution[m, s]], Median[NormalDistribution[m, s]]}
Out[9]= {m, s^2, m}
```

The density integrates to 1

```mathematica
In[10]:= Integrate[PDF[NormalDistribution[0, 1], x], {x, -Infinity, Infinity}]
Out[10]= 1
```

A sample has nearly the same mean and standard deviation

```mathematica
In[11]:= SeedRandom[1]; data = RandomVariate[NormalDistribution[2, 3], 10000]; {Mean[data], StandardDeviation[data]}
Out[11]= {2.00712, 2.98499}
```

On its own the object stays as written

```mathematica
In[12]:= NormalDistribution[2, 3]
Out[12]= NormalDistribution[2, 3]
```

## Implementation notes

**Algorithm.** `NormalDistribution` is an inert head with no evaluation rule. The property functions call `ml_dist_closed_form`, where `fd_read` checks the parameters and `fd_point` builds the formula as an expression: the density `E^(-(x-m)^2/(2 s^2))/(Sqrt[2 Pi] s)`, the CDF `Erfc[(m-x)/(Sqrt[2] s)]/2` and the quantile `m - Sqrt[2] s InverseErfc[2 q]`. Mean and median are `m` and the variance is `s^2`. `Erfc` rather than `Erf` keeps the lower tail accurate. `StandardDeviation` is the square root of the variance.

`PDF` with machine-number input takes a shorter path in `src/ml/dist.c`: `ml_read_dist` reads the parameters into an `MlDist` record and `ml_pdf_at` computes the density in `double`. Exact, symbolic and arbitrary-precision input use the closed form.

`RandomVariate` computes `m + s z`, where `ml_normal_deviate` produces the standard normal value `z` in pairs and keeps the second value of each pair for the next call.

**Data structures.** Expressions for closed forms, the `MlDist` record for machine work.

**Complexity / limits.** Constant work per point. A list of points threads. A nonpositive numeric `s` gives `NormalDistribution::posprm`, and a probability that is not a number in `[0, 1]` leaves `Quantile` unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist_formula.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_formula.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_audit_statistics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_statistics.c)
- Tests: [`tests/test_ml_classify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_classify.c)

## Notes & additional examples

### Notes

`NormalDistribution[mu, sigma]` is the Gaussian distribution with mean `mu` and standard deviation `sigma`. The second parameter is the standard deviation, not the variance. `NormalDistribution[]` is `NormalDistribution[0, 1]`.

The object stays as written. It is read by `PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Median`, `Variance`, `StandardDeviation` and `RandomVariate`. Parameters and points can be symbolic, except for `RandomVariate`, which needs numbers. `Quantile` needs a number between 0 and 1. A numeric `sigma` that is not positive gives `NormalDistribution::posprm`.

Samples come from the same random stream as `RandomReal`, so `SeedRandom` makes them repeatable.

See also: `StudentTDistribution`, `ChiSquareDistribution`, `Erfc`.
