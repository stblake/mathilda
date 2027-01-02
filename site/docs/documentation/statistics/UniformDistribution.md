# UniformDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`UniformDistribution[{lo, hi}]`**

represents a continuous uniform distribution; UniformDistribution\[\] is uniform on {0, 1}.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The density is constant between the bounds

```mathematica
In[1]:= PDF[UniformDistribution[{a, b}], x]
Out[1]= Piecewise[{{1/(-a + b), a <= x <= b}}, 0]
```

The endpoints belong to the interval

```mathematica
In[2]:= PDF[UniformDistribution[{2, 6}], {1, 3, 6, 10}]
Out[2]= {0, 1/4, 1/4, 0}
```

The fraction of the interval below 3

```mathematica
In[3]:= CDF[UniformDistribution[{2, 6}], 3]
Out[3]= 1/4
```

```mathematica
In[4]:= {Mean[UniformDistribution[{a, b}]], Variance[UniformDistribution[{a, b}]]}
Out[4]= {1/2 (a + b), 1/12 (-a + b)^2}
```

The point three quarters of the way along

```mathematica
In[5]:= Quantile[UniformDistribution[{2, 6}], 3/4]
Out[5]= 5
```

No argument means the interval from 0 to 1

```mathematica
In[6]:= PDF[UniformDistribution[], 1/2]
Out[6]= 1
```

A list of intervals is the uniform distribution on a box

```mathematica
In[7]:= PDF[UniformDistribution[{{0, 2}, {0, 5}}], {1, 1}]
Out[7]= 1/10
```

The product of the two coordinate CDFs

```mathematica
In[8]:= CDF[UniformDistribution[{{0, 2}, {0, 5}}], {1, 1}]
Out[8]= 1/10
```

Three samples

```mathematica
In[9]:= SeedRandom[1]; RandomVariate[UniformDistribution[{2, 6}], 3]
Out[9]= {5.24645, 4.98842, 2.4006}
```

Application: an estimate of Pi from points in the unit square

```mathematica
In[10]:= SeedRandom[1]; pts = RandomVariate[UniformDistribution[{{0, 1}, {0, 1}}], 20000]; 4. Count[pts, {x_, y_} /; x^2 + y^2 < 1]/20000
Out[10]= 3.1502
```

The bounds must be in increasing order, so this stays unevaluated with a message

```mathematica
In[11]:= Mean[UniformDistribution[{6, 2}]]
Out[11]= Mean[UniformDistribution[{6, 2}]]
```

## Implementation notes

**Algorithm.** `UniformDistribution` is an inert head with no evaluation rule. The property functions call `ml_dist_closed_form`, where `fd_read` recognises the interval form (`FD_UNIFORM`) and the box form (`FD_UNIFORM_BOX`). For an interval, `fd_point` builds the density `1/(b-a)` and the CDF `(x-a)/(b-a)` as `Piecewise` expressions, and the quantile `a + (b-a) q`. Mean and median are `(a+b)/2` and the variance is `(b-a)^2/12`.

For a box, `fd_box` gives the density as one over the volume where every coordinate is inside, the CDF as the product of the coordinate CDFs, and the mean as the midpoints. A box has no variance, median or quantile.

`PDF` with machine-number input on an interval is computed in `double` by `ml_pdf_at` in `src/ml/dist.c`. `RandomVariate` computes `a + (b-a) u` from a uniform draw `u`; for a box, `box_randomvariate` uses one draw per coordinate.

**Data structures.** Expressions for the closed forms, the `MlDist` record for machine work.

**Complexity / limits.** Constant work per point, or one step per coordinate for a box. Numeric bounds that are not in increasing order give `UniformDistribution::ordr`. `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist_formula.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist_formula.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_audit_statistics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_statistics.c)
- Tests: [`tests/test_ml_dist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist.c)

## Notes & additional examples

### Notes

`UniformDistribution[{a, b}]` is the continuous uniform distribution from `a` to `b`, endpoints included, and `UniformDistribution[]` is the one from 0 to 1. `UniformDistribution[{{a1, b1}, {a2, b2}, ...}]` is uniform on a box.

The interval form is read by `PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Median`, `Variance`, `StandardDeviation` and `RandomVariate`. The box form supports `PDF`, `CDF`, `Mean` and `RandomVariate`. Exact and symbolic input gives exact results. Numeric bounds that are not increasing give `UniformDistribution::ordr`.

See also: `NormalDistribution`, `RandomReal`, `RandomVariate`.
