### Worked examples

```mathematica
In[1]:= PDF[UniformDistribution[{a, b}], x]  (* The density is constant between the bounds *)
In[2]:= PDF[UniformDistribution[{2, 6}], {1, 3, 6, 10}]  (* The endpoints belong to the interval *)
In[3]:= CDF[UniformDistribution[{2, 6}], 3]  (* The fraction of the interval below 3 *)
In[4]:= {Mean[UniformDistribution[{a, b}]], Variance[UniformDistribution[{a, b}]]}
In[5]:= Quantile[UniformDistribution[{2, 6}], 3/4]  (* The point three quarters of the way along *)
```

```mathematica
In[1]:= PDF[UniformDistribution[], 1/2]  (* No argument means the interval from 0 to 1 *)
In[2]:= PDF[UniformDistribution[{{0, 2}, {0, 5}}], {1, 1}]  (* A list of intervals is the uniform distribution on a box *)
In[3]:= CDF[UniformDistribution[{{0, 2}, {0, 5}}], {1, 1}]  (* The product of the two coordinate CDFs *)
```

```mathematica
In[1]:= SeedRandom[1]; RandomVariate[UniformDistribution[{2, 6}], 3]  (* Three samples *)
In[2]:= SeedRandom[1]; pts = RandomVariate[UniformDistribution[{{0, 1}, {0, 1}}], 20000]; 4. Count[pts, {x_, y_} /; x^2 + y^2 < 1]/20000  (* Application: an estimate of Pi from points in the unit square *)
In[3]:= Mean[UniformDistribution[{6, 2}]]  (* The bounds must be in increasing order, so this stays unevaluated with a message *)
```

### Notes

`UniformDistribution[{a, b}]` is the continuous uniform distribution from `a` to `b`, endpoints included, and `UniformDistribution[]` is the one from 0 to 1. `UniformDistribution[{{a1, b1}, {a2, b2}, ...}]` is uniform on a box.

The interval form is read by `PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Median`, `Variance`, `StandardDeviation` and `RandomVariate`. The box form supports `PDF`, `CDF`, `Mean` and `RandomVariate`. Exact and symbolic input gives exact results. Numeric bounds that are not increasing give `UniformDistribution::ordr`.

See also: `NormalDistribution`, `RandomReal`, `RandomVariate`.
