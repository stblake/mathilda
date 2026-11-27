### Worked examples

```mathematica
In[1]:= PDF[ExponentialDistribution[3], x]  (* the density, zero for negative x *)
```

```mathematica
In[1]:= CDF[ExponentialDistribution[2], x]  (* the distribution function *)
```

```mathematica
In[1]:= {Mean[ExponentialDistribution[2]], Median[ExponentialDistribution[2]], Variance[ExponentialDistribution[2]], StandardDeviation[ExponentialDistribution[2]]}  (* exact moments *)
```

```mathematica
In[1]:= {Quantile[ExponentialDistribution[2], 1/2], InverseCDF[ExponentialDistribution[2], 0.9]}  (* the quantile function -Log[1 - q]/lambda *)
```

```mathematica
In[1]:= PDF[ExponentialDistribution[2.], {0., 0.5, 1.}]  (* machine rate and points *)
```

```mathematica
In[1]:= SeedRandom[1]; Mean[RandomVariate[ExponentialDistribution[2], 100000]]  (* the sample mean approaches 1/lambda *)
```

```mathematica
In[1]:= Mean[ExponentialDistribution[l]]  (* a symbolic rate *)
```

### Notes

- `ExponentialDistribution[lambda]` has rate `lambda > 0` and support `x >= 0`.
- `PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Median`, `Variance`,
  `StandardDeviation` and `RandomVariate` all accept it.
- A numeric rate that is not positive raises `ExponentialDistribution::posprm` from the
  function that reads it, which then stays unevaluated.
- Attributes: `Protected`. See also: `NormalDistribution`, `UniformDistribution`.
