### Worked examples

```mathematica
In[1]:= PDF[NormalDistribution[m, s], x]  (* The density for mean m and standard deviation s *)
In[2]:= PDF[NormalDistribution[], 0]  (* No parameters means the standard normal; exact input gives an exact value *)
In[3]:= PDF[NormalDistribution[0, 1], {-1., 0., 1.}]  (* A list of points gives a list of densities *)
In[4]:= CDF[NormalDistribution[], 1.96] - CDF[NormalDistribution[], -1.96]  (* About 95% lies within 1.96 standard deviations *)
In[5]:= CDF[NormalDistribution[m, s], x]  (* The CDF in terms of Erfc *)
```

```mathematica
In[1]:= Quantile[NormalDistribution[], 0.975]  (* The critical value of a two-sided 5% test *)
In[2]:= Quantile[NormalDistribution[100, 15], 0.99]  (* The score exceeded by 1% of a population *)
In[3]:= N[PDF[NormalDistribution[0, 1], 1], 30]  (* Any precision *)
In[4]:= {Mean[NormalDistribution[m, s]], Variance[NormalDistribution[m, s]], Median[NormalDistribution[m, s]]}
In[5]:= Integrate[PDF[NormalDistribution[0, 1], x], {x, -Infinity, Infinity}]  (* The density integrates to 1 *)
```

```mathematica
In[1]:= SeedRandom[1]; data = RandomVariate[NormalDistribution[2, 3], 10000]; {Mean[data], StandardDeviation[data]}  (* A sample has nearly the same mean and standard deviation *)
In[2]:= NormalDistribution[2, 3]  (* On its own the object stays as written *)
```

### Notes

`NormalDistribution[mu, sigma]` is the Gaussian distribution with mean `mu` and standard deviation `sigma`. The second parameter is the standard deviation, not the variance. `NormalDistribution[]` is `NormalDistribution[0, 1]`.

The object stays as written. It is read by `PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Median`, `Variance`, `StandardDeviation` and `RandomVariate`. Parameters and points can be symbolic, except for `RandomVariate`, which needs numbers. `Quantile` needs a number between 0 and 1. A numeric `sigma` that is not positive gives `NormalDistribution::posprm`.

Samples come from the same random stream as `RandomReal`, so `SeedRandom` makes them repeatable.

See also: `StudentTDistribution`, `ChiSquareDistribution`, `Erfc`.
