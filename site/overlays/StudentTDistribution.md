### Worked examples

```mathematica
In[1]:= PDF[StudentTDistribution[n], x]  (* The t distribution with n degrees of freedom *)
In[2]:= PDF[StudentTDistribution[3], 0]
In[3]:= CDF[StudentTDistribution[5], {-2., 0., 2.}]  (* Symmetric about 0 *)
In[4]:= Quantile[StudentTDistribution[10], 0.975]  (* The critical value of a two-sided 5% test *)
In[5]:= {Mean[StudentTDistribution[5]], Variance[StudentTDistribution[5]]}
```

```mathematica
In[1]:= Variance[StudentTDistribution[n]]  (* The variance exists only for n > 2 *)
In[2]:= Mean[StudentTDistribution[1]]  (* One degree of freedom has no mean *)
In[3]:= Quantile[StudentTDistribution[10^6], 0.975] - Quantile[NormalDistribution[], 0.975]  (* With many degrees of freedom it approaches the normal distribution *)
```

```mathematica
In[1]:= d = {5.1, 4.9, 5.6, 5.3, 5.2, 5.8}; t = (Mean[d] - 5)/(StandardDeviation[d]/Sqrt[6])  (* Application: does this sample have mean 5? *)
In[2]:= 2 (1 - CDF[StudentTDistribution[5], t])  (* The two-sided p-value *)
In[3]:= SeedRandom[1]; Variance[RandomVariate[StudentTDistribution[10], 20000]]  (* Near the exact value 10/8 *)
```

### Notes

`StudentTDistribution[n]` is the distribution of a sample mean's error divided by its estimated standard error, with `n` degrees of freedom. `n` must be positive and can be any real number. The tails are heavier than those of the normal distribution: the mean exists for `n > 1` and the variance for `n > 2`, and outside those ranges the property is `Indeterminate`.

Only the one-parameter form is supported; there is no location and scale form.

See also: `NormalDistribution`, `FRatioDistribution`, `ChiSquareDistribution`.
