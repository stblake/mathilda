### Worked examples

```mathematica
In[1]:= PDF[GammaDistribution[a, b], x]  (* Shape a, scale b *)
In[2]:= CDF[GammaDistribution[2, 3], x]  (* A regularized incomplete gamma function *)
In[3]:= N[CDF[GammaDistribution[2, 3], 6]]  (* The probability of a value below the mean *)
In[4]:= {Mean[GammaDistribution[a, b]], Variance[GammaDistribution[a, b]], StandardDeviation[GammaDistribution[2, 3]]}
```

```mathematica
In[1]:= Quantile[GammaDistribution[2, 3], 1/2]  (* An exact probability stays in terms of the inverse function *)
In[2]:= Quantile[GammaDistribution[2, 3], 0.5]  (* An approximate one gives a number *)
In[3]:= Quantile[GammaDistribution[2, 3], {0.1, 0.5, 0.9}]  (* Several probabilities at once *)
```

```mathematica
In[1]:= PDF[GammaDistribution[1, 1/3], 2] == PDF[ExponentialDistribution[3], 2]  (* Shape 1 is the exponential distribution with rate 1/b *)
In[2]:= PDF[GammaDistribution[5/2, 2], 3] == PDF[ChiSquareDistribution[5], 3]  (* Shape n/2 and scale 2 give chi-square with n degrees of freedom *)
In[3]:= 1 - CDF[GammaDistribution[3, 10.], 45]  (* Application: components fail every 10 hours on average; the chance that the third failure comes after 45 hours *)
In[4]:= SeedRandom[1]; Mean[RandomVariate[GammaDistribution[2, 3], 10000]]  (* Close to the exact mean 6 *)
```

### Notes

`GammaDistribution[a, b]` has **shape** `a` and **scale** `b`, so its mean is `a b`. Some texts use a rate in the second place; `ErlangDistribution[k, l]` does that here, for an integer shape. The density is zero for `x <= 0`.

Both parameters must be positive. The object stays as written and is read by `PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Median`, `Variance`, `StandardDeviation` and `RandomVariate`.

See also: `ErlangDistribution`, `ChiSquareDistribution`, `ExponentialDistribution`, `GammaRegularized`.
