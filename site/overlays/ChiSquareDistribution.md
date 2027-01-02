### Worked examples

```mathematica
In[1]:= PDF[ChiSquareDistribution[n], x]  (* The distribution of a sum of n squared standard normal variables *)
In[2]:= PDF[ChiSquareDistribution[4], 2]
In[3]:= CDF[ChiSquareDistribution[3], x]
In[4]:= {Mean[ChiSquareDistribution[n]], Variance[ChiSquareDistribution[n]]}
```

```mathematica
In[1]:= Quantile[ChiSquareDistribution[3], 1/2]  (* An exact probability stays exact *)
In[2]:= Quantile[ChiSquareDistribution[2], 0.95]  (* The 5% critical value with 2 degrees of freedom *)
In[3]:= Quantile[ChiSquareDistribution[3], 0.95`30]  (* A 30-digit probability gives a 30-digit quantile *)
```

```mathematica
In[1]:= obs = {18, 22, 16, 25, 12, 27}; chi2 = Total[(obs - 20)^2/20]  (* Application: 120 throws of a die, 20 expected per face *)
In[2]:= 1 - CDF[ChiSquareDistribution[5], N[chi2]]  (* The p-value of the goodness-of-fit test with 6 - 1 degrees of freedom *)
In[3]:= CDF[ChiSquareDistribution[1], 4.] - (CDF[NormalDistribution[], 2.] - CDF[NormalDistribution[], -2.])  (* The square of a normal variable is below 4 when the variable is between -2 and 2 *)
In[4]:= Mean[ChiSquareDistribution[-1]]  (* A parameter that is not positive gives a message and stays unevaluated *)
```

### Notes

`ChiSquareDistribution[nu]` has `nu` degrees of freedom. `nu` must be positive and does not have to be an integer. The density is zero for `x <= 0`.

`PDF`, `CDF`, `Quantile`, `InverseCDF`, `Mean`, `Variance`, `Median` and `StandardDeviation` read it. `RandomVariate` does not support this head; draw from the equal distribution `GammaDistribution[nu/2, 2]` instead.

See also: `GammaDistribution`, `StudentTDistribution`, `FRatioDistribution`, `NormalDistribution`.
