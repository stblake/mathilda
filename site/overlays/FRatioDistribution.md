### Worked examples

```mathematica
In[1]:= PDF[FRatioDistribution[2, 4], x]  (* 2 numerator and 4 denominator degrees of freedom *)
In[2]:= CDF[FRatioDistribution[2, 4], 1]  (* An exact probability *)
In[3]:= Quantile[FRatioDistribution[3, 20], 0.95]  (* The 5% critical value *)
In[4]:= CDF[FRatioDistribution[3, 20], Quantile[FRatioDistribution[3, 20], 0.95]]  (* Quantile inverts CDF *)
In[5]:= {Mean[FRatioDistribution[3, 20]], Variance[FRatioDistribution[3, 20]]}
```

```mathematica
In[1]:= Mean[FRatioDistribution[n, m]]  (* The mean exists only for m > 2 *)
In[2]:= Variance[FRatioDistribution[3, 4]]  (* The variance needs m > 4 *)
In[3]:= CDF[FRatioDistribution[1, 7], 4.] - (2 CDF[StudentTDistribution[7], 2.] - 1)  (* The square of a t variable with m degrees of freedom has the F distribution with 1 and m *)
```

```mathematica
In[1]:= a = {20.1, 21.3, 19.8, 22.0}; b = {18.2, 24.9, 16.5, 26.1}; f = Variance[b]/Variance[a]  (* Application: do two samples have the same variance? *)
In[2]:= 1 - CDF[FRatioDistribution[3, 3], f]  (* The one-sided p-value *)
In[3]:= SeedRandom[1]; Mean[RandomVariate[FRatioDistribution[3, 20], 20000]]  (* Near the exact mean 10/9 *)
```

### Notes

`FRatioDistribution[n, m]` is the distribution of the ratio of two independent chi-square variables, each divided by its degrees of freedom: `n` for the numerator and `m` for the denominator. Both must be positive. The density is zero for `x <= 0`.

The mean is `m/(m-2)` for `m > 2` and the variance exists for `m > 4`; otherwise the property is `Indeterminate`.

See also: `ChiSquareDistribution`, `StudentTDistribution`, `BetaRegularized`.
