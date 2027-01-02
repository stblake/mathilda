### Worked examples

```mathematica
In[1]:= PDF[BetaDistribution[2, 3], x]  (* The density, zero outside the unit interval *)
In[2]:= PDF[BetaDistribution[2, 3], 1/4]  (* An exact point gives an exact value *)
In[3]:= CDF[BetaDistribution[2, 3], 1/2]  (* The probability of a value below 1/2 *)
In[4]:= CDF[BetaDistribution[2, 3], {0.25, 0.5, 0.75}]  (* A list of points gives a list *)
In[5]:= {Mean[BetaDistribution[a, b]], Variance[BetaDistribution[a, b]]}  (* Moments for symbolic parameters *)
In[6]:= Integrate[x PDF[BetaDistribution[2, 3], x], {x, 0, 1}]  (* The mean from its definition, a/(a + b) *)
```

```mathematica
In[1]:= Quantile[BetaDistribution[2, 3], 0.95]  (* The point with 95% of the probability below it *)
In[2]:= CDF[BetaDistribution[2, 3], Quantile[BetaDistribution[2, 3], 0.95]]  (* Quantile inverts CDF *)
In[3]:= PDF[BetaDistribution[1, 1], 1/3]  (* With both parameters 1 the distribution is uniform *)
```

```mathematica
In[1]:= Quantile[BetaDistribution[7 + 1, 3 + 1], {0.025, 0.975}]  (* Application: after 7 successes in 10 trials and a flat prior, a 95% interval for the success rate *)
In[2]:= SeedRandom[1]; Mean[RandomVariate[BetaDistribution[2, 3], 10000]]  (* Close to the exact mean 2/5 *)
```

### Notes

`BetaDistribution[a, b]` is the continuous distribution on `0 < x < 1` with density proportional to `x^(a-1) (1-x)^(b-1)`. Both shape parameters must be positive; a numeric parameter that is not gives the message `BetaDistribution::posprm` and the property stays unevaluated.

The object itself stays as written. It is read by `PDF`, `CDF`, `Quantile` (also `InverseCDF`), `Mean`, `Median`, `Variance`, `StandardDeviation` and `RandomVariate`. Exact input gives exact output, and approximate input gives a number.

See also: `GammaDistribution`, `BetaRegularized`, `InverseBetaRegularized`.
