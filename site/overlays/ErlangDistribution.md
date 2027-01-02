### Worked examples

```mathematica
In[1]:= PDF[ErlangDistribution[k, r], x]  (* The waiting time for k events that arrive at rate r *)
In[2]:= PDF[ErlangDistribution[3, 2], 1]
In[3]:= CDF[ErlangDistribution[3, 2], 1.]  (* The chance that the third event comes before time 1 *)
In[4]:= {Mean[ErlangDistribution[k, r]], Variance[ErlangDistribution[k, r]]}
In[5]:= Quantile[ErlangDistribution[3, 2], {0.05, 0.5, 0.95}]  (* Quantiles for a list of probabilities *)
```

```mathematica
In[1]:= PDF[ErlangDistribution[3, 2], 1] == PDF[GammaDistribution[3, 1/2], 1]  (* The same as a gamma distribution whose scale is 1/rate *)
In[2]:= CDF[ErlangDistribution[3, 2], 1.] + CDF[PoissonDistribution[2.], 2]  (* The third event is late exactly when at most 2 events happen by time 1, so the two add to 1 *)
In[3]:= Mean[ErlangDistribution[5/2, 1]]  (* The first parameter must be a positive integer, so this stays unevaluated with a message *)
In[4]:= SeedRandom[1]; Mean[RandomVariate[ErlangDistribution[3, 2], 10000]]  (* Close to the exact mean 3/2 *)
In[5]:= 1 - CDF[ErlangDistribution[10, 2.], 6]  (* Application: two calls arrive per minute; the chance that ten calls take more than 6 minutes *)
```

### Notes

`ErlangDistribution[k, l]` is the distribution of the sum of `k` independent exponential waiting times with rate `l`. The second parameter is a **rate**, unlike the scale in `GammaDistribution`; the mean is `k/l`.

`k` must be a positive integer (`ErlangDistribution::posint`) and `l` must be positive (`ErlangDistribution::posprm`). For a shape that is not an integer use `GammaDistribution[k, 1/l]`.

See also: `GammaDistribution`, `ExponentialDistribution`, `PoissonDistribution`.
