### Worked examples

```mathematica
In[1]:= PDF[PoissonDistribution[m], 3]  (* The chance of 3 events when m are expected *)
In[2]:= PDF[PoissonDistribution[2], {0, 1, 2, 3}]
In[3]:= CDF[PoissonDistribution[2], 3]  (* An exact sum of four terms *)
In[4]:= CDF[PoissonDistribution[2], 3.]  (* The same as a number *)
In[5]:= Quantile[PoissonDistribution[4], {0.05, 0.5, 0.95}]  (* The least k whose CDF reaches the probability *)
In[6]:= {Mean[PoissonDistribution[m]], Variance[PoissonDistribution[m]]}  (* Mean and variance are equal *)
```

```mathematica
In[1]:= PDF[PoissonDistribution[m], k]  (* A symbolic point gives a Piecewise *)
In[2]:= PDF[PoissonDistribution[10.^8], 10^8]  (* Large means do not overflow *)
In[3]:= PDF[PoissonDistribution[3.], 2] - PDF[BinomialDistribution[10^6, 3.*10^-6], 2]  (* The limit of many trials with a small success probability *)
In[4]:= N[Sum[PDF[PoissonDistribution[2], k], {k, 0, 20}]]  (* The probabilities add to 1 *)
```

```mathematica
In[1]:= 1 - CDF[PoissonDistribution[4.], 8]  (* Application: a server gets 4 requests per second on average; the chance of more than 8 in one second *)
```

### Notes

`PoissonDistribution[mu]` counts events that happen independently at a constant average rate, with `mu` expected. `mu` may be symbolic. A negative number gives `PoissonDistribution::posprm`; `mu = 0` is allowed and puts all probability at 0.

`PDF` is zero away from the nonnegative integers, and `CDF` is a step function. `RandomVariate` does not support this head.

See also: `BinomialDistribution`, `ExponentialDistribution`, `ErlangDistribution`, `GammaRegularized`.
