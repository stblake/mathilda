### Worked examples

```mathematica
In[1]:= PDF[BinomialDistribution[5, p], 2]  (* The chance of exactly 2 successes in 5 trials *)
In[2]:= PDF[BinomialDistribution[4, 1/2], {0, 1, 2, 3, 4}]  (* The whole distribution *)
In[3]:= CDF[BinomialDistribution[10, 1/2], 3]  (* At most 3 heads in 10 tosses *)
In[4]:= CDF[BinomialDistribution[10, 1/2], 3.7]  (* The CDF is a step function; an approximate point gives a number *)
In[5]:= Quantile[BinomialDistribution[10, 1/2], {1/10, 1/2, 9/10}]  (* The least k whose CDF reaches the probability *)
In[6]:= {Mean[BinomialDistribution[20, p]], Variance[BinomialDistribution[20, p]]}
```

```mathematica
In[1]:= PDF[BinomialDistribution[3, 1/3], 3/2]  (* Zero away from the integers *)
In[2]:= PDF[BinomialDistribution[3, 1/3], x]  (* A symbolic point gives a Piecewise *)
In[3]:= PDF[BinomialDistribution[10^9, 0.5], 5*10^8]  (* Large n is no problem for machine numbers *)
In[4]:= 1/Sqrt[2. Pi 10^9/4]  (* The same value from the normal approximation *)
```

```mathematica
In[1]:= 1 - CDF[BinomialDistribution[100, 0.03], 5]  (* Application: 3% of parts are defective; the chance of more than 5 bad parts in a box of 100 *)
```

### Notes

`BinomialDistribution[n, p]` counts the successes in `n` independent trials with success probability `p`. `n` must be a nonnegative integer (`BinomialDistribution::intnm`) and `p` must be between 0 and 1 (`BinomialDistribution::prbrng`). `p` can be symbolic; with a symbolic `n` the properties stay unevaluated.

`PDF` is the probability of the value itself, since the distribution is discrete. `RandomVariate` does not support this head.

See also: `PoissonDistribution`, `NormalDistribution`, `Binomial`, `BetaRegularized`.
