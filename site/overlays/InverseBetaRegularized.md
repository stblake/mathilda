### Worked examples

```mathematica
In[1]:= InverseBetaRegularized[0.3, 2, 3]
In[2]:= BetaRegularized[InverseBetaRegularized[0.3, 2, 3], 2, 3]
In[3]:= Quantile[BetaDistribution[2, 3], 0.3]  (* The quantile of the beta distribution *)
In[4]:= InverseBetaRegularized[1/3, 1/2, 1/2]  (* The arcsine law has an exact inverse *)
In[5]:= InverseBetaRegularized[1/3, 1, 2]  (* Integer parameters give algebraic numbers *)
In[6]:= InverseBetaRegularized[1/3, 2, 2]  (* As a Root object when there is no simpler form *)
In[7]:= x = InverseBetaRegularized[0.2, 0.3, 2, 3]  (* Four arguments: the point that leaves a probability 0.3 above z0 = 0.2 *)
In[8]:= BetaRegularized[x, 2, 3] - BetaRegularized[0.2, 2, 3]
In[9]:= N[InverseBetaRegularized[1/10, 2, 5], 30]
In[10]:= InverseBetaRegularized[{0.1, 0.5, 0.9}, 2, 3]
In[11]:= {InverseBetaRegularized[0, 3, 4], InverseBetaRegularized[1, 3, 4]}
In[12]:= InverseBetaRegularized[0.025, 7, 4]  (* Lower 95% confidence limit for a proportion after 7 successes in 10 trials *)
```

### Notes

`InverseBetaRegularized[s, a, b]` is the `z` with `BetaRegularized[z, a, b] == s`. `InverseBetaRegularized[z0, s, a, b]` is the `z` with `BetaRegularized[z, a, b] - BetaRegularized[z0, a, b] == s`.

- The probability `s` comes first and the two shape parameters last.
- For `a > 0` and `b > 0` the value of `s` must lie in `[0, 1]`, and the result lies in `[0, 1]`. Other calls, and complex arguments, stay unevaluated.
- Quantiles of the Student t, F and binomial distributions can be written with this function.
- See also: `BetaRegularized`, `Quantile`, `BetaDistribution`, `InverseGammaRegularized`.
