### Worked examples

```mathematica
In[1]:= InverseGammaRegularized[2.5, 0.4]
In[2]:= GammaRegularized[2.5, InverseGammaRegularized[2.5, 0.4]]
In[3]:= InverseGammaRegularized[1, 1/3]  (* For a = 1 the inverse is a logarithm *)
In[4]:= {InverseGammaRegularized[3, 0], InverseGammaRegularized[3, 1]}  (* The upper tail is 0 at infinity and 1 at 0 *)
In[5]:= 2 InverseGammaRegularized[5/2, 0, 0.95]  (* Three arguments with z0 = 0 invert the lower function: the chi-square quantile *)
In[6]:= Quantile[ChiSquareDistribution[5], 0.95]
In[7]:= x = InverseGammaRegularized[2., 1., 0.2]  (* The point that leaves a probability 0.2 above z0 = 1 *)
In[8]:= GammaRegularized[2., 1., x]
In[9]:= N[InverseGammaRegularized[2, 1/2], 30]  (* Median of the gamma distribution with shape 2 *)
In[10]:= InverseGammaRegularized[2., {0.1, 0.5, 0.9}]
In[11]:= GammaRegularized[2., InverseGammaRegularized[2., 0.3 + 0.1 I]]  (* Complex arguments *)
```

### Notes

`InverseGammaRegularized[a, s]` is the `z` with `GammaRegularized[a, z] == s`. `InverseGammaRegularized[a, z0, s]` is the `z` with `GammaRegularized[a, z0, z] == s`.

- The two-argument form inverts the **upper** function `Q`. To get the quantile of a gamma distribution for a lower probability `p`, use `InverseGammaRegularized[a, 0, p]`.
- For real `a > 0` the value of `s` must lie in `[0, 1]`. Outside it a real call stays unevaluated.
- Most exact calls stay symbolic. Use `N`.
- See also: `GammaRegularized`, `Quantile`, `GammaDistribution`, `InverseBetaRegularized`.
