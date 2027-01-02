### Worked examples

```mathematica
In[1]:= GammaRegularized[2.5, 1.3]
In[2]:= Gamma[2.5, 1.3]/Gamma[2.5]  (* The definition: the upper incomplete function divided by the complete one *)
In[3]:= GammaRegularized[3, 2]  (* A positive integer first argument gives a finite sum *)
In[4]:= GammaRegularized[1, z]
In[5]:= {GammaRegularized[5/2, 0], GammaRegularized[5/2, Infinity]}  (* Falls from 1 to 0 *)
In[6]:= GammaRegularized[2.5, 0, 1.3]  (* Three arguments: the part between two limits, here the lower function P *)
In[7]:= NIntegrate[t^1.5 Exp[-t], {t, 0, 1.3}]/Gamma[2.5]
In[8]:= N[GammaRegularized[1/2, 1], 30] - N[Erfc[1], 30]  (* The complementary error function is the case a = 1/2 *)
In[9]:= GammaRegularized[2.5, {0.5, 1., 2.}]
In[10]:= GammaRegularized[1.5, 1. + I]
In[11]:= D[GammaRegularized[a, z], z]
In[12]:= {GammaRegularized[4, 2.5], Sum[2.5^k Exp[-2.5]/k!, {k, 0, 3}]}  (* Probability of at most 3 events when 2.5 are expected *)
```

### Notes

`GammaRegularized[a, z]` is the regularized **upper** incomplete gamma function `Q(a, z) = Gamma[a, z]/Gamma[a]`. `GammaRegularized[a, z0, z1]` is `Q(a, z0) - Q(a, z1)`, so the lower function `P(a, z)` is `GammaRegularized[a, 0, z]`.

- For `a > 0` and `z >= 0` it is a probability. The cumulative distributions of the gamma, chi-square and Poisson distributions are values of it.
- It is 0 when `a` is 0 or a negative integer, because `1/Gamma[a]` vanishes there.
- Use the three-argument form for a small `P`. It is computed directly and not as `1 - Q`.
- See also: `InverseGammaRegularized`, `Gamma`, `Erfc`.
