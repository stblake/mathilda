### Worked examples

```mathematica
In[1]:= Hypergeometric0F1Regularized[2, 1.5]
In[2]:= Hypergeometric0F1[2, 1.5]/Gamma[2]  (* The definition *)
In[3]:= Hypergeometric0F1Regularized[1/2, z]
In[4]:= Hypergeometric0F1Regularized[-1, z]  (* Finite where the unregularized function has a pole *)
In[5]:= Hypergeometric0F1Regularized[b, 0]
In[6]:= {Hypergeometric0F1Regularized[1, 1.], BesselI[0, 2.]}
In[7]:= {(1.5/2)^0.3 Hypergeometric0F1Regularized[1.3, -1.5^2/4], BesselJ[0.3, 1.5]}  (* A Bessel function without a gamma factor *)
In[8]:= N[Hypergeometric0F1Regularized[1/3, 2], 30]
In[9]:= Hypergeometric0F1Regularized[2.5, 1. + I]
In[10]:= Hypergeometric0F1Regularized[-2., {0.5, 1., 2.}]
In[11]:= Hypergeometric0F1Regularized[b, z]  (* Symbolic calls stay *)
```

### Notes

`Hypergeometric0F1Regularized[b, z]` is `Hypergeometric0F1[b, z]/Gamma[b]`, the series `Sum[z^k/(Gamma[b + k] k!), {k, 0, Infinity}]`. Dividing by the gamma function removes the poles, so it is entire in both `b` and `z`.

- With it, `BesselJ[n, x] = (x/2)^n Hypergeometric0F1Regularized[n + 1, -x^2/4]` for every `n`, including negative integers.
- At `b = -m`, with `m = 0, 1, 2, ...`, the first `m + 1` terms vanish and the result is `z^(m + 1)` times the function at `m + 2`.
- The derivative is not evaluated.
- See also: `Hypergeometric0F1`, `HypergeometricPFQRegularized`, `BesselJ`, `BesselI`.
