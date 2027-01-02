### Worked examples

```mathematica
In[1]:= Hypergeometric2F1Regularized[1/2, 1/3, 5/2, 0.4]
In[2]:= Hypergeometric2F1[1/2, 1/3, 5/2, 0.4]/Gamma[2.5]  (* The definition *)
In[3]:= Hypergeometric2F1Regularized[a, b, c, 0]
In[4]:= Hypergeometric2F1Regularized[1, 1, 2, z]
In[5]:= Hypergeometric2F1Regularized[-2, 3, 4, z]  (* A polynomial *)
In[6]:= Hypergeometric2F1Regularized[a, b, 0, z]  (* Finite at a pole of Gamma[c] *)
In[7]:= Hypergeometric2F1Regularized[1., 2., -1., 0.3]
In[8]:= Hypergeometric2F1Regularized[1/2, 1/3, 5/2, 1]  (* Gauss's sum at z = 1 *)
In[9]:= {Hypergeometric2F1Regularized[1/2, 1/2, 1, 0.3], 2 EllipticK[0.3]/Pi}
In[10]:= N[Hypergeometric2F1Regularized[1/3, 1/4, 1/5, 1/2], 30]
In[11]:= Hypergeometric2F1Regularized[1/2, 1/2, 1, {0.1, 0.5, 2.}]  (* Complex on the branch cut z > 1 *)
In[12]:= Hypergeometric2F1Regularized[a, b, c, z]  (* Symbolic calls stay *)
```

### Notes

`Hypergeometric2F1Regularized[a, b, c, z]` is `Hypergeometric2F1[a, b, c, z]/Gamma[c]`. Its series for `Abs[z] < 1` is `Sum[Pochhammer[a, k] Pochhammer[b, k] z^k/(Gamma[c + k] k!), {k, 0, Infinity}]`, continued to the plane cut along `z > 1`. It is entire in `a`, `b` and `c`.

- At `c = -m`, with `m = 0, 1, 2, ...`, the first `m + 1` terms vanish and the value is a multiple of `z^(m + 1)`.
- On the cut the value is the limit from below.
- At `z = 1` Gauss's sum `Gamma[c - a - b]/(Gamma[c - a] Gamma[c - b])` holds when `c > a + b`.
- The derivative is not evaluated.
- See also: `Hypergeometric2F1`, `HypergeometricPFQRegularized`, `LegendreP`, `EllipticK`.
