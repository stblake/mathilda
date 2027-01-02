### Worked examples

```mathematica
In[1]:= Hypergeometric1F1Regularized[1.5, 2.5, 0.7]
In[2]:= Hypergeometric1F1[1.5, 2.5, 0.7]/Gamma[2.5]  (* The definition *)
In[3]:= Hypergeometric1F1Regularized[a, b, 0]
In[4]:= Hypergeometric1F1Regularized[1, 2, z]
In[5]:= Hypergeometric1F1Regularized[a, a, z]  (* Equal parameters leave an exponential *)
In[6]:= Hypergeometric1F1Regularized[-2, 3, z]  (* A polynomial, from the Laguerre family *)
In[7]:= Hypergeometric1F1Regularized[a, -1, z]  (* Finite at a pole of Gamma[b] *)
In[8]:= {Hypergeometric1F1Regularized[1.5, -1., 0.7], Hypergeometric1F1Regularized[1.5, -1. + 1.*^-9, 0.7]}  (* And continuous there *)
In[9]:= N[Hypergeometric1F1Regularized[1/3, 1/2, 2], 30]
In[10]:= Hypergeometric1F1Regularized[1.5, 2.5, {-1., 0., 1.}]
In[11]:= 0.7^1.5 Hypergeometric1F1Regularized[1.5, 2.5, -0.7] - GammaRegularized[1.5, 0, 0.7] // Chop  (* The lower incomplete gamma function *)
```

### Notes

`Hypergeometric1F1Regularized[a, b, z]` is Kummer's function divided by a gamma function, `Hypergeometric1F1[a, b, z]/Gamma[b]`. Its series is `Sum[Pochhammer[a, k] z^k/(Gamma[b + k] k!), {k, 0, Infinity}]`. It is entire in `a`, `b` and `z`. It is often written as a bold or Olver **M**.

- At `b = -m`, with `m = 0, 1, 2, ...`, the first `m + 1` terms vanish and the value is a multiple of `z^(m + 1)`.
- Exact calls without a closed form stay symbolic.
- The derivative is not evaluated.
- See also: `Hypergeometric1F1`, `HypergeometricU`, `HypergeometricPFQRegularized`, `GammaRegularized`.
