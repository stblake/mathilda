### Worked examples

```mathematica
In[1]:= CarlsonRF[1., 2., 3.]
In[2]:= 1/2 NIntegrate[1/Sqrt[(t + 1) (t + 2) (t + 3)], {t, 0, Infinity}]  (* The definition *)
In[3]:= CarlsonRF[c, a, b]  (* Symmetric, so the arguments are sorted *)
In[4]:= CarlsonRF[4, 4, 4]  (* Three equal arguments give 1/Sqrt[x] *)
In[5]:= N[CarlsonRF[1, 2, 3], 30]
In[6]:= {CarlsonRF[0., 0.7, 1.], EllipticK[0.3]}  (* The complete integral of the first kind *)
In[7]:= With[{p = 0.8, m = 0.3}, {Sin[p] CarlsonRF[Cos[p]^2, 1 - m Sin[p]^2, 1], EllipticF[p, m]}]  (* The incomplete one *)
In[8]:= {CarlsonRF[2., 4., 6.], CarlsonRF[1., 2., 3.]/Sqrt[2.]}  (* Homogeneous of degree -1/2 *)
In[9]:= CarlsonRF[0., 1., {1., 2., 4.}]
In[10]:= CarlsonRF[1. + I, 2., 3.]
In[11]:= 2 CarlsonRF[0., 2., 1.]  (* Half the perimeter of the lemniscate of unit radius *)
In[12]:= 2 NIntegrate[1/Sqrt[1 - t^4], {t, 0, 1}]
```

### Notes

`CarlsonRF[x, y, z]` is Carlson's symmetric elliptic integral of the first kind, `1/2 Integrate[1/Sqrt[(t + x) (t + y) (t + z)], {t, 0, Infinity}]`. The arguments are the three shifts themselves; there is no modulus or parameter. In terms of the parameter `m = k^2`, `EllipticK[m] = CarlsonRF[0, 1 - m, 1]`.

- At most one argument may be zero. With two zeros the integral diverges and the call stays unevaluated.
- For negative or complex arguments the principal branch of the square roots is used.
- Exact calls stay symbolic except when all three arguments are equal. `D` is not evaluated.
- See also: `EllipticF`, `EllipticK`.
