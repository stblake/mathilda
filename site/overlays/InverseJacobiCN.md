### Worked examples

```mathematica
In[1]:= InverseJacobiCN[0.5, 0.3]
In[2]:= NIntegrate[1/Sqrt[(1 - t^2) (0.7 + 0.3 t^2)], {t, 0.5, 1}]  (* The integral it stands for *)
In[3]:= JacobiCN[InverseJacobiCN[0.5, 0.3], 0.3]
In[4]:= {InverseJacobiCN[v, 0], InverseJacobiCN[v, 1]}  (* Between ArcCos and ArcSech *)
In[5]:= {InverseJacobiCN[1, m], InverseJacobiCN[0, m]}
In[6]:= N[InverseJacobiCN[1/2, 3/10], 30]
In[7]:= InverseJacobiCN[{-0.5, 0., 0.5, 1.}, 0.3]
In[8]:= Chop[JacobiCN[InverseJacobiCN[2., 0.3], 0.3]]  (* A complex inverse, checked *)
In[9]:= D[InverseJacobiCN[v, m], v]
In[10]:= t0 = InverseJacobiCN[0.5, 1/4]/Sqrt[2.]  (* When the oscillator x'' + x + x^3 == 0 started at 1 first reaches 1/2 *)
In[11]:= NDSolveValue[{x''[t] + x[t] + x[t]^3 == 0, x[0] == 1, x'[0] == 0}, x[t0], {t, 0, t0}]
```

### Notes

`InverseJacobiCN[v, m]` is a `u` with `JacobiCN[u, m] == v`, namely `EllipticF[ArcCos[v], m]`. For `-1 <= v <= 1` and `0 <= m < 1` it is the real solution between 0 and `2 EllipticK[m]`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- The other real solutions are `4 j K + u` and `4 j K - u` for integers `j`.
- `JacobiCN[InverseJacobiCN[v, m], m]` is not simplified for symbolic `v`.
- See also: `JacobiCN`, `EllipticF`, `ArcCos`.
