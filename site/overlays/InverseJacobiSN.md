### Worked examples

```mathematica
In[1]:= InverseJacobiSN[0.5, 0.3]
In[2]:= NIntegrate[1/Sqrt[(1 - t^2) (1 - 0.3 t^2)], {t, 0, 0.5}]  (* The integral it stands for *)
In[3]:= JacobiSN[InverseJacobiSN[0.5, 0.3], 0.3]
In[4]:= {InverseJacobiSN[v, 0], InverseJacobiSN[v, 1]}  (* Between ArcSin and ArcTanh *)
In[5]:= {InverseJacobiSN[0, m], InverseJacobiSN[1, m]}
In[6]:= N[InverseJacobiSN[1/2, 3/10], 30]
In[7]:= InverseJacobiSN[{-0.5, 0., 0.5, 0.9}, 0.3]
In[8]:= InverseJacobiSN[2., 0.3]  (* Complex outside -1 to 1 *)
In[9]:= Chop[JacobiSN[InverseJacobiSN[2., 0.3], 0.3]]
In[10]:= D[InverseJacobiSN[v, m], v]
In[11]:= Solve[JacobiSN[u, 1/3] == 1/2, u]  (* Solve returns one solution of a periodic equation *)
```

### Notes

`InverseJacobiSN[v, m]` is a `u` with `JacobiSN[u, m] == v`, namely `EllipticF[ArcSin[v], m]`. For `-1 <= v <= 1` and `0 <= m < 1` it is the real solution between `-EllipticK[m]` and `EllipticK[m]`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- All other solutions are `u + 4 j K` and `2 K - u + 4 j K` for integers `j`, apart from the imaginary period.
- `JacobiSN[InverseJacobiSN[v, m], m]` is not simplified for symbolic `v`.
- See also: `JacobiSN`, `EllipticF`, `ArcSin`.
