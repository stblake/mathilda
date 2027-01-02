### Worked examples

```mathematica
In[1]:= InverseJacobiDN[0.9, 0.3]
In[2]:= NIntegrate[1/Sqrt[(1 - t^2) (t^2 - 0.7)], {t, 0.9, 1}]  (* The integral it stands for *)
In[3]:= JacobiDN[InverseJacobiDN[0.9, 0.3], 0.3]
In[4]:= {InverseJacobiDN[1, m], InverseJacobiDN[v, 1]}
In[5]:= N[InverseJacobiDN[9/10, 3/10], 30]
In[6]:= InverseJacobiDN[{0.85, 0.9, 0.95, 1.}, 0.3]
In[7]:= InverseJacobiDN[0.5, 0.3]  (* Below Sqrt[1 - m] no real solution exists *)
In[8]:= Chop[JacobiDN[InverseJacobiDN[0.5, 0.3], 0.3]]
In[9]:= D[InverseJacobiDN[v, m], v]
In[10]:= InverseJacobiDN[v, 0]  (* At m = 0 the function dn is constant, so there is no inverse *)
```

### Notes

`InverseJacobiDN[v, m]` is a `u` with `JacobiDN[u, m] == v`, namely `EllipticF[ArcSin[Sqrt[(1 - v^2)/m]], m]`. For `0 < m < 1` the function `dn` takes only the values from `Sqrt[1 - m]` to 1 on the real line. For those `v` the result is the real solution between 0 and `EllipticK[m]`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- For `0 <= v < Sqrt[1 - m]` the result is `K + I y` with real `y > 0`, on the line where `dn` runs down from `Sqrt[1 - m]` to 0.
- See also: `JacobiDN`, `EllipticF`, `ArcSech`.
