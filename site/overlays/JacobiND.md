### Worked examples

```mathematica
In[1]:= JacobiND[0.8, 0.4]
In[2]:= 1/JacobiDN[0.8, 0.4]  (* The reciprocal of dn *)
In[3]:= {JacobiND[u, 0], JacobiND[u, 1], JacobiND[0, m]}
In[4]:= {JacobiND[EllipticK[0.4], 0.4], 1/Sqrt[0.6]}  (* The largest value on the real line *)
In[5]:= JacobiDN[0.8 + EllipticK[0.4], 0.4]/Sqrt[0.6]  (* The function dn moved by a quarter period and scaled *)
In[6]:= N[JacobiND[1/2, 3/10], 30]
In[7]:= JacobiND[{0., 1., 2.}, 0.4]
In[8]:= JacobiND[0.5 + 0.2 I, 0.3]
In[9]:= D[JacobiND[u, m], u]
In[10]:= JacobiND[-u, m]  (* Even in u *)
In[11]:= NDSolveValue[{y''[t] == 1.6 y[t] - 1.2 y[t]^3, y[0] == 1, y'[0] == 0}, y[2], {t, 0, 2}] - JacobiND[2., 0.4] // Chop[#, 10^-5] &  (* A solution of this equation *)
```

### Notes

`JacobiND[u, m]` is `nd(u | m) = 1/dn(u | m)`. It satisfies `y'' = (2 - m) y - 2 (1 - m) y^3` with `y(0) = 1` and `y'(0) = 0`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it has no poles. It oscillates between 1 and `1/Sqrt[1 - m]` with period `2 EllipticK[m]`.
- See also: `JacobiDN`, `JacobiSD`, `JacobiCD`.
