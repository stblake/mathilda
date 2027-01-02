### Worked examples

```mathematica
In[1]:= JacobiDS[0.8, 0.4]
In[2]:= JacobiDN[0.8, 0.4]/JacobiSN[0.8, 0.4]  (* The quotient that defines it *)
In[3]:= {JacobiDS[u, 0], JacobiDS[u, 1]}
In[4]:= JacobiDS[0, m]  (* A pole at the origin *)
In[5]:= NIntegrate[1/Sqrt[(t^2 + 0.4) (t^2 - 0.6)], {t, JacobiDS[0.8, 0.4], Infinity}]  (* It inverts this integral: the value is the argument 0.8 *)
In[6]:= JacobiDS[0.8, 0.4]^2 - JacobiCS[0.8, 0.4]^2  (* Always 1 - m *)
In[7]:= N[JacobiDS[1/2, 3/10], 30]
In[8]:= JacobiDS[{0.5, 1., 1.5}, 0.4]
In[9]:= JacobiDS[0.5 + 0.2 I, 0.3]
In[10]:= D[JacobiDS[u, m], u]
In[11]:= JacobiDS[-u, m]  (* Odd in u *)
```

### Notes

`JacobiDS[u, m]` is the quotient `ds(u | m) = dn(u | m)/sn(u | m)`. For `0 <= m < 1` it is positive on `0 < u < 2 K`, with the smallest value `Sqrt[1 - m]` at `K = EllipticK[m]`. Its square differs from `cs^2` and `ns^2` by constants: `ds^2 = cs^2 + 1 - m = ns^2 - m`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the multiples of `2 EllipticK[m]`. `JacobiDS[0, m]` gives `ComplexInfinity`.
- See also: `JacobiSD` (the reciprocal), `JacobiCS`, `JacobiNS`.
