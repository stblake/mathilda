### Worked examples

```mathematica
In[1]:= JacobiDC[0.8, 0.4]
In[2]:= JacobiDN[0.8, 0.4]/JacobiCN[0.8, 0.4]  (* The quotient that defines it *)
In[3]:= {JacobiDC[u, 0], JacobiDC[u, 1], JacobiDC[0, m]}
In[4]:= NIntegrate[1/Sqrt[(t^2 - 1) (t^2 - 0.4)], {t, 1, JacobiDC[0.8, 0.4]}]  (* It inverts this integral: the value is the argument 0.8 *)
In[5]:= JacobiNS[EllipticK[0.4] - 0.8, 0.4]  (* The function ns seen from the other end of the quarter period *)
In[6]:= N[JacobiDC[1/2, 3/10], 30]
In[7]:= JacobiDC[{0., 0.5, 1.}, 0.4]
In[8]:= JacobiDC[0.5 + 0.2 I, 0.3]
In[9]:= D[JacobiDC[u, m], u]
In[10]:= JacobiDC[-u, m]  (* Even in u *)
```

### Notes

`JacobiDC[u, m]` is the quotient `dc(u | m) = dn(u | m)/cn(u | m)`. It starts at 1 for `u = 0` and grows to a pole at `u = K`, with `K = EllipticK[m]`. It equals `ns(K - u | m)`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the odd multiples of `EllipticK[m]`. Between two of them the function is at least 1 in absolute value when `0 <= m < 1`.
- See also: `JacobiCD` (the reciprocal), `JacobiNC`, `JacobiSC`.
