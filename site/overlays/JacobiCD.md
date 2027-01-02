### Worked examples

```mathematica
In[1]:= JacobiCD[0.8, 0.4]
In[2]:= JacobiCN[0.8, 0.4]/JacobiDN[0.8, 0.4]  (* The quotient that defines it *)
In[3]:= {JacobiCD[u, 0], JacobiCD[u, 1], JacobiCD[0, m]}
In[4]:= JacobiSN[0.8 + EllipticK[0.4], 0.4]  (* The function sn moved by a quarter period *)
In[5]:= N[JacobiCD[1/2, 3/10], 30]
In[6]:= JacobiCD[{0., 1., 2.}, 0.4]
In[7]:= JacobiCD[0.5 + 0.2 I, 0.3]
In[8]:= D[JacobiCD[u, m], u]
In[9]:= JacobiCD[-u, m]  (* Even in u *)
In[10]:= NDSolveValue[{y''[t] == -Sin[y[t]], y[0] == 2, y'[0] == 0}, y[3], {t, 0, 3}]  (* A pendulum released from rest at 2 radians *)
In[11]:= 2 ArcSin[Sin[1.] JacobiCD[3., Sin[1.]^2]]  (* Its exact solution *)
```

### Notes

`JacobiCD[u, m]` is the quotient `cd(u | m) = cn(u | m)/dn(u | m)`. It equals `sn(u + K | m)` with `K = EllipticK[m]`, so it is to `sn` what the cosine is to the sine. It satisfies the same equation as `sn`, `y'' = -(1 + m) y + 2 m y^3`, with `y(0) = 1` and `y'(0) = 0`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it has no poles and lies between -1 and 1.
- See also: `JacobiDC` (the reciprocal), `JacobiCN`, `JacobiDN`, `JacobiSN`.
