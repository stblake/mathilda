### Worked examples

```mathematica
In[1]:= JacobiNS[0.8, 0.4]
In[2]:= 1/JacobiSN[0.8, 0.4]  (* The reciprocal of sn *)
In[3]:= {JacobiNS[u, 0], JacobiNS[u, 1]}
In[4]:= {JacobiNS[0, m], JacobiNS[0., 0.4]}  (* A pole at the origin *)
In[5]:= Normal[Series[JacobiNS[u, m], {u, 0, 1}]]  (* The simple pole has residue 1 *)
In[6]:= NIntegrate[1/Sqrt[(t^2 - 1) (t^2 - 0.4)], {t, JacobiNS[0.8, 0.4], Infinity}]  (* It inverts this integral: the value is the argument 0.8 *)
In[7]:= N[JacobiNS[1/2, 3/10], 30]
In[8]:= JacobiNS[{0.5, 1., 1.5}, 0.4]
In[9]:= JacobiNS[0.5 + 0.2 I, 0.3]
In[10]:= D[JacobiNS[u, m], u]
In[11]:= JacobiNS[-u, m]  (* Odd in u *)
```

### Notes

`JacobiNS[u, m]` is `ns(u | m) = 1/sn(u | m)`, the cosecant of the amplitude. Its square is a Weierstrass elliptic function up to a constant: `ns(u | m)^2 - (1 + m)/3` has a double pole `1/u^2` at the origin and no constant term.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the multiples of `2 EllipticK[m]`.
- See also: `JacobiSN`, `JacobiCS`, `JacobiDS`.
