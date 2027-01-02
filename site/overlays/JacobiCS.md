### Worked examples

```mathematica
In[1]:= JacobiCS[0.8, 0.4]
In[2]:= JacobiCN[0.8, 0.4]/JacobiSN[0.8, 0.4]  (* The quotient that defines it *)
In[3]:= {JacobiCS[u, 0], JacobiCS[u, 1]}  (* Between the cotangent and the hyperbolic cosecant *)
In[4]:= JacobiCS[0, m]  (* A pole at the origin *)
In[5]:= NIntegrate[1/Sqrt[(t^2 + 1) (t^2 + 0.6)], {t, JacobiCS[0.8, 0.4], Infinity}]  (* It inverts this integral: the value is the argument 0.8 *)
In[6]:= N[JacobiCS[1/2, 3/10], 30]
In[7]:= JacobiCS[{0.5, 1., 1.5}, 0.4]
In[8]:= JacobiCS[0.5 + 0.2 I, 0.3]
In[9]:= D[JacobiCS[u, m], u]
In[10]:= JacobiCS[-u, m]  (* Odd in u *)
In[11]:= JacobiNS[0.8, 0.4]^2 - JacobiCS[0.8, 0.4]^2  (* As for the cosecant and cotangent *)
```

### Notes

`JacobiCS[u, m]` is the quotient `cs(u | m) = cn(u | m)/sn(u | m)`, the cotangent of the amplitude. On `0 < u < 2 K` it decreases from `Infinity` to `-Infinity`, with a zero at `K = EllipticK[m]`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the multiples of `2 EllipticK[m]`. `JacobiCS[0, m]` and `JacobiCS[0., m]` give `ComplexInfinity`.
- See also: `JacobiSC` (the reciprocal), `JacobiDS`, `JacobiNS`.
