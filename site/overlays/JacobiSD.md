### Worked examples

```mathematica
In[1]:= JacobiSD[0.8, 0.4]
In[2]:= JacobiSN[0.8, 0.4]/JacobiDN[0.8, 0.4]  (* The quotient that defines it *)
In[3]:= {JacobiSD[u, 0], JacobiSD[u, 1], JacobiSD[0, m]}
In[4]:= JacobiCN[0.8 - EllipticK[0.4], 0.4]/Sqrt[0.6]  (* The function cn moved by a quarter period and scaled *)
In[5]:= JacobiSN[0.8, -1.]  (* A negative parameter turns sn into sd *)
In[6]:= JacobiSD[Sqrt[2.] 0.8, 1/2]/Sqrt[2.]
In[7]:= N[JacobiSD[1/2, 3/10], 30]
In[8]:= JacobiSD[{0., 1., 2.}, 0.4]
In[9]:= JacobiSD[0.5 + 0.2 I, 0.3]
In[10]:= D[JacobiSD[u, m], u]
In[11]:= JacobiSD[-u, m]  (* Odd in u *)
```

### Notes

`JacobiSD[u, m]` is the quotient `sd(u | m) = sn(u | m)/dn(u | m)`. It equals `cn(u - K | m)/Sqrt[1 - m]` with `K = EllipticK[m]`. `JacobiSD[Sqrt[2] x, 1/2]/Sqrt[2]` is the lemniscate sine of `x`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it has no poles. It oscillates between `-1/Sqrt[1 - m]` and `1/Sqrt[1 - m]` with period `4 EllipticK[m]`.
- See also: `JacobiDS` (the reciprocal), `JacobiSN`, `JacobiND`.
