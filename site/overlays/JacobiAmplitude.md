### Worked examples

```mathematica
In[1]:= JacobiAmplitude[1., 0.3]
In[2]:= EllipticF[JacobiAmplitude[1., 0.3], 0.3]  (* The inverse of EllipticF in its first argument *)
In[3]:= {Sin[JacobiAmplitude[1., 0.3]], JacobiSN[1., 0.3]}  (* Its sine is sn *)
In[4]:= {JacobiAmplitude[u, 0], JacobiAmplitude[u, 1], JacobiAmplitude[0, m]}
In[5]:= N[JacobiAmplitude[2, 1/2], 30]
In[6]:= JacobiAmplitude[{1., 10., 20.}, 0.3]  (* Grows without jumps *)
In[7]:= JacobiAmplitude[1. + 4 EllipticK[0.3], 0.3] - JacobiAmplitude[1., 0.3] - 2 Pi // Chop  (* One turn for each period 4 K *)
In[8]:= D[JacobiAmplitude[u, m], u]
In[9]:= Series[JacobiAmplitude[u, m], {u, 0, 5}]
In[10]:= JacobiAmplitude[-u, m]  (* Odd in u *)
In[11]:= NDSolveValue[{y''[t] == -Sin[y[t]], y[0] == 0, y'[0] == 3}, y[4], {t, 0, 4}] - 2 JacobiAmplitude[1.5 4, 4/9] // Chop[#, 10^-4] &  (* A pendulum that goes over the top: angle 2 am(w t/2 | 4/w^2) *)
```

### Notes

`JacobiAmplitude[u, m]` is the amplitude `am(u | m)`, the angle `phi` with `u = EllipticF[phi, m]`. Then `Sin[phi]` is `sn`, `Cos[phi]` is `cn`, and the derivative in `u` is `dn`. Angles are in radians.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` the function is continuous and increasing, and `am(u + 4 K) = am(u) + 2 Pi`. It is not reduced to `(-Pi, Pi]`.
- `Sin[JacobiAmplitude[u, m]]` is not rewritten to `JacobiSN[u, m]`.
- See also: `EllipticF`, `JacobiSN`, `JacobiCN`, `JacobiDN`.
