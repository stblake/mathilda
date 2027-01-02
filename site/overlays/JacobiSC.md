### Worked examples

```mathematica
In[1]:= JacobiSC[0.8, 0.4]
In[2]:= Tan[JacobiAmplitude[0.8, 0.4]]  (* The tangent of the amplitude *)
In[3]:= {JacobiSC[u, 0], JacobiSC[u, 1], JacobiSC[0, m]}
In[4]:= JacobiSN[0.8 I, 0.6]  (* Jacobi's imaginary transformation: sn(i u | 1 - m) = i sc(u | m) *)
In[5]:= NIntegrate[1/Sqrt[(1 + t^2) (1 + 0.6 t^2)], {t, 0, JacobiSC[0.8, 0.4]}]  (* It inverts this integral: the value is the argument 0.8 *)
In[6]:= N[JacobiSC[1/2, 3/10], 30]
In[7]:= JacobiSC[{0., 0.5, 1.}, 0.4]
In[8]:= JacobiSC[0.5 + 0.2 I, 0.3]
In[9]:= D[JacobiSC[u, m], u]
In[10]:= JacobiSC[-u, m]  (* Odd in u *)
In[11]:= NDSolveValue[{y'[x] == Sqrt[(1 + y[x]^2) (1 + 0.6 y[x]^2)], y[0] == 0}, y[1], {x, 0, 1}] - JacobiSC[1., 0.4] // Chop[#, 10^-5] &  (* A solution of this equation *)
```

### Notes

`JacobiSC[u, m]` is the quotient `sc(u | m) = sn(u | m)/cn(u | m)`, the tangent of the amplitude. It solves `y'^2 = (1 + y^2) (1 + (1 - m) y^2)` with `y(0) = 0`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the odd multiples of `EllipticK[m]` and zeros at the even ones. The real period is `2 EllipticK[m]`.
- See also: `JacobiCS` (the reciprocal), `JacobiNC`, `JacobiAmplitude`.
