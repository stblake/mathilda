### Worked examples

```mathematica
In[1]:= JacobiDN[0.5, 0.3]
In[2]:= {JacobiDN[u, 0], JacobiDN[u, 1]}  (* Constant at m = 0 *)
In[3]:= N[JacobiDN[1/2, 3/10], 30]
In[4]:= JacobiDN[0.8, 0.4]^2 + 0.4 JacobiSN[0.8, 0.4]^2  (* The identity that defines it *)
In[5]:= {JacobiDN[0., 0.3], JacobiDN[EllipticK[0.3], 0.3], Sqrt[0.7]}  (* Largest value 1, smallest value Sqrt[1 - m] *)
In[6]:= JacobiDN[{0.5, 1., 1.5}, 0.9]
In[7]:= JacobiDN[0.5 + 0.2 I, 0.3]
In[8]:= D[JacobiDN[u, m], u]
In[9]:= Integrate[JacobiDN[u, m], u]  (* The amplitude *)
In[10]:= Series[JacobiDN[u, m], {u, 0, 5}]
In[11]:= NIntegrate[JacobiDN[t, 0.3]^2, {t, 0, 1}] - EllipticE[JacobiAmplitude[1., 0.3], 0.3] // Chop  (* Its square integrates to the second kind *)
In[12]:= JacobiDN[1. + 2 EllipticK[0.3], 0.3] - JacobiDN[1., 0.3] // Chop  (* The real period is 2 K *)
```

### Notes

`JacobiDN[u, m]` is the Jacobi elliptic function `dn(u | m) = Sqrt[1 - m sn(u | m)^2]`, the derivative of the amplitude with respect to `u`. It satisfies `y'' = (2 - m) y - 2 y^3`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it is positive, even, and periodic with period `2 EllipticK[m]`, half that of `sn` and `cn`.
- See also: `JacobiSN`, `JacobiCN`, `JacobiAmplitude`, `InverseJacobiDN`, `EllipticE`.
