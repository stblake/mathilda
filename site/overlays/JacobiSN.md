### Worked examples

```mathematica
In[1]:= JacobiSN[0.5, 0.3]
In[2]:= {JacobiSN[u, 0], JacobiSN[u, 1]}  (* Between the sine and the hyperbolic tangent *)
In[3]:= N[JacobiSN[1/2, 3/10], 30]
In[4]:= JacobiSN[EllipticF[0.7, 0.3], 0.3] - Sin[0.7] // Chop  (* The inverse of the elliptic integral of the first kind *)
In[5]:= JacobiSN[{0.5, 1., 1.5}, 0.3]
In[6]:= JacobiSN[0.5 + 0.2 I, 0.3]  (* Complex argument *)
In[7]:= {JacobiSN[0.5, 2.], JacobiSN[0.5, -1.]}  (* A parameter outside 0 to 1 *)
In[8]:= D[JacobiSN[u, m], u]
In[9]:= Series[JacobiSN[u, m], {u, 0, 5}]
In[10]:= Integrate[JacobiSN[u, m], u]
In[11]:= JacobiSN[-u, m]  (* Odd in u *)
In[12]:= JacobiSN[1. + 4 EllipticK[0.3], 0.3] - JacobiSN[1., 0.3] // Chop  (* The real period is 4 K *)
In[13]:= NDSolveValue[{y''[t] == -1.3 y[t] + 0.6 y[t]^3, y[0] == 0, y'[0] == 1}, y[2], {t, 0, 2}] - JacobiSN[2., 0.3] // Chop[#, 10^-5] &  (* An anharmonic oscillator *)
```

### Notes

`JacobiSN[u, m]` is the Jacobi elliptic function `sn(u | m)`, the sine of the amplitude: `sn(u | m) = Sin[phi]` where `u = EllipticF[phi, m]`. It satisfies `y'' = -(1 + m) y + 2 m y^3`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it is periodic with period `4 EllipticK[m]` and has the same zeros and sign changes as a sine.
- `JacobiSN[EllipticK[m], m]` is 1, but the exact call is not simplified.
- See also: `JacobiCN`, `JacobiDN`, `JacobiAmplitude`, `InverseJacobiSN`, `EllipticF`.
