### Worked examples

```mathematica
In[1]:= JacobiCN[0.5, 0.3]
In[2]:= {JacobiCN[u, 0], JacobiCN[u, 1]}  (* Between the cosine and the hyperbolic secant *)
In[3]:= N[JacobiCN[1/2, 3/10], 30]
In[4]:= JacobiCN[0.8, 0.4]^2 + JacobiSN[0.8, 0.4]^2  (* The circular identity holds for every m *)
In[5]:= JacobiCN[{0., 1., 2., 3.}, 0.9]
In[6]:= JacobiCN[0.5 + 0.2 I, 0.3]
In[7]:= D[JacobiCN[u, m], u]
In[8]:= Series[JacobiCN[u, m], {u, 0, 5}]
In[9]:= Integrate[JacobiCN[u, m], u]
In[10]:= JacobiCN[-u, m]  (* Even in u *)
In[11]:= NDSolveValue[{x''[t] + x[t] + x[t]^3 == 0, x[0] == 1, x'[0] == 0}, x[2], {t, 0, 2}]  (* The Duffing oscillator *)
In[12]:= JacobiCN[Sqrt[2.] 2, 1/4]  (* Its closed form: frequency Sqrt[2], parameter 1/4 *)
```

### Notes

`JacobiCN[u, m]` is the Jacobi elliptic function `cn(u | m)`, the cosine of the amplitude: `cn(u | m) = Cos[phi]` where `u = EllipticF[phi, m]`. It satisfies `y'' = (2 m - 1) y - 2 m y^3`, which makes it the solution of the undamped Duffing equation and the profile of cnoidal water waves.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` the period is `4 EllipticK[m]`, and the first positive zero is at `EllipticK[m]`.
- See also: `JacobiSN`, `JacobiDN`, `InverseJacobiCN`.
