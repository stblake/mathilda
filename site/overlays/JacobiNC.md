### Worked examples

```mathematica
In[1]:= JacobiNC[0.8, 0.4]
In[2]:= 1/JacobiCN[0.8, 0.4]  (* The reciprocal of cn *)
In[3]:= {JacobiNC[u, 0], JacobiNC[u, 1], JacobiNC[0, m]}
In[4]:= JacobiCN[0.8 I, 0.6]  (* Jacobi's imaginary transformation: cn(i u | 1 - m) = nc(u | m) *)
In[5]:= JacobiNC[0.8, 0.4]^2 - JacobiSC[0.8, 0.4]^2  (* As for the secant and tangent *)
In[6]:= N[JacobiNC[1/2, 3/10], 30]
In[7]:= JacobiNC[{0., 0.5, 1.}, 0.4]
In[8]:= JacobiNC[0.5 + 0.2 I, 0.3]
In[9]:= D[JacobiNC[u, m], u]
In[10]:= Series[JacobiNC[u, m], {u, 0, 4}]
In[11]:= JacobiNC[-u, m]  (* Even in u *)
```

### Notes

`JacobiNC[u, m]` is `nc(u | m) = 1/cn(u | m)`, the secant of the amplitude. It satisfies `y'' = (2 m - 1) y + 2 (1 - m) y^3`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the odd multiples of `EllipticK[m]`, the zeros of `cn`.
- See also: `JacobiCN`, `JacobiSC`, `JacobiDC`.
