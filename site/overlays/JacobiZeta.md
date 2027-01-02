### Worked examples

```mathematica
In[1]:= JacobiZeta[1., 0.5]
In[2]:= EllipticE[1., 0.5] - EllipticE[0.5] EllipticF[1., 0.5]/EllipticK[0.5]  (* The definition *)
In[3]:= {JacobiZeta[0, m], JacobiZeta[phi, 0]}
In[4]:= N[JacobiZeta[1, 1/2], 30]
In[5]:= JacobiZeta[{0.5, 1., 1.5}, 0.5]
In[6]:= JacobiZeta[1. + Pi, 0.5] - JacobiZeta[1., 0.5] // Chop  (* Periodic, unlike the integrals it is made of *)
In[7]:= JacobiZeta[1., 1.]  (* At m = 1 it is the sine *)
In[8]:= {JacobiZeta[1., 1.*^-6], 1.*^-6/4 Sin[2.]}  (* Small m, where the two terms of the definition nearly cancel *)
In[9]:= FindMaximum[JacobiZeta[x, 0.5], {x, 0.7}]
In[10]:= JacobiZeta[1. + 0.5 I, 0.5]
In[11]:= JacobiZeta[phi, m]  (* Symbolic arguments stay *)
```

### Notes

`JacobiZeta[phi, m]` is Jacobi's zeta function `Z(phi | m) = E(phi | m) - E(m) F(phi | m)/K(m)`. It is the part of the incomplete integral of the second kind that is left after the steady growth is taken off.

- The first argument is the **amplitude** `phi`, not `u = EllipticF[phi, m]`. Some books write `Z(u)`; that is `JacobiZeta[JacobiAmplitude[u, m], m]`.
- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- It is odd in `phi` and has period `Pi`. For `m < 1` it vanishes at every multiple of `Pi/2`; at machine precision a rounding-size number can appear there.
- `D` and `Integrate` do not evaluate it.
- See also: `EllipticE`, `EllipticF`, `EllipticK`.
