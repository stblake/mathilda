### Worked examples

```mathematica
In[1]:= EllipticNomeQ[1/2]  (* Exact where the two quarter periods agree *)
In[2]:= {EllipticNomeQ[0], EllipticNomeQ[1]}
In[3]:= EllipticNomeQ[0.3]
In[4]:= Exp[-Pi EllipticK[0.7]/EllipticK[0.3]]  (* The definition *)
In[5]:= N[EllipticNomeQ[1/3], 30]
In[6]:= EllipticNomeQ[{0.1, 0.5, 0.9}]
In[7]:= InverseEllipticNomeQ[EllipticNomeQ[0.3]]
In[8]:= EllipticTheta[3, 0, EllipticNomeQ[0.3]]^2  (* A theta constant gives the quarter period *)
In[9]:= 2 EllipticK[0.3]/Pi
In[10]:= EllipticNomeQ[0.3 + 0.2 I]
In[11]:= EllipticNomeQ[m]  (* Symbolic arguments stay *)
```

### Notes

`EllipticNomeQ[m]` is the nome `q = Exp[-Pi EllipticK[1 - m]/EllipticK[m]]`. The argument is the **parameter** `m = k^2`, not the modulus `k`, as for `EllipticK` and the Jacobi functions.

- For `0 < m < 1` the nome is real and lies between 0 and 1. For small `m` it is close to `m/16`.
- Other real and complex `m` give a complex nome on the branches of `EllipticK`. For negative `m` the exact value is a negative real number; a tiny imaginary rounding part can remain.
- The nome is the `q` of `EllipticTheta`, whose series in `q` converge very fast because `q` is small: `m = 1/2` gives only `Exp[-Pi]`, about 0.043.
- The derivative is not evaluated.
- See also: `InverseEllipticNomeQ`, `EllipticK`, `EllipticTheta`.
