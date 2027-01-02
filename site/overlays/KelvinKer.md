### Worked examples

```mathematica
In[1]:= KelvinKer[1.]
In[2]:= Re[BesselK[0, 1. Exp[Pi I/4]]]  (* The definition, for real x > 0 *)
In[3]:= KelvinKer[0]  (* A logarithmic singularity *)
In[4]:= KelvinKer[2, 0]  (* Finite at the origin for order 2 *)
In[5]:= KelvinKer[1, 0]
In[6]:= KelvinKer[1, 2.]  (* Order 1 *)
In[7]:= N[KelvinKer[2], 30]
In[8]:= KelvinKer[{0.5, 1., 5.}]
In[9]:= KelvinKer[1. + I]  (* Complex arguments *)
In[10]:= D[KelvinKer[x], x]
In[11]:= FindRoot[KelvinKer[x], {x, 1.7}]  (* The first zero *)
In[12]:= NIntegrate[t KelvinKer[t], {t, 0, Infinity}] // Chop[#, 10^-6] &  (* The total weight over the plane is 0 *)
```

### Notes

`KelvinKer[n, z]` is the Kelvin function `ker_n(z)`, and `KelvinKer[z]` is `ker_0(z)`. For real `n` and real `x > 0`, `ker_n(x) + I kei_n(x) = Exp[-n Pi I/2] BesselK[n, x Exp[Pi I/4]]`.

- It oscillates with an amplitude that decays like `Exp[-x/Sqrt[2]]`.
- Near 0, `ker_0(x)` behaves like `-Log[x/2] - EulerGamma`. The branch cut is the negative real axis.
- At `z = 0` the value is `Infinity` for order 0, `1/2` for orders 2 and -2, and `ComplexInfinity` for order 1 and other singular orders.
- Exact nonzero arguments stay symbolic.
- See also: `KelvinKei`, `KelvinBer`, `BesselK`.
