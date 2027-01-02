### Worked examples

```mathematica
In[1]:= KelvinKei[1.]
In[2]:= Im[BesselK[0, 1. Exp[Pi I/4]]]  (* The definition, for real x > 0 *)
In[3]:= KelvinKei[0]  (* Finite at the origin *)
In[4]:= KelvinKei[1, 2.]  (* Order 1 *)
In[5]:= N[KelvinKei[2], 30]
In[6]:= KelvinKei[{0.5, 1., 5.}]
In[7]:= KelvinKei[1. + I]  (* Complex arguments *)
In[8]:= D[KelvinKei[x], x]
In[9]:= FindRoot[KelvinKei[x], {x, 3.9}]  (* The first zero *)
In[10]:= NIntegrate[t KelvinKei[t], {t, 0, Infinity}]  (* The total weight that normalises a point load *)
In[11]:= Table[KelvinKei[r]/KelvinKei[0.], {r, 0., 4., 1.}]  (* Deflection of a floating plate at distance r from a point load, relative to the centre *)
```

### Notes

`KelvinKei[n, z]` is the Kelvin function `kei_n(z)`, and `KelvinKei[z]` is `kei_0(z)`. For real `n` and real `x > 0`, `ker_n(x) + I kei_n(x) = Exp[-n Pi I/2] BesselK[n, x Exp[Pi I/4]]`.

- It is the shape of a thin elastic plate on a liquid or elastic foundation under a point load. In geophysics `-kei_0` gives the bending of the lithosphere under a seamount.
- `KelvinKei[0]` is `-Pi/4`. All other integer orders are singular at 0 and give `ComplexInfinity` there.
- It oscillates with an amplitude that decays like `Exp[-x/Sqrt[2]]`. The branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic.
- See also: `KelvinKer`, `KelvinBei`, `BesselK`.
