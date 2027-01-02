### Worked examples

```mathematica
In[1]:= KelvinBer[1.]
In[2]:= Re[BesselJ[0, 1. Exp[3 Pi I/4]]]  (* The definition, for real x *)
In[3]:= KelvinBer[0]
In[4]:= KelvinBer[x]  (* One argument means order 0 *)
In[5]:= KelvinBer[1, 2.]  (* Order 1 *)
In[6]:= KelvinBer[-1, x]  (* Negative integer orders are reflected *)
In[7]:= N[KelvinBer[2], 30]
In[8]:= KelvinBer[{0.5, 1., 5.}]
In[9]:= KelvinBer[1. + I]  (* Complex arguments *)
In[10]:= D[KelvinBer[n, x], x]
In[11]:= Sum[(-1)^k (1/2)^(4 k)/((2 k)!)^2, {k, 0, 5}] // N  (* The power series at x = 1 *)
In[12]:= FindRoot[KelvinBer[x], {x, 2.8}]  (* The first zero *)
```

### Notes

`KelvinBer[n, z]` is the Kelvin function `ber_n(z)`, and `KelvinBer[z]` is `ber_0(z)`. For real `n` and real `x >= 0`, `ber_n(x) + I bei_n(x) = BesselJ[n, x Exp[3 Pi I/4]]`. Complex arguments use the analytic continuation of this real part, not the real part itself.

- These functions describe the skin effect: the alternating current density in a round wire of radius `a` is proportional to `ber(Sqrt[2] r/d) + I bei(Sqrt[2] r/d)`, with `d` the skin depth.
- It oscillates with an amplitude that grows like `Exp[x/Sqrt[2]]`.
- Exact nonzero arguments stay symbolic.
- See also: `KelvinBei`, `KelvinKer`, `KelvinKei`, `BesselJ`.
