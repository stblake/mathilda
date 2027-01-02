### Worked examples

```mathematica
In[1]:= KelvinBei[1.]
In[2]:= Im[BesselJ[0, 1. Exp[3 Pi I/4]]]  (* The definition, for real x *)
In[3]:= KelvinBei[0]
In[4]:= KelvinBei[1, 2.]  (* Order 1 *)
In[5]:= KelvinBei[-3, x]  (* Negative integer orders are reflected *)
In[6]:= N[KelvinBei[2], 30]
In[7]:= KelvinBei[{0.5, 1., 5.}]
In[8]:= KelvinBei[2. + I]  (* Complex arguments *)
In[9]:= D[KelvinBei[x], x]
In[10]:= FindRoot[KelvinBei[x], {x, 5}]  (* The first positive zero *)
In[11]:= {NIntegrate[t KelvinBer[t], {t, 0, 2}], 2 KelvinBei'[2.]}  (* The integral of t ber(t) is x bei'(x) *)
In[12]:= Abs[KelvinBer[3.] + I KelvinBei[3.]]  (* Relative current density in a wire at 3 reduced radii from the axis *)
```

### Notes

`KelvinBei[n, z]` is the Kelvin function `bei_n(z)`, and `KelvinBei[z]` is `bei_0(z)`. For real `n` and real `x >= 0`, `ber_n(x) + I bei_n(x) = BesselJ[n, x Exp[3 Pi I/4]]`.

- `ber + I bei` solves `x^2 w'' + x w' - (I x^2 + n^2) w = 0`. So `ber_0` and `bei_0` are linked: the operator `(x f')'/x` turns `bei` into `ber` and `ber` into `-bei`.
- For small `x`, `bei_0(x)` is close to `x^2/4`.
- Exact nonzero arguments stay symbolic.
- See also: `KelvinBer`, `KelvinKei`, `BesselJ`.
