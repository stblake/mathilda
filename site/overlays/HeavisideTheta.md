### Worked examples

```mathematica
In[1]:= HeavisideTheta[{-2, 3, 0.5}]
In[2]:= {HeavisideTheta[0], UnitStep[0]}  (* No value at the jump, unlike UnitStep *)
In[3]:= HeavisideTheta[1, -2, x]  (* Several arguments give a product, here 0 *)
In[4]:= HeavisideTheta[3, x]  (* Arguments known to be positive drop out *)
In[5]:= D[HeavisideTheta[x], x]  (* The derivative is an impulse *)
In[6]:= Integrate[HeavisideTheta[x - 1] Exp[-x], {x, -Infinity, Infinity}]
In[7]:= LaplaceTransform[HeavisideTheta[t - 2], t, s]
In[8]:= InverseLaplaceTransform[Exp[-2 s]/s, s, t]
In[9]:= Refine[HeavisideTheta[x], x > 0]
In[10]:= Integrate[DiracDelta[x], x]
In[11]:= DSolve[{y'[t] + y[t] == HeavisideTheta[t - 1], y[0] == 0}, y[t], t]  (* A switch closed at t = 1 *)
```

### Notes

`HeavisideTheta[x]` is 1 for `x > 0` and 0 for `x < 0`. `HeavisideTheta[x1, x2, ...]` is 1 when every argument is positive and 0 when one is negative.

- At `x = 0` it has no value and stays unevaluated. It is a generalised function whose derivative is `DiracDelta`. `UnitStep` is the ordinary step function, with the value 1 at 0 and derivative 0 away from it.
- Use it to switch terms on in differential equations and transforms.
- Use `Refine` or `Assuming` with the sign of a symbolic argument.
- See also: `DiracDelta`, `UnitStep`, `HeavisidePi`.
