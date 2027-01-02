### Worked examples

```mathematica
In[1]:= DiracDelta[{-1, 2, 0.5}]  (* Zero away from the origin *)
In[2]:= DiracDelta[0]  (* No value at the origin *)
In[3]:= Integrate[DiracDelta[x - 2] Cos[x], {x, -Infinity, Infinity}]  (* The defining property *)
In[4]:= Integrate[DiracDelta[x - a] f[x], {x, -Infinity, Infinity}]
In[5]:= Integrate[DiracDelta[x - 2] Cos[x], {x, 3, 5}]  (* Zero when the point is outside the range *)
In[6]:= Integrate[DiracDelta[2 x], {x, -Infinity, Infinity}]  (* Scaling divides by Abs of the slope *)
In[7]:= Integrate[DiracDelta[x^2 - 4] x^2, {x, -Infinity, Infinity}]  (* One contribution from each root *)
In[8]:= Integrate[DiracDelta'[x] Exp[3 x], {x, -Infinity, Infinity}]  (* The derivative picks out minus the slope *)
In[9]:= Integrate[DiracDelta[x], x]
In[10]:= LaplaceTransform[DiracDelta[t - 3], t, s]
In[11]:= DiracDelta[1 - x]  (* Even, so a canonical sign is chosen *)
In[12]:= DSolve[{y''[t] + y[t] == DiracDelta[t - 1], y[0] == 0, y'[0] == 0}, y[t], t]  (* An oscillator struck at t = 1 *)
```

### Notes

`DiracDelta[x]` is the Dirac delta, a unit impulse at 0. It is a generalised function: it is 0 for every nonzero real argument, and `Integrate[DiracDelta[x - a] f[x], {x, -Infinity, Infinity}]` is `f[a]`. `DiracDelta[x1, x2, ...]` is the product of one-dimensional impulses.

- `DiracDelta[0]` has no value and stays unevaluated.
- It acts only under exact `Integrate`, the transforms and `DSolve`. Numerical integration samples points and does not see it.
- An impulse exactly at an end of the integration range counts half.
- `DiracDelta'[x]`, `DiracDelta''[x]` and so on are its derivatives.
- See also: `HeavisideTheta`, `KroneckerDelta`, `Integrate`.
