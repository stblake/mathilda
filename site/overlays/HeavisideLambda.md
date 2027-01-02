### Worked examples

```mathematica
In[1]:= HeavisideLambda[{-2, -1/2, 0, 0.25, 1}]
In[2]:= HeavisideLambda[1/2, 1/4]  (* Several arguments give a product *)
In[3]:= HeavisideLambda[x]  (* Symbolic arguments stay *)
In[4]:= Integrate[HeavisideLambda[x], {x, -Infinity, Infinity}]  (* Unit area *)
In[5]:= Integrate[x^2 HeavisideLambda[x], {x, -Infinity, Infinity}]  (* Its variance *)
In[6]:= Integrate[HeavisideLambda[x] Cos[x], {x, -1, 1}]
In[7]:= Integrate[HeavisideLambda[x] DiracDelta[x - 1/3], {x, -Infinity, Infinity}]
In[8]:= {HeavisideLambda[1/3], UnitTriangle[1/3]}  (* The same values as UnitTriangle *)
In[9]:= Integrate[HeavisideLambda[x] Cos[w x], {x, -1, 1}]  (* Its Fourier integral, a squared sinc *)
In[10]:= Integrate[HeavisidePi[t] HeavisidePi[1/4 - t], {t, -Infinity, Infinity}] - HeavisideLambda[1/4]  (* The convolution of two boxes *)
```

### Notes

`HeavisideLambda[x]` is the triangle function: `1 - Abs[x]` for `Abs[x] <= 1` and 0 elsewhere. `HeavisideLambda[x1, x2, ...]` is the product of the one-dimensional values.

- It is the convolution of `HeavisidePi` with itself, and it is meant for use with `DiracDelta` and `HeavisideTheta` in transforms.
- Its Fourier integral is `2 (1 - Cos[w])/w^2`.
- It is continuous, so it has a value everywhere, unlike `HeavisidePi` and `HeavisideTheta`. The derivative is not evaluated.
- See also: `UnitTriangle`, `HeavisidePi`, `HeavisideTheta`.
