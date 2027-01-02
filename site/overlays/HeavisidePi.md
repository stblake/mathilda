### Worked examples

```mathematica
In[1]:= HeavisidePi[{-1, 0, 1/4, 0.6}]
In[2]:= {HeavisidePi[1/2], UnitBox[1/2]}  (* No value at the jump, unlike UnitBox *)
In[3]:= HeavisidePi[1/4, 1/3]  (* Several arguments give the indicator of a box *)
In[4]:= HeavisidePi[1/2, 2]  (* Zero as soon as one argument is outside *)
In[5]:= Integrate[HeavisidePi[x], {x, -Infinity, Infinity}]  (* Unit area *)
In[6]:= Integrate[x^2 HeavisidePi[x], {x, -Infinity, Infinity}]  (* Variance of the uniform distribution *)
In[7]:= Integrate[HeavisidePi[x/2] Exp[x], {x, -Infinity, Infinity}]  (* Scaling the argument widens the box *)
In[8]:= Integrate[HeavisidePi[x] Cos[w x], {x, -1, 1}]  (* Its Fourier integral *)
In[9]:= Integrate[HeavisidePi[t] HeavisidePi[1/3 - t], {t, -Infinity, Infinity}]  (* The convolution with itself is a triangle *)
In[10]:= HeavisideLambda[1/3]
```

### Notes

`HeavisidePi[x]` is the box function: 1 for `Abs[x] < 1/2` and 0 for `Abs[x] > 1/2`. `HeavisidePi[x1, x2, ...]` is the product of the one-dimensional values.

- At `x = 1/2` and `x = -1/2` it has no value and stays unevaluated. It is meant as a generalised function, for which the value at a single point has no meaning. Use `UnitBox` if a value is needed there.
- Its Fourier integral is `2 Sin[w/2]/w`.
- The derivative is not evaluated.
- See also: `UnitBox`, `HeavisideLambda`, `HeavisideTheta`.
