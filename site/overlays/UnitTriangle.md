### Worked examples

```mathematica
In[1]:= UnitTriangle[{-2, -1/2, 0, 1/4, 1}]
In[2]:= UnitTriangle[0.3]
In[3]:= UnitTriangle[1/2, 1/4]  (* Several arguments give a product *)
In[4]:= UnitTriangle[x]  (* Symbolic arguments stay *)
In[5]:= Integrate[UnitTriangle[x], {x, -Infinity, Infinity}]  (* Unit area *)
In[6]:= Integrate[UnitTriangle[x]^2, {x, -Infinity, Infinity}]
In[7]:= Integrate[UnitTriangle[x] Cos[x], {x, -1, 1}]
In[8]:= UnitTriangle[Pi/4]  (* Exact constants are compared with 0 and 1 *)
In[9]:= {1, 3, 2} . Table[UnitTriangle[3/2 - k], {k, 0, 2}]  (* Linear interpolation of the data 1, 3, 2 at x = 3/2 *)
In[10]:= Integrate[UnitBox[t] UnitBox[1/3 - t], {t, -Infinity, Infinity}] - UnitTriangle[1/3]  (* The convolution of two unit boxes *)
```

### Notes

`UnitTriangle[x]` is `1 - Abs[x]` for `Abs[x] <= 1` and 0 elsewhere: a triangle of height 1 on the interval from -1 to 1. `UnitTriangle[x1, x2, ...]` is the product of the one-dimensional values.

- It is the "hat" function of linear interpolation and finite elements, and the Bartlett window of signal processing.
- It is continuous, but has corners at -1, 0 and 1. The derivative is not evaluated.
- `HeavisideLambda` has the same values.
- See also: `HeavisideLambda`, `UnitBox`, `Ramp`.
