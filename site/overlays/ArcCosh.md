### Worked examples

```mathematica
In[1]:= {ArcCosh[1], ArcCosh[0], ArcCosh[1/2], ArcCosh[-1], ArcCosh[Infinity]}  (* on [-1, 1) the value is I ArcCos[x] *)
```

```mathematica
In[1]:= N[ArcCosh[2], 30]  (* real for x > 1 *)
```

```mathematica
In[1]:= ArcCosh[{1., 2., 10., 0.5, -2.}]  (* the result turns complex below 1 *)
```

```mathematica
In[1]:= {N[ArcCosh[-2]], ArcCosh[-2.]}  (* exact N and machine agree on the side of the cut *)
```

```mathematica
In[1]:= N[ArcCosh[2 + I], 30]  (* a complex argument at 30 digits *)
```

```mathematica
In[1]:= ArcCosh[2. + 1. I]  (* the same at machine precision *)
```

```mathematica
In[1]:= D[ArcCosh[x], x]  (* the derivative *)
```

### Notes

- `ArcCosh[z]` is the principal inverse hyperbolic cosine, `Log[z + Sqrt[z - 1] Sqrt[z + 1]]`. It is real only for real `z >= 1`. The branch cut is the real axis `x < 1`, and on it the value is taken from above: `ArcCosh[-2.]` is `1.31696 + 3.14159 I`.
- On `[-1, 1)`, an exact argument with an exact `ArcCos` gives `I ArcCos[x]`: `ArcCosh[0] = I Pi/2`, `ArcCosh[1/2] = I Pi/3`, `ArcCosh[-1] = I Pi`. `ArcCosh[2]` stays symbolic.
- A machine list that strays below `1` comes back complex, as in the third example. At arbitrary precision a real `x` in `[-1, 1)` has an exact zero real part.
- `Compile[]` lowers it with result type `Complex`, even for a real argument.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
