### Worked examples

```mathematica
In[1]:= {ArcCot[0], ArcCot[1], ArcCot[Sqrt[3]], ArcCot[-1 + Sqrt[2]], ArcCot[Infinity]}  (* exact angles from the forward Cot table *)
```

```mathematica
In[1]:= N[ArcCot[2], 30]  (* equals ArcTan[1/2] *)
```

```mathematica
In[1]:= ArcCot[{-2., -0., 0., 0.5, 2.}]  (* the IEEE sign of zero picks -Pi/2 or Pi/2 *)
```

```mathematica
In[1]:= ArcCot[1. + 2. I]  (* a complex argument *)
```

```mathematica
In[1]:= N[ArcCot[I/2]]  (* a point on the imaginary-axis cut *)
```

```mathematica
In[1]:= N[ArcCot[1/2 + I], 25]  (* a complex argument at 25 digits *)
```

```mathematica
In[1]:= D[ArcCot[x], x]  (* the derivative *)
```

### Notes

- `ArcCot[z]` is `ArcTan[1/z]`. It is odd, real on the real line, and discontinuous at `0`. For real `x` its values lie in `(-Pi/2, Pi/2]`: `ArcCot[-1] = -Pi/4`, not `3 Pi/4`.
- `ArcCot[0]` is `Pi/2`. A machine zero follows the IEEE sign, so `ArcCot[-0.]` is `-Pi/2` on every surface.
- Exact angles come from inverting the `Cot` table over the denominators 1, 2, 3, 4, 5, 6, 8, 10 and 12, so `ArcCot[-1 + Sqrt[2]] = 3 Pi/8`. Every infinity gives `0`, and an imaginary argument maps to `-I ArcCoth[y]`.
- The branch cuts are the imaginary-axis segment `(-I, I)`, where `1/z` lies on `ArcTan`'s cuts. `N[ArcCot[I/2]]` is `-1.5708 - 0.549306 I`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
