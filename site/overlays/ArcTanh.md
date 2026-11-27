### Worked examples

```mathematica
In[1]:= {ArcTanh[0], ArcTanh[1], ArcTanh[-1], ArcTanh[I], ArcTanh[Infinity]}  (* poles at +-1 and the limit at Infinity *)
```

```mathematica
In[1]:= N[ArcTanh[1/2], 30]  (* the value Log[3]/2 to 30 digits *)
```

```mathematica
In[1]:= ArcTanh[Range[-0.75, 0.75, 0.25]]  (* a packed machine-real list inside the real domain *)
```

```mathematica
In[1]:= ArcTanh[{2., -2.}]  (* off (-1, 1) the value is complex: below the cut for x > 1, above it for x < -1 *)
```

```mathematica
In[1]:= N[ArcTanh[2], 20]  (* the exact argument gives the same side *)
```

```mathematica
In[1]:= ArcTanh[0.5 + 1. I]  (* a complex argument *)
```

```mathematica
In[1]:= Series[ArcTanh[x], {x, 0, 7}]  (* the odd power series *)
```

```mathematica
In[1]:= TrigToExp[ArcTanh[x]]  (* the logarithmic form *)
```

### Notes

- `ArcTanh[z] = (Log[1 + z] - Log[1 - z])/2` is real on `(-1, 1)`. The branch cuts are the real rays `|x| > 1`. For `x > 1` the value lies below the cut (`-I Pi/2`), and for `x < -1` above it (`+I Pi/2`), so the function stays odd. The machine, `N` and MPFR paths agree on this.
- Exact values: `ArcTanh[0] = 0`, `ArcTanh[+-1] = +-Infinity` (poles), `ArcTanh[Infinity] = -I Pi/2`, and `ArcTanh[I y]` gives `I ArcTan[y]` (`ArcTanh[I] = I Pi/4`). `ArcTanh[ComplexInfinity]` is left unevaluated, because the limit depends on the direction.
- `ArcTanh[1.]` is `Infinity`, the same answer as the exact call, so a list containing `+-1.` cannot stay packed.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
