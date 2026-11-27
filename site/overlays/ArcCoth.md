### Worked examples

```mathematica
In[1]:= {ArcCoth[0], ArcCoth[1], ArcCoth[Infinity], ArcCoth[I]}  (* special values *)
```

```mathematica
In[1]:= N[ArcCoth[2], 30]  (* equals ArcTanh[1/2] *)
```

```mathematica
In[1]:= ArcCoth[{-3., -0.5, 0.5, 2., 10.}]  (* real for |x| > 1, complex inside (-1, 1) *)
```

```mathematica
In[1]:= ArcCoth[1. + 1. I]  (* a complex argument *)
```

```mathematica
In[1]:= ArcCoth[N[1/2, 25]]  (* arbitrary precision on the cut *)
```

```mathematica
In[1]:= D[ArcCoth[x], x]  (* the same derivative as ArcTanh *)
```

```mathematica
In[1]:= Limit[ArcCoth[x], x -> Infinity]  (* decays to 0 *)
```

### Notes

- `ArcCoth[z]` is `ArcTanh[1/z]`. It is real for real `|x| > 1`. Inside `(-1, 1)` it is complex, with imaginary part `-Pi/2` for `0 < x < 1` and `+Pi/2` for `-1 < x < 0`. Exact, machine and MPFR evaluation agree on the side.
- Exact values: `ArcCoth[0] = I Pi/2`, `ArcCoth[+-1] = +-Infinity`, `0` at every infinity, and `ArcCoth[I y] = -I ArcCot[y]` (`ArcCoth[I] = -I Pi/4`). `ArcCoth[2]` stays symbolic.
- Its derivative, `1/(1 - x^2)`, is the same as `ArcTanh`'s. On the real line, away from `0` and `+-1`, the two differ by the constant `+-I Pi/2` (`ArcCoth[0.5] - ArcTanh[0.5]` is `-1.5708 I`).
- At arbitrary precision, a real argument is evaluated without forming `1/x`, so accuracy is kept next to `x = +-1`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
