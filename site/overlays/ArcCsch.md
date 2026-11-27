### Worked examples

```mathematica
In[1]:= {ArcCsch[0], ArcCsch[Infinity], ArcCsch[I], ArcCsch[2 I], ArcCsch[-x]}  (* exact values and the odd fold *)
```

```mathematica
In[1]:= N[ArcCsch[1], 30]  (* equals ArcSinh[1] *)
```

```mathematica
In[1]:= ArcCsch[Range[0.5, 2.5, 0.5]]  (* a packed machine-real list stays real and packed *)
```

```mathematica
In[1]:= ArcCsch[1. + 1. I]  (* a complex argument *)
```

```mathematica
In[1]:= D[ArcCsch[x], x]  (* the derivative *)
```

```mathematica
In[1]:= TrigToExp[ArcCsch[x]]  (* the logarithmic form *)
```

### Notes

- `ArcCsch[z]` is `ArcSinh[1/z]`. It is real on the whole real line except at `0`, odd, and decays like `1/x`.
- Exact values: `ArcCsch[0] = ComplexInfinity`, `0` at every infinity, and an imaginary argument gives `-I ArcCsc[y]` (`ArcCsch[I] = -I Pi/2`, `ArcCsch[2 I] = -I Pi/6`). `ArcCsch[1]` stays symbolic. Its value is `ArcSinh[1] = Log[1 + Sqrt[2]]`.
- A real packed list stays real and packed. The scalar, packed and `Compile[]` paths share one machine helper.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
