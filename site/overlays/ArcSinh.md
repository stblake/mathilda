### Worked examples

```mathematica
In[1]:= {ArcSinh[0], ArcSinh[I], ArcSinh[I/2], ArcSinh[Infinity]}  (* exact values; an imaginary argument goes through ArcSin *)
```

```mathematica
In[1]:= N[ArcSinh[1], 30]  (* the value Log[1 + Sqrt[2]] to 30 digits *)
```

```mathematica
In[1]:= ArcSinh[Range[-2., 2., 1.]]  (* a packed machine-real list stays real and packed *)
```

```mathematica
In[1]:= ArcSinh[1.5 + 2. I]  (* a complex machine argument *)
```

```mathematica
In[1]:= N[{ArcSinh[2 I], ArcSinh[-2 I]}]  (* on the imaginary-axis cut the function stays odd *)
```

```mathematica
In[1]:= {D[ArcSinh[x], x], Sinh[ArcSinh[x]], ArcSinh[Sinh[x]]}  (* the derivative; only the forward-of-inverse composition folds *)
```

```mathematica
In[1]:= Integrate[ArcSinh[x], x]  (* an elementary antiderivative *)
```

### Notes

- `ArcSinh[z]` is the principal inverse hyperbolic sine, `Log[z + Sqrt[z^2 + 1]]`. It is real on the whole real line. The branch cuts are the imaginary-axis rays `|Im z| > 1`, and the function stays odd on them (`N[ArcSinh[2 I]]` is `1.31696 + 1.5708 I`).
- Exact values: `ArcSinh[0] = 0`, `ArcSinh[Infinity] = Infinity`, `ArcSinh[ComplexInfinity] = ComplexInfinity`, and an imaginary argument maps to `I ArcSin[y]`, so `ArcSinh[I/2]` is `I Pi/6`. Real arguments other than `0` stay symbolic.
- `Sinh[ArcSinh[x]]` folds to `x`. `ArcSinh[Sinh[x]]` does not, since that holds only for `|Im x| < Pi/2`.
- Scalar, packed list, `NDArray` and `Compile[]` share one machine helper, so the surfaces agree. A real packed list stays real and packed.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
