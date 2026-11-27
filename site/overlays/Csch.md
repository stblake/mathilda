### Worked examples

```mathematica
In[1]:= {Csch[0], Csch[Infinity], Csch[I Pi/2], Csch[Log[2]], Csch[ArcSinh[x]]}  (* special values and folds *)
```

```mathematica
In[1]:= N[Csch[1], 30]  (* 30 digits *)
```

```mathematica
In[1]:= Csch[Range[0.5, 2., 0.5]]  (* a packed machine-real list *)
```

```mathematica
In[1]:= N[Csch[1 + I], 25]  (* a complex argument at 25 digits *)
```

```mathematica
In[1]:= Csch[-800.]  (* a tiny result keeps its sign and magnitude *)
```

```mathematica
In[1]:= D[Csch[x], x]  (* the derivative *)
```

```mathematica
In[1]:= Series[Csch[x], {x, 0, 5}]  (* the Laurent expansion at the pole *)
```

### Notes

- `Csch[z] = 1/Sinh[z]` is odd, with poles at `z = k I Pi`. `Csch[0]` and `Csch[0.]` are `ComplexInfinity`, and `Csch[+-Infinity] = 0`.
- Automatic rewrites: `Csch[I y] = -I Csc[y]`, the `I Pi` quarter-period shifts, `Csch[Log[a]] = 2 a/(a^2 - 1)`, and `Csch[ArcSinh[x]] = 1/x`.
- A tiny machine result keeps its sign and magnitude through promotion (`Csch[-800.]` is `-7.33575*10^-348`).
- Scalar, packed list, `NDArray` and `Compile[]` agree.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
