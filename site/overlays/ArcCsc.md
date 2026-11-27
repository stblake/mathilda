### Worked examples

```mathematica
In[1]:= {ArcCsc[1], ArcCsc[-1], ArcCsc[2], ArcCsc[Sqrt[2]], ArcCsc[0], ArcCsc[Infinity]}  (* exact values from the Csc table *)
```

```mathematica
In[1]:= ArcCsc[I]  (* an imaginary argument goes to ArcCsch *)
```

```mathematica
In[1]:= N[ArcCsc[3], 30]  (* equals ArcSin[1/3] *)
```

```mathematica
In[1]:= ArcCsc[{-2., 1., 2., 0.5, -0.5}]  (* real for |x| >= 1, complex inside (-1, 1) *)
```

```mathematica
In[1]:= N[ArcCsc[1 + I], 25]  (* a complex argument at 25 digits *)
```

```mathematica
In[1]:= D[ArcCsc[x], x]  (* the derivative *)
```

### Notes

- `ArcCsc[z]` is `ArcSin[1/z]`. It is odd and real for real `|x| >= 1`, with values in `[-Pi/2, Pi/2]`. Inside `(-1, 1)` it is complex, as `ArcSin` of a number outside `[-1, 1]` is.
- Exact values come from inverting the `Csc` table (`ArcCsc[2] = Pi/6`, `ArcCsc[Sqrt[2]] = Pi/4`). `ArcCsc[0]` is `ComplexInfinity`, every infinity gives `0`, and an imaginary argument maps to `-I ArcCsch[y]`.
- The machine, `N` and MPFR paths take the same side of the cut. `ArcCsc[0.5]` is `1.5708 - 1.31696 I`, the same as `ArcSin[2.]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
