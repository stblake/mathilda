### Worked examples

```mathematica
In[1]:= {ArcSech[1], ArcSech[0], ArcSech[-1], ArcSech[2], ArcSech[-2], ArcSech[Infinity]}  (* exact values through ArcCosh[1/z] *)
```

```mathematica
In[1]:= N[ArcSech[1/2], 30]  (* equals ArcCosh[2] *)
```

```mathematica
In[1]:= ArcSech[{0.25, 0.5, 1., 2., -0.5}]  (* real only on (0, 1] *)
```

```mathematica
In[1]:= ArcSech[0.5 + 0.5 I]  (* a complex argument *)
```

```mathematica
In[1]:= N[ArcSech[3 - I], 25]  (* a complex argument at 25 digits *)
```

```mathematica
In[1]:= D[ArcSech[x], x]  (* the derivative *)
```

```mathematica
In[1]:= TrigToExp[ArcSech[x]]  (* the logarithmic form *)
```

### Notes

- `ArcSech[z]` is `ArcCosh[1/z]`. It is real only on `(0, 1]`, purely imaginary on `(1, Infinity)` (`ArcSech[2.]` is `1.0472 I`), and has imaginary part `Pi` on `(-Infinity, 0)`.
- Exact values: `ArcSech[1] = 0`, `ArcSech[0] = Infinity`, `I Pi/2` at every infinity, and an exact rational whose `ArcCosh[1/z]` has a closed form (`ArcSech[2] = I Pi/3`, `ArcSech[-2] = 2 I Pi/3`, `ArcSech[-1] = I Pi`).
- `ArcSech[1/2]` stays symbolic, because `ArcCosh[2]` has no closed form.
- A machine real takes `1/x` as a real number, so a negative argument lands on the same side of the cut as `ArcCosh[1/x]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
