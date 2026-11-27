### Worked examples

```mathematica
In[1]:= {DirectedInfinity[1], DirectedInfinity[-1], DirectedInfinity[2 I], DirectedInfinity[], DirectedInfinity[0]}  (* the canonical infinities *)
```

```mathematica
In[1]:= DirectedInfinity[1 + I]  (* a complex direction is normalised to a unit number *)
```

```mathematica
In[1]:= {FullForm[Infinity], FullForm[-I Infinity]}  (* the infinities are DirectedInfinity internally *)
```

```mathematica
In[1]:= DirectedInfinity[Sqrt[2] - Pi]  (* the sign of a numeric constant is certified *)
```

```mathematica
In[1]:= {Abs[DirectedInfinity[1 + I]], Sign[DirectedInfinity[1 + I]], Arg[DirectedInfinity[-1 + I]]}  (* heads that read the direction *)
```

```mathematica
In[1]:= DirectedInfinity[3 + 4 I] DirectedInfinity[I]  (* directions multiply *)
```

```mathematica
In[1]:= 1/DirectedInfinity[3 + 4 I]  (* the reciprocal of any infinity is 0 *)
```

### Notes

- `DirectedInfinity[z]` is the infinite quantity in the direction of `z`. A numeric direction is replaced by its unit `Sign[z]`, so the canonical forms are `Infinity`, `-Infinity`, `ComplexInfinity` and `u Infinity` for a unit complex `u`.
- `DirectedInfinity[]` and `DirectedInfinity[0]` are `ComplexInfinity`, and `DirectedInfinity[Indeterminate]` is `Indeterminate`. A symbolic direction is kept.
- `Abs`, `Sign`, `Arg`, `Re`, `Im` and `Conjugate` act on the direction. Products multiply directions, and a reciprocal infinity is `0`.
- Attributes: `Protected`.
