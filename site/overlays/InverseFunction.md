### Worked examples

```mathematica
In[1]:= InverseFunction[Sin]  (* the inverse is kept symbolic *)
```

```mathematica
In[1]:= InverseFunction[f][y]  (* applying it also stays symbolic *)
```

```mathematica
In[1]:= InverseFunction[InverseFunction[f]]  (* a double inverse cancels *)
```

```mathematica
In[1]:= InverseFunction[Identity]  (* the identity function is its own inverse *)
```

```mathematica
In[1]:= InverseFunction[f @* g]  (* the inverse of a composition reverses the order *)
```

```mathematica
In[1]:= InverseFunction[f] @* f  (* a function composed with its inverse cancels *)
```

```mathematica
In[1]:= N[InverseFunction[f][2]]  (* the NHoldAll attribute keeps the function argument away from N *)
```

### Notes

- `InverseFunction[f]` is an inert representation of the inverse. Only the structural identities evaluate: `InverseFunction[Identity]`, a double inverse, and the reversal over `Composition`.
- Named inverses are not substituted. `InverseFunction[Sin]` stays as written rather than becoming `ArcSin`, and `InverseFunction[Exp][2]` stays unevaluated rather than becoming `Log[2]`.
- `D` leaves `InverseFunction[f]'[x]` as `Derivative[1][InverseFunction[f]][x]`. The inverse-function rule `1/f'[InverseFunction[f][x]]` is not applied.
- Attributes: `NHoldAll`, `Protected`.
