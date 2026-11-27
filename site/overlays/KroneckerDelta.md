### Worked examples

```mathematica
In[1]:= KroneckerDelta[3]  (* the one-argument form compares with 0 *)
```

```mathematica
In[1]:= KroneckerDelta[x, x]  (* identical arguments are equal even when symbolic *)
```

```mathematica
In[1]:= KroneckerDelta[1, 2, x]  (* one provably unequal pair settles the result *)
```

```mathematica
In[1]:= KroneckerDelta[1/2, 0.5]  (* numbers compare by value, as with Equal *)
```

```mathematica
In[1]:= KroneckerDelta[y, x]  (* an undecided pair stays unevaluated, sorted because the head is Orderless *)
```

```mathematica
In[1]:= Table[KroneckerDelta[i, j], {i, 3}, {j, 3}]  (* the identity matrix *)
```

```mathematica
In[1]:= Sum[KroneckerDelta[i, 3] i^2, {i, 1, 5}]  (* picking out one term of a sum *)
```

### Notes

- `KroneckerDelta[n1, n2, ...]` is 1 when every argument is equal and 0 when any two are unequal. `KroneckerDelta[]` is 1.
- A pair is decided only when the arguments are identical or both are numeric quantities. Non-identical symbolic arguments are never guessed to be unequal.
- The head is not `Listable`, so `KroneckerDelta[{1, 2}, 1]` stays unevaluated. Attributes: `NumericFunction`, `Orderless`, `Protected`.
- It does not lower in `Compile[]`.
