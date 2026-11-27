### Worked examples

```mathematica
In[1]:= CubeRoot[-27]  (* the real cube root of a negative perfect cube *)
```

```mathematica
In[1]:= CubeRoot[-2]  (* a negative non-cube keeps a real form *)
```

```mathematica
In[1]:= CubeRoot[x]  (* a symbolic argument becomes Surd[x, 3] *)
```

```mathematica
In[1]:= CubeRoot[{-8., -1., 0., 27., 1.*^300}]  (* a machine-real list through the shared cbrt kernel *)
```

```mathematica
In[1]:= N[CubeRoot[-2], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= CubeRoot[-8] == (-8)^(1/3)  (* unlike the principal power, the result is real *)
```

```mathematica
In[1]:= D[CubeRoot[x], x]  (* the derivative is written with Surd *)
```

### Notes

- `CubeRoot[x]` is the real cube root, the same as `Surd[x, 3]`. In contrast, `x^(1/3)` is the principal complex root for negative x.
- A non-real number (`CubeRoot[2 + I]`) emits `CubeRoot::preal` and stays unevaluated.
- Attributes: `Listable`, `NumericFunction`, `Protected`. Packed arrays, `NDArray` and `Compile[]` use the same `cbrt`-based kernel as the scalar path.
