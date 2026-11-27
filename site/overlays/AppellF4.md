### Worked examples

```mathematica
In[1]:= AppellF4[a, b, c1, c2, x, 0]  (* with y = 0 the function is a Gauss 2F1 in x *)
```

```mathematica
In[1]:= AppellF4[1, 2, 3, 4, 0.1, 0.2]  (* a machine value *)
```

```mathematica
In[1]:= N[AppellF4[1, 1/2, 2, 3, 1/8, 1/10], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= AppellF4[1, 2, 3, 4, {0.05, 0.1, 0.15}, 0.2]  (* a machine-real list *)
```

```mathematica
In[1]:= AppellF4[1, 2, 3, 4, 0.1 + 0.05 I, 0.2]  (* a complex argument *)
```

```mathematica
In[1]:= D[AppellF4[a, b, c1, c2, x, y], y]  (* the y-derivative raises a, b and c2 *)
```

### Notes

- `AppellF4[a, b, c1, c2, x, y]` = Σ (a)ₘ₊ₙ (b)ₘ₊ₙ / ((c1)ₘ (c2)ₙ m! n!) xᵐ yⁿ, which converges for √|x| + √|y| < 1 and is continued analytically beyond that.
- Exact calls other than x = 0 or y = 0 stay unevaluated. `N` evaluates them.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine kernel is shared with the packed, `NDArray` and `Compile[]` paths.
