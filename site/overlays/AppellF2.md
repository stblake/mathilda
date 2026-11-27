### Worked examples

```mathematica
In[1]:= AppellF2[a, b1, b2, c1, c2, 0, y]  (* with x = 0 the function is a Gauss 2F1 in y *)
```

```mathematica
In[1]:= AppellF2[1, 2, 3, 4, 5, 0.2, 0.3]  (* a machine value *)
```

```mathematica
In[1]:= N[AppellF2[1, 1/2, 1/3, 2, 3, 1/4, 1/5], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= AppellF2[1, 2, 3, 4, 5, {0.1, 0.2, 0.3}, 0.3]  (* a machine-real list *)
```

```mathematica
In[1]:= AppellF2[1, 2, 3, 4, 5, 0.2 + 0.1 I, 0.3]  (* a complex argument *)
```

### Notes

- `AppellF2[a, b1, b2, c1, c2, x, y]` = Σ (a)ₘ₊ₙ (b1)ₘ (b2)ₙ / ((c1)ₘ (c2)ₙ m! n!) xᵐ yⁿ, which converges for |x| + |y| < 1 and is continued analytically beyond that.
- `D[AppellF2[...], x] = a b1/c1 AppellF2[a+1, b1+1, b2, c1+1, c2, x, y]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine kernel is shared with the packed, `NDArray` and `Compile[]` paths.
