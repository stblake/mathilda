### Worked examples

```mathematica
In[1]:= AppellF3[a1, a2, b1, b2, c, x, 0]  (* with y = 0 only the x part survives *)
```

```mathematica
In[1]:= AppellF3[1, 2, 3, 4, 5, 0.2, 0.3]  (* a machine value *)
```

```mathematica
In[1]:= N[AppellF3[1, 1/2, 1/3, 2, 3, 1/4, 1/5], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= AppellF3[1, 2, 3, 4, 5, {0.1, 0.2, 0.3}, 0.3]  (* a machine-real list *)
```

```mathematica
In[1]:= AppellF3[1, 2, 3, 4, 5, 0.2 + 0.1 I, 0.3]  (* a complex argument *)
```

### Notes

- `AppellF3[a1, a2, b1, b2, c, x, y]` = Σ (a1)ₘ (a2)ₙ (b1)ₘ (b2)ₙ / ((c)ₘ₊ₙ m! n!) xᵐ yⁿ, which converges for |x|, |y| < 1 and is continued analytically beyond that.
- `D[AppellF3[...], x] = a1 b1/c AppellF3[a1+1, a2, b1+1, b2, c+1, x, y]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine kernel is shared with the packed, `NDArray` and `Compile[]` paths.
