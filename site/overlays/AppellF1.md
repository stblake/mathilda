### Worked examples

```mathematica
In[1]:= AppellF1[a, b1, b2, c, x, 0]  (* with y = 0 the function is a Gauss 2F1 *)
```

```mathematica
In[1]:= AppellF1[a, b1, b2, c, x, x]  (* on the diagonal x = y the two b parameters merge *)
```

```mathematica
In[1]:= AppellF1[-2, b1, b2, c, x, y]  (* a negative integer a gives a polynomial *)
```

```mathematica
In[1]:= N[AppellF1[1, 1/2, 1/3, 2, 1/4, 1/5], 30]  (* arbitrary precision in ball arithmetic *)
```

```mathematica
In[1]:= AppellF1[1, 2, 3, 4, {0.1, 0.2, 0.3}, 0.5]  (* a machine-real list threads through the packed kernel *)
```

```mathematica
In[1]:= AppellF1[1, 2, 3, 4, 0.3 + 0.2 I, 0.5]  (* a complex argument *)
```

```mathematica
In[1]:= AppellF1[1, 2, 3, 4, 2.5, 0.5]  (* beyond the cut at x = 1 the continuation is taken from below *)
```

```mathematica
In[1]:= D[AppellF1[a, b1, b2, c, x, y], x]  (* the derivative raises a, b1 and c by one *)
```

### Notes

- `AppellF1[a, b1, b2, c, x, y]` = Σ (a)ₘ₊ₙ (b1)ₘ (b2)ₙ / ((c)ₘ₊ₙ m! n!) xᵐ yⁿ, continued analytically from |x|, |y| < 1.
- Exact reductions to `Hypergeometric2F1` occur for x = 0, y = 0, x = y, a = c and c = b1 + b2. Other exact calls stay unevaluated.
- Machine values use one double-complex kernel shared by the scalar, packed, `NDArray` and `Compile[]` paths. It switches to arb at 53 bits whenever the double sum would cancel.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `AppellF2`, `AppellF3`, `AppellF4`, `Hypergeometric2F1`.
