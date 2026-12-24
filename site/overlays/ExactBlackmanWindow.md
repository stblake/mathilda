### Worked examples

```mathematica
In[1]:= ExactBlackmanWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* unlike BlackmanWindow, the ends do not reach zero: they stay at 8/1163 *)
```

```mathematica
In[1]:= ExactBlackmanWindow[1/4]  (* an exact argument gives the exact rational 1627/4652 *)
```

```mathematica
In[1]:= ExactBlackmanWindow[1/8]  (* radicals at the eighth points *)
```

```mathematica
In[1]:= ExactBlackmanWindow[N[1/2, 25]]  (* an arbitrary-precision argument is evaluated exactly and rounded once *)
```

```mathematica
In[1]:= WindowSequence[ExactBlackmanWindow, 7]  (* seven symmetric samples *)
```

```mathematica
In[1]:= ExactBlackmanWindow[{1/4, 1/2}] - BlackmanWindow[{1/4, 1/2}]  (* the exact difference from the rounded Blackman coefficients at the quarter point and the end *)
```

```mathematica
In[1]:= With[{w = WindowSequence[ExactBlackmanWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* noise bandwidth about 1.70 bins, slightly narrower than the rounded Blackman *)
```

```mathematica
In[1]:= CompileDiagnostics[{{v, _Real, 1}}, ExactBlackmanWindow[v]]  (* the array form compiles *)
```

### Notes

- `ExactBlackmanWindow[x]` is `(3969 + 4620 Cos[2 Pi x] + 715 Cos[4 Pi x])/9304` on `|x| <= 1/2`, `0` outside: Blackman's coefficients 7938/18608, 9240/18608, 1430/18608 before rounding to 0.42/0.5/0.08.
- The exact coefficients place zeros on the third and fourth sidelobes (Harris 1978). The window does not vanish at its ends, unlike `BlackmanWindow`.
- No scipy shortcut exists; `scipy.signal.windows.general_cosine(n, [7938, 9240, 1430]/18608)` gives the same samples, and so does `WindowSequence[{"GeneralCosine", {3969, 4620, 715}/9304}, n]`.
- Machine scalar, packed list, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals and radicals.
