### Worked examples

```mathematica
In[1]:= ConnesWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the squared parabola: 9/16 at the quarter points *)
```

```mathematica
In[1]:= ConnesWindow[1/8]  (* exact rationals *)
```

```mathematica
In[1]:= ConnesWindow[N[1/3, 20]]  (* an arbitrary-precision argument *)
```

```mathematica
In[1]:= ConnesWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[ConnesWindow, 33] - WindowSequence[WelchWindow, 33]^2]]  (* the square of the Welch window, sample for sample *)
```

```mathematica
In[1]:= With[{w = WindowSequence[ConnesWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.43 bins of noise bandwidth *)
```

```mathematica
In[1]:= NIntegrate[ConnesWindow[x], {x, -1/2, 1/2}]  (* the area is 8/15 *)
```

```mathematica
In[1]:= ConnesWindow[NDArray[{0.1, 0.4}]]  (* an NDArray stays an NDArray *)
```

### Notes

- `ConnesWindow[x]` is `(1 - 4 x^2)^2` on `|x| <= 1/2`, `0` outside: the square of `WelchWindow`, the apodization function of Connes used in Fourier-transform spectroscopy. Value and first derivative vanish at the ends.
- No scipy or MATLAB function exists for it; sample it with `WindowSequence[ConnesWindow, n]`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.
