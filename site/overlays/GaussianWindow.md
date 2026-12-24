### Worked examples

```mathematica
In[1]:= GaussianWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the default width s = 3/10 leaves the ends near 0.25 *)
```

```mathematica
In[1]:= GaussianWindow[1/4]  (* an exact argument gives an exact exponential *)
```

```mathematica
In[1]:= GaussianWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 0.15]  (* a narrower Gaussian, nearly zero at the ends *)
```

```mathematica
In[1]:= GaussianWindow[1/4, 1/5]  (* exact argument and exact width *)
```

```mathematica
In[1]:= GaussianWindow[N[1/4, 20], 1/5]  (* an arbitrary-precision argument *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[{GaussianWindow, 0.25}, 9] - WindowSequence[{"Gaussian", 2}, 9]]]  (* the width is in window lengths: s (n - 1) samples is the std of scipy's gaussian *)
```

```mathematica
In[1]:= With[{w = WindowSequence[GaussianWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.13 bins of noise bandwidth at the default width *)
```

```mathematica
In[1]:= GaussianWindow[Range[-0.5, 0.5, 0.125], 0.15]  (* a packed list with a machine width *)
```

### Notes

- `GaussianWindow[x, s]` is `Exp[-x^2/(2 s^2)]` on `|x| <= 1/2`, `0` outside, with default `s = 3/10`. `s` must be positive; otherwise the call stays unevaluated.
- `s` is measured in window lengths. `scipy.signal.windows.gaussian(n, std)` measures `std` in samples, so `WindowSequence[{GaussianWindow, s}, n]` equals `gaussian(n, s (n - 1))`, or `WindowSequence[{"Gaussian", s (n - 1)}, n]`.
- The window is truncated at `|x| = 1/2`, so it is not exactly zero at the ends.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact exponentials.
