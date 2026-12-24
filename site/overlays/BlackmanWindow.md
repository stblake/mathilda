### Worked examples

```mathematica
In[1]:= BlackmanWindow[{-0.25, -0.125, 0., 0.125, 0.25}]  (* the inner half of the window, from 0.34 at the quarter points up to 1 *)
```

```mathematica
In[1]:= BlackmanWindow[1/4]  (* an exact argument gives 17/50 *)
```

```mathematica
In[1]:= BlackmanWindow[1/2]  (* exact arithmetic puts the end exactly at 0, since 21/50 - 1/2 + 2/25 = 0 *)
```

```mathematica
In[1]:= BlackmanWindow[0.5]  (* in machine arithmetic the end is a roundoff residue of the three coefficients, as in scipy's blackman *)
```

```mathematica
In[1]:= BlackmanWindow[NDArray[{0., 0.1, 0.2, 0.3}]]  (* a visible NDArray stays an NDArray *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[BlackmanWindow, 64] - WindowSequence["Blackman", 64]]]  (* the head and the scipy name use the same coefficients *)
```

```mathematica
In[1]:= With[{w = WindowSequence[BlackmanWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.73 bins of noise bandwidth *)
```

```mathematica
In[1]:= NIntegrate[BlackmanWindow[x], {x, -1/2, 1/2}]  (* the area of a cosine-sum window is its constant term, 21/50 *)
```

### Notes

- `BlackmanWindow[x]` is `21/50 + 1/2 Cos[2 Pi x] + 2/25 Cos[4 Pi x]` (0.42, 0.5, 0.08) on `|x| <= 1/2`, `0` outside.
- These are the conventional Blackman coefficients of `scipy.signal.windows.blackman` and MATLAB `blackman`; `WindowSequence[BlackmanWindow, n]` and `WindowSequence["Blackman", n]` agree to roundoff. `ExactBlackmanWindow` uses the unrounded coefficients that null the third and fourth sidelobes.
- At `x = ±1/2` the three coefficients cancel. Exact arguments give exactly `0`; a machine argument leaves about `-1.4*^-17`, the same value scipy returns.
- One C helper serves machine scalars, packed lists, `NDArray` and `Compile[]`. Exact and arbitrary-precision arguments give the closed form; complex and symbolic arguments stay unevaluated.
