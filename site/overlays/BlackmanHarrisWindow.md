### Worked examples

```mathematica
In[1]:= BlackmanHarrisWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the ends are 6/100000, a tiny pedestal *)
```

```mathematica
In[1]:= BlackmanHarrisWindow[1/4]  (* an exact rational at the quarter point *)
```

```mathematica
In[1]:= BlackmanHarrisWindow[1/2]  (* the end value is exactly 3/50000 *)
```

```mathematica
In[1]:= BlackmanHarrisWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list of nine points *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[BlackmanHarrisWindow, 128] - WindowSequence["BlackmanHarris", 128]]]  (* the head and scipy's blackmanharris agree to roundoff *)
```

```mathematica
In[1]:= With[{w = WindowSequence[BlackmanHarrisWindow, 256]}, {256 Total[w^2]/Total[w]^2, Total[w]/256}]  (* about 2 bins of noise bandwidth and a coherent gain near 0.359 *)
```

```mathematica
In[1]:= BlackmanHarrisWindow[NDArray[{-0.4, 0.}]]  (* a visible NDArray stays an NDArray *)
```

```mathematica
In[1]:= BlackmanHarrisWindow[N[1/3, 20]]  (* a 20-digit argument gives a 20-digit answer *)
```

### Notes

- `BlackmanHarrisWindow[x]` is the four-term cosine sum `(35875 + 48829 Cos[2 Pi x] + 14128 Cos[4 Pi x] + 1168 Cos[6 Pi x])/100000` on `|x| <= 1/2`, `0` outside: Harris's minimum four-term window, with sidelobes near -92 dB.
- Sampled, it is `scipy.signal.windows.blackmanharris` and MATLAB `blackmanharris`, equal to `WindowSequence["BlackmanHarris", n]`.
- Scalar machine, packed, `NDArray` and `Compile[]` evaluation share one helper. Exact arguments give exact results.
