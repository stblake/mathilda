### Worked examples

```mathematica
In[1]:= FlatTopWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the window goes negative away from the centre, which is what flattens its main lobe *)
```

```mathematica
In[1]:= FlatTopWindow[1/4]  (* the exact rational at the quarter point *)
```

```mathematica
In[1]:= FlatTopWindow[1/2]  (* the exact end value is slightly negative *)
```

```mathematica
In[1]:= FlatTopWindow[N[1/4, 25]]  (* a 25-digit argument *)
```

```mathematica
In[1]:= WindowSequence[FlatTopWindow, 7]  (* seven samples *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[FlatTopWindow, 9] - WindowSequence["FlatTop", 9]]]  (* the scipy flattop writes the constant term as 0.21557895, a 3e-9 difference *)
```

```mathematica
In[1]:= With[{w = WindowSequence[FlatTopWindow, 256]}, {256 Total[w^2]/Total[w]^2, Total[w]/256}]  (* a wide main lobe: about 3.8 bins of noise bandwidth and a coherent gain near 0.215 *)
```

```mathematica
In[1]:= x = Sin[2 Pi 10.5 Range[0, 255]/256];  (* a tone halfway between two DFT bins *)
```

```mathematica
In[1]:= Max[Abs[Fourier[x WindowSequence[FlatTopWindow, 256, "Periodic"], FourierParameters -> {1, -1}]]]/(128 0.2155789)  (* the flat top recovers the tone's amplitude to within a fraction of a percent *)
```

### Notes

- `FlatTopWindow[x]` is the five-term cosine sum `(215578947 + 416631580 Cos[2 Pi x] + 277263158 Cos[4 Pi x] + 83578947 Cos[6 Pi x] + 6947368 Cos[8 Pi x])/10^9` on `|x| <= 1/2`, `0` outside.
- A flat-top window trades frequency resolution for amplitude accuracy: a tone between bins loses almost none of its peak height (scalloping loss near zero). Use it to read amplitudes off a spectrum.
- MATLAB `flattopwin` and `scipy.signal.windows.flattop` (and `WindowSequence["FlatTop", n]`) use the same coefficients except the first, which they give as 0.21557895; the head's 0.215578947 makes the two differ by about `3*^-9`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.
