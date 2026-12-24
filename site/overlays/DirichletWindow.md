### Worked examples

```mathematica
In[1]:= DirichletWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* 1 throughout the support, ends included *)
```

```mathematica
In[1]:= DirichletWindow[0.7]  (* 0 outside *)
```

```mathematica
In[1]:= DirichletWindow[-1/2]  (* the closed support includes both ends exactly *)
```

```mathematica
In[1]:= DirichletWindow[Range[-1., 1., 0.25]]  (* a packed list straddling the support *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[DirichletWindow, 16] - WindowSequence["Boxcar", 16]]]  (* sampled, it is the boxcar *)
```

```mathematica
In[1]:= Round[Abs[Fourier[WindowSequence[DirichletWindow, 64, "Periodic"] Sin[2 Pi 5.5 Range[0, 63]/64]]][[4 ;; 9]], 0.01]  (* a tone between bins leaks into its neighbours: the rectangular window's -13 dB sidelobes *)
```

```mathematica
In[1]:= With[{w = WindowSequence[DirichletWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* the narrowest possible noise bandwidth, 1 bin *)
```

```mathematica
In[1]:= DirichletWindow[NDArray[{0.2, 0.6}]]  (* an NDArray stays an NDArray *)
```

### Notes

- `DirichletWindow[x]` is `1` on `|x| <= 1/2` and `0` outside: the rectangular (boxcar, uniform) window. Its transform is the Dirichlet kernel, which gives the name.
- `WindowSequence[DirichletWindow, n]` equals `scipy.signal.windows.boxcar(n)`, MATLAB `rectwin(n)` and `WindowSequence["Boxcar", n]`. Multiplying by it does nothing: it is the window every unwindowed DFT already uses.
- Highest sidelobe -13 dB, falling at 6 dB per octave; noise bandwidth exactly 1 bin.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact `0` or `1`.
