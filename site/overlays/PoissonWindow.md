### Worked examples

```mathematica
In[1]:= PoissonWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* a two-sided exponential; with the default a = 3 the ends are E^-3 *)
```

```mathematica
In[1]:= PoissonWindow[1/4]  (* exact: E^(-3/2) *)
```

```mathematica
In[1]:= PoissonWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 1]  (* a smaller a decays more slowly *)
```

```mathematica
In[1]:= PoissonWindow[1/2, 2]  (* exact parameter, exact answer *)
```

```mathematica
In[1]:= PoissonWindow[Range[-0.5, 0.5, 0.125], 0]  (* the parameter 0 gives the rectangular window *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[{PoissonWindow, 2}, 9] - WindowSequence[{"Exponential", 2}, 9]]]  (* the scipy exponential window with tau = (n - 1)/(2 a) samples is the same window *)
```

```mathematica
In[1]:= With[{w = WindowSequence[PoissonWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.66 bins of noise bandwidth *)
```

```mathematica
In[1]:= PoissonWindow[NDArray[{0.1, 0.4}], 3.]  (* an NDArray with a machine parameter *)
```

### Notes

- `PoissonWindow[x, a]` is `Exp[-2 a Abs[x]]` on `|x| <= 1/2`, `0` outside, with default `a = 3`; any real `a` is accepted. The end value is `Exp[-a]`.
- `scipy.signal.windows.exponential(n, tau=t)` measures the decay in samples. `WindowSequence[{PoissonWindow, a}, n]` equals `exponential(n, tau=(n - 1)/(2 a))`, or `WindowSequence[{"Exponential", (n - 1)/(2 a)}, n]`.
- The jump from `Exp[-a]` to `0` at the ends makes the sidelobes fall only at 6 dB per octave; `HannPoissonWindow` multiplies by a Hann window to remove it.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact exponentials.
