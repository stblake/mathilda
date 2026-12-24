### Worked examples

```mathematica
In[1]:= AnalyticSignal[{1., 0., -1., 0.}]  (* the analytic signal of a sampled cosine is the complex exponential *)
```

```mathematica
In[1]:= AnalyticSignal[{1., 2., 3., 4.}]  (* the same values as scipy.signal.hilbert *)
```

```mathematica
In[1]:= c = N[Cos[2 Pi 2 Range[0, 15]/16]];  (* two periods of a cosine in 16 samples *)
```

```mathematica
In[1]:= Round[Take[Im[AnalyticSignal[c]], 5], 0.0001]  (* the imaginary part is the discrete Hilbert transform: cosine becomes sine *)
```

```mathematica
In[1]:= Round[MinMax[Abs[AnalyticSignal[c]]], 0.0001]  (* the envelope of a pure tone is flat *)
```

```mathematica
In[1]:= env = N[1 + 0.5 Cos[2 Pi Range[0, 63]/64]]; Max[Abs[Abs[AnalyticSignal[env N[Cos[2 Pi 8 Range[0, 63]/64]]]] - env]] < 10^-12  (* the envelope recovers an amplitude modulation exactly *)
```

```mathematica
In[1]:= Round[Take[PhaseUnwrap[Arg[AnalyticSignal[c]]], 6], 0.0001]  (* the unwrapped instantaneous phase grows by 2 Pi 2/16 per sample *)
```

```mathematica
In[1]:= Length[AnalyticSignal[{1., 0., -1., 0.}, 8]]  (* a second argument sets the transform length, zero-padding or truncating *)
```

```mathematica
In[1]:= AnalyticSignal[NDArray[{1., 0., -1., 0.}]]  (* an NDArray in gives a complex NDArray out *)
```

### Notes

- `AnalyticSignal[x]` is `x + I H[x]`, where `H` is the discrete Hilbert transform. This is
  `scipy.signal.hilbert` and MATLAB's `hilbert`, which despite their names return the analytic
  signal. It is formed from the one-sided spectrum: DC (and Nyquist for an even length) keep
  weight 1, positive frequencies are doubled, negative ones zeroed.
- `Abs[AnalyticSignal[x]]` is the envelope and `PhaseUnwrap[Arg[…]]` the instantaneous phase.
  The transform treats the signal as periodic, so the ends of a non-periodic signal show edge
  effects.
- The result is complex by type. The input must be real: a complex signal gives `::real` and
  stays unevaluated. A matrix is time x channels. Machine precision.
- Surfaces: plain, packed and `NDArray` input; `AnalyticSignal[v]` and `[v, n]` compile, to
  a complex array.
