### Worked examples

```mathematica
In[1]:= t = N[Table[k + 0.3 Sin[k^2], {k, 0, 99}]]; y = Sin[0.9 t];  (* a unit sine at angular frequency 0.9 sampled at irregular times *)
```

```mathematica
In[1]:= w = Range[0.1, 2.0, 0.1];  (* a grid of trial angular frequencies *)
```

```mathematica
In[1]:= w[[Ordering[LombScarglePeriodogram[t, y, w], -1]]]  (* the periodogram peaks at the true frequency *)
```

```mathematica
In[1]:= Round[Max[LombScarglePeriodogram[t, y, w]], 0.01]  (* the default "Power" normalisation: N/4 times the power of the sinusoidal fit *)
```

```mathematica
In[1]:= Round[Max[LombScarglePeriodogram[t, y, w, Normalization -> "Normalize"]], 0.001]  (* normalised by the variance, a perfect fit is 1 *)
```

```mathematica
In[1]:= Round[Abs[LombScarglePeriodogram[t, y, {0.9}, Normalization -> "Amplitude"]], 0.001]  (* the complex amplitude of the fit; its magnitude is the sine's amplitude *)
```

```mathematica
In[1]:= Round[{LombScarglePeriodogram[t, y + 2, {0.9}, Normalization -> "Normalize"], LombScarglePeriodogram[t, y + 2, {0.9}, Normalization -> "Normalize", FloatingMean -> True]}, 0.001]  (* an offset spoils the plain fit; FloatingMean fits it at every frequency *)
```

```mathematica
In[1]:= Round[LombScarglePeriodogram[t, y, {0.9}, Weights -> Range[100.]], 0.01]  (* per-sample weights (normalised to sum 1) *)
```

```mathematica
In[1]:= Chop[LombScarglePeriodogram[{0., 1., 2., 3.}, {1., 0., -1., 0.}, {Pi/2, Pi}]]  (* regular samples of Cos[Pi t/2] have all their power at Pi/2 *)
```

### Notes

- This is the generalised Lomb-Scargle periodogram of `scipy.signal.lombscargle` (scipy 1.17, with `weights`, `floating_mean` and `normalize`) and MATLAB `plomb`. The frequencies `w` are **angular** (radians per unit of `t`); the times need not be sorted or evenly spaced.
- `Normalization -> "Power"` (default) is `N/4` times `2 (a YC + b YS)`, the power of the least-squares sinusoid; `"Normalize"` divides that power by the weighted variance, giving a value in `[0, 1]`; `"Amplitude"` gives the complex amplitude `(a + I b) E^(I tau)`.
- `Weights -> list` takes `N` nonnegative numbers with a positive sum (otherwise `LombScarglePeriodogram::wts`). `FloatingMean -> True` subtracts the weighted mean inside every fit, which is the right choice when the data have an unknown offset.
- Direct sums, `O(N M)` for `N` samples and `M` frequencies. Machine precision; plain, packed and `NDArray` inputs agree, and the head compiles in `Compile[]`.
- See also: `WelchSpectrum` (evenly sampled data), `MultitaperSpectrum`.
