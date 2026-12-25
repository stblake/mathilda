# LombScarglePeriodogram

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LombScarglePeriodogram[t, y, w]`**

gives the Lomb-Scargle periodogram of the samples y at the times t at the angular frequencies w (lombscargle, plomb). Normalization -\> "Power" | "Normalize" | "Amplitude"; Weights -\> list; FloatingMean -\> True fits an offset at every frequency.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A unit sine at angular frequency 0.9 sampled at irregular times

```mathematica
In[1]:= t = N[Table[k + 0.3 Sin[k^2], {k, 0, 99}]]; y = Sin[0.9 t];
```

A grid of trial angular frequencies

```mathematica
In[2]:= w = Range[0.1, 2.0, 0.1];
```

The periodogram peaks at the true frequency

```mathematica
In[3]:= w[[Ordering[LombScarglePeriodogram[t, y, w], -1]]]
Out[3]= {0.9}
```

The default "Power" normalisation: N/4 times the power of the sinusoidal fit

```mathematica
In[4]:= Round[Max[LombScarglePeriodogram[t, y, w]], 0.01]
Out[4]= 25.33
```

Normalised by the variance, a perfect fit is 1

```mathematica
In[5]:= Round[Max[LombScarglePeriodogram[t, y, w, Normalization -> "Normalize"]], 0.001]
Out[5]= 1.0
```

The complex amplitude of the fit; its magnitude is the sine's amplitude

```mathematica
In[6]:= Round[Abs[LombScarglePeriodogram[t, y, {0.9}, Normalization -> "Amplitude"]], 0.001]
Out[6]= {1.0}
```

An offset spoils the plain fit; FloatingMean fits it at every frequency

```mathematica
In[7]:= Round[{LombScarglePeriodogram[t, y + 2, {0.9}, Normalization -> "Normalize"], LombScarglePeriodogram[t, y + 2, {0.9}, Normalization -> "Normalize", FloatingMean -> True]}, 0.001]
Out[7]= {{0.106}, {1.0}}
```

Per-sample weights (normalised to sum 1)

```mathematica
In[8]:= Round[LombScarglePeriodogram[t, y, {0.9}, Weights -> Range[100.]], 0.01]
Out[8]= {24.75}
```

Regular samples of Cos[Pi t/2] have all their power at Pi/2

```mathematica
In[9]:= Chop[LombScarglePeriodogram[{0., 1., 2., 3.}, {1., 0., -1., 0.}, {Pi/2, Pi}]]
Out[9]= {1.0, 0}
```

## Implementation notes

**Algorithm.** `builtin_lomb_scargle_periodogram` is a port of the generalised periodogram of `scipy.signal.lombscargle` (1.17). After `options_extract` (`Normalization`, `Weights`, `FloatingMean`) it ingests `t`, `y` and the angular frequencies with `sig_buf_ingest`, normalises the weights to sum 1 (`LombScarglePeriodogram::wts` for negative weights or a zero sum), and forms the weighted mean `Y` and mean square `YY`. For each frequency it accumulates the weighted sums `CC`, `CS`, `C`, `S` of `Cos[w t]`, `Sin[w t]` (centred by `C`, `S` when `FloatingMean -> True`), sets the time offset `tau = ArcTan[CC - SS, 2 CS]/2`, and in a second pass over `w t - tau` accumulates `YC`, `YS` and the shifted `CC`, `SS` (floored at `2^-53`). The fit coefficients are `a = YC/CC`, `b = YS/SS`; the output is `N/4 2 (a YC + b YS)` (`"Power"`), the same power over the weighted variance (`"Normalize"`) or the complex amplitude `(a + I b) E^(I tau)` (`"Amplitude"`).

**Data structures.** Three borrowed or ingested machine buffers and one weight array; the result is one real (or interleaved complex) vector emitted by `sig_emit_vec` in the presentation of the frequency argument.

**Complexity / limits.** Two passes of `N` cosines and sines per frequency: `O(N M)` for `N` samples and `M` frequencies, with no FFT (the samples are irregular). Machine precision only. Compiled through the `A_NDFNV` rows `aaa` and `aaak`.

**Attributes:** `Protected`.

## References

- N. R. Lomb, *Least-squares frequency analysis of unequally spaced data*, Astrophys. Space Sci. **39** (1976) 447-462.
- J. D. Scargle, *Studies in astronomical time series analysis. II. Statistical aspects of spectral analysis of unevenly spaced data*, Astrophys. J. **263** (1982) 835-853.
- M. Zechmeister and M. Kürster, *The generalised Lomb-Scargle periodogram*, Astron. Astrophys. **496** (2009) 577-584.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/spectral2.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectral2.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral2.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral2.c)

## Notes & additional examples

### Notes

- This is the generalised Lomb-Scargle periodogram of `scipy.signal.lombscargle` (scipy 1.17, with `weights`, `floating_mean` and `normalize`) and MATLAB `plomb`. The frequencies `w` are **angular** (radians per unit of `t`); the times need not be sorted or evenly spaced.
- `Normalization -> "Power"` (default) is `N/4` times `2 (a YC + b YS)`, the power of the least-squares sinusoid; `"Normalize"` divides that power by the weighted variance, giving a value in `[0, 1]`; `"Amplitude"` gives the complex amplitude `(a + I b) E^(I tau)`.
- `Weights -> list` takes `N` nonnegative numbers with a positive sum (otherwise `LombScarglePeriodogram::wts`). `FloatingMean -> True` subtracts the weighted mean inside every fit, which is the right choice when the data have an unknown offset.
- Direct sums, `O(N M)` for `N` samples and `M` frequencies. Machine precision; plain, packed and `NDArray` inputs agree, and the head compiles in `Compile[]`.
- See also: `WelchSpectrum` (evenly sampled data), `MultitaperSpectrum`.
