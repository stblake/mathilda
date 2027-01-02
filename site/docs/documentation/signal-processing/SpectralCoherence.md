# SpectralCoherence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SpectralCoherence[x, y, opts]`**

gives {f, C}, the magnitude-squared coherence |Pxy|^2/(Pxx Pyy) of x and y from Welch estimates (coherence, mscohere).

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A tone at 0.125 plus an unrelated component

```mathematica
In[1]:= x = N[Table[Sin[2 Pi 0.125 k] + Sin[2 Pi 0.31 k + k^2/50.], {k, 0, 1023}]];
```

The same tone, delayed, plus a different unrelated component

```mathematica
In[2]:= y = N[Table[Sin[2 Pi 0.125 (k - 3)] + Cos[2 Pi 0.27 k + k^2/37.], {k, 0, 1023}]];
```

The two signals are almost perfectly coherent at the shared tone

```mathematica
In[3]:= {f, c} = SpectralCoherence[x, y]; {f[[33]], Round[c[[33]], 0.001]}
Out[3]= {0.125, 0.982}
```

And weakly coherent elsewhere

```mathematica
In[4]:= Round[Median[c], 0.01]
Out[4]= 0.13
```

A signal is fully coherent with itself

```mathematica
In[5]:= SpectralCoherence[x, x][[2, 1 ;; 5]]
Out[5]= {1.0, 1.0, 1.0, 1.0, 1.0}
```

Welch options: shorter Hamming segments and a frequency axis in hertz

```mathematica
In[6]:= Round[SpectralCoherence[x, y, SegmentLength -> 64, Window -> "Hamming", SamplingFrequency -> 8][[All, 9]], 0.001]
Out[6]= {1.0, 0.925}
```

NDArray signals give an NDArray {f, C}

```mathematica
In[7]:= Head[SpectralCoherence[NDArray[x], NDArray[y]]]
Out[7]= NDArray
```

Zero-padding each segment to 256 points gives a finer frequency grid, 129 bins instead of 33

```mathematica
In[8]:= Dimensions[SpectralCoherence[x, y, SegmentLength -> 64, FFTLength -> 256]]
Out[8]= {2, 129}
```

The overlap of neighbouring segments changes how many segments are averaged

```mathematica
In[9]:= Table[Round[SpectralCoherence[x, y, SegmentLength -> 64, Overlap -> v][[2, 20]], 0.001], {v, {0, 32, 48}}]
Out[9]= {0.144, 0.047, 0.028}
```

A common offset looks like perfect coherence at frequency 0 unless the mean is removed

```mathematica
In[10]:= Table[Round[SpectralCoherence[x + 5, y + 5, SegmentLength -> 64, Detrend -> v][[2, 1]], 0.001], {v, {None, "Constant", "Linear"}}]
Out[10]= {0.999, 0.044, 0.048}
```

## Implementation notes

**Algorithm.** `builtin_spectral_coherence` calls `welch_core(res, head, 2)`, the engine is shared by `WelchSpectrum` (mode 0), `CrossSpectralDensity` (mode 1) and `SpectralCoherence` (mode 2), a port of scipy's `_spectral_helper`. It extracts the nine options with `options_extract`, ingests the signal(s) with `sig_buf_ingest` (zero-padding the shorter of two signals), and resolves scipy's defaults: segment length `min(256, L)` (`All`: `L`, overlap 0), overlap half a segment, FFT length the segment length, constant detrending, density scaling `1/(fs Total[w^2])` or spectrum scaling `1/Total[w]^2`, one-sided for real data. The window is obtained by evaluating `WindowSequence[spec, nps, "Periodic"]` (`welch_window`). Each of the `(L - overlap)/step` segments is detrended per real and imaginary part (mean, or least-squares line), windowed, zero-padded to the FFT length and transformed by `sig_fft_c2c`; per bin it stores `Conjugate[X] Y` (and for coherence also `Abs[X]^2`, `Abs[Y]^2`), doubled on the one-sided interior bins. The segments are then averaged: the mean, or, for `Average -> "Median"`, the sorted median divided by scipy's `_median_bias` `1 + Sum[1/(2i + 1) - 1/(2i), {i, (S - 1)/2}]`. Frequencies follow `rfftfreq` (one-sided) or `fftfreq` order (two-sided). Mode 2 reads only the first six options (no `Scaling`, `OneSided`, `Average`), always averages by the mean, and returns `Abs[Pxy]^2/(Pxx Pyy)` per bin, the scaling cancelling.

**Data structures.** Per segment, interleaved complex buffers of the FFT length for each signal, and a `segments x bins x k` array of per-segment terms (`k = 2`, or 4 for coherence) kept so the median can be taken; option errors go through `mth_message(head, "optx", ...)`. The `{f, C}` result is one `2 x m` real buffer emitted by `sig_emit`.

**Complexity / limits.** `O(S N log N)`. With one segment the ratio is identically 1. Machine precision only. Compiled through the `A_NDFNV` rows `vv`, `vvk`, `vvkk`.

**Attributes:** `Protected`.

## References

- G. C. Carter, C. H. Knapp and A. H. Nuttall, *Estimation of the magnitude-squared coherence function via overlapped fast Fourier transform processing*, IEEE Trans. Audio Electroacoust. **21** (1973) 337-344.
- P. D. Welch, *The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms*, IEEE Trans. Audio Electroacoust. **15** (1967) 70-73.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/spectrum.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectrum.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral2.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral2.c)

## Notes & additional examples

### Notes

- The magnitude-squared coherence `Abs[Pxy]^2/(Pxx Pyy)`, every term a Welch estimate over the same segments: `scipy.signal.coherence`, MATLAB `mscohere`. It lies in `[0, 1]`.
- Takes the `WelchSpectrum` options except `Scaling`, `OneSided` and `Average` (the ratio does not depend on the scaling, and it is always one-sided for real data and two-sided for complex data).
- With a single segment (`SegmentLength -> All`) the estimate is identically 1; coherence needs several segments to mean anything.
- Machine precision; plain, packed and `NDArray` inputs agree, and the head compiles in `Compile[]` (a 2 x m real result). See also `CrossSpectralDensity`.

### Options

| Option | Default | Meaning |
|---|---|---|
| `SamplingFrequency` | `1` | Samples per unit time, a positive number; it scales the frequency row. |
| `Window` | `"Hann"` | The window applied to each segment: any specification `WindowSequence` accepts. |
| `SegmentLength` | `Automatic` | Samples per segment: a positive integer, or `All` for one segment. `Automatic` is the smaller of 256 and the signal length. |
| `Overlap` | `Automatic` | Samples shared by neighbouring segments: an integer from 0 to one less than the segment length. `Automatic` is half a segment. |
| `FFTLength` | `Automatic` | Length of each transform: an integer not smaller than the segment length, the segments being padded with zeros. `Automatic` is the segment length. |
| `Detrend` | `"Constant"` | What is removed from each segment before windowing: `"Constant"` the mean, `"Linear"` the least-squares line, `None` nothing. |

An invalid setting gives `SpectralCoherence::optx` and leaves the call unevaluated.
