# WelchSpectrum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WelchSpectrum[x]`**

gives {frequencies, power} by Welch's method: the average of the periodograms of overlapping windowed segments (scipy.signal.welch, MATLAB pwelch). Options SamplingFrequency (1), Window ("Hann"; any WindowSequence spec, periodic), SegmentLength (256 or the signal; All), Overlap (half a segment), FFTLength, Detrend ("Constant", "Linear", None), Scaling ("Density", "Spectrum"), OneSided, Average ("Mean", "Median"). SegmentLength -\> All, Window -\> "Boxcar" is scipy.signal.periodogram.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

{frequencies, density}: Hann-windowed segments of 4 with half overlap, mean removed

```mathematica
In[1]:= WelchSpectrum[{1., 2., 3., 4., 3., 2., 1., 0.}, SegmentLength -> 4]
Out[1]= {{0.0, 0.25, 0.5}, {0.444444, 1.55556, 0.0}}
```

One rectangular segment is scipy.signal.periodogram

```mathematica
In[2]:= WelchSpectrum[{1., 2., 3., 4., 3., 2., 1., 0.}, SegmentLength -> All, Window -> "Boxcar"]
Out[2]= {{0.0, 0.125, 0.25, 0.375, 0.5}, {0.0, 11.6569, 0.0, 0.343146, 0.0}}
```

The power spectrum (squared amplitude per bin) instead of a density

```mathematica
In[3]:= Round[WelchSpectrum[{1., 2., 3., 4., 3., 2., 1., 0.}, SegmentLength -> 4, Scaling -> "Spectrum"], 0.0001]
Out[3]= {{0.0, 0.25, 0.5}, {0.1667, 0.5833, 0.0}}
```

Two tones, at 0.125 and 0.3 cycles per sample

```mathematica
In[4]:= x = N[Table[Sin[2 Pi 0.125 k] + 0.5 Cos[2 Pi 0.3 k], {k, 0, 1023}]];
```

The default 256-sample segments locate the strongest tone

```mathematica
In[5]:= {f, p} = WelchSpectrum[x]; f[[Ordering[p, -1]]]
Out[5]= {0.125}
```

Integrating the density over frequency recovers the variance 1/2 + 1/8

```mathematica
In[6]:= Round[Total[p] (f[[2]] - f[[1]]), 0.001]
Out[6]= 0.625
```

With a sampling frequency the axis is in hertz

```mathematica
In[7]:= Take[First[WelchSpectrum[x, SamplingFrequency -> 1000]], 4]
Out[7]= {0.0, 3.90625, 7.8125, 11.7188}
```

Shorter, more overlapped segments zero-padded to 256 points

```mathematica
In[8]:= Dimensions[WelchSpectrum[x, SegmentLength -> 128, Overlap -> 96, FFTLength -> 256]]
Out[8]= {2, 129}
```

Complex data gives a two-sided spectrum in fftfreq order

```mathematica
In[9]:= WelchSpectrum[{1., 2. I, 3., 4.}, SegmentLength -> 4, Detrend -> None]
Out[9]= {{0.0, 0.25, -0.5, -0.25}, {17.3333, 5.33333, 1.33333, 13.3333}}
```

An NDArray signal gives an NDArray {f, P}

```mathematica
In[10]:= Head[WelchSpectrum[NDArray[x]]]
Out[10]= NDArray
```

The head compiles, with the same answer

```mathematica
In[11]:= cf = Compile[{{v, _Real, 1}}, WelchSpectrum[v, SegmentLength -> 64]]; cf[x] == WelchSpectrum[x, SegmentLength -> 64]
Out[11]= True
```

## Implementation notes

**Algorithm.** `welch_core(res, head, mode)` is shared by `WelchSpectrum` (mode 0), `CrossSpectralDensity` (mode 1) and `SpectralCoherence` (mode 2), a port of scipy's `_spectral_helper`. It extracts the nine options with `options_extract`, ingests the signal(s) with `sig_buf_ingest` (zero-padding the shorter of two signals), and resolves scipy's defaults: segment length `min(256, L)` (`All`: `L`, overlap 0), overlap half a segment, FFT length the segment length, constant detrending, density scaling `1/(fs Total[w^2])` or spectrum scaling `1/Total[w]^2`, one-sided for real data. The window is obtained by evaluating `WindowSequence[spec, nps, "Periodic"]` (`welch_window`). Each of the `(L - overlap)/step` segments is detrended per real and imaginary part (mean, or least-squares line), windowed, zero-padded to the FFT length and transformed by `sig_fft_c2c`; per bin it stores `Conjugate[X] Y` (and for coherence also `Abs[X]^2`, `Abs[Y]^2`), doubled on the one-sided interior bins. The segments are then averaged: the mean, or, for `Average -> "Median"`, the sorted median divided by scipy's `_median_bias` `1 + Sum[1/(2i + 1) - 1/(2i), {i, (S - 1)/2}]`. Frequencies follow `rfftfreq` (one-sided) or `fftfreq` order (two-sided).

**Data structures.** Per segment, interleaved complex buffers of the FFT length for each signal, and a `segments x bins x k` array of per-segment terms (`k = 2`, or 4 for coherence) kept so the median can be taken; option errors go through `mth_message(head, "optx", ...)`. The `{f, P}` result is one `2 x m` real buffer emitted by `sig_emit` (packed, or an `NDArray` for an `NDArray` signal).

**Complexity / limits.** `O(S N log N)` for `S` segments of FFT length `N`, plus `O(S log S)` per bin for the median. Matches `scipy.signal.welch` to about 1e-12 on every option. Machine precision only. Compiled through the `A_NDFNV` rows `v`, `vk`, `vkk`, `vkkk` (up to three option rules as literals).

**Attributes:** `Protected`.

## References

**See also:** [WindowSequence](../../signal-processing/WindowSequence/), [Automatic](../../expression-information/Automatic/), [All](../../expression-information/All/), [Detrend](../../signal-processing/Detrend/), [None](../../expression-information/None/), [True](../../control-flow/True/)

- P. D. Welch, *The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms*, IEEE Trans. Audio Electroacoust. **15** (1967) 70-73.
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/spectrum.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectrum.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_psd.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_psd.c)
- Tests: [`tests/test_signal_spectral2.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral2.c)

## Notes & additional examples

### Notes

- This is `scipy.signal.welch` (MATLAB `pwelch`) with scipy's defaults and scaling, matching it to about 1e-12: `Window -> "Hann"` (periodic), `SegmentLength -> Automatic` (256, or the whole signal when shorter), `Overlap` half a segment, `FFTLength` the segment length, `Detrend -> "Constant"`, `Scaling -> "Density"`, `OneSided` for real data, `Average -> "Mean"`.
- `Window` takes any `WindowSequence` specification (`"Hamming"`, `{"Kaiser", 8}`, `{"DPSS", 3}`, ...). `Detrend` is `"Constant"`, `"Linear"` or `None`. `Average -> "Median"` divides the median by scipy's bias factor, so for a steady tone it exceeds the mean.
- The result is a 2 x m real matrix `{f, P}`: `f` runs from 0 to `fs/2` (one-sided) and `P` is the density per hertz, doubled except at 0 and Nyquist. An invalid option setting issues `WelchSpectrum::optx` and leaves the call unevaluated.
- Plain, packed and `NDArray` signals give the same bits; `WelchSpectrum` compiles in `Compile[]` with up to three option rules.
- See also: `PeriodogramArray`, `CrossSpectralDensity`, `SpectralCoherence`, `MultitaperSpectrum`, `LombScarglePeriodogram`.
