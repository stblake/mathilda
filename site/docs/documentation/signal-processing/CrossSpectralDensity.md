# CrossSpectralDensity

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CrossSpectralDensity[x, y, opts]`**

gives {f, Pxy}, the frequencies and Welch's estimate of the cross power spectral density of x and y, Pxy = Mean\[Conjugate\[X\] Y\] over the windowed segments (csd, cpsd). The options of WelchSpectrum.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

{f, Pxy}: a real frequency vector and the cross density

```mathematica
In[1]:= CrossSpectralDensity[{1., 2., 3., 4.}, {1., 0., -1., 0.}, SegmentLength -> 4, Detrend -> None]
Out[1]= {{0.0, 0.25, 0.5}, {-4.0, -4.0 - 1.33333*I, 0.0}}
```

The shorter signal is zero-padded to the longer one, as in scipy

```mathematica
In[2]:= CrossSpectralDensity[{1., 2., 3., 4.}, {1., 0.}, SegmentLength -> 4, Window -> "Boxcar", Detrend -> None]
Out[2]= {{0.0, 0.25, 0.5}, {2.5, -1.0 - 1.0*I, -0.5}}
```

A tone and a copy delayed by 2 samples

```mathematica
In[3]:= x = N[Table[Sin[2 Pi 0.125 k], {k, 0, 1023}]]; y = N[Table[Sin[2 Pi 0.125 (k - 2)], {k, 0, 1023}]];
```

The phase of Pxy at the tone is -2 Pi f times the delay: -Pi/2

```mathematica
In[4]:= {f, pxy} = CrossSpectralDensity[x, y]; k = Ordering[Abs[pxy], -1][[1]]; {f[[k]], Arg[pxy[[k]]]}
Out[4]= {0.125, -1.5708}
```

The cross density of a signal with itself is its Welch spectrum

```mathematica
In[5]:= Max[Abs[Last[CrossSpectralDensity[x, x]] - Last[WelchSpectrum[x]]]]
Out[5]= 0.0
```

The WelchSpectrum options set the segments and the frequency axis

```mathematica
In[6]:= Take[First[CrossSpectralDensity[x, y, SegmentLength -> 64, SamplingFrequency -> 8]], 4]
Out[6]= {0.0, 0.125, 0.25, 0.375}
```

NDArray signals are read in place

```mathematica
In[7]:= Dimensions[CrossSpectralDensity[NDArray[x], NDArray[y]]]
Out[7]= {2, 129}
```

## Implementation notes

**Algorithm.** `builtin_cross_spectral_density` calls `welch_core(res, head, 1)`, the engine is shared by `WelchSpectrum` (mode 0), `CrossSpectralDensity` (mode 1) and `SpectralCoherence` (mode 2), a port of scipy's `_spectral_helper`. It extracts the nine options with `options_extract`, ingests the signal(s) with `sig_buf_ingest` (zero-padding the shorter of two signals), and resolves scipy's defaults: segment length `min(256, L)` (`All`: `L`, overlap 0), overlap half a segment, FFT length the segment length, constant detrending, density scaling `1/(fs Total[w^2])` or spectrum scaling `1/Total[w]^2`, one-sided for real data. The window is obtained by evaluating `WindowSequence[spec, nps, "Periodic"]` (`welch_window`). Each of the `(L - overlap)/step` segments is detrended per real and imaginary part (mean, or least-squares line), windowed, zero-padded to the FFT length and transformed by `sig_fft_c2c`; per bin it stores `Conjugate[X] Y` (and for coherence also `Abs[X]^2`, `Abs[Y]^2`), doubled on the one-sided interior bins. The segments are then averaged: the mean, or, for `Average -> "Median"`, the sorted median divided by scipy's `_median_bias` `1 + Sum[1/(2i + 1) - 1/(2i), {i, (S - 1)/2}]`. Frequencies follow `rfftfreq` (one-sided) or `fftfreq` order (two-sided). Mode 1 keeps the averaged `Conjugate[X] Y` itself; with the median, the real and imaginary parts are medianed separately (scipy's convention).

**Data structures.** Per segment, interleaved complex buffers of the FFT length for each signal, and a `segments x bins x k` array of per-segment terms (`k = 2`, or 4 for coherence) kept so the median can be taken; option errors go through `mth_message(head, "optx", ...)`. The answer is assembled as `List[f, Pxy]` from two `sig_emit_vec` vectors with no presentation source, so it is a List of a real and a complex vector whatever the input.

**Complexity / limits.** `O(S N log N)`. Machine precision only. The pair of unlike vectors is not one tensor, so the head is listed in the `EXEMPT` table of `tools/compile_coverage.py` and does not lower in `Compile[]`.

**Attributes:** `Protected`.

## References

- P. D. Welch, *The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms*, IEEE Trans. Audio Electroacoust. **15** (1967) 70-73.
- J. S. Bendat and A. G. Piersol, *Random Data: Analysis and Measurement Procedures*, 4th ed. (Wiley, 2010).
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/spectrum.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectrum.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral2.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral2.c)

## Notes & additional examples

### Notes

- `CrossSpectralDensity[x, y]` is `scipy.signal.csd` (MATLAB `cpsd`): over Welch's windowed, detrended segments it averages `Conjugate[X] Y` with the same scaling as `WelchSpectrum`, so `Arg[Pxy]` is the phase by which `y` leads `x`.
- Every `WelchSpectrum` option applies: `SamplingFrequency`, `Window`, `SegmentLength`, `Overlap`, `FFTLength`, `Detrend`, `Scaling`, `OneSided`, `Average` (`"Median"` takes the medians of the real and imaginary parts separately).
- The answer is a pair of unlike vectors (real `f`, complex `Pxy`), so it is always returned as a List, even for `NDArray` input, and the head is exempt from `Compile[]`.
- Machine precision; a symbolic element leaves the call unevaluated. See also `SpectralCoherence`, `WelchSpectrum`.
