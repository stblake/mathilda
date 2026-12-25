# AnalyticSignal

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AnalyticSignal[x]`**

gives the analytic signal x + I HilbertTransform\[x\] of the real signal x, from its one-sided discrete spectrum (scipy.signal.hilbert, MATLAB hilbert). AnalyticSignal\[x, n\] uses an n-point transform (zero-padded or truncated). Abs gives the envelope. A matrix is time x channels. Machine precision.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The analytic signal of a sampled cosine is the complex exponential

```mathematica
In[1]:= AnalyticSignal[{1., 0., -1., 0.}]
Out[1]= {1.0 + 0.0*I, 0.0 + 1.0*I, -1.0 + 0.0*I, 0.0 - 1.0*I}
```

The same values as scipy.signal.hilbert

```mathematica
In[2]:= AnalyticSignal[{1., 2., 3., 4.}]
Out[2]= {1.0 + 1.0*I, 2.0 - 1.0*I, 3.0 - 1.0*I, 4.0 + 1.0*I}
```

Two periods of a cosine in 16 samples

```mathematica
In[3]:= c = N[Cos[2 Pi 2 Range[0, 15]/16]];
```

The imaginary part is the discrete Hilbert transform: cosine becomes sine

```mathematica
In[4]:= Round[Take[Im[AnalyticSignal[c]], 5], 0.0001]
Out[4]= {0.0, 0.7071, 1.0, 0.7071, 0.0}
```

The envelope of a pure tone is flat

```mathematica
In[5]:= Round[MinMax[Abs[AnalyticSignal[c]]], 0.0001]
Out[5]= {1.0, 1.0}
```

The envelope recovers an amplitude modulation exactly

```mathematica
In[6]:= env = N[1 + 0.5 Cos[2 Pi Range[0, 63]/64]]; Max[Abs[Abs[AnalyticSignal[env N[Cos[2 Pi 8 Range[0, 63]/64]]]] - env]] < 10^-12
Out[6]= True
```

The unwrapped instantaneous phase grows by 2 Pi 2/16 per sample

```mathematica
In[7]:= Round[Take[PhaseUnwrap[Arg[AnalyticSignal[c]]], 6], 0.0001]
Out[7]= {0.0, 0.7854, 1.5708, 2.3562, 3.1416, 3.927}
```

A second argument sets the transform length, zero-padding or truncating

```mathematica
In[8]:= Length[AnalyticSignal[{1., 0., -1., 0.}, 8]]
Out[8]= 8
```

An NDArray in gives a complex NDArray out

```mathematica
In[9]:= AnalyticSignal[NDArray[{1., 0., -1., 0.}]]
Out[9]= NDArray[{1.0 + 0.0*I, 0.0 + 1.0*I, -1.0 + 0.0*I, 0.0 - 1.0*I}]
```

## Algorithm

spectral_util.c — transforms built on the FFT service.

```text
  AnalyticSignal[x(, n)]        x + i Hilbert[x], by the one-sided spectrum
                                (scipy.signal.hilbert, MATLAB hilbert);
                                n is the transform length (pad/truncate)
  PhaseUnwrap[p(, tol)]         remove 2 Pi jumps larger than tol (default
                                Pi) between consecutive phases
                                (numpy.unwrap, MATLAB unwrap)
  ChirpZTransform[x(, m, w, a)] X[k] = Sum[x[n] a^-n w^(n k)], k = 0..m-1,
                                by Bluestein's algorithm (scipy.signal.czt,
                                MATLAB czt); defaults m = Length[x],
                                w = Exp[-2 Pi I/m], a = 1 (the DFT)
```

A matrix is time x channels. Machine precision; the results are complex (AnalyticSignal, ChirpZTransform) or real (PhaseUnwrap of real phases).

## Implementation notes

**Algorithm.** `builtin_analytic_signal` ingests a rank-1 or rank-2 signal, rejects complex data (`::real`), and takes the transform length `N` from the optional second argument (default `Length[x]`). For each channel it copies the samples into a length-`N` buffer, zero-padded or truncated, and transforms with `sig_fft_r2c`. It writes the one-sided spectrum into a full-length complex buffer with Marple's weights: 1 at DC (and at Nyquist for even `N`), 2 for the positive frequencies, 0 for the negative ones. It inverts with `sig_fft_c2c(+1)` and scales by `1/N`. This is `scipy.signal.hilbert`'s construction, so values agree with scipy's.

**Data structures.** SIMD-aligned scratch from `sig_fft_alloc` (the real line, `N/2 + 1` bins, and the `N`-point complex buffer), reused across channels. With `USE_FFTW` the transforms are cached FFTW plans; without it, the `O(n log n)` radix-2/Bluestein fallback runs. The result is always built complex (`sig_emit(…, cplx = true)`): an `NDT_COMPLEX64` `NDArray` for an `NDArray` input, a packed List when large. `Compile[]` rows `v`, `vi` with result type `'C'`.

**Complexity / limits.** `O(N log N)` per channel. The discrete transform is circular, so the ends of a non-periodic signal carry edge effects. Machine precision; a non-positive length gives `::len`. A result small enough to be returned as a plain List carries boxed numbers, and an element whose imaginary part is exactly `0.` is boxed as a `Real`.

**Attributes:** `Protected`.

## References

- S. L. Marple, *Computing the discrete-time "analytic" signal via FFT*, IEEE Trans. Signal Processing **47** (1999) 2600-2603.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), ch. 12 (discrete Hilbert transforms).
- Source: [`src/signal/spectral_util.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectral_util.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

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
