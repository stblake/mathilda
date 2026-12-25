# MultitaperSpectrum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MultitaperSpectrum[x, nw]`**

gives {f, P}, Thomson's multitaper estimate of the power spectral density of x with 2 nw - 1 Slepian tapers (pmtm). Method -\> "Adaptive" | "Eigenvalue" | "Unity"; Tapers -\> k; SamplingFrequency; FFTLength.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

{f, P}: Thomson's estimate with 2 nw - 1 = 3 Slepian tapers

```mathematica
In[1]:= MultitaperSpectrum[N[Range[8]], 2]
Out[1]= {{0.0, 0.125, 0.25, 0.375, 0.5}, {60.0187, 114.253, 17.3724, 0.00276544, 0.00102382}}
```

A tone at 0.2 cycles per sample plus a weak chirp

```mathematica
In[2]:= x = N[Table[Sin[2 Pi 0.2 k] + 0.1 Sin[k^2/7], {k, 0, 255}]];
```

The peak sits at the tone, to the 1/256 resolution of the frequency grid

```mathematica
In[3]:= {f, p} = MultitaperSpectrum[x, 4]; f[[Ordering[p, -1]]]
Out[3]= {0.199219}
```

The default adaptive weights give a flat-topped peak about 2 nw bins wide

```mathematica
In[4]:= Round[Take[p, {50, 54}], 0.01]
Out[4]= {17.5, 17.51, 17.52, 17.32, 17.01}
```

Eigenvalue-weighted averaging of the tapered periodograms

```mathematica
In[5]:= Round[Take[Last[MultitaperSpectrum[x, 4, Method -> "Eigenvalue"]], {50, 54}], 0.01]
Out[5]= {17.52, 17.65, 17.7, 17.53, 17.23}
```

A plain average of the tapered periodograms

```mathematica
In[6]:= Round[Take[Last[MultitaperSpectrum[x, 4, Method -> "Unity"]], {50, 54}], 0.01]
Out[6]= {17.51, 17.58, 17.6, 17.42, 17.12}
```

A smaller time-halfbandwidth product and an explicit taper count narrow the peak

```mathematica
In[7]:= Round[Take[Last[MultitaperSpectrum[x, 2.5, Tapers -> 3, Method -> "Unity"]], {50, 54}], 0.01]
Out[7]= {3.91, 36.31, 36.29, 32.82, 18.34}
```

Zero-padding to 512 points refines the grid; the axis is in hertz

```mathematica
In[8]:= Dimensions[MultitaperSpectrum[x, 4, SamplingFrequency -> 100, FFTLength -> 512]]
Out[8]= {2, 257}
```

An NDArray signal gives an NDArray {f, P}

```mathematica
In[9]:= Head[MultitaperSpectrum[NDArray[x], 4]]
Out[9]= NDArray
```

## Implementation notes

**Algorithm.** `builtin_multitaper_spectrum` follows MATLAB `pmtm`. It reads `Method`, `Tapers` (default `Floor[2 nw] - 1`), `SamplingFrequency` and `FFTLength` (default the signal length), validates them (`MultitaperSpectrum::args`), and obtains the unit-energy tapers and their concentration ratios from `sig_dpss`. Each tapered signal is zero-padded to the FFT length and transformed with `sig_fft_c2c`, giving the eigenspectra `S_k = Abs[FFT[E_k x]]^2`. `"Unity"` averages them, `"Eigenvalue"` weights them by the ratios `lambda_k`; `"Adaptive"` runs Thomson's iteration as `pmtm` does: start from the mean of the first two eigenspectra, then repeat `S = Sum[b_k^2 lambda_k S_k]/Sum[b_k^2 lambda_k]` with `b_k = S/(lambda_k S + sigma^2 (1 - lambda_k))` until the mean absolute change drops below `0.0005 sigma^2/N` (at most 1000 iterations), `sigma^2` the signal's mean square. Real data are folded one-sided (interior bins doubled) and the density divided by `fs`.

**Data structures.** A `K x n` taper buffer, a `K x N` eigenspectrum array, two length-`N` estimates swapped between iterations, and one reused FFT buffer; `{f, P}` is one `2 x m` real buffer emitted by `sig_emit` in the input's presentation.

**Complexity / limits.** `O(K N log N)` for the eigenspectra plus `O(I K N)` for `I` adaptive iterations, on top of the taper construction. Machine precision only. Compiled through the `A_NDFNV` rows `vr`, `vrk`, `vrkk`.

**Attributes:** `Protected`.

## References

- D. J. Thomson, *Spectrum estimation and harmonic analysis*, Proc. IEEE **70** (1982) 1055-1096.
- D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications: Multitaper and Conventional Univariate Techniques* (Cambridge University Press, 1993).
- D. Slepian, *Prolate spheroidal wave functions, Fourier analysis, and uncertainty. V: The discrete case*, Bell Syst. Tech. J. **57** (1978) 1371-1430.
- Source: [`src/signal/spectral2.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectral2.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral2.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral2.c)

## Notes & additional examples

### Notes

- This is MATLAB `pmtm`: the tapered periodograms `Abs[Fourier[E_k x]]^2` over the Slepian tapers `E_k` of `SlepianSequences[n, nw, K]`, combined by `Method -> "Adaptive"` (default; Thomson's iterative weights, as `pmtm`), `"Eigenvalue"` (weighted by the concentration ratios) or `"Unity"` (plain mean).
- Options: `Tapers` (default `Floor[2 nw] - 1`; the adaptive method needs at least 2), `SamplingFrequency` (1), `FFTLength` (default the signal length; at least it). Requires `0 < nw < Length[x]/2`, otherwise `MultitaperSpectrum::args`.
- Real data gives the one-sided density (doubled except at 0 and Nyquist) over `0 .. fs/2`; complex data a two-sided density in fftfreq order. The density is per hertz, so integrating it over frequency approximates the mean square of `x`.
- Machine precision; plain, packed and `NDArray` inputs agree, and the head compiles in `Compile[]`. See also `WelchSpectrum`, `SlepianSequences`.
