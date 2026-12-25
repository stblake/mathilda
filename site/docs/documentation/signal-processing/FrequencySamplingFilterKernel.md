# FrequencySamplingFilterKernel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FrequencySamplingFilterKernel[{{f1, ..., fk}, {g1, ..., gk}}, n, w]`**

gives the length-n FIR kernel whose response interpolates the gains gi at the frequencies fi (0 = f1 \<= ... \<= fk = Pi, radians per sample), windowed by w (default "Hamming"; None for no window) (firwin2).

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A lowpass: gain 1 up to 1.0, falling linearly to 0 at 1.5

```mathematica
In[1]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.5, Pi}, {1, 1, 0, 0}}, 11], 0.0001]
Out[1]= {-0.0001, -0.0108, -0.0225, 0.0616, 0.2733, 0.3997, 0.2733, 0.0616, -0.0225, -0.0108, -0.0001}
```

With None as the third argument there is no window

```mathematica
In[2]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.5, Pi}, {1, 1, 0, 0}}, 11, None], 0.0001]
Out[2]= {-0.001, -0.0643, -0.0564, 0.0902, 0.2996, 0.3997, 0.2996, 0.0902, -0.0564, -0.0643, -0.001}
```

Any WindowSequence specification as the window

```mathematica
In[3]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.5, Pi}, {1, 1, 0, 0}}, 11, {"Kaiser", 5}], 0.0001]
Out[3]= {0.0, -0.0115, -0.0234, 0.0623, 0.2738, 0.3997, 0.2738, 0.0623, -0.0234, -0.0115, 0.0}
```

A repeated frequency makes a step in the gain

```mathematica
In[4]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.0, Pi}, {1, 1, 0, 0}}, 11], 0.0001]
Out[4]= {-0.0041, -0.0127, -0.0042, 0.0909, 0.2565, 0.3438, 0.2565, 0.0909, -0.0042, -0.0127, -0.0041}
```

A 41-tap bandpass with linear transition bands

```mathematica
In[5]:= h = FrequencySamplingFilterKernel[{{0, 0.5, 1.0, 2.0, 2.5, Pi}, {0, 0, 1, 1, 0, 0}}, 41];
```

The response follows the prescribed gains

```mathematica
In[6]:= Round[Abs[Total[h Exp[-I # Range[0, 40]]]] & /@ {0.25, 1.5, 2.9}, 0.001]
Out[6]= {0.0, 1.0, 0.0}
```

A gain rising linearly with frequency

```mathematica
In[7]:= Round[FrequencySamplingFilterKernel[{{0, Pi}, {0, 1}}, 9], 0.0001]
Out[7]= {0.0, -0.005, 0.0, -0.1759, 0.5, -0.1759, 0.0, -0.005, 0.0}
```

An even length needs zero gain at Pi

```mathematica
In[8]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.5, Pi}, {1, 1, 0, 0}}, 10], 0.0001]
Out[8]= {-0.0027, -0.0143, 0.0002, 0.1521, 0.3627, 0.3627, 0.1521, 0.0002, -0.0143, -0.0027}
```

## Implementation notes

**Algorithm.** `builtin_frequency_sampling_filter_kernel` is a port of scipy's `firwin2`. The `{{f...}, {g...}}` pair is read with `sig_list_view` and `sig_vector_real`, and the frequencies are divided by `Pi`. They must start at 0, end at Nyquist (within `1e-12`), and be non-decreasing, with neither end repeated. An even `n` with nonzero gain at Nyquist gives `::nyq`. A repeated interior frequency marks a step, and the two copies are nudged apart by one machine epsilon as scipy does. The gain is then linearly interpolated (the `np.interp` rule) onto `nfreqs = 2^Ceiling[Log2[n]] + 1` equispaced points from 0 to Nyquist, and each sample is multiplied by the linear-phase factor `Exp[-I (n-1)/2 Pi x]`. `sig_fft_c2r` inverts it to a real sequence of length `2 (nfreqs - 1)`. The first `n` samples, divided by that length, are multiplied by the window from `WindowSequence[w, n, "Symmetric"]` (default `"Hamming"`, 0.54/0.46; `None` gives all ones).

**Data structures.** An SIMD-aligned interleaved complex half-spectrum of `nfreqs` bins (`sig_fft_alloc`), a real output buffer of `2 (nfreqs - 1)` doubles, and `n`-double window and kernel buffers. The result is a packed machine-real list.

**Complexity / limits.** `O(nfreqs * k)` for the interpolation (a linear scan per point over the `k` breakpoints) and `O(n log n)` for the inverse real FFT, on FFTW when built with it and the in-tree radix-2 fallback otherwise. Machine precision only. A malformed specification gives `::spec`. It has no data surface, so no packed or `Compile[]` path.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 7 (FIR filter design).
- T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987).
- Source: [`src/signal/firdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/firdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_firdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_firdesign.c)

## Notes & additional examples

### Notes

- This is scipy's `firwin2(n, f/Pi, g, window=w)` (MATLAB `fir2`): frequencies in radians per sample with `0 = f1 <= ... <= fk = Pi`, gains linearly interpolated between them, and a frequency may be repeated once to make a step. Neither 0 nor `Pi` may be repeated.
- Algorithm: the interpolated gain is sampled on `2^Ceiling[Log2[n]] + 1` points from 0 to `Pi`, given the linear phase of an `n`-tap kernel, transformed back with an inverse real FFT, truncated to `n` taps and multiplied by the window. The default window is `"Hamming"` (0.54/0.46); `None` gives no window.
- An even `n` needs gain 0 at `Pi` (else `::nyq`); a malformed specification gives `::spec`.
- The result is a symmetric machine-real list of length `n`.
