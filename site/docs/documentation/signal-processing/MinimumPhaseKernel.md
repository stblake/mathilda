# MinimumPhaseKernel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MinimumPhaseKernel[h]`**

converts the linear-phase FIR kernel h to a minimum-phase kernel of length Ceiling\[Length\[h\]/2\] whose magnitude response approximates the square root of h's (minimum\_phase); Method -\> "Homomorphic" (default) or "Hilbert".

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A 15-tap linear-phase lowpass

```mathematica
In[1]:= h = EquirippleFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}}, 15];
```

The homomorphic (cepstral) conversion

```mathematica
In[2]:= hm = MinimumPhaseKernel[h];
```

Half the length (rounded up), with the energy at the front

```mathematica
In[3]:= {Length[hm], Round[hm, 0.0001]}
Out[3]= {8, {0.3595, 0.4032, 0.3038, 0.0653, -0.1014, -0.0879, 0.0149, 0.0613}}
```

Every zero lies inside the unit circle: the kernel is minimum phase

```mathematica
In[4]:= Max[Abs[x /. NSolve[Reverse[hm] . x^Range[0, 7] == 0, x]]]
Out[4]= 0.915914
```

A small helper for the magnitude response

```mathematica
In[5]:= mag[k_, w_] := Abs[Total[k Exp[-I w Range[0, Length[k] - 1]]]];
```

The squared magnitude tracks the original magnitude: near 1 in the passband, near 0 in the stopband

```mathematica
In[6]:= Round[{mag[hm, 0.5]^2, mag[h, 0.5], mag[hm, 2.5]^2, mag[h, 2.5]}, 0.001]
Out[6]= {0.974, 0.954, 0.021, 0.043}
```

The Hilbert-transform method gives a close but different kernel

```mathematica
In[7]:= Round[MinimumPhaseKernel[h, Method -> "Hilbert"], 0.001]
Out[7]= {0.351, 0.403, 0.31, 0.074, -0.085, -0.156, 0.095, 0.034}
```

The shortest case: a 3-tap kernel gives 2 taps

```mathematica
In[8]:= MinimumPhaseKernel[{0.25, 0.5, 0.25}]
Out[8]= {0.494192, 0.505741}
```

Any linear-phase kernel can be converted

```mathematica
In[9]:= Round[MinimumPhaseKernel[WindowedFilterKernel[{"Lowpass", 1.0}, 11]], 0.0001]
Out[9]= {0.2352, 0.4009, 0.3146, 0.0904, -0.0283, -0.0116}
```

## Implementation notes

**Algorithm.** `builtin_minimum_phase_kernel` is a port of scipy's `minimum_phase`. It reads `h` through `sig_buf_ingest(..., SIG_RANK1 | SIG_NONEMPTY)` and requires at least 3 taps. It zero-pads to scipy's FFT length `nfft = 2^Ceiling[Log2[2 (n-1)/0.01]]` and takes a forward complex FFT (`sig_fft_c2c`). **Homomorphic** (default): `T = (1/2) Log[|H| + 1e-7 min|H|>0]` (the half-log of the magnitude, floored as in scipy), inverse FFT to the real cepstrum, fold it onto causal time (weights 1, 2, ..., 2, then 0, with the Nyquist bin kept once for odd `nfft`), forward FFT, complex exponential, and inverse FFT. **Hilbert**: form the zero-phase response `Re(H Exp[I w nhalf])` and symmetrise the pairs `H[k]`, `H[nfft-k]`. That step is a deliberate departure from scipy: the result depends at the `1e-4` level on which bin of a symmetric minimum pair roundoff makes exact, and symmetrising makes the answer deterministic. Next, rescale by the passband and stopband ripples `dp`, `ds` to `sqrt((H + ds) S) + 1e-10`, and apply `_dhtm`: `ifft(mag Exp(fft(sgn ifft(Log mag))))`. Both methods keep the first `Ceiling[n/2]` real samples.

**Data structures.** Two SIMD-aligned interleaved complex work buffers of `nfft` points (`B`, `T`), a real `nfft` buffer for the zero-phase magnitude (Hilbert), and the output vector. The result is emitted by `sig_emit_vec(NULL, ...)`, so it is a packed list even for an `NDArray` argument. The head is `AWARE` in `src/pack.c`, and `Compile[]` lowers `MinimumPhaseKernel[v]` (and the option form) through the `a`/`ak` rows in `signal_compile_rows.h`, which return a rank-1 real array.

**Complexity / limits.** Four FFTs of length `nfft ~ 200 (n - 1)` (rounded up to a power of two), so `O(n log n)` with a large constant: about 2^12 points for `n = 15`. The 0.01 factor buys scipy's accuracy, at the cost of memory for long kernels. The input should be a real linear-phase kernel. Nothing checks symmetry, and an asymmetric `h` gives a well-defined but less meaningful answer. Machine precision only. A non-numeric `h`, or fewer than 3 taps, leaves the call unevaluated, and an unknown `Method` gives `::optx`.

**Attributes:** `Protected`.

## References

- S.-C. Pei and H.-S. Lin, *Minimum-phase FIR filter design using real cepstrum*, IEEE Trans. Circuits Syst. II **53** (2006) 1113-1117.
- N. Damera-Venkata, B. L. Evans and S. R. McCaslin, *Design of optimal minimum-phase digital FIR filters using discrete Hilbert transforms*, IEEE Trans. Signal Process. **48** (2000) 1491-1495.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 13 (cepstrum analysis and homomorphic deconvolution).
- Source: [`src/signal/firdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/firdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_firdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_firdesign.c)

## Notes & additional examples

### Notes

- This is scipy's `minimum_phase(h, method)` with its default FFT length `2^Ceiling[Log2[2 (n - 1)/0.01]]`. The output has `Ceiling[n/2]` taps, and its magnitude response approximates the square root of `h`'s, so convolving it with its own reverse approximately reproduces `h`'s magnitude.
- `Method -> "Homomorphic"` (the default) folds the real cepstrum of `Log[Abs[H]]` onto causal time and agrees with scipy to rounding. `Method -> "Hilbert"` is the Hilbert-transform method of Oppenheim & Schafer. It is ill-conditioned, so Mathilda symmetrises the zero-phase response first, which makes its answer deterministic; it agrees with scipy to about `1e-4`.
- `h` should be a real linear-phase (symmetric) kernel with at least 3 taps. Shorter or non-numeric input leaves the call unevaluated.
- Packed and `NDArray` input are read from the buffer; the answer is a list. The call compiles (`Compile[{{v, _Real, 1}}, MinimumPhaseKernel[v]]`). Machine precision only.
