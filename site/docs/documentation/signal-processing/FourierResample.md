# FourierResample

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FourierResample[x, n]`**

resamples x to n samples by zero-padding or truncating its discrete Fourier transform (scipy.signal.resample, MATLAB interpft). The signal is treated as periodic. A matrix x is time x channels. Machine precision.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A band-limited periodic signal is interpolated exactly

```mathematica
In[1]:= FourierResample[{0., 1., 0., -1.}, 8]
Out[1]= {0.0, 0.707107, 1.0, 0.707107, 0.0, -0.707107, -1.0, -0.707107}
```

Downsampling truncates the spectrum

```mathematica
In[2]:= FourierResample[N[Cos[2 Pi Range[0, 7]/8]], 4]
Out[2]= {1.0, 0.0, -1.0, 0.0}
```

The Nyquist bin of the shorter length is folded, as scipy does

```mathematica
In[3]:= FourierResample[{1., 2., 3., 4.}, 2]
Out[3]= {1.5, 3.5}
```

The signal is treated as periodic: a ramp rings at the wrap-around

```mathematica
In[4]:= Round[FourierResample[{1., 2., 3., 4., 5.}, 10], 0.0001]
Out[4]= {1.0, 0.7639, 2.0, 3.0, 3.0, 3.0, 4.0, 5.2361, 5.0, 3.0}
```

Complex data is resampled with complex transforms

```mathematica
In[5]:= Chop[FourierResample[{1., I, -1., -I}, 8]]
Out[5]= {1.0, 0.707107 + 0.707107*I, 0.0 + 1.0*I, -0.707107 + 0.707107*I, -1.0, -0.707107 - 0.707107*I, 0.0 - 1.0*I, 0.707107 - 0.707107*I}
```

A matrix is time x channels

```mathematica
In[6]:= Round[FourierResample[{{1., 0.}, {0., 1.}, {-1., 0.}, {0., -1.}}, 8], 0.0001]
Out[6]= {{1.0, 0.0}, {0.7071, 0.7071}, {0.0, 1.0}, {-0.7071, 0.7071}, {-1.0, 0.0}, {-0.7071, -0.7071}, {0.0, -1.0}, {0.7071, -0.7071}}
```

An NDArray in gives an NDArray out

```mathematica
In[7]:= FourierResample[NDArray[{0., 1., 0., -1.}], 8]
Out[7]= NDArray[{0.0, 0.707107, 1.0, 0.707107, 0.0, -0.707107, -1.0, -0.707107}]
```

The head lowers inside Compile

```mathematica
In[8]:= cfr = Compile[{{v, _Real, 1}}, FourierResample[v, 8]]; cfr[{0., 1., 0., -1.}]
Out[8]= {0.0, 0.707107, 1.0, 0.707107, 0.0, -0.707107, -1.0, -0.707107}
```

## Implementation notes

**Algorithm.** `builtin_fourier_resample` is a port of `scipy.signal.resample(x, num)`. With `N = Min[Length[x], num]` and `nyq = N/2 + 1`, each channel is handled as follows. A **real** signal is transformed by `sig_fft_r2c` (`Length[x]/2 + 1` bins). The first `nyq` bins are copied into a zeroed spectrum of `num/2 + 1` bins. When `N` is even, its Nyquist bin is doubled (downsampling: the negative twin folds onto it) or halved (upsampling: it is split between `±N/2`). The spectrum is inverted by `sig_fft_c2r` and scaled by `num/Length[x]` and `1/num`. A **complex** signal uses `sig_fft_c2c`: it copies the positive and the negative frequencies to the two ends of the new spectrum, adds the folded `-N/2` bin when downsampling, and mirrors the halved Nyquist bin when upsampling. The rules are scipy's, so values agree.

**Data structures.** SIMD-aligned scratch from `sig_fft_alloc` for the line, its spectrum and the output. With `USE_FFTW` the transforms are FFTW plans cached by shape and alignment; without it, `sig_fft.c`'s `O(n log n)` radix-2/Bluestein fallback runs. The input is a `SigBuf` (time x channels). The output is emitted by `sig_emit` (`NDArray` in, `NDArray` out). `Compile[]` row `vi`.

**Complexity / limits.** `O(Length[x] log Length[x] + num log num)` per channel. The method assumes periodicity, so a non-periodic signal rings near its ends. Machine precision. A non-positive target length gives `::len`.

**Attributes:** `Protected`.

## References

**See also:** [ArrayResample](../../signal-processing/ArrayResample/)

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), ch. 8 (the discrete Fourier transform).
- M. Frigo and S. G. Johnson, *The Design and Implementation of FFTW3*, Proc. IEEE **93** (2005) 216-231.
- Source: [`src/signal/resample.c`](https://github.com/stblake/mathilda/blob/main/src/signal/resample.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_resample.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_resample.c)

## Notes & additional examples

### Notes

- This is `scipy.signal.resample(x, n)` and MATLAB's `interpft`: the DFT of `x` is
  zero-padded (upsampling) or truncated (downsampling) to `n` bins and inverted, scaled by
  `n/Length[x]`. The signal is assumed **periodic**, so a discontinuity between the last and
  first sample rings (Gibbs).
- When the shorter of the two lengths is even, its Nyquist bin is split in half (upsampling)
  or folded (downsampling) exactly as scipy does, so the values agree with scipy's.
- A real signal uses real-to-complex transforms; a complex signal uses complex transforms and
  gives a complex result. A matrix is time x channels. Machine precision.
- Surfaces: plain, packed and `NDArray` input; compiles as `FourierResample[v, n]`.
- See also: `RationalResample` (no periodicity assumption), `ArrayResample`, `Fourier`.
