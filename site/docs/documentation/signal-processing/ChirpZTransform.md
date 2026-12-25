# ChirpZTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ChirpZTransform[x, m, w, a]`**

gives the m values Sum\[x\[\[n+1\]\] a^-n w^(n k), {n, 0, Length\[x\]-1}\] for k = 0 .. m-1, the z-transform of x on the spiral a w^-k, by Bluestein's algorithm (scipy.signal.czt, MATLAB czt). Defaults m = Length\[x\], w = Exp\[-2 Pi I/m\], a = 1, which give the discrete Fourier transform. A matrix is time x channels.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The defaults give the DFT with the -2 Pi I sign

```mathematica
In[1]:= Chop[ChirpZTransform[{1., 2., 3., 4.}]]
Out[1]= {10.0, -2.0 + 2.0*I, -2.0, -2.0 - 2.0*I}
```

The same as Fourier in the signal-processing convention

```mathematica
In[2]:= Fourier[{1., 2., 3., 4.}, FourierParameters -> {1, -1}]
Out[2]= {10.0, -2.0 + 2.0*I, -2.0, -2.0 - 2.0*I}
```

Two output points with the default ratio w = Exp[-2 Pi I/m]

```mathematica
In[3]:= Chop[ChirpZTransform[{1., 2., 3., 4.}, 2]]
Out[3]= {10.0, -2.0}
```

A real ratio samples the z-transform on a ray: 1 + 2^k + 4^k

```mathematica
In[4]:= Chop[ChirpZTransform[{1, 1, 1}, 3, 2., 1]]
Out[4]= {3.0, 7.0, 21.0}
```

A tone at 5.3 cycles per record, between two DFT bins

```mathematica
In[5]:= x = N[Cos[2 Pi 5.3 Range[0, 31]/32]];
```

Zooming 64 points into 4 to 6 cycles locates the peak near 5.3

```mathematica
In[6]:= zm = Abs[ChirpZTransform[x, 64, Exp[-I 2 Pi (2./32)/64], Exp[I 2 Pi 4./32]]]; 4. + 2. (First[Ordering[zm, -1]] - 1)/64
Out[6]= 5.28125
```

A matrix is time x channels: each column is transformed

```mathematica
In[7]:= Chop[ChirpZTransform[{{1., 0.}, {0., 1.}}]]
Out[7]= {{1.0, 1.0}, {1.0, -1.0}}
```

An NDArray in gives a complex NDArray out

```mathematica
In[8]:= Head[ChirpZTransform[NDArray[{1., 2., 3., 4.}]]]
Out[8]= NDArray
```

The head lowers inside Compile

```mathematica
In[9]:= cz = Compile[{{v, _Real, 1}}, ChirpZTransform[v, 4]]; Chop[cz[{1., 2., 3., 4.}]]
Out[9]= {10.0, -2.0 + 2.0*I, -2.0, -2.0 - 2.0*I}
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

**Algorithm.** `builtin_chirp_z_transform` ingests the signal as interleaved complex (`SIG_FORCE_CPLX`), rank 1 or rank 2 (time x channels). It reads `m` (default `Length[x]`), and `w` and `a` through `cplx_arg`, which accepts any real or complex number; both must be nonzero (`::zero`). It then follows `scipy.signal.CZT`. The FFT length is `nfft = sig_fft_good_size(n + m - 1)`, the smallest 2/3/5/7-smooth length. The chirp `wk2[k] = w^(k^2/2)` is tabulated for `k = -(n-1) … Max[m, n] - 1`. For the default `w = Exp[-2πI/m]`, `k^2` is reduced modulo `2m` in exact 64-bit arithmetic before the angle `-π (k^2 mod 2m)/m` is formed, which keeps large indices accurate, as scipy does. Otherwise `cpow_real` evaluates `exp(p log w)`, numpy's complex power. The kernel `F = fft(1/wk2[-(n-1) … m-1])` is transformed once. Each channel computes `x·a^-k·wk2`, transforms it, multiplies by `F`, inverts, takes the slice `[n-1, n+m-1)` and multiplies by `wk2[0 … m-1]`.

**Data structures.** The chirp table, the premultiplier `awk2`, the transformed kernel `F` and one `nfft` work buffer (all interleaved complex, from `sig_fft_alloc`), shared by every channel. With `USE_FFTW` the transforms are cached FFTW plans; without it, the radix-2/Bluestein fallback runs. The result is built complex (`sig_emit(…, cplx = true)`). `Compile[]` rows `v`, `vi`, `vik`, `vikk` with result type `'C'`.

**Complexity / limits.** `O(nfft log nfft)` per channel, plus `O(n + m)` for the tables: the same order as an FFT for any `m` and any spiral. Machine precision. With `|w| != 1` the chirp grows or decays like `|w|^(k^2/2)`, so long transforms off the unit circle lose accuracy, as with scipy. A result small enough to be returned as a plain List has boxed elements, and one whose imaginary part is exactly `0.` comes back as a `Real`.

**Attributes:** `Protected`.

## References

**See also:** [Fourier](../../fourier-transforms/Fourier/)

- L. R. Rabiner, R. W. Schafer and C. M. Rader, *The chirp z-transform algorithm*, IEEE Trans. Audio Electroacoust. **17** (1969) 86-92.
- L. I. Bluestein, *A linear filtering approach to the computation of discrete Fourier transform*, IEEE Trans. Audio Electroacoust. **18** (1970) 451-455.
- Source: [`src/signal/spectral_util.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectral_util.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

### Notes

- `ChirpZTransform[x, m, w, a]` gives `X[k] = Sum[x[[n+1]] a^-n w^(n k), {n, 0, Length[x] - 1}]`
  for `k = 0 … m-1`: the z-transform on the spiral `z_k = a w^-k`. This is `scipy.signal.czt`
  and MATLAB's `czt`.
- Defaults: `m = Length[x]`, `w = Exp[-2 Pi I/m]`, `a = 1`, which give the DFT with the
  `-2 Pi I` sign, `Fourier[x, FourierParameters -> {1, -1}]`. Zooming into the band from `f0`
  in steps of `df` (radians per sample) is `ChirpZTransform[x, m, Exp[-I df], Exp[I f0]]`.
- The result is complex by type. `w` and `a` must be nonzero (`::zero`); they may be any
  real or complex numbers. A matrix is time x channels. Machine precision.
- Surfaces: plain, packed and `NDArray` input; every arity compiles, to a complex array.
