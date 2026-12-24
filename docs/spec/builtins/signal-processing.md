# Signal Processing

Digital signal processing: filtering, windows, spectral estimation,
resampling, peak finding, linear time-invariant (LTI) system models, and IIR
and FIR filter design. The scope is the core routines common to `scipy.signal`
and MATLAB's Signal Processing Toolbox. Each one appears under its Wolfram
Language name where WL has the function, and otherwise under a new WL-style
name in `System``. Implemented in `src/signal/`; the design is in
[`docs/design/signal_processing.md`](../../design/signal_processing.md).

**Precision.** Signal processing is machine precision only. Exact and
arbitrary-precision numbers in the input are numericalised to machine doubles,
so `RecurrenceFilter[{{1, -1/2}, {1}}, {1, 0, 0}]` answers machine reals. Input
with a non-numeric element (a symbol) stays unevaluated. This deliberately
differs from WL, where some of these heads compute exactly.

**Element types are a property of the operation.** A head whose answer is
complex in general (a spectrum, a frequency response, an analytic signal)
always returns complex numbers, even when the imaginary parts happen to be
zero. A head whose answer is real returns reals. The interpreter, packed
arrays and a `Compile[]`d body therefore agree on every result's type.

**Surfaces.** Every numeric head takes plain Lists, packed Lists and visible
`NDArray` arrays and returns results that are identical bit for bit. An
`NDArray` argument gives an `NDArray` result, and a packed List gives a packed
List. Every array head also lowers in `Compile[]`, so it can appear inside a
compiled or auto-compiled body. The three exceptions are heads that return an
object (a `TransferFunctionModel`, a `ShortTimeFourierData`); each is listed in
the audit tools' exemption lists with its reason.

A rank-2 signal is time x channels (sample `t` of channel `c` is `x[[t, c]]`):
time is level 1, as in WL's `RecurrenceFilter` and MATLAB's column convention.
Each channel is filtered independently.

## Infrastructure (Phase 0)

The heads below share one substrate:

- **`src/signal/sig_buf.{c,h}`** reads any List, packed List or NDArray (any
  dtype) into a machine buffer. A float64 or complex128 NDArray is read
  without a copy. It also builds results in the presentation of the input.
- **`src/signal/sig_fft.{c,h}`** is the FFT service:
  - real-to-complex and complex-to-real transforms;
  - batched transforms for segment-wise spectra;
  - a plan cache keyed by shape and alignment;
  - `sig_fft_good_size` for transform-friendly padding;
  - an O(n log n) radix-2 + Bluestein fallback for builds without FFTW. Since
    v0.7403, `Fourier`, `InverseFourier`, `ListConvolve` and `ListCorrelate`
    in a `USE_FFTW=0` build use this fallback; they were O(n²) before.
- **`src/signal/sig_poly.{c,h}`** holds machine polynomials in descending
  powers: roots by the balanced companion-matrix eigenvalue method with Newton
  polishing (an Aberth iteration without LAPACK), exactly conjugate-closed for
  real coefficients; polynomials from roots; evaluation; products.
- **The `A_NDFNV` Compile[] opcode** (`src/compile/compile_ndfnv.c`) lowers a
  delegated head that takes several arrays, machine scalars and compile-time
  literals in one call. Its first users are `ListConvolve` and `ListCorrelate`
  with an overhang and a padding, which now compile:
  `Compile[{{k, _Real, 1}, {v, _Real, 1}}, ListConvolve[k, v, {1, -1}, 0.]]`.
  Before, only the two-argument form compiled.
