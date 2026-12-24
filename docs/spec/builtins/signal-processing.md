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

## RecurrenceFilter

`RecurrenceFilter[{α, β}, x]` filters `x` with the linear recurrence

```
α0 y[n] + α1 y[n-1] + ... + αp y[n-p] == β0 x[n] + β1 x[n-1] + ... + βq x[n-q]
```

This is `scipy.signal.lfilter(β, α, x)` and MATLAB's `filter(β, α, x)`. Note
that the **denominator comes first**, as in WL.

- `RecurrenceFilter[{α, β}, x, yinit]` starts from the past outputs
  `yinit = {y[-1], y[-2], ...}`. Values past the filter order are ignored.
  This is equivalent to `lfilter(β, α, x, zi=lfiltic(β, α, yinit))`.
- **Option `Padding`** (default `0`) supplies the input history
  `x[-1], x[-2], ...`. It takes WL's `ArrayPad` vocabulary: a number,
  `"Fixed"`, `"Periodic"`, `"Reflected"` or `"Reversed"`. With
  `Padding -> None` the result omits the first `q` outputs instead of
  inventing a history.
- **Arrays of any rank** are filtered along each of their levels in turn, as a
  separable filter: `RecurrenceFilter[{{1, -0.5}, {1}}, {{1., 2.}, {3., 4.}}]`
  filters the columns and then the rows. This is WL's behaviour. Map over the
  rows to filter channels independently.
- **Types:** complex coefficients, data or initial values give a complex
  result. Exact input is numericalised (machine precision only). Symbolic
  input stays unevaluated.
- **Algorithm:** transposed direct form II, with the arithmetic in
  `scipy.signal.lfilter`'s order, so the results agree with scipy to the last
  bit. Orders 1 and 2 are unrolled. A pure FIR (`α` of length 1) runs as a
  valid-mode convolution, which switches to overlap-save FFTs for long
  kernels.
- **Messages:** `RecurrenceFilter::coeff` (not a pair of non-empty vectors, or
  `α0 == 0`), `::data` (data not an array), `::init` (`yinit` not a list),
  `::pad` (bad `Padding`).
- Attributes `Protected`. Packed, NDArray and `Compile[]` surfaces:
  `RecurrenceFilter[{a, b}, x]`, `[{a, b}, x, y]` and the `Padding` form all
  compile, for rank-1 and rank-2 data.

```
In:  RecurrenceFilter[{{1, -1/2}, {1}}, {1, 0, 0, 0}]
Out: {1., 0.5, 0.25, 0.125}
In:  RecurrenceFilter[{{1, -1/2, 1/4}, {1}}, {1, 0, 0}, {10, 20}]
Out: {1., -2., -1.25}
In:  RecurrenceFilter[{{1, -1/2}, {1, 1}}, {1, 2, 3}, Padding -> "Periodic"]
Out: {4., 5., 7.5}
```

## ZeroPhaseFilter

`ZeroPhaseFilter[{α, β}, x]` filters `x` forward and then backward with the
recurrence filter `{α, β}`. The phase responses cancel, so the result has zero
phase, and the magnitude response is squared. This is scipy's `filtfilt` and
MATLAB's `filtfilt`; the name is new, because WL has no such function.

| Option | Default | Meaning |
|---|---|---|
| `Padding` | `"Odd"` | The end extension: `"Odd"` (`2 x[0] - x[k]`, scipy's `padtype="odd"`), `"Reflected"` (`"even"`), `"Fixed"` (`"constant"`), or `None`. |
| `PaddingSize` | `Automatic` | `3 Max[Length[α], Length[β]]`, as scipy's `padlen`. |
| `Method` | `Automatic` | `"Padding"` (the above), or `"Gustafsson"` for Gustafsson's optimal initial conditions (scipy `method="gust"`; real coefficients only). |
| `ImpulseResponseLength` | `Automatic` | For `"Gustafsson"`: solve only for the signal's ends (scipy's `irlen`). |

- **Initial states:** with padding, each pass starts from the filter's steady
  state (`lfilter_zi`), scaled by the first sample that pass sees.
- **Matrices:** a matrix is time x channels, and each column is filtered.
- **Types:** complex coefficients or data give a complex result.
- **Messages:** `ZeroPhaseFilter::coeff`; `::len` (the signal is not longer
  than the padding); `::optx` (an invalid option); `::zi` (the filter has a
  pole at z = 1, so it has no steady state); `::gust` and `::gustls`.
- Attributes `Protected`. All surfaces; compiles as `ZeroPhaseFilter[{a, b}, x]`
  with up to three option rules.

## Downsample, Upsample

These are the WL heads. They are structural: they move elements and do no
arithmetic, so any element type works, and exact or symbolic data stays exact.

- `Downsample[array, n]` keeps every `n`-th element, starting with the first;
  `Downsample[array, n, k]` starts with the `k`-th.
- `Upsample[array, n]` inserts `n - 1` zeros after each element;
  `Upsample[array, n, k]` places each element at position `k` of its block.
  The zero is `0.` when every element is an approximate number, and `0`
  otherwise.
- `n` and `k` may be lists, one per level. A single value applies to every
  level of a rectangular array, so `Downsample[{{1,2,3},{4,5,6},{7,8,9}}, 2]`
  is `{{1, 3}, {7, 9}}`.
- An offset outside `1 .. n` is an error (`::offset`).
- A packed or NDArray buffer of any dtype is copied without unpacking, and an
  int64 buffer stays exact (both heads are `INT64_OK`). Both compile as
  `H[v, n]`, `H[v, n, k]`, or with literal per-level lists.

## PolyphaseFilter

`PolyphaseFilter[h, x, {p, q}]` upsamples `x` by `p`, filters it with the FIR
kernel `h` and downsamples by `q`, all in one polyphase pass. Each output
costs about `Length[h]/p` multiply-adds. This is `scipy.signal.upfirdn(h, x,
p, q)` and MATLAB's `upfirdn`.

- The result has `Floor[((Length[x] - 1) p + Length[h] - 1)/q] + 1` samples.
- A matrix `x` is time x channels.
- Complex `h` or `x` gives a complex result.

## RationalResample

`RationalResample[x, {p, q}]` resamples `x` by the factor `p/q` and returns
`Ceiling[Length[x] p/q]` samples. This is `scipy.signal.resample_poly(x, p, q)`
with its defaults:

- the factor is reduced by its gcd;
- the anti-aliasing filter is a Kaiser-windowed (β = 5) low-pass FIR of
  `20 Max[p, q] + 1` taps at cutoff `1/Max[p, q]`, scaled by `p`;
- the edges are zero-padded;
- the work is done by `PolyphaseFilter` with the output centred.

MATLAB's `resample` designs a different filter (`firls` with a Kaiser window),
so its values differ slightly.

## FourierResample

`FourierResample[x, n]` resamples `x` to `n` samples by zero-padding or
truncating its discrete Fourier transform. The signal is treated as periodic.
This is `scipy.signal.resample(x, n)` and MATLAB's `interpft`.

- When the shorter length is even, its Nyquist bin is split (upsampling) or
  folded (downsampling) as scipy does.
- A real `x` uses real-to-complex transforms.
- A matrix `x` is time x channels.

This head is new. It replaces the plan's `ArrayResample[..., Resampling ->
"Fourier"]`, because WL's `ArrayResample` has no `"Fourier"` method and
rejects it.

## MedianFilter, MeanFilter on data

`MedianFilter[data, r]` and `MeanFilter[data, r]`, applied to a data array (a
List or an NDArray; an `Image` keeps its image operators), follow WL:

- **Edges:** the window is the box of radius `r` intersected with the array,
  so it **shrinks at the edges** instead of padding.
  `MedianFilter[{1, 5, 2, 8, 3, 9, 4}, 1]` is `{3, 2, 5, 3, 8, 4, 13/2}`;
  the first window is `{1, 5}`.
- **Radius:** a nonnegative integer, or a list with one radius per level. Any
  rank.
- **Exact data** gives exact answers: an even window's median is the exact
  midpoint, and a mean is a `Rational`.
- **Machine data** runs on buffers:
  - the 1-D median uses a sorted sliding window;
  - higher ranks use quickselect;
  - the mean uses separable box sums.
- A non-integer radius gives `::bdrad`. A complex `MedianFilter` stays
  unevaluated, since complex numbers have no order.

Before v0.7406 these heads replicated the border, as an image does. That was
wrong for data: `MeanFilter[{1, 2, 3, 4, 5}, 1]` gave `{4/3, …}` where WL
gives `{3/2, …}`. scipy's `medfilt` zero-pads instead, so its edge values
differ from both.

## WienerFilter

`WienerFilter[data, r]` (WL) is the adaptive Wiener filter of
`scipy.signal.wiener` and MATLAB's `wiener2`, with WL's border handling. Over
windows of radius `r` with the border **replicated**:

- `mu` and `s2` are the local mean and variance;
- the noise power `nu` defaults to the mean of the local variances;
- each value becomes `mu + Max[s2 - nu, 0]/s2 (x - mu)`.

`WienerFilter[data, r, nu]` gives the noise power. The radius may be a list
with one radius per level, and data of any rank is accepted. scipy
zero-pads, so its values differ near the edges.
