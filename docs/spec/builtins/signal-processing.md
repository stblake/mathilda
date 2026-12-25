# Signal Processing

Digital signal processing: filtering, windows, spectral estimation,
resampling, peak finding, linear time-invariant (LTI) system models, and IIR
and FIR filter design. The scope is the core routines common to `scipy.signal`
and MATLAB's Signal Processing Toolbox. Each one appears under its standard
name where one exists, and otherwise under a new CamelCase name in
`System``. Implemented in `src/signal/`; the design is in
[`docs/design/signal_processing.md`](../../design/signal_processing.md).

**Precision.** Signal processing is machine precision only. Exact and
arbitrary-precision numbers in the input are numericalised to machine doubles,
so `RecurrenceFilter[{{1, -1/2}, {1}}, {1, 0, 0}]` answers machine reals. Input
with a non-numeric element (a symbol) stays unevaluated. This is deliberate.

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
time is level 1, as in MATLAB's column convention.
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
  Before, only the two-argument form compiled. A literal kernel that mixes
  machine types (`ListConvolve[{0.5, 1, 0.5}, v]`) compiles too, passed as a
  literal: a mixed List literal stays mixed in the interpreter, so it is not a
  compiled vector, and the two-array lowering hands such a call on to this
  table.

## RecurrenceFilter

`RecurrenceFilter[{α, β}, x]` filters `x` with the linear recurrence

```
α0 y[n] + α1 y[n-1] + ... + αp y[n-p] == β0 x[n] + β1 x[n-1] + ... + βq x[n-q]
```

This is `scipy.signal.lfilter(β, α, x)` and MATLAB's `filter(β, α, x)`. Note
that the **denominator comes first**.

- `RecurrenceFilter[{α, β}, x, yinit]` starts from the past outputs
  `yinit = {y[-1], y[-2], ...}`. Values past the filter order are ignored.
  This is equivalent to `lfilter(β, α, x, zi=lfiltic(β, α, yinit))`.
- **Option `Padding`** (default `0`) supplies the input history
  `x[-1], x[-2], ...`. It takes the `ArrayPad` vocabulary: a number,
  `"Fixed"`, `"Periodic"`, `"Reflected"` or `"Reversed"`. With
  `Padding -> None` the result omits the first `q` outputs instead of
  inventing a history.
- **Arrays of any rank** are filtered along each of their levels in turn, as a
  separable filter: `RecurrenceFilter[{{1, -0.5}, {1}}, {{1., 2.}, {3., 4.}}]`
  filters the columns and then the rows. Map over the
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
MATLAB's `filtfilt`; the name is new.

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

These heads are structural: they move elements and do no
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
- `Compile[]` lowers it with the kernel as an array argument, or as a literal
  list (`PolyphaseFilter[{0.5, 1, 0.5}, v, {2, 1}]`), which is handed to the
  filter exactly as the interpreter sees it.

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
"Fourier"]`, because `ArrayResample` has no `"Fourier"` method and
rejects it.

## MedianFilter, MeanFilter on data

`MedianFilter[data, r]` and `MeanFilter[data, r]`, applied to a data array (a
List or an NDArray; an `Image` keeps its image operators), work as follows:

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
wrong for data: `MeanFilter[{1, 2, 3, 4, 5}, 1]` gave `{4/3, …}`; it
is now `{3/2, …}`. scipy's `medfilt` zero-pads instead, so its edge values
differ from both.

## WienerFilter

`WienerFilter[data, r]` is the adaptive Wiener filter of
`scipy.signal.wiener` and MATLAB's `wiener2`, with its own border handling. Over
windows of radius `r` with the border **replicated**:

- `mu` and `s2` are the local mean and variance;
- the noise power `nu` defaults to the mean of the local variances;
- each value becomes `mu + Max[s2 - nu, 0]/s2 (x - mu)`.

`WienerFilter[data, r, nu]` gives the noise power. The radius may be a list
with one radius per level, and data of any rank is accepted. scipy
zero-pads instead, so with an explicit `nu` the two agree away from the
edges. The default `nu` averages the local variances of every window, edge
windows included, so it differs from scipy's and the values differ
throughout.

## AnalyticSignal

`AnalyticSignal[x]` gives the analytic signal `x + I H[x]` of a real signal,
where `H` is the discrete Hilbert transform. It is computed from the
one-sided spectrum: DC (and Nyquist, for an even length) keep weight 1, the
positive frequencies are doubled, and the negative ones are zeroed. This is
`scipy.signal.hilbert` and MATLAB's `hilbert`. `Abs[AnalyticSignal[x]]` is the
envelope, scipy's `envelope` in its simplest form.

- `AnalyticSignal[x, n]` uses an `n`-point transform; the input is
  zero-padded or truncated to fit.
- The result is always complex.
- A complex signal gives `::real`.
- A matrix is time x channels.

## PhaseUnwrap

`PhaseUnwrap[p]` adds multiples of `2 Pi` wherever consecutive phases jump by
more than `Pi`. This is `numpy.unwrap` and MATLAB's `unwrap`. The correction is
computed with numpy's floor-mod; a jump of exactly half a period is resolved
as numpy resolves it.

- `PhaseUnwrap[p, tol]` uses the jump tolerance `tol`. It is never less than
  half the period, which is numpy's rule.
- Option `Period` (default `2 Pi`).
- A matrix is time x channels.

## ChirpZTransform

`ChirpZTransform[x, m, w, a]` evaluates the z-transform of `x` at the `m`
points `a w^-k` of a spiral:

```
X[k] = Sum[x[[n+1]] a^-n w^(n k), {n, 0, Length[x] - 1}],   k = 0 .. m-1
```

This is `scipy.signal.czt` and MATLAB's `czt`.

- **Defaults:** `m = Length[x]`, `w = Exp[-2 Pi I/m]`, `a = 1`, which give the
  DFT with the `-2 Pi I` sign (`Fourier` with `FourierParameters -> {1, -1}`).
- **Algorithm:** Bluestein's algorithm through one FFT convolution of a
  2/3/5/7-smooth length. For the default `w`, the chirp `w^(k^2/2)` is reduced
  mod `2m` before its angle is formed, as scipy does.
- Zooming into a band is `ChirpZTransform[x, m, Exp[-I dw], Exp[I w0]]`.
- The result is always complex.

## Detrend

`Detrend[x]` removes the least-squares straight line from `x`, and
`Detrend[x, n]` the least-squares polynomial of degree `n` (degree 0 removes
the mean). This is `scipy.signal.detrend` and MATLAB's `detrend(x, n)`.

- `Detrend[x, n, {b1, b2, ...}]` fits each segment `[1, b1)`, `[b1, b2)`, …
  on its own. The breakpoints are 1-based positions. This is scipy's `bp`;
  MATLAB instead makes the fit continuous across breakpoints.
- The fit is QR least squares on an abscissa scaled to [-1, 1].
- A matrix is time x channels.

## PolynomialDeconvolve

`PolynomialDeconvolve[b, a]` divides the polynomial `b` by `a`. Both are
coefficient lists in descending powers, and the answer is `{q, r}` with
`b == a*q + r`. This is `scipy.signal.deconvolve` and MATLAB's `deconv`.

- `r` has `Length[b]` entries (leading zeros included), and `q` has
  `Length[b] - Length[a] + 1`.
- The quotient is the impulse response of `b/a`, computed as scipy computes
  it.
- The answer is two vectors of different lengths, so it does not compile
  (exempt in `tools/compile_coverage.py`).

## CovarianceFunction, CorrelationFunction, AbsoluteCorrelationFunction

These are the data forms; the stochastic-process forms are not
implemented. The lags `hspec` are given as:

- `h`: a single lag, giving a number;
- `{hmax}`: lags `0 .. hmax`;
- `{hmin, hmax}` or `{hmin, hmax, dh}`.

The three heads are:

- `CovarianceFunction[x, hspec]` = `(1/n) Sum[(x[t+h] - mu)(x[t] - mu)]`, the
  biased sample autocovariance (MATLAB `xcov(x, 'biased')`).
- `CorrelationFunction[x, hspec]` = the autocovariance divided by its lag-0
  value. Constant data gives `::const`.
- `AbsoluteCorrelationFunction[x, hspec]` = `(1/n) Sum[x[t+h] x[t]]`, without
  removing the mean (MATLAB `xcorr(x, 'biased')`).

A negative lag equals its positive twin, and a lag of `n` or more gives 0. A
few lags are direct sums; many lags come from one FFT (the Wiener–Khinchin
route). The data must be real. Exact data is numericalised. A lag list
compiles; a single lag (scalar answer) does not.

## SavitzkyGolayMatrix

`SavitzkyGolayMatrix[{r}, n]` gives the `2r+1` weights that evaluate, at the
centre of the window, the least-squares polynomial of degree `n` fitted
through the window. `SavitzkyGolayMatrix[{r}, n, d]` gives the weights for
its `d`-th derivative.

- **Order:** the weights are in **correlation order**: `ListCorrelate[k, x]`
  applies them. This is scipy's `savgol_coeffs(2r+1, n, d, use='dot')`.
- **Multiple dimensions:** `{r1, r2, ...}` gives the separable
  multidimensional kernel, the outer product of the 1-D kernels; `d` may be a
  list with one order per level. A single `r` means `{r, r}` (a matrix):
  `SavitzkyGolayMatrix[2, 2]` has centre `(17/35)^2`.
- **Exactness:** each kernel is computed by QR least squares, and the centre
  kernel is made exactly symmetric or antisymmetric, so a zero weight is
  `0.`.
- **Compile:** not compiled, because the rank of its answer is fixed by a
  literal argument.

## SavitzkyGolayFilter

`SavitzkyGolayFilter[x, r, n]` smooths `x` with a Savitzky–Golay filter over
windows of `2r+1` samples and polynomials of degree `n`.
`SavitzkyGolayFilter[x, r, n, d]` gives the `d`-th derivative. This is
`scipy.signal.savgol_filter(x, 2r+1, n, d)` and MATLAB's `sgolayfilt`; the
name is new.

- **Ends:**
  - `Padding -> Automatic` (the default) fits the first and last windows and
    evaluates those polynomials at the end samples, scipy's `mode='interp'`.
  - `"Reflected"` (`'mirror'`), `"Fixed"` (`'nearest'`), `"Periodic"`
    (`'wrap'`) or a number (`'constant'`) extend the signal instead.
- **Derivatives:** `SamplingPeriod -> h` divides a `d`-th derivative by `h^d`
  (scipy's `delta`).
- A matrix is time x channels.

## ArrayResample

`ArrayResample[array, n]` resamples a vector to `n` values by
interpolation. `ArrayResample[array, {n1, n2, ...}]` resamples each level, separably.

- **Lengths:** each `n` may be `Scaled[s]`, which gives `Round[(N - 1) s] + 1`
  values. Every input and output length must be at least 2 (`::dims`).
- **Sample positions:** corner-aligned. Output `k` of `n` lies at input
  coordinate `k (N - 1)/(n - 1)`, so the first and last samples are kept.
- **`Resampling`:**
  - `"Linear"` (the default);
  - `"Nearest"`, which averages the two neighbours at an exact tie;
  - `"Quadratic"` and `"Cubic"`: **interpolating B-splines** of the signal
    extended indefinitely by `Padding`:
    `ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> "Cubic"]` is
    `1.42644…` at 0.5 under the default `Padding -> "Fixed"`, and `1.5558…`
    with `Padding -> 0`. The coefficients come from Unser's recursive
    prefilter over a 40-sample extension; the spline's reach decays as
    `(2 - Sqrt[3])^k`.
- **Other options:** `Padding`: `"Fixed"`, a number, `"Reflected"`,
  `"Periodic"` or `"Reversed"`. Only `Antialiasing -> False` and
  `DataRange -> Automatic` are supported; other values are messages.
- **Types:** machine precision; exact data is numericalised, under `"Linear"`
  too. Complex data is resampled part by part.


## Window functions (Phase 2)

These are the window functions, each a function of `x` on
`[-1/2, 1/2]`, ends included, and 0 outside. Their attributes are `Listable`,
`NumericFunction` and `Protected`.

| Head | Definition on `|x| <= 1/2` | Parameter (default) |
|---|---|---|
| `HammingWindow` | `25/46 + 21/46 Cos[2 Pi x]` | |
| `HannWindow[x, a]` | `a + (1 - a) Cos[2 Pi x]` | `a = 1/2` |
| `BlackmanWindow` | `21/50 + 1/2 Cos[2 Pi x] + 2/25 Cos[4 Pi x]` | |
| `ExactBlackmanWindow` | `(3969 + 4620 Cos[2 Pi x] + 715 Cos[4 Pi x])/9304` | |
| `BlackmanHarrisWindow` | `(35875 + 48829 c1 + 14128 c2 + 1168 c3)/100000` | |
| `BlackmanNuttallWindow` | `(3635819 + 4891775 c1 + 1365995 c2 + 106411 c3)/10^7` | |
| `NuttallWindow` | `(88942 + 121849 c1 + 36058 c2 + 3151 c3)/250000` | |
| `FlatTopWindow` | `(215578947 + 416631580 c1 + 277263158 c2 + 83578947 c3 + 6947368 c4)/10^9` | |
| `KaiserBesselWindow` | `(402 + 498 c1 + 99 c2 + c3)/1000` | |
| `BartlettWindow` | `1 - 2 Abs[x]` | |
| `BartlettHannWindow` | `0.62 - 0.48 Abs[x] + 0.38 Cos[2 Pi x]` | |
| `BohmanWindow` | `(1 - 2 Abs[x]) Cos[2 Pi Abs[x]] + Sin[2 Pi Abs[x]]/Pi` | |
| `ParzenWindow` | `1 - 24 x^2 + 48 Abs[x]^3` (`Abs[x] <= 1/4`), `2 (1 - 2 Abs[x])^3` | |
| `CosineWindow[x, a]` | `Cos[Pi x]^a` | `a = 1` |
| `DirichletWindow` | `1` | |
| `ConnesWindow` | `(1 - 4 x^2)^2` | |
| `WelchWindow` | `1 - 4 x^2` | |
| `LanczosWindow` | `Sin[2 Pi x]/(2 Pi x)` | |
| `PoissonWindow[x, a]` | `Exp[-2 a Abs[x]]` | `a = 3` |
| `HannPoissonWindow[x, a]` | `(1 + Cos[2 Pi x])/2 Exp[-2 a Abs[x]]` | `a = 1` |
| `TukeyWindow[x, a]` | `1` on `Abs[x] <= (1 - a)/2`, then a cosine taper | `a = 2/3` |
| `KaiserWindow[x, a]` | `BesselI[0, a Sqrt[1 - 4 x^2]]/BesselI[0, a]` | `a = 3` |
| `GaussianWindow[x, s]` | `Exp[-x^2/(2 s^2)]` | `s = 3/10` |

(`ck` denotes `Cos[2 k Pi x]`.) `DolphChebyshevWindow` is defined only
through its samples, so it is available as `WindowSequence[{"DolphChebyshev",
dB}, n]`.

- **Machine arguments:** a C helper evaluates the window. The same helper is
  the element-wise ND kernel, which serves packed Lists and NDArrays, and
  through the kernel registry it is also the `Compile[]` lowering at scalar
  and array shapes. Scalar, List, packed, NDArray and Compile therefore agree
  bit for bit. Cosines and sines of `Pi t` reduce their argument exactly, so
  the special points are exact: `HannWindow[0.5]` and `BohmanWindow[0.5]` are
  `0.`.
- **Exact arguments** give exact answers through the closed form:
  `HammingWindow[1/4]` is `25/46`. An **arbitrary-precision** argument is
  taken as its exact dyadic value, evaluated exactly and rounded once at its
  precision. Evaluating the form in MPFR left a cancellation residue at a zero
  of the window (`-1.6*^-55` for `BartlettHannWindow[1/2]`), and the
  evaluator's underflow net routes machine zeros through that path.
- **Other arguments:** symbolic and complex arguments stay unevaluated.
- **Zero values:** the kernels are declared `ndk_declare_zero_is_value`. Zero
  outside the support is a value, not an underflow; under the default lane
  check, every buffer holding one declined.

## WindowSequence

`WindowSequence[wspec, n]` gives `n` window samples, symmetric by default (the
filter-design convention, MATLAB's and `scipy.signal.windows`'s default).
`WindowSequence[wspec, n, "Periodic"]` gives `n + 1` symmetric samples without
the last, the spectral convention for DFT segments (scipy `fftbins=True`).

`wspec` is either

- **a window function** (`HammingWindow`, or `{TukeyWindow, a}`), sampled
  at `x = -1/2 + k/(n - 1)` with the heads' own definitions. `HammingWindow` is
  `25/46 + 21/46 cos`, not `0.54 + 0.46 cos`; or
- **a scipy/MATLAB window name**, with scipy's exact formulas: `"Boxcar"`,
  `"Triangular"`, `"Bartlett"`, `"Hann"`, `"Hamming"` (0.54/0.46),
  `"Blackman"`, `"BlackmanHarris"`, `"Nuttall"`, `"FlatTop"`,
  `"BartlettHann"`, `"Bohman"`, `"Parzen"`, `"Cosine"`, `"Lanczos"`,
  `{"Kaiser", beta}`, `{"Gaussian", sigma}`, `{"Tukey", alpha}`,
  `{"Exponential", tau}`, `{"GeneralHamming", alpha}`,
  `{"GeneralCosine", {a0, a1, ...}}`, `{"DolphChebyshev", dB}` (scipy
  `chebwin`, via an FFT) and `{"Taylor", nbar, sll}` (default
  `{"Taylor", 4, 30}`).

Every name matches scipy, symmetric and periodic, to 1e-15 (chebwin to 1e-12).
`WindowSequence["Hann", n]` compiles with `n` a register.

## KaiserWindowParameters

`KaiserWindowParameters[a, w]` gives `{n, beta}`: the number of taps and the
Kaiser shape of a windowed FIR filter with `a` dB of stopband attenuation and
a transition width `w`, given as a fraction of the Nyquist frequency. This is
`scipy.signal.kaiserord`.

## SquareWave, SawtoothWave, TriangleWave

These are period-1 waves.

- `SquareWave[x]` is `1` on `[0, 1/2)` and `-1` on `[1/2, 1)`, an **exact
  Integer** even for a machine `x`.
- `SawtoothWave[x]` is `x - Floor[x]`.
- `TriangleWave[x]` passes through `0, 1, 0, -1` at `x = 0, 1/4, 1/2, 3/4`.
- `H[{a, b}, x]` rescales to the levels `{a, b}`. A `SquareWave` takes the
  level itself, so `SquareWave[{2, 5}, {0.1, 0.6}]` is `{5, 2}`.
- Exact arguments give exact answers; symbolic and complex arguments stay
  unevaluated.
- The heads are not `Listable` (a List first argument would be
  ambiguous). A List of values maps, and a packed or NDArray buffer runs the
  machine helper in one pass. `SquareWave` of a buffer is an int64 array.

## ChirpSignal, GaussianPulse

**`ChirpSignal[t, {f0, t1, f1}(, method)]`** is the swept cosine of
`scipy.signal.chirp` and MATLAB's `chirp`: the frequency is `f0` at `t = 0`
and `f1` at `t = t1`.

- `method` is `"Linear"` (the default), `"Quadratic"`, `"Logarithmic"` or
  `"Hyperbolic"`.
- `Phase -> phi` is in **radians**. scipy's and MATLAB's `phi` is in degrees.
- `VertexZero -> True` puts the quadratic's vertex at `t = 0`.

**`GaussianPulse[t, fc, bw(, part)]`** is the Gaussian-modulated sinusoid of
`scipy.signal.gausspulse` and MATLAB's `gauspuls`. Its spectrum is
`ReferenceLevel` dB (default `-6`) down at the fractional bandwidth `bw`
around `fc`. `part` is `"InPhase"` (the default), `"Quadrature"` or
`"Envelope"`.

Both are element-wise over a time vector, packed and NDArray-aware, and they
compile at both shapes. A time vector delegates to the builtin (the sweep,
method and options as literals). A machine-scalar `t` lowers to one `OP_KERNN`
whose operand run holds the parameters, planned once at compile time; the
pulse's `fc` and `bw` may be run-time scalars. Every surface evaluates through
the same machine helper, so scalar, List, packed, NDArray and `Compile[]` agree
bit for bit.

## PeriodogramArray

`PeriodogramArray[x, n, d, w]` averages, over the complete
partitions of `x` of length `n` with offset `d` (`Partition[x, n, d]`), the
squared magnitude of the Fourier transform of each windowed partition, scaled
by `n/Total[w^2]`:

```
Mean over segments of  |Fourier[w seg, FourierParameters -> {a, b}]|^2  n / Total[w^2]
```

- **Defaults:** `n = Length[x]`, `d = n`, no window,
  `FourierParameters -> {0, 1}`.
- **The window `w`** is a window function sampled at `-1/2 + k/(n - 1)`, any
  function evaluated there, or a list of `n` weights.
- **Partitions:** incomplete partitions are dropped. A partition longer than
  the data gives `::part`.
- For example, `PeriodogramArray[x, 4, 2, {1., .5, .5, 1.}]` is `19.3`.

## SpectrogramArray

`SpectrogramArray[x, n, d, w]` gives the Fourier transforms of the
windowed partitions of length `n` that start every `d` samples. There are
`Ceiling[Length[x]/d]` rows, and the last ones are padded with the final
sample. The default `FourierParameters` is `{1, -1}`. The
defaults are `n = 2^Round[Log2[Length[x]]/2 + 1]` (half to even) and
`d = Round[n/3]`. The result is always complex.

## CepstrumArray

`CepstrumArray[x]` is the power cepstrum
`Abs[InverseFourier[Log[Abs[Fourier[x]]^2]]]^2`, with
`FourierParameters -> {1, -1}`. A zero spectral bin gives `::zero`.

## WelchSpectrum

`WelchSpectrum[x]` gives `{f, P}`, the frequencies and the averaged modified
periodogram from Welch's method. This is `scipy.signal.welch` and MATLAB's
`pwelch`, with scipy's defaults and scaling.

| Option | Default | Meaning |
|---|---|---|
| `SamplingFrequency` | `1` | `fs` |
| `Window` | `"Hann"` | any `WindowSequence` spec, taken periodic |
| `SegmentLength` | `Automatic` | 256, or the whole signal when shorter; `All` |
| `Overlap` | `Automatic` | half a segment (0 with `SegmentLength -> All`) |
| `FFTLength` | `Automatic` | the segment length |
| `Detrend` | `"Constant"` | `"Linear"`, or `None` |
| `Scaling` | `"Density"` | `/(fs Total[w^2])`; `"Spectrum"`: `/Total[w]^2` |
| `OneSided` | `Automatic` | `True` for real data (the doubled half spectrum) |
| `Average` | `"Mean"` | `"Median"`, with scipy's bias correction |

- **scipy's `periodogram`** is `WelchSpectrum[x, SegmentLength -> All,
  Window -> "Boxcar"]`.
- **Complex data** gives a two-sided spectrum in `fftfreq` order.
- Every option matches scipy to 1e-12.

## FindPeaks, PeakDetect

`FindPeaks[list]` gives `{{position, value}, ...}` for the peaks of `list`.
`FindPeaks[list, σ, s, t]` finds the peaks that **survive Gaussian blurring
up to scale σ**, have sharpness at least `s` and value at least `t`; `s` may
be `{s, σs}` and `t` may be `{t, σt}`, giving the scale each is measured at.
`PeakDetect[list, σ, s, t]` gives 1 at the samples of those peaks (every
sample of a plateau) and 0 elsewhere.

The construction:

- **The blur** is Lindeberg's *discrete* Gaussian, `T(n; t) = e^-t I_n(t)`
  with `t = σ^2`. It is applied incrementally: the kernel is a semigroup, so
  each scale step convolves with a small `T(Δt)`. A sampled Gaussian would kill
  peaks 5–26% earlier.
- **Tracking:** every local maximum of the data (a plateau at its midpoint)
  is followed up the scales by hill-climbing on the blurred data. When two
  reach the same maximum, the one nearer it survives.
- **Sharpness** is minus the second difference of the blurred data at the
  peak's tracked position at scale `σs` (default `σ`).
- **The value threshold** compares the blurred value at scale `σt` (default 0,
  which is the data's own value). It is inclusive.
- **Default:** `σ = 2/3`.
- scipy's `find_peaks` selection options (`Height`, `Threshold`, `Distance`,
  `Prominence`, `Width`, `PlateauSize`) belong to `SignalPeaks` (below), not to
  `FindPeaks`, whose arguments are the scale-space `σ`, `s` and `t`.
- **Output:** positions and values are the **original** peak's. A plateau
  reports its midpoint (`5/2`), exact data reports exact values, and the ends
  are reflected.

At `σ = 0` everything is exact. Positions are tracked on the sample grid, not
continuously, so at `σ > 0` a sharpness cut near its threshold is good to about 1%.

## SignalPeaks, PeakProminences, PeakWidths

These are scipy's peak tools under new names. They implement scipy's
algorithm and are independent of the scale space of `FindPeaks`.

- `SignalPeaks[x, opts]` is `scipy.signal.find_peaks`. It finds interior local
  maxima (a plateau reports its middle sample, `floor((left+right)/2)`) and
  filters them in scipy's order by the options below. Each takes a minimum or
  `{min, max}`:
  - `PlateauSize`, `Height`, `Threshold` (the vertical distance to both
    neighbours);
  - `Distance` (the tallest peak wins);
  - `Prominence` (with `WindowLength`);
  - `Width` (at `RelativeHeight`, default 0.5).
  
  It gives `{{position, value}, ...}`, 1-based.
- `PeakProminences[x, peaks(, wlen)]` gives `{prominences, leftBases,
  rightBases}` (scipy `peak_prominences`); the three are packed vectors (the
  bases integer).
- `PeakWidths[x, peaks(, rel)]` gives `{widths, heights, left, right}`, the
  interpolated crossings of `x[p] - rel prominence` (scipy `peak_widths`).

Positions throughout are 1-based. Every option matches scipy exactly.

## ShortTimeFourier, InverseShortTimeFourier

`ShortTimeFourier[x, n, d, w]` gives a `ShortTimeFourierData` object. Its
`"Data"` is `SpectrogramArray[x, n, d, w]`, with the same partitions, padding
and defaults (the rows agree element for element). Its properties are read
as `obj["Data"]`, `obj["PartitionSize"]`, `obj["PartitionOffset"]`,
`obj["SmoothingWindow"]`, `obj["PartitionPadding"]`, `obj["SampleRate"]`,
`obj["FourierParameters"]` and `obj["DataType"]`; `obj["Properties"]` lists
them.

`InverseShortTimeFourier[stfd]` overlap-adds the inverse transforms of the
rows, giving `(rows - 1) d + n` samples. There is **no** window
normalisation, so a windowed transform comes back windowed. scipy's `istft`
instead divides by the summed squared window, which reconstructs exactly for
a COLA window.

Neither head compiles: one answers an object and the other takes one.

## LTI models: TransferFunctionModel, StateSpaceModel

Models are containers in the forms below. Their coefficients may be symbolic. The
algebra lives in the package `src/internal/SignalLTI.m`, which is read on the
first call of a model head.

A SISO transfer function with machine coefficients is handled in C instead,
without expanding it. Its numerator and denominator are read as products of
factors, as the design heads write them, and each factor is rooted on its
own, so a repeated root such as the 8-fold zero of a discretised Butterworth
design stays exact. A model in zero-pole-gain form is read directly. This
covers the coefficients behind the numeric heads, `ZeroPoleGain`,
`TransferFunctionPoles` and `TransferFunctionZeros` of an inexact model, the
bilinear `ToDiscreteTimeModel` (answered in factored form), and
`ToSecondOrderSections`.

| Form | Meaning |
|---|---|
| `TransferFunctionModel[expr, s]` | a rational function of `s`, or a matrix of them; normal form `{{{num..}}, den}` with a common denominator |
| `TransferFunctionModel[{num, den}, s]` | the normal form itself |
| `TransferFunctionModel[{z, p, k}, s, "ZeroPoleGain"]` | zeros, poles and gains, kept as given |
| `TransferFunctionModel[ssm]` | `c (s I - a)^-1 b + d`, in `\[FormalS]` (or `\[FormalZ]` for a discrete model) |
| `StateSpaceModel[{a, b, c, d}]`, `StateSpaceModel[{a, b, c}]` | state space; `d` defaults to zeros |
| `StateSpaceModel[tfm]` | the controllable canonical realisation (`(s+2)/(s^2+3s+1)` → `{{{0,1},{-1,-3}},{{0},{1}},{{2,1}},{{0}}}`) |

`SamplingPeriod -> tau` makes a model discrete-time. `sys[x]` gives the
transfer-function matrix at `x`, exactly for exact `x`.

- `TransferFunctionPoles[sys]` and `TransferFunctionZeros[sys]` give a
  matrix of root lists, exact where `Solve` is.
- `ZeroPoleGain[sys]` (**new**; scipy `tf2zpk`, MATLAB `tf2zp`) gives
  `{zeros, poles, gain}` of a SISO model. The gain is the ratio of the leading
  coefficients.
- `ToDiscreteTimeModel[sys, tau(, z), Method -> m]` (scipy
  `cont2discrete`, MATLAB `c2d`). The methods:
  - `"BilinearTransform"` (the default; `{"BilinearTransform",
    "CriticalFrequency" -> w}` prewarps);
  - `"ZeroOrderHold"`, `"FirstOrderHold"` and `"ImpulseInvariant"`, by block
    matrix exponentials, as scipy;
  - `"ForwardRectangularRule"`, `"BackwardRectangularRule"`,
    `"ZeroPoleMapping"`.

  A state-space model stays in state space under the hold methods.
- `ToContinuousTimeModel[sys(, s), Method -> m]` inverts the bilinear
  and rectangular rules.

### FrequencyResponse, GroupDelay, OutputResponse

These are machine heads. They take the SISO model's coefficients once per
call and run in C:

- `FrequencyResponse[sys, {w..}]` (**new**; scipy `freqs`/`freqz`) is
  `H(I w)`, or `H(E^(I w tau))` for a discrete model.
  `FrequencyResponse[sys, n]` samples `n` frequencies on `[0, Pi/tau)`, as
  `freqz(worN=n)`.
- `GroupDelay[sys, ...]` (**new**; scipy `group_delay`) is `-d arg H / d w`,
  for continuous models too.
- `OutputResponse[sys, u]` (scipy `dlsim`) drives a discrete-time SISO
  model from rest with the sequence `u`, giving `{{y..}}`.
- `RecurrenceFilter[sys, x]` and `ZeroPhaseFilter[sys, x]` accept a
  discrete-time model in place of `{a, b}`.

scipy's `freqz(b, a)` reads `b` and `a` in powers of `z^-1`, so its system is
`TransferFunctionModel[Sum[b[[k]] z^(n-k)]/Sum[a[[k]] z^(n-k)], z,
SamplingPeriod -> 1]` with the two lists padded to one length `n`. The
`lti`/`dlsim` forms are in descending powers of `z`.

All three heads are `AWARE` and compile when the model is a literal (`'k'`). A
symbolic model stays unevaluated.

## IIR filter design

`ButterworthFilterModel`, `Chebyshev1FilterModel`, `Chebyshev2FilterModel`,
`EllipticFilterModel` and `BesselFilterModel` give analog
`TransferFunctionModel`s. They take these specifications:

| spec | design |
|---|---|
| `n`, `{n, wc}` | lowpass of order `n`, -3 dB at `wc` (default 1) |
| `{"Lowpass" \| "Highpass", n, wc}` | |
| `{"Bandpass" \| "Bandstop", n, {w1, w2}}` | prototype of order `n` transformed with centre `Sqrt[w1 w2]` and width `w2 - w1` |
| `{"Lowpass", {wp, ws}, {ap, as}}` | least order meeting passband attenuation `ap` and stopband attenuation `as` (dB): scipy `buttord`/`cheb1ord`/`cheb2ord`/`ellipord`, passband met exactly |
| `{"Highpass", {ws, wp}, {as, ap}}` | |
| `{"Bandpass", {ws1, wp1, wp2, ws2}, {as, ap}}` | |
| `{"Bandstop", {wp1, ws1, ws2, wp2}, {ap, as}}` | the bandstop forms centre the band on the stopband edges, which they meet exactly |

The defaults:
- In every family, `wc` is the -3 dB frequency.
- Chebyshev I and elliptic designs have a 3.0103 dB passband ripple
  (`epsilon = 1`).
- Chebyshev II and elliptic designs have a stopband gain of `1 - 1/Sqrt[2]`
  (`20 Log10[2 + Sqrt[2]]` dB).
- Bessel designs are magnitude-normalised (scipy `norm='mag'`). A Bessel
  lowpass has the form `c0/theta_n(w s/wc)`, expanded.

Each design is a port of scipy's algorithm:
- prototypes `buttap`, `cheb1ap`, `cheb2ap`, `ellipap` (degree equation,
  Landen inverse) and `besselap`;
- transforms `lp2lp_zpk` … `lp2bs_zpk`.

The models are factored into real linear and quadratic factors. For the odd
orders of the ripple families the DC gain is +1.

For a digital filter, discretise the design, e.g.
`ToDiscreteTimeModel[ButterworthFilterModel[{4, wc}], 1, z, Method ->
{"BilinearTransform", "CriticalFrequency" -> wc}]`, then take
`ToSecondOrderSections` of the result.

### Notch, peak and comb designs (new)

- `NotchFilterModel[{w0, Q}]` is scipy `iirnotch`.
- `PeakFilterModel[{w0, Q}]` is `iirpeak`.
- `CombFilterModel[{w0, Q}]` and `CombFilterModel[{"Peak", w0, Q}]` are
  `iircomb` with `pass_zero=False`; `2 Pi/w0` must be an integer.

Each gives a digital model with `SamplingPeriod -> 1`, `w0` in radians per
sample. scipy's `w0` normalised to Nyquist is `w0/Pi`.

### SecondOrderSections, ToSecondOrderSections (new)

`SecondOrderSections[m, SamplingPeriod -> tau]` holds scipy's `sos` matrix,
with rows `{b0, b1, b2, a0, a1, a2}`.
- `ToSecondOrderSections[sys]` converts a discrete SISO model, as scipy
  `tf2sos`/`zpk2sos` with pairing `'nearest'`.
- `RecurrenceFilter[sos, x]` is `sosfilt`.
- `ZeroPhaseFilter[sos, x, Padding -> ..., PaddingSize -> ...]` is
  `sosfiltfilt`, with default padding `3 (2 nsec + 1 - ...)`.
- `FrequencyResponse[sos, ...]` and `GroupDelay[sos, ...]` evaluate section by
  section, as `sosfreqz`, without expanding.
- `TransferFunctionModel[sos]` is the cascade as one transfer function.

### Decimate (new; scipy decimate, MATLAB decimate)

`Decimate[x, q]` filters with an order 8 Chebyshev I filter (0.05 dB ripple,
cutoff `0.8/q` of Nyquist) applied with `sosfiltfilt`, then keeps every q-th
sample. `Decimate[x, q, n]` sets the order. `Method -> "FIR"` uses a
Hamming-window FIR of order `20 q` through `resample_poly`. Rank-2 data is
time × channels. `Decimate` is `AWARE` and compiles.

## FIR design

### LowpassFilter, HighpassFilter, BandpassFilter, BandstopFilter

`LowpassFilter[data, wc(, n(, wfun))]` and the others filter data with a
length-`n` windowed-sinc kernel. Frequencies are in radians per sample,
divided by `SampleRate` when it is given. The construction:

- **Kernel.** The ideal response at `t = k - (n-1)/2`:
  - lowpass `sin(wc t)/(Pi t)`;
  - highpass `(sin(Pi t) - sin(wc t))/(Pi t)`;
  - bandpass `(sin(w2 t) - sin(w1 t))/(Pi t)`;
  - bandstop as `sin(Pi t) -` the bandpass numerator.

  It is multiplied by `wfun[k/(n-1) - 1/2]` (default `HammingWindow`, the
  25/46 Hamming). A lowpass kernel is normalised to unit DC gain; the others
  are not. `wfun` may also be a function or the list of `n` window values.
- **Default length.** `2 h + 1` with `h = Round[Pi/d]`, one more when that is
  odd and `Pi/d >= h`. `d` is the distance of the band edges from 0, Pi and
  each other. The length is never more than the data length.
- **Alignment.** Output `k` uses samples `k - Floor[n/2] ...`, so an even
  kernel is half a sample late.
- **Padding.** `"Fixed"` (edge replication, the default), `"Reflected"`
  (without repeating the edge), `"Periodic"`, a constant, or `None` (only the
  fully overlapped part).
- **Arrays** of any rank are filtered separably along every level.
- A lowpass cutoff `>= Pi` returns the data.

### Kernels

| Head | scipy | Notes |
|---|---|---|
| `LeastSquaresFilterKernel[{"Lowpass" \| "Highpass", wc}, n]`, `[{"Bandpass" \| "Bandstop", {w1, w2}}, n]` | `firls` without a transition band | the truncated ideal response |
| `LeastSquaresFilterKernel[{{{a1, b1}, ...}, {g1, ...}, {wt1, ...}}, n]` | `firls` | multiband, `n` odd, a gain may be `{start, end}` (linear) |
| `EquirippleFilterKernel[{{{a1, b1}, ...}, {g1, ...}(, {wt1, ...})}, n]` | `remez` | Parks-McClellan (the Janovetz Remez exchange scipy uses, grid density 16) |
| `WindowedFilterKernel[{"Lowpass", wc} \| ..., n(, w)]` (new) | `firwin` | scaled to unit passband gain; `w` any `WindowSequence` spec, default `"Hamming"` (0.54/0.46) |
| `FrequencySamplingFilterKernel[{{f1, ...}, {g1, ...}}, n(, w)]` (new) | `firwin2` | `0 = f1 <= ... <= fk = Pi`; `None` for no window |
| `MinimumPhaseKernel[h, Method -> "Homomorphic" \| "Hilbert"]` (new) | `minimum_phase` | homomorphic agrees to rounding |

The Hilbert method of `MinimumPhaseKernel` is ill-conditioned. The bin that
attains the minimum of the zero-phase response becomes `log 1e-10`, and for a
real kernel the minimum is attained by a symmetric pair of bins. scipy's
answer therefore depends on which of the two its FFT happens to make exact, at
the 1e-4 level. Mathilda symmetrises the response first, which makes the
answer deterministic; it agrees with scipy to about 1e-4.

The band filters and `MinimumPhaseKernel` are `AWARE` and compile.

## Advanced spectral estimation

| Head | scipy / MATLAB | Result |
|---|---|---|
| `CrossSpectralDensity[x, y, opts]` (new) | `csd` / `cpsd` | `{f, Pxy}`, `Pxy` = mean of `Conjugate[X] Y`: a real and a complex vector. The options of `WelchSpectrum`; the shorter signal is zero-padded; `Average -> "Median"` takes the medians of the real and imaginary parts. |
| `SpectralCoherence[x, y, opts]` (new) | `coherence` / `mscohere` | `{f, |Pxy|^2/(Pxx Pyy)}`. The options of `WelchSpectrum` but `Scaling`, `OneSided` and `Average`. |
| `LombScarglePeriodogram[t, y, w, opts]` (new) | `lombscargle` (1.17) / `plomb` | the generalised periodogram at angular frequencies `w`. `Normalization -> "Power"` (N/4 times the fit power), `"Normalize"` or `"Amplitude"` (complex); `Weights`; `FloatingMean -> True`. |
| `SlepianSequences[n, nw, k]` (new) | `windows.dpss` / `dpss` | `k x n` unit-energy Slepian tapers; `..., "Ratios"]` adds the concentration ratios. |
| `WindowSequence[{"DPSS", nw}, n]` | `windows.dpss(n, nw)` | the first taper, `norm='approximate'` |
| `MultitaperSpectrum[x, nw, opts]` (new) | `pmtm` | `{f, P}` with `2 nw - 1` tapers; `Method -> "Adaptive"` (Thomson's iterative weights, MATLAB's), `"Eigenvalue"` or `"Unity"`; `"Tapers"`, `SamplingFrequency`, `FFTLength` (default the signal length). |
| `ComplexCepstrum[x(, n)]` (new) | `cceps` | `{xhat, nd}`: phase unwrapped and the linear phase of `nd` samples removed |
| `InverseComplexCepstrum[xhat, nd]` (new) | `icceps` | the signal |

The tapers come from the symmetric tridiagonal eigenproblem of Percival and
Walden, solved in-tree by Sturm bisection and inverse iteration (no LAPACK).
They use scipy's sign conventions: symmetric tapers have a positive sum, and
antisymmetric tapers start with a positive lobe.
`CrossSpectralDensity` and `ComplexCepstrum` answer pairs of unlike elements,
so they are exempt from `Compile`. The others compile.

## System identification and partial fractions

| Head | scipy / MATLAB | Result |
|---|---|---|
| `TransferFunctionResidues[sys]` (new) | `residue` / `residuez` | `{r, p, k}`, details below |
| `TransferFunctionModel[{"Residues", r, p, k}, s(, SamplingPeriod -> tau)]` | `invres` / `invresz` | the model back |
| `LevinsonDurbin[r, p]` (new) | `levinson` | `{a, e, k}`: predictor `{1, a1, ..., ap}`, prediction error, reflection coefficients |
| `LinearPredictionCoefficients[x, p, Method -> m]` (new) | `lpc`/`aryule`, `arburg`, `arcov` | `{a, e}`; methods `"Autocorrelation"` (the biased autocorrelation through Levinson), `"Burg"`, `"Covariance"` |
| `PronyFit[h, {nb, na}]` (new) | `prony`; `stmcb` with `Method -> "SteiglitzMcBride"` (five iterations) | a discrete model fitted to the impulse response |
| `FrequencyResponseFit[{w, h}, {nb, na}]` (new) | `invfreqz`; `invfreqs` with `SamplingPeriod -> None` | an equation-error fit of a frequency response |

`TransferFunctionResidues` details:
- Poles are sorted by magnitude. Poles within 1e-3 of each other are merged
  (averaged), and a repeated pole's residues come in increasing powers.
- A discrete model expands in `1/(1 - p z^-1)`, with `k` in powers of `z^-1`.
- The port keeps numpy `polydiv`'s stripping of leading remainder terms
  below 1e-8.

`FrequencyResponseFit` solves the normal equations by LU with partial
pivoting, as MATLAB's `R\Vd` does. Its columns are powers of the frequency,
which a rank-revealing least-squares solve misjudges.

## B-spline filters (scipy)

| Head | scipy | Notes |
|---|---|---|
| `SplineFilterCoefficients[x, "Cubic" \| "Quadratic" \| {"Cubic", lambda}]` (new) | `cspline1d`, `qspline1d`; `cspline2d`, `qspline2d` for a matrix | B-spline coefficients under mirror-symmetric boundaries; `lambda > 0` smooths |
| `SplineFilterEvaluate[c, xs, "Cubic" \| "Quadratic" \| {kind, dx, x0}]` (new) | `cspline1d_eval`, `qspline1d_eval` | mirrored outside the knots |
| `SplineSmoothingFilter[m(, lambda)]` (new) | `spline_filter` | `cspline2d`, then `[1, 4, 1]/6` along both levels with half-sample symmetric edges; scipy rounds that kernel to single precision (1.4e-7) |
| `SymmetricRecurrenceFilter[x, {"FirstOrder", c0, z1} \| {"SecondOrder", r, w}]` (new) | `symiirorder1`, `symiirorder2` | the boundary sums of scipy's C layer; `Tolerance` defaults to 1e-11, its C default for doubles (cspline2d / qspline2d pass 1e-6) |
| `GaussianSpline[x, n]` (new) | `gauss_spline` | `Sqrt[6/((n + 1) Pi)] E^(-6 x^2/(n + 1))`; Listable, exact for exact input, a machine kernel otherwise |

scipy's second-order backward initial sums compare the squared term with the
precision itself, while its forward sums compare with the precision squared.
Mathilda reproduces that asymmetry, so the sums stop where scipy's do. Data
too short for a sum to converge give `::conv`, where scipy raises its "did
not converge" error.
