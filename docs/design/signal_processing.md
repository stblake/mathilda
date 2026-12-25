# Signal processing: design

The signal-processing subsystem (`src/signal/`) implements the core routines of
`scipy.signal` and MATLAB's Signal Processing Toolbox. The user-facing reference
is [`docs/spec/builtins/signal-processing.md`](../spec/builtins/signal-processing.md).
This document records the decisions that shape the code.

## Decisions (user, 2026-12-24)

- **Names.** A head keeps its standard name where one exists
  (`RecurrenceFilter`, `HammingWindow`, `PeriodogramArray`,
  `ButterworthFilterModel`, ...). Otherwise it gets a new CamelCase
  name in `System`` (`ZeroPhaseFilter`, `PolyphaseFilter`, `WelchSpectrum`,
  ...).
- **LTI objects.** `TransferFunctionModel` and `StateSpaceModel` are in scope,
  continuous and discrete (`SamplingPeriod`), together with
  `SecondOrderSections`. A full control-systems layer (connections, plots) is
  not.
- **Precision.** Machine precision only. Exact input is numericalised;
  symbolic input stays unevaluated. There are no MPFR kernels.

## Three layers per head

1. **Kernel.** A C function on raw buffers (`const double*`, or interleaved
   (re, im) doubles), with explicit lengths and strides. It never touches an
   `Expr`. A complex arm is written as a separate re/im loop, without
   `<complex.h>`, per the C99 portability rules.
2. **Adapter.** The builtin's adapter does four things in order:
   - parse the arguments and options, returning `NULL` for symbolic input so
     the call stays unevaluated;
   - read the data with `sig_buf_ingest`;
   - run the kernel;
   - build the answer with `sig_emit`, which inherits the input's presentation
     and packs fresh results by the producer rule.
   
   A visible `NDArray` argument is never left unevaluated. The heads go on
   `AWARE` in `src/pack.c` and not on `INT64_OK`, because every result is
   real; an int64 buffer is widened during ingest.
3. **Compile delegate.** Either the builtin itself or a silent wrapper,
   registered by one row in `src/signal/signal_compile_rows.h`. That file is
   included into the `A_NDFNV` table of `src/compile/compile_ndfnv.c`.

An element-wise head (a window function, a waveform) instead has a machine
helper `double f(double[, params])`. That helper backs the ND kernel
(`REG_U`/`REG_B`), the `Compile[]` scalar lowering and the scalar REPL path,
so all surfaces agree bit for bit.

## Element types and presentation

A result's element type depends only on the operation, never on the data. The
interpreter, a packed array and a statically typed `Compile[]` register must
all agree on it, and a data-dependent collapse (the way `Fourier` returns real
for a real-symmetric input) would let them disagree. A result for a plain List
input is a packed List when it is at least `pack_min_elements()` long, and a
plain List of boxed numbers otherwise. That is the rule every List producer
follows, so the choice is never visible.

## The `A_NDFNV` opcode

The older delegation tables fit only a few call shapes:

- `ND_FNS`: one array plus trailing integers.
- `ND_FN2S`: exactly two arrays.

The signal heads take coefficient pairs (`RecurrenceFilter[{a, b}, x]`, which
is ragged and so cannot be one tensor), several arrays, machine scalars and
literal specs (`{p, q}`, `"Hann"`, option rules). The compilable subset is a
cliff: one head that cannot be lowered sends the whole body to the
interpreter. Without a general opcode, all of these heads would have ended up
in a `BASELINE` list.

`A_NDFNV` (kind `K_ARANGE`) reads three things:

- a run of `flags` scalar registers starting at `a`;
- a run of consecutive owned array registers starting at `b`;
- a program-owned `NdFnVSite` in `imm.p`. The site records, per argument,
  where the value comes from (the array run, the scalar run, or an evaluated
  compile-time literal) and the result type it promised.

The VM rebuilds the call and runs the delegate under a Quiet frame. The
interpreter reports any diagnostic once, after a decline, and a Check outside
the call does not see the silenced one. The VM then checks the returned
array's dtype and rank against the promise.

The emitter keeps the array bank in LIFO order:

- A temp operand is already in the next slot of the run.
- A borrowed operand (an argument) is given an owned reference by `A_RETAIN`,
  which only bumps a refcount.
- After the call, the run is freed and the result is slid down to the base of
  the run.

A literal (`'k'`) is any argument that uses none of the body's arguments,
locals or slots. It is evaluated once, at compile time.

A head whose array rows take a literal (a sweep, a part, options) has no ND
kernel for its scalar shape, because the kernel registry holds bare
`double f(double[, double])` helpers. `ChirpSignal` and `GaussianPulse` at a
machine-scalar `t` use the *scalar rows* of `signal_compile_rows.h`
(`SIGNAL_PKERN_ROWS`) instead:
- a planner (`sig_chirp_run`, `sig_gausspulse_run`) reads the call, with the
  literals evaluated and a placeholder in each run-time slot, through the
  builtin's own argument parser, under a Quiet frame. It fills the parameter
  prefix of an `OP_KERNN` operand run and says which argument fills each
  run-time slot. A literal the builtin rejects makes it decline, so the call
  stays with the interpreter, which reports it;
- the kernel (`sig_chirp_kernn`, `sig_gausspulse_kernn`) evaluates through the
  value function the builtin's scalar and buffer paths call, so the compiled
  value is the interpreter's bit for bit;
- inside a strip-mined loop the time is a tile, and the same run lowers to
  `OP_VKERNN_R`.

A literal array operand that does not type as a compiled vector, such as the
kernel `{0.5, 1, 0.5}` (a mixed List literal stays mixed in the interpreter, so
it is no compiled array), is passed as a `'k'` literal through rows like
`PolyphaseFilter`'s `"kvk"`, as `RecurrenceFilter`'s literal coefficient pair
(`"kv"`) always was.

`compiled_function_fallback_count()` counts how many calls the interpreter
answered. A test reads it before and after a compiled call to prove the
compiled path ran, because a fallback is silent and equal answers alone do not
show it.

## FFT service

`sig_fft` caches FFTW plans keyed by kind, size, batch, strides,
in-placeness and SIMD alignment. That is everything FFTW's new-array execute
requires to match. Plans are built on the caller's own buffers with
`FFTW_ESTIMATE`, which never reads or writes them. `Fourier` deliberately does
not cache, because planning 2^20 points costs 0.15 ms against a 17.6 ms
execute. The signal heads differ: Welch, STFT and short-filter loops transform
many small segments, and there the planning step is comparable to the
execute.

Without FFTW, the fallback is an iterative radix-2 transform for powers of two
and Bluestein's chirp-z otherwise. Twiddles are computed directly from the
exact angle, with no recurrence, and the chirp exponent j² is reduced mod 2n
before the angle is formed. The error therefore stays O(eps log n).
`tests/test_signal_core.c` checks both paths against a long-double DFT at
every length from 1 to 64 and at several large and awkward lengths.

## Polynomials

Roots come from the eigenvalues of the companion matrix, computed by LAPACK's
balanced `dgeev`/`zgeev` as `numpy.roots` and MATLAB's `roots` do, and are
then polished by Newton steps that are kept only when they reduce |p|.
Without LAPACK, an Aberth–Ehrlich iteration replaces the eigenvalue step. The
roots of a real polynomial are made exactly conjugate-closed. The zpk → tf and
zpk → sos conversions depend on this, because they pair each complex root
with its conjugate.

## Models and their algebra

`TransferFunctionModel` and `StateSpaceModel` are containers, and their
coefficients may be symbolic. Their algebra is a Mathilda-language package,
`src/internal/SignalLTI.m`, read lazily by `lti.c` on the first call of a
model head:
- normal forms;
- realisations;
- poles and zeros;
- discretisation;
- `sys[x]` (SubValues);
- the residue form.

The numerical heads (`FrequencyResponse`, `GroupDelay`, `OutputResponse`,
`RecurrenceFilter`/`ZeroPhaseFilter` on a model, `ToSecondOrderSections`,
`TransferFunctionResidues`) take a SISO model's machine coefficients from the
package once per call (`SignalLTI`Coefficients`) and run in C. Two coefficient
lists of equal length come back packed as one 2 × n array; `sig_list_view`
reads them as a pair.

The design heads build their models from ports of scipy's prototypes and
transforms (`sig_iirdesign.c`), as products of real linear and quadratic
factors. Second-order sections keep high-order designs well conditioned:
`FrequencyResponse` and `GroupDelay` evaluate a `SecondOrderSections` section
by section, as `sosfreqz` does, without expanding the cascade.

## Constructions

The constructions behind heads whose definition is more than a formula:

- **`FindPeaks`.** Lindeberg's discrete Gaussian scale space
  `e^-t I_n(t)` with `t = sigma^2`, applied incrementally through its
  semigroup. Peaks are tracked by hill-climbing; at a merge the nearest
  survives. Sharpness is measured at the tracked position and the value
  threshold at scale `sigma_t`. The default sigma is 2/3.
- **The IIR designs.** Each is scipy's design with these conventions:
  - `wc` is the -3 dB point in every family;
  - the ripple families have 3.0103 dB of passband ripple (`epsilon = 1`) and
    a stopband gain of `1 - 1/Sqrt[2]`;
  - the Chebyshev II stopband edge is placed so that `wc` is -3 dB;
  - Bessel uses `norm='mag'`;
  - the specification forms are scipy's `*ord`, except that bandstop meets its
    stopband edges.
- **`LowpassFilter` and its family.**
  - The kernel is the windowed ideal response, with the `sin(Pi t)` term at
    half-integer offsets for even lengths.
  - The window is `HammingWindow` (25/46), sampled at `k/(n-1) - 1/2`.
  - Only the lowpass kernel is normalised.
  - The default length is `2 h + 1`, with `h = Round[Pi/d]` (one more when
    that is odd and `Pi/d >= h`), capped at the data length.
  - Even kernels lag by half a sample, padding is `"Fixed"`, and arrays are
    filtered along every level.
- **`ShortTimeFourier`.** Its data is `SpectrogramArray`'s. The inverse is a
  plain overlap-add.

Conventions:
- Odd-order ripple-family designs have a DC gain of +1.
- Results are factored into real quadratics rather than complex linear
  factors.
- Arithmetic is machine precision, with no significance arithmetic.

## Reproducing scipy

Ports follow scipy's order of operations so that results agree to rounding.
Some differences that matter at the last digits were found only by comparing:
- `symiirorder2`'s backward initial sums compare the squared term with the
  precision itself, while its forward sums compare with the precision
  squared.
- The C default precision for doubles is 1e-11; `cspline2d` passes 1e-6.
- `sepfir2d` uses half-sample symmetric edges.
- `spline_filter` rounds its `[1, 4, 1]/6` to single precision.
- numpy's `polydiv` strips remainder terms below 1e-8.
- `cheb2ord` numbers its band types 3 = stop and 4 = pass.
- The Hilbert method of `minimum_phase` is ill-conditioned: for a real kernel
  the minimum of the zero-phase response is attained by a symmetric pair of
  bins, and which one is the exact minimum depends on the FFT library's
  roundoff. Mathilda symmetrises the response, which makes the answer
  deterministic; it agrees with scipy to about 1e-4.

The expected values are checked in (`tests/signal_oracle_phase*.h`), generated
by `tools/signal_oracle.py`. MATLAB-only algorithms (`pmtm`, `cceps`, `arburg`,
`arcov`, `prony`, `stmcb`, `invfreqz`, `invfreqs`, `levinson`) are transcribed
into numpy in that tool.

## Performance against scipy

Benchmark `benchmarks/279-signal-processing` (10^6 samples; `make bench-gap`
or `python3.11 benchmarks/run_all.py --only 279`) reports Mathilda's time over
scipy's. These are the rows of the 2026-12-25 run:

| case | Mathilda | scipy | ratio |
|---|---|---|---|
| welch 1024 | 26.9 ms | 87.9 ms | 0.31 |
| fftconvolve 10^6 x 1001 | 17.8 ms | 51.9 ms | 0.34 |
| spectrogram 256/128 | 13.3 ms | 18.9 ms | 0.70 |
| savgol 11/3 | 8.0 ms | 10.2 ms | 0.78 |
| lombscargle 10^4 x 1000 | 361 ms | 443 ms | 0.81 |
| hilbert | 39.9 ms | 46.9 ms | 0.85 |
| resample_poly 3/2 | 25.3 ms | 29.1 ms | 0.87 |
| dpss 4096 x 8 | 10.3 ms | 10.8 ms | 0.95 |
| decimate 4 | 18.6 ms | 18.7 ms | 0.99 |
| sosfiltfilt order 8 | 19.4 ms | 18.1 ms | 1.07 |
| sosfilt order 8 | 8.5 ms | 7.3 ms | 1.16 |
| filtfilt order 6 | 19.3 ms | 15.9 ms | 1.22 |
| remez 101 taps | 0.70 ms | 0.57 ms | 1.24 |
| medfilt 11 | 25.5 ms | 20.4 ms | 1.25 |
| lfilter order 6 | 10.5 ms | 7.0 ms | 1.49 |
| find_peaks prominence | 65.0 ms | 34.4 ms | 1.9 |
| find_peaks | 69.3 ms | 7.2 ms | 9.6 |

`find_peaks` is the remaining gap, and it is not in the kernel. scipy returns
a bare index array. `SignalPeaks` returns `{position, value}` pairs:
for this signal, 2.4 × 10^5 boxed pairs to build and later free. Stamping them
as a literal fixed point (`eval_stamp_list_literal`) removed the evaluator's
re-walk of them, which took the call from 107 to 35 ms.

Four fixes made while running this benchmark apply beyond the signal heads:
- `ListConvolve[k, list]` now routes the rank-1 real valid region through
  the FIR engine's overlap-save path; before, it ran the O(n m) direct loop
  at every size.
- `MedianFilter` and `MeanFilter` are now on `AWARE`. A packed data argument
  had been unpacked into boxed Reals first, 70 ms of the 95 ms.
- The polyphase resampler advances its phase incrementally (no integer
  division per output) and computes only the kept outputs.
- The Savitzky-Golay interior loop drops its per-tap bounds checks.

## Exemptions

A head that answers an object or a mixed list is exempt from `Compile`, with
the reason recorded in `tools/compile_coverage.py`. These are:
- the models and designs;
- `ShortTimeFourier`;
- `FindPeaks`, `SignalPeaks` and `PeakProminences`;
- `CrossSpectralDensity`;
- `ComplexCepstrum`;
- `LevinsonDurbin`, `LinearPredictionCoefficients`, `PronyFit` and
  `FrequencyResponseFit`.

The element-wise heads (the windows, waves and `GaussianSpline`) also lower at
`WorkingPrecision -> n`, as real-only rows of
`src/compile/compile_mgd_special.c`. A complex argument stays unevaluated.
