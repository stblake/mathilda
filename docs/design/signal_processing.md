# Signal processing: design

The signal-processing subsystem (`src/signal/`) implements the core routines of
`scipy.signal` and MATLAB's Signal Processing Toolbox. The user-facing reference
is [`docs/spec/builtins/signal-processing.md`](../spec/builtins/signal-processing.md).
This document records the decisions that shape the code.

## Decisions (user, 2026-12-24)

- **Names.** A head has its Wolfram Language name where WL has the function
  (`RecurrenceFilter`, `HammingWindow`, `PeriodogramArray`,
  `ButterworthFilterModel`, ...). Otherwise it gets a new WL-style CamelCase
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
