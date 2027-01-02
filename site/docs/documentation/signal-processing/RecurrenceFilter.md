# RecurrenceFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RecurrenceFilter[{alpha, beta}, x]`**

filters x with the linear recurrence alpha0 y\[n\] + ... + alphap y\[n-p\] == beta0 x\[n\] + ... + betaq x\[n-q\] (scipy.signal.lfilter, MATLAB filter). RecurrenceFilter\[{alpha, beta}, x, yinit\] starts from the past outputs yinit = {y\[-1\], y\[-2\], ...}. Option Padding (default 0) gives the input history x\[-1\], x\[-2\], ...: a number, "Fixed", "Periodic", "Reflected", "Reversed", or None to drop the first q outputs. An array is filtered along each of its levels. Machine precision.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The impulse response of y[n] - y[n-1]/2 == x[n]; exact input answers machine reals

```mathematica
In[1]:= RecurrenceFilter[{{1, -1/2}, {1}}, {1, 0, 0, 0, 0, 0}]
Out[1]= {1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125}
```

A denominator of length 1 is a pure FIR filter: a causal 3-point moving average from zero history

```mathematica
In[2]:= RecurrenceFilter[{{1}, {1, 1, 1}/3}, {3., 6., 9., 12., 15.}]
Out[2]= {1.0, 3.0, 6.0, 9.0, 12.0}
```

A third argument gives the past outputs {y[-1], y[-2]}

```mathematica
In[3]:= RecurrenceFilter[{{1, -1/2, 1/4}, {1}}, {1, 0, 0}, {10, 20}]
Out[3]= {1.0, -2.0, -1.25}
```

The input history x[-1] comes from the periodic extension, so x[-1] = 3

```mathematica
In[4]:= RecurrenceFilter[{{1, -1/2}, {1, 1}}, {1, 2, 3}, Padding -> "Periodic"]
Out[4]= {4.0, 5.0, 7.5}
```

With no invented history the first q outputs are dropped

```mathematica
In[5]:= RecurrenceFilter[{{1}, {1, 1}}, {1, 2, 3, 4}, Padding -> None]
Out[5]= {3.0, 5.0, 7.0}
```

A matrix is filtered along both levels: a separable 2-D recursion

```mathematica
In[6]:= RecurrenceFilter[{{1, -0.5}, {1}}, {{1., 0.}, {0., 0.}}]
Out[6]= {{1.0, 0.5}, {0.5, 0.25}}
```

A discrete-time TransferFunctionModel supplies the coefficient pair

```mathematica
In[7]:= RecurrenceFilter[TransferFunctionModel[z/(z - 1/2), z, SamplingPeriod -> 1], {1, 0, 0, 0}]
Out[7]= {1.0, 0.5, 0.25, 0.125}
```

Second-order sections run as a cascade of biquads, like scipy's sosfilt

```mathematica
In[8]:= Round[RecurrenceFilter[ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{2, 1.}], 1, z]], N[UnitVector[6, 1]]], 0.0001]
Out[8]= {0.1277, 0.3534, 0.3632, 0.1803, 0.0375, -0.0213}
```

The head lowers inside Compile with the same answer

```mathematica
In[9]:= cf = Compile[{{v, _Real, 1}}, RecurrenceFilter[{{1, -0.5}, {1}}, v]]; cf[{1., 0., 0., 0.}]
Out[9]= {1.0, 0.5, 0.25, 0.125}
```

## Algorithm

recurrencefilter.c — RecurrenceFilter[{alpha, beta}, x], the linear recurrence filter (scipy.signal.lfilter / MATLAB filter).

```text
  alpha0 y[n] + alpha1 y[n-1] + ... + alphap y[n-p]
        = beta0 x[n] + beta1 x[n-1] + ... + betaq x[n-q]

  RecurrenceFilter[{alpha, beta}, x]           zero history
  RecurrenceFilter[{alpha, beta}, x, yinit]    yinit = {y[-1], y[-2], ...}
  Padding -> c | "Fixed" | "Periodic" | "Reflected" | "Reversed" | None
                the input history x[-1], x[-2], ... (default 0); None drops
                the first q outputs instead of inventing a history.
```

An array of rank r is filtered along EACH of its levels in turn (a separable r-dimensional filter), a matrix included. Machine precision; complex coefficients or data give a complex result.

Kernels: sig_iir.c (transposed direct form II, scipy's operation order); a pure FIR (alpha of length 1, real coefficients) runs through sig_fir_valid, which takes the overlap-save FFT engine for long kernels.

## Implementation notes

**Algorithm.** `builtin_recurrence_filter` extracts `Padding` and routes by the first argument. `SecondOrderSections` goes to `sig_sos_recurrence` (`sos.c`, scipy `sosfilt`). A discrete `TransferFunctionModel`/`StateSpaceModel` is turned into its coefficient pair in powers of `z^-1` by `sig_lti_filter_pair`. A pair that arrived auto-packed as one `2 x k` array is split back into rows by `sig_list_view`. `rf_impl` then reads the coefficients with `sig_vector_cplx` and the padding with `sig_pad_parse`. `sig_lfilter_init` normalises by `α0` and zero-pads both vectors to the state length `m + 1 = Max[Length[α], Length[β]]`. Two engines:

1. **IIR** — `sig_lfiltic` (scipy `lfiltic`) builds the initial state from the given past outputs and the `q` padded history samples. `sig_lfilter_run` then runs transposed direct form II in scipy's operation order (`y = z0 + b0 x`, `z_i = (z_{i+1} + x b_{i+1}) - y a_{i+1}`), so real results match scipy's `lfilter` bit for bit. Orders 0–2 are hand-unrolled; orders 3–8 come from the `RUN_REAL_ORDER` macro with the state in locals; higher orders use a contiguous copy of the state. When a history exists, the line is filtered straight from the input buffer into the output with no copy.
2. **FIR** — when `α` has length 1 and the coefficients are real, the line is extended by its `q` history samples and `sig_fir_valid` takes the valid convolution. It picks the direct tap-major sum or overlap-save with real-to-complex FFTs of a 2/3/5/7-smooth block (`sig_fir_prefers_fft`, a cost model that switches at roughly 12–16 taps on long signals). Complex data under a real FIR is filtered as its real and imaginary parts.

An array of rank `r` is filtered along each level in turn. A line along axis `ax` has stride equal to the product of the later dimensions, and `Padding -> None` shortens each level by `q`.

**Data structures.** `sig_buf_ingest` reads a List, packed List or `NDArray` of any dtype into a `SigBuf`; a float64 or complex128 `NDArray` is borrowed with no copy. Complex values are interleaved `(re, im)` doubles. `SigLFilter` holds the normalised `b`, `a` and the state length. One `work` scratch and one state vector are reused for every line. `sig_emit` builds the result in the input's presentation: an `NDArray` stays an `NDArray`, and a large result becomes a packed List. `Compile[]` reaches the same code through the `A_NDFNV` rows in `signal_compile_rows.h` (`Pv`, `Pva`, `Pvk`, `Pvak`, and `kv` for a literal model).

**Complexity / limits.** `O(n m)` per line for the recursion. The FIR path costs `O(n q)` direct, or about `O(n log q)` with overlap-save. Total work is the sum over levels. Machine precision only: a non-numeric coefficient or sample makes the ingest fail and leaves the call unevaluated. `α0 == 0` or a malformed pair gives `::coeff`.

**Attributes:** `Protected`.

## References

**See also:** [ArrayPad](../../lists-and-iteration/ArrayPad/), [Protected](../../expression-information/Protected/)

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), ch. 6 (structures for discrete-time systems: transposed direct form II).
- Source: [`src/signal/recurrencefilter.c`](https://github.com/stblake/mathilda/blob/main/src/signal/recurrencefilter.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_filter.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_filter.c)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- The **denominator comes first**: `RecurrenceFilter[{α, β}, x]` is `scipy.signal.lfilter(β, α, x)`
  and MATLAB's `filter(β, α, x)`; the third argument `{y[-1], y[-2], …}` corresponds to
  `zi = lfiltic(β, α, yinit)`. Values past the filter order are ignored.
- Coefficients are normalised by `α0` (which must be nonzero) and run in transposed direct
  form II in scipy's operation order, so real results agree with scipy bit for bit.
- An array of any rank is filtered along **every** level in turn (unlike scipy, which takes one
  axis); `Map` over rows to filter channels independently. Besides a coefficient pair, the
  first argument may be a discrete-time `TransferFunctionModel`/`StateSpaceModel` or
  `SecondOrderSections` (which takes no `Padding`).
- Machine precision only: exact input is numericalised, a symbolic coefficient or sample
  leaves the call unevaluated, and complex coefficients, data, initial values or a complex
  `Padding` constant give a complex result.
- Surfaces: plain, packed and `NDArray` input (an `NDArray` in gives an `NDArray` out);
  the pair, initial-value and `Padding` forms all compile for rank-1 and rank-2 data.
- See also: `ZeroPhaseFilter`, `SymmetricRecurrenceFilter`, `ListConvolve`, `OutputResponse`.
