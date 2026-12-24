---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), ch. 6 (structures for discrete-time systems: transposed direct form II)."
source:
  - src/signal/recurrencefilter.c
  - src/signal/sig_iir.c
  - src/signal/sig_fir.c
  - src/signal/sos.c
---
**Algorithm.** `builtin_recurrence_filter` extracts `Padding` and routes by the first argument. `SecondOrderSections` goes to `sig_sos_recurrence` (`sos.c`, scipy `sosfilt`). A discrete `TransferFunctionModel`/`StateSpaceModel` is turned into its coefficient pair in powers of `z^-1` by `sig_lti_filter_pair`. A pair that arrived auto-packed as one `2 x k` array is split back into rows by `sig_list_view`. `rf_impl` then reads the coefficients with `sig_vector_cplx` and the padding with `sig_pad_parse`. `sig_lfilter_init` normalises by `α0` and zero-pads both vectors to the state length `m + 1 = Max[Length[α], Length[β]]`. Two engines:

1. **IIR** — `sig_lfiltic` (scipy `lfiltic`) builds the initial state from the given past outputs and the `q` padded history samples. `sig_lfilter_run` then runs transposed direct form II in scipy's operation order (`y = z0 + b0 x`, `z_i = (z_{i+1} + x b_{i+1}) - y a_{i+1}`), so real results match scipy's `lfilter` bit for bit. Orders 0–2 are hand-unrolled; orders 3–8 come from the `RUN_REAL_ORDER` macro with the state in locals; higher orders use a contiguous copy of the state. When a history exists, the line is filtered straight from the input buffer into the output with no copy.
2. **FIR** — when `α` has length 1 and the coefficients are real, the line is extended by its `q` history samples and `sig_fir_valid` takes the valid convolution. It picks the direct tap-major sum or overlap-save with real-to-complex FFTs of a 2/3/5/7-smooth block (`sig_fir_prefers_fft`, a cost model that switches at roughly 12–16 taps on long signals). Complex data under a real FIR is filtered as its real and imaginary parts.

An array of rank `r` is filtered along each level in turn. A line along axis `ax` has stride equal to the product of the later dimensions, and `Padding -> None` shortens each level by `q`.

**Data structures.** `sig_buf_ingest` reads a List, packed List or `NDArray` of any dtype into a `SigBuf`; a float64 or complex128 `NDArray` is borrowed with no copy. Complex values are interleaved `(re, im)` doubles. `SigLFilter` holds the normalised `b`, `a` and the state length. One `work` scratch and one state vector are reused for every line. `sig_emit` builds the result in the input's presentation: an `NDArray` stays an `NDArray`, and a large result becomes a packed List. `Compile[]` reaches the same code through the `A_NDFNV` rows in `signal_compile_rows.h` (`Pv`, `Pva`, `Pvk`, `Pvak`, and `kv` for a literal model).

**Complexity / limits.** `O(n m)` per line for the recursion. The FIR path costs `O(n q)` direct, or about `O(n log q)` with overlap-save. Total work is the sum over levels. Machine precision only: a non-numeric coefficient or sample makes the ingest fail and leaves the call unevaluated. `α0 == 0` or a malformed pair gives `::coeff`.
