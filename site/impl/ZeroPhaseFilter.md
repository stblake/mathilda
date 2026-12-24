---
references:
  - "F. Gustafsson, *Determining the initial states in forward-backward filtering*, IEEE Trans. Signal Processing **44** (1996) 988-992."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010)."
source:
  - src/signal/zerophasefilter.c
  - src/signal/sig_iir.c
  - src/signal/sos.c
---
**Algorithm.** `builtin_zero_phase_filter` reads `Padding`, `PaddingSize`, `Method` and `ImpulseResponseLength`. `SecondOrderSections` goes to `sig_sos_zero_phase` (`sos.c`, scipy `sosfiltfilt`, padding method only). Anything else is parsed by `sig_parse_filter`: a coefficient pair, or a discrete model through `sig_lti_filter_pair`. Two methods, both ports of scipy's `filtfilt`:

1. **Padding** (`zp_pad_line`) — builds the two end extensions of `PaddingSize` samples (default `3(m + 1)`): odd `2 x0 - x[k]`, even `x[k]`, or constant `x0`. The forward pass starts from the steady state `zi` scaled by the first extended sample (`scaled_state`); `zi` comes from `sig_lfilter_zi`, which solves `(I - C^T) zi = b[1:] - a[1:] b0` with `sig_solve_cplx`. The pass reads the pads and the data where they lie. The backward pass starts from `zi` times the last forward output and runs in place with a **negative stride** (`sig_lfilter_run2`). It writes the data part straight into the output and never computes the discarded left-pad outputs. The arithmetic is that of extend, filter, reverse, filter, reverse, so the values agree with scipy's.
2. **Gustafsson** (`zp_gust_line`, scipy `_filtfilt_gust`) — the observability matrix `O` comes from the zero-input response of the first unit state, and `S` is the filtered reversal of `O`. The method forms `M = [S^R - O, O^R - S]` (a block form when `ImpulseResponseLength` limits the problem to the two ends) and the difference between the naive backward-forward and forward-backward passes. It solves for both initial states by Householder least squares (`sig_lstsq`) and adds the correction to the forward-backward output. Real coefficients only.

A real filter applied to complex data filters the real and imaginary parts separately.

**Data structures.** The signal is ingested as a `SigBuf` (time x channels, complex interleaved). Each channel is filtered in place in the input's layout when the types allow it, and otherwise through `line`/`lout` copies. One `N + 2·edge` buffer holds the forward pass. The result is emitted with `sig_emit` in the input's presentation. `Compile[]` delegates through the `A_NDFNV` rows `Pv` … `Pvkkk` (up to three option rules) and `kv`.

**Complexity / limits.** The padding method costs `O((n + 2·edge) m)` per channel. Gustafsson adds two zero-state passes, `2·order` filter runs over `irlen` (or `n`) samples, and a least-squares solve of `O(rows · order^2)`. The signal must be longer than the padding (`::len`). A pole at `z = 1` leaves `lfilter_zi` singular (`::zi`). Machine precision only.
