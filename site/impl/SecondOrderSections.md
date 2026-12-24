---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 6 (cascade form and the transposed direct form II biquad)."
source: src/signal/sos.c, src/signal/sig_iirdesign.c, src/signal/signal_init.c
---
**Algorithm.** `SecondOrderSections` is registered with no builtin (`symtab_add_builtin("SecondOrderSections", NULL)`): it is an inert container recognised by `sig_is_sos`. Consumers parse it with `sig_sos_parse`, which ingests the matrix through `sig_buf_ingest(..., SIG_RANK2 | SIG_NONEMPTY)`, requires 6 columns and a nonzero `a0` in every row, divides rows with `a0 != 1`, and reads `SamplingPeriod`. `RecurrenceFilter[sos, x]` runs `sig_sos_recurrence` (scipy `sosfilt`: `sig_sosfilt`, each biquad in transposed direct form II from zero state, groups of sections interleaved sample-major with every state and coefficient in a local, bit-identical to the one-sample-through-all-sections loop); `ZeroPhaseFilter[sos, x]` runs `sig_sos_zero_phase` (scipy `sosfiltfilt`: odd, even or constant extension of `3 (2 nsec + 1 - min(#(b2 = 0), #(a2 = 0)))` samples by default, steady-state initial conditions from `sig_sosfilt_zi`, the backward pass in place with a negative stride). `FrequencyResponse` and `GroupDelay` evaluate section by section; `TransferFunctionModel[sos]` multiplies the quadratics (`sig_sos_to_tf`). Data of rank 2 is filtered per column, and complex data as its real and imaginary parts.

**Data structures.** An `nsec x 6` row-major `double` matrix (packed); filter state is `2 nsec` doubles per line.

**Complexity / limits.** `O(n nsec)` per filtered line, `O(nfreq nsec)` for a frequency response. Machine reals only (a malformed matrix makes the consumer decline). A cascade of biquads keeps the roots of a high-order design well conditioned where the expanded polynomials lose digits, which is why the design workflow ends here.
