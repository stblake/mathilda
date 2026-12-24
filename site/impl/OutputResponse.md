---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 6 (the transposed direct form II structure)."
source: src/signal/lti.c, src/signal/sig_iir.c
---
**Algorithm.** `builtin_output_response` asks `sig_lti_filter_pair` for the model as a `RecurrenceFilter` coefficient pair: the machine coefficients from `lti_coef` (the C factor reader, else the package's ``SignalLTI`Coefficients``), descending powers of `z` left-padded to one length so they read as powers of `z^-1`. A continuous-time model or an improper one (a leading zero in the padded denominator) declines. The input is ingested with `sig_buf_ingest(..., SIG_RANK1 | SIG_COMPLEX)`, and `sig_lfilter_init` / `sig_lfilter_run` run the transposed direct form II recursion of `src/signal/sig_iir.c` from a zero state, with scipy `lfilter`'s order of operations, so results match it bit for bit.

**Data structures.** The input is a borrowed `double` buffer (packed list or `NDArray`, interleaved for complex data); the state vector has `max(nb, na) - 1` entries. The output is emitted with `sig_emit` as a packed `1 x n` matrix `{{y..}}`, one row per output. The head is on the `AWARE` list in `src/pack.c`, and `Compile[]` lowers it through the `ka` row in `src/signal/signal_compile_rows.h` (dtype class `'W'`).

**Complexity / limits.** `O(n m)` for `n` samples and model order `m`. Machine precision; complex inputs are filtered in complex arithmetic. Symbolic, MIMO and continuous-time models leave the call unevaluated (discretise first). The result is a plain packed matrix even for an `NDArray` input.
