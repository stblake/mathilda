---
references:
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source:
  - src/signal/waveforms.c
---
**Algorithm.** `builtin_gaussian_pulse` (`src/signal/waveforms.c`) ports `scipy.signal.gausspulse`. It reads `fc` and the fractional bandwidth `bw` with `sig_scalar_real` and the option `ReferenceLevel` (`bwr`, dB, default `-6`), requiring `fc >= 0`, `bw > 0`, `bwr < 0` (else `GaussianPulse::args`). It then sets `ref = 10^(bwr/20)` and `a = -(pi fc bw)^2/(4 log ref)`, so the Gaussian spectrum centred on `fc` is `bwr` dB down at `fc (1 +- bw/2)`. The optional fourth argument selects the output: `"InPhase"` `exp(-a t^2) cos(2 pi fc t)` (default), `"Quadrature"` `exp(-a t^2) sin(2 pi fc t)` or `"Envelope"` `exp(-a t^2)` (`GaussianPulse::part` for anything else). These replace scipy's `retquad`/`retenv` flags. A scalar `t` returns a machine real; a list, packed list or `NDArray` of times (any rank) is read by `sig_buf_ingest`, evaluated in one pass and emitted by `sig_emit` in the operand's form.

**Data structures.** One ingested time buffer and one output buffer of the same shape; `a` and `fc` are computed once per call. The head is on `AWARE` in `src/pack.c`. Two rows of `src/signal/signal_compile_rows.h` (`"vrr"`, `"vrrk"`: a time vector, `fc` and `bw` as real scalars that may be registers, and an optional literal part) make `builtin_gaussian_pulse` its own `Compile[]` delegate for a rank-1 real result.

**Complexity / limits.** One `exp` and at most one `cos` or `sin` per sample, `O(n)`. Machine precision only; exact input is numericalised. scipy's `tpr`/`'cutoff'` mode, which returns the time at which the envelope falls below a level, is not provided. `Compile[]` lowers the time-vector form only, not a scalar `t`. The head is not `Listable`.
