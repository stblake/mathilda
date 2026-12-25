---
references:
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010)."
source:
  - src/signal/waveforms.c
---
**Algorithm.** `builtin_chirp_signal` (`src/signal/waveforms.c`) extracts the options `Phase` (radians, default 0) and `VertexZero` (default `True`) with `options_extract`. It reads the sweep `{f0, t1, f1}` with `sig_vector_real`, requiring three elements and `t1 > 0` (else `ChirpSignal::spec`), and the optional method (`ChirpSignal::meth` for an unknown one). It returns `cos(chirp_phase(k, t, f0, t1, f1, vz) + phi)`, where `chirp_phase` is scipy's `_chirp_phase`:

- **Linear:** `2 pi (f0 t + beta t^2/2)`, `beta = (f1 - f0)/t1`.
- **Quadratic:** `2 pi (f0 t + beta t^3/3)` with the vertex at 0, or `2 pi (f1 t + beta ((t1 - t)^3 - t1^3)/3)` with `VertexZero -> False`, `beta = (f1 - f0)/t1^2`.
- **Logarithmic:** `2 pi beta f0 ((f1/f0)^(t/t1) - 1)`, `beta = t1/log(f1/f0)` (plain linear phase if `f0 == f1`); needs `f0 f1 > 0`.
- **Hyperbolic:** `-2 pi f0 s log|1 - t/s|` with the singular time `s = -f1 t1/(f0 - f1)`; needs `f0`, `f1` nonzero (else `ChirpSignal::freq`).

A scalar time (any real, exact input numericalised) returns a machine real. Otherwise the time argument is read once by `sig_buf_ingest` (list, packed list or `NDArray`, any rank), evaluated element-wise, and emitted by `sig_emit` in the operand's form.

**Data structures.** One input buffer from `sig_buf_ingest` and one `malloc`'d output buffer of the same shape; the sweep is three doubles. The head is on `AWARE` in `src/pack.c`, so a packed time vector is read in place. Three rows of `src/signal/signal_compile_rows.h` (`"vk"`, `"vkk"`, `"vkkk"`: a time vector, then the sweep, method and option rule as compile-time literals) make `builtin_chirp_signal` its own `Compile[]` delegate for a rank-1 real result. A scalar `t` lowers to `OP_KERNN`: `sig_chirp_run` plans the operand run `(kind, f0, t1, f1, phi, vertex-zero, t)` once at compile time, and `sig_chirp_kernn` evaluates through `chirp_value`, the function the builtin's scalar and buffer paths call.

**Complexity / limits.** One `cos` per sample plus, for the logarithmic sweep, one `pow` and, for the hyperbolic sweep, one `log`: `O(n)`. Machine precision only. `Phase` is in radians where scipy's and MATLAB's `phi` is in degrees. `Compile[]` lowers only the time-vector form; a scalar `t` inside a compiled body is not lowered and sends the body to the interpreter. The head is not `Listable`.
