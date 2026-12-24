---
references:
  - "A. V. Oppenheim, A. S. Willsky and S. H. Nawab, *Signals and Systems*, 2nd ed. (Prentice Hall, 1997), ch. 3."
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source:
  - src/signal/waveforms.c
---
**Algorithm.** `builtin_sawtooth_wave` calls `wave_builtin(res, WV_SAW)` in `src/signal/waveforms.c`. The machine helper `saw_r(x)` is `frac1(x) = x - floor(x)`: `0` at every integer, rising toward `1`, and wrapping for negative `x`. One argument: a machine real runs the helper. An exact Integer or Rational runs `wave_exact` on `x - Floor[x]`, so `SawtoothWave[7/4]` is `3/4`. An MPFR argument is lifted with `SetPrecision[x, Infinity]`, the exact wave is taken, and `N` rounds at the argument's precision (`SawtoothWave[N[7/10, 30]]` keeps 30 digits). A List maps; a packed list or `NDArray` is read once by `sig_buf_ingest` and the result is built by `sig_emit` in the operand's form. Two arguments `{min, max}`: the buffer form computes `min + (max - min) saw_r(t)` in one pass, and a scalar goes through `rescale` (`Function[{l, h, w}, l + (h - l) w]`), exact when everything is.

**Data structures.** The unary kernel `WK_SAW` (real arm `k_saw_r`, complex arm declining a nonzero imaginary part, `real_closed`) is registered with `symtab_set_ndarray_unary_kernel` and marked `ndk_declare_zero_is_value`, so the `0.` at the integers does not decline the buffer. Through the registry it is the `Compile[]` lowering of `SawtoothWave[x]` at scalar and rank-1 shapes. The level form compiles through the `"kv"` row of `src/signal/signal_compile_rows.h`, and a real-only row in `compile_mgd_special.c` covers `WorkingPrecision -> n`. The head is not `Listable` and is on `AWARE` in `src/pack.c`.

**Complexity / limits.** One `floor` and one subtraction per sample, `O(n)`. Symbolic and complex arguments stay unevaluated. For scipy's `signal.sawtooth(t)` (period `2 pi`, range `-1` to `1`), use `SawtoothWave[{-1, 1}, t/(2 Pi)]`.
