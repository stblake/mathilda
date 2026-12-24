---
references:
  - "A. V. Oppenheim, A. S. Willsky and S. H. Nawab, *Signals and Systems*, 2nd ed. (Prentice Hall, 1997), ch. 3."
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source:
  - src/signal/waveforms.c
---
**Algorithm.** `builtin_triangle_wave` calls `wave_builtin(res, WV_TRI)` in `src/signal/waveforms.c`. The machine helper `tri_r(x)` takes `t = x - floor(x)` and returns `4 t` for `t <= 1/4`, `2 - 4 t` for `t <= 3/4` and `4 t - 4` beyond: the sine-phased triangle through `0, 1, 0, -1` at the quarter periods. Exact input runs `wave_exact` on the same three-piece `If` (with `t = x - Floor[x]`), so `TriangleWave[1/8]` is `1/2`. An MPFR argument is lifted with `SetPrecision[x, Infinity]` and rounded back with `N` at its precision. A List maps; a packed list or `NDArray` takes one pass through `sig_buf_ingest`/`sig_emit`. With levels `{min, max}` the value is `(min + max)/2 + (max - min)/2 tri_r(t)`, per buffer element or through `rescale` for a scalar.

**Data structures.** The unary kernel `WK_TRI` (real arm `k_tri_r`, complex arm declining non-real elements, `real_closed`, `ndk_declare_zero_is_value`) is the packed/`NDArray` kernel and, through the kernel registry, the scalar and rank-1 `Compile[]` lowering. The level form compiles through the `"kv"` row of `src/signal/signal_compile_rows.h`, and `compile_mgd_special.c` has a real-only row for `WorkingPrecision -> n`. The head is not `Listable` and is on `AWARE`.

**Complexity / limits.** One `floor` and at most two comparisons per sample, `O(n)`. Symbolic and complex arguments stay unevaluated. scipy's `signal.sawtooth(t, width=0.5)` is a triangle starting at `-1` with period `2 pi`; `TriangleWave` starts at `0` with period 1.
