---
references:
  - "A. V. Oppenheim, R. W. Schafer and T. G. Stockham, *Nonlinear filtering of multiplied and convolved signals*, Proc. IEEE **56** (1968) 1264-1291."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010)."
  - "D. G. Childers, D. P. Skinner and R. C. Kemerait, *The cepstrum: a guide to processing*, Proc. IEEE **65** (1977) 1428-1443."
source: src/signal/spectral2.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_complex_cepstrum` ports MATLAB `cceps`. The real signal (rank 1, via `sig_buf_ingest`) is zero-padded or truncated to `n` points and transformed by `sig_fft_c2c`. A bin that is exactly zero issues `ComplexCepstrum::zero` and declines. The phase `ArcTan` of each bin is unwrapped as `numpy.unwrap` / MATLAB `rcunwrap` do (a `2 Pi` correction only where a jump reaches `Pi`), then the linear phase is removed: `nd = Round[phi[nh]/Pi]` with `nh = Ceiling[n/2]`, `phi_k -= Pi nd k/nh`. The bins become `Log[Abs[X]] + I phi`, the inverse transform is taken, and the real part divided by `n` is `xhat`.

**Data structures.** One interleaved complex buffer transformed forward and back in place and a phase array; the result is `List[xhat, nd]`, a packed real vector (built by `sig_emit_vec` without a presentation source) and a machine integer.

**Complexity / limits.** Two FFTs: `O(n log n)`. Machine precision, real input only. The vector-plus-integer answer is not one tensor, so the head is in the `EXEMPT` table of `tools/compile_coverage.py`; its inverse compiles.
