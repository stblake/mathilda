---
references:
  - "A. V. Oppenheim, R. W. Schafer and T. G. Stockham, *Nonlinear filtering of multiplied and convolved signals*, Proc. IEEE **56** (1968) 1264-1291."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010)."
source: src/signal/spectral2.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_inverse_complex_cepstrum` ports MATLAB `icceps`. It reads the delay `nd` with `sig_scalar_int`, ingests `xhat` (real, rank 1), transforms it with `sig_fft_c2c`, adds the linear phase `Pi nd k/Ceiling[n/2]` back to the imaginary part, exponentiates each bin (`Exp[re] (Cos[im] + I Sin[im])`), inverts the transform and returns the real part divided by `n`.

**Data structures.** One interleaved complex buffer of `2n` doubles; the result is emitted by `sig_emit_vec` in the presentation of `xhat` (an `NDArray` for an `NDArray`).

**Complexity / limits.** Two FFTs: `O(n log n)`. Machine precision only. Compiled through the `A_NDFNV` row `ai` (an array and an integer).
