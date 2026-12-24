---
references:
  - "T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987)."
  - "K. Steiglitz and L. E. McBride, *A technique for the identification of linear systems*, IEEE Trans. Automatic Control **10** (1965) 461-464."
source: src/signal/sysid.c, src/signal/sig_iir.c
---
**Algorithm.** `builtin_prony_fit` strips `Method`, reads the orders `{nb, na}` and the response `h` (`sig_buf_ingest`, rank 1). The static `prony` follows MATLAB's `prony`. With `H` the lower-triangular Toeplitz matrix of `h`, the denominator solves the overdetermined system `H[nb+1..K, 1..na] a' = -H[nb+1..K, 0]` by Householder-QR least squares (`sig_lstsq`), where `K + 1 = Length[h]` must exceed `Max[nb, na] + 1` (`::len`). The numerator is `b = a H[0..nb, 0..na]^T`, the first `nb + 1` samples of `a * h`. With `Method -> "SteiglitzMcBride"` it then runs five iterations of MATLAB's `stmcb` for an impulse input. Each iteration prefilters `h` and the impulse by `1/A` (`allpole`, the direct recursion of `filter(1, a, x)`), assembles `[-C1 C2]` from convolution matrices of the two prefiltered sequences, and re-solves the joint least-squares problem for `a` and `b`. Iterating this way approaches the output-error minimum. `zmodel` writes the coefficients into `TransferFunctionModel[{{{B}}, A}, \[FormalZ], SamplingPeriod -> 1]` in positive powers of `z`, padded to the common degree `Max[nb, na]`.

**Data structures.** The response buffer and a dense row-major `(K - nb) x na` least-squares matrix for Prony. For Steiglitz–McBride, two `L`-double prefiltered sequences, an impulse, and a dense `L x (na + nb + 1)` matrix, rebuilt each iteration. The coefficients are emitted as machine reals inside `Plus`/`Times`/`Power` polynomials.

**Complexity / limits.** Prony costs `O(L na^2)` for the QR. Each Steiglitz–McBride iteration costs `O(L na)` for the prefilters plus `O(L (na + nb)^2)` for the QR. A rank-deficient system declines, and an unknown `Method` gives `::optx`. The fit is not constrained to be stable. Real machine-precision input only. The answer is a model, not an array, so `tools/compile_coverage.py` records it as not compilable.
