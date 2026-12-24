---
references:
  - "N. Levinson, *The Wiener RMS (root mean square) error criterion in filter design and prediction*, J. Math. Phys. **25** (1947) 261-278."
  - "J. Durbin, *The fitting of time-series models*, Rev. Inst. Int. Stat. **28** (1960) 233-244."
  - "J. Makhoul, *Linear prediction: A tutorial review*, Proc. IEEE **63** (1975) 561-580."
source: src/signal/sysid.c
---
**Algorithm.** `builtin_levinson_durbin` reads the autocorrelation through `sig_buf_ingest(..., SIG_RANK1 | SIG_NONEMPTY)` and the order `p` with `sig_scalar_int`. It needs `p + 1` values (`::len`). The static `levinson` follows MATLAB's `levinson` on a real sequence. Starting from `a = {1, 0, ...}` and `err = r[0]`, each order `m` forms `acc = r[m] + Sum_{j<m} a[j] r[m-j]` and the reflection coefficient `km = -acc/err`. It updates `a[j] += km a[m-j]` through a temporary (so the old values are read), sets `a[m] = km`, and shrinks the error by `(1 - km^2)`. The reflection coefficients are recorded as they are produced. `r[0] = 0` declines.

**Data structures.** The ingested `SigBuf` (a float64 `NDArray` or packed list is borrowed), the `p + 1` predictor `a`, `p` reflection coefficients `k` and a `p + 1` scratch vector. `triple` emits `{a, e, k}` as two packed vectors and a machine real.

**Complexity / limits.** `O(p^2)` time and `O(p)` memory, which is the point of the recursion against the `O(p^3)` general solve of the Toeplitz system. No pivoting: a non-positive-definite `r` gives `|km| >= 1` and a negative or zero error rather than a message, as MATLAB's `levinson` does. Machine precision only. Exact input is numericalised, and a symbolic entry leaves the call unevaluated. The result is a mixed triple, recorded as not compilable in `tools/compile_coverage.py`.
