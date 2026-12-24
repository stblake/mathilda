---
references:
  - "G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins University Press, 2013), §5.2-5.3 (Householder QR and linear least squares)."
source:
  - src/signal/detrend.c
  - src/signal/sig_iir.c
---
**Algorithm.** `builtin_detrend` reads the degree (default 1, a nonnegative `Integer`) and ingests a real rank-1 or rank-2 signal (time x channels). Breakpoints are 1-based positions, strictly increasing and within `[1, n + 1]`. They are converted to 0-based segment starts; a leading 1 is accepted and ignored. Each segment of each channel goes to `detrend_seg`. It maps the segment's sample indices to `t = 2 i/(L - 1) - 1` on `[-1, 1]`, which keeps the Vandermonde matrix well conditioned. It builds the `L x k` matrix of powers (`k = deg + 1`, capped at `L`, so a short segment is interpolated) and solves the least-squares problem with `sig_lstsq`, a Householder QR with a rank test at `1e-14` of the largest pivot. It then subtracts the fitted polynomial, evaluated by Horner's rule, in place at stride `nch`. For degrees 0 and 1 this is `scipy.signal.detrend`'s `'constant'`/`'linear'` fit, segment by segment as with scipy's `bp`.

**Data structures.** A copy of the ingested buffer is detrended in place; each segment uses a temporary `L x k` matrix and right-hand side. The result is emitted by `sig_emit` in the input's presentation (`NDArray` in, `NDArray` out; large Lists packed). `Compile[]` rows `v`, `vi`, `vik`.

**Complexity / limits.** `O(L k^2)` per segment, so `O(n k^2)` per channel. Real data only: a complex sample makes the ingest fail and the call stays unevaluated. An invalid degree gives `::deg`, invalid breakpoints `::bp`. MATLAB's breakpoint option makes the fit continuous, which this head does not.
