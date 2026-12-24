---
references:
  - "D. Slepian, *Prolate spheroidal wave functions, Fourier analysis, and uncertainty. V: The discrete case*, Bell Syst. Tech. J. **57** (1978) 1371-1430."
  - "D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications: Multitaper and Conventional Univariate Techniques* (Cambridge University Press, 1993)."
  - "W. Barth, R. S. Martin and J. H. Wilkinson, *Calculation of the eigenvalues of a symmetric tridiagonal matrix by the method of bisection*, Numer. Math. **9** (1967) 386-393."
source: src/signal/spectral2.c, src/signal/sig_dpss.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_slepian_sequences` validates `0 < nw < n/2`, `1 <= k <= n` (else `SlepianSequences::args`) and calls `sig_dpss(n, nw, k, sym = true, l2norm = true, ...)`, which follows `scipy.signal.windows.dpss`. The tapers are eigenvectors of the symmetric tridiagonal matrix of Percival and Walden with diagonal `((n - 1 - 2i)/2)^2 Cos[2 Pi W]` and off-diagonal `i (n - i)/2`, `W = nw/n`, for its `k` largest eigenvalues. The eigenvalues are found by Sturm-sequence bisection from Gershgorin bounds, all `k` intervals advanced together in one sweep (`sturm_many`, eight shifts interleaved so the divisions pipeline); each eigenvector by four passes of inverse iteration from a deterministic start, the shifted matrix factored once by Gaussian elimination with partial pivoting (`tri_factor`, LINPACK `dgtsl`), re-orthogonalised against the earlier tapers and normalised. Signs follow scipy: even tapers get a positive sum, odd tapers a positive first lobe above `max(1e-7, 1/n)` in square. The `"Ratios"` form computes the concentrations as `Sum[r_xx[j] 4 W sinc(2 W j)]`, the autocorrelations `r_xx` by FFT (scipy's `_fftautocorr`).

**Data structures.** The tridiagonal matrix as three length-`n` vectors, a `k x n` row-major taper buffer, and the LU factors of one shifted matrix at a time; the tapers are emitted as a packed `k x n` real matrix and, for `"Ratios"`, paired with a packed vector.

**Complexity / limits.** Bisection costs `O(k n)` per sweep for about 55 sweeps, inverse iteration `O(k n + k^2 n)` with the re-orthogonalisation, the ratios `O(k n log n)`. No LAPACK is needed. The arguments are scalars, so there is no packed/`NDArray` input surface and no `Compile[]` row.
