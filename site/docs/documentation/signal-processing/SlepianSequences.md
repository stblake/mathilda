# SlepianSequences

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SlepianSequences[n, nw, k]`**

gives the k most concentrated length-n discrete prolate spheroidal (Slepian) sequences for the time-halfbandwidth product nw, as unit-energy rows (dpss); SlepianSequences\[n, nw, k, "Ratios"\] gives {tapers, concentration ratios}.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The first two length-8 Slepian tapers for NW = 2: one even, one odd

```mathematica
In[1]:= Round[SlepianSequences[8, 2, 2], 0.0001]
Out[1]= {{0.0499, 0.1905, 0.3953, 0.5522, 0.5522, 0.3953, 0.1905, 0.0499}, {0.1726, 0.4195, 0.4938, 0.2244, -0.2244, -0.4938, -0.4195, -0.1726}}
```

One row of length n per taper, k of them

```mathematica
In[2]:= Dimensions[SlepianSequences[64, 4, 7]]
Out[2]= {7, 64}
```

The concentration ratios: the fraction of each taper's energy inside the band |f| < NW/n

```mathematica
In[3]:= Round[Last[SlepianSequences[64, 4, 7, "Ratios"]], 0.000001]
Out[3]= {1.0, 1.0, 0.999999, 0.99997, 0.999437, 0.99271, 0.937469}
```

Three tapers

```mathematica
In[4]:= v = SlepianSequences[64, 4, 3];
```

The tapers are orthonormal

```mathematica
In[5]:= Round[v . Transpose[v], 10.^-12]
Out[5]= {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}
```

The sign convention: even tapers sum positive, odd tapers start with a positive lobe

```mathematica
In[6]:= Round[SlepianSequences[16, 2, 3][[All, 2]], 0.001]
Out[6]= {0.047, 0.159, 0.316}
```

The tapers drive MultitaperSpectrum

```mathematica
In[7]:= MultitaperSpectrum[N[Range[8]], 2][[2, 1]] > 0
Out[7]= True
```

## Implementation notes

**Algorithm.** `builtin_slepian_sequences` validates `0 < nw < n/2`, `1 <= k <= n` (else `SlepianSequences::args`) and calls `sig_dpss(n, nw, k, sym = true, l2norm = true, ...)`, which follows `scipy.signal.windows.dpss`. The tapers are eigenvectors of the symmetric tridiagonal matrix of Percival and Walden with diagonal `((n - 1 - 2i)/2)^2 Cos[2 Pi W]` and off-diagonal `i (n - i)/2`, `W = nw/n`, for its `k` largest eigenvalues. The eigenvalues are found by Sturm-sequence bisection from Gershgorin bounds, all `k` intervals advanced together in one sweep (`sturm_many`, eight shifts interleaved so the divisions pipeline); each eigenvector by four passes of inverse iteration from a deterministic start, the shifted matrix factored once by Gaussian elimination with partial pivoting (`tri_factor`, LINPACK `dgtsl`), re-orthogonalised against the earlier tapers and normalised. Signs follow scipy: even tapers get a positive sum, odd tapers a positive first lobe above `max(1e-7, 1/n)` in square. The `"Ratios"` form computes the concentrations as `Sum[r_xx[j] 4 W sinc(2 W j)]`, the autocorrelations `r_xx` by FFT (scipy's `_fftautocorr`).

**Data structures.** The tridiagonal matrix as three length-`n` vectors, a `k x n` row-major taper buffer, and the LU factors of one shifted matrix at a time; the tapers are emitted as a packed `k x n` real matrix and, for `"Ratios"`, paired with a packed vector.

**Complexity / limits.** Bisection costs `O(k n)` per sweep for about 55 sweeps, inverse iteration `O(k n + k^2 n)` with the re-orthogonalisation, the ratios `O(k n log n)`. No LAPACK is needed. The arguments are scalars, so there is no packed/`NDArray` input surface and no `Compile[]` row.

**Attributes:** `Protected`.

## References

- D. Slepian, *Prolate spheroidal wave functions, Fourier analysis, and uncertainty. V: The discrete case*, Bell Syst. Tech. J. **57** (1978) 1371-1430.
- D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications: Multitaper and Conventional Univariate Techniques* (Cambridge University Press, 1993).
- W. Barth, R. S. Martin and J. H. Wilkinson, *Calculation of the eigenvalues of a symmetric tridiagonal matrix by the method of bisection*, Numer. Math. **9** (1967) 386-393.
- Source: [`src/signal/spectral2.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectral2.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral2.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral2.c)

## Notes & additional examples

### Notes

- `SlepianSequences[n, nw, k]` is `scipy.signal.windows.dpss(n, nw, k)` with its default `norm=2` (unit energy) and MATLAB `dpss`: the `k` length-`n` sequences most concentrated in the band `|f| <= nw/n`. Requires `0 < nw < n/2` and `1 <= k <= n` (otherwise `SlepianSequences::args`).
- The useful tapers are the first `2 nw - 1` or so; beyond `2 nw` the concentration ratios fall quickly towards 0, as the `"Ratios"` form shows.
- Signs follow scipy: a symmetric taper has a positive sum and an antisymmetric taper a positive first significant lobe, so results compare directly with scipy's.
- `WindowSequence[{"DPSS", nw}, n]` gives the first taper with scipy's `norm='approximate'` (maximum near 1) instead of unit energy.
- The arguments are scalars, so there is no packed or `NDArray` input surface and no `Compile[]` lowering; the result is a packed real matrix.
