---
references:
  - "F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83."
  - "C. L. Dolph, *A current distribution for broadside arrays which optimizes the relationship between beam width and side-lobe level*, Proc. IRE **34** (1946) 335-348."
  - "T. T. Taylor, *Design of line-source antennas for narrow beamwidth and low side lobes*, IRE Trans. Antennas Propag. **3** (1955) 16-28."
  - "D. Slepian, *Prolate spheroidal wave functions, Fourier analysis, and uncertainty V: the discrete case*, Bell Syst. Tech. J. **57** (1978) 1371-1430."
  - "J. F. Kaiser, *Nonrecursive digital filter design using the I0-sinh window function*, Proc. 1974 IEEE Int. Symp. Circuits and Systems, 20-23."
  - "D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications* (Cambridge University Press, 1993), ch. 8."
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source:
  - src/signal/windowsequence.c
  - src/signal/windows.c
  - src/signal/sig_dpss.c
---
**Algorithm.** `builtin_window_sequence` (`src/signal/windowsequence.c`) validates the length `n` (a positive machine Integer, else `WindowSequence::len`) and the convention (`"Symmetric"`, the default, or `"Periodic"`, else `WindowSequence::sym`). It then fills `M` samples, `M = n` for symmetric and `M = n + 1` for periodic, and emits the first `n`: scipy's `fftbins=True` rule of sampling one point more and dropping the last. The spec is a bare head or string, or a list `{head, p...}` of up to three further elements. A **window head** is resolved by `sig_window_known` and sampled by `sig_window_eval` at `x = -1/2 + k/(M - 1)` (`x = 0` when `M = 1`), the same C helper the head itself runs. A **string name** goes to `named_window`, which ports scipy's formulas one by one:

1. the cosine sums (`"Hann"`, `"Hamming"` 0.54/0.46, `"GeneralHamming"`, `"Blackman"`, `"BlackmanHarris"`, `"Nuttall"`, `"FlatTop"`, `"GeneralCosine"`) through `gen_cosine`, scipy's `general_cosine` with `fac` running from `-pi` to `pi`;
2. closed forms on scipy's own grids: `"Boxcar"`, `"Bartlett"`, `"Triangular"`, `"BartlettHann"`, `"Bohman"`, `"Parzen"` (half-width `M/2`), `"Cosine"` (half-step offsets) and `"Lanczos"` (`sig_sinc`, then mirrored so the result is exactly symmetric); and `{"Gaussian", std}`, `{"Exponential", tau}`, and `{"Tukey", alpha}` with scipy's three-region index formula (`alpha <= 0` boxcar, `alpha >= 1` Hann);
3. `{"Kaiser", beta}` through `sig_kaiser` (`sig_design.c`, shared with the FIR designers and `I0` from `sig_i0`);
4. `{"DolphChebyshev", dB}` by `chebwin`: the Chebyshev polynomial of degree `M - 1` sampled at `beta cos(pi k/M)`, phase-shifted for even `M`, inverse-transformed with `sig_fft_c2c`, re-ordered and normalised to a peak of 1;
5. `{"Taylor", nbar, sll}` by `taylorwin` (default `nbar = 4`, `sll = 30`): the `nbar - 1` coefficients `F_m` of Taylor's construction, summed as cosines and normalised at the centre (scipy `taylor` with `norm=True`);
6. `{"DPSS", NW}` through `sig_dpss` (`sig_dpss.c`): the most concentrated Slepian taper, the top eigenvector of the symmetric tridiagonal matrix of Percival and Walden. It is found by Sturm-sequence bisection and inverse iteration, without LAPACK, normalised as scipy's `norm='approximate'`.

An unknown name or invalid parameter emits `WindowSequence::wspec`; a symbolic spec or length leaves the call unevaluated silently.

**Data structures.** One `malloc`'d `double` buffer of `M` samples, filled in place and handed to `sig_emit_vec`, which builds a packed list (or a plain list below the packing threshold) of the first `n`. Parameters arrive through `sig_scalar_real`; a `GeneralCosine` coefficient vector through `sig_vector_real`. `chebwin` and `taylorwin` allocate their FFT and coefficient scratch internally. The head is on `AWARE` in `src/pack.c`. Two rows in `src/signal/signal_compile_rows.h` (`"ki"`, `"kik"`: literal spec, integer register `n`, optional literal convention) make `builtin_window_sequence` the `Compile[]` delegate for a rank-1 real array, so `Compile[{{n, _Integer}}, WindowSequence["Hann", n]]` compiles.

**Complexity / limits.** `O(M K)` for a `K`-term cosine sum and `O(M)` for the other closed forms. `chebwin` costs `O(M log M)` (one complex FFT); `taylorwin` costs `O(M nbar)`; the DPSS taper costs `O(M)` per Sturm sweep times the bisection steps, plus a tridiagonal solve per inverse iteration. Every name matches scipy to about `1e-15` (`chebwin` to `1e-12`). Machine precision only; exact parameters are numericalised. A head spec samples the head's own definition (`HammingWindow` is 25/46, not 0.54), and `{head, a}` passes `a` through the head's validity test (`TukeyWindow` needs `0 <= a <= 1`).
