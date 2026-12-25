# WindowSequence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WindowSequence[wspec, n]`**

gives n samples of a window, symmetric (the filter-design convention); WindowSequence\[wspec, n, "Periodic"\] the periodic samples for DFT segments. wspec is a window function (HammingWindow, {TukeyWindow, a}, sampled at x = -1/2 + k/(n-1)) or a scipy/MATLAB window name: "Hann", "Hamming", "Blackman", "BlackmanHarris", "Nuttall", "FlatTop", "Bartlett", "Triangular", "BartlettHann", "Bohman", "Parzen", "Cosine", "Lanczos", "Boxcar", {"Kaiser", beta}, {"Gaussian", sigma}, {"Tukey", alpha}, {"Exponential", tau}, {"GeneralHamming", alpha}, {"GeneralCosine", {a0, a1, ...}}, {"DolphChebyshev", dB}, {"Taylor", nbar, sll}.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Eight symmetric samples, zero at both ends: the filter-design convention

```mathematica
In[1]:= WindowSequence["Hann", 8]
Out[1]= {0.0, 0.188255, 0.61126, 0.950484, 0.950484, 0.61126, 0.188255, 0.0}
```

The periodic convention for DFT segments: nine symmetric samples with the last dropped

```mathematica
In[2]:= WindowSequence["Hann", 8, "Periodic"]
Out[2]= {0.0, 0.146447, 0.5, 0.853553, 1.0, 0.853553, 0.5, 0.146447}
```

A window function with its parameter, sampled at x = -1/2 + k/(n - 1)

```mathematica
In[3]:= WindowSequence[{TukeyWindow, 0.5}, 9]
Out[3]= {0.0, 0.5, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.0}
```

The head keeps its own 25/46 definition; the scipy name uses 0.54

```mathematica
In[4]:= {WindowSequence[HammingWindow, 5], WindowSequence["Hamming", 5]}
Out[4]= {{0.0869565, 0.543478, 1.0, 0.543478, 0.0869565}, {0.08, 0.54, 1.0, 0.54, 0.08}}
```

A parameterised scipy name

```mathematica
In[5]:= WindowSequence[{"Kaiser", 8.6}, 9]
Out[5]= {0.00133251, 0.0674721, 0.340394, 0.773829, 1.0, 0.773829, 0.340394, 0.0674721, 0.00133251}
```

The Dolph-Chebyshev window with 50 dB sidelobes, computed by an FFT as scipy's chebwin

```mathematica
In[6]:= WindowSequence[{"DolphChebyshev", 50}, 9]
Out[6]= {0.077447, 0.276047, 0.583523, 0.877604, 1.0, 0.877604, 0.583523, 0.276047, 0.077447}
```

A general cosine sum with explicit coefficients

```mathematica
In[7]:= WindowSequence[{"GeneralCosine", {0.5, 0.5}}, 5]
Out[7]= {0.0, 0.5, 1.0, 0.5, 0.0}
```

A tone between bins 5 and 6

```mathematica
In[8]:= x = Sin[2 Pi 5.3 Range[0, 63]/64];
```

Windowing confines the leakage to the bins next to the tone

```mathematica
In[9]:= Round[Abs[Fourier[x WindowSequence["Hann", 64, "Periodic"]]][[1 ;; 10]], 0.001]
Out[9]= {0.006, 0.008, 0.016, 0.052, 0.574, 1.886, 1.443, 0.16, 0.03, 0.011}
```

Inside Compile the length may be a register

```mathematica
In[10]:= Compile[{{n, _Integer}}, WindowSequence["Hann", n]][5]
Out[10]= {0.0, 0.5, 1.0, 0.5, 0.0}
```

## Algorithm

windowsequence.c — sampled windows (scipy.signal.get_window / windows.*, MATLAB window()) and the Kaiser design rule.

```text
  WindowSequence[wspec, n]                n samples, symmetric (the filter-
  WindowSequence[wspec, n, "Symmetric"]   design convention; MATLAB's and
                                          scipy's windows.* default)
  WindowSequence[wspec, n, "Periodic"]    n + 1 symmetric samples without the
                                          last (the spectral convention, for
                                          DFT segments; scipy fftbins=True)
```

wspec is either

```text
  - a window head (HammingWindow, ...) or {head, a}: the
    head sampled at x = -1/2 + k/(n - 1) (the heads' own definitions:
    HammingWindow is 25/46 + 21/46 cos, not 0.54 + 0.46 cos), or
  - a scipy/MATLAB window name, with scipy's exact formulas: "Boxcar",
    "Triangular", "Bartlett", "Hann", "Hamming", "Blackman",
    "BlackmanHarris", "Nuttall", "FlatTop", "BartlettHann", "Bohman",
    "Parzen", "Cosine", "Lanczos", {"Kaiser", beta}, {"Gaussian", sigma},
    {"Tukey", alpha}, {"Exponential", tau}, {"GeneralHamming", alpha},
    {"GeneralCosine", {a0, a1, ...}}, {"DolphChebyshev", attenuation dB},
    {"Taylor", nbar, sll} (MATLAB taylorwin / scipy taylor), {"DPSS", NW} (scipy
    windows.dpss: the most concentrated Slepian taper, norm "approximate").

  KaiserWindowParameters[a, w]   {numtaps, beta} of the Kaiser window that
                                 meets an attenuation of a dB with a
                                 transition width w (a fraction of the
                                 Nyquist frequency): scipy kaiserord.
```

## Implementation notes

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

**Attributes:** `Protected`.

## References

**See also:** [HammingWindow](../../signal-processing/HammingWindow/)

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- C. L. Dolph, *A current distribution for broadside arrays which optimizes the relationship between beam width and side-lobe level*, Proc. IRE **34** (1946) 335-348.
- T. T. Taylor, *Design of line-source antennas for narrow beamwidth and low side lobes*, IRE Trans. Antennas Propag. **3** (1955) 16-28.
- D. Slepian, *Prolate spheroidal wave functions, Fourier analysis, and uncertainty V: the discrete case*, Bell Syst. Tech. J. **57** (1978) 1371-1430.
- J. F. Kaiser, *Nonrecursive digital filter design using the I0-sinh window function*, Proc. 1974 IEEE Int. Symp. Circuits and Systems, 20-23.
- D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications* (Cambridge University Press, 1993), ch. 8.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/windowsequence.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windowsequence.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral2.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral2.c)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `WindowSequence[wspec, n]` gives `n` samples, symmetric (MATLAB's and `scipy.signal.windows.*`'s default, for filter design). `WindowSequence[wspec, n, "Periodic"]` samples `n + 1` points and drops the last (scipy `fftbins=True`, MATLAB `'periodic'`), for spectral analysis of DFT segments. `"Symmetric"` names the default.
- `wspec` is either a window head (`HannWindow`, `{KaiserWindow, beta}`), sampled from its own definition, or a string name with scipy's formulas. The names are `"Boxcar"`, `"Triangular"`, `"Bartlett"`, `"Hann"`, `"Hamming"`, `"Blackman"`, `"BlackmanHarris"`, `"Nuttall"`, `"FlatTop"`, `"BartlettHann"`, `"Bohman"`, `"Parzen"`, `"Cosine"` and `"Lanczos"`. With parameters: `{"Kaiser", beta}`, `{"Gaussian", std}`, `{"Tukey", alpha}`, `{"Exponential", tau}`, `{"GeneralHamming", alpha}`, `{"GeneralCosine", {a0, a1, ...}}`, `{"DolphChebyshev", dB}`, `{"Taylor", nbar, sll}` and `{"DPSS", NW}`.
- Head and name can differ on purpose. `HammingWindow` is 25/46 against `"Hamming"`'s 0.54. `"Nuttall"` is scipy's `nuttall`, which is `BlackmanNuttallWindow`. `"Parzen"` and `"Cosine"` use scipy's offset grids. Every name matches scipy to about `1e-15` (`chebwin` to `1e-12`).
- The result is a packed machine-real list (an `NDArray` where the caller asks for one). An unknown name or a bad parameter emits `WindowSequence::wspec` and stays unevaluated; a non-positive length emits `WindowSequence::len`.
- `WindowSequence[spec, n]` and `WindowSequence[spec, n, conv]` compile with `n` a register and the spec a literal.
