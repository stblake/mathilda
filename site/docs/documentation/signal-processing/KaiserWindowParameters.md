# KaiserWindowParameters

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KaiserWindowParameters[a, w]`**

gives {n, beta}: the number of taps and the Kaiser shape of a windowed FIR filter with a dB of stopband attenuation and a transition width w (a fraction of the Nyquist frequency), as scipy.signal.kaiserord.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

60 dB of stopband attenuation and a transition 1/10 of the Nyquist band wide need 74 taps and beta 5.65

```mathematica
In[1]:= KaiserWindowParameters[60, 0.1]
Out[1]= {74, 5.65326}
```

Halving the transition width roughly doubles the length

```mathematica
In[2]:= KaiserWindowParameters[40, 0.05]
Out[2]= {91, 3.39532}
```

Between 21 and 50 dB beta follows Kaiser's power-law fit

```mathematica
In[3]:= KaiserWindowParameters[30, 0.2]
Out[3]= {17, 2.11662}
```

Below 21 dB beta is 0: the rectangular window already suffices

```mathematica
In[4]:= KaiserWindowParameters[20, 0.1]
Out[4]= {18, 0.0}
```

Keep the design

```mathematica
In[5]:= {n, b} = KaiserWindowParameters[60, 0.1];
```

A half-band lowpass FIR with that Kaiser window

```mathematica
In[6]:= h = WindowedFilterKernel[{"Lowpass", 0.5 Pi}, n, {"Kaiser", b}];
```

Its magnitude response on a fine grid

```mathematica
In[7]:= H = Abs[Fourier[PadRight[h, 2048], FourierParameters -> {1, -1}]];
```

The stopband, from 0.55 of Nyquist upward, is down about 60 dB as asked

```mathematica
In[8]:= Round[20 Log10[Max[H[[Round[0.55 1024] + 1 ;; 1025]]]], 0.1]
Out[8]= -60.4
```

The window itself, through the KaiserWindow head

```mathematica
In[9]:= Take[WindowSequence[{KaiserWindow, b}, n], 3]
Out[9]= {0.020388, 0.0301888, 0.0418162}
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

**Algorithm.** `builtin_kaiser_window_parameters` (`src/signal/windowsequence.c`) reads the attenuation `a` (dB, its absolute value taken) and the transition width `w` (a fraction of the Nyquist frequency) with `sig_scalar_real`. It applies Kaiser's empirical design formulas exactly as `scipy.signal.kaiserord` does. The shape is `beta = 0.1102 (a - 8.7)` for `a > 50`, `0.5842 (a - 21)^0.4 + 0.07886 (a - 21)` for `21 < a <= 50`, and `0` below. The length is `numtaps = Ceiling[(a - 7.95)/(2.285 pi w) + 1]`, Kaiser's `N = (A - 8)/(2.285 Delta omega)` with scipy's 7.95 and the width `Delta omega = pi w` in radians per sample. It returns `{numtaps, beta}` as `List[Integer, Real]`.

**Data structures.** Two machine doubles in, one `int64` and one double out; no buffers. The pair feeds `WindowSequence[{"Kaiser", beta}, n]` (or `{KaiserWindow, beta}`) and `WindowedFilterKernel`, which sample the window through `sig_kaiser`/`sig_i0` in `sig_design.c`.

**Complexity / limits.** `O(1)`. `a < 8` dB or `w <= 0` emits `KaiserWindowParameters::args` and leaves the call unevaluated; a non-numeric argument leaves it unevaluated silently. The formulas are Kaiser's empirical fits, so the attenuation is met approximately, not guaranteed: check the designed response. A highpass or bandstop design needs an odd length, so an even `numtaps` must be increased by one, as with scipy. Machine precision only. The result mixes an Integer and a Real, so the head has no `Compile[]` lowering; inside a compiled body, precompute the pair.

**Attributes:** `Protected`.

## References

- J. F. Kaiser, *Nonrecursive digital filter design using the I0-sinh window function*, Proc. 1974 IEEE Int. Symp. Circuits and Systems, 20-23.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), sec. 7.5-7.6.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/windowsequence.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windowsequence.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `KaiserWindowParameters[a, w]` gives `{n, beta}` for a Kaiser-windowed FIR filter with `a` dB of stopband attenuation (the sign of `a` is ignored) and transition width `w` as a fraction of the Nyquist frequency. It is `scipy.signal.kaiserord(a, w)`, which returns `(numtaps, beta)`.
- Kaiser's formulas: `beta = 0.1102 (a - 8.7)` for `a > 50`, `0.5842 (a - 21)^0.4 + 0.07886 (a - 21)` for `21 < a <= 50`, `0` otherwise; `n = Ceiling[(a - 7.95)/(2.285 Pi w) + 1]`.
- Use the result with `WindowSequence[{"Kaiser", beta}, n]` (or `{KaiserWindow, beta}`) and `WindowedFilterKernel`. For a highpass or bandstop design an even `n` must be increased by one, as with scipy's `firwin`.
- `a < 8` dB or a non-positive width emits `KaiserWindowParameters::args` and stays unevaluated. Machine precision; exact input is numericalised.
