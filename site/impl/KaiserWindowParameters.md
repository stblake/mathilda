---
references:
  - "J. F. Kaiser, *Nonrecursive digital filter design using the I0-sinh window function*, Proc. 1974 IEEE Int. Symp. Circuits and Systems, 20-23."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), sec. 7.5-7.6."
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source:
  - src/signal/windowsequence.c
---
**Algorithm.** `builtin_kaiser_window_parameters` (`src/signal/windowsequence.c`) reads the attenuation `a` (dB, its absolute value taken) and the transition width `w` (a fraction of the Nyquist frequency) with `sig_scalar_real`. It applies Kaiser's empirical design formulas exactly as `scipy.signal.kaiserord` does. The shape is `beta = 0.1102 (a - 8.7)` for `a > 50`, `0.5842 (a - 21)^0.4 + 0.07886 (a - 21)` for `21 < a <= 50`, and `0` below. The length is `numtaps = Ceiling[(a - 7.95)/(2.285 pi w) + 1]`, Kaiser's `N = (A - 8)/(2.285 Delta omega)` with scipy's 7.95 and the width `Delta omega = pi w` in radians per sample. It returns `{numtaps, beta}` as `List[Integer, Real]`.

**Data structures.** Two machine doubles in, one `int64` and one double out; no buffers. The pair feeds `WindowSequence[{"Kaiser", beta}, n]` (or `{KaiserWindow, beta}`) and `WindowedFilterKernel`, which sample the window through `sig_kaiser`/`sig_i0` in `sig_design.c`.

**Complexity / limits.** `O(1)`. `a < 8` dB or `w <= 0` emits `KaiserWindowParameters::args` and leaves the call unevaluated; a non-numeric argument leaves it unevaluated silently. The formulas are Kaiser's empirical fits, so the attenuation is met approximately, not guaranteed: check the designed response. A highpass or bandstop design needs an odd length, so an even `numtaps` must be increased by one, as with scipy. Machine precision only. The result mixes an Integer and a Real, so the head has no `Compile[]` lowering; inside a compiled body, precompute the pair.
