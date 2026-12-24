---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), §7.5 (FIR design by windowing)."
  - "F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83."
source: src/signal/firdesign.c, src/signal/sig_design.c
---
**Algorithm.** `builtin_windowed_filter_kernel` parses `{"Lowpass" | "Highpass", wc}` or `{"Bandpass" | "Bandstop", {w1, w2}}` with `type_spec`, and requires an odd `n` for highpass and bandstop (`::odd`). The window comes from `window_sequence`, which evaluates `WindowSequence[w, n, "Symmetric"]`, so any specification that head accepts works (default `"Hamming"`, the 0.54/0.46 window of scipy). The band edges are expressed as fractions of Nyquist and grouped into passbands: `{0, wc}`, `{wc, 1}`, `{w1, w2}`, or `{0, w1}` and `{w2, 1}` for a bandstop. `sig_firwin_core` is scipy's `firwin`. For tap `k` at `m = k - (n-1)/2` it sums `hi sinc(hi m) - lo sinc(lo m)` over the passbands and multiplies by the window. With `scale` on, it divides by the response at one reference frequency: 0 when the first passband starts at DC, Nyquist when it ends there, the band centre otherwise.

**Data structures.** One `n`-double window buffer and one `n`-double kernel. The pass-band edge array holds at most two bands (`double bands[4]`). The result is a packed machine-real list (`sig_emit_vec`).

**Complexity / limits.** `O(n * bands)` for the taps plus the cost of the `WindowSequence` evaluation (`O(n)` for the closed-form windows, more for `"DPSS"`). Machine precision only. A malformed band specification gives `::spec`, and a window specification that `WindowSequence` rejects leaves the call unevaluated. It has no data surface, so no packed or `Compile[]` path.
