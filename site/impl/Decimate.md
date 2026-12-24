---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), ch. 4 (downsampling with anti-alias filtering) and ch. 7 (Chebyshev design by the bilinear transformation)."
  - "R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983)."
source:
  - src/signal/iirdesign.c
  - src/signal/sig_iirdesign.c
  - src/signal/sos.c
  - src/signal/resample.c
---
**Algorithm.** `builtin_decimate` is a port of `scipy.signal.decimate` with `zero_phase=True`.

- **IIR (default)** — the order `n` defaults to 8. The analog Chebyshev I prototype with 0.05 dB ripple (`sig_cheb1ap`) is moved to the prewarped cutoff `4 tan(π wn/2)` with `wn = 0.8/q` (`sig_lp2lp`), mapped by the bilinear transform at `fs = 2` in zero-pole-gain form (`sig_bilinear_zpk`), and paired into sections by `sig_zpk2sos`. These are scipy's `cheby1(n, 0.05, 0.8/q, output='sos')` steps. `sig_sosfilt_zi` gives the sections' steady state. The padding length is scipy's `sosfiltfilt` default, `3 (2 ns + 1 - min(#(b2 == 0), #(a2 == 0)))`. Each channel, and each part of complex data, is filtered forward and backward in place by `sig_sosfiltfilt_line`. Every `q`-th row is then copied out.
- **FIR** (`Method -> "FIR"`) — a Hamming window of `n + 1 = 20 q + 1` taps (by default), a windowed-sinc low-pass at `1/q` from `sig_firwin_core`, then `sig_resample_poly_h(x, 1, q, h)`: the polyphase engine of `RationalResample`, with the delay removed.

**Data structures.** A design in zero-pole-gain (`SigZPK`), then an `ns x 6` section matrix with a `2 ns` state vector. A full-length working copy of the signal is filtered in place at stride `nch`. The output is `Ceiling[n/q]` rows, emitted by `sig_emit` in the input's presentation. `Compile[]` rows `vi`, `vii`, `vik`.

**Complexity / limits.** IIR costs `O(n · ns)` per channel for the two passes plus an `O(order^2)` design. FIR uses all `20 q + 1` taps for each output (upsampling by 1 leaves a single polyphase branch), so it costs about 20 multiply-adds per input sample. A signal not longer than the padding gives `::len`; a non-positive factor gives `::fac`. Large `q` is better done in stages, as with scipy. Machine precision.
