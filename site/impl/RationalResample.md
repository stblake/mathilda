---
references:
  - "J. F. Kaiser, *Nonrecursive digital filter design using the I0-sinh window function*, Proc. 1974 IEEE Int. Symp. Circuits and Systems, 20-23."
  - "R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983)."
source:
  - src/signal/resample.c
  - src/signal/sig_design.c
---
**Algorithm.** `builtin_rational_resample` is a port of `scipy.signal.resample_poly` with `window=('kaiser', 5.0)` and `padtype='constant'`. It reduces `p/q` by `gcd64` and returns a copy of the signal for a factor of 1. Otherwise it designs the anti-aliasing filter: `half_len = 10 Max[p, q]`, `nh = 2 half_len + 1` taps, a Kaiser window from `sig_kaiser(nh, 5.0)`, and a windowed-sinc low-pass from `sig_firwin_core` with cutoff `1/Max[p, q]` of Nyquist. `sig_resample_poly_h` then reproduces scipy's alignment. It scales the taps by `p` and prepends `n_pre_pad = q - half_len mod q` zeros, so the filter delay is a whole number of output samples. It appends `n_post_pad` zeros until the polyphase output covers the requested range. Finally it runs `upfirdn_run` with the window `keep_from = (half_len + n_pre_pad)/q`, `keep_n = Ceiling[n p/q]`. Values agree with scipy's.

**Data structures.** A zero-padded tap array `H` handed to the polyphase engine (`PolyphaseFilter`'s `upfirdn_real` branch table). The signal is a `SigBuf`, time x channels, complex interleaved. The result goes through `sig_emit` in the input's presentation. `Compile[]` row `vk` (the rate pair is a literal). `sig_resample_poly_h` is shared with `Decimate`'s FIR method.

**Complexity / limits.** Filter design is `O(nh)`. Resampling costs about `nh/p ≈ 20 Max[p, q]/p` multiply-adds per output. A large, unreduced factor makes the filter long. MATLAB's `resample` uses a different filter, so values differ from it slightly. Machine precision.
