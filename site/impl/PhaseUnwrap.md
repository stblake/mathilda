---
references:
  - "K. Itoh, *Analysis of the phase unwrapping algorithm*, Applied Optics **21** (1982) 2470."
source: src/signal/spectral_util.c
---
**Algorithm.** `builtin_phase_unwrap` reads `Period` (default `2π`) and the optional jump tolerance, which is raised to half the period if smaller (numpy's rule). It ingests a real rank-1 or rank-2 signal, time x channels. For each channel it keeps the first sample and walks the differences `dd = p[i] - p[i-1]`. It reduces each one into `[-period/2, period/2)` with `pymod`, Python's floor-mod (the result takes the divisor's sign): `ddmod = pymod(dd + period/2, period) - period/2`. A reduced value of exactly `-period/2` with `dd > 0` is moved to `+period/2`, as numpy does. The correction `ddmod - dd` is applied only where `|dd| >=` the tolerance. Corrections accumulate along the channel and are added to each later sample. This is `numpy.unwrap` operation for operation, the classical one-dimensional unwrapping that Itoh analyses.

**Data structures.** One output buffer the size of the input, written channel by channel at stride `nch`, and a running correction per channel. The result is emitted by `sig_emit` in the input's presentation. `Compile[]` rows `v`, `vr` (real or integer data).

**Complexity / limits.** `O(n)` per channel, one `fmod` per sample. Real data only. A non-positive `Period` gives `::per`, a negative tolerance `::tol`. As with any one-dimensional unwrapper, a true step larger than half a period between two samples cannot be told apart from a wrap.
