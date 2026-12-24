---
references:
  - "T. Lindeberg, *Scale-space for discrete signals*, IEEE Trans. Pattern Anal. Mach. Intell. **12** (1990) 234-254."
  - "W. Gautschi, *Computational aspects of three-term recurrence relations*, SIAM Review **9** (1967) 24-82."
source: src/signal/peaks.c
---
**Algorithm.** `builtin_peak_detect` shares `fp_common` with `FindPeaks` and so runs the same scale-space engine of `peaks.c`: `local_maxima` lists every local maximum of the data (a plateau as a run, ends reflected so the first and last samples can qualify). The data are then blurred up to the largest scale needed (`sigma`, and the measurement scales `sigma_s`, `sigma_t`) in `48 sigma_max + 16` uniform steps in `sigma`, landing exactly on the measurement scales. Each step convolves with Lindeberg's discrete Gaussian `T(n; dt) = Exp[-dt] BesselI[n, dt]` for the increment `dt = sigma_i^2 - sigma_{i-1}^2` (`dgauss`, the Bessel values by Miller's backward recurrence, normalised to sum 1), with reflected ends (`conv_reflect`); the semigroup property makes the composed steps equal one blur. While the scale is at most `sigma` each surviving peak hill-climbs (`climb`) to the local maximum of the blurred data; two peaks reaching the same maximum leave the one whose starting position is nearer. The sharpness, minus the second difference, is recorded at `sigma_s` (at scale 0 a plateau uses its outer neighbours) and the blurred value at `sigma_t`; survivors with sharpness `>= s` and value `>= t` are kept. Instead of pairs it writes 1 at every sample of each surviving plateau and 0 elsewhere.

**Data structures.** The same blur buffers as `FindPeaks`; the indicator is an `int64` array, returned as an `NDT_INT64` `NDArray` (`expr_new_ndarray_like`) for an `NDArray` signal and a List of machine integers otherwise.

**Complexity / limits.** As `FindPeaks`: about `48 sigma` blur steps of `O(L R)`. Compiled through the `A_NDFNV` rows `v`, `vr`, `vrr`, `vrrr` (result type `'I'`), so a compiled body can mask or count peaks.
