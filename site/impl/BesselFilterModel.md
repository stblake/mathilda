---
references:
  - "W. E. Thomson, *Delay networks having maximally flat frequency characteristics*, Proc. IEE Part III **96** (1949) 487-490."
  - "T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987) (Butterworth, Chebyshev, elliptic and Bessel prototypes; order selection; frequency transformations)."
source: src/signal/iirdesign.c, src/signal/sig_iirdesign.c
---
**Algorithm.** `design_head` parses the specification as for the other families (`parse_spec`). A lowpass by order is built directly by `sig_bessel_poly`: the reverse Bessel polynomial `theta_n` with integer coefficients `c_k = (2n - k)!/(2^(n-k) k! (n-k)!)` (by the ratio recurrence, rounded), its roots by `sig_poly_roots`, and the -3 dB frequency `w` of `c0/theta_n(s)` found by the secant method from 1.5 (scipy `_norm_factor`, `norm='mag'`). The model is `c0/Sum[c_k (w s/wc)^k]`, expanded. Highpass and band types go through `sig_besselap` (the roots of `theta_n` divided by `w`) and the `lp2*_zpk` transforms, and are written in factored form by `model_from_zpk`. The minimum-order specification forms have no Bessel order formula: `design_spec` declines and the call stays unevaluated with `::spec`.

**Data structures.** Coefficient array `c[0..n]` (`n <= 25`) and a `SigZPK` for the transformed types.

**Complexity / limits.** `O(n^3)` for the companion-matrix roots, a few dozen secant steps. Orders 1 to 25. The expanded lowpass is rooted by the companion matrix when its poles are asked for, unlike the factored designs; the magnitude normalisation differs from MATLAB `besself`, which normalises the delay.
