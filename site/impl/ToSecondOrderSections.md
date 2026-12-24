---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 6 (cascade structures and pole-zero pairing)."
  - "A. Edelman and H. Murakami, *Polynomial roots from companion matrix eigenvalues*, Math. Comp. **64** (1995) 763-776."
source: src/signal/iirdesign.c, src/signal/lti.c, src/signal/sig_iirdesign.c
---
**Algorithm.** `builtin_to_second_order_sections` returns a `SecondOrderSections` argument unchanged. For a discrete-time machine SISO model readable by the C factor reader it calls `sig_lti_num_sos`: the zeros and poles come factor by factor from `num_zpk` (so a factored `(1 + z)^8` gives eight exact `-1` zeros) and go straight to `sig_zpk2sos`. Any other discrete model takes `sig_lti_coefficients` (the package's coefficients for exact models), strips leading zero numerator coefficients, roots both polynomials with `sig_poly_roots` (balanced companion-matrix eigenvalues, as scipy `tf2zpk`) and sets `k = b0/a0`. `sig_zpk2sos` is scipy `zpk2sos` with `pairing='nearest'`: both root sets are padded with zeros at the origin to an even count, split by `cplxreal` into conjugate pairs and reals (tolerance `100 eps`), and sections are filled from the last to the first: each takes the remaining pole closest to the unit circle (`idx_worst`), pairs it with its conjugate or the next real pole, and takes the nearest zero (pair) by scipy's rules for real and complex cases (`nearest`); `single_sos` multiplies out each biquad. The gain multiplies the first section's numerator.

**Data structures.** Interleaved complex root lists (`CxList`) consumed as sections are formed; the result is an `nsec x 6` `double` matrix, emitted packed by `sig_emit` with `SamplingPeriod -> tau`.

**Complexity / limits.** `O(n^2)` pairing for order `n` (each section scans the remaining roots), plus the root finding (`O(n)` closed form per factor on the factored path, `O(n^3)` companion eigenvalues otherwise). Continuous-time and symbolic models stay unevaluated; an unpairable complex root set or a complex gain declines.
