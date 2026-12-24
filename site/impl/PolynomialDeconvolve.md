---
references:
  - "D. E. Knuth, *The Art of Computer Programming, Vol. 2: Seminumerical Algorithms*, 3rd ed. (Addison-Wesley, 1997), §4.6.1 (division of polynomials)."
source:
  - src/signal/detrend.c
  - src/signal/sig_iir.c
---
**Algorithm.** `builtin_polynomial_deconvolve` reads both coefficient lists with `sig_vector_cplx`. The divisor must be non-empty with a nonzero leading coefficient (`::div`). The quotient has `nq = nb - na + 1` terms (0 if negative). For real coefficients it is computed by long division, `q[k] = b[k]/a0 - Σ_{i>=1} (a[i]/a0) q[k-i]`, with the sum taken from the highest index down. This is exactly the arithmetic of `scipy.signal.deconvolve`, which obtains `q` as the impulse response of `b/a` through `lfilter`: the transposed-direct-form state chain unrolls to this recurrence. It costs `O(nq · na)` instead of `lfilter`'s `O(nq · nb)`. With complex coefficients the quotient is that impulse response, computed by `sig_lfilter_run` on a unit impulse. The remainder is `r = b - a*q`, a full convolution evaluated term by term. It keeps all `nb` entries, leading zeros included, as scipy's does.

**Data structures.** Interleaved complex scratch for the coefficients, and two result buffers. Each is emitted by `sig_emit_vec` (packed when long, otherwise boxed), and the pair is returned as `{q, r}`.

**Complexity / limits.** `O(nq · na)` for the quotient and `O(nb · na)` for the remainder. Machine precision: exact coefficients are numericalised, and a symbolic coefficient leaves the call unevaluated (`PolynomialQuotientRemainder` handles exact and symbolic division). Long division by a divisor with large trailing roots amplifies rounding, as for any `deconv`. Not compiled: the two results have different lengths (exempt in `tools/compile_coverage.py`).
