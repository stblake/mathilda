---
references:
  - "NIST Digital Library of Mathematical Functions, §10.21 (zeros of Bessel functions), McMahon expansion 10.21.19."
source: src/special_functions/besseljzero.c
---
**Algorithm.** `builtin_besselyzero` calls `bz_builtin(res, 1)`. An exact call stays unevaluated. With an inexact argument (so `N` works), `bz_zero_r` computes the k-th zero of `Y_n`. When `k` is large relative to `n`, it uses McMahon's expansion with `beta = (k + n/2 - 3/4) pi`. Otherwise it scans for sign changes from `max(n, 0.05)` in steps of 1/4, which is safe because consecutive zeros are more than 2 apart. Either way, `bjz_newton` then polishes the estimate with Newton steps on `f/f'`, where `f' = (Y_{n-1} - Y_{n+1})/2`. Above 53 bits, `flint_num_bessel_y_zero` refines the machine zero by Newton iteration in arb at the call's precision. The three-argument form, `bz_builtin3`, finds the index of the first zero past `x0`, starting from McMahon's estimate and correcting it against the computed zeros.

**Data structures.** Raw `double`s. `bz_f` calls `sf_bessel_y_r` and, in the scalar builtin only, falls back to the evaluator in the transition region of large orders. The machine routine is the kernel shared by the packed/NDArray map and `Compile[]`.

**Complexity / limits.** A fixed number of Bessel evaluations per zero, plus the scan, which takes `O(k)` steps when McMahon's expansion is not used. Defined for a real order `n >= 0` and a positive integer `k`. The index must be at most `10^12` for the three-argument form.
