---
source: src/special_functions/besseljzero.c
references:
  - "NIST DLMF, §10.21 (zeros of Bessel functions; McMahon's expansion is 10.21.19)."
---
**Algorithm.** `builtin_besseljzero` calls `bz_builtin`. It evaluates only when an argument is inexact; an exact call stays symbolic. The machine routine `bz_zero_r` works in two steps:

1. Starting value. When `k > n + 20`, McMahon's asymptotic expansion is accurate enough. Otherwise the kernel steps along the axis in steps of 1/4, counts the sign changes of `J`, and bisects the interval that holds the `k`-th one.
2. Newton's method on the machine Bessel kernel.

Above machine precision `flint_num_bessel_j_zero` continues Newton's method on Arb values of the Bessel function until the requested digits are reached.

The form with `x0` counts zeros above `x0` and uses the machine routine only.

`Product` recognises `1 - x^2/BesselJZero[n, k]^2` over all `k` and returns the closed Bessel form.

**Data structures.** Doubles; Arb balls above machine precision. `Compile[]` lowers the two-argument call to the same routine.

**Complexity / limits.** Constant time in the McMahon range; otherwise the scan costs a number of Bessel evaluations proportional to the size of the zero. The limits are `-1 < n <= 10^4` and `k <= 10^12`. Attributes: `Listable`, `NumericFunction`, `Protected`.
