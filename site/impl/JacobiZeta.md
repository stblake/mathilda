---
source: src/special_functions/jacobizeta.c
references:
  - "NIST DLMF, §22.16(iii) (Jacobi's zeta function)."
---
**Algorithm.** `builtin_jacobizeta` sends real machine arguments to `sf_machine_jacobi_zeta`, which chooses by the parameter:

- `phi = 0` or `m = 0` gives 0, and `m = 1` with `|phi| <= Pi/2` gives `sin(phi)`.
- `0 < m <= 1/2`: a Fourier series in the nome `q`, `(2 Pi/K) Sum[q^n/(1 - q^(2n)) Sin[2 n v]]` with `v = Pi F/(2K)`. The nome comes from its own series in `m`. Nothing cancels, so a very small `m` is handled with full accuracy.
- `1/2 < m < 1` and `m < 0`: the defining difference, with the machine kernels for `E`, `F` and `K`. The helper declines when the two terms cancel by more than a factor of 4.

A declined call, `m > 1`, complex arguments and arbitrary precision go to `flint_num_jacobi_zeta`, which evaluates the definition in ball arithmetic and raises the working precision until the digits are certain.

The exact rules are only `Z(0 | m) = Z(phi | 0) = 0`.

**Data structures.** Doubles; Arb balls on the other path. Packed lists, `NDArray`s and `Compile[]` use the machine helper.

**Complexity / limits.** A few terms of the series, or four elliptic integrals. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Protected`.
