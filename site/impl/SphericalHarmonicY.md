---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §14.30 (spherical harmonics)."
---
**Algorithm.** `builtin_sphericalharmonicy` needs integers for the degree `l` and the order `m`. It returns 0 when `|m| > l >= 0` and stays unevaluated for `l < 0` or `l > 200`. For a machine real `theta`, `sphharm_theta` runs the three-term recurrence in the degree of the normalised associated Legendre functions, starting from `l = k = Abs[m]`; the result is multiplied by `E^(I m phi)`. For another inexact `theta` it takes the exact value of the angle and lets `N` supply the guard digits. For an exact or symbolic angle it evaluates a template:

`Sqrt[(2 l + 1)/(4 Pi) (l - k)!/(l + k)!] s Sin[theta]^k P(Cos[theta]) E^(I m phi)`

where `P` is the `k`-th derivative of `LegendreP[l, x]`, taken symbolically and then evaluated at `Cos[theta]`. The sign `s` is `(-1)^k` for `m > 0` and 1 otherwise.

**Data structures.** Ordinary expressions. The machine path works in plain doubles.

**Complexity / limits.** The recurrence takes `l - k` steps and is stable. The symbolic form costs the expansion and differentiation of a polynomial of degree `l`, whose terms alternate and grow: summing it in double precision would leave no correct digit at `l = 60`, which is why numbers do not take that path. Attributes: `Listable`, `NumericFunction`, `Protected`.
